# COL8422 Quantum Computing Systems -- Project Part 2 (Routing)
# Main Tier: Baseline SABRE Router
# Authors: Arnesh (Member A & C), Shashank (Member B & D)
#
# Implements the SABRE heuristic from Li, Ding & Xie (ASPLOS 2019):
# 1. Front layer (F) of currently executable gates.
# 2. Look-ahead extended set (E) of successor gates.
# 3. Distance-based SWAP cost with qubit decay factors to prevent thrashing.
# 4. Reverse-traversal initial mapping (forward -> backward -> forward).

from __future__ import annotations

import collections
from typing import Sequence

from routing_common import Op, RoutingResult, neighbours, shortest_path


class Router:
    name = "sabre"

    def __init__(
        self,
        edges: Sequence[tuple[int, int]],
        lookahead_weight: float = 0.5,
        lookahead_window: int = 20,
        decay_delta: float = 0.001,
        reverse_rounds: int = 2,
    ) -> None:
        self.edges = list(edges)
        self.adj = neighbours(self.edges)
        self.n_phys = 1 + max((max(u, v) for u, v in self.edges), default=0)
        # Release valve: SWAPs allowed without executing any gate before the
        # closest pending gate is routed directly (same bound as Qiskit's SabreSwap).
        self.stall_limit = 10 * self.n_phys
        self.lookahead_weight = lookahead_weight
        self.lookahead_window = lookahead_window
        self.decay_delta = decay_delta
        self.reverse_rounds = reverse_rounds

        # Precompute all-pairs shortest paths on the coupling graph
        self.dist: list[list[float]] = [[float("inf")] * self.n_phys for _ in range(self.n_phys)]
        for i in range(self.n_phys):
            self.dist[i][i] = 0.0
            q = collections.deque([i])
            while q:
                u = q.popleft()
                for v in self.adj.get(u, ()):
                    if self.dist[i][v] == float("inf"):
                        self.dist[i][v] = self.dist[i][u] + 1.0
                        q.append(v)

    def _build_dag(self, ops: Sequence[Op], n: int) -> tuple[list[list[int]], list[list[int]]]:
        """Construct directed acyclic graph (DAG) of gate dependencies."""
        m = len(ops)
        last_op: list[int | None] = [None] * n
        succs: list[list[int]] = [[] for _ in range(m)]
        preds: list[list[int]] = [[] for _ in range(m)]

        for i, op in enumerate(ops):
            p_set: set[int] = set()
            for q in op.qubits:
                last = last_op[q]
                if last is not None:
                    p_set.add(last)
            preds[i] = list(p_set)
            for p in p_set:
                succs[p].append(i)
            for q in op.qubits:
                last_op[q] = i

        return succs, preds

    def _build_reverse_dag(self, ops: Sequence[Op], n: int) -> tuple[list[list[int]], list[list[int]]]:
        """Build the transposed dependency DAG for reverse traversal."""
        succs, preds = self._build_dag(ops, n)
        return preds, succs

    def _seed_layout(self, n: int) -> list[int]:
        """Generate a compact initial layout using BFS from the most central physical node."""
        best_root = 0
        min_avg_dist = float("inf")
        for i in range(self.n_phys):
            reachable = [d for d in self.dist[i] if d < float("inf")]
            if len(reachable) >= n:
                avg_d = sum(reachable) / len(reachable)
                if avg_d < min_avg_dist:
                    min_avg_dist = avg_d
                    best_root = i

        # BFS order from best_root to pick n connected physical qubits
        q = collections.deque([best_root])
        visited: set[int] = {best_root}
        order: list[int] = [best_root]
        while q and len(order) < n:
            u = q.popleft()
            for v in sorted(self.adj.get(u, ())):
                if v not in visited:
                    visited.add(v)
                    order.append(v)
                    q.append(v)
                    if len(order) == n:
                        break
        return order

    def _route_pass(
        self,
        ops: Sequence[Op],
        n: int,
        initial_layout: list[int],
        succs: list[list[int]],
        preds: list[list[int]],
        record_ops: bool = False,
    ) -> tuple[list[int], int, list[Op]]:
        """Single pass of SABRE routing over given DAG (forward or reverse)."""
        pos = list(initial_layout)
        occ: dict[int, int | None] = {p: None for p in range(self.n_phys)}
        for l, p in enumerate(pos):
            occ[p] = l
        decay: dict[int, float] = {p: 1.0 for p in range(self.n_phys)}

        m = len(ops)
        in_degree = [len(preds[i]) for i in range(m)]
        F: set[int] = {i for i in range(m) if in_degree[i] == 0}
        out_ops: list[Op] = [] if record_ops else []

        executed = 0
        swaps_count = 0
        stall = 0  # SWAPs inserted since the last executed gate

        while executed < m:
            # 1. Execute all ready gates in the front layer
            progress = True
            while progress:
                progress = False
                ready_to_exec: list[int] = []
                for idx in list(F):
                    op = ops[idx]
                    if not op.is_2q:
                        ready_to_exec.append(idx)
                    else:
                        la, lb = op.qubits
                        pa, pb = pos[la], pos[lb]
                        if self.dist[pa][pb] == 1.0:
                            ready_to_exec.append(idx)

                for idx in ready_to_exec:
                    op = ops[idx]
                    F.remove(idx)
                    executed += 1
                    progress = True
                    stall = 0
                    if record_ops:
                        if not op.is_2q:
                            out_ops.append(Op(op.gate, (pos[op.qubits[0]],), dict(op.params)))
                        else:
                            la, lb = op.qubits
                            out_ops.append(Op(op.gate, (pos[la], pos[lb]), dict(op.params)))
                    if op.is_2q:
                        decay[pos[op.qubits[0]]] = 1.0
                        decay[pos[op.qubits[1]]] = 1.0
                    for s in succs[idx]:
                        in_degree[s] -= 1
                        if in_degree[s] == 0:
                            F.add(s)

            if executed == m:
                break

            # Release valve: if the heuristic has inserted too many SWAPs without
            # executing a gate (it can oscillate between equally scored SWAPs),
            # move the closest pending two-qubit gate together along a shortest
            # path. This guarantees termination; on ordinary circuits it never fires.
            if stall > self.stall_limit:
                idx = min(
                    (i for i in F if ops[i].is_2q),
                    key=lambda i: (self.dist[pos[ops[i].qubits[0]]][pos[ops[i].qubits[1]]], i),
                )
                la, lb = ops[idx].qubits
                path = shortest_path(self.adj, pos[la], pos[lb])
                for u, v in zip(path[:-2], path[1:-1]):
                    if record_ops:
                        out_ops.append(Op("SWAP", (u, v)))
                    lu, lv = occ[u], occ[v]
                    occ[u], occ[v] = lv, lu
                    if lu is not None:
                        pos[lu] = v
                    if lv is not None:
                        pos[lv] = u
                    swaps_count += 1
                stall = 0
                continue

            # 2. Build extended set E by looking ahead up to W gates in DAG
            E: list[int] = []
            visited_e: set[int] = set(F)
            q_e: collections.deque[int] = collections.deque(F)
            while q_e and len(E) < self.lookahead_window:
                curr = q_e.popleft()
                for s in succs[curr]:
                    if s not in visited_e:
                        visited_e.add(s)
                        if ops[s].is_2q:
                            E.append(s)
                            if len(E) >= self.lookahead_window:
                                break
                        q_e.append(s)

            # 3. Generate candidate SWAPs from physical neighbours of front layer qubits
            cand_edges: set[tuple[int, int]] = set()
            for idx in F:
                op = ops[idx]
                if op.is_2q:
                    la, lb = op.qubits
                    pa, pb = pos[la], pos[lb]
                    for w in self.adj.get(pa, ()):
                        cand_edges.add((min(pa, w), max(pa, w)))
                    for w in self.adj.get(pb, ()):
                        cand_edges.add((min(pb, w), max(pb, w)))

            # 4. Evaluate candidate SWAPs using SABRE cost heuristic
            f_2q = [ops[i] for i in F if ops[i].is_2q]
            e_2q = [ops[i] for i in E]

            best_swap: tuple[int, int] | None = None
            best_cost = float("inf")

            for u, v in sorted(cand_edges):
                lu, lv = occ[u], occ[v]

                def trial_pos(l: int) -> int:
                    if l == lu:
                        return v
                    if l == lv:
                        return u
                    return pos[l]

                f_cost = (
                    sum(self.dist[trial_pos(op.qubits[0])][trial_pos(op.qubits[1])] for op in f_2q)
                    / len(f_2q)
                )
                e_cost = 0.0
                if e_2q:
                    e_cost = (
                        sum(self.dist[trial_pos(op.qubits[0])][trial_pos(op.qubits[1])] for op in e_2q)
                        / len(e_2q)
                    )

                h = f_cost + self.lookahead_weight * e_cost
                cost = max(decay[u], decay[v]) * h

                if cost < best_cost - 1e-9:
                    best_cost = cost
                    best_swap = (u, v)

            if best_swap is None:
                raise RuntimeError("SABRE: No valid candidate SWAP found.")

            # 5. Apply chosen SWAP
            u, v = best_swap
            if record_ops:
                out_ops.append(Op("SWAP", (u, v)))
            lu, lv = occ[u], occ[v]
            occ[u], occ[v] = lv, lu
            if lu is not None:
                pos[lu] = v
            if lv is not None:
                pos[lv] = u
            decay[u] += self.decay_delta
            decay[v] += self.decay_delta
            swaps_count += 1
            stall += 1

        return pos, swaps_count, out_ops

    def route(self, ops: Sequence[Op], n: int) -> RoutingResult:
        if n > self.n_phys:
            raise ValueError(f"{n} logical qubits > {self.n_phys} physical qubits")

        f_succs, f_preds = self._build_dag(ops, n)
        r_succs, r_preds = self._build_reverse_dag(ops, n)

        # Initial seed layout
        curr_layout = self._seed_layout(n)

        # Reverse-traversal layout refinement (SABRE Layout)
        for _ in range(self.reverse_rounds):
            final_f, _, _ = self._route_pass(ops, n, curr_layout, f_succs, f_preds, record_ops=False)
            final_r, _, _ = self._route_pass(ops, n, final_f, r_succs, r_preds, record_ops=False)
            curr_layout = final_r

        initial_layout = list(curr_layout)

        # Final forward pass emitting legal physical operations
        final_pos, _, routed_ops = self._route_pass(
            ops, n, initial_layout, f_succs, f_preds, record_ops=True
        )

        return RoutingResult(ops=routed_ops, initial=initial_layout, final=final_pos)
