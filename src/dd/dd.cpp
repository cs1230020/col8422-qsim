// COL8422 — Decision-diagram backend kernel (Member D)
//
// Representation (QMDD-style vector decision diagram)
// ---------------------------------------------------
// * A node at level v (= qubit v; qubit 0 is the root level) has two weighted
//   edges: e_0 -> sub-state with qubit v = 0, e_1 -> qubit v = 1. Every path
//   visits all n levels; level n is the single terminal node. A zero edge is
//   (terminal, 0).
// * The amplitude of |b_0 b_1 ... b_{n-1}> is the product of the edge weights
//   along that path (times the root edge weight).
// * Unique table: nodes are hash-consed, so identical sub-states are stored
//   once. This sharing is what makes structured states small: a product state
//   has exactly one node per level.
// * Normalisation (makes the representation canonical): each node's two weights
//   satisfy |w0|^2 + |w1|^2 = 1, and the first nonzero weight is real
//   positive. The removed factor moves up to the incoming edge. Consequence:
//   every node represents a unit vector, so |w_b|^2 is directly the
//   conditional probability of qubit v = b (sampling = one root-to-leaf walk).
// * Floating-point tolerance: each real component of a stored weight is
//   snapped to a canonical value (RealTable, tolerance kTol) so values that
//   differ only by rounding error compare equal and nodes still get shared
//   (Zulehner & Wille, ICCAD 2019).
//
// Operations
// ----------
// * 1-qubit gate U on qubit t: recurse to level t, there replace (e0, e1) by
//   (U00 e0 + U01 e1, U10 e0 + U11 e1) using DD addition.
// * Controlled-U (control c, target t): psi' = P0_c psi + U_t (P1_c psi),
//   where P_b keeps only the branch qubit c = b, done in one top-down pass.
// * All recursions are memoised per node (compute tables), so the cost is
//   proportional to the number of nodes, not to 2^n.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

using cplx = std::complex<double>;
constexpr double kTol = 1e-12;

inline std::uint64_t mix64(std::uint64_t h) {
    h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27; h *= 0x94d049bb133111ebULL;
    h ^= h >> 31;
    return h;
}
inline std::uint64_t dbits(double d) {
    std::uint64_t u;
    std::memcpy(&u, &d, sizeof u);
    return u;
}
inline bool tiny(const cplx& w) { return std::abs(w.real()) < kTol && std::abs(w.imag()) < kTol; }

// ---------------------------------------------------------------------------
// FlatMap: open-addressing hash map (linear probing, power-of-two capacity,
// no per-insert allocation). std::unordered_map allocates a heap node per
// insert, which profiling showed was about half of the run time.
// Entries are never erased individually; tables are cleared or rebuilt.
// ---------------------------------------------------------------------------
template <class K, class V, class Hash, class Eq = std::equal_to<K>>
class FlatMap {
  public:
    FlatMap() { init(kMin); }
    V* find(const K& k) {
        size_t i = Hash{}(k) & mask_;
        while (used_[i]) {
            if (Eq{}(keys_[i], k)) return &vals_[i];
            i = (i + 1) & mask_;
        }
        return nullptr;
    }
    // Pointer to the stored key equal to k (used by the unique table).
    const K* find_key(const K& k) const {
        size_t i = Hash{}(k) & mask_;
        while (used_[i]) {
            if (Eq{}(keys_[i], k)) return &keys_[i];
            i = (i + 1) & mask_;
        }
        return nullptr;
    }
    void insert(const K& k, const V& v) {
        if ((count_ + 1) * 2 > cap_) rehash(cap_ * 2);
        size_t i = Hash{}(k) & mask_;
        while (used_[i]) {
            if (Eq{}(keys_[i], k)) { vals_[i] = v; return; }
            i = (i + 1) & mask_;
        }
        used_[i] = 1;
        keys_[i] = k;
        vals_[i] = v;
        ++count_;
    }
    void clear() {
        if (count_ == 0) return;
        if (cap_ > 4 * kMin && count_ * 8 < cap_) init(kMin);  // shrink after a big op
        else std::fill(used_.begin(), used_.end(), 0);
        count_ = 0;
    }
    size_t size() const { return count_; }
    template <class F> void for_each(F&& f) const {
        for (size_t i = 0; i < cap_; ++i)
            if (used_[i]) f(keys_[i], vals_[i]);
    }

  private:
    static constexpr size_t kMin = 64;
    void init(size_t cap) {
        cap_ = cap;
        mask_ = cap - 1;
        count_ = 0;
        keys_.assign(cap, K{});
        vals_.assign(cap, V{});
        used_.assign(cap, 0);
    }
    void rehash(size_t cap) {
        std::vector<K> ok;
        std::vector<V> ov;
        std::vector<uint8_t> ou;
        ok.swap(keys_);
        ov.swap(vals_);
        ou.swap(used_);
        init(cap);
        for (size_t i = 0; i < ou.size(); ++i)
            if (ou[i]) insert(ok[i], ov[i]);
    }
    std::vector<K> keys_;
    std::vector<V> vals_;
    std::vector<uint8_t> used_;
    size_t cap_ = 0, mask_ = 0, count_ = 0;
};

struct U64Hash {
    size_t operator()(long long k) const { return static_cast<size_t>(mix64(static_cast<std::uint64_t>(k))); }
};
struct PtrHash {
    size_t operator()(const void* p) const {
        return static_cast<size_t>(mix64(reinterpret_cast<std::uintptr_t>(p)));
    }
};

// ---------------------------------------------------------------------------
// Canonical real numbers: values within kTol of a stored value map to it.
// Bucket k = round(x / kTol) holds at most one value, and any x landing in an
// occupied bucket is within kTol of that value; neighbours k +- 1 cover x
// near a bucket boundary.
// ---------------------------------------------------------------------------
class RealTable {
  public:
    double canon(double x) {
        if (std::abs(x) < kTol) return 0.0;
        const long long k = std::llround(x / kTol);
        if (double* y = table_.find(k)) return *y;
        for (long long kk : {k - 1, k + 1})
            if (double* y = table_.find(kk))
                if (std::abs(*y - x) <= kTol) return *y;
        table_.insert(k, x);
        return x;
    }
    cplx canon(const cplx& z) { return {canon(z.real()), canon(z.imag())}; }
    void clear() { table_ = FlatMap<long long, double, U64Hash>(); }
    size_t size() const { return table_.size(); }

  private:
    FlatMap<long long, double, U64Hash> table_;
};

struct Node {
    int v;             // level (qubit index); terminal has v = n
    Node* c[2];
    cplx w[2];
    std::uint32_t mark;
};

struct Edge {
    Node* n;
    cplx w;
};

struct NodeHash {
    size_t operator()(const Node* a) const {
        std::uint64_t h = mix64(static_cast<std::uint64_t>(a->v) + 0x9E3779B97F4A7C15ULL);
        h = mix64(h ^ reinterpret_cast<std::uintptr_t>(a->c[0]));
        h = mix64(h ^ reinterpret_cast<std::uintptr_t>(a->c[1]));
        h = mix64(h ^ dbits(a->w[0].real()));
        h = mix64(h ^ dbits(a->w[0].imag()));
        h = mix64(h ^ dbits(a->w[1].real()));
        h = mix64(h ^ dbits(a->w[1].imag()));
        return static_cast<size_t>(h);
    }
};
struct NodeEq {
    bool operator()(const Node* a, const Node* b) const {
        return a->v == b->v && a->c[0] == b->c[0] && a->c[1] == b->c[1] &&
               a->w[0] == b->w[0] && a->w[1] == b->w[1];
    }
};

// Key for the addition compute table: add(1*a, r*b).
struct AddKey {
    Node* a;
    Node* b;
    double rr, ri;
    bool operator==(const AddKey& o) const {
        return a == o.a && b == o.b && rr == o.rr && ri == o.ri;
    }
};
struct AddKeyHash {
    size_t operator()(const AddKey& k) const {
        std::uint64_t h = mix64(reinterpret_cast<std::uintptr_t>(k.a));
        h = mix64(h ^ reinterpret_cast<std::uintptr_t>(k.b));
        h = mix64(h ^ dbits(k.rr));
        h = mix64(h ^ dbits(k.ri));
        return static_cast<size_t>(h);
    }
};
struct PairHash {
    size_t operator()(const std::pair<Node*, Node*>& p) const {
        return static_cast<size_t>(mix64(reinterpret_cast<std::uintptr_t>(p.first) ^
                                         mix64(reinterpret_cast<std::uintptr_t>(p.second))));
    }
};

struct NodeLimit : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// ---------------------------------------------------------------------------
// The decision-diagram package + simulator state
// ---------------------------------------------------------------------------
class DD {
  public:
    explicit DD(int n, std::uint64_t seed) : rng_(seed) { reset(n); }

    void reset(int n) {
        n_ = n;
        unique_ = FlatMap<Node*, char, NodeHash, NodeEq>();
        add_memo_.clear();
        reals_.clear();
        chunks_.clear();
        free_.clear();
        terminal_ = Node{n_, {nullptr, nullptr}, {0.0, 0.0}, 0};
        // |0...0>: one node per level with weights (1, 0).
        Edge e{&terminal_, 1.0};
        for (int v = n_ - 1; v >= 0; --v) e = make_node(v, e, zero());
        root_ = e;
        gc_limit_ = gc_min_;
    }

    int n() const { return n_; }
    std::mt19937_64& rng() { return rng_; }
    long long max_nodes = 150'000'000LL;
    size_t gc_min_ = 1 << 18;  // collect garbage when the table grows past this
    void set_gc_min(size_t m) { gc_min_ = m; gc_limit_ = m; }

    // ---- gates ------------------------------------------------------------
    void apply1(int t, const cplx U[4]) {
        apply_memo_.clear();
        root_ = apply(root_, t, U);
        after_op();
    }

    // Controlled-U in one top-down pass (see ctrl()).
    void apply_controlled(int c, int t, const cplx U[4]) {
        apply_memo_.clear();
        ctrl_memo_.clear();
        proj0_memo_.clear();
        proj1_memo_.clear();
        root_ = ctrl(root_, c, t, U);
        after_op();
    }

    // ---- measurement ------------------------------------------------------
    double prob_one(int q) {
        prob_memo_.clear();
        return prob1(root_.n, q);
    }

    void project(int q, int b) {
        proj_memo_.clear();
        Edge e = proj(root_, q, b);
        const double nrm = std::abs(e.w);
        if (nrm < kTol) throw std::runtime_error("projection onto a zero-probability outcome");
        e.w /= nrm;
        root_ = e;
        after_op();
    }

    int measure(int q) {
        const double p1 = prob_one(q);
        const double u = std::uniform_real_distribution<double>(0.0, 1.0)(rng_);
        int b = u < p1 ? 1 : 0;
        if (p1 <= 0.0) b = 0;
        if (p1 >= 1.0) b = 1;
        project(q, b);
        return b;
    }

    // One root-to-terminal walk per shot: O(n) each.
    void sample(long long shots, char* out) {
        std::uniform_real_distribution<double> U(0.0, 1.0);
        for (long long s = 0; s < shots; ++s) {
            Node* nd = root_.n;
            char* o = out + s * n_;
            for (int v = 0; v < n_; ++v) {
                const double a0 = std::norm(nd->w[0]), a1 = std::norm(nd->w[1]);
                const int b = (U(rng_) * (a0 + a1) < a1) ? 1 : 0;
                o[v] = static_cast<char>('0' + b);
                nd = nd->c[b];
            }
        }
    }

    cplx expectation(const char* pauli) {
        static const cplx X[4] = {0, 1, 1, 0};
        static const cplx Y[4] = {0, cplx(0, -1), cplx(0, 1), 0};
        static const cplx Z[4] = {1, 0, 0, -1};
        Edge phi = root_;
        for (int q = 0; q < n_; ++q) {
            const cplx* M = pauli[q] == 'X' ? X : pauli[q] == 'Y' ? Y : pauli[q] == 'Z' ? Z : nullptr;
            if (!M) continue;
            apply_memo_.clear();
            phi = apply(phi, q, M);
        }
        ip_memo_.clear();
        const cplx num = std::conj(root_.w) * phi.w * inner(root_.n, phi.n);
        return num / std::norm(root_.w);
    }

    // Dense amplitudes; index bit (n-1-q) holds qubit q (qubit 0 = MSB).
    void statevector(double* out) {
        const size_t N = size_t(1) << n_;
        std::memset(out, 0, sizeof(double) * 2 * N);
        fill(root_, 0, 0, 1.0, out);
    }

    long long live_nodes() {
        std::vector<Node*> stack{root_.n};
        std::unordered_set<Node*> seen;
        while (!stack.empty()) {
            Node* nd = stack.back();
            stack.pop_back();
            if (nd == &terminal_ || !seen.insert(nd).second) continue;
            for (int k = 0; k < 2; ++k) stack.push_back(nd->c[k]);
        }
        return static_cast<long long>(seen.size());
    }
    long long table_nodes() const { return static_cast<long long>(unique_.size()); }

  private:
    // ---- node management --------------------------------------------------
    Edge zero() { return Edge{&terminal_, 0.0}; }
    bool is_zero(const Edge& e) const { return e.w == cplx(0.0, 0.0); }

    Node* alloc() {
        if (free_.empty()) {
            constexpr size_t kChunk = 1 << 16;
            chunks_.emplace_back(new Node[kChunk]);
            Node* base = chunks_.back().get();
            for (size_t i = 0; i < kChunk; ++i) free_.push_back(base + kChunk - 1 - i);
        }
        Node* p = free_.back();
        free_.pop_back();
        return p;
    }

    // Normalise and hash-cons a node; returns the edge (node, factor).
    Edge make_node(int v, Edge e0, Edge e1) {
        if (tiny(e0.w)) e0 = zero();
        if (tiny(e1.w)) e1 = zero();
        if (is_zero(e0) && is_zero(e1)) return zero();
        const double nrm = std::sqrt(std::norm(e0.w) + std::norm(e1.w));
        const cplx lead = is_zero(e0) ? e1.w : e0.w;
        const cplx top = nrm * (lead / std::abs(lead));
        Node tmp{v, {e0.n, e1.n}, {reals_.canon(e0.w / top), reals_.canon(e1.w / top)}, 0};
        for (int k = 0; k < 2; ++k)
            if (tmp.w[k] == cplx(0.0, 0.0)) tmp.c[k] = &terminal_;
        if (tmp.w[0] == cplx(0.0, 0.0) && tmp.w[1] == cplx(0.0, 0.0)) return zero();
        // The table stores node pointers and hashes/compares by content.
        if (Node* const* hit = unique_.find_key(&tmp)) return Edge{*hit, top};
        if (static_cast<long long>(unique_.size()) >= max_nodes)
            throw NodeLimit("decision diagram exceeded the node limit (" +
                            std::to_string(max_nodes) + " nodes)");
        Node* p = alloc();
        *p = tmp;
        unique_.insert(p, 1);
        return Edge{p, top};
    }

    // ---- recursive operations ---------------------------------------------
    Edge apply(const Edge& e, int t, const cplx U[4]) {
        if (is_zero(e)) return e;
        Node* nd = e.n;
        Edge r;
        if (Edge* m = apply_memo_.find(nd)) {
            r = *m;
        } else {
            const Edge a{nd->c[0], nd->w[0]}, b{nd->c[1], nd->w[1]};
            if (nd->v < t) {
                r = make_node(nd->v, apply(a, t, U), apply(b, t, U));
            } else {  // nd->v == t
                r = make_node(nd->v, add(scale(a, U[0]), scale(b, U[1])),
                              add(scale(a, U[2]), scale(b, U[3])));
            }
            apply_memo_.insert(nd, r);
        }
        return scale(r, e.w);
    }

    Edge scale(const Edge& e, const cplx& s) {
        const cplx w = e.w * s;
        if (tiny(w)) return zero();
        return Edge{e.n, w};
    }

    Edge add(const Edge& a, const Edge& b) {
        if (is_zero(a)) return b;
        if (is_zero(b)) return a;
        if (a.n == b.n) {
            const cplx s = a.w + b.w;
            if (tiny(s)) return zero();
            return Edge{a.n, s};
        }
        const cplx ratio = reals_.canon(b.w / a.w);
        const AddKey key{a.n, b.n, ratio.real(), ratio.imag()};
        Edge r;
        if (Edge* m = add_memo_.find(key)) {
            r = *m;
        } else {
            Node *x = a.n, *y = b.n;
            const Edge c0 = add(Edge{x->c[0], x->w[0]}, Edge{y->c[0], y->w[0] * ratio});
            const Edge c1 = add(Edge{x->c[1], x->w[1]}, Edge{y->c[1], y->w[1] * ratio});
            r = make_node(x->v, c0, c1);
            add_memo_.insert(key, r);
        }
        return scale(r, a.w);
    }

    // Controlled-U, control c, target t:
    //  * above both levels: recurse into both children;
    //  * c above t, at level c: (e0, e1) -> (e0, U_t e1);
    //  * t above c, at level t: with P_b = "keep qubit c = b",
    //      e0' = P0 e0 + U00 P1 e0 + U01 P1 e1
    //      e1' = P0 e1 + U10 P1 e0 + U11 P1 e1
    Edge ctrl(const Edge& e, int c, int t, const cplx U[4]) {
        if (is_zero(e)) return e;
        Node* nd = e.n;
        Edge r;
        if (Edge* m = ctrl_memo_.find(nd)) {
            r = *m;
        } else {
            const Edge a{nd->c[0], nd->w[0]}, b{nd->c[1], nd->w[1]};
            if (nd->v < c && nd->v < t) {
                r = make_node(nd->v, ctrl(a, c, t, U), ctrl(b, c, t, U));
            } else if (nd->v == c) {  // control above target
                r = make_node(nd->v, a, apply(b, t, U));
            } else {  // nd->v == t, target above control
                const Edge a0 = proj_m(a, c, 0), a1 = proj_m(a, c, 1);
                const Edge b0 = proj_m(b, c, 0), b1 = proj_m(b, c, 1);
                r = make_node(nd->v, add(a0, add(scale(a1, U[0]), scale(b1, U[1]))),
                              add(b0, add(scale(a1, U[2]), scale(b1, U[3]))));
            }
            ctrl_memo_.insert(nd, r);
        }
        return scale(r, e.w);
    }

    // proj() with one memo table per outcome, so both can be used in one op.
    Edge proj_m(const Edge& e, int c, int b) {
        if (is_zero(e)) return e;
        auto& memo = b ? proj1_memo_ : proj0_memo_;
        Node* nd = e.n;
        Edge r;
        if (Edge* m = memo.find(nd)) {
            r = *m;
        } else {
            const Edge x{nd->c[0], nd->w[0]}, y{nd->c[1], nd->w[1]};
            if (nd->v < c) r = make_node(nd->v, proj_m(x, c, b), proj_m(y, c, b));
            else r = b == 0 ? make_node(nd->v, x, zero()) : make_node(nd->v, zero(), y);
            memo.insert(nd, r);
        }
        return scale(r, e.w);
    }

    // Keep only the branch with qubit c = b.
    Edge proj(const Edge& e, int c, int b) {
        if (is_zero(e)) return e;
        Node* nd = e.n;
        Edge r;
        if (Edge* m = proj_memo_.find(nd)) {
            r = *m;
        } else {
            const Edge a{nd->c[0], nd->w[0]}, bb{nd->c[1], nd->w[1]};
            if (nd->v < c) r = make_node(nd->v, proj(a, c, b), proj(bb, c, b));
            else r = b == 0 ? make_node(nd->v, a, zero()) : make_node(nd->v, zero(), bb);
            proj_memo_.insert(nd, r);
        }
        return scale(r, e.w);
    }

    double prob1(Node* nd, int q) {
        if (double* m = prob_memo_.find(nd)) return *m;
        double p;
        const double a0 = std::norm(nd->w[0]), a1 = std::norm(nd->w[1]);
        if (nd->v == q) {
            p = a1 / (a0 + a1);
        } else {
            p = 0;
            if (a0 > 0) p += a0 * prob1(nd->c[0], q);
            if (a1 > 0) p += a1 * prob1(nd->c[1], q);
            p /= (a0 + a1);
        }
        prob_memo_.insert(nd, p);
        return p;
    }

    // <x|y> for unit-weight node pointers.
    cplx inner(Node* x, Node* y) {
        if (x == &terminal_ || y == &terminal_) return (x == y) ? 1.0 : 0.0;
        const auto key = std::make_pair(x, y);
        if (cplx* m = ip_memo_.find(key)) return *m;
        cplx s = 0;
        for (int k = 0; k < 2; ++k) {
            if (x->w[k] == cplx(0.0, 0.0) || y->w[k] == cplx(0.0, 0.0)) continue;
            s += std::conj(x->w[k]) * y->w[k] * inner(x->c[k], y->c[k]);
        }
        ip_memo_.insert(key, s);
        return s;
    }

    void fill(const Edge& e, int v, size_t idx, cplx acc, double* out) {
        if (is_zero(e)) return;
        acc *= e.w;
        if (v == n_) {
            out[2 * idx] = acc.real();
            out[2 * idx + 1] = acc.imag();
            return;
        }
        for (int k = 0; k < 2; ++k)
            fill(Edge{e.n->c[k], e.n->w[k]}, v + 1, (idx << 1) | static_cast<size_t>(k), acc, out);
    }

    // ---- garbage collection -----------------------------------------------
    void after_op() {
        apply_memo_.clear();
        proj_memo_.clear();
        ctrl_memo_.clear();
        proj0_memo_.clear();
        proj1_memo_.clear();
        if (unique_.size() > gc_limit_) collect();
    }

    void collect() {
        std::uint32_t epoch = ++epoch_;
        std::vector<Node*> stack{root_.n};
        while (!stack.empty()) {
            Node* nd = stack.back();
            stack.pop_back();
            if (nd == &terminal_ || nd->mark == epoch) continue;
            nd->mark = epoch;
            stack.push_back(nd->c[0]);
            stack.push_back(nd->c[1]);
        }
        // Rebuild the unique table with only the live nodes; free the rest.
        FlatMap<Node*, char, NodeHash, NodeEq> live;
        unique_.for_each([&](Node* nd, char) {
            if (nd->mark == epoch) live.insert(nd, 1);
            else free_.push_back(nd);
        });
        unique_ = std::move(live);
        add_memo_.clear();
        reals_.clear();  // live weights are re-registered so they stay canonical
        unique_.for_each([&](Node* nd, char) {
            for (int k = 0; k < 2; ++k) reals_.canon(nd->w[k]);
        });
        gc_limit_ = std::max<size_t>(gc_min_, 2 * unique_.size());
    }

    int n_ = 0;
    Node terminal_{};
    Edge root_{};
    std::mt19937_64 rng_;
    RealTable reals_;
    FlatMap<Node*, char, NodeHash, NodeEq> unique_;
    std::vector<std::unique_ptr<Node[]>> chunks_;
    std::vector<Node*> free_;
    using NodeMemo = FlatMap<Node*, Edge, PtrHash>;
    NodeMemo apply_memo_, proj_memo_, ctrl_memo_, proj0_memo_, proj1_memo_;
    FlatMap<AddKey, Edge, AddKeyHash> add_memo_;
    FlatMap<Node*, double, PtrHash> prob_memo_;
    FlatMap<std::pair<Node*, Node*>, cplx, PairHash> ip_memo_;
    size_t gc_limit_ = 1 << 18;
    std::uint32_t epoch_ = 0;
};

struct Handle {
    std::unique_ptr<DD> dd;
    std::string err;
};

constexpr int OK = 0, ERR_NODE_LIMIT = -1, ERR_OTHER = -2;

template <class F> int guarded(Handle* h, F&& f) {
    try {
        f();
        return OK;
    } catch (const NodeLimit& e) {
        h->err = e.what();
        return ERR_NODE_LIMIT;
    } catch (const std::bad_alloc&) {
        h->err = "out of memory";
        return ERR_NODE_LIMIT;
    } catch (const std::exception& e) {
        h->err = e.what();
        return ERR_OTHER;
    }
}

void read_mat(const double* m, cplx U[4]) {
    for (int i = 0; i < 4; ++i) U[i] = cplx(m[2 * i], m[2 * i + 1]);
}

}  // namespace

// ---------------------------------------------------------------------------
// C API (loaded from Python with ctypes)
// ---------------------------------------------------------------------------
extern "C" {

void* dd_create(int n, unsigned long long seed) {
    auto* h = new Handle();
    h->dd = std::make_unique<DD>(n, seed);
    return h;
}
void dd_destroy(void* p) { delete static_cast<Handle*>(p); }
void dd_seed(void* p, unsigned long long seed) { static_cast<Handle*>(p)->dd->rng().seed(seed); }
void dd_set_max_nodes(void* p, long long m) { static_cast<Handle*>(p)->dd->max_nodes = m; }
void dd_set_gc_min(void* p, long long m) { static_cast<Handle*>(p)->dd->set_gc_min(static_cast<size_t>(m)); }
const char* dd_last_error(void* p) { return static_cast<Handle*>(p)->err.c_str(); }
long long dd_live_nodes(void* p) { return static_cast<Handle*>(p)->dd->live_nodes(); }
long long dd_table_nodes(void* p) { return static_cast<Handle*>(p)->dd->table_nodes(); }

// m = [re00, im00, re01, im01, re10, im10, re11, im11]
int dd_apply1(void* p, int q, const double* m) {
    auto* h = static_cast<Handle*>(p);
    cplx U[4];
    read_mat(m, U);
    return guarded(h, [&] { h->dd->apply1(q, U); });
}

int dd_apply_ctrl(void* p, int c, int t, const double* m) {
    auto* h = static_cast<Handle*>(p);
    cplx U[4];
    read_mat(m, U);
    return guarded(h, [&] { h->dd->apply_controlled(c, t, U); });
}

int dd_swap(void* p, int a, int b) {
    auto* h = static_cast<Handle*>(p);
    const cplx X[4] = {0, 1, 1, 0};
    return guarded(h, [&] {
        h->dd->apply_controlled(a, b, X);
        h->dd->apply_controlled(b, a, X);
        h->dd->apply_controlled(a, b, X);
    });
}

int dd_measure(void* p, int q, int* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { *out = h->dd->measure(q); });
}

int dd_project(void* p, int q, int b, double* prob) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] {
        const double p1 = h->dd->prob_one(q);
        *prob = b ? p1 : 1.0 - p1;
        h->dd->project(q, b);
    });
}

int dd_sample(void* p, long long shots, char* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { h->dd->sample(shots, out); });
}

int dd_expectation(void* p, const char* pauli, double* re, double* im) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] {
        const cplx v = h->dd->expectation(pauli);
        *re = v.real();
        *im = v.imag();
    });
}

int dd_statevector(void* p, double* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { h->dd->statevector(out); });
}

}  // extern "C"
