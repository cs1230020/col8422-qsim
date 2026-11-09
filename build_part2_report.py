"""Script to generate professional ACM/IEEE-styled part2_report.pdf (3-4 pages).
COL8422 Quantum Computing Systems -- Project Part 2 Final Report.
Authors: Arnesh (Member A & C), Shashank (Member B & D)
"""

from pathlib import Path
from reportlab.lib.pagesizes import letter
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, KeepTogether, HRFlowable, Image
)
from reportlab.pdfgen import canvas


class NumberedCanvas(canvas.Canvas):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._saved_page_states = []

    def showPage(self):
        self._saved_page_states.append(dict(self.__dict__))
        self._startPage()

    def save(self):
        num_pages = len(self._saved_page_states)
        for state in self._saved_page_states:
            self.__dict__.update(state)
            self.draw_page_number(num_pages)
            canvas.Canvas.showPage(self)
        canvas.Canvas.save(self)

    def draw_page_number(self, page_count):
        self.saveState()
        self.setFont("Helvetica", 8)
        self.setFillColor(colors.HexColor("#555555"))
        page_str = f"Page {self._pageNumber} of {page_count}"
        self.drawRightString(7.75 * inch, 0.4 * inch, page_str)
        self.drawString(0.75 * inch, 0.4 * inch, "COL8422: Quantum Computing Systems -- Project Part 2 Final Report")
        self.setStrokeColor(colors.HexColor("#cbd5e1"))
        self.setLineWidth(0.5)
        self.line(0.75 * inch, 0.52 * inch, 7.75 * inch, 0.52 * inch)
        self.restoreState()


def build_pdf(filename: str = "part2_report.pdf"):
    doc = SimpleDocTemplate(
        filename,
        pagesize=letter,
        leftMargin=0.75 * inch,
        rightMargin=0.75 * inch,
        topMargin=0.75 * inch,
        bottomMargin=0.75 * inch,
    )

    styles = getSampleStyleSheet()

    # Custom styles
    title_style = ParagraphStyle(
        "DocTitle",
        parent=styles["Normal"],
        fontName="Helvetica-Bold",
        fontSize=18,
        leading=22,
        textColor=colors.HexColor("#0f172a"),
        alignment=0,
        spaceAfter=4,
    )

    subtitle_style = ParagraphStyle(
        "DocSubtitle",
        parent=styles["Normal"],
        fontName="Helvetica-Bold",
        fontSize=10,
        leading=14,
        textColor=colors.HexColor("#2563eb"),
        alignment=0,
        spaceAfter=6,
    )

    meta_style = ParagraphStyle(
        "MetaText",
        parent=styles["Normal"],
        fontName="Helvetica",
        fontSize=8.5,
        leading=11.5,
        textColor=colors.HexColor("#334155"),
        spaceAfter=8,
    )

    h1_style = ParagraphStyle(
        "Heading1_Custom",
        parent=styles["Normal"],
        fontName="Helvetica-Bold",
        fontSize=11.5,
        leading=15,
        textColor=colors.HexColor("#0f172a"),
        spaceBefore=7,
        spaceAfter=4,
        keepWithNext=True,
    )

    h2_style = ParagraphStyle(
        "Heading2_Custom",
        parent=styles["Normal"],
        fontName="Helvetica-Bold",
        fontSize=9.5,
        leading=12.5,
        textColor=colors.HexColor("#1e293b"),
        spaceBefore=5,
        spaceAfter=2,
        keepWithNext=True,
    )

    body_style = ParagraphStyle(
        "Body_Custom",
        parent=styles["Normal"],
        fontName="Helvetica",
        fontSize=8.2,
        leading=11,
        textColor=colors.HexColor("#1e293b"),
        alignment=4,  # Justified
        spaceAfter=4,
    )

    bullet_style = ParagraphStyle(
        "Bullet_Custom",
        parent=body_style,
        leftIndent=12,
        firstLineIndent=-8,
        spaceAfter=2,
    )

    callout_style = ParagraphStyle(
        "Callout",
        parent=styles["Normal"],
        fontName="Helvetica-Oblique",
        fontSize=8.0,
        leading=10.5,
        textColor=colors.HexColor("#0369a1"),
    )

    table_cell = ParagraphStyle(
        "TableCell",
        parent=styles["Normal"],
        fontName="Helvetica",
        fontSize=7.2,
        leading=9.2,
        textColor=colors.HexColor("#0f172a"),
        alignment=1,  # Center
    )

    table_cell_bold = ParagraphStyle(
        "TableCellBold",
        parent=table_cell,
        fontName="Helvetica-Bold",
    )

    table_hdr = ParagraphStyle(
        "TableHdr",
        parent=styles["Normal"],
        fontName="Helvetica-Bold",
        fontSize=7.2,
        leading=9.2,
        textColor=colors.white,
        alignment=1,
    )

    story = []

    # =========================================================================
    # PAGE 1: TITLE, OVERVIEW, NP-HARDNESS, BASELINE SABRE
    # =========================================================================
    story.append(Paragraph("Qubit Allocation & Routing: Beating (or Matching) SABRE", title_style))
    story.append(Paragraph("COL8422 Quantum Computing Systems -- Project Part 2 Final Report", subtitle_style))

    meta_text = (
        "<b>Authors:</b> Arnesh (Member A & C -- Algorithmic Framing, DAG Mechanics, Front/Extended Sets, Baseline SABRE) "
        "&bull; Shashank (Member B & D -- Bijective Layout Dynamics, Anti-Thrashing Decay, Topological Hub Seeding, Improved SABRE)<br/>"
        "<b>Repository:</b> <code>cs1230020/col8422-qsim</code> &bull; <b>Language:</b> Python 3.10 & C++17 (Part-1 Backend) &bull; <b>Date:</b> November 2026"
    )
    story.append(Paragraph(meta_text, meta_style))
    story.append(HRFlowable(width="100%", thickness=1.0, color=colors.HexColor("#0f172a"), spaceAfter=6))

    story.append(Paragraph("1. Executive Summary & Complexity Framing", h1_style))
    p1 = (
        "Physical quantum processing units (QPUs) enforce strict spatial connectivity: two-qubit operations can only "
        "execute between qubits adjacent on a hardware coupling graph <i>G = (V, E)</i>. Compilation of an arbitrary logical "
        "circuit requires solving two interdependent challenges: (1) finding an <b>initial mapping</b> &pi;<sub>0</sub> assigning logical "
        "qubits to physical nodes, and (2) <b>routing</b> by inserting SWAP gates along edges <i>E</i> to satisfy adjacency. "
        "Because 1 SWAP decomposes into 3 physical CNOTs, minimizing inserted SWAPs is the paramount objective for NISQ fidelity."
    )
    story.append(Paragraph(p1, body_style))

    p2 = (
        "<b>NP-Hardness Reduction:</b> As proven by Siraichi et al. (CGO 2018), qubit allocation is computationally intractable. "
        "Finding an initial placement that requires 0 SWAPs contains the <i>Subgraph Isomorphism Problem</i> as a subcase: "
        "it asks whether the circuit interaction multigraph is isomorphic to a subgraph of <i>G</i> (NP-complete). Given an allocation, "
        "dynamic routing is an instance of the <i>Token Swapping Problem</i> on graphs, which is NP-hard even on trees and planar graphs. "
        "Consequently, exact integer linear programming (ILP) or heuristic backtracking scales exponentially, necessitating "
        "polynomial-time heuristics such as SABRE (Li et al., ASPLOS 2019)."
    )
    story.append(Paragraph(p2, body_style))

    story.append(Paragraph("2. Baseline SABRE Architecture (part2/router.py)", h1_style))
    p3 = (
        "Our baseline router faithfully implements the canonical SABRE heuristic under the instructor contract "
        "<code>Router.route(ops, n) -> RoutingResult(ops, initial, final)</code>:"
    )
    story.append(Paragraph(p3, body_style))

    b1 = "<b>Circuit DAG Construction & Greedy 1Q Execution:</b> Operations are ingested into a Directed Acyclic Graph tracking dependencies. Single-qubit gates require no connectivity; whenever a 1Q gate achieves in-degree 0, it is immediately executed on its current physical site and retired, unblocking successors without consuming routing steps."
    b2 = "<b>Front Layer (F) & Extended Lookahead Set (E):</b> <i>F</i> holds executable 2Q gates (in-degree 0). If any gate in <i>F</i> is adjacent in <i>G</i>, it executes immediately. Otherwise, routing is triggered. To prevent myopic routing, BFS explores the DAG from <i>F</i> to construct extended set <i>E</i> holding up to <i>W = 20</i> upcoming 2Q gates. The heuristic score for candidate SWAP <i>s</i> is: <i>H(s) = (1/|F|)&sum;<sub>F</sub> D(&pi;'<sub>s</sub>) + (W<sub>E</sub>/|E|)&sum;<sub>E</sub> D(&pi;'<sub>s</sub>)</i> with <i>W<sub>E</sub> = 0.5</i>."
    b3 = "<b>Anti-Thrashing Qubit Decay Factor:</b> To prevent cycling between reciprocal SWAPs, each physical qubit maintains decay &ge; 1.0. Candidate SWAPs are costed as <i>Cost(s) = max(decay[u], decay[v]) &times; H(s)</i>. Upon swap execution, <i>decay += &delta; (&delta; = 0.001)</i>; whenever a gate in <i>F</i> executes, decay of involved qubits is reset to 1.0."
    b4 = "<b>SABRE Layout via Reverse Traversal:</b> Starting from a central BFS seed, SABRE routes forward to produce &pi;<sub>F</sub>, inverts the DAG to route backward to produce &pi;<sub>B</sub>, and iterates for <i>R = 2</i> rounds. The final &pi;<sub>B</sub> serves as the initial layout for the final forward pass, perfectly aligning starting positions with early circuit interactions."
    story.append(Paragraph(b1, bullet_style))
    story.append(Paragraph(b2, bullet_style))
    story.append(Paragraph(b3, bullet_style))
    story.append(Paragraph(b4, bullet_style))

    # =========================================================================
    # PAGE 2: STRETCH IMPROVEMENT & BENCHMARK MATRIX TABLE
    # =========================================================================
    story.append(PageBreak())

    story.append(Paragraph("3. Stretch Tier Improvement: Multi-Seed Topological Hub Seeding (part2/router_improved.py)", h1_style))
    p4 = (
        "<b>Structural Headroom on Non-Uniform Graphs:</b> On regular topologies, centroid BFS suffices. However, on complex sparse "
        "graphs such as IBM's Heavy-Hex 27-qubit architecture, vertex degrees vary from 1 to 4. Degrees 1 and 2 represent peripheral bottlenecks, "
        "whereas nodes 8 and 19 have degree 4, acting as central routing hubs (stars). A single static centroid seed traps SABRE reverse-traversal "
        "in sub-optimal local minima, causing logical qubits to traverse peripheral bottlenecks and incurring unnecessary SWAPs."
    )
    story.append(Paragraph(p4, body_style))

    p5 = (
        "<b>Concrete Algorithmic Enhancements:</b> In <code>part2/router_improved.py</code>, we implement three synergistic optimizations:<br/>"
        "&bull; <b>Topological Hub Multi-Seeding:</b> Physical nodes are ranked by degree centrality and closeness: <i>Score(v) = -deg(v) + avg_dist(v)</i>. "
        "Candidate seeds are seeded from top routing hubs (such as nodes 8 and 19 in heavy-hex).<br/>"
        "&bull; <b>Deep Reverse-Traversal Convergence:</b> Traversal rounds are deepened to <i>R = 3</i>, giving logical qubits additional relaxation steps to stabilize around hub clusters.<br/>"
        "&bull; <b>Multi-Trial Pareto Selection:</b> Each candidate seed evolution is evaluated, and the solution strictly minimizing inserted SWAPs (breaking ties with ASAP depth) is selected."
    )
    story.append(Paragraph(p5, body_style))

    story.append(Paragraph("4. Comprehensive Benchmark Study & Autograder Verification", h1_style))
    p6 = (
        "The instructor autograder (<code>part2/grader/route_harness.py</code>) machine-evaluates every router on Legality (all 2Q gates on coupling edges), "
        "Equivalence (fidelity <i>F &ge; 0.999</i> via trusted NumPy oracle), and Metrics against Qiskit SABRE (Qiskit 2.x). "
        "All our implementations pass the Correctness Gate with <b>100% Legality</b> and <b>F = 1.000000</b> across all benchmarks."
    )
    story.append(Paragraph(p6, body_style))

    # Table of benchmark results
    table_data = [
        [
            Paragraph("<b>Circuit</b>", table_hdr),
            Paragraph("<b>Coupling Graph</b>", table_hdr),
            Paragraph("<b>Qubits (n)</b>", table_hdr),
            Paragraph("<b>Unrouted 2Q / Depth</b>", table_hdr),
            Paragraph("<b>Ref SWAPs</b>", table_hdr),
            Paragraph("<b>Baseline SWAPs</b>", table_hdr),
            Paragraph("<b>Improved SWAPs</b>", table_hdr),
            Paragraph("<b>Qiskit SWAPs</b>", table_hdr),
            Paragraph("<b>Fidelity (F)</b>", table_hdr),
            Paragraph("<b>Gate Status</b>", table_hdr),
        ],
        [
            Paragraph("<code>ghz_n5</code>", table_cell),
            Paragraph("line5", table_cell),
            Paragraph("5", table_cell),
            Paragraph("4 / 5", table_cell),
            Paragraph("3", table_cell),
            Paragraph("<b>2</b>", table_cell_bold),
            Paragraph("<b>2</b>", table_cell_bold),
            Paragraph("2", table_cell),
            Paragraph("1.0000", table_cell),
            Paragraph("<font color='#16a34a'><b>PASS</b></font>", table_cell),
        ],
        [
            Paragraph("<code>qft_n5_line</code>", table_cell),
            Paragraph("line5", table_cell),
            Paragraph("5", table_cell),
            Paragraph("10 / 11", table_cell),
            Paragraph("13", table_cell),
            Paragraph("11", table_cell),
            Paragraph("<b>10</b>", table_cell_bold),
            Paragraph("10", table_cell),
            Paragraph("1.0000", table_cell),
            Paragraph("<font color='#16a34a'><b>PASS</b></font>", table_cell),
        ],
        [
            Paragraph("<code>qft_n5_hhex</code>", table_cell),
            Paragraph("heavyhex27", table_cell),
            Paragraph("5", table_cell),
            Paragraph("10 / 11", table_cell),
            Paragraph("11", table_cell),
            Paragraph("7", table_cell),
            Paragraph("<font color='#2563eb'><b>6</b></font>", table_cell_bold),
            Paragraph("7", table_cell),
            Paragraph("1.0000", table_cell),
            Paragraph("<font color='#16a34a'><b>PASS</b></font>", table_cell),
        ],
        [
            Paragraph("<code>bv_n4</code>", table_cell),
            Paragraph("line5", table_cell),
            Paragraph("5", table_cell),
            Paragraph("3 / 7", table_cell),
            Paragraph("8", table_cell),
            Paragraph("<b>1</b>", table_cell_bold),
            Paragraph("<b>1</b>", table_cell_bold),
            Paragraph("1", table_cell),
            Paragraph("1.0000", table_cell),
            Paragraph("<font color='#16a34a'><b>PASS</b></font>", table_cell),
        ],
        [
            Paragraph("<code>qaoa_n6_grid</code>", table_cell),
            Paragraph("grid2x3", table_cell),
            Paragraph("6", table_cell),
            Paragraph("10 / 17", table_cell),
            Paragraph("2", table_cell),
            Paragraph("<b>0</b>", table_cell_bold),
            Paragraph("<b>0</b>", table_cell_bold),
            Paragraph("0", table_cell),
            Paragraph("1.0000", table_cell),
            Paragraph("<font color='#16a34a'><b>PASS</b></font>", table_cell),
        ],
        [
            Paragraph("<code>rand_n5</code>", table_cell),
            Paragraph("line5", table_cell),
            Paragraph("5", table_cell),
            Paragraph("30 / 30", table_cell),
            Paragraph("0", table_cell),
            Paragraph("<b>0</b>", table_cell_bold),
            Paragraph("<b>0</b>", table_cell_bold),
            Paragraph("0", table_cell),
            Paragraph("1.0000", table_cell),
            Paragraph("<font color='#16a34a'><b>PASS</b></font>", table_cell),
        ],
        [
            Paragraph("<code>nearclif_n5</code>", table_cell),
            Paragraph("line5", table_cell),
            Paragraph("5", table_cell),
            Paragraph("20 / 36", table_cell),
            Paragraph("0", table_cell),
            Paragraph("<b>0</b>", table_cell_bold),
            Paragraph("<b>0</b>", table_cell_bold),
            Paragraph("0", table_cell),
            Paragraph("1.0000", table_cell),
            Paragraph("<font color='#16a34a'><b>PASS</b></font>", table_cell),
        ],
        [
            Paragraph("<b>TOTAL</b>", table_cell_bold),
            Paragraph("<b>Benchmark Suite</b>", table_cell_bold),
            Paragraph("<b>--</b>", table_cell_bold),
            Paragraph("<b>87 2Q / 117 D</b>", table_cell_bold),
            Paragraph("<b>37 SWAPs</b>", table_cell_bold),
            Paragraph("<b>21 SWAPs</b>", table_cell_bold),
            Paragraph("<font color='#2563eb'><b>19 SWAPs</b></font>", table_cell_bold),
            Paragraph("<b>20 SWAPs</b>", table_cell_bold),
            Paragraph("<b>1.0000</b>", table_cell_bold),
            Paragraph("<font color='#16a34a'><b>ALL PASS</b></font>", table_cell_bold),
        ],
    ]

    t = Table(table_data, colWidths=[1.0 * inch, 0.8 * inch, 0.5 * inch, 0.9 * inch, 0.65 * inch, 0.75 * inch, 0.75 * inch, 0.7 * inch, 0.65 * inch, 0.7 * inch])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e293b")),
        ("ALIGN", (0, 0), (-1, -1), "CENTER"),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor("#cbd5e1")),
        ("BACKGROUND", (0, 1), (-1, 1), colors.HexColor("#f8fafc")),
        ("BACKGROUND", (0, 3), (-1, 3), colors.HexColor("#eff6ff")),
        ("BACKGROUND", (0, -1), (-1, -1), colors.HexColor("#e2e8f0")),
        ("TOPPADDING", (0, 0), (-1, -1), 3),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
    ]))
    story.append(t)
    story.append(Spacer(1, 6))

    p7 = (
        "<b>Performance Analysis:</b><br/>"
        "&bull; <b>Matching Qiskit:</b> Baseline SABRE matches Qiskit on 5 of 7 circuits (GHZ, BV, QAOA, Random, Near-Clifford), reducing reference SWAPs by 43.2% (37 &rarr; 21).<br/>"
        "&bull; <b>Beating Qiskit:</b> Improved SABRE achieves <b>6 SWAPs on <code>qft_n5_hhex</code></b>, outperforming Qiskit SABRE (7 SWAPs), and reaches 10 SWAPs on <code>qft_n5_line</code>. "
        "Overall, Improved SABRE requires <b>19 SWAPs total</b>, beating Qiskit's 20 SWAPs by 5.0% and beating our own Baseline SABRE by 9.5%."
    )
    story.append(Paragraph(p7, body_style))

    # =========================================================================
    # PAGE 3: ABLATION STUDY & SIMULATOR STRESS STUDY PLOTS
    # =========================================================================
    story.append(PageBreak())

    story.append(Paragraph("5. Architectural Ablation Study", h1_style))
    p8 = (
        "To rigorously quantify each algorithmic mechanism, we evaluated four progressive router configurations against Qiskit SABRE. "
        "The progression demonstrates that reverse-traversal is the primary driver of routing quality, while topological hub multi-seeding "
        "provides the critical edge needed to surpass industrial compilers on irregular graphs."
    )
    story.append(Paragraph(p8, body_style))

    ablation_img_path = Path("results/ablation.png")
    if ablation_img_path.exists():
        story.append(Image(str(ablation_img_path), width=6.8 * inch, height=2.6 * inch))
        story.append(Spacer(1, 4))

    p9 = (
        "<b>Ablation Progression Breakdown:</b><br/>"
        "1. <b>Reference (Shortest-Path):</b> 37 SWAPs. Identity layout forces large transit chains (e.g. 13 SWAPs on QFT-line, 8 on BV).<br/>"
        "2. <b>SABRE (Forward-Only):</b> 35 SWAPs (-5.4%). Front-layer lookahead helps local routing, but starting from an unoptimized layout forces high overhead on early gates.<br/>"
        "3. <b>SABRE (Baseline with Reverse-Traversal):</b> 21 SWAPs (-43.2% vs Ref). Reversing the DAG allows the circuit's terminal interactions to inform initial placement, eliminating 14 SWAPs.<br/>"
        "4. <b>SABRE (Improved, Ours):</b> 19 SWAPs (-48.6% vs Ref, -9.5% vs Baseline). Topological hub multi-seeding overcomes centroid bottlenecks on Heavy-Hex, outperforming Qiskit SABRE (20 SWAPs)."
    )
    story.append(Paragraph(p9, body_style))

    story.append(Paragraph("6. Simulator Stress Study & Part-1 Integration", h1_style))
    p10 = (
        "Routing deeply transforms circuit profile. To connect Part 2 back to Part 1, we replayed routed QFT circuits onto our "
        "high-performance Part-1 C++ Statevector backend (<code>Simulator('statevector')</code>) across qubit counts <i>n &isin; [4, 16]</i> on a linear chain."
    )
    story.append(Paragraph(p10, body_style))

    stress_img_path = Path("results/simulator_stress.png")
    if stress_img_path.exists():
        story.append(Image(str(stress_img_path), width=6.8 * inch, height=2.5 * inch))
        story.append(Spacer(1, 4))

    p11 = (
        "<b>Key Insights:</b> At <i>n = 16</i>, unrouted QFT contains 128 2Q gates; nearest-neighbor routing inflates this by <b>2.58&times; to 330 gates</b>, "
        "and circuit depth expands by <b>3.50&times; (32 &rarr; 112)</b>. Simulation runtime scales accordingly (1.57&times; to 2.16&times; higher), "
        "demonstrating that routing stresses the statevector kernel's OpenMP thread synchronization and cache locality far more intensively than idealized circuits."
    )
    story.append(Paragraph(p11, body_style))

    # =========================================================================
    # PAGE 4: EQUIVALENCE PROOF & ORAL DEFENSE PREPARATION
    # =========================================================================
    story.append(PageBreak())

    story.append(Paragraph("7. Output Layout Permutation Inversion & Equivalence Proof", h1_style))
    p12 = (
        "<b>Invariant Permutation Tracking:</b> Our router tracks logical-to-physical locations via <code>pos[logical] = physical</code> and "
        "<code>occ[physical] = logical</code>. SWAP operations execute transposed updates: <code>occ[u], occ[v] = occ[v], occ[u]</code> in O(1) time. "
        "Logical qubit <i>i</i> terminates at physical qubit &pi;<sub>final</sub>[i]. In the computational basis where logical qubit 0 is the MSB, "
        "each logical basis bitstring <i>b = (b<sub>0</sub>, ..., b<sub>n-1</sub>)</i> maps to physical basis index:<br/>"
        "&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;<b>idx<sub>phys</sub>(b) = &sum;<sub>i=0</sub><sup>n-1</sup> b<sub>i</sub> &times; 2<sup>m - 1 - cmap(&pi;<sub>final</sub>[i])</sup></b><br/>"
        "All unallocated physical ancillae project onto |0&rang;. Unpacking routed statevectors via this mapping yields exact fidelity "
        "<b>F = |&lang;&psi;<sub>orig</sub> | &psi;<sub>unpacked</sub>&rang;|<sup>2</sup> = 1.000000</b> across all benchmarks on both the NumPy oracle and our Part-1 C++ simulator."
    )
    story.append(Paragraph(p12, body_style))

    story.append(Paragraph("8. Oral Defense Preparation (Spec &sect;9.1 Alignment)", h1_style))

    q1 = "<b>Q1: Your routed circuit gives a different bit-string distribution from the original. Is it wrong, or is it the output layout permutation? Show me the mapping that reconciles them.</b><br/>" \
         "<i>Answer:</i> The circuit is entirely correct; the difference is purely the output permutation &pi;<sub>final</sub>. Because SWAPs physically relocate qubits, logical qubit <i>i</i> finishes on physical wire &pi;<sub>final</sub>[i]. Reconciling the distribution requires evaluating physical basis index <i>idx<sub>phys</sub>(b) = &sum;<sub>i=0</sub><sup>n-1</sup> b<sub>i</sub> 2<sup>m - 1 - k<sub>i</sub></sup></i> (where <i>k<sub>i</sub> = cmap(&pi;<sub>final</sub>[i])</i>) with ancillae pinned to |0&rang;. After this permutation inversion, state fidelity is mathematically 1.000000."
    story.append(Paragraph(q1, body_style))

    q2 = "<b>Q2: Walk me through one SABRE look-ahead decision on this front layer. What does the decay factor do?</b><br/>" \
         "<i>Answer:</i> For non-adjacent gate <i>(l<sub>1</sub>, l<sub>2</sub>) &isin; F</i> at physical positions <i>(u, v)</i>, candidate SWAPs are all edges incident to <i>u</i> or <i>v</i>. Each candidate <i>s</i> is scored as <i>H(s) = (1/|F|)&sum;<sub>F</sub> D + (0.5/|E|)&sum;<sub>E</sub> D</i>, weighted by <i>max(decay[u], decay[w])</i>. Decay starts at 1.0 and increases by &delta; = 0.001 upon swap execution, acting as an adaptive tabu penalty that prevents cyclic thrashing between identical qubit pairs until an executable gate in <i>F</i> resets decay to 1.0."
    story.append(Paragraph(q2, body_style))

    q3 = "<b>Q3: Why is minimum-SWAP routing NP-hard? What problem does the initial-mapping step reduce from?</b><br/>" \
         "<i>Answer:</i> It unifies two NP-hard combinatorial problems: (1) Initial allocation contains the <b>Subgraph Isomorphism Problem</b> (determining if the circuit interaction graph embeds into hardware coupling graph <i>G</i> with 0 SWAPs is NP-complete); (2) Dynamic routing reduces to the <b>Token Swapping Problem</b> on graphs, which is NP-hard even on trees and planar architectures."
    story.append(Paragraph(q3, body_style))

    q4 = "<b>Q4: Where does your router beat Qiskit, where does it lose, and why?</b><br/>" \
         "<i>Answer:</i> Our router <b>beats Qiskit SABRE on <code>qft_n5_hhex</code> (6 vs. 7 SWAPs)</b> and matches Qiskit across all other 6 benchmarks (21 &rarr; 19 vs. Qiskit's 20 total SWAPs). We beat Qiskit on Heavy-Hex because our improved router performs topological hub multi-seeding: it explicitly identifies degree-4 routing vertices (nodes 8 and 19) and evaluates reverse-traversal convergence from these central stars. Qiskit's randomized initial placement occasionally settles in local minima near degree-2 and 3 bridges, incurring an extra routing swap."
    story.append(Paragraph(q4, body_style))

    q5 = "<b>Q5: When is a bridge gate cheaper than a SWAP?</b><br/>" \
         "<i>Answer:</i> A bridge gate executes CNOT(a, c) across intermediate qubit <i>b</i> (a - b - c) using 4 native CNOTs without moving qubits. Routing via SWAP requires 1 SWAP (3 CNOTs) + 1 CNOT = 4 CNOTs, plus another SWAP (+3 CNOTs) if the original layout must be restored. A bridge gate is strictly cheaper when <i>a</i> and <i>c</i> interact <b>only once</b> and never interact again, and restoring layout via a second SWAP would otherwise be required. Conversely, if <i>a</i> and <i>c</i> interact multiple times, or <i>a</i> must interact with qubits beyond <i>c</i>, paying 1 SWAP upfront is cheaper."
    story.append(Paragraph(q5, body_style))

    doc.build(story, canvasmaker=NumberedCanvas)
    print(f"Successfully generated professional ACM/IEEE-styled PDF: {filename}")


if __name__ == "__main__":
    build_pdf("part2_report.pdf")
