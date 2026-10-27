// COL8422 — Stabilizer backend kernel (Member B)
//
// Representation
// --------------
// 1. An Aaronson–Gottesman tableau ("frame"): n destabilizers D_0..D_{n-1}
//    (rows 0..n-1) and n stabilizers S_0..S_{n-1} (rows n..2n-1), each a
//    Hermitian Pauli with a sign bit. Stored column-major and bit-packed:
//    column q holds the x (resp. z) bit of every row, so a Clifford gate on
//    qubit q only touches that column -> O(n/64) word operations per gate.
//    The frame state |phi> is the +1 eigenstate of every S_i.
//
// 2. A sparse superposition over the frame's basis (near-Clifford extension):
//        |psi> = sum_x alpha_x D^x |phi>,   D^x = prod_{i: x_i=1} D_i
//    The vectors D^x|phi> are orthonormal (D^x|phi> is the stabilizer state
//    with signs (-1)^{x_i} on S_i). A Clifford U maps D_i -> U D_i U^dagger,
//    i.e. the tableau update, so Clifford gates never touch the coefficients.
//    A pure stabilizer state is the single term {x = 0 : 1}.
//
// Pauli decomposition (used by T, measurement and expectation)
// ------------------------------------------------------------
// Any Pauli P can be written P = lambda * D^d * S^s with
//     d_i = 1  iff  P anticommutes with S_i,
//     s_i = 1  iff  P anticommutes with D_i,
// and lambda in {1, i, -1, -i}. Since S^s|phi> = |phi> and S_i anticommutes
// only with D_i:
//     P D^x |phi> = lambda * (-1)^{s.x} * D^{x xor d} |phi>.
//
// T gate:   T = e^{i pi/8} (cos(pi/8) I - i sin(pi/8) Z)  -> each term splits
//           into x and x xor d, so the number of terms at most doubles.
// Global phase is not tracked (it is unobservable through the interface).

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <random>
#include <string>
#include <utility>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace {

using u64 = std::uint64_t;
using cplx = std::complex<double>;

constexpr double kPruneEps = 1e-14;  // drop coefficients smaller than this

inline int popc(u64 v) { return __builtin_popcountll(v); }
inline int words_for(int bits) { return (bits + 63) / 64; }
inline bool getbit(const u64* v, int i) { return (v[i >> 6] >> (i & 63)) & 1ULL; }
inline void flipbit(u64* v, int i) { v[i >> 6] ^= 1ULL << (i & 63); }
inline void setbit(u64* v, int i, bool b) {
    if (b) v[i >> 6] |= 1ULL << (i & 63);
    else v[i >> 6] &= ~(1ULL << (i & 63));
}

cplx ipow(int m) {
    switch (((m % 4) + 4) % 4) {
        case 0: return {1, 0};
        case 1: return {0, 1};
        case 2: return {-1, 0};
        default: return {0, -1};
    }
}

// ---------------------------------------------------------------------------
// Pauli operator in row-major form: P = i^e * prod_j sigma(x_j, z_j),
// where (x,z) = (0,0) I, (1,0) X, (1,1) Y, (0,1) Z.
// ---------------------------------------------------------------------------
struct Pauli {
    std::vector<u64> x, z;
    int e = 0;  // phase exponent of i, mod 4
    Pauli() = default;
    explicit Pauli(int nwords) : x(nwords, 0), z(nwords, 0), e(0) {}
};

// a <- a * b, tracking the phase. Per qubit the product of single-qubit
// Paulis contributes +i for XY, YZ, ZX and -i for YX, ZY, XZ (this is the
// g-function of Aaronson–Gottesman, evaluated 64 qubits at a time).
void mul_into(Pauli& a, const Pauli& b) {
    int plus = 0, minus = 0;
    for (size_t w = 0; w < a.x.size(); ++w) {
        const u64 x1 = a.x[w], z1 = a.z[w], x2 = b.x[w], z2 = b.z[w];
        const u64 X1 = x1 & ~z1, Y1 = x1 & z1, Z1 = ~x1 & z1;
        const u64 X2 = x2 & ~z2, Y2 = x2 & z2, Z2 = ~x2 & z2;
        plus += popc((X1 & Y2) | (Y1 & Z2) | (Z1 & X2));
        minus += popc((X1 & Z2) | (Y1 & X2) | (Z1 & Y2));
        a.x[w] = x1 ^ x2;
        a.z[w] = z1 ^ z2;
    }
    a.e = (((a.e + b.e + plus - minus) % 4) + 4) % 4;
}

bool anticommute(const Pauli& a, const Pauli& b) {
    int c = 0;
    for (size_t w = 0; w < a.x.size(); ++w)
        c += popc((a.x[w] & b.z[w]) ^ (a.z[w] & b.x[w]));
    return c & 1;
}

Pauli single_z(int n, int q) {
    Pauli p(words_for(n));
    flipbit(p.z.data(), q);
    return p;
}

// ---------------------------------------------------------------------------
// Tableau (column-major, bit-packed)
// ---------------------------------------------------------------------------
struct Tableau {
    int n = 0;
    int RW = 0;               // words per column (covers 2n rows)
    std::vector<u64> X, Z;    // X[q*RW + w]: x bits of column q
    std::vector<u64> R;       // sign bits, one per row

    void init(int n_) {
        n = n_;
        RW = words_for(2 * n);
        X.assign(static_cast<size_t>(n) * RW, 0);
        Z.assign(static_cast<size_t>(n) * RW, 0);
        R.assign(RW, 0);
        for (int i = 0; i < n; ++i) {
            setbit(xc(i), i, true);      // D_i = X_i
            setbit(zc(i), n + i, true);  // S_i = Z_i
        }
    }

    u64* xc(int q) { return &X[static_cast<size_t>(q) * RW]; }
    u64* zc(int q) { return &Z[static_cast<size_t>(q) * RW]; }
    const u64* xc(int q) const { return &X[static_cast<size_t>(q) * RW]; }
    const u64* zc(int q) const { return &Z[static_cast<size_t>(q) * RW]; }
    bool xbit(int q, int row) const { return getbit(xc(q), row); }
    bool sign(int row) const { return getbit(R.data(), row); }

    // ---- Clifford gates: update every row's (x, z, r) at the touched columns.
    void h(int a) {
        u64 *x = xc(a), *z = zc(a);
        for (int w = 0; w < RW; ++w) {
            R[w] ^= x[w] & z[w];
            std::swap(x[w], z[w]);
        }
    }
    void s(int a) {  // X -> Y, Y -> -X
        u64 *x = xc(a), *z = zc(a);
        for (int w = 0; w < RW; ++w) {
            R[w] ^= x[w] & z[w];
            z[w] ^= x[w];
        }
    }
    void sdg(int a) {  // X -> -Y, Y -> X
        u64 *x = xc(a), *z = zc(a);
        for (int w = 0; w < RW; ++w) {
            R[w] ^= x[w] & ~z[w];
            z[w] ^= x[w];
        }
    }
    void px(int a) { const u64* z = zc(a); for (int w = 0; w < RW; ++w) R[w] ^= z[w]; }
    void pz(int a) { const u64* x = xc(a); for (int w = 0; w < RW; ++w) R[w] ^= x[w]; }
    void py(int a) {
        const u64 *x = xc(a), *z = zc(a);
        for (int w = 0; w < RW; ++w) R[w] ^= x[w] ^ z[w];
    }
    void cx(int a, int b) {
        u64 *xa = xc(a), *za = zc(a), *xb = xc(b), *zb = zc(b);
        for (int w = 0; w < RW; ++w) {
            R[w] ^= xa[w] & zb[w] & ~(xb[w] ^ za[w]);
            xb[w] ^= xa[w];
            za[w] ^= zb[w];
        }
    }
    void cz(int a, int b) {
        u64 *xa = xc(a), *za = zc(a), *xb = xc(b), *zb = zc(b);
        for (int w = 0; w < RW; ++w) {
            R[w] ^= xa[w] & xb[w] & (za[w] ^ zb[w]);
            za[w] ^= xb[w];
            zb[w] ^= xa[w];
        }
    }
    void swap_q(int a, int b) {
        std::swap_ranges(xc(a), xc(a) + RW, xc(b));
        std::swap_ranges(zc(a), zc(a) + RW, zc(b));
    }

    // ---- Row access (O(n) bit gathers; only used by measurement / decomposition)
    Pauli row(int i) const {
        Pauli p(words_for(n));
        for (int q = 0; q < n; ++q) {
            if (getbit(xc(q), i)) flipbit(p.x.data(), q);
            if (getbit(zc(q), i)) flipbit(p.z.data(), q);
        }
        p.e = sign(i) ? 2 : 0;
        return p;
    }
    // Rows always hold Hermitian Paulis, so p.e must be 0 or 2.
    void set_row(int i, const Pauli& p) {
        for (int q = 0; q < n; ++q) {
            setbit(xc(q), i, getbit(p.x.data(), q));
            setbit(zc(q), i, getbit(p.z.data(), q));
        }
        setbit(R.data(), i, p.e == 2);
    }
};

// ---------------------------------------------------------------------------
// Sparse coefficient table: key = n-bit vector x (W words), value = alpha_x.
// Open addressing with linear probing.
// ---------------------------------------------------------------------------
struct Terms {
    int W = 1;
    size_t cap = 0, count = 0;
    std::vector<u64> keys;
    std::vector<cplx> amps;
    std::vector<uint8_t> used;

    void init(int W_, size_t cap_hint = 16) {
        W = W_;
        cap = 16;
        while (cap < cap_hint) cap <<= 1;
        count = 0;
        keys.assign(cap * W, 0);
        amps.assign(cap, cplx(0, 0));
        used.assign(cap, 0);
    }
    static u64 mix(u64 h) {  // splitmix64 finalizer
        h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
        h ^= h >> 27; h *= 0x94d049bb133111ebULL;
        h ^= h >> 31;
        return h;
    }
    size_t slot_of(const u64* k) const {
        u64 h = 0x9E3779B97F4A7C15ULL;
        for (int w = 0; w < W; ++w) h = mix(h ^ k[w]);
        return static_cast<size_t>(h) & (cap - 1);
    }
    bool same(size_t i, const u64* k) const {
        return std::memcmp(&keys[i * W], k, sizeof(u64) * W) == 0;
    }
    void grow() {
        Terms t;
        t.init(W, cap * 2);
        for (size_t i = 0; i < cap; ++i)
            if (used[i]) t.ref(&keys[i * W]) = amps[i];
        *this = std::move(t);
    }
    cplx& ref(const u64* k) {
        if ((count + 1) * 2 > cap) grow();
        size_t i = slot_of(k);
        while (used[i]) {
            if (same(i, k)) return amps[i];
            i = (i + 1) & (cap - 1);
        }
        used[i] = 1;
        std::memcpy(&keys[i * W], k, sizeof(u64) * W);
        amps[i] = cplx(0, 0);
        ++count;
        return amps[i];
    }
    const cplx* find(const u64* k) const {
        size_t i = slot_of(k);
        while (used[i]) {
            if (same(i, k)) return &amps[i];
            i = (i + 1) & (cap - 1);
        }
        return nullptr;
    }
    template <class F> void for_each(F&& f) const {
        for (size_t i = 0; i < cap; ++i)
            if (used[i]) f(&keys[i * W], amps[i]);
    }
    template <class F> void for_each_mut(F&& f) {
        for (size_t i = 0; i < cap; ++i)
            if (used[i]) f(&keys[i * W], amps[i]);
    }
    double norm2() const {
        double s = 0;
        for_each([&](const u64*, const cplx& a) { s += std::norm(a); });
        return s;
    }
    // Copy without tiny coefficients, optionally rescaling.
    Terms pruned(double scale = 1.0) const {
        Terms t;
        t.init(W, count * 2 + 2);
        for_each([&](const u64* k, const cplx& a) {
            if (std::abs(a) > kPruneEps) t.ref(k) = a * scale;
        });
        return t;
    }
};

inline bool parity_and(const u64* a, const std::vector<u64>& b) {
    int c = 0;
    for (size_t w = 0; w < b.size(); ++w) c += popc(a[w] & b[w]);
    return c & 1;
}
inline bool all_zero(const std::vector<u64>& v) {
    for (u64 w : v) if (w) return false;
    return true;
}

// P = i^m * D^d * S^s in the current frame.
struct Decomp {
    std::vector<u64> d, s;  // n bits each
    int m = 0;
};

Decomp decompose_given(const Tableau& T, const Pauli& P,
                       std::vector<u64> d, std::vector<u64> s) {
    const int n = T.n;
    Pauli Q(words_for(n));
    for (int i = 0; i < n; ++i)
        if (getbit(d.data(), i)) mul_into(Q, T.row(i));
    for (int i = 0; i < n; ++i)
        if (getbit(s.data(), i)) mul_into(Q, T.row(n + i));
    Decomp out;
    out.d = std::move(d);
    out.s = std::move(s);
    out.m = (((P.e - Q.e) % 4) + 4) % 4;
    return out;
}

Decomp decompose(const Tableau& T, const Pauli& P) {
    const int n = T.n, W = words_for(n);
    std::vector<u64> d(W, 0), s(W, 0);
    for (int i = 0; i < n; ++i) {
        if (anticommute(P, T.row(n + i))) flipbit(d.data(), i);
        if (anticommute(P, T.row(i))) flipbit(s.data(), i);
    }
    return decompose_given(T, P, std::move(d), std::move(s));
}

// Fast path for P = Z_q: anticommutation with a row is just its x bit at q.
Decomp decompose_z(const Tableau& T, int q) {
    const int n = T.n, W = words_for(n);
    std::vector<u64> d(W, 0), s(W, 0);
    for (int i = 0; i < n; ++i) {
        if (T.xbit(q, n + i)) flipbit(d.data(), i);
        if (T.xbit(q, i)) flipbit(s.data(), i);
    }
    return decompose_given(T, single_z(n, q), std::move(d), std::move(s));
}

// ---------------------------------------------------------------------------
// Simulator state
// ---------------------------------------------------------------------------
enum Status { OK = 0, ERR_TERM_LIMIT = -1, ERR_INTERNAL = -2, ERR_ZERO_PROB = -3 };

struct State {
    int n = 0;
    Tableau T;
    Terms terms;
    long long max_terms = 1LL << 24;
    std::mt19937_64 rng;
    std::string err;

    void reset(int n_) {
        n = n_;
        T.init(n);
        terms.init(words_for(n));
        std::vector<u64> zero(words_for(n), 0);
        terms.ref(zero.data()) = cplx(1, 0);
    }
    double uniform() { return std::uniform_real_distribution<double>(0.0, 1.0)(rng); }

    // diag(1, e^{i sigma pi/4}) on qubit q  (sigma = +1: T, -1: T^dagger)
    int phase_pi4(int q, int sigma) {
        Decomp D = decompose_z(T, q);
        const cplx lam = ipow(D.m);
        const double c = std::cos(M_PI / 8), sn = std::sin(M_PI / 8);
        const cplx a0(c, 0);
        const cplx a1 = cplx(0, -sigma * sn) * lam;
        if (all_zero(D.d)) {
            // Z_q is (up to sign) a stabilizer: every basis vector is an eigenvector.
            terms.for_each_mut([&](const u64* k, cplx& a) {
                a *= a0 + (parity_and(k, D.s) ? -a1 : a1);
            });
            return OK;
        }
        Terms nt;
        nt.init(terms.W, terms.count * 4 + 4);
        std::vector<u64> y(terms.W);
        terms.for_each([&](const u64* k, const cplx& a) {
            nt.ref(k) += a0 * a;
            for (int w = 0; w < terms.W; ++w) y[w] = k[w] ^ D.d[w];
            nt.ref(y.data()) += (parity_and(k, D.s) ? -a1 : a1) * a;
        });
        terms = nt.pruned();
        if (static_cast<long long>(terms.count) > max_terms) {
            err = "near-Clifford term limit exceeded (" + std::to_string(terms.count) +
                  " terms > " + std::to_string(max_terms) + "); too many T gates";
            return ERR_TERM_LIMIT;
        }
        return OK;
    }

    cplx expectation(const Pauli& P) const {
        Decomp D = decompose(T, P);
        const cplx lam = ipow(D.m);
        cplx acc(0, 0);
        double tot = 0;
        if (all_zero(D.d)) {
            terms.for_each([&](const u64* k, const cplx& a) {
                const double p = std::norm(a);
                tot += p;
                acc += parity_and(k, D.s) ? -p : p;
            });
        } else {
            std::vector<u64> y(terms.W);
            terms.for_each([&](const u64* k, const cplx& a) {
                tot += std::norm(a);
                for (int w = 0; w < terms.W; ++w) y[w] = k[w] ^ D.d[w];
                const cplx* b = terms.find(y.data());
                if (b) acc += (parity_and(k, D.s) ? -1.0 : 1.0) * std::conj(*b) * a;
            });
        }
        return lam * acc / tot;
    }

    double prob_zero(int q) const {
        double p0 = 0.5 * (1.0 + expectation(single_z(n, q)).real());
        if (p0 < 1e-12) p0 = 0;
        if (p0 > 1 - 1e-12) p0 = 1;
        return p0;
    }

    // Project onto Z_q = (-1)^b and renormalise. Caller guarantees p_b > 0.
    int project(int q, int b) {
        const int W = terms.W;
        // Stabilizer anticommuting with Z_q?
        int p = -1;
        for (int i = 0; i < n; ++i)
            if (T.xbit(q, n + i)) { p = i; break; }

        if (p < 0) {
            // Deterministic in the frame: Z_q = lam * S^s, so Z_q D^x|phi> =
            // lam (-1)^{s.x} D^x|phi>. Keep the terms with eigenvalue (-1)^b.
            Decomp D = decompose_z(T, q);
            const double lam = ipow(D.m).real();
            const double want = b ? -1.0 : 1.0;
            Terms nt;
            nt.init(W, terms.count * 2 + 2);
            double kept = 0;
            terms.for_each([&](const u64* k, const cplx& a) {
                const double ev = parity_and(k, D.s) ? -lam : lam;
                if (ev == want) { nt.ref(k) = a; kept += std::norm(a); }
            });
            if (kept <= 1e-24) return ERR_ZERO_PROB;
            terms = nt.pruned(1.0 / std::sqrt(kept));
            return OK;
        }

        // Random case: change frame exactly as Aaronson–Gottesman do, then map
        // every old basis vector onto one new basis vector (with a phase).
        const Pauli oldD = T.row(p), oldS = T.row(n + p);
        std::vector<u64> A(W, 0);  // destabilizers (!= p) anticommuting with Z_q
        for (int i = 0; i < n; ++i)
            if (i != p && T.xbit(q, i)) flipbit(A.data(), i);

        for (int i = 0; i < 2 * n; ++i) {
            if (i == p || i == n + p || !T.xbit(q, i)) continue;
            Pauli r = T.row(i);
            mul_into(r, oldS);  // commuting Hermitian Paulis -> real sign
            if (r.e & 1) { err = "internal: non-Hermitian rowsum"; return ERR_INTERNAL; }
            T.set_row(i, r);
        }
        T.set_row(p, oldS);
        Pauli zq = single_z(n, q);
        zq.e = b ? 2 : 0;
        T.set_row(n + p, zq);

        // R such that  Pi_b D_p |phi> = R |phi'> / sqrt(2)
        Pauli R = oldD;
        if (getbit(oldD.x.data(), q)) mul_into(R, oldS);
        Decomp DR = decompose(T, R);
        const cplx lamR = ipow(DR.m);

        // Pi_b D^x |phi> = (1/sqrt2) * |x'>'                         if x_p = 0
        //               = (1/sqrt2) * (-1)^{x.A} lamR * |x' ^ r>'      if x_p = 1
        Terms nt;
        nt.init(W, terms.count * 2 + 2);
        std::vector<u64> y(W);
        const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
        terms.for_each([&](const u64* k, const cplx& a) {
            std::memcpy(y.data(), k, sizeof(u64) * W);
            setbit(y.data(), p, false);
            cplx f = a * inv_sqrt2;
            if (getbit(k, p)) {
                if (parity_and(k, A)) f = -f;
                f *= lamR;
                for (int w = 0; w < W; ++w) y[w] ^= DR.d[w];
            }
            nt.ref(y.data()) += f;
        });
        const double pb = nt.norm2();
        if (pb <= 1e-24) return ERR_ZERO_PROB;
        terms = nt.pruned(1.0 / std::sqrt(pb));
        return OK;
    }

    int measure(int q, int* outcome) {
        const double p0 = prob_zero(q);
        int b = (uniform() < p0) ? 0 : 1;
        if (p0 == 0) b = 1;
        if (p0 == 1) b = 0;
        int rc = project(q, b);
        if (rc != OK) return rc;
        *outcome = b;
        return OK;
    }

    // ---- Sampling for a single-term (pure stabilizer) state ---------------
    // Run AG measurement of every qubit once, symbolically: each random
    // outcome is a fresh random bit v_k and every sign is an affine function
    // of those bits (bit 0 of a sign vector = constant term). Each shot is
    // then just a random assignment of the v_k: O(n^2/64) per shot.
    void sample_affine(long long shots, char* out) {
        const int NW = words_for(n), AW = words_for(n + 1);
        std::vector<Pauli> rows(2 * n);
        std::vector<std::vector<u64>> sg(2 * n, std::vector<u64>(AW, 0));
        const u64* key = nullptr;
        terms.for_each([&](const u64* k, const cplx&) { key = k; });
        for (int i = 0; i < 2 * n; ++i) {
            rows[i] = T.row(i);
            rows[i].e = 0;
            if (T.sign(i)) flipbit(sg[i].data(), 0);
            if (i >= n && getbit(key, i - n)) flipbit(sg[i].data(), 0);  // D^x flips S_i signs
        }
        std::vector<std::vector<u64>> form(n, std::vector<u64>(AW, 0));
        int nvars = 0;
        for (int q = 0; q < n; ++q) {
            int p = -1;
            for (int i = n; i < 2 * n; ++i)
                if (getbit(rows[i].x.data(), q)) { p = i; break; }
            if (p >= 0) {
                for (int i = 0; i < 2 * n; ++i) {
                    if (i == p || i == p - n || !getbit(rows[i].x.data(), q)) continue;
                    mul_into(rows[i], rows[p]);
                    if (rows[i].e == 2) flipbit(sg[i].data(), 0);
                    rows[i].e = 0;
                    for (int w = 0; w < AW; ++w) sg[i][w] ^= sg[p][w];
                }
                rows[p - n] = rows[p];
                sg[p - n] = sg[p];
                rows[p] = Pauli(NW);
                flipbit(rows[p].z.data(), q);
                std::fill(sg[p].begin(), sg[p].end(), 0);
                flipbit(sg[p].data(), 1 + nvars);
                ++nvars;
                form[q] = sg[p];
            } else {
                Pauli scratch(NW);
                std::vector<u64> ss(AW, 0);
                for (int i = 0; i < n; ++i) {
                    if (!getbit(rows[i].x.data(), q)) continue;
                    mul_into(scratch, rows[i + n]);
                    for (int w = 0; w < AW; ++w) ss[w] ^= sg[i + n][w];
                }
                if (scratch.e == 2) flipbit(ss.data(), 0);
                form[q] = ss;
            }
        }
        std::vector<u64> rb(AW);
        for (long long sh = 0; sh < shots; ++sh) {
            for (int w = 0; w < AW; ++w) rb[w] = rng();
            rb[0] |= 1ULL;  // constant term
            char* o = out + sh * n;
            for (int q = 0; q < n; ++q) o[q] = parity_and(rb.data(), form[q]) ? '1' : '0';
        }
    }
};

// ---- Sampling for a multi-term state: measure qubit by qubit, splitting the
// shot count binomially, so identical prefixes are simulated only once.
int sample_branch(State st, int q, long long c, std::string& prefix,
                  std::mt19937_64& rng, char* out, long long& pos) {
    if (q == st.n) {
        for (long long i = 0; i < c; ++i, ++pos)
            std::memcpy(out + pos * st.n, prefix.data(), st.n);
        return OK;
    }
    const double p0 = st.prob_zero(q);
    const long long c0 = std::binomial_distribution<long long>(c, p0)(rng);
    const long long c1 = c - c0;
    int rc = OK;
    if (c0 > 0 && c1 > 0) {
        State s1 = st;
        if ((rc = st.project(q, 0)) != OK) return rc;
        prefix.push_back('0');
        rc = sample_branch(std::move(st), q + 1, c0, prefix, rng, out, pos);
        prefix.pop_back();
        if (rc != OK) return rc;
        if ((rc = s1.project(q, 1)) != OK) return rc;
        prefix.push_back('1');
        rc = sample_branch(std::move(s1), q + 1, c1, prefix, rng, out, pos);
        prefix.pop_back();
        return rc;
    }
    const int b = c0 > 0 ? 0 : 1;
    if ((rc = st.project(q, b)) != OK) return rc;
    prefix.push_back(static_cast<char>('0' + b));
    rc = sample_branch(std::move(st), q + 1, c, prefix, rng, out, pos);
    prefix.pop_back();
    return rc;
}

}  // namespace

// ---------------------------------------------------------------------------
// C API (loaded from Python with ctypes)
// ---------------------------------------------------------------------------
extern "C" {

enum Gate1 { G_H = 0, G_X, G_Y, G_Z, G_S, G_SDG, G_T, G_TDG };
enum Gate2 { G_CNOT = 0, G_CZ, G_SWAP };

void* stab_create(int n, unsigned long long seed) {
    State* s = new State();
    s->rng.seed(seed);
    s->reset(n);
    return s;
}

void stab_destroy(void* h) { delete static_cast<State*>(h); }

void stab_seed(void* h, unsigned long long seed) { static_cast<State*>(h)->rng.seed(seed); }

void stab_set_max_terms(void* h, long long m) { static_cast<State*>(h)->max_terms = m; }

long long stab_num_terms(void* h) {
    return static_cast<long long>(static_cast<State*>(h)->terms.count);
}

const char* stab_last_error(void* h) { return static_cast<State*>(h)->err.c_str(); }

int stab_gate1(void* h, int code, int q) {
    State& s = *static_cast<State*>(h);
    switch (code) {
        case G_H: s.T.h(q); return OK;
        case G_X: s.T.px(q); return OK;
        case G_Y: s.T.py(q); return OK;
        case G_Z: s.T.pz(q); return OK;
        case G_S: s.T.s(q); return OK;
        case G_SDG: s.T.sdg(q); return OK;
        case G_T: return s.phase_pi4(q, +1);
        case G_TDG: return s.phase_pi4(q, -1);
        default: s.err = "unknown 1q gate code"; return ERR_INTERNAL;
    }
}

int stab_gate2(void* h, int code, int a, int b) {
    State& s = *static_cast<State*>(h);
    switch (code) {
        case G_CNOT: s.T.cx(a, b); return OK;
        case G_CZ: s.T.cz(a, b); return OK;
        case G_SWAP: s.T.swap_q(a, b); return OK;
        default: s.err = "unknown 2q gate code"; return ERR_INTERNAL;
    }
}

int stab_measure(void* h, int q, int* outcome) {
    return static_cast<State*>(h)->measure(q, outcome);
}

// Forced projection (testing): returns the probability of outcome b in *prob.
int stab_project(void* h, int q, int b, double* prob) {
    State& s = *static_cast<State*>(h);
    const double p0 = s.prob_zero(q);
    *prob = b ? 1.0 - p0 : p0;
    if (*prob <= 0) { s.err = "projection onto a zero-probability outcome"; return ERR_ZERO_PROB; }
    return s.project(q, b);
}

int stab_expectation(void* h, const char* pauli, double* re, double* im) {
    State& s = *static_cast<State*>(h);
    Pauli P(words_for(s.n));
    for (int q = 0; q < s.n; ++q) {
        switch (pauli[q]) {
            case 'I': break;
            case 'X': flipbit(P.x.data(), q); break;
            case 'Z': flipbit(P.z.data(), q); break;
            case 'Y': flipbit(P.x.data(), q); flipbit(P.z.data(), q); break;
            default: s.err = "bad Pauli character"; return ERR_INTERNAL;
        }
    }
    const cplx v = s.expectation(P);
    *re = v.real();
    *im = v.imag();
    return OK;
}

// Fills out[shots * n] with '0'/'1' characters (qubit 0 first in each row).
int stab_sample(void* h, long long shots, char* out) {
    State& s = *static_cast<State*>(h);
    if (shots <= 0) return OK;
    if (s.terms.count == 1) {
        s.sample_affine(shots, out);
        return OK;
    }
    std::string prefix;
    long long pos = 0;
    int rc = sample_branch(s, 0, shots, prefix, s.rng, out, pos);
    if (rc != OK && s.err.empty()) s.err = "sampling failed";
    return rc;
}

}  // extern "C"
