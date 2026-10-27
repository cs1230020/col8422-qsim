// COL8422 — Matrix Product State (MPS) backend kernel (Member C)
//
// Vidal (PRL 2003) MPS representation for 1D quantum circuits.
// Tensors A^[k] for k in 0..n-1 with bond dimensions chi_k <= chi_max.
// Self-contained Hermitian Jacobi SVD without external library dependencies.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>

namespace {

using cplx = std::complex<double>;
constexpr double kTol = 1e-12;

// Dynamic complex matrix helper
struct Matrix {
    int rows = 0;
    int cols = 0;
    std::vector<cplx> data;

    Matrix() = default;
    Matrix(int r, int c, cplx val = cplx(0.0, 0.0)) : rows(r), cols(c), data(r * c, val) {}

    cplx& operator()(int r, int c) { return data[r * cols + c]; }
    const cplx& operator()(int r, int c) const { return data[r * cols + c]; }

    void resize(int r, int c, cplx val = cplx(0.0, 0.0)) {
        rows = r;
        cols = c;
        data.assign(r * c, val);
    }
};

Matrix mat_mul(const Matrix& A, const Matrix& B) {
    Matrix C(A.rows, B.cols, cplx(0.0, 0.0));
    for (int i = 0; i < A.rows; ++i) {
        for (int k = 0; k < A.cols; ++k) {
            cplx aik = A(i, k);
            if (std::abs(aik) < 1e-16) continue;
            for (int j = 0; j < B.cols; ++j) {
                C(i, j) += aik * B(k, j);
            }
        }
    }
    return C;
}

// Compute spectral decomposition of N x N Hermitian matrix H: H = W * diag(diag_vals) * W^\dagger
// using cyclic Jacobi method.
void hermitian_jacobi(int N, std::vector<cplx>& H, std::vector<double>& eigenvalues, std::vector<cplx>& W) {
    eigenvalues.resize(N);
    W.assign(N * N, cplx(0.0, 0.0));
    for (int i = 0; i < N; ++i) W[i * N + i] = cplx(1.0, 0.0);

    const int max_sweeps = 35;
    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double off_diag = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                off_diag += std::norm(H[i * N + j]);
            }
        }
        if (std::sqrt(off_diag) < 1e-14) break;

        for (int p = 0; p < N; ++p) {
            for (int q = p + 1; q < N; ++q) {
                cplx hpq = H[p * N + q];
                double mag = std::abs(hpq);
                if (mag < 1e-15) continue;

                double a = H[p * N + p].real();
                double d = H[q * N + q].real();
                double phi = std::arg(hpq);
                double theta = 0.5 * std::atan2(2.0 * mag, a - d);
                double c = std::cos(theta);
                double s = std::sin(theta);
                cplx phase_neg = std::polar(1.0, -phi);

                // Update H rows and cols for i != p, q
                for (int i = 0; i < N; ++i) {
                    if (i != p && i != q) {
                        cplx hip = H[i * N + p];
                        cplx hiq = H[i * N + q];
                        H[i * N + p] = c * hip + s * phase_neg * hiq;
                        H[p * N + i] = std::conj(H[i * N + p]);
                        H[i * N + q] = -s * hip + c * phase_neg * hiq;
                        H[q * N + i] = std::conj(H[i * N + q]);
                    }
                }

                // 2x2 block
                double hpp_new = c * c * a + 2.0 * c * s * mag + s * s * d;
                double hqq_new = s * s * a - 2.0 * c * s * mag + c * c * d;
                H[p * N + p] = cplx(hpp_new, 0.0);
                H[q * N + q] = cplx(hqq_new, 0.0);
                H[p * N + q] = cplx(0.0, 0.0);
                H[q * N + p] = cplx(0.0, 0.0);

                // Update eigenvectors W
                for (int i = 0; i < N; ++i) {
                    cplx wip = W[i * N + p];
                    cplx wiq = W[i * N + q];
                    W[i * N + p] = c * wip + s * phase_neg * wiq;
                    W[i * N + q] = -s * wip + c * phase_neg * wiq;
                }
            }
        }
    }

    for (int i = 0; i < N; ++i) {
        eigenvalues[i] = H[i * N + i].real();
    }
}

// SVD of M (rows x cols): M = U * S * V^\dagger
// Truncates to rank <= chi_max
void svd_truncate(const Matrix& M, int chi_max, Matrix& U_out, Matrix& SV_out) {
    int m = M.rows;
    int l = M.cols;

    // H = M * M^\dagger (m x m)
    std::vector<cplx> H(m * m, cplx(0.0, 0.0));
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j <= i; ++j) {
            cplx s(0.0, 0.0);
            for (int k = 0; k < l; ++k) {
                s += M(i, k) * std::conj(M(j, k));
            }
            H[i * m + j] = s;
            H[j * m + i] = std::conj(s);
        }
    }

    std::vector<double> ev;
    std::vector<cplx> W;
    hermitian_jacobi(m, H, ev, W);

    // Sort eigenvalues descending
    std::vector<int> order(m);
    for (int i = 0; i < m; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return ev[a] > ev[b]; });

    int r = 0;
    while (r < m && r < l && r < chi_max && ev[order[r]] > 1e-24) ++r;
    if (r == 0) r = 1;

    U_out.resize(m, r);
    for (int i = 0; i < m; ++i) {
        for (int k = 0; k < r; ++k) {
            U_out(i, k) = W[i * m + order[k]];
        }
    }

    // SV = U^\dagger * M (size r x l)
    SV_out.resize(r, l);
    for (int k = 0; k < r; ++k) {
        for (int j = 0; j < l; ++j) {
            cplx s(0.0, 0.0);
            for (int i = 0; i < m; ++i) {
                s += std::conj(U_out(i, k)) * M(i, j);
            }
            SV_out(k, j) = s;
        }
    }
}

class MPSEngine {
public:
    int n_;
    int chi_max_;
    std::mt19937_64 rng_;

    // Tensors for each site: A0[k] and A1[k] of size (chi_{k-1} x chi_k)
    std::vector<Matrix> A0_;
    std::vector<Matrix> A1_;

    MPSEngine(int n, unsigned long long seed, int chi_max = 64)
        : n_(n), chi_max_(chi_max), rng_(seed) {
        initialize(n, chi_max);
    }

    void seed(unsigned long long s) {
        rng_.seed(s);
    }

    void initialize(int n, int chi_max = 64) {
        n_ = n;
        chi_max_ = chi_max;
        A0_.resize(n);
        A1_.resize(n);

        // |0...0>: bond dimensions all 1
        for (int k = 0; k < n; ++k) {
            A0_[k].resize(1, 1, cplx(1.0, 0.0));
            A1_[k].resize(1, 1, cplx(0.0, 0.0));
        }
    }

    int bond_dim(int k) const {
        return (k >= 0 && k < n_) ? A0_[k].cols : 1;
    }

    // 1-qubit gate on site q
    void apply1(int q, const cplx* U) {
        int r = A0_[q].rows;
        int c = A0_[q].cols;
        Matrix next_A0(r, c);
        Matrix next_A1(r, c);

        cplx u00 = U[0], u01 = U[1], u10 = U[2], u11 = U[3];
        for (int i = 0; i < r * c; ++i) {
            cplx a0 = A0_[q].data[i];
            cplx a1 = A1_[q].data[i];
            next_A0.data[i] = u00 * a0 + u01 * a1;
            next_A1.data[i] = u10 * a0 + u11 * a1;
        }

        A0_[q] = std::move(next_A0);
        A1_[q] = std::move(next_A1);
    }

    // 2-qubit gate on adjacent sites k and k+1
    void apply2_adjacent(int k, const cplx* U) {
        int chi_L = A0_[k].rows;
        int chi_R = A0_[k + 1].cols;

        // P(s_k, s_{k+1}) = A_{s_k}[k] * A_{s_{k+1}}[k+1]
        Matrix P00 = mat_mul(A0_[k], A0_[k + 1]);
        Matrix P01 = mat_mul(A0_[k], A1_[k + 1]);
        Matrix P10 = mat_mul(A1_[k], A0_[k + 1]);
        Matrix P11 = mat_mul(A1_[k], A1_[k + 1]);

        // Combined transformed tensor Theta(s_k', s_{k+1}')
        // Form matrix M of size (2*chi_L) x (2*chi_R)
        Matrix M(2 * chi_L, 2 * chi_R, cplx(0.0, 0.0));

        for (int sk_p = 0; sk_p < 2; ++sk_p) {
            for (int sk1_p = 0; sk1_p < 2; ++sk1_p) {
                int out_idx = (sk_p << 1) | sk1_p;
                int row_offset = sk_p * chi_L;
                int col_offset = sk1_p * chi_R;

                for (int sk = 0; sk < 2; ++sk) {
                    for (int sk1 = 0; sk1 < 2; ++sk1) {
                        int in_idx = (sk << 1) | sk1;
                        cplx u_elem = U[out_idx * 4 + in_idx];
                        if (std::abs(u_elem) < 1e-16) continue;

                        const Matrix& P = (sk == 0 && sk1 == 0) ? P00 :
                                          (sk == 0 && sk1 == 1) ? P01 :
                                          (sk == 1 && sk1 == 0) ? P10 : P11;

                        for (int a = 0; a < chi_L; ++a) {
                            for (int b = 0; b < chi_R; ++b) {
                                M(row_offset + a, col_offset + b) += u_elem * P(a, b);
                            }
                        }
                    }
                }
            }
        }

        Matrix U_svd, SV;
        svd_truncate(M, chi_max_, U_svd, SV);
        int chi_new = U_svd.cols;

        // Unpack into site k and k+1
        A0_[k].resize(chi_L, chi_new);
        A1_[k].resize(chi_L, chi_new);
        for (int a = 0; a < chi_L; ++a) {
            for (int g = 0; g < chi_new; ++g) {
                A0_[k](a, g) = U_svd(0 * chi_L + a, g);
                A1_[k](a, g) = U_svd(1 * chi_L + a, g);
            }
        }

        A0_[k + 1].resize(chi_new, chi_R);
        A1_[k + 1].resize(chi_new, chi_R);
        for (int g = 0; g < chi_new; ++g) {
            for (int b = 0; b < chi_R; ++b) {
                A0_[k + 1](g, b) = SV(g, 0 * chi_R + b);
                A1_[k + 1](g, b) = SV(g, 1 * chi_R + b);
            }
        }
    }

    // SWAP gate between adjacent sites k and k+1
    void swap_adjacent(int k) {
        cplx SWAP[16] = {
            1, 0, 0, 0,
            0, 0, 1, 0,
            0, 1, 0, 0,
            0, 0, 0, 1
        };
        apply2_adjacent(k, SWAP);
    }

    // General 2-qubit gate decomposed via SWAP network
    void apply2(int c, int t, const cplx* U) {
        if (c == t) return;
        if (std::abs(c - t) == 1) {
            if (c < t) {
                apply2_adjacent(c, U);
            } else {
                // Permute matrix indices for target first
                cplx U_perm[16];
                for (int i0 = 0; i0 < 2; ++i0) {
                    for (int i1 = 0; i1 < 2; ++i1) {
                        for (int j0 = 0; j0 < 2; ++j0) {
                            for (int j1 = 0; j1 < 2; ++j1) {
                                // original row: (c, t), col: (c, t)
                                int r_orig = (i1 << 1) | i0; // c=i1, t=i0
                                int c_orig = (j1 << 1) | j0;
                                int r_new = (i0 << 1) | i1;  // t=i0, c=i1
                                int c_new = (j0 << 1) | j1;
                                U_perm[r_new * 4 + c_new] = U[r_orig * 4 + c_orig];
                            }
                        }
                    }
                }
                apply2_adjacent(t, U_perm);
            }
            return;
        }

        // Long-range gate: swap c adjacent to t
        int step = (t > c) ? 1 : -1;
        for (int q = c; q != t - step; q += step) {
            swap_adjacent(std::min(q, q + step));
        }

        int adj_left = std::min(t - step, t);
        if (c < t) {
            apply2_adjacent(adj_left, U);
        } else {
            cplx U_perm[16];
            for (int i0 = 0; i0 < 2; ++i0) {
                for (int i1 = 0; i1 < 2; ++i1) {
                    for (int j0 = 0; j0 < 2; ++j0) {
                        for (int j1 = 0; j1 < 2; ++j1) {
                            int r_orig = (i1 << 1) | i0;
                            int c_orig = (j1 << 1) | j0;
                            int r_new = (i0 << 1) | i1;
                            int c_new = (j0 << 1) | j1;
                            U_perm[r_new * 4 + c_new] = U[r_orig * 4 + c_orig];
                        }
                    }
                }
            }
            apply2_adjacent(adj_left, U_perm);
        }

        for (int q = t - 2 * step; q != c - step; q -= step) {
            swap_adjacent(std::min(q, q + step));
        }
    }

    // Expectation value of Pauli string
    cplx expectation(const std::string& pauli) {
        // E starts as 1 x 1 matrix [[1.0]]
        Matrix E(1, 1, cplx(1.0, 0.0));

        cplx I_mat[4] = {1, 0, 0, 1};
        cplx X_mat[4] = {0, 1, 1, 0};
        cplx Y_mat[4] = {0, cplx(0, -1), cplx(0, 1), 0};
        cplx Z_mat[4] = {1, 0, 0, -1};

        for (int q = 0; q < n_; ++q) {
            char p = pauli[q];
            const cplx* P = (p == 'X') ? X_mat :
                            (p == 'Y') ? Y_mat :
                            (p == 'Z') ? Z_mat : I_mat;

            int chi_prev = A0_[q].rows;
            int chi_curr = A0_[q].cols;

            // T_s = E * A_s[q] (size chi_prev x chi_curr)
            Matrix T0 = mat_mul(E, A0_[q]);
            Matrix T1 = mat_mul(E, A1_[q]);

            Matrix next_E(chi_curr, chi_curr, cplx(0.0, 0.0));

            for (int s_p = 0; s_p < 2; ++s_p) {
                const Matrix& A_sp = (s_p == 0) ? A0_[q] : A1_[q];
                for (int s = 0; s < 2; ++s) {
                    cplx p_elem = P[s_p * 2 + s];
                    if (std::abs(p_elem) < 1e-16) continue;

                    const Matrix& T_s = (s == 0) ? T0 : T1;

                    // next_E += p_elem * (A_sp^\dagger * T_s)
                    for (int alpha = 0; alpha < chi_curr; ++alpha) {
                        for (int beta = 0; beta < chi_curr; ++beta) {
                            cplx sum(0.0, 0.0);
                            for (int k = 0; k < chi_prev; ++k) {
                                sum += std::conj(A_sp(k, alpha)) * T_s(k, beta);
                            }
                            next_E(alpha, beta) += p_elem * sum;
                        }
                    }
                }
            }

            E = std::move(next_E);
        }

        return E(0, 0);
    }

    // Probability of qubit q being |1>
    double prob1(int q) {
        std::string pauli(n_, 'I');
        pauli[q] = 'Z';
        cplx exp_z = expectation(pauli);
        double p1 = 0.5 * (1.0 - exp_z.real());
        return std::max(0.0, std::min(1.0, p1));
    }

    // Measure qubit q and collapse
    int measure(int q) {
        double p1 = prob1(q);
        std::uniform_real_distribution<double> dist(0.0, 1.0);
        int outcome = (dist(rng_) < p1) ? 1 : 0;

        double prob = (outcome == 1) ? p1 : (1.0 - p1);
        double factor = (prob > 1e-15) ? (1.0 / std::sqrt(prob)) : 0.0;

        if (outcome == 1) {
            A0_[q].data.assign(A0_[q].data.size(), cplx(0.0, 0.0));
            for (auto& z : A1_[q].data) z *= factor;
        } else {
            A1_[q].data.assign(A1_[q].data.size(), cplx(0.0, 0.0));
            for (auto& z : A0_[q].data) z *= factor;
        }
        return outcome;
    }

    // Sample shots bitstrings
    void sample(long long shots, char* out) {
        for (long long s = 0; s < shots; ++s) {
            // Clone current MPS
            MPSEngine clone = *this;
            for (int q = 0; q < n_; ++q) {
                int bit = clone.measure(q);
                out[s * n_ + q] = bit ? '1' : '0';
            }
        }
    }

    // Direct statevector contraction for n <= 20
    void statevector(double* out) {
        std::uint64_t dim = 1ULL << n_;
        std::fill(out, out + 2 * dim, 0.0);

        // Vector of length 1 x chi_0
        std::vector<cplx> v = { cplx(1.0, 0.0) };
        int curr_chi = 1;

        for (int q = 0; q < n_; ++q) {
            int next_chi = A0_[q].cols;
            std::uint64_t prefix_dim = 1ULL << q;
            std::vector<cplx> next_v((prefix_dim * 2) * next_chi, cplx(0.0, 0.0));

            for (std::uint64_t idx = 0; idx < prefix_dim; ++idx) {
                const cplx* v_row = &v[idx * curr_chi];

                // branch 0
                cplx* out0 = &next_v[(idx * 2) * next_chi];
                for (int b = 0; b < next_chi; ++b) {
                    cplx sum(0.0, 0.0);
                    for (int a = 0; a < curr_chi; ++a) {
                        sum += v_row[a] * A0_[q](a, b);
                    }
                    out0[b] = sum;
                }

                // branch 1
                cplx* out1 = &next_v[(idx * 2 + 1) * next_chi];
                for (int b = 0; b < next_chi; ++b) {
                    cplx sum(0.0, 0.0);
                    for (int a = 0; a < curr_chi; ++a) {
                        sum += v_row[a] * A1_[q](a, b);
                    }
                    out1[b] = sum;
                }
            }

            v = std::move(next_v);
            curr_chi = next_chi;
        }

        for (std::uint64_t i = 0; i < dim; ++i) {
            out[2 * i] = v[i].real();
            out[2 * i + 1] = v[i].imag();
        }
    }
};

struct Handle {
    std::unique_ptr<MPSEngine> engine;
    std::string err;
};

template <typename F>
int guarded(Handle* h, F&& f) {
    try {
        f();
        return 0;
    } catch (const std::exception& e) {
        h->err = e.what();
        return -1;
    } catch (...) {
        h->err = "Unknown C++ exception";
        return -1;
    }
}

void read_mat(const double* m, cplx* U) {
    for (int k = 0; k < 4; ++k) {
        U[k] = cplx(m[2 * k], m[2 * k + 1]);
    }
}

} // namespace

extern "C" {

void* mps_create(int n, unsigned long long seed, int chi_max) {
    auto* h = new Handle();
    h->engine = std::make_unique<MPSEngine>(n, seed, chi_max);
    return h;
}

void mps_destroy(void* p) {
    delete static_cast<Handle*>(p);
}

void mps_seed(void* p, unsigned long long seed) {
    static_cast<Handle*>(p)->engine->seed(seed);
}

const char* mps_last_error(void* p) {
    return static_cast<Handle*>(p)->err.c_str();
}

int mps_apply1(void* p, int q, const double* m) {
    auto* h = static_cast<Handle*>(p);
    cplx U[4];
    read_mat(m, U);
    return guarded(h, [&] { h->engine->apply1(q, U); });
}

int mps_apply_ctrl(void* p, int c, int t, const double* m) {
    auto* h = static_cast<Handle*>(p);
    cplx U[4];
    read_mat(m, U);
    // Expand controlled-U into 4x4 matrix
    cplx CU[16] = {
        1, 0, 0, 0,
        0, 1, 0, 0,
        0, 0, U[0], U[1],
        0, 0, U[2], U[3]
    };
    return guarded(h, [&] { h->engine->apply2(c, t, CU); });
}

int mps_swap(void* p, int a, int b) {
    auto* h = static_cast<Handle*>(p);
    cplx SWAP[16] = {
        1, 0, 0, 0,
        0, 0, 1, 0,
        0, 1, 0, 0,
        0, 0, 0, 1
    };
    return guarded(h, [&] { h->engine->apply2(a, b, SWAP); });
}

int mps_measure(void* p, int q, int* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { *out = h->engine->measure(q); });
}

int mps_sample(void* p, long long shots, char* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { h->engine->sample(shots, out); });
}

int mps_expectation(void* p, const char* pauli, double* re, double* im) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] {
        cplx v = h->engine->expectation(pauli);
        *re = v.real();
        *im = v.imag();
    });
}

int mps_statevector(void* p, double* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { h->engine->statevector(out); });
}

} // extern "C"
