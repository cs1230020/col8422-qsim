// COL8422 — Statevector backend kernel (Member A)
//
// High-performance CPU statevector engine with OpenMP multi-threading.
// State is stored as a contiguous std::vector<std::complex<double>> of length 2^n.
// Qubit q is mapped to bit (n - 1 - q) (qubit 0 is MSB).

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace {

using cplx = std::complex<double>;

inline int popcount64(std::uint64_t x) {
#if defined(_MSC_VER)
    return static_cast<int>(__popcnt64(x));
#else
    return __builtin_popcountll(x);
#endif
}

inline uint64_t insert_two_zeros(uint64_t k, int low, int high) {
    uint64_t low_mask = (1ULL << low) - 1ULL;
    uint64_t part0 = k & low_mask;
    uint64_t k_above_low = k >> low;
    int mid_count = high - low - 1;
    uint64_t part1 = (k_above_low & ((1ULL << mid_count) - 1ULL)) << (low + 1);
    uint64_t part2 = (k_above_low >> mid_count) << (high + 1);
    return part0 | part1 | part2;
}

class StatevectorEngine {
public:
    int n_;
    std::uint64_t dim_;
    std::vector<cplx> state_;
    std::mt19937_64 rng_;

    StatevectorEngine(int n, unsigned long long seed)
        : n_(n), dim_(1ULL << n), state_(dim_, cplx(0.0, 0.0)), rng_(seed) {
        if (dim_ > 0) {
            state_[0] = cplx(1.0, 0.0);
        }
    }

    void seed(unsigned long long s) {
        rng_.seed(s);
    }

    // Single-qubit gate on qubit q (bit = n - 1 - q)
    void apply1(int q, const cplx* U) {
        const int bit = n_ - 1 - q;
        const std::uint64_t half = dim_ >> 1;
        const std::uint64_t low_mask = (1ULL << bit) - 1ULL;
        const cplx u00 = U[0], u01 = U[1], u10 = U[2], u11 = U[3];

        #pragma omp parallel for schedule(static)
        for (std::int64_t k = 0; k < static_cast<std::int64_t>(half); ++k) {
            std::uint64_t low = static_cast<std::uint64_t>(k) & low_mask;
            std::uint64_t high = (static_cast<std::uint64_t>(k) & ~low_mask) << 1ULL;
            std::uint64_t i0 = high | low;
            std::uint64_t i1 = i0 | (1ULL << bit);

            cplx a = state_[i0];
            cplx b = state_[i1];
            state_[i0] = u00 * a + u01 * b;
            state_[i1] = u10 * a + u11 * b;
        }
    }

    // Controlled single-qubit gate (control c, target t)
    void apply_ctrl(int c_q, int t_q, const cplx* U) {
        const int c = n_ - 1 - c_q;
        const int t = n_ - 1 - t_q;
        const int low_bit = std::min(c, t);
        const int high_bit = std::max(c, t);
        const std::uint64_t quarter = dim_ >> 2;

        const cplx u00 = U[0], u01 = U[1], u10 = U[2], u11 = U[3];

        #pragma omp parallel for schedule(static)
        for (std::int64_t k = 0; k < static_cast<std::int64_t>(quarter); ++k) {
            std::uint64_t base = insert_two_zeros(static_cast<std::uint64_t>(k), low_bit, high_bit);
            base |= (1ULL << c); // Control bit is 1

            std::uint64_t i0 = base;              // Target bit is 0
            std::uint64_t i1 = base | (1ULL << t); // Target bit is 1

            cplx a = state_[i0];
            cplx b = state_[i1];
            state_[i0] = u00 * a + u01 * b;
            state_[i1] = u10 * a + u11 * b;
        }
    }

    // SWAP gate between qubit a and b
    void swap(int a_q, int b_q) {
        if (a_q == b_q) return;
        const int a = n_ - 1 - a_q;
        const int b = n_ - 1 - b_q;
        const int low_bit = std::min(a, b);
        const int high_bit = std::max(a, b);
        const std::uint64_t quarter = dim_ >> 2;

        #pragma omp parallel for schedule(static)
        for (std::int64_t k = 0; k < static_cast<std::int64_t>(quarter); ++k) {
            std::uint64_t base = insert_two_zeros(static_cast<std::uint64_t>(k), low_bit, high_bit);
            std::uint64_t i01 = base | (1ULL << b);
            std::uint64_t i10 = base | (1ULL << a);
            std::swap(state_[i01], state_[i10]);
        }
    }

    // Measure qubit q (collapse and return outcome 0 or 1)
    int measure(int q) {
        const int bit = n_ - 1 - q;
        double p1 = 0.0;

        #pragma omp parallel for reduction(+:p1) schedule(static)
        for (std::int64_t i = 0; i < static_cast<std::int64_t>(dim_); ++i) {
            if (static_cast<std::uint64_t>(i) & (1ULL << bit)) {
                p1 += std::norm(state_[i]);
            }
        }

        std::uniform_real_distribution<double> dist(0.0, 1.0);
        int outcome = (dist(rng_) < p1) ? 1 : 0;
        double norm = (outcome == 1) ? std::sqrt(p1) : std::sqrt(std::max(0.0, 1.0 - p1));
        double factor = (norm > 1e-15) ? (1.0 / norm) : 0.0;

        #pragma omp parallel for schedule(static)
        for (std::int64_t i = 0; i < static_cast<std::int64_t>(dim_); ++i) {
            bool has_bit = (static_cast<std::uint64_t>(i) & (1ULL << bit)) != 0;
            if (has_bit == (outcome == 1)) {
                state_[i] *= factor;
            } else {
                state_[i] = cplx(0.0, 0.0);
            }
        }
        return outcome;
    }

    // Sample shots bitstrings
    void sample(long long shots, char* out) {
        std::vector<double> probs(dim_);
        #pragma omp parallel for schedule(static)
        for (std::int64_t i = 0; i < static_cast<std::int64_t>(dim_); ++i) {
            probs[i] = std::norm(state_[i]);
        }

        std::discrete_distribution<std::uint64_t> dist(probs.begin(), probs.end());
        for (long long s = 0; s < shots; ++s) {
            std::uint64_t idx = dist(rng_);
            for (int q = 0; q < n_; ++q) {
                out[s * n_ + q] = ((idx >> (n_ - 1 - q)) & 1ULL) ? '1' : '0';
            }
        }
    }

    // Expectation value for Pauli string (e.g. "ZIZ")
    cplx expectation(const std::string& pauli) {
        std::uint64_t x_mask = 0;
        std::uint64_t z_mask = 0;
        int n_y = 0;

        for (int q = 0; q < n_; ++q) {
            char p = pauli[q];
            int bit = n_ - 1 - q;
            if (p == 'X') {
                x_mask |= (1ULL << bit);
            } else if (p == 'Z') {
                z_mask |= (1ULL << bit);
            } else if (p == 'Y') {
                x_mask |= (1ULL << bit);
                z_mask |= (1ULL << bit);
                n_y++;
            }
        }

        // Base phase from Y: each Y contributes +i before Z parity correction
        cplx base_phase(1.0, 0.0);
        int rem = ((n_y % 4) + 4) % 4;
        if (rem == 1) base_phase = cplx(0.0, 1.0);
        else if (rem == 2) base_phase = cplx(-1.0, 0.0);
        else if (rem == 3) base_phase = cplx(0.0, -1.0);

        double exp_re = 0.0;
        double exp_im = 0.0;

        #pragma omp parallel for reduction(+:exp_re, exp_im) schedule(static)
        for (std::int64_t i = 0; i < static_cast<std::int64_t>(dim_); ++i) {
            std::uint64_t j = static_cast<std::uint64_t>(i) ^ x_mask;
            int z_parity = popcount64(static_cast<std::uint64_t>(i) & z_mask) & 1;
            cplx phase = (z_parity == 0) ? base_phase : -base_phase;
            cplx term = std::conj(state_[j]) * phase * state_[i];
            exp_re += term.real();
            exp_im += term.imag();
        }

        return {exp_re, exp_im};
    }

    // Copy statevector to double buffer [re0, im0, re1, im1, ...]
    void get_statevector(double* out) {
        #pragma omp parallel for schedule(static)
        for (std::int64_t i = 0; i < static_cast<std::int64_t>(dim_); ++i) {
            out[2 * i] = state_[i].real();
            out[2 * i + 1] = state_[i].imag();
        }
    }
};

struct Handle {
    std::unique_ptr<StatevectorEngine> engine;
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

void* sv_create(int n, unsigned long long seed) {
    auto* h = new Handle();
    h->engine = std::make_unique<StatevectorEngine>(n, seed);
    return h;
}

void sv_destroy(void* p) {
    delete static_cast<Handle*>(p);
}

void sv_seed(void* p, unsigned long long seed) {
    static_cast<Handle*>(p)->engine->seed(seed);
}

const char* sv_last_error(void* p) {
    return static_cast<Handle*>(p)->err.c_str();
}

int sv_apply1(void* p, int q, const double* m) {
    auto* h = static_cast<Handle*>(p);
    cplx U[4];
    read_mat(m, U);
    return guarded(h, [&] { h->engine->apply1(q, U); });
}

int sv_apply_ctrl(void* p, int c, int t, const double* m) {
    auto* h = static_cast<Handle*>(p);
    cplx U[4];
    read_mat(m, U);
    return guarded(h, [&] { h->engine->apply_ctrl(c, t, U); });
}

int sv_swap(void* p, int a, int b) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { h->engine->swap(a, b); });
}

int sv_measure(void* p, int q, int* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { *out = h->engine->measure(q); });
}

int sv_sample(void* p, long long shots, char* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { h->engine->sample(shots, out); });
}

int sv_expectation(void* p, const char* pauli, double* re, double* im) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] {
        cplx v = h->engine->expectation(pauli);
        *re = v.real();
        *im = v.imag();
    });
}

int sv_statevector(void* p, double* out) {
    auto* h = static_cast<Handle*>(p);
    return guarded(h, [&] { h->engine->get_statevector(out); });
}

} // extern "C"
