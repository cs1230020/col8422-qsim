#pragma once
#include <vector>
#include <complex>
#include <string>
#include <random>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <omp.h>

using c64 = std::complex<double>;

class StatevectorEngine {
public:
    uint32_t n_qubits;
    uint64_t dim;
    std::vector<c64> state;
    std::mt19937_64 rng;

    StatevectorEngine() : n_qubits(0), dim(0), rng(1337) {}

    void initialize(uint32_t n) {
        n_qubits = n;
        dim = 1ULL << n;
        state.assign(dim, c64(0.0, 0.0));
        state[0] = c64(1.0, 0.0);
    }

    void apply_1q(c64 u00, c64 u01, c64 u10, c64 u11, uint32_t t) {
        uint64_t half_dim = dim >> 1;
        uint64_t mask = (1ULL << t) - 1ULL;

        #pragma omp parallel for schedule(static)
        for (uint64_t k = 0; k < half_dim; ++k) {
            uint64_t low = k & mask;
            uint64_t high = (k & ~mask) << 1ULL;
            uint64_t i0 = high | low;
            uint64_t i1 = i0 | (1ULL << t);

            c64 a = state[i0];
            c64 b = state[i1];
            state[i0] = u00 * a + u01 * b;
            state[i1] = u10 * a + u11 * b;
        }
    }

    void apply_cnot(uint32_t c, uint32_t t) {
        uint64_t quarter_dim = dim >> 2;
        uint32_t low_bit = std::min(c, t);
        uint32_t high_bit = std::max(c, t);
        uint64_t low_mask = (1ULL << low_bit) - 1ULL;
        uint64_t mid_mask = ((1ULL << high_bit) - 1ULL) & ~((1ULL << (low_bit + 1)) - 1ULL);

        #pragma omp parallel for schedule(static)
        for (uint64_t k = 0; k < quarter_dim; ++k) {
            uint64_t idx = (k & low_mask)
                         | ((k & mid_mask) << 1ULL)
                         | ((k & ~(low_mask | mid_mask)) << 2ULL);
            idx |= (1ULL << c); // Control bit is 1

            uint64_t i0 = idx & ~(1ULL << t);
            uint64_t i1 = idx | (1ULL << t);
            std::swap(state[i0], state[i1]);
        }
    }

    void apply_cz(uint32_t c, uint32_t t) {
        uint64_t quarter_dim = dim >> 2;
        uint32_t low_bit = std::min(c, t);
        uint32_t high_bit = std::max(c, t);
        uint64_t low_mask = (1ULL << low_bit) - 1ULL;
        uint64_t mid_mask = ((1ULL << high_bit) - 1ULL) & ~((1ULL << (low_bit + 1)) - 1ULL);

        #pragma omp parallel for schedule(static)
        for (uint64_t k = 0; k < quarter_dim; ++k) {
            uint64_t idx = (k & low_mask)
                         | ((k & mid_mask) << 1ULL)
                         | ((k & ~(low_mask | mid_mask)) << 2ULL);
            idx |= (1ULL << c) | (1ULL << t); // Both bits are 1
            state[idx] = -state[idx];
        }
    }

    void apply_swap(uint32_t q1, uint32_t q2) {
        uint64_t quarter_dim = dim >> 2;
        uint32_t low_bit = std::min(q1, q2);
        uint32_t high_bit = std::max(q1, q2);
        uint64_t low_mask = (1ULL << low_bit) - 1ULL;
        uint64_t mid_mask = ((1ULL << high_bit) - 1ULL) & ~((1ULL << (low_bit + 1)) - 1ULL);

        #pragma omp parallel for schedule(static)
        for (uint64_t k = 0; k < quarter_dim; ++k) {
            uint64_t base = (k & low_mask)
                          | ((k & mid_mask) << 1ULL)
                          | ((k & ~(low_mask | mid_mask)) << 2ULL);
            uint64_t i01 = base | (1ULL << q2);
            uint64_t i10 = base | (1ULL << q1);
            std::swap(state[i01], state[i10]);
        }
    }

    int measure(uint32_t t) {
        double p1 = 0.0;
        #pragma omp parallel for reduction(+:p1) schedule(static)
        for (uint64_t i = 0; i < dim; ++i) {
            if (i & (1ULL << t)) {
                p1 += std::norm(state[i]);
            }
        }

        std::uniform_real_distribution<double> dist(0.0, 1.0);
        int outcome = (dist(rng) < p1) ? 1 : 0;
        double norm_val = outcome == 1 ? std::sqrt(p1) : std::sqrt(1.0 - p1);
        double factor = (norm_val > 1e-15) ? (1.0 / norm_val) : 0.0;

        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < dim; ++i) {
            bool bit = (i & (1ULL << t)) != 0;
            if (bit == (outcome == 1)) {
                state[i] *= factor;
            } else {
                state[i] = c64(0.0, 0.0);
            }
        }
        return outcome;
    }

    std::vector<std::string> sample(int shots) {
        std::vector<double> probs(dim);
        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < dim; ++i) {
            probs[i] = std::norm(state[i]);
        }

        std::discrete_distribution<uint64_t> dist(probs.begin(), probs.end());
        std::vector<std::string> samples;
        samples.reserve(shots);

        for (int s = 0; s < shots; ++s) {
            uint64_t idx = dist(rng);
            std::string bitstr(n_qubits, '0');
            for (uint32_t q = 0; q < n_qubits; ++q) {
                if (idx & (1ULL << q)) {
                    bitstr[n_qubits - 1 - q] = '1';
                }
            }
            samples.push_back(bitstr);
        }
        return samples;
    }

    double expectation(const std::string& pauli_string) {
        // pauli_string indexed from qubit 0 to n-1
        uint64_t x_mask = 0;
        uint64_t z_mask = 0;
        uint64_t y_mask = 0;

        for (size_t q = 0; q < pauli_string.size(); ++q) {
            char p = pauli_string[q];
            if (p == 'X') x_mask |= (1ULL << q);
            else if (p == 'Z') z_mask |= (1ULL << q);
            else if (p == 'Y') {
                x_mask |= (1ULL << q);
                z_mask |= (1ULL << q);
                y_mask |= (1ULL << q);
            }
        }

        double exp_val = 0.0;
        #pragma omp parallel for reduction(+:exp_val) schedule(static)
        for (uint64_t i = 0; i < dim; ++i) {
            uint64_t j = i ^ x_mask;
            // Phase calculation:
            // Z adds (-1)^popcount(i & z_mask)
            // Y introduces factor of (-i) if bit is 1, (+i) if bit is 0
            int z_parity = __builtin_parityll(i & z_mask);
            double phase_real = (z_parity == 0) ? 1.0 : -1.0;
            
            // Y-phase adjustments
            int y_count = __builtin_popcountll(y_mask);
            if (y_count > 0) {
                int y_ones = __builtin_popcountll(i & y_mask);
                int y_zeros = y_count - y_ones;
                int net_i = (y_zeros - y_ones) % 4;
                if (net_i < 0) net_i += 4;
                
                c64 phase_factor(1.0, 0.0);
                if (net_i == 1) phase_factor = c64(0.0, 1.0);
                else if (net_i == 2) phase_factor = c64(-1.0, 0.0);
                else if (net_i == 3) phase_factor = c64(0.0, -1.0);
                
                c64 term = std::conj(state[j]) * (phase_real * phase_factor) * state[i];
                exp_val += term.real();
            } else {
                exp_val += phase_real * (std::conj(state[j]) * state[i]).real();
            }
        }
        return exp_val;
    }
};