// COL8422 — Statevector backend, optional GPU kernel (Member A)
//
// Same C API as src/statevector/statevector.cpp (sv_* functions) so that
// backends/statevector.py can load either library. A plain `make` also
// builds it when nvcc is on PATH (CUDA 11.5+, sm_86 for the A40); if nvcc is
// missing or fails, only this library is skipped and the CPU/OpenMP build is
// unaffected (`make gpu` builds it alone).
// Select it at run time with QSIM_SV_GPU=1.
//
// Layout and conventions are identical to the CPU kernel: 2^n complex128
// amplitudes (double2: x = real, y = imag), qubit q is bit (n - 1 - q) of the
// index (qubit 0 = most significant bit).
//
// Kernels: one thread per amplitude pair (1-qubit gates, 2^(n-1) threads) or
// per controlled pair (2^(n-2) threads), using the same index arithmetic as
// the CPU code. Reductions (probabilities, expectation values) use a
// shared-memory tree per block plus one atomicAdd(double) per block
// (sm_60+). Sampling copies |amplitude|^2 to the host once per sample() call.

#include <cuda_runtime.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kThreads = 256;

struct Mat2 {
    double2 u00, u01, u10, u11;
};

void cuda_check(cudaError_t e, const char* what) {
    if (e != cudaSuccess) throw std::runtime_error(std::string(what) + ": " + cudaGetErrorString(e));
}

__host__ __device__ inline double2 cmul(double2 a, double2 b) {
    return make_double2(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x);
}
__host__ __device__ inline double2 cadd(double2 a, double2 b) { return make_double2(a.x + b.x, a.y + b.y); }

__device__ inline std::uint64_t insert_two_zeros(std::uint64_t k, int low, int high) {
    const std::uint64_t low_mask = (1ULL << low) - 1ULL;
    const std::uint64_t part0 = k & low_mask;
    const std::uint64_t above = k >> low;
    const int mid = high - low - 1;
    const std::uint64_t part1 = (above & ((1ULL << mid) - 1ULL)) << (low + 1);
    const std::uint64_t part2 = (above >> mid) << (high + 1);
    return part0 | part1 | part2;
}

unsigned blocks_for(std::uint64_t n) {
    return static_cast<unsigned>((n + kThreads - 1) / kThreads);
}

__global__ void k_init(double2* s, std::uint64_t dim) {
    const std::uint64_t i = blockIdx.x * static_cast<std::uint64_t>(blockDim.x) + threadIdx.x;
    if (i < dim) s[i] = make_double2(i == 0 ? 1.0 : 0.0, 0.0);
}

__global__ void k_apply1(double2* s, std::uint64_t half, int bit, Mat2 U) {
    const std::uint64_t k = blockIdx.x * static_cast<std::uint64_t>(blockDim.x) + threadIdx.x;
    if (k >= half) return;
    const std::uint64_t low_mask = (1ULL << bit) - 1ULL;
    const std::uint64_t i0 = ((k & ~low_mask) << 1) | (k & low_mask);
    const std::uint64_t i1 = i0 | (1ULL << bit);
    const double2 a = s[i0], b = s[i1];
    s[i0] = cadd(cmul(U.u00, a), cmul(U.u01, b));
    s[i1] = cadd(cmul(U.u10, a), cmul(U.u11, b));
}

__global__ void k_apply_ctrl(double2* s, std::uint64_t quarter, int c, int t, Mat2 U) {
    const std::uint64_t k = blockIdx.x * static_cast<std::uint64_t>(blockDim.x) + threadIdx.x;
    if (k >= quarter) return;
    const int lo = c < t ? c : t, hi = c < t ? t : c;
    const std::uint64_t base = insert_two_zeros(k, lo, hi) | (1ULL << c);
    const std::uint64_t i0 = base, i1 = base | (1ULL << t);
    const double2 a = s[i0], b = s[i1];
    s[i0] = cadd(cmul(U.u00, a), cmul(U.u01, b));
    s[i1] = cadd(cmul(U.u10, a), cmul(U.u11, b));
}

__global__ void k_swap(double2* s, std::uint64_t quarter, int a, int b) {
    const std::uint64_t k = blockIdx.x * static_cast<std::uint64_t>(blockDim.x) + threadIdx.x;
    if (k >= quarter) return;
    const int lo = a < b ? a : b, hi = a < b ? b : a;
    const std::uint64_t base = insert_two_zeros(k, lo, hi);
    const std::uint64_t i01 = base | (1ULL << b), i10 = base | (1ULL << a);
    const double2 tmp = s[i01];
    s[i01] = s[i10];
    s[i10] = tmp;
}

// Block-level sum of two doubles, then one atomicAdd per block.
__device__ void block_reduce_add(double vx, double vy, double* out) {
    __shared__ double sx[kThreads], sy[kThreads];
    sx[threadIdx.x] = vx;
    sy[threadIdx.x] = vy;
    __syncthreads();
    const int tid = static_cast<int>(threadIdx.x);
    for (int w = static_cast<int>(blockDim.x) / 2; w > 0; w >>= 1) {
        if (tid < w) {
            sx[threadIdx.x] += sx[threadIdx.x + w];
            sy[threadIdx.x] += sy[threadIdx.x + w];
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        atomicAdd(&out[0], sx[0]);
        atomicAdd(&out[1], sy[0]);
    }
}

__global__ void k_prob1(const double2* s, std::uint64_t dim, int bit, double* out) {
    const std::uint64_t i = blockIdx.x * static_cast<std::uint64_t>(blockDim.x) + threadIdx.x;
    double v = 0.0;
    if (i < dim && ((i >> bit) & 1ULL)) v = s[i].x * s[i].x + s[i].y * s[i].y;
    block_reduce_add(v, 0.0, out);
}

__global__ void k_collapse(double2* s, std::uint64_t dim, int bit, int outcome, double factor) {
    const std::uint64_t i = blockIdx.x * static_cast<std::uint64_t>(blockDim.x) + threadIdx.x;
    if (i >= dim) return;
    if (static_cast<int>((i >> bit) & 1ULL) == outcome) {
        s[i].x *= factor;
        s[i].y *= factor;
    } else {
        s[i] = make_double2(0.0, 0.0);
    }
}

// sum_i conj(psi[i ^ x]) * phase(i) * psi[i], phase = base * (-1)^{popcount(i & z)}
__global__ void k_expect(const double2* s, std::uint64_t dim, std::uint64_t xm, std::uint64_t zm,
                         double2 base, double* out) {
    const std::uint64_t i = blockIdx.x * static_cast<std::uint64_t>(blockDim.x) + threadIdx.x;
    double vx = 0.0, vy = 0.0;
    if (i < dim) {
        const std::uint64_t j = i ^ xm;
        double2 ph = base;
        if (__popcll(i & zm) & 1) ph = make_double2(-ph.x, -ph.y);
        const double2 conj_j = make_double2(s[j].x, -s[j].y);
        const double2 term = cmul(conj_j, cmul(ph, s[i]));
        vx = term.x;
        vy = term.y;
    }
    block_reduce_add(vx, vy, out);
}

class GpuStatevector {
  public:
    GpuStatevector(int n, unsigned long long seed) : n_(n), dim_(1ULL << n), rng_(seed) {
        cuda_check(cudaMalloc(&d_state_, sizeof(double2) * dim_), "cudaMalloc state");
        cuda_check(cudaMalloc(&d_acc_, sizeof(double) * 2), "cudaMalloc acc");
        k_init<<<blocks_for(dim_), kThreads>>>(d_state_, dim_);
        cuda_check(cudaGetLastError(), "init");
    }
    ~GpuStatevector() {
        cudaFree(d_state_);
        cudaFree(d_acc_);
    }
    GpuStatevector(const GpuStatevector&) = delete;
    GpuStatevector& operator=(const GpuStatevector&) = delete;

    void seed(unsigned long long s) { rng_.seed(s); }

    void apply1(int q, const Mat2& U) {
        const std::uint64_t half = dim_ >> 1;
        k_apply1<<<blocks_for(half), kThreads>>>(d_state_, half, n_ - 1 - q, U);
        cuda_check(cudaGetLastError(), "apply1");
    }
    void apply_ctrl(int c, int t, const Mat2& U) {
        const std::uint64_t quarter = dim_ >> 2;
        k_apply_ctrl<<<blocks_for(quarter), kThreads>>>(d_state_, quarter, n_ - 1 - c, n_ - 1 - t, U);
        cuda_check(cudaGetLastError(), "apply_ctrl");
    }
    void swap(int a, int b) {
        if (a == b) return;
        const std::uint64_t quarter = dim_ >> 2;
        k_swap<<<blocks_for(quarter), kThreads>>>(d_state_, quarter, n_ - 1 - a, n_ - 1 - b);
        cuda_check(cudaGetLastError(), "swap");
    }

    int measure(int q) {
        const int bit = n_ - 1 - q;
        const double p1 = reduce([&] { k_prob1<<<blocks_for(dim_), kThreads>>>(d_state_, dim_, bit, d_acc_); }).x;
        const int outcome = std::uniform_real_distribution<double>(0.0, 1.0)(rng_) < p1 ? 1 : 0;
        const double norm = outcome ? std::sqrt(p1) : std::sqrt(std::max(0.0, 1.0 - p1));
        const double factor = norm > 1e-15 ? 1.0 / norm : 0.0;
        k_collapse<<<blocks_for(dim_), kThreads>>>(d_state_, dim_, bit, outcome, factor);
        cuda_check(cudaGetLastError(), "collapse");
        return outcome;
    }

    void sample(long long shots, char* out) {
        std::vector<double2> host(dim_);
        cuda_check(cudaMemcpy(host.data(), d_state_, sizeof(double2) * dim_, cudaMemcpyDeviceToHost), "copy");
        std::vector<double> probs(dim_);
        for (std::uint64_t i = 0; i < dim_; ++i) probs[i] = host[i].x * host[i].x + host[i].y * host[i].y;
        std::discrete_distribution<std::uint64_t> dist(probs.begin(), probs.end());
        for (long long s = 0; s < shots; ++s) {
            const std::uint64_t idx = dist(rng_);
            for (int q = 0; q < n_; ++q) out[s * n_ + q] = ((idx >> (n_ - 1 - q)) & 1ULL) ? '1' : '0';
        }
    }

    double2 expectation(const char* pauli) {
        std::uint64_t xm = 0, zm = 0;
        int ny = 0;
        for (int q = 0; q < n_; ++q) {
            const std::uint64_t b = 1ULL << (n_ - 1 - q);
            if (pauli[q] == 'X') xm |= b;
            else if (pauli[q] == 'Z') zm |= b;
            else if (pauli[q] == 'Y') { xm |= b; zm |= b; ++ny; }
        }
        const double2 phases[4] = {make_double2(1, 0), make_double2(0, 1), make_double2(-1, 0), make_double2(0, -1)};
        const double2 base = phases[ny % 4];  // Y = i X Z on each qubit
        return reduce([&] { k_expect<<<blocks_for(dim_), kThreads>>>(d_state_, dim_, xm, zm, base, d_acc_); });
    }

    void statevector(double* out) {
        // double2 is (re, im) interleaved, the same layout the wrapper expects.
        cuda_check(cudaMemcpy(out, d_state_, sizeof(double2) * dim_, cudaMemcpyDeviceToHost), "copy");
    }

  private:
    template <class F> double2 reduce(F&& launch) {
        cuda_check(cudaMemset(d_acc_, 0, sizeof(double) * 2), "memset");
        launch();
        cuda_check(cudaGetLastError(), "reduce");
        double h[2];
        cuda_check(cudaMemcpy(h, d_acc_, sizeof(double) * 2, cudaMemcpyDeviceToHost), "copy acc");
        return make_double2(h[0], h[1]);
    }

    int n_;
    std::uint64_t dim_;
    std::mt19937_64 rng_;
    double2* d_state_ = nullptr;
    double* d_acc_ = nullptr;
};

struct Handle {
    std::unique_ptr<GpuStatevector> engine;
    std::string err;
};

template <class F> int guarded(Handle* h, F&& f) {
    try {
        f();
        return 0;
    } catch (const std::exception& e) {
        h->err = e.what();
        return -1;
    }
}

Mat2 read_mat(const double* m) {
    return Mat2{make_double2(m[0], m[1]), make_double2(m[2], m[3]),
                make_double2(m[4], m[5]), make_double2(m[6], m[7])};
}

}  // namespace

extern "C" {

void* sv_create(int n, unsigned long long seed) {
    auto* h = new Handle();
    try {
        h->engine = std::make_unique<GpuStatevector>(n, seed);
    } catch (const std::exception& e) {
        h->err = e.what();
    }
    return h;
}
void sv_destroy(void* p) { delete static_cast<Handle*>(p); }
const char* sv_last_error(void* p) { return static_cast<Handle*>(p)->err.c_str(); }
int sv_ok(void* p) { return static_cast<Handle*>(p)->engine ? 1 : 0; }
void sv_seed(void* p, unsigned long long s) {
    auto* h = static_cast<Handle*>(p);
    if (h->engine) h->engine->seed(s);
}

#define SV_ENGINE(h) \
    if (!(h)->engine) return -1;

int sv_apply1(void* p, int q, const double* m) {
    auto* h = static_cast<Handle*>(p);
    SV_ENGINE(h);
    const Mat2 U = read_mat(m);
    return guarded(h, [&] { h->engine->apply1(q, U); });
}
int sv_apply_ctrl(void* p, int c, int t, const double* m) {
    auto* h = static_cast<Handle*>(p);
    SV_ENGINE(h);
    const Mat2 U = read_mat(m);
    return guarded(h, [&] { h->engine->apply_ctrl(c, t, U); });
}
int sv_swap(void* p, int a, int b) {
    auto* h = static_cast<Handle*>(p);
    SV_ENGINE(h);
    return guarded(h, [&] { h->engine->swap(a, b); });
}
int sv_measure(void* p, int q, int* out) {
    auto* h = static_cast<Handle*>(p);
    SV_ENGINE(h);
    return guarded(h, [&] { *out = h->engine->measure(q); });
}
int sv_sample(void* p, long long shots, char* out) {
    auto* h = static_cast<Handle*>(p);
    SV_ENGINE(h);
    return guarded(h, [&] { h->engine->sample(shots, out); });
}
int sv_expectation(void* p, const char* pauli, double* re, double* im) {
    auto* h = static_cast<Handle*>(p);
    SV_ENGINE(h);
    return guarded(h, [&] {
        const double2 v = h->engine->expectation(pauli);
        *re = v.x;
        *im = v.y;
    });
}
int sv_statevector(void* p, double* out) {
    auto* h = static_cast<Handle*>(p);
    SV_ENGINE(h);
    return guarded(h, [&] { h->engine->statevector(out); });
}

}  // extern "C"
