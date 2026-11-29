// exact_i256_matvec.cpp
// Exact 256-bit signed integer matrix-vector product: out[a] = sum_k M[a, k] * x[k]
#include <cstdint>
#include <cstddef>
#include <omp.h>

struct i256 {
    uint64_t w[4]; // little-endian two's complement
};

static inline void i256_add_mul_i128(i256& acc, __int128_t a, __int128_t b) {
    bool neg = false;
    unsigned __int128 ua, ub;
    if (a < 0) { neg = !neg; ua = (unsigned __int128)(-(a + 1)) + 1; } else { ua = (unsigned __int128)a; }
    if (b < 0) { neg = !neg; ub = (unsigned __int128)(-(b + 1)) + 1; } else { ub = (unsigned __int128)b; }

    uint64_t a0 = (uint64_t)ua, a1 = (uint64_t)(ua >> 64);
    uint64_t b0 = (uint64_t)ub, b1 = (uint64_t)(ub >> 64);

    unsigned __int128 p00 = (unsigned __int128)a0 * b0;
    unsigned __int128 p01 = (unsigned __int128)a0 * b1;
    unsigned __int128 p10 = (unsigned __int128)a1 * b0;
    unsigned __int128 p11 = (unsigned __int128)a1 * b1;

    uint64_t r0 = (uint64_t)p00;
    unsigned __int128 mid = (p00 >> 64) + (uint64_t)p01 + (uint64_t)p10;
    uint64_t r1 = (uint64_t)mid;
    unsigned __int128 hi = (mid >> 64) + (p01 >> 64) + (p10 >> 64) + (uint64_t)p11;
    uint64_t r2 = (uint64_t)hi;
    uint64_t r3 = (uint64_t)(hi >> 64) + (uint64_t)(p11 >> 64);

    if (neg) {
        r0 = ~r0; r1 = ~r1; r2 = ~r2; r3 = ~r3;
        unsigned __int128 c = (unsigned __int128)r0 + 1; r0 = (uint64_t)c; c >>= 64;
        c += r1; r1 = (uint64_t)c; c >>= 64;
        c += r2; r2 = (uint64_t)c; c >>= 64;
        r3 += (uint64_t)c;
    }

    unsigned __int128 c = (unsigned __int128)acc.w[0] + r0; acc.w[0] = (uint64_t)c; c >>= 64;
    c += (unsigned __int128)acc.w[1] + r1; acc.w[1] = (uint64_t)c; c >>= 64;
    c += (unsigned __int128)acc.w[2] + r2; acc.w[2] = (uint64_t)c; c >>= 64;
    acc.w[3] += r3 + (uint64_t)c;
}

extern "C" {

void exact_matvec_i128_to_i256(
    int nrows,
    int ncols,
    const uint64_t* M_lo,
    const int64_t* M_hi,
    const uint64_t* x_lo,
    const int64_t* x_hi,
    uint64_t* out_w
) {
    #pragma omp parallel for schedule(static)
    for (int a = 0; a < nrows; ++a) {
        i256 acc = {{0, 0, 0, 0}};
        const uint64_t* mlo = M_lo + (size_t)a * ncols;
        const int64_t*  mhi = M_hi + (size_t)a * ncols;
        for (int k = 0; k < ncols; ++k) {
            __int128_t mv = ((__int128_t)mhi[k] << 64) | mlo[k];
            __int128_t xv = ((__int128_t)x_hi[k] << 64) | x_lo[k];
            if (mv != 0 && xv != 0) {
                i256_add_mul_i128(acc, mv, xv);
            }
        }
        out_w[(size_t)a * 4 + 0] = acc.w[0];
        out_w[(size_t)a * 4 + 1] = acc.w[1];
        out_w[(size_t)a * 4 + 2] = acc.w[2];
        out_w[(size_t)a * 4 + 3] = acc.w[3];
    }
}

} // extern "C"
