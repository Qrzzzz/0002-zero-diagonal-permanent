// n8_deg6_orbit.cpp
// Self-contained C++/OpenMP library for n=8 Degree-6 S_8 x Z_2 SOS certificate
// generation AND exact __int128 integer orbit/permanent evaluation.
// Compile: g++ -O3 -march=native -fopenmp -shared -fPIC n8_deg6_orbit.cpp -o libn8_deg6_orbit.so

#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <omp.h>

extern "C" {

static constexpr int N8 = 8;
static constexpr int G8 = 40320;
static constexpr double INV7 = 1.0 / 7.0;
static constexpr double INVG8 = 1.0 / 40320.0;

// Exact __int128 homogeneous decomposition: out_lo/out_hi store 7^(8-k) * Q_k(E) for k = 2..8
// where E has integer entries. Note: per( (J_8 - I_8) + 7*E ) = sum_{k=0}^8 7^k * (7^(8-k) Q_k(E))?
// Actually: per(U_8 + E) = 7^{-8} per( (J_8 - I_8) + 7 E ) = sum_{k=0}^8 7^{-(8-k)} * [t^k] per( (J_8 - I_8) + t E ).
// So c_k := [t^k] per((J_8 - I_8) + t E) is an EXACT integer, and Q_k(E) = c_k / 7^(8-k)!
void eval_Q_homog_n8_int128(int N_pts, const int64_t* E_pts, uint64_t* out_lo, int64_t* out_hi) {
    #pragma omp parallel for schedule(static)
    for (int a = 0; a < N_pts; ++a) {
        const int64_t* E = E_pts + (size_t)a * 64;
        __int128 Q[N8 + 1];
        for (int k = 0; k <= N8; ++k) Q[k] = 0;
        int64_t r0[N8] = {0}, r1[N8] = {0};
        int gray_prev = 0;
        for (int step = 1; step < (1 << N8); ++step) {
            int gray = step ^ (step >> 1);
            int diff = gray ^ gray_prev;
            int col = __builtin_ctz(diff);
            bool added = (gray & diff) != 0;
            if (added) {
                for (int i = 0; i < N8; ++i) {
                    r0[i] += (i == col ? 0 : 1);
                    r1[i] += E[i * N8 + col];
                }
            } else {
                for (int i = 0; i < N8; ++i) {
                    r0[i] -= (i == col ? 0 : 1);
                    r1[i] -= E[i * N8 + col];
                }
            }
            gray_prev = gray;
            int bits = __builtin_popcount(gray);
            __int128 sgn = ((N8 - bits) & 1) ? -1 : 1;

            __int128 p[N8 + 1];
            for (int k = 0; k <= N8; ++k) p[k] = 0;
            p[0] = sgn;
            for (int i = 0; i < N8; ++i) {
                __int128 c0 = r0[i], c1 = r1[i];
                for (int k = i; k >= 0; --k) {
                    p[k + 1] += p[k] * c1;
                    p[k] *= c0;
                }
            }
            for (int k = 0; k <= N8; ++k) Q[k] += p[k];
        }
        for (int k = 2; k <= 8; ++k) {
            size_t idx = (size_t)a * 7 + (k - 2);
            __int128 v = Q[k];
            out_lo[idx] = (uint64_t)v;
            out_hi[idx] = (int64_t)(v >> 64);
        }
    }
}

void eval_cands_ys_at_id(
    int N_sel,
    const double* E_sel,
    const uint8_t* perms,
    const int32_t* ys_idx,
    const int32_t* ys_sgn,
    int n_ys,
    int sgn_t,
    int n_cands,
    int deg,
    const int32_t* cand_edges,
    double* out_mat
) {
    #pragma omp parallel for schedule(static)
    for (int a = 0; a < N_sel; ++a) {
        const double* E = E_sel + (size_t)a * 64;
        double* dst = out_mat + (size_t)a * n_cands;
        for (int c = 0; c < n_cands; ++c) {
            const int32_t* ed = cand_edges + (size_t)c * (2 * deg);
            double acc = 0.0;
            for (int k = 0; k < n_ys; ++k) {
                const uint8_t* p = perms + (size_t)ys_idx[k] * 8;
                double v1 = 1.0, v2 = 1.0;
                for (int e = 0; e < deg; ++e) {
                    int r = p[ed[2 * e]];
                    int col = p[ed[2 * e + 1]];
                    v1 *= E[r * 8 + col];
                    v2 *= E[col * 8 + r];
                }
                acc += (double)ys_sgn[k] * (v1 + (double)sgn_t * v2);
            }
            dst[c] = acc;
        }
    }
}

// Exact __int128 evaluation of (1 if i==j else 2) * sum_{g in S_8} F_i(g*E) * F_j(g*E)
// for integer matrices E_pts (entries in [-3, 3]).
void eval_block_gram_n8_int128(
    int N_pts,
    const int64_t* E_pts,
    const uint8_t* perms,
    const uint16_t* comp_table,
    const int8_t* outer_sgn,
    int n_outer,
    const uint16_t* coset_id,
    const int8_t* coset_sgn,
    int n_cosets,
    int sgn_t,
    int d,
    const int32_t* degs,
    const int32_t* edges,
    uint64_t* out_lo,
    int64_t* out_hi
) {
    int n_tri = d * (d + 1) / 2;
    #pragma omp parallel
    {
        std::vector<int64_t> coset_acc((size_t)d * n_cosets);
        std::vector<int64_t> F_buf((size_t)d * G8);

        #pragma omp for schedule(dynamic, 2)
        for (int a = 0; a < N_pts; ++a) {
            const int64_t* E = E_pts + (size_t)a * 64;
            std::fill(coset_acc.begin(), coset_acc.end(), 0);

            for (int g = 0; g < G8; ++g) {
                const uint8_t* p = perms + (size_t)g * 8;
                int cid = (int)coset_id[g];
                int64_t cs = (int64_t)coset_sgn[g];
                for (int i = 0; i < d; ++i) {
                    const int32_t* ed = edges + (size_t)i * 6;
                    int dg = degs[i];
                    int64_t v1 = 1, v2 = 1;
                    for (int e = 0; e < dg; ++e) {
                        int r = p[ed[2 * e]];
                        int c = p[ed[2 * e + 1]];
                        v1 *= E[r * 8 + c];
                        v2 *= E[c * 8 + r];
                    }
                    coset_acc[(size_t)i * n_cosets + cid] += cs * (v1 + (int64_t)sgn_t * v2);
                }
            }

            for (int i = 0; i < d; ++i) {
                const int64_t* ca = coset_acc.data() + (size_t)i * n_cosets;
                int64_t* Fi = F_buf.data() + (size_t)i * G8;
                std::fill(Fi, Fi + G8, 0);
                for (int k = 0; k < n_outer; ++k) {
                    const uint16_t* ct = comp_table + (size_t)k * G8;
                    int64_t os = (int64_t)outer_sgn[k];
                    for (int g = 0; g < G8; ++g) {
                        int h = (int)ct[g];
                        Fi[g] += os * (int64_t)coset_sgn[h] * ca[coset_id[h]];
                    }
                }
            }

            size_t base = (size_t)a * n_tri;
            int idx = 0;
            for (int i = 0; i < d; ++i) {
                const int64_t* Fi = F_buf.data() + (size_t)i * G8;
                for (int j = i; j < d; ++j) {
                    const int64_t* Fj = F_buf.data() + (size_t)j * G8;
                    __int128 s = 0;
                    for (int g = 0; g < G8; ++g) s += (__int128)Fi[g] * (__int128)Fj[g];
                    if (i != j) s *= 2;
                    out_lo[base + idx] = (uint64_t)s;
                    out_hi[base + idx] = (int64_t)(s >> 64);
                    idx++;
                }
            }
        }
    }
}

} // extern "C"
