// exact_orbit_n7_int128_v2.cpp
// 100% EXACT __int128 orbit sum evaluator + exact integer Ryser permanent +
// UB-free exact i128->i256 matvec + exact sign-magnitude i128->strict IEEE-754 interval +
// IEEE-754 hardware directed-rounding Krawczyk-Rump verifier for n=7 Minc Conjecture 44 (Round 7).
//
// Compile with STRICT IEEE-754 rounding (NO -ffast-math!):
//   g++ -O3 -frounding-math -fopenmp -shared -fPIC exact_orbit_n7_int128_v2.cpp -o libexact_orbit_n7_int128_v2.so

#include <cstdint>
#include <cstddef>
#include <cstring>
#include <cmath>
#include <cfenv>
#include <vector>
#include <algorithm>
#include <omp.h>

#pragma STDC FENV_ACCESS ON

using i128 = __int128_t;
using u128 = unsigned __int128;
using u64  = uint64_t;
using i64  = int64_t;

// UB-free reconstruction of signed 128-bit integer from (lo_u64, hi_i64)
static inline i128 make_i128(u64 lo, i64 hi) {
    return (i128)(((u128)(u64)hi << 64) | (u128)lo);
}

// Implementation-defined-behavior-free split of signed 128-bit integer into (lo_u64, hi_i64)
static inline void split_i128(i128 val, u64& lo, i64& hi) {
    u128 u = (u128)val;
    lo = (u64)u;
    hi = (i64)(u64)(u >> 64);
}

// ============================================================================
// Exact 256-bit signed integer accumulator
// ============================================================================
struct i256 {
    u64 w[4]; // little-endian two's complement
};

static inline void i256_add_mul_i128(i256& acc, i128 a, i128 b) {
    bool neg = false;
    u128 ua, ub;
    if (a < 0) { neg = !neg; ua = -(u128)a; } else { ua = (u128)a; }
    if (b < 0) { neg = !neg; ub = -(u128)b; } else { ub = (u128)b; }

    u64 a0 = (u64)ua, a1 = (u64)(ua >> 64);
    u64 b0 = (u64)ub, b1 = (u64)(ub >> 64);

    u128 p00 = (u128)a0 * b0;
    u128 p01 = (u128)a0 * b1;
    u128 p10 = (u128)a1 * b0;
    u128 p11 = (u128)a1 * b1;

    u64 r0 = (u64)p00;
    u128 mid = (p00 >> 64) + (u64)p01 + (u64)p10;
    u64 r1 = (u64)mid;
    u128 hi = (mid >> 64) + (p01 >> 64) + (p10 >> 64) + (u64)p11;
    u64 r2 = (u64)hi;
    u64 r3 = (u64)(hi >> 64) + (u64)(p11 >> 64);

    if (neg) {
        r0 = ~r0; r1 = ~r1; r2 = ~r2; r3 = ~r3;
        u128 c = (u128)r0 + 1; r0 = (u64)c; c >>= 64;
        c += r1; r1 = (u64)c; c >>= 64;
        c += r2; r2 = (u64)c; c >>= 64;
        r3 += (u64)c;
    }

    u128 c = (u128)acc.w[0] + r0; acc.w[0] = (u64)c; c >>= 64;
    c += (u128)acc.w[1] + r1; acc.w[1] = (u64)c; c >>= 64;
    c += (u128)acc.w[2] + r2; acc.w[2] = (u64)c; c >>= 64;
    acc.w[3] += r3 + (u64)c;
}

// ============================================================================
// Noinline directed-rounding helpers (prevent any cross-fesetround CSE/hoisting)
// ============================================================================
[[gnu::noinline]] static double u128_to_double_cur_round(u128 u) {
    u64 u_hi = (u64)(u >> 64);
    u64 u_lo = (u64)u;
    // Both u_hi >= 0 and u_lo >= 0 -> SAME SIGN, ZERO CANCELLATION.
    // 0x1.0p64 = 2^64 is exact in IEEE-754 binary64.
    double d_hi = (double)u_hi;
    double d_lo = (double)u_lo;
    return d_hi * 0x1.0p64 + d_lo;
}

[[gnu::noinline]] static void interval_pass_down(
    int nrows,
    int ncols,
    const u64* lo_arr,
    const i64* hi_arr,
    const double* den_hi,
    double* out_lo,
    double* out_hi
) {
    #pragma omp parallel
    {
        fesetround(FE_DOWNWARD);
        asm volatile("" ::: "memory");
        #pragma omp for schedule(static)
        for (int i = 0; i < nrows; ++i) {
            const size_t base = (size_t)i * ncols;
            for (int j = 0; j < ncols; ++j) {
                const size_t idx = base + j;
                i128 val = make_i128(lo_arr[idx], hi_arr[idx]);
                if (val == 0) {
                    out_lo[idx] = 0.0;
                } else if (val > 0) {
                    double num_lo = u128_to_double_cur_round((u128)val);
                    // num_lo <= val, den_hi[j] >= den > 0, division rounded DOWN
                    out_lo[idx] = num_lo / den_hi[j];
                } else {
                    u128 u = -(u128)val; // safe even for INT128_MIN
                    double num_lo = u128_to_double_cur_round(u);
                    // num_lo / den_hi[j] <= u / den => -(num_lo / den_hi[j]) >= -u / den = val / den
                    out_hi[idx] = -(num_lo / den_hi[j]);
                }
            }
        }
        fesetround(FE_TONEAREST);
    }
}

[[gnu::noinline]] static void interval_pass_up(
    int nrows,
    int ncols,
    const u64* lo_arr,
    const i64* hi_arr,
    const double* den_lo,
    double* out_lo,
    double* out_hi
) {
    #pragma omp parallel
    {
        fesetround(FE_UPWARD);
        asm volatile("" ::: "memory");
        #pragma omp for schedule(static)
        for (int i = 0; i < nrows; ++i) {
            const size_t base = (size_t)i * ncols;
            for (int j = 0; j < ncols; ++j) {
                const size_t idx = base + j;
                i128 val = make_i128(lo_arr[idx], hi_arr[idx]);
                if (val == 0) {
                    out_hi[idx] = 0.0;
                } else if (val > 0) {
                    double num_hi = u128_to_double_cur_round((u128)val);
                    // num_hi >= val, 0 < den_lo[j] <= den, division rounded UP
                    out_hi[idx] = num_hi / den_lo[j];
                } else {
                    u128 u = -(u128)val;
                    double num_hi = u128_to_double_cur_round(u);
                    // num_hi / den_lo[j] >= u / den => -(num_hi / den_lo[j]) <= -u / den = val / den
                    out_lo[idx] = -(num_hi / den_lo[j]);
                }
            }
        }
        fesetround(FE_TONEAREST);
    }
}

[[gnu::noinline]] static void krawczyk_row_up(
    int n,
    const double* Wi,
    const double* Vm_T,
    const double* Vr_T,
    double* hi_tot_row,
    double* rad_sum_row,
    double* out_w_row
) {
    fesetround(FE_UPWARD);
    asm volatile("" ::: "memory");
    double w_row = 0.0;
    for (int k = 0; k < n; ++k) {
        w_row += std::fabs(Wi[k]);
    }
    *out_w_row = w_row;

    for (int j = 0; j < n; ++j) {
        const double* Vmj = Vm_T + (size_t)j * n;
        const double* Vrj = Vr_T + (size_t)j * n;
        double s_hi = 0.0;
        double rad_sum = 0.0;
        for (int k = 0; k < n; ++k) {
            s_hi += Wi[k] * Vmj[k];
            rad_sum += std::fabs(Wi[k]) * Vrj[k];
        }
        hi_tot_row[j] = s_hi + rad_sum;
        rad_sum_row[j] = rad_sum;
    }
}

[[gnu::noinline]] static void krawczyk_row_down(
    int n,
    const double* Wi,
    const double* Vm_T,
    const double* rad_sum_row,
    double* lo_tot_row
) {
    fesetround(FE_DOWNWARD);
    asm volatile("" ::: "memory");
    for (int j = 0; j < n; ++j) {
        const double* Vmj = Vm_T + (size_t)j * n;
        double s_lo = 0.0;
        for (int k = 0; k < n; ++k) {
            s_lo += Wi[k] * Vmj[k];
        }
        lo_tot_row[j] = s_lo - rad_sum_row[j];
    }
}

[[gnu::noinline]] static double krawczyk_row_err_up(
    int i,
    int n,
    const double* lo_tot_row,
    const double* hi_tot_row
) {
    fesetround(FE_UPWARD);
    asm volatile("" ::: "memory");
    double row_rho = 0.0;
    for (int j = 0; j < n; ++j) {
        double lo_t = lo_tot_row[j];
        double hi_t = hi_tot_row[j];
        if (!std::isfinite(lo_t) || !std::isfinite(hi_t) || lo_t > hi_t) {
            return INFINITY;
        }
        double target = (i == j) ? 1.0 : 0.0;
        double e1 = hi_t - target;
        double e2 = target - lo_t;
        double err = (e1 > e2) ? e1 : e2;
        if (err < 0.0) err = 0.0;
        row_rho += err;
    }
    return row_rho;
}

extern "C" {

// Exact __int128 Ryser permanent of a 7x7 int64 matrix A
static inline i128 perm7_ryser_i128(const i64* A) {
    i128 total = 0;
    for (int mask = 1; mask < 128; ++mask) {
        i128 prod = 1;
        for (int i = 0; i < 7; ++i) {
            const i64* row = A + i * 7;
            i64 s = 0;
            for (int j = 0; j < 7; ++j) {
                if (mask & (1 << j)) s += row[j];
            }
            prod *= (i128)s;
        }
        int bits = __builtin_popcount(mask);
        if ((7 - bits) & 1) total -= prod;
        else total += prod;
    }
    return total;
}

// Compute EXACT integer values of 6^7 * S^7 * per(U_7 + t * (E_int / S))
// = per(S*(J_7 - I_7) + 6*t*E_int) for t in {-3,-2,-1,1,2,3,4} on N_pts exact integer matrices E_int.
void eval_per_exact_i128(
    int N_pts,
    i64 S_scale,
    const i64* E_int,
    u64* out_lo,
    i64* out_hi
) {
    const i64 ts[7] = {-3, -2, -1, 1, 2, 3, 4};
    #pragma omp parallel for schedule(static)
    for (int a = 0; a < N_pts; ++a) {
        const i64* E = E_int + (size_t)a * 49;
        i64 A[49];
        for (int k = 0; k < 7; ++k) {
            i64 c6t = 6 * ts[k];
            for (int i = 0; i < 7; ++i) {
                for (int j = 0; j < 7; ++j) {
                    A[i * 7 + j] = (i == j ? 0 : S_scale) + c6t * E[i * 7 + j];
                }
            }
            i128 val = perm7_ryser_i128(A);
            split_i128(val, out_lo[(size_t)a * 7 + k], out_hi[(size_t)a * 7 + k]);
        }
    }
}

// 100% EXACT __int128 evaluation of degree-split orbit sums
void eval_block_orbits_i128(
    int N_pts,
    const int32_t* n_pts_deg,
    const i64* E_int,
    const int32_t* perms,
    const int32_t* comp_table,
    const int32_t* outer_sgn,
    int n_outer,
    const int32_t* coset_id,
    const int32_t* coset_sgn,
    int n_cosets,
    int sgn_t,
    int n_polys,
    const int32_t* poly_degs,
    const int32_t* poly_edges,
    int n_p1,
    int n_pairs0,
    const int32_t* pair_i_p0,
    const int32_t* pair_j_p0,
    const int32_t* pair_deg_p0,
    const int32_t* pair_col_p0,
    u64** out_p0_lo,
    i64** out_p0_hi,
    const int32_t* stride_p0,
    int n_pairs1,
    const int32_t* pair_i_p1,
    const int32_t* pair_j_p1,
    const int32_t* pair_deg_p1,
    const int32_t* pair_col_p1,
    u64** out_p1_lo,
    i64** out_p1_hi,
    const int32_t* stride_p1
) {
    const int G = 5040;
    int poly_max_pt[5];
    poly_max_pt[0] = 0;
    poly_max_pt[1] = n_pts_deg[6];
    poly_max_pt[2] = n_pts_deg[7];
    poly_max_pt[3] = N_pts;
    poly_max_pt[4] = N_pts;

    std::vector<int> p0_by_deg[9];
    for (int idx = 0; idx < n_pairs0; ++idx) p0_by_deg[pair_deg_p0[idx]].push_back(idx);
    std::vector<int> p1_by_deg[7];
    for (int idx = 0; idx < n_pairs1; ++idx) p1_by_deg[pair_deg_p1[idx]].push_back(idx);

    #pragma omp parallel
    {
        std::vector<i64> F_all((size_t)n_polys * G);
        std::vector<i64> coset_sum(n_cosets);
        std::vector<i64> M1(G);

        #pragma omp for schedule(dynamic, 8)
        for (int a = 0; a < N_pts; ++a) {
            const i64* E = E_int + (size_t)a * 49;

            for (int p = 0; p < n_polys; ++p) {
                const int deg = poly_degs[p];
                if (a >= poly_max_pt[deg]) continue;

                const int32_t* ed = poly_edges + p * 8;
                std::fill(coset_sum.begin(), coset_sum.end(), (i64)0);

                if (deg == 1) {
                    int i0 = ed[0], j0 = ed[1];
                    for (int g = 0; g < G; ++g) {
                        const int32_t* pg = perms + g * 7;
                        int r0 = pg[i0], c0 = pg[j0];
                        i64 m1 = E[r0 * 7 + c0];
                        i64 m2 = E[c0 * 7 + r0];
                        coset_sum[coset_id[g]] += (i64)coset_sgn[g] * ((sgn_t > 0) ? (m1 + m2) : (m1 - m2));
                    }
                } else if (deg == 2) {
                    int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3];
                    for (int g = 0; g < G; ++g) {
                        const int32_t* pg = perms + g * 7;
                        int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1];
                        i64 m1 = E[r0 * 7 + c0] * E[r1 * 7 + c1];
                        i64 m2 = E[c0 * 7 + r0] * E[c1 * 7 + r1];
                        coset_sum[coset_id[g]] += (i64)coset_sgn[g] * ((sgn_t > 0) ? (m1 + m2) : (m1 - m2));
                    }
                } else if (deg == 3) {
                    int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3], i2 = ed[4], j2 = ed[5];
                    for (int g = 0; g < G; ++g) {
                        const int32_t* pg = perms + g * 7;
                        int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1], r2 = pg[i2], c2 = pg[j2];
                        i64 m1 = E[r0 * 7 + c0] * E[r1 * 7 + c1] * E[r2 * 7 + c2];
                        i64 m2 = E[c0 * 7 + r0] * E[c1 * 7 + r1] * E[c2 * 7 + r2];
                        coset_sum[coset_id[g]] += (i64)coset_sgn[g] * ((sgn_t > 0) ? (m1 + m2) : (m1 - m2));
                    }
                } else {
                    int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3];
                    int i2 = ed[4], j2 = ed[5], i3 = ed[6], j3 = ed[7];
                    for (int g = 0; g < G; ++g) {
                        const int32_t* pg = perms + g * 7;
                        int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1];
                        int r2 = pg[i2], c2 = pg[j2], r3 = pg[i3], c3 = pg[j3];
                        i64 m1 = (E[r0 * 7 + c0] * E[r1 * 7 + c1]) * (E[r2 * 7 + c2] * E[r3 * 7 + c3]);
                        i64 m2 = (E[c0 * 7 + r0] * E[c1 * 7 + r1]) * (E[c2 * 7 + r2] * E[c3 * 7 + r3]);
                        coset_sum[coset_id[g]] += (i64)coset_sgn[g] * ((sgn_t > 0) ? (m1 + m2) : (m1 - m2));
                    }
                }

                for (int g = 0; g < G; ++g) M1[g] = (i64)coset_sgn[g] * coset_sum[coset_id[g]];

                i64* Fp = F_all.data() + (size_t)p * G;
                std::fill(Fp, Fp + G, (i64)0);
                for (int k = 0; k < n_outer; ++k) {
                    const int32_t* ct = comp_table + k * G;
                    const i64 sgn = (i64)outer_sgn[k];
                    for (int g = 0; g < G; ++g) Fp[g] += sgn * M1[ct[g]];
                }
            }

            for (int d = 2; d <= 8; ++d) {
                if (a >= n_pts_deg[d] || p0_by_deg[d].empty()) continue;
                u64* r_lo = out_p0_lo[d] + (size_t)a * stride_p0[d];
                i64* r_hi = out_p0_hi[d] + (size_t)a * stride_p0[d];
                for (int idx : p0_by_deg[d]) {
                    int i = pair_i_p0[idx], j = pair_j_p0[idx];
                    const i64* Fi = F_all.data() + (size_t)i * G;
                    const i64* Fj = F_all.data() + (size_t)j * G;
                    i128 s = 0;
                    for (int g = 0; g < G; ++g) s += (i128)Fi[g] * (i128)Fj[g];
                    if (i != j) s *= 2;
                    int col = pair_col_p0[idx];
                    split_i128(s, r_lo[col], r_hi[col]);
                }
            }

            for (int d = 2; d <= 6; ++d) {
                int max_a = std::max(n_pts_deg[d], n_pts_deg[d + 2]);
                if (a >= max_a || p1_by_deg[d].empty()) continue;
                u64* r_lo = out_p1_lo[d] + (size_t)a * stride_p1[d];
                i64* r_hi = out_p1_hi[d] + (size_t)a * stride_p1[d];
                for (int idx : p1_by_deg[d]) {
                    int i = pair_i_p1[idx], j = pair_j_p1[idx];
                    const i64* Fi = F_all.data() + (size_t)i * G;
                    const i64* Fj = F_all.data() + (size_t)j * G;
                    i128 s = 0;
                    for (int g = 0; g < G; ++g) s += (i128)Fi[g] * (i128)Fj[g];
                    if (i != j) s *= 2;
                    int col = pair_col_p1[idx];
                    split_i128(s, r_lo[col], r_hi[col]);
                }
            }
        }
    }
}

// UB-free exact 256-bit signed integer matrix-vector product: out[a] = sum_k M[a, k] * x[k]
void exact_matvec_i128_to_i256(
    int nrows,
    int ncols,
    const u64* M_lo,
    const i64* M_hi,
    const u64* x_lo,
    const i64* x_hi,
    u64* out_w
) {
    #pragma omp parallel for schedule(static)
    for (int a = 0; a < nrows; ++a) {
        i256 acc = {{0, 0, 0, 0}};
        const u64* mlo = M_lo + (size_t)a * ncols;
        const i64* mhi = M_hi + (size_t)a * ncols;
        for (int k = 0; k < ncols; ++k) {
            i128 mv = make_i128(mlo[k], mhi[k]);
            i128 xv = make_i128(x_lo[k], x_hi[k]);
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

// EXACT sign-magnitude conversion of signed i128 matrix divided by positive per-column i128 denominators
// into provably rigorous IEEE-754 intervals [out_lo, out_hi] satisfying:
//   out_lo[i,j] <= val[i,j] / denom[j] <= out_hi[i,j]
// using hardware FE_DOWNWARD / FE_UPWARD with ZERO cancellation!
void i128_buf_to_strict_interval(
    int nrows,
    int ncols,
    const u64* lo_arr,
    const i64* hi_arr,
    const u64* den_lo_arr,
    const i64* den_hi_arr,
    double* out_lo,
    double* out_hi
) {
    std::vector<double> den_lo(ncols);
    std::vector<double> den_hi(ncols);
    bool bad_den = false;

    fesetround(FE_DOWNWARD);
    asm volatile("" ::: "memory");
    for (int j = 0; j < ncols; ++j) {
        i128 d_signed = make_i128(den_lo_arr[j], den_hi_arr[j]);
        if (d_signed <= 0) {
            bad_den = true;
            den_lo[j] = NAN;
        } else {
            den_lo[j] = u128_to_double_cur_round((u128)d_signed);
        }
    }

    fesetround(FE_UPWARD);
    asm volatile("" ::: "memory");
    for (int j = 0; j < ncols; ++j) {
        i128 d_signed = make_i128(den_lo_arr[j], den_hi_arr[j]);
        if (d_signed <= 0) {
            bad_den = true;
            den_hi[j] = NAN;
        } else {
            den_hi[j] = u128_to_double_cur_round((u128)d_signed);
        }
    }
    fesetround(FE_TONEAREST);

    if (bad_den) {
        const size_t total = (size_t)nrows * ncols;
        for (size_t idx = 0; idx < total; ++idx) {
            out_lo[idx] = NAN;
            out_hi[idx] = NAN;
        }
        return;
    }

    interval_pass_down(nrows, ncols, lo_arr, hi_arr, den_hi.data(), out_lo, out_hi);
    interval_pass_up(nrows, ncols, lo_arr, hi_arr, den_lo.data(), out_lo, out_hi);
    fesetround(FE_TONEAREST);
}

// RIGOROUS IEEE-754 DIRECTED-ROUNDING UPPER BOUND ON ||I - W * [V_lo, V_hi]||_inf!
// Given exact float64 matrix W (n x n) and rigorous interval matrix [V_lo, V_hi] (n x n)
// (where V_exact[k, j] in [V_lo[k, j], V_hi[k, j]] for all k, j),
// computes mathematically rigorous upper bounds on:
//   rho = max_i sum_j |delta_{ij} - sum_k W[i,k] * V_exact[k,j]|
//   w_inf = max_i sum_k |W[i,k]|
// using hardware FE_UPWARD / FE_DOWNWARD!
void rigorous_krawczyk_rho(
    int n,
    const double* W,
    const double* V_lo,
    const double* V_hi,
    double* out_rho_hi,
    double* out_w_inf_hi
) {
    std::vector<double> Vm_T((size_t)n * n);
    std::vector<double> Vr_T((size_t)n * n);
    bool invalid = false;

    fesetround(FE_UPWARD);
    asm volatile("" ::: "memory");
    for (int k = 0; k < n; ++k) {
        for (int j = 0; j < n; ++j) {
            double lo = V_lo[(size_t)k * n + j];
            double hi = V_hi[(size_t)k * n + j];
            if (!std::isfinite(lo) || !std::isfinite(hi) || lo > hi) {
                invalid = true;
            }
            // Under FE_UPWARD:
            //   mid = fl_up(0.5 * fl_up(lo + hi)) (any finite center)
            //   r1 = fl_up(hi - mid) >= hi - mid  =>  mid + rad >= hi
            //   r2 = fl_up(mid - lo) >= mid - lo  =>  mid - rad <= lo
            double mid = 0.5 * (lo + hi);
            double r1 = hi - mid;
            double r2 = mid - lo;
            double rad = (r1 > r2) ? r1 : r2;
            if (rad < 0.0) rad = 0.0;
            if (!std::isfinite(mid) || !std::isfinite(rad)) {
                invalid = true;
            }
            Vm_T[(size_t)j * n + k] = mid;
            Vr_T[(size_t)j * n + k] = rad;
        }
    }
    fesetround(FE_TONEAREST);

    if (invalid) {
        *out_rho_hi = INFINITY;
        *out_w_inf_hi = INFINITY;
        return;
    }

    double global_rho = 0.0;
    double global_w = 0.0;

    #pragma omp parallel
    {
        double local_rho = 0.0;
        double local_w = 0.0;
        std::vector<double> hi_tot_row(n);
        std::vector<double> rad_sum_row(n);
        std::vector<double> lo_tot_row(n);

        #pragma omp for schedule(static)
        for (int i = 0; i < n; ++i) {
            const double* Wi = W + (size_t)i * n;
            double w_row = 0.0;
            krawczyk_row_up(n, Wi, Vm_T.data(), Vr_T.data(), hi_tot_row.data(), rad_sum_row.data(), &w_row);
            if (!std::isfinite(w_row) || w_row > local_w) local_w = std::isfinite(w_row) ? w_row : INFINITY;

            krawczyk_row_down(n, Wi, Vm_T.data(), rad_sum_row.data(), lo_tot_row.data());

            double row_rho = krawczyk_row_err_up(i, n, lo_tot_row.data(), hi_tot_row.data());
            if (!std::isfinite(row_rho) || row_rho > local_rho) local_rho = std::isfinite(row_rho) ? row_rho : INFINITY;
        }
        fesetround(FE_TONEAREST);

        #pragma omp critical
        {
            if (local_rho > global_rho) global_rho = local_rho;
            if (local_w > global_w) global_w = local_w;
        }
    }
    fesetround(FE_TONEAREST);
    *out_rho_hi = global_rho;
    *out_w_inf_hi = global_w;
}

} // extern "C"
