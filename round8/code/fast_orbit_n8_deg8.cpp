// fast_orbit_n8_deg8.cpp
// Ultra-fast C++/OpenMP/AVX-512 library for n=8 Degree-8 S_8 x Z_2 factored Young symmetrizer
// orbit evaluation with homogeneous degree splitting, uint8/uint16 compact tables, and
// cache-blocked AVX-512 Gram matrix accumulation.
//
// Compile: g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC fast_orbit_n8_deg8.cpp -o libfast_orbit_n8_deg8.so

#include <algorithm>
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

// Exact Q_2..Q_8 homogeneous decomposition of per(U_8 + E) for N_pts matrices E in T_8
void eval_Q_homog_n8(int N_pts, const double* E_pts, double* out_Q) {
    // out_Q: double[N_pts * 7] storing Q_2, Q_3, Q_4, Q_5, Q_6, Q_7, Q_8
    #pragma omp parallel for schedule(static)
    for (int a = 0; a < N_pts; ++a) {
        const double* E = E_pts + (size_t)a * 64;
        double Q[N8 + 1] = {0.0};
        double r0[N8] = {0.0}, r1[N8] = {0.0};
        int gray_prev = 0;
        for (int step = 1; step < (1 << N8); ++step) {
            int gray = step ^ (step >> 1);
            int diff = gray ^ gray_prev;
            int col = __builtin_ctz(diff);
            bool added = (gray & diff) != 0;
            if (added) {
                for (int i = 0; i < N8; ++i) {
                    r0[i] += (i == col ? 0.0 : INV7);
                    r1[i] += E[i * N8 + col];
                }
            } else {
                for (int i = 0; i < N8; ++i) {
                    r0[i] -= (i == col ? 0.0 : INV7);
                    r1[i] -= E[i * N8 + col];
                }
            }
            gray_prev = gray;
            int bits = __builtin_popcount(gray);
            double sgn = ((N8 - bits) & 1) ? -1.0 : 1.0;

            double p[N8 + 1] = {0.0};
            p[0] = sgn;
            for (int i = 0; i < N8; ++i) {
                double c0 = r0[i], c1 = r1[i];
                for (int k = i; k >= 0; --k) {
                    p[k + 1] += p[k] * c1;
                    p[k] *= c0;
                }
            }
            for (int k = 0; k <= N8; ++k) Q[k] += p[k];
        }
        double* dst = out_Q + (size_t)a * 7;
        for (int k = 2; k <= 8; ++k) dst[k - 2] = Q[k];
    }
}

// Fast candidate evaluation at identity for degrees 1..4
void eval_candidates_at_id_n8_deg8(
    int N_sel,
    const double* E_sel,
    const uint8_t* perms,       // uint8[40320 * 8]
    const int32_t* outer_idx,
    const int32_t* outer_sgn,
    int n_outer,
    const uint16_t* coset_id,
    const int8_t* coset_sgn,
    int n_cosets,
    int sgn_t,
    int n_cands,
    int deg,
    const int32_t* cand_edges,
    double* out_vals
) {
    std::vector<double> coset_weight(n_cosets, 0.0);
    for (int k = 0; k < n_outer; ++k) {
        int g = outer_idx[k];
        coset_weight[coset_id[g]] += (double)(outer_sgn[k] * (int)coset_sgn[g]);
    }
    std::vector<int32_t> active_g;
    std::vector<double> active_w;
    for (int g = 0; g < G8; ++g) {
        double w = coset_weight[coset_id[g]] * (double)coset_sgn[g];
        if (w != 0.0) {
            active_g.push_back(g);
            active_w.push_back(w);
        }
    }
    int n_act = (int)active_g.size();

    #pragma omp parallel for schedule(static)
    for (int c = 0; c < n_cands; ++c) {
        const int32_t* ed = cand_edges + (size_t)c * 2 * deg;
        double* dst = out_vals + (size_t)c * N_sel;
        if (deg == 1) {
            int i0 = ed[0], j0 = ed[1];
            for (int a = 0; a < N_sel; ++a) {
                const double* E = E_sel + (size_t)a * 64;
                double s = 0.0;
                for (int idx = 0; idx < n_act; ++idx) {
                    const uint8_t* pg = perms + (size_t)active_g[idx] * 8;
                    int r0 = pg[i0], c0 = pg[j0];
                    double m1 = E[r0 * 8 + c0], m2 = E[c0 * 8 + r0];
                    s += active_w[idx] * ((sgn_t > 0) ? (m1 + m2) : (m1 - m2));
                }
                dst[a] = s;
            }
        } else if (deg == 2) {
            int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3];
            for (int a = 0; a < N_sel; ++a) {
                const double* E = E_sel + (size_t)a * 64;
                double s = 0.0;
                for (int idx = 0; idx < n_act; ++idx) {
                    const uint8_t* pg = perms + (size_t)active_g[idx] * 8;
                    int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1];
                    double m1 = E[r0 * 8 + c0] * E[r1 * 8 + c1];
                    double m2 = E[c0 * 8 + r0] * E[c1 * 8 + r1];
                    s += active_w[idx] * ((sgn_t > 0) ? (m1 + m2) : (m1 - m2));
                }
                dst[a] = s;
            }
        } else if (deg == 3) {
            int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3], i2 = ed[4], j2 = ed[5];
            for (int a = 0; a < N_sel; ++a) {
                const double* E = E_sel + (size_t)a * 64;
                double s = 0.0;
                for (int idx = 0; idx < n_act; ++idx) {
                    const uint8_t* pg = perms + (size_t)active_g[idx] * 8;
                    int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1], r2 = pg[i2], c2 = pg[j2];
                    double m1 = E[r0 * 8 + c0] * E[r1 * 8 + c1] * E[r2 * 8 + c2];
                    double m2 = E[c0 * 8 + r0] * E[c1 * 8 + r1] * E[c2 * 8 + r2];
                    s += active_w[idx] * ((sgn_t > 0) ? (m1 + m2) : (m1 - m2));
                }
                dst[a] = s;
            }
        } else {
            int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3];
            int i2 = ed[4], j2 = ed[5], i3 = ed[6], j3 = ed[7];
            for (int a = 0; a < N_sel; ++a) {
                const double* E = E_sel + (size_t)a * 64;
                double s = 0.0;
                for (int idx = 0; idx < n_act; ++idx) {
                    const uint8_t* pg = perms + (size_t)active_g[idx] * 8;
                    int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1];
                    int r2 = pg[i2], c2 = pg[j2], r3 = pg[i3], c3 = pg[j3];
                    double m1 = (E[r0 * 8 + c0] * E[r1 * 8 + c1]) * (E[r2 * 8 + c2] * E[r3 * 8 + c3]);
                    double m2 = (E[c0 * 8 + r0] * E[c1 * 8 + r1]) * (E[c2 * 8 + r2] * E[c3 * 8 + r3]);
                    s += active_w[idx] * ((sgn_t > 0) ? (m1 + m2) : (m1 - m2));
                }
                dst[a] = s;
            }
        }
    }
}

// Cache-blocked AVX-512 symmetric Gram matrix: G_out[i*n + j] = sum_{g=0}^{G8-1} F[i, g] * F[j, g]
// for 0 <= i <= j < n, where F is row-major (n x G8).
static inline void fast_syrk_upper(int n, const double* F, double* G_out) {
    std::memset(G_out, 0, (size_t)n * n * sizeof(double));
    constexpr int BG = 512;
    for (int g0 = 0; g0 < G8; g0 += BG) {
        int glen = std::min(BG, G8 - g0);
        for (int i = 0; i < n; ++i) {
            const double* Fi = F + (size_t)i * G8 + g0;
            double* Gi = G_out + (size_t)i * n;
            int j = i;
            for (; j + 3 < n; j += 4) {
                const double* Fj0 = F + (size_t)(j + 0) * G8 + g0;
                const double* Fj1 = F + (size_t)(j + 1) * G8 + g0;
                const double* Fj2 = F + (size_t)(j + 2) * G8 + g0;
                const double* Fj3 = F + (size_t)(j + 3) * G8 + g0;
                double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                #pragma omp simd reduction(+:s0,s1,s2,s3)
                for (int k = 0; k < glen; ++k) {
                    double v = Fi[k];
                    s0 += v * Fj0[k];
                    s1 += v * Fj1[k];
                    s2 += v * Fj2[k];
                    s3 += v * Fj3[k];
                }
                Gi[j + 0] += s0;
                Gi[j + 1] += s1;
                Gi[j + 2] += s2;
                Gi[j + 3] += s3;
            }
            for (; j < n; ++j) {
                const double* Fj = F + (size_t)j * G8 + g0;
                double s0 = 0.0;
                #pragma omp simd reduction(+:s0)
                for (int k = 0; k < glen; ++k) {
                    s0 += Fi[k] * Fj[k];
                }
                Gi[j] += s0;
            }
        }
    }
}

// Compute single polynomial Young-symmetrized orbit Fp[0..G8-1]
static inline void compute_poly_orbit_n8(
    const double* E,
    const uint8_t* perms,
    const uint16_t* comp_table,
    const int8_t* outer_sgn,
    int n_outer,
    const uint16_t* coset_id,
    const int8_t* coset_sgn,
    int n_cosets,
    int sgn_t,
    int deg,
    const int32_t* ed,
    double* coset_sum,
    double* M1,
    double* Fp
) {
    std::memset(coset_sum, 0, (size_t)n_cosets * sizeof(double));
    if (deg == 1) {
        int i0 = ed[0], j0 = ed[1];
        if (sgn_t > 0) {
            for (int g = 0; g < G8; ++g) {
                const uint8_t* pg = perms + (size_t)g * 8;
                int r0 = pg[i0], c0 = pg[j0];
                coset_sum[coset_id[g]] += (double)coset_sgn[g] * (E[r0 * 8 + c0] + E[c0 * 8 + r0]);
            }
        } else {
            for (int g = 0; g < G8; ++g) {
                const uint8_t* pg = perms + (size_t)g * 8;
                int r0 = pg[i0], c0 = pg[j0];
                coset_sum[coset_id[g]] += (double)coset_sgn[g] * (E[r0 * 8 + c0] - E[c0 * 8 + r0]);
            }
        }
    } else if (deg == 2) {
        int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3];
        if (sgn_t > 0) {
            for (int g = 0; g < G8; ++g) {
                const uint8_t* pg = perms + (size_t)g * 8;
                int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1];
                double v = E[r0 * 8 + c0] * E[r1 * 8 + c1] + E[c0 * 8 + r0] * E[c1 * 8 + r1];
                coset_sum[coset_id[g]] += (double)coset_sgn[g] * v;
            }
        } else {
            for (int g = 0; g < G8; ++g) {
                const uint8_t* pg = perms + (size_t)g * 8;
                int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1];
                double v = E[r0 * 8 + c0] * E[r1 * 8 + c1] - E[c0 * 8 + r0] * E[c1 * 8 + r1];
                coset_sum[coset_id[g]] += (double)coset_sgn[g] * v;
            }
        }
    } else if (deg == 3) {
        int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3], i2 = ed[4], j2 = ed[5];
        if (sgn_t > 0) {
            for (int g = 0; g < G8; ++g) {
                const uint8_t* pg = perms + (size_t)g * 8;
                int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1], r2 = pg[i2], c2 = pg[j2];
                double v = E[r0 * 8 + c0] * E[r1 * 8 + c1] * E[r2 * 8 + c2]
                         + E[c0 * 8 + r0] * E[c1 * 8 + r1] * E[c2 * 8 + r2];
                coset_sum[coset_id[g]] += (double)coset_sgn[g] * v;
            }
        } else {
            for (int g = 0; g < G8; ++g) {
                const uint8_t* pg = perms + (size_t)g * 8;
                int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1], r2 = pg[i2], c2 = pg[j2];
                double v = E[r0 * 8 + c0] * E[r1 * 8 + c1] * E[r2 * 8 + c2]
                         - E[c0 * 8 + r0] * E[c1 * 8 + r1] * E[c2 * 8 + r2];
                coset_sum[coset_id[g]] += (double)coset_sgn[g] * v;
            }
        }
    } else {
        int i0 = ed[0], j0 = ed[1], i1 = ed[2], j1 = ed[3];
        int i2 = ed[4], j2 = ed[5], i3 = ed[6], j3 = ed[7];
        if (sgn_t > 0) {
            for (int g = 0; g < G8; ++g) {
                const uint8_t* pg = perms + (size_t)g * 8;
                int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1];
                int r2 = pg[i2], c2 = pg[j2], r3 = pg[i3], c3 = pg[j3];
                double v = (E[r0 * 8 + c0] * E[r1 * 8 + c1]) * (E[r2 * 8 + c2] * E[r3 * 8 + c3])
                         + (E[c0 * 8 + r0] * E[c1 * 8 + r1]) * (E[c2 * 8 + r2] * E[c3 * 8 + r3]);
                coset_sum[coset_id[g]] += (double)coset_sgn[g] * v;
            }
        } else {
            for (int g = 0; g < G8; ++g) {
                const uint8_t* pg = perms + (size_t)g * 8;
                int r0 = pg[i0], c0 = pg[j0], r1 = pg[i1], c1 = pg[j1];
                int r2 = pg[i2], c2 = pg[j2], r3 = pg[i3], c3 = pg[j3];
                double v = (E[r0 * 8 + c0] * E[r1 * 8 + c1]) * (E[r2 * 8 + c2] * E[r3 * 8 + c3])
                         - (E[c0 * 8 + r0] * E[c1 * 8 + r1]) * (E[c2 * 8 + r2] * E[c3 * 8 + r3]);
                coset_sum[coset_id[g]] += (double)coset_sgn[g] * v;
            }
        }
    }

    for (int g = 0; g < G8; ++g) {
        M1[g] = (double)coset_sgn[g] * coset_sum[coset_id[g]];
    }

    std::memset(Fp, 0, (size_t)G8 * sizeof(double));
    for (int k = 0; k < n_outer; ++k) {
        const uint16_t* ct = comp_table + (size_t)k * G8;
        if (outer_sgn[k] > 0) {
            for (int g = 0; g < G8; ++g) Fp[g] += M1[ct[g]];
        } else {
            for (int g = 0; g < G8; ++g) Fp[g] -= M1[ct[g]];
        }
    }
}

// Benchmark / Production Degree-8 Orbit Evaluator for n=8.
// mode == 0: ALL degrees (for a < 1325: evaluates all polys and full Gram matrix).
// mode == 1: DEG-8 ONLY (for a >= 1325: evaluates ONLY deg-3 and deg-4 polys,
//            and computes ONLY (3,3) Gram for P1 and (4,4) Gram for P0!).
void eval_block_orbits_n8_deg8_bench(
    int N_pts,
    int mode,
    const double* E_pts,
    const uint8_t* perms,
    const uint16_t* comp_table,
    const int8_t* outer_sgn,
    int n_outer,
    const uint16_t* coset_id,
    const int8_t* coset_sgn,
    int n_cosets,
    int sgn_t,
    int m1, int m2, int m3, int m4,
    const int32_t* poly_edges,   // int32[(m1+m2+m3+m4) * 8], ordered by deg 1, 2, 3, 4
    double* out_gram_sink        // scratch sink so compiler cannot optimize away
) {
    const int n_all = m1 + m2 + m3 + m4;
    const int off3 = m1 + m2;
    const int off4 = m1 + m2 + m3;

    #pragma omp parallel
    {
        std::vector<double> coset_sum(n_cosets);
        std::vector<double> M1(G8);
        std::vector<double> F_buf((size_t)std::max(1, (mode == 0) ? n_all : std::max(m3, m4)) * G8);
        std::vector<double> G_mat((size_t)std::max(1, n_all) * std::max(1, n_all));

        #pragma omp for schedule(dynamic, 2)
        for (int a = 0; a < N_pts; ++a) {
            const double* E = E_pts + (size_t)a * 64;
            double acc = 0.0;
            if (mode == 0) {
                for (int p = 0; p < n_all; ++p) {
                    int deg = (p < m1) ? 1 : ((p < off3) ? 2 : ((p < off4) ? 3 : 4));
                    compute_poly_orbit_n8(E, perms, comp_table, outer_sgn, n_outer,
                                          coset_id, coset_sgn, n_cosets, sgn_t,
                                          deg, poly_edges + (size_t)p * 8,
                                          coset_sum.data(), M1.data(),
                                          F_buf.data() + (size_t)p * G8);
                }
                if (n_all > 0) {
                    fast_syrk_upper(n_all, F_buf.data(), G_mat.data());
                    acc += G_mat[0] * INVG8;
                }
            } else {
                // Deg-3 only (for P1 (3,3) -> deg 8)
                if (m3 > 0) {
                    for (int p = 0; p < m3; ++p) {
                        compute_poly_orbit_n8(E, perms, comp_table, outer_sgn, n_outer,
                                              coset_id, coset_sgn, n_cosets, sgn_t,
                                              3, poly_edges + (size_t)(off3 + p) * 8,
                                              coset_sum.data(), M1.data(),
                                              F_buf.data() + (size_t)p * G8);
                    }
                    fast_syrk_upper(m3, F_buf.data(), G_mat.data());
                    acc += G_mat[0] * INVG8;
                }
                // Deg-4 only (for P0 (4,4) -> deg 8)
                if (m4 > 0) {
                    for (int p = 0; p < m4; ++p) {
                        compute_poly_orbit_n8(E, perms, comp_table, outer_sgn, n_outer,
                                              coset_id, coset_sgn, n_cosets, sgn_t,
                                              4, poly_edges + (size_t)(off4 + p) * 8,
                                              coset_sum.data(), M1.data(),
                                              F_buf.data() + (size_t)p * G8);
                    }
                    fast_syrk_upper(m4, F_buf.data(), G_mat.data());
                    acc += G_mat[0] * INVG8;
                }
            }
            out_gram_sink[a] += acc;
        }
    }
}

} // extern "C"
