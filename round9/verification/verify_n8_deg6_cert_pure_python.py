#!/usr/bin/env python3
"""Verify the Round 9 and Round 10 order-eight degree-six SOS certificates.

Reconstruct the invariant dimensions, rational positive-definite Gram blocks,
and exact integer orbit and permanent evaluations. Floating QR and inversion
propose the interpolation system and an inverse; the residual proof uses only
integer and rational arithmetic. No C++ compiler is required.
"""

import argparse
import gzip
import json
import math
import os
import time
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import numpy as np
from scipy.linalg import qr as scipy_qr
from scipy.sparse import coo_matrix

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CERT = os.path.abspath(os.path.join(BASE_DIR, "..", "data", "n8_deg6_selfcontained_cert_r050.json.gz"))
DEFAULT_REP = os.path.abspath(os.path.join(BASE_DIR, "..", "data", "s8_z2_rep_theory.json"))


def perm_sign(p):
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def verify_molien_dims_n8():
    """Independently compute exact (S_8 x Z_2)-invariant dimensions on T D_8 for deg 1..8."""
    def partitions(n, max_val=None):
        if max_val is None:
            max_val = n
        if n == 0:
            yield ()
            return
        for first in range(min(n, max_val), 0, -1):
            for rest in partitions(n - first, first):
                yield (first,) + rest

    def cyc_size(mu):
        cnt = Counter(mu)
        den = 1
        for k, mult in cnt.items():
            den *= (k ** mult) * math.factorial(mult)
        return math.factorial(sum(mu)) // den

    def cyc_pow(mu, k):
        out = []
        for L in mu:
            g = math.gcd(L, k)
            out.extend([L // g] * g)
        return tuple(sorted(out, reverse=True))

    def tr_T8(mu, t):
        c1 = sum(1 for L in mu if L == 1)
        c2 = sum(1 for L in mu if L == 2)
        tr_off = c1 * (c1 - 1) if t == 1 else 2 * c2
        tr_con = c1 + t * (c1 - 1)
        return tr_off - tr_con

    parts8 = list(partitions(8))
    sizes8 = {mu: cyc_size(mu) for mu in parts8}
    order8 = math.factorial(8)

    dims = []
    for d in range(1, 9):
        total = Fraction(0)
        for mu in parts8:
            for t in (+1, -1):
                sym_tr = Fraction(0)
                for nu in partitions(d):
                    cnt = Counter(nu)
                    z_nu = 1
                    for k, mult in cnt.items():
                        z_nu *= (k ** mult) * math.factorial(mult)
                    prod_v = 1
                    for k in nu:
                        prod_v *= tr_T8(cyc_pow(mu, k), 1 if (t == 1 or k % 2 == 0) else -1)
                    sym_tr += Fraction(prod_v, z_nu)
                total += sizes8[mu] * sym_tr
        total /= (2 * order8)
        assert total.denominator == 1
        dims.append(int(total.numerator))
    assert dims == [0, 2, 4, 19, 60, 301, 1325, 6612], f"Unexpected Molien dims: {dims}"
    return dims


def exact_fraction_ldlt_strict_pd(M_frac):
    n = len(M_frac)
    for i in range(n):
        for j in range(i + 1, n):
            if M_frac[i][j] != M_frac[j][i]:
                return False, float("nan")
    L = [[Fraction(0)] * n for _ in range(n)]
    D = [Fraction(0)] * n
    for j in range(n):
        s = M_frac[j][j]
        for k in range(j):
            s -= L[j][k] * L[j][k] * D[k]
        if s <= 0:
            return False, float(s)
        D[j] = s
        L[j][j] = Fraction(1)
        for i in range(j + 1, n):
            s_ij = M_frac[i][j]
            for k in range(j):
                s_ij -= L[i][k] * L[j][k] * D[k]
            L[i][j] = s_ij / D[j]
    return True, min(float(d) for d in D)


def exact_mod_rank(mat_int, mod=(1 << 61) - 1):
    n = len(mat_int)
    M = [[v % mod for v in row] for row in mat_int]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            return False, col
        M[col], M[piv] = M[piv], M[col]
        inv_p = pow(M[col][col], mod - 2, mod)
        rc = M[col]
        for r in range(col + 1, n):
            if M[r][col] != 0:
                f = (M[r][col] * inv_p) % mod
                rr = M[r]
                for k in range(col, n):
                    rr[k] = (rr[k] - f * rc[k]) % mod
    return True, n


def eval_Q_homog_n8_exact_py(E_int):
    """
    Exact arbitrary-precision Python `int` Gray-code Ryser permanent decomposition
    of per((J_8 - I_8) + t * E) = sum_{k=0}^8 c_k t^k, where Q_k(E) = c_k / 7^(8-k).
    """
    N = 8
    Q = [0] * (N + 1)
    r0 = [0] * N
    r1 = [0] * N
    gray_prev = 0
    for step in range(1, 1 << N):
        gray = step ^ (step >> 1)
        diff = gray ^ gray_prev
        col = (diff & -diff).bit_length() - 1
        if gray & diff:
            for i in range(N):
                if i != col:
                    r0[i] += 1
                r1[i] += int(E_int[i][col])
        else:
            for i in range(N):
                if i != col:
                    r0[i] -= 1
                r1[i] -= int(E_int[i][col])
        gray_prev = gray
        sgn = -1 if ((N - gray.bit_count()) & 1) else 1
        p = [0] * (N + 1)
        p[0] = sgn
        for i in range(N):
            c0, c1 = r0[i], r1[i]
            for k in range(i, -1, -1):
                p[k + 1] += p[k] * c1
                p[k] *= c0
        for k in range(N + 1):
            Q[k] += p[k]
    return Q[2:9]


def random_TD8_int_matrix(rng):
    E = np.zeros((8, 8), dtype=np.int64)
    for _ in range(5):
        if rng.integers(0, 2) == 0:
            v = rng.choice(8, size=3, replace=False)
            s = int(rng.choice([-1, 1]))
            E[v[0], v[1]] += s
            E[v[1], v[2]] += s
            E[v[2], v[0]] += s
            E[v[0], v[2]] -= s
            E[v[2], v[1]] -= s
            E[v[1], v[0]] -= s
        else:
            v = rng.choice(8, size=4, replace=False)
            s = int(rng.choice([-1, 1]))
            E[v[0], v[2]] += s
            E[v[0], v[3]] -= s
            E[v[1], v[2]] -= s
            E[v[1], v[3]] += s
    if np.all(E == 0) or np.max(np.abs(E)) > 3:
        return random_TD8_int_matrix(rng)
    assert np.all(np.diag(E) == 0)
    assert np.all(E.sum(axis=1) == 0) and np.all(E.sum(axis=0) == 0)
    return E


def main():
    parser = argparse.ArgumentParser(description="Zero-C++ pure-Python verifier for n=8 deg-6 self-contained SOS cert.")
    parser.add_argument("--cert", default=DEFAULT_CERT, help="Path to n8_deg6_selfcontained_cert_r050.json.gz")
    parser.add_argument("--rep", default=DEFAULT_REP, help="Path to s8_z2_rep_theory.json")
    parser.add_argument("--seed", type=int, default=2026112709, help="Independent RNG seed for test points")
    args = parser.parse_args()

    t0 = time.time()
    print("=" * 88)
    print("  ZERO-C++ PURE-PYTHON VERIFIER: n = 8 DEGREE-6 S_8 x Z_2 SELF-CONTAINED CERT")
    print("=" * 88, flush=True)

    # 1. Molien-Weyl exact dimensions & CLL tail check
    dims = verify_molien_dims_n8()
    with open(args.rep, "r", encoding="utf-8") as f:
        rep = json.load(f)
    assert rep["inv_dims_1_to_8"] == dims
    print(f"[CHECK 1 PASS] Molien-Weyl S_8 x Z_2 dims 1..8 = {dims} [{time.time()-t0:.2f}s]", flush=True)

    with gzip.open(args.cert, "rt", encoding="utf-8") as f:
        cert = json.load(f)

    r0_Q = Fraction(*cert["r0"])
    mu78_Q = Fraction(*cert["mu78"])
    eps_Q = Fraction(*cert["eps"])
    D = int(cert["denom_str"])
    assert cert["n"] == 8 and cert["degree"] == 6
    assert r0_Q > 0 and eps_Q > 0 and D > 0

    # R10-4: C7 < (8!/8^8)(8/7)^4 sqrt(8) rounded upward to 29/2500.
    C8_Q = Fraction(math.factorial(8), 8**8)
    C7_upper = Fraction(29, 2500)
    assert C8_Q == Fraction(315, 131072)
    assert 8 * (C8_Q * Fraction(8, 7)**4)**2 < C7_upper**2
    tail_upper = min(C7_upper + r0_Q * C8_Q, C7_upper * (1 + r0_Q**2 / 32))
    assert mu78_Q >= tail_upper
    print(f"[CHECK 2 PASS] Exact tail check at R={r0_Q}: tail coefficient <= {mu78_Q}", flush=True)

    # 2. Pure-Fraction LDL^T strict positive definiteness on ALL 52 rational Gram blocks
    t_ldlt = time.time()
    all_dims = cert["all_dims"]
    gram_nums = cert["gram_numerators_str"]
    irrep_blocks = cert["irrep_blocks"]
    assert len(irrep_blocks) == 36
    assert len(all_dims) == 52 and len(gram_nums) == 52
    assert sum(all_dims) == 328

    p0_mats_int = []
    p1_mats_int = []
    min_pivot_all = float("inf")
    for blk_i, (d, M_str) in enumerate(zip(all_dims, gram_nums)):
        assert len(M_str) == d and all(len(row) == d for row in M_str)
        M_int = [[int(v) for v in row] for row in M_str]
        M_frac = [[Fraction(M_int[i][j], D) for j in range(d)] for i in range(d)]
        is_pd, min_piv = exact_fraction_ldlt_strict_pd(M_frac)
        assert is_pd, f"Block {blk_i} (dim={d}) FAILED pure-Fraction LDL^T! min_piv={min_piv}"
        min_pivot_all = min(min_pivot_all, min_piv)
        if blk_i < 36:
            p0_mats_int.append(M_int)
        else:
            p1_mats_int.append(M_int)
    print(
        f"[CHECK 3 PASS] Pure-Fraction LDL^T: ALL 52 blocks (328 pivots) STRICTLY PD! "
        f"min_piv={min_pivot_all:+.4e} [{time.time()-t_ldlt:.2f}s]",
        flush=True,
    )

    # 3. Structural check of all 36 irrep blocks + Young symmetrizer L1 norms
    N, G = 8, 40320
    perms8 = np.array(list(permutations(range(N))), dtype=np.int32)
    pow8 = np.array([8**7, 8**6, 8**5, 8**4, 8**3, 8**2, 8, 1], dtype=np.int32)
    code_to_idx = np.full(8**8, -1, dtype=np.int32)
    code_to_idx[perms8 @ pow8] = np.arange(G, dtype=np.int32)
    perm_to_idx = {tuple(p): i for i, p in enumerate(perms8)}

    lams = sorted(set(tuple(b["lambda"]) for b in irrep_blocks))
    ys_map = {}
    K_map = {}
    g_range = np.arange(G, dtype=np.int32)
    for lam in lams:
        rows_T = []
        cur = 0
        for rlen in lam:
            rows_T.append(list(range(cur, cur + rlen)))
            cur += rlen
        cols_T = [[rows_T[r][c] for r in range(len(lam)) if c < lam[r]] for c in range(lam[0])]
        R_perms = []
        for tup in product(*[list(permutations(r)) for r in rows_T]):
            p = list(range(N))
            for orig, pr in zip(rows_T, tup):
                for o, v in zip(orig, pr):
                    p[o] = v
            R_perms.append((perm_to_idx[tuple(p)], 1))
        C_perms = []
        for tup in product(*[list(permutations(c)) for c in cols_T]):
            p = list(range(N))
            sgn = 1
            for orig, pc in zip(cols_T, tup):
                sgn *= perm_sign(pc)
                for o, v in zip(orig, pc):
                    p[o] = v
            C_perms.append((perm_to_idx[tuple(p)], sgn))

        coeffs = {}
        for p_idx, _ in R_perms:
            pp = perms8[p_idx]
            for q_idx, sgn in C_perms:
                qq = perms8[q_idx]
                comp = int(code_to_idx[qq[pp] @ pow8])
                coeffs[comp] = coeffs.get(comp, 0) + sgn
        ys_l1 = sum(abs(c) for c in coeffs.values())

        inner, outer = (R_perms, C_perms) if len(C_perms) <= len(R_perms) else (C_perms, R_perms)
        coset_id = np.full(G, -1, dtype=np.int32)
        coset_sgn = np.zeros(G, dtype=np.int8)
        inner_perms = perms8[np.array([idx for idx, _ in inner], dtype=np.int32)]
        inner_sgn = np.array([s for _, s in inner], dtype=np.int8)
        cid = 0
        for rep_g in range(G):
            if coset_id[rep_g] != -1:
                continue
            g_idxs = code_to_idx[perms8[rep_g][inner_perms] @ pow8]
            coset_id[g_idxs] = cid
            coset_sgn[g_idxs] = inner_sgn
            cid += 1

        order = np.argsort(coset_id, kind="stable")
        inner_sz = G // cid
        assert inner_sz * cid == G
        perms_ord = perms8[order]
        coset_sgn_ord = coset_sgn[order].astype(np.int64)

        rows_sp, cols_sp, data_sp = [], [], []
        for h_idx, osgn in outer:
            comp = code_to_idx[perms8[:, perms8[h_idx]] @ pow8]
            rows_sp.append(g_range)
            cols_sp.append(coset_id[comp])
            data_sp.append((osgn * coset_sgn[comp]).astype(np.int64))
        M_sp = coo_matrix(
            (np.concatenate(data_sp), (np.concatenate(rows_sp), np.concatenate(cols_sp))),
            shape=(G, cid),
            dtype=np.int64,
        ).tocsr()
        K_lam = (M_sp.T @ M_sp).toarray()
        ys_map[lam] = (perms_ord, coset_sgn_ord, cid, inner_sz, ys_l1, coeffs)
        K_map[lam] = K_lam

    for blk in irrep_blocks:
        lam = tuple(blk["lambda"])
        assert blk["ys_l1"] == ys_map[lam][4], f"ys_l1 mismatch on {lam}"
        assert blk["sgn_t"] in (-1, 1)
        assert blk["n_p1"] == blk["m1"] + blk["m2"]
        d = len(blk["edges"])
        assert len(blk["degs"]) == d
        assert 0 <= blk["n_p1"] <= d
        assert all(dg <= 2 for dg in blk["degs"][:blk["n_p1"]])
        for dg, ed in zip(blk["degs"], blk["edges"]):
            assert dg in (1, 2, 3) and len(ed) == dg
            for u, v in ed:
                assert 0 <= u < 8 and 0 <= v < 8 and u != v

    # Self-test K_lam operator vs direct S_8 Young symmetrizer convolution on a test block
    test_E = np.zeros((8, 8), dtype=np.int64)
    test_E[0, 1] = test_E[1, 2] = test_E[2, 0] = 1
    test_E[0, 2] = test_E[2, 1] = test_E[1, 0] = -1
    for test_blk in [irrep_blocks[0], irrep_blocks[8]]:
        lam = tuple(test_blk["lambda"])
        perms_ord, coset_sgn_ord, cid, inner_sz, _, coeffs = ys_map[lam]
        K_lam = K_map[lam]
        d_test = len(test_blk["edges"])
        ca_t = np.zeros((d_test, cid), dtype=np.int64)
        for i, ed in enumerate(test_blk["edges"]):
            v1 = np.ones(G, dtype=np.int64)
            v2 = np.ones(G, dtype=np.int64)
            for u, v in ed:
                v1 *= test_E[perms_ord[:, u], perms_ord[:, v]]
                v2 *= test_E[perms_ord[:, v], perms_ord[:, u]]
            val = (v1 + test_blk["sgn_t"] * v2) * coset_sgn_ord
            ca_t[i] = val.reshape(cid, inner_sz).sum(axis=1)
        Kca_t = ca_t @ K_lam
        # Direct S_8 convolution on i=j=0
        ed0 = test_blk["edges"][0]
        v1_raw = np.ones(G, dtype=np.int64)
        v2_raw = np.ones(G, dtype=np.int64)
        for u, v in ed0:
            v1_raw *= test_E[perms8[:, u], perms8[:, v]]
            v2_raw *= test_E[perms8[:, v], perms8[:, u]]
        base_v = v1_raw + test_blk["sgn_t"] * v2_raw
        F0_dir = np.zeros(G, dtype=np.int64)
        for h_idx, c_h in coeffs.items():
            comp = code_to_idx[perms8[h_idx][perms8] @ pow8]
            F0_dir += c_h * base_v[comp]
        direct_val = sum(int(x) * int(x) for x in F0_dir.tolist())
        k_val = sum(int(a) * int(b) for a, b in zip(ca_t[0].tolist(), Kca_t[0].tolist()))
        assert direct_val == k_val, f"K_lam self-test mismatch: {direct_val} vs {k_val}"
    print(f"[CHECK 4 PASS] Block metadata, Young symmetrizers & K_lam self-test verified [{time.time()-t0:.2f}s]", flush=True)

    # 4. Generate N_PTS = 320 independent integer points in T D_8(Z) and evaluate exact orbits & Q_2..Q_6
    N_PTS = 320
    rng = np.random.default_rng(args.seed)
    E_pts_int = np.array([random_TD8_int_matrix(rng) for _ in range(N_PTS)], dtype=np.int64)
    norm2_int = [int(np.sum(E_pts_int[a] * E_pts_int[a])) for a in range(N_PTS)]
    assert all(int(np.max(np.abs(E_pts_int[a]))) <= 3 for a in range(N_PTS))

    Q_scaled_int = [eval_Q_homog_n8_exact_py(E_pts_int[a].tolist()) for a in range(N_PTS)]

    SHIFT = 24
    MASK24 = (1 << SHIFT) - 1
    p0_int_cols = [[] for _ in range(N_PTS)]
    p0_col_degs = []
    p0_col_scales = []
    p0_col_M_bounds = []
    p0_y_num = []
    p1_int_cols = [[] for _ in range(N_PTS)]
    p1_col_degs = []
    p1_col_scales = []
    p1_y_num = []

    p1_idx = 0
    t_orb = time.time()
    for blk_i, blk in enumerate(irrep_blocks):
        lam = tuple(blk["lambda"])
        perms_ord, coset_sgn_ord, cid, inner_sz, _, _ = ys_map[lam]
        K_lam = K_map[lam]
        d = len(blk["edges"])
        ca = np.zeros((N_PTS, d, cid), dtype=np.int64)
        sgn_t = blk["sgn_t"]
        for i, ed in enumerate(blk["edges"]):
            v1 = np.ones((N_PTS, G), dtype=np.int64)
            v2 = np.ones((N_PTS, G), dtype=np.int64)
            for u, v in ed:
                v1 *= E_pts_int[:, perms_ord[:, u], perms_ord[:, v]]
                v2 *= E_pts_int[:, perms_ord[:, v], perms_ord[:, u]]
            val = (v1 + sgn_t * v2) * coset_sgn_ord[None, :]
            ca[:, i, :] = val.reshape(N_PTS, cid, inner_sz).sum(axis=2)

        max_ca = int(np.max(np.abs(ca)))
        assert max_ca < (1 << 23), "ca limb bound exceeded"
        max_K_l1 = int(np.abs(K_lam).sum(axis=1).max())
        assert max_ca * max_K_l1 < (1 << 63), "Kca pre-product bound exceeded"
        Kca = ca @ K_lam
        assert int(np.max(np.abs(Kca))) < (1 << 54), "Kca limb bound exceeded"

        ca_lo = ca & MASK24
        ca_hi = ca >> SHIFT
        k0 = Kca & MASK24
        k1 = (Kca >> SHIFT) & MASK24
        k2 = Kca >> (2 * SHIFT)

        # Bound both dot products and the possible addition of two dot products.
        assert 2 * cid * MASK24**2 < (1 << 63)
        s0 = np.einsum("bic,bjc->bij", ca_lo, k0)
        s1 = np.einsum("bic,bjc->bij", ca_lo, k1) + np.einsum("bic,bjc->bij", ca_hi, k0)
        s2 = np.einsum("bic,bjc->bij", ca_lo, k2) + np.einsum("bic,bjc->bij", ca_hi, k1)
        s3 = np.einsum("bic,bjc->bij", ca_hi, k2)

        denom_int = G * (blk["ys_l1"] ** 2)
        M0 = p0_mats_int[blk_i]
        n_p1 = blk["n_p1"]
        M1 = p1_mats_int[p1_idx] if n_p1 > 0 else None
        if n_p1 > 0:
            assert len(M1) == n_p1
            p1_idx += 1

        for i in range(d):
            for j in range(i, d):
                mult = 1 if i == j else 2
                s0_ij = s0[:, i, j].tolist()
                s1_ij = s1[:, i, j].tolist()
                s2_ij = s2[:, i, j].tolist()
                s3_ij = s3[:, i, j].tolist()
                col_vals = [
                    mult * (int(a0) + (int(a1) << SHIFT) + (int(a2) << (2 * SHIFT)) + (int(a3) << (3 * SHIFT)))
                    for a0, a1, a2, a3 in zip(s0_ij, s1_ij, s2_ij, s3_ij)
                ]
                for a in range(N_PTS):
                    p0_int_cols[a].append(col_vals[a])
                p0_col_degs.append(blk["degs"][i] + blk["degs"][j])
                p0_col_scales.append(denom_int)
                p0_col_M_bounds.append(4 if i == j else 8)
                p0_y_num.append(M0[i][j])
                if i < n_p1 and j < n_p1:
                    for a in range(N_PTS):
                        p1_int_cols[a].append(col_vals[a])
                    p1_col_degs.append(blk["degs"][i] + blk["degs"][j])
                    p1_col_scales.append(denom_int)
                    p1_y_num.append(M1[i][j])

    print(
        f"[CHECK 5 PASS] Exact integer orbits (320 pts x 36 blocks) & Ryser Q_2..Q_6 evaluated in {time.time()-t_orb:.2f}s",
        flush=True,
    )

    # 5. Unisolvent rank and exact global residual. The floating inverse only
    # proposes a rational matrix. Check its error against the raw integer
    # evaluation matrix, so neither QR nor inversion needs error guarantees.
    deg_dims = dict(zip(range(2, 7), dims[1:6], strict=True))

    def evaluation_residual(degree, row):
        norm2 = norm2_int[row]
        value = Fraction(Q_scaled_int[row][degree - 2], 7 ** (8 - degree))
        if degree == 2:
            value -= eps_Q * norm2
        elif degree == 6:
            value -= mu78_Q * r0_Q * norm2**3

        for col, dg in enumerate(p0_col_degs):
            if dg == degree:
                value -= Fraction(p0_int_cols[row][col] * p0_y_num[col], D * p0_col_scales[col])
        for col, dg in enumerate(p1_col_degs):
            term = Fraction(p1_int_cols[row][col] * p1_y_num[col], D * p1_col_scales[col])
            if dg == degree:
                value -= r0_Q**2 * term
            if dg == degree - 2:
                value += norm2 * term
        return value

    residual_bound = Fraction(0)
    for degree, dim in deg_dims.items():
        candidates = [c for c, dg in enumerate(p0_col_degs) if dg == degree]
        row_scales = [math.sqrt(norm2_int[a])**degree for a in range(301)]
        full_evals = np.array([
            [p0_int_cols[a][c] / (p0_col_scales[c] * row_scales[a]) for c in candidates]
            for a in range(301)
        ])
        _, _, col_pivots = scipy_qr(full_evals, pivoting=True, mode="economic")
        pivots = col_pivots[:dim]
        b_cols = [candidates[i] for i in pivots]
        select_cols = full_evals[:, pivots]
        _, _, row_pivots = scipy_qr(select_cols.T, pivoting=True, mode="economic")
        rows = row_pivots[:dim]
        raw = [[p0_int_cols[a][c] for c in b_cols] for a in rows]
        full_rank, rank = exact_mod_rank(raw)
        assert full_rank and rank == dim, f"degree {degree}: integer evaluations are singular"

        proposed = np.linalg.inv(select_cols[rows])
        inverse_denom = 10**40
        inverse_nums = [
            [round(Fraction(float(proposed[j, i])) * inverse_denom
                   / (p0_col_scales[c] * Fraction(row_scales[a])))
             for i, a in enumerate(rows)]
            for j, c in enumerate(b_cols)
        ]
        raw_cols = list(zip(*raw, strict=True))
        delta_num = max(
            sum(abs((inverse_denom if i == j else 0)
                    - sum(a * b for a, b in zip(w, col, strict=True)))
                for j, col in enumerate(raw_cols))
            for i, w in enumerate(inverse_nums)
        )
        assert delta_num < inverse_denom

        values = [evaluation_residual(degree, a) for a in rows]
        rhs_denom = math.lcm(*(v.denominator for v in values))
        rhs_nums = [v.numerator * (rhs_denom // v.denominator) for v in values]
        inverse_rhs = [sum(a * b for a, b in zip(w, rhs_nums, strict=True)) for w in inverse_nums]
        max_inverse_rhs = max(map(abs, inverse_rhs))
        correction = Fraction(delta_num * max_inverse_rhs, inverse_denom - delta_num)
        degree_bound = sum(
            (abs(value) + correction) * p0_col_scales[c] * p0_col_M_bounds[c]
            for c, value in zip(b_cols, inverse_rhs, strict=True)
        ) / (inverse_denom * rhs_denom)
        ball_bound = degree_bound * r0_Q**(degree - 2)
        residual_bound += ball_bound
        print(f"  [PASS] deg={degree}: rank={rank}, inverse error="
              f"{float(Fraction(delta_num, inverse_denom)):.3e}, ball bound={float(ball_bound):.3e}",
              flush=True)

    assert residual_bound < eps_Q
    print(f"GLOBAL EXACT RESIDUAL BOUND: {float(residual_bound):.4e} < eps={float(eps_Q):.4e}")
    print(f"CERTIFIED MARGIN on 0 < ||E||_F <= {r0_Q}: "
          f">= {float(eps_Q - residual_bound):.12f} * ||E||_F^2 > 0")
    print(f"ALL CHECKS PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
