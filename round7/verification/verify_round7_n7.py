#!/usr/bin/env python3
"""
verify_round7_n7.py
REPAIRED, INDEPENDENT, ZERO-FLOAT-TRUST VERIFIER for Minc's Conjecture 44 (n = 7), Round 7.

Fixes ALL Round 6 numerical/interval/documentation gaps:
  1. Verifies exact git blob SHA-1 of the untouched Round 6 certificate
     (`c9c2ed606672232ba260654b70d3815202ca9dff`).
  2. Part 1 (Outer Confinement): Exhaustive KKT/LICQ/boundary audit + all-branch check
     (k in {0,1,2,3,4}, p in {5,4,3,2,1}) proving ONLY k=2, p=3 is feasible (fixing Round 6's
     documentation typo p=5), and pure Python Fraction log bounds proving
     ||A - U_7||_F^2 < 3851631/5000000 = 0.7703262 < 484/625 = 0.7744 (overlap +0.0040738).
  3. Part 2A (Strict Positive Definiteness): 100% pure Python arbitrary-precision `int`
     Congruent Gershgorin proof on all 56 exact integer Gram blocks (1,256 pivots).
  4. Part 2B (Exact Orbits + Strict Sign-Magnitude Interval Enclosure + Directed-Rounding
     Krawczyk-Rump + 100% Exact Fraction Final Residual Bound):
     - Fresh independent seed (20260707, distinct from cert seed 20261126 and R6 seed 999000777).
     - Uses `libexact_orbit_n7_int128_v2.so` (UB-free i128, exact sign-magnitude `i128_buf_to_strict_interval`
       with hardware FE_DOWNWARD/FE_UPWARD, audited `rigorous_krawczyk_rho`).
     - Mandatory live-data exact Fraction interval verification on ALL entries of d=2..6 plus
       50,000 random entries of d=7 and 50,000 random entries of d=8.
     - 100% exact Python `Fraction` final residual bound (ZERO ad-hoc (1+1e-12) multipliers!).

Usage:
  python3 verify_round7_n7.py <path_to_cert.json.gz> <path_to_libexact_orbit_n7_int128_v2.so>
"""
import ctypes
import gzip
import hashlib
import json
import math
import os
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import numpy as np
from scipy.linalg import qr as scipy_qr
from sympy import Matrix

EXPECTED_CERT_GIT_BLOB_SHA = "c9c2ed606672232ba260654b70d3815202ca9dff"
MASK64 = (1 << 64) - 1


def pyint_to_i128_pair(v: int):
    assert -(1 << 127) <= v < (1 << 127), f"Out of i128 range: {v}"
    u = v & ((1 << 128) - 1)
    lo = u & MASK64
    hi_u = (u >> 64) & MASK64
    hi = hi_u - (1 << 64) if hi_u >= (1 << 63) else hi_u
    return lo, hi


def i128_pair_to_pyint(lo: int, hi: int) -> int:
    return (int(hi) << 64) | int(lo)


def git_blob_sha1(path: str) -> str:
    with open(path, "rb") as f:
        data = f.read()
    header = f"blob {len(data)}\0".encode("ascii")
    return hashlib.sha1(header + data).hexdigest()


# ============================================================================
# PART 1: 100% PURE PYTHON FRACTION OUTER CONFINEMENT + ALL-BRANCH AUDIT
# ============================================================================
def log1m_upper_frac(t: Fraction, order: int = 35) -> Fraction:
    """Exact rational UPPER bound on ln(1 - t) = -sum_{k>=1} t^k / k for 0 <= t < 1."""
    assert Fraction(0) <= t < Fraction(1)
    if t == 0:
        return Fraction(0)
    s = Fraction(0)
    pk = t
    for k in range(1, order + 1):
        s -= pk / k
        pk *= t
    return s


def log1m_lower_frac(t: Fraction, order: int = 35) -> Fraction:
    """Exact rational LOWER bound on ln(1 - t) for 0 <= t < 1."""
    assert Fraction(0) <= t < Fraction(1)
    if t == 0:
        return Fraction(0)
    s = Fraction(0)
    pk = t
    for k in range(1, order + 1):
        s -= pk / k
        pk *= t
    rem = pk / ((order + 1) * (1 - t))
    return s - rem


def g_lower_frac(t: Fraction, order: int = 45) -> Fraction:
    """Exact rational LOWER bound on g(t) = (1 - t) ln(1 - t) for 0 <= t <= 1."""
    if t == 0 or t == 1:
        return Fraction(0)
    return (1 - t) * log1m_lower_frac(t, order)


def verify_part1_outer_bound():
    """
    Exhaustively verifies Lemma R6-1 and Theorem R6-1 in pure Python Fraction arithmetic:
      - Checks LICQ and degenerate/boundary cases (a = 0, a = b, x_r = 1).
      - Evaluates ALL branches k in {0,1,2,3,4} (p = 5,4,3,2,1), printing exact disc = p(p+1)c - p.
      - Confirms ONLY k = 2, p = 3 satisfies 0 <= a <= b.
      - Proves ||A - U_7||_F^2 < 3851631/5000000 = 0.7703262 < 484/625 = 0.7744 (overlap +0.0040738).
    """
    t0 = time.time()
    m = 6
    # Gurvits (2008): per(A) >= (6!/6^6) * exp(F(x)) = (5/324) * exp(F(x))
    # per(U_7) = 1854 / 6^7 = 103 / 15552
    # Ratio = (103/15552) / (5/324) = 103/240 = 1 - 137/240
    vdw6 = Fraction(math.factorial(6), 6 ** 6)
    per_u7 = Fraction(1854, 6 ** 7)
    ratio = per_u7 / vdw6
    assert vdw6 == Fraction(5, 324) and per_u7 == Fraction(103, 15552) and ratio == Fraction(103, 240)
    assert Fraction(5, 6)**5 < ratio
    rhs_upper = log1m_upper_frac(1 - ratio, order=50)
    entry_bound = Fraction(453047, 10**6)
    assert (g_lower_frac(entry_bound, 45)
            + 5 * g_lower_frac((1 - entry_bound) / 5, 45)) > rhs_upper

    v0 = Fraction(550233, 5000000)
    c = Fraction(1, m) + v0
    assert c == Fraction(4150699, 15000000)
    assert Fraction(1, m) < c < Fraction(1)

    print("[PART 1 AUDIT] Lemma R6-1 & Theorem R6-1 on Delta_5 (m=6):", flush=True)
    print(f"  v0 = {v0} = {float(v0):.7f}, c = 1/6 + v0 = {c} = {float(c):.10f}, 1/c = {float(1/c):.6f}", flush=True)

    # KKT Constraint Qualification (LICQ) & Boundary / Degenerate Check:
    # 1. x_r = 1 is impossible since c < 1 (x_r = 1 => sum x_s^2 = 1 != c), so all x_r in [0, 1).
    # 2. Active constraint gradients {1, 2x, e_r (r in Z)} are linearly dependent iff all positive
    #    coordinates of x are equal: x = (0^k, b^{m-k}) with b = 1/(m-k), which requires c = 1/(m-k).
    #    Check explicitly that c != 1/q for all q in {1..m}:
    for q in range(1, m + 1):
        assert c != Fraction(1, q), f"Degenerate uniform-support point feasible for q={q}"
    print("  [LICQ & DEGENERATE CHECK] c < 1 (no x_r=1) and c != 1/q for all q in {1..6}:", flush=True)
    print("    -> Boundary/degenerate cases (a=0 or a=b) are strictly infeasible on sum(x_r^2)=c;", flush=True)
    print("    -> Every feasible point has >= 2 distinct positive coordinates, so LICQ holds everywhere!", flush=True)

    feasible_branches = []
    for k in range(0, m - 1):
        p = m - k - 1
        disc = p * (p + 1) * c - p
        if disc < 0:
            status = "INFEASIBLE (disc < 0: no real root)"
        elif disc > 1:
            status = "INFEASIBLE (disc > 1: a = 1 - p*b < 0)"
        else:
            status = "FEASIBLE (0 <= disc <= 1: 0 <= a <= b)"
            feasible_branches.append((k, p, disc))
        print(f"  branch k={k}, p={p}: disc = {disc} = {float(disc):+.10f}  --> {status}", flush=True)

    assert len(feasible_branches) == 1 and feasible_branches[0][0] == 2 and feasible_branches[0][1] == 3, (
        f"Expected unique feasible branch (k=2, p=3), got {feasible_branches}"
    )

    k, p, disc = feasible_branches[0]
    scale = 10**12
    lower = math.isqrt(disc.numerator * scale**2 // disc.denominator)
    s_lo, s_hi = Fraction(lower, scale), Fraction(lower + 1, scale)
    assert s_lo * s_lo <= disc <= s_hi * s_hi
    b_lo = (p + s_lo) / (p * (p + 1))
    b_hi = (p + s_hi) / (p * (p + 1))
    a_lo = 1 - p * b_hi
    a_hi = 1 - p * b_lo
    assert Fraction(0) < a_lo <= a_hi < b_lo <= b_hi < Fraction(1)

    def g_min_on_interval(t_lo, t_hi):
        gp_lo_lo = -log1m_upper_frac(t_lo, 40) - 1
        gp_hi_hi = -log1m_lower_frac(t_hi, 40) - 1
        if gp_hi_hi <= 0:
            return g_lower_frac(t_hi, 45)
        elif gp_lo_lo >= 0:
            return g_lower_frac(t_lo, 45)
        else:
            return g_lower_frac(t_lo, 45) + gp_lo_lo * (t_hi - t_lo)

    F_lb = g_min_on_interval(a_lo, a_hi) + p * g_min_on_interval(b_lo, b_hi)
    assert F_lb > rhs_upper, f"Branch k={k}, p={p} failed: F_lb={float(F_lb)} <= rhs={float(rhs_upper)}"

    s2_bound = 7 * v0
    r0_sq = Fraction(22, 25) ** 2
    overlap = r0_sq - s2_bound
    assert s2_bound == Fraction(3851631, 5000000)
    assert r0_sq == Fraction(484, 625)
    assert overlap == Fraction(20369, 5000000)
    print(f"  [UNIQUE BRANCH k=2, p=3] a in [{float(a_lo):.12f}, {float(a_hi):.12f}], "
          f"b in [{float(b_lo):.12f}, {float(b_hi):.12f}]", flush=True)
    print(f"  [EXACT LOG BOUND] F_lb = {float(F_lb):.12f} > rhs_upper = {float(rhs_upper):.12f} "
          f"(margin = +{float(F_lb - rhs_upper):.3e})", flush=True)
    print(f"[PART 1 PASSED] ||A - U_7||_F^2 < {s2_bound} = {float(s2_bound):.7f} < {r0_sq} = {float(r0_sq):.4f} "
          f"(exact overlap = +{overlap} = +{float(overlap):.7f}) [{time.time()-t0:.2f}s]", flush=True)


# ============================================================================
# PART 2B HELPER: INDEPENDENT MOLIEN-WEYL INVARIANT DIMENSIONS FOR S_7 x Z_2
# ============================================================================
def verify_molien_dims_n7():
    """Independently computes exact (S_7 x Z_2)-invariant dimensions on T_7 for deg 1..8."""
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

    def tr_T7(mu, t):
        c1 = sum(1 for L in mu if L == 1)
        c2 = sum(1 for L in mu if L == 2)
        tr_off = c1 * (c1 - 1) if t == 1 else 2 * c2
        tr_con = c1 + t * (c1 - 1)
        return tr_off - tr_con

    parts7 = list(partitions(7))
    sizes7 = {mu: cyc_size(mu) for mu in parts7}
    order7 = math.factorial(7)

    dims = []
    for d in range(1, 9):
        total = Fraction(0)
        for mu in parts7:
            for t in (+1, -1):
                sym_tr = Fraction(0)
                for nu in partitions(d):
                    cnt = Counter(nu)
                    z_nu = 1
                    for k, mult in cnt.items():
                        z_nu *= (k ** mult) * math.factorial(mult)
                    prod_v = 1
                    for k in nu:
                        mu_k = cyc_pow(mu, k)
                        t_k = 1 if (t == 1 or k % 2 == 0) else -1
                        prod_v *= tr_T7(mu_k, t_k)
                    sym_tr += Fraction(prod_v, z_nu)
                total += sizes7[mu] * sym_tr
        total /= (2 * order7)
        assert total.denominator == 1
        dims.append(int(total.numerator))
    assert dims == [0, 2, 4, 18, 54, 241, 897, 3683], f"Unexpected Molien dims: {dims}"
    return dims


def verify_certificate_structure(cert, basis_blocks, all_dims, offsets, numerators):
    assert cert["n_p0_blocks"] == len(basis_blocks) == 29
    p0_dims, p1_dims = [], []
    for block in basis_blocks:
        degrees, edges = block["degs"], block["edges"]
        n_p1 = block["n_p1"]
        assert type(block["sgn_t"]) is int and block["sgn_t"] in (-1, 1)
        assert degrees and len(edges) == len(degrees)
        assert type(n_p1) is int and 0 <= n_p1 <= len(degrees)
        partition = block["lam"]
        assert partition and all(type(x) is int and x > 0 for x in partition)
        assert sum(partition) == 7 and partition == sorted(partition, reverse=True)
        p0_dims.append(len(degrees))
        if n_p1:
            p1_dims.append(n_p1)
        for i, (degree, edge_list) in enumerate(zip(degrees, edges, strict=True)):
            assert type(degree) is int and 1 <= degree <= (3 if i < n_p1 else 4)
            assert len(edge_list) == 2 * degree
            for u, v in zip(edge_list[::2], edge_list[1::2], strict=True):
                assert type(u) is int and type(v) is int and 0 <= u < 7 and 0 <= v < 7 and u != v

    assert cert["n_p1_blocks"] == len(p1_dims) == 27
    assert all_dims == p0_dims + p1_dims and cert["total_pivots"] == sum(all_dims) == 1256
    assert len(offsets) == len(all_dims) + 1 and offsets[0] == 0 and offsets[-1] == len(numerators)
    for dim, lo, hi in zip(all_dims, offsets[:-1], offsets[1:], strict=True):
        assert hi - lo == dim * (dim + 1) // 2


def verify_bareiss_pd(matrix):
    # Bareiss pivots are the leading principal determinants.
    work = [row.copy() for row in matrix]
    previous = 1
    for k in range(len(work)):
        pivot = work[k][k]
        assert pivot > 0, f"Leading principal determinant {k + 1} is nonpositive"
        for i in range(k + 1, len(work)):
            for j in range(i, len(work)):
                value = pivot * work[i][j] - work[i][k] * work[k][j]
                work[i][j], remainder = divmod(value, previous)
                assert remainder == 0
                work[j][i] = work[i][j]
        previous = pivot


def main():
    if len(sys.argv) < 3:
        print("Usage: python3 verify_round7_n7.py <cert.json.gz> <libexact_orbit_n7_int128_v2.so>")
        sys.exit(1)
    cert_path = sys.argv[1]
    lib_path = sys.argv[2]
    t_all = time.time()

    print("==========================================================================")
    print("  ROUND 7 STRICT INDEPENDENT VERIFICATION: MINC CONJECTURE 44 (n = 7)")
    print("==========================================================================", flush=True)

    # 0. Verify untouched Round 6 certificate git blob SHA
    blob_sha = git_blob_sha1(cert_path)
    assert blob_sha == EXPECTED_CERT_GIT_BLOB_SHA, (
        f"Certificate git blob SHA mismatch: got {blob_sha}, expected {EXPECTED_CERT_GIT_BLOB_SHA}"
    )
    print(f"[CERT SHA VERIFIED] git blob SHA-1 == {blob_sha} (EXACT MATCH)", flush=True)

    # 1. Part 1: Exact Fraction Outer Bound + All-Branch & LICQ Audit
    verify_part1_outer_bound()

    # 2. Load Certificate
    with gzip.open(cert_path, "rt", encoding="utf-8") as f:
        cert = json.load(f)
    R0_FRAC = Fraction(cert["r0_num"], cert["r0_den"])
    R0_SQ_FRAC = R0_FRAC * R0_FRAC
    EPS_FRAC = Fraction(cert["eps_num"], cert["eps_den"])
    D_BITS = int(cert["denom_bits"])
    D_INT = 1 << D_BITS
    SCALE_BITS = int(cert["pt_scale_bits"])
    SCALE_PT = 1 << SCALE_BITS
    basis_blocks = cert["basis_blocks"]
    all_dims = cert["all_dims"]
    blk_offsets = cert["blk_offsets"]
    x_int = [int(h, 16) for h in cert["x_int_hex"]]
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled.")
    assert R0_FRAC == Fraction(22, 25) and EPS_FRAC == Fraction(1, 10000)
    assert D_BITS == 90 and 0 < SCALE_BITS < 63
    verify_certificate_structure(cert, basis_blocks, all_dims, blk_offsets, x_int)
    print(f"[CERT LOADED] {os.path.basename(cert_path)} ({os.path.getsize(cert_path)/1024:.1f} KB): "
          f"{len(all_dims)} blocks, {sum(all_dims)} pivots, {len(x_int)} exact int vars (D=2^{D_BITS})", flush=True)

    # 3. Part 2A: 100% Pure Python `int` Congruent Gershgorin Proof of Strict PD
    t_c1 = time.time()
    S_W = 1 << 30
    min_margin = float("inf")
    for b, d in enumerate(all_dims):
        s0, s1 = blk_offsets[b], blk_offsets[b + 1]
        vec = x_int[s0:s1]
        iu, ju = np.triu_indices(d)
        M_int = [[0] * d for _ in range(d)]
        for k, v in enumerate(vec):
            i, j = int(iu[k]), int(ju[k])
            M_int[i][j] = v
            M_int[j][i] = v
        verify_bareiss_pd(M_int)
        M_flt = np.array([[float(M_int[i][j]) / float(D_INT) for j in range(d)] for i in range(d)], dtype=np.float64)
        L = np.linalg.cholesky(M_flt)
        W_flt = np.linalg.solve(L, np.eye(d))
        W_int = [[int(round(W_flt[i, j] * S_W)) if j <= i else 0 for j in range(d)] for i in range(d)]
        for i in range(d):
            assert W_int[i][i] > 0, f"Block {b}: non-positive diagonal in W_int"
        WM = [[sum(W_int[i][k] * M_int[k][j] for k in range(i + 1)) for j in range(d)] for i in range(d)]
        for i in range(d):
            diag_i = sum(WM[i][k] * W_int[i][k] for k in range(i + 1))
            off_sum = sum(abs(sum(WM[i][k] * W_int[j][k] for k in range(j + 1))) for j in range(d) if j != i)
            assert diag_i > off_sum, f"Block {b} row {i} failed Gershgorin!"
            margin = (diag_i - off_sum) / diag_i
            if margin < min_margin:
                min_margin = margin
    print(f"[PART 2A PASSED] Exact Bareiss-Sylvester and congruent Gershgorin: ALL {len(all_dims)} blocks "
          f"({sum(all_dims)} pivots) strictly PD! min margin={min_margin:.8f} [{time.time()-t_c1:.2f}s]", flush=True)

    # 4. Part 2B: Independent Molien-Weyl + Fresh Points + Exact Orbits + Strict Intervals + Exact Fraction Bound
    dims = verify_molien_dims_n7()
    n_pts_deg = np.array([0, 0] + dims[1:], dtype=np.int32)
    N_PTS = int(n_pts_deg[8])  # 3683
    print(f"[MOLIEN VERIFIED] Exact (S_7 x Z_2)-invariant dims deg 1..8 = {dims} (sum deg 2..8 = {sum(dims[1:])})", flush=True)

    lib = ctypes.CDLL(lib_path)
    c_int = ctypes.c_int
    c_i64 = ctypes.c_int64
    c_u64_p = ctypes.POINTER(ctypes.c_uint64)
    c_i64_p = ctypes.POINTER(ctypes.c_int64)
    c_i32_p = ctypes.POINTER(ctypes.c_int32)
    c_dbl_p = ctypes.POINTER(ctypes.c_double)
    c_u64_pp = ctypes.POINTER(c_u64_p)
    c_i64_pp = ctypes.POINTER(c_i64_p)

    lib.eval_per_exact_i128.argtypes = [c_int, c_i64, c_i64_p, c_u64_p, c_i64_p]
    lib.eval_block_orbits_i128.argtypes = [
        c_int, c_i32_p, c_i64_p, c_i32_p, c_i32_p, c_i32_p, c_int,
        c_i32_p, c_i32_p, c_int, c_int,
        c_int, c_i32_p, c_i32_p, c_int,
        c_int, c_i32_p, c_i32_p, c_i32_p, c_i32_p, c_u64_pp, c_i64_pp, c_i32_p,
        c_int, c_i32_p, c_i32_p, c_i32_p, c_i32_p, c_u64_pp, c_i64_pp, c_i32_p,
    ]
    lib.exact_matvec_i128_to_i256.argtypes = [c_int, c_int, c_u64_p, c_i64_p, c_u64_p, c_i64_p, c_u64_p]
    lib.i128_buf_to_strict_interval.argtypes = [c_int, c_int, c_u64_p, c_i64_p, c_u64_p, c_i64_p, c_dbl_p, c_dbl_p]
    lib.rigorous_krawczyk_rho.argtypes = [c_int, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p]

    # Fresh independent seed for Round 7 (20260707 != cert seed 20261126 and != R6 seed 999000777!)
    FRESH_SEED = 20260707
    N, G = 7, 5040
    off_idx = [(i, j) for i in range(N) for j in range(N) if i != j]
    C_rows = [[1 if r == i else 0 for (r, c) in off_idx] for i in range(N)] + \
             [[1 if c == j else 0 for (r, c) in off_idx] for j in range(N - 1)]
    ns = Matrix(C_rows).nullspace()
    B_int = np.zeros((29, N, N), dtype=np.int64)
    for a, vec in enumerate(ns):
        for k, (r, c) in enumerate(off_idx):
            B_int[a, r, c] = int(vec[k])
    _, R_orth = np.linalg.qr(B_int.reshape(29, 49).astype(np.float64).T)
    R_inv = np.linalg.inv(R_orth)

    rng = np.random.default_rng(FRESH_SEED)
    Z_dir = rng.standard_normal((N_PTS, 29))
    Z_dir /= np.linalg.norm(Z_dir, axis=1, keepdims=True)
    W_int = np.rint((Z_dir @ R_inv.T) * SCALE_PT).astype(np.int64)
    E_int = np.ascontiguousarray(np.einsum("ai,ijk->ajk", W_int, B_int), dtype=np.int64)
    assert np.all(np.sum(E_int, axis=1) == 0) and np.all(np.sum(E_int, axis=2) == 0)
    assert np.all(np.diagonal(E_int, axis1=1, axis2=2) == 0)
    norms2_int = [int(np.sum(E_int[a].astype(object) ** 2)) for a in range(N_PTS)]
    max_entry = int(np.max(np.abs(E_int)))
    assert max_entry < 256, f"Entry bound exceeded: {max_entry}"
    print(f"[FRESH TEST POINTS] Generated {N_PTS} INDEPENDENT exact integer points E_int "
          f"(seed={FRESH_SEED}, max|entry|={max_entry})", flush=True)

    perms7 = np.array(list(permutations(range(N))), dtype=np.int32)
    pow7 = np.array([7**6, 7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    code_to_idx = np.full(7**7, -1, dtype=np.int32)
    code_to_idx[perms7 @ pow7] = np.arange(G, dtype=np.int32)
    perm_to_idx = {tuple(p): i for i, p in enumerate(perms7)}

    def perm_sign(p):
        inv = 0
        for i in range(len(p)):
            for j in range(i + 1, len(p)):
                if p[i] > p[j]:
                    inv += 1
        return -1 if (inv & 1) else 1

    def build_factored_ys(lam):
        rows_T = []
        cur = 0
        for rlen in lam:
            rows_T.append(list(range(cur, cur + rlen)))
            cur += rlen
        cols_T = [[rows_T[r][c] for r in range(len(lam)) if c < lam[r]] for c in range(lam[0])]
        R_perms, C_perms = [], []
        for tup in product(*[list(permutations(r)) for r in rows_T]):
            p = list(range(N))
            for orig, pr in zip(rows_T, tup):
                for o, v in zip(orig, pr):
                    p[o] = v
            R_perms.append((perm_to_idx[tuple(p)], 1))
        for tup in product(*[list(permutations(c)) for c in cols_T]):
            p = list(range(N))
            sgn = 1
            for orig, pc in zip(cols_T, tup):
                sgn *= perm_sign(pc)
                for o, v in zip(orig, pc):
                    p[o] = v
            C_perms.append((perm_to_idx[tuple(p)], sgn))
        inner, outer = (R_perms, C_perms) if len(C_perms) <= len(R_perms) else (C_perms, R_perms)
        coset_id = np.full(G, -1, dtype=np.int32)
        coset_sgn = np.zeros(G, dtype=np.int32)
        inner_arr = np.array([idx for idx, _ in inner], dtype=np.int32)
        inner_sgn_arr = np.array([s for _, s in inner], dtype=np.int32)
        inner_perms = perms7[inner_arr]
        cid = 0
        for rep in range(G):
            if coset_id[rep] != -1:
                continue
            g_idxs = code_to_idx[perms7[rep][inner_perms] @ pow7]
            coset_id[g_idxs] = cid
            coset_sgn[g_idxs] = inner_sgn_arr
            cid += 1
        n_outer = len(outer)
        outer_idx = np.array([idx for idx, _ in outer], dtype=np.int32)
        outer_sgn = np.array([s for _, s in outer], dtype=np.int32)
        comp_table = np.zeros((n_outer, G), dtype=np.int32)
        for k, (h_idx, _) in enumerate(outer):
            comp_table[k] = code_to_idx[perms7[:, perms7[h_idx]] @ pow7]
        coset_weight = np.zeros(cid, dtype=np.int64)
        for k in range(n_outer):
            g = int(outer_idx[k])
            coset_weight[coset_id[g]] += int(outer_sgn[k] * coset_sgn[g])
        l1_ys = int(np.sum(np.abs(coset_weight[coset_id])))
        return {
            "coset_id": np.ascontiguousarray(coset_id),
            "coset_sgn": np.ascontiguousarray(coset_sgn),
            "n_cosets": cid,
            "outer_idx": np.ascontiguousarray(outer_idx),
            "outer_sgn": np.ascontiguousarray(outer_sgn),
            "n_outer": n_outer,
            "comp_table": np.ascontiguousarray(comp_table),
            "l1_F": 2 * l1_ys,
        }

    ys_map = {tuple(b["lam"]): build_factored_ys(tuple(b["lam"])) for b in basis_blocks}

    p0_deg_cols = {d: [] for d in range(2, 9)}
    p0_deg_bounds = {d: [] for d in range(2, 9)}
    p1_deg_cols = {d: [] for d in range(2, 7)}
    blk_pair_meta = []
    p1_b = len(basis_blocks)
    for b_idx, blk in enumerate(basis_blocks):
        l1_F = ys_map[tuple(blk["lam"])]["l1_F"]
        degs = np.array(blk["degs"], dtype=np.int32)
        d0 = len(degs)
        off0 = blk_offsets[b_idx]
        pi0, pj0, pd0, pc0 = [], [], [], []
        idx = 0
        for i in range(d0):
            for j in range(i, d0):
                ds = int(degs[i] + degs[j])
                pc0.append(len(p0_deg_cols[ds]))
                p0_deg_cols[ds].append(off0 + idx)
                p0_deg_bounds[ds].append((1 if i == j else 2) * l1_F * l1_F)
                pi0.append(i)
                pj0.append(j)
                pd0.append(ds)
                idx += 1
        n_p1 = blk["n_p1"]
        pi1, pj1, pd1, pc1 = [], [], [], []
        if n_p1 > 0:
            off1 = blk_offsets[p1_b]
            p1_b += 1
            idx1 = 0
            for i in range(n_p1):
                for j in range(i, n_p1):
                    ds = int(degs[i] + degs[j])
                    pc1.append(len(p1_deg_cols[ds]))
                    p1_deg_cols[ds].append(off1 + idx1)
                    pi1.append(i)
                    pj1.append(j)
                    pd1.append(ds)
                    idx1 += 1
        blk_pair_meta.append((
            np.array(pi0, dtype=np.int32), np.array(pj0, dtype=np.int32),
            np.array(pd0, dtype=np.int32), np.array(pc0, dtype=np.int32),
            np.array(pi1, dtype=np.int32), np.array(pj1, dtype=np.int32),
            np.array(pd1, dtype=np.int32), np.array(pc1, dtype=np.int32),
        ))

    buf_p0_lo = {d: np.zeros((int(n_pts_deg[d]), len(p0_deg_cols[d])), dtype=np.uint64) for d in range(2, 9)}
    buf_p0_hi = {d: np.zeros((int(n_pts_deg[d]), len(p0_deg_cols[d])), dtype=np.int64) for d in range(2, 9)}
    buf_p1_lo = {d: np.zeros((max(int(n_pts_deg[d]), int(n_pts_deg[d + 2])), len(p1_deg_cols[d])), dtype=np.uint64) for d in range(2, 7)}
    buf_p1_hi = {d: np.zeros((max(int(n_pts_deg[d]), int(n_pts_deg[d + 2])), len(p1_deg_cols[d])), dtype=np.int64) for d in range(2, 7)}

    p0_lo_ptrs = (c_u64_p * 9)()
    p0_hi_ptrs = (c_i64_p * 9)()
    p0_strides = np.zeros(9, dtype=np.int32)
    for d in range(2, 9):
        p0_lo_ptrs[d] = buf_p0_lo[d].ctypes.data_as(c_u64_p)
        p0_hi_ptrs[d] = buf_p0_hi[d].ctypes.data_as(c_i64_p)
        p0_strides[d] = buf_p0_lo[d].shape[1]

    p1_lo_ptrs = (c_u64_p * 7)()
    p1_hi_ptrs = (c_i64_p * 7)()
    p1_strides = np.zeros(7, dtype=np.int32)
    for d in range(2, 7):
        p1_lo_ptrs[d] = buf_p1_lo[d].ctypes.data_as(c_u64_p)
        p1_hi_ptrs[d] = buf_p1_hi[d].ctypes.data_as(c_i64_p)
        p1_strides[d] = buf_p1_lo[d].shape[1]

    t_ev = time.time()
    for b_idx, blk in enumerate(basis_blocks):
        ys = ys_map[tuple(blk["lam"])]
        degs = np.array(blk["degs"], dtype=np.int32)
        edges = np.zeros((len(degs), 8), dtype=np.int32)
        for p, ed in enumerate(blk["edges"]):
            edges[p, :len(ed)] = ed
        pi0, pj0, pd0, pc0, pi1, pj1, pd1, pc1 = blk_pair_meta[b_idx]
        lib.eval_block_orbits_i128(
            N_PTS, n_pts_deg.ctypes.data_as(c_i32_p), E_int.ctypes.data_as(c_i64_p),
            perms7.ctypes.data_as(c_i32_p), ys["comp_table"].ctypes.data_as(c_i32_p),
            ys["outer_sgn"].ctypes.data_as(c_i32_p), ys["n_outer"],
            ys["coset_id"].ctypes.data_as(c_i32_p), ys["coset_sgn"].ctypes.data_as(c_i32_p),
            ys["n_cosets"], int(blk["sgn_t"]),
            len(degs), degs.ctypes.data_as(c_i32_p), np.ascontiguousarray(edges).ctypes.data_as(c_i32_p), int(blk["n_p1"]),
            len(pi0), pi0.ctypes.data_as(c_i32_p), pj0.ctypes.data_as(c_i32_p),
            pd0.ctypes.data_as(c_i32_p), pc0.ctypes.data_as(c_i32_p), p0_lo_ptrs, p0_hi_ptrs, p0_strides.ctypes.data_as(c_i32_p),
            len(pi1), pi1.ctypes.data_as(c_i32_p), pj1.ctypes.data_as(c_i32_p),
            pd1.ctypes.data_as(c_i32_p), pc1.ctypes.data_as(c_i32_p), p1_lo_ptrs, p1_hi_ptrs, p1_strides.ctypes.data_as(c_i32_p),
        )
    print(f"[EXACT ORBITS] Evaluated 100% exact __int128 orbits on {N_PTS} fresh points [{time.time()-t_ev:.2f}s]", flush=True)

    # Exact Q_2..Q_7 via exact __int128 Ryser permanent
    N_Q = int(n_pts_deg[7])
    per_lo = np.zeros((N_Q, 7), dtype=np.uint64)
    per_hi = np.zeros((N_Q, 7), dtype=np.int64)
    lib.eval_per_exact_i128(
        N_Q, SCALE_PT, E_int[:N_Q].ctypes.data_as(c_i64_p),
        per_lo.ctypes.data_as(c_u64_p), per_hi.ctypes.data_as(c_i64_p),
    )
    V_t_inv = Matrix([[t**k for k in range(1, 8)] for t in [-3, -2, -1, 1, 2, 3, 4]]).inv()
    V_t_inv_frac = [[Fraction(int(V_t_inv[r, c].p), int(V_t_inv[r, c].q)) for c in range(7)] for r in range(7)]
    per_U7_scaled = 1854 * (SCALE_PT ** 7)
    Q_exact = {d: [] for d in range(2, 8)}
    for a in range(N_Q):
        diffs = [i128_pair_to_pyint(per_lo[a, k], per_hi[a, k]) - per_U7_scaled for k in range(7)]
        assert sum(V_t_inv_frac[0][k] * diffs[k] for k in range(7)) == 0
        for d in range(2, 8):
            if a < int(n_pts_deg[d]):
                Q_exact[d].append(
                    sum(V_t_inv_frac[d - 1][k] * diffs[k] for k in range(7)) / ((6 ** 7) * (SCALE_PT ** 7))
                )

    # Exact 256-bit / Fraction residuals on the FRESH independent points
    x_lo = np.array([v & MASK64 for v in x_int], dtype=np.uint64)
    x_hi = np.array([v >> 64 for v in x_int], dtype=np.int64)

    def i256_to_pyint(w4):
        val = int(w4[0]) | (int(w4[1]) << 64) | (int(w4[2]) << 128) | (int(w4[3]) << 192)
        return val - (1 << 256) if val >= (1 << 255) else val

    p0_sums, p1_sums = {}, {}
    for d in range(2, 9):
        nd = int(n_pts_deg[d])
        cols = p0_deg_cols[d]
        out_w = np.zeros((nd, 4), dtype=np.uint64)
        lib.exact_matvec_i128_to_i256(
            nd, len(cols),
            buf_p0_lo[d].ctypes.data_as(c_u64_p), buf_p0_hi[d].ctypes.data_as(c_i64_p),
            x_lo[cols].ctypes.data_as(c_u64_p), x_hi[cols].ctypes.data_as(c_i64_p),
            out_w.ctypes.data_as(c_u64_p),
        )
        p0_sums[d] = [i256_to_pyint(out_w[a]) for a in range(nd)]
    for d in range(2, 7):
        nd_max = max(int(n_pts_deg[d]), int(n_pts_deg[d + 2]))
        cols = p1_deg_cols[d]
        out_w = np.zeros((nd_max, 4), dtype=np.uint64)
        lib.exact_matvec_i128_to_i256(
            nd_max, len(cols),
            buf_p1_lo[d].ctypes.data_as(c_u64_p), buf_p1_hi[d].ctypes.data_as(c_i64_p),
            x_lo[cols].ctypes.data_as(c_u64_p), x_hi[cols].ctypes.data_as(c_i64_p),
            out_w.ctypes.data_as(c_u64_p),
        )
        p1_sums[d] = [i256_to_pyint(out_w[a]) for a in range(nd_max)]

    # Rigorous Directed-Rounding Interval Enclosure + Live-Data Unit Test + Exact Fraction Final Bound
    rng_test = np.random.default_rng(31415926)
    total_err_frac = Fraction(0)
    total_live_checked = 0

    for d in range(2, 9):
        t_d = time.time()
        nd = int(n_pts_deg[d])
        ncols = len(p0_deg_cols[d])
        denom_d = 5040 * (SCALE_PT ** d) * D_INT
        r_inf_exact = Fraction(0)
        for a in range(nd):
            lhs = Fraction(p0_sums[d][a], denom_d)
            if d in p1_sums:
                lhs += R0_SQ_FRAC * Fraction(p1_sums[d][a], denom_d)
            if (d - 2) in p1_sums:
                lhs -= Fraction(norms2_int[a] * p1_sums[d - 2][a], denom_d)
            rhs = (
                (Q_exact[2][a] - EPS_FRAC * Fraction(norms2_int[a], SCALE_PT ** 2))
                if d == 2 else (Q_exact[d][a] if d <= 7 else Fraction(0))
            )
            err = abs(rhs - lhs)
            if err > r_inf_exact:
                r_inf_exact = err

        # Exact positive per-column 128-bit denominators: 5040 * SCALE_PT^d * B_j
        scale_factor = 5040 * (SCALE_PT ** d)
        den_py = [scale_factor * int(b_val) for b_val in p0_deg_bounds[d]]
        den_lo = np.zeros(ncols, dtype=np.uint64)
        den_hi = np.zeros(ncols, dtype=np.int64)
        for j, dv in enumerate(den_py):
            lo, hi = pyint_to_i128_pair(dv)
            den_lo[j] = lo
            den_hi[j] = hi

        # Convert FULL degree-d i128 orbit buffer via exact sign-magnitude strict interval routine
        M_lo = np.empty((nd, ncols), dtype=np.float64)
        M_hi = np.empty((nd, ncols), dtype=np.float64)
        lib.i128_buf_to_strict_interval(
            nd, ncols,
            buf_p0_lo[d].ctypes.data_as(c_u64_p), buf_p0_hi[d].ctypes.data_as(c_i64_p),
            den_lo.ctypes.data_as(c_u64_p), den_hi.ctypes.data_as(c_i64_p),
            M_lo.ctypes.data_as(c_dbl_p), M_hi.ctypes.data_as(c_dbl_p),
        )
        assert np.all(np.isfinite(M_lo)) and np.all(np.isfinite(M_hi)) and np.all(M_lo <= M_hi)

        # MANDATORY LIVE-DATA INTERVAL UNIT TEST:
        # ALL entries of d=2..6, plus 50,000 random entries of d=7 and 50,000 random entries of d=8!
        if d <= 6:
            n_check = nd * ncols
            for i in range(nd):
                for j in range(ncols):
                    v_exact = i128_pair_to_pyint(buf_p0_lo[d][i, j], buf_p0_hi[d][i, j])
                    f_exact = Fraction(v_exact, den_py[j])
                    assert Fraction(float(M_lo[i, j])) <= f_exact <= Fraction(float(M_hi[i, j])), (
                        f"LIVE ENCLOSURE FAILURE deg={d} ({i},{j})"
                    )
        else:
            n_check = 50000
            rows_idx = rng_test.integers(0, nd, size=n_check)
            cols_idx = rng_test.integers(0, ncols, size=n_check)
            for idx_k in range(n_check):
                i = int(rows_idx[idx_k])
                j = int(cols_idx[idx_k])
                v_exact = i128_pair_to_pyint(buf_p0_lo[d][i, j], buf_p0_hi[d][i, j])
                f_exact = Fraction(v_exact, den_py[j])
                assert Fraction(float(M_lo[i, j])) <= f_exact <= Fraction(float(M_hi[i, j])), (
                    f"LIVE ENCLOSURE FAILURE deg={d} ({i},{j})"
                )
        total_live_checked += n_check

        # Heuristic QR column pivoting on strict-interval midpoint (no cancellation!)
        M_mid = 0.5 * (M_lo + M_hi)
        _, _, piv = scipy_qr(M_mid, mode="economic", pivoting=True)
        piv_sel = piv[:nd]
        V_lo = np.ascontiguousarray(M_lo[:, piv_sel], dtype=np.float64)
        V_hi = np.ascontiguousarray(M_hi[:, piv_sel], dtype=np.float64)
        V_mid = np.ascontiguousarray(M_mid[:, piv_sel], dtype=np.float64)
        del M_lo, M_hi, M_mid

        W_d = np.ascontiguousarray(np.linalg.inv(V_mid), dtype=np.float64)
        rho_hi = ctypes.c_double(0.0)
        w_inf_hi = ctypes.c_double(0.0)
        lib.rigorous_krawczyk_rho(
            nd, W_d.ctypes.data_as(c_dbl_p), V_lo.ctypes.data_as(c_dbl_p), V_hi.ctypes.data_as(c_dbl_p),
            ctypes.byref(rho_hi), ctypes.byref(w_inf_hi),
        )
        assert math.isfinite(rho_hi.value) and 0.0 <= rho_hi.value < 1.0, (
            f"Deg {d} Krawczyk failed: rho_hi={rho_hi.value}"
        )
        assert math.isfinite(w_inf_hi.value) and w_inf_hi.value > 0.0

        # 100% EXACT PYTHON FRACTION FINAL BOUND (NO AD-HOC 1+1e-12 MULTIPLIERS!)
        rho_frac = Fraction(rho_hi.value)
        w_frac = Fraction(w_inf_hi.value)
        c1_hi_frac = Fraction(nd) * (w_frac / (Fraction(1) - rho_frac)) * r_inf_exact
        contrib_hi_frac = c1_hi_frac * (R0_FRAC ** (d - 2))
        total_err_frac += contrib_hi_frac

        print(
            f"  deg {d} (n_d={nd:4d}, ncols={ncols:5d}, live_chk={n_check:6d}): "
            f"rho_hi={rho_hi.value:.3e} (<1!), w_inf_hi={w_inf_hi.value:.3e}, "
            f"||r_d||_inf={float(r_inf_exact):.3e}, ||c_d||_1_hi={float(c1_hi_frac):.3e}, "
            f"*r0^(d-2)={float(contrib_hi_frac):.3e} [{time.time()-t_d:.2f}s]",
            flush=True,
        )

    assert total_err_frac < EPS_FRAC, f"FAILED: {float(total_err_frac)} >= {float(EPS_FRAC)}"
    safety_factor = float(EPS_FRAC / total_err_frac)
    print(f"\n[LIVE INTERVAL AUDIT PASSED] Verified exact Fraction enclosure on {total_live_checked:,} live orbit entries "
          f"(ALL d=2..6 + 50,000 random d=7 + 50,000 random d=8) with 0 failures!", flush=True)
    print(f"[PART 2B PASSED] 100% Exact Fraction Residual Bound: {float(total_err_frac):.6e} << {float(EPS_FRAC):.4e} "
          f"(exact Fraction < 1/10000, safety factor = {safety_factor:.1f}x!)", flush=True)
    print("==========================================================================")
    print("  ALL ROUND 7 STRICT CHECKS PASSED! MINC CONJECTURE 44 FOR n = 7 IS VERIFIED.")
    print(f"  Total independent verification time: {time.time()-t_all:.2f}s")
    print("==========================================================================")


if __name__ == "__main__":
    main()
