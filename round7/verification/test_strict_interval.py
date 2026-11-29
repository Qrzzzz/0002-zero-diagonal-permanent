#!/usr/bin/env python3
"""
test_strict_interval.py
Comprehensive unit tests for libexact_orbit_n7_int128_v2.so:
  1. i128_buf_to_strict_interval on all required edge cases & extreme i128 values/denominators.
  2. exact_matvec_i128_to_i256 on signed negative/positive extreme i128 values.
  3. rigorous_krawczyk_rho vs exact Python Fraction matrix norm & active directed-rounding check.
"""
import ctypes
import math
import os
import sys
from fractions import Fraction
import numpy as np

if not __debug__:
    raise RuntimeError("Run the interval tests with Python assertions enabled.")

LIB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "libexact_orbit_n7_int128_v2.so")
lib = ctypes.CDLL(sys.argv[1] if len(sys.argv) > 1 else LIB_PATH)

c_int = ctypes.c_int
c_u64_p = ctypes.POINTER(ctypes.c_uint64)
c_i64_p = ctypes.POINTER(ctypes.c_int64)
c_dbl_p = ctypes.POINTER(ctypes.c_double)

lib.i128_buf_to_strict_interval.argtypes = [
    c_int, c_int, c_u64_p, c_i64_p, c_u64_p, c_i64_p, c_dbl_p, c_dbl_p
]
lib.exact_matvec_i128_to_i256.argtypes = [
    c_int, c_int, c_u64_p, c_i64_p, c_u64_p, c_i64_p, c_u64_p
]
lib.rigorous_krawczyk_rho.argtypes = [
    c_int, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p
]

MASK64 = (1 << 64) - 1

def pyint_to_i128_pair(v: int):
    assert -(1 << 127) <= v < (1 << 127), f"Out of i128 range: {v}"
    u = v & ((1 << 128) - 1)
    lo = u & MASK64
    hi_u = (u >> 64) & MASK64
    hi = hi_u - (1 << 64) if hi_u >= (1 << 63) else hi_u
    return lo, hi

def test_i128_strict_interval_edge_cases():
    vals = [
        -1000, -1, 0, 1, 1000,
        -(2**64 - 1), -(2**64), -(2**64 + 1),
        (2**64 - 1), (2**64), (2**64 + 1),
        -(2**64 - 1000), -(2**64 - 17), -(2**53 + 1), (2**53 + 1),
        -(2**95 + 123456789), +(2**95 + 123456789),
        -(2**127), (2**127) - 1,
        -(2**126 + 9876543210123456789), +(2**126 + 9876543210123456789),
    ]
    denoms = [
        1, 3, 7, 1000,
        2**53 - 1, 2**53 + 1,
        2**64 - 1, 2**64, 2**64 + 1,
        5040 * (256**8) * 165888,
        2**95 + 123456789,
        2**126 + 7,
    ]
    nrows = len(vals)
    ncols = len(denoms)
    lo_arr = np.zeros((nrows, ncols), dtype=np.uint64)
    hi_arr = np.zeros((nrows, ncols), dtype=np.int64)
    for i, v in enumerate(vals):
        lo, hi = pyint_to_i128_pair(v)
        lo_arr[i, :] = lo
        hi_arr[i, :] = hi

    den_lo = np.zeros(ncols, dtype=np.uint64)
    den_hi = np.zeros(ncols, dtype=np.int64)
    for j, d in enumerate(denoms):
        lo, hi = pyint_to_i128_pair(d)
        den_lo[j] = lo
        den_hi[j] = hi

    out_lo = np.empty((nrows, ncols), dtype=np.float64)
    out_hi = np.empty((nrows, ncols), dtype=np.float64)
    lib.i128_buf_to_strict_interval(
        nrows, ncols,
        lo_arr.ctypes.data_as(c_u64_p), hi_arr.ctypes.data_as(c_i64_p),
        den_lo.ctypes.data_as(c_u64_p), den_hi.ctypes.data_as(c_i64_p),
        out_lo.ctypes.data_as(c_dbl_p), out_hi.ctypes.data_as(c_dbl_p),
    )

    n_strict_width = 0
    max_rel_width = 0.0
    for i, v in enumerate(vals):
        for j, d in enumerate(denoms):
            lo_f = float(out_lo[i, j])
            hi_f = float(out_hi[i, j])
            assert math.isfinite(lo_f) and math.isfinite(hi_f), f"Non-finite for v={v}, d={d}"
            assert lo_f <= hi_f, f"Inverted interval [{lo_f}, {hi_f}] for v={v}, d={d}"
            exact = Fraction(v, d)
            f_lo = Fraction(lo_f)
            f_hi = Fraction(hi_f)
            assert f_lo <= exact <= f_hi, (
                f"ENCLOSURE FAILURE for v={v}, d={d}: "
                f"lo={lo_f} ({f_lo}), exact={exact}, hi={hi_f} ({f_hi})"
            )
            if v == 0:
                assert lo_f == 0.0 and hi_f == 0.0
            else:
                if hi_f > lo_f:
                    n_strict_width += 1
                rel_w = float((f_hi - f_lo) / abs(exact))
                if rel_w > max_rel_width:
                    max_rel_width = rel_w
                # Must be tight (at most ~4 ulps ~ 1e-15, never catastrophic cancellation!)
                assert rel_w < 1e-14, f"Too wide (rel_w={rel_w}) for v={v}, d={d}: [{lo_f}, {hi_f}]"

    # Specifically demonstrate the Round 6 bug case (-1000 / 1) is now exact!
    assert out_lo[0, 0] == -1000.0 and out_hi[0, 0] == -1000.0
    assert n_strict_width > 0, "Expected strictly positive widths on non-dyadic rationals (hardware rounding active)"
    print(f"[PASS] i128_buf_to_strict_interval edge cases: {nrows*ncols}/{nrows*ncols} exact Fraction enclosures "
          f"(non-trivial widths: {n_strict_width}, max_rel_width={max_rel_width:.3e})")

def test_exact_matvec_i128_to_i256():
    rng = np.random.default_rng(12345)
    nrows, ncols = 16, 32
    M_py = []
    M_lo = np.zeros((nrows, ncols), dtype=np.uint64)
    M_hi = np.zeros((nrows, ncols), dtype=np.int64)
    for i in range(nrows):
        row = []
        for j in range(ncols):
            # Mix small negatives, large negatives, large positives
            if j == 0:
                v = -1000
            elif j == 1:
                v = -(2**64 + 7)
            elif j == 2:
                v = -(2**95 + 123456789)
            else:
                v = int(rng.integers(-2**60, 2**60)) * (2**35) + int(rng.integers(-2**34, 2**34))
            row.append(v)
            lo, hi = pyint_to_i128_pair(v)
            M_lo[i, j] = lo; M_hi[i, j] = hi
        M_py.append(row)

    x_py = []
    x_lo = np.zeros(ncols, dtype=np.uint64)
    x_hi = np.zeros(ncols, dtype=np.int64)
    for j in range(ncols):
        v = int(rng.integers(-2**55, 2**55)) * (2**35) + int(rng.integers(-2**34, 2**34))
        x_py.append(v)
        lo, hi = pyint_to_i128_pair(v)
        x_lo[j] = lo; x_hi[j] = hi

    out_w = np.zeros((nrows, 4), dtype=np.uint64)
    lib.exact_matvec_i128_to_i256(
        nrows, ncols,
        M_lo.ctypes.data_as(c_u64_p), M_hi.ctypes.data_as(c_i64_p),
        x_lo.ctypes.data_as(c_u64_p), x_hi.ctypes.data_as(c_i64_p),
        out_w.ctypes.data_as(c_u64_p),
    )
    for i in range(nrows):
        val = int(out_w[i, 0]) | (int(out_w[i, 1]) << 64) | (int(out_w[i, 2]) << 128) | (int(out_w[i, 3]) << 192)
        if val >= (1 << 255):
            val -= (1 << 256)
        ref = sum(M_py[i][j] * x_py[j] for j in range(ncols))
        assert val == ref, f"Row {i} mismatch: got {val}, expected {ref}"
    print(f"[PASS] exact_matvec_i128_to_i256: {nrows}x{ncols} exact 256-bit match against Python int")

def test_rigorous_krawczyk_rho():
    rng = np.random.default_rng(777)
    for n in [1, 2, 5, 15]:
        # Build exact rational V_exact = num / den
        num = rng.integers(-10**9, 10**9, size=(n, n))
        # Make diagonally dominant so well-conditioned
        for i in range(n):
            num[i, i] += 10**10
        den = 3 * 7 * 11 * 13 * 17
        lo_arr = np.zeros((n, n), dtype=np.uint64)
        hi_arr = np.zeros((n, n), dtype=np.int64)
        for i in range(n):
            for j in range(n):
                lo, hi = pyint_to_i128_pair(int(num[i, j]))
                lo_arr[i, j] = lo; hi_arr[i, j] = hi
        d_lo, d_hi = pyint_to_i128_pair(den)
        den_lo = np.full(n, d_lo, dtype=np.uint64)
        den_hi = np.full(n, d_hi, dtype=np.int64)

        V_lo = np.empty((n, n), dtype=np.float64)
        V_hi = np.empty((n, n), dtype=np.float64)
        lib.i128_buf_to_strict_interval(
            n, n,
            lo_arr.ctypes.data_as(c_u64_p), hi_arr.ctypes.data_as(c_i64_p),
            den_lo.ctypes.data_as(c_u64_p), den_hi.ctypes.data_as(c_i64_p),
            V_lo.ctypes.data_as(c_dbl_p), V_hi.ctypes.data_as(c_dbl_p),
        )
        V_mid = 0.5 * (V_lo + V_hi)
        W = np.ascontiguousarray(np.linalg.inv(V_mid), dtype=np.float64)
        rho_hi = ctypes.c_double(0.0)
        w_inf_hi = ctypes.c_double(0.0)
        lib.rigorous_krawczyk_rho(
            n, W.ctypes.data_as(c_dbl_p),
            V_lo.ctypes.data_as(c_dbl_p), V_hi.ctypes.data_as(c_dbl_p),
            ctypes.byref(rho_hi), ctypes.byref(w_inf_hi),
        )
        # Exact Fraction computation of ||I - W * V_exact||_inf and ||W||_inf
        exact_rho = Fraction(0)
        exact_w = Fraction(0)
        for i in range(n):
            w_row = sum(abs(Fraction(float(W[i, k]))) for k in range(n))
            if w_row > exact_w:
                exact_w = w_row
            r_row = Fraction(0)
            for j in range(n):
                s = sum(Fraction(float(W[i, k])) * Fraction(int(num[k, j]), den) for k in range(n))
                target = Fraction(1) if i == j else Fraction(0)
                r_row += abs(target - s)
            if r_row > exact_rho:
                exact_rho = r_row
        assert Fraction(rho_hi.value) >= exact_rho, f"n={n}: rho_hi={rho_hi.value} < exact_rho={float(exact_rho)}"
        assert Fraction(w_inf_hi.value) >= exact_w, f"n={n}: w_inf_hi={w_inf_hi.value} < exact_w={float(exact_w)}"
        assert rho_hi.value < 1e-12, f"n={n}: unexpectedly loose rho_hi={rho_hi.value}"

    # Verify inverted interval rejection returns INFINITY
    W1 = np.array([[1.0]], dtype=np.float64)
    V_lo_bad = np.array([[2.0]], dtype=np.float64)
    V_hi_bad = np.array([[1.0]], dtype=np.float64)
    r_bad = ctypes.c_double(0.0); w_bad = ctypes.c_double(0.0)
    lib.rigorous_krawczyk_rho(1, W1.ctypes.data_as(c_dbl_p), V_lo_bad.ctypes.data_as(c_dbl_p), V_hi_bad.ctypes.data_as(c_dbl_p),
                              ctypes.byref(r_bad), ctypes.byref(w_bad))
    assert math.isinf(r_bad.value), "Inverted interval must return INFINITY"
    print("[PASS] rigorous_krawczyk_rho: exact Fraction dominance verified for n in {1,2,5,15} + inverted-interval guard")

if __name__ == "__main__":
    test_i128_strict_interval_edge_cases()
    test_exact_matvec_i128_to_i256()
    test_rigorous_krawczyk_rho()
    print("ALL UNIT TESTS PASSED!")
