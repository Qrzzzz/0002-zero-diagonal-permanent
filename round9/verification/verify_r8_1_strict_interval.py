#!/usr/bin/env python3
"""
Strict Interval-Arithmetic Certifier (mpmath.iv, 30 decimal digits) for
Theorem R8-1 (Fixed): Unconditional k=2 Double-Column Outer Confinement
using the Unordered-Pair Weighted AM-GM proof (fixing the R8-1 ordered-coupling
marginal bug).

Zero floating-point trust: EVERY arithmetic operation, logarithm, square root,
convexity tangent-plane pruning check, and quadratic root bound uses mpmath.iv
with outward directed rounding. Self-contained with ZERO cross-round imports
and ZERO hardcoded absolute paths.
"""

import argparse
import heapq
import json
import math
import time
from pathlib import Path
from mpmath import iv, mp

iv.dps = mp.dps = 30
ORDERS = (7, 8, 9, 10, 12, 15, 20, 30, 50, 100)
ORDER_EIGHT_PAPER_BOUND = 586214  # Millionths.


def subfact(n: int) -> int:
    d = [1, 0]
    for k in range(2, n + 1):
        d.append((k - 1) * (d[-1] + d[-2]))
    return d[n]


def iv_phi_over_x(x_iv):
    """
    Rigorous interval enclosure of phi(x)/x = ((1+x)ln(1+x) - x)/x on x >= 0.
    Since phi(x)/x is strictly increasing on [0, inf), for [a, b] with a >= 0:
      lower = val(a), upper = val(b).
    For small x in [0, 1e-6], use exact alternating series:
      phi(x)/x = sum_{k>=1} (-1)^{k-1} x^k / (k(k+1)) in [x/2 - x^2/6, x/2].
    """
    def eval_pt(t):
        t_iv = iv.mpf(t)
        if t <= 0:
            return iv.mpf(0)
        if t < mp.mpf("1e-6"):
            lower = t_iv / 2 - t_iv**2 / 6
            return iv.mpf([lower.a, (t_iv / 2).b])
        return ((1 + t_iv) * iv.log(1 + t_iv) - t_iv) / t_iv

    lo = eval_pt(x_iv.a)
    hi = eval_pt(x_iv.b)
    return iv.mpf([lo.a, hi.b])


def iv_psi_over_a(a_iv):
    """
    Rigorous interval enclosure of psi(a)/a = (a + (1-a)ln(1-a))/a on a in [0, 1].
    Strictly increasing on [0, 1], with limit 1 at a = 1 and 0 at a = 0.
    For small a < 1e-6: psi(a)/a = sum_{k>=1} a^k / (k(k+1)) in [a/2, a/2 + a^2/3].
    """
    def eval_pt(t):
        if t <= 0:
            return iv.mpf(0)
        if t >= 1:
            return iv.mpf(1)
        t_iv = iv.mpf(t)
        if t < mp.mpf("1e-6"):
            return iv.mpf([(t_iv / 2).a, (t_iv / 2 + t_iv**2 / 3).b])
        return (t_iv + (1 - t_iv) * iv.log(1 - t_iv)) / t_iv

    lo = eval_pt(a_iv.a)
    hi = eval_pt(a_iv.b)
    return iv.mpf([lo.a, hi.b])


def iv_w_slope(sr_iv, r_iv):
    """
    Rigorous interval upper bound on (phi(sr + r) - phi(r)) / sr for sr >= 0, r >= 0.
    Since phi''(x) = 1/(1+x) > 0 is decreasing, let h(sr, r) = (phi(sr+r)-phi(r))/sr
    = (1/sr) * int_r^{r+sr} ln(1+u) du.
    Clearly h(sr, r) is strictly INCREASING in BOTH sr >= 0 and r >= 0!
    At sr = 0, h(0, r) = ln(1 + r).
    Also for small sr < 1e-6, by concavity of ln(1+u), h(sr, r) <= ln(1 + r + sr/2).
    """
    sr_u = sr_iv.b
    r_u = r_iv.b
    sr_u_iv = iv.mpf(sr_u)
    r_u_iv = iv.mpf(r_u)
    if sr_u <= 0:
        return iv.log(1 + r_u_iv)
    if sr_u < mp.mpf("1e-6"):
        return iv.log(1 + r_u_iv + sr_u_iv / 2)
    phi_sum = (1 + sr_u_iv + r_u_iv) * iv.log(1 + sr_u_iv + r_u_iv) - (sr_u_iv + r_u_iv)
    phi_r = (1 + r_u_iv) * iv.log(1 + r_u_iv) - r_u_iv if r_u > 0 else iv.mpf(0)
    return (phi_sum - phi_r) / sr_u_iv


def iv_g(x_iv):
    """Rigorous interval enclosure of g(x) = (1-x)ln(1-x) for x in [0, 1]."""
    if x_iv.b >= 1:
        # g(1) = 0; only needed at interior points in our calls
        return iv.mpf([(-1 / iv.e).a if x_iv.a < 1 else 0, 0])
    return (1 - x_iv) * iv.log(1 - x_iv)


def exact_k1_iv(n: int):
    """
    Rigorous mpmath.iv enclosures of:
      - ln_per_Un: ln(!n / (n-1)^n)
      - F_thresh: ln(per(U_n) / vdW_{n-1})
      - v_max_iv: upper bound on column variance v_j(A) from k=1 Gurvits
      - s2_k1_iv: n * v_max_iv
      - M_ex_iv: rigorous upper bound on max_i a_{ij} from exact k=1 convexity
      - s_max_iv: rigorous upper bound on max_i (u_i + v_i) from exact k=1 convexity
    """
    m = n - 1
    Dn = subfact(n)
    ln_per_Un = iv.log(iv.mpf(Dn)) - n * iv.log(iv.mpf(m))
    ln_vdw_m = iv.log(iv.mpf(math.factorial(m))) - m * iv.log(iv.mpf(m))
    F_thresh = ln_per_Un - ln_vdw_m

    # c_{0, m} = m^2 * (ln(m/(m-1)) - 1/m)
    m_iv = iv.mpf(m)
    c0_m = (m_iv ** 2) * (iv.log(m_iv / (m_iv - 1)) - 1 / m_iv)
    # gap_k1 = ln_per_Un - (ln_vdw_m + (m-1)*ln((m-1)/m)) = F_thresh - (m-1)*ln((m-1)/m)
    g_unif = (m_iv - 1) * iv.log((m_iv - 1) / m_iv)
    gap_k1 = F_thresh - g_unif
    v_max_iv = gap_k1 / c0_m
    s2_k1_iv = n * v_max_iv

    # Rigorous upper bound on M_ex: solve g(M) + (m-1)*g((1-M)/(m-1)) = F_thresh
    # The LHS is strictly increasing in M on [1/m, 1].
    # We find M_hi such that LHS(M_hi).a > F_thresh.b!
    lo = mp.mpf(1) / m
    hi = mp.mpf(1) - mp.mpf("1e-12")
    for _ in range(90):
        mid = (lo + hi) / 2
        mid_iv = iv.mpf(mid)
        lhs = iv_g(mid_iv) + (m_iv - 1) * iv_g((1 - mid_iv) / (m_iv - 1))
        if lhs.a > F_thresh.b:
            hi = mid
        else:
            lo = mid
    endpoint = iv.mpf(hi)
    assert (iv_g(endpoint) + (m_iv - 1) * iv_g((1 - endpoint) / (m_iv - 1))).a > F_thresh.b
    M_ex_ub = hi

    # Rigorous upper bound on s_max: solve 2*g(s/2) + (m-2)*g((1-s)/(m-2)) = F_thresh
    # Strictly increasing in s on [2/m, 1]. Find s_hi with LHS(s_hi).a > F_thresh.b!
    lo = mp.mpf(2) / m
    hi = mp.mpf(1) - mp.mpf("1e-12")
    for _ in range(90):
        mid = (lo + hi) / 2
        mid_iv = iv.mpf(mid)
        lhs = 2 * iv_g(mid_iv / 2) + (m_iv - 2) * iv_g((1 - mid_iv) / (m_iv - 2))
        if lhs.a > F_thresh.b:
            hi = mid
        else:
            lo = mid
    endpoint = iv.mpf(hi)
    assert (2 * iv_g(endpoint / 2) + (m_iv - 2) * iv_g((1 - endpoint) / (m_iv - 2))).a > F_thresh.b
    s_max_ub = hi

    return ln_per_Un, F_thresh, v_max_iv, s2_k1_iv, M_ex_ub, s_max_ub


def certify_C_star_iv(n: int, max_boxes: int):
    """
    100% RIGOROUS mpmath.iv branch-and-bound upper bound on C_star(n) over the
    entire continuous 4D domain (s, u, t, rho).
    """
    m = n - 1
    m_iv = iv.mpf(m)
    _, F_thresh, _, _, M_ex_ub, s_max_ub = exact_k1_iv(n)

    def box_infeasible_iv(sL, sU, uL, uU):
        if uL > sU or uU < sL / 2:
            return True
        s0 = (sL + sU) / 2
        u0 = min(max((uL + uU) / 2, s0 / 2), min(s0, mp.mpf("0.999")))
        v0 = s0 - u0
        if v0 < 0 or u0 >= mp.mpf("0.999") or (1 - s0) / (m - 2) >= mp.mpf("0.999"):
            return False
        s0_iv = iv.mpf(s0)
        u0_iv = iv.mpf(u0)
        v0_iv = s0_iv - u0_iv
        q0_iv = (1 - s0_iv) / (m_iv - 2)
        val = iv_g(u0_iv) + iv_g(v0_iv) + (m_iv - 2) * iv_g(q0_iv)
        gu = iv.log((1 - v0_iv) / (1 - u0_iv))
        gs = iv.log((1 - q0_iv) / (1 - v0_iv))
        # Rigorous lower bound on tangent plane over [sL, sU] x [uL, uU]
        ds_min = min((gs * (iv.mpf(sL) - s0_iv)).a, (gs * (iv.mpf(sU) - s0_iv)).a)
        du_min = min((gu * (iv.mpf(uL) - u0_iv)).a, (gu * (iv.mpf(uU) - u0_iv)).a)
        lb = val.a + ds_min + du_min
        return lb.a > F_thresh.b

    def box_ub_iv(sL, sU, uL, uU, tL, tU, rhoL, rhoU):
        # Tighten using exact constraints
        uL = max(uL, sL / 2)
        uU = min(uU, sU, M_ex_ub)
        if uL > uU:
            return None
        rhoL = max(rhoL, mp.make_mpf(((iv.mpf(tL) - 1) / (n - 3))._mpi_[0]))
        rhoU = min(rhoU, mp.make_mpf((iv.mpf(tU) - 1)._mpi_[1]))
        if rhoL > rhoU:
            return None
        if box_infeasible_iv(sL, sU, uL, uU):
            return None

        s_iv = iv.mpf([sL, sU])
        u_iv = iv.mpf([uL, uU])
        t_iv = iv.mpf([tL, tU])
        rho_iv = iv.mpf([rhoL, rhoU])

        dL = max((2 - iv.mpf(tU)).a, iv.mpf(0))
        dU = (2 - iv.mpf(tL)).b
        d_iv = iv.mpf([dL, dU])

        vL = max(iv.mpf(0), (iv.mpf(sL) - iv.mpf(uU)).a)
        vU = min(iv.mpf(uU), (iv.mpf(sU) - iv.mpf(uL)).b)
        if vL > vU:
            return None
        v_iv = iv.mpf([vL, vU])

        w_iv = 2 * u_iv * v_iv
        S_rest_iv = 2 * (1 - s_iv) + d_iv * w_iv
        if S_rest_iv.a <= 0:
            return mp.inf

        alpha_iv = (d_iv * w_iv) / S_rest_iv
        alpha_cap = iv.mpf([max(mp.mpf(0), alpha_iv.a), min(mp.mpf(1), alpha_iv.b)])
        r_u_iv = (2 * d_iv * u_iv * (1 - v_iv)) / S_rest_iv
        r_v_iv = (2 * d_iv * v_iv * (1 - u_iv)) / S_rest_iv
        r_u_pos = iv.mpf([max(mp.mpf(0), r_u_iv.a), max(mp.mpf(0), r_u_iv.b)])
        r_v_pos = iv.mpf([max(mp.mpf(0), r_v_iv.a), max(mp.mpf(0), r_v_iv.b)])

        sqrt_rho = iv.sqrt(iv.mpf([max(mp.mpf(0), rhoL), max(mp.mpf(0), rhoU)]))
        num_iv = (
            iv.mpf("0.5") * d_iv * iv_phi_over_x(r_u_pos)
            + iv.mpf("0.5") * d_iv * iv_phi_over_x(r_v_pos)
            + (t_iv - 1) * iv_w_slope(sqrt_rho, r_u_pos)
            + iv.mpf("0.5") * d_iv * iv_psi_over_a(alpha_cap)
        )
        remL = max((iv.mpf(tL) - 1 - iv.mpf(rhoU)).a, iv.mpf(0))
        den_iv = iv.sqrt(1 + iv.mpf(rhoL) ** 2 + (iv.mpf(remL) ** 2) / iv.mpf(n - 4))
        ratio_iv = num_iv / den_iv
        return mp.make_mpf(ratio_iv._mpi_[1])

    # Keep every surviving box. The greatest rigorous upper endpoint bounds
    # the entire remaining domain, independently of any sample evaluation.
    init_box = (mp.mpf(0), s_max_ub, mp.mpf(0), M_ex_ub, mp.mpf(1), mp.mpf(2), mp.mpf(0), mp.mpf(1))
    ub0 = box_ub_iv(*init_box)
    assert ub0 is not None
    pq = [(-ub0, 0, init_box)]
    n_iter = 0
    uid = 1

    while pq and n_iter < max_boxes:
        _, _, box = heapq.heappop(pq)
        n_iter += 1
        sL, sU, uL, uU, tL, tU, rhoL, rhoU = box
        widths = [
            float((sU - sL) / max(s_max_ub, mp.mpf("1e-6"))),
            float((uU - uL) / max(M_ex_ub, mp.mpf("1e-6"))),
            float(tU - tL),
            float(rhoU - rhoL),
        ]
        dim = max(range(4), key=lambda k: widths[k])
        if dim == 0:
            mid = (sL + sU) / 2
            children = [(sL, mid, uL, uU, tL, tU, rhoL, rhoU), (mid, sU, uL, uU, tL, tU, rhoL, rhoU)]
        elif dim == 1:
            mid = (uL + uU) / 2
            children = [(sL, sU, uL, mid, tL, tU, rhoL, rhoU), (sL, sU, mid, uU, tL, tU, rhoL, rhoU)]
        elif dim == 2:
            mid = (tL + tU) / 2
            children = [(sL, sU, uL, uU, tL, mid, rhoL, rhoU), (sL, sU, uL, uU, mid, tU, rhoL, rhoU)]
        else:
            mid = (rhoL + rhoU) / 2
            children = [(sL, sU, uL, uU, tL, tU, rhoL, mid), (sL, sU, uL, uU, tL, tU, mid, rhoU)]

        for ch in children:
            upper = box_ub_iv(*ch)
            if upper is not None:
                heapq.heappush(pq, (-upper, uid, ch))
                uid += 1

    return -pq[0][0] if pq else mp.mpf(0), n_iter


def compute_s2_bound_iv(n: int, C_unif_ub):
    """
    Rigorous mpmath.iv upper bound on ||A - U_n||_F^2 from the quadratic
    inequality C_glob * x <= gap_main + C_unif * sqrt(A0 + A1 * x).
    """
    m = n - 1
    m2 = n - 2
    m_iv = iv.mpf(m)
    m2_iv = iv.mpf(m2)
    n_iv = iv.mpf(n)

    ln_per_Un, _, v_max_iv, s2_k1_iv, _, _ = exact_k1_iv(n)
    log_vdw2 = iv.log(iv.mpf(math.factorial(m2))) - m2_iv * iv.log(m2_iv)
    log_prod = 2 * (1 - 1 / m_iv) * iv.log(1 - 1 / m_iv) + (m_iv - 1) * (1 - 2 / m_iv) * iv.log(1 - 2 / m_iv)
    M_Un = log_vdw2 - (n_iv - 2) / (m_iv ** 2) + log_prod
    gap_main = ln_per_Un - M_Un

    c1 = (-iv.log(1 - 1 / m_iv) - 1 / m_iv) / ((1 / m_iv) ** 2)
    c2 = (-iv.log(1 - 2 / m_iv) - 2 / m_iv) / ((2 / m_iv) ** 2)
    C_glob = (2 / (n_iv * m_iv)) * c1 + (2 * (n_iv - 3) / (n_iv * m_iv)) * c2 + 1 / (n_iv * m_iv)

    pref = (4 * (m_iv - 1)) / (n_iv * m_iv ** 2)
    A0 = pref * (n_iv / (m_iv ** 2))
    A1 = pref * (2 / m_iv + v_max_iv)

    C_iv = iv.mpf(C_unif_ub)
    # Solve C_glob * x = gap_main + C_iv * sqrt(A0 + A1 * x)
    # y = C_glob * x - gap_main >= 0: y^2 - b * y - c = 0
    b_pos = (C_iv ** 2 * A1) / C_glob
    c_pos = (C_iv ** 2) * (A0 + A1 * gap_main / C_glob)
    y_iv = (b_pos + iv.sqrt(b_pos ** 2 + 4 * c_pos)) / 2
    x_iv = (gap_main + y_iv) / C_glob
    return s2_k1_iv.b, x_iv.b


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=ORDERS, help="Check one order")
    parser.add_argument("--max-boxes", type=int, default=25000, help="Per-order box budget (default: 25000)")
    parser.add_argument("--output", type=Path,
                        help="Write a JSON table after all strict comparisons pass")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled.")
    if args.max_boxes < 1:
        parser.error("--max-boxes must be positive")
    t0 = time.time()
    c_phi_SR_iv = (2 * iv.log(iv.mpf(2)) - 1) / iv.sqrt(iv.mpf(2))
    print("R8-1 (R9 repair): unordered-pair AM-GM, 30-digit interval arithmetic", flush=True)
    results = []
    for n in (args.order,) if args.order is not None else ORDERS:
        published = ORDER_EIGHT_PAPER_BOUND if n == 8 else 620000
        budget = args.max_boxes
        if n == 8:
            column_variance_ub = exact_k1_iv(n)[2].b
            if not column_variance_ub < iv.mpf(1) / 9:
                raise ArithmeticError(f"n=8: column variance bound failed: {column_variance_ub}")
            print(f"n=8 | column variance <= {column_variance_ub} < 1/9", flush=True)
        c_ub, n_boxes = certify_C_star_iv(n, budget)
        c_unif_ub = max(c_phi_SR_iv.b, iv.mpf(c_ub))
        s2_k1_ub, s2_cert_ub = compute_s2_bound_iv(n, c_unif_ub)
        if not s2_cert_ub < iv.mpf(published) / 10**6:
            raise ArithmeticError(f"n={n}: strict comparison with {published}/1000000 failed: {s2_cert_ub}")
        # Round the upper endpoint upward to an exact millionth for publication.
        upper = mp.make_mpf((s2_cert_ub * 10**6)._mpi_[1])
        numerator = int(mp.ceil(upper))
        if not s2_cert_ub < iv.mpf(numerator) / 10**6:
            raise ArithmeticError(f"n={n}: failed to round the upper endpoint outward")
        print(f"n={n:3d} | boxes={n_boxes:6d} | C_star <= {float(c_ub):.9f} "
              f"| s^2 < {numerator}/1000000", flush=True)
        results.append({"n": n, "boxes": n_boxes, "s2_bound_millionths": numerator})
    if args.output is not None:
        args.output.write_text(json.dumps({"dps": iv.dps, "results": results}, indent=2) + "\n", encoding="utf-8")
    print(f"Completed in {time.time() - t0:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
