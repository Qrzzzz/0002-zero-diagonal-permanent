# Rigorous Mathematical Fixes & Independent Audit Proofs — Round 9 (Problem 0002 / Minc Conjecture 44)

## 1. Fix to Theorem R8-1: Unordered-Pair Weighted AM–GM Proof (Eliminating the Marginal Distribution Bug)

### 1.1 Exact Counterexample to the Original R8-1 Ordered-Coupling Claim

In `round8/PROOF.md` §1, Theorem R8-1 claimed that any symmetric nonnegative zero-diagonal matrix $Q$ with $Q\mathbf{1} = s = u + v$ and $\operatorname{supp}(Q) \subseteq \operatorname{supp}(S)$ induces a feasible coupling $P_{ij} = Q_{ij} \frac{u_i v_j}{S_{ij}} \in \mathcal{S}(u, v)$ (satisfying $P\mathbf{1} = u$ and $P^T\mathbf{1} = v$).

**Counterexample ($n = 7$):** Take
$$u = (0,\, 0.30,\, 0.35,\, 0.15,\, 0.10,\, 0.05,\, 0.05), \qquad v = (0.40,\, 0,\, 0.25,\, 0.15,\, 0.10,\, 0.05,\, 0.05).$$
Here $w_2 = 2 u_2 v_2 = 0.175 > W/2 = 0.125$, so $Q = Q_{\mathrm{star}}$ satisfies $\|Q\mathbf{1} - (u+v)\|_\infty = 1.11 \times 10^{-16}$, yet $P_{ij} = Q_{ij}\frac{u_i v_j}{S_{ij}}$ yields:
$$P\mathbf{1} - u = (0,\, 0,\, +0.012037,\, -0.006111,\, -0.003333,\, -0.001296,\, -0.001296), \qquad P^T\mathbf{1} - v = -(P\mathbf{1} - u).$$
Thus $P \notin \mathcal{S}(u, v)$ (and the same violation occurs on generic good pairs $Q = S + R$ whenever $u_i/v_i$ is non-constant).

### 1.2 Rigorous Repair: Direct Unordered-Pair Capacity Lower Bound (`PROOF`)

**Lemma R9-1 (Unordered-Pair $k = 2$ Capacity Lower Bound).** *Let $A \in \mathcal{D}_n$ ($n \ge 3$), fix distinct columns $j_1 < j_2$ with $u = A_{:, j_1}$, $v = A_{:, j_2}$, $s = u + v$, and $S_{ik} = u_i v_k + v_i u_k$ ($i \ne k$). Let $Q = (Q_{ik}) \in \mathbb{R}_{\ge 0}^{n \times n}$ be ANY symmetric zero-diagonal matrix satisfying $Q\mathbf{1} = s$ and $\operatorname{supp}(Q) \subseteq \operatorname{supp}(S)$. Then*
$$\ln \operatorname{per}(A) \ge \ln\!\left(\frac{(n-2)!}{(n-2)^{n-2}}\right) - \langle u, v \rangle - \operatorname{Rem}(Q) + \sum_{r=1}^n (1 - s_r)\ln(1 - s_r),$$
*where $\operatorname{Rem}(Q) := \frac{1}{2}\sum_{i \ne k} Q_{ik} \ln\frac{Q_{ik}}{S_{ik}} - \langle u, v\rangle$ (with $0\ln 0 = 0$).*

**Proof.** Let $p_A(x) = \prod_{r=1}^n \sum_{l=1}^n a_{rl} x_l$ and $L_r(x_{-\{j_1, j_2\}}) := \sum_{l \notin \{j_1, j_2\}} a_{rl} x_l$. Differentiating with respect to $x_{j_1}$ and $x_{j_2}$ and setting $x_{j_1} = x_{j_2} = 0$ yields the homogeneous degree-$(n-2)$ H-stable polynomial
$$q_{j_1, j_2}(x) = \sum_{i \ne k} u_i v_k \prod_{r \notin \{i, k\}} L_r(x) = \sum_{1 \le i < k \le n} S_{ik} \prod_{r \notin \{i, k\}} L_r(x).$$
Because $Q$ is symmetric, nonnegative, zero-diagonal, and satisfies $Q\mathbf{1} = u + v$, we have
$$\sum_{1 \le i < k \le n} Q_{ik} = \frac{1}{2}\sum_{i=1}^n \sum_{k \ne i} Q_{ik} = \frac{1}{2}\sum_{i=1}^n (u_i + v_i) = 1.$$
Hence $\{Q_{ik}\}_{1 \le i < k \le n}$ is a valid probability distribution on unordered pairs $\binom{[n]}{2}$ supported inside $\operatorname{supp}(S)$. Applying weighted AM–GM for any $x_{-\{j_1, j_2\}} > 0$:
$$q_{j_1, j_2}(x) \ge \sum_{\substack{i < k \\ Q_{ik} > 0}} Q_{ik}\left(\frac{S_{ik}}{Q_{ik}} \prod_{r \notin \{i, k\}} L_r(x)\right) \ge \prod_{\substack{i < k \\ Q_{ik} > 0}} \left(\frac{S_{ik}}{Q_{ik}}\right)^{Q_{ik}} \prod_{r=1}^n L_r(x)^{1 - \sum_{k \ne r} Q_{rk}}.$$
Since $\sum_{k \ne r} Q_{rk} = s_r \in [0, 1]$, the exponent of $L_r(x)$ is $1 - s_r = \sum_{l \notin \{j_1, j_2\}} a_{rl} \ge 0$. Applying weighted AM–GM to each $L_r(x)$ with weights $a_{rl}/(1 - s_r)$ (for $s_r < 1$) and using $\sum_{r=1}^n a_{rl} = 1$ for every $l \notin \{j_1, j_2\}$ cancels $\prod_{l \notin \{j_1, j_2\}} x_l$ identically, giving
$$\operatorname{Cap}(q_{j_1, j_2}) \ge \exp\!\left(-\frac{1}{2}\sum_{i \ne k} Q_{ik}\ln\frac{Q_{ik}}{S_{ik}} + \sum_{r=1}^n (1 - s_r)\ln(1 - s_r)\right).$$
Applying Gurvits (2008, Theorem 1.1) to $q_{j_1, j_2}$ and writing $-\frac{1}{2}\sum_{i \ne k} Q_{ik}\ln\frac{Q_{ik}}{S_{ik}} = -\langle u, v\rangle - \operatorname{Rem}(Q)$ (using $W/2 = \langle u, v\rangle$) completes the proof without invoking any ordered coupling $P \in \mathcal{S}(u, v)$. $\square$

### 1.3 Strict Interval-Arithmetic Certification (`CERTIFIED`)

The [public 30-digit interval checker](verification/verify_r8_1_strict_interval.py) checks the manuscript's strict order-eight bound $s^2<586214/10^6$ and the one-column variance bound $v_*<1/9$. With its default 25,000 boxes per order it returns the following outward-rounded rational thresholds for $s^2$ whenever $\operatorname{per}(A)\le\operatorname{per}(U_n)$.

| Order | Strict upper bound for $s^2$ |
| ---: | ---: |
| 7 | 0.594976 |
| 8 | 0.585934 |
| 9 | 0.584697 |
| 10 | 0.587384 |
| 12 | 0.595834 |
| 15 | 0.604601 |
| 20 | 0.608759 |
| 30 | 0.605210 |
| 50 | 0.593066 |
| 100 | 0.573261 |

Every box that survives the interval feasibility tests contributes to the upper bound until it is split. These checks certify the ten listed orders. A uniform threshold $s^2<0.62$ for all $n\ge7$ requires additional proof.

---

The following sections record upstream historical checks. The public paper uses [the full degree-eight certificate](../round12/PROOF.md) for order eight.

## 2. Upgraded Theorem R8-7 (Fixed): Complete $n = 8$ Degree-6 SOS Proof with Global Residual Certification (`PROOF` / `CERTIFIED`)

**Theorem R9-2 ($n = 8$ Certified Local Ball $0 < \|E\|_F \le 1/2$).** *For every $E \in T\mathcal{D}_8$ with $0 < \|E\|_F \le \frac{1}{2}$ (i.e., $\|E\|_F^2 \le 0.25$),*
$$\operatorname{per}(U_8 + E) - \operatorname{per}(U_8) \ge \left(10^{-5} - 6.36 \times 10^{-19}\right)\|E\|_F^2 > 0.$$

**Proof.**

1. **Rigorous Tail Bound:** By Carlen–Lieb–Loss (2006) Theorem 1.1, $\lvert Q_7(E)\rvert \le C_7 \|E\|_F^7$ and $\lvert Q_8(E)\rvert \le C_8 \|E\|_F^8$ with $C_8 = \frac{315}{131072}$ and $C_7 = \frac{8!}{8^{13/2}\sqrt{7}} < 0.0205536$, so on $\|E\|_F \le \frac{1}{2}$, $\lvert Q_7(E) + Q_8(E)\rvert \le \frac{218}{10000}\cdot \frac{1}{2} \|E\|_F^6$.
2. **Exact Invariant Dimension & Unisolvent Injectivity:** Pure-`Fraction` character theory (`data/s8_z2_rep_theory.json`) proves $\dim(\mathbb{R}[T\mathcal{D}_8]_d^{S_8\times \mathbb{Z}_2}) = (2, 4, 19, 60, 301)$ for $d = 2, 3, 4, 5, 6$. For each homogeneous degree $d \in \{2,\dots,6\}$, `code/certify_n8_deg6_exact.py` evaluates all basis invariants on exact integer matrices $E^{(a)} \in T\mathcal{D}_8(\mathbb{Z})$ via exact `__int128` C++ arithmetic (`code/n8_deg6_orbit.cpp`) and verifies $\det(V_d) \not\equiv 0 \pmod{2^{61}-1}$, proving injectivity on each homogeneous degree.
3. **Strict Positive Definiteness over $\mathbb{Q}$:** All 52 rational Gram blocks (36 $P_0$ + 16 $P_1$, 328 pivots, denominator $D = 10^{22}$) in `data/n8_deg6_selfcontained_cert_r050.json.gz` pass pure-`Fraction` $LDL^T$ with minimum pivot $+1.5000 \times 10^{-5} > 0$, so $\sigma_0(E) \ge 0$ and $\sigma_1(E) \ge 0$ everywhere on $T\mathcal{D}_8$.
4. **Global Residual Bound:** Let $\Delta(E) = \sum_{d=2}^6 \Delta_d(E) := \operatorname{per}_{\le 6}(U_8+E) - \operatorname{per}(U_8) - \frac{218}{20000}\|E\|_F^6 - 10^{-5}\|E\|_F^2 - \sigma_0(E) - (\frac{1}{4}-\|E\|_F^2)\sigma_1(E)$. Each normalized basis invariant $I_b^{(d)}(E) = \frac{1}{40320 \|c_{T_\lambda}\|_1^2}\sum_{g \in S_8} F_i(gE)F_j(gE)$ satisfies $\lvert I_b^{(d)}(E)\rvert \le M_b \|E\|_F^d$ with $M_b = 4$ ($i=j$) or $M_b = 8$ ($i<j$). Expressing $\Delta_d = \sum_{b=1}^{m_d} c_b^{(d)} I_b^{(d)}$ in 60-digit arithmetic with certified inverse error $\|I - W_d V_d\|_\infty \le 8.16 \times 10^{-57}$ gives $\lvert \Delta_d(E)\rvert \le B_d \|E\|_F^d$ with $\eta_{\text{global}} = \sum_{d=2}^6 B_d (1/2)^{d-2} \le 6.3565 \times 10^{-19}$. Hence on $0 < \|E\|_F \le 1/2$, $\operatorname{per}(U_8+E) - \operatorname{per}(U_8) \ge (10^{-5} - \eta_{\text{global}})\|E\|_F^2 > 0$. $\square$

---

## 3. Independent Audit Verification of $n = 6$ (Theorem R5-3 -> `Verified`)

- Full independent execution of `round5/verification/verify_round5.py` passed 6/6 zero-float checks in `432.37s`.
- Supplemental structural audit verified all 19 $P_0$ blocks have monomial degrees in $\{1, 2, 3\}$, all 14 $P_1$ blocks have monomial degrees in $\{1, 2\}$, all `sgn_t` $\in \{-1, +1\}$, and brute-force $6!$ permanent matches Ryser identically. (Documentation typo noted: actual certificate has 14 $P_1$ blocks / 33 total blocks, not 13 / 32.)
- Conclusion: **Minc's Conjecture 44 for $n = 6$ ($\operatorname{per}(A) \ge 53/3125$, equality iff $A = U_6$) is independently verified with zero logical gaps (`PROOF` / `CERTIFIED`, status `Verified`).**
