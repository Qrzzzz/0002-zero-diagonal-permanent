# Rigorous Proofs and Certified Theorems — Round 7 (Minc's Conjecture 44)

> Complete computer-assisted proof for order seven. The [paper](../paper/minc44_n7_n8.pdf) gives the full closure argument, and its appendix gives the public C++/Python replay. The Gram certificate is the original Round 6 archive.

---

## 1. Repaired & Verified Proof of Minc's Conjecture 44 for $n = 7$ (`PROOF` / `CERTIFIED` — **Verified**)

### 1.1 Theorem R7-1: Corrected Exact 1D Simplex Outer Confinement for $n = 7$ (`PROOF`)

**Theorem R7-1.** For every $A \in \mathcal{D}_7$ satisfying $\operatorname{per}(A) \le \operatorname{per}(U_7) = \frac{103}{15552}$,
$$
\|A - U_7\|_F^2 < \frac{3851631}{5000000} = 0.7703262 < \frac{484}{625} = \left(\frac{22}{25}\right)^2 = 0.7744, \qquad \max_{i,j} a_{ij} < \frac{453047}{1000000} = 0.453047.
$$
The strict inner/outer overlap margin is exactly $\frac{484}{625} - \frac{3851631}{5000000} = \frac{20369}{5000000} = +0.0040738 > 0$.

*Proof (correcting the Round 6 prose erratum that mislabeled the active branch as $p = 5$ instead of $p = 3$).*
Fix a column, with entries $x_r$ including its zero diagonal entry, and let $L_r(y)$ denote row $r$'s linear form in the remaining six variables. The derivative of the product of the seven row forms in the chosen variable, evaluated with that variable set to zero, is the stable homogeneous polynomial $q(y)=\sum_i x_i\prod_{r\ne i}L_r(y)$ of degree six. Its squarefree coefficient is $\operatorname{per}(A)$. Weighted AM–GM with weights $x_i$ gives $q(y)\ge\prod_r L_r(y)^{1-x_r}$ for $y>0$. For $x_r<1$, applying weighted AM–GM again with weights $a_{rj}/(1-x_r)$ over the remaining columns gives
$$
L_r(y)^{1-x_r}\ge(1-x_r)^{1-x_r}\prod_{j}y_j^{a_{rj}}.
$$
Rows with $x_r=1$ contribute the multiplicative identity. The remaining column sums are one, so $\operatorname{Cap}(q)=\inf_{y>0}q(y)/\prod_j y_j\ge \exp(F(x))$, where $F(x)=\sum_r g(x_r)$ and $g(t)=(1-t)\ln(1-t)$ with $g(1)=0$. The diagonal zero contributes zero to $F$. Gurvits's inequality ([Theorem 1.1](https://arxiv.org/abs/0711.3496)) gives $\operatorname{per}(A)\ge(6!/6^6)\exp(F(x))$. Thus $F(x)\le F_{\rm thresh}:=\ln(103/240)$ on each column's off-diagonal simplex $\Delta_5$. Set $v_0=550233/5000000$ and $c=1/6+v_0=4150699/15000000$.

- **LICQ and degenerate boundary cases:** Since $c < 1$, no coordinate equals $1$. Since $1/c \approx 3.613849 \notin \mathbb{Z}$, no uniform-support vector $(0^k, \frac{1}{q}, \dots, \frac{1}{q})$ ($q \in \{1,\dots,6\}$) satisfies $\sum x_r^2 = c$. Hence every feasible point on $\{x \in \Delta_5 : \sum x_r^2 = c\}$ has at least two distinct positive coordinates, so the active constraint gradients ($\mathbf{1}$, $2x$, and active $-e_r$) are linearly independent (LICQ holds everywhere).
- **Two-value boundary lemma:** A minimum exists by compactness. On its positive support, stationarity gives $h(x_r)=0$ with $h(t)=g'(t)-\lambda-2\mu t$. Since $h''(t)=g'''(t)=(1-t)^{-2}>0$, $h$ has at most two zeros. There are two by the LICQ argument. If two coordinates take the smaller root $a<b$, let $v$ be $+1,-1$ on those coordinates and zero elsewhere. Then $\sum v_r=0$ and $\sum x_r v_r=a-a=0$. On the relative interior of the support the equality constraints define a smooth manifold by LICQ, so the second-order necessary condition requires $v^T\nabla^2\mathcal L(x^*)v\ge0$. Strict convexity gives $h'(a)<(h(b)-h(a))/(b-a)=0$, whereas that second variation is $2h'(a)$. Hence $x^*=(0^k,a,b^p)$ up to permutation, with $p=5-k$, $0<a<b$, $a+pb=1$ and $a^2+pb^2=c$. Solving gives $b=(p+\sqrt{\Delta_p})/[p(p+1)]$ and $a=1-pb$, where $\Delta_p=p(p+1)c-p$ must belong to $[0,1]$.
- **Exact branch enumeration (replayed in pure Python `Fraction`):**
  - $k = 0, p = 5$: $\Delta_5 = 1650699/500000 = +3.301398 > 1 \implies a < 0$ (infeasible).
  - $k = 1, p = 4$: $\Delta_4 = 1150699/750000 = +1.534265 > 1 \implies a < 0$ (infeasible).
  - **$k = 2, p = 3$**: $\Delta_3 = 400699/1250000 = +0.3205592 \in (0, 1)$ (**unique feasible branch**, $a \approx 0.108455$, $b \approx 0.297182$).
  - $k = 3, p = 2$: $\Delta_2 = -849301/2500000 = -0.339720 < 0$ (infeasible).
  - $k = 4, p = 1$: $\Delta_1 = -3349301/7500000 = -0.446573 < 0$ (infeasible).
- On the unique feasible branch $k = 2, p = 3$, bracketing $\sqrt{\Delta_3}$ to width $10^{-12}$ and evaluating 45th-order exact rational Taylor lower bounds on $g(t)$ against the 50th-order rational upper bound on $\ln(1 - \frac{137}{240})$ in pure `Fraction` arithmetic yields $F_{\mathrm{lb}} = -0.845909903072 > \mathrm{rhs}_{\mathrm{upper}} = -0.845909935112$ (margin $+3.204 \times 10^{-8} > 0$). Here $\sqrt{\Delta_3}$ lies between $566179476844/10^{12}$ and $566179476845/10^{12}$ by squaring. The bound uses $\log(1-t)=-\sum_{j=1}^L t^j/j-R_L(t)$ with $0\le R_L(t)\le t^{L+1}/((L+1)(1-t))$. The intervals for $a,b$ lie below $0.3$, where $g'<0$, so the upper endpoints give lower bounds on $g$.

The center $x_0=(1/6,\ldots,1/6)$ has $F(x_0)=\ln((5/6)^5)<F_{\rm thresh}$ and $\|x_0\|_2^2=1/6<c$. If a column $x$ had $\|x\|_2^2\ge c$, convexity of $F$ would give $F((1-t)x_0+tx)\le F_{\rm thresh}$ for $0\le t\le1$. Continuity of the squared norm gives a $t^*\in(0,1]$ with squared norm $c$. This contradicts the strict minimum bound on that level set. Thus every column has variance $\sum_r (x_r-1/6)^2< v_0$, and summing over the seven columns gives $\|A-U_7\|_F^2<7v_0=3851631/5000000$.

For the entry bound, Jensen's inequality gives $F(x)\ge g(M)+5g((1-M)/5)$ for any entry $M$. This last expression is increasing for $M\ge1/6$. At $M=453047/10^6$ the same 45-term rational lower bound strictly exceeds the 50-term upper bound for $F_{\rm thresh}$. Hence $M<453047/10^6$. $\square$

### 1.2 Theorem R7-2: Repaired Zero-Float-Trust Inner-Ball Certification for $n = 7$ (`PROOF` / `CERTIFIED`)

Using the **untouched** Round 6 certificate `round6/data/n7_deg8_exact_cert.json.gz` (git blob SHA `c9c2ed606672232ba260654b70d3815202ca9dff`, 291.3 KB, 56 integer blocks, 1,256 pivots, $D = 2^{90}$, $r_0 = \frac{22}{25}$, $\varepsilon = \frac{1}{10000}$), `verification/verify_round7_n7.py` + `exact_orbit_n7_int128_v2.cpp` (compiled with `g++ -O3 -frounding-math -fopenmp -shared -fPIC`, `#pragma STDC FENV_ACCESS ON`, zero `-ffast-math`) repairs every Round 6 verification gap:
1. **Zero signed-shift UB & zero signed `i128` cancellation:** All `(lo, hi)` reconstructions use unsigned shifts (`make_i128` / `split_i128`). `i128_buf_to_strict_interval` decomposes signed `__int128_t` into exact unsigned sign-magnitude `(u_hi, u_lo)` (same sign, zero cancellation even for `-1000` or `-(2^64-1)`) and computes rigorous `[V_lo, V_hi]` via separate `[[gnu::noinline]]` `FE_DOWNWARD` and `FE_UPWARD` passes. Verified on 252/252 edge cases (`test_strict_interval.py`) and **618,026 / 618,026** live orbit entries (0 failures).
2. **Strict positive definiteness (Part 2A):** Integer Bareiss–Sylvester and integer congruent Gershgorin both pass all 56 blocks / 1,256 pivots (`min margin = 1.00000000`, 1.14 s in the Windows replay).
3. **100% Exact `Fraction` Final Residual Bound (Part 2B):** On 3,683 brand-new exact integer points (`seed = 20260707`, $\max |\tilde{E}_{rs}| = 156$), all ad-hoc `(1 + 1e-12)` multipliers are eliminated; the final bound
$$
\delta := \sum_{d=2}^8 n_d \cdot \frac{\operatorname{Fraction}(w_{\infty,d}^{\mathrm{hi}})}{1 - \operatorname{Fraction}(\rho_d^{\mathrm{hi}})} \cdot \|r_d\|_\infty^{\mathrm{exact}} \cdot \left(\frac{22}{25}\right)^{d-2}
$$
is evaluated in **100% exact Python `Fraction` arithmetic**, yielding $\rho_d^{\mathrm{hi}} \le 1.654 \times 10^{-6} < 1$ for all $d = 2\dots 8$ and
$$
\delta = 7.709273 \times 10^{-8} < \frac{1}{10000} = \varepsilon \qquad (\text{safety factor } 1{,}297.1\times).
$$
The strict overlap in Theorem R7-1 puts every competitor in the domain of Theorem R7-2. Strict positivity for $E\ne0$ gives global minimality and uniqueness at $U_7$. $\square$

---

## 2. Supplementary Round 7 results

These results are outside the paper's order-seven and order-eight proof paths.

### 2.1 Theorem R7-3: Exact $Q_3(E)$ for All $n \ge 4$ and Uniform Positivity $Q_2 + Q_3 > 0$ for All $n \ge 8$ (`PROOF`)
Let $d_k := !(n-k)$ (with $!m = 0$ for $m < 0$).
1. **Exact $Q_3(E)$ for all $n \ge 4$:** By complete classification of all 5 directed 3-edge matching graph types ($C_3$, $C_2+P_1$, $P_3$, $P_2+P_1$, $3P_1$) and zero-row/column-sum reduction on $T_n$,
$$
(n-1)^{n-3} Q_3(E) = -\frac{d_6}{3}\operatorname{tr}(E^3) - (d_4+2d_5+d_6)\operatorname{tr}(E^2 E^T) + \frac{2(d_3+3d_4+3d_5+d_6)}{3}\sum_{i,j} E_{ij}^3 + 2(d_5+d_6)\sum_{i,j} E_{ij}^2 E_{ji}
$$
holds identically for all $n \ge 4$ (verified symbolically and via exact Ryser expansion for $n = 4\dots 8$; no factor-of-2 error in $Q_2(E) = \frac{1}{2}(\lambda_{\mathrm{sym}}\|E_{\mathrm{sym}}\|_F^2 + \lambda_{\mathrm{skew}}\|E_{\mathrm{skew}}\|_F^2)$).
2. **Improved threshold $n_0 = 8$ with uniform margin:** Because $2(d_5+d_6) > 0$ and $E_{ji} \ge -\frac{1}{n-1}$ on $\mathcal{D}_n - U_n$, we have $\sum_{i \ne j} E_{ij}^2 E_{ji} \ge -\frac{1}{n-1}\|E\|_F^2$. Using the $E = S + A$ decomposition yields a uniform margin $\frac{Q_2(E)+Q_3(E)}{\operatorname{per}(U_n)\|E\|_F^2} \ge \alpha_n > 0$ for $E\in\mathcal D_n-U_n$ with $0<\|E\|_F\le1$ for **all $n \ge 8$**: $\alpha_8 = +0.089744$, $\alpha_9 = +0.176744$, $\alpha_{10} = +0.243887$, and $\alpha_n \ge 0.496\frac{n-1}{n} - \frac{2.349}{n-3} > 0$ for all $n \ge 11$. $\square$

### 2.2 Theorem R7-4: High-Order Binomial Hierarchy, $Q_4^{(0)}$ Decay, Friedgut Bound, and Effective Local Ball (`PROOF`)
1. Writing $N(n-k, r) = \sum_{j=0}^r \binom{r}{j}!(n-k-j)$, the $\Theta(1)$ leading part of $Q_k(E)/\operatorname{per}(U_n)$ is $Q_k^{(0)}(E) = \frac{1}{(n-k)!}[t^k]\operatorname{per}(J_n + t E)$. For $k = 4$:
$$
Q_4^{(0)}(E) = \frac{1}{8}\|E\|_F^4 + \frac{1}{4}\operatorname{tr}\!\big((EE^T)^2\big) - \frac{3}{4}\sum_{i=1}^n r_i^2 - \frac{3}{4}\sum_{j=1}^n c_j^2 + \frac{3}{2}\sum_{i,j} E_{ij}^4, \qquad r_i = \sum_j E_{ij}^2,\ c_j = \sum_i E_{ij}^2.
$$
2. On the Round 5 region ($\max E_{ij} \le n^{-1/2}$), $r_i, c_j \le n^{-1/2} + (n-1)^{-1}$, giving $Q_4^{(0)}(E) \ge -\frac{3}{2}\!\left(\frac{1}{\sqrt{n}} + \frac{1}{n-1}\right)\|E\|_F^2$.
3. By Friedgut's generalized Hölder inequality on bipartite multigraphs of minimum degree $\ge 2$, $|Q_k^{(0)}(E)| \le \frac{(!k)^2}{k!}\|E\|_F^k$ for all $k \ge 2$ and all $E \in T_n$.
4. **Effective All-$n$ Local Ball Theorem:** For every $n \ge 8$ and every $E \in \mathcal{D}_n - U_n$ with $0 < \|E\|_F \le \frac{0.68}{n^2}$, $\operatorname{per}(U_n + E) > \operatorname{per}(U_n)$. $\square$

### 2.3 Theorem R7-5: $k=1$ asymptotics and the R9 unordered-pair repair
1. The exact $k=1$ simplex bound satisfies $s_{\rm exact}^2(n)=1-4/[3(n-1)]+O((n-1)^{-2})$.
2. For two columns $u,v$, let $S_{ij}=u_i v_j+v_i u_j$ for $i<j$. The repaired argument uses any symmetric nonnegative zero-diagonal $Q$ with row sums $u+v$ and support in $S$. The weights $Q_{ij}$ for $i<j$ sum to one and give a weighted AM–GM bound directly on the polynomial obtained by removing the two column variables. See [R9, §1.2](../round9/PROOF_FIXES.md#12-rigorous-repair-direct-unordered-pair-capacity-lower-bound-proof) for the capacity inequality and §1.3 for the ten discrete interval checks in this repository.

---

## 3. Theorem R7-6: Certified Pure-`Fraction` Outer Confinement for $n = 8$ (`PROOF`)

**Theorem R7-6.** For $n = 8$, $!8 = 14833$, $\operatorname{per}(U_8) = \frac{14833}{5764801} = \frac{2119}{823543}$, $\dim(T_8) = 41 = 20_{\mathrm{sym}} \oplus 21_{\mathrm{skew}}$, and exact Hessian eigenvalues $\lambda_{\mathrm{sym}}(8) = \frac{53}{16807}$, $\lambda_{\mathrm{skew}}(8) = \frac{353}{117649}$. For every $A \in \mathcal{D}_8$ with $\operatorname{per}(A) \le \operatorname{per}(U_8)$, pure Python `Fraction` certification across all 6 simplex branches ($k = 0\dots 5$; unique feasible branch **$k = 2, p = 4$**, verified in both Python and Lean 4 `MincConjecture44.lean`) proves
$$
\|A - U_8\|_F^2 \le \frac{10121963}{12500000} = 0.80975704 \quad (r \le 0.8998650121 < 0.90), \qquad \max_{i,j} a_{ij} \le \frac{421118953}{1000000000} \le \frac{1053}{2500}.
$$
$\square$
