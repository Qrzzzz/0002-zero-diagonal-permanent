# Round 12 · Complete order-eight proof of Minc Conjecture 44

## Theorem

Let $A$ be a real $8\times8$ nonnegative matrix with zero diagonal and all row and column sums equal to one. Then
$
 \operatorname{per}(A)\ge \operatorname{per}(U_8)
 =\frac{14833}{5764801},\qquad U_8=(J-I)/7,
$
with equality exactly at $A=U_8$. The proof is computer-assisted. The [certificate](n8_degree8_certificate.json.gz) uses the full order-eight permanent and a rigorously bounded correction of rational Gram data.

## Domain of the certificate

Set $E=A-U_8$, $s^2=\|E\|_F^2$, and let $T$ be the space of real zero-diagonal $8\times 8$ matrices with zero row and column sums. For $E\in T$, write $r_i=\sum_j e_{ij}^2$ and $c_j=\sum_i e_{ij}^2$. The certificate covers
$
 s^2\le 59/100,\qquad -1/7\le e_{ij}\le1/3\quad(i\ne j),\qquad
 r_i,c_j\le1/9 .
$
For all integers $1\le k\le3$ and $0\le m\le3-k$, define the following polynomials:
$
\begin{aligned}
 L^{(1)}_{km}&=(s^2)^m\sum_{ij} (1/7+e_{ij})e_{ij}^{2k},\\
 L^{(2)}_{km}&=(s^2)^m\sum_{ij} (1/7+e_{ij})(1/3-e_{ij})e_{ij}^{2k},\\
 L^{(3)}_{km}&=\frac{(s^2)^m}{2}
    \left(\sum_i (1/9-r_i)r_i^k+\sum_j (1/9-c_j)c_j^k\right).
\end{aligned}
$
Their degrees are at most eight. All are invariant under simultaneous index permutations and transpose. They are nonnegative on the certificate domain.

The one-column capacity argument of [R10-2](../round10/PROOF.md#r10-2--shrinking-confinement-by-conditioning-independent-column-choices), with the column-variance estimate in [the strict interval verifier](../round9/verification/verify_r8_1_strict_interval.py), bounds the squared column distances from $U_8$ by $1/9$ whenever $\operatorname{per}(A)\le\operatorname{per}(U_8)$. To see the variance estimate used there, for each seven-coordinate column $a$ let $g(t)=(1-t)\log(1-t)$, with $g(1)=0$. Taylor's formula at $u=1/7$ gives
$
 \sum_i g(a_i)\ \ge\ 7g(u) + c_0\sum_i(a_i-u)^2,\qquad
 c_0=49\big(\log(7/6)-1/7\big).
$
Indeed, the quadratic coefficient of $g(t)$ relative to its tangent at $u$ is $\int_0^1(1-v)g''(u+v(t-u))\,dv$, minimized at $t=0$ because $g''(t)=1/(1-t)$ is increasing. The bound at $t=1$ follows by continuity. The one-column capacity bound compares $\sum_i g(a_i)$ to $\log(\operatorname{per}(U_8)/v_7)$; the verifier checks the resulting upper bound is strictly below $1/9$. Apply the same estimate to $A^T$ for the rows. By zero column sums and Cauchy–Schwarz on the six other off-diagonal entries, any coordinate obeys $|e_{ij}|^2\le(6/7)c_j<1/9$. Finally the [corrected two-column confinement](../round9/PROOF_FIXES.md#13-strict-interval-arithmetic-certification-certified), with the [strict rounding comparison of R10](../round10/REPRODUCE.md), gives $s^2<586214/10^6<59/100$ for the same matrices. Thus every potential competitor lies in the certificate domain.

## Gram form and polynomial identity

The certificate yields the identity on $T$
$
 \operatorname{per}(U_8+E)-\operatorname{per}(U_8)-10^{-6}s^2
     = \sigma_0(E)+(59/100-s^2)\sigma_1(E)+\sum_{\ell=1}^{18} \lambda_\ell L_\ell(E),
$
where $\lambda_\ell$ are the positive rationals in the file. Each $\sigma_i$ is a sum of positive semidefinite Gram forms. There are 42 blocks in $\sigma_0$ with feature degrees 1 through 4 and 36 blocks in $\sigma_1$ with degrees 1 through 3. The certificate stores a nearby rational matrix for each block. The verifier proves the existence of a correction that enforces the identity exactly and preserves positivity.

For one block the recorded data are a partition $\lambda$ of eight, a transpose sign $\tau=\pm1$, and a list of edge monomials $p_j$. Fill the Young diagram in row order. Form its row permutation subgroup and its column permutation subgroup, with trivial signs on the row subgroup and permutation signs on the column subgroup. Call the larger group $H_i$ and the other $H_o$. For $g\in S_8$, $F_j(g,E)$ is the signed sum over $h_o\in H_o,h_i\in H_i$ of $p_j(gh_oh_i E)+\tau p_j((gh_oh_i E)^T)$, where the action in the implementation evaluates an edge $(a,b)$ at $(g(a),g(b))$. The Gram block applied to these features is
$
 \frac1{40320}\sum_{g\in S_8} F(g,E)^{T} M F(g,E).
$
It is nonnegative for $M\succeq0$. The sum over $g$ is invariant under relabeling, and every feature within a block has the same transpose sign, so the product is invariant under transpose.

## Exact evaluations

The test vectors are 6,612 integer matrices in $T$ with every entry of magnitude at most 512. These vectors provide homogeneous evaluations through degree eight. The polynomial of degree $d$ is evaluated at the first $N_d$ vectors, where the invariant-space dimensions for degrees 2 through 8 are
$
 (N_2,\ldots,N_8)=(2,4,19,60,301,1325,6612).
$
The verifier recomputes these dimensions using the exact character average in [R9](../round9/verification/verify_n8_deg6_cert_pure_python.py). Degree zero is removed by subtracting $\operatorname{per}(U_8)$ and degree one vanishes because the off-diagonal cofactors at $U_8$ are identical.

The raw Gram evaluations are exact integers. Let $C_j$ be the vector of signed monomial sums over cosets of $H_i$. Its orbit vector is $M_o C_j$, where $M_o$ is the signed coset incidence operator summed over $H_o$. The optimized kernel evaluates $C_i^{T} (M_o^T M_o) C_j$. The exact limb-splitting kernel evaluates the dot product of the full orbit vectors independently and agreed on all 42 blocks at twelve nodes.

For these integer samples each inner monomial sum has absolute partial sums at most $2|H_i|512^4<2^{53}$, so its binary64 additions and multiplications are exact. Each row absolute sum of $M_o$ is at most $|H_o|$. The integer products forming $M_o^T M_o$ have absolute partial sums at most $40320|H_o|^2<2^{48}$. In the signed 128-bit Gram calculation the absolute sums are bounded by $40320(2|H_o||H_i|512^4)^2<2^{121}$. The row and column subgroups intersect trivially, giving $|H_o||H_i|\le40320$. Intermediate products in $(M_o^TM_o)C_j$ are also covered by $2\cdot40320^3\cdot512^4<2^{85}$. The option to evaluate the full orbit using signed base-$2^{18}$ limbs has exact digit dot products since $40320\cdot 2^{36}<2^{52}$.

The seven coefficients of the permanent are evaluated separately via the exact Gray-code Ryser kernel. It computes the degree-$d$ coefficient of $\operatorname{per}(J-I+tE)$, which is $7^{8-d}$ times the corresponding coefficient of $\operatorname{per}(U_8+tE)$. Its signed integer accumulation is bounded by $256(8+4096)^8<2^{105}$. The checker also compares against direct derangement enumeration at eight distinct nonzero $t$ values at each of three nodes. The Gram numerators use the common denominator $2^{96}$. The exact residual uses 256-bit accumulated products for raw orbit evaluations and arbitrary precision rational arithmetic for the remaining terms. The verifier bounds the product and summation widths before accumulation.

## Rigorous interpolation and positive correction

Form the affine evaluation system $Vx=b$ separately for the 6,934 even and 1,389 odd evaluation equations. Fix the localizer weights to their stored rational values. Divide each node's degree-$d$ equation by $\|E_a\|_F^d$ and a positive binary64 equilibration factor, viewed as an exact real scalar. A Gram block is rescaled by positive binary64 feature scales $b_i$, also treated as exact. Its variables are the diagonals and the off-diagonals of $\operatorname{diag}(b_i) M\operatorname{diag}(b_i)$, with each off-diagonal stored in a coordinate divided by the binary64 number $q=\mathrm{fl}(1/\sqrt2)$. This scaling is invertible.

Let $V_f$ be the matrix obtained from the exact integer Gram values by conversion and scaling. The checker proposes a binary64 right inverse $W$, then bounds $\rho=\|I-VW\|_\infty$ against one. Here $W$ is interpreted as the matrix of its exact binary64 entries. The Cholesky and BLAS solve are proposal steps. The check forms $V_fW$ and uses absolute row-sum bounds plus allowances for the input scaling and the matrix product.

The input scaling uses sign-magnitude conversion of a 128-bit integer, avoiding cancellation between its high and low words. It then uses square root, scalar products and divisions. With $u=2^{-53}$, the entrywise relative allowance $64u$ covers these operations, including forming degree powers by repeated multiplication and the off-diagonal multiplicity. Each Gram variable contributes at most once to a given row, so forming $V_f$ needs no potentially cancelling addition of distinct contributions to the same entry. Exact zero coefficients are preserved. Use the standard floating-point bound $\gamma_{2p}=2pu/(1-2pu)$ for a dot product of length $p$ performed with IEEE binary64 operations. All matrix dimensions are at most 60,000 and the executable checks finite entry magnitudes below $2^{150}$ and nonzero magnitudes at least $2^{-400}$. The feature and equilibration scales lie between $2^{-100}$ and $2^{100}$. The same exponent checks are applied before and after scaling the exact residual. Matrix and correction products therefore stay in the normal range: the exact operands have denominator exponents at most 452, and any product or partial-sum cancellation is a multiple of $2^{-904}$. Together with the norm reductions and diagonal subtraction, the verifier's allowance $2^{-34}$ bounds the respective relative errors. For the defect this gives an error of at most $2^{-34}\|V_f\|_\infty\|W\|_\infty$ beyond the inflated measured defect norm. The executable also includes an additive $2^{-800}$ slack in the scalar bounds. The same estimates apply to the rescaled exact residual and the matrix-vector correction. These bounds use ordinary correctly rounded binary64 arithmetic for the Python numerical library's matrix products; the exact integer orbit engine does not rely on an error model for its Gram sums.

Since $\rho<1$, the evaluation map has full row rank and hence is injective on the invariant polynomial space, whose dimension equals the number of rows. For the stored rational Gram candidate $x_0$, let $r=b-Vx_0$. An exact correction is $W(VW)^{-1}r$. Its maximum coordinate magnitude is bounded by
$
 \|Wr\|_\infty+\|W\|_\infty\frac{\rho}{1-\rho}\|r\|_\infty.
$
The verifier evaluates the unscaled residual exactly, converts it with the above error allowances, and checks this upper bound. A block of size $d$ loses at most $d$ times the coordinate bound in its smallest eigenvalue, because the reconstruction factor $q$ is at most one. To verify positivity after this loss, the checker subtracts a slightly larger dyadic multiple of the identity from each scaled rational block, then uses a proposed rational triangular congruence and **integer strict diagonal dominance**. The triangular structure and nonzero diagonal are checked, so the congruence is invertible. All verification inequalities have ample strict slack.

This proves the identity and gives $\operatorname{per}(A)-\operatorname{per}(U_8)\ge10^{-6}s^2$ on the certificate domain. A matrix with $\operatorname{per}(A)\le\operatorname{per}(U_8)$ belongs to that domain, so it must have $s=0$. The inequality and equality statement follow. See [the reproduction record](REPRODUCE.md) for the certificate checksum, runtime and independent-node replay.
