# Round 10 · A constant local radius and a large-order theorem

Set $J_0=J_n/n$, $U=(J_n-I_n)/(n-1)$, $\mathcal V_n=\{B\in\mathbb R^{n\times n}:B\mathbf1=B^T\mathbf1=0\}$, and $v_n=n!/n^n$. Norms on matrices are Frobenius unless marked $\mathrm{op}$. The feasible matrices $A\in\mathcal D_n$ have nonnegative entries, unit row and column sums, and zero diagonal. Write $s=\|A-U\|_F$.

## R10-1 · A dimension-independent Hessian bound

**Theorem.** On $\mathcal V_n$, for every $n\ge2$, every $B$ with $\|B\|_F\le r=1/400$, and every $H\in\mathcal V_n$,
$$
D^2\left(\frac{\operatorname{per}(J_0+B)}{v_n}\right)[H,H]\ \ge\ \frac34\|H\|_F^2.
$$
In particular, if $1/\sqrt{n-1}\le 1/2000$, every $A\in\mathcal D_n$ with $0<s\le1/500$ satisfies
$\operatorname{per}(A)-\operatorname{per}(U)\ge (3/8)v_n s^2>0$.

### A uniform bound on sums of subpermanents

For a matrix $B$, let $\sigma_k(B)$ be the sum of the permanents of all $k$-row, $k$-column submatrices, counted once each. Put $\rho=1/32$. We first prove that for a real symmetric positive semidefinite matrix $S$ satisfying $S\mathbf1=0$ and $\|S\|_F\le\rho$,
$$
\sum_{k=2}^n\sigma_k(S)\ \le\ 80\|S\|_F^2,\qquad \sigma_k(S)\ge0. \tag{1}
$$
Take independent $X,Y\sim N(0,S)$, set $Z=(X+iY)/\sqrt2$, and let $e_k$ denote the $k$-th elementary symmetric polynomial. Circular symmetry and the complex Gaussian pairing formula give
$$
\mathbb E\left|\prod_i(1+Z_i)\right|^2
=\sum_{k=0}^n\mathbb E|e_k(Z)|^2=\sum_{k=0}^n\sigma_k(S).
$$
The pairing formula follows by taking the coefficient of squarefree monomials in the Gaussian generating function $\mathbb E\exp(t^TZ+\bar Z^Tu)=\exp(t^TSu)$. Here $\sigma_0=1$, $\sigma_1=0$, and $\sum_iZ_i=0$ almost surely. Define
$g(z)=(1+z)\exp(-z+z^2/2)$. Removing the factor $\exp(-\Re\sum_iZ_i^2)$ by Gaussian integration gives
$$
\mathbb E\left|\prod_i(1+Z_i)\right|^2
 = \det(I-S^2)^{-1/2}\ \mathbb E_\star\prod_i |g(Z_i)|^2.
$$
Under the new probability law, $X,Y$ remain independent with covariances $S_+=S(I+S)^{-1}$, $S_-=S(I-S)^{-1}$, respectively. These formulas hold for singular $S$ by integrating in an eigenbasis and leaving the zero modes fixed. The log determinant factor is at most $\|S\|_F^2/[2(1-\rho^2)]$.

For $d_i=S_{ii}>0$, use $c_i=d_i/(2\rho)$ and write the standardized real and imaginary parts under the new law as $L_i G$ for a standard Gaussian $G\in\mathbb R^{2n}$. The two rows of $L_i$ are orthonormal since the real and imaginary parts use disjoint blocks. Both $S_\pm\succeq S/(1+\rho)$ and $\|S_\pm\|_{\mathrm{op}}\le \rho/(1-\rho)$. Consequently, on each block,
$$
\left\|\sum_i c_i L_i^T L_i\right\|_{\mathrm{op}}
 \le \frac{1+\rho}{2(1-\rho)}<1.
$$
Indeed the block has the form $S_\pm^{1/2}\operatorname{diag}(c_i/(S_\pm)_{ii})S_\pm^{1/2}$, with zero coordinates omitted. A zero $d_i$ gives $Z_i=0$ and a factor of one. The Gaussian Brascamp–Lieb inequality now yields
$$
\mathbb E_\star\prod_i |g(Z_i)|^2
  \le \prod_{i:d_i>0} \big(\mathbb E_\star |g(Z_i)|^{2/c_i}\big)^{c_i}. \tag{2}
$$
For completeness, the Gaussian inequality used here holds for $L_iL_i^T=I$ and $\sum_i c_i L_i^TL_i\preceq I$. Apply the Ornstein–Uhlenbeck semigroup to each nonnegative factor $f_i$ in $\mathbb E\prod_i f_i(L_iG)^{c_i}$. For bounded smooth factors bounded away from zero, the derivative of this expression is the expectation of the product times $\sum_i c_i\|v_i\|^2-\|\sum_i c_i L_i^T v_i\|^2$, with $v_i=\nabla\log(T_tf_i)(L_iG)$. This follows from the diffusion chain rule and Gaussian integration by parts. The displayed operator condition makes the derivative nonnegative. The limit at infinite time is $\prod_i(\mathbb E f_i)^{c_i}$. Smoothing and truncation give the same inequality for nonnegative factors with finite expectations, as used in (2).

To bound the scalar moments, put $q=|z|$ and
$$
H_0(z)=\min\left(2q^2,\ \tfrac23\Re z^3+10q^4\right).
$$
Then $\log|g(z)|^2\le H_0(z)$, with the logarithm interpreted as $-\infty$ at $-1$. The quadratic bound follows from $\log|1+z|^2\le2\Re z+q^2$. For $q\le1/2$, expand $\log(1+z)$ and bound its degree-four-and-higher remainder in twice its real part by $q^4$. For $q\ge1/2$, $10q^2-2q/3\ge2$, so the quadratic bound suffices. Also $|H_0|\le6q^3$. For $q\le1/2$, use $10q\le5$ on the second branch and the fact that the first branch is nonnegative. For $q\ge1/2$, the upper bound is $2q^2\le4q^3$ and the lower bound is $-2q^3/3$.

Under the tilted law, $Z_i$ is centrally symmetric and $|Z_i|^2$ is bounded on a coupling by $d_i W/(1-\rho)$ with $W$ exponentially distributed with mean one. This follows by writing its real and imaginary parts as scaled independent standard normals and taking $W$ to be half the sum of their squares. Consequently
$\mathbb E_\star H_0(Z_i)\le 20d_i^2/(1-\rho)^2$. Applying $e^u\le1+u+(u^2/2)e^{\max(u,0)}$ and $\log x\le x-1$ gives
$$
 c_i\log\mathbb E_\star |g(Z_i)|^{2/c_i}
 \le \left[\frac{20}{(1-\rho)^2}
 +\frac{216\rho}{(1-\rho)^3(1-4\rho/(1-\rho))^4}\right]d_i^2.
$$
In the second term use $\mathbb E[W^3e^{aW}]=6/(1-a)^4$ at $a=4\rho/(1-\rho)<1$. Summing over $i$ and adding the determinant term gives $\log \sum_{k=0}^n\sigma_k(S)\le40\|S\|_F^2$. The constant is checked with exact fractions in the [audit](verify.py). Since $40\rho^2<1/2$ and $e^t-1\le2t$ for $0\le t\le1/2$, (1) follows.

For general real $B\in\mathcal V_n$, use a singular-value factorization $B=L R^T$ with equal square roots of the singular values in $L,R$. With a common standard circular complex Gaussian vector $G$, the same pairing formula gives
$$
\sigma_k(B)=\mathbb E[e_k(LG)\overline{e_k(RG)}].
$$
The covariance matrices $LL^T$ and $RR^T$ both annihilate $\mathbf1$ and have Frobenius norm $\|B\|_F$. Cauchy–Schwarz and (1), followed by scaling, show for every $k\ge2$ that
$$
|\sigma_k(B)|\le 80\rho^{2-k}\|B\|_F^k. \tag{3}
$$
This includes $B=0$ by homogeneity.

### Hessian and uniqueness

Expanding around $J_0$ gives
$$
\frac{\operatorname{per}(J_0+B)}{v_n}
=1+\sum_{k=2}^n P_k(B),\qquad
P_k(B)=\frac{n^k}{(n)_k}\sigma_k(B),\qquad
P_2(B)=\frac{n}{2(n-1)}\|B\|_F^2.
$$
In the quadratic identity, the sum of $b_{ij}b_{i'j'}$ over distinct rows and columns is $\|B\|_F^2$ by inclusion–exclusion and the zero sums. This ordered sum counts each two-row, two-column subpermanent twice. Also $n^k/(n)_k\le k^k/k!\le e^k<3^k$. The first inequality follows by comparing the factors $1-j/n$ and $1-j/k$, and the second from $\log k!\ge\int_1^k\log x\,dx$.

For a homogeneous polynomial $P_k$ the real polarization identity bounds its symmetric $k$-linear form on unit inputs by $k^k/k!$ times $\sup_{\|B\|=1}|P_k(B)|$. Indeed, each of its $2^k$ polarization evaluations is at a sum of $k$ signed unit vectors, and the denominator is $2^k k!$.

For the low degrees we also use the direct bound
$$
|\sigma_k(B)|\le\frac{D_k^2}{k!}\|B\|_F^k,\qquad
\sigma_3(B)=\tfrac23\sum_{i,j}b_{ij}^3.
$$
To see this, express $k!\sigma_k$ as the sum of $\prod_{\ell=1}^k b_{i_\ell j_\ell}$ over ordered tuples with distinct rows and distinct columns. Expand both distinctness conditions by partition-lattice inclusion–exclusion. The coefficient of a partition $\pi$ is $\prod_{V\in\pi}(-1)^{|V|-1}(|V|-1)!$, as follows by expanding the sum over permutations by their cycle partitions. In each term, a singleton block on either side makes the sum zero by the corresponding zero-sum condition. For the other terms take absolute values and sum each free row index using Hölder over its $d\ge2$ factors. Replacing each $\ell_d$ norm by the $\ell_2$ norm leaves one column norm $\|B_{:,j}\|_2$ per incident factor. Summing over each free column index of degree $d'\ge2$ is bounded by $\|B\|_F^{d'}$. This gives $\|B\|_F^k$ per term. The sum of absolute coefficients on each side is $D_k$, because the block sizes and the factors $(|V|-1)!$ count all permutations with no singletons. For $k=3$ only the single three-element block survives on either side, with coefficient $2$ on each side.

The cubic Hessian has magnitude at most $18r\|H\|_F^2$, using $4n^3/(n)_3\le18$ when $n\ge3$. Combine the low-degree bound and polarization for $4\le k\le70$, and use (3) with $k^k/k!<3^k$ for higher degrees. The total Hessian loss, divided by $\|H\|_F^2$ for $H\ne0$, is at most
$$
18r + \sum_{k=4}^{70} k(k-1)
    \left(\frac{k^k}{k!}\right)^2 \frac{D_k^2}{k!}\,r^{k-2}
 + 6480\sum_{k=71}^{\infty} k(k-1)(9r/\rho)^{k-2}
< \tfrac14 .
$$
The last inequality is an exact scalar comparison. For the infinite sum put $a=69$, $x=9r/\rho=18/25$, and evaluate it after the factor $6480$ as $x^a[(a+1)(a+2)/(1-x)+(2a+3)x/(1-x)^2+x(1+x)/(1-x)^3]$. The [audit](verify.py) checks this rational inequality. Degrees above the polynomial's degree only add nonnegative upper bounds.

The quadratic Hessian contributes $n/(n-1)$ times $\|H\|_F^2$. Finally $\|U-J_0\|_F^2=1/(n-1)$. The off-diagonal derivatives of $\operatorname{per}$ at $U$ are equal by simultaneous permutation symmetry, so the first derivative vanishes in every zero-diagonal direction in $\mathcal V_n$. Integrating twice along the segment from $U$ to $A$ proves the stated margin.

## R10-2 · Shrinking confinement by conditioning independent column choices

**Theorem.** If $\operatorname{per}(A)\le\operatorname{per}(U)$, $k\ge1$, and $n\ge(100k)^2$, then
$$
s^2\le\frac4k+\frac{2(k+2)}n+\frac{120 k^2}{\sqrt n}. \tag{4}
$$
In particular $s^2=O(n^{-1/6})$ by taking $k=\lfloor n^{1/6}\rfloor$ for sufficiently large $n$. For fixed $k$, the same calculation with the leading term of $\log(\operatorname{per}(U)/v_n)$ gives $s^2\le 1/k+O_k(n^{-1/2})$.

### A small column norm for competitors

Let $p_A(x)=\prod_i\sum_j a_{ij}x_j$, and for $T$ a set of $k<n$ columns let $q_T$ be the polynomial obtained by differentiating once in each $x_j$ for $j\in T$, then setting those variables to zero. It is homogeneous of degree $n-k$ in $n-k$ variables, has nonnegative coefficients, and is stable by differentiation and specialization of the stable product $p_A$. The coefficient of the product of the remaining variables is $\operatorname{per}(A)>0$ by van der Waerden, so $q_T$ is nonzero. Here stability can use the open right half-plane by homogeneity. Gurvits's bound in this setting is $\operatorname{per}(A)\ge v_{n-k}\operatorname{Cap}(q_T)$, where capacity is the infimum of $q_T(x)/\prod_{\ell\notin T}x_\ell$ over strictly positive remaining variables.

For $T=\{j\}$, weighted AM–GM with weights $a_{ij}$, then AM–GM in each remaining row form, gives
$$
\log\operatorname{per}(A)\ge\log v_{n-1}+\sum_i g_0(a_{ij})
\ge\log v_{n-1}-1+\tfrac12\|A_{:,j}\|_2^2,\qquad
g_0(t)=(1-t)\log(1-t).
$$
The last step follows from $g_0(t)\ge-t+t^2/2$ on $[0,1]$, including the endpoint by continuity. The AM–GM step is also the $k=1$ case of the derivation below with the original column law. Since $v_n/v_{n-1}=(1-1/n)^{n-1}$, $\log v_n-\log v_{n-1}+1\le 1/n$. Also, for $n\ge4$,
$$
\log(\operatorname{per}(U)/v_n)
=\log(D_n/n!)+n\log(n/(n-1))
\le\frac{1}{n-1}+\frac{3}{(n+1)!}\le\frac2n,
$$
by the alternating series for $e^{-1}$, $e<3$ and $\log(1+x)\le x$. Thus each column $a_j$ satisfies $\|a_j\|_2^2\le6/n$ for a competitor. In particular, $a_{ij}\le3/\sqrt n$ and $\langle a_j,a_\ell\rangle\le6/n$.

### Exact marginals after conditioning

Fix $T$ with $|T|=k$ and put $t=k/\sqrt n\le1/100$, $\theta=1+24t$. Consider the product of column simplices cut out by $0\le b_{ij}\le\theta a_{ij}$, $j\in T$. Independently sample a row $I_j$ from each $b_j$. For $j\in T$ let $Z_j$ be the probability that the other $k-1$ choices are distinct, and $z_j(i)$ the probability that they are distinct and avoid $i$. A collision union bound gives $Z_j\ge1-7t^2>1/2$. Another union bound gives
$$
 z_j(i)/Z_j\ \ge\ 1-2(k-1)\theta\frac{3}{\sqrt n}\ \ge\ 1-9t>0 .
$$
The map
$$
b\ \longmapsto\ \left(\frac{a_{ij}/z_j(i)}{\sum_h a_{hj}/z_j(h)}\right)_{i,j\in T}
$$
is continuous on the compact convex product (the row index $i$ runs over all $n$ rows). It sends each coordinate into the required box because $z_j(h)\le Z_j$ and $(1-9t)^{-1}\le 1+24t$. Brouwer's fixed-point theorem provides $b$ in the box. Let $Q$ be the law of the independent choices from this $b$ conditioned on all choices being distinct, and $Z$ the probability of this event. The marginal in column $j$ is $b_{ij}z_j(i)/Z=a_{ij}$ by the fixed-point equations. The support is inside the support of the product of the $a_j$.

Write $S_T=\sum_{j<\ell,\ j,\ell\in T}\langle a_j,a_\ell\rangle$. The collision union bound gives $1-Z\le\theta^2 S_T\le 7t^2$. If $P=\bigotimes_{j\in T}a_j$ is the original product law, the relative entropy is
$$
D(Q\|P)=-\log Z-\sum_{j\in T}D(a_j\|b_j)
 \le -\log Z\le \frac{\theta^2}{1-7t^2}S_T\le (1+60t)S_T. \tag{5}
$$
The equality uses the exact conditioned marginals. All $b_{ij}$ are positive on the support of $a_{ij}$ by the fixed-point formula. The last inequality follows by multiplying by $1-7t^2>0$ and using $0\le t\le1/100$.

### Capacity, averaging, and global consequence

Put $s_i=\sum_{j\in T}a_{ij}$ and $L_i(x)=\sum_{\ell\notin T}a_{i\ell}x_\ell$. The differentiated polynomial sums the product weights of injective tuples times $\prod_{i\notin I(T)}L_i(x)$. Applying weighted AM–GM with $Q$ gives
$$
q_T(x)\ \ge\ e^{-D(Q\|P)}\prod_i L_i(x)^{1-s_i}.
$$
Indeed row $i$ is used with probability $s_i$, by injection and its exact marginals. Taking the weighted AM–GM with weights $a_{i\ell}/(1-s_i)$ in each $L_i$ with $s_i<1$ gives the scalar $\exp(\sum_i g_0(s_i))$ and powers of $x_\ell$ summing to one in each column. Rows with $s_i=1$ are omitted. Gurvits and (5) yield
$$
\log\operatorname{per}(A)\ \ge\ \log v_{n-k}-k
+\tfrac12\sum_{j\in T}\|a_j\|_2^2-60tS_T.
$$
In this inequality the pair terms cancel between $\sum_i s_i^2/2$ and the leading $S_T$ in (5). When $T$ is uniform among $k$-subsets, $\mathbb E S_T=k(k-1)(n-\|A\|_F^2)/(2n(n-1))\le k^2/n$. The averaged column term is $k\|A\|_F^2/(2n)$, with $\|A\|_F^2=1+1/(n-1)+s^2$. The zero diagonal and $\sum_{ij}(A-U)_{ij}=0$ give the latter identity.

For $m=n-k+1,\ldots,n$, $1+\log(v_m/v_{m-1})\le 1/(2m)+1/(2m^2)$ by $\log(1-y)\le-y-y^2/2$. Since $n\ge2k$, summing gives $\log v_n-\log v_{n-k}+k\le k/(2n)+k(k+2)/n^2$. Comparing the lower bound on $\log\operatorname{per}(A)$ to $\log\operatorname{per}(U)\le\log v_n+2/n$ gives (4). For fixed $k$, substitute $\log(\operatorname{per}(U)/v_n)=1/(2n)+O(n^{-2})$, obtained by expanding the same derangement ratio, to get the stated fixed-$k$ refinement.

**Corollary R10-3.** For every integer $n\ge10^{41}$, Minc Conjecture 44 holds with equality exactly at $U$. Indeed, take $k=2\cdot10^6$ in (4). At $n\ge10^{41}$ we have $\sqrt n>3\cdot10^{20}$, and substituting these lower bounds on $n,\sqrt n$ makes the right-hand side of (4) strictly less than $(1/500)^2$. Also $1/\sqrt{n-1}<1/2000$. If $A\ne U$ were a competitor, R10-1 would instead give $\operatorname{per}(A)>\operatorname{per}(U)$. The cutoff bounds are explicit; the argument leaves a finite range below the cutoff.

## R10-4 · Sharper homogeneous tail estimate in every order

Let $Q_j(E)=[z^j]\operatorname{per}(U+zE)$ for a real or complex tangent perturbation with zero diagonal and zero row and column sums. Each row of $U$ is Hermitian-orthogonal to the corresponding row of $E$. Carlen–Lieb–Loss followed by the scalar AM–GM inequality therefore gives
$$
|\operatorname{per}(E+tU)|\le \frac{n!}{n^{n/2}}\left(\frac{\|E\|_F^2}{n}+\frac{|t|^2}{n-1}\right)^{n/2}
$$
on every circle in $t$. For $1\le m<n$ and $s=\|E\|_F>0$, apply the Cauchy coefficient bound at $|t|^2=s^2 m(n-1)/(n(n-m))$ to get
$$
 |Q_{n-m}(E)|\le v_n
 \left(\frac{n}{n-m}\right)^{(n-m)/2}
 \left(\frac{n^2}{m(n-1)}\right)^{m/2}s^{n-m}.
$$
The $m=0$ case gives $|Q_n(E)|\le v_n s^n$ directly. For $n=8$ and $m=1$, this gives $C_7=v_8(8/7)^4\sqrt8<29/2500$, and $C_8=v_8=315/131072$. Thus on $s\le R$,
$$
 |Q_7(E)+Q_8(E)|\le R\big(29/2500+R(315/131072)\big)s^6.
$$
The rational comparison for $C_7$ is checked by squaring positive quantities. This estimate can be applied to the same degree-six SOS ansatz as Round 9.


There is also a joint bound with a smaller coefficient. Set $\tau=s/\sqrt8$ and $M=v_8(8/7)^4s^8$. The normalized polynomial $f(z)=\operatorname{per}(E+\tau zU)/M$ maps the unit disk to its closure by the same CLL estimate. Schwarz–Pick at zero gives
$$
 |Q_7(E)|\le C_7 s^7\left(1-\frac{|Q_8(E)|^2}{M^2}\right).
$$
For $q=|Q_8(E)|/s^8$ and $s\le R$, completing the square in $R q - (8/C_7)q^2$ gives
$$
 |Q_7(E)+Q_8(E)|\le C_7(1+R^2/32)s^7
 \le R\,\frac{29}{2500}(1+R^2/32)s^6.
$$
The constant-map case of Schwarz–Pick satisfies the derivative bound as well. The case $s=0$ follows by homogeneity.

## R10-5 · An exact obstruction to using the scalar tail throughout the order-eight gap

Let $C$ be the average of the four cyclic permutation matrices on eight labels with shifts $1,2,3,4$, and take $A=U+(33/40)(C-U)$. This $A$ lies in $\mathcal D_8$. Its perturbation $E=A-U$ has $s^2=3267/5600$, strictly between $(19/25)^2$ and $0.586214$. For every $R\ge s$, monotonicity of $R(1+R^2/32)$ and the exact calculation in [verify.py](verify.py) give
$$
 \sum_{j=2}^6 Q_j(E)
 -R\,\frac{29}{2500}(1+R^2/32)s^6
 < -\frac7{10000}.
$$
The same calculation gives $\operatorname{per}(A)-\operatorname{per}(U)>9/10000$, checked by Ryser independently of the direct permutation expansion. This is a witness against closing the gap with the scalar tail of R10-4 and positivity of its degree-six surrogate. A proof covering this region must keep more information about the tail, or use a different outer bound.

## R10-6 · Order-eight rational certificate at $R=111/200$

Set $\mu=(29/2500)(1+R^2/32)$, $\varepsilon=10^{-5}$, and
$$
L(E)=\sum_{j=2}^6 Q_j(E)-R\mu\|E\|_F^6-\varepsilon\|E\|_F^2.
$$
The [rational certificate](n8_deg6_cert_r0555.json.gz) encodes 36 blocks for $\sigma_0$ and 16 for $\sigma_1$, with rational Gram denominator $10^{22}$. The exact verifier checks positive definiteness of all 328 pivots. Each block is the average over $S_8$ of its Gram form in the recorded symmetrized monomials, so both polynomials are nonnegative. The transpose symmetrization is of one sign per block, hence products within it are invariant under transpose as well as conjugation averaging. Their degrees are at most six and four, respectively.

Let $\Delta=L-\sigma_0-(R^2-\|E\|_F^2)\sigma_1$. For each homogeneous degree $d=2,\ldots,6$, the verifier finds a full-rank square matrix $M$ of raw integer evaluations of invariant columns, using the independently recomputed invariant dimension for the matrix size. If the column normalizations are $q_j$, the corresponding invariants satisfy $|I_j(E)|\le b_j\|E\|_F^d$, $b_j\in\{4,8\}$. This follows from the monomial bound $|m(E)|\le\|E\|_F^{\deg m}$, the two transpose terms, and the coefficient $\ell_1$ norm of the symmetrizer. The off-diagonal Gram columns include the factor two. The coset implementation computes their integer orbit evaluations as a Gram product $F^T F$, where $F$ first sums monomials over the inner subgroup and then over the outer subgroup. Both subgroup orders give the same coefficient $\ell_1$ norm: the row and column subgroups intersect trivially, so products of their permutations are distinct.

With $u$ the rational vector of evaluations of $\Delta_d$, the exact coefficient vector $c$ in the normalized invariant basis solves $M\operatorname{diag}(q_j^{-1})c=u$. The verifier proposes a rational $W$ and checks $\delta=\|I-WM\|_\infty<1$ using integers. Writing $z=\operatorname{diag}(q_j^{-1})c$, the Neumann series gives $|z_j-(Wu)_j|\le\delta\|Wu\|_\infty/(1-\delta)$. Therefore multiplying the coordinate bounds by $q_j b_j R^{d-2}$ and summing bounds $|\Delta(E)|/\|E\|_F^2$ uniformly for $0<\|E\|_F\le R$. The implementation checks the bound against $\varepsilon$ using rational arithmetic. The reported upper bound, rounded outward for presentation, is $1.583\cdot10^{-18}$. The floating-point QR and inverse only propose the interpolation columns and $W$.

By R10-4 and the exact residual bound, $\operatorname{per}(U+E)>\operatorname{per}(U)$ for $0<\|E\|_F^2\le R^2=12321/40000=0.308025$. The separate strict interval verification of the R9 outer bound gives $s^2<0.586214$ for a matrix with $\operatorname{per}(A)\le\operatorname{per}(U)$. Thus only $0.308025<s^2<0.586214$ remains at order eight.
