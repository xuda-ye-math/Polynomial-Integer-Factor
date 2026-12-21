---
namespace: batch
imports:
  - grid.md
  - model.md
---

# Batched remainders at unequal precisions

We prove uniform deterministic bounds for evaluation, its approximate transpose and lifting. Digit expansion and small finite grids follow the multipoint evaluation strategy of [KU_2008](references.md#references::ref::KU_2008) and [HL_KU](references.md#references::ref::HL_KU).
The goal is linear dependence on a common bit budget, even when some local moduli are much longer. We use the arithmetic model<sup>[costs](model.md#model::def::costs)</sup>.

---

<a id="batch::def::budget"></a>`def::budget` << [grid::def::box](grid.md#grid::def::box)

**Definition (Batch data).**
Let $N\ge2$, $Y\ge\lceil\log(2N)\rceil$ be the parameters of [box](grid.md#grid::def::box). Take a finite list of monic polynomials $G_i$ of positive degrees $m_i$ over $\mathbb Z/P_i$ with $P_i\ge2$. Write $\operatorname{bits}(v)=1+\lfloor\log v\rfloor$ for a positive integer $v$, with $\operatorname{bits}(0)=1$. Put $K_i=\operatorname{bits}(P_i)$ and require
$$
\sum_i m_i=O(N),\qquad\sum_i m_iK_i=O(NY).
$$
The constants are fixed. Moduli may repeat. Write $R_i(g)$ for the remainder of $g$ modulo $(P_i,G_i)$. We may also have weights $w_i\in(\mathbb Z/P_i)^{m_i}$ and an output modulus $P_*\ge2$ with $\log P_*=O(Y)$. Define
$$
\mathcal L(g)=\sum_i\frac{\langle w_i,R_i(g)\rangle}{P_i}\pmod1 .
$$

---

<a id="batch::def::digits"></a>`def::digits` << [def::budget](#batch::def::budget), [grid::def::box](grid.md#grid::def::box)

**Definition (Digit expansion).**
With $b,B,L,\mathcal B$ as in [box](grid.md#grid::def::box), replace $X^k$, $0\le k<N$, by $Z^e$ where $k=\sum_{j=0}^{b-1}e_jB^j$ and $e\in\mathcal B$. Denote the resulting polynomial by $\widehat g$ when the input is $g$. Fill unused positions by zeros. All total degrees are below $L$.

---

<a id="batch::lem::grid"></a>`lem::grid` << [model::def::costs](model.md#model::def::costs), [grid::def::box](grid.md#grid::def::box), [def::digits](#batch::def::digits)

**Lemma (Simultaneous integer evaluation and weighted sums).**
Take $M=O(NL^2)$ integer points $z_\mu$ in $b$ variables. Coordinates and coefficients have $O(Y)$ bits. Integer weights may have $O(LY)$ bits. For support in the digit box, either map
$$
(f_e)_e\longmapsto\left(\sum_{e\in\mathcal B}f_e z_\mu^e\right)_\mu,\qquad
(w_\mu)_\mu\longmapsto\left(\sum_\mu w_\mu z_\mu^e\right)_{e\in\mathcal B}
$$
can be computed exactly and deterministically in $\widetilde O(NY\Phi(N))$ bit operations.

**Proof.**
For an empty list return the empty evaluation or the zero array. Otherwise both integer outputs have $O(LY)$ bits per entry. In each monomial the weight occurs just once. For a concrete signed bound use $R_1$ equal to the maximum coefficient or weight bit length, plus $L$ times the maximum coordinate bit length, plus $\lceil\log(2M+2B^b)\rceil+2$. Each absolute output is below $2^{R_1-1}$.

**Outer reconstruction.** Use distinct primes $p'$ of product above $2^{R_1}$, obtained by sieving with a doubling cutoff until the product is sufficient. At each cutoff check its length by a balanced product tree. A cutoff $O(LY)$ suffices by Chebyshev's estimates, and the number and total bit length of the primes are both $O(LY)$. Distribute the inputs with remainder trees and take nonnegative representatives of $O(\ell)$ bits at each $p'$.

**Inner reconstruction.** Compute the same integer problem on the new representatives for each $p'$. Using the preceding bit bound with the largest outer prime gives a common $R_2=O(L\ell)$. Obtain $R_2+1$ distinct primes $q$ once by [supply](grid.md#grid::lem::supply), using the actual requested count in the search.
Their product exceeds $2^{R_2}$. If the search fails, $N$ is bounded uniformly in $Y$. Direct evaluation of the original sums then costs $\widetilde O(Y)$ by [arithmetic](model.md#model::prop::arithmetic).

For each pair $p',q$ reduce the new representatives modulo $q$ and apply [leaf](grid.md#grid::thm::leaf). Reconstruct the signed integer outputs for the given $p'$, reduce them modulo $p'$ and reconstruct the original signed outputs.
Both sums are integral polynomial expressions in the data, so this works even if primes at different levels coincide. In the weighted case we reconstruct integer sums at both levels. Only the finite field evaluation maps are transposed.

**Costs.** There are $O(L^2 Y \ell)$ pairs. By [sizes](grid.md#grid::lem::sizes) and $L\le bB$, their total cost for [leaf](grid.md#grid::thm::leaf) is
$$
\widetilde O\left(L^2Y\cdot N B^3 2^b\right)
\subseteq\widetilde O\left(NY B^5 2^b\right)
\subseteq\widetilde O\left(NY\Phi(N)\right).
$$
Both levels handle $O(B^b+bM)=\widetilde O(NL^2)$ input and output integers. For each integer the outer tree has total modulus length $O(LY)$ and each of $O(LY)$ inner trees has total modulus length $O(L\ell^2)$.
The trees in [arithmetic](model.md#model::prop::arithmetic) therefore use $\widetilde O(NL^4Y)$ bits altogether, including reduction of the signed outputs. This fits by [sizes](grid.md#grid::lem::sizes). In particular no long input integer is copied separately to every inner prime. $\blacksquare$

---

<a id="batch::def::nodes"></a>`def::nodes` << [def::budget](#batch::def::budget), [def::digits](#batch::def::digits), [grid::def::box](grid.md#grid::def::box)

**Definition (Auxiliary moduli and nodes).**
Take the least nonnegative coefficient representatives of
$$
U_{ij}=R_i(X^{B^j}),\qquad
M_i=Lm_i,\qquad
T_i=Y+L(K_i+\lceil\log(2m_i)\rceil)+\lceil\log(2B^b)\rceil+4 .
$$
For each $i$ use pairwise coprime auxiliary prime powers $q_{i\nu}$ with bases greater than $\max_i M_i$, and product
$$
Q_i=\prod_\nu q_{i\nu}>16P_*(1+\sum_j M_j)2^{T_i}.
$$
For forward evaluation one may set $P_*=2$. For $0\le t<M_i$ take the point with coordinates $z_{i\nu t,j}=U_{ij}(t)\bmod q_{i\nu}$ represented in $[0,q_{i\nu})$.

---

<a id="batch::lem::preparation"></a>`lem::preparation` << [def::budget](#batch::def::budget), [def::digits](#batch::def::digits), [def::nodes](#batch::def::nodes), [model::def::costs](model.md#model::def::costs), [grid::def::box](grid.md#grid::def::box)

**Lemma (Cost of the auxiliary data).**
The auxiliary prime powers can be taken of $O(Y)$ bits, with
$$
\log Q_i=O(L(Y+K_i)),\qquad
M=\sum_i M_i\#\{\nu\text{ for }i\}=O(NL^2).
$$
The data are computable in $\widetilde O(NL^2Y)$ bits. Every $U_i^e$ and every sum of these monomials with coefficients of absolute value below $2^Y$ have degree below $M_i$ and coefficients of magnitude below $2^{T_i}$.

**Proof.**
Return immediately for the empty list. The exponents $B^j$ have $O(\ell)$ bits by [sizes](grid.md#grid::lem::sizes), and $b=O(\ell)$. Thus modular powering with monic division costs $\widetilde O(\sum_i m_i K_i)$ over all $i,j$. The degree bound follows from $|e|<L$. For the height use $\|U_{ij}\|_1\le m_i2^{K_i}$ and $B^b=O(N)$ summands, giving the stated $T_i$.

Reuse a common list of primes for different $i$. Put
$$
C=16P_*\left(1+\sum_j M_j\right),\qquad
s_i=\left\lceil\frac{T_i+\operatorname{bits}(C)}{Y}\right\rceil .
$$
For $i$ use the first $s_i$ primes above $\max_j M_j$, each raised to the least power at least $2^Y$. Their product satisfies
$$
Q_i\ge 2^{Ys_i}\ge 2^{T_i+\operatorname{bits}(C)}>C2^{T_i}.
$$
Since $\operatorname{bits}(C)=O(Y)$ and $K_i=O(NY)$, we have
$$
s_i=O(L(1+K_i/Y)),\qquad \max_i s_i=O(N L).
$$
The lower cutoff is also $O(NL)$. A sieve to $\widetilde O(NL)$ suffices. The primes have $O(\log(2N))$ bits and hence their chosen powers have $O(Y)$ bits. Use binary search on the exponents up to $Y$, capping powers at $2^Y$ during comparisons. Summing with the batch budgets gives
$$
\begin{aligned}
M&=\sum_i M_i s_i=O(NL^2),\\
\sum_i M_i\log Q_i&=O\left(L^2\sum_i m_i(Y+K_i)\right)=O(NL^2Y).
\end{aligned}
$$
Use remainder trees on the coefficients before univariate evaluation at the nodes of each auxiliary modulus. All node differences within each interpolation problem are units. By [arithmetic](model.md#model::prop::arithmetic) the total cost, up to fixed logarithmic powers, is bounded by
$$
O\left(b\sum_i m_i(K_i+\log Q_i)+bMY\right)
\subseteq\widetilde O(NL^2Y).
$$
This includes the auxiliary powers, product trees and writing all coordinates. $\blacksquare$

---

<a id="batch::thm::remainders"></a>`thm::remainders` << [def::budget](#batch::def::budget), [model::def::costs](model.md#model::def::costs)

**Theorem (Exact forward map).**
All $R_i(g)$ for $\deg g<N$ and $\|g\|_\infty<2^Y$ can be computed deterministically in $\widetilde O(NY\Phi(N))$ bits.

**Proof.**
Apply [digits](#batch::def::digits) to get $\widehat g$. Use [preparation](#batch::lem::preparation) and evaluate this one multivariate polynomial at all the integer points by [grid](#batch::lem::grid). Reduce each result to its own auxiliary modulus and interpolate in $t$.
The result is $\widehat g(U_i)$ modulo that modulus. Reconstruct its coefficients as signed integers by CRT for each $i$, using the strict height bound. Reducing by $(P_i,G_i)$ gives the required answer since $U_i^e$ represents $X^k$ there.

Reducing the integer grid outputs of $O(LY)$ bits each costs $\widetilde O(NL^3Y)$. Interpolation and CRT use $\widetilde O(NL^2Y)$ by [arithmetic](model.md#model::prop::arithmetic) and [preparation](#batch::lem::preparation). The final reductions and divisions charge $\sum_i M_i(T_i+K_i)=O(NL^2Y)$ up to logarithms. All fit by [sizes](grid.md#grid::lem::sizes). $\blacksquare$

---

<a id="batch::thm::transpose"></a>`thm::transpose` << [def::budget](#batch::def::budget), [model::def::costs](model.md#model::def::costs)

**Theorem (Approximate transpose).**
One can deterministically compute integers $0\le c_k<P_*$ for $0\le k<N$ satisfying
$$
\left\|c_k/P_*-\mathcal L(X^k)\right\|_{\mathbb R/\mathbb Z}\le 1/P_*
$$
in $\widetilde O(NY\Phi(N))$ bits. Here the norm denotes distance to an integer.

**Proof.**
Use [preparation](#batch::lem::preparation). The empty list gives zeros. For $0\le j<M_i$ let $v_{ij}$ represent $\langle w_i,R_i(X^j)\rangle$ modulo $P_i$. Its first $m_i$ values are the weights. The generating series has denominator $X^{m_i}G_i(1/X)$ with constant term one.
Multiply this denominator by the initial series and truncate below $m_i$ to obtain the numerator, since the relation $G_i=0$ gives the recurrence. Expand to length $M_i$.

In the three roundings below take the smaller integer at a tie, using $\operatorname{rnd}(x)=\lceil x-1/2\rceil$. Set $a_{ij}=\operatorname{rnd}(Q_i v_{ij}/P_i)$. For the digit vector of $k$, replacing $v_{ij}/P_i$ by $a_{ij}/Q_i$ in the sum against the coefficients of $U_i^e$ costs at most
$$
\sum_i M_i2^{T_i}/(2Q_i)<1/(32P_*).
$$
The exact pre-rounding sum equals $\mathcal L(X^k)$ modulo one by the definition of $U_i$. Write
$$
a_{i\nu j}=a_{ij}(Q_i/q_{i\nu})^{-1}\bmod q_{i\nu}.
$$
CRT gives $a_{ij}/Q_i=\sum_\nu a_{i\nu j}/q_{i\nu}$ modulo one. Compute all cofactors modulo their respective moduli by reducing $Q_i$ modulo each $q_{i\nu}^2$ with a remainder tree, then dividing by $q_{i\nu}$ and inverting. Use a tree to distribute each $a_{ij}$ as well.

For $q=q_{i\nu}$ put $V(X)=\prod_{t<M_i}(X-t)$, starting at zero, and let $\Lambda(X^j)=a_{i\nu j}$ over this ring. The Lagrange interpolation formula transfers the functional to node weights
$$
b_{i\nu t}=\Lambda(V(X)/(X-t))/V'(t)\bmod q .
$$
All numerators are evaluations at $t$ of a polynomial with coefficient at $h$ equal to $\sum_j a_{i\nu j}V_{j+h+1}$, taking missing coefficients as zero. Use one reversed convolution and multipoint evaluation. As the polynomial coefficients are integers, the resulting expression modulo one is exactly
$$
\sum_{i,\nu,t} \frac{b_{i\nu t}}{q_{i\nu}} z_{i\nu t}^{e}.
$$

Take least nonnegative node weights. Choose the first power of two $Q'$ strictly above $16P_*(M+1)(1+\max q_{i\nu})^{L}$. Round each fraction in the last sum to a multiple of $1/Q'$. On any one monomial the total error is below $1/(32P_*)$ by the point bounds.
Apply [grid](#batch::lem::grid) to the integer numerators. They have $O(LY)$ bits while the point coordinates still have $O(Y)$ bits. The integer sums have $O(LY)$ bits as well. Divide by $Q'$ and round to the nearest multiple of $1/P_*$ modulo one.
The last rounding costs at most $1/(2P_*)$. The total error is below $(1/32+1/32+1/2)/P_*=9/(16P_*)$.

In particular the total length of the large denominators charged once per coefficient satisfies
$$
\sum_i M_i\log Q_i=O\left(L^2\sum_i m_i(Y+K_i)\right)=O(NL^2Y).
$$
The recurrence, first rounding, CRT and interpolation use $\widetilde O(NL^2Y)$ by [arithmetic](model.md#model::prop::arithmetic) and the total sizes in [preparation](#batch::lem::preparation). The second and final roundings cost $\widetilde O((M+B^b)LY)\subseteq\widetilde O(NL^3Y)$.
The weighted computation in [grid](#batch::lem::grid) costs $\widetilde O(NY\Phi(N))$, which covers all these terms by [sizes](grid.md#grid::lem::sizes). No product of all input moduli is required. $\blacksquare$

---

<a id="batch::cor::unequal_lifts"></a>`cor::unequal_lifts` << [def::budget](#batch::def::budget), [model::def::costs](model.md#model::def::costs)

**Corollary (Unequal Hensel targets).**
Let $p$ be prime, $\deg g<N$, $\|g\|_\infty<2^Y$ and let $g$ be squarefree and degree preserving modulo $p$. Given pairwise coprime monic divisors of $g\bmod p$ of positive degree and target moduli $P_i=p^{a_i}$ meeting the batch budget, the monic lifts can be found deterministically in $\widetilde O(NY\Phi(N))$ bits.

**Proof.**
For each active factor $G_i$ correct the precision from $p^a$ to $p^{a'}$ with $a'=\min(2a,a_i)$. Lift coefficients arbitrarily and use [remainders](#batch::thm::remainders) modulo $G_i^2$ at the new precision to write
$$
g=C_0+G_iC_1+G_i^2 T,\qquad \deg C_0,\deg C_1<m_i.
$$
Use the inverse of $C_1$ modulo $(p^a,G_i)$, initialized modulo $p$ by the same square remainder and field extended gcd using squarefreeness. Put $\Delta=C_0 C_1^{-1}\bmod G_i$ at the new precision using any lift of this inverse.
Since $p^a\mid C_0$, also $p^a\mid\Delta$. The quotient in $C_0-\Delta C_1=G_i Q$ modulo $p^{a'}$ is divisible by $p^a$ by monic division. Thus modulo $G_i+\Delta$, both $G_i Q$ and $G_i^2 T$ vanish. This proves the correction with a plus sign.

Recompute the square remainder with the new factor. The new cofactor $C_1'$ agrees with the old one at the old precision. Update its inverse by $v\gets v(2-C_1'v)$ in the new quotient modulo $(p^{a'},G_i+\Delta)$. The inverse error squares and $a'\le 2a$. Each round is batched over all unfinished factors with degrees at most doubled and precisions bounded by their individual targets.
There are $O(\log(NY))$ rounds by $a_i\le K_i=O(NY)$. Each has a constant number of forward calls and $\widetilde O(NY)$ additional bit operations by [arithmetic](model.md#model::prop::arithmetic). $\blacksquare$
