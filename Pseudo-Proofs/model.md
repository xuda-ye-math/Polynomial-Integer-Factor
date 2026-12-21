---
namespace: model
imports: []
---

# Input, bit costs and semi-reduction

We factor dense univariate polynomials. All randomness consists of independent fair bits. Complexity bounds are uniform in the input for each fixed exponent allowance.

---

<a id="model::def::input"></a>`def::input`

**Definition (Factorization task).**
Let $F\in\mathbb Z[X]$ be nonzero of degree $d$. Put $H=1+\lceil\log_2\|F\|_\infty\rceil$ and $D=d+H$. The output is

$$
F=c\prod_{\nu=1}^t g_\nu^{e_\nu}
$$

with signed integer content $c$, distinct positive-leading primitive irreducible polynomials $g_\nu$ and positive multiplicities $e_\nu$. The content stays a single integer. Use coefficient norms, positive-leading primitive parts $\operatorname{pp}$ and positive-leading primitive polynomial gcds. Define

$$
F_0=\operatorname{pp}(F),\quad G=\gcd(F_0,F_0'),\quad f=F_0/G,\quad
n=\deg f,\quad \lambda=\operatorname{lc}(f),\quad A=\|f\|_\infty,\quad U=n^2 A .
$$

Constants and linear inputs take $\widetilde O(H)$ bits to process. Henceforth $d\ge2$ and $1\le n\le d$.

---

<a id="model::def::costs"></a>`def::costs`

**Definition (Accounting).**
We count bit operations, including random bits, failed trials and writing the complete output. A Las Vegas bound is an expected bound for every input, with almost sure termination and no erroneous output. A tilde suppresses fixed powers of logarithms of the numerical size parameters such as $d,H$ or the degree and bit budgets of an auxiliary problem. The explicit factors in the following formulas stay outside the tilde. The constants and logarithmic powers can depend on the chosen algorithms. Put
$$
\alpha(\sigma)=5+\frac{1}{5-\sigma},\qquad
\Phi(x)=2^{5\sqrt{\log_2 x}}\quad(x\ge2).
$$

In the cost calculations write $\sigma$ for the leading power of a matrix multiplication bound and $\Psi$ for its overhead. For $m$-by-$m$ matrices of $b$-bit integers, require a deterministic algorithm computing the exact product in
$$
\widetilde O\big(m^\sigma\Psi(m)b\big)
$$
bit operations, including setup. Require $\Psi\ge1$ nondecreasing, $\Psi(2m)=O(\Psi(m))$ and $\Psi(m)=m^{o(1)}$. For a pure power budget $9/4<\omega\le3$ take $9/4<\sigma\le\omega$ and $\Psi=1$. Ordinary multiplication gives $\omega=3$.
The [arithmetic upper bound](references.md#references::ref::OpenAI_upper) and [matching lower bound](references.md#references::ref::OpenAI_exact) explain the endpoint $9/4$ for formal arithmetic circuits. The bit bounds below use a constructive upper bound over the integers.

For the explicit refinement we use $\sigma=9/4$ only with a nonconstant overhead. In either case we use fixed parameters for which rounding $m^{1/(5-\sigma)}$ can be done in time polynomial in $\log(2m)$, as for rational $\sigma$.

Lifting residues, multiplying and reducing the result gives the same bit bound for residue rings, since entries of the exact product have $O(b+\log m)$ bits. For rectangular products use square blocks. In a sum of matrix costs with all sides $O(m)$, charge the overhead $\Psi(m)$ once as a common factor.

---

<a id="model::prop::arithmetic"></a>`prop::arithmetic` << [def::costs](#model::def::costs)

**Proposition (Basic arithmetic costs).**
For $b$-bit integers we use quasi-linear multiplication, division with remainder and extended gcd. Polynomials of length at most $m$ over the integers with $b$-bit coefficients or over a $b$-bit residue ring can be multiplied in $\widetilde O(mb)$ bits.
Over a $b$-bit residue ring, monic division, evaluation on $O(m)$ nodes, and interpolation when all node differences are units have the same bound. Reduction to many integer moduli and CRT reconstruction for pairwise coprime moduli are quasi-linear in the input and total modulus lengths.

**Proof.**
Use the fast arithmetic results of [MCA_2013](references.md#references::ref::MCA_2013). For polynomial multiplication pack coefficients in blocks of $2b+\lceil\log_2(2m)\rceil+O(1)$ bits, separating signs if needed. Series inversion with unit constant term uses the update $v\mapsto v(2-av)$, doubling the number of correct terms.
Reversal gives monic division. A balanced tree of monic linear factors gives evaluation by taking remainders. For interpolation with node product $V$, combine the values divided by $V'$ at the nodes up the tree, multiplying each child sum by the opposite product.
This gives the Lagrange formula. The same product and remainder trees on integers give simultaneous reduction. For CRT, combine residues for two coprime child products using an extended gcd at each node. The lengths add at each level.
Over fields we also use the standard fast polynomial gcd and extended gcd bounds from the half-gcd algorithm. $\blacksquare$

---

<a id="model::prop::exponents"></a>`prop::exponents` << [def::costs](#model::def::costs)

**Proposition (Choosing the matrix exponent).**
For every fixed $9/4<\omega\le3$, the pure power convention in [costs](#model::def::costs) can be implemented with $\Psi=1$ and $\alpha(\sigma)\le\alpha(\omega)$. At $\omega=3$ this holds with ordinary matrix multiplication.

**Proof.**
For $\omega=3$ the three nested loops compute each entry as a sum of $m$ products. The intermediate lengths are $O(b+\log m)$, so [arithmetic](#model::prop::arithmetic) gives the claimed cost. For smaller $\omega$ choose a fixed rational $\sigma$ in $(9/4,\omega]$. The constructive integer multiplication result of [Pass_2026](references.md#references::ref::Pass_2026) with allowance $\sigma-9/4$ gives $\widetilde O_\sigma(m^\sigma b)$ bit operations. The exponent function is increasing on this interval. $\blacksquare$

---

<a id="model::lem::height"></a>`lem::height` << [def::input](#model::def::input)

**Lemma (Joint height).**
For any collection of primitive factors with product dividing $F_0$, the product of their coefficient one-norms is at most $2^d\|F_0\|_2$. In particular $\|f\|_2\le 2^{2d+H}$. Also $G,f,F_0'/G$ have coefficients of fewer than $4D$ bits.

**Proof.**
The Mahler measure of a polynomial with leading coefficient $a$ is $|a|\prod_\xi\max(1,|\xi|)$ over roots with multiplicity. It is multiplicative, at least one on nonzero integer polynomials, and dominates the one-norm divided by two to the degree by expansion.
Its upper bound by the two-norm follows by Jensen's formula on the unit circle and the quadratic mean bound with Parseval. Multiply and use $\|F_0\|_2\le\sqrt{d+1}\|F\|_\infty$. Apply the same argument to $F_0'$ with two-norm at most $d\sqrt{d+1}\|F\|_\infty$ for its integer divisor $F_0'/G$. $\blacksquare$

---

<a id="model::def::basis"></a>`def::basis`

**Definition (Reduction parameters).**
For a full rank square integer row basis $b_1,\ldots,b_m$ write $b_i^*$ for its unnormalized Gram–Schmidt vectors and $\Delta_i$ for the determinant of the Gram matrix of the first $i$ rows. Let

$$
B_0\ge\max(2,\max_i\|b_i\|_2^2),\qquad
B_{\rm G}\ge\max(2^m,B_0,\max_i\Delta_i).
$$

A semi-reduced, size-reduced basis has Gram–Schmidt coefficients of absolute value at most $1/2$ below the diagonal and satisfies
$$
\|b_j^*\|_2^2\le 2^{m+i-j}\|b_i^*\|_2^2\qquad(j<i).
$$

---

<a id="model::prop::reduction"></a>`prop::reduction` << [def::basis](#model::def::basis), [def::costs](#model::def::costs)

**Proposition (Reduction interface).**
Let $L_{\rm G}=\lceil\log_2 B_{\rm G}\rceil$. With the matrix algorithm in [costs](#model::def::costs), a semi-reduced, size-reduced basis can be computed deterministically in
$$
\widetilde O\left(\Psi(m)\left[
m^\sigma L_{\rm G}+m^{\alpha(\sigma)-4}L_{\rm G}^2\right]\right)
$$
bit operations. In the output, every lattice vector of norm at most $T$ belongs to the integer span of the rows of norm at most $2^{3m/2}T$.

**Proof.**
Use the three separate charges of [Storjohann_1996](references.md#references::ref::Storjohann_1996). In that report the positive allowance in the integer arithmetic exponent abbreviates the cost of integer multiplication, division, gcd and CRT. Use [arithmetic](#model::prop::arithmetic) for these operations, so each such charge is quasi-linear in its bit length. This uses fixed logarithmic powers throughout.

Formation of the Gram matrix, fraction-free elimination and the final size reduction together cost $\widetilde O(m^\sigma L_{\rm G}\Psi(m))$. For the elimination the leading minors are the prefix determinants. A bordered minor with row and column extensions $i,j$ of the same prefix is the prefix determinant times the scalar product of the two projected rows, hence has magnitude at most $B_{\rm G}B_0$. This changes the bit budget by at most a constant factor.
Only the resulting triangular array of bordered minors is needed in the report's first step. In the modular algorithm there, compute the two arrays over each prime field and reconstruct just the triangular array by CRT. No bit bound on the integer elimination multiplier is required. The field algorithm allows arbitrary input matrices, and taking minors commutes with reduction. For the ordinary row bound $B_{\rm G}=B_0^m$, Hadamard also controls the other minors.

In a recursive call of order $2h$ with singular leading block of order $h$, search $0\le k\le h$ for the largest $k$ such that the first $h$ columns on the first $h+k$ rows have rank below $h$. Lemmas 6 and 7 give zero rows $h+1,\ldots,h+k$ of the elimination multiplier. When $k<h$, the row transformation of theorem 8 gives an invertible leading block. Use the Schur complement with a minus sign, as given by the block product (8).

At any step write $\Delta_0=1$ and $t_{ij}=\Delta_{i-1}\langle b_i^*,b_j\rangle$ for the current triangular array. Its diagonal is $\Delta_i$. Keep the basis modulo $M$ and each off-diagonal entry of row $i$ modulo $\Delta_{i-1}\Delta_i M$. Cramer's rule expresses $\Delta_{i-1}b_i^*$ as an integer combination of the first $i$ rows. Adding $M$ times this vector to row $j>i$ preserves the orthogonal vectors and changes just one entry of the array, by $\Delta_{i-1}\Delta_i M$ at $(i,j)$. Reducing the array entrywise therefore preserves a lift by integer basis operations.

For the size reduction in theorem 15 of [Storjohann_1996](references.md#references::ref::Storjohann_1996), let $[x]_q$ be the representative in $[-q/2,q/2)$. Compute the unit upper triangular $V$ from the bottom row upwards. For $i<j$ put
$$
a_{ij}=\left[t_{ij}+\sum_{i<k<j}t_{ik}V_{kj}\right]_{\Delta_{i-1}\Delta_i M},
\qquad V_{ij}=-\left\lfloor\frac{a_{ij}}{\Delta_i}+\frac12\right\rfloor .
$$
In particular the one-row case uses the modulus for centering and the pivot for division. After applying $V^{\mathsf t}$ to the basis and centering the array, the entry is $a_{ij}+\Delta_i V_{ij}$, of absolute value at most $\Delta_i/2$. Also $|V_{ij}|\le\Delta_{i-1}M/2+1/2$. These steps apply to any contiguous block projected off all preceding rows. Projecting the integer combination above removes its earlier terms, so we keep the original $\Delta_{i-1}$ even at the first row of the block.

On a row interval of length $k$, solve the lower half first. Add the contributions from these rows of $V-I$ to the sums for the upper half by multiplying the corresponding rectangular submatrices. Reduce each row and solve the upper half. For $\log_2 M=O(L_{\rm G})$ the entries have $O(L_{\rm G})$ bits. At this scale there are $O(m/k)$ intervals, each using $O(m/k)$ products of order at most $k$. Summing over the scales gives the stated size reduction cost.

For bounded $m$ ordinary reduction by [LLL_1982](references.md#references::ref::LLL_1982) suffices. Otherwise choose the maximum difference of block endpoints and integer threshold
$$
b=\lceil m^{1/(5-\sigma)}\rceil,\qquad
c=\left\lfloor\frac{m}{4+12(m-b-2)/((b+1)(b+2))}\right\rfloor .
$$
Then $b^2=O(m)$, $c\asymp b^2$ and $\tau=c/m$ satisfies the semi-reduction criterion of [Storjohann_1996](references.md#references::ref::Storjohann_1996). Scan the right endpoints $u$ from $2$ through $m$ inclusive. For $1\le j\le\min(b,u-1)$ test whether
$$
\begin{aligned}
2S_{u,j}&=\sum_{i=0}^j(2i-j)\left(u-i+\log_2\Delta_{u-i}-\log_2\Delta_{u-i-1}\right)>2cj,\\
\text{or equivalently}\qquad
\prod_{i=u-j}^{u-1}\Delta_i^2&>2^{2cj+j(j+1)(j+2)/6}(\Delta_{u-j-1}\Delta_u)^j .
\end{aligned}
$$
Indeed the coefficients of the interior logarithms are $2$, the endpoints have coefficient $-j$, and the constant term is $-j(j+1)(j+2)/6$. At the first success reduce the block from $u-j$ through $u$ and resume at $\max(2,u-j)$. Earlier endpoints are unaffected. If no test succeeds, increase $u$ by one. On exit all admissible pairs meet the criterion.

Each elementary swap decreases one prefix determinant and preserves all others. Size reductions preserve every prefix determinant. The comparison uses $\widetilde O(jL_{\rm G})$ bits by [arithmetic](#model::prop::arithmetic) since $j^2,c=O(m)$ and $m\le L_{\rm G}$. The potential $\sum_{i<m}\log_2\Delta_i$ is nonnegative, starts at most $mL_{\rm G}$ and decreases by more than $cj$ at a successful test by the block decrease estimate of [Storjohann_1996](references.md#references::ref::Storjohann_1996).
Hence there are $O(m+mL_{\rm G}/c)$ visits, each costing $\widetilde O(b^2L_{\rm G})$ bits in comparisons. The scan costs $\widetilde O(mL_{\rm G}^2)$ bits altogether.

In theorem 18 of [Storjohann_1996](references.md#references::ref::Storjohann_1996) first size-reduce the block modulo $M=2^{L_{\rm G}}$. Keep its centered triangular entries. For the internal reduction and the final size reduction of the block, record the transformation $U$ modulo
$$
\beta=2(j+1)^2(3/2)^j 2^{L_{\rm G}}+1 .
$$
The final block is size-reduced and the swap test of §4 has failed at every adjacent pair. Thus its Gram–Schmidt coefficients satisfy $|\mu_{ik}|\le1/2$ for $k<i$ in the block, and
$$
\|b_i^*+\mu_{i,i-1}b_{i-1}^*\|_2^2\ge\tfrac34\|b_{i-1}^*\|_2^2
$$
for adjacent indices. Both projected bases are size-reduced. Their orthogonal lengths lie between $2^{-L_{\rm G}/2}$ and $2^{L_{\rm G}/2}$. A row of the second basis has norm at most $\sqrt{j+1}\,2^{L_{\rm G}/2}$. Its coefficients in the first orthogonal basis therefore have absolute value at most $\sqrt{j+1}\,2^{L_{\rm G}}$. The first unit triangular coefficient matrix has inverse entries at most $(3/2)^j$ in absolute value by back substitution. Thus $|U_{ik}|<\beta/2$ and we apply the recovered integer $U$ to the block obtained after the first size reduction. Both moduli have $O(L_{\rm G})$ bits.

To check the block update (29), let $B$ consist of the projected rows after the first size reduction and let $C$ have rows $\Delta_{i-1}b_i^*$ on the block. Put $D=CC^{\mathsf t}=\operatorname{diag}(\Delta_{i-1}\Delta_i)$ and $T=CB^{\mathsf t}$. Then $B=T^{\mathsf t}D^{-1}C$. Write primes for the corresponding matrices after $B'=UB$. The block to the right in the triangular array undergoes the same left multiplication as $C$, given by
$$
C'=D'({T'}^{-1})^{\mathsf t}UT^{\mathsf t}D^{-1}C .
$$
After division of each row by its pivot, $T'$ is unit triangular with off-diagonal entries of absolute value at most $1/2$. Its normalized inverse has the same $(3/2)^j$ bound. The resulting integer entries to the right have $O(L_{\rm G})$ bits before reduction. The product of the diagonal entries of $D$ and $T'$ is at most $2^{3(j+1)L_{\rm G}}$. A sieve and a remainder tree therefore find enough primes avoiding this product in $\widetilde O(jL_{\rm G})$ bit operations. Among these use $O(L_{\rm G})$ primes of $O(\log L_{\rm G})$ bits for the field products and reconstruction.

Rounding the threshold down changes the bound per unit decrease by at most a constant factor. The block overhead per unit decrease is
$$
\widetilde O\left((b^{\sigma-2}+1)(1+m/b^2)L_{\rm G}\Psi(m)\right)
=\widetilde O\left(bL_{\rm G}\Psi(m)\right)
$$
since $m\le b^{5-\sigma}$. Including the elementary reductions gives $\widetilde O(mbL_{\rm G}^2\Psi(m))$ for the middle step. The matrix products have sides $O(m)$, so [costs](#model::def::costs) applies to their sum. We retain the two charges for the whole range of $\sigma$.

After size reduction on the whole basis, the squared row norms are at most $m2^{L_{\rm G}}$. For $m\ge5$ this is less than $M^2/4$, so centering recovers the basis over the integers.
If the last nonzero basis coefficient of a nonzero vector occurs at $i$, its projection perpendicular to the first $i-1$ rows has norm at least $\|b_i^*\|_2$. For $j\le i$, the squared norm of row $j$ is bounded by the sum of the first $j$ squared orthogonal lengths, hence by $m2^{2m}\|b_i^*\|_2^2$. Now $m\le 2^m$. The zero vector is automatic. $\blacksquare$
