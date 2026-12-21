---
namespace: local
imports:
  - model.md
---

# Local factors and exact certification

Use the dense input<sup>[input](model.md#model::def::input)</sup> and the bit model<sup>[costs](model.md#model::def::costs)</sup>. The same rational factor may have many local factors.

---

<a id="local::def::blocks"></a>`def::blocks` << [model::def::input](model.md#model::def::input)

**Definition (Local data).**
A good prime $p$ preserves the degree of $F_0$ and makes $f\bmod p$ squarefree. Denote its distinct monic irreducible factors by $\bar F_1,\ldots,\bar F_r$, of degrees $m_i$. For $P=p^a$, $a\ge1$, let $F_i(P)$ be the compatible monic Hensel lifts with product $f/\lambda\bmod P$. Write $I_\nu$ for the indices dividing $g_\nu\bmod p$, $w_\nu$ for their indicator, and

$$
W_K=\operatorname{span}_K\{w_\nu:1\le\nu\le t\}\subseteq K^r,\qquad K=\mathbb Q\ \text{or}\ \mathbb F_2.
$$

Write $W=W_{\mathbb Q}$ and $W_2=W_{\mathbb F_2}$. In each field $W_K$ consists of vectors constant on each block. The blocks are disjoint and nonempty, since the leading coefficients survive and the reduction is squarefree. Uniqueness of lifting gives
$$
g_\nu\equiv\operatorname{lc}(g_\nu)\prod_{i\in I_\nu}F_i(P)\pmod P.
$$

Write $[\,\cdot\,]_P$ for centered residues in $[-P/2,P/2)$, coefficientwise when necessary.

---

<a id="local::lem::primes"></a>`lem::primes` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs)

**Lemma (A common prime table).**
One can construct a table of $C dD$ distinct primes of size $\widetilde O(dD)$ in $\widetilde O(dD)$ bits, with a fixed sufficiently large integer $C$. Fewer than one eighth divide
$$
d\,\operatorname{lc}(F_0)\operatorname{Res}(f,F_0'/G).
$$
For any primitive $a$ of degree between $1$ and $n$ with $\|a\|_\infty\le 2^{4D}$ and $a\nmid f$, less than one quarter either divide its leading coefficient or give $a\mid f$ modulo the prime.

**Proof.**
The first resultant is nonzero by the definition of $G$. Its log magnitude is $O(dD)$ by [height](model.md#model::lem::height) and Hadamard on at most $2d$ Sylvester rows. Each prime factor consumes at least one bit.
For the second assertion, perform pseudo-division of $f$ by $a$. Each leading-term cancellation increases the coefficient bound by a factor at most $2\|a\|_\infty$. The coefficient bound gives $O(dD)$ bits after at most $n+1$ steps.
Gauss's lemma ensures a nonzero remainder. Multiply a nonzero coefficient by the leading coefficient of $a$. Every exceptional prime divides that integer. Both arguments are uniform, so one constant suffices. For example the first product has log magnitude below $16dD$ and the second below $20dD$, so $C=1024$ suffices.
Use the first $CdD$ primes by a sieve and the Chebyshev estimates. $\blacksquare$

---

<a id="local::prop::preprocessing"></a>`prop::preprocessing` << [model::def::input](model.md#model::def::input), [def::blocks](#local::def::blocks), [model::def::costs](model.md#model::def::costs)

**Proposition (Las Vegas preparation).**
We can compute $c,F_0,G,f$, the table, a good prime from it, the local factorization modulo this prime and the multiplicities in $F_0\bmod p$ in expected
$$
\widetilde O(dD)
$$
bit operations. The same bound holds with any prescribed good prime $p$ of $O(\log D)$ bits. For $i\in I_\nu$ the recorded multiplicity is $e_\nu$.

**Proof.**
Compute the content by integer gcds. Sample $64D$ distinct table entries uniformly without replacement, for example by partial shuffling with rejection sampling for the integer draws. Compute the modular images by simultaneous reduction of each input coefficient only to the sample, including the leading coefficient. Skip primes dividing $d\,\operatorname{lc}(F_0)$. Compute the monic modular gcds of $F_0,F_0'$.

Every retained degree is at least $\deg G$. A nonexceptional prime in [primes](#local::lem::primes) gives equality. At every prime attaining this degree the monic gcd is the image of $G/\operatorname{lc}(G)$ because $\operatorname{lc}(G)$ survives.
With probability at least $3/4$ at least half the sample is nonexceptional, by Markov's inequality. Retain the smallest degree group. Retry with a fresh sample if empty or if its product is below $2^{12D}$.

Multiply the monic gcd images by the corresponding precomputed residues of $\operatorname{lc}(F_0)$, use centered CRT, and take the positive-leading primitive part. On the stated event CRT recovers the exact integer multiple $\operatorname{lc}(F_0)G/\operatorname{lc}(G)$ by [height](model.md#model::lem::height).
Require that the candidate has the sample minimum degree and divides both inputs over the integers. For this check require its leading coefficient to be a unit at the first retained prime in sampling order. Divide modulo a power of that prime exceeding $2^{12D}$, recover the two centered quotients and multiply back exactly.
Reject zero candidates, any failed check or any candidate or quotient exceeding the $4D$-bit bound before multiplication. These operations fit by [arithmetic](model.md#model::prop::arithmetic).

A common divisor of that degree must be $G$. At a retained prime we have $\gcd(f,F_0'/G)=1$ modulo the prime. Indeed, factoring out the degree-preserving $G$ from both modular inputs leaves this gcd. Since
$$
F_0'/G=\sum_\nu e_\nu g_\nu'\prod_{\beta\ne\nu}g_\beta ,
$$
any repeated root of $f$ in an algebraic closure would also annul $F_0'/G$. The prime used for the division checks is therefore good. Use it for the local factorization unless a good prime was prescribed. Check the degree and squarefreeness of $f$ at the chosen prime. The preliminary recovery of $G$ uses its own sample in either case.
All retries have bounded expected count. The sampled primes have total bit length $\widetilde O(D)$, so the trees, modular gcds and division checks cost $\widetilde O(dD)$ per attempt.

For $j=1,\ldots,n$, remove from the remaining monic part of $f\bmod p$ its monic gcd $a_j$ with $X^{p^j}-X$. Its factors have degree exactly $j$, since the degrees dividing $j$ below $j$ were removed earlier. Hence $r=\sum_j \deg(a_j)/j$.

In each round, for each nonconstant $a_j$ independently, sample the $\deg a_j$ coefficients of $u$ independently by rejection over $\mathbb F_p$ and compute the trace
$$
\sum_{i=0}^{j-1}u^{p^i}\pmod{a_j}.
$$
On each component this is a linear map to $\mathbb F_p$ since the sum is fixed by Frobenius. The trace polynomial has degree $p^{j-1}<p^j$, so the map is nonzero and onto. The field CRT gives independent uniform trace values. For odd $p$ raise the trace to the power $(p-1)/2$ modulo $a_j$ and split each current piece of $a_j$ by gcds with this result minus $0,1,-1$. For $p=2$ use the two trace values directly.
For odd $p$ a pair in one piece stays together with probability $p^{-2}+2((p-1)/(2p))^2\le1/2$. For $p=2$ the probability is $1/2$. After $k$ rounds the chance of needing another is at most $\min(1,\binom r2 2^{-k})$ by a union bound. Thus there are $O(\log(2d))$ expected rounds until there are $r$ pieces.

Successive $p$-th powers of $X$ modulo $f$ suffice for the degree grouping. Each trace round uses at most $\sum_{a_j\ne1}j\le n$ further powers and $O(d)$ gcds and quadratic character tests. By [arithmetic](model.md#model::prop::arithmetic) each costs $\widetilde O(d)$ bits since $\log p=O(\log D)$.
Drawing the residues costs $\widetilde O(d)$ bits in expectation per round. Repeated divisions of $F_0\bmod p$ have at most $d$ successes and $r$ failures. The finite field work costs $\widetilde O(d^2)$ bits in expectation.
The block factorization in [blocks](#local::def::blocks) proves the multiplicity assertion. $\blacksquare$

---

<a id="local::def::derivatives"></a>`def::derivatives` << [def::blocks](#local::def::blocks)

**Definition (Logarithmic derivatives).**
At modulus $P$ abbreviate $F_i(P)$ by $F_i$ and set
$$
D_i=\lambda F_i'\prod_{j\ne i}F_j,\qquad
D_P(z)=\sum_i z_iD_i\pmod P\quad(z\in\mathbb Z^r).
$$
We pair degree below $n$ with length-$n$ coefficient vectors in increasing degree order. This is the logarithmic derivative construction of [BHKS_2009](references.md#references::ref::BHKS_2009).

---

<a id="local::lem::identities"></a>`lem::identities` << [model::def::input](model.md#model::def::input), [def::blocks](#local::def::blocks), [def::derivatives](#local::def::derivatives)

**Lemma (Local and global identities).**
Modulo $(P,F_i)$ the element $f'$ is a unit and $D_P(z)=z_i f'$. For a true block, the integer polynomial $T_\nu=f g_\nu'/g_\nu$ has norm $\|T_\nu\|_\infty\le U$ and reduces to $D_P(w_\nu)$ at every precision. For any integer polynomial $T$ and subset $I\subseteq I_\nu$ with $T=0\bmod(P_i,F_i(P_i))$ for $i\in I$, one has
$$
\prod_{i\in I}P_i^{m_i}\mid\operatorname{Res}(g_\nu,T).
$$

**Proof.**
Squarefreeness gives the unit modulo $p$, hence at all powers. Differentiate the product identities in [blocks](#local::def::blocks). Over the complex numbers $T_\nu$ is the sum of $f/(X-\xi)$ over the roots of $g_\nu$. Each quotient has coefficients bounded by $nA$ by synthetic division from the leading end for $|\xi|\le1$, or from the constant end dividing by $\xi$ for $|\xi|>1$.

Over the $p$-adic integers the quotient by $g_\nu$ is free and decomposes as the direct sum of its Hensel components. Its leading coefficient is a unit. The determinant of multiplication by $T$ agrees with the resultant up to a unit for nonzero $T$. On each indicated component the entire $m_i$ by $m_i$ matrix vanishes modulo $P_i$. Multiply determinants across the direct sum. The zero polynomial is immediate. $\blacksquare$

---

<a id="local::lem::tree"></a>`lem::tree` << [model::def::input](model.md#model::def::input), [def::blocks](#local::def::blocks), [def::derivatives](#local::def::derivatives), [model::def::costs](model.md#model::def::costs)

**Lemma (Uniform lifting and projection).**
Let $K=\lceil\log P\rceil$. Given the modular factorization, the coefficients of $f$ including $\lambda$ reduced modulo $P$, and one $u\in(\mathbb Z/P)^n$ in standard representatives, all lifts and all values $\langle u,D_i\rangle\bmod P$ cost $\widetilde O(nK)$ bits. With the original integer $f$ instead, reduction adds at most $\widetilde O(n(D+K))$ bits.

**Proof.**
First reduce the integer input if needed, using [height](model.md#model::lem::height) and [arithmetic](model.md#model::prop::arithmetic). Use a balanced tree on the local factors with degree sum $n$ at each level. At a split lift a pair of coprime monic factors $a,b$ of the parent by doubling precision, truncating the last step.
If the parent error is $E=\mathrm{parent}-ab$, take corrections $E/b\bmod a$ and $E/a\bmod b$. They vanish at the old precision, so their product vanishes at the new one. Their cross terms sum to $E$ by CRT and degree.
Initial inverses use field extended gcd, and after each step inverses update by $v\mapsto v(2-bv)$ in the new quotient, with the other side treated symmetrically. Start at the root $f/\lambda$ and proceed down. This proves the lifting cost and uniqueness by [arithmetic](model.md#model::prop::arithmetic).

At the root give the functional $H_1\mapsto\lambda\langle u,H_1\rangle$ on degrees below the root degree. Pass to each child the functional applied to its argument times the sibling product. If the parent weights are $a_j$ and sibling coefficients $b_l$, the child weights are $\sum_l a_{j+l}b_l$, one reversed convolution.
At a leaf evaluate on $F_i'$. This costs $\widetilde O(nK)$ bits over the tree without storing the full derivative matrix. $\blacksquare$

---

<a id="local::def::candidate"></a>`def::candidate` << [model::def::input](model.md#model::def::input), [def::blocks](#local::def::blocks)

**Definition (Candidate test).**
At $P>2^{8D}$ and for a nonempty index set $C$, form
$$
a_C=\operatorname{pp}\left(\left[\lambda\prod_{i\in C}F_i(P)\right]_P\right).
$$
Before taking the primitive part, reject a zero centered product or unequal recorded multiplicities on $C$. Require the expected degree $\sum_{i\in C}m_i$, leading coefficient dividing $\lambda$, normalized image $\operatorname{lc}(a_C)^{-1}a_C\bmod p$ equal to the prescribed product, and coefficient norm at most $2^{4D}$. Return $a_C$ and the common multiplicity.

---

<a id="local::lem::certificate"></a>`lem::certificate` << [model::def::input](model.md#model::def::input), [def::blocks](#local::def::blocks), [def::candidate](#local::def::candidate), [model::def::costs](model.md#model::def::costs)

**Lemma (Exact acceptance).**
Let $P>2^{8D}$ be a power of the good prime. Given a space $V$ over either field containing all block indicators, represented by a spanning list of rows, group indices by equality of the corresponding columns. Require [candidate](#local::def::candidate) to succeed on every group, then require
$$
\sum_{C}\operatorname{bits}(\|a_C\|_1)
\le 3n+\operatorname{bits}(A)+\operatorname{bits}(n),
\qquad
\prod_{C} a_C=f ,
$$
where $\operatorname{bits}(v)=1+\lfloor\log v\rfloor$ for positive integers. Acceptance gives exactly the true factors. When $V$ is the span of the indicators, acceptance is certain. Given the groups and lifts, these checks cost $\widetilde O(nK)$ bits for $K=\lceil\log P\rceil$.

**Proof.**
Different true blocks have different columns because their indicators belong to $V$. Each group is therefore contained in one true block. Conversely a successful product makes each candidate a divisor of $f$. Its monic image identifies the group as a union of whole blocks. Thus every group is a block. Multiplicities are correct by [preprocessing](#local::prop::preprocessing).

If the indicators span $V$, groups are exactly the blocks. The centered product for a block recovers $(\lambda/\operatorname{lc}(g_\nu))g_\nu$ by [height](model.md#model::lem::height). The one-norm product is bounded by $2^n\sqrt{n+1}A$ by the same argument applied to $f$, and rounding costs at most one bit per factor. This gives the displayed gate.

Compute modular candidate products on disjoint sets by trees and take contents by integer gcds. Check the gate before multiplying over the integers. Every intermediate product then has coefficients of $O(D)$ bits by submultiplicativity of the one-norm. Product trees and [arithmetic](model.md#model::prop::arithmetic) give the cost even on rejection. $\blacksquare$

---

<a id="local::cor::zassenhaus"></a>`cor::zassenhaus` << [model::def::input](model.md#model::def::input), [def::blocks](#local::def::blocks), [def::candidate](#local::def::candidate), [model::def::costs](model.md#model::def::costs)

**Corollary (Zassenhaus subset search).**
Given the local factors at a good prime of $O(\log(d+H))$ bits, lifting and subset recombination take $\widetilde O(2^r d(d+H))$ deterministic bit operations. With [preprocessing](#local::prop::preprocessing) at a prescribed good prime, this also bounds the expected cost of complete factorization.

**Proof.**
We estimate the classical method of [Zassenhaus_1969](references.md#references::ref::Zassenhaus_1969) under our arithmetic model. Use [tree](#local::lem::tree) at the smallest power $P>2^{8D}$, with $D=d+H$. Among the remaining indices, enumerate nonempty proper subsets by increasing total degree. For each subset and its relative complement, form just the primitive parts in [candidate](#local::def::candidate). The complement may combine factors of different multiplicities. Test whether the two polynomials multiply to the remaining part of $f$.

For any union of blocks giving a divisor $g$ of $f$, the corresponding centered product is $(\lambda/\operatorname{lc}(g))g$. Its coefficient norm is at most $2^{4d+2H}<P/2$ by [height](model.md#model::lem::height). Conversely, the leading coefficient before taking the primitive part is $\lambda$, a unit modulo $p$. A successful split therefore assigns exactly the selected local factors to each divisor. The first successful subset gives an irreducible factor, since any proper nonconstant factor would have produced an earlier split. Remove those indices and read the common multiplicity. If every test fails, the remainder is irreducible.

With $j$ indices left, scanning all subsets once per possible degree costs $\widetilde O(2^j d^2)$ bit operations. At most $2^j$ subsets are tested, and $j$ decreases after a split. Thus fewer than $2^{r+1}$ tests suffice. The two modular product trees, primitive parts and exact product check cost $\widetilde O(dD)$ per test by [arithmetic](model.md#model::prop::arithmetic), even on a failure since the centered coefficients have $O(D)$ bits. The initial lift and expected preparation each cost $\widetilde O(dD)$. $\blacksquare$
