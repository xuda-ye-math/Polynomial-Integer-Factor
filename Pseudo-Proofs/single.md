---
namespace: single
imports:
  - model.md
  - local.md
  - schedule.md
  - projection.md
  - rank.md
---

# One projection at uniform precision

Fix the good prime and the local factors<sup>[blocks](local.md#local::def::blocks)</sup>. The algorithm uses a single random column and one extraction per trial. The decreasing sequence of precisions below is used only to analyze that column.

---

<a id="single::lem::separation"></a>`lem::separation` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [projection::def::first](projection.md#projection::def::first), [rank::def::records](rank.md#rank::def::records)

**Lemma (Separation by one column).**
For $r\ge2$ let $P$ be the least power of $p$ at least $2^{65536n(D_p+L)}$. This gives $P\ge8nUS$. Except with probability at most $\sum_{j=1}^r\pi_j<1/2$, every $z\in\mathbb Z^r$ satisfying

$$
\|z\|_\infty\le R,\qquad
\|\langle z,\theta^{(0)}\rangle\|_{\mathbb T}\le (1+r)R/S
$$

is constant on each true block.

**Proof.**

1. **Remove the block constants.** The lower bound on $P$ follows from [height](model.md#model::lem::height) and $\log S=256L(r+1)$ with $r\le n$. Fix an index $i_\nu$ in each block. Subtract $z_{i_\nu}$ from every coordinate of that block to obtain

   $$
   z'=z-\sum_\nu z_{i_\nu}w_\nu .
   $$

   The entries are bounded by $2R$ and the reference entries vanish. By the block sums in [witnesses](projection.md#projection::lem::witnesses),

   $$
   \|\langle z',\theta^{(0)}\rangle\|_{\mathbb T}
   \le (1+r)R/S+tR/(4S)\le(1+2r)R/S .
   $$

2. **Define fixed sets before drawing the column.** Start with $\mathcal A$ equal to all integer vectors of norm at most $2R$ in the maximum norm with zero reference entries. For $j=r,\lfloor r/2\rfloor,\lfloor r/4\rfloor,\ldots,1$ replace $\mathcal A$ by the subset $\mathcal A'$ for which there exists a witness

   $$
   1\le q<J_j,\qquad
   \|[D_{P_j'}(qz')]_{P_j'}\|_\infty\le 2^{10D_p+600Lj},\qquad
   P_j'=P/b_j,
   $$

   where $b_j$ is the largest power of $p$ at most $S/S_j$. The definition uses only congruences and coefficient sizes. Neither the original weights nor any distance test enters this recursion.

3. **Halve the dimension bound.** At the start of a step suppose the rational span of $\mathcal A$ has dimension at most $j$, as holds initially. Restriction to at most $j$ suitable coordinates is injective on the span. Hence $|\mathcal A|\le(4R+1)^j$. Regard every element of $\mathcal A'$ as a row. Its witness gives [records](rank.md#rank::def::records) at scale $j$ with common modulus $P_j'$, all indices selected and all individual moduli equal to $P_j'$. Indeed $2RJ_j\le 2^{80Lj}$, and the local congruences follow from [identities](local.md#local::lem::identities). Also

   $$
   \log P_j'\ge65536n(D_p+L)-256L(r-j)
      \ge65000n(D_p+L)>1024Lj .
   $$

   In particular $m_i\log P_j'\ge\log P_j'$. The reference columns are zero, so the rank of the entire matrix is at most the sum of the within-block difference ranks. By [bound](rank.md#rank::prop::bound),

   $$
   \dim_{\mathbb Q}\operatorname{span}(\mathcal A')
   \le\frac{2048n(D_p+Lj)}{\log P_j'}
   \le\frac{2048}{65000}j<j/2 .
   $$

   This proves the induction for the next value $\lfloor j/2\rfloor$. At $j=1$ only the zero vector remains.

4. **One probability estimate for the whole chain.** At every step the input set is deterministic and has the size just proved. Apply [witnesses](projection.md#projection::lem::witnesses) to each such set with the same random $u$. A union bound costs at most $\sum_{j=1}^r5\cdot2^{-18Lj}<1/2$, with no independence between steps required. Off this exceptional event every $z'$ from step 1 survives all the filters, since its original distance bound holds throughout. Thus $z'=0$, proving the claim. $\blacksquare$

---

<a id="single::def::algorithm"></a>`def::algorithm` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [local::def::blocks](local.md#local::def::blocks), [local::def::candidate](local.md#local::def::candidate), [projection::def::scales](projection.md#projection::def::scales), [projection::def::first](projection.md#projection::def::first), [projection::def::extraction](projection.md#projection::def::extraction)

**Definition (Algorithm 1, one projection with ordinary matrix multiplication).**
Given $F$, compute the signed content, squarefree part $f$, a good prime $p$, monic modular factors and their multiplicities by [preprocessing](local.md#local::prop::preprocessing). A prescribed good prime of $O(\log(d+H))$ bits may be used. If $r=1$ return $f$ with its multiplicity and the content. Otherwise compute [scales](projection.md#projection::def::scales), take

$$
P=\min\{p^a:a\ge1,\ p^a\ge2^{65536n(D_p+L)}\},\qquad
L_0=\lfloor P/(4nUS)\rfloor
$$

and lift all local factors to $P$ once by [tree](local.md#local::lem::tree). Repeat these steps.

1. Draw $u$ uniformly in $\{0,\ldots,L_0-1\}^n$. Compute $\theta^{(0)}_i=\langle u,D_i\rangle/P\bmod1$ by passing the functional down the product tree.
2. Apply [extraction](projection.md#projection::def::extraction) once with $a=1$, using three nested loops for matrix products. Group indices having identical integer columns in $Z$.
3. For each group $C$ compute the primitive part of $[\lambda\prod_{i\in C}F_i(P)]_P$. Check the common multiplicity, degree, leading coefficient, normalized support and size by [candidate](local.md#local::def::candidate). Apply the length gate and exact product check of [certificate](local.md#local::lem::certificate). On success return all the factors, multiplicities and signed content. On any failure keep the lifts and redraw $u$.

---

<a id="single::thm::uniform"></a>`thm::uniform` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [local::def::blocks](local.md#local::def::blocks), [def::algorithm](#single::def::algorithm)

**Theorem (Single projection).**
For every nonzero $F\in\mathbb Z[X]$ of degree $d\ge2$ and coefficient length $H$, [Algorithm 1](#single::def::algorithm) is Las Vegas and returns a complete factorization in expected bit cost

$$
\boxed{\displaystyle
\widetilde O\left(\mathbb E_p\bigl[r^4\bigr]+d^2(d+H)\right).}
$$

Here $r=r(p)$ counts the distinct local irreducible factors of the primitive squarefree part. The expectation on the right concerns only the choice of $p$. Omit it when a good prime of $O(\log(d+H))$ bits is prescribed.

**Proof.**
Condition on the full output of [preprocessing](local.md#local::prop::preprocessing). For $r=1$ the squarefree part is irreducible by degree preservation. Otherwise [witnesses](projection.md#projection::lem::witnesses) and [short_rows](projection.md#projection::prop::short_rows) show that the rational row span always contains $W$. By [separation](#single::lem::separation) it equals $W$ with probability greater than one half. Equality of the columns on the list is equivalent to equality on the span. Thus [certificate](local.md#local::lem::certificate) accepts every such successful trial and ensures the correctness of every return. Independent fresh trials have expected count below two.

The bit length $K$ of $P$ is $O(n(D_p+L)+\log p)=\widetilde O(n(d+H))$ by [count](schedule.md#schedule::lem::count), $r\le d$ and $\log p=O(\log(d+H))$. Find the power by binary search on its exponent with quasi-linear work up to logarithms. Use rejection in a binary interval of less than twice the desired length for each random integer. By [tree](local.md#local::lem::tree) and [certificate](local.md#local::lem::certificate), lifting, pairing and verification cost $\widetilde O(nK)$ in expectation. The extraction costs $\widetilde O(rK+r^4)$ by [short_rows](projection.md#projection::prop::short_rows) with $\mathcal M(r)=r^3$. Sorting the columns costs $\widetilde O(r^3)$ since there are $O(r)$ rows of $\widetilde O(r)$-bit entries.

Summing the conditional costs over reached trials gives $\widetilde O(r^4+n^2(d+H))$ after preparation. Average over the prime and add the expected preparation cost $\widetilde O(d(d+H))$. Use $n\le d$ to conclude. $\blacksquare$
