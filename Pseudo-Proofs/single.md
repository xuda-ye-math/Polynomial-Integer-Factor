---
namespace: single
imports:
  - model.md
  - local.md
  - projection.md
---

# One projection at uniform precision

Throughout, use the local data<sup>[blocks](local.md#local::def::blocks)</sup> and the first projection<sup>[first](projection.md#projection::def::first)</sup>. For each choice of the good prime we analyze the work after preparation separately.

---

<a id="single::lem::separation"></a>`lem::separation` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [projection::def::first](projection.md#projection::def::first)

**Lemma (Separation by a resultant).**
Take $P$ to be the first power of $p$ at least $2^{4096n(D+r^2)}$. If $r\ge2$ then $P\ge 8nUS$, and every vector with a witness as in [witnesses](projection.md#projection::lem::witnesses) in $\mathcal Z$ is in $W$.

**Proof.**
The lower bound follows from [height](model.md#model::lem::height). If $z\notin W$, choose two distinct indices $i,j$ in one block with $z_i\ne z_j$. For the witness $q,T$ form
$$
T_1=T-qz_i f'.
$$
By [identities](local.md#local::lem::identities) this vanishes on the $i$-component modulo $P$, and equals $q(z_j-z_i)f'$ on the $j$-component. The latter is nonzero because $0<|q(z_j-z_i)|\le 2JR<P$ and $f'$ is a unit. Hence $g_\nu$ for that block does not divide $T_1$. Its nonzero resultant with $T_1$ is divisible by $P$.

But $\|T_1\|_2\le\sqrt n(T_*+JRnA)$ and $\|g_\nu\|_2\le2^{2d+H}$. Hadamard gives
$$
\log_2|\operatorname{Res}(g_\nu,T_1)|
\le n\big(2d+\log_2(\sqrt n(T_*+JRnA))+H\big)
<4096n(D+r^2)\le\log_2 P.
$$
This is impossible. $\blacksquare$

---

<a id="single::def::algorithm"></a>`def::algorithm` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [local::def::blocks](local.md#local::def::blocks), [projection::def::first](projection.md#projection::def::first), [projection::def::extraction](projection.md#projection::def::extraction), [projection::def::scales](projection.md#projection::def::scales)

**Definition (Algorithm 1, one projection at uniform precision).**
For $d\ge2$ perform [preprocessing](local.md#local::prop::preprocessing), using a prescribed good prime of $O(\log D)$ bits if given. If $r=1$ return $f$ with the recorded multiplicity and the signed content.

For $r\ge2$ take the least power $P$ of $p$ at least $2^{4096n(D+r^2)}$, use the [scales](projection.md#projection::def::scales) and [lift](local.md#local::lem::tree) all local factors once to $P$. Repeat the following trial.

1. Draw fresh weights for the [first projection](projection.md#projection::def::first) at $P$ and compute its column.
2. Apply [extraction](projection.md#projection::def::extraction) to this column alone. Group equal columns of the returned list of short rows restricted to the original $r$ coordinates.
3. Apply [certificate](local.md#local::lem::certificate) to the groups at $P$. On success return the signed content and the certified factors with their multiplicities. Otherwise discard this trial and keep the lifted data.

---

<a id="single::thm::uniform"></a>`thm::uniform` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [local::def::blocks](local.md#local::def::blocks), [def::algorithm](#single::def::algorithm)

**Theorem (Single projection).**
For each fixed $9/4<\omega\le3$ let $\alpha(\omega)=5+1/(5-\omega)$. On every input of degree $d\ge2$, [Algorithm 1](#single::def::algorithm) is Las Vegas with expected bit cost
$$
\boxed{\displaystyle
\widetilde O_\omega\bigl(\mathbb E[r^{\alpha(\omega)}+d^2(d+r^2+H)]\bigr)}.
$$
The expectation on the right is over the choice of the good prime. It can be omitted if a good prime of $O(\log D)$ bits is prescribed.

With the matrix cost of [costs](model.md#model::def::costs), the conditional expected cost after preparation is
$$
\widetilde O\left(r^{\alpha(\sigma)}\Psi(r)+n^2(D+r^2)\right).
$$

**Proof.**
Apply [preprocessing](local.md#local::prop::preprocessing) and condition on its entire output. If $r=1$, the squarefree part is irreducible by degree preservation and its multiplicity is known.

Assume $r\ge2$. Use the precision of [separation](#single::lem::separation), lift by [tree](local.md#local::lem::tree), draw a fresh first projection and extract rows by [extraction](projection.md#projection::def::extraction).
By [short_rows](projection.md#projection::prop::short_rows) the row space always contains $W$. By [witnesses](projection.md#projection::lem::witnesses) and [separation](#single::lem::separation) all extracted rows belong to $W$ except with probability at most $\pi_r<1/2$.
By [certificate](local.md#local::lem::certificate) every accepted output is correct, and the trial succeeds whenever the row space equals $W$. Redrawing the weights independently gives the same bound conditional on every previous failure. The expected number of trials is less than two.

The rational space need not be put in echelon form for this test. Equality on any spanning list is equality on its span. Sorting the projected columns of $O(r)$ entries of $O(r)$ bits costs $\widetilde O(r^3)$ bits.
The modulus has $K=O(n(D+r^2)+\log p)$ bits and is computable by binary search on the exponent with quasi-linear work up to logarithms. Sample each weight by rejection in a binary interval less than twice its range. Lifting, projection and certification cost $\widetilde O(nK)$ in expectation, with the additional reduction cost from [short_rows](projection.md#projection::prop::short_rows).
Since $\log p=O(\log(dD))$, this proves the conditional estimate. This also covers the return for $r=1$. Use $n\le d$ and average over the preparation. Its expected cost $\widetilde O(dD)$ is absorbed by $d^2(D+r^2)$. Apply [exponents](model.md#model::prop::exponents) to get the stated estimate. $\blacksquare$
