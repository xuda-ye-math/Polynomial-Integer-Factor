---
namespace: pivots
imports:
  - local.md
  - projection.md
  - model.md
---

# Selecting local components without knowing the factors

Use the block space<sup>[blocks](local.md#local::def::blocks)</sup> and scales<sup>[scales](projection.md#projection::def::scales)</sup>. The intersection is computed over $\mathbb F_2$. The algorithm knows neither the space $W_2$ of block indicators nor its dimension $t$. A selection is used only to decide which local congruences to test.

---

<a id="pivots::def::state"></a>`def::state` << [local::def::blocks](local.md#local::def::blocks), [projection::def::scales](projection.md#projection::def::scales), [projection::def::first](projection.md#projection::def::first), [model::def::input](model.md#model::def::input)

**Definition (State and stage).**
Use the prime $p$ and table returned by [preprocessing](local.md#local::prop::preprocessing), so $\log p=O(\log(dD))$. Suppose $r\ge2$. Set
$$
Y=65536(D_p+Lr),\qquad P_0=\min\{p^a:p^a\ge2^Y\}.
$$
Here $P_0$ uses positive integer exponents. The bound $Y\le\log P_0<Y+\log p$ follows from minimality. Lift all local factors to $P_0$. Start each trial with $V=\mathbb F_2^r$ and one fresh first projection at $P_0$. Use stages
$$
s=\lfloor r/2\rfloor,\ \lfloor r/4\rfloor,\ \ldots,\ 1
$$
stopping at the last positive value. Each stage starts with $V\supseteq W_2$, $h=\dim V$. Write $\mathcal P$ for a set of $h$ pivot indices giving a coordinate isomorphism from $V$ to $\mathbb F_2^h$. Use normalized rows $v^{(i)}$ for $i\in\mathcal P$, restricting to the respective standard unit vectors on $\mathcal P$.

---

<a id="pivots::lem::pivot_count"></a>`lem::pivot_count` << [local::def::blocks](local.md#local::def::blocks), [def::state](#pivots::def::state)

**Lemma (Pivot counts).**
Every true block contains a pivot. Also
$$
w_\nu=\sum_{i\in I_\nu\cap\mathcal P} v^{(i)},\qquad
\sum_{\nu:\,|I_\nu\cap\mathcal P|\ge2}|I_\nu\cap\mathcal P|\le 2(h-t).
$$

**Proof.**
Restriction is injective and $w_\nu$ is nonzero. The identity follows by restriction. For each count $j\ge2$ use $j\le2(j-1)$, and sum the excess over all blocks. $\blacksquare$

---

<a id="pivots::prop::selection"></a>`prop::selection` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [def::state](#pivots::def::state), [local::def::candidate](local.md#local::def::candidate), [model::def::costs](model.md#model::def::costs)

**Proposition (Selection with one-sided divisibility tests).**
Given the normalized rows, one can select $I\subseteq\mathcal P$ with $|I|\le4(h-t)$, also on unsuccessful draws. Conditional on any history before the fresh divisibility samples, the probability of missing a pivot in a block containing at least two pivots is at most
$$
d\,4^{-\lceil8\log(2d)\rceil}.
$$
The work is $\widetilde O(nY+n^2+r^3)$ bits in expectation after normalizing the rows. Restart the trial if $|I|>8s$.

**Proof.**
Start with all pivots unmarked. Scan pairs of unmarked rows. Whenever the supports intersect, mark both pivots and remove both rows from consideration. One pass through the pairs leaves the unmarked supports disjoint.
By [pivot_count](#pivots::lem::pivot_count), each marked pair involves at least one pivot from a block containing two or more pivots, since two single-pivot rows represent disjoint blocks.

Draw a fresh common list of $\lceil8\log(2d)\rceil$ independent uniform table primes with replacement. For every unmarked row apply [candidate](local.md#local::def::candidate) to its support at $P_0$. Mark the row on failure, including unequal multiplicities. On success, mark it if at least one sampled prime preserves the candidate degree and the candidate fails to divide $f$ modulo that prime. Return all marked indices.

A row from a single-pivot block cannot fail these candidate or divisibility tests. Conversely the support of a normalized binary row contains just one pivot. If its candidate really divides $f$, the prescribed reduction makes that support a union of blocks.
Each contains a pivot, so the support is one single-pivot block. Any remaining row from a multiple-pivot block thus tests a nondivisor. By [primes](local.md#local::lem::primes) the miss probability for that row is at most $4^{-\lceil8\log(2d)\rceil}$.
Take a union bound. The count follows since each pivot in a block with two or more pivots accounts for at most two marks, and [pivot_count](#pivots::lem::pivot_count) bounds their number.

Disjointness permits all remaining candidates to be built with total degree $n$ or less. Reduce $f$ once per sampled prime and share the residue among all candidates. Use [arithmetic](model.md#model::prop::arithmetic) to obtain the stated modular costs, even with a separate polynomial division for each support at each sampled prime.
All support comparisons together use $O(r^3)$ Boolean operations. $\blacksquare$

---

<a id="pivots::lem::intersections"></a>`lem::intersections` << [def::state](#pivots::def::state), [local::def::blocks](local.md#local::def::blocks), [projection::def::extraction](projection.md#projection::def::extraction), [projection::def::scales](projection.md#projection::def::scales), [model::def::costs](model.md#model::def::costs)

**Lemma (Computing the successive spaces).**
Suppose $V\supseteq W_2$ is given by a binary basis. Given the integer output $Z$ of [extraction](projection.md#projection::def::extraction) with the block-sum hypothesis of [short_rows](projection.md#projection::prop::short_rows), one can update

$$
V\gets V\cap\operatorname{row}_{\mathbb F_2}(Z\bmod2)
$$

and compute normalized pivot rows in $\widetilde O(r^3)$ bits. The new space still contains $W_2$.

**Proof.**
Each indicator is an integer combination of the rows by [short_rows](projection.md#projection::prop::short_rows), so reduction modulo two preserves it. Read $Z$ in $\widetilde O(r^3)$ bits using its row count and entry bound. Given a basis matrix $A_0$ for the old space, solve $x A_0=y(Z\bmod2)$ over $\mathbb F_2$ by elimination. Map a basis of solutions to the common rows $x A_0$ and reduce these to row echelon form with identity pivot columns. The number of rows and columns in each system is $O(r)$. This gives the cost including normalization. $\blacksquare$
