---
namespace: pivots
imports:
  - local.md
  - projection.md
  - model.md
---

# Selecting local components without knowing the factors

Use the block space<sup>[blocks](local.md#local::def::blocks)</sup> and scales<sup>[scales](projection.md#projection::def::scales)</sup>. The algorithm knows neither $W$ nor $t$. A selection is used only to decide which local congruences to test.

---

<a id="pivots::def::state"></a>`def::state` << [local::def::blocks](local.md#local::def::blocks), [projection::def::scales](projection.md#projection::def::scales), [projection::def::first](projection.md#projection::def::first)

**Definition (State and stage).**
Use the prime $p$ and table returned by [preprocessing](local.md#local::prop::preprocessing), so $\log_2 p=O(\log(dD))$. Suppose $r\ge2$. Set
$$
Y=65536(D+r^3),\qquad P_0=\min\{p^a:p^a\ge2^Y\}.
$$
Here $P_0$ uses positive integer exponents. The bound $Y\le\log_2 P_0<Y+\log_2 p$ follows from minimality. Lift all local factors to $P_0$. Start each trial with $V=\mathbb Q^r$ and one fresh first projection at $P_0$. Use stages
$$
s=\lfloor r/2\rfloor,\ \lfloor r/4\rfloor,\ \ldots,\ 1
$$
stopping at the last positive value. Each stage starts with $V\supseteq W$, $h=\dim V$. Write $\mathcal P$ for a set of $h$ pivot indices giving a coordinate isomorphism from $V$ to $\mathbb Q^h$. Use normalized rows $v^{(i)}$ for $i\in\mathcal P$, restricting to the respective standard unit vectors on $\mathcal P$.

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
d\,4^{-\lceil8\log_2(2d)\rceil}.
$$
The work outside linear algebra is $\widetilde O(nY+n^2+r^4)$ in expectation for row entries of $\widetilde O(r^2)$ bits. Restart the trial if $|I|>8s$.

**Proof.**
Mark every pivot whose normalized row is not a zero-one vector. Among remaining rows, greedily mark pairs with intersecting supports, removing both from consideration until the unmarked supports are disjoint. This can be done by scanning pairs once.
By [pivot_count](#pivots::lem::pivot_count), every nonbinary row belongs to a block with multiple pivots. Each marked pair involves at least one such pivot, since two single-pivot rows represent disjoint blocks.

Draw a fresh common list of $\lceil8\log_2(2d)\rceil$ independent uniform table primes with replacement. For every unmarked row apply [candidate](local.md#local::def::candidate) to its support at $P_0$. Mark the row on failure, including unequal multiplicities. On success, mark it if the candidate fails to divide $f$ modulo any sampled prime preserving the candidate degree. Return all marked indices.

A row from a single-pivot block cannot fail these candidate or divisibility tests. Conversely the support of a normalized binary row contains just one pivot. If its candidate really divides $f$, the prescribed reduction makes that support a union of blocks.
Each contains a pivot, so the support is one single-pivot block. Any remaining row from a multiple-pivot block thus tests a nondivisor. By [primes](local.md#local::lem::primes) the miss probability for that row is at most $4^{-\lceil8\log_2(2d)\rceil}$.
Take a union bound. The count follows since each multiple-block pivot accounts for at most two marks, and [pivot_count](#pivots::lem::pivot_count) bounds their number.

Disjointness permits all remaining candidates to be built with total degree $n$ or less. Reduce $f$ once per sampled prime and share the residue among all candidates. Use [arithmetic](model.md#model::prop::arithmetic) to obtain the stated modular costs, even with a separate polynomial division for each support at each sampled prime.
Scanning rows for zero-one entries costs $\widetilde O(r^4)$ and support comparisons use $O(r^3)$ Boolean operations. $\blacksquare$

---

<a id="pivots::lem::intersections"></a>`lem::intersections` << [def::state](#pivots::def::state), [projection::def::scales](projection.md#projection::def::scales), [model::def::costs](model.md#model::def::costs)

**Lemma (Computing the successive spaces).**
Suppose $V$ is the intersection of the rational spans of at most $\lfloor\log_2 r\rfloor$ lists of at most $3r$ integer rows each, of length $r$ with entries bounded by $R$. The empty intersection means $\mathbb Q^r$. Normalized pivot rows have entries of $\widetilde O(r^2)$ bits and can be computed in $\widetilde O(r^5)$ bits.

**Proof.**
Keep the original lists $Z_l$ and use a single homogeneous system $v=x_l Z_l$ for all $l$, with unknown vector $v$ and separate coefficient vectors $x_l$. Order the columns for all $x_l$ before the columns for $v$. Eliminate in this order, skipping unavailable pivots and using row exchanges.
The constraints left on $v$ alone are necessary and sufficient since each eliminated variable can be solved by back substitution. Free coordinates among $v$ give the required isomorphism.

For detail, use fraction-free elimination. After a nonsingular pivot block $A_0$, each remaining entry is the determinant of $A_0$ bordered by its row and column. The next such determinant is obtained by a two-by-two determinant on these entries divided exactly by $\det A_0$, by the Schur complement identity, starting with empty determinant one.
Thus intermediates have at most a constant times the maximal minor bit length. The system has size $O(r\log(2r))$ with $O(r)$-bit input entries, giving $\widetilde O(r^2)$ bits per minor by Hadamard.

Set nonpivot auxiliary coordinates to zero. Solve for all pivot coordinates for each free coordinate vector of $v$ using the determinant of the full pivot submatrix as a common denominator. Cramer's rule bounds the scaled solutions by minors.
Back substitution after scaling uses exact divisions and sums of at most $O(r\log(2r))$ products of these sizes. The cubic count of arithmetic operations and [arithmetic](model.md#model::prop::arithmetic) give the cost. $\blacksquare$
