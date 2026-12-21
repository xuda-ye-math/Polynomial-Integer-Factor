---
namespace: precision
imports:
  - model.md
  - schedule.md
---

# Computing at the precision of an active interval

We implement the alternating phases<sup>[phases](schedule.md#schedule::def::phases)</sup> for the triangular matrices used in polynomial recombination. Every call returns an exact integer change of rows. Numerical choices use dyadic arrays. We prove their accuracy using only the number of scheduled operations.

---

<a id="precision::def::metric"></a>`def::metric`

**Definition (Triangular models).**
Write a row system in orthonormal coordinates as a lower triangular array $A$ with positive diagonal. Its squared orthogonal lengths are $A_{ii}^2$, where orthogonalization removes all preceding rows. A size-reduced array has $|A_{ij}|\le A_{jj}/2$ for $j<i$. For two full row rank systems with the same row count write

$$
 A\sim_\eta B
 \quad\Longleftrightarrow\quad
 2^{-\eta}BB^{\mathsf T}\preceq AA^{\mathsf T}\preceq2^\eta BB^{\mathsf T}
$$

in the positive semidefinite order. Matrix norms are Euclidean operator norms. Each model has a scale which is a power of two. Divide it out when comparing with the true rows.

---

<a id="precision::lem::invariance"></a>`lem::invariance` << [def::metric](#precision::def::metric)

**Lemma (Propagation of metric error).**
Errors add under composition. The same error bound holds after a common invertible change of rows, or after restricting to an interval and projecting off all preceding rows. The logarithms of corresponding squared orthogonal lengths differ by at most $\eta$.

**Proof.**
The inequalities bound the squared norm of every linear combination, giving composition and the change of rows. For fixed coefficients on an interval, minimize that squared norm over all coefficients on preceding rows, with zero coefficients on later rows. Each inequality passes to the minima. In triangular coordinates this projection takes precisely the diagonal subarray on the interval. Use a singleton to obtain the last claim. $\blacksquare$

---

<a id="precision::lem::triangular"></a>`lem::triangular` << [def::metric](#precision::def::metric), [model::def::costs](model.md#model::def::costs)

**Lemma (Exact triangular operations).**
On an array of order $w\le b$, suppose entries are dyadic with a common denominator and numerators of $O(b)$ bits, and both the norm and inverse norm are $2^{O(b)}$. Exact size reduction and its integer row transformation cost $\widetilde O(\mathcal M(w)b)$ bit operations. The same bound applies to triangular substitution with $O(w)$ right-hand sides, rounding quotients to a fixed dyadic mesh of $O(b)$ bits when all intermediates have $O(b)$ bits.

**Proof.**
Split the diagonal in two halves. Size-reduce each half recursively, applying both changes to the corresponding full rows. Reduce the bottom left rectangle against the upper rows in descending column order by subtracting nearest integral multiples. This keeps the diagonal unchanged. For the rectangle solve its right half first, update the left residuals by a matrix product, then solve on the left. Reverse the order for forward substitution. Ties can always go to the smaller integer.

A diagonal subarray and its inverse are subarrays of the original matrix and its inverse. The reduced unit lower triangular factor has entries bounded by one and inverse norm at most $w2^w$ by substitution. Its diagonal factor has the original diagonal. Thus the reduced subarray and its inverse have norms $2^{O(b)}$, as does the integer transform obtained by multiplying by the inverse of the input subarray. These bounds apply recursively.

Within a rectangle solve the multipliers already determined are the corresponding entries of the completed solve. They are bounded by the norm of the reduced upper inverse times the sum of the initial and final rectangle norms. This also bounds the partial residuals up to products and sums of $O(w)$ terms. All these integer operations preserve the common denominator, so all working lengths are $O(b)$.

At block width $j$ a solve uses $O((w/j)^2)$ products of order $O(j)$ after splitting the right-hand sides. Their bit cost is bounded by $\widetilde O(\mathcal M(w)b)$ by [costs](model.md#model::def::costs). Summing over widths, and then over the diagonal recursion for size reduction and composition of the transformations, costs only fixed logarithmic factors. Scalar quotients use [arithmetic](model.md#model::prop::arithmetic). $\blacksquare$

---

<a id="precision::lem::rebuild"></a>`lem::rebuild` << [def::metric](#precision::def::metric), [schedule::def::slots](schedule.md#schedule::def::slots), [model::def::costs](model.md#model::def::costs)

**Lemma (Dyadic reconstruction).**
Let $w\le b$, $b\ge\ell$ and $T=4096b$ be integers. Suppose a positive definite dyadic matrix $K=XX^{\mathsf T}$ of order $w$ has $O(b)$-bit entries and spectrum in $[2^{-256b},2^{256b}]$. One can compute a lower triangular $L$ on the mesh $2^{-T}$ with positive diagonal and $L\sim_{M^{-200}}X$ in $\widetilde O(\mathcal M(w)b)$ bits.

**Proof.**
At order one round the positive square root to the mesh. At a split recursively factor $K_{11}$, then solve $L_{21}L_{11}^{\mathsf T}\simeq K_{21}$ in ascending column order, rounding each quotient once to the mesh. All sums and products before a division are exact. Complete the recursion on

$$
K_{22}-L_{21}L_{21}^{\mathsf T}.
$$

The common denominator of every recursive input divides the least common multiple of the initial denominator and $2^{2T}$.

For a scalar pivot $s_0$, rounding changes its square by at most $2^{-T}(2\sqrt{s_0}+2^{-T})$. For the rectangular solve, a completed column $j$ has residual at most $2^{-T}|(L_{11})_{jj}|$ per entry, because later unknowns do not enter that column. Regard the residual as an additive perturbation on the current matrix, with its transpose for an off-diagonal block.

These errors can be placed on their own trailing coordinates of the original matrix. Indeed, for fixed eliminated data, adding $E$ to the trailing block also adds exactly $E$ to its Schur complement. Once a leading block or rectangle has been processed, the next Schur complement uses its actual computed entries.

As long as the cumulative perturbation has norm below $2^{-256b-1}$, all principal blocks and Schur complements in use have spectrum in $[2^{-256b-1},2^{256b+1}]$. For a Schur complement minimize the quadratic form over the preceding coordinates for the lower bound and set those coordinates to zero for the upper bound. In particular the next diagonal stays positive on the mesh. Each residual entry has magnitude below $2^{132b-T}$. There are at most $2w^2$ such entries counting copies. Thus even their absolute sum is at most

$$
2w^2\,2^{132b-T}<2^{-256b-3}M^{-200}.
$$

Induction justifies the spectral bounds throughout. Relative to $K$ the norm error is below $M^{-200}/8$, which gives the asserted logarithmic error.

Every completed portion of a triangular solve satisfies the perturbed equation on the corresponding leading columns. The spectral bounds control the inverse of that portion of the triangular factor, so these columns and partial sums have magnitude $2^{O(b)}$. The denominator bound gives $O(b)$-bit intermediates. Use [triangular](#precision::lem::triangular) for the solves, [arithmetic](model.md#model::prop::arithmetic) for scalar roots and division, and the matrix budget for the remaining products. The two diagonal subproblems at each split give the stated total. $\blacksquare$

---

<a id="precision::def::instance"></a>`def::instance` << [def::metric](#precision::def::metric), [schedule::def::slots](schedule.md#schedule::def::slots)

**Definition (Initial rows and profile).**
Use [slots](schedule.md#schedule::def::slots) with a square lower triangular integer matrix $A_0$ of order $m\le3r$, positive diagonal and

$$
\max(\|A_0\|,\|A_0^{-1}\|)\le 2^{512M\Lambda}.
$$

The first $m$ slots are active. The true rows are the initial rows acted on by the exact integer transformations, in chronological order. For their Gram–Schmidt vectors $b_i^*$ put $x_i=\log\|b_i^*\|^2$. The initial range is at most $2048M\Lambda\le M^{10}$, since $k\le\ell-1$ and $\Lambda\le M^5$. A row operation confined to an interval preserves the orthogonal lengths outside it. Size reduction preserves all of them.

---

<a id="precision::def::routine"></a>`def::routine` << [def::metric](#precision::def::metric), [def::instance](#precision::def::instance), [schedule::def::slots](schedule.md#schedule::def::slots), [schedule::def::phases](schedule.md#schedule::def::phases)

**Definition (Recursive change of rows).**
Size-reduce $A_0$ exactly, saving the transformation. The root takes this reduced matrix at scale one. A child takes the diagonal subarray of the current reduced parent model on its active interval and inherits the scale. At each node proceed as follows.

1. If at most one slot is active, return the identity. Otherwise estimate the unscaled log lengths by the floors of the logarithms of the squared model diagonals, subtracting twice the log of the scale. Use integer bit lengths. With $u$ slots put

   $$
   b=\max_i\widehat y_i-\min_i\widehat y_i+u+\ell+10,\qquad T=4096b .
   $$

   Multiply the array by a power of two making its smallest diagonal lie in $[1,2)$, update the scale, round entries to the mesh $2^{-T}$ and size-reduce exactly. Call the result $A$ and its integer size transformation $W$.
2. If $u=2$, use Schönhage's planar algorithm on this dyadic pair, making the first vector shortest. Size-reduce the second row against the first. For the combined integer operation $V$, return $VW$.
3. Otherwise follow [phases](schedule.md#schedule::def::phases). In each phase freeze $A$ and compute estimates as in step 1 for the trimming decisions. Call the children on their active diagonal subarrays. Insert the returned integer transformations into a block diagonal identity to form $U$ on the parent's active rows.
4. In that same phase compute $X=UA$ and $K=XX^{\mathsf T}$ exactly. Compute $L$ by [rebuild](#precision::lem::rebuild) on the parent's mesh. Take the exact size transformation $V$ of $L$ and set $A\gets VL$, $W\gets VUW$. After all phases return $W$.

At the root compose the result on the right with the saved initial size transformation. Store the final reduced model for the proof. Only the integer transformations from the children enter the parent update.

---

<a id="precision::lem::pair"></a>`lem::pair` << [def::metric](#precision::def::metric), [def::routine](#precision::def::routine), [schedule::def::profile](schedule.md#schedule::def::profile), [model::def::costs](model.md#model::def::costs)

**Lemma (A planar update).**
On a nonsingular dyadic pair represented with $O(b)$ bits the planar operation costs $\widetilde O(b)$ bits. On its model log lengths it acts as in [profile](schedule.md#schedule::def::profile) and the new drop is below $1/2$.

**Proof.**
The two squared orthogonal lengths and the projection coefficient are rational with $O(b)$ bits. Apply the two-dimensional algorithm in [NS_planar](references.md#references::ref::NS_planar) in the row convention. Final size reduction uses one rational quotient.

The first new squared length is at most the old first one. It is at least the smaller of the two old orthogonal squared lengths, by projecting a nonzero integer combination off the first row when its second coefficient is nonzero. The product of orthogonal lengths is invariant. This gives precisely an interpolation between the old pair and its sorted pair, allowing equality. The second vector cannot be shorter than the new first. Its parallel component has length at most half the new first length. Hence its orthogonal squared length is at least $3/4$ of the first squared length and $\log(4/3)<1/2$. $\blacksquare$

---

<a id="precision::prop::accuracy"></a>`prop::accuracy` << [def::metric](#precision::def::metric), [def::instance](#precision::def::instance), [def::routine](#precision::def::routine), [schedule::def::profile](schedule.md#schedule::def::profile), [schedule::def::slots](schedule.md#schedule::def::slots)

**Proposition (Accuracy for the whole execution).**
The routine is well-defined. At the checkpoints used for decisions, each model after removing its scale has log metric error below $M^{-160}$ relative to the corresponding true projected rows. There is a comparison profile $y$ starting at $x$ and satisfying

$$
\|x-y\|_\infty<M^{-120},\qquad
|\widehat y_i-y_i|<2.
$$

In every two-slot call the comparison profile finishes with drop at most one. After conversion to a call's own mesh, its local arrays and transformations have $O(b)$ bits per entry. The initial size transformation saved outside the recursion and the final exact multiplication at the root have the separate $O(M\Lambda)$ bit length per entry.

**Proof.**

1. **Comparison during the computation.** Consider the first possible failure of the error or size estimates below. Until then, perform each update conceptually on the true rows as well. Within a phase process children in increasing slot order. Earlier disjoint operations preserve the span projected out for a later child. By [invariance](#precision::lem::invariance) a child starts with the parent's error, even though all decisions in a phase use its frozen model.

   A completed phase has the exact combined integer action $U$. At that point the parent applies $U$ to its own model, with just one new reconstruction error. Its own error has thus been carried once through that phase. All size reductions are exact changes of rows.

   At a planar call apply the interpolation of [pair](#precision::lem::pair) to $y$ with the same parameter as for the model. Removing a common scale just translates both log lengths. The discrepancy from $x$ increases by at most twice the metric error, using [invariance](#precision::lem::invariance) before and after the step and nonexpansiveness in [profile](schedule.md#schedule::def::profile). At other updates the true orthogonal lengths are unchanged or have already been accounted for inside the children. Thus the comparison values in any call stay in its initial range regardless of trimming.

2. **One new rounding.** At entry a diagonal subarray is size-reduced. After rescaling, the smallest diagonal lies in $[1,2)$ and the range of squared diagonal logs is at most $b+1$. A size-reduced array is a unit lower triangular factor times its diagonal. The unit factor and its inverse have norms at most $u2^u$. Thus both the rescaled array and its inverse have norm at most $2^{5b}$. For the rounding perturbation $E$, its norm after multiplication by the inverse is at most $u2^{5b-T}$. Bounding the perturbed norm of every row combination by the triangle inequality gives a log metric error below $M^{-200}$.

3. **Lengths and transformations.** At any later reduced checkpoint in this call, the range containment in step 1 keeps the normalized squared diagonal logs between $-10$ and $b+10$. Indeed at entry they lie between $0$ and $b+3$, and the metric and comparison errors at either end total less than one. The same unit triangular argument bounds the model and its inverse by $2^{20b}$. For the dyadic pair after the planar step use its exact triangular representation just for this bound.

   Let $A_{\rm in}$ denote the normalized array on entry before rounding and $A_{\rm out}$ the current reduced model in the same scale. Their comparison under the accumulated transformation $W$ gives $A_{\rm out}\sim_\eta W A_{\rm in}$ for $\eta<1$ by adding errors. Consequently

   $$
   \|W\|\le 2^{\eta/2}\|A_{\rm out}\|\,\|A_{\rm in}^{-1}\|,\qquad
   \|W^{-1}\|\le 2^{\eta/2}\|A_{\rm in}\|\,\|A_{\rm out}^{-1}\|.
   $$

   Both are at most $2^{50b}$. The same bounds hold at the end of every child with its own budget. The entry range of $y$ is within four of the range of the estimates. Range containment gives a child budget at most $b+8\le2b$. The block diagonal transformation $U$ and its inverse therefore have norms at most $2^{100b}$. This bounds $X=UA$ and its inverse by $2^{120b}$ and places the spectrum of $XX^{\mathsf T}$ inside the interval of [rebuild](#precision::lem::rebuild). That lemma gives a new error below $M^{-200}$ before the next exact size reduction.

   The initial transformation acts on $A_0$ before normalization. Apply [triangular](#precision::lem::triangular) at bit length $O(M\Lambda)$ to this step. The local root budget is also $O(M\Lambda)$, so composing its transformation with the saved one and multiplying back use $O(M\Lambda)$ bits per entry.

   The dyadic denominators are controlled by the mesh and its square. The bounds above and [triangular](#precision::lem::triangular) give $O(b)$ bits for each working entry. The overall scale is stored by its exponent. Its magnitude as an exponent is $O(M\Lambda)$ by the root range and the initial norm bounds, so its storage takes $O(\ell)$ bits.

4. **Closing the estimates.** By [count](schedule.md#schedule::lem::count) there are fewer than $M^{30}$ events, regardless of any drop guarantee. The total log metric error is at most $M^{30}M^{-200}<M^{-160}$. The accumulated discrepancy is at most $2M^{30}M^{-160}<M^{-120}$. The integer floor adds less than one to a diagonal estimate. The comparison drop at a planar exit is at most $1/2+2(M^{-120}+M^{-160})<1$. These bounds exclude the first failure. No bound on the total sum of the working precisions has been used. $\blacksquare$

---

<a id="precision::cor::node"></a>`cor::node` << [def::routine](#precision::def::routine), [def::instance](#precision::def::instance), [model::def::costs](model.md#model::def::costs), [schedule::def::slots](schedule.md#schedule::def::slots)

**Corollary (Local cost).**
Outside its children a call of budget $b$ on $u$ slots costs $\widetilde O(q^2\mathcal M(u)b)$ bits, with $q=1$ at $u=2$. Charge the initial exact size reduction separately at $\widetilde O(\mathcal M(M)M\Lambda)$.

**Proof.**
At each phase charge formation and conversion of all child inputs to the parent. The disjoint diagonal blocks have at most $u^2$ entries in total. By [accuracy](#precision::prop::accuracy) their conversion costs $\widetilde O(u^2 b)$ bits. All other operations per phase, including a full parent reconstruction, exact compositions and size reduction, cost $\widetilde O(\mathcal M(u)b)$ by [rebuild](#precision::lem::rebuild) and [triangular](#precision::lem::triangular). There are $O(\ell q^2)$ phases, with $\ell$ logarithmic in $r$. At a leaf use [pair](#precision::lem::pair).

The first reading and normalization of the root input are charged to initialization. The initial reduction uses [triangular](#precision::lem::triangular) at bit length $O(M\Lambda)$ by [instance](#precision::def::instance). All logarithmic powers are independent of depth. $\blacksquare$
