---
namespace: stages
imports:
  - model.md
  - local.md
  - projection.md
  - pivots.md
  - batch.md
  - rank.md
---

# The second projection and the excess dimension

Use a stage<sup>[state](pivots.md#pivots::def::state)</sup> after selection with $|I|\le8s$. The proof uses the true blocks for analysis only. Precision at a selected index can lie above or below the common precision.

---

<a id="stages::def::second"></a>`def::second` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [pivots::def::state](pivots.md#pivots::def::state), [batch::def::budget](batch.md#batch::def::budget), [projection::def::extraction](projection.md#projection::def::extraction)

**Definition (Second projection and update).**
For $i\in I$ take the smallest power $P_i$ of $p$ with
$$
m_i\log P_i> nY/s.
$$
Let $G_i=F_i(P_i)$, independently sample $\xi_i$ uniformly in $(\mathbb Z/P_i)^{m_i}$ after selection, and set
$$
\mathcal L_i(T)=\langle\xi_i,T\bmod(P_i,G_i)\rangle/P_i\bmod1,\qquad
\mathcal L=\sum_{i\in I}\mathcal L_i .
$$
Obtain integers $0\le a_j<P_0$ with $\|a_j/P_0-\mathcal L(X^j)\|_{\mathbb T}\le 1/P_0$ for $0\le j<n$ by [transpose](batch.md#batch::thm::transpose). For $i\in I$ set $\rho_i=\lceil P_0\mathcal L_i(f')-1/2\rceil\bmod P_0$, breaking ties downward as in that computation. Take $\rho_i=0$ elsewhere. Using derivatives at $P_0$, form
$$
\theta^{(1)}_i=(\langle a,D_i\rangle-\rho_i)/P_0\bmod1 .
$$
Empty selection gives a zero second column. Use [extraction](projection.md#projection::def::extraction) on both columns to produce $Z$. Set $V'=\operatorname{row}_{\mathbb F_2}(Z\bmod2)$ and update $V$ to $V\cap V'$ by [intersections](pivots.md#pivots::lem::intersections).

---

<a id="stages::lem::precision"></a>`lem::precision` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [pivots::def::state](pivots.md#pivots::def::state), [def::second](#stages::def::second), [batch::def::budget](batch.md#batch::def::budget), [model::def::costs](model.md#model::def::costs)

**Lemma (Construction and retention).**
Building the second column costs $\widetilde O((n+1)Y\Phi(n+1))$ expected bits for fixed stage data before the independent draws. For every draw the sum over each true block lies within $1/(4S)$ of an integer. The update always preserves $W_2$.

**Proof.**
Minimality and the size cap give
$$
\sum_{i\in I}m_i\log P_i\le |I|nY/s+n\log p\le8nY+n\log p .
$$
Compute once $b_0=\max\{j\ge0:p^{sj}\le2^{nY}\}$ by binary search with integer powering, costing $\widetilde O(nY)$ bits. For example search up to $\lceil nY/(s\lfloor\log p\rfloor)\rceil$. Then $P_i=p^{1+\lfloor b_0/m_i\rfloor}$. By [state](pivots.md#pivots::def::state), $\log p=O(\log(dD))=O(Y)$ and $\log P_0<Y+\log p$. Thus
$$
\sum_{i\in I} m_i K_i\le8nY+n(\log p+1)=O(nY).
$$
This meets [budget](batch.md#batch::def::budget) with $N=n+1$ and $P_*=P_0$. Discard the last transpose coefficient, which corresponds to $X^n$. Apply [unequal_lifts](batch.md#batch::cor::unequal_lifts) to $f$, [transpose](batch.md#batch::thm::transpose) for the weights and [remainders](batch.md#batch::thm::remainders) to $f'$ for the corrections.
The three operations each use $\widetilde O((n+1)Y\Phi(n+1))$ bits with fixed logarithmic powers by those results. Both polynomials have coefficients smaller than $2^Y$ by [height](model.md#model::lem::height). For each correction first reduce the scalar product modulo $P_i$, multiply by $P_0$, divide by $P_i$ with nearest rounding and reduce modulo $P_0$.
Sampling by rejection and these corrections cost $\widetilde O(\sum_{i\in I}m_i(K_i+Y))$ plus initialization in $\widetilde O(nY)$. Apply [tree](local.md#local::lem::tree) at $P_0$, where $D\le Y$ and all input residues have $O(Y)$ bits.

Use the integer $T_\nu$ of [identities](local.md#local::lem::identities). Its image at each $G_i$ equals $(w_\nu)_i f'$ even when $P_i>P_0$. At $P_0$ the weights $a_j$ are integers, so the block sum can be evaluated using $T_\nu$ itself.
The exact functional contributions cancel the unrounded corrections. Thus the distance is at most $(nU+r)/P_0<1/(4S)$ by [height](model.md#model::lem::height) and the choice of $Y$. The first column has the same guarantee by [witnesses](projection.md#projection::lem::witnesses).
Apply [short_rows](projection.md#projection::prop::short_rows) and [intersections](pivots.md#pivots::lem::intersections). $\blacksquare$

---

<a id="stages::lem::records"></a>`lem::records` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [projection::def::first](projection.md#projection::def::first), [pivots::def::state](pivots.md#pivots::def::state), [def::second](#stages::def::second), [rank::def::records](rank.md#rank::def::records)

**Lemma (Simultaneous congruences).**
Apply [witnesses](projection.md#projection::lem::witnesses) at $j=r$, $P=P_0$ to $\mathcal A=\{z\in\mathbb Z^r:\|z\|_\infty\le R\}$. Assume its conclusion. Conditional on any history through selection in this stage, except with probability at most $\pi_r$, all rows returned by extraction satisfy the congruences and bounds in [records](rank.md#rank::def::records) with $j=r$, common modulus $P_0$ and target moduli $P_i$.

**Proof.**
Before drawing the $\xi_i$, fix a witness $q,T$ for every $z\in\mathcal A$ passing the first test with distance at most $E=(1+r)R/S$. Thus $q<J$, $T\equiv D_{P_0}(qz)\pmod{P_0}$ and $\|T\|_\infty\le T_*=2^{10D_p+600Lr}$. If this row also passes the second test with distance at most $E$, multiply that test by $q$. In the integer pairing with weights $a_j$ at $P_0$, replace the scaled derivative by $T$ before estimating errors. This gives

$$
\left\|\sum_{i\in I}\mathcal L_i(T-qz_i f')\right\|_{\mathbb T}
\le JE+\frac{nT_*+rJR}{P_0}<\frac{1}{4J}.
$$

Indeed, the transpose contributes at most $\|T\|_1/P_0$ and rounding the corrections costs at most $rJR/P_0$. By [scales](projection.md#projection::def::scales) and [state](pivots.md#pivots::def::state), $JE<1/(8J)$ and $8J(nT_*+rJR)<2^Y$.

If no $1\le k<J$ satisfies

$$
k(T-qz_i f')=0\bmod(P_i,G_i)\qquad(i\in I),
$$

then at each such frequency at least one independent uniform coordinate gives a nontrivial additive character. Thus the Fourier coefficient vanishes. By [concentration](projection.md#projection::lem::concentration) the second test passes for this fixed vector with probability below $5/J$. A union bound over $\mathcal A$ costs at most $\pi_r$. By [short_rows](projection.md#projection::prop::short_rows) both tests hold for every returned row. Consequently, outside the exceptional event we may take $u=kqz$ and polynomial $kT$ for each row, using $k=1$ for empty $I$. The record bounds follow from

$$
J^2R\le 2^{80Lr},\qquad JT_*\le 2^{10D_p+640Lr}.
$$

Neither frequency has to be a unit. $\blacksquare$

---

<a id="stages::prop::progress"></a>`prop::progress` << [local::def::blocks](local.md#local::def::blocks), [pivots::def::state](pivots.md#pivots::def::state), [def::second](#stages::def::second), [projection::def::scales](projection.md#projection::def::scales), [rank::def::records](rank.md#rank::def::records)

**Proposition (Excess dimension after a binary intersection).**
Suppose $I$ contains every pivot from a block with at least two pivots and the simultaneous congruences of [records](#stages::lem::records) hold. Then

$$
\dim_{\mathbb F_2}(V\cap V')-t<s.
$$

**Proof.**
Let $\partial$ take differences from one reference index in each nonempty $I\cap I_\nu$. View it as an integer matrix acting on the right. Its kernel on $V$ modulo two equals $W_2$. Indeed entries of a kernel vector agree at all pivots within each block, including trivially the single-pivot blocks. By [pivot_count](pivots.md#pivots::lem::pivot_count) a linear combination of the indicators agrees at all pivots, and restriction to the pivots is injective.

The indicators survive by [precision](#stages::lem::precision). Apply rank-nullity, then lift a nonzero binary minor of the difference matrix of the original rows to an odd integer minor. This gives

$$
\dim(V\cap V')-t
\le\operatorname{rank}_{\mathbb F_2}(Z\partial\bmod2)
\le\operatorname{rank}_{\mathbb Q}(Z\partial)
\le\sum_\nu k_\nu.
$$

The frequency multipliers enter only after passing to rational rank, since an even multiplier may kill a binary row. Apply [bound](rank.md#rank::prop::bound) with $j=r$, $P=P_0$, and $Q=nY/s$. The selected precisions have $m_i\log P_i>Q$, so

$$
\sum_\nu k_\nu\le\frac{2048n(D_p+Lr)}{nY/s}=\frac{s}{32}<s.
\qquad\blacksquare
$$
