---
namespace: stages
imports:
  - model.md
  - local.md
  - projection.md
  - pivots.md
  - batch.md
---

# The second projection and the dimension decrease

Use a stage<sup>[state](pivots.md#pivots::def::state)</sup> after selection with $|I|\le8s$. The proof uses the true blocks for analysis only. Precision at a selected index can lie above or below the common precision.

---

<a id="stages::def::second"></a>`def::second` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [pivots::def::state](pivots.md#pivots::def::state), [batch::def::budget](batch.md#batch::def::budget)

**Definition (Second projection and update).**
For $i\in I$ take the smallest power $P_i$ of $p$ with
$$
m_i\log_2 P_i> nY/s.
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
Empty selection gives a zero second column. Use [extraction](projection.md#projection::def::extraction) on both columns to produce $Z,V'$. Update $V$ to $V\cap V'$.

---

<a id="stages::lem::precision"></a>`lem::precision` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [pivots::def::state](pivots.md#pivots::def::state), [def::second](#stages::def::second), [batch::def::budget](batch.md#batch::def::budget), [model::def::costs](model.md#model::def::costs)

**Lemma (Construction and retention).**
Building the second column costs $\widetilde O((n+1)Y\Phi(n+1))$ expected bits for fixed stage data before the independent draws. For every draw the sum over each true block lies within $1/(4S)$ of an integer. The update always preserves $W$.

**Proof.**
Minimality and the size cap give
$$
\sum_{i\in I}m_i\log_2 P_i\le |I|nY/s+n\log_2 p\le8nY+n\log_2 p .
$$
Compute once $b_0=\max\{j\ge0:p^{sj}\le2^{nY}\}$ by binary search with integer powering, costing $\widetilde O(nY)$ bits. For example search up to $\lceil nY/(s\lfloor\log_2 p\rfloor)\rceil$. Then $P_i=p^{1+\lfloor b_0/m_i\rfloor}$. By [state](pivots.md#pivots::def::state), $\log_2 p=O(\log(dD))=O(Y)$ and $\log_2 P_0<Y+\log_2 p$. Thus
$$
\sum_{i\in I} m_i K_i\le8nY+n(\log_2 p+1)=O(nY).
$$
This meets [budget](batch.md#batch::def::budget) with $N=n+1$ and $P_*=P_0$. Discard the last transpose coefficient, which corresponds to $X^n$. Apply [unequal_lifts](batch.md#batch::cor::unequal_lifts) to $f$, [transpose](batch.md#batch::thm::transpose) for the weights and [remainders](batch.md#batch::thm::remainders) to $f'$ for the corrections.
The three operations each use $\widetilde O((n+1)Y\Phi(n+1))$ bits with fixed logarithmic powers by those results. Both polynomials have coefficients smaller than $2^Y$ by [height](model.md#model::lem::height). For each correction first reduce the scalar product modulo $P_i$, multiply by $P_0$, divide by $P_i$ with nearest rounding and reduce modulo $P_0$.
Sampling by rejection and these corrections cost $\widetilde O(\sum_{i\in I}m_i(K_i+Y))$ plus initialization in $\widetilde O(nY)$. Apply [tree](local.md#local::lem::tree) at $P_0$, where $D\le Y$ and all input residues have $O(Y)$ bits.

Use the integer $T_\nu$ of [identities](local.md#local::lem::identities). Its image at each $G_i$ equals $(w_\nu)_i f'$ even when $P_i>P_0$. At $P_0$ the weights $a_j$ are integers, so the block sum can be evaluated using $T_\nu$ itself.
The exact functional contributions cancel the unrounded corrections. Thus the distance is at most $(nU+r)/P_0<1/(4S)$ by [height](model.md#model::lem::height) and the choice of $Y$. The first column has the same guarantee by [witnesses](projection.md#projection::lem::witnesses).
Apply [short_rows](projection.md#projection::prop::short_rows). $\blacksquare$

---

<a id="stages::lem::records"></a>`lem::records` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [projection::def::first](projection.md#projection::def::first), [pivots::def::state](pivots.md#pivots::def::state), [def::second](#stages::def::second)

**Lemma (Simultaneous congruences).**
Suppose the event of [witnesses](projection.md#projection::lem::witnesses) holds at $P_0$. Conditional on all history through selection in this stage, except with probability at most $\pi_r$, each extracted row $z$ admits a multiple $u=c_z z$ with $c_z\in\mathbb Z\setminus\{0\}$ and an integer polynomial $T_2$ of degree below $n$ satisfying
$$
\begin{aligned}
T_2&\equiv D_{P_0}(u)\pmod {P_0},&
T_2&\equiv u_i f'\pmod{(P_i,G_i)}\quad(i\in I),\\
\|u\|_\infty&\le2^{72r^2},&
\|T_2\|_\infty&\le 2^{10d+540r^2+H}.
\end{aligned}
$$

**Proof.**
Before drawing the $\xi_i$, fix one witness $q,T$ for each $z\in\mathcal Z$ passing the first distance test. If a fixed such vector passes the second test, multiplication by $q$ gives
$$
\left\|\sum_{i\in I}\mathcal L_i(T-qz_i f')\right\|_{\mathbb T}
\le JE+\frac{nT_*+rJR}{P_0}<\frac1{4J}.
$$
Indeed, in the integer pairing at $P_0$ one can replace $D_{P_0}(qz)$ by $T$ before taking the approximation error. The weights contribute at most $\|T\|_1/P_0$, and all corrections at most $rJR/P_0$. For the strict bound use $JE<1/(8J)$ and $8J(nT_*+rJR)<2^Y$.

If no $1\le k<J$ satisfies
$$
k(T-qz_i f')=0\bmod(P_i,G_i)\quad\text{for every }i\in I ,
$$
then at each such frequency there is a nontrivial additive character on at least one independent uniform coordinate. The corresponding Fourier coefficient vanishes. This uses no invertibility of $kq$. By [concentration](projection.md#projection::lem::concentration) the second test can pass for this vector with probability below $5/J$.
Take a union bound over $\mathcal Z$, then invoke [short_rows](projection.md#projection::prop::short_rows). For the resulting $k$ take $u=kqz$ and $T_2=kT$. The bounds follow from $J^2R$ and $JT_*$. For empty $I$ take $k=1$. $\blacksquare$

---

<a id="stages::prop::progress"></a>`prop::progress` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [pivots::def::state](pivots.md#pivots::def::state), [def::second](#stages::def::second)

**Proposition (Dimension decrease).**
Suppose $I$ includes all pivots in blocks with at least two pivots and each row has the congruences and bounds of [records](#stages::lem::records). Then
$$
\dim(V\cap V')-t<s.
$$

**Proof.**
Form a matrix with one row $u$ per record and adjoin the all-ones row with polynomial $f'$. This additional record obeys the same bounds. For each block put $J_\nu=I_\nu\cap I$. For nonempty $J_\nu$, choose a reference column there and take its differences with all remaining columns in that set. Let $b_\nu$ be the rank of these differences over $\mathbb Q$, zero for empty sets. We claim

<a id="stages::ineq::rank_sum"></a>`ineq::rank_sum (?)`
$$
\sum_\nu b_\nu<s .
$$

For $b_\nu>0$, the restricted matrix has rank $b_\nu+1$, since the differences vanish in the added row and the reference column does not. Choose a nonzero square minor of that order. Combine its rows with the cofactors of its last column and combine their polynomials with the same multipliers.
Denote the resulting full row by $v$ and the polynomial by $T_\nu^*$. The first $b_\nu$ selected entries of $v$ vanish and the last is the nonzero determinant.

Each cofactor is bounded by $r!2^{72(r-1)r^2}$ because $b_\nu\le r-1$. Hence
$$
\|v\|_\infty\le2^{100r^3}<P_0,\qquad
\|T_\nu^*\|_2\le 2^{12d+600r^3+H}.
$$
At the last selected entry the polynomial is nonzero modulo the corresponding local factor at $P_0$, by the first congruence and [identities](local.md#local::lem::identities). Thus $g_\nu$ does not divide it and the resultant is nonzero. For the set $K_\nu$ of the first $b_\nu$ selected indices, the second congruences and [identities](local.md#local::lem::identities) give
$$
\prod_{i\in K_\nu}P_i^{m_i}\mid\operatorname{Res}(g_\nu,T_\nu^*).
$$
The two uses of precision concern different columns and do not require an ordering of $P_i$ and $P_0$.

If any rank is positive, add the logarithms and use Hadamard with $\deg T_\nu^*<n$. The one-norm argument of [height](model.md#model::lem::height) applied to $f$ bounds the product of the true two-norms by $2^n\|f\|_2$. Consequently
$$
\begin{aligned}
(nY/s)\sum_\nu b_\nu
&< n\sum_\nu\log_2\|g_\nu\|_2
   +\sum_\nu\deg(g_\nu)(12d+600r^3+H)\\
&\le n(n+\log_2\|f\|_2+12d+600r^3+H)< nY .
\end{aligned}
$$
This proves [rank_sum](#stages::ineq::rank_sum), also immediate if all ranks vanish.

The simultaneous coordinate difference map on the old $V$ has kernel exactly $W$. Indeed, coordinates of a kernel element agree on all pivots in each block. They then agree with the restriction of a linear combination of block indicators by [pivot_count](pivots.md#pivots::lem::pivot_count).
Pivot restriction is injective. On $V'$ the rank of the map is at most the sum of the $b_\nu$, since each record row is a nonzero scalar times its extracted row. Apply rank-nullity to the intersection using [precision](#stages::lem::precision) and [rank_sum](#stages::ineq::rank_sum). $\blacksquare$
