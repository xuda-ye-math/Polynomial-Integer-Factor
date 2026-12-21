---
namespace: main
imports:
  - model.md
  - local.md
  - pivots.md
  - projection.md
  - stages.md
  - grid.md
  - single.md
  - matrix.md
---

# Two projections and the joint degree and height bounds

Use the factorization task<sup>[input](model.md#model::def::input)</sup>. The number $r$ counts distinct modular factors of the squarefree part. It depends on the choice of the good prime.

---

<a id="main::def::algorithm"></a>`def::algorithm` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [pivots::def::state](pivots.md#pivots::def::state), [projection::def::first](projection.md#projection::def::first), [stages::def::second](stages.md#stages::def::second)

**Definition (Algorithm 2, two projections at unequal precisions).**
For $d\ge2$ perform [preprocessing](local.md#local::prop::preprocessing), using a prescribed good prime of $O(\log D)$ bits if given. If $r=1$ return $f$ with its multiplicity and the signed content. Otherwise take $Y=65536(D+r^3)$ and the least power $P_0$ of $p$ with $P_0\ge2^Y$. [Lift](local.md#local::lem::tree) all factors to $P_0$ once. Repeat the following trial.

1. Start with $V=\mathbb Q^r$. Draw the [first projection](projection.md#projection::def::first) at $P_0$ once and retain it throughout this trial.
2. For each positive $s=\lfloor r/2^j\rfloor$ in order $j=1,2,\ldots$, compute [normalized pivot rows](pivots.md#pivots::lem::intersections) for $V$ and run [selection](pivots.md#pivots::prop::selection) with fresh samples. If more than $8s$ pivots are marked, discard the trial immediately. Otherwise take the least power $P_i$ of $p$ with $m_i\log_2P_i>nY/s$ for each marked $i$. Draw fresh local weights and compute the [second projection](stages.md#stages::def::second). Extract with both columns, retain the short rows, and replace $V$ by $V\cap V'$ before advancing to the next $s$.
3. After the stage $s=1$, apply [certificate](local.md#local::lem::certificate) to $V$ at $P_0$. Return the signed content, factors and multiplicities on success. On failure discard the trial. Every restart keeps only the preparation and the common lift.

---

<a id="main::thm::factorization"></a>`thm::factorization` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [local::def::blocks](local.md#local::def::blocks), [def::algorithm](#main::def::algorithm)

**Theorem (Two projections).**
Write
$$
\alpha(\omega)=5+\frac{1}{5-\omega},\qquad \frac94<\omega\le3.
$$
For each fixed $\omega$ in this interval, use integer matrix multiplication in $\widetilde O_\omega(m^\omega b)$ bits on $m$-by-$m$ matrices of $b$-bit integers. On every nonzero $F\in\mathbb Z[X]$ of degree $d\ge2$ and height $H=1+\lceil\log_2\|F\|_\infty\rceil$, [Algorithm 2](#main::def::algorithm) is Las Vegas with expected bit cost
$$
\boxed{\displaystyle
\widetilde O_\omega\bigl(\mathbb E[r^{\alpha(\omega)}
+d\,2^{5\sqrt{\log_2 d}}(d+r^3+H)]\bigr)}.
$$
The expectation on the right is over the choice of the good prime and can be omitted for a prescribed good prime of $O(\log D)$ bits. There is no assumption on the input distribution or on zeros of zeta functions.

For a matrix cost $m^\sigma\Psi(m)b$ up to logarithms as in [costs](model.md#model::def::costs), the conditional expected cost after preparation is
$$
\widetilde O\left(r^{\alpha(\sigma)}\Psi(r)+(n+1)\Phi(n+1)(D+r^3)\right).
$$

**Proof.**
Condition on the full output of [preprocessing](local.md#local::prop::preprocessing). If $r=1$, degree preservation proves irreducibility. Otherwise the precision of [state](pivots.md#pivots::def::state) satisfies $P_0\ge8nUS$ by [height](model.md#model::lem::height). Since $D\le Y$, the original $f$ and the residue vectors fit the input budget of [tree](local.md#local::lem::tree).

For every trial, [precision](stages.md#stages::lem::precision) preserves the true space in the intersection, so the certificate proves correctness of any return. We now bound the chance of a restart.

Initially $h-t=r-t\le 2\lfloor r/2\rfloor$. If $h-t\le2s$ then the mark count is at most $8s$. With no selection miss and with the simultaneous records, [progress](stages.md#stages::prop::progress) gives dimension excess at most $s-1$. For $s>1$ this is at most $2\lfloor s/2\rfloor$, the next entry bound. For $s=1$ the excess is zero, so the certificate must pass.

There are $l=\lfloor\log_2 r\rfloor$ stages. Bound the probability of a first failure, conditioning at each fresh draw on its history. Count the common first event of [witnesses](projection.md#projection::lem::witnesses) once and apply [selection](pivots.md#pivots::prop::selection) and [records](stages.md#stages::lem::records) at each reached stage. The total is bounded by
$$
(1+l)\pi_r + l d\,4^{-\lceil8\log_2(2d)\rceil}<1/2
$$
by [scales](projection.md#projection::def::scales) and $2\le r\le d$. Thus the trial count has expectation below two. The argument works even if an exceptional event goes undetected.

By [tree](local.md#local::lem::tree), [selection](pivots.md#pivots::prop::selection), [precision](stages.md#stages::lem::precision), [short_rows](projection.md#projection::prop::short_rows), [intersections](pivots.md#pivots::lem::intersections) and [certificate](local.md#local::lem::certificate), the common lift and one trial after preprocessing together cost, in conditional expectation,
$$
\widetilde O\left((n+1)Y\Phi(n+1)+n^2+r^5+r^{\alpha(\sigma)}\Psi(r)\right).
$$
This includes rejections and sampling. For the intersections only short rows are stored across stages. Sort the final normalized columns lexicographically to group equal ones in $\widetilde O(r^4)$ bits, using $\widetilde O(r^2)$ bits per rational entry. The factor $\log r$ for stages is absorbed by the tilde. Sum the conditional trial cost times the probability of reaching each trial. Lifts may be reused.

Since $n^2\le nY$ and $r^5\le r^{\alpha(\sigma)}\Psi(r)$, this proves the conditional bound on substituting $Y=65536(D+r^3)$ from [state](pivots.md#pivots::def::state). It covers the immediate return for $r=1$ as well. The logarithmic parameter in [box](grid.md#grid::def::box) is $O(\log_2(2dH))$.
Now $n+1\le 2d$ gives $\Phi(n+1)\le 2^5\Phi(d)$ by subadditivity of the square root. Average over the preparation and add its expected cost $\widetilde O(dD)$, absorbed by $d\Phi(d)(D+r^3)$. Apply [exponents](model.md#model::prop::exponents) to obtain the stated bound. $\blacksquare$

---

<a id="main::cor::degree_height"></a>`cor::degree_height` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [single::def::algorithm](single.md#single::def::algorithm), [def::algorithm](#main::def::algorithm)

**Corollary (Bounds in the input degree and coefficient length).**
For fixed $9/4<\omega\le3$, [Algorithm 1](single.md#single::def::algorithm) and [Algorithm 2](#main::def::algorithm) have respective expected bit costs
$$
\widetilde O_\omega\left(d^{\alpha(\omega)}+d^2H\right),\qquad
\widetilde O_\omega\left(d^{\alpha(\omega)}+d\Phi(d)H\right).
$$
For the general matrix cost, replace $d^{\alpha(\omega)}$ in both bounds by $d^{\alpha(\sigma)}\Psi(d)$.

**Proof.**
For every good prime in [uniform](single.md#single::thm::uniform) and [factorization](#main::thm::factorization), $r\le d$. Thus
$$
d^2(d+r^2)\le 2d^4,\qquad d\Phi(d)(d+r^3)\le 2d^4\Phi(d)=d^{4+o(1)}.
$$
Both contributions are absorbed since $\alpha(\omega)>5$. The conditional estimates with a general matrix cost give the same conclusion after adding $\widetilde O(dD)$ for preparation, since $\Psi$ is nondecreasing, $\Psi\ge1$ and $\alpha(\sigma)>5$. $\blacksquare$

---

<a id="main::cor::fast"></a>`cor::fast` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [single::def::algorithm](single.md#single::def::algorithm), [def::algorithm](#main::def::algorithm)

**Corollary (The limiting exponent and an explicit overhead).**
For each fixed $\epsilon>0$, the respective expected bit costs of [Algorithm 1](single.md#single::def::algorithm) and [Algorithm 2](#main::def::algorithm) are
$$
\widetilde O_\epsilon\left(d^{59/11+\epsilon}+d^2H\right),\qquad
\widetilde O_\epsilon\left(d^{59/11+\epsilon}+d\Phi(d)H\right).
$$
Each algorithm also has a version independent of $\epsilon$. With
$$
\Psi_*(d)=2^{12(\log_2 d)^{3/4}\sqrt{\log_2\log_2(4d)}},
\qquad \Phi(d)=2^{5\sqrt{\log_2 d}},
$$
the respective bounds become
$$
\widetilde O\left(d^{59/11}\Psi_*(d)+d^2H\right),\qquad
\widetilde O\left(d^{59/11}\Psi_*(d)+d\Phi(d)H\right).
$$

**Proof.**
In [degree_height](#main::cor::degree_height) take $\omega$ sufficiently close to $9/4$ from above. Indeed
$$
\alpha(\omega)-\frac{59}{11}
=\frac{4(\omega-9/4)}{11(5-\omega)},\qquad
\lim_{\omega\downarrow9/4}\alpha(\omega)=\frac{59}{11}.
$$
For the explicit estimates use [integer_product](matrix.md#matrix::thm::integer_product) in the general matrix bound of [degree_height](#main::cor::degree_height). Its leading matrix power $9/4$ comes with the full overhead $\Psi_*$. Only the cost of short-row extraction changes. Neither argument assumes a pure $O(m^{9/4})$ arithmetic bound or varies an allowance inside an unspecified constant. $\blacksquare$

---

<a id="main::cor::cubic"></a>`cor::cubic` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [single::def::algorithm](single.md#single::def::algorithm), [def::algorithm](#main::def::algorithm)

**Corollary (Ordinary cubic matrix multiplication).**
With the usual three nested loops for matrix multiplication, [Algorithm 1](single.md#single::def::algorithm) and [Algorithm 2](#main::def::algorithm) have respective expected bit costs
$$
\boxed{\displaystyle \widetilde O\left(d^{11/2}+d^2H\right)},\qquad
\boxed{\displaystyle \widetilde O\left(d^{11/2}+d\,2^{5\sqrt{\log_2 d}}H\right)}.
$$
Fast integer and polynomial arithmetic and the same semi-reduction algorithm are retained.

**Proof.**
Take $\omega=3$ in [degree_height](#main::cor::degree_height). Here $(\sigma,\Psi)=(3,1)$, so $\alpha(3)=5+1/2=11/2$. In both cases [short_rows](projection.md#projection::prop::short_rows) charges at most $\widetilde O(r^5)$ for the two end steps and $\widetilde O(r^{11/2})$ for the middle step. $\blacksquare$

---

<a id="main::cor::coefficient_height"></a>`cor::coefficient_height` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [def::algorithm](#main::def::algorithm)

**Corollary (Dependence on the coefficient bit length).**
For each fixed matrix algorithm, [Algorithm 2](#main::def::algorithm) satisfies
$$
\widetilde O\left(d^{\alpha(\sigma)}\Psi(d)+d^{1+o(1)}H\right)
$$
uniformly in $H$. The small exponent depends only on $d$. The same algorithm thus allows the height term $d^{1+\delta}H$ for every fixed $\delta>0$ with a constant depending on $\delta$.

**Proof.**
Apply [degree_height](#main::cor::degree_height) and use
$$
d\Phi(d)=d^{1+5/\sqrt{\log_2 d}},\qquad
5/\sqrt{\log_2 d}\le\delta\quad\text{when }\log_2 d\ge25/\delta^2.
$$
For smaller $d$ absorb the bounded ratio into a constant. This deduction never varies an exponent allowance inside a hidden constant. $\blacksquare$

---

<a id="main::prop::output_size"></a>`prop::output_size` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs)

**Proposition (Output size benchmark).**
For each $d\ge2$ and $H\ge1$, writing a complete factorization requires $\Omega(dH)$ bits in the worst case, even allowing randomized algorithms with no erroneous output.

**Proof.**
For $H\ge2$ fix the leading coefficient $2^{H-1}$ and let each of the $d$ lower coefficients range independently from zero through $2^{H-1}-1$. There are $2^{d(H-1)}$ distinct inputs of the prescribed height. For $H=1$ take leading coefficient one and choose the other coefficients independently from $\{0,1\}$.

Every valid complete output determines its input by multiplication, including the signed content. Choose a shortest valid binary output for each input. These strings are distinct, and there are fewer than $2^l$ strings of length below $l$. At least one input forces every valid output to have length at least $d\max(1,H-1)$. $\blacksquare$

---

<a id="main::cor::large_height"></a>`cor::large_height` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [def::algorithm](#main::def::algorithm)

**Corollary (Joint bound relative to the output size).**
For fixed $9/4<\omega\le3$ the full expected bit cost of [Algorithm 2](#main::def::algorithm) is $\widetilde O_\omega(d\Phi(d)H)$ whenever
$$
H\ge \frac{d^{\alpha(\omega)-1}}{\Phi(d)}.
$$
For ordinary cubic matrix multiplication the threshold is $d^{9/2}/\Phi(d)$. The uniform algorithm in [fast](#main::cor::fast) gives the same conclusion at $H\ge d^{48/11}\Psi_*(d)/\Phi(d)$, in particular for $H\ge d^{48/11+\delta}$ with any fixed $\delta>0$ and sufficiently large $d$.
In these ranges, apart from fixed logarithmic powers, the ratio of the upper estimate to the worst-case output lower bound is at most $O(\Phi(d))=d^{o(1)}$.

**Proof.**
For the fixed-exponent algorithm the threshold gives $d^{\alpha(\omega)}\le d\Phi(d)H$. For the uniform algorithm it gives $d^{59/11}\Psi_*(d)\le d\Phi(d)H$. Apply [degree_height](#main::cor::degree_height), [cubic](#main::cor::cubic) and [fast](#main::cor::fast). Use $\Psi_*(d)=d^{o(1)}$ from [integer_product](matrix.md#matrix::thm::integer_product), $\Phi(d)\ge1$ and the lower bound [output_size](#main::prop::output_size). $\blacksquare$

---

<a id="main::cor::choice"></a>`cor::choice` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs)

**Corollary (Fixed degree and uniform bounds).**
At every fixed $d$ the expected complexity is $\widetilde O_d(H)$, and the worst-case output size is $\Omega_d(H)$. Uniformly in $d,H$ there is also the choice
$$
\widetilde O_\omega\left(d^{\alpha(\omega)}
+d\min\left\{d,2^{5\sqrt{\log_2 d}}\right\}H\right)
\qquad (9/4<\omega\le3).
$$
The same choice of the height term works with the explicit degree overhead of [fast](#main::cor::fast).

**Proof.**
Fixing $d$ in [degree_height](#main::cor::degree_height) and [output_size](#main::prop::output_size) gives the first assertion. For the uniform estimate choose [uniform](single.md#single::thm::uniform) for $d\le 2^{25}$ and [factorization](#main::thm::factorization) above it, using the same matrix algorithm. Indeed $\Phi(d)\le d$ exactly when $\sqrt{\log_2 d}\ge5$ for $d\ge2$. The threshold compares just the two displayed expressions. $\blacksquare$

---

<a id="main::cor::classical_height"></a>`cor::classical_height` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [def::algorithm](#main::def::algorithm)

**Corollary (Height estimate with classical reduction).**
Using classical LLL for the extraction step, [Algorithm 2](#main::def::algorithm) admits the expected bound
$$
\widetilde O\left(d^7+d\Phi(d)H\right).
$$

**Proof.**
Use the [overlapping windows](projection.md#projection::cor::windows) in place of the long columns. The size and adjacent orthogonal length conditions in [LLL_1982](references.md#references::ref::LLL_1982) give $\|b_{i-1}^*\|_2^2\le2\|b_i^*\|_2^2$.
Thus the output meets [basis](model.md#model::def::basis) and the orthogonal projection argument in [reduction](model.md#model::prop::reduction) still proves the coverage used by [short_rows](projection.md#projection::prop::short_rows).

The dimension $m$ is at most $3r$ and one can take $\log B_0=O(r)$ for the input squared row lengths. The classical bound in [LLL_1982](references.md#references::ref::LLL_1982) uses $O(m^4\log B_0)$ arithmetic operations on integers of $O(m\log B_0)$ bits.
By [arithmetic](model.md#model::prop::arithmetic) this costs $\widetilde O(r^7)$ bits. Replace only the reduction charge in the proof of [factorization](#main::thm::factorization). The projection costs, rank drop, certification and expected trial count are unchanged.
This derivation uses neither fast matrix multiplication nor the faster semi-reduction bound. $\blacksquare$

---

<a id="main::cor::regimes"></a>`cor::regimes` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs)

**Corollary (Height regimes).**
For $H=O(d^\tau)$ with fixed $\tau\ge0$, the limiting exponent furnished by the main bound is $\max(\alpha(\sigma),1+\tau)$. In particular the full bound saves a fixed power over $d^6$ for each fixed $\tau<5$. The single projection yields $\max(\alpha(\sigma),2+\tau)$ with the same convention, saving a fixed power over $d^6$ for every fixed $\tau<4$.

**Proof.**
Substitute the height bound in [degree_height](#main::cor::degree_height). Both $\Psi(d)$ and $\Phi(d)$ are $d^{o(1)}$. The two terms balance in exponent at $\tau=\alpha(\sigma)-2$ for Algorithm 1 and $\tau=\alpha(\sigma)-1$ for Algorithm 2. This gives $37/11$ and $48/11$ at the fast limit, or $7/2$ and $9/2$ at $\omega=3$. $\blacksquare$
