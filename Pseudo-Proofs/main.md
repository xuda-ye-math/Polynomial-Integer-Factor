---
namespace: main
imports:
  - model.md
  - local.md
  - schedule.md
  - projection.md
  - pivots.md
  - stages.md
  - grid.md
  - single.md
  - matrix.md
---

# Two projections and the degree and height bounds

We factor the original input<sup>[input](model.md#model::def::input)</sup>. The number $r$ counts distinct modular factors of the squarefree part at the chosen good prime. Both algorithms include preparation and exact certification.

---

<a id="main::def::algorithm"></a>`def::algorithm` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [local::def::blocks](local.md#local::def::blocks), [local::def::candidate](local.md#local::def::candidate), [projection::def::scales](projection.md#projection::def::scales), [pivots::def::state](pivots.md#pivots::def::state), [projection::def::first](projection.md#projection::def::first), [projection::def::extraction](projection.md#projection::def::extraction), [stages::def::second](stages.md#stages::def::second)

**Definition (Algorithm 2, two projections at unequal precisions).**
Given $F$, compute the signed content, squarefree part $f$, good prime $p$, prime table, local factors and multiplicities by [preprocessing](local.md#local::prop::preprocessing). Use a prescribed good prime of $O(\log(d+H))$ bits if supplied. For $r=1$ return $f$ with its multiplicity and the content. Otherwise compute [scales](projection.md#projection::def::scales) and take

$$
Y=65536(D_p+\Lambda r^2),\qquad P_0=\min\{p^a:a\ge1,\ p^a\ge2^Y\}.
$$

Lift once to $P_0$ by [tree](local.md#local::lem::tree). Use [integer_product](matrix.md#matrix::thm::integer_product) for the matrix products of extraction. Repeat the following trial.

1. Set $V=\mathbb F_2^r$, $s=\lfloor r/2\rfloor$. Draw $u$ with $n$ independent uniform entries in $\{0,\ldots,\lfloor P_0/(4nUS)\rfloor-1\}$. Retain the first column<sup>[first](projection.md#projection::def::first)</sup> $\theta^{(0)}_i=\langle u,D_i\rangle/P_0\bmod1$ for the entire trial.
2. Compute a basis of $V$ with identity pivot columns. Mark disjoint pairs of pivots greedily whenever their row supports intersect. For the remaining disjoint supports run the [candidate](local.md#local::def::candidate) tests at $P_0$. Draw a common list of $\lceil8\log(2d)\rceil$ independent uniform table primes with replacement as in [selection](pivots.md#pivots::prop::selection). Mark failures of the candidate tests and any candidate failing divisibility at a sampled prime preserving its degree. Let $I$ be the marks. Restart the trial if $|I|>8s$.
3. For $i\in I$ take the least power $P_i$ of $p$ with $m_i\log P_i>nY/s$. Lift the selected factors to their targets and draw independent uniform $\xi_i\in(\mathbb Z/P_i)^{m_i}$. With $\mathcal L_i$ of [second](stages.md#stages::def::second), compute weights $a_j$ approximating $P_0\sum_i\mathcal L_i(X^j)$ modulo $P_0$ within one for $0\le j<n$. Put $\rho_i=\lceil P_0\mathcal L_i(f')-1/2\rceil\bmod P_0$ on $I$ and zero elsewhere. Compute at **every** index

   $$
   \theta^{(1)}_i=(\langle a,D_i\rangle-\rho_i)/P_0\bmod1 .
   $$

   For empty $I$ use the zero second column.
4. Apply [extraction](projection.md#projection::def::extraction) to both columns together and set $V\gets V\cap\operatorname{row}_{\mathbb F_2}(Z\bmod2)$. Put $s\gets\lfloor s/2\rfloor$. If $s>0$ go back to step 2.
5. Group the equal columns of a basis of $V$. For each group $C$ form the primitive part of $[\lambda\prod_{i\in C}F_i(P_0)]_{P_0}$. Require the candidate conditions, the length gate and the exact product test of [certificate](local.md#local::lem::certificate). Return the signed content and all certified factors and multiplicities on success. On failure keep the preparation and common lift and restart the trial.

---

<a id="main::thm::factorization"></a>`thm::factorization` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [local::def::blocks](local.md#local::def::blocks), [def::algorithm](#main::def::algorithm)

**Theorem (Two projections).**
For every nonzero $F\in\mathbb Z[X]$ of degree $d\ge2$ and coefficient length $H$, [Algorithm 2](#main::def::algorithm) is Las Vegas and returns a complete factorization in expected bit cost

$$
\boxed{\displaystyle
\widetilde O\left(\mathbb E_p\left[
r^{13/4}\,2^{12(\log r)^{3/4}\sqrt{\log\log(4r)}}
+d\,2^{5\sqrt{\log d}}(d+r^2+H)\right]\right).}
$$

Here $r=r(p)$ counts the distinct local irreducible factors of the primitive squarefree part. The expectation on the right concerns only the choice of $p$. Omit it when a good prime of $O(\log(d+H))$ bits is prescribed. No hypothesis on the distribution of inputs or on zeros of zeta functions is needed.

**Proof.**

1. **Correctness.** Condition on the entire output of [preprocessing](local.md#local::prop::preprocessing). For $r=1$ degree preservation proves irreducibility. Otherwise $P_0\ge8nUS$ by [height](model.md#model::lem::height) and [state](pivots.md#pivots::def::state). By [precision](stages.md#stages::lem::precision) and [intersections](pivots.md#pivots::lem::intersections) every update preserves the true indicators. Thus [certificate](local.md#local::lem::certificate) ensures correctness on every accepted trial.

2. **Termination.** With $h=\dim V$ the initial excess is $h-t=r-t\le2\lfloor r/2\rfloor$. Whenever $h-t\le2s$, [selection](pivots.md#pivots::prop::selection) marks at most $8s$ pivots. Given successful selection and the congruences of [records](stages.md#stages::lem::records), [progress](stages.md#stages::prop::progress) leaves excess at most $s-1\le2\lfloor s/2\rfloor$. The final excess is zero, so the certificate accepts.

   There are $l=\lfloor\log r\rfloor$ stages. Count the failure event of [witnesses](projection.md#projection::lem::witnesses) once, with $j=r$. At each reached stage bound the probability of a first subsequent failure conditional on the history through the preceding draws. By [scales](projection.md#projection::def::scales), [selection](pivots.md#pivots::prop::selection) and [records](stages.md#stages::lem::records) the total is at most

   $$
   (1+l)\pi_r+l d\,4^{-\lceil 8\log(2d)\rceil}<1/2.
   $$

   This uses $2\le r\le d$. Each restart uses independent fresh draws, so the expected number of trials is below two.

3. **Bit costs.** The common lift, sampling and projection cost $\widetilde O(nY)$ in expectation by [tree](local.md#local::lem::tree). The costs include finding the least power by binary search and rejection sampling of the weights. In each reached stage [selection](pivots.md#pivots::prop::selection) and [intersections](pivots.md#pivots::lem::intersections) together cost $\widetilde O(nY+n^2+r^3)$. The selected moduli are computed only after the size check. By [precision](stages.md#stages::lem::precision) the second column costs $\widetilde O((n+1)Y\Phi(n+1))$ in expectation.

   Each extracted column has denominator $P_0$ of $O(Y)$ bits. By [short_rows](projection.md#projection::prop::short_rows) and [integer_product](matrix.md#matrix::thm::integer_product), extraction costs

   $$
   \widetilde O\left(rY+r^{13/4}\Psi(r)\right).
   $$

   Final grouping of binary columns costs $\widetilde O(r^2)$ and [certificate](local.md#local::lem::certificate) costs $\widetilde O(nY)$. All bounds apply also to failed trials. Sum conditional expected costs times the probability of reaching each trial. The stage count fits in the tilde and $n^2\le nY$, $r\le n$. By [count](schedule.md#schedule::lem::count), $Y=\widetilde O(d+r^2+H)$. Thus the expected work after preparation is

   $$
   \widetilde O\left(r^{13/4}\Psi(r)+(n+1)\Phi(n+1)(d+r^2+H)\right).
   $$

   This includes the immediate return for $r=1$. The logarithmic parameters in [box](grid.md#grid::def::box) are $O(\log(d+H))$. Use $n+1\le2d$ and $\Phi(2d)\le32\Phi(d)$, average over the prime and add $\widetilde O(d(d+H))$ for preparation. Expanding [costs](model.md#model::def::costs) proves the claim. $\blacksquare$

---

<a id="main::cor::degree_height"></a>`cor::degree_height` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [single::def::algorithm](single.md#single::def::algorithm), [def::algorithm](#main::def::algorithm)

**Corollary (Bounds in the input degree and coefficient length).**
The respective expected bit costs of [Algorithm 1](single.md#single::def::algorithm) and [Algorithm 2](#main::def::algorithm) are

$$
\boxed{\begin{aligned}
&\widetilde O\left(d^4+d^2H\right),\\[3pt]
&\widetilde O\left(d^{13/4}\,2^{12(\log d)^{3/4}\sqrt{\log\log(4d)}}
       +d\,2^{5\sqrt{\log d}}H\right).
\end{aligned}}
$$

**Proof.**
In [uniform](single.md#single::thm::uniform) use $r^4\le d^4$ and $d^3\le d^4$. In [factorization](#main::thm::factorization), use monotonicity in [costs](model.md#model::def::costs) and

$$
d\Phi(d)(d+r^2)\le2d^3\Phi(d)=d^{3+o(1)}=O(d^{13/4}).
$$

Both inequalities hold for the bound at every good prime before averaging. $\blacksquare$

---

<a id="main::cor::fast"></a>`cor::fast` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [single::def::algorithm](single.md#single::def::algorithm), [def::algorithm](#main::def::algorithm)

**Corollary (Using the same fast products in both extractions).**
Replacing only the three nested loops in [Algorithm 1](single.md#single::def::algorithm) by [integer_product](matrix.md#matrix::thm::integer_product) gives the expected bit bound

$$
\widetilde O\left(\mathbb E_p\left[
r^{13/4}\,2^{12(\log r)^{3/4}\sqrt{\log\log(4r)}}\right]+d^2(d+H)\right).
$$

With this change, the two degree-only terms are both $d^{13/4+o(1)}$. In particular for every fixed $\epsilon>0$ both may be bounded by $O_\epsilon(d^{13/4+\epsilon})$.

**Proof.**
In [short_rows](projection.md#projection::prop::short_rows) replace just $r\mathcal M(r)=r^4$ by $r^{13/4}\Psi(r)$. The unchanged lifting, grouping and verification estimates in [uniform](single.md#single::thm::uniform) give the first assertion. Use $r\le d$, $d^3\le d^{13/4}$ and [degree_height](#main::cor::degree_height) for the second algorithm. Finally $\log\Psi(d)=o(\log d)$ by [integer_product](matrix.md#matrix::thm::integer_product). $\blacksquare$

---

<a id="main::cor::cubic"></a>`cor::cubic` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [def::algorithm](#main::def::algorithm)

**Corollary (Ordinary matrix multiplication in both extractions).**
With three nested loops for its matrix products, [Algorithm 2](#main::def::algorithm) has expected bit cost

$$
\widetilde O\left(\mathbb E_p\left[r^4+d\,2^{5\sqrt{\log d}}(d+r^2+H)\right]\right)
\ \subseteq\
\widetilde O\left(d^4+d\,2^{5\sqrt{\log d}}H\right).
$$

**Proof.**
Use $\mathcal M(r)=r^3$ in [short_rows](projection.md#projection::prop::short_rows) in the proof of [factorization](#main::thm::factorization). The other charges are unchanged. Apply the same absorption as in [degree_height](#main::cor::degree_height). $\blacksquare$

---

<a id="main::cor::coefficient_height"></a>`cor::coefficient_height` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [def::algorithm](#main::def::algorithm)

**Corollary (Dependence on the coefficient bit length).**
The height term of [Algorithm 2](#main::def::algorithm) is $\widetilde O(d^{1+o(1)}H)$ uniformly in $H$, with the small exponent depending only on $d$. For every fixed $\delta>0$ one can bound it by $\widetilde O_\delta(d^{1+\delta}H)$.

**Proof.**
In [degree_height](#main::cor::degree_height) write

$$
d\,2^{5\sqrt{\log d}}=d^{1+5/\sqrt{\log d}},\qquad
5/\sqrt{\log d}\le\delta\quad\text{for }\log d\ge25/\delta^2.
$$

For smaller degrees absorb the bounded ratio into the constant. $\blacksquare$

---

<a id="main::prop::output_size"></a>`prop::output_size` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs)

**Proposition (Output size benchmark).**
For each $d\ge2$ and $H\ge1$, writing a complete factorization requires $\Omega(dH)$ bits in the worst case, even allowing randomized algorithms with no erroneous output.

**Proof.**
For $H\ge2$ fix the leading coefficient $2^{H-1}$ and let each of the $d$ lower coefficients range independently from zero through $2^{H-1}-1$. There are $2^{d(H-1)}$ distinct inputs of the prescribed height. For $H=1$ take leading coefficient one and choose the other coefficients independently from $\{0,1\}$.

Every valid complete output determines its input by multiplication, including the signed content. Choose a shortest valid binary output for each input. These strings are distinct, and there are fewer than $2^l$ strings of length below $l$. At least one input forces every valid output to have length at least $d\max(1,H-1)$. $\blacksquare$

---

<a id="main::cor::large_height"></a>`cor::large_height` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [def::algorithm](#main::def::algorithm)

**Corollary (Large coefficient lengths).**
When $H\ge d^{9/4}\Psi(d)/\Phi(d)$, the full expected bit cost of [Algorithm 2](#main::def::algorithm) is $\widetilde O(d\,2^{5\sqrt{\log d}}H)$. This also holds with ordinary matrix multiplication when $H\ge d^3/\Phi(d)$. In these ranges the ratio of the upper estimate to the worst-case output lower bound is $d^{o(1)}$ up to logarithmic factors.

**Proof.**
The first threshold gives $d^{13/4}\Psi(d)\le d\Phi(d)H$ and the second gives $d^4\le d\Phi(d)H$. Apply [degree_height](#main::cor::degree_height), [cubic](#main::cor::cubic) and [output_size](#main::prop::output_size). $\blacksquare$

---

<a id="main::cor::choice"></a>`cor::choice` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [single::def::algorithm](single.md#single::def::algorithm), [def::algorithm](#main::def::algorithm)

**Corollary (Fixed degree and choice of projection).**
At fixed degree both algorithms have expected cost $\widetilde O_d(H)$ and the worst-case output size is $\Omega_d(H)$. Uniformly one can obtain

$$
\widetilde O\left(d^{13/4}\Psi(d)+d\min\left\{d,2^{5\sqrt{\log d}}\right\}H\right).
$$

**Proof.**
Fix $d$ in [degree_height](#main::cor::degree_height) and [output_size](#main::prop::output_size). For the uniform choice use the one-column variant of [fast](#main::cor::fast) for $d\le2^{25}$ and [factorization](#main::thm::factorization) above it. Indeed $2^{5\sqrt{\log d}}\le d$ exactly when $\sqrt{\log d}\ge5$ for $d\ge2$. This compares upper estimates only. $\blacksquare$

---

<a id="main::cor::classical_height"></a>`cor::classical_height` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [def::algorithm](#main::def::algorithm), [projection::def::extraction](projection.md#projection::def::extraction), [projection::def::scales](projection.md#projection::def::scales)

**Corollary (Classical reduction).**
Using classical LLL on the weighted carry basis in the extraction step of [Algorithm 2](#main::def::algorithm) gives expected bit cost

$$
\widetilde O\left(d^7+d\,2^{5\sqrt{\log d}}H\right).
$$

**Proof.**
For order $m\le3r$ the adjacent orthogonal lengths in [LLL_1982](references.md#references::ref::LLL_1982) satisfy $\|b_{i-1}^*\|_2^2\le2\|b_i^*\|_2^2$. If a vector of length at most $3r^2$ uses last nonzero coefficient at $j$, projection gives $\|b_j^*\|\le3r^2$. Size reduction bounds every earlier row and row $j$ by $\sqrt{m2^m}\,3r^2\le R$. This retains the integer combinations needed by [short_rows](projection.md#projection::prop::short_rows). All distance tests still follow from [digits](projection.md#projection::lem::digits).

The input squared row lengths are at most $B_0$ with $\log B_0=O(\Lambda r)$. The classical bound uses $O(m^4\log B_0)$ arithmetic operations on integers of $O(m\log B_0)$ bits. By [arithmetic](model.md#model::prop::arithmetic) and [count](schedule.md#schedule::lem::count) this costs $\widetilde O(r^7)$ bits. Replace just the reduction charge in [factorization](#main::thm::factorization). $\blacksquare$

---

<a id="main::cor::regimes"></a>`cor::regimes` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [single::def::algorithm](single.md#single::def::algorithm), [def::algorithm](#main::def::algorithm)

**Corollary (Polynomial height regimes).**
For $H=O(d^\tau)$ with fixed $\tau\ge0$, the bounds for [Algorithm 1](single.md#single::def::algorithm) and [Algorithm 2](#main::def::algorithm) are respectively

$$
 d^{\max(4,2+\tau)+o(1)},\qquad
 d^{\max(13/4,1+\tau)+o(1)} .
$$

**Proof.**
Substitute in [degree_height](#main::cor::degree_height). Both $\Psi(d)$ and $\Phi(d)$ are $d^{o(1)}$, and under the stated assumption so are the suppressed logarithms. The powers of $d$ in the two contributions balance at $\tau=2$ for the first estimate and $\tau=9/4$ for the second. $\blacksquare$
