---
namespace: projection
imports:
  - local.md
  - model.md
  - schedule.md
  - precision.md
  - reduction.md
---

# One or two columns of projected logarithmic derivatives

Fix the local data<sup>[blocks](local.md#local::def::blocks)</sup> with $r\ge2$. For $x\in\mathbb T=\mathbb R/\mathbb Z$ let $\|x\|_{\mathbb T}$ be its distance to the nearest integer. All sampled columns have rational entries modulo one.

---

<a id="projection::def::scales"></a>`def::scales` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [schedule::def::slots](schedule.md#schedule::def::slots)

**Definition (Scales).**
Compute $\Lambda$ by [slots](schedule.md#schedule::def::slots). Put $D_p=d+\lceil\log p\rceil+H$ and $L=\Lambda r$. For $1\le j\le r$ use

$$
R=2^{12L},\qquad J_j=2^{32Lj},\qquad S_j=2^{256L(j+1)},\qquad
\pi_j=5\cdot2^{-18Lj}.
$$

Write $S=S_r$ and $J=J_r$. The intermediate indices are for the proof. We use

$$
(4R+1)^j\le 2^{14Lj},\qquad 8J_j^2(1+2r)R<S_j .
$$

These follow by taking logarithms and using $L\ge r\ge2$.

---

<a id="projection::def::first"></a>`def::first` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [def::scales](#projection::def::scales)

**Definition (First projection).**
At a power $P$ of $p$ with $P\ge8nUS$, set $L_0=\lfloor P/(4nUS)\rfloor$. Draw the $n$ entries of $u$ independently and uniformly from $\{0,\ldots,L_0-1\}$. Using the logarithmic derivatives at $P$, form

$$
\theta^{(0)}_i=\frac{\langle u,D_i\rangle}{P}\bmod 1\qquad(1\le i\le r).
$$

---

<a id="projection::def::extraction"></a>`def::extraction` << [local::def::blocks](local.md#local::def::blocks), [def::scales](#projection::def::scales), [precision::def::routine](precision.md#precision::def::routine)

**Definition (Short-row extraction).**
For $a=1$ or $2$ columns $\theta^{(c)}$, $0\le c<a$, perform the following steps.

1. Round each entry once and use its least nonnegative residue

   $$
   A_{ic}=\lfloor S\theta^{(c)}_i+1/2\rfloor\bmod S.
   $$

   Put $B=2^{256\Lambda(r+1)}$, so $B^r=S$. Let $A^{(c)}$ have as row $i$ the $r$ digits of $A_{ic}$ in base $B$, units first.
2. Take $D_0=\operatorname{diag}(1,2^{13L},\ldots,2^{13L})$ of order $r$. Let $J_+$ have ones on the superdiagonal and zeros elsewhere and set $C=B I_r-J_+$. Construct the row basis

   $$
   \mathcal B=
   \begin{pmatrix}
   I_r&A^{(0)}D_0&\cdots&A^{(a-1)}D_0\\
   0&CD_0&&0\\
   \vdots&&\ddots&\\
   0&0&&CD_0
   \end{pmatrix}.
   $$

   There is one lower diagonal block per column. Reverse both the row and coordinate order to obtain a lower triangular array.
3. Use the [routine](precision.md#precision::def::routine) on that array, multiply the returned integer change into it exactly and undo the coordinate reversal. Keep exactly the rows whose squared norm is at most $R^2$. Return their first $r$ coordinates as an integer matrix $Z$.

---

<a id="projection::lem::digits"></a>`lem::digits` << [def::scales](#projection::def::scales), [def::extraction](#projection::def::extraction), [precision::def::instance](precision.md#precision::def::instance)

**Lemma (Weighted carries).**
The reversed basis satisfies [instance](precision.md#precision::def::instance). Its combinations of length at most $R$, in the original coordinate order, correspond isometrically to the integer vectors $(z,y)$ of the same length bound satisfying

$$
y_c\equiv (zA)_c\pmod S\qquad(0\le c<a).
$$

The correspondence inserts zeros after each $y_c$ to fill its block of $r$ digits.

**Proof.**
The rows of $C$ lie in the kernel of $v\mapsto\sum_{j=0}^{r-1}B^j v_{j+1}\bmod S$. Both the row lattice and the kernel have index $B^r$ in $\mathbb Z^r$, by the determinant and surjectivity. The two coincide. Every digit above the units position is multiplied by $2^{13L}>R$, so all such coordinates vanish on a short vector. The kernel identity gives both directions of the correspondence.

The side is $m=(a+1)r\le3r$. Every entry has magnitude at most $B2^{13L}$. The inverse has bottom blocks $D_0^{-1}C^{-1}$ and top off-diagonal blocks $-A^{(c)}C^{-1}$. Since $C^{-1}=\sum_{j=0}^{r-1}B^{-j-1}J_+^j$ has column sums at most $1/(B-1)$, the inverse entries have magnitude at most one. Reversal preserves both norms, and $\log(m B2^{13L})\le512M\Lambda$ by [slots](schedule.md#schedule::def::slots). $\blacksquare$

---

<a id="projection::prop::short_rows"></a>`prop::short_rows` << [local::def::blocks](local.md#local::def::blocks), [def::scales](#projection::def::scales), [def::extraction](#projection::def::extraction), [model::def::costs](model.md#model::def::costs)

**Proposition (Retention and accuracy).**
Suppose the sum over every true block in each column has distance at most $1/(4S)$ from an integer. Then the returned $Z$ has at most $r+a$ rows, its integer row span contains every block indicator, and each row $z$ satisfies

$$
\|z\|_\infty\le R,\qquad
\|\langle z,\theta^{(c)}\rangle\|_{\mathbb T}\le (1+r)R/S
\quad(0\le c<a).
$$

For entries given as $O(K)$-bit fractions the cost is $\widetilde O(rK+r\mathcal M(r))$ bit operations.

**Proof.**
Each indicator has a lift with $|y_c|\le1/4+r/2$ by centering its rounded sum modulo $S$. The lift has norm at most $3r^2$. Apply [digits](#projection::lem::digits) and [retention](reduction.md#reduction::thm::retention), then project the resulting integer combination to the first $r$ coordinates. The retained basis rows are independent in the subspace with only the units positions and the first $r$ coordinates available. This gives the count.

For a retained row $|y_c|\le R$. Rounding before pairing with $z$ costs at most $rR/2$ in each column. Divide by $S$ to obtain the distance bound. Forming the rounded entries costs $\widetilde O(rK+r^3)$ by [arithmetic](model.md#model::prop::arithmetic), since $\log S=O(\Lambda r^2)$ and $\Lambda$ is polylogarithmic by [count](schedule.md#schedule::lem::count). Writing the basis costs $\widetilde O(r^3)$ bits. The rest follows from [retention](reduction.md#reduction::thm::retention). $\blacksquare$

---

<a id="projection::lem::concentration"></a>`lem::concentration`

**Lemma (A small interval on the circle).**
If $M_1\ge2$ is an integer and a random $X_0\in\mathbb T$ satisfies

$$
\Bigl|\mathbb E\bigl[\exp(2\pi\mathrm i kX_0)\bigr]\Bigr|\le 1/(2M_1)\quad(1\le k<M_1),
$$

then $\Pr(\|X_0\|_{\mathbb T}\le1/(4M_1))<5/M_1$.

**Proof.**
Expand $M_1^{-1}|\sum_{j=0}^{M_1-1}\exp(2\pi\mathrm i jX_0)|^2$. Its expectation is at most $1+2\sum_{k=1}^{M_1-1}(1-k/M_1)/(2M_1)<2$. On the indicated interval the sine quotient gives at least $4M_1/\pi^2$, including the limiting value at zero. Apply Markov's inequality. $\blacksquare$

---

<a id="projection::lem::witnesses"></a>`lem::witnesses` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [def::scales](#projection::def::scales), [def::first](#projection::def::first)

**Lemma (Witnesses from one draw).**
The first column has every block sum within $1/(4S)$ of an integer. Fix $1\le j\le r$ and a set $\mathcal A\subset\mathbb Z^r$ of at most $(4R+1)^j$ elements before drawing $u$. Let $b_j$ be the largest power of $p$ at most $S/S_j$, allowing one, and put $P_j'=P/b_j$.

Except on an event of probability at most $\pi_j$, every $z\in\mathcal A$ with $\|\langle z,\theta^{(0)}\rangle\|_{\mathbb T}\le (1+2r)R/S$ admits

$$
1\le q<J_j,\qquad T=[D_{P_j'}(qz)]_{P_j'},\qquad
\|T\|_\infty\le 2^{10D_p+600Lj}.
$$

**Proof.**
For each block use [identities](local.md#local::lem::identities) and $nL_0U/P\le1/(4S)$. The power $b_j$ divides $P$ because $P\ge8nUS$. Multiplying the same random column by $b_j$ gives the pairing with the same $u$ at $P_j'$ by compatibility of the lifts. A passing row thus gives

$$
\left\|\frac{\langle u,D_{P_j'}(z)\rangle}{P_j'}\right\|_{\mathbb T}
\le (1+2r)R/S_j<1/(4J_j).
$$

Also $L_0\ge P/(8nUS)$ and $b_j>S/(pS_j)$. Hence by [height](model.md#model::lem::height) and $\log S_j\le512Lj$,

$$
P_j'J_j/L_0\le 8nU p S_jJ_j\le 2^{10D_p+600Lj}.
$$

Fix a row without a witness. Write $x_l$ for the coefficients of $D_{P_j'}(z)$ divided by $P_j'$ modulo one. For each $1\le k<J_j$ some $l$ has $\|kx_l\|_{\mathbb T}>J_j/L_0$, since otherwise $q=k$ works. Independence and the geometric sum in this coordinate give

$$
\Biggl|\mathbb E\Biggl[\exp\biggl(2\pi\mathrm i k\sum_l u_lx_l\biggr)\Biggr]\Biggr|
\le\frac{1}{2L_0\|kx_l\|_{\mathbb T}}<\frac{1}{2J_j}.
$$

Use [concentration](#projection::lem::concentration) with $M_1=J_j$ and take a union bound over the fixed set. By [scales](#projection::def::scales), $5(4R+1)^j/J_j\le\pi_j$. The law of $u$ is the original law throughout. $\blacksquare$
