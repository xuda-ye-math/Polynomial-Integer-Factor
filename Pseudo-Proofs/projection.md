---
namespace: projection
imports:
  - local.md
  - model.md
---

# Projected logarithmic derivatives

Work with the local data<sup>[blocks](local.md#local::def::blocks)</sup> for $r\ge2$. Write $\|x\|_{\mathbb T}$ for the distance to the nearest integer, with $\mathbb T=\mathbb R/\mathbb Z$. All implemented projections are rational modulo one.

---

<a id="projection::def::scales"></a>`def::scales` << [local::def::blocks](local.md#local::def::blocks)

**Definition (Thresholds).**
For both algorithms fix
$$
R=2^{12r},\qquad J=2^{32r^2},\qquad S=2^{256r(r+1)},\qquad E=(1+r)R/S .
$$
In particular $JE<1/(8J)$. Set $\mathcal Z=\{z\in\mathbb Z^r:\|z\|_\infty\le R\}$ and $\pi_r=5(2R+1)^r/J\le 5\cdot2^{-19r^2}$.

---

<a id="projection::lem::concentration"></a>`lem::concentration`

**Lemma (A small interval on the circle).**
If $M\ge2$ is integral and a random $X_0\in\mathbb T$ satisfies
$$
|\mathbb E\exp(2\pi\mathrm i kX_0)|\le 1/(2M)\quad(1\le k<M),
$$
then $\Pr(\|X_0\|_{\mathbb T}\le1/(4M))<5/M$.

**Proof.**
Expand $M^{-1}|\sum_{j=0}^{M-1}\exp(2\pi\mathrm i jX_0)|^2$. Its expectation is at most $1+2\sum_{k=1}^{M-1}(1-k/M)/(2M)<2$. On the indicated interval the sine quotient gives at least $4M/\pi^2$, including the limiting value at zero. Apply Markov's inequality. $\blacksquare$

---

<a id="projection::def::first"></a>`def::first` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [def::scales](#projection::def::scales)

**Definition (First projection).**
Take a power $P$ of $p$ with $P\ge 8nUS$. Put $L_0=\lfloor P/(4nUS)\rfloor$. Independently sample each of $n$ weights $u_j$ uniformly from $0,\ldots,L_0-1$. At modulus $P$ form
$$
\theta^{(0)}_i=\frac{\langle u,D_i\rangle}{P}\bmod 1,\qquad
T_* =2^{10d+500r^2+H}.
$$

---

<a id="projection::lem::witnesses"></a>`lem::witnesses` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [def::scales](#projection::def::scales), [def::first](#projection::def::first)

**Lemma (Simultaneous small representatives).**
Every block sum of $\theta^{(0)}$ lies within $1/(4S)$ of an integer. Except on an event of probability at most $\pi_r$, every $z\in\mathcal Z$ with $\|\langle z,\theta^{(0)}\rangle\|_{\mathbb T}\le E$ has a witness
$$
1\le q<J,\qquad T=[D_P(qz)]_P,\qquad \|T\|_\infty\le PJ/L_0\le T_* .
$$

**Proof.**
For a block, [identities](local.md#local::lem::identities) bounds the distance by $nL_0U/P$. Also $P/L_0\le8nUS$ and $8nUSJ\le T_*$ by [height](model.md#model::lem::height) and $r+1\le 3r/2$.

Fix a vector in the box without a witness. Set $x_j$ to the coefficient of $X^j$ in $D_P(z)$ divided by $P$, modulo one. For each $1\le k<J$ some $j$, possibly depending on $k$, satisfies $\|kx_j\|_{\mathbb T}>J/L_0$. Indeed, otherwise $q=k$ works. The geometric sum for that coordinate gives
$$
\left|\mathbb E\exp\left(2\pi\mathrm i k\sum_j u_jx_j\right)\right|
\le \frac{1}{2L_0\|kx_j\|_{\mathbb T}}<\frac{1}{2J}
$$
by independence. Apply [concentration](#projection::lem::concentration) with $M=J$ and take a union bound on the entire fixed box. No independence of the output rows is needed. $\blacksquare$

---

<a id="projection::def::extraction"></a>`def::extraction` << [local::def::blocks](local.md#local::def::blocks), [def::scales](#projection::def::scales)

**Definition (Extracted rows).**
For $a=1$ or $2$ projection columns indexed by $0\le u<a$, round once per entry and reduce the integer row basis
$$
C_{i,u}=\left\lfloor S\theta^{(u)}_i+\tfrac12\right\rfloor\bmod S,\qquad
\begin{pmatrix}I_r&C\\0&S I_a\end{pmatrix}
$$
by [reduction](model.md#model::prop::reduction). Use least nonnegative representatives. From all output rows of Euclidean norm at most $R$ take the first $r$ coordinates. Let $Z$ be this list and $V'$ its rational span.

---

<a id="projection::cor::long_columns"></a>`cor::long_columns` << [local::def::blocks](local.md#local::def::blocks), [def::scales](#projection::def::scales), [def::extraction](#projection::def::extraction), [model::def::basis](model.md#model::def::basis)

**Corollary (Prefix determinants for one or two appended columns).**
The basis in [extraction](#projection::def::extraction) satisfies $L_{\rm G}=O(r^2)$ in [reduction](model.md#model::prop::reduction).

**Proof.**
For the first $j\le r$ rows write $C_j$ for the corresponding rows of $C$. The prefix Gram determinant is
$$
\det(I_j+C_jC_j^\top)=\det(I_a+C_j^\top C_j)\le (1+jS^2)^a
$$
by the determinant identity for rectangular products and Hadamard. Each of the at most two further rows increases the determinant by a factor at most $S^2$ by orthogonal projection. The squared row lengths are at most $1+aS^2$ and the dimension is $r+a$. Thus their contributions to $L_{\rm G}$ also fit the bound. $\blacksquare$

---

<a id="projection::prop::short_rows"></a>`prop::short_rows` << [local::def::blocks](local.md#local::def::blocks), [def::scales](#projection::def::scales), [def::extraction](#projection::def::extraction), [model::def::costs](model.md#model::def::costs), [model::def::basis](model.md#model::def::basis)

**Proposition (Retention and accuracy).**
Suppose each true block sum of each projection has distance at most $1/(4S)$ from an integer. Then $W\subseteq V'$ for every such input. Every $z\in Z$ belongs to $\mathcal Z$ and satisfies
$$
\|\langle z,\theta^{(u)}\rangle\|_{\mathbb T}\le E\qquad(0\le u<a).
$$
With each entry given as a fraction of $O(K)$ bits, extraction costs $\widetilde O(rK+r^{\alpha(\sigma)}\Psi(r))$.

**Proof.**
Each block indicator admits a lift with appended coordinates of absolute value at most $1/4+r/2$. Indeed, the distance of the block sum times $S$ from $S\mathbb Z$ is at most $1/4$, and each rounding costs at most $1/2$. The lift has norm at most $3r^2$. Since $m=r+a\le3r$ and $2^{3m/2}3r^2\le R$, [reduction](model.md#model::prop::reduction) proves retention.

For a short row, each appended coordinate has magnitude at most $R$. Rounding the entries before pairing with $z$ costs at most $rR/2$. Division by $S$ gives the claimed distance, since $(1+r/2)R/S\le E$.
One division per entry suffices for rounding. The basis has $O(r)$ entries of $O(r^2)$ bits outside its identity and zero blocks, so construction costs $\widetilde O(rK+r^3)$ by [arithmetic](model.md#model::prop::arithmetic).
By [long_columns](#projection::cor::long_columns) the two charges of [reduction](model.md#model::prop::reduction) are bounded by
$$
\widetilde O\left(\Psi(r)\left[r^{\sigma+2}+r^{\alpha(\sigma)}\right]\right)
=\widetilde O\left(r^{\alpha(\sigma)}\Psi(r)\right)
$$
since $\sigma+2\le5<\alpha(\sigma)$. $\blacksquare$

---

<a id="projection::cor::windows"></a>`cor::windows` << [local::def::blocks](local.md#local::def::blocks), [def::scales](#projection::def::scales), [def::extraction](#projection::def::extraction), [model::def::costs](model.md#model::def::costs), [model::def::basis](model.md#model::def::basis)

**Corollary (Overlapping windows).**
The conclusions of [short_rows](#projection::prop::short_rows) also hold for a basis of order $(a+1)r$ with $O(r)$ bits per entry.

**Proof.**
Put $\beta=2^{256r}$ and $Q=\beta^2$, so $S=\beta^{r+1}$. In [extraction](#projection::def::extraction) replace $S I_a$ by $Q I_{ar}$ and $C$ by the matrix with entries
$$
C_{i,(u,j)}=\left\lfloor\beta^{j+2}\theta^{(u)}_i+\tfrac12\right\rfloor\bmod Q,\qquad 0\le j<r.
$$
The same indicator lift works since $\beta^{j+2}$ is a multiple of $Q$ and at most $S$. For a short row set $x=\langle z,\theta^{(u)}\rangle$. The appended coordinates and rounding errors give
$$
\|\beta^j x\|_{\mathbb T}\le (1+r)R/Q=:\Delta.
$$
Nearest integers $a_j$ satisfy $|a_{j+1}-\beta a_j|\le(\beta+1)\Delta<1$. They therefore agree after scaling. It follows that $\|x\|_{\mathbb T}\le\Delta/\beta^{r-1}=E$.
One division per entry of each projection gives the leading $\log_2 S+1$ binary fractional digits, padding by zeros on termination. Read the windows with their rounding bit, rounding halves upward. This costs $\widetilde O(rK+r^3)$. Input squared row lengths have $O(r)$ bits. Hadamard gives $L_{\rm G}=O(r^2)$, so the same reduction bound applies. $\blacksquare$
