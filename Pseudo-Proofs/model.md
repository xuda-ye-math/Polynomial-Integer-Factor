---
namespace: model
imports: []
---

# The factorization problem and bit costs

We factor dense univariate polynomials. All randomness consists of independent fair bits. We use one uniform algorithm for all input sizes.

---

<a id="model::def::input"></a>`def::input`

**Definition (Factorization task).**
Let $F\in\mathbb Z[X]$ be nonzero of degree $d$. Put $H=1+\lceil\log\|F\|_\infty\rceil$ and $D=d+H$. The output is

$$
F=c\prod_{\nu=1}^t g_\nu^{e_\nu}
$$

with signed integer content $c$, distinct positive-leading primitive irreducible polynomials $g_\nu$ and positive multiplicities $e_\nu$. The content stays a single integer. Use coefficient norms, positive-leading primitive parts $\operatorname{pp}$ and positive-leading primitive polynomial gcds. Define

$$
F_0=\operatorname{pp}(F),\quad G=\gcd(F_0,F_0'),\quad f=F_0/G,\quad
n=\deg f,\quad \lambda=\operatorname{lc}(f),\quad A=\|f\|_\infty,\quad U=n^2 A .
$$

Constants and linear inputs take $\widetilde O(H)$ bits to process. Henceforth $d\ge2$ and $1\le n\le d$.

---

<a id="model::def::costs"></a>`def::costs`

**Definition (Accounting).**
We count bit operations, including random bits, rejected trials, setup, verification and writing the output. A Las Vegas algorithm gives the correct output whenever it returns and terminates almost surely. Each expected cost is for an individual input. The tilde suppresses fixed powers of logarithms of the size parameters, in particular of $d+H$ for complete factorization. All logarithms are binary except $\ln$.

Within proofs we abbreviate two factors by

$$
\Phi(x)=2^{5\sqrt{\log x}},\qquad
\Psi(x)=2^{12(\log x)^{3/4}\sqrt{\log\log(4x)}}\qquad(x\ge1).
$$

Both are increasing and $x^{o(1)}$. For every fixed $c\ge1$ their ratios at $cx$ and $x$ are bounded. Indeed the derivatives of their logarithms with respect to $\log x$ tend to zero. We keep both factors outside the tilde. For two square matrices of side $m$ with $b$-bit integer entries we use a bit budget $\widetilde O(\mathcal M(m)b)$, including construction. We analyze a shared subroutine under either of the following budgets.

$$
\mathcal M(m)=m^3
\qquad\text{or}\qquad
\mathcal M(m)=m^{9/4}\Psi(m).
$$

For $1\le j\le m$, both give $\mathcal M(j)\le (j/m)^{9/4}\mathcal M(m)$, and $\mathcal M(cm)=O(\mathcal M(m))$ for fixed positive integers $c$.

For residue rings, multiply representatives and reduce the result. The exact product has entries of $O(b+\log(2m))$ bits. For rectangular products use square blocks. When adding costs with sides at most $cm$, use the common upper bound $O(\Psi(m))$ on the overhead.

---

<a id="model::prop::arithmetic"></a>`prop::arithmetic` << [def::costs](#model::def::costs)

**Proposition (Basic arithmetic costs).**
For $b$-bit integers we use quasi-linear multiplication, division with remainder and extended gcd. Polynomials of length at most $m$ over the integers with $b$-bit coefficients or over a $b$-bit residue ring can be multiplied in $\widetilde O(mb)$ bits.
Over a $b$-bit residue ring, monic division, evaluation on $O(m)$ nodes, and interpolation when all node differences are units have the same bound. Reduction to many integer moduli and CRT reconstruction for pairwise coprime moduli are quasi-linear in the input and total modulus lengths.

**Proof.**
Use the fast arithmetic results of [MCA_2013](references.md#references::ref::MCA_2013). Integer square roots to a prescribed binary precision also have quasi-linear cost in the total length by Newton iteration. For polynomial multiplication pack coefficients in blocks of $2b+\lceil\log(2m)\rceil+O(1)$ bits, separating signs if needed. Series inversion with unit constant term uses the update $v\mapsto v(2-av)$, doubling the number of correct terms.
Reversal gives monic division. A balanced tree of monic linear factors gives evaluation by taking remainders. For interpolation with node product $V$, combine the values divided by $V'$ at the nodes up the tree, multiplying each child sum by the opposite product.
This gives the Lagrange formula. The same product and remainder trees on integers give simultaneous reduction. For CRT, combine residues for two coprime child products using an extended gcd at each node. The lengths add at each level.
Three nested loops give the first matrix budget, since the sum of $m$ products of $b$-bit integers has $O(b+\log(2m))$ bits. Over fields we also use the standard fast polynomial gcd and extended gcd bounds from the half-gcd algorithm. $\blacksquare$

---

<a id="model::lem::height"></a>`lem::height` << [def::input](#model::def::input)

**Lemma (Joint height).**
For any collection of primitive factors with product dividing $F_0$, the product of their coefficient one-norms is at most $2^d\|F_0\|_2$. In particular $\|f\|_2\le 2^{2d+H}$. Also $G,f,F_0'/G$ have coefficients of fewer than $4D$ bits.

**Proof.**
The Mahler measure of a polynomial with leading coefficient $a$ is $|a|\prod_\xi\max(1,|\xi|)$ over roots with multiplicity. It is multiplicative, at least one on nonzero integer polynomials, and dominates the one-norm divided by two to the degree by expansion.
Its upper bound by the two-norm follows by Jensen's formula on the unit circle and the quadratic mean bound with Parseval. Multiply and use $\|F_0\|_2\le\sqrt{d+1}\|F\|_\infty$. Apply the same argument to $F_0'$ with two-norm at most $d\sqrt{d+1}\|F\|_\infty$ for its integer divisor $F_0'/G$. $\blacksquare$
