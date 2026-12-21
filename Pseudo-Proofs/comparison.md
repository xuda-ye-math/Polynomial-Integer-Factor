---
namespace: comparison
imports:
  - model.md
  - local.md
---

# A deterministic comparison at small height

This separate derivation combines the classical polynomial lattice of [LLL_1982](references.md#references::ref::LLL_1982) with the prefix-determinant bound of [Storjohann_1996](references.md#references::ref::Storjohann_1996). It is not a claim that either paper states the combined exponent. It is independent of the random projections.

---

<a id="comparison::lem::deterministic"></a>`lem::deterministic` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [model::def::costs](model.md#model::def::costs)

**Lemma (Deterministic preparation).**
The signed content, $F_0,G,f$, a good prime $p$, the modular factors in [blocks](local.md#local::def::blocks) and their multiplicities in $F_0\bmod p$ can be computed deterministically in $\widetilde O(d^4D)$ bits with $p=\widetilde O(dD)$.

**Proof.**
Take the entire table of [primes](local.md#local::lem::primes) and perform the simultaneous modular reductions and smallest-degree CRT of [preprocessing](local.md#local::prop::preprocessing) on that table. There are enough nonexceptional primes by construction. Use the same verified gcd and squarefreeness steps. Processing all primes costs $\widetilde O(d^2D)$ before local factorization.

For the latter compute a basis of the Frobenius fixed space modulo $f$ over $\mathbb F_p$. The powers of $X^p$ give the columns of the Frobenius matrix. Forming it and solving the linear system cost $\widetilde O(d^3)$ bits. For each basis element split each current piece by taking gcds with the element minus each scalar and keeping the nonconstant gcds.
The fixed space separates all pairs since it is the full algebra of componentwise scalars. Even charging $\widetilde O(d)$ bits per gcd over at most $d$ pieces and $d$ basis elements gives $\widetilde O(d^3p)$ bits, within the stated bound. Recover multiplicities by repeated division as in [preprocessing](local.md#local::prop::preprocessing) at additional cost $\widetilde O(d^2)$. $\blacksquare$

---

<a id="comparison::def::classical"></a>`def::classical` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [model::def::basis](model.md#model::def::basis)

**Definition (Degree test lattice).**
Choose one unseen local factor of degree $\ell$ and let $g$ be the corresponding unknown true factor of degree $k$. Take the first $P=p^a$ with $P^\ell>2^{16dD}$. Let $h$ be its monic local lift with coefficients reduced modulo $P$. For $\ell\le m\le n$ the row basis in increasing coefficient order is
$$
P,PX,\ldots,PX^{\ell-1},\ h,Xh,\ldots,X^{m-\ell}h .
$$
It spans precisely the degree-at-most-$m$ integer polynomials divisible by $h$ modulo $P$, by monic division.

---

<a id="comparison::lem::degree_test"></a>`lem::degree_test` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [model::def::basis](model.md#model::def::basis), [def::classical](#comparison::def::classical)

**Lemma (Prefix bound and degree test).**
At the small prime of [deterministic](#comparison::lem::deterministic) the basis admits $\log B_{\rm G}=O(dD)$ in [reduction](model.md#model::prop::reduction). For the first output row $b_1$ of that reduction we have
$$
k\le m\quad\Longleftrightarrow\quad\|b_1\|_2\le2^{8D}.
$$
At the least successful $m$, $\operatorname{pp}(b_1)=g$.

**Proof.**
The first $j$ rows vanish outside their first $j$ columns and form a triangular square block there. Thus the prefix Gram determinant is exactly $P^{2\min(j,\ell)}$. Squared row norms are at most $(m+1)P^2$, and $\ell\log_2 P\le16dD+\ell\log_2 p=O(dD)$. The dimension requirement on $B_{\rm G}$ is absorbed too.

If $k\le m$ then $g$ lies in the lattice by [blocks](local.md#local::def::blocks). In its expression let $j$ be the last nonzero coefficient. Then $\|b_j^*\|\le\|g\|$. The semi-reduction inequality in [basis](model.md#model::def::basis) gives $\|b_1\|\le 2^{m+1}\|g\|\le2^{8D}$ by [height](model.md#model::lem::height).
Conversely, if the first row meets the threshold but $g\nmid b_1$, the nonzero resultant is divisible by $P^\ell$ by [identities](local.md#local::lem::identities). Hadamard gives
$$
|\operatorname{Res}(g,b_1)|\le \|g\|_2^m\|b_1\|_2^k
\le 2^{d(2d+8D+H)}<P^\ell.
$$
So $g\mid b_1$. At $m=k$ the primitive part is the desired factor. $\blacksquare$

---

<a id="comparison::thm::baseline"></a>`thm::baseline` << [model::def::input](model.md#model::def::input), [model::def::costs](model.md#model::def::costs), [local::def::blocks](local.md#local::def::blocks)

**Theorem (Classical lattice with a prefix bound).**
For the matrix algorithm in [costs](model.md#model::def::costs) there is a deterministic algorithm for the task with bit cost
$$
\widetilde O\left(d^{\alpha(\sigma)-2}\Psi(d)(d+H)^2\right).
$$

**Proof.**
Run [deterministic](#comparison::lem::deterministic). For the first unseen local factor use [degree_test](#comparison::lem::degree_test) at successive doubled degrees starting at $\ell$, capping at $n$. Binary search for the first success within the resulting interval, using $\ell-1$ as the initial unsuccessful endpoint.
Remove the local indices dividing the recovered factor modulo $p$ and repeat. All probes for this factor have dimension $O(k)$. The search uses $O(\log(2d))$ probes. Use the multiplicities already computed.

By [tree](local.md#local::lem::tree) one common lift to $O(dD)$ bits suffices for all tests, by truncation. Writing all matrices costs at most $\widetilde O(d^3D)$ because the factor degrees sum to $n$. Computing primitive parts and removing local factors also fits, by [arithmetic](model.md#model::prop::arithmetic) and degree preservation. By [reduction](model.md#model::prop::reduction) the total reduction cost is at most
$$
\widetilde O\left(\Psi(d)\sum_\nu\left[
(\deg g_\nu)^\sigma dD+
(\deg g_\nu)^{\alpha(\sigma)-4}(dD)^2\right]\right).
$$
Both exponents of $\deg g_\nu$ exceed one. Bound each sum of powers by the corresponding power of $d$. The first charge and the deterministic preparation fit since $d^{\sigma+1}D\le d^4D$, $D\ge d$ and $\alpha(\sigma)>5$. The second gives the displayed bound. $\blacksquare$
