# Las Vegas factorization of dense integer polynomials

[Read the proofs offline](dependencies.html) · [Paper](../Paper/main.pdf) · [Project page](../index.html)

For nonzero $F\in\mathbb Z[X]$ of degree $d\ge2$, let $H=1+\lceil\log_2\|F\|_\infty\rceil$. For a fixed matrix multiplication exponent $\omega$ write
$$
\alpha(\omega)=5+\frac{1}{5-\omega},\qquad \frac94<\omega\le3.
$$
Both algorithms return signed content, distinct positive-leading primitive irreducible factors and their multiplicities. Both are Las Vegas on every input. The expectation is over the internal random choices. No hypothesis on zeta functions is used.

Let $r$ count the distinct monic irreducible factors of the primitive squarefree part modulo the good prime $p$ used by [preprocessing](local.md#local::prop::preprocessing). In the table the expectation on the right is over the choice of $p$ and can be dropped when a good prime of $O(\log(d+H))$ bits is supplied.

| Algorithm | Expected bit cost including preparation | Proof |
| --- | --- | --- |
| [1. One projection at uniform precision](single.md#single::def::algorithm) | $\widetilde O_\omega(\mathbb E[r^{\alpha(\omega)}+d^2(d+r^2+H)])$ | [Separation by one nonzero resultant](single.md#single::thm::uniform) |
| [2. Two projections at unequal precisions](main.md#main::def::algorithm) | $\widetilde O_\omega(\mathbb E[r^{\alpha(\omega)}+d\,2^{5\sqrt{\log_2 d}}(d+r^3+H)])$ | [Staged rank descent](main.md#main::thm::factorization) |

Using $r\le d$ gives the [bounds in the two input parameters](main.md#main::cor::degree_height),
$$
\widetilde O_\omega(d^{\alpha(\omega)}+d^2H),\qquad
\widetilde O_\omega(d^{\alpha(\omega)}+d\,2^{5\sqrt{\log_2 d}}H).
$$

For a proof of Algorithm 1 alone read the arithmetic and reduction model, local factors, projection and single-projection modules. Algorithm 1 reuses one lift at uniform precision. After a failed test it redraws only the projection. Algorithm 2 reuses the first column across stages. It replaces full separation in one step by a rank estimate for selected components. Neither algorithm calls the other.

## Choices of matrix multiplication

The following estimates count bit operations with fast integer and polynomial arithmetic. The first two choices require no quantitative refinement of the matrix multiplication theorem.

| Choice | Algorithm 1 | Algorithm 2 |
| --- | --- | --- |
| [Three nested loops](main.md#main::cor::cubic), $\omega=3$ | $\widetilde O(d^{11/2}+d^2H)$ | $\widetilde O(d^{11/2}+d\,2^{5\sqrt{\log_2 d}}H)$ |
| [Fixed $\epsilon>0$](main.md#main::cor::fast), $\omega\downarrow9/4$ | $\widetilde O_\epsilon(d^{59/11+\epsilon}+d^2H)$ | $\widetilde O_\epsilon(d^{59/11+\epsilon}+d\,2^{5\sqrt{\log_2 d}}H)$ |
| [Explicit overhead](matrix.md#matrix::thm::integer_product) | $\widetilde O(d^{59/11}\Psi_*(d)+d^2H)$ | $\widetilde O(d^{59/11}\Psi_*(d)+d\,2^{5\sqrt{\log_2 d}}H)$ |

The third row uses a quantitative variant of [Pass's construction](references.md#references::ref::Pass_2026), with
$$
\Psi_*(d)=2^{12(\log_2 d)^{3/4}\sqrt{\log_2\log_2(4d)}} .
$$
The [upper bound over $\mathbb C$](references.md#references::ref::OpenAI_upper) and [matching lower bound](references.md#references::ref::OpenAI_exact) identify $9/4$ as the infimum of arithmetic exponents. For integer bit costs we use the [construction for fixed $\omega>9/4$](model.md#model::prop::exponents). At the endpoint the third row keeps the overhead explicit.

A [separate check](main.md#main::cor::classical_height) gives Algorithm 2 the same height estimate with the original 1982 reduction algorithm, at a cost of $d^7$ for the degree term.

## Notation for the proof

| Symbols | Meaning |
| --- | --- |
| $F,d,H$ | Original input, degree and coefficient length, with $D=d+H$ |
| $f,n,t$ | Primitive squarefree part, its degree and the number of distinct rational factors |
| $p,r,m_i$ | Chosen good prime, number of local factors and their degrees |
| $I_\nu,W$ | Local indices of the $\nu$-th true factor and the span of all block indicators |
| $V,h,s$ | Current space, its dimension and the target for the excess $h-t$ |
| $P_0,P_i$ | Common modulus and individual moduli for the second projection |
| $N,Y$ | Length and bit budgets for one batch |
| $\omega,\alpha(\omega)$ | Chosen matrix exponent and the resulting degree exponent |

For the optional explicit refinement, $(\sigma,\Psi)$ records a matrix cost $m^\sigma\Psi(m)$ up to bit length and logarithms. The leading power alone need not be available. The auxiliary grid and matrix constructions use local indices within their own modules.

## What determines the two terms

The squarefree part has degree $n$ and splits into $r$ local factors at the chosen prime. One random projection of logarithmic derivatives controls a fixed box of possible rows by [simultaneous witnesses](projection.md#projection::lem::witnesses). At full uniform precision this gives a [single projection](single.md#single::thm::uniform) with height term $d^2H$.

Algorithm 2 keeps that projection across stages. It [selects pivots](pivots.md#pivots::prop::selection), assigns local precisions to the selected components and computes a second projection by [approximate transposition](batch.md#batch::thm::transpose). Adding local resultant valuations proves [rank descent](stages.md#stages::prop::progress). The [certificate](local.md#local::lem::certificate) turns this into an exact algorithm.

- Both algorithms use [short rows](projection.md#projection::prop::short_rows) in dimension $r+1$ or $r+2$. The [prefix Gram determinants](projection.md#projection::cor::long_columns) have $O(r^2)$ bits. The two reduction charges are bounded by $r^{\omega+2}$ and $r^{\alpha(\omega)}$ up to logarithms. The latter dominates even at $\omega=3$. The alternative [overlapping windows](projection.md#projection::cor::windows) reduce the entry length to $O(r)$ for classical LLL.
- With $N=n+1$ and $Y=65536(d+r^3+H)$, [two integer reconstructions](batch.md#batch::lem::grid) and [finite grids](grid.md#grid::thm::leaf) cost $\widetilde O(NY B^5 2^b)$. Here $b=\lceil\sqrt{2\log_2 N}\rceil$ and $B=\lceil N^{1/b}\rceil$. The [size estimate](grid.md#grid::lem::sizes) gives $5\log_2 B+b\le(7/\sqrt2)\sqrt{\log_2 N}+O(1)$, with $7/\sqrt2<5$.

The [height coefficient](main.md#main::cor::coefficient_height) is $d^{1+o(1)}$ uniformly in $H$. Compare this with the [output benchmark](main.md#main::prop::output_size) of $\Omega(dH)$ bits in the worst case. If $d^{\alpha(\omega)-1}\le 2^{5\sqrt{\log_2 d}}H$, the [full expected cost](main.md#main::cor::large_height) is within a factor of $2^{5\sqrt{\log_2 d}}=d^{o(1)}$ of this lower bound up to logarithms. For fixed $d$ the cost is quasi-linear in $H$. The [choice of projection](main.md#main::cor::choice) also provides the smaller of the two displayed height terms. For $H=O(d^\tau)$ with fixed $\tau\ge0$, the [total bounds](main.md#main::cor::regimes) save a fixed power over $d^6$ for $\tau<4$ and $\tau<5$, respectively.

## Scope of comparison

The [Zassenhaus search](local.md#local::cor::zassenhaus) takes $\widetilde O(2^r d(d+H))$ bit operations including the lift, given the primitive squarefree part and its local factors at a good prime of $O(\log(d+H))$ bits. This estimate uses our fast arithmetic model. With $r\le d$ it gives $\widetilde O(d^2 2^d)$ for $H=O(d)$ and a height term $\widetilde O(d\,2^d H)$.

The [2010 table](references.md#references::ref::HN_2010), [working draft](references.md#references::ref::HNH_draft) and [2013 tutorial](references.md#references::ref::H_2013) separate costs differently. The tutorial gives $\widetilde O(r^6)$ for reduction and $\widetilde O(r^6)+\mathrm{Poly}_{\le 5}(d,H)$ for the full cost, where the polynomial has total degree at most five. The [deterministic comparison](comparison.md#comparison::thm::baseline) combines older results and matches the degree exponent in the [two-parameter corollary](main.md#main::cor::degree_height) when $H=O(d)$, with quadratic height dependence. The main contribution is the joint bound in $d,H$. This comparison concerns the stated upper bounds and establishes no claim of historical priority.

## Dependency Graph

Each arrow points from a prerequisite to a file that uses it. The bibliography is shown even though references are exempt from YAML imports. The matrix module is needed only for the explicit overhead in the fast corollary. The edge from the single-projection module to the final module is for the joint corollaries.

```mermaid
flowchart TD
    a["references.md"]
    b["model.md"]
    c["matrix.md"]
    d["local.md"]
    e["projection.md"]
    f["single.md"]
    g["grid.md"]
    h["batch.md"]
    i["pivots.md"]
    j["stages.md"]
    k["main.md"]
    l["comparison.md"]
    a --> b
    b --> c
    a --> c
    b --> d
    a --> d
    d --> e
    b --> e
    b --> f
    d --> f
    e --> f
    b --> g
    a --> g
    g --> h
    b --> h
    a --> h
    d --> i
    e --> i
    b --> i
    b --> j
    d --> j
    e --> j
    i --> j
    h --> j
    b --> k
    d --> k
    i --> k
    e --> k
    j --> k
    g --> k
    a --> k
    f --> k
    c --> k
    b --> l
    d --> l
    a --> l
```

## File Overview

| Module | Role | Key tags |
| --- | --- | --- |
| [references.md](references.md) | Literature and exact locations | `ref::Storjohann_1996`, `ref::LLL_1982` |
| [model.md](model.md) | Output, heights, arithmetic and reduction | `def::input`, `prop::reduction` |
| [local.md](local.md) | Preparation, projection evaluation, exact checking and subset search | `prop::preprocessing`, `lem::identities`, `lem::certificate`, `cor::zassenhaus` |
| [projection.md](projection.md) | Concentration, simultaneous witnesses and two encodings | `lem::witnesses`, `cor::long_columns`, `prop::short_rows`, `cor::windows` |
| [single.md](single.md) | Separation by a resultant and the one-projection theorem | `def::algorithm`, `lem::separation`, `thm::uniform` |
| [pivots.md](pivots.md) | Selection and exact space arithmetic | `prop::selection`, `lem::intersections` |
| [grid.md](grid.md) | Growing boxes, prime supply and both directions of grid evaluation | `lem::supply`, `lem::coefficient`, `thm::leaf` |
| [batch.md](batch.md) | Unequal moduli and approximate transposition | `thm::remainders`, `thm::transpose`, `cor::unequal_lifts` |
| [stages.md](stages.md) | Two projections and the rank argument | `lem::records`, `prop::progress` |
| [matrix.md](matrix.md) | Optional quantitative matrix construction | `lem::independent`, `lem::growth`, `thm::integer_product` |
| [main.md](main.md) | Two projections and bounds for both algorithms | `def::algorithm`, `thm::factorization`, `cor::degree_height`, `cor::fast`, `cor::cubic`, `cor::large_height`, `cor::regimes` |
| [comparison.md](comparison.md) | Independent deterministic benchmark | `lem::degree_test`, `thm::baseline` |

## Reading Order

1. [references.md](references.md)
2. [model.md](model.md)
3. [local.md](local.md)
4. [projection.md](projection.md)
5. [single.md](single.md)
6. [pivots.md](pivots.md)
7. [grid.md](grid.md)
8. [batch.md](batch.md)
9. [stages.md](stages.md)
10. [matrix.md](matrix.md)
11. [main.md](main.md)
12. [comparison.md](comparison.md)
