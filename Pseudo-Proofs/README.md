# Las Vegas factorization of dense integer polynomials

[Read the proofs offline](dependencies.html) · [Paper](../Paper/main.pdf) · [Project page](../index.html)

For nonzero $F\in\mathbb Z[X]$ of degree $d\ge2$, let $H=1+\lceil\log\|F\|_\infty\rceil$. All logarithms are binary except $\ln$. Both algorithms return the signed content, distinct positive-leading primitive irreducible factors and their multiplicities. Each is Las Vegas on every input. The bounds include preparation, random bits, failed trials, verification and output.

Let $r=r(p)$ count the distinct monic irreducible factors of the primitive squarefree part modulo the good prime $p$ obtained in [preparation](local.md#local::prop::preprocessing). On the right-hand sides $\mathbb E_p[\cdot]$ averages only over the choice of $p$. Omit it for a prescribed good prime of $O(\log(d+H))$ bits. The tilde suppresses fixed powers of $\log(d+H)$.

## Expected bit costs

**Theorem 1. [One projection](single.md#single::thm::uniform).** [Algorithm 1](single.md#single::def::algorithm) uses a uniform lift and ordinary matrix multiplication. Its expected bit cost is

$$
\widetilde O\left(\mathbb E_p\bigl[r^4\bigr]+d^2(d+H)\right).
$$

**Theorem 2. [Two projections](main.md#main::thm::factorization).** [Algorithm 2](main.md#main::def::algorithm) uses unequal local precisions and the integer matrix product of [Appendix B](matrix.md#matrix::thm::integer_product). Its expected bit cost is

$$
\widetilde O\left(\mathbb E_p\left[
r^{13/4}\,2^{12(\log r)^{3/4}\sqrt{\log\log(4r)}}
+d\,2^{5\sqrt{\log d}}(d+r^2+H)\right]\right).
$$

**Corollary 1. [Bounds in the input parameters](main.md#main::cor::degree_height).** Since $r\le d$, the respective bounds are

$$
\begin{aligned}
\text{Algorithm 1}\quad&
\widetilde O\left(d^4+d^2H\right),\\[3pt]
\text{Algorithm 2}\quad&
\widetilde O\left(d^{13/4}\,2^{12(\log d)^{3/4}\sqrt{\log\log(4d)}}
+d\,2^{5\sqrt{\log d}}H\right).
\end{aligned}
$$

The second estimate is $\widetilde O(d^{13/4+o(1)}+d^{1+o(1)}H)$. Each small exponent depends only on $d$. Both algorithms are quasi-linear in $H$ at fixed degree. No hypothesis on zeros of zeta functions is used.

## How the estimates arise

- **One projection.** [Uniform separation](single.md#single::lem::separation) tests a single draw against a sequence of sets fixed before sampling. The upper bound on the dimension of their rational spans halves at each step. These sets occur only in the proof. The algorithm lifts once, extracts once per trial and groups equal integer columns.
- **Two projections.** A trial keeps its first column. The [pivot test](pivots.md#pivots::prop::selection) selects where the second column needs local data. A [transposed calculation](batch.md#batch::thm::transpose) produces that column on all indices. Each [intersection over the binary field](stages.md#stages::prop::progress) preserves the block indicators. Both algorithms use the same [exact certificate](local.md#local::lem::certificate).
- **A common rank estimate.** For each block, a [bounded integer combination](rank.md#rank::lem::zeros) vanishes at about half the independent coordinates. Summing [resultant bounds](rank.md#rank::prop::bound) then controls all difference ranks. The argument allows distinct multipliers for the rows.
- **Degree term.** The [weighted carry basis](projection.md#projection::lem::digits) has order at most $3r$. A [delayed estimate](schedule.md#schedule::lem::delay) bounds the [total precision](reduction.md#reduction::lem::budgets) of the recursive calls. [Short-row extraction](projection.md#projection::prop::short_rows) charges the matrix cost at a bit length quasi-linear in $r$. The [explicit product](matrix.md#matrix::thm::integer_product) accounts for the factor with constant $12$, including construction, padding and interpolation.
- **Height term.** The [grid calculation](grid.md#grid::lem::sizes) bounds the batch overhead by $B^5 2^b$ with $b=\lceil\sqrt{2\log N}\rceil$ and $B=\lceil N^{1/b}\rceil$. Here $5\log B+b\le(7/\sqrt2)\sqrt{\log N}+O(1)$ and $7/\sqrt2<5$. This gives [a near-linear bound in the dense input size](main.md#main::cor::large_height) at sufficiently large $H$.

## Comparing the two algorithms

To compare the number of projections with a common matrix routine, use the [ordinary products](main.md#main::cor::cubic) or the [fast products](main.md#main::cor::fast) in both. The former gives degree term $d^4$ in both bounds, and the latter gives the same explicit degree term as Theorem 2. The height terms stay $d^2H$ and $d\,2^{5\sqrt{\log d}}H$, respectively. The [output size](main.md#main::prop::output_size) is $\Omega(dH)$ bits in the worst case.

The [Zassenhaus search](local.md#local::cor::zassenhaus) costs $\widetilde O(2^r d(d+H))$ with the stated lifting and arithmetic conventions. The [deterministic comparison](comparison.md#comparison::thm::baseline) combines classical reduction results and has quadratic dependence on $d+H$. The [2010 table](references.md#references::ref::HN_2010), [working draft](references.md#references::ref::HNH_draft) and [2013 tutorial](references.md#references::ref::H_2013) distinguish the reduction cost from the remaining work. These comparisons concern theoretical upper bounds.

## Dependency Graph

Each arrow points from a prerequisite to a module that uses it. Bibliographic links are included. The proof of Theorem 1 does not require Appendix B.

```mermaid
flowchart TD
    a["references.md"]
    b["model.md"]
    c["local.md"]
    d["schedule.md"]
    e["precision.md"]
    f["reduction.md"]
    g["projection.md"]
    h["rank.md"]
    i["single.md"]
    j["pivots.md"]
    k["grid.md"]
    l["batch.md"]
    m["stages.md"]
    n["matrix.md"]
    o["main.md"]
    p["comparison.md"]
    a --> b
    a --> c
    b --> c
    a --> e
    b --> e
    d --> e
    b --> f
    d --> f
    e --> f
    b --> g
    c --> g
    d --> g
    e --> g
    f --> g
    b --> h
    c --> h
    g --> h
    b --> i
    c --> i
    d --> i
    g --> i
    h --> i
    b --> j
    c --> j
    g --> j
    a --> k
    b --> k
    a --> l
    b --> l
    k --> l
    b --> m
    c --> m
    g --> m
    h --> m
    j --> m
    l --> m
    a --> n
    b --> n
    a --> o
    b --> o
    c --> o
    d --> o
    g --> o
    i --> o
    j --> o
    k --> o
    m --> o
    n --> o
    a --> p
    b --> p
    c --> p
    n --> p
```

## File Overview

| Module | Role | Key tags |
| --- | --- | --- |
| [references.md](references.md) | Sources, assumptions and pinpoint citations | `ref::NS_planar` · `ref::Pass_2026` |
| [model.md](model.md) | Input, arithmetic and two matrix cost budgets | `def::input` · `def::costs` · `lem::height` |
| [local.md](local.md) | Good primes, local data, lifting and exact tests | `prop::preprocessing` · `lem::identities` · `lem::certificate` |
| [schedule.md](schedule.md) | Fixed slots, alternating pairs and the comparison profile | `def::slots` · `lem::delay` · `thm::order` |
| [precision.md](precision.md) | Dyadic arrays, exact integer operations and local costs | `def::routine` · `lem::rebuild` · `prop::accuracy` |
| [reduction.md](reduction.md) | Sum of the local costs and integral retention | `lem::budgets` · `prop::sum` · `thm::retention` |
| [projection.md](projection.md) | Weighted carries, extraction and simultaneous witnesses | `def::extraction` · `prop::short_rows` · `lem::witnesses` |
| [rank.md](rank.md) | Integer combinations and resultant divisibility | `lem::zeros` · `prop::bound` |
| [single.md](single.md) | Algorithm 1 and Theorem 1 | `lem::separation` · `def::algorithm` · `thm::uniform` |
| [pivots.md](pivots.md) | Selection and binary subspaces | `def::state` · `prop::selection` · `lem::intersections` |
| [grid.md](grid.md) | Prime supply, interpolation and finite grids | `lem::sizes` · `lem::supply` · `thm::leaf` |
| [batch.md](batch.md) | Unequal precisions and batched polynomial operations | `thm::remainders` · `thm::transpose` · `cor::unequal_lifts` |
| [stages.md](stages.md) | Second column and binary rank descent | `def::second` · `lem::records` · `prop::progress` |
| [matrix.md](matrix.md) | Appendix B. Explicit multiplication at the limiting exponent | `lem::growth` · `lem::bit_cost` · `thm::integer_product` |
| [main.md](main.md) | Algorithm 2, Theorem 2, Corollary 1 and variants | `def::algorithm` · `thm::factorization` · `cor::degree_height` |
| [comparison.md](comparison.md) | Appendix A. Separate deterministic bound | `prop::reduction` · `lem::degree_test` · `thm::baseline` |

## Reading Order

1. [references.md](references.md) Check the external ingredients as needed.
2. [model.md](model.md) Fix the arithmetic conventions and coefficient heights.
3. [local.md](local.md) Obtain the local factorization and the common certificate.
4. [schedule.md](schedule.md) Prove the delayed bound and convergence for a list of real numbers.
5. [precision.md](precision.md) Realize the comparison profile using finite precision.
6. [reduction.md](reduction.md) Charge each level to the fixed group cuts and recover exact rows.
7. [projection.md](projection.md) Encode one or two columns and prove the probability estimate.
8. [rank.md](rank.md) Bound the sum of the difference ranks on the selected components.
9. [single.md](single.md) Conclude the single-column proof with ordinary products.
10. [pivots.md](pivots.md) Choose the local indices for each stage of Algorithm 2.
11. [grid.md](grid.md) Bound grid evaluation and its transpose.
12. [batch.md](batch.md) Convert the local precision budget into bit costs.
13. [stages.md](stages.md) Bound the excess dimension after each intersection.
14. [matrix.md](matrix.md) Derive the integer matrix cost used in Theorem 2.
15. [main.md](main.md) Combine the two proofs and compare the height terms.
16. [comparison.md](comparison.md) Compare with a classical deterministic method.
