---
namespace: references
imports: []
---

# Sources and scope of the citations

The proof uses algorithms for basic arithmetic and reduction, and the Bombieri–Vinogradov distribution theorem. The other entries locate antecedents and comparisons. Logarithms in the proof are binary unless written as $\ln$.

---

<a id="references::ref::Zassenhaus_1969"></a>`ref::Zassenhaus_1969`

H. Zassenhaus, [On Hensel factorization, I](https://www.sciencedirect.com/science/article/pii/0022314X6990047X), J. Number Theory 1 (1969), 291–311. For the subset search and exponential behavior on Swinnerton-Dyer polynomials see W. Hart, M. van Hoeij and A. Novocin, [Practical polynomial factoring in polynomial time](https://www.math.fsu.edu/~hoeij/papers/issac11/A.pdf#page=2), §2.1. The fast bit estimate in this project is our calculation.

---

<a id="references::ref::LLL_1982"></a>`ref::LLL_1982`

A. K. Lenstra, H. W. Lenstra Jr. and L. Lovász, [Factoring polynomials with rational coefficients](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=13), Math. Ann. 261 (1982), 515–534. For the classical reduction guarantee and cost see §1, especially conditions (1.4)–(1.5) and proposition 1.26 on [PDF p. 8](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=8). See §§2.6–2.7, 2.13 and 3.1–3.4 for the polynomial lattice, divisibility and degree search.

---

<a id="references::ref::NS_planar"></a>`ref::NS_planar`

A. Neumaier and D. Stehlé, [Faster LLL-type reduction of lattice bases](https://perso.ens-lyon.fr/damien.stehle/downloads/n4b.pdf#page=3). The paragraph on two-dimensional reduction on PDF p. 3 gives Schönhage's planar algorithm with rational Gram–Schmidt input, a unimodular output transformation and a quasi-linear bit bound. We use this planar subroutine on pairs of projected rows.

---

<a id="references::ref::Storjohann_1996"></a>`ref::Storjohann_1996`

A. Storjohann, [Faster Algorithms for Integer Lattice Basis Reduction](https://www.research-collection.ethz.ch/server/api/core/bitstreams/35646918-3eff-4bdb-b698-81f9ab9d8aa9/content#page=23), ETH Zürich technical report 249, 1996. See formula (3) on PDF p. 3, the arithmetic model on PDF p. 4, theorems 8–9 on PDF pp. 8–9, lemma 13 and formula (13) on PDF pp. 12–13, theorem 15 and its one-row case on PDF pp. 16–17, theorem 18, lemma 19 and (29) on PDF pp. 19–21, lemmas 20–21 and (30)–(31) on PDF pp. 21–22, and lemma 22, (32)–(34) and theorem 24 on PDF pp. 22–23.
For theorem 8 use the endpoints in the statement of lemma 7, the zero rows in lemma 6 and the Schur complement in the block product (8). In the block reduction of theorem 18 use the stopping conditions from §4 for size reduction and adjacent swaps.
For the scan use the inclusive endpoint range in the definition of a block on PDF p. 19. The loop on PDF p. 22 prints a strict inequality at the upper endpoint. The semi-reduction criterion requires all admissible blocks, including those ending at the last row.
The arithmetic convention on [PDF p. 4](https://www.research-collection.ethz.ch/server/api/core/bitstreams/35646918-3eff-4bdb-b698-81f9ab9d8aa9/content#page=4) reserves the extra exponent for integer arithmetic. Use the individual preprocessing and size-reduction costs and the full middle charge from step 2 in the proof of theorem 24. In lemma 22 the displayed statement has one fewer power of the bit length than that step. We use the larger charge, which accounts for the multiplier following (34). The final simplification near the fast matrix exponent is unnecessary here.

---

<a id="references::ref::OpenAI_upper"></a>`ref::OpenAI_upper`

OpenAI, [An Upper Bound of $9/4$ for the Matrix Multiplication Exponent](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/paper.pdf), October 2, 2026, theorem 1.1. Over $\mathbb C$ the arithmetic operation count for square matrices of side $m$ is $O_\epsilon(m^{9/4+\epsilon})$ for each fixed $\epsilon>0$.

---

<a id="references::ref::OpenAI_exact"></a>`ref::OpenAI_exact`

OpenAI, [The matrix multiplication exponent is nine fourths](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf), November 24, 2026, theorem 1.1. The matching lower bound concerns formal arithmetic circuits over a field. The exponent is an infimum. The factorization algorithms use an upper bound for integer matrices with bit costs and setup included.

---

<a id="references::ref::Pass_2026"></a>`ref::Pass_2026`

R. Pass, [Matrix Multiplication from Polynomial Packings](https://arxiv.org/pdf/2610.28627v2#page=20), arXiv:2610.28627v2. The fixed-exponent integer matrix multiplication theorem uses block recursion and exact divisions in §4.3. For the quantitative construction here, see [§§2–3](https://arxiv.org/pdf/2610.28627v2#page=9), especially items 2.3–2.10 and 3.1–3.4,
the two half rounds in [§4.1 and theorem 4.3](https://arxiv.org/pdf/2610.28627v2#page=17), and the proofs of composition and coefficient extraction in [appendix A](https://arxiv.org/pdf/2610.28627v2#page=23).
The grouping by position, the multivariate interpolation step and the degree-dependent bit estimates are derived in this project.

---

<a id="references::ref::GBN_2026"></a>`ref::GBN_2026`

S. Gusev and D. E. Bernal Neira, [A singly exponential construction of matrix multiplication algorithms with exponent approaching 9/4](https://github.com/SECQUOIA/finite-extraction-matrix-multiplication/tree/main/manuscript-shifted-chains), public manuscript. The [uniform theorem in §5](https://github.com/SECQUOIA/finite-extraction-matrix-multiplication/blob/main/manuscript-shifted-chains/seeds.tex#L304-L407) counts preprocessing steps and characteristic-zero field operations. The [precision remark](https://github.com/SECQUOIA/finite-extraction-matrix-multiplication/blob/main/manuscript-shifted-chains/seeds.tex#L227-L233) discusses the scope of the bit analysis. Included for context only.

---

<a id="references::ref::DL_S_W_2026"></a>`ref::DL_S_W_2026`

M. L. Doğan, V. Lysikov, K. Sakabe and M. Walter, [Tensor value and the 9/4 bound for matrix multiplication](https://arxiv.org/abs/2611.09716), arXiv:2611.09716, abstract and introduction. Field version of the exponent bound.

---

<a id="references::ref::BHKS_2009"></a>`ref::BHKS_2009`

K. Belabas, M. van Hoeij, J. Klüners and A. Steel, [Factoring polynomials over global fields](https://www.math.u-bordeaux.fr/~kbelabas/research/factor-2008.pdf#page=14), J. Théor. Nombres Bordeaux 21 (2009), 15–39. See §§3 and 5, especially proposition 5.6, lemma 5.7, theorem 5.8 and §5.3, for logarithmic derivatives, short rows, resultants and the comparison with Schönhage. In the [published version, p. 33](https://www.numdam.org/article/JTNB_2009__21_1_15_0.pdf), corollary 5.3 counts deterministic modular factorization at a small prime. For that row of the comparison table use $p=\widetilde O(d(d+H))$ as in the deterministic preparation in Appendix A.

In the [published proof of theorem 5.2](https://www.numdam.org/item/10.5802/jtnb.655.pdf#page=19), retain $p$ in $p^{\widetilde\ell}\le p\,2^{d-1}d\|F\|_2$. The truncated polynomial then has norm at most $2^{O(d+H+\log p)}$ by the estimate before the use of the small-prime bound. Hadamard's inequality gives $O(d(d+H+\log p))=O(d(d+H))$ bits for the resultant.

---

<a id="references::ref::HN_2010"></a>`ref::HN_2010`

M. van Hoeij and A. Novocin, [Gradual sub-lattice reduction and a new complexity for factoring polynomials](https://arxiv.org/pdf/1002.0739#page=11), arXiv:1002.0739. See the fast arithmetic estimates in the table following theorem 7 on p. 11.

---

<a id="references::ref::H_2013"></a>`ref::H_2013`

M. van Hoeij, [The complexity of factoring univariate polynomials over the rationals](https://www.math.fsu.edu/~hoeij/papers/issac13/slides.pdf#page=43), ISSAC 2013 tutorial, slides 39 and 43. The [tutorial abstract, p. 1](https://www.math.fsu.edu/~hoeij/papers/issac13/1.pdf#page=1) gives the sixth-power term for reduction. Slide 43 includes the other costs as a polynomial of total degree at most five.

---

<a id="references::ref::KU_2008"></a>`ref::KU_2008`

K. S. Kedlaya and C. Umans, [Fast polynomial factorization and modular composition](https://users.cms.caltech.edu/~umans/papers/KU08-final.pdf#page=27), corollary 4.5 and the discussion of transposition preceding theorem 7.7. This is background for the use of small grids. We prove the variable-modulus versions here.

---

<a id="references::ref::MCA_2013"></a>`ref::MCA_2013`

J. von zur Gathen and J. Gerhard, [Modern Computer Algebra](https://assets.cambridge.org/97811070/39032/frontmatter/9781107039032_frontmatter.pdf#page=9), third edition, Cambridge University Press, 2013. See chapters 8–11 on fast arithmetic, evaluation, interpolation and gcds, and [Section 14.2](https://assets.cambridge.org/97811070/39032/frontmatter/9781107039032_frontmatter.pdf#page=10) on distinct-degree factorization. Both links point to the publisher's table of contents.

---

<a id="references::ref::HL_KU"></a>`ref::HL_KU`

J. van der Hoeven and G. Lecerf, [Fast multivariate multi-point evaluation revisited](https://www.texmacs.org/joris/kucomp/kucomp.pdf#page=20). See theorem 3.10 and §4 for related multipoint methods over residue rings.

---

<a id="references::ref::BGGKU_2022"></a>`ref::BGGKU_2022`

V. Bhargava, S. Ghosh, Z. Guo, M. Kumar and C. Umans, [Fast Multivariate Multipoint Evaluation Over All Finite Fields](https://arxiv.org/pdf/2205.00342#page=16), arXiv:2205.00342. See §4, especially theorems 4.1, 4.5 and 4.7 on PDF pp. 16, 18 and 19. We adapt the use of primes in arithmetic progressions and the curves for evaluation. We give the counting, interpolation and transposition estimates used here.

---

<a id="references::ref::Cojocaru_Murty"></a>`ref::Cojocaru_Murty`

A. C. Cojocaru and M. R. Murty, [An Introduction to Sieve Methods and Their Applications](https://wiki.math.ntnu.no/_media/ma3001/2025h/analyticnumbertheory/bombieri--vinogradov.pdf#page=12), Cambridge University Press, chapter 9, p. 167. We use the unconditional Bombieri–Vinogradov theorem 9.2.1, formula (9.27), with a maximum over endpoints and the logarithmic integral as main term.

---

<a id="references::ref::HNH_draft"></a>`ref::HNH_draft`

M. van Hoeij, A. Novocin and W. Hart, [Complexity analysis of Polynomial Factorization](http://andy.novocin.com/pro/complexity.pdf#page=18), work in progress cited as reference 7 in [Practical polynomial factoring in polynomial time](https://www.math.fsu.edu/~hoeij/papers/issac11/A.pdf#page=7). See printed pp. 1 and 16–17 for the monic squarefree restriction, the qualification on the number of logarithmic derivative coefficients and the distinction between the fast arithmetic estimate and an empirical prediction.

The term $drk(d+H)$ still satisfies $drk(d+H)\le d^2r^2(d+H)$ at $k=r^2$ since $r\le d$. The draft leaves the cost of computing the coefficient bounds by floating-point root finding unanalyzed.
