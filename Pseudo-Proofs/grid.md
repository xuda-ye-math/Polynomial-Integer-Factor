---
namespace: grid
imports:
  - model.md
---

# Evaluation on finite grids with a growing number of variables

We adapt the curve construction of [BGGKU_2022](references.md#references::ref::BGGKU_2022). Each prime may use its own grid. Reversing the high degrees and extracting one coefficient for all remaining degrees together will control the number of derivatives. We include the transposed maps because the eventual weights can have different denominators.

---

<a id="grid::def::box"></a>`def::box` << [model::def::costs](model.md#model::def::costs)

**Definition (Degree and bit parameters).**
Let $N\ge2$ and $Y\ge\lceil\log_2(2N)\rceil$ be integers. Write
$$
\ell=\lceil\log_2(2NY)\rceil,\qquad
b=\lceil\sqrt{2\log_2 N}\rceil,\qquad
B=\lceil N^{1/b}\rceil,\qquad L=b(B-1)+1.
$$
Here $b$ counts variables, $B$ is the radix and $L$ bounds total degree strictly. The exponent box is $\mathcal B=\{0,\ldots,B-1\}^b$. Put $h=\lfloor(L-1)/2\rfloor$. Write $Z^e=\prod_{j=0}^{b-1}Z_j^{e_j}$ and $|e|=\sum_j e_j$. Throughout the evaluation and batch estimates, a tilde hides only fixed powers of $\ell$, with constants independent of $b,N,Y$.

---

<a id="grid::lem::sizes"></a>`lem::sizes` << [def::box](#grid::def::box), [model::def::costs](model.md#model::def::costs)

**Lemma (Uniform sizes).**
The integer parameters are computable by integer comparisons. We have
$$
B^b=O(N),\qquad
(2B)^b=O(N B^2),\qquad
B^5 2^b=O(\Phi(N)).
$$

**Proof.**
Compare $2^{b^2}$ with $N^2$ and $B^b$ with $N$ to find the least suitable integers. The rounding of $B$ gives
$$
N\le B^b\le N\exp(bN^{-1/b}),\qquad
\log_2 B=\log_2 N/b+O(N^{-1/b}).
$$
The exponential factor is bounded since $bN^{-1/b}\to0$. Also $0\le b-2\log_2 N/b<2$, so $2^b\le4B^2$. In particular $B^k=O_k(N)$ for any fixed $k$. Finally,
$$
5\log_2 B+b\le(5/\sqrt2+\sqrt2)\sqrt{\log_2 N}+O(1)
\le 5\sqrt{\log_2 N}+O(1).
$$
This proves the last assertion. $\blacksquare$

---

<a id="grid::def::suitable"></a>`def::suitable` << [def::box](#grid::def::box)

**Definition (Suitable prime).**
Set $Q=2(B-1)$ and $m=\lceil\log_2 B\rceil$. For $m\ge6$ a suitable prime comes with a positive divisor $t$ of $q-1$ such that
$$
q>b,\qquad q\le Q\ell^{48},\qquad Q(1-3/m)\le t\le Q .
$$
The divisor may vary from prime to prime.

---

<a id="grid::lem::supply"></a>`lem::supply` << [def::box](#grid::def::box), [def::suitable](#grid::def::suitable), [model::def::costs](model.md#model::def::costs)

**Lemma (Supply of distinct primes).**
Given a positive integer $k=O(L\ell)$ with a fixed implied constant, one can deterministically find $k$ distinct suitable primes with their divisors, or report failure, in $\widetilde O(N)$ bit operations. Failure is possible only for bounded $N$, uniformly over $Y$.

**Proof.**
Report failure if $m<6$. Choose
$$
C=\begin{cases}
\ell^{12} & Q\ge \ell^{24},\\
\ell^{48} & Q<\ell^{24},
\end{cases}
\qquad x=C Q,\qquad z=\min(C,Q).
$$
In either case the larger factor of $x$ is at least the square of the smaller, so $z\le x^{1/3}$. Count pairs of an integer $v$ and a prime $q$ with
$$
(1-1/m)z\le v\le z,\qquad
x_-=(1-2/m)x<q\le(1-1/m)x=x_+,\qquad q\equiv1\pmod v .
$$
If $z=Q$ take $t=v$. Otherwise take $t=(q-1)/v$. In the latter case $Q(1-2/m)-1/C<t\le Q$, so the required lower bound holds as $CQ\ge m$. Also $q>b$ for all sufficiently large $N$.

Write $\pi(y,v,1)$ for the number of primes up to $y$ congruent to one modulo $v$. By the Bombieri–Vinogradov estimate in [Cojocaru_Murty](references.md#references::ref::Cojocaru_Murty), for all sufficiently large $x$,
$$
\sum_{v\le z}\max_{2\le y\le x}
\left|\pi(y,v,1)-\frac{\operatorname{li}(y)}{\varphi(v)}\right|
\ll \frac{x}{(\ln x)^4}.
$$
Indeed $x^{1/3}$ lies below the allowed square root divided by any fixed logarithmic power for large $x$. The interval for $v$ contains at least $z/m$ integers, each with $\varphi(v)\le z$. The difference of logarithmic integrals at the two endpoints is at least $x/(m\ln x)$. Applying the estimate at both endpoints gives at least a constant times $x/(m^2\ln x)$ pairs, since $m=O(\ln x)$.

Let $c_q$ be the number of pairs at $q$. It is bounded by the divisor count $\tau(q-1)$. For $l\ge0$ one has $(l+1)^2\le\binom{l+3}{3}$. Multiplicativity bounds $\tau(j)^2$ by the number of ordered quadruples of positive integers with product $j$. Summing first over the fourth coordinate gives
$$
\sum_q c_q^2\le\sum_{j\le x}\tau(j)^2\le x(1+\ln x)^3.
$$
Cauchy–Schwarz now gives
$$
\#\{q:c_q>0\}\gg\frac{x}{m^4(\ln x)^5}
\gg B \ell^3,
$$
using $\ln x=O(\ell)$ and $C\ge \ell^{12}$. This exceeds the request for large $N$ since $L \ell=O(B\ell^2)$.

Sieve up to $x$ and scan the interval for $v$ at each prime, retaining a single admissible divisor per prime. Stop at the requested count or report failure upon exhaustion. All indices have $O(\ell)$ bits. This takes $\widetilde O(xz)=\widetilde O(B^2)\subseteq\widetilde O(N)$ by [sizes](#grid::lem::sizes). No analytic threshold is needed by the algorithm. $\blacksquare$

---

<a id="grid::def::maps"></a>`def::maps` << [def::box](#grid::def::box), [def::suitable](#grid::def::suitable)

**Definition (Two finite field maps).**
Fix a suitable pair $q,t$. Let $M=O(NL^2)$ and $a_\mu\in\mathbb F_q^b$ for $1\le\mu\le M$, allowing repetitions. With $F(Z)=\sum_{e\in\mathcal B} f_e Z^e$ over $\mathbb F_q$, the two maps at these fixed points are
$$
(f_e)_e\longmapsto \big(F(a_\mu)\big)_\mu,\qquad
(w_\mu)_\mu\longmapsto
\left(\sum_{\mu=1}^M w_\mu a_\mu^e\right)_{e\in\mathcal B}.
$$
They are transposes with respect to the coordinate pairings. Restricting the first input to a subset of exponents means keeping just those output coordinates of the second map.

---

<a id="grid::lem::reversal"></a>`lem::reversal` << [def::box](#grid::def::box), [def::suitable](#grid::def::suitable), [def::maps](#grid::def::maps), [model::def::costs](model.md#model::def::costs)

**Lemma (Halving the total degree).**
For either map it suffices to solve at most $2(b+1)$ instances in the same box and field with total degree at most $h$, using at most $M$ points per instance. The additional cost is $\widetilde O(NB+M)$ bits.

**Proof.**
Choose $b+1$ distinct shifts $\delta\in\mathbb F_q$, possible by [suitable](#grid::def::suitable). Assign each point to a shift for which $y=a_\mu+\delta\mathbf 1$ has no zero coordinate. At most $b$ shifts are forbidden.
For that group translate the polynomial to $F_\delta(Z)=F(Z-\delta\mathbf 1)$. Put $e_*=(B-1,\ldots,B-1)$ and let $G$ retain the terms of $F_\delta$ of degree at most $h$. Place the coefficient of each other term at $e_*-e$ in a new polynomial $K$.
Then
$$
F(a_\mu)=G(y)+y^{e_*}K(y^{-1}),
$$
where inversion is coordinatewise. The new degree of each reversed term is at most $L-1-(h+1)\le h$.

For the transpose supply $w_\mu$ at $y$ and $w_\mu y^{e_*}$ at $y^{-1}$. Use the former outputs at $|e|\le h$ and the latter outputs at $e_*-e$ for $|e|>h$. This restriction matters when the reversed box leaves unused positions. Apply the transpose of the translation and sum over the groups. The identity for $F(a_\mu)$ proves the resulting pairing.

A translation uses the univariate binomial matrix successively on the fibers of each coordinate. Direct application in either direction takes $O(b B^{b+1})$ field operations. Pascal's recurrence supplies the binomial coefficients without division.
Point assignment, inversion and powering take $M \ell^{O(1)}$ bit operations. By [sizes](#grid::lem::sizes), $b=O(\ell)$ and $\log_2 q=O(\ell)$, so even repeating for every shift gives the stated cost. $\blacksquare$

---

<a id="grid::lem::fibers"></a>`lem::fibers` << [def::box](#grid::def::box), [def::suitable](#grid::def::suitable), [def::maps](#grid::def::maps), [model::def::costs](model.md#model::def::costs)

**Lemma (Product grids).**
Let $S_0\subseteq\mathbb F_q$ have at most $2B$ elements. On the full grid $S_0^b$ both maps cost $\widetilde O(NB^2)$ bits.

**Proof.**
For a single variable, evaluation on $S_0$ costs $\widetilde O(B)$ by [arithmetic](model.md#model::prop::arithmetic). For the transposed map compute the first $B$ coefficients of
$$
\sum_{x\in S_0}\frac{w_x}{1-xZ}
=\sum_{j\ge0}\left(\sum_{x\in S_0}w_x x^j\right)Z^j .
$$
Use a balanced tree adding fractions by cross multiplication. The sum of degrees plus the number of nodes per level is $O(B)$. The final denominator has constant term one, so truncated division has the same soft cost, also for $0\in S_0$.

Apply the univariate maps along one dimension at a time, reversing the order for transposition. At most $(2B)^{b-1}$ fibers are present at any step. Each arrangement into fibers can be done by sorting with $O(b\ell)$-bit keys. Apply [sizes](#grid::lem::sizes) and absorb the factor $b$ into fixed logarithmic powers. $\blacksquare$

---

<a id="grid::def::curves"></a>`def::curves` << [def::box](#grid::def::box), [def::suitable](#grid::def::suitable), [def::maps](#grid::def::maps)

**Definition (Curve and truncation).**
Put
$$
u=(q-1)/t-1,\qquad s=\lceil h/t\rceil,\qquad
C_{a,j}(z)=\left(z+\frac{a_j}{u+1}\right)^{u+1}-z^{u+1}.
$$
Let $C_a$ collect these $b$ coordinates. For $\tau\in\mathbb F_q$ write
$$
S_\tau=\{\beta^{u+1}-\tau^{u+1}:\beta\in\mathbb F_q\},\qquad
\Delta_{a,\tau}(X)=C_a(\tau+X)-C_a(\tau).
$$
For any polynomial $P(Z)$ define its Hasse derivatives by
$$
P(Z+V)=\sum_{\alpha\ge0}(\partial^{[\alpha]}P)(Z)V^\alpha .
$$

---

<a id="grid::lem::coefficient"></a>`lem::coefficient` << [def::box](#grid::def::box), [def::suitable](#grid::def::suitable), [def::maps](#grid::def::maps), [def::curves](#grid::def::curves)

**Lemma (One coefficient for all degrees).**
Assume $F$ has total degree at most $h$. Then
$$
R_a(z)=\sum_{|e|\le h} f_e z^{u(h-|e|)} C_a(z)^e
$$
has degree below $sq$ and $[z^{uh}]R_a=F(a)$. Here and below coefficients outside the box are zero. The desired coefficient is a linear combination of evaluations of Hasse derivatives on grids $S_\tau^b$ of side at most $2B$.

**Proof.**
Since $1\le u+1\le q-1$, each coordinate has degree at most $u$ and its $z^u$ coefficient is $a_j$. The extra power of $z$ puts the leading contribution of every term at the same degree $uh$. This works also for $u=0$. We have $uh\le (q-1)h/t<sq$ as $h>0$.
Moreover $C_a(\tau)\in S_\tau^b$ and $|S_\tau|=t+1\le2B$, by cyclicity of the nonzero field elements.

The polynomials $(z-\tau)^s$ are pairwise coprime. Hence the $q$ series $R_a(\tau+X)\bmod X^s$ determine $R_a$ uniquely by the Chinese remainder theorem for polynomials. Write the corresponding linear functional as
$$
[z^{uh}]R_a=\sum_{\tau\in\mathbb F_q}\sum_{j=0}^{s-1}\eta_{\tau,j}[X^j]R_a(\tau+X).
$$
The scalars $\eta_{\tau,j}$ are independent of $a$ and $F$.
For $0\le k<s$ let
$$
P_{\tau,k}(Z)=\sum_{|e|\le h} f_e\,\left([X^k]\,(\tau+X)^{u(h-|e|)}\right)Z^e.
$$
As every component of $\Delta_{a,\tau}$ is a multiple of $X$, the definition of Hasse derivatives gives
$$
R_a(\tau+X)\equiv
\sum_{k+|\alpha|<s} X^k\Delta_{a,\tau}(X)^\alpha
(\partial^{[\alpha]}P_{\tau,k})(C_a(\tau))\pmod{X^s}.
$$
Consequently the multiplier of this grid evaluation in $F(a)$ is
$$
\chi_{a,\tau,k,\alpha}=
\sum_{0\le j<s}\eta_{\tau,j}[X^j]\left(X^k\Delta_{a,\tau}(X)^\alpha\right).
$$
All formulas work at $\tau=0$ and also when a characteristic divides a factorial, as they use coefficient extraction without factorial denominators. $\blacksquare$

---

<a id="grid::thm::leaf"></a>`thm::leaf` << [def::box](#grid::def::box), [def::suitable](#grid::def::suitable), [def::maps](#grid::def::maps), [def::curves](#grid::def::curves), [model::def::costs](model.md#model::def::costs)

**Theorem (Cost at one prime).**
For any supplied suitable pair, both finite field maps can be computed deterministically within
$$
\widetilde O\left(q\,2^b(NB^2+M)\right)
\subseteq \widetilde O\left(NB^3 2^b\right)
$$
bit operations.

**Proof.**
First use [reversal](#grid::lem::reversal). For every $\tau,k,\alpha$ of [coefficient](#grid::lem::coefficient), apply the coefficient multipliers defining $P_{\tau,k}$, form its Hasse derivative and evaluate by [fibers](#grid::lem::fibers). For each point use the entry at $C_a(\tau)$, multiply by $\chi_{a,\tau,k,\alpha}$ and add to the result.

For the transpose first add $w_\mu\chi_{a_\mu,\tau,k,\alpha}$ at $C_{a_\mu}(\tau)$, summing all collisions, then apply the transposed grid map. For each $|e|\le h$ with $e\ge\alpha$ coordinatewise, multiply the output at $e-\alpha$ by
$$
\binom{e}{\alpha}\,[X^k]\,(\tau+X)^{u(h-|e|)},\qquad
\binom{e}{\alpha}=\prod_j\binom{e_j}{\alpha_j},
$$
and add to coordinate $e$. This reverses all coefficient operations since the Hasse derivative sends $Z^e$ to $\binom e\alpha Z^{e-\alpha}$ when $e\ge\alpha$ and to zero otherwise.

The divisor bound in [suitable](#grid::def::suitable) and $m\ge(\log_2 N)/b$ imply
$$
s\le\left\lceil\frac{b}{4(1-3/m)}\right\rceil\le b/4+O(1),
$$
since $b/m=O(1)$ and $m\ge6$. The number of pairs $k,\alpha$ is
$$
\binom{b+s}{s-1}
\le4^{s-1}(5/4)^{b+s}=O(2^b).
$$
Indeed, keep the term of degree $s-1$ in $(1+1/4)^{b+s}$ and use $4(5/4)^5<16$. Enumerate these indices recursively within their total degree bound. Each prefix extends by zeros, so the total number of visited prefixes is at most $b+2$ times the number of pairs.

To precompute $\eta$ invert the $sq$ by $sq$ matrix of truncated translations on polynomials of degree below $sq$ and take the row for $uh$. This matrix is invertible by [coefficient](#grid::lem::coefficient). Generating the one-dimensional sets $S_\tau$ and all shared binomial tables and inverting the matrix cost a fixed polynomial in $q,B,b,s$, hence $\widetilde O(N)$ by [sizes](#grid::lem::sizes) and $q\le2B \ell^{48}$.

For each triple $\tau,k,\alpha$, the cost per point for the increment powers and their contraction with $\eta$ is a fixed polynomial in $\ell$. Use binary powering modulo $X^s$ and $|\alpha|<s$. The scalar multipliers for individual monomials can be computed the same way, with $u h$ of $O(\ell)$ bits.
Enumeration of the full product grid $S_\tau^b$ is charged per triple to [fibers](#grid::lem::fibers). Sort by grid coordinates for lookups or accumulation. Together with [fibers](#grid::lem::fibers), the cost per triple is $\widetilde O(NB^2+M)$ in either direction.
The number of shifts is logarithmic. Apply $M=O(NL^2)$ and $L\le bB$ to conclude. $\blacksquare$
