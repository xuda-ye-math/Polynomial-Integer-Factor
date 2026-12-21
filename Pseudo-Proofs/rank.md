---
namespace: rank
imports:
  - model.md
  - local.md
  - projection.md
---

# A rank bound from simultaneous resultants

For the local factors<sup>[blocks](local.md#local::def::blocks)</sup> use the scales<sup>[scales](projection.md#projection::def::scales)</sup> of the first column. The following argument permits a different integer multiplier in each congruence. We impose zeros on about half the independent columns so that the coefficients of a linear combination stay small.

---

<a id="rank::def::records"></a>`def::records` << [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales)

**Definition (Congruence records).**
Fix $1\le j\le r$. Let $P>2^{1024Lj}$ be a power of $p$ and let $P_i$ be powers of $p$ for $i$ in a subset $I$ of the local indices. For an integer matrix $Z$ with $r$ columns, require for each row $z$ a nonzero integer $c_z$ and an integer polynomial $T$ of degree below $n$. Write $u=c_z z$. The conditions are

$$
\begin{aligned}
T&\equiv D_P(u)\pmod P,&
T&\equiv u_i f'\pmod{(P_i,F_i(P_i))}\quad(i\in I),\\
\|u\|_\infty&\le 2^{80Lj},&
\|T\|_\infty&\le 2^{10D_p+640Lj}.
\end{aligned}
$$

For each nonempty $I\cap I_\nu$, choose one reference index and subtract its column in $Z$ from the other columns there. Let $k_\nu$ be the rational rank of those differences. Take $k_\nu=0$ for an empty or singleton intersection.

---

<a id="rank::lem::zeros"></a>`lem::zeros`

**Lemma (A bounded combination with zero coordinates).**
Suppose $l\ge2$ independent integer rows have entries of magnitude at most the positive integer $A_1$. For any $\lfloor l/2\rfloor$ specified columns there is a nonzero integer combination vanishing in those columns with each multiplier of magnitude at most $4lA_1$.

**Proof.**
Put $B_1=4lA_1$. For coefficients in $\{0,\ldots,B_1\}^l$ the number of images on the specified columns is at most

$$
 (2lB_1 A_1+1)^{\lfloor l/2\rfloor}<(B_1+1)^l ,
$$

since $2lB_1 A_1+1=B_1^2/2+1$. Subtract two coefficient lists with the same image. Independence makes the resulting row nonzero. $\blacksquare$

---

<a id="rank::prop::bound"></a>`prop::bound` << [model::def::input](model.md#model::def::input), [local::def::blocks](local.md#local::def::blocks), [local::def::derivatives](local.md#local::def::derivatives), [projection::def::scales](projection.md#projection::def::scales), [def::records](#rank::def::records)

**Proposition (Degree-weighted rank bound).**
Suppose [records](#rank::def::records) holds and $m_i\log P_i\ge Q>0$ for every $i\in I$. Then

$$
Q\sum_\nu k_\nu\le 2048n(D_p+Lj).
$$

The row count is unrestricted. The proof only uses the small combinations for existence.

**Proof.**

1. **Independent rows on one block.** Replace each row $z$ over $\mathbb Q$ by $u=c_z z$. This preserves every difference rank. Adjoin the all-ones row with polynomial $f'$, which meets both congruences by [identities](local.md#local::lem::identities) and the norm bounds by [height](model.md#model::lem::height). The differences have zero in the added row and the reference column has one there. Thus for $k_\nu>0$ the matrix restricted to $I\cap I_\nu$ has rank $l=k_\nu+1\le r$.

2. **One nonzero resultant.** Choose $l$ independent restricted rows. Apply [zeros](#rank::lem::zeros) on this restriction with $A_1=2^{80Lj}$ to any $\lfloor l/2\rfloor$ columns. Use the resulting coefficients for the full rows and their polynomials. Call the combined row $v$ and the polynomial $T_\nu^*$. Then

   $$
   \begin{aligned}
   \|v\|_\infty&\le4r^2\,2^{160Lj}<P,\\
   \|T_\nu^*\|_2
   &\le\sqrt n\,4r^2\,2^{10D_p+720Lj}
     \le 2^{12D_p+730Lj}.
   \end{aligned}
   $$

   The restricted combination is nonzero, so some selected index $i$ in this block has $0<|v_i|<P$. At that index $T_\nu^*$ equals $v_i f'$ on the common component at $P$. Since $F_i(P)$ is monic of positive degree, the constants $\mathbb Z/P$ embed in this quotient. Multiplication by the unit $f'$ preserves the nonzero class of $v_i$ even when $p\mid v_i$. Thus $g_\nu$ cannot divide $T_\nu^*$, so their resultant is nonzero. At the specified zero coordinates use the second congruences instead. By [identities](local.md#local::lem::identities) the resultant is divisible by the product of $P_i^{m_i}$ over those coordinates. No multiplier has been cancelled modulo $p$.

3. **Sum over the blocks.** Since $\lfloor (k_\nu+1)/2\rfloor\ge k_\nu/2$, add the lower bounds and apply Hadamard to the Sylvester matrices. The joint norm bound of [height](model.md#model::lem::height) applied to $f$ gives

   $$
   \begin{aligned}
   \frac Q2\sum_\nu k_\nu
   &\le\sum_{\nu:k_\nu>0}\log|\operatorname{Res}(g_\nu,T_\nu^*)|\\
   &\le n\sum_\nu\log\|g_\nu\|_2+
         \sum_\nu\deg(g_\nu)(12D_p+730Lj)\\
   &\le n\big(n+\log\|f\|_2+12D_p+730Lj\big)
    \le1024n(D_p+Lj).
   \end{aligned}
   $$

   This also covers the case of all ranks zero. $\blacksquare$
