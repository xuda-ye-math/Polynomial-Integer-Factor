---
namespace: reduction
imports:
  - model.md
  - schedule.md
  - precision.md
---

# The total cost of extracting short rows

Consider the triangular input<sup>[instance](precision.md#precision::def::instance)</sup> to the recursive change of rows<sup>[routine](precision.md#precision::def::routine)</sup>. The fixed schedule<sup>[slots](schedule.md#schedule::def::slots)</sup> controls the positions at which a prefix can pay for precision. We use either of the two matrix budgets<sup>[costs](model.md#model::def::costs)</sup>.

---

<a id="reduction::lem::cuts"></a>`lem::cuts` << [precision::def::instance](precision.md#precision::def::instance), [precision::def::routine](precision.md#precision::def::routine), [schedule::def::slots](schedule.md#schedule::def::slots), [schedule::def::profile](schedule.md#schedule::def::profile), [schedule::def::transfer](schedule.md#schedule::def::transfer)

**Lemma (All transfers at one depth).**
At a fixed depth with parent size $u>2$ and child size $v$, the normalized transfers satisfy

$$
\sum_{\text{parents at this depth}}\ \sum_{s\ge1} S_s=O(\Lambda M^3/v^2).
$$

**Proof.**
Use the comparison profile from [accuracy](precision.md#precision::prop::accuracy). Every group cut is a multiple of $h=v/2$ in the original slots. A child starts at a group boundary of its parent, the new group length divides the old one, and [phases](schedule.md#schedule::def::phases) keeps slot indices when trimming. Thus at most $M/h$ physical positions occur.

At a boundary within an active interval the local prefix decrease equals the global decrease at that position. The entries outside the interval are unchanged and the padding is fixed. All other local cuts have zero transfer. At each physical position the global prefix is nonincreasing and can lose at most $O(M^2\Lambda)$ throughout, by the initial log range in [instance](precision.md#precision::def::instance). Calls at the same depth can be processed in disjoint time intervals. Dividing by $h$ as in [transfer](schedule.md#schedule::def::transfer) gives

$$
\frac{1}{h}\cdot\frac{M}{h}\cdot O(M^2\Lambda)
=O(\Lambda M^3/v^2).\qquad\blacksquare
$$

---

<a id="reduction::lem::budgets"></a>`lem::budgets` << [precision::def::instance](precision.md#precision::def::instance), [precision::def::routine](precision.md#precision::def::routine), [schedule::def::slots](schedule.md#schedule::def::slots), [schedule::def::phases](schedule.md#schedule::def::phases), [schedule::def::transfer](schedule.md#schedule::def::transfer)

**Lemma (Sum of bit budgets).**
At depth $j$ let $u$ be the slot count, $N_j$ the number of nontrivial calls and $B_j$ the sum of their budgets $b$. Let $Q_j$ be the largest branching parameter $q$ through depth $j$, using one at the leaves. There is an absolute constant $C$ for which

$$
B_j\le\frac{\Lambda M^3}{u^2}(C\ell)^{j+2}Q_j.
$$

**Proof.**
At the root $B_0=O(M\Lambda)$. By [accuracy](precision.md#precision::prop::accuracy) and [order](schedule.md#schedule::thm::order), all trimming and delay estimates hold. Each parent's phases $0$ through $q+2$ have $O(q^2)$ children in total, each costing at most twice the parent budget in precision. For a later phase $z$ set $s=z-(q+2)$. The preceding $q+2$ phases start at $s$. By [delay](schedule.md#schedule::lem::delay) the drop at entry to phase $z$ is at most $8S_s+10q\delta_v$. By [trim](schedule.md#schedule::lem::trim) and the two-unit error on each estimate, a child of this phase has

$$
 b\le 8S_s+10q\delta_v+2\delta_v+v+\ell+38.
$$

Each earlier phase is used once per parent and at most $q/2$ children share this charge. By [cuts](#reduction::lem::cuts) there is an absolute $C_0$ such that

$$
B_{j+1}\le C_0\left(q^2 B_j+
       q\Lambda M^3/v^2+(\ell+v+q\delta_v)N_{j+1}\right).
$$

Write $F_j=B_j u^2/(\Lambda M^3)$. Using $v=2u/q$ and [count](schedule.md#schedule::lem::count) gives

$$
F_{j+1}\le4C_0 F_j+C_0 q+
 C_0(2^{13}\ell)^{j+1}\frac{\ell+v+q\delta_v}{\Lambda v}.
$$

The last fraction is at most $\ell+1+q$ since $\delta_v\le v\Lambda$. With $F_0=O(1)$, induction gives $F_j\le(C\ell)^{j+2}Q_j$ by taking $C$ sufficiently large compared with $C_0$ and $2^{13}$. $\blacksquare$

---

<a id="reduction::prop::sum"></a>`prop::sum` << [precision::def::instance](precision.md#precision::def::instance), [precision::def::routine](precision.md#precision::def::routine), [schedule::def::slots](schedule.md#schedule::def::slots), [model::def::costs](model.md#model::def::costs)

**Proposition (Cost through the last multiplication).**
For either matrix budget, computing the exact transformed integer basis costs $\widetilde O(M\mathcal M(M))$ bit operations.

**Proof.**
Set $t_j=\log(M/u)$ at depth $j$. By [node](precision.md#precision::cor::node) and [budgets](#reduction::lem::budgets), the cost at that depth is at most

$$
\begin{aligned}
\widetilde O\left(Q_j^2\mathcal M(u)B_j\right)
&\subseteq\widetilde O\left(
\Lambda M\mathcal M(M)\, 2^{-t_j/4}(C\ell)^{j+2}Q_j^3\right).
\end{aligned}
$$

Here $\mathcal M(u)/\mathcal M(M)\le(u/M)^{9/4}$ by [costs](model.md#model::def::costs). The explicit matrix overhead occurs only once in this comparison.

By [slots](schedule.md#schedule::def::slots) we have $Q_j\le2^{2+L+t_j/64}$. For $j\ge1$, even allowing a shortened last split, the first $j-1$ increments give

$$
t_j\ge64L\big((1+1/64)^{j-1}-1\big).
$$

Since $\log(C\ell)=O(L)$, this implies $(j+2)\log(C\ell)\le t_j/8+O(\log(2\ell))$. Indeed the exponential in $j$ dominates any fixed multiple of $j+2$ beyond an absolute index, and the finitely many initial indices fit the additive term. Consequently

$$
(C\ell)^{j+2}Q_j^3\le\ell^{O(1)}2^{11t_j/64}.
$$

The net geometric exponent is $-5t_j/64$ and the $t_j$ are increasing integers. Sum over depths and use $\Lambda=\log^{O(1)}(2r)$ from [count](schedule.md#schedule::lem::count). The initial size reduction and final exact composition and multiplication use $O(M\Lambda)$-bit entries by [accuracy](precision.md#precision::prop::accuracy). They fit the same bound. $\blacksquare$

---

<a id="reduction::thm::retention"></a>`thm::retention` << [precision::def::instance](precision.md#precision::def::instance), [precision::def::routine](precision.md#precision::def::routine), [schedule::def::slots](schedule.md#schedule::def::slots), [model::def::costs](model.md#model::def::costs)

**Theorem (Integral retention).**
Keep the transformed rows whose Euclidean norm is at most $R=2^{12\Lambda r}$. Their integer span contains every integer combination of the input rows of norm at most $3r^2$. The work including the exact norm tests is $\widetilde O(r\mathcal M(r))$ bits.

**Proof.**
All row changes are unimodular. By [order](schedule.md#schedule::thm::order), [accuracy](precision.md#precision::prop::accuracy) and [count](schedule.md#schedule::lem::count), the final true profile satisfies

$$
x_i-x_j\le M\Lambda+1\quad(i\le j).
$$

For a nonzero vector of norm at most $3r^2$ let $j$ be the last nonzero coefficient in the final integer basis. Projection off the first $j-1$ rows gives $\|b_j^*\|\le3r^2$. The final model, with its scale removed, is size-reduced and has error $\eta<M^{-160}$. Compare first its row lengths and then its orthogonal lengths with the true ones by [invariance](precision.md#precision::lem::invariance). For each $i\le j$ this gives

$$
\|b_i\|^2\le2^{2\eta}\sum_{l\le i}\|b_l^*\|^2
\le 2^{2\eta}m\,2^{M\Lambda+1}(3r^2)^2\le R^2,
$$

using $m\le3r$, $M<6r$ and $r\ge2$. Thus all rows used by the vector survive. The zero vector is automatic. The exact tests cost $\widetilde O(r^3)$ by [arithmetic](model.md#model::prop::arithmetic) at the root bit length. Now apply [sum](#reduction::prop::sum) and $\mathcal M(M)=O(\mathcal M(r))$. $\blacksquare$
