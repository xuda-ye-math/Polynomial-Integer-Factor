---
namespace: schedule
imports: []
---

# Alternating intervals and a delayed bound on the drop

A list of real numbers represents the logarithms of squared orthogonal lengths. We analyze the order of the entries under adjacent operations. This argument also controls how much precision smaller intervals require. All logarithms are binary.

---

<a id="schedule::def::slots"></a>`def::slots`

**Definition (Slots and scales).**
For $r\ge2$ let $M=2^{\lceil\log(3r)\rceil}$ and $\ell=\log M$. A call has $u$ consecutive slots, of which a contiguous interval is active. At the root $u=M$. Stop the size recursion at $u=2$. For $u>2$ set

$$
\begin{aligned}
t&=\log(M/u),\qquad L=\lceil\log(2\ell)\rceil,\\
a&=\min\{\log u-1,L+\lceil t/64\rceil\},\\
q&=2^{1+a},\qquad h=u/q,\qquad v=2h.
\end{aligned}
$$

Divide the slots into $q$ groups of length $h$. A child gets two consecutive groups, retaining their original indices, even if only a smaller interval is active. Define $k$ as the number of size changes from $M$ to $2$ and put

$$
\Lambda=32^k,\qquad \delta_2=1,\qquad \delta_u=16q\delta_v.
$$

The size sequence depends only on $r$.

---

<a id="schedule::def::profile"></a>`def::profile` << [def::slots](#schedule::def::slots)

**Definition (Comparison profile).**
Let $y$ be a list on the active slots. Its range is its maximum minus its minimum, with range zero for an empty list. Its drop is $\Delta(y)=\max_{i\le j}(y_i-y_j)$, set to zero on the empty list. Inside this list we allow adjacent operations of the form

$$
(a_1,a_2)\longmapsto
(1-\lambda)(a_1,a_2)+\lambda(\min(a_1,a_2),\max(a_1,a_2)),
\qquad 0\le\lambda\le1 .
$$

For a fixed $\lambda$ the map is nonexpansive in the maximum norm. The pair sum is fixed, every prefix sum is nonincreasing, and operations confined to an interval keep its entries in its initial range. In a nonempty call, for analysis only, fill unused slots at the left by the initial minimum and at the right by the initial maximum. These extra values never change. The padded drop equals the active drop.

---

<a id="schedule::def::phases"></a>`def::phases` << [def::slots](#schedule::def::slots), [def::profile](#schedule::def::profile)

**Definition (Alternating phases).**
Calls on fewer than two active slots do nothing. On two slots use an adjacent operation leaving drop at most one. In a larger call assume we can read estimates $\widehat y_i$ within two of each active value just before a phase. Use these instructions.

1. At even phases pair groups $(1,2),(3,4),\ldots$ and at odd phases pair $(2,3),(4,5),\ldots$. An unpaired group waits. In phase zero give every pair's entire active interval to its child.
2. Follow phase zero by $16\ell$ epochs of $64q^2+q+2$ phases each, continuing the alternation across epochs. In each such phase skip a pair with an empty active half. Otherwise let $\widehat A$ be the maximum estimate in the left half and $\widehat B$ the minimum in the right half. Skip if $\widehat A<\widehat B-4$.
3. On a remaining pair take the interval from the first left estimate at least $\widehat B-8$ through the last right estimate at most $\widehat A+8$. Give this interval to the child with the same $v$ slots as the untrimmed pair. The two endpoints exist by the skip test. Finish all the disjoint children before advancing to the next phase.

The epoch count uses only $\ell$. Its constant accommodates the smallest nontrivial slot counts as well.

---

<a id="schedule::lem::count"></a>`lem::count` << [def::slots](#schedule::def::slots), [def::phases](#schedule::def::phases)

**Lemma (Counts before estimating precision).**
One has $k=O(\log(2\ell))$, $\Lambda=\log^{O(1)}(2r)$ and $\delta_u\le u\Lambda$. At depth $j$ the count $N_j$ of calls on at least two active entries satisfies

$$
N_j\le (2^{13}\ell)^j(M/u)^3 .
$$

The total number of call entries, phases and two-slot operations is below $M^{30}$.

**Proof.**
Each split increments $t$ by $a$. Before the last split this increment is at least $L+t/64$. Thus $t$ grows to $\ell-1$ in $O(\log(2\ell))$ splits. Also $\delta_u/u=32\delta_v/v$ and $\delta_2/2=1/2$. A parent uses fewer than $2^{11}\ell q^2$ phases including phase zero, with at most $q/2$ children each. Substitute $q=2u/v$ and multiply the resulting bounds. This count also covers trivial invocations if they are included, since they have no children.

For the crude polynomial bound use $k\le\ell-1$ and $k\le 1+\ell/L$, so $\ell^k\le\ell\,2^\ell$. The sum of $N_j$ over the at most $\ell$ depths is at most $M^{19}$. Each call contributes fewer than $2^{11}\ell M^2+2$ events counted here, and $M\ge8$. $\blacksquare$

---

<a id="schedule::lem::trim"></a>`lem::trim` << [def::slots](#schedule::def::slots), [def::profile](#schedule::def::profile), [def::phases](#schedule::def::phases)

**Lemma (Trimming with a fixed middle cut).**
Assume every child ends with drop at most $\delta=\delta_v$. After phase zero each group has internal drop at most $\delta$. Every pair just treated, including a skipped pair in a later phase, has joint drop at most $\delta$. For a later child let $A$ be the actual active left maximum and $B$ the actual active right minimum at phase entry. The range of the interval sent to the child is at most

$$
(A-B)_++2\delta+24,\qquad x_+=\max(x,0).
$$

**Proof.**
Phase zero gives both assertions on order by the child guarantee and the fixed padding. Suppose the internal bounds hold before a later phase. If a half is empty, padding extends the bound. The numerical skip implies $A<B$.

For a trimmed pair every excluded active entry on the left is below $B$. Each later left entry is at least that excluded value minus $\delta$, and every active right entry is at least $B$. The child preserves the resulting lower bound. On the right an excluded entry exceeds $A$ and the symmetric upper bound applies. Together with the drop inside the child and the unchanged padding, these comparisons prove the joint bound. Waiting groups keep their internal bound.

The first included value is at least $B-12$ and the last is at most $A+12$. Internal order therefore places the entire active interval in $[B-12-\delta,A+12+\delta]$. $\blacksquare$

---

<a id="schedule::def::transfer"></a>`def::transfer` << [def::slots](#schedule::def::slots), [def::profile](#schedule::def::profile), [def::phases](#schedule::def::phases)

**Definition (Transfer at a group boundary).**
In phase $s\ge1$ let $T_i$ be the decrease of the padded prefix sum at the cut after group $i$. Only operations on the pair crossing that cut can contribute. Write

$$
t_i=T_i/h,\qquad t_0=t_q=0,\qquad S_s=\sum_{i=1}^{q-1}t_i .
$$

These quantities describe a single call. A boundary outside its active range has zero transfer.

---

<a id="schedule::lem::means"></a>`lem::means` << [def::slots](#schedule::def::slots), [def::profile](#schedule::def::profile), [def::phases](#schedule::def::phases), [def::transfer](#schedule::def::transfer)

**Lemma (A reference for all later group means).**
Assume the child guarantee of [trim](#schedule::lem::trim) and put $\delta=\delta_v$. For each $s\ge1$ there are nondecreasing real numbers $Z_1,\ldots,Z_q$ such that from the start of phase $s$ onward in the same call, the mean of group $i$ differs from $Z_i$ by at most $4(S_s+q\delta)$.

**Proof.**
Fix the input to phase $s$. At each boundary $i$ consider just its pair of groups. For a scheduled pair use its update. For an unscheduled pair use the identity on these input groups, since they were paired in the preceding phase. By [trim](#schedule::lem::trim) each local output has drop at most $\delta$. Let $c_i$ be its right minimum. Its left entries are at most $c_i+\delta$. For the input entries, writing $G_i$ for group $i$, this gives

$$
\sum_{j\in G_i}(y_j-c_i)_+\le T_i+2h\delta,\qquad
\sum_{j\in G_{i+1}}(c_i-y_j)_+\le T_i+h\delta .
$$

For the first inequality take the suffix of the left group from the first positive excess. Its sum falls by at most $T_i$ since the preceding prefix cannot increase. On output the excess sum on the suffix is at most $h\delta$. Discarding the negative input terms costs at most another $h\delta$ by internal order. For the second inequality take the prefix of the right group through its last positive deficit. Its sum increases by at most $T_i$, and the output has no deficit there. Internal order again costs at most $h\delta$. An absent excess or deficit gives zero.

Let $m_i$ be the input mean. In an interior group the two local updates at its boundaries, considered separately, give

$$
c_{i-1}\le m_i+t_{i-1},\qquad m_i\le c_i+t_i+\delta .
$$

Summing $c_{i-1}-c_i\le t_{i-1}+t_i+\delta$ shows that $p_i=\max_{j\le i}c_j$ satisfies $0\le p_i-c_i\le a_0=2S_s+q\delta$. Use $p_0=-\infty$ and $p_q=+\infty$. Within group $i$ take the running maximum of the input and clamp it to $[p_{i-1},p_i]$. The resulting list $z$ is globally nondecreasing. The running maximum differs from the input by at most $\delta$. At a lower clamp the excess distance beyond $a_0+\delta$ is bounded by the deficit at $c_{i-1}$, and at an upper clamp by the excess at $c_i$. Hence

$$
\sum_j (|y_j-z_j|-a_0-\delta)_+\le 2hS_s+3(q-1)h\delta .
$$

Keep this $z$ fixed. For any convex $\varphi$, sorting two entries against the ordered targets cannot increase the sum of $\varphi(y_j-z_j)$ on that pair, by monotonicity of equal-length increments. Convexity gives the same conclusion for the interpolated operation in [profile](#schedule::def::profile). Take $\varphi(x)=(|x|-a_0-\delta)_+$. The last display persists throughout the call. With $Z_i$ the mean of $z$ in group $i$, the error in each later mean is therefore at most

$$
a_0+\delta+2S_s+3(q-1)\delta\le 4(S_s+q\delta).
\qquad\blacksquare
$$

---

<a id="schedule::lem::delay"></a>`lem::delay` << [def::slots](#schedule::def::slots), [def::profile](#schedule::def::profile), [def::phases](#schedule::def::phases), [def::transfer](#schedule::def::transfer)

**Lemma (Drop after a delay).**
Under the same child guarantee, after at least $q+2$ completed phases counting phase $s\ge1$ itself, the profile at every phase boundary of this call satisfies

$$
\Delta(y)\le 8S_s+10q\delta_v .
$$

**Proof.**
Put $\delta=\delta_v$ and $b_*=4(S_s+q\delta)$. Use the fixed reference of [means](#schedule::lem::means). Denote the current maximum and minimum in group $i$ by $A_i,B_i$. Immediately after group $i$ has been the left member of a pair, its maximum is at most the right mean plus $\delta$, hence at most $Z_{i+1}+b_*+\delta$. As a right member its maximum is bounded by the larger old maximum of that pair.

Group one keeps its bound once first paired. In the next phase group two is the left member. It keeps its new bound since $Z_2\le Z_3$ and group one already has its bound. Continuing to the right and using the reflected argument for minima, after at most $q$ phases we have

$$
A_i\le Z_{i+1}+b_*+\delta\quad(i<q),\qquad
B_i\ge Z_{i-1}-b_*-\delta\quad(i>1).
$$

There is at most one initial wait at either end. These estimates persist. Groups separated by at least two positions therefore have drop at most $2b_*+2\delta$.

For adjacent groups just paired use [trim](#schedule::lem::trim). Otherwise they were paired one phase earlier. With superscript $0$ denoting the time just after that earlier pairing, use

$$
 A_i\le\max(A^0_{i-1},A^0_i),\qquad
 B_{i+1}\ge\min(B^0_{i+1},B^0_{i+2})
$$

with absent neighbors omitted. The inside comparison costs at most $\delta$. All the other comparisons span at least two positions at a time when the persistent estimates already hold. This gives $2b_*+2\delta\le8S_s+10q\delta$, including internal drops. $\blacksquare$

---

<a id="schedule::thm::order"></a>`thm::order` << [def::slots](#schedule::def::slots), [def::profile](#schedule::def::profile), [def::phases](#schedule::def::phases)

**Theorem (End of a call).**
If the initial range at the root is at most $M^{10}$, every call on $u$ slots finishes with drop at most $\delta_u$.

**Proof.**
The initial range bound passes to every subcall. Induct on slot size. The two-slot case and calls with fewer than two active entries follow from [phases](#schedule::def::phases). Otherwise [trim](#schedule::lem::trim) and [delay](#schedule::lem::delay) apply by induction.

At entry to an epoch put $D_0=\Delta(y)$. Each future value at a given slot lies between the initial suffix minimum and the initial prefix maximum at that slot. Indeed the left output of an adjacent operation can only decrease and stays at least the lesser input, while the right output can only increase and stays at most the greater input. Induction on operations proves both bounds. Thus a slot falls by at most $D_0$ relative to epoch entry. Every group cut has total decrease at most $uD_0$. Since $u=qh$, [transfer](#schedule::def::transfer) yields

$$
\sum_{s\text{ in the epoch}} S_s\le (q-1)uD_0/h\le q^2D_0.
$$

Some one of its first $64q^2$ phases has $S_s\le D_0/64$. At epoch end enough phases have elapsed for [delay](#schedule::lem::delay), giving

$$
\Delta(y)\le D_0/8+10q\delta_v\le\max(D_0/2,16q\delta_v).
$$

After $16\ell$ epochs the initial contribution is at most $M^{10}2^{-16\ell}<1$. This proves the induction. $\blacksquare$
