---
namespace: matrix
imports:
  - model.md
---

# Appendix B. The explicit cost at the matrix exponent 9/4

The arithmetic upper bound<sup>[OpenAI_upper](references.md#references::ref::OpenAI_upper)</sup> and matching lower bound<sup>[OpenAI_exact](references.md#references::ref::OpenAI_exact)</sup> identify $9/4$ as an infimum for formal arithmetic circuits. Applying this exponent to integer bit costs requires a quantitative construction.

The fixed-exponent theorem of [Pass_2026](references.md#references::ref::Pass_2026) suffices for every fixed exponent above $9/4$. Here we give a quantitative variant. We group outputs with identical supports before making their left inputs independent, interpolate on a product grid, and track the powers of the formal parameter through every composition. For a related uniform construction counting preprocessing and characteristic-zero field operations see [GBN_2026](references.md#references::ref::GBN_2026). We count integer bit operations throughout.

The notation in this module is local. In particular $r$ here counts scalar products in a finite multiplication rule. All logarithms are binary except $\ln$.

---

<a id="matrix::def::packing"></a>`def::packing`

**Definition (Products and linear maps).**
A shape $P=(I,J,K)$ specifies two lists of allowed monomials and a list of output monomials. The product $P[x,y,w]$ multiplies matrix polynomials supported on $I,J$, with coefficient sizes $x$ by $y$ and $y$ by $w$, and returns the coefficients on $K$. A scalar shape has $x=y=w=1$. For the full product $\mathcal F_{a,L}$ the three lists are univariate powers in the intervals starting at zero of lengths $a,L,a+L-1$.

Exchange roles by permuting the three supports $(I,J,K^{-1})$ and inverting the third one back, where inversion negates exponents. Matrix indices follow their incident roles. Write $\mathcal M_{a,L}=\mathcal F_{a,L}^{(23)}$ for the middle product. A tensor product uses disjoint variables, taking products of coefficient index sets and multiplying corresponding matrix dimensions.

A packing computes a list of target products via a list of source products. Two linear maps encode left and right inputs separately. A third decodes the outputs. Entries of the maps belong to $\mathbb Q[z,z^{-1}]$ with formal parameter $z$. Validity means that every decoded output is polynomial in $z$ with the target as its constant term. In a shared-left packing all products within each list have the same left input, which is copied unchanged.

---

<a id="matrix::lem::rules"></a>`lem::rules` << [def::packing](#matrix::def::packing)

**Lemma (Operations on packings).**
Tensoring two independent packings or two shared-left packings, permuting roles for independent products, deleting targets, and composing compatible maps with a suitable change of parameter preserve validity. Transposing the right and output roles also preserves the shared-left condition. Suppose each of the three outer maps has Laurent exponents in $[-P,P]$ and each inner map in $[-R,R]$. The composite can use the bound $P+(3P+1)R$.

**Proof.**
These are the packing rules of [Pass_2026](references.md#references::ref::Pass_2026). In coefficient coordinates, the entries of the decoded bilinear tensor are polynomials with the required constant terms. Tensor products multiply these polynomials and role exchanges permute their indices. In the shared-left case, fix the common input. Transposing the resulting linear map interchanges and transposes the other two maps, leaving a common left input. A target can be dropped by setting its private inputs to zero.

For composition the inner products supply the source list of the outer packing. Substitute $z^{3P+1}$ for the inner parameter. Each inner error gains at least $3P+1$ powers of $z$ before substitution of the two encoded inputs and application of the decoder. These three operations can lose at most $3P$ powers in total. Each linear map in the composite multiplies just one outer and one inner map. $\blacksquare$

---

<a id="matrix::def::parameters"></a>`def::parameters` << [def::packing](#matrix::def::packing)

**Definition (Parameters of a finite product).**
For an integer $c\ge2$ set
$$
b=\lceil\log c\rceil,\qquad s=k=c^2 b,\qquad
t=\left\lfloor\frac{s+1}{c+2}\right\rfloor,\qquad u=c^{2s}.
$$
The number of position patterns, the number of columns in one pattern, and the retained grid are given by
$$
g_0=\binom{s}{t}^{\!2},\qquad a_0=(c+1)^{2(s-t)},\qquad
p=\lfloor g_0^{1/b}\rfloor,\quad g=p^b,\quad W=g a_0,\quad q=2^b.
$$
Define the shapes
$$
T_{a,L}=(\mathcal F_{a,L}\otimes\mathcal M_{a,L})^{\otimes s},\qquad
Q_{a,L}=T_{a,L}\otimes T_{a,L}^{(12)}\otimes T_{a,L}^{(13)} .
$$
Here the order of the variables within a shape can be changed by a common permutation of supports. Put
$$
L_0=1,\qquad L_{j+1}=L_j+\left\lceil\frac{3L_j-1}{c-1}\right\rceil,\qquad
\Lambda=\lfloor W/u\rfloor^2 .
$$

---

<a id="matrix::lem::grouping"></a>`lem::grouping` << [def::packing](#matrix::def::packing), [def::parameters](#matrix::def::parameters)

**Lemma (Grouping before interpolation).**
Take $L=L_j$, $L'=L_{j+1}$ and $a\in\{L,L'\}$. There is a shared-left packing of $g$ targets of dimensions $[1,1,a_0]$, each of shape $T_{a,L}$ up to its own permutation of variables, using one $T_{a,L'}[1,1,u]$. Each map has Laurent exponents of absolute value at most $2s$. Also
$$
\frac{(c+2)^{2s}}{2^b(s+1)^2}\le W\le(c+2)^{2s}.
$$

**Proof.**
Writing $\delta=L'-L$ gives $c\delta\ge a+2L-1$. The primal packing of [Pass_2026](references.md#references::ref::Pass_2026) gives $c+1$ full products and one middle product of lengths $a,L$ using $c$ full products of lengths $a,L'$ with a common left input.
Its right encoding uses shifts, signed sums and one factor of the parameter on the extra input. Its decoder uses shifts and signed sums, dividing only the middle output by the parameter. Thus each map has exponents of absolute value at most one.

Tensor $s$ copies with $s$ copies of the dual from [rules](#matrix::lem::rules). The $u$ sources all have shape $T_{a,L'}$ after a common reorder. Of the targets retain words with exactly $t$ middle positions in the first half and $t$ full positions in the second half. Each word has $s$ full and $s$ middle positions in total.
There are $g_0$ choices of these two position sets. For each choice the $a_0$ targets have identical supports, so their independent right inputs and outputs concatenate as columns. Keep the first $g$ choices in lexicographic order and concatenate the $u$ sources as well. At this point the target shapes still use their original variable orders because the left input is shared.

The ratio of consecutive terms shows that $t$ maximizes $\binom{s}{j}(c+1)^{s-j}$. The sum over $j$ is $(c+2)^s$. Squaring the maximum and using $2^{-b}g_0\le g\le g_0$ gives the bounds. $\blacksquare$

---

<a id="matrix::lem::independent"></a>`lem::independent` << [def::packing](#matrix::def::packing), [def::parameters](#matrix::def::parameters)

**Lemma (Independent left inputs).**
For the same $a,L,L'$ as in [grouping](#matrix::lem::grouping), there is a packing of $g$ independent $T_{a,L}[1,1,W]$ products using at most $qg$ products $T_{a,L'}[1,1,u]$. For $T=b(p-1)$ each map has Laurent exponents of absolute value at most $2s(T+1)+2T$.

**Proof.**
Index the retained shapes $F_i$ by $i\in\{0,\ldots,p-1\}^b$. Give target $i$ its own left input $A_i$ and split its right input into $g$ blocks $B_{i,j}$ of $a_0$ columns indexed by the same grid. With interpolation variables $X=(X_1,\dots,X_b)$ form polynomials of degree at most $p-1$ per variable satisfying
$$
A(i)=A_i,\qquad B'_i(i+zj)=B_{i,j}.
$$
For the univariate Lagrange basis $\ell_j$ at $0,\ldots,p-1$ take
$$
B'_i(X)=\sum_j B_{i,j}\prod_{\nu=1}^b
\ell_{j_\nu}\left((X_\nu-i_\nu)/z\right).
$$
Its Laurent exponents are in $[-T,0]$. The coefficients of $A$ are independent of $z$. All left supports coincide, and interpolation preserves the prescribed right supports separately.

At each point of $\{0,\ldots,2p-2\}^b$ apply [grouping](#matrix::lem::grouping) to these inputs with formal parameter $z^{T+1}$. Each error is linear in the whole list of right inputs, so after substitution it belongs to $z\mathbb Q[z]$ coefficientwise. Interpolating in $X$ gives
$$
F_i(A(X),B'_i(X))+zR_i(X,z)
$$
with polynomial $R_i$, since the first term has degree at most $2p-2$ per interpolation variable. This term may have negative powers of $z$ before evaluation. At $X=i+zj$ it becomes $F_i(A(i+zj),B_{i,j})$, a polynomial with the required constant term. Concatenate the blocks and now apply the individual permutations to give all targets the canonical shape.

There are $(2p-1)^b\le qg$ points. The parameter substitution costs at most $2s(T+1)$ in the absolute exponent bound. The right interpolation adds at most $T$ to an encoder bound and the last evaluation at most $2T$ to the decoder bound. $\blacksquare$

---

<a id="matrix::lem::rounds"></a>`lem::rounds` << [def::packing](#matrix::def::packing), [def::parameters](#matrix::def::parameters)

**Lemma (Finite matrix product).**
For $\Lambda>1$ define
$$
v=W^2\Lambda^k,\qquad E=q^{6k}g^3 W^6(2L_k-1)^{6s},\qquad
R=12s\big(b(p-1)+1\big),\qquad D=(3R+1)^{2k}.
$$
There is a packing of one $v$-by-$v$ matrix product using $E$ scalar products. The decoded polynomial has degree at most $D-1$.

**Proof.**
Apply [independent](#matrix::lem::independent) and tensor with its two exchanges $(12)$ and $(13)$. The three matrix dimensions acquire one factor $W$ each on the target side and $u$ each on the source side. Tensor with the identity on an ordinary matrix product of side $y$. This gives $g^3$ copies of $Q_{a,L}$ at side $Wy$ using $q^3g^3$ copies of $Q_{a,L'}$ at side $uy$, padding with unused sources. Each map now has absolute exponent bound $R$ by the sum of the three bounds.
The six role permutations of $\mathcal F_{a,L}$ occur equally often in $Q_{a,L}$. Exchanging $a,L$ just permutes the factors, as in [Pass_2026](references.md#references::ref::Pass_2026).

For round $j$ put $x=\Lambda^{k-j-1}$, $L=L_j$, $L'=L_{j+1}$. First take $a=L$, $y=W\Lambda x$. Reorder the resulting $Q_{L,L'}$ to $Q_{L',L}$.
Then take $a=L'$, $y=u\Lambda x$ in each of the $q^3$ new batches. The final side $u^2\Lambda x$ is at most $W^2 x$. Pad it to this last size. Thus a batch at side $W^2\Lambda x$ becomes $q^6$ batches at side $W^2 x$.

Initially $Q_{1,1}$ is ordinary multiplication. Keep one target and set the unused inputs to zero. At the end there are $q^{6k}g^3$ products of side $W^2$. For each triple of matrix indices, each univariate full product of lengths $L_k,L_k$ takes $2L_k-1$ scalar products by interpolation. Permuting roles preserves that count by [rules](#matrix::lem::rules). Tensor over all $6s$ factors. This proves the bound $E$.

At each of the $2k$ half rounds compose by [rules](#matrix::lem::rules). Starting with $P_0=0$, take
$$
P_{i+1}=P_i+(3P_i+1)R,\qquad 3P_{2k}+1=(3R+1)^{2k}.
$$
The final univariate interpolation uses rational constants, so it introduces no parameter powers. One coefficient in a bilinear tensor uses two encoders and one decoder, hence has degree at most $3P_{2k}$ and no pole after summation. $\blacksquare$

---

<a id="matrix::lem::growth"></a>`lem::growth` << [def::parameters](#matrix::def::parameters)

**Lemma (Uniform growth estimates).**
For all sufficiently large $c$ the construction of [rounds](#matrix::lem::rounds) has $\Lambda>1$. With $r=\max(E,v^2)$ it satisfies
$$
\log v\sim\frac{8}{\ln 2}c^3b^2,\qquad D\le v,\qquad
\log r\le\left(\frac94+\frac{9}{2c}\right)\log v .
$$

**Proof.**
From [grouping](#matrix::lem::grouping) and $s=k=c^2 b$,
$$
\begin{aligned}
\log W&=(2+o(1))c^2b^2,\\
\log\Lambda&=4s\log(1+2/c)-e,\qquad
0\le e\le 2b+4\log(s+1)+2=(10+o(1))b .
\end{aligned}
$$
Indeed $W/u$ tends to infinity before taking the floor. These estimates give the claimed equivalent for $\log v$. Also $\log g\le 2t\log s=O(cb^2)$ and $\log p\le 2t\log s/b\le(4+o(1))cb$. Thus
$$
\log D=2k\log(3R+1)\le (8+o(1))c^3b^2<\log v
$$
eventually.

For $\rho=1+3/(c-1)$, the recurrence $L_{j+1}\le\rho L_j+1$ gives $L_k\le c\rho^k$. Subtract the logarithms in [rounds](#matrix::lem::rounds) to obtain
$$
\begin{aligned}
\log E-\tfrac94\log v
&\le 6kb+3\log g+\tfrac32\log W+6s\log(2c)+\tfrac94ke\\
&\quad +sk\big(6\log\rho-9\log(1+2/c)\big).
\end{aligned}
$$
The expression in parentheses is $9/(c^2\ln 2)+O(c^{-3})$ by expansion at $1/c=0$. Divide by $c^2b^2$ to get an upper limit of
$$
6+3+6+\tfrac{45}{2}+\frac{9}{\ln 2}=\frac{75}{2}+\frac{9}{\ln 2}
<\frac{9}{2}\cdot\frac{8}{\ln 2}.
$$
This proves the last inequality also after padding to $r$. $\blacksquare$

---

<a id="matrix::lem::bit_cost"></a>`lem::bit_cost` << [def::packing](#matrix::def::packing), [def::parameters](#matrix::def::parameters), [model::def::costs](model.md#model::def::costs)

**Lemma (One interpolation for a tensor power).**
Use $v,r,D$ of [growth](#matrix::lem::growth) for sufficiently large $c$. For any integer $1\le h\le v$, multiplication at side $v^h$ on $B$-bit integer entries can be implemented in
$$
v^{O(1)}+\widetilde O\left(r^h B v^{24}\right)
$$
bit operations. The first summand includes uniform generation of the linear maps and is independent of $B$.

**Proof.**
Use the $h$-fold tensor product of the rule from [rounds](#matrix::lem::rounds), padding the scalar count to $r$. Its decoded polynomial has degree at most $h(D-1)$, since the bilinear coefficients multiply. Its constant coefficient is the desired matrix product, up to index order. Put $M=h(D-1)+1\le v^2$. Evaluate at $j=1,\dots,M$ and interpolate just the constant term, with weights $(-1)^{j-1}\binom Mj$ by Lagrange interpolation. This is the tensor interpolation argument of [Pass_2026](references.md#references::ref::Pass_2026).

**Generation.** At each point form just the three maps at side $v$. The counts $(c+2)^{2s}$, $q^{6k}$, $(2L_k-1)^{6s}$, the intermediate matrix dimensions and the number of products at each step are $v^{O(1)}$ by [growth](#matrix::lem::growth) and the formula for $E$. Each input or output support of a product fits inside the product of the corresponding $6s$ intervals of lengths at most $2L_k-1$. Generate only the needed coefficients of the shifted sums in the primal decoder. Enumerate the retained position sets, sort positions to implement permutations and compute each interpolation map by the Lagrange formula. Use nodes $1,\ldots,2L_k-1$ for the full products.
Compose the maps by ordinary matrix operations, including tensor products and permutations. This takes polynomially many operations in $v$.

**Bit lengths of constants.** Here are loose bounds to make the exponent of $v$ in the online cost independent of any unspecified generation algorithm. At point $j$ the substituted powers in [rules](#matrix::lem::rules) have exponents at most $D$. With the local substitution in [independent](#matrix::lem::independent), each individual power still has absolute exponent at most $v^2$. Each elementary scalar factor is a signed unit, a power, or a factor of a Lagrange weight. A moving interpolation node uses a factor of the form
$$
\frac{x-i-j^a l}{j^a(l'-l)}
\quad\text{or}\quad
\frac{i+j^a l-x}{x'-x},
$$
where the index differences in the denominators are nonzero. All ordinary node differences have absolute value at most $2p+2L_k$. In particular every such scalar has magnitude at most $2^{v^3}$ and denominator dividing
$$
\delta_j=j^{v^2}\,(2p+2L_k)! .
$$

In an entry of a composed map, a product in its expansion uses at most $v^2$ elementary factors. Indeed a half round contributes three tensor copies, each using $2s$ primal or dual maps and $O(bp)$ interpolation factors per path. The primal shifts and successive signed sums use at most $O(c)$ operations per path. Final interpolation uses $O(sL_k)$ factors.
Thus $O(k(sc+bp+1)+sL_k)$ factors suffice, which is $v^{o(1)}$ by [growth](#matrix::lem::growth) and $L_k\le c(1+3/(c-1))^k$. The same count bounds the number of successive sums on a path, each with $v^{O(1)}$ choices. There are at most $v^{O(v^2)}$ expanded terms. These bounds apply also to intermediate maps. Expansion is only for counting. One can use reduced rational arithmetic at each composition.

Clear all three maps at all points by the least common multiple $\Delta$ of their reduced denominators. For sufficiently large $c$, the preceding estimates give
$$
\Delta\mid\prod_{j=1}^M\delta_j^{v^2}.
$$
Since $\log\delta_j=O(v^2\log v)$, this integer has $O(v^6\log v)$ bits. The magnitude and path bounds show that every cleared entry has at most $v^8$ bits for sufficiently large $v$. The construction therefore uses $v^{O(1)}$ bit operations.

**Application.** At each point apply each map one tensor coordinate at a time. Every intermediate array has length at most $r^h$, because $v^2\le r\le v^3$. A single output along a fiber uses at most $v^3$ scalar terms. The encoders and decoder together contribute the common scale $\Delta^{3h}$. After the weighted sum divide exactly by this scale.
Each linear layer adds at most $v^8+O(\log v)$ bits, and one layer of pointwise products at most doubles the bit length. The weights have $O(M)$ bits. Thus all data have $O(B+v^{10})$ bits. Reordering by indices uses sorting with $O(h\log v)$-bit keys. By [arithmetic](model.md#model::prop::arithmetic) the bit cost is at most
$$
\widetilde O\big(Mh v^3 r^h (B+v^{10})\big)
\subseteq\widetilde O\big(r^h B v^{24}\big).
$$
All logarithmic powers are absolute. $\blacksquare$

---

<a id="matrix::thm::integer_product"></a>`thm::integer_product` << [model::def::costs](model.md#model::def::costs)

**Theorem (Explicit integer matrix cost).**
For side $m\ge1$ put
$$
\Psi(m)=2^{12(\log m)^{3/4}\sqrt{\log\log(4m)}} .
$$
One deterministic algorithm multiplies two $m$-by-$m$ matrices of $B$-bit integers in
$$
\widetilde O\big(m^{9/4}\Psi(m) B\big)
$$
bit operations, including construction. The overhead satisfies [costs](model.md#model::def::costs).

**Proof.**
Put $X=\lceil\log(m+2)\rceil$, $Y=\lceil\log(X+2)\rceil$. Choose
$$
c=\max\left(2,\left\lfloor\frac12(X/Y^2)^{1/4}\right\rfloor\right).
$$
Use [parameters](#matrix::def::parameters). If $\Lambda\le1$ use ordinary multiplication immediately. Otherwise use [rounds](#matrix::lem::rounds), set $r=\max(E,v^2)$ and take the least positive $h$ with $v^h\ge m$. Use ordinary multiplication if $h>v$, $D>v$ or $r>v^3$. All choices can be made by integer comparison.

Before imposing the lower bound of two, take the largest nonnegative $c$ with $16c^4Y^2\le X$. Take the largest $p$ with $p^b\le g_0$ and find $h$ by comparing powers of $v$ with $m$. These exceptions concern bounded $m$ by [growth](#matrix::lem::growth). The finite rules are algebraically valid even below the thresholds in the growth estimates.

Write $Z=X^{3/4}\sqrt{Y}$. Then $b\sim Y/4$, $c\sim X/(2Z)$ and
$$
\log v\sim\frac{8}{\ln 2}c^3 b^2\sim\frac{Z}{16\ln 2}.
$$
Thus $v^{O(1)}=m^{o(1)}$, and $h\le X\le v$ eventually. Use zero padding and [bit_cost](#matrix::lem::bit_cost). Since $v^h\le mv$,
$$
\begin{aligned}
\log(r^h v^{24})-\tfrac94\log m
&\le\frac{9}{2c}\log m+
\left(24+\tfrac94+\frac{9}{2c}\right)\log v\\
&\le\left(9+\frac{24+9/4}{16\ln 2}+o(1)\right) Z.
\end{aligned}
$$
The first term $9$ pays for the finite packing exponent. The $24$ comes from interpolation and the bit lengths in [bit_cost](#matrix::lem::bit_cost), and $9/4$ in the numerator accounts for padding to a power of $v$. The limiting coefficient is $9+(24+9/4)/(16\ln 2)=11.3669\ldots<12$, and $Z\sim(\log m)^{3/4}\sqrt{\log\log(4m)}$. This proves the bound. The exponent in $\Psi$ is increasing and $o(\log m)$. As a function of $\log m$ it has derivative tending to zero, giving $\Psi(2m)=O(\Psi(m))$. $\blacksquare$
