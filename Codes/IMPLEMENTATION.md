# How Prism factors an integer polynomial

[English](#english) · [中文](#中文)

## English

The [C++20 library](Prism/README.md#english) uses FLINT 3.6.0 arithmetic. The timing client passes the input polynomial and options to the library. The input family, generator parameters and any expected answers stay outside the library. See the [experimental report](../Report/REPORT.md#english).

### One call

Prism calls FLINT’s `fmpz_poly_factor` directly for inputs of degree at most three, for some [small components](Prism/core/large/peel.hpp) and for the auxiliary polynomial in the [radical sum test](Prism/core/large/structure.cpp). For a candidate of degree $2^k$, this last polynomial has degree $k$. All these calls are timed as part of Prism.

[prism::factor](Prism/include/prism.hpp) calls [factor_large](Prism/core/large/api.cpp) with a seed, lifting limit and optional time budget. Only `Status::Ok` returns a factorization. The wrapper clears the result on other return statuses. The time budget is cooperative, with checks between steps.

| Stage | Decision | Code |
|---|---|---|
| Preprocessing | Can structure lower the degree or certify irreducibility? Are factors repeated? | [Dispatcher](Prism/core/generated/largeinterface.cpp), [shifts](Prism/core/large/center.hpp), [radical sums](Prism/core/large/structure.cpp) |
| Modular factorization | Does the reduction preserve degree and squarefreeness? How many local factors remain? | [Finite fields](Prism/core/large/finite.cpp), [degree filters](Prism/core/large/degree.hpp), [prime choice](Prism/core/large/kernel.cpp) |
| Trial division and Hensel lifting | How much precision is needed? Can the current lift be reused? | [Small factors](Prism/core/large/peel.hpp), [lifting](Prism/core/large/widelift.cpp), [digits](Prism/core/large/digits.cpp) |
| Recombination | Which local factors belong together? | [Main loop](Prism/core/large/kernel.cpp), [reflection](Prism/core/large/reflection.hpp), [reduction](Prism/core/large/fastrows.cpp) |
| Verification | Are different true blocks separated? Do the restored factors multiply back exactly? | [Grouping](Prism/core/large/kernel.cpp), [projection](Prism/core/src/projection.cpp), [rows](Prism/core/src/rows.cpp) |

An irreducible reduction of unchanged degree can end a call early. With many local factors, Prism may try another prime or intersect the possible factor degrees from several reductions. A lift computed during an unsuccessful small-factor search can sometimes supply the first column. Reuse requires the same component, prime and leaf numbering.

### Large inputs with many local factors

For a monic input of degree 512 through 4,096, the [prime search](Prism/core/large/multi.hpp) can rank candidates by the cost of computing $X^p$ modulo the input. A candidate must preserve the degree, give a nonzero constant term and yield a squarefree reduction. The single-threaded default takes the first admissible candidate in this search. With [parallelism enabled](Prism/README.md#threads-per-factorization), Prism can process two admissible primes concurrently. It chooses the image with fewer local factors, breaking ties by search order. The other image remains available for a verified quotient. [Distinct-degree factorization](Prism/core/large/shrink.hpp) reduces the working modulus as it removes factors.

For a monic component of degree at least 384 with at least 48 local factors and no multiplicity list, the [word-size lift](Prism/core/large/shrink.hpp) balances groups by degree. It lifts their products, then refines each group at the same precision and restores the original indices. After exact division, [the quotient step](Prism/core/large/peel.hpp) can try another prime to reduce the number of remaining factors. Lifts are reused only at the same prime. A [product tree](Prism/core/src/projection.cpp) can speed up the final exact check.

### Relation to the paper

Each rational irreducible factor corresponds to a block of local factors. The logarithmic derivative of their product is a sum. Applying the same linear functional to each summand gives a column that constrains the possible blocks. Prism uses this idea from [Algorithm 1](../Paper/algorithms/01-single.tex). It can try traces and power sums before a dense random projection, then use a meet-in-the-middle search or lattice reduction.

Floating-point arithmetic can guide the row operations. Integer checks certify the grouping. To distinguish every pair of true blocks, it suffices to cover the indicators of all but at most one block. For example, at most one block contains more than half of the local factors. A subset search can also fix one index and look only for blocks that omit it. The resulting partition may be finer than the true one. Checking the modular factors and the exact product excludes an incorrect refinement. A successful division alone still leaves the factors to be split further.

[Algorithm 2](../Paper/algorithms/02-double.tex) selects pivots, assigns different lifting precisions and computes a second projection by transposition. The benchmarked library does not implement this step or the full-precision Storjohann reduction. Processing digits in batches, taking several power sums and reusing lifts do not implement Algorithm 2.

### Reading the counters

`Statistics::r` is the largest initial local factor count recorded during preprocessing, and `p` is the corresponding prime. A change of prime can lower the count before recombination. `lifts`, `trials` and `lll` count lifts, projection trials and lattice reductions. The count includes trace and power sum trials but omits the trace filter used when searching for small factors. It does not distinguish dense random projections. With `same_front` enabled, Prism retains FLINT's three-prime preprocessing and disables several early tests. This option also changes when the [kernel](Prism/core/large/kernel.cpp) tries to recover small factors and when it first uses a power sum. The comparison in Section 9 measures the two configurations as a whole.

The [benchmark directory](Benchmarks/REPRODUCING.md) contains the timing client, generators, statistical checks and plotting code. The library builds without those files.

## 中文

**Prism 如何分解一元整系数多项式**

[Prism](Prism/README.md#中文) 采用 FLINT 3.6.0 的整数、多项式、模运算与部分分解例程，公开接口是 C++20。程序根据输入和随机种子选取计算步骤，不接收测试组名、生成器参数或预期分解。命令行与计时程序都在库外。完整实验见[报告](../Report/REPORT.md#中文)。

### 一次调用

对次数不超过三的输入、部分[低次分量](Prism/core/large/peel.hpp)和[根式和判据](Prism/core/large/structure.cpp)的辅助多项式，Prism 直接调用 FLINT 的 `fmpz_poly_factor`。根式和候选的次数为 $2^k$ 时，辅助多项式的次数为 $k$。这些调用全部计入 Prism 的用时。

[prism::factor](Prism/include/prism.hpp) 接受 FLINT 多项式，用 [factor_large](Prism/core/large/api.cpp) 建立本次调用的策略、随机种子、精度与时间限制。调用者可以用 `prism::Factors` 管理输出的寿命，也可以传入已初始化的 FLINT 分解容器。只有 `Status::Ok` 表示成功。零多项式有单独状态。达到位长或时间限制会清空结果。计时限制只在步骤之间检查。

| 阶段 | 决定计算量的因素 | 对应代码 |
|---|---|---|
| 结构与内容 | 能否先降次，能否提前证明不可约，是否需要处理重数 | [quick 与 sp_hook](Prism/core/generated/largeinterface.cpp) · [平移后降次](Prism/core/large/center.hpp) · [根式和判据](Prism/core/large/structure.cpp) |
| 模分解与选素数 | 模像是否保持次数且无平方，局部因子个数及其次数分布 | [模分解](Prism/core/large/finite.cpp) · [次数约束](Prism/core/large/degree.hpp) · [choose](Prism/core/large/kernel.cpp) |
| 试除与 Hensel 提升 | 当前约束所需位数，已有提升能否复用 | [小因子](Prism/core/large/peel.hpp) · [双字与多字](Prism/core/large/widelift.cpp) · [分段运算](Prism/core/large/digits.cpp) |
| 投影与重组 | 局部因子能否按迹、幂和或稠密随机投影分组 | [主流程](Prism/core/large/kernel.cpp) · [反射](Prism/core/large/reflection.hpp) · [约化](Prism/core/large/fastrows.cpp) |
| 精确核验 | 分组是否保证区分不同真因子，重建能否精确通过 | [verify 和 classes](Prism/core/large/kernel.cpp) · [单投影](Prism/core/src/projection.cpp) |

这些阶段可以提前结束或递归调用。一般输入先处理内容、低次和重数。模像已不可约时可以直接返回。若局部因子很多，程序可补选素数，或把几个不同模像允许的因子次数取交集。若试探小因子时已有适合的提升，首列可以复用它。换素数、变换分量或更改叶子编号后必须重新检查。

### 高次输入与大量局部因子

对 512 至 4,096 次首一多项式，[选素数程序](Prism/core/large/multi.hpp)可按计算 $X^p$ 模输入多项式的代价排列候选素数。模像须保持次数、常数项非零且无重因子。默认单线程配置取此轮搜索中首个合格的素数。[开启并行](Prism/README.md#单次分解的线程数)后，Prism 可同时处理两个合格素数，选局部因子较少的模像，平手时按原搜索顺序选择。另一模像可供精确除法得到的商多项式复用。[按次数分解](Prism/core/large/shrink.hpp)时，每次移去已分出的因子，后续模运算只处理剩余部分。

当首一分量的次数至少为 384、局部因子至少有 48 个且不带重数表时，[单字提升](Prism/core/large/shrink.hpp)按次数均衡分组，先提升各组乘积，再在相同精度下分别细分，恢复原来的局部因子编号。精确除法后，[处理商多项式](Prism/core/large/peel.hpp)时可以换素数来减少剩余局部因子数。只有素数不变时才能复用提升。最终的精确乘积可用[乘积树](Prism/core/src/projection.cpp)计算。

### 哪一步来自论文

设一个有理不可约因子对应一组局部因子。乘积的对数导数等于各项对数导数之和。对每项用同一个线性泛函，便可用一列数约束哪些下标应当放在一起。这是 [Algorithm 1](../Paper/algorithms/01-single.tex) 给出的重组方法。工程版可先选便宜的投影，再按需要换用稠密随机权重。小规模分组可以分半搜索，较大规模则用投影格。

快速约化可用浮点计算选择行操作，正确性由独立的整数检查保证。只需保留除至多一个真块外所有真块的指示向量。任意两个真块至少有一个被覆盖，所以来自不同真块的列必然不同。例如，覆盖大小不超过局部因子数一半的块就够了。分半搜索也可固定一个下标，只枚举不含它的候选。如果这些组各自重建出整数因子且精确乘回，就排除了误拆。只有整除证据时，分出的部分还要继续分解。试验没有给出足够证据时，可以更换投影或提高精度。

[Algorithm 2](../Paper/algorithms/02-double.tex) 为改善理论位复杂度，在选取主元后给不同局部因子分配不同的提升精度，再转置计算第二投影。Prism 没有实现这一步。把一条长投影分段、先后使用多个幂和、重用已有的提升，都不等同于 Algorithm 2。完整精度的 Storjohann 约化也没有进入计时。相应的理论界适用于论文所列的原型。

### 读一次实测

`Statistics::p`、`r` 记录前处理中的最大初始局部因子数以及相应素数。重组前可以更换素数。`lifts`、`trials`、`lll` 分别记录提升、投影试验和格约化。试验计数包括迹与幂和试验，但不含小因子初筛时的迹检验。无法由此单独统计稠密随机投影的使用次数。启用 `same_front` 后使用 FLINT 三素数前处理，并关闭若干额外判据。该选项还会改变[重组程序](Prism/core/large/kernel.cpp)尝试恢复小因子和首次采用幂和投影的条件。第 9 节比较的是两套完整配置。

### 复核

[独立 C++20 库](Prism/README.md#中文)可单独复制和安装。库本身不需要实验数据、绘图程序或论文源码。[基准目录](Benchmarks/REPRODUCING.md)保留计时客户端、输入生成器、逐例核验脚本和论文绘图代码。
