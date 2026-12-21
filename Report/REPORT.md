# Prism and FLINT on integer polynomial factorization

[English](#english) · [中文](#中文)

## English

[Interactive report](index.html) · [Section 9](../Paper/sections/09-experiments.tex) · [Paired times](figures/prism-times.png) · [Speedups and slower calls](figures/prism.png) · [Report archive](../Codes/releases/Prism-report.zip) · [Raw timings](../Codes/releases/Prism-data.zip)

[Results by setting](data/installed.csv) · [Reproduction guide](../Codes/Benchmarks/REPRODUCING.md) · [Standalone C++20 library](../Codes/Prism/README.md#english)

The main experiment compared the installed Prism library with FLINT 3.6.0 on **179,424 generated inputs in 89 settings**. For default Prism the median time and the means of the slowest 5% and 1% of calls were lower in every setting. On individual inputs, Prism took longer in 120 cases.

Prism uses the single projection and exact acceptance principle of [Algorithm 1](../Paper/algorithms/01-single.tex). It looks for structure that reduces the input degree, chooses modular images and lifts only as needed. Recombination may use projection, a meet-in-the-middle search or lattice reduction. See the [implementation guide](../Codes/IMPLEMENTATION.md#english).

### Single calls to the installed library

For each setting we used fresh seeds to generate 2,016 inputs. Each input was factored once by FLINT and once by each of two Prism configurations. Both calls to `prism::factor` shared a seed derived from the input seed. The three calls ran on the same physical core. Each of the six possible orders occurred 21 times on each core per setting. There was no screening, preliminary reference factorization or time limit. After timing all three calls, we compared the complete factorizations and checked the products exactly. All 538,272 calls passed. See the [timing table](data/installed.csv) and [audit record](data/installed-check.txt).

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Prism option</th><th align="right">Settings faster on all three</th><th align="right">Median speedup</th><th align="right">Slowest 5%</th><th align="right">Slowest 1%</th><th align="right">Faster calls</th><th align="right">Slower calls</th></tr>
</thead>
<tbody>
  <tr><td align="left">Default</td><td align="right">89/89</td><td align="right">12.86×</td><td align="right">10.42×</td><td align="right">10.42×</td><td align="right">179,304</td><td align="right">120</td></tr>
  <tr><td align="left">Three primes</td><td align="right">88/89</td><td align="right">3.80×</td><td align="right">3.88×</td><td align="right">4.15×</td><td align="right">177,165</td><td align="right">2,254</td></tr>
</tbody>
</table>
</div>

For each setting we divided the FLINT statistic by the corresponding Prism statistic. The table gives the median of these ratios with equal weight for each setting. Each method selects its own slowest 101 and 21 calls and takes their mean. These tail means differ from the 95th and 99th percentiles.

The three-prime option tied FLINT on five inputs. It disables several early tests and can change when Prism tries to recover small factors and which projection it tries first. The timing difference therefore covers the full configurations. Default Prism had a lower median time for each [call order](data/order.csv) in each setting. The smallest median speedup occurred for repeated factors of degree 96 in total (`rep96h`). Its three ratios were 1.09, 1.12 and 1.11.

<p align="center">
  <img src="figures/families.png" alt="Time ratios by input family for both Prism configurations" width="1000" style="max-width: 100%; height: auto;">
</p>

The first nine rows group 73 settings by input family. The remaining 16 form a separate set. The last row gives the median across all 89 settings. Color represents the logarithm of the ratio. See the [family summaries](figures/families.csv).

### When Prism took longer

The 120 slower default calls account for 0.067% of the inputs. They included 61 sparse polynomials, 30 inputs from the repeated-factor setting, 28 of degree at most 16 and one product of degree 1,024. The median excess among these 120 calls was 47.9 µs. In 117 cases the difference was below 1 ms. The largest difference was 8.76 ms.

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Case</th><th align="right"><i>d</i></th><th align="right">FLINT</th><th align="right">Prism</th><th align="right">Excess</th><th align="right">Prism / FLINT</th></tr>
</thead>
<tbody>
  <tr><td align="left">Largest excess</td><td align="right">1,024</td><td align="right">91.90 ms</td><td align="right">100.66 ms</td><td align="right">8.76 ms</td><td align="right">1.095×</td></tr>
  <tr><td align="left">Largest ratio</td><td align="right">4</td><td align="right">4.28 µs</td><td align="right">12.30 µs</td><td align="right">8.02 µs</td><td align="right">2.874×</td></tr>
  <tr><td align="left">At least 2× and 1 ms more</td><td align="right">96</td><td align="right">0.724 ms</td><td align="right">1.826 ms</td><td align="right">1.101 ms</td><td align="right">2.520×</td></tr>
</tbody>
</table>
</div>

<p align="center">
  <img src="figures/losses.png" alt="Excess time and time ratio for 120 slower default Prism calls" width="1000" style="max-width: 100%; height: auto;">
</p>

The horizontal axis is the excess wall time. The vertical axis is Prism time divided by FLINT time. Only $X^{96}-1026578531$ lies in the shaded upper right region. For the degree-1,024 product with the largest absolute excess, thread CPU times also differed by about 8.75 ms. A single call cannot separate variation in the execution path from variation in system load. See the [nanosecond measurements](data/losses.csv).

### The two configurations and special cases

After inspecting the results, we excluded seven settings involving radical sums or their products and eleven constructed to split into distinct irreducible quadratics modulo each of three small primes. These eleven use the generators `split`, `splitpair`, `splitmix` and `slope`. The last has degree 48 and decreasing coefficient widths. The remaining 71 settings contain 143,136 inputs. We recomputed the medians of the setting-level ratios on this subset. See the [summary](data/aggregate.csv) and [per-setting results](data/installed.csv).

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">71 settings</th><th align="right">Faster on all three</th><th align="right">Median speedup</th><th align="right">Slowest 5%</th><th align="right">Slowest 1%</th></tr>
</thead>
<tbody>
  <tr><td align="left">Default</td><td align="right">71/71</td><td align="right">10.73×</td><td align="right">9.24×</td><td align="right">8.96×</td></tr>
  <tr><td align="left">Three primes</td><td align="right">70/71</td><td align="right">3.72×</td><td align="right">3.24×</td><td align="right">3.14×</td></tr>
</tbody>
</table>
</div>

With three-prime preprocessing, dense quartics had the same median time of 4.07 µs for Prism and FLINT. In 14 of the 89 settings the default library recorded no projection trials. The counter includes trace and power sum trials as well as dense projections. It omits the trace filter used in the preliminary search for small factors. It cannot tell us what fraction of calls used random weights.

On shifted Swinnerton–Dyer polynomials of degree 256, the default library used a test for radical sums. It called FLINT to factor a degree-eight auxiliary polynomial, checked independence of the square classes and reconstructed the conjugate polynomial. The median time of 0.738 ms includes the auxiliary factorization. With three-prime preprocessing each of the 2,016 calls recorded one trial and two lattice reductions. The median time was 28.91 ms, compared with 792.43 ms for FLINT. The three ratios with that option were 27.41, 30.92 and 31.71. Several parts of the implementation change together.

### Settings with the longest FLINT times

The table lists the seven settings with the largest FLINT median times. Times are medians in milliseconds and $H$ is the median coefficient length. The two speedup columns use default Prism. The last column divides the mean of the slowest 1% of FLINT calls by the corresponding Prism mean.

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Input</th><th align="right"><i>d</i></th><th align="right"><i>H</i></th><th align="right">FLINT</th><th align="right">Three primes</th><th align="right">Default</th><th align="right">Median speedup</th><th align="right">Slowest 1% speedup</th></tr>
</thead>
<tbody>
  <tr><td align="left">Shifted radical sum</td><td align="right">256</td><td align="right">1,130</td><td align="right">792.43</td><td align="right">28.91</td><td align="right">0.738</td><td align="right">1,074.4×</td><td align="right">1,167.5×</td></tr>
  <tr><td align="left">Product of two radical-sum polynomials</td><td align="right">256</td><td align="right">1,114</td><td align="right">671.22</td><td align="right">12.75</td><td align="right">10.55</td><td align="right">63.64×</td><td align="right">37.24×</td></tr>
  <tr><td align="left">Product of 32 polynomials</td><td align="right">1,024</td><td align="right">560</td><td align="right">529.08</td><td align="right">79.71</td><td align="right">33.79</td><td align="right">15.66×</td><td align="right">10.26×</td></tr>
  <tr><td align="left">Product of 128 quadratics</td><td align="right">256</td><td align="right">1,993</td><td align="right">462.85</td><td align="right">22.70</td><td align="right">5.072</td><td align="right">91.26×</td><td align="right">161.30×</td></tr>
  <tr><td align="left">Dense monic</td><td align="right">2,048</td><td align="right">33</td><td align="right">365.41</td><td align="right">204.15</td><td align="right">11.87</td><td align="right">30.78×</td><td align="right">17.55×</td></tr>
  <tr><td align="left">Prescribed modular factors</td><td align="right">192</td><td align="right">45</td><td align="right">295.97</td><td align="right">90.23</td><td align="right">1.953</td><td align="right">151.56×</td><td align="right">95.18×</td></tr>
  <tr><td align="left">Product of 32 polynomials</td><td align="right">512</td><td align="right">544</td><td align="right">223.72</td><td align="right">24.90</td><td align="right">10.80</td><td align="right">20.72×</td><td align="right">36.85×</td></tr>
</tbody>
</table>
</div>

<p align="center">
  <img src="figures/timing.png" alt="Median times for the seven settings with the largest FLINT medians" width="1000" style="max-width: 100%; height: auto;">
</p>

The effect of preprocessing varied across inputs.

- **Products of two radical-sum polynomials of total degree 256.** The median number of initial modular factors was 128. The median number of integer factors was two. With three-prime preprocessing the median speedup was 52.65×. The mean of the slowest 1% fell to 21.55 ms, compared with 33.96 ms under the default configuration.
- **Products of 128 quadratics.** Both Prism configurations recorded one lift, no trials and no lattice reductions on each input. The slowest 1% averaged about 1.06 s for FLINT and 6.58 ms for default Prism. Neither configuration needed a dense random projection in this setting.
- **Dense monic polynomials of degree 2,048.** With three-prime preprocessing the median speedup fell to 1.79×. For the degree-192 setting with prescribed modular factors it fell to 3.28×. In the latter setting every call with three-prime preprocessing used lattice reduction, while no default call did.

<p align="center">
  <img src="figures/tails.png" alt="Setting with the largest FLINT mean of the slowest 1% in each input family" width="1000" style="max-width: 100%; height: auto;">
</p>

For each family the figure selects the setting with the largest FLINT mean of the slowest 1%. Each method contributes its own 21 slowest calls. The bars show pointwise 95% paired bootstrap intervals, with no adjustment for selection or multiple comparisons. See the [selected settings](figures/selection.csv).

### Fixed FLINT inputs

We also ran the installed library on the 22 polynomials in the [FLINT 3.6.0 benchmark](https://github.com/flintlib/flint/blob/v3.6.0/src/fmpz_poly_factor/profile/p-factor_hard.c). We used these inputs during tuning and kept them separate from the main sample. Each measurement ran in a fresh single-threaded process with a 3 GiB address space limit. For 17 polynomials each library made nine calls with a 60-second limit per call. For four others each made five calls with a 120-second limit.

Prism had the lower median on each of these 21 polynomials. On the remaining input, S10, each library ran once. Prism took 5.65 ms and FLINT reached the 600-second limit. We omit the ratio for S10. Excluding S8, S9 and S10, the median ratio over the other 19 inputs was 4.25×. See the [per-input results](data/fixed.csv), [individual calls](data/fixed-calls.csv) and [audit record](data/fixed-check.txt).

The [data archive](../Codes/releases/Prism-data.zip) contains all 22 fixed inputs, their recorded factors and a product check. It also contains the generator sources and recorded timings for the main experiment. We checked the generated inputs by multiplication at run time. We did not retain their full factor lists.

### Methods and scope

The degree is $d$ and the coefficient length is $H=1+\lceil\log_2\lVert F\rVert_\infty\rceil$, where $\lVert F\rVert_\infty$ is the largest absolute coefficient. Tables show the within-setting median of $H$.

We used an AMD Ryzen 9 9950X3D and GCC 16.2.1 with `-O3 -march=native`. All methods shared the same static FLINT 3.6.0, GMP 6.3.0 and MPFR 4.2.2 libraries. The baseline called `fmpz_poly_factor` directly. Each call used one thread. The checks covered signed content, primitive factors, multiplicities and exact reconstruction.

We drew 2,000 paired bootstrap samples with replacement within each setting. The source identifiers were distinct within each setting. Each draw kept the three timings for an input together and recomputed the median and both tails. The per-setting data give pointwise 95% percentile intervals. For the three statistics together, we took the minimum of their $0.05/3$ quantiles. This nominal lower estimate exceeded one in all 89 settings for default Prism. The calculation does not adjust across settings or model dependence between consecutive calls on one core.

Prism is an engineering implementation based on Algorithm 1. Preprocessing, degree tests or early reconstruction can resolve an input. The two-projection method of Algorithm 2 and full-precision Storjohann reduction were absent from these timings. The main experiment used new seeds with generators already used in development. The results describe these distributions on this machine and give no general ordering of the two libraries.

## 中文

**Prism 与 FLINT 的整系数多项式分解性能**

[双语交互网页](index.html?lang=zh) · [论文第 9 节](../Paper/sections/09-experiments.tex) · [逐组用时](figures/prism-times.png) · [加速比与慢例](figures/prism.png) · [独立报告包](../Codes/releases/Prism-report.zip) · [原始计时包](../Codes/releases/Prism-data.zip)

[分组数据](data/installed.csv) · [复核方法](../Codes/Benchmarks/REPRODUCING.md) · [独立 C++20 库](../Codes/Prism/README.md#中文)

本报告比较当前安装版 Prism 和 FLINT 3.6.0。主实验包含 89 组、179,424 个多项式。在每组内，Prism 默认设置的中位时间、最慢 5% 和最慢 1% 的平均时间均较短。逐个输入比较，有 120 例 Prism 用时更长。

Prism 以 [Algorithm 1](../Paper/algorithms/01-single.tex) 的单投影与精确验收为基础。它先尝试识别可降次的结构，选取模像并按需提升，再用投影、分半搜索或格约化恢复分组。详见[架构与源码入口](../Codes/IMPLEMENTATION.md#中文)。[C++ 安装库](../Codes/Prism/README.md#中文)提供默认设置和保留三素数前处理的对照。

### 安装库的单次调用

使用已安装的静态库，调用 `prism::factor`。两种 Prism 设置对同一输入使用由输入种子派生的同一个随机种子。按预先选定的 89 组参数各生成 2,016 个新输入，三种方法各调用一次。三种调用在同一物理核上轮换，每个核用完六种次序，每种次序重复 21 次。计时前不生成参考分解，不预筛，不设时限。三次调用计时结束后核对完整结果并乘回。已对 538,272 次调用核验输出。详见[完整表](data/installed.csv)和[单次调用的独立审核](data/installed-check.txt)。

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">设置</th><th align="right">三项均快的组数</th><th align="right">中位加速比</th><th align="right">最慢 5%</th><th align="right">最慢 1%</th><th align="right">逐例较快</th><th align="right">逐例较慢</th></tr>
</thead>
<tbody>
  <tr><td align="left">默认设置</td><td align="right">89/89</td><td align="right">12.86×</td><td align="right">10.42×</td><td align="right">10.42×</td><td align="right">179,304</td><td align="right">120</td></tr>
  <tr><td align="left">保留三素数前处理</td><td align="right">88/89</td><td align="right">3.80×</td><td align="right">3.88×</td><td align="right">4.15×</td><td align="right">177,165</td><td align="right">2,254</td></tr>
</tbody>
</table>
</div>

每组用 FLINT 的时间统计量除以 Prism 的对应值，再对 89 组等权取中位数。每种方法单独选出组内最慢的 101 和 21 个输入，分别计算平均耗时。两者都是尾部均值，区别于第 95 和第 99 百分位数。保留三素数前处理时还有 5 例计时相同。该设置同时关闭了部分提前判据，还可能改变小因子恢复的时机和首次投影的选择。这里的时间差反映两套完整配置的差异。默认设置下，每组在[六种次序](data/order.csv)中的中位时间都短于 FLINT，组内三项的联合下限均高于 1。其中最小中位加速比出现在带重因子的 `rep96h`，三项加速比分别为 1.09、1.12、1.11。

<p align="center">
  <img src="figures/families-zh.png" alt="89 组安装库输入的分类比较" width="1000" style="max-width: 100%; height: auto;">
</p>

图中前九行对应按输入类型划分的 73 个设置，余下 16 组作为复测单列。最后一行对全部 89 个设置等权取中位数。颜色表示加速比的对数，原始数值见[分组数据](figures/families.csv)。

### 逐例落后的幅度

默认 Prism 在 179,424 个输入中有 120 个较慢，占 0.067%。其中 61 个是稀疏多项式，30 个来自重因子组，28 个次数不超过 16，余下一个是 1,024 次的多项式乘积。对这 120 例，额外用时的中位数为 47.9 微秒。117 例额外耗时低于 1 毫秒。没有观察到以秒计的额外耗时。

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">观察角度</th><th align="right"><i>d</i></th><th align="right">FLINT</th><th align="right">Prism</th><th align="right">额外耗时</th><th align="right">Prism / FLINT</th></tr>
</thead>
<tbody>
  <tr><td align="left">绝对差最大</td><td align="right">1,024</td><td align="right">91.90 ms</td><td align="right">100.66 ms</td><td align="right">8.76 ms</td><td align="right">1.095×</td></tr>
  <tr><td align="left">相对差最大</td><td align="right">4</td><td align="right">4.28 µs</td><td align="right">12.30 µs</td><td align="right">8.02 µs</td><td align="right">2.874×</td></tr>
  <tr><td align="left">同时达到两倍和多用 1 ms</td><td align="right">96</td><td align="right">0.724 ms</td><td align="right">1.826 ms</td><td align="right">1.101 ms</td><td align="right">2.520×</td></tr>
</tbody>
</table>
</div>

<p align="center">
  <img src="figures/losses-zh.png" alt="默认 Prism 较慢的 120 例的额外耗时和耗时比" width="1000" style="max-width: 100%; height: auto;">
</p>

图中横轴是 Prism 多用的时间，纵轴取 Prism 用时除以 FLINT 用时。只有 $X^{96}-1026578531$ 落在右上角的阴影区。最大绝对差出现在 1,024 次的乘积上，线程 CPU 用时同样相差约 8.75 ms。单次计时无法将执行路径和系统波动的影响分开。所有逐例差值见[纳秒计时表](data/losses.csv)。

### 两套配置与专门判据

我们在查看数据后做了一次敏感性分析。剔除根式和及其乘积的 7 组，以及在三个小素数下均预设为互异不可约二次因子乘积的 11 组。后者使用 `split`、`splitpair`、`splitmix`、`slope` 四种生成器，其中 `slope` 是一组系数位长递减的 48 次多项式。剩余 71 组共 143,136 个输入。三项加速比仍在每组内单独计算，随后取组间中位数。详见[汇总](data/aggregate.csv)和[逐组记录](data/installed.csv)。

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">71 组设置</th><th align="right">三项均快</th><th align="right">中位加速比</th><th align="right">最慢 5%</th><th align="right">最慢 1%</th></tr>
</thead>
<tbody>
  <tr><td align="left">默认设置</td><td align="right">71/71</td><td align="right">10.73×</td><td align="right">9.24×</td><td align="right">8.96×</td></tr>
  <tr><td align="left">保留三素数前处理</td><td align="right">70/71</td><td align="right">3.72×</td><td align="right">3.24×</td><td align="right">3.14×</td></tr>
</tbody>
</table>
</div>

保留三素数前处理时，稠密四次多项式的中位时间与 FLINT 相同，均为 4.07 微秒。默认设置在 14 组中完全没有记录到投影试验。试验计数包括迹、幂和及稠密投影，不含小因子初筛时的迹检验。它不能单独统计采用随机权重的比例。

以平移后的 256 次 Swinnerton–Dyer 多项式为例，默认配置用根式和判据。Prism 调用 FLINT 分解一个八次辅助多项式，再检验平方类的独立性，并用共轭根重建多项式。中位时间 0.738 ms 包括这次辅助分解。保留三素数前处理时，2,016 次调用均记录了一次试验和两次格约化，中位时间为 28.91 ms，同轮 FLINT 为 792.43 ms。后一个设置的三项加速比为 27.41、30.92 和 31.71 倍。这个比较说明保留三素数前处理时仍有收益，无法将完整收益归给某一步。

### FLINT 耗时最长的输入

在 89 组安装库试验中，按 FLINT 中位时间从高到低取前七组。每种方法的时间单位都是毫秒。$H$ 取组内中位数。三素数列是 Prism 保留 FLINT 三素数前处理时的中位时间。末列用 FLINT 最慢 1% 的平均时间除以默认 Prism 最慢 1% 的平均时间。

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">输入</th><th align="right"><i>d</i></th><th align="right"><i>H</i></th><th align="right">FLINT</th><th align="right">三素数</th><th align="right">默认</th><th align="right">中位加速比</th><th align="right">最慢 1% 加速比</th></tr>
</thead>
<tbody>
  <tr><td align="left">平移根式和</td><td align="right">256</td><td align="right">1,130</td><td align="right">792.43</td><td align="right">28.91</td><td align="right">0.738</td><td align="right">1,074.4×</td><td align="right">1,167.5×</td></tr>
  <tr><td align="left">两个根式和多项式的积</td><td align="right">256</td><td align="right">1,114</td><td align="right">671.22</td><td align="right">12.75</td><td align="right">10.55</td><td align="right">63.64×</td><td align="right">37.24×</td></tr>
  <tr><td align="left">32 个多项式的积</td><td align="right">1,024</td><td align="right">560</td><td align="right">529.08</td><td align="right">79.71</td><td align="right">33.79</td><td align="right">15.66×</td><td align="right">10.26×</td></tr>
  <tr><td align="left">128 个二次因子的积</td><td align="right">256</td><td align="right">1,993</td><td align="right">462.85</td><td align="right">22.70</td><td align="right">5.072</td><td align="right">91.26×</td><td align="right">161.30×</td></tr>
  <tr><td align="left">稠密首一</td><td align="right">2,048</td><td align="right">33</td><td align="right">365.41</td><td align="right">204.15</td><td align="right">11.87</td><td align="right">30.78×</td><td align="right">17.55×</td></tr>
  <tr><td align="left">指定模分解</td><td align="right">192</td><td align="right">45</td><td align="right">295.97</td><td align="right">90.23</td><td align="right">1.953</td><td align="right">151.56×</td><td align="right">95.18×</td></tr>
  <tr><td align="left">32 个多项式的积</td><td align="right">512</td><td align="right">544</td><td align="right">223.72</td><td align="right">24.90</td><td align="right">10.80</td><td align="right">20.72×</td><td align="right">36.85×</td></tr>
</tbody>
</table>
</div>

<p align="center">
  <img src="figures/timing-zh.png" alt="FLINT 中位用时最高的七组与两种 Prism 设置" width="1000" style="max-width: 100%; height: auto;">
</p>

三类输入说明了默认设置与三素数对照之间的差别。

- 在两个根式和多项式构成的总次数为 256 的乘积上，初始模因子数的中位数为 128，整数因子数的中位数为 2。保留三素数前处理时，中位加速比仍有 52.65 倍。这个对照的最慢 1% 平均时间为 21.55 ms，优于默认设置的 33.96 ms。
- 在 128 个二次因子的乘积上，两种配置每次都记录了一次提升、零次试验和零次格约化。FLINT 最慢 1% 的平均时间约为 1.06 秒，默认设置为 6.58 ms。两种配置在这一组都没有用到稠密随机投影。
- 在 2,048 次稠密首一输入上，换成三素数配置后中位加速比降到 1.79 倍。192 次指定模分解组相应降到 3.28 倍。后者在三素数对照中全部用了格约化，默认设置中没有一次用到格约化。

<p align="center">
  <img src="figures/tails-zh.png" alt="各类输入中 FLINT 最慢 1% 均值最高的一组" width="1000" style="max-width: 100%; height: auto;">
</p>

这张图从每一类中按 FLINT 最慢 1% 的平均时间选取一组。每种方法在每组内各取 21 个最慢输入。横线为逐项 95% 配对重抽区间，未针对选组和多次比较校正。详见[选组规则与记录](figures/selection.csv)。

### 安装版在固定输入上的复测

我们另用 [FLINT 3.6.0 基准程序](https://github.com/flintlib/flint/blob/v3.6.0/src/fmpz_poly_factor/profile/p-factor_hard.c)中的 22 个固定多项式检查安装接口。这些输入参与过调校，单独列出，不计入新样本的胜率。每次在新进程中运行，两种方法均限定 3 GiB 地址空间。17 题每法各测 9 次，每次限时 60 秒。另 4 题各测 5 次，每次限时 120 秒。

在双方都完成的 21 题上，Prism 的中位时间均较短。其余一题 S10 每法只测一次。Prism 用时 5.65 ms，FLINT 达到 600 秒上限，该题不报告精确加速比。去掉 S8、S9、S10 后，其余 19 题的中位加速比为 4.25 倍。详见[安装版逐题数据](data/fixed.csv)、[原始调用](data/fixed-calls.csv)和[核验记录](data/fixed-check.txt)。

[数据包](../Codes/releases/Prism-data.zip)包含这 22 个固定输入、记录的因子和乘回核验程序，也包含主实验的输入生成器源码及逐次计时。主实验的生成输入在计时时段之外完成精确乘回，未保存完整因子表。

### 统计方法与适用范围

$d$ 为多项式的次数，$H=1+\lceil\log_2\lVert F\rVert_\infty\rceil$，其中 $\lVert F\rVert_\infty$ 为系数绝对值的最大值。本文表格依次列出 $d$ 和组内 $H$ 的中位数。

在 AMD Ryzen 9 9950X3D 上使用 GCC 16.2.1 编译，开启 `-O3 -march=native`。三种方法共用 FLINT 3.6.0 静态库、GMP 6.3.0 和 MPFR 4.2.2，原版直接调用 `fmpz_poly_factor`。每次只用一个线程，配对方法在同一物理核上轮换。每个成功输出都对照带符号内容、因子和重数并精确乘回。每组按输入来源有放回地配对重抽 2,000 次，保留同一输入上三种方法的计时，每次重算全部统计量。来源标识在组内各不相同。逐组数据表给出逐项 95% 百分位区间。取三个加速比各自的 $0.05/3$ 分位数，再取三者中的最小值，作为组内三项的联合下限估计。每组的区间只针对该组，未对跨组比较进行校正，也未单独建模同一物理核上连续调用的相关性。

Prism 是以 Algorithm 1 为基础的工程实现，部分输入可由预处理、次数判据或提前重建直接解决。Algorithm 2 的不等精度双投影和原型中的完整精度 Storjohann 约化未参与计时。主实验沿用开发时的生成规则，另外抽取种子。结果只描述给定合成分布在这台机器上的表现，不能推出对任意整系数多项式都更快。
