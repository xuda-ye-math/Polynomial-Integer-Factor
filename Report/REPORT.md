# Prism and FLINT on integer polynomial factorization

[English](#english) · [中文](#中文)

## English

[Interactive report](index.html) · [Section 9](../Paper/sections/09-experiments.tex) · [Paired times](figures/prism-times.png) · [Speedups and losses](figures/prism.png)

[Results by setting](data/installed.csv) · [Reproduction guide](../Codes/Benchmarks/REPRODUCING.md#english) · [C++20 library](../Codes/Prism/README.md#english)

The main experiment compared Prism and FLINT 3.6.0 on **179,424 generated polynomials in 89 settings**. We timed one single-threaded call per method on each input. Default Prism had a lower median and lower means for the slowest 5% and 1% in all 89 settings. The median FLINT-to-Prism ratios across settings were **12.88×, 11.83× and 11.94×**. FLINT finished sooner on 220 individual inputs.

Prism uses the single-projection idea of [Algorithm 1](../Paper/algorithms/01-single.tex) for recombination. It can select a prime by the estimated cost of modular powering, lift groups of factors and then refine the groups. Exact division can leave a smaller polynomial for which a new prime gives fewer local factors. Structural tests and early recovery can end a call before projection.

### Single-threaded calls

For each of 2,016 inputs per setting, we called FLINT, default Prism and Prism with FLINT’s three-prime selection. The two Prism calls shared a random seed derived from the input seed. The three-prime option also disables some early tests and can change small-factor recovery and the first projection. The timings measure the two complete configurations.

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Prism</th><th align="right">Faster on all three</th><th align="right">Median</th><th align="right">Slowest 5%</th><th align="right">Slowest 1%</th><th align="right">Faster calls</th><th align="right">Ties</th><th align="right">Slower calls</th></tr>
</thead>
<tbody>
  <tr><td align="left">Default</td><td align="right">89/89</td><td align="right">12.88×</td><td align="right">11.83×</td><td align="right">11.94×</td><td align="right">179,204</td><td align="right">0</td><td align="right">220</td></tr>
  <tr><td align="left">Three primes</td><td align="right">89/89</td><td align="right">3.87×</td><td align="right">3.91×</td><td align="right">4.17×</td><td align="right">176,913</td><td align="right">4</td><td align="right">2,507</td></tr>
</tbody>
</table>
</div>

For each statistic, divide the FLINT time by the Prism time in the same setting, then take the median of those 89 ratios. Each method selects its own slowest 101 and 21 calls to compute the tail means. The last three columns count individual calls against FLINT, including exact ties in recorded wall time.

The [arithmetic means](data/means.csv) over all inputs were **65.890 ms for FLINT, 2.706 ms for default Prism and 12.231 ms for three-prime Prism**. Long calls have more influence on these means than on the medians of ratios.

<p align="center">
  <img src="figures/families.png" alt="FLINT-to-Prism time ratios by input family" width="1000" style="max-width: 100%; height: auto;">
</p>

The first nine rows group 73 settings by input family. The next row covers the 16 additional settings. Color represents the logarithm of the time ratio. The last row gives all 89 settings equal weight.

### When Prism took longer

Default Prism took longer on [220 inputs](data/losses.csv), or 0.123% of the sample. Of these, 127 came from a repeated-factor setting, 65 were sparse, 26 had degree at most 16 and two were products of degree 1,024. The median excess was 183.0 µs. Five differences reached 1 ms. Only one input met both thresholds of at least twice the time and at least 1 ms extra.

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Case</th><th align="right">Input seed</th><th align="right">d</th><th align="right">Unit</th><th align="right">FLINT</th><th align="right">Prism</th><th align="right">Extra time</th><th align="right">Prism / FLINT</th></tr>
</thead>
<tbody>
  <tr><td align="left">Largest excess</td><td align="right">450700837</td><td align="right">1,024</td><td align="right">ms</td><td align="right">91.741</td><td align="right">98.270</td><td align="right">6.530</td><td align="right">1.07×</td></tr>
  <tr><td align="left">Largest ratio</td><td align="right">456401261</td><td align="right">4</td><td align="right">µs</td><td align="right">3.750</td><td align="right">97.569</td><td align="right">93.819</td><td align="right">26.02×</td></tr>
  <tr><td align="left">Both thresholds</td><td align="right">455800294</td><td align="right">96</td><td align="right">ms</td><td align="right">1.192</td><td align="right">2.594</td><td align="right">1.402</td><td align="right">2.18×</td></tr>
</tbody>
</table>
</div>

The largest absolute difference was 6.53 ms. The largest ratio occurred on a quartic. The thread CPU clock advanced by 3.27 µs for that Prism call, compared with 97.57 µs of wall time. The reported statistics retain that observation. The input meeting both thresholds was $X^{96}-1026578531$.

<p align="center">
  <img src="figures/losses.png" alt="Excess wall time in microseconds and as a percentage of FLINT time for all 220 slower calls" width="1000" style="max-width: 100%; height: auto;">
</p>

Each point represents one of the 220 slower calls. Both axes are logarithmic. The shaded area marks at least 1 ms of additional time and an excess of at least 100% relative to FLINT.

### The two configurations and special cases

After inspecting the data, we also considered a restricted set of 71 settings. We omitted seven settings involving radical sums or products of radical sums, and eleven with prescribed modular factorizations at three small primes.

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Prism</th><th align="right">Faster on all three</th><th align="right">Median</th><th align="right">Slowest 5%</th><th align="right">Slowest 1%</th></tr>
</thead>
<tbody>
  <tr><td align="left">Default</td><td align="right">71/71</td><td align="right">11.45×</td><td align="right">9.49×</td><td align="right">9.87×</td></tr>
  <tr><td align="left">Three primes</td><td align="right">71/71</td><td align="right">3.83×</td><td align="right">3.40×</td><td align="right">3.29×</td></tr>
</tbody>
</table>
</div>

On dense inputs of degree 2,048, the median speedups were 31.20× for default Prism and 1.80× for three-prime Prism. On 32-fold products of degree 1,024 they were 21.68× and 7.08×. In the latter setting, the slowest 1% averaged 890.78 ms for FLINT and 35.68 ms for default Prism. All 4,032 Prism calls in that setting recorded projection trials and no lattice reductions.

Default Prism recorded no projection trials in 14 settings. The counter includes traces, power sums and dense projections, but omits initial trace tests for small factors. Neither configuration recorded a trial on the products of 128 quadratics. For shifted radical sums of degree 256, the default median of 0.754 ms includes factoring an auxiliary polynomial of degree eight with FLINT. Each three-prime call recorded one trial and two lattice reductions, with a median of 29.21 ms. These comparisons cannot isolate the contribution of a projection.

### Settings with the longest FLINT times

The seven rows have the largest FLINT median times among the 89 settings. Times are medians in milliseconds, $d$ is the degree and $H$ is the median coefficient bit length. The last column uses default Prism.

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Input</th><th align="right">d</th><th align="right">H</th><th align="right">FLINT</th><th align="right">Prism</th><th align="right">Three primes</th><th align="right">FLINT / Prism</th></tr>
</thead>
<tbody>
  <tr><td align="left">Shifted radical sum</td><td align="right">256</td><td align="right">1,130</td><td align="right">798.66</td><td align="right">0.754</td><td align="right">29.21</td><td align="right">1,059.45×</td></tr>
  <tr><td align="left">Product of two radical sums</td><td align="right">256</td><td align="right">1,114</td><td align="right">707.10</td><td align="right">10.70</td><td align="right">12.96</td><td align="right">66.08×</td></tr>
  <tr><td align="left">32-fold product</td><td align="right">1,024</td><td align="right">560</td><td align="right">527.66</td><td align="right">24.33</td><td align="right">74.54</td><td align="right">21.68×</td></tr>
  <tr><td align="left">128 quadratics</td><td align="right">256</td><td align="right">1,993</td><td align="right">470.11</td><td align="right">4.94</td><td align="right">22.78</td><td align="right">95.14×</td></tr>
  <tr><td align="left">Dense monic</td><td align="right">2,048</td><td align="right">33</td><td align="right">366.93</td><td align="right">11.76</td><td align="right">204.18</td><td align="right">31.20×</td></tr>
  <tr><td align="left">Prescribed modular factors</td><td align="right">192</td><td align="right">45</td><td align="right">300.54</td><td align="right">2.01</td><td align="right">91.28</td><td align="right">149.52×</td></tr>
  <tr><td align="left">Two Eisenstein factors</td><td align="right">1,024</td><td align="right">70</td><td align="right">225.64</td><td align="right">8.55</td><td align="right">48.43</td><td align="right">26.39×</td></tr>
</tbody>
</table>
</div>

<p align="center">
  <img src="figures/timing.png" alt="Seven settings with the longest FLINT median times" width="1000" style="max-width: 100%; height: auto;">
</p>

For the next figure, we chose the setting with the largest FLINT mean time for the slowest 1% in each of the ten groups in the first figure. Circles show the median ratios and diamonds the ratios of the slowest 1% means. The intervals are pointwise 95% bootstrap intervals for these settings. They do not account for selection.

<p align="center">
  <img src="figures/tails.png" alt="Median and slowest 1% ratios for one setting per input family" width="1000" style="max-width: 100%; height: auto;">
</p>

### Methods and scope

The settings and input seeds also served in development. Degrees ranged from 4 to 2,048. Within-setting medians of $H=1+\lceil\log_2\lVert F\rVert_\infty\rceil$ ranged from 1 to 16,384. The norm is the largest absolute coefficient. No inputs were screened, and there was no timeout.

We used an AMD Ryzen 9 9950X3D and GCC 16.2.1 with `-O3 -march=native`. All methods used the same static FLINT 3.6.0, GMP 6.3.0 and MPFR 4.2.2. Distinct inputs ran concurrently on 16 physical cores. Each core had a separate warm-up input per setting. For a given input the three calls ran in sequence on the same core. Each of the [six orders](data/order.csv) occurred 21 times per core and setting. Timing included output initialization and factorization. Afterwards we checked signed contents, primitive factors, multiplicities and exact products. All 538,272 calls passed.

Each of 2,000 bootstrap samples per setting resampled inputs with replacement, kept the three times together and selected both tails anew. We used the $0.05/3$ quantile for each of the three ratios. All three one-sided lower estimates exceeded one in 88 settings for default Prism and 87 for three-prime Prism. For default Prism on dense quartics, the slowest 1% ratio was 1.38 with a lower estimate of 0.69. The adjustment applies within a setting. It does not cover comparisons across settings or dependence between successive calls.

These results describe the measured implementations and synthetic inputs on one machine. The timings exclude Algorithm 2 and the recursive reduction of Appendix C. Neither sample tail provides a worst-case bound. See the [reproduction guide](../Codes/Benchmarks/REPRODUCING.md#english) for the individual measurements and analysis scripts.

## 中文

**Prism 与 FLINT 的整系数多项式分解性能**

[交互报告](index.html?lang=zh) · [论文第 9 节](../Paper/sections/09-experiments.tex) · [分组用时](figures/prism-times.png) · [加速比和逐例差值](figures/prism.png)

[分组数据](data/installed.csv) · [复核方法](../Codes/Benchmarks/REPRODUCING.md#中文) · [独立 C++20 库](../Codes/Prism/README.md#中文)

本报告比较 Prism 和 FLINT 3.6.0 在 **89 组、179,424 个生成多项式**上的表现。每种方法对每个输入各作一次单线程分解。默认 Prism 在每组的中位时间、最慢 5% 和最慢 1% 的平均时间上均较短。三项加速比的组间中位数依次为 **12.88 倍、11.83 倍和 11.94 倍**。逐例比较，FLINT 在 220 个输入上更快。

Prism 借鉴[算法 1](../Paper/algorithms/01-single.tex) 的单投影重组思路。程序可以按模幂运算的预计代价选择素数，先提升分组乘积，再在组内细分。精确除法后，剩余的商多项式有时能在另一个素数下分解成更少的局部因子。有些输入通过结构判据或提前重建即可在投影前完成分解。

### 单线程调用结果

每组含 2,016 个输入。对每个输入分别调用 FLINT、默认 Prism 和沿用 FLINT 选素数方案的三素数 Prism。两次 Prism 调用共用从输入种子派生的随机种子。三素数配置还关闭若干提前判据，并可能改变小因子恢复时机和首次投影的选择。计时比较的是两套完整配置。

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Prism 配置</th><th align="right">三项均快</th><th align="right">中位时间</th><th align="right">最慢 5%</th><th align="right">最慢 1%</th><th align="right">较快</th><th align="right">相同</th><th align="right">较慢</th></tr>
</thead>
<tbody>
  <tr><td align="left">默认</td><td align="right">89/89</td><td align="right">12.88×</td><td align="right">11.83×</td><td align="right">11.94×</td><td align="right">179,204</td><td align="right">0</td><td align="right">220</td></tr>
  <tr><td align="left">三素数</td><td align="right">89/89</td><td align="right">3.87×</td><td align="right">3.91×</td><td align="right">4.17×</td><td align="right">176,913</td><td align="right">4</td><td align="right">2,507</td></tr>
</tbody>
</table>
</div>

对每项统计量，先在组内用 FLINT 用时除以 Prism 的对应用时，再对 89 组等权取中位数。最慢 5% 和最慢 1% 的平均时间分别取各方法自身最慢的 101 例和 21 例计算。末三列逐例比较 Prism 和 FLINT 的墙钟时间，计时值完全相等时记为相同。

按全部输入计算[算术平均时间](data/means.csv)，**FLINT 为 65.890 ms，默认 Prism 为 2.706 ms，三素数 Prism 为 12.231 ms**。相比组间中位加速比，这些均值更容易受到耗时较长的输入影响。

<p align="center">
  <img src="figures/families-zh.png" alt="按输入类型比较两套配置的加速比" width="1000" style="max-width: 100%; height: auto;">
</p>

前九行把 73 组参数按输入类型汇总，下一行列出另外 16 组。颜色对应加速比的对数。末行是全部 89 组等权计算的结果。

### 默认 Prism 较慢的输入

默认 Prism 在 [220 个输入](data/losses.csv)上耗时较长，占样本的 0.123%。其中 127 例来自重因子组，65 例为稀疏多项式，26 例的次数不超过 16，另有两例是 1,024 次乘积。额外用时的中位数为 183.0 微秒，5 例达到 1 ms。只有一例同时达到 FLINT 用时的两倍且多用至少 1 ms。

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">情形</th><th align="right">输入种子</th><th align="right">d</th><th align="right">单位</th><th align="right">FLINT</th><th align="right">Prism</th><th align="right">差值</th><th align="right">Prism / FLINT</th></tr>
</thead>
<tbody>
  <tr><td align="left">最大绝对差</td><td align="right">450700837</td><td align="right">1,024</td><td align="right">ms</td><td align="right">91.741</td><td align="right">98.270</td><td align="right">6.530</td><td align="right">1.07×</td></tr>
  <tr><td align="left">最大相对比值</td><td align="right">456401261</td><td align="right">4</td><td align="right">µs</td><td align="right">3.750</td><td align="right">97.569</td><td align="right">93.819</td><td align="right">26.02×</td></tr>
  <tr><td align="left">同时达到两个阈值</td><td align="right">455800294</td><td align="right">96</td><td align="right">ms</td><td align="right">1.192</td><td align="right">2.594</td><td align="right">1.402</td><td align="right">2.18×</td></tr>
</tbody>
</table>
</div>

最大绝对差为 6.53 ms。相对比值最大的一例是四次多项式，Prism 的墙钟时间为 97.57 微秒，线程 CPU 时间仅为 3.27 微秒。统计时完整保留了这条记录。同时达到两个阈值的输入是 $X^{96}-1026578531$。

<p align="center">
  <img src="figures/losses-zh.png" alt="默认 Prism 较慢的 220 例的绝对与相对差值" width="1000" style="max-width: 100%; height: auto;">
</p>

每个点代表一个默认 Prism 耗时较长的输入。两个坐标轴均为对数刻度。阴影区表示额外用时至少为 1 ms，且差值至少占 FLINT 用时的 100%。

### 两套配置与专门判据

查看数据后，我们另取 71 组作敏感性分析。其中排除了 7 组根式和及其乘积，以及 11 组在三个小素数下指定模分解的输入。

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">Prism 配置</th><th align="right">三项均快</th><th align="right">中位时间</th><th align="right">最慢 5%</th><th align="right">最慢 1%</th></tr>
</thead>
<tbody>
  <tr><td align="left">默认</td><td align="right">71/71</td><td align="right">11.45×</td><td align="right">9.49×</td><td align="right">9.87×</td></tr>
  <tr><td align="left">三素数</td><td align="right">71/71</td><td align="right">3.83×</td><td align="right">3.40×</td><td align="right">3.29×</td></tr>
</tbody>
</table>
</div>

在 2,048 次稠密多项式上，默认配置和三素数配置的中位加速比分别为 31.20 倍和 1.80 倍。对总次数 1,024 的 32 个多项式之积，分别为 21.68 倍和 7.08 倍。后一组中，最慢 1% 的平均时间为 FLINT 890.78 ms，默认 Prism 35.68 ms。该组两套 Prism 配置的 4,032 次调用都记录到了投影试验，均未记录到格约化。

默认 Prism 有 14 组未记录投影试验。试验计数包括迹、幂和与稠密投影，略去小因子初筛时的迹检验。在 128 个二次因子的乘积上，两套配置均未记录投影试验。在 256 次平移根式和上，默认配置 0.754 ms 的中位时间包含调用 FLINT 分解八次辅助多项式的过程。三素数配置的每次调用都记录到一次投影试验和两次格约化，中位时间为 29.21 ms。这些数据无法单独衡量投影带来的提速。

### FLINT 中位时间最长的七组输入

下表按 FLINT 中位时间选出最长的七组。用时为组内中位数，单位为毫秒。$d$ 为次数，$H$ 为系数位长的组内中位数。末列采用默认 Prism。

<div align="center" style="overflow-x: auto;">
<table align="center" style="margin-inline: auto; margin-left: auto; margin-right: auto;">
<thead>
  <tr><th align="left">输入</th><th align="right">d</th><th align="right">H</th><th align="right">FLINT</th><th align="right">默认 Prism</th><th align="right">三素数</th><th align="right">FLINT / 默认 Prism</th></tr>
</thead>
<tbody>
  <tr><td align="left">平移根式和</td><td align="right">256</td><td align="right">1,130</td><td align="right">798.66</td><td align="right">0.754</td><td align="right">29.21</td><td align="right">1,059.45×</td></tr>
  <tr><td align="left">两个根式和多项式的积</td><td align="right">256</td><td align="right">1,114</td><td align="right">707.10</td><td align="right">10.70</td><td align="right">12.96</td><td align="right">66.08×</td></tr>
  <tr><td align="left">32 个多项式的积</td><td align="right">1,024</td><td align="right">560</td><td align="right">527.66</td><td align="right">24.33</td><td align="right">74.54</td><td align="right">21.68×</td></tr>
  <tr><td align="left">128 个二次因子的积</td><td align="right">256</td><td align="right">1,993</td><td align="right">470.11</td><td align="right">4.94</td><td align="right">22.78</td><td align="right">95.14×</td></tr>
  <tr><td align="left">稠密首一</td><td align="right">2,048</td><td align="right">33</td><td align="right">366.93</td><td align="right">11.76</td><td align="right">204.18</td><td align="right">31.20×</td></tr>
  <tr><td align="left">指定模分解</td><td align="right">192</td><td align="right">45</td><td align="right">300.54</td><td align="right">2.01</td><td align="right">91.28</td><td align="right">149.52×</td></tr>
  <tr><td align="left">两个艾森斯坦因子的积</td><td align="right">1,024</td><td align="right">70</td><td align="right">225.64</td><td align="right">8.55</td><td align="right">48.43</td><td align="right">26.39×</td></tr>
</tbody>
</table>
</div>

<p align="center">
  <img src="figures/timing-zh.png" alt="FLINT 中位时间最长的七组输入" width="1000" style="max-width: 100%; height: auto;">
</p>

下图对第一幅图中的十类输入各取一组，选择依据是该类中 FLINT 最慢 1% 的平均时间最长。圆点与菱形分别表示中位时间和最慢 1% 平均时间的加速比。线段给出各项 95% 重抽样区间，未校正选组带来的影响。

<p align="center">
  <img src="figures/tails-zh.png" alt="每类各取一组的中位时间与最慢 1% 平均时间加速比" width="1000" style="max-width: 100%; height: auto;">
</p>

### 统计方法与适用范围

这 89 组参数和输入种子也用于开发测试。次数从 4 到 2,048。系数位长 $H=1+\lceil\log_2\lVert F\rVert_\infty\rceil$ 的组内中位数从 1 到 16,384，其中范数是系数绝对值的最大值。实验不预筛输入，不设超时。

硬件为 AMD Ryzen 9 9950X3D，编译器为 GCC 16.2.1，选项为 `-O3 -march=native`。三种方法共用静态 FLINT 3.6.0、GMP 6.3.0 和 MPFR 4.2.2。16 个物理核心可同时处理不同输入。每组在每核另取输入预热，同一输入上的三次调用在同一物理核心依次执行。[六种顺序](data/order.csv)在每组每核各出现 21 次。计时包含输出初始化及分解。三次计时结束后核对带符号内容、本原因子、重数和精确乘积，538,272 次调用全部通过。

每组有放回地重抽 2,000 份样本。每次抽样都把同一输入的三个用时放在一起，并重新选择两档尾部。对三项比值分别取 $0.05/3$ 分位数作为单侧下限估计。三项下限均超过 1 的，默认配置有 88 组，三素数配置有 87 组。四次稠密多项式组中，默认配置最慢 1% 的加速比为 1.38，下限估计为 0.69。校正仅限于组内三项统计量，未覆盖跨组比较，也未刻画同一核心上相邻调用之间的相关性。

实验只描述这台机器上给定程序和合成输入的表现。算法 2 和附录 C 的递归约化均未参与计时。两档样本尾部均值都不能给出最坏情形保证。逐次计时和统计脚本见[复核说明](../Codes/Benchmarks/REPRODUCING.md#中文)。
