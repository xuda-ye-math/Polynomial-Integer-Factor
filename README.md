# Factoring Integer Polynomials by Random Projections

**[Xuda Ye](https://xuda-ye.com/)** · Purdue University, Mathematics<br>
**Zhihan Zhang** · Université de Montréal, Computer Science and Operations Research

[Project page](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/) · [中文主页](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/index-zh.html) · [Paper](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Paper/main.pdf) · [Proofs](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Pseudo-Proofs/dependencies.html) · [Report](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Report/report.html) · [Prism](Codes/Prism/README.md) · [BibTeX](citation.bib)

[English](#english) · [中文](#中文)

## English

We give two Las Vegas algorithms for factoring dense polynomials in $\mathbb Z[X]$. For degree $d$ and coefficient bit length $H$, the two-projection algorithm has expected bit cost $\widetilde O(d^{13/4+o(1)}+d^{1+o(1)}H)$. Both $o(1)$ terms depend only on $d$.

### Two complexity bounds

For a nonzero input $F$, write $d=\deg F\ge 2$ and $H=1+\lceil\log\Vert F\Vert_\infty\rceil$. Here $\Vert F\Vert_\infty$ is the largest absolute value of a coefficient and all logarithms are binary. Both algorithms return the signed content as one integer, the distinct primitive irreducible factors with positive leading coefficients, and their multiplicities.

[Corollary 1](Paper/sections/01-introduction.tex) bounds the expected bit cost for each fixed input. This includes preparation, random bits, failed trials, exact verification and output. The answer is always correct. The tilde suppresses fixed powers of $\log(d+H)$.

| Algorithm | Expected bit cost | Proof |
| --- | --- | --- |
| [1. One projection at uniform precision](Paper/algorithms/01-single.tex) | $\widetilde O(d^4+d^2H)$ | [Section 4](Paper/sections/04-single.tex) |
| [2. Two projections at unequal precisions](Paper/algorithms/02-double.tex) | $\widetilde O(d^{13/4+o(1)}+d^{1+o(1)}H)$ | [Section 8](Paper/sections/08-double.tex) |

**How does the number of local factors enter?** An irreducible factor over $\mathbb Q$ can split into several factors modulo a prime. A prime $p$ is good if the primitive squarefree part of $F$ retains its degree and remains squarefree modulo $p$. Let $r=r(p)$ count its distinct monic irreducible factors over $\mathbb F_p$. For example, $X^2+1$ gives $r=1$ modulo 3 and $r=2$ modulo 5. The algorithms choose a good prime of $O(\log(d+H))$ bits once and keep it through all trials. In the bounds below, $\mathbb E_p[\cdot]$ averages only over this choice. Omit it for a prescribed good prime of this size.

**[Theorem 1](Pseudo-Proofs/single.md#single::thm::uniform).** Algorithm 1 lifts all local factors to the same precision. Each trial applies the same random linear functional to the logarithmic derivatives of all local factors and uses ordinary matrix multiplication. Its expected bit cost is

$$
\widetilde O\bigl(\mathbb E_p\bigl[r^4\bigr]+d^2(d+H)\bigr).
$$

**[Theorem 2](Pseudo-Proofs/main.md#main::thm::factorization).** In each trial Algorithm 2 keeps the first projection fixed and resamples the second on selected local factors. It allocates lifting precision by local degree. With the fast matrix product of [Appendix B](Paper/appendices/b-matrix.tex), its expected bit cost is

$$
\widetilde O\Bigl(\mathbb E_p\Bigl[
r^{13/4}2^{12(\log r)^{3/4}\sqrt{\log\log(4r)}}
+d2^{5\sqrt{\log d}}(d+r^2+H)\Bigr]\Bigr).
$$

Using $r\le d$ gives the first bound in the table and the following [explicit form](Pseudo-Proofs/main.md#main::cor::degree_height) of the second one.

$$
\widetilde O\Bigl(d^{13/4}2^{12(\log d)^{3/4}\sqrt{\log\log(4d)}}
+d2^{5\sqrt{\log d}}H\Bigr).
$$

**What does the second projection save?** [Section 8.5](Paper/sections/08-double.tex) compares the algorithms with the same matrix multiplication routine. Both then have the same degree term, $d^4$ with ordinary multiplication or $d^{13/4+o(1)}$ with fast multiplication. The second projection reduces the height term from $d^2H$ to $d2^{5\sqrt{\log d}}H$ in either case. For fixed $d$, both bounds are quasilinear in $H$.

Table 1 and [Appendix A](Paper/appendices/a-comparison.tex) compare earlier bounds. Both algorithms use the [rank bound from resultants](Pseudo-Proofs/rank.md#rank::prop::bound) and the recursive basis reduction in [Appendix C](Paper/appendices/c-reduction.tex).

### Repository layout

```text
Polynomial-Integer-Factor/
├── README.md                 Project overview in English and Chinese
├── LICENSE                   MIT No Attribution (MIT-0) for original software
├── index.html, index-zh.html Project pages in English and Chinese
├── citation.bib              BibTeX citation for the manuscript
├── assets/                   Styles, fonts and scripts for the pages
├── Paper/                    Manuscript, pseudocode, bibliography and figures
│   ├── main.tex              LaTeX entry point
│   ├── main.pdf              Paper with both algorithms and the experiments
│   ├── sections/             Sections 1–8 on the algorithms and 9 on experiments
│   ├── algorithms/           Both algorithms and their subroutines
│   └── appendices/           Comparisons, matrix multiplication and recursive reduction
├── Pseudo-Proofs/            Modular proofs, references and dependency graph
│   └── dependencies.html     Self-contained offline proof reader
├── Factor/                   Browser calculator and WebAssembly modules
├── Codes/
│   ├── Prism/                Installable C++20 library, examples and tests
│   ├── Browser/              C++ interface, WebAssembly build and browser tests
│   ├── Benchmarks/           Input generators, timing client, checks and plots
│   └── releases/             Downloadable library, report, raw data and checksums
└── Report/
    ├── REPORT.md             Full bilingual experimental report
    ├── report*.html          English and Chinese reading versions
    ├── index.html            Interactive results, usable offline
    ├── data/                 Tables by setting and records of slower calls
    └── figures/              Figures for the report and paper previews
```

Start with the [proof reader](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Pseudo-Proofs/dependencies.html) to follow a theorem back to its prerequisites. The [release archives](Codes/releases/) let you download just the library, the report or the raw measurements.

### Software license

The project's original software and its documentation, including the [Prism projection solver](Codes/Prism/core/src/projection.cpp), are licensed under [MIT No Attribution (MIT-0)](LICENSE). You may use, modify, sell, redistribute and sublicense this code without attribution or retaining the license text.

The [FLINT-derived source](Codes/Prism/NOTICE.md) remains under LGPL-3.0-or-later. [Third-party components](Factor/credits.html) retain their own licenses. The software license does not cover the paper, proofs, experimental report or data.

### Prism and the comparison with FLINT

[Prism](Codes/Prism/README.md#english) adapts the single-projection idea of Algorithm 1 for recombination, with prime selection, grouped Hensel lifting, early reconstruction and exact checks. Some calls finish before any projection. The two theorems concern the algorithms in the paper. The [measured implementation](Codes/IMPLEMENTATION.md#english) uses its own reduction routines and FLINT's LLL routines. It implements neither the recursive reduction of Appendix C nor Algorithm 2.

[Try Prism in the browser](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Factor/). Enter a polynomial or a coefficient list, or choose a degree and draw from eight input families. For Eisenstein examples, set the factor count to 1 for an irreducible polynomial or choose several distinct factors with randomly assigned degrees. The calculator verifies the product locally. It defaults to at most eight threads, offers a thread selector and falls back to one thread when shared memory is unavailable. The native C++ library defaults to one thread. Set `options.threads = prism::auto_threads` to use up to eight available cores or specify a count such as `options.threads = 4`. To preview a checkout, run `python3 Codes/Browser/preview.py` and open the printed URL. The [build and test guide](Codes/Browser/BUILD.md) explains the browser limits. Browser timings are separate from the native measurements below.

[Section 9](Paper/sections/09-experiments.tex) compares Prism and FLINT 3.6.0 on one machine. We used 89 settings and 2,016 inputs per setting, with one single-threaded call per method on each input. The settings and seeds were also used during development. Default Prism had a lower median and lower mean times for the slowest 5% and 1% in each setting. The median FLINT-to-Prism ratios across settings were **12.88×**, **11.83×** and **11.94×**, respectively.

<p align="center">
  <a href="Paper/figures/prism-times.pdf"><img src="Report/figures/prism-times.png" width="1000" style="max-width: 100%; height: auto;" alt="Prism and FLINT wall times in milliseconds. Each point represents one setting. Points above the diagonal indicate shorter Prism times."></a>
</p>

Each point represents a setting. Above the diagonal, Prism took less time. On individual inputs, default Prism took longer in [220 of 179,424 cases](Report/data/losses.csv). The [report](Report/REPORT.md#english) also compares the three-prime configuration with FLINT. Its corresponding ratios were 3.87×, 3.91× and 4.17×. The measurements apply to these implementations, inputs and machine.

### Use the library or check the measurements

From the project root, build the [library and example](Codes/Prism/examples/factor.cpp) with CMake 3.20 or later, C++20, FLINT 3.6.0, GMP and MPFR. See the [installation guide](Codes/Prism/README.md#english) for platform requirements.

```sh
cmake -S Codes/Prism -B build/prism -DCMAKE_BUILD_TYPE=Release
cmake --build build/prism --parallel
./build/prism/prism-example
```

The [library archive](Codes/releases/Prism-source.tar.gz) builds on its own. The [report archive](Codes/releases/Prism-report.zip) contains the text, offline page, tables and figures. The [raw data archive](Codes/releases/Prism-data.zip) includes a verifier for the 538,272 timed calls. These commands use Python 3.10 or later and do not rerun the experiment. Further checks are in the [reproduction guide](Codes/Benchmarks/REPRODUCING.md#english).

```sh
(cd Codes/releases && sha256sum -c SHA256SUMS)
python3 -m zipfile -e Codes/releases/Prism-data.zip build/data
python3 -B build/data/Prism-installed/verify_calls.py
```

## 中文

**随机投影法分解整系数多项式**

本文给出两种分解稠密一元整系数多项式的 Las Vegas 算法。略去对数因子，双投影算法的纯次数项为 $d^{13/4+o(1)}$，系数位长 $H$ 前的乘数为 $d^{1+o(1)}$。两个 $o(1)$ 都只依赖次数 $d$。

### 两个复杂度界

设 $F\in\mathbb Z[X]$ 非零，记 $d=\deg F\ge 2$，$H=1+\lceil\log\Vert F\Vert_\infty\rceil$，其中 $\Vert F\Vert_\infty$ 为系数绝对值的最大值，对数以 2 为底。两种算法都将带符号的内容作为一个整数返回，并列出所有互异的本原不可约因子及其重数。各因子的首项系数均为正。

[推论 1](Paper/sections/01-introduction.tex) 给出每个固定输入的期望位复杂度，计入预处理、随机比特生成、所有失败的尝试、精确验证和输出。算法返回的分解总是正确。记号 $\widetilde O$ 略去 $\log(d+H)$ 的固定次幂。

| 算法 | 期望位复杂度 | 证明 |
| --- | --- | --- |
| [算法 1，统一精度单投影](Paper/algorithms/01-single.tex) | $\widetilde O(d^4+d^2H)$ | [第 4 节](Paper/sections/04-single.tex) |
| [算法 2，不等精度双投影](Paper/algorithms/02-double.tex) | $\widetilde O(d^{13/4+o(1)}+d^{1+o(1)}H)$ | [第 8 节](Paper/sections/08-double.tex) |

**局部因子数如何进入复杂度界？** 一个在 $\mathbb Q$ 上不可约的因子模素数后可能分裂成多个因子。若 $F$ 的本原无平方因子部分模素数 $p$ 后次数不变且仍无平方因子，就称 $p$ 为好素数。记 $r=r(p)$ 为该部分在 $\mathbb F_p$ 上不同首一不可约因子的个数。例如，$X^2+1$ 模 3 时 $r=1$，模 5 时 $r=2$。两种算法都在预处理时选定一个 $O(\log(d+H))$ 位的好素数，之后各轮沿用。下式中的 $\mathbb E_p[\cdot]$ 只对素数的选择取期望。若已指定这个位长范围内的好素数，则省去 $\mathbb E_p[\cdot]$。

**[定理 1](Pseudo-Proofs/single.md#single::thm::uniform)**　算法 1 将所有局部因子提升到统一精度，每轮对它们的对数导数应用同一个随机线性泛函。采用普通矩阵乘法时，期望位复杂度为

$$
\widetilde O\bigl(\mathbb E_p\bigl[r^4\bigr]+d^2(d+H)\bigr).
$$

**[定理 2](Pseudo-Proofs/main.md#main::thm::factorization)**　算法 2 在每轮中固定第一投影，对选出的局部因子重抽第二投影，并按局部次数分配提升精度。采用[附录 B](Paper/appendices/b-matrix.tex) 的快速矩阵乘法时，期望位复杂度为

$$
\widetilde O\Bigl(\mathbb E_p\Bigl[
r^{13/4}2^{12(\log r)^{3/4}\sqrt{\log\log(4r)}}
+d2^{5\sqrt{\log d}}(d+r^2+H)\Bigr]\Bigr).
$$

代入 $r\le d$ 即得表中第一条界，以及第二条界的[显式形式](Pseudo-Proofs/main.md#main::cor::degree_height)

$$
\widetilde O\Bigl(d^{13/4}2^{12(\log d)^{3/4}\sqrt{\log\log(4d)}}
+d2^{5\sqrt{\log d}}H\Bigr).
$$

**第二个投影节省了什么？** [第 8.5 节](Paper/sections/08-double.tex) 在矩阵乘法相同的条件下比较两个算法。两者的纯次数项相同，采用普通乘法时为 $d^4$，采用快速乘法时为 $d^{13/4+o(1)}$。两种情况下，双投影都将高度项从 $d^2H$ 降至 $d2^{5\sqrt{\log d}}H$。固定 $d$ 时，两个界关于 $H$ 都是拟线性的。

论文表 1 和[附录 A](Paper/appendices/a-comparison.tex) 比较了已有的复杂度界。两种算法都用到[由结式得到的秩界](Pseudo-Proofs/rank.md#rank::prop::bound)和[附录 C](Paper/appendices/c-reduction.tex) 的递归基约化。

### 项目目录

```text
Polynomial-Integer-Factor/
├── README.md                 中英文项目说明
├── LICENSE                   原创软件的 MIT 免署名许可证（MIT-0）
├── index.html, index-zh.html 英文、中文项目主页
├── citation.bib              论文的 BibTeX 引用
├── assets/                   网页样式、字体和脚本
├── Paper/                    论文正文、伪代码、参考文献和插图
│   ├── main.tex              LaTeX 入口
│   ├── main.pdf              含两个算法、证明及实验的论文
│   ├── sections/             第 1–8 节为算法与证明，第 9 节为实验
│   ├── algorithms/           两个算法及其子过程
│   └── appendices/           经典约化方法的比较、矩阵乘法与递归基约化
├── Pseudo-Proofs/            模块化证明、参考文献和依赖图
│   └── dependencies.html     可独立离线使用的证明阅读器
├── Factor/                   浏览器分解工具及编译好的 WebAssembly 模块
├── Codes/
│   ├── Prism/                可独立安装的 C++20 库、示例和测试
│   ├── Browser/              C++ 接口、WebAssembly 构建脚本和浏览器测试
│   ├── Benchmarks/           输入生成器、计时、数据核验和绘图程序
│   └── releases/             独立源码包、报告包、原始计时包和校验和
└── Report/
    ├── REPORT.md             完整的中英文实验报告
    ├── report*.html          可直接阅读的中英文实验报告
    ├── index.html            可离线筛选和比较的实验数据
    ├── data/                 分组统计、逐例差值和核验记录
    └── figures/              报告配图和论文插图预览
```

从[离线证明阅读器](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Pseudo-Proofs/dependencies.html?lang=zh)可以逐条回溯定理的前提。只需使用库、阅读报告或复核计时，可以分别下载[对应的压缩包](Codes/releases/)。

### 软件许可证

本项目的原创软件及其配套文档（含 [Prism 投影求解器](Codes/Prism/core/src/projection.cpp)）采用 [MIT 免署名许可证（MIT-0）](LICENSE)。可自由使用、修改、销售、分发和再许可，无需署名或保留许可证文本。

[改编自 FLINT 的源码](Codes/Prism/NOTICE.md)仍适用 LGPL-3.0-or-later。[第三方组件](Factor/credits.html?lang=zh)沿用各自的许可证。软件许可不涵盖论文、证明、实验报告和数据。

### Prism 的实现与 FLINT 对照实验

[Prism](Codes/Prism/README.md#中文) 借鉴算法 1 的单投影重组思路，并加入选素数、分组 Hensel 提升、提前重建和精确检验。部分输入可在投影之前完成分解。两条定理分析的是论文中的算法原型。[实测版本](Codes/IMPLEMENTATION.md#中文) 采用自有的约化程序及 FLINT 的 LLL 程序，未使用附录 C 的递归约化，也未实现算法 2。

[在线试用 Prism](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Factor/?lang=zh)。可以输入多项式或系数表，也可以指定次数，从八类算例中随机抽取。艾森斯坦算例还可指定不同因子的个数，填 1 即生成不可约多项式。计算器在本机分解并验证乘积，默认自动选择至多 8 个线程，也可手动指定。浏览器无法共享内存时使用单线程。原生 C++ 库默认使用单线程，设置 `options.threads = prism::auto_threads` 可自动选用至多 8 个可用核心，也可直接设置 `options.threads = 4`。在仓库根目录运行 `python3 Codes/Browser/preview.py`，打开终端显示的地址即可本地预览。浏览器限制见[构建与测试说明](Codes/Browser/BUILD.md#中文)。下文的实验只统计原生程序。

[第 9 节](Paper/sections/09-experiments.tex) 在同一台机器上比较 Prism 与 FLINT 3.6.0。实验共 89 组，每组 2,016 个输入，每种方法对每个输入各作一次单线程分解。参数和种子也用于开发测试。每组中，默认 Prism 的中位时间、最慢 5% 和最慢 1% 的平均时间均较短。逐组计算 FLINT 与 Prism 的对应时间之比，再对 89 组等权取中位数，三项依次为 **12.88 倍**、**11.83 倍**和 **11.94 倍**。

<p align="center">
  <a href="Paper/figures/prism-times.pdf"><img src="Report/figures/prism-times.png" width="1000" style="max-width: 100%; height: auto;" alt="默认 Prism 与 FLINT 的分组用时，单位为毫秒。左图为中位时间，右图为最慢 1% 的平均时间。等时线上方表示 Prism 用时较短。"></a>
</p>

每个点代表一组参数。等时线上方表示 Prism 用时较短。逐例比较，179,424 个输入中有 [220 例](Report/data/losses.csv)默认 Prism 用时较长。[实验报告](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Report/report-zh.html)与[交互数据](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Report/index.html?lang=zh)也列出三素数配置与 FLINT 的对照，对应的三项比值为 3.87、3.91 和 4.17。这些结果只描述本次测试的程序、输入和机器。

### 使用代码与核验数据

从仓库根目录构建[库和调用示例](Codes/Prism/examples/factor.cpp)，需要 CMake 3.20 或更新版本、C++20、FLINT 3.6.0、GMP 和 MPFR。平台要求见[安装说明](Codes/Prism/README.md#中文)。

```sh
cmake -S Codes/Prism -B build/prism -DCMAKE_BUILD_TYPE=Release
cmake --build build/prism --parallel
./build/prism/prism-example
```

[独立源码包](Codes/releases/Prism-source.tar.gz)可单独构建。[报告包](Codes/releases/Prism-report.zip)含报告正文、离线网页、表格和图件。[原始计时包](Codes/releases/Prism-data.zip)含主实验 538,272 次调用的逐例记录与核验程序。下列命令需要 Python 3.10 或更新版，无需重跑实验。其他检查见[复核说明](Codes/Benchmarks/REPRODUCING.md#中文)。

```sh
(cd Codes/releases && sha256sum -c SHA256SUMS)
python3 -m zipfile -e Codes/releases/Prism-data.zip build/data
python3 -B build/data/Prism-installed/verify_calls.py
```
