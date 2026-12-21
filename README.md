# Factoring Integer Polynomials by Random Projections

**[Xuda Ye](https://xuda-ye.com/)** · Department of Mathematics, Purdue University

[Project page](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/) · [中文主页](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/index-zh.html) · [Paper](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Paper/main.pdf) · [Proofs](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Pseudo-Proofs/dependencies.html) · [Report](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Report/report.html) · [Prism](Codes/Prism/README.md)

[English](#english) · [中文](#中文)

## English

How many bit operations does it take to factor a polynomial in $\mathbb Z[X]$ as its degree and coefficient length grow? We give two Las Vegas algorithms. Both have a degree term below $d^6$ even with ordinary matrix multiplication. The second reduces the multiplier of the coefficient length from $d^2$ to $d^{1+o(1)}$, up to logarithmic factors.

### Two complexity bounds

Let $F$ be a nonzero polynomial given by its dense coefficient list. Write $d=\deg F\ge 2$ and $H=1+\lceil\log_2\Vert F\Vert_\infty\rceil$. We return the signed content as one integer, the distinct primitive irreducible factors with positive leading coefficients, and their multiplicities. For a fixed matrix multiplication exponent $9/4<\omega\le 3$, put

$$
\alpha(\omega)=5+\frac{1}{5-\omega}.
$$

[Corollary 1](Paper/sections/01-introduction.tex) gives the following expected bit costs for each fixed input. The expectation includes all failed trials. The output is always correct, and $\widetilde O$ suppresses logarithmic factors.

| Algorithm | Expected bit cost | Proof |
| --- | --- | --- |
| [1. One projection at uniform precision](Paper/algorithms/01-single.tex) | $\widetilde O_\omega(d^{\alpha(\omega)}+d^2H)$ | [Section 4](Paper/sections/04-single.tex) |
| [2. Two projections at unequal precisions](Paper/algorithms/02-double.tex) | $\widetilde O_\omega(d^{\alpha(\omega)}+d\,2^{5\sqrt{\log_2 d}}H)$ | [Section 8](Paper/sections/08-double.tex) |

Ordinary matrix multiplication gives $\alpha(3)=11/2$. Taking $\omega$ sufficiently close to $9/4$ from above gives the degree term $d^{59/11+\epsilon}$ for every fixed $\epsilon>0$. For fixed $d$, both bounds are quasilinear in $H$.

**Why a second projection?** A rational irreducible factor can split into many factors modulo a prime. The algorithm must determine which local factors belong together. [Algorithm 1](Pseudo-Proofs/single.md) lifts all of them to the same precision and uses one random linear combination of the coefficients of their logarithmic derivatives. [Algorithm 2](Pseudo-Proofs/main.md) keeps the first projection and draws a second on selected factors. Allocating precision by degree reduces the cost of processing long coefficients.

[Theorems 1 and 2](Paper/sections/01-introduction.tex) give finer bounds in terms of the number $r$ of local factors of the primitive squarefree part at the chosen good prime. For example, $X^2+1$ gives $r=1$ modulo 3 and $r=2$ modulo 5. Using $r\le d$ gives the two bounds above. Table 1 compares earlier results. [Appendix A](Paper/appendices/a-comparison.tex) analyzes a deterministic degree test and [Appendix B](Paper/appendices/b-matrix.tex) makes the cost of fast matrix multiplication explicit.

### Repository layout

```text
Polynomial-Integer-Factor/
├── README.md                 Project overview in English and Chinese
├── index.html, index-zh.html Project pages in English and Chinese
├── citation.bib              BibTeX citation for the manuscript
├── assets/                   Styles, fonts and scripts for the pages
├── Paper/                    Manuscript, pseudocode, bibliography and figures
│   ├── main.tex              LaTeX entry point
│   ├── main.pdf              Paper with both algorithms and the experiments
│   ├── sections/             Sections 1–8 on the algorithms and 9 on experiments
│   ├── algorithms/           Both algorithms and their subroutines
│   └── appendices/           Deterministic comparison and matrix multiplication
├── Pseudo-Proofs/            Modular proofs, references and dependency graph
│   └── dependencies.html     Self-contained offline proof reader
├── Factor/                   Browser calculator and compiled WebAssembly module
├── Codes/
│   ├── Prism/                Installable C++20 library, examples and tests
│   ├── Browser/              C++ interface, WebAssembly build and browser tests
│   ├── Benchmarks/           Input generators, timing client, checks and plots
│   ├── versions/             Frozen C++ sources and per-file hashes for comparison
│   └── releases/             Downloadable library, report, raw data and checksums
└── Report/
    ├── REPORT.md             Full bilingual experimental report
    ├── report*.html          English and Chinese reading versions
    ├── index.html            Interactive results, usable offline
    ├── data/                 Tables by setting and records of slower calls
    └── figures/              Figures for the report and paper previews
```

Start with the [proof reader](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Pseudo-Proofs/dependencies.html) to follow a theorem back to its prerequisites. To check which code was measured, see the [version history](Codes/versions/HISTORY.md#english). The [release archives](Codes/releases/) let you download just the library, the report or the raw measurements.

### Prism and the comparison with FLINT

[Prism](Codes/Prism/README.md#english) uses the single-projection recombination of Algorithm 1 with early reconstruction, prime selection and exact checks. Some calls finish before any projection. The [implementation guide](Codes/IMPLEMENTATION.md#english) explains the differences. The two theorems apply to the algorithms in the paper. Prism does not implement Algorithm 2.

[Try Prism in the browser](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Factor/). Enter a polynomial or a coefficient list, or choose a degree and draw from ten input families. The browser runs the C++ code locally and verifies the product. To preview a checkout, run `python3 Codes/Browser/preview.py` and open the printed URL. The [build and test guide](Codes/Browser/BUILD.md) explains the browser limits. Browser timings are separate from the native measurements below.

[Section 9](Paper/sections/09-experiments.tex) compares Prism and FLINT 3.6.0 on one machine. Each of 89 settings used in development supplied 2,016 inputs with fresh seeds. We timed one call per method and input. The default Prism median was lower in every setting. The median across settings of the FLINT-to-Prism time ratio was **12.86×** for the median and **10.42×** for each of the two tail means (slowest 5% and 1%).

<p align="center">
  <a href="Paper/figures/prism-times.pdf"><img src="Report/figures/prism-times.png" width="1000" style="max-width: 100%; height: auto;" alt="Prism and FLINT wall times in milliseconds. Each point represents one setting. Points above the diagonal indicate shorter Prism times."></a>
</p>

Each panel covers all 89 settings. Points above the diagonal indicate shorter Prism times. Prism took longer on [120 of the 179,424 inputs](Report/data/losses.csv). The experiment measures the complete implementations on these distributions. The [report](Report/REPORT.md#english) compares the two Prism configurations and treats the 22 fixed inputs used in tuning separately.

### Use the library or check the measurements

From the project root, build the [library and example](Codes/Prism/examples/factor.cpp) with CMake 3.20 or later, C++20, FLINT 3.6.0, GMP and MPFR. See the [installation guide](Codes/Prism/README.md#english) for platform requirements.

```sh
cmake -S Codes/Prism -B build/prism -DCMAKE_BUILD_TYPE=Release
cmake --build build/prism --parallel
./build/prism/prism-example
```

The [library archive](Codes/releases/Prism.tar.gz) builds on its own. The [report archive](Codes/releases/Prism-report.zip) contains the text, offline page, tables and figures. The [raw data archive](Codes/releases/Prism-data.zip) includes a verifier for the 538,272 timed calls. These commands use Python 3.10 or later and do not rerun the experiment. Further checks are in the [reproduction guide](Codes/Benchmarks/REPRODUCING.md#english).

```sh
(cd Codes/releases && sha256sum -c SHA256SUMS)
python3 -m zipfile -e Codes/releases/Prism-data.zip build/data
python3 -B build/data/Prism-installed/verify_calls.py
```

## 中文

**随机投影法分解整系数多项式**

当多项式的次数和系数位长同时增长时，在 $\mathbb Z[X]$ 中完成分解需要多少位操作？本文给出两种 Las Vegas 算法。即使用普通矩阵乘法，两者的纯次数项也都低于 $d^6$。略去对数因子，双投影算法将系数位长前的乘数从 $d^2$ 降至 $d^{1+o(1)}$。

### 两个复杂度界

设非零多项式 $F$ 以稠密系数表给出，记 $d=\deg F\ge 2$，$H=1+\lceil\log_2\Vert F\Vert_\infty\rceil$。算法将带符号的内容作为一个整数返回，并给出首项系数为正的各个本原不可约因子及其重数。固定矩阵乘法指数 $9/4<\omega\le 3$，令

$$
\alpha(\omega)=5+\frac{1}{5-\omega}.
$$

[推论 1](Paper/sections/01-introduction.tex) 给出下列期望位复杂度。对每个固定输入，期望取遍算法内部的随机选择，计入所有失败的尝试。算法返回的分解总是正确，记号 $\widetilde O$ 略去对数因子。

| 算法 | 期望位复杂度 | 证明 |
| --- | --- | --- |
| [算法 1，统一精度单投影](Paper/algorithms/01-single.tex) | $\widetilde O_\omega(d^{\alpha(\omega)}+d^2H)$ | [第 4 节](Paper/sections/04-single.tex) |
| [算法 2，不等精度双投影](Paper/algorithms/02-double.tex) | $\widetilde O_\omega(d^{\alpha(\omega)}+d\,2^{5\sqrt{\log_2 d}}H)$ | [第 8 节](Paper/sections/08-double.tex) |

普通矩阵乘法给出 $\alpha(3)=11/2$。对任意固定的 $\epsilon>0$，从上方取充分接近 $9/4$ 的 $\omega$，可将纯次数项写为 $d^{59/11+\epsilon}$。固定 $d$ 时，两个界关于 $H$ 都是拟线性的。

**第二个投影如何降低成本？** 一个有理数域上的不可约因子模素数后可能分裂成许多局部因子。分解算法需要判定哪些局部因子属于同一组。[算法 1](Pseudo-Proofs/single.md) 把所有局部因子提升到统一精度，对各个对数导数的系数作同一个随机线性组合。[算法 2](Pseudo-Proofs/main.md) 保留第一投影，只对选出的局部因子重抽第二投影。按局部次数分配提升精度，就能减少处理长系数的开销。

[定理 1 和 2](Paper/sections/01-introduction.tex) 还给出含局部因子数 $r$ 的更细界。这里的 $r$ 指本原无平方因子部分模所选好素数后的不可约因子个数。例如 $X^2+1$ 模 3 时 $r=1$，模 5 时 $r=2$。代入 $r\le d$ 就得到上表。论文表 1 比较了已有结果。[附录 A](Paper/appendices/a-comparison.tex) 分析确定性的次数测试，[附录 B](Paper/appendices/b-matrix.tex) 给出快速矩阵乘法的显式开销。

### 项目目录

```text
Polynomial-Integer-Factor/
├── README.md                 中英文项目说明
├── index.html, index-zh.html 英文、中文项目主页
├── citation.bib              论文的 BibTeX 引用
├── assets/                   网页样式、字体和脚本
├── Paper/                    论文正文、伪代码、参考文献和插图
│   ├── main.tex              LaTeX 入口
│   ├── main.pdf              含两个算法、证明及实验的论文
│   ├── sections/             第 1–8 节为算法与证明，第 9 节为实验
│   ├── algorithms/           两个算法及其子过程
│   └── appendices/           确定性算法比较与矩阵乘法
├── Pseudo-Proofs/            模块化证明、参考文献和依赖图
│   └── dependencies.html     可独立离线使用的证明阅读器
├── Factor/                   浏览器分解工具及编译好的 WebAssembly 模块
├── Codes/
│   ├── Prism/                可独立安装的 C++20 库、示例和测试
│   ├── Browser/              C++ 接口、WebAssembly 构建脚本和浏览器测试
│   ├── Benchmarks/           输入生成器、计时、数据核验和绘图程序
│   ├── versions/             用于版本校对的 C++ 源码快照及逐文件摘要
│   └── releases/             独立源码包、报告包、原始计时包和校验和
└── Report/
    ├── REPORT.md             完整的中英文实验报告
    ├── report*.html          可直接阅读的中英文实验报告
    ├── index.html            可离线筛选和比较的实验数据
    ├── data/                 分组统计、逐例差值和核验记录
    └── figures/              报告配图和论文插图预览
```

从[离线证明阅读器](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Pseudo-Proofs/dependencies.html?lang=zh)可以逐条回溯定理的前提。核对论文测了哪个版本、各版之间改过什么，可查[版本索引](Codes/versions/HISTORY.md#中文)。只需使用库、阅读报告或复核计时，可以分别下载[对应的压缩包](Codes/releases/)。

### Prism 的实现与 FLINT 对照实验

[Prism](Codes/Prism/README.md#中文) 采用算法 1 的单投影重组，并加入提前重建、素数选择和精确检验。部分输入可在投影之前完成分解。具体差异见[实现说明](Codes/IMPLEMENTATION.md#中文)。两条定理分别分析论文中的算法原型。Prism 没有实现算法 2。

[在线试用 Prism](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Factor/?lang=zh)。可以输入多项式或系数表，也可以指定次数，从十类算例中随机抽取。浏览器在本机运行 C++ 代码并验证乘积。在仓库根目录运行 `python3 Codes/Browser/preview.py`，打开终端显示的地址即可本地预览。浏览器限制见[构建与测试说明](Codes/Browser/BUILD.md#中文)。网页计时与下文的原生程序实验分别记录。

[第 9 节](Paper/sections/09-experiments.tex) 在同一台机器上比较 Prism 与 FLINT 3.6.0。主实验沿用开发阶段的 89 组参数，每组用新种子生成 2,016 个输入。每种方法对同一输入计时一次。默认 Prism 的中位时间在 89 组中都较短。先逐组计算 FLINT 与 Prism 对应统计量之比，再对各组等权取中位数，中位时间得到 **12.86 倍**，最慢 5% 和最慢 1% 的平均时间均得到 **10.42 倍**。

<p align="center">
  <a href="Paper/figures/prism-times.pdf"><img src="Report/figures/prism-times.png" width="1000" style="max-width: 100%; height: auto;" alt="默认 Prism 与 FLINT 的分组用时，单位为毫秒。左图为中位时间，右图为最慢 1% 的平均时间。等时线上方表示 Prism 用时较短。"></a>
</p>

两幅图各含 89 组数据。等时线上方表示 Prism 用时较短。逐例比较，179,424 个输入中有 [120 例](Report/data/losses.csv)默认 Prism 用时较长。实验衡量这批输入上两个完整实现的表现。[实验报告](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Report/report-zh.html)与[交互数据](https://xuda-ye-math.github.io/Polynomial-Integer-Factor/Report/index.html?lang=zh)还比较了两套 Prism 配置，并单列曾参与调校的 22 个固定样例。

### 使用代码与核验数据

从仓库根目录构建[库和调用示例](Codes/Prism/examples/factor.cpp)，需要 CMake 3.20 或更新版本、C++20、FLINT 3.6.0、GMP 和 MPFR。平台要求见[安装说明](Codes/Prism/README.md#中文)。

```sh
cmake -S Codes/Prism -B build/prism -DCMAKE_BUILD_TYPE=Release
cmake --build build/prism --parallel
./build/prism/prism-example
```

[独立源码包](Codes/releases/Prism.tar.gz)可单独构建。[报告包](Codes/releases/Prism-report.zip)含报告正文、离线网页、表格和图件。[原始计时包](Codes/releases/Prism-data.zip)含主实验 538,272 次调用的逐例记录与核验程序。下列命令需要 Python 3.10 或更新版，无需重跑实验。其他检查见[复核说明](Codes/Benchmarks/REPRODUCING.md#中文)。

```sh
(cd Codes/releases && sha256sum -c SHA256SUMS)
python3 -m zipfile -e Codes/releases/Prism-data.zip build/data
python3 -B build/data/Prism-installed/verify_calls.py
```
