# Reproducing the single-thread comparison

[English](#english) · [中文](#中文)

## English

The [measurement archive](../releases/Prism-data.zip) contains all 538,272 single-thread calls on 179,424 polynomials. Each of the 89 [settings](settings.txt) specifies a family, degree, generator parameter, initial seed and sample size. The generator parameter `b` can differ from the measured coefficient length `H`.

### Check the measurements

Run these commands at the project root with Python 3.10 or newer. The first two checks use only the standard library. They read the timings without running either factorization routine.

```sh
(cd Codes/releases && sha256sum -c SHA256SUMS)
python3 -m zipfile -e Codes/releases/Prism-data.zip build/data
data=build/data/Prism-installed
(cd "$data" && sha256sum -c SHA256SUMS)
python3 -B "$data/verify_calls.py"
python3 -B Codes/Benchmarks/verify_calls.py --raw "$data/bridge" \
  --tables Report/data --default-losses
```

The verifier recomputes medians, means, the two tail means, ratios, per-order comparisons and per-input losses. It checks the setting and input identifiers, recorded core assignments, counts for each invocation order, positive timings, work counters and file hashes. The archive’s `losses.csv` includes both Prism configurations. [Report/data/losses.csv](../../Report/data/losses.csv) contains only the default calls represented in Figure 2(b).

Use NumPy to reproduce the paired bootstrap and rebuild the tables in a separate directory. For each setting, [bootstrap.py](bootstrap.py) draws 2,000 samples of paired time triples with replacement. Each method selects its own slowest 101 and 21 observations in every sample. The script checks the 95% percentile intervals and the lower estimates adjusted for the three statistics within a setting.

```sh
python3 -B Codes/Benchmarks/bootstrap.py --raw "$data/bridge" --tables Report/data
python3 -B Codes/Benchmarks/summarize.py "$data/bridge" build/tables
python3 -B Codes/Benchmarks/verify_calls.py --raw "$data/bridge" --tables build/tables
```

Redraw the paper figures in a separate directory with NumPy, Matplotlib and a LaTeX installation with Computer Modern, amsmath and dvipng. Matplotlib can vary the embedded font names between runs, so compare the rendered figures. The 400 dpi PNGs in [Report/figures](../../Report/figures/) provide a reference.

```sh
python3 -B Codes/Benchmarks/plot.py --out build/figures --png build/figures/prism.png
```

### Recreate inputs and record timings

Build the [client](client.cpp) with the [library prerequisites](../Prism/README.md#english) on 64-bit Linux. Both libraries used the same static FLINT 3.6.0 build with GMP 6.3.0 and MPFR 4.2.2, compiled with GCC 16.2.1 and native instruction selection. If needed, point `PKG_CONFIG_PATH` at the installation’s `lib/pkgconfig`. The final command writes the first input of `dense44k` in increasing degree order.

```sh
cmake -S Codes/Benchmarks -B build/client -DCMAKE_BUILD_TYPE=Release -DPRISM_NATIVE=ON
cmake --build build/client --target prism-client
build/client/prism-client --input dense 44 4096 458500000
```

The [generator](cases.cpp) and its [family definitions](cases.inc) use the input seed. The two Prism calls share a separate seed derived from it. The client calls FLINT (`stock`), default Prism (`large`) and three-prime Prism (`large3`) once each, in sequence on the same core. The three-prime option also disables several early tests and can change small-factor recovery and the first projection. The comparison measures the complete configurations.

An optional full run requires 16 distinct physical cores to reproduce the recorded design. [replay.py](replay.py) accepts their logical CPU numbers through `--cpus`. It defaults to 0 through 15 and checks Linux topology. Direct the output to a new directory. To resume, repeat the command with the same binary, environment and settings. Omit `--reference` for a run without the downloaded input and call-order records. When using that check, list the same CPU numbers in the same order as in `bridge/run.json`.

```sh
python3 -B Codes/Benchmarks/replay.py build/client/prism-client build/run \
  --reference "$data/bridge"
python3 -B Codes/Benchmarks/summarize.py build/run build/run-tables
```

Each worker warms up on a separate input, then takes every sixteenth seed. Every block of six inputs uses all six orders once. Each method uses one thread. Different inputs may run at the same time. Timing covers output initialization and factorization. After timing, the client compares the signed content, primitive factors and multiplicities and checks all three products. The archive stores inputs by generator parameters, seeds and fingerprints. The complete factor lists were checked in memory. Timings vary across runs.

## 中文

[计时包](../releases/Prism-data.zip)包含 89 组、179,424 个多项式的 538,272 次单线程调用。[参数表](settings.txt)给出各组的输入族、次数、生成参数、起始种子和样本数。生成参数 `b` 可能与实测系数位长 `H` 不同。

### 复核已有数据

在仓库根目录用 Python 3.10 或更新版本执行以下命令。两次核验仅使用标准库，无需运行分解算法。

```sh
(cd Codes/releases && sha256sum -c SHA256SUMS)
python3 -m zipfile -e Codes/releases/Prism-data.zip build/data
data=build/data/Prism-installed
(cd "$data" && sha256sum -c SHA256SUMS)
python3 -B "$data/verify_calls.py"
python3 -B Codes/Benchmarks/verify_calls.py --raw "$data/bridge" \
  --tables Report/data --default-losses
```

程序检查输入指纹、核心分配、各调用顺序的次数、计时和计数器，并从原始记录重算中位数、算术平均时间、两个尾部均值、加速比、按调用顺序分组的结果与逐例差值。计时包的 `losses.csv` 包含两套 Prism 配置。[报告的逐例数据](../../Report/data/losses.csv)仅列论文图 2(b) 使用的默认配置。

以下命令需要 NumPy。[重抽样程序](bootstrap.py)在各组内有放回地抽取 2,000 份样本，同一输入的三个用时始终保持配对。每份样本中各方法分别重选最慢的 101 例和 21 例，计算 95% 百分位区间，并对组内三项统计量的下限进行校正。后两条命令在单独的目录重建并核对表格。

```sh
python3 -B Codes/Benchmarks/bootstrap.py --raw "$data/bridge" --tables Report/data
python3 -B Codes/Benchmarks/summarize.py "$data/bridge" build/tables
python3 -B Codes/Benchmarks/verify_calls.py --raw "$data/bridge" --tables build/tables
```

以下命令在独立目录中重绘论文插图，需要 NumPy、Matplotlib 以及含 Computer Modern、amsmath 和 dvipng 的 LaTeX 环境。Matplotlib 嵌入的字体名称可能随运行而变化。核对画面时，可用 [Report/figures](../../Report/figures/) 中的 400 dpi PNG 图作为参照。

```sh
python3 -B Codes/Benchmarks/plot.py --out build/figures --png build/figures/prism.png
```

### 生成输入与重新计时

在 64 位 Linux 上按[安装说明](../Prism/README.md#中文)准备依赖。实验使用 GCC 16.2.1、本机指令集、静态 FLINT 3.6.0、GMP 6.3.0 和 MPFR 4.2.2。必要时将 `PKG_CONFIG_PATH` 指向相关安装目录的 `lib/pkgconfig`。最后一条命令按次数递增顺序输出 `dense44k` 的第一个输入。

```sh
cmake -S Codes/Benchmarks -B build/client -DCMAKE_BUILD_TYPE=Release -DPRISM_NATIVE=ON
cmake --build build/client --target prism-client
build/client/prism-client --input dense 44 4096 458500000
```

[生成器](cases.cpp)按[输入族定义](cases.inc)、参数和种子构造多项式。两次 Prism 调用共用从输入种子另行派生的随机种子。[计时程序](client.cpp)在同一物理核心上依次调用 FLINT（`stock`）、默认 Prism（`large`）和三素数 Prism（`large3`），每种方法各一次。三素数配置还关闭若干提前判据，并可能改变小因子恢复时机和首次投影。计时比较的是两套完整配置。

若要按原设计重跑整套实验，可用 [replay.py](replay.py) 的 `--cpus` 参数指定 16 个不同物理核心的逻辑编号，默认为 0 至 15。脚本检查 Linux 的核心拓扑。开始时使用新目录，断点续跑时保持程序、环境和参数不变。`--reference` 会核对输入和调用顺序，要求核心编号及顺序与 `bridge/run.json` 一致。如无需这项核对，可省略该参数及路径。

```sh
python3 -B Codes/Benchmarks/replay.py build/client/prism-client build/run \
  --reference "$data/bridge"
python3 -B Codes/Benchmarks/summarize.py build/run build/run-tables
```

每个工作进程另取一个输入预热，此后每隔 16 个种子处理一个输入。每六个输入轮换全部六种调用顺序。每次分解只用一个线程，不同输入可同时计算。计时包含输出初始化和分解。计时后核对带符号内容、本原因子、重数和三个精确乘积。数据包通过生成参数、种子和指纹记录输入，完整因子表在实验时于内存中核验。重复计时会有波动。
