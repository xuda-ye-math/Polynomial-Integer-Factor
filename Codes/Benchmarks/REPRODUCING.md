# Reproducing the installed-library comparison

[English](#english) · [中文](#中文)

## English

The [measurements](../releases/Prism-data.zip) cover 89 settings. The 22 fixed FLINT inputs are reported separately in [fixed.csv](../../Report/data/fixed.csv). They were available during tuning.

### Check the recorded measurements

From the repository root, use Python 3.10 or newer. The verifier uses the standard library and does not call either factorization routine.

```sh
python3 -m zipfile -e Codes/releases/Prism-data.zip build/data
python3 -B Codes/Benchmarks/verify_calls.py \
  --raw build/data/Prism-installed/bridge --tables build/data/Prism-installed
```

The verifier checks the paired inputs, all six orders, assignments to physical cores, file hashes, medians, means of the 101 and 21 slowest calls per method and setting, and counts of slower calls. It compares the ratios with [the published estimates](../../Report/data/installed.csv). The raw archive contains the slower calls of both Prism modes. The [report extract](../../Report/data/losses.csv) contains only the 120 slower calls in default mode. The restricted set excludes all 18 settings involving radical sums, their products or prescribed modular factorizations. These include the degree-48 setting with decreasing coefficient widths. This leaves 71 settings and 143,136 inputs. The primary analysis uses all 89 settings.

[bootstrap.py](bootstrap.py) checks the 1,246 published percentile endpoints and adjusted lower limits using NumPy. For each setting it draws 2,000 samples with replacement in order of source ID. The draw keeps all three methods together. The IDs are distinct within each setting. [verify_fixed.py](verify_fixed.py) uses the standard library to check the [348 fixed-input calls](../../Report/data/fixed-calls.csv), including 347 completed calls and a missing time for FLINT on S10. The CSV files record timings and factor digests. With `--products` the script reads the fixed inputs and factor lists from the data archive and verifies all 22 products. This checks the recorded factorizations by multiplication. It does not test irreducibility. The generated inputs have no saved factor lists.

```sh
python3 -B Codes/Benchmarks/bootstrap.py \
  --raw build/data/Prism-installed/bridge --tables Report/data
python3 -B Codes/Benchmarks/verify_fixed.py --products build/data/Prism-installed/fixed
```

To render both paper figures, install NumPy, Matplotlib, and a LaTeX distribution with Computer Modern, amsmath and dvipng. The script reads the published CSV files. It writes `Paper/figures/prism-times.pdf` and `Paper/figures/prism.pdf`. The command below also writes the matching PNG files.

```sh
python3 -B Codes/Benchmarks/plot.py --png Report/figures/prism.png
```

### Timing client

[client.cpp](client.cpp) uses the public Prism interface and calls FLINT directly. [cases.cpp](cases.cpp) and [cases.inc](cases.inc) generate the test polynomials from a family, its parameters and a pseudorandom seed. This happens before timing. The projection seed is derived separately. Only the relative include path was changed when separating the client from the library. [settings.txt](settings.txt) specifies the family, degree, generator parameter, first seed and number of inputs in each setting. The generator parameter need not equal the measured coefficient length.

Build with the [Prism prerequisites](../Prism/README.md#english) on 64-bit Linux. The reported timings used a static FLINT 3.6.0 build with GMP 6.3.0 and MPFR 4.2.2. Both methods used the same libraries, GCC 16.2.1, native instruction selection and one thread per call.

```sh
cmake -S Codes/Benchmarks -B build/client -DCMAKE_BUILD_TYPE=Release -DPRISM_NATIVE=ON
cmake --build build/client --target prism-client
build/client/prism-client --input dense 44 4096 458500000
```

The last command reconstructs the first polynomial of setting `dense44k`, in order of increasing degree. The client takes a family and parameters, without a setting ID. A single worker on a dedicated physical core can reproduce a portion of that setting as follows.

```sh
taskset -c 0 build/client/prism-client dense 44 4096 458500000 \
  2016 1 stock,large,large3 0 - 0 0 16 1 build/client/inputs-0.csv \
  >build/client/times-0.csv
```

For the full setting, launch workers with indices 0 through 15 on distinct physical cores. Change the second zero in `0 0 16 1` to the worker index and use separate output files. A worker processes every sixteenth seed, starting at its index. Each group of six inputs uses each invocation order once. The last argument before the path specifies one untimed warm-up. The data files use `stock` for FLINT, `large` for default Prism and `large3` for Prism with the three-prime preprocessing option. That option also disables several early tests and can change both small-factor recovery and the first projection.

The primary sample contains 179,424 generated inputs and 538,272 measured calls. Calls run sequentially on the same core for a given input. Output initialization and factorization are timed. Generation and exact verification are outside the interval. All three results must agree on signed content, factors and multiplicities, and reconstruct the input exactly.

## 中文

**复核与重现实验**

主实验在 89 组参数下分别生成 2,016 个输入，用同一物理核心依次测量 FLINT 3.6.0、默认 Prism 和保留三素数前处理的 Prism。另有 22 个参与过调校的[固定样例](../../Report/data/fixed.csv)，单独报告。

### 复核已有数据

在仓库根目录使用 Python 3.10 或更新版。[逐例核验](verify_calls.py)和[固定样例核验](verify_fixed.py)只依赖标准库。区间复核需要 NumPy。下列命令均不调用分解程序。

```sh
python3 -m zipfile -e Codes/releases/Prism-data.zip build/data
python3 -B Codes/Benchmarks/verify_calls.py \
  --raw build/data/Prism-installed/bridge --tables build/data/Prism-installed
python3 -B Codes/Benchmarks/verify_fixed.py --products build/data/Prism-installed/fixed
python3 -B Codes/Benchmarks/bootstrap.py \
  --raw build/data/Prism-installed/bridge --tables Report/data
```

核验程序检查文件摘要、三种方法的输入配对、物理核心分配和六种调用顺序。每种方法在每组内分别计算中位数、最慢 101 次和最慢 21 次的平均时间，再核对[汇总表](../../Report/data/installed.csv)。[逐例差值](../../Report/data/losses.csv)保留默认版用时较长的 120 例。排除根式和、其乘积以及指定模分解的 18 组后，另有 71 组、143,136 个输入供比较。

[区间复核](bootstrap.py)对同组内的输入编号重采样 2,000 次，每次同时保留三种方法的用时，检查 1,246 个端点及校正后的下界。[固定样例逐次记录](../../Report/data/fixed-calls.csv)保存了 347 次完成的调用和 FLINT 在 S10 上的一次超时。CSV 记录时间和因子摘要。使用 `--products` 时，脚本从数据包读取固定输入及其因子表，独立乘回 22 个多项式。这项核验只检查乘积，不重新判定不可约性。主实验的生成输入没有保留完整因子表。

### 重绘论文插图

需要 NumPy、Matplotlib 和含 Computer Modern、amsmath、dvipng 的 LaTeX 环境。脚本从公开的分组表读取数据。

```sh
python3 -B Codes/Benchmarks/plot.py --png Report/figures/prism.png
```

### 计时程序

[计时客户端](client.cpp)调用 Prism 的公开接口和 FLINT。[cases.cpp](cases.cpp) 与 [cases.inc](cases.inc) 在计时之前根据输入类型、参数和伪随机种子构造测试多项式。投影种子另行派生。[参数表](settings.txt)按组记录输入族、次数、生成参数、起始种子及输入个数。生成参数与实测系数位长可能不同。

构建环境见 [Prism 安装说明](../Prism/README.md#中文)。论文使用 64 位 Linux、GCC 16.2.1、针对本机的指令集、静态 FLINT 3.6.0、GMP 6.3.0 和 MPFR 4.2.2，每次调用只用一个线程。以下命令构建客户端，并按次数递增顺序输出 `dense44k` 的首个输入。

```sh
cmake -S Codes/Benchmarks -B build/client -DCMAKE_BUILD_TYPE=Release -DPRISM_NATIVE=ON
cmake --build build/client --target prism-client
build/client/prism-client --input dense 44 4096 458500000
```

英文部分末尾给出单个工作进程的命令。将 `0 0 16 1` 中的第二个零分别改为 0 到 15，在不同的物理核心上运行，并分别指定输出文件。每个进程按编号选取起始位置，此后每隔 16 个种子处理一个输入。最后的 1 表示一次不计时的预热。每六个输入轮换全部调用顺序。三个标识 `stock`、`large`、`large3` 分别表示 FLINT、默认 Prism 和保留三素数前处理的 Prism。最后一种配置还会关闭若干提前判据，并可能改变小因子恢复和首次投影的选择。

计时包括输出初始化及分解。输入生成和精确验证在计时区间外完成。三种方法的带符号内容、因子及重数须完全一致，乘积须恢复输入。
