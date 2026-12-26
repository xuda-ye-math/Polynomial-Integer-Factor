# Prism

[English](#english) · [中文](#中文)

## English

Prism is a C++20 library for factoring univariate integer polynomials. It accepts a FLINT polynomial and returns its signed content, distinct primitive irreducible factors with positive leading coefficients, and their multiplicities.

### License

Prism's original code, including the projection solver, is available under [MIT No Attribution (MIT-0)](LICENSE). You may use, modify, redistribute, sublicense and sell it without attribution or a copy of the license. The FLINT-derived file `core/generated/dispatch.c` remains under LGPL-3.0-or-later. See [NOTICE.md](NOTICE.md) for details.

### Build and install

Use 64-bit Linux, a C++20 compiler with `__int128`, CMake 3.20 or newer, pkg-config, FLINT 3.6.0, GMP and MPFR. If necessary, add the directory containing `flint.pc` to `PKG_CONFIG_PATH`. Run these commands from the directory containing this file.

```sh
pkg-config --modversion flint
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
./build/prism-example
cmake --install build --prefix "$PWD/local"
```

The default build produces `libprism.a`. Use `-DPRISM_NATIVE=ON` to optimize for the build machine or `-DPRISM_SCALAR=ON` to disable the AVX-512 IFMA kernel in multiword lifting. The linked FLINT build must also support the target CPU.

Add the install prefix to `CMAKE_PREFIX_PATH` in the consuming project and use

```cmake
find_package(Prism CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE Prism::prism)
```

The same target is available with `add_subdirectory`. See [examples/factor.cpp](examples/factor.cpp) for a complete program.

### Interface

```cpp
#include <prism.hpp>

bool decompose(const fmpz_poly_t f) {
    prism::Factors result;
    prism::Options options;
    options.seed = 7;
    prism::Statistics stats;
    if (prism::factor(result, f, options, &stats) != prism::Status::Ok)
        return false;
    return prism::reconstructs(result.get(), f);
}
```

`result.content()` gives the signed content, `result.size()` counts distinct factors, and `result[i]` and `result.exponent(i)` give a factor and its multiplicity. Factor order is unspecified. `result.get()` borrows the underlying FLINT object. Alternatively, pass an initialized `fmpz_poly_factor_t` and clear it after use. The input must not alias the result.

Only `Status::Ok` indicates success. A nonzero constant has an empty list of factors. Zero returns `Status::Zero`. A lifting or time limit returns `Status::Limit` or `Status::Timeout` with no partial result. Invalid arguments and failures of internal checks can throw C++ exceptions.

| Option | Default | Meaning |
|---|---:|---|
| `seed` | 1 | Seed for projections and prime trials |
| `max_bits` | 4,000,000 | Positive bit limit on a lift |
| `timeout_ms` | 0 | Zero disables time checks. Checks occur between steps, so a running call can exceed the budget. |
| `same_front` | false | Use FLINT's three-prime selection, disable some early tests and adjust small-factor recovery and projection selection |
| `detailed` | false | Record stage times in nanoseconds |
| `threads` | 1 | Use `prism::auto_threads` for automatic parallelism or a number from 1 to `prism::max_threads` (32) |

The statistics `r` and `p` give the largest initial local factor count and corresponding prime. The prime can change before recombination. `lifts`, `trials` and `lll` count lifts, projection trials and lattice reductions. The trial count includes trace and power sum trials. It omits the early trace filter for small factors and does not distinguish dense random weights. Some inputs finish during preprocessing.

### Threads per factorization

A call without options uses one thread. To enable parallelism, set `options.threads` before calling `prism::factor`. The [example](examples/factor.cpp) also accepts `--threads auto` or `--threads 4`.

```cpp
prism::Options serial;                           // one thread
prism::Options parallel{.threads = prism::auto_threads};
prism::Options fixed{.threads = 4};
```

`prism::auto_threads` is zero. It requests `prism::default_threads()`, the smaller of eight and the available core count. On Linux, Prism respects the caller’s CPU affinity and counts physical cores when the kernel exports SMT topology. It uses available logical CPUs if topology is unavailable and one thread if no count is known. Explicit counts include the caller and can exceed eight. Values outside 0–32 throw `std::invalid_argument`. Parallel execution requires a thread-safe FLINT build with thread-local storage.

`stats.threads` reports the resolved limit. Some stages use fewer threads. On suitable large inputs Prism can process two primes concurrently, split independent modular factors and lift groups in parallel. A verified quotient can reuse work at the other prime. A one-thread call starts with one candidate in this branch.

The setting belongs to one call. Prism temporarily limits FLINT’s own workers on the caller and restores that allowance on return. It never resizes FLINT’s global pool. Concurrent callers should own separate results and statistics, budget their combined thread counts and follow FLINT’s cleanup rules after releasing objects.

### Scope

Prism uses single-projection recombination from Algorithm 1 with early recovery, certified lattice reduction, prime selection and structural tests. For large monic inputs it can screen primes by the cost of modular powering and lift products of groups before lifting the individual factors. After an exact division it may choose a new prime for the quotient. It can also look for power substitutions hidden by translations and reversals. It checks the transformed coefficients exactly. It can also recognize some sums of independent square roots. The unequal-precision double projection in Algorithm 2 is absent. The complexity theorems concern the prototypes in the paper.

See [SOURCE.txt](SOURCE.txt) for the library source digest and FLINT version.

## 中文

**Prism 使用说明**

Prism 是一元整系数多项式的 C++20 分解库。输入输出沿用 FLINT 数据类型。结果给出带符号内容、首项系数为正的本原不可约因子和各自的重数。

### 许可证

Prism 的原创代码（含投影求解器）采用 [MIT 免署名许可证（MIT-0）](LICENSE)。可自由使用、修改、分发、再许可和销售，无需署名或附带许可证副本。改编自 FLINT 的 `core/generated/dispatch.c` 仍适用 LGPL-3.0-or-later，详见 [NOTICE.md](NOTICE.md)。

### 构建

需要 64 位 Linux 环境、支持 `__int128` 的 C++20 编译器、CMake 3.20 或更新版、pkg-config、FLINT 3.6.0、GMP 和 MPFR。目录中包含与该版本 FLINT 配套的前处理代码。构建时直接使用已安装的依赖。

```sh
pkg-config --modversion flint
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
./build/prism-example
cmake --install build --prefix "$PWD/local"
```

若 FLINT 安装在自定义前缀下，在配置前将含有 `flint.pc` 的目录加入 `PKG_CONFIG_PATH`。例如，前缀为 `$HOME/local` 时可以使用

```sh
export PKG_CONFIG_PATH="$HOME/local/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
```

默认构建静态库 `libprism.a`。本机优化可在配置时加入 `-DPRISM_NATIVE=ON`。把 `-DPRISM_SCALAR=ON` 加入配置可禁用多字提升中的 AVX-512 IFMA 分支。FLINT 本身的目标处理器也应与运行环境兼容。

### 在另一个 CMake 项目中使用

把安装目录加入 `CMAKE_PREFIX_PATH`。也可以把这个源码目录作为子目录加入已有项目，直接链接相同的目标。

```cmake
find_package(Prism CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE Prism::prism)
```

```cpp
#include <prism.hpp>

bool decompose(const fmpz_poly_t f) {
    prism::Factors result;
    prism::Options options;
    options.seed = 7;
    prism::Statistics stats;
    if (prism::factor(result, f, options, &stats) != prism::Status::Ok)
        return false;
    return prism::reconstructs(result.get(), f);
}
```

完整例子见 [examples/factor.cpp](examples/factor.cpp)。`result.content()` 是带符号内容，`result.size()` 是不同因子数。第 `i` 个因子和重数分别由 `result[i]` 和 `result.exponent(i)` 访问。因子次序不固定。`result.get()` 借出内部 FLINT 指针，结果对象独占这块内存。也可以将已经初始化的 `fmpz_poly_factor_t` 直接传给 `prism::factor`，并由调用者负责清理。输入与结果不可共用同一块存储。

### 接口约定

只有 `Status::Ok` 表示分解成功。常数的因子列表为空，零多项式返回 `Status::Zero`。达到提升位数限制或时间限制时分别返回 `Status::Limit` 和 `Status::Timeout`，不保留部分结果。错误参数和内部不变量失败可能抛出 C++ 异常。

| 选项 | 默认值 | 含义 |
|---|---:|---|
| `seed` | 1 | 控制投影和选素数试探 |
| `max_bits` | 4,000,000 | 单次提升的位数限制，须为正 |
| `timeout_ms` | 0 | 零表示不检查时间。正值在步骤间检查，正在运行的库调用可能超时返回 |
| `same_front` | false | 保留 FLINT 的三素数选择，关闭部分提前判据，调整小因子恢复和投影选择 |
| `detailed` | false | 记录分步计时，单位为纳秒 |
| `threads` | 1 | 填 `prism::auto_threads` 自动选择线程数，或手动指定 1 至 `prism::max_threads`（32） |

统计量 `p` 和 `r` 描述前处理记录的最大初始局部因子数及相应素数。补选素数后实际用于重组的因子数可能更少。`lifts`、`trials` 和 `lll` 分别记录提升、投影试验和格约化次数。试验计数包括迹与幂和试验，不含小因子初筛时的迹检验，也不单列稠密随机投影。有些输入由精确的预处理判据直接解决。

### 单次分解的线程数

默认使用一个线程。调用 `prism::factor` 前设置 `options.threads` 即可开启并行。[示例程序](examples/factor.cpp) 也接受 `--threads auto` 和 `--threads 4` 这样的参数。

```cpp
prism::Options serial;                           // 单线程
prism::Options parallel{.threads = prism::auto_threads};
prism::Options fixed{.threads = 4};
```

`prism::auto_threads` 的值为 0，表示调用 `prism::default_threads()`，取 8 和可用核心数的较小值。Linux 下先读取当前线程允许使用的 CPU，再按内核提供的拓扑合并同一物理核心的逻辑线程。无法读取拓扑时按可用逻辑核心数估计，无法获得数量时取 1。手动指定的上限包括调用线程，可以超过 8。参数超出 0 至 32 时抛出 `std::invalid_argument`。并行需要支持线程局部存储的线程安全版 FLINT。

`stats.threads` 记录本次调用的线程上限。各步骤按需使用线程。对适合的高次输入，单线程分支初选一个候选素数，多线程分支可并行处理两个素数、拆分独立的模因子并分组提升。得到经验证的商多项式后，还可以复用另一个素数下的计算。

线程数只影响当前调用。Prism 临时限制调用线程可借用的 FLINT 工作线程数，退出时自动恢复，全局线程池大小保持不变。并发调用应各自持有结果和统计量，合理分配总线程数，并在释放对象后按 FLINT 的约定清理线程资源。

### 算法范围

Prism 以论文 Algorithm 1 的单投影重组为基础，配有提前重建、可验证的格约化、素数选择、代换和结构识别。对高次首一多项式，Prism 可按模幂运算的代价筛选素数，先提升分组乘积，再在组内提升各因子。精确除法后可对商多项式重新选择素数。若系数提示可能存在被平移掩盖的幂代换，程序会尝试有理平移和倒数变换，再精确检查变换后的每个系数。分步恢复只在满足不可约性判据或完成精确分解后进行。算法还可以直接识别部分独立根式和。Algorithm 2 的不等精度双投影没有加入本库。论文的复杂度结论只适用于文中的原型和假设。

库源码的校验值和 FLINT 版本见 [SOURCE.txt](SOURCE.txt)。
