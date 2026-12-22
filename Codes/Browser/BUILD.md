# Prism in the browser · 浏览器版 Prism

[English](#english) · [中文](#中文)

## English

[Factor/](../../Factor/) is the static calculator for the project site. The checkout includes single-threaded and multithreaded WebAssembly builds of [the Prism library](../Prism/README.md#english). The worker uses the default prime selection and checks each product exactly. The native timings in Section 9 do not include browser calls. Serve it over HTTPS or on localhost and use a browser that supports JavaScript modules, dedicated workers, WebAssembly SIMD and WebAssembly exceptions. All input and arithmetic stay on the device.

### Preview and test

Run the following commands in the repository root. The preview uses Python 3.9 or later and Git. It serves the project on the loopback interface under the same prefix as GitHub Pages.

```sh
python3 Codes/Browser/preview.py
```

Open [English](http://127.0.0.1:8765/Polynomial-Integer-Factor/Factor/) or [中文](http://127.0.0.1:8765/Polynomial-Integer-Factor/Factor/?lang=zh). The first example runs automatically. The optional `--port` argument changes the port. Opening a local HTML file directly can block modules and workers.

Run the checks in a second terminal. The first command needs only Node.js 22.12 or later. It loads the actual binary and multiplies the returned factors independently with JavaScript integers. The remaining commands install Playwright in an ignored directory and exercise the preview in Chromium, Firefox and WebKit.

```sh
node Codes/Browser/test.mjs
npm install --prefix build/browser-tests --no-save playwright@1.62.1
build/browser-tests/node_modules/.bin/playwright install chromium firefox webkit
NODE_PATH="$PWD/build/browser-tests/node_modules" node Codes/Browser/browser-test.mjs
NODE_PATH="$PWD/build/browser-tests/node_modules" node Codes/Browser/timing.mjs
```

Browser tests require the OS libraries used by Playwright. Set `CHROME_BIN` to a local Chrome executable to use it in place of the bundled Chromium. To test another port, pass the **project root URL** including its trailing slash to `browser-test.mjs`. Both scripts accept this URL. The [timing script](timing.mjs) generates the degree-4,000 Eisenstein product with 100 factors and seed 2859365312. It checks the dense input digest and exact factor list, warms both modes, alternates the order for five rounds and writes individual measurements and medians in JSON Lines format. Set `ROUNDS` to change the repeat count or `BROWSERS=chromium,firefox` to select engines. The comparison requires at least two reported logical cores and checks that the parallel run really used the requested limit.

### Browser threads

The selector starts on **Auto**, which uses the smaller of eight and `navigator.hardwareConcurrency`. The browser reports logical cores. Choose 1 to run the serial module or select a specific limit up to the smaller of 32 and the reported core count. Both the editor and **Draw & factor** use the selection. The number beside the result is the limit used for that result. Small inputs may have no parallel work.

[WebAssembly threads](https://emscripten.org/docs/porting/pthreads.html) require shared memory and a [cross-origin isolated context](https://developer.mozilla.org/en-US/docs/Web/API/Window/crossOriginIsolated). On a configurable server, send `Cross-Origin-Opener-Policy: same-origin` on the calculator and `Cross-Origin-Embedder-Policy: require-corp` on the calculator and its worker scripts. On a static host without these headers, [isolate.js](../../Factor/isolate.js) adds them within `Factor/`. The first visit can reload once, before any interaction. The service worker stores no responses or inputs. If isolation is unavailable or the parallel module fails to load, Prism runs in one thread. Stopping the calculation terminates its worker and pool.

### Rebuild the module

Use a Linux build host with Git, Bash, Python 3, a native C compiler, GNU make, GNU coreutils, tar, gzip, xz, m4 and curl. Run these commands from a fresh checkout. They put the SDK, source archives, objects and static libraries under `build/`.

```sh
git clone https://github.com/emscripten-core/emsdk.git build/emsdk
git -C build/emsdk checkout 8a318c8b9a41a21936328f0fdff3498d46b7b518
build/emsdk/emsdk install 7.0.5
build/emsdk/emsdk activate 7.0.5
source build/emsdk/emsdk_env.sh
JOBS=6 bash Codes/Browser/build.sh
node Codes/Browser/test.mjs
```

[build.sh](build.sh) checks the SHA-256 digests of [GMP 6.3.0](https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz), [MPFR 4.2.2](https://www.mpfr.org/mpfr-4.2.2/mpfr-4.2.2.tar.xz) and [FLINT 3.6.0](https://flintlib.org/download/flint-3.6.0.tar.gz). It cross-compiles the three source archives, [Prism](../Prism/), the [input generators](../Benchmarks/cases.cpp) and [bridge.cpp](bridge.cpp). It installs `prism.js` and `prism.wasm` for serial runs, and `prism-mt.js` and `prism-mt.wasm` for parallel runs. Replace both pairs together. Use the first eight hexadecimal digits of `cat Factor/prism.wasm Factor/prism-mt.wasm | sha256sum` for the `?v=` values in `Factor/index.html`, `Factor/credits.html`, `Factor/app.js`, `Factor/factor.css` and `Factor/worker.js`. Worker imports and WebAssembly requests inherit that revision.

Prism requires a 64-bit `long` and 64-bit FLINT limbs. Emscripten 7.0.5 preserves that interface with `-m64` and lowers memory addresses to 32 bits at link time with `-sMEMORY64=2`. The pinned compiler warns that this link mode is deprecated. Recheck both the ABI and the browser tests before updating the toolchain. The compiler uses WebAssembly SIMD for the byte operations in [finite-field elimination](../Prism/core/large/finite.cpp). The digit kernel stays scalar. Both builds start with 32 MiB of linear memory and can grow to 512 MiB. The threaded module uses a shared heap. A dedicated worker runs the main call and preloads one fewer helper than the selected limit. Changing the limit replaces the pool on the next call.

Only the browser build of `finite.cpp` includes [finite-wasm.hpp](finite-wasm.hpp). It keeps the row update in a separate function so the browser can optimize it during the first elimination. Four SIMD vectors cover a 64-byte block. The build script pins the interleave and unroll settings for Emscripten 7.0.5. When changing compilers, compare first and repeated calls in ordinary browser releases as well as running the automated tests.

The two build trees use `build/browser/prefix` and `build/browser/threads/prefix`. The parallel tree compiles GMP, MPFR, FLINT and Prism with `-pthread` and enables thread-local storage. Use `PRISM_VARIANT=single` or `PRISM_VARIANT=threads` to build only one variant. The default builds both. Set `PRISM_BUILD` to choose a clean build directory. To relink against local static dependencies, point each prefix to an installation containing `include/` and `lib/{libflint,libmpfr,libgmp}.a`. Use absolute paths without spaces. After the first build run

```sh
PRISM_PREFIX="$PWD/build/browser/prefix" PRISM_THREADS_PREFIX="$PWD/build/browser/threads/prefix" \
  PRISM_TARGET="$PWD/build/relinked" \
  bash Codes/Browser/build.sh
```

Copy the four relinked files to `Factor/` for testing. The [source notice](../Prism/NOTICE.md) covers code adapted from FLINT. See the [LGPL](../Prism/licenses/COPYING.LESSER), [GPL](../Prism/licenses/COPYING), [toolchain notices](LICENSES.txt) and [browser credits](../../Factor/credits.html).

### Calculation and input families

[polynomial.js](../../Factor/polynomial.js) parses sparse terms or dense lists without rounding coefficients. [worker.js](../../Factor/worker.js) passes decimal integers in ascending degree order to `prism::factor`. The interface returns the signed content as one integer and each primitive factor with its multiplicity. It calls `prism::reconstructs` before publishing a product. The check verifies multiplication. Irreducibility is supplied by the factorization algorithm. The JSON export preserves integer coefficients as strings. **Copy input** copies the current input format or just the selected text. **Copy** in the result panel copies the full product. For a long input, the TXT button next to the editor saves its full contents in the current format. The result panel offers the complete product as TXT and the input and all factors as JSON. Ellipses appear only in the preview. Use **Expand full product** to display every factor.

The browser limits are 4096 degrees, 8192 decimal digits per coefficient, 8192 sparse terms before merging and 4,194,304 characters each for the input and the normalized list. The result buffer allows 4 MiB. The page stops factorization after 30 seconds. Loading the module and generating an input have a separate 60-second deadline. Large inputs can run out of memory or time below the entry limits. The displayed total covers reading coefficients, factoring, verifying and serializing. It excludes sampling, module download, worker setup and rendering. The JSON field `timing` records `threads`, `factorMs` for the call to `prism::factor` and `totalMs` for the displayed time. The paper uses native timings.

The [generator table](bridge.cpp) supplies fixed widths to [cases.cpp](../Benchmarks/cases.cpp) and [cases.inc](../Benchmarks/cases.inc). Width `b` is a generator parameter. The reported `H` is computed from the resulting polynomial. A blank seed draws a fresh unsigned 32-bit integer. The family, adjusted degree, factor count (when shown) and seed reproduce an input.

| Family · 类别 | Degree · 次数 | Width `b` |
| --- | --- | ---: |
| `dense` · 随机稠密 | 1–4096 | 12 |
| `few` · 随机三项式 | 6–4096 | 12 |
| `binary` · 系数为 ±1 | 6–4096 | 1 |
| `eisen` · 艾森斯坦 | 1–4096 | 12 (one factor), 8 (multiple) |
| `repeated` · 含重因子 | 12, 18, …, 4092 | 6 |
| `linear` · 不同一次因子乘积 | 1–192 | 0 |
| `sd` · 平移的 Swinnerton–Dyer 多项式 | 2, 4, 8, …, 256 | 0 |
| `quad` · 不可约二次因子乘积 | 2, 4, 6, …, 512 | 8 |

For `eisen`, set **Factors** from 1 to `d` (default 2). With one factor, the generator returns a single irreducible polynomial. With several, each factor starts at degree 1. The generator distributes the remaining degree at random, moving one unit between two factors if the split is equal and `d` exceeds the count. Each factor is monic and Eisenstein at 2. The generator selects distinct constant terms congruent to 2 modulo 4, increasing their range for large counts. It passes only the expanded product to Prism. The JSON sample records `factorCount`. The native benchmark generators retain their original degree splits.

Only the generator adjusts the degree. The `sd` family uses the nearest power of two and rounds ties upward. Other families round upward to the next allowed integer or multiple. All families stay within the listed endpoints. Manual polynomial inputs do not undergo degree adjustment.

## 中文

[Factor/](../../Factor/) 是项目主页的静态计算器。仓库已包含由 [Prism 库](../Prism/README.md#中文)编译的单线程与多线程 WebAssembly 模块。两者都在本机完成计算并精确乘回核验。论文第 9 节只统计原生程序的用时。在仓库根目录执行 `python3 Codes/Browser/preview.py`，即可打开[中文计算器](http://127.0.0.1:8765/Polynomial-Integer-Factor/Factor/?lang=zh)。预览服务需要 Python 3.9 或以上版本及 Git，只监听本机地址。请通过 HTTP 访问，浏览器可能阻止本地文件载入模块和工作线程。

### 线程与计时

网页默认选择“自动”，取 8 与浏览器报告的可用逻辑核心数的较小值。选择 1 即使用单线程模块，也可手动指定线程上限，至多为 32 且不超过浏览器报告的数量。手动输入和随机抽样共用这个选项。结果旁的数字是当次分解的线程上限，小输入可能只用一个线程。

[浏览器并行](https://emscripten.org/docs/porting/pthreads.html)需要共享内存和跨源隔离。配置服务器时，给计算器页面设置 `Cross-Origin-Opener-Policy: same-origin`，给页面和工作线程脚本设置 `Cross-Origin-Embedder-Policy: require-corp`。在没有这些响应头的静态站点上，[isolate.js](../../Factor/isolate.js) 只为 `Factor/` 下的计算器和工作线程模块补充响应头。首次访问可能在交互前重新载入一次。服务工作线程不保存页面或用户输入。若无法隔离或多线程模块加载失败，计算器会退回单线程。点击停止会终止本次任务和线程池。

[计时脚本](timing.mjs)通过实机浏览器测试种子 2859365312 的 4000 次、100 因子艾森斯坦乘积。分别预热单线程和自动模式，交错执行 5 轮，逐次核对输入摘要和因子列表，以 JSON Lines 格式输出每轮数据和中位数。可设 `ROUNDS` 调整轮数，用 `BROWSERS=chromium,firefox` 选择浏览器。报告的逻辑核心数须至少为 2。脚本会检查自动模式确实启用了多线程。

### 计算过程

浏览器在独立工作线程内执行 C++ 计算，输入留在本机。手动输入支持稀疏表达式、次数与系数对以及升序或降序的稠密系数表。接口把整数按十进制字符串传给 `prism::factor`，返回带符号的整数公因子、各本原不可约因子及其重数。`prism::reconstructs` 用精确乘法核对乘积。因子的不可约性由分解算法保证。JSON 按次数升序保存整数系数字符串。“复制输入”保留当前输入格式，有选区时只复制选中文字。结果区的“复制”始终复制完整分解式。输入较长时，输入框旁的 TXT 可按当前格式保存完整输入。结果区的 TXT 保存完整分解式，JSON 保存原多项式和所有因子。省略号仅用于预览，点击“展开完整乘积”即可查看所有因子。

上表列出八类随机输入和生成参数 `b`。页面按实际生成的多项式计算 `H`。留空种子时每次随机抽取一个 32 位无符号整数。相同类别、实际次数、因子数（如有）和种子可复现输入。含重因子类向上取 6 的倍数，二次因子乘积向上取偶数，Swinnerton–Dyer 类取最近的 2 的幂，等距时向上取。超出范围时取最近端点。手动输入的多项式不作次数调整。

艾森斯坦算例的因子数可取 1 到 `d`，默认为 2。填 1 即生成一个不可约多项式。填多个时，每个因子先分得一次，其余次数随机分配。若分配完全相等且 `d` 大于因子数，则从一个因子移一次给另一个因子。各因子首一，满足素数 2 的艾森斯坦判别法。常数项从模 4 余 2 的整数中不放回抽取，因子数大时扩大抽取范围。Prism 只接收展开后的乘积。JSON 中的 `sample.factorCount` 记录因子数。原生基准测试的次数分配保持不变。

次数上限为 4096，每个系数至多 8192 位十进制数字，合并前的稀疏项数至多 8192。原始输入和规范化系数表各限 4,194,304 个字符，输出限 4 MiB。模块加载和抽样共限 60 秒，分解限 30 秒。即使满足输入限制，大算例也可能耗尽时间或内存。页面计时包含读取系数、分解、乘积验证和结果序列化，不含下载、线程池初始化、抽样和排版。JSON 的 `timing` 字段给出线程上限 `threads`、纯分解时间 `factorMs` 和页面总耗时 `totalMs`，时间单位为毫秒。论文的实验数据来自原生程序。

### 构建、重新链接与测试

按上文 [Rebuild the module](#rebuild-the-module) 的命令安装指定版本的 Emscripten。构建脚本核对三个依赖源码包的 SHA-256 摘要，分别构建单线程与多线程模块。使用 `PRISM_VARIANT=single` 或 `PRISM_VARIANT=threads` 可单独构建其中一项。`PRISM_BUILD` 指定构建目录，`PRISM_TARGET` 指定输出目录。重新链接时，`PRISM_PREFIX` 指向单线程依赖，`PRISM_THREADS_PREFIX` 指向用 `-pthread` 编译并开启线程局部存储的依赖。

发布时同时更新 `Factor/` 中的 `prism.js`、`prism.wasm`、`prism-mt.js`、`prism-mt.wasm`。将 `cat Factor/prism.wasm Factor/prism-mt.wasm | sha256sum` 的前八位十六进制字符作为 `Factor/` 下 `index.html`、`credits.html`、`app.js`、`factor.css` 和 `worker.js` 的 `?v=` 版本号。工作线程和 WebAssembly 模块使用相同的版本号。

Prism 使用 64 位的 `long` 和 FLINT 数据字。Emscripten 7.0.5 的 `-m64` 保留这一接口，链接时由 `-sMEMORY64=2` 将内存地址降为 32 位。该链接选项已被编译器标记为弃用，升级时需要复查接口和浏览器兼容性。浏览器需要支持 WebAssembly SIMD 和异常处理。[有限域消元](../Prism/core/large/finite.cpp)中的字节运算使用 SIMD，数位运算内核保留标量实现。两个模块的初始线性内存均为 32 MiB，最多增长至 512 MiB。多线程模块共用线性内存，主计算线程预先启动其余辅助线程。切换线程数后，下次计算会重新创建线程池。依赖来源和条款见[构建与许可](../../Factor/credits.html?lang=zh)。

只在浏览器版编译 `finite.cpp` 时引入 [finite-wasm.hpp](finite-wasm.hpp)。行更新保留为独立函数，使浏览器在第一次消元时就有机会优化它。四个 SIMD 向量覆盖一个 64 字节块。构建脚本针对 Emscripten 7.0.5 固定了交错和循环展开参数。更换编译器时，除运行自动化测试外，还应在浏览器正式版中分别比较首次和重复运行的耗时。

执行 `node Codes/Browser/test.mjs` 即可检查解析、次数调整、八类生成器和实际模块，并用独立的整数乘法核验分解。按 [Preview and test](#preview-and-test) 的命令安装 Playwright，保持预览服务运行，在另一个终端测试 Chromium、Firefox 和 WebKit。
