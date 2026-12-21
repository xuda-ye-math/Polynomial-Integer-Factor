# Prism source history

[English](#english) · [中文](#中文) · [Index](INDEX.csv) · [SHA-256](SHA256SUMS)

## English

The [installed library snapshot](snapshots/prism-library.tar.gz) records the version measured in [Section 9](../../Paper/sections/09-experiments.tex). It uses the [cpp-center kernel](snapshots/cpp-center.tar.gz). The [current source](../Prism/) and [downloadable library](../releases/Prism.tar.gz) differ from that snapshot only in comments, documentation and checksums.

| Snapshots | Purpose |
| --- | --- |
| `cpp-base`, `cpp-large` | Early recombination and the implementation for larger inputs |
| `cpp-reuse` | Reuse local lifts after a failed search for small factors |
| `cpp-select0`, `cpp-select1`, `cpp-select2`, `cpp-select` | Refine prime selection, power sums, substitutions and early tests |
| `cpp-study`, `cpp-affine` | Extend the generators for the selection and centering versions respectively |
| `cpp-center` | Detect power substitutions hidden by shifts, scaling or small factors |
| `cpp-norm`, `cpp-power` | Experimental branches outside the measured library |
| `prism-library` | Package the measured kernel with its C++20 interface |

Use the [index](INDEX.csv) to locate an archive, then compare files with the same path in two snapshots. Each [manifest](manifests/) gives per-file digests. Its origin field records the original build directory. The [report](../../Report/REPORT.md) concerns only the installed library. For new builds use [Codes/Prism](../Prism/README.md#english).

## 中文

[安装库快照](snapshots/prism-library.tar.gz)保存了[论文第 9 节](../../Paper/sections/09-experiments.tex)实测的版本。其内核来自 [cpp-center](snapshots/cpp-center.tar.gz)。[当前源码](../Prism/)和[独立源码包](../releases/Prism.tar.gz)相对实测快照仅修改注释、说明和校验和。

| 快照 | 用途 |
| --- | --- |
| `cpp-base`、`cpp-large` | 早期重组与大规模实现 |
| `cpp-reuse` | 小因子搜索失败后复用局部提升结果 |
| `cpp-select0`、`cpp-select1`、`cpp-select2`、`cpp-select` | 逐步调整选素数、幂和、代换和提前判据 |
| `cpp-study`、`cpp-affine` | 分别扩充选择版和平移版的输入生成器 |
| `cpp-center` | 恢复平移、缩放或小因子掩盖的幂代换 |
| `cpp-norm`、`cpp-power` | 单独保存的试验分支，未用于安装库实测 |
| `prism-library` | 将实测内核封装为 C++20 库 |

用[索引](INDEX.csv)找到两个快照，解压到不同目录即可按相对路径对照。[清单](manifests/)包含每个文件的摘要，来源字段记录历史构建目录。[报告](../../Report/REPORT.md#中文)仅讨论安装库。新构建请使用 [Codes/Prism](../Prism/README.md#中文)。

### Verification / 校验

From the repository root / 在项目根目录运行

```sh
python3 Codes/versions/verify.py
(cd Codes/versions && sha256sum -c SHA256SUMS)
(cd Codes/releases && sha256sum -c SHA256SUMS)
```
