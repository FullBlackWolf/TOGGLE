---
title: "在 Antigravity IDE 中运行 Python、MATLAB 和 R"
permalink: /categories/
layout: single
author_profile: true
toc: true
toc_label: "本页目录"
toc_sticky: true
excerpt: "从空环境开始：配置三个解释器，在 IDE 里用一条命令验证它们可以交换数据。"
---

<div lang="zh-CN" style="overflow-wrap: anywhere;" markdown="1">

**目标：**在同一个 Antigravity（AGY）工作区里编辑 `.py`、`.m`、`.R`，并用一条命令运行 **Python → MATLAB → R → Python**。IDE 不自带这三个运行时；我们用 Python 启动 MATLAB 和 R 的原生命令行，不需要 MATLAB Engine、`rpy2` 或 MCP。

已经装好三个运行时？[跳到联调验证](#verify)。找旧版数据和安装说明？[查看旧版指南]({{ '/reference/installation-v1/' | relative_url }})。
{: .notice--info}

## 1. 安装 IDE 和运行时 {#install}

| 安装项 | 建议 | 它负责什么 |
|:--|:--|:--|
| Antigravity IDE | [下载独立 IDE](https://antigravity.google/download#antigravity-ide)，不是 `agy` CLI。[1] | 编辑项目文件和打开本机终端。 |
| Python | 安装 [uv](https://docs.astral.sh/uv/getting-started/installation/)，让它在项目内建 Python 3.9 环境。[2] | 运行 `.py` 并调度后两步。Python 3.9 是旧版 `LittleSnowFox` 的限制，不是 AGY 的限制；没有复现旧版包的需求时，可用当前受支持的 Python。[7] |
| MATLAB | 从 [MathWorks](https://www.mathworks.com/downloads/) 安装并激活有许可证的完整 MATLAB。旧 TOGGLE 文档列的是 R2024a；以下联调不依赖工具箱。[4]、[5]、[6] | 运行 `.m`。MATLAB Runtime 不能替代此处的 `matlab -batch`。 |
| R | 从 [CRAN](https://cran.r-project.org/) 安装 R。旧 TOGGLE 文档列的是 R 4.3.2；联调只用 R 自带的功能，不需要 RStudio。[3] | 用 `Rscript` 运行 `.R`。 |

先在系统上安装并激活 MATLAB。然后在 Antigravity IDE 里用 **File → Open Folder** 打开 TOGGLE 的本地目录（能看到 `README.md` 的那层），再选 **Terminal → New Terminal**。下面所有命令都在这个终端里执行，不是在聊天输入框、MATLAB 命令窗口或 R 控制台里执行。

## 2. 配置 IDE 终端 {#terminal}

在项目根目录创建一次本地环境：[2]

```sh
uv venv --python 3.9 --seed .venv
```

不需要激活环境：直接使用环境里的 Python 可避免 IDE 和普通终端指向不同解释器。如果你安装了 Python 扩展，也可用 **Python: Select Interpreter** 选择同一个文件。以下命令按系统选择一组。

### Windows（PowerShell）

```powershell
.\.venv\Scripts\python.exe --version
Get-Command matlab, Rscript
matlab -wait -batch "disp(version('-release'))"
Rscript --vanilla -e 'print(R.version.string)'
```

如果找不到 MATLAB 或 R，不必修改全局 `PATH`。给联调脚本指定可执行文件的位置；只设置缺失的那项，并将示例版本与目录换成实际值：

```powershell
$env:TOGGLE_MATLAB = 'C:\Program Files\MATLAB\R2024a\bin\matlab.exe'
$env:TOGGLE_RSCRIPT = 'C:\Program Files\R\R-4.3.2\bin\Rscript.exe'
```

例如，要单独验证这两个路径，可运行 `& $env:TOGGLE_MATLAB -wait -batch "disp(version('-release'))"` 和 `& $env:TOGGLE_RSCRIPT --vanilla -e 'print(R.version.string)'`。[4]

### macOS / Linux（Bash 或 Zsh）

```sh
./.venv/bin/python --version
command -v matlab
command -v Rscript
matlab -batch "disp(version('-release'))"
Rscript --vanilla -e 'print(R.version.string)'
```

找不到命令时，给联调脚本指定实际可执行文件，只设置缺失的项。以下是示例，不要把三行都照抄。[5]、[6]

```sh
# macOS 的 MATLAB 示例
export TOGGLE_MATLAB='/Applications/MATLAB_R2024a.app/bin/matlab'
# Linux 的 MATLAB 示例（替代上一行）
export TOGGLE_MATLAB='/usr/local/MATLAB/R2024a/bin/matlab'
# 如果系统没有找到 Rscript，改成你实际安装的位置
export TOGGLE_RSCRIPT='/usr/local/bin/Rscript'
```

`TOGGLE_MATLAB` 和 `TOGGLE_RSCRIPT` 只在当前终端会话里有效。也可把真实安装目录加入自己的系统 `PATH`，再完全退出并重新打开 IDE。每次运行前，以 **IDE 里**的终端探测结果为准；不要假定 AGY Agent 的新终端会继承你手动设置的变量。

## 3. 一条命令验证三语言 {#verify}

在仓库根目录运行对应命令。如果没有克隆仓库，可以下载 [Python 脚本]({{ '/assets/agy/check_runtimes.py' | relative_url }})、[MATLAB 函数]({{ '/assets/agy/toggle_agy_smoke.m' | relative_url }})、[R 脚本]({{ '/assets/agy/toggle_agy_smoke.R' | relative_url }})，放到同一个 `assets/agy/` 目录下。

**Windows：**

```powershell
.\.venv\Scripts\python.exe assets/agy/check_runtimes.py
```

**macOS / Linux：**

```sh
./.venv/bin/python assets/agy/check_runtimes.py
```

Python 写入 `1, 2, 3` → MATLAB 将它们翻倍 → R 算出平均值 → Python 读回并校验。脚本会输出三个运行时的版本或可执行文件路径，并在临时目录交换 CSV，退出后自动清理。最后一行应该是：

```text
PASS: Python -> MATLAB -> R -> Python (mean = 4)
```

每一步都实际读取上一步的结果；前一步报错时不会继续。这个例子只验证本机工具链，不下载数据，也不验证 TOGGLE 分析结果。已在 Linux 终端用 Python 3.9.25、MATLAB R2026a 和 R 4.5.2 跑通；Windows、macOS 以及旧版运行时组合未实机联调。

如果要让 AGY Agent 执行，可以发：**「在当前 TOGGLE 工作区的本机终端，用 `.venv` 中的 Python 运行 `assets/agy/check_runtimes.py`。只报告运行时版本和首个错误；不要安装软件、修改系统环境或关闭沙盒。」** Agent 找不到命令时，先回到集成终端手动验证，再单独检查执行权限与路径。

## 4. 接入 TOGGLE {#toggle}

三语言联调通过后，再挑一个[案例]({{ '/tags/' | relative_url }})，按案例安装其 R 包、MATLAB 工具箱和 Python 依赖。旧指南列出了 **Parallel Computing Toolbox** 和 **Statistics and Machine Learning Toolbox**；在 MATLAB 里用 `ver` 查看已安装工具箱。数据和旧工作流资料见[旧版指南与数据索引]({{ '/reference/installation-v1/' | relative_url }}#5raw-data)。

**`LittleSnowFox` 的安装与联调是两回事。** PyPI 上的 `0.2.3.3` 要求 Python `>=3.9,<3.10`，并固定了 `pywinpty==2.0.13`（发布的二进制轮子仅有 Windows x64）。[7]、[8] 现有版本还固定了在 PyPI 标记为撤回的 `twine==5.1.0`。[9] 因此不要把 `pip install LittleSnowFox` 当成三平台可复现的安装步骤，也不要用 `--no-deps` 掩盖冲突。

- Python 脚本先用 `sys.executable` 确认解释器；R 的预处理用上面验证过的 `Rscript`；MATLAB 计算用 `-batch`。
- 真实案例以它自己的依赖、数据与预期输出为准。旧资料里的 `C:/...` 是作者机器上的路径，应改成你实际下载的位置；不需要覆盖系统 `site-packages` 才能跑三语言联调。

## 排错 {#troubleshooting}

| 看到的现象 | 先做什么 |
|:--|:--|
| `uv` 或 `Rscript` 无法识别 | 确认在本机 IDE 终端，不是远程或 WSL 工作区；安装后完全重开 IDE，必要时设置实际路径。 |
| Python 显示系统版本，不是 `.venv` 的版本 | 直接运行上面的 `.venv` 路径；不要用裸 `pip` 或假定另一个终端已激活。 |
| `License checkout failed` | 在相同用户和机器上先打开 MATLAB 完成登录/激活；网络许可证按机构说明连接。 |
| `MATLAB exited with status …` | 先运行本页的 `-batch` 版本检查；Windows 保留 `-wait`。失败日志以 MATLAB 自身报错为准。 |
| 案例包安装报 `pywinpty` 或 `twine` 错 | 这是旧包依赖问题，不是 AGY 配置问题。单独运行不依赖这些包的联调脚本。 |

## Sources

[1] https://antigravity.google/docs/getting-started

[2] https://docs.astral.sh/uv/concepts/python-versions

[3] https://cran.r-project.org/doc/manuals/r-release/R-admin.html

[4] https://www.mathworks.com/help/matlab/ref/matlabwindows.html

[5] https://www.mathworks.com/help/matlab/ref/matlablinux.html

[6] https://www.mathworks.com/help/matlab/ref/matlabmacos.html

[7] https://pypi.org/pypi/LittleSnowFox/json

[8] https://pypi.org/pypi/pywinpty/2.0.13/json

[9] https://pypi.org/pypi/twine/5.1.0/json

</div>

[1]: https://antigravity.google/docs/getting-started
[2]: https://docs.astral.sh/uv/concepts/python-versions
[3]: https://cran.r-project.org/doc/manuals/r-release/R-admin.html
[4]: https://www.mathworks.com/help/matlab/ref/matlabwindows.html
[5]: https://www.mathworks.com/help/matlab/ref/matlablinux.html
[6]: https://www.mathworks.com/help/matlab/ref/matlabmacos.html
[7]: https://pypi.org/pypi/LittleSnowFox/json
[8]: https://pypi.org/pypi/pywinpty/2.0.13/json
[9]: https://pypi.org/pypi/twine/5.1.0/json
