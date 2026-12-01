---
title: "Run Python, MATLAB, and R in Antigravity IDE"
permalink: /categories/
layout: single
author_profile: true
toc: true
toc_label: "On this page"
toc_sticky: true
excerpt: "Set up Python, MATLAB, and R in one Antigravity workspace, then run a single command to check that they can exchange data."
---

<div lang="en" style="overflow-wrap: anywhere;" markdown="1">

Use one Antigravity IDE workspace to edit `.py`, `.m`, and `.R` files. The IDE does not include the three runtimes. The example below uses Python to launch MATLAB and R through their native command-line tools. It does not require MATLAB Engine, `rpy2`, or an MCP server.

If all three runtimes are already installed, [skip to the runtime check](#verify). For the original installation notes and dataset links, see the [legacy guide]({{ '/reference/installation-v1/' | relative_url }}).
{: .notice--info}

## 1. Install the IDE and runtimes {#install}

| Tool | What to install |
|:--|:--|
| Antigravity IDE | [Download the standalone editor](https://antigravity.google/download#antigravity-ide), not the `agy` CLI.[1] |
| Python | Install [uv](https://docs.astral.sh/uv/getting-started/installation/) to create the project's Python environment.[2] The legacy `LittleSnowFox` package requires Python 3.9. If you only want to run the runtime check, you can use a supported Python 3 release instead.[7] |
| MATLAB | Install and activate a licensed copy of [MATLAB](https://www.mathworks.com/downloads/). MATLAB Runtime cannot run the `matlab -batch` command used here.[4], [5], and [6] The original TOGGLE guide lists R2024a. No MATLAB toolboxes are needed for the runtime check. |
| R | Install [R from CRAN](https://cran.r-project.org/). The runtime check uses `Rscript` and does not require RStudio or extra R packages.[3] The original TOGGLE guide lists R 4.3.2. |

In Antigravity IDE, choose **File → Open Folder** and open your local TOGGLE repository (the folder containing `README.md`). Then choose **Terminal → New Terminal**. Run the commands below in that terminal, not in the IDE chat, the MATLAB Command Window, or the R console.

## 2. Configure the IDE terminal {#terminal}

Create a virtual environment in the project root:[2]

```sh
uv venv --python 3.9 --seed .venv
```

The commands below use the Python executable in `.venv` directly, so you do not need to activate the environment. If you use a Python editor extension, select that same executable with **Python: Select Interpreter**.

### Windows (PowerShell) {#windowspowershell}

```powershell
.\.venv\Scripts\python.exe --version
Get-Command matlab, Rscript
matlab -wait -batch "disp(version('-release'))"
Rscript --vanilla -e 'print(R.version.string)'
```

If the terminal cannot find MATLAB or R, set the corresponding variable below. Use the actual path to your executable; these are examples. You do not need to change the system `PATH`.

```powershell
$env:TOGGLE_MATLAB = 'C:\Program Files\MATLAB\R2024a\bin\matlab.exe'
$env:TOGGLE_RSCRIPT = 'C:\Program Files\R\R-4.3.2\bin\Rscript.exe'
```

To check an override, run `& $env:TOGGLE_MATLAB -wait -batch "disp(version('-release'))"` or `& $env:TOGGLE_RSCRIPT --vanilla -e 'print(R.version.string)'`. On Windows, `-wait` makes MATLAB return control to the caller only after it finishes.[4]

### macOS and Linux (Bash or Zsh) {#macos--linuxbash--zsh}

```sh
./.venv/bin/python --version
command -v matlab
command -v Rscript
matlab -batch "disp(version('-release'))"
Rscript --vanilla -e 'print(R.version.string)'
```

If a command is missing, set the corresponding variable to the full path of the installed executable. Use only the line you need and adjust the path for your installation.[5], [6]

```sh
# MATLAB on macOS
export TOGGLE_MATLAB='/Applications/MATLAB_R2024a.app/bin/matlab'
# MATLAB on Linux (instead of the line above)
export TOGGLE_MATLAB='/usr/local/MATLAB/R2024a/bin/matlab'
# Rscript, if it is not on PATH
export TOGGLE_RSCRIPT='/usr/local/bin/Rscript'
```

These overrides apply to the current terminal session. A new terminal opened by the Antigravity agent may not inherit them. If you add the installation directories to your system `PATH` instead, restart the IDE and check the paths again in its terminal.

## 3. Run the three-language check {#verify}

Run the command for your operating system from the repository root. If you do not have a checkout, save the [Python script]({{ '/assets/agy/check_runtimes.py' | relative_url }}), the [MATLAB function]({{ '/assets/agy/toggle_agy_smoke.m' | relative_url }}), and the [R script]({{ '/assets/agy/toggle_agy_smoke.R' | relative_url }}) in the same `assets/agy/` folder under your workspace root.

**Windows:**

```powershell
.\.venv\Scripts\python.exe assets/agy/check_runtimes.py
```

**macOS and Linux:**

```sh
./.venv/bin/python assets/agy/check_runtimes.py
```

Python writes `1, 2, 3` to a CSV file. MATLAB doubles the values, R computes their mean, and Python checks the result. The script stops at the first error and cleans up the temporary files. A successful run ends with:

```text
PASS: Python -> MATLAB -> R -> Python (mean = 4)
```

We ran this check in a Linux terminal with Python 3.9.25, MATLAB R2026a, and R 4.5.2. We did not run it on Windows or macOS or with the older runtime versions. It checks that the tools can exchange files; it does not download data or reproduce a TOGGLE analysis.

If you want the Antigravity agent to run the check, give it this instruction:

> In this local TOGGLE workspace, run `assets/agy/check_runtimes.py` using the Python executable in `.venv`. Report the runtime versions and the first error, if any. Do not install software, change system settings, or disable the sandbox.

If the agent cannot find a command, verify it in the IDE terminal first. Then check which environment and permissions the agent has.

## 4. Run a TOGGLE example {#toggle}

After the check passes, choose a [TOGGLE sample]({{ '/tags/' | relative_url }}) and follow its dependency and data instructions. The [legacy guide and dataset index]({{ '/reference/installation-v1/' | relative_url }}#5raw-data) list the Parallel Computing Toolbox and the Statistics and Machine Learning Toolbox for the original workflows. Run `ver` in MATLAB to list the toolboxes you have. Replace paths such as `C:/...` in older examples with your own data paths.

`LittleSnowFox` is not needed for the runtime check. The PyPI release `0.2.3.3` requires Python `>=3.9,<3.10` and pins `pywinpty==2.0.13`, which only publishes wheels for Windows x64.[7], [8] It also pins `twine==5.1.0`, a yanked PyPI release.[9] We could not resolve these dependencies with `uv` for Linux or a Windows target. Do not use `--no-deps` to suppress the failures.

## Troubleshooting {#troubleshooting}

| Symptom | What to check |
|:--|:--|
| `uv` or `Rscript` is not found | Make sure the IDE terminal is on the same machine where you installed the tools, not in a remote or WSL workspace. Restart the IDE after installation. For R, set `TOGGLE_RSCRIPT` if needed. |
| Python reports the system version | Run the `.venv` executable shown above. Use that executable with `-m pip` rather than a bare `pip` command if you need to install into that environment. |
| `License checkout failed` | Start MATLAB as the same user to check activation. If you use a network license, follow your institution's connection instructions. |
| `MATLAB exited with status …` | Run the `-batch` version check and inspect MATLAB's output. Keep `-wait` on Windows. |
| A sample install fails on `pywinpty` or `twine` | Run the standalone runtime check first. These dependencies belong to the legacy package, not to the IDE setup. |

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
