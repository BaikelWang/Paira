# Paira

An automated atomic pair distribution function (PDF) analysis platform for total scattering data reduction, crystal structure identification, structural refinement, multiphase analysis, and in situ structural evolution tracking.

**Paira 0.6.25 · 原子对分布函数分析**

上传总散射数据或已有的 G(r)，Paira 根据文件选择分析流程。缺少关键实验条件时会提示补充。完成后可查看拟合曲线、残差与实际参数，导出包含图表和判断依据的 HTML 报告。

![Paira 一键分析入口和可离线运行的示例](docs/workbench.png)

## 用同一份镍粉数据试两次

1. 选择 **金属镍**，使用实测 G(r) 和配套结构自动精修。在本次 Linux 测试中，拟合区间为 1.50–19.99 Å，得到 **Rw = 7.005%**，晶格常数 **a = 3.53159 Å**。
2. 选择 **镍的结构检索**，只提供同一条曲线和元素 Ni。面心立方镍在内置参考库中排名第一。单个候选排名靠前，仍需结合实验条件和其他模型判断。
3. 在 **分析报告** 中导出两份 HTML，对照实验曲线、计算曲线和残差。两次计算共用一份观测数据，不能视为两次独立验证。

![镍粉 G(r) 的实测峰表、模型距离与 Ni–Ni 峰归属](docs/peaks.png)

图中第一峰在约 2.49 Å。Ni–Ni 的贡献比例描述当前结构模型对该峰的解释，无法直接读出配位数或相含量。

## 分析范围

| 实验输入 | 分析与输出 |
| --- | --- |
| 二维探测器图像、标样或几何参数 | 使用 pyFAI 进行几何标定和方位积分，查看环位置与一维曲线。需另装二维环境 |
| 一维散射强度、样品组成、实验条件与适用的本底 | 通过 Glassure 和有限 Q 正弦变换得到 S(Q)、F(Q)、G(r)，检查背景与截断影响 |
| G(r) 和 CIF 或 PDFfit 结构 | 使用 DiffPy PDFfit2 自动精修，检查局部失配、结构约束和留出区间误差。可导出主图结构的 P1 CIF |
| G(r) 和元素种类 | 在内置 103 个参考结构中筛选候选，比较单相与双相模型。证据不足时保留候选，暂不报告质量分数 |
| G(r) 和多个候选 CIF | 比较最多三个上传结构的组合，可加入实测基底或非晶参考，检查原子对贡献及重叠峰 |
| 多份 G(r) | 生成叠图、差谱和峰匹配表，比较峰位、强度、宽度及未匹配峰 |
| 整组原位或变温数据 | 逐帧处理、生成热图，标记可能发生变化的区间，导出 ZIP |

候选排序取决于参考库的覆盖范围。低 Rw 只能说明当前模型在指定区间内拟合较好。判定未知相、相变或相含量时，请结合仪器标定、样品组成和独立实验依据。

## 本地运行

推荐在 Linux 上使用 **Python 3.12**。主环境需要 GNU GSL 开发文件和 C++ 编译工具。请先安装对应的系统包，如 Debian 或 Ubuntu 的 `libgsl-dev`、`build-essential`，以及 Python 3.12 的开发头文件和 venv 支持。

```bash
git clone https://github.com/BaikelWang/Paira.git
cd Paira
python3.12 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -r requirements.txt
./start.sh
```

浏览器打开 [http://127.0.0.1:8789](http://127.0.0.1:8789)。可用 `./start.sh --port 8790` 更换端口，或用 `PAIRA_PYTHON` 指定已有环境的 Python 绝对路径。服务只监听本机回环地址。序列作业默认保存在 `.runtime/sequence`，可通过 `PDFAPP_SEQUENCE_HOME` 更改目录。

### 可选的 COD 理论谱库

默认使用随仓库提供的参考结构，检索时需要元素种类。持有兼容的 `cod-33765-q25-20261215-v1` 快照时，可将环境变量 `PAIRA_THEORY_DIR` 设为其中 `catalog` 目录的绝对路径，再启动服务。启动时会检查清单和文件指纹。页脚显示当前使用的库。

这套外部快照包含 33,173 条 X 射线理论谱，支持扩大检索范围和在满足条件时根据残差寻找缺失物相。仓库不含该快照。未配置时仍可上传结构做联合比较，未执行的残差检索会明确标注。

### 可选的二维图像环境

主程序与图像处理使用不同版本的 NumPy。请在独立环境安装二维依赖，并在启动服务的终端设置解释器路径。

```bash
python3.12 -m venv .venv-imaging
.venv-imaging/bin/python -m pip install -r requirements-imaging.txt
export PDFAPP_IMAGING_PYTHON="$PWD/.venv-imaging/bin/python"
./start.sh
```

## 验证与复算

自检启动临时本地服务，使用仓库中的实测数据，无需另行下载样品。

```bash
# 归约、重复本底拦截、镍粉精修与候选检索
.venv/bin/python tests/check_public.py

# 组分、展宽、实验参数、模型适配、任务队列和可选谱库
for name in components contact_width missing_conditions model_review release; do
  .venv/bin/python -m "tests.check_$name" || break
done

# 另测 LaB₆ 图像预览、模型比较、17 帧 SrFe₂As₂ 序列、热图与 ZIP
PDFAPP_IMAGING_PYTHON="$PWD/.venv-imaging/bin/python" \
  .venv/bin/python tests/check_public.py --full-check
```

公开版自检使用内置参考库。版本验证使用已配置的 Linux 计算环境。依赖清单列出主要包的实测版本。其余开发回归脚本可能还需要外部实验数据或浏览器环境。

## 开发入口

| 想修改的部分 | 从这里开始 |
| --- | --- |
| 上传、参数、结果与报告 | [页面](pdfapp/static/index.html) · [交互](pdfapp/static/app.js) · [导出](pdfapp/static/report-workbench.js) |
| API 和实验参数检查 | [HTTP 服务](pdfapp/__main__.py) · [任务分发](pdfapp/worker.py) · [参数与来源](pdfapp/experiment.py) |
| 标定与归约 | [二维积分](pdfapp/imaging.py) · [一维归约](pdfapp/reduction.py) · [背景与幅值](pdfapp/balance.py) |
| 精修与判相 | [参数选择](pdfapp/automatic.py) · [PDFfit2](pdfapp/refinement.py) · [联合精修](pdfapp/joint_fit.py) · [缺相检索](pdfapp/discovery.py) |
| 检索、峰归属与对比 | [内置参考库](pdfapp/search.py) · [理论谱库](pdfapp/theory.py) · [峰归属](pdfapp/attribution.py) · [多样品](pdfapp/comparison.py) · [序列](pdfapp/sequence.py) |

## 数据与方法

- [随附样例、可选输入与数据许可](demo_inputs/README.md) · [候选结构清单及逐项来源](pdfapp/catalog/manifest.json) · [结构与依赖说明](pdfapp/catalog/LICENSE-SOURCES.md)
- [一维数据归约](docs/reduction-0.5.2.md) · [自动结构精修](docs/automatic-0.5.3.md)
