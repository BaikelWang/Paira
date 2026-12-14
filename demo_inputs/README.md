# Paira 示例数据

## 随仓库提供

首页的两个镍示例分别演示有结构精修和无结构检索，共用同一份实测 G(r)。硅玻璃和 LaB₆ 可从高级参数与独立模块载入。

| 样品 | 文件与用途 | 来源和许可 |
| --- | --- | --- |
| 镍粉 | `example_cache/Ni-xray.gr`、`Ni.stru`，结构精修和检索 | [DiffPy PDFfit2 教程](https://www.diffpy.org/diffpy.pdffit2/) · [许可](../example_cache/LICENSE-DiffPy.rst) |
| 硅玻璃 | `example_cache/SiO2.xy`、`SiO2_bkg.xy`，一维强度和本底归约 | [Glassure](https://github.com/CPrescher/Glassure/tree/6c28c3d249412de8ec398e82a6f85965126badc1/tests/data) · [许可](../example_cache/LICENSE-Glassure.txt) |
| SrFe₂As₂ | `example_cache/m3-sequence/`，17 个实验帧、帧表和参考模型 | [Billinge Group 教程数据](https://github.com/Billingegroup/pdfttp_data/tree/d69451389fb04fd124378ead59f1a6718a68d403/ch07StructuralPhaseTransitions) · [许可](../example_cache/m3-sequence/LICENSE) |
| LaB₆ 标样 | `demo_inputs/*.edf`，原始探测器图像与可编辑的几何初值 | [ESRF 数据、署名和 CC BY 4.0](ESRF-LaB6-ATTRIBUTION.md) |

## 可选的外部样品

这些数据不随仓库分发。请按原始来源的许可获取和使用。代码按下列相对路径检测可选示例，并在读取时核对文件。普通用户也可直接上传自己的实验文件。

| 样品 | 从项目根目录开始的文件位置 | 来源 |
| --- | --- | --- |
| 氧化亚铜 | `demo_inputs/S03.gr` | [OSCARS / Bio-Sourced Concretes](https://app.momentum-transfer.com/database/entries/69c6c90b-321c-4ec3-980c-cb1ee0f1e871/) |
| 磷酸盐玻璃 | `demo_inputs/S47.gr` | [OSCARS / University of Surrey](https://app.momentum-transfer.com/database/entries/9c382f80-f99b-442b-a198-1be05e4af555/) |
| 氧化物混合样 | `example_cache/SnO2_2MoO3_dofr.xye` | [Durham / Diamond I15-1 教程](https://topas.webspace.durham.ac.uk/tutorial_pdf_sno2/) |
| 镍一维强度 | `webpdf/cases/01-Ni-synchrotron/original/` 下的 `Ni-08mm-600s.dat` 和 `Capi-600s.dat` | [WebPDF 原始数据和处理记录](../webpdf/cases/01-Ni-synchrotron/provenance.json) |
| 本底重复反例 | `example_cache/WebPDF-silica.xy` 和 `WebPDF-background.xy` | [WebPDF 教学文件](https://github.com/hirokiyamada1991/WebPDF/tree/d08366c19aaf224c2e12da87ad39482d60828b25/example_data) |

S03、S47 使用 OSCARS 数据条目的 CC BY-NC 4.0 许可。示例要求 0–60 Å 的特定数据片段，文件校验值见 [examples.py](../pdfapp/examples.py)。原始文件的字节可能与截取版本不同，此时可通过普通上传入口分析。

重复本底反例特意使用两个内容完全相同的文件，预期结果为拒绝归约。也可运行 `tests/check_public.py`，用随附硅玻璃曲线在内存中构造相同的错误输入。
