# M2 扩展结构来源

本页记录 M2 阶段的三个结构来源。当前版本以 [主清单](../catalog/manifest.json) 为准。本目录的兼容清单为空，自动拟合时不下载结构或测试数据。

| 文件 | 来源 |
| --- | --- |
| `sno2_cassiterite.cif` | COD 9009082，保留原始文献与数据署名，从锁定的开源镜像下载。[原记录](https://www.crystallography.net/cod/9009082.html) · [冻结镜像](https://raw.githubusercontent.com/cryos/avogadro/e1146f240b6d9fe5e2ffe267f334610dfe4467e1/crystals/oxides/SnO2-Cassiterite.cif) |
| `moo3_molybdite.cif` | COD 9009670，保留原始文献与数据署名，从同一锁定镜像下载。[原记录](https://www.crystallography.net/cod/9009670.html) · [冻结镜像](https://raw.githubusercontent.com/cryos/avogadro/e1146f240b6d9fe5e2ffe267f334610dfe4467e1/crystals/oxides/MoO3-Molybdite.cif) |
| `ca2s_gamma.cif` | 独立转写 Gobechiya 等报告的 Pbnm 晶胞、原子坐标和 ADP 数值，保留原作者与 AMCSD 0012409。[论文](https://doi.org/10.1134/S1063774508030073) · [公开晶体学数值](https://www.mindat.org/min-9574.html/min-49514.html) |

COD 数据采用 CC0。本扩展重建工具使用 Python 标准库，M2 数值计算沿用服务器已有的 NumPy、DiffPy PDFfit2、DiffPy Structure 与其依赖。[COD 许可说明](https://www.crystallography.net/cod/documents/topic/privacy/COD-privacy-GDPR.pdf)

Durham 教程中的实测 XYE 原始文件用于隔离验收，公开教程未注明再分发授权。教程链接的 ICSD 文件不纳入候选库。ALBA 原始数据按 CC BY 4.0 使用。[Durham 教程](https://topas.webspace.durham.ac.uk/tutorial_pdf_sno2/) · [ALBA 数据](https://doi.org/10.5281/zenodo.2593613)
