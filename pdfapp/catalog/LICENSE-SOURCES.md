# M1 候选结构和运行依赖

`manifest.json` 为每个 CIF 锁定 SHA-256、来源网址、来源类型和许可说明。候选结构在运行时只从该目录读取，不联网。互为对映体的石英或方石英在通常非共振原子 PDF 中具有相同原子对距离，对映体不会分别计为独立证据。

| 候选文件 | 数据来源与使用依据 |
| --- | --- |
| `ni_fcc.cif` | COD 9008476，Wyckoff。CIF 经固定版本的 crystals 镜像取得，保留原始署名。见 [COD CC0 说明](https://www.crystallography.net/cod/documents/topic/privacy/COD-privacy-GDPR.pdf) 和 [冻结镜像](https://raw.githubusercontent.com/LaurentRDC/crystals/350b729422eb9b29b0bf1b1b339f0b74a1989b0b/crystals/cifs/Ni.cif)。 |
| `ni_hcp.cif` | 已报道亚稳 HCP Ni。以已发表 Ni-HCP 晶胞和标准 HCP 原子位置自行编码；位移参数为模型起点。见 [实验相确认](https://www.nature.com/articles/s41467-025-67839-6) 和 [晶胞数值与来源](https://pubs.rsc.org/en/content/articlehtml/2023/tc/d3tc00257h)。 |
| `ni_bcc.cif` | BCC Ni 有低温 GaAs 外延薄膜证据，自行编码报道的晶胞和标准 BCC 位置。体相粉末模拟无法重建薄膜织构。见 [实验论文](https://doi.org/10.1103/PhysRevLett.94.137210)。 |
| `silica_quartz_a.cif` | COD 5000035，Will 等。冻结清单保留原始与衍生文件的两个哈希。原 CIF 中 Si 的 Wyckoff 3a 坐标按精确 (2/3) 恢复，PDF 采用中性元素散射。见 [冻结镜像](https://raw.githubusercontent.com/cryos/avogadro/e1146f240b6d9fe5e2ffe267f334610dfe4467e1/crystals/oxides/SiO2-Quartz-alpha.cif) 和 [COD CC0 说明](https://www.crystallography.net/cod/documents/topic/privacy/COD-privacy-GDPR.pdf)。 |
| `silica_quartz_b.cif` | COD 晶体结构，原 CIF 保留作者，编号见冻结清单。见 [冻结镜像](https://raw.githubusercontent.com/cryos/avogadro/e1146f240b6d9fe5e2ffe267f334610dfe4467e1/crystals/oxides/SiO2-Quartz-beta.cif) 和 [COD CC0 说明](https://www.crystallography.net/cod/documents/topic/privacy/COD-privacy-GDPR.pdf)。 |
| `silica_cristobalite.cif` | COD 晶体结构，原 CIF 保留作者，编号见冻结清单。见 [冻结镜像](https://raw.githubusercontent.com/cryos/avogadro/e1146f240b6d9fe5e2ffe267f334610dfe4467e1/crystals/oxides/SiO2-Cristobalite.cif) 和 [COD CC0 说明](https://www.crystallography.net/cod/documents/topic/privacy/COD-privacy-GDPR.pdf)。 |
| `silica_coesite.cif` | COD 晶体结构，原 CIF 保留作者，编号见冻结清单。见 [冻结镜像](https://raw.githubusercontent.com/cryos/avogadro/e1146f240b6d9fe5e2ffe267f334610dfe4467e1/crystals/oxides/SiO2-Coesite.cif) 和 [COD CC0 说明](https://www.crystallography.net/cod/documents/topic/privacy/COD-privacy-GDPR.pdf)。 |
| `silica_stishovite.cif` | COD 晶体结构，原 CIF 保留作者，编号见冻结清单。见 [冻结镜像](https://raw.githubusercontent.com/cryos/avogadro/e1146f240b6d9fe5e2ffe267f334610dfe4467e1/crystals/oxides/SiO2-Stishovite.cif) 和 [COD CC0 说明](https://www.crystallography.net/cod/documents/topic/privacy/COD-privacy-GDPR.pdf)。 |
| `ca2s_alpha.cif` | AFLOW Prototype Encyclopedia 的三方 α-Ca₂SiO₄，按 Apache-2.0 保留署名及本目录的许可原文。原型基于已发表的高温衍射研究。[原型页](https://aflow.org/p/DBUP/) · [AFLOW 项目许可证](https://github.com/aflow-org/aflow_prototype_encyclopedia/blob/main/LICENSE) |
| `ca2s_beta.cif` | 从 NIST 附录 A 独立编码 Jost、Ziemer 和 Seydel 的 β-Ca₂SiO₄ 晶体学数值，保留出版引用。[NIST 数值表](https://www.nist.gov/system/files/documents/2017/07/25/b02027.pdf#page=45) · [NIST 公共领域说明](https://www.nist.gov/nist-research-library/library-faqs) |
| `ca3s_r.cif` | 从 UTS 学位论文附录 A1.4 独立编码 Il’inets 等发表的晶胞、原子坐标和位移参数，六方轴表示 R3m。复用数值事实及原研究署名。[数值来源](https://opus.lib.uts.edu.au/bitstream/10453/20345/2020/02Whole.pdf#page=202) |
| `ca3s_t1.cif` | 从 UTS 学位论文附录 A1.1 独立编码 Golovastikov、Matveeva、Belov 的晶体结构数值，含 162 原子的三斜晶胞。复用数值事实及原研究署名。[数值来源](https://opus.lib.uts.edu.au/bitstream/10453/20345/2020/02Whole.pdf#page=192) |
| `cas_wollastonite.cif` | AFLOW Prototype Encyclopedia 的硅灰石结构，保留 Apache-2.0 许可及引用。[原型页](https://aflowlib.duke.edu/p/89U5/) · [AFLOW 项目许可证](https://github.com/aflow-org/aflow_prototype_encyclopedia/blob/main/LICENSE) |

## 独立复算

`tools/build_frozen_search_catalog.py` 从表列公开来源重建 CIF。下载后的源数据须和本目录清单哈希对照。该开发脚本使用 [Requests，Apache-2.0](https://github.com/psf/requests/blob/main/LICENSE) 和 [PyMuPDF，AGPLv3 或商业条款](https://pymupdf.io/licensing)，无需随分析服务部署。

`tools/verify_m1_search.py` 在已有 M1 归约收据上运行，归约资料及用于精修回归的 DiffPy 官方例程沿用各自的原始来源。分析服务的归约依赖另见 `evidence/m1-reduction/dependencies-and-data.md`。

| M1 检索和精修用的已安装依赖 | 许可证来源 |
| --- | --- |
| DiffPy PDFfit2 1.6.0 | [BSD 许可证和原作者](https://github.com/diffpy/diffpy.pdffit2/blob/main/docs/source/license.rst) |
| DiffPy Structure 3.4.0 与 DiffPy Utils 3.7.2 | [Structure 项目许可](https://github.com/diffpy/diffpy.structure/blob/main/LICENSE.rst) · [Utils 项目许可](https://github.com/diffpy/diffpy.utils/blob/main/LICENSE.rst)。已安装包的 `dist-info/licenses/` 含所用版本的 DANSE 等文件。 |
| NumPy 1.26.4 | [BSD-3-Clause 与捆绑依赖许可](https://github.com/numpy/numpy/blob/v1.26.4/LICENSE.txt) |
| PyCifRW 5.0.1 | [Python License Version 2](https://github.com/jamesrhester/pycifrw/blob/development/README.md) |
| GNU Scientific Library 2.7.1+dfsg-3 | [GNU GSL 许可信息](https://www.gnu.org/software/gsl/) 与服务器 Debian 包内的 `usr/share/doc/libgsl27/copyright`。 |
