# Paira 0.5.2　一维 X 射线数据归约
2026-12-13 · 独立开发入口 · 相同输入重放

## 参考实现
- [GSAS-II 官方手册 5.9.1](https://advancedphotonsource.github.io/GSAS-II-tutorials/docs/GSASII-help.pdf#page=97) 介绍高 Q 尺度、平坦本底、背景比例与 Ruland 参数的设置。优化区间应低于真实最近邻原子间距。
- [GSAS-II 源码](https://github.com/AdvancedPhotonSource/GSAS-II/blob/main/GSASII/GSASIIpwd.py) 与本机 v5839 审计对照。实算版本以本机为准。CalcPDF 从第 301 行起，OptimizePDF 和 SetupPDFEval 从第 572 和 608 行起。GSASIIpwdGUI.py 第 9696、9721 行及 GSASIIfiles.py 第 1333 行分别涉及计算范围与导出头。两份本地项目的四类导出均逐字节复现，参数及消融见 gsas-audit。
- [Glassure 理论](https://glassure.readthedocs.io/en/latest/theory.html) 用于 KMN 和 Faber–Ziman 基线。[Juhás 等 2013](https://www.diffpy.org/doc/pdfgetx/Juhas-jac-2013.pdf) 和 [PDFgetX3 参数](https://www.diffpy.org/doc/pdfgetx/2.4.0/options.html) 提示平滑校正与最短有效距离的关系。本版本独立实现受限的偶次多项式，不依赖 PDFgetX3。单质参考密度来自 [xraylib](https://github.com/tschoonj/xraylib/wiki/The-xraylib-API-list-of-all-functions) 4.3.0 的 ElementDensity，保留三位有效数字。
- [实测样品和测量背景](https://www.diffpy.org/doc/pdfgetx/2.4.0/tutorial.html) 来自 APS 6ID-D 的镍粉及空管数据。没有使用库内示例替换本次输入。

## 新旧算法
旧版按真实 Q 网格扣空管后，使用 Glassure 的 Brown–Hubbell 因子、非相干项、KMN（衰减 0.001）与 Faber–Ziman 定义，对有限 Q 直接积分。GSAS-II 实例另作圆柱吸收、极化、探测器倾角、Ruland 权重及异常散射，均匀 Q 插值后进行高 Q 两次尺度校正和 FFT。两者低 Q 处理与窗函数亦不同。

本次保留原有散射因子和有限 Q 积分。仅在单一非轻元素、高 Q 充分且旧法存在偏差时，测试额外的常数本底和高 Q 两步定标。没有可靠几何及响应时不把模板值当实测值。高 Q 自散射与低 r 斜率都参与选择，未以 GSAS-II 曲线、结构精修 Rw 或结构参数为优化目标。

1. 只用实测范围。末端连续至少八个零视为潜在补零，超限请求停止。角度转 Q 后，取变换区间内 Q≥0.75 Qmax 的点，用梯形权重求平均。选用 0.02 至 0.80 Å 估计常数项，0.82 至 1.16 Å 作相邻区间检查。两者均来自同一次扫描。
2. 记空管扣除后净强度为 I，额外常数项为 b，非相干项为 C。k = mean(⟨f²⟩+C) / mean(I−b)。S₀ = 1 + [k(I−b)−C−⟨f²⟩]/⟨f⟩²。S₁ = S₀ / mean(S₀)。均值仅取上面的高 Q 区间。额外常数项在 [0, 0.90 min(I)] 内，最小化估计区 G(r)+4πρr 的均方，ρ 为原子数密度。将无法独立辨别的平坦项与最低值比例合为一个可追溯量。
3. 用 Q/Qmax 的 2、4、6 次幂对 S₁ 的低频偏差做最小二乘试算，保留 pπ/Qmax≤0.8 的项，至少两项才试。各项共用同一个低 r 估计区。只接受最大改动不超过 0.15、S 非负、估计区再改善 15%、相邻检查区和高 Q 均方根偏差均改善、高 Q 偏差低于 3% 的方案。pπ/Qmax 是工程限幅，不能保证更高 r 无泄漏。
4. 全部 r 都由校正后的 F(Q)=Q[S(Q)−1] 正弦积分生成。未覆盖低 r 实测变换值。导出的 Q 空间 CSV 保留扣除空管与额外平坦项后的强度。运行 JSON 记录强度尺度、二次除数、幂次、系数和评估值。

## 自动校正边界
Qmin≤1、Qmax≥18 Å⁻¹，至少 300 个点，高 Q 区间至少 60 点，最大点距不超过 0.15 Å⁻¹。无窗，扣本底强度为正。初始高 Q 均值相对 1 偏差至少 4%，估计区均方根偏差至少 1 Å⁻²。平坦项试算须避开上界，低 r 估计区改善至少 15%，相邻检查区恶化不超过 5%，高 Q 均方根不升。其余有效输入回退原 KMN，可在高级参数指定 kmn。以上是当前开发版工程门槛，尚未经广泛跨仪器标定。

快捷上传只读白名单参数。cfg 支持 DEFAULT 中的 X 射线 twotheta 或 QA，instprm 支持 PXC 单波长。只在用户上传的文件里匹配背景，不解析外部路径。没有明确测量依据不猜波长或截止 Q。参考密度仅对列出的单质使用，样品状态不同应核对。背景倍率缺省 1。快捷精修限制在 20 Å，归约可保留更宽范围。修改精修或归约再运行会更新 HTML 快照。重新归约不沿用旧下游精修结论。

## 实验边界
同一镍粉用于排错和验收。相同 926 点、四自由参数，Rw 由 0.19471669 到 0.11452392。两条 G(r) 不同，不能由此声称结构准确率提升 41%。独立镍粉示例和玻璃均沿用 KMN，仅验证未改动已有输出。后续需单独验证不同仪器、含轻元素样品、多组分、近吸收边与相分数定量。

## 复验

以上数据为开发阶段的对照记录。公开示例、自检及可选复算材料见 [README](../README.md)。
