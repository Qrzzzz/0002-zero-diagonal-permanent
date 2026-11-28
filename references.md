# 文献与查重记录（0002 第一轮）

- **核查日期**：2026-11-26
- **检索入口与关键词**：Google Search、Taylor & Francis 出版方摘要页、arXiv、Yair Lavi 专题页、GitHub `1337isnot1337/solved-conjectures`；检索词包括 `"zero diagonal" doubly stochastic permanent minimum conjecture Minc`、`"conjecture 44" Minc permanent`、`"Burghduff" "Minimum permanents of doubly stochastic matrices with zero main diagonal"`、`"London" "Minc"`、`"permanent" "zero diagonal" doubly stochastic counterexample OR proof 2024 OR 2025 OR 2026`。

## 核查文献表

| 来源 | 支持的论断 | 核验状态与范围 |
| --- | --- | --- |
| H. Minc, *Theory of permanents 1982–1985*, Linear and Multilinear Algebra 21 (1987), 109–148. [DOI](https://doi.org/10.1080/03081088708817786) | 原出处，Conjecture 44（零迹双随机矩阵积和式在 $U_n$ 处取唯一极小值） | 书目信息已核对；原命题由 [Yair Lavi 专题页](https://yair-lavi.com/mincs-list/conjecture-44/index.html) 转录核实，未获取 1987 年原文全文 |
| D. London and H. Minc, *On the permanent of doubly stochastic matrices with zero diagonal*, Linear and Multilinear Algebra 24 (1989), 289–300. [DOI](https://doi.org/10.1080/03081088908817922) | 证明 $n \le 4$ 的全局极小值与唯一性 | 核对出版方索引与专题页引用，未获取原文全文 |
| H. Minc, *Minimum permanents of doubly stochastic matrices with prescribed zero entries on the main diagonal*, Linear Algebra Appl. 201 (1994), 135–154. [DOI](https://doi.org/10.1016/0024-3795(94)90111-2) | 研究主对角线部分指定零元的双随机矩阵面上的最小积和式 | 核对专题页书目引用，未获取原文全文 |
| J. B. Burghduff, *Minimum permanents of doubly stochastic matrices with zero main diagonal*, Linear and Multilinear Algebra 40 (1995), 125–140. [DOI](https://doi.org/10.1080/03081089508818428) | 证明 $U_n$ 在任意阶 $n$ 均为严格局部极小点 | 已核对出版方摘要（Taylor & Francis）；本轮 `PROOF.md` Theorem 1 给出其独立初等闭式证明 |
| Yair Lavi, [Minc’s list · Conjecture 44](https://yair-lavi.com/mincs-list/conjecture-44/index.html)（站点更新至 2026-11-04） | 确认原猜想状态为 **Open**；报告任意阶 Frobenius 球界 $\|A-U_n\|_F^2 \le \sqrt{2/n}+O(1/n)$、五阶薄球壳 $81/6400 < s^2 < 5/14$、不连通/单形面排除结果、以及五阶 $q \le 8$ 共 `25,834,874` 个有理网格穷举 | 已于 2026-11-26 完整阅读专题页正文；其中五阶 $q \le 8$ 穷举计数 `25,834,874` 已由本轮 `code/exp5b_extend_exact.cpp` 独立复现验证；其余理论界按该页报告引用，未独立核验其未公开证明 |
| `1337isnot1337/solved-conjectures`, [Issue #139: Minc’s list](https://github.com/1337isnot1337/solved-conjectures/issues/139)（更新至 2026-11-20） | 确认一般情形仍开放；报告 $n \ge 4$ 时零对角面上不存在径向单调中心（radial monotonicity fails），以及与对角线不相交矩形内扰动的严格支配定理 | 已核对搜索返回的 2026-11-20 评论摘录；径向非单调现象已由本轮 `code/exp6_kkt_and_high_n.cpp` 在 $n=5,6,7$ 上独立计算复现 |

## 查重结论

截至 2026-11-26，未发现针对 $n \ge 5$ 的公开完整证明或有效反例，问题仍处于开放状态。

## 第三轮与第四轮补充文献与查重更新（2026-11-26）

| 来源 | 支持的论断 | 核验状态与范围 |
| --- | --- | --- |
| L. Gurvits, *Van der Waerden/Schrijver–Valiant like conjectures and stable (aka hyperbolic) homogeneous polynomials: one theorem for all*, Electron. J. Combin. 15(1) (2008), R66. [arXiv:0711.3496](https://arxiv.org/abs/0711.3496) | 实稳定齐次多项式容量下界（第三轮 Theorem R3-1/R3-2 与第四轮 Proposition 1.2 核心外引定理） | 已核对定理表述与适用条件；第四轮全 $\mathcal{D}_5$ 外部界仅需 4 次 van der Waerden 特例 |
| H. Peyrl & P. A. Parrilo, *Computing sum of squares decompositions with rational coefficients*, Theoretical Computer Science 409(2) (2008), 269–281. [DOI](https://doi.org/10.1016/j.tcs.2008.09.025) | 精确有理 SOS 投影重建与整数正定认证框架（第四轮 Theorem R4-1 方法基础） | 标准已发表方法，本轮采用其整数 Cholesky–Gershgorin 严格对角占优变体 |
| Yair Lavi, [Minc's list 主表](https://yair-lavi.com/mincs-list/)（2026-11-04 更新）与 [Issue #139](https://github.com/1337isnot1337/solved-conjectures/issues/139)（2026-11-21 更新） | 2026-11-26 查重确认：公开文献中 Conjecture 44 仍仅已知 $n \le 4$，尚无公开的 $n = 5$ 完整证明 | 已于第四轮重新检索核验；本轮 $n = 5$ 完整证明定位为候选新证明（待人工审稿） |

## 2026-11-26 · 五阶证明追加审计的文献核验

- [Cheon 与 Wanless，*An update on Minc’s survey of open problems involving permanents*](https://users.monash.edu.au/~iwanless/papers/permsurveyLAA.pdf)，Linear Algebra and its Applications 403 (2005), 314–342，DOI 10.1016/j.laa.2005.02.030。查阅作者托管的全文，第 334 页 Conjecture 44 转录了原题的零迹条件和唯一性。非负矩阵的零迹等价于零对角。原始出处仍为 Minc (1987)，本轮 DOI 出版方页面返回 HTTP 403，未取得全文。
- [Gurvits，arXiv:0711.3496v2](https://arxiv.org/pdf/0711.3496#page=8)，查阅全文的 §2 定义与 Corollary 2.5，核对同次同变量数、非负系数及右半平面稳定条件。应用于 $q_j$ 时，容量系数为 $4!/4^4$。
- [London 与 Minc (1989)](https://doi.org/10.1080/03081088908817922) 的出版方摘要确认 $n\le4$ 的全局最小值与唯一性。[Burghduff (1995)](https://doi.org/10.1080/03081089508818428) 的出版方摘要确认 $U_n$ 的严格局部极小，书目信息为卷 40 第 2 期，125–140 页。
- 查询词包括 `"Conjecture 44" "zero diagonal" permanent`、`"zero trace" permanent minimum "n = 5" Minc`、`site:arxiv.org permanent "zero main diagonal" doubly stochastic minimum` 和原论文 DOI。专题页仍列出五阶薄壳和 $q\le8$ 的网格验证。本轮检索未定位到先行的五阶全域证明，原创性待确认。[Lavi 专题页](https://yair-lavi.com/mincs-list/conjecture-44/index.html)

## 第五轮补充文献（2026-11-26）

| 来源 | 支持的论断 | 核验状态与范围 |
| --- | --- | --- |
| K. Gatermann & P. A. Parrilo, *Symmetry groups, semidefinite programs, and sums of squares*, J. Pure Appl. Algebra 192(1–3) (2004), 95–128. [DOI](https://doi.org/10.1016/j.jpaa.2003.12.011) | 有限群表示论对称约化 SOS 与块对角化理论（第五轮 $S_6 \times \mathbb{Z}_2$ 约化框架基础） | 标准已发表方法；本轮最终证书经 Reynolds 平均与纯 `Fraction` $LDL^T$ 验证，验证器无需依赖表示论定理 |
| J. D. Dixon, *Exact solution of linear equations using $p$-adic expansions*, Numer. Math. 40(1) (1982), 137–141. [DOI](https://doi.org/10.1007/BF01459082) | 整数矩阵线性系统 $p$-adic 精确有理求解（第五轮 $212\times 212$ 精确证书重建算法） | 标准算法；结果由 `verify_round5.py` 直接代回精确校验 |


### 第六轮与第七轮新增参考文献（已迁入 `round6/` 与 `round7/`）
- S. M. Rump, *Verification methods: Rigorous results using floating-point arithmetic*, Acta Numerica **19** (2010), 287–449.（R6/R7 Krawczyk–Rump 严格定向舍入残差包络理论基础，见 `round6/references.md`）
- E. Friedgut, *Hypergraphs, entropy, and inequalities*, American Mathematical Monthly **111** (2004), 749–760.（R7/R8 高次广义 Hölder 不等式基础，见 `round7/references.md`）

### 第八轮与第九轮新增参考文献
- E. A. Carlen, E. H. Lieb, and M. Loss, *An inequality of Hadamard type for permanents*, Methods and Applications of Analysis **13** (2006), 1–17. [arXiv:math/0508096](https://arxiv.org/abs/math/0508096)
- A. Barvinok, *Computing the permanent of (some) complex matrices*, Foundations of Computational Mathematics **16** (2016), 329–342.
- 第八轮与第九轮完整说明见 `round8/references.md`、`round9/PROOF_FIXES.md` 与 `round9/REPORT.md`。

## 第十轮补充文献（2026-11-28）

- J. Bennett、A. Carbery、M. Christ、T. Tao，*The Brascamp–Lieb inequalities: finiteness, structure, and extremals*。查阅 arXiv v5 的书目信息与热流方法。R10-1 写出了所用高斯收缩形式的 Ornstein–Uhlenbeck 证明，适用于本轮二维标准化投影。 [arXiv:math/0505065v5](https://arxiv.org/abs/math/0505065v5)
- L. Gurvits，*Van der Waerden / Schrijver–Valiant like conjectures and stable (aka hyperbolic) homogeneous polynomials: one theorem for all*。核对 v2 的非负系数、齐次且同次数同变量数、右半平面稳定，以及从容量到乘积系数的系数。R10-2 引用 $v_{n-k}\operatorname{Cap}(q_T)$ 形式。 [arXiv:0711.3496v2](https://arxiv.org/abs/0711.3496v2)
- E. A. Carlen、E. H. Lieb、M. Loss，*An inequality of Hadamard type for permanents*。核对复矩阵列范数不等式，R10-4 取转置得到行范数版本，再取复 Cauchy 系数界。 [arXiv:math/0508096](https://arxiv.org/abs/math/0508096)
- P. McCullagh，*An asymptotic approximation for the permanent of a doubly stochastic matrix*，2012。核对 §3 的 moderate-deviation 假设及 §4.1–4.2 的零行列和展开。R10 在限制低阶时使用同类分拆展开，高阶界另用高斯方法，结论无需其矩条件。 [作者全文](https://www.stat.uchicago.edu/~pmcc/pubs/dspermanent.pdf)
- Y. Lavi 的专题页仍列原问题为开放，记录 Burghduff 的任意阶严格局部极小，以及作者报告的更强 $s^2\le\sqrt{2/n}+O(1/n)$ 外界。R10-2 采用仓库内独立推导的较弱外界获得显式常数。检索词包括 “Minc conjecture 44 sufficiently large n”、 “zero diagonal permanent Frobenius local radius” 和 “permanent moderate deviation”。本轮未定位到同一充分大阶结论的公开全文，原创性待核查。 [专题页](https://yair-lavi.com/mincs-list/conjecture-44/index.html)

## 第十一轮补充文献（2026-11-28）

- 再次核对题意和相关进展，检索 “Minc conjecture 44 zero diagonal doubly stochastic permanent large order”、 “minimum permanent zero diagonal doubly stochastic circulant matrices” 及秩一扰动。Y. Lavi 的专题页报告更强的渐近外界 $s^2\le\sqrt{2/n}+O(n^{-1})$，并仍将完整猜想列为开放。本轮给出可独立复核的 $O(n^{-1/3})$ 外界及其显式大阶闭合，原创性仍待核实。 [专题页](https://yair-lavi.com/mincs-list/conjecture-44/index.html)
- H. Minc，*On permanents of circulants*，Pacific Journal of Mathematics **42** (1972), 477–484。查到作者论文关于若干特定跳步的双随机循环矩阵积和式界。本轮处理 8、9 阶任意非对角循环权重，以及非循环的群平移矩阵。 [期刊全文](https://msp.org/pjm/1972/42-2/pjm-v42-n2-p15-p.pdf)
- B. D. McKay、A. Meynert、W. Myrvold，*Small Latin squares, quasigroups, and loops*，J. Combin. Designs **15** (2007)，98–119。用于估算更一般的分解族枚举规模。当前系数证书只用七个群的乘法表，未使用拉丁方数据集。 [DOI](https://doi.org/10.1002/jcd.20105)
- 多列容量步骤继续使用 Gurvits 的 [v2 容量系数界](https://arxiv.org/abs/0711.3496v2)，投影邻域使用复矩阵的 [Carlen–Lieb–Loss 界](https://arxiv.org/abs/math/0508096)。适用条件与 R10 一致。

## 第十二轮补充文献（2026-11-29）

- 复查本题的零对角定义与唯一性量词。检索 “Minc Conjecture 44 zero diagonal doubly stochastic permanent n=8 proof” 和有关稳定多项式容量的精细下界。本轮八阶证书使用仓库 R9/R10 的外界；公开题目页仍列一般情形为开放，八阶成果的原创性和外部审查均待独立核实。 [题目与文献索引](https://yair-lavi.com/mincs-list/conjecture-44/index.html)
- 对称 Gram 方法沿用 Gatermann 与 Parrilo 的有限群约化框架和 R9 的精确 Molien 维数检查。新证书的右逆检验采用有界点积舍入误差、Neumann 级数和整数合同严格对角占优。 [对称 SOS 原文](https://doi.org/10.1016/j.jpaa.2003.12.011)
