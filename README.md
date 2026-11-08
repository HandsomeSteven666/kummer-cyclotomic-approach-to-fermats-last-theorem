# A Kummer–Cyclotomic Approach to Fermat's Last Theorem

沿库默尔路线研究费马大定理。目标是用圆分域中的理想类、单位和下降法构建覆盖全部指数的独立证明。手稿注明所用的标准定理，不以已有完整证明为输入。目前仍是研究手稿，尚未得到对任意指数的完整证明。

| 从这里读起 | 内容 |
| --- | --- |
| [主手稿](KUMMER_PROOF_WORKING.md) | 指数约化、指数 4 的下降、圆分因子分解和正则素数路线 |
| [研究状态](RESEARCH_STATUS.md) | 各个结论的证明范围、所用基础与待解决的问题 |
| [素数指数至 10,000 的有界证明](research/BOUNDED_CYCLOTOMIC_PROOF_10000.md) | 在文中所列基础下，用可复算的有限证书处理两种情形 |
| [素数指数小于 163,577,356 的文献辅助界](research/SECOND_CASE_SMALL_PRIME_DETECTION.md) | 将发表的圆分单位检验与本地最小分裂素数扫描接到第二情形下降，再与第一情形有限筛合并 |
| [素数指数至 500,000 的文献辅助界](research/SECOND_CASE_SPARSE_DEPTH.md) | 采用发表的不规则对与实子域类数检验，重新核对第二情形的全部深度残值 |
| [第一情形至 10,000,000](research/FIRST_CASE_FOURTH_TEICH_LIFT.md) | 在第一情形必要条件下，用两套筛在本项目内核验这一范围 |
| [第一情形的文献辅助有限界](research/FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md) | 将本项目的推导与发表的有限算术筛相接，覆盖素数指数 \(p<6.7\cdot10^{15}\) |
| [第一情形的高指标结式](research/FIRST_CASE_CUMULANT_RESULTANTS.md) | 对假想反例强制高不规则指标；六点轨道在素数指数大于 151 时强制 75 个连续指标 |
| [第一情形的结式计数](research/FIRST_CASE_CUMULANT_INCIDENCE.md) | 对假想反例，在密度一素数的近平方根尺度高端区间强制几乎全部指标不规则 |
| [第一情形的支撑平移](research/FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md) | 用低指标正则性迫使许多指定负类群分量的阶被 \(p^2\) 整除 |
| [第一情形的 Bernoulli 系数矩阵](research/FIRST_CASE_SUPPORT_BERNOULLI_KERNEL.md) | 用完整平移反演和正则字符约束跨过低端不规则指标 |
| [第二情形的条件下降](research/HISTORICAL_DESCENT_CONDITIONAL.md) | 明确一般下降需要的类群与深层单位条件 |
| [第二情形的两比值辅助筛](research/SECOND_CASE_CUSP_AND_TWO_RATIO_SEEDS.md) | 结合零坐标字符与两组圆分因子的对称性，验证四条原筛排除的辅助检测行 |
| [第二情形的辅助素数界](research/SECOND_CASE_SHIFT_DETERMINANT_BOUND.md) | 证明平方量级的两比值筛，并给出密度一素数上的条件支撑下界 |

第一情形指素数指数不整除假想原始解的任何变量。第二情形指它整除其中一个变量。一般第一情形尚无统一矛盾。第二情形已有全指数的条件下降，前提是实子域类数条件及指定 Dedekind ζ 函数的广义黎曼假设。

`research/` 中的 Markdown 是各专题的推导和文献核对；Python、C++ 源文件用于复算，JSON 保存数值证书与核验记录。`research/lean/` 中的 Lean 源文件与检查记录覆盖选定的有限算术引理。它们仅对应手稿的局部步骤。可在仓库根目录运行以下两条命令，复算高指标结式并查看生成的证书；第一条命令会在本地重写相应 JSON：

```sh
python research/first_case_cumulant_resultant_checks.py
git diff -- research/first_case_cumulant_resultant_checks.json
```

外部资料见[文献综述](research/LITERATURE_REVIEW.md)与[形式化项目核对笔记](research/FORMAL_SOURCE_AUDIT.md)。其中 [isomorphic-ai/fermat 的参考版本](https://github.com/isomorphic-ai/fermat/tree/07b35d10984632caa14b1af26ec5dec2363ee920)可通过固定提交查阅。
