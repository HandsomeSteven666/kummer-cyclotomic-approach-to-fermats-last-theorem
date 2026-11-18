# 当前未完成事项与最终验收

更新：2026-11-18。本文按证明依赖整理当前未闭合的任务；各专题中尚未证明的附属命题仍保留在原稿。下面的路线是替代或互补方案，并非要求先证明所有猜想才能完成 FLT。

## 最终目标

独立排除所有 n>2 的非零整数解 xⁿ+yⁿ=zⁿ。指数 4 与全部奇素数的两种情形必须闭合；不得将已有完整 FLT 证明作为输入。标准理论、外部部分定理、计算证书和额外假设必须区分。最终应有一份连贯证明、依赖清单和可追溯辅助材料。目前尚未达到。

## 仍需解决的主问题

| 任务 | 当前精确缺口 / 完成判据 | 主要入口 |
| --- | --- | --- |
| 1. 一般第一情形 | 已有局部多对数、轨道秩、互补乘积和短支撑判据；尚未证明每个实际素数谱都会触发矛盾。须在 p∤xyz 下得到无额外未证前提的全称排除。 | [等价必要系统](research/TRILOG_DEPENDENCY_AUDIT.md)、[短支撑](research/FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md)、[奇偶缺口](research/FIRST_CASE_PARITY_GAPS.md) |
| 2. 一般第二情形的严格下降 | 已有满足指定开根或检测条件的下降。须证明任意假想原始解均有合法步骤，后继保持下一步所需完整条件，且同一个良序量严格下降；仅构造一个后继不够。 | [条件历史下降](research/HISTORICAL_DESCENT_CONDITIONAL.md)、[一般共轭素理想下降](research/SECOND_CASE_CONJUGATE_PRIME_DESCENT.md)、[原域运输](research/BASE_IDEAL_TRANSPORT_AND_NORMAL_TOWER_FROBENIUS.md) |
| 3. 原二项式与不分歧类的耦合 | 原实范数比可以局部开根而全局不可开。须利用同一对原坐标及其有理性迫使所需类为零或碰撞，不能仅使用抽象的理想 p 次幂和局部条件。 | [最新障碍](research/DECOMPOSITION_GROUPS_AND_UNRAMIFIED_FACTOR_OBSTRUCTION.md)、[商方程与线性类](research/RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md) |
| 4. 主化与实类群输入 | 部分路线依赖 (P+)：p 不整除实子域类数，或依赖其指定分量消失。尚无任意 p 的证明；替代路线也须处理非主共同理想、根理想及其对偶根式。不能省略理想项。 | [一般根理想杯积](research/GENERAL_ROOT_IDEAL_CUP_CORRECTION.md)、[根理想类下降](research/SECOND_CASE_NORM_IDEAL_DESCENT.md)、[实类群分量筛](research/SECOND_CASE_RESIDUE_DEGREE_CLASS_FILTER.md) |
| 5. 深层单位 / 混合检测 | 深单位条件已转化为精确对数、Smith 深度及高指标 Bernoulli 条件；未统一排除深层零方向，也未证明每个方向都可由合格辅助符号补足。 | [深度桥梁](research/BERNOULLI_DEPTH_BRIDGE.md)、[指定提升数字](research/SECOND_ORDER_LIFT_DIGIT.md)、[混合判据](research/MIXED_DEPTH_RESIDUE_CRITERION.md) |
| 6. 真实杯积共同核 | 完整系统的不可见空间及多个条件消元已有论证。尚未普遍证明真实算术输入使共同核为零，或证明共同核中的剩余配置不能来自原二项式。抽象矩阵的秩或弱系统无解不能代替真实杯积。 | [完整联合杯积](research/GENERAL_JOINT_CUP_RADICAL.md)、[状态乘积边界](research/STATE_PRODUCT_IDENTITY_AND_CUP_RADICAL_LIMIT.md)、[复核稿](research/GENERAL_CYCLIC_CUP_RIGIDITY_AND_BLIND_SUBSPACE.md) |
| 7. 辅助素数的联合存在性 | 须在下降允许的大小、剩余次数和符号窗口内，同时满足整数起点、后继支撑保持与目标非零检测。正密度或不带大小界的存在性不足，单单位非零不推出靶非零。 | [共同检测漏靶](research/JOINT_HIGH_CONGRUENCE_QUOTIENT_AND_TARGET_GAP.md)、[原始饱和检测](research/PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md)、[共同 Artin 表示](research/JOINT_ARTIN_CHARACTERS_AND_CONDUCTOR_COST.md) |
| 8. 统一解析估计 | 现有绝对谱估计及普通凸性不足以进入所需窗口；有限能量、带符号计数和尾界的接口已建，仍缺真实算术的统一抵消或足够强的目标质量界。GRH 分支不是无条件完成。 | [绝对谱窗口](research/ABSOLUTE_SPECTRAL_BOUNDS_AND_SATURATION_WINDOW.md)、[目标项](research/LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md)、[局部计数接口](research/RIESZ_CORRELATION_KERNEL_AND_LOCAL_ARTIN_COUNTS.md)、[有限能量](research/EULER_SIEVE_MULTIPLIERS_AND_EFFECTIVE_ENERGY.md) |
| 9. 覆盖曲线的全局点集 | 范数覆盖、共同核扭曲及正则字符覆盖已有构造；尚未确定满足原坐标恢复条件的全部全局非尖点，或取得可迭代高度下降。局部处处有点与高深度相容性不能代替全局点集。 | [范数覆盖](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md)、[三组覆盖](research/THREE_PENCIL_REGULAR_CHARACTER_COVERS.md) |
| 10. 后继状态的额外保持性 | 坐标有理性、特殊 Galois 形状、单位缩放后深根及支撑检测不自动逐轮保持。若选用这些更强状态，须逐项证明输入推出后继；若只用一般历史状态，勿额外制造不必要前提。 | [有理性运输](research/GALOIS_STATE_AND_RATIONALITY.md)、[深恢复](research/DEEP_RESTORATION_TRANSFER.md)、[实根扩域](research/REAL_RADICAL_BASE_CHANGE_AND_CUSP_DEPTH.md) |
| 11. 当前正规塔的剩余结构问题 | 固定常数域 P_AB 是否及何时被具体塔吸收（η 的实际取值）尚未一般计算；p=7 不纳入 p≥11 的统一分块结论。若用于最终证明须分别处理。它们不等于消除原不分歧障碍。 | [任意层关系](research/ITERATED_BLOCK_RELATIONS_AND_UNIFORM_RATIONAL_RADICAL_RETENTION.md)、[第三层关系](research/THIRD_LAYER_DIAGONAL_RELATION_AND_ABELIAN_INTERSECTION.md) |
| 12. 汇总、独立审查与形式化 | 当前是专题稿群，未有覆盖全部指数的最终合订证明；采用的标准定理尚须形成最终统一依赖表。JSON 哈希完整性只验证材料未变，不能认证一般推导正确；Lean 仅验证部分有限步骤。 | [主稿](KUMMER_PROOF_WORKING.md)、[状态记录](RESEARCH_STATUS.md)、[文献](research/LITERATURE_REVIEW.md)、[形式化核对](research/FORMAL_SOURCE_AUDIT.md) |

附属问题（例如特定行列式的绝对值通式、个别杯积值和具体吸收层）按原稿保留；它们只有接通上述主问题时才成为最终证明的必要任务。全部专题可从 [手稿目录](MANUSCRIPT_INDEX.md)追溯。

## 已解决的旧接口，及不能再采用的捷径

- p≥11、固定下标 1、2、3 的全部有理起点独立性已在后续稿证明；早稿的这一前提不再是当前有理起点缺口。
- 第三层对角类的常数下降及任意层的有理根式零核已有后续论证；旧状态中的“第三层可能首次开有理 p 次根”已被处理。实际 η 的计算仍开放。
- r₀≡1 时，当前塔始终不含原非平凡、局部可开的不分歧根。继续加深同一塔不能自动恢复所需全局根；此结论不声称排除所有其他扩域构造，也不证明根理想永不主化。
- 局部完备域相同不推出全局数域相同；指数 37 的实际合成域见证展示差额。
- 圆分单位检测、单一符号非零、杯积图连通以及删去部分关系后的矩阵模式，都不能单独替代完整检测或状态碰撞。
- 扩域后的归一化支撑趋零、坐标高度有界、无限阶 Frobenius 与有限阿贝尔化均不构成现成矛盾：次数可能增长，原域理想支撑也未严格下降。
- 有限指数扫描、局部可实现参数、抽象配置及尖点生成的塔不等于全部指数证明，也不构成 FLT 的反例。

## 接续工作的最小有效交付

从第 3 项入手时，明确原始整数对、商方程及线性类零条件；写出拟新增关系，证明它确由原二项式来源推出，再检验它是否超出已有必要系统。成功后接入第 1 或第 2 项；失败则保存严格的反证或边界。最终须消去所有实际使用的未证前提，并分别闭合两种情形。
