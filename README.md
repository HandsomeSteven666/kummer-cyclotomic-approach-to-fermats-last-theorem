# A Kummer–Cyclotomic Approach to Fermat's Last Theorem

沿库默尔路线研究费马大定理。目标是用圆分域中的理想类、单位和下降法构建覆盖全部指数的独立证明。手稿注明所用的标准定理，不以已有完整证明为输入。目前仍是研究手稿，尚未得到对任意指数的完整证明。

| 从这里读起 | 内容 |
| --- | --- |
| [研究交接](HANDOFF.md) | 最终目标、当前边界、接手顺序、核验方式及原仓库协作约定 |
| [当前未完成事项](OPEN_PROBLEMS.md) | 汇总两种情形及各条候选路线的真实缺口，区分已解决的旧接口 |
| [全部手稿目录](MANUSCRIPT_INDEX.md) | 按原文件名索引全部专题，保持原路径与证书引用 |
| [主手稿](KUMMER_PROOF_WORKING.md) | 指数约化、指数 4 的下降、圆分因子分解和正则素数路线 |
| [研究状态](RESEARCH_STATUS.md) | 各个结论的证明范围、所用基础与待解决的问题 |
| [分解群与原不分歧障碍的精确分离](research/DECOMPOSITION_GROUPS_AND_UNRAMIFIED_FACTOR_OBSTRUCTION.md) | p处分解群导群等于全局导群；仅p分歧时分解域就是所含Hilbert p类域；r≡1时原局部可开而全局不可开的根式始终留在塔外，给37的实际同完备域、合成后出现不分歧差额的见证 |
| [全部有理起点独立性与p处分歧](research/UNIFORM_RATIONAL_SEED_INDEPENDENCE_AND_LOCAL_CONDUCTORS.md) | 固定下标1、2、3，以二/四及四/八阶行列式证明全部Q_p参数首对独立，去掉整塔定理的独立性前提；算出首层导子并证明各正规层局部完全分歧、全局p上素数≤p²，r≡1时唯一 |
| [任意层分块关系与统一有理根式保持](research/ITERATED_BLOCK_RELATIONS_AND_UNIFORM_RATIONAL_RADICAL_RETENTION.md) | p≥11且首对类独立时，完整正规塔的阿贝尔部分固定于次数≤p⁴的域；有理起点整塔及并域零核；给所有层的次数公式，整塔至多一次吸收固定常数，无需把第三层逐轮类推 |
| [对角常数下降与第三层有理根式保持](research/DIAGONAL_CONSTANT_DESCENT_AND_THIRD_LAYER_RATIONAL_KERNEL.md) | 通用函数域反演与0纤维把对角根式限制为A、A−1的根，所有允许专门化均成立；闭合p≥11且首对类独立的有理起点第三层零核，无需计算巨大第二层数域中的实际对角类 |
| [第三层唯一对角关系与阿贝尔交](research/THIRD_LAYER_DIAGONAL_RELATION_AND_ABELIAN_INTERSECTION.md) | p≥11时跨分支外积秩精确p−1，底端控制证明全部第三层输入在第一点域阿贝尔闭包中恰有一条关系；给精确交域及次数候选，将新开有理根归约到第二层中的显式对角Kummer线 |
| [单个圆分单位修正与第二层阿贝尔化](research/SINGLE_CIRCULAR_UNIT_CORRECTION_AND_SECOND_LAYER_ABELIANIZATION.md) | 第二层点域正规闭包只比参数闭包多至多一个明确圆分单位根，第三层起自动相同，无需大常数饱和；求出第二层最大阿贝尔子域，并证明其保留全部有理开根障碍 |
| [首层分歧、反向纤维与有理根式核](research/FIRST_LAYER_RAMIFICATION_AND_RATIONAL_RADICAL_KERNEL.md) | 首层保留全部有理开根障碍，固定常数饱和恰抹去[p]；p≥11时该核在整塔及K上正规闭包保持；精确计算六素处分歧、三种域的驯根判别式及实际127处提升 |
| [祖先恢复、当前点域与高度](research/ODD_DEGREE_ANCESTOR_RECOVERY_AND_POINT_FIELDS.md) | 奇数次数消去参数的互反二次歧义；参数域p^n、当前点域p^(n+1)、全历史域p^(2n)，补常数后正规闭包相同；给实际有理参数2的准确49次模型与统一高度界 |
| [原域理想运输与正规塔的Frobenius](research/BASE_IDEAL_TRANSPORT_AND_NORMAL_TOWER_FROBENIUS.md) | 完整理想范数每步升为2p次幂，支撑推回原域后不减；保留源坐标得到次数p²、2p的对应，证明全分支正规塔每个p外剩余次数无界，并给显式增长下界 |
| [全组范数独立性与实际迭代支撑](research/JOINT_NORM_INDEPENDENCE_AND_ITERATED_SUPPORT.md) | 实际线性因子在阿贝尔闭包中满秩p−1，固定组h−1个范数比全部独立，使归一化可逐层次数p²迭代；实际塔的归一化支撑乘2/p、素理想数乘2p，区分相邻层p外不分歧与整塔仅p分歧 |
| [圆分常数归一化与精确费马对应](research/CIRCULAR_CENTERING_FERMAT_CORRESPONDENCE.md) | 保留 w/C 的实际偏差并构造新费马点；六个分支尖点深度降低 1，其余 p−6 个仍强制非阿贝尔下一步；给 p 外支撑运输、无最小正支撑量的实际点族及保持的全局单位终点 |
| [下一组范数的精确正规闭包与中心塔](research/NORM_ORBIT_NORMAL_CLOSURE_AND_MAXIMAL_CLASS.md) | 实际 Kummer 轨道秩恰为 p−3，正规闭包群阶 p^(p−1)、幂零类 p−2、导出长度 2；给明确逐层次数 p 根式及全分歧证明，并证明扩域本身不能恢复普通分支上的高因子 |
| [固定饱和后的第二步非阿贝尔障碍](research/SECOND_STEP_NONABELIAN_OBSTRUCTION.md) | 四次、八次字符证明互补局部类独立；以交换子和四次共轭轨道证明任意一对下一范数比在原局部域阿贝尔闭包中不可开根，固定阿贝尔饱和不能迭代 |
| [固定圆分单位扩张与第一步恢复](research/FIXED_CIRCULAR_SATURATION_AND_FIRST_SUCCESSOR.md) | 补齐特殊分支，整数起点自动满足固定饱和判据，使第一次后继重新定义不分歧且 p 处分裂的扩张；第二步的阿贝尔迭代已由后续范围定理排除 |
| [下一组实范数的强制分歧与范数消去](research/SUCCESSOR_NORM_RAMIFICATION_AND_NORM_COLLAPSE.md) | 对任意不同下标，开根后下一组范数比在大多数 p 分支上导子恰为 p−3；全部开根需分歧指数 p^(h−2−i(p))，取范数回原域则变成明确的圆分单位 p 次方 |
| [开实根式后的域结构与下降深度](research/REAL_RADICAL_BASE_CHANGE_AND_CUSP_DEPTH.md) | 证明 CM 扩张不能直接开非平凡实根式；实际开根后仅 1/p 的分支接近 1，计算实根域签名、素分解、判别式及 37 的五个精确归一化，定位扩域下降的保持性障碍 |
| [循环杯积与不可见空间复核](research/GENERAL_CYCLIC_CUP_RIGIDITY_AND_BLIND_SUBSPACE.md) | 汇编已有无主化精确核及完整杯积边界，以子空间表达二次消元；这些主要结论原见 11 月 13 日联合杯积与状态乘积稿，不重复计作突破 |
| [保持对合的杯积过滤下降](research/INVOLUTION_FILTERED_CUP_DESCENT.md) | 相对 Galois 对称性与可保持的过滤下降；模 8 分界仅针对弱系统，所列路径已在明确条件下由完整循环式排除 |
| [杯积系统的字符分块与连通共振](research/FOURIER_BLOCKS_AND_CONNECTED_CUP_RESONANCE.md) | 将全部下标的相减系统拆为二项式小矩阵；其连通路径共振可由额外循环式排除，不能当作完整杯积系统的障碍 |
| [杯积相对重建与一般有限锚点](research/FINITE_ANCHOR_CUP_RECONSTRUCTION.md) | 用反对称性重建不同靶投影的相对标量，给任意维锚点充分判据；在明确外部部分定理下，完成全部 p<1000、多不规则方向素数的这条第二情形分支 |
| [491 的实际杯积认证与下降闭合](research/ACTUAL_CUP_CERTIFICATION_FOR_491.md) | 重建两个秩 244 的配对关系矩阵，并以明确引用的 Sharifi 满射部分定理认证三个实际交叉值非零，闭合三锚点第二情形下降；未重证该外部定理，也不新增指数覆盖 |
| [多因子杯积的三锚点刚性](research/THREE_ANCHOR_CUP_RIGIDITY.md) | 联立多张奇数维反对称矩阵，使全部状态差同时消失；491 所需的指定杯积非零性已由后续实际认证稿在明确部分定理下落实 |
| [共同高同余检测与实际漏靶](research/JOINT_HIGH_CONGRUENCE_QUOTIENT_AND_TARGET_GAP.md) | 将单单位判据补到不分歧靶同时非零的真实事件，构造四域正 Euler 商及带权、尾界接口；用指数 67 的真实素理想证明单单位非零并不蕴含靶非零 |
| [绝对谱估计与饱和窗口](research/ABSOLUTE_SPECTRAL_BOUNDS_AND_SATURATION_WINDOW.md) | 从零点计数推出带全部常数的条件检测界，量化首次饱和在立方窗口内需要的谱抵消；即使假设 GRH，当前绝对估计仍不足以接回该窗口 |
| [带权零极点与有限高度检测](research/WEIGHTED_DIVISOR_IDENTITY_AND_DETECTION.md) | 精确给出检测素数存在的带符号谱差额阈值及无隐含常数的截断尾界；以真实五次数域双重认证四层最小检测素数，统一谱下界仍未证明 |
| [次数零检测商与必然极点](research/DEGREE_ZERO_QUOTIENT_AND_COMPULSORY_POLES.md) | 将高同余检测改写为三个实际数域的 ζ 商，精确约去高层导子与无穷因子；利用明确引用的零点计数界证明临界带极点必然无穷，并给真实五次数域的有限高度证书 |
| [高同余检测与表示成本](research/HIGH_CONGRUENCE_DETECTORS_AND_REPRESENTATION_COST.md) | 在忠实作用及明确局部导子假设下，构造高同余且非零检测的唯一虚字符，证明真实表示的最小维数并计算导子；普通凸性仍不足以进入下降窗口 |
| [圆分基变换与相位保留](research/CYCLOTOMIC_BASE_CHANGE_AND_PHASE_PRESERVATION.md) | 精确证明高圆分层使原坏支撑的阶 p 检测消失；在底域非平凡特征线上证明高同余且非零检测素理想的密度，保留统一大小界及费马支持强制缺口 |
| [饱和单位的剩余相位与精确门槛](research/SATURATED_UNITS_AND_RESIDUE_PHASE_THRESHOLD.md) | 尝试将饱和实单位接入费马因子公式；证明开 p^s 次根后的符号恰在 v_p(Nq−1)>s 时能由原剩余恢复，否则各阶 p 相位全可能，定位需要新全局约束的环节 |
| [圆分单位不可见性与因子正交](research/CIRCULAR_UNIT_BLINDNESS_AND_FACTOR_ORTHOGONALITY.md) | 用明确导入的 Thaine 部分定理更正上一轮非零分支；推出全部跨因子整体配对零及整数起点的完整正交、类群秩约束，并给真实实单位检测非零挠群的对照 |
| [费马因子的整体 Artin 耦合及条件代数引理](research/FACTOR_ARTIN_COUPLING_AND_RANK_ONE_TORSION.md) | 保留跨因子圆分单位公式及一维有限域引理；后续审计证明非零检测前提在本底域不可能成立，条件分支不计为实际费马状态排除 |
| [不规则射线挠群与相邻层提取](research/IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md) | 证明任意相邻两层可提取持续 p 挠群，明确其与实类群的反射障碍；以实际 Jacobi 和、全局理想 67 次根和局部系数 24，认证指数 67 不规则第 9 分量的完整循环射线塔 |
| [根理想的深正则射线约束](research/ROOT_IDEALS_AND_DEEP_REGULAR_RAY_CONSTRAINTS.md) | 从合法全局状态推出根理想被阶≤p^(2M−2) 的正则射线字符消去；给实际尖锐深度证书，以及全部正则分量消失但不分歧目标仍非零的真实理想族，保留不规则块与因子耦合缺口 |
| [Kummer 覆盖与全部符号相容的局部参数](research/KUMMER_COVERS_AND_LOCALLY_ADMISSIBLE_PARAMETERS.md) | 证明大剩余域确有非特殊参数同时通过奇符号、范数比和剩余费马方程；给非分裂实例、真实实域深精度提升及明确的全局理想幂失败证书，定位必须保留的全局环节 |
| [互反分子与边界零点预算](research/RECIPROCAL_NUMERATORS_AND_BOUNDARY_ZERO_BUDGETS.md) | 精确计算 V−1 在 0、∞ 的共同零阶 t，以 deg V−2t 改善计根；给全整数搜索界及严格改善实例，核清这种节省尚不能统一解决大次数参数 |
| [Frobenius 零极点几何与真实高度](research/FROBENIUS_DIVISOR_GEOMETRY_AND_EXACT_HEIGHTS.md) | 按参数乘法阶精确约分，给不限制整数系数的有界高度搜索；认证 67 的中心提升模型最小真实高度为 30 或 38，并将高阶参数的预算限制提升为真实高度下界 |
| [通用 Frobenius 指数格与进位预算](research/FROBENIUS_EXPONENT_LATTICE_AND_CARRY_BOUNDS.md) | 刻画全部非平凡字符指数并证明进位规范形；将 67、29 的预算从 117 降至全局最优 38，接通一般状态一阶矩下降；完整指数族的标准预算仍受循环零串与支撑下界限制 |
| [一般状态的 Frobenius 压缩与真实次数障碍](research/UNRESTRICTED_FROBENIUS_COMPRESSION_AND_CHARACTERISTIC_BARRIER.md) | 将非完全分裂处的压缩推广到全部后继理想状态，以正则矩直接接回下降；同时证明这套单余因子次数法只能处理 O(log²p) 的奇剩余次数，不能自动接通固定作用阶的大次数检测 |
| [共同检测的真实 Artin 表示与导子成本](research/JOINT_ARTIN_CHARACTERS_AND_CONDUCTOR_COST.md) | 以两条 2a 维真实表示精确检测靶与单位同时非零，给保留真实留数的无 GRH 单素数界；证明同一框架内维数和导子均最小，凸性界仍不足以进入统一下降窗口 |
| [原始射线投影与仿射迹格检测](research/RAY_CLASS_PROJECTION_AND_AFFINE_TRACE_DETECTION.md) | 给射线原始 p 块的精确阶及无循环性投影，把局部同余保留到迹格判据；实际构造普通主而射线非零的理想，明确小复合理想代表不能自动给出单素数共同检测 |
| [原始理想投影与模 p 饱和检测](research/PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md) | 用规范整数因子分离原始 p 类群块，给允许任意初等因子的完整模 p 迹格判据；以二十二维精确理想格认证 29 对指数 67 的全局检测，并接回一般状态严格下降，统一合格素数仍待证明 |
| [原始字符块与类群长度界](research/PRIMITIVE_CHARACTER_BLOCKS_AND_CLASS_GROUP_LENGTHS.md) | 证明规范 Bernoulli 范数为整数，取得全部适用 φ(a)≤12 原始奇块的统一长度界及指标配额；保留 631 等真实非零块与全圆分域整性失败控制，尚未消去高作用阶障碍 |
| [第一情形的短支撑湮灭与几何谱下界](research/FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md) | 由经典轨道独立性导出无条件支撑判据：完整奇谱关系若 2S≤p−1 即排除第一情形；反例须有 d_2≥floor(log_2(p+1))−1，去掉此前小谱第一情形分支的 GRH，并审计重复进展 |
| [连续下标关系与多项式规模奇谱](research/CONSECUTIVE_INDEX_RELATIONS_AND_POLYNOMIAL_SPECTRA.md) | 给出按实际同余秩计费的连续下标格界及平方根素数幂删除；细化已有 O((r log p)^4) 成本阶与同阶 GRH 接口，保留明确未证的混合密度条件 |
| [完整奇谱的整数关系成本与条件下降](research/SPECTRAL_ANNIHILATOR_COST_AND_CONDITIONAL_DESCENT.md) | 无条件证明任意系数维数的显式带权格关系界；增加系数将条件谱界推进到 d≤κ log p，κ<1/(6 log 2)，在实际 Hecke GRH 下接通两种情形，统一谱界及 GRH 仍未证明 |
| [第一情形的圆分层检测与有限多项式证书](research/FIRST_CASE_CYCLOTOMIC_LAYER_AND_EXACT_LOCAL_CERTIFICATES.md) | 单位根方向可见时去掉正则单位检测；以保留零极点的精确有限判据补齐 631 的原失败组合，给出小整数 Bézout 证书；第一情形素数检测化为 Dirichlet 进展，条件成本界可增长，统一输入仍待证明 |
| [第一情形的单项式修正与共同辅助条件](research/FIRST_CASE_MONOMIAL_CORRECTION_AND_COMMON_AUXILIARIES.md) | 保留完整奇伪单位谱和单位根修正，以字符 2 或 4 排除三个边界；固定二维单位块的合格素数可同时服务两种情形，给 16843、89209 的完整固定指数应用，统一存在性仍待证明 |
| [消去留数的目标计数与有效尾界](research/POLE_FREE_TARGET_COUNTS_AND_EFFECTIVE_TAIL.md) | 相邻 Riesz 计数精确消去未知留数，以次数无关的能量逆界和显式尾界归约到 log H=(5/3)p log p+O(p) 的真实有限积分；核验十万内全部积分区间，所需统一小量仍待证明 |
| [纯目标子域、留数与中心化理想计数](research/UNRAMIFIED_TARGET_FIELDS_AND_POLE_CONTROL.md) | 区分忠实 ζ 商与非忠实的全部驯扭曲；证明直线 1 的统一多项式界及忠实目标域的留数界，将其临界带质量接到中心化正系数计数能量，完整波动仍待证明 |
| [线性维数单位块与目标项的最小权重](research/LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md) | 对所有 p≥13 构造每块至少 floor((p−1)/8) 维的正则单位，保留下降及权重 7，低支撑成本超多项式趋零；证明该非负框架总权重至少为 7、纯目标至少为 1，目标估计仍需独立解决 |
| [主理想射线字符与理想类计数](research/PRINCIPAL_RAY_CHARACTERS_AND_IDEAL_CLASS_COUNTS.md) | 将主理想的单位字符写成单一截断对数坐标，有界实现全部单位 Artin 向量；证明完整周期抵消及 Gauss 尺度，保留一般计数的理想类与单位商，范数壳层的统一抵消仍待证明 |
| [相关核与局部带符号 Artin 计数](research/RIESZ_CORRELATION_KERNEL_AND_LOCAL_ARTIN_COUNTS.md) | 证明相关的对数宽度不随平滑阶数缩窄；以带符号局部计数控制归一化能量，常数与次数、导子及块数无关，给无平滑阶数损失的质量接口，统一算术抵消仍待证明 |
| [剥离乘子尾与有效有限能量](research/EULER_SIEVE_MULTIPLIERS_AND_EFFECTIVE_ENERGY.md) | 给新函数自己的显式能量上限与参数优化，证明右侧零点将强制异范数相关增长；核验 3500 颗实际保留素数，统一相关控制仍待证明 |
| [对角能量与保留零点的 Euler 剥离](research/DIAGONAL_BOUNDS_AND_INVISIBLE_PRIME_FACTORS.md) | 证明单理想自配对趋零、范数对角次线性界及可见部分的几何控制；对七组保持右半带零点地剥离局部因子，使系数对角达到 p^(1/5) 预算，实际质量与异范数抵消仍待证明 |
| [本原平滑能量的全长度近恒等传递](research/PRIMITIVE_RIESZ_ENERGY_NEAR_IDENTITY.md) | 对所有范数上限双向转移原、本原能量，逐因子对数代价为 O(p^(−1/5+η))；完整处理纯目标 p 项，核验全部实际共轭分解及残余零 Artin 素数，本原统一抵消仍待证明 |
| [Mellin 酉性与有限平滑能量](research/MELLIN_UNITARITY_AND_FINITE_RIESZ_ENERGY.md) | 精确消去核能量的次数阶乘损失，证明对偶是酉对合；以保留逐因子对数的有限能量替代最坏点，给更短整数上限及逐因子尾界，实际统一节省仍待证明 |
| [高阶平滑计数与有限极值证书](research/RIESZ_COUNTS_AND_SHARP_DUAL_OBSTRUCTIONS.md) | 无条件将阶数 p 的平滑平方根常数归约为显式有限区间的代数极值，传递至完整函数质量；修正旧对偶式，证明同 Gamma 型的尖锐共振，所需随 p 的节省仍未取得 |
| [投影理想计数与正平滑核](research/PROJECTED_IDEAL_COUNTS_AND_POSITIVE_SMOOTHING.md) | 证明普通投影计数若有全范围平方根界，即无导子损失地控制全部高度的实际函数质量；给精确概率核、双尾及共同对偶相位，重算 13447 个理想，所需全局抵消仍未证明 |
| [实 Kummer 根数与完整函数中心化](research/REAL_KUMMER_ROOT_NUMBERS_AND_ANALYTIC_CENTERING.md) | 核对实结构并应用部分根数定理，将共同均值和波动推进至完整函数方程；给保留真实导子长度的平滑展开、全部坐标边际消去及实际正对数能量归约，统一能量界仍待证明 |
| [稠密单位迹的完整相关与共同项](research/DENSE_UNIT_TRACE_GRAM_AND_COMMON_FROBENIUS.md) | 求出非零轨道全部 Gram 特征值、含零坐标的完整加权投影及尖锐占用界；剥出共同均值后恢复常数乘 p 的波动尺度，重算 264 颗实际素数，保留解析延拓缺口 |
| [单位分组与固定因子的权重降低](research/UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md) | 对所有 p≥13 用四个正则单位构造八项向量块投影，总权重恒为 7；固定单位及原单单位混合族的实际正对数贡献降至对数级，保留目标和稠密族缺口，并区分一次真实旧 Frobenius 碰撞 |
| [整数湮灭算子与带权强制](research/INTEGER_ANNIHILATORS_AND_WEIGHTED_LOCALIZATION.md) | 区分支撑成本与次数成本，推广一般状态强制到整数系数；闭合 631 的原失败组合，证明二次共振双下标成本 15 最优，给不要求奇谱稀疏的固定算子条件立方窗口 |
| [奇部短关系与一般状态强制](research/SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md) | 最小活跃下标排除任意坐标的 Möbius 乘积退化，用短关系替代奇部逐点消失；无需单独整数起点，给一般条件窗口、固定三项关系，以及不使用实单位指数的三个固定证明 |
| [目标适配的高正则单位与最小子域](research/TARGET_ADAPTED_REGULAR_UNITS_AND_TAME_DESCENT.md) | 证明共同作用核的最优化及低分歧权重选择，完整保留子域的驯扭曲与导子；重证二次子域正则单位，核验全部 631 个小目标及实际辅助符号，总体检测估计仍待证明 |
| [条带正对数质量与有限高度检测](research/STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md) | 用 Poisson 核直接将零点计数归约到有限高度正对数积分，有效删除远端尾项；保留条件立方下降预算，完整计算规范单位 Euler 类型，并排除根数及中心值正性的误用 |
| [几何矩改进、轨道权重与规范单位因子](research/GEOMETRIC_HECKE_MOMENTS_AND_ORBIT_OBSTRUCTIONS.md) | 将检测输入严格弱化为逐因子对数的平均，容许少数混合轨道很大；确定不可稀释的单位 2 为次数 p、判别式 p^(2p−3) 的 ζ 商，给完整有限 Gaussian 相关核，并证明短截断实验不能替代实际函数矩界 |
| [单直线高斯矩与无需短截断的检测](research/GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md) | 无条件证明实际 Hecke 高斯平方平均控制加权零点数，再给完整条件立方检测；无需另设短多项式检测器，但所需实际矩上界仍未证明 |
| [有限逆展开与临界截断矩传递](research/FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md) | 重证对变化 p 统一的近 1 ζ 上界；立方长度内 μ=3δ−3·1+1∗1，任意固定多项式长度只需有限普通卷积；原、本原系数的中央归一化混合矩双向只损失 p^ε，短零点检测及振荡估计仍待证明 |
| [实子域理想因子的剥离与单位扭曲大筛](research/PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md) | 对全部复合理想精确剥离共同 ζ 因子，保留临界带右半部零点，并证明固定右半带上的统一趋零代价；给完整理想平均、真实逆系数和 13447 个实际理想的核验，核读近期固定阶大筛的适用范围 |
| [正 Euler 商与混合系数的精确二阶矩](research/POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md) | 无条件消去非完全分裂素数的全部幂次，构造整数非负系数 Euler 商；求出混合迹 Gram 矩阵的完整谱、列秩与重复控制界，并给出两个实际素数的完全相同系数列；零点密度仍待证明 |
| [Kummer 扭曲密度与立方范围检测](research/KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md) | 精确的多根式 Frobenius 投影与统一导子，证明加权 Hecke 密度指数小于 3 时可进入代数下降范围；核读近期原稿，明确普通 Dirichlet 密度不能替代尚未证明的混合估计 |
| [单个正则符号与高阶矩下降](research/SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md) | 三值函数的矩消去将两个正则符号减为一个；给二次规模的权重选择界，并在真实平方共振的 89209 上用三次均值、完整单位指数及两份独立 Bernoulli 零集证书完成两种情形 |
| [完全分裂辅助素数的立方范围与双正则矩](research/SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md) | 在 ℓ<1+p³/108 内统一强制一般非主理想状态的高因子；字符 2、4 同时去掉零坐标和正号，容许 ℓ≡1 mod p²，补齐 631 的实际盲区并给出三个完整固定指数证书 |
| [Möbius 局部强制与内在下降](research/MOBIUS_LOCALIZATION_AND_INTRINSIC_DESCENT.md) | 饱和多项式及一个正则字符，对全部一般状态直接强制辅助素数处于高因子，合并起点与保持；含小域计数界、四个完整固定指数及九次剩余域实例，并保留 631 在三次辅助处的真实一维残余 |
| [奇剩余次数的一般理想下降](research/ODD_RESIDUE_GENERAL_IDEAL_DESCENT.md) | 奇部在辅助处不可见时，两个系数直接保持一般非主理想状态的全部支撑，无需稀疏偶谱；同一素数闭合 67、461、1297 的两种情形，含五次剩余域和真实双指标例，并保留 37 的强制检测盲点 |
| [统一三阶单位、精确分歧与三次检测](research/CANONICAL_THIRD_UNIT_AND_CUBIC_FROBENIUS.md) | 用已证明的三阶 Soulé 本原性逐项确定全部指数的同一个单位基；给次数 p 数域的判别式，三次辅助素数的完整检测律及密度，并构造实际整数支撑进入证书 |
| [三阶乘积根、有理对称与剩余单模型](research/THIRD_COVER_SYMMETRY_AND_QUADRATIC_ROOT.md) | 独立重证三组平方权重关系，实际求根并给完整有理 S₃ 作用；核读 K₄ 部分定理使全部第三层仅有一条单位线，正则分支压为单模型，并在 16843 构造局部不可见而辅助处可检测的真实单位基 |
| [显式三阶幂零覆盖与有限三对数扭曲](research/EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md) | 三个根方程直接实现阶 p⁵ 的三阶群，无需尖点子群分类；两种情形穷尽于有限有理扭曲族，Bₚ₋₃ 正则时用有限三对数压至至多 p+1 个，尚缺全局非尖点排除 |
| [三循环范数传递与全局提升](research/CYCLIC_NORM_TRANSFER_AND_GLOBAL_LIFT.md) | 任意数域费马点的伪单位引理，将唯一提升推广到三循环商的全部有理点；给出实际范数单根方程、局部筛及二阶消失而三阶非零的准确边界 |
| [有理对称 Heisenberg 商与二面体下降](research/SYMMETRIC_HEISENBERG_QUOTIENT.md) | 显式高斯二项式根给出有理 S₃ 作用；单个 p 次商的亏格为 (p−1)(p²−2p−9)/12，保留完全分裂恢复条件，并计算指数 5 的有限点数与挠阶上界 |
| [正则奇字符的统一 Heisenberg 提升](research/ODD_REGULAR_HEISENBERG_LIFT.md) | 对全部 p≥5，两种情形都唯一提升到同一个 p 次有理覆盖，无须扭曲或辅助整数起点；独立证明几何连通与有理下降，非尖点全局排除仍缺 |
| [正则符号的自适应选择与下降](research/ADAPTIVE_REGULAR_SYMBOL_SUPPORT_DESCENT.md) | 任意最高非零权重的四行保持、零均值指示函数消元与有限禁用集选择；全部 497 个小谱只需零个或一个零符号，并以 12323 完成指数 101 的两种情形 |
| [高正则字符的整数起点](research/HIGH_REGULAR_CHARACTER_INTEGER_ENTRY.md) | 用一个非零高正则符号排除约化 Wendt 例外，不限制不规则指标个数；给出完整有限窗口，并穷尽证明 59 的两段零系数检测模式与 Wendt 条件无交 |
| [本原支撑与辅助处分歧方向](research/INTRINSIC_SUPPORT_AND_TAME_AUXILIARY_RADICALS.md) | 证明显示支撑的任意补入会被本原规范化消去；在 Q(ζ₇) 构造七处可开根、29 处驯分歧的明确字符二根式，定位扩大状态时必须保留的新方向 |
| [两段零系数的 Vandermonde 保持](research/SECOND_CASE_TWO_GAP_VANDERMONDE_RETENTION.md) | 只用偶部维数消去实际零分子补项；最大不规则指标满足 M+4r+9≤p 时，只需 2r+2 个零符号即可使保持与检测相容，整数起点仍须另证 |
| [指数 59 的完整覆盖与根理想下降](research/EXPONENT_59_REGULAR_COVER_AND_IDEAL_DESCENT.md) | 单个辅助素数 709 闭合两种情形：字符二取得整数起点，字符 56 在一般状态中保持支撑，字符 44 检测全部残余并完成严格下降；不调用已有完整无解结论 |
| [乘积覆盖、对称商与有理恢复](research/SYMMETRIC_PRODUCT_CHARACTER_COVER.md) | 将三根覆盖压为对称商上的单根覆盖，59 的亏格降为 15,341；保留完全分裂恢复条件，另以 709 完整排除两个第一情形模板并定位第二情形剩余尖点 |
| [两种情形的显式扭曲与变量重排](research/ALL_CASE_REGULAR_TWISTS_AND_QUADRATIC_POINTS.md) | 将第一情形接入正则字符二的有理覆盖，给出完整 p 处模板及 S₃ 压缩；59 的两种情形只需三个覆盖代表，尚缺全局非尖点有理点排除 |
| [三组因子的正则字符覆盖](research/THREE_PENCIL_REGULAR_CHARACTER_COVERS.md) | 保留原始费马曲线，以单个正则字符构造可降至 Q 的 p² 或 p³ 次无分歧覆盖，第二情形点唯一提升；全局点集仍待确定 |
| [有理范数的饱和与剩余线性类](research/RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md) | 精确识别有理范数点的商方程，重证正则字符二的全局限制；恢复 FLT 还须保留有理类 \([p(x+y)]\)，没有将目标替换成更强猜想 |
| [范数覆盖与共同核扭曲](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md) | 保留同一对坐标的加法实现条件，给出有限扭曲族及超椭圆商；保存 59 个亏格 58 的精确模型，并证明深 p 进局部条件不能单独排除残余 |
| [状态乘积恒等式与杯积残余边界](research/STATE_PRODUCT_IDENTITY_AND_CUP_RADICAL_LIMIT.md) | 精确消去公共参数；在实际 59 的根式空间中构造遵守整数 Galois 对称性、仍不发生碰撞的必要系统配置，定位必须补入的二项式信息 |
| [无主化的联合杯积共同核](research/GENERAL_JOINT_CUP_RADICAL.md) | 允许任意字符重数，证明联合必要系统的精确核；共同核为零时无需辅助整数起点即可下降，保留真实算术检测条件 |
| [非主根理想的全局杯积](research/GENERAL_ROOT_IDEAL_CUP_CORRECTION.md) | 保留奇部修正，在指标和无交条件下去掉主化前提；给出可替代辅助整数起点的条件下降及真实检测障碍 |
| [六系数刚性与单正则符号保持](research/SECOND_CASE_SIX_COEFFICIENT_RIGIDITY.md) | 两条三次恒等式统一处理仿射一次、二次谱，自动选择一个正则高权重完成保持与联合检测，去掉最高单位前提 |
| [短字符关系的二次矩形提升](research/SECOND_CASE_QUADRATIC_BOXES.md) | 容纳部分立方体顶点碰撞，用第五项修复零补项分支，证明混合一次、二次谱的完整保持与联合检测 |
| [多维立方体谱的多重一次刚性](research/SECOND_CASE_BOOLEAN_FIBRES.md) | 在三倍盒子字符无碰撞时，用多变量唯一分解直接证明陪集恒定、完整保持及联合检测，允许任意谱维数 |
| [素数指数至 10,000 的有界证明](research/BOUNDED_CYCLOTOMIC_PROOF_10000.md) | 在文中所列基础下，用可复算的有限证书处理两种情形 |
| [素数指数小于 163,625,003 的文献辅助界](research/SECOND_CASE_REDUCED_WENDT_SEED.md#5-连续区间的双公式复算) | 双公式复算新增区间的 550 个不规则对 |
| [素数指数至 500,000 的文献辅助界](research/SECOND_CASE_SPARSE_DEPTH.md) | 采用发表的不规则对与实子域类数检验，重新核对第二情形的全部深度残值 |
| [第一情形至 10,000,000](research/FIRST_CASE_FOURTH_TEICH_LIFT.md) | 在第一情形必要条件下，用两套筛在本项目内核验这一范围 |
| [第一情形的文献辅助有限界](research/FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md) | 将本项目的推导与发表的有限算术筛相接，覆盖素数指数 \(p<6.7\cdot10^{15}\) |
| [第一情形的高指标结式](research/FIRST_CASE_CUMULANT_RESULTANTS.md) | 对假想反例强制高不规则指标；六点轨道在素数指数大于 151 时强制 75 个连续指标 |
| [第一情形的结式计数](research/FIRST_CASE_CUMULANT_INCIDENCE.md) | 对假想反例，在密度一素数的近平方根尺度高端区间强制几乎全部指标不规则 |
| [第一情形的支撑平移](research/FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md) | 用低指标正则性迫使许多指定负类群分量的阶被 \(p^2\) 整除 |
| [第一情形的 Bernoulli 系数矩阵](research/FIRST_CASE_SUPPORT_BERNOULLI_KERNEL.md) | 用完整平移反演和正则字符约束跨过低端不规则指标 |
| [第一情形的首项相容性与支撑正交](research/FIRST_CASE_SUPPORT_PIVOT_COMPATIBILITY.md) | 联用重排轨道和相邻正则行消去支撑符号，并约束根理想类的维数 |
| [第一情形的高阶 Artin 符号](research/FIRST_CASE_HIGHER_ARTIN_CORRECTION.md) | 证明底域幂剩余检验的上限，给出二阶不分歧提升及其支撑修正公式 |
| [第一情形的显式二阶圆分 Artin 公式](research/FIRST_CASE_EXPLICIT_ARTIN_LIFT.md) | 在实子域类数条件下显式构造修正，并以一个指定深度的局部余数判定提升 |
| [第一情形的有限层 Artin 公式](research/FIRST_CASE_ARTIN_TOWER.md) | 给出任意有限层的圆分根式、首个局部障碍深度及不完全分裂支撑的检测公式 |
| [第一情形的首个分歧提升与根理想聚合](research/FIRST_CASE_RAMIFIED_LIFT_RECIPROCITY.md) | 以全局互反把根理想的最高可见 Artin 坐标化为一个局部累积量 |
| [第一情形的连续类群二次整除](research/FIRST_CASE_CLASS_SQUARE_BLOCK.md) | 用低指标因子证书与轨道消元强制 21 或 102 个指定类群分量的阶被 \(p^2\) 整除 |
| [第一情形的进位矩与连续块上界](research/FIRST_CASE_HALF_TEICH_MOMENTS.md) | 以六分之一区间的多项式同余约束连续高指标整除块的长度 |
| [第一情形的十二分之一区间](research/FIRST_CASE_NARROW_CARRY_INTERVAL.md) | 缩短进位区间以加强长度界，并确定两组矩的共同遗漏权重 |
| [第二情形的条件下降](research/HISTORICAL_DESCENT_CONDITIONAL.md) | 明确一般下降需要的类群与深层单位条件 |
| [第二情形的两比值辅助筛](research/SECOND_CASE_CUSP_AND_TWO_RATIO_SEEDS.md) | 结合零坐标字符与两组圆分因子的对称性，验证四条原筛排除的辅助检测行 |
| [第二情形的辅助素数界](research/SECOND_CASE_SHIFT_DETERMINANT_BOUND.md) | 证明平方量级的两比值筛，并给出密度一素数上的条件支撑下界 |
| [第二情形的有限零点窗口](research/SECOND_CASE_FINITE_ZERO_WINDOW.md) | 压缩检测所用的 ζ 函数差，并在密度一集合上减弱全高 GRH 条件 |
| [第二情形的有界高度零点窗口](research/SECOND_CASE_BOUNDED_ZERO_WINDOW.md) | 用正权尺度平均将所需零点窗口降到有界高度，或在原实部边界下压到对数高度 |
| [逐素数指数的完全分裂主项](research/SECOND_CASE_UNIFORM_SPLIT_WINDOW.md) | 在实类群特征分量稀疏时给出反例高因子的强制素数乘积，并量化检测失败所需的窗口零点数 |
| [第二情形的非完全分裂辅助素数](research/SECOND_CASE_NONSPLIT_NORM_FIBRES.md) | 用范数为 1 的纤维界，得到三次及其他奇剩余次数的代数种子判据 |
| [范数纤维的无例外种子界](research/SECOND_CASE_NORM_FIBRE_NO_EXCEPTIONS.md) | 去掉例外比值与结式条件，收紧种子界，并证明这一族种子的密度上限 |
| [作用核商域与小素数检测](research/SECOND_CASE_ACTION_KERNEL_DETECTION.md) | 将检测约化到忠实作用与次数 \(p\) 的子域，分别给出允许不完全分裂的 GRH 界与指定剩余类的无条件界 |
| [偶根式的精确剩余次数检测](research/SECOND_CASE_EXACT_ORDER_DETECTION.md) | 用作用核与筛法同时指定剩余次数、根式检测和支撑保持条件，并复算一个作用阶为八的完整下降 |
| [大剩余次数的整数起点证书](research/SECOND_CASE_LARGE_RESIDUE_SEEDS.md) | 用 Frobenius 折半和逐比值检验，仅以剩余次数为 16263 的素数 23 闭合 \(p=357787\) 的第二情形 |
| [偶符号分布与二次域范数](research/SECOND_CASE_EVEN_DISTRIBUTION_SEEDS.md) | 给出允许零费马商的小素数起点判据及正则符号的二次范数公式，并仅以 \(7\) 完成 \(p=3083\) 的第二情形下降 |
| [圆分子域的射线字符与理想格](research/SECOND_CASE_SUBFIELD_RAY_AND_IDEAL.md) | 给出逐字符的导子与主理想 Artin 公式，并用八次理想格独立检测 \(p=3664249\) 的不分歧方向 |
| [三个非高余因子的 Artin 消失](research/SECOND_CASE_COFACTOR_SPECTRA.md) | 在不规则指标至多十个时，证明全部实际非高素因子的共同分裂，并得到三个变量支撑的联合约束 |
| [完整符号矩阵与支撑保持](research/SECOND_CASE_COMPLETED_SUPPORT_MATRIX.md) | 补齐零分子的局部符号，给出无辅助素数大小限制的谱和集判据，并证明单不规则指标的保持定理 |
| [字符纤维与相交谱消去](research/SECOND_CASE_SPECTRAL_FIBRES_AND_ELIMINATION.md) | 将保持推广到任意多个同余指标，并用最高系数恒等式与唯一频率处理和集相交的谱 |
| [二次特征残留与双符号保持](research/SECOND_CASE_QUADRATIC_CHARACTER_PROFILES.md) | 完整分类一族混合谱的形式非高配置，用正则权重二符号排除，并证明它与不分歧检测独立 |
| [任意双指标的零补项分类](research/SECOND_CASE_TWO_WEIGHT_ZERO_CORRECTION.md) | 对任意两个容许偶权重，证明补项消失后的非高配置只有二次特征族，从而得到统一双符号保持条件 |
| [任意双指标的完整保持定理](research/SECOND_CASE_TWO_WEIGHT_SUPPORT_THEOREM.md) | 去掉零补项前提，以最高偶及权重二两个非零符号保证一般状态中的完整支撑保持，并复算 929 的下降 |
| [前三个圆分权重的保持与检测](research/SECOND_CASE_TOP_THREE_SEPARATION.md) | 不规则指标至多两个时，从三个最高权重中选择全局非零单位，去掉最高单位非零前提，证明保持与任意偶不分歧方向的检测相容 |
| [高端不规则指标区间的统一保持](research/SECOND_CASE_HIGH_BAND_RETENTION.md) | 对最高一段足够窄的指标区间，不限制不规则指标个数，证明保持与联合检测存在性，并复算 34759 的三个方向完整下降 |
| [三指标稀疏平方与四次特征修复](research/SECOND_CASE_THREE_WEIGHT_SQUARE.md) | 分类任意三权重的零补项坐标；完整处理一族四次特征谱的非零补项及较低最高权重，并核对 491 的三方向下降 |
| [双同余类的完整补项刚性](research/SECOND_CASE_PAIRED_RESIDUE_FIBRES.md) | 对模 N 落在 −2、3 两类的任意多个指标，证明陪集坐标刚性、低符号保持及无最高单位非零前提的联合检测，并核对 53279 的下降 |
| [多维等差字符空间的完整保持](research/SECOND_CASE_PROGRESSION_MODULES.md) | 在明确稀疏界内，将坐标降为低次数多项式并用完整行消去非常数部分；通过正则零坐标处理最高单位消失，并核对 9829 的下降 |
| [完全分裂投影与零点密度](research/SECOND_CASE_TWIST_ZERO_DENSITY.md) | 用作用核扭曲精确恢复完全分裂，排除近 1 零点对主项的阻碍，并给出内部窗口的必要零点数 |
| [零点相位与弯曲窗口](research/SECOND_CASE_ZERO_PHASE_WINDOW.md) | 用随高度衰减的零点权重和显式相位筛加强检测，并证明正权平均的低高度限制 |
| [两尺度零点平衡](research/SECOND_CASE_TWO_SCALE_ZERO_BALANCE.md) | 联立两次显式公式，消去一段共同负号带并量化带外补偿 |
| [尺度区间与不同零点数](research/SECOND_CASE_DISTINCT_ZERO_OBSTRUCTION.md) | 建立连续尺度上的幂节省，并用采样消去得到不同零点位置的必要下界 |
| [有符号采样与固定零点区域](research/SECOND_CASE_SIGNED_ZERO_FILTER.md) | 不用零点位置，压低一片跨过实部 \(2/3\) 的低高度区域，并量化带外权重 |
| [有符号权重的放大下界](research/SECOND_CASE_FILTER_AMPLIFICATION_LIMIT.md) | 用半平面调和测度证明带外放大及精确消去的容量限制 |
| [实范数与根理想类下降](research/SECOND_CASE_NORM_IDEAL_DESCENT.md) | 用实根理想类匹配替代逐个主化，并给出支撑中的 \(p\)-挠障碍 |
| [偶不分歧根式检测](research/SECOND_CASE_EVEN_RADICAL_DESCENT.md) | 用实伪单位检测推出类匹配，并量化实类域分裂的素数成本 |
| [小辅助素数的圆分单位符号](research/SECOND_CASE_AUTOMATIC_CIRCULAR_SYMBOL.md) | 在两类小素数范围自动保证符号非平凡，减少同步检测条件 |
| [剩余次数筛去实类群分量](research/SECOND_CASE_RESIDUE_DEGREE_CLASS_FILTER.md) | 将实类域分裂成本缩至固定分量，并给出 1327 的无需实类数输入的下降 |
| [小分裂素数的字符覆盖](research/SECOND_CASE_SMALL_PRIME_DETECTION.md) | 将发表的圆分单位检验与本地最小分裂素数扫描接到第二情形下降，建立 \(p<163577356\) 的原连续界 |
| [伯努利半和延长有限范围](research/SECOND_CASE_HALF_SUM_BOUND_EXTENSION.md) | 两种算法复算新区间，将两种情形的连续有限覆盖延至 \(p<163578017\) |
| [费马商差分批量核验](research/SECOND_CASE_QUOTIENT_BAND_EXTENSION.md) | 双公式复算 620 项局部深度，连续覆盖至 \(p<163600009\) |
| [第二情形的对合下降](research/SECOND_CASE_INVOLUTION_DESCENT.md) | 当 \(p\equiv1\bmod4\) 时，只需控制 \(k\equiv2\bmod4\) 的偶根式方向 |
| [辅助素数的正类群投影](research/SECOND_CASE_PROJECTED_PRIME_DESCENT.md) | 只消去正类群的固定部分，并用三次剩余域给出漏检固定根式的实际下降 |
| [对合辅助素数的多项式判据](research/SECOND_CASE_PROJECTED_POLYNOMIAL_TEST.md) | 用平方和缩短指数，以最大公因数同时处理起点和支撑保持 |
| [对合下降的圆分符号矩](research/SECOND_CASE_PROJECTED_MOMENTS.md) | 奇次非完全分裂时由一个非零圆分符号保证支撑保持，并给出辅助素数 3 的实例 |
| [小辅助素数的奇谱与偶范数](research/SECOND_CASE_SMALL_PRIME_EVEN_SEED.md) | 用权重一消失和正则圆分符号强制 \(5,7,11,13\) 进入整数起点支撑 |
| [完全分裂辅助素数的约化 Wendt 结式](research/SECOND_CASE_REDUCED_WENDT_SEED.md) | 用字符谱排除恒定零因子对应的配置，给出两个无需实类数检验的第二情形下降 |
| [约化 Wendt 判据的三组字符方程](research/SECOND_CASE_WENDT_TRANSLATION.md) | 建立共用的平移判据，证明不规则指标至多十个时无需检查互补指标 |
| [平方和表示给出的起点与支撑保持界](research/SECOND_CASE_GAUSSIAN_SEED.md) | 同时控制整数起点和高因子保持，并复算两个不依赖实类数检验的第二情形实例 |
| [稀疏奇字符的整数高因子判据](research/SECOND_CASE_SPARSE_DILATION_SEED.md) | 直接强制一批完全分裂素数整除 \(x+y\)，并闭合两个约化 Wendt 筛失效的辅助素数实例 |
| [共轭素理想下降](research/SECOND_CASE_CONJUGATE_PRIME_DESCENT.md) | 用共轭素理想上的字符关系保留整个辅助素数支撑，在稀疏条件下从 GRH 推出第二情形 |
| [奇次剩余域的 Frobenius 压缩](research/SECOND_CASE_FROBENIUS_COMPRESSED_DESCENT.md) | 将起点与保持判据推广至奇次不完全分裂的辅助素数，并核验三次和九次实例 |
| [模 \(p^2\) 的完全分裂分支](research/SECOND_CASE_SPLIT_WITHOUT_MOD_P_SQUARED.md) | 用偶字符关系允许 \(\ell\equiv1\bmod p^2\) 的辅助素数参与下降 |
| [低次 Artin 表示与根式检测](research/SECOND_CASE_LOW_DEGREE_ARTIN_PAIR.md) | 对固定作用阶给出无条件多项式小素数界，并说明剩余次数与导子的限制 |
| [奇剩余次数的范数纤维判据](research/SECOND_CASE_LINEAR_NORM_FIBRES.md) | 对三次剩余域得到 \(p/B\) 量级的起点与保持窗口，并处理更高的奇次剩余域 |
| [奇剩余次数的检测范围](research/SECOND_CASE_ODD_DEGREE_COVERAGE.md) | 精确刻画只可由完全分裂素数检测的权重，并证明三次线性种子窗口相对密度为零 |

第一情形指素数指数不整除假想原始解的任何变量。第二情形指它整除其中一个变量。一般第一情形尚无统一矛盾。第二情形已有全指数的条件下降，前提是实子域类数条件及指定 Dedekind ζ 函数的广义黎曼假设。对实类群特征分量足够稀疏的充分大指数，共轭素理想下降允许实类数被 \(p\) 整除。

`research/` 中的 Markdown 是各专题的推导和文献核对；Python、C++ 源文件用于复算，JSON 保存数值证书与核验记录。`research/lean/` 中的 Lean 源文件与检查记录覆盖选定的有限算术引理。它们仅对应手稿的局部步骤。可在仓库根目录运行以下两条命令，复算高指标结式并查看生成的证书；第一条命令会在本地重写相应 JSON：

```sh
python research/first_case_cumulant_resultant_checks.py
git diff -- research/first_case_cumulant_resultant_checks.json
```

外部资料见[文献综述](research/LITERATURE_REVIEW.md)与[形式化项目核对笔记](research/FORMAL_SOURCE_AUDIT.md)。其中 [isomorphic-ai/fermat 的参考版本](https://github.com/isomorphic-ai/fermat/tree/07b35d10984632caa14b1af26ec5dec2363ee920)可通过固定提交查阅。
