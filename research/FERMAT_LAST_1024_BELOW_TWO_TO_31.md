# 指数区间 \(2^{31}-1024\le p<2^{31}\) 的两种费马情形

本文给最后 1,024 个整数的独立证明。文中记录的早期区间空档现已全部闭合。[整段区间的证明](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md)

**定理。** 对 \(2\,147\,482\,624\le p<2\,147\,483\,648\) 中的全部 47 个素数，\(x^p+y^p=z^p\) 没有正整数解。两种情形分别给出矛盾。对其中 19 个不规则素数，第二情形有两项独立的算术检验，分别保证实圆分域的下降能继续。所用外部有限输入是 Hart、Harvey、Ong 的不规则指标表。以下没有重新枚举这 47 个素数的全部偶指标。[原论文及计算范围](https://arxiv.org/pdf/1605.02398) · [作者数据目录](https://web.maths.unsw.edu.au/~davidharvey/index.php?page=research)

因此，凡正整数 \(n\) 被这 47 个素数之一整除，\(x^n+y^n=z^n\) 均无正整数解。确实，对 \(p\mid n\) 把三坐标分别提升至 \(n/p\) 次幂，就是已排除的指数 \(p\) 的等式。

## 1. 指数表与第一情形

作者的完整压缩数据最后一块含有本区间的全部行。复算从完整的压缩块重构单块流并核对其 CRC，按行选出区间，再独立枚举区间内全部素数，对齐 47 行。取每行包括结尾换行的原始 ASCII 字节，依次连接，其 SHA-256 为 be4d9d3eb31f49d61aa0adef69922be78b3f5edbb47c79380b84c4d4a0d2122a。结果有 28 个正则素数，14 个只有一个不规则指标，5 个有两个指标，合计 24 个不规则对。

若 \(p\nmid xyz\)，Wieferich 必要条件给 \(2^{p-1}=1\bmod p^2\)。对 47 个 \(p\) 全部直接计算 \(((2^{p-1}\bmod p^2)-1)/p\)，均非零。比如最大指数 \(p=2^{31}-1\) 的值为 \(69\,273\,666\)。这里还可直接用 \(2^{31}=p+1\) 及 \(31\mid p-1\)，得到该值为 \((p-1)/31\)。因此区间内没有第一情形反例。28 个正则素数的第二情形由库默尔正则素数定理给出。[由原边权一相位直接得到 Wieferich 条件，式 (7)](FERMAT_MULTIPLICITIES_ALONG_THE_CYCLOTOMIC_TOWER.md#31-返回第一层时对全部原素的限制) · [正则素数证明的独立形式化](https://afm.episciences.org/16046)

## 2. 在每一步实下降中保留一颗辅助素数

设 \(I_p\) 为该指数的完整不规则偶指标集，\(t_i=2-\zeta_p^i-\zeta_p^{-i}\)。用各自最小的完全分裂素数 \(\ell=ep+1\)，选阶 \(p\) 的 \(\xi\bmod\ell\)，直接计算
\[
       U_k=\prod_{i\in\mathbf F_p^\times/\{\pm1\}}
                       (2-\xi^i-\xi^{-i})^{[i^{-k}]_p}\bmod\ell
                   \quad(k\in I_p).
\]
全部 24 个符号 \(U_k^e\) 都不是一。各乘积从模 \(p\) 的原根及其逆元两个方向遍历全部 \((p-1)/2\) 个共轭对，所得 \(U_k\) 逐项一致。每个 \(\ell\) 的素性以试除核对，\(e\) 的最大值为 70。对每个非不规则偶权，相应的实圆分单位已在 \(p\) 处非零。不同权线独立，再由圆分单位指数公式得到 \(p\nmid h(\mathbf Q(\zeta_p)^+)\)。因此不分歧偶根式空间由这些不规则权的单位线张成，辅助素的全部共轭标记联合起来检测整个空间。[单位与根式的证明，第 5 节](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#5-同一颗辅助素数处理两种情形) · [Sinnott 的圆分单位指数定理](https://annals.math.princeton.edu/1978/108-1/p05)

还要保证每个后继实态都保留这些标记。对每个 \(p\)，证书给素数标签集 \(B\)，各标签不整除 \(\ell-1\)，并给每个标签一个非零系数 \(c_b\bmod p\)，使 \(\sum_{b\in B}c_b b^k=0\bmod p\) 对全体 \(k\in I_p\) 成立。写 \(s=|B|,\ S=\sum_{b\in B}b\)。程序逐行核对
\[
         p(p-1-2s)>\ell+1+(p-1)(3S-2)\sqrt\ell .
\]
两侧先移项、核验左差为正，再精确平方比较。标签均为不同素数，因此点数定理的独有极点推论适用。在每个可达实态，\(\ell\) 上方的全部标记都落在高因子 \(J_0\)。在这些标记上，实范数比 \(n_i/n_j\) 的剩余都是 \(p\) 次幂。上段的联合检测使比值在原实域内有根。取 \(i\ne\pm j\) 开根后，后继态的右端理想为 \(J_0^2\)，其素理想支撑严格更小。选支撑最小的实态即得矛盾。这个最小性论证排除了第二情形，包括反例在 \(p\) 处的所有深度。[高因子保留的推论 1.1 及下降式 (4)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

例如 \(p=2\,147\,482\,693,\ \ell=40p+1=85\,899\,307\,721,\ \xi=68\,719\,935\,124\)。两个不规则指标依次是 \(583\,674\,396,\ 1\,003\,657\,922\)，两个 \(U_k^e\bmod\ell\) 分别为 \(81\,276\,666\,002,\ 27\,576\,005\,703\)。取标签 \(3,7,11\) 及系数 \(1\,487\,619\,930,\ 1\,690\,793\,471,\ 1\)，同时消去两个权。最大的非正则指数 \(2\,147\,483\,579\) 只有指标 \(175\,704\,524\)，在 \(\ell=20p+1\) 的单位符号为 \(26\,786\,800\,475\)。

上述 19 颗辅助素也分别给第一情形的另一个矛盾。每行的第二组下标关系消掉所有奇权 \(p-k,\ k\in I_p\)。若其有效标签数为 \(s'\)、标签和为 \(S'\)，证书逐行核验 \(p^2\nmid\ell-1\) 和 \(p(p-2s')>\ell+1+2S'(p-1)\sqrt\ell\)。点数定理由此迫使三对坐标的剩余比全部落在 \(0,\infty,1,-1\)。权一读数排除前两种，后两种则迫使三个带符号坐标模 \(p\) 相等，与三者和为零、\(p>3\) 且第一情形坐标均非零矛盾。[奇权点数定理 3 及四种比值的处理](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#4-第一情形与最小非零费马商)

## 3. 直接排除深层单位

同一批 \(p,k\) 还可用不同的算术量完成第二情形。置 \(m=(p-1)/2\)，令
\[
 A_k=\frac1p\sum_{a=1}^{m}a^{k-1},\qquad
 B'_k=\frac1p\sum_{a=1}^{m}a^{k+p-2}.
\]
两项对不规则对均为整数。在本区间的 24 对上直接核对 \(2^k\ne1\bmod p\)，故圆分单位深度的第二位由
\[
       d_k=\frac{(1-k)A_k+kB'_k}{2(2^{-k}-1)}\bmod p
\]
确定。本地逐对计算两个半和模 \(p^2\)，除去 \(p\) 后取上述组合。24 项全部非零。例如上节双指标例的两项依次为 \(1\,870\,915\,220,\ 2\,137\,118\,730\)，单指标末例的值为 \(1\,936\,389\,130\)。由深度公式 \(d_k\ne0\) 等价于 \(p^3\nmid\mathrm{num}(B_{kp})\)。在上节已核实的实单位指数下，这排除了全部深层单位方向。历史下降的准备等式把两个特殊单位之比放在这个零空间中，故实域中可以开根。再次得到支撑严格减小的矛盾。此证明再也无须在后继上跟踪 \(\ell\) 的标记。[半和公式与提升数字](SECOND_CASE_HALF_SUM_BOUND_EXTENSION.md) · [从伯努利数到深层单位](BERNOULLI_DEPTH_BRIDGE.md) · [单位相等时的严格下降](SECOND_CASE_PAIR_COLLISION.md)

Hart、Harvey、Ong 第 7 节对 Iwasawa 不变量所检验的线性组合不同。上式的 24 个非零值是为本区间重新算得。两种下降共用作者给出的不规则指标完整性以及圆分域基础。复算文件保存所有 \(p,k,\ell,\xi\)、单位值、两组下标关系、费马商和深度位。[Hart–Harvey–Ong，第 7 节](https://arxiv.org/pdf/1605.02398#page=13) · [区间算术证书](fermat_upper_dyadic_interval.json)

## 4. GitHub 手稿与复算

在 leanprover-community/flt-regular 的固定版本中，主定理 flt_regular 的假设为 \(p\) 正则且 \(p\ne2\)。其源码按 \(p\mid abc\) 分别调用 caseII 和 caseI。这与本区间 28 个正则指数所用定理吻合。另查 anthropics/fermats-last-theorem 的总证明说明，作者列出的全称论证沿 Frey、Serre、Ribet、Wiles 和 Taylor–Wiles 的路线。本文的非正则下降没有引用该全称结论。这两项核对均以公开的定理陈述及路线为限。[正则素数主定理的固定源码，第 20–26 行](https://github.com/leanprover-community/flt-regular/blob/e66a0cf8a2a9712c414788a98d1020fd8fa52d32/FltRegular/FltRegular.lean#L20-L26) · [全称形式化的作者说明](https://github.com/anthropics/fermats-last-theorem#fermats-last-theorem-in-lean-4)

在 isomorphic-ai/fermat 的提交 07b35d10984632caa14b1af26ec5dec2363ee920 中，通用引理 realPrincipalGeneratorElimination_of_plusClass 以实类数不被 \(p\) 整除为前提，结论是历史下降所需的实主元消元。公开入口有 \(1381\) 的定指数定理，作者仍将 \(1831\) 目录标为在建。本节核对了该提交的源码和定理陈述。上述 47 个指数由本稿的算术和引用的纸面下降证明，本次没有运行该 GitHub 工程的 Lean 构建。[通用引理及其假设](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat/Irregular/VandiverHistoricalAssemblyPrime.lean#L50-L60) · [定指数入口](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat.lean#L140-L141) · [作者对 1831 的说明](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/README.md#L38-L40)

在项目根目录可复算。第一条重读原始压缩块并核对保存的有限关系，第二条还重新计算全部单位乘积和伯努利半和。

    python research/verify_fermat_upper_dyadic_interval.py --source
    python research/verify_fermat_upper_dyadic_interval.py --full

[复算入口](verify_fermat_upper_dyadic_interval.py)
