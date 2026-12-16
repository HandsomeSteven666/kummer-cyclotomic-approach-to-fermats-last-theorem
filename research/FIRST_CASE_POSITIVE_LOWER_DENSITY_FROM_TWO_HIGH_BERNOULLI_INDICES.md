# 两个及三个高端 Bernoulli 指标排除第一情形的素数密度下界

**最终下界。** 设 \(\mathcal S_w=\{p>w:B_{p-k}\not\equiv0\bmod p\text{ 对某个奇数 }3\le k\le w\}\)。第 5 节得到下表。自然密度用素数计数作分母，对数密度用全体素数的 \(1/p\) 权作分母。每个数字都是对相应下极限的严格下界。

| 集合 | 下相对自然密度 | 下相对对数密度 |
|---|---:|---:|
| \(\mathcal S_5\) | \(2.026\%\) | \(4.218\%\) |
| \(\mathcal S_7\) | \(13.209\%\) | \(24.907\%\) |

以下第 1–4 节给出两个不同权矩阵及其初始估计，第 5 节在同一矩阵上改进复换基和多倍数区间的逐素估值。

若允许预先选取任意有限的高端指标窗口，则单项指标的矩阵对偶只出现深度二的原调和和。其结果是经典反射及结式判据所覆盖的素指数具有相对自然密度一。该结论及对每个固定窗口的上界见[深度二矩与素指数密度一](FIRST_CASE_DENSITY_ONE_FROM_BERNOULLI_NUMBERS_AND_DEPTH_TWO_MOMENTS.md)。

令 \(\mathcal S\) 为 \(p\ge7\) 中满足 \(B_{p-3},B_{p-5}\) 至少一个模 \(p\) 非零的素数集合，\(\pi_{\mathcal S}(x)=\#\{p\le x:p\in\mathcal S\}\)。则
\[
 \liminf_{x\to\infty}\frac{\pi_{\mathcal S}(x)}{\pi(x)}
    \ \ge\ \frac{24\log4-133/4}{99\cdot16}
    \ >\ 0.000013.                                                     \tag{1}
\]
在每颗这样的素指数上，第一情形与所需的两个高端不规则指标冲突。不限坐标排列或黄金条件。[每个第一情形点的第三及第五权必要条件](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md)

加入第七权有明显更强的结论。令 \(\mathcal S_7\) 为 \(p>7\) 中 \(B_{p-3},B_{p-5},B_{p-7}\) 至少一项模 \(p\) 非零的素数集合。第 4 节给出
\[
 \liminf_{x\to\infty}\frac{\pi_{\mathcal S_7}(x)}{\pi(x)}
     \ge 1-\sqrt{1-\frac{2(16\log4-27/2)}{225}}>0.03935.            \tag{1a}
\]
每个 \(p>7\) 的第一情形反例的指数必须同时整除这三个 Bernoulli 数的分子。第三、五权条件如前。对第七权，若 \(p\nmid R_7\)，则由所有重排的参数及反射得到 \(p\mid\operatorname{num}(B_{p-7})\)。这里 \(A_7(t)=1-62t+540t^2-1560t^3+1800t^4-720t^5\)，与其倒数多项式的结式为
\[
 R_7=435371499700322207780163=3\cdot7^5\cdot43^2\cdot223^3\cdot20521^2.
\]
唯一大于七的例外素数为 \(43,223,20521\)；它们的底二 Fermat 商 \(Q_p(2)=(2^{p-1}-1)/p\bmod p\) 依次为 \(25,189,1011\)。第一情形需要 \(Q_p(2)=0\)，故三颗均已排除。因而 \(\mathcal S_7\) 中**每颗**素数都排除第一情形。有限调和和生成元关系中“充分大”的限制仅用于素数密度估计。[任意轨道的逐权结式与反射](FIRST_CASE_CUMULANT_RESULTANTS.md) · [底二 Wieferich 判据及所用第一情形定理](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)

Matsusaka 于 2026 年 11 月 26 日发布的预印本定理 1.1 给出 \(\mathcal S\) 无穷。下文以其命题 2.3、引理 4.1 和命题 3.2 的复估计为输入，保留每个例外素的损失，推导 (1)。【本稿推导】[预印本原文，定理 1.1 与各局部估计](https://arxiv.org/html/2611.36287v1)

## 1. 非零行列式的尺度

沿用原文定义 2.2 的有理矩阵 \(K_m\)，置 \(D_m=\det K_m\)。其行标为 \(0\le i<2m\) 与权至多三的指标 \(\boldsymbol u\)，列标为 \(0\le j<m\) 与权至多四的指标 \(\boldsymbol v\)，分别含空指标，矩阵阶为 \(16m\)。对于**每个充分大的素数** \(\ell\)，取 \(m=4\ell\)，有
\[
 D_m\ne0,\qquad \log|D_m|\le(-24\log4+o(1))m^2.                     \tag{2}
\]
原文引理 3.1 在 \(4\cdot17^r\) 上运算。为检验改用 \(\ell\) 时的分母，先记
\[
 C_{ij}^{l}=[x^iy^j]\,(x+y+xy)^l,\qquad b_l(X)=\binom Xl .
\]
\(K_m\) 的每项由 \(\sum_l C_{ij}^l\Lambda_{\boldsymbol u*\boldsymbol v}(b_l)\) 给出，\(*\) 是有限多重调和和的谐和积。每个非空项的分母都是 \(\prod n_a^{\gamma_a}\)，其中 \(0<n_1<\cdots<n_d=l+1<3m,\ \sum\gamma_a=\operatorname{wt}(\boldsymbol u)+\operatorname{wt}(\boldsymbol v)\)，空项为零。

\(D_4\) 是固定非零有理数，其模 17 为 6。取 \(\ell>12\) 且不整除 \(D_4\) 的分子分母。以 \(\ell^{\operatorname{wt}(\boldsymbol u)}\) 乘对应行，以 \(\ell^{\operatorname{wt}(\boldsymbol v)}\) 乘对应列。因 \(n_a<12\ell<\ell^2\)，每项的 \(\ell/n_a\) 都是 \(\ell\) 进整数，模 \(\ell\) 只有所有 \(n_a\) 都被 \(\ell\) 整除的项留下。将各 \(n_a\) 除以 \(\ell\)，有 \(l+1=\ell(c+1)\)，原符号因 \(l-c\) 为偶数而保留。写 \(i=a\ell+s,\ j=b\ell+t,\ 0\le s,t<\ell\)。特征 \(\ell\) 的升幂公式给
\[
 C_{ij}^{c\ell+\ell-1}=C_{ab}^c C_{st}^{\ell-1},
\]
因为 \((x+y+xy)^{\ell-1}\) 对每个变量的次数都小于 \(\ell\)。故已缩放矩阵约化后是 \(K_4\) 与 \((C_{st}^{\ell-1})_{s,t}\) 的张量积，至多重排行列。后者在 \(s+t<\ell-1\) 处为零，反对角为 \(\binom{\ell-1}{s}\ne0\bmod\ell\)。这就给 \(D_m\ne0\)。固定 \(K_4\) 各项的分母所含的素数皆小于 12。原文命题 3.2 的复变换及 Hadamard 界对任意 \(m\) 成立，取此非零序列即得 (2)。[Matsusaka，引理 3.1 与命题 3.2](https://arxiv.org/html/2611.36287v1#S3)

## 2. 各素数的下界

写 \((x)_+=\max(x,0)\)。对 \(p\le3m/4\) 令 \(h_p=\lfloor\log(3m)/\log p\rfloor,\ E_p=83mh_p\)。对 \(p>3m/4\) 定义
\[
 E_p=28(3m-p)_+-12(2m-p)_++48(m-p)_++8(3m-2p)_+ .
\]
这后一式为原文行与列的非负缩放指数之和。最后令
\[
 H_p=\begin{cases}(16m-p)_+-8(3m-p)_+,&p>m,\\0,&p\le m.\end{cases}
\]
对于充分大的 \(m=4\ell\)，逐素有
\[
 v_p(D_m)\ge H_p-E_p
       -99m\,\mathbf1_{\{3m/4<p\le16m,\ p\in\mathcal S\}}.          \tag{3}
\]

* **\(p\le3m/4\)。** 此段一律用分母粗界。因为 \(n_a<3m\)，有 \(v_p(n_a)\le h_p\)。按行、列的权分别乘 \(p^{h_p\operatorname{wt}(\boldsymbol u)},p^{h_p\operatorname{wt}(\boldsymbol v)}\) 便整化每项。全体行列所需的总指数是 \(83mh_p\)，因为两组指标的权和分别为 17 与 49，且 \(2\cdot17+49=83\)。故 \(v_p(D_m)\ge-E_p\)，无需 \(p\) 上的任何消失条件。
* **\(3m/4<p\le16m,\ p\notin\mathcal S\)。** Matsusaka 记 \(V_p\) 为所有权一至六的有限多重调和和在 \(p\) 处消失。该范围内的指标只有有限个。原文第 1 节所用的 Kaneko–Zagier 低权关系在 \(\mathcal A=(\prod\mathbf F_p)/(\bigoplus\mathbf F_p)\) 中将这些值表示为 \(Z(3),Z(5),Z(3)^2\) 的有理线性组合。故除一个固定有限素数集外，\(p\notin\mathcal S\) 即给 \(V_p\)。当 \(m\) 足够大，该固定集合已全部进入前一段。此时 \(p^2>3m\)，原文引理 4.1 给局部整化总指数 \(E_p\)。在 \(p>m\) 时，\(i<p-m\) 的行可用原文命题 2.3 从秩至多 \(p\) 的有限调和矩阵得到，其余行最多 \(8(3m-p)_+\) 条。整化矩阵的秩亏至少 \(H_p\)，故 \(v_p(D_m)+E_p\ge H_p\)；当 \(p\le m\)，整性本身给出同式。
* **\(3m/4<p\le16m,\ p\in\mathcal S\)。** 因 \(p^2>3m\)，分母粗界的每个 \(n_a\) 至多含一位 \(p\)，故 \(v_p(D_m)\ge-83m\)。此区间 \(E_p\ge0,\ H_p\le16m\)，于是相对于 \(H_p-E_p\) 的损失至多 \(99m\)。每个 \(p\) 在误差中只计一次。
* **\(p>16m\)。** 全部分母是 \(p\) 单位，故 \(v_p(D_m)\ge0=H_p-E_p\)，不论 \(V_p\) 是否成立。

这些局部积分性和秩计算分别见[Matsusaka，引理 4.1、引理 4.3、引理 4.4 的证明](https://arxiv.org/html/2611.36287v1#S4)。

## 3. 对不满足两个整除的素数计数

由素数定理或分部求和，对固定 \(0<a<b\) 有
\(\sum_{p>am}(bm-p)_+\log p=(\tfrac12(b-a)^2+o(1))m^2\)。因此
\[
 \sum_p H_p\log p=(193/2+o(1))m^2,\qquad
 \sum_p E_p\log p=(519/4+o(1))m^2 .
\]
第一式的常数为 \((15^2-8\cdot2^2)/2\)。第二式在 \(p\le3m/4\) 给 \(249/4\)，因为 \(h_p>1\) 的小素数仅贡献 \(O(m^{3/2}\log m)\) 的增量；其余部分给 \(135/2\)，由 \(E_p\) 中四项分别积分。这里对权函数使用素数定理，与 \(\mathcal S\) 的分布无关。

对 (3) 乘 \(\log p\) 求和，再用 \(\log |D_m|=\sum_p v_p(D_m)\log p\) 与 (2)，得
\[
 \sum_{\substack{3m/4<p\le16m\\p\in\mathcal S}}\log p
 \ \ge\ \left(\frac{\Delta}{99}-o(1)\right)m,\qquad
                   \Delta=24\log 4-133/4>0.                          \tag{4}
\]
任给充分大的 \(x\)，取不超过 \(x/64\) 的最大素数 \(\ell\)，则由素数定理 \(\ell\sim x/64\)，且有限个 \(D_4\) 的坏素已排除。于是 \(m=4\ell\sim x/16,\ 16m\le x\)。每颗计入 (4) 的素数贡献至多 \(\log x\)，再用 \(\pi(x)\sim x/\log x\) 即得 (1)。

从原始有限和独立重建 \(64\) 阶矩阵给出 \(D_4\bmod17=6\)。有理数运算重算两个积分为 \(193/2,519/4\)，实球计算给 (1) 的常数为 \(0.0000132984008064\ldots\)。[矩阵与常数复算](verify_first_case_two_bernoulli_density.py)

这一结论保证满足两项排除中至少一项的素指数具有正下相对密度，不能断定某个指定的剩余指数属于 \(\mathcal S\)。Chen 等人的密度一部分正则定理涉及 \(k\le\sqrt p/(\log p)^\alpha\) 的低指标 \(B_k\)，与黄金必要条件中的 \(B_{p-m}\) 所在高端不重合。Kubota–Leopoldt 插值按 \(k\bmod(p-1)\) 取支，相邻高端偶指标对应不同支，一支幂级数的零点界没有给出这些支的共同上界。[黄金权与高端区间](FIRST_CASE_GOLDEN_EULERIAN_CONTENT_AND_THE_DEGREES_AT_TWO_CENTRES.md) · [Chen 等，部分正则定理及 \(p\) 进 \(L\) 函数推论](https://arxiv.org/abs/2602.05090)

## 4. 第七权与一个行列对称的矩阵

记 \(V^{(7)}_p\) 为每个权 \(1\) 至 \(7\) 的非空指标 \(\boldsymbol k\) 的严格有限多重调和和 \(\zeta_p(\boldsymbol k)\) 消失。对所有充分大的 \(p\notin\mathcal S_7\)，此条件成立。权至六的生成元如第 2 节；Hessami Pilehrood、Hessami Pilehrood 和 Tauraso 给出权七的单个生成元 \(S_{p-1}(1,6)\equiv B_{p-7}\pmod p\)。该表用弱序求和，弱序与严格序由相邻分块合并及容斥互换，权保持不变。[生成元原表及权七证明](https://www.ams.org/tran/2014-366-06/S0002-9947-2013-05980-6/S0002-9947-2013-05980-6.pdf#page=4)

**矩阵与复绝对值。** 取全部权至多四的指标组成集合 \(\mathcal I_4\)，包括空指标，两端都用同一集合
\(\{0,\dots,m-1\}\times\mathcal I_4\) 标记。在第 1 节原有线性泛函下定义
\[
 A_m[(i,\boldsymbol u),(j,\boldsymbol v)]
   =\Lambda_{\boldsymbol u*\boldsymbol v}(b_i b_j),\qquad a_m=\det A_m.
\]
这给一份新的 \(16m\) 阶对称矩阵。逐项重建得 \(a_5\equiv2\bmod17\)。当 \(\ell>10\) 是素数且 \(a_5\) 是 \(\ell\) 单位时，取 \(m=5\ell\)。各项的分母基数 \(n_a\le i+j+1<10\ell<\ell^2\)，第 1 节同样的分行分列缩放留下 \(A_5\otimes(C_{st}^{\ell-1})\)；因此所有这些 \(a_m\) 非零。固定 \(A_5\) 的分母基数至多 9，所以只须排除有限多颗 \(\ell\)。对 \(0<R<4\)，原复换基 \(Q_i(X)=[z^i]\exp(Xg(z)),\ g(z)=2\log((1+z/4)/(1-z/4))\) 给换基后矩阵元 \(O_R(R^{-i-j})\)。有限个权至八的函数 \(\Lambda_{\boldsymbol k}(e^{zX})\) 在 \(|\operatorname{Im}z|<2\pi\) 内的解析性由多对数微分递推得到，可沿用到任意固定权。两端变换均保持行列式。两端指数总和等于 \(32\binom m2\)，故 Hadamard 界及 \(R\uparrow4\) 给出
\[
                  \log|a_m|\le(-16\log4+o(1))m^2.                  \tag{5}
\]

**秩。** 当 \(V^{(7)}_p\) 成立且 \(i+j\le p-2\) 时，新矩阵元模 \(p\) 等于
\[
    \sum_{n=1}^p b_i(n-1)b_j(n-1)
                    \zeta_n(\boldsymbol u)\zeta_n(\boldsymbol v).
\]
对此处的权八还需说明原引理的延伸。设 \(\boldsymbol k\ne\varnothing\)，权 \(w\le8\)，\(\boldsymbol k^\vee\) 为 Hoffman 对偶，\(L_{\boldsymbol k}(t)\) 为在最大求和指标上加幂 \(t^{n_d}\) 的有限多对数。Sakugawa–Seki 的对偶及反序公式给
\[
 L_{\boldsymbol k}(1-t)
   =(-1)^{w-1}\bigl(L_{\boldsymbol k^\vee}(t)-
                     L_{\boldsymbol k^\vee}(1)\bigr).
\]
具体地，Matsusaka 引理 2.1 证明中两次把星号有限多对数换为反序严格有限多对数时，每一修正项均含某个非空真尾的星号和，其权至多 \(w-1\le7\)，故由 \(V_p^{(7)}\) 消去。对偶公式中剩余的常数就是上式最后一项。取 \(1\le j+1\le p-1\) 的系数便消掉此常数，用 Pascal 恒等式得到 \(\sum_{n=1}^{p}b_j(n-1)\zeta_n(\boldsymbol k)=\Lambda_{\boldsymbol k}(b_j)\)。空指标的和为 \(\binom p{j+1}=0\bmod p\)。再由 \(b_0,\ldots,b_{p-2}\) 是 \(p\)-整基且谐和积展开保持总权，得到所需的矩阵元等式。其右侧是经由 \(\mathbf F_p^p\) 的矩阵乘积，秩至多 \(p\)。[Sakugawa–Seki，定理 2.11 及推论 2.7](https://arxiv.org/abs/1509.07653) · [Matsusaka，引理 2.1、命题 2.3 的系数推导](https://arxiv.org/html/2611.36287v1#S2)

**每颗素的分母与损失。** 置 \(h_p=\lfloor\log(2m)/\log p\rfloor\)，定义
\[
 E'_p=\begin{cases}98mh_p,&p\le m,\\40(2m-p)_+,&p>m,\end{cases}
 \qquad
 H'_p=\begin{cases}0,&p\le m,\\
                 (16m-p)_+-16(2m-p)_+,&p>m.\end{cases}
\]
则有
\[
    v_p(a_m)\ \ge\ H'_p-E'_p
            -15m\,\mathbf1_{\{m<p\le16m,\ p\in\mathcal S_7\}}.      \tag{6}
\]
对 \(p\le m\)，每项的分母基数小于 \(2m\)，按行列的权缩放即得 \(98m h_p\)，其中 \(98=2\sum_{\boldsymbol u\in\mathcal I_4}\operatorname{wt}(\boldsymbol u)\)。所有低权生成元关系所涉的固定有限例外，随 \(m\) 增大均落在这里。

对于 \(m<p<2m\)，每个严格递增的分母元组至多有一个被 \(p\) 整除的基数，若有则为 \(n_b=p\)。写 \(\boldsymbol s\) 为 \(\boldsymbol u*\boldsymbol v\) 中的一项，\((\gamma_1,\ldots,\gamma_d)=\boldsymbol s^\vee\)，\(\nu(\boldsymbol s)\) 为 \(\boldsymbol s\) 中 1 的个数。Hoffman 对偶的切口定义给
\[
 \gamma_b\le \nu(\boldsymbol s)+\mathbf1_{b>1}+\mathbf1_{b<d},
 \qquad \nu(\boldsymbol s)\le\nu(\boldsymbol u)+\nu(\boldsymbol v).
\]
第一式因为第 \(b\) 块内部除可能的两端外都给 \(\boldsymbol s\) 的 1；第二式因为谐和积合并两项不会新增 1。若 \(b<d\)，有 \(l+1=n_d>p\)，而 \(i,j<p,\ l-i\le j\)。故整数 \(C_{ij}^l\) 中的 \(\binom li\) 被 \(p\) 整除。若 \(b>1\)，固定后缀后，越过 \(n_b=p\) 之前的求和恰为 \(\zeta_p(\gamma_1,\ldots,\gamma_{b-1})\)；其权至多七，在 \(V^{(7)}_p\) 下再补回一位 \(p\)。没有被 \(p\) 整除基数的项已为 \(p\) 进整数。

令 \(u=(2m-p)_+\)。含有 \(n_b=p\) 的矩阵项必在两个指标都满足 \(i,j\ge p-m\) 的 \(16u\) 行及 \(16u\) 列内，因为 \(p\le i+j+1\)。在这些行、列分别按该指标的 \(\nu(\boldsymbol u),\nu(\boldsymbol v)\) 乘以 \(p\) 的相应幂，总指数 \(E'_p=40u\)，其中 \(\sum_{\mathcal I_4}\nu=20\)。刚才逐项估值表明，在 \(V^{(7)}_p\) 下这已整化全矩阵；不依赖 \(V^{(7)}_p\)，也只需对上述 \(16u\) 行各多乘一个 \(p\) 即可整化。

若 \(p\notin\mathcal S_7\)，\(i<p-m\) 的行在缩放后是上述秩至多 \(p\) 的矩阵的部分行再作列缩放。其余行共 \(16u\) 行。因此 \(v_p(a_m)+E'_p\ge H'_p\)。若 \(p\in\mathcal S_7\)，刚才的无条件整化给 \(v_p(a_m)\ge-E'_p-16u\)，相对 \(H'_p-E'_p\) 的损失至多 \(H'_p+16u=16m-p<15m\)。

对于 \(2m\le p\le16m\)，无需清分母，所有矩阵元都在 \(i+j\le p-2\) 范围。若 \(V^{(7)}_p\) 成立，秩亏至少 \(16m-p\)；否则整性使损失最多 \(16m-p\le14m\)。对 \(p>16m\) 无条件整性即可。证完 (6)。

**带权素数计数。** 素数定理给 \(\sum E'_p\log p=(98+20+o(1))m^2\)，且
\[
    \sum H'_p\log p
       =\left(\frac{15^2-16}{2}+o(1)\right)m^2.
\]
记 \(C=16\log4-27/2>0\)。在 (6) 的证明中每颗例外素的实际损失至多 \(16m-p\)。保留此权，结合 (5) 与有理数乘积公式得
\[
 W(m):=\sum_{\substack{m<p\le16m\\p\in\mathcal S_7}}(16m-p)\log p
       \ \ge\ (C-o(1))m^2.                                           \tag{7}
\]
上式先在 \(m=5\ell\) 上成立。任取大实数 \(y\)，置 \(m=5\ell\le y\)，其中 \(\ell\) 为不超过 \(y/5\) 的最大素数。素数定理给 \(m\sim y\)。把左端移至 \(y\) 时，共同区间内各项只增大，因左端点移动而失去的总量至多 \(16y(\vartheta(y)-\vartheta(m))=o(y^2)\)。因此 (7) 对所有充分大的实数尺度有效。

写 \(T(x)=\sum_{p\le x,\ p\in\mathcal S_7}\log p\)，令 \(s=(T(16m)-T(m))/m\)。分部求和与素数定理给
\[
 W(m)=\int_m^{16m}(T(t)-T(m))\,dt
 \le \int_m^{16m}\min\{sm,t-m\}\,dt+o(m^2).
\]
这里在整个区间上一致地有 \(\vartheta(t)-\vartheta(m)=t-m+o(m)\)，且 \(0\le s\le15+o(1)\)。上界积分为 \((15s-s^2/2+o(1))m^2\)，所以 \(s\ge15-\sqrt{225-2C}-o(1)\)。取 \(L=\liminf T(x)/x\)，从 \(T(16m)=T(m)+sm\) 得 \(16L\ge L+15-\sqrt{225-2C}\)。此外 \(\pi_{\mathcal S_7}(x)\ge T(x)/\log x\)，再用素数定理即得 (1a)。

**相对对数密度。** 将 (7) 对 \(m\in[1,X]\) 按 \(dm/m^3\) 积分，左端至少为 \((C-o(1))\log X\)。交换有限求和与非负积分，每颗出现的素数 \(p\le16X\) 在乘以 \(\log p\) 之前所得的系数至多
\[
     \int_{p/16}^p\frac{16m-p}{m^3}\,dm=\frac{225}{2p}.
\]
令 \(F(x)=\sum_{p\le x,\ p\in\mathcal S_7}(\log p)/p\)。代入 \(X=x/16\) 得
\[
 \liminf_{x\to\infty}\frac{F(x)}{\log x}\ \ge\ \frac{2C}{225}.
\]
再对 \(F\) 以 \(1/\log t\) 分部求和，\(\sum_{p\le x,\ p\in\mathcal S_7}1/p
 =F(x)/\log x+\int_2^x F(t)\,dt/(t\log^2 t)\)，故
\[
 \liminf_{x\to\infty}\frac{\sum_{p\le x,\ p\in\mathcal S_7}1/p}
                            {\sum_{p\le x}1/p}
          \ \ge\ \frac{2C}{225}>0.07716.                            \tag{8}
\]
分母与 \(\log\log x\) 渐近等价。上述界均针对三个指标的并集，单个指定指标或素数剩余类的分布仍待确定。[基础矩阵、积分与常数的复算](verify_first_case_two_bernoulli_density.py)

## 5. 不同带宽与多个分母倍数的定量改进【本稿推导】

以下 \(w=5,7\) 分别用 \(K_m,A_m\)，以 \(A,B\) 记行、列的度数个数，以 \(N_r,N_c\) 记每个度数的指标个数。两组参数是 \((A,B,N_r,N_c)=(2m,m,8,16),(m,m,16,16)\)，矩阵均为 \(16m\) 阶。所需消失条件分别是权至六、权至七的有限多重调和和全消失。第 2、4 节给出在 \(\mathcal S_w\) 以外对此断言的依据。置
\[
 \alpha_5=2/3,\quad \alpha_7=1/2,\qquad
 C_5=16\log(16/3)+8\log(8/3)-4271/144,\quad
 C_7=16\log4+47/6 .
\]
这里 \(\alpha_w\) 规定开始使用多倍数估计的素数范围。两种情形共同得到
\[
 \sum_{\substack{\alpha_wm<p\le m\\p\in\mathcal S_w}}16m\log p
 +\sum_{\substack{m<p\le16m\\p\in\mathcal S_w}}(16m-p)\log p
 \ \ge\ (C_w-o(1))m^2.                                             \tag{9}
\]

**复估计的左右带宽。** 对任意 \(a>0\)，令
\[
  g_a(z)=a\log\frac{1+z/(2a)}{1-z/(2a)}.
\]
有 \(g_a(0)=0,g_a'(0)=1\)，所以 \([z^i]\exp(Xg_a(z))\) 与 \(b_i(X)\) 有同一最高项 \(X^i/i!\)。把行、列分别换为 \(g_a,g_b\) 的基都保持行列式。因为圆盘到右半平面的分式变换在 \(|z|<2a\) 内取正实部，故 \(|\operatorname{Im}g_a(z)|<a\pi/2\)。只要 \(a+b=4\)，第 4 节所用的解析函数即可在这两个圆盘之积上取值。各取稍小的闭圆盘并用 Cauchy 与 Hadamard 估计，最后让两半径分别趋近 \(2a,2b\)。对于 \(K_m\)，度数和分别为 \(16m^2+O(m),8m^2+O(m)\)。取 \((a,b)=(8/3,4/3)\) 后得
\[
 \log|\det K_m|\le
  -\big(16\log(16/3)+8\log(8/3)-o(1)\big)m^2 .
\]
对 \(A_m\) 仍取 \(a=b=2\) 得 (5)。[Matsusaka 的矩生成函数与解析带](https://arxiv.org/html/2611.36287v1#S3)

**一般的行列指数。** 若 \(p^2>A+B\)，给行、列以下整化指数
\[
 r_{i,u}=\nu(u){\bf1}_{i+B\ge p}+\lfloor i/p\rfloor+
                  (\lfloor(i+B)/p\rfloor-1)_+,\qquad
 t_{j,v}=\nu(v){\bf1}_{j+A\ge p}+\lfloor j/p\rfloor.                \tag{10}
\]
在各自的消失条件下 (10) 即可整化。不假定消失时，只须在每个满足 \(i+B\ge p\) 的行再加一。为证，沿用 \(s\in u*v\)、Hoffman 对偶 \(\gamma=s^\vee\)、\(l+1=n_d\le i+j+1\) 的记号。按 \(J=\{b:p\mid n_b\}\) 分组，记 \(h=|J|\)。若 \(h=0\)，分母是单位。若 \(h>0\)，对各被选对偶块的内部连续 1 分别计数，有
\[
 \sum_{b\in J}\gamma_b
 \le \nu(s)+2h-\mathbf1_{1\in J}-\mathbf1_{d\in J}
 \le \nu(s)+h+\lfloor l/p\rfloor-\mathbf1_{1\in J}.
\]
第二式因为除可能的末端外，被选项均为 \([1,l]\) 中互异的 \(p\) 倍数。系数 \(C_{ij}^l\) 至少贡献 \(\lfloor l/p\rfloor-\lfloor i/p\rfloor-\lfloor j/p\rfloor\) 位。若首个被选位置 \(b>1\)，冻结该位置及后缀，将首项至 \(n_b=cp\) 之间的和按 \((0,p),\ldots,((c-1)p,cp)\) 分块。模 \(p\) 后得若干严格调和和乘积之和，每项至少含一个非空因子，其权至多 \(\operatorname{wt}(s)-1\)。因此在消失条件下补回一位。结合 \(h\le\lfloor(i+B)/p\rfloor\)、\(\nu(s)\le\nu(u)+\nu(v)\) 即得 (10)。若消失不可用，上述证明最多缺这一位；含分母倍数一律要求 \(i+B\ge p\) 及 \(j+A\ge p\)。[原多倍数组合引理及证明](https://arxiv.org/html/2611.36287v1#S4)

还可以作两次缩减。第一，\(p>(A+B)/2\) 时 \(h\le1\)。记 \(d_1(s)\) 为连续 1 串的最大长度，空串取零。单个对偶块的内部给相邻的 1，故上式中 \(\nu(s)\) 可换为 \(d_1(s)\)。谐和积中一串相邻的 1 只能由两指标各自的一段相邻的 1 交错形成，因为一旦合并，两项之和至少为二。因此 \(d_1(s)\le d_1(u)+d_1(v)\)，(10) 中两处 \(\nu\) 可相应换成 \(d_1\)。权至四仅 \((1,2,1)\) 因此少一位，权至三均不变。

第二，对 \(K_m\) 上述单倍数范围中的 \(p>13m/8\)，在可含倍数的每行再加一，同时把可含倍数的每列的 \(d_1(v)\) 换成 \((d_1(v)-1)_+\)。任一可能的分母位置上合计指数不减，条件失效时照旧仅须在可含倍数的行再加一。共有 11 个列指标含 1，而对此区间，含倍数的行数至多 \(8(3m-p)_+\)，列的度数个数为 \(\min(m,(3m-p)_+)\)。故所省的总指数为 \(8p-13m\)（\(13m/8<p\le2m\)）或 \(3(3m-p)_+\)（\(p>2m\)）。这些缩减都给可用整数指数，且在 \(i<p-m\) 的行仍为零，故第 2、4 节中秩下界 \(H_p,H'_p\) 原样适用。

**分别积分。** 记新总指数为 \(E\)。当 \(p\le \alpha_wm\) 时仍用无条件权缩放。固定小素的额外指数总贡献为 \(O(m^{3/2}\log m)\)，见第 2 节。以下只列改动；每一个分段一次式都用素数定理按 \(t=p/m\) 积分。

* 对 \(K_m\)，在 \(2m/3<p\le3m/4\)，第 2 节的 \(E_p\) 需多计 \(i+m\ge4p\) 的行，共 \(8(3m-4p)\)；此时 \(E/m=156-112t\)。较原权缩放 \(83m\) 节省积分 \(19/36\)。最长连续串在 \(3m/2<p<3m\) 节省的积分为 \(\int_{3/2}^{2}1\,dt+\int_2^3(3-t)\,dt=1\)。第二次缩减又节省 \(33/16\)。故 \(\sum E\log p/m^2\to519/4-19/36-1-33/16=18167/144\)，秩积分仍为 \(193/2\)。
* 对 \(A_m\)，在 \(m/2<p\le m\)，(10) 的总和为 \(40m+32(m-p)+16(2m-2p)+16(2m-3p)_+\)。前两项分别是所有 \(\nu\) 及两边 \(i,j\) 的整部；后两项数 \(i+m\ge2p,3p\) 的行。故 \(E/m\) 在 \((1/2,2/3]\) 为 \(136-112t\)，在 \((2/3,1]\) 为 \(104-64t\)，较原 \(98m\) 分别节省积分 \(41/9,142/9\)。在 \(m<p<2m\) 的最长串改进再节省 \(\int_1^2 2(2-t)\,dt=1\)。故 \(\sum E\log p/m^2\to118-41/9-142/9-1=290/3\)，秩积分仍为 \(209/2\)。

**未消失的素数。** 对 \(\alpha_wm<p\le m\)，两矩阵的受影响行均不超过 \(16m\)，此段无须秩下界。对 \(p>m\)，可受影响的行数分别至多 \(8(3m-p)_+\)、\(16(2m-p)_+\)。加上原来使用的有符号下界 \(H_p,H'_p\)，在 \(m<p\le16m\) 处恰为 \(16m-p\)；对 \(p>16m\) 只需无条件整性。若 \(p\le \alpha_wm\)，无条件的权缩放已处理全部素数。与相应复上界代入乘积公式就得 (9)。已知非零列 \(m=4\ell,5\ell\) 仍分别适用。为将 (9) 延伸到每个实尺度 \(y\)，取该列中 \(m\le y\) 且 \(m\sim y\)。核的跳跃点在 \(\alpha_wm,m,16m\)，移动各端点跨过的素数对数和均为 \(o(y)\)，每项权为 \(O(y)\)。其余共同区间的线性权只相差 \(O(y-m)\)，故总误差 \(o(y^2)\)。

**密度。** 令 \(u_w=1-\alpha_w\)，且 \(K_w(t)\) 在 \((\alpha_w,1]\) 等于 16，在 \((1,16]\) 等于 \(16-t\)，其他处为零。与 (8) 相同，对每颗素的积分核为
\[
 \int_0^\infty mK_w(p/m)\,\frac{dm}{m^3}
    =\frac{16u_w+225/2}{p}.
\]
因此 \(1/p\) 加权的下相对对数密度至少为 \(C_w/(16u_w+225/2)\)。

对于普通下相对自然密度，记 \(T_w(x)=\sum_{p\in\mathcal S_w,\,p\le x}\log p\)，\(s=(T_w(16m)-T_w(\alpha_wm))/m\)。在前段 \((\alpha_wm,m]\) 至多有 \((u_w+o(1))m\) 对数质量，每单位质量权为 16，大于后段最大权 15。后段用第 4 节的积分上界。具体地，若前段有 \(bm\) 质量，\(0\le b\le\min(s,u_w)+o(1)\)，则 (9) 除以 \(m^2\) 后至多
\[
  16b+15(s-b)-(s-b)^2/2+o(1).
\]
右端在可用范围内随 \(b\) 增大。于是 \(s\ge s_w-o(1)\)，其中
\[
 s_w=\begin{cases}C_w/16,&C_w\le16u_w,\\
 u_w+15-\sqrt{225-2(C_w-16u_w)}, & C_w>16u_w.\end{cases}
\]
取 \(L_w=\liminf T_w(x)/x\)，由区间递推得 \(16L_w\ge \alpha_wL_w+s_w\)。所以普通下相对自然密度至少为 \(s_w/(16-\alpha_w)\)。同一估计实际上在每个区间 \((x/24,x]\)（两指标）和 \((x/32,x]\)（三指标）内成立：取 \(m=x/16\)，将区间对数质量除以 \(\log x\)，再用素数定理计算区间素数总数，即得各自区间相对比例的同一下极限界。两指标使用第一支，三指标使用第二支，代入即得篇首数表。[矩阵、组合不等式、四个密度界的精确复算](verify_first_case_two_bernoulli_density.py)
