# 平滑相关核与局部 Artin 计数

日期：2026-11-15。接续[有效剥离乘子与有限能量](EULER_SIEVE_MULTIPLIERS_AND_EFFECTIVE_ENERGY.md)。本页证明高阶平滑不会缩窄归一化的对数范数相关，给出没有次数、导子或区间个数损失的局部带符号计数上界，再将其接入原零点检测质量。有限实际核验用于检查全部相关与共同项，尚未证明所需全范围算术估计。完整 FLT 未完成。

## 1. 先限定哪些和可以交换

设 \(\sigma>0,\ k\ge1\) 为整数，\(c_m\) 为有限支撑的复 Hilbert 空间向量。内积可以取实际字符的概率平均；此时范数平方同时包含共同均值和方差。置
\[
R_c(Y)=\sum_m c_m(1-m/Y)_+^k,\quad
E_k(c)=\int_0^\infty\|R_c(Y)\|^2Y^{-2\sigma-1}\,dY,
\quad B_k=B(2\sigma,2k+1).
\tag{1}
\]
以下有限系数恒等式允许展开全部交叉项：
\[
E_k(c)=\sum_{m,l}\langle c_m,c_l\rangle I_k(m,l),\qquad
I_k(m,l)=\int_{\max(m,l)}^\infty
(1-m/Y)^k(1-l/Y)^kY^{-2\sigma-1}\,dY.
\tag{2}
\]
实际函数仅积分到 \(H\) 时，其系数在 \(m>H\) 严格无贡献，所以
\[
E_{\rm actual}(H)\le E_k(c^{\le H}).
\tag{3}
\]
右侧是**有限系数多项式**在全部 \(Y\) 上的能量，通常大于左侧；不等于实际函数的完整能量。整个无限算术二重和仍不能任意重排。

## 2. 对数相关宽度不随阶数缩小

令 \(u=|\log(m/l)|\)，归一化相关为
\[
C_k(m,l)=I_k(m,l)(ml)^\sigma/B_k.
\]

**定理 1。** 对所有 \(m,l>0,\ k\ge1\)，
\[
\boxed{\quad
e^{-\sigma u}\le C_k(m,l)
\le\min\{1,\,2^{2\sigma}e^{-\sigma u}\}.
\quad} \tag{4}
\]
特别地，\(1/2\le m/l\le2\) 时 \(C_k(m,l)\ge2^{-\sigma}\)，与 \(k\) 无关。

**证明。** 写 \(M=\max(m,l),a=\min(m,l)\)。因
\((1-a/Y)^k\ge(1-M/Y)^k\)，
\[
I_k(m,l)\ge M^{-2\sigma}B_k.
\]
上界一来自 Cauchy–Schwarz 及 \(I_k(m,m)=B_km^{-2\sigma}\)。第二个上界用
\[
I_k(m,l)\le M^{-2\sigma}B(2\sigma,k+1),
\quad
\frac{B(2\sigma,k+1)}{B_k}
=\prod_{j=k+1}^{2k}(1+2\sigma/j)<2^{2\sigma}.
\]
最后一个不等式由 \(\sum_{j=k+1}^{2k}1/j<\log2\)。证毕。

还可精确识别 \(k\to\infty\) 的极限。令 \(a_0=2\sigma\)。变量代换 \(v=k(m+l)/Y\) 给
\[
0\le\Gamma(a_0)-[k(m+l)]^{a_0}I_k(m,l)
\le \frac{\Gamma(a_0)a_0(a_0+3)}{k}.
\tag{5}
\]
此界对比值 \(m/l\) 一致。证明是在 \(v\le k/2\) 用
\(\log(1-z)\ge-z-z^2/[2(1-z)]\)，将与 \(e^{-v}\) 的差界为
\(e^{-v}v^2/k\)；在 \(v>k/2\) 用指数尾及
\(\mathbf1_{v>k/2}\le2v/k\)。因此
\[
C_k(m,l)\longrightarrow
\left(\frac{2\sqrt{ml}}{m+l}\right)^{2\sigma}.
\tag{6}
\]
高阶平滑降低 \(B_k\asymp_\sigma k^{-2\sigma}\) 的整体尺度，归一化后仍留下固定宽度的相关。对有符号交叉系数，不得把逐项核上下界直接当成完整二次型上下界。

## 3. 局部带符号计数定理

以下把双重相关上界改写成局部累积量，整个过程保留字符符号。定义
\[
g_k(t)=e^{-\sigma t}(1-e^{-t})^k\mathbf1_{t\ge0}.
\]
于是 \(\|g_k\|_2^2=B_k\)，且
\[
e^{-\sigma t}R_c(e^t)
=\sum_m b_m g_k(t-\log m),\qquad b_m=c_mm^{-\sigma}.
\tag{7}
\]
固定对数网格宽度 \(\eta>0\)。在第 \(j\) 块 \(j\eta\le\log m<(j+1)\eta\) 中置
\[
Q_j(v)=\sum_{\substack{m\text{ 在第 }j\text{ 块}\\
\log m-j\eta\le v}}b_m,\quad 0\le v\le\eta,\qquad A_j=Q_j(\eta).
\]
定义有限的两个**带符号**计数量
\[
\mathcal A=\sum_j\|A_j\|^2,\qquad
\mathcal B=\sum_j\int_0^\eta\|Q_j(v)\|^2\,dv.
\tag{8}
\]
共同均值在这些范数内；没有换成中心化方差。

**定理 2。** 对任何有限系数及任意 \(k\ge1\)，
\[
\boxed{\quad
\sqrt{\frac{E_k(c)}{B_k}}\le
\sqrt{S_{\sigma,k}(\eta)\mathcal A}
+V_{\sigma,k}\sqrt{\mathcal B},
\quad} \tag{9}
\]
其中
\[
S_{\sigma,k}(\eta)=1+2\sum_{d\ge1}C_k(1,e^{d\eta}),\qquad
V_{\sigma,k}=\frac{2}{\sqrt{B_k}}
\left(\frac{\sigma}{k+\sigma}\right)^\sigma
\left(\frac{k}{k+\sigma}\right)^k.
\]
这些可有效计算的常数满足统一上界
\[
S_{\sigma,k}(\eta)\le
2^{2\sigma}\coth(\sigma\eta/2),\qquad
V_{\sigma,k}^2\le4e(2\sigma)(3\sigma)^{2\sigma}.
\tag{10}
\]
所以可选不依赖 \(k\)、数域次数、导子、系数个数或网格块数的常数。

**证明。** 对单块作 Stieltjes 分部积分，保留内部全部部分和：
\[
\sum_{m\text{ 在第 }j\text{ 块}}b_mg_k(t-\log m)
=A_jg_k(t-(j+1)\eta)
+\int_0^\eta Q_j(v)g_k'(t-j\eta-v)\,dv.
\tag{11}
\]
主项的平移 Gram 核非负，行和为 \(B_kS_{\sigma,k}(\eta)\)，所以 Schur 界给其 \(L^2\) 范数至多 \(\sqrt{B_kS_{\sigma,k}(\eta)\mathcal A}\)。

将各块 \(Q_j\) 拼为 \(\mathbb R\) 上函数 \(Q\)，则余项恰为 \(Q*g_k'\)，且 \(\|Q\|_2^2=\mathcal B\)。函数 \(g_k\) 从零单调升到唯一极大值再降至零，因此
\(\|g_k'\|_1=2\max g_k=\sqrt{B_k}V_{\sigma,k}\)。向量值 Young 不等式控制余项，Minkowski 即给 (9)。\(k\ge1\) 时 \(g_k'\) 是可积弱导数，没有边界 Dirac 项。

第一个统一界由 (4) 的指数上界求和。为证第二个，在
\(0\le z\le1/(2k+1)\) 上积分得到
\[
B_k\ge\frac{e^{-1}}{2\sigma(2k+1)^{2\sigma}}.
\]
再用 \(\max g_k\le(\sigma/k)^\sigma\) 及 \((2k+1)/k\le3\)，即得 (10)。证毕。

导数还满足精确式
\(\|g_k'\|_2^2/B_k=\sigma(k+\sigma)/(2k-1)\)，作为独立积分检查。程序以 (4) 的指数尾给 \(S_{\sigma,k}\) 的严格上界，未以有限行和替代完整行和。

相较逐项绝对值相加，(8) 允许同一局部区间中的真实 Artin 项抵消，也允许少量块较大。它不要求所有普通计数的最坏点都满足平方根界。尚未证明实际巨大主区间上的 \(\mathcal A,\mathcal B\) 达到检测预算。

## 4. 消去平滑阶数的虚假收益

取前稿 \(X=p^4\) 或 \(X=\lceil p^{10/3}\rceil\) 的实际通用剥离函数，\(\sigma=3/5,\ k\ge p\)，完整能量由同一移线证明有限。定义归一化能量
\(\widehat E_{\chi,k}=E_{\chi,k}/B_k\)。

**定理 3。** 原有限高度正对数质量满足
\[
\mathscr P_p(T)\ll T+\log[p(T+3)]
+\sum_\chi\nu_\chi\log(1+\widehat E_{\chi,k}),
\tag{12}
\]
隐常数可与 \(k\) 无关。

**证明。** Mellin Plancherel 给
\[
\int_{\mathbb R}|\beta_k(\sigma+it)|^2
|\mathscr L_{\chi,X}(\sigma+it)-1|^2dt
=2\pi E_{\chi,k}.
\]
对 \(M_k(s)=1/\beta_k(s)=s\prod_{j=1}^k(1+s/j)\)，Euler 的双曲正弦乘积及调和和上界给
\[
|M_k(\sigma+it)|^2
\le e^{2\sigma}(k+1)^{2\sigma}|\sigma+it|^2e^{\pi|t|}.
\]
而 \(B_k\le\Gamma(2\sigma)/(2k)^{2\sigma}\)。因此
\[
\boxed{\quad
B_k|M_k(\sigma+it)|^2
\le e^{2\sigma}\Gamma(2\sigma)|\sigma+it|^2e^{\pi|t|}.
\quad} \tag{13}
\]
在有限高度上用 (13) 与 Jensen，再用原实际函数自身的有效正对数远端尾，得到 (12)。截断高度由原剥离函数的增长决定，与所选 Riesz 阶数无关。证毕。

因此单靠提高 \(k\) 让未归一化的 \(E_{\chi,k}\) 变小，并没有改进检测。新的自然对象是 \(\widehat E\)，与 (9) 完全匹配。

## 5. 接到明确有限的算术任务

设前稿上限 \(H\) 已保证原未归一化余能量小于 1，移线间隙为 \(\delta=\sigma-r\)。因 \(0<B_k<1\)，把上限增至
\[
H^\natural\ge H\,B_k^{-1/(2\delta)}
\tag{14}
\]
即可使归一化余能量小于 1：前稿两个尾项分别乘 \(B_k\) 及 \(B_k^{\sigma/\delta}\le B_k\)。
对 \(m\le H^\natural\) 的实际非基准系数使用 (3)、(9)，得到
\[
\widehat E_{\chi,k}\le1+
\left\{\sqrt{S_{\sigma,k}(\eta)\mathcal A_\chi}
+V_{\sigma,k}\sqrt{\mathcal B_\chi}\right\}^2.
\tag{15}
\]
固定 \(\eta\) 时，若能证明
\[
\sum_\chi\nu_\chi\log(2+\mathcal A_\chi+\mathcal B_\chi)
\ll p^\kappa
\tag{16}
\]
达到原检测预算，即可由 (12) 接到已有条件检测桥梁。这里没有算术主张被当成已证。

也可在每个字符支撑中取概率 Hilbert 空间，算 \(\mathcal A_S,\mathcal B_S\)，再作 Jensen。这是更强的算术平均充分条件；不把它与逐因子对数等同。

所有 \(Q_j(v)\) 都是有限实际加权 Artin 计数。在有限端点间它是常向量，故 (8) 只需计算端点平方范数乘对数间隔；不含无限求和或未知解析延拓。实质缺口现为这些局部计数的统一抵消，而非积分核的变化次数常数。

## 6. 新文献的适用范围

核读 Karl-Mikael Perfekt 的 2026 年 9 月 v2 原稿及第 3 页图像。其 Theorem 1.1 控制 \(\int_0^1|f(1/2+x)|dx\) 与 Dirichlet Hardy \(\mathcal H^1\) 范数，积分方向为实轴。[原文](https://arxiv.org/abs/2609.03855v2)。

若 \(f(s)=\sum_m c_m m^{-\sigma-s}\)，系数对角正是 \(\mathcal H^2\) 范数，但该定理控制原函数在 \(\Re s\ge\sigma+1/2\) 的水平区间；所需值在 \(\sigma+it\)。不能省掉这半个平面的移位。反向移位到目标直线后，系数平方和的权重变为 \(m^{-(2\sigma-1)}\)，不是已经控制的 \(m^{-2\sigma}\)。

这种区别有直接的有限反例。取任意 \(N\) 个 \(m\in[M,2M]\)，令
\(f(s)=N^{-1/2}\sum m^{-s}\)，则 \(\|f\|_{\mathcal H^2}=1\)，但
\[
|f(it)|\ge\sqrt N\cos(\log2)\quad(|t|\le1).
\tag{17}
\]
只需乘去共同相位 \(M^{-it}\)，逐项实部估计。把 \(c_m=m^\sigma/\sqrt N\) 代入 (1)，对应同一加权系数 \(b_m=1/\sqrt N\)，其平滑能量与对角之比也由 (4) 至少为 \(2^{-\sigma}N\)，对所有 \(k\) 成立。该例不是实际 Hecke 全函数的反例；它排除不使用 Artin 算术就从一般系数对角跳到所需竖直质量的路径。

## 7. 实际核验与未闭合部分

[程序](verify_local_artin_energy.py)及[证书](local_artin_energy_checks.json)独立检查正核公式、(4)–(6)、导数归一化、(13)，并对 \(p=37\) 的全部范数十万以内实际本原理想重算局部计数。共同均值与方差分开记录，未删除 21017 上的 36 个零 Artin 素理想。完整有限系数多项式能量、实际有限积分和局部上界明确区分。

实际有 268 个非基准本原范数块，\(k=37,\sigma=3/5\)。完整有限多项式的能量严格包在
\(0.00129500610653993634\) 附近，其中共同均值能量约为
\(0.00003708350062896077\)。实际函数只积分到十万的能量约为
\(0.000731795374\)，两者差额来自有限多项式在十万之后仍有尾，不是遗漏的原 Hecke 尾。

除以 \(B_k\) 后，该有限多项式的真实能量约为 \(0.25125548010200635\)，全局逐项三角上界约为 \(19.538497477751006\)。用 \(\eta=\log2\)，取得
\[
\mathcal A=0.2528382727841857\ldots,\qquad
\mathcal B=0.09837058188878434\ldots,
\]
其中共同均值分别贡献 \(0.008415712962271230\ldots\) 和
\(0.003800865466099314\ldots\)，均非零。完整行和上界为
\(7.941817711694832\)，\(V_{\sigma,37}<1.283049554978011\)，故 (9) 给归一化上界
\(3.310414024530393\)。程序对四种固定网格均验证了上界，未把这个短范围改善推广为全范围 \(p^\kappa\) 估计。

本页取得与次数无关的带符号局部计数上界和归一化质量接口，没有取得 (16) 的统一算术证明。完整 FLT、一般奇部和全部第一情形仍未闭合，连续指数覆盖没有扩大。材料仅在本地，不上传、不提交。
