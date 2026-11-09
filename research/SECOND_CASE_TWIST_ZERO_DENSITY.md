# 第二情形的完全分裂投影与零点密度

沿用[作用核商域](SECOND_CASE_ACTION_KERNEL_DETECTION.md)的 \(G=N\rtimes\Delta\)、\(U\)、\(d=|U|\)、\(a=(p-1)/d\)、\(E=K^U\) 及 \(M=L^\Delta\)。这里 \(L/K\) 对应一个非零深层实单位字符，是不分歧循环 \(p\) 次扩张。使用检测行进行费马下降时仍保留 (P+)。本页把检测的零点条件改成带计数下界的内部窗口，并证明靠近 \(\Re s=1\) 的一段可以无条件从该窗口中去掉。

## 1. 完全分裂用到全部作用核扭曲

置 \(H=N\times U=\operatorname{Gal}(L/E)\)。取 \(\Delta\) 在 \(\widehat N\setminus\{1\}\) 上的轨道代表集 \(A\)，每个轨道长 \(a\)，故 \(|A|=d\)。对 \(\psi\in\widehat U\) 定义
\[
R_\psi=\bigoplus_{\alpha\in A}\operatorname{Ind}_H^G(\alpha\otimes\psi),
\qquad Z_\psi(s)=L(s,R_\psi).
\]
每个诱导表示不可约，因其限制到 \(H\) 是一组不同的一维字符的和，且互异轨道给不同的诱导表示。它们有次数 \(a\)。由 Artin 归纳公式，\(Z_\psi\) 是 \(d\) 个 \(E\) 上非平凡有限阶 Hecke \(L\) 函数之积，因而全纯。

记 \(g=(n,b)\in N\rtimes\Delta\)。若 \(b\notin U\)，诱导迹为零。若 \(b\in U\)，对所有 \(\alpha\) 和 \(\Delta/U\) 陪集求和恰好遍历 \(\widehat N\setminus\{1\}\)，所以
\[
\operatorname{tr}R_\psi(g)=\psi(b)\big(p\,\mathbf 1_{n=0}-1\big).
\]
在 \(U\) 上作 Fourier 平均后，仅保留 \(b=1\)。因此正规表示减去 \(\Delta\) 的膨胀正规表示，恰为 \(a\bigoplus_\psi R_\psi\)。逐素数比较 Euler 因子，得到
\[
\frac{\zeta_L(s)}{\zeta_K(s)}=\prod_{\psi\in\widehat U} Z_\psi(s)^a.
\tag{1}
\]
相同的迹公式给 \(Z_1=\zeta_M/\zeta\)。完全分裂投影则要用全部扭曲，因为在 \(U\) 上，\(\mathbf 1_{b=1}\) 的 Fourier 系数全部为 \(1/d\)。即使允许任意复系数，也不能用少于 \(d\) 项的固定线性组合逐个重建这一投影。

在 \(p\) 处，惯性群是 \(\Delta\)，限制 \(\operatorname{Ind}_H^G(\alpha\otimes\psi)\) 到它是 \(\operatorname{Ind}_U^\Delta\psi\)。故每个诱导因子在 \(\psi=1\) 时的导子指数为 \(a-1\)，其余为 \(a\)。两者在 \(p\) 外均不分歧。复共轭不在 \(U\) 中，因而每个诱导因子的正负惯性特征空间均为 \(a/2\) 维。这里使用标准的[归纳、导子与 Artin 局部因子](https://kskedlaya.org/ant/chap-artin.html)。

## 2. 近 \(1\) 的零点总质量

固定[正权平均](SECOND_CASE_BOUNDED_ZERO_WINDOW.md)的参数 \(P,x,r,b,F,W,\mu,y_*,T\)，允许 \(T=O(\log p)\)，并记 \(\beta_*(p)\) 为该文两种选择中的任一个。该文通过 Bombieri–Vinogradov 给出同一个密度一集合。设 \(N_{\rm high}(\delta)\) 计全部 \(Z_\psi\) 中满足
\[
\Re\rho\ge1-\delta,\qquad 1/(2\log p)<|\Im\rho|\le T
\]
的零点，按重数及因子计数。

用 [Thorner–Zhang 定理 4.8](https://arxiv.org/html/2412.01802v2#S4.SS3) 于阿贝尔扩张 \(L/E\)。每个 \(H\) 的一维特征的有限导子范数至多 \(p\)，因为 \(L/E\) 在 \(p\) 上驯分歧，且 \(E\) 唯一的 \(p\) 上素理想范数为 \(p\)。于是原文参数满足
\[
q_{L/E}\le p^{a+1},\qquad
\mathcal Q_{L/E}\le a^a(pd)p^{a+1},\qquad
\log\!\big(\mathcal Q_{L/E}\max(1,T)^a\big)\le6a\log p
\]
对充分大的 \(p\) 成立。定理可能剔除的异常零点在实轴，本来就在当前计数之外。由 (1) 中 \(Z_\psi\) 的 Hecke 因子描述，全部被计零点属于该定理所统计的 \(H\) 特征，其中每个所用 Hecke 特征至多列入一次。故存在绝对常数 \(C_0\ge1\)，使
\[
N_{\rm high}(\delta)\ll p^{C_0a\delta}.
\]
当 \(d>1\)，取
\[
\delta=\frac{\log d}{2 C_0 a\log p}.
\tag{2}
\]
则 \(N_{\rm high}(\delta)\ll\sqrt d\)。在显式公式的归一化零点和里，每个 \(Z_\psi\) 零点的系数为 \(a/p\)。并且
\[
\frac{|x^\rho W(\rho)F(\rho)|}{\mu}\le W(\beta)y_*^{\beta-1}
\le W(1)\qquad(\beta=\Re\rho).
\tag{3}
\]
第一步用正权矩界及 \(|W(\rho)|\le W(\beta)\)。第二步因为 \(W(t)y_*^{t-1}\) 在 \(0\le t\le1\) 递增，取对数后导数为 \(\log y_*-\sum_{j=1}^3(t+j)^{-1}>0\)。故这些近 \(1\) 零点的全部贡献绝对值除以 \(\mu\) 后为 \(O(d^{-1/2})\)。如果作用阶 \(a\) 固定，(2) 给出宽度趋于 \(1/(2C_0 a)\) 的实部带，而不是仅有 \(O(1/\log p)\) 宽。

## 3. 缺少检测素数所需的内部零点数

设 \(N_{\rm mid}\) 计全部 \(Z_\psi\) 中的内部窗口
\[
\beta_*(p)<\Re\rho<1-\delta,\qquad
\frac1{2\log p}<|\Im\rho|\le T.
\tag{4}
\]
在上文的密度一集合中，如果该字符没有检测素数
\[
\ell\le p^3/120,\qquad \ell\equiv1\bmod p,\qquad
\ell\not\equiv1\bmod p^2,
\]
则
\[
N_{\rm mid}\ \ge\
\big(1-o(1)-O(d^{-1/2})\big)\frac{p}{a}
\frac{W(1)}{W(1-\delta)}\,y_*^\delta.
\tag{5}
\]

**证明。** 用 (1) 替换原显式公式中的 \(Z\) 零点和。若一个零点在多项因子中出现，按各自重数相加，所以其系数由原来的 \(v/p\) 乘重数换成 \(a/p\) 乘新重数。原高处零点估计、靠近实轴的正号、实部至多 \(\beta_*(p)\) 的误差和素数幂删减界因此仍然适用。第 2 节再将最靠近 \(1\) 的部分计入 \(O(\mu/\sqrt d)\) 的误差。完全分裂素数主项仍为 \((W(1)-o(1))\mu\)。若不存在指定的检测素数，则截到 \(x=P^3/120\) 后也没有这样的素数，去掉非一次幂和 \(\ell\equiv1\bmod p^2\) 后的正权检测和为零。因此窗口 (4) 的零点必须抵消至少 \((W(1)-o(1)-O(d^{-1/2}))\mu\) 的主项。按 (3) 的单调性，每个窗口零点最多提供 \((a/p)\mu W(1-\delta)y_*^{-\delta}\) 的抵消。相除即得 (5)。证毕。

当 \(d\to\infty\)，式 (5) 尤其要求 \(\gg d\,y_*^\delta\) 个零点。对固定 \(a\) 和固定实部边界 \(1/2<\beta_*<2/3\)，可取常数高度 \(T\)，而这个必要零点数至少为 \(\gg_a p^{1+c_a}\)，其中 \(c_a>0\)。相反，如果每个深层方向都低于其 (5) 的下界，就有足够的完全分裂检测行，原下降在 (P+) 下排除第二情形。\(d\) 有界时 (5) 的误差可能过大，仍可用[原零点窗口充分条件](SECOND_CASE_BOUNDED_ZERO_WINDOW.md)。这里没有取得内部窗口的无条件零点上界，因此尚未新增无条件覆盖的指数。

2026 年的 [《Counting zeros of Artin \(L\)-functions》](https://arxiv.org/abs/2606.31441) 研究按高度计数。这里需要对内部窗口的实部另作限制，按高度的总零点数不能给出所需上界。[复算程序](second_case_twist_zero_density_checks.py)核对诱导迹、Fourier 投影、惯性导子和零点预算的参数代入。[证书](second_case_twist_zero_density_checks.json)
