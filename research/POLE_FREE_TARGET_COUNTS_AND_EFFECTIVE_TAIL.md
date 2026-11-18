# 消去留数的目标计数、能量恒等式与有效尾界

日期：2026-11-15。接续[目标子域与留数控制](UNRAMIFIED_TARGET_FIELDS_AND_POLE_CONTROL.md)。本页在实际忠实不分歧目标的次数 \(p\) 子域上工作，不用完整 FLT 证明。取得三项解析归约：以相邻 Riesz 计数精确消去未知留数；给出与次数无关的能量逆界；以不依赖实际留数的显式常数，归约到 \(\log H=(5/3)p\log p+O(p)\) 的有限区间。有限积分所需的小量估计尚未证明。非忠实目标仍须保留前稿的全部行列因子。

## 1. 相邻阶数消去极点

设 \(p\ge13\)，\(E\) 为前稿忠实目标域，\([E:\mathbb Q]=p\)，签名 \((1,h)\)、\(h=(p-1)/2\)，绝对判别式 \(D=p^{p-2}\)。记其实际理想系数为 \(b(m)\ge0\)，实际 ζ 留数为 \(\kappa>0\)。固定 \(\sigma=3/5\)，定义
\[
R_k(Y)=\sum_{m\le Y}b(m)(1-m/Y)^k,\qquad
F_k(Y)=R_k(Y)-\frac{\kappa Y}{k+1},\qquad
B_k=B(2\sigma,2k+1).
\tag{1}
\]
对 \(k\ge2\)，有限和可逐项求导，端点项为零。于是
\[
\boxed{\quad
S_k(Y):=kR_{k-1}(Y)-(k+1)R_k(Y)
=YR'_k(Y)-R_k(Y)=YF'_k(Y)-F_k(Y).
\quad}\tag{2}
\]
它可以直接从正系数的两阶计数算出，完全不需要 \(\kappa\)。亦即
\[
S_k(Y)=\sum_{m\le Y}b(m)(1-m/Y)^{k-1}
\{(k+1)m/Y-1\}.
\tag{3}
\]
在 \(Y<1\) 时 \(S_k=0\)。定义无留数缺陷能量
\[
\mathfrak D_k=\frac1{B_k}\int_1^\infty
|S_k(Y)|^2Y^{-2\sigma-1}\,dY,\qquad
\mathfrak E_k=\frac1{B_k}\int_0^\infty
|F_k(Y)|^2Y^{-2\sigma-1}\,dY.
\tag{4}
\]
下面证明 \(k=p\) 及 \(k=p-1\) 所需积分无条件存在。这里的“无条件”指对实际满足所列域假设的目标，不声称每个 \(p\) 都存在这样的目标。

## 2. 不损失次数的逆界

**定理 1。** 令 \(f(x)=e^{-\sigma x}F_p(e^x)\)。则
\[
\boxed{\quad
B_p\mathfrak D_p
=\int_{\mathbb R}|f'(x)|^2\,dx
 +(1-\sigma)^2 B_p\mathfrak E_p.
\quad}\tag{5}
\]
特别地
\[
\mathfrak E_p\le \frac{\mathfrak D_p}{(1-\sigma)^2}
=\frac{25}{4}\mathfrak D_p.
\tag{6}
\]
**证明。** 由 (2)，\(e^{-\sigma x}S_p(e^x)=f'(x)+(\sigma-1)f(x)\)。在 \(x\to-\infty\)，\(f=-\kappa e^{(1-\sigma)x}/(p+1)\)；在 \(x\to+\infty\)，第 3 节给指数衰减。因此交叉项积分为
\((\sigma-1)[|f(x)|^2]_{-\infty}^{\infty}=0\)，得到 (5)。这不是把未知留数忽略掉：它在 \(x<0\) 的背景贡献，通过逆算子包含在 (5) 中。

等价的实际函数恢复式是
\[
F_p(Y)=-Y\int_Y^\infty\frac{S_p(u)}{u^2}\,du.
\tag{7}
\]
它由 \((F_p/Y)'=S_p/Y^2\) 和 \(F_p(Y)/Y\to0\) 得到。加权 Hardy 逆界 (6) 的常数在一般函数空间中最优：令 \(f\) 为越来越长区间上的近常数光滑函数，则 \(\|f'\|_2/\|f\|_2\to0\)。这不声称实际数域计数能达到等号。

此归约也没有引入一个与原能量毫无关系的高阶要求。由 (2)，极点主项相消后
\[
\mathfrak D_p\le
2p^2\frac{B_{p-1}}{B_p}\mathfrak E_{p-1}
+2(p+1)^2\mathfrak E_p,\qquad
\frac{B_{p-1}}{B_p}
=\frac{(2p-1+2\sigma)(2p+2\sigma)}{(2p-1)2p}<2.
\tag{8}
\]
所以若相邻两阶的正对数能量已有所需节省，改用 \(\mathfrak D_p\) 只增加 \(O(\log p)\) 的正对数成本。单一阶数的反向导数界不在此断言内。

不能在有限上限处直接套用 (6)。实际的有限区间恒等式是
\[
B_p\mathfrak D_p(H)=
\int_{-\infty}^{\log H}|f'|^2\,dx+
(1-\sigma)^2\int_{-\infty}^{\log H}|f|^2\,dx+
(\sigma-1)H^{-2\sigma}|F_p(H)|^2.
\]
最后一项为负；完整尾界或有效端点控制不可省略。第 4 节先控制完整 \(\mathfrak D_p\) 再使用 (6)，因此没有把有限积分偷换成全局积分。

## 3. 不用留数的显式尾常数

取
\[
\delta=\frac1{2\log p},\quad
d=h(1+2\delta)+1,\quad
g=p-d-1>0,\quad
G_p=\frac{\Gamma(p+1)\Gamma(1-\delta)}{\Gamma(p+1-\delta)}.
\tag{9}
\]
由 \(p\ge13\) 得 \(\delta<1/5\)。沿用前稿 \(m=\lceil\log_2p\rceil\)、\(Z_p(\delta)\)，有 \(m\le2\log p\)，故 \(\delta\le1/m\)。令
\[
A_p=\zeta(1+\delta)e^{Z_p(\delta)},\qquad
\begin{split}
J_0&=p\frac{1+\delta}{\delta}G_p(p+3)^d,\\
J_1&=\left(1+\frac{1+\delta}{p}\right)p!
\left(1+\frac3p\right)^d\frac{p^{d-p+1}}g,\\
C_p&=\frac{A_pD^{1/2+\delta}e^{3h}}{\pi}(J_0+J_1).
\end{split}
\tag{10}
\]
此 \(C_p\) 是明确可计算的上界，不是实际最佳常数。

**定理 2。** 对每个这样的实际 \(E\) 及 \(Y>0\)，
\[
|S_p(Y)|\le C_pY^{-\delta},\qquad
|F_p(Y)|\le\frac{C_p}{1+\delta}Y^{-\delta}.
\tag{11}
\]
**证明。** 在 \(\Re s>1\) 的反演核为
\[
S_p(Y)=\frac1{2\pi i}\int
(s-1)\beta_p(s)\zeta_E(s)Y^s\,ds,\qquad
\beta_p(s)=\frac{p!}{s(s+1)\cdots(s+p)}.
\]
因 \(\zeta_E=\zeta L_K(\chi)\)，右边界的绝对 Euler 界为 \(A_p\)。用数域 ζ 函数方程，及前稿
\[
|\Gamma_{\mathbb C}(1+\delta-it)/
\Gamma_{\mathbb C}(-\delta+it)|
\le e^3(3+|t|)^{1+2\delta},
\]
得到左边界估计
\[
|\zeta_E(-\delta+it)|
\le A_pD^{1/2+\delta}e^{3h}(3+|t|)^d.
\]
其中实位因子满足
\[
|\Gamma_{\mathbb R}(1+\delta-it)/
\Gamma_{\mathbb R}(-\delta+it)|\le3+|t|.
\]
最后一式可直接证：递推分母 Gamma 后，分子、分母实部分别为
\(a=(1+\delta)/2\)、\(b=1-\delta/2\)，且 \(b>a\)。Euler Beta 积分给比值的绝对值至多 \(\Gamma(a)/\Gamma(b)\)。再用 \(\Gamma(a)\le\sqrt\pi\)、\(\Gamma(b)\ge1\)，连同 \(\pi^{-1/2-\delta}|-\delta+it|/2\)，即得更强的 \((\delta+|t|)/2\) 界。

在此线上，\(|(s-1)/s|\le(1+\delta)/\delta\)。故 \(|t|\le p\) 的整段积分由 \(2J_0\) 控制；对 \(|t|\ge p\)，用
\[
|(s-1)\beta_p(s)|\le
\left(1+\frac{1+\delta}{p}\right)p!|t|^{-p},
\quad
(3+|t|)^d\le(1+3/p)^d|t|^d
\]
积分，得到 \(2J_1\)。\(g>0\) 保证绝对收敛。

移动轮廓时，\(s=1\) 的极点由 \(s-1\) 消去；\(s=0\) 处 \(\zeta_E\) 有 \(h\) 阶零点，消去 \(\beta_p\) 的单极点；没有跨过负整数极点。水平边以函数方程、条带多项式增长和分母衰减消去。于是得 (11) 第一式。第二式由 (7) 得到。相同论证对 \(p-1\) 阶及其导数也绝对收敛，因为 \(p-d-2>0\)。这同时补齐定理 1 的可积性依据。

## 4. 完整能量成为明确的有限积分

令
\[
\mathfrak D_p(H)=\frac1{B_p}\int_1^H|S_p(Y)|^2Y^{-2\sigma-1}\,dY.
\]
由 (11)，对任意 \(H\ge1\) 有
\[
0\le\mathfrak D_p-\mathfrak D_p(H)
\le\frac{C_p^2}{2(\sigma+\delta)B_p}H^{-2(\sigma+\delta)}.
\tag{12}
\]
取
\[
H_p=2^{K_p},\qquad
K_p=\max\left(1,\left\lceil
\frac{2\log C_p-\log[2(\sigma+\delta)B_p]}
{2(\sigma+\delta)\log2}\right\rceil\right).
\]
则尾能量至多为 1；原纯目标质量因此满足
\[
\boxed{\quad
\mathcal P_0(T)\ll
T+\log[p(T+3)]+\log\{1+\mathfrak D_p(H_p)\}.
\quad}\tag{13}
\]
这使用前稿的正对数质量接口及 (6)，所有乘数成本均为绝对常数。它不是已经证明所需小量，而是给出不含未知留数、不含未知无限尾的有限算术输入。

由 \(Z_p(\delta)=O(\log p/\log\log p)\)、Stirling 公式和 (9)–(10)，
\[
\log C_p=p\log p+O(p),\qquad
\boxed{\ \log H_p=\frac53p\log p+O(p).\ }
\tag{14}
\]
具体地，\(\log D^{1/2+\delta}=(p/2)\log p+O(p)\)；
\(\log J_0=(p/2)\log p+O(p)\)，而 \(J_1\) 不改变此上界量级，且 \(J_0\) 给匹配下量级。\(B_p\asymp p^{-2\sigma}\)。上述等式描述显式选择的界和截止，不是实际误差或必要最短长度。即使通过此有限输入，其他字符块、一般奇部及第一情形仍须分别闭合。

同一常数还给实际留数的有限恢复：
\[
\left|\kappa-\frac{p+1}{H}R_p(H)\right|
\le \frac{(p+1)C_p}{1+\delta}H^{-1-\delta}.
\tag{15}
\]
这由 (7) 或积分 \((R_p/Y)'=S_p/Y^2\) 得到。短范围内右端可能很大，不能据此称已精确计算留数。

## 5. 有限系数积分的可核验实现

每个整数区间 \(N<Y<N+1\) 上，令
\[
M_j(N)=\sum_{m\le N}b(m)m^j,\qquad
c_j(N)=-(j+1)(-1)^j\binom pjM_j(N).
\]
则 \(S_p(Y)=\sum_{j=0}^p c_j(N)Y^{-j}\)。先用整数多项式乘法计算平方的系数 \(q_j(N)\)，该区间的能量准确为
\[
\sum_{j=0}^{2p}q_j(N)
\frac{N^{-2\sigma-j}-(N+1)^{-2\sigma-j}}{2\sigma+j}.
\tag{16}
\]
这里只在最后的实幂端点使用 Arb 区间；前面的理想计数、幂和、平方系数均为精确整数。有限域系数沿用前稿两种独立构造的一致性证据。程序另在选定区间用 \(x=1/Y\) 的独立积分、直接逐理想计数核验 (16)，并强制拒绝 NaN。

实际 \(p=37\)、目标 \(u_{32}\) 的计算只覆盖 \(H=10^5\)。该范围的缺陷能量是完整函数在有限区间上的真实积分，不是把系数截断后再积分到无穷。其完整尾界由 (12) 单独保留；该上界并不小。不能用这些短范围值推断完整能量或零点。

| 实际积分上限 \(H\) | \(\mathfrak D_{37}(H)\)（显示近似，完整区间在证书中） |
| --- | --- |
| \(100\) | \(0.519305774329351\) |
| \(1000\) | \(0.669289001734304\) |
| \(10000\) | \(0.686847738992158\) |
| \(100000\) | \(0.690292183949266\) |

全部 99999 个整数区间以 (16) 积分，9 个选定区间另做独立积分和直接系数求和。12 组 Mellin 核恒等式及 16 组实、复 Gamma 比值核验通过。\(p=37\) 的显式参数为 \(\log C_p\approx274.476981266\)，保证尾能量至多 1 的幂次截止为 \(H_p=2^{541}\)。只积分到 \(10^5\) 时，(12) 的尾界仍为 \(e^{536.828070555}\)，因此短范围曲线的平缓不能作为完整能量上界。

## 6. 2026 年新文献的适用范围

1. Giulia Pelizzari，[An explicit bound on \(|\zeta_K(1+it)|\)](https://arxiv.org/abs/2610.32012)，v1，2026-10-23。核读原 PDF 第 1–4 页，图像检查第 1 页定理 1。它的直线 1 上界含
   \(C=e^{28.2n+5}(n+1)^{5(n+1)/2}D^{1/(n+1)}(\log D)^n\)，并有正项 \((n+1)C/2\)。代入当前 \(n=p,D=p^{p-2}\)，该项正对数为 \(O(p\log p)\)，不能替代 (13) 所需的更小临界带输入。网页抽取把参考文献作者 Backlund 误作作者、把参考文献日期误作发布日期；本页作者与日期以 PDF 首页为准。这里只核对所用定理和参数，没有宣称验证整篇预印本证明。

2. Anton Fehnker，[Explicit counting of ideals in number fields of arbitrary degree](https://arxiv.org/abs/2604.19681)，v1，arXiv 2026-04-21、正文日期 04-22。核读第 1–3 页，图像检查第 2 页定理 1.1。它显著改善次数依赖，但计数误差指数仍为 \(a=1-1/n\)，且适用阈值为 \(Y\ge(10n^2\sqrt D)^n\)。代入此域，阈值的对数为 \(\tfrac12p(p-2)\log p+O(p\log p)\)，远大于 (14)。

   即使忽略阈值，单独把绝对误差 \(CY^a\) 送入 Riesz 平滑也不降其指数。对连续密度模型 \(I(Y)=\kappa Y+cY^a\)，其误差在 \(R_k\) 中为 \(ckB(a+1,k)Y^a\)，在 \(S_k\) 中为 \((a-1)ckB(a+1,k)Y^a\)。系数不为零，\(a>\sigma\)，故该模型的加权尾能量发散。这是对“仅凭绝对误差上界”的适用性检查，模型不是实际数域计数。实际域由函数方程得到 (11)，二者并不矛盾；需要实际振荡信息才能从一般计数定理改善当前预算。

两份原 PDF、定理页图像保存在本地忽略目录，PDF 哈希写入证书。相关新结果没有作为 FLT 完整证明的黑箱，也没有用于替代上述自足的差分、能量和尾界推导。

## 7. 本轮结论与余项

已证的是极点消去、能量恒等式、显式尾界以及有限输入 (13)。尚缺的是该真实有限输入的统一小量估计；所需区间的巨大长度没有被计算到。未扩大连续指数覆盖，未消去非忠实矩阵问题，未闭合一般奇部及所有第一情形，完整 FLT 未证明。

复现入口：[程序](verify_pole_free_target_counts.py)、[证书](pole_free_target_count_checks.json)。本轮只写本地研究材料，不上传、不提交。
