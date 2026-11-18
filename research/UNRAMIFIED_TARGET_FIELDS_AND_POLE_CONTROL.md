# 不分歧目标子域、留数控制与中心化理想计数

日期：2026-11-15。接续[线性单位块及目标项最小权重](LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md)。本页单独处理不能稀释的纯目标轴，区分忠实与非忠实作用，证明在直线 1 上的统一多项式界，并在忠实情形控制相应次数 \(p\) 数域的留数。临界带的剩余任务可写成该数域的中心化正系数理想计数能量。尚未证明所需能量节省，完整 FLT 未完成。

## 1. 实际不分歧目标与次数 \(p\) 子域

设 \(K=\mathbb Q(\zeta_p)\)，\(n=p-1=2h\)，\(v\) 是实际非零偶权重 \(j\) 的处处不分歧 Kummer 线，\(M=K(v^{1/p})\)。令
\[
r=1-j\bmod n,\quad d=\gcd(r,n),\quad q=n/d,\quad
U=\ker(\Delta\xrightarrow{a\mapsto a^r}\mathbb F_p^\times).
\]
其中 \(d\) 为奇数，\(q\) 为偶数。已有证明给
\[
\operatorname{Gal}(M/\mathbb Q)=N\rtimes\Delta,\qquad N=C_p,
\]
且 \(U\) 是阶 \(d\) 的中心子群。取补群固定域 \(E=M^\Delta\)，则 \([E:\mathbb Q]=p\)，不同补群所得域同构。其正规闭包为 \(M^U\)，群为 \(C_p\rtimes H\)，\(|H|=q\)。

**定理 1。** 该域的签名为 \((1,h)\)，并且
\[
|D_E|=p^{n-d},\qquad
E\otimes\mathbb Q_p\simeq\mathbb Q_p\times
(K_\lambda^U)^d,\qquad
\zeta_{E,p}(s)=(1-p^{-s})^{-d-1}.
\tag{1}
\]

**证明。** 用 \(G\) 在 \(p\) 个仿射点上的置换表示。复共轭为乘子 \(-1\)，恰有一个不动点、\(h\) 对交换点。目标扩张在 \(K\) 的主素理想 \(\lambda\) 处完全分裂，故 \(p\) 的分解群为一个补群 \(\Delta\)。它在仿射点上有一个单点和 \(d\) 个长度 \(q\) 的轨道，对应 (1) 的局部分解。次数 \(q\) 的局部因子全驯分歧，判别式指数为 \(q-1\)，总指数 \(d(q-1)=n-d\)。其余有限素数不分歧，得到结论。这里使用分解群、局部域分解及导子—判别式基础，不使用完整 FLT。

## 2. 忠实商与非忠实矩阵

若 \(d=1\)，仿射置换表示恰为 \(1+\operatorname{Ind}_N^G\chi_v\)，所以包括 \(p\) 处在内
\[
\boxed{\quad
L_K(s,\chi_v)=\zeta_E(s)/\zeta(s),\qquad
|D_E|=p^{p-2}.
\quad} \tag{2}
\]
商按解析延拓解释，是整函数。分母的零点已在分子中抵消。

若 \(d>1\)，(2) 一般不成立。令 \(K_0=K^U\)，取非零 \(N\) 字符的 \(d\) 个 \(H\)-轨道代表 \(\chi_i\)，以及 \(U\) 的全部特征 \(\eta\)。将 \(\chi_i\) 平凡延拓到 \(N\times U\)，定义
\[
A_{i,\eta}(s)=
L_{K_0}(s,\psi_i\eta).
\]
这些都是非平凡有限阶 Hecke 函数，因而全纯。Artin 归纳给**行恒等式**
\[
L_K(s,\chi_i)=\prod_{\eta\in\widehat U}A_{i,\eta}(s),
\tag{3}
\]
而次数 \(p\) 域给的是**列恒等式**
\[
\zeta_E(s)/\zeta(s)=\prod_{i=1}^d A_{i,1}(s).
\tag{4}
\]
若 \(\widetilde\eta\) 是 \(\eta\) 到 \(\Delta\) 的任一延拓，则一般列为
\[
\frac{L_E(s,\widetilde\eta\circ N_{E/\mathbb Q})}
{L_{\mathbb Q}(s,\widetilde\eta)}
=\prod_{i=1}^d A_{i,\eta}(s).
\tag{5}
\]
这些式子由稳定子 \(N\times U\) 的表示归纳直接推出；所有扭曲均保留。

尤其原行在 \(p\) 处的局部因子为 \((1-p^{-s})^{-1}\)，平凡列则为 \((1-p^{-s})^{-d}\)，已经不同。各 \(A_{i,1}\) 的绝对导子为 \(p^{q-1}\)，非平凡驯扭曲的为 \(p^q\)，故行的导子为 \(p^{n-1}\)，平凡列的为 \(p^{n-d}\)。乘积的行列换序只控制带符号对数总和，不能上界逐行正对数。例如任意 \(d\ge3\) 的正数矩阵，第一行全为 \(e^A\)、第二行全为 \(e^{-A}\)、其余全为 1：全部列积为 1，逐行正对数平均却为 \(A\)。这是数值不等式的模型，不是实际 Hecke 值的反例。

## 3. 把圆分 ζ 上界推进到 \(1+p^{-2}\)

沿用[近 1 的圆分 ζ 定理](FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md)的
\(m=\lceil\log_2p\rceil\)、\(L=\lceil m/\lfloor\log_2m\rfloor\rceil\) 及显式常数 \(R_p\)。
对 \(0<\delta\le1/m\)，定义
\[
R_p(\delta)=R_p+\frac{4(p-1)}{p-2}
\log\frac1{m\delta},\qquad
Z_p(\delta)=2R_p(\delta)-\log(1-p^{-1-\delta}).
\]
原证明中，剩余次数至少二的部分已在指数 1 处绝对控制，故完全不变。完全分裂部分的 Brun–Titchmarsh 积分改为
\[
2(1+\delta)p^{-\delta}
\int_{\log2}^{\infty}\frac{e^{-\delta u}}u\,du
\le 10+4\log(1/\delta).
\]
这正是将旧式的 \(10+4\log m\) 替换掉。因此
\[
\boxed{\quad
\log\zeta_K(1+\delta)\le Z_p(\delta).
\quad} \tag{6}
\]
补回 \(p\) 因子已包含在 \(Z_p\) 中。特别地
\[
Z_p(p^{-2})=
16\log p+O(\log p/\log\log p).
\tag{7}
\]
Brun–Titchmarsh 是这里明确使用的标准筛输入，原出处及具体非完全分裂估计在所引前稿中。

## 4. 在直线 1 上没有线性次数损失

**定理 2。** 若 \(L_K(s,\chi)\) 是当前族的非平凡有限阶 Hecke 函数，参数
\(Q_\chi=|D_K|N\mathfrak f_\chi\le p^{2p-3}\)，则对 \(0<\delta\le\min(1/2,1/m)\)，
\[
\boxed{\quad
\log^+|L_K(1+it,\chi)|
\le Z_p(\delta)+\frac\delta2\log Q_\chi
+h\delta\{\log(3+|t|)+5\}.
\quad} \tag{8}
\]

**证明。** 右边界 \(1+\delta\) 的绝对 Euler 界为 \(e^{Z_p(\delta)}\)。左边界 \(-\delta\) 用原 Hecke 函数方程。统一 Gamma 比值界为
\[
\left|\frac{\Gamma_{\mathbb C}(1+\delta-it)}
{\Gamma_{\mathbb C}(-\delta+it)}\right|
\le e^3(3+|t|)^{1+2\delta}.
\tag{9}
\]
一个直接验证是用
\(\Re\psi(x+it)\le\log(3+|t|)+3\)，\(1/2\le x\le3/2\)，
沿 \(x\) 从 \(1-\delta\) 积分至 \(1+\delta\)，再用 Gamma 递推。
具体地，将 Euler 级数
\[
\Re\psi(x+it)=-\gamma+
\sum_{a\ge0}\left\{\frac1{a+1}
-\frac{a+x}{(a+x)^2+t^2}\right\}
\]
在 \(M=\lceil|t|\rceil+1\) 处分开。前段至多为 \(1+\log M\)。尾段拆成
\((x-1)/[(a+1)(a+x)]\) 与
\(t^2/[(a+x)((a+x)^2+t^2)]\)，其正部由平方、立方倒数积分分别界为小于 \(0.556\) 和 \(1.167\)。丢掉 \(-\gamma<0\)，即得所用常数 3，独立于 \(\delta\)。

条带宽 \(w=1+2\delta\)，在 \(s=1+it\) 处左边界的 Poisson 核质量为 \(\delta/w\)，且
\[
P(u)\le\frac{\pi\delta}{w^2}e^{-\pi|u|/w},\qquad
\int |u|P(u)\,du\le2\delta/\pi.
\]
把左边界的
\((1/2+\delta)\log Q_\chi+3h+hw\log(3+|t-u|)\)
积分，导子项恰为 \((\delta/2)\log Q_\chi\)，Gamma 项至多为 (8) 的最后一项。固定阶整函数的水平边由标准条带屏障消去，未假设任何无零点区域。证毕。

取 \(\delta=p^{-2}\)，得到对全部实际因子的无条件界
\[
\log^+|L_K(1+it,\chi)|
\le16\log p+O(\log p/\log\log p)
+O(\log(3+|t|)/p).
\tag{10}
\]
这控制直线 1，未控制直线 \(3/5\)。

忠实目标的次数 \(p\) 域留数满足
\[
\boxed{\quad
\kappa_E:=\operatorname{Res}_{s=1}\zeta_E(s)
=L_K(1,\chi_v)>0,\qquad
\log^+\kappa_E\le16\log p+O(\log p/\log\log p).
\quad} \tag{11}
\]
这是该域的统一多项式留数上界，不是临界带能量上界。对非忠实目标，不能用行值 (8) 冒充列积 (4) 的留数。

## 5. 纯目标转为中心化正系数理想计数

本节取忠实目标，\(\sigma=3/5,\ k=p\)，
\[
R_{E,k}(Y)=\sum_{N\mathfrak a\le Y}(1-N\mathfrak a/Y)^k,\qquad
F_{E,k}(Y)=R_{E,k}(Y)-\frac{\kappa_EY}{k+1},
\]
\[
\mathfrak E_E=\frac1{B(2\sigma,2k+1)}
\int_0^\infty |F_{E,k}(Y)|^2Y^{-2\sigma-1}\,dY.
\]
这使用次数 \(p\) 域的全部整理想，系数非负；减去的是实际极点主项。

**定理 3。** 此能量无条件有限，且
\[
\int_{\mathbb R}|\beta_k(\sigma+it)\zeta_E(\sigma+it)|^2dt
=2\pi B(2\sigma,2k+1)\mathfrak E_E.
\tag{12}
\]
证明：在 Riesz 反演中跨过 \(s=1\) 的极点，留数为 \(\kappa_EY/(k+1)\)。\(s=0\) 处 \(\zeta_E\) 至少有 \(h\) 阶零点，消去 \(\beta_k\) 的极点。移至 \(-1/4\) 后，Gamma 比值的竖直幂为 \(3p/4<k\)，故
\(F_{E,k}(Y)=O_E(Y^{-1/4})\)。在 \(Y<1\)，它恰为 \(-\kappa_EY/(k+1)\)，也平方可积。再在 \(0<\Re s<1\) 用 Mellin Plancherel，得 (12)。

特别地，小于 1 的整个背景贡献严格为
\[
\frac{\kappa_E^2}
{(k+1)^2(2-2\sigma)B(2\sigma,2k+1)},
\tag{13}
\]
由 (11) 其正对数仅为 \(O(\log p)\)。这个极点背景已经进入预算，未知的是其余实际波动。

固定函数 \(\zeta(s)\) 的倒数在这条直线上的正对数，虽有可积的零点奇性，但满足
\[
\int_{t_0-1}^{t_0+1}\log^+|1/\zeta(3/5+it)|\,dt
\ll\log(3+|t_0|).
\tag{14}
\]
一个不使用 RH 的证明：对整函数 \(G(s)=(s-1)\zeta(s)\)，以 \(2+it_0\) 为中心，在固定大圆盘上有多项式上界及中心 Euler 乘积下界。Jensen 控制内盘零点数为 \(O(\log(3+|t_0|))\)。除去这些零点后，用 Harnack 给竖直内段上的调和下界；每个被除零点的负对数在长度 2 的线段上积分均有统一常数上界，故得 (14)。

固定 ζ 本身的正对数也有同样的局部积分量级。因此纯目标质量与 \(\zeta_E\) 的正对数质量之差为 \(O(\log(T+3))\)，没有数域次数损失；零点抵消处按解析延拓及可积对数解释。

结合 (2)、(12)、前稿归一化逆 Beta 界及有效高度尾，得到
\[
\boxed{\quad
\mathcal P_0(T)\ll T+\log[p(T+3)]
+\log(1+\mathfrak E_E).
\quad} \tag{15}
\]
这里 \(\mathcal P_0\) 是纯目标删 \(p\) 后的原质量；删 \(p\) 只额外付一个有界局部因子。小圆盘的固定函数常数与 \(p,E\) 无关。
因此忠实纯目标的未证输入可改写为该次数 \(p\) 域的中心化理想计数能量；没有假定该能量已小。

## 6. Euler 类型、Möbius 逆与真实有限系数

对未分歧有理素数 \(\ell\)，正规闭包的仿射 Frobenius 写为 \(x\mapsto ax+b\)：
\[
\begin{array}{c|c}
\text{类型}&E\text{ 中的剩余次数}\\ \hline
a=1,b=0&1^p\\
a=1,b\ne0&p\\
a\ne1,\ e=\operatorname{ord}(a)&1,e^{(p-1)/e}.
\end{array}
\tag{16}
\]
因此一个整数是 \(E\) 的整理想范数，当且仅当其在所有惰性素数处的赋值均被 \(p\) 整除。其他素数都有次数 1 的素理想，\(p\) 处也有，证明此判据。它不是元素范数判据。已有支撑正交若适用，还可排除 Fermat 右端支撑中的这些惰性素数；这继承原正交的前提，不作为新增独立矛盾。

忠实时，写 \(\zeta_E=\sum b_E(m)m^{-s}\)、\(L_K(s,\chi_v)=\sum a_v(m)m^{-s}\)，则
\[
b_E=\mathbf1*a_v,\qquad a_v=\mu*b_E.
\tag{17}
\]
不能由这个形式逆误用一个近恒等 \(L^2\) 算子。对因果空间
\(\|f\|_\sigma^2=\int_1^\infty|f(Y)|^2Y^{-2\sigma-1}dY\)，
令 \(D_mf(Y)=f(Y/m)\)，\(Y<m\) 时为零，则
\[
\left\|\sum_{m\le N}\mu(m)D_m\right\|
=\sum_{m\le N}|\mu(m)|m^{-\sigma}.
\tag{18}
\]
上界为三角不等式。下界取长支撑波包
\(Y^{\sigma+it}\mathbf1_{1\le Y\le e^R}\)，让 \(R\to\infty\)；再由素数对数的有理独立性与 Kronecker 定理，将每个素数相位逼近 \(-1\)，使全部平方自由项同向。由
\(\mu^2(n)=\sum_{a^2\mid n}\mu(a)\)，平方自由数计数为
\(N/\zeta(2)+O(\sqrt N)\)；部分求和使 (18) 右端在 \(0<\sigma<1\) 时渐近为
\(N^{1-\sigma}/[(1-\sigma)\zeta(2)]\)。因此这些自然截断没有统一算子界。(15) 使用的是固定 ζ 的可积对数代价，并未依赖这样的算子界；对实际配对函数的其他估计仍可能有效。

[程序](verify_unramified_target_fields.py)及[证书](unramified_target_field_checks.json)逐项检查仿射表示、非忠实行列差别、近 1 上界及 Gamma—Poisson 常数，并计算实际 \(p=37\) 目标 \(u_{32}\) 的有限 Euler 系数。完整的非负域系数、带符号目标系数、Möbius 逆和有限平滑计数各自保留，未计算或宣称实际解析延拓值、完整能量或临界带零点。

具体重新枚举范数十万以内的 9522 个 \(p\) 外素理想及 3924 个双素理想，连同单位共 13447 个。实际目标的 267 个非基准范数系数非零。全部十万个整数位置上的两次独立构造满足 (17)，域系数均非负，\(p,p^2,p^3\) 处依次为 \(2,3,4\)。当前范围内首颗在目标域完全分裂的有理素数为 \(32783\)；非完全分裂于 \(K\) 的素数在 \(E\) 中也可能有次数 1 的素理想。

| 上限 \(Y\) | \(E\) 的普通理想计数 | \(k=37\) 的未中心化 \(R_{E,k}(Y)\) |
| --- | --- | --- |
| 1000 | 1016 | 26.138384539635 |
| 10000 | 10097 | 267.101345410240 |
| 100000 | 100700 | 2662.798387753328 |

这些是正系数的有限计数，中心化仍须使用实际 \(\kappa_E\)，不能从表中猜定该留数。对纯目标删 \(p\) 后的实际有限能量另取得

| \(k\) | 积分至十万的能量 | 范数对角 | 异范数项 |
| --- | --- | --- | --- |
| 1 | 0.012848000916 | 0.004325859918 | +0.008522140998 |
| 37 | 0.000092575181 | 0.000023781882 | +0.000068793298 |

这里没有不同函数之间的方差；忠实目标的全部非零幂本来就是同一个函数。两行的异范数项都为正，不能沿用其他单位族短样本中的负相关。各有限量都未当作完整能量上界。

本轮给忠实目标的域模型、统一多项式留数界及中心化计数接口，并保留非忠实情形的全部扭曲。直线 \(3/5\) 的统一波动估计、一般奇部和全部第一情形仍未闭合，完整 FLT 未完成，连续指数覆盖没有扩大。材料仅在本地，不上传、不提交。
