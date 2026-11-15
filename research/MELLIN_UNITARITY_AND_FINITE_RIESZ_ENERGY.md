# Mellin 酉性与有限平滑能量

日期：2026-11-15。本页接续[高阶平滑计数](RIESZ_COUNTS_AND_SHARP_DUAL_OBSTRUCTIONS.md)。证明核的临界 Mellin 能量完全不依赖数域次数；同时说明酉变换不能凭自身使算术能量变小。再用按范数位置加权的积分替代上轮的最坏点极值，保留逐因子的对数平均，给更短的显式有限区间。尚未取得所需统一算术节省，完整 FLT 未完成。

## 1. 临界线上的无损核

设 \(p\ge13,n=p-1=2h,k=p\)，沿用前稿
\[
\beta_k(s)=\frac{\Gamma(s)\Gamma(k+1)}{\Gamma(s+k+1)},\qquad
G_h(s)=\frac{\Gamma_{\mathbb C}(1-s)^h}{\Gamma_{\mathbb C}(s)^h},
\]
\[
\mathscr K_{h,k}(z)=\frac1{2\pi i}\int_{(-1/4)}
\beta_k(s)G_h(s)z^s\,ds.
\]
在 \(0\) 处，\(G_h(s)\) 有 \(h\) 阶零点，消去 \(\beta_k\) 的单极点。前稿已控制竖带尾项，故可将积分线移至 \(\Re s=1/2\)。在那里
\[
|G_h(1/2+it)|=1.
\tag{1}
\]

**定理 1。** 有精确恒等式及统一上界
\[
\boxed{\quad
\int_0^\infty|\mathscr K_{h,k}(z)|^2\,\frac{dz}{z^2}
=\frac1{2k+1},\qquad
\sup_{z>0}\frac{|\mathscr K_{h,k}(z)|}{\sqrt z}
\le\frac{\sqrt3}{4}\beta_k(1/2)
\le\frac{\sqrt{3\pi}}{4\sqrt k}.
\quad} \tag{2}
\]

**证明。** 在 \(z=e^u\) 下，\(e^{-u/2}\mathscr K(e^u)\) 是
\(\beta_k(1/2+it)G_h(1/2+it)\) 的 Fourier 反变换。Plancherel 及 (1) 将其平方范数化为
\[
\frac1{2\pi}\int_{\mathbb R}|\beta_k(1/2+it)|^2dt.
\]
而 \(\beta_k(s)\) 是 \(w_k(x)=(1-x)^k\mathbf1_{0<x<1}\) 的 Mellin 变换，故此式等于
\(\int_0^1(1-x)^{2k}dx=1/(2k+1)\)。

取绝对积分估计反变换。由
\(\beta_k(s)=k!/\prod_{j=0}^k(s+j)\)，保留 \(j=0,1\) 两个因子可得
\[
|\beta_k(1/2+it)|
\le\beta_k(1/2)\,
\frac{3/4}{\sqrt{(1/4+t^2)(9/4+t^2)}}.
\]
对右侧用 Cauchy–Schwarz 积分，再除 \(2\pi\)，常数恰为 \(\sqrt3/4\)。最后
\(\beta_k(1/2)\le\int_0^\infty x^{-1/2}e^{-kx}dx=\sqrt{\pi/k}\)，因为
\((1-x)^k\le e^{-kx}\)。证毕。

这消去了前稿粗绝对核界中的阶乘损失，但 (2) 是归一化核界，不能将其逐项乘以发散的 \(\sum_m|a_\chi(m)|/\sqrt m\)。

## 2. 对偶变换是酉对合，不能自动给节省

在 Hilbert 空间
\(\mathcal H=L^2((0,\infty),dY/Y^2)\) 上，采用 Mellin 约定
\[
\widehat f(s)=\int_0^\infty f(Y)Y^{-s-1}dY.
\]
在临界线定义
\[
\widehat{\mathcal T f}(s)
=A_q(s)\widehat f(1-s),\qquad
A_q(s)=q^{1/2-s}G_h(s)\frac{\beta_k(s)}{\beta_k(1-s)}.
\tag{3}
\]
因 \(|A_q(1/2+it)|=1\)、\(A_q(s)A_q(1-s)=1\)，Fourier Plancherel 给
\[
\|\mathcal T f\|_{\mathcal H}=\|f\|_{\mathcal H},\qquad
\mathcal T^2f=f.
\tag{4}
\]
这先在光滑稠密子空间成立，再按等距连续延拓到整个 \(\mathcal H\)。

对 \(w_{m,k}(Y)=(1-m/Y)_+^k\)，直接计算 Mellin 变换给
\[
\mathcal T w_{m,k}(Y)=\frac{\sqrt q}{m}\mathscr K_{h,k}(mY/q).
\tag{5}
\]
因此任意有限复系数序列都满足精确的 Gram 保持：
\[
\left\|\sum_m c_mw_{m,k}\right\|_{\mathcal H}^2
=\left\|\sqrt q\sum_m\frac{c_m}{m}
\mathscr K_{h,k}(mY/q)\right\|_{\mathcal H}^2.
\tag{6}
\]
共同的 Gram 核没有 \(q,h\)：
\[
C_k(m,\ell)=\int_{\max(m,\ell)}^\infty
(1-m/Y)^k(1-\ell/Y)^k\,\frac{dY}{Y^2}.
\tag{7}
\]
令 \(B=\max(m,\ell),r=\min(m,\ell)/B\)，它有正的有理表达式
\[
C_k(m,\ell)=\frac1B
\sum_{j=0}^k\binom kj\frac{(1-r)^{k-j}r^j}{k+j+1}.
\tag{8}
\]
特别地 \(C_k(m,m)=1/((2k+1)m)\)。有限个不同范数的 Gram 矩阵正定：在最小范数与次小范数之间只有第一项函数非零，逐段消去即可证明线性独立。

所以仅凭“变换两次返回自身”或核的平方范数小，不能推出实际算术量小。也不能未经收敛证明就令 (6) 中的理想系数长度趋于无穷。接下来直接对实际平滑计数积分，避免这种交换。

## 3. 用实际平滑能量替代最坏点

沿用每个非平凡 Hecke 因子的平滑计数和基准项，定义
\[
F_{\chi,k}(Y)=R_{\chi,k}(Y)-r_{S,k}(Y),\qquad
\mathcal E_{\chi,k}(\sigma)
=\int_{p+1}^\infty|F_{\chi,k}(Y)|^2
Y^{-2\sigma-1}dY,\quad \sigma>0.
\tag{9}
\]
它无条件有限：在小 \(Y\) 处计数为零，在无穷远处前稿给
\(R_{\chi,p}(Y)=O_{p,\chi}(Y^{-1/4})\)，而基准项为 \(O(1+\log Y)\)。
在本页固定 \(k=p\)。

前稿 Mellin 积分先在绝对收敛区成立；由上述尾界可延拓至 \(\Re s>0\)。故
\[
\beta_k(s)(L_K(s,\chi)-b_S(s))
=\int_0^\infty F_{\chi,k}(Y)Y^{-s-1}dY.
\]
对它使用 Mellin Plancherel，得到实际完整函数恒等式
\[
\boxed{\quad
\int_{\mathbb R}|\beta_k(\sigma+it)|^2
|L_K(\sigma+it,\chi)-b_S(\sigma+it)|^2dt
=2\pi\mathcal E_{\chi,k}(\sigma).
\quad} \tag{10}
\]
不使用固定多项式长度的 Dirichlet 截断。

### 3.1. 保留逐因子对数的质量界

固定 \(\sigma=3/5\)。由前稿对 \(M_k=1/\beta_k\) 的统一界，(10) 给
\[
\int_{-V}^V|L_K(3/5+it,\chi)-b_S(3/5+it)|^2dt
\le2\pi\max_{|t|\le V}|M_k(3/5+it)|^2\,
\mathcal E_{\chi,k}(3/5).
\tag{11}
\]
右侧乘子的对数为 \(O(\log p+V)\)。
利用[有效正对数尾界](STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md)，取
\[
V=T+3+12\log[p(T+3)].
\]
在 \([-V,V]\) 上，对概率高度权重作 Jensen；缺少的概率质量以函数值 0 补齐。结合基准函数的有界性及 (11)，再加已控制的远端正对数尾，得到
\[
\boxed{\quad
\mathcal P_p(T)\ll T+\log[p(T+3)]
+\sum_\chi\nu_\chi\log(1+\mathcal E_{\chi,p}(3/5)).
\quad} \tag{12}
\]
这里对数在字符平均之前，保留了轨道重数和原正权重，允许少数因子能量较大。

也可使用每个稠密支撑的算术平均能量
\[
\mathcal E_{S,k}(\sigma)
=\mathbb E_\chi\mathcal E_{\chi,k}(\sigma)
=\int_{p+1}^\infty a_S\|P_SU_{S,k}(Y)\|^2Y^{-2\sigma-1}dY.
\tag{13}
\]
由凹性，(12) 中对应部分至多为
\(\sum_S\nu_S\log(1+\mathcal E_{S,k})\)；这是较强的充分输入，而不是两者相等。
共同均值仍在完整投影 \(P_S\) 内，未被删除。

若已知前稿最坏点常数 \(B_{S,p}\)，则
\[
\mathcal E_{S,p}(3/5)\le5B_{S,p}^2(p+1)^{-1/5}.
\tag{14}
\]
反向不能直接使用：能量还按峰值的位置和宽度折减。于是本页不要求先控制整个区间的最大值。

## 4. 更短的完全显式有限能量区间

前稿逐因子尾界给
\[
|F_{\chi,p}(Y)|\le A_SY^{-1/4}+b(Y),\quad
A_S=C_hZ_pq_S^{3/4},\quad b(Y)=1+\log Y/\log p.
\]
对任意 \(H\ge1\)，令 \(a=6/5\)，有
\[
\int_H^\infty |F_{\chi,p}(Y)|^2Y^{-11/5}dY
\le\frac{2A_S^2}{17/10}H^{-17/10}
+2H^{-6/5}\left\{
\frac{b(H)^2}{a}+
\frac{2b(H)}{(\log p)a^2}+
\frac2{(\log p)^2a^3}\right\}.
\tag{15}
\]
此式来自 \(|u+v|^2\le2|u|^2+2|v|^2\) 和三个初等对数积分，对族平均也成立。

置整数 \(J_p=4p!5^{p-1}\)，取
\[
\boxed{\quad
H_{S,E}=\max\left\{64,\
\left\lceil(q_S^{15}J_p^{20})^{1/17}\right\rceil\right\}.
\quad} \tag{16}
\]
因 \(C_h<2p!,Z_p\le5^{p-1}\)，有
\(4A_S^2\le J_p^2q_S^{3/2}\le H_{S,E}^{17/10}\)，故 (15) 第一项至多 \(5/17\)。
第二项对 \(H\) 单调递减，对 \(p\) 也递减。在 \(H=64,p=13\) 用
\(\log13>5/2,\log64<21/5\) 以及 \(64^{-6/5}<1/64\)，它小于
\(51701/216000\)。因此对每个实际因子都严格有
\[
0\le\mathcal E_{\chi,p}(3/5)
-\mathcal E_{\chi,p}(3/5;H_{S,E})
<\frac{1958917}{3672000}<1,
\tag{17}
\]
其中分号后的量只积分到给定有限上限。

把 (17) 代入 (12)，即可用有限能量取代全部无限积分，仅增加统一常数。它同时保留逐因子对数；不必先把它放到族平均之外。
上限 (16) 小于前稿完全整数上限 \(q_SJ_p^2\)：未取整值之比为
\(q_S^{-2/17}J_p^{-14/17}<1/2\)，因为 \(q_S,J_p\ge4\)；而旧整数上限至少为 2，所以向上取整仍严格较小。
但仍有 \(\log H_{S,E}=O(p\log p)\)，并不是固定 \(p^D\)。

## 5. 有限能量的可靠计算

在固定理想范数区间，(13) 的被积二次型是 \(Y^{-1}\) 的有理多项式。
对 \(\sigma=3/5\) 积分后只出现有理数及正实数五次根，可由有理区间或 Arb 严格求值，无需寻找内部极大点。

计算时还可避免高阶交错展开。对 \(B=\max(m,\ell)\le H\)、\(r=\min(m,\ell)/B\)，有
\[
\int_B^H (1-m/Y)^k(1-\ell/Y)^kY^{-2\sigma-1}dY
=B^{-2\sigma}
\sum_{j=0}^k\binom kj(1-r)^{k-j}r^j
B_{1-B/H}(k+j+1,2\sigma),
\tag{18}
\]
其中 \(B_z\) 为未正则化不完全 Beta 积分。各项非负；范数交叉系数本身仍可能有符号，必须保留。

对 \(Y\le H\)，Riesz 权重使范数大于 \(H\) 的理想贡献严格为零，故此时有限二重和合法且等于完整平滑计数在该区间的能量。不能把它扩展为一个未经收敛证明的无限理想二重和。超过 \(H\) 的部分使用 (15)，不靠尖锐理想截断的假想收敛。

[程序](verify_mellin_riesz_energy.py)及[证书](mellin_riesz_energy_checks.json)核验酉乘子、核范数、正有理 Gram 公式、整数上限与尾界，以及实际 \(p=37\) 全部范数至十万理想的有限能量。有限能量是实际计数积分的一部分，不能在缺少有效尾界时当成完整函数质量上界。

实际 A 族的范数范围含 13447 个理想，去单位理想后有 269 个范数块。对每个平滑阶数，保留全部 36315 个无序范数对，得到下列严格区间的十进制摘要；积分范围均为 \(38\le Y\le100000\)，\(\sigma=3/5\)：

| \(k\) | 完整有限能量 | 共同均值能量 | 非对角范数项 |
| --- | --- | --- | --- |
| 1 | 0.059768105247 | 0.008217742174 | +0.003589920792 |
| 2 | 0.030940897127 | 0.003584168198 | +0.001466268078 |
| 37 | 0.000733609361 | 0.000001895007 | −0.000049706295 |

正的非对角项使前两行完整能量大于范数对角能量；最后一行则发生真实抵消。共同均值三行均非零。代码先以 1280 位区间运算保留高阶 Beta 递推的抵消精度，再给可追溯的短区间结果；这些不是实际 Hecke 函数值。

这些短范围数值不验证所需的全局节省。对任何固定 \(D\)、\(H\le p^D\)，已有 Rankin 界本就给
\[
\mathcal E_{S,p}(\sigma;H)
\le \zeta_K(v)^2\frac{H^{2(v-\sigma)}}{2(v-\sigma)},\qquad
v=1+1/\lceil\log_2p\rceil,
\]
在固定 \(\sigma=3/5\) 时其对数自动为 \(O_D(\log p)\)。
实际计算用于核验积分、全部相关及共同项；真正未知的是直到 (16) 的能量增长。以 \(p=37\)、A 族为例，新完全整数上限的自然对数约为 412.8683，旧完全整数极值上限约为 573.6885；二者都远超当前枚举范围。

## 6. 尚需解决的算术估计

本轮已无条件证明核的无损临界能量、实际函数的能量恒等式、有限能量到正对数质量的归约，以及每个因子的显式积分尾界。已有粗估依然可能给出线性 \(p\log p\) 的对数成本。

真正需要的是有限区间内
\[
\sum_\chi\nu_\chi
\log(1+\mathcal E_{\chi,p}(3/5;H_{S,E}))\ll p^\kappa
\]
或其适合原检测预算的变体，例如 \(\kappa=1/3\)；此估计未证明。
酉性保证不额外放大能量，也说明不能把函数方程本身当成算术收缩。通用奇部、全部第一情形和所有指数的检测仍须闭合；完整 FLT 未完成，连续指数覆盖没有扩大。所有材料仅在本地。
