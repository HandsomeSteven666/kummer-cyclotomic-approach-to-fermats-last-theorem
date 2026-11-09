# 第二情形的零点相位与弯曲窗口

沿用[完全分裂投影与零点密度](SECOND_CASE_TWIST_ZERO_DENSITY.md)中的 \(p,a,d,Z_\psi\)。仍寻找满足 \(\ell\le p^3/120,\ \ell\equiv1\bmod p,\ \ell\not\equiv1\bmod p^2\) 的检测素数。本文保留原来的素数密度一集合，把显式公式中零点的符号及随高度变化的衰减加入判据，并给出正权平均在最低一段高度上的限制。

## 1. 全窗口的二次衰减

在 \(P\le p<2P\) 固定 \(0<\eta<1\)，取[正权平均](SECOND_CASE_BOUNDED_ZERO_WINDOW.md)中的
\[
x=P^3/120,\quad r=\lceil4\log P\rceil,\quad h=2\eta\log P/r,\quad
T=8/(3h),\quad y_*=xP^{-\eta}.
\]
即取 \(r\) 个独立的 \([0,h]\) 均匀变量之和为 \(V\)，并在 \(Y=xe^{-V}\) 上平均。记 \(F(s)=\mathbb E e^{-sV}\)、\(\mu=xF(1)\)、\(W(s)=2/\prod_{j=1}^3(s+j)\)。对 \(0\le\beta\le1\)，定义密度正比于 \(e^{-\beta t}\) 的 \([0,h]\) 上随机变量 \(X_\beta\)，记其特征函数 \(\phi_\beta(\gamma)=\mathbb E e^{-i\gamma X_\beta}\)。则
\[
F(\beta+i\gamma)=F(\beta)\,\phi_\beta(\gamma)^r.
\tag{1}
\]

取 \(X'_\beta\) 为独立副本。有 \(1-|\phi_\beta(\gamma)|^2=\mathbb E[1-\cos(\gamma(X_\beta-X'_\beta))]\)。在 \(|\gamma|\le4/h\) 时，利用 \(1-\cos u\ge u^2/18\) 对 \(|u|\le4\) 成立。该不等式来自 \(\sin t\ge t-t^3/6\ge t/3\) 对 \(0\le t\le2\)。倾斜密度在整个区间上至少为 \(e^{-h}/h\)，故 \(\mathbb E(X_\beta-X'_\beta)^2\ge e^{-2h}h^2/6\)。因此
\[
|\phi_\beta(\gamma)|^r\le
\exp(-r e^{-2h}h^2\gamma^2/216)\le P^{-\kappa_\eta\gamma^2},
\qquad \kappa_\eta=\eta^2 e^{-\eta}/270,
\tag{2}
\]
其中 \(h\le\eta/2\)，且当 \(\log P\ge1\) 时 \(rh^2\ge(4\eta^2/5)\log P\)。

把 (2) 与原正权矩界合并，得到整个有限高度窗口内的统一估计
\[
\frac{|x^{\beta+i\gamma}W(\beta+i\gamma)F(\beta+i\gamma)|}{\mu}
\le W(\beta)y_*^{\beta-1}P^{-\kappa_\eta\gamma^2}.
\tag{3}
\]
令 \(A=3-\eta\)，固定 \(c>1/A\)，并设
\[
B_P(\gamma)=1-\frac1A
-c\frac{\log\log P}{\log P}+\frac{\kappa_\eta}{A}\gamma^2.
\tag{4}
\]
若 \(\beta\le B_P(\gamma)\)，则 (3) 的右端为 \(O(P^{-1}(\log P)^{-Ac})\)。在全部扭曲零点的 \(|\gamma|\le T\) 范围内，计入显式公式的系数 \(a/p\) 后，零点个数为 \(O(p\log p)\)。这是原单位高度零点计数，因为 \(T\le20/(3\eta)\) 固定。也可从 \(\zeta_L/\zeta_K=\prod_\psi Z_\psi^a\) 与 \(\log D_L=O(p^2\log p)\) 直接得到。因此所有满足 \(\beta\le B_P(\gamma)\) 的零点，归一化总贡献为 \(o(1)\)。

这里将原尾项起点 \(4/h\) 降至 \(8/(3h)\)。写 \(z=\beta h,\ q=\gamma h\)，由 (1) 中的一次积分直接得到
\[
|\phi_\beta(\gamma)|^2
=\frac{z^2}{z^2+q^2}\left(1+\frac{\sin^2(q/2)}{\sinh^2(z/2)}\right)
\le \frac{z^2+4\sin^2(q/2)}{z^2+q^2}.
\]
在 \(z=0\) 按连续性取值。当 \(|q|\ge8/3\)，用 \(z\le1/2\) 得 \(|\phi_\beta(\gamma)|\le3\sqrt{17}/16\)。其四次方小于 \(1/e\)，故存在绝对 \(\epsilon_0>0\)，使 \(|\phi_\beta(\gamma)|^r\le P^{-1-\epsilon_0}\)。由 \(x^\beta F(\beta)/\mu\le1\)，再用原来对全高 \(\sum_\rho |W(\rho)|\) 的估计，归一化尾项仍为 \(o(1)\)。

## 2. 相位的符号筛

令 \(\bar t_\beta=\mathbb E X_\beta\)。当 \(|\gamma h|\le1\)，居中后特征函数的实部至少为 \(1-(\gamma h)^2/2\ge1/2\)，虚部绝对值至多 \(|\gamma h|^3/6\)。后者来自 \(|\sin u-u|\le |u|^3/6\) 与居中变量均值为零。因此零点项的相位，模 \(2\pi\)，为
\[
\Theta_\beta(\gamma)+\varepsilon,\qquad
\Theta_\beta(\gamma)=
\gamma(\log x-r\bar t_\beta)
-\sum_{j=1}^3\arctan\frac{\gamma}{\beta+j},
\qquad |\varepsilon|\le r|\gamma h|^3/3.
\tag{5}
\]
只要 \(\cos\Theta_\beta(\gamma)\ge r|\gamma h|^3/3\)，该零点在检测和中的实部非负。在 \(|\gamma|\le(\log P)^{-1/2}\) 时，余量为 \(O_\eta((\log P)^{-1/2})\)，所以可以在原来最靠近实轴的区间之外，另外排除一系列正号区间。对于 (5) 以外的高度，仍可用 (1) 直接判断实部。

## 3. 缺少检测素数所必需的零点质量

设 \(d>1\)，沿用[近 \(1\) 的密度界](SECOND_CASE_TWIST_ZERO_DENSITY.md#2-近-1-的零点总质量)，置 \(\delta=\log d/(2C_0a\log p)\)。令 \(\mathcal R\) 为全部 \(Z_\psi\) 中满足以下三条的零点多重集：

- \(1/(2\log p)<|\gamma|\le T\)；
- \(B_P(\gamma)<\beta<1-\delta\)；
- \(\Re(x^\rho W(\rho)F(\rho))<0\)。

对非零零点项记 \(\theta_\rho=\arg(x^\rho W(\rho)F(\rho))\)。对原密度一集合中的充分大 \(p\)，若没有指定的检测素数，则
\[
\sum_{\rho\in\mathcal R}
\frac{W(\beta)}{W(1)}y_*^{\beta-1}P^{-\kappa_\eta\gamma^2}
(-\cos\theta_\rho)
\ \ge\ (1-o(1)-O(d^{-1/2}))\,\frac p a .
\tag{6}
\]
**证明。** 原显式公式和素数幂删减给出主项 \((W(1)-o(1))\mu\)。近实轴项非负，超过 \(T\) 的尾项为 \(o(\mu)\)，靠近 \(1\) 的总误差为 \(O(\mu/\sqrt d)\)。本页第 1 节再去掉曲线 (4) 以下的零点，第 2 节给出可直接判定正号的子集。其余非负项同样可舍去。没有合格检测素数时，剩下的负号零点必须抵消上述主项。每项系数为 \(a/p\)，应用 (3) 并除以 \(W(1)\mu a/p\) 即得 (6)。证毕。

例如，若 \(\mathcal R\) 在 \(|\gamma|<\tau\) 内为空，则阻断检测所需的零点数至少为
\[
(1-o(1)-O(d^{-1/2}))\frac p a\,
\frac{W(1)}{W(1-\delta)}\,y_*^\delta P^{\kappa_\eta\tau^2}.
\]
这使用 \(W(\beta)y_*^{\beta-1}\) 的单调性。与[原矩形窗口](SECOND_CASE_TWIST_ZERO_DENSITY.md)在相同实部截点的计数相比，固定的正高度 \(\tau\) 会额外带来一个 \(P\) 的幂。用于费马下降时，仍须在 (P+) 下对每个非零深层方向排除 (6)。

## 4. 正权平均的低高度限制

在仅使用 \(P^2\le Y\le P^3\) 的尺度时，任何正概率权重在
\(\left|\gamma\log P-2\pi/5\right|\le1/100\) 的高度区间内都有
\[
\Re\,\mathbb E\!\left[Y^{\beta+i\gamma}W(\beta+i\gamma)\right]
\le-\tfrac34\,|W(\beta+i\gamma)|\,\mathbb E Y^\beta
\qquad(0\le\beta\le1,\ P\ \text{充分大}).
\]
因为 \(Y^{i\gamma}\) 的相位距离 \([4\pi/5,6\pi/5]\) 至多 \(3/100\)，而 \(W(\beta+i\gamma)\) 的相位为 \(O(1/\log P)\)，一致落在余弦小于 \(-3/4\) 的区域内。这个结论只限制保留同一 \(W\)、使用该尺度区间的正权平均。它给出了符号筛无法统一消去的一段低高度，仍需针对该处实际零点取得算术或解析上界。

作为文献对照，[Thorner–Zaman 的平滑权重](https://doi.org/10.1093/IMRN/RNX031)也用紧支撑卷积控制高处零点。本页的衰减、相位和正权限制由 (1) 直接推导。[复算程序](second_case_zero_phase_window_checks.py)核对曲线代入、相位误差、二次衰减和负号区间。[证书](second_case_zero_phase_window_checks.json)
