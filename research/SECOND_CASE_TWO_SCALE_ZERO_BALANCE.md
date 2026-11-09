# 第二情形的两尺度零点平衡

沿用[作用核扭曲](SECOND_CASE_TWIST_ZERO_DENSITY.md)的 \(p,a,d,Z_\psi\) 和[相位判据](SECOND_CASE_ZERO_PHASE_WINDOW.md)。本页对同一个深层字符比较两个搜索尺度。如果两处都缺少可用的完全分裂素数，低高度负号零点在两个尺度上的贡献不能独立选择。由此得到一个带外补偿不等式。

## 1. 两个尺度上的同一显式公式

固定 \(\lambda,\eta>0\)，且 \(\lambda+2\eta<1\)。对 \(P\le p<2P\)，令
\[
x_+=P^3/120,\qquad x_-=x_+P^{-\lambda},\qquad
r=\lceil4\log P\rceil,\qquad h=2\eta\log P/r,\qquad T=8/(3h).
\]
令 \(V\) 是 \(r\) 个独立的 \([0,h]\) 均匀变量之和，记 \(Y_\pm=x_\pm e^{-V}\)。沿用 \(F(s)=\mathbb E e^{-sV}\)、\(W(s)=2/\prod_{j=1}^3(s+j)\)，并记 \(\mu_\pm=x_\pm F(1)\)、\(y_{\pm,*}=x_\pm P^{-\eta}\)。以 \(W(1)\mu_\pm\) 归一化，定义每个扭曲零点的复贡献
\[
C_\pm(\rho)=\frac{a}{p}\frac{x_\pm^\rho W(\rho)F(\rho)}{W(1)\mu_\pm},
\qquad C_-(\rho)=P^{\lambda(1-\rho)} C_+(\rho).
\tag{1}
\]
零点按各因子中的重数计。

因为 \(\lambda+2\eta<1\)，两组尺度均落在 \([P^{2+\epsilon},P^3]\)，其中可取任意固定 \(0<\epsilon<1-\lambda-2\eta\) 及充分大的 \(P\)。在这一范围，沿用[最大误差与二进网格](SECOND_CASE_BOUNDED_ZERO_WINDOW.md#2-完全分裂素数的主项与删减)的证明，得到同一个素数密度一集合。与只求下界时不同，这里需要等式
\[
S_K^w(Y)=W(1)Y+o(Y)
\]
一致成立。完全分裂素数一次幂贡献 \(W(1)Y+o(Y)\)，其余项至多 \(O(p\sqrt Y\log^2 Y)+O(\log p)=o(Y)\)。后一个单项允许 \(p\) 处的次数一素理想。这样两组归一化主项均为 \(1+o(1)\)。

取固定 \(1/2<\beta_*<1-1/(3-\lambda-\eta)\)，并在 \(d>1\) 时沿用 \(\delta=\log d/(2C_0a\log p)\)。记 \(\Omega\) 为两组尺度共用的零点多重集
\[
\beta_*<\Re\rho<1-\delta,\qquad |\Im\rho|\le T .
\]
高度大于 \(T\) 的零点沿用[相位判据的尾项估计](SECOND_CASE_ZERO_PHASE_WINDOW.md#1-全窗口的二次衰减)，在两尺度上均为 \(o(1)\)。实部至多 \(\beta_*\) 的总贡献由 \(O(p\log p\, y_{-,*}^{\beta_*-1})=o(1)\) 控制。

实部至少 \(1-\delta\) 的全部低高度零点，包括实轴上的零点，也可用 \(O(d^{-1/2})\) 处理。[Thorner–Zhang 定理 4.5、4.8](https://arxiv.org/html/2412.01802v2#S4.SS2)在 \(L/E\) 上可能剔除的异常零点，是 \(\zeta_L\) 的单零点。但 \(\zeta_L=\zeta_K\prod_\psi Z_\psi^a\)，且 \(a\ge2\)，任何扭曲零点在 \(\zeta_L\) 中重数至少为 \(a\)。因此被剔除的异常零点不属于扭曲族。原近 \(1\) 的密度界遂适用于整个高度带，而只需每项的统一绝对值上界。

**平衡式。** 若该字符没有满足
\(\ell\le p^3/120,\ \ell\equiv1\bmod p,\ \ell\not\equiv1\bmod p^2\)
的检测素数，则在上述共同的密度一集合中，
\[
\sum_{\rho\in\Omega}\Re C_+(\rho)
=-1+O(d^{-1/2})+o(1),\qquad
\sum_{\rho\in\Omega}\Re C_-(\rho)
=-1+O(d^{-1/2})+o(1).
\tag{2}
\]
确实，去掉高次幂、非一次剩余及 \(\ell\equiv1\bmod p^2\) 后，两个尺度上的检测和都是零。删减项和显式公式余项归一化后均为 \(o(1)\)。将上述主项与各段零点估计代入，得 (2)。这里保留 \(\Omega\) 中靠近实轴的正号零点，因此得到等式。

## 2. 低高度负号带迫使带外正号补偿

令 \(\mathcal B\subset\Omega\) 为
\[
\big||\Im\rho|\log P-2\pi/5\big|\le 1/100 .
\]
由[任意正权的低高度限制](SECOND_CASE_ZERO_PHASE_WINDOW.md#4-正权平均的低高度限制)，对 \(\rho\in\mathcal B\)，两尺度都满足
\[
-\Re C_\pm(\rho)\ge\tfrac34\,|C_\pm(\rho)|.
\]
事实上，对每个 \(Y_\pm\) 已有 \(-\Re(Y_\pm^\rho W(\rho))\ge(3/4)Y_\pm^\beta|W(\rho)|\)，平均后再用三角不等式。于是由 (1)
\[
-\Re C_-(\rho)\ge Q[-\Re C_+(\rho)],\qquad
Q=\tfrac34 P^{\lambda\delta}.
\tag{3}
\]
只在带外计以下两种质量：
\[
N_+=\sum_{\rho\in\Omega\setminus\mathcal B}[-\Re C_+(\rho)]_+,\qquad
P_-=\sum_{\rho\in\Omega\setminus\mathcal B}[\Re C_-(\rho)]_+ ,
\]
其中 \([t]_+=\max(t,0)\)。

**两尺度必要条件。** 在 (2) 的无检测假设下，
\[
\boxed{\qquad
N_++P_-/Q \ \ge\
1-Q^{-1}-\big(O(d^{-1/2})+o(1)\big)(1+Q^{-1}).
\qquad} \tag{4}
\]
将 (2) 的两式按 \(1,-1/Q\) 组合。由 (3)，带内每个组合项实部非负。带外组合项的实部下界为相应的大尺度负质量与小尺度正质量之和的相反数。比较组合后的主项即得 (4)。

特别地，固定 \(a\) 时 \(Q\to\infty\)，且 \(Q\asymp_a d^{\lambda/(2C_0a)}\)。若 \(N_+\le1-\varepsilon\) 对某个固定 \(\varepsilon>0\) 成立，则无检测迫使 \(P_-\ge(\varepsilon-o(1))Q\)。例如 \(\Omega\) 的所有零点若都在 \(\mathcal B\) 内，任一单尺度的负质量门槛都允许其零点足够多，联合条件却因 \(N_+=P_-=0\) 排除这种谱。反过来，带外正号质量在本检验中可能阻碍排除，故该检验与[单尺度负号筛](SECOND_CASE_ZERO_PHASE_WINDOW.md)互补。其条件成立时可沿用原下降，前提仍为 (P+) 且每个深层方向都有检测行。

这个结果没有给出带外质量的全称上界，已有无条件指数覆盖不变。[复算程序](second_case_two_scale_zero_balance_checks.py)核对幅度转移、带内消去和合成谱的联合不相容性。[证书](second_case_two_scale_zero_balance_checks.json)
