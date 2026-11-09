# 第二情形的有符号权重放大下界

沿用[固定零点区域的有符号采样](SECOND_CASE_SIGNED_ZERO_FILTER.md)的 \(x_+=P^3/120\)、\(\eta=1/1024\)、\(F,W\)。本页证明一个统一限制。即使允许任意复采样权重，只要保留主项且系数范数不超过给定的幂上界，就不能在整个有界高度带上统一削弱零点项。所需放大会发生在正调和测度的一组高度上。另给出按位置精确消去时的成本。

## 1. 保留完整平滑因子的放大下界

令 \(u_j=\log(x_+/x_j)\in[0,\tfrac12\log P]\)，取任意有限组权重 \(b_j\)，满足
\[
\sum_j b_j=1,\qquad \sum_j|b_j|\le P^{1/128}.
\]
这些条件也允许权重和采样点随 \(P\) 变化。定义
\[
B(s)=\sum_j b_j e^{(1-s)u_j},\qquad
G(s)=\frac{W(s)F(s)}{W(1)F(1)}B(s).
\]
组合后的单个扭曲零点贡献为 \((a/p)x_+^{s-1}G(s)\)，其中 \(G(1)=1\)。本页的范数上限涵盖[原固定权重](SECOND_CASE_SIGNED_ZERO_FILTER.md)，因为其范数为 \(O(P^{1/256})\)。
也可把 \(\sum_jb_j\) 换成同一区间上总质量为 \(1\) 的有限复测度，并用总变差范数代替 \(\sum_j|b_j|\)。以下证明原样适用。

固定 \(4/7\le\beta<1\)。函数 \(G\) 在 \(\Re s\ge\beta\) 上有界且全纯。确实，\(W\) 的极点均在该半平面之外，\(F\) 是非负有限区间上的 Laplace 变换，\(u_j\ge0\)。在边界上，原矩界给 \(F(\beta)/F(1)\le P^{\eta(1-\beta)}\)，且 \(|B(\beta+i\gamma)|\le P^{1/128+(1-\beta)/2}\)。因此
\[
|G(\beta+i\gamma)|\ll P^{1/4}.
\tag{1}
\]
因为 \(1/128+(1/2+\eta)(1-4/7)<1/4\)。当 \(|\gamma|\ge T_0=7000\) 时，[原单变量尾项估计](SECOND_CASE_ZERO_PHASE_WINDOW.md#1-全窗口的二次衰减)给 \(|F(\beta+i\gamma)|/F(\beta)\le P^{-1}\)。故
\[
|G(\beta+i\gamma)|\ll P^{-3/4}\qquad(|\gamma|\ge T_0).
\tag{2}
\]
这些常数对所有允许的权重一致。

记 \(d_\beta=1-\beta\)。在点 \(1\) 看半平面边界的调和测度为
\[
d\nu_\beta(\gamma)=\frac{d_\beta\,d\gamma}{\pi(d_\beta^2+\gamma^2)}.
\]
由圆盘的次调和平均不等式，
\[
0=\log|G(1)|\le\int_{\mathbb R}\log|G(\beta+i\gamma)|\,d\nu_\beta(\gamma).
\tag{3}
\]
具体地，把单位圆盘经 \(s=\beta+d_\beta(1+z)/(1-z)\) 映到半平面。先用 \(\log\max(|G|,\varepsilon)\) 的圆周平均，再让半径趋于 1、\(\varepsilon\) 趋于 0。对固定 \(P\) 有界，且除映到无穷远的一点外，边界连续。该过程允许边界有零点。所用圆盘平均也可由 [Poisson–Jensen 公式](https://www.dpmms.cam.ac.uk/~tkc10/complex_2007/Chapter5.pdf)得到。

令 \(\omega_\beta=\nu_\beta(\{|\gamma|\ge T_0\})=(2/\pi)\arctan(d_\beta/T_0)\)。由 (2)、(3) 得
\[
\sup_{|\gamma|\le T_0}\log |G(\beta+i\gamma)|
\ \ge\ \frac{\omega_\beta}{1-\omega_\beta}
\left(\tfrac34\log P-O(1)\right).
\tag{4}
\]
而且放大不必集中在一个点。取 \(\beta=2/3\)，并定义
\[
\mathcal A_P=\{|\gamma|\le7000:\ |G(2/3+i\gamma)|\ge P^{1/200000}\}.
\]
因为 \(\arctan t\ge t/2\) 对 \(0\le t\le1\) 成立，且 \(\pi<22/7\)，有 \(\omega_{2/3}>1/66000\)。在 \(\mathcal A_P\) 上用 (1)，在其有界高度补集上用定义，在尾部用 (2)。代入 (3) 得
\[
\nu_{2/3}(\mathcal A_P)\ \ge\
3\omega_{2/3}-4/200000-O(1/\log P)
>\frac1{50000}
\tag{5}
\]
对充分大的 \(P\) 成立。因而在 \(\Re s=2/3\) 上，所有这类采样都必须留下正调和测度的放大区。以原显式公式计，区内每个假想零点项的模至少为
\[
\frac ap\,120^{1/3} P^{-1+1/200000}.
\]
这是对权重响应的结论。调和测度的下界不意味着实际扭曲零点落在该区域。

## 2. 精确消去不同位置的成本

同一个圆盘论证还给出带零点项的版本。固定 \(4/7\le\beta<1\)，对 \(B\) 在 \(\Re s>\beta\) 内任取有限个零点 \(z_i\)，按重数选取，圆盘的 Jensen 公式给
\[
\sum_i\log\left|\frac{1+\overline z_i-2\beta}{1-z_i}\right|
\le \log\sup_{\Re s\ge\beta}|B(s)|
\le \left(\frac1{128}+\frac{1-\beta}{2}\right)\log P .
\tag{6}
\]
证明是用同一圆盘映射，其逆将 \(z_i\) 送到 \((z_i-1)/(z_i+1-2\beta)\)。在半径趋于 1 时保留选定零点的非负 Jensen 项。分子可换成其共轭，故得到上式。

例如取 \(\beta=4/7\)，在 \(2/3\le\Re z_i\le1,\ |\Im z_i|\le1\) 内，每个位置的成本至少为 \(\tfrac12\log(33/29)\)。写 \(t=\Re z_i-\beta\)，则 \(t\ge2/21\)，分子和分母的模平方之差为 \(4(1-\beta)t\ge8/49\)，而分母模平方至多 \(58/49\)。因此任意此类采样可精确消去的该区域内不同位置数，至多为
\[
\frac{2(1/128+3/14)}{\log(33/29)}\log P.
\]
在该区域 \(W,F\) 无零点，所以精确消去等价于 \(B(z_i)=0\)。这给出与[此前采样消去的不同位置下界](SECOND_CASE_DISTINCT_ZERO_OBSTRUCTION.md)同量级的容量限制，两项使用的窗口与常数各自不同。

式 (5)、(6) 说明，固定的有符号权重能移动放大区域或选择消去位置。若希望在整条实部线上的所有高度同时取得统一衰减，必须利用超出本权重族的输入。实际带外零点质量仍缺算术上界，已有无条件指数覆盖不变。[复算程序](second_case_filter_amplification_limit_checks.py)核对调和测度、统一误差指数、零点成本和有限模型。[证书](second_case_filter_amplification_limit_checks.json)
