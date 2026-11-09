# 第二情形的有界高度零点窗口

保留[较小子域与有限零点窗口](SECOND_CASE_FINITE_ZERO_WINDOW.md)中的 (P+)、字符扩张 \(L/K\)、压缩比值 \(Z=\zeta_M/\zeta_{K_0}\) 和整数下降。对每个非零深层字符，都要找到一个在 \(K=\mathbb Q(\zeta_p)\) 中完全分裂、在 \(L/K\) 中 Artin 元非平凡的素数 \(\ell\le p^3/120\)，并排除 \(\ell\equiv1\bmod p^2\)。

**定理。** 以下两项各自给出一个充分条件。每项的结论都适用于某个素数相对密度一的集合中的充分大指数 \(p\)，并保留 (P+)。在对应窗口内，如果每个非零深层字符的 \(Z\) 都没有零点，则费马第二情形成立。

1. 任取固定的 \(1/2<\beta_0<2/3\)。存在只依赖 \(\beta_0\) 的常数 \(T_0\)，窗口为
   \[
   \Re\rho>\beta_0,\qquad \frac1{2\log p}<|\Im\rho|\le T_0.
   \]
2. 任取固定的 \(c>1/3\)。存在只依赖 \(c\) 的常数 \(C_c\)，窗口为
   \[
   \Re\rho>\frac23-c\frac{\log\log p}{\log p},
   \qquad \frac1{2\log p}<|\Im\rho|\le C_c\frac{\log p}{\log\log p}.
   \]

第一项允许任意固定的 \(2/3\) 以下边界，并把所需高度降到常数。第二项保留原来趋近 \(2/3\) 的边界，将所需高度从 \(p^\delta\) 降到对数尺度。两项的零点条件仍是外部假设。

## 1. 用正权平均压低高处零点

固定 \(0<\eta<1\)。在 \(P\le p<2P\) 取 \(x=P^3/120\)，\(r=\lceil4\log P\rceil\)，以及 \(0<b\le2\eta\log P\)。设 \(V\) 是 \(r\) 个独立的 \([0,b/r]\) 均匀变量之和，令 \(Y=xe^{-V}\)。保持原来的固定权重 \(w(u)=u(1-u)^2\)（在 \(0\le u\le1\) 之外取零），在尺度 \(Y\) 上平均原来的素数和。记
\[
W(s)=\frac2{(s+1)(s+2)(s+3)},\qquad
F(s)=\mathbb E(e^{-sV})
=\left(\frac{1-e^{-bs/r}}{bs/r}\right)^r,\qquad
\mu=\mathbb E(Y)=xF(1).
\]
在 \(s=0\) 按连续性取值。令 \(y_*=xe^{-b/2}\)。Jensen 不等式给 \(\mu\ge y_*\)。对实 \(t\ge0\)，\(-(\log F)'(t)\) 是按 \(e^{-tV}\) 倾斜后的 \(V\) 的均值，其导数是该分布下方差的相反数。因此该均值至多是 \(b/2\)。对 \(0\le\beta\le1\)，
\[
\frac{x^\beta F(\beta)}{\mu}\le y_*^{\beta-1}. \tag{1}
\]
若 \(\rho=\beta+i\gamma,\ 0\le\beta\le1,\ |\gamma|>T=4r/b\)，则
\[
|F(\rho)|\le \left(\frac{2r}{b|\gamma|}\right)^r\le2^{-r}. \tag{2}
\]
这里只对正权平均本身用 \(r\) 次卷积，原 Mellin 变换 \(W\) 的阶数固定，原显式公式的常数不会随 \(r\) 变化。

在每个 \(Y\) 使用[原显式公式](SECOND_CASE_FINITE_ZERO_WINDOW.md#2-平滑公式只需要有限高度)的 \(j=2\) 版本，并写
\[
D(Y)=S_K^w(Y)-S_L^w(Y)/p.
\]
其中 \(v=[L:M]\) 是压缩倍数。平均后得到
\[
\mathbb E D(Y)=
(1-1/p)\mathbb E S_K^w(Y)
+\frac vp\sum_{\rho_Z}x^{\rho_Z}W(\rho_Z)F(\rho_Z)
+O(p\log p). \tag{3}
\]
确实，原式余项乘以 \(v/p\) 后至多 \(O(p+p\log p\,Y^{-1/2})\)，而 \(Y\ge P^{3-2\eta}/120\)。零点按重数，且原式给
\(\frac vp\sum_{\rho_Z}|W(\rho_Z)|\ll p\log p\)。
因 \(Y\le x\)，这也使零点和在平均中绝对收敛。

若 \(|\gamma|\le1/(2\log p)\)，对每个 \(Y\) 都有
\[
|\arg(Y^\rho W(\rho))|\le
|\gamma|(\log x+1+1/2+1/3)<\pi/2.
\]
因此这一带的零点在 (3) 中的实部贡献非负。对窗口内的其他零点，假设所有 \(\Re\rho\le\beta_*\)，由 (1) 知它们的总贡献绝对值除以 \(\mu\) 后至多 \(O(p\log p\,y_*^{\beta_*-1})\)。对窗口上方的零点，由 (2) 得对应上界
\[
O(p\log p\,e^{b/2}2^{-r})=o(1),
\]
因为 \(p\asymp P,\ e^{b/2}\le P^\eta,\ r\ge4\log P\)。故所需条件缩为
\[
p\log p\,y_*^{\beta_*-1}=o(1). \tag{4}
\]

## 2. 完全分裂素数的主项与删减

令 \(\epsilon=(1-\eta)/2,\ Y_0=P^{2+\epsilon}\)。在 \([Y_0,x]\) 取相邻尺度之比至多二的一组 \(O(\log P)\) 上端点。对每个端点 \(y_i\)，用 [Bombieri–Vinogradov 的最大误差形式](https://doi.org/10.1112/S0025579300005313)，模数取至 \(2P\)。因为 \(y_i\ge P^{2+\epsilon}\)，所有这些端点均允许该模数。以 \(y_i/(P\log P)\) 为误差阈值，每个端点至多排除 \(O(P/\log^4 P)\) 个素数 \(p\)，取对数节省幂为 5 即可。合并端点及二进 \(P\) 区间，得到素数相对密度一集合。对其中的 \(p\) 和全部 \(y\in[Y_0,x]\)，均有
\[
\max_{0\le t\le y}\left|\theta(t;p,1)-\frac{t}{p-1}\right|=o(y/p).
\]
从 \(\psi\) 转到 \(\theta\) 的额外误差为 \(O(\sqrt y\log^2 y)=o(y/p)\)；从上端点到区间内部只付一个常数因子。部分求和给 \(S_K^w(y)\ge y(W(1)-o(1))\)，只计完全分裂的素数即可。其他尺度的素数和非负，并且
\[
\mathbb E\big[Y\,\mathbf1_{Y<Y_0}\big]\le Y_0=o(\mu),
\qquad
y_*\ge P^{3-\eta}/120.
\]
所以 \(\mathbb E S_K^w(Y)\ge (W(1)-o(1))\mu\)。这一步无需对低于 \(Y_0\) 的尺度使用平均素数分布定理。

满足 (4) 时，式 (3) 下界为 \((W(1)-o(1))\mu\)。逐项恒等式使 \(D(Y)\) 仅保留 Artin 非平凡且幂次不被 \(p\) 整除的非负项。删去总剩余幂次至少二的项，在每个尺度损失至多 \(O(p\sqrt Y\log^2 x)\)。平均损失除以 \(\mu\) 后，取 (1) 中 \(\beta=1/2\)，得到 \(O(p\log^2 x/\sqrt{y_*})=o(1)\)。再删去 \(\ell\equiv1\bmod p^2\) 的素数，平均损失至多 \(O(\mu\log x/p)\)，因每个 \(Y\) 上至多 \(Y/p^2\) 个这样的候选，每颗上方至多 \(p-1\) 项。唯一 \(p\) 上素理想在 \(L/K\) 中完全分裂，本就不贡献。故至少留下一颗 \(\ell\equiv1\bmod p,\ \ell\not\equiv1\bmod p^2,\ \ell\le x\) 的检测素数。这仍是 \(K\) 中次数一的素理想。对各深层方向加入其检测行的完整共轭轨道，沿用[原支撑下降](SECOND_CASE_SMALL_PRIME_DETECTION.md)。

## 3. 两种参数选取

- 固定 \(\beta_0<2/3\)，取 \(0<\eta<1\) 使 \((3-\eta)(1-\beta_0)>1\)，并取 \(b=2\eta\log P\)。此时 (4) 有 \(P\) 的幂节省，且 \(T=4r/b\le10/\eta\)。取 \(T_0=10/\eta\) 即得第一项。
- 固定 \(c>1/3\)，取 \(\kappa=3c-1>0\)，\(b=\kappa\log\log P\)，及 \(\beta_*=\frac23-c\frac{\log\log p}{\log p}\)。对充分大的 \(P\)，任一固定 \(0<\eta<1\) 都容许此 \(b\)。因 \(P\asymp p\)，式 (4) 左边为 \(O((\log P)^{1-3c+\kappa/6+o(1)})=o(1)\)，而 \(T=O_c(\log p/\log\log p)\)。这给第二项。

等价地，在相应密度一集合上，若存在满足 (P+) 的第二情形反例，则至少一个深层字符的 \(Z\) 在所述窗口内有零点。这里只缩小了要控制的窗口，没有证明窗口无零点。已闭合的无条件指数范围不变。

[复算程序](second_case_bounded_zero_window_checks.py)以分段密度积分独立核对 \(F\)，并检查 Mellin 因子、倾斜矩界、衰减界及两种参数的裕量。[证书](second_case_bounded_zero_window_checks.json)
