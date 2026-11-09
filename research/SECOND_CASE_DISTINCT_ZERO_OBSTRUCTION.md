# 第二情形的尺度区间与不同零点数

沿用[作用核扭曲](SECOND_CASE_TWIST_ZERO_DENSITY.md)的 \(a,d,Z_\psi\) 和[两尺度平衡](SECOND_CASE_TWO_SCALE_ZERO_BALANCE.md)。本页将同一字符的平衡式扩展到连续尺度，并以等距采样消去重复出现的零点。若缺少合格检测素数，相关窗口必须含足够多的**不同复位置**。同一位置的重数可以增加其贡献，却不能增加插值所见的项数。

## 1. 统一尺度上的幂节省

取 \(P\le p<2P\)，在[两尺度参数](SECOND_CASE_TWO_SCALE_ZERO_BALANCE.md#1-两个尺度上的同一显式公式)中固定 \(\lambda=1/2,\eta=1/8\)，并令 \(x\) 遍历 \([x_-,x_+]\)，其中 \(x_+=P^3/120,\ x_-=x_+P^{-1/2}\)。采用同一个 \(V,F,W,r,h,T\)。实际尺度 \(Y=xe^{-V}\) 都落在 \([P^{17/8},P^3]\) 内，对充分大的 \(P\) 成立。为控制插值权重，这里需要比原主项的 \(o(1)\) 更强的误差。

写 \(\Psi(t)=\sum_{n\le t}\Lambda(n)\)，令 \(E_p(y)\) 为
\[
\max_{0\le t\le y}
\left|\psi(t;p,1)-
\frac{\Psi(t)-\sum_{p^j\le t}\log p}{p-1}\right|.
\]
这是**以实际主特征和为中心**的误差。因为素数模数 \(p\) 的非主特征全部本原，特征正交与 [Akbary–Hambrook 的 Vaughan 最大均值定理 1.2](https://arxiv.org/pdf/1309.2730) 给出
\[
\sum_{P\le p<2P}E_p(y)
\ll (y/P+P\sqrt y+\sqrt P\,y^{2/3}+y^{5/6})(\log P)^C .
\tag{1}
\]
求和只对素数。定理中的本原特征和取 \(Q=2P\)，其权 \(q/\varphi(q)\) 与正交系数 \(1/\varphi(p)\) 相差因子 \(1/p\le1/P\)。对 \(y\ge P^{17/8}\)，右端至多 \(yP^{-1/16}(\log P)^C\)。

在 \([P^{17/8},P^3]\) 取相邻端点之比至多二的一组 \(O(\log P)\) 端点。用 \(yP^{-1-1/64}\) 作误差阈值，式 (1) 给出每个二进区间总共 \(O(P^{1-3/64}(\log P)^{C+1})\) 个例外指数。跨二进区间求和，得到素数相对密度一集合。对其余的 \(p\) 和所有实际尺度 \(Y\)，均有 \(E_p(Y)\ll YP^{-1-1/64}\)。部分求和，并用 \(O(p\sqrt Y\log^2Y)\) 处理素数幂及非一次剩余，得
\[
S_K^w(Y)=S_{\mathbb Q}^w(Y)+O(YP^{-1/64}).
\tag{2}
\]
其中左边完全分裂素数的每项系数是 \(p-1\)，右边的 \(S_{\mathbb Q}^w\) 保留 \(\Psi\) 的所有素数幂。去掉模 \(p\) 主特征所遗漏的 \(p\) 次幂底项只花 \(O(\log Y)\)，而 \(K\) 中 \(p\) 上的一次项也至多 \(O(\log Y)\)。

然后才在 \(Y=xe^{-V}\) 上平均。对 \(\mathbb Q\) 的显式公式，极点项为 \(W(1)xF(1)\)。因为 \(\zeta\) 在 \(\Re s=1\) 无零点，且 \(T\le160/3\) 固定，低高度零点与直线 \(1\) 有固定的实部间距。由正权矩界，它们的归一化总贡献有幂节省。高处零点用[相位窗口的尾项界](SECOND_CASE_ZERO_PHASE_WINDOW.md#1-全窗口的二次衰减)，原显式公式余项也是幂节省。故存在绝对 \(\sigma_1>0\)，使
\[
\mathbb E S_K^w(Y)=W(1)xF(1)(1+O(P^{-\sigma_1}))
\tag{3}
\]
在整个 \(x\) 区间成立。这样处理主特征无需假设 \(\zeta\) 的全高零点界。

## 2. 不同零点位置的必要下界

令 \(\delta=\log d/(2C_0a\log p)\)（\(d>1\)），取窗口
\[
\Omega=\{\rho\text{ 属于某个 }Z_\psi:\quad
4/7<\Re\rho<1-\delta,\quad |\Im\rho|\le T\}.
\]
这里计数贡献时保留各因子中的重数。实部至多 \(4/7\) 的零点总贡献为
\(O(P^{-1/56}\log P)\)，因为 \(y_{-,*}=P^{19/8}/120\) 且 \((19/8)(1-4/7)=57/56\)。
实部至少 \(1-\delta\) 的有限高度零点，包括实轴，由[两尺度的异常零点论证](SECOND_CASE_TWO_SCALE_ZERO_BALANCE.md#1-两个尺度上的同一显式公式)处理，归一化误差 \(O(d^{-1/2})\)。高处零点、非一次剩余及 \(\ell\equiv1\bmod p^2\) 项都有幂节省，且这些估计在 \(x\) 上一致。于是若不存在
\(\ell\le p^3/120,\ \ell\equiv1\bmod p,\ \ell\not\equiv1\bmod p^2\)
的检测素数，则对同一密度一集合及所有 \(0\le t\le H=\tfrac12\log P\)，
\[
\left|1+\sum_{\rho\in\Omega}C_-(\rho)e^{(\rho-1)t}\right|
\le \epsilon_P,\qquad
\epsilon_P\ll P^{-\sigma}+d^{-1/2}
\tag{4}
\]
其中 \(\sigma>0\) 绝对，\(C_-\) 是 \(x_-\) 处的[归一化贡献](SECOND_CASE_TWO_SCALE_ZERO_BALANCE.md#1-两个尺度上的同一显式公式)。该和为实数，因全部扭曲及其零点多重集在复共轭下稳定。证明是将 (3) 代入原显式公式，并用无检测时删减后的计数为零。

设 \(m\) 为 \(\Omega\) 中**不同复位置**的数目。将重复项合并，写不同位置为 \(\rho_1,\ldots,\rho_m\)。若 \(m=0\)，(4) 强迫 \(\epsilon_P\ge1\)。否则在 \(t=jH/m\)（\(0\le j\le m\)）采样，置
\[
z_i=e^{(\rho_i-1)H/m},\qquad
B(Z)=\prod_{i=1}^m\frac{Z-z_i}{1-z_i}=\sum_{j=0}^m b_j Z^j .
\]
即使两个不同位置映到同一 \(z_i\)，这个积仍可用。按 \(b_j\) 组合 (4) 的采样值，因 \(B(1)=1\)、\(B(z_i)=0\)，恰得 \(1\)。又 \(|z_i|\le e^{-\delta H/m}\)，故
\[
1\le\epsilon_P\sum_{j=0}^m|b_j|
\le \epsilon_P
\left(\frac{1+e^{-\delta H/m}}{1-e^{-\delta H/m}}\right)^m.
\tag{5}
\]
它只用插值消去，没有依赖零点之间的最小间距。可与经典[指数多项式的局部估计](https://www.mathnet.ru/eng/aa397)比较。

还可把共轭位置配对。节点 \(z,\bar z\) 的二次因子系数绝对值之和为
\[
\frac{1+2|\Re z|+|z|^2}{1-2\Re z+|z|^2}.
\]
若 \(\Re z\le0\)，这个量恰等于 1。即使共轭位置在采样后映到同一实节点，该公式仍成立。因此 (5) 的右端可把外面的指数 \(m\) 换成 \(k=\#\{i:\Re z_i>0\}\)，而括号中的步长仍为 \(H/m\)。实零点本身给正实节点。这是对不同位置的额外相位限制。

对 \(d\to\infty\)，(5) 给出 \(m\gg\delta H\)，常数绝对。确实，若 \(m\le c\delta H\)，取足够小的绝对 \(0<c\le1\)，则括号小于 \(3\)，且 \(\delta H\le\log d/(4C_0a)\)。于是 \((P^{-\sigma}+d^{-1/2})3^m=o(1)\)，矛盾。特别是固定作用阶 \(a\) 时，检测失败需要至少 \(\gg_a\log p\) 个不同复位置。此前的[多重集质量下界](SECOND_CASE_TWIST_ZERO_DENSITY.md)在它自身的窗口及同一密度一交集上仍须满足。这个结论排除零点质量集中在少量重复位置上的情形。尚无该窗口的无条件不同位置上界，已有无条件指数覆盖不变。

[复算程序](second_case_distinct_zero_obstruction_checks.py)核验采样消去、节点碰撞、重复项以及均值定理的指数代入。[证书](second_case_distinct_zero_obstruction_checks.json)
