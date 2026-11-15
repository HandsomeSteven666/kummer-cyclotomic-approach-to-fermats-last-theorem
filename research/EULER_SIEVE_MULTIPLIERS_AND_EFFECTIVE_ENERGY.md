# Euler 剥离乘子的有效长度与有限能量

日期：2026-11-15。接续[保留零点的 Euler 剥离](DIAGONAL_BOUNDS_AND_INVISIBLE_PRIME_FACTORS.md)。本页补齐剥离后函数自己的有效能量上限，量化删除乘子的尾，并证明当前绝对值估计的参数优化仍达不到检测预算。另在旧枚举范围之外计算首段真实保留素数的稠密 A 族系数。所有结论均为局部推进；完整 FLT 未证明。

## 1. 实际函数与删除乘子

设 \(p\ge13\) 为素数，\(n=p-1=2h,\ k=p\)，\(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)。令 \(L_\chi\) 为原检测族的非平凡本原 Hecke 函数，导子判别式参数 \(q_\chi\le p^{2p-3}\)，无穷型为 \(\Gamma_{\mathbb C}(s)^h\)。记 \(L_\chi^{(p)}\) 为删除 \(p\) 因子的函数。

以下使用前稿的**通用**剥离，而非另一个仅删除不可见小素数的变体。保留的有理素数恰为
\[
\mathcal R_X=\{\ell>X:\ell\equiv1\pmod p\},\qquad X>p.
\]
令 \(H_{\chi,\ell}(s)=L_{\chi,\ell}(s)/\zeta_{F,\ell}(2s)\)。先在 \(\Re s>1\) 定义
\[
\mathscr L_{\chi,X}(s)=\prod_{\ell\in\mathcal R_X}H_{\chi,\ell}(s)
=L_\chi^{(p)}(s)A_{\chi,X}(s).
\tag{1}
\]
精确的乘子是
\[
A_{\chi,X}(s)=
\prod_{\substack{\ell\ne p\\\ell\notin\mathcal R_X}}
 L_{\chi,\ell}(s)^{-1}
\ \prod_{\ell\in\mathcal R_X}\zeta_{F,\ell}(2s)^{-1}.
\tag{2}
\]
这里第二个乘积只在保留素数上出现：若相对于原 Hecke 函数写乘子，却又在已删除素数重复除以 \(\zeta_F(2s)\)，所得函数就不再是 (1)。

所有乘子局部零点均在 \(\Re s=0\)，无限部分在 \(\Re s>1/2\) 正常收敛。因此 (1) 在此半平面全纯，并与 \(L_\chi^{(p)}\) 有相同零点及重数。以下只给原 \(L_\chi\) 使用函数方程。

## 2. 绝对可和乘子的显式尾界

固定 \(1/2<r<1\)，写 \(A_{\chi,X}(s)=\sum_{m\ge1}a_A(m)m^{-s}\)。定义
\[
W(p,X,r)=\frac{X^{1-r}}{1-r}
+\frac{n\{\zeta(2r)-1\}}{2(1-2^{-r})}
+h\log\zeta(2r).
\tag{3}
\]

**定理 1。** 对每个实际因子，均有
\[
\sum_m|a_A(m)|m^{-r}\le e^{W(p,X,r)}.
\tag{4}
\]
从而对 \(\sigma>r,\ M\ge1\)，
\[
\boxed{\quad
\sum_{m>M}|a_A(m)|m^{-\sigma}
\le e^{W(p,X,r)}M^{-(\sigma-r)}.
\quad} \tag{5}
\]

**证明。** 对有限 Euler 乘积先用加权系数 \(\ell^1\) 范数的次乘性。完全分裂小素数的逆因子是次数 \(n\) 的行列式，其范数不超过 \((1+\ell^{-r})^n\)。利用 \(\ell=1+ap\) 的间距，不需素数分布定理即有
\[
n\sum_{\substack{\ell\le X\\\ell\equiv1\ (p)}}\ell^{-r}
\le np^{-r}\sum_{1\le a\le X/p}a^{-r}
\le\frac{X^{1-r}}{1-r}.
\]
对剩余次数 \(f>1\) 的素数，诱导矩阵由 \(n/f\) 个长度 \(f\) 的循环组成。局部行列式为
\(\prod_{j\le n/f}(1-\alpha_j\ell^{-fs})\)，\(|\alpha_j|=1\)，故对数范数至多 \((n/f)\ell^{-fr}\)。将素数及 \(f\mid n\) 扩大为所有整数，
\[
\sum_{f\ge2}\frac n f\sum_{m\ge2}m^{-fr}
\le\frac n2\sum_{m\ge2}\frac{m^{-2r}}{1-m^{-r}}
\le\frac{n\{\zeta(2r)-1\}}{2(1-2^{-r})}.
\]
保留素数的 \(\zeta_{F,\ell}(2s)^{-1}\) 为次数 \(h\) 的多项式，其绝对系数范数不超过对应的 \(\zeta_{F,\ell}(2r)\)。全乘积至多 \(\zeta_F(2r)\le\zeta(2r)^h\)。三项相加，取绝对收敛极限得 (4)。(5) 再用 \(m^{-(\sigma-r)}\le M^{-(\sigma-r)}\)。证毕。

所以要由此保证乘子截断的绝对误差不超过 \(\varepsilon\)，充分条件是
\[
\log M\ge\frac{W(p,X,r)+\log\varepsilon^{-1}}{\sigma-r}.
\tag{6}
\]
这是该上界给出的**充分长度**；没有证明实际最佳长度至少如此大。

## 3. 剥离后函数的显式增长

现在令 \(11/20\le r<3/5=\sigma\)，\(\delta=\sigma-r>0\)，\(d=h(2-r)\)，\(Z_2=\zeta(2)^n\)。

**引理 2。** 原非平凡 Hecke 函数满足
\[
|L_\chi(r+it)|
\le Z_2q_\chi^{(2-r)/2}e^{3h}(3+|t|)^d.
\tag{7}
\]

**证明。** 右边界 \(\Re s=2\) 的绝对 Euler 乘积至多 \(Z_2\)。左边界用原函数方程及 Gamma 递推得到
\[
|L_\chi(-1+it)|
\le Z_2q_\chi^{3/2}(2\pi)^{-3h}
 \{|t|(1+t^2)\}^{h}
\le Z_2q_\chi^{3/2}(1+|t|)^{3h}.
\tag{8}
\]
公式在 \(t=0\) 由连续性成立。

在宽度 3 的条带 \(-1<x<2\) 内，左边界的 Poisson 核在 \(x=r\) 为
\[
P_r(v)=\frac{\sin\theta}{6\{\cosh(\pi v/3)-\cos\theta\}},
\qquad \theta=\pi(r+1)/3.
\]
其质量为 \(m_r=(2-r)/3\)。因 \(r\ge11/20>1/2\)，\(\cos\theta<0\)，故
\[
P_r(v)\le\frac13e^{-\pi|v|/3},\qquad
\int_{\mathbb R}|v|P_r(v)\,dv\le6/\pi^2<1.
\tag{9}
\]
将 \(\log|L_\chi|\) 作条带次调和比较，并用
\(\log(1+|t-v|)\le\log(3+|t|)+|v|\)，左边界贡献至多
\[
\tfrac32m_r\log q_\chi+
3hm_r\log(3+|t|)+3h.
\]
两边界共同常数给 \(\log Z_2\)，遂得 (7)。严格比较可先在有限矩形上加入
\(\epsilon\cos(a(x-1/2))\cosh(at)\)，\(0<a<\pi/3\)，控制水平边，再令矩形趋于无穷、\(\epsilon\downarrow0\)。原 Hecke 整函数的有限阶增长足以消去水平边；没有假设零点不存在。证毕。

删 \(p\) 因子的额外因子至多 2，结合 (4) 得
\[
|\mathscr L_{\chi,X}(r+it)|
\le 2Z_2q_\chi^{(2-r)/2}e^{W+3h}(3+|t|)^d.
\tag{10}
\]
这里 \(d<k\)。同样的证明在移线所需的闭子条带上给多项式竖直增长。

## 4. 新函数自己的有效能量上限

记 \(\mathscr L_{\chi,X}(s)=\sum_m\widetilde a_\chi(m)m^{-s}\)，并定义
\[
\widetilde R_{\chi,k}(Y)=
\sum_{m\le Y}\widetilde a_\chi(m)(1-m/Y)^k,\quad
w_k(Y)=(1-1/Y)^k\mathbf1_{Y\ge1},
\]
\[
\widetilde U_\chi(Y)=\widetilde R_{\chi,k}(Y)-w_k(Y),\qquad
\widetilde E_\chi(H)=\int_0^H|\widetilde U_\chi(Y)|^2
Y^{-2\sigma-1}\,dY.
\tag{11}
\]
基准只有单位理想；纯目标的 \(p\) 项也已经在 (1) 中删除。

设
\[
C_\chi=
2Z_2q_\chi^{(2-r)/2}e^{W+3h}4^d
\left\{\frac1{\pi r}+\frac{k!}{\pi(k-d)}\right\}.
\tag{12}
\]

**定理 3。** 对 \(Y>0\)，
\[
|\widetilde R_{\chi,k}(Y)|\le C_\chi Y^r.
\tag{13}
\]
对 \(H\ge1\)，完整尾能量满足
\[
\boxed{\quad
\widetilde E_\chi(\infty)-\widetilde E_\chi(H)
\le \frac{C_\chi^2}{\delta}H^{-2\delta}
+\frac1{\sigma}H^{-2\sigma}.
\quad} \tag{14}
\]
尤其可取
\[
H_\chi=\max\left(64,
\left\lceil(2C_\chi^2/\delta)^{1/(2\delta)}\right\rceil\right),
\tag{15}
\]
使尾严格小于 1。亦可向上取到 2 的整数次幂。

**证明。** 在 \(\Re s=2\) 用有限 Riesz 反演，
\[
\widetilde R_{\chi,k}(Y)=\frac1{2\pi i}
\int_{(2)}\beta_k(s)\mathscr L_{\chi,X}(s)Y^s\,ds,\quad
\beta_k(s)=\frac{k!}{s(s+1)\cdots(s+k)}.
\]
移线至 \(r\) 无极点。由 (10) 和 \(d<k\)，水平边趋零且新线绝对收敛。在 \(|t|\le1\)，
\(|\beta_k(r+it)|\le B(r,k+1)\le1/r\)；
在 \(|t|\ge1\)，\(|\beta_k(r+it)|\le k!|t|^{-k-1}\)。
分别用 \((3+|t|)^d\le4^d\) 和 \(4^d|t|^d\)，积分即为 (12)。

再用 \(|w_k(Y)|\le1\) 及
\(|\widetilde U|^2\le2C_\chi^2Y^{2r}+2\)，从 \(H\) 到无穷积分得 (14)。
(15) 令第一项至多 \(1/2\)；\(H\ge64,\ \sigma=3/5\) 令第二项小于 \(1/2\)。证毕。

因此，新函数完整能量不但存在，而且有其自身的显式有限证书。这里没有继承旧 Hecke 的有限上限或函数方程。对有限 \(H_\chi\)，(11) 可按范数端点用前稿的不完全 Beta 正展开计算；尾小于 1 不说明有限主区间的能量小。

例如固定 \(r=11/20\)，原选择 \(X=p^4\) 给
\[
\log C_\chi=O(p^{9/5}+p\log p),\quad
\log H_\chi=O(p^{9/5}+p\log p).
\tag{16}
\]
同一量级也足以在 \(\sigma=3/5\) 把乘子截断误差控制到 \(e^{-1}\)。这是明确有效的上界，并非所需 \(p^{1/3}\) 节省。

## 5. 参数优化能改善多少

前稿对任意 \(X>p\) 的对角上界为
\[
\log\widetilde S_\chi(2\sigma)
\le\frac{2n(2\sigma)X^{1-2\sigma}}
{(2\sigma-1)\log(X/p)(1-X^{-2\sigma})}.
\tag{17}
\]
在 \(\sigma=3/5\)，将 \(X\) 减为
\(X=\lceil p^{10/3}\rceil\)，右端成为
\(O(p^{1/3}/\log p)\)，仍在检测预算内。固定 \(r=11/20\) 时，(16) 改善为
\[
\log H_\chi=O(p^{3/2}+p\log p).
\tag{18}
\]
进一步固定任意 \(0<\varepsilon<1/6\)，取
\(r=3/5-3\varepsilon/10\)，有
\[
\log H_\chi=O_\varepsilon(p^{4/3+\varepsilon}+p\log p).
\tag{19}
\]
这比 \(p^{9/5}\) 明显改善，仍高于所需 \(p^{1/3}\)。

**命题 4（本估计链的参数限制）。** 考虑 \(1/2<\sigma<2/3\)，目标对角指数 \(\kappa<1/2\)，令 \(X=p^\alpha\)。若要求 (17) 的幂次上界达到 \(p^\kappa\)，必须选择
\[
\alpha\ge\frac{1-\kappa}{2\sigma-1}.
\]
而 (3) 的第一项的幂次为 \(\alpha(1-r)\)，\(r<\sigma\)，故
\[
\alpha(1-r)>
\frac{(1-\kappa)(1-\sigma)}{2\sigma-1}
>1-\kappa>\kappa.
\tag{20}
\]
所以仅优化这些参数，无法使**这套绝对值上界**同时给出对角和乘子两项的 \(p^\kappa\) 预算。

这是上界公式的限制，不是实际乘子、最优截断长度或实际能量的下界，更不是其他剥离方法的不可能性定理。其作用是确定下一步必须取得保留符号的估计，例如原函数与删除乘子的相关，或新函数完整异范数项的加权对数控制。继续只调 \(X\) 和移线参数不会由本估计链闭合检测。

## 6. 若原函数有右侧零点，缺失相关必须多大

还有一个不依赖绝对乘子估计的必要关系。固定 \(p,k,\sigma=3/5\)，让 \(X\) 变化，记完整能量为 \(\widetilde E_{\chi,X}\)。

**定理 5。** 若原实际因子在 \(\rho=b+it,\ b>\sigma\) 有零点，则对每个 \(X>p\)，
\[
\boxed{\quad
\widetilde E_{\chi,X}\ge
2(b-\sigma)|\beta_k(\rho)|^2X^{2(b-\sigma)}.
\quad} \tag{21}
\]
特别地，固定该零点而令 \(X\to\infty\)，完整能量必须增长；与此同时完整范数对角趋于零。因此完整异范数项最终必须为正，并至少有 (21) 给出的增长主项。

**证明。** 系数支持给 \(\widetilde U_\chi(Y)=0\) 于 \(Y\le X\)。由定理 3 其 \(\sigma\) 能量有限。故在 \(\Re s>\sigma\)，Cauchy–Schwarz 保证
\[
\int_X^\infty\widetilde U_\chi(Y)Y^{-s}\frac{dY}{Y}
=\beta_k(s)\{\mathscr L_{\chi,X}(s)-1\}.
\tag{22}
\]
等式先在绝对 Dirichlet 收敛区成立，再在此半平面解析延拓。剥离保留 \(\rho\)，在该点用 Cauchy–Schwarz：
\[
|\beta_k(\rho)|^2
\le\widetilde E_{\chi,X}
\int_X^\infty Y^{-2(b-\sigma)}\frac{dY}{Y}
=\widetilde E_{\chi,X}
\frac{X^{-2(b-\sigma)}}{2(b-\sigma)}.
\]
这给 (21)。另一方面，由 (17)，固定 \(p\) 时
\[
0\le\widetilde{\mathcal D}_{\chi,X}
\le B(2\sigma,2k+1)
\{\exp[O_p(X^{1-2\sigma}/\log(X/p))]-1\}\longrightarrow0.
\]
完整异范数项按前稿合法的积分极限定义为
\(\widetilde E_{\chi,X}-\widetilde{\mathcal D}_{\chi,X}\)，遂得结论。证毕。

本定理没有断言存在这样的零点。它把“保留零点但对角变小”的代价定量放到了异范数相关中：如果要由剥离证明零点排除，就须证明实际相关小于这个必要规模；有限前缀为零不能承担这一步。若另能对固定因子证明完整异范数项随 \(X\) 为 \(X^{o(1)}\) 的上界，就会排除该因子全部 \(\Re s>3/5\) 的零点；这项输入目前未取得。

## 7. 旧范围之外的真实系数检查

[核验程序](verify_euler_sieve_effective_energy.py)和[证书](euler_sieve_effective_energy_checks.json)重新枚举 \(p=37,\ X=37^4\) 到 \(2X\) 的全部完全分裂有理素数，计算实际圆分单位 \(u_2,u_4\) 的剩余符号。这里不是合成 Frobenius 模型。范数小于等于 \(X\) 的非恒定项全被删除；在 \((X,2X]\) 中还没有两个保留素数的乘积，故非恒定系数恰为这些素数上的实际诱导迹。

在 \(Y=2X\) 计算阶数 \(k=37\) 的完整稠密 A 族平滑和：使用整数权
\((Y-\ell)^{37}\) 累加全部 36 个共轭 Artin 点，再除以 \(Y^{37}\)。以精确有理投影同时取得均值、方差和均方；共同零 Artin 素数照常保留。

该首段自然很小：每个权重至多 \(2^{-37}\)，若其中素数个数为 \(N\)，对每个因子都有
\[
\int_0^{2X}|\widetilde U_\chi(Y)|^2Y^{-2\sigma-1}dY
\le\frac{(nN2^{-k})^2}{2\sigma}X^{-2\sigma}.
\tag{23}
\]
证明只需 \(|\operatorname{Tr}\rho|\le n\)、权重随 \(Y\) 增加，以及 \(Y\le X\) 时 \(\widetilde U=0\)。所以即使这一真实首段通过精确核验，也不能据其小推断到 (15) 的完整能量，或推断解析延拓接近 1。

具体得到 3500 颗保留素数，其中 3321 颗两坐标均非零，178 颗恰有一坐标为零，另有一颗实际共同零 Artin 素数 \(\ell=2902873\)。后者的所有稠密 A 迹仍为 36；通用剥离只删除到 \(X\)，并没有把全部共同项删光。

在 \(Y=3748322\) 处，去单位基准的平滑和的族均方严格包在
\(1.3703948772894264\times10^{-19}\) 附近，方差约
\(1.3391932238438972\times10^{-19}\)，均值约
\(-5.585844022663833\times10^{-11}\)。精确有理投影与独立圆分多项式计算一致。(23) 给每个实际因子的整个首段能量小于 \(2.079563\times10^{-20}\)。这些微小量主要反映高阶平滑对首段的压低，未当作完整能量证据。

作为上限的规模示例，\(p=37,r=11/20\) 时，程序以最大可能导子给出 \(X=37^4\) 对应 \(H=2^{70883}\)，改用 \(X=\lceil37^{10/3}\rceil=168788\) 对应 \(H=2^{42681}\)，均已严格验证尾小于 1。实际首段 \(2X\) 远未覆盖这一证明给出的区间。

## 8. 文献接口与本轮范围

核对 Thorner–Zaman 原文 Theorem 3.2 的数域统一零点密度估计：其底数包含 \(D_K^2QT^{n_K+2}\) 及 \(e^{O(n_K)}\)，其中 \(Q\) 为该文定义的最大特征导子范数。对这里的 \(K=\mathbb Q(\zeta_p)\)，仅 \(\log D_K=(p-2)\log p\) 已为 \(p\log p\) 量级。该定理本身不能直接给当前固定右半带所需的小于线性 \(p\) 的质量估计；这不是对所有新零点密度方法的排除。[原文，第 1151 页](https://msp.org/ant/2017/11-5/ant-v11-n5-p04-p.pdf#page=19)。

本页的新进展是 (4)–(6) 的有效乘子尾、(12)–(15) 的新函数有限能量证书、(18)–(20) 的优化与明确限制、(21) 的零点强制相关下界，以及旧枚举区间外的实际保留系数检查。所需完整能量或正对数质量的统一抵消仍未证明；没有扩大连续指数覆盖，没有闭合一般奇部或全部第一情形。材料仅在本地，不上传、不提交。
