# 对每个稀疏指数的完全分裂主项与第二情形检测窗口

2026-11-24 更新。已独立验证的 Dirichlet 临界线结果现把本稿底域主项的门槛降为 \(D>2\)。高因子的强制整除扩到 \(r_+(p)+1\le c_0p^{1/4}/(\log p)^{3/2}\)，压缩零点障碍的幂窗口扩到 \(\alpha<1/4\)。该扩展仍需独立控制非阿贝尔目标的检测。[范围核对与扩展推导](FERMAT_CUSPIDAL_FUNCTION_CLASSIFICATION_AND_DIRICHLET_WINDOW.md#42-强制高因子的扩大窗口)

设 \(p\ge5\) 为素数，\(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，记 \(r_+(p)\) 为 \(\mathrm{Cl}(F)/p\mathrm{Cl}(F)\) 的非零特征分量个数。下文固定 \(0\le\alpha<1/6\)，并考虑所有充分大的满足 \(r_+(p)\le p^\alpha\) 的素数 \(p\)。采用两项公开的无零点定理及一个单模数零点密度定理。它们的用处分别列在相应步骤。

## 1. 单个素数模数的完全分裂主项

取固定的非负函数 \(w\in C_c^\infty((1/2,1))\)，且 \(w\not\equiv0\)。记 \(W(s)=\int_0^\infty w(u)u^{s-1}\,du\)。对任意固定 \(7/3<D\le3\)，存在 \(\delta>0\)，使得在 \(p^D\le Y\le p^3\) 上一致有
\[
 (p-1)\sum_{\substack{\ell\ {\rm prime},\ \ell\equiv1\bmod p\\
                            \ell\not\equiv1\bmod p^2}}
           \log\ell\, w(\ell/Y)
   =YW(1)+O_{D,w}(Yp^{-\delta}). \tag{1}
\]

记 \(S_H^w(Y)=\sum_{\mathfrak q,t\ge1}\log N\mathfrak q\,w((N\mathfrak q)^t/Y)\)，其中 \(\mathfrak q\) 遍历数域 \(H\) 的素理想，\(t\) 为幂次。将 \(-\zeta_K'/\zeta_K\) 的 Mellin 积分线从 2 移至 \(-1/2\)。\(W\) 整且在固定竖带上衰减任意幂次，故[原平滑显式公式的移线与零点计数](SECOND_CASE_FINITE_ZERO_WINDOW.md#2-平滑公式只需要有限高度)给出
\[
 S_K^w(Y)=YW(1)-\sum_{\rho=\beta+i\gamma} Y^\rho W(\rho)
       +O_w(p+Y^{-1/2}p\log p).
\]
余项来自 \(s=0\) 的平凡零点与左侧积分。这里 \(n_K=p-1\)、\(D_K=p^{p-2}\)，每个单位高度区间的零点数为 \(O(p\log(p(|\gamma|+3)))\)。\(\zeta_K\) 的非平凡零点由模 \(p\) 的非主特征和主特征所诱导的 \(\zeta\) 给出。全部满足 \(\beta\le\theta_D=7/8\)。对 \(1/2<\sigma<1\)，计重数的零点总数满足
\[
 N_p(\sigma,T)\ll_\epsilon(pT)^{(7/3)(1-\sigma)+\epsilon}.
\]
主特征的有限 Euler 因子只在实部零处添零。这里用 [Dirichlet \(7/8\) 定理及其 Lean 声明](https://github.com/openai/math/blob/main/lean/docs/003.md) 与 [Chen–Gupta–Li，定理 1.2](https://arxiv.org/html/2507.08296v2)。

取固定小 \(\tau>0\) 使 \(2(1+\tau)<D\) 且 \((7/3)(1+\tau)<D\)，置 \(T=p^\tau\)。\(|\gamma|>T\) 的零点以 \(Y|W(\rho)|\) 和单位高度计数控制。取 \(J\) 使 \(\tau(J-1)>2\)，归一化误差为 \(O_w(pT^{1-J}\log(pT))\)。再取固定 \(1/2<\sigma_*<1-(1+\tau)/D\)。低高度且 \(\beta\le\sigma_*\) 的归一化误差是 \(O_w(pT\log(pT)Y^{\sigma_*-1})\)。

其余低高度零点分入覆盖 \([\sigma_*,\theta_D]\) 的有限个区间 \([\sigma_i,\sigma_{i+1}]\)，只需在有限个固定的 \(\sigma_i\) 上使用密度估计。令 \(A=(7/3)(1+\tau)\)，取最大区间长度 \(h\) 与 \(\epsilon>0\) 使 \(Dh+(1+\tau)\epsilon<(D-A)(1-\theta_D)/2\)。在每段上有
\[
 N_p(\sigma_i,T)Y^{\sigma_{i+1}-1}
 \ll_\epsilon p^{-(D-A)(1-\sigma_i)+Dh+(1+\tau)\epsilon}
 \le p^{-(D-A)(1-\theta_D)/2}
\]
其中最后一个界省略了前式的常数。三部分零点贡献均有固定幂节省。将 \(S_K^w(Y)\) 化成有理素数和时，总剩余幂次至少二的项为 \(O(p\sqrt Y\log^2Y)\)，而 \(p\) 上的项为 \(O(\log Y)\)。在完全分裂项中，\(\ell\equiv1\bmod p^2\) 的候选至多 \(Y/p^2\) 个，其总量为 \(O(Y\log Y/p)\)。这些误差仍各有固定幂节省，得到 (1)。不作最后一次删减时也有同一主项。

## 2. 反例高因子的强制素数乘积

有一个绝对常数 \(c>0\)，使得
\[
 X=\frac{cp^3}{(r_+(p)+1)^4(\log p)^4},\qquad
 Q_X=\prod_{\substack{\ell\le X\ {\rm prime},\ \ell\equiv1\bmod p\\
                                  \ell\not\equiv1\bmod p^2}}\ell
\]
满足下列必要条件。任一本原第二情形反例 \(x^p+y^p=z^p,\ p\mid z\)，都有
\[
 p^{p-1}Q_X^p\mid x+y,\qquad Q_X\mid z,\qquad
 \log|x+y|\gg X,\qquad\log |z|\gg X/p. \tag{2}
\]
对定义 \(Q_X\) 的每颗素数，使用[正类群权重的短关系](SECOND_CASE_SPARSE_DILATION_SEED.md#2-不必事先搜索短关系)和[全共轭轨道的支撑保持](SECOND_CASE_CONJUGATE_PRIME_DESCENT.md#3-保持同一有理素数上方的全部支撑)。它们同时保证整数起点上 \(\ell\mid x+y\)，以及一般下降状态中整个轨道保持在高因子。所需短关系的权重和为 \(O((r_++1)^2\log^2p)\)。这里仅用 \(p\nmid(\ell-1)/p\) 的分支，因此稀疏参数是 \(r_+\)，无需限制全部不规则指标的个数。因本原性，\(\ell\nmid xy\)，奇素数的提指数公式给出 \(v_\ell(x+y)=p v_\ell(z)\)；在 \(p\) 上给出 \(v_p(x+y)=p v_p(z)-1\ge p-1\)。

固定 \(D\) 严格介于 \(7/3\) 与 \(3-4\alpha\) 之间。由 \(r_+\le p^\alpha\)，充分大时 \(p^D\le X\le p^3\)。把 (1) 用于 \(Y=X\)，再用 \(w\le\|w\|_\infty\)，得到 \(\log Q_X\gg_w X/p\)，从而得 (2)。此处的充分大阈值是渐近的。

## 3. 检测失败所需的零点数量

在第 2 节的稀疏范围内，固定参数
\[
 7/3<d_-<d_+<3-4\alpha,\qquad
 1/2<\beta_0<1-1/d_-.
\]
可取常数 \(\eta>0\) 和 \(T_0>0\)，使以下结论对**每个**充分大的 \(p\) 成立。若第二情形存在本原反例，则至少有一条偶不分歧根式特征线 \(\mathbb F_p[u]\) 的压缩比值 \(Z=\zeta_M/\zeta_{K_0}\) 满足两条限制，其中 \(v=[L:M]\)，\(L=K(\sqrt[p]{u})\)。

1. 在 \(\beta_0<\Re\rho\le31/32\)、\(1/(2\log p)<|\Im\rho|\le T_0\) 内有 \(\gg (p/v)p^{(d_+-\eta)/32}\) 个零点，按重数计。
2. 在 \(\beta_0<\Re\rho\le31/32\)、\(|\Im\rho|\le T_0\) 内有 \(\gg\log p\) 个不同的零点位置。

因此，若每条偶不分歧根式特征线的比值 \(Z\) 在第一条窗口无零点，便可闭合第二情形。此有限零点充分条件去掉了[原下降条件](SECOND_CASE_CONJUGATE_PRIME_DESCENT.md#5-密度一集合上的有限零点条件)中的密度一例外集合。第二条计数允许靠近实轴的零点，因为其证明需要保留各零点项的符号。

例如 \(\alpha=1/10\) 时，可取 \(d_-=5/2\)、\(d_+=51/20\)、\(\beta_0=7/12\)、\(\eta=1/20\)。第一条窗口可用 \(T_0=200\)，重数下界为 \(\gg(p/v)p^{5/64}\)。

**显式公式与一致误差。** 令 \(\eta<1\) 足够小，使 \(d_--2\eta>7/3\) 且 \((d_--\eta)(1-\beta_0)>1\)。令 \(X_0\) 遍历 \([p^{d_-},p^{d_+}]\)。因 \(p^{d_+}\le X\)，第 2 节的代数窗口覆盖这里的全部尺度。若每条线都被 \(X\) 内合格素数检测，则由[共轭支撑下降](SECOND_CASE_CONJUGATE_PRIME_DESCENT.md#4-闭合下降与-grh-推论)排除反例。故在存在反例时，取一条在 \(X\) 内无检测素数的线。对应的 \(L/K\) 循环、不分歧且 \(p\) 上的主素理想完全分裂，这些事实也适用于实伪单位代表。由[压缩恒等式与判别式界](SECOND_CASE_FINITE_ZERO_WINDOW.md#1-压缩不分歧字符的-ζ-函数差)，有
\[
 \frac{\zeta_L}{\zeta_K}=Z^v,\qquad
 [M:\mathbb Q]=p(p-1)/v,\qquad \log D_M\le p(p-2)\log p/v.
\]
比值 \(Z\) 全纯，其零点计入 \(\zeta_M\) 的零点。由 [Cureton–Thorner，定理 1.1](https://hexagonmath.org/2610.00200v2) 及其 [Lean 声明](https://github.com/AxiomMath/DedekindZetaZeroFree/tree/09afbb4ce6570c1615d58509dc197fc9f0956b7d)，这些非平凡零点满足 \(\Re\rho\le\theta_M=31/32\)。下面的证明对任何固定 \(\theta_M<1\) 都适用，第一条中的 \(1/32\) 随之换成 \(1-\theta_M\)。例如 [Liu 的 2026 年 10 月预印本第 3 版](https://hexagonmath.org/2610.00655v3) 给出约 \(0.874073\) 的更小边界，其页面注明形式化仍在进行。正文保留有独立形式化声明的 \(31/32\)。

取 \(n=\lceil4\log p\rceil\)、\(b=2\eta\log p\)，设 \(V\) 为 \(n\) 个独立 \([0,b/n]\) 均匀变量之和，\(Y=X_0e^{-V}\)。写
\[
 A(s)=\mathbb E(e^{-sV})=\left(\frac{1-e^{-bs/n}}{bs/n}\right)^n,\quad
 \mu=X_0 A(1),\quad Y_*=X_0p^{-\eta}.
\]
由[正权尺度平均的矩界](SECOND_CASE_BOUNDED_ZERO_WINDOW.md#1-用正权平均压低高处零点)，
\[
 \mu\ge Y_*,\qquad
 \frac{|X_0^\rho A(\rho)|}{\mu}\le Y_*^{\beta-1},\qquad
 |A(\rho)|\le2^{-n}\quad(|\gamma|>T_0=10/\eta)
\]
对 \(0\le\beta=\Re\rho\le1\) 及充分大的 \(p\) 成立。最后一式由 \(T_0\ge4n/b\) 得到。

在 \(D(Y)=S_K^w(Y)-S_L^w(Y)/p\) 上使用压缩显式公式并取平均。每项的系数由同一素理想在 \(L/K\) 的分解给出。它在 Artin 元为单位时为零，Artin 元非平凡时只保留幂次不被 \(p\) 整除的项。由所选特征线无合格检测，\(D(Y)\) 只可能来自总剩余幂次至少二的项及 \(\ell\equiv1\bmod p^2\) 的项。故 \(0\le D(Y)\ll p\sqrt Y\log^2Y+Y\log Y/p\)。归一化后的平均误差有幂节省，因为 \(Y\ge p^{d_--2\eta}>p^{7/3}\)。底域主项由 (1) 的未删减版本在每个 \(Y\) 上一致控制。压缩显式公式的余项乘以 \(v/p\) 后为 \(O_w(p\log p)\)。此外，\(\frac vp\sum_{\rho_Z}|W(\rho_Z)|\ll_w p\log p\)，由 \(\zeta_M\) 的单位高度计数和 \(W\) 的衰减得到。因此实部至多 \(\beta_0\) 的零点合计归一化误差至多 \(O_w(p\log p\,Y_*^{\beta_0-1})\)。\(|\gamma|>T_0\) 的零点贡献至多 \(O_w(p^{1+\eta}\log p\,2^{-n})\)，这里用 \(X_0/\mu\le p^\eta\)。合并各项，存在固定 \(\delta_0>0\)，使得
\[
 1+\frac{v}{pW(1)}
       \sum_{\rho\in\Omega}\frac{X_0^\rho W(\rho)A(\rho)}{\mu}
   =O(p^{-\delta_0}),\qquad
 \Omega=\{\rho_Z:\ \Re\rho_Z>\beta_0,\ |\Im\rho_Z|\le T_0\}. \tag{3}
\]
误差对 \(p\)、特征线和 \(X_0\) 一致。显式公式中的零点项在 \(D(Y)\) 中取正号，因为 \(D=(1-1/p)S_K^w-(v/p)(S_M^w-S_{K_0}^w)\)。

**按重数计。** 对 \(|\gamma|\le1/(2\log p)\)，\(X_0^\rho W(\rho)A(\rho)\) 是 \( (Yu)^\rho\) 按正测度 \(w(u)\,du/u\) 和 \(V\) 的分布所作的平均。由于 \(1/2<u<1\)、\(Y\ge p^{d_--2\eta}\)、\(X_0\le p^{d_+}\)，有 \(0<\log(Yu)\le d_+\log p\) 对充分大的 \(p\) 成立，故这部分零点的实部贡献非负。其余零点中每项绝对值除以 \(\mu\) 至多 \(\sup_{\beta_0\le t\le\theta_M} W(t)\,Y_*^{\theta_M-1}\)。式 (3) 强制这些项抵消一个固定正量。取 \(X_0=p^{d_+}\) 得第一条。

**按不同位置计。** 合并式 (3) 的重复零点，令 \(m\) 为不同位置数，\(H=(d_+-d_-)\log p\)。把 \(X_0\) 写为 \(p^{d_-}e^t\)，因为 \(\mu=X_0 A(1)\)，式 (3) 对 \(0\le t\le H\) 化成 \(1+\sum_{i=1}^m c_i e^{(\rho_i-1)t}=O(p^{-\delta_0})\)，其中 \(c_i\) 与 \(t\) 无关。若 \(m=0\) 已矛盾。否则以 \(t=jH/m\)、\(0\le j\le m\) 采样。取 \(z_i=\exp((\rho_i-1)H/m)\)，用多项式 \(\prod_i(Z-z_i)/(1-z_i)\) 的系数线性组合各采样式。它在 1 处为 1，在各 \(z_i\) 处为 0。由[采样消去的系数界](SECOND_CASE_DISTINCT_ZERO_OBSTRUCTION.md)，
\[
 1\ll p^{-\delta_0}
 \left(\frac{1+e^{-(1-\theta_M)H/m}}{1-e^{-(1-\theta_M)H/m}}\right)^m.
\]
若 \(m\le c_0\log p\)，取 \(c_0>0\) 足够小，可使 \(e^{-(1-\theta_M)H/m}\le1/2\) 且 \(3^m\le p^{\delta_0/2}\)，矛盾。此结论的常数不要求特征线的作用阶固定。

**按 Artin 因子计。** 设 \(a\) 是 \(\operatorname{Gal}(K/\mathbb Q)\) 在 \(\operatorname{Gal}(L/K)\) 上的作用像阶数，\(U\) 为作用核。由[作用核扭曲的迹恒等式](SECOND_CASE_TWIST_ZERO_DENSITY.md#1-完全分裂用到全部作用核扭曲)，\(\zeta_L/\zeta_K=(\prod_{\psi\in\widehat U} Z_\psi)^a\)。这里的迹计算同样只要求 \(L/K\) 循环且不分歧、\(p\) 上分解群给出补群。故 \(Z^v=(\prod_\psi Z_\psi)^a\)，两侧逐点比较零点阶数。在第一条窗口，按 \(Z_\psi\) 各自的零点重数加总，得到至少 \(\gg(p/a)p^{(d_+-\eta)/32}\) 个零点。不同位置的集合与 \(Z\) 相同。

这两条计数把第二情形的缺口集中在压缩比值的内部零点上。目前缺少足以违反其中任一必要下界的统一零点上界。此处的结论未新增有限指数的闭合范围。
