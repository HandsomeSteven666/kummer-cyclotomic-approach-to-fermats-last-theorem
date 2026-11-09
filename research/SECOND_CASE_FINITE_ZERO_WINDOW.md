# 第二情形的较小子域与有限零点窗口

设 \(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，(P+) 表示 \(p\nmid h(F)\)。沿用[小素数检测与下降](SECOND_CASE_SMALL_PRIME_DETECTION.md)，目标是对每个非零深层单位字符找到一个 \(\ell\equiv1\bmod p,\ \ell\not\equiv1\bmod p^2,\ \ell\le p^3/120\) 的非平凡 Artin 检测。本文给出一个比全高 GRH 弱的条件：在一个明确的密度一素数集合上，只需控制相应较小子域的一个有限零点窗口。这个零点条件仍是外部假设。

## 1. 压缩不分歧字符的 ζ 函数差

在 (P+) 下，深层实单位空间按偶字符分解，每个分量至多一维。取其中一个非零字符 \(k\)，以 \(u\) 为代表，\(L=K(\sqrt[p]{u})\)。它在 \(K\) 上循环 \(p\) 次且不分歧，在 \(\mathbb Q\) 上 Galois。令 \(N=\operatorname{Gal}(L/K)\simeq C_p\)，\(\Delta=\operatorname{Gal}(K/\mathbb Q)\)。唯一的 \(p\) 上素理想在 \(K\) 中为主，故在 \(L/K\) 中完全分裂。因此在 \(p\) 上的分解群映到 \(\Delta\) 是同构，给出半直积 \(G=N\rtimes\Delta\) 的一个补群。Kummer 对偶使 \(\Delta\) 在 \(N\) 上的字符为 \(m=1-k\bmod p-1\)。它是奇字符。

令 \(U\) 为该作用的核。在 \(\Delta\) 中取任一子群 \(J\) 使 \(J\cap U=1\)，记 \(v=|J|\)，\(M=L^J,\ K_0=K^J\)。例如可取 \(\Delta\) 的整个 2-Sylow 子群，因为 \(U\) 阶为奇数。若作用忠实，则可取 \(J=\Delta\)，使 \([M:\mathbb Q]=p\)。

**恒等式。** 记 \(Z(s)=\zeta_M(s)/\zeta_{K_0}(s)\)。则
\[
 \frac{\zeta_L(s)}{\zeta_K(s)}=Z(s)^v. \tag{1}
\]
确实，在 \(G\) 的置换字符上，
\[
 \operatorname{tr}(G/J)-\operatorname{tr}(G/NJ)
 =v^{-1}\big(\operatorname{tr}(G/1)-\operatorname{tr}(G/N)\big).
\]
对商中不在 \(J\) 的元素，左边两个迹都为零。对商中非平凡而在 \(J\) 的元素，因其在 \(N\) 上作用非平凡，它在每个相应的仿射陪集上恰有一个不动点，所以两迹相等。在 \(N\) 的非单位元处，左边为 \(-[\,\Delta:J\,]\)；在单位元处为 \((p-1)[\,\Delta:J\,]\)。这给出逐项恒等式。对不分歧素数的每次 Frobenius 幂应用此式，得 Euler 因子的等式。对 \(p\)，分解群即惯性群，所有剩余次数为 1；对惯性群求平均得不变量维数，仍给同一 Euler 因子关系。由延拓得到 (1)。左边是 \(L/K\) 的非平凡有限 Hecke 特征的 \(L\) 函数之积，所以 \(Z\) 全纯，非平凡零点包含在 \(\zeta_M\) 的零点中并计重数。这里用标准的 [Artin 形式与 Hecke \(L\) 函数](https://www.jmilne.org/math/CourseNotes/cft.html)。

由判别式塔公式和 \(L/K\) 不分歧，
\[
 [M:\mathbb Q]=\frac{p(p-1)}v,\qquad
 \log D_M\le \frac{p(p-2)\log p}{v}. \tag{2}
\]
对 \(K_0\) 有对应的更小上界。式 (1) 所给的好处是可以直接对 \(Z\) 的零点提出条件，底域 Dirichlet 因子和分子、分母的公共零点均无需计入。若另假设 \(\zeta_K\) 的全高 GRH，则改以 \(\zeta_M\) 的全高 GRH 表述本身没有得到实质弱化；下面的有限窗口才给出较弱条件。

## 2. 平滑公式只需要有限高度

固定 \(j\ge2\)。在 \(0<u\le1\) 令 \(w_j(u)=u(1-u)^j\)，其余处为零，记 \(S_H^w(x)=\sum_{\mathfrak q,t}\log N\mathfrak q\,w_j((N\mathfrak q)^t/x)\)，其中 \(H\) 是数域、\(\mathfrak q\) 遍历其素理想，\(t\ge1\)。其 Mellin 变换为
\[
 W_j(s)=\frac{j!}{(s+1)(s+2)\cdots(s+j+1)},\qquad
 W_j(1)=\frac1{(j+1)(j+2)}.
\]
在 \(S_M^w-S_{K_0}^w\) 上对 \(-Z'/Z\) 应用 Mellin 反演。积分线从 2 移到 \(-1/2\)，不会越过 \(W_j\) 的极点。\(Z\) 在 1 处无零无极点，因为两个 Dedekind ζ 函数各有一个简单极点。在 \(s=0\) 的平凡零点贡献为 \(O_j([M:\mathbb Q]+[K_0:\mathbb Q])\)。在 \(-1/2\) 的积分上，由函数方程与在 \(3/2\) 绝对收敛的 Euler 乘积，\(\zeta_H'/\zeta_H\) 有界于 \(O(\log D_H+[H:\mathbb Q]\log(|t|+3))\)。故
\[
 S_M^w(x)-S_{K_0}^w(x)
 =-\sum_{\rho_Z}x^{\rho_Z}W_j(\rho_Z)
  +O_j\!\left(n_M+x^{-1/2}(\log D_M+n_M)\right). \tag{3}
\]
这里 \(n_M=[M:\mathbb Q]\)，零点按重数。此推导使用通常的 [Dedekind ζ 平滑显式公式](https://arxiv.org/abs/1312.4465) 的移线方法，权重改用在零点附近有界的 \(W_j\)。

所需零点计数可以不假设 GRH。对 \(\zeta_M\) 的完成函数，在 \(2+it\) 取 Hadamard 对数导数的实部。函数方程消掉 Hadamard 常数后，\(\sum_{\rho_M}\Re(2+it-\rho_M)^{-1}\) 等于 Euler 对数导数、判别式项、极点项和伽马项之和，故为 \(O(\log D_M+n_M\log(|t|+3))\)。每个 \(|\Im\rho_M-t|\le1\) 的零点贡献一个统一的正下界。这给出单位高度的零点计数，也证明移线时可避开零点并取横边趋于无穷；取避零距离为该单位区间零点数的倒数的常数倍即可，因 \(W_j\) 衰减至少三次。由 \(Z\) 的零点包含于 \(\zeta_M\) 的零点，得到
\[
 \sum_{\rho_Z}|W_j(\rho_Z)|\ll_j \log D_M+n_M,\qquad
 \sum_{|\Im\rho_Z|>T}|W_j(\rho_Z)|
 \ll_j \frac{\log D_M+n_M\log(T+3)}{T^j}.
\]
因此，若在 \(|\Im\rho|\le T\) 的所有 \(Z\) 零点满足 \(\Re\rho\le\beta_0\)，式 (2)、(3) 给
\[
 \frac vp|S_M^w(x)-S_{K_0}^w(x)|
 \ll_j p\log p\,x^{\beta_0}
 + xp\,\frac{\log p+\log(T+3)}{T^j}+p\log p. \tag{4}
\]

## 3. 密度一素数上的条件下降

**定理。** 固定 \(\delta>0\) 和 \(c>1/3\)。存在一个可用 Bombieri–Vinogradov 误差描述的素数密度一集合，使其中充分大的 \(p\) 有如下性质。若 (P+) 成立，且每个非零深层字符的 \(Z\) 在
\[
\frac{1}{4\log p}<|\Im\rho|\le p^\delta,\qquad
 \Re\rho>\frac23-c\frac{\log\log p}{\log p}
 \tag{5}
\]
中均无零点，则第二情形成立。

**证明。** 对 \(P\le p<2P\)，取 \(x=P^3/120\)，固定整数 \(j\ge2\) 使 \(j\delta>1\)。令
\[
 D(x)=S_K^w(x)-\frac1pS_L^w(x)
 =\left(1-\frac1p\right)S_K^w(x)-\frac vp(S_M^w(x)-S_{K_0}^w(x)).
\]
式 (3) 的零点项在 \(D(x)\) 中带正号。对 \(\rho=\beta+i\gamma\) 且 \(|\gamma|\le1/(4\log p)\)，\(x^\rho W_j(\rho)\) 的幅角绝对值不超过
\[
 |\gamma|\left(\log x+\sum_{i=1}^{j+1}\frac1i\right)<\frac{\pi}{2}
\]
对充分大的 \(p\) 成立。因此这一小带内的零点对 \(D(x)\) 的实部贡献非负，无需对它们假设零点区域。其余零点在 (5) 下可按 (4) 的绝对值估计：第一项除以 \(x\) 为 \(O_j((\log p)^{1-3c})=o(1)\)，因为 \(x\asymp p^3\)。第二项除以 \(x\) 为 \(O_j(p^{1-j\delta}\log p)=o(1)\)。各常数与字符无关。

由 [Bombieri–Vinogradov](SECOND_CASE_SHIFT_DETERMINANT_BOUND.md) 的最大误差形式，对这一二进区间除 \(o(P/\log P)\) 个素数 \(p\) 外，\(\theta(y;p,1)=y/(p-1)+o(x/p)\) 对 \(y\le x\) 一致成立。可取例如 \(x/(p\log P)\) 为误差阈值，再取定理中的对数节省幂足够大。部分求和给
\[
 (p-1)\sum_{\ell\equiv1\bmod p}\log\ell\,w_j(\ell/x)
  =xW_j(1)+o(x).
\]
因此 \(S_K^w(x)\ge xW_j(1)+o(x)\)，因为这些完全分裂素数以外的项非负。跨二进区间求和得到密度一集合。于是 \(D(x)\ge xW_j(1)+o(x)\)。

像既有检测引理那样，\(D(x)\) 逐项只保留 \(L/K\) 中 Artin 非平凡的素理想及非 \(p\) 倍的幂次，且全为非负。去掉有理范数不是素数的项损失 \(O_j(p\sqrt{x}\log^2 x)=o(x)\)。再去掉 \(\ell\equiv1\bmod p^2\) 的项损失 \(O_j(x\log x/p)=o(x)\)。最后仍有正项，得到要求的小检测素理想。对每个非零深层字符重复，同一密度一集合和同一上界均可用。加入每颗检测素理想的完整共轭轨道，字符投影使这些行在整个深层空间上共同单射。由[小辅助素数进入支撑及严格下降](SECOND_CASE_SMALL_PRIME_DETECTION.md)排除第二情形。证毕。

等价地，在该密度一集合内，满足 (P+) 的假想第二情形反例会强迫某个深层字符的较小子域比值 \(Z\) 在 (5) 内有零点。现有无条件零点区域不能保证这种窗口为空，本文未获得无条件检测。Hart–Harvey–Ong 的 [§7](https://arxiv.org/pdf/1605.02398#page=13) 也未提供超出原有范围的逐字符检测素数及其大小，不能据此扩大现有有限覆盖。

## 4. 可复算的有限群核验

[核验程序](second_case_finite_zero_window_checks.py)对小素数的全部奇字符及允许补群直接数固定点，并对 \(p\) 处的惯性平均作独立核对。另核验 Mellin 变换和主项系数。[证书](second_case_finite_zero_window_checks.json)。这些检查验证压缩恒等式与权重，不对实际 Dedekind ζ 零点作有限数值断言。
