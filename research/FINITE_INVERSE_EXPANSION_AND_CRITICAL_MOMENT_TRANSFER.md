# 多项式长度的有限逆展开与临界矩传递

日期：2026-11-14。继续[实子域因子剥离](PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md)。本页证明三项对变化 \(p\) 统一的输入：临近 1 的圆分 ζ 上界、多项式长度的精确有限逆展开，以及中央归一化截断矩的双向传递。因此剥离后逆系数的改动不再需要单独猜测一个大筛。仍未证明所需的单位扭曲振荡平均或完整 FLT。

## 1. 统一上界：不把数域次数藏进常数

设 \(p\ge7\)，\(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，\(h=(p-1)/2\)。所有理想均与 \(p\) 互素，上标 \((p)\) 表示删去相应 Euler 因子。

记
\[
Q=p-1,\quad m=\lceil\log_2p\rceil,\quad u_p=1+1/m,
\quad s=\lfloor\log_2m\rfloor,\quad L=\lceil m/s\rceil.
\tag{1}
\]
于是 \(2\le L\le m\)，且 \(Q^{1/L}\le m\)。定义明确的实数
\[
R_p=\frac Q{Q-1}\left[
10+4\log m+L-2+\frac2p
+\frac12\log\frac{m-1}{L-1}
+\frac{m}{2(L-1)}+\frac3m\right].
\tag{2}
\]

**定理 1。** 有无条件上界
\[
\boxed{\quad
\log\zeta_F^{(p)}(u_p)\le R_p
=O\!\left(\frac{\log p}{\log\log p}\right),\qquad
\zeta_K^{(p)}(u_p)\le \exp(2R_p).
\quad}
\tag{3}
\]
使用的唯一外部筛输入是标准 Brun–Titchmarsh 上界
\[
\pi(x;p,a)\le\frac{2x}{(p-1)\log(x/p)}\quad(x>p).
\tag{BT}
\]
其原始出处为 Montgomery–Vaughan, *The large sieve*, Theorem 2，
[DOI](https://doi.org/10.1112/S0025579300004708)；
本轮另在 [Kevin Ford 原稿首页](https://www.ford126.web.illinois.edu/wwwpapers/sigphi.pdf)核对了同一估计的区间形式。这里只将这条已证明的筛定理列为基础输入，不宣称重新证明整套大筛。

### 1.1. 剩余次数至少二的素理想

对 \(\ell\ne p\)，令 \(f\) 为它在 \(F\) 中的剩余次数。其上有 \(h/f\) 个范数 \(\ell^f\) 的素理想，\(f\mid h\)，且
\(\ell^f\equiv\pm1\bmod p\)，故 \(\ell^f\ge Q\)。

先看 \(2\le f<L\)。每个 \(f\) 对应 \(2\varphi(f)\le2f\) 个模 \(p\) 剩余类；每类中小于 \(p\) 的可能素数贡献至多 \(Q^{-1}\)，其余正整数贡献至多 \(p^{-f}\zeta(f)\le2p^{-f}\)。因此其所有素理想的范数倒数和至多
\[
\sum_{2\le f<L}\frac h f\,2f
 (Q^{-1}+2p^{-f})\le L-2+\frac2p.
\tag{4}
\]
这里把 \(f\mid h\) 的限制扩大到全部整数只增大上界。

对 \(L\le f\le H:=m-1=\lfloor\log_2Q\rfloor\)，忘掉素数与剩余类限制。令 \(a=Q^{1/f}\ge2\)，积分比较给
\[
\sum_{r\ge\lceil a\rceil}r^{-f}
\le Q^{-1}+\frac{Q^{-1+1/f}}{f-1}.
\]
乘 \(h/f\) 并求和，得到
\[
S_{\rm mid}\le
\frac12\log\frac H{L-1}+\frac{Q^{1/L}}{2(L-1)}.
\tag{5}
\]
当 \(L=H+1\) 时中间区间为空，右边仍为有效上界。对 \(f>H\)，用
\[
\sum_{r\ge2}r^{-f}\le2^{-f}\left(1+\frac2{f-1}\right)
\]
及 \(Q<2^{H+1}\)，得到
\[
S_{\rm tail}\le\frac3{H+1}.
\tag{6}
\]
这些估计在 \(u_p>1\) 处仍有效，因为把素理想范数倒数换成 \(u_p\) 次方只会变小。

### 1.2. 完全分裂于 \(F\) 的素理想

此时 \(\ell\equiv\pm1\bmod p\)。小于 \(2p\) 的项乘 \(h\) 后可以放宽界为 2。对其余项，用 (BT) 和分部求和：
\[
h\sum_{\substack{\ell\ge2p\\\ell\equiv\pm1\ (p)}}\ell^{-u_p}
\le2u_p p^{1-u_p}
\int_{\log2}^{\infty}\frac{e^{-v/m}}v\,dv.
\tag{7}
\]
把积分在 \(m\) 处分开，右侧积分至多
\(\log(m/\log2)+e^{-1}\)。因 \(u_p<2,\ p^{1-u_p}\le1\)，全部 \(f=1\) 项至多 \(10+4\log m\)。

每个素理想的 Euler 对数高幂至多把首项乘
\((1-Q^{-u_p})^{-1}\le Q/(Q-1)\)。合并 (4)–(7)，并使用 \(Q^{1/L}\le m\)，得 (2)–(3) 第一式。

又因 \(L\asymp\log p/\log\log p\)，其他项均不大于同一量级，故 \(R_p=o(\log p)\)。对二次扩张 \(K/F\)，逐 Euler 因子比较给
\(\zeta_K^{(p)}(u)\le\zeta_F^{(p)}(u)^2\)（\(u>1\)）：分裂时相等，惰性时
\((1-q^{-2u})^{-1}\le(1-q^{-u})^{-2}\)。定理证毕。

## 2. 多项式长度的理想计数与卷积成本

令 \(\mathcal I_E\) 为 \(E=F,K\) 的 \(p\) 外整理想，\(d_{E,r}\) 表示常数理想函数 \(\mathbf1\) 的 \(r\) 次 Dirichlet 卷积，\(r\ge1\) 固定。

**推论 2。** 对任何固定 \(D>0,\eta>0,r\)，一致于 \(1\le X\le p^D\)，
\[
\begin{split}
\sum_{\substack{\mathfrak a\in\mathcal I_E\\N\mathfrak a\le X}}
d_{E,r}(\mathfrak a)&\ll_{D,r,\eta}Xp^\eta,\\
\sum_{\substack{\mathfrak a\in\mathcal I_E\\N\mathfrak a\le X}}
\frac{d_{E,r}(\mathfrak a)}{N\mathfrak a}
&\ll_{D,r,\eta}p^\eta.
\end{split}
\tag{8}
\]
证明直接用 Rankin 上界。例如第二个和不超过
\[
X^{1/m}\zeta_E^{(p)}(1+1/m)^r
\le2^D\exp(2rR_p)=p^{o(1)}.
\tag{9}
\]
第一个和再乘 \(X\)。所有依赖都已给出，不使用固定域的隐含常数。

特别地，扩张理想的中央权重满足
\[
H_F(Y):=\sum_{\substack{\mathfrak b\in\mathcal I_F\\N_F\mathfrak b\le Y}}
\frac1{N_F\mathfrak b}
\le2^{D/2}\exp(R_p)\ll_{D,\eta}p^\eta
\quad(1\le Y\le p^{D/2}).
\tag{10}
\]
前轮固定右半带上的“趋于 1”估计不适用于临界线；(10) 在临界归一化下给出的是次幂成本，而非 \(1+o(1)\)。

## 3. 多项式长度的精确有限逆展开

令 \(\delta\) 为单位理想上的指示函数，\(\mu_K\) 为理想 Möbius 函数。每个 \(K\) 的 \(p\) 外素理想的范数均为 \(\ell^f\equiv1\bmod p\)，所以至少为 \(p+1\)。

**定理 3。** 若 \(X<(p+1)^k,\ k\ge1\) 整数，则在 \(N\mathfrak a\le X\) 上逐理想有
\[
\boxed{\quad
\mu_K(\mathfrak a)=
\sum_{j=0}^{k-1}(-1)^j\binom{k}{j+1}d_{K,j}(\mathfrak a),
\quad d_{K,0}=\delta.
\quad}
\tag{11}
\]
证明：写 \(\mathbf1=\delta+V\)，则 \(V\) 仅支撑在非单位理想上，
\(V^{*k}\) 仅支撑在范数至少 \((p+1)^k\) 的理想上。在截断范围内，
\[
\mu_K=(\delta+V)^{*-1}
=\sum_{i=0}^{k-1}(-V)^{*i}.
\]
代入 \(V=\mathbf1-\delta\)，展开二项式并使用
\(\sum_{i=j}^{k-1}\binom ij=\binom{k}{j+1}\)，得 (11)。这是有限形式卷积恒等式，不要求某条 \(L\) 函数在该点非零。

当 \(X\le p^D\) 时可取 \(k=\lceil D\rceil\)，故项数与 \(p\) 无关。尤其在立方长度内，
\[
\boxed{\mu_K=3\delta-3\mathbf1+\mathbf1*\mathbf1
\quad(N_K\mathfrak a\le p^3).}
\tag{12}
\]
将系数乘任意 Hecke 字符仍保持恒等式。式 (12) 的二重和必须保留
\(N\mathfrak a\,N\mathfrak b\le X\) 的共同截断，不能改为两个分别截断的和的平方。
同样，不能把这个有限系数恒等式当成解析恒等式
\(1/L=3-3L+L^2\)；截断外的尾项尚未在临界带中得到控制。

因此中央归一化逆多项式在立方长度内，精确等于常数项、普通字符和，以及一个保留共同乘积截断的二重字符和的线性组合。对一般固定多项式长度，至多需要 \(k-1\) 个普通因子的卷积；不需要在该范围内再假设一个独立的逆系数分解。

## 4. 剥离前后截断矩的双向传递

沿用前轮的实根式字符族：它们在 \(F\) 的扩张理想上恒为 1。令 \(a_0\) 为对 \(F\) 本原理想的指示函数，令 \(m_F\) 为剥离后逆系数。将 \(F\) 理想函数通过
\(\mathfrak b\mapsto\mathfrak b\mathcal O_K\) 扩张，记该运算为 \(\operatorname{ext}\)。有四条精确卷积：
\[
\begin{array}{ll}
\mathbf1=(\operatorname{ext}\mathbf1_F)*a_0,
&a_0=(\operatorname{ext}\mu_F)*\mathbf1,\\
m_F=(\operatorname{ext}\mathbf1_F)*\mu_K,
&\mu_K=(\operatorname{ext}\mu_F)*m_F.
\end{array}
\tag{13}
\]
这些是前轮唯一分解及其形式求逆；不把 \(m_F\) 视为对互素 \(K\) 理想分别乘法的函数。

取固定有界函数 \(w\)，支撑于 \((0,1]\)。对上述系数之一 \(\nu\)，定义真正的中央归一化多项式
\[
P_{\nu,\chi}(X,t)=X^{-1/2}
\sum_{\mathfrak a\in\mathcal I_K}
\nu(\mathfrak a)\chi(\mathfrak a)
w(N_K\mathfrak a/X)(N_K\mathfrak a)^{-it}.
\tag{14}
\]
对 (13) 中任一关系 \(\nu=(\operatorname{ext}b)*\nu'\)，直接按理想分解有
\[
P_{\nu,\chi}(X,t)=
\sum_{N_F\mathfrak b\le\sqrt X}
\frac{b(\mathfrak b)}{(N_F\mathfrak b)^{1+2it}}
P_{\nu',\chi}\!\left(\frac{X}{(N_F\mathfrak b)^2},t\right).
\tag{15}
\]
没有增大长度，没有引入独立高度变量，也没有把系数依赖误当作共同系数。

允许在任意有限字符族及任意高度测度上取 \(L^q\) 范数，\(1\le q\le\infty\)，并定义
\[
\mathfrak M_\nu(X)=\sup_{0<Y\le X}\|P_{\nu,\chi}(Y,t)\|_{L^q(\chi,t)}.
\]
**定理 4（临界截断矩传递）。** 对两对系数
\((\mathbf1,a_0)\)、\((\mu_K,m_F)\)，双向均有
\[
\boxed{\quad
\mathfrak M_\nu(X)\le H_F(\sqrt X)\mathfrak M_{\nu'}(X)
\ll_{D,\eta}p^\eta\mathfrak M_{\nu'}(X)
\quad(X\le p^D).
\quad}
\tag{16}
\]
证明对 (15) 用 Minkowski 不等式及 \(|b|\le1\)，然后用 (10)。乘上的高度相位模为 1，故同一论证覆盖混合高度矩及上确界范数。

对固定 \(r\) 个多项式的乘积，分别展开 (15)，对各长度独立取上确界，同样得到至多
\(\prod_{i=1}^r H_F(\sqrt{X_i})\) 的双向代价；由 (10) 仍可吸收为任意 \(p^\eta\)。所有因子沿用**同一个**高度变量。这使有限混合矩的幂指数在剥离前后保持；临界点处没有声称代价趋于 1。

## 5. 对零点检测的具体意义与限制

结合 (11)、(13)、(16)，剥离后真实逆多项式可先以次幂成本转回普通 Möbius 系数，再在任何固定多项式长度上精确化为有限个普通字符卷积。若分解光滑的共同乘积截断，Mellin 反演使用同一个积分频率，不能将它们替换成任意独立的高度。固定次数的系数绝对和由 (8) 控制，不会因数域次数为 \(p-1\) 而在这里暗增指数。

这消除了“剥离后逆系数非乘法，所以必须另猜一种大筛”的障碍。**尚缺的是同一真实单位扭曲族上的普通振荡矩估计**，其常数及长度幂必须对变化的 \(p\) 一致。本页没有证明这样的平均，也没有证明 (16) 本身带来任何字符抵消；绝对理想计数不能替代振荡。

还有一个不能预设的尺度条件：本页未证明全部相关零点能由长度 \(p^D\)、\(D\) 固定的多项式检测。[已计算的混合有限导子](KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md#2-所有非线性因子的解析导子)可达 \(p^{2p-3}\)，其平方根尺度为 \(p^{p-3/2}\)；一般近似函数方程不会自动将其缩成固定的 \(p\) 幂。若长度指数随 \(p\) 增长，(11) 所需的 \(k\) 也随之增长，不能再引用本页固定次数、固定 \(D\) 的次幂成本。这是目前推导的范围限制，不是短检测器不可能存在的定理。

即使把这些预处理全部完成，仍须建立[加权 Hecke 密度假设](KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md#3-精确的素数和与真正缺失的密度估计)所需的实质估计，或有效处理检测商的分母极点。一般奇不分歧部分与第一情形也仍未闭合。

## 6. 独立复核

程序 [verify_critical_moment_transfer.py](verify_critical_moment_transfer.py) 做以下检查：

* 对多个素数核对剩余次数分组、(1) 的整数不等式和 (4)–(7) 的有限 Euler 前缀；解析数值比较采用区间算术，并与完整的上面证明区分。
* 独立重新枚举 \(K=\mathbb Q(\zeta_{37})\)、范数至 \(100000\) 的全部 13447 个理想，逐理想核对有限逆展开；这个实际截断可取 \(k=3\)，通用 \(p\) 下界则允许取 \(k=4\)。
* 逐理想核对 (13) 的两条逆系数卷积，包括本原逆系数在共轭素理想乘积上的值 2。验证修改项的完整范数分布，并计算实际的 \(H_F(\sqrt{100000})\)，保留中央权重 \(1/N_F\mathfrak b\)。

有限记录见 [critical_moment_transfer_checks.json](critical_moment_transfer_checks.json)。有限算例不代替全称证明，也不被登记为新增指数范围。完整 FLT 保持未完成，材料全部仅本地保存。
