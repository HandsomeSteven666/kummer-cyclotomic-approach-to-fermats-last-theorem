# 单直线高斯矩、零点计数与无需短截断的立方检测

日期：2026-11-14。本页直接处理前轮留下的短零点检测问题。证明一条无需短 Dirichlet 多项式的路线：单直线上的实际 Hecke 函数高斯平方平均，控制整个混合族的加权右半带零点数，继而给出条件检测定理。零点计数归约是无条件定理；所需的高斯矩增长估计仍未证明。没有把这个条件桥梁登记为完整 FLT。

## 1. 因子族与需要保留的权重

沿用[解析桥梁](KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md)的独立 Kummer 线，取 \(t=2\) 或 3。对每个非空坐标集 \(S\) 及其全部非零系数，记相应非平凡有限阶 Hecke 字符为 \(\chi\)，并保留重复出现的因子，赋权
\[
\lambda_\chi=(p-1)^{-|S|}.
\]
同一诱导函数可以重复出现；下文的权重是这一带重数族的权重。其总和恰为
\[
W=\sum_\chi\lambda_\chi=2^t-1\le7,\qquad
\nu_\chi=\lambda_\chi/W.
\tag{1}
\]
**本族不包含 \(\zeta_K\)**；该因子的 Dirichlet 零点总数仍单独处理。把它拆成 \(p-1\) 个 Dirichlet 因子后，总权重为 \(p-1\)，不能忘掉这个量。

设
\[
F_\chi(s)=L_K^{(p)}(s,\chi),
\]
上标表示删去 \(p\) 上的 Euler 因子。它是整函数，在任一固定竖带上具有至多依赖 \(p,\chi\) 的多项式高度增长。删去的 Euler 项仅在 \(\Re s=0\) 产生额外零点，因此右半临界带的零点和重数不变。

记 \(\mathcal R_p\) 为[前轮定理 1](FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md#1-统一上界不把数域次数藏进常数)的显式 \(R_p\)。其中已经证明
\[
\log\zeta_K^{(p)}(2)\le2\mathcal R_p,\qquad
\mathcal R_p\ll\frac{\log p}{\log\log p}.
\tag{2}
\]
于是对所有 \(\chi,t\)，Euler 乘积给
\[
|F_\chi(2+it)|
\ge\prod_{\mathfrak q\nmid p}(1+N\mathfrak q^{-2})^{-1}
\ge e^{-2\mathcal R_p}.
\tag{3}
\]

以下固定
\[
a=\frac35,\qquad \sigma_*=\frac58.
\]
在**实际、未截断的函数**上定义单直线高斯平均
\[
\mathcal M_p(U)=
\frac1U\sum_\chi\nu_\chi
\int_{\mathbb R}e^{-(v/U)^2}|F_\chi(a+iv)|^2\,dv
\quad(U\ge2).
\tag{4}
\]
不把 (4) 替换为有限多项式平均，也不预设它只有多项式增长。

## 2. 一个自包含的高斯条带插值

对固定 \(U\ge2\)，设
\[
G_\chi(s)=e^{s^2/(2U^2)}F_\chi(s),\qquad
I(x)=\sum_\chi\nu_\chi\int_{\mathbb R}|G_\chi(x+iv)|^2\,dv.
\]
Gaussian 因子保证在 \(a\le x\le4\) 上，函数及导数积分收敛，分部积分的边界为零。Cauchy–Riemann 方程给
\[
I'(x)=2\Re\sum_\chi\nu_\chi\int G_\chi'\overline{G_\chi}\,dv,
\qquad
I''(x)=4\sum_\chi\nu_\chi\int|G_\chi'|^2\,dv.
\]
由 Cauchy–Schwarz，
\[
I'(x)^2\le I(x)I''(x).
\tag{5}
\]
因此 \(\log I(x)\) 为凸函数，特别有
\[
I(x)\le\max\{I(a),I(4)\}\quad(a\le x\le4).
\tag{6}
\]
在右边界，\(|F_\chi(4+iv)|\le\zeta_K^{(p)}(4)\le e^{2\mathcal R_p}\)，故
\[
\frac{I(a)}U=e^{a^2/U^2}\mathcal M_p(U),\qquad
\frac{I(4)}U\le\sqrt\pi\,e^{16/U^2+4\mathcal R_p}.
\tag{7}
\]
所有插值常数都不依赖数域次数、导子、字符数或具体字符。

## 3. 无条件的高斯矩—加权零点数定理

记
\[
\mathcal N_H(\sigma_*,T)=
\sum_\chi\lambda_\chi
\#\{\rho:F_\chi(\rho)=0,\ \Re\rho\ge\sigma_*,
|\Im\rho|\le T\},
\]
按重数计。

**定理 1。** 存在绝对常数 \(C\)，对所有本页因子族、\(p\ge13,T\ge2\)，有
\[
\boxed{\quad
\mathcal N_H(5/8,T)\le
C(T+1)\left[
1+\mathcal R_p+
\log\bigl(1+\mathcal M_p(T+3/2)\bigr)
\right].
\quad}
\tag{8}
\]
这里的因子总权重 \(W\le7\) 已吸收到绝对常数；对一般总权重 \(W\) 的族，右边必须再乘 \(W\)。

证明选定以下固定圆盘参数：
\[
R=\frac75,\qquad r=\frac{111}{80},\qquad h=\frac1{10},
\qquad U=T+h+R=T+\frac32.
\tag{9}
\]
圆心为 \(2+it\)，外圆最左实部为 \(a\)。若
\(\Re\rho\ge5/8,\ |\Im\rho-t|\le h\)，则
\[
|\rho-(2+it)|^2
\le(2-5/8)^2+h^2<r^2<R^2.
\tag{10}
\]
Euler 乘积使圆心不为零点。Jensen 公式及 (3) 因而给出局部计数界
\[
\log(112/111)\,N_\chi(5/8;t,h)
\le\frac1{2\pi}\int_0^{2\pi}
\log^+|F_\chi(2+it+Re^{i\phi})|\,d\phi
+2\mathcal R_p.
\tag{11}
\]
外圆恰过零点时取半径极限；对数奇点可积，不影响不等式。

将 (11) 对 \(t\in[-T-h,T+h]\) 积分并按 \(\lambda_\chi\) 求和。每个目标零点被计入至少长度 \(2h\) 的圆心区间。由于
\(\log^+x\le\tfrac12\log(1+x^2)\)，对字符、圆心和圆周的共同概率测度用 Jensen 凹性，可用圆周平方平均的对数控制右边。

圆周实部均在 \([a,17/5]\)。其纵坐标平移后落在 \([-U,U]\)，该区间上 Gaussian 权重至少为 \(e^{-1}\)。由 (6)–(7)，圆周平方平均不超过
\[
C_0e^{16/U^2}
\left(\mathcal M_p(U)+\sqrt\pi\,e^{4\mathcal R_p}\right),
\tag{12}
\]
其中 \(C_0\) 绝对：高度区间的长度比
\(U/(T+h)\) 一致有界。将 (12) 代回 (11)，取对数并整理得 (8)。证毕。

**两个可直接使用的推论。**

1. 若 \(\mathcal M_p(U)\ll(pU)^B\)，其中 \(B\) 固定，则
   \(\mathcal N_H(5/8,T)\ll_B(T+1)\log(pT)\)。
2. 更宽容地，若对某些固定 \(\kappa\ge0,B\ge0\)，
\[
\log(1+\mathcal M_p(U))\ll p^\kappa(1+U)^B,
\tag{13}
\]
则
\[
\mathcal N_H(5/8,T)\ll
(T+1)\left[\mathcal R_p+1+p^\kappa(T+1)^B\right].
\tag{14}
\]
本页**未证明**这两种矩估计。允许 (13) 的平方平均本身达到指数大小，不要求它有多项式上界。

## 4. 条件立方检测：不再需要另设短零点检测器

用 \(\mathcal A_t(Y)\) 表示完全分裂且目标及所选正则符号全部非零的平滑素数和，密度
\(\delta_t=(p-1)^{t-1}/p^t\)，平滑权重及其 Mellin 变换记作 \(w,W_w\)。

**定理 2（高斯矩检测桥梁）。** 假定：

* 所有相关非平凡 Hecke 及底域 Dirichlet 零点满足统一边界
  \(\Re\rho\le\theta<1\)；
* 底域 Dirichlet 因子满足统一密度
  \(N_D(\sigma,T)\ll_\epsilon(pT)^{A_D(1-\sigma)+\epsilon}\)，其中 \(A_D<3\)；
* 实际混合族满足 (13)，且
\[
\kappa<3(1-\theta).
\tag{15}
\]

则对固定 \(c>0,Y=cp^3\)，存在 \(\eta>0\)，使充分大的 \(p\) 上
\[
\mathcal A_t(Y)=
\delta_t YW_w(1)(1+O(p^{-\eta})).
\tag{16}
\]
常数和阈值需对目标向量一致。(13) 是未证输入；定理不要求把 Hecke 函数缩成某个短多项式，也不要求上一条桥梁中的完整 Hecke 密度假设。

证明取固定 \(\tau>0\)，使
\[
\tau<\frac18,\qquad A_D(1+\tau)<3,\qquad
\kappa+(B+1)\tau<3(1-\theta),
\tag{17}
\]
并截止于 \(T=p^\tau\)。平滑显式公式除以 \(\delta_tY\) 后：

* 实部至多 \(5/8\) 的全部零点，由已知粗计数
  \(O(pT\log(pT))\)，贡献
  \(O(p^{-1/8+\tau}\log p)\)。
* 其余 Hecke 零点用 (14)，贡献至多
\[
O\!\left(
p^{-3(1-\theta)+\tau}
\left[\mathcal R_p+1+p^{\kappa+B\tau}\right]
\right)=O(p^{-\eta_1}).
\tag{18}
\]
* 底域 Dirichlet 部分按实部作固定小步长分段，其密度指数
  \(A_D(1+\tau)<3\) 给幂节省，与前桥梁相同。
* 高度 \(>T\) 的尾项用 Mellin 变换任意阶衰减和粗零点计数控制；其余项为 \(O(p\log p/Y)\)。在后面取 \(c=1/216\)、且包含正则字符 2 时，[全部素数幂支撑](POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md#1-设置及全部素数幂的支撑)还把高次素数项压到
  \(O(Y^{-1/2}\log Y)\) 的相对误差。对一般固定 \(c\)，通用平方界也足以给出这里所需的幂节省。

于是得到 (16)。关键是 (8) 直接处理实际函数的零点，因此本证明不再额外假定短截断检测器存在。证毕。
实际上，矩输入只需在所选 \(U=p^\tau+3/2\) 上一致成立；(13) 对全部 \(U\) 的写法是方便的充分条件，并非这条检测结论的额外必要要求。

一个精确参数例子是
\[
\theta\le\frac78,\quad A_D=\frac73,\quad
\log(1+\mathcal M_p(U))\ll p^{1/3}(1+U).
\tag{19}
\]
取 \(\tau=1/100\)，则
\[
\begin{split}
\tfrac18-\tau&=\tfrac{23}{200},\\
3(1-\theta)-\tfrac13-2\tau&\ge\tfrac{13}{600}>\tfrac1{50},\\
(3-\tfrac73(1+\tau))(1-\theta)&\ge\tfrac{193}{2400}>\tfrac1{50}.
\end{split}
\tag{20}
\]
底域分段长度及密度损失各取 \(1/10000\)，Mellin 衰减取 300 阶，可保留 \(\eta=1/50\)。这个例子是条件预算，不是对实际 Hecke 平方平均的已证上界。

底域输入可采用 [Chen–Gupta–Li 原稿定理 1.2](https://arxiv.org/html/2507.08296v2#S1)所列的 Dirichlet \(7/3\) 密度；本轮再次核对其统一形式。没有把该定理用于混合 Hecke 因子。固定无零点边界在此仍明确列为输入，不在本页重证相关解析论文。

取 \(c=1/216\)，(16) 给出的辅助素数进入已证局部强制窗口。若另有 \(R^-=0\)，并对全部非零偶目标向量一致满足这些假设，则 \(t=3\) 同时检测目标、字符 2 和 4，接上既有严格支撑下降，条件地排除第二情形。这里没有消去一般 \(R^-\)，没有处理所有第一情形或有限起始阈值。

## 5. 已经解决什么，尚缺什么

本页给出无需多项式截断的无条件零点计数归约及完整条件检测证明。由此可选择直接证明 (13)，不必同时完成一个高次数 Hecke 函数的短近似式。前轮的有限逆展开仍可用于尝试矩估计，但不再是这个检测桥梁的逻辑前提。

所缺的是实际族在 \(\Re s=3/5\) 上的 (13)，例如 (19) 的
\(\log(1+\mathcal M)\ll p^{1/3}(1+U)\)。目前一般导子规模只给粗糙的对数矩成本 \(O(p\log(pU))\)，未达到该预算。此处比较的是可用上界，不是实际矩必然那么大的下界。
具体地，通常函数方程与凸性给
\(|F_\chi(3/5+iv)|\le\exp(Cp\log(p(3+|v|)))\)；
乘 Gaussian 后积分，出现的 Gamma 矩再由 Stirling 控制，
仍只得 \(\log(1+\mathcal M_p(U))=O(p\log(pU))\)。
这里没有从一个较弱的已知上界反推更强的矩估计。

计算记录：[gaussian_moment_detector_checks.json](gaussian_moment_detector_checks.json)；
复核程序：[verify_gaussian_moment_detector.py](verify_gaussian_moment_detector.py)。
程序只检查解析多项式模型中的 Jensen／Gaussian 公式、准确族权重及条件指数预算，不计算实际 Hecke 零点或平方平均。完整 FLT 保持未完成，全部材料仅本地保存。
