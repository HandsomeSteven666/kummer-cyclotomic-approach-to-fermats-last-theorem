# 条带正对数质量、有限高度检测与规范单位的 Euler 因子

日期：2026-11-14。本页把[几何高斯矩输入](GEOMETRIC_HECKE_MOMENTS_AND_ORBIT_OBSTRUCTIONS.md)进一步改成实际函数的正对数积分。新零点计数归约及远端尾项控制均无条件；临界带中的算术质量上界仍未证明。另完整计算规范单位因子的 Euler 局部类型，排除由根数或中心值正性直接跳到零点消失的错误步骤。完整 FLT 未完成。

## 1. 定义实际函数的对数质量

沿用带重数 Hecke 因子族及概率权重 \(\nu_\chi\)，总原权重为
\(W\le7\)。令
\[
F_\chi(s)=L_K^{(p)}(s,\chi),\quad
a=\frac35,\quad b=4,\quad d=b-a=\frac{17}{5},\quad
u_\chi(s)=\log^+|F_\chi(s)|.
\]
所有因子均非平凡，故 \(F_\chi\) 为整函数。\(u_\chi\) 非负、连续、次调和，且在固定竖带上
\(u_\chi(x+iv)=O_{p,\chi}(\log(3+|v|))\)。

对 \(T\ge2\)，定义显式高度权重及其总质量
\[
\omega_T(v)=\exp\!\left[-\frac12(|v|-T-3)_+\right],
\qquad A_T=\int_{\mathbb R}\omega_T(v)\,dv=2T+10,
\]
\[
\boxed{\quad
\mathcal P_p(T)=\frac1{A_T}\sum_\chi\nu_\chi
\int_{\mathbb R}\omega_T(v)
\log^+|F_\chi(3/5+iv)|\,dv.
\quad}
\tag{1}
\]
它对实际、未截断的函数取值。对数在积分及字符平均之前，不用平方平均替代它。

## 2. 条带 Poisson 上界的完整证明

写 \(c=\pi/d\)。对 \(a<x<b\)，左、右边界的 Poisson 核分别为
\[
P_a(x,r)=\frac{\sin(c(x-a))}
{2d\{\cosh(cr)-\cos(c(x-a))\}},
\]
\[
P_b(x,r)=\frac{\sin(c(x-a))}
{2d\{\cosh(cr)+\cos(c(x-a))\}}.
\tag{2}
\]
两核均非负，积分分别为 \((b-x)/d,(x-a)/d\)。

这些公式由共形映射
\(z\mapsto\exp(i\pi(z-a)/d)\) 把条带送到上半平面，在上半平面 Poisson 核中分别代入正、负实轴得到。也可令
\(q=\tanh(cr/2)\) 直接积分，核的总质量化为
\(2\arctan\cot(\pi(x-a)/(2d))/\pi=(b-x)/d\)，另一个同理。

对具有上述增长的非负次调和函数 \(u\)，有
\[
u(x+it)\le
\int_{\mathbb R}P_a(x,t-v)u(a+iv)\,dv+
\int_{\mathbb R}P_b(x,t-v)u(b+iv)\,dv.
\tag{3}
\]
为避免隐藏无穷远边界项，令右边为 \(H\)。核的指数衰减保证积分收敛，\(H\) 是具有所需边界值的调和函数。在截断矩形上对 \(u-H\) 用最大值原理。水平边的 \(O_{p,\chi}(\log R)\) 上界可用
\[
C_{p,\chi}\log(3+R)
\frac{\cosh(\pi t/(2d))}{\cosh(\pi R/(2d))}
\cos\!\frac{\pi(x-(a+b)/2)}{2d}
\]
作调和屏障，其余两边非负。固定内点后令 \(R\to\infty\)，屏障趋零，得到 (3)。因此增长常数虽可依赖 \(p,\chi\)，并未留在 (3) 的核常数里。

右边界 Euler 界给 \(u_\chi(b+iv)\le2\mathcal R_p\)，其中
\(\mathcal R_p\ll\log p/\log\log p\) 已在[统一 ζ 估计](FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md)证明。

需要的核尾界也完全统一。若 \(|r|\ge1\)，则
\[
\cosh(cr)-\cos\theta
\ge\tfrac12 e^{c|r|}(1-e^{-c})^2.
\]
因为 \(c>1/2,\ d>3,\ e^{-c}<2/3\)，有
\[
P_a(x,r),P_b(x,r)\le3e^{-|r|/2}.
\tag{4}
\]
当 \(x=a\) 时按边界 Dirac 极限理解。

## 3. 无条件零点计数定理

令 \(\mathcal N_H(5/8,T)\) 为前页的加权零点数，按重数计。

**定理 1。** 对所有本页因子族，
\[
\boxed{\quad
\mathcal N_H(5/8,T)\ll
(T+1)\{1+\mathcal R_p+\mathcal P_p(T)\}.
\quad}
\tag{5}
\]
常数绝对。一般总权重 \(W\) 时，右边须乘 \(W\)。

证明沿用圆心 \(2+it\)、外半径 \(7/5\)、内半径 \(111/80\) 和
\(h=1/10\) 的 Jensen 覆盖；设 \(c_0=\log(112/111)\)。
每个实部至少 \(5/8\)、纵坐标与 \(t\) 相距不超过 \(h\) 的零点贡献至少 \(c_0\)。圆心 Euler 下界为
\(\log|F_\chi(2+it)|\ge-2\mathcal R_p\)。

现在对圆周上的 \(u_\chi\) 用 (3)，而不先取平方平均。
圆周的纵向位移不超过 \(7/5\)。对圆心
\(t\in[-T-h,T+h]\) 积分，若边界高度 \(|v|\le T+3\)，核总质量至多 1；若 \(|v|>T+3\)，所有距离至少为 \(3/2\)，由 (4) 积分得到
\[
\int_{-T-h}^{T+h}
P_a(x,t+v_0-v)\,dt\le6\omega_T(v)
\quad(|v_0|\le7/5).
\tag{6}
\]
每个目标零点被计入长度至少 \(2h\) 的圆心区间。因而逐因子有明确上界
\[
2hc_0 N_\chi(5/8,T)
\le6\int_{\mathbb R}\omega_T(v)u_\chi(a+iv)\,dv
+8(T+h)\mathcal R_p.
\tag{7}
\]
乘原权重 \(\lambda_\chi=W\nu_\chi\) 后求和，代入 (1) 得 (5)。证毕。

所以[条件立方检测定理](GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md#4-条件立方检测不再需要另设短零点检测器)可改用
\[
\boxed{\quad
\mathcal P_p(T)\ll p^\kappa(1+T)^B,\qquad
\kappa<3(1-\theta).
\quad}
\tag{8}
\]
原来的无零点边界、底域 Dirichlet 密度及 \(R^-\) 条件仍须保留。
例如 \(\theta\le7/8,\ A_D=7/3,\ \kappa=1/3,\ B=1\) 时，
\(T=p^{1/100}\) 仍给相对误差 \(O(p^{-1/50})\)。
**本页未证明 (8)**；新定理只把所缺输入准确改成实际正对数质量。

## 4. 未知输入只须检查有限高度

一般函数方程与凸性给统一粗界
\[
u_\chi(3/5+iv)\le Cp\log(p(3+|v|)).
\tag{9}
\]
给定固定 \(A>0\)，取
\[
H=4(A+2)\log(p(T+3)),\qquad V=T+3+H.
\tag{10}
\]
则由 (9) 与 \(\omega_T\) 的指数尾直接积分，
\[
\frac1{A_T}\sum_\chi\nu_\chi
\int_{|v|>V}\omega_T(v)u_\chi(3/5+iv)\,dv
\ll_A[p(T+1)]^{-A}.
\tag{11}
\]
具体地，令 \(|v|=V+r\)，提取
\(e^{-H/2}=[p(T+3)]^{-2(A+2)}\)，其余
\(\int_0^\infty e^{-r/2}\log(p(V+r+3))\,dr\)
至多为 \(O_A(\log(p(T+3)))\)，从而得 (11)。

因此 (8) 真正尚待证明的部分可以限制到
\[
|v|\le p^{1/100}+O_A(\log p).
\tag{12}
\]
这不是数值证明：在这些高度上仍需对所有 \(p\)、所有目标向量取得一致的算术质量上界。有限截断系数仍不能替代完整函数。

与前轮输入的关系也可准确说明。仍取 \(V\) 如 (10)，在
\([-V,V]\) 上 Gaussian 权重至少为 \(e^{-1}\)。逐字符用对数凹性后求和，得到
\[
\mathcal P_p(T)\le\frac{V}{A_T}
\left[1+\mathcal G_p(V)\right]
+O_A([p(T+1)]^{-A}).
\]
当 \(T=p^\tau,\tau>0\) 固定时，\(V/A_T\) 一致有界。因此前轮对全部相关高度成立的几何矩预算蕴含本页预算。
这里使用了扩大后的高度 \(V\)，不声称在原来单个高度 \(T+3/2\) 上有逐点的函数比较。

## 5. 窄峰模型：为什么正对数积分比平方平均更合适

取 \(\epsilon,\delta>0\)，定义在闭条带 \(a\le\Re s\le4\) 上无零无极点的函数
\[
f_{\epsilon,\delta}(s)=
\frac{s-a+\epsilon+\delta}{s-a+\epsilon}.
\]
其极点与零点都在条带左侧。右边界
\(|f(4+iv)|\le1+\delta/(4-a)\)，圆心处也有统一非零下界。
在左边界，
\[
\log^+|f(a+iv)|
=\frac12\log\frac{v^2+(\epsilon+\delta)^2}{v^2+\epsilon^2},
\]
\[
\int_{\mathbb R}\log^+|f(a+iv)|\,dv=\pi\delta.
\tag{13}
\]
最后一式可对 \(\epsilon+\delta\) 求导后积分，再用 \(\delta=0\) 固定常数。

但其 Gaussian 平方平均为
\[
M_f(U)=\sqrt\pi+
\frac{\pi(2\delta+\delta^2/\epsilon)}{U}
e^{\epsilon^2/U^2}\operatorname{erfc}(\epsilon/U).
\tag{14}
\]
这由 \(1/(v^2+\epsilon^2)\) 的 Gaussian 积分直接得到。
具体可将该倒数写成 \(\int_0^\infty e^{-y(v^2+\epsilon^2)}\,dy\)，用非负被积函数交换积分，再代换 \(r=\sqrt{y+U^{-2}}\)，得到
\(\int_{\mathbb R}e^{-v^2/U^2}(v^2+\epsilon^2)^{-1}\,dv
=\pi\epsilon^{-1}e^{\epsilon^2/U^2}\operatorname{erfc}(\epsilon/U)\)。
当 \(\delta=1/p,\epsilon=2^{-p}\)、\(U\) 固定时，
正对数总质量仅为 \(\pi/p\)，而
\(\log M_f(U)=p\log2-O(\log p)\)。
所以巨大但极窄的峰可以破坏平方平均，却不破坏正对数质量。

此模型只比较两种解析输入的强度：它不是整 Hecke 函数，没有本题的 Euler 乘积，不能当作数论反例。新定理避免为没有零点的这类峰支付不必要的平方平均成本。

## 6. 规范单位因子没有非负 Dirichlet 系数

上一轮已证明
\(U_p(s)=L_K(s,\chi_{u_2})=\zeta_{T_p}(s)/\zeta(s)\)，
\(|D_{T_p}|=p^{2p-3}\)，完成函数方程符号为 \(+1\)。
对 \(\ell\ne p\)，令 \(f=\operatorname{ord}_p(\ell)\)，
\(Z=\ell^{-s}\)。仿射群的循环分解给完整局部类型：
\[
U_{p,\ell}(s)=
\begin{cases}
(1-Z^f)^{-(p-1)/f},& f>1,\\
(1-Z)^{-(p-1)},& f=1,\ D_2(\ell)=0,\\
(1-Z)/(1-Z^p),& f=1,\ D_2(\ell)\ne0.
\end{cases}
\tag{15}
\]
证明：乘子非 1 的仿射变换共轭于纯乘法，有一个不动点和
\((p-1)/f\) 个 \(f\) 循环；非零平移是一个 \(p\) 循环；恒等元有
\(p\) 个不动点。先取次数 \(p\) 置换函数，再除去 \(\zeta\) 的局部因子，即得 (15)。
在 \(p\) 处，\(M_u/K\) 为非平凡全分歧 \(p\) 次局部扩张，故 \(T_p/\mathbb Q\) 也在此全分歧；两边 ζ 的局部因子相消，此商的 Euler 因子为 1。

第三种局部因子的 \(Z\) 系数为 \(-1\)。实际 \(p=37\)：

| \(\ell\) | 作用类型／实际符号 | 局部因子 |
| --- | --- | --- |
| 73 | \(f=2\) | \((1-Z^2)^{-18}\) |
| 149 | \(\xi=16,\ D_2=33\) | \((1-Z)/(1-Z^{37})\) |
| 21017 | \(\xi=2389,\ D_2=0\) | \((1-Z)^{-36}\) |

因此，不能把 \(U_p\) 当作具有非负 Dirichlet 系数的 ζ 函数来使用正性原理。前面另外构造的检测 Euler 商确有正系数；那是不同的亚纯函数，不能混用。

函数方程符号 \(+1\) 或单个中心值非负也不推出右半带无零点。例如
\(\{(s-\beta)(s-(1-\beta))\}^2\) 满足 \(H(s)=H(1-s)\)，中心值正，却在
\(\beta>1/2\) 有重零点。这个多项式同样只是逻辑控制模型，不是 \(L\) 函数。

本轮还核读 [Rodriguez Villegas–Yang 的原稿](https://people.math.wisc.edu/~tonghaiyang/center.pdf)：
第 2 节的 canonical 字符有非平凡 CM 型，在主理想上的值为
\(\pm\alpha^\Phi\)，定理 2.5 另有实底域类数一及分裂条件。
这不是本题有限阶、无穷远平凡的 \(\chi_{u_2}\)，不能直接把该中心值正性公式用于 (8) 的竖线增长估计。

## 7. 本轮交付与仍缺的算术

已证明实际正对数质量控制零点数、远端尾项可以有效删去，且原来的条件下降预算保留。
还完整定位规范单位因子的全部 Euler 类型，排除了几条不能成立的正性捷径。

尚缺的是 (12) 有限高度内的统一算术估计 (8)，特别是不可稀释的单位因子及目标轴因子。
这一步没有由核公式、根数、中心值正性或有限实验得到。一般奇不分歧部分、第一情形和有限阈值也仍未闭合。

程序：[verify_strip_logarithmic_detector.py](verify_strip_logarithmic_detector.py)；
记录：[strip_logarithmic_detector_checks.json](strip_logarithmic_detector_checks.json)。
有限核验检查 Poisson 核、解析比较模型、实际 Euler 类型及条件误差，不计算完整 Hecke 函数。
完整 FLT 保持未完成，材料全部仅本地保存。
