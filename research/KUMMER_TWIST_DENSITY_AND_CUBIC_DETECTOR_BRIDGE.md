# Kummer 扭曲密度与立方范围检测的解析桥梁

日期：2026-11-14。本页直接处理[单符号下降](SINGLE_REGULAR_SYMBOL_AND_HIGHER_MOMENTS.md)与[双正则矩下降](SPLIT_AUXILIARY_CUBIC_WINDOW_AND_TWO_MOMENTS.md)仍缺的有限范围检测。交付精确的多根式 Frobenius 投影、全部 Hecke 因子的导子控制，以及一条有明确未证输入的检测定理。核读 2026 年近期原稿后，没有将 Dirichlet 零点密度用于其未覆盖的 Kummer 扭曲，也没有从固定无零点半平面直接宣称完成 FLT。

## 1. 检测事件的精确投影

令 \(p\ge13\)、\(n=p-1\)、\(K=\mathbb Q(\zeta_p)\)、\(\Delta=\operatorname{Gal}(K/\mathbb Q)\)。取任意非零偶不分歧字符向量 \(v\in R^+\)。

选 \(t=2\) 或 3 条相互独立的 Kummer 线：

* 第一条为 \(v\)；
* \(t=2\) 时，第二条为已选定正则偶字符 \(k\) 的实际圆分单位线 \(u_k\)；
* \(t=3\) 时，第二、三条为固定正则字符 2、4 的圆分单位线 \(u_2,u_4\)。

Herbrand 把 \(v\) 的权重限制在不规则集，故它与这些正则线不同；正则线在 \(p\) 处非平凡，全部线独立。相应合成域 \(M/K\) 的群为 \(N\simeq\mathbb F_p^t\)，且 \(M/\mathbb Q\) 为 Galois。Schur–Zassenhaus 给
\[
G=N\rtimes\Delta.
\]
每条线都是 \(\Delta\) 特征线，故 \(\Delta\) 在 \(N\) 上按各坐标的非零标量作用。不要求任一作用字符忠实。

定义类函数
\[
f_t(x,d)=\mathbf1_{d=1}\prod_{i=1}^t\mathbf1_{x_i\ne0},
\qquad
\delta_t=\frac{n^{t-1}}{p^t}.
\tag{1}
\]
它的有理素数事件是：完全分裂于 \(K\)，并且在目标根式及选定正则单位上全部符号非零。其群平均是 \(\delta_t\)。

令 \(\chi_{\mathbf a}:N\to\mu_p\) 为坐标字符。对非空 \(S\subseteq\{1,\ldots,t\}\)，置
\[
\mathcal R_S=\frac1{n^{|S|}}
\sum_{\substack{a_i\in\mathbb F_p^\times\ (i\in S)\\a_i=0\ (i\notin S)}}
\operatorname{Ind}_N^G\chi_{\mathbf a},
\qquad
\mathcal R_\varnothing=\operatorname{Reg}_\Delta.
\]
这是有理加权的字符组合，不必是一个实际表示。每组加权次数均为 \(n\)。

**命题 1。** 有精确恒等式
\[
\boxed{f_t=\delta_t\sum_{S\subseteq\{1,\ldots,t\}}(-1)^{|S|}\mathcal R_S.}
\tag{2}
\]

证明：在 \(d\ne1\) 时，两侧均为零，因为 \(N\) 正规，所有诱导迹都为零。在 \(d=1\) 时，令
\[
s(x)=\sum_{a\ne0}\zeta_p^{ax}
=\begin{cases}n,&x=0,\\-1,&x\ne0.\end{cases}
\]
改变每个非零系数 \(a_i\) 的标量不改变其遍历集，所以
\[
\mathcal R_S(x,1)=n^{1-|S|}\prod_{i\in S}s(x_i).
\]
代入 (2)，右边为 \(\delta_t n\prod_i(1-s(x_i)/n)\)，恰为所需指示函数。证毕。这个平均保留所有必要的作用核扭曲，不把非忠实字符误当忠实字符。

## 2. 所有非线性因子的解析导子

每个 \(\chi_{\mathbf a}\) 由类域论给出 \(K\) 上非平凡有限阶 Hecke 字符，Artin 归纳恒等式将 \(\operatorname{Ind}_N^G\chi_{\mathbf a}\) 的 \(L\) 函数识别为 \(L_K(s,\chi_{\mathbf a})\)，次数为 \(n\)。这些函数全纯，无需 Artin 全纯猜想。不定义分数幂的新 \(L\) 函数；下面只使用其对数导数的有理线性组合。

对正则偶字符 \(k\)，[圆分单位局部对数](AUXILIARY_CHARACTER_COVERAGE.md)给其局部类一个代表 \(\alpha=1+c\lambda^k+\cdots\)，\(c\ne0\bmod\lambda\)。令 \(\beta^p=\alpha,\ z=\beta-1\)。在相对次数 \(p\) 的局部域 \(E\) 中，\(v_E(z)=k,\ v_E(\lambda)=p\)。选 \(r,m\in\mathbb Z\) 使 \(kr+pm=1\)，则 \(\pi=z^r\lambda^m\) 为均匀元。非平凡相对自同构满足
\[
v_E(\sigma z-z)=p,\qquad
v_E(\sigma\pi/\pi-1)=p-k.
\]
最后一步使用 \(r\not\equiv0\bmod p\)。所以唯一相对分歧跃迁为 \(p-k\)，Hecke 导子为 \(\lambda^{p-k+1}\)。

目标不分歧线在 \(\lambda\) 处完全分裂，因为 \((\lambda)\) 为主。因此与它相乘不改变任何正则单位字符的局部导子。两条固定正则线 2、4 的导子分别为 \(\lambda^{p-1},\lambda^{p-3}\)，不同导子阶不会相互抵消。所有 \(\chi_{\mathbf a}\) 仅在 \(p\) 上可能分歧，且
\[
q(\operatorname{Ind}_N^G\chi_{\mathbf a})
=D_K\,N_{K/\mathbb Q}\mathfrak f(\chi_{\mathbf a})
\le p^{\,2p-3}.
\tag{3}
\]
没有正则坐标时导子为 \(p^{p-2}\)；含字符 4 但不含字符 2 时为 \(p^{2p-5}\)；含字符 2 时为 \(p^{2p-3}\)。次数均为 \(p-1\)，无穷远有相同的复数域 Gamma 型。

相对次数为 \(d\) 的任一合成域中，全部相对字符的导子都至多为 \(\lambda^{p-1}\)。导子—判别式公式给相对判别式范数至多 \(p^{(d-1)(p-1)}\)，所以其根判别式严格小于 \(p^2\)。加入任意多条不分歧线也保持此界。

由通常的 Hecke 函数方程及零点计数，以下加权因子族在高度 \(T\) 的总零点数为 \(O_t(pT\log(pT))\)。这里的次数、导子依赖已明确控制，而不是把变化数域当成固定域。

## 3. 精确的素数和与真正缺失的密度估计

固定 \(0\le w\in C_c^\infty((1/2,1))\)、\(w\ne0\)，令 \(W(s)=\int w(u)u^{s-1}\,du\)。对表示或 Hecke 因子，用 \(\Psi^w(Y)\) 表示其 \(-L'/L\) 系数的平滑素数幂和。命题 1 对每个 Frobenius 的每次幂都成立，所以
\[
\Pi_t(Y)=\delta_t\left[
\Psi_K^w(Y)+
\sum_{\varnothing\ne S} \frac{(-1)^{|S|}}{n^{|S|}}
\sum_{\mathbf a:S}\Psi_{\chi_{\mathbf a}}^w(Y)\right].
\tag{4}
\]
\(\Pi_t\) 的每个未分歧素数幂系数都是 \(0\) 或 1，故非负。\(p\) 上的 Euler 项可统一删去；事实上它们在 (4) 中相消：\(\zeta_K\) 与目标单线的局部因子相同，含正则线的因子都在这里分歧。

若 \(\mathcal A_t(Y)\) 只保留一次有理素数，则
\[
0\le\Pi_t(Y)-\mathcal A_t(Y)
\ll_w\sqrt Y\log^2Y.
\tag{5}
\]
这是对实际有理素数的界；不额外乘整个数域次数。

定义按重数计的加权零点族
\[
\mathscr N_p(\sigma,T)
=N_{\zeta_K}(\sigma,T)
+\sum_{\varnothing\ne S}\frac1{n^{|S|}}
 \sum_{\mathbf a:S}N_{\chi_{\mathbf a}}(\sigma,T).
\tag{6}
\]
\(N_{\zeta_K}\) 是模 \(p\) 的全部原始诱导 Dirichlet 因子的零点和；其余是真正的 Kummer–Hecke 因子。

将所缺输入明确命名为假设 \(\mathrm{ZD}(A)\)：
\[
\boxed{\ 
\mathscr N_p(\sigma,T)
\ll_\epsilon (pT)^{A(1-\sigma)+\epsilon}
\quad (1/2<\sigma<1,\ T\ge2).\ }
\tag{7}
\]
常数须对变化的 \(p\)、目标向量 \(v\) 一致。这里不把 (7) 登记为已证明结果。

## 4. 条件检测定理与下降衔接

**定理 1（解析桥梁）。** 假定因子族 (6) 全部非平凡零点满足统一固定边界 \(\Re\rho\le\theta<1\)，并假定 \(\mathrm{ZD}(A)\)。若固定
\[
\max\{2,A\}<D\le3,\qquad Y=c p^D,\ c>0,
\]
则存在 \(\eta>0\)，使
\[
\mathcal A_t(Y)=\delta_t YW(1)
\bigl(1+O_{w,c}(p^{-\eta})\bigr)
\tag{8}
\]
对充分大的 \(p\) 成立，且对目标向量一致。

**证明。** 标准平滑显式公式用于 (4)。主项只有 \(\zeta_K\) 的简单极点，等于 \(\delta_t YW(1)\)。全部剩余零点和除以 \(\delta_t Y\) 后，被
\[
\sum_{\rho}^{\rm weighted}Y^{\Re\rho-1}|W(\rho)|
\]
控制；平凡项及左侧积分为 \(O_w(p\log p/Y)\)。

取固定小 \(\tau>0\) 使 \(A(1+\tau)<D\)、\(2(1+\tau)<D\)，截至 \(T=p^\tau\)。\(W\) 在竖带上任意幂衰减，结合第 2 节粗零点计数，使高处尾项有幂节省。取 \(1/2<\sigma_0<1-(1+\tau)/D\)，则 \(\Re\rho\le\sigma_0\) 的低处零点合计不超过
\[
O\bigl(p^{1+\tau-D(1-\sigma_0)}\log p\bigr)=o(1).
\]
对 \([\sigma_0,\theta]\) 作有限个固定长度分段。每段由 (7) 给
\[
p^{A(1+\tau)(1-\sigma_i)+\epsilon(1+\tau)
        -D(1-\sigma_{i+1})}.
\]
因 \(D-A(1+\tau)>0\)、\(\theta<1\)，先取段长、再取 \(\epsilon\) 充分小，全部指数均严格负。最后 (5) 除以 \(\delta_t Y\) 为
\(O_w(p/\sqrt Y\log^2Y)=o(1)\)，因为 \(D>2\)。证毕。

例如在参数 \(A=7/3,\ \theta\le0.87405851,\ D=3\) 下，可取 \(\tau=1/100,\sigma_0=3/5\)、段长不超过 \(1/2000,\epsilon=1/1000\)。直接指数比较给 (8) 的一个可用幂 \(\eta=1/20\)；这是条件估计的误差指数，不是已核验的有限起始阈值。

取 \(c=1/216\)，支持中的所有辅助素数均小于 \(p^3/216<1+p^3/108\)，所以它们进入已证的局部强制范围：

* \(t=2\) 接上单符号定理，仍核对其乘子或高阶矩谱条件；
* \(t=3\) 同时取得 \(D_2,D_4\ne0\)，无需不规则谱加法限制。

若另有 \(R^-=0\)，则这些素数全都满足局部奇部消失。若上述条件对每个非零偶不分歧字符向量一致成立，全部合格辅助处及其共轭在 \(R^+\) 上共同单射：否则稳定共同核含某个非零字符向量，与 (8) 的正检测矛盾。严格支撑下降遂排除第二情形。

因此 \(t=3\) 给一个不依赖谱稀疏性的**条件**第二情形定理。\(R^-=0\)、混合密度 (7)、充分大阈值以下的剩余指数及一般第一情形，均未由本页无条件解决。

## 5. 近期原稿能提供什么

实际核读的原始材料如下，均只引用其声明范围，不冒称重新核验了整篇证明或运行了相关 Lean 构建：

1. [Cureton–Thorner，版本 2](https://hexagonmath.org/2610.00200v2) 声明全部数域 Dedekind 及有限阶 Hecke 因子的固定边界 \(31/32\)。本文的桥梁定理以一般 \(\theta\) 写出，不依赖这一特定数值。
2. [Liu，版本 3 的 PDF，定理 1.1](https://hexagonmath.org/pdf/2610.00655v3) 声明通用边界 \(B_{\rm tw}\in(0.87405850,0.87405851)\)。PDF 为 147 页；[同版本页面](https://hexagonmath.org/2610.00655v3)摘要仍列较早的 \(B_{\rm ex}\approx0.8740728477\)，且说明形式化在进行中。本页数值采用实际 PDF 的定理，不混用页面摘要。其六次整多项式及该区间唯一实根另作精确复核；未据此声称整个解析定理已由本项目验证。
3. [Chen–Gupta–Li，2026 年 7 月版本，定理 1.2](https://arxiv.org/html/2507.08296v2#S1) 给模 \(q\) 的 **Dirichlet** 零点密度，统一指数可取 \(7/3\)。这覆盖 (6) 的第一项，未提供后面 Kummer–Hecke 平均的 (7)。这些 Hecke 因子作为有理 Artin 函数的次数为 \(p-1\)、导子最高达 \(p^{2p-3}\)，不是模 \(p\) 的次数一 Dirichlet 特征。

**仅用无零点边界的定量不足。** 若原来还需在 \(r=\dim R^-\) 个方向上强制 Frobenius 为零，则完全分裂事件密度为 \(\delta_t/p^r\)。相应合成域根判别式至多 \(p^2\)，归一化平滑显式公式的通常绝对误差可放宽写为 \(O(Y^\theta(\log(pY))^2)\)，包括下面仅比较幂指数的 GRH 对照。在 \(Y\asymp p^3\) 上，该误差比较能给出幂节省需要
\[
3(1-\theta)>r+1.
\tag{9}
\]
即使 \(r=0\)，这仍要求 \(\theta<2/3\)。\(31/32\) 的直接大小指数为 32；PDF 中 \(B_{\rm tw}\) 对应约 \(7.9401946944\)，都大于 3。即便用 GRH 的 \(\theta=1/2\)，这个对一般 \(r\ge1\) 的绝对误差处理也不足。这里只说明该误差推导不能完成检测，不证明所需素数不存在，也不排除更精细的带符号分析。

可用一个形式零点预算看到同一问题：把 Dirichlet 零点全部放在临界线上，而允许非线性因子在 \(\beta=437/500\) 附近有 \(m\asymp p^{189/500}\) 个零点。它不违反上述固定边界或粗的 \(O(p\log p)\) 计数，但在 \(Y=p^3\) 的绝对零点质量仍为常数量级。这个预算不是实际 \(L\) 函数，只说明已有两类上界在逻辑上没有推出 (7) 或所需的小误差。

## 6. 实质推进与未证输入

本页把“找小检测素数”转化为一个准确的多根式 Hecke 平均族，并证明密度指数 \(A<3\) 与任一统一固定无零点边界结合即可跨入当前代数窗口。投影保留正则单位条件、全部作用核、素数幂及 \(p\) 处因子，导子和数域次数也已明确控制。

[程序](verify_kummer_twist_density_bridge.py)与[证书](kummer_twist_density_bridge_checks.json)核对有限群投影、非忠实作用、素数幂角色、导子整数、最新数值边界的实根区间、条件证明的全部指数余量及形式零点预算；不宣称计算任何实际高次 Hecke 零点。近期来源的版本、页码与适用范围保存在证书中。

真正尚待证明的是 (7) 的非线性部分，以及非零 \(R^-\) 的一般处理。普通等差数列主项、正密度和无零点边界均未被用来替代这些输入。本页未新增无条件指数覆盖，完整 FLT 仍未完成，全部材料只在本地保存。
