# 实 Kummer 族的根数与完整函数中心化

日期：2026-11-15。本页把[有限相关核](DENSE_UNIT_TRACE_GRAM_AND_COMMON_FROBENIUS.md)推进到实际解析延拓的 Hecke 函数。证明全部实根式检测因子的根数为 +1，同一稠密支撑内导子一致；由此共同均值和波动各自满足同一函数方程。再给完整平滑展开及理想能量归约，保留变化次数的一切导子代价。尚未给能量上界，不构成完整 FLT。

## 1. 实结构与根数

设 \(p\) 为奇素数，\(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，\(n=p-1=2h\)。取由实数代表的、Galois 稳定的有限 Kummer 空间 \(V\subset K^\times/K^{\times p}\)。令
\[
M=K(V^{1/p}),\qquad N=\operatorname{Gal}(M/K).
\]
复共轭 \(c\) 可由每个实代表的实 \(p\) 次根延拓，阶为 2。在 \(N\) 上
\[
cnc^{-1}=-n. \tag{1}
\]
事实上，对 \(r\in V\) 的实代表选实根 \(\alpha\)，若 \(n(\alpha)=\zeta_p^a\alpha\)，共轭后的值是 \(\zeta_p^{-a}\alpha\)。

对任意非平凡 \(\chi:N\to\mu_p\)，类域论给 \(K\) 的有限阶 Hecke 特征，仍记为 \(\chi\)。由 (1)，
\[
\chi^c=\chi^{-1},\qquad
\chi|_{\operatorname{im}(C_F\longrightarrow C_K)}=1. \tag{2}
\]
第二式的证明不需要把 \(C_F\to C_K\) 视作单射：像中的元素被 \(c\) 固定，其 \(\chi\) 值同时等于自身及其逆。值的阶整除奇数 \(p\)，所以必须为 1。

使用的标准部分定理为 Fröhlich–Queyrut 根数定理的二次扩张形式：若 \(E/k\) 二次，有限阶 Hecke 特征 \(\psi\) 在 \(C_k\) 的像上平凡，则全局根数为 \(+1\)。作者自己的[1974 年说明](https://www.numdam.org/item/10.24033/msmf.140.pdf)印刷页 135 明确陈述此形式；印刷页 133 另陈述实数上可实现的 Artin 表示形式。本页引用这项部分定理，不声称重新证明其局部互反律，也不使用任何完整 FLT 证明。

将此定理用于 (2)，得到
\[
W(\chi)=+1. \tag{3}
\]
另一方面，对共轭理想重新编号给
\[
L_K(s,\chi^{-1})=L_K(s,\chi) \quad(\Re s>1),
\]
并由解析延拓对所有 \(s\) 成立。故若
\[
q_\chi=|D_K|\,N_{K/\mathbb Q}\mathfrak f_\chi,\quad
\Gamma_{\mathbb C}(s)=2(2\pi)^{-s}\Gamma(s),\quad
\Lambda_\chi(s)=q_\chi^{s/2}\Gamma_{\mathbb C}(s)^h L_K(s,\chi),
\]
则
\[
\boxed{\ \Lambda_\chi(s)=\Lambda_\chi(1-s).\ } \tag{4}
\]
这里 \(\chi\ne1\)，所以完成函数为整函数。有限阶特征的复无穷型平凡。

**实结构的独立核对。** 在本项目的特征线分解中，取
\(G=N\rtimes\Delta,\ \Delta\simeq\mathbb F_p^\times\)；
\(c=-1\in\Delta\)，全部 Artin 作用权为奇数 \(1-k\)。
在 \(\rho=\operatorname{Ind}_N^G\chi\) 的基 \(e_\delta\) 上，
\[
\rho(n)e_\delta=\chi(\delta^{-1}n\delta)e_\delta,\qquad
\rho(d)e_\delta=e_{d\delta}.
\]
定义反线性算子
\[
J\left(\sum z_\delta e_\delta\right)
=\sum\overline{z_\delta}e_{c\delta}.
\]
由 (1)，\(J^2=1\) 且 \(J\rho(g)=\rho(g)J\)。因此 \(\rho\) 可在实数上实现：每对 \(\delta,c\delta\) 的固定实基可取
\(e_\delta+e_{c\delta}\) 和 \(i(e_\delta-e_{c\delta})\)。
这比“角色值为实数”强，排除了四元数型表示的误用。
这里的半直积分解可由互素阶补群定理取得，并将补群共轭使其包含 \(c\)；根数主证明 (2) 不依赖选择补群。

本节适用于实根式 \(R^+\) 和实圆分单位，不能据此给一般奇根式 \(R^-\) 的特征指定根数。根数 \(+1\) 本身不给无零点区域或中心值非零性。

## 2. 同支撑导子一致与解析中心化

取[单位块检测](UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md)的三块
\[
0=\langle v\rangle,\qquad A=\langle u_2,u_4\rangle,\qquad
B=\langle u_6,u_8\rangle.
\]
其中 \(v\) 是非零处处不分歧实根式目标，\(u_k\) 为已证正则单位线。对每个非空支撑
\[
S\in\{0,A,B,0A,0B,AB,0AB\},
\]
令每个活跃单坐标的系数都在 \(\mathbb F_p^\times\) 内独立均匀取值。这正是原投影各组的稠密部分。设单坐标数为 \(d=d_S\le5\)，其字符集合为 \(\mathcal X_S\)，大小为 \(n^d\)。

目标在 \(\lambda=1-\zeta_p\) 处平凡；正则单位 \(u_k\) 的导子为 \(\lambda^{p-k+1}\)。各深度不同，所以活跃坐标的最小 \(k\) 决定导子，不因非零系数变化而抵消。于是同一 \(S\) 内有完全相同的 \(q_S\)：

| 支撑 | \(d_S\) | \(q_S\) |
| --- | --- | --- |
| \(0\) | 1 | \(p^{p-2}\) |
| \(A,B\) | 2,2 | \(p^{2p-3},p^{2p-7}\) |
| \(0A,0B\) | 3,3 | \(p^{2p-3},p^{2p-7}\) |
| \(AB,0AB\) | 4,5 | \(p^{2p-3},p^{2p-3}\) |

局部导子的证明及全局判别式因子见[导子计算](KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md)。由正则线独立于目标，每个字符都非平凡。以下所有平均先在原始 \(n^d\) 个字符上作，允许 Galois 共轭产生重复函数；归并轨道后按重数赋权，结论不变。

定义实际解析函数
\[
A_S(s)=\mathbb E_{\chi\in\mathcal X_S}L_K(s,\chi),\qquad
F_\chi(s)=L_K(s,\chi)-A_S(s).
\tag{5}
\]
令 \(C_S(s)=q_S^{s/2}\Gamma_{\mathbb C}(s)^h\)。由 (4) 和导子一致，
\[
C_S(s)A_S(s)=C_S(1-s)A_S(1-s),\qquad
C_S(s)F_\chi(s)=C_S(1-s)F_\chi(1-s).
\tag{6}
\]
两侧完成函数均为整函数，且 \(\mathbb E F_\chi(s)=0\) 在全平面恒成立。这是完整函数的中心化，不限于 Dirichlet 级数的收敛半平面。

**归一化。** 含单位的稠密族在 \(p\) 处分歧，删除 \(p\) 的 Euler 因子不改变 \(L\)。纯目标族在 \(\lambda\) 处平凡，因此
\[
L_K^{(p)}(s,\chi)=(1-p^{-s})L_K(s,\chi).
\tag{7}
\]
它的完成函数在 (6) 中需多乘
\((1-p^{-s})/(1-p^{s-1})\)，不能直接沿用本原的函数方程。
在 \(\Re s=3/5\) 上，(7) 对正对数的逐点改动绝对值至多
\(-\log(1-p^{-3/5})\)。所以研究本原 \(L\) 的质量足以控制原目标族，误差统一有界。
同理，先前剥离的 \(\zeta_F^{(p)}(2s)\) 是共同乘因子，但商不再满足 (6) 的本原 Gamma 方程。本页在剥离之前操作。

## 3. 完整理想系数的精确中心化

先取含单位的稠密族。对与 \(p\) 互素的任意整理想 \(\mathfrak a\)，记其在所选 \(d\) 维扩张中的 Artin 向量为
\(X(\mathfrak a)\in\mathbb F_p^d\)。这一定义包含任意复合理想及任意剩余次数。
设
\[
b_p(z)=
\begin{cases}1&z=0,\\-1/n&z\ne0,\end{cases}\qquad
m_d(x)=\prod_{i=1}^d b_p(x_i).
\]
由逐坐标几何和，
\[
A_S(s)=\sum_{(\mathfrak a,p)=1}
\frac{m_d(X(\mathfrak a))}{N\mathfrak a^s},\qquad
F_\chi(s)=\sum_{(\mathfrak a,p)=1}
\frac{\chi(\mathfrak a)-m_d(X(\mathfrak a))}{N\mathfrak a^s}
\quad(\Re s>1).
\tag{8}
\]
纯目标族可在全部整理想上使用同式，约定 \(X(\lambda)=0\)；因目标在 \(\lambda\) 处完全分裂，此约定与实际 Artin 元一致。

特别地，全部 \(X(\mathfrak a)=0\) 的系数在波动中严格消失。这包括素数范数的项，不仅是从 \(F\) 扩张而来的平方范数理想。它们仍保留在共同函数 \(A_S\) 中。

**完整中心化核。** 在 \(\mathbb C^{\mathbb F_p^d}\) 中，令
\[
P=\bigotimes_{i=1}^d\left(I-\frac1p{\bf1}{\bf1}^*\right),
\qquad a_d=(p/n)^d,\qquad m=(m_d(x))_x.
\]
独立字符求和给未中心化核
\[
H(x,y)=\mathbb E_\chi\chi(x)\overline{\chi(y)}
=m_d(x-y)=a_dP(x,y).
\]
又 \(Pm=m\)，且
\(\|m\|^2=(1+1/n)^d=a_d\)。因此
\[
K_c=H-mm^*=a_dP-mm^*,\qquad
\boxed{\ K_c^2=a_d K_c,\quad \operatorname{rank}K_c=n^d-1.\ }
\tag{9}
\]
\(K_c\) 的原点行列为零。
对任意有限理想系数 \(c_{\mathfrak a}\)，令
\(C_x=\sum_{X(\mathfrak a)=x}c_{\mathfrak a}\)。由 (9)，
\[
\mathbb E_\chi\left|
\sum_{\mathfrak a}c_{\mathfrak a}
 \bigl(\chi(\mathfrak a)-m_d(X(\mathfrak a))\bigr)
\right|^2
=C^*K_c C
\le a_d\sum_{x\ne0}|C_x|^2.
\tag{10}
\]
这里 \(K_c\) 为实对称矩阵，故与使用 \(C^*K_cC\) 的复系数约定一致。
再由 Cauchy，右侧至多
\(a_d M_{\ne0}\sum_{X(\mathfrak a)\ne0}|c_{\mathfrak a}|^2\)，其中
\(M_{\ne0}=\max_{x\ne0}\#\{\mathfrak a:X(\mathfrak a)=x,\ c_{\mathfrak a}\ne0\}\)。
这个重复数必须保留，不能从字符数量推断它很小。
对 \(p\ge13,d\le5\)，\(a_d\le(13/12)^5\)。

此外，在任意实际复数 \(s\) 处有精确恒等式
\[
\mathbb E_\chi|L_K(s,\chi)|^2
=|A_S(s)|^2+\mathbb E_\chi|F_\chi(s)|^2.
\tag{11}
\]
式 (11) 只用 (5) 中有限平均的零均值，因而不需要交换发散级数。

## 4. 与次数相配的完整平滑函数方程

以下固定一个支撑，写 \(q=q_S\)。取
\[
G_h(z)=e^{hz^2},\quad
V_s(x)=\frac1{2\pi i}\int_{(c)}
\frac{G_h(z)}{z}\,
q^{z/2}\frac{\Gamma_{\mathbb C}(s+z)^h}
{\Gamma_{\mathbb C}(s)^h}x^{-z}\,dz,
\quad c>\max(1-\Re s,\Re s).
\tag{12}
\]
只在 \(s=3/5+it\) 及 \(1-s\) 使用它，故两条实部均正；可取 \(c=2\)。
记
\[
X_q(s)=q^{1/2-s}
\frac{\Gamma_{\mathbb C}(1-s)^h}{\Gamma_{\mathbb C}(s)^h}.
\]
则对每个实际字符有精确、完整的平滑展开
\[
L_K(s,\chi)
=\sum_{\mathfrak a}\frac{\chi(\mathfrak a)}{N\mathfrak a^s}
 V_s(N\mathfrak a)
+X_q(s)\sum_{\mathfrak a}
\frac{\chi(\mathfrak a)}{N\mathfrak a^{1-s}}
 V_{1-s}(N\mathfrak a).
\tag{13}
\]
求和域与 (8) 一致。注意两个和中的字符相同：原始对偶特征的和可经共轭理想重新编号化为此式。

**证明。** 先对
\[
I(s)=\frac1{2\pi i}\int_{(c)}
\frac{G_h(z)}z\,\frac{\Lambda_\chi(s+z)}
{q^{s/2}\Gamma_{\mathbb C}(s)^h}\,dz
\]
使用绝对收敛级数，取得 (13) 第一项。将直线移到 \(-c\)：完成函数整，只有 \(1/z\) 在 0 的留数 \(L_K(s,\chi)\)；Gaussian 衰减和固定 \(p\) 时标准竖直带增长界使水平端消失。令 \(z\mapsto-z\)，使用 \(G_h(-z)=G_h(z)\) 及 (4)，左直线积分等于
\(-X_q(s)\) 乘 (13) 第二个求和。因此
\(I(s)=L_K(s,\chi)-X_q(s)\) 乘该求和，得到 (13)。没有把 Gamma 极点当成额外留数，因为移动的是整个完成函数。证毕。

同一个 \(q\)、Gamma 型、根数与核 \(V_s\) 对整个族都适用，因此 (13) 对 \(A_S,F_\chi\) 分别成立，将系数替换为
\[
m_d(X(\mathfrak a)),\qquad
\chi(\mathfrak a)-m_d(X(\mathfrak a)).
\tag{14}
\]
这一步直接把有限中心化衔接到完整解析延拓。

**统一尾界及真实长度。** 对每个固定实数 \(A\ge1\)，存在只依赖 \(A\) 的常数 \(C_A\)，使
\[
|V_{\sigma+it}(x)|
\le C_A^h
\left(\frac{\sqrt q(1+|t|)^h}{x}\right)^A,
\qquad \sigma\in\{2/5,3/5\}.
\tag{15}
\]
证明如下。可把 (12) 的积分线移到任意正实部 \(A\)。由统一 Stirling 界，
\[
\left|\frac{\Gamma(\sigma+A+i(t+\tau))}
{\Gamma(\sigma+it)}\right|
\le B_A(1+|t|)^A(1+|\tau|)^{A+1/10}
e^{\pi|\tau|/2}.
\]
将其取 \(h\) 次方，并使用
\(|G_h(A+i\tau)|=e^{hA^2-h\tau^2}\)。
由于
\(-\tau^2+\pi|\tau|/2+(A+1/10)\log(1+|\tau|)
\le B'_A-\tau^2/2\)，剩余积分至多常数的 \(h\) 次方，得到 (15)。
取任意大的固定 \(A\) 可证明 (13) 两和绝对收敛。

所以自然平滑长度是
\[
\sqrt q(1+|t|)^h\exp(O_A(h)),
\tag{16}
\]
其中 A、B 稠密族在 \(t=0\) 的导子长度分别为
\(p^{p-3/2}\)、\(p^{p-7/2}\)。这远大于任何固定 \(p^D\)。
本页没有把完整和截成固定多项式长度。
选用 \(e^{hz^2}\) 是为了让这一粗尾界的额外常数为 \(\exp(O_A(h))\)；
若直接使用 \(e^{z^2}\) 并按上述方式估计 Gamma 比值，会出现
\(\exp(O(h^2))\) 的界，不能隐入与次数无关的常数。

## 5. 实际函数波动的完整理想能量界

按 (13) 的完整求和域定义
\[
C_x(s)=\sum_{X(\mathfrak a)=x}
 N\mathfrak a^{-s}V_s(N\mathfrak a),\qquad
D_x(s)=\sum_{X(\mathfrak a)=x}
 N\mathfrak a^{s-1}V_{1-s}(N\mathfrak a).
\]
这些和由 (15) 绝对收敛。先在有限截断中用 (10)，再取绝对收敛极限，得到
\[
\boxed{\quad
\mathbb E_\chi|F_\chi(s)|^2
\le2a_d\left\{
\sum_{x\ne0}|C_x(s)|^2+
|X_q(s)|^2\sum_{x\ne0}|D_x(s)|^2
\right\}.\quad}
\tag{17}
\]
这是实际解析延拓函数的无条件归约，右侧为完整导子尺度理想能量。它未假设一个不存在的短检测器；同一 Artin 类的所有长和相关仍在平方内。也可保留精确交叉核
\((C+X_qD)^*K_c(C+X_qD)\)，无需先用因子 2。

**保留边际消去的更强形式。** 定义正交投影
\[
\Pi=P-\frac{mm^*}{a_d},\qquad
\Pi^2=\Pi,\qquad K_c=a_d\Pi.
\]
于是有更精确的实际算术接口
\[
\mathbb E_\chi|F_\chi(s)|^2
=a_d\|\Pi(C(s)+X_q(s)D(s))\|^2
\le2a_d\{\|\Pi C(s)\|^2+|X_q(s)|^2\|\Pi D(s)\|^2\}.
\tag{17a}
\]
\(\Pi\) 消去每个缺少至少一个坐标的函数以及 \(m\) 的方向。
因此不必估计巨大的全体理想计数本身，可以保留全部坐标边际消去后，再估计残余分布。丢掉 \(\Pi\) 的 (17) 只是较粗的充分条件。
对 \(d=1\)，此投影在非零坐标上正是减去其平均：
\[
\|\Pi Z\|^2=\sum_{x\ne0}\left|Z_x-\frac1n\sum_{y\ne0}Z_y\right|^2.
\tag{17b}
\]
特别地，若纯目标线的作用权与 \(n\) 互素，Galois 作用在非零 Artin 类上传递；按范数求和的 \(C_x,D_x\) 在 \(x\ne0\) 上恒定。因此该族的全部实际函数相同，\(F_\chi\equiv0\)。此时困难完整地保留在 \(A_S\)，不能由波动估计获得免费的平均节省。

原点类在波动中完全消失，而共同项有
\[
A_S(s)=
\sum_x m_d(x)C_x(s)
+X_q(s)\sum_x m_d(x)D_x(s).
\tag{18}
\]
因此共同项和非零 Artin 能量都是明确的实际算术量。原点并未从原函数中凭空删除。

例如，原稿的实际数据 \(p=37,\ell=21017,\xi=2389\) 给
\((D_2,D_4)=(0,0)\)。36 个素理想的坐标全为零，A 族所有字符在它们上均取 1。其共同素数系数 36 留在 \(A_A\)，在每个 \(F_\chi\) 的系数中严格为零。本例的单素数范数说明 (17) 的消去比仅删除实子域扩张理想更广。

## 6. 接回原正对数质量，而不替换零点

令右侧 (17a) 的上界为 \(B_S(s)\)，也可用较粗的 (17)。由 (11) 及
\(\log^+z\le\frac12\log(1+z^2)\)，再对有限族使用凹性，
\[
\boxed{\quad
\mathbb E_\chi\log^+|L_K(s,\chi)|
\le\frac12\log\bigl(1+|A_S(s)|^2+B_S(s)\bigr).
\quad} \tag{19}
\]
这对实际函数逐点成立，随后可对原[正对数质量](STRIP_LOGARITHMIC_MASS_AND_UNIT_EULER_FACTORS.md)的正权核积分。必须保留逐高度的对数，或先用原稿的有效对数尾界限制有限高度；不能无条件把全实轴的重尾对数质量换成平方矩。

如能证明检测族的加权
\[
\sum_S\nu_S\int\omega_T(t)
\log\bigl(1+|A_S(3/5+it)|^2+B_S(3/5+it)\bigr)\,dt
\ll p^\kappa(1+T)^B,\quad 0<\kappa<3(1-\theta),
\tag{20}
\]
就得到原来所需的正对数输入；已由粗界控制的稀疏族及 (7) 只加对数级误差。先前零点计数始终作用于原 \(L_K(s,\chi)\)：
\(A_S,F_\chi\) 一般没有 Euler 乘积，其零点不能代入该计数定理。

本页证明 (17)—(19)，没有证明 (20)。(15) 仅保证收敛，取绝对值的粗界仍携带变化次数和巨大导子；根数 \(+1\)、投影范数有界都不能自动给 (20)。此外，通用奇部低成本湮灭关系和全部第一情形的闭合仍未解决。

## 7. 来源、核验及下一项实质问题

新增证明输入只有上述 Fröhlich–Queyrut 部分定理和标准有限阶 Hecke 函数方程、增长界；其适用条件已在第 1 节逐项证明。第 2 节局部导子沿用本项目已有证明，其余等式及能量归约在本页直接推导。

2026-11-15 重查 de Faveri 的 [arXiv:2610.04045](https://arxiv.org/abs/2610.04045)：版本记录仍只有 2026-10-02 的 v1。重新核读[正文](https://arxiv.org/html/2610.04045v1)的第 2.3 节所选 \(S,\mathfrak c,\mathcal E\) 及字符构造。定理 1.1 前的脚注明确固定包括阶、数域和 \(S\) 在内的构造数据，隐含常数允许依赖这些数据。固定参数依赖以及单位扭曲覆盖问题，均未提供本页 (20) 所需的变化 \(p\) 一致结论。没有把该文的完整大筛结论直接移用于本族。下一步应对 (18) 的共同均值和 (17a) 的完整边际消去长和建立实际估计，或证明能将它们转移到较短算术量的新恒等式。

[核验程序](verify_real_kummer_analytic_centering.py)及[证书](real_kummer_analytic_centering_checks.json)检查实结构的反线性对合、含偶作用权的反面控制、完整 Fourier 中心化投影、同支撑导子表，以及上述实际零 Artin 素数。整函数轮廓模型只核对 (13) 的留数方向，不作为实际 Hecke 函数值或零点证据。

本轮交付完整函数中心化及其精确能量接口；连续指数覆盖没有扩大，完整 FLT 未完成。全部材料只保存在本地。
