# 正则奇字符的统一 Heisenberg 提升

日期：2026-11-14。本页转用始终正则的奇字符 \(\chi_{p-2}=\chi_{-1}\)。它在全局伪单位空间中为零，不必先核验局部开根。因此两种费马情形都提升到同一个、无需枚举扭曲的有理覆盖，次数从此前的 \(p^2\) 或 \(p^3\) 降至 \(p\)。证明独立给出几何连通性、无分歧性和有理下降；不使用已有完整 FLT。

这个覆盖是已有文献中的 Heisenberg 覆盖，不作为新曲线宣布。下面的推进是将它与本项目的全局伪单位消元、两种情形及显式下降数据接起来。**尚未确定其非尖点有理点，完整 FLT 仍未完成。**

## 1. 一条无需局部开根的全局消元

设 \(p\ge5\) 为素数，\(K=\mathbb Q(\zeta_p)\)，\(\Delta=\operatorname{Gal}(K/\mathbb Q)\)，\(\chi(a)=a\in\mathbb F_p^\times\)。记全局伪单位类空间
\[
\mathcal V=\{[\alpha]\in K^\times/K^{\times p}:
                   v_{\mathfrak q}(\alpha)\in p\mathbb Z
                   \text{ 对每个有限素理想 }\mathfrak q\}.
\]
这里没有将伪单位预设为处处不分歧。根理想映射给正合列
\[
0\longrightarrow O_K^\times/O_K^{\times p}
\longrightarrow\mathcal V\longrightarrow\operatorname{Cl}(K)[p]
\longrightarrow0.
\tag{1}
\]
CM 单位定理与 Kronecker 定理说明奇单位类只有 \(\mu_p\) 的字符 \(\chi_1\)。Herbrand 的必要方向及 \(B_2=1/6\) 给
\[
\operatorname{Cl}(K)[p]^{(p-2)}=0.
\]
因 \(p-2\ne1\bmod p-1\)，于是
\[
\boxed{\mathcal V^{(p-2)}=0.}
\tag{2}
\]
这是部分经典基础，不是完整费马证明的黑箱；同一消元已在[有理范数饱和](RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md#3-正则指标二排除一个全局分支)中用于另一目的。

## 2. 所有原始费马点的线性权重乘积都是 \(p\) 次方

令 \(\mathcal F_p:X^p+Y^p=Z^p\)。在非尖点开集上定义
\[
G_j=\frac{X-\zeta_p^jZ}{X-Z}\quad(1\le j\le p-1),\qquad
A=\prod_{j=1}^{p-1}G_j^j.
\tag{3}
\]
所有指数均为所写的整数，不是在函数层面任意约化模 \(p\)。

**定理 1（两种情形的统一开根）。** 对每个非尖点 \(P\in\mathcal F_p(\mathbb Q)\)，有 \(A(P)\in K^{\times p}\)。

证明：取本原整数代表 \((x,y,z)\)，三个坐标非零。先证明每个 \(G_j(P)\) 都是伪单位。对 \(\mathfrak q\nmid p\)，线性因子 \(x-\zeta^jz\) 两两互素，除了来自共同整数因子 \(x-z\) 的规范化赋值。原始本原性及
\(\prod_{j=0}^{p-1}(x-\zeta^jz)=-y^p\)
使每个非零赋值被 \(p\) 整除；\(x-z\) 在这些素处的赋值也被 \(p\) 整除。

在唯一的 \(\lambda=1-\zeta\) 素处，若 \(p\nmid y\)，则 \(x-z\not\equiv0\bmod p\)，各分子、分母都为单位。如果 \(p\mid y\)，设 \(r=v_p(y)\ge1\)；此时 \(p\nmid xz\)，LTE 给
\[
v_p(x-z)=pr-1,\quad
v_\lambda(x-\zeta^jz)=1,\quad
v_\lambda(G_j)=1-(p-1)(pr-1)=p(1-(p-1)r).
\tag{4}
\]
所以这里的赋值仍被 \(p\) 整除。论证覆盖第一情形和三个可能的第二情形位置，没有假设 \(G_j\) 是单位，也没有借用不成立的第一情形局部不分歧性。

设 \(g\) 为模 \(p\) 原根，\(q=\langle g^{-1}\rangle_p\in\{1,\ldots,p-1\}\)，并令
\[
d_j=\frac{\langle g^{-1}j\rangle_p-qj}{p},\qquad D=\prod_jG_j^{d_j}.
\]
因为 \(\sigma_gG_j=G_{gj}\)，精确地有
\[
\sigma_g A=D^pA^q.
\tag{5}
\]
因此 \([A(P)]\in\mathcal V^{(p-2)}\)，(2) 使它为零。证毕。

这一步消去了此前偶字符二覆盖中的第一情形单位扭曲，但没有声称任意其他覆盖的扭曲也消失。

## 3. 几何连通性：一个直接的非交换证明

在 \(K\) 上取光滑射影正规化
\[
\mathcal H_{p,K}:\quad X^p+Y^p=Z^p,\qquad W^p=A.
\tag{6}
\]
下面不用尖点子群完整秩定理证明其几何次数恰为 \(p\)。

置 \(u=X/Z,\ v=Y/Z\)，故 \(u^p+v^p=1\)，并定义
\[
f(u)=\prod_{i=1}^{p-1}(1-\zeta^iu)^i,\qquad
\Phi_p(u)=\frac{u^p-1}{u-1}.
\]
记 \(h=(p-1)/2\)，直接重标下标得到
\[
f(u)A(u)=R(u)^p,\qquad
R(u)=(-1)^h\frac{\Phi_p(u)}{(u-1)^h}.
\tag{7}
\]
设 \(F=\overline{\mathbb Q}(u,v)\)。它有两个交换的自同构
\[
s(u,v)=(\zeta u,v),\qquad t(u,v)=(u,\zeta v),
\]
且
\[
\frac{f(\zeta u)}{f(u)}
=\frac{(1-u)^p}{1-u^p}
=\left(\frac{1-u}{v}\right)^p.
\tag{8}
\]
如果 \(f=b^p\) 在 \(F\) 中成立，则对某些 \(a,c\in\mathbb F_p\)，
\[
s(b)=\zeta^a\frac{1-u}{v}b,\qquad t(b)=\zeta^c b.
\]
这使 \(ts(b)=\zeta^{-1}st(b)\)，与 \(s,t\) 交换矛盾。因此 \(f\)、也因 (7) 而 \(A\)，均不是几何函数域中的 \(p\) 次方，(6) 几何连通且次数为 \(p\)。

在 \(V^p=f\) 模型中，提升
\[
S(u,v,V)=\left(\zeta u,v,\frac{1-u}{v}V\right),\quad
T(u,v,V)=(u,\zeta v,V),\quad
Z_0(u,v,V)=(u,v,\zeta V)
\tag{9}
\]
各有阶 \(p\)，\(Z_0\) 为中心，且 \(ST=Z_0TS\)（按函数域自同构复合约定）。所以在 \(t_0=u^p\) 上的群为阶 \(p^3\) 的 Heisenberg 群；在费马曲线上只剩中心的循环 \(p\) 次覆盖。

每个 \(G_j\) 的除子为 \(p(B_j-B_0)\)，\(B_j=(\zeta^j:0:1)\)。故 \(\operatorname{div}(A)\) 全部被 \(p\) 整除，在特征零的光滑射影曲线上 (6) 处处无分歧。Riemann–Hurwitz 给
\[
\boxed{g(\mathcal H_p)=1+\frac{p^2(p-3)}2.}
\tag{10}
\]

## 4. 完整指定的有理模型及唯一有理提升

由 (5)，在 (6) 的函数域上定义
\[
\widetilde\sigma_g(\zeta)=\zeta^g,\quad
\widetilde\sigma_g(W)=D W^q,\quad
\widetilde\sigma_g(u)=u,\quad\widetilde\sigma_g(v)=v.
\tag{11}
\]
若 \(w=(1,2,\ldots,p-1)\) 为整数指数向量，\(\sigma w-qw=pd\)。迭代 \(n=p-1\) 次的指数望远镜恒等式给
\[
\widetilde\sigma_g^{\,n}(W)
=A^{-(q^n-1)/p}W^{q^n}=W.
\tag{12}
\]
它在 \(K\) 上已有阶 \(n\)，所以阶恰为 \(n\)。固定域定义一条 \(\mathbb Q\) 曲线 \(\mathcal H_p\) 及次数 \(p\) 的覆盖 \(\pi:\mathcal H_p\to\mathcal F_p\)。这就是这里使用的有理模型，而不只声称存在某个未指定的下降。

若需要只含有理系数的方程，可按以下有限操作构造。将每个
\(\widetilde\sigma_g^r(W)\) 用 \(W^p=A\) 约化到次数 \(1,\ldots,p-1\)，并置
\[
\Theta(W)=\sum_{r=0}^{p-2}\widetilde\sigma_g^r(W).
\]
因为 \(q\) 为原根，这 \(p-1\) 项分别占一个不同的正次数，故 \(\Theta\notin K(u,v)\)。于是 \(\Theta\) 生成固定域在 \(\mathbb Q(u,v)\) 上的 \(p\) 次扩张；精确模型为
\[
u^p+v^p=1,\qquad
\operatorname{Res}_W(W^p-A,\ T-\Theta(W))=0.
\tag{13}
\]
结式首一、次数 \(p\)，系数实际在 \(\mathbb Q(u)\)，取正规化即可。这里使用函数域，不能将一个尚有分母的仿射式在所有尖点直接代值。

作为实际有理系数输出，\(p=5,g=2,u=2\) 的 (13) 特化为
\[
T^5-310T^3-2945T^2-8990T-8804=0.
\tag{13a}
\]
程序由圆分域精确运算和 Newton 恒等式生成它，并独立代入有限域中的实际根复核；该多项式在 \(\mathbb Q\) 上不可约、五个根均为实数。这里 \(v^5=1-2^5=-31\) 没有有理根，因此并没有产生非尖点有理费马点。(13a) 是覆盖模型的特化核验。

令 \(\tau(W)=\zeta W\)。由 (11) 得
\[
\widetilde\sigma_g\tau\widetilde\sigma_g^{-1}=\tau^{gq^{-1}}
=\tau^{g^2}.
\tag{14}
\]
\(g^2\ne1\) 因 \(p\ge5\)。因此，在一个已分裂的 \(K\) 纤维上，有理 Galois 作用是斜率 \(g^2\) 的仿射变换，恰有一个不动点。

更直接地，取 \(r\in K\)、\(r^p=A(P)\)，则
\(\sigma_g(r)/(D(P)r^q)=\zeta^c\)。选择唯一的
\[
j=-c/(g-q)\pmod p
\]
就使根 \(r\zeta^j\) 满足下降等变式。由 (12)，它对整个 \(\Delta\) 等变。

**定理 2（无扭曲、两种情形、唯一提升）。** 每个非尖点 \(P\in\mathcal F_p(\mathbb Q)\) 都在同一个 \(\mathcal H_p(\mathbb Q)\) 中有且只有一个提升。证明结合定理 1 与上述纤维计算。它不要求任何不规则谱限制、Vandiver、GRH 或 Wendt 辅助素数。

## 5. 为什么这还不是费马证明

覆盖至少在三个有理尖点上有有理点。在 \(A_0=(0:1:1)\) 与 \(C_0=(-1:1:0)\)，\(A\) 的值或单位首项分别为 1；在 \(B_0=(1:0:1)\)，以 \(v\) 为参数，
\[
A\sim(-p)^{ph}\Lambda\,v^{-p^2h},\qquad
\Lambda=\prod_{j=1}^{p-1}(1-\zeta^j)^j.
\]
将 \(j,p-j\) 配对，利用 \(\sum_{j=1}^h j^2\equiv0\bmod p\)，可见 \(\Lambda\in K^{\times p}\)。故三个纤维都在 \(K\) 上分裂，再由 (14) 各给唯一有理点。

因为覆盖在这些点处 étale，每个完成域中都有邻近的非尖点局部点。特别在 \(C_0\) 附近可令 \(Z/Y=p^m\)，
\[
X/Y=-(1-p^{mp})^{1/p}\in\mathbb Q_p
\]
并让 \(m\) 任意大；对充分大的 \(m\)，这些点提升到 \(\mathcal H_p(\mathbb Q_p)\)。因此本覆盖没有单纯的“某处无点”矛盾。这里的局部点没有被当成全局点。

本轮得到的是一个对全部 \(p\ge5\)、两种情形同时有效的较小全局目标：
\[
\boxed{\mathcal H_p(\mathbb Q)\text{ 中没有投影为非尖点的点}.}
\tag{15}
\]
它与相应指数 FLT 的非尖点排除等价，而不是已经证明的结论。尚未得到 (15) 的统一高度下降或全局点集计算；更不能从覆盖次数降低推出有理点排除。对一般实理想下降状态，坐标不再有理，(5) 的全局单字符性也不自动成立，不能把定理 1 沿旧下降无条件反复使用。

## 6. 实际模型与文献核对

对 \(p=59\)，本覆盖次数为 **59**、亏格 **97,469**；此前最高正则偶字符覆盖的次数为 3,481、亏格 5,750,613。新的模型同时用于两种情形，无须第一情形扭曲表。对最高偶指标不规则的 \(p=16843\)，本构造也直接可用，不必退回三个字符二根式；这没有证明这些曲线的全局点集。

[Banerjee–Merel 的原稿，定理 1、命题 37 与 §4.6](https://arxiv.org/pdf/2210.04439)已经构造并下降 Heisenberg 覆盖。其半区间模型与 (3) 的关系完全显式：
\[
B(u)=\prod_{j=1}^h\left(\frac{u-\zeta^j}{u-\zeta^{-j}}\right)^j,\quad
C(u)=\frac{\prod_{j=1}^h(u-\zeta^{-j})}{(u-1)^h},
\qquad A=B\,C^p.
\tag{16}
\]
所以这里不是新覆盖，也没有把已有部分理论冒称为完整证明。正文的几何次数、群与有理下降另有直接证明。该文还证明指数 5 的 Heisenberg 曲线上存在非挠尖点除子，故不能把费马曲线的全部尖点挠性原样搬到覆盖上。

另核读 2026-09-01 的 [Kim–Li–Lüdtke，2609.01128v1，定理 1.1 与 §1](https://arxiv.org/html/2609.01128v1)。其显式结果聚焦 \(K=\mathbb Q(\zeta_8)\) 及唯一二上素处的固定 \(S\)，还分析多对数商中的额外局部点。它没有统一确定本页覆盖的有理点。若取原费马点的 \(t=(x/z)^p\)，则 \(t,1-t\) 在 \(p\) 外的赋值虽然被 \(p\) 整除，却未必为零；这不等于固定 \(S=\{p\}\) 的整性。因而该文的固定 \(S\) 公式不能直接消除这里随反例变化的素因子集合。

这个区别有一个对每个 \(\ell\ne p\) 都成立的局部模型：\(t=\ell^p\)，则 \(t\) 在 \(\mathbb Q_\ell\) 中为 \(p\) 次方，而 \(1-t\) 由通常 Hensel 引理也有 \(p\) 次根。但是 \(v_\ell(t)=p\ne0\)，所以它不是三点去掉直线在 \(\mathbb Z_\ell\) 上的整点。模 \(p\) 的 Kummer 消失没有消去整数赋值。本模型仅说明定义域差别，没有构造全局费马点。

## 7. 可复算材料与证明范围

[程序](verify_odd_regular_heisenberg_lift.py)、[证书](odd_regular_heisenberg_lift_checks.json)及[59 的完整指数数据模型](odd_regular_heisenberg_cover_59.json)核验整数指数作用、阶、奇投影、尖点首项、有限域中的两个模型与 Heisenberg 群关系，并在真实 \(p\) 进源点上检验三种第二情形位置的赋值。还生成有理结式模型的实际小指数特化。全称算术基础是 (1)、CM 单位定理、Herbrand 的必要方向；几何证明在第 3—4 节。没有使用已有完整 FLT，没有作 Lean 内核认证，没有新增连续指数范围。全部仅本地保存。
