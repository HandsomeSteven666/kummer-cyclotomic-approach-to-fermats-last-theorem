# 保留二项式实现的范数覆盖与共同核扭曲

日期：2026-11-13。本页接续[状态乘积与杯积边界](STATE_PRODUCT_IDENTITY_AND_CUP_RADICAL_LIMIT.md)。已知的实范数公式不再只取杯积后果，而直接保留为一组曲线方程。得到精确的范数实现判据、共同核扭曲的有限参数化和显式超椭圆商；同时证明仅凭第二情形的深 \(p\) 进局部条件不能排除其中任何不分歧扭曲。没有确定这些曲线的全局点，也未完成 FLT。

## 1. 实范数是一条直线上的同时取值

令 \(p\ge7\)、\(K=\mathbb Q(\zeta_p)\)、\(F=K^+\)、\(h=(p-1)/2\)、\(H=\mathbb F_p^\times/\{\pm1\}\)。取代表 \(1,\ldots,h\)，固定锚点 \(a\in H\)。置
\[
t_i=(1-\zeta_p^i)(1-\zeta_p^{-i})=\kappa\eta_i^2,
\qquad q_i=t_i^{-1}.
\]
所有 \(q_i\) 两两不同。对 \(A,B\in F^\times\)、\(A+B\ne0\)，令
\[
r=A/B,\qquad \tau=\frac{AB}{(A+B)^2}=\frac{r}{(r+1)^2}.
\]
[既有实范数恒等式](SECOND_CASE_CONJUGATE_PRIME_DESCENT.md#1-一般状态的两类根式)给
\[
n_i=\frac{(A+B)^2}{t_i}-AB=(A+B)^2(q_i-\tau),
\qquad \frac{n_i}{n_a}=\frac{q_i-\tau}{q_a-\tau}.
\tag{1}
\]
因此所有范数必须来自**同一个参数 \(\tau\)**，不能逐下标任意选择代表元。

对不同的 \(i,j\)，直接消相位得
\[
\kappa(q_i-q_j)
=\frac{\eta_{j-i}\eta_{j+i}}{\eta_i^2\eta_j^2}
=:c_{ij}\in O_F^\times.
\tag{2}
\]
这些是实际实圆分单位，\(c_{ji}=-c_{ij}\)。对任意不同三下标，(1) 给精确的加法关系
\[
c_{jk}n_i+c_{ki}n_j+c_{ij}n_k=0.
\tag{3}
\]
式 (3) 早于取 Kummer 类、杯积或局部符号；后面保留它本身。

## 2. 范数类配置的精确实现判据

给定 \(\rho_a=1\)、\(\rho_i\in F^\times\)；它们表示期望的 \([n_i/n_a]\)。定义曲线的仿射开集
\[
\mathcal C_{\boldsymbol\rho}:\qquad
Y_i^p=\rho_i^{-1}\frac{q_i-\tau}{q_a-\tau},
\quad i\in H\setminus\{a\}.
\tag{4}
\]
排除 \(\tau=q_i\)。再保留一个平方根条件，定义
\[
\mathcal D_{\boldsymbol\rho}:\quad
\mathcal C_{\boldsymbol\rho},\qquad W^2=1-4\tau.
\tag{5}
\]

**定理 1。** 在 \(\tau\ne0,q_i\) 的开集上，以下两项等价：

1. 存在 \(A,B\in F^\times\)、\(A+B\ne0\)，使所有实范数比满足 \(n_i/n_a\in\rho_i F^{\times p}\)。
2. \(\mathcal D_{\boldsymbol\rho}\) 有相应的 \(F\)-点。

**证明。** 正向由 (1)，取 \(W=(A-B)/(A+B)\)。反向从点恢复
\[
r=\frac{1-2\tau+W}{2\tau},\qquad A=r,\ B=1.
\tag{6}
\]
条件 \(W^2=1-4\tau\) 给 \(\tau r^2+(2\tau-1)r+\tau=0\)，即 \(\tau=r/(r+1)^2\)。\(\tau\ne0\) 保证 \(r\ne0\)，而 \(r=-1\) 代入该二次式得到 1，故也不发生。再用 (1) 即得全部范数类。两个平方根选择交换 \(r\) 与 \(r^{-1}\)。证毕。

只满足 (3) 或 (4) 不够：若 \(1-4\tau\) 在 \(F\) 中不是平方，就不能恢复同一对 \(A,B\)。定理 1 只实现范数类，**不保证**一般下降状态的理想条件、奇根式条件或 \(A^p+B^p\) 的全局 \(p\) 次方条件。

## 3. 共同核将候选扭曲压缩为有限族

沿用[联合杯积定理](GENERAL_JOINT_CUP_RADICAL.md)的 \(Z\subset R^+\)。在其明确的各向同性条件下，任意一般状态有 \([n_i/n_a]\in Z\)。若 \(z=\dim Z\)，给每个类选择一个 \(F\) 代表，则一般状态落在至多
\[
p^{z(h-1)}
\tag{7}
\]
个 (5) 的扭曲之一。这里计数可有冗余。

**整数起点的更小族。** 令 \(b=[\beta_1]\) 为整数起点的不分歧类。由于 \(A,B\in\mathbb Q\)，
\[
e_i=(\sigma_i-1)b^+,\qquad [n_i/n_1]=2e_i.
\]
已知全部 \(e_i\in Z\)，故 \(b^+\bmod Z\) 被 \(\Delta\) 固定。不分歧偶根式只支持非平凡偶字符 \(J_p\)，没有平凡字符，因此
\[
b^+\in Z.
\tag{8}
\]
也可对全部 \(i\ne0\) 求和：\(\sum_i\sigma_i b^+=0\)，而 \(p-1=-1\bmod p\)，故 \(\sum_i e_i=b^+\)。

对每个 \(u\in Z\) 取代表 \(U\in F^\times\)，只需采用
\[
\rho_i(u)=\left(\frac{\sigma_iU}{U}\right)^2.
\tag{9}
\]
于是整数起点落在**至多 \(p^z\) 个显式曲线扭曲**之一。改变 \(U\) 的 \(p\) 次方代表只缩放各 \(Y_i\)，不改变覆盖的同构类。此结论没有把曲线点的存在与否预先决定；寻找这些点仍是全局算术问题。

整数起点还要求由 (6) 恢复的 \(r\in\mathbb Q\)，并保留本原整坐标及原始费马方程。一般 \(F\)-点只实现范数类，这些额外条件须在后续全局筛选中明确加入。

## 4. 几何连通性、分歧与亏格

所有以下断言都针对光滑射影正规化，并在代数闭包上计算，因而允许基域 \(F\) 不含 \(\mu_p\)。令 \(N=p^{h-1}\)。

**定理 2。** \(\mathcal C_{\boldsymbol\rho}\) 几何连通，对 \(\mathbb P^1_\tau\) 的次数为 \(N\)，只在 \(h\) 个 \(q_i\) 分歧，惯性阶均为 \(p\)，且
\[
g_C=1+\frac{p^{h-2}}2\big((h-2)p-h\big).
\tag{10}
\]
\(\mathcal D_{\boldsymbol\rho}\) 也几何连通，对 \(\mathbb P^1_r\) 的次数为 \(N\)，分歧点恰为 \(r=-\zeta_p^i\)、\(i\ne0\)，惯性阶为 \(p\)，且
\[
g_D=1+\frac{p^{h-2}}2\big((2h-2)p-2h\big).
\tag{11}
\]

**证明。** 函数 \((q_i-\tau)/(q_a-\tau)\) 的模 \(p\) 除子为 \([q_i]-[q_a]\)。在 \(i\ne a\) 的各点读取赋值即给单位矩阵，因此它们的几何 Kummer 类独立，次数为 \(N\)。每个 \(q_i\) 的赋值向量非零，局部代数闭剩余域上的单位都有 \(p\) 次根，所以惯性仅为一个 \(p\) 方向；无穷远没有赋值。Riemann–Hurwitz 给
\[
2g_C-2=N\left(-2+h(1-1/p)\right).
\]
平方根覆盖 \(W^2=1-4\tau\) 只在 \(1/4,\infty\) 分歧。两者都不是任何 \(q_i\)：在每个实嵌入下 \(t_i=4\sin^2(\pi i/p)<4\)，故 \(q_i>1/4\)。该二次扩张不可能包含于奇数次数 \(N\) 的 Kummer 扩张，故纤维积连通。\(\mathcal D\to\mathcal C\) 在这两个点的各 \(N\) 个原像分歧，给 \(g_D=2g_C-1+N\)。改用参数 \(r\) 时，\(\tau=q_i\) 的两个原像恰为 \(-\zeta_p^{\pm i}\)，即得全部断言。证毕。

几何连通和高亏格都不是无点证书；本文不以有限性代替全局点集的确定。

## 5. 任意一对范数给出显式超椭圆商

固定 \(i\ne a\)，只保留一个 \(Y=Y_i\)，令 \(\rho=\rho_i\)、\(u=\rho Y^p\)。从 (4) 消去 \(\tau\)，有
\[
\tau=\frac{q_i-uq_a}{1-u}.
\]
令 \(Z_0=(1-u)W\)，得到超椭圆曲线
\[
\boxed{\quad Z_0^2=(1-\rho Y^p)
\big((1-4q_i)-\rho(1-4q_a)Y^p\big).\quad}
\tag{12}
\]
这是精确的商映射。反向在 \(u\ne1,\tau\ne0,q_i\) 的开集恢复 \(\tau,W,r\)，所以对单个范数比保留了完整的实现条件。

因 \(\rho\ne0\)、\(1-4q_i,1-4q_a\ne0\)、\(q_i\ne q_a\)，右边的两个 \(p\) 次因子没有重根或公共根，次数为 \(2p\)。因此其光滑射影模型亏格为 \(p-1\)。全部范数的同时实现仍需 (5)；单个商曲线有点不保证其他范数也匹配。

## 6. 所有不分歧扭曲都通过深 p 进局部条件

下面保留原始的局部费马方程，结论不只针对 (12)。

**定理 3。** 若每个 \([\rho_i]\) 是不分歧偶根式，则 (5) 在 \(p\) 上的实局部域 \(F_\kappa\) 中有无限多个非尖点。还可使 \(r\in\mathbb Q_p\)，并同时满足
\[
r^p+1=z_0^p,\qquad v_p(z_0)=m
\tag{13}
\]
对任意整数 \(m\ge1\)。因而第二情形在 \(p\) 处的任意深度，不能区分或排除这些扭曲。

**证明。** \((\lambda)\) 是主素理想，所以它在任意不分歧阿贝尔扩张中分裂。不分歧 Kummer 类因此在 \(K_\lambda\) 中是 \(p\) 次方；取二次范数，降回 \(F_\kappa\) 仍可开根。故所有 \(\rho_i\) 在 \(F_\kappa\) 中是 \(p\) 次方。

任选 \(z_0\in p^m\mathbb Z_p^\times\)。对 \(f(X)=X^p-(z_0^p-1)\)，在 \(X=-1\) 有 \(v_p(f(-1))=pm>2=2v_p(f'(-1))\)，Hensel 给 \(r\in\mathbb Q_p\)，\(r^p+1=z_0^p\)。展开或 LTE 给
\[
v_p(r+1)=pm-1.
\]
对以 \(B=1,A=r\) 计算的范数，\(n_a\) 为 \(\lambda\) 单位，且由 (1)、(2)
\[
v_\lambda(n_i/n_a-1)
=2(p-1)(pm-1)-2>2(p-1),\qquad i\ne a.
\tag{14}
\]
在 1 处再次用严格 Hensel，所有 \(n_i/n_a\) 都是 \(K_\lambda\) 的 \(p\) 次方，亦可降回 \(F_\kappa\)。除以已可开根的 \(\rho_i\) 得各 \(Y_i\)，再取 \(\tau=r/(r+1)^2\)、\(W=(r-1)/(r+1)\) 即得 (5)。令 \(z_0\) 在上述无限集合中变化，\(r\ne0,-1,-\zeta_p^i\)，得到无限多个非尖点。证毕。

局部点没有被当成全局点；本定理只说明在这里继续增加 \(p\) 进精度不能排除不分歧扭曲。其他素数、全局点、理想支撑及辅助检测仍可提供信息。

## 7. 实际 59 的可复算曲线族

[上一轮独立证书](state_product_and_cup_radical_limit_checks.json)给 \(J_{59}=\{44\}\)、\(\dim R^+=\dim Z=1\)。取全局非零、局部可开根单位
\[
U=\prod_{a=1}^{29}\eta_a^{\,a^{-44}\bmod59}.
\]
其在 \((\ell,\xi)=(709,551)\) 的符号为 \(D_{44}=30\)。对 \(s=0,\ldots,58\)，所有可能的整数起点偶类为 \(s[U]\)，可采用较短的等价代表
\[
\rho_i(s)=U^{2s(i^{44}-1\bmod59)}.
\tag{15}
\]
这与 (9) 逐项只差全局 59 次方。取锚点 1、测试下标 2，将 (15) 代入 (12)，得到 **59 个明确的亏格 58 超椭圆模型**。因 \(\gcd(44,58)=2\)，\(2^{44}-1\ne0\bmod59\)；非零符号 30 证明这些 \(\rho_2(s)\) 确实遍历 59 个不同的 Kummer 类。这里计的是不同扭曲类，不声称模型两两非同构。

具体地，\(2^{44}-1\equiv35\bmod59\)，所以本族可直接写成
\[
Z_0^2=(1-U^{70s}Y^{59})
\big((1-4q_2)-U^{70s}(1-4q_1)Y^{59}\big),
\quad 0\le s\le58.
\tag{16}
\]
\(U^{70s}\) 在 709 处的符号为 \(35s\bmod59\)，逐个乘积计算与此公式一致。

配套机器材料保存 \(q_1,q_2\) 在 \(\mathbb Q[\zeta_{59}]/(\Phi_{59})\) 中的精确有理系数、\(U\) 的因子化表示、59 个参数及其独立乘积符号；未用小数近似定义系数。程序核查一般恒等式、平方根判据、分歧赋值矩阵、亏格、全部 59 个扭曲的非重复性，并逐位构造模 \(p^N\) 的 (13) 以验证局部深度。没有宣称求出了这些曲线的全局点。

本次有限检查包括 93 个实际圆分差恒等式、99 个实范数、513 个加法三角、七组几何模型和 15 次局部源方程逐位提升。局部 \(p\) 次根的全称存在性由定理 3 的严格 Hensel 不等式保证，未把有限精度的输出称为全局根。

本阶段将残余问题转成了保留加法实现信息的明确曲线族，并证明局部 \(p\) 进筛无法单独结束该步骤。尚需全局排除定理或可迭代的下降输入；一般第一情形未被本页处理，连续指数覆盖未变。

复算：`python research/verify_norm_pencil_covers.py`。
[程序](verify_norm_pencil_covers.py)、[核验证书](norm_pencil_cover_checks.json)、[59 的精确模型](norm_pencil_models_59.json)。仅本地保存，没有上传或提交。

<a id="selmer-of-the-product-curve"></a>

## 8. 加入费马乘积后的第一层 Selmer 群与第二层障碍

取 \(g=(p-1)/2,\ x_i=q_i,\ S=\{v\mid p\}\cup\{v\mid\infty\}\)。对一份规范实态，\(d=A^p+B^p\ne0\) 的全部有限赋值都是 \(p\) 的倍数。只需按 \(F^{\times p}\) 取 \(d\) 的代表，写 \(A^p+B^p=dC^p\)。这样的幂类组成有限群，由单位模 \(p\) 次方及 \(\mathrm{Cl}(F)[p]\) 控制。乘积恒等式把同一对坐标送到下列曲线的光滑射影模型：
\[
 B_d:\quad Y^p=(p/d)\prod_i(x_i-T),\qquad
 P=(AB/(A+B)^2,\ C/(A+B)).
\]
\(O\) 是无穷远处的唯一点，\(W_i=(x_i,0)\)。记 \(J_d=\operatorname{Jac}(B_d)\)，\(M=\{(b_i)\in\mathbf F_p^g:\sum b_i=0\}\)，\(R\) 为正文使用的处处不分歧实根式。奇数次幂类从 \(F\) 限制到 \(K\) 为单射。

**第一层。** 以 \(\delta(T,Y)=(T,\zeta_pY)\)、\(\lambda=1-\delta\) 定义 \(T_j=J_d[\lambda^j]\)。这些子群在 \(F\) 上稳定。通过 \(b\mapsto\sum b_i[W_i-O]\) 有 \(T_1=M\)，其点全部在 \(F\) 上有理。确实，\(\operatorname{div}(T-x_i)=p(W_i-O)\)，而 \(\operatorname{div}Y=\sum_i(W_i-O)\)。几何上底函数域中一个元素在加入 \(Y\) 后成为 \(p\) 次幂，当且仅当其类为定义乘积的倍数：若 \(h^p\) 在底域，则 \(\delta h/h\in\mu_p\)，从而 \(h\) 是底函数乘 \(Y\) 的某次幂。各分支赋值遂给出唯一的关系，即系数全相等。因 \(g\) 模 \(p\) 可逆，增广空间 \(M\) 正好给出其余 \(g-1\) 维。曲线在 \(g+1\) 点全分歧，亏格为 \((p-1)(g-1)/2\)。甲板变换之和通过亏格零的商，故 \(\lambda^{p-1}\) 与乘 \(p\) 相伴，\(\deg\lambda=p^{g-1}\)，这证明 \(M=T_1\)。

取对偶同源 \(\psi_j:(J_d/T_j)^\vee\to J_d\)，使用雅可比的主极化。第一层核是 \(M^D=\operatorname{Hom}(M,\mu_p)\)。点差 \([P-O]\) 的 Kummer 类 \(m\) 在 \(e_i-e_j\) 上给出 \([(T-x_i)/(T-x_j)]_P=[n_i/n_j]\)。这是同源 Weil 配对的函数求值公式：函数除子为 \(p(W_i-W_j)\)，在 \(O\) 的值为 1。[Schaefer，定理 2.3](https://wstein.org/misc/sagedays18_papers/schaefer-computing_a_Selmer_group_of_a_Jacobian_using_functions_on_the_curve.pdf#page=6)

实际上，\(\operatorname{Hom}(M,R)\) 整个包含在 \(\operatorname{Sel}_{\psi_1}(F)\) 中，其中 Selmer 条件取遍所有处。对 \(v\nmid p\)，可局部缩放 \(d\) 为单位。各 \(x_i\) 和差 \(x_i-x_j\) 均为当地单位，分支截面互不相交，且 \(p\) 可逆。该循环覆盖有光滑适当模型：在严格 Hensel 化后，有限分支局部方程为 \(z^p=t\)，在无穷远因 \((g,p)=1\) 归一化后亦如此，分支外是有限 étale 覆盖。故 \(J_d\) 在此良约化，素于剩余特征的同源之当地 Kummer 像恰为非分歧上同调，由约化及有限域上的 Lang 定理得到。\(R\) 的元素在此给非分歧类，在唯一野素处为零，在实处亦为零。这证明了包含关系。当 \(\dim R\ge2\) 时，取独立的 \(u,v\in R\)，把标签 \(i=1,\ldots,g\) 赋值为 \(iu+i^2v\)，再取差，就得到通过所有第一层局部条件、标签互异且不共线的类。此构造判定了雅可比第一层检验的能力，曲线上是否有对应的 \(F\)-点仍是附加问题。[良约化处的同源与非分歧性](https://www.jmilne.org/math/Books/ADTnot.pdf#page=81)

**有理起点的等变条件也能保留。** 在 \(d=1\) 时，曲线、\(T_1\) 与 \(\psi_1\) 都在 \(\mathbf Q\) 上定义。写 \(H=\operatorname{Gal}(F/\mathbf Q)\)。\(\operatorname{Hom}_H(M,R)\) 中每个数组都是有理第一层 Selmer 类的限制。事实上 \(|H|=g\) 与 \(p\) 互素，限制和余限制在全局上同调中识别不变量；在每一处的同源余核也以当地扩张次数相乘，故可把当地 Kummer 条件降回 \(\mathbf Q\)。若 \(H\) 在 \(R\) 上作用忠实，在每个非零特征空间各取一个非零向量并相加为 \(w\)，赋值为 \(\sigma_i w-\sigma_j w\)。其标签全异，因为稳定子是所用特征核的交。若至少用了两个特征，差的张成空间至少二维，由轨道的特征投影即得。因此即使要求原整数点的伽罗瓦对称性，第一层仍有明确的无根候选。

**各扭曲共用的第二层。** 下式在 \(K\) 上使用 \(G_{K,S}\)，故保留原圆分域类群信息。记 \(b_d(m)\) 为从
\[
 0\longrightarrow (T_2/T_1)^D\longrightarrow T_2^D
   \longrightarrow T_1^D\longrightarrow0
\]
得到的连接类，\(T_2/T_1\) 用 \(\lambda\) 识别为 \(M\)。对 \(z\in M\) 有
\[
 b_d(m)(z)=b_1(m)(z)+m(z)\smile h_d,\qquad
 \sigma(\sqrt[p]d)/\sqrt[p]d=\zeta_p^{h_d(\sigma)}.                 \tag{17}
\]
目标为 \(H^2(G_{K,S},\mu_p)\simeq\mathrm{Cl}(K)/p\)：野素为主理想，支撑在唯一有限处的 Brauer 类由整体互反为零。对实际点 \(b_d(m)=0\)，因为 \([P-O]\) 的 \(\psi_2\)-Kummer 类提升 \(m\)，且在 \(S\) 外非分歧。因此同一个 \(b_1(m)\) 必须在 \(\ker m\) 上消失，对其余输入必须由同一个 \(h_d\) 给出式 (17) 的抵消。[类群与限制分歧的杯积](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=2)

为验证符号，在 \(K(\sqrt[p]d)\) 上以 \(Y\mapsto\sqrt[p]d\,Y\) 将 \(B_d\) 识别为 \(B_1\)。传送到 \(T_2\) 的伽罗瓦作用变为 \(\delta^{-h_d(\sigma)}\sigma\)。因 \(\lambda^2=0\) 在 \(T_2\) 上成立，\(\delta^{-h}=1+h\lambda\)。若在 \(b\in T_2/T_1\) 上选择一个线性截面，原上三角作用的非对角项便增加 \(h_d(\sigma)b\)。对偶作用取负转置；对提升的 1-余循环取上边缘，连接类增量是 \(-h_d\smile m(z)=m(z)\smile h_d\)。这里系数群均被 \(p\) 杀，因为 \(2\le p-1\)。式 (17) 的消失只保证限制分歧上同调中的提升。对候选类还需满足野处条件并由曲线点实现。§9 证明每个可达实际态的第二层类在野处为零，并据此得到紧支撑的全局检验。原整数点可取 \(d=1\)；第一情形的实际边类在野处非零，第一层结论中对 \(R\) 的取值条件只用于第二情形。[两种情形及共同分母的算术检验](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#common-denominator-linear-part)

<a id="second-obstruction-equals-the-edge-sums"></a>

### 8.1 第二层连接类恰由共同分母方程的行和给出

以下固定 \(\zeta_p\) 识别系数扭，\(m\in H^1(G_{K,S},M^D)\)。记 \(U_i=m(e_i-\mathbf1/g)\)、\(C_{ik}=[x_i-x_k]\)（\(i\ne k\)）。在这一记号下有精确的消失判据
\[
 b_d(m)=0\quad\Longleftrightarrow\quad
 \sum_{i\ne k}(U_i-U_k)\smile C_{ik}
      =([d]-[p])\smile U_k\quad\text{对每个 } k .                 \tag{18}
\]
因此第二层限制分歧上同调的提升与[逐边方程的全部普适线性组合](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#common-denominator-linear-part)给出同一条件。式 (18) 检验普通连接类。实际点在野处的零局部化给出 §9.1 的紧支撑版本。

**证明。** 对 \(b=(b_i)\in M\)，选定总和为零的整数提升，取函数 \(f_b=\prod_i(T-x_i)^{b_i}\)。它在 \(O\) 等于 1。在 \(W_k\) 以 \(Y\) 为参数，\(T-x_k\) 的首项为 \(Y^p/(((-1)^gp/d)\prod_{i\ne k}(x_k-x_i))\)。共同支撑处用首个非零系数作 Kummer 求值：换参数只改变一个 \(p\) 次幂，亦可先在形式参数的 Laurent 级数域求值再专化其单位部分。故在 \(z=\sum_k z_k[W_k-O]\)、\(\sum_k z_k=0\bmod p\) 上，第一层同源的 Kummer 映射满足
\[
 \delta_{\psi_1,d}(z)(b)
 = [d/p]\sum_i z_i b_i+
          \sum_k\sum_{i\ne k} z_k(b_i-b_k)C_{ik}.                    \tag{19}
\]

说明为何 (19) 的坐标可直接与 \(m\) 收缩。设 \(q:J_d\to J_d/T_1\)。在 \(K\) 上，\(\bar\lambda=1-\delta^{-1}\) 经 \(q\) 诱导同构，取其对偶得同构 \(j:J_d\to(J_d/T_1)^\vee\)，满足 \(\psi_1j=\lambda\)。这是因为甲板变换保持主极化，Rosati 对合送 \(\delta\) 到 \(\delta^{-1}\)。故 \(j|_{T_1}:M\to M^D\) 把 \(\lambda\)-Kummer 类送到 \(\psi_1\)-Kummer 类。用式 (19) 可校准这个配对。在有理函数域 \(K(Z)\) 比较扭曲 \(d=Z\) 与 \(d=1\)。识别曲线的同构固定分支标签及对偶标签，因而保留 \(j|_{T_1}\)。由式 (17) 证明中的 \(1+h_Z\lambda\)，\(z\) 的 \(\lambda\)-Kummer 余循环增加 \(h_Z z\)。式 (19) 的增量在 \(b\) 上则是 \([Z]\sum_i z_i b_i\)。因 \([Z]\ne0\)，得到 \(j(z)(b)=\zeta_p^{\sum_i z_i b_i}\)（使用上面的函数求值约定）。点积在 \(M\) 上非退化，因为 \(g\) 模 \(p\) 可逆。

最后，对 \(z\in T_2/T_1\simeq M\) 选择一个 \(\lambda\)-原像，其伽罗瓦差就是 \(\delta_{\lambda,d}(z)\)。对偶短正合列的连接类在 \(z\) 上等于 \(m\smile\delta_{\lambda,d}(z)\)，配对为 \(M^D\times M\to\mu_p\)。这也可由上一段的负转置余循环公式直接得到。用点积将 (19) 改写成各个 \(b_i\) 的系数，再与 \((U_i)\) 收缩；\(z_k\) 的系数恰为
\[
 R_k=\sum_{i\ne k}(U_i-U_k)\smile C_{ik}
                    -([d]-[p])\smile U_k .
\]
因 \(C_{ik}=C_{ki}\) 且 \(\sum_kU_k=0\)，有 \(\sum_k R_k=0\)。若对所有 \(z\in M\) 均有 \(\sum z_kR_k=0\)，取 \(z=e_i-e_j\) 即知各 \(R_k\) 相等，再用 \(g\) 可逆得它们全为零。反向立即成立，证毕。

<a id="strict-local-divisibility-and-horizontal-differences"></a>

## 9. 平衡第二情形的局部整除性与全局二次标签

本节取 \(p\ge5\)。设 \(v=v_\kappa\) 是 \(F\) 的唯一野素赋值，\(v(\kappa)=1,\ v(p)=g\)。记 \(M_0\) 为当前规范实态的整数深度（下标用于区别于 §8 的标签空间 \(M\)）。整数起点有 \(M_0=g v_p(C_{\rm int})\)，开根后的深度为 \(2M_0-1\)，故每个可达态都有 \(M_0\ge g\)。令 \(D_P=[P-O]\)。[规范化、赋值与后继，式 (1)–(4)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

**定理。** 记 \(\mathcal J\) 为 \(J_d/F_v\) 的 Néron 模型，\(J^n\) 为模 \(\kappa^n\) 约化到单位元的点。对上述每个态，
\[
 D_P\in J^{\,2M_0-1}\subset p^{s}J^1,\qquad
 s=\left\lfloor(2M_0-2)/g\right\rfloor\ge1 .                          \tag{20}
\]
因此完整的 \(p^s\)-Kummer 类在野处为零。特别地，对 \(1\le j\le (p-1)s\)，实际的 \(\psi_j\)-Kummer 类在野处也为零。

**证明。** 在 \(F_v\) 将扭曲代表缩放成单位 \(d_0\)，相应取 \(A^p+B^p=d_0C^p\)。因 \(v(A)=v(B)=0,\ v(C)=M_0,\ v(A+B)=pM_0-g\)，坐标
\[
 W=1/Y=(A+B)/C,\qquad Z=Y^2/(\kappa T)=C^2/(\kappa AB)
\]
满足 \(v(Z)=2M_0-1,\ v(W)=g(2M_0-1)\)。曲线方程化为
\[
 W\prod_i(1-\kappa x_i ZW^2)=(-1)^g(d_0\kappa^g/p)Z^g.               \tag{21}
\]
系数皆整。在原点对 \(W\) 的偏导数为 1，故此图在原点附近对赋值环光滑。它在一般纤维上与 \(B_{d_0}\) 双有理，且 \(\operatorname{ord}_O(Y)=-g,\ \operatorname{ord}_O(T)=-p\)，所以 \(Z\) 是 \(O\) 的参数。一般纤维到雅可比的 Abel 映射在这个光滑邻域的整模型上由 Néron 映射性质延拓。两截面 \(P,O\) 模 \(\kappa^{2M_0-1}\) 相同，其差遂在所述 \(J^{2M_0-1}\) 中。[Néron 映射性质](https://public.websites.umich.edu/asnowden/teaching/2013/679/L09.html)

在单位元取形式坐标。不变微分的系数为整，沿径向逐次积分所得形式对数在次数 \(m\) 的系数属于 \(m^{-1}\mathcal O_{F_v}\)，一次项为恒等。对 \(n\ge1,\ m\ge2\) 有 \((m-1)n>g v_p(m)\)，因为 \(p-1=2g\)。故在 \((\kappa^n\mathcal O_{F_v})^{\dim J_d}\) 上高次部分把任意两点之差的赋值至少提高一，对数由逐次逼近给出到同一加法格的同构。乘 \(p\) 在该格上使深度增加 \(g\)，得到 (20)。又 \(T_j\subset J_d[p^s]\)，将 \([p^s]\) 经 \(J_d/T_j\) 分解后取对偶，即得关于 \(\psi_j\) 的断言。

**由同一对坐标取得的全局约束。** 记 \(\mathcal V_d\) 为乘 \(p\) 的 Selmer 群中野处局部化为零的子群在 \(H^1(F,M^D)\) 中的像，映射由 \([p]\) 经 \(\psi_1\) 的分解诱导。设 \(f(i)=m(D_P)([W_i-O])\) 为第一层类对尖点标签的值，\(W_0=O,\ W_{-i}=W_i\)。它在 \(i\ne0\) 上就是 §8.1 的中心化范数类 \(U_i\)，且 \(f(0)=0\)。均值为零及字符正交性给出唯一展开
\[
 f(i)=\sum_{\ell=1}^{g-1} i^{2\ell}u_\ell .
\]
若 \(r\) 是最大非零指标，则 \(\mathcal V_d\) 至少含 \(r\) 个独立的实际除子类的 Kummer 像，其中一个的标签恰为 \(i\mapsto i^2u_r\)。该结论适用于任一可达扭曲。

为证此事，在 \(A^p+B^p=dC^p\) 上交换 \(A,B\) 的对合记为 \(\iota\)；商映射 \(\pi\) 由 §8 的 \(T,Y\) 给出，因为 \(((A-B)/(A+B))^2=1-4T\)。选 \(2a=1\bmod p\)，取 \(\gamma(A:B:C)=(\zeta^a A:\zeta^{-a} B:C)\)，并在商雅可比上置
\[
 L=\pi_*\gamma_*\pi^*-[2].
\]
由 \(\iota\gamma\iota=\gamma^{-1}\)，此自同态在 \(F\) 上定义且对主极化自伴，又与 \(\delta\) 交换。记 \(D_i=[W_i-O]\)。在上方，\((-\zeta^i:1:0)\) 被 \(\gamma\) 送到标号 \(i+1\)，而 \(O\) 的拉回是标号 0 的点的两倍。因此
\[
 LD_i=D_{i+1}+D_{i-1}-2D_i-2D_1,\qquad
 (\mathcal D f)(i)=f(i+1)+f(i-1)-2f(i)-2f(1).                        \tag{22}
\]
由自伴性与 Kummer 配对的函子性，右式是 \(m(LD_P)\) 的标签。对 \(i^{2h}\) 且 \(h\ge2\)，该算子使次数恰降二，首项系数为 \((2h)(2h-1)\)；对二次项给零。因 \(2r<p\)，\(D_P,LD_P,\ldots,L^{r-1}D_P\) 的第一层像有不同的最高次数而线性无关，最后一项的标签为 \(i^2(2r)!u_r/2\)。这些全局点皆由 (20) 在野处可被 \(p^s\) 整除，故其第一层像都在 \(\mathcal V_d\)。常数因子模 \(p\) 可逆，遂得所述二次标签。

对有理整数起点 \(d=1\)，这 \(r\) 个像的张成空间还包含字符 \(\omega^0,\omega^2,\ldots,\omega^{2(r-1)}\) 各一次，其中 \(\omega(\sigma_b)=b\)，只有偶次幂用于 \(F/\mathbf Q\)。确实，置 \(H_k=\pi_*\gamma_*^k\pi^*\)；由 \(\pi^*\pi_*=1+\iota_*\)，有 \(H_0=[2]\) 及 \(H_1H_k=H_{k+1}+H_{k-1}\)。因此 \(H_b-[2]=P_b(L)\)，整系数多项式满足 \(P_b(0)=0,\ P_b'(0)=b^2\)（对上述递推在 \(L=0\) 求导）。自同态的共轭满足 \({}^{\sigma_b}\!L=P_b(L)\)，且 \(D_P\) 有理。于是从第 \(j\) 次幂起的子空间构成稳定旗，其第 \(j\) 个一维商上作用为 \(b^{2j}\)；\(\#\operatorname{Gal}(F/\mathbf Q)=g\) 与 \(p\) 互素，旗按字符分裂。

又有 \(u_r\in R_{2r}\)。Kummer 对偶与 Herbrand 定理给出 \(p\mid\operatorname{num}B_{2r}\)，其中 \(2\le2r\le p-3\)。\(B_2,B_4,B_6,B_8,B_{10}\) 的既约分子依次为 \(1,-1,1,-1,5\)，最后一项若在此范围内则 \(p\ge13\)。故任何非零整数起始数组均有 \(r\ge6\)。只要在 \(\mathcal V_1\) 中排除上述前六个字符之一，整数起点的所有范数比就都能在 \(F\) 中开根。对非有理后继，更直接的充分条件是 \(\mathcal V_d\) 不含任何非零的 \(i\mapsto i^2u,\ u\in R\)；若每个可达扭曲都满足此条件，根理想的支撑逐步严格缩小，即导出矛盾。能否排除这些全局类仍是算术问题。第一情形的原点没有 (20) 所需的平衡赋值。[Herbrand 定理的字符形式](https://people.brandeis.edu/~cwe/pdfs/ribet2.pdf#page=2) · [实幂类的字符与下降](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

<a id="two-fixed-radicals-for-descent"></a>

### 9.1 固定一对分母的严格下降与类域判据

现在取 \(p\ge7\)。在 \(K\) 上固定 \(\zeta_p\) 识别系数扭，\(S\) 恰含野素与无穷处。对实 \(S\)-虚单位幂类 \(a\)，定义线性映射
\[
 C_a:R\longrightarrow H^2_c(G_{K,S},\mathbf F_p),\qquad
 C_a(u)=\widetilde{\chi_u}\smile\chi_a.                               \tag{23}
\]
这里 \(\chi_a(\tau)=\log_{\zeta_p}(\tau\sqrt[p]a/\sqrt[p]a)\)。不分歧字符 \(\chi_u\) 在野处分裂，波浪号表示其紧支撑提升。此提升唯一，因为平凡系数的全局零次上同调到唯一有限局部的零次上同调是同构，复无穷处取修正上同调。按算术对偶，\(C_a(u)=0\) 当且仅当 \(\chi_u\) 在所有 \((z,a)_S,\ z\in H^1(G_{K,S},\mu_p)\) 的理想类坐标上为零。与非零性有关的结论均与取迹的符号无关。[算术对偶，第二章](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf#page=184)

**固定的算术输入。** 置
\[
 \Theta=e_{p-3}[1-\zeta_p],\qquad E=[x_2-x_1]-2[p].
\]
以下判据均只用标签对 \((2,1)\) 作严格下降，允许实类数被 \(p\) 整除。

先说明为何能在 (18) 中保留紧支撑。由 (20)，实际除子类的 \(\psi_2\)-Kummer 类在野处为零，在 \(S\) 外不分歧，故在紧支撑上同调中也有提升。这里的 \(D_P\) 来自规范态，坐标可在 \(F\) 中。其像是第一层的唯一紧支撑提升。于是对偶正合列的紧支撑连接类为零。§8.1 的扩张矩阵 (19) 仍是同一个普通一次余循环；与它收缩时把 \(U_i\) 换成紧支撑类即可。在余链的映射锥中，\(\widetilde{\chi}_{U_i}\) 可取为 \((\chi_{U_i},0)\)，因而没有额外的当地项。将 (18) 的乘积统一写为“紧支撑因子在前”，用 \(X=i^2\) 的字符正交性，逐项得到
\[
 C_d(u_m)=\sum_{\ell=m+1}^{g-1}
 \binom{2(g+m-\ell)}{2(g-\ell)}
 C_{\theta_{2(g+m-\ell)}}(u_\ell),\qquad \theta_j=e_j[1-\zeta_p].    \tag{24}
\]
其系数也可直接由 \( [x_i-x_j]-2[p]\) 的 \(X^aY^b\) 系数 \(2\binom{2(a+b)}{2a}\theta_{2(a+b)}\) 求得，求和只保留 \(a+\ell=g\)。[普通行的系数推导，式 (10)–(11)](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#common-denominator-linear-part)

<a id="fixed-edge-class-field-obstruction"></a>

**一个固定杯积映射即足以严格下降。** 置 \(B_R=\langle C_v(u):u,v\in R\rangle\)，记 \(\overline C_E:R\to H_c^2/B_R\) 为 \(C_E\) 后接商映射。若 \(\overline C_E\) 单射，单独使用 \((2,1)\) 就排除第二情形。更精确地，第二情形反例必产生同一个 \(u\) 满足
\[
 0\ne u\in R,\qquad C_{E+\rho}(u)=0\quad\text{对某个 }\rho\in R.     \tag{24a}
\]
这里完全取消了对 \(\Theta\) 的假设。

从假想整数解出发，只要 \((2,1)\) 在 \(F\) 有根便走这一步。根理想的素支撑严格缩小，故必在某个可达态第一次遇到这对标签无根。沿整条路径写 \([d]=\nu E+\eta,\ \nu\in\mathbf F_p,\ \eta\in R\)，初态 \(\nu=0,\eta=0\)。事实上，令 \(q=n_2/n_1\)，每态都有 \([q-1]=E+2[d]-U_1\)，开根时这正是下一态的扭曲。因此 \(\nu'=1+2\nu\)，实际的 \(-U_1\) 始终保留在 \(R\) 中。在停下的态，\(u_e=[q]\ne0\)，实际补数公式对每个实 \(S\)-虚单位 \(z\) 给出 \(\chi_{u_e}((z,q-1)_S)=0\)。奇 \(z\) 的杯积理想类坐标在正部，同样被 \(\chi_{u_e}\) 消去，故由 (23) 有 \(C_{q-1}(u_e)=0\)。若 \(1+2\nu\ne0\)，除以该标量便得 (24a)，取 \(u=u_e,\ \rho=(2\eta-U_1)/(1+2\nu)\)。若 \(1+2\nu=0\)，则 \(\nu\ne0\)；\(u_e\ne0\) 保证数组有最高非零系数 \(u_r\)，(24) 的第 \(r\) 行给 \(C_d(u_r)=0\)，此时取 \(u=u_r,\ \rho=\eta/\nu\)。两种分支都给 \(\overline C_E(u)=0\)。这说明上一种逐边检验失去 \(E\) 系数的那一层，由最高系数方程接续。[固定边的补数公式 (11)，包括非主根理想](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md) · [平均类和真实扭曲的变换](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

**一个固定数域中的必要条件。** 取 \(L_*=K(\sqrt[p]{E},\sqrt[p]{R})\)，根式按幂类选代表。令 \(H_*/L_*\) 为在 \(p\) 上全分裂的最大不分歧初等阿贝尔 \(p\) 扩张，\(G_*=\operatorname{Gal}(H_*/K),\ B_*=\operatorname{Gal}(H_*/L_*)\)。此类域由 \(L_*\) 决定且在 \(K\) 上正规。野分解群在 \(L_*/K\) 中是一条阶 \(p\) 的直线，因为 \(R\) 在野处分裂而 \(E\) 的野局部类非零（见下文的权四系数）；其在 \(H_*/K\) 的所选分解群同构映到这条直线。取该群的生成元 \(\tau\)。反例必有
\[
                 [\tau,G_*]\not\subseteq[G_*,B_*].                     \tag{24b}
\]
因此，只须证明 \(\tau\) 在 \(G_*/[G_*,B_*]\) 中为中心元，就得到该指数的第二情形。这一检验只取决于 \(p\) 和固定标签对。

事实上 (24a) 的两个字符 \(\chi_{E+\rho},\chi_u\) 独立。紧支撑消失给一个到三阶上幺幂矩阵群的同态，两条相邻上对角线为这两个字符，右上角余链在一个野分解群为零；余链构造详见 (26) 的证明。在 \(G_{L_*}\) 上两字符均为零，像落在中心，且在 \(p\) 上各素的分解群为零（先取选定素，再共轭）。该同态从而经 \(G_*\) 分解，并杀掉 \([G_*,B_*]\)。取 \(\chi_u(\sigma)\ne0\)。交换子 \([\tau,\sigma]\) 的右上角为 \(\pm\chi_E(\tau)\chi_u(\sigma)\ne0\)，证明 (24b)。换取野素或其生成元不改变中心性。该必要条件本身尚未导出普遍矛盾。

<a id="rank-two-wild-commutator"></a>

**交换子的精确限制。** 记 \(A_*=G_*/B_*,\ Z_*=B_*/[G_*,B_*]\)，写 \(\delta_0\in A_*\) 为野群生成元，以 \(\chi_E(\delta_0)=1\) 归一化。由 Kummer 对偶可写 \(A_*^\vee=\mathbf F_p\chi_E\oplus\chi_R\)，且 \(\chi_R\) 恰是 \(\delta_0\) 的零化空间。每个 \(f\in Z_*^\vee\) 给出一个交替型
\[
 \beta_f(x,y)=f([\widehat x,\widehat y]),\qquad x,y\in A_* ,
\]
其中提升可任取。(24a) 成立当且仅当存在这样的 \(f\) 满足
\[
             \operatorname{rank}\beta_f=2,\qquad
             \beta_f(\delta_0,-)\ne0.                                 \tag{24c}
\]
所以即使 (24b) 的交换子空间非零，只要检出的交替型均不具有 (24c) 的两项性质，仍能排除反例。

为证等价性，将幂类与其字符识别。定义线性映射 \(\mathcal L:\bigwedge^2 A_*^\vee\to H_c^2\)，使 \(\mathcal L(u\wedge E)=C_E(u),\ \mathcal L(u\wedge v)=C_v(u)\) 对 \(u,v\in R\) 成立；后一式在两个紧支撑输入上交替。断言 \(\ker\mathcal L=\{\beta_f:f\in Z_*^\vee\}\)。给定交替型 \(\beta\)，以双线性因子集 \(\beta(x,y)/2\) 定义 \(A_*\times\mathbf F_p\) 上的中心扩张。其交换子为 \(\beta\)。该因子集的紧支撑类就是 \(\mathcal L(\beta)\)：将一个有序杯积换成反对称平均，所差的上边缘来自两字符的逐点乘积除以二，而其中至少一项在野处为零。若 \(\mathcal L(\beta)=0\)，紧支撑原像给一个从 \(G_{K,S}\) 到此中心扩张的提升，其最后坐标在野处为零。与 (24b) 的证明相同，该提升经 \(G_*\) 分解；限制到 \(B_*\) 所得的泛函 \(f\) 即给 \(\beta_f=\beta\)。

反之，取复共轭 \(c\)。所有生成根式均有实代表，故 \(c\) 保留 \(L_*\) 及其类域，在 \(A_*\) 上取负，在全部交换子上取正，故可把 \(f\) 换成 \((f+cf)/2\) 而不改变 \(\beta_f\)。在 \(G_*/[G_*,B_*]\) 中，\(x\mapsto\widehat x^p\) 是从 \(A_*\) 到 \(Z_*\) 的线性映射：中心核被 \(p\) 杀，二阶群的乘方公式中 \(p\mid\binom p2\)。因此 \(c\) 在这些 \(p\) 次幂上取负，正部泛函将它们全部消去。若 \(\beta_f\ne0\)，按 \(\ker f\) 取商所得群指数为 \(p\)，中心核为 \(\mathbf F_p\)。在此群用 \(x\oplus y=xy[x,y]^{-1/2}\)（交换子取 \(xyx^{-1}y^{-1}\)）得到向量空间加法。取一个线性截面把 \(\delta_0\) 送到选定的野群生成元；还原群乘法的因子集即 \(\beta_f/2\)，局部最后坐标为零。故 \(\mathcal L(\beta_f)=0\)，零型亦然。最后，(24a) 产生可分解的二形式，秩二且在 \(\delta_0\) 上收缩非零。反向对这样的 \(\beta_f\) 取 \(u=\beta_f(\delta_0,-)\) 并选 \(w\) 使 \(u(w)=1\)，再取 \(a=\beta_f(-,w)\)。秩二给 \(\beta_f=a\wedge u\)，且 \(a(\delta_0)=1\)，故 \(a-E\in R\)。由 \(\mathcal L(\beta_f)=0\) 得 (24a)。同一分解还给出 \(\ker\overline C_E=\{\beta_f(\delta_0,-):f\in Z_*^\vee\}\)，因为将二形式模去 \(\bigwedge^2 R\) 只保留其在 \(\delta_0\) 上的收缩。因此线性映射的单射性等价于 (24b) 中的交换子像为零。秩二形式能否由费马坐标实现仍是额外要求。

**两个未取商的映射给出的另一条充分条件。** 现假设 \(C_\Theta,C_E\) 均单射。只考虑 \([d]=\nu E\) 的状态。若 \(\nu\ne0\) 且最高非零指标为 \(r\)，(24) 在 \(m=r\) 给出 \(\nu C_E(u_r)=0\)，矛盾。若 \(\nu=0\) 且 \(r\ge2\)，取 \(m=r-1\)，只剩 \(C_\Theta(u_r)\)，系数为 \(\binom{p-3}{2(g-r)}\ne0\bmod p\)，亦矛盾。最后处理 \(\nu=0,\ r=1\)，这在非有理后继不能凭整数起点的字符排除。此时 \(U_i=i^2u_1\)，故 \([n_2/n_1]=3u_1\)，\([n_2/n_1-1]=E-u_1\)。同一逐边公式给 \(C_{E-u_1}(3u_1)=0\)。由 \(C_{u_1}(u_1)=0\) 得 \(C_E(u_1)=0\)。这里对角消失亦可在余链上用 \(\chi_{u_1}^2/2\) 的上边缘验证，该函数在野处为零。[逐边公式 (11) 及其对全部实虚单位的延拓，§§9、11](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

三种分支都迫使所有 \(U_i=0\)。于是 \((2,1)\) 在原实域有根，后继的实际扭曲满足
\[
 [d']=[n_2/n_1-1]=[x_2-x_1]-[x_1-T]=E+2[d].                       \tag{25}
\]
这里用了 \([x_1-T]=2[p]-2[d]+U_1\)。整数起点 \([d]=0\)，归纳得第 \(n\) 步的扭曲为 \((2^n-1)E\)。即使该系数再次为零，上段已覆盖相应的实态。每次开根严格缩小根理想的素支撑，矛盾。[后继扭曲与平均类](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md) · [严格下降量，式 (4)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

**把单射化成数域问题。** 对在野处非零的实幂类 \(a\)，取实代表 \(a_0\)，令 \(F_a=F(\sqrt[p]{a_0})\) 取实根，并记
\[
 Q(a)=\frac{\mathrm{Cl}(\mathcal O_{F_a}[1/p])/p}
 {\operatorname{ext}_{F_a/F}(\mathrm{Cl}(\mathcal O_F[1/p])/p)} .
                                                                         \tag{26}
\]
\(Q(a)=0\) 蕴含 \(C_a\) 在 \(R\) 上单射。证明如下。若 \(0\ne u\in\ker C_a\)，则 \(\chi_a,\chi_u\) 独立，因为前者在野处非零。紧支撑杯积消失给出函数 \(h\)，使 \(h(st)=h(s)+h(t)+\chi_a(s)\chi_u(t)\) 且 \(h\) 在野分解群为零。调换乘积次序所需的余链修正是两字符的乘积，它在该处分解群为零。对选定的复共轭 \(c\)，将在限制到 \(G_{K(\sqrt[p]{a_0})}\) 后取正部。这个限制在所有野素上均为零。事实上在 \(G_{K(\sqrt[p]{a_0})}\) 与原野分解群的交上两个字符和 \(h\) 均为零，三阶幺幂矩阵的单位元在共轭下不变。因此可在限制后再按 \(c\) 取正部，无须对分解群的选择加条件。

具体地，令 \(L=K(\sqrt[p]{a_0})\)。矩阵的上三项取 \(\chi_a,\chi_u,h\)，得到到三阶幺幂群的同态。\(h|_{G_L}\) 为不分歧且在 \(p\) 上分裂的字符。取 \(\chi_a(s)=1\)，则 \(h(sbs^{-1})-h(b)=\chi_u(b)\) 对 \(b\in G_L\) 成立。复共轭对两个 Kummer 字符均取负，故对 \((h|_{G_L}+c(h|_{G_L}))/2\) 仍有同一差分，且 \(\chi_u|_{G_L}\ne0\)。这个正部字符非零，并杀掉从 \(K\) 延拓的理想。在 \(L/K\) 惰性的素上，延拓理想的 Frobenius 是一个 \(p\) 次幂，幺幂群的指数为 \(p\)；在分裂素上，对全部共轭求和得到 \(p h(b)+\binom p2\chi_u(b)=0\)（生成元的选择至多给第二项乘一个标量）。在 \(p\) 外无其他情形。最后，\(L/F_a\) 和 \(K/F\) 都是二次扩张，延拓与范数在模 \(p\) 类群上把下层识别为正部，且与底层理想延拓相容。这个字符因此给出 \(Q(a)\) 上的非零泛函。证毕。[与不动理想类范数的关系，式 (4)–(4a)](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

\(E\) 在野处恒非零，其权四投影为 \(48\theta_4\)，而 \(B_4=-1/30\) 给出非零的局部权四系数。若 \(\Theta\) 在野处也非零，则 \(Q(\Theta)=Q(E)=0\) 是只依赖这两个指定数域的充分条件。证明尚缺对这两个算术映射的统一控制。\(\Theta\) 若为非零不分歧类，则 \(C_\Theta(\Theta)=0\)，这一单射假设在该分支确实失败。[圆分单位的局部权系数](FERMAT_REGULAR_UNIT_COEFFICIENTS_ON_INTEGER_EDGES.md) · [权 \(p-3\) 的野处分支](FERMAT_QUOTIENT_FOURTH_SELMER_ATTACK.md)

<a id="one-cyclic-field-at-the-resonant-step"></a>

### 9.2 同一个次数 \(p\) 的域也控制共振层

取 \(e=p-1,\ g=e/2,\ v\mid p\)，仍只用标签 \((2,1)\)。置 \(\epsilon=(x_2-x_1)\kappa^p/p^2\)，这是代表 \(E\) 的实圆分单位（\(v_\kappa(x_2-x_1)=-1\)，且在 \(p\) 外为单位）。记
\[
 Q=K(\sqrt[p]{\epsilon}),\qquad A_Q=\mathrm{Cl}(\mathcal O_Q[1/p])/p,\qquad
 \langle\tau\rangle=\mathrm{Gal}(Q/K).
\]
这里次数指 \([Q:K]=p\)，由 §9.1 的非零局部权四分量保证。下文的类域扩张均要求处处不分歧，且 \(p\) 上各素完全分裂。

**定理【本稿推导】。** 对 \(p\ge7\)，第二情形的整数反例迫使以下两件事至少发生一件。

1. \(Q\) 有上述局部性质、群为 \(\mathrm{UT}_3(\mathbf F_p)\) 的伽罗瓦扩张。
2. \(A_Q\) 作为 \(\mathbf F_p[\tau]\)-模有一个商，\(\tau\) 在其上作用为单个三阶 Jordan 块。

第二条等价于 \((\tau-1)^2 A_Q\ne0\)，由幂零算子的 Jordan 分解即得。若第一条不成立，设 \(q=n_2/n_1,\ w=q-1\)，则在首次没有实根的状态还必有**全局**幂类等式
\[
 \nu=-1/2,\qquad [d]=\nu E,\qquad [w]\in\mathbf F_p[q].             \tag{27}
\]
因而这个状态的 \(U_1=-[w]\) 及 \(U_2=U_1+[q]\) 共线。特别地，排除第一条并证明 \((\tau-1)^2A_Q=0\) 即可排除该指数的第二情形。若 \(\dim_{\mathbf F_p} A_Q\le1\)，两个排除都自动成立，因为 \(\mathrm{UT}_3\) 的阿贝尔化维数为二。

**首次没有根的状态。** 若每一步 \(q\) 都有根，根理想的有限支撑便会不断严格缩小。故确有首次失败，且 \([q]\ne0\)，因为 \([K:F]=2\) 与 \(p\) 互素。§9.1 给出 \([d]=\nu E+\eta,\ \eta\in R,\ \nu=2^n-1\)，其中 \(n\) 是此前成功开根的次数，且 \([w]=E+2[d]-U_1\)。在 \(v\) 处 \(R\) 为零。若 \(1+2\nu\ne0\)，则 \([w]_v\) 张成 \(E_v\) 这条线。对真实元素 \(q,w\) 使用三阶块构造，所得 \(N_0/K\) 的群为 \(M_3\rtimes C_p\)，其中 \(M_3=\mathbf F_p[t]/t^3\) 取加法群，循环群生成元作用为乘 \(1+t\)，其对应子域为 \(K(\sqrt[p]q)\)。野局部扩张在 \(Q\) 中消失，在其余素处原已不分歧。若 \(1+2\nu=0\) 但 \([w]\notin\mathbf F_p[q]\)，同一构造仍成立，因为 \([w]\) 在 \(K(\sqrt[p]q)\) 非零，此时 \(N_0/K\) 在野处已经全分裂。两种情况下 \(K(\sqrt[p]q)\) 在野处分裂，故不同于 \(Q\)。下文的群论论证给出第一条。[真实元素的三阶块构造，§§2–3](SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md) · [补数在野处为零时的全局非零判定，§5](SECOND_CASE_ONE_FIXED_BICYCLIC_CIRCULAR_UNIT_FIELD_FOR_ALL_DESCENT_STEPS.md)

**共振层的投影。** 现有 \(1+2\nu=0\)，故 \(\nu\ne0,\ n\ge1,\ [d]_v=\nu E_v\ne0\)。由深度递推 \(M_0\mapsto2M_0-1\)，此层 \(M_0\ge2g-1\)，(20) 给 \(s\ge2\)。令 \(X\) 为 \(A^p+B^p=dC^p\) 的光滑射影曲线，\(\delta\) 为 \(C\mapsto\zeta_p C\)，\(\lambda=1-\delta\)。交换 \(A,B\) 的商映射为 \(\pi:X\to B_d\)。置 \(Z=\pi^*D_P\in J_X(K)\)。首层 Kummer 求值含无根比 \(q\)，故 \(D_P\notin\lambda J_d(K)\)。由 \(\pi_*\pi^*=[2]\) 得 \(Z\notin\lambda J_X(K)\)。另一方面 \(Z\in\lambda^{es}J_X(K_v)\)，因为 (20) 给局部 \(p^s\) 整除性，而 \([p]=a\lambda^e\)，其中 \(a\in\mathbf Z[\zeta_p]^\times\)。此处的圆分作用来自 \(X/\langle\delta\rangle\) 的亏格为零。

令 \(G\simeq C_p^2\) 为对角相位群。对其中每条阶 \(p\) 直线 \(H\) 取 \(f_H:X\to X/H\)，记其商的雅可比为 \(J_H\)。三个坐标稳定子给亏格零的商；其余 \(p-2\) 条直线自由作用，由 Riemann–Hurwitz 公式得商的亏格为 \(g\)。每个这样的商都是 \(X/G\simeq\mathbf P^1\) 的三分支循环覆盖，其 \(p\)-进 Tate 模在 \(O=\mathbf Z_p[\zeta_p]\) 上秩一，\(\delta\) 给剩余甲板群的生成元。各群元素在所有直线中恰出现一次，恒等元例外，出现 \(p+1\) 次；全群迹经亏格零的商分解。因此在 \(J_X\) 上有
\[
                \sum_H f_H^* f_{H*}=[p].                           \tag{28}
\]
各映射均与 \(\lambda\) 交换，且 \((p-2)g=\dim J_X\)。故有理 Tate 空间是这 \(p-2\) 条秩一直线的直和。(28) 还控制了在整点上投影的整除损失。

为控制这个损失中的扭点，定义 \(h_d(\sigma)=\log_{\zeta_p}(\sigma\sqrt[p]d/\sqrt[p]d)\)。令 \(C'=\sqrt[p]d\,C\) 后得到未扭曲曲线。以该同构识别 Tate 模，扭曲的作用是未扭曲作用乘以 \(\delta^{-h_d}\)。未扭曲的每个三分支商的 \(\lambda^3\)-扭点已在 \(K\) 有理；更换剩余甲板生成元只把 \(\lambda\) 乘以单位。取野分解群中的 \(\sigma_0\) 使 \(h_d(\sigma_0)\ne0\)，则每条直线上 \(\sigma_0-1\) 的 \(\lambda\)-赋值都恰为一。[Greenberg 的雅可比挠点定理](https://www.numdam.org/item/CM_1980__42_3_345_0/) · [McCallum–Tzermias，式 (2.2) 前后](https://archive.math.arizona.edu/wmc/Research/McCallumTzermiasFinal.pdf#page=4)

在整条曲线上 \(J_X[\lambda]\) 亦全在 \(K\) 有理。事实上，令 \(R_i=(-\zeta_p^i:1:0)\)。\(p(R_i-R_j)\) 为主，来自函数 \((A/B+\zeta_p^i)/(A/B+\zeta_p^j)\)。支撑于这些点的主除子受 \(\delta\) 固定，故相应函数为 \((C/B)^k h(A/B)\)，其在各 \(R_i\) 的阶模 \(p\) 恒等于 \(k\)。反过来，\((C/B)/(A/B+\zeta_p^j)\) 的除子为 \(\sum_i R_i-pR_j\)。所以这些差生成维数 \(p-2\) 的 \(\lambda\)-扭点空间，已满，因为 \([p]=a\lambda^e\) 给 \(\#J_X[\lambda]=p^{p-2}\)。从而 \((\sigma_0-1)/\lambda\) 保持完整 \(O\)-Tate 格，又由上段的有理直和知其行列式为单位。它是格上的自同构。对 \(J_X\) 及每个非零 \(J_H\)，野处的全部 \(\lambda\)-幂扭点恰为各自的 \(K\)-有理首层。

若每个 \(f_{H*}Z\) 都在 \(\lambda^{e+1}J_H(K)\) 中，(28) 给 \(aZ-\lambda V\in J_X[\lambda^e](K)\)，其中 \(V\in J_X(K)\)。左侧在野处可除以 \(\lambda\)，而上段证明非零首层扭点在当地没有 \(\lambda\)-原像，故 \(aZ=\lambda V\)，矛盾。于是某个非零商上有最大整数 \(0\le j\le e\) 以及 \(Y\in J_H(K)\)，使 \(f_{H*}Z=\lambda^jY\)。在 \(v\) 处 \(Y\) 与一个 \(\lambda^{es-j}\) 倍数相差一个 \(\lambda^j\)-扭点。该扭点在 \(K\) 有理，从 \(Y\) 中减去它仍给同一个投影。这样取得
\[
        Y\notin\lambda J_H(K),\qquad
        Y\in\lambda^{es-j}J_H(K_v),\qquad es-j\ge e\ge6.             \tag{29}
\]

**从全局点得到群商。** 用局部原像选取 \(Y\) 的 \(\lambda^3\)-Kummer 余循环 \(b\)，使其在所选野分解群恒为零。(29) 使 \(b\bmod\lambda\) 为非零全局字符；它在野处分裂，故独立于 \(h_d\)。在 \(p\) 外，\(d\) 的赋值均被 \(p\) 整除，当地可将其调成单位；平面曲线有光滑模型，商雅可比有好约化（用 Tate 空间的直和及好约化判据）。\(\lambda^3\) 为剩余特征可逆的次数，故除点域在这些素处不分歧。由三层扭点作用，\((b,h_d)\) 给到下群的满射：
\[
        (O/\lambda^3,+)\rtimes\mathrm{Gal}(K(\sqrt[p]d)/K)
                    \ \simeq\ M_3\rtimes C_p .                       \tag{30}
\]
确实，\(\ker h_d\) 中有某个元素的 \(b\) 值模 \(\lambda\) 非零，该值在循环群的共轭下生成整个平移模。野分解群的像只经 \(h_d\)，故所得扩张 \(N\) 在野处的完成恰为 \(K_v(\sqrt[p]d)=Q_v\)。

现在 \(NQ/Q\) 满足定理规定的局部性质。若 \(Q\not\subset N\)，其群仍为 (30)，除去 \(t^2M_3\) 得 \(\mathrm{UT}_3\)。若 \(Q\subset N\) 但不同于循环作用对应的子域，指标 \(p\) 子群仍满射到作用群，与 \(M_3\) 的交是唯一稳定平面 \(tM_3\)。生成元在该平面上有非平凡的二阶块，故子群非阿贝尔，阶为 \(p^3\)，指数为 \(p\)（在 \(M_3\) 上 \(1+z+\cdots+z^{p-1}=(z-1)^{p-1}=0\)）。它也是 \(\mathrm{UT}_3\)。这一论证也适用于上文的 \(N_0\)。仅余 \(Q=K(\sqrt[p]d)\)，此时 \(\mathrm{Gal}(N/Q)=M_3\)，类域互反给出所述等变商 \(A_Q\twoheadrightarrow M_3\)。两全局 Kummer 直线相同，在野处比较即得比例为 \(\nu\)，所以 \([d]=\nu E\)。结合此前的真实补数构造即证 (27)。这个投影使用了第二情形特有的 (20)。

**第四扭点域在 \(Q\) 的野素分裂时，可以去掉第二项。** 令 \(L=K(\sqrt[p]{\Theta})\)，其中 \(\Theta=e_{p-3}[1-\zeta_p]\)。若 \(L\ne Q\) 且 \(LQ/Q\) 在 \(p\) 上全分裂，则每个第二情形反例都迫使定理的第一条成立。这包含 \(p\mid\operatorname{num}B_{p-3}\) 的分支，此时 \(L/K\) 非平凡且在野处全分裂。[共同第四扭点域与局部判定，§§1–3](FERMAT_QUOTIENT_FOURTH_SELMER_ATTACK.md) · [McCallum–Tzermias，式 (2.2)](https://archive.math.arizona.edu/wmc/Research/McCallumTzermiasFinal.pdf#page=4)

只须处理 \(Q=K(\sqrt[p]d)\)。此时扭曲在 \(Q\) 上消失；每个非零三分支商的未扭曲第四及第五扭点域同为 \(L\)。后一个等式也可由极化直接得到：模 \(\lambda^5\) 的作用已属于 \(1+\lambda^3 O\)，其与复共轭的乘积为圆分特征，模 \(\lambda^5\) 等于一。共轭在第三、四次分次上分别为负、正，所以只剩一个三次方向。用 (29) 取在野处为零的第五层余循环 \(b_5\)。在 \(G_Q\) 上系数作用经非零字符 \(\chi\) 分解，生成元 \(z\) 满足 \(v_\lambda(z-1)=3\)。由 (30)，\(b_5\bmod\lambda^2:G_Q\to O/\lambda^2\) 满射，因而 \(\ker\chi\) 中有元素 \(h\) 使 \(b_5(h)\notin\lambda^2 O/\lambda^5\)。与 \(\chi\) 的生成元的一个提升取交换子，得到非零平移 \((z-1)b_5(h)\)。平移子群 \(T\) 在 \(z-1\) 下平方为零且作用非零，故有一个长度二的循环商。所有元素的阶整除 \(p\)，因为 \(O/\lambda^5\) 的特征为 \(p\)，且 \(1+z+\cdots+z^{p-1}=0\)。提升的生成元与该商遂给 \(\mathrm{UT}_3\)。该扩张在 \(p\) 外不分歧，在野处分裂，由所设第五层系数作用局部平凡及 \(b_5\) 当地为零即得。

**把 (27) 放回同一对坐标。** 在 (27) 的分支令 \(d_*=\epsilon^g\)。因 \(g\equiv-1/2\bmod p\) 且实幂类从 \(F\) 到 \(K\) 单射，可以在 \(F\) 内缩放 \(C\)，使该态落在固定曲线 \(B_{d_*}\) 上。对这条曲线的自变量 \(T\) 定义
\[
 q(T)=\frac{x_2-T}{x_1-T},\qquad w(T)=q(T)-1,\qquad z=Y^2/T .
\]
若首次无根发生在第 \(n\) 次成功之后，记整数起始深度为 \(M_{\rm in}=g v_p(C_{\rm int})\)。在该点 \(P\)，\(z=C^2/(AB)\)，\(d_*\) 是野素单位。于是有只依赖 \(p\) 的尖点邻域限制
\[
 v_\kappa(z(P))=2+2^{n+1}(M_{\rm in}-1)
        \ \ge\ 2+(p+1)(g-1)=(p-1)^2/2.                              \tag{31}
\]
确实，(27) 给 \(2^{n+1}\equiv1\bmod p\)，故 \(2^{n+1}\ge p+1\)。深度递推给当前 \(M_0=1+2^n(M_{\rm in}-1)\)。

同一个 \(P\) 还须在某个固定的几何无分歧覆盖上有 \(F\)-有理提升。对 \(0\le l<p\) 取下式的光滑射影正规化
\[
             V_l\longrightarrow B_{d_*},\qquad y^p=w(T)q(T)^{-l}.    \tag{32}
\]
由 \([q]\ne0\) 及 (27)，恰有一个 \(l\) 使 \(P\) 有这样的提升。每支 (32) 几何连通且次数为 \(p\)。事实上右侧的除子为 \(p(O+(l-1)W_1-lW_2)\)。若括号内为主除子，相应函数在循环甲板群下为特征函数，故形如 \(Y^k h(T)\)。它在每个有限分支点的阶模 \(p\) 相等。取第三个有限分支点，便知它们均为零，进而在 \(O\) 的阶也必为零模 \(p\)，与系数一矛盾。除子各重数被 \(p\) 整除，遂得几何无分歧性。

在 \(O\) 有 \(\operatorname{ord}_O(T)=-p,\ \operatorname{ord}_O(Y)=-g\)，故 \(z\) 是局部参数。极限值
\[
 \left.\frac{wq^{-l}}{z^p}\right|_O
      =-(x_2-x_1)d_*^2/p^2=-(\epsilon/\kappa)^p
\]
给出每支覆盖上位于 \(O\) 上方的 \(F\)-有理尖点。实际提升也靠近这个指定尖点：以 \(U=1/T\) 展开，左式除以其极限等于 \((1-x_1U)^{l-1}(1-x_2U)^{-l}\prod_i(1-x_iU)^{-2}\)。实际态有 \(v_\kappa(U)=2(pM_0-g)\)，\(v_\kappa(x_i)=-1\)。各因子因而是充分深的主单位，有唯一趋于一的局部 \(p\) 次根；\(F_v\) 不含非平凡 \(\mu_p\)，确定了实际分支。求一般矛盾时，可以直接检验 (31) 指定的尖点邻域内，是否容许满足 (32) 且 \(q(P)\) 无根的非尖点 \(F\)-有理点。这里只证明了反例在此分支必须产生这样的点；对该邻域的全局有理点排除尚待证明。

<a id="real-multiplication-log-test"></a>

**一个亏格较低的固定商。** 同一对坐标还给 \(1-4T=((A-B)/(A+B))^2\)。保留这项平方条件，原曲线有显式商
\[
 H_*:\ S^2=d_*^2-4t^p,\qquad t=AB/C^2=1/z,\qquad S=(A^p-B^p)/C^p .
\]
它来自相位作用 \((A,B,C)\mapsto(\zeta_p A,\zeta_p^{-1}B,C)\)，亏格为 \(g\)。这给 (27) 一个独立可用的必要条件。令 \(J_*=\mathrm{Jac}(H_*)\)。反例在 \(J_*(F)\) 给出一个无穷阶元，而且其在当地所有 \(g\) 个实乘特征方向上的对数都非零。更精确地，令 \(\omega_j=t^{j-1}dt/S\)，则在实际像 \(P_H\) 处有
\[
 v_\kappa\!\left(\int_{\infty}^{P_H}\omega_j\right)
           =(2g-2j+1)M_0,\qquad 1\le j\le g .                        \tag{33}
\]

在无穷远取 \(u=1/t,\ b=S/t^{g+1}\)，方程成为 \(b^2=d_*^2u^{p+1}-4u\)。它在原点光滑，\(b\) 是整参数，\(u=-b^2/4+O(b^{2p+2})\)。因 \(A+B\) 在野素为零模极大理想，\(A^p-B^p\) 在当地是单位。故 \(v_\kappa(u)=2M_0,\ v_\kappa(b)=M_0\)。在此盘内的积分是雅可比形式对数与 \(\omega_j\) 的配对。由
\[
 \omega_j=-u^{g-j}du/b
        =\frac{2u^{g-j}}{4-(p+1)d_*^2u^p}\,db
\]
可知积分首项为 \(2^{-1}(-1/4)^{g-j}b^m/m\)，\(m=2g-2j+1<p\)。余项是整系数乘 \(b^k/k\)，\(k\ge m+2p\)。因 \(g v_p(k)\le(k-1)/2<k-m\)，余项赋值严格较高，证 (33)。特别地，该点差无穷阶。在 \(K\) 上的自同构 \(t\mapsto\zeta_p t\) 与其逆之和在 \(F\) 上定义，在 \(\omega_j\) 上有两两不同的特征值 \(\zeta_p^j+\zeta_p^{-j}\)。将此自同态的前 \(g\) 个幂施于同一个点差，其对数矩阵是 Vandermonde 矩阵乘以 (33) 的非零对角矩阵。于是 \(\log J_*(F)\) 的 \(F_v\)-线性张成空间是整个 \(\operatorname{Lie}(J_*)(F_v)\)，特别有 \(\operatorname{rank}J_*(F)\ge g\)。若能在这个指定商上证明秩小于 \(g\)，或证明实际对数不能同时满足 (33)，即排除 (27) 分支；另一个分支仍须排除由实际坐标产生的 \(\mathrm{UT}_3\) 扩张。

局部全张成仍容许一个更有力的全局检验。实乘给 \(\Gamma=J_*(F)\otimes\mathbf Q\) 以 \(F\)-向量空间结构。令 \(\sigma_j(\zeta_p+\zeta_p^{-1})=\zeta_p^j+\zeta_p^{-j}\)。由于 \(p\) 上只有一颗素，各 \(\sigma_j\) 也作用于 \(F_v\) 并保持赋值。对 \(D\in\Gamma\) 置 \(L_j(D)=\sigma_j^{-1}(\langle\log D,\omega_j\rangle)\)。由实乘特征值公式，\(L_j(aD)=aL_j(D)\) 对 \(a\in F\) 成立。因此若 \(\dim_F\Gamma<g\)，必有非零的 \(c=(c_j)\in F_v^g\) 使 \(\sum_j c_jL_j(D)=0\) 对所有全局 \(D\) 成立；只要能直接给出一条这样的关系，也无需先知秩。对 (33) 的实际点，非阿基米德三角不等式要求
\[
 \min_{j:c_j\ne0}\{v_\kappa(c_j)+(p-2j)M_0\}
                 \quad\text{至少在两个指标上取到}.                    \tag{34}
\]
各斜率互异，故一条关系只允许有限个深度。尤其，若一条非零全局关系的非零系数赋值之差最大值小于 \(2g^2\)，则 (27) 已被排除。因为任意两条斜率相差至少二，而 (31) 给 \(2M_0\ge2g^2\)。这把该分支的目标具体化为固定雅可比上的一条全局对数关系及其系数。单凭实乘对称性或秩小于 \(g^2\)（作为普通整数秩）尚不能推出这个赋值界。

还可把优先检验量取成一根固定坐标轴。令 \(W\subset F_v^g\) 为全部 \((L_1(D),\ldots,L_g(D))\) 的 \(F_v\)-线性张成空间，\(\Lambda=W\cap\mathcal O_{F_v}^g\)，令 \(e_g=(0,\ldots,0,1)\)。若该分支可实现，则
\[
        e_g\in\Lambda+\kappa^{\,2g^2}\mathcal O_{F_v}^g .             \tag{35}
\]
因为实际向量的末坐标赋值为 \(M_0\)，其他坐标赋值至少为 \(3M_0\)。在 \(W\) 中除以末坐标，所得整向量与 \(e_g\) 的差可除以 \(\kappa^{2M_0}\)。因此，若一个包含全局对数像的已证子空间，其饱和整格在此精度上漏掉 \(e_g\)，便足以排除该共振层；若模 \(\kappa\) 即漏掉，则第一层已足够。此处须对全局像或其有证明的上界取饱和，仅从若干已知点的张成空间缺少该轴不能推出排除。

这个全局像也可以在前述同一个 \(Q\) 内读取。取实根 \(\theta^p=\epsilon\)，使 \(\tau\theta=\zeta_p\theta\)，用 \(c\) 表示固定 \(\theta\) 的复共轭。记 \(J_1=\mathrm{Jac}(s^2=1-4x^p)\)，\(\delta(x,s)=(\zeta_p x,s)\)。同构 \(\phi(t,S)=(\theta t/\epsilon,S/d_*)\) 给出精确的全局点群描述
\[
 \phi J_*(F)=\{D\in J_1(Q):\tau D=\delta D,\ cD=D\}.                \tag{36}
\]
事实上 \({}^{\tau}\phi=\delta\phi,\ {}^c\phi=\phi\)，两个条件正是 \(\phi^{-1}D\) 降到 \(F\) 的条件。此空间中的无穷阶点及其 \(\mathbf Z[\delta]\)-倍数，在 \(J_1(Q)\otimes\mathbf Q\) 中生成维数 \(p-1\) 的子空间，其 \(\tau\)-不变量为零，因为 \(\delta-1\) 是同源。故 (27) 还要求 \(\operatorname{rank}J_1(Q)-\operatorname{rank}J_1(K)\ge p-1\)。考察 (35) 时，只需控制 (36) 中指定的全局分量。

<a id="successive-roots-on-one-curve"></a>

### 9.3 共振以前的所有实根在同一条曲线上

仍令 \(p\ge7,\ g=(p-1)/2\)。沿 \((2,1)\) 从整数起点下降。设前 \(n\) 次开根都成功，编号 \(m=0,\ldots,n-1\)。取 \(h_m=1+A_m/B_m\)，记 \(y_m^p=n_{2,m}/n_{1,m}\)，其中 \(y_m\) 是取得的实根。置 \(\Delta=x_2-x_1,\ N_i(H)=1-H+x_iH^2\)。所有这些步骤都给**同一条**曲线上的 \(F\)-点
\[
 \mathcal D:\ y^p=N_2(H)/N_1(H),\qquad P_m=(h_m,y_m),\qquad P_*=(0,1).
                                                                    \tag{37}
\]
取光滑射影模型。此曲线正是 (12) 的未扭曲情形，亏格为 \(p-1\)。记 \(J=\mathrm{Jac}(\mathcal D)\)。甲板变换 \(\delta:y\mapsto\zeta_p y\) 在 \(K\) 上给圆分乘法；商为射影直线。这使 \(\delta+\delta^{-1}\) 给 \(J/F\) 以实乘，记其系数域为 \(F\)。

**定理【本稿推导】。** 令 \(b(n)=\#\{2^m\bmod g:0\le m<n\}\)。从每个不同的剩余类选一步，则相应的 \([P_m-P_*]\) 在 \(J(F)\otimes\mathbf Q\) 中对实乘域 \(F\) 线性独立。特别地，若 (27) 的共振层真能到达，置 \(d_2=\operatorname{ord}_p(2)\)，则
\[
 \dim_F(J(F)\otimes\mathbf Q)\ \ge\ b(d_2-1)\
                         \ge\ \lfloor\log_2 g\rfloor+1 .             \tag{38}
\]
这条下界从共振以前的实际根取得，对共振态的扭曲或补数无需另加假设。

**证明。** 写 \(M_m=1+2^m(M_{\rm in}-1)\)，其中 \(M_{\rm in}=g v_p(C_{\rm int})\)。规范态理想等式给
\[
 s_m=v_\kappa(h_m)=pM_m-g,\qquad s_m\equiv1-2^m\pmod g.             \tag{39}
\]
在模型 (12) 取 \(z=(1-y^p)(H-2)/H\)，则 \(z=\Delta H(2-H)/N_1(H)\)，且正则微分 \(\omega_j=y^{j-1}dy/z\) 满足
\[
             p\,\omega_j=\frac{y^j}{N_2(H)}\,dH,\qquad 1\le j\le 2g.
                                                                    \tag{40}
\]
这是对 \(y^p=N_2/N_1\) 求导所得的精确等式。在 \(P_*\) 处取 \(y\) 趋于一的局部分支。\(\mu_p(F_v)=\{1\}\)，所以这个分支在 \(H=h_m\) 给出的正是 \(y_m\)。积分至 \(P_m\) 得
\(\langle\log[P_m-P_*],p\omega_j\rangle/h_m\equiv1\bmod\kappa\)。

为核对积分精度，令 \(H=\kappa^{g+1}u\)。\(N_i\) 及其倒数是常数项为一的整幂级数，且 \(\Delta H^2/N_1\) 的系数在 \((\kappa^{2g+1})\) 中。\((1+\Delta H^2/N_1)^{j/p}\) 的二项展开亦整，因为第 \(k\) 个二项系数的赋值至少为 \(-gk-gv_p(k!)\)，而 \(g v_p(k!)\le k/2\)。故 (40) 中 \(y^j/N_2\) 有整系数及常数项一。由 (39) 有 \(v_\kappa(u_m)\ge1\)。积分后再除以 \(h_m\)，各 \(k\ge1\) 次项的赋值至少为 \(k v_\kappa(u_m)-g v_p(k+1)>0\)。在这个开圆盘上，阿贝尔积分等于局部原函数之差。[开圆盘上的积分比较，§4](https://arxiv.org/pdf/1606.09618#page=33)

令 \(\sigma_j(\zeta_p+\zeta_p^{-1})=\zeta_p^j+\zeta_p^{-j}\)。把上述配对逐项施以 \(\sigma_j^{-1}\)，得到对实乘域线性的对数坐标 \(L_j\)，理由与 (34) 相同。各 \(\sigma_j\) 固定剩余域，且 \(\sigma_j^{-1}(\kappa)/\kappa\equiv j^{-2}\bmod\kappa\)。因此第 \(m\) 列除以 \(\kappa^{s_m}\) 后，其第 \(j\) 项在 \(\mathbf F_p\) 中等于
\[
        \overline{h_m/\kappa^{s_m}}\,(j^2)^{\,2^m-1}.               \tag{41}
\]
当 \(1\le j\le g\) 时，\(j^2\) 遍历所有非零平方。这个阶 \(g\) 循环群上的不同幂字符线性独立，故选出的列在 \(F_v\) 上独立，更在 \(F\) 上独立。共振要求 \(2^{n+1}\equiv1\bmod p\)，所以 \(n\ge d_2-1\)。从 \(2^0\) 到 \(2^{\lfloor\log_2g\rfloor}\) 模 \(g\) 互异，而 \(2^{\lfloor\log_2g\rfloor+1}\le p-1\)，故这些步均在首次可能共振之前，证 (38)。

**用全部正则微分区分重复的剩余类。** 写 \(g=2^a u\)，其中 \(u\) 为奇数。令 \(o=\operatorname{ord}_u(2)\)、\(o_3=\operatorname{ord}_{u/\gcd(u,3)}(2)\)，约定 \(\operatorname{ord}_1(2)=1\)。可把 (38) 加强为
\[
  L_p=a+o_3+o,\qquad \beta(n)=\min(n,L_p),\qquad
  [P_0-P_*],\ldots,[P_{\beta(n)-1}-P_*]
       \ \text{在实乘域上独立}.                                     \tag{41a}
\]
这里用到的是曲线上其余 \(g\) 个正则微分。对 \(1\le j\le g\)，\(\omega_j,\omega_{p-j}\) 有相同的实乘特征值。取
\[
  \eta_j=\frac{3p^2}{(2j-p)\Delta}(\omega_j-\omega_{p-j}).
\]
式 (40) 对两项都成立。写 \(Z=\Delta H^2/N_1\)。差商 \(p((1+Z)^{j/p}-(1+Z)^{(p-j)/p})/((2j-p)Z)\) 的常数项为一，代入 \(H=\kappa^{g+1}v\) 后系数整。事实上，第 \(k\ge1\) 个 \(Z\) 次幂的系数赋值至少为 \(-gk-gv_p((k+1)!)\)，而 \(g v_p((k+1)!)\le k/2\)。因此 \(\eta_j=3H^2(1+\cdots)\,dH\)，括号内为 \(v\) 的整系数幂级数。积分除以 \(h_m^3\) 后，常数项为一，高阶项的赋值至少为 \(k-gv_p(k+3)>0\)（\(p\ge7\)）。经 \(\sigma_j^{-1}\) 线性化，新行第 \(m\) 项的赋值为 \(3s_m\)，首项剩余为 \(\overline{h_m/\kappa^{s_m}}^{\,3}(j^2)^{3(2^m-1)}\)。

取前 \(\beta(n)\) 列。最早的 \(\min(\beta(n),a+o_3)\) 步中，\(2^m\bmod (g/\gcd(g,3))\) 两两不同。这是因为模数的 \(2\) 部分先区分前 \(a\) 步，随后奇数部分给出周期 \(o_3\)。余下至多 \(o\) 步的 \(2^m\bmod g\) 也两两不同。由字符独立性，前一组在新行中、后一组在 (41) 的旧行中各有一个首项子式非零。把两组行列合成方阵，按新行展开。若新行使用列集 \(I\)，该项的赋值至少为 \(\sum_m s_m+2\sum_{m\in I}s_m\)，第一项求和遍及所取的全部列。因 (39) 的 \(s_m\) 严格递增，只有把最早的各列配给新行才取得最低值；所选子式保证此项首项非零。故整个行列式非零，得到 (41a)。在剩余类已开始重复时，这个论证仍能证明新点独立。

**原圆分域内的有限下降检验。** 设 \(\pi=1-\delta,\ v\mid p,\ d_K=\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p)\)。写
\[
 V=\{a\in K^\times/K^{\times p}: v_{\mathfrak q}(a)=0\bmod p
                              \text{ 对所有 }\mathfrak q\nmid p\},
 \qquad I=\operatorname{loc}_v V .
\]
在 \(J[\pi]\) 的一个固定基下，用 \(\zeta_p\) 识别 Kummer 系数，令 \(\mathcal L_v\subset(K_v^\times/K_v^{\times p})^2\) 为 \(J(K_v)/\pi J(K_v)\) 的局部 Kummer 像。则有精确维数公式及必要不等式
\[
 \dim_{\mathbf F_p}\mathrm{Sel}_{\pi}(J/K)
       =2d_K+\dim_{\mathbf F_p}(I^2\cap\mathcal L_v)
       \ \ge\ 2+\beta(n).                                                \tag{42}
\]
其中等式对每个 \(p\ge7\) 都成立，不等式以 (37) 的 \(n\) 个连续实根为条件。

事实上 (37) 在 \(K\) 上的四个分支点为 \(H=1-\zeta_p^{\pm i}\)，\(i=1,2\)。记上方的点为 \(W_{\pm i}\)。两个差 \(W_i-W_{-i}\) 给出 \(J[\pi]\) 的有理基。它们被 \(\pi\) 杀掉；支撑在分支点上的主除子的函数是 \(y^k f(H)\)，在每一对共轭分支点的赋值模 \(p\) 相等。这迫使这两个差的任何关系的系数均为零模 \(p\)。由 \([p]\) 与 \(\pi^{p-1}\) 相伴及 \(\dim J=p-1\)，该核恰有 \(p^2\) 个点。四个分支截面在 \(p\) 外两两不交，零极点的重数为 \(\pm1\)，首项比 \(x_2/x_1\) 是单位。\(p\) 在这些素处可逆，循环覆盖的正规化光滑（在分支处以 \(y\) 或 \(1/y\) 为参数，其余处为有限 étale 覆盖）。故在 \(p\) 外的局部 Kummer 条件恰为不分歧条件。野素在 \(K\) 中唯一且为主，故 \(\ker(V\to I)\) 由类域论恰有维数 \(d_K\)。在野处取 \(\mathcal L_v\) 的逆像即得 (42) 的等式。[循环覆盖的显式下降，§§6、12–13](https://math.mit.edu/~poonen/papers/descent.pdf)

再看下界。若 \(r=\dim_F(J(F)\otimes\mathbf Q)\)，则 \(\dim_K(J(K)\otimes\mathbf Q)=r\)。复共轭为半线性对合，\(\delta-\delta^{-1}\) 在有理点空间上可逆且交换正、负子空间，所以两者恰由 \(F\) 扩标量得到。自由部分在 \((1-\zeta_p)\) 处为秩 \(r\) 的格，有理挠群上 \(\pi\) 的核与余核等大。因此 \(\dim J(K)/\pi J(K)=r+2\)。由全局 Kummer 单射及 (41a) 得 (42) 的不等式。

于是，只要 (42) 等式右侧小于 \(2+\beta(d_2-1)\)，固定标签对的首个失败就一定在首次可能的共振以前，实际补数在野处非零，§9.2 的非阿贝尔扩张随之出现。若还能排除该坐标产生的扩张，就得到该指数的第二情形。此处的算术输入已降至原域的普通类群及唯一野素的一次局部交。一般指数上这个交的统一上界和实际非阿贝尔扩张的排除仍待证明。

<a id="complement-at-persistent-primes"></a>

**同一条链在剩余素支撑上的约束。** 设 \(S_m\) 由 \(F\) 的野素和当前高因子 \(J_{0,m}\) 的素支撑组成，记 \(R_{S_m}\subset R\) 为在 \(S_m\) 上方各素局部为零的实根式。置 \(q_m=N_2(h_m)/N_1(h_m),\ w_m=q_m-1,\ a_m=2^{m+1}-1\bmod p\)。对每个可达态，包括未能开根的末态，均有
\[
      [q_m]_{\mathfrak l}=0,\qquad [w_m]_{\mathfrak l}=a_m E_{\mathfrak l}
          \quad(\mathfrak l\text{ 位于 }S_m\text{ 上方}).              \tag{43}
\]

野处的等式见 §9.1。现取非野 \(\mathfrak l\mid J_{0,m}\)。由 \(X_{k+1}=J_{0,k}^2\)，它也属于所有此前的高支撑。在每个这样的态，\(h_k\) 有正赋值，两坐标约去共同理想后均为单位，故 \(N_i(h_k)\equiv1\bmod\mathfrak l\)。在整数起点 \(A^p+B^p=C_{\rm int}^p,\ p\mid C_{\rm int}\) 上，\(\mathfrak l\) 整除 \(A+B\) 和 \(C_{\rm int}\)。因 \(B-C_{\rm int}\) 与其圆分余因子互素，\(B-C_{\rm int}\) 是带符号的整数 \(p\) 次幂，所以 \(B\) 在 \(\mathfrak l\) 局部是 \(p\) 次幂。整数分解还给 \([A+B]=-[p]\)，从而 \([h_0]_{\mathfrak l}=-[p]_{\mathfrak l}\)。用 \(w_k=\Delta h_k^2/N_1(h_k)\) 及 \([\Delta]=E+2[p]\)，得 \([w_0]_{\mathfrak l}=E_{\mathfrak l}\)。若 \(k<m\)，后继仍在高支撑，故 \(y_k\equiv1\bmod\mathfrak l\)，并有 \((y_k^p-1)/(y_k-1)\equiv p\bmod\mathfrak l\)。由于 \(h_{k+1}=1-y_k\)，这给 \([h_{k+1}]_{\mathfrak l}=[w_k]_{\mathfrak l}-[p]_{\mathfrak l}\)，继而 \([w_{k+1}]_{\mathfrak l}=E_{\mathfrak l}+2[w_k]_{\mathfrak l}\)。主单位在这些剩余特征处可开 \(p\) 次根，证 (43)。

这给非共振失败一个只涉及阿贝尔类群的二择一结论。令 \(T=F(\sqrt[p]\epsilon)\)，取实根，\(\mathrm{Cl}_{S_m}(L)\) 表示 \(L\) 的普通类群模掉 \(S_m\) 上方的素理想类，\(d_p\) 表示模 \(p\) 维数。第一次无根若在 \(a_m\ne0\) 处发生，则至少有
\[
 \begin{split}
 & [q_m],\ [w_m]-a_m E\ \text{在 } R_{S_m}\text{ 中线性独立},\\
 &\hspace{12mm}\text{或}\quad
 d_p\mathrm{Cl}_{S_m}(T)\ \ge\ d_p\mathrm{Cl}_{S_m}(F)+1 .
 \end{split}                                                        \tag{44}
\]
第一个可能性指定了两件实际元素。在整数首步，若 \(U=U_{1,0}\)，它们恰为 \((\sigma_2-1)U,-U\)，所以可以直接检验在 \(U\) 的共轭张成空间中是否独立。

为证 (44)，由 §9.1 及 (43) 两类皆在 \(R_{S_m}\)，且 \([q_m]\ne0\)。若相关，则 \(E\) 属于 \([q_m],[w_m]\) 的张成空间。§9.2 的真实补数扩张 \(N_0/K\) 的阿贝尔化域为 \(K(\sqrt[p]{q_m},\sqrt[p]{w_m})\)，故含 \(Q\)，而 \(Q\ne K(\sqrt[p]{q_m})\)。由 §9.2，\(H=\mathrm{Gal}(N_0/Q)\cong\mathrm{UT}_3(\mathbf F_p)\)。这个扩张还在 \(S_m\) 上方全部素处分裂。事实上，非野高素处 \(q_m\equiv1\)，三阶块构造在各分支的局部根式类均为 \([w_m]_{\mathfrak l}\) 的倍数；由 (43) 在 \(Q\) 内同时消失。[三阶块在高素的分支计算，§6](SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)

写 \(G=\mathrm{Gal}(N_0/K)\)。取固定所选实根的复共轭 \(c\)；三阶块构造在 \(c\) 下稳定。\(c\) 在 \(G/G'\) 上为负恒等，因为两个首层根式均为实。于是它在交换子线 \(G'/[G,G']\) 上为正恒等，且 \([H,H]=[G,G']\)。由于 \(p\) 奇，这条线在 \(H/[H,H]\) 中有 \(c\)-稳定补，给出一个 \(c\)-不变的非零字符。它降为 \(T\) 的循环 \(p\) 次扩张，处处不分歧且在 \(S_m\) 上方全分裂，因为 \([Q:T]=2\)。又 \(G\rtimes\langle c\rangle\) 没有阶 \(p\) 商，故 \(N_0\) 与 \(F\) 的初等阿贝尔 \(p\)-类域线性无交。所得字符独立于由 \(F\) 拉回的全部标记类域字符，得 (44)。[复共轭与字符下降，§§5–6](SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)

合并 (42) 与 (44)，若前者已排除抵达首次共振，且对其前可达态能排除 (44) 中的两项，则该指数第二情形成立。这个充分条件只需阿贝尔算术。高支撑可以为空，此时 (44) 只标记野素。对第一情形，整数起点不具备 (39) 的正深度，这条连续根论证不适用。

若只需一个与高素支撑无关的判据，可在 (44) 的第二项中只标记 \(v\)。上段构造的字符与从 \(F\) 的整个普通 \(p\) 类域拉回的字符独立，而 \(F\) 的野素为主，在该类域中已分裂。因此，两实际类相关时必有 \(d_p\mathrm{Cl}_{\{v\}}(T)\ge d_p\mathrm{Cl}(F)+1\)。特别地，若 \(\dim R\le1\) 且 \(d_p\mathrm{Cl}_{\{v\}}(T)\le d_p\mathrm{Cl}(F)\)，则所有共振前的失败一次排除。这两个群都只依赖于 \(p\)；\(\dim R>1\) 时仍可保留 (44) 的两个指定元素。

<a id="wild-character-projection"></a>

**式 (42) 的整体输入与一批已确定的局部方向。** 记 \(\omega(\sigma_a)=a\bmod p\)，设 \(d_j=\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p)^{(\omega^j)}\)，下标模 \(p-1\)。令 \(u_j=1\) 当 \(j=0,1\) 或 \(j\) 为非零偶权，其余取零。则局部化像 \(I\) 已由普通类群的字符重数完全确定：
\[
 \dim I^{(\omega^j)}=u_j+d_j-d_{1-j},\qquad
 I^{(\omega^0)}=\langle[p]\rangle,\quad I^{(\omega)}=\langle[\zeta_p]\rangle.       \tag{45}
\]
这里 \(\omega^0\) 为平凡字符。除 \(0,1\) 外，局部幂类每个字符空间都是一维。故对每一对非平凡偶权 \(j\) 及其配对奇权 \(1-j\)，(45) 恰好选中两条局部直线中的一条。

确实，给 \(V\) 的元素取 \(p\) 次理想根，有核为 \(p\)-单位模 \(p\) 次幂、商为 \(\mathrm{Cl}(K)[p]\) 的正合列。在各权内，后者与模 \(p\) 类群维数相同。Dirichlet 单位定理给非平凡偶权各一个单位维数，野素赋值给平凡权，\(\mu_p\) 给权一。核 \(\ker(V\to I)\) 是 \(\operatorname{Hom}(\mathrm{Cl}(K)/p,\mu_p)\)，故第 \(j\) 权维数为 \(d_{1-j}\)。平凡类群分量由到 \(\mathbf Q\) 的范数与次数素于 \(p\) 而为零，且 \([p]\) 当地非零，于是 \(d_1=0\)；\([\zeta_p]\) 当地亦非零。局部主单位除挠再取对数，其有理表示为正规表示，模 \(p\) 仍每权一次，因为 \(p-1\) 可逆。再计入赋值及 \(\mu_p\)，即得全部断言。

令 \(B\) 为局部 Kummer 像再投到 \(((K_v^\times/K_v^{\times p})/I)^2\) 的映射，以局部点群模 \(\pi\) 为定义域。则
\[
 \dim\mathrm{Sel}_\pi(J/K)=2d_K+2g+2-\operatorname{rank}B.                  \tag{46}
\]
事实上，\(\pi\) 在 \(J(K_v)\) 的核有阶 \(p^2\)，在 \(2g\) 个微分 \(y^{j-1}dy/z\ (1\le j\le2g)\) 上的特征值 \(1-\zeta_p^j\) 各有赋值一。于充分小的形式群对数格上用行列式求指数，再计入核，得局部余核维数 \(2g+2\)。

还可以直接证明一批方向在 \(B\) 的像中独立。对每个 \(p/2<k\le p-2\) 且 \(I^{(\omega^k)}=0\) 的整数 \(k\)，取 \(\ell=1-\zeta_p,\ H=\ell^{k+1}\)。因为 \(v_\ell(N_2/N_1-1)=2k>p\)，用对数除以 \(p\) 后再取指数，可在 \(K_v\) 取得近一的根 \(y\)。用 \(W_i-W_{-i}\) 的两个函数求值，正规化到 \(P_*\) 后得到
\[
 \left(\frac{1-H/(1-\zeta_p^i)}{1-H/(1-\zeta_p^{-i})}\right)_{i=1,2}.
                                                                        \tag{47}
\]
这些函数的除子是相应分支点差的 \(p\) 倍。用 Weil 配对对乘 \(p\) 的 Kummer 类求值，就得到这两个函数值。因 \([p]=\pi\,([p]/\pi)\)，两个求值经 \(\pi\) 的 Kummer 类分解。具体地，在 \(J[p]\) 上，\(\ker([p]/\pi)\) 的正交补是 \(\ker(1-\delta^{-1})\)，后者以这两个分支点差为基。故 (47) 给出 \(\pi\) 的完整两项坐标。固定配对基的变换同时保持 \(I^2\)。在 (47) 的两个坐标中，减一后赋值都恰为 \(k\)，首项分别为 \((-2/i)\ell^k\)。第 \(k\) 个单位分次带字符 \(\omega^k\)，且在 \(k<p\) 时该分次存活于局部幂类。按 \(k\) 递增排列，任何非零线性组合的最低分次因此不能属于 \(I^2\)。这就给出 \(\operatorname{rank}B\) 的一个已证下界，等于该区间内缺失字符的数目。逼出提前失败所需的是 \(\operatorname{rank}B>2d_K+2g-\beta(d_2-1)\)。式 (47) 已处理每个所述高权的一条方向；其余方向仍需证明。若 \(2d_K\ge2+\beta(d_2-1)\)，(42) 的总维数检验本身无法排除共振，应直接使用 (41) 的指定字符或 (35) 的指定轴。

<a id="integral-tangent-and-the-strict-cup-map"></a>

### 9.4 整数起点在野素处强迫的非分歧方向

以下取 \(p\ge23\)，\(S\) 由 \(K\) 的唯一野素与无穷处组成。记 \(U=\operatorname{Hom}(\mathrm{Cl}(K)/p,\mathbf F_p)\)，视为处处不分歧且在野素处分裂的字符。对幂类 \(a\) 写 \(\chi_a(\sigma)=\log_{\zeta_p}(\sigma\sqrt[p]a/\sqrt[p]a)\)。令
\[
 A=\frac{(3-\kappa)^2}{(4-\kappa)^4},\qquad
 B=(3-\kappa)^{-2},\qquad C=\frac{(3-\kappa)^2}{(2-\kappa)^4}.
\]
三个数均为实圆分单位。取 \(u_1,u_2\in U\)，杯积在 \(G_{K,S}\) 上用常值 \(\mathbf F_p\) 系数计算，定义
\[
 \mathcal C(u_1,u_2)=
 (\chi_A\smile u_1+\chi_B\smile u_2,\;
  \chi_B\smile u_1+\chi_C\smile u_2).                              \tag{48}
\]

**定理【本稿推导】。** 假设存在第二情形本原整数解，取整数起点的实际比 \(q=n_2/n_1\)。则 \(\chi_q\in U\)，在复共轭下取负，且必有
\[
 (u_1,u_2)\in U^2\setminus\{0\},\qquad
 \mathcal C(u_1,u_2)+2(-\chi_q\smile u_1,\ \chi_q\smile u_2)=0.    \tag{49}
\]
因此可以在第一次决定 \(q\) 能否开根之前排除反例。一个只依赖于 \(p\) 的充分条件是，令 \(Z=\langle u^-\smile v:u^-\in U^-,\,v\in U\rangle\)，将 (48) 的两项都投到 \(H^2(G_{K,S},\mathbf F_p)/Z\) 后所得映射为单射。保留 (49) 中同一个 \(\chi_q\) 给出更强的检验。

**保留实际坐标。** 原整数记为 \(a,b,c_0\)，其中 \(a^p+b^p=c_0^p,\ p\mid c_0\)。用参数 \(s=H/(2-H)\)，于是 \(H=2s/(1+s)\)，并写 \(b_i=4x_i-1\)。曲线 (37) 为 \(y^p=(1+b_2s^2)/(1+b_1s^2)\)。因为 \(p\nmid b-a\)，且 \(v_p(a^p+b^p)=v_p(a+b)+1\)，实际点 \(s_0=(a+b)/(b-a)\) 的深度是 \(d=v_p(s_0)=p v_p(c_0)-1\)。在 \(p\) 外，各圆分因子互素且乘积为 \(c_0^p\)，故范数比 \(q\) 的赋值均为 \(p\) 的倍数。在野处 \(q-1=(b_2-b_1)s_0^2/(1+b_1s_0^2)\) 的 \(\kappa\)-赋值为 \(2gd-1\)，对数除以 \(p\) 可取根。因为 \(q\) 为实，\(\chi_q\in U^-\)。取实际扭曲
\[
  qY^p=(1+b_2s^2)/(1+b_1s^2),\quad P=(s_0,1),\quad
  D=[P-\iota P],\quad \iota(s,Y)=(-s,Y).                          \tag{50}
\]
\(\iota\) 为超椭圆对合。除子类 \(D\) 定义在 \(F\)，无需假设 \(q\) 在 \(F\) 开根。扭曲在 \(K_v\) 与 (37) 同构，在 \(p\) 外通过将 \(q\) 局部缩放成单位与 (42) 有相同的良约化证明。

**野处的整除精度。** 在未扭曲曲线的 \(s=0,\ y=1\) 分支写 \(D(s)=[P(s)-P_*]\)。局部同构把 (50) 的 \(D\) 送到 \(2D(s_0)\)，因为 \(\iota\) 固定 \(P_*\) 并在雅可比上取负。取 \(c_*=\lceil(g+2)/2\rceil\)。若 \(s=p^h t\in F_v\)，\(h\ge0,\ r=v_\kappa(t)\le g\)，且 \(3(r-c_*)\ge g+1\)，则存在 \(Z_t\in J^1(F_v)\) 使
\[
 D(s)=p^h(D(t)+p Z_t).                                             \tag{51}
\]
这里 \(J^1\) 指 Néron 模型约化到零的子群。为证 (51)，置 \(s=\kappa^{c_*}v_0,\ y=1+\kappa^{2c_*-1-g}w\)，并将方程减一后除以 \(p\kappa^{2c_*-1-g}\)。关于 \(w\) 的一次系数为一，高次系数模 \(\kappa\) 为零。右侧为 \((b_2-b_1)\kappa^{2c_*}v_0^2/(p\kappa^{2c_*-1-g}(1+b_1\kappa^{2c_*}v_0^2))\)，在原点整。故得到光滑整邻域，参数为 \(v_0\)。Abel–Jacobi 映射由 Néron 映射性质延拓。对任一整不变微分，对数坐标为 \(\sum_{k\ \mathrm{odd}}a_k v_0^k/k\)，\(a_k\) 整；奇性来自 \(\iota\)。在 \(v_\kappa(t)=r\) 处，\(k\ge3\) 的项赋值至少为 \(k(r-c_*)-g v_p(k)\ge g+1\)。这里 \(p\ge7\)，且 \(gv_p(k)\le(k-1)/2\)。在 \(p^{-h}\log D(s)-\log D(t)\) 中一次项抵消，差属于 \(p\kappa\mathcal O_{F_v}^{p-1}\)。形式对数在 \(J^1(F_v)\) 与 \(\kappa\mathcal O_{F_v}^{p-1}\) 之间为同构：积分求对数时总次数 \(k\) 至多损失 \(v_\kappa(k)\)，因 \(g<p-1\)，线性恒等项以外在该格上构成严格压缩。这给出 (51)。对原点取 \(h=d-1,\ t=s_0/p^{d-1}\)，有 \(r=g\)，所需不等式对 \(g\ge11\) 成立。

**一个全局幂类不能给出的局部值。** 令 \(c_i=(1+\zeta_p^i)/(1-\zeta_p^i)\) 及 \(\ell=1-\zeta_p\)。归一化下降函数 (47) 在 \(D(t)\) 上为 \(f_i(t)=(1-c_it)/(1+c_it)\)。恒等式 \(2c_2=c_1+c_1^{-1}\) 给出
\[
 \frac{f_1(t)}{f_2(t)^2}-1
 =\frac{2c_1^{-1}t-2c_1c_2^2t^3}{(1+c_1t)(1-c_2t)^2}.           \tag{52}
\]
当 \(v_\kappa(t)=g\) 时，右侧的 \(\ell\)-赋值恰为 \(p\)。此深度的非零类生成 \(K_v\) 的不分歧 \(p\) 次扩张。事实上，对 \(1+\ell^p a_0\)（\(a_0\) 为单位）将根写作 \(1+\ell z\)，约化得 \(z^p-z=\bar a_0\)，在 \(\mathbf F_p\) 上不可约且可分；由 Wilson 定理 \(p/\ell^{p-1}\equiv-1\bmod\ell\)。这个类不能属于 (42) 的 \(I\)，因为任何这样的全局类都给出处处不分歧的阿贝尔扩张，而主野素在其中必须分裂。取平方仍非零。由 (51)，(50) 的局部 \(p^{d-1}\) 次除点可选成 \(Y_v=2(D(t)+p Z_t)\)，其 \(\pi\)-Kummer 两坐标的上述组合就在这条非分歧直线上。

**除点的挠歧义。** 在 (50) 的雅可比 \(J_q\) 上，记 \(T_i=W_i-W_{-i}\)，标签与 (42) 相同。\(J_q[\pi]\) 仍以 \(T_1,T_2\) 为 \(K\)-有理基。用 (47) 的两函数分别求值于这两个挠点，所得列组成的矩阵为
\[
       \begin{pmatrix}Aq^{-2}&B\\ B&Cq^2\end{pmatrix}
       \quad\bmod K^{\times p}.                                    \tag{53}
\]
例如记 \(t_i=(1-\zeta_p^i)(1-\zeta_p^{-i})\)，\(e_1=-1,e_2=1\)。异标签给交比 \(t_1/t_3\)。同标签处以 \(Y^{e_i}\) 为均匀参数，取首非零系数之比，得到 \(t_1t_3/((x_2/(q x_1))^{2e_i}t_{2i}^2)\)。代入 \(t_2=\kappa(4-\kappa)\)、\(t_3=\kappa(3-\kappa)^2\)、\(t_4=t_2(2-\kappa)^2\)，即得 (53)。这些求值是同源 Weil 配对的坐标。[分支除子及函数求值，Poonen–Schaefer §§6–9](https://math.mit.edu/~poonen/papers/descent.pdf)

在野处 \(q\) 可开根。(53) 两列的局部类线性独立。将各项在 \(\kappa=0\) 的有理单位常数除去，对形式对数取一次及二次系数，分别得
\[
  \tfrac13\begin{pmatrix}1&2\\2&4\end{pmatrix},\qquad
  \begin{pmatrix}1/72&1/9\\1/9&7/18\end{pmatrix}.
\]
有理单位的主单位部分属于 \(1+(\kappa^g)\)。实单位若在 \(K_v\) 为 \(p\) 次幂，在 \(F_v\) 也为 \(p\) 次幂，其主单位部分为 \(1\bmod\kappa^{g+1}\)。第一矩阵的核由 \((-2,1)\) 张成，第二矩阵作用于它的第一项为 \(1/12\)。故没有非零的 \(T\in J_q[\pi]\) 在当地再被 \(\pi\) 整除，整个当地 \(\pi\)-幂挠群正是这个全局挠群。

现在 \(D\) 不可能在 \(J_q(K)\) 被 \(p^{d-1}\) 整除。否则全局除点与 \(Y_v\) 之差是上述全局挠点，其函数坐标已在 \(I^2\)，这与 (52) 矛盾。因 \(p\) 与 \(\pi^{p-1}\) 相伴，可取最大的 \(j<(p-1)(d-1)\) 使 \(D=\pi^j V\)，\(V\in J_q(K)\)。在野处以 (51) 的除点比较，从 \(V\) 减去一个被 \(\pi^j\) 杀掉的全局挠点，可使它当地被 \(\pi\) 整除。在整体上它仍不能被 \(\pi\) 整除，否则违反 \(j\) 的极大性。因此它的 \(\pi\)-Kummer 类非零，在 \(v\) 为零，在 \(p\) 外因良约化而不分歧。在基 \(T_i\) 下这给出所需的非零 \((u_1,u_2)\in U^2\)。

最后该类来自全局点，故提升到 \(H^1(G_{K,S},J_q[\pi^2])\)。取 \(T_i\) 的 \(\pi\) 次原像，伽罗瓦差是 (53) 的两列，在值域使用两个函数坐标。在短正合列 \(0\to J_q[\pi]\to J_q[\pi^2]\xrightarrow{\pi} J_q[\pi]\to0\) 中，连接类就是这些列与输入基坐标 \(u_i\) 的杯积之和。因 \(J_q[\pi^2]\) 被 \(p\) 杀掉，可取 \(\mathbf F_p\)-线性截面；改变杯积的整体符号不影响消失。连接类为零恰得 (49)。值域可用普通类群计算，\(H^2(G_{K,S},\mathbf F_p)\simeq(\mathrm{Cl}(K)/p)\otimes\mu_p^{-1}\)，因为仅有一颗有限标记素，且为主。[限制分歧的杯积与普通类群，McCallum–Sharifi §2](https://www.math.ucla.edu/~sharifi/pairing.pdf#page=4)

<a id="wild-boundary-of-the-division-point"></a>

**保留除点的野素信息。** 记 \(\partial_v:H^1(K_v,\mathbf F_p)\to H_c^2(G_{K,S},\mathbf F_p)\) 为局部化正合列的边界，逐坐标使用。令
\[
 b_v=\partial_v(\chi_{f_1(p)},\chi_{f_2(p)})\ne0,\qquad
 \widetilde{\mathcal C}_q(u)_i
   =\sum_{j=1}^2\chi_{M_{ij}(q)}\smile\widetilde u_j ,
 \quad M(q)=\begin{pmatrix}Aq^{-2}&B\\B&Cq^2\end{pmatrix}.
\]
\(\widetilde u_j\) 是 \(u_j\) 唯一的紧支撑提升，因为 \(S\) 只有一颗有限素，常值系数的整体与该局部零次上同调相同，而各复素处的 Tate 修正上同调为零。上面构造的同一个非零 \(u=(u_1,u_2)\) 满足更强的条件
\[
           \widetilde{\mathcal C}_q(u)\in\mathbf F_p b_v .           \tag{54}
\]
取 \(\widetilde Z=\langle r\smile\widetilde w:r\in U^-,\ w\in U\rangle\)。若未扭曲的 \(\widetilde{\mathcal C}_1\) 投到商空间 \(H_c^2(G_{K,S},\mathbf F_p)^2/(\widetilde Z^2+\mathbf F_p b_v)\) 后为单射，该指数的第二情形成立。这个检验只涉及原圆分域和一条由 \(p\) 决定的局部直线。

为证 (54)，写 \(m=(p-1)(d-1)\)，沿用上文最大除数 \(j<m\) 及修正后的 \(V\)。若 \(m-j\ge2\)，\(V\) 当地可被 \(\pi^2\) 整除，二层 Kummer 类有紧支撑提升，故 (54) 的左侧为零。若 \(m-j=1\)，一处当地 \(\pi\) 次除点是 \((p/\pi^{p-1})^{d-1}Y_v\)。其一层 Kummer 类映到 \(V\) 的当地二层类。在紧支撑局部化序列中取边界，所得即为 (54) 左侧，至多差一个整体符号；这也可由映射锥中整体二层提升的局部限制直接读出。另选除点只加 (53) 的全局列，边界不变。圆分单位 \(p/\pi^{p-1}\) 在一层核上取非零标量。又因 \(t/p\in\mathbf Z_p^\times\)，两项 \(f_i(t)\) 的当地幂类都是 \(\overline{t/p}\,[f_i(p)]\)；将两边的线性项相减后已落在 \(1+(\ell^{p+1})\)，该群由当地 \(p\) 次幂组成。式 (52) 证明 \(b_v\ne0\)，于是此时 (54) 左侧在所列直线上非零。[紧支撑序列及对偶，Milne 第二章](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf#page=184)

实际计算 (54) 时，在 \(0,2\) 以外的任何纯权 \(z\in V_{\rm virt}\) 上均可把右侧取零，这里 \(V_{\rm virt}\) 指 (42) 前的全局虚单位空间。两项 \(f_i(p)\) 都被复共轭取逆，且从第 \(p-2\) 个单位分次开始。因此可能的权只有 \(-1,1\)，当地 Hilbert 配对取值于权一的 \(\mu_p\)。由对偶，反例的同一个 \(u\) 必须使每行 \(\sum_j u_j((z,M_{ij}(q))_S)\) 为零。这里在 \(\mathrm{Cl}(K)/p\) 坐标上取 Artin 字符，所有行均使用同一个实际 \(q\)。在权 \(0,2\) 处须保留同一个局部标量；特别是 \([p]\) 在 (52) 的非分歧线上取非零值。[紧支撑与理想类的配对，§9.1](#two-fixed-radicals-for-descent)

**普通杯积的限制。** 取任意 \(u\in U\) 和全局虚单位 \(z\)。在固定 \(\zeta_p\) 后，\(\chi_z\smile u\) 的理想类坐标属于 \(\ker u\)。事实上，若 \(u\ne0\)，它给出处处不分歧、在野处分裂的循环域 \(L/K\)。McCallum–Sharifi 的范数公式把这个坐标写成从 \(L\) 下来的理想范数（至多差符号），故在 \(L/K\) 的 Artin 映射下为零。**当 \(d_K=1\) 时普通式 (49) 自动成立。** 这解释了为何单看普通类群的一项杯积没有判别力；此时 (54) 仍保留指定局部直线，且 \(U\) 为一维使 \(r\smile\widetilde w=0\)。后者可用两字符乘积的一半作余边界，因它们在野处均为零。项目已有的一维实根式严格下降另见原证明。[McCallum–Sharifi 定理 2.4 及第五节末的范数说明](https://www.math.ucla.edu/~sharifi/pairing.pdf#page=8) · [一维实根式的严格下降](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

<a id="two-independent-class-characters"></a>

总秩 \(r=\dim_{\mathbf F_p}(\operatorname{Cl}(K)/p\operatorname{Cl}(K))\) 至多五时，两种情形均由六方向定理及第一情形的类秩界覆盖。秩二另有独立杯积证明。式 (55) 给出另一条充分判据。一般剩余分支须有 \(r\ge6\)。[六方向定理](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [秩二证明](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

**普通 \(p\)-类秩为二时的一项可检测配对。** 设 \(\mathrm{Cl}(K)/p\) 的两个权为 \(\nu_1,\nu_2\)，允许相等。设 \(j\equiv\nu_1+\nu_2\bmod(p-1)\) 为偶权且 \(j\ne0,2\)。取 \(U\) 的任意基 \(u,v\)，记 \(\theta_j=e_j[1-\zeta_p]\)，用固定的 \(\zeta_p\) 读出普通杯积的理想类坐标 \(\mathrm{cl}\)。第二情形反例必有
\[
                 v\bigl(\mathrm{cl}(\chi_{\theta_j}\smile u)\bigr)=0 .
                                                                    \tag{55}
\]
此处由另一条独立的字符读数。若该数非零，就能在整数起点排除整个第二情形。

对任一虚单位 \(z\)，上段范数公式表明 \((u,v)\mapsto v(\mathrm{cl}(\chi_z\smile u))\) 交替。若 \(\chi_z\) 本身也属于 \(U\)，杯积的反交换性使所得三线性式在三个变量上都交替，故在二维 \(U\) 上恒零。于是普通式 (49) 的两项扭曲修正在这里都消失。每个圆分单位给出的交替式都是同一个非退化面积形式的标量倍数。按字符等变性，只有单位的 \(j\) 分量可能给出非零标量：在特征基下两字符的权为 \(-\nu_1,-\nu_2\)，而理想类与常值二次上同调之间差权一扭曲。

为证 (55)，用不同标签 \(a,b\in\mathbf F_p^\times/\{\pm1\}\) 替换 \(1,2\)，分母标签为 \(a\)。式 (50)–(51) 仍成立，因为 \(v_\kappa(x_b-x_a)=-1\)。取整数标签代表。在 (52) 改取 \(f_a^a/f_b^b\)；当 \(v_\kappa(t)=g\) 时它减一仍有 \(\ell\)-赋值 \(p\)。具体地，用 \(X\) 表示 \(\log(1+(\zeta_p-1))\) 到七次的**截断多项式**。此处只用有限幂级数作模 \(\ell^5\) 的计算。展开得 \(i c_i=-2/X-i^2X/6+O(\ell^3)\)，于是 \(v_\ell(a c_a-b c_b)=1\)，而两函数乘积展开的二次及更高项赋值均大于 \(p\)。

一般标签的挠点矩阵对角项为 \(t_{b-a}t_{b+a}/((x_b/(q x_a))^{2e_i}t_{2i}^2)\)，异标签项为 \(t_{b-a}/t_{b+a}\)，其中 \(i=a,b,\ e_a=-1,e_b=1\)。为同时核对当地挠点与全局权，令 \(M_j(a,b)\) 表示对这个矩阵去掉 \(q\)、改用幂类加法、再将每个 \([t_i]\) 换为 \(i^j\) 所得矩阵。写 \(X_a=a^j,\ X_b=b^j,\ y=(b-a)^j,\ z=(b+a)^j,\ c=2^j\)，则
\[
 M_j(a,b)=
 \begin{pmatrix}
 y+z+2(X_a-X_b)-2cX_a & y-z\\
 y-z & y+z-2(X_a-X_b)-2cX_b
 \end{pmatrix}.                                                     \tag{56}
\]
在野处，\(\log(t_i/(-i^2X^2))=i^2 X^2/12-i^4 X^4/1440+O(\ell^5)\) 按同一截断解释。各矩阵项内的 \(X^2\) 公因子相消，故检验两列独立可用 \(M_2,M_4\)。前者是 \(-4(a,b)^{\mathsf T}(a,b)\)，后者将 \((-b,a)^{\mathsf T}\) 送至 \(20ab(a^2-b^2)(a,b)^{\mathsf T}\ne0\)。这给出每对标签所需的同一当地挠群结论。因此 (49) 的证明适用于每对标签。

由 \(e_j[t_i]=2i^j\theta_j\)，(49) 的四个块等于 \(M_j(a,b)\) 的相应系数乘 \(2\,v(\mathrm{cl}(\chi_{\theta_j}\smile u))\) 和上述非退化交替形式。若 (55) 失败，任何一对使 \(M_j(a,b)\) 可逆的标签均排除 (49)。

取 \(a=1,\ b=T\)。行列式的四分之一为
\[
 D_j(T)=(T^2-1)^j-\tfrac{2^j}{2}(1+T^j)((T-1)^j+(T+1)^j)
       +(2^j-1)(1+T^{2j})+(1+(2^j-1)^2)T^j .                       \tag{57}
\]
它在 \(0,\pm1\) 为零。若在其余标签也为零，模 \(T^p-T\) 的余式恒为零。对于 \(\max(0,2j-(p-1))<2r<j\)，没有高次项能折回到 \(T^{2r}\)，故 \((-1)^r\binom jr=2^j\binom j{2r}\)。当 \(\min(j,p-1-j)\ge6\) 时，区间内有两个连续的 \(r\)。将两式相除得到
\((j-2r)(j-2r-1)+2(j-r)(2r+1)=j(j+1)=0\bmod p\)，矛盾。端点 \(j=4,p-3,p-5\) 分别用固定标签 \(T=2,3\)。在这两个标签处三个指数可按 \(4,-2,-4\) 计算（即在负指数处用各非零底数的逆元）；两有理值的既约分子公因数依次为 \(3600,5,175\)，均与 \(p\ge23\) 互素。故至少一对标签的行列式非零，(55) 得证。对于 \(j=2\)，(56) 对所有标签确为秩一；上述可逆性论证到此为止。总秩二的既有证明用第七层 Kummer 插值和圆分杯积的逐权生成排除了第二情形，涵盖上述特殊权。这里的可逆性只决定式 (55) 何时可用。第一情形没有 (50) 使用的正初始深度。

<a id="one-character-for-all-denominators"></a>

**同一对整数坐标给出的全部扭曲。** 这里不限制普通类群的秩。记 \(\Sigma=\mathbf F_p^\times/\{\pm1\}\)、\(g=|\Sigma|\)，取 \(\sigma_i(\zeta_p)=\zeta_p^i\)。整数坐标给 \(n_i=\sigma_i n_1\)。所有 \(n_1/n_i\) 的 Kummer 字符都属于 \(U^-\)。令
\[
 r_*=\frac1g\sum_{i\in\Sigma}\chi_{n_1/n_i}\in U^-,
 \qquad
 \chi_{n_b/n_a}=(b\sigma_b-a\sigma_a)r_* .                         \tag{58}
\]
事实上，\(\chi_{\sigma_i z}=i\,\sigma_i\chi_z\)，而 \(i\sigma_i\) 在 \(U^-\) 上与代表的符号无关。对平均式分别作用 \(b\sigma_b\) 和 \(a\sigma_a\)，减去后两个分母和因标签置换而抵消，便得 (58)。

对每对不同标签 \(a,b\)，用其扭点矩阵及 \(b_{ab}=\partial_v(\chi_{f_a(p)},\chi_{f_b(p)})\) 写出式 (54)。上文 \(f_a^a/f_b^b\) 的赋值计算给出 \(b_{ab}\ne0\)。对任意候选 \(r\in U^-\)，将矩阵杯积中的扭曲字符取为 \((b\sigma_b-a\sigma_a)r\)，并在目标中商去 \(\mathbf F_p b_{ab}\)，记所得映射为 \(L_{ab}(r)\)。这些映射的系数对 \(r\) 都是仿射线性的。反例迫使**同一个** \(r_*\) 满足
\[
     \operatorname{rank} L_{ab}(r_*)<2\dim U
          \quad\text{对每对不同的 }a,b\in\Sigma .                    \tag{59}
\]
核中的非零向量可以随标签对变化。故要在给定 \(p\) 上排除整个第二情形，只须证明对每个 \(r\in U^-\) 总有一对标签使 \(L_{ab}(r)\) 单射。等价地，这些矩阵的满列阶子式在 \(U^-\) 上没有公共零点。还可只取 \(a=1\)，并在 \(b\) 与 \(b^{-1}\) 中任选一个。把两个标签同乘 \(c\)，矩阵中的字符和野素边界向量同时经 \(c\sigma_c\) 变换，输入经 \(\sigma_c\) 变换，故秩不变。交换标签使 \(q\) 取倒数，并同时交换扭点矩阵的两行和两列。选择标签的相反代表也只改变相应基向量的符号。对一般非正则 \(p\)，排除公共零点仍是待证的算术步骤。

<a id="ordinary-class-generation-at-the-integral-point"></a>

**用普通理想类表述最后一步。** 记 \(A_K=\mathrm{Cl}(K)/p\)、\(V=H^1(G_{K,S},\mu_p)\)。对固定的 \(a,b,r\)，写 \(m_{ij}\in V\) 为上述扭点矩阵的幂类，\((z,m)_S\in A_K\) 为固定 \(\zeta_p\) 后的杯积理想类坐标。对 \(z=(z_1,z_2)\in V^2\) 置
\[
 \begin{aligned}
 E_{ab,r}(z)_j&=(z_1,m_{1j})_S+(z_2,m_{2j})_S,\\
 \lambda_{ab}(z)&=\langle\chi_{f_a(p)},z_1\rangle_v+
                         \langle\chi_{f_b(p)},z_2\rangle_v,\qquad
 z^\circ=(a[p],-b[p]).
 \end{aligned}
\]
这里局部配对取值于 \(\mathbf F_p\)。上文的赋值计算表明 \(f_a(p)^a/f_b(p)^b\) 给出非零不分歧字符，而 \(v_\ell(p)=p-1\)。故 \(\lambda_{ab}(z^\circ)\ne0\)。于是有精确等式
\[
 \operatorname{rank}L_{ab}(r)=
 \dim_{\mathbf F_p}\left\langle
 E_{ab,r}(z)-\frac{\lambda_{ab}(z)}{\lambda_{ab}(z^\circ)}E_{ab,r}(z^\circ)
                   :z\in V^2\right\rangle .                         \tag{60}
\]
事实上，紧支撑对偶将对 \(b_{ab}\) 的求值识别为 \(\lambda_{ab}\)，将杯积矩阵的转置识别为 \(E_{ab,r}\)，后者至多差一个整体符号。因此商去野素直线后的对偶像正是 \(E_{ab,r}(\ker\lambda_{ab})\)。沿 \(z^\circ\) 投影到该核即得 (60)。这给出了可直接攻克的理想类生成问题：对每个共同参数 \(r\)，能否用一对分母使 (60) 中的元素张成 \(A_K^2\)？所需的唯一局部修正由有理元素 \(p\) 的两项给出。更具体地，在 \(W=\ker\lambda_{ab}\) 上要证 \(E_1(W)=A_K\)，并证 \(E_2(W\cap\ker E_1)=A_K\)，其中 \(E_j\) 是 \(E_{ab,r}\) 的第 \(j\) 个分量。这两项合起来等价于张成 \(A_K^2\)。已有逐权定理允许使用全部圆分单位配对，尚须把生成元放入这个固定分母对的两个像中。[紧支撑对偶与理想类坐标](#two-fixed-radicals-for-descent) · [逐权生成定理的假设和范围](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

<a id="one-character-from-the-full-denominator-orbit"></a>

### 9.5 同一轨道上的全部分母只留下一个类群字符

取 \(p\ge23,\ e=p-1,\ g=e/2\)，把 \(I=\{1,\ldots,g\}\) 视为非零剩余类模符号的代表。令 \(E_i\equiv i^{-2}\pmod p\)，选整数提升使 \(\sum_{i\in I}E_i=0\)；这是可行的，因为逆平方在平方子群上的和为零。取光滑射影曲线
\[
 \mathscr X:\quad y^p=R(s)=\prod_{i\in I}(1+(4x_i-1)s^2)^{E_i}
                        =\prod_{i\in I}N_i(H)^{E_i},\qquad
 H=\frac{2s}{1+s}.                                                   \tag{61}
\]
改变提升只把右侧乘以一个有理函数的 \(p\) 次幂。对第二情形的原整数点，\(R(s_0)=\prod_i n_i^{E_i}\) 的幂类在 \(\sigma_c\) 下乘以 \(c^2\)，因为 \(n_i=\sigma_i n_1\)。在 \(p\) 外其赋值均为 \(p\) 的倍数，野处各因子 \(1+(4x_i-1)s_0^2\) 均有局部根。因此该权二类的 Kummer 字符属于处处不分歧、在野处分裂的权一字符空间。其对偶是普通类群的权 \(-1\)，由 Herbrand 定理及 \(B_2=1/6\) 为零。于是 \(R(s_0)\in F^{\times p}\)；从 \(K\) 降到 \(F\) 用 \([K:F]=2\)。这使曲线 (61) 只依赖于 \(p\)，真实点 \(P\) 取 \(s=s_0\) 上唯一的实根。[Herbrand 定理的权指标](https://www.sas.rochester.edu/mth/sites/dinesh-thakur/BPCyclotomic.pdf#page=280)

**挠点与野素。** 写 \(B=(1-\iota)\operatorname{Jac}(\mathscr X)\)，其中 \(\iota(s,y)=(-s,y)\)。\(D=[P-\iota P]\in B(F)\)，因为 \((0,1)\) 被 \(\iota\) 固定。用 \(\delta(y)=\zeta_p y,\ \pi=1-\delta\)。两重商的基参数为 \(s^2\)，在其上循环覆盖有 \(g\) 个分支点；原覆盖有 \(2g\) 个，二者在无穷远均不分歧。Riemann–Hurwitz 给 \(\dim B=g(p-1)/2\)。在 \(H_i=1-\zeta_p^i\) 上方记分支点 \(W_i\)，则 \(T_i=[W_i-W_{-i}]\ (i\in I)\) 构成 \(B[\pi]\) 的有理基。确实，分支点上支撑的主除子由 \(y^k f(H)\) 给出，故在 \(W_{\pm i}\) 的赋值模 \(p\) 相等。两个相反系数给出独立性，而 \([p]\) 与 \(\pi^{p-1}\) 相伴给出核的阶 \(p^g\)。取反变部分时 \(2\) 可逆，故 (47) 的 Weil 配对论证给出完整的 \(g\) 个函数坐标 \(f_i(s)\)。在 \(p\) 外，分支截面两两不交、分歧指数为可逆的 \(p\)，循环覆盖及 \(B\) 有良约化。[循环覆盖上的分支点与配对，Poonen–Schaefer §§6–9](https://math.mit.edu/~poonen/papers/descent.pdf)

用幂类加法并写 \(t_i=(1-\zeta_p^i)(1-\zeta_p^{-i})\)。在 \(T_j\) 上评价第 \(i\) 个函数得到矩阵
\[
 \begin{aligned}
 m_{ij}&=[t_{i-j}]-[t_{i+j}] &&(i\ne j),\\
 m_{ii}&=-2[t_{2i}]+E_i^{-1}
 \left(2\sum_lE_l[t_l]-\sum_{l\ne i}E_l([t_{i-l}]+[t_{i+l}])\right).    \tag{62}
 \end{aligned}
\]
对角公式可在 \(H_i\) 处直接算。设 \(y^p=(H-H_i)^{E_i}d_i(H)\)，\(d_i(H_i)\ne0\)，取 \(kE_i+np=1\)，则 \(y^k(H-H_i)^n\) 为参数，其 \(p\) 次幂的首项是 \(d_i(H_i)^k(H-H_i)\)。在 \(H_{-i}\) 同样处理；两处单位的乘积为 \((\prod_l x_l^{E_l})^2 t_{2i}^{E_i}\prod_{l\ne i}(t_{i-l}t_{i+l})^{E_l}\)。取正规化函数的首项比即得 (62)。

对偶数 \(2\le k\le p-3\)，将 (62) 的 \([t_l]\) 换成 \(l^k\)，得到
\[
 M_k(i,j)=(i-j)^k-(i+j)^k-
       2g\,{\bf1}_{k>2}\binom{k}{2} i^k\,{\bf1}_{i=j}.             \tag{63}
\]
对角修正来自 \(E_i^{-1}\sum_l E_l(2l^k-(i-l)^k-(i+l)^k)\)。展开后，偶次指标中只有 \(l^2\) 与 \(E_l=l^{-2}\) 相乘的和非零。对任意奇数 \(t\in[1,p-2]\)，\(M_k\) 将列 \((j^{-t})_j\) 送至 \(-2g(\binom{k}{t}+{\bf1}_{k>2}\binom{k}{2})(i^{k-t})_i\)，约定越界的二项系数为零。输入、输出各自构成基，因它们均为平方子群的字符基逐行乘一个非零因子。特别地，\(k=4\) 时括号只能是 \(6\) 或 \(10\)，故 \(M_4\) 可逆。

若若干挠点的和在野处能被 \(\pi\) 整除，则相应的 (62) 列组合在每个函数坐标都是局部 \(p\) 次幂。用 (56) 后的有限对数展开，各行在 \(X^2,X^4\) 的系数依次由 \(M_2/12,-M_4/1440\) 给出。各项总赋值模 \(p\) 为零，可先用 \(t_l/t_1\) 作单位代表；有理单位的主单位部分到 \(\ell^{p-1}\) 才出现。因此两个系数必须依次消失。\(M_4\) 可逆，故 \(B(K_v)[\pi^\infty]=B[\pi](K)\)。

在 (61) 近 \((0,1)\) 的分支，\(D(s)=[P(s)-\iota P(s)]\) 是奇的。在 (51) 的代换 \(s=\kappa^{c_*}v_0\) 后，\(R(s)-1\) 属于 \(\kappa^{2c_*-1}v_0^2\) 乘以原点处整函数的理想。负指数的因子在原点为单位。故同一光滑局部模型与形式对数估计给 \(D(s_0)=p^{d-1}(D(t)+pZ)\)，其中 \(t=s_0/p^{d-1}\in p\mathbf Z_p^\times,\ Z\in B^1(F_v)\)。\(D(t)\) 的各函数值是 \(f_i(t)^2\)。(52) 在 \(i=1,2\) 给出非零的不分歧局部幂类，野素为主且所有当地挠点歧义已来自全局，故 \(D\notin p^{d-1}B(K)\)。

**同一个字符控制每一行。** 取最大的 \(j\) 使 \(D=\pi^j V_0\) 在 \(B(K)\) 成立，记 \(m=e(d-1)\)，故 \(j<m\)。按 (53) 后的局部比较，减去被 \(\pi^j\) 杀掉的全局挠点得到 \(V_0\) 的一个选择，它在野处可被 \(\pi^{m-j}\) 整除。所得非零严格 Kummer 类在基 \(T_i\) 下的字符为 \(u_i\in U\)。令 \(\sigma_c(\zeta_p)=\zeta_p^c\)，则
\[
 h=j+1\bmod e,\qquad u=u_1\ne0,\qquad
 u_i=i^{-h}\sigma_i u,\qquad \sigma_{-1}u=(-1)^{h-1}u .             \tag{64}
\]
为证此式，\(\sigma_c R=R^{k_c}H_c^p\)，其中 \(k_c\equiv c^2\pmod p\)，\(H_c=\prod_l N_l^{(E_{l/c}-k_c E_l)/p}\)，且 \(H_c(0)=1\)。取上述覆盖同构的逆，把共轭曲线送回 (61)，所得半线性作用记作 \(\tau_c\)。它在基上作系数共轭，固定 \((0,1)\)，因此这些提升满足群律；自同构 \(\delta^n\) 中只有恒等固定该点。\(P\) 也被固定，因为它在有理参数上给唯一实根。又 \(\tau_c T_i=T_{ci}\)，约定 \(T_{-i}=-T_i\)，且 \(\tau_c\delta\tau_c^{-1}=\delta^{c/k_c}=\delta^{c^{-1}}\)。令 \(w_c=(1-\delta^{c^{-1}})/\pi\)，则 \(w_c\bmod\pi=c^{-1}\)。差 \(w_c^j\tau_c V_0-V_0\) 被 \(\pi^j\) 杀掉且在野处能被 \(\pi\) 整除，挠点结论迫使该差为零。对 \(\pi\)-Kummer 类取共轭还须乘 \(w_c^{-1}\)，故类在 \(\tau_c\) 下乘以 \(c^{j+1}\)。在基 \(T_i\) 比较系数即得 (64)。

令 \(A=\mathrm{Cl}(K)/p,\ V=H^1(G_{K,S},\mu_p)\)，以 \(\operatorname{pr}_\varepsilon\) 表示普通类群对复共轭符号 \(\varepsilon=(-1)^{h-1}\) 的投影。定义
\[
 \Phi_h(z)=\sum_{i\in I} i^{-h}\sigma_i^{-1}\big((z,m_{1i})_S\big),
 \qquad
 W_h=\begin{cases}
 V,&h\ne0,\\
 \ker\big(z\mapsto\langle\chi_{f_1(p)},z\rangle_v\big),&h=0 .
 \end{cases}                                                        \tag{65}
\]
对第二情形反例，某个 \(h\) 的 \(\operatorname{pr}_\varepsilon\Phi_h(W_h)\) 必真小于 \(A^\varepsilon\)。确实，(54) 的紧支撑连接证明逐坐标适用于此处的 \(\pi^2\)-挠点列。若 \(h\ne0\)，则 \(m-j\ge2\) 且局部二层类为零。若 \(h=0\)，可能的局部边界仍是各 \(f_i(p)\) 的同一标量倍数。对第一行与 \(z\in W_h\) 配对并代入 (64)，得到 \(u(\Phi_h(z))=0\)。在 \(h=0\) 时可用 \([p]\) 作修正：因 \(\lambda_i([p])=i\lambda_1([p])\)，(52) 的非零不分歧字符在 \(p\) 上给 \(-3\lambda_1([p])\ne0\)，这里 \(\lambda_i(z)=\langle\chi_{f_i(p)},z\rangle_v\)。故若 (65) 对每个剩余类 \(h\) 均生成相应的单个符号部分，就排除了这个指数的全部第二情形。该判据不再含未知扭曲。

具体地，设 \(z\) 为纯权 \(s\)，\(\nu\equiv h-1\bmod2\) 为一个普通类群权，置 \(k=[1+\nu-s]_e,\ t=[h+\nu]_e\)，方括号取 \(0,\ldots,e-1\) 的代表。只有非零偶数 \(k\) 有贡献，因为 (62) 由实圆分单位组成，平凡权为零。由 \(e_k[t_i]=2i^k\theta_k,\ \theta_k=e_k[1-\zeta_p]\) 及 (63) 的第一行，
\[
 e_\nu\Phi_h(z)=-4g\left(\binom{k}{t}+{\bf1}_{k>2}\binom{k}{2}\right)
                       (z,\theta_k)_S .                             \tag{66}
\]
故 \(t=1,3,p-2\) 且 \(k\ge4\) 时系数都非零，括号依次为 \(k(k+1)/2,\ k(k-1)(k+1)/6,\ \binom{k}{2}\)。在 \(h\ne0\) 时，已知由圆分杯积生成的一维负类群权若满足这三个 \(t\) 中之一，其投影就在 (65) 的像中非零。事实上非零配对可选一项为 \(k\ge4\) 的圆分单位；权零与权二相配落到零的类群权一，根单位与圆分单位配对为零。一般仍须证明 (66) 各实际权联合生成所需符号部分。第一情形的初始二次项由 \(ab/(a+b)^2-1/12\) 决定，且缺少 (51) 用于除点的深度。[逐权生成的适用范围](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md) · [第一情形的局部展开](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

<a id="first-division-from-the-original-ideal"></a>

### 9.6 原整数因子判定第一次除点

设 \(p\ge23\)，沿用第二情形中央整数边 \(a,b\) 及 (61) 的点 \(P\)、除子类 \(D\)、同源 \(\pi\)。记 \(s_0=(a+b)/(b-a)\)、\(\Delta=\operatorname{Gal}(K/\mathbf Q)\)、\(\beta_i=(a+\zeta_p^i b)/(1-\zeta_p^i)\)。写 \((\beta_i)=I_i^p\)。野素处 \(\beta_i\) 是单位，其余素处的赋值由原方程及不同因子的互素性得到。置 \(Q=\beta_1/\bar\beta_1\)、\(\mathfrak a=I_1/\bar I_1\)，则 \((Q)=\mathfrak a^p\)，\([\mathfrak a]\in\mathrm{Cl}(K)[p]^-\)。

**定理【本稿推导】。** (64) 中的最大除数深度 \(j\) 满足
\[
 j=0\ \Longleftrightarrow\ D\notin\pi B(K)\
 \Longleftrightarrow\ Q\notin K^{\times p}\
 \Longleftrightarrow\ [\mathfrak a]\ne0 .       \tag{67}
\]
若此类非零，则 \(h=1\)。令 \(\chi_Q\in A^\vee\) 为 \(Q\) 的 Kummer 字符，以 \(\zeta_p\) 识别系数。其与实际字符 \(u\) 满足
\[
       \mathbf F_p[\Delta]\,u=\mathbf F_p[\Delta]\,\chi_Q
                   \ \subseteq (A^+)^\vee .                               \tag{68}
\]
特别地，在每个普通类群权 \(\nu\) 的对偶内，这两个字符的投影同时为零，或张成同一条直线。即使该权重数大于一，直线仍由原坐标确定。

**证明。** 将 \(s_0\) 代入 (52) 前的函数，有 \(f_i(s_0)=-(a+b\zeta_p^i)/(b+a\zeta_p^i)=\sigma_iQ\)。由 §9.5 的反变分支除子基，\(D=[P-\iota P]\) 的完整第一层 Kummer 坐标为 \([f_i(s_0)^2]\)。因 \(p\) 奇且各项共轭，所有坐标为零等价于 \(Q\in K^{\times p}\)。又 \(v_{1-\zeta_p}(Q-1)=(p-1)v_p(s_0)-1>p\)，由当地对数知 \(Q\) 在野处有根。其余素处的赋值可被 \(p\) 整除，所以 \(\chi_Q\) 处处不分歧且在野处分裂。若 \(\mathfrak a\) 主，则 \([Q]\) 来自单位的负号部分。对单位 \(\epsilon\)，\(\epsilon/\bar\epsilon\) 的各阿基米德绝对值都是一，故为根单位。因二在模 \(p\) 下可逆，负号单位幂类由 \(\mu_p\) 生成。野完成不含 \(\mu_{p^2}\)，又 \([Q]\) 当地为零，所以全局也为零。反向由 \((Q)=\mathfrak a^p\) 直接得出。这用的是整类群中的 \(p\)-挠类，包含可被 \(p\) 再整除的类。[分支除子的函数求值，Poonen–Schaefer §§6–9](https://math.mit.edu/~poonen/papers/descent.pdf)

当 \(j=0\) 时，\((u_i)\) 与 \((\chi_{f_i(s_0)^2})\) 是同一个第一层类在两套坐标中的字符。核与 \(\mu_p\) 均在 \(K\) 上有理，完美的同源配对给出一个可逆的常系数换基，故两组字符的线性包相等。由 (64)，第一组的线性包是 \(\mathbf F_p[\Delta]u\)。由 \(\chi_{\sigma_iQ}=i\,\sigma_i\chi_Q\)，第二组给出 (68) 的右边。复共轭及 \(h=1\) 给出正号。因 \(p\nmid|\Delta|\) 且各特征在 \(\mathbf F_p\) 上分裂，单个向量的共轭在每个权中至多生成一条线。这就证明了逐权断言。

**来自高坐标素因子的检验。** 设有理素数 \(q\mid c,\ q\nmid p(a+b)\)。则 \(-a/b\) 在 \(\mathbf F_q\) 有阶 \(p\)。若 \(j\ge1\)，则选择阶 \(p\) 的 \(\xi\in\mathbf F_q\) 后，所有 \((1-\xi^k)\xi^{-k/2}\)（\(k\ne0\)，下标在 \(\mathbf F_p\) 内）属于同一 \(p\) 次幂陪集。特别地有
\[
                (q-1)/p>p-1 .                                             \tag{69}
\]
为证，写 \(-a/b=\xi^t\)，取商 \(\mathbf F_q^\times/\mathbf F_q^{\times p}\) 的加法坐标 \(\psi\)，令 \(L(k)=\psi(1-\xi^k)\)、\(w=\psi(\xi)\)。由 (67)，每个 \(\sigma_iQ\) 是全局 \(p\) 次幂。在 \(i\ne\pm t\) 的单位位置约化，得到 \(L(i+t)-L(i-t)=tw\)。这里 \(i=0\) 给同一恒等式，因 \(-1\) 是 \(p\) 次幂。平移 \(k\mapsto k+2t\) 在 \(\mathbf F_p\) 上是一圈，删掉顶点零后仍是连通的路径。因此 \(L(k)-kw/2\) 在全部非零 \(k\) 上恒定。写 \(z=\xi^{k/2}\)。这些元素 \(z^{-1}-z\) 互不相同，因为同值要求两个参数相等或其积为 \(-1\)，后者不在 \(\mu_p\)。陪集至少有 \(p-1\) 项。若正好有这么多，它们的平方和为零，而直接对 \(z\in\mu_p\setminus\{1\}\) 求和得到 \(-2p\ne0\bmod q\)，矛盾。因此一个来自实际余因子的素若违反该陪集条件，或违反 (69)，即可确定 \(j=0\)。[原三边在高坐标素处的约化](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

<a id="rank-six-ordered-cup-inputs"></a>

### 9.7 总秩六时式 (65) 的完整输入与原点字符

设 \(p\ge37\)，第二情形存在假想反例，且 \(r=\dim A=6\)。所有权以下用 \(0,\ldots,e-1\) 的代表，\(e=p-1,\ g=e/2\)。置 \(A_\nu=e_\nu A,\ V_s=e_sV,\ D_\nu=A_\nu^\vee\)。把 \(D_\nu\) 看作带有自然对偶作用的普通字符。固定 \(h\)，\(\varepsilon=(-1)^{h-1}\)。

**定理【本稿推导】。** 在 (65) 投向 \(A_\nu\subset A^\varepsilon\) 的映射中，只需保留满足
\[
         A_s\ne0,\qquad s\not\equiv\nu\pmod2,\qquad s<\nu                \tag{70}
\]
的输入 \(V_s\)。其余权对该投影恒为零。此断言先对 \(V\) 上的和式证明，再限制到 \(W_h\)。在 \(h=0\) 时，\(\operatorname{pr}_{-}\Phi_0(W_0)=\operatorname{pr}_{-}\Phi_0(V)\)，右边表示同一和式在全空间的像。因此，若 \(\nu_0\) 是 \(A\) 的最小占据权，则对满足 \((-1)^{h-1}=(-1)^{\nu_0}\) 的全部 \(h\)，即使使用整个定义域，像在 \(A_{\nu_0}\) 上也为零。这里用到秩六反例的六方向必要条件。

**证明。** (66) 要求第二输入的权 \(k=[1+\nu-s]_e\) 为非零偶数。若 \(A_s=0\)，非平凡偶权的 \(V_s\) 由圆分单位生成，这是 \(S\)-单位 Kummer 正合列和实单位的逐权指数公式。权零由 \([p]\) 生成，也在圆分 \(p\)-单位的线性包内。此时目标为负号，秩六反例已迫使两圆分 \(p\)-单位的杯积在该目标为零。未占据的奇权只有 \(s=1\) 的根单位线可能有输入，Steinberg 关系 \([\zeta_p^a]\cup[1-\zeta_p^a]=0\) 消去这一线。又由 (52)、(65) 的野处配对，定义 \(W_0\) 的泛函在 \([p]\) 上非零，而 \(\operatorname{pr}_-\Phi_0([p])=0\)。从任意输入减去 \([p]\) 的适当倍数即可取得所述像相等。[圆分单位的逐权指数，Greither](https://numdam.org/articles/10.5802/aif.1299/) · [秩六零杯积及全输入的权分解，§1](FERMAT_RANK_SIX_SIMULTANEOUS_CYCLOTOMIC_NORMS_AND_RELATIONS.md)

再设 \(s>\nu\)，两者异奇偶。若 \(s-\nu=1\)，则 \(k=0\)。(62) 中各项的平凡权为零。若 \(i=s-\nu\ge3\)，则 \(i\) 为奇数且 \(\nu+i=s\le e-1\)。对任意 \(v\in D_\nu\)，秩六严格余链定理给出绝对行 \(s\) 的残差多项式 \(E_s(X)v\equiv0\)。在尖点 \(X=0\) 取一阶项，Jacobi 标量只有 \(-i\gamma_i\) 留下，低阶因子的乘积均至少二次。归一化的微分左逆取值于野处为零的余链，故 \(\gamma_i\cup\widetilde v=0\) 于紧支撑上同调。由 Jacobi 对数的归一化，\(\gamma_i\) 是 \(\chi_{\theta_{1-i}}\) 的非零标量倍数，允许两者同为零。此处 \(1-i\equiv k\bmod e\)。与任意 \(z\in V_s\) 配对得 \(v((z,\theta_k)_S)=0\)。对 \(D_\nu\) 的全部 \(v\) 应用此式即证 (70)。[秩六的余链恒等式，§1](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md) · [尖点一阶项与 Jacobi 系数，§§3–4](FERMAT_ONE_DEEP_CLASS_AND_HIGH_CUP_DETERMINANTS.md)

**在原点的应用。** 若 \([\mathfrak a]\ne0\)，令 \(\chi_\nu\) 为 \(\chi_Q\) 在 \(D_\nu\) 上的分量，\(S_Q=\{\nu:\chi_\nu\ne0\}\)。由 (68) 存在与输入无关的 \(b_\nu\in\mathbf F_p^\times\)，使每个占据的奇权 \(s\) 和每个 \(z\in V_s\) 均满足
\[
       \sum_{\substack{\nu\in S_Q\\ \nu\ge s+3}}
       b_\nu\binom{1+\nu-s}{2}\,
       \chi_\nu\big((z,\theta_{1+\nu-s})_S\big)=0 .                       \tag{71}
\]
确实，\(h=1\) 时 (66) 有 \(t=1+\nu\)。在 (70) 留下的权上 \(k=1+\nu-s<t\)，且 \(k=2\) 不贡献。去掉公共非零因子 \(-4g\) 即得 (71)。因此若某个 \(s\) 只剩一个实际目标 \(\nu\)，一项非零的 Artin 读数就排除这个整数点。无须对其它 \(h\) 或整个类群证明满射。

**A、C 型的一个固定扩张。** 在[秩六谱表](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)的 A、C 型，正号部分都只在 \(\nu=p-\rho\) 非零，其中 \(\rho\) 是表中的奇权 \(d\)。设 \(\rho<g\)，令 \(k=p+1-2\rho\)、\(L=K(\sqrt[p]{\theta_k})\)，取幂类的任一代表。记 \(B_L=\mathrm{Cl}(\mathcal O_L[1/p])/p\)、\(G=\operatorname{Gal}(L/K)\)。则对原整数三元组必有
\[
             \chi_Q\big(e_\nu N_{L/K}(B_L^G)\big)=0 .                     \tag{72}
\]
若 \(\chi_Q=0\) 此式自明。否则取 (71) 中 \(s=\rho\)，有 \(4\le k\le p-3\)，二项系数非零。\(k\ne\nu\)，故 \(A_k=0\)，逐权单位指数给 \(\theta_k\ne0\)。相应 Kummer 扩张的群权为 \(1-k\equiv2\rho-1\bmod e\)，不在两型的奇类群支撑内。它与 \(\rho\) 不同，若等于 \(-\rho\)，则 \(3\rho\equiv1\bmod e\)。由 \(3\le\rho<e/2\)，这只能给 \(3\rho=p\)，不可能。故 \(L/K\) 在唯一野素全分歧，否则其非零字符将来自该权的普通类群。此时已有的理想范数公式给 \(\operatorname{im}(\chi_{\theta_k}\cup-)=N_{L/K}(B_L^G)\)，其 \(\nu\) 分量恰由 \(V_\rho\) 给出，得 (72)。这里 \(B_L^G\) 是模 \(p\) 的 \(S\)-类群的不动部。[理想范数公式 (4)–(5)](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

在 A 型，若上述范数像张满二维 \(A_\nu\)，则每个假想整数点都须有 \(Q\in K^{\times p}\)。这项满像条件等价于在 \(D_\nu\) 的任意一组基 \(v,w\) 上有 \(v((z_w,\theta_k)_S)\ne0\)，其中 \(\chi_{z_w}=w\)。理由是 \(D_\nu\) 的根式在三维 \(V_\rho\) 中占两维。限制在此平面上的形式交替，若非零则非退化，若为零则仅剩一个输入方向，像至多一维。因此，在满像条件下每个非线性高坐标素 \(q\mid c,\ q\nmid p(a+b)\) 必满足 (69) 及其陪集条件。在 C 型，\(V_\rho\) 是三维且全由普通字符 \(D_\nu\) 的 Kummer 根式给出。事实上奇权 \(\rho\ne1\) 没有单位线，故 \(\dim V_\rho=\dim A_\rho=3\)，而三个 \(D_\nu\) 字符的根式权均为 \(1-\nu=\rho\bmod e\)。按 (55) 后的交替性，\(v,w\mapsto v((z_w,\theta_k)_S)\) 在 \(D_\nu\) 上交替，其中 \(\chi_{z_w}=w\)。所以 (72) 中的像维数为零或二。若为二，原坐标字符 \(\chi_Q\) 必落在唯一的根基直线，包括可能为零。一般尚须从原点控制这个字符，或在其为零时推进下一层除点。§§9.6–9.7 使用第二情形的中央整数边与野处深度。

<a id="norm-one-successor-and-conductor-p-squared"></a>

### 9.8 首次除点成功后的严格步骤与导子 \(p^2\) 的单位

仍设 \(p\ge23\)，取 (67) 的另一支 \([\mathfrak a]=0\)。取 \(\gamma^p=Q\)，乘以 \(\mu_p\) 中的元素使 \(\gamma\equiv1\bmod(1-\zeta_p)^2\)。因 \((\gamma\bar\gamma)^p=1\) 且 \(\gamma\bar\gamma\) 全正，有 \(\bar\gamma=\gamma^{-1}\)。设 \(N=(p-1)v_p(c)\)，\(I_0\) 为 \(a+b\) 在野素外的根理想，\(X=I_0\prod_{i\ne0}I_i\)。由 \(\beta_1-\bar\beta_1=(a+b)(1+\zeta_p)/(1-\zeta_p)\) 得
\[
 (\gamma)=I_1/I_{-1},\qquad
 (\gamma^p-1)=(1-\zeta_p)^{(N-1)p}(I_0/I_{-1})^p .                       \tag{73}
\]
于是 \((\gamma,-1)\) 给出固定域 \(K\) 中的范数一后继，其公共分式理想为 \(I_{-1}^{-1}\)，野参数为 \(N-1\)，右端根理想为 \(I_0\)。各 \(I_i\) 互素，\(I_1\) 非单位理想。否则 \(Q\) 是各嵌入绝对值均为一的单位，其野处深度迫使这个根单位等于一，与 \(a+b\ne0\) 矛盾。因此 \(\operatorname{Supp}(I_0)\subsetneq\operatorname{Supp}(X)\)。在后继取
\[
 S_i=\frac{\gamma-\zeta_p^i}{1-\gamma\zeta_p^i}\quad(1\le i\le g).
\]
这是两共轭标签的归一化因子之比，属于 \(F=K^+\)。由 (73) 的规范态条件、野处深度和非野因子的理想分解，\([S_i]\) 属于处处不分歧的实 Kummer 根式空间 \(R^+\)。若其中一个是全局 \(p\) 次幂，即可从该后继返回实态。完整迭代仍需控制后续状态。[范数一态的发出和返回，§4](FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md)

**定理【本稿推导】。** 取 \(\eta^p=\zeta_p,\ M=\mathbf Q(\eta)\)、\(\tau(\eta)=\eta\zeta_p\)，并在单位根群内取半次幂。置 \(v=\eta^{-1/2}(1+\eta)\) 及
\[
 U_i=-\frac{\eta+\zeta_p^i}{1+\eta\zeta_p^i}
     =-\frac{\tau^{-i}v}{\tau^iv},\qquad
 T=M(\sqrt[p]{U_1},\ldots,\sqrt[p]{U_g}),\qquad
                    [T:M]=p^g .                                          \tag{74}
\]
这些是 \(M^+\) 的实圆分单位，与原整数点无关。对 \(K\) 中每个 \(\mathfrak q\mid ab\)，置 \(\epsilon_q=1\) 若 \(q\mid a\)，\(\epsilon_q=-1\) 若 \(q\mid b\)。该素在 \(M/K\) 完全分裂，且有同一颗 \(\mathfrak Q\mid\mathfrak q\) 对所有 \(i\) 同时给出
\[
              S_i\equiv U_i^{\epsilon_q}\pmod{\mathfrak Q}.                \tag{75}
\]
因此按 (75) 选取的全部 \(\mathfrak Q\) 的 Frobenius 在 \(\operatorname{Gal}(T/M)\) 中张成的空间维数至多 \(\dim A^-\)。

**证明。** 若 \(q\mid a\)，则 \(Q\equiv-\zeta_p\bmod\mathfrak q\)，所以 \(-\gamma\) 在剩余域中是 \(\zeta_p\) 的 \(p\) 次根。若 \(q\mid b\)，同理改用 \(-\gamma^{-1}\)。两种取值都有阶 \(p^2\)，由此得到分裂以及分别把 \(\eta\) 约化到上述取值的唯一延拓素。在第二种情形用 \(S_i(\gamma^{-1})=1/S_i(\gamma)\) 即得 (75)。各分母在该处都是单位，因为 \(\eta\) 的剩余阶为 \(p^2\)。

为证 (74) 的次数，注意 \(N_{M/K}v=\zeta_p^{-1/2}(1+\zeta_p)\)。它在野处与 \(2\) 之差的赋值恰为二，因为 \(\zeta_p^{1/2}+\zeta_p^{-1/2}-2=(\zeta_p^{1/2}-1)^2/\zeta_p^{1/2}\)。若为当地 \(p\) 次幂，则其根模 \(1-\zeta_p\) 为 \(2\)，其 \(p\) 次幂模 \((1-\zeta_p)^{p-1}\) 仍为 \(2\)，矛盾。该实幂类在 \(M\) 中也非零，因为 \(M/K\) 的 Kummer 根式线由负号的 \([\zeta_p]\) 生成。写 \(x=\tau-1\)，则 \(\mathbf F_p[\langle\tau\rangle]=\mathbf F_p[x]/(x^p)\)，且 \(x^{p-1}[v]=[N_{M/K}v]\ne0\)。故 \([v]\) 生成一个自由的秩一群环模，其中 \(p\) 个 \(\tau^j[v]\) 线性无关。取不相交的 \(g\) 对 \((-i,i)\) 作差，便得所有 \([U_i]\) 独立。Kummer 理论给出 (74)。所称圆分单位性来自 \(1+\eta^m=(1-\eta^{2m})/(1-\eta^m)\)（这里 \(p\nmid m\)）及复共轭不变性。

各 \(U_i\) 为单位，故 \(T/M\) 在 \(p\) 外不分歧。把 Frobenius 用它在各 \(\sqrt[p]{U_i}\) 上的指数写成行向量，固定 \(\zeta_p\) 识别 \(\mu_p\)。由 (75)，这行等于 \(\epsilon_q(\chi_{S_i}([\mathfrak q]))_{i=1}^g\)。实根式的普通字符属于 \((A^-)^\vee\)，故全部行都经过同一个 \(A^-\) 的线性像。这证明了维数上界。

**只用一个实际有理素数的限制。** 固定 \(q\mid ab\) 和 \(\mathfrak q_0\mid q\)。对 \(\sigma_t\in\Delta\)，在 \(\sigma_t\mathfrak q_0\) 上选 (75) 给出的 \(\mathfrak Q_t\)，以 \(L_i(t)\) 记其在 \(U_i\) 上的 Frobenius 指数。令 \(O=\{\nu\text{ 奇}:A_\nu\ne0\}\)、\(f=\operatorname{ord}_p(q)\)。有
\[
 L_i(t)=\epsilon_q\sum_{\substack{\nu\in O\\ f\mid\nu}}
             t^\nu\,\chi_{S_i}\big(e_\nu[\mathfrak q_0]\big).              \tag{76}
\]
事实上 \([\sigma_t\mathfrak q_0]=\sigma_t[\mathfrak q_0]\)，且 \(\sigma_q\) 固定 \(\mathfrak q_0\)。因此即使 \(A_\nu\) 多维，同一有理素数的共轭在该权也至多供给一条线。秩六候选谱均有 \(|O|\le2\)。若对于某个实际 \(q\mid ab\)，在每颗 \(\mathfrak q\mid q\) 上无论如何选择 \(M\) 中的一颗延拓素，都无法使各列同时满足这些频率限制，则 \([\mathfrak a]\ne0\)，必须回到 (67) 的 \(h=1\) 分支。若 \(q\) 在 \(M/K\) 已无法完全分裂，同样排除 \(j\ge1\)。固定单位的全局独立性给出了 (74) 的次数。要从 (76) 导出普遍矛盾，仍需把违反式 (76) 的素数落实为原整数坐标的因子，或在低秩读数持续时强制一个真实的 \(S_i\) 开根。

<a id="original-primes-and-ray-generator"></a>

**同一对整数给出的射线类等式【本稿推导】。** (75) 在各素处的选择还须能同时实现。令 \(\mathfrak P=(1-\eta)\) 为 \(M\) 的野素，仍取在野处规范化的 \(\gamma\)。对 \(x=a,b\)，将 \(K\) 中各 \(\mathfrak q\mid x\) 在 (75) 证明里选出的延拓素按原重数组成 \(\mathfrak D_x=\prod_{\mathfrak q\mid x}\mathfrak Q_{\mathfrak q}^{v_{\mathfrak q}(x)}\)。置
\[
 Z=\frac{\gamma+\eta}{1+\eta\gamma}\in M^+,\qquad
 (Z)=\mathfrak D_a/\mathfrak D_b,\qquad N_{M/K}Z=-a/b,\qquad
 v_{\mathfrak P}(Z-1)=p\big((N-2)p+1\big)+1=:m .                         \tag{77}
\]
特别地，所选两份理想在完整射线类群 \(\mathrm{Cl}_{\mathfrak P^m}(M)\) 中相等。此处可以在选择延拓素时同时使用 (76) 与 (77)，全部数据来自同一原点。

事实上 \(N_{M/K}(\gamma+\eta)=Q+\zeta_p=a(\zeta_p^2-1)/(b+a\zeta_p)\)，而 \(N_{M/K}(1+\eta\gamma)=1+\zeta_p Q=b(1-\zeta_p^2)/(b+a\zeta_p)\)。在 \(I_{-1}\) 上，两元素的负赋值都来自 \(\gamma\)。在其余非野素上两者整，两个范数的零点分别只能在 \(a,b\) 上出现。每颗这样的 \(\mathfrak q\) 已在 \(M/K\) 分裂，只有 (75) 指定的一个延拓素给正赋值，因此该赋值就是 \(v_{\mathfrak q}(a)\) 或 \(v_{\mathfrak q}(b)\)。野处两元素均为单位。分别乘上 \(I_{-1}\mathcal O_M\)，便分别得到 \(\mathfrak D_a,\mathfrak D_b\)。取商给 (77) 的理想及范数公式，复共轭固定此商。最后 \(Z-1=(\gamma-1)(1-\eta)/(1+\eta\gamma)\)。由 (73) 及 \(\gamma\equiv1\bmod(1-\zeta_p)^2\)，二项展开的最低项是 \(p(\gamma-1)\)，故 \(v_{1-\zeta_p}(\gamma-1)=(N-2)p+1\)。上到 \(M\) 乘以分歧指数 \(p\) 得所列精确深度。于是 \(Z\) 本身就是射线类等式的生成元。仍待证明的是，假想整数点所给的两组素因子能否同时满足这一全局等式和各素的权限制。

射线等式的生成元还有一个精确的限制。令 \(C(x)=(1-x)/(1+x)\)，\(\alpha=C(\eta)C(\zeta_p)\in M^+\)。则
\[
 Q\in K^{\times p}\quad\Longleftrightarrow\quad
 \exists\,t\in F:\quad
 Z_t=\frac{1-\alpha t}{1+\alpha t}\in M^{+\times},\qquad
                         N_{M^+/F} Z_t=-a/b .                              \tag{78}
\]
事实上 \(C(Z)=C(\eta)C(\gamma)\)，而 \(t=C(\gamma)/C(\zeta_p)\) 由共轭固定。反之取 \(\gamma=C(tC(\zeta_p))\in K\)，则 \(\bar\gamma=\gamma^{-1}\)，且 \(Z_t=(\gamma+\eta)/(1+\eta\gamma)\)。在 \(M^+\) 上两个相对范数一致，因此 (78) 给出 \((\gamma^p+\zeta_p)/(1+\zeta_p\gamma^p)=-a/b\)，解得 \(\gamma^p=Q\)。非零原坐标及 \(a+b\ne0\) 排除了这里的退化值。若有根，\(p\) 个根中恰有一个满足 \(\gamma\equiv1\bmod(1-\zeta_p)^2\)。相应唯一的 \(t\) 在 \(F\) 的野素有正赋值，恰为 \(p(N-2)/2\)，因为 \(v_{\mathfrak P}(\alpha)=p+1\)，且 \(M/F\) 的分歧指数为 \(2p\)。其余根给 \(v_{\mathfrak P}(C(\gamma))=p\)，从而 \(t\) 为当地单位。故后续可以在 (77) 的射线类中只考虑 (78) 指定的生成元。

<a id="high-cofactor-and-all-return-ratios"></a>

### 9.9 中央余因子的实际素类与实态返回

设 \(a^p+b^p+c^p=0,\ p\mid c,\ p\ge23\)，并设 (67) 的反变理想类为零。沿用规范根 \(\gamma\)。写 \(n^p=p(a+b),\ R=|c/n|\)，则 \(R^p=(a^p+b^p)/(p(a+b))\)。对每个 \(\ell\mid R\)，记 \(\mathfrak l_\ell\) 为 \(\ell\) 上使 \(\zeta_p\equiv-a/b\) 的那颗 \(K\) 素。它是 \(\ell\) 上唯一整除 \(I_1\) 的素。置 \(H_R=\langle e^-[\mathfrak l_\ell]:\ell\mid R\rangle\subset A^-\)，其中 \(e^-=(1-\text{复共轭})/2\)，方括号在这里取普通类群模 \(p\)。定义 \(B_i=(\gamma-\zeta_p^i)/(1-\zeta_p^i)\) 并令 \(V_\gamma\) 为所有 \(B_i/B_j\) 的幂类所张成的空间，\(i,j\in\mathbf F_p^\times\)。

**返回判据【本稿推导】。** 在实不分歧根式与 \(A^-\) 的 Artin 配对下有
\[
 V_\gamma\subseteq H_R^\perp,\qquad
 \dim V_\gamma\le\dim A^- -\dim H_R .                                      \tag{79}
\]
若 \(H_R=A^-\)，全部 \(B_i/B_j\) 均在 \(F\) 有 \(p\) 次根。由 (73) 先到范数一态，再任选不同的 \(i,j\) 返回实态，所得实态的右端根理想支撑严格小于整数起点。

**证明。** 整数分解给 \(a+c,b+c\) 均为整数 \(p\) 次幂，故 \(a,b\) 在 \(\ell\mid R\) 的剩余域均为幂。由互素因子分解，\(\ell\nmid p(a+b)\)，\(-a/b\) 模 \(\ell\) 有阶 \(p\)。这给出指定的唯一上素，并由 \(-a/b\) 也是幂得到 \(\ell\equiv1\bmod p^2\)。由 (69) 前的陪集等式及 \(\zeta_p\) 在这里可开根，所有 \((1-\zeta_p^i)/(1-\zeta_p^j)\) 都是当地幂。在 \(\mathfrak l_\ell\) 有 \(v(\gamma)>0\)，故 \(B_i/B_j\) 约化为 \(\zeta_p^{i-j}(1-\zeta_p^j)/(1-\zeta_p^i)\)。在共轭素上 \(v(\gamma)<0\)，约去共同极点后得到同一个圆分因子比，少一个单位根。两处读数皆为零。另一方面，\(\bar B_i=B_i/\gamma\)，且 (73) 的因子分解与野处深度使每个 \(B_i/B_j\) 属于实不分歧根式。由 Artin 对偶得到 (79)。如果根式为零，在 \(K\) 中可开根的实数在 \(F\) 中也可开根，因为 \([K:F]=2\) 与 \(p\) 互素。规范返回步不增大 (73) 已经缩小的支撑。这里没有假定不同有理素的反变类独立，也没有把一颗上素换成其整个伽罗瓦轨道。[范数一态的线性返回，§4](FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md) · [三个整数幂及中央余因子的分裂同余](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

**线性因子补足最后的类方向。** 将 \(I_0\) 上的素按 \(\gamma\equiv\zeta_p^t\bmod\mathfrak q\) 分组。这里 \(t\in\mathbf F_p\) 存在，因为 \(\gamma^p=Q\equiv1\)，且 \(\mathfrak q\nmid p\)。令 \(H(t)\) 为这一组素的 \(e^-[\mathfrak q]\) 的张成，\(H_{\rm lin}=\sum_t H(t)\)。以下条件保证返回实态。
\[
          \exists\,t\in\mathbf F_p\quad H_R+H(t)=A^- .                     \tag{79a}
\]
事实上在 \(t=0\) 组，各 \(B_i\equiv1\)。若 \(t\ne0,\ i\notin\{0,t\}\)，则在这组素处 \(B_i B_{t-i}\equiv\zeta_p^t\)，由两因子的定义直接相乘可得。取映射 \(i\mapsto t-i\) 的两条不同轨道，不动点按二重计。两个乘积之比的字符在 \(H(t)\) 上为零，且由 (79) 在 \(H_R\) 上也为零。因此该比在 \(F\) 中是 \(p\) 次幂，等下标和的二次返回适用。特别是 \(\dim A^-/H_R=1\) 时，只要 \(H_R+H_{\rm lin}=A^-\) 就必有这样的 \(t\)。最后这个检验只取 \(I_1\) 与 \(I_0\) 中实际素的普通类，不必先求各素的相位。[等和配对的返回与理想支撑，式 (7)–(9)](FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md) · [一维态的逐素碰撞，§4](FERMAT_SINGLE_PLACE_COLLISIONS_AND_DESCENT.md)

<a id="fixed-nonabelian-field-for-the-side-cofactors"></a>

### 9.10 两侧整数余因子在一个固定非阿贝尔域中的分裂

仍取上述零类分支，\(\eta^p=\zeta_p,\ M=\mathbf Q(\eta)\)。在 \(\operatorname{Gal}(M/\mathbf Q)\) 中用阶 \(p-1\) 的子群提升 \(\Delta\)，其特征幂等元仍写作 \(e_k\)。以下群环等式在乘法群模 \(p\) 次幂后用加法表示。取
\[
 w=N_{M/K}v=\zeta_p^{-1/2}(1+\zeta_p),\qquad
 W=\prod_{i=1}^g U_i^i,\qquad S=\prod_{i=1}^g S_i^i,\qquad
 (\tau-1)[W]=[w].                                                         \tag{80}
\]
事实上 (74) 给 \([W]=-\sum_{j\in\mathbf F_p}j\,\tau^j[v]\)。移位求差即得 (80)。所以只要 \(w\) 在 \(\mathfrak q\mid ab\) 的剩余域为幂，\(W\) 的 \(p\) 次剩余符号便与所选延拓素无关。\(S\) 属于实不分歧根式。

取 \(J=\{k:2\le k\le p-3,\ k\text{ 偶},\ A_{1-k}=0,\ 2^k\ne1\bmod p\}\)，权数按模 \(p-1\) 读。令 \(d=|J|\)，以单位 \(w_k,W_k\) 代表 \(e_k[w],e_k[W]\)。这些选择给出固定数域
\[
 \begin{gathered}
 E=M(\sqrt[p]{w_k}:k\in J),\qquad L=E(\sqrt[p]{W_k}:k\in J),\\
 [E:K]=p^{d+1},\quad [L:E]=p^d,\qquad
 L\cap K^{\rm ab}=E,\quad L\cap\mathbf Q^{\rm ab}=M .
 \end{gathered}                                                            \tag{81}
\]
特别地 \(2\in J\)。只取权二就有一个在 \(K\) 上次数为 \(p^3\) 的非阿贝尔扩张。

**次数与非阿贝尔性。** 令 \(\kappa_i=(1-\zeta_p^i)(1-\zeta_p^{-i})\)。由 \(w^2=\kappa_2/\kappa_1\) 得 \(e_k[w]=(2^k-1)\theta_k\)。对 \(k\in J\)，反射给 \(A_k=0\)，逐权圆分单位指数公式给 \(\theta_k\ne0\)。\(A_{-1}=0\) 来自 Herbrand 定理与伯努利数 \(B_2=1/6\)。各 \(w_k\) 属于不同偶权，在 \(M\) 中依然独立，因为 \(M/K\) 的 Kummer 根式线由奇权的 \(\zeta_p\) 生成。在任何 \([W_k],[w_k]\) 的关系上施 \(\tau-1\)，先得全部 \([W_k]\) 的系数为零，继而得到余下系数也为零。故 \(L/M\) 为秩 \(2d\) 的初等阿贝尔扩张。其根式空间在 \(\tau\) 和提升的 \(\Delta\) 下均稳定，故 \(L/\mathbf Q\) 正规。设 \(G=\operatorname{Gal}(L/K)\)。\(E/K\) 阿贝尔，所以 \([G,G]\subseteq\operatorname{Gal}(L/E)\)。反过来，在 \(\operatorname{Gal}(L/M)\) 与根式的完美配对下，与 \(\tau\) 的任一提升取交换子，所得对子空间 \(\langle[W_k]\rangle\) 的读数就是对 \(\langle[w_k]\rangle\) 的读数（相差约定的符号）。后者可独立指定。因此 \([G,G]=\operatorname{Gal}(L/E)\)，且这群在 \(G\) 的中心。在 \(\operatorname{Gal}(L/M)\) 上，提升的 \(\Delta\) 的权为 \(1-k\)，全都非平凡，因此与其生成元取交换子就满取 \(\operatorname{Gal}(L/M)\)。又 \(M/\mathbf Q\) 阿贝尔，(81) 的最后一式随之成立。[逐权实单位指数公式，Greither](https://numdam.org/articles/10.5802/aif.1299/) · [普通类群的权与反射](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

**原整数的分裂定理【本稿推导】。** 写 \(s_a^p=b+c,\ s_b^p=a+c,\ R_a=|a/s_a|,\ R_b=|b/s_b|\)。若 \(r=6,\ p\ge37\)，则
\[
          \ell\mid R_aR_b\quad\Longrightarrow\quad
                  \operatorname{Frob}_{\ell}(L/\mathbf Q)=1 .          \tag{82}
\]
两个余因子均大于一。若秩六谱为 B、C 或 D 型，则 \(ab\) 上的每颗 \(K\) 素都在 \(L/K\) 完全分裂。A 型也满足此加强结论，只要其唯一可能未配对的偶权 \(k_*=1+\rho\bmod(p-1)\) 满足 \(2^{k_*}=1\bmod p\)，其中 \(\rho\) 是谱表 A 的三维奇权。对任意总秩，只要某个 \(q\mid ab\) 上的每颗 \(K\) 素均使 \(w\) 为当地幂，这个 \(q\) 上的每颗 \(K\) 素均在 \(L/K\) 分裂。

先证最后一句。由 (75)、(80)，任取 \(\mathfrak Q\mid\mathfrak q\mid q\)，均有 \((W/\mathfrak Q)_p=(S/\mathfrak q)_p^{\epsilon_q}\)。在 \(q\) 的全部共轭素上使用此式，再施 \(e_k\)，得到 \((W_k/\mathfrak Q)_p=(e_k[S]/\mathfrak q)_p^{\epsilon_q}=1\)。最后一个等号来自实不分歧根式的权 \(k\) 对偶于 \(A_{1-k}=0\)。同样，\(w\) 的所有共轭在此有根，故全部 \(w_k\) 都有根。(75) 已给 \(M/K\) 在这里分裂。要求 \(w\) 在整条共轭轨道可开根，保证了取幂等投影时每个延拓素的选择都可更换。

再证秩六时所需的输入。固定 \(\mathfrak q\mid q\mid a\)，在剩余域取加法 \(p\) 次剩余符号 \(\psi\)。由 \(a+c=s_b^p\) 得 \(\psi(c)=0\)。因 \((-b/c)^p=1\bmod\mathfrak q\) 且由 (75) 每个 \(p\) 次单位根在此均为幂，有 \(\psi(b)=0\)。由 \(p(a+b)=n^p\) 继得 \(\psi(p)=0\)。令 \(f(i)=\psi(\kappa_i)\)。中央实因子 \(n_i=\beta_i\bar\beta_i\) 在此约化为 \(b^2/\kappa_i\)。其全局类是实不分歧根式，且无平凡权，后者也可由其有理范数为幂得到。故 \(f\) 的非平凡偶权 \(k\) 只能出现于 \(A_{1-k}\ne0\) 的位置。另由 \(e_k[\kappa_1]=2\theta_k\)，在 \(A_k\ne0\) 的偶权上圆分单位指数公式给该系数为零。常数项也为零，因为 \(\prod_{i/\pm}\kappa_i=p\)。按秩六谱表，B、C、D 型的每个占据奇权均有占据的反射偶权，故 \(f=0\)。A 型至多留下 \(f(i)=C i^{k_*}\)。若 \(q\mid R_a\)，线性因子与余因子互素，所以 \(q\nmid b+c\)。这时 \(-b/c=\zeta_p^s\bmod\mathfrak q\) 对某个 \(s\ne0\) 成立，而 \(1-\zeta_p^s\equiv(b+c)/c\) 是幂，故 \(f(s)=0\)，进而 \(C=0\)。若 \(2^{k_*}=1\)，即使 \(C\) 未定也有 \(2\psi(w)=f(2)-f(1)=0\)。此证明对 \(q\) 的每颗上素有效。交换 \(a,b\) 处理 \(q\mid b\)。\(q\mid R_aR_b\) 时，非平凡 \(p\) 次单位根已在 \(\mathbf F_q\)，所以 \(q\) 在 \(K/\mathbf Q\) 也完全分裂。最后 \(R_a^p=|(b^p+c^p)/(b+c)|\ge\max(|b|,|c|)^{p-1}/2>1\)，对 \(R_b\) 同理。[秩六的四种谱，§1](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [原整数的中心差分与圆分单位符号](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

<a id="squarefree-side-cofactor-norm"></a>

**一个有理整数的全局范数判据【本稿推导】。** 对任意与 \(p\) 互素的正平方自由整数 \(D\)，固定域 (81) 满足
\[
 D\in N_{L/\mathbf Q}L^\times
 \quad\Longleftrightarrow\quad
       \operatorname{Frob}_{\ell}(L/\mathbf Q)=1\quad(\ell\mid D).
                                                                            \tag{83}
\]
因此秩六的零类分支要求 \(D=\operatorname{rad}(R_aR_b)\) 是这个域的有理范数，这里 \(\operatorname{rad}\) 将每个正素因子取一次。若某颗实际素在 (81) 的交换子层不分裂，就迫使原理想类非零，回到 (71)。

为证 (83)，先看野处。若 \(w_k\) 在 \(K_\lambda\) 为幂，其全局实单位类便给一个处处不分歧的权 \(k\) 根式，与 \(A_{1-k}=0\) 和 \([w_k]\ne0\) 矛盾。各 \(w_k\) 在当地仍属于不同偶权，进入 \(M_{\mathfrak P}\) 时也不会被奇权线 \([\zeta_p]\) 消去。对当地关系同样施 \(\tau-1\)，得 (81) 的 \(2d\) 个根式在 \(M_{\mathfrak P}\) 仍线性独立。故 \(p\) 的分解群是整个 \(\operatorname{Gal}(L/\mathbf Q)\)。所有被开根的元素是单位，\(p\) 外均不分歧。必要性现由非分歧处的范数赋值被剩余次数整除及 \(v_\ell(D)=1\) 得到。反之，支撑上的素全分裂，支撑外非野素处 \(D\) 为单位，且 \(D>0\)，故除了野处外都是当地范数。由 (81) 及野处分解群是全群，最大当地阿贝尔子扩张就是 \(\mathbf Q_p(\mu_{p^2})\)。据当地互反律和范数限制定理，野处的单位范数条件恰为 \(D\equiv1\bmod p^2\)，支撑上的素在 \(M\) 分裂已保证此式。最后用 Tate 的范数原理判据，\(H^3(G_0,\mathbf Z)\) 到各分解群上同调的限制映射含一个恒等分量，\(G_0=\operatorname{Gal}(L/\mathbf Q)\)，故处处当地范数即为全局范数。平方自由条件使即使 \(R_aR_b\) 中重数可被 \(p\) 整除的素也必须接受检验。[当地范数限制，Milne，定理 3.5](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=117) · [Tate 的范数原理判据](https://pure.manchester.ac.uk/ws/portalfiles/portal/55657924/HNP.pdf#page=35)

式 (81) 还给 \(L\cap\mathbf Q(\mu_{p^3})=M\)。由 Chebotarev 定理，每个剩余类 \(1+u p^2\bmod p^3\) 都有在 \(L\) 完全分裂的素数。因此，即使 \(v_p(c)=3\) 时已有定理强制两侧各含一颗第三位非零的素，也不足以违反 (82)。[原坐标的第三位互反，§4](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

目前仍允许 \(H_R\) 为真子空间且两侧余因子的所有素都完全分裂。要排除这一支，须从同一组整数证明 (79) 迫使返回，或给 (83) 的实际整数找出一个非范数理由。这两节使用第二情形中央整数边的局部深度与三个线性因子的整数幂分解。

<a id="original-support-and-the-common-line"></a>

### 9.11 同一整数点三条边的素理想支撑

沿用 §9.9 的第二情形、零理想类及 \(p\ge23\) 的假设。记 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\)、\(\kappa_i=(1-\zeta^i)(1-\zeta^{-i})\)。保留三个整数坐标，置
\[
 n_i=\frac{(a+b\zeta^i)(a+b\zeta^{-i})}{\kappa_i},\qquad
 m_i(d)=\frac{(d+c\zeta^i)(d+c\zeta^{-i})}{(d+c)^2}\quad(d=a,b).
\]
实标签 \(i\) 模正负号。对非零整数 \(D\)，令 \(H(D)\subset A^-\) 为所有 \(q\mid D\) 的所有 \(K\) 上素之类经 \(e^-\) 投影后的张成。它对 \(\Delta\) 稳定。\(H_R\) 仍只取 §9.9 指定的上素。

**中央坐标的全部上素【本稿推导】。** 令 \(W=\langle[n_i],[m_i(a)],[m_i(b)]\rangle\) 为三族实幂类的张成。则
\[
 H_R\subset H(c),\qquad W\subset H(c)^\perp,\qquad
 V_\gamma\subset H_R^\perp .                                                \tag{84}
\]
三族都给不分歧根式。侧边在野处由 \(p\mid c\) 的深度开根，中央边的比在野处有根，而 \(\prod_{i/\pm} n_i=R^p\) 与 \(p\nmid(p-1)/2\) 使每个因子也有根。其余处的理想赋值都是 \(p\) 的倍数。对非野的 \(q\mid c\)，侧因子 \(m_i(d)\equiv1\)。若 \(q\mid a+b\)，中央因子 \(n_i\equiv-ab\)，且 \(a,b\) 模 \(q\) 均为幂，因 \(a+c,b+c\) 是整数 \(p\) 次幂。若 \(q\nmid a+b\)，则 \(q\mid R\)。在**任意**上素写 \(-a/b=\xi^s\)，其中 \(\xi\) 为 \(\zeta\) 的约化，\(s\ne0\)。由 (69) 前的陪集等式及 (79) 的证明，\(\xi\) 为幂且所有 \(1-\xi^j\)（\(j\ne0\)）有同一幂类。若 \(i\ne\pm s\)，分子中的 \(\xi^i-\xi^s,\xi^{-i}-\xi^s\) 各等于一个此类因子乘单位根及符号，故 \(n_i\) 有当地根。唯一余下的实标签由乘积 \(R^p\) 得到，包括其非零赋值。这证明前两项，第三项即 (79)。[三边的理想与野处计算，§4](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

**余维一的严格下降判据【本稿推导】。** 设 \(\dim(A^-/H_R)=1\)，取 \(s_a^p=b+c,\ s_b^p=a+c\)，令 \(R_a=|a/s_a|,\ R_b=|b/s_b|\) 及 \(D_0=|c(a-b)|R_aR_b\)。若整数起点没有一对不同实标签直接开根，且其范数一后继没有 §9.9 所用的线性或等和二次返回，则
\[
 H_R=H(c)=H(D_0),\qquad
 H(D_0a)=H_R\quad\text{或}\quad H(D_0b)=H_R .                              \tag{85}
\]
特别地，若 \(H(D_0a)=H(D_0b)=A^-\)，必能在原实域中取得支撑严格较小的实态。该判据对任意总秩成立。

为证，直接开根失败使 \([n_1]\ne0\)，否则其共轭全为零。由 (84) 有 \(H_R=H(c)\)，且 \(\mathcal L=H_R^\perp=\mathbf F_p[n_1]\) 是 \(\Delta\) 稳定的直线。由乘积 \(R^p\) 及复共轭，存在非平凡偶权 \(k\) 使 \([n_i]=i^k[n_1]\)。若 \(\gcd(k,p-1)>2\)，取该字符核中一个非 \(\pm1\) 的元素即已直接下降。因此只剩 \(\gcd(k,p-1)=2\)。侧边有常数 \(u_a,u_b\in\mathbf F_p\) 使 \([m_i(d)]=u_d i^k[n_1]\)。返回失败又使 \(V_\gamma=\mathcal L\)。所谓一颗素检测这条线，是其当地 \(p\) 次幂类映射在 \(\mathcal L\) 上非零，因而单射。

先取奇素 \(q\mid a-b\)。本原性及 \(p\mid a+b\) 给 \(q\nmid pabc\)。在任意上素写 \(\gamma\equiv-\xi^t\)，因 \(Q\equiv-1\)。当 \(t=0\) 时 \(B_i/B_{-i}\equiv-1\)。当 \(t\ne0\) 时直接约分得 \(B_t/B_{2t}\equiv2\)，而原方程给 \(2\equiv(-c/a)^p\)。两种相位各有一对不同标签的比当地为幂。若该素检测 \(\mathcal L\)，同一对比在全局为幂，即可线性返回。故这些素都消去 \(\mathcal L\)。若 \(2\mid a-b\)，则 \(2\mid c\)，已由 (84) 处理。[坐标差处的整数等式，§1](FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md) · [线性返回的支撑，§4](FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md)

最后取 \(q\mid a\) 的任意上素。由 (75)，\(\xi\) 在此为幂。又 \(c\equiv a+c=s_b^p\)，且 \((-b/c)^p=1\) 于剩余域，故 \(b,c\) 均为幂。若 \(q\nmid b+c\)，写 \(-b/c=\xi^t,\ t\ne0\)。因 \(1-\xi^t=(b+c)/c\) 为幂，\(\kappa_t=-(1-\xi^t)^2/\xi^t\) 及 \(n_t\equiv b^2/\kappa_t\) 都为幂。由于 \([n_t]=t^k[n_1]\)，该素消去整条线。这包括全部 \(q\mid R_a\)，因为 \(\gcd(R_a,b+c)=1\)。互素性也由 \(R_a^p=|(b^p+c^p)/(b+c)|\) 在 \(b+c\) 的素因子处约化为 \(|p c^{p-1}|\) 得到，这些素不整除 \(pc\)。交换 \(a,b\) 处理 \(R_b\)。

若 \(q\mid a\) 且 \(q\mid b+c\)，则 \(m_i(a)\equiv1\)，而 \(m_i(b)\) 的分子约化为 \(c^2\kappa_i\)，其分母本身是有理 \(p\) 次幂。在当地幂类中有 \([m_i(b)]=-[n_i]\)。若该素检测 \(\mathcal L\)，全局系数必为 \((u_a,u_b)=(0,-1)\)。交换坐标可知，任何检测 \(\mathcal L\) 的 \(b\) 上素都要求 \((u_a,u_b)=(-1,0)\)。同一整数点只有一对系数，故 \(a,b\) 至少有一侧的全部上素消去这条线。由 \(H_R\subset H(c)\subset H(D_0)\) 得 (85)。这里的分裂均相对于循环扩张 \(K(\sqrt[p]{n_1})/K\)。整数点仍可能使指定支撑上的素全部分裂，且 (85) 使用了原来的整数坐标。

<a id="rank-six-order-three-real-edge"></a>

**秩六、\(p\equiv1\bmod3\) 的一条指定实边。** 设 \(p\ge37\)。在 (84) 的零类分支，若秩六的整数反例存在，谱表 §1 只容许 A、D 两型。其负权为 \(\rho,-\rho\)，其中 \(\rho\equiv1\bmod3\)，且 \(\dim A_{-\rho}=1\)。对任一模 \(p\) 阶为三的 \(t\)，有
\[
 e_{-\rho}H(c)\ne0\quad\Longrightarrow\quad n_t/n_1\in F^{\times p}.       \tag{86}
\]
实根式与 \(A_\nu\) 配对的权为 \(1-\nu\)。由 (84) 及 \(H(c)\) 的稳定性，左端使整个 \(A_{-\rho}\) 消去 \([n_1]\)。余下的权为 \(1-\rho\)，可被三整除，所以 \(\sigma_t[n_1]=[n_1]\)。两个实标签不同，故这是一条直接严格下降的边。即使 \(H_R\) 的余维大于一也适用。若余维为一且两种取实步的方法都失败，(85) 的公共线只能是与 \(A_{-\rho}\) 对偶的权 \(1+\rho\) 直线，因为权 \(1-\rho\) 已有非平凡的实标签稳定子。此时待检测的循环扩张已由底域类群的这个单重分量确定。对 D 型另有加强。两符号部各为三维，三边共同分裂定理使所有 \(abc\) 上素消去原实范数。故 D 型在 (86) 可用 \(H(abc)\) 代 \(H(c)\)，且这项直接判据也适用于原反变理想类非零的分支。[秩六谱表，§1](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [正负秩相等时的三边定理，§§3–4](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

<a id="reflection-at-the-original-cofactor-primes"></a>

### 9.12 原整数点在三组余因子素处的反射

**命题【本稿推导】。** 设 \(p\ge37\)，第二情形有本原整数点，\(p\mid c\)，普通类群总秩为六。令 \(H=v_p(c)\)，取带符号整数 \(u,s_a,s_b\) 满足
\[
 p(a+b)=(p^H u)^p,\qquad b+c=s_a^p,\qquad a+c=s_b^p.
\]
写 \(R=|c/(p^H u)|,\ R_a=|a/s_a|,\ R_b=|b/s_b|\)。每个坐标的线性部分与其非线性余因子互素，且 \(p\nmid u s_a s_b R R_a R_b\)，见 §§9.9–9.11 的互素分解。取三个**复**因子轨道
\[
 \beta_i=(a+b\zeta^i)/(1-\zeta^i),\qquad
 \alpha_i(d)=(d+c\zeta^i)/(d+c)\quad(d=a,b),\qquad i\in\mathbf F_p^\times .
\]
以 \(W_{\rm all}\) 记它们在 \(K^\times/K^{\times p}\) 中的张成。写 \(\operatorname{loc}_{\mathfrak q}\) 为映到 \(K_{\mathfrak q}^\times/K_{\mathfrak q}^{\times p}\) 的映射，\(W_{\rm all}^-\) 为复共轭变号部分。在首次除点 (67) 的两个分支上，均有
\[
 \operatorname{loc}_{\mathfrak q} W_{\rm all}=0\quad(\mathfrak q\mid cR_aR_b),
 \qquad
 \operatorname{loc}_{\mathfrak q} W_{\rm all}^-=0\quad(\mathfrak q\mid abc).
 \tag{87}
\]
在中央非线性素 \(q\mid R\) 上，所有 \(1-\zeta^i\) 的当地幂类相同。在两侧非线性素 \(q\mid R_aR_b\) 上，这些当地幂类均为零。

**证明。** 三个轨道各自的全乘积是有理 \(p\) 次幂，故均无权零。每项的理想赋值被 \(p\) 整除，在野处是当地幂，因而定义普通不分歧 Kummer 字符。这些事实由原方程的分解和野处深度给出，对原理想类的取值没有要求。由 Kummer 对偶，所有出现的权构成的集合 \(J\) 包含于 \(\{1-\nu:A_\nu\ne0\}\)，权取 \(0,\ldots,p-2\) 的代表。\(A_0=0\) 由到 \(\mathbf Q\) 的范数得到，\(A_{-1}=0\) 由 Herbrand 定理及 \(B_2=1/6\) 得到，\(A_{-2}=0\) 由 Kurihara 推论 3.8 得到。因此 \(1,2,3\notin J\)。原整数点满足六方向定理的深度前提 \(H\ge3\)，故秩六反例的所有负权圆分杯积为零，由谱表 A–D 可知 \(|J|\le4\)。以下只用 \(J=\varnothing\) 或 \(\min J\ge |J|\)，故具备这项权条件的其他总秩也适用。[原整数点的最低深度，§1](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [复因子的全乘积、理想与野处，§5](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md) · [六方向定理 §4](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [秩六谱表 §1](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [Kurihara，推论 3.8](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf#page=9)

固定一颗非野上素 \(\mathfrak q\)，写 \(\xi=\zeta\bmod\mathfrak q\)。在赋值为 \(p\) 的倍数的元素上，去掉均匀元的对应幂，再用剩余域单位模 \(p\) 次幂的同构 \(\psi\) 取值于 \(\mathbf F_p\)。其核恰是当地幂，剩余域含 \(\mu_p\)。对三个轨道中的任何一个 \(U_i\)，幂等元分解给
\[
 P_U(X)=\sum_{j\in J}\psi(e_j[U_1])X^j,\qquad P_U(i)=\psi(U_i)\ (i\ne0),\qquad P_U(0)=0. \tag{88}
\]
次数小于 \(p\) 的 \(m\) 项多项式若在 \(z\ne0\) 处有至少 \(m\) 重零，则恒零。事实上，用 \((X\,d/dX)^h\) 在 \(z\) 处求值，\(0\le h<m\)，所得矩阵是各项次数的 Vandermonde 矩阵乘以可逆对角矩阵。若 \(J=\varnothing\)，(88) 已恒零。

在 \(q\mid c,\ q\ne p\) 时，\(a,b\) 模 \(\mathfrak q\) 都是幂，分别由 \(a+c,b+c\) 得到，两组 \(\alpha_i\) 都约为一。若 \(q\mid a+b\)，则 \(\beta_i\equiv-b\)。若 \(q\mid R\)，则 \(-a/b=\xi^s\) 于剩余域，\(s\ne0\)，且 \(\psi(\xi)=0\)。对 \(i\ne0,s\) 有 \(\beta_i\beta_{s-i}\equiv b^2\xi^s\)。故 \(P_\beta(X)+P_\beta(s-X)\) 有 \(p-2\) 个零点，次数至多 \(p-3\)，因为可能的 \(p-2\) 次首项是奇次并相消。这个多项式遂恒零。由 \(P_\beta\) 在零处至少有 \(\min J\) 重零，知其在 \(s\) 处亦然，故 (88) 及 Vandermonde 论证给 \(P_\beta=0\)，包含 \(\beta_s\) 有正赋值的标签。写 \(L(i)=\psi(1-\xi^i)\)（\(i\ne0\)）。在 \(i\ne0,s\) 处约化 \(\beta_i\) 得 \(L(i-s)=L(i)\)，沿 \(s,2s,\ldots,(p-1)s\) 即得常值。

在 \(q\mid a\) 处，\(\alpha_i(a)\equiv\xi^i\)。比较 (88) 的权一系数给 \(\psi(\xi)=0\)。由 \(a+c=s_b^p\) 及 \((-b/c)^p=1\) 于剩余域，\(b,c\) 也都是当地幂。若 \(q\mid R_a\)，取 \(-b/c=\xi^s,\ s\ne0\)。此时 \(\alpha_i(b)\equiv(\xi^i-\xi^s)/(1-\xi^s)\)。在 \(i\ne s\) 时，标签 \(i,2s-i\) 的比值为 \(-\xi^{i-s}\)，并可取 \(\alpha_0(b)=1\)。在 \(i=s\) 反射固定该点，故 \(P_{\alpha(b)}(X)=P_{\alpha(b)}(2s-X)\) 在全部 \(p\) 个点相等，遂为多项式恒等式。将零处的重零移至 \(2s\ne0\)，得 \(P_{\alpha(b)}=0\)。因 \(1-\xi^s=(b+c)/c\) 是当地幂，上述约化给 \(L(j)=0\) 对所有 \(j\ne0\) 成立。故 \(\beta_i\equiv b\xi^i/(1-\xi^i)\) 也都有根。对 \(q\mid R_b\) 交换 \(a,b\)，中央因子变成 \(-\bar\beta_i\)，得到相同结论。

余下 \(q\mid s_a\) 时，\(q\mid a,\ b=-c\) 于剩余域。由于分母 \(b+c=s_a^p\) 在当地幂类中可去掉，\((\beta_i,\alpha_i(a),\alpha_i(b))\) 的读数依次为 \((-L(i),0,L(i))\)。这里 \(L(-i)=L(i)\)，因为 \(-\xi^{-i}\) 是当地幂。\(q\mid s_b\) 时读数为 \((-L(i),L(i),0)\)。三个轨道的变号部分在两组上素都开根。连同野处即得 (87)。

一个直接的类群推论是，\(W_{\rm all}^-\) 的所有普通字符，包括 (68) 的 \(\chi_Q\)，都经过 \((\mathrm{Cl}(\mathcal O_K[1/(abc)])/p)^+\)。这是对 \(\mathrm{Cl}(K)/p\) 商去每个坐标上素的类。每个原复因子的完整根理想仅支撑在这些素上，故上述字符逐素消去这些根理想，包括按原重数求和后的值。这个结论也覆盖被 \(p\) 整除的重数。

<a id="three-linear-roots-in-type-a"></a>

### 9.13 A 型的三个线性整数根

**命题【本稿推导】。** 设 \(p\equiv1\bmod3\)，其余假设如 §9.12。A、D 两型的 (86) 均适用于 (67) 的两个分支，因为 (87) 已使 \(H(c)\) 消去所有 \(n_i=\beta_i\bar\beta_i\)。以下专取 **A 型**。令 \(k=1+\rho\bmod(p-1)\)，\(\theta=e_k[1-\zeta]\)，以 \(T=K(\sqrt[p]{\theta})\) 表示由此幂类定义的扩张。则 \(T/K\) 是与单重负权 \(A_{-\rho}\) 配对的唯一不分歧次数 \(p\) 扩张。三个非线性余因子 \(R,R_a,R_b\) 的全部上素都在 \(T/K\) 分裂。三个线性根 \(|u|,|s_a|,|s_b|\) 中，至多有一个含有在 \(T/K\) 不分裂的上素。若该根为 \(|u|\)，每个模 \(p\) 阶为三的 \(t\) 都给原实域内的严格下降边 \(n_t/n_1\in F^{\times p}\)。

A 型中 \(A_k=0,\ \dim A_{1-k}=1\)，\(k\) 是非平凡偶权。在此权，赋值被 \(p\) 整除的幂类到 \(\mathrm{Cl}(K)[p]_k\) 的映射目标为零，核是一维单位空间。逐权圆分单位指数公式给出其生成元 \(\theta\)。其中不分歧根式空间由 Kummer 对偶也有维数一，故两空间相等。引入在同一整数点上固定的三个标量
\[
 (e_k[\beta_1],e_k[\alpha_1(a)],e_k[\alpha_1(b)])=(v,x_a,x_b)\theta .
\]
在 \(q\mid R\) 处，(87) 后关于 \(1-\zeta^i\) 的常值结论给 \(\operatorname{loc}_{\mathfrak q}\theta=0\)，因为 \(k\ne0\)。在 \(q\mid R_aR_b\) 处这些类均为零。剩余的素由 (88) 的系数及 §9.12 的三组逐标签读数给出
\[
 \mathfrak q\mid u s_a s_b,\quad\operatorname{loc}_{\mathfrak q}\theta\ne0\quad\Longrightarrow\quad
 (v,x_a,x_b)=
 \begin{cases}
 (0,0,0)&q\mid u,\\
 (-1,0,1)&q\mid s_a,\\
 (-1,1,0)&q\mid s_b .
 \end{cases} \tag{89}
\]
这里在固定上素取权，是对**各共轭的当地读数**作系数提取。具体地，\(\psi(\theta)=(p-1)^{-1}\sum_{i\ne0}i^{-k}L(i)\)。三个取值两两不同，所以两组线性根同时含有检测素就给矛盾。若 \(q\mid u\) 检测，\(v=0\) 使 \(n_1\) 的权 \(k\) 投影为零。其余可能实权只有 \(1-\rho\equiv0\bmod3\)，故 \([n_t]=[n_1]\)。从 \(K\) 到 \(F\) 取范数并用 \(\gcd(2,p)=1\)，即得 \(F\) 中的根。由 (86) 的严格性可下降一步。\(q\mid R\) 的素怎样按原重数相加，都无法在 \(A_{-\rho}\) 产生所需投影。[逐权圆分单位指数公式，Greither](https://numdam.org/articles/10.5802/aif.1299/) · [严格实步](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

<a id="degree-p-norm-of-the-linear-roots"></a>

**平方自由范数判据。** 可将 (89) 用一个只依赖于 \(p,\rho\) 的域检验。\(T/\mathbf Q\) 正规，因为 \(\mathbf F_p\theta\) 稳定。其群是 \(C_p\rtimes\Delta\)，其中 \(C_p=\operatorname{Gal}(T/K)\)，\(\Delta\) 的作用为 \(\omega^{-\rho}\)，且 \(|\Delta|=p-1\) 与 \(p\) 互素，故存在补群。令 \(P\) 为任一补群的固定域，\([P:\mathbf Q]=p\)。以 \(\mathcal I(P)\) 表示在 \(P\) 中惰性的有理素数集合。对 \(x\in\mathbf Q^\times\) 有
\[
 x\in N_{P/\mathbf Q}(P^\times)\quad\Longleftrightarrow\quad
 p\mid v_q(x)\quad(\forall q\in\mathcal I(P)). \tag{90}
\]
对 \(q\ne p\)，Frobenius 在补群的 \(p\) 个陪集上作仿射变换 \(z\mapsto d z+b_0\)，其中 \(d=\omega^{-\rho}(q)\)。若 \(d\ne1\)，此变换有不动点，且 Frobenius 的 \(f=\operatorname{ord}_p(q)\) 次幂在 \(C_p\) 中是恒等，因为 \(1+d+\cdots+d^{f-1}=0\)。若 \(d=1\)，该素在 \(P\) 惰性恰当 \(b_0\ne0\)，也恰当其在 \(K\) 的上素于 \(T/K\) 不分裂，因为 \(p\nmid f\)。野素在 \(K\) 主，故在 \(T/K\) 分裂，\(P\) 中 \(p\) 的剩余次数也为一。必要性由范数赋值得到。反向，在不分裂处 \(T/K\) 为不分歧次数 \(p\) 扩张，所有当地单位都是范数，赋值条件恰为 (90) 的右侧。其余处均可取当地范数。对循环扩张 \(T/K\) 用 Hasse 范数定理得 \(N_{T/K}y=x\)。于是 \(N_{P/\mathbf Q}N_{T/P}y=x^{p-1}\)，又 \(N_{P/\mathbf Q}x=x^p\)，两式相除给出 \(x\) 的范数表示。[Milne，循环扩张的 Hasse 范数定理 VIII.3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

记 \(\operatorname{rad}(m)=\prod_{q\mid m}q\) 对 \(m\ne0\) 成立，并取 \(\operatorname{rad}(\pm1)=1\)。由 (89)–(90)，\(\operatorname{rad}(u),\operatorname{rad}(s_a),\operatorname{rad}(s_b)\) 至少有两个是 \(P\) 的有理范数。中央那个若非范数，(86) 即给严格实步。使用平方自由部分可检出在原根中重数为 \(p\) 的倍数的素。三个都为范数的配置仍须由原方程处理。

<a id="localized-real-class-group-at-the-original-point"></a>

**首次除点的实子域条件。** 保持 A 型，令 \(F_0=K^{\langle-1,t\rangle}\)，其中 \(t\) 模 \(p\) 的阶为三。写 \(d_+=\dim_{\mathbf F_p}\bigl(\mathrm{Cl}(\mathcal O_{F_0}[1/(abc)])/p\bigr)\)。由 (87) 有
\[
 \dim_{\mathbf F_p} W_{\rm all}^-\le d_+\le2,\qquad
 d_+=0\ \Longrightarrow\ Q\in K^{\times p}. \tag{91}
\]
为证，\([K:F_0]=6\) 与 \(p\) 互素。理想延拓与范数的两次复合依次是乘六与六个自同构之和，因此延拓把 \(F_0\) 的类群模 \(p\) 同构到 \(K\) 类群模 \(p\) 的不变部。在两域同时逆转 \(abc\) 后同样成立。A 型的全部正部都在 \(1-\rho\) 权，维数二，被 \(\langle-1,t\rangle\) 固定，因此局部化后的不变部正是该商的正部。由 (87) 后的字符分解和 Kummer 对偶的单射即得 (91)。特别地，若坐标上素的类生成 \(\mathrm{Cl}(F_0)/p\)，(67)、(73) 就给首次除点及支撑严格较小的范数一态。若 \(d_+=1\)，三组原因子的变号字符至多共占一条线。目前尚未证明原坐标必使 \(d_+=0\)，或上述首步能在全部后继重复。

<a id="opposite-sign-cofactor-primes"></a>

### 9.14 三个幂差的素因子

仍设第二情形有本原整数点，\(p\ge37,\ p\mid c,\ \dim A=6\)。用 §9.12 的三个轨道、局部映射 \(\psi\) 和标签多项式 \(P_U\)。置
\[
 D_{xy}=\Phi_p(x,y)=\frac{x^p-y^p}{x-y},\qquad
 D_*=D_{ab}D_{ac}D_{bc}.
\]
三个坐标两两不同，否则本原性会使剩余坐标的 \(p\) 次幂为 \(\pm2\)。若两坐标互为相反数，第三个就为零。因此任一对的绝对值至少有一个大于一。每个 \(D_{xy}>1\)，因为同号时差商至少为 \(\max(|x|,|y|)^{p-1}\)，异号时至少为其一半，且 \(\max(|x|,|y|)\ge2\)。若 \(\ell\mid D_{xy}\)，则 \(\ell\nmid xy\)。\(x\equiv y\bmod\ell\) 只容许 \(\ell=p\)，而 \(a,b,c\bmod p\) 为互异的 \(a,-a,0\)。因此 \(x/y\bmod\ell\) 恰有阶 \(p\)，\(\ell\equiv1\bmod p\)。原方程给第三个坐标的 \(p\) 次幂为 \(-2y^p\bmod\ell\)，所以 \(\ell\nmid pabc\)，且 \(2\) 在 \(\mathbf F_\ell\) 为 \(p\) 次幂。若该素属于两个差商，三项 \(p\) 次幂均相等，迫使 \(\ell=3\)，故三个差商的素支撑互不相交。

**定理【本稿推导】。** 在 \(K\) 的任一 \(\mathfrak l\mid\ell\mid D_*\) 处，两条侧边的每个 \(\alpha_i(a),\alpha_i(b)\) 都是当地 \(p\) 次幂，且 \(\ell\equiv1\bmod p^2\)。在 \(\ell\mid D_{ac}D_{bc}\) 时，对每个 \(i\ne0\) 还有
\[
 \operatorname{loc}_{\mathfrak l}[1+\zeta^i]=
 \operatorname{loc}_{\mathfrak l}[\beta_i/\bar\beta_i]=
 \operatorname{loc}_{\mathfrak l}[\beta_{2i}/\beta_i]=0 . \tag{92}
\]
这三批素来自原方程三项 \(p\) 次幂的两两作差，均在 (87) 的坐标支撑之外。

**权的范围。** §9.12 已有 \(|J|\le4\) 且权 \(0,1,2,3\) 消失。Herbrand 定理和 \(B_4=-1/30\) 给 \(A_{-3}=0\)。Dutour Sikirić、Elbaz-Vincent、Kupers、Martinet 的推论 7.1 给 \(A_{-4}=0\)。由对偶，(88) 的 \(J\) 若非空则 \(\min J\ge6\)。以下的 \(P_U,P_U',P_U''\) 各至多四项，次数均小于 \(p\)。由 §9.12 的 Vandermonde 引理，其中任何一个在非零点有四重零就恒零。若 \(J\) 为空，所有 \(P_U\) 已为零。[特征 \(p-5\) 的消失，推论 7.1](https://arxiv.org/pdf/1910.11598#page=20)

**中央差商。** 在 \(\ell\mid D_{ab}\) 固定 \(\xi=\zeta\bmod\mathfrak l,\ a/b=\xi^s,\ s\ne0\)，以 \(w=\psi(\xi)\) 记单位根的读数。写 \(P_a=P_{\alpha(a)},\ P_b=P_{\alpha(b)}\)。由于 \(a+c,b+c\) 本身是有理 \(p\) 次幂，由 \(a+c\xi^i=\xi^s(b+c\xi^{i-s})\) 得
\[
 P_a(X)=P_b(X-s)+s w . \tag{93}
\]
这在全部 \(p\) 个标签成立，取 \(\alpha_0(a)=\alpha_0(b)=1\)，因而是多项式恒等式。\(P_a'\) 在零处至少有四重零，故 \(P_b'\) 在 \(-s\) 也有四重零。于是 \(P_b'=0\)，继而由次数及零常项得 \(P_b=P_a=0,\ w=0\)。因 \(\ell\) 在 \(K\) 全分裂，\(w=0\) 等价于 \(p^2\mid\ell-1\)。

**侧差商。** 在 \(\ell\mid D_{bc}\) 写 \(b/c=\xi^s\)。此时 \(\alpha_i(b)=(\xi^s+\xi^i)/(\xi^s+1)\) 于剩余域成立，故 \(P_b(X)-P_b(2s-X)=(X-s)w\)。取二阶导数，将 \(P_b''\) 在零处的四重零移到 \(2s\)，得到 \(P_b=0,\ w=0\)。所以全部 \(1+\xi^j\) 的幂类相同，取 \(j=0\) 得其共同类是 \([2]=0\)。令 \(L(i)=\psi(1-\xi^i)\) 对 \(i\ne0\) 成立。因而 \(L(2i)=L(i)=L(-i)\)。再由 \(a+b\xi^i=a+c\xi^{i+s}\) 及 \(a+c\) 为幂，得 \(P_\beta(i)=P_a(i+s)-L(i)\) 对 \(i\ne0\) 成立。因此
\[
 P_\beta(2X)-P_\beta(X)=P_a(2X+s)-P_a(X+s). \tag{94}
\]
在零处两边也都为零。比较 \(X^m,\ 1\le m\le4\) 的系数，左边为零，右边为 \((2^m-1)P_a^{(m)}(s)/m!\)。四个系数因子在 \(p\ge37\) 时非零，故 \(P_a'\) 在 \(s\) 有四重零，得 \(P_a=0\)。于是 \(P_\beta(i)=-L(i)\)，其偶性与倍号不变性给 (92)。在 \(\ell\mid D_{ac}\) 交换 \(a,b\)，中央因子变为 \(-\bar\beta_i\)，结论相同。

<a id="central-difference-character-or-order-three-root"></a>

**A 型中央差商的二择一【本稿推导】。** 加上 \(p\equiv1\bmod3\) 及 A 型假设，取 \(\rho,k,\theta,v\) 如 (89)，取 \(t\) 模 \(p\) 的阶为三。对每颗 \(\mathfrak l\mid D_{ab}\) 有
\[
 \operatorname{loc}_{\mathfrak l}[Q]\ne0
 \quad\Longrightarrow\quad
 2^\rho=1\bmod p,\qquad v=0,\qquad n_t/n_1\in F^{\times p}. \tag{95}
\]
因此只要这条实边尚无根，原点字符就在 \(D_*\) 的**每颗**上素消失。

取上文 \(a/b=\xi^s\)，已有 \(w=0\)。令 \(M(i)=\psi(1+\xi^i)\) 遍历 \(\mathbf F_p\)，并令 \(L(0)=0\)，将两函数插值为次数至多 \(p-1\) 的多项式。\(M,L\) 都是偶函数，且 \(M(X)=L(2X)-L(X)\)，在零处用 \(\psi(2)=0\)。写 \(m_j,l_j\) 为相应系数。此处的源权只可能为奇权 \(\rho\) 和偶权 \(k=\rho+1,\ k_0=p-\rho\)，取 \(1,\ldots,p-2\) 中的代表。对 \(i\ne0\)，\(P_\beta(i)=\psi(b)+M(i-s)-L(i)\)。对不同于零的次数 \(j<p-1\) 可直接比较该等式的系数，因为在 \(i=0\) 改值只改变常数项及 \(p-1\) 次项。对共轭取差则在全部标签给
\[
 M(X-s)-M(X+s)=zX^\rho,\qquad z=\psi(Q).
\]
若 \(z\ne0\)，偶多项式 \(M\) 的次数恰为 \(k\)。因此 \(m_k=(2^k-1)l_k\ne0\)，且比较 \(X^{k-3}\) 给
\[
 m_{k-2}=-\frac{k(k-1)}6 s^2m_k .
\]
若 \(j=k-2=k_0\)，因 \(A_{k_0}\ne0\)，逐权圆分单位指数公式使 \(e_{k_0}[1-\zeta]=0\)。于是 \(l_j=0\)，\(m_j=(2^j-1)l_j=0\)，与上式冲突。其余情形中 \(j=k-2\) 是 \(P_\beta\) 缺少的偶权。其零系数给 \(l_j=m_j+\binom{k}{2}s^2m_k=k(k-1)s^2m_k/3\)。代入 \(m_j=(2^j-1)l_j\) 得 \(2^{k-1}=1\bmod p\)。最后，\(l_k=\psi(\theta)\ne0\)，而 \(P_\beta\) 的 \(k\) 次系数一方面为 \(v l_k\)，另一方面为 \(m_k-l_k=(2^k-2)l_k=0\)。故 \(v=0\)。由 §9.13，只剩被 \(t\) 固定的实权 \(k_0\)，即得 (95) 及严格实步。若 \(z=0\)，平移 \(2s\) 使 \(M\) 为常数，由 \(M(0)=0\) 得 \(M=0\)，进而 \(P_\beta(2i)=P_\beta(i)\)。[逐权单位指数](https://numdam.org/articles/10.5802/aif.1299/) · [指定实边的严格性](#three-linear-roots-in-type-a)

<a id="difference-prime-spans-and-first-division"></a>

### 9.15 三组坐标差在同一个实类群商中的约束

保持 §9.13 的 A 型。取同一个实子域 \(F_0=K^{\langle-1,t\rangle}\)，将 (91) 中逆转的整数扩大为 \(abcD_*\)，置
\[
 B=\mathrm{Cl}(\mathcal O_{F_0}[1/(abcD_*)])/p .
\]
以 \(U,V,W\subset B\) 依次表示 \(a-b,b-c,c-a\) 的全部上素之类在这个商中的张成。已逆转的素按零类计。写 \(O_d=\alpha_1(d)/\bar\alpha_1(d)\)（\(d=a,b\)）。若指定实边 \(n_t/n_1\) 无根，则 (87)、(92)–(95) 使 \(Q,O_a,O_b\) 的三个普通字符都经过 \(B\)。以 \(\zeta\) 识别系数，依次记其为 \(X,Y,Z\in B^\vee\)；由 (91)，\(\dim B\le2\)。

**定理【本稿推导】。** 若该实边无根，则
\[
 X\in\bigl(B/(U+(V\cap W))\bigr)^\vee. \tag{96}
\]
特别地，若 \(U+(V\cap W)=B\)，原实边与首次除点必有一项成立。前者给 \(F\) 上的严格实步，后者由 (67)、(73) 给 \(K\) 上支撑严格较小的范数一态。若 \(\dim B=1\)，只需 \(U\ne0\)，或 \(V,W\) **各自**非零。这里可以用两颗不同的有理素在同一条类群线上给出矛盾。所有交集都在上述商中取。

为证，取三个坐标差上不在 \(abcD_*\) 的素 \(q\)。由互素性和原方程，所有原复因子在这些素处均为单位。若 \(a=b\bmod q\)，则 \(Q\equiv-1,\ O_a\equiv O_b\)。若 \(b=c\bmod q\)，则 \(\sigma_i O_b\equiv\xi^i\)。因 \(O_b\) 的权一分量为零，故 \(\psi(\xi)=0\)。恒等式 \(Q=-\zeta^{-1}(a+b\zeta)/(a+b\zeta^{-1})\) 随即给 \(\psi(Q)=\psi(O_a)\)。若 \(a=c\bmod q\)，同样有 \(\psi(O_a)=\psi(\xi)=0\)，交换 \(a,b\) 将 \(Q\) 变为 \(Q^{-1}\)，故 \(\psi(Q)=-\psi(O_b)\)。这里各符号只比较同一颗上素的值。从 \(K\) 的上素降到 \(F_0\) 的下素，三个普通字符的值同时乘以同一非零标量，因相对剩余次数整除六且延拓与范数在不变部的复合为乘六。故在整个张成空间上有
\[
 \begin{array}{c|ccc}
     &X&Y&Z\\ \hline
 U&0&Y&Y\\
 V&X&X&0\\
 W&X&0&-X
 \end{array} \tag{97}
\]
其中每行都是限制到该行子空间后的等式。于是 \(X\) 消去 \(U\)，且在 \(V\cap W\) 上 \(X=Y=0\)，证明 (96)。

还可精确判断这些线性等式的证明能力。任给消去 \(U+(V\cap W)\) 的 \(X\)，在 \(V\) 上令 \(Y=X\)、在 \(W\) 上令 \(Y=0\)。两值在交上一致，可线性延拓至 \(B\)。取 \(Z=Y-X\) 即满足整个 (97)。这说明 (96) 给出了这三组读数对中央字符的全部线性约束。这样的形式解是否来自一个实际整数点，仍由根理想、杯积及原方程决定。三差的乘积另给 \(\Gamma+\bar\Gamma=(a-b)(b-c)(a-c)\)，其变号字符 \(X+Z-Y\) 也消去三个差的全部上素。[三因子迹及其原理想，§§1–3](SECOND_CASE_THREE_FACTOR_TRACE_AND_ORIGINAL_ROOT.md)

若 \(\rho<(p-1)/2\)，还有一个与原坐标无关的输入可用于余下的一条线。将 (72) 的固定范数像 \(e_{p-\rho}N_{L/K}(B_L^G)\) 经 (91) 的不变部识别及商映射送入 \(B\)，记像为 \(N\)。由 (72)、(96)，无指定实根时，\(\chi_Q\) 经过 \(B/(U+(V\cap W)+N)\)。这里先在 \(B\) 中相交，最后才加入只对 \(X\) 已证的范数约束。若 (96) 的商为一维，\(N\) 在这条商线上有一个非零像即强制首次除点。尚须从同一个整数点或这个固定范数像排除余商上的非零实际字符，且首步之后仍有返回或迭代问题。[固定范数像 (72)](#rank-six-ordered-cup-inputs) · [首次除点 (67)](#first-division-from-the-original-ideal)

<a id="one-residual-difference-and-its-weighted-ideals"></a>

**只有一组坐标差读出余下方向时的实际根。** 设 \(\dim B=1,\ U=W=0,\ V=B\)，仍假定指定实边无根。(97) 现在给出全局等式 \(Y=X,\ Z=0\)。故 \(O_b,\ Q/O_a,\ \Gamma/\bar\Gamma\) 均在 \(K\) 开 \(p\) 次根。这里
\[
 \Gamma=\frac{(a+\zeta b)(b+\zeta c)(c+\zeta a)}{\zeta(1-\zeta)},\qquad
 \Gamma/\bar\Gamma=QO_b/O_a,\qquad
 \Gamma+\bar\Gamma=(a-b)(b-c)(a-c).
\]
将 \(\gamma^p=\Gamma/\bar\Gamma\) 的任一根固定，写 \((\Gamma)=J^p\)。对每个 \(j\in\mathbf F_p\)，理想 \((1+\zeta^j\gamma)\bar J\) 由 \(F\) 的整理想 \(\mathfrak d_j\) 延拓而来。这 \(p\) 个理想两两互素，乘积为 \(((a-b)(b-c)(a-c))\mathcal O_F\)。因 \(J\) 支撑在 \(abc\)，将 \(\mathfrak d_j\) 延拓到 \(K\) 并逆转 \(abc\) 后成为主理想。再从 \(K\) 向 \(F_0\) 取范数，所得是 \(N_{F/F_0}\mathfrak d_j\) 的平方，故 \(N_{F/F_0}\mathfrak d_j\) 在 \(B\) 的类为零。[根理想的实下降与互素性，§4](SECOND_CASE_THREE_FACTOR_TRACE_AND_ORIGINAL_ROOT.md)

在每个 \(\mathfrak d_j\) 内，取属于整数 \(b-c\) 的那一份完整重数，构成 \(\mathfrak d_{j,bc}\)。具体地，取整除 \(\mathfrak d_j\) 的每颗 \(F\) 素，赋予它在 \((b-c)\mathcal O_F\) 中的重数。另两个坐标差也分别如此取，即使某素整除多个差，其各份重数的和仍是原重数。另两份的范数类分别落在 \(U,W\)，因此
\[
 [N_{F/F_0}\mathfrak d_{j,bc}]=0\in B\quad(j\in\mathbf F_p). \tag{98}
\]
这给剩余的一组坐标差以 \(p\) 条逐标签约束。某标签若只有一项非零类且其重数与剩余次数的乘积不被 \(p\) 整除，就与 (98) 冲突。换一个 \(\gamma\) 只会置换这些标签。对称地，若 \(\dim B=1,\ U=V=0,\ W=B\)，则 \(Y=0,\ Z=-X\)，\(O_a,\ QO_b,\ \Gamma/\bar\Gamma\) 均有根，(98) 改取 \(c-a\) 的那一份重数。这些结论给出了该分支必须实现的实际根和分别为零的理想类。所有标签都满足等式时，中央字符仍可能非零。

<a id="fixed-extension-and-the-remaining-line"></a>

### 9.16 幂差在固定扩张中的范数与余下一条字符

沿用 §9.15 的秩六 A 型，设 \(\rho<g=(p-1)/2\)，且 \(n_t/n_1\) 在 \(F\) 无 \(p\) 次根。为区分 §9.13 的权 \(k=1+\rho\) 与 (72) 的根式，写 \(m=p+1-2\rho,\ i=2\rho-1,\ \nu=p-\rho,\ L=K(\sqrt[p]{\theta_m})\)，其中 \(\theta_m=e_m[1-\zeta]\)。由 §9.7，\(L/K\) 循环、次数为 \(p\)，在唯一的野素全分歧，在其余素不分歧。

**定理【本稿推导】。** 令 \(R=|c/(p^Hu)|\) 如 §9.12。下列整数的每颗有理素因子在 \(K\) 的全部上素均于 \(L/K\) 完全分裂。取这些素时使用的整数为
\[
      abR\,D_*(b-c)(c-a). \tag{99}
\]
若 \(2^i\ne1\bmod p\)，还可加入 \(a-b\) 的全部素因子。特别对三对坐标 \((x,y)=(a,b),(a,c),(b,c)\) 以及每个 \(j\ne0\bmod p\)，都有
\[
                    x-y\zeta^j\in N_{L/K}L^\times . \tag{100}
\]
这给出了同一个固定域中的全局范数方程。

为证，在非野素用 §9.12 的 \(\psi,\xi\)，对非零标签写 \(\lambda(h)=\psi(1-\xi^h)\)。其在乘法群 \(\mathbf F_p^\times\) 上的权 \(m\) 系数正是 \(\psi(\theta_m)\)。原点三个轨道的偶权只可能是 \(k,\nu\)，而 \(m\) 是非零偶权，既不等于 \(k\) 也不等于 \(\nu\)。这两个等式分别要求 \(3\rho=p\) 与 \(\rho=1\)。故常数以及三个轨道的标签多项式均无权 \(m\) 系数。

在 \(R\) 的上素，\(\lambda\) 为常值。在 \(R_aR_b\) 的上素它恒零，在 \(s_as_b\) 的上素它等于 \(-P_\beta\)，见 §9.12。这涵盖 \(abR\)。在 \(D_{bc}\) 上已有 \(\lambda=-P_\beta\)，在 \(D_{ac}\) 上交换 \(a,b\) 后亦然，交换将 \(\beta_h\) 改为 \(-\bar\beta_h\)。在 \(D_{ab}\) 上，由实边无根及 (95) 得 \(\psi(Q)=0\)，故 §9.14 的 \(M(h)=\psi(1+\xi^h)\) 恒零，此时 \(\lambda(h)=\psi(b)-P_\beta(h)\)。

在 \(b\equiv c\bmod q\) 处，\(a+c\) 为 \(p\) 次幂，且 \(a+b\xi^h=a+c\xi^h\) 在剩余域中非零。否则 \(a^p=-c^p\) 与原方程将给 \(b=c=0\bmod q\)，违反本原性。因此 \(\lambda(h)=P_a(h)-P_\beta(h)\)。交换 \(a,b\) 处理 \(a\equiv c\bmod q\)。这些计算也涵盖 \(q=2\)，只用到 \(\xi\) 的阶是 \(p\)。在上述所有地方，\(\psi(\theta_m)=0\)，即得 (99)。若 \(a\equiv b\bmod q\)，则 \(P_\beta(h)=\psi(a)+\lambda(2h)-2\lambda(h)\)，来自 \(1+\xi^h=(1-\xi^{2h})/(1-\xi^h)\)。比较权 \(m\) 给 \((2^m-2)\psi(\theta_m)=0\)，且 \(2^m=2\) 等价于 \(2^i=1\bmod p\)。

对 (100)，\(N_{K/\mathbf Q}(x-y\zeta^j)=D_{xy}\)，故其非野素支撑都在 (99) 内，在这些素处每个元素都是当地范数。其余非野素处它是单位，在不分歧扩张中也是当地范数。复处无条件。全局互反律使唯一剩余的野处的当地范数剩余符号也平凡，循环扩张的 Hasse 范数定理遂给 (100)。同证适用于任何非野素支撑落在 (99) 的 \(K^\times\) 元素。[循环扩张的互反律与 Hasse 范数定理，Milne VIII.3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

三组差商还联系到 §9.13 的不分歧扩张 \(K(\sqrt[p]{\theta_k})/K\)。若 \(D_*\) 的某颗上素在该扩张不分裂，则必有 \(2^k=1\bmod p\) 及 \((v,x_a,x_b)=(-1,0,0)\)。事实上，在该素处总有 \(\lambda(2h)=\lambda(h)\)，而 \(P_\beta\) 的权 \(k\) 系数为 \(-\psi(\theta_k)\)，两侧多项式由 §9.14 恒零。比较系数并用 \(\psi(\theta_k)\ne0\) 即得断言。这个三元组与 (89) 的三个取值各不相同，故此时 \(abc\) 的每颗上素反而都在该不分歧扩张分裂。

<a id="first-two-class-group-layers-at-the-difference-primes"></a>

**剩余字符的精确判据【本稿推导】。** 置 \(M_L=\mathrm{Cl}(\mathcal O_L[1/p])/p\)，取 \(\tau\) 生成 \(G=\mathrm{Gal}(L/K)\)，写 \(I=(\tau-1)\)。令 \(P=B/(U+(V\cap W))\) 为 (96) 的商，\(\pi:A_\nu\twoheadrightarrow P\) 为 (91) 后的自然映射，\(H_0=\ker\pi\)。定义 \(C_\rho=(I M_L/I^2 M_L)_\rho\)。范数给 \(M_L/I M_L\simeq A\)。将 \(a_0\in A_\nu\) 按此同构提升到 \(z\in M_L\)，置 \(\partial_\nu a_0=(\tau-1)z\bmod I^2M_L\)。则
\[
 \ker\partial_\nu=e_\nu N_{L/K}(M_L^G),\qquad
 P/\pi(e_\nu N_{L/K}(M_L^G))\ \simeq\ C_\rho/\partial_\nu(H_0). \tag{101}
\]
第一式来自 \((\tau-1)z\in I^2M_L\) 当且仅当 \(z\) 模 \(IM_L\) 有一个不动代表。模 \(I^2\) 的共轭作用使 \(\partial\) 把权 \(\nu\) 移到 \(\nu+i\equiv\rho\bmod(p-1)\)，并满射到该权。第二式由两次取商得到。范数的余不变量同构在此使用唯一野素全分歧。[McCallum–Sharifi 引理 6.1](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=15) · [底域范数与第二层 (4a)](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

先前共同范数定理中的无例外集合 \(S_0\) 已删去这里的 \(i\)，因为 \(i=-(1-\rho-\rho)\bmod(p-1)\)。因此该定理并未预先决定 \(C_\rho\) 的维数。[共同圆分扩张的适用下标 (1)](FERMAT_RANK_SIX_SIMULTANEOUS_CYCLOTOMIC_NORMS_AND_RELATIONS.md)

若 \(\dim P=1\)，则 \(H_0\) 是二维 \(A_\nu\) 中的一条线。\(\dim C_\rho=0\) 时 (72) 强制首次除点。\(\dim C_\rho=1\) 时，这项范数约束消去最后一维的充要条件为 \(\partial_\nu(H_0)\ne0\)。\(\dim C_\rho=2\) 时，固定范数像的权 \(\nu\) 分量为零。(99) 使这里的值可直接在原点的若干素上写出。对 \(K\) 中在 \(L/K\) 分裂的 \(\mathfrak q\)，任选其上一颗 \(\mathfrak Q\)，有
\[
 \partial_\nu(e_\nu[\mathfrak q])
       = e_\rho\bigl([\tau\mathfrak Q]-[\mathfrak Q]\bigr)
                       \pmod{I^2M_L}. \tag{102}
\]
因为 \(N_{L/K}\mathfrak Q=\mathfrak q\)，而更换延拓素只把差改变一个 \(I^2M_L\) 中的元素。特别是 \(q\mid abR D_*\) 时 \(e_\nu[\mathfrak q]\in H_0\)，因为这些素已在 \(B\) 逆转。在一维 \(C_\rho\) 中，其中一项 (102) 非零就足以首次除点。若 \(q\mid(b-c)(c-a)\)，还须确认所用类或线性组合属于 \(H_0\)。素的分裂已给出可取的提升，式 (102) 的非消失仍待从原坐标证明。

<a id="comparing-lifts-at-one-coordinate-difference"></a>

**仅用同一个坐标差的素来比较。** 进一步取 (98) 中 \(\dim B=1,\ U=W=0,\ V=B\) 的分支，记 \(d=b-c\)。此时 \(P=B\)。写 \(j_0:\mathrm{Cl}(F_0)/p\hookrightarrow A_\nu\) 为理想延拓。由 \(V=B\)，可选 \(d\) 的一颗 \(F_0\) 上素 \(\mathfrak p_*\)，使 \(a_*=j_0[\mathfrak p_*]\) 在 \(P\) 的像非零。保留 (98) 的全部原重数，置 \(h_j=j_0[N_{F/F_0}\mathfrak d_{j,bc}]\)。每个 \(h_j\in H_0\)。因此有充分条件
\[
 \partial_\nu a_*\in
       \big\langle\partial_\nu h_j:j\in\mathbf F_p\big\rangle
             \quad\Longrightarrow\quad Q\in K^{\times p}. \tag{103}
\]
事实上，从 \(a_*\) 减去相应 \(h_j\) 的线性组合就得到 \(\ker\partial_\nu\) 中一个投到 \(P\) 非零的元，应用 (72)、(101) 即可。若有一个 \(h_j\ne0\)，它就生成 \(H_0\)；此时 (103) 的左侧是 (72) 消去最后一维的充要条件。这个充分判据也包含 \(\partial_\nu a_*=0\) 的情形。

式 (103) 两边都能用 \(d\) 的上素在 (102) 中的值写出。对 \(\mathfrak q\) 位于 \(\mathfrak p_0\subset\mathcal O_{F_0}\) 之上，有 \(j_0[\mathfrak p_0]=(6/f(\mathfrak q/\mathfrak p_0))e_\nu[\mathfrak q]\)，因为延拓与范数的复合等于 \(\langle-1,t\rangle\) 的群和，其在 \(A\) 上等于 \(6e_\nu\)。按理想范数的剩余次数及 \(\mathfrak d_{j,bc}\) 的重数相加，就给出每个 \(\partial_\nu h_j\)。若首次除点失败，且其中一个 \(\partial_\nu h_j\) 非零，则它与 \(\partial_\nu a_*\) 线性无关。于是 \(C_\rho\) 为二维，\(\dim (M_L)_\rho\ge5\)，因为第零层 \(A_\rho\) 已是三维。这里在 \(M_L\) 上可取任一 \(\Delta\) 补群，其阶与 \(p\) 互素。在 \(U=V=0,\ W=B\) 的分支对 \(d=c-a\) 有同样结论。尚待证明的是，由三因子根给出的这 \(p\) 份实际分解是否强制 (103)，或排除其失败时的类群配置。

<a id="cyclotomic-cup-and-the-first-moment-of-the-labels"></a>

### 9.17 同一坐标差的标签一阶矩

保持秩六 A 型、\(p\equiv1\bmod3\)。设指定阶三实边无根，且 (98) 中 \(B\) 一维，\(U=W=0,\ V=B\)，取 \(d=b-c\)。本节先允许 \(\rho\) 在 \((p-1)/2\) 的任一侧。取 \(v^p=O_b,\ w^p=Q/O_a\) 于 \(K\)，用 \(\gamma=vw\) 给 \(d\) 的素分配 (98) 的标签。设 \(C=K(\eta),\ \eta^p=\zeta,\ \tau\eta=\zeta\eta\)。以 \(S_1\) 记 \(pabR\) 的全部上素及无穷处，其中 \(R\) 如 §9.12。写 \(A'_\nu=(\mathrm{Cl}(\mathcal O_{K,S_1})/p)_\nu\)，\(l:A_\nu\to A'_\nu\) 为局部化。记 \(\chi_\zeta\) 为 \(C/K\) 中取 \(\chi_\zeta(\tau)=1\) 的字符。只允许野素和无穷处时，记 \(\mathcal C(z)=\chi_\zeta\cup z\in A\)，使用 §9.7 的类群识别。

**定理【本稿推导】。** 以加法写幂类，置 \(z_\nu=e_\nu([\alpha_1(b)]-[\alpha_1(a)]-[\beta_1])\)。它是原点的一个偶权不分歧根式。用 (103) 的 \(h_j=j_0[N_{F/F_0}\mathfrak d_{j,bc}]\)，有
\[
 l\!\left(\sum_{j=0}^{p-1} j\,h_j\right)=3\,l\big(\mathcal C(z_\nu)\big),
 \qquad \mathcal C(z_\nu)\in H_0=\ker(A_\nu\longrightarrow B). \tag{104}
\]
这里仅对 \(pabR\) 局部化，\(d\) 中其余素的重数均保留。换根使所有标签共同平移，而 \(\sum_jh_j=0\) 来自 \(\prod_j\mathfrak d_{j,bc}=(d)\)，故左侧与根的选择无关。

**证明。** 同一个 \(d\) 在两个范数里出现。直接通分得
\[
 \begin{aligned}
 N_{C/K}(v-\eta)&=O_b-\zeta=\frac{(1-\zeta)d}{b+c\zeta^{-1}},\\
 N_{C/K}(1+\eta w)&=1+\zeta Q/O_a
       =\frac{-a d(\zeta-\zeta^{-1})}{(a+b\zeta^{-1})(a+c\zeta)},\\
 y&=\frac{1+\eta w}{v-\eta},\qquad
 N_{C/K}y=\Xi=\frac{a(1+\zeta)(b\zeta+c)}
                         {\zeta(a+c\zeta)(a\zeta+b)} .
 \end{aligned} \tag{105}
\]
\(\beta_1,b+c\zeta,a+c\zeta\) 的理想分别支撑在 \(R,R_a,R_b\) 上，\(R_a\mid a,\ R_b\mid b\)。因此在 \(S_1\) 外，\(v,w\) 是单位，(105) 的前两个范数理想都恰为 \((d)\)。对 \(\mathfrak q\mid d,\ \mathfrak q\notin S_1\)，有 \(O_b\equiv\zeta\)，故 \(C/K\) 在 \(\mathfrak q\) 分裂。在其上恰有一素 \(\mathfrak Q\) 使 \(\eta\equiv v\)。若 (98) 给它下方的实素标签 \(j\)，则 \(vw\equiv-\zeta^{-j}\)。唯一消去 \(1+\eta w\) 的延拓素是 \(\tau^{-j}\mathfrak Q\)，因为在 \(\tau^s\mathfrak Q\) 有 \(\eta\equiv\zeta^{-s}v\)。两个因子都取全部重数 \(v_{\mathfrak q}(d)\)。

按标签将选出的 \(\mathfrak Q\) 以该重数组成 \(C\) 的 \(S_1\)-理想 \(\mathfrak D_j\)，并置
\[
 \mathfrak T=\prod_{j=0}^{p-1}\prod_{s=1}^{j}\tau^{-s}\mathfrak D_j,
 \qquad (y)=\mathfrak T^{\,1-\tau},\qquad
 N_{C/K}\mathfrak T=\prod_{j=0}^{p-1}(\mathfrak d_{j,bc}\mathcal O_{K,S_1})^{j}.
 \tag{106}
\]
中间等式逐标签相消。由于 \(\Xi\) 是 \(S_1\)-单位且是 \(y\) 的范数，它与 \(\zeta\) 的全部当地 Hilbert 符号为一。McCallum–Sharifi 定理 2.4 以 \(\tau\eta/\eta=\zeta\) 为取向，把 \(\chi_\zeta\cup[\Xi]\) 给成 \([N_{C/K}\mathfrak T]\) 在 \(S_1\)-类群模 \(p\) 中的类。投到权 \(\nu\) 时，有理因子与根单位没有贡献。用 \(a+c\zeta,\ b+c\zeta^{-1},\ a+b\zeta^{-1}\) 换回三个归一化原因子，偶投影消去共轭的区别。余下的圆分因子 \(1+\zeta,1-\zeta^{-1}\) 分别为 \(1+\eta,1-\eta^{-1}\) 的范数，其原像都是 \(S_1\)-单位，故它们与 \(\chi_\zeta\) 的杯积为零。于是所得的正是 \(l(\mathcal C(z_\nu))\)。最后 \(j_0N_{F/F_0}\) 作用于延拓到 \(K\) 的实理想类等于 \(3e_\nu\)，因为秩六 A 型类群模 \(p\) 的全部偶部都在 \(\nu\) 权，阶三自同构在此恒等。由 (106) 得 (104) 的等式。由 (98)，每个 \(h_j\in H_0\)，且 \(S_1\) 的素均已在 \(B\) 逆转，所以 \(\ker l\subseteq H_0\)，推出第二个结论。[McCallum–Sharifi，定理 2.4 及推论 2.5](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=7)

在上述理想类配置中，若 \(\mathcal C(z_\nu)\) 在 \(B\) 的像非零，阶三实边必能在 \(F\) 开根。若 \(\mathcal C(z_\nu)\ne0\) 而实边无根，则它生成 \(H_0\)。此时在 \(\rho<(p-1)/2\) 的范围，(72) 消去最后一维的充要条件化为 \(\partial_\nu a_*\in\mathbf F_p\,\partial_\nu\mathcal C(z_\nu)\)，由 (101) 得到。杯积为零时，(104) 仍要求标签一阶矩在 \(A'_\nu\) 为零。另一单侧分支交换 \(a,b\) 后使用同一公式，此时中央比变为 \(Q^{-1}\)，\(a-c\) 与 \(c-a\) 的理想相同。

<a id="which-localizations-lose-the-label-moment"></a>

**何时能在局部化以前读取一阶矩。** 因为 \(\ker l\subseteq H_0\) 而 \(H_0\) 一维，有且只有两种情形。若 \(\ker l=0\)，(104) 的等式已在 \(A_\nu\) 成立。若杯积为零，而某个 \(h_j\ne0\)，则至少三个不同标签有非零类。事实上 \(\sum_j h_j=\sum_j jh_j=0\)，在至多两个不同下标上的系数矩阵列独立。若 \(\ker l=H_0\)，局部化的定义保证存在一颗 \(\mathfrak q\mid abR\)，使 \(e_\nu[\mathfrak q]\) 生成 \(H_0\)，因为野素本身是主理想。在 \(\rho<(p-1)/2\) 的次序，这颗素由 (99) 在 \(L/K\) 分裂。故即使一阶矩在商中消失，也有一颗可直接用于 (101)–(102) 的分裂素作为核的生成元。

<a id="quadratic-coordinate-factors-and-the-fourth-character-relation"></a>

### 9.18 三个二次坐标式给出的第四组字符关系

设第二情形有本原整数点，\(p\ge37,\ p\mid c,\ p\equiv1\bmod3\)，普通类群总秩六，谱为 A 型。置
\[
 M=a^{2p}-(bc)^p=b^{2p}-(ca)^p=c^{2p}-(ab)^p
   =a^{2p}+a^p b^p+b^{2p}>0 .
 \tag{107}
\]
这是早期余理想专题中的同一个整数。以下取它的两组素。记 \(M_0\) 为 \(\gcd(a^2-bc,b^2-ca,c^2-ab)\) 的正平方自由部分，此处指不同素因子的乘积。记 \(M_1\) 为三项 \(\Phi_p(x^2,yz)\) 的乘积的不同素因子之积，其中 \((x,y,z)\) 循环取 \((a,b,c)\)。两组不交，并合为 \(M\) 的全部素因子。事实上 \(M\) 与 \(2pabc\) 互素。每颗 \(q\mid M\) 都使三项 \(x^2/(yz)\) 在 \(\mathbf F_q\) 中的 \(p\) 次方为一。三项均为一时 \(q\mid M_0\)，其余情形至少一项恰有阶 \(p\)，即 \(q\mid M_1\)。前一组不能整除相应差商，因为 \(q\ne p\)。[同一整数的方向与早期分裂定理，§§1、5、7](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

其中一项互素性对费马的两种情形均成立。对满足原方程的任一本原整数三元组及奇素数 \(p\ge5\)，记 \(\Pi=(a^p-b^p)(b^p-c^p)(c^p-a^p)\)。则
\[
  \gcd(M,|\Pi|)=
   \begin{cases}1,&3\mid abc,\\ 3,&3\nmid abc.\end{cases}
\]
事实上，\(M\) 与 \(abc\) 互素。一颗共同素使两个坐标的 \(p\) 次幂相等，将这两项代入 (107) 得该素只能是 \(3\)。若 \(3\nmid abc\)，则三坐标模三均相等，而 \(M=(a^p-b^p)^2+3a^pb^p\) 给 \(v_3(M)=1\)。此时三个差商在模三下均等于 \(p\) 乘以非零的 \((p-1)\) 次幂。因此在两种情形都有 \(\gcd(M,abcD_*)=1\)。

**逐素命题【本稿推导】。** 在 \(M_1\) 的每颗上素，两侧复因子 \(\alpha_h(a),\alpha_h(b)\) 全部当地开根，且 \(Q,O_a,O_b\) 的三个字符均为零。在 \(M_0\) 的每颗上素，它们满足 \(X=Z=-Y\)，这里先将 \(X,Y,Z\) 理解为三个原字符在该素的值。这些结论对 \(\rho<(p-1)/2\) 与 \(\rho>(p-1)/2\) 都成立。下面直接用三个实际权证明，包括两个反射中心重合的情形。

固定 \(\mathfrak q\mid q\mid M\) 并写 \(\xi=\zeta\bmod\mathfrak q\)。取三次单位根 \(r\) 及 \(s,t\in\mathbf F_p\)，使 \(a/c=r^{-1}\xi^s,\ b/c=r\xi^t\)。这样的 \(r\in\mathbf F_q\) 存在，因为两坐标比的 \(p\) 次幂乘积为一、和为负一。在 \(q=3\) 时取 \(r=1\)。令 \(w_0=\psi(\xi),\ P(h)=\psi(r+\xi^h)\)。因 \(q\ne2\)，且 \(p\) 与三互素，对每个 \(h\) 都有 \(r+\xi^h\ne0\)。两侧的标签多项式 \(P_a,P_b\) 如 (88)，其可能次数为 \(\rho,\ k=1+\rho,\ \nu=p-\rho\)。在所有标签上直接约化给
\[
 P_b(h)=P(h-t)-P(-t),\qquad
 P_a(h)=h w_0+P_b(s+t-h)-P_b(s+t). \tag{108}
\]
若 \(s+t\ne0\)，二阶微分使 \(P_b''\) 在 \(s+t\) 具有至少四重零，因为 \(P_a\) 的最低可能次数至少六。该导数至多三项，§9.12 的 Vandermonde 引理使 \(P_b=0\)，进而 \(P_a=w_0=0\)。故 \(P\) 为常值。因 \(a/b=r\xi^{s-t}\)，中央因子 \(P_\beta(h)\) 此时在非零下标上为一个常数减去 \(\lambda(h)=\psi(1-\xi^h)\)。由 \(w_0=0\)，\(\lambda(-h)=\lambda(h)\)，所以 \(Q\) 的读数也为零。

若 \(s+t=0\)，比较 (108) 的一次项得 \(w_0=0,\ P_a(h)=P_b(-h)\)。先取 \(t\ne0\)，置 \(u=3t\ne0\)。由 \(a/b=r\xi^{-2t}\)，\(P_\beta(h)\) 等于 \(P_b(h+u)-\lambda(h)\) 加常数。取奇部得到多项式恒等式
\[
       P_b(u+H)-P_b(u-H)=\psi(Q)\,H^\rho . \tag{109}
\]
它在零标签自然成立。写 \(P_b(H)=d_1 H^\rho+d_2 H^{\rho+1}+d_3 H^\nu\)。由 §9.14 有 \(\rho\ge7\)，且 \(\nu\) 为正偶数。若 \(\nu>\rho+1\)，左端的 \(\nu-1\) 次系数先使 \(d_3=0\)。若 \(\nu<\rho-1\)，则 \(\rho-\nu\) 为正奇数且为 \(1\bmod3\)，故至少为七。在这两种情况下，比较 \(\rho-2,\rho-4\) 次项，分别得 \(d_1=-(\rho+1)u d_2/3\) 与 \(d_1=-(\rho+1)u d_2/5\)。因而 \(d_1=d_2=0\)，若尚有 \(d_3\) 则其最高奇项也使之为零。\(\nu=\rho+1\) 会给 \(p=2\rho+1\)，与 \(p\equiv\rho\equiv1\bmod3\) 不符。最后若 \(\nu=\rho-1\)，将 \(\rho-v\) 次系数除以 \(2\binom{\rho}{v}u^v\)，得到
\[
 d_1+\frac{(\rho+1)u d_2}{v+1}+\frac{v d_3}{\rho u}=0
       \qquad(v=2,4,6).
\]
乘以 \(v+1\) 后，一个二次以下多项式有三个不同的根，所以三系数全零。至此 \(t\ne0\) 的中点也有 \(P_b=P_a=0,\ \psi(Q)=0\)。这涵盖 \(M_1\) 的全部素。若 \(s=t=0\)，则 \(a/b=b/c=r\)，且 \(w_0=0\)。中央共轭比在剩余域中等于 \(-\xi^{-1}O_b\)，而 (108) 给 \(O_a\) 与 \(O_b\) 相反的字符值。这正是 \(M_0\) 上的关系。

两种权次序都有 \(w_0=0\)，故 \(M\) 的每颗上素均在 §9.17 的圆分扩张 \(C/K\) 分裂。因而每个 \(x^2-yz\zeta^h\) 在这个域中都有全局范数原像，包括 \(h=0\)。对非零标签，其根单位不属于 \(\mathbf Q\)。在零标签，\(x^2=yz\) 与两两互素将迫使三个坐标的绝对值皆为一，与原方程矛盾。因此这些元素均非零。它们的非野支撑在 \(M\) 上，唯一野处按 (100) 用互反律处理。

在 \(\rho<(p-1)/2\) 时，上述计算也使 \(M\) 的每颗上素在 (72) 的固定扩张 \(L/K\) 分裂。在 \(M_1\) 上已有 \(P\) 常值，在 \(M_0\) 上 \(a/b=b/c\) 直接给 \(\lambda(h)=P_b(h)-P_\beta(h)\) 加常数。两种情形的 \(\lambda\) 都缺少 (99) 所用的偶权 \(m=p+1-2\rho\)。由同一互反论证，每个 \(x^2-yz\zeta^h\) 也都是 \(L/K\) 的全局范数，包括 \(h=0\)。

<a id="four-subspaces-and-first-division"></a>

**实子域中的四组素【本稿推导】。** 假设阶三实边无根。先从 (96) 的 \(B\) 再商去 \(M_1\) 的所有上素类，记所得为 \(B_1\)。以下 \(U,V,W\) 表示原三组在 \(B_1\) 中的像，\(E\) 表示 \(M_0\) 的全部上素类在 \(B_1\) 中的张成。记 \(S_*=U+V+W\)。所有交集都在 \(B_1\) 中取。则
\[
     X\in
     \bigl(B_1/(U+(E\cap S_*)+(V\cap(W+E)))\bigr)^\vee . \tag{110}
\]
这是 (97) 与 \(X=Z=-Y\) 在 \(E\) 上共同施加的全部线性条件。确实，\(J=X+Z-Y\) 消去 \(S_*\)，并在 \(E\) 等于 \(3X\)，故 \(X\) 消去 \(E\cap S_*\)。若 \(v=w+e\in V\cap(W+E)\)，则 \(e\in E\cap S_*\)，故 \(X(v)=Y(v)=-X(e)=0\)。另有 \(X|_U=0\)。反之，给定满足 (110) 的 \(X\)，在 \(V,W,E\) 上分别指定 \(Y=X,0,-X\)。若 \(v+w+e=0\)，则 \(X(v)=X(e)=0\)，故可延拓 \(Y\) 到整个 \(B_1\)。再将 \(J|_{S_*}=0,\ J|_E=3X\) 延拓并置 \(Z=J+Y-X\)，即实现全部读数。

若 \(B_1\) 是平面，而 \(V,W,E\) 是三条两两不同的直线，则 (110) 的商为零。因此原实边有根，或 \(Q\) 在 \(K\) 开根并首次除点。即使 \(U=0\) 且 \(V\cap W=0\)，这个结论也成立。在 (98) 的单侧差分支，若阶三实边无根且 \(Q\) 尚无根，则 **\(M\) 的每颗上素在原来的一维 \(B\) 中必须为零类**。事实上，\(M_1\) 的素都消去 \(X\)，而在 \(M_0\) 上，任一单侧分支的 (97) 全局等式与第四行共同迫使 \(X=0\) 于该素。非零字符在一维空间上单射。因此，只要一颗 \(M\) 上素在 \(B\) 中有非零类，就已取得严格实步或首次除点，无需 \(\rho<(p-1)/2\)。所有这些类都为零时，(104) 仍约束原来的 \(d\)。若 \(\rho<(p-1)/2\)，还可用 (103)。

<a id="one-line-test-from-the-cup-and-quadratic-primes"></a>

**原二维分量中的判据【本稿推导】。** 取 (98) 的任一单侧差分支，在第二支交换 \(a,b\) 后定义 \(z_\nu\)。记 \(H_{\rm loc}\subset A_\nu\) 为 \(abcD_*\) 的所有 \(K\) 上素类的 \(\nu\) 投影所张成的空间。则 \(H_{\rm loc}=H_0\) 是一条直线。若指定实边与 \(Q\) 均无根，就有
\[
  \mathcal C(z_\nu),\quad e_\nu[\mathfrak q]\ (\mathfrak q\mid M)
      \ \in H_{\rm loc}\subset A_\nu,\qquad \dim H_{\rm loc}=1 . \tag{111}
\]
事实上，局部化类群正是商去所逆转的全部素理想类。式 (91) 的理想延拓与范数识别将局部化前后的正部依次识别为 \(A_\nu,B\)，后者按假设是一维。因此存在 \(q_0\mid abcD_*\) 及其上素 \(\mathfrak q_0\)，使 \(e_\nu[\mathfrak q_0]\) 生成 \(H_{\rm loc}\)。杯积的归属由 (104) 给出。对 \(M\) 的上素，用 (110) 后的结论，再用 (103) 后的延拓公式将 \(F_0\) 素类换为 \(e_\nu[\mathfrak q]\)，其因子 \(6/f\) 在模 \(p\) 下可逆，即得 (111)。

由此，只要杯积或一颗 \(M\) 上素的投影与上述生成元线性无关，便有 \(F\) 中的严格实步或 \(K\) 中的首次除点。该检验适用两种权次序。由 (107) 后的精确公因子公式，\(M\) 的素与已逆转的 \(abcD_*\) 不相交。若 \(3\mid M\)，三坐标在模三下均相等，所以上素类属于 (97) 的 \(U=0\)，检验 \(B\) 中的新非零类时可略去这颗素。

若两步均未取得，且 \(\rho<(p-1)/2\)，(111) 中任何非零的 \(h=\mathcal C(z_\nu)\) 或 \(h=e_\nu[\mathfrak q]\) 都生成 \(H_0\)。于是 (72) 消去最后一维的充要条件为 \(\partial_\nu a_*\in\mathbf F_p\,\partial_\nu h\)。当 \(h\) 来自 \(M\) 的一颗素时，该素已在 \(L/K\) 分裂，(102) 用它的一颗提升就给出右侧。尚须用原方程证明某个指定类离开 \(H_{\rm loc}\)，或迫使最后这项相关性。(104) 即使在指定类全部为零时仍保留带重标签的等式。

<a id="nonsplit-generators-over-the-central-linear-factor"></a>

**未在固定扩张分裂的生成元。** 仍处于 (98) 的单侧差分支，设指定实边无根且 \(\rho<(p-1)/2\)。若 \(abcD_*\) 上所有在 \(L/K\) 分裂的素都具有零 \(\nu\) 投影，则存在素数 \(q\mid u,\ q\equiv1\bmod p\)，有一颗上素 \(\mathfrak q\) 在 \(L/K\) 不分裂且 \(e_\nu[\mathfrak q]\) 生成 \(H_0\)。确实，由 (111) 前的局部化识别必有一个非零投影。野素是主理想，\(c\) 的素来自 \(p uR\)，而 \(abR D_*\) 的上素均由 (99) 分裂，故只余 \(q\mid u\)。在 \(K/\mathbf Q\) 中，\(\sigma_q\) 固定 \(\mathfrak q\)，所以非零的投影给 \(q^\nu=1\bmod p\)。又 \(L/\mathbf Q\) 正规，在 \(\operatorname{Gal}(L/K)\) 上的共轭权为 \(i=2\rho-1\)。取 \(q\) 在 \(L/\mathbf Q\) 的一个 Frobenius 元 \(\phi\)，其 \(f=\operatorname{ord}_p(q)\) 次幂就是 \(L/K\) 在 \(\mathfrak q\) 的非平凡 Frobenius 元。因 \(\phi\) 与 \(\phi^f\) 交换，故 \(q^i=1\bmod p\)。最后 \(2\nu+i\equiv1\bmod(p-1)\) 给出所需的 \(q\equiv1\bmod p\)。因此只要 \(u\) 在这个剩余类没有素因子，就一定能从 \(abcD_*\) 的分裂上素中选出核生成元。首次除点仍取决于 (101) 的相关性。

<a id="auxiliary-prime-contradiction-in-the-localized-real-quotient"></a>

### 9.19 一颗辅助素排除原整数点

沿用 §9.15 的第二情形、秩六 A 型与 \(p\equiv1\bmod3\)。本节在原整数点作论证，容许指定实边或中央比 \(Q\) 已经有根。在两种权次序下都有
\[
 Y,Z\in B^\vee,\qquad Z|_V=0,\quad Y|_W=0,\quad (Y-Z)|_U=0 .
 \tag{112}
\]
确实，(87) 说明两个侧边字符消去 \(abc\) 的上素，(92) 说明它们消去 \(D_*\) 的上素；由 (91) 经过 \(B\)。在 \(b=c\bmod q\) 处，各共轭 \(\sigma_h O_b\) 约化为 \(\zeta^h\) 的像，而其轨道没有权一。比较 (88) 的权一系数得 \(Z=0\)。其余两式由交换 \(a,b\) 以及在 \(a=b\bmod q\) 处约化得到，如 (97) 的逐素证明。因此 \(V=B\) 强制 \(O_b\in K^{\times p}\)，\(W=B\) 强制 \(O_a\in K^{\times p}\)。这里没有对中央字符使用 (95)。

**定理【本稿推导】。** 设至少一个侧边比在 \(K\) 开根。令 \(\mathcal P_p\) 为满足下式的奇素数集合，\(J_\nu(p)\) 为其所有上素在 \(A_\nu\) 的投影张成的空间。记 \(H_\nu(c)\) 为 \(c\) 的上素以同样方式张成的空间。则
\[
 \begin{gathered}
 q=ep+\epsilon,\quad \epsilon\in\{1,-1\},\quad e\ge1,\quad
 p\nmid e,\quad 216e<p^2,\quad 24e<q \qquad(q\in\mathcal P_p),\\
 q\mid u\quad(q\in\mathcal P_p),\qquad
 J_\nu(p)\subseteq H_\nu(c)\subseteq H_{\rm loc}=\ker(A_\nu\longrightarrow B).
 \end{gathered} \tag{113}
\]
特别地，若 \(B\ne0\) 且 \(V=B\) 或 \(W=B\)，一颗 \(\mathcal P_p\) 中的素只要有上素在 \(B\) 中非零，便与原整数点矛盾。秩二的 \(J_\nu(p)\) 排除该指数所有这种配置；若 \(\dim B=\dim J_\nu(p)=1\)，则 \(H_{\rm loc}=J_\nu(p)\)，核线已由指数及权确定，且有生成元来自 \(u\)。在 \(\rho<(p-1)/2\) 的次序，若这样的生成元来自负号素，则它在 (101) 的 \(L/K\) 分裂。因为非平凡 Frobenius 须有 \(q^{2\rho-1}=1\bmod p\)，而此处该幂等于 \(-1\bmod p\)。

**证明。** 固定 \(q\in\mathcal P_p\)，令 \(f=\operatorname{ord}_p(q)\)。正、负号依次给 \(f=1,2\)，且 \(v_p(q^f-1)=1\)。若 \(q\mid a\)，则 \(\alpha_h(a)\equiv\zeta^h\) 在该素的剩余域成立。(88) 中没有权一，所以 \(\zeta\) 的像须为当地幂；这与剩余域乘法群的 \(p\) 部恰为 \(p\) 阶冲突。交换 \(a,b\) 即排除 \(q\mid b\)。

若 \(q\nmid c\)，取有根的侧边对应的 \(D\in\{a,b\}\)，置 \(x=-D/c\in\mathbf F_q^\times\)。由原方程及另一坐标非零，\(x^p\ne1\)。定义 \(f_x(T)=T(x-T)/(xT-1)\)。将侧边的所有共轭同时在一颗上素处约化，得 \(f_x(T)\) 在每个 \(T\in\mu_p\) 处都是幂；\(T=1\) 时值为一。正号时剩余域为 \(\mathbf F_q\)。负号时 \(f_x(T^{-1})=f_x(T)^{-1}\)，且 \(p\nmid q-1\)，故这些值是阶 \(q+1\) 的范数一群中的 \(p\) 次幂。两种情形都有 \(f_x(T)^e=1\)。若 \(x=-1\)，则 \(f_x(T)=T\)，与 \(p\nmid e\) 矛盾。

余下 \(x\ne\pm1\)。在 \(\overline{\mathbf F}_q\) 的射影直线上，\(T^p,f_x(T)^e\) 模常数乘法独立，因为后一函数在 \(x\) 有阶 \(e\) 的零点，而前者在当地是单位。两者微分非零，次数为 \(p,2e\)，零极点均在 \(\{0,\infty,x,x^{-1}\}\)。Corvaja–Zannier 定理 2 对这四点给出两函数同时取一的点数至多 \(\max\{(216pe)^{1/3},24pe/q\}<p\)。全部 \(p\) 个单位根都在其中，矛盾。故 \(q\mid c\)。又 \(c=\pm p^HuR\)，而 \(R\) 的素均为 \(1\bmod p^2\)，故 \(q\mid u\)。对上素取类即得 (113)。[Corvaja–Zannier，定理 2](https://ems.press/content/serial-article-files/31918#page=3) · [两坐标短关系，§1](SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md) · [非线性余因子的同余，§9.12](#reflection-at-the-original-cofactor-primes)

**单个不分歧域的条件推论。** 对 \(0\ne\ell\in B^\vee\)，沿 \(A\twoheadrightarrow A_\nu\twoheadrightarrow B\) 拉回，记 \(E_\ell/K\) 为其普通不分歧循环 \(p\) 次类域。若 \(B\) 一维，各个 \(\ell\) 给出同一个域。在 \(p\ge2^{31}\) 时有
\[
 \operatorname{GRH}(\zeta_{E_\ell})
 \ \Longrightarrow\
 \exists\,q\in\mathcal P_p,\quad
 \exists\,\mathfrak q\mid q,\quad \ell(e_\nu[\mathfrak q])\ne0 .
 \tag{114}
\]
已有的小素定理在该假设下给出 \(q\equiv1\bmod p,\ q\not\equiv1\bmod p^2,\ q\le13p^2(\log p)^2\)。由于扩张阿贝尔，\(\zeta_{E_\ell}/\zeta_K\) 在临界带整，故同一假设涵盖底域。对 \(p\ge2^{31}\)，有 \(2808(\log p)^2<p\)，由左端点的 \(\log(2^{31})<22\) 及 \(p/(\log p)^2\) 递增可知。因此 \(216e<p^2,\ 24e<q\)。(112)–(114) 在这个单域假设下排除整个单侧差分支，且适用于任一非零 \(B\) 被一个侧差张成的情形。较小指数已由主稿的有限定理处理。无条件应用只需 (113) 中的一颗检测素。该素在所需窗口内的普遍存在性仍是算术问题。[小素检测，§1](SECOND_CASE_SMALL_PRIME_DETECTION.md) · [单域假设，§1](SECOND_CASE_POSITIVE_AND_NEGATIVE_RESIDUE_PRIMES_IN_THE_TWO_CLASS_GROUPS.md) · [Grenié–Molteni，定理 1.1](https://arxiv.org/pdf/1312.4465#page=2)

<a id="auxiliary-prime-obstruction-for-arbitrary-case-ii-rank"></a>

**任意普通类秩的第二情形。** 抽出 (113) 中只用原整数方程的部分。对任意 \(p\ge5\) 的第二情形，令 \(A_c=\mathrm{Cl}(\mathcal O_K[1/c])/p\)。若 \(O_a,O_b\) 至少一个在 \(K\) 开根，则每颗 \(q\in\mathcal P_p\) 都整除 \(u\)，在 \(A_c\) 的全部上素类为零。这一蕴含对 \(p\bmod3\) 和普通类群的秩均无要求。事实上，任意秩时两组侧因子 \(\alpha_h(a),\alpha_h(b)\) 都是普通不分歧根式，因 \(A_0=0\) 而没有权一。在 \(q\mid a\) 或 \(q\mid b\) 处比较权一只用此事实。余下的四点函数论证只用侧边根本身。最后，对任意非线性素 \(q\mid R\)，两坐标 \(a,b\) 由于 \(a+c,b+c\) 为整数幂而在模 \(q\) 下是非零幂。又 \(-a/b\) 的阶恰为 \(p\)，故 \(\mathbf F_q^\times\) 中一个 \(p\) 次幂的阶为 \(p\)，从而 \(p^2\mid q-1\)。因此 (113) 的素只可能来自线性因子。[两侧复因子的普通不分歧性](SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md) · [第二情形的线性根与非线性余因子](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

若 \(A_c\ne0\)，对其任一非零字符取普通不分歧类域 \(E/K\)。(114) 的小素证明原样适用于这个域。因此当 \(p\ge2^{31}\) 时，单独假设 \(\operatorname{GRH}(\zeta_E)\)，即可排除任意秩下有一个侧边根而 \(A_c\ne0\) 的整数点。另有一个无条件结论。若 \(A_c=0\)，则任意 \(D\in\{a,b\}\) 和 \(h\ne0\bmod p\) 都有 \(D+c\zeta^h\in K^{\times p}\)。因为 \(\alpha_h(D)\) 在每颗非野 \(c\) 上素约化为一，在野处已开根，其普通字符经过 \(A_c\)。再乘以整数幂 \(D+c\) 即得。这里得到的是完整侧因子在原域开根。其后的严格下降仍需独立的论证。

<a id="short-relations-in-a-one-dimensional-localized-quotient"></a>

**其余一维商的推论。** 即使三个坐标差的素全都映为零，\(\dim B=1\) 也强制两个侧边字符成比例。取这个商的域 \(E_\ell\)。若 \(Y\ne Z\)，对 \(p\ge2^{48}\)，单独假设 \(\operatorname{GRH}(\zeta_{E_\ell})\) 即排除原整数点。若 \(Y=Z\ne0\)，对 \(p\ge2^{31}\)，假设 \(\operatorname{GRH}(\zeta_{E_\ell K(\sqrt[p]{2})})\) 亦排除原点。若 \(Y=Z=0\)，直接使用 (113)–(114)。

第一支中，在 \(0\le i,j\le\lfloor\sqrt p\rfloor\) 上考察 \(iY+jZ\)，取两个等值点的差，得非零整数关系 \(rY+sZ=0\)，其中 \(L=|r|+|s|\le2\sqrt p\)。又 \(r+s\not\equiv0\bmod p\)，否则 \(r(Y-Z)=0\) 迫使两系数都为零。取 (114) 证明中的正号检测素。对 \(p\ge2^{48}\)，有 \(11232(\log p)^2<\sqrt p\)，因为在左端点 \(\log(2^{48})<34\)，此后 \(\sqrt p/(\log p)^2\) 递增。因此 \(432eL<p^2,\ 24eL<q\)。两坐标短关系定理给 \(q\mid c\)，与检测 \(B\) 矛盾。第二支取 \((r,s)=(1,-1)\)。在所列合成域假设下，可同时检测 \(E_\ell\) 并使 \(2\notin\mathbf F_q^{\times p}\)，且 \(q\le100p^2(\log p)^2\)。对 \(p\ge2^{31}\)，同一左端点检验给 \(86400(\log p)^2<p\)，所以短关系定理给 \(q\mid c(a-b)\)。若 \(q\mid a-b\)，原方程在模 \(q\) 下使 \(2\) 成为幂，仍得 \(q\mid c\) 与矛盾。故对充分大的指数，一维商的所有差素配置均有直接的条件性排除；这项推广所用的界和域依实际两个字符而定。[短关系定理，§1](SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md) · [同一素同时检测类域和有理数二，§3](SECOND_CASE_POSITIVE_AND_NEGATIVE_RESIDUE_PRIMES_IN_THE_TWO_CLASS_GROUPS.md)

<a id="reciprocity-for-the-cyclotomic-cup-at-the-integral-point"></a>

### 9.20 圆分杯积在底域的理想类读数

令 \(S\) 只含唯一的 \(p\) 上素和无穷处，写 \(X_S=\operatorname{Spec}\mathcal O_K[1/p]\)。野素为主理想，且 \(K\) 全虚。Brauer 群的局部不变量和为零，在这里只剩一个有限位置，故 \(\operatorname{Br}(X_S)=0\)。Kummer 正合列遂将 \(H^2(X_S,\mu_p)\) 识别为 \(A=\mathrm{Cl}(K)/p\)。取一个普通不分歧 Kummer 根式 \(z\)，写 \(\chi_z\) 为用 \(\zeta\) 识别系数后的字符。唯一野素在其不分歧类域分裂。取 \((z)=\mathfrak b_z^p\)，定义 \(\delta(z)=[\mathfrak b_z]\in\mathrm{Cl}(K)[p]\)，\(b(z)\) 为该类在 \(A\) 的像。更换代表只改变一个主理想。下文以同一 Artin 对偶迹计算对理想类的取值。

**互反公式【本稿推导】。** 对任意两个这样的根式 \(x,z\)，以 §9.17 的取向写 \(\mathcal C(z)=\chi_\zeta\cup z\)。则
\[
 \chi_x\bigl(\mathcal C(z)\bigr)
   =\chi_x\bigl(b(z)\bigr)-\chi_z\bigl(b(x)\bigr).                 \tag{115}
\]
这是一条底域恒等式，两项理想类均取自原根式的除子。

**证明。** 用 \(\zeta\) 识别模 \(p\) 的系数。记 \(b_0,b_1\) 分别为常系数 \(\mathbf Z/p^2\) 与扭系数 \(\mu_{p^2}\) 的 Bockstein 连接映射。自然性给 \(b_1(z)=b(z)\)。具体地，根挠子给出带平凡化的线丛 \(\mathfrak b_z\)，其 \(p\) 次张量幂由除以 \(z\) 平凡化。把其标架挠子的结构群扩大为 \(\mathbf G_m\) 即得理想类 \([\mathfrak b_z]\)；再取 Kummer 边界即为该类模 \(p\) 的像。固定 \(\eta^p=\zeta\)。在 \(\mu_{p^2}\) 的指数坐标中，\(g\) 作用为乘 \(1+p\chi_\zeta(g)\)。将同一上链提升分别取两个微分并除以 \(p\)，得 \(b_1(z)-b_0(\chi_z)=\chi_\zeta\cup z\)。

由于野素分裂，\(\chi_x,\chi_z\) 都有紧支撑提升，记为 \(\tilde x,\tilde z\)。提升唯一，因为全局常数到唯一有限当地的常数为同构，复处取修正上同调。按 \(\zeta\) 也可将这些提升视作 \(\mu_p\) 系数类。紧支撑群上的 \(b_{1,c}:H_c^2(X_S,\mu_p)\to H_c^3(X_S,\mu_p)\) 为零。事实上，随后从 \(\mu_p\) 到 \(\mu_{p^2}\) 的映射在三次紧支撑群上单射，由 Artin–Verdier 对偶，它对偶于常数的满射 \(\mathbf Z/p^2\to\mathbf Z/p\)。以第一因子扭一次、第二因子取常系数，对 \(\tilde x\cup\chi_z\) 用 Bockstein 的乘积法则，得到
\[
 0=\operatorname{tr}\bigl(b_{1,c}(\tilde x)\cup\chi_z\bigr)
       -\operatorname{tr}\bigl(\tilde x\cup b_0(\chi_z)\bigr).
\]
第一项等于 \(\chi_z(b(x))\)。确实，可以先对两个紧支撑提升作乘积，再忘去任一因子的支撑；交换次数二与一次的因子符号为正。将这项等式代入两个 Bockstein 之差并取迹就得 (115)。[Milne，《Arithmetic Duality Theorems》，II §3](https://www.jmilne.org/math/Books/ADTnot.pdf) · [McCallum–Sharifi，圆分杯积的系数与类群，§2](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=4)

**原三因子的推论。** 回到 §9.19。令 \(W_\nu=\langle e_\nu[\beta_1],e_\nu[\alpha_1(a)],e_\nu[\alpha_1(b)]\rangle\)，\(H_{\rm coord}=\langle e_\nu[\mathfrak q]:\mathfrak q\mid abc\rangle\)。因 \(\chi_\zeta\) 在伽罗瓦共轭下不变，\(\mathcal C(W_\nu)\subseteq A_\nu\)。三个原字符均满足
\[
 \chi_s\bigl(H_{\rm coord}+\mathcal C(W_\nu)\bigr)=0
       \qquad(s=Q,O_a,O_b).                                         \tag{116}
\]
由 (87)，每个 \(\chi_s\) 在 \(abc\) 的上素消失；而 \(b(z)\) 对 \(z\in W_\nu\) 属于这些素投影的张成。反过来，\(b(s)\) 只用到 \(R,R_b,R_a\) 的上素，因为共轭比消去了有理分母，且中央归一化因子在野处是单位。这些素由 (87) 使三个完整复轨道都当地开根，故 \(\chi_z(b(s))=0\)。(115) 给出 (116)。若该和等于 \(A_\nu\)，则三个共轭比都在 \(K\) 开根，特别是 (67)、(73) 给出支撑严格缩小的首次除点。若指定实边无根，在应用 (110) 前还可以从 \(B\) 商去 \(\mathcal C(W_\nu)\) 的整个像，因为三个字符都消去它。

若 \(\dim B=1\)，取 \(E_\ell=K(\sqrt[p]{x_\ell})\)，使 \(\chi_{x_\ell}=\ell\) 经 (114) 的商映射拉回。对每个 \(z\in W_\nu\)，根理想类 \(b(z)\) 在 \(B\) 为零，故
\[
 \ell\bigl(\mathcal C(z)\bmod H_{\rm loc}\bigr)
             =-\chi_z\bigl(b(x_\ell)\bigr).                          \tag{117}
\]
于是 (111) 中的杯积只需在底域对实际理想类求一次 Artin 读数。若 \(b(x_\ell)=0\)，三个偶权根式的杯积在 \(B\) 全部为零。若其中一个读数非零，则在指定实边无根时，(95)、(116) 使 \(X\) 在一维 \(B\) 上恒零，故 \(Q\) 有根。对 (104) 中那个 \(z_\nu\)，在 (98) 的单侧差配置内，非零读数已直接强制指定实边开根。

**保留全部 \(p\) 挠信息。** 在 \(U=W=0,\ V=B,\ \dim B=1\) 的单侧差配置，假定指定实边及 \(Q\) 都无根。取 \((\beta_1)=I_c^p,\ (a+c\zeta)=I_a^p,\ (b+c\zeta)=I_b^p\)。在完整的 \(\mathrm{Cl}(K)[p]\) 中有
\[
 [I_c/\bar I_c]=[I_a/\bar I_a]\ne0,\qquad [I_b/\bar I_b]=0,\qquad
 \mathbf F_p[I_c/\bar I_c]=\mathbf F_p\delta(x_\ell)
                  \subseteq \mathrm{Cl}(K)[p]_\rho .                \tag{118}
\]
事实上，(97) 给出 \(X=Y\ne0,\ Z=0\)，由 Kummer 对偶得对应根式类相等。由 A 型谱，与 \(A_\nu\) 对偶的原根式只有奇权 \(\rho=1-\nu\bmod(p-1)\)。此权上 \(\delta\) 单射。其核由单位模 \(p\) 次幂给出，而对任意单位 \(v\)，\(v/\bar v\) 为根单位，所以单位的奇部只可能在权一；这里 \(\rho\ne1\)。因 \(B\) 一维，非零的 \(X\) 与 \(\ell\) 成比例，得 (118)。对称分支先交换 \(a,b\)。

因此，在完整类群的 \(p\) 主部中，由 \(R\) 的上素和由 \(R_b\) 的上素各自生成的子群，必须在权 \(\rho\) 的 \(p\) 挠中含有同一条非零直线。这里先投到 \(p\) 主部，再取与该权的 \(p\) 挠的交。即使 \(\delta(x_\ell)\) 在完整类群中可被 \(p\) 整除、使 (117) 恒为零，(118) 仍给出两组带原重数的理想类相等。若能用原方程排除这个交，便排除双无根状态。公式 (115) 本身适用于两种情形中的普通不分歧根式。(112)–(114)、(116)–(118) 对原坐标的应用均使用第二情形的野处与支撑条件。

<a id="two-primary-length-conditions-from-the-original-radicals"></a>

**原根式的维数迫使两个分量含高阶类。** 记 \(\mathscr A_j=\mathrm{Cl}(K)\{p\}_j\) 为完整 \(p\) 主群的 Teichmüller 权分量，令 \(t_j=\dim_{\mathbf F_p}\ker(\mathscr A_j[p]\to\mathscr A_j/p)\)。它等于该分量中阶至少为 \(p^2\) 的循环直因子的个数。写 \(w=\dim W_\nu,\ h=\dim H_{\rm coord},\ m=\dim\langle[Q],[O_a],[O_b]\rangle\)。在任一 §9.19 的整数点，
\[
                  w\le1+h+t_\nu,\qquad  w+m\le3+t_\rho .            \tag{119}
\]
确实，\(\delta\) 在非零偶权 \(\nu\) 的核至多一维。按 Dirichlet 单位定理，模挠单位的有理表示是最大全实子域的实嵌入置换表示去掉常数；因 \(p\nmid|\Delta|\)，各权在整 \(p\) 进格和模 \(p\) 的秩相同。加上挠单位只增加权一。另一方面，\(b(W_\nu)\subseteq H_{\rm coord}\)，而 \(\delta(W_\nu)\) 模 \(p\) 至多损失 \(t_\nu\) 维，得第一式。奇权 \(\rho\) 上 \(\delta\) 单射，三个奇根式精确类的张成维数为 \(m\)。由 (87)，\(W_\nu\) 的所有字符消去这些奇根式的根理想，故模 \(p\) 后的像落在 \(A_\rho\) 的一个 \(3-w\) 维空间。损失至多 \(t_\rho\) 维，得第二式。

例如，若 \(w=3,\ t_\rho=0\)，则三个共轭比必有根，直接首次除点。若 \(\dim B=1,\ w=3\)，则 \(h\le1\) 迫使 \(t_\nu\ge1\)；在中央比还无根时更有 \(t_\rho\ge1\)。因此两个指定权的完整类群都须含有阶 \(p^2\) 的元。这里 \(w\) 取同一整数点的三个实际偶权投影的秩；仅知道环境中 \(\dim A_\rho=3\) 无法代入 \(w=3\)。

<a id="capitulation-test-for-the-common-reflected-class"></a>

### 9.21 在普通不分歧扩张中判定共同根理想类

保持 (118) 的秩六 A 型、单侧差配置和双无根假设，置 \(G_\rho=\mathrm{Cl}(K)\{p\}_\rho\)，以 \(D\) 记 (118) 的共同非零类。对 \(A_\nu^\vee\) 中的一条线 \(\mathbf F_p\ell\)，以 \(E_\ell/K\) 记其普通不分歧循环类域；这里允许整张平面的任意字符，只有一条线来自 \(B\)。记 \(j_L\) 为到 \(L\) 的理想类延拓，并取 \(\chi_{x_\ell}=\ell\)。则
\[
 \ker(j_{E_\ell}:\mathrm{Cl}(K)\{p\}^-\longrightarrow\mathrm{Cl}(E_\ell)\{p\}^-)
       =\mathbf F_p\delta(x_\ell).                                  \tag{120}
\]
各条字符线给出互异的核。特别地，两组原重数给出的 \(D\) 在来自 \(B\) 的那个域成为主理想类，在其余 \(p\) 个域均保持非零。检验这些延拓时可以直接使用完整理想，容许 \(D\in pG_\rho\)。

**证明。** \(E_\ell/\mathbf Q\) 正规，次数素于 \(p\) 的 \(\Delta\) 商有补群。复共轭在 \(\mathrm{Gal}(E_\ell/K)\) 上按偶权 \(\nu\) 作用，因此是中心对合，\(E_\ell\) 为 CM 域。在野素不分歧保证其 \(p\) 幂根单位只有 \(\mu_p\)。由理想延拓、主理想与 Hilbert 90，主化核嵌入 \(H^1(\mathrm{Gal}(E_\ell/K),\mathcal O_{E_\ell}^{\times})\)。对任意单位 \(v\)，\(v/\bar v\) 是根单位；取负 \(p\) 部后该群就是 \(H^1(\mathrm{Gal}(E_\ell/K),\mu_p)\)，为一维。另一方面，\(\sqrt[p]{x_\ell}\) 主化其根理想，且 \(\delta(x_\ell)\ne0\) 由 (118) 前的奇权单射得到。于是核恰为所列直线。映射 \(\ell\mapsto\delta(x_\ell)\) 线性单射，故核两两不同。[Kummer 类域与普通根理想 (115)–(118)](#reciprocity-for-the-cyclotomic-cup-at-the-integral-point) · [类域论与 Hilbert 90，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

原重数还有一项无条件的定量约束。设 \(d=\max\{j:D\in p^jG_\rho\}\)，\(g_i=\min_{q\mid i}v_p(v_q(i))\) 对 \(i=R,R_b\) 定义；\(D\ne0\) 保证两支撑均非空。取群的循环分解，可选 \(\psi:G_\rho\to\mathbf Z/p^{d+1}\) 使 \(\psi(D)=p^d\)。因为 \(D\) 阶为 \(p\)，在任一非零坐标的循环因子中它恰位于顶层；其中最小因子长度为 \(d+1\)。投到这个因子并乘一个单位即得 \(\psi\)。以 \(\mathfrak q_i(q)\) 记各侧唯一使相应分子 \(a+b\zeta\) 或 \(a+c\zeta\) 消失的上素。它们的原重数是 \(v_q(i)\)，由完全分裂及分子的范数得出。在同一个普通循环扩张的 Artin 群中有
\[
 2\sum_{q\mid i} v_q(i)\,\psi(e_\rho[\mathfrak q_i(q)])=p^d
       \pmod {p^{d+1}}\quad(i=R,R_b),\qquad d\ge\max(g_R,g_{R_b}). \tag{121}
\]
因子二来自复共轭取负。若 \(w=\dim W_\nu=3\)，则 (87) 使两组素的 \(\rho\) 投影全部属于 \(pG_\rho\)：三个偶根式已经是 \(G_\rho/p\) 的全体对偶的基。因此 \(d\ge1+\max(g_R,g_{R_b})\)。在此条件下，(120) 的候选字符线须落在 \(\{\ell:\delta(x_\ell)\in p^{1+\max(g_R,g_{R_b})}G_\rho\}\) 内；一般情形用 (121) 的原下界。二维平面的这个子空间若为零，就排除双无根状态；若为一维，就唯一决定该整数点所容许的类域。

<a id="a-side-root-forces-growth-in-the-first-real-cyclotomic-layer"></a>

### 9.22 一个侧根与第一层实圆分相对类群

设 \(a^p+b^p+c^p=0\) 为本原非零整数解，\(p\ge5,\ p\mid c\)。取 \(D=a\) 或 \(b\)，写 \(D+c=s^p,\ (D+c\zeta)=I^p\)。假定侧边共轭比 \(O_D=(D+c\zeta)/(D+c\zeta^{-1})=v^p\) 在 \(K\) 有根。由 \(v\bar v=1,\ (v)=I/\bar I\)，类 \([I]\) 属于实部。写 \(F=K^+,\ C=\mathbf Q(\eta),\ \eta^p=\zeta,\ F_1=C^+\)。用素于 \(p\) 的二次延拓与范数把 \([I]\) 视为 \(\mathrm{Cl}(F)[p]\) 中的类。令 \(\tau\) 生成 \(\mathrm{Gal}(F_1/F)\)。对任一非平凡偶权 \(j\)，令 \(l_j\) 为 \(e_j[I]\) 在 \(\mathrm{Cl}(F_1)\{p\}_j\) 的延拓。权投影取自圆分伽罗瓦群中唯一的驯补群。

**定理【本稿推导】。** 若 \(l_j\ne0\)，则在线性根 \(s\) 的上素上，有一个带原重数的理想给出相对类 \(t_j\)，满足
\[
 N_{F_1/F}t_j=0,\qquad pt_j=l_j,\qquad
 \mathbf Z_p[\tau]\,t_j\simeq
 \mathbf Z_p[\zeta_p]/(\zeta_p-1)^p .                              \tag{122}
\]
特别地，第一层的相对类数在该权至少被 \(p^p\) 整除，并且
\[
 \dim_{\mathbf F_p}\mathrm{Cl}(F_1)[p]_j\ge p-1,\qquad
 \dim_{\mathbf F_p}\mathrm{Cl}(C)[p]_{1-j}\ge p-1
 \quad(1-j\ne1\bmod(p-1)).                                         \tag{123}
\]
这里相对类数指范数核的阶。取 \(j=\nu\)，在 (112) 的单侧差分支，底层这两个秩分别只有二和三。若任一上层秩小于 \(p-1\)，有根侧边的 \(e_\nu[I]\) 必在第一层实圆分域成为主理想类。这项二择一允许中央比与指定实边已经有根。

**证明。** 因 \(1+\eta\) 为单位，取
\[
 x=(v+\eta)/(1+\eta),\qquad
 \mathfrak H=(x)\bar I\mathcal O_C,\qquad
 N_{C/K}x=(O_D+\zeta)/(1+\zeta)=(D+c)/(D+c\zeta^{-1}).
 \tag{124}
\]
\(I,\bar I\) 互素：共同非野素将整除 \(c(\zeta-\zeta^{-1})\)，而坐标互素，野素亦不整除 \(D+c\zeta\)。在 \(\bar I\) 的支撑，\(v\) 的极点由乘回的理想恰好消去；其余处显然整。因此 \(\mathfrak H\) 为整理想，范数为 \((D+c)\)，且不含野素。它的不同 \(\mathrm{Gal}(C/K)\) 共轭两两互素，因为两个分子之差是 \(\eta(\zeta^i-\zeta^k)\)，在野素外为单位；上述极点处各共轭理想均为单位。又 \(\bar x=x/v\)，故 \(\bar{\mathfrak H}=\mathfrak H\)。二次扩张 \(C/F_1\) 在其支撑不分歧，故它从 \(F_1\) 的一个整理想延拓。全部相对共轭的乘积为 \((D+c)=(s)^p\)，其全部重数分配在互素理想中。因此有 \(F_1\) 的整理想 \(\mathfrak T\)，使 \(\mathfrak H=\mathfrak T^p\mathcal O_C\)，且 \(N_{F_1/F}\mathfrak T=(s)\)；最后一式可延拓至 \(C\) 后用两塔的同一循环群及理想群无挠核对。特别地，\(\mathfrak T\) 仅支撑在 \(s\) 上，每颗下素的全部原重数落在其唯一选出的上素，剩余次数一。

取 \(t_j=e_j[\mathfrak T]_{\{p\}}\)。由 (124)，在 \(C\) 中 \(pt_j\) 等于 \(e_j[\bar I]\) 的延拓；二次延拓在 \(p\) 部单射，故 \(pt_j=l_j\)。类 \(l_j\) 被 \(\tau\) 固定，而 \(\sum_{i=0}^{p-1}\tau^i\) 消去 \(t_j\)，因为其范数为主。因此它生成的模是离散赋值环 \(\mathbf Z_p[T]/(\Phi_p(T))=\mathbf Z_p[\zeta_p]\) 的循环商，\(\tau-1\) 对应均匀元 \(\pi=\zeta_p-1\)。因 \(p\) 为 \(\pi^{p-1}\) 的单位倍且 \(0\ne pt_j\) 被 \(\pi\) 消去，其长度恰为 \(p\)。这个商作为阿贝尔群是 \(\mathbf Z/p^2\oplus(\mathbf Z/p)^{p-2}\)，给出 (122) 和第一项秩界。

对第二项，将实类群的 \(j\) 分量延拓到 \(C\)。其模 \(p\) 的对偶给出同维的普通不分歧 Kummer 根式，权为 \(1-j\)。这些根式的根理想映射到 \(\mathrm{Cl}(C)[p]_{1-j}\) 单射，因为该奇权异于一，而 \(C\) 中单位的奇部模幂只在权一。这就证明 (123)。[普通 Kummer 配对与单位，§9.20](#reciprocity-for-the-cyclotomic-cup-at-the-integral-point)

**主化分支的限制。** 对每个非平凡偶权 \(j\)，从 \(F\) 到 \(F_1\) 的普通主化核在该权至多一维。该核嵌入循环群的单位一阶上同调，并被 \(p\) 消去。令 \(M=e_j(\mathcal O_{F_1}^{\times}\otimes\mathbf Z_p)\)。Dirichlet 单位定理给 \(M\otimes\mathbf Q_p\) 为次数 \(p\) 循环群的正则表示。于是其范数零格 \(M^0=\ker(\sum_i\tau^i:M\to M)\) 是 \(\mathbf Z_p[\zeta_p]\) 上的秩一自由模。所需上同调 \(M^0/(\tau-1)M\) 是 \(M^0/(\tau-1)M^0\) 的商，维数至多一。因此只要两条有根侧边的原实根理想在同一偶权给出独立的普通类，至少一条满足 (122)。对于单个侧根，若 (123) 的大秩被排除而原类非零，它就确定该权唯一的主化线。原类可能已经为零；此时 (124) 仍给出带重数的相对范数分解。这里的域扩张和线性分解使用第二情形的整数输入。[Dirichlet 单位定理与理想类，Milne](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

<a id="stickelberger-test-for-the-side-ideal-in-the-first-layer"></a>

**只用指数与权的首层主化判据。** 置 \(P=\mathrm{Cl}(F_1)\{p\}_j,\ I_\tau=\tau-1,\ r=1-j\bmod(p-1)\)。在 (122) 的非零分支，\(\mathrm{Cl}(C)[p]_r\) 在模 \(p\) 的循环群作用下有一个长度至少为 \(p-1\) 的 Jordan 块。为证，\(F_1/F\) 只有一个分歧素，且它全分歧。该素在上下域均为主理想，故普通类群的范数给余不变量同构，\(\ker(N|_P)=I_\tau P\)。记此核为 \(H'\)。它是 \(\mathbf Z_p[\zeta_p]\) 的有限模，由 (122) 至少有一个循环因子的长度达到 \(p\)。因此 \(H'/pH'\) 有一个长度为 \(p-1\) 的块。从它映到 \(P/pP\) 的核被 \(I_\tau\) 消去，因为若 \(h=py\in H'\)，则 \(I_\tau h=pI_\tau y\in pH'\)。故像 \(I_\tau(P/pP)\) 至少有长 \(p-2\) 的块，\(P/pP\) 至少有长 \(p-1\) 的块。(123) 的根理想单射在循环群作用下是对偶等变的，因其固定 \(\mu_p\)；对偶保留块长。[范数余不变量，McCallum–Sharifi 引理 6.1](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=15)

取 \(m>1\) 在模 \(p\) 生成乘法群。对 \(1\le u<p\)，令 \(\tilde u\) 是 \(u\) 模 \(p^2\) 的 Teichmüller 提升，\(a_s(u)\) 是 \(\tilde u(1+p)^s\bmod p^2\) 的最小正代表。定义
\[
 F_s=\sum_{u=1}^{p-1} u^{-r}
       \left\lfloor\frac{m a_s(u)}{p^2}\right\rfloor\bmod p
 \quad(0\le s<p),\qquad
 F_s\ne F_{s'}\text{ for some }s,s'\ \Longrightarrow\ l_j=0 .       \tag{125}
\]
事实上，取 \(\theta=p^{-2}\sum_{a}a\sigma_a^{-1}\)，求和遍历模 \(p^2\) 的最小正可逆代表。整 Stickelberger 元 \((m-\sigma_m)\theta\) 消去普通类群。其在 \(\sigma_a^{-1}\) 处的系数是 \(\lfloor ma/p^2\rfloor\)。取权 \(r\) 并模 \(p\) 后，在 \(\tau^{-s}\) 处的系数正是 \(F_s\)，这里选 \(\sigma_{1+p}\) 为生成元。长至少 \(p-1\) 的块只能被 \((\tau-1)^{p-1}\) 的倍数消去，而这个理想在模 \(p\) 群环中由 \(\sum_s\tau^s\) 张成。因此非零分支要求所有系数相等。这个充分判据只用底层指数和权；所有系数相等时，还须判断侧根理想在第一层的真实延拓。[Stickelberger 理想消去定理](https://link.springer.com/article/10.1365/s13291-021-00233-5)

<a id="the-two-actual-roots-at-the-original-side-primes"></a>

### 9.23 两个实际首根的范数剩余符号

在 (98) 的 \(U=W=0,\ V=B,\ \dim B=1\) 分支假定指定实边无根，取 \(v^p=O_b,\ w^p=Q/O_a\) 于 \(K\)。这些根由 (97) 给出。以下结论只使用这两个全局根和同一个整数点，容许 (118) 的共同类在普通类群中可被 \(p\) 整除。记 \(H=v_p(c)\ge3,\ C_n=\mathbf Q(\mu_{p^n})\)。对 \(q\mid R_aR_b\) 置 \(s_q=v_p(q-1)\ge2,\ m_q=v_q(R_aR_b)\)。在 \(q\mid R_a\) 取整除 \(I_b\) 或 \(\bar I_b\) 的两颗标记素，在 \(q\mid R_b\) 取整除 \(I_a\) 或 \(\bar I_a\) 的两颗。

**驯处分歧的精确位置。** \(p\) 次范数剩余符号 \((v,w)_p\) 在 \(K\) 的非平凡当地符号恰在满足下式的标记素处：
\[
                       s_q=2,\qquad p\nmid m_q .                   \tag{126}
\]
在 \(R_a\) 的标记上，\(v\) 的赋值为 \(\pm m_q\)，而 \(w\) 是单位。由 \(q\mid a\)，有 \(w^p=Q/O_a\equiv-\zeta^{-1}\)。在 \(R_b\) 的标记上，\(w\) 的赋值为 \(\pm m_q\)，单位 \(v\) 满足 \(v^p=O_b\equiv\zeta^2\)。两种单位约化的 \(p\) 部阶都恰为 \(p^2\)，剩余域为 \(\mathbf F_q\)。当 \(s_q=2\)，该单位定义一个不分歧的当地 \(p\) 次扩张，赋值为 \(\pm m_q\) 的另一根为范数当且仅当 \(p\mid m_q\)。当 \(s_q>2\) 时该单位本身是当地 \(p\) 次幂。未标记的同一素上方两根均为单位。在 \(R\) 的标记上 \(v^p\equiv1\)，而 \(\mu_p\) 在当地可再开根，故 \(v\) 已是当地幂。其余非野素两根均为单位。野处 \(O_b,O_a,Q\) 都是当地 \(p^2\) 次幂：对两侧用 \(v_p(c)\ge3\) 及当地对数，中央用 \(\beta_1=-b+(a+b)/(1-\zeta)\) 及 \(v_p(a+b)=pH-1\)。因此 \(v,w\) 的当地幂类至多同在根单位直线上，交替性使符号为一。复处亦平凡。这证明 (126)，并说明根单位的选择不改变这个结论。[当地范数剩余配对，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf) · [三个原根理想的支撑](#reflection-at-the-original-cofactor-primes)

若 \(H=3\)，两个侧余因子**各有**满足 (126) 的素。确实，按原整数余因子公式，\(R\equiv1\bmod p^3\) 且 \(v_p(R_i/R-1)=H-1\) 对 \(i=a,b\) 成立，这里 \(R_i\) 依次为 \(R_a,R_b\)。若一侧没有这种素，则其每个带重素幂都为 \(1\bmod p^3\)，矛盾。因此 \(v,w\) 在两个指定完成中都给出独立的幂类，两者的单位及赋值角色互换。它们在 \(K\) 都无法再次开根。此时 \(w\) 在 \(K\) 与 \(C_2\) 均不是相应循环扩张由 \(\sqrt[p]v\) 给出的范数，而在 \(C_3\) 已是这样的全局范数。事实上，(126) 的素在 \(C_2/K\) 全分裂，在 \(C_3/K\) 的当地次数为 \(p\)。Brauer 类限制时当地不变量乘当地次数，因此其在第三层处处为零，循环范数判据给出结论。这个范数结论是指 \(p\) 次符号。在 (118) 的配置，来自 \(B\) 的普通类域 \(E_\ell\) 在全部坐标上素分裂。因此在 \(E_\ell C_2\) 中，共同奇权类已经主化，但两处非零当地符号均保留。[余因子公式 (1)–(2)](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md) · [循环扩张与当地、全局范数](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

若 \(H=4\)，则在 \(C_2\) 中有一颗实际侧素使 \(p^2\) 次符号 \((v,w)_{p^2}\ne1\)。由同一整数公式，\(v_p(R_b/R_a-1)=3\)，故至少一颗侧素满足 \(s_q+v_p(m_q)\le3\)，否则各素幂都为 \(1\bmod p^4\)。该素在 \(C_2/K\) 分裂。上述单位在 \(\mathbf F_q^\times/\mathbf F_q^{\times p^2}\) 的阶，在 \(s_q=2\) 时为 \(p^2\)，在 \(s_q=3\) 时为 \(p\)。两种情形下该阶均不整除 \(m_q\)，故另一根不是相应不分歧扩张的当地范数。对称单侧分支交换 \(a,b\) 即可。由此取得的非零符号有明确的驯分歧素；把它用于排除整数点还须推出同一符号必须消失。

<a id="weighted-three-edge-capitulation"></a>

### 9.24 三条原边在第一实圆分层的带重数等式

设本原非零整数点满足第二情形，沿用 (98) 的秩六 A 型分支 \(U=W=0,\ V=B,\ \dim B=1\) 及指定实边无根的假设。取 \(v^p=O_b,\ w^p=Q/O_a,\ d=b-c\)，用 \(vw\) 给 (98) 的各份理想定标签。沿用 (118) 的 \(I_a,I_b,I_c,\beta=\beta_1\)，写 \(b+c=s_a^p,\ |a|=|s_a|R_a\)。沿用 §9.22 的 \(C,F_1,F,\eta,\tau\)，令 \(G=\langle\tau\rangle,\ \Delta^+\) 为 \(\operatorname{Gal}(F_1/\mathbf Q)\) 的驯补群。以下 \(\nu\) 为非平凡偶权。将底层及首层的偶 \(p\) 主部通过二次延拓识别，写 \(P_i=e_\nu[I_i]_{\{p\}}\in A^0[p]\)，其中 \(A^0=\mathrm{Cl}(F)\{p\}_\nu\)，\(P=\mathrm{Cl}(F_1)\{p\}_\nu\)，\(j:A^0\to P\) 为延拓。对首层或底层实理想 \(\mathfrak D\)，记 \(\langle\mathfrak D\rangle_\nu=e_\nu[\mathfrak D]_{\{p\}}\)。设 \(\mathcal C\) 为 (115) 的普通圆分杯积。

**有根侧边的普通杯积【本稿推导】。** 仅假设第二情形整数分解及 \(O_b=v^p\)，即有
\[
                         \mathcal C(e_\nu[\alpha_1(b)])=0 .             \tag{127}
\]
这里不需要普通类群的秩假设。在上述 A 型，(87) 保证原根式普通不分歧。若再有 \(P_b\notin pA^0\)，则由 (115) 及普通 Kummer 对偶，存在一个奇权 \(1-\nu\) 的普通不分歧根式 \(x\)，使 \(\chi_{e_\nu[\alpha_1(b)]}(b(x))=\chi_x(P_b)\ne0\)。特别地，它的原根理想在普通类群模 \(p\) 中可见。

**三边的首层等式【本稿推导】。** 对 \(q\mid a\) 的每颗底层实素 \(\mathfrak p\)，从其上选一颗 \(\mathfrak Q^0_{\mathfrak p}\)，使选择在 \(\Delta^+\) 下等变。具体地，对每一有理素 \(q\mid s_a\) 任取一颗参考上素并取驯轨道。对 \(q\mid R_a\)，可从 \(I_b\) 标记素的实限制开始，取下文 \(W_a\) 选出的上素再取驯轨道。两组互素，由 \(q\mid s_a\) 时 \(b\equiv-c\bmod q\) 及 \(\Phi_p(1)=p\) 可知，且 \(p\nmid a\)。以 \(k_{\mathfrak p}\in\mathbf F_p\) 记 \(W_a\) 在 \(\mathfrak p\) 处的选点 \(\tau^{k_{\mathfrak p}}\mathfrak Q^0_{\mathfrak p}\)。在 \(\mathfrak p\mid d\) 以 \(V_d\) 的选点为参考；把标签 \(h\) 的这些上素以 \(v_{\mathfrak p}(d)\) 的重数组成 \(\mathfrak V_h\)，使 \(N\mathfrak V_h=\mathfrak d_{h,bc}\)。则在完整的普通 \(p\) 主群 \(P\) 有
\[
\begin{aligned}
 j(P_a+P_c-P_b)
  &=\sum_{\mathfrak p\mid a}v_{\mathfrak p}(a)
       (\tau^{k_{\mathfrak p}}-1)\langle\mathfrak Q^0_{\mathfrak p}\rangle_\nu\\
  &\quad+\sum_{h\in\mathbf F_p}(\tau^{-h}-1)\langle\mathfrak V_h\rangle_\nu .
                                                                        \tag{128}
\end{aligned}
\]
第一和在 \(q\mid s_a,R_a\) 处分别取 \(v_q(s_a),v_q(R_a)\)。第二和保留各个坐标差素在 \(d\) 中的全部重数。

**证明。** 置 \(\bar J_w=\bar I_c I_a\)，则 \((v)=I_b/\bar I_b,\ (w)=J_w/\bar J_w\)。由 (105)，
\[
 x=(v-\eta)/(1-\eta),\qquad y=(1+\eta w)/(1+\eta),\qquad
 N x=d/(b+c\zeta^{-1}),\quad N y=-ad/(\bar\beta(a+c\zeta)).
\]
令 \(V_d=(x)\bar I_b,\ W=(y)\bar J_w\)，底层理想在此均已延拓。二者是整理想。非野处的极点由所乘理想恰好抵消；野处是唯一上素，其范数赋值为零。复共轭满足 \(\bar x=x/v,\ \bar y=y/w\)，故这两个理想均由 \(F_1\) 降下，记号相同。它们的相对范数是 \((d),(ad)\)，支撑均避开 \(p\)。在非野单位处，两个不同共轭的分子之差为单位，在 \(y\) 的情形使用 \(w\) 在其零点是单位；在被抵消的极点处，各个共轭理想均为单位。因此每个理想与自己的非平凡相对共轭互素。每一颗出现在范数中的底素都分裂：选中的上素有平凡稳定子，且携带整份范数重数。按 \(v_{\mathfrak p}(a)\) 与 \(v_{\mathfrak p}(d)\) 分账，唯一写成 \(W=W_aW_d\)。若 \(q\mid a,d\)，原方程和坐标互素给 \(q=2\)；在此两份仍取各自的重数。\(d\) 的各素上 \(v,w\) 均是单位，因为它们的非线性支撑分别来自 \(a,b,c\)，而可能相交的 \(2\) 不是非线性素。

在 \(V_d\) 选出的延拓素上 \(\eta\equiv v\)。在其 \(\tau^s\) 平移上，\(\eta\equiv\zeta^{-s}v\)，所以 \(vw\equiv-\zeta^{-h}\) 恰使 \(W_d\) 的选点是 \(\tau^{-h}\) 平移；此论证也适用于剩余特征二。在 \(W_a\) 的选点有 \(\eta\equiv-w^{-1}\)，同余在 \(C\) 的任一延拓素中解释。对于每颗 \(q\mid a\)，底素在 \(\Delta^+\) 中的稳定子在其 \(p\) 个延拓素上以 \(G\) 的平移作用，因为 \(\Delta^+\) 与 \(G\) 交换。稳定子阶素于 \(p\)，故平移恒等。按驯轨道选参考素良定，每颗底素只取一次。其带重数总和 \(D_a^0=\sum_{\mathfrak p\mid a}v_{\mathfrak p}(a)\mathfrak Q^0_{\mathfrak p}\) 是驯不变除子，故其非平凡权投影为零。在理想类中 \(W,V_d\) 的投影分别为 \(j(P_c+P_a),j(P_b)\)；将 \(W-V_d\) 按上述轨道展开，并用 \(D_a^0\) 的投影为零，就得 (128)。

**普通底层的完整读数。** 取 (104) 的 \(z_\nu=e_\nu([\alpha_1(b)]-[\alpha_1(a)]-[\beta])\)，横线表示取模 \(p\)。在 \(A^0/pA^0\) 有
\[
 \mathcal C(z_\nu)=
   \sum_{h\in\mathbf F_p}h\,\overline{\langle\mathfrak d_{h,bc}\rangle_\nu}
   -\sum_{\mathfrak p\mid a} k_{\mathfrak p}v_{\mathfrak p}(a)
                    \overline{\langle\mathfrak p\rangle_\nu}.           \tag{129}
\]
它保留 (104) 局部化时消去的整数 \(a\) 处修正项。每颗有理素 \(q\mid a\) 更换参考选点只使其全驯轨道的标签共同平移；对此轨道的修正是 \((q)\) 类的倍数，为零。两式的总值也不依赖根 \(v,w\) 的选择，由各自的内在左端可知。

对 \(a\) 的标签甚至可在底层剩余域中求出。每个 \(q\mid a\) 从 \(W_a\) 的一个选点起取驯轨道，设其在 \(K\) 中的下素为 \(\mathfrak q\)。若 \(\delta(\eta)=\eta^{u}\) 是驯提升，\(u\in(\mathbf Z/p^2)^\times\)，则在 \(\delta\mathfrak q\) 处有 \(\zeta^{k_{\mathfrak p}}\equiv(-w)(-\delta w)^{-u^{-1}}\)，其中 \(\mathfrak p\) 是相应实素。事实上参考点满足 \(\eta=(-w)^{-1}\) 的剩余同余，在其 \(\delta\) 平移上有 \(\eta^u=(-\delta w)^{-1}\)，而移至实际选点的条件为 \(\zeta^{k_{\mathfrak p}}=-\eta w\)。由 \((-w)^p\equiv\zeta^{-1}\)，幂指数可在模 \(p^2\) 下取。

为证杯积公式，在 \(\mathbf Z[\operatorname{Gal}(K/\mathbf Q)]\) 中取 \(e_\nu\bmod p\) 的偶整数群环提升 \(E\)，使增广严格为零。可在每对共轭位置取相等系数，再使这对位置的系数同时改变 \(p\) 的倍数，以调平总和。令 \(E\) 通过首层的驯补群作用，则 \(E D_a^0=0\) 作为除子成立。置 \(g=y/x\)，有 \(Ng=-a(b+c\zeta^{-1})/(\bar\beta(a+c\zeta))\)。因此 \([N(g^E)]=z_\nu\)，这里有理因子被 \(E\) 消去。以加法写除子，由 (128) 证明中的实际理想等式可写成
\[
 \operatorname{div}(g^E)
 =j_{\mathrm{div}} E(\bar I_b-\bar I_c-I_a)+(1-\tau)D .
\]
其中每个 \((\tau^k-1)L\) 取 \(0\le k<p\) 的代表，给 \(D\) 贡献 \(-E\sum_{s=0}^{k-1}\tau^s L\)。此处 \(j_{\mathrm{div}}\) 是理想延拓。因 \(p\) 为奇数，McCallum–Sharifi 定理 2.4 在只逆转野素和无穷处时给 \(\mathcal C(z_\nu)=[ND]\bmod p\)。其局部范数假设由显式的 \(g^E\) 满足，唯一野素为主理想，所得即普通类群。计算 \(ND\) 给 (129)。同理，(124) 有 \(\operatorname{div}(x_+)=p\mathfrak T-j_{\mathrm{div}}\bar I_b\)，\(x_+=(v+\eta)/(1+\eta)\)。在 \(|s_a|\) 上选同样的驯轨道参考素，得 \(E\mathfrak T=(1-\tau)D_+\)。因 \([N x_+^E]=-e_\nu[\alpha_1(b)]\)，此时定理给出的范数类是 \(p[ND_+]=0\bmod p\)，证明 (127)。[McCallum–Sharifi，定理 2.4 与引理 6.1](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf)

令 \(I=\tau-1\)。由 §9.22，\(P/IP\simeq A^0\) 由相对范数给出。故有满射 \(\theta:A^0/pA^0\to IP/I^2P\)，\(\theta(\bar x)=I\tilde x\bmod I^2P,\ N\tilde x=x\)：换提升只改变 \(I^2P\) 中的元素，且 \(pIP\subset I^2P\)，因为群范数在 \(IP\) 上为零。在 (128) 中取模 \(I^2P\) 即得 \(j(P_a+P_c-P_b)\equiv-\theta(\mathcal C(z_\nu))\)。若 \(P_b\ne0,\ j(P_b)=0\)，则 \(j(P_a+P_c)=0\) 当且仅当 \(P_a+P_c\in\mathbf F_pP_b\)，由 §9.22 的唯一主化线给出。因此，若 (128) 的右端为零而 \(P_a+P_c\) 与 \(P_b\) 独立，就排除本分支的无指定实根状态。单独令 (129) 的读数为零，只推出相应延拓落在 \(I^2P\)；要取得无条件实步或首次除点，还需原整数点对这些实际重数及位移的进一步约束。

有根侧边还给出两条只涉及底层的零等式。分别取 \((D,t)=(b-c,1),(b,2)\)，令 \(x_t=(v-\eta^t)/(1-\eta^t)\)。直接通分有 \(N x_t=D/(b+c\zeta^{-1})\)。如同 \(V_d\)，理想 \((x_t)\bar I_b\) 在每颗 \(\mathfrak p\mid D\) 选出唯一延拓素，保留重数 \(v_{\mathfrak p}(D)\)。令 \(k_{\mathfrak p}^{(t)}\) 为此素相对驯轨道参考 \(\mathfrak Q^0_{\mathfrak p}\) 的位移。取理想类及应用上述杯积公式，分别得到
\[
 \sum_{\mathfrak p\mid D}v_{\mathfrak p}(D)
  (\tau^{k_{\mathfrak p}^{(t)}}-1)\langle\mathfrak Q^0_{\mathfrak p}\rangle_\nu=j(P_b),
 \qquad
 \sum_{\mathfrak p\mid D}k_{\mathfrak p}^{(t)}v_{\mathfrak p}(D)
    \overline{\langle\mathfrak p\rangle_\nu}=0 .                       \tag{127a}
\]
第二式用到 \([Nx_t^E]=-e_\nu[\alpha_1(b)]\) 和 (127)。对每一有理素从 \(x_t\) 的实选点开始取参考驯轨道时，底层读数为 \(\zeta^{t k_{\delta\mathfrak p}^{(t)}}=(\delta v)^{\tilde u^{-1}}/v\bmod\delta\mathfrak q\)，因为起始上素处 \(\eta^t=v\)。在 \(D=b\) 的式中，\(|b|=|s_b|R_b\) 的两份原重数分别保留，\(q\mid R_b\) 可从 \(I_a\) 的标记素开始。在 \(D=b-c\) 的式中，标签只来自 \(v\)，而 (98) 的标签来自 \(vw\)。任一底层带重数和非零就排除该无指定实根状态。
对 \(t=2\)，分子范数为 \(O_b-\zeta^2=b(1-\zeta^2)/(b+c\zeta^{-1})\)，分母范数为 \(1-\zeta^2\)。若 \(2\mid D\)，则 \(v\) 为当地单位；\(\zeta^t\) 模 \(2\) 仍有阶 \(p\)，因而选点和标签的唯一性以及该素的原重数照常成立。

<a id="unit-norm-defect-of-the-capitulating-side"></a>

### 9.25 主化侧边的单位范数缺陷

取 §9.22 的第二情形整数点和有根侧边 \(D=b\)，令 \(s^p=b+c\)、\(L=F_1\)。保留秩六 A 型的偶权 \(\nu\) 及其反射奇权 \(\rho=1-\nu\bmod (p-1)\)。记 \(D_\nu=\mathrm{Cl}(F)\{p\}_\nu,\ P=\mathrm{Cl}(L)\{p\}_\nu\)，以 \(j,N\) 表示延拓与范数，置 \(I=\tau-1\)。假定底层类 \(d_b=e_\nu[I_b]\ne0\) 且 \(j d_b=0\)。以下在乘法群、单位群与分式理想群张量 \(\mathbf Z_p\) 后的 \(\nu\) 分量中使用加法记号。二次延拓经半范数识别其像与正部，故 (124) 的偶投影可直接在实域中使用。

取实际元素 \(z=e_\nu\bar\alpha_1(b)\)、根理想 \(J=e_\nu(\bar I_b/(s))\)、\(Y=e_\nu(x^{-1})\) 和实际带重理想 \(T=e_\nu\mathfrak T\)，其中 \(x,\mathfrak T\) 如 (124)。写 \(t=[T]\)。由 (124) 及 \(e_\nu(s)=0\)（在理想群中），有 \(NY=z,\ (Y)=jJ-pT,\ NT=0,\ pt=0\)。选取 \((\theta)=jJ\)，定义 \(\omega_b=z-N\theta\bmod N E_L\)，其中 \(E_M=e_\nu(\mathcal O_M^\times\otimes\mathbf Z_p)\)。因为 \((z)=pJ\)，该差是单位；换 \(\theta\) 只使它相差一个单位范数。

**定理【本稿推导】。** 在上述假设下，
\[
 \omega_b\ne0\ \Longleftrightarrow\ I^{p-2}t\notin jD_\nu
 \quad\Longrightarrow\quad
 |IP|\ge p^p,\qquad
 \dim_{\mathbf F_p}\mathrm{Cl}(L)[p]_\nu\ge p,\qquad
 \dim_{\mathbf F_p}\mathrm{Cl}(C)[p]_\rho\ge p .                    \tag{130}
\]
非零缺陷时，\(t\) 生成长度恰为 \(p-1\) 的 \(\mathbf Z_p[\zeta_p]\) 循环模，实权的 \(P/pP\) 与反射奇权的 \(\mathrm{Cl}(C)[p]_\rho\) 各有长度至少为 \(p-1\) 的 Jordan 块。因而若 (125) 的系数不全相等，或 (130) 中任一秩小于 \(p\)，就可使 \((\theta)=jJ\) 与 \(N\theta=z\) 同时成立，均指上述 \(\nu\) 分量中的精确等式。

**证明。** 令 \(G=\langle\tau\rangle,\ N_G=\sum_{i=0}^{p-1}\tau^i\)。唯一野素为主且全分歧，故 \(N:P/IP\simeq D_\nu\)，且 \(N_GP=jD_\nu\)。由 §9.22，底层该权的主化核恰为 \(\mathbf F_p d_b\)。有限循环群模的 Tate 上同调给出 \(|P^G/jD_\nu|=|\ker(N_G:P\to P)/IP|=p\)。歧义类同构将满足 \((u)=(1-\tau)A_0\) 的不动类 \([A_0]\bmod jD_\nu\) 送到 \(Nu\bmod NE_L\)。此处可逆转唯一野素，其新增赋值在非平凡 \(\nu\) 权为零。[McCallum–Sharifi，引理 6.1、命题 6.2](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=15)

由于理想 \(T\) 的范数为零，可写 \(T=(1-\tau)A\)。此式逐素轨道成立，完全分裂轨道上范数核为增广子模，其余轨道的范数在理想群上单射；平坦张量及权投影保留此等式。取 \(u=Y-\theta\)，得 \((u)=-pT=(1-\tau)(-pA)\)。因此 \(\omega_b\) 对应于 \(-p[A]\bmod jD_\nu\)。由 \(I[A]=-t,\ pt=0\)，二项展开给 \((N_G-p)[A]=I^{p-1}[A]=-I^{p-2}t\)，故 \(-p[A]\equiv-I^{p-2}t\bmod jD_\nu\)，即得等价式。

若缺陷非零，则 \(-p[A]\) 生成 \(P^G/jD_\nu\)。其范数属于 \(pD_\nu\)，而 \(NjD_\nu=pD_\nu\)，故 \(N(P^G)=pD_\nu\)。置 \(H=IP\)，被 \(N_G\) 消去，视为 \(\mathbf Z_p[\zeta_p]\) 模，均匀元对应于 \(I\)。乘 \(I\) 给出满射 \(D_\nu/p\simeq P/(I,p)P\to H/IH\)，这里 \(pH\subset IH\)。若 \(Iy\in I^2P\)，则 \(y\) 减去 \(IP\) 中某元后成为不动元，故 \(Ny\in pD_\nu\)。上述满射为同构，所以 \(H\) 的循环直因子恰有两个。由 \(pt=0,\ I^{p-2}t\ne0\) 得 \(t\) 的长度恰为 \(p-1\)。一个直因子长度至少 \(p-1\)，另一个至少一，给出群阶界。

从 \(H/pH\) 到 \(P/pP\) 的核被 \(I\) 消去，因 \(h=py\in H\) 时 \(Ih=pIy\in pH\)。其像为 \(I(P/pP)\)，故 \(H/pH\) 的长度 \(p-1\) 块在像中留下长度至少 \(p-2\) 的链，\(P/pP\) 有长度至少 \(p-1\) 的块。后者的块数恰为 \(\dim D_\nu/p=2\)，故总维数至少 \(p\)。同 (123)，普通 Kummer 对偶及反射奇权上的根理想单射把同一块长和维数下界传到 \(\mathrm{Cl}(C)[p]_\rho\)。这证明 (130)。其中的 \(\theta\) 是首层指定根理想的范数生成元；在原实域给出严格下降仍须得到相应范数比的 \(p\) 次根。

<a id="capitulation-line-and-both-odd-root-ideals"></a>

### 9.26 唯一主化线与另外两条边的原重数

保持 §9.24 的秩六第二情形 A 型，假设底层 \(D_b=e_\nu[I_b]\ne0\) 且 \(jD_b=0\)。置 \(D=\mathrm{Cl}(F)\{p\}_\nu,\ G_\rho=\mathrm{Cl}(K)\{p\}_\rho,\ L=\ker(j|_D)=\mathbf F_pD_b\)。\(D/pD\) 是平面。以下检验使用固定圆分域的普通类群和三个原整数余因子的重数。对 \(i=R_a,R_b,R\) 记 \(g_i=\min_{q\mid i}v_p(v_q(i))\)。在双无根假设下三个支撑均非空，这是由 \(D_b\ne0\) 和 (118) 得到的。以 \(w_0=\dim W_\nu\) 表示三个实际偶权根式的秩，置 \(g=g_{R_a},\ m=\max(g_R,g_{R_b})+\mathbf 1_{w_0=3}\)。给定 \(\ell\in(D/pD)^\vee\)，由普通 Kummer 对偶取 \(\chi_{x_\ell}=\ell\)，记 \(d(\ell)=\delta(x_\ell)\in G_\rho[p]\)。此映射在该平面上为线性单射，见 (118)–(120)。定义 \(V_m=\{\ell:d(\ell)\in p^mG_\rho\}\)。

**原重数判据【本稿推导】。** 若指定实边和中央比 \(Q\) 均无根，则存在同一条非零字符线 \(\mathbf F_p\ell\)，使
\[
       \ell\in V_m,\qquad
       L\subseteq p^g\ker(\ell:D\longrightarrow\mathbf F_p),\qquad
       \mathbf F_p[I_c/\bar I_c]=\mathbf F_p[I_a/\bar I_a]
                        =\mathbf F_p\,d(\ell).                       \tag{131}
\]
前两条件没有共同的非零字符时，原点必给出 (96) 的严格首步。证明中可保留比前两条件更强的完整类等式，以同一个标量比较后两条边。

事实上，以 \(\mathfrak q_b(q)\) 表示 \(I_b\) 中 \(q\mid R_a\) 的标记素，在偶部识别下定义
\[
 Y_b=\sum_{q\mid R_a}\frac{v_q(R_a)}{p^g}\,e_\nu[\mathfrak q_b(q)]_{\{p\}}
       \ \in D,\qquad p^gY_b=D_b,\qquad \ell(Y_b)=0 .               \tag{132}
\]
前一等式来自根理想在每颗标记素处的实际赋值。后一等式由 (87)、(118) 得到，因为经 \(B\) 拉回的 \(\ell\) 消去每颗坐标素。于是 \(L\subseteq p^g\ker\ell\)。另一方面，对 \(i=R,R_b\)，(118) 的两个非零奇权类相等，分别是各自标记素的 \(2v_q(i)\) 倍之和。(121) 给出其共同深度至少为 \(m\)，包括 \(w_0=3\) 时每颗素多贡献的一层。这证明 (131)。任一可行候选还必须满足 (128) 的整类等式和 (129) 的普通杯积等式。

可以在度数为 \(p\) 的扩张之间作出具体选择。令 \(h=\max\{k:L\subseteq p^kD\}\)。若 \(g>h\)，(132) 已矛盾。若 \(g<h\)，可在 \(pD\) 中选 \(D_b\) 的一个 \(p^g\) 次加法原像，此时 (131) 的中间条件对每个 \(\ell\) 成立。若 \(g=h\)，设 \(T=(D[p^g]+pD)/pD\)，任取 \(p^gy=D_b\)，记 \(\bar y=y\bmod pD\)。全部原像模 \(p\) 恰为 \(\bar y+T\)，且 \(\bar y\notin T\)，否则 \(D_b\in p^{g+1}D\)。故 \(T\) 至多一维。若 \(T=0\)，(131) 只允许 \(\ell\) 在 \(\bar y^\perp\) 上；若 \(\dim T=1\)，恰应删去 \(T^\perp\) 这一条线，再与 \(V_m\) 相交。实际 \(Y_b\) 已知时，只要 \(\bar Y_b\ne0\)，(132) 总把候选限制为 \(\bar Y_b^\perp\)。

特别地，若主化线模 \(p\) 可见，则 \(h=g=0\)，\(\ell\) 的线是 \((L\bmod pD)^\perp\)。此时另外两条边的共同奇权线 \(\mathbf F_p d(\ell)\)、其在 \(G_\rho\) 中的深度、以及 (120) 的普通不分歧主化域，都在选取整数点之前由 \(p,\nu\) 确定。两组原重数若要求更深的类，或任一带重类偏离指定线，就得到严格首步。仍有允许这些类全部相合的情形。式 (131) 没有证明这种相合与原费马方程矛盾，首次严格下降之后仍须控制后继。

**用两种标签检验同一个坐标差。** 固定 (131) 的候选 \(\ell\) 及 (127a) 在 \(d=b-c\) 上的驯轨道参考。每颗实素 \(\mathfrak p\mid d\) 有两个下标：\(h\) 由 \(vw\equiv-\zeta^{-h}\) 给出，\(k=k_{\mathfrak p}^{(1)}\) 由 \(v\) 的选点给出。以 \(M_{hk}\) 记相应素的 \(v_{\mathfrak p}(d)\ell(\langle\mathfrak p\rangle_\nu)\) 之和，值在 \(\mathbf F_p\)。则
\[
 \sum_k M_{hk}=0\quad(\text{all }h),\qquad
 \sum_{h,k} k M_{hk}=0 .                                             \tag{133}
\]
第一式是 (98) 在经 \(B\) 拉回的 \(\ell\) 上的读数；从 \(F_0\) 延拓并取范数的倍数三可逆。第二式是 (127a) 对同一字符的读数。在可见主化线的分支，\(\mathbf F_p\ell\) 已由 \(L\) 指定，缩放 \(\ell\) 不影响检验。例如，若各行都已抵消，唯有一行出现两个非零的 \(M_{hk}\)，则这两项互为相反数，其不同的 \(k\) 使第二式非零，故取得严格首步。这里“抵消”指该行每个 \(k\) 的小计均为零。相比之下，用 \(\ell\) 读取 (129) 时，\(a\) 项逐素为零，\(d\) 项已由 (98) 逐标签为零。要继续利用 (133)，须从原方程约束同一行中由 \(v\) 选出的位移。\(V=B\) 只保证有一颗差素的类能被检测，其原重数仍可能被 \(p\) 整除。

<a id="additive-relations-among-the-side-root-conjugates"></a>

### 9.27 有根侧边的共轭在每个加法标签上的抵消

沿用 §9.26 的秩六第二情形 A 型及 \(d=b-c\)。令 \(v^p=O_b\)，对 \(1\le i<p\) 写 \(v_i=\sigma_i v,\ \sigma_i\zeta=\zeta^i\)。这里 \(v\bar v=1\)，故 \(v_{-i}=v_i^{-1}\)。证明使用侧根、整坐标和 \(b+c=s_a^p,\ |a|=|s_a|R_a\)。主化假设的作用是由 (131) 限制所用字符，尤其在主化线可见时预先指定它。取任一消去全部坐标上素的 \(\ell\in(D/pD)^\vee\)，对 \(F\) 中的 \(\mathfrak p\mid d\) 写 \(c_{\mathfrak p}=v_{\mathfrak p}(d)\ell(\langle\mathfrak p\rangle_\nu)\in\mathbf F_p\)，记 \(S=\{\mathfrak p:c_{\mathfrak p}\ne0\}\)。

对单位根组 \(Z\) 写 \(B(Z)=\prod_{z\in Z}(b+cz)\)，\(Z^{-1}\) 按项取逆，乘积容许重复下标。若 \(Z_3=(x,y,(xy)^{-1})\)，\(Z_4=(x,y,z,(xyz)^{-1})\)，直接展开给出
\[
 \begin{aligned}
 B(Z_3)-B(Z_3^{-1})
   &=-bc(b-c)\frac{(x-1)(y-1)(xy-1)}{xy},\\
 B(Z_4)-B(Z_4^{-1})
   &=bc(b^2-c^2)\frac{(1-xy)(1-xz)(1-yz)}{xyz}.
 \end{aligned}                                                       \tag{134}
\]
第一式用三个变量的积为一；第二式的二次对称和在全体变量取逆后不变。对每个三项关系 \(i+j=s\) 取 \(u=v_i v_j/v_s\)，对每个四项关系 \(i+j=k+l\) 取 \(u=v_i v_j/(v_k v_l)\)，下标均为模 \(p\) 的非零元。在任一 \(\mathfrak p\mid d\) 上，以 \(r_u(\mathfrak p)\in\mathbf F_p\) 表示剩余同余 \(u\equiv\zeta^{r_u(\mathfrak p)}\) 的下标。该下标可在 \(K\) 的任一延拓素读取。事实上每个 \(v_i^p\) 在此约化为 \(\zeta^i\)，且同时共轭 \(u,\zeta\) 会将二者取逆。对于 \(v\) 的任意根单位倍数，\(u\) 及其下标不变。对以上每个 \(u\) 及每个 \(r\) 有
\[
              \sum_{\mathfrak p\mid d:\ r_u(\mathfrak p)=r}
                              c_{\mathfrak p}=0 .                    \tag{135}
\]

**证明。** \(\prod_r(u-\zeta^r)=u^p-1\)，其分子是 (134) 的相应差。对于四项关系，取变量 \(\zeta^i,\zeta^j,\zeta^{-k},\zeta^{-l}\)。若其中一对互逆，另两项也互逆，故 \(u=1\)，(135) 由 \((d)\) 为主得出。其余情形中，(134) 的单位根差只在 \(p\) 处有赋值。所有分母及 \(u\) 的零极点由 \(b+c\zeta^t\) 及其共轭控制，仅支撑于坐标素。四项关系多出的因子 \(b+c=s_a^p\) 的全部素也整除 \(a\)。故逆转 \(pabc\) 后，\(u\) 是单位，\(u^p-1\) 的除子恰为 \((d)\) 的除子，不同的 \(u-\zeta^r\) 互素。每颗剩余的 \(\mathfrak p\mid d\) 全部原重数出现在其唯一下标 \(r\)。复共轭保持这个因子的局部化理想，因为 \(\bar u=u^{-1}\)。于是按下标取出的实理想延拓到 \(K\) 后为局部化主理想；二次范数说明它在局部化实类群的 \(p\) 部为零。读 \(\ell\) 便得 (135)。若 \(2\mid d\) 且 \(2\mid b+c\)，它也整除 \(a\)，其每个读数均为零，故以上公式仍保留了 \(v_2(d)\) 的原重数。

**全部共轭的秩界。** 在 \(S\) 上取函数 \(g_i(\mathfrak p)=\log_\zeta(v_i/v^i\bmod\mathfrak p)\)，其中 \(\log_\zeta\) 仅表示剩余域中 \(\mu_p\) 的离散对数，\(i\) 取 \(1,\ldots,p-1\)。这些函数直接由底层计算，无须首层参考素。置 \(n=|S|\)。则
\[
 \sum_{\mathfrak p\in S}c_{\mathfrak p}g_i(\mathfrak p)g_j(\mathfrak p)=0
 \quad(1\le i,j<p),\qquad
 \dim_{\mathbf F_p}\langle{\bf1},g_1,\ldots,g_{p-1}\rangle
                     \le \lfloor n/2\rfloor .                        \tag{136}
\]
为证，对 \(1\le i\le p-2\) 令 \(f_i=\log_\zeta(vv_i/v_{i+1})=g_i-g_{i+1}\)。三项关系使每个 \(f_i\) 的一阶及二阶带重矩均为零。\(f_i-f_j\) 是 \(v_i v_{j+1}/(v_{i+1}v_j)\) 的相位，故由四项关系其二阶矩也为零。对奇素数 \(p\) 可极化，得 \(\sum c_{\mathfrak p} f_i f_j=0\)。又 \(\sum c_{\mathfrak p}=0\) 因为 \((d)\) 为主，且 \(g_1=0\)。逐项累加 \(g_{i+1}=g_i-f_i\)，遂得 \({\bf1},g_i\) 张成的空间对 \(\operatorname{diag}(c_{\mathfrak p})_{\mathfrak p\in S}\) 全迷向。此型非退化，子空间包含于其正交补，给出 (136)，\(S\) 为空时按零空间解释。若 \(n=2h>0\) 且达到等号，则 \((-1)^h\prod_{\mathfrak p\in S}c_{\mathfrak p}\) 还必须是平方：补上一组与迷向基对偶的向量，所得 Gram 行列式是 \((-1)^h\)。

这些条件适合与 (133) 分别检验同一组带重素。若已独立取得的读数违反 (135) 或 (136)，即排除对应的侧根与字符配置。现有证明容许 \(S\) 为空，也容许全部共轭读数的秩足够低。

**另一条侧边的非线性余因子上必有标签变化。** 此处只需本原第二情形整数点、\(p\ge11\) 和侧根 \(v^p=O_b\)，普通类群的秩任意。取 \(u=v^2/v_2\)。每个 \(r\in\mathbf F_p\) 给出非零整理想
\(\mathfrak B_r=(v^2-\zeta^r v_2)\bar I_b^2\,\sigma_2\bar I_b\)。整性来自 \((v)=I_b/\bar I_b\)，非零性由 (134) 在 \(x=y=\zeta\) 得到。每个复嵌入下 \(v,v_2\) 绝对值均为一，且 \(N I_b=R_a\)，故 \(N\mathfrak B_r\le 2^{p-1}R_a^3\)。

在 \(q\mid b\) 的全部上素有 \(v^p\equiv\zeta^2\)，在 \(q\mid d\) 的全部上素有 \(v^p\equiv\zeta\)。这两类素都避开 \(p\) 及 \(I_b\) 的共轭。写 \(e=2,1\) 分别对应这两类。若 \(u\equiv\zeta^r\) 的标签在 \(q\) 的全体实上素恒定，则这个同余也在 \(q\) 的全部 \(K\) 上素成立。令 \(m\) 为 \(2\bmod p\) 的 Teichmüller 提升的模 \(p^2\) 整数代表，写 \(v_2\equiv\zeta^{t}v^m\)，其中 \(t=e(2-m)/p-r\)。在这些剩余域的直积中迭代 \(\sigma_2\)，\(j=\operatorname{ord}_p(2)\) 步后得到 \(v=\zeta^{j2^{j-1}t}v^{m^j}\)。因 \(v^{p^2}=1,\ m^j\equiv1\bmod p^2,\ j2^{j-1}\ne0\bmod p\)，故 \(t=0\)。在同一类中，全部常值轨道因此只有一个可能的标签。由 (134)，一颗 \(q\mid b\) 的原重数 \(v_q(b)\) 全部进入选出的 \(\mathfrak B_r\)，因为 \(c,d\) 及分母皆为当地单位；对 \(q\mid d\) 同理，重数换为 \(v_q(d)\)。这也适用于 \(q=2\)。

以 \(M=\max(|a|,|c|)\)，\(T_b\) 为 \(R_b\) 中上述常值轨道的素按 \(v_q(R_b)\) 取的乘积，\(T_d\) 对 \(d\) 作同样定义。每颗 \(q\) 的全部 \(K\) 上素的剩余次数总和为 \(p-1\)，因此
\[
 T_b,\ T_d\le 2R_a^{3/(p-1)},\qquad
 R_b\ge 2^{-1/p} M^{(p-2)/p}>2R_a^{3/(p-1)} .                      \tag{136a}
\]
为证下界，若 \(a,c\) 异号，其绝对值相异，\(|a^p+c^p|\ge M^p-(M-1)^p\ge M^{p-1}\)；同号时至少为 \(M^p\)。又 \(|s_b|^p=|a+c|\le2M\)，故 \(R_b=|b/s_b|\) 满足第一项下界。由 \(p\mid c\) 有 \(M\ge p\)，且 \(R_a\le|a|\le M\)。对 \(p\ge11\)，\((p-2)/p-3/(p-1)>1/2\)，且 \(\sqrt p>2^{1+1/p}\)，即得严格不等式。

于是另一个原根理想 \(I_a\) 的非线性支撑 \(R_b\) 必含一颗有理素，使二倍标签在其不同上素上取不同值。若 \(bc<0\)，还有 \(|d|=|b|+|c|\ge |a|\ge R_a\)，且 \(|d|\ge |c|\ge p\)，故 \(|d|>2R_a^{3/(p-1)}\)，\(d\) 上也有一颗这样的素。\(R_b\) 属于坐标支撑，剩余字符 \(\ell\) 在其上为零；这个强制变化尚未给出 (136) 的有效素上的矛盾。

同一根也迫使中央根理想 \(I_c\) 的余因子 \(R\) 上出现变化。对 \(q\mid R\)，有 \(v^p\equiv1\)，且 (134) 在该处赋值为 \(v_q(c)=v_q(R)\)。在上述迭代中取 \(e=0\)，故常值轨道全取标签零，其满重数乘积同样至多为 \(2R_a^{3/(p-1)}\)。令 \(H=\max(|a|,|b|,|c|)\)。由相异整数的 \(p\) 次幂间距，每个坐标的绝对值均至少为 \(H^{(p-1)/p}\)：若它不是最大者，则另两坐标之一取最大，应用与 (136a) 相同的和或差的估计。中央分解给 \(|c|=|p(a+b)|^{1/p}R\)，故 \(R\ge(2p)^{-1/p}H^{(p-2)/p}>2R_a^{3/(p-1)}\)，最后一步用 \(H\ge p\) 及 \(\sqrt p>2(2p)^{1/p}\) 对 \(p\ge11\) 成立。因此 (118) 中具有共同奇权类的两组原支撑 \(R,R_b\) 各有一颗相位变化的有理素。

还可在这两组中各取一颗变化素 \(q_1\mid R,\ q_2\mid R_b\)，固定 (121) 的标记 \(K\) 素 \(\mathfrak q_i\)。令 \(u=v^2/v_2\)，记 \(u\bmod\mathfrak q=\zeta^{r_{\mathfrak q}}\)。对 \(j=1,\ldots,p-1\)，\(\sigma_j u/u^j\) 在 \(\mathfrak q_i\) 的指数为 \(j(r_{\sigma_j^{-1}\mathfrak q_i}-r_{\mathfrak q_i})\)。轨道确有变化，故在每颗标记上，这些指数给系数向量 \((e_j)_j\) 一个非零线性泛函。两个真超平面不能覆盖整个向量空间。取避开两核的整数系数，即得同一元素 \(Z=\prod_j(\sigma_j u/u^j)^{e_j}\)，其除子仅支撑于 \(R_a\) 的上素，在两颗标记素均约化为本原 \(p\) 次单位根。置 \(m=\max_i v_p(q_i-1)\)。两素在 \(K\) 全分裂；在 \(\mathbf Q(\mu_{p^m})\) 的剩余域中，乘法群的 \(p\) 部恰有阶 \(p^m\)，由剩余次数及提升指数公式可知。因此同一扩张 \(\mathbf Q(\mu_{p^m},\sqrt[p^m]{Z})/\mathbf Q(\mu_{p^m})\) 在这两颗标记上均不分歧、当地次数均为 \(p\)。在秩六的双无根分支，\(w\) 在两标记处的赋值由 (118) 的两个原根理想给出，绝对值分别为 \(v_{q_1}(R),v_{q_2}(R_b)\)。故在上述扩张中，\(w\) 在相应标记是当地范数当且仅当该原重数被 \(p\) 整除。高度论证尚未保证变化素与 (126) 检出的素相同。

**另外两条边各自需要多少个相位。** 仍取 \(p\ge37,\ D_b\ne0\)。置 \(g=(p-1)/2,\ H_*=\max(|a|,|b|,|c|)\)。对 \(T=R,R_b\) 分别在其全部实上素读取 \(\gamma_i=\log_\zeta(v_i/v^i)\)，\(1\le i\le g\)，令 \(r_T\) 为这些列在 \(\mathbf F_p\) 上的秩。对 \(T=R\)，\(v_i^p\equiv1\)；对 \(T=R_b\)，\(v_i^p\equiv\zeta^{2i}\)，故两处商均可如此读取。则
\[
                  p^{r_R+1}\ge2^{g},\qquad
                  p^{r_{R_b}+2}\ge2^{g}.                              \tag{136b}
\]
这些秩计量同一首根的剩余值。为证，先注意每个坐标的绝对值至少为 \(H_*^{(p-1)/p}\)：若它不是最大的，另两项的绝对值不同，异号时其 \(p\) 次幂之和的绝对值至少为 \(H_*^p-(H_*-1)^p\)。由 \(|s_b|^p=|a+c|\)、中央线性根的 \(p\) 次幂为 \(p(a+b)\)，得 \(R,R_b\ge (2p)^{-1/p}H_*^{(p-2)/p}>2R_a^{1/2}\)，其中 \(R_a\le H_*\)。最后的严格性可由 \(H_*\ge p\ge37,\ 1/2-2/p>2/5,\ (2p)^{1/p}<3/2,\ 37^{2/5}>3\) 得出。

考虑 \(g\) 个 \(v_i\) 的全部子集乘积。若两个不同子集在 \(T\) 上每颗素的值均相同，其商 \(y=\prod_i v_i^{e_i}\) 有 \(e_i\in\{-1,0,1\}\) 且不全为零。因 \(D_b\ne0\)，取一颗 \(q_0\mid R_a\)；在 \(K\) 完全分裂的这颗素上，\(v_i\) 的标记零点及极点分别为给定标记素的 \(\sigma_i,\sigma_{-i}\) 平移。对 \(1\le i\le g\) 这些素两两不同，故 \(y\ne1\)。乘上分母理想后，\(y-1\) 给出一个范数至多 \(2^{p-1}R_a^g\) 的非零整理想，因为所有 \(|\sigma y|=1\)。当 \(q\mid R\) 时，\(O_i\equiv1\bmod q^{v_q(R)}\)；当 \(q\mid R_b\) 时，\(O_i\equiv\zeta^{2i}\bmod q^{v_q(R_b)}\)。在后一种情形，碰撞的 \(y\equiv1\bmod\mathfrak q\) 保证 \(\sum i e_i\equiv0\bmod p\)，故在两种情形均有 \(y^p\equiv1\bmod\mathfrak q^{v_q(T)}\)。由于 \(q\ne p\)，此根的全部重数属于 \(y-1\)。对全部上素取范数会给 \(T^{p-1}\le2^{p-1}R_a^g\)，矛盾。故 \(2^g\) 个子集的值互异。在每颗素上，子集 \(A\) 的值为 \(v^{\sum_{i\in A}i}\zeta^{\sum_{i\in A}\gamma_i}\)。第一因子在所有素处使用同一个指数，模 \(p\)（在 \(R\)）或模 \(p^2\)（在 \(R_b\)）即已确定；第二因子至多有 \(p^{r_T}\) 种整列取值。这就证明 (136b)。

<a id="mixed-labels-and-the-extra-real-factor"></a>

### 9.28 一条混合标签等式及其额外实因子

沿用 §9.26 的第二情形秩六 A 型、\(d=b-c\)、双无根假设及 (131) 的字符 \(\ell\)。对实素 \(\mathfrak p\) 写 \(\lambda_{\mathfrak p}=\ell(\langle\mathfrak p\rangle_\nu)\)；在 \(pabcD_*\) 上取零。令 \(z=\zeta,\ \kappa=2-z^2-z^{-2},\ v_2=\sigma_2(v)\)。定义
\[
 U=v_2/v^2,\qquad G=w v_2/v=(vw)U,\qquad
 J=(a-b)(a-c)(b+c)+abc\,\kappa\in\mathcal O_F .                    \tag{137}
\]
在 \(\mathfrak p\mid d\) 写 \(vw\equiv-\zeta^{-h_{\mathfrak p}},\ U\equiv\zeta^{e_{\mathfrak p}}\)。这些标签可在任一上方复素读取；复共轭同时将两边取逆。\(e_{\mathfrak p}\) 与 \(v\) 的根单位选择无关，由 (134) 取下标 \(1,1\) 后取倒数得到。在 \(\mathfrak p\mid dJ,\ \mathfrak p\nmid pabcD_*\) 以 \(G\equiv-\zeta^{-r_{\mathfrak p}}\) 定义 \(r_{\mathfrak p}\)。则对每个 \(r\in\mathbf F_p\) 都有
\[
 \sum_{\mathfrak p\mid d\,:\ h_{\mathfrak p}-e_{\mathfrak p}=r}
   v_{\mathfrak p}(d)\lambda_{\mathfrak p}
 =-\sum_{\mathfrak p\mid J\,:\ r_{\mathfrak p}=r}
   v_{\mathfrak p}(J)\lambda_{\mathfrak p}.                         \tag{138}
\]
两边均可略去已取零的素。公共素在两边各取其本身的重数。

**证明。** 置 \(D=(az+b)(a+cz)(bz^2+c)(b+cz)\)。由 \(w^p=Q/O_a,\ v_i^p=(b+c\zeta^i)/(b+c\zeta^{-i})\) 通分得
\[
 D(1+G^p)=D-(a+bz)(az+c)(b+cz^2)(bz+c)
          =z^2(z-1)(b-c)J .
\]
\(D\) 的素只在 \(pabc\) 上，由三个原根理想的分解得出。因 \(\kappa\) 生成次数大于一的实域 \(F\)，且 \(abc\ne0\)，故 \(J\ne0\)。在逆转的素之外，\(\prod_r(1+\zeta^rG)=1+G^p\) 中各因子的支撑互不相交，每颗素在唯一的因子中取 \(v_{\mathfrak p}(d)+v_{\mathfrak p}(J)\)。因 \(G\bar G=1\)，这些主因子的理想在该处稳定于共轭，且从实域降下。在 \(K\) 为主理想，向 \(F\) 取范数给出下降理想的平方，故其类在实局部化类群的模 \(p\) 分量为零。在 \(d\) 上 \(r_{\mathfrak p}=h_{\mathfrak p}-e_{\mathfrak p}\)，得到 (138)。

由 (98) 与 (135)，\(h\) 和 \(e\) 的每个单独标签的带重和为零。以 \(r^2\) 加权 (138)，展开 \((h-e)^2\)，得到第一项等式。同时用 \(1,r\) 加权，得到另外两项：
\[
 2\sum_{\mathfrak p\mid d} h_{\mathfrak p}e_{\mathfrak p}\,
                 v_{\mathfrak p}(d)\lambda_{\mathfrak p}
    =\sum_{\mathfrak p\mid J}r_{\mathfrak p}^2
                 v_{\mathfrak p}(J)\lambda_{\mathfrak p},\qquad
 \sum_{\mathfrak p\mid J}r_{\mathfrak p}^i
                 v_{\mathfrak p}(J)\lambda_{\mathfrak p}=0
                       \quad(i=0,1).                                \tag{139}
\]
因此左端混合矩非零时，\(J\) 至少有三个不同标签的带重小计非零。至多两个标签时，零次与一次等式构成的 Vandermonde 系统迫使两个小计全零。若按 \(h,e\) 分组后仅有一个 \(2\times2\) 矩形的四项非零，则两种边际消失使四项依次为 \(x,-x,-x,x\)，故混合矩为 \(x(h_1-h_2)(e_1-e_2)\ne0\)。这给出须由 \(J\) 的素同时满足的条件。

**额外素的精确位置。** 若 \(q\nmid pabcD_*\) 且 \(\mathfrak p\mid(q,J)\)，则 \(z^2+z^{-2}\) 的约化等于由 \(a,b,c\) 确定的 \(\mathbf F_q\) 中的一个数。此元素生成 \(F\)；在 \(q\ne p\) 时其共轭在剩余域中互异，因为 \(x+x^{-1}=y+y^{-1}\) 蕴含 \(x=y^{\pm1}\)。于是 \(q\equiv\pm1\bmod p\)，在 \(F\) 中全分裂，且每个这样的 \(q\) 恰有一颗素整除 \(J\)，其重数是 \(v_q(|N_{F/\mathbf Q}J|)\)。因此 (139) 的混合矩非零时，必须有至少三个**不同的有理素**，在唯一的标记实素给出三个不同标签和非零的带重读数。

若这样的素还整除 \(d\)，令 \(X=a/c\) 于剩余域。原方程给 \(X^p=-2\)，(137) 给 \(2(X-1)^2+X\kappa=0\)。故这些公共素只能整除固定整数 \(\left|N_{F/\mathbf Q}\operatorname{Res}_X(X^p+2,2(X-1)^2+X\kappa)\right|\)。该整数非零，因为 \(X^p+2\) 在 \(\mathbf Q\) 上对 2 Eisenstein，其次数 \(p\) 与 \([F:\mathbf Q]\) 互素，在 \(F\) 上仍不可约。

在其余标记素上，可把原费马方程的限制落实为一元多项式。定义 \(D_0=2,\ D_1=S,\ D_n=S D_{n-1}-P D_{n-2}\)；当 \(S=x+y,P=xy\) 时，\(D_n(S,P)=x^n+y^n\)。在标记素处取 \(x=b/a,\ y=c/a,\ S=x+y,\ P=xy\)。由原方程与 (137)，必须有
\[
 D_p(S,P)=-1,\qquad S(1-S)+P(S+\kappa)=0,\qquad
 H_\kappa(S)=(S+\kappa)^{(p-1)/2}
 \left[1+D_p\!\left(S,\frac{S(S-1)}{S+\kappa}\right)\right]=0 .     \tag{139a}
\]
最后一项在清除分母后为 \(F\) 上首一次数 \((3p-1)/2\) 的多项式：\(D_p\) 中每项为常数乘 \(S^{p-2j}P^j\)，最高次数只由 \(j=0\) 给出。若 \(S+\kappa=0\)，则 \(S=0\) 或 \(1\)，故该素整除 \(\kappa(\kappa+1)\)，且清分母的等式仍由前两式直接得到。除此有限支撑外，先取 \(H_\kappa\) 的根，再取 \(Y^2-SY+S(S-1)/(S+\kappa)=0\) 的两个根，便得到所有可能的两个坐标比。还须在同一标记素检验实际根的标签及固定字符的 Artin 值。仅由 (139a) 有剩余根无法断定这个值为零。

若 \(d\) 的所有原读数在模 \(p\) 时消失，仍可保留整类信息。将 \(pabcD_*(a-b)(c-a)\) 的素全部逆转，在 \(F\) 取普通 \(p\) 类群的 \(\nu\) 分量 \(C_S\)。其模 \(p\) 商仍为一维：与 (91) 一样，次数三的范数与延拓在此权识别 \(F,F_0\) 的商，而 (98) 中 \(U=W=0\)。故 \(C_S\) 为循环群。取同构 \(\Lambda:C_S\to\mathbf Z/p^n\)。在各个 \(h\) 标签内，(98) 的迹因子除 \(d\) 以外的素已全被逆转；(135) 与 (138) 也都由局部化主理想降下。因此它们的逐标签等式对完整权重 \(v_{\mathfrak p}(d)\Lambda(\langle\mathfrak p\rangle_\nu)\) 成立，(138) 的右端同时须用 \(J\) 的完整权重。若 \(d\) 的权重并非全零，可先除以它们共同的最大 \(p\) 幂，再模 \(p\) 使用 (135)–(136) 及 \(h\) 的逐行等式；对 (138)–(139) 必须取 \(d,J\) 两支撑共同的可除深度。此步骤使用逐标签的整类等式。

**可由固定数域判定的剩余问题。** 在 \(K\) 上取 (139a) 的全部几何坐标对的伽罗瓦轨道。每个代表 \((x,y)\) 给出 \(M=K(x,y)\)，其中 \(a,b,c\) 归一化为 \(1,x,y\)。定义 \(O_i(X,Y)=(X+Y\zeta^i)/(X+Y\zeta^{-i})\) 和 \(Q_i=-\zeta^{-i}O_i(1,x)\)。对同一个 \(n\in\mathbf F_p^\times\)，在 \(M^\times/M^{\times p}\) 中置
\[
 \mathcal V_{M,n}=\left\langle
 [O_i(x,y)],\ [Q_i/O_i(1,y)],\ [Q_i/(\sigma_i x_\ell)^n]
                      : i\in\mathbf F_p^\times\right\rangle .        \tag{139b}
\]
此处 \(n\) 指原整数点满足 \([Q]=n[x_\ell]\) 的非零标量，见 (118)。这些几何点有 \(xy\ne0\)：\(S=0,1\) 都不是 \(H_\kappa\) 的根，而 \(S=-\kappa\) 时清分母的最后一项为非零常数乘 \(pS[S(S-1)]^{(p-1)/2}\)。在上述数域中各二项式亦非零，否则费马等式迫使第三个坐标为零。

对固定 \(n\)，若每个 \(M\) 都有 \([x_\ell]\in\mathcal V_{M,n}\)，则在一个只依赖这些数域及根式的有限坏素集之外，每个实际标记素的 \(\ell\) 读数均为零。事实上，避开分歧素、分母以及有限坐标代数的不同几何点约化重合的素后，实际剩余坐标对给出某个 \(M\) 的剩余次数一的延拓素（相对于 \(K\) 的所选素）。原全局根 \(v,w\) 和 \([Q]=n[x_\ell]\) 的全部共轭使 (139b) 的生成元均为当地 \(p\) 次幂。Kummer 包含即使 \(x_\ell\) 在同一完成开根，等价于 \(\ell\) 在该素消失。由 \(K/F\) 的剩余次数整除二，非零读数在两域等价。若某个 \(M\) 的包含失效，令 \(T=M(\sqrt[p]{\mathcal V_{M,n}})\)。这时 \(T(\sqrt[p]{x_\ell})/T\) 循环且次数为 \(p\)。Chebotarev 定理给出无穷多检测素，可取其在 \(\mathbf Q\) 上的剩余次数为一，因为剩余次数大于一的素理想在按范数排序的素中密度为零。这些素实现该几何点的剩余坐标、(139b) 的所有当地根及非零的 \(\ell\) 读数。其实现对象是局部数据。[Kummer 扩张与 Chebotarev 定理，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

尤其，(139a) 自身总容许检测素。其次数 \((3p-1)/2\) 素于 \(p\)，故至少一个不可约因子的次数素于 \(p\)；再加入二次坐标根后仍有 \([M:K]\) 素于 \(p\)。于是 \(E_\ell=K(\sqrt[p]{x_\ell})\) 不含于这个 \(M\)。在上一段取 \(T=M\) 即得此结论。真正待判的是加入实际根式后的 (139b)、有限坏素上的重数，以及这些信息能否迫使 (139) 两边不相容。

同一个 \(n\) 还可从所有分支的检验中一次分离。先在 \(M^\times/M^{\times p}\) 商去 (139b) 的前两类生成元及所有 \([Q_i/Q_1^{\,i^\rho}]\)。以 \(u_M,q_M\) 分别记 \([x_\ell],[Q_1]\) 在此商中的像。因 \([x_\ell]\) 在 \(K\) 为纯 \(\rho\) 权，(139b) 的包含等价于 \(u_M\in\mathbf F_p(q_M-nu_M)\)。若 \(u_M=0\)，该分支对所有 \(n\) 都满足包含；若 \(u_M,q_M\) 独立，则无一 \(n\) 满足；若 \(u_M\ne0,\ q_M=c_Mu_M\)，只须删去 \(n=c_M\)。此划分由商空间中的直线等式直接得出，不要求 \(M/K\) 正规。

<a id="mixed-label-moment-in-the-first-real-layer"></a>

### 9.29 第一实圆分层上的混合标签矩

保持 (131) 的秩六第二情形 A 型、非零侧类主化及双无根假设。写 \(F=\mathbf Q(\zeta_p)^+\)、\(F_1=\mathbf Q(\mu_{p^2})^+\)、\(D=\mathrm{Cl}(F)\{p\}_\nu\)、\(P=\mathrm{Cl}(F_1)\{p\}_\nu\)、\(M=P/pP\)、\(I=\tau-1\)。取同一个剩余字符 \(0\ne\ell\in(D/pD)^\vee\)。普通范数诱导满射 \(N:M\to D/pD\) 并识别 \(M/IM\simeq D/pD\)，见 §9.22。定义 \((I^*\lambda)(u)=\lambda(Iu)\)。

**提升判据【本稿推导】。** 精确的附加条件为
\[
 \exists\,\lambda_2\in M^\vee,\ (I^*)^2\lambda_2=\ell N
 \quad\Longleftrightarrow\quad
 \ell\!\left(N(\ker(I^2:M\to M))\right)=0 .                         \tag{140}
\]
确实，\(\operatorname{im}(I^*)^2=(\ker I^2)^\perp\)。在右端须取模 \(p\) **以后**的不动条件 \(I^2u=0\)，其范数像在 \(D/pD\) 中取。等价地，\(\ell\) 应经 \((D/pD)/N(\ker I^2)\) 分解。在 \(M\) 的 Jordan 分解中，\(N(\ker I^2)\) 在余不变量平面内由长度一或二的块的首向量张成。因此两块长度都至少三时，每个底层字符都满足 (140)。若 (140) 失败，则有一条长至多二的链，其首向量的范数能被这个特定 \(\ell\) 检测。

在 \(L\bmod pD\ne0\) 的主化分支还有一个直接可验的充分条件。令 \(\bar j:D/pD\to M\) 为模 \(p\) 的延拓。若 \(\bar j\ne0\)，则它的核恰为 \(\bar L\)，因为这个核已经含有平面中的该直线。由 (131)，\(\ell\) 消去它，故 \(\ell=\lambda\bar j\) 对某个 \(\lambda\in M^\vee\) 成立。于是 \(\ell N=\lambda\bar jN=(I^*)^{p-1}\lambda\)，特别满足 (140)。这里要核对的是延拓在上层模 \(p\) 后非零；上层完整类群中的非零本身不足以推出这一点。

上述条件还给出一个无条件的增长二择一。设 \(L\) 模 \(pD\) 非零，则 \(L\) 是 \(D\) 的阶 \(p\) 直和项：取模 \(p\) 字符在 \(L\) 上非零，即得收缩映射。余因子是秩一循环群，取生成元 \(g\)，其阶为 \(\exp D\)。由主化核恰为 \(L\)，\(jg\) 同阶。若 \(\bar j=0\)，则 \(jg\in pP\)，故 \(\exp P\ge p\exp D\)。若 \(\bar j\ne0\)，由 \(\bar j(D/pD)=I^{p-1}M\ne0\)，\(M\) 至少有一个长度 \(p\) 的块。它共有两个块，故其维数至少 \(p+1\)；(123) 的等变反射单射使 \(\mathrm{Cl}(\mathbf Q(\mu_{p^2}))[p]_\rho\) 亦有这一维数下界及长 \(p\) 块。模 \(p\) 群环作用在长 \(p\) 块上的消去子为零，所以 (125) 的系数 \(F_s\) 必须全为零。因此，若这一组合的首层实类群指数没有增长，而任一 \(F_s\ne0\)，则可见的非零主化分支已排除。

假设 (140) 成立，置 \(\lambda_1=I^*\lambda_2\)。在每颗 \(\mathfrak p\mid d=b-c\) 上，用 (127a) 的驯等变参考 \(\mathfrak Q^0_{\mathfrak p}\) 和 \(v\) 选点位移 \(k_{\mathfrak p}\)，取 \(h_{\mathfrak p}\) 使 \(vw\equiv-\zeta^{-h_{\mathfrak p}}\)。在 \(\mathfrak p\mid a\) 仍用 (128) 的驯参考及 \(w\) 选点位移 \(k^a_{\mathfrak p}\)。即使有共同素，也对两组参考及原重数分别记账。以下 \(\ell(\mathfrak p),\lambda_i(\mathfrak Q)\) 表示对应普通类的 \(\nu\) 投影模 \(p\) 后的读数。则有
\[
 \sum_{\mathfrak p\mid d} v_{\mathfrak p}(d)\,
      h_{\mathfrak p}k_{\mathfrak p}\ell(\mathfrak p)
 =
 \sum_{\mathfrak p\mid a} v_{\mathfrak p}(a)\,
      k^a_{\mathfrak p}\lambda_1(\mathfrak Q^0_{\mathfrak p})
 -
 \sum_{\mathfrak p\mid d} v_{\mathfrak p}(d)\,
      h_{\mathfrak p}\lambda_1(\mathfrak Q^0_{\mathfrak p}).         \tag{141}
\]
左边读取同一素上两个标签的乘积。若能独立确定右边，则这个条件可检验具有相同两个边际和的不同联合分配。两式 (133) 本身分别只读取 \(h\) 的分组和及 \(k\) 的总一阶矩。

**证明。** \(I^*\lambda_1=\ell N\)，且 \((I^*)^3\lambda_2=0\)。对 \(x\in M\) 及 \(s\in\mathbf F_p\)，故有 \(\lambda_2(\tau^s x)=\lambda_2(x)+s\lambda_1(x)+\binom{s}{2}\ell(Nx)\)。扩张算子 \(j\) 在 \(D/pD\) 上的像为 \((\sum_i\tau^i)M=I^{p-1}M\)，因为 \(N\) 满射；\(p\ge5\) 保证 \(\lambda_2\) 消去这个像。在 (128) 中，一个差素的两个选点相对参考是 \(\tau^{k-h}\mathfrak Q^0,\tau^k\mathfrak Q^0\)。其差的读数为 \(-h\lambda_1(\mathfrak Q^0)+(\binom{-h}{2}-hk)\ell(\mathfrak p)\)。按 \(h\) 求和时，(98) 使 \(\binom{-h}{2}\) 项逐行消失。每个坐标素 \(\mathfrak p\mid a\) 都满足 \(\ell(\mathfrak p)=0\)，故它的两项之差只余 \(k^a_{\mathfrak p}\lambda_1(\mathfrak Q^0_{\mathfrak p})\)。代入 (128) 得 (141)。

若将差素的参考改作 \(\tau^r\mathfrak Q^0\)，则 \(k\) 变为 \(k-r\)，\(\lambda_1(\mathfrak Q^0)\) 增加 \(r\ell(\mathfrak p)\)，两边同步变化。在每个有理 \(q\mid d\) 上，若 \(\ell(\mathfrak p)\ne0\)，可唯一平移整条驯参考轨道使 \(\lambda_1(\mathfrak Q^0)=0\)。两种读数在驯共轭下同乘 \(\omega^\nu\)，故该平移对整条轨道一致。在 \(a\) 的参考轨道平移时，\(\ell(\mathfrak p)=0\)，而 \(\sum_{\mathfrak p\mid q}\lambda_1(\mathfrak Q^0_{\mathfrak p})=0\) 来自非平凡驯权，故右边的总和仍不变。若 (140) 成立而 (141) 两侧经独立算术约束不相等，(96) 就给出严格首步。(140) 失败时，上述证明仅给出短链的必要条件。

单颗差素处的原方程容许联合标签变化。具体地，取 \(q\ne2,p\)，假设 \(\mu_{p^2}\subset\mathbf Q_q\) 且 \(2\in\mathbf Q_q^{\times p}\)。任取 \(m\ge1\)，令 \(b=1,\ c=1+q^m\)，Hensel 引理给 \(\mathbf Z_q^\times\) 中的 \(a\)，使 \(a^p+b^p+c^p=0\)。在 \(K\otimes\mathbf Q_q\) 中，各对共轭分量上 \(O_b\) 与 \(Q/O_a\) 的约化分别为 \(\zeta,-\zeta^{-1}\)；有关分母非零，因为 \(a/b\) 的 \(p\) 次方约化为 \(-2\)，而 \((-\zeta^i)^p=-1\)。先选 \(v\) 的剩余根以取得任意 \(k\)，再选 \(w\) 的剩余根以取得任意 \(h\)。两根由 Hensel 引理唯一抬升，另一共轭分量取倒数。故当地费马等式连同 \(v_q(d)=m\) 仍容许任意这样的选择；全局等式 (141) 还利用了全域的两根和首层普通类群。

<a id="ordinary-units-and-norms-on-the-coordinate-branches"></a>

### 9.30 固定坐标分支上的真单位与逐因子范数

沿用 (139a)–(139b)，令 \(K=\mathbf Q(\zeta_p),\ g=(p-1)/2,\ t=\zeta^i\)，其中 \(i\ne0\bmod p\)。写 \(L=K(S),\ M=K(x,y),\ S=x+y,\ P=xy=S(S-1)/(S+\kappa)\)。各分支取数域；另行求整组交点的范数时按交重数计。以下 \(q_i=[Q_i]\)、\(a_i=[O_i(x,y)]\)、\(b_i=[Q_i/O_i(1,y)]\) 都是乘法群模 \(p\) 次幂的加法记号。

**单位与斜率。** 每条几何分支上的 \(O_i(x,y),O_i(1,x),O_i(1,y),Q_i\) 都是 \(\mathcal O_M^\times\) 的元素。设 \(J_M\) 是普通理想类延拓，且 \(D_\ell=\delta(x_\ell)\ne0\) 如 (118)。若 \(J_M D_\ell\ne0\)，则 (139b) 中的包含对任一 \(n\in\mathbf F_p^\times\) 有同一判定：
\[
 [x_\ell]\in\mathcal V_{M,n}\quad\Longleftrightarrow\quad q_M=0.
 \qquad p\nmid[M:K]\ \Longrightarrow\ J_M D_\ell\ne0 .              \tag{142}
\]
其中 \(q_M\) 是 §9.28 末所定义的商中的类。

为证单位性，在 \(M\) 的每个有限处取本原局部射影坐标 \([A:B:C]=[1:x:y]\)。若 \(A+Bt\) 约化为零，则费马方程迫使 \(C=0\) 于剩余域。此点为 \([-t:1:0]\)，而三次式 \(J\) 在此取 \(t(1+t)\)，是圆分单位，因为 \(\Phi_p(-1)=1\)。矛盾。交换 \(B,C\) 同理处理 \(A+Ct\)。若 \(B+Ct\) 约化为零，则 \(A=0\) 于剩余域；在 \([0:-t:1]\) 上 \(J=-t(1-t)\)，只可能在野处消失。此处 \(B,C\) 是单位，\(A-B,A-C\) 也是单位。由 \(J=0\) 得 \(v(B+C)=v(A)+v(\kappa)=v(A)+2v(1-\zeta)\)。所以 \(B+C\zeta^{\pm i}\) 的赋值同为 \(v(1-\zeta)\)，商仍是单位。于是除 \(x_\ell\) 的扭项外，(139b) 的全部类均由真单位表示。普通根理想映射消去真单位，并将 \([x_\ell]\) 送到 \(J_MD_\ell\)。故 \(J_MD_\ell\ne0\) 时，\(u_M\) 不属于 \(q_M\) 张成的空间，在 §9.28 的三种可能中，仅余 \(q_M=0\) 或二者独立。式 (142) 随之成立；最后一项还用到 \(N_{M/K}J_M=[M:K]\)。

**有序分支与整个交。** 令 \(d_M=[M:K]\)，\(C_{M,z}(X)=N_{M/K}(X-z)\)。定义 \(A_{i,M}=N_{M/K}O_i(x,y),\,B_{i,M}=N_{M/K}O_i(1,x)\)，则
\[
 \begin{aligned}
 A_{i,M}&=C_{M,x/y}(-t)/C_{M,x/y}(-t^{-1}),\\
 B_{i,M}&= t^{2d_M} C_{M,x}(-t^{-1})/C_{M,x}(-t),\qquad
 N_{M/K}Q_i=(-t^{-1})^{d_M}B_{i,M}.                               \tag{143}
 \end{aligned}
\]
这些式子对二次坐标多项式已经分裂的有序分支也适用，由各线性因子的范数直接得到。若只给定 \(S\) 的一个首一不可约因子 \(f\)，可同时计算其两种坐标次序的范数。置 \(V_t(S)=(S+\kappa)(1+St)+S(S-1)t^2\)。在 \(K[S]/(f)\) 上，二次代数中 \(O_i(x,y)\) 的范数为 \(t^2\)，\(O_i(1,x)\) 和 \(O_i(1,y)\) 的范数均为 \(V_t(S)/V_{t^{-1}}(S)\)。再到 \(K\) 取范数即得 \(t^{2\deg f}\) 及 \(\operatorname{Res}(f,V_t)/\operatorname{Res}(f,V_{t^{-1}})\)。二次式已分裂时，这两个数给两分支的乘积。

令 \(\mathcal A\) 为 \(K\) 上由 \(1+X^p+Y^p=0,\ (1-X)(1-Y)(X+Y)+\kappa XY=0\) 定义的有限交代数。其长度为 \(D=3p-1\)：(139a) 的多项式首一、次数 \((3p-1)/2\)，而 \(S+\kappa\) 在商代数中可逆，再添首一二次坐标式。消去 \(Y\) 的结果式 \(C(X)=\operatorname{Res}_Y(Y^p+1+X^p,(1-X)(1-Y)(X+Y)+\kappa XY)\) 与 \(N_{\mathcal A/K}(X-x)\) 相差一个非零常数。事实上，第一式对 \(Y\) 首一，结果式是自由 \(K[X]\) 模上第二式的乘法行列式，其零点重数是相应余核的局部长度。取 \(X=-t\) 有 \(C(-t)=[-t(1+t)]^p\)，故 \(C(-t^{-1})/C(-t)=1\)。由 (143)、\(D=3p-1\) 及交换 \(x,y\) 的二次范数得
\[
 N_{\mathcal A/K}O_i(x,y)=t^{-1},\qquad
 N_{\mathcal A/K}O_i(1,x)=N_{\mathcal A/K}O_i(1,y)=t^{-2},\qquad
 N_{\mathcal A/K}Q_i=t^{-1},\quad N_{\mathcal A/K}(Q_i/O_i(1,y))=t. \tag{144}
\]
射影交另有一个边界点 \([0:-1:1]\)。若以 \(A\) 作其局部参数并令 \(C=1\)，则 \(B=-1+O(A^p)\)，三次式首项为 \(-\kappa A\)，其交重数为一。式 (144) 已删去该点。各不可约分支的范数仍须由 (143) 计算。尤其，(144) 的合乘结果不能给出任一指定分支上 \(q_M\) 是否为零。

<a id="the-coordinate-exchange-and-the-central-radical"></a>

### 9.31 交换两个坐标与中央根式的精确判据

取 (139a) 的一个几何分支。记 \(E=F(S),\ L=K(S),\ M=L(x,y),\ P=xy\)。这里 \(\Delta_S=S^2-4P\ne0\)，否则 \(b=c\)，与 (138) 后的非零结式矛盾。假定 \(\Delta_S\) 在 \(E\) 非平方。若在 \(L\) 仍非平方，取 \(M/L\) 的交换自同构 \(\tau\)，并在 \(M^\times/M^{\times p}\) 上置 \(\iota=\tau\)。若在 \(L\) 成为平方，则 \(M=L=E(\sqrt{\Delta_S})\)，\(L/E\) 的非平凡自同构 \(\tau\) 同时交换 \(x,y\) 并将 \(\zeta\) 取逆，此时置 \(\iota=-\tau\)。两个情形的 \(\iota\) 均为线性对合。可用限制把 \(L^\times/L^{\times p}\) 视作 \(M^\times/M^{\times p}\) 的子空间，因为 \([M:L]\mid2\)。

以加法写幂类。令 \(\epsilon=[\zeta],\ A_i=[O_i(x,y)],\ X_i=[O_i(1,x)],\ Y_i=[O_i(1,y)],\ q_i=[Q_i]=X_i-i\epsilon,\ T_i=q_i-Y_i\)。恒等式 \(O_i(y,x)=\zeta^{2i}/O_i(x,y)\) 给出
\[
 a_i=A_i-i\epsilon,\quad t_i=T_i+i\epsilon,\quad
 h_i=2q_i-T_i
 =\left[\zeta^{-i}\frac{1+S\zeta^i+P\zeta^{2i}}
                         {1+S\zeta^{-i}+P\zeta^{-2i}}\right],
 \qquad \iota a_i=-a_i,\quad \iota t_i=-t_i,\quad \iota h_i=h_i,\quad \iota\epsilon=\epsilon .
 \tag{145}
\]
在第二种情形，\(\tau\) 在比值 \(O_i\) 上同时将下标变号，前置负号正好消去额外的取逆。因 \(\rho\) 为奇数，同样有 \(\iota[x_\ell]=[x_\ell]\)。

定义 \(W=\langle A_i,T_i,q_i-i^\rho q_1\rangle\)，再令 \(Z\) 为下列向量的张成：对所有满足 \(\sum_i(\alpha_i a_i+\beta_i t_i)=0\) 的关系，取 \((\sum_i i(\alpha_i-\beta_i))\epsilon\)。故 \(Z\) 是零空间或 \(\epsilon\) 线，且与 \(n\) 无关。用 \(2(q_i-i^\rho q_1)-(T_i-i^\rho T_1)=h_i-i^\rho h_1\) 改换生成元，得到
\[
 [Q_1]\in W\quad\Longleftrightarrow\quad
 h_1\in\langle h_i-i^\rho h_1:1\le i<p\rangle+Z
                         \quad\text{in }L^\times/L^{\times p}.       \tag{146}
\]
事实上 \(2q_1-h_1=T_1\)。组合 \(\sum_i(\alpha_i A_i+\beta_i T_i)\) 属于 \(\iota\) 的正部当且仅当其负部 \(\sum_i(\alpha_i a_i+\beta_i t_i)\) 为零，此时它恰是 \(Z\) 定义中的那个向量。这个证明保留了有序两坐标可能贡献的一个单位根方向。设 \(z=\zeta,\ \alpha=z-z^{-1},\ \beta=(1-z)/z^2,\ \gamma=z^2-z,\ \delta=z^{-1}-z\)。代入 \(P=S(S-1)/(S+\kappa)\) 并分解二次式，得
\[
 h_1=\left[z^2\,\frac{(S-\alpha)(S-\beta)}{(S-\gamma)(S-\delta)}\right].
 \tag{147}
\]
各因子在几何分支上非零，由 \(1+xz^{\pm1},1+yz^{\pm1}\ne0\) 得到。特别地，对 \(S\) 在 \(K\) 上的首一最小多项式 \(f\)，(147) 的代表元的范数为 \(z^{2\deg f}f(\alpha)f(\beta)/(f(\gamma)f(\delta))\)。

**何时可用交换。** 任一实嵌入下，\(0<\kappa<4\)。不存在同时为实数的坐标 \(x,y\)。若皆负，以 \(s=-x-y>0\) 记其和，则 (139a) 给 \(\kappa=s+s(1+s)/(xy)\ge s+4+4/s\ge8\)。若符号相反，交换后写 \(x>0,\ y=-u,\ u^p=x^p+1\)。有 \(\kappa=(u-x)(x-1)(u+1)/(xu)>0\)，从而 \(x>1\)。因 \(u-x\le1/(p x^{p-1})\)，得 \(\kappa\le2(x-1)/(p x^p)\le2/(p(p-1))\)（对正函数微分即可）。然而 \(\kappa\ge4\sin^2(\pi/p)\ge16/p^2\)。同为正数也与费马等式矛盾。因此，只要 \(E\) 有一个实嵌入，当处必有 \(\Delta_S<0\)，即可使用 (145)–(146)。

**两簇都为奇次时的全局不可约性。** 设 \(p\equiv3\bmod4,\ p\ge37\)。在 \(\kappa=4\sin^2(\pi/p)\) 的实嵌入，\(H_\kappa\) 没有实根。若 \(S\) 为实根，则 \(x,y\) 是非实共轭；写 \(x=r e^{i\theta},y=r e^{-i\theta}\)，其中 \(r>0,\ 0<\theta<\pi\)。三次等式等价于 \((r+r^{-1})\cos\theta=2\cos^2\theta-\kappa/2\)。故 \(\theta=\pi/2+\eta\)，且 \(0<\sin\eta\le(\sqrt{1+\kappa}-1)/2<\kappa/4\)。在此嵌入 \(\sin^2(\pi/p)<\sin(\pi/(2p))\)，例如由 \(\sin(\pi/p)<\pi/p,\ \sin(\pi/(2p))\ge1/p,\ p>\pi^2\) 得到。因此 \(0<p\eta<\pi/2\)，\(\cos(p\theta)=\sin(p\eta)>0\)，与 \(2r^p\cos(p\theta)=-1\) 矛盾。

第一个实嵌入没有实根，故 \(H_\kappa\) 在 \(F\) 上的每个不可约因子次数都是偶数，又至多为 \(p+(p-1)/2<2p\)，因而素于 \(p\)。底变换到 \(K\) 与加入有序坐标至多使次数除以二或乘以二。因此当 \(p\equiv3\bmod4\) 时，无论底数二的 Wieferich 条件如何，(142) 对全部有序分支成立。

野素处两簇的次数为 \((p-1)/2,p\)；下节 (148) 的赋值计算证明第一簇不可约，并在非 Wieferich 条件下证明第二簇也不可约。

在另一实嵌入取 \(\kappa=4\cos^2(\pi/(2p))>3\)。对 \(\eta\in[\pi/p,3\pi/(2p)]\) 有 \(0<\sin\eta<1/2\)，于是 \(r+r^{-1}=\kappa/(2\sin\eta)-2\sin\eta>2\) 唯一给出连续的 \(r>1\)。\(1+2r^p\cos(p\theta)\) 在两端依次为 \(1\) 与 \(1-2r^p<0\)，故此嵌入确有实 \(S\) 根。若 \(2^{p-1}\not\equiv1\bmod p^2\)，上述两簇在 \(F\) 的野完成给出次数 \((p-1)/2,p\) 的两个不可约因子。若 \(H_\kappa\) 在 \(F\) 可约，其两个因子必具有这两个奇次数，在第一个实嵌入都必须有实根，矛盾。故 \(H_\kappa\) 在 \(F\) 不可约。第二个实嵌入遂使 \(E=F(S)\) 有实位，从而 \(E\cap K=F\)，\(H_\kappa\) 在 \(K\) 也不可约。此时唯一的无序分支同时具有 (145) 的交换和 (148) 的野处，实现这两种读数所需的是同一个数域。

<a id="wild-branch-and-the-last-gaussian-row"></a>

### 9.32 野素处的坐标分支与末项高斯根

令 \(m=(p-1)/2,\ F=K^+\)，沿用 (139a)–(139b) 的 \(\kappa,S,P,x,y\)，其中 \(M_0=K(S),\ M=M_0(x,y)\)。本节所说的分支是几何坐标对的数域。保留秩六第二情形 A 型的 \(p\ge37,\ 0\ne\ell\) 及 \(\rho\)；只用到 \(\rho\) 为奇数且 \(\rho\ne p-2\bmod (p-1)\)。后一事实由 \(A_\rho\ne0\) 和 Herbrand 必要方向、\(B_2=1/6\) 得到。由于 \(p\) 在 \(K\) 的唯一上素为主理想，普通不分歧扩张 \(E_\ell\) 在此分裂，故 \(x_\ell\) 在野处已经开根。

**两组野处根。** 在 \(F\) 的野完成以 \(v_F(\kappa)=1\) 归一，故 \(v_F(p)=m\)。模极大理想有 \(H_\kappa(S)\equiv S^m(1+S)^p\)。Hensel 因式分解给出次数为 \(m,p\) 的两组。第一组的每个根都满足
\[
 S\equiv0,\qquad v_F(S)=1,\qquad v_F(S+\kappa)=p/m .
                                                                    \tag{148}
\]
事实上置 \(T=S+\kappa,\ A=S(S-1)\)。若 \(v_F(T)\le v_F(S)\)，则 \(P=A/T\) 为整，而 \(D_p(S,P)\equiv S^p\) 在剩余域为零，与 \(D_p=-1\) 矛盾。故 \(v_F(T)>v_F(S)=1\)。此时 \(v_F(P)<0\)。Dickson 展开中 \(S^p\) 之外的各项为 \(c_j S^{p-2j}P^j,\ 1\le j\le m\)，其中 \(c_j=(-1)^j p\binom{p-j}{j}/(p-j)\) 的赋值均为 \(m\)。这些项的赋值随 \(j\) 严格递减，因此末项必须具有赋值零，即 \(m+1+m(1-v_F(T))=0\)，得到 (148)。其分母为 \(m\)，故整组在 \(F\) 的野完成上不可约、全分歧且为驯扩张。与二次扩张 \(K/F\) 合成仍为驯扩张。

若 \(2^{p-1}\not\equiv1\bmod p^2\)，第二组在 \(K\) 的野完成上也是一个次数 \(p\) 的不可约因子。写 \(r=S+1\)，在 \(r=0\) 附近取整幂级数 \(G(r)=1+D_p(S,A/T)\)。有 \(G(r)\equiv r^p\bmod p\)。在 \(S=-1\)，\(x_0,y_0\) 是和为 \(-1\)、积为 \(-2/(1-\kappa)\) 的根，分别模 \(\kappa\) 为 \(1,-2\)。写 \(x_0=1+\varepsilon,\ y_0=-2-\varepsilon\)，则 \(v_F(\varepsilon)\ge1\)，故 \(G(0)\equiv2-2^p\bmod p\kappa\)；最后两项的纯 \(\varepsilon^p\) 相消。于是 \(v_F(G(0))=m\)。对 \(v_F(r)>0\) 的根，次数 \(1,\ldots,p-1\) 的项比常数项深，\(r^p\) 的系数为单位，更高项比 \(r^p\) 深。故 \(v_F(r)=m/p\)，其分母在二次延拓后仍为 \(p\)。因此，在此非 Wieferich 假设下，每个承载 (148) 的 \(K\)-不可约因子的次数都素于 \(p\)：其从第一组取得的局部次数在 \(1,\ldots,m\) 之间，从第二组取得的次数为零或 \(p\)。

**范数单位的局部独立性。** 在承载 (148) 的 \(M_0\) 野完成改令 \(v(\lambda)=1,\ \lambda=\zeta-1\)，以 \(e'\) 记对 \(K\) 野完成的分歧指数，故 \(p\nmid e'\)。置 \(\alpha=S/P,\ \beta=1/P\)。由 (148) 有 \(v(\beta)=2+2/m,\ v(\alpha)=4+2/m\)。定义
\[
 C_i=\zeta^{-2i}\frac{1+S\zeta^i+P\zeta^{2i}}
                          {1+S\zeta^{-i}+P\zeta^{-2i}},
 \qquad L_j=\prod_{i=1}^{p-1}(C_i\zeta^{-2i})^{a_{ij}},
 \qquad v(\log L_j)=j+2+2/m                                      \tag{149}
\]
其中 \(j=1,3,\ldots,p-2\)，整数 \(a_{ij}\equiv i^{-j}\bmod p\)。在该完成模 \(p\) 次幂的群中，\([\zeta]\) 和 \([L_j]\ (j\le p-4)\) 线性独立。

确实，去掉单位根的商为 \((1+\alpha\zeta^{-i}+\beta\zeta^{-2i})/(1+\alpha\zeta^i+\beta\zeta^{2i})\)。对 \(p\nmid t\)，和 \(\sum_i a_{ij}(\zeta^{-ti}-\zeta^{ti})\) 的赋值恰为 \(j\)。将 \((1+\lambda)^{\pm ti}\) 展至 \(j\) 阶，低于 \(j\) 阶的系数均模 \(p\) 为零，常数为零；第 \(j\) 阶的系数模 \(p\) 为 \(((-t)^j-t^j)(p-1)/j!\ne0\)。若 \(p\mid t\)，该和恒为零。对数级数的一次 \(\beta\) 项因而给 (149)，一次 \(\alpha\) 项更深。在总次数 \(h\ge2\) 的项，二项式系数为整数，分母至多损失 \(v(h)=(p-1)v_p(h)\)，相应的单位根和仍有赋值至少 \(j\)。因 \(h-1\ge(p-1)v_p(h)\) 且 \(v(\beta)>1\)，这些项都比 \(j+v(\beta)\) 深，亦涵盖 \(p\mid h\)。在此深度对数保持赋值。对 \(j\le p-4\)，所得深度小于 \(p\)，对应整数赋值 \(e'(j+2+2/m)\) 不被 \(p\) 整除，因为 \(m(j+2)+2\equiv1-j/2\bmod p\)。深度小于 \(p\) 的局部单位 \(p\) 次幂，若剩余值为一，其首个非零整数赋值必被 \(p\) 整除：在 \(v(z)<1\) 时 \(v((1+z)^p-1)=p v(z)\)，在 \(v(z)\ge1\) 时至少为 \(p\)。深度一的 \(\zeta\) 也通过此检验。各深度互异，给出所称独立性。

**有交换对合的分支。** 设 \(S^2-4P\) 在 \(F(S)\) 中非平方，取 §9.31 的线性对合 \(\iota\)。若 \(M/M_0\) 为二次扩张，则取交换两坐标的 \(\iota=\tau\)；否则 \(M=M_0\)，取 \(\iota=-\tau\)，这里 \(\tau\) 交换两坐标并将 \(\zeta\) 变为 \(\zeta^{-1}\)。在任一有 (148) 的此类分支，对每个 \(n\ne0\) 有
\[
 [x_\ell]\in\mathcal V_{M,n}
       \quad\Longleftrightarrow\quad E_\ell\subseteq M_0 .         \tag{150}
\]
按 (145) 的记号，\(1+\iota\) 将 (139b) 的三类生成元依次送到 \(2i\epsilon,-2i\epsilon,[C_i]-2n i^\rho[x_\ell]\)。事实上两种交换下都有 \(\iota X_i=Y_i,\ \iota Y_i=X_i,\ \iota\epsilon=\epsilon,\ \iota[x_\ell]=[x_\ell]\)，且 \(X_i+Y_i-2i\epsilon=[C_i]\)。这些像都属于 \(M_0^\times/M_0^{\times p}\)，由 \([M:M_0]\mid2\) 可知它嵌入 \(M^\times/M^{\times p}\)。设有包含关系，以 \(d_i\in\mathbf F_p\) 表示第三类生成元的系数。施以 \(1+\iota\) 后得到
\[
 2(1+n\textstyle\sum_i d_i i^\rho)[x_\ell]
       = b[\zeta]+\sum_i d_i[C_i\zeta^{-2i}]
\]
其中 \(b\in\mathbf F_p\)。右边的行在 \(i\mapsto-i\) 下变号，所以只需 \(d_i\) 的奇部，将其在基 \(i^{-j}\) 中展开。野处左边为零。由 (149)，各 \(j\le p-4\) 的系数和 \(b\) 必为零；深度 \(p+2/m\) 的末行不能抵消较浅的行。于是 \(d_i\) 的奇部是 \(i\) 的标量倍。因 \(\rho\ne p-2\)，\(\sum d_i i^\rho=0\)。最后的 \(j=p-2\) 行在 \(M_0\) **整体为零**：在 \(M\) 中其幂类等于 \([f(-x)f(-y)]\) 的两倍，其中 \(f(u)=\prod_{i=1}^{p-1}(1-\zeta^i u)^i\)，因为 \(\sum i^2=0\bmod p\)。由 \((-x)^p+(-y)^p=1\)，费马曲线的显式高斯二项式恒等式给该积一个 \(p\) 次根；这些因子非零，由 (139b) 前的坐标条件可知。二次延拓在模 \(p\) 幂类上单射，故末行已在 \(M_0\) 为零。于是 \(2[x_\ell]=0\)，证明正向蕴含，反向由已开根立即得到。[高斯根恒等式 (5)](SYMMETRIC_HEISENBERG_QUOTIENT.md)

若 \(p\equiv1\bmod4\)，则承载 (148) 的全局分支自动有上述交换自同构。事实上 \(m\) 为偶数，\(F(S)\) 的对应完成中 \(v_F(P)=-(m+1)/m\)，所以判别式 \(S^2-4P\) 的整数赋值为奇数 \(-(m+1)\)。与 \(K\) 合成以后该处的附加分歧指数为一：在局部域最大非分歧扩张上，所有次数整除 \(m\) 的全分歧驯扩张包含于同一个次数 \(m\) 的驯扩张，且 \(2\mid m\)。故判别式在 \(K(S)\) 仍非平方。对任意承载 (148) 的 \(M_0\)，都有 \(E_\ell\not\subseteq M_0\)。因为 \([M_0:K]\le p+m<2p\)，一旦包含，\(p\mid[M_0:K]\) 迫使 \(M_0=E_\ell\)。但 \(v(S+\kappa)=2p/m\) 在 \(v(K_w^\times)=\mathbf Z\) 下的既约分母为 \(m/\gcd(m,2)>1\)，故 \(M_0/K\) 在该处分歧，而 \(E_\ell/K\) 处处非分歧。对 \(p\equiv3\bmod4\) 且 \(2^{p-1}\not\equiv1\bmod p^2\)，§9.31 已在承载 (148) 的无序坐标域建立所需的交换对合。因此，若 \(p\equiv1\bmod4\) 或 \(2^{p-1}\not\equiv1\bmod p^2\)，至少一条固定几何分支对每个 \(n\ne0\) 都不满足 (139b) 的包含，§9.28 的 Chebotarev 论证给出无穷多符合所列局部根式而仍被 \(\ell\) 检测的素。这些素是否同时出现在同一个原整数点的 \(J\) 中，尚须用原重数和全局标签决定。

<a id="the-three-original-linear-powers-at-the-first-cluster"></a>

### 9.33 野素处第一根簇上的三条原始线性幂条件

沿用 §§9.28–9.32 第二情形的本原整数起点，\(p\mid c\)，总秩六、A 型。记 \(L=K(S),\ M=L(x,y),\ m=(p-1)/2\)。原整数分解给出三个带符号的整数 \(p\) 次幂 \(a+c,\ b+c,\ p(a+b)\)。事实上，任一素数 \(q\ne p\) 若整除一条边的坐标和，则由本原性，其圆分余因子在 \(q\) 处约化为 \(p\) 乘单位。在 \(p\) 处，前两个和为单位，而 \(v_p(a+b)=p\,v_p(c)-1\)。以 \(a+c\) 为共同分母，定义
\[
 U=\frac{S}{1+y},\qquad R=\frac{1+x}{1+y},\qquad V=pR,\qquad
 \mathcal V^{\rm lin}_{M,n}=\mathcal V_{M,n}+\langle[U],[V]\rangle .
\]
在分母非零的剩余域中，这两个比值给出使三条线性式同时成为 \(p\) 次幂的**公共尺度存在**的充要条件。若 \(U,V\) 可开根，则把三坐标同乘 \((1+y)^{-1}\)，依次有 \(a+c=1,\ b+c=U,\ p(a+b)=V\)。

设该分支经过 (148)，且具备 §9.31 的一种交换作用。置 \(C=S^2/(1+S+P)\)，\(\epsilon=[\zeta]\)，取 (145) 的对合 \(\iota\)。用加法记幂类，则
\[
 \begin{array}{c|cc}
   & (1+\iota)[U] &(1+\iota)[V]\\ \hline
 \iota=\tau\quad\text{普通交换} &[C]&2[p]\\
 \iota=-\tau\quad\text{带符号交换} &[R]&2[R].
 \end{array}                                                       \tag{151}
\]
此式来自 \(U/\tau U=R,\ U\,\tau U=C,\ \tau R=R^{-1}\)。上述两类分支上，对每个 \(n\ne0\) 均有
\[
 [x_\ell]\in\mathcal V^{\rm lin}_{M,n}
 \quad\Longleftrightarrow\quad E_\ell\subseteq L .
 \qquad\text{在这一根簇上恒有 }E_\ell\not\subseteq L .              \tag{152}
\]

**证明。** 在 \(L\) 的指定完备化取 (149) 的赋值 \(v(\zeta-1)=1\)。记 \(B=v(P^{-1})=2+2/m\)，则 \(v(S)=2,\ v(p)=2m\)，此地在 \(K\) 上的分歧指数 \(e'\) 与 \(p\) 互素。对原有的各类，(145) 同时给出普通交换及带符号交换下的公式 \((1+\iota)[x_\ell]=2[x_\ell]\)，\((1+\iota)A_i=2i\epsilon\)，\((1+\iota)T_i=-2i\epsilon\)，\((1+\iota)q_i=[C_i]\)，此处 \(C_i\) 如 (149)。这些投影都来自 \(L^\times/L^{\times p}\)。

在普通交换下，投影所得局部关系除原来的单位外还含 \(c[C]+d[p]\)。由 \(v(C)=4+B\)，对整数值赋值取模 \(p\) 得 \(d=2c\)。具体地，等式乘 \(m\) 后代入 \(2m=p-1\)，其中 \(m,e'\) 在模 \(p\) 下均可逆。因此新投影项只可能沿 \([p^2C]\) 方向相消。由 \(D_p(S,P)=-1\) 中最后的 Dickson 项可算出该单位的精确深度，
\[
 (-1)^m p S P^m=-1+O_v(B+4),\qquad
 \frac{(p^2 C)^m}{(-1)^{m+1}(pS)^p}
      =1-\frac mP+\text{赋值大于 }B\text{ 的项}.
\]
这里 \(O_v(d)\) 表示赋值至少为 \(d\) 的项。按 (148)，末项以前每个正指标的 Dickson 项的赋值均至少为 \(v(S^2/P)=4+B\)，而 \(S^p\) 的赋值更大，得到第一式。第二式代入 \(C=S^2 P^{-1}(1+(1+S)/P)^{-1}\) 即得，用到 \(v(S)>0\) 和 \(p\nmid m\)。符号本身可开 \(p\) 次根。所得单位深度为 \(B\)，介于 \(\zeta\) 的深度 \(1\) 和首个奇行的深度 \(B+1\) 之间。

在带符号交换下，唯一新增投影方向为 \(M=L\) 中的 \([R]\)。由 \((x-y)^2=S^2-4P\) 得 \(v((x-y)^{-1})=B/2\)。精确等式
\[
 -R=\frac{1+(S+2)/(x-y)}{1-(S+2)/(x-y)}
\]
给出深度 \(B/2\)，同样介于 \(1\) 和 \(B+1\) 之间。两种新深度都小于 \(p\)，且各自的整数化深度（普通交换时为 \(e'B\)，带符号交换时为 \(e'B/2\)）都与 \(p\) 互素，因为 \(mB=2m+2\equiv1\bmod p\)。因此 §9.32 的局部幂判据说明，两种交换下各自剩下的新投影方向都与 \(\epsilon\) 及 (149) 中 \(j\le p-4\) 的各奇行线性独立。\(j=p-2\) 的最后一行由 §9.32 的高斯根在全局为零。

现对 \([x_\ell]\) 的候选关系施 \(1+\iota\)，设 \(d_i\) 是 (139b) 第三族的系数。局部上 \(x_\ell\) 已是 \(p\) 次幂。上述独立性迫使新方向的系数为零。普通交换下即 \(c=d=0\)；带符号交换下，两个原始系数可能保留一个组合，但其投影在 (151) 中恒等于零。余下关系与 (150) 证明中的投影关系相同。系数向量的奇部只能是 \(i\) 的常数倍，故由 \(\rho\ne p-2\) 得 \(\sum d_i i^\rho=0\)。最后一行全局为零，遂得 \(2[x_\ell]=0\) 于 \(L^\times/L^{\times p}\)。普通交换时，从 \(L\) 到 \(M\) 的幂类限制因 \([M:L]=2\) 为单射。反向直接由 \(E_\ell\) 的定义成立。又 \([L:K]\le p+m<2p\)。若 \(E_\ell\subseteq L\)，则 \(L=E_\ell\)，然而 (148) 给出 \(v(S+\kappa)=2p/m\)，其既约分母 \(m/\gcd(m,2)>1\)，与 \(E_\ell/K\) 不分歧矛盾。这就证明了 (152)。

由 §§9.31–9.32，当 \(p\equiv1\bmod4\)，或当 \(p\equiv3\bmod4\) 且 \(2^{p-1}\not\equiv1\bmod p^2\) 时，至少有一条分支同时具备交换作用和 (148)。对每个允许的 \(n\)，将 §9.28 的切博塔廖夫论证用于 \(M(\sqrt[p]{\mathcal V^{\rm lin}_{M,n}})\)，得到无穷多个绝对剩余次数为一的素位，同时实现非零的 \(\ell\) 读数、(139b) 的所有局部根和同一尺度下的三条线性幂条件。尚需把这些条件与 (139) 中同一整数点的原重数和标签联系起来。

**加入线性根式在整个第一根簇上的影响。** 对本节假设下的每个 \(p\) 和每条经过 (148) 的分支，\([x_\ell]\in\mathcal V^{\rm lin}_{M,n}\) 都等价于 \([x_\ell]\in\mathcal V_{M,n}\)。有交换作用时，这由 (152) 得到。若无上述任一种交换，由 §§9.31–9.32 必有 \(p\equiv3\bmod4\)，且 \(\Delta_S\) 已是 \(E=F(S)\) 中的平方。因而 \(x,y\in E,\ M=KE\)。此处 \(E\) 在指定野素位的完备化在 \(F\) 上全分歧且次数 \(m\) 为奇数，故 \(E\cap K=F\)。取 \(M/E\) 的非平凡对合 \(\tau_0\)，它固定 \(x,y\) 并把 \(\zeta\) 变为 \(\zeta^{-1}\)。于是投影 \((1-\tau_0)/2\) 固定 (139b) 的每个生成元和奇权类 \([x_\ell]\)，同时把来自 \(E\) 的 \([U],[V]\) 都投为零。这就把增广空间中的任何包含关系投回原空间。对 \(p\equiv3\bmod4\) 且 \(2^{p-1}\equiv1\bmod p^2\) 的无交换分支，原包含关系仍待判定。

<a id="the-weighted-varying-part-of-the-two-root-ideals"></a>

### 9.34 两个原根理想中相位变化部分的带重贡献

回到 (121)、(136a) 的同一个第二情形整数点。在 \(G_\rho=\mathrm{Cl}(K)\{p\}_\rho\) 中，记两边共同的非零奇权类为 \(D\)，其深度为 \(d\)。固定 (121) 的 \(\psi:G_\rho\to\mathbf Z/p^{d+1}\)，使 \(\psi(D)=p^d\)。对 \(i=R,R_b\)，把标记理想按 \(v^2/\sigma_2v\) 在有理素 \(q\mid i\) 的共轭上素是否取常值分为两部分。令
\[
 \mathfrak C_i=\prod_{q\mid i,\ {\rm const}}\mathfrak q_i(q)^{v_q(i)},\qquad
 V_i=2\sum_{q\mid i,\ {\rm varying}}v_q(i)e_\rho[\mathfrak q_i(q)]_{\{p\}},
 \qquad T_i=N_{K/\mathbf Q}\mathfrak C_i,\quad B=2R_a^{3/(p-1)} .
\]
每颗标记素剩余次数为一，且 \(\gcd(T_R,T_{R_b})=1\)，因为 \(R\mid |c|,\ R_b\mid |b|\)。由 (118) 的完整理想类等式、(121) 上方的逐素分解和 (136a)，逐项有 \(D=V_i+2e_\rho[\mathfrak C_i]_{\{p\}}\) 及 \(T_i\le B\)。因此
\[
 \psi(V_R)=\psi(V_{R_b})=0\quad\Longrightarrow\quad
 \psi(e_\rho[\mathfrak C_R]_{\{p\}})=\psi(e_\rho[\mathfrak C_{R_b}]_{\{p\}})
        =2^{-1}p^d\quad\bmod p^{d+1}.
 \qquad
 2^{p-1}\equiv1\bmod p^2\quad\Longrightarrow\quad T_RT_{R_b}\le B. \tag{153}
\]
为证乘积界，在 (136a) 的证明中取 \(2\) 的 Teichmüller 提升 \(m_2\bmod p^2\)。两边常值轨道的标签分别为 \(0\) 和 \(2(2-m_2)/p\bmod p\)。在所给同余下 \(m_2=2\bmod p^2\)，所以对两边的每个常值 \(q\)，\(q^{v_q(i)}\mathcal O_K\) 都整除同一个 \(\mathfrak B_0\)。两边互素给 \((T_RT_{R_b})^{p-1}\le N\mathfrak B_0\le2^{p-1}R_a^3\)。

特别地，若两项 \(\psi(V_i)\) 均为零，两边各须有一颗不同的常值有理素 \(q_i\le B\)，满足
\(v_p(v_{q_i}(i))+v_p\big(\psi(e_\rho[\mathfrak q_i(q_i)]_{\{p\}})\big)\le d\)，其中零读数的赋值记为无穷大。在 (153) 的同余下还须 \(q_Rq_{R_b}\le B\)。若该 \(\psi\) 在这些界内没有所需的一对互素支撑，至少一条边的相位变化部分给出非零的原重数 Artin 和。这里 \(\psi\) 读取奇权根理想，(139) 的 \(\ell\) 读取偶权理想；要排除主化线，仍须联系这两种读数。(128) 位于首层实类群；其实理想延拓到复层后仍被共轭固定，故其奇权投影为零。比较时须保留 (118)、(121) 的有向标记素，或先建立关于它们的互反配对。仅有 \(V_i\in\langle D\rangle\) 不能推出 \(\psi(V_i)=0\)，例如 \(V_i=D\) 时全部目标读数已由变化部分提供。

**三个混合标签连同指定重数可以局部实现。** 在 (152) 的一个有交换的分支上固定 \(\ell,n\ne0\)。给定任意 \(t\in\mathbf F_p^\times\)，存在三个不同的完全分裂有理好素 \(q_0,q_1,q_2\)（指在 \(K\) 完全分裂），每处都有一个精确的 \(\mathbf Z_{q_j}\) 费马点以及 (152) 中增广空间各生成元的局部根。可令 (137) 在选出的实素处依次取标签 \(r_j=j\)，并令正整数重数 \(e_j=v_{\mathfrak p_j}(J)\) 满足
\[
 (e_0\lambda_{\mathfrak p_0},e_1\lambda_{\mathfrak p_1},e_2\lambda_{\mathfrak p_2})
       =(t/2,-t,t/2)\quad\text{in }\mathbf F_p^3 .                 \tag{154}
\]
故这三颗素对 (139) 右侧的零次、一次、二次矩分别贡献 \(0,0,t\)。任意有限精度下，这三组坐标同余还可由同一个整数三元组实现。

为证，(148) 证明首簇在 \(F\) 的野完成上不可约；特征为零，故这个 \(m\) 次因子可分。它与另一簇的约化互素，因此其根在 \(H_\kappa\) 中也都是单根。在几何点 \(x\ne y,\ S+\kappa\ne0\)，换元 \((x,y)\mapsto(S,P)\) 的雅可比行列式为 \(x-y\) 或其负数；三次式对 \(P\) 的偏导为 \(S+\kappa\)。故 \(1+x^p+y^p=0,\ J(1,x,y)=0\) 横截相交。首簇上 \(v(x)=v(y)=-1-1/m\)，从而 \(x^p,y^p\ne1\)，也无 \(x^p=y^p=-1/2\)。所以 \(D_*\)、\(x-y\) 及雅可比行列式均只排除有限个额外素。由 (152) 选三颗不同的剩余次数一的好素，使 \(\lambda_{\mathfrak p_j}\ne0\)。在每处独立选定满足 (154) 的正整数 \(e_j\)。用二元 Hensel 引理将相应剩余解提升为同时满足 \(1+x^p+y^p=0,\ J(1,x,y)=q_j^{e_j}\) 的 \(\mathbf Z_{q_j}\) 解。用共同单位尺度 \((1+y)^{-1}\) 缩放三坐标时，三次式的赋值不变，三个线性因子在当地同时有根。其余单位根式由 \(q_j\ne p\) 提升。在 \(K\otimes\mathbf Q_{q_j}\) 的分裂分量中为 \(v\) 的共轭选取根，使共轭配对的分量互为倒数，因而 \(v_2=\sigma_2v\) 的标记分量也已确定。此后用根单位平移标记处的 \(w\)，在共轭分量取倒数，即可任意指定 \(G=w v_2/v\bmod q_j\) 的标签，因为 \(G^p\equiv-1\)。最后逐坐标用中国剩余定理，即得任意有限精度的同时逼近。这一构造只指定三颗素的贡献，其他素的贡献以及全域根 \(v,w\) 对全部相位的约束仍属于原整数点问题。

<a id="norms-at-all-multiplicities-on-the-original-edges"></a>

### 9.35 原圆分底域中两条原边的全重数范数检验

保持 (118)、(121)、(153) 的第二情形秩六 A 型、非零侧边偶类首层主化及双无根假设，固定同一个整数点和全域根 \(v,w\in K=\mathbf Q(\zeta_p)\)。置 \(u=v^2/\sigma_2v\)。在 \(i=R,R_b\) 的每颗有理素 \(q\mid i\) 上，\(u\) 在所有 \(K\) 上素的约化均在 \(\mu_p\)。记对应指数为 \(r_{\mathfrak q}\)。这些素在 \(K\) 完全分裂。置 \(s_q=v_p(q-1),\ m_q=v_q(i)>0\)。在 (121) 的有向标记 \(\mathfrak q_i(q)\) 及其复共轭，\(|v_{\mathfrak q}(w)|=m_q\)。

对整数 \(N\ge1\)，在同一底域构造有限 étale 代数
\[
 Z_j=\sigma_j(u)/u^j,\qquad
 \mathcal A_N=\bigotimes_{j=1}^{p-1}K[T_j]/(T_j^{p^N}-Z_j),\qquad
 \log_\zeta(Z_j\bmod\mathfrak q)
       =j(r_{\sigma_j^{-1}\mathfrak q}-r_{\mathfrak q})\pmod p .    \tag{155}
\]
等式来自 \(\sigma_j\zeta=\zeta^j\)。因所有上素构成一个轨道，一颗 \(q\) 属于 (153) 的变化部分，恰当且仅当在任取的一颗上素至少有一个 \(Z_j\) 的约化非平凡。\(u\) 与选取 \(v\) 时的单位根因子无关。

**当地范数。** 令 \(\mathcal N_{N,\mathfrak q}\) 为 \((\mathcal A_N\otimes_K K_{\mathfrak q})^\times\) 到 \(K_{\mathfrak q}^\times\) 的范数像。在上述两条边的每颗标记处有
\[
 \mathcal N_{N,\mathfrak q}=
 \begin{cases}
 K_{\mathfrak q}^\times,&q\ \mathrm{constant},\\
 \{z:p^{\max(0,N+1-s_q)}\mid v_{\mathfrak q}(z)\},&q\ \mathrm{varying}.
 \end{cases}
 \qquad
 \min\{N:w\notin\mathcal N_{N,\mathfrak q}\}
       =s_q+v_p(m_q)\quad(q\ \mathrm{varying}).                     \tag{156}
\]
常值时所有剩余方程都有解 \(T_j=1\)。因 \(q\ne p\)，Hensel 提升给乘积代数的一个底域因子，其范数满射。变化时，任一几何剩余根元组至少有一个坐标的阶恰为 \(p^{N+1}\)，其余坐标的阶整除 \(p^{N+1}\)。故每个 Frobenius 轨道的长度都等于 \(q\bmod p^{N+1}\) 的乘法阶，即 \(p^{\max(0,N+1-s_q)}\)。各方程模 \(q\) 可分且常数项为单位，故每个当地因子都是该次数的不分歧域。不分歧域扩张的单位范数满射，赋值像为该次数的倍数，多个同次因子的范数乘积仍有这个像。这给出 (156)，且乘 \(w\) 以单位根不改变判定。单个原始 \(p\) 次单位根剩余的局部次数计算已有[三坐标比值根塔，式 (1)](FERMAT_UNBOUNDED_IDEAL_NORM_OBSTRUCTIONS_IN_THE_THREE_COORDINATE_RATIO_TOWERS.md)。这里的联合代数同时识别两个原根理想在所有标记素处的变化和常值部分。

取 \(N\ge\max_{q\mid RR_b}(s_q+v_p(m_q))\)。由 (136a)，两条边各有一颗变化素，故同一 \(w\) 在两处均为当地非范数，也不是 \(\mathcal A_N/K\) 的全局范数。再取 (121) 的普通不分歧循环域 \(L_\psi/K\)，使标记素的算术 Frobenius 由 \(\psi(e_\rho[\mathfrak q]_{\{p\}})\) 编码。对 \(i=R,R_b\) 分别有
\[
 \psi(V_i)\ne0\ \Longrightarrow\
 \exists q\mid i:\quad
 w\notin\mathcal N_{N,\mathfrak q_i(q)},\qquad
 w\notin N_{(L_\psi)_{\mathfrak Q}/K_{\mathfrak q_i(q)}}
                (L_\psi)_{\mathfrak Q}^{\times}
 \quad(\mathfrak Q\mid\mathfrak q_i(q)).                            \tag{157}
\]
事实上 \(V_i\) 的带重和非零，必有变化素满足 \(m_q\psi(e_\rho[\mathfrak q_i(q)]_{\{p\}})\ne0\)。因此该 Frobenius 的阶不整除 \(m_q\)，证明第二个非范数断言，第一个由 (156) 得到。于是两边变化部分的 \(\psi\) 和若都为零，(153) 的两个互素常值理想必须承担规定读数；只要其中一边的和非零，(157) 就把两种非范数落实在这一边同一颗标记素的同一原重数上。

**两个指定主化域中的原重数。** 对任意有限扩张 \(M/K\)、变化标记 \(\mathfrak q\) 及 \(\mathfrak P\mid\mathfrak q\)，以 \(e,f\) 记当地分歧指数和剩余次数。将 (156) 底变换到 \(M_{\mathfrak P}\)，有限剩余域的大小变为 \(q^f\)，\(v_p(q^f-1)=s_q+v_p(f)\)，且 \(v_{\mathfrak P}(w)=e v_{\mathfrak q}(w)\)。故首次非范数层精确变为 \(s_q+v_p(m_q)+v_p(ef)\)。尤其取 \(M=\mathbf Q(\mu_{p^2})E_\ell\)。由原支撑分裂及 (118)，\(q\mid RR_b\) 有 \(q\equiv1\bmod p^2\)，且每颗坐标素在 \(E_\ell/K\) 分裂，故此处 \(e=f=1\)。在这个域中，原偶类 \(D_b\) 已在第一实层主化，另外两边的共同奇类 \(D\) 已在 \(E_\ell\) 主化，而所有变化标记的局部非范数及其首次深度都保留。这一结论允许 \(p\) 整除原重数。

**全域互反的限制。** 任意圆分层 \(C_s=\mathbf Q(\mu_{p^s})\) 上，复共轭 \(\iota\) 把 \(Z_j,w\) 各送到其倒数。Hilbert 符号的自同构等变性及双线性给 \((Z_j,w)_{\iota\mathfrak Q,p^s}=(Z_j,w)_{\mathfrak Q,p^s}^{-1}\)。自共轭素处符号为一，各共轭对在同一个有理素上即已抵消。再令 \(T\) 为在圆分层加入任意有限多个 \(v,w\) 的共轭、\(Z_j\) 的共轭的 \(p\) 幂次根后所得的正规闭包。每个根及其全部复共轭值都有绝对值一。复共轭在这些生成元及根单位上逐个取逆，故它与 \(\mathrm{Gal}(T/\mathbf Q)\) 的每个元素交换。反之，\(L_\psi/\mathbf Q\) 正规，且复共轭在 \(\mathrm{Gal}(L_\psi/K)\) 上按奇权取反。因此 \(T\cap L_\psi=K\)，因为在交域的 \(p\) 群上取反和恒等同时成立。这个无交结论允许 (157) 的两个扩张在一颗实际标记素上同时给出非范数。由此得到严格下降还须证明这些原带重读数不相容，或独立地迫使 \(w\) 属于有关范数群。

<a id="the-cubic-norm-and-the-capitulating-line"></a>

### 9.36 三阶范数给每个相位同一个非零主化类

在秩六第二情形的 A 型单侧差分支，取 \(F=K^+,\ K=\mathbf Q(\zeta_p),\ H=v_p(c)\)，并沿用 (118)、(131) 的 \(I_b,v,\nu,D_b=e_\nu[I_b]_{\{p\}}\ne0\)。这里 \(v^p=(b+c\zeta)/(b+c\zeta^{-1}),\ (v)=I_b/\bar I_b,\ \bar v=v^{-1}\)。通过二次延拓识别 \(F\) 与 \(K\) 的普通 \(p\) 类群的实部。A 型给 \(3\mid p-1,\ 3\mid\nu\)，且 \(\nu\) 为偶权。取 \(t\in\mathbf F_p^\times\) 阶为三，\(J_3=\langle\sigma_t\rangle,\ \pi=1-\zeta\)，并置
\[
 n=\prod_{\sigma\in J_3}\sigma v,\qquad
 \mathfrak A=\prod_{\sigma\in J_3}\sigma I_b,\qquad
 \mathfrak B_r=(n-\zeta^r)\bar{\mathfrak A},\qquad
 M=|bc(b-c)|,\qquad
 \prod_{r\in\mathbf F_p}\mathfrak B_r=(M)(\pi)^3.                  \tag{158}
\]
根 \(v\) 乘以任一 \(p\) 次单位根不改变 \(n\)，因为 \(1+t+t^2=0\bmod p\)。又 \(\bar n=n^{-1}\)，\((n)=\mathfrak A/\bar{\mathfrak A}\)，故每个 \(\mathfrak B_r\) 为整理想且被复共轭固定。实际有 \(\mathfrak A^p=(\prod_{h\in\{1,t,t^2\}}(b+c\zeta^h))\)。取 (134) 的 \(x=\zeta,y=\zeta^t\)，则 \((xy)^{-1}=\zeta^{t^2}\)。由 \((n^p-1)\bar{\mathfrak A}^p\) 得 (158)，其中三个非零单位根差的理想均为 \((\pi)\)。特别地 \(n^p\ne1\)。若非野素整除 \(M\)，则它不在 \(\mathfrak A\bar{\mathfrak A}\) 上。事实上这些分母只位于 \(R_a\) 上；其有理素整除 \(a\)，在 \(K\) 完全分裂，且与 \(bc\) 互素。若还整除 \(b-c\)，由费马等式和本原性该素只能是 \(2\)，与完全分裂矛盾。因此，对每颗 \(\mathfrak P\mid(q,M),\ q\ne p\)，恰有一个标签 \(r\) 使 \(n\equiv\zeta^r\bmod\mathfrak P\)，且在该 \(\mathfrak B_r\) 中恰取原重数 \(v_q(M)\)。共轭素有同一个标签，可在实素 \(\mathfrak p\) 处读取。此外 \(\sigma_t\) 把标签 \(r\) 变为 \(tr\)。若同一有理素的所有上素标签恒定，唯一可能的常值为零。

在野素处以 \(v_\pi(\pi)=1\) 归一化。因 \(v^p\equiv1\bmod\pi\)，有 \(n\equiv1\bmod\pi\)。\(\sigma_t n=n\)，而 \(\sigma_t\) 在 \((\pi)/(\pi^2)\) 上乘 \(t\ne1\)，故 \(n\equiv1\bmod\pi^2\)。于是 \(r\ne0\) 时 \(\mathfrak B_r\) 的野赋值恰为一；(158) 及 \(p\nmid b(b-c)\) 给 \(\mathfrak B_0\) 的野赋值为 \(s_0=(p-1)(H-1)+3\)。记 \(s_r=1\) 对 \(r\ne0\)。除去野素后 \(\mathfrak B_r/(\pi)^{s_r}\) 由 \(F\) 中的整理想延拓，因为 \(K/F\) 在非野处不分歧。其 \(\nu\) 权完整理想类为 \(e_\nu[\bar{\mathfrak A}]_{\{p\}}=3D_b\)，因为 \(\sigma_t\) 与共轭在该权上均为恒等。因此每个 \(r\in\mathbf F_p\) 都满足
\[
 \sum_{\substack{\mathfrak p\mid M,\ \mathfrak p\nmid p\\r(\mathfrak p)=r}}
       v_q(M)\,e_\nu[\mathfrak p]_{\{p\}}=3D_b
        \quad\text{in }\mathrm{Cl}(F)\{p\}_\nu,\qquad (q)=\mathfrak p\cap\mathbf Z.                               \tag{159}
\]
(159) 的右侧在第一实层主化，且在底层非零。对 \(r=0\)，每个全轨道常值的有理素贡献一个有理主理想之类，即零。故删掉所有这些素后等式仍成立。

置 \(h=\max\{j:D_b\in p^j\mathrm{Cl}(F)\{p\}_\nu\}\)。因 \(D_b\) 阶为 \(p\)，对有限阿贝尔群取循环分解，可取 \(\Lambda:\mathrm{Cl}(F)\{p\}_\nu\to\mathbf Z/p^{h+1}\)，使 \(\Lambda(D_b)=p^h\)。具体地，\(D_b\) 的非零坐标在各自循环因子的最高非零层，取其中长度最短者再乘单位即得。对 (159) 用同一 \(\Lambda\)，每个 \(r\) 都必须有一颗标签变化的有理素 \(q\mid M,\ q\ne p\) 及其一颗标签 \(r\) 的实上素 \(\mathfrak p\)，满足
\[
 v_p(v_q(M))+v_p\!\left(\Lambda(e_\nu[\mathfrak p]_{\{p\}})\right)\le h,\qquad
 3\nmid \operatorname{ord}_p(q),\qquad
 \operatorname{ord}_p(q)\mid\gcd(\nu,p-1).                           \tag{160}
\]
零读数取无限赋值。第一项由 \(3p^h\ne0\bmod p^{h+1}\) 得到。每颗入选的 \(q\) 都至少有一个非零标签，否则是已删去的常值素。若 \(3\mid\operatorname{ord}_p(q)\)，其在 \(K/\mathbf Q\) 的分解群含 \(\sigma_t\)，固定每颗上素，却把非零标签 \(r'\) 变为 \(tr'\)，矛盾。又 \(\sigma_q\) 固定实素 \(\mathfrak p\)，而在 \(\nu\) 权上按 \(\omega(q)^\nu\) 作用；该权投影非零迫使 \(q^\nu=1\bmod p\)。每个 \(q\) 至多给 \((p-1)/2\) 个实上素，覆盖全部 \(p\) 个标签至少需三个不同的有理素。特别是 \(D_b\) 模 \(p\) 可见时，**每个标签**都有一颗相位变化且原重数不被 \(p\) 整除的素。标签零的见证素另有一个非零标签。这些素可以来自 \(b,c,b-c\) 中任一支撑，包括坐标的线性因子；(159) 尚未把见证素定位到 \(R\) 或 \(R_b\) 上指定的有向根理想。

进一步令 \(T\) 为 \(M\) 中所有非野常值素按完整原重数组成的乘积，\(\mathcal S_0\) 为同时有零标签和非零标签的有理素集，\(f_q=\operatorname{ord}_p(q)\)。在每个复嵌入下 \(|n|=1\)，故
\[
 p^{s_0}\,T^{p-1}
       \prod_{q\in\mathcal S_0}q^{\,\operatorname{lcm}(6,f_q)v_q(M)}
             \ \le N_{K/\mathbf Q}\mathfrak B_0
             \ \le 2^{p-1}R_a^3 .                                   \tag{161}
\]
上界使用 \(N I_b=R_a\)。对下界，\(\mathfrak B_0\) 还被 \(J_3\) 和复共轭生成的六阶群固定。每个混合标签素的一个零标签上素至少带上它的整个六阶群轨道。该轨道大小为 \(6/\gcd(6,f_q)\)，每个 \(K\) 上素的范数为 \(q^{f_q}\)。常值素则把整个有理主理想的范数计入。这些素与野素互不相同，得 (161)，且 (160) 为 \(\mathcal S_0\) 提供至少一颗有效原重数的素。

对三阶范数相位重做 (153) 的 \(R,R_b\) 常值分解，两个常值范数 \(T_R^\triangle,T_{R_b}^\triangle\) 的乘积整除 \(T\)，因为 \(R\mid |c|,\ R_b\mid |b|\) 且 \((b,c)=1\)。若同一个 (121) 的 \(\psi\) 消去两边变化部分，各常值部分仍须分别贡献 \(2^{-1}\psi(D)\)。故这两个互素支撑与 (160) 的零标签见证素共受 (161) 的一个上界约束，对所有此处的 A 型素数成立。若 \(3\mid\operatorname{ord}_p(2)\)，(161) 还控制 (153) 原来按二倍标签定义的两个常值范数：由 (136a) 的常值轨道证明，在相应全部剩余分量有 \(\sigma_2v=v^{[2]}\)，其中方括号为模 \(p^2\) 的 Teichmüller 提升。边上 \(v^{p^2}=1\)；因 \(t\in\langle2\rangle\)，相继迭代给 \(n=v^{1+[t]+[t^2]}=1\)，其中指数为 \(0\bmod p^2\)。故旧常值素也是三阶范数常值素。一般情形须保留两种相位划分。这里 \(\Lambda\) 读出偶权侧类，\(\psi\) 读出奇权根理想，而 (131) 的 \(\ell\) 消去 \(D_b\)。这些等式仍需与同一个整数点的三种读数联结。

**把相位见证定位到有向的奇权标记。** 令 \(G=G_\rho/p^{d+1}G_\rho\)，\(d\) 为 (121) 中共同奇权类 \(D\) 的深度。在两条边 \(i=R,R_b\) 上保留有理素集合
\[
 \mathcal D_i=\{q\mid i:\ v_q(i)e_\rho[\mathfrak q_i(q)]_{\{p\}}\ne0
                       \text{ in }G\},\qquad \mathcal D=\mathcal D_R\cup\mathcal D_{R_b}.
\]
(118) 保证两组各自非空。对 \(M=|bc(b-c)|\)，令 \(U\subset\mathrm{Cl}(F)\{p\}_\nu\) 由下列元素生成：对所有有三阶范数相位变化的 \(q\mid M,\ q\nmid p,\ q\notin\mathcal D\)，取其全部实上素的 \(v_q(M)e_\nu[\mathfrak p]_{\{p\}}\)。这是只用原点、原重数和普通类群定义的子群。由 (159)，
\[
 D_b\notin U\quad\Longrightarrow\quad
 \text{每个标签均由 }\mathcal D\text{ 中的变化素承担一个非零商类读数。} \tag{161a}
\]
事实上，把 (159) 映入 \(\mathrm{Cl}(F)\{p\}_\nu/U\)。每颗常值素的总贡献为零。其余非 \(\mathcal D\) 项被消去，而 \(3D_b\) 的像非零。故每一行在 \(\mathcal D\) 内有非零项。也可在该商上取一个检测 \(3D_b\) 的字符，一次读取全部行。因此至少有三颗不同的有理素属于这些原余因子。

在 (161a) 的条件下，可以选取**同一个** (121) 的循环字符 \(\psi\) 及**同一个** \(K\) 中的元素 \(Z\)，使这批覆盖全部标签的素，在各自**原有向标记**处同时给 \(w\) 两个非范数读数。具体地，对零标签和每个非零的 \(\langle t\rangle\) 标签轨道各选一颗见证素。一个非零项的 \(\sigma_t\) 平移使其标签遍历该轨道，且偶权读数保留，因为 \(3\mid\nu\)。所需有理素至多 \(1+(p-1)/3\) 颗。在 \(\mathrm{Hom}(G,\mathbf Z/p^{d+1})\) 中，消去 \(D\) 或消去任一所选有向带重类的条件各定义真子群。这里 \(D\) 在 \(G\) 中非零，每个非零元均可由一个这样的字符检测。所列子群总数小于 \(p\)，其并集不覆盖全群。将取得的字符乘以单位使 \(\psi(D)=p^d\)。在 \(q\mid i\) 的指定标记，\(\lvert v_{\mathfrak q_i(q)}(w)\rvert=v_q(i)\)，因此 \(w\) 在同一个普通不分歧域 \(L_\psi/K\) 当地不是范数。

再取 \(Z=\prod_{j=1}^{p-1}(\sigma_j n)^{a_j}\)。每颗所选变化素的全体上素至少有一个非零相位；故在固定有向标记处，\(Z\) 的相位给系数向量 \((a_j)\bmod p\) 一个非零线性泛函。所选素数目小于 \(p\)，同一向量可以避开所有核。于是 \(Z\) 在每个标记的约化都是本原 \(p\) 次单位根。(156) 的单因子证明给出，对 \(N\ge\max_q(v_p(q-1)+v_p(v_q(i)))\)（只取所选标记），\(w\) 在同一个 \(K[T]/(T^{p^N}-Z)\) 的每个指定完成也不是范数。每个标签的实素与有向标记可以是同一有理素之上的不同素，此处保留了有向标记本身的局部结论。若 \(D_b\in U\)，这个商允许所有行的目标同时消失；一般整数点究竟能否落在 \(U\) 中仍未确定。

<a id="the-odd-ideal-class-in-the-two-radical-towers"></a>

### 9.37 两条原根生成的塔中共同奇权类的主化

沿用 (118)、(121)、(153)。设第二情形秩六 A 型的两个严格首步均失败，取共同奇权类 \(D=[I_c/\bar I_c]=[I_a/\bar I_a]\)，它在 \(G_\rho=\mathrm{Cl}(K)\{p\}_\rho\) 中张成 \(\delta(x_\ell)\) 的直线。其中 \(\rho\) 为异于一的奇权。以适当的非零模 \(p\) 指数替换 \(x_\ell\)，使 \(\delta(x_\ell)=D\)；域 \(E_\ell\) 不变。记 \(g_v=g_{R_a}\)，\(g_w=\min(g_R,g_{R_b})\)，\(h=\max(1,g_v,g_w)\)。对 \(s\ge1\) 置 \(C_s=\mathbf Q(\mu_{p^s})\)，\(T_s=C_s(\sqrt[p^s]{\sigma_i v},\sqrt[p^s]{\sigma_i w}:i\in\mathbf F_p^\times)\)。这些域逐层递增。在普通除子群张量 \(\mathbf Z_p\) 后定义
\[
 P_v=p^{-g_v}e_\rho\operatorname{div}(v),\qquad
 P_w=p^{-g_w}e_\rho\operatorname{div}(w),\qquad
 A_v=[P_v],\quad A_w=[P_w]\in G_\rho .
\]
此处 \(v,w\) 是 \(K\) 中的原根，其除子分别来自 \(I_b/\bar I_b\) 以及 \((I_c/\bar I_c)/(I_a/\bar I_a)\)。故两列的支撑互素，且都是整列并各含一个 \(\mathbf Z_p\) 单位系数。事实上，在达到相应最小重数深度的有理素上，两颗定向标记素互为共轭，赋值相反。由于该素在 \(K\) 中全分裂，奇权投影在标记处的系数为原重数的 \(\pm2/(p-1)\) 倍。

置 \(B=C_h(\sqrt[p^{g_v}]{\sigma_i v},\sqrt[p^{g_w}]{\sigma_i w}:i\in\mathbf F_p^\times)\)，其中 \(p^0\) 次根就是元素自身。则
\[
 \bigl(\exists s\ge1:\ j_{T_s}D=0\bigr)
 \ \Longleftrightarrow\ E_\ell\subseteq\bigcup_s T_s
 \ \Longleftrightarrow\ E_\ell\subseteq B
 \ \Longleftrightarrow\ D\in\langle A_v,A_w\rangle .                 \tag{162}
\]
最右端只用到 \(K\) 中带原重数的普通理想类。

**证明。** \(T_s\) 包含两组完整共轭及所需单位根，因此在 \(\mathbf Q\) 上正规。各根在每个复嵌入下模长均为一，复共轭将其变为倒数，故复共轭是中心对合，\(T_s\) 为 CM 域。它在 \(K\) 上的伽罗瓦群是 \(p\) 群，由 Schur–Zassenhaus 在 \(\mathrm{Gal}(T_s/\mathbf Q)\) 中取补群，以识别底层驯权。核的阶为奇数，故补群中提升复共轭的对合正是上述中心对合。单位模 \(p\) 次幂的奇部由根单位表示，可对任一单位取它与其共轭之商。根单位的模幂 \(p\) 部只有驯权一，这由圆分字符模 \(p\) 得到。若 \(j_{T_s}D=0\)，则 \([x_\ell]\) 成为该域中权为 \(\rho\) 的单位类，故为零。反之，\(x_\ell\) 的 \(p\) 次根主化其普通根理想。这逐层证明了第一个等价。

取有限伽罗瓦稳定素集 \(\mathcal S\)，包含 \(x_\ell,v,w\) 及其共轭的全部除子支撑。记自由格 \(L=(\mathcal O_{K,\mathcal S}^{\times}/\mu(K))\otimes\mathbf Z_p\)，使用加法记号。由上述奇权单位计算，\(\operatorname{div}:L_\rho\to(\operatorname{Div}_{\mathcal S}K\otimes\mathbf Z_p)_\rho\) 为单射。像正是该除子模到普通类群的映射之核，这由 \(\mathbf Z_p\) 的平坦性及原理想正合列得到。在 \(L_\rho\) 中写 \(x=e_\rho x_\ell,\ V=e_\rho v,\ W=e_\rho w\)，其中 \(x\bmod p\) 代表原 Kummer 类。

若 \(E_\ell\subseteq T_s\)，在 \(C_s\) 上使用 Kummer 对偶，得 \(p^{s-1}x\) 模 \(p^s\) 属于 \(V,W\) 的张成。这一同余在底层 \(L_\rho/p^s\) 已经成立。事实上，膨胀限制正合列把 \(K^\times/K^{\times p^s}\) 上的限制核识别为 \(H^1(\mathrm{Gal}(C_s/K),\mu_{p^s})\)。圆分群交换，故该群只有驯权一。对完整共轭取权 \(\rho\) 投影只留下 \(V,W\) 两个生成元，而 \(\mathcal S\)-单位在 \(K\) 的幂根仍为 \(\mathcal S\)-单位。置 \(N=L_\rho\cap\langle V,W\rangle_{\mathbf Q_p}\)，则 \(L_\rho/N\) 无挠。由同余可得 \(x=y\bmod pL_\rho\)，其中 \(y\in N\)。上述两个互不重叠的单位系数保证其有理除子平面中的整格恰为 \(\mathbf Z_pP_v+\mathbf Z_pP_w\)。由于 \(\operatorname{div}(x)\) 可被 \(p\) 整除，故有 \(\operatorname{div}(y)=p(t_vP_v+t_wP_w)\)，其中 \(t_v,t_w\in\mathbf Z_p\)。其普通根理想类即 \(D=t_vA_v+t_wA_w\)。

反过来，若 \(D=t_vA_v+t_wA_w\)，由 \(pD=0\) 可取 \(y\in L_\rho\)，使 \(\operatorname{div}(y)=p(t_vP_v+t_wP_w)\)。两边根理想类相同，故 \(y=x\bmod pL_\rho\)：两除子之差除以 \(p\) 为主除子，在 \(L_\rho\) 中取生成元，再用除子映射的单射性即得。于是 \(p^{h-1}y=t_vp^{h-g_v}V+t_wp^{h-g_w}W\)。到 \(C_h\) 中模 \(p^h\) 读取此式，\(B\) 的 \(p^h\) 次 Kummer 根式由加法记号下的 \(p^{h-g_v}v,\ p^{h-g_w}w\) 的共轭给出，因此 \(E_\ell\subseteq B\)。又 \(B\subseteq T_h\)，遂得 (162)。

同一论证还确定整个 \(G_\rho\) 的主化核。具体地，\(\ker(j_B|G_\rho)=\bigcup_s\ker(j_{T_s}|G_\rho)=\langle A_v,A_w\rangle\)。在 \(B\) 中，\(P_v,P_w\) 的延拓分别是所取 \(p^{g_v},p^{g_w}\) 次根的主除子按 \(e_\rho\) 系数所作的和，所以两类均主化。反过来，设 \(A\in G_\rho\) 阶为 \(p^t\)，在塔中主化；取 \(s\ge t\) 大到该类在 \(T_s\) 已经主化。扩大 \(\mathcal S\) 以容纳 \(A\) 的代表及其共轭，取 \(x_A\in L_\rho\)，使其除子等于代表 \(A\) 的除子的 \(p^t\) 倍。其在 \(T_s\) 的类模 \(p^t\) 由单位表示，奇权 \(\rho\ne1\) 的单位商在此深度仍为零，故 \(x_A\) 在 \(T_s\) 为 \(p^t\) 次幂类的零元。前一段的限制与饱和证明现给出 \(p^{s-t}x_A\in\langle V,W\rangle_{\mathbf Z_p}+p^s L_\rho\)，继而 \(x_A=y\bmod p^tL_\rho\)，其中 \(y\in N\)。两列除子的原始性使 \(\operatorname{div}(y)/p^t\) 仍为 \(P_v,P_w\) 的整线性组合，故 \(A\in\langle A_v,A_w\rangle\)。

有限层界也可由惯性看出。在 \(C_s\) 上，取达到 \(g_v\) 的一颗有理素，其上一颗定向素处，除一项外的全部 \(v\) 坐标（每对相反下标取一项）及全部 \(w\) 坐标均为单位，开根仅产生不分歧局部扩张。驯惯性在剩下的一个根上作用的像为 \(p^{g_v}\mathbf Z/p^s\)；若 \(g_v\ge s\) 此像为零。取共轭遍及全部 \(v\) 下标。在达到 \(g_w\) 的素上同理处理 \(w\) 的各下标。特别地，若 \(g_v=g_w=0\)，这些惯性群生成 \(T_s/C_s\) 的整个 Kummer 群。

若侧边主化线模 \(p\) 可见，(132) 给 \(g_v=0\)，故 \(A_v=0\)。只用 \(v\) 的共轭开任意层根，原共同类 \(D\) 在每一层仍非零；由这些共轭的乘法差生成的相位塔亦然。在含两组根的塔中，记 \(b=\log_p\operatorname{ord}(A_w)\)，\(A_w=0\) 时定为零。则
\[
 \exists s\ge1:\ j_{T_s}D=0
 \quad\Longleftrightarrow\quad
 b>0\ \text{ and }\ \mathbf F_pD=\mathbf F_p\,p^{b-1}A_w,
 \qquad b\le g_w\le d .                                               \tag{163}
\]
因为 \(p^{g_w}A_w=0\)，(121) 给出 \(g_w\le d\)，而非平凡循环 \(p\) 群只有一条阶 \(p\) 直线。只取 \(v\) 的单族断言在 (162) 的证明中删去 \(W\) 即得。这一判据检测辅助域中的主化；若 (163) 成立，在原实域严格下降仍须利用整数点的进一步约束。

<a id="maximal-root-at-the-original-multiplicities"></a>

**原差素与侧根理想共同约束高次根。** 沿用 (162) 的非零底层侧类、首层主化及单侧差假设；本段先允许主化线模 \(p\) 不可见。置 \(g=g_w,\ b_w=\log_p\operatorname{ord}(A_w)\)，\(A_w=0\) 时 \(b_w=0\)。在 (132) 中记 \(D_\nu^+=\mathrm{Cl}(F)\{p\}_\nu\)，\(Y_b\) 为除以各重数的公共因子 \(p^{g_v}\) 后得到的实际类，因此 \(p^{g_v}Y_b=D_b\)。则有
\[
 b_w>0\ \Longrightarrow\
 e_\nu[\mathfrak p]_{\{p\}}\in pD_\nu^+\ \ (\mathfrak p\mid a),\quad
 Y_b\in pD_\nu^+,\quad D_b\in p^{g_v+1}D_\nu^+;
 \qquad
 D_b\notin pD_\nu^+\ \Longrightarrow\
 A_w=0,\quad \epsilon w\in K^{\times p^g},\quad
 j_{T_s}D\ne0\ \ (s\ge1),\quad \epsilon\in\mu_p(K).              \tag{164}
\]
更一般地，若 \(Y_b\bmod p\ne0\)，或者 \(D_b\) 在 \(D_\nu^+\) 中的深度等于 \(g_v\)，就有 \(A_w=0\) 及同样的原域高次根。若 \(g=0\)，由 \(p^g A_w=0\) 即有 \(b_w=0\)，幂指数是一；在可见情形 (163) 已给出各层不主化。以下设 \(g\ge1\)。

写 \(H=v_p(c),\ \lambda=1-\zeta,\ e=p-1,\ v_\lambda(\lambda)=1\)。所有 \(q\mid RR_b\) 均为 \(1\bmod p^2\)，两组原重数都被 \(p^g\) 整除，故 \(R,R_b\equiv1\bmod p^{g+2}\)。原坐标等式 \(v_p(R_b/R-1)=H-1\) 给 \(H\ge g+3\)。在唯一野完成 \(K_\lambda\)，\(O_a-1=c(\zeta-\zeta^{-1})/(a+c\zeta^{-1})\) 有赋值 \(He+1\)。又 \(Q=\beta/\bar\beta,\ \beta=-b+(a+b)/\lambda\)，这里 \(b\) 表示原整数坐标 \(b\)，\(v_p(a+b)=pH-1\)。因此 \(v_\lambda(Q-1)\ge(pH-1)e-1>He+1\)。于是 \(w^p=Q/O_a\) 落入 \(1+\lambda^{He+1}\mathcal O_{K_\lambda}\)。取实际局部根 \(\gamma=\exp(p^{-(g+1)}\log(w^p))\)，其指数的赋值至少为 \((H-g-1)e+1>1\)。有 \(\gamma^{p^{g+1}}=w^p\)，故 \(\epsilon=\gamma^{p^g}/w\in\mu_p(K_\lambda)=\mu_p(K)\)。于是原域元素 \(w'=\epsilon w\) 在该完成有 \(p^g\) 次根，且 \(w'\bar w'=1\)。[原余因子深度，式 (2)](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md)

对 \(t\ge1\)，令 \(U_t\subset K^\times/K^{\times p^t}\) 由在每个有限素的赋值可被 \(p^t\) 整除、在 \(K_\lambda\) 有 \(p^t\) 次根的类组成。秩六 A 型的普通实类群模 \(p\) 恰为一个二维偶权 \(\nu\)；由普通 Kummer 对偶，\(U_1^-\) 只有反射权 \(\rho=1-\nu\)。此处野素是主理想，普通不分歧扩张在该素分裂。对 \(t\ge2\)，\(U_t\to U_1\) 的核恰是 \(U_{t-1}\) 的 \(p\) 次幂像。事实上，若 \(\alpha=z^p\) 且 \(\alpha=\xi^{p^t}\) 于 \(K_\lambda\)，则 \(z/\xi^{p^{t-1}}\in\mu_p(K)\)，用这一全域根单位修正 \(z\) 即可，其他素的赋值可直接除以 \(p\)。由于驯群阶 \(p-1\) 可逆，逐层取权可见 \(U_t^-\) 也只有 \(\rho\) 权。\(w'\) 定义 \(U_g^-\) 中的类。其根理想类 \([\operatorname{div}(w')/p^g]\) 也只有 \(\rho\) 权，因而正是 \(A_w\)。根理想映射在 \(U_g^-\) 上单射，因为单位模 \(p^g\) 次幂的奇部来自根单位，只有权一，而 \(\rho\ne1\)。故 \([w']\) 阶为 \(p^{b_w}\)。

对任一有理素 \(q\mid a(b-c)\)，有 \(q\ne p\)，且在每颗 \(K\) 上素 \(\mathfrak q\) 处，
\((w')^p=Q/O_a\equiv-\zeta^{-1}\)。若 \(q\mid a\)，这是由 \(O_1(a,b)\equiv O_a\equiv\zeta^2\) 得到的。若 \(q\mid b-c\)，则 \(O_1(a,b)\equiv O_a\)，同余由 \(Q=-\zeta^{-1}O_1(a,b)\) 得到。这里 \(b,c\) 都是单位，若 \(a+b\zeta^{\pm1}\) 消失，会使 \((a/b)^p=-1\) 而原方程给 \((a/b)^p=-2\)，故分母和分子均非零。这也覆盖剩余特征二。取 \(j^\rho\ne j\bmod p\) 和正整数 \(m\equiv\omega(j)^\rho\bmod p^g\)，其中 \(\omega(j)\) 为 Teichmüller 提升。纯权性给 \(\sigma_j(w')/(w')^m\in K^{\times p^g}\)。该比的 \(p\) 次幂在 \(\mathfrak q\) 处约化为 \(\pm\zeta^{m-j}\)，故该比自身的剩余 \(p\) 主部阶恰为 \(p^2\)。它又是当地单位的 \(p^g\) 次幂，因此在每颗这样的素上 \(s_{\mathfrak q}=v_p(N\mathfrak q-1)=v_p(q^{\operatorname{ord}_p(q)}-1)\ge g+2\)。

若 \(b_w=0\)，单射性给 \(w'\in K^{\times p^g}\)。若 \(b_w>0\)，令 \(k=g-b_w\)。由 \([w']\) 的阶，有 \((w')^{p^{b_w}}=z^{p^g}\) 对某个 \(z\in K^\times\) 成立，故 \(w'/z^{p^k}\in\mu_{p^{b_w}}(K)=\mu_p(K)\)。当 \(k>0\)，这一差在野处也是 \(p^k\) 次幂，而 \(K_\lambda\) 不含原始 \(p^2\) 次单位根，故该差为一。于是有 \(f^{p^k}=w'\) 于 \(K\)；当 \(k=0\) 直接取 \(f=w'\)。可使 \(f\) 在野处有 \(p^{b_w}\) 次根，因为 \(w'=\gamma^{p^g}\)，\(k>0\) 时 \(f/\gamma^{p^{b_w}}\in\mu_{p^k}(K_\lambda)=\mu_p(K)\)，可再用它调整 \(f\)。由 \(f\bar f=1\) 及 \(\operatorname{div}(f)/p=p^{b_w-1}\operatorname{div}(w')/p^g\)，\(f\) 给出普通不分歧奇根式，且 \(\delta(f)=p^{b_w-1}A_w\ne0\)。

在每个 \(q\mid a(b-c)\) 的上素 \(\mathfrak q\)，\(f^{p^{k+1}}\equiv-\zeta^{-1}\)。故 \(f\) 的剩余 \(p\) 主部阶为 \(p^{k+2}\)。因 \(b_w\ge1\)，有 \(k+2\le g+1\le s_{\mathfrak q}-1\)，所以 \(f\) 在这些素处都是当地 \(p\) 次幂。非零普通字符 \(\chi_f\) 消去 \(b-c\) 的全部上素；而 (96)–(98) 的 \(V=B\) 及 \(\ell\ne0\) 保证 \(\ell\) 在其中至少一颗取非零值。\(K\) 与 \(F_0\) 之间的剩余次数整除六，故两种读数的消失性在两域一致。于是 \(\chi_f,\ell\) 在普通实 \(\nu\) 权字符平面上线性独立。二者都消去 \(a\) 的全部上素，\(\ell\) 的断言来自 (87)、(118)。因此对 \(F\) 中每颗 \(\mathfrak p\mid a\)，有 \(e_\nu[\mathfrak p]_{\{p\}}\in pD_\nu^+\)。这给出 (164) 的首个蕴涵及其关于 \(Y_b,D_b\) 的两项结论。

若 \(Y_b\bmod p\ne0\) 或 \(D_b\notin p^{g_v+1}D_\nu^+\)，以上排除 \(b_w>0\)。在可见主化线情形 \(g_v=0,\ Y_b=D_b\notin pD_\nu^+\)，故 \(A_w=0\)，而 (163) 保证整个辅助塔均不主化 \(D\)。只要 \(A_w=0\)，上述根理想单射即给规范化的实际根 \(w'\in K^{\times p^g}\)。当 \(g>0\)，这在原圆分域中给出 \(Q/O_a\) 的 \(p^{g+1}\) 次根。把这条变号比值的高次根化为指定实范数比的根或费马下降所需的严格减量，仍须进一步的整数点约束。

**原重数除尽后的两条有向根理想。** 在 (164) 取得高次根的分支，记
\[
 \mathfrak J_i=\prod_{q\mid i}
   \left(\frac{\mathfrak q_i(q)}{\overline{\mathfrak q_i(q)}}\right)^{v_q(i)/p^g}
       \quad(i=R,R_b).
\]
标记分别取 \(I_c,I_a\) 的分子素。(118) 与 \(w^p=Q/O_a\) 给出 \(\operatorname{div}(w)=p^g\operatorname{div}(\mathfrak J_R/\mathfrak J_{R_b})\)，这里对分式理想取其除子。取 \(y^{p^g}=\epsilon w\)，即得
\[
 (y)=\mathfrak J_R/\mathfrak J_{R_b},\qquad
 [\mathfrak J_R]=[\mathfrak J_{R_b}]=D^{(g)},\qquad
 p^gD^{(g)}=D,\quad \operatorname{ord}(D^{(g)})=p^{g+1}.            \tag{165}
\]
此等式在 \(K\) 的完整普通类群成立。因为 \(\epsilon^p=1\)，故 \(y^{p^{g+1}}=Q/O_a\)。至少一颗标记素上 \(v_p(v_q(i))=g\)，其在 \(Q/O_a\) 中的赋值绝对值为 \(p\,v_q(i)\)。所以 \(p^{g+1}\) 是该实际商在 \(K\) 可开的**最大** \(p\) 幂根指数。式 (165) 要求两边除掉共同的 \(p^g\) 后仍给同一个类；若两份原有向理想违反这个完整类等式，双无根假设即被排除，由 (96) 得严格首步。若等式成立，(165) 本身还没有构造 (96) 的实范数根或费马后继。

在主化线模 \(p\) 可见时，还能对整个普通希尔伯特类域 \(H_K\) 得到 \((\bigcup_sT_s)\cap H_K=K\)。此时 \(g_v=0\)，而 \(y\) 的除子现在在 \(R,R_b\) 的并集上也有一个素于 \(p\) 的原重数。分别在 \(R_a\) 上为 \(v\)、在 \(RR_b\) 上为 \(y\) 选一颗这样的有理素。在各自的有向共轭标记处，仅对应的一列有非零赋值，其余列是当地单位。由 §9.37 的惯性证明，对于在 \(C_s\) 上加入 \(v,y\) 全部共轭的 \(p^s\) 次根的域，这些驯惯性群生成整个相对伽罗瓦群。因此任何在 \(K\) 上处处不分歧的伽罗瓦子域都落在 \(C_s\)，而 \(C_s/K\) 在野素全分歧。用 \(w=\epsilon^{-1}y^{p^g}\) 并在需要时提高圆分层一级，即可将每个 \(T_s\) 嵌入这种域。这就给出所述交域。

<a id="difference-primes-and-the-entire-odd-kernel"></a>

**两侧深度的自举。** 记 \(d_0=b-c,\ H=v_p(c),\ g=g_w,\ k=\min(g_v,H-2)\)，并用 \(s'_q=v_p(q^{\operatorname{ord}_p(q)}-1)\) 表示 \(K\) 中剩余域的深度。这一段容许可见或不可见的侧边主化线。用前述奇权论证于 \(w\)，对每个 \(q\mid a d_0\) 有 \(s'_q\ge g+2\)：此处 \(w_i^p\equiv-\zeta^{-i}\)。在 \(q\mid d_0\) 时，分母若消失，\((-a/b)^p\) 会同时等于 \(1,2\)。当 \(g=0\)，这一同余本身就迫使 \(s'_q\ge2\)。同一结论适用于 \(q\mid s_b\)：有 \(b\equiv0,\ a=-c\)，从而 \(w_i^p\equiv\zeta^{-2i}\)。对 \(v\) 用深度 \(k\) 的同一论证，因 \(H\ge k+2\) 且全部除子重数被 \(p^k\) 整除。确实以 \(v_\lambda(\zeta-1)=1\) 归一，\(v_\lambda(\log O_b)=H(p-1)+1\)，除以 \(p^{k+1}\) 后的深度至少 \(p>1\)，在当地指数函数的收敛域内，可用一个全局 \(\mu_p\) 因子选定 \(v\) 的规范根；在 \(q\mid b\) 或 \(d_0\) 依次有 \(v_i^p\equiv\zeta^{2i},\zeta^i\)，故 \(s'_q\ge k+2\)。当 \(k=0\)，这两个同余本身已迫使剩余域含 \(\mu_{p^2}\)。

由 \(q\mid R_aR_b\) 都在 \(K\) 完全分裂，得 \(R_a\equiv1\bmod p^{g_v+g+2}\)，\(R_b\equiv1\bmod p^{g_{R_b}+k+2}\)。两条侧边确有精确差值深度：\((R_b/R_a)^p=(b/a)^p(b+c)/(a+c)\)，而 \(b=-a\bmod p^{pH-1}\)，所以右侧与 \((a-c)/(a+c)\) 模 \(p^{H+1}\) 相等；它与 \(1\) 之差的赋值为 \(H\)。因而 \(v_p(R_b/R_a-1)=H-1\)。比较两同余得 \(H-3\ge g+k\)。即使 \(g=0\)，也不可能有 \(k=H-2\)，故 \(k=g_v\)。以 \(B_{\mathrm{rad}}\) 表示 (162) 中的有界根域，则
\[
 H\ge g_v+g_w+3,\qquad
 s'_q\ge\max(g_v,g_w)+2\quad(q\mid d_0),\qquad
 \mathfrak q\mid d_0\ \Longrightarrow\
 \mathfrak q\text{ splits completely in }B_{\mathrm{rad}}/K.
                                                                    \tag{166}
\]
事实上在每颗这样的素，\(v_i,w_i\) 都是单位，剩余 \(p\) 部的阶至多为 \(p^2\)；上述下界保证当地含有所需单位根，且每个 \(v_i,w_i\) 分别已有 \(p^{g_v},p^{g_w}\) 次根。Hensel 提升即给完全分裂。(98) 中差素的像张成一维剩余商，故至少一颗 \(d_0\) 上素在 \(E_\ell\) 不分裂。于是 \(E_\ell\not\subseteq B_{\mathrm{rad}}\)，由 (162) 有 \(D\notin\langle A_v,A_w\rangle\)，且每个 \(T_s\) 中 \(D\) 保持非零。结论覆盖全部 \(g_v,g_w\) 及可见、不可见两种主化线。

整数侧余因子的更强交叉深度界见[第四位与交叉重数，§2](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md)。此处使用的是差素在整个有界根域中的分裂。

**全塔的普通奇权主化核。** 记 \(\mathscr K_\rho=\langle A_v,A_w\rangle\subseteq G_\rho\)，由 (162) 之后的核等式，它等于 \(G_\rho\) 在 \(B\) 中的主化核，也等于在全部 \(T_s\) 中的主化核之并。则
\[
 \mathscr K_\rho\ \text{is cyclic},\qquad
 |\mathscr K_\rho|=\max\{\operatorname{ord}(A_v),\operatorname{ord}(A_w)\},
 \qquad \mathscr K_\rho\cap\mathbf F_pD=0 .
 \tag{167}
\]
这里零群也视为循环群。主化线模 \(p\) 可见时，\(g_v=0\) 给 \(A_v=0\)，(164) 给 \(A_w=0\)，故对每个 \(s\)，整个 \(G_\rho\) 到 \(\mathrm{Cl}(T_s)\{p\}\) 的延拓均为单射。

为证，任取 \(0\ne A\in\mathscr K_\rho[p]\)。用类 \(A\) 的整理想代表 \(\mathfrak a\) 及 \(\mathfrak a^p\) 的生成元，在 \(K^\times/K^{\times p}\) 取该生成元的 \(\rho\) 权投影，再选实际代表 \(x_A\in K^\times\)。其根理想类为 \(A\)。同一权的单位商为零，故 \(A\mapsto[x_A]\) 良定、线性且单射。由于 \(A\) 在 \(B\) 主化，\(x_A\) 在 \(B\) 中的模 \(p\) 次幂类由单位表示。\(B/\mathbf Q\) 正规且为 CM 域，和 (162) 一样，奇部单位商只有驯权一。因此 \(E_A=K(\sqrt[p]{x_A})\subseteq B\)。

由 (166) 的野处根，\(v,w\) 在 \(K_\lambda\) 各乘一个 \(\mu_p(K)\) 元后有 \(p^{g_v},p^{g_w}\) 次根；所有共轭均有相应性质。故 \(B\) 的野完备化落入 \(K_\lambda(\mu_{p^{h+1}})\)，\(h=\max(1,g_v,g_w)\)。局部圆分塔在 \(K_\lambda\) 上唯一的 \(p\) 次子扩张由 \(\sqrt[p]\zeta\) 生成，其 Kummer 线有驯权一。因 \(\rho\ne1\)，\([x_A]\) 的当地限制为零。在其余有限素，\(x_A\) 的赋值均被 \(p\) 整除，故 \(E_A/K\) 在这些素处不分歧。于是 \(x_A\) 给出普通实 \(\nu=1-\rho\) 权字符 \(\chi_A\)。又因 \(B\) 在 \(d=b-c\) 的全部上素分裂，\(\chi_A\) 消去这些素。限制到实域不改变消失性，因为二次延拓的剩余次数与 \(p\) 互素。

普通实 \(\nu\) 权字符构成二维平面，而 \(\ell\) 在 \(d\) 的至少一颗素上非零。因此消去 \(d\) 全部上素的子空间至多一维，且与 \(\mathbf F_p\ell\) 交为零。由 \(A\mapsto\chi_A\) 的单射性，\(\dim_{\mathbf F_p}\mathscr K_\rho[p]\le1\)，并且 \(D\) 对应 \(\ell\) 的非零倍数，故 \(D\notin\mathscr K_\rho\)。有限阿贝尔 \(p\) 群的 \(p\) 挠至多一维即为循环群，其两个生成元的最大阶等于群阶。这证明 (167)。

这也给不可见分支一个原域中的开根结论。设 \(m=\min(g_v,g_w)>0\)，以 \(v_0,w_0\) 表示乘根单位后在野素分别能开 \(p^{g_v},p^{g_w}\) 次根的全域根。二者在 \(U_m^-\) 的根理想类分别为 \(p^{g_v-m}A_v,p^{g_w-m}A_w\)。它们都在 (167) 的循环群中。由于一个循环 \(p\) 群的任意两个循环子群必有包含关系，且 \(U_m^-\) 的根理想映射单射，存在整数 \(k\) 使
\[
 w_0/v_0^k\in K^{\times p^m}\qquad\text{或}\qquad v_0/w_0^k\in K^{\times p^m}.
 \tag{168}
\]
若 \(b-c\) 上的普通偶权素类模 \(p\) 已张成整个平面，则 (167) 证明中的消去子空间为零，故 \(A_v=A_w=0\)。此时两根分别在原域达到各自全部重数深度，(165) 也适用于不可见线。当该张成仅为一维，非零核的阶 \(p\) 子群被限制在消去所有差素的唯一字符线上；原共同类 \(D\) 由另一条字符线给出。

对野处规范化后的 \(v_0,w_0\)，还可明确两根所需的域。取 \(h=\max(1,g_v,g_w)\)，在 \(C_h\) 上分别加入所有共轭的 \(p^{g_v},p^{g_w}\) 次根。这个扩张在野处全分裂，其余处由原重数可除性而不分歧。在模 \(p^h\) 的幂类中，定义根式为 \(v_0^{p^{h-g_v}}, w_0^{p^{h-g_w}}\) 及其共轭。它们都是纯 \(\rho\) 权；(162) 的限制单射及 (164) 的根理想单射，把这个根式群同构到 \(\langle A_v,A_w\rangle\)。因此规范化后的有界根域在 \(C_h\) 上是一个普通不分歧循环扩张，次数就是 (167) 中的群阶。任意改变根单位相位时，野处可能多出一个权一的圆分因子。

<a id="common-oriented-classes-in-the-ramified-root-field"></a>

### 9.38 两条有向根理想在分歧根域中给出的普通理想类

保持秩六第二情形 A 型单侧差分支的假设。设 \(D_b\ne0\) 在第一实圆分层主化，且 (96) 的两个严格首步均失败。在 \(K=\mathbf Q(\zeta_p)\) 中取原根 \(w^p=Q/O_a\)。对两条边 \(U=R,R_b\)，令 \(\mathcal J_U\) 为原有向除子：在每颗 \(q\mid U\) 的 (121) 标记素取系数 \(m_q=v_q(U)\)，在其复共轭取 \(-m_q\)，其余系数为零。由 (118)，\(\operatorname{div}(w)=\mathcal J_R-\mathcal J_{R_b}\)，且两除子在普通类群中代表同一个阶 \(p\) 的纯奇权 \(\rho\) 类 \(D\)。置 \(g_U=\min_{q\mid U}v_p(m_q)\)。本节假设 \(\min(g_R,g_{R_b})=0\)，容许任一侧达到此最小值，也容许 \(D_b\) 模 \(p\) 不可见。

记 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\)，\(\sigma_i\zeta_p=\zeta_p^i\)。从 \(\mathbf F_p^\times/\{\pm1\}\) 选一组代表 \(\mathcal I\)，令 \(h=(p-1)/2\)。对 \(s\ge1\)，置 \(C_s=\mathbf Q(\mu_{p^s})\)，在 \(C_s\) 上加入 \(z_i^{p^s}=\sigma_i w\) 的根 \(z_i\)（\(i\in\mathcal I\)），所得域记作 \(P_s\)。以 \(j_{L/M}\) 同时表示除子或普通理想类的延拓；上横线表示复共轭。对每个 \(i\in\mathcal I\)，下式中的两份除子都有整数系数，且在 \(\mathrm{Cl}(P_s)\) 中有共同的类
\[
 B_{U,i}=\frac{j_{P_s/K}(\sigma_i\mathcal J_U)}{p^s},\qquad
 X_i=[B_{R,i}]=[B_{R_b,i}],\qquad p^sX_i=j_{P_s/K}(\sigma_iD).       \tag{169}
\]
在 \(\mathrm{Cl}(P_s)/j_{P_s/C_s}\mathrm{Cl}(C_s)\) 中记其像为 \(\widetilde X_i\)。令 \(G=\max(g_R,g_{R_b})\)、\(k=\max(0,s-G)\)。则有 \(\Delta\)-模同构
\[
 \big\langle\widetilde X_i:i\in\mathcal I\big\rangle
   \simeq \big((\mathbf Z/p^k\mathbf Z)[\Delta]\big)^-
   \simeq (\mathbf Z/p^k\mathbf Z)^h
          \quad\text{（最后一个同构仅指阿贝尔群）}.                       \tag{170}
\]
\(k=0\) 时取零群。这里的负部是复共轭按 \(-1\) 作用的部分。\(P_s/\mathbf Q\) 正规，因为 \(w_{-i}=w_i^{-1}\)（\(w_i=\sigma_iw\)），且已包含 \(\mu_{p^s}\)。任一 \(\sigma_j\) 的提升把 \(B_{U,i}\) 送到 \(B_{U,ji}\)，其中 \(B_{U,-i}=-B_{U,i}\)；\(\mathrm{Gal}(P_s/K)\) 固定这些除子。因此 (170) 上的作用与提升无关。

**证明。** 每颗 \(q\mid RR_b\) 在 \(K\) 完全分裂，在 \(C_s/K\) 不分歧。由于两个支撑互素、同一 \(q\) 的有向标记及其共轭互异，在 \(C_s\) 任一标记素上恰有一项 \(w_i\) 的赋值为 \(\pm m_q\)，其余项均为单位。此处 \(q\ne p\)，开单位的 \(p^s\) 次根只产生不分歧扩张；开前一项的根的分歧指数为 \(p^{\max(0,s-v_p(m_q))}\)。故 \(j_{P_s/K}(\sigma_i\mathcal J_U)\) 的各个系数均被 \(p^s\) 整除。又 \(B_{R,i}-B_{R_b,i}=\operatorname{div}(z_i)\)，得 (169)。

取 \(p\nmid m_q\) 的一颗原素。对于每个 \(i\) 取相应的平移标记，该处惯性在 \(z_i\) 上给出全部 \(\mu_{p^s}\) 倍数，同时固定其他 \(z_j\)。所以这些驯惯性群生成 \(\mathrm{Gal}(P_s/C_s)\simeq(\mathbf Z/p^s\mathbf Z)^h\)。扩张 \(C_{s+1}/C_s\) 在这些素处不分歧，故 \(C_{s+1}\) 不能包含在 \(P_s\) 中，从而 \(P_s\) 的全部 \(p\) 幂次单位根就是 \(\mu_{p^s}\)。

现在设 \(\sum_i a_i\widetilde X_i=0\)，其中 \(a_i\in\mathbf Z\)。可取 \(C_s\) 的除子 \(A\) 和 \(y\in P_s^\times\)，使 \(\operatorname{div}(y)=\sum_i a_iB_{R,i}-j_{P_s/C_s}A\)。所有 \(z_i\) 在每个复嵌入下模长为一，复共轭在这些生成元及根单位上均取逆，故与 \(\mathrm{Gal}(P_s/\mathbf Q)\) 交换。令 \(N\) 为 \(|\mu(P_s)|\) 的素于 \(p\) 的部分，\(z=(y/\bar y)^N\)。对每个 \(\tau\in\mathrm{Gal}(P_s/C_s)\)，\(\tau(y/\bar y)/(y/\bar y)\) 是单位，且所有复嵌入下的绝对值均为一。由 Kronecker 定理，此单位为单位根，故 \(\tau z/z\in\mu_{p^s}\)。此群被 \(\tau\) 固定，所以该比给出一个字符。由上述伽罗瓦群的独立坐标，存在整数 \(c_i\) 及 \(u\in C_s^\times\)，使 \(z=u\prod_i z_i^{c_i}\)。

在 \(U=R\) 达到 \(g_R\) 的一颗素及 \(U=R_b\) 达到 \(g_{R_b}\) 的一颗素上，分别取第 \(i\) 个正向标记。比较 \(z\) 两个表达式的赋值，并除以当地分歧指数，来自 \(C_s\) 的项均为整数。第一处的 \(B_{R,i}\) 有贡献，第二处为零，而 \(z_i\) 在两处符号相反。因此
\[
 p^s\mid(2Na_i-c_i)m_{q_R},\qquad p^s\mid c_i m_{q_{R_b}} .
\]
这迫使 \(p^k\mid a_i\)，因为 \(2N\) 素于 \(p\)。反之，取 \(g_U=G\) 的一侧。\(p^k B_{U,i}\) 恰为 \(K\) 中整系数除子 \(\sigma_i\mathcal J_U/p^{\min(s,G)}\) 的延拓。故 \(p^k\widetilde X_i=0\)，对每个 \(i\) 成立。必要性和充分性给出 (170)，负部的标准基可取 \((\sigma_i-\sigma_{-i})/2\)。

**普通类群中的阶。** 由 (166)–(167)，\(D\) 延拓到包含 \(P_s\) 的 \(T_s\) 仍非零，故 (169) 右端的每个共轭在 \(P_s\) 均有阶 \(p\)。因而
\[
 \operatorname{ord}(X_i)=p^{s+1}\quad(i\in\mathcal I),\qquad
 g_R=g_{R_b}=0\ \Longrightarrow\
 \langle X_i:i\in\mathcal I\rangle
   \simeq \mathbf Z/p^{s+1}\mathbf Z\ \oplus\
          (\mathbf Z/p^s\mathbf Z)^{h-1}.                              \tag{171}
\]
在两侧深度均为零时，(170) 使所有关系的系数都被 \(p^s\) 整除，而各个 \(p^sX_i\) 张成同一个阶 \(p\) 群，因为 \(D\) 为纯权。有限阿贝尔群的结构定理即给出第二式。

若 \(d\) 是 (121) 的共同奇权类深度，则 \(G\le d\)。故在预先指定的层 \(s=d+1\)，两条原边已要求 (170) 的商类在每个奇驯权上均非零。该子群位于由实际 \(w\) 构造的驯分歧扩张中；底层普通总秩六本身没有给出这个商的秩上界。要由 (170) 导出原实域严格首步，还需独立的整数点约束，例如证明某个 \(\sum_i a_i X_i\) 从 \(C_s\) 延拓且有一项 \(p^k\nmid a_i\)。这里所用的三边分解、标记和 \(D\) 的存续均取自第二情形整数起点。

<a id="the-two-marked-ideals-in-a-base-field-ray-class-group"></a>

### 9.39 底域射线类群中的两份原有向理想

保持第二情形秩六 A 型单侧差分支、双无根及非零侧边主化线的假设，取 (165) 的 \(g=0\)。在 \(K=\mathbf Q(\zeta)\) 中取模 \(\mathfrak m=(1-\zeta)^2(a)\)。记 \(X,Y\) 为 \(\mathfrak J_R=I_c/\bar I_c,\ \mathfrak J_{R_b}=I_a/\bar I_a\) 在 \(\mathrm{Cl}_{\mathfrak m}(K)\{p\}\) 中的类，均先取 \(p\) 主投影。这两个理想保留 (121) 的全部原重数，其支撑都与模互素。映入普通类群时二者同为 \(D\ne0\)。这里 \(|a|>1\)，因为非零侧类 \(D_b\) 的理想 \(I_b\) 支撑在 \(R_a\mid |a|\) 上。

**命题【本稿推导】。** 在这个固定底域的射线类群中，
\[
 \langle X,Y\rangle=\langle X-Y\rangle\oplus\langle 2X-Y\rangle
       \simeq \mathbf Z/p^2\oplus\mathbf Z/p,\qquad pY=2pX\ne0.       \tag{172}
\]
第一项映入普通类群为零，第二项的生成元映到 \(D\)。

**证明。** \(\mathfrak J_R^p=(Q),\ \mathfrak J_{R_b}^p=(O_a)\)，其中
\(Q=-(a+b\zeta)/(b+a\zeta)\)，\(O_a=(a+c\zeta)/(a+c\zeta^{-1})\)。在整个 \((a)\) 模下，二者分别同余于 \(-\zeta,\zeta^2\)。野处二者都同余于 \(1\bmod(1-\zeta)^2\)。对 \(Q\)，分子分母相减得到 \(Q-1=-(a+b)(1+\zeta)/(b+a\zeta)\)，分母野赋值为一且 \(p\mid a+b\)；对 \(O_a\)，使用 \(p\mid c,\ p\nmid a\)。因而在射线核的 \(p\) 主部，\(pX\) 由剩余对 \((1,\zeta)\) 给出，\(pY\) 由其平方给出，符号的阶至多为二。此剩余对的阶恰为 \(p\)。若它来自全局单位 \(u\)，则 \(u/\bar u\) 为根单位且野处同余于 \(1\bmod(1-\zeta)^2\)。在 \(\mu_{2p}(K)\) 中只有 \(1\) 满足该同余，而模 \((a)\) 有 \(u/\bar u\equiv\zeta^2\ne1\)。于是 \(p(X-Y)=-pX\) 的阶为 \(p\)，而 \(p(2X-Y)=0\)。后一生成元的普通像是 \(D\)，故阶恰为 \(p\)，且与前一循环群交为零。两个生成元到 \(X,Y\) 的整系数变换可逆，得 (172)。

若 \(|s_b|>1\)，其中 \(a+c=s_b^p\)，进一步把 \((s_b)\) 乘入射线模。它与 \((a)\) 及两份有向理想均互素，因为 \(q\mid s_b\) 给 \(a=-c\bmod q\) 且 \(q\nmid R_b\)。模 \((s_b)\) 有 \(Q\equiv-\zeta^{-1},\ O_a\equiv-\zeta\)。设 \((a),(s_b)\) 分量按此顺序排列，并固定野分量为一。由同一单位论证，两个分量独立的 \(\mu_p\) 注入射线核。于是 \(pX,pY\) 分别由指数列 \((1,-1),(2,1)\) 给出，行列式为 \(3\)。故此时 \(\langle X,Y\rangle\simeq(\mathbf Z/p^2)^2\)，其中所有 \(p\) 挠元均映入普通类群为零。

两种模下，\(pX,pY\) 都在驯权一，因为驯伽罗瓦群按圆分特征作用在上述剩余对的单位根上。因此投到 (118) 的奇权 \(\rho\ne1\) 后，两份原有向类已被 \(p\) 消去。式 (172) 给出同一整数点的精确射线约束；要从这里作 (96) 的严格首步，仍须把这些带标记理想的限制联结到 \(\nu\) 权侧边主化线或指定实范数比的开根。

<a id="reflected-divisibility-and-the-original-support"></a>

### 9.40 反射奇权中的可除性与三条原边的支撑

置 \(K=\mathbf Q(\zeta_p),\ F=K^+,\ C_2=\mathbf Q(\mu_{p^2}),\ F_1=C_2^+\)，以 \(\mathfrak l\) 表示 \(K\) 的野素。保留 A 型的反射权 \(\nu=1-\rho\)，其中 \(\rho\) 为异于一的奇权。写 \(G_\rho=\mathrm{Cl}(K)\{p\}_\rho,\ A_\nu^+=\mathrm{Cl}(F)\{p\}_\nu\)，二者的 \(p\) 秩分别为三和二。通过二次延拓识别实部。对 \(m=1,2\)，令 \(V_m\) 为 \(K^\times/K^{\times p^m}\) 中各有限赋值均为 \(p^m\) 的倍数的 \(\rho\) 权子群，\(U_m\) 为其中在 \(K_{\mathfrak l}\) 可开 \(p^m\) 次根的子群。除子除以 \(p^m\) 后取普通类，记为 \(\delta_m\)。普通 Kummer 对偶使 \(U_1\) 与 \((A_\nu^+/p)^\vee\) 对应，记 \(\chi_{x_\lambda}=\lambda\)。

**提升与主化。** 令 \(j:A_\nu^+\to\mathrm{Cl}(F_1)\{p\}_\nu\) 为延拓，则
\[
 \operatorname{im}(U_2\to U_1)=\{x\in U_1:\delta_1(x)\in pG_\rho\},
 \qquad \delta_1(x_\lambda)\in pG_\rho\ \Longrightarrow\
 \lambda(\ker j)=0.                                                   \tag{173}
\]
事实上，普通根理想正合列给 \(\delta_m:V_m\simeq G_\rho[p^m]\)：单位的奇部模幂只来自根单位，权为一。模 \(p\) 约化对应于右侧乘 \(p\)。当地同权幂类群 \(W_m=(K_{\mathfrak l}^\times/K_{\mathfrak l}^{\times p^m})_\rho\simeq\mathbf Z/p^m\)：赋值为权零，根单位的 \(p\) 部为权一，而当地对数在该权给出秩一自由格。普通野素为主，在普通不分歧阿贝尔扩张中分裂，故 \(\dim U_1=2\)；\(\dim V_1=3\) 使 \(V_1\to W_1\) 满射。对任一可提升到 \(V_2\) 的 \(x\in U_1\)，其提升的当地像落在 \(pW_2\)，可乘以某个 \(V_1\) 元的 \(p\) 次幂将其消去而不改约化。这就证明第一式。[当地对数格与普通类群，§1](FERMAT_FIRST_CASE_ORDINARY_CLASS_TOWERS_AT_SHALLOW_DEPTH.md)

取非零 \(x_\lambda\) 的这种提升 \(x'\in K^\times\)，选 \(y^{p^2}=x'\)。因 \(K(\sqrt[p]{x'})/K\) 普通不分歧而 \(C_2/K\) 在野素全分歧，\(x'\) 在 \(C_2\) 仍不是 \(p\) 次幂。故 \(C_2(y)/C_2\) 为 \(p^2\) 次循环扩张；在野素分裂，其余处因原赋值被 \(p^2\) 整除而不分歧。取 \(\eta^p=\zeta_p\)，令 \(r(y)=\eta y\)，令 \(t\) 固定 \(y\) 并将 \(\eta\) 送到 \(\eta^{1+p}\)；多项式在 \(C_2\) 仍不可约，故此提升存在且阶为 \(p\)。有 \(trt^{-1}=r^{1+p}\)。到 \(\langle r\rangle\) 的群转移将 \(r^i t^j\) 送到 \(r^{pi}\)：\(j=0\) 时乘遍共轭，\(j\ne0\) 时取 \(p\) 次幂，两种指数和模 \(p^2\) 均给 \(pi\)。在 \(K(\sqrt[p]{x'})\) 的读数恰为 \(i\bmod p\)。理想延拓与 Artin 转移相容，因此升到 \(C_2\) 的底层类上读数为 \(p\lambda\)（值在 \(\mathbf Z/p^2\)）。可取避开野素的理想代表所有普通类。凡在 \(F_1\) 主化的实类在 \(C_2\) 也主化，得第二式。

**原支撑。** 回到秩六第二情形 A 型单侧差的双失败分支，假定 \(jD_b=0\) 且 \(D_b\bmod p\ne0\)。取 \(z=e_\nu[\alpha_1(b)]\)，令 \(E=\delta_1(U_1)\subset G_\rho[p]\)。记 \(M_\rho\) 为所有 \(\mathfrak q\mid abc(b-c)D_*\) 的 \(e_\rho[\mathfrak q]_{\{p\}}\) 在完整 \(G_\rho\) 中生成的子群，其中 \(D_*\) 如 (92)。它包括 \(R\mid c,\ R_b\mid b\) 和 \(R_a\) 的全部原标记。以 \(D\) 表示 (118) 两条实际有向根理想的共同非零类。任选 \(\lambda_0(D_b)=1\)。则
\[
 \chi_z(\delta_1 x_\lambda)=\lambda(D_b),\qquad
 G_\rho=\langle\delta_1x_{\lambda_0}\rangle\oplus\ker\chi_z,\qquad
 E\cap(M_\rho+pG_\rho)=\mathbf F_pD .                                \tag{174}
\]
第一式由 (115)、(127) 及 \(\delta_1(z)=D_b\) 得到，这里对偶权 \(z\) 也用同一根理想记法。被检出的类 \(\delta_1x_{\lambda_0}\) 阶为 \(p\)，从而给出直和。由 (87)，\(\chi_z\) 在 \(cR_aR_b\) 的全部上素消失；对其余 \(q\mid b\)，各 \(\alpha_i(b)\equiv\zeta_p^i\)，其非平凡偶权投影也消去这个权一剩余项。若 \(q\mid a\) 且 \(q\nmid R_a\)，则 \(q\mid s_a,\ b+c=s_a^p,\ b\equiv-c\bmod q\)。在当地去掉分母 \(s_a^p\) 后，所有分子约化为 \(-c(1-\zeta_p^i)\)，故 \(z\) 的当地像等于 \(e_\nu[1-\zeta_p]\) 的当地像。后者在全域已为零。为证，取 \(j^\nu\ne1\bmod p\)，则 \((j^\nu-1)e_\nu[1-\zeta_p]\) 由实圆分单位 \(\zeta_p^{(1-j)/2}(1-\zeta_p^j)/(1-\zeta_p)\) 的同权投影表示（半指数按模 \(p\) 取）。由逐字符 Gras 指数定理，该权圆分单位格在秩一实单位格中的指数的 \(p\) 部为 \(|A_\nu^+|>1\)，故这些单位在该权模 \(p\) 次幂均为零。在 \(q\mid b-c\) 处，同样先去掉全域幂分母，分子约化为 \(c(1+\zeta_p^i)\)。因 \(1+\zeta_p=(1-\zeta_p^2)/(1-\zeta_p)\)，同一偶权投影为零；在剩余特征二这些分子也都是单位。最后由 (92)，\(D_*\) 的每颗上素上各侧因子均有根。这就证明 \(M_\rho+pG_\rho\subseteq\ker\chi_z\)。特别地，(159) 三阶范数各行所用素的**奇权**投影都在这个核中，而该式自身读取的是偶权。 [Greither，推论 4.15](https://www.numdam.org/item/10.5802/aif.1299.pdf#page=49)

在平面 \(E\) 上，\(\chi_z\) 的核对应消去 \(D_b\) 的唯一字符线，即 (131) 的 \(\mathbf F_p\ell\)。由 (118)，其像为 \(\mathbf F_pD\)，且 \(R\)、\(R_b\) 各自带原重数的有向和都代表 \(D\)，故 \(D\in M_\rho\)。这证明交集等式。

令 \(t_\rho=\dim_{\mathbf F_p}(G_\rho[p]\cap pG_\rho)\)，即阶至少为 \(p^2\) 的循环直因子数。由 (174) 得
\[
 t_\rho\le2,\qquad \operatorname{rank}_p M_\rho\le2,\qquad
 t_\rho=2\ \Longrightarrow\ D\in pG_\rho,\quad M_\rho[p]\subseteq pG_\rho .
                                                                         \tag{175}
\]
确实，直和中的核的 \(p\) 秩为二，且包含 \(M_\rho\) 和 \(pG_\rho\)。若 \(t_\rho=2\)，则 \(G_\rho[p]\cap pG_\rho=(\ker\chi_z)[p]\)，故包含 \(M_\rho[p]\)。凡违反 (174) 或 (175) 的实际原支撑，都由 (96) 给出严格首步；允许等式成立的情形仍需新的整数点约束。(173) 是类群定理，适用于满足所列秩与权条件的底域；(174)–(175) 的原边应用使用第二情形的整数起点。

<a id="first-ramification-of-the-even-side-radical"></a>

**侧边偶根式的首次分歧【本稿推导】。** 保持上述第二情形秩六 A 型单侧差分支及双无根假设，允许非零主化类 \(D_b\) 在模 \(p\) 下不可见。令 \(h=g_v=\min_{q\mid R_a}v_p(m_q)\)，其中 \(m_q=v_q(R_a)\)，并置 \(n=h+2,\ C_n=\mathbf Q(\mu_{p^n})\)。由 (132)，\(p^hY_b=D_b\ne0\)，所以秩二群 \(A_\nu^+=\mathrm{Cl}(F)\{p\}_\nu\) 含 \(p^{h+1}\) 阶元，且 \(n\le v_p(|A_\nu^+|)\)。在 \(K^\times/K^{\times p^n}\) 中取 \(Z=e_\nu[b+c\zeta]\)，以同一字母记其一个代表，令 \(L_j=C_n(\sqrt[p^j]{Z})\)。则
\[
 [L_n:C_n]=p^n,\qquad L_{n-1}/C_n\ \text{处处不分歧},\qquad
 e_{\mathfrak Q}(L_n/C_n)=
 \begin{cases}
 p &\mathfrak Q\mid q,\ q\mid R_a,\ v_p(m_q)=h,\\
 1 &\text{其余各有限素}.
 \end{cases}                                                        \tag{176}
\]
这些扩张均为循环扩张。\(bc(b-c)s_a\) 的每颗非野素在 \(L_n/C_n\) 都完全分裂，包括 (159) 全部驯相位素。

事实上，\(E_z=K(\sqrt[p]{Z})\) 普通不分歧，且 \(\delta(Z\bmod p)=D_b\ne0\)。圆分塔在野处全分歧，所以 \(E_z\cap C_n=K\)，得满次数。野处可先以 \(b\) 约化为 \(1+c\zeta/b\)，因为 \(\nu\) 非平凡。由 (166)，\(H=v_p(c)\ge h+3=n+1\)，故其对数除以 \(p^n\) 后仍在当地指数函数的收敛域。在 \(q\mid c,b,b-c,s_a\) 的非野素处，所有共轭分子依次约化为 \(b,c\zeta^i,b(1+\zeta^i),b(1-\zeta^i)\)，均为单位。非平凡偶权消去有理因子和单位根；\(e_\nu[1-\zeta]\) 属于圆单位的 \(\nu\) 分量，而 \(1+\zeta^i=(1-\zeta^{2i})/(1-\zeta^i)\)。圆单位的分特征指数为 \(|A_\nu^+|\)，全体实单位的该分量是秩一的 \(\mathbf Z_p\) 格，故这些投影都是模 \(p^n\) 的零类。Hensel 引理已在底域完备化给出 \(p^n\) 次根。其余非野处用 \((b+c\zeta)=I_b^p\)。每个 \(q\mid R_a\) 在 \(K\) 完全分裂，且 \(I_b\) 在唯一原标记的重数为 \(m_q\)。投影到 \(\nu\) 后，每颗共轭素的赋值模 \(p^n\) 为 \(p\,m_q\omega(i)^{-\nu}/(p-1)\)，其中 \(i\) 标记该共轭；\(C_n/K\) 在此不分歧。驯 Kummer 分歧指数由该赋值在 \(\mathbf Z/p^n\) 中的阶给出，遂得 (176)。[Greither，推论 4.15](https://www.numdam.org/item/10.5802/aif.1299.pdf#page=49)

在底域，若 \(H_K\) 为普通希尔伯特类域，则 \(L_n\cap H_K=E_z\)。事实上 \(L_n/K\) 的群是 \(C_{p^n}\rtimes\mathrm{Gal}(C_n/K)\)，其中补群可固定选定的根，按圆分特征作用。其换位子群为 \(pC_{p^n}\)，故最大阿贝尔子域为 \(C_nE_z\)，而该域的野惯性群正是 \(\mathrm{Gal}(C_nE_z/E_z)\)。由 (118)，\(D\) 在 \(R,R_b\) 两侧各有一份带原重数的代表，二者都由上述完全分裂素组成。因此 \(\chi_z(D)=0\)，每个对 \(D\) 取非零值的底域普通循环字符的类域均不包含于 \(L_n\)。式 (176) 定位了第三边的首次分歧，指定实范数比的开根仍属未决。

<a id="the-norm-of-the-other-two-edges"></a>

**另外两条边在同一循环域中的全局范数。** 取 (176) 的 \(L_n/C_n\)，固定 \(\eta^p=\zeta,\ \eta\in\mu_{p^2}\)，记 \(\mathcal S=\{q\mid R_a:v_p(v_q(R_a))=h\}\)。设 \(N=N_{L_n/C_n}\)。对原域元素 \(w^p=Q/O_a\)，有
\[
 -\eta w\in N(L_n^\times),\qquad
 w\in N(L_n^\times)\ \Longleftrightarrow\
 n\ge3\ \text{或}\ q\equiv1\bmod p^3\ \text{对每个 }q\in\mathcal S .       \tag{177}
\]
这是在同一个整数点上比较三个原根理想。\(w\) 的零极点仅在 \(R,R_b\) 的有向标记上，那里完全分裂。其余不分歧处单位都是范数，野处由 (176) 分裂。因此只需看每个 \(q\in\mathcal S\)。这时 \(q\mid a,\ q\nmid b c\)，由 \(Q=-(a+b\zeta)/(b+a\zeta)\) 和 \(O_a=(a+c\zeta)/(a+c\zeta^{-1})\)，在每颗上素都有 \((-w)^p\equiv\zeta^{-1}\)。故 \(-w\) 的剩余阶恰为 \(p^2\)，而 \(-\eta w\) 的剩余阶整除 \(p\)。

此处驯分歧指数为 \(p\)。单位为当地范数当且仅当它的剩余是 \(p\) 次幂，因为有限剩余域的范数满射，取单位范数后在剩余域再取分歧指数次幂，且主单位均为范数。最后一点也可由扩张次数为 \(p\) 幂而剩余特征异于 \(p\) 得到：每个底层主单位已有当地扩张次数次根。设 \(f\) 是 \(q\) 在 \(C_n/\mathbf Q\) 的剩余次数。因 \(q\equiv1\bmod p^2\)，有 \(v_p(q^f-1)=\max(n,v_p(q-1))\)。于是在剩余域中，\(-\eta w\) 总有 \(p\) 次根，而 \(-w\) 有根恰需此最大值至少为三。符号 \(-1\) 本身是范数。循环扩张的 Hasse 范数定理给出 (177)。[Hasse 范数定理](https://doi.org/10.1112/blms.12978)

对每个 \(i\in\mathbf F_p^\times\) 重做同一论证，\(-\eta^i\sigma_i w\) 也是 \(L_n/C_n\) 的全局范数。因为 \(Z\) 为纯 \(\nu\) 权，域和范数群在驯群作用下稳定。在范数商里，\(\sigma_i w\) 的像就是 \(\eta^{-i}\) 的像，且 \(\eta^p=\zeta\) 是范数：在分歧素的剩余域已有 \(\mu_{p^2}\)，其余素处按 (177) 检验。故整个共轭轨道的像至多是一条权一的阶 \(p\) 线。特别是所需的奇权 \(\rho\ne1\) 投影总是范数。这里精确给出了这项范数检验读不到共同类 \(D\) 的原因。

还可以固定在原域上表述。令 \(Z_2=e_\nu[b+c\zeta]\bmod K^{\times p^2},\ P=C_2(\sqrt[p^2]{Z_2})\)。无论 \(h\) 取何值，均有
\[
                      -\zeta Q/O_a\in N_{P/K}(P^\times).
\]
若 \(h=0\)，取 (177) 的范数再对 \(C_2/K\) 取范数。若 \(h\ge1\)，在 \(C_2\) 上用 (176) 的同一局部证明，此时原赋值已被 \(p^2\) 整除，野处有根，\(P/C_2\) 处处不分歧，在 \(RR_b\) 上完全分裂；故 \(-\eta w\) 仍是范数。两种情况下均有 \(N_{C_2/K}(-\eta w)=-\zeta w^p\)。在 (157) 中检测到非范数的扩张由另一个字符或相位生成；(176) 已确定 \(P\) 与普通类域相交的限制。要把这个原域范数用于 (96) 的严格首步，还须把它同指定的实范数比或该字符的范数群联系起来。

<a id="relative-class-quotient-after-inverting-the-label-primes"></a>

**不可见分支在首层的检验。** 设 \(h\ge1\)，此时 \(D_b=p^hY_b\) 模 \(p\) 不可见。给 \(K\) 及其圆分层标记 \(bc(b-c)s_a\) 的全部上素，记这些素可逆后的普通 \(p\) 类群为 \(A_S(-)\)，即普通 \(p\) 类群除以标记素类所生成的子群。对 \(2\le m\le h+1\)，在驯权 \(\rho\) 有满射
\[
 \ker\bigl(N_{C_m/K}:A_S(C_m)_\rho\longrightarrow A_S(K)_\rho\bigr)
             \ \twoheadrightarrow\ \mathbf Z/p^{m-1}\mathbf Z .       \tag{178}
\]
特别是在首层 \(C_2\) 就需要一个非零的相对类群，即使先使两条原边及三阶范数的全部标签素可逆也是如此。

为证，在 \(C_m\) 上直接加入同一 \(Z\) 的 \(p^m\) 次根，记所得域为 \(B_m\)。按 (176) 的局部证明和 \(m\le h+1\)，它处处不分歧、在所有标记素完全分裂，且在 \(C_m\) 上循环、次数为 \(p^m\)。令 \(H_S/K\) 为与 \(A_S(K)\) 对应的类域。与 (176) 末段相同，\(B_m/K\) 的最大阿贝尔子域为 \(C_m E_z\)。由于 \(E_z\subset H_S\)，而 \(C_mH_S/K\) 阿贝尔，有 \(B_m\cap C_mH_S=C_m E_z\)。\(C_mH_S/C_m\) 亦处处不分歧且在标记素分裂。按 Artin 互反，限制到 \(C_mH_S\) 对应下行理想范数，因为 \(H_S\cap C_m=K\)。限制到 \(B_m\) 使这个范数的核满射到 \(\operatorname{Gal}(B_m/C_mE_z)\)。在 Kummer 配对中，\(Z\) 有权 \(\nu\)，根单位有权一，所以该循环商有驯权 \(1-\nu=\rho\)。投影到此权即得 (178)。因此，若首层的这个局部化范数核为零，原点的两个严格首步失败就迫使 \(h=0\)。

<a id="ordinary-cyclic-lift-of-the-rooted-side"></a>

### 9.41 带根侧边的底域循环提升与另外两边的 Frobenius

保持 (118)、(174) 的秩六第二情形 A 型单侧差与双失败假设，允许非零首层主化类 \(D_b\) 在模 \(p\) 下不可见。置 \(C=C_2=K(\eta),\ \eta^p=\zeta,\ \tau\eta=\eta\zeta,\ h=g_{R_a}\)。取整数群环元 \(E\)，它在模 \(p^2\) 下是非平凡偶权 \(\nu\) 的幂等元，由 \(C\) 的驯补群作用。可取共轭对的系数相等、增广严格为零。取 \(v^p=O_b\) 的根单位相位使 \(v\) 在野处靠近一。由 (124)，令
\[
 x=(v+\eta)/(1+\eta),\quad Y=x^{-E},\quad Z=N_{C/K}Y=(b+c\zeta)^E,
 \quad J=E I_b,\quad \operatorname{div}Y=jJ-pT,\quad\operatorname{div}Z=pJ.
\]
除子用加法；\(T\) 取自 (124) 的实理想。\([J]=D_b\)，且 \(Z\bmod K^{\times p}\) 为 \(z=e_\nu[\alpha_1(b)]\)。记 \(N_G=\sum_{k=0}^{p-1}\tau^k,\ \Theta=-\sum_{k=0}^{p-1}k\tau^k,\ A=Z(Y^\Theta)^p\)。在 \(K\) 上存在局部在野素分裂的循环 \(p^2\) 次字符 \(\Psi_0\)，模 \(p\) 化为 \(\chi_z\)，并满足
\[
 \left|\Psi_0(I_{\mathfrak q})\right|=
 \begin{cases}p&q\mid R_a,\ p\nmid v_q(R_a),\\1&\text{其余有限素}.\end{cases}
 \qquad(h\ge1\Longrightarrow\Psi_0\text{ 为普通不分歧字符}).       \tag{179}
\]
其中 \(I_{\mathfrak q}\) 表示 \(\mathfrak q\mid q\) 的惯性群。在 \(C\) 上 \(\Psi_0\) 为 \(A\) 的 \(p^2\) 次 Kummer 字符，按 \(\eta\) 取指数，故它的模 \(p\) 与按 \(\zeta\) 的原约定相容。

事实上，\(E_z/K\) 普通不分歧且非平凡，故与 \(C\) 不交。由 \((\tau-1)\Theta=N_G-p\)，有 \(\tau A/A^{1+p}\in C^{\times p^2}\)。于是 \(C(\sqrt[p^2]A)/C\) 循环且次数为 \(p^2\)；\(\tau\) 对根式线与根单位均乘 \(1+p\)，从而在其 Kummer 伽罗瓦群上作用平凡。整个扩张在 \(K\) 上阿贝尔。在野处 \(H=v_p(c)\ge3\)，可取 \(v=\exp(p^{-1}\log O_b)\) 的当地值。以 \(v_p(p)=1\) 归一，有 \(v_p(v-1)\ge H-1\)，而 \(1+\eta\) 为单位。故 \(Y\) 在 \(C\) 野处可开 \(p\) 次根，且 \(Z=(1+c\zeta/b)^E\) 在 \(K\) 野处可开 \(p^2\) 次根。因此扩张在 \(C\) 野处完全分裂。其在 \(K\) 野素处的惯性映射同构到 \(\mathrm{Gal}(C/K)\)，惯性固定域给出所述底域循环提升。因 \(A\) 为纯 \(\nu\) 权，这个字符有驯权 \(\rho=1-\nu\)。又因 \(\Theta\) 的增广被 \(p\) 整除，\(\operatorname{div}A\equiv p jJ\bmod p^2\)。在每颗 \(q\mid R_a\) 的平移标记处，\(J\) 系数是 \(v_q(R_a)\) 乘以模 \(p\) 单位；其余素系数为零。驯 Kummer 惯性给 (179)。

**不可见侧类的精确检验。** 若 \(D_b\in pA_\nu^+\)，选 \(f\in K^\times/K^{\times p}\) 的 \(\nu\) 权类，使 \(\operatorname{div} f\equiv-J\bmod p\)。定义 \(\Omega=\operatorname{loc}_{\mathfrak l}f\)，其中 \(\mathfrak l\) 是野素。它与选择无关：两个选择的差有可被 \(p\) 整除的除子。该权上这种根式构成三维空间，分别来自实单位的一维和普通类群的二维。由普通 Kummer 对偶，反射奇权的三维类群模 \(p\) 已给出三维野处分裂的根式，故整个空间都在野处有根。于是
\[
 \Omega=0
 \ \Longleftrightarrow\ z\text{ 可提升为野处分裂、除子可被 }p^2\text{ 整除的 }\mu_{p^2}\text{ 根式}
 \ \Longleftrightarrow\ \chi_z\in p\,\operatorname{Hom}(G_\rho,\mathbf Q_p/\mathbf Z_p).
                                                                        \tag{180}
\]
第一等价用 \(Z f^p\)；原 \(Z\) 的野处 \(p^2\) 次根已经给出。对第二等价，任意到底域的常系数 \(p^2\) 次字符提升与 \(\Psi_0\) 相差 \(p\chi_f\)，其差由 \(K\) 的模 \(p\) Kummer 类给出，并可投到所需权。在驯素处两者惯性抵消恰需 \(\operatorname{div} f\equiv-J\bmod p\)：在不分歧底变换 \(C/K\) 后，合成字符对应 \(A f^p\)，其赋值模 \(p^2\) 为 \(p\,j(J+\operatorname{div}f)\)。野处要求 \(f\) 当地有根，因为 \(\Psi_0\) 在那里分裂，且野素在普通类群中是主理想。反之这两项条件给普通循环提升。特别地，\(h\ge1\) 时可取 \(f=1\)。

若 \(\Omega\ne0\)，(180) 表明 \(\chi_z\) 检测到 \(G_\rho[p]\) 的某个元素，故其核是秩二直因子。(115)、(127) 及 \(D_b\bmod p=0\) 则表明整个反射平面 \(E_{\rm ref}=\delta(U_1)\) 落在该核中。因此 \((\ker\chi_z)[p]=E_{\rm ref}\)。由 (174) 证明中的逐素消失性，\(abc(b-c)D_*\) 的奇权标记子群的所有阶 \(p\) 元都必须属于这个平面；此处没有采用可见线的假设。

**固定的圆分单位字符及原重数。** 置 \(B_+=\prod_{k=0}^{p-1}(1+\eta\zeta^k)^k\)。则 \(e_\nu[B_+]\bmod C^{\times p}\) 从 \(K\) 中唯一的权 \(\nu\) 类 \(\kappa\) 延拓。因为 \((\tau-1)e_\nu[B_+]=-e_\nu[1+\zeta]=0\) 由 (174) 的圆分单位指数公式得到，且限制的核与不变量的下降障碍分别来自 \(H^1(\mathrm{Gal}(C/K),\mu_p)\)、\(H^2(\mathrm{Gal}(C/K),\mu_p)\)，两者仅有权一。由于 \(B_+\) 为单位且 \(C/K\) 在驯处不分歧，\(\kappa\) 的驯处赋值均为 \(p\) 的倍数；野素的赋值只有权零。前段的三维相等给出 \(\kappa\) 普通不分歧，容许 \(\kappa=0\)。(80)–(82) 所用非阿贝尔域取的是下层圆分单位权分量非零的其他权。对这里的字符，在各相应素处取算术 Frobenius，有
\[
 \Psi_0(\mathfrak q)=0\quad(\mathfrak q\mid R),\qquad
 \Psi_0(\mathfrak q)=-2p\,\chi_\kappa(\mathfrak q)\quad(\mathfrak q\mid R_b),
 \qquad\chi_\kappa(D)=0.                                               \tag{181}
\]

每颗这些素都在 \(C/K\) 分裂，且 \(Z\) 已在当地开 \(p^2\) 次根，由 (176) 的底域局部证明可知。对任一驯提升写 \(u=\sigma_i\eta,\ l=u^p,\ v_i=\sigma_i v\)。若 \(q\mid R\)，则剩余 \(v_i=l^d\)，适当 \(d\in\mathbf F_p\)。计算 \(x^\Theta\) 的第 \(i\) 个共轭，即按 \(-k\) 对 \((v_i+ul^k)/(1+ul^k)\) 作乘积，平移下标 \(k-d\)，模 \(p\) 次幂得到 \((1+l)^{-d}\)。若 \(q\mid R_b\)，则 \(v_i=u^2l^d\)。分子写成 \(ul^k(1+ul^{d-k})\)，代换 \(d-k\) 得 \((\sigma_i B_+)^2(1+l)^{-d}\)，相差一个当地 \(p\) 次幂：\(\sum k\) 被 \(p\) 整除、\(\sum k^2=0\bmod p\)，留下的根单位属于 \(\mu_p\)，在该剩余域有 \(p\) 次根。两处的 \(1+l\) 均有 \(p\) 次根，因为 (87) 及其后面的圆分单位读数使 \(1-\zeta^{2i}\) 与 \(1-\zeta^i\) 的当地模幂类相等。所有分母均为单位，因 \(ul^k\) 阶为 \(p^2\)。取 \(Y=x^{-E}\) 即得 (181) 的两个逐素公式。

最后 \(\operatorname{div}w=\mathcal J_R-\mathcal J_{R_b}\)，两份有向除子分别代表 \(D\)。即使 \(\Psi_0\) 有驯分歧，\(\Psi_0(\operatorname{div}w)=0\) 仍成立。按其驯权只须计算 \(e_\rho w\)；在每颗可能分歧的 \(q\mid R_a\)，(177) 给 \((-\sigma_i w)^p\equiv\zeta^{-i}\)。由于 \(\rho\ne1\)，投影到 \(\rho\) 后剩余在去掉符号后属于 \(\mu_p\)，是当地 \(p\) 次幂。当地单位惯性阶至多为 \(p\)，故该读数为零。野处分裂，其余各处用全局互反即得所述主除子消失。再使用 (181) 两个逐素式及两边的原重数，便有 \(\chi_\kappa(D)=0\)。

对于这里的非零首层主化核，后面的[首层圆分单位导数定理](#first-layer-circular-derivative-vanishes)进一步给出 \(\kappa=0\)。因此 (181) 在两组原支撑上都给出逐素零值。

同一提升在 \(d=b-c\) 的全部上素也分裂。由 (166)，每颗这样的 \(K\) 素在 \(C\) 分裂。此处 \(v_i\equiv ul^j\)，并且全部分子的乘积
\[
 \prod_{k=0}^{p-1}(v_i+ul^k)=O_{b,i}+l=(b+c)(1+l)/(b+cl^{-1})
\]
为当地 \(p\) 次幂。事实上 \(b+c=s_a^p\)，其余单位因子约化为 \(l/b\)。若 \(q\ne2\)，费马等式给 \(2=-(a/b)^p\bmod q\)，且 \(2b=s_a^p\bmod q\)，故 \(b\) 是当地幂。若 \(q=2\)，奇有理数 \(b\) 约化为一。两种情况下 \(l\) 都有 \(p\) 次根。于是将指数 \(-k\) 改为 \(-(k-j)\) 不影响模幂类。下标 \(k=j\) 的因子指数变为零，这使计算也在剩余特征二成立。其余分子按原重标得到 \(\prod_{r=1}^{p-1}(1+l^r)^{-r}\)，相差一个当地幂；常数 \(ul^j\) 的指数被 \(p\) 整除且 \(\mu_p\) 有根。基域乘积 \(\prod_{r=1}^{p-1}(1+\zeta^r)^r\) 模 \(p\) 次幂为权 \(-1\)（置换下标），所以其 \(\nu\) 投影为零。分母贡献 \(\kappa=0\)，\(Z\) 的当地 \(p^2\) 次根见 (176)。这就给出 \(d\) 上的分裂。

还有部分线性因子。记 \(\theta=e_{1+\rho}[1-\zeta]\) 为 (89) 的圆分单位类。若 \(q\mid s_as_b\) 且 \(q\) 的 \(K\) 上素在 \(K(\sqrt[p]{\theta})\) 中分裂，则每个 \(1-\zeta^i\) 在这些上素处都有 \(p\) 次根。由 (87)–(89) 的线性素读数表，其模幂读数是某个实际偶侧根式轨道的读数；它只可能有 \(\nu,1+\rho\) 两权，前者已由 Gras 消去，后者由分裂消去。由 (166) 这里仍在 \(C/K\) 分裂。对 \(q\mid s_b\) 沿用 \(R_b\) 的计算即可。对 \(q\mid s_a\)，有 \(v_i\equiv-ul^j\)，且 \(b\equiv-c\equiv-s_b^p\bmod q\)。上式全部分子的乘积仍是当地幂，因为单位商的剩余为 \((1+l)/(b(1-l^{-1}))\)。同样删除 \(k=j\) 后，留下的底域乘积为 \(\prod_{r=1}^{p-1}(1-\zeta^r)^{-r}\)，其权 \(-1\) 也被消去。故 \(\Psi_0\) 在这些线性素均为零；(89) 保证 \(|s_a|,|s_b|\) 中至少一个的全部素符合这一条件。

令 \(S\) 为 \(RR_b(b-c)\) 的有理素因子，并加入上段中符合分裂条件的线性素。令 \(M_S\) 由 \(S\) 上全部素类的普通 \(p\) 部 \(\rho\) 投影生成，\(\mathfrak m=\mathfrak l^{p+1}\prod_{q\in S}q\mathcal O_K\)，\([J]_{\mathfrak m}\) 为 \(J\) 的射线类的 \(p\) 主部。\(J\) 与该模互素。有一个在 \(\mathrm{Cl}(K)\) 上提升 \(\chi_z\) 且在 \(S\) 全部上素分裂的 \(p^2\) 次循环字符，当且仅当
\[
                 e_\nu[J]_{\mathfrak m}\in p\,\mathrm{Cl}_{\mathfrak m}(K)\{p\}_\nu .
\]
事实上改取 \(\Psi_0+p\chi_f\) 时，(180) 的条件还需 \(f\) 在 \(S\) 的每颗上素为当地 \(p\) 次幂。由弱逼近可乘一个全域 \(p\) 次幂，使 \(f\) 在这些素及野素同时为单位且模 \(\mathfrak m\) 为一；反向由 Hensel 及 \(1+\mathfrak l^{p+1}\subset K_{\mathfrak l}^{\times p}\) 成立。连同除子同余，这恰是所写射线类可除性；取 \(\nu\) 投影保持全部条件。当 \(h\ge1\)，\(J\) 的系数本身均为 \(p\) 的倍数，\(\Psi_0\) 就是所需提升。于是底域群 \(G_\rho/M_S\) 必须有一个提升 \(\chi_z\) 的 \(p^2\) 阶循环商。若无此商，则这一正深度分支由 (96) 至少有一个严格首步。

<a id="first-layer-circular-derivative-vanishes"></a>

**第一实层的圆分单位导数。** 设 \(F=\mathbf Q(\mu_p)^+,\ F_1=\mathbf Q(\mu_{p^2})^+\)，\(G=\mathrm{Gal}(F_1/F)=\langle\tau\rangle,\ I=\tau-1,\ N=\sum_{k=0}^{p-1}\tau^k,\ \Theta=\sum_{k=0}^{p-1}k\tau^k\)。取秩六第二情形 A 型的非平凡偶权 \(\nu\)，假定 \(\mathrm{Cl}(F)\{p\}_\nu\) 中有非零类在 \(F_1\) 主化。令 \(M=e_\nu(\mathcal O_{F_1}^\times\otimes\mathbf Z_p)\)，\(C\subset M\) 为 Sinnott 圆分单位的同权子格，两者用加法记号。写 \(A_i=\mathrm{Cl}(F_i)\{p\}_\nu,\ F_0=F\)，并置 \(\gamma=v_p(|A_1|/|A_0|)\)。本分支的实塔逐层严格增长，故 \(\gamma\ge1\)：六方向定理迫使底层负权杯积像为零，秩六谱表 A 的实塔遂有高度一支撑，若相邻两层类群同阶，精确控制与 Nakayama 引理会使该塔的岩泽模有限。[秩六零杯积谱，第 2 节](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

\[
 \dim_{\mathbf F_p}\frac{I^j C+pM}{pM}=\max(0,p-1-\gamma-j)
 \quad(j\ge0),\qquad \Theta C\subseteq pM .                            \tag{182}
\]
特别地，\(\eta^p=\zeta_p\) 时，\(e_\nu[\Theta(1+\eta)]=0\) 于 \(\mathbf Q(\mu_{p^2})^\times/\mathbf Q(\mu_{p^2})^{\times p}\)。这里 \(1+\eta\) 乘一个根单位即为实圆分单位，取非平凡偶权消去这个根单位。限制到上层在底层 \(\nu\) 权幂类上单射，因为该扩张的 Kummer 核为由 \(\zeta_p\) 的幂类生成的权一直线。故这个导数在底层的同权原像也是零。

为证，置 \(B=M^G,\ M^0=\ker N\)。Dirichlet 单位定理给 \(M\otimes\mathbf Q_p\) 为 \(G\) 的正则表示，故 \(M^0\) 在离散赋值环 \(\mathcal O=\mathbf Z_p[G]/(N)\simeq\mathbf Z_p[\zeta_p]\) 上自由秩一，以 \(I\) 的像为均匀元。普通主化核嵌入 \(H^1(G,M)=M^0/IM\)。由于 \(IM^0\subseteq IM\) 且 \([M^0:IM^0]=p\)，非零主化迫使 \(IM=IM^0\)。于是 \(M=B\oplus M^0\)，且 \(B\) 恰是底层单位同权格的延拓。按此分解投影 \(C\) 到 \(M^0\)。Greither–Kučera 定理 8.1 给其像的指数恰为 \(|A_1|/|A_0|=p^\gamma\)。该定理的实阿贝尔基域取 \(F\)，其伽罗瓦群指数整除 \(p-1\)；所合成的另一域取导数 \(p^2\) 的 \(p\) 次循环子域，恰为定理的纯野分支，所取非平凡角色为 \(\omega^\nu\)。因此投影后的 \(\mathcal O\) 子格就是 \(I^\gamma M^0\)。[Greither–Kučera，定理 8.1](https://www.numdam.org/article/AIF_2014__64_5_2165_0.pdf#page=2)

圆分单位的范数属于底层圆分单位。在这里可直接对导数 \(p^2\) 的圆分数用 \(N(1-\eta^i)=1-\zeta_p^i\)（\(p\nmid i\)），对底层圆分数用乘 \(p\)，再取单位及 \(\nu\) 投影。底层逐权指数为 \(|A_0|\)，而 A 型有 \(\dim_{\mathbf F_p}A_0/p=2\)，故 \(NC\subseteq p^2 B\)。分解 \(M=B\oplus M^0\) 后，\(C\) 的不动分量等于 \(NC/p\)，包含在 \(pB\) 中。于是 \(I^j C\) 在 \(M/pM\) 中的像恰等于 \(I^{j+\gamma}M^0\) 的像。由 \(p\mathcal O=I^{p-1}\mathcal O\) 得 (182) 的维数公式。最后 \(I\Theta=p-N\)，在 \(\mathbf F_p[G]=\mathbf F_p[I]/(I^p)\) 中 \(N=I^{p-1}\)，故 \(\Theta\equiv-I^{p-2}\bmod I^{p-1}\)。取 \(j=p-2\) 即得 \(\Theta C\subseteq pM\)。[底层单位指数，Greither 推论 4.15](https://www.numdam.org/item/10.5802/aif.1299.pdf#page=49)

<a id="original-multiplicities-in-the-ordinary-cyclic-quotient"></a>

**只有一个高阶循环因子时的原重数。** 假设 \(h=g_{R_a}\ge1\)，记 \(M=M_R+M_{R_b}\subset G_\rho\)，其中 \(M_i\) 由 \(i\) 的全部上素的普通 \(p\) 类在权 \(\rho\) 上的投影生成。由 (179)–(182)，\(\Psi_0\) 在底域给出满射 \(G_\rho/M\to\mathbf Z/p^2\mathbf Z\)。所以 \(G_\rho\) 为初等阿贝尔群时，两个严格首步不能同时失败。若 \(G_\rho\simeq\mathbf Z/p^e\mathbf Z\oplus(\mathbf Z/p\mathbf Z)^2,\ e\ge2\)，则还要求
\[
 \max(g_R,g_{R_b})\le e-2,\qquad
 e=2\ \Longrightarrow\ D\notin pG_\rho,\quad g_R=g_{R_b}=0.       \tag{183}
\]
事实上 \(g_i=\min_{q\mid i}v_p(v_q(i))\) 给出的整系数除后类 \(A_i=[e_\rho\mathcal J_i/p^{g_i}]\) 属于 \(M_i\)，且 \(p^{g_i}A_i=D\ne0\)，故其阶为 \(p^{g_i+1}\)。若 \(g_i=e-1\)，它在唯一长循环因子上的坐标是单位。该元生成的子群的商已被 \(p\) 消去，与上述满射矛盾。若 \(e=2\) 且 \(D\in pG_\rho\)，则 \(D\) 生成整个 \(pG_\rho\)，再次与 \(D\in M\) 及满射矛盾。

若 (119) 的三条原偶根式在权 \(\nu\) 上张成三维，则 (87) 让 \(R,R_b\) 的每个标记类都在 \(pG_\rho\)。在上述只有一个长循环因子的情形，\(\Psi_0\) 在 \(pG_\rho\) 上的核正是 \(p^2G_\rho\)：任一长因子生成元必须映到阶 \(p^2\) 的元。因此每颗实际标记的奇权类均在 \(p^2G_\rho\)，给 \(D\in p^{2+\max(g_R,g_{R_b})}G_\rho\)，从而要求 \(e\ge3+\max(g_R,g_{R_b})\)。此处的额外两份 \(p\) 可除性先在每颗标记上成立，再乘回原重数。

<a id="the-six-points-at-the-original-differences"></a>

### 9.42 六个有理点在原坐标差上的约化

保持 (174) 的可见侧类和秩六 A 型第二情形假设。取普通非超椭圆商 \(f:B\to C_s\)，雅可比记作 \(J\)，\(\pi=\zeta_p-1,\ e=p-1\)。令 \(X_\sigma=[f(\sigma P)-f(\sigma E)]\)，其中 \(P=(a:b:c), E=(1:-1:0)\)。按[六方向定理 §3](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)，首字符滤过各分次的单射两端总维数均为六，故逐权都是同构。特别地，\(\chi_z\) 是这个商的真实有理提升障碍，却消去 (174) 的全部原标记。

令 \(B_{<\rho}\subset\mathbf F_p^{S_3}\) 为使 \(\sum_\sigma c_\sigma X_\sigma\bmod p\) 有有理 \(A_{\rho-1}\) 提升的系数空间。任取 \((b-c)D_*\) 上异于 \(2,p\) 的 \(K\) 素集合 \(S'\)，以 \(r(S')\) 记这些素在 \(G_\rho/p\) 的权投影所张维数。六列的约化给出
\[
 \operatorname{rank}_{\mathbf F_p}\left(B_{<\rho}\longrightarrow
 \bigoplus_{\mathfrak q\in S'}J(k_{\mathfrak q})/\pi^\rho J(k_{\mathfrak q})\right)
 \le r(S')\le2 .
\tag{184}
\]
因 \(\rho<e\)，右侧约化群被 \(p\) 消去。对相应有理提升取下一步普通字符。若此字符在 \(S'\) 为零，在每个标记均有再一层当地提升，故底点的约化皆可被 \(\pi^\rho\) 除。上式中的映射遂经字符的标记限制像分解。最后一个界用 (174)。反之，\(R_aR_b\) 的上素事实上给六个原列全零的这种读数。(87) 使各 \(1-\zeta^i\) 都有当地根，又有 \(q\equiv1\bmod p^2\)。[Greenberg 定理 4](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf#page=4) 给全部 \(J[p]\) 在此为有理挠点，而原列均约化到 \(J[\pi]\)。

系数空间可由固定辅助素确定。若 \(2\rho<e\)，早于 \(\rho\) 的所有权皆空，\(B_{<\rho}=\mathbf F_p^6\)。否则早于 \(\rho\) 的占据权为 \(e-\rho,e+1-\rho\)，维数依次一、二。按序令 \(H_j/K\) 为普通类群模 \(p\) 的权 \(j\) 类域。因 Tate 模为秩一圆分格、底部尖点有理，\(K(J[\pi^j])/K\) 的伽罗瓦群有来自 \(1+\pi^d\) 的滤过，可能驯权均为 \(1\le d<j\)。故它与 \(H_j\) 交于 \(K\)。由切博塔廖夫可取 \(\dim\operatorname{Gal}(H_j/K)\) 颗在 \(K\) 完全分裂的有理素，其选定上素固定 \(J[\pi^j]\) 且 Frobenius 在 \(H_j/K\) 构成基。只保留通过较早检验且在这些素处底点可被 \(\pi^j\) 除的系数。由于第 \(j\) 级挠点当地有理，第 \(j-1\) 级不同当地提升之差本身能再提升；故这恰等价于给定有理提升的第 \(j\) 个普通字符在基上消失。至多三颗只依赖 \(p,s\) 的辅助素即确定 \(B_{<\rho}\)。

原差素的输入可由固定代数点给出。在 \(T=K(\gamma),\ \gamma^p=2\) 中取 \((1:\zeta^i:-\gamma)\) 及其排列。对每个原差素，取两坐标使其比为 \(p\) 次单位根。以其中之一归一化后，另一个剩余坐标的负数是 \(2\) 的 \(p\) 次根，故可选 \(T\) 上素作上述点的约化。事实上，若两坐标为 \(y,z\)，第三坐标为 \(x\)，则 \(N_{T/K}(x+\gamma z)=z^p-y^p\)。在 \(2,p\) 外的每颗下素，线性因子互素，原重数全部落在唯一满足 \(\gamma=-x/z\) 的上素。这使每一对差素的选点由同一份主理想确定。重排列时保留原来列的尖点修正 \(-f(\sigma E)\)。所给矩阵的任何非零三阶子式都排除双失败。特别地，把 \((1:1:-\gamma)\) 的特殊坐标分别置于三个位置，像点均减同一有理尖点，所得三点在 \(\mathbf Z[\zeta_p]\) 上线性独立。三点均非尖点，由 [Tzermias 定理 1.1](https://intlpress.com/site/pub/files/_fulltext/journals/mrl/2007/0014/0001/MRL-2007-0014-0001-a008.pdf#page=1) 均有无限阶。由 \(2\) 处赋值可知 \(T/K\) 次数为 \(p\)，\(\gamma\mapsto\zeta_p\gamma\) 在这三点上依次按商的三个互异甲板标量作用，张量 \(\mathbf Q\) 后三者属于不同特征空间。尚须证明在实际原差素的有限商中有三个独立读数。

在整个支撑 \(b^p-c^p\) 上还有第二个可能的消去字符。置 \(z_c=e_\nu[\beta_1]\)、\(z_a=e_\nu[\alpha_1(a)]\)、\(z_b=z\)。当 \(q\mid b-c,\ q\ne2,p\) 时，\(\beta_i\) 与 \(\alpha_i(a)\) 的分子同余且为单位：若 \(a+b\zeta^i\equiv0\)，则 \((a/b)^p=-1\)，但原方程给 \((a/b)^p=-2\)。分母的非平凡偶权差只来自 \(1-\zeta^i\)，其 \(\nu\) 权为全局 \(p\) 次幂。故 \(z_c-z_a\) 在这里是当地幂。在 \(q\mid D_{bc}\) 上，(92) 消去侧因子，(94) 的证明给中央因子的当地读数 \(P_\beta(i)=-L(i)\)，其中 \(L(i)\) 是 \(1-\zeta^i\) 的读数；同一偶权消去此项。\(z_b\) 在两组都消失，见 (174)。所以将 (184) 限制到 \(b^p-c^p\) 时，上界还可取 \(3-\dim\langle z_b,z_c-z_a\rangle\)。若这两类独立，上界为一。在 \(2\rho<e\) 的情形，下面三组对角点中因此至少有两个独立的模 \(p\) 系数组合，在该对坐标的所有指定素处同时消失于约化商中。

**所有原侧差素的 Frobenius 深度。** 令 \(j_0=\min(\rho,e-\rho)\)。在每个上述普通商，对每颗异于 \(2,p\)、位于 \((a^p-c^p)(b^p-c^p)\) 上的 \(K\) 素 \(\mathfrak q\)，记 \(d_{\mathfrak q}=v_\pi(\operatorname{Fr}_s(\mathfrak q)-1)\)，其中 \(\operatorname{Fr}_s\) 是秩一圆分 Tate 模上的 Frobenius 标量。则
\[
 d_{\mathfrak q}\ge j_0,\qquad
 2\rho<e\ \Longrightarrow\ d_{\mathfrak q}\ge\rho+1 .
\tag{185}
\]
第一项只需 A 型底层谱。因早于 \(j_0\) 的权全空，原六列在 \(\mathbf Q\) 均有 \(A_{j_0-1}\) 提升。若 \(d_{\mathfrak q}<j_0\)，剩余雅可比的 \(p\) 主部是 \(\mathcal O/(\pi^{d_{\mathfrak q}})\)，故六列的约化在此主部全为零。取交换 \(c\) 与另一项同 \(p\) 次幂坐标的换位 \(\tau\)。令 \(O\) 为任一有理尖点；\([f(\sigma P)-O]\) 的剩余 \(p\) 主分量于是等于 \([f(\sigma E)-O]\) 的约化。此尖点差被所有甲板变换固定。因 \(\sigma\tau P\) 在剩余域仅是 \(\sigma P\) 的甲板平移，转置后的点应有同一分量。另一方面，\(\tau\) 移动 \(E=(1:-1:0)\) 的零坐标，要求两个不同分歧尖点之差在 \(p\) 主部化为零。该差的阶为 \(p\)，在良约化处保持其阶，矛盾。交换 \(a,b\) 时 \(E\) 的零坐标不动，此证明不适用于这对坐标。

当 \(j_0=\rho\) 时，\(d_{\mathfrak q}=\rho\) 也不可能。在 \(K(J[p])/K\) 的标量群中，该深度会给 \( (1+\pi^\rho)/(1+\pi^{\rho+1})\) 上一个非零的 \(\rho\) 权分次。该群在 \(1+\pi\) 模 \(1+\pi^e\) 中，是受 \(\Delta\) 作用的初等阿贝尔群。因此这个分次也给一个 \(\rho\) 权商。Greenberg 定理 4 将整个 \(p\) 挠点域嵌入由圆分 \(p\)-单位的 \(p\) 次根生成的域；一个 \(\rho\) 权商需要源中有权 \(1-\rho=\nu\)。该权的圆分单位模幂为零，见 (174)；圆分 \(p\)-单位的额外野赋值和根单位只有权零和一。这排除所需商。[Greenberg，定理 4](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf#page=4)

于是 \(2\rho<e\) 时，上述每颗原侧差素的剩余域均包含 \(J[\pi^{\rho+1}]\)。尖点修正项在 \(J(k_{\mathfrak q})/\pi^\rho J(k_{\mathfrak q})\) 中为零。每个 \(X_\sigma\) 已在 \(\pi^{\rho-1}J(k_{\mathfrak q})\) 中，所以对它作甲板平移不改该商中的类。因此，对 \(y,z\) 为 \(b,c\) 或 \(a,c\) 的**同一对**，在 \(y^p-z^p\) 全部此类上素的联合约化中，原六列两两相同，恰可用将特殊坐标放在三个位置的三个固定对角点作输入。对 \(b,c\) 全部这些素都在 (174) 的支撑内；对 \(a,c\) 只取 \(D_{ac}\) 的上素或另证落在该直因子中的素。对所取标记，由上面的秩二界，至少存在一个非零模 \(p\) 系数三元组，使这三个固定点的组合在该对的所有原差素处同时可被 \(\pi^\rho\) 除。这与它们在 \(T\) 上的特征零独立性相容；在实际标记上排除这一共同局部关系才会得到矛盾。

在可见侧类且 \(2\rho<e\) 时，两对坐标可联合检验。把每个局部像上的线性泛函在六列上的值记作 \(\mathbf F_p^{S_3}\) 的一行。由配对相等，\(b^p-c^p\) 的好素各行固定于右乘 \((bc)\)，\(D_{ac}\) 的好素各行固定于右乘 \((ac)\)。两个固定空间的交只有常数行，因为这两个换位生成 \(S_3\)。由 (184)，所有行合并的秩至多为二。因此一侧若给出两行独立读数，另一侧的每一行都必须为常数。

<a id="the-weighted-side-symbol-on-units-of-the-other-supports"></a>

**底域中的带重剩余符号。** 回到 (179) 的假设，允许非零侧类在模 \(p\) 下可见或不可见。取 \(S\) 为 \(RR_b(b-c)\) 的素因子，\(\mathcal U\) 为 \(\mathcal O_K[1/S]^\times\) 在 \(K^\times/K^{\times p}\) 中的 \(\rho\) 权像。每颗 \(q\mid R_a\) 与 \(S\) 互素。记 \(\mathfrak q_b(q)\) 为 \(I_b\) 在 \(q\) 上的原标记，\(m_q=v_q(R_a)\)。取算术 Frobenius 约定的 \(p\) 次剩余符号。双失败要求
\[
 \prod_{q\mid R_a}
       \left(\frac{u}{\mathfrak q_b(q)}\right)_p^{m_q}=1
       \quad \text{对所有 }[u]\in\mathcal U.                              \tag{186}
\]
换言之，第三边原有标记的带重 Frobenius 之积在 \(K(\sqrt[p]{\mathcal U})/K\) 中是恒等元。这个域允许在另外两边的支撑处分歧。若只有一颗 \(q\mid R_a\) 的 \(m_q\) 素于 \(p\)，则其原标记必须在整个域中完全分裂。一般地，若任一个 \(u\) 使 (186) 的左端非一，(96) 的两个首步至少有一个成立。本检验在 \(h=0\) 才可能有非零系数。

为证，以实际 \(S\)-单位代表 \(u\)，对 \(\Psi_0\) 作全局互反。野素和 \(S\) 上素已在提升域中分裂；其余不分歧素处 \(u\) 为单位，局部贡献为零。只剩 (179) 的分歧素。任一 \(q\mid R_a\) 在 \(C_2\) 完全分裂，所以可在底域完成使用构造 \(A\) 的 \(p^2\) 次 Kummer 符号。在原标记的 \(\sigma_i\) 平移处，\(v(A)\equiv p\,m_q i^{-\nu}/(p-1)\bmod p^2\)，其中右边乘 \(p\) 后只须取模 \(p\) 的系数。驯单位符号是 \((u/\sigma_i\mathfrak q_b(q))_p\) 的 \(m_q i^{-\nu}/(p-1)\) 次幂，或在相反的互反约定下统一取逆。由于 \([u]\) 有权 \(\rho\)，剩余符号的自同构等变性使其底数等于 \((u/\mathfrak q_b(q))_p^{\,i^{1-\rho}}\)。用 \(1-\rho=\nu\) 对全部 \(i\) 求积，得到 (186)。在 \(q\mid R_a\) 的每颗标记，\((-w)^p\equiv\zeta^{-1}\)，故 \(e_\rho[w]\) 在此本来就是当地幂。要用此检验排除原点，须检测另外的有向 \(S\)-单位。

**可见侧类时哪些单位还可检验。** 令 \(L_S\) 为 \(S\) 上自由除子群张量 \(\mathbf Z_p\) 的 \(\rho\) 权部分，\(M_S\subset G_\rho\) 为其普通类群像。由于 \(\rho\ne1\) 为奇权，全域单位在此权的 \(p\) 进部分为零。有向 \(S\)-单位格的除子映射由此将该格同构到 \(\ker(L_S\to M_S)\)。将这个格的短正合列模 \(p\) 化，得到
\[
 0\longrightarrow M_S[p]\longrightarrow\mathcal U
 \xrightarrow{\operatorname{div}\bmod p}
 \ker(L_S/pL_S\longrightarrow M_S/pM_S)\longrightarrow0 .
\]
左端在 \(\mathcal U\) 中的像恰为除子系数均可被 \(p\) 除的幂类，逆对应为把除子除以 \(p\) 后取理想类。对其中处处普通不分歧的幂类，这个像在类群中恰为 \(M_S[p]\cap E_{\rm ref}\)，其中 \(E_{\rm ref}=\delta_1(U_1)\)。确实，任一交中的类同时给出一个普通不分歧根式和一个 \(S\)-单位根式，两者有相同的根理想类，由 (118) 的奇权单射即为同一幂类。现在 \(D_b\bmod p\ne0\) 时，由 (174) 和 \(D\in M_S\)，这个交恰为 \(\mathbf F_pD\)。由 (118) 可用 \([Q]\) 生成相应的不分歧 \(S\)-单位线，而 (87) 使它在 \(R_a\) 上逐素为零。由 (175)，\(M_S[p]\) 维数至多二。因此若 \(\dim M_S[p]=1\)，检验 (186) 只需研究除子模 \(p\) 非零的单位。若维数为二，还可取一个在野素分歧的虚单位方向，即除子可被 \(p\) 除但对应扩张在野素分歧的幂类。

<a id="original-two-edge-unit-plane"></a>

### 9.43 两条原边的饱和单位格与坐标差上的主除子

保持 (179) 的秩六第二情形 A 型单侧差和双失败假设。非零侧类 \(D_b\) 在第一实层主化，允许它在模 \(p\) 下不可见。以 \(S\) 记 (186) 的素集，取 \(\mathcal L=e_\rho(\mathcal O_K[1/S]^\times\otimes\mathbf Z_p)\)。记 \(F_R=Q,\ F_{R_b}=O_a\)，\(g_i=\min_{l\mid i}v_p(v_l(i))\)。按 \(g_{i_1}\le g_{i_2}\) 排列 \(R,R_b\)，写 \(g=g_{i_1},\ \delta=g_{i_2}-g\)，并置
\[
 P_j=p^{-g_{i_j}-1}e_\rho\operatorname{div}(F_{i_j})\quad(j=1,2).
\]
令 \(\mathcal L_0\) 由 \(\mathcal L\) 中除子属于 \(\mathbf Q_pP_1+\mathbf Q_pP_2\) 的元素组成。设 \(\operatorname{ord}(A_w)=p^b,\ k=g-b\)，在 (164) 的证明中取 \(f^{p^k}=\epsilon w,\ \epsilon\in\mu_p(K)\)。有
\[
 \mathcal L_0=\mathbf Z_p e_\rho f\oplus\mathbf Z_p e_\rho F_{i_2},
 \qquad
 \operatorname{loc}_{\mathfrak q}(\mathcal L_0)=0
 \ \text{in }K_{\mathfrak q}^{\times}/K_{\mathfrak q}^{\times p^{s_q-k-1}}
 \quad(\mathfrak q\mid q\mid R_a,\ s_q=v_p(q-1)).                   \tag{187}
\]
这里格按加法记。由 (166) 及其前面的局部下界，\(s_q\ge g+2\)，故至少到 \(p^{b+1}\) 次幂的商，第三边的每处读数都为零。

两列支撑不交，每列都有一个 \(p\) 进单位系数。事实上，在达到最小重数的原标记处，奇投影把一对共轭的相反系数乘以 \(2/(p-1)\)。因此上述平面内的整除子格恰为 \(\mathbf Z_pP_1\oplus\mathbf Z_pP_2\)。由 (118) 有 \(p^{g_{i_2}}[P_2]=D\ne0\)，故 \([P_2]\) 的阶为 \(p^{g_{i_2}+1}\)。由 \(w^p=Q/O_a\) 有 \([P_1-p^\delta P_2]=\pm A_w\)。(167) 给出 \(\langle A_w\rangle\cap\mathbf F_pD=0\)，而 \(\mathbf F_pD\) 是 \(\langle[P_2]\rangle\) 中唯一的 \(p\) 阶子群。故这两个循环群相交为零。取普通类群映射的核，所得主除子格的基为 \(p^b(P_1-p^\delta P_2),\ p^{g_{i_2}+1}P_2\)。第一列至多差一个符号即为 \(e_\rho\operatorname{div}f\)，第二列为 \(e_\rho\operatorname{div}F_{i_2}\)。普通单位在奇权 \(\rho\ne1\) 的 \(p\) 进部分为零，这证明了 (187) 的格等式。

对每个 \(i\ne0\bmod p\)，在 \(\mathfrak q\mid R_a\) 有 \(\sigma_i Q\equiv-\zeta^i,\ \sigma_i O_a\equiv\zeta^{2i}\)，所以两者的 \(\rho\) 分量在剩余域单位群的 \(p\) 部为零。由 \(f^{p^{k+1}}=Q/O_a\)，同处有 \((\sigma_i f)^{p^{k+1}}\equiv-\zeta^{-i}\)。取 \(\rho\) 投影后，剩余单位的 \(p\) 部阶至多 \(p^{k+1}\)。各 \(q\mid R_a\) 在 \(K\) 完全分裂，剩余域乘法群为循环群，\(p\) 部阶为 \(p^{s_q}\)，故投影后的单位在剩余域可开 \(p^{s_q-k-1}\) 次根。Hensel 引理给出 (187) 的局部结论。

记 \(\omega(n)\) 为 \(|n|\) 的不同素因子数。\(S\) 的三个支撑两两不交。每个素 \(l\) 的上素置换模在 \(\rho\) 权贡献一维，当且仅当 \(\operatorname{ord}_p(l)\mid\rho\)，因为分解群由 \(l\bmod p\) 生成。\(R,R_b\) 的每个素在 \(K\) 完全分裂。普通类群有限，所以 \(\mathcal L\) 的秩等于
\[
 N=\omega(R)+\omega(R_b)+\#\{l\mid b-c:\ l\ \text{为素数},\
                                  \operatorname{ord}_p(l)\mid\rho\}.
\]
\(\mathcal L_0\) 是一个有理平面与 \(\mathcal L\) 的交，故饱和。式 (186) 只需在维数恰为 \(N-2\) 的 \((\mathcal L/\mathcal L_0)/p\) 上检验。\(N=2\) 时，所有容许的单位在第三边逐素给出平凡符号。若 \(l\mid b-c\) 处还要检出原偶权 \(\nu\) 字符，则同理须有 \(\operatorname{ord}_p(l)\mid\nu\)；由 \(\rho+\nu\equiv1\bmod p-1\)，同一颗素要同时贡献这两种读数就必须在 \(K\) 完全分裂。

<a id="principal-divisors-at-the-original-diagonal"></a>

**坐标差上的函数。** 设 \(C:X^p+Y^p+Z^p=0\)，\(B\) 为 \(Y=0,\ Z=0\) 的两组尖点以及 \(Y=Z\) 的点集。令 \(\gamma^p=2,\ U_i=(-\zeta^i\gamma:1:1)\)，\(i\in\mathbf F_p\)。在本分支 \(p\ge37\)。则
\[
 u\in\overline{\mathbf Q}(C)^\times,\quad
 \operatorname{supp}\operatorname{div}u\subseteq B
 \quad\Longrightarrow\quad
 v_{U_i}(u)=v_{U_j}(u)\quad(i,j\in\mathbf F_p).                     \tag{188}
\]
取任一尖点 \(O\)。其切线与 \(C\) 交于 \(pO\)，故各尖点之差被 \(p\) 消去，而直线 \(Y=Z\) 给出 \(\sum_iU_i\sim pO\)。在 \(\sum_i t_i=0\) 的有理系数空间上，\(U_i\mapsto U_{i+1}\) 给出不可约的循环群表示 \(\mathbf Q(\zeta_p)\)。将这些零次除子映入 \(\mathrm{Jac}(C)(\overline{\mathbf Q})\otimes\mathbf Q\)，核在 \(X\mapsto\zeta X\) 下稳定。若核非零，所有 \(U_i-U_0\) 都映为零，与上述线性等价式合用得 \([U_0-O]\) 为挠点。但是在 §9.42 所用的非超椭圆费马商上，\(U_0\) 映到非尖点，\(O\) 映到尖点。Tzermias 定理说明该差在商的雅可比簇上为非挠点。因此映射单射。主除子的尖点项在雅可比簇张量 \(\mathbf Q\) 后均可用同次数的 \(O\) 替换，对角点项的平均数乘 \(\sum_iU_i\) 也可同样替换。单射迫使系数减去平均数后均为零，得 (188)。[Tzermias，定理 1.1](https://intlpress.com/site/pub/files/_fulltext/journals/mrl/2007/0014/0001/MRL-2007-0014-0001-a008.pdf#page=1)

回到底域函数 \(u\in K(C)^\times\)，仍设其除子支撑在 \(B\)。在有理点 \(P_0=(0:1:-1)\) 处将函数归一为一。对实际整数点 \(P=(a:b:c)\)，有 \(e_\rho(u(P)/u(P_0))\in\mathcal L_0\)，这里在乘法群张量 \(\mathbf Z_p\) 中取投影。事实上，由 (188)，\(u/\bar u\) 的除子在对角点上为零，在两组共轭尖点上系数相反。每对尖点有切线比 \((X+\zeta^iY)/(X+\zeta^{-i}Y)\) 或 \((X+\zeta^iZ)/(X+\zeta^{-i}Z)\)，其除子为该尖点差的 \(p\) 倍。因此 \((u/\bar u)^p\) 是常数乘这些切线比的整数次幂之积。在 \(P,P_0\) 处求值相除消去常数。切线比在 \(P_0\) 处为根单位，在 \(P\) 处为 \(Q,O_a\) 的共轭乘根单位。投影到 \(\rho\) 后根单位消失，且 \(1-\mathrm{conj}\) 作用为二，故所得除子属于 (187) 的平面。这说明即使允许任意次数的上述坐标函数，它们归一后的奇权值仍在第三边逐素为当地 \(p\) 次幂。一般的 \(S\)-单位还可能来自仅在该整数点特化后出现的素因子关系。

<a id="weighted-frobenius-and-the-third-edge-phase"></a>

### 9.44 第三边的带重 Frobenius 与同一整数点的相位

保持 (179) 的秩六第二情形 A 型单侧差、非零侧类首层主化和双失败假设。取 \(S=\operatorname{supp}(RR_b(b-c))\)，\(M_S\) 及 \(\mathcal U\) 如 (186)。令 \(\mathcal V_S\) 为 \(K^\times/K^{\times p}\) 中在 \(S\) 外各处赋值可被 \(p\) 除的 \(\rho\) 权部分，\(\delta_S x\) 为 \(S\) 外的除子除以 \(p\) 后在 \(G_\rho/M_S\) 中的类。在 \(\mathfrak q_b(q)\) 处先除去局部参数的 \(p\) 倍数次幂，再取单位的剩余符号，记其以 \(\zeta\) 为底的指数为 \(L_q(x)\)。更换参数给出同一指数。则
\[
 0\longrightarrow\mathcal U\longrightarrow\mathcal V_S
   \xrightarrow{\delta_S}(G_\rho/M_S)[p]\longrightarrow0,\qquad
 \sum_{q\mid R_a}v_q(R_a)L_q(x)=\chi_z(\delta_S x)\quad\text{于 }\mathbf F_p .
 \tag{189}
\]
第一式是 \(S\)-整数的理想幂正合列。取一个 \(p\) 阶理想类代表，令其 \(p\) 倍在 \(S\) 外成为主除子，便得满性。核由 \(S\)-单位给出。第二式对 \(\Psi_0\) 用全局互反。野素和 \(S\) 上素分裂。其余各素写局部元为 \(\varpi^{pn}u\)，参数部分贡献 \(pn\chi_z(\operatorname{Fr}_{\mathfrak q})\)，因为 \(\Psi_0\bmod p=\chi_z\)。即使在第三边，模 \(p\) 字符也不分歧。单位部分只在第三边可能有贡献。按算术 Frobenius 约定，施互反于单位、被开方元赋值为 \(d\) 时，驯符号给单位剩余符号的 \(-d\) 次幂。将 (179) 的赋值按 (186) 的共轭权求和，所得为 \(-p\sum_q v_q(R_a)L_q(x)\)。两项和为零，得证。由于 \(\chi_z\) 消去 \(M_S\)，右端在商群上有定义。[Sharifi，定理 9.3.8](https://www.math.ucla.edu/~sharifi/notes/algnum-ch09.html)

在可见分支，取 \(\lambda(D_b)=1\)，以 \(x_\lambda\) 表示对应的普通不分歧奇权根式。(174) 给出 (189) 的右端为一。因此若仅有一个 \(m_q=v_q(R_a)\) 素于 \(p\)，这颗原标记在 \(K(\sqrt[p]{\mathcal U})\) 分裂，在 \(K(\sqrt[p]{\mathcal V_S})\) 的剩余次数却恰为 \(p\)。素于 \(p\) 的重数有多个时，(189) 仍确定它们的带重 Frobenius 乘积。对于不可见侧类，(189) 全部取零当且仅当 \(\chi_z\) 在 \((G_\rho/M_S)[p]\) 上为零，有限阿贝尔群分解表明这恰等价于 \(\chi_z\) 在该商上有普通 \(p^2\) 阶循环提升。

**单颗标记的局部条件。** 在可见分支固定两条边的 \(S\)、奇权单位域及底域类群数据。对任一满足 \(p\nmid m\) 的正整数 \(m\) 和任一 \(n\ge2\)，有无穷多个完全分裂于 \(K\) 的有理素数 \(q\) 及其上素 \(\mathfrak q\)，使 \(q\equiv1\bmod p^n\)，\(m e_\nu[\mathfrak q]_{\{p\}}=D_b\)，且所有 \(\mathcal U\) 在 \(\mathfrak q\) 开根。确实，设 \(H_\nu\) 为普通偶权 \(\nu\) 的全部 \(p\) 类域。由 (186) 末尾的不分歧线计算，\(H_\nu\cap K(\sqrt[p]{\mathcal U})=K(\sqrt[p]{Q})\)；(131) 给 \(\chi_Q(D_b)=0\)。故所指两个 Frobenius 相容。这两域的合成在 \(K\) 上只有 Galois 权 \(\nu\)。同时要求 \(\mu_{p^n}\) 及所有 \(1-\zeta^i\) 的 \(p\) 次根分裂也相容：圆分层的 Galois 权为零，而这些圆分根式的奇部只在权一，因为 \((1-\zeta^i)/(1-\zeta^{-i})=-\zeta^i\)。故其开根域没有 Galois 权 \(\nu=1-\rho\)。对合成域用 Chebotarev，并在共轭类内选上素即可。

在该上素令 \(\zeta\mapsto\xi\in\mathbf Q_q\)，取**局部**坐标 \(c'=1,\ a'=q^m,\ b'=-\xi(1+(a')^p)^{1/p}\)，括号的根取模 \(q\) 为一者。它们精确满足费马方程，且 \(v_q(b'+\xi)=pm\)，\(i\ne1\) 时 \(v_q(b'+\xi^i)=0\)。例外因子的首单位 \((b'+\xi)/(a')^p\) 模 \(q\) 为 \(-\xi/p\)；其余非零差 \(\xi^i-\xi\) 由圆分因子组成。由 \(p=\prod_{i=1}^{p-1}(1-\xi^i)\)、\(\mu_{p^2}\) 及 Hensel，(87) 的三组原因子在该处均为幂，三个线性因子 \(a'+c',b'+c',p(a'+b')\) 也均为幂。这个构造允许 \(a',b',c'\) 随素变化。原问题另要求同一组全局整数同时产生固定的 \(S\) 和这个 \(q\)。

**第三边一定发生的相位变化。** 取实际全局根 \(x=-w,\ w^p=Q/O_a\)。逐个原坐标相乘给出
\[
  1-\zeta x^p=\frac{a(b-c)(1-\zeta^2)}{(b+a\zeta)(a+c\zeta)} .
\]
在每颗 \(q\mid R_a\) 的所有上素处，右端赋值恰为 \(m_q\)。记 \(\zeta^{r_{\mathfrak q}}\) 为 \(x^2/\sigma_2x\) 在该上素的剩余。令 \(T_a\) 为那些全部上素有同一标签的有理素数之积，每颗按原重数 \(m_q\) 计入。则
\[
 T_a\le 2(RR_b)^{3/(p-1)}<R_a .                                      \tag{190}
\]
为证，取 \(u\equiv2\bmod p\) 为模 \(p^2\) 的 Teichmüller 提升。在模 \(q\) 的全部剩余域上 \(x^p=\zeta^{-1}\)，所以若标签恒为 \(r\)，便有 \(\sigma_2x=\zeta^{(u-2)/p-r}x^u\)。迭代 \(\operatorname{ord}_p(2)\) 次，因 \(u^{\operatorname{ord}_p(2)}\equiv1\bmod p^2\)，且 \(\operatorname{ord}_p(2)\,2^{\operatorname{ord}_p(2)-1}\ne0\bmod p\)，必有 \(r=(u-2)/p\bmod p\)。于是全部常标签素共用同一个 \(r\)。由上式，\((x^2/\sigma_2x)^p\equiv1\bmod q^{m_q}\)，根间之差是单位，故相同标签保留全部重数。令 \(\mathfrak b\) 为 \(x\) 的分母理想。由 (118)，\(N\mathfrak b=RR_b\)。理想 \((x^2-\zeta^r\sigma_2x)\mathfrak b^2\sigma_2\mathfrak b\) 整且非零，因为全域等式经同一有限阶自同构迭代会使有非零除子的 \(x\) 成为根单位。每个复嵌入有 \(|x|=1\)，故其范数至多 \(2^{p-1}(RR_b)^3\)，而 \(T_a^{p-1}\) 整除该范数。若 \(M=\max(|a|,|b|,|c|)\)，整数 \(p\) 次幂之差及 \(|s_a|^p=|b+c|\) 给 \(R_a\ge2^{-1/p}M^{(p-2)/p}\)，又 \(RR_b\le M^2\)。因 \(M\ge p\ge37\) 且 \((p-2)/p-6/(p-1)>1/2\)，严格不等式随之成立。

特别地，若 \(\prod_{p\nmid m_q}q^{m_q}>2(RR_b)^{3/(p-1)}\)，至少一颗有效标记的共轭相位不同。当可见类由唯一有效素贡献且该素的原幂超过此界时，这同一颗素既检测到 \(D_b\)，又有相位变化。这里的相位是根单位本身的值；(186) 读取的是指定奇权上的 \(p\) 次剩余符号，二者还需要一条联系。

<a id="saturation-and-the-visible-third-edge-mark"></a>

**三条原边所强制的六点饱和指数。** 保持总秩六的第二情形 A 型，固定六方向定理中的一个普通非超椭圆商 \(J_s\)。令 \(e=p-1,\ H=v_p(c)\)，以 \(0\le b_1\le\cdots\le b_6\le H-1\) 记原六点 \(X_\sigma\) 的格在有理无挠饱和格中的六个 \(p\) 主 Smith 指数。对 \(t\ge0,\ 1\le j\le e-1\)，在 \(R R_aR_b\) 的全部 \(K\)-上素中取 \(d_{\mathfrak q}=v_\pi(\operatorname{Fr}_s(\mathfrak q)-1)\ge et+j+1\) 的那些素，令 \(r_{t,j}\) 为它们在 \((\mathrm{Cl}(K)/p)_j\) 中的投影所张维数。则
\[
             \sum_{j=1}^{e-1} r_{t,j}\ \le\ \#\{i:b_i>t\}.             \tag{191}
\]
取饱和定理的六个有理点代表 \(Y_i\)，其模 \(p\) 类给出 \(T_s\) 的基。清去素于 \(p\) 的因子后，\(p^{b_i}Y_i\) 为原格中的组合，可能的有理尖点修正也属于 \(J_s[\pi]\)。令 \(W_t\) 由 \(b_i\le t\) 的代表生成。在每颗原边素处，原点的一个坐标为零，故六列都约化为分支尖点之差，属于 \(J_s[\pi]\)。所以 \(W_t\) 中每个组合作为底层点的约化，其 \(p\) 主部被 \(\pi^{et+1}\) 消去。在定义 \(r_{t,j}\) 的剩余域，\(J_s(k_{\mathfrak q})\{p\}\simeq\mathcal O/(\pi^{d_{\mathfrak q}})\)，故该约化可被 \(\pi^j\) 除。用 \(T_s\) 的有理提升滤过诱导 \(W_t\) 的滤过。对已提升到第 \(j-1\) 层的点，任一局部 \(j-1\) 层提升与上述可再除提升的差在 \(J_s[\pi^{j-1}]\)。因 \(J_s[\pi^j]\) 在此地有理，该差也可再除一步。由好约化，其第 \(j\) 层普通字符在此素为零。于是 \(W_t\) 的相应分次注入维数 \(\dim(\mathrm{Cl}(K)/p)_j-r_{t,j}\) 的湮灭空间。逐权相加，使用总秩及 \(\dim T_s\) 均为六，即得 (191)。[六点的有理饱和，§4](FERMAT_SIX_POINT_SATURATION_WITHOUT_GLOBAL_ISOGENY_SURJECTIVITY.md) · [普通字符的分次，§3](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)

在 \(R_a,R_b\) 上式 (87) 给出所有 \(1-\zeta^i\) 的局部根，在 \(R\) 上这些元素有相同的局部幂类，故它们的比也有根。三处均有 \(\mu_{p^2}\)，因此所有实圆分单位在这些素处有根。由 Greenberg 定理 4，整个 \(J_s[p]\) 在这些素处有理，即 \(d_{\mathfrak q}\ge e\)。故 \(t=0\) 时 (191) 对每个 \(j\) 都计入三条原边的全部标记。特别地，若 \(D_b\bmod p\ne0\)，则 \(r_{0,\nu}\ge1\)，原六点的饱和指数必被 \(p\) 整除。在另一端 \(t=H-1\) 时每个 \(r_{H-1,j}=0\)。对任一 \(\lambda\in(A_\nu^+/p)^\vee\) 满足 \(\lambda(D_b)\ne0\)，由第三边的原重数表示，必有 \(q\mid R_a\) 使 \(p\nmid m_q,\ \lambda(e_\nu[\mathfrak q_b(q)])\ne0\)，且 \(d_{\mathfrak q_b(q)}\le e(H-1)+\nu\)。极化给 \(\operatorname{Fr}_s(\mathfrak q)\overline{\operatorname{Fr}_s(\mathfrak q)}=N\mathfrak q\)。若 \(d_{\mathfrak q}\) 为偶数，则乘积的首项系数为两倍非零首项系数，故 \(e\mid d_{\mathfrak q}\)。因 \(\nu\) 为非零偶权，以上上界实际为 \(e(H-1)+\nu-1\)。[Greenberg，定理 4 及 Weil 配对](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf#page=4)

<a id="weighted-first-lift-at-the-marked-cusp"></a>

### 9.45 检测主化类的字符与三条原边的尖点

**第三边的带重字符迫使一次几何提升在指定尖点消失。** 设 \(D_b\bmod p\ne0\)，取 \(\lambda_0\in(A_\nu^+/p)^\vee\) 满足 \(\lambda_0(D_b)\ne0\)。在 (191) 的商上由六方向分次满射取一个饱和格代表 \(Y\)，其第 \(\nu\) 步字符是 \(\lambda_0\)。可从 (191) 的六个 \(P^1\) 代表取整组合。清去素于 \(p\) 的因子，写 \(np^tY=D=\sum_\sigma c_\sigma X_\sigma\)，其中 \(p\nmid n,\ 0\le t\le H-1\)。有理 \(p\) 主挠差在 \(P^1\) 中为零，素于 \(p\) 的挠差可由 \(n\) 消去。记 \(\mathcal D_1\) 为这个带原尖点修正的组合在 \(A_1\) 的几何提升，即将每一项的 Abel 映射沿费马覆盖提升，再减去其基点值。则
\[
          \mathcal D_1(P_a)=0,\qquad P_a=(0:-\zeta:1).
 \tag{192}
\]
确实，原标记 \(\mathfrak q_b(q)\) 由 \(\zeta=-b/c\bmod\mathfrak q_b(q)\) 指定，故对每个 \(q\mid R_a\)，整点 \(P\) 的特化都是同一个 \(K\)-尖点 \(P_a\) 的特化。置 \(C=\mathcal D_1(P_a)\in A_1[\pi^2]\)。有理一次提升唯一，故 \(np^tY_1=\mathcal D_1(P)\)。在 \(K\) 上固定同源塔与各步乘 \(\pi\) 的兼容识别。将 \(Y\) 换为 \(nY\)，其字符为 \(n\lambda_0\)，仍在 \(D_b\) 非零。若 \(C\) 的精确 \(\pi\)-阶是 \(\pi^l,\ l=1,2\)，则 \(Y_{\nu-1}\) 在每颗原标记的约化有精确 \(\pi\)-阶 \(\pi^{et+\nu-2+l}\)，因为 \(p^t\pi^{\nu-2}Y_{\nu-1}=C\) 在该剩余群中成立。写 \(\alpha_q=\operatorname{Fr}_s(\mathfrak q_b(q))\)。Frobenius 固定该提升，故 \(v_\pi(\alpha_q-1)\ge et+\nu-2+l\)。当 \(l=2\)，该下界是非 \(e\) 倍的偶数，按 (191) 的范数论证须再提高一层，故所有原标记的字符都为零。[几何一次提升和侧边两行，§§2–3](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md)

若 \(l=1\)，置 \(k=\nu-1=e-\rho,\ N=et+k\)。在剩余代数闭包把 \(Y_{\nu-1}\) 再除一次，其与 Frobenius 之差为 \(((\alpha_q-1)/(p^t\pi^{\nu-1}))C\)，在所有标记处取同一个全局 \(J[\pi]\) 生成元的约化。因此与阶段字符的标量识别在所有标记处至多相差同一非零常数。将这些读数按 \(m_q\) 相加，得到 \(((W-1)/(p^t\pi^{\nu-1}))C\)，其中 \(W=\prod_{q\mid R_a}\alpha_q^{m_q}\)。这是因为每一因子都在 \(1+\pi^N\) 内，而 \(\pi C=0\)。另一方面，\(\beta=b+c\zeta,\ I_b^p=(\beta)\) 的 Jacobi 和主理想公式给 \(p\log W=T_s^{\rm CM}\log\beta\)，主元可能相差的单位根已被对数消去。其权 \(k\) 投影满足 \(v_\pi(e_k\log\beta)=He+k\)。A 型中 \((\mathrm{Cl}(K)/p)_{-\rho}\) 秩一，故由 Herbrand 有 \(p\mid B_{p-k}\)。这里 \(k\) 为 \(3\le k\le p-2\) 的奇数，\(k=1\) 由普通权一消失排除。已证的 CM 型进位公式 (4) 因而给 \(T_s^{\rm CM}(k)\in p\mathbf Z_p\)。于是 \(v_\pi(e_k\log W)\ge He+k>N\)。由于 \(N\equiv k\bmod e\)，第 \(N\) 个分次是纯 \(k\) 权；又 \(N\ge3\)，对数保留首项，故 \(W\in1+\pi^{N+1}\)。带重和为零，与 \(n\lambda_0(D_b)\ne0\) 矛盾。上面两个 \(l\) 都被排除，故 \(C=0\)。[带原重数的主理想对数及 CM 系数 (1)、(2)、(4)](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md) · [Greenberg，原刊第 352–353 页](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf#page=9)

这要求第三边两条一次读数 \(M_a(c)=N_a(c)=0\)。二次几何提升另有充要条件 \(\sum_\sigma \operatorname{sgn}(\sigma)c_\sigma=0\bmod p\)。该符号行不在上述两行所张空间中。记 \(b_i^{\rm cusp}\) 为三条分支尖点相对于一固定尖点的坐标，\(d_i\) 为相应互异分支权。则 \(M_a(\sigma)=b^{\rm cusp}_{\sigma(a)}-b^{\rm cusp}_{\sigma(c)}\)，且 \(N_a(\sigma)\) 在固定非零倍数下为 \(\operatorname{sgn}(\sigma)/d_{\sigma(a)}\)。固定 \(\sigma(a)=i\) 并交换另两轴，符号及 \(N_a\) 的和为零，\(M_a\) 的和为 \(3b_i^{\rm cusp}-\sum_r b_r^{\rm cusp}\)，至少一个 \(i\) 使它非零。故若符号在两行所张空间中，其 \(M_a\) 系数须为零，而三个 \(d_i\) 不同又排除它与 \(N_a\) 成比例。[二次几何提升充要条件，§5 式 (6)](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

<a id="three-even-root-ideals-cannot-all-be-visible"></a>

**排除三条原根理想的偶权类同时可见。** 记 \(B_i=e_\nu[I_i]\in A_\nu^+[p]\)，\(i=a,b,c\)。在上述总秩六 A 型第二情形，三个 \(B_i\bmod pA_\nu^+\) 中至少一个为零。因而若主化侧类 \(B_b=D_b\) 可见，则同时假定 \(B_a,B_c\) 可见会迫使矛盾。

若三者可见，选 \(\lambda_0\in(A_\nu^+/p)^\vee\) 对三者均非零，因三个真直线不能覆盖这平面。对同一个饱和代表用上面的一次提升论证，取最小 \(t\) 清分母。其原系数向量 \(c\) 模 \(p\) 非零。否则 \(t>0\) 时可把等式除以 \(p\)，其挠差在 \(P^1\) 中为零；\(t=0\) 而所有系数可除 \(p\) 时，\(Y\) 的模 \(p\) 类本身为零。第三边和另一侧分别用 \(\beta=b+c\zeta,\ a+c\zeta\)，得到 \(M_a=N_a=M_b=N_b=0\)。中央标记由 \(\zeta=-a/b\) 指定，\(P\) 在此特化为 \((-\zeta:1:0)\)。它与 \(E\) 的零坐标相同，所以一次提升值已经在 \(\pi\) 核内。中央主元 \(\beta_c=(a+b\zeta)/(1-\zeta)\) 满足
\[
 \beta_c/a-1=(a+b)\zeta/(a(1-\zeta)),\qquad
 v_\pi(\beta_c/a-1)=(pH-1)e-1 .
\]
这里 \(v_p(a+b)=pH-1\) 来自整数方程的提升指数公式。复用主理想对数式 \(p\log W_c=T_s^{\rm CM}\log\beta_c\)。在非零权 \(k=\nu-1\)，投影去掉 \(a\)，给 \(v_\pi(e_k\log W_c)\ge(pH-2)e-1>et+k\)。若一次提升的中心值非零，同样的带重计算便给 \(\lambda_0(B_c)=0\)。故中央甲板行 \(N_c(c)\) 也为零。

统一三轴的取向后，各甲板行都是 \(\operatorname{sgn}(\sigma)/d_{\sigma(i)}\) 的非零常数倍。其和（按常数归一）为符号行乘 \(1/u+1/v+1/w\ne0\)，故 \(c\) 的符号增广为零。已证四条侧行的共同核由全对称向量 \(Z=(1,\ldots,1)\) 及一个符号增广非零的反对称向量张成。因此 \(c\equiv hZ\bmod p,\ h\ne0\)。全对称和具有二次几何提升 \(Z_2\)，在 \(P_a\) 的值是精确 \(\pi\) 阶的非零二次相位。\(p\) 倍的原列修正有余同源提升 \(p/\pi^2\)，而其底层尖点读数被 \(\pi\) 消去，故这个修正在 \(P_a\) 的二次读数为零。于是 \(D\) 具有二次几何提升，在各颗 \(R_a\) 原标记的共同值为 \(h Z_2(P_a)\ne0\)，精确阶为 \(\pi\)。[四行的共同核及符号增广，§5](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [全对称二次相位，§2](FERMAT_SIX_POINT_SATURATION_WITHOUT_GLOBAL_ISOGENY_SURJECTIVITY.md)

原 \(Y_{\nu-1}\) 在每颗这样的标记有理。其约化乘以 \(p^t\pi^{\nu-3}\) 给上述非零 \(\pi\) 核点，所以 \(d_{\mathfrak q}\ge et+\nu-2\)。由于 \(2<\nu<e\)，这是非 \(e\) 倍的偶数，Weil 配对使 \(d_{\mathfrak q}\ge et+\nu-1\)。原 \((\nu-1)\) 层提升因此还可在该处再除一步，第 \(\nu\) 层字符在 \(R_a\) 的每颗原标记为零。这与 \(\lambda_0(D_b)\ne0\) 矛盾。

\[
 \exists\,i\in\{a,b,c\},\qquad e_\nu[I_i]\in pA_\nu^+. \tag{193}
\]
由 (96)、(116) 和 (118)，非零字符 \(\ell\) 消去三条原边的每颗普通 \(\nu\) 权标记，故三条边的非零模 \(p\) 标记类均在 \(\ker\ell\) 这同一条直线上。可见的 \(D_b\) 张成该线；任何检测 \(D_b\) 的 \(\lambda_0\) 都检测线上的每一个非零类。 [五行的共同核与对称二阶读数，式 (2)](FERMAT_THIRD_COORDINATE_PHASE_AND_THE_SIXTH_LOCAL_CLASS.md)

<a id="common-second-phase-on-the-visible-sides"></a>

若只知两条侧根理想的偶权类 \(B_a,B_b\) 可见，仍可对同一 \(\lambda_0\) 取两项读数均非零。最低清分母深度所给的本原系数满足 \(c\equiv lV+hZ\bmod p\)，其中 \(V,Z\) 为四条侧行之核的基。各侧都至少有一颗重数素于 \(p\) 且 \(\lambda_0\) 在其原标记非零的素。在任何这样的标记，\(D\) 的唯一有理二次提升约化必为零。事实上一次提升已为零，若二次提升非零，它的精确阶为 \(\pi\)，上一段的偶深度论证便使该素的字符为零。因 \(Z_2\) 在所有非线性侧标记均非零，必有 \(l\ne0\)。按原来的定向，在一维第二核内取 \(\theta_{\mathfrak q}=\overline{V_2}/\overline{Z_2}\)，便有
\[
              \theta_{\mathfrak q}=-h/l
\]
在两侧所有被同一 \(\lambda_0\) 检出的原标记同时成立。这使用 \(V\) 的有理点提升，其约化可以随素而变。中央读数 \(lN_c(V)\ne0\)，还要求每颗中央原标记满足 \(d_{\mathfrak q}\ge et+\nu-1\)。若仅 \(B_b\) 可见，则在 \(R_a\) 的原标记处，一次几何提升为零，并且每颗被 \(\lambda_0\) 检出的原标记仍要求同一 \(D\) 的二次算术提升约化为零。[两条侧边的二次算术相位，§5](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

在上述单侧差分支，检测 \(D_b\) 的这个字符恰在那些偶权标记类模 \(p\) 非零的地方取非零值。

对这两个侧余因子，取已有 Heisenberg 覆盖的规范根 \(r(x)^p=\prod_{i=1}^{p-1}(1-\zeta^i x)^i\)，以 \(r\) 区别于权指标 \(\rho\)。原坐标公式给 \(\theta_{\mathfrak q}=(4\kappa_q+1)/E_2\)，其中 \(E_2\ne0\) 只依赖普通商。因此存在同一个 \(\kappa_*\in\mathbf F_p\)，两侧每颗 \(\kappa_q\ne\kappa_*\) 的素都在 \(\nu\) 权的全部初等普通类域中完全分裂。在 \(I_b\) 的原标记有 \(-b/c=\zeta\bmod\mathfrak q_b(q)\)，在 \(I_a\) 的原标记有 \(-c/a=\zeta^{-1}\bmod\mathfrak q_a(q)\)。这两个坐标标签的平方均为一。只取模 \(p\) 偶权类非零的标记，即得同一个单位根和两组原重数同余
\[
 \begin{aligned}
 r(-a/c)&\equiv\zeta^{\kappa_*}\pmod{\mathfrak q_b(q)^{\,v_q(R_a)}} &&(q\mid R_a),\\
 r(-b/a)&\equiv\zeta^{\kappa_*}\pmod{\mathfrak q_a(q)^{\,v_q(R_b)}} &&(q\mid R_b).
 \end{aligned} \tag{194}
\]
事实上规范根在原标记的模素相位为 \(\kappa_q\) 乘以坐标标签的平方，且两式中 \(x\) 的赋值都是所写原重数 \(m\)。所以 \(r(x)^p\equiv1\bmod\mathfrak q^m\)，驯处不同的 \(p\) 次单位根之差为单位，模素同余就提升到全重数。尚需在这些有非零普通类的素上排除 (194)。[原坐标的相位公式 (1)–(2)](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md)

<a id="central-odd-splitting-from-two-visible-sides"></a>

### 9.46 两侧偶权类可见迫使每颗中央原素在奇权初等类域中分裂

保留 (194) 的第二情形秩六 A 型单侧差假设。两条严格首步均失败，\(B_b\ne0\) 在第一实圆分层主化，且 \(B_a,B_b\) 在 \(A_\nu^+/pA_\nu^+\) 中均非零。令 \(K=\mathbf Q(\zeta_p)\)，\(G_j=\mathrm{Cl}(K)\{p\}_j\)，\(e=p-1\)。对 \(q\mid R\)，记 \(\mathfrak q_c(q)\) 为 \(\zeta\equiv-a/b\) 指定的中央原标记。则
\[
  e_j[\mathfrak q]_{\{p\}}\in pG_j
  \qquad(q\mid R,\ \mathfrak q\mid q,\ j\in\{\rho,-\rho\}).          \tag{195}
\]
这两个权穷尽本型的奇部。因此中央余因子的每颗素在 \(K\) 的全部初等普通奇权类域中完全分裂，包括 \(p\mid v_q(R)\) 的素。

**证明。** 固定 (191) 的一个普通非超椭圆商 \(J_s\)。以 \(d_{\mathfrak q}=v_\pi(\operatorname{Fr}_s(\mathfrak q)-1)\) 记 Frobenius 深度。各层在 \(K\) 上的剩余 \(p\) 主群均识别为 \(\mathbf Z_p[\zeta_p]/(\pi^{d_{\mathfrak q}})\)，相邻层的映射为乘 \(\pi\)。在这个循环模中，一点的下一层连接字符非零当且仅当它不能再除以 \(\pi\)，即其精确阶为 \(\pi^{d_{\mathfrak q}}\)。良约化和 (191) 所述 \(J_s[p]\) 的当地有理性允许在原标记上如此读取普通字符。

取同一偶权字符检测两条侧根理想，对应于 (194) 的饱和有理代表 \(Y_\nu\)。记其最低清分母深度为 \(t_\nu\)，置 \(N_\nu=et_\nu+\nu\)，吸收素于 \(p\) 的因子。由原重数在每侧各选一颗被检测的原标记 \(\mathfrak s_a,\mathfrak s_b\)。其原组合在两颗素的二次提升均为零，而在每颗中央原标记的一次提升为非零的 \(\pi\) 核点。原组合的二次提升由 \(Y_{\nu-1}\) 乘 \(p^{t_\nu}\pi^{\nu-3}\) 得到，一次提升则乘 \(p^{t_\nu}\pi^{\nu-2}\)。故
\[
 d_{\mathfrak s_a},d_{\mathfrak s_b}\le N_\nu-3,\qquad
 d_{\mathfrak q_c(q)}\ge N_\nu-1\quad(q\mid R).
\]

若某颗中央原标记 \(\mathfrak q_0\) 的 \(j\) 权类模 \(p\) 非零，取在此检测它的普通字符，\(j\) 取 \(\rho,-\rho\) 在 \([3,e-1]\) 中的奇数代表。由秩六时 (191) 所用的分次满射，取其饱和有理代表，最小清分母深度记为 \(t_j\)，本原原列系数记为 \(c_j\)，置 \(N_j=et_j+j\)。在 \(\mathfrak q_0\)，中央底读数恒零，故原组合的一次提升只可能在 \(\pi\) 核内。若该值非零，\(Y_{j-1}\) 的剩余精确阶便为 \(\pi^{N_j-1}\)。检测性要求 \(d_{\mathfrak q_0}=N_j-1\)。此数是非 \(e\) 倍的偶数，与 (191) 的极化公式矛盾。故中央一次提升为零，即 \(N_c(c_j)=0\)，并且检测性给 \(d_{\mathfrak q_0}\le N_j-2\)。

合并两组界得 \(d_{\mathfrak s_a},d_{\mathfrak s_b}\le N_\nu-3\le N_j-4\)。在这两颗侧素，乘 \(p^{t_j}\pi^{j-3}\) 已消去 \(Y_{j-1}\) 的剩余 \(p\) 主分量。所得原组合的二次提升在尖点特化落入 \(J_s[\pi^3]\)，故二次、一次提升都为零。于是两侧四行 \(M_a,N_a,M_b,N_b\) 连同 \(N_c\) 全都消去 \(c_j\)。五行的共同核给出 \(c_j=hZ\bmod p,\ h\ne0\)。但对称和 \(Z\) 的二次提升在每颗非线性侧素的值均非零，\(p\) 倍原列的二次提升在这些素的 \(\pi^3\) 挠群中为零。矛盾证明 (195) 在每颗原标记成立；\(\Delta\) 等变性遂给出全部共轭素。[五行的共同核与对称和的二次读数](FERMAT_THIRD_COORDINATE_PHASE_AND_THE_SIXTH_LOCAL_CLASS.md)

**原重数与主化线。** 令 \(m_q=v_q(R)\)，\(g_R=\min_{q\mid R}v_p(m_q)\)，\(D=[I_c/\bar I_c]=[I_a/\bar I_a]\in G_\rho[p]\setminus\{0\}\)。沿用 (173)–(174) 的原初根式空间 \(U_m\)，令 \(\ell\) 张成消去 \(B_b\) 的偶权字符直线。则
\[
 D\in p^{g_R+1}G_\rho,\qquad
 p^{g_R+2}\mid \exp G_\rho,\qquad
 \operatorname{im}(U_2\longrightarrow U_1)=\mathbf F_p x_\ell .       \tag{196}
\]
事实上 \(D=\sum_{q\mid R}m_qe_\rho([\mathfrak q_c(q)]-[\overline{\mathfrak q_c(q)}])_{\{p\}}\)，故 (195) 在提取原重数的公因子 \(p^{g_R}\) 后仍多给一重 \(p\)。因 \(D\) 阶为 \(p\)，即得指数界。在 (174) 的二维空间 \(E=\delta_1(U_1)\) 中，\(\delta_1x_\ell\) 张成 \(\mathbf F_pD\)，而另一基元 \(\delta_1x_{\lambda_0}\) 被 \(\chi_z\) 检出，故不属于 \(pG_\rho\)。于是 \(E\cap pG_\rho=\mathbf F_pD\)；(173) 的提升判据给出 (196) 最后一式。这排除了奇权标记模 \(p\) 非零的中央素和 \(\exp G_\rho<p^{g_R+2}\) 的分支。更深的非零 \(D\) 与 (196) 仍相容。证明使用第二情形整数起点的中央尖点与两侧检测素，第一情形及一般实态后继均未由此覆盖。

<a id="ordinary-splitting-away-from-the-common-phase"></a>

### 9.47 两侧上偏离共同相位的素在整个初等普通类域中分裂

仍取 (194) 的双侧可见分支，记 \(A=\mathrm{Cl}(K)/p\)。两条侧边各选 (195) 证明中的一颗偶权检测素，固定同一个普通非超椭圆商。则
\[
 q\mid R_a R_b,\quad\kappa_q\ne\kappa_*
 \quad\Longrightarrow\quad [\mathfrak q]=0\ \text{于 } A
 \quad\text{对每颗 }\mathfrak q\mid q .                              \tag{197}
\]
因此一颗相位不同的原素，只要它在**任一普通权**模 \(p\) 非零，便可排除两种严格首步同时失败。

**清分母深度。** 局部化于 \(p\)，在六列的有理无挠饱和格取 Smith 基 \(y_i\)，使 \(x_i=p^{b_i}y_i\) 为原格基。采用 (191) 的 \(P^1\) 代表消去有理尖点挠差；素于 \(p\) 的分母可同时清去。以 \(x_i\) 为坐标把原格模 \(p\) 识别为六维系数空间。饱和格模 \(p\) 则通过 \(y_i\) 识别为 \(T_s\)。记 \(S_\nu\subset T_s\) 为能提升到 \(\nu-1\) 步的类，\(f(Y)=\lambda_Y(B_b)\)。这给出非零线性泛函。由 (194)，任一 \(f(Y)\ne0\) 的代表在最低清分母深度的原系数模 \(p\) 均在固定直线 \(L=\mathbf F_p(V-\theta_* Z)\)，其中 \(\theta_*\) 可用两颗固定检测素中的任一颗求出。给代表加一个有理 \(p\) 倍点保留各阶段字符，因为整个同源塔的复合是 \([p]\)。

以模 \(p\) 坐标的 \(0,\ldots,p-1\) 代表取 \(Y\)，令 \(t=\max\{b_i:Y_i\ne0\}\)；此时 \(p^tY\) 在原格模 \(p\) 只含 \(b_i=t\) 的坐标。若某个 \(b_i>t\)，则 \(Y+p^{b_i-t}y_i\) 代表同一类，在同一深度的原系数却多出 \(x_i\)。新系数仍本原，且不在 \(L\)，矛盾。故对每个检测类均有 \(t=b_{\max}=\max b_i\)。在这个共同深度，首系数是从 \(T_s\) 线性投影到最高 Smith 指数的原坐标块。记此映射为 \(P_t\)。所有检测类的像均在 \(L\setminus\{0\}\)，而检测类张成 \(S_\nu\)。故 \(P_t(S_\nu)=L\)，由余维一得 \(\ker(P_t|_{S_\nu})=\ker f\)。特别地，权 \(j>\nu\) 的阶段代表可用至多 \(t-1\) 清分母。两颗检测素满足 \(e\le d\le et+\nu-3\)，所以 \(t\ge1\)。

**在另一相位处取值。** 对 (197) 中的原标记，检测代表的二次提升由 (194) 取非零的 \(\pi\) 核值，故 \(d\ge et+\nu-2\)。右端是非 \(e\) 倍的偶数，极化给 \(d\ge et+\nu-1\)。其偶权类已由 (194) 消失。若某奇权 \(j\) 在此被检测，对应的 \((j-1)\) 层剩余点须有精确阶 \(\pi^d\)。但对清分母深度 \(t_j\) 的代表，每颗侧标记的原底点均在 \(\pi\) 核内，故 \(d\le et_j+j\)。当 \(j>\nu\)，代入 \(t_j\le t-1,\ j\le e-1\) 即矛盾；当 \(j<\nu-1\)，代入 \(t_j\le t\) 也矛盾。

只余 \(j=\nu-1,\ t_j=t,\ d=et+\nu-1\)。在先选的两颗偶权检测素，深度至多 \(et+\nu-3=et_j+j-2\)，所以 \(p^{t_j}\pi^{j-2}\) 消去 \((j-1)\) 层剩余点的 \(p\) 主部。由此得到的原一次提升在各侧都是指定尖点的固定值，属于 \(\pi^2\) 挠群，故两侧这两个值均为零。它在待检的同侧原标记也为零，检测性遂要求 \(d\le et_j+j-2\)，与上式矛盾。A 型总秩六的全部普通权均已计入；驯群等变性把结论从原标记传至其共轭。[六点饱和与 Smith 基，第 4 节](FERMAT_SIX_POINT_SATURATION_WITHOUT_GLOBAL_ISOGENY_SURJECTIVITY.md) · [分次字符，第 3 节](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)

<a id="heisenberg-cusp-fibres-and-visible-root-ideals"></a>

### 9.48 可见根理想与 Heisenberg 覆盖的尖点纤维

保持第二情形的整数点 \(P=(a:b:c)\)，令 \(K=\mathbf Q(\zeta_p)\)，\(2\le\nu\le p-3\) 为这里的非零偶权。在 \(A_\nu=(\mathrm{Cl}(K)/p)_\nu\) 中仍记 \(B_b=e_\nu[I_b]\)、\(B_a=e_\nu[I_a]\)，对应零坐标分别是 \(a,b\)。在 \(x=-a/c,\ y=-b/c\) 的费马曲线 \(B:x^p+y^p=1\) 上，令 \(\varphi:X\to B\) 为 (194) 的光滑射影 Heisenberg 覆盖，\(\tau(x,y,z)=(x,y,\zeta z)\) 为中心甲板元，\(J_X=\operatorname{Jac}(X)\)。对 \(d\in\mathbf F_p^\times\) 写 \(Q_{a,d}=(0,\zeta^d)\)、\(Q_{b,d}=(\zeta^d,0)\)。令 \(L_{i,d}\) 为 \(\varphi^{-1}Q_{i,d}\) 上的整系数零次除子格。以下箭头把除子送到其普通除子类。

若 \(B_b\ne0\)，在 \(a\) 轴任选 \(\nu+1\) 个不同的非零标签构成 \(S_a\)。单轴结论对 \(b\) 轴与 \(B_a\) 同样成立。若两者均非零，可同时在 \(b\) 轴任选 \(\nu\) 个不同的非零标签构成 \(S_b\)。则
\[
\begin{array}{ll}
\displaystyle\bigoplus_{d\in S_a} L_{a,d}/p\ \lhook\joinrel\longrightarrow\ J_X(K)/p,
    & \dim_{\mathbf F_p}\operatorname{im}=(\nu+1)(p-1),\\[4pt]
\displaystyle\biggl(\bigoplus_{d\in S_a} L_{a,d}/p\biggr)\oplus
 \biggl(\bigoplus_{d\in S_b} L_{b,d}/p\biggr)\ \lhook\joinrel\longrightarrow\ J_X(K)/p,
    & \dim_{\mathbf F_p}\operatorname{im}=(2\nu+1)(p-1).
\end{array}                                                        \tag{198}
\]
证明只用所列偶权根理想模 \(p\) 可见和同一整数点的规范提升。两条侧类可以共线，亦无须指定 \(\kappa_*\)。

规范根给出 \(\widetilde P\in X(K)\)。在 \(a\) 轴尖点有 \(z^p=1\)。在 \(Q_{b,1}\) 取参数 \(y\)，代入 \(x=\zeta(1-y^p)^{1/p}\)，得到
\((z/y^{p-1})^p|_{y=0}=p^{-(p-1)}\prod_{i=1}^{p-2}(1-\zeta^{i+1})^i=D(1)/p^p=(G/p)^p\)，其中 \(G\in K^\times\) 为规范高斯根。故两纤维都分裂为 \(p\) 个 \(K\)-点。覆盖上的两个甲板变换分别提升 \(x\mapsto\zeta x,\ y\mapsto\zeta y\)，故其余标签也分裂。这些模型在 \(p\) 外有光滑好约化，覆盖有限平展。[规范根及 \(G\)](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [甲板变换与好约化，§§1–3](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md)

对 \(r,s\in\mathbf F_p\)，取 \(\widetilde P_{r,s}\) 为 \(\widetilde P\) 经上述甲板变换后位于 \((\zeta^r x,\zeta^s y)\) 上方的点，另取固定截面 \(O=(0,1,1)\)。在 \(\mathcal O_K[1/p]\) 上的光滑射影模型，将 \(\mathcal O(-\overline D)\) 沿 \(\widetilde P_{r,s}\) 与 \(O\) 拉回，取前一分式理想类除以后者，得 \(J_X(K)\to\mathrm{Cl}(K)\) 的同态。负号使横截面交重数成为正的理想赋值。主除子在通用纤维上的关系延拓后至多相差垂直除子；好纤维几何整，垂直除子来自底层，故两次拉回抵消。被删去的唯一 \(p\) 素为主理想。再取 \(e_\nu\) 并模 \(p\)，所得映射记作 \(\eta_{r,s}\)。

在每段纤维任选一个尖点 \(C_0\)，令 \(T_{i,d}=\varphi^*Q_{i,d}-pC_0\in L_{i,d}\)。对 \(T_{i,d}\) 求值时 \(pC_0\) 消失，参考截面与所取纤维在 \(p\) 外不交。因此
\[
 \eta_{r,s}(T_{a,d})=(d-s)^\nu B_b,\qquad
 \eta_{r,s}(T_{b,d})=(d-r)^\nu B_a .
\]
例如 \(h=d-s\ne0\) 时，原点约化到 \((0,\zeta^h)\) 等价于 \(-b/c=\zeta^h\) 于该处剩余域，给出的整理想正是 \(\sigma_h I_b\)，\(\sigma_h\zeta=\zeta^h\)。局部参数 \(x\) 的赋值为 \(v_q(a)=v_q(R_a)\)，故保留每颗标记的原重数。\(h=0\) 取到线性部分，其中同一有理素的全部上素有相同重数；有理理想在非零权上投影为零。另一轴用 \(-a/c\) 和参数 \(y\) 即得第二式。

每个 \(L_{i,d}/p\) 是 \(\mathbf F_p[\langle\tau\rangle]\) 的增广理想，其固定线由 \(T_{i,d}\bmod p\) 张成。若 (198) 有非零核，因 \((\tau-1)^p=0\)，核中必有这些固定向量的非零组合。对 \(\nu+1\) 个不同的 \(d\)，多项式 \((d-s)^\nu\) 由二项式展开与 Vandermonde 行列式线性独立。双轴中 \(r,s\) 独立变动，恒零的求值会迫使各轴的多项式都是常数。第二轴的 \(\nu\) 项中，\(r^\nu,\ldots,r\) 的系数已构成可逆的 \(\nu\) 阶 Vandermonde 矩阵乘非零对角因子，故第二轴全部系数为零，第一轴亦然。由此得 (198)。

(198) 给出的是 \(J_X(K)/p\) 中的维数，包含可能的挠贡献。只要能证明指定纤维的一个非零模 \(p\) 增广除子类属于 \(pJ_X(K)\)，即可排除相应的可见分支。已知费马曲线的尖点主关系在模 \(p\) 时每轴至多二次；其底层挠性本身不给出 \(J_X(K)\) 中的这项整除。对于本支的一般 \(p\)，上述判据仍缺这样的关系。[Banerjee–Merel，定理 29](https://arxiv.org/pdf/2210.04439#page=18)

<a id="fixed-cusp-torsion-division-test"></a>

**一个由指数和权确定的挠点。** 在 \(a\) 轴取连续的 \(\nu+1\) 个标签，置
\[
 \Xi_{a,\nu}=\varphi^*\!\sum_{h=0}^{\nu}(-1)^{\nu-h}
       \binom{\nu}{h}[Q_{a,1+h}]\in J_X(K)[p],\qquad
 \eta_{r,s}(\Xi_{a,\nu})=\nu!\,B_b .                                \tag{198a}
\]
这里 \(1,\ldots,\nu+1\) 在 \(\mathbf F_p\) 中互异且非零。二项式系数的带符号和为零，故这是零次除子。底层 \((y-\zeta^d)/(y-\zeta^{d'})\) 的除子为 \(p(Q_{a,d}-Q_{a,d'})\)，所以 \(p\Xi_{a,\nu}=0\)。在 \(J_X(K)/p\) 可用 \(T_{a,d}\) 代替 \(\varphi^*Q_{a,d}\) 作这个和，因为所减去的是一个零次除子的 \(p\) 倍。(198) 的取值公式对 \((1+h-s)^\nu\) 取第 \(\nu\) 次有限差分，恰得 \(\nu!\)。若 \(B_b\) 可见，则这个固定点有精确阶 \(p\)，且无 \(K\)-有理的 \(p\) 次除点。反过来，只要在 \(J_X(K)[p^2]\) 中解出 \([p]Z=\Xi_{a,\nu}\)，即可排除可见的 \(B_b\)，另一条侧边取何值均可。交换两轴给 \(B_a\) 的同一检验。这个除点方程只依赖 \(p,\nu\) 和固定覆盖；其一般可解性仍待证明。

这个挠点的非零性可以独立于假想整数点确定。令 \(\beta\) 在底曲线作 \(y\mapsto\zeta y\)，则 \(\Xi_{a,\nu}=\varphi^*E_\nu\)，其中 \(E_\nu=(\beta-1)^\nu[Q_{a,1}]\)。在单条 \(a\) 轴上，Rohrlich 的尖点主关系模 \(p\) 只留下全一向量：在定理 29 的生成元中令另外两轴的系数恒零，其中的二次系数、两条跨轴一次系数和另外两轴的常数便依次为零。因此 \((\beta-1)E_\nu\ne0\)；其二项式系数向量有 \(\nu+2\le p-1\) 个非零坐标，不能是常向量。在几何底域，连通循环平展覆盖 \(\varphi\) 的拉回核是定义覆盖的阶 \(p\) 线丛 \(\mathcal L\) 生成的循环群。事实上 \(\varphi_*\mathcal O_X=\bigoplus_{m=0}^{p-1}\mathcal L^m\)；若零次线丛拉回平凡，投影公式给它与某个 \(\mathcal L^m\) 的张量积有非零截面，故该张量积平凡。\(\beta\) 可提升至 \(X\)，故保持此核，其阶为 \(p\) 的作用在阶 \(p\) 循环群上平凡。若 \(\varphi^*E_\nu=0\) 便有 \((\beta-1)E_\nu=0\)，矛盾。因此 \(\Xi_{a,\nu}\) 无条件有精确阶 \(p\)；(198a) 所需的若有解，必为原域内精确阶 \(p^2\) 的点。[Rohrlich 的费马尖点主关系，定理 29](https://arxiv.org/pdf/2210.04439#page=18)

**可排除中心不动的除点。** 在本分支 \(p\ge37\)，且 \(6\mid\nu,\ 6\mid(p-1),\ \nu<p-1\)，故 \(\nu\le p-7\)。令 \(\beta\) 在 \(X\) 上取已给定的 \(K\)-有理提升，仍记 \(u=\beta-1\)。若 \([p]Z=\Xi_{a,\nu}\) 在 \(J_X(K)\) 有解，则
\[
 T=(\tau-1)Z\in J_X(K)[p],\qquad u^{p-5-\nu}T\ne0 .                 \tag{198b}
\]
尤其底曲线有理点的拉回和全部中心不动有理点都不能供给这个除点。

为证，先看任一中心不动的 \(V\in J_X(K)\)。在代数闭包上，线丛与其 \(\tau\) 拉回的一个同构迭代 \(p\) 次是标量；以该标量的一个 \(p\) 次根校正，即得到循环群的线性化。沿有限平展覆盖下降，得 \(V=\varphi^*V'\)，其中 \(V'\in J_B(\bar K)\)，因拉回乘 \(p\) 倍次数，\(V'\) 也为零次。对每个 \(g\in G_K\)，有 \(gV'-V'\in\ker\varphi^*\)，而 \(u\) 消去此核，所以 \(uV'\in J_B(K)\)。取 \(k=p-5-\nu\)。若 \(u^kT=0\)，则 \(V=u^kZ\) 中心不动，且 \(pV=\varphi^*u^kE_\nu\)。上式给出 \(p(uV')=u^{k+1}E_\nu\)，故 \(uV'\) 为 \(K\)-有理挠点。Tzermias 定理 3.1 证明 \(p\,u^2\) 消去底层 \(J_B(K)\) 的整个挠群，因而 \(u^{k+3}E_\nu=0\)。但该点是 \(u^{p-2}[Q_{a,1}]\)，其系数有 \(p-1\) 项非零，按上述单轴尖点关系必非零，矛盾。这里 \(pT=0\) 来自 \(\Xi_{a,\nu}\) 中心不动；\(T\) 的推前为零。故若沿 (198a) 求除点，须研究覆盖上有此指定甲板作用的有理 \(p\) 挠点。[Tzermias，定理 3.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/2473FC3A5FDDFD3418414308F9C7E1AE/S0010437X9700016Xa.pdf/torsion_in_mordellweil_groups_of_fermat_jacobians.pdf#page=3)

**两种情形的适用范围。** (198)–(198a) 也适用于第一情形本原整数点的同一可见性假设。此时 \(p\nmid abc\)，费马等式模 \(p\) 给出 \(p\nmid(a+c)(b+c)\)。分解 \(b^p+c^p=-a^p\) 或 \(a^p+c^p=-b^p\) 时，底域中各因子在 \(p\) 外两两互素，在 \(p\) 处均为单位。因此 \(b+c\zeta,\ a+c\zeta\) 给出同样的 \(p\) 次根理想，原标记、线性素及交重数的计算逐项适用。规范根的存在只用 \(\omega^{-1}\) 类群分量由 \(B_2\) 消失，亦涵盖两种情形。这给出两种情形的条件性除点检验；(195)–(197) 使用第二情形的中央尖点和秩六谱，适用范围较窄。[规范根存在性的两情形证明，第 1 节](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md)

<a id="no-deck-fixed-division-point"></a>

### 9.49 固定尖点类的有理除点具有平凡的甲板稳定子

在 \(K=\mathbf Q(\zeta_p)\) 上取 (198a) 的 \(\Xi_{a,\nu}=\varphi^*E_\nu\)，写 \(Q_j=(0,\zeta^j)\)，\(E_\nu=\sum_j a_j[Q_j]=(\beta-1)^\nu[Q_1]\)。设 \(p\ge37\) 为素数，\(2\le\nu\le p-7\)。令 \(\mathcal H_p=\langle\alpha,\beta,\tau\rangle\) 为覆盖 \(X\to\mathbf P^1_{x^p}\) 的 Heisenberg 甲板群，\(\alpha,\beta\) 分别在费马曲线上旋转 \(x,y\)，\(\tau\) 为中心元。则
\[
 Z\in J_X(K),\quad [p]Z=\Xi_{a,\nu}
 \quad\Longrightarrow\quad
 \operatorname{Stab}_{\mathcal H_p}(Z)=\{1\}.                         \tag{199}
\]
交换两轴得到 \(\Xi_{b,\nu}\) 的结论。该定理是固定覆盖上的挠点限制，证明不使用假想整数点。

**须检验的子群。** 取 \(u=\beta-1\)。由 (198a) 后的单轴尖点主关系，\(u^{\nu+2}[Q_1]\ne0\)，因其系数模 \(p\) 有 \(\nu+3<p\) 个非零项。\(u\) 消去 \(\ker\varphi^*\)，故 \(\varphi^*uE_\nu\ne0\)。若 \(g=\alpha^r\beta^s\tau^m\) 且 \(s\ne0\)，则 \(g\) 在 \(\Xi_{a,\nu}\) 上作用如 \(\beta^s\)，不会固定它：\((\beta^s-1)/(\beta-1)\) 在 \(\beta\) 的模 \(p\) 幂零增广理想之外，作用可逆。因此 \(g\) 也不能固定 \(Z\)。中心的非平凡元已由 (198b) 排除；其证明只需这里的 \(p,\nu\) 范围。余下的阶 \(p\) 子群恰为 \(H_d=\langle\alpha\tau^d\rangle,\ d\in\mathbf F_p\)。

**分歧商及其固定线丛。** 令 \(f:X\to Y_d=X/H_d\)，令 \(t\) 标记 \(y=\zeta^{d+t}\)。沿用互补根 \(z'=G h(x,y)/z\)，有 \((z')^p=D(y)\)，且 \(\alpha z'=z'\)、\(\tau z'=\zeta^{-1}z'\)。取 \(d\) 的非负代表，则 \(z'x^d\) 是 \(H_d\) 不变量，其 \(p\) 次幂为 \(D(y)(1-y^p)^d\)。置 \(s=\zeta^{-d}y\)，除去函数的 \(p\) 次幂后得到
\[
      w^p=c\prod_{t\in\mathbf F_p^\times}(s-\zeta^t)^{n_t},
      \qquad 1\le n_t<p,\quad n_t\equiv-t\bmod p,\quad c\in K^{\times p}.
\]
事实上各一次因子的首项常数之积模 \(p\) 次幂只有符号与 \(\zeta^{-\sum t n_t}=1\)。在 \(Y_d\) 上，\(s=\zeta^t,\ t\ne0\) 的唯一分歧点记为 \(P_t\)，有 \(f^*P_t=\varphi^*Q_{d+t}\)。在 \(s=1\) 上则有 \(p\) 个 \(K\)-点 \(R_i\)，是 \(Q_d\) 上的 \(p\) 个尖点 \(C_i\) 的像。它们满足 \(f^*R_i=pC_i\)，因 \(\alpha\) 在 \((0,\zeta^j,z)\) 上将 \(z\) 乘以 \(\zeta^{-j}\)。这些 \(C_i\) 正是 \(H_d\) 的全部固定点。[互补根与坐标变换，式 (3)](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [甲板作用，§3](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md)

若 \(Z\) 被 \(H_d\) 固定，在代数闭包上线性化其线丛，再由 Hilbert 90 取不变有理截面。截面的除子由自由轨道和上述固定点组成，故 \(Z=f^*W+\sum_i m_i[C_i]\)。以 \(pC_0=f^*R_0\) 调整系数，使 \(\sum_i m_i=0,\ \deg W=0\)。这里 \(W\in J_{Y_d}(K)\)：分歧的素数次覆盖 \(f\) 在几何雅可比上的拉回是单射。否则核中有非零 \(p\) 阶线丛，其循环平展 \(p\) 次覆盖被 \(X\) 支配，因次数相同便与这个分歧覆盖相同，矛盾。于是 \(f^*W\) 在 \(K\) 上有理就足以使 \(W\) 在 \(K\) 上有理。

取 \(j_0\ne d\)，利用 \(x/(y-\zeta^{j_0})\) 的主除子 \(\sum_j Q_j-pQ_{j_0}\)，从 \(E_\nu\) 减去该除子的 \(a_d\) 倍。所得整数系数在 \(j=d\) 恰为零，在 \(j=d+t\) 模 \(p\) 为 \(b_t=a_{d+t}-a_d\)。将这些调整后的整数系数用在 \(P_t\) 上，得到零次除子 \(U\)，且 \(f^*[U]=\Xi_{a,\nu}\)。若 \(pZ=\Xi_{a,\nu}\)，由拉回单射得
\[
                   [U]=pW+\sum_i m_i[R_i]\quad\text{于 } J_{Y_d}(K).
\]

**分歧点的配对。** 任取 \(j,l\in\mathbf F_p^\times,\ j\ne l\)。函数 \((s-\zeta^j)/(s-\zeta^l)\) 的除子为 \(p(P_j-P_l)\)，故在 \(K^\times/K^{\times p}\) 中读取与 \(P_j-P_l\) 的 Tate 配对。\(pW\) 的取值平凡，各 \(R_i\) 的函数值相同且 \(\sum_i m_i=0\)。所以全部这些配对在 \([U]\) 上平凡。

写 \(k=p-3,\ v=e_k[1-\zeta]\in K^\times/K^{\times p}\)，以加法记幂类。Kurihara 的推论 3.8 给出每个奇素数的普通 \(p\) 类群分量 \(A_{p-3}=0\)。因此由逐权圆分单位指数，圆分单位生成权 \(k\) 的整个秩一 \(\mathbf Z_p\) 单位格。该格由 \(1-\zeta\) 的共轭比在权 \(k\) 的投影生成，故 \(v\ne0\)。对 \(t\ne j\) 有 \(e_k[\zeta^t-\zeta^j]=(t-j)^k v\)。对 \(t=j\) 的相交项，以 \(w^a(s-\zeta^j)^b\) 为局部参数，其中 \(a n_j+bp=1\)。\(s-\zeta^j\) 的零阶为 \(p\)，除去参数的 \(p\) 次幂，其首项幂类为 \(-n_j^{-1}\sum_{t\ne j}n_t[\zeta^j-\zeta^t]\)。这是在相交支撑上计算同一配对的局部首项公式；改变参数只乘以 \(p\) 次幂。[Kurihara，推论 3.8，第 230 页](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf#page=9) · [本稿使用的逐权圆分单位指数，(174)](#reflected-divisibility-and-the-original-support) · [循环曲线的函数求值与除法](https://arxiv.org/abs/1204.5803)

因此配对的第 \(k\) 权投影为 \((P(j)-P(l))v\)，其中 \(P(j)=\sum_{t\ne0} b_t(t-j)^k\)。确实对角修正含因子 \(\sum_{t\ne0}n_t(t-j)^k=0\)：取 \(n_t=-t\bmod p\)，各项幂次介于 \(1,p-2\) 之间，其在 \(\mathbf F_p^\times\) 上的和均零。故 \(P\) 在所有非零 \(j\) 上常值；其次数至多 \(p-3\)，必为常多项式。展开得
\[
                \sum_{t\ne0}b_t t^h=0\qquad(0\le h\le p-4).
\]
Vandermonde 矩阵的这 \(p-3\) 行独立，二个向量 \((t)_t,(t^2)_t\) 张成其核。于是存在 \(A,B\in\mathbf F_p\) 使 \(a_j=a_d+A(j-d)+B(j-d)^2\) 对全部 \(j\in\mathbf F_p\) 成立，包括 \(j=d\)。但原有限差分只有 \(\nu+1\) 个非零系数，有至少六个零系数，而 \(a_1=(-1)^\nu\ne0\)。二次多项式不能给出这一组值。这排除了每个 \(H_d\)，证明 (199)。有理除点是否存在，还须在原域检验具有平凡稳定子的情形。

<a id="first-cyclotomic-layer-of-the-division-fibre"></a>

### 9.50 圆分塔中的除点已经出现在第一层

记 \(K_n=\mathbf Q(\mu_{p^n}),\ K=K_1,\ L=K_2,\ K_\infty=\bigcup_{n\ge1}K_n\)。取 §9.48 中有理下降的 Heisenberg 曲线 \(X\)，在本支 \(p\ge37\)。对 (198a) 的 \(\Xi_{a,\nu}\)，乃至任一 \(W\in J_X(K)[p]\)，都有
\[
 \{Z\in J_X(K_\infty):pZ=W\}=\{Z\in J_X(L):pZ=W\},\qquad
 \operatorname{Tr}_{L/K}Z=W\quad\text{对每个这样的 }Z.              \tag{200}
\]
迹是在雅可比群中将 \(p\) 个共轭相加。此式不需要假想费马整数点。

**几何 \(p\) 挠点的伽罗瓦作用。** 令 \(H\) 为 \(X\to\mathbf P^1_{x^p}\) 的 Heisenberg 甲板群，\(I\) 为 \(\mathbf F_p[H]\) 的增广理想。取协变的平展同调 \(T=H_1(X_{\overline{\mathbf Q}},\mathbf F_p)=J_X[p](\overline{\mathbf Q})\)。写 \(\omega\) 为模 \(p\) 圆分特征。则 \(I^jT/I^{j+1}T\) 上的算术作用是 \(\omega^{j+3}\) 的直和，且 \(I^{4(p-1)+1}T=0\)。

删去 \(0,1,\infty\) 后，几何 pro-\(p\) 基本群 \(F\) 自由生成于前两处的惯性元 \(a,b\)。取 \(D=\ker(F\to H),\ z=[a,b]\)。\(D\) 由 \(a^p,b^p,[a,z],[b,z]\) 正规闭生成：将 \(z\) 中心化并令 \(a^p=b^p=1\) 后，已有 \(z^p=[a^p,b]=1\)，由此得到阶 \(p^3\) 的 Heisenberg 群。开覆盖的模 \(p\) 阿贝尔化再取 \(H\)-余不变量即 \(D/(D^p[F,D])\)，各子群均取闭包。补上尖点消去 \(a^p,b^p\) 的惯性类，故 \(T/IT\) 由两个三重交换子的像生成。算术群在 \(F^{\rm ab}\) 上按圆分特征作用，且 \(F\) 的第四降中心子群包含于 \([F,D]\)。所以每个三重交换子在此商有权三。更换提升的基点至多造成甲板作用，在余不变量上平凡。群代数的增广分次由 \(I/I^2\) 生成，后者权一；次数 \(j\) 的部分张量 \(T/IT\) 满射到 \(I^jT/I^{j+1}T\)，便得所述权。[Heisenberg 群的表示，Banerjee–Merel §2.1](https://arxiv.org/pdf/2210.04439#page=4) · [惯性生成元的算术作用，Schneps](https://webusers.imj-prg.fr/~leila.schneps/SchnepsGT.pdf#page=17)

\(H\) 指数为 \(p\)，幂零类为二，换位子群 \(\langle z\rangle\) 的阶为 \(p\)。Jennings 维数在次数一为二、在次数二为一，其余为零。群代数的 Jennings 基元具有权 \(i+j+2k,\ 0\le i,j,k<p\)，而 \(I^m\) 由权至少为 \(m\) 的基元张成。最大权遂为 \(4(p-1)\)。[Jennings 基与维数子群，定理 4.1–4.2](https://link.springer.com/article/10.1365/s13291-022-00249-5)

对 \(M_n=J_X(K_n)[p]\) 取滤过 \(M_n\cap I^jT\)。令 \(\gamma\) 生成 \(\operatorname{Gal}(K_n/K)\)（\(n\ge2\)），置 \(v=\gamma-1\)，\(\Delta\) 为 \(\operatorname{Gal}(K_n/\mathbf Q)\) 中阶 \(e=p-1\) 的驯补群。每个分次嵌入 \(T\) 的相应分次，故 \(v\) 提高滤过。圆分扩张阿贝尔，故 \(v\) 保持各 \(\Delta\) 特征。一个特征只能隔 \(e\) 个次数再出现，从 0 到 \(4e\) 共至多五次，故 \(v^5M_n=0\)。本支 \(6\le\nu\le p-7\)，权 \(\nu\) 只可能在 \(\nu-3+ke,\ 0\le k\le3\) 出现，因此 \(v^4(M_n)_\nu=0\)。

设 \(pZ=W\) 在某个 \(K_n\) 有解，令 \(c=vZ\in M_n\)。展开 \(\gamma^pZ-Z\)，中间系数 \(\binom pi,\ 1\le i<p\) 均为 \(p\) 倍，且 \(pc=0\)；最后一项 \(v^{p-1}c=0\)。故 \(Z\) 被 \(\gamma^p\) 固定，已在 \(L\)。对 \(L/K\) 计算各共轭之和，用 \(\sum_{i=0}^{p-1}(1+v)^i=\sum_{j=0}^{p-1}\binom p{j+1}v^j\)，只余 \(pZ+v^{p-2}c=W\)，得 (200)。

**首层主化的原侧类。** 回到原整数点，记 \(B_b=e_\nu[I_b]_{\{p\}}\in\mathrm{Cl}(K)[p]_\nu\)，取模 \(p\) 前的完整理想类。假定它在第一实层主化，故延拓到 \(L\) 为零。若 \(pZ=\Xi_{a,\nu}\) 在圆分塔中有解，则
\[
 \nu!\,B_b\ \in N_{L/K}\!\left(\mathrm{Cl}(L)[p]_\nu
                     \cap\ker((\gamma-1)^4)\right),\qquad
 \langle\gamma\rangle=\operatorname{Gal}(L/K).                       \tag{201}
\]

取 §9.48 的两个截面 \(\widetilde P_{0,0},O\)，它们在有理下降上均为有理点。在 \(E=K,L\) 上，将两个截面的线丛求值作差，保留完整 \(p\) 主部并投至权 \(\nu\)，记为 \(\varepsilon_E:J_X(E)\to\mathrm{Cl}(E)\{p\}_\nu\)。这两个求值与 \(\Delta\) 等变，拉回与平坦基变换相容。点迹的求值等于理想范数：在逆掉 \(p\) 的模型上，线丛的张量范数与沿截面的限制相容，两截面使垂直项抵消。将 (198a) 的除子直接代入，得到 \(\omega(1+h)^\nu B_b\) 的带符号二项式和，此处 \(\omega\) 取 Teichmüller 提升。因 \(pB_b=0\)，得到完整类群中的等式 \(\varepsilon_K(\Xi_{a,\nu})=\nu!B_b\)。

据 (200) 取 \(Z\in J_X(L)\)，令 \(y=\varepsilon_L(Z)\)。首层主化给 \(py=\varepsilon_L(\Xi_{a,\nu})=0\)，而 \(N_{L/K}y=\varepsilon_K(\operatorname{Tr}Z)=\nu!B_b\)。为证明四次界，取有限正规域 \(M=K_2\mathbf Q(J_X[p^2])\)，其中挠点域使用 \(X\) 的有理下降。\(P=\operatorname{Gal}(M/K)\) 是 \(p\) 群：其在 \(T\) 的每个增广分次上作用平凡，故模 \(p\) 的像是幺幂 \(p\) 群；从模 \(p^2\) 约化至模 \(p\) 的核也是 \(p\) 群，且 \([K_2:K]=p\)。由 Schur–Zassenhaus 定理，在 \(\operatorname{Gal}(M/\mathbf Q)\) 中取 \(P\) 的驯补群，仍记为 \(\Delta\)，它在 \(K_2\) 上诱导原来的补群。可取 \(\gamma\) 的一个提升 \(g\in P\) 与 \(\Delta\) 对易。事实上，令 \(U=\operatorname{Gal}(M/K_2)\)，任一提升对 \(\Delta\) 的共轭与 \(\Delta\) 都是 \(U\Delta\) 中 \(U\) 的补群，因为 \(K_2/\mathbf Q\) 阿贝尔。用 \(U\) 共轭调整提升即可使其正规化 \(\Delta\)；它诱导的共轭在模 \(P\) 的商上为恒等，因而逐元固定 \(\Delta\)。

在整个几何模 \(T\) 上，\(g-1\) 提高增广滤过并保持驯权；同一权的分次相隔 \(e\)，故 \((g-1)T\subseteq I^eT\)。置 \(u=\beta-1\)，取 \(U_0=\varphi^*[Q_2-Q_1]\in J_X(K)[p]\)，于是 \(\Xi_{a,\nu}=u^{\nu-1}U_0\)。取几何点 \(Z_1\in J_X[p^2]\) 满足 \(pZ_1=U_0\)。因 \(g\) 固定 \(K\)，它与 \(u\) 对易，且 \((g-1)Z_1\in T\)。又有 \(Z-u^{\nu-1}Z_1\in T\)，从而
\[
 vZ=(g-1)Z\in u^{\nu-1}T+(g-1)T
             \ \subseteq\ I^{\nu-1}T\qquad(e\ge\nu-1).
\]
因此 \(e_\nu vZ\in(M_2)_\nu\cap I^{\nu-1}T\)。权 \(\nu\) 的首个可能分次 \(\nu-3\) 已跳过，剩下的三个可能分次为 \(\nu-3+e,\nu-3+2e,\nu-3+3e\)。故 \(v^3e_\nu vZ=0\)。由求值的等变性，\(v^4y=\varepsilon_L(v^3e_\nu vZ)=0\)，证明 (201)，并蕴含较弱的 \(v^5y=0\)。若 (201) 失败，整个圆分塔中均无除点；欲依 (198a) 排除可见的整数分支，仍须在 \(K\) 给出除点或由整数坐标另证矛盾。

<a id="ordinary-second-layer-norms-on-the-central-ideal"></a>

### 9.51 原坐标在普通循环 \(p^2\) 次扩张中的范数

保留 (194)–(197) 的第二情形整数起点与两侧类可见的假设。任取满射 \(\psi:G_\rho\to\mathbf Z/p^2\) 所给的普通不分歧循环类域 \(L/K\)，记 \(\bar\psi=\psi\bmod p\)。沿用 (118) 的中央比 \(Q=\beta_1/\bar\beta_1\) 及 \(w^p=Q/O_a\)。则 \(Q\in N_{L/K}L^\times\)。事实上，\(\operatorname{div}Q=p\mathcal J_R\)，其中 \(\mathcal J_R\) 是中央根理想的有向除子。由 (195)，\(R\) 上每颗素的 \(\rho\) 权类都在 \(pG_\rho\)，故在 \(L/K\) 中的剩余次数整除 \(p\)。在不分歧局部扩张中，所有单位都是范数，范数的赋值恰为剩余次数的倍数。因此 \(Q\) 处处是当地范数，由循环扩张的 Hasse 范数定理即得结论。[中央逐素分裂 (195)](#central-odd-splitting-from-two-visible-sides) · [Milne，不分歧扩张的单位范数，命题 III.1.2](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=107) · [Hasse 范数定理，VIII.3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

再设 \(\psi(D)\ne0\)。当 \(D\notin p^2G_\rho\) 时总能如此选取：由 (196)，阶 \(p\) 的 \(D\) 属于 \(pG_\rho\)，故它在某个阶 \(p^2\) 的循环直因子上的投影非零。这包括 \(G_\rho\simeq\mathbf Z/p^2\oplus(\mathbf Z/p)^2\) 的情形。中央带重和 (121) 给出一颗原标记 \(\mathfrak q_c(q)\)，满足 \(p\nmid m_q=v_q(R)\) 且 \(\psi(e_\rho[\mathfrak q_c(q)])\ne0\)。其剩余次数恰为 \(p\)。对每个满足 \(N_{L/K}y=Q\) 的 \(y\in L^\times\)，该处的范数赋值公式给 \(\sum_{\mathfrak P\mid\mathfrak q_c(q)}v_{\mathfrak P}(y)=m_q\)。所以在这颗有效中央标记上方，至少一颗素处的 \(y\) 赋值不被 \(p\) 整除。

仍设 \(\psi(D)\ne0\)。以 \(1\mapsto1/p^2\) 将 \(\mathbf Z/p^2\) 嵌入 \(\mathbf Q/\mathbf Z\)，记 \((\psi,w)\) 为相应的循环代数。它在 \(\operatorname{Br}(K)\) 中的阶为
\[
 \operatorname{ord}(\psi,w)=
 \begin{cases}
 p^2,&\exists\,q\mid R_b:\quad p\nmid v_q(R_b),\
                \bar\psi(e_\rho[\mathfrak q_a(q)])\ne0,\\
 p,&\text{其余情形}.
 \end{cases}                                                         \tag{202}
\]
按算术 Frobenius 的取向，当地不变量为 \(v_{\mathfrak q}(w)\psi(e_\rho[\mathfrak q])/p^2\)。因 \(\operatorname{div}w=\mathcal J_R-\mathcal J_{R_b}\)，上段的中央标记给出阶 \(p\) 的不变量，全部中央不变量均被 \(p\) 消去。只有 \(R_b\) 的原标记及其共轭可能给出阶 \(p^2\)，条件正是式中第一行。全局阶为各当地阶的最小公倍数。由 (197)，任何满足第一行的侧素都具有共同相位 \(\kappa_*\)。(157) 在选定标记检验当地非范数；(202) 则确定这个普通类域上整份原除子的循环代数阶数。[有向原重数 (121)](#capitulation-test-for-the-common-reflected-class) · [异相素的分裂 (197)](#ordinary-splitting-away-from-the-common-phase)

<a id="actual-marked-augmentation-test"></a>

### 9.52 由原标记判定首层范数条件

在 (201) 的第二情形 A 型分支，令 \(L=\mathbf Q(\mu_{p^2})\)、\(A^0=\mathrm{Cl}(K)\{p\}_\nu\)、\(P=\mathrm{Cl}(L)\{p\}_\nu\)。偶权投影给出与实层的识别。取 \(0\ne B_b=e_\nu[I_b]\in A^0[p]\)，假设它模 \(p\) 可见且 \(jB_b=0\)，其中 \(j\) 为理想延拓。写 \(N=N_{L/K}\)、\(I=\tau-1\)、\(N_G=\sum_{i=0}^{p-1}\tau^i=jN\)。沿用 (128) 的根 \(w^p=Q/O_a\)。对每颗 \(q\mid R_a\)，取 \(I_b\) 的原标记 \(\mathfrak q_b(q)\)，再取其上由 \(\eta\equiv-w^{-1}\) 选定的唯一素 \(\mathfrak Q_b(q)\)，其中 \(\eta^p=\zeta\)。这是 (128) 的 \(W_a\) 在原标记上的部分：\(-w-\eta^{-1}=-\eta^{-1}(1+\eta)(1+\eta w)/(1+\eta)\)，前因子为整体单位。上述素在 \(L/K\) 的剩余次数为一。故
\[
       y_0=\sum_{q\mid R_a} v_q(R_a)\,e_\nu[\mathfrak Q_b(q)]_{\{p\}}
          \ \in P,\qquad Ny_0=B_b .
\]
这里保留原重数。若把 \(W_a\) 的全部共轭标记一起取入，其范数为有理理想 \((a)\)，在此权的读数为零。[原相位与选点 (128)–(129)](#weighted-three-edge-capitulation)

由 §9.22，范数给出 \(P/IP\simeq A^0\)。对 \(m\ge1\) 定义
\[
 \Theta_m:A^0/pA^0\longrightarrow I^mP/I^{m+1}P,\qquad
 \Theta_m(\bar b)=I^m y\bmod I^{m+1}P,\quad Ny=b .
\]
此为满射。不同提升之差在 \(IP\) 中；\(N_G\) 杀掉 \(H=IP\)，故 \(H\) 是 \(\mathbf Z_p[\langle\tau\rangle]/(N_G)\simeq\mathbf Z_p[\zeta]\) 模，\(p\) 在该环中是 \(I^{p-1}\) 乘单位。这也证明更换 \(b\) 的模 \(p\) 代表不改取值。对 \(1\le m\le p-1\)，实际候选 \(y_0\) 给出
\[
 \begin{aligned}
 & B_b\in N\bigl(P[p]\cap\ker I^m\bigr)
 \quad\Longleftrightarrow\quad \Theta_m(\bar B_b)=0,\\
 &\Theta_m(\bar B_b)=
  \sum_{q\mid R_a}v_q(R_a)\sum_{h=0}^{m}(-1)^{m-h}\binom mh\,
             e_\nu[\tau^h\mathfrak Q_b(q)]_{\{p\}}\pmod{I^{m+1}P}.
 \end{aligned}                                                        \tag{203}
\]
若右端为零，取 \(z\in P\) 使 \(I^m y_0=I^{m+1}z\)，则 \(y=y_0-Iz\) 满足 \(Ny=B_b,\ I^m y=0\)。又 \(N_Gy=jB_b=0\)，故上述环恒等式作用于 \(y\) 给 \(py=0\)。反向由定义成立。\(\nu!\) 在 \(p\) 处可逆，所以取 \(m=4\) 时左端与 (201) 完全等价。更换原标记上方的相位只改变 \(IP\) 中的项，无法改变 (203) 的取值。

**不可见的非零主化类。** 若 \(0\ne B_b\in pA^0\) 且 \(jB_b=0\)，取 \(b'\in A^0\) 满足 \(pb'=B_b\)，令 \(y=j b'\)。则 \(Ny=B_b,\ Iy=0,\ py=jB_b=0\)。在这个分支，(201) 对理想类的要求总能满足。下段的 \(\Theta_2(\mathcal C(z_\nu))=0\) 只用 (128)–(129)，故“两因子长度均至少二且杯积非零”的严格首步判据对不可见主化类仍成立。把非零杯积认作 \(\bar B_b\) 所张直线则须有可见性。

\(\Theta_m\) 的秩等于 \(H\) 作为 \(\mathbf Z_p[\zeta]\) 模的循环直因子中，\(I\)-长度至少为 \(m\) 的个数。确实，靶等于 \(I^{m-1}H/I^mH\)，每个这样的因子贡献一维。由 \(\Theta_1\) 满射和 \(\dim A^0/pA^0=2\)，因子至多两个。取 \(m=4\)。若长因子为零个，(201) 自动成立；若有一个，恰须 \(\bar B_b\) 在 \(\ker\Theta_4\) 的唯一线上；若有两个，(201) 对可见的 \(B_b\) 失败，排除整个圆分塔中的该除点。(130) 在非零单位范数缺陷下给出至少一个长度 \(p-1\) 以上的因子。(140) 检验的是先模 \(p\) 的 \(P/pP\) 上的对偶提升；(203) 使用完整 \(P\) 的滤过。[单位范数缺陷 (130)](#unit-norm-defect-of-the-capitulating-side) · [对偶条件 (140)](#mixed-label-moment-in-the-first-real-layer)

带重杯积 (129) 有时已能确定核线。按该式后的同余，\(\Theta_1(\mathcal C(z_\nu))\) 是 \(-j(P_a+P_c-P_b)\) 在 \(IP/I^2P\) 中的像。延拓类被 \(I\) 杀掉，故 \(\Theta_2(\mathcal C(z_\nu))=0\)。由 (116)、(131)，\(\mathcal C(z_\nu)\) 属于消去 \(\ell\) 的可见主化线 \(\mathbf F_p\bar B_b\)。若 (129) 非零，便有 \(\Theta_2(\bar B_b)=0\)；上段的修正改用 \(m=2\)，已给出 \(Ny=B_b,\ I^2y=py=0\)。此时 (201) 的理想类条件自动满足。因此，**若 \(H\) 的两个循环因子的长度都至少为二，且 (129) 由原重数计算的杯积非零，两种严格首步不可能同时失败。** 此时 \(\Theta_2\) 从平面满射到平面，单射性与 \(\Theta_2(\mathcal C(z_\nu))=0\) 矛盾；论证不预设 Jacobian 有除点。若 (130) 的单位范数缺陷与 (129) 的杯积均非零，双失败要求两个因子的长度分别至少为 \(p-1\) 和恰为一，因为 \(\Theta_2\) 此时秩至多一。单独判定 \(\Theta_4(\bar B_b)=0\) 只给出 (201) 的理想类原像。

在 \(B_b\) 可见且上述两项读数均非零时，原点还约束完整类群的指数。由 (130) 的证明有 \(N(P^{\langle\tau\rangle})=pA^0\)，故 \(\Theta_1(\bar B_b)\ne0\)：否则 (203) 在 \(m=1\) 给出范数为 \(B_b\) 的不动类。由 (129) 后的同余与非零杯积，\(j(P_a+P_c-P_b)\notin I^2P\)。这里沿用 (128) 的完整阶整除 \(p\) 的类 \(P_i=e_\nu[I_i]_{\{p\}}\)，特别 \(P_b=B_b\)。据 (116)、(131)，\(\ell\) 消去三条边全部原标记，故可取 \(\lambda\in\mathbf Z\) 令 \(U=P_a+P_c-\lambda B_b\in pA^0\)，对另外两条侧类的可见性无额外要求。于是 \(pU=0\) 且 \(jU=j(P_a+P_c-P_b)\notin I^2P\)，所以 \(U\ne0\)。可见的 \(B_b\) 是秩二群 \(A^0\) 的阶 \(p\) 直和项，故 \(A^0\simeq\mathbf Z/p\oplus\mathbf Z/p^d\)，\(d\ge2\)；上述 \(U\) 张成 \(A^0[p]\cap pA^0\)。取阶 \(p^d\) 的 \(g\) 使 \(p^{d-1}g=U\)，再取 \(Ny=g\)。在 \(P/I^2P\) 上，二项展开给 \(N_G=p\)，因为一次项系数 \(\binom p2\) 被 \(p\) 整除且 \(pIP\subset I^2P\)。故 \(p^d y\equiv jU\ne0\bmod I^2P\)。而 \(P/I^2P\to A^0\) 的核 \(IP/I^2P\) 被 \(p\) 消去，因此
\[
                  \exp(P/I^2P)=p\,\exp(A^0).
\]
若底层偶权群为初等阿贝尔群，或首层指数不增长，非零的 (129) 杯积与非零的 (130) 缺陷便已排除双失败。这一排除使用原整数点的理想类，独立于圆分塔中的几何除点。

<a id="forced-mixed-label-lift"></a>

### 9.53 指定混合标签字符的提升

保留第二情形 A 型单侧差双失败的假设。设 \(B_b\) 首层主化且模 \(p\) 可见，(129) 的原重数杯积 \(C=\mathcal C(z_\nu)\ne0\)，取 (131) 的指定字符 \(\ell\)。写 \(M=P/pP\)，以 \(\bar N:M\to A^0/pA^0\) 表示范数。则 \(M\) 作为 \(\mathbf F_p[I]/(I^p)\) 模有两个 Jordan 块，其长度为 \(1,s\)，其中 \(1\le s\le p\)，并有
\[
 \bar B_b\in\bar N(\ker I),\qquad
 (140)\ \Longleftrightarrow\ s\ge3
 \ \Longleftrightarrow\ \dim_{\mathbf F_p}M\ge4.                    \tag{204}
\]
这里的核取在 \(M\) 中。因而在此分支，首层偶权秩至少为四时，(141) 对原整数点成立，无须另设字符可提升。若 (140) 失败，此秩至多为三。

为证，写 \(C=c\bar B_b\)，其中 \(c\in\mathbf F_p^\times\)，并取 \(Ny_B=B_b\)。由 (116) 及 \(\ker\ell=\mathbf F_p\bar B_b\)，有 \(P_a+P_c-\lambda B_b\in pA^0\) 对某个整数 \(\lambda\) 成立。因为 \(jB_b=0\)，得 \(j(P_a+P_c-P_b)\in pP\)，这一步允许该类为零。由 (129) 后的同余，\(cIy_B\equiv-j(P_a+P_c-P_b)\bmod I^2P\)，其中 \(c\) 取任意整数提升。在 \(M\) 中遂有 \(I\bar y_B\in I^2M\)。减去一个 \(I\) 倍元可得到 \(u\in\ker I\)，其范数仍为 \(\bar B_b\ne0\)。由 \(M/IM\simeq A^0/pA^0\) 得恰有两个块。在单个长度 \(s\) 的块中，\(\ker I^k\) 映到余不变量非零当且仅当 \(s\le k\)。故已有一个长度一的块；若另一块长度至少三，则 \(\bar N(\ker I^2)=\mathbf F_p\bar B_b=\ker\ell\)。若两块长度均不超过二，则 \(\bar N(\ker I^2)\) 是整个平面。应用 (140) 的对偶等价式得 (204)。[指定字符及混合标签矩 (140)–(141)](#mixed-label-moment-in-the-first-real-layer)

更一般地，\(\ell\bar N\in\operatorname{im}(I^*)^k\) 的最大 \(k\ge0\) 恰为 \(s-1=\dim_{\mathbf F_p}M-2\)。当 \(s>1\) 时它消去长度一的块并在长块的余不变量上非零，由同一核判据即得；当 \(s=1\) 时 \(I=0\)。

若单位范数缺陷 \(\omega_b\) 也非零，(130) 的证明使另一块长度至少为 \(p-1\)，故 (141) 总适用，且上述最大提升级数至少为 \(p-2\)。此时 \(s=p\) 当且仅当模 \(p\) 延拓 \(\bar j:A^0/pA^0\to M\) 非零，因为 \(\bar j\,\bar N=I^{p-1}\) 且 \(\bar N\) 满射；否则 \(s=p-1\)。这里长度 \(1,s\) 描述 \(M\)，(203) 中的长度描述完整群的子模 \(IP\)。若要用 (141) 给出严格首步，还须证明实际原标记上的两边不同。

<a id="compatible-virtual-norms-of-the-two-edges"></a>

### 9.54 两条原边在同一不分歧域内的相容范数

保留 (195) 的秩六第二情形 A 型及双侧可见、双失败的假设。取 \(E=E_\ell=K(\xi)\)，其中 \(\xi^p=Q\)。由 (118)，\(K(\sqrt[p]{O_a})=E\)，且 \(w^p=Q/O_a\)。以 \(\mathcal J_R,\mathcal J_b\) 表示两份有向根理想，故 \((Q)=\mathcal J_R^p,\ (O_a)=\mathcal J_b^p,\ (w)=\mathcal J_R/\mathcal J_b\)，两份原重数的类均为 \(D\in pG_\rho\)，其阶为 \(p\)。对数域 \(T\) 写 \(V(T)=\{z\in T^\times:(z)=\mathfrak a^p\}/T^{\times p}\)，并记 \(\delta_T[z]=[\mathfrak a]\)。以下元素等式取在乘法群内，两次范数均为**精确范数**。存在 \(y_c,y_a\in E^\times\) 和 \(A\in G_\rho\)，使
\[
 \begin{gathered}
 pA=D,\qquad N_{E/K}y_c=Q,\qquad N_{E/K}y_a=O_a,\\
 [y_c]=[y_a]\in V(E),\qquad \delta_E[y_c]=j_{E/K}A,\qquad
                 \operatorname{ord}(j_{E/K}A)=p.                       \tag{205}
 \end{gathered}
\]
不论 (129) 的杯积是否为零，此构造都可使用。[有向根理想与 \(E_\ell\)](#capitulation-test-for-the-common-reflected-class) · [原重数给出的可除性 (196)](#central-odd-splitting-from-two-visible-sides)

取代表 \(A\) 的分式理想 \(\mathfrak a\)，并选 \(t\in K^\times\) 使 \((t)=\mathfrak a^p/\mathcal J_R\)。由 (87)、(118)，\(\mathcal J_R,\mathcal J_b\) 的每一颗支撑素均在 \(E/K\) 完全分裂。未分裂素处的 \(v(t)\) 是 \(p\) 的倍数，\(w\) 是单位。因 \(E/K\) 循环、次数为 \(p\) 且普通不分歧，局部单位范数满射，局部范数的赋值条件已满足。Hasse 范数定理给出 \(\beta,\eta\in E^\times\)，分别满足 \(N\beta=t,\ N\eta=w\)。取 \(y_c=t\xi/\beta^p,\ y_a=y_c/\eta^p\)。由于 \(p\) 为奇数，\(N\xi=Q\)；又 \((\xi)=j\mathcal J_R\)，故 \((y_c)=(j\mathfrak a/(\beta))^p\)。这给出 (205) 的两个范数及公共根理想类。由 \(p jA=jD=0\) 及 \(N jA=pA=D\ne0\)，该类的阶恰为 \(p\)。[循环扩张的范数定理及原标记](#ordinary-second-layer-norms-on-the-central-ideal)

还可明确这份公共根理想类在野处的限制。由 (173)、(196)，可先选取 \([Q]\) 的原初提升 \(X=Qt^p\)，使 \((X)=\mathfrak a^{p^2}\)，且 \(X\) 在 \(K\) 的唯一野完备化为 \(p^2\) 次幂，再用上述 \(t,\mathfrak a\) 构造。取 \(\sigma\xi=\zeta_p\xi\)，则在 \(V(E)\) 内 \((\sigma-1)[y_c]=[\zeta_p]\ne0\)。野素在 \(E/K\) 完全分裂。其 \(p\) 个上素处，\(t\xi\) 为 \(X\) 的全部 \(p\) 个 \(p\) 次根，从而 \([y_c]\) 的当地幂类恰为 \([\zeta_p^i]\)（\(i\in\mathbf F_p\)）。所以 \(E(\sqrt[p]{y_c})=E(\sqrt[p]{y_a})\) 在一颗野素分裂，在其余 \(p-1\) 颗全分歧；各非野素的赋值均被 \(p\) 整除，故不分歧。事实上，**任何具有同一根理想类 \(jA\) 的虚单位，都至少在 \(p-1\) 颗野素给出分歧的 Kummer 扩张。** 它与 \(y_c\) 相差一个整体单位及一个 \(p\) 次幂。由 (120)，\(E\) 是 CM 域，且其 \(p\) 幂根单位为 \(\mu_p\)；任何整体单位的负部模 \(p\) 次幂都是同一根单位。复共轭在这 \(p\) 个野素上逐一固定，因为它与循环平移交换且阶为二。因此逐处取负部后，当地幂类仍遍历 \([\zeta_p^i]\)，只相差同一个平移。非零的这类定义全分歧圆分扩张；若原幂类不分歧，其负部也必不分歧。[普通原初提升 (173)](#reflected-divisibility-and-the-original-support)

另一方面，若 \(D\notin p^2G_\rho\)，取 (202) 中 \(\psi(D)\ne0\) 的不分歧循环域 \(H_\psi/K\)。对 \(z\in V(H_\psi)\)，有 \(\psi(\delta_K(Nz))=\psi(N\delta_{H_\psi}z)=0\)：上层分式理想的范数在此类域的 Artin 群中为零。因此，对 \((r,s,k)\in\mathbf F_p^3\)，\([Q]^r[O_a]^s[O_b]^k\) 属于 \(N V(H_\psi)\) **当且仅当** \(r+s=0\)。必要性来自 \((r+s)\psi(D)=0\)；反向用 \(Q/O_a=w^p,\ O_b=v^p\)，此时幂类平凡。这个判定允许任意更换底层幂类的代表。\(E\) 与 \(H_\psi\) 在 \(K\) 上线性无交，因为其次数 \(p\) 的子域分别有不同的驯权 \(\nu,\rho\)。对任一 \(z\in V(E)\) 使 \(N[z]=[Q]\)，在 \(EH_\psi/E\) 的 Artin 读数为 \(\psi_E(\delta_E z)=\psi(N\delta_E z)=\psi(D)\ne0\)。故即使在已经构造出 (205) 的域上，\(z\) 也不能再是该复合域的虚单位范数幂类。这解释了两条边在 \(E\) 中的相容范数为何还没有给出底域的严格首步。[检测 \(D\) 的普通类域 (202)](#ordinary-second-layer-norms-on-the-central-ideal)

**在 \(E_\ell\) 上的反射秩判据。** 记 \(j=j_{E/K}\)、\(r_i(E)=\dim_{\mathbf F_p}\mathrm{Cl}(E)[p]_i\)，按 \(\mathrm{Gal}(E/\mathbf Q)\) 的驯补群取权。令 \(U_{\mathrm{ur}}(E)\subset V(E)\) 为在每处都定义不分歧 Kummer 扩张的幂类。野素处允许不分歧而不分裂。底层 \(U_1\) 如 (173)，即 \(K\) 的普通不分歧 \(\rho\) 权根式；此时野素为主，所以也分裂。若两个严格首步均失败，则
\[
 \begin{aligned}
 S&=(jG_\rho)[p]=\langle jA,\ j(G_\rho[p])\rangle,
       &\dim S&=3,\\
 S\cap\delta_E\big(U_{\mathrm{ur}}(E)_\rho\big)
       &=j\delta_K(U_1),&\dim j\delta_K(U_1)&=1,\\
 r_\rho(E)&\ge r_\nu(E)+2. &&
 \end{aligned}                                                        \tag{205a}
\]
特别地，若这个指定不分歧域的反射秩差至多为一，则在底域已有一个严格首步。此推论只需 (195)–(196) 的双侧可见假设，容许 \(C=0\) 及 \(D\in p^2G_\rho\)。

为证，由 (120)，\(\ker(j|_{G_\rho})=\mathbf F_pD\)。因 \(pA=D\)，被 \(p\) 消去的全部延拓类正是 \(S\)；它们由 \(j(G_\rho[p])\) 的两维和另一个独立的 \(jA\) 生成。(173) 的 \(\delta_K(U_1)\) 为二维且含 \(D\)，故延拓后得到一维；不分歧扩张在基变换后仍然不分歧。再选 \(z_0\in V(K)_\rho\) 使 \(\delta_K[z_0]\notin\delta_K(U_1)\)。其在底层野完备化的幂类 \(b\) 非零且分歧：当地不分歧 Kummer 类构成权一的直线，因为不分歧字符在驯共轭下不变，而 \(\mu_p\) 有权一。由 \(\rho\ne1\)，\(b\) 投到模这条直线的商后仍非零。经 \(K\) 的恒等嵌入识别全部 \(p\) 个野完备化，\(z_0\) 在每处给同一个 \(b\)。

在 \(S/j\delta_K(U_1)\) 取 \(jA,j\delta_K[z_0]\) 为基。若系数 \(\alpha,\beta\in\mathbf F_p\) 的组合由普通不分歧根式表示，则该根式与 \(y_c^\alpha z_0^\beta\) 相差一个整体单位及一个 \(p\) 次幂。取复共轭负部后，单位仅贡献同一个 \([\zeta_p]^t\)。复共轭固定每颗野素并保持当地不分歧线，于是以加法记幂类，全部当地类
\[
          (\alpha i+t)[\zeta_p]+\beta b,\qquad i\in\mathbf F_p ,
\]
都须落在不分歧线上。相邻两项之差 \(\alpha[\zeta_p]\) 迫使 \(\alpha=0\)，因为 \([\zeta_p]\) 给出全分歧扩张。将余式投到当地的 \(\rho\) 权，又得 \(\beta=0\)。这个论证只对根理想类取 \(\rho\) 权，不要求未经投影的 \(y_c\) 自身为纯权。由此得所列精确交。最后，\(E\) 为 CM 域，其单位负部模幂只有权一，故 \(\delta_E:V(E)_\rho\to\mathrm{Cl}(E)[p]_\rho\) 是同构。普通类域论和 Kummer 对偶给 \(\dim U_{\mathrm{ur}}(E)_\rho=r_{1-\rho}(E)=r_\nu(E)\)。商中由 \(S\) 得两维，证得秩差。[底层普通主化核 (120)](#capitulation-test-for-the-common-reflected-class) · [底层原初根式 (173)](#reflected-divisibility-and-the-original-support)

<a id="zero-cup-and-the-actual-even-radical"></a>

### 9.55 零杯积时另两条边的完整类与偶权根式

沿用 (131)、(203) 的第二情形总秩六 A 型单侧差整数点。设两种严格首步都失败，\(B_b=P_b\) 模 \(p\) 可见且在第一实层主化。以 \(A^0,P,j,N,I=\tau-1\) 表示底层与首层的普通偶权 \(\nu\) 分量及相应映射，\(\Gamma=\langle\tau\rangle\)。置 \(z_a=e_\nu[\alpha_1(a)],\,z_b=e_\nu[\alpha_1(b)],\,z_c=e_\nu[\beta_1]\in K^\times/K^{\times p}\)，其完整根理想类为 \(P_a,P_b,P_c\)。由 (116)、(131)，有唯一 \(\lambda\in\mathbf F_p\) 使 \(\bar P_a+\bar P_c=\lambda\bar B_b\)。用任意整数提升记
\[
 U=P_a+P_c-\lambda B_b\in pA^0\cap A^0[p],\qquad s=z_a+z_c-\lambda z_b .
\]
在 \(C=\mathcal C(z_b-z_a-z_c)=0\) 分支有
\[
 \begin{aligned}
 &jU\in I^2P,\qquad U\ne0\ \Longrightarrow\
                 \exp(P/I^2P)=\exp A^0,\\
 &U=0,\quad IP\text{ 只有一个非零循环直因子}
          \ \Longrightarrow\quad s=0\quad\text{于 }K^\times/K^{\times p}.
 \end{aligned}                                                       \tag{206}
\]
循环直因子取在 \(\mathbf Z_p[\zeta_p]\) 上，\(s=0\) 给出同一整数点三条指定偶权根式的实际乘法关系。

**完整理想类。** 由 (129) 后的同余及 \(jB_b=0\)，有 \(-jU\equiv\Theta_1(C)=0\bmod I^2P\)。若 \(U\ne0\)，\(B_b\) 是秩二群 \(A^0\) 的阶 \(p\) 直和项，其余因子为阶 \(p^d\) 的循环群，\(d\ge2\)。可取该因子的一个生成元 \(g\)，使 \(p^{d-1}g=U\)。范数识别 \(P/IP\simeq A^0\)，选 \(Ny_g=g,\ Ny_b=B_b\)。在 \(P/I^2P\) 上，群范数 \(jN=p\)，由二项展开和 \(pIP\subset I^2P\) 可知。于是 \(p^d y_g=jU=0,\ p y_b=jB_b=0\) 于此商。两个原像连同被 \(p\) 消去的核 \(IP/I^2P\) 生成整个商，其指数等于其满射像 \(A^0\) 的指数。特别地，若截断指数增长，则零杯积迫使 \(P_a+P_c=\lambda B_b\) 在完整类群中成立。

**由单位确定的核线。** 取底层 \(\nu\) 权单位模 \(p\) 次幂的一维空间的生成元 \(\epsilon\)。有
\[
 \mathbf F_p\,\mathcal C(\epsilon)
    =N(P^\Gamma)/pA^0=\ker\Theta_1\ \subseteq A^0/pA^0.
\]
第一式是 McCallum–Sharifi 命题 6.3 在 \(K(\mu_{p^2})/K\) 的 \(\nu\) 权特化。唯一野素全分歧，故该层与底层普通类域不交；逆掉该素在非平凡偶权不改变单位分量，两域的野素均为主。具体地，单位是元素范数：在未分歧素处单位是当地范数，唯一剩余素的当地符号由乘积公式消失，再用循环扩张的 Hasse 范数定理。写单位为 \(N\alpha\)，则 \(\operatorname{div}\alpha=(1-\tau)\mathfrak B\)；命题 6.2 将单位范数商识别为不动类模延拓类，定理 2.4 将其杯积给为 \(N[\mathfrak B]\) 的模 \(p\) 类（符号不影响所张空间）。\(NjA^0=pA^0\)。第二式由 \(Iy\in I^2P\) 当且仅当 \(y\) 加上某个 \(IP\) 中的元素后成为不动元得到。[McCallum–Sharifi，命题 6.2–6.3](https://arxiv.org/pdf/math/0202161#page=17) · [标记范数映射 (203)](#actual-marked-augmentation-test)

\(\Theta_1\) 满射且定义域为平面；单位线至多给核一维，故 \(IP\) 有一个或两个非零循环直因子。有一个时 \(\mathcal C(\epsilon)\ne0\)。由 (127) 和 \(C=0\) 得 \(\mathcal C(s)=0\)，而 \(\delta(s)=U\)。若 \(U=0\)，根理想正合列使 \(s\) 为单位线上的元，故在这个循环情形中 \(s=0\)，证得 (206)。例如，三条原偶根式线性无关、\(IP\) 循环、且 \(\exp(P/I^2P)>\exp A^0\) 时，零杯积与双失败不相容，因而 (96) 至少给一个严格首步。若 \(A^0\) 为初等阿贝尔群，则 \(U=0\) 自动成立。

若另有 \(B_a\) 可见，(196) 给 \(D\in pG_\rho\)，(118) 使指定奇根式 \(x_\ell\) 的根理想类模 \(p\) 为零。因单位的根理想类也为零，(115) 给 \(\ell(\mathcal C(\epsilon))=0\)。于是 \(\ker\Theta_1\subseteq\ker\ell=\mathbf F_p\bar B_b\)。此包含不要求 \(C=0\)。当 \(IP\) 只有一个循环直因子时，\(\ker\Theta_1\) 必须恰为可见主化线；若这两条由圆分层确定的线不同，双失败矛盾。若相同，(203) 在 \(m=1\) 已给出 \(Ny=B_b,\ Iy=py=0\)。当 \(IP\) 有两个因子时，\(\ker\Theta_1=0\)。这些推论使用第二情形整数起点的反射关系。[三边互反 (115)–(118)](#reciprocity-for-the-cyclotomic-cup-at-the-integral-point) · [中央原重数与奇类 (196)](#central-odd-splitting-from-two-visible-sides)

**单个循环因子时的提升深度。** 在两侧可见的双失败分支，\(IP=0\) 会使平面成为 \(\Theta_1\) 的核，与上述直线包含矛盾。设 \(IP\) 只有一个非零循环因子，记 \(n=\log_p|IP|=v_p(|P|/|A^0|)\)。等式 \(\ker\Theta_1=\mathbf F_p\bar B_b\) 给出的不动类 \(y_b\) 生成 \(P\) 的平凡 \(\mathbf F_p[\Gamma]\) 直和项：将 \(N\) 与一个在 \(B_b\) 取值一的底层模 \(p\) 字符合成，即得等变收缩。写 \(P=\mathbf F_p y_b\oplus P'\)，则 \(P'/IP'\) 通过范数识别为 \(B_b\) 的一个循环补因子，阶记为 \(p^d\)，\(d\ge1\)。Nakayama 引理给 \(P'\) 为循环 \(\mathbf Z_p[\Gamma]\) 模，且 \(IP'=IP\)。所以 \(P/pP\) 有两个 Jordan 块，长为一及 \(h_1=\dim_{\mathbf F_p}(P'/pP')\)。指定字符 \(\ell\) 消去前一块的范数，在后一块的余不变量上非零。由 (204) 证明中的核判据，它的最大提升深度为 \(h_1-1\)。

若 \(n\le p-2\)，则 \(pIP=0,\ I^{p-1}P=0\)，故二项展开直接给 \(jN=p\) 在整个 \(P\) 上成立。延拓在上述底层补因子上单射，因其核恰为 \(\mathbf F_p B_b\)。于是 \(|pP'|=p^d,\ |P'|=p^{d+n}\)，故 \(h_1=n\)。若 \(n\ge p-1\)，则 \(IP/pIP\) 是长 \(p-1\) 的一个块。它映到 \(I(P'/pP')\) 的核被 \(I\) 杀掉，因为 \(h=py\in IP\) 时 \(Ih=pIy\in pIP\)。核至多一维，故 \(h_1\ge p-1\)。综上，在单循环因子情形，即使 \(C=0\)，也有
\[
                 (140)\quad\Longleftrightarrow\quad n\ge3
                 \quad\Longleftrightarrow\quad |P|/|A^0|\ge p^3 .
\]
于是达到这项群阶增长时，(141) 对同一整数点适用。该判据判定指定字符能否提升；(141) 两端在原重数下是否冲突仍属算术问题。[原重数混合等式 (140)–(141)](#mixed-label-moment-in-the-first-real-layer) · [提升深度的核判据 (204)](#forced-mixed-label-lift)

还可判定截断指数增长恰发生在 \(n=1\)。在底层补因子取生成元 \(g\)，则 \(j(p^{d-1}g)\ne0\) 且 \(N j(p^{d-1}g)=0\)，故它张成循环模 \(IP\) 的不动线 \(I^{n-1}(IP)\)。该线在 \(I^2P\) 中当且仅当 \(n\ge2\)。对 \(Ny_g=g\) 有 \(p^d y_g\equiv j(p^{d-1}g)\bmod I^2P\)；另一生成元 \(y_b\) 及核 \(IP/I^2P\) 都被 \(p\) 消去。遂有 \(n=1\) 时 \(\exp(P/I^2P)=p\exp A^0\)，\(n\ge2\) 时两指数相等。特别地，若 \(|P|=p|A^0|\)，则 \(IP\) 自动为长度一；原重数杯积为零即迫使 \(s=0\)。在该最小增长情形，只要三个原偶根式独立，零杯积就给出严格首步。

**原坐标的实子域范数根。** 取模 \(p\) 阶三的 \(t\)，\(F_0=K^{\langle-1,t\rangle}\)，取 \(\lambda\) 的一个整数代表，置 \(f=\beta_1\alpha_1(a)\alpha_1(b)^{-\lambda}\)。在上述 A 型整数点，
\[
 s=0\quad\Longleftrightarrow\quad
 N_{K/F_0}(f)=
 \prod_{i\in\{1,t,t^2\}}
 \frac{\beta_i\bar\beta_i\,\alpha_i(a)\overline{\alpha_i(a)}}
      {(\alpha_i(b)\overline{\alpha_i(b)})^\lambda}
 \ \in F_0^{\times p}.
\]
由 (87) 三条原轨道的全部分量均是普通不分歧根式，故其出现权必须与普通类群中的权按 \(j\mapsto1-j\) 对偶。A 型普通奇权只有 \(\rho,-\rho\)，故原轨道的偶部只可能含 \(\nu=1-\rho,\ 1+\rho\)。权零还可由各轨道全乘积为有理 \(p\) 次幂直接排除。原根式为单位时仍服从同一对偶。这里 \(\rho\equiv1\bmod3\)，两项偶权依次为 \(0,2\bmod3\)。对 \(f\) 先作复共轭范数，再作三阶范数，故所得模幂类在 \(K\) 中恰为 \(6s\)。由于 \([K:F_0]=6\) 与 \(p\) 互素，\(F_0\) 的幂类延拓单射，即得等价式。特别在最小增长和 \(C=0\) 时，上式给出同一整数点的实际乘积根。三阶范数在 \(1+\rho\) 权为零，而指定标签差算子 \(\sigma_t-1\) 在 \(\nu\) 权为零、在 \(1+\rho\) 权可逆。用这个乘积根得到指定范数比的根，仍须控制后一权。[三条原轨道的支撑 (87)](#reflection-at-the-original-cofactor-primes) · [A 型的权表，第 1 节](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

**坐标差处的直接检验。** 若 \(s=0\)，则 \(z_a,z_b,z_c\) 在 \(b^p-c^p\) 的全部上素均是当地 \(p\) 次幂。若再有 \(\lambda\ne1\)，同一结论也覆盖 \(a^p-c^p\) 和 \(a^p-b^p\) 的全部上素。为证，先看非线性差商 \(D_{xy}\) 上的素。(92) 已使两条侧根式 \(z_a,z_b\) 同时在当地为零，由 \(s=0\) 即得 \(z_c=0\)。在线性差素 \(q\) 处，\(q\ne p\) 因原坐标模 \(p\) 为 \(a,-a,0\)。可在每个共轭分子上先算剩余，再作偶权投影：侧分母是有理 \(p\) 次幂；中央分母的 \(\nu\) 权由 (174) 的圆分单位指数消去；\(e_\nu[1+\zeta]=0\) 亦由 \(1+\zeta=(1-\zeta^2)/(1-\zeta)\) 得到。两坐标取相同非零剩余 \(r\) 时，这一边的分子为 \(r(1+\zeta^i)\)，其中 \(1+\zeta^i\) 是当地单位。另一坐标 \(d\) 满足 \((d/r)^p=-2\)；若跨边的分子为零会给 \((d/r)^p=-1\)，故各跨边分子也都是单位。这包括 \(q=2\)。于是在 \(q\mid b-c\) 时，\(z_b=0,\ z_c=z_a\) 于当地幂类群，因 \(s=0\) 得 \(2z_a=0\)。在 \(q\mid a-c\) 时，\(z_a=0,\ z_c=z_b\)，因为分子 \(a+b\zeta^i\equiv\zeta^i(b+c\zeta^{-i})\) 且 \(\nu\) 为非平凡偶权。在 \(q\mid a-b\) 时，\(z_c=0,\ z_a=z_b\)。后两处由 \((1-\lambda)z_b=0\) 得所述附加结论。因而在 \(|P|=p|A^0|\)、双侧可见及 \(C=0\) 的分支，若仅有一颗 \(b-c\) 上素检测到 \(z_a\)，便有严格首步。[非线性差商处的根 (92)](#opposite-sign-cofactor-primes) · [差素处的原根式 (184)](#the-six-points-at-the-original-differences)

<a id="simultaneous-norms-in-the-unramified-compositum"></a>

### 9.56 三个原比在同一不分歧合成域中的范数

保持 (202) 的双侧可见、两种严格首步都失败的假设，在 \(K=\mathbf Q(\zeta_p)\) 取带 \(\psi(D)\ne0\) 的不分歧循环 \(p^2\) 次类域 \(H=H_\psi\)。令 \(E=E_\ell=K(u)\)，其中 \(u^p=Q\)。由 (118)，\(u_a=u/w,\ u_b=v\) 分别满足 \(u_a^p=O_a,\ u_b^p=O_b\)。在 \(T=EH\) 中，\(E/K\) 的 \(p\) 次伽罗瓦群有偶权 \(\nu\)，而 \(H/K\) 唯一的 \(p\) 次子域的伽罗瓦群有奇权 \(\rho\)，故 \(E\cap H=K\)。三份原支撑 \(R,R_b,R_a\) 上的素均在 \(E/K\) 完全分裂。这个结论依 (87)、(118)，不需对 (129) 的杯积作非零假设。

对 \(i=a,b\)，依次取 \(S_a=R_b,\ S_b=R_a\)，令 \(\epsilon_i=1\) 表示存在 \(q\mid S_i\)，使 \(p\nmid v_q(S_i)\) 且 \(\bar\psi=\psi\bmod p\) 检测 \(I_i\) 在 \(q\) 上的有向原标记；否则置 \(\epsilon_i=0\)。则对任意 \(r,s,k\in\mathbf Z\)，
\[
 Q^r O_a^s O_b^k\in N_{T/K}T^\times
 \quad\Longleftrightarrow\quad
 p^{\epsilon_a}\mid s\quad\text{且}\quad p^{\epsilon_b}\mid k .
 \tag{207}
\]
特别地，\(Q\) 在这个 \(p^3\) 次合成域中总是全局元素范数。当 \(\epsilon_a=\epsilon_b=0\) 时，三个原比在同一域中均有范数原像。任何使 \(\epsilon_i=1\) 的侧素都带 (197) 的共同相位。这里用到整数点的原重数，包含其被 \(p\) 整除的情形。[普通循环域检验 (202)](#ordinary-second-layer-norms-on-the-central-ideal) · [相位限制 (197)](#ordinary-splitting-away-from-the-common-phase)

**证明。** 任取 \(y=u^r u_a^s v^k\in E^\times\)，记 \(x=N_{E/K}y=Q^r O_a^s O_b^k\)；\(p\) 为奇数保证各一次根的共轭乘积等于其 \(p\) 次幂。令 \(A=(\psi|_E,y)\in\mathrm{Br}(T/E)\)。扩张 \(T/E\) 不分歧，所以 \(A\) 的当地不变量仅来自 \(y\) 的除子。三份除子分别为中央、\(I_a\)、\(I_b\) 的有向根除子延拓到 \(E\)，支撑分别在 \(R,R_b,R_a\)，彼此不交。对一个原标记 \(\mathfrak q\) 和它在 \(E\) 中的 \(p\) 个上素，当地不变量均等于
\[
 a_{\mathfrak q}=v_{\mathfrak P}(y)\,\psi(e_\rho[\mathfrak q]_{\{p\}})/p^2
 \quad\text{于 }\mathbf Q/\mathbf Z \qquad (\mathfrak P\mid\mathfrak q).
\]
若 \(x\) 为 \(T/K\) 范数，则它为 \(H/K\) 范数，故在每个原标记上都须 \(p a_{\mathfrak q}=0\)，因为 \(v_{\mathfrak q}(x)=p\,v_{\mathfrak P}(y)\)。中央由 (195) 自动满足。两条侧边的这项必要条件分别就是 (207) 中的两项整除。

反过来，假定所有 \(p a_{\mathfrak q}=0\)。取生成元 \(\tau\in\mathrm{Gal}(E/K)\)，把每个有关的分裂轨道编号为 \(\mathfrak P_j=\tau^j\mathfrak P_0\)，\(j=0,\ldots,p-1\)。指定一个 Brauer 类 \(B\) 在这些点的不变量为 \(j a_{\mathfrak q}\)，其余位置为零。每轨道的和为 \(\binom p2a_{\mathfrak q}=0\)，故全局 Brauer 正合列给出 \(B\in\mathrm{Br}(E)\)。这些不变量都是 \(A\) 的当地不变量的倍数，故 \(B\) 在 \(T\) 上分裂。循环扩张的相对 Brauer 群恰由循环代数给出，于是 \(B=(\psi|_E,z)\)，其中 \(z\in E^\times\)。在上述编号下，\((\tau-1)B\) 的不变量为 \(-a_{\mathfrak q}\)，包括 \(j=0\) 的情形。因 \(T/K\) 交换，便有 \((\psi|_E,y\,\tau(z)/z)=0\)。故 \(y\,\tau(z)/z=N_{T/E}Y\) 对某个 \(Y\in T^\times\) 成立。再取 \(E/K\) 范数得到 \(N_{T/K}Y=x\)。这给出 (207)，同时保留了 \(y\) 在三份支撑的原重数。[Milne，VIII §4 定理 4.2、推论 4.3 及例 4.4(a)](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=250)

在 \(E^\times/N_{T/E}T^\times\) 中，\([u]\) 有精确阶 \(p\)；\([u_a]\) 有精确阶 \(p^{1+\epsilon_a}\)。确实，两份不变量的支撑互不相交，且 (121) 在两边的带重和均为 \(\psi(D)\ne0\)，保证各自至少一个不变量非零。侧根 \(v\) 的非零不变量仅能在第三份支撑。因此 \([u],[u_a],[v]\) 生成其各自循环群的直和，其中 \([v]\) 容许为零。即使 (207) 同时给出 \(Q,O_a\) 的范数原像，也不能对 \(u,u_a\) 使用同一个校正因子 \(\tau(z)/z\) 来获得两份 \(T/E\) 范数：两者的商为 \(w\)，它在 (202) 的有效中央素处仍为当地非范数，因为该素在 \(E\) 全裂。

最后，把范数原像的全部有限赋值要求为 \(p\) 的倍数，允许目标乘以 \(K^\times\) 中任意 \(p\) 次幂。对 (207) 的三个原比，存在这样的原像当且仅当 \(p\mid r+s\)。若 \(Q^r O_a^s O_b^k t^p=N_{T/K}Y\) 且 \(\operatorname{div}Y=p\mathfrak A\)，在 \(K\) 中取除子、除以 \(p\) 并取类，得 \(N_{T/K}[\mathfrak A]=(r+s)D\)。理想范数经由 \(H\) 下降，在 \(H/K\) 的 Artin 映射下为零，故 \((r+s)\psi(D)=0\)。反向若 \(p\mid r+s\)，则 \(Q/O_a=w^p,\ O_b=v^p\) 直接给目标的幂类为一。特别是 \(Q\) 的任一幂类代表均无这种范数原像。单靠乘以两侧已知的底域 \(p\) 次幂，无法实现所需的虚单位范数。

<a id="virtual-norm-in-the-detecting-first-layer"></a>

### 9.57 检测域唯一中间层上的精确虚单位范数

取 (207) 中的 \(H_\psi/K\)，以 \(H_0/K\) 表示其唯一的 \(p\) 次中间扩张。其字符为 \(\bar\psi=\psi\bmod p\)，它和 (205) 的 \(E_\ell\) 有不同驯权。写 \(P=\mathrm{Cl}(H_0)\{p\}\)，\(j_0,N_0\) 为 \(H_0/K\) 的延拓与范数，\(I=\sigma-1\)，其中 \(\sigma\) 生成 \(\mathrm{Gal}(H_0/K)\)。在 \(\mathrm{Gal}(H_0/\mathbf Q)\) 中取驯补群以标记权。令 \(x=Q^r O_a^s O_b^k\)，\(r,s,k\in\mathbf Z\)。沿用 (207) 的 \(\epsilon_a,\epsilon_b\)，在完整普通类群中有
\[
 \begin{aligned}
 &\exists\,Y\in H_0^\times:\quad N_0Y=x,\quad
                         \operatorname{div}(Y)\in p\,\operatorname{Div}(H_0)\\
 &\quad\Longleftrightarrow\quad
 p^{\epsilon_a}\mid s,\qquad p^{\epsilon_b}\mid k,\qquad
 \bigl(p\mid r+s\ \ \text{或}\ \ j_0D\in pIP=I^pP\bigr).
 \end{aligned}                                                        \tag{208}
\]
特别地，\(Q\) 本身在这一中间层有精确虚单位范数原像，当且仅当 \(j_0D\in I^pP\)。该判据使用实际的中央类 \(D=[\mathcal J_R]\)，可由另一侧的有向根理想 \(\mathcal J_b\) 取同一个类。若 \(j_0D=0\)，此项立即满足；其他情形还须检验其在完整群中的位置。[两个有向代表 (118)–(121)](#capitulation-test-for-the-common-reflected-class) · [检测域及原重数 (207)](#simultaneous-norms-in-the-unramified-compositum)

**幂类范数。** 因 \(H_0/K\) 循环且不分歧，普通类群上 \(\ker N_0=IP\)，这里将范数限制到 \(p\) 主部。事实上，若分式理想 \(\mathfrak A\) 的范数为主理想 \((h)\)，则 \(h\) 的每个有限赋值都是相应剩余次数的倍数。所有当地单位都是范数，故循环 Hasse 范数定理给 \(h=N_0z\)。除去 \((z)\) 后得到理想范数为一的理想；在每个素轨道上，这种带重和为零的除子属于 \(I\operatorname{Div}(H_0)\)。再取 \(p\) 主部便得所述等式。群范数消去 \(IP\)，故在该子模上 \(\mathbf Z_p[\langle\sigma\rangle]\) 的作用经 \(\mathbf Z_p[\zeta_p]\) 分解，\(p\) 与 \(I^{p-1}\) 相差单位。这证明 \(pIP=I^pP\)。

由 (195)–(196) 取 \(A\in G_\rho\) 使 \(pA=D\)。类 \(j_0 A\) 的范数为 \(D\)，所有范数为 \(D\) 的类构成 \(j_0A+IP\)。此陪集中存在被 \(p\) 消去的类，当且仅当 \(j_0D=pj_0A\in pIP\)。可取这样的类在权 \(\rho\)，因为范数与驯补群作用相容。对任一数域，虚单位幂类到普通 \(p\) 挠类群的根理想映射 \(\delta\) 满射；在 \(K\) 的权 \(\rho\) 上它还是单射，因为全域单位负部模 \(p\) 仅有权一。因此 \([Q]\) 为 \(V(H_0)\) 的范数当且仅当上述类群条件成立：从上层 \(p\) 挠类取虚单位，投到权 \(\rho\)，其范数与 \([Q]\) 有同一根理想类；反向直接取范数原像的根理想。由 \(Q/O_a=w^p,\ O_b=v^p\)，有 \([x]=[Q]^{r+s}\)，给出 (208) 中最后一个条件。[奇权根理想同构 (173)](#reflected-divisibility-and-the-original-support) · [不分歧当地范数与循环 Hasse 范数定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

**精确取值与相容性。** 在 \(H_0/K\) 的惰性素 \(\mathfrak q\) 处，虚单位的范数赋值被 \(p^2\) 整除。中央原素由 (195) 全部分裂，故 \(p^2\mid v_{\mathfrak q}(x)\) 对所有惰性素成立，恰等价于 (208) 中前两项整除。反过来，在这两项成立时，取前段给出的虚单位 \(y\)，使 \(N_0 y=x t^p,\ t\in K^\times\)。在每个惰性素上有 \(v_{\mathfrak q}(t)=v_{\mathfrak P}(y)-v_{\mathfrak q}(x)/p\in p\mathbf Z\)。分裂素没有限制，又由 Hasse 范数定理得 \(t=N_0\beta\)。于是 \(Y=y/\beta^p\) 仍是虚单位，且 \(N_0Y=x\)，证明 (208)。

若 \(j_0D\in I^pP\) 且 \(\epsilon_a=0\)，可将 \(Q\) 和 \(O_a\) 的原像取在同一个上层虚单位幂类中。取 \(N_0Y_c=Q\) 如上。由 \((w)=\mathcal J_R/\mathcal J_b\)，所有惰性素处 \(v_{\mathfrak q}(w)\in p\mathbf Z\)，所以存在 \(\eta\in H_0^\times\) 使 \(N_0\eta=w\)。取 \(Y_a=Y_c/\eta^p\)，即有 \(N_0Y_a=O_a\) 且 \([Y_a]=[Y_c]\)。这里共同的根理想类 \(d=\delta_{H_0}[Y_c]\) 为 \(p\) 挠，且 \(N_0d=D\)。在 \(H_\psi/H_0\) 的相对 Artin 群 \(p\mathbf Z/p^2\) 中，其读数为 \(\psi(N_0d)=\psi(D)\ne0\)；投到权 \(\rho\) 保留该值。故 \(P_\rho\) 必含阶恰为 \(p\) 的循环直和项：该非零读数把 \(p\) 阶元映到阶 \(p\) 商的生成元，给出分裂。即使只要求 \(Q\) 的虚单位范数，这个必要条件也成立。它检验的是不分歧中间层 \(H_0\) 的普通类群。

**检测域首层的类群增长。** 这里的 \(H_0\) 是普通不分歧检测域 \(H_\psi/K\) 的中间层。若 \(Q\) 通过 (208) 且 \(j_0D\ne0\)，则可在 \(P[p]_\rho\) 取实际范数原像的根理想类之投影 \(d\)，使 \(N_0d=D\)。在 \(P[p]\) 上有
\[
                    I^{p-1}d=(1+\sigma+\cdots+\sigma^{p-1})d=j_0D\ne0 .
\]
因此 \(d,\sigma d,\ldots,\sigma^{p-1}d\) 线性独立，在 \(P[p]\) 中生成一个正则 \(\mathbf F_p[\langle\sigma\rangle]\) 直和项。事实上 \(I^p=0\)，这条长度 \(p\) 的链达到最大可能长度；等价地，正则模是该群代数上的内射模。\(H_\psi/H_0\) 的 Artin 字符在链首 \(d\) 上非零。这条链的各次商具有驯权 \((k+1)\rho,\ 0\le k<p\)，因为驯元 \(\delta\) 将 \(\sigma\) 共轭至 \(\sigma^{\omega^\rho(\delta)}\)。特别地，若 \(\dim_{\mathbf F_p}P[p]<p\)，则 \(Q\) 在 \(H_0\) 有精确虚单位范数原像当且仅当 \(j_0D=0\)。此外，(208) 给 \(j_0D=I^{p-1}h\) 对某个 \(h\in IP\) 成立；因 \(Ij_0D=0\)，这个 \(h\) 在完整的 \(\mathbf Z_p[\zeta_p]\) 模 \(IP\) 中生成一个长度恰为 \(p\) 的循环子模。

无论 (208) 是否成立，总有 \(j_0D\in I^2P\)。确实，\(N_0j_0D=pD=0\) 给 \(j_0D\in IP\)。范数将 \(P/IP\) 识别为底层普通 \(p\) 类群的子群；其中没有权零，因为 \([K:\mathbf Q]=p-1\) 与 \(p\) 互素而 \(\mathbf Q\) 的类群为零。在 \(I^kP/I^{k+1}P\) 中，\(I^k\) 将底层权 \(j\) 移至 \(j+k\rho\)：对驯元把 \(\sigma^a-1\) 展开到一次项即得。\(IP/I^2P\) 因而没有权 \(\rho\)，而 \(j_0D\) 正在该权上。更一般地，若 \(j_0D\ne0\)，其第一个非零分次 \(I^kP/I^{k+1}P\) 只可能满足 \(j+k\rho\equiv\rho\bmod(p-1)\)，其中 \(j\in\{\nu,\rho,-\rho\}\) 是秩六 A 型底层实际出现的权。此同余只限制可能的分次位置。这里的滤过属于 \(H_0\) 的普通类群，式 (203) 的 \(I\) 作用于第一实圆分层的类群。

<a id="fixed-unit-for-the-three-edge-product"></a>

### 9.58 三条原边的乘积在底域只差一个固定单位

沿用 (206) 的秩六第二情形、A 型单侧差与双失败假设。设 \(B_b\) 可见且 \(s=z_a+z_c-\lambda z_b=0\)。例如，两侧可见、\(C=0\) 且 \(|P|=p|A^0|\) 时，(206) 已推出这项关系。取 \(\lambda\) 的整数代表，置
\[
 k=1+\rho\bmod(p-1),\qquad
 g_\lambda=\overline{\beta_1}\,\alpha_1(a)\,\alpha_1(b)^{-\lambda}\in K^\times.
\]
令 \(c_k\in F^\times\) 为 (89) 中 \(\theta=e_k[1-\zeta_p]\) 的一个实圆分单位代表。采用该式的三个标量 \(v,x_a,x_b\)，令 \(h=v+x_a-\lambda x_b\in\mathbf F_p\)。则在完整乘法幂类群中有
\[
 [g_\lambda]=h[c_k]\quad\text{于 }K^\times/K^{\times p},\qquad
 K(\sqrt[p]{g_\lambda})=
 \begin{cases}K,&h=0,\\ K(\sqrt[p]{c_k}),&h\ne0.\end{cases}                 \tag{209}
\]
因此，取 \(h\) 的任一整数代表，\(g_\lambda/c_k^h\) 在原域 \(K\) 有 \(p\) 次根，其实范数在 \(F=K^+\) 也有 \(p\) 次根。固定域 \(K(\sqrt[p]{c_k})\) 只依赖 \(p,k\)。

为证，在奇部直接计算
\[
 g_\lambda/\overline{g_\lambda}
    =Q^{-1}O_a O_b^{-\lambda}=(w v_b^{\lambda})^{-p},
 \qquad w^p=Q/O_a,\quad v_b^p=O_b .
\]
因 \(p\) 为奇数，\(g_\lambda\) 的奇权分量全为零。由 (87) 的普通不分歧性、三个共轭轨道的全乘积及 A 型谱，其余可能的分量仅有偶权 \(\nu,k\)。在 \(\nu\) 权上，复共轭固定原类，故该投影为 \(s=0\)；在 \(k\) 权上，(89) 给出 \(h\theta\)。\(\theta\) 有精确阶 \(p\)，由 §9.13 的单位指数和反射维数得到，遂得 (209)。例如，若 \(s_b\) 上一颗素检测到 \(\theta\)，则 (89) 给 \((v,x_a,x_b)=(-1,1,0)\)，所以 \(g_\lambda\) 本身在 \(K\) 开根。若 \(s_a\) 上有检测素，则 \(h=-1-\lambda\)，在 \(\lambda=-1\bmod p\) 时同样开根。两项都是对原点的检验。指定中央实比 \(n_t/n_1\) 对阶三的 \(t\) 开根恰需 \(v=0\)，而 \(h=0\) 只给三个标量的一条等式，尚须从同一整数点分离出中央项。[实际三根式关系 (206)](#zero-cup-and-the-actual-even-radical) · [三个单位系数的逐素取值 (89)](#three-linear-roots-in-type-a)

**从乘积根回到原坐标差的整份理想。** 令 \(\Gamma=\beta_1(b+c\zeta)(a+c\zeta^{-1})\)，\(J=I_c I_b\bar I_a\)。沿用 (98) 中三条差的整份实理想 \(\mathfrak d_j\)；每颗素按它在 \((a-b)(b-c)(a-c)\) 中的原重数计入。只要 (206) 中的完整类 \(U=0\)，就有
\[
 [\mathfrak d_j]=(1+\lambda)B_b\quad\text{于 }\mathrm{Cl}(F)
                \qquad(j\in\mathbf F_p).                            \tag{209a}
\]
确实，各 \(\mathfrak d_j/\mathfrak d_0\) 在 \(F\) 为主且全乘积为有理主理想，所以每个类都被 \(p\) 消去。延拓到 \(K\) 后其类为 \([\bar J]\)；(118) 使 \(J\) 的奇部为零，唯一普通偶权给 \([\bar J]=P_a+P_b+P_c\)。再用 \(U=0\) 及二次延拓在 \(p\) 主部单射，即得等式。因 \(jB_b=0\)，所有这些理想在第一实层同时主化。若 \(\lambda\ne-1\bmod p\)，任取一个在 \(\bar B_b\) 非零的模 \(p\) 字符，每个标签必有一颗被**同一字符**检测且原重数不被 \(p\) 整除的实素。标签两两互素，给 \(p\) 颗相异的实素；对单独 \(b-c\) 所占部分仍须使用 (98)。

若还有 \(s=0\) 且 \(\lambda=-1\bmod p\)，取整数代表 \(-1\)。因 \(a+c=s_b^p,\ b+c=s_a^p\)，有 \(\Gamma=(s_a s_b v_b)^p\,\bar g_{-1}=c_k^h z^p\)，其中 \(z\in\mathcal O_K\)，且 \((z)=J\)。整性来自 \(\Gamma\) 为代数整数而 \(c_k\) 为单位。取 (98) 中的根为 \(z/\bar z\)，则每个 \(\mathfrak d_j\) 在 \(F\) 的一个实际生成元是 \(\zeta^{-j/2}(\bar z+\zeta^j z)\)，半指数在模 \(p\) 意义下解释。该数被共轭固定，且延拓理想正是 \((1+\zeta^j z/\bar z)\bar J\)。改选原根只置换标签。[三差迹及实理想的商，§§2、4](SECOND_CASE_THREE_FACTOR_TRACE_AND_ORIGINAL_ROOT.md) · [原重数关系 (98)](#difference-prime-spans-and-first-division)

<a id="marked-unit-above-the-coordinate-difference"></a>

### 9.59 坐标差指定的素与固定单位的共轭

设第二情形有本原整数点，\(p\mid c\)，普通类群总秩为六，取 A 型及 (98) 的 \(\dim B=1,\ U=W=0,\ V=B\) 分支，\(d=b-c\)。设 (96) 的两种严格首步均失败。记 \(\rho\) 为原奇根式的权，取 \(1,\ldots,p-2\) 中的代表，\(k=\rho+1,\ \nu=p-\rho\) 是不同的非平凡偶权。取 \(K=\mathbf Q(\zeta_p)\)，在固定域 \(L=K(r)\) 中取 \(r^p=2\)，令 \(\sigma r=\zeta_p r\)，\(I=\sigma-1,\ u_*=r-1\)。在 \(L^\times/L^{\times p}\) 中定义 \(m=\min\{j\ge0:I^j[u_*]=0\}\)。更换 \(r\) 只将 \([u_*]\) 换成它的一个共轭，故 \(m\) 只依赖于 \(p\)。

**判据【本稿推导】。** 有
\[
       \rho+1\le m\le p-1.
       \tag{210}
\]
此下界适用于非零侧类在第一实层主化的两种可见性。§9.61 将给出这里的精确值 \(m=p-2>\rho+1\)。

**证明。** \(2\) 在 \(K\) 的任一 \(2\) 上素的赋值为一，故 \(L/K\) 循环、次数为 \(p\)。\(N_{L/K}u_*=1\)，所有共轭均为单位。模 \(p\) 的群环中 \(I^{p-1}=1+\sigma+\cdots+\sigma^{p-1}\)，这给出上界。双失败时 \(\chi_Q\) 在 \(B\) 上非零，\(V=B\) 由 \(d\) 的上素生成，所以至少有一颗 \(\mathfrak q\mid d\) 检测 \(Q\)。有理素 \(q\) 与 \(p\) 互素；若 \(q=2\)，则 \(a\) 偶，(87) 使奇部读数为零。故检测时 \(q\nmid2pabc\)。模 \(\mathfrak q\) 有 \(b=c\)，\((-a/b)^p=2\)。多项式 \(X^p-2\) 在剩余域有 \(p\) 个单根，因此 \(\mathfrak q\) 在 \(L/K\) 完全分裂，恰有一颗 \(\mathfrak P\) 给出指定剩余 \(r\equiv-a/b\)。由 \(b+c=s_a^p,\ a+c=s_b^p\)，先后可知 \(b\) 和 \(r-1\) 在 \(\mathfrak P\) 的剩余域为 \(p\) 次幂。又由 (98)，\(Q/O_a=w^p\)；在该素约化为 \(-\zeta_p^{-1}\)，故 \(\zeta_p\) 在当地也开根。这里所有分母均非零，因为 \(r^p=2\) 而 \((\zeta_p^i)^p=1\)。

取 (88) 的剩余域读数。在全部 \(h\in\mathbf F_p\) 上，
\[
 \psi_{\mathfrak P}(\sigma^h u_*)
    =P_{\alpha(a)}(-h),\qquad
 P_{\alpha(a)}(X)=A X^\rho+D X^\nu+E X^k,\qquad
 2A=\psi_{\mathfrak q}(Q),\quad E=x_a\psi_{\mathfrak q}(\theta).
\]
第一式来自 \(\alpha_i(a)\equiv(r-\zeta_p^i)/(r-1)\) 和 \(\sigma^h u_*=\zeta_p^h(r-\zeta_p^{-h})\)，在 \(h=0\) 两边均为零。权的范围由 (87) 及 A 型谱给出，取 \(P_{\alpha(a)}(1)-P_{\alpha(a)}(-1)\) 即得 \(2A=\psi(O_a)\)。若另有 (206) 的 \(s=0\)，则 \(D=\psi(z_a)=0\)，正是该节的差素结论。将 \(I^j\) 作用于 \(\sigma^h[u_*]\) 后读取，等于对上述函数在 \(h\) 处作 \(j\) 阶前向差分。次数小于 \(p\) 的非零多项式，首次使其恒零的差分阶数为次数加一。由 \(A\ne0\) 得 (210)。[三条原轨道的权 (88)](#reflection-at-the-original-cofactor-primes) · [差素生成的商及实际根 (96)–(98)](#one-residual-difference-and-its-weighted-ideals)

**从固定单位的读数恢复原标记。** 固定一颗检测 \(Q\) 的 \(\mathfrak q\mid b-c\)。任取一个剩余根 \(R^p=2\)，以 \(H_R\in\mathbf F_p[X]\) 表示次数小于 \(p\)、在所有 \(h\in\mathbf F_p\) 取值 \(\psi(\zeta_p^h R-1)\) 的唯一多项式。则下式有唯一解 \(h_0\)，且
\[
 H_R(h_0)=H_R'(h_0)=H_R''(h_0)=0,\qquad
 \zeta_p^{h_0}R=-a/b\bmod\mathfrak q.                         \tag{210a}
\]
在原标记，三个可能的正次数 \(\rho,\nu,k\) 都至少为六，所以零是至少六重的根。该多项式非零，因为 \(2A=\psi(Q)\ne0\)，且至多三个单项式。设非零项次数为 \(d_1,\ldots,d_s\)，\(s\le3\)。若在非零点有三重零，取零至 \(s-1\) 阶导数，适当乘以该点的幂，系数矩阵的行是 \(d_j\) 的首一降阶乘多项式。其行列式是非零的 Vandermonde 行列式，因为次数模 \(p\) 各异。这与非零系数矛盾。更换 \(R\) 只平移多项式，故指定标记唯一。若 (206) 的 \(s=0\)，该多项式在原标记只有 \(\rho,\rho+1\) 两个可能次数，\(\rho\) 次项非零。于是首一最大公因式恰为 \(\gcd(H_R,H_R')=(X-h_0)^{\rho-1}\)。恢复的剩余根在 \(\mathbf F_q\) 中，唯一 Hensel 提升为 \(R_q\in\mathbf Z_q\) 满足 \(R_q^p=2\)。又 \((-a/b)^p-2=(c/b)^p-1\)，两次分解幂差的另一因子都是 \(q\) 进单位，故 \(v_q(a+bR_q)=v_q(b-c)\)。这样在不知道标记时，仅由该素的固定单位读数便能选出须承载全部原重数的那一个根。

**指定素的原重数。** 在 \(L\) 中记 \(\xi_b=a+br,\ \xi_c=a+cr,\ D_{bc}=(b^p-c^p)/(b-c)\)。两范数分别为 \(dD_{bc},-dD_{bc}\)，且 \(\xi_b-\xi_c=dr\)。因此有整理想分解
\[
       (\xi_b)=\mathfrak A\mathfrak B,\qquad
       (\xi_c)=\mathfrak A\mathfrak B',
\]
其中 \(\mathfrak A\) 支撑在 \(d\) 上，\(\mathfrak B,\mathfrak B'\) 支撑在 \(D_{bc}\) 上并互素。事实上 \(d,D_{bc}\) 互素，因为共有素必须为 \(p\)，而 \(p\nmid dD_{bc}\)。对每一颗 \(\mathfrak q\mid d,\ q\ne2\)，两个因子都只在同一颗指定素 \(\mathfrak P\) 消失，赋值均为 \(v_q(d)\)，由完全分裂和范数得出。若 \(2\mid d\)，则 \(b,c\) 奇、\(a\) 偶，\(v_2(b^p-c^p)=v_2(a^p+2b^p)=1\)。在 \(K\) 的每颗 \(2\) 上素，\(X^p-2\) 为 Eisenstein 多项式，\(r\) 是 \(L\) 的当地均匀元，两个因子的赋值均为一。每个 \(\sigma^h u_*\) 在这里约为 \(-1\)，是当地 \(p\) 次幂。

对 \(\mathfrak q\mid D_{bc}\)，有 \(c/b\equiv\zeta_p^j,\ j\ne0\)。\(-a/b\) 与 \(-a/c\) 是 \(2\) 的两个不同的 \(p\) 次根，分别指定 \(\mathfrak B,\mathfrak B'\) 中各一颗素，重数均为 \(v_q(D_{bc})\)。在前一颗素上，\(\alpha_i(a)\equiv(r-\zeta_p^{j+i})/(r-\zeta_p^j)\)。由 (92)，侧因子与 \(1+\zeta_p^j\) 均在当地开根，\(b+c\) 和 \(a+c\) 的整数根遂依次给出 \(b\) 和 \(r-\zeta_p^j\) 的当地根。于是所有 \(r-\zeta_p^i\) 都在当地开根。在后一颗素上换成 \(\zeta_p^{-j}r\) 的剩余即可，因 \(q\equiv1\bmod p^2\)，\(\zeta_p\) 亦为当地幂。这说明在上述两主理想的支撑上，固定单位共轭的非零读数只能来自 \(d\) 的指定奇素，并保留其原重数。分解给出 \([\mathfrak A]=-[\mathfrak B]=-[\mathfrak B']\) 于 \(\mathrm{Cl}(L)\)；逐标签的 \(\mathfrak d_{j,bc}\) 仍须另行控制。[差商素的分裂与当地根 (92)](#opposite-sign-cofactor-primes)

<a id="weighted-quotient-of-the-three-differences"></a>

### 9.60 三条差的原重数在底层循环商中的关系

**在整循环商中单独读取 \(b-c\) 的原重数【本稿推导】。** 沿用 (131)、(206) 的第二情形总秩六 A 型单侧差整数点，假设两个严格首步都失败，侧类 \(B_b\) 模 \(p\) 可见且在第一实层主化。以下的理想均取在 \(F=K^+\)。写 \(A^0=\mathrm{Cl}(F)\{p\}_\nu\)，取循环商 \(T=A^0/\langle B_b\rangle\)，记 \(|T|=p^d\)。事实上 \(A^0/pA^0\) 维数为二，阶 \(p\) 的 \(B_b\) 在其中非零。取一个模 \(p\) 字符在 \(B_b\) 上取值一，即给出到 \(\langle B_b\rangle\) 的收缩；补因子模 \(p\) 为一维，故为循环群，\(d\ge1\)。由 (131)，\(T/pT\) 的非零字符拉回 \(A^0\) 后恰给出检测原奇根式的那条字符线 \(\mathbf F_p\ell\)。

对每颗实素 \(\mathfrak p\) 写 \(x_{\mathfrak p}\) 为 \(e_\nu[\mathfrak p]_{\{p\}}\) 在 \(T\) 中的像。对 \(q\mid(a-b)(a-c)\)，置 \(n'_q=v_q((a-b)(a-c))\)。定义
\[
 T'=T/\langle n'_q x_{\mathfrak p}: q\mid(a-b)(a-c),\ \mathfrak p\mid q\rangle,
 \qquad |T'|=p^e .
\]
这是 \(T\) 中逐素消去这两条差的带重贡献所给的最大商。由 (97) 及 \(U=W=0\)（此处指 (97) 的两个差素张成空间），\(\ell\) 在这些实素上均为零；从 \(F\) 向 \(F_0\) 取范数的识别在该权上只差一个单位倍数。因此 \(x_{\mathfrak p}\in pT\)，且 \(1\le e\le d\)。对非零 \(x\in T\)，令 \(v_T(x)=\max\{k:x\in p^kT\}\)，约定 \(v_T(0)=+\infty\)。在每颗有理素 \(q\) 上任择一颗 \(\mathfrak p_q\)，即得
\[
 e=\min\bigl(\{d\}\cup
   \{v_p(n'_q)+v_T(x_{\mathfrak p_q}):q\mid(a-b)(a-c)\}\bigr).
\]
因为共轭实素的 \(\nu\) 权类仅相差 Teichmüller 单位倍数，这个数与选择无关。

记 \(\pi':A^0\to T'\) 为商映射，\(\bar x_{\mathfrak p}\) 表示 \(x_{\mathfrak p}\) 在 \(T'\) 中的像。沿用 (98) 的实际标签理想，设
\(Y_{qj}=v_q(b-c)\sum_{\mathfrak p\mid q,\ \mathfrak p\mid\mathfrak d_j}\bar x_{\mathfrak p}\)。
对 (206) 的完整类 \(U=P_a+P_c-\lambda B_b\)，有
\[
 \sum_{q\mid b-c}Y_{qj}=\pi'(U)\quad(j\in\mathbf F_p),\qquad
 U=0\ \text{或}\ e<d\quad\Longrightarrow\quad\pi'(U)=0 .           \tag{211}
\]
为证，(209a) 的理想计算在代入 \(U=0\) 以前给
\(e_\nu[\mathfrak d_j]_{\{p\}}=(1+\lambda)B_b+U\)。
每颗实素只进一个标签；三差均素于 \(p\)，故 \(\mathfrak p\mid q\) 在每条有理差中有与 \(q\) 相同的赋值。即使同一 \(q\) 整除多条差，其贡献也可分成 \(v_q(b-c)\) 与 \(n'_q\) 两份。取 \(\pi'\) 后第二份逐素为零，就得到等式。又 \(pU=0\)，循环群 \(T\) 的阶 \(p\) 子群是 \(p^{d-1}T\)，当 \(e<d\) 时映到零。由 (206)，两侧可见、\(C=0\) 且 \(|P|=p|A^0|\) 时，总有 \(U=0\)，对 (206) 确定的 \(\lambda\)，(211) 的右端为零。

若一个标签中非零的 \(Y_{qj}\) 仅有一颗有理素达到最低的 \(p\) 进阶，而右端为零，则在这一阶模下一阶所得之和非零，与 (211) 矛盾。因此在所述假设下，原实比或中央比至少有一个给出 (96) 的严格首步。右端尚未确定为零时，同一判据适用于最低阶小于 \(e-1\) 的情形，因为 \(\pi'(U)\in T'[p]\)。这里必须先在同一有理素上按实际标签合计全部实素，再比较阶。当 \(e\ge2\) 时，此判据也能使用原重数被 \(p\) 整除的检测素。若每个标签的低阶项都抵消，或这些原重数已经消去全部共轭小计，这条等式仍容许双失败。

**跨标签的割与桥。** 记 \(u=\pi'(U)\in T'[p]\)。取二分图，一侧为全部 \(p\) 个标签 \(j\)，另一侧为 \(q\mid b-c\) 的有理素，至少纳入所有 \(Y_{qj}\ne0\) 的边。计算前也可以选一个较大的候选图，其中实际读数为零的边仍赋值零。对顶点集 \(S\) 记 \(m_S\) 为其中的标签数。则有
\[
 \sum_{\substack{j\in S,\ q\notin S}}Y_{qj}
  -\sum_{\substack{j\notin S,\ q\in S}}Y_{qj}
      =m_Su .                                                        \tag{211a}
\]
事实上，每一行的和由 (211) 等于 \(u\)。每一列的和是 \(v_q(b-c)\) 乘以 \(q\) 上全部实素类之和在 \(T'\) 中的像。由于 \(q\ne p\) 且 \((q)\) 为主，这一列和为零。将 \(S\) 内标签的行和相加，再减去 \(S\) 内有理素的列和，内部边的读数恰消去，给出 (211a)。

若标签分属两个或更多连通分量，取含 \(1\le m_S<p\) 个标签的一个分量，割的左端为零，故 \(u=0\)。若还有 \(e=d\)，则 \(T'=T\)，所以 \(U\in\langle B_b\rangle\)。由 (206) 前 \(U\) 的定义，\(U\in pA^0\)，而阶 \(p\) 的直和项 \(\langle B_b\rangle\) 与 \(pA^0\) 的交为零。于是 \(U=0\)，可直接用 (209a) 确定所有完整标签类。这里无需预设杯积或首层群阶增长。也可仅凭剩余次数检查这一条件。令 \(f_q^+\) 为 \(q\) 在 \(F/\mathbf Q\) 中的剩余次数，\(g=[F:\mathbf Q]\)。每颗可能含非零项的 \(q\) 至多接触 \(g/f_q^+\) 个标签；若对这些 \(q\) 的 \(\sum_q(g/f_q^+-1)<p-1\)，它们不能把 \(p\) 个标签连成一体，因为每加入一颗素至多合并 \(g/f_q^+-1\) 对原分量。

设边 \((q,j)\) 为桥，删边之后取含标签端 \(j\) 的连通分量 \(S\)。这时 (211a) 给 \(Y_{qj}=m_Su\)；若取含有理素端 \(q\) 的分量，则 \(Y_{qj}=-m_Su\)。因而任何阶大于 \(p\) 的桥读数都与双失败矛盾，各桥还须给同一 \(u\) 的指定倍数。当 \(U=0\) 或 \(e<d\) 时，每条桥的读数均为零。在仅保留非零读数的图中，每条边因而都必须位于一个圈上。

<a id="exact-length-of-the-fixed-unit-module"></a>

### 9.61 固定单位模的精确长度

设 \(p>7\) 为素数，\(K=\mathbf Q(\zeta_p)\)，且普通类群满足 \(\mathrm{Cl}(K)\{p\}_{-2}=0\)。第二情形总秩六的本支满足此条件，因为 A 型唯一偶权 \(\nu\equiv0\bmod6\)，而 \(-2\equiv4\bmod6\)。取 \(r^p=2,\ M=K(r),\ \tau r=\zeta_p r,\ I=\tau-1\)，在 \(M^\times/M^{\times p}\) 中写 \(u=[r-1]\)，并令 \(U_M=\mathbf F_p[I]u\)。权按固定 \(r\) 的驯补群取。单独的域论结论不需要费马整数点。记 \(\operatorname{res}\) 为从 \(K\) 到 \(M\) 的限制，有
\[
 \begin{aligned}
 I^{p-2}u&=0,\\
 I^{p-3}u&=\tfrac7{16}\operatorname{res}
                \sum_{i=1}^{p-1}i^2[1-\zeta_p^i]\ne0,\\
 U_M&\simeq\mathbf F_p[I]/(I^{p-2}).
 \end{aligned}                                                        \tag{212}
\]

为证，给 \(t=2,-1\) 选择 \(s^p=t\)，在 \(M\) 的幂类中写 \(L_j(t)=\sum_{i\in\mathbf F_p}i^j[1-\zeta_p^i s]\)，\(j=0,1,2\)，零次权重均为一。先用 \(s=r,-1\)。乘积给 \(L_0(2)=[-1]=0,\ L_0(-1)=[2]=0\)。记 \(L_j(1)=\sum_{i\ne0}i^j[1-\zeta_p^i]\) 于 \(K\)，只取 \(j=1,2\)。复共轭在 \(L_1(1)\) 上取负，由 \(1-\zeta_p^{-i}=-\zeta_p^{-i}(1-\zeta_p^i)\) 及 \(\sum i^2=0\bmod p\) 又知它固定该元，故 \(L_1(1)=0\)。用 \(1+\zeta_p^i=(1-\zeta_p^{2i})/(1-\zeta_p^i)\) 换标得到
\[
 L_j(-1)=(2^{-j}-1)\operatorname{res} L_j(1),\qquad j=1,2.
\]

对 \(G_M=\operatorname{Gal}(\overline{\mathbf Q}/M)\) 使用 Nakamura–Shiraishi 的定义 4.1，令 \(\ell=p,\ n=1\)。每个 \(\sigma\in G_M\) 固定 \(\zeta_p\) 及 \(t\) 的所有 \(p\) 次根，因此 \(\widetilde\chi_{j+1}^{\,t}(\sigma)\bmod p\) 正是 \(L_j(t)\) 的 Kummer 读数，根的编号初按原文的路径选取。改变 \(s\) 只平移指标，一次矩的改变量是零次矩的倍数。原文式 (30) 取 \(t=2\)，其右端因 \(\chi(\sigma)\equiv1\bmod p\) 为零，两个底层 Kummer 字符 \(\rho_2,\rho_{-1}\) 亦均模 \(p\) 为零，遂得 \(L_1(2)=-L_1(-1)=0\)。现在两点的零次与一次矩都为零，二次矩在平移下亦不变。在原文式 (32) 取 \(t=2\)，三个自变量是 \(2,-1,2\)。其中的 \(\widetilde\chi_2^{\,2}\) 已为零模 \(p\)，其余修正项均含 \(\rho_{-1}\)。标准切向终点 \(\overrightarrow{10}\) 的三阶 Soulé 字符，在第一有限层给 \(\operatorname{res}L_2(1)\)，指标零的指数为零。因此由对所有 \(\sigma\) 的等式及 Kummer 单射得
\[
 2L_2(2)+L_2(-1)=\operatorname{res}L_2(1),
 \qquad L_2(2)=\tfrac78\operatorname{res}L_2(1).
\]
[Nakamura–Shiraishi，定义 4.1 与式 (30)、(32)](https://arxiv.org/pdf/2210.17182#page=10)

因 \([-1]=0\)，有 \(\tau^i u=[1-\zeta_p^i r]\)。在 \(\mathbf F_p[\langle\tau\rangle]\) 展开二项式，\(I^{p-2}\) 与 \(I^{p-3}\) 的 \(\tau^i\) 系数分别为 \(-(i+1)\) 与 \((i+1)(i+2)/2\)，包括末尾为零的项。因此前者杀去 \(u\)，后者作用于 \(u\) 得 \(L_2(2)/2\)。底域中 \(L_2(1)=(p-1)e_{-2}[1-\zeta_p]\)。在非平凡偶权 \(-2\)，这一投影张成圆分单位的相应分量，因为圆分单位由 \((1-\zeta_p^a)/(1-\zeta_p)\) 及单位根生成，且可取 \(a^{-2}\ne1\bmod p\)。该权的全体单位模 \(p\) 为一维，由 \(\mathrm{Cl}(K)\{p\}_{-2}=0\) 及 Gras 逐字符指数公式，圆分单位生成此维。限制核为零权直线 \(\mathbf F_p[2]\)，故 \(L_2(1)\) 在 \(M\) 仍非零。因 \(p>7\)，得到 (212)。[Greither 对 Gras 圆分单位指数公式的证明](https://numdam.org/articles/10.5802/aif.1299/)

回到第二情形的检测域 \(E_\ell=K(\sqrt[p]{Q})\)。\(U_M^{\langle\tau\rangle}\) 的唯一固定线由 (212) 的二次矩张成，权为 \(-2\)。另一方面，\(\operatorname{res}[Q]\) 是非零的 \(\tau\)-固定根式，权 \(\rho=1-\nu\) 为奇。因此 \(M(\sqrt[p]{U_M})\cap E_\ell M=M\)。在 \(M\) 上，切博塔廖夫定理允许在 \(E_\ell M/M\) 指定非平凡 Frobenius，同时在这个固定单位模上指定任意线性泛函。此独立性判定了两域的分裂条件；要排除单侧差整数点，仍须使用真实差素和它们在各标签中的原重数。

**固定域的读数与任意原重数相容。** 沿用 (210) 的 A 型单侧差双失败假设。设 \(m=p-2>\rho+1\)，任取 \(A\in\mathbf F_p^\times\)。存在无穷多个有理素数 \(q\) 在 \(L/\mathbf Q\) 完全分裂，各有一颗指定素 \(\mathfrak P\)，使得在 \(\mathfrak q=\mathfrak P\cap K\) 及 \(\mathfrak P\) 的共同剩余域有
\[
 \begin{aligned}
 &\psi_{\mathfrak q}(Q)=2A,\qquad
 \psi_{\mathfrak q}(z_a)=\psi_{\mathfrak q}(z_b)
   =\psi_{\mathfrak q}(z_c)=\psi_{\mathfrak q}(\theta)=0,\\
 &\psi_{\mathfrak q}(\zeta_p)=\psi_{\mathfrak q}(p)
    =\psi_{\mathfrak q}(1-\zeta_p^i)=0\quad(i\ne0),\qquad
 \psi_{\mathfrak P}(r-\zeta_p^i)=A i^\rho\quad(i\in\mathbf F_p).
 \end{aligned}                                                   \tag{212a}
\]
这里用算术 Frobenius 及 \(\zeta_p\) 标定 \(\psi\)。原点的 \((\beta_i,\alpha_i(a),\alpha_i(b))\) 在这些素的读数为 \((A i^\rho,A i^\rho,0)\)。

为证，写 \(W_*=\mathbf F_p[\sigma][u_*]\)，在 \(K^\times/K^{\times p}\) 中取由三个原轨道及 \([Q],[\zeta_p],[p],[1-\zeta_p^i]\ (i\ne0)\) 张成的驯群稳定空间 \(H\)。\(H\) 限制到 \(L\) 的核包含于 \(\mathbf F_p[2]\)，因为 \(L/K\) 是 \(2\) 定义的次数 \(p\) 的 Kummer 扩张。因此 \([Q]\) 的非零 \(\rho\) 权类仍非零。在 \(\mathrm{res}\,H\) 上取泛函，在 \([Q]\) 取 \(2A\)，在所有异于 \(\rho\) 的权取零。三个原轨道的奇部为 \([Q]/2,[Q]/2,0\) 的共轭。又 \(1-\zeta_p^i\) 与其复共轭的比为 \(-\zeta_p^i\)，故这些类的奇部仅可能有权一。上述泛函遂给出全部底层读数。

在 \(W_*\simeq\mathbf F_p[I]/I^m\) 上令另一泛函在 \(\sigma^h[u_*]\) 取 \(A(-h)^\rho\)。它定义良好，因为这个多项式的每个 \(m\) 阶差分均为零。又因 \(\rho<m-1\)，在 \(I^{m-1}[u_*]\) 取零。交集 \(W_*\cap\mathrm{res}\,H\) 包含在 \(\sigma\) 不动线 \(\mathbf F_p I^{m-1}[u_*]\) 中。固定 \(r\) 的驯补群在该线上按权 \(m-1=p-3\) 作用，与奇权 \(\rho\) 不同，故底层泛函在交集也为零。两个泛函因而延拓到两空间之和。给这个和的代表开 \(p\) 次根所成的 \(L\) 上扩张对 \(\mathbf Q\) 正规，因为该和在 \(\mathrm{Gal}(L/\mathbf Q)\) 下稳定。Kummer 对偶实现所取泛函为一个固定 \(L\) 的自同构。Chebotarev 定理给出无穷多避开任意预设有限集的有理素及其上素，使算术 Frobenius 恰为这个自同构。它们满足 (212a)，其中 \(\psi(\zeta_p)=0\) 还给 \(q\equiv1\bmod p^2\)。

这些读数容许任意指定的正重数 \(n\)。略去 \(2,3,p\)，在 \(\mathbf Z_q\) 取 \(b'=1,\ c'=1+q^n\)，由 Hensel 引理唯一取 \(a'\equiv-r\) 满足 \((a')^p+(b')^p+(c')^p=0\)。则 \(v_q(b'-c')=n\)；\(b'+c',a'+c',p(a'+b')\) 的剩余分别为 \(2,1-r,p(1-r)\)，均在当地开根。将这组当地坐标代入三个原轨道的公式，(212a) 给出同样的三组读数，其中第三组用 \(1+\zeta_p^i=(1-\zeta_p^{2i})/(1-\zeta_p^i)\)。在这组坐标上 \(O_b\) 及 \(Q/O_a\) 分别约为 \(\zeta_p,-\zeta_p^{-1}\)，也有当地根。任取其根的乘积 \(\gamma\)，由三因子迹恒等式及 \(\Gamma,\bar\Gamma,a'-b',a'-c'\) 均为单位，得 \(v_q(1+\gamma^p)=n\)。因此恰有一个 \(1+\zeta_p^j\gamma\) 的赋值为 \(n\)，其余均为零。乘 \(\gamma\) 以 \(\zeta_p\) 循环置换标签，换选 \(r\) 时相应共轭所标的上素。这里的根选择与重数只在一颗素的完备化中实现。所得素可以避开原整数点的 \(d\)；把这些当地实现用于原点各素之间的关系，还须控制同一个全局根所定的标签及相应理想类。

<a id="marked-ideals-with-original-multiplicities"></a>

**把 (211) 的每个标签放回同一对主理想。** 取 \(r\) 为实根，在 \(L_0=F(r)\) 定义整理想
\[
 \mathfrak a_j=(a+br,\ a+cr)+\mathfrak d_j\mathcal O_{L_0},
 \qquad N_{L_0/F}\mathfrak a_j=\mathfrak d_{j,bc}.             \tag{212b}
\]
括号为两元素生成的理想，理想和在每颗素取赋值的最小值。由于 \(X^p-2\) 在 \(F\) 的 \(2\) 上素为 Eisenstein 多项式，\([L_0:F]=p\)。在奇素 \(\mathfrak p\mid b-c\)，\(X^p-2\) 有单根 \(-a/b\)，恰有一颗对应的剩余次数一的上素。由 (210) 后的范数计算，两元素在该处的赋值都是 \(v_q(b-c)\)。在别的上素不能同时消失，因为两者相差 \((b-c)r\)，而在 \(2\) 上只有 \(2\mid b-c\) 时两者才同时消失，此时全分歧、剩余次数一、两赋值均为一。加入 \(\mathfrak d_j\mathcal O_{L_0}\) 后，只保留属于该标签的素的全部差重数。这就得到 (212b)。在检测 \(Q\) 的奇素，(210a) 还可从固定单位确定上素。特别地，(211) 的左端就是 \(\pi'(e_\nu[N_{L_0/F}\mathfrak a_j]_{\{p\}})\)。所需的全局问题已落在同一对元素 \(a+br,a+cr\) 与实际标签理想的逐项公因子上。

实际的取剩余映射还给出 \(\mathcal O_F/\mathfrak d_{j,bc}\simeq\mathcal O_{L_0}/\mathfrak a_j\)，其中 \(r\) 对应于 \(-a/b\)。在奇素上，所选上素的完备化就是底层完备化；在 \(2\) 上，需取的原重数为一且剩余域相同。由中国剩余定理可对整个标签同时取此同构。

<a id="cyclotomic-quotient-and-divisible-odd-radicals"></a>

### 9.62 原奇根式在实圆分塔中的全部提升

沿用 (173)、(196) 的权 \(\nu=1-\rho\)。令 \(K=\mathbf Q(\mu_p)\)，\(C_s=\mathbf Q(\mu_{p^s})\)，\(P_s=\mathrm{Cl}(C_s^+)\{p\}_\nu\)（故 \(P_1=A^0,\ P_2=P\)）。选取圆分塔的生成元 \(\tau\)，使其在根单位上的作用为 \(\kappa(\tau)=1+p\)。写 \(U_s\) 为 \(K^\times/K^{\times p^s}\) 的 \(\rho\) 权中所有有限赋值均被 \(p^s\) 整除、在野素有 \(p^s\) 次根的幂类。对每个 \(s\ge1\)，有自然配对给出的同构
\[
 Z_s=P_s/(\tau-(1+p))P_s,\qquad
 U_s\simeq\operatorname{Hom}(Z_s,\mu_{p^s}).                     \tag{213}
\]
右侧按所指的两个互补驯权作 Kummer 配对；这里的 \(\tau\) 若用于有限层，取其限制。(213) 本身不要求费马点。

**证明。** 在 \(C_s\) 上，普通类群的字符给出不分歧的 Kummer 扩张，唯一的野素为主，故在该处全分裂。用二次延拓识别类群的实部。由于 Kummer 配对的值取在 \(\mu_{p^s}\)，\(\nu\) 权字符上的条件 \(\phi(\tau z)=(1+p)\phi(z)\) 恰对应于 \(\operatorname{Gal}(C_s/K)\) 不动的 \(\rho\) 权根式，在这个公式中以加法记字符值。群 \(Z_s\) 被 \(p^s\) 消去，因为 \(\tau^{p^{s-1}}=1\)，而 \(v_p((1+p)^{p^{s-1}}-1)=s\)。

令 \(G=\operatorname{Gal}(C_s/K)\)。在 \(\mu_{p^s}\) 上，\(\tau-1\) 是乘 \(p\)，群范数是乘 \(((1+p)^{p^{s-1}}-1)/p\)，与乘 \(p^{s-1}\) 相差单位。循环群上同调公式因而给 \(H^1(G,\mu_{p^s})=H^2(G,\mu_{p^s})=0\)。通胀限制及 Kummer 正合列将所有不动幂类唯一降回 \(K\)。野处扩张全分歧、次数相同，故同一论证给当地限制的单射，降回的根式已在 \(K\) 的野处开根。在其余有限素，\(C_s/K\) 不分歧，降回的赋值被 \(p^s\) 整除。反过来，这些赋值条件与野处开根保证在 \(C_s\) 得到普通不分歧扩张，证明 (213)。幂类模 \(p\) 约化对应于将字符值映至 \(\mu_p\)，再通过范数识别底层的普通字符。这是 Kummer 配对的函子性。[底层根理想及二次提升 (173)](#reflected-divisibility-and-the-original-support)

在秩六第二情形 A 型单侧差、两侧偶类均可见、\(B_b\) 首层主化且两个严格首步均失败时，(196) 给 \(\operatorname{im}(U_2\to U_1)=\mathbf F_p[Q]\)。由于 \(Z_2/pZ_2=P/(p,\tau-1)P\simeq A^0/pA^0\) 是二维，而升到阶 \(p^2\) 字符的模 \(p\) 直线恰有一条，故
\[
 Z_2\simeq \mathbf Z/p\oplus\mathbf Z/p^2,\qquad
 \ker(Z_2/pZ_2\xrightarrow{\,p\,}pZ_2)=\mathbf F_p\bar B_b.       \tag{213a}
\]
核的识别使用 (131) 中 \(\ell=\chi_Q\) 的核。若底层与第一实层的这项检验不合，(96) 的实步或首次除点至少有一项成立。[由两条原边确定的提升直线 (196)](#central-odd-splitting-from-two-visible-sides)

以后还要用 (213) 与根理想的整兼容性。令 \(G_\rho=\mathrm{Cl}(K)\{p\}_\rho\)。在根理想同构下，所有赋值被 \(p^s\) 整除的 \(\rho\) 权幂类恰为 \(G_\rho[p^s]\)，因 \(\rho\) 是异于一的奇权，单位核消失。映射 \(U_s\to U_{s+1}\) 取 \(x\mapsto x^p\)，在根理想上为自然包含；从 \(U_s\) 约化到 \(U_1\) 则在根理想上为乘 \(p^{s-1}\)。记 \(U_\infty\subset G_\rho\) 为这些子群的并。普通虚单位的野处局部化给
\[
                  G_\rho/U_\infty\ \hookrightarrow\ \mathbf Q_p/\mathbf Z_p .
\]
确实，(173) 中当地权 \(\rho\) 的 \(p\) 进格自由秩一，各层的群为 \(\mathbf Z/p^s\)，上述转移是乘 \(p\)。取直极限便得单射，特别地该有限商为循环群。

<a id="matching-first-layer-length-and-cyclotomic-eigenvalue"></a>

### 9.63 首层增长与底层补因子的阶

保持秩六第二情形 A 型单侧差的原整数点。设 (96) 的两个严格首步均失败，非零侧类 \(B_b\) 在第一实圆分层主化，且两侧 \(B_a,B_b\) 在底层普通类群模 \(p\) 均可见。写 \(A^0=\mathrm{Cl}(F)\{p\}_\nu,\ P=\mathrm{Cl}(F_1)\{p\}_\nu\)，其中 \(F=\mathbf Q(\mu_p)^+,\ F_1=\mathbf Q(\mu_{p^2})^+\)。令 \(I=\tau-1\)，选 \(\tau\) 使其在 \(\mu_{p^2}\) 上的提升按 \(1+p\) 作用。设 \(IP\) 在 \(\mathbf Z_p[\zeta_p]\) 上只有一个非零循环因子，令 \(|IP|=p^n\)，\(|A^0/\langle B_b\rangle|=p^d\)。则
\[
                      \min(n,2)=\min(d,2).                         \tag{214}
\]
特别地，若首层增长恰为 \(p\) 而底层偶权分量的阶大于 \(p^2\)，或者该底层分量为初等群而此循环因子的长度大于一，则有严格首步。这里不需要指定原重数杯积 \(C\) 的值。

**证明。** 由 (196)，消去 \(\bar B_b\) 的非零字符 \(\ell\) 对应的奇权根式可提升到 \(U_2\)。在 \(\mathbf Q(\mu_{p^2})\) 对该提升开 \(p^2\) 次根，(173) 的证明给出满射 \(\phi:P\to\mathbf Z/p^2\)。事实上所得扩张在所有有限素不分歧，在野素全裂，驯权为 \(\nu=1-\rho\)，故其 Artin 字符经过所写的偶权普通类群；有 \(\phi(\tau y)=(1+p)\phi(y)\)，且 \(\bar\phi=\ell N\) 至多差一个非零标量。由 (206) 后的单循环因子分解，\(P=\mathbf F_p y_b\oplus P'\)，\(P'\) 在群环上循环。可取生成元 \(y\in P'\)，其范数 \(g=Ny\) 生成底层补因子。\(\phi(y)\) 是单位，故 \(\phi(I^nP)=p^n(\mathbf Z/p^2)\)。另一方面，延拓 \(j\) 在 \(\langle g\rangle\) 上单射。类 \(j(p^{d-1}g)\) 是非零不动元，范数为零，故生成 \(IP\) 的唯一阶 \(p\) 不动线 \(I^nP\)。对 \(N_G y=jg\) 取 \(\phi\)，所得为 \(\sum_{i=0}^{p-1}(1+p)^i\phi(y)\equiv p\phi(y)\bmod p^2\)。所以同一条线的像也是 \(p^d(\mathbf Z/p^2)\)，得到 (214)。[二阶提升与转移 (173)](#reflected-divisibility-and-the-original-support) · [原奇类的升阶线 (196)](#central-odd-splitting-from-two-visible-sides) · [首层的单循环因子分解 (206)](#zero-cup-and-the-actual-even-radical)

当 \(d=1\) 时还可去掉单循环因子假设。取 \(Ny=g\) 且 \(\ell(g)\ne0\)。则 \(jg\in(IP)[I]\)，而 \(\phi(jg)=p\phi(y)\ne0\)。若 \(IP\) 的每个非零循环因子长度至少为二，则 \((IP)[I]\subseteq I^2P\)，被 \(\phi\) 消去，矛盾。因此底层初等时，双失败要求 \(IP\) 有一个长度一的因子。

在以下整塔结论中使用秩六反例的已有必要条件：每个奇权的底层圆分单位杯积像均为零。这与 (129) 中同一原点的杯积 \(C\) 是不同的条件。[六方向定理 §4](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)

**最小增长时的整塔。** 设 \(|P|=p|A^0|\)，故 \(d=n=1\)。取 \(\Gamma_\infty\) 的生成元 \(\gamma\) 使圆分特征 \(\kappa(\gamma)=1+p\)，令 \(X_j=\varprojlim_N\mathrm{Cl}(\mathbf Q(\mu_{p^{i+1}}))\{p\}_j\)，\(f_j(T)\) 为其首一的魏尔斯特拉斯特征多项式，\(T=\gamma-1\)。存在 \(v\in1+p\mathbf Z_p\) 使
\[
 \begin{aligned}
 &X_\nu\simeq \mathbf Z/p\ \oplus\ \mathbf Z_p(v),\qquad
     v_p(v-1)=1,\quad 2\le V:=v_p(v/(1+p)-1)<\infty,\\
 &f_{-\rho}(T)=(1+T-v/(1+p))^{\lambda_{-\rho}},\qquad
 f_{\rho}(T)=(1+T-(1+p)/v)^{\lambda_\rho}.
 \end{aligned}                                                       \tag{214a}
\]
括号中的 \(v\) 给出 \(\gamma\) 的作用，第一项的作用平凡。\(\lambda_j=\operatorname{rank}_{\mathbf Z_p}X_j\) 对这两个奇权成立。负权 \(-\rho\) 的有理主分量只有一个 Jordan 块且 \(\lambda_{-\rho}\ge2\)。权 \(\rho\) 的块长恰为 \(1,\lambda_\rho-1\)，且 \(\lambda_\rho\ge3\)。

为证，写 \(\Omega_i=(1+T)^{p^i}-1\)。各层只有一颗素分歧并完全分歧，普通类群在此权精确等于 \(X_\nu/\Omega_i X_\nu\)。每次延拓对应乘以 \(\Omega_{i+1}/\Omega_i\)，这由范数原像上的群迹 \(jN\) 得出。(206) 后的块长在 \(n=1\) 时给 \(\dim P/pP=2\)，等于底层维数。设 \(\bar X=X_\nu/pX_\nu\)。则 \(\bar X/T^p\bar X\to\bar X/T\bar X\) 是同维满射，故 \(T\bar X=T^p\bar X\)。Nakayama 引理给 \(T\bar X=0\)。紧模的 Nakayama 引理现给 \(X_\nu\) 在 \(\mathbf Z_p\) 上只需两个生成元。A 型零圆分杯积谱已保证 \(X_\nu\) 无限。若它在 \(\mathbf Z_p\) 上无挠，则 \(\Omega_1/T\) 在其上单射，因为 \(X_\nu/\Omega_1X_\nu\) 有限。于是从底层到首层的延拓也单射，与 \(jB_b=0\) 矛盾。因此 \(X_\nu\) 的自由秩为一，有限挠部 \(M\) 是非零循环群。[控制与 A 型实塔的无限性，§2](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

设 \(Y=X_\nu/M=\mathbf Z_p(v)\)。因各层有限，\(v^{p^i}\ne1\)。从 \(0\to M\to X_\nu\to Y\to0\) 取余不变量，得
\(|X_\nu/\Omega_i X_\nu|=|M[\Omega_i]|\,|Y/\Omega_iY|\)，且 \(M/\Omega_iM\) 注入该层。自由商从底层到首层恰增 \(p\) 倍，故 \(M[\Omega_1]=M[T]\)。在循环 \(p\)-群上 \(\gamma\) 按某个 \(1\bmod p\) 的单位 \(w\) 作用；若作用非平凡，\(v_p(w^p-1)=v_p(w-1)+1\) 会严格扩大不动子群。因此 \(T M=0\)，\(M\) 注入底层。它的阶 \(p\) 子群被延拓杀去，因为迹在 \(M\) 上乘 \(p\)；底层主化核为 \(\langle B_b\rangle\)，故该子群正是这条线。可见性排除 \(|M|>p\)，否则该线包含于 \(pM\subset pA^0\)。选取自由商的一个提升 \(y\)。已证 \(TX_\nu\subset pX_\nu\)，而 \(|M|=p\)，故 \(Ty-(v-1)y\in M\cap pX_\nu=0\)。这给等变直和分解。由底层补因子的阶得 \(v_p(v-1)=1\)。把 \(\phi\) 拉回 \(X_\nu\)，在自由生成元处其值仍为单位，比较 \(\gamma\) 的两种作用便得 \(v\equiv1+p\bmod p^2\)。

最后使用 A 型谱 §2 的逐因子结论。整循环的 \(X_{-\rho}\) 的每个因子，在一次 Tate 扭后都落入 \(X_\nu\) 的支撑。由于 \(X_{1+\rho}=0\)，\(X_\rho^\#(1)\) 的每个因子也在同一支撑上，\(\#\) 对 \(\Gamma_\infty\) 取逆。\(X_\nu\) 的唯一高度一因子为 \(1+T-v\)。在 \(X_{-\rho}\) 撤销扭，在 \(X_\rho\) 撤销取逆及扭，得到 (214a) 的两个特征多项式。若 \(v=1+p\)，则奇权 \(X_{-\rho}\) 的底层余不变量无限，故 \(V\) 有限。这两个奇权的岩泽模是有限自由 \(\mathbf Z_p\)-格，由 Ferrero–Washington 的 \(\mu=0\) 及负权无非零有限子模得到。权 \(-\rho\) 的唯一因子必至少二重；权 \(\rho\) 的底层模 \(p\) 已有三维。对 \(X_\rho^\#(1)\) 的唯一因子，谱文式 (2) 及其后推论给块数 \(k\ge2\)，最小的 \(k-1\) 个块的长度和不超过 \(X_\nu\) 在该处的长度一。因此有且仅有两个块，短块长一。特别地，令 \(c_j=v_p(|\mathrm{Cl}(K)\{p\}_j|)\)，对 \(j=\rho,-\rho\) 均有 \(c_j=V\lambda_j\)，由自由格上的 \(|\det T|_p^{-1}\) 得到。[逐因子支撑、长度界 (2) 和多重性，§2](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [负权格及无有限子模，§1](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

<a id="exact-depth-of-the-common-root-ideal"></a>

### 9.64 最小增长时两条原边的根理想能被 \(p\) 除几次

仍假设 (214a) 中的双失败与最小增长。将 \(G_\rho=\mathrm{Cl}(K)\{p\}_\rho\) 的三个循环因子按阶递增排列。取 \(D=[I_c/\bar I_c]=[I_a/\bar I_a]\)，并以 \(\lambda_j\) 记 (214a) 的岩泽不变量。则
\[
 \begin{aligned}
 G_\rho &\simeq \mathbf Z/p\ \oplus\ \mathbf Z/p^V\
                   \oplus\ \mathbf Z/p^{\,V(\lambda_\rho-1)-1},\\
 D&\in p^{V-1}G_\rho\ \setminus\ p^V G_\rho,\qquad
 |\mathrm{Cl}(K)\{p\}_{-\rho}|=p^{V\lambda_{-\rho}} .             \tag{215}
 \end{aligned}
\]
特别地，\(V\ge2\) 可以直接从底层普通类群读出，它是中间循环因子的阶的 \(p\) 进赋值。若另外两个指数或原根理想的可除深度与 (215) 不合，(96) 的一个严格首步成立。此处中央与侧边的根理想使用原重数。

只读底层群也可检验。若三个循环因子为 \(p^{b_1},p^{b_2},p^{b_3}\)（这里列的是阶），则须有 \(b_1=1,\ b_2\ge2,\ b_3\ge2b_2-1\) 且 \(b_2\mid b_3+1\)。特别地，只有一个循环因子的阶达到 \(p^2\) 时，已可排除双失败。

**虚单位构成的直和项。** 由 (214a) 及逐层控制，(213) 中 \(Z_s\) 的两个因子是
\(\mathbf Z/p\) 与 \(\mathbf Z/p^{\min(s,V)}\)。在自由线上须同时除以 \(v-(1+p)\) 和 \(v^{p^{s-1}}-1\)，后者的赋值恰为 \(s\)。由于相邻层的 \(U_s\) 通过根理想嵌入同一 \(G_\rho\)，从 \(s=V\) 起这些子群相等。因此 \(U_\infty\simeq\mathbf Z/p\oplus\mathbf Z/p^V\)，且 \(G_\rho/U_\infty\) 循环。

由 (174) 或 (196) 的证明，\(G_\rho\) 有一个阶 \(p\) 的直和项：有一个阶 \(p\) 类在模 \(p\) 后仍能被检测。写其余两因子的阶为 \(p^b,p^c,\ b\le c\)。为从下方控制 \(b\)，在负权自由格 \(X_\rho\) 上写 \(\beta=(1+p)/v-1\) 及 \(L=T-\beta\)。由 (214a) 的两个有理 Jordan 块，\(\operatorname{coker}L\) 的 \(\mathbf Z_p\) 自由秩为二。因为 \(\beta\in p^V\mathbf Z_p\)，有
\[
  G_\rho/p^VG_\rho
   =X_\rho/(T,p^V)X_\rho=X_\rho/(L,p^V)X_\rho
      \twoheadrightarrow(\mathbf Z/p^V)^2 .
\]
所以 \(b\ge V\)。另一方面，循环商 \(G_\rho/U_\infty\) 的阶为 \(p^{b+c-V}\)，其指数至多 \(p^c\)，故 \(b\le V\)。于是 \(b=V\)，而这个循环商的阶等于 \(G_\rho\) 的指数。商生成元的任一提升都有同阶，从而该商分裂，\(U_\infty\) 是直和项。由 (214a) 的行列式得 \(1+V+c=V\lambda_\rho\)，即第一式。

**原重数与严格首步。** 在 (213) 的根理想识别下，\(U_\infty[p]=\delta_1 U_1\)：野处的当地群从第一层到直极限单射，故阶 \(p\) 的根理想能在极限满足当地条件，当且仅当它在第一层已满足。由 (196)，\(0\ne D\in U_\infty[p]\cap pG_\rho\)。既然 \(U_\infty\) 是直和项，这个交恰为其阶 \(p^V\) 循环因子的阶 \(p\) 子群。因此 \(D\) 在完整普通类群中能被 \(p\) 连除恰好 \(V-1\) 次。若 \(g_R=\min_{q\mid R}v_p(v_q(R))\)，\(g_{R_b}=\min_{q\mid R_b}v_p(v_q(R_b))\)，(196) 在中央边给 \(D\in p^{g_R+1}G_\rho\)，而侧边的原有向理想分解给 \(D\in p^{g_{R_b}}G_\rho\)。于是双失败要求
\[
              g_R\le V-2,\qquad g_{R_a}=g_{R_b}=0.                    \tag{215a}
\]
特别是若 \(R\) 为整数的 \(p^{V-1}\) 次幂，就迫使一个严格首步。另一方面，在最小增长时 \(d=1\)，(211) 的 \(T'=T\) 恰有阶 \(p\)，不能保留重数被 \(p\) 整除的单项；中央界使用完整奇权根理想；两侧的等式由可见性给出，见 (217)。由 (212b) 所确定的扩域标签理想仍具有全部原重数。[两份原有向理想 (118)–(121)](#capitulation-test-for-the-common-reflected-class) · [中央标记的额外一重可除性 (196)](#central-odd-splitting-from-two-visible-sides)

**能检测到 \(D\) 的最小普通循环类域。** 在此分支，令 \(\psi:G_\rho\twoheadrightarrow\mathbf Z/p^V\) 为 (215) 中向中间循环因子的投影，取相应的普通类域 \(H/K\)。选取因子时用上面证明的 \(U_\infty\) 直和分裂。则 \(\psi(D)\) 有阶 \(p\)，而任何阶小于 \(p^V\) 的循环字符均消去 \(D\)。于是 (202)、(207) 所用的检测 \(D\) 的 \(p^2\) 次域在这里恰当 \(V=2\) 时存在。对一般的 \(V\)，若 \(\operatorname{div}(Y)=p\mathfrak A\) 且 \(N_{H/K}Y=Q t^p\)（\(t\in K^\times\)），则 \(N[\mathfrak A]=D\)，与范数理想类在 \(\ker\psi\) 中矛盾。因此 \([Q]\) 在这个最小次数的检测域中没有虚单位范数原像。

在 (215a) 的边界 \(g_R=V-2\)，\(Q\) 本身却是 \(H/K\) 的元素范数。由 (195)，每颗中央标记及其共轭的 \(\rho\) 权类在 \(pG_\rho\)，所以其剩余次数至多 \(p^{V-1}\)，而 \(v_{\mathfrak q}(Q)=\pm p\,v_q(R)\) 均被 \(p^{V-1}\) 整除。其他地方没有赋值障碍，由不分歧局部范数公式及循环 Hasse 范数定理即得。更精确地，带重和 \(\psi(D)\ne0\) 需要至少一个标记同时满足 \(v_p(v_q(R))=V-2\) 且其 Artin 值属于 \(p(\mathbf Z/p^V)\setminus p^2(\mathbf Z/p^V)\)：否则 (121) 中每一项均为零。在该素剩余次数恰为 \(p^{V-1}\)，每个范数原像在上素的赋值之和均不被 \(p\) 整除。[中央原素上的范数及定向读数 (202)](#ordinary-second-layer-norms-on-the-central-ideal)

上一稿还讨论了侧界 \(g_{R_b}=V-1\)。本节假设 \(B_a\bmod p\ne0\)，已使 \(g_{R_b}=0\)；而 \(V\ge2\)。这一侧界不在本分支内。实际侧标记上的抵消由 (217) 给出。

<a id="conjugate-label-intersections-on-the-original-differences"></a>

### 9.65 同一全局根在共轭标签上的公因子

**同一全局根的共轭标签【本稿推导】。** 保持 (211) 的秩六第二情形 A 型、单侧差、可见主化线和两种严格首步均失败的假设。固定 (98) 的一个根 \(\gamma\)，由它同时确定全部 \(\mathfrak d_j\)。在 \(F=K^+\) 取 \(\delta=\sigma_t|_F\) 使 \(a_t=t^\nu\ne1\bmod p\)，记 \(\eta=\omega(t)^\nu\in\mathbf Z_p^\times\)。这样的 \(t\) 存在，因为 \(\nu\) 是非平凡偶权。对 \(j,k\in\mathbf F_p\)，取理想和（两理想的最大公因子）
\[
 \mathfrak m_{jk}=\mathfrak d_j+\delta\mathfrak d_k,\qquad
 M_{jk}=e_\nu[\mathfrak m_{jk}]_{\{p\}},\qquad
 C_0=P_a+P_b+P_c=(1+\lambda)B_b+U .
\]
由 (209a) 证明中代入 \(U=0\) 前的完整理想等式，每个 \([\mathfrak d_j]=C_0\in A^0[p]\)，这里保留普通类。对任意标签子集 \(S\) 有
\[
 \sum_{j\in S,\,k\notin S}M_{jk}-
 \sum_{j\notin S,\,k\in S}M_{jk}
      =|S|(1-\eta)C_0 .                                           \tag{216}
\]
事实上，\(\mathfrak d_j\) 将三条有理差的完整乘积按实素互素分割，\(\delta\mathfrak d_k\) 是同一理想的另一分割。每颗素在其唯一共同块中保留全部原重数。因此 \(\prod_k\mathfrak m_{jk}=\mathfrak d_j,\ \prod_j\mathfrak m_{jk}=\delta\mathfrak d_k\)。行和为 \(C_0\)，列和为 \(\eta C_0\)，对 \(S\) 相减即得 (216)。

以全部 \(p\) 个标签为顶点，若 \(\mathfrak m_{jk}\ne\mathcal O_F\) 则连 \(j,k\)，判断连通性时忽略方向。若该候选图不连通，取一个真连通分量作 \(S\)，则 \(p\nmid|S|\)，故 (216) 迫使 \(C_0=0\)。同理可以只保留 \(M_{jk}\ne0\) 的边。由于 \(B_b\) 模 \(p\) 可见而 \(U\in pA^0\)，这个结论还给出 \(\lambda=-1,\ U=0\)，所有 \(\mathfrak d_j\) 在 \(F\) 主化，无需预设杯积值或第一实层增长量。若由原根理想已经知道 \(C_0\ne0\)（例如 \(\lambda\ne-1\)），则每个上述 \(t\)、每个在 \(C_0\) 非零的循环群值字符，对 \(M_{jk}\) 所读出的非零边都必须将全部标签连通。任何包含这些边却不连通的候选图，均与双失败矛盾，因而迫使 (96) 的一个严格首步。更换 \(\gamma\) 只平移全部标签。

还可不限制字符像的奇偶而计数。把标签分成左右两份，保留上述字符非零的有序边。一个连通分量若含 \(m\) 个左顶点、\(n\) 个右顶点，则 \(m\equiv a_t n\bmod p\)，因为各行读数都是同一个非零阶 \(p\) 元，而列读数是其 \(a_t\) 倍。每个顶点都有边。可以取 \(a_t\notin\{1,2,2^{-1}\}\)：若非平凡字符像仅含这三个候选值，阶二时应含 \(-1\)，阶三时则须 \(2^3\equiv1\bmod p\)，两者均与 \(p\ge37\) 矛盾。于是每个分量 \(m+n\ge4\)。至多有 \(\lfloor p/2\rfloor\) 个连通分量，故至少有 \(2p-\lfloor p/2\rfloor=(3p+1)/2\) 个不同的有序标签对。若字符像含 \(-1\)，取 \(a_t=-1\) 更得每个真分量恰有 \(p\) 个顶点，至少要有 \(2p-2\) 对。每有理素最多供给 \(g/f_q^+\) 对，其中 \(g=[F:\mathbf Q]=(p-1)/2\)，\(f_q^+\) 为其实剩余次数。因一般下界严格大于 \(3g\)，至少要有四颗不同的有理素，其某个实素按原重数计入的字符贡献非零；若只有四颗，至少三颗须在 \(F\) 完全分裂。当 \(C_0\) 模 \(p\) 可见时可选模 \(p\) 字符，这四颗素的重数均不被 \(p\) 整除。

同样的计数可应用于 (159)，此时不论 \(C_0\) 是否为零都有结论。去掉唯一野素（其非平凡 \(\nu\) 权为零），该式的实标签将 \(bc(b-c)\) 的非野部分按实素互素分割，各自具有同一非零 \(\nu\) 类 \(3B_b\)。以这组标签和它们的 \(\delta\) 共轭作上述公因子分割，行、列读数依次为同一字符在 \(3B_b\) 与 \(3\eta B_b\) 上的值。标签在一个有理素上全恒定时，(158) 的三阶作用使标签为零，其全部共轭的带重贡献在共同的 \((0,0)\) 块内相加为零。因此只须数标签变化的素。由 \(B_b\) 可见，可取模 \(p\) 字符：双失败要求 \(bc(b-c)\) 至少有四颗不同的非野有理素，各有变化标签、有非零字符读数、原重数不被 \(p\) 整除，并满足 (160) 的 \(3\nmid\operatorname{ord}_p(q)\) 及 \(q^\nu=1\bmod p\)。至多三颗这样的素即排除双失败。

最后只取 \(b-c\) 这一份差。把 \(\delta\) 延拓到 \(L_0=F(r),\ r^p=2\) 上且固定 \(r\)。这可由 \([F:\mathbf Q]=(p-1)/2\) 与 \([\mathbf Q(r):\mathbf Q]=p\) 互素得到。沿用 (212b) 的 \(\mathfrak a_j\)。由于标记 \(-a/b\) 为有理剩余，每颗入选实素上唯一的指定素随 \(\delta\) 等变，且剩余次数为一。逐素取最小赋值就给出
\[
 N_{L_0/F}(\mathfrak a_j+\delta\mathfrak a_k)
       =\mathfrak d_{j,bc}+\delta\mathfrak d_{k,bc}.
\]
令 \(M'_{jk}\) 为右端理想的 \(\nu\) 权 \(p\) 类在 \(T'\) 的像。它的行和为 \(u=\pi'(U)\)，列和为 \(\eta u\)，故 (216) 同样成立，右端换作 \(|S|(1-\eta)u\)。在 \(u=0\) 的情形，这个同标签图的任何桥上净流量为零；若某割只容许一个有序的跨割块，该块的 \(T'\) 读数必为零。若两个方向都可能出现，只能推出两方向读数相等。这里各块是同一个全局根的两次分割之交，所用图与 (211a) 的有理素—标签图不同。

**最小增长时逐个标签比较两种指定上素。** 在 (214a) 的两侧可见分支，\(A^0\simeq(\mathbf Z/p)^2\)。中央不可见给 \(P_c=0\)，而 \(U\in pA^0\) 给 \(U=0\)，两式均不需要假设 (129) 中的杯积 \(C=0\)。于是 (209a) 的完整类等式成立，且 (211) 的 \(T'=T\) 有阶 \(p\)。此外 \(|P|=p^3=|Z_2|\)，由 (213a) 可知在 \(P\) 本身上 \(\tau=1+p\)，其 \(p\) 挠子群与 \(\ker(\ell N)\) 相等。对于 (128) 中按 \(v_b\bmod\mathfrak q\) 选取的每份带原重数理想 \(\mathfrak V_j\)，(211) 给 \(\ell(N\langle\mathfrak V_j\rangle_\nu)=0\)。因此逐个 \(j\) 有
\[
 \langle\mathfrak V_j\rangle_\nu\in P[p],\qquad
 \langle\tau^{-j}\mathfrak V_j\rangle_\nu
                   =\langle\mathfrak V_j\rangle_\nu .                \tag{216a}
\]
左边的另一选点由 \(-w^{-1}\bmod\mathfrak q\) 决定，在共享素仍只计 \(b-c\) 的那一份重数。两份提升在第一实层已有相同的完整 \(\nu\) 权类。因此在此分支，直接将同一标签的这两份提升相减必得零；(216) 比较的是不同标签与其驯共轭的公因子。[两种选点与三边的首层等式 (128)](#weighted-three-edge-capitulation)

<a id="original-side-multiplicities-and-the-common-phase"></a>

### 9.66 共同相位上原重数的奇、偶权读数

取 (194)–(197) 的秩六第二情形 A 型单侧差整数点，底域 \(K=\mathbf Q(\mu_p)\)。设两侧的普通偶权根理想类模 \(p\) 可见，(96) 的两个严格首步都失败。以下先不要求实塔最小增长。对 \(i=R_a,R_b\)，取 (194) 的原标记 \(\mathfrak q(q)\)，写 \(m_q=v_q(i)\)，\(S_i=\{q\mid i:p\nmid m_q,\ \kappa_q=\kappa_*\}\)。记 \(u_q=e_\nu[\mathfrak q(q)]\)、\(v_q^-=(e_\rho[\mathfrak q(q)],e_{-\rho}[\mathfrak q(q)])\)，均在普通类群模 \(p\) 中取值。令 \(\bar B(i)\) 在 \(i=R_a,R_b\) 时分别为 \(\bar B_b,\bar B_a\)。则
\[
 \sum_{q\in S_i}m_q(u_q,v_q^-)=(\bar B(i),0),\qquad
 |S_i|\ \ge\ 1+\dim_{\mathbf F_p}\langle v_q^-:q\in S_i\rangle .
 \tag{217}
\]
两侧各有原重数素于 \(p\) 且偶权读数非零的共同相位标记。若仅一颗标记对奇权和有非零贡献，或者某个偶权泛函在 \(\bar B(i)\) 非零、在所有 \(q\in S_i\) 却等于同一奇权泛函的取值，则 (96) 给出一个严格首步。

**证明。** \(I_b\) 的素因子是 \(R_a\) 上的原标记，\(I_a\) 的素因子是 \(R_b\) 上的原标记，指数各为 \(m_q\)。取偶权投影即得原带重和 \(\bar B(i)\ne0\)。这也直接证明 \(g_{R_a}=g_{R_b}=0\)。由 (118)，两个根理想的共轭比的类分别为 \(0,D\)；由中央素的 (195) 及 (196)，\(D\in pG_\rho\)。在每个奇权上取共轭比等于乘 \(2\)，故两侧的奇权带重和模 \(p\) 均为零。(197) 删去共同相位以外的所有标记，\(p\mid m_q\) 的项模 \(p\) 自动为零，得到等式。以 \(v_q^-\) 为列的线性映射有非零核向量 \((m_q\bmod p)_{q\in S_i}\)，故得维数界。最后用上述两个泛函分别作用于等式的两分量即可。这里每个有理素只用原因子选中的那一颗上素。[原理想 (118)](#capitulation-test-for-the-common-reflected-class) · [中央可除性 (196)](#central-odd-splitting-from-two-visible-sides) · [共同相位 (197)](#ordinary-splitting-away-from-the-common-phase)

<a id="longest-liftable-character-and-the-real-unit"></a>

### 9.67 最长可提升的普通字符与三条原边

保持 (214a)–(215) 的全部假设。底域为 \(K=\mathbf Q(\mu_p)\)，实域为 \(F=K^+\)，普通类群的总 \(p\) 秩为六。原整数点属于第二情形 A 型单侧差，两侧偶权类可见，\(B_b\ne0\) 在第一实圆分层主化，两个严格首步都失败，且 \(|P_2|=p|P_1|\)。写 \(\rho=1-\nu,\ A^0=P_1=\mathrm{Cl}(F)\{p\}_\nu,\ G_\rho=\mathrm{Cl}(K)\{p\}_\rho\)，并令 \(t=V(\lambda_\rho-1)-1\)。记 \(\delta\) 为模 \(p\) 根式的根理想映射，\(\chi_z\) 为根式 \(z\) 对应的普通字符。以下幂类用加法记。(206) 给出底层 \(\nu\) 权实单位线的唯一生成元 \(\epsilon\)，使 \(\mathcal C(\epsilon)=B_b\)；这里用 \(A^0/pA^0=A^0\)。令 \(z_b=e_\nu[\alpha_1(b)]\)，则
\[
 \operatorname{im}\!\left(\operatorname{Hom}(G_\rho,\mathbf Z/p^{V+1})
       \longrightarrow\operatorname{Hom}(G_\rho,\mathbf F_p)\right)
 =\mathbf F_p\chi_{z_*},\qquad
 z_*=z_b+\epsilon,\qquad
 \delta(z_*)=\mathcal C(z_*)=B_b .                                  \tag{218}
\]
这里的字符取常系数，箭头是模 \(p\) 约化。同一条线可以提升到 \(p^t\) 阶。设 \(W=\langle z_a,z_b,z_c\rangle\) 为 (206) 的三个原偶权根式张成的空间。若 \(\dim W=2\)，则对所有 \(\mathfrak q\mid cR_aR_b\)，\(\mathfrak q\) 都在 \(K(\sqrt[p]{z_*})/K\) 中完全分裂；此处以根式的任一乘法代表定义该域。

**圆分层上的根理想。** (215) 给 \(G_\rho\simeq C_p\oplus C_{p^V}\oplus C_{p^t}\)。由 \(V\ge2,\ \lambda_\rho\ge3\) 得 \(t\ge V+1\)。故可升至阶 \(p^{V+1}\) 的模 \(p\) 字符构成一条直线，取其中非零字符 \(\chi_z\)，选取同权满射 \(\varphi:G_\rho\to\mathbf Z/p^n\) 提升它，\(n=V+1\)。同一模 \(p\) 直线还来自阶 \(p^t\) 的投影；\(t=V+1\) 时这两阶相等。将 \(\varphi\) 用权投影延到完整类群。相应普通循环域 \(H/K\) 与 \(C_n=\mathbf Q(\mu_{p^n})\) 线性无交，因为 \(C_n/K\) 在唯一野素全分歧，其每个非平凡子扩张也全分歧。故 \(\varphi\) 限制至 \(C_n\) 仍有阶 \(p^n\)，且 \(HC_n/C_n\) 在所有有限素不分歧。

选相容的根单位，将限制字符识别为 \(w_n\in C_n^\times/C_n^{\times p^n}\)。对 \(\operatorname{Gal}(C_n/K)\) 的生成元 \(\tau\)，普通常系数字符在共轭下不变，而 \(\tau\) 在 \(\mu_{p^n}\) 上乘 \(1+p\)。Kummer 配对的等变性遂给 \(\tau w_n=(1+p)w_n\)；同理，驯群在 \(w_n\) 上的权为 \(\nu=1-\rho\)。不分歧性使每处赋值均被 \(p^n\) 整除。写 \((w_n)=\mathfrak A_n^{p^n}\)，则 \(Y_n=[\mathfrak A_n]\in P_n[p^n]\)，且 \((\tau-(1+p))Y_n=0\)，其中 \(P_n=\mathrm{Cl}(C_n^+)\{p\}_\nu\) 以二次延拓识别为实部。模 \(p\) 约化的 Kummer 类是 \(\operatorname{res}_{C_n/K}z\)。比较两边除子除以 \(p\) 所得的根理想，得
\[
             j_n\delta(z)=p^{n-1}Y_n,\qquad j_n:P_1\longrightarrow P_n .
\]
事实上，两个模 \(p\) 代表相差 \(C_n\) 中的一个 \(p\) 次幂，只给根理想增加一个主理想。

由 (214a) 的整塔控制，
\(P_n=C_p\oplus\mathbf Z_p/(v^{p^{n-1}}-1)\)，第二项的阶为 \(p^n\)，两项上的 \(\tau\) 分别乘 \(1,v\)。由于 \(v_p(v-(1+p))=V\)，\(\tau-(1+p)\) 的核在第二项的指数为 \(p^{\min(n,V)}\)，第一项被 \(p\) 消去。在 \(n=V+1\) 得 \(j_n\delta(z)=0\)。底层理想延拓在上述表示中是乘以群迹：在第一项乘 \(p^{n-1}\)，在自由格的余不变量上乘以 \((v^{p^{n-1}}-1)/(v-1)\)。后者的赋值是 \(n-1\)，故从阶 \(p\) 的底层补因子到阶 \(p^n\) 的因子为单射。由 (214a) 对第一项的识别，\(\ker j_n=\mathbf F_p B_b\)。于是 \(\delta(z)\in\mathbf F_p B_b\)。

**确定字符并读回原素。** 底层 \(\nu\) 权、全部有限赋值被 \(p\) 整除的根式空间由一维实单位核及二维商 \(A^0[p]\) 组成。普通不分歧根式构成其中的三维子空间，维数由 \(G_\rho/pG_\rho\) 的 Kummer 对偶给出。因此这两个空间相等，且 \(\delta^{-1}(\mathbf F_pB_b)=\langle z_b,\epsilon\rangle\)。取 (174) 中 \(h=\delta_1x_{\lambda_0}\)，其中 \(\lambda_0(B_b)=1\)。有 \(\chi_{z_b}(h)=1\)；由 \(\delta(\epsilon)=0,\ \mathcal C(\epsilon)=B_b\) 和 (115) 得 \(\chi_\epsilon(h)=-1\)。任何升到阶 \(p^2\) 的常系数字符的模 \(p\) 约化均消去这个阶 \(p\) 的类。因此最长可提升的直线正由 \(z_b+\epsilon\) 给出，再用 \(\mathcal C(z_b)=0,\ \delta(z_b)=B_b\) 即得 (218)。特别地，在 \(G'=\ker\chi_{z_b}\) 上有 \(\chi_\epsilon=\chi_{z_*}\)。每个满足 \(p^{V-1}y=D\) 的 \(y\in G'\) 的阶为 \(p^V\)，故 \(\chi_\epsilon(y)=0\)：其 \(p^{V+1}\) 阶提升在 \(y\) 的值必为 \(p\) 的倍数。

由 (216a) 前的 \(P_c=0\) 及 \(P_a=\lambda B_b\)，有 \(z_b\in W\subseteq\delta^{-1}(\mathbf F_pB_b)\)。若 \(\dim W=2\)，该包含为等式，故 \(z_*\in W\)。(87) 对每颗 \(\mathfrak q\mid cR_aR_b\) 给出 \(W\) 的零当地像，从而证明分裂断言。这里 \(R\mid c\) 标记中央根理想 \(I_c\)，\(R_b\mid b\) 标记 \(I_a\)，\(R_a\mid a\) 标记 \(I_b\)。这个结论在 \(p^t\) 阶循环提升中给出 Frobenius 值属于 \(p(\mathbf Z/p^t)\)，其剩余次数仍可大于一。

更进一步，每颗 \(\mathfrak q\mid abc\) 均有 \(\operatorname{loc}_{\mathfrak q}W=0\)。只须补上 \(q\mid s_a s_b\) 的素。按 (87) 的逐标签计算，\(q\mid s_a\) 时三个轨道的当地符号为 \((-L(i),0,L(i))\)，\(q\mid s_b\) 时为 \((-L(i),L(i),0)\)，其中 \(L(i)\) 是 \(1-\zeta_p^i\) 的当地符号。由 (174) 证明中的逐权圆分单位指数，已有 \(e_\nu[1-\zeta_p]=0\) 于全域；对各当地符号作同一投影便均为零。因此 \(\dim W=2\) 时，最长可提升字符的次数 \(p\) 子域在全部坐标支撑上分裂。

**最小检测域与实际侧标记。** 取 \(h\) 如上，令 \(G'=\ker\chi_{z_b}\)。降模 \(p\) 后可提升到 \(p^V\) 阶的字符构成 \(\operatorname{Ann}(h)\)：(174)、(215) 给 \(G_\rho=\langle h\rangle\oplus G'\)，其中 \(G'\) 的两个循环因子长 \(V,t\)。对其中的非零字符 \(\chi_z\)，任取提升 \(\psi:G_\rho\to\mathbf Z/p^V\)，则
\[
       \psi(D)\ne0\quad\Longleftrightarrow\quad
                 \delta(z)\notin\mathbf F_pB_b .                     \tag{218a}
\]
事实上，(215) 的证明把 \(D\) 放在可分裂的 \(U_\infty\simeq C_p\oplus C_{p^V}\) 中的 \(p^{V-1}U_\infty\) 上。取 \(y\in G'\) 满足 \(p^{V-1}y=D\)，可由任一原像减去其 \(\langle h\rangle\) 分量。于是 \(\psi(D)=p^{V-1}\chi_z(y)\)，这里右侧用任一整数提升。\(\operatorname{Ann}(h)\) 上的这个泛函非零，其核是唯一还能提升到 \(p^{V+1}\) 阶的线。由 (218) 的证明，这也是 \(\delta^{-1}(\mathbf F_p B_b)\) 与该平面的交线，证毕。

设 \(\dim W=2\)。由 (87)、(174)、(218)，每个侧标记的奇权 \(\rho\) 类在 \(G'/pG'\) 内均落在同一条线 \(\ker(\chi_{z_*}|_{G'/pG'})\)。该线由 \(\bar y\) 生成，因为 \(\chi_{z_*}|_{G'}\ne0\)、\(\bar y\ne0\)，且 \(\chi_{z_*}(y)=0\)。所以若 \(S_{R_b}\) 中有一颗标记的 \(\rho\) 分量非零，则由 (217) 至少有两颗；**同一批**这样的素在每一个能检测 \(D\) 的 \(p^V\) 次普通循环域中都有剩余次数 \(p^V\)。对 \(w^p=Q/O_a\)，这些素在 \(\operatorname{div} w\) 中有素于 \(p\) 的原重数，所以每个此类检测字符的循环代数 \((\psi,w)\) 都有阶 \(p^V\)。若没有这样的标记，则在每个此类域中该阶均至多 \(p^{V-1}\)：中央标记由 (195) 可被 \(p\) 除，侧标记中原重数或 Artin 值至少有一个可被 \(p\) 除，其他处的不变量为零。这用的是 (202) 的不分歧局部不变量公式。即使在前一种情形，两颗素也可能在 (217) 的带重和中抵消。

<a id="splitting-on-whole-coordinate-power-differences"></a>

**三条整坐标幂差的分裂。** 令 \(W=\langle z_a,z_b,z_c\rangle\)，\(d=\dim W\le2\)，\(K_W=K(\sqrt[p]{W})\)。则有
\[
 \#\bigl\{\{x,y\}\subset\{a,b,c\}:
     \exists\,\mathfrak q\mid(x^p-y^p),\
     \mathfrak q\text{ 在 }K_W/K\text{ 中不完全分裂}\bigr\}\le d .
 \tag{218b}
\]
此外 \(abc\) 上的每颗素均完全分裂。特别地，\(d=2\) 时，在只由 \(p,\rho\) 的普通类群确定的 \(K(\sqrt[p]{z_*})/K\) 中，至少一整条幂差上的每颗素都分裂。若在三条幂差上各找到一颗检测该域的素，便排除 \(d=2\) 时的双失败。可取不同的上素，判据不要求预先猜出哪条差。

先处理非线性余因子 \(D_{xy}=(x^p-y^p)/(x-y)\)。(92) 在全部这些素上给 \(z_a=z_b=0\)。在 \(D_{bc}\) 上，(94) 的证明逐标签给 \(P_\beta(i)=-L(i)\)，其中 \(L(i)\) 是 \(1-\zeta^i\) 的当地符号；在 \(D_{ac}\) 上交换 \(a,b\) 并取共轭，偶权读数相同。在 \(D_{ab}\) 上，指定实边没有根，由 (95) 得当地 \(Q\) 的符号为零；该式证明中的 \(M(i-s)-M(i+s)=0\) 使 \(M\) 恒定，因为 \(s\ne0\)，而 \(M(0)=0\)。所以 \(P_\beta(i)=\psi(b)-L(i)\) 对所有 \(i\ne0\) 成立，\(\psi\) 是当地幂剩余符号。对这三式投影到非平凡偶权 \(\nu\)，常数项和 \(e_\nu[1-\zeta]=0\) 都没有贡献，故 \(z_c=0\) 于全部 \(D_{xy}\) 支撑。[非线性余因子的逐标签计算 (92)–(95)](#opposite-sign-cofactor-primes)

在三条线性差上，按 \(z_a,z_b,z_c\) 排列，三个当地字符的取值向量在 \(a-b,\ b-c,\ a-c\) 处分别是 \((1,1,0),(1,0,1),(0,1,1)\) 的标量倍数。这是 (206) 后的原分子约化：相等坐标的那一条边给 \(e_\nu[1+\zeta]=0\)，另两条边的偶权相等。\(abc\) 上已由 (87)、(174) 的逐权约化处理。三行构成的矩阵行列式为 \(-2\)。每个实际取值向量均属 \(W^\vee\) 在 \(\mathbf F_p^3\) 中的像，同一行非零只计一次，故最多 \(d\) 行可以出现。这就证明 (218b)，原点杯积 \(C\) 可任意。若另有 \(C=0\)，(206) 的 \(z_a+z_c=\lambda z_b\) 还指定 \(b^p-c^p\) 整条分裂；\(\lambda\ne1\) 时三条全部分裂，此特例在 (206) 后已证。[线性差与零杯积](#zero-cup-and-the-actual-even-radical)

**一维时的一类直接实下降。** 若 \(d=1\)，则 \(z_b\) 张成 \(W\)。由 \(\delta(z_b)=B_b\ne0,\ \delta(z_c)=0\) 得 \(z_c=0\)。因此 \(n_1=\beta_1\bar\beta_1\) 的实幂类至多只有 \(k=1+\rho\) 一个权，由 (89) 的双偶权分解即得。若 \(\gcd(k,p-1)>2\)，取 \(t\notin\{\pm1\}\) 满足 \(t^k=1\bmod p\)，则 \([n_t]=[n_1]\)。在 \(K\) 的开根关系经二次范数即给 \(n_t/n_1\in F^{\times p}\)，其中 \(F=K^+\)。两个实标签不同，按 (85) 的支撑下降得到严格实步。这里允许选择新的标签 \(t\)；它不必是 (96) 中指定的三阶标签。[实标签稳定子与严格性 (85)–(86)](#rank-six-order-three-real-edge)

<a id="paired-bernoulli-values-at-minimal-growth"></a>

### 9.68 最小增长时两条奇权的四个 Bernoulli 值

在第二情形、底域 \(K=\mathbf Q(\mu_p)\)、普通类群总 \(p\)-秩六的 (214a) 分支，设两侧模 \(p\) 可见，侧边非零类到第一实层主化，且 \(|P|=p|A^0|\)。取 \(j=\rho,-\rho\)，以 \(k_j\in[2,p-3]\) 表示 \(1-j\bmod(p-1)\) 的偶代表，\(\omega\) 为 Teichmüller 特征。定义
\[
 K_j=(1-p^{k_j-1})B_{k_j}/k_j,\qquad
 H_j=B_{1,\omega^{-j}}=\frac1p\sum_{h=1}^{p-1}h\,\omega(h)^{-j},
 \qquad m_j=v_p(K_j).
\]
若 (96) 的两个严格首步都失败，则 \(m_j=\lambda_j\)，特别是 \(m_\rho\ge3,\ m_{-\rho}\ge2\)。两比值 \(v_p(H_j)/m_j\) 同为 (215) 中的整数 \(V\ge2\)。令
\[
 C_j=\overline{(1-k_j)^{m_j}\,p^{-(V-1)m_j}\,H_j/K_j}
        \ \in\mathbf F_p^\times .
\]
两支还必须存在同一个 \(z\in\mathbf F_p^\times\)，使
\[
                  C_\rho=(-z)^{m_\rho},\qquad
                  C_{-\rho}=z^{m_{-\rho}}.                          \tag{219}
\]
这些赋值条件或共同首位条件任一失效，就迫使 (96) 的一个严格首步。

为证，记 \(u=\kappa(\gamma)=1+p\)，写 \(\beta_\rho=u/v-1,\ \beta_{-\rho}=v/u-1\)。则 \(v_p(\beta_j)=V\)，且 \(\beta_{-\rho}=-\beta_\rho/(1+\beta_\rho)\)。在 \(T=\gamma-1,\ \kappa(\gamma)=1+p\) 的规范下，Mazur–Wiles 主定理给 \(\mathcal L_j(T)=U_j(T)(T-\beta_j)^{\lambda_j}\)，其中 \(U_j\) 为 \(\mathbf Z_p[[T]]\) 的单位，\(\mathcal L_j(u^s-1)=L_p(\omega^{1-j},s)\)。Kubota–Leopoldt 插值给 \(\mathcal L_j(0)=-H_j,\ \mathcal L_j(t_j)=-K_j\)，其中 \(t_j=u^{1-k_j}-1\)。因 \(t_j/p\equiv1-k_j\not\equiv0\bmod p\)，有 \(v_p(t_j-\beta_j)=1\)。在两点取值即得所列赋值。再将商 \(\mathcal L_j(0)/\mathcal L_j(t_j)\) 除去 \(p^{(V-1)m_j}\)，利用 \(U_j(0)/U_j(t_j)\equiv1\bmod p\)，得到 \(C_j=(-\overline{\beta_j/p^V})^{m_j}\)。取 \(z=\overline{\beta_\rho/p^V}\) 即得 (219)。[Sharifi 讲义，定理 2.4.2、引理 2.4.6 与定理 2.5.1](https://www.math.ucla.edu/~sharifi/misc/aws-iwasawa.pdf#page=20)

<a id="fourth-lift-at-a-common-marked-cusp"></a>

### 9.69 共同尖点的第四次提升

取秩六第二情形 A 型单侧差的原整数点，沿用 (194)–(197) 的双侧可见及双失败假设。固定一个普通非超椭圆商，写 \(e=p-1,\ \pi=\zeta_p-1\)，\(t\) 为 (197) 证明中的最大 Smith 指数，\(N=et+\nu\)。在偶权平面中固定 \(\lambda_0(\bar B_b)\ne0\)，按 (192)–(194) 取达到其级次的饱和代表 \(Y\)。清除素于 \(p\) 的分母并作非零标量归一化，可使 \(np^tY\) 的原系数向量模 \(p\) 为 \(L=V-\theta Z\)，其中 \(\theta=(4\kappa_*+1)/E_2\)。这里 \(V,Z\) 是四条侧尖点行的核基，\(V\) 仅在本节表示该向量。选取它们系数的整数提升。令 \(\mathcal H\) 为 (194) 中带有理基点的 Heisenberg 覆盖，\(\mathcal H\to A_3\) 为下证的 \(L\) 的三级映射。沿它拉回 \(A_4\to A_3\) 得次数 \(p\) 的覆盖 \(T\to\mathcal H\)。在有理下降模型上，实际整数点沿这两个带基点映射有唯一的 \(\mathbf Q\) 点提升。对每条侧边分别采用 (194) 的定向模型和原标记，故底层侧尖点的坐标标签 \(d\) 固定（\(d^2=1\)）。共同相位在 \(\mathcal H\) 给定尖点 \(C_{d,\kappa_*d^2}\)，其 \(T\)-纤维上有唯一映到 \(0\in A_4\) 的点 \(C^0\)。若该边的实际标记 \(\mathfrak q\) 在普通类群模 \(p\) 中非零，则
\[
       \widetilde P_T\bmod\mathfrak q=C^0\bmod\mathfrak q .
       \tag{220}
\]
这里在非共同相位处先用 (197)。若偶权类非零，则还满足
\(e\le v_\pi(\operatorname{Fr}_s(\mathfrak q)-1)\le N-5\)。
这对同一边的全部原标记成立，与原重数是否被 \(p\) 整除无关。任一非零普通标记与 (220) 冲突即给出 (96) 的一个严格首步。

**三阶值。** 记商的三个分支权为 \(u,v,w\)，\(s_2=uv+vw+wu\ne0,\ s_3=uvw\)。已有的 Heisenberg 计算 §5 给 \(V_3:\mathcal H\to A_3\)，其在两侧尖点的纯权三分量为零。对 \(Z\) 也可在 \(\mathcal H\) 上提升级数：同一节的同调公式中，把 \(\mathrm{sgn}(\sigma)x_{d_{\sigma,c}}\) 换成系数 \(1\)。剥去公共的 \(\pi\) 后，\((g-1)h\kappa'\) 的一次项为 \(\sum_\sigma\mathrm{sgn}(\sigma)m_\sigma(g)=0\)，因为每个输入轴取每个分支权的两个排列符号相反；\(pT_0\) 在 \(\pi^3\) 内，这里 \(T_0=H_1(B,\mathbf Z_p)\) 以区别于覆盖 \(T\)。该公式所用 \(\operatorname{im}H_1(\mathcal H)=IT_0+pT_0\) 因而给带基点的 \(Z_3\)。在轴 \(i\) 上，其三阶有限差分系数为
\[
       -\sum_\sigma\mathrm{sgn}(\sigma)d_{\sigma,j}^2/d_{\sigma,i}=0 .
\]
确因 \(1/x=(x^2+s_2)/s_3\) 对三个分支权都成立，故取值于 \(1,x^2,1/x\) 的三列行列式为零。改变中心标签只改变纯权二的平移，见同一节的中心平移证明。因此 \(L_3\) 在两侧都无权三分量；由 (194)，在共同尖点它的二阶像为零。其值于是既在纯权三的单步核内又无该分量，故整个 \(L_3(C_{d,\kappa_*d^2})=0\)。由此 \(C^0=(C_{d,\kappa_*d^2},0)\) 是拉回纤维中的 \(K\)-点。改回原中央基点时，底部尖点差对 \(L\) 之和为零，前三次的有理提升均单射，故常数项也为零。[Heisenberg 曲线上的首项、三升与三次尖点值，§§2–5](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md)

**在原标记取值。** 取 \(Y_{\nu-1}\) 的有理逐级提升。此处 \(\nu\equiv0\bmod6\) 非平凡，所以 \(\nu\ge6\)。\(np^tY=L(P)+pR(P)\) 的清分母修正 \(pR\) 可通过 \(p/\pi^r\) 提升至 \(r\le4\)；在原侧尖点上 \(R\) 的底部值被 \(\pi\) 消去，故修正的提升值在良素化约为零。这里 coisogeny 是将 \([p]\) 经逐级同源分解所得的有理态射。于是 \(L_3(P)\) 及其 \(A_4\) 提升在这些位置有与原清分母代表相同的化约。该 \(A_4\) 提升在原有理点本身存在，由 \(np^tY_{\nu-1}\) 投影至 \(A_4\) 并减上述修正给出；第四单步核 \(\mathbf F_p(4)\) 无有理不动点，故唯一。

若共同尖点上的实际四级值非零，它在单步核内有精确 \(\pi\) 阶。仍在 \(K\) 上把各步识别为乘 \(\pi\)。于是 \(\overline{Y}_{\nu-1}\) 的 \(p\) 主分量有精确 \(\pi\) 阶 \(\pi^{N-4}\)，乘 \(np^t\pi^{\nu-5}\) 即达该非零四级值。记 \(d_{\mathfrak q}=v_\pi(\operatorname{Fr}_s(\mathfrak q)-1)\)，则 \(d_{\mathfrak q}\ge N-4\)。\(N-4\) 为正偶数且不被 \(e\) 整除，(191) 的极化恒等式提高到 \(d_{\mathfrak q}\ge N-3\)。因而 \(\overline{Y}_{\nu-1}\) 可再除 \(\pi\)，\(\lambda_0\) 在此标记为零。因 (193) 后的单线结论，整个 \(\nu\) 权读数为零。若这一偶权原本非零，四级值必须为零，检测给 \(d_{\mathfrak q}\le N-5\)。

对奇权，\(-\rho\) 已由 (89) 在两个侧余因子逐素消失。对 \(\rho\) 权按 (197) 的 Smith 基选代表，清分母指数 \(t_\rho\le t\)，当 \(\rho>\nu\) 时可取 \(t_\rho\le t-1\)。若该字符检测此标记，原底部尖点值被 \(\pi\) 消去，必有 \(d_{\mathfrak q}\le et_\rho+\rho\)。当 \(\rho>\nu\) 时右端小于 \(et\)；当 \(\rho<\nu\) 时，取 \(1,\ldots,e-1\) 的代表，\(\rho\equiv1\bmod6\)，从而 \(\rho\le\nu-5\)。两者均与 \(d_{\mathfrak q}\ge N-3\) 矛盾。以上耗尽 A 型全部权，证得 (220)。四级标记一致时，(217) 的带重奇权和仍可能抵消。[极化与中央标记 (195)](#central-odd-splitting-from-two-visible-sides) · [各级的清分母界 (197)](#ordinary-splitting-away-from-the-common-phase)

<a id="explicit-cubic-weighted-root"></a>

**第四级覆盖的显式根方程。** 在任一侧令 \(i\) 为消失的坐标，\(j\) 为另一侧坐标（即 \(i,j=a,b\) 或 \(b,a\)），置 \(X=-i/j\)，视为费马曲线上的有理函数。对 \(r=1,2,3\) 置 \(f_r(X)=\prod_{h=1}^{p-1}(1-\zeta^h X)^{h^r}\)。在 (220) 同一侧带基点的 \(\mathcal H\) 上，对所有普通非超椭圆商及所有 \(\theta\)，第四级拉回都是同一个带基点的循环覆盖，其函数域为
\[
      K(\mathcal H)(\sqrt[p]{f_3(X)}) .
      \tag{220a}
\]
此处在该侧基点 \(X=0\) 取根 \(1\)。在原整数点 \(P\) 可取一个 \(A_i\in K\)，使 \(A_i^p=f_3(-i/j)\)。各侧存在 \(h_i\in\mathbf F_p\)，使该侧**每颗**普通类模 \(p\) 非零的原标记满足
\[
      A_i\equiv\zeta^{h_i}\pmod{\mathfrak q^{\,v_q(R_i)}} .
\]
其中 \(R_i=R_a\) 对应 \(i=a\)，\(R_i=R_b\) 对应 \(i=b\)。换一个 \(p\) 次根只同时平移 \(h_i\)。因此同一侧有两颗非零原标记给出不同的三次加权根余数，即迫使严格首步。即使余数一致，(217) 仍须排除带重抵消。

**覆盖的比较。** 在几何整 \(p\) 进同调 \(T_0\) 上用 Heisenberg 计算 §5 的生成元 \(\kappa'\)。在算术作用下使用相应的几何 étale 同调。对 \(g\in G=(\mu_p)^2\)，用 \(g_a,g_b,g_c\) 表示三个轴指数模共同平移，置 \(\ell(g)=g_a-g_b,\ m_\sigma(g)=\sum_k g_k d_{\sigma,k}\)。带基点拉回的第四级字符由 \(L_*\) 在 \(IT_0+pT_0\) 上除以 \(\pi^3\) 后取模 \(\pi\) 给出，允许选择一次核线生成元。它在 \(pT_0\) 和 \(I^3T_0\) 上为零。在 \((g-1)(h-1)\kappa'\) 上，剥去 \(L_{\mathrm{id}}\kappa'\) 的一重 \(\pi\) 后，二次项为
\[
 \sum_\sigma x_{d_{\sigma,c}}m_\sigma(g)m_\sigma(h)
       =-2s_2\,\ell(g)\ell(h).
\]
\(Z\) 的相应项为带符号的交错二次式，恒为零。对 \(V\) 有 \(\sum x_t=1,\ \sum x_t t=\sum x_t t^2=0,\ \sum x_t/t=s_2/s_3\)。固定 \(d_{\sigma,c}=t\) 后另两个权为 \(r,s\)，其中 \(rs=s_3/t,\ r+s=-t\)；逐项相加，矩阵的 \(aa,bb,ab\) 项分别为 \(-2s_2,-2s_2,2s_2\)，含 \(c\) 的项均为零。该字符非零。

各 \(f_r\) 的有限零点位于射影费马曲线的尖点，阶为 \(p\) 的倍数；极点指数之和 \(\sum h^r\) 被 \(p\) 整除，所以给出几何处处不分歧的 Kummer 字符。若 \(g\) 令 \(X\mapsto\zeta^{l}X\)，则 \(l=\pm\ell(g)\)。模 \(p\) 次幂重排 \(h\) 时，常数权全积为 \(1-X^p\)，在费马曲线上是 \(p\) 次幂。二次有限差分因此给
\[
   (g^*-1)(h^*-1)[f_3]=6\ell(g)\ell(h)[f_1] .
\]
\(f_1\) 是同一 Heisenberg 覆盖的非零不变字符（交换坐标只改变生成元），在 \(\kappa'\) 非零；\(f_3\) 的三次差分为零。两种字符在 \(I^2T_0\) 上故只差同一非零标量。

余下的差也为零：两种算术单步核均有权四。对 \(f_3\) 后者来自 \(\sigma_r[f_3]=r^{-3}[f_3]\) 及 Kummer 配对。商 \(IT_0/(I^2T_0+(pT_0\cap IT_0))\) 是 \((I/(I^2+pI))\otimes_{\mathbf F_p}(T_0/(I,p)T_0)\) 的同变商。前者因对角甲板指数的圆分作用而有权一；后一因子是 Heisenberg 甲板线，有权二。因此整个商有权三，不能给权四的上一步差字符。由此在 \(IT_0+pT_0\) 两核相同。几何覆盖的带基点同构唯一，并按基点有理下降；对根方程，可在 \(X=0\) 恒等于 \(1\) 的幂级数根处规范半线性作用，故两式确指同一有理覆盖。[Heisenberg 同调与算术下降，§§1、2、5](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md) · [整数指数的重排及无分歧性，§1](EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md)

在原点取 (220) 的提升，(220a) 给 \(A_i\)。原标记的 \(\mathcal H\) 尖点在同一侧固定，且 \(X=0\)；其上唯一 \(C^0\) 的 \(f_3\) 根坐标是某个 \(\zeta^{h_i}\)。由 (220) 先得模 \(\mathfrak q\) 的一致。又 \(v_{\mathfrak q}(-i/j)=v_q(R_i)\)，故 \(f_3(-i/j)\equiv1\bmod\mathfrak q^{v_q(R_i)}\)。在该良素处不同 \(p\) 次单位根之差为单位，遂得全部原重数的同余。

两侧可用同一个全局根。令 \(X=-a/b,\ M=p^{-1}\sum_{h=1}^{p-1}h^3,\ H_3(X)=(-1/X)^M\prod_{h=1}^{p-1}(1-\zeta^h X)^{p^2-3ph+3h^2}\)。把下标换为 \(p-h\) 并用 \(\sum h^4\equiv0\bmod p\)，得到\(f_3(X)f_3(1/X)=H_3(X)^p\)。故可取\(A_b=H_3(X)/A_a\)。

<a id="even-unit-depth-and-the-original-central-multiplicities"></a>

### 9.70 两条实单位线的野处精确深度与严格实步

沿用 (214a) 的假设：底域 \(K=\mathbf Q(\mu_p)\)，秩六第二情形 A 型单侧差，两侧可见且非零侧类首层主化，第一实层最小增长。对 \(j=\rho,-\rho\) 取 \(k_j=1-j\bmod(p-1)\) 的偶代表 \(2\le k_j\le p-3\)。记 \(E_{k_j}=e_{k_j}(\mathcal O_K^\times\otimes\mathbf Z_p)\)，这是秩一格。置 \(g_R=\min_{q\mid R}v_p(v_q(R))\)、\(H=v_p(c)\)。令 \(h_{k_j}\) 为 \(E_{k_j}\) 的原始生成元在 \(K_\pi^\times\) 的 pro-\(p\) 完备化中可被 \(p\) 除的最大次数，\(\pi=1-\zeta_p\)。这里取整权投影，深度不依赖模 \(p\) 根式代表的选择。若两个指定严格首步均失败，则
\[
 h_{1-\rho}=\lambda_\rho-2,\qquad h_{1+\rho}=\lambda_{-\rho},
 \qquad
 e_{k_j}[\beta_1]\ne0\ \Longrightarrow\ g_R<h_{k_j}.
 \tag{221}
\]
特别地，\(g_R\ge\lambda_{-\rho}\) 迫使 (96) 的一个严格首步。若假设两步均失败，该条件会使中央根式的 \(1+\rho\) 权为零，故指定的三阶实标签比在 \(K^+\) 有 \(p\) 次根，与假设矛盾。\(g_R\ge\lambda_\rho-2\) 时，双失败迫使 \(1-\rho\) 权 \(z_c=0\)；若还满足 \(\gcd(1+\rho,p-1)>2\)，按 (218b) 后的稳定子计算，允许改用另一实标签即可在底域严格下降。两项均不限制 \(\dim W\) 的取值。

**单位格。** 令 \(U_s(k)\) 为 \(K^\times/K^{\times p^s}\) 中权 \(k\) 的幂类，要求所有有限赋值被 \(p^s\) 整除且在 \(\pi\) 处有 \(p^s\) 次根。把 (213) 的互补权换成 \(k=1-j,j\)，其证明逐步适用。在 \(C_s=\mathbf Q(\mu_{p^s})\)，普通类群字符由 Kummer 配对给出根式；根式被野 Galois 群固定，当且仅当 \(\gamma\) 在字符上按 \(u=1+p\) 作用。(213) 中两个循环上同调群的消失使根式及其野处分裂都降至 \(K\)。于是由 (214a) 对奇权类群的控制有
\[
 U_s(k)=\operatorname{Hom}(Y_j,\mu_{p^s}),\qquad
 Y_j=X_j/(\gamma-u)X_j .
\]
在 \(Y_j\) 上加第 \(s\) 层关系就是除以 \(u^{p^{s-1}}-1\)，该数是 \(p^s\) 的单位倍数。从 \(s\) 到 \(s+1\) 对根式取 \(p\) 次幂，对应字符值的包含映射及沿理想范数拉回，因而转移映射单射。故 \(U_\infty(k)=\varinjlim_s U_s(k)\) 与 \(Y_j\) 对偶。(214a) 中奇权自由格的唯一 \(\gamma\) 特征值与 \(u\) 之差赋值为一，故 \(|Y_j|=p^{\lambda_j}\)。其模 \(p\) 秩等于底层类群秩 \(r_j\)。

将赋值除以 \(p^s\) 后取理想类得到 \(U_\infty(k)\to\mathrm{Cl}(K)\{p\}_k\)，转移映射保持此理想类。在 \(k=\nu=1-\rho\) 时，目标为 \(A^0=C_p^2\)，由 (218) 中的维数及单位核计算，\(U_1(\nu)\) 已满射。在 \(k=1+\rho\) 时目标为零。两权的核都恰由符合野处条件的全局单位类组成，因为当根理想为主理想时，可以除去生成元的 \(p^s\) 次幂。在固定的第 \(s\) 层，若 \(E_k\) 原始生成元的野处可除深度为 \(h\)，则此核为阶 \(p^{\min(s,h)}\) 的循环群。这由单位格映入当地整权格后模 \(p^s\) 直接得到；当地 pro-\(p\) 单位的非平凡偶权无挠。\(Y_j\) 有限排除无限深度。比较阶数即得 (221) 的两个深度。在 \(\nu\) 权，\(U_\infty\) 的阶为 \(p^{\lambda_\rho}\)、模 \(p\) 秩三，且含有阶 \(p^{\lambda_\rho-2}\) 的循环子群，故三个循环因子的长度为 \(1,1,\lambda_\rho-2\)。该子群是直和项：当 \(\lambda_\rho-2>1\) 时它满投影到唯一最长因子，等于一时全群初等。在 \(1+\rho\) 权，全群循环且阶为 \(p^{\lambda_{-\rho}}\)。所以两权 \(U_\infty(k)\) 的指数均恰为 \(p^{h_k}\)。[逐层下降 (213)](#cyclotomic-quotient-and-divisible-odd-radicals) · [两条奇权格 (214a)](#matching-first-layer-length-and-cyclotomic-eigenvalue)

**中央原因子。** 对每颗 \(q\mid R\)，\(\beta_1\) 在该有理素上的原标记处赋值 \(p\,v_q(R)\)，其他赋值为零。在野处有 \(\beta_1=-b+(a+b)/(1-\zeta_p)\)，其中 \(v_p(a+b)=pH-1,\ H\ge3\)。\(\beta_1/(-b)\) 在当地有 \(p^{pH-2}\) 次根：将其对数除以 \(p^{pH-2}\)，所得 \(\pi\)-赋值至少为 \(p-2>1\)，可取指数。非平凡权的投影消去有理因子。

此野处深度大于 \(h_{k_j}+1\)。取 \(k=k_j\)，von Staudt–Clausen 定理给 \(\operatorname{den}(B_k)\mid2(2^k-1)\)，因为每个奇分母素 \(l\) 都有 \(l-1\mid k\)。Euler 的偶数点公式给 \(\lvert\operatorname{num}B_k\rvert\le4\zeta(k)k!/\pi_{\rm R}^k<k!\)，其中 \(\pi_{\rm R}\) 是圆周率。故由 (219) 得 \(\lambda_j=v_p(B_k/k)<k\le p-3\)，于是 \(\lambda_j+1<pH-2\)。[Bernoulli 数的分母](https://dlmf.nist.gov/24.10#i) · [Euler 偶数点公式](https://dlmf.nist.gov/25.6#E2)

若 \(g_R\ge h_k\)，取 \(s=h_k+1\)。以上两处计算使 \(\beta_1\) 在模 \(p^s\) 下的 \(k\) 权投影属于 \(U_s(k)\)。该群指数至多 \(p^{s-1}\)，故此类约化模 \(p\) 必为零；等价地，\(Y_j\) 不存在阶 \(p^s\) 的字符。由 (213)，根式约化与字符值约化相容。也可直接在 \(K^\times/K^{\times p^s}\) 内取 \(p^{s-1}\) 次幂，利用其中的 \(p\) 幂单位根仅具权一。由此证得 (221)。中央实范数至多具有 \(1-\rho,1+\rho\) 两个权，前者被三阶实标签固定，故严格性由 (86) 和 (218b) 后的实标签稳定子计算得到。

<a id="integral-reflection-and-the-detecting-tower"></a>

### 9.71 反射权的整岩泽模与共同根理想的检测塔

保留 (214a)–(215) 的全部假设。记 \(K_n=\mathbf Q(\mu_{p^{n+1}})\)、\(A_{n,j}=\mathrm{Cl}(K_n)\{p\}_j\)、\(\Lambda=\mathbf Z_p[[T]]\)、\(\mathfrak m=(p,T)\)，其中 \(T=\gamma-1,\ \kappa(\gamma)=1+p\)。置 \(\beta=(1+p)/v-1,\ b=V(\lambda_\rho-1)-1,\ f=T-\beta\)。则有整同构及各层普通类群
\[
 \begin{aligned}
 X_\rho&\simeq\Lambda/(f)\ \oplus\ \mathfrak m/f^{\lambda_\rho-1}\Lambda,\\
 A_{n,\rho}&\simeq C_{p^{n+1}}\oplus C_{p^{n+V}}\oplus C_{p^{n+b}}
                         \oplus(C_{p^n})^{\lambda_\rho-3},\\
 A_{n,-\rho}&\simeq C_{p^{n+V\lambda_{-\rho}}}
                         \oplus(C_{p^n})^{\lambda_{-\rho}-1}.
 \end{aligned} \tag{222}
\]
这里 \(n\ge0\)，\(C_1\) 为平凡群。第一圆分层 \(n=1\) 的两个奇权普通秩因而必须分别等于 (219) 中两个底层普通 Bernoulli 值的估值 \(m_\rho,m_{-\rho}\)。凡不满足 (222)，至少有 (96) 的一个严格首步。在 \(\mathbf F_p[[T]]\) 上还得到 \(X_\rho/p\simeq\mathbf F_p^2\oplus\mathbf F_p[[T]]/(T^{\lambda_\rho-2})\)。

**整系数反射。** 令 \(\mathfrak X_\rho\) 为圆分塔上仅准许野素分歧的阿贝尔 pro-\(p\) 伽罗瓦群的该权分量，置 \(N=\mathfrak X_\rho^\#(1)\)、\(Z=X_\rho^\#(1)\)、\(g=1+T-v\)。Wake–Wang-Erickson 命题 2.2.6 的证明给出普通的整 \(\Lambda\)-模等式 \(\operatorname{Ext}^1_\Lambda(N,\Lambda)=X_\nu,\ \operatorname{Ext}^2_\Lambda(N,\Lambda)=0\)，及局部惯性正合列 \(0\to\Lambda\to N\to Z\to0\)。取 \(N=1\) 的驯水平，此处 \(\chi^{-1}=\omega^\rho,\theta=\omega^{1-\rho}\) 满足源文非例外特征条件。(214a) 给 \(X_\nu=\mathbf F_p\oplus\Lambda/(g)\)。在二维正则局部环上，\(\operatorname{Ext}^2=0\) 使 \(N\) 有长度一的极小自由分解。关系自由模秩为二，因为其对偶的余核 \(\operatorname{Ext}^1\) 需二个生成元；中间自由模秩三，因为 \(N\) 的秩为一。此对偶表示是 \(\mathbf F_p\oplus\Lambda/(g)\) 的极小表示：两项的关系模分别为 \(\mathfrak m\) 与 \((g)\)，总共恰需三个生成元。因此可取关系阵为行 \((p,T,0),(0,0,g)\)；转置后由 \(\mathfrak m\) 的 Koszul 表示得 \(N\simeq\mathfrak m\oplus\Lambda/(g)\)。[Wake–Wang-Erickson，命题 2.2.6 的证明](https://arxiv.org/pdf/1510.01661#page=4)

将惯性生成元写为 \((u,w)\)。\(\mathfrak m\) 在每个高度一素理想处都变为自由秩一。特征理想的乘法性及 (214a) 的 \(\operatorname{char} Z=(g^{\lambda_\rho})\) 给 \((u)=(g^{\lambda_\rho-1})\)。若 \(w\ne0\)，其像在 \(\Lambda_{(g)}/g=\mathbf Q_p\) 中可逆，消去该分量后 \(Z_{(g)}\) 循环；这与 (214a) 的两个有理块冲突。因此 \(w=0\)。撤销取逆与 Tate 扭，\(g\) 对应于 \(f\) 的一个单位倍数，\(\mathfrak m\) 保持不变，得 (222) 首式。降模 \(p\) 时，\(\mathfrak m/p\mathfrak m=\mathbf F_p\bar p\oplus T\mathbf F_p[[T]]\)，而 \(f^{\lambda_\rho-1}\) 在后项给 \(T^{\lambda_\rho-1}\)，因为 \(\lambda_\rho\ge3,\ v_p(\beta)\ge2\)。即得所列模 \(p\) 结构。

**各层的整群与原标记。** (221) 的 Bernoulli 估计给出 \(\lambda_j<k_j\le p-3\)，其中 \(j=\pm\rho\)。每个奇权格上 \((T-\beta_j)^{\lambda_j}=0,\ v_p(\beta_j)=V\ge2\)，所以 \(T^{p-1}\in p^2\operatorname{End}_{\mathbf Z_p}(X_j)\)。令 \(\Omega_n=(1+T)^{p^n}-1\)，则 \(\Omega_1/(pT)\) 在格上是整自同构：降模 \(p\) 后为常数项一的幂零算子多项式。由于 \(\Omega_1\) 在 \(p\operatorname{End}(X_j)\) 中，后续每个 \(\Omega_{i+1}/(p\Omega_i)\) 也为整自同构。于是 \(\Omega_n X_j=p^n T X_j\)。普通层控制与 (215) 的 Smith 因子给 (222) 的两条有限层公式；\(-\rho\) 底层秩一。延拓为 \(\Omega_n/T\) 作用，因此底层深度 \(V-1\) 的原类 \(D\) 至第 \(n\) 层的深度恰为 \(n+V-1\)：在 \(X_\rho/(p^nTX_\rho)\) 中，先除去与 \(T\) 对易的自同构，再除以 \(p^n\)，即回到底层深度条件。

(222) 的长度一岩泽因子还可选作检测 \(D\) 的一个相容普通循环商。说明它确实检测原类：令 \(\mathfrak X_\rho(K)\) 为底层仅 \(p\) 分歧阿贝尔群。塔的同调下降给 \(\mathfrak X_\rho(K)=(\mathfrak X_\rho)_\Gamma\)，因为总扩张群向 \(\Gamma\simeq\mathbf Z_p\) 的正合列在阿贝尔化时给余不变量，商 \(\Gamma\) 只在平凡驯权出现。在惯性正合列的底层余不变量中，\(\ker(T:X_\rho\to X_\rho)=0\)，因此野惯性 \(\mathbf Z_p\) 单射，底层仅 \(p\) 分歧群的挠子群单射到普通群。任何 (215) 的 \(\delta_s(U_s)\) 类都在此挠子像中：设 \(J^{p^s}=(x)\)，取与野素互素的代表，在野处写 \(x=u^{p^s}\)；用局部 \(u\) 的惯性像校正 \(J\) 的 idèle 类便得 \(p^s\) 挠提升。由上述 \(N\) 的整分解撤扭，底层仅 \(p\) 分歧群的挠子恰为 \(C_p\oplus C_{p^V}\)：\(\mathfrak m/T\mathfrak m=\mathbf Z_p\oplus\mathbf F_p\)。故其像等于 (215) 中同阶的 \(U_\infty\)。因此 \(0\ne D\in p^{V-1}U_\infty\) 完全来自 \(\Lambda/(f)\) 余不变量的最后一层。此投影在每层给一个普通循环域 \(H_n/K_n\)，次数 \(p^{n+V}\)，其字符检测延拓的 \(D\)，且 \(\gamma\) 对值的作用为 \(1+\beta\)。

特别地，取原标记 \(\mathfrak q\mid R_b\)。由原点的局部条件 \(q\equiv1\bmod p^2\)，其在 \(K_1/K\) 中有 \(p\) 个提升。取任一提升在 \(H_1/K_1\) 中的 Artin 值为 \(a\in\mathbf Z/p^{V+1}\)。其 \(\gamma^h\) 共轭的值是 \(a+h\beta a\bmod p^{V+1}\)。若 \(\dim W=2\) 且该标记的 \(\rho\) 类模 \(p\) 非零，则由 (218a) 后的结论，\(a\bmod p\ne0\)，故 \(p\) 个值两两不同。若底层奇读数为零，则这 \(p\) 个值相等；所有中央标记都属此情形。此处必须保留每颗原来的有向复素理想；(216a) 比较的偶权实理想不会读出这些差值。

<a id="which-character-the-jacobi-sum-reads"></a>

**雅可比和的对数读哪条线。** 在 \(K\) 的唯一野完备化取 \(\pi=\zeta_p-1,\ e=p-1,\ L_\rho=e_\rho\zeta_p\)，用 \(3\le\rho<p-1\) 的奇代表。记 \(\alpha_s(\mathfrak q)\) 为 \(J_s:y^p=x^s(1-x)\) 在 \(\mathfrak q\nmid p\) 的算术 Frobenius 标量。对 \(1\le s\le p-2\) 选取 \((s+1)^\rho-s^\rho-1\not\equiv0\bmod p\)。则
\[
 \mathfrak q\text{ 在 }K_*/K\text{ 分裂}
 \ \Longleftrightarrow\
 v_p\!\left(e_\rho\log \alpha_s(\mathfrak q)/L_\rho\right)\ge V+2 .
 \tag{222a}
\]
任何原坐标素上的取值恰为 \(V+1\) 都排除二维双失败。若尚未指定 (218b) 中整条分裂的幂差，在三条幂差上各有一颗素取值 \(V+1\) 也足以排除双失败。每颗素单独取原有向标记。一切这些对数归一成满的 \(\mathbf Z_p\) 值字符后，在全体底层素理想上的模 \(p\) 读数只相差非零标量。

事实上，\(v_\pi(L_\rho)=\rho\)，由 \(\zeta_p^a=(1+\pi)^a\) 比较首个非零项即得。对数同构 \(1+\pi^2\mathcal O\simeq\pi^2\mathcal O\) 加上首层商的权一给出全部野单位的 \(\rho\) 权对数格恰为 \(\mathbf Z_pL_\rho\)。由 (222)，仅 \(p\) 分歧群的无挠商 \(\mathbf Z_p\) 内，野惯性的指数为 \(p^b\)：普通商除掉 \(U_\infty\) 后恰有此阶。Greenberg 的主理想公式使 \(r_s=e_\rho\log\alpha_s/L_\rho\) 给出仅 \(p\) 分歧群上的加性字符。在局部单位上它等于 \(t_{s,\rho}\,e_\rho\log/L_\rho\)，符号随互反约定，整格不变。由与 \(p\) 互素的主理想逼近局部单位，即从主理想公式得到该标定。它的全局像因而是 \(p^{v_p(t_{s,\rho})-b}\mathbf Z_p\)。

为算清标量，置 \(H_\rho=B_{1,\omega^{-\rho}}\)。对 \(1\le d<p\)，将 \([da]_p\) 重排给出 \(\sum_a\lfloor da/p\rfloor\,\omega(a)^{-\rho}=(d-\omega(d)^\rho)H_\rho\)，和遍历 \(1\le a<p\)。在 CM 型 \(\sum_{a+[sa]_p<p}\sigma_a^{-1}\) 中去掉全迹并作两次取整之差，得到 \(t_{s,\rho}=(\omega(s+1)^\rho-\omega(s)^\rho-1)H_\rho\)。所选 \(s\) 总存在，因为 \((X+1)^\rho-X^\rho-1\) 非零，次数 \(\rho-1<p-2\)。于是 \(v_p(t_{s,\rho})=v_p(H_\rho)=V\lambda_\rho\)，全局像恰 \(p^{V+1}\mathbf Z_p\)。除以 \(p^{V+1}\) 后，满字符的前 \(b\) 层在野处不分歧，模 \(p\) 即 (218) 唯一最长可提升的线，证得 (222a)。这个无挠字符杀掉 \(D\) 在仅 \(p\) 分歧群的挠提升；检测 \(D\) 的普通 \(p^V\) 次扭字符在 (222) 的另一个因子上获得。因此比较各 \(s\) 的归一化雅可比和对数不能产生 (217) 所需的第二个模 \(p\) 奇读数。该限制仅涉及 Tate 模上的标量 Frobenius；同一有理点的除点上循环仍可给出其他字符。[主理想公式与 CM 型](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md) · [Greenberg，§3](https://www.numdam.org/article/CM_1980__42_3_345_0.pdf#page=9)

<a id="oriented-first-layer-ideal-from-the-opposite-coordinate"></a>

**由另一条边选定的首层有向理想。** 在 (222) 中取 \(C=K_1,\ \eta^p=\zeta,\ \tau(\eta)=\zeta\eta\)，记 \(j\) 为理想延拓。用 (98) 中实际的 \(v_b^p=O_b\)，令
\[
 M_b=\left(\frac{v_b-\eta^2}{1-\eta^2}\right)j\bar I_b,\qquad
 \mathfrak U=M_b+jI_a,\qquad J^-=\mathfrak U/\bar{\mathfrak U}.
\]
理想和取逐素最小赋值。对 (222) 构造的相容检测字符 \(\Psi_n\)，在 \(K_1\) 上有
\[
 N_{C/K}\mathfrak U=I_a,\qquad
 \Psi_1([J^-])\bmod p^V=\Psi_0(D),\qquad
 \operatorname{ord}\Psi_1([J^-])=p^2 .                         \tag{222b}
\]
特别地，若 \((J^-)^p\) 在该普通奇权商中的 Artin 值为零，即有 (96) 的一个严格首步。

由 \(O_b=(b+c\zeta)/(b+c\zeta^{-1})\) 得 \(N((v_b-\eta^2)/(1-\eta^2))=b/(b+c\zeta^{-1})\)，故 \(NM_b=(b)\)。在 \(v_b\) 的极点，\(j\bar I_b\) 正好消去极点；野素是唯一上素且范数赋值为零。因此 \(M_b\) 整。在 \(q\mid b\) 处 \(v_b\) 为单位，分子与各非平凡相对共轭之差也是单位。于是每颗底素只有一颗上素被选中，剩余次数一、原重数保持。用 \(jI_a\) 取公因子恰好只保留 \(R_b\) 上 \(a+c\zeta\) 选定的原标记，在其上以 \(v_b\equiv\eta^2\) 选上素。范数给出第一式；(118) 和 (222) 的范数相容性给第二式。其右侧在 \(\mathbf Z/p^V\) 有阶 \(p\)，在 \(\mathbf Z/p^{V+1}\) 的每个提升恰有阶 \(p^2\)。

中央边有同一检验。对 \(R\) 的原标记各任取一颗上素，保留 \(m_q=v_q(R)\)，得 \(N\mathfrak T=I_c\)（各 \(q\) 在 \(C/K\) 分裂）。则 \(\Psi_1([\mathfrak T/\bar{\mathfrak T}])\) 与所有中央选择无关，由 (195) 及 (222) 的共轭公式即得；它与 \(\Psi_1([J^-])\) 之差落在 \(p^V(\mathbf Z/p^{V+1})\)。把 \(v_b\) 改为另一全局根也不改变这个差：它将 \(\mathfrak U\) 整体平移，而 \(1+\beta\equiv1\bmod p^2\) 在阶 \(p^2\) 的像上作用平凡。此处 \(\Psi_1\) 固定。同一整数点由此规定了比较两条原边的首层读数，(217) 中抵消时仍需证明其中一个实际约束失效。[原有向根理想 (118)](#capitulation-test-for-the-common-reflected-class) · [首层选素的范数计算 (128)](#weighted-three-edge-capitulation)

将 (220a) 的同一全局根代入选素，还得到两份**指定**复理想之间的等式。取 \(A_b^p=f_3(-b/a)\)，记 \((z)_+\) 为保留正赋值的分子理想，令
\[
 \mathfrak U'=(v_b A_b-\eta^2)_+ + jI_a .
\]
则 \(N\mathfrak U'=I_a\)，且
\[
 \Psi_1([\mathfrak U'/\bar{\mathfrak U}'])=\Psi_1([J^-]).
 \tag{222c}
\]
在 \(I_a\) 的原标记 \(\mathfrak q=\mathfrak q_a(q)\) 取 \(A_b\equiv\zeta^{h_q}\bmod\mathfrak q^{m_q}\)，其中 \(m_q=v_q(R_b)\)。这样的 \(h_q\) 对每个标记存在，因为 \(f_3(-b/a)\equiv1\bmod\mathfrak q^{m_q}\)。同理 \(O_b\equiv\zeta^2\bmod\mathfrak q^{m_q}\)。从 \(\mathfrak U\) 的指定上素平移 \(\tau^{k_q}\)，使 \(v_b A_b\equiv\eta^2\)；按 \(\tau^{-k_q}\) 拉回原上素即得 \(k_q=-h_q/2\bmod p\)。其余上素不满足这个同余，故选出的唯一上素保留 \(m_q\)，范数如称。由 (222) 的相对作用和共轭的负号，两有向 Artin 值之差在 \(\mathbf Z/p^{V+1}\) 中等于
\[
 2\beta \sum_{q\mid R_b}m_q k_q\,\bar\Psi_0(e_\rho[\mathfrak q_a(q)]) .
\]
这里 \(\bar\Psi_0=\Psi_0\bmod p\)，\(\beta\) 的赋值为 \(V\)，右侧读数可任意提升。只要 \(\bar\Psi_0\) 读数非零，(220a) 就使 \(h_q\) 等于同一个 \(h_b\)。于是上式是 \(2\sum m_q\bar\Psi_0(e_\rho[\mathfrak q_a(q)])=\bar\Psi_0(D)=0\) 的倍数，得到 (222c)。故任一份有向读数被 \(p\) 消去，或两份读数不同，都导出严格首步。

<a id="augmentation-and-the-central-norm-with-prescribed-support"></a>

### 9.72 首层的有向理想差与指定素支撑的中央范数

取第二情形的本原整数点，设 \(K=\mathbf Q(\mu_p)\) 的普通类群总 \(p\)-秩为六，处于 (98) 的 A 型单侧差支，两侧偶权类均可见，非零的 \(B_b\) 在第一实圆分层主化，增长达到 (214a) 的最小值。先假定 (96) 的两个严格首步都失败。记 \(C=K(\mu_{p^2})\)，\(N,j\) 分别为范数和延拓，\(P=A_{1,\rho}\)，\(G=G_\rho\)，\(T=\tau-1\)，\(\tau(\eta)=\zeta\eta\)。理想用乘法，理想类与除子用加法；方括号加下标 \(\rho\) 表示取普通类群的 \(p\)-初部分再投影。以下不限制 (218) 中 \(W\) 的维数。

**完整奇权类群中的比较。** 令 \(L=X_\rho\)，\(M=L/pL\)。由 (222) 得到自然同构与迹公式
\[
 P=L/(pTL),\qquad G=L/TL,\qquad
 \vartheta:M\xrightarrow{\sim}\ker(N:P\to G)=TP,\quad \bar x\mapsto Tx,
 \qquad jN=p\quad\text{于 }P .                                      \tag{223}
\]
范数是从 \(P\) 到 \(G\) 的自然商映射。\(T\) 在无挠格 \(L\) 上单射，因为其唯一特征值 \(\beta\ne0\)。这给出 \(\vartheta\) 的单射性。迹多项式 \(((1+T)^p-1)/T\) 与 \(p\) 的差把 \(L\) 送入 \(pTL\)：中间项的系数都是 \(p\) 的倍数，且 \(T^{p-2}L\subset pL\)，后者由 (221)–(222) 的模 \(p\) 幂零界得到。任一范数类为 \(D\) 的提升 \(d\in P\) 因而满足 \(pd=jD\ne0\)，并且恰有阶 \(p^2\)。这里 \(j\) 在 \(G\) 上单射，因为在上述格上 \(px\in pTL\) 蕴含 \(x\in TL\)。

记 \(u=[\mathfrak U/\bar{\mathfrak U}]_\rho,\ u'=[\mathfrak U'/\bar{\mathfrak U}']_\rho\)，其中两个侧理想取自 (222b)–(222c)。若 \(\mathfrak T\) 逐颗选取 \(I_c\) 原标记的一个提升并保留原重数，置 \(d_c=[\mathfrak T/\bar{\mathfrak T}]_\rho\)。则
\[
 u'-u\in T^2P,\qquad
 d_c-u\bmod T^2P\in TP/T^2P\simeq G/pG .                           \tag{223a}
\]
右侧的差与中央所有选取以及 \(v_b,A_b\) 的选根无关。在 \(M\) 中，\(T^2P\) 对应 \(TM\)，由 (222) 知其维数为 \(\lambda_\rho-3\)。特别地，若 \(\lambda_\rho=3\)，两个指定侧理想的 \(\rho\) 类完全相等，每个中央选择也给同一个 \(\rho\) 类。

事实上，设 \(x_q=[\mathfrak q_a(q)]_\rho\bmod pG\)，提升平移 \(k_q\) 如 (222c)。经 \(\vartheta^{-1}\) 再模 \(TM\)，\(u'-u\) 给出 \(2\sum_{q\mid R_b}m_q k_q x_q\)：这里用 \(((1+T)^{k_q}-1)/T\equiv k_q\bmod T\)。在 \(x_q\ne0\) 的每一项，(220a) 迫使 \(k_q\) 取同一值。又 \(2\sum m_q x_q=D\bmod pG=0\)，故该和为零。统一平移侧面的选根也给零。中央任意单颗平移则由 (195) 给零。这证明 (223a)，也说明仅改变原素的提升无法使其 \(p\) 倍消失。若要计算中央与侧边的差，可取 \(Ny=w,\ w^p=Q/O_a\)（存在性同下文的局部论证）。从
\[
 (\mathfrak T/\bar{\mathfrak T})(\mathfrak U/\bar{\mathfrak U})^{-1}(y)^{-1}
       =\mathfrak B^{\,\tau-1}
\]
求得的 \([N\mathfrak B]_\rho\bmod pG\) 正是 (223a) 中的差。左边的理想范数为一；在每个素轨道上解系数差方程即可构造 \(\mathfrak B\)。公式 (223) 保证结果与范数原像的选取无关。

<a id="central-s-unit-norm-criterion"></a>

**中央边何时有指定支撑的范数原像。** 令 \(S\) 为 \(K\) 中在 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\) 下稳定的有限素理想集，包含 \(R\) 上全部素理想。记 \(E_{L',S}\) 为 \(L'=K,C\) 中仅在 \(S\) 上方允许有零极点的元素群，\(L_S\subset P\) 为 \(C\) 中这些素理想的 \(\rho\) 类生成的子群。置
\[
 b_D=\vartheta^{-1}(jD)\in M,\qquad
 \bar b_D=b_D\bmod TM\in G/pG .
\]
则有充要条件
\[
 Q\in N E_{C,S}
 \quad\Longleftrightarrow\quad jD\in T L_S
 \quad\Longleftrightarrow\quad b_D\in (L_S+pP)/pP\subset M .          \tag{224}
\]
并且 \(\bar b_D\ne0\)。故若确有这样的原像，\(S\) 中在 \(C/K\) 剩余次数为一的底素类在 \(G/pG\) 的投影必张成一个含 \(\bar b_D\) 的空间。若 \(\lambda_\rho=3\)，这个底层条件已充分，因为 \(TM=0\)。在任意 \(\lambda_\rho\) 下，**若 \(Q\) 有仅以中央 \(R\) 为支撑的范数原像，(96) 至少给出一个严格首步**。这包括一个在原实域中减少素支撑的实步，或一次除点后在 \(K\) 得到素支撑更小的范数一态，两者至少居其一。

证明 (224)。\(\operatorname{div}Q=p\operatorname{div}(I_c/\bar I_c)\)，相应的首层除子可取 \(p\operatorname{div}(\mathfrak T/\bar{\mathfrak T})\)，其 \(\rho\) 类由 (223) 恰为 \(jD\)。在 \(S\) 上的除子群中，理想范数的核就是 \(T\) 的像：每个分裂素轨道上要求各系数和为零，单点轨道上的系数必须为零。因此可以添加一个范数零的 \(S\)-除子消掉这项类，当且仅当 \(jD\in TL_S\)。此论证在除子、\(S\)-单位、理想类的正合列上先张量 \(\mathbf Z_p\)，再取 \(e_\rho\)。消去类后得到一个 \(S\)-单位的 \(\rho\) 分量，其范数与 \(e_\rho Q\) 的除子相同；底域普通单位在奇权 \(\rho\ne1\) 的 \(\mathbf Z_p\) 分量为零，故元素也相同。最后，\(E_{K,S}/NE_{C,S}\) 被 \(p\) 杀，因为 \(N(x)=x^p\) 对底域元素成立。\(E_{K,S}/E_{K,S}^p\) 自然嵌入 \(K^\times/K^{\times p}\)，而 \([Q]\) 由 (118) 的证明纯属 \(\rho\)。由此还原为真正 \(S\)-单位的精确范数等式。另一个等价式由 (223) 得到。

为证非零性，投影到 (222) 中检测 \(D\) 的 \(\Lambda/(T-\beta)\) 因子。\(D\) 在其底层的坐标可写为 \(p^{V-1}d\bmod \beta\)，其中 \(d\in\mathbf Z_p^\times\)。延拓后的坐标为 \(p^V d\bmod p\beta\)；用 \(T\) 作除法得到 \(b_D\) 的坐标 \(p^Vd/\beta\bmod p\ne0\)。该因子上 \(T M=0\)，故 \(\bar b_D\ne0\)。上层素类对 \(G/pG\) 的像是其底素类乘以剩余次数。由 (195)，在 \(R\) 的全部原标记及其共轭上这些奇权类均为零。于是 \(S\) 仅含中央支撑时与 (224) 矛盾，推出所述严格首步。

任意元素范数的存在性可单独确定。\(Q\) 的除子只支于 \(C/K\) 的全分解素，其他非野素处是非分歧扩张的单位范数。唯一野处的局部符号由全局互反律为零，循环 Hasse 范数定理遂给出 \(Q\in NC^\times\)。同一论证适用于除子支于 \(RR_b\) 的 \(w\)。但在双失败假设下，**每个** \(Ny=Q\) 的原像都必须在中央支撑之外至少一颗分裂素上同时有零与极，且该底素的 \(\rho\) 类模 \(p\) 非零。事实上取 \(S\) 为原像与中央支撑在 \(\Delta\) 下的闭包，用 (224) 及 \(\bar b_D\ne0\)；该素处底层赋值为零，故非零的上层赋值之和为零。不能从 \(w^p=Q/O_a\) 单独删掉这些额外素。要无条件得到首步，尚需在同一整数点上给出受限支撑的原像，或独立排除 (224) 强制的非零素类。[循环 Hasse 范数定理及证明，Milne, VIII §3](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

**障碍所在的底层直线。** (224) 中的非零向量其实可以由三条原边定位。沿 (115) 的符号约定，有
\[
 \bar b_D=\mathcal C(Q),\qquad
 \chi_z(\bar b_D)=-\chi_Q(b(z))                                   \tag{224a}
\]
对每个权 \(\nu=1-\rho\) 的普通非分歧根式 \(z\) 成立，\(b(z)\) 是其根理想的类模 \(p\)。取 \(Ny=Q\)，写 \((y)=j(I_c/\bar I_c)\mathfrak B^{\,1-\tau}\)。逐个素轨道即可解出 \(\mathfrak B\)。取类给 \(T[\mathfrak B]_\rho=jD\)，因而 \([N\mathfrak B]_\rho\bmod pG=\bar b_D\)。McCallum–Sharifi 定理 2.4 以 \(\tau\eta/\eta=\zeta\) 将这个范数类识别为 \(\mathcal C(Q)\)；所需的局部范数条件上面已证，唯一野素主，且 \(p\) 为奇数。(115) 与 \(b(Q)=D\bmod pG=0\) 给出第二式。[McCallum–Sharifi 定理 2.4](https://www.math.ucla.edu/~sharifi/pairing.pdf#page=7) · [底域互反式 (115)](#reciprocity-for-the-cyclotomic-cup-at-the-integral-point)

对 \(z_a,z_b,z_c\)，其根理想的偶权类来自原坐标素，\(\chi_Q\) 逐颗消去它们，由 (87) 及 (118) 的支撑结论即得。因此 \(\bar b_D\in W^\perp\)。若 \(\dim W=2\)，\(G/pG\) 为三维，故 \(W^\perp=\mathbf F_p\bar b_D\)。这正是 (218a) 中原侧标记可能占据的那条线。特别地，当 \(\lambda_\rho=3,\dim W=2\) 时，从 \(R\) 的支撑出发，再允许一颗 \(q\mid R_aR_b\) 上方的所有素，则 \(Q\) 有该支撑内的范数原像，**当且仅当**这颗原侧标记的 \(\rho\) 类模 \(p\) 非零。这些素在 \(C/K\) 分裂，且同一有理素上的投影仅差非零标量。一般 \(\lambda_\rho\) 下，模 \(TM\) 的这一步同样成立，(224) 还须在 \(M\) 内满足。由此可见，即使在最小的 \(\lambda_\rho\) 下，单凭原标记的共线性也不能消去额外素。

额外支撑的下界是准确的。固定中央提升 \(\mathfrak T\)，写 \(\operatorname{div}y=p\operatorname{div}(\mathfrak T/\bar{\mathfrak T})+(\tau-1)\mathfrak B_0\)，此处 \(\mathfrak B_0\) 用除子记号。由希尔伯特类域的 Chebotarev 定理，可取避开指定有限集的有理素 \(\ell\) 在 \(C/\mathbf Q\) 全分解，且某个 \(\mathfrak P\mid\ell\) 与 \(\mathfrak B_0\) 在 \(C\) 的完整理想类群中同类。确实，可在 \(C\) 的希尔伯特类域对 \(\mathbf Q\) 的 Galois 群中指定 \(\mathrm{Gal}(H_C/C)\) 内相应元素的共轭类，随后选取给出该元素的素。若 \(\mathfrak B_0-\mathfrak P=\operatorname{div}h\)，将 \(y\) 除以 \(\tau h/h\) 保持其范数为 \(Q\)，而额外除子恰为 \(\tau\mathfrak P-\mathfrak P\)。所以一个额外有理素、一处单零与一处单极总已足够。严格首步所需的改进是去掉这一对。[Chebotarev 定理，Milne V.3.23](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173)

<a id="central-lift-from-the-two-integer-roots"></a>

**另外两条边指定的中央提升。** 用有符号整数根 \(s_a^p=b+c,\ s_b^p=a+c\) 构造
\[
 Y_0=\frac{s_b+s_a\eta}{1-\eta},\qquad
 N Y_0=\beta_1+c\frac{1+\zeta}{1-\zeta},\qquad
 \mathfrak T_0=(Y_0)+jI_c,\qquad \mathfrak V_0=(Y_0)/\mathfrak T_0 .
\]
设 \(\Phi_{p^2}(X,Y)=Y^{p(p-1)}\Phi_{p^2}(X/Y)\) 为齐次圆分多项式。则
\[
 N\mathfrak T_0=I_c,\qquad
 E=N_{C/\mathbf Q}\mathfrak V_0
   =\frac{|\Phi_{p^2}(-s_b,s_a)|}{pR},\qquad
 \gcd(E,pc)=1,\qquad [\mathfrak V_0/\bar{\mathfrak V}_0]_\rho
                  =-[\mathfrak T_0/\bar{\mathfrak T}_0]_\rho .       \tag{224b}
\]
这里 \(R=N_{K/\mathbf Q}I_c>0\)。双失败时右端类恰有阶 \(p^2\)。其底层范数为 \(-D\)，故 \(E>1\)，且
\[
 2\sum_{q\mid E}v_q(E)\,\Psi_0([\mathfrak q(q)]_\rho)=-\Psi_0(D)\ne0
                         \quad\text{于 }\mathbf Z/p^V .
\]
\(\mathfrak q(q)\) 是 \(\eta\equiv -s_b/s_a\) 所选定素的底素。若这组由另外两条整数边算出的原重数在检测商中给零，(96) 即给严格首步。

为证 (224b)，原始性及费马等式给 \(\gcd(s_a,s_b)=1\)：若一素同时整除二者，则 \(a=b=-c\) 在该素下成立，从而该素整除三个坐标。两根在 \(p\) 处均为单位，且 \(p\mid s_a+s_b\)，所以分子在 \(1-\eta\) 处恰有一次零，\(Y_0\) 是代数整数且在野处为单位。在 \(I_c\) 的每颗原素上，\(v_{\mathfrak q}(\beta_1)=pm_q\)，\(v_{\mathfrak q}(c)=m_q\)，又 \((1+\zeta)/(1-\zeta)\) 为单位。因此 \(N Y_0\) 恰有 \(m_q\) 次零，且 \(Y_0\) 以同样重数选中唯一满足所示同余的提升。在 \(c\) 的其他非野素上 \(\beta_1\) 为单位，故无额外零。其余 \(q\mid E\) 均使 \(-s_b/s_a\) 在 \(\mathbf F_q^\times\) 中的阶恰为 \(p^2\)，所以 \(q\equiv1\bmod p^2\) 并且每颗只选一个标记。取理想绝对范数给出 \(E\) 的公式，取主理想 \((Y_0)\) 的有向类和相对范数给出两个类等式。(224b) 将中央选择固定为同一整数点的函数；\(E\) 上的读数也随之固定。一般原点上仍需独立控制这些新素的读数。

<a id="even-ray-reading-and-the-two-side-denominators"></a>

### 9.73 中央实步与两侧分母在同一射线类群中的读数

取第二情形的本原整数点，\(p\mid c\)，底域 \(K=\mathbf Q(\mu_p)\)、\(F=K^+\)，普通类群总 \(p\)-秩六，谱为 (89) 的 A 型，\(p\equiv1\bmod3\)。令 \(k\) 为 \(1+\rho\bmod(p-1)\) 在 \([2,p-3]\) 中的偶代表，\(H=v_p(c)\)，\(\pi=\zeta_p-1\)。令 \(Y_k\) 为 \(K\) 上仅许在 \(p\) 分歧的最大阿贝尔 pro-\(p\) 扩张的伽罗瓦群的 \(k\) 权分量。取 \(E_k=e_k(\mathcal O_K^\times\otimes\mathbf Z_p)\) 的本原生成元 \(\epsilon\)，记
\[
 L_k=e_k\zeta_p,\qquad \ell_k(u)=e_k\log_p(u)/L_k,\qquad h=v_p(\ell_k(\epsilon)).
\]
取 \(h\) 有限且 \(h\ge1\)。在 (214a) 的最小增长、两侧可见、非零首层主化且两步均失败的分支，(221) 已给 \(h=\lambda_{-\rho}\ge2\)。本文以 \(p\) 处局部互反标定 \(Y_k\)，因此与 \(p\) 互素的主理想 \((u)\) 在 \(Y_k\) 的算术 Artin 值是 \(-\ell_k(u)\bmod p^h\)。

用 (118) 的根理想，置 \(y_i=e_k\operatorname{Art}(I_i)\)（\(i=a,b,c\)）。每个 \(y_i\) 都是原标出的素理想按原重数取得的和。A 型给 \(\mathrm{Cl}(K)\{p\}_k=0\)，故 \(Y_k\simeq\mathbf Z/p^h\)。当 \(\ell_k(\beta_1)\in p^{h+1}\mathbf Z_p\) 时，对每个模 \(p\) 三阶元 \(t\) 有
\[
 y_c=0\quad\Longleftrightarrow\quad e_k[\beta_1]=0
 \quad\Longleftrightarrow\quad n_t/n_1\in F^{\times p}.                \tag{225}
\]
野处分度条件在 (221) 的分支自动成立。因此两步均失败时，中央原重数在这个有限射线商中之和恰为 \(p\) 阶。若该和为零且分度条件成立，(86) 在原实域给出支撑严格变小的一步。

**证明。** 局部对数把 \(1+\pi^2\mathcal O_{K_\pi}\) 同构到 \(\pi^2\mathcal O_{K_\pi}\)，其上方的首个主单位商只在权一。展开 \((1+\pi)^a\) 得 \(v_\pi(L_k)=k\)，而该权在 \(\pi^2\mathcal O_{K_\pi}\) 内的格为 \(\mathbf Z_pL_k\)。故 \(\ell_k\) 将局部 \(k\) 权单位格同构到 \(\mathbf Z_p\)。取逆极限的射线类群正合列在此权的普通类群商为零，惯性核是局部单位除以整体单位的闭包，得所述 \(Y_k\) 和主理想符号。由于普通 \(k\) 权为零，在张量 \(\mathbf Z_p\) 后可取 \(w\) 使 \((w)=e_k I_c\)。由 \((\beta_1)=I_c^p\)，在该权写 \(e_k\beta_1=\epsilon^A w^p\)，\(A\in\mathbf Z_p\)。模 \(p\) 的系数 \(A\) 与 \(w\) 的选择无关。于是
\[
 y_c=-\ell_k(w)=A\,\ell_k(\epsilon)/p\pmod {p^h},
\]
这里用了中央野处分度。右侧的 \(\ell_k(\epsilon)/p\) 在 \(Y_k\) 中恰为 \(p\) 阶，故第一条等价成立。由 (89)，\([n_1]\) 只可能有 \(1-\rho,k\) 两权；前者被三阶元固定，后者乘以 \(t^k\ne1\)，其分量为 \(2e_k[\beta_1]\)。实扩张 \(K/F\) 次数二，实元素在 \(K\) 内有 \(p\) 次根即可在 \(F\) 内开根，得到第二条等价。[中央实标签与严格性 (86)](#rank-six-order-three-real-edge) · [单位确切野处分度 (221)](#even-unit-depth-and-the-original-central-multiplicities)

**同一整数点的两侧。** 在 \(\mathbf Z_p\) 中定义收敛于 \(p\mathbf Z_p\) 上的函数
\[
 F_k(X)=\sum_{\substack{m\ge1\\p\nmid m}}
       \frac{(-1)^{m+1}\omega(m)^k}{m}X^m .
\]
记 \(S=F_k(c/a)+F_k(c/b)\)，则
\[
 p y_d=-F_k(c/d)\pmod {p^h}\quad(d=a,b),\qquad
 v_p(F_k(c/d))=H,\qquad v_p(S)=2H.                                   \tag{225a}
\]
确实，\(e_k\log(d+c\zeta_p)=e_k\log(1+(c/d)\zeta_p)\)；\(p\mid m\) 的项被投影消去，其余有 \(e_k\zeta_p^m=\omega(m)^kL_k\)。用 \((d+c\zeta_p)=I_d^p\) 和主理想互反即得第一式。每一侧的线性项阶恰 \(H\)。两侧合并后，线性项 \(c(a+b)/(ab)\) 的阶为 \((p+1)H-1\)，用的是 \(v_p(a+b)=pH-1\)。二次项为 \(-\omega(2)^k(c/a)^2(1+(a/b)^2)/2\)，因 \(a/b\equiv-1\bmod p\) 而阶恰 \(2H\)。保留下来的三次及更高项的阶至少 \(3H\)，所以不会改变该阶。故当 \(h>H\) 时两侧各自恰为 \(p^{h-H+1}\) 阶，当 \(h>2H\) 时它们的和恰为 \(p^{h-2H+1}\) 阶；若 \(h\le2H\)，则 \(p(y_a+y_b)=0\)。这些是两侧原重数的联合限制。要在 (225) 无条件取得中央实步，仍需把它们与中央原重数之和 \(y_c\) 联系起来。

<a id="shifted-cofactor-in-the-same-ray-group"></a>

**把余因子与两条侧边接到中央实步。** 在 (224b) 与 (225) 的共同假设下，记 \(y_E=e_k\operatorname{Art}(N_{C/K}\mathfrak V_0)\in Y_k\)，其中每颗 \(q\mid E\) 仍按 \(\eta\equiv-s_b/s_a\) 的唯一标记及 \(v_q(E)\) 计数。置 \(U=(1+\zeta)/(1-\zeta)\)，\(t_0=(a+b+2c)/(a-b)\)，\(B=B_{2,\omega^k}\)。在 (225) 的互反符号下，
\[
 y_E+y_c=-\frac{e_k\log_p(1-t_0^2U^2)}{2L_k}\pmod {p^h},\qquad
 v_p\!\left(\frac{e_k\log_p(1-t_0^2U^2)}{2L_k}\right)=2H .          \tag{225b}
\]
并且仅用另外两条边的读数即可写成
\[
 y_E+y_c+\frac{B}{\omega(2)^k}\,p(y_a+y_b)
                    \equiv0\pmod {p^{\min(h,\,4H-1)}} .              \tag{225c}
\]
若 \(h\le2H\)，则 \(y_E=0\) 当且仅当 (225) 的三阶标签在 \(F\) 开根。更一般地，若 \(h\le4H-1\)，则 \(y_E=-(B/\omega(2)^k)p(y_a+y_b)\) 在 \(Y_k\) 中成立，当且仅当该严格实步成立。任意 \(h\) 下，(225b) 右端本身给出精确目标值。双失败时，\(y_E\) 与这个目标值在 \(Y_k\) 中相差一个恰有阶 \(p\) 的元素。此处的范数、射线和与 (224b) 的奇权类全都取于同一组指定素，但两个字符的权不同。

为证公式，\(N Y_0=((a-b)/2)(1+t_0U)\)，且 \(\bar U=-U\)。由 (224b)，\(I_c\,N\mathfrak V_0=(NY_0)\)；取偶投影，乘上共轭，应用主理想互反律，即得 (225b) 第一式。\(v_p(t_0)=H\)。有限傅里叶恒等式
\[
 U^2=1+\frac2p\sum_{n=1}^{p-1}n(p-n)\zeta^n,\qquad
 e_kU^2/L_k=-2 B_{2,\omega^k}
\]
可由等比和求两次导数及广义 Bernoulli 数的定义得到。这里 \(B\) 是 \(p\) 进单位。确实 \(p-1\equiv0\bmod6,\ k\equiv2\bmod6\)，故 \(k\le p-5\)。由 \(\omega(n)\equiv n^p\bmod p^2\) 及 \(\sum n\omega(n)^k=0\)，有 \(B\equiv p^{-1}\sum_{n=1}^{p-1}n^{kp+2}\equiv B_{kp+2}\equiv 2B_{k+2}/(k+2)\bmod p\)。中间同余用幂和公式：一次项是 \(pB_{kp+2}\)，二次项为零，余项由 von Staudt–Clausen 定理均被 \(p^2\) 整除。末式为 Kummer 同余。若此数为零，Herbrand–Ribet 定理将给出非零奇权 \(1-(k+2)=-\rho-2\)，它不同于 A 型仅有的 \(\pm\rho\)（\(\rho\equiv1\bmod3\)）。[Herbrand–Ribet 定理与权的约定](https://math.berkeley.edu/~ribet/herbrand.pdf)

对数首项经投影、除以 \(2L_k\) 后为 \(B t_0^2\)。\(v_\pi(t_0^2U^2)=2(p-1)H-2\)，对数余项的 \(\pi\) 赋值至少为其两倍（\(p\ge37\)）；再除以 \(L_k\) 损失 \(k\le p-5\)，故余项属于 \(p^{4H-1}\mathbf Z_p\)。由 \(v_p(a+b)=pH-1\)，得 \(t_0^2\equiv(c/a)^2\bmod p^{4H-1}\)。在 (225a) 的两个级数之和中，一次项和三次项都含 \(a+b\)，而二次项为 \(-\omega(2)^k(c/a)^2\bmod p^{4H}\)，其余项均属于 \(p^{4H}\mathbf Z_p\)。结合 (225a) 即得精确赋值与 (225c)。目前尚未从原方程迫使 \(E\) 的这个带重射线和等于目标值。

**逐素同余的界限。** 式 (224b) 的每个 \(q\mid E\) 都使同一有理数 \(x=(b+c)/c\) 满足
\[
 P_\zeta(x)=(1+\zeta x)^p-(x-1)^p-1\equiv0
                   \pmod{\mathfrak q(q)^{v_q(E)}} .                 \tag{225d}
\]
事实上 \(1+\zeta x\equiv-a/c\) 达到所示重数，且 \(x-1=b/c\)。若 \(q\nmid a\)，这也是 \(P_\zeta(x)\) 的准确赋值，因为其分解 \(\prod_{j=0}^{p-1}(1+\zeta x+\zeta^j a/c)\) 中只有 \(j=0\) 一项有零。若 \(q\mid ab\)，代回原方程得到 \(q\mid N_{K/\mathbf Q}((1+\zeta)^p-1)\)：在 \(q\mid a\) 时 \(-b/c=1+\zeta^{-1}\)，在 \(q\mid b\) 时 \(-a/c=1+\zeta\)，两式取 \(p\) 次幂即得。

若只要求在每颗素的剩余域里存在这样的坐标，(225d) 容许任意一对奇权检测值和偶权射线值。为证此点，\(P_\zeta(X)\) 的最高项相消，次数恰为 \(p-1\)，其次项系数 \(p(1+\zeta^{-1})\ne0\)。故分裂域在 \(K\) 上的次数整除 \((p-1)!\)，与 \(p\) 互素。它与 \(C\)、(222) 的底层检测域及 (225) 的射线域的合成 \(p\)-扩张线性无关。后三个循环群分别有不同的 \(\Delta\) 权 \(0,\rho,k\)，故合成的 Galois 群为直积。对 \(K\) 用 Chebotarev 定理，可取无穷多绝对剩余次数一的素，在多项式分裂域和 \(C\) 全分解，并在另两域各有指定的 Frobenius。避开有限坏素后，取剩余根 \(x_0\)；\(P_\zeta(0)=1\)，在 \(1,-\zeta^{-1}\) 处的值也非零。令 \(c=1/x_0,\ b=(x_0-1)/x_0,\ a=-(1+\zeta x_0)/x_0\) 于剩余域中，就满足非零费马等式，且 \(b+c=1,\ a+c=-\zeta=(-\eta)^p\)，与指定首层标记相容。因而下一步需要原整数点使**所有**实际素共用同一个有理数 \(x\) 和相应原重数；逐素另选坐标不能强制 (225c) 的等式。

<a id="symmetric-ray-value-at-full-precision"></a>

### 9.74 从两条侧边的和恢复全部射线精度

保留 (225) 的秩六第二情形 A 型、中央深度及单位记号，令 \(E,y_E\) 由 (224b) 的同点构造定义。以下只需 \(1\le h\le (p-1)H-1\)；在双侧可见、非零主化、最小增长的双失败分支上，(221) 给出 \(h<p-3\)，故满足此界。用同一个射线商 \(Y_k=\mathbf Z/p^h\) 及 (225b) 的 \(B,L_k,U\)。定义
\[
 A_k(Z)=\sum_{p\nmid j,\ j\ge1}\frac{\omega(j)^k}{j}Z^j,\qquad
 J_k(Z)=-\frac{e_k\log_p(1-ZU^2)}{2L_k},\qquad
 \mathcal D_k(z)=J_k\bigl(A_k^{-1}(\omega(2)^{-k}z)\bigr).
\]
这里 \(A_k^{-1}\) 是复合逆。映射 \(\mathcal D_k:p^2\mathbf Z_p\to p^2\mathbf Z_p\) 是等距双射，故可在模 \(p^h\) 的像上取值。在原整数点有
\[
 y_E+y_c=\mathcal D_k\bigl(p(y_a+y_b)\bigr)\quad\text{于 }Y_k .
                                                                    \tag{226}
\]
于是 \(y_E=\mathcal D_k(p(y_a+y_b))\) 当且仅当中央三阶标签在 \(F=K^+\) 开根并产生严格实步。这把 (225c) 中的同一对侧根理想推广到全部 \(h\) 位；求目标值只需它们的和。

置 \(u=c/a\)。由 \(v_p(a+b)=pH-1\)，有 \(c/b\equiv-u\) 且 \(t_0=(a+b+2c)/(a-b)\equiv u\bmod p^h\)。第二式可直接用 \(t_0-u=(a+b)(a+c)/(a(a-b))\)。\(F_k\) 的幂级数系数均为 \(p\) 进整数，合并其偶次项得到 \(F_k(u)+F_k(-u)=-\omega(2)^k A_k(u^2)\)。因此 (225a) 的 \(p(y_a+y_b)\) 决定了 \(u^2\bmod p^h\)。\(A_k(Z)=Z+O(Z^2)\) 在 \(p\mathbf Z_p\) 有整系数复合逆。

为核实 \(J_k\) 的精度，写 \(b_j=e_k U^{2j}/(2jL_k)\)。则 \(b_1=-B\) 为单位；对 \(j\ge2\) 有 \(v_p(b_j)\ge-\lfloor(2j+k)/(p-1)\rfloor-v_p(j)\)。这是由 \(v_\pi(U)=-1,\ v_\pi(L_k)=k\) 及投影不降低 \(\pi\) 赋值所得。对 \(Z,Z'\in p^2\mathbf Z_p\)，\(b_j(Z^j-Z'^j)/(Z-Z')\in p\mathbf Z_p\)：因 \(k\le p-5\)，\(j=2\) 时上式仅损失一位；\(j\ge3\) 时用 \(\lfloor(2j+k)/(p-1)\rfloor\le j-1,\ v_p(j)\le j-2\)。估值实际随 \(j\) 趋于无穷。故 \(J_k\) 的差商恒为 \(-B\bmod p\)，逐位提升得等距双射。将 \(J_k(t_0^2)\) 代入 (225b) 即证 (226)。

**零射线和的唯一例外深度。** 若 \(y_E=0\)，则 \(h\le2H\) 时已有上述严格实步；\(h>2H+1\) 时与 (225) 对原点的必要条件 \(p y_c=0\) 矛盾。唯一还能容纳双失败的深度是 \(h=2H+1\)。取 \(\epsilon_\theta=e_k(1-\zeta)\) 于局部化在 \(p\) 的整 \(p\) 进单位格中（此处及下式对元素的 \(e_k\) 均按乘法投影）。唯一野素上的赋值在此非平凡权消失；(89) 保证其为全局单位格的本原元。置 \(a_\theta=p^{-h}\ell_k(\epsilon_\theta)\in\mathbf Z_p^\times\)。若 \(e_k[\beta_1]=v\theta\)，在例外深度必须满足
\[
                 v a_\theta=-B\,\bigl(c/(p^Ha)\bigr)^2\bmod p .
                                                                    \tag{226a}
\]
事实上 (225) 的单位公式给 \(y_c=p^{h-1}v a_\theta\bmod p^h\)，而 (226) 的首项给 \(y_c\equiv-B(c/a)^2\bmod p^{2H+1}\)。特别地，若 \(s_a\) 或 \(s_b\) 上有标记检测 \(\theta\)，(89) 迫使 \(v=-1\)，从而 \(a_\theta/B\) 必须等于所示单位平方。此条件失配便排除双失败。任意原点尚未证明 \(y_E=0\) 或 (226) 的目标等式。[三条单位系数 (89)](#three-linear-roots-in-type-a) · [射线判据及首项 (225)–(225c)](#even-ray-reading-and-the-two-side-denominators)

<a id="central-endpoint-cover-and-the-six-point-lattices"></a>

### 9.75 中央标签的 Kummer 覆盖与各普通商的六点格

取 (194)、(221)、(225) 的秩六第二情形 A 型分支，设两条严格首步都失败。底域为 \(K=\mathbf Q(\mu_p)\)，实域为 \(F=K^+\)。用正代表 \(\nu=p-\rho,\ k=1+\rho\)，置 \(m=p-1-k=\nu-2,\ n=m-1=\nu-3\)。这里 \(\nu\equiv0\bmod6\)，\(3\le n<p-1\) 为奇数。费马曲线 \(B\) 取有理中央尖点 \(E_0=(-1:1:0)\) 为基点，实际有理点为 \(P=(a:b:c)\)。取 \(X=-b/a\)，沿用 (220a) 的 \(f_r(X)=\prod_{i=1}^{p-1}(1-\zeta^iX)^{i^r}\)。在 \(K^\times/K^{\times p}\) 的加法记号下，
\[
 [f_m(X)/f_m(1)]=(p-1)e_k[\beta_1].
 \tag{227}
\]
这是因为 \(i^m=i^{-k}\bmod p\)，且 \(\beta_1=a(1-\zeta X)/(1-\zeta)\)，非平凡权消去 \(a\)。由 (225)，左边为零恰使任一三阶 \(t\) 的 \(n_t/n_1\) 在 \(F\) 开根并严格减少支撑。分母是这个覆盖在 \(E_0\) 的真实特化值。以下同时考虑三条有向轴 \(ab,bc,ca\)，相应参数为 \(-b/a,-c/b,-a/c\)，三份覆盖各在 \(E_0\) 归一。第三个参数在 \(E_0\) 的极点可先除去局部参数的 \(p\) 次幂，因 \(\sum i^m\equiv\sum i^{m+1}\equiv0\bmod p\)，首单位是 \(p\) 次幂；第二份的尖点值为一。各 \(f_m\) 在曲线上给几何不分歧覆盖，零点为重数可被 \(p\) 整除的尖点，极点总次数也可被 \(p\) 整除。[单位标定与三阶实步 (225)](#even-ray-reading-and-the-two-side-denominators) · [带基点的四级比较 (220a)](#explicit-cubic-weighted-root)

**用实际可提升的原系数检验。** 记甲板指数平面为 \(G=\mathbf F_p^3/\langle(1,1,1)\rangle\)，其对偶为 \(\{d_a+d_b+d_c=0\}\)。普通非超椭圆商 \(s\) 的三权 \(u,v,w\) 均非零、两两不同，且 \(s_2=uv+vw+wu\ne0\)；\(d_\sigma\) 表示这三权按 \(\sigma\in S_3\) 分配给三轴。把六个原映射都平移为在 \(E_0\) 取零，在 \(P\) 处即为 (191) 的六个原点。定义 \(D_s\subset\mathbf F_p^6\) 为使原点组合在 \(\mathbf Q\) 有 \(A_{m+1}\) 提升的原系数。其定义与整代表无关，因为 \([p]\) 经该级同源因子分解。对 \(c=(c_\sigma)\in D_s\) 置
\[
 B_s(c)(g)=\sum_{\sigma}c_\sigma\,\mathrm{sgn}(\sigma)(d_\sigma\cdot g)^n.
\]
令 \(\mathscr W\) 为所有这些齐次式在 \(\mathrm{Sym}^n(G^\vee)\) 中的张成空间，\(\mathscr W_0\) 只使用 (194) 在各商上指定的系数直线 \(V-\theta_s Z\)。记 \(A_{ij}=(g_i-g_j)^n,\ \mathscr A=\langle A_{ab},A_{bc},A_{ca}\rangle\)。三轴线性无关，因为 \(3\le n<p\) 且三个线性式的射影方向不同。则
\[
 A_{ab}\in\mathscr W\ \Longrightarrow\ [f_m(X)/f_m(1)]=0,\qquad
 \mathscr W_0\cap\mathscr A=0.                                      \tag{227a}
\]
更一般地，落在 \(\mathscr W\) 的任意三轴组合给出三份归一覆盖以相同系数取乘积后在 \(P\) 开根。

为证充分性，取 \(T_0=H_1(B(\mathbf C),\mathbf Z_p)\)，\(I\) 为甲板群环的增广理想，使用 Heisenberg 专题 §5 的符号生成元 \(\kappa'\)。原映射 \(L_{\mathrm{id}}\) 把 \(\kappa'\) 送到商 Jacobian 同调格的 \(\pi\) 倍格的生成元，而 \(L_\sigma\kappa'=\mathrm{sgn}(\sigma)L_{\mathrm{id}}\kappa'\)。对 \((g-1)^n\kappa'\)，每个增广因子在商上贡献 \(\zeta^{d_\sigma\cdot g}-1\)。其像已在 \(\pi^{n+1}=\pi^m\) 倍格中，除以 \(\pi^m\) 后模 \(\pi\) 得 \(B_s(c)\)，相差每个商统一的非零标量。因此 \(A_m\) 是共同低层，读取此字符恰需 \(A_{m+1}=A_{\nu-1}\)。对 \(f_m\) 重排指数作 \(n\) 次差分，得到非零倍的 \((g_i-g_j)^n[f_1]\)，系数含因子 \(m!\ne0\bmod p\)；常权项对应 \(1-X^p\)，在费马曲线上为 \(p\) 次幂。\(f_1\) 在 \(\kappa'\) 上非零，循环置换保留该标量，故三轴可共同归一。两类字符都消去 \(I^{n+1}T_0+pT_0\)。因 \(n!\) 可逆，在对角 \((g-1)^n\) 的一致由极化给出在整个 \(I^nT_0\) 的一致。[同调生成元与商的作用，§5](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md) · [几何和算术权的比较 (220a)](#explicit-cubic-weighted-root)

具体地，对表示该齐次式所需的有限多个商和系数，取它们 \(A_m\) 拉回的带基点共同连通覆盖。其几何同调在 \(T_0\) 中的像 \(H_0\) 含 \(I^nT_0+pT_0\)，因为各拉回都经曲线的阿贝尔同调分解，且 \(p\) 在商格上是 \(\pi^{p-1}\) 乘单位。每个单步字符在 \(H_0\) 上由相应同调像除以 \(\pi^m\) 定义。领先式一致后，差字符只可能来自 \(H_0/(I^nT_0+pT_0)\)。此群是 \(T_0/(I^nT_0+pT_0)\) 的子模，其算术分次权只在 \(2,\ldots,n+1\)：\(T_0/(I,p)T_0\) 是权二的 Heisenberg 线，而每个增广因子提高一权。单步核权为 \(m+1=n+2<p-1\)，\(f_m\) 字符也有此权，因 \(\sigma_r[f_m]=r^{-m}[f_m]\) 且 Kummer 配对值在 \(\mu_p\)。故差字符为零。首项比较在此给出带基点覆盖的同一字符；在 \(E_0\) 取指定根消去算术常数扭。共同拉回的连通分量组是所用同源核直积的商，分次均为 \(\mathbf F_p(j)\)，\(1\le j\le m+1<p-1\)，故无非零有理不变元。因此 \(P\) 的联合有理提升与基点提升同属带基点连通分量，其在对应 Kummer 纤维的像即给出 \(K\) 中的根。

**校准直线的检验。** 令 \(s_3=uvw,\ \delta=(u-v)(u-w)(v-w),\ C_*=4\kappa_*+1\)。由 (194) 和 Heisenberg 专题的 \(E_2=-\delta/s_3\) 得 \(\theta_s=-C_*s_3/\delta\)。校准符号中 \(V,Z\) 的系数（已计入 \(\mathrm{sgn}(\sigma)\)）分别是 \(x_{d_{\sigma,c}},\mathrm{sgn}(\sigma)\)，其中 \(\sum_t x_t=1,\ \sum_t x_tt=0\)。因 \(n<p\)，对偶齐次式 \(J\) 与 \((d\cdot g)^n\) 的配对可标定为 \(J(d)\)。以下三个 \(n\) 次式都消去每个校准符号：取两个独立线性式 \(l\) 的 \(l\,s_2^{(n-1)/2}\)，以及 \((\delta-3C_*s_3)s_2^{(n-3)/2}\)。确实，\(V,Z\) 的一次矩均为零；它们在 \((\delta,s_3)\) 上的值分别为 \((0,2s_3)\)、\((6\delta,0)\)。在循环轴方向 \((1,-1,0),(0,1,-1),(-1,0,1)\) 上，\(s_2=-1,\ s_3=0\)，\(\delta\) 为同一非零值。前两式的取值张成坐标和为零的平面，第三式给非零常向量。因此三式在 \(\mathscr A\) 的限制独立，证毕 (227a) 第二式。[系数与共同相位 (194)](#weighted-first-lift-at-the-marked-cusp) · [\(E_2\) 与拉格朗日权，§§1、5](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md)

**\(\rho>\nu\) 时的全部六点格。** 在此半区，
\[
 \operatorname{codim}_{\mathbf F_p^6} D_s\le1\quad(\text{每个普通商}),\qquad
 \dim_{\mathbf F_p}(\mathscr W\cap\mathscr A)\ge2.                    \tag{227b}
\]
确实，原格模 \(p\) 映入六维饱和空间 \(T_s\)，且 \(D_s\) 是到达 \(A_{\nu-1}\) 的子空间的原像。原点和饱和代表都可按 (191) 取在 \(P^1\)，其有理 \(p\)-尖点挠差为零。六方向分次的秩和恰为六，能阻在第 \(j\) 步的维数等于普通权 \(j\) 的维数。早于 \(\nu\) 的唯一非零权是 \(-\rho\) 的正代表 \(\nu-1\)，其维数为一。这给出第一式；正 Smith 指数的原方向本身为 \(p\) 倍，自然也在 \(D_s\)。[有理提升滤过与普通权，§3](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [实际原格与 Smith 基 (191)、(197)](#ordinary-splitting-away-from-the-common-phase)

设 \(J_1,J_2\in\mathscr W^\perp\) 为对偶 \(n\) 次式。在每个普通商，其六个斜率的取值向量均落在同一个至多一维空间（由 \(D_s^\perp\) 乘以置换符号得到）。故对于每个换位 \(\sigma\)，齐次式 \(J_1(d)J_2(\sigma d)-J_2(d)J_1(\sigma d)\) 在全部普通射影斜率上为零。全部 \(p+1\) 个斜率中，三处有零权，三处有重复权，两处有 \(s_2=0\)，余下 \(p-7\) 处均为普通商；上述式子还在换位的两个射影不动点自动为零，一为零权、一为重复权。次数 \(2n=2\nu-6\le p-7\)，所以该式恒零。代入任意两条循环轴（交换时允许同时改变定向符号），得 \(J_1,J_2\) 的三轴取值向量的所有二阶子式为零。于是 \(\mathscr W^\perp\) 在三轴上的限制维数至多一，对偶即得 (227b)。

(227b) 没有确定这个平面的位置。譬如归一化的三轴和若能开根，只给 (89) 的系数 \(v+x_a+x_b=0\)，与 \((-1,0,1)\) 及 \((-1,1,0)\) 都相容。若再有独立关系使 \(A_{ab}\) 属于已开根组合的空间，(227) 才给出中央严格实步。若 \(\rho<\nu\)，较早的 \(\rho\) 权还可贡献三维障碍，不能套用 (227b) 的余维一论证。

<a id="simultaneous-integral-realization-at-selected-primes"></a>

### 9.76 同一组整数在有限组标记素数处的实现

保留 (225d) 的域与权。设 \(K=\mathbf Q(\zeta_p)\)，\(C=K(\eta)\)，\(\eta^p=\zeta=\zeta_p\)，\(H_\rho\) 为 (222) 的底层检测域，\(H_k\) 为 (225) 的射线类域。给定这后两个域在 \(K\) 上的一列有限 Frobenius 值对，给定每项的正重数 \(m_i\) 与精度 \(N_i\)，并固定 \(H\ge3,\ N_p\ge1\)。可以选择互异的 \(q_i\equiv1\bmod p^2\)、具有指定 Frobenius 值的 \(K\)-素理想及其在 \(C\) 中的标记，并取同一组两两互素的非零整数 \(a,b,c\)，使 \(q_i\nmid abc\) 且
\[
 \begin{gathered}
 b+c=1,\quad a+c=t^p,\quad p(a+b)=U^p,\quad
 v_p(c)=v_p(U)=H,\quad v_p(a+b)=pH-1,\\
 v_{q_i}(\Phi_{p^2}(-t,1))=m_i,\qquad
 0\ne a^p+b^p+c^p\equiv0\pmod{p^{N_p}\prod_i q_i^{N_i}} .
 \end{gathered}                                                     \tag{228}
\]
这里 \(t\) 可取为满足 \(v_t(b)=1\) 的正素数，标记由 \(\eta\equiv-t\bmod q_i^{m_i}\) 指定，(225d) 中各处的有理数均为 \(x=1/c\)。因此，即使三个线性幂等式均在整数中成立，且两条侧余因子 \(|a|,|b/t|\) 都是整数，指定有限部分的原重数与局部费马方程仍容许任意上述 Artin 值。真正费马点还要求中央根整除 \(c\)，并由完整余因子 \(E\) 决定其余全部标记与重数。

**证明。** 令 \(L/K\) 为 \(P_\zeta\) 的分裂域。该多项式次数为 \(p-1\)，所有根均为单根。若 \(P_\zeta(x)=P'_\zeta(x)=0\)，则 \((1+\zeta x)/(x-1)=\zeta\alpha\)，其中 \(\alpha^{p-1}=1,\ \alpha\ne1\)，代回得 \((\alpha-1)^{p-1}=(1+\zeta)^p\)。两边所在的圆分域 \(\mathbf Q(\mu_{p-1})\) 与 \(K\) 之交为 \(\mathbf Q\)，而 \(\zeta\mapsto\zeta^2\) 改变右端的复绝对值。记诸根为 \(x_j\)，置 \(w_j=p(1-\zeta-2/x_j)\)。利用 \(P_\zeta(0)=1,\ P_\zeta(2/(1-\zeta))=-1\) 得
\[
                    \prod_j w_j=-[p(1-\zeta)]^{p-1}.
\]
令 \(M=CH_\rho H_k\)。其最大初等子扩张的 Kummer 根基仅有权 \(1,\nu,-\rho\)，分别对偶于 Galois 权 \(0,\rho,k\)。上式右端的权 \(k\) 分量为 \((p-1)\theta\ne0\)，这里用 (89) 的 \(\theta=e_k[1-\zeta]\) 及 A 型的 \(k\notin\{1,\nu,-\rho\}\)。由于 \([L:K]\mid(p-1)!\)，底域的幂类向 \(L\) 单射，\(LM/L\) 的初等根基正是原根基的限制。故至少有一个固定的 \(w_j\) 使 \(L(\sqrt[p]{w_j})\) 与 \(LM\) 在 \(L\) 上线性无交。对该乘积扩张在 \(L\) 上用切博塔廖夫定理，取绝对剩余次数一的素理想，使其在新增根域和 \(C\) 分裂，并给出所指定的两个 Frobenius 值。可避开 \(2p\)、根的分母、判别式和 \(x_j(x_j-1)(1+\zeta x_j)w_j\) 的支撑；这些因子非零。相对 \(K\) 的三个 Galois 因子独立，见 (225d)。[切博塔廖夫定理，Milne V.3.23](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173)

在选定的 \(\mathbf Q_{q_i}\) 嵌入记 \(\eta\) 的像为 \(\eta_i\)。对每个 \(i\) 规定 \(t\equiv-\eta_i+q_i^{m_i}\bmod q_i^{m_i+1}\)，同时规定 \(t\equiv3\bmod4\)、\(t\equiv-1+p^{H-1}\bmod p^H\)。这些条件给出一个与模数互素的同余类，故可取正素数 \(t\)。圆分多项式在 \(\eta_i\) 处模 \(q_i\) 的根简单，因而 (228) 的重数恰为 \(m_i\)。置 \(D_t(z)=(t^p-z)^p+(1-z)^p+z^p\)。在 \(q_i\) 处有 \(D_t(z)\equiv-z^pP_\zeta(1/z)\)。由单根 \(1/x_j\) 提升得单位根 \(z_i\in\mathbf Z_{q_i}\)。因 \(p(t^p+1-2z_i)\) 的剩余类为 \(w_j\)，它又有单位 \(p\) 次根 \(U_i\)。[算术级数中的狄利克雷定理](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf#page=1)

在 \(p\) 处令 \(z_0=(t^p+1)/2\)。由提升指数公式 \(v_p(z_0)=H\)，且 \(D_t(z_0)=z_0^p,\ v_p(D_t'(z_0))=1\)。亨泽尔引理给出根 \(z_*\)，满足 \(v_p(z_*-z_0)=pH-1\)。令 \(b_*=1-z_*,\ d=t^p+1-2z_*\)。展开 \((-b_*+d)^p+b_*^p=p d B_*\) 得 \(B_*\equiv b_*^{p-1}\equiv1\bmod p^2\)。于是 \(p d=-z_*^p/B_*\) 在 \(\mathbf Q_p\) 中有 \(p\) 次根 \(U_*\)，且 \(v_p(U_*)=H\)。

取偶整数 \(U\) 在 \(p\) 及各 \(q_i\) 处分别充分逼近 \(U_*,U_i\)，定义
\[
 c=(t^p+1-U^p/p)/2,\qquad b=1-c,\qquad a=t^p-c .
\]
另令 \(U^p\equiv p(2t-1+t^p)\bmod t^2\)。因 \(t\equiv-1\bmod p\)，单位群 \((\mathbf Z/t^2)^\times\) 上取 \(p\) 次幂为自同构，故能使 \(b\equiv t\bmod t^2\)。对每个奇素数 \(\ell\mid t^p-1\) 令 \(U\equiv1\bmod\ell\)。它们均异于 \(p,t,q_i\)，因为 \(t^p\equiv-\zeta\bmod q_i\)。中国剩余定理使全部条件相容。此时 \(c\) 为偶数；\(b+c=1\)，\(\gcd(a,c)\) 的素因子只能是 \(t\)，而 \(c\equiv1\bmod t\)；\(\gcd(a,b)\) 的奇素因子须整除 \(t^p-1\)，却由上述同余有 \(b\not\equiv0\bmod\ell\)。局部连续性给出指定精度及野深度。在每个 \(q_i\) 处再取精度至少 \(m_i+1\)。因 \(v_{q_i}(t^p+\zeta)=m_i\) 且 \(-a/c\) 是单位，两单位的 \(p\) 次方之差与其差同重数，故标记处还有 \(v_{\mathfrak q_i}(P_\zeta(1/c))=m_i\)。剩下的 \(U\) 构成无穷同余类，非零多项式 \(D_t(c)\) 仅排除有限个取值，即得 (228)。

**单独施加中央整除。** 若在 (228) 中将 \(v_t(b)=1\) 改为 \(U\mid c,\ \gcd(U,c/U)=1\)，仍可实现所有指定局部数据、两两互素及三个线性幂等式。先在上述 \(q_i,p\) 的邻域选定局部的 \(t,U\)，再用中国剩余定理固定 \(U=2p^H u_0\)，其中 \(u_0\) 为奇数且与 \(p\prod q_i\) 互素。最后用狄利克雷定理在已选邻域取任意大的正素数 \(t\)，并要求 \(t\equiv3\bmod8,\ t\equiv-1+|u_0|\bmod u_0^2\)，避开 \(U^p-p\) 的有限素因子。局部连续性保持各精度。对每个奇 \(\ell\mid u_0\)，\(v_\ell(t^p+1)=v_\ell(u_0)\)，故 \(v_\ell(c)=v_\ell(U)\)；在 \(2,p\) 处也分别相等。\(t\mid c\) 会给 \(t\mid U^p-p\)，而 \(a,b\) 的任一奇公素必须同时整除 \(t^p-1,U\)，与所选同余矛盾（\(p\nmid ab\)）。令 \(R'=|c/U|,\ V=U^p/p\)。因 \(p\nmid R'\)，
\[
 pR'\mid\Phi_{p^2}(-t,1)\quad\Longleftrightarrow\quad R'\mid\Phi_p(1-V).
\]
这用到 \(t^p\equiv V-1\bmod R'\) 及 \(p\mid\Phi_{p^2}(-t,1)\)。右边的圆分值是固定的正整数，而 \(R'\) 随 \(t\) 趋于无穷。因此单加中央根整除仍可与完整余因子整除不相容。这一变式没有同时指定侧条件 \(t\mid b\)。

<a id="central-test-at-one-actual-cofactor-prime"></a>

### 9.77 在余因子的一颗原标记上读取中央障碍

沿用 (225)–(226) 的第二情形、秩六 A 型、中央野处深度条件及记号，令 \(m=p-1-k,\ d=p-1\)。对 \(1\le i\le d/2\) 置
\[
 q_i=((1-\zeta^i)(1-\zeta^{-i}))^{-1},\qquad
 H_m(Z)=\prod_{i=1}^{d/2}(q_i-Z)^{i^m},\qquad
 T_\zeta(X)=-\frac{(1+\zeta X)(X-1)}{((1-\zeta)X-2)^2}.
\]
取 \(E\) 的任一原标记 \(\mathfrak q\)，令 \(\psi_\mathfrak q\) 为剩余域单位模 \(p\) 次幂到 \(\mathbf F_p\) 的任一同构，记 \(x=(b+c)/c\)。若 \(\psi_\mathfrak q(\theta)\ne0\)，则
\[
 y_E=\mathcal D_k(p(y_a+y_b))+
 p^{h-1}a_\theta\,
 \frac{\psi_\mathfrak q(H_m(T_\zeta(x)))}{\psi_\mathfrak q(\theta)}
 \pmod{p^h}.                                                        \tag{229}
\]
特别地，若剩余值 \(H_m(T_\zeta(x))\) 是 \(p\) 次幂，则任一三阶标签给出 \(F\) 内素支撑严格减少的一步。这只需要一颗实际素因子，无须知道其余素因子的 Artin 值。任意两颗能检测 \(\theta\) 的原标记给出同一个商。

**证明。** 置 \(\tau=ab/(a+b)^2\)。将 (227) 的 \(i,-i\) 配对，利用 \(m\) 偶且 \(\sum_{i=1}^{d/2}i^m=0\bmod p\)，在 \(K^\times/K^{\times p}\) 中得到
\[
 [H_m(\tau)]=(p-1)e_k[\beta_1]=-v\theta .
\]
事实上，配对后的每项是 \(((a+b)/a)^2(q_i-\tau)\)。在原标记上 \(b/c=x-1,\ -a/c\equiv1+\zeta x\)。若 \(q\mid E\)，则 \(q\nmid pc(a+b)\)，后一互素性由原费马等式推出。若某个 \(a+b\zeta^i\) 在该素上为零，取 \(p\) 次幂也会给 \(q\mid c\)。所以 \(T_\zeta(x)\) 的分母可逆，\(\tau\equiv T_\zeta(x)\)，且每个被读的因子都是单位。(225) 给出 \(y_c=p^{h-1}a_\theta v\)，再用 (226) 即得 (229)。[中央覆盖 (227)](#central-endpoint-cover-and-the-six-point-lattices) · [全部射线精度 (226)](#symmetric-ray-value-at-full-precision)

**对全部剩余根取范数。** 在次数 \(d\) 的可分代数 \(D=K[X]/P_\zeta(X)\) 中写 \(u=X\bmod P_\zeta\)，\(P_\zeta\) 如 (225d)。在底域的幂类群中有
\[
 [N_{D/K}H_m(T_\zeta(u))]
 =[p]+\sum_{j=1}^{p-1}\bigl(j^m-(j+1)^m\bigr)[1-\zeta^j]
 =-\sum_{l=1}^{m-1}\binom ml\sum_{j=1}^{p-1}j^l[1-\zeta^j].       \tag{229a}
\]
令 \(A=-1-\zeta u,\ B=u-1\)。因 \(P_\zeta(2/(1-\zeta))=-1\)，\(A+B\) 可逆。配对后 \(H_m\) 的类等于 \(\prod_{i=1}^{p-1}((A+B\zeta^i)/(1-\zeta^i))^{i^m}\) 的类。\(P_\zeta\) 的首项系数是 \(L=p(1+\zeta^{-1})\)。对 \(i\ne1\)，线性分子消失处 \(1+\zeta u=\zeta^i(u-1)\)，故 \(P_\zeta=-1\)，且该分子的范数为 \(-(\zeta^i-\zeta)^d/L\)。对 \(i=1\) 分子恒为 \(-1-\zeta\)。代入各范数，利用 \(\sum_{i\ne1}i^m=-1\bmod p\) 以及 \(1+\zeta^{-1}=\zeta^{-1}(1+\zeta)\)，即得首式。次式用 \(\prod_{j=1}^{p-1}(1-\zeta^j)=p\)。各内和分别为权 \(-l\)，因此整个范数的权 \(k=-m\bmod d\) 投影为零。

**一批能给严格下降的有理素。** 若 \(P_\zeta\) 在 \(K\) 上不可约，则存在仅依赖 \(p,k\) 的正密度有理素集合，去掉有限坏素后满足
\[
 q\equiv1\bmod p^2,\qquad q\mid E\ \Longrightarrow\
 n_t/n_1\in F^{\times p}\quad(\operatorname{ord}_p(t)=3).            \tag{229b}
\]
这里集合中的素在每个底域标记都检测 \(\theta\)，且对每个剩余根都使 (229) 的分子为零。还可要求至少一个剩余根允许中央线性幂 \(p(a+b)\) 在当地开根。不可约性的一个充分条件为 \(\operatorname{ord}_p(2)=p-1\)。取 \(\pi=\zeta-1\)，用 \(p/\pi^{p-1}\equiv-1\bmod\pi\) 可知 \(P_\zeta(Y/\pi)\) 为整系数、首项系数为单位，约化为 \(1-2Y^{p-1}\)。剩余 Frobenius 在根上乘 \(1/2\)，在此阶数条件下传递。

为证 (229b)，令 \(L_*/K\) 为 \(P_{\zeta^r}\) 全部共轭多项式的共同分裂域。其 Galois 群 \(G\) 嵌入若干 \(S_{p-1}\) 的乘积，阶素于 \(p\)。在 \(L_*^\times/L_*^{\times p}\) 中令 \(V\) 由 \([\zeta]\) 以及所有共轭多项式在各根上的相应 \(H_m(T)\) 值生成。若 \(\theta\in V\)，对 \(G\) 取平均。不可约性使每个单根的平均等于其全范数类除以 \(d\)；由 (229a)，各共轭范数都缺权 \(k\)，而 \([\zeta]\) 有权一。这与底域幂类向 \(L_*\) 单射及 \(\theta\ne0\) 矛盾。

同理，对任一根 \(u_j\)，(228) 中的 \(w_j=p(1-\zeta-2/u_j)\) 满足 \([w_j]\notin V+\mathbf F_p\theta\)。事实上，(229a) 的权 \(-l\) 取正代表均大于 \(k>2\)，故所述空间的 \(G\)-平均没有权二。但 \(\prod_j w_j=-[p(1-\zeta)]^d\) 的权二非零：取 \(\zeta^{1/2}\in\mu_p\)，则 \(((1+\zeta)/(2\zeta^{1/2}))^2=1+\pi^2/(4\zeta)\)。该单位在野处的 \(U_2/U_3\) 中非零，此商为权二；\(U_j=1+\pi^j\mathcal O_{K_\pi}\)，\(U_1^p\subset U_3\)。于是 \(e_2[1+\zeta]=3e_2[1-\zeta]\ne0\)。据此，在相应 Kummer 扩张中可选一个自同构，令它在 \(V,[w_j]\) 上为零而在 \(\theta\) 上非零。在有理数上的正规闭包取其延拓，应用切博塔廖夫定理。\(V\) 在全部共轭下稳定，\(\theta\) 张成 Galois 稳定直线，故所得有理素在每个标记均满足上述开根与检测条件。在一个指定标记，\(w_j\) 也是剩余 \(p\) 次幂；(228) 的单素提升同时满足三条线性幂等式和局部费马等式。取素时除去分母和判别式的素因子即可。这个密度结论尚未迫使实际整数 \(E\) 含有集合中的素因子。[局部实现与 \(w_j\) 的范数 (228)](#simultaneous-integral-realization-at-selected-primes) · [切博塔廖夫定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173)

**可约时的充要条件。** 写 \(P_\zeta=L\prod_{s=1}^r P_s\)，其中 \(P_s\) 为 \(K\) 上的首一不可约因子。在 \(D_s=K[X]/P_s\) 中记 \(u_s=X\bmod P_s\)，令 \(b_s=N_{D_s/K}H_m(T_\zeta(u_s))\)。有
\[
 \theta\notin V\quad\Longleftrightarrow\quad e_k[b_s]=0
   \ \text{对每个 }s,\qquad
 \sum_s e_k[b_s]=0.                                                  \tag{229c}
\]
这刻画了何时存在一族素，在共同分裂域完全分裂、检测 \(\theta\)，并让所有剩余根的 \(H_m\) 同时开根。可约时单根 \(w_j\) 的额外条件另需检验。为证此式，\(G\) 的轨道平均把单根替换为相应部分范数除以 \(\deg P_s\)。域 \(L_*\) 中各根均在 \(p\) 外整，由 (229a) 证明中线性因子的单位范数及 \(A+B\) 的同类范数可知 \(H_m(T_\zeta(u_s))\) 在 \(p\) 外为单位。因此各 \(b_s\) 为 \(p\)-单位。非平凡偶权 \(k\) 的底域 \(p\)-单位模 \(p\) 次幂只有一维，由 \(\theta\) 生成。又因 \(V\) 包含所有共轭，任一非零 \(e_k[b_s]\) 都使 \(\theta\in V\)；反向蕴含由平均得出。总和为零由 (229a)。野处约化的各不可约因子次数都是 \(\operatorname{ord}_p(2)\)，且剩余根互异。故每个 \(\deg P_s\) 都是该阶数的倍数，在 (229c) 中至多需判定 \(r-1\le (p-1)/\operatorname{ord}_p(2)-1\) 个投影。

**全体原重数给出的零和。** 固定 \(\mu_p\simeq\mathbf F_p\)，用 \(T_\theta/K\) 的同一个算术 Artin 特征 \(\chi_\theta\) 读取全部标记。由 \(N_{C/K}(Y_0)\) 的理想分解和 (89)，
\[
 \sum_{q\mid E} v_q(E)\chi_\theta(\mathfrak q(q))
       =-\chi_\theta(I_c)=0,\qquad
 2\sum_{q\mid E} v_q(E)\Psi_0(\mathfrak q(q))=-\Psi_0(D)\ne0         \tag{229d}
\]
其中第二式以双失败为假设。第一式用到 \(T_\theta/K\) 处处不分歧，且 \(I_c\) 的支撑在其中完全分裂。所以一个素若是唯一检测 \(\theta\) 的原标记，其重数必被 \(p\) 整除。将 (229) 的各分子按原重数取和，同样得到零；该线性求和消去了待求的 \(v\)。

这两个总和容许一切所选标记都在 \(T_\theta\) 分裂，即使保留 (228) 的共同整数和局部精度。确实，令 \(U/L_*\) 由上文的 \(\zeta,\theta\)、全部共轭的 \(H_m(T)\) 和 \(w_j\) 的 \(p\) 次根生成。这些数在 \(p\) 外均为单位，对 \(w_j\) 可由 (228) 的乘积及 \(u_j\) 在 \(p\) 外可逆看出。\(U\) 与 (228) 中 \(H_\rho H_k\) 在 \(K\) 上线性无交：检测 \(D\) 的模 \(p\) 根类权为 \(\nu\)，由 (218a) 其根理想类非零，故它无 \(p\)-单位代表（唯一野素为主）。\(H_k\) 的模 \(p\) 根类权为 \(-\rho\)，而底域 \(p\)-单位的奇分量仅有权一。权不同，任何非零组合都无 \(p\)-单位代表。若其限制落入 \(U/L_*\) 的根基，取回底域的范数并用 \(p\nmid[L_*:K]\) 即矛盾。两个检测域的合成是阿贝尔 \(p\)-扩张，任何非平凡交域都会含一个被上述论证排除的 \(p\) 次子域。故可在 \(U\) 完全分裂的素上独立指定原有两项奇权与射线 Frobenius 值，再用 (228) 实现有限组共同整数同余。这里没有指定实际 \(E\) 的完整素因子分解。

<a id="integral-cofactor-at-its-full-central-support"></a>

### 9.78 完整中央余因子的整除与原重数同余

仍取第二情形的同一原整数点。用 \(u_c\) 表示带符号的**整个**中央根，令
\[
 u_c^p=p(a+b),\quad R=N_{K/\mathbf Q}I_c=-c/u_c>0,\quad
 M=a+b+c,\quad M_0=M/u_c.
\]
其中 \(\gcd(R,u_c)=1,\ p\mid u_c,\ v_p(u_c)=v_p(c)=H\)。由 \(M_0=u_c^{p-1}/p-R\) 得 \(\gcd(M_0,pu_cR)=1\)。设 \(s_a^p=b+c,\ s_b^p=a+c\)，用 (224b) 的完整 \(E\)。则
\[
 u_c M\mid E-R^{p-1},\quad v_p(E-R^{p-1})=2H,\quad
 E/(pu_c)\in\big((\mathbf Z/|RM_0|\mathbf Z)^\times\big)^p .        \tag{230}
\]
第三式在 \(R\) 上采用秩六的 (87)，在 \(M_0\) 上只用整数等式。模数为一时相应条件为空。第一式还给 \(\gcd(E,u_cM)=1\)。

**证明。** 取整系数多项式
\[
 f(z)=\frac{(a+z)^p+(b+z)^p}{a+b+2z},\qquad
 D(z)=\frac{f(z)-f(0)}{z(a+b+z)}.
\]
在 \(z=-a-b\) 处分子差为零，因为两坐标变为 \((-b,-a)\) 且 \(f\) 的齐次次数 \(p-1\) 为偶数。在 \(\mathbf Z[a,b,z]\) 中先除去 \(z\) 再除去首一因子 \(z+a+b\)，故 \(D\) 也有整系数。由原费马等式得 \(f(0)=pR^p\)，又 \(f(c)=\Phi_{p^2}(-s_b,s_a)=pRE\)。这里齐次圆分值为正。因此 \(p(E-R^{p-1})=-u_c M D(c)\)。置 \(S=a+b,\ d=a-b\)。展开
\[
 f(z)=2^{1-p}\sum_{j=0}^{(p-1)/2}\binom p{2j}d^{2j}(S+2z)^{p-1-2j}.
\]
对各偶次幂取差并除以 \(z(S+z)\)。\(p\mid S,c\)，平方项贡献 \(4\cdot2^{1-p}\binom p3 d^{p-3}\)；高次项都被 \(p^2\) 整除（\(p\ge 7\) 时最高次项也满足），常数项消失。因此
\[
 D(c)/p\equiv 2^{3-p}(p-1)(p-2)d^{p-3}/6\ne0\bmod p.
\]
这证明前两式。模 \(|M_0|\)，\(E\equiv R^{p-1},\ R\equiv u_c^{p-1}/p\)，故 \(E/(pu_c)\equiv(u_c^{p-2}/p)^p\)。

最后设 \(q^e\parallel R\)。在原中央标记 \(\mathfrak q\) 上有 \(-a/b\equiv\zeta\bmod\mathfrak q^{pe}\)，且 \(q\nmid pu_cab(a+b)\)。对 \(f(c)\) 在零点展开至一次，用 \(c=-u_cR\)，得到
\[
 E\equiv-u_c\frac{a^{p-1}+b^{p-1}}{a+b}
   \equiv-u_c b^{p-2}\frac{1+\zeta^{-1}}{1-\zeta}
                   \pmod{\mathfrak q^e}.                             \tag{230a}
\]
此处 \(b\equiv s_a^p\)，且 \(p(1-\zeta)b\equiv u_c^p\)。由 (87)，所有 \(1-\zeta^i\) 在中央素的局部幂类相同，故 \(1+\zeta^{-1}=(1-\zeta^{-2})/(1-\zeta^{-1})\) 是局部幂。于是 \(E/(pu_c)\) 在剩余域为 \(p\) 次幂。\(q\) 在 \(K\) 中完全分裂，且 \(q\ne p\)，此根可提升至每个原重数 \(q^e\)。中国剩余定理给 (230)。这些 \(q\mid R\) 已在 \(T_\theta\) 中分裂；(230) 约束有理数 \(E\) 的剩余类，尚未决定其各素因子的有向读数 (229)。[中央素上的幂类 (87)](#reflection-at-the-original-cofactor-primes) · [余因子的有向读数 (229)](#central-test-at-one-actual-cofactor-prime)

**直接互反计算的权。** 虽然 \(Y_0\) 已在首层选定每颗素，(230) 的有理数 \(d_0=E/(pu_c)\) 仍有权零。令 \(C=\mathbf Q(\mu_{p^2})\)，取驯性子群 \(\Delta\subset\mathrm{Gal}(C/\mathbf Q)\)。对任何 \(z\in e_k(C^\times/C^{\times p})\)，包括 \(e_k[Y_0]\)，在每个 \(\Delta\)-素轨道 \(\mathcal O\) 上分别有
\[
               \prod_{w\in\mathcal O}(d_0,z)_{w,p}=1 .               \tag{230b}
\]
这里为取值在 \(\mu_p\) 的局部 Hilbert 符号。乘积随 \(\sigma_r\in\Delta\) 一方面按值域受 \(r\) 次幂作用，另一方面由双线性及 \(d_0\) 不变受 \(r^k\) 次幂作用。因 \(k\ne1\bmod(p-1)\)，乘积为一。这在每个轨道已成立，故把这两项直接代入首层全局互反律不会给出不同有理素间的新关系。若保留第二项的权 \(k\)，另一项须有权 \(1-k=-\rho\) 才能得到非平凡的轨道乘积。(225) 的射线特征正有这个对偶根类权；尚缺把 (230) 的开根信息传到这条权线的构造。

<a id="complementary-radical-with-the-prescribed-cofactor-divisor"></a>

### 9.79 指定余因子除子的互补权根类

沿用 (118)、(224b)、(225) 的秩六第二情形 A 型单侧差双失败分支。置 \(j=-\rho,\ k=1+\rho\)（权取模 \(p-1\)），\(d=p-1,\ \beta=\beta_1,\ A=N_{C/K}Y_0=\beta+c(1+\zeta)/(1-\zeta)\)，\(\mathfrak E=N_{C/K}\mathfrak V_0\)。因此 \((A)=I_c\mathfrak E\)，\(\mathfrak E\) 只含 \(E\) 的原标记，保留各原重数。下文在 \(K^\times\otimes\mathbf Z_p\) 及理想的对应模中用加法书写投影，局部取幂类时再模 \(p\) 或 \(p^2\)。

**指定除子后的全部选择。** 存在唯一 \(g\in e_j(K^\times\otimes\mathbf Z_p)\) 使 \(p g=e_j\beta,\ \operatorname{div}g=e_j I_c\)。于是
\[
 z_0=e_j A-g,\qquad \operatorname{div}z_0=e_j\mathfrak E .
 \tag{231}
\]
权 \(j\) 的幂类中，在 \(p\) 外的除子模 \(p\) 等于 \(e_j\mathfrak E\) 的，恰为 \([z_0]+\lambda r_1,\ \lambda\in\mathbf F_p\)。其中 \(r_1\) 为 (225) 的射线商 \(Y_k/p\) 的非零 Kummer 根类。事实上，(118) 把中央根理想的奇类完全放在权 \(\rho\)，故 \(e_j I_c\) 为主。奇权 \(j\ne1\) 的 \(p\)-单位分量为零，唯一野素为主且权为零，所以生成元唯一。再由 \((\beta)=I_c^p\) 得 \(pg=e_j\beta\)。除子在 \(p\) 外被 \(p\) 整除的权 \(j\) 幂类经根理想同构到 \(\mathrm{Cl}(K)[p]_j\)；后者在 A 型为一条线。Kummer 对偶与 (225) 确定了 \(r_1\)。[三条边的完整奇类 (118)](#two-primary-length-conditions-from-the-original-radicals) · [射线商与权 (225)](#even-ray-reading-and-the-two-side-denominators)

**保留 (230) 开根的精确检验。** 在 \(RM_0\) 的各上素读取单位的剩余 \(p\) 次幂类，其中 \(M_0=(a+b+c)/u_c\)。对虚单位先去掉局部 \(p\) 次幂的均匀元因子。每颗素的读数记为 \(\psi_{\mathfrak q}\)，两个读数用同一归一化。存在上述根类在全部这些素局部开根，当且仅当有**同一个** \(\lambda\) 满足
\[
 \begin{array}{ll}
   \psi_{\mathfrak q}(z_0)+\lambda\psi_{\mathfrak q}(r_1)=0
                     & (q\mid R,\ \mathfrak q\text{ 为原标记}),\\
   -\psi_{\mathfrak q}(g)+\lambda\psi_{\mathfrak q}(r_1)=0
                     & (\mathfrak q\mid M_0).
 \end{array}                                                        \tag{231a}
\]
第一行只需原标记，由权的等变性即得全部共轭。第二行用 \(A-\bar\beta=M(1+\zeta)/(1-\zeta)\)，所以在 \(M_0\) 上 \(e_j A=e_j\bar\beta=-pg\) 模局部 \(p\) 次幂。若 \(r_1\) 在某处读数非零，则该处已唯一确定 \(\lambda\)。所有 \(r_1\) 行为零时，须逐行检验常数项。有限素的剩余特征均异于 \(p\)，在剩余域开根即可亨泽尔提升。

在每颗 \(q\mid R\) 处，(231a) 第一项还可用一个与原点无关的显式数求得。取 \(\lambda_i=\omega(i)^{-j}/d\bmod p^2\) 的整数代表，令 \(U=(1+\zeta)/(1-\zeta)\)，置
\[
 \Xi_j=\bigl(-p(1-\zeta)\zeta^{-1}U^p\bigr)^{\lambda_1}
 \prod_{i=2}^{p-1}
 \left(\frac{\zeta^i-\zeta}{1-\zeta^i}\right)^{(p-1)\lambda_i}.
 \tag{231b}
\]
在原标记 \(\mathfrak q\) 上，\(\Xi_j\) 与 \(p z_0\) 表示同一剩余 \(p^2\) 次幂类。特别地，\(z_0\) 在该处开根当且仅当 \(\Xi_j\) 为剩余 \(p^2\) 次幂。确实，\(p z_0=e_j(A^p/\beta)\)。对 \(i\ne1\)，\(\sigma_i(A^p/\beta)\) 在该处等于 \(b^{p-1}((\zeta^i-\zeta)/(1-\zeta^i))^{p-1}\) 模 \(\mathfrak q\)。对 \(i=1\)，\(A/c\equiv U\)，且
\[
 c^p/\beta=-(1-\zeta)\!\!\prod_{0\le i<p,\ i\ne1}(a+b\zeta^i)
 \equiv-p(1-\zeta)b^{p-1}\zeta^{-1}.
\]
公共因子 \(b^{p-1}\) 因 \(\sum_i\lambda_i=0\bmod p^2\) 而消失。由侧根，\(\zeta\equiv-a/b\) 在该剩余域为 \(p\) 次幂，故 \(q\equiv1\bmod p^2\)。乘 \(p\) 将其单位模 \(p\) 次幂群单射到模 \(p^2\) 次幂群，证毕。

在底域模 \(p\) 的幂类群中还可核对 (231b) 所含的目标权。令 \(m=p-1-k=\nu-2\)，则
\[
 e_k[\Xi_j]=-\binom{\rho}{m}\theta ,
 \tag{231c}
\]
约定 \(m>\rho\) 时系数为零。将 (231b) 的指数乘以 \(d\) 后约化模 \(p\)，得 \([p]+\sum_{i=1}^{p-1}(i^\rho-(i+1)^\rho)[1-\zeta^i]\)；\(\zeta\) 的因子由 \(\sum_{i\ne1}i^\rho=-1\) 相消。按二项式展开并投影到权 \(k\) 即得公式。在 \(\rho>\nu\) 时该分量非零，但每颗中央素已在 \(T_\theta\) 分裂。一阶投影因而不能替代 (231b) 的二阶剩余检验。即使 (231a) 可解，仍须证明该根类对实际 \(E\) 给出 (229) 的目标值。

**二阶圆分单位读数与射线值的独立性。** 在本分支 \(h\ge2\)。可指定 \(Y_k\) 中的任一 Frobenius 值，并在正密度的度一底素上同时实现该值、(231b) 的 \(p^2\) 次幂及任意指定中央重数的局部费马点。令 \(C_2=K(\mu_{p^2})\)，在其上添入全部 \(p\)-单位的 \(p^2\) 次根，得有限阿贝尔扩张 \(U_2/C_2\)。由下节 (232)，\(r_1\) 限制到 \(C_2\) 的根理想类非零：在该域把二阶射线根类降至模 \(p\)，其根理想是 \(p c_2\ne0\) 的单位倍。故 \(r_1\) 在 \(C_2\) 无 \(p\)-单位代表。若其根扩张在 \(U_2\) 中，Kummer 对偶将给 \(r_1^p=\epsilon w^{p^2}\)（\(\epsilon\) 为 \(p\)-单位），从而 \(r_1/w^p\) 是 \(p\)-单位，矛盾。全射线域在 \(C_2\) 上为循环扩张，故与 \(U_2\) 线性无交。用切博塔廖夫定理取在 \(U_2\) 完全分裂且有指定射线值的标记，略去有限坏素。此时全部 (231b) 的因子均为剩余 \(p^2\) 次幂。为检验局部中央条件，令 \(b=1,\ c=q^a\)（\(a\ge1\)），并在 \(\mathbf Q_q\) 取 \(a_0=-\zeta(1+c^p)^{1/p}\)，括号中取模 \(q\) 为一的根。则 \(a_0^p+b^p+c^p=0\)，且 \(a_0+b\zeta\) 的赋值恰为 \(pa\)。三个线性式 \(b+c,\ a_0+c,\ p(a_0+b)\) 均能开根，因为其剩余值分别为 \(1,-\zeta,p(1-\zeta)\)。这个结论限于所选局部点；并未自由指定实际整数点的素因子。[规范根理想 (232)](#canonical-complementary-radical-through-the-cyclotomic-tower) · [切博塔廖夫定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173)

<a id="canonical-complementary-radical-through-the-cyclotomic-tower"></a>

### 9.80 互补权射线根类在圆分塔各层的阶及原素的贡献

沿用 (214a)、(221)、(225) 的第二情形 A 型分支。底域是 \(K=\mathbf Q(\mu_p)\)，普通类群总 \(p\)-秩六，两侧可见，侧边类在底层非零而在第一实层主化，且满足最小增长和两条严格首步均失败的假设。置 \(k=1+\rho\bmod(p-1)\)、\(h=\lambda_{-\rho}\ge2\)、\(C_s=K_{s-1}=\mathbf Q(\mu_{p^s})\)。令 \(H_k^{(s)}/K\) 为 (225) 中 \(Y_k\) 的阶 \(p^s\) 商对应的扩张，\(1\le s\le h\)。记 \(\mathcal L_s\) 为 \(H_k^{(s)}C_s/C_s\) 的 Kummer 根类在根理想映射下的像。令 \(\beta=\beta_{-\rho}\)、\(v_p(\beta)=V\ge2\)、\(f(T)=(T-\beta)^h\)、\(B=\mathbf Z_p[T]/(f)\)、\(T=\gamma-1\)，其中 \(\kappa(\gamma)=1+p\)。则
\[
 \begin{aligned}
 A_{s-1,-\rho}&=B/(p^{s-1}TB),\\
 \mathcal L_s&=\ker(T-p:A_{s-1,-\rho}\to A_{s-1,-\rho})
       =\langle c_s\rangle\simeq\mathbf Z/p^s,\\
 c_s&=\left[\frac{f(T)-f(p)}{T-p}-\frac{f(p)}p\right],&
 N_{C_s/K}c_s&=\left[-\frac{f(0)}p\right]\in A_{0,-\rho}[p]
                    \setminus\{0\}.
 \end{aligned}                                                        \tag{232}
\]
此处选定 \(X_{-\rho}\) 的一个循环生成元来写坐标 \(c_s\)，子群 \(\mathcal L_s\) 与此选择无关。

**整系数计算。** 由 (214a)、(222) 的层控制，\(X_{-\rho}\) 的极大理想商是一维，故由 Nakayama 引理它是循环模。它是秩 \(h\) 的 \(\mathbf Z_p\) 自由格，有理特征多项式为 \(f\)。由 Cayley–Hamilton 定理及同秩自由格之间的满射得 \(X_{-\rho}\simeq B\)。令 \(\Omega_n=(1+T)^{p^n}-1\)。(222) 给 \(\Omega_nB=p^nTB\)，范数是自然投影。令 \(d=p^{s-1}T\)。在 \(B\otimes\mathbf Q_p\) 中，\(T\) 和 \(T-p\) 都可逆，故在 \(B\) 上均单射。若 \((T-p)x=dy\)，则
\[
 [x]\longmapsto[y]\quad\text{给出}\quad
 \ker(T-p:B/dB\to B/dB)\simeq (B/(T-p)B)[p^s].
\]
换代表元只改变 \(y\) 一个 \((T-p)B\) 中的元素；两乘子均单射给出左侧映射的单射性。右侧的 \(d\) 作用为 \(p^s\)，故每个被 \(p^s\) 杀掉的 \([y]\) 都可解出 \(x\)。右侧母群为 \(\mathbf Z_p/f(p)\)，且 \(v_p(f(p))=h\)。若 \(C(T)\) 表示 (232) 的多项式，则 \((T-p)C=-f(p)T/p\) 在 \(B\) 内成立，故 \([C]\) 对应 \(-f(p)/p^s\)，恰生成阶 \(p^s\) 的子群。范数代入 \(T=0\)，给 \(C(0)=-f(0)/p\)。另外
\[
 \mathbf Z_p\cap p^{s-1}TB=p^{s-1}f(0)\mathbf Z_p.
\]
事实上常数 \(1\) 是自由格 \(B\) 的本原向量，而 \(B/TB=\mathbf Z_p/f(0)\)。故 \(A_{s-1,-\rho}\) 中常数 \(1\) 的阶为 \(p^{Vh+s-1}\)，(232) 中的底层范数恰为 \(p\) 阶。

**根理想的解释。** 在 \(C_s^\times/C_s^{\times p^s}\) 内，取所有有限赋值都能被 \(p^s\) 整除的类，再取权 \(1-k=-\rho\)。对这样的类 \(z\)，写 \((z)=J^{p^s}\)，取 \([J]\) 给出到 \(A_{s-1,-\rho}[p^s]\) 的同构。满射性由 \(p^s\) 挠理想类的定义给出；核是全局单位的对应权。CM 域的全局单位取奇部后仅余单位根的 \(p\)-部，而其驯权为一。唯一野素的赋值具有平凡权，故只要求野素以外的赋值可除也得到同一权空间。\(H_k^{(s)}\) 与 \(C_s\) 在 \(K\) 上线性无交，因为其伽罗瓦群的驯权分别为 \(k\) 和零。由 Kummer 配对，合成扩张的根类是阶 \(p^s\) 的循环群，驯权为 \(1-k\)；\(\gamma\) 在射线伽罗瓦群上作用平凡，在 \(\mu_{p^s}\) 上乘 \(1+p\)，故在根类上也乘 \(1+p\)。野素外未分歧保证各处赋值可被 \(p^s\) 整除，野素则由驯权处理。因此根理想像含于 (232) 的核，比较阶数即得等号。

**单个检测素。** 设 \(q\mid E\)，并且 (229) 的原标记 \(\mathfrak q\mid q\) 检测到 \(\theta=e_k[1-\zeta]\)，即在其处的 \(p\) 次剩余符号非平凡。令 \(W_{q,s}\subset A_{s-1,-\rho}\) 为 \(q\) 上各素类的 \(-\rho\) 权投影生成的子群，包含其所有驯性与圆分共轭。置 \(t=\min(s,v_p(q-1))\)。则
\[
                  W_{q,s}\cap\mathcal L_s=p^{s-t}\mathcal L_s,
       \qquad |W_{q,s}\cap\mathcal L_s|=p^t.                         \tag{232a}
\]
事实上 \(q\) 在 \(C_t\) 完全分裂，任一延拓 \(\mathfrak Q\mid\mathfrak q\) 的范数即 \(\mathfrak q\)。由 (89) 的非平凡不分歧特征及 \(A_{0,-\rho}\) 循环，\(e_{-\rho}[\mathfrak q]\) 在此底层群模 \(p\) 后生成。由于 \(A_{t-1,-\rho}/TA_{t-1,-\rho}=A_{0,-\rho}\)，Nakayama 引理给 \(W_{q,t}=A_{t-1,-\rho}\)。从 \(C_t\) 到 \(C_s\) 的理想延拓把该群送入 \(W_{q,s}\)，其作用是乘以 \(\Omega_{s-1}/\Omega_{t-1}\)。\(c_t,c_s\) 由同一个多项式表示，故延拓 \(c_t\) 得
\[
 \frac{(1+p)^{p^{s-1}}-1}{(1+p)^{p^{t-1}}-1}\,c_s .
\]
该系数的 \(p\)-赋值为 \(s-t\)。反之，\(\gamma^{p^{t-1}}\) 固定 \(C_s\) 内 \(q\) 上的每颗素，因为它属于其分解群。它在 \(\mathcal L_s\) 上乘以 \((1+p)^{p^{t-1}}\)，故交中的元素都被 \(p^t\) 杀掉。此即 (232a)。

在第一圆分层 \(C_2\) 上，任何这样的实际检测素都提供阶 \(p^2\) 的整个规范根类线，因为 \(q\mid E\) 已给 \(q\equiv1\bmod p^2\)。但这一结论用到各颗素的独立共轭组合。对于指定的完整原理想，只要其 \(-\rho\) 权底层范数为零，它在 \(\mathcal L_s\) 中的任何倍数只能落在 \(p\mathcal L_s\)：由 (232)，范数在 \(\mathcal L_s\) 上的核即 \(p\mathcal L_s\)。同样的结论适用于这些零范数理想的全部群环线性组合。故 (232a) 确定了每颗检测素可提供的精度；若要从实际原重数直接得到 (225) 的中央下降，还须证明其定向 Artin 和 \(y_c\) 为零。

**原重数。** 设 \(\mathcal Q\) 是任意非空的一组上述检测素，给每个 \(q\) 原重数 \(m_q=v_q(E)\)，置 \(t_q=\min(s,v_p(q-1))\) 和 \(d=\min_{q\in\mathcal Q}(s-t_q+v_p(m_q))\)。则
\[
 \sum_{q\in\mathcal Q}m_qW_{q,s}=p^d A_{s-1,-\rho},\qquad
 |p^dA_{s-1,-\rho}\cap\mathcal L_s|=
 \begin{cases}
 p^{s-d},&0\le d\le s-1,\\
 p,&s\le d\le Vh+s-2,\\
 1,&d\ge Vh+s-1 .
 \end{cases}                                                         \tag{232b}
\]
事实上，若 \(t_q<s\)，则 \(q\) 上的每颗素从 \(C_{t_q}\) 到 \(C_s\) 惰性，故完整素轨道恰为下层轨道的延拓。由 (222)，延拓系数 \(\Omega_{s-1}/\Omega_{t_q-1}\) 在 \(B\) 上为 \(p^{s-t_q}\) 乘一个单位。因此 \(W_{q,s}=p^{s-t_q}A_{s-1,-\rho}\)，当 \(t_q=s\) 时也由上述 Nakayama 论证成立。对各素求和得到第一式。由 \(f\) 首一，格 \(TB\) 的一组基为 \(f(0),T,\ldots,T^{h-1}\)。于是常数坐标的长度为 \(Vh+s-1\)，其余各坐标的长度均为 \(s-1\)。\(C(T)\) 的常数坐标赋值 \(Vh-1\)，而 \(T^{h-1}\) 的系数为一。逐坐标考察 \(p^i c_s\) 何时属于 \(p^d A_{s-1,-\rho}\)，即得第二式。特别地，当 \(s\ge2\) 时，带原重数的这些轨道可张成规范线的一个本原元，当且仅当其中有一颗 \(q\equiv1\bmod p^s\) 且 \(p\nmid m_q\)。该判据仍允许独立组合共轭素，指定的原理想和还保留其各项的定向。

**原重数直接给出的严格步检验。** 固定 \(s\le h\)，在 (225) 的同一归一化中以 \(a_s(\mathfrak Q)\in\mathbf Z/p^s\) 记 \(H_k^{(s)}C_s/C_s\) 的算术 Artin 值，可由 (232) 的根类取 \(p^s\) 次幂剩余符号。对 \(q\mid R\) 置 \(m_q=v_q(R)\)，\(f_q=p^{\max(0,s-v_p(q-1))}\)。若对每颗中央素均有 \(p^{h-s}f_q\mid m_q\)，则
\[
 n_t/n_1\in F^{\times p}\ (\operatorname{ord}_p(t)=3)
 \quad\Longleftrightarrow\quad
 \sum_{q\mid R}\frac{m_q}{p^{h-s} f_q}\,a_s(\mathfrak Q(q))=0
                              \quad\bmod p^s.                        \tag{232c}
\]
其中 \(\mathfrak Q(q)\) 是底域原标记在 \(C_s\) 的任一提升。确实，每颗中央素有 \(q\equiv1\bmod p^2\)，而 \(f_q\) 是该提升的剩余次数。Frobenius 的范数相容性给 \(a_s(\mathfrak Q(q))=f_q a_h(\mathfrak q(q))\bmod p^s\)，其中 \(a_h\) 在底域全射线商中读取。故上式之和乘 \(p^{h-s}\) 恰为 (225) 的 \(y_c\bmod p^h\)。和为零即在原实域严格减少支撑。特别地 \(h=2,\ s=2\) 时，所有中央标记都满足重数条件。[射线值与严格性 (225)](#even-ray-reading-and-the-two-side-denominators)

<a id="linear-side-primes-and-the-second-phase"></a>

### 9.81 侧边线性素的二次相位与严格首步

取 \(K=\mathbf Q(\zeta_p),\,F=K^+\)，设 \(a^p+b^p+c^p=0\) 为第二情形的本原非零整数点，\(p\mid c\)。取 (194)–(197) 的普通类群总 \(p\)-秩六 A 型单侧差分支：两条侧根理想的偶权类 \(B_a,B_b\) 在 \(A_\nu^+/p\) 均可见，非零侧类 \(B_b\) 在第一实圆分层主化。固定 (96) 的两个候选首步，即 \(F\) 内指定的三阶实标签开根，或 \(K\) 内 \(Q\) 的首次除点。记 \(e=p-1,\ \nu=p-\rho,\ j=\nu-1,\ k=1+\rho\)，令 \(\theta=e_k[1-\zeta_p]\)，\(T_\theta=K(\sqrt[p]{\theta})\)。在 \(b+c=s_a^p,\ a+c=s_b^p\) 中取 \(i=a\) 或 \(b\)，以及任一有理素数 \(q\mid s_i\)。在两条侧边依次用 \(x_a=-a/c,\ x_b=-b/a\)，记 \(r_i(x_i)\) 为 (194) 中相应循环坐标的规范 Heisenberg 根。在 \(\mathfrak q\mid q\) 写 \(r_i(x_i)\equiv\zeta_p^{b_{\mathfrak q}}\)。

若两个候选首步都失败，则
\[
 b_{\mathfrak q}\ne0\ \Longrightarrow\
 [\mathfrak q']=0\text{ 于 }\mathrm{Cl}(K)/p
 \quad\text{对每个 }\mathfrak q'\mid q .                           \tag{233}
\]
所以同一素若有任一非零普通投影且相位非零，则两个严格首步至少成立一个。若该素检测 \(\theta\)，可指定 \(Q\in K^{\times p}\)，由 (67)、(73) 得到支撑严格较小的范数一态。事实上 (89) 在任一侧检测时给 \(v=-1\)；三阶元 \(\tau\) 对中央实比的 \(k\) 权给 \(2(\tau^k-1)v\theta\ne0\)，故可执行的首步确为 \(Q\) 的除点。若双失败持续，则有任一非零普通投影的每颗侧线性素满足
\[
 r_i(x_i)\equiv1\pmod{\mathfrak q'^{\,v_q(i)}}
 \qquad(\mathfrak q'\mid q,\ q\mid s_i).                            \tag{233a}
\]

**证明。** 固定一个普通非超椭圆商。取 (194)、(197) 中检测两条可见侧类的饱和代表 \(Y\)。吸收素于 \(p\) 的整数后，\(D=p^t Y\) 为原六点的整组合，其中 \(t=b_{\max}\ge1\)，原系数模 \(p\) 为 \(l(V-\theta_*Z)\)，\(l\ne0\)。设 \(Y_{\nu-1}\) 为该代表的有理提升，\(\pi\) 为纯权一致化元。在线性素处，原点约化到有理尖点 \(E_i\)，甲板标签为零。Heisenberg 读数 (3) 给 \(V,Z\) 的二阶值分别为 \(2b_{\mathfrak q}T_2,0\)。原系数的 \(p\) 倍修正对二阶值无贡献，因为各列二阶值在尖点处被 \(\pi^3\) 消去。若 \(b_{\mathfrak q}\ne0\)，\(D\) 的二阶提升专化为精确 \(\pi\) 阶；它在 \(K\) 上等于 \(p^t\pi^{\nu-3}Y_{\nu-1}\)（相容识别下允许统一单位）。故 \(d_s=v_\pi(\operatorname{Fr}_s(\mathfrak q)-1)\ge et+\nu-2\)。界值为非 \(e\) 倍的偶数，(191) 的极化公式使下界升为 \(et+\nu-1\)。[线性尖点二次公式，§4](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md) · [检测代表的最高 Smith 指数 (197)](#ordinary-splitting-away-from-the-common-phase)

对每个普通商上述界均成立，特别有 \(d_s\ge e\)。另一方面，权 \(j\) 的 Tate 项在 \(1+s^j-(1+s)^j\ne0\) 时给出 \(T_\theta\)；这里根式权是 \(1-j\equiv k\bmod e\)。该多项式次数 \(j-1<p-7\)，故可取一个这样的普通商。若此素检测 \(\theta\)，其非零权 \(j\) 项给 \(d_s\le j\)，矛盾。因此 \(j\) 权分裂。[逐商刻画，Greenberg §5，页 355–357](https://www.numdam.org/article/CM_1980__42_3_345_0.pdf) · [Tate 字符的系数式 (2)](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md)

若另一普通权 \(h\) 在此检测，六方向分次满射给相应的饱和代表；设 \(t_h\) 为清分母深度。其 \((h-1)\) 层剩余点有精确 \(\pi^{d_s}\) 阶，原底点是 \(\pi\) 核中的尖点差，故 \(d_s\le et_h+h\)。由 (197)，\(t_h\le t\)，且 \(h>\nu\) 时 \(t_h\le t-1\)。这排除 \(h<\nu-1\) 与 \(h>\nu\)。若 \(h=\nu\)，则 \(t_h=t\)，极化排除偶数 \(et+\nu\)，故 \(d_s=et+\nu-1\)。此时原组合在底层约化为零，但其一次提升约化有精确 \(\pi\) 阶。六个原列在整条费马曲线上各有定义于有理数域的带基点第一次几何提升，故该组合的第一次提升在 \(E_i\) 的值有理，其底值是有理 \(p\) 阶尖点差，在 \(q\ne p\) 的约化单射，故底值本来就为零。有理核 \(\mu_p(\mathbf Q)=1\) 于是迫使一次值也为零，矛盾。这穷尽 A 型的三个权，取共轭得到 (233)，整个论证无须比较 \(\rho,\nu\) 的大小。[六原列的一次几何提升，§2](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md) 最后，普通投影非零对所有共轭上素成立。(233) 使各处 \(b_{\mathfrak q'}=0\)。因 \(v_{\mathfrak q'}(x_i)=v_q(i)\)，覆盖方程给 \(r_i(x_i)^p\equiv1\bmod\mathfrak q'^{\,v_q(i)}\)，各 \(p\) 次单位根在此互异，故有 (233a)。本节只给第二情形整数起点的条件严格步。

<a id="external-prime-forced-by-both-side-phases"></a>

### 9.82 两种侧边相位迫使出现的外部有效除子

沿用 (233) 的秩六第二情形 A 型、两侧可见及双失败假设。对 \(i=a,b\) 分别取 \((x,y)=(-a/c,-b/c),\,(-b/a,-c/a)\)。相应 \(I_*=I_b,I_a\) 的原标记满足 \(y\equiv\zeta^{d_*}\)，其中 \(d_*=1,-1\)。记 \(r=r_i(x),\ f_1(X)=\prod_{n=1}^{p-1}(1-\zeta^nX)^n\)，故 \(x^p+y^p=1,\ r^p=f_1(x)\)。取 (194) 的共同相位 \(\kappa=\kappa_*\)。对任意整数 \(0\le t<p\) 及 \(s\in\mathbf F_p\)，设
\[
 D=p+t,\quad W=r/y^D,\quad
 P_D(X)=\frac{\prod_{n=0}^{p-1}(1-\zeta^nX)^{D-n}-1}{X}.
\]
分子常数项为零，故 \(P_D\in\mathcal O_K[X]\)。令 \(J_s\) 为 \((W-\zeta^s)\) 在 \(pabc\) 以外的部分，它是整理想。在 \(\mathrm{Cl}(K)/p\) 中有
\[
 e_\nu[J_s]=-
 \left(\sum_{\substack{d\in\mathbf F_p^\times\\ \kappa d^2-td=s}}
                 (d/d_*)^\nu\right)e_\nu[I_*].                       \tag{234}
\]
两个侧根由同一整数点给出，可对两边固定 (194) 中同一普通特征 \(\lambda\) 使 \(\lambda(e_\nu[I_*])\ne0\)。

特别地，若 \(\kappa\ne0\)，在**两条边**都取 \(t=0,\ D=p\)。每个 \(s\in\kappa(\mathbf F_p^\times)^2\) 的两个标签 \(\pm d\) 在偶权中给出的系数是 \(2(d/d_*)^\nu\ne0\)。若 \(\kappa=0\)，都取 \(t=1,\ D=p+1\)，每个 \(s\ne0\) 有唯一标签 \(d=-s\)。因此在每条边上，对每个上述相位 \(s\) 都有 \(\mathfrak l_s\nmid pabc\) 满足
\[
 \lambda(e_\nu[\mathfrak l_s])\ne0,\qquad
 0<v_{\mathfrak l_s}(P_D(x))\not\equiv0\bmod p,\qquad
 r\equiv\zeta^s y^D\bmod\mathfrak l_s .                              \tag{234a}
\]
固定一条边，不同 \(s\) 的素理想互异。其下有理素或两条边的见证可以重合。此处的多项式只有 \(P_p,P_{p+1}\) 两种。

**证明。** 在 \(q\mid i\) 的一颗上素写 \(y\equiv\zeta^d,\ r\equiv\zeta^b\)。若其普通类模 \(p\) 非零，则 \(b=\kappa d^2\)。非线性支撑上用 (197) 及 \(b/d^2\) 在共轭标记下不变；线性支撑上 \(d=0\)，用 (233)。于是 \(W\equiv\zeta^s\) 恰要求 \(\kappa d^2-td=s\)。每个命中标签的重数恰为 \(v_q(i)\)：由
\[
 f_1'(0)=p/(1-\zeta),\qquad
 W^p-1=\frac{f_1(x)-(1-x^p)^D}{(1-x^p)^D}
\]
可知分子的常数项为零、一次项在 \(q\ne p\) 为单位；\(v_{\mathfrak q}(x)=v_q(i)\)，各 \(p\) 次单位根在剩余域不同。因 \(I_*\) 可见，其支撑非空，这一赋值计算也保证 \(W^p-1\ne0\)。当 \(s=0\)，线性支撑在添回零类素后给出完整有理除子，对非平凡权 \(\nu\) 贡献为零。对 \(d\ne0\)，共轭 \(\sigma_{d/d_*}\) 将原标记变为标签 \(d\) 的标记，因此其贡献为 \((d/d_*)^\nu e_\nu[I_*]\)。标签是按取值求和，二次方程中的重根只算一次。

其余坐标的贡献也可确定。在 \(v(y)>0\) 处 \(x\) 约化为某个 \(\zeta^{-n}\)。分解 \(1-x^p=y^p\) 得 \(v(r)=n v(y)\)（含 \(n=0\)）。故 \(D\ge p\) 使 \(v(W)<0\)，从而在这整组素上 \(\operatorname{div}(W-\zeta^s)=\operatorname{div}W\)。逐个配对 \(n,p-n\) 得 \(r\bar r=y^p/(1-x)\)：两侧实数的 \(p\) 次幂相等。因此 \(W\bar W\) 有理。在上述整组素上取除子保持共轭等变，而有理数给有理除子，故投影到非平凡偶权 \(\nu\) 后 \(2e_\nu[\operatorname{div}W]=0\)。若 \(x,y\) 都有极点，\(v(r)=((p-1)/2)v(x)\) 且 \(v(x)=v(y)\)，故 \(W\) 有零点，\(W-\zeta^s\) 为单位。唯一野素为主。取 \((W-\zeta^s)\) 的类即得 (234)。

在 \(pabc\) 外，\(x,y,r,1-\zeta^n x\) 均为单位。由 \(f_1(x)-(1-x^p)^D=-x f_1(x)P_D(x)\)，每颗余素最多命中一个相位，命中时在 \(J_s\) 中的重数正是 \(v_{\mathfrak l}(P_D(x))\)。对 (234) 取 \(\lambda\) 即得 (234a)。这给出了由可见性强制出现的外素。它们所检测的偶权 \(\nu\) 与 (229) 中检测 \(\theta\) 的权 \(-\rho\) 不同，目前仍缺把这些见证导向严格下降的蕴含。[非线性相位 (194)、(197)](#ordinary-splitting-away-from-the-common-phase) · [线性相位 (233)](#linear-side-primes-and-the-second-phase)

**这些外素的逐素可行性。** 单凭 \(P_D(x)=0\) 的剩余条件和所示 Heisenberg 相位，不能使检测特征 \(\lambda\) 在所有候选素上消失。事实上，\(P_D\) 的次数为 \(p(D-(p-1)/2)-1\)，首项系数为单位。至少有一个不可约因子，其次数及在 \(P_D\) 中的重数 \(b\) 均素于 \(p\)。令 \(L=K(u)\)，其中 \(u\) 为该因子的根。\(P_D(0)=-p/(1-\zeta)\)，且 \(P_D(\zeta^{-n})=-\zeta^n\)。因此 \(u\) 在 \(p\) 外为单位，各 \(1-\zeta^n u\) 也在 \(p\) 外为单位；后者还可直接用 \(\prod_n(1-\zeta^n u)^{D-n}=1\) 和整性证明。检测 \(\lambda\) 的底域根类 \(z\) 有奇权 \(\rho\ne1\) 且根理想类非零，故无 \(p\)-单位代表。若限制到 \(L\) 后有这种代表，取范数将与 \(p\nmid[L:K]\) 矛盾。故在 \(L\) 上，\(z\) 的根扩张与添入全部 \(p\)-单位的 \(p\) 次根所得扩张线性无交。

切博塔廖夫定理于是给出度一的素，在后者完全分裂而在前者有指定非零值。避开各因子的判别式及两两结式的素因子。可在该根附近选有理整数 \(x'\)，使所选不可约因子的赋值恰为一，故 \(v_q(P_D(x'))=b\)。\(1-u^p\) 在剩余域有非零 \(p\) 次根，可提升取 \(y'^p=1-x'^p\)。对任意指定 \(s\)，\(f_1(x')\) 的根可从剩余值 \(\zeta^s y'^D\) 提升。这实现了该素上的费马点、相位和素于 \(p\) 的原重数。它只针对单个局部点；(234) 强制的是同一全局规范根在不同素上的带重理想类。下一步可以把两条边共同使用的三个线性幂加入这个有限覆盖，或直接比较两份实际除子的互反读数。[切博塔廖夫定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173)

<a id="external-witness-and-all-three-linear-powers"></a>

### 9.83 把三条整数线性幂同时施加在外素上

保留 (234) 的假设及 \(D=p\) 或 \(p+1\) 的选择。令 \(Z_\rho\) 为普通权 \(\nu\) 特征的 Kummer 根类空间；其根类权为 \(\rho=1-\nu\)，维数为二。对 \(P_D\) 在 \(K\) 上每个重数 \(b\) 不被 \(p\) 整除的不可约因子取一根 \(u\)，再取 \(v^p=1-u^p\) 的每个 \(K(u)\)-共轭轨道，置 \(L=K(u,v)\)。三个数 \(1-u,1-v,u+v\) 均非零。定义
\[
 \begin{array}{c|cc}
  &h_1&h_2\\ \hline
 i=a &(1-v)/(1-u)&-p(u+v)/(1-u)\\
 i=b &(1-v)/(p(1-u))&-(u+v)/(p(1-u)).
 \end{array}
\]
令 \(Z_{D,i}\subset Z_\rho\) 由这样的 \(z\) 构成：对上述**每个**域及根的选择，\(\operatorname{res}_L z\in\langle[h_1],[h_2]\rangle\subset L^\times/L^{\times p}\)。这些空间只取决于底域、权和所选 \(D\)。则实际侧根理想给出
\[
 Z_{D,a}\ \subseteq\operatorname{Ann}(e_\nu[I_b]),\qquad
 Z_{D,b}\ \subseteq\operatorname{Ann}(e_\nu[I_a]),\qquad
 \dim(Z_{D,a}+Z_{D,b})\le1 .                                        \tag{235}
\]
最后一个上界用到 (193) 后的结论：两侧的可见模 \(p\) 类在同一非零直线上。因此若所选 \(D\) 的两个空间张成二维，则至少一条严格首步成立。若对 \(D=p,p+1\) 都得到二维，便不需事先确定 \(\kappa_*\)。§9.84 的 (236) 已证明上述两个单分母都至多一维。

**证明。** 若 \(z\) 检测 \(e_\nu[I_*]\)，由 (234a) 选它实际检测的一颗 \(\mathfrak l\nmid pabc\)，记 \(m=v_{\mathfrak l}(P_D(x))\)，则 \(p\nmid m\)。按 \(P_D\) 的各不可约因子（重数 \(b_u\)）分解局部范数，得
\[
 m=\sum_{u,\,\mathfrak P\mid\mathfrak l}
 b_u f(\mathfrak P/\mathfrak l)\,v_{\mathfrak P}(x-u).
\]
首项系数为单位，所有 \(u\) 均整，故各项非负。至少一项 \(x\equiv u\bmod\mathfrak P\) 且 \(p\nmid b_u f(\mathfrak P/\mathfrak l)\)。因 \(y\) 为单位，亨泽尔引理在 \(K(u)_{\mathfrak P}\) 中给出所需的根 \(v\equiv y\)，所以可选 \(L\) 的一颗上素使剩余次数仍素于 \(p\)。在这颗素上 \(h_1,h_2\) 均为单位且为局部 \(p\) 次幂：它们的剩余值正是三条整数线性幂 \(s_a^p,s_b^p,u_c^p\) 中两对的比。线性根分别整除坐标，故外素处比的分母可逆。另一方面 \(z\) 的非平凡不分歧局部特征经该扩张仍非平凡，因为 Frobenius 取剩余次数次幂。故 \(z\notin Z_{D,i}\)。这一证明包括所有 \(\mathfrak l\nmid pabc\)，无需去掉判别式的素因子。

反向看单素检验，若 \(z\notin Z_{D,i}\)，可固定一个独立的分量 \(L\)。在 \(L\) 上可令 \(h_1,h_2\) 同时开根而指定 \(z\) 的非零 Frobenius 值。切博塔廖夫给度一素，再避开分母、判别式和结式的有限支撑。选有理整数 \(x'\) 使相应因子的赋值为一，提升 \(y'^p=1-x'^p\) 使 \(y'\equiv v\)，并使局部 Heisenberg 根有任意指定相位。把两坐标比恢复成局部三元组时，第一图取尺度 \(c'=1/(1-x')\)，第二图取 \(a'=1/(p(1-x'))\)。所选尺度使三个线性式中的一个为一，其余两个因 \(h_1,h_2\) 的剩余根而同时开根，且 \(v_q(P_D(x'))=b\) 素于 \(p\)。这给出了含全部三条线性幂的单素检验边界。不同标记来自同一全局规范根的要求仍须由 (234) 施加。[外部有效除子的类 (234)](#external-prime-forced-by-both-side-phases) · [侧类所占的直线 (193)](#common-second-phase-on-the-visible-sides)

**先检验根理想是否主化。** 由 \(\deg P_D\equiv-1\bmod p\)，总可选到 \(p\nmid b[L_0:K]\) 的分量 \(L_0=K(u)\)。令 \(S\) 由各域中 \(p\) 上的素组成，\(\delta\) 为底域根理想映射。对它上面的每个 \(L=L_0(v)\) 均有
\[
 \operatorname{res}_{L_0/K}\delta(Z_{D,a}+Z_{D,b})
 \subseteq\ker\!\left(\mathrm{Cl}(\mathcal O_{L_0}[1/p])[p]
             \longrightarrow\mathrm{Cl}(\mathcal O_L[1/p])[p]\right). \tag{235a}
\]
左侧的维数仍为 \(\dim(Z_{D,a}+Z_{D,b})\)。事实上，底域的野素为主，\(\delta\) 在奇权 \(\rho\ne1\) 单射，随后用范数和 \(p\nmid[L_0:K]\) 得限制也单射。两图的 \(h_1,h_2\) 都是 \(S\)-单位，因为 \(1-v\) 整除 \(u^p\)，而 \(u+v\) 整除 \(u^p+v^p=1\)。故其根理想在 \(S\)-类群中为零，得 (235a)。若任一这样的 \(L_0\) 已包含所选 \(v\)，两个空间必为零。一般 \(L/L_0\) 可以有次数 \(p\)，此时不能把单位的范数当作对非零根理想的排除。

<a id="single-denominator-obstruction-and-two-side-resultant"></a>

### 9.84 单个分母的维数上界与两侧共有外素

保持 \(K=\mathbf Q(\zeta_p)\)、\(\pi=1-\zeta_p\) 和 (235) 的底域普通根类空间 \(Z_\rho\)。这些类在 \(K_\pi\) 都能开根，因为唯一野素为主理想，在普通不分歧阿贝尔扩张中完全分裂。对下面三个 \(D\) 均按 §9.83 的两个单位比及其**所有**相关分量定义 \(W_D=Z_{D,a}+Z_{D,b}\)。前一节提出的单分母二维目标可以排除。对 \(p\ge5\)，只要 \(Z_\rho\) 是上述二维空间，就有
\[
 D_*=(3p-1)/2,\qquad \dim W_D\le1\qquad(D=p,\ p+1,\ D_*). \tag{236}
\]
此上界由根域自身给出，无需假设有整数费马点或两条首步均失败。

**选定一个野分量。** 记 \(m=D-(p-1)/2\)，则 \(\deg P_D=pm-1\)，首项为单位，常数项为 \(-p/\pi\)。事实上
\[
 X P_D(X)+1\equiv(1-X)^{pm}\pmod{\pi^{p-2}}.
\]
在 \(1-X\) 可逆处令 \(Y=X/(1-X)\)，约掉右侧后，乘积的第 \(n\) 个底数是 \(1+Y[1-(1-\pi)^n]\)，指数为 \(D-n\)。模 \(\pi^{p-2}\) 的系数环特征为 \(p\)，可取截断对数。对 \(1\le j<p-2\)，第 \(j\) 个系数在乘以 \(D-n\) 前是关于 \(n\) 的至多 \(j\) 次多项式。乘后次数至多 \(p-2\)，在 \(\mathbf F_p\) 上求和为零。截断指数还原乘积，消去首一因子 \(1-X\) 即得同余。

对 \(D=p,p+1\)，\(p\nmid m\)。Newton 多边形的首段水平长度为 \(p-1\)，下降 \(p-2\)，因为 \(X^{p-1}\) 是 \(P_D\) 首个单位系数。取此段上一根 \(u\)，\(L_0=K(u)\) 在相应野素处的完成 \(M/K_\pi\) 全分歧，次数恰为 \(p-1\)，该根所在的因子重数为一。\(L_0\) 不含 \(K\) 的循环 \(p\) 次扩张。若有这样的子域，因局部次数素于 \(p\)，野素必在子域中全分裂，从而 \([L_0:K]\ge p(p-1)\)，超过 \(\deg P_D\le p(p+3)/2-1\)。

对 \(D=D_*\) 有 \(m=p,\ d=p^2-1\)。模 \(\pi^{p-2}\) 有 \(P_{D_*}\equiv-X^d\)，故整条 Newton 多边形只有一段。令 \(g=\gcd(d,p-2)=\gcd(3,p-2)\)。每个野分量的分歧指数皆为 \(d/g\) 的倍数，因此每个全局因子的次数也是其倍数，连重数计至多 \(g\) 个因子。它们的次数和重数分别都素于 \(p\)，故任取一个 \(L_0\) 均不含 \(K\) 的循环 \(p\) 次子域。在三种 \(D\) 的所选完成中，用整值赋值记 \(e=v_M(\pi),\,a=v_M(u),\,b=e-a\)。前两种取 \((e,a)=(p-1,p-2)\)，后一种取 \((e,a)=k(d,p-2)/g,\ 1\le k\le g\)。均有 \(0<a<e,\ p\nmid eb\)。

**一个不能从底域下降的单位。** 令 \(v^p=1-u^p,\ L=L_0(v),\ T=M(v)\)。在 \(M\) 中，\((1-u^p)/(1-u)^p-1\) 的赋值为 \(s=(p-1)e+a=pe-b\)，首项来自 \(pu\)。因 \(p\nmid s,\ 0<s<pe\)，这是 Kummer 类在主单位滤过中的精确深度。\(T/M\) 为全分歧循环 \(p\) 次扩张，分歧跳跃为 \(b\)。令 \(w=u+v-1\)，由 \((v/(1-u))^p=(1-u^p)/(1-u)^p\) 得 \(v_T(w)=s\)，这里 \(v_T|_M=pv_M\)。令 \(\tau v=\zeta_p v\)。有
\[
 \frac{\tau(u+v)}{u+v}=\zeta_p+\frac{\pi u}{1+w},\qquad
 C_0=\zeta_p+\pi u.
\]
\(C_0-1\) 在 \(M\) 的赋值为 \(e\)，素于 \(p\)，故 \(M(\sqrt[p]{C_0})/M\) 的跳跃为 \(B=(p-1)e>b\)。两条不同跳跃的循环扩张线性无交。上编号与商群相容，所以在两域合成中，大于 \(b\) 至 \(B\) 的上分歧群正是固定 \(T\) 的阶 \(p\) 子群。由 Herbrand 换基，其在 \(T\) 上的跳跃为 \(b+p(B-b)\)。于是 \([C_0]\) 在 \(T^\times/T^{\times p}\) 的精确单位深度为 \(j=p^2e-b-p(B-b)=pe+(p-1)b\)。上式单位与 \(C_0\) 的差有赋值 \(p(e+a)+s=j+2pa>j\)。故 \(\tau(u+v)/(u+v)\) 在 \(T\) 不能开 \(p\) 次根。这里使用的深度公式是，含 \(\mu_p\) 的局部域中，单位根类精确深度 \(i<pv(\pi)\) 时其非平凡分歧跳跃为 \(pv(\pi)-i\)。[Dalawat 的 Kummer 单位滤过及分歧跳跃](https://arxiv.org/pdf/0909.2541#page=2) · [Herbrand 定理](https://math.uni.lu/wiese/notes/GalRep.pdf#page=48)

\(\langle Z_\rho,[p]\rangle\) 在 \(L_0\) 限制后仍为三维，因为 \(L_0\) 不含循环 \(p\) 次子域。它在 \(L\) 上也保持三维。限制 \(L_0\to L\) 的核由 \([1-u^p]\) 生成，该单位在 \(M\) 非平凡，而 \(Z_\rho\) 在此全为零，\([p]\) 的非零倍都有非 \(p\) 倍赋值。现在记 \(h_1,h_2\) 为 (235) 的 \(a\) 图两项，\(b\) 图两项正是 \(h_1/p,h_2/p^2\)。若 \(\dim W_D=2\)，则 \(\langle[h_1],[h_2],[p]\rangle\) 包含、因而等于这三维底域像。于是 \([h_2]\) 从 \(K\) 限制而来。由 \(h_2=-p(u+v)/(1-u)\)，\([u+v]\) 就从 \(L_0\) 限制而来，其 \(\tau\) 商必须为 \(p\) 次幂，与刚证的局部结果矛盾。这证明 (236)。

**在同一整数点上比较两个分母。** 现在才加回 (234) 的全部假设，即第二情形、普通总秩六、A 型单侧差、两侧可见、非零侧类首层主化且两条首步均失败。对任意 \(t\ne0\bmod p,\ 1\le t<p\)，取 \(D=p+t\)。若 \(\kappa_*=0\)，任一 \(s\ne0\) 在 (234) 有唯一非零标签。若 \(\kappa_*\ne0\)，取 \(s=-t^2/(4\kappa_*)\)，二次式只有一个标签 \(d=t/(2\kappa_*)\ne0\)，按 (234) 只计一次。两侧因而都在这个 \(D\) 有实际见证。§9.83 的局部范数证明只要求 \(p\nmid v_{\mathfrak l}(P_D(x))\)，故 (235) 的消去关系对这些 \(D\) 全都成立。特别有
\[
 W_{p+1}+W_{D_*}\ \subseteq\operatorname{Ann}(e_\nu[I_a])
       =\operatorname{Ann}(e_\nu[I_b]). \tag{237}
\]
右侧是一条由同一原点给出的直线。若左侧两个空间各非零而方向不同，即得一条严格首步。式 (236) 解决的是单个空间和的上界，尚未确定两个不同分母的方向。

**先定位一条可能存活的线。** 在 (236) 选定的完成 \(T\) 中取
\[
 d_1=\left[\frac{1-\zeta_p v}{1-v}\right],\qquad
 d_2=\left[\frac{u+\zeta_p v}{u+v}\right]\ne0 .
\]
对任一图，若有非零 \(z\in Z_{D,i}\)，把它在所选 \(L\) 的表示写为 \(A[h_{1,i}]+B[h_{2,i}]\)。因 \(z\) 来自底域，应用 \(\tau-1\) 给出 \(Ad_1+Bd_2=0\)。\(A=0\) 会迫使 \(B=0\)，与限制单射矛盾。故 \(d_1+c_D d_2=0\) 必有唯一解 \(c_D=B/A\)。在任一所选分量上无解即有 \(W_D=0\)。若有解，把 \(A\) 归一成一，两图在该 \(L\) 上唯一须与底域 \(Z_\rho\) 比较的候选分别为 \([h_1]+c_D[h_2]\) 和 \([h_1]+c_D[h_2]-(1+2c_D)[p]\)。若两图均贡献非零类，则 \(c_D=-1/2\)，因为 \([p]\) 与底域普通类的像独立。这给 (237) 的方向比较一个先于全局主化计算的局部检验；通过该检验后仍须对所有相关分量验证定义。

**两侧共用一个有理外素时的重数界。** 取 \(P=P_{D_*},\ d=p^2-1,\ (x,y)=(-a/c,-b/c)\)，另一图为 \((-y/x,1/x)\)。对 \(\sigma\in\mathrm{Gal}(K/\mathbf Q)\) 定义
\[
 R_\sigma(X)=\operatorname{Res}_Y(Y^p+X^p-1,\ X^dP^\sigma(-Y/X)),\quad
 C_p=\prod_\sigma\left|N_{K/\mathbf Q}\operatorname{Res}_X(P,R_\sigma)\right|. \tag{238}
\]
模 \(\pi\) 两个侧多项式分别为 \(-X^d,-Y^d\)，而 \(Y^p+X^p=1\) 不经过原点。具体地 \(R_\sigma(0)\equiv-1\bmod\pi\)，且 \(P\) 首项为单位。故 \(C_p\) 是正整数且 \(p\nmid C_p\)。若 \(\mathfrak l_1,\mathfrak l_2\) 在同一 \(q\nmid pabc\) 之上，取 \(\sigma\mathfrak l_2=\mathfrak l_1\)。两次结式的整系数 Bézout 恒等式在 \((x,y)\) 处给
\[
 \min\{v_{\mathfrak l_1}P(x),v_{\mathfrak l_2}P(-y/x)\}\le v_q(C_p).
\]
因 \(x,y\) 在此为有理单位，换图无分母损失，\(Y^p+X^p-1\) 的值恰为零。取有理范数只会增大右端界。于是两侧在 \(C_p\) 以外的有理外素支撑分离。式 (234) 给的是普通理想类的读数，两个互素理想可以代表同一类。仍需原点额外的互反关系，才能由这项分离推出矛盾。
