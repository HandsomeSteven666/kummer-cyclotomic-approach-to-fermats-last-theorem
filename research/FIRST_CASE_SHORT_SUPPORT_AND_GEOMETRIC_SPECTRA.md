# 第一情形的短支撑湮灭与几何谱下界

补充核验：2026-11-16。第 5 节已加入第二情形起点的精确退化计算及局部条件不足的实际有理参数模型。

日期：2026-11-15。本页将[已重证的 Eichler 型轨道独立性](FIRST_CASE_ORBIT_RANK.md)直接接到完整奇谱湮灭关系：第一情形只需控制支撑下标之和，不需要辅助素数，也不需要系数高度或 GRH。由此无条件处理前两页低成本判据的第一情形分支，将相应解析任务明确留在第二情形。一般第一情形及完整 FLT 仍未完成；不作历史优先权声明。

同时纠正上一轮的进展归属：四次多项式成本阶与相应的 GRH 小谱尺度在早期手稿已出现，不能重复计作新覆盖。已修订上一页并重新生成其证书；这里只写本地，不上传、不提交。

## 1. 无条件的短支撑判据

设 \(p\ge5\) 为素数，\(K=\mathbf Q(\zeta_p)\)，\(\Delta=\operatorname{Gal}(K/\mathbf Q)\)，
\[
J_p=\{j:2\le j\le p-3,\ j\text{ 偶},\
p\mid\operatorname{num}(B_j)\},\qquad
\Omega_p=\{p-j:j\in J_p\}.
\tag{1}
\]
Herbrand 的必要方向及权重 1 的类群消失给出
\[
\operatorname{wt}(\operatorname{Cl}(K)[p]^-)\subseteq\Omega_p.
\tag{2}
\]
这是标准圆分基础，不是完整费马证明。可核对 [Sharifi 第 4.5 节定理 4.5.7](https://math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)及其中 Stickelberger 证明；从广义 Bernoulli 数到 (1) 使用通常的 Kummer 同余。这里只用必要方向，不用 Ribet 反向、Vandiver 或类群分量重数假设。

**定理 1。** 若有互异正整数下标 \(I\subset\{1,\ldots,p-1\}\) 与整数系数 \(c_b\)，满足
\[
\sum_{b\in I}c_bb^u=0\pmod p\quad(u\in\Omega_p),
\qquad (c_b\bmod p)_{b\in I}\ne0,
\tag{3}
\]
且
\[
\boxed{2\sum_{b\in I}b\le p-1,}
\tag{4}
\]
则指数 \(p\) 的费马第一情形没有本原非零整数解。

这里允许系数很大；(3) 中模 \(p\) 非零不可省略。第一情形不必通过辅助素数处 Corvaja–Zannier 的次数界，因此不必为该判据控制 \(\sum b|c_b|\)。第二情形的一般后继实坐标不能直接使用本定理。

下面给出完整代数论证。

## 2. 从第一情形的理想分解到轨道独立性

反设本原整数解 \(x^p+y^p=z^p\)，\(p\nmid xyz\)。可在 \(x,y,-z\) 中重排并调整表示，使 \(x\not\equiv y\bmod p\)：否则三个非零剩余类全相同，其和为零将迫使 \(p=3\)。置
\[
t=\frac y{x+y}\in\mathbf Z_{(p)},\qquad
\overline t\notin\{0,1,1/2\}.
\]
第一情形的圆分因子互素分解给
\[
\alpha_i=x+\zeta_p^iy,\quad
(\alpha_i)=\mathfrak a_i^p,\quad
\mathfrak a_i=\sigma_i\mathfrak a_1,\quad
v_i=[\overline{\mathfrak a_i}/\mathfrak a_i]
\in\operatorname{Cl}(K)[p]^- .
\tag{5}
\]

**引理 2。** 若 \(I\) 满足 (4)，则 \((v_b)_{b\in I}\) 在 \(\mathbf F_p\) 上线性无关。

**证明。** 设有非零关系 \(\sum_{b\in I}\mu_bv_b=0\)，取 \(0\le\mu_b<p\)，删去零系数，仍记支撑为 \(I\)。它使
\[
\prod_{b\in I}
\left(\frac{\overline{\alpha_b}}{\alpha_b}\right)^{\mu_b}
=u\beta^p,\qquad u\in\mathcal O_K^\times,\quad \beta\in K^\times.
\]
左侧乘其复共轭等于 1。单位比 \(u/\overline u\) 的全部复绝对值为 1，故由 Kronecker 定理为根单位；模 \(\lambda=1-\zeta_p\) 排除负号，可写 \(u=\zeta_p^k\epsilon\)，其中 \(\epsilon\) 为实单位。范数等式给
\(\epsilon^2(\beta\overline\beta)^p=1\)，从而 \(\beta\overline\beta\) 是实全局单位。因 \(p\) 为奇数，\(\epsilon^2\) 是 \(p\) 次方推出 \(\epsilon\) 本身是 \(p\) 次方单位，可吸收到 \(\beta\) 中。因此
\[
\prod_b
\left(\frac{\overline{\alpha_b}}{\alpha_b}\right)^{\mu_b}
=\zeta_p^k\gamma^p,\qquad\gamma\in\mathcal O_{K,\lambda}^\times.
\tag{6}
\]

令 \(\nu=\sum_b\mu_bb\bmod p\)。模 \(\lambda^2\) 展开
\(\overline{\alpha_b}/\alpha_b=1+2bt\lambda+\cdots\)。
式 (6) 先给 \(\gamma\equiv1\bmod\lambda\)，其 \(p\) 次方模 \(\lambda^2\) 为 1，故 \(k\equiv-2t\nu\bmod p\)。

取多项式
\[
A_b(X)=t+(1-t)X^b,\quad
B_b(X)=1-t+tX^b,\quad
F(X)=\prod_b(A_b/B_b)^{\mu_b}.
\]
精确恒等式 \(\overline{\alpha_b}/\alpha_b
=\zeta_p^{-b}A_b(\zeta_p)/B_b(\zeta_p)\) 给
\[
F(\zeta_p)=\zeta_p^e\gamma^p,\qquad
e\equiv(1-2t)\nu\bmod p,\quad0\le e<p.
\tag{7}
\]

### 先在特征零提升，再求导

写 \(F/X^e=N/D\)，其中 \(N,D\in\mathbf Z_{(p)}[X]\)，\(N(1)=D(1)=1\)。因 \(\mathcal O_{K,\lambda}=\mathbf Z_{(p)}[\zeta_p]\)，选 \(G\in\mathbf Z_{(p)}[X]\) 使 \(G(\zeta_p)=\gamma\)。则 \(N-DG^p\) 被 \(\Phi_p\) 整除，代入 1 得 \(G(1)\equiv1\bmod p\)。令
\[
H_0=G+\Phi_p\frac{1-G(1)}p.
\]
此式仍在 \(\mathbf Z_{(p)}[X]\)，并满足 \(H_0(\zeta_p)=\gamma,\ H_0(1)=1\)。因此 \(N-DH_0^p\) 被 \(\Phi_p\) 整除且在 1 为零。其除以 \(\Phi_p\) 的商在 1 也为零，得到特征零的整除
\[
X^p-1\ \mid\ N-DH_0^p.
\]
在特征零求导后模 \(p,X^p-1\) 约化；因 \(D(1)=1\)，分母在该商环中可逆，所以
\((F/X^e)'=0\)。这一步没有在模 \(\Phi_p\) 的商环里非法求导。于是
\[
\frac{F'}F=\frac eX,\qquad
\sum_{b\in I}
\frac{\mu_bbX^b}{A_bB_b}=\nu
\quad\bmod (p,X^p-1).
\tag{8}
\]
第二式由 \(A_b'B_b-A_bB_b'=(1-2t)bX^{b-1}\) 并除以非零 \(1-2t\) 得到。

### 不回绕的次数与最低项

清除分母，得到
\[
P(X)=
\sum_{b\in I}\mu_bbX^b\prod_{j\ne b}A_jB_j
-\nu\prod_{j\in I}A_jB_j
\tag{9}
\]
在 \(\mathbf F_p[X]\) 中被 \(X^p-1\) 整除。其次数至多 \(2\sum_{b\in I}b\le p-1\)，故 \(P=0\)。常数项为
\(-\nu[t(1-t)]^{|I|}\)，先迫使 \(\nu=0\)。
令 \(b_*\) 是最小活跃下标，则 \(X^{b_*}\) 的系数为
\[
\mu_{b_*}b_*[t(1-t)]^{|I|-1}\ne0,
\]
与 \(P=0\) 矛盾。引理得证。

## 3. 完整奇谱关系为什么使第一情形矛盾

在 (3) 中先删去 \(p\mid c_b\) 的下标；支撑和只会下降，剩余系数 \(\overline c_b\) 不全为零。由于 \(|\Delta|=p-1\)，类群的 \(\mathbf F_p\) 表示分裂半单。由 (2)，算子
\[
\mathcal A=\sum_{b\in I}\overline c_b\sigma_b
\]
在每个可能的奇特征空间上都为零，故在整个 \(\operatorname{Cl}(K)[p]^-\) 上为零，不论每种字符出现多少次。特别地，由 (5) 有
\[
0=\mathcal A v_1=\sum_b\overline c_bv_b .
\]
这与引理 2 矛盾，定理 1 得证。

等价地，第一情形反例要求对**每个**满足 (4) 的支撑 \(I\)，矩阵
\[
(b^u)_{\substack{u\in\Omega_p\\b\in I}}
\]
均满列秩。这是对实际完整谱的必要条件，不是说所有任意奇权重模型都满列秩。

若仍按前页记 \(S=\sum_{c_b\ne0}b,\ C=\sum b|c_b|,\ H=SC\)，则第一情形反例要求每条模 \(p\) 非零的完整谱关系都满足
\[
\boxed{S\ge\frac{p+1}2,\qquad
H\ge S^2\ge\frac{(p+1)^2}4.}
\tag{10}
\]
因为 \(C\ge S\)。反之，任何一条违反 (10) 的合法关系就无条件排除第一情形。

## 4. 几何下标给出更强的不同特征值必要条件

对整数 \(2\le a<p\)，定义
\[
\Lambda_a=\{a^u\bmod p:u\in\Omega_p\},\quad d_a=|\Lambda_a|,\qquad
m_a(p)=\max\left\{m:2\sum_{i=0}^{m-1}a^i\le p-1\right\}.
\tag{11}
\]

**推论 3。** 若第一情形存在反例，则对每个这样的 \(a\) 均有
\[
\boxed{d_a\ge m_a(p)
=\left\lfloor\log_a\left(1+\frac{(a-1)(p-1)}2\right)\right\rfloor .}
\tag{12}
\]

**证明。** 下标 \(1,a,\ldots,a^{m_a-1}\) 满足 (4)，引理 2 使相应的 \(v_1,\sigma_av_1,\ldots,\sigma_a^{m_a-1}v_1\) 独立。算子 \(\sigma_a\) 在奇类群上的特征值包含于 \(\Lambda_a\)，且因其阶整除 \(p-1\)，没有非平凡 Jordan 块。因此任意向量的 \(\sigma_a\) 循环子空间维数至多为 \(d_a\)，给出 (12)。

也可不提循环子空间：若 \(d_a<m_a\)，多项式
\(P_a(X)=\prod_{\lambda\in\Lambda_a}(X-\lambda)\) 的系数给下标 \(1,a,\ldots,a^{d_a}\) 上的一条非零模 \(p\) 完整谱关系，其支撑和满足 (4)，直接违反定理 1。两个证明都不需要把系数提升成低高度整数。证毕。

特别对 \(a=2\)，
\[
\boxed{\text{第一情形反例}\ \Longrightarrow\
d_2(p)\ge\lfloor\log_2(p+1)\rfloor-1.}
\tag{13}
\]
从而明确的充分排除条件为
\[
p\ge 2^{d_2+2}-1.
\tag{14}
\]
这里边界允许等号：\(2(2^{d_2+1}-1)\le p-1\)。没有将对数取整替换成未经验证的近似。

这比[第 50 阶段](SPECTRAL_ANNIHILATOR_COST_AND_CONDITIONAL_DESCENT.md)借实根结式导出的
\(d_2\ge(1/2-o(1))\sqrt{\log p/\log\log p}\) 必要条件更强。该较弱条件仍正确，但对于这里的底数 2 谱数下界已被 (13) 替代；不是因为发现新完整费马证明，而是把已有经典轨道独立性用于此前未使用的支撑选择。

## 5. 前两页哪些解析假设可以真正去掉

第 50 阶段的条件 \(d_2\le\kappa\log p,\ \kappa<1/(6\log2)\)，对充分大 \(p\) 已与 (13) 矛盾。因此该族的第一情形**无条件**排除，不再需要其 Hecke GRH 或辅助素数。第二情形仍需其关系成本与真实检测输入。

第 51 阶段的一般低成本接口 \(H=o(p/(\log p)^2)\) 更是直接违反 (10)。因此只要该关系针对完整 \(\Omega_p\)，它的第一情形分支同样无条件。甚至这里只需要 \(S\le(p-1)/2\)，完全不用计算 \(C,H\)。若关系只针对实际 \(R^-\) 的较小谱，则不能作这个推断，因为 (2) 控制的是完整奇类群。

第一情形与第二情形在这里的区别来自坐标及理想轨道：第一情形的整数坐标给 \(\mathfrak a_i=\sigma_i\mathfrak a_1\)，而一般后继实坐标没有这个恒等式。第二情形仍必须使用同一根式在不同共轭素处的消去、辅助符号及原严格下降；不能把本页次数证明移过去，宣称同时去掉 GRH。

### 第二情形整数起点的精确退化

整数起点确实仍有伽罗瓦轨道，但其局部参数也不能套用第 2 节。将第二情形写为 \(x^p+y^p=z^p\)、\(p\mid z\)、\(p\nmid xy\)，置 \(s=x+y\)、\(e=v_p(z)\)。由奇素数的提升指数公式
\[
v_p(s)=pe-1\ge p-1.
\]
取 \(v_\lambda(\lambda)=1\)，记 \(L=v_\lambda(s)=(p-1)(pe-1)\)。对 \(1\le b<p\)，直接计算
\[
\beta_b=\frac{x+\zeta^b y}{1-\zeta^b}
=x+\frac{s\zeta^b}{1-\zeta^b},\qquad
\overline\beta_b=x-\frac{s}{1-\zeta^b},\qquad
Q_b-1=\frac{s(1+\zeta^b)}{x(1-\zeta^b)-s}.
\]
分母赋值为 1、\(1+\zeta^b\) 为局部单位，因此
\[
v_\lambda(Q_b-1)=L-1\ge(p-1)^2-1>2(p-1)=2v_\lambda(p).
\]
对 \(T^p-Q_b\) 在 1 处用 Hensel 引理，每个 \(Q_b\) 已是 \(K_\lambda\) 中的 \(p\) 次方。故它们任意整数幂乘积也全部可以局部开根；增加局部精度并不会单独排除这些类。

偶部同样如此。令 \(t_b=(1-\zeta^b)(1-\zeta^{-b})\)，有
\[
n_b=\beta_b\overline\beta_b=x^2-xs+\frac{s^2}{t_b},\qquad
\frac{n_i}{n_j}-1=\frac{s^2(t_j-t_i)}{t_it_jn_j}.
\]
若 \(i\not\equiv\pm j\pmod p\)，则 \(v_\lambda(t_b)=2\)、\(v_\lambda(t_j-t_i)=2\)、\(n_j\) 为局部单位，故这个差的赋值恰为 \(2L-2>2v_\lambda(p)\)。同一 Hensel 论证给出 \(n_i/n_j\) 在 \(K_\lambda\) 中的 \(p\) 次根；由于该比值为实，取二次范数并用 \(\gcd(2,p)=1\)，根可降到 \(F_\kappa\)。

这些计算只要求 \(p\nmid x\) 和 \(v_p(s)\ge p-1\)，不需要全局费马等式。例如对每个 \(p\ge5\)，\(x=1\)、\(y=p^{p-1}-1\) 都满足上述全部局部开根性质，却因
\(y^p<y^p+1<(y+1)^p\) 不可能给出整数费马解。这些是局部条件不足的实际有理参数模型，没有声称其圆分因子理想均为全局 \(p\) 次幂。

在形式变量中，令 \(\delta=s/x\)，则
\[
Q_b(X)=\frac{1-(1-\delta)X^b}{1-\delta-X^b}.
\]
模 \(p\) 后 \(\delta=0\)，分子、分母同为 \(1-X^b\)，且在 \(X=1\) 同时为零。它们不是第 2 节中在 \(\mathbf F_p[X]/((X-1)^p)\) 可逆的分母；约掉公因子后的函数又恒为 1。故那里用来迫使最低非零项矛盾的步骤在此消失。本段明确重算这个已知局部可开根现象，不计为新的第二情形排除判据。下一步仍须使用全局理想或单位关系、受控辅助符号，或保留全局加法实现条件的新约束。

### 重复进展的审计

[早期短关系稿第 5 节](SHORT_ODD_RELATIONS_AND_UNRESTRICTED_STATE_LOCALIZATION.md)已经以 \(2^N>p^r\) 的子集抽屉法得到 \(H=O((r\log p)^4)\)。
[更早的一般状态 GRH 下降第 4 节](SECOND_CASE_CONJUGATE_PRIME_DESCENT.md)也已经使用 \(r_+^4(\log p)^6=o(p)\) 的同阶窗口比较。第 51 阶段的连续格法有精确秩、成本常数、可复算格基以及三符号投影的独立计数推导，但其四次增长阶和小谱尺度不是项目首次取得。上一轮将它写成新增参数族扩展，表述不准确，现已更正，证书已重建。

本页推进的是：给出 (3)–(4) 的一般无条件短支撑判据、(12)–(14) 的明确几何谱必要条件，并切实去掉此前这些第一情形分支中的解析假设。不把成本常数改进或重述已有覆盖当成新的全指数突破。

## 6. 有限核验及剩余目标

[程序](verify_first_case_support_annihilators.py)和[证书](first_case_support_annihilator_checks.json)保存：

* 对 \(7\le p\le43\) 的全部指定素数，完整枚举满足 \(2\sum I\le p-1\) 的 1,449 个支撑，并遍历全部允许参数 \(t\)。49,256 个参数—支撑模型的 (9) 系数矩阵均满列秩。它们是必要多项式系统的形式核验，不是实际费马解。
* 两个超出不回绕次数界的形式控制真实降秩：\(p=13,t=2,I=\{1,\ldots,6\}\) 有 6 列、秩 5；\(p=19,t=2,I=\{1,\ldots,9\}\) 有 9 列、秩 8。不能随意删除 (4)。
* 对 \(5\le p\le31\) 的全部 9 个素数及 \(e=1,2\)，取 \(x=1,y=p^{pe-1}-1\)。在整数多项式中直接求与 \(\Phi_p\) 的结式，以 \(v_pN_{K/\mathbf Q}(a)=v_\lambda(a)\) 独立核对 292 个奇比值和 688 个偶比值的精确赋值，全部通过第 5 节的 Hensel 界。这些参数均不满足整数费马方程；不声称其圆分因子理想为全局 \(p\) 次幂，也不将此列为新增排除范围。
* 4,844 组素数—底数模型用整数幂核对 (11) 的最大长度、取整及上下边界。两个明确标为形式谱的权重合并模型检查“指标很多但底数特征值少”的分支，不冒称实际类群。
* 重新计算 \(13\le p\le10000\) 的全部 1,224 个素数，497 个实际不规则完整谱均违反第一情形必要界 (13)；前页保存的 497 条实际连续关系也全部满足 (4)。727 个正则素数仍沿用无条件正则路线。另计算 16843、89209、131071 的完整 Bernoulli 零集与几何界。

这些指数都在已有覆盖内，没有扩大无条件连续指数范围。通用类数界或有限扫描仍不能证明每个素数都满足 (14) 或存在 (4) 的关系；若假想第一情形反例的完整谱在所有小支撑上均满列秩，本页尚不能排除它。第二情形的高复杂度奇谱与无条件检测也仍未闭合。完整 FLT 保持未完成，长程目标不变。
