# 外部余商的指定实圆分理想

<a id="outer-ideal"></a>

## 三个坐标因子与外部余商的理想类

设 \(p\ge37\) 为素数，\((a_1,a_2,a_3)=(x,y,-H)\) 为假设的本原费马整点。令 \(S=\sum a_i\)、\(L_i=S-a_i=\pm n_i^p/\delta_i\)、\(R_i=|a_i|/n_i\)、\(V=\prod_i R_i\)。第一情形各 \(\delta_i=1\)；第二情形若 \(p\mid a_b\)，则 \(\delta_b=p\)，其余为一。记 \(\delta=\prod_i\delta_i\)，\(U=\prod n_i,\ w=S/U,\ h=U^{p-3}/\delta,\ k=w^3\)。由 (H16)，\(F_0=(p/\delta)VN\)，其中 \(N>1\) 且与 \(p\,a_1a_2a_3w\) 互素。[三个完整线性根 (H1)](INDEPENDENT_PROOF_GAP_AUDIT.md#three-linear-roots-and-candidate-heights) · [共同范数与赋值 (H9)–(H13)](INDEPENDENT_PROOF_GAP_AUDIT.md#complete-cofactors-in-one-real-cyclotomic-norm) · [实界与外部余商 (H15)–(H16)](INDEPENDENT_PROOF_GAP_AUDIT.md#unique-real-cofactor-and-external-prime)

令 \(K=\mathbf Q(\zeta_p)\)、\(F=K^+\)、\(m=(p-1)/2\)。对每个 \(t\in\mathbf F_p^\times/\{\pm1\}\) 定义
\[
 \kappa_t=2-\zeta_p^t-\zeta_p^{-t},\qquad f_t=k-\kappa_t h,\qquad
 D_{i,t}=L_i^2-\kappa_t a_j a_\ell \quad(\{i,j,\ell\}=\{1,2,3\}).
\]
对 \(q\mid VN\)，取 \(F\) 中唯一满足 \(\kappa_t\equiv k/h\bmod\mathfrak q_t(q)\) 的 \(q\) 上素理想。由 (H13)、(H16)，\(q\ne p\) 且在 \(F\) 完全分裂，\(\kappa_t\) 的各共轭模 \(q\) 互异，故此选取唯一。置
\[
 \mathfrak n_t=\prod_{q\mid N}\mathfrak q_t(q)^{v_q(N)},\qquad
 \mathfrak j_{i,t}=\prod_{q\mid R_i}\mathfrak q_t(q)^{v_q(R_i)}.
\]
则在普通类群的 \(p\)-挠子群 \(\mathrm{Cl}(F)[p]\) 中，
\[
 [\mathfrak n_t]=-\sum_i[\mathfrak j_{i,t}].
 \tag{1}
\]
更精确地，令
\[
 E_t=
 \begin{cases}
 (f_t/\kappa_t)^p/\prod_i D_{i,t} &\text{第一情形},\\
 \kappa_t f_t^p/\prod_i D_{i,t} &\text{第二情形}.
 \end{cases}
 \qquad
 (E_t)=\mathfrak n_t^p,\qquad \mathrm N_{F/\mathbf Q}E_t=N^p .
 \tag{2}
\]
\(E_t\) 是全正代数整数。

**证明。** \(D_{i,t}=(a_j+\zeta_p^ta_\ell)(a_j+\zeta_p^{-t}a_\ell)\) 为全正数，范数等于 \((a_j^p+a_\ell^p)/L_i=-a_i^p/L_i=\delta_i R_i^p\)。在 \(q\mid R_i\) 处，\(a_i\equiv0,\ S\equiv L_i\)，且 \(a_j,a_\ell,S\) 都是单位。由 \(h/k=\prod L_i/S^3\) 得
\[
 \frac{k}{h}\equiv\frac{L_i^2}{a_ja_\ell}\pmod q .
\]
因此 \(D_{i,t}\) 与 \(f_t\) 在 \(q\) 上选中同一素理想。范数给出前者的赋值 \(p v_q(R_i)\)。令 \(\mathfrak p=(\kappa_t)\) 为唯一的 \(p\) 上素理想。由 \(F_0=\mathrm N f_t\) 及两种情形下 \(v_p(F_0)=1,0\)，得到
\[
 (D_{i,t})=\mathfrak p^{[\delta_i=p]}\mathfrak j_{i,t}^{\,p},
 \qquad
 (f_t)=\mathfrak p^{[\delta=1]}\mathfrak n_t\prod_i\mathfrak j_{i,t}.
\]
这些恒等式给出 (1) 及 (2) 的理想等式。实界 (H15) 及 (H16) 的估计给出 \(h/k<2p/(p-1)^3<1/4\)。各实嵌入上 \(0<\kappa_t<4\)，故 \(f_t>0\)。结合 \(\mathrm N\mathfrak n_t=N\) 即得整性、全正性和 (2) 的范数值。

## 在 \(p\) 处的确切区别

在 \(F_{\mathfrak p}\) 以 \(v(\kappa_t)=1\) 归一化，记 \(U_d=1+\mathfrak p^d\mathcal O_{F_{\mathfrak p}}\)。因 \(v(p)=m\)，且 \(1>m/(p-1)\)，局部对数和指数给出 \(U_1^p=U_{m+1}\)。[局部域讲义，命题 6.14](https://math.berkeley.edu/~ltomczak/notes/Mich2022/LF_Notes.pdf#page=28)

**第一情形。** 令 \(x_i=a_j a_\ell/L_i^2\)。除去显式 \(p\) 次幂后，\(E_t\) 的局部类由 \(\prod_i(1-\kappa_t x_i)^{-1}\) 代表。费马等式模 \(p\) 给出 \(S\equiv0\)，于是 \(x_i\equiv a_1a_2a_3/a_i^3\)、\(\prod x_i\equiv1\)。利用三数之和为零时的立方和公式，第二初等对称函数满足
\[
 e_2(x_1,x_2,x_3)\equiv
 \frac{a_1^3+a_2^3+a_3^3}{a_1a_2a_3}\equiv3\pmod p .
\]
故若 \(\sum x_i\not\equiv0\bmod p\)，此代表元属于 \(U_1\setminus U_2\)；否则属于 \(U_2\setminus U_3\)。后一断言用到 \(\sum x_i\in p\mathbf Z_p\)。两者都给出非零局部幂类，因为若主单位为单位的 \(p\) 次幂，其根模 \(\mathfrak p\) 也为一。

**第二情形。** 设 \(p\mid a_b\)，其余两个下标记作 \(j,\ell\)。此时 \(p\mid S,L_b\)，\(L_j,L_\ell\) 为有符号整数 \(p\) 次幂单位。对 \(i\ne b\)，\(D_{i,t}/L_i^2\in U_{m+1}\)，因为相应坐标乘积含 \(a_b\)。对余下因子，
\[
 \frac{D_{b,t}}{\kappa_t}
 =-a_j a_\ell\left(1-\frac{L_b^2}{\kappa_t a_j a_\ell}\right),
 \qquad L_jL_\ell-a_j a_\ell=a_b S\in p^2\mathbf Z_p .
\]
括号中单位属于 \(U_{2m-1}\subset U_{m+1}\)。而 \(a_j a_\ell/(L_jL_\ell)\in1+p^2\mathbf Z_p=(1+p\mathbf Z_p)^p\)。所以 \(E_t\in F_{\mathfrak p}^{\times p}\)。由 (2)，在 \(K\) 上添入 \(\sqrt[p]{E_t}\) 所得的 Kummer 扩张处处无分歧，在 \(p\) 处分裂。在远离 \(p\) 的地方可去掉局部一致化元的 \(p\) 次幂，单位的剩余域 \(p\) 次根能在无分歧扩张中以 Hensel 引理提升。

式 (1) 确定了任一无分歧类群特征在指定 \(\mathfrak n_t\) 上的值。第二情形的 \(E_t\) 可能本来就是全局 \(p\) 次幂；若其 Kummer 特征非平凡，复共轭对该特征作用为负，因为 \(E_t\) 是实数而 \(\mu_p\) 在共轭下取逆。该特征于是自动消去从 \(F\) 扩张至 \(K\) 的理想类。要从指定素理想导出全局矛盾，还需独立约束原坐标给出的类和或带方向的特征值。[原坐标的共同实范数类](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

<a id="outer-phase-at-high-levels"></a>

## 高层的指定外素与原三边圆分值

固定两种情形之一的假想本原整数点及 \(p\ge37\)。取 \(\eta_{b+1}^p=\eta_b\) 的一系本原根，记 \(K_b=\mathbf Q(\eta_b)\)、\(x_i=a_i/L_i\)、\(Y_b(x)=(x+\eta_b)/(1+\eta_bx)\)、\(C_b=\prod_iY_b(x_i)\)。取 \(g=(k-\kappa h)/\kappa^I\)，第一情形 \(I=1\)，第二情形 \(I=0\)。记 \(O_b,W_b,T_b\) 为 \((C_b,g)_{\mathfrak P,p^b}\) 在指定外商理想上方、唯一野素、全部新增素位的各自乘积。\(T_b\) 使用原三条 \(\Phi_{p^b}(-A_i,B'_i)\) 及其实际带符号赋值。原余因子贡献等于 \(\eta_b^c\)，其中 \(c=2\log_p(V)/p\)。下文对数均为 \(p\)-进对数。[原互反式 (9)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#higher-layer-ratio) · [原支撑的贡献 (H56)](INDEPENDENT_PROOF_GAP_AUDIT.md#whole-original-source-at-a-moving-level)

**范数与指定外素。** 设 \(b=B+k,\ B\ge2\)。直接对 \(\eta_b\) 的各共轭相乘得
\[
 N_{K_b/K_B}Y_b(x)=Y_B(x^{p^k}).
 \tag{3}
\]
对 \(K_B\) 的一个素位，其上方各符号取 \(p^k\) 次幂后相乘，等于此处以 (3) 为第一项、以 \(g\) 为第二项的 \(p^B\) 阶 Hilbert 符号。此范数投影公式同样适用于分歧素位。对 \(q\mid N\)，三项 \(x_i\) 均为 \(q\)-单位，将它们在 \(\mathbf F_q^\times\) 中的阶写成 \(p^{h_{qi}}m_{qi}\)，其中 \(p\nmid m_{qi}\)。令 \(H=\max h_{qi}\)，\(P\) 为各 \(\operatorname{ord}_{m_{qi}}p\) 的最小公倍数，\(m_{qi}=1\) 时取一。若 \(k\ge H\)，则 \(x_i^{p^k}\bmod q\) 的阶与 \(p\) 互素，其值仅依赖 \(k\bmod P\)。此时 \(Y_B\) 的分子、分母均为单位，外素处的符号由该剩余类与 \(g\) 的原重数给定。写 \(O_b=\eta_b^{o_b}\)，则每个 \(r\bmod P\) 有 \(o(r)\in\mathbf Z_p\) 满足
\[
 o_b\equiv o(r)\pmod{p^{b-H}}
 \qquad (b\equiv r\bmod P,\ b-H\ge2).
 \tag{4}
\]
事实上，在该子列上，只要 \(b\ge B+H\)，模 \(p^B\) 的值就已固定。这些相容的剩余类确定极限。[局部互反的范数相容性](https://kskedlaya.org/cft/sec_localrecip.html)

**野素极限与驯素乘积的精确阶。** 写 \(W_b=\eta_b^{w_b}\)。在 \(B\ge2,\ b\ge2B+1\) 时，
\[
 w_b\equiv w_\infty\pmod{p^B},\qquad
 w_\infty=
 \begin{cases}0 &\text{第一情形},\\ 2\log_p(VN)/p &\text{第二情形}.\end{cases}
 \tag{5}
\]
在每个非野坐标，\(x_i\equiv-1\bmod p\)。按 \(v_p(p)=1\) 归一化，取 \(e_B=\varphi(p^B)\)，有 \(v_p(1+x_i^{p^k})\ge1+k\)、\(v_p(1+\eta_Bx_i^{p^k})=1/e_B\)，故 \(Y_B(x_i^{p^k})/(-1)\) 与一之差的深度至少为 \(1+k-1/e_B\)。第二情形野坐标的 \(L_i\) 整数分解给出 \(v_p(x_i)<0\)，此时 \(Y_B(x_i^{p^k})/\eta_B^{-1}\) 与一之差的深度为 \(1/e_B-p^kv_p(x_i)\)。因 \(k\ge B+1\)，两者的深度均大于 \(B+1/(p-1)\)，由对数、指数得到 \(p^B\) 次根，\(-1\) 也有该次根。第二情形余下 \((\eta_B^{-1},g)_{\lambda_B,p^B}\)。\(g=f\) 到 \(\mathbf Q_p\) 的局部范数为 \(u=(VN)^{2p^{B-1}}\)，它是圆分局部范数且在 \(p\) 为单位，故 \(u\equiv1\bmod p^B\)。取算术 Frobenius 约定，局部互反使 \(\eta_{2B}\) 升到 \(u^{-1}\) 次幂，所得符号为 \(\eta_B^{(1-u^{-1})/p^B}\)。模 \(p^{2B}\) 有 \(1-u^{-1}\equiv\log_p u\)，即得 (5)。[余因子的整数分解](INDEPENDENT_PROOF_GAP_AUDIT.md) · [局部互反对单位的取逆作用](https://kskedlaya.org/cft/sec_localrecip.html)

令 \(d=v_p(c+w_\infty)\)。第一情形对应的有理整数为 \(V>1\)，第二情形为 \(V^2N>1\)，二者均与 \(p\) 互素，故 \(d\) 有限。取 \(B_0=\max(2,d+1)\)，乘积公式给出
\[
              \operatorname{ord}(O_bT_b)=p^{\,b-d}
                   \qquad(b\ge2B_0+1).
 \tag{6}
\]
在 \(b>H\) 时，精确阶判据保证原三条新增圆分值在 \(p\) 以外均与 \(N\) 互素。在子列 \(b\equiv r\bmod P\) 上，\(T_b\) 的指数趋于 \(-c-w_\infty-o(r)\)。逐素的显式互反公式将 \(o(r)\) 写成支撑于 \(N\) 的代数数之对数的代数线性组合，而 \(V\) 与 \(N\) 互素。Baker–Brumer 定理遂保证此极限非零。记其赋值为 \(d_r\)，则在这条子列上每个充分大的 \(b\)，单由新增素位就给出阶 \(p^{b-d_r}\)。对给定整数点，用 (3) 在每个周期类逐次计算模 \(p^B\) 的极限，直至出现非零位，即可求出各 \(d_r\)。由 (4)、(5)，统一取各类 \(\max(H+B_r,2B_r+1)\) 的最大值即可作为这些阶公式的起算层，其中 \(B_r=\max(2,d_r+1)\)。在同一子列固定精度比较两层时，原支撑的贡献也随各已固定的因子一同消去。[外商对数的支撑与新增素的精确阶](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#outer-logarithms-and-original-prime-towers) · [Brumer 原定理](https://doi.org/10.1112/S0025579300003703)

**原样保留一条边的各层完整圆分值。** 对非零有理数 \(t\ne\pm1\)，将其既约整数对在同号与互换意义下写成 \((M,m)\)，其中 \(M>0,\ |m|<M\)。有 \(\Phi_{p^b}(M,m)=M^{\varphi(p^b)}F((m/M)^{p^{b-1}})\)，其中 \(F(y)=1+\cdots+y^{p-1}\)。若两有理参数在无穷多层去掉 \(p\) 部分后的整数值相同，LTE 给出 \(p\) 部分至多为 \(p\)，取 \(\varphi(p^b)\) 次方根可知 \(M\) 相等。在这些层上，两整数值之比趋于一且为 \(p\) 的整数次幂，故最终相等。\(F'(0)=1\) 给出零点附近的单射性，故 \(m\) 也相等。因此对 \(t=-x\) 仅有 \(t\) 及 \(t^{-1}\) 两种可能。倒数变换满足 \(Y_b(1/x)=Y_b(x)^{-1}\)，并将全部互反贡献同时取逆。此结论使用单条边全部素因子的重数。

<a id="outer-prime-inverse-pairs"></a>

**每颗实际外素的互逆配对判据。** 对 \(q\mid N\)，令 \(y_i\) 为 \(x_i\) 在循环群 \(\mathbf F_q^\times\) 中阶与 \(p\) 互素的分量。在三个 \(y_i\) 的多重集中删去 \(\pm1\)。此 \(q\) 在指定实素上方计入全部上素、三条原边及原重数后的乘积，其阶在全塔有界，当且仅当余下的多重集在取逆下不变。若满足该条件，记 \(H_q=\max_i h_{qi}\)，则 \(b\ge H_q+2\) 时阶至多为 \(p^{H_q}\)。否则每个 \(b\equiv r\bmod P\) 的子列均有有限的 \(d_{q,r}\)，其中每个充分大的 \(b\) 上的阶为 \(p^{b-d_{q,r}}\)。

充分性由 (3) 取 \(B=b-H_q\) 得出。三项剩余参数为对 \(y_i\) 施加同一自同构 \(y\mapsto y^{p^{H_q}}\) 所得，互逆项给出互逆的 \(Y_B\) 值，常数 \(Y_B(\pm1)=\pm1\) 的符号平凡。必要性使用外商极限的对数表达式中位于此 \(q\) 上方的辅助素。令 \(M=\operatorname{lcm}_i m_{qi}\)，取 \(\xi_i\in\mu_M\) 提升该周期类中同一 \(p\) 幂自同构作用后的 \(y_i\)。辅助生成元的指定素除子所带系数，相差一个共同非零有理因子，等于
\[
        \sum_{i:\xi_i\ne\pm1}
        \frac{\xi_i^{-1}-\xi_i}{Z+\xi_i+\xi_i^{-1}},
        \qquad Z=z+z^{-1},\quad z\in\mu_p\ \text{本原}.               \tag{7}
\]
事实上 \(Y(z,\xi)=(\xi+z)/(1+\xi z)\) 的对数导数为 \(z\,\partial_z\log Y=(\xi^{-1}-\xi)/(Z+\xi+\xi^{-1})\)。\(q\) 在 \(\mathbf Q(\mu_M)\) 完全分裂，故所选上素在 \(\mathbf Q(\mu_M,z)\) 的分解群固定各 \(\xi_i\)，使 \(z\) 不动或取逆，其作用保持 (7)。正号 \(q\) 上的两个共轭基素贡献相同的指数，因为复共轭同时将 \(Y_b\) 与符号的单位根取逆。负号 \(q\) 的指定实素上方只有一个剩余次数二的基素。两种情形的素除子系数均乘以正重数。[辅助生成元及其对数](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#outer-logarithms-and-original-prime-towers)

合并 (7) 中相同的分母后，通分所得分子次数至多为二。由互素导子圆分域的线性无交性，\([\mathbf Q(\mu_M,Z):\mathbf Q(\mu_M)]=(p-1)/2>2\)，故在 \(Z\) 处为零等价于有理函数恒零。每个极点只对应 \(\xi,\xi^{-1}\) 两个标签，且它们的非零系数互为相反数。因此恒零正好要求余下的多重集可配成互逆对。否则，辅助乘法类的代数线性组合在指定素除子上的系数非零，Baker–Brumer 定理给出非零对数和，由 (4) 得到所述阶数。不同有理素数的除子支撑互不相交，所以只要有一颗这样的 \(q\)，整个外商乘积 \(O_b\) 在每个周期类上的阶都增长。[Baker–Brumer 定理与对数之核 §2.1](https://math.uni.lu/maksoud/gross.pdf#page=4)

若 \(q\equiv-1\bmod p\)，则在 \(\mathbf F_q^\times\) 中三个 \(y_i\) 均等于 \(x_i\)。由 \(q\nmid S\) 可知 \(x_i\ne-1\)。不同指标也不可能有 \(x_ix_j=1\)，因为 \(L_iL_j-a_ia_j=S a_k\) 是 \(q\)-单位。特别地，至多一项 \(x_i\) 等于一。因此每颗负号外素的三边乘积在每个周期类上均有非零且增长的阶；单边对数导数同时给出至少两条各自增长的边。

特别地，第一情形的 \(N\equiv(-1)^{(p-1)/2}\bmod p\)，故 \(p\equiv3\bmod4\) 时实际 \(N\) 至少含一颗奇重数的负号外素。第二情形由 \(p\mid h,\ k=w^3,\ V\equiv1\bmod p\) 得 \(N\equiv w^{3(p-1)/2}\equiv(\frac wp)\bmod p\)，故 \(w\) 在模 \(p\) 为平方非剩余时也有同一结论。[外商的带符号整除式](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#fourth-digit-of-the-whole-quotient)

**几何分支与指定上素的 Frobenius。** 取 (H24) 的正规分支域 \(L\)，记 \(L_b=LK_b\)。特征零分支上，(H58) 给出 \(C_b^{\rm geom}=(X_b-\eta_b)/(\eta_bX_b-1)\)，其中 \(X_b=J/(1-\kappa/\kappa_{\eta_b})\)。在 \(L_\infty=\bigcup_bL_b\) 中，商去 \(p\) 次幂及基域 \(L^\times\) 后，\(b\ge2\) 的各 \(C_b^{\rm geom}\) 线性独立。在 (H34) 的指定素位，\(L/K_1\) 局部无分歧，且 \(J\equiv1-\xi\bmod(\eta_1-1)\)，其中 \(\xi^{(p-3)/2}=1,\ \xi\ne1\)。写 \(\pi_b=\eta_b-1\)，则 \(\kappa/\kappa_{\eta_b}\) 的深度为 \(2p^{b-1}-2\)，而 \(C_b^{\rm geom}\) 的 \(\pi_b\) 项系数为 \((2-\xi)/\xi\)。若 \(\xi\notin\mathbf F_p\)，此系数也不在 \(\mathbf F_p\)。若 \(\xi\in\mathbf F_p\)，由 \(\gcd(p-1,(p-3)/2)\mid2\) 得 \(\xi=-1\)，于是 \(X_b\equiv2\bmod\pi_b^p\) 及 \(C_b^{\rm geom}\eta_b^3=1-2\pi_b^3+O(\pi_b^4)\)。

旧层单位及本层单位的 \(p\) 次幂除去 Teichmüller 代表后均模 \(\pi_b^p\) 为一。一致化元满足 \(\pi_{b-1}/\pi_b^p\equiv1\bmod\pi_b^p\)，故允许用 \(p\) 次幂抵消赋值时结论仍成立。扭因子 \(\eta_b^d\) 的一次项系数在 \(\mathbf F_p\) 中，而例外情形的一次项迫使 \(d\equiv-3\bmod p\)，留下上述非零三次项。因此新类不在 \(L_{b-1}^\times\) 及 \(\eta_b\) 生成的子空间。从 \(L_b\) 到 \(L_\infty\) 的模 \(p\) 次幂类核由 \([\eta_b]\) 生成，因为此圆分塔中唯一的 \(p\) 次子扩张为 \(L_{b+1}\)。对任一有限关系的最大指标应用此结论，得到独立性。这给出指定上素的独立 \(p\) 次 Kummer 检验。实际外素上方的全体素位乘积由 (3) 约束，其净贡献的非零性使用 (6) 后的对数论证。[野处的分支域及系数 (H34)](INDEPENDENT_PROOF_GAP_AUDIT.md#marked-kummer-obstruction-at-completely-split-primes) · [圆分基变换](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#cyclotomic-base-change)

<a id="three-independent-new-supports"></a>

## 三条原边的新增素读数线性独立

固定两种情形之一的整数点。第二情形野坐标取 \(J_i=1\)，其余均取零。以 \(\eta_b^{s_{i,b}}\) 表示原边 \(i\) 在全部新增素处的乘积，计入 (9) 的实际带符号赋值。与 \(N\) 没有重合素的层上，\(g\) 在这些地方是单位，故对 \(Y_b(x_i)\) 乘 \(\eta_b^{J_i}\) 保持该乘积。固定到 \(\overline{\mathbf Q}_p\) 的嵌入。记 \(\mathcal L_N\) 为分式理想仅支撑于 \(N\) 的有理素因子上方的代数数的对数在 \(\overline{\mathbf Q}\) 上的线性张成空间。各取一个周期类 \(r_i\bmod P\)，令 \(s_{i,r_i}\in\mathbf Z_p\) 为 \(b\to\infty,\ b\equiv r_i\) 时 \(s_{i,b}\) 在相容剩余类意义下的极限。则
\[
 s_{i,r_i}\equiv-\frac{2}{p}
    \left(\log_p R_i+J_i\sum_{j=1}^3\log_p R_j\right)
       \pmod{\mathcal L_N}.                                          \tag{8}
\]
因此三个极限在 \(\mathbf C_p/\mathcal L_N\) 中对 \(\overline{\mathbf Q}\) 线性独立。事实上，经上述单位根调整后，每层野符号都为一。原余因子由 (15) 给出右侧的对数，(17) 的外商对数均属于 \(\mathcal L_N\)。先取有理系数关系并清分母，分别在各 \(R_i\) 的素因子上方取赋值。三个 \(R_i>1\) 彼此互素且均与 \(pN\) 互素，在 \(p\) 为单位且 \(p\)-进对数为零的代数数是单位根，故三个 \(\log_p R_i\) 模外商对数的有理张成空间线性独立。对任何假设关系中出现的有限组对数取有理基，Baker–Brumer 定理将独立性提升到代数数系数。式 (8) 的矩阵为 \(I+(J_i)_i(1,1,1)\)，第一情形行列式为一，第二情形为二。[各边的极限 (15)–(18)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#outer-logarithms-and-original-prime-towers) · [每层的野符号](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#wild-symbol-at-every-layer)

对每个**固定的**非零整数权向量 \(w\)，乘积 \(\prod_i(\eta_b^{s_{i,b}})^{w_i}\) 在每条 \(b\equiv r\bmod P\) 的子列上最终具有精确阶 \(p^{b-d_{w,r}}\)，其中 \(d_{w,r}=v_p(\sum_i w_i s_{i,r})<\infty\)。在有限个周期类上取最大值，故每个充分大的层其阶都至少为 \(p^{b-O(1)}\)，常数依赖于整数点及 \(w\)。同一有理素可以出现在几条边上，此处相乘的是带实际赋值的全部局部符号。

跨有限层也有相应限制。固定整数 \(w_{ij}\)，\(0\le j\le k\)，将 \(b+j\) 层的各读数取 \(p^j\) 次幂投影到 \(\mu_{p^b}\)，其指数即 \(s_{i,b+j}\bmod p^b\)。在 \(b\) 的任一周期类中，指数和的极限模 \(\mathcal L_N\) 等于按行和 \(W_i=\sum_j w_{ij}\) 加权的 (8)。若至少一个 \(W_i\ne0\)，所比较的乘积仍具有 \(p^{b-O(1)}\) 阶。若行和全零，则极限中只留下外商对数。对同一条边，相隔一个周期的两个读数之商
\[
          (\eta_{b+P}^{s_{i,b+P}})^{p^P}/\eta_b^{s_{i,b}}
\]
在 \(H'=\max(1,H),\ b-H'\ge2,\ b>\max_{q\mid N}v_p(q-1)\) 时阶至多为 \(p^{H'}\)。将两层投影至 \(B=b-H'\)，野符号经单位根调整后均为一，外素读数由 (3) 和周期相同。原素处至少一次投影已消去异边的 \(p\) 阶比值，(15) 也给出相同读数。比较三边总乘积时，异边读数依 (H56) 在投影前已互逆抵消，故 \(p^H\) 即足够。[异边原素处的精确值 (8)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#higher-layer-ratio)

<a id="one-rational-pair-at-all-levels"></a>

### 同一对有理参数在所有层达到满阶

固定素数 \(p\ge5\)，取正整数 \(t=1+p,\ v_0=t(p+2)^p\)。二者均为 \(p\)-单位，且 \(t,p+2>1\) 互素，故 \(t,v_0\) 乘法独立。对 \(b\ge1\)，令 \(M_b=\Phi_{p^b}(t)/p\)。每颗 \(\ell\mid M_b\) 均有 \(\operatorname{ord}_{\ell}(t)=p^b\)，且 \(\ell\nmid v_0\)，因为在 \(p+2\) 的素因子处 \(t\equiv-1\)。取满足 \(\eta_b\equiv t\bmod\mathfrak P_\ell\) 的 \(K_b\) 素位，则
\[
 \operatorname{ord}\!\left(\prod_{\ell^e\Vert M_b}
       (v_0/\mathfrak P_\ell)_{p^b}^{e}\right)=p^b
                                                          \qquad(b\ge1). \tag{9}
\]
事实上 \(s=t^{p^{b-1}}-1\) 满足 \(v_p(s)=b\)，且
\[
 M_b=\frac{(1+s)^p-1}{ps}
       \equiv 1+\frac{p-1}{2}s\pmod {p^{b+1}}.
\]
在所选 \(\mathfrak P_\ell\)，\(t\) 的 \(p^b\) 次幂剩余符号精确等于 \(\eta_b^{(\ell-1)/p^b}\)。用 \(v_0\) 代替 \(t\)，指数模 \(p\) 保持不变。由于每颗 \(\ell\equiv1\bmod p^b\)，(9) 的指数模 \(p\) 等于 \(\sum e(\ell-1)/p^b\equiv(M_b-1)/p^b\ne0\)。对相应的 \((\eta_b-t)/(1-t\eta_b)\)，按伴随专题 (9) 的 Hilbert 符号约定，零点及其共轭极点合计给出此乘积的负二次幂，仍具有满阶。故共享同一有理坐标比和同一乘法独立的测试数，允许所有层的贡献都达到满阶。费马点的测试元 \(g\) 还满足例中未施加的坐标范数等式。

<a id="finite-marked-local-data"></a>

### 有限个局部模型与三条完整整数标记等式

固定 \(p\ge5\) 及第一或第二情形的一组标记 \(\delta_i\)。给定有限个奇素数幂 \(\ell^a\) 上的相容模型，\(\ell\ne p\)，假设坐标在 \(\ell\) 处两两互素，且三条带标记的边都有有符号根 \(t_i\)，满足 \(L_i=t_i^p/\delta_i\bmod\ell^a\)。重复使用某个素数时，各项检验须由一组相同的局部坐标满足。则存在两两互素的整数坐标 \(a_i\)，使三条标记等式在 \(\mathbf Z\) 中精确成立，且同时满足全部给定同余。特别地，有限多个不同层的此类局部费马模型可以放在同一整数三元组上，费马方程保持至各处指定的精度。

构造时指定有符号根的剩余类，并置 \(L_i=t_i^p/\delta_i,\ S=(L_1+L_2+L_3)/2,\ a_i=S-L_i\)。在 \(2\) 处对根取模四的剩余类，使 \(L_1,L_2,L_3\equiv1,-1,0\bmod4\)。第一情形在 \(p\) 处取 \(L_1,L_2,L_3\equiv1,1,-2\bmod p\)。第二情形在野标记 \(s\) 取 \(p\mid t_s\)，使 \(L_s=t_s^p/p\) 为被 \(p\) 整除的整数，另两条边模 \(p\) 取 \(1,-1\)。这给出所需的情形并排除 \(2p\) 处的公因子。先用中国剩余定理提升 \(t_1,t_2\)，取 \(L_1,L_2\) 非零且不相同。由 \(a_1+a_3=L_2,\ a_2+a_3=L_1,\ a_1-a_2=L_2-L_1\)，任一对坐标的奇公因子必整除 \(L_1L_2(L_1-L_2)\)。对此有限集中的未指定奇素 \(s\)，若 \(s\mid L_1-L_2\) 取 \(t_3\ne0\bmod s\)，否则取 \(t_3=0\bmod s\)。代入坐标式可知每对坐标均无公因子 \(s\)。再按这些有限限制提升 \(t_3\)，在所得等差数列上改变它始终保留全部条件。把 \(\sum_i a_i^p\) 看作 \(L_3\) 的多项式，首项系数为 \(2^{-p}\)，所以除有限多个值外，这些三元组都不满足全局费马等式。另可选 \(L_2<L_1<0\)、\(L_3\) 为充分大的正数，使 \(0<a_1<a_2<-a_3\)。

该整数构造同时保留三条有符号根等式和本原性。根未必整除各自对面的坐标，任一圆分值的全部素支撑也未被指定。若事先固定两个有理参数，其各处的剩余类已经确定。特别地，由精确阶可知同一 \(\ell\ne p\) 无法同时成为同一条边在两个不同层的新增素。[整数根与完整余因子的整除要求 (H1)](INDEPENDENT_PROOF_GAP_AUDIT.md#three-linear-roots-and-candidate-heights)

<a id="cross-edge-common-divisors"></a>

## 与另两条边全部较低层的公因子

固定 \(p\ge37\) 及两种情形之一的同一假想本原整数点。将每条原边的有符号比值写成既约分数 \(z_i=-a_i/L_i=A_i'/B_i'\)，取 \(B_i'>0\)，并置
\[
 U_{i,b}=(A_i')^{p^b}-(B_i')^{p^b},\qquad
 T_{i,b}=\Phi_{p^b}(A_i',B_i'),\qquad h_i=\log\max(|A_i'|,B_i').
\]
此处的负号已计入 \(A_i'\)，故 \(T_{i,b}\) 正是伴随专题 (6) 中的原圆分值。固定整数 \(C\ge0\) 和边 \(i\)，记 \(D_{i,b,C}=\gcd(T_{i,b},\prod_{j\ne i}|U_{j,b+C}|)\)。在 \(b\to\infty\) 时，
\[
 \log D_{i,b,C}=o(p^b),\qquad
 \log(T_{i,b}/D_{i,b,C})=(1-1/p)p^b h_i+o(p^b).                   \tag{10}
\]
另一条边的每个整数 \(|U_{j,b+C}|\) 均含有其**所有** \(1\le c\le b+C\) 层的完整圆分值。

每个 \(i\) 选 \(q_i\mid R_i\)。原始分解给出 \(v_{q_i}(z_i)>0\)，且其余两个比值在 \(q_i\) 处均为单位。因此每对 \(z_i,z_j\) 都乘法独立，且 \(h_i>0\)。令 \(S_0\) 含无穷素位及这些分子、分母的全部素因子。对 \(S_0\)-单位 \(u=z_i^{p^b},\ v=z_j^{p^{b+C}}\) 应用 Corvaja–Zannier 命题 2。二者的高度为 \(p^b h_i,p^{b+C}h_j\)，且不属于任何例外的一维子群。对任意 \(\varepsilon>0\)，充分大的 \(b\) 均满足
\[
 -\sum_w\log^-\max(|u-1|_w,|v-1|_w)
       \le\varepsilon p^b\max(h_i,p^C h_j).
\]
这里 \(\log^- x=\min(0,\log x)\)。有限素位部分恰等于 \(\log\gcd(|U_{i,b}|,|U_{j,b+C}|)\)。若素数整除任一分母，对应的整数幂差在该素处为单位，而相应有理数减一的赋值为负。其余各素的贡献为两个非负赋值的较小者乘以 \(\log\ell\)。左边的无穷素位项非负。又 \(T_{i,b}\mid U_{i,b}\)，与乘积的最大公因子整除各最大公因子的乘积，得到第一式。由于 \(|A_i'|\ne B_i'\)，幂差之比 \(U_{i,b}/U_{i,b-1}\) 的绝对值取对数为 \(\varphi(p^b)h_i+o(1)\)，得到第二式。命题 2 可确定例外子群，此处未得末个例外层的有效界。[Corvaja–Zannier 命题 2 与式 (2.8)](https://arxiv.org/pdf/math/0311030#page=7) · [此前对另一组坐标比的估计](FERMAT_COMMON_PRIMES_OF_THE_THREE_EXACT_PRIME_POWER_LAYERS.md)

式 (10) 只扣除公共素因子重数的较小者。例如，同一素数在边 \(i\) 的额外幂仍可留在 \(T_{i,b}/D_{i,b,C}\) 中。若能在同一整数点导出某个 \(c_0>0\) 及固定 \(C\)，使无穷多个 \(b\) 满足 \(\log D_{i,b,C}\ge c_0p^b\)，即与 (10) 矛盾。

**费马方程在单个素位的限制。** 固定 \(b\ge2\)。在 \(S=\sum_i a_i\ne0\) 的特征零费马分支上，指定 \(z_i\) 为本原 \(p^b\) 次单位根，则另两项 \(z_j\) 均不能是 \(p\) 幂阶单位根。取 \(X=a_i/S=z_i/(z_i-1),\ Y=a_j/S\)，有 \(v_p(X)=-1/\varphi(p^b)\) 及
\[
               X^p+Y^p+(1-X-Y)^p=0.                              \tag{11}
\]
\(z_j=1\) 将迫使 \(S=0\)。若 \(z_j\) 的阶为 \(p^c,\ c\ge2\)，则 \(X,Y\) 的赋值都至少为 \(-1/(p(p-1))\)。由特征 \(p\) 的幂恒等式，(11) 左侧除常数一外的各系数都能被 \(p\) 整除，次数又至多为 \(p\)，故左侧为单位。若 \(c=1\)，则 \(v_p(Y)=-1/(p-1)\)。\(Y^{p-1}\) 的系数为 \(p(1-X)\)，其中 \(-pXY^{p-1}\) 是唯一负赋值项，因为每个 \(Y\) 次数至多 \(p-2\) 的非常数项赋值都至少为 \(1-(p-2)/(p-1)-2/\varphi(p^b)>0\)。这也与 (11) 不相容。

取上述 \(X\) 后，(11) 是关于 \(Y\) 的 \(p-1\) 次多项式，首项系数 \(p(1-X)\) 非零，在 \(Y=0,1\) 的值分别为 \((z_i^p-1)/(z_i-1)^p\ne0\) 和一，其余两个坐标可交换。归一化 \(S=1\)，在含 \(z_i\) 的数域中添入该多项式的一个根，以及三个指定标记的线性根。给定任何有限界 \(B\)，在所得数域的正规闭包中完全分裂的有理素数，除有限个外，约化后边 \(i\) 仍有精确阶 \(p^b\)，另两条边均没有整除 \(p^B\) 的阶。事实上只须剔除各非零 \(z_j^{p^B}-1\) 的分子素因子和有限个坏分母。嵌入 \(\mathbf Q_\ell\) 给出此模型在任意有限精度的提升。所以有限处的费马方程与三条标记容许一颗属于边 \(i\) 新层的素数在另两边指定范围内全部缺席。与 (10) 冲突的正比例下界仍须从同一整数点的完整算术中取得。[多处相容的整数标记模型](#finite-marked-local-data)

<a id="integer-models-with-three-nonunit-roots"></a>

## 两种整除情形下的三份非平凡整数根

对每个素数 \(p\ge37\)，第一、第二情形各有本原整数模型，三条带标记的线性幂等式均成立，三个根 \(n_i>1\)，且每一项都满足 \(n_i\mid a_i\)、\(\gcd(n_i,|a_i|/n_i)=1\)、\(|a_i|/n_i>1\)。这些模型同时满足上界 (10)。因此，即使保留上述全部整数整除条件，跨边公因子的正比例下界仍需要额外假设。

取互素的偶数 \(u>1\) 和奇数 \(v>1\)，置 \(\delta=1\) 或 \(p\)。下面的选取使 \(X=u^p,\ Y=v^p/\delta\) 为互素正整数，\(n=X+Y\) 为奇数。三条线性和为 \((-X,-Y,n^p)\)，标记为 \((1,\delta,1)\)。它们的对面坐标及根分别为
\[
 (a_1,a_2,a_3)=
 \left(\frac{n^p+X-Y}{2},\,\frac{n^p-X+Y}{2},\,-\frac{n^p+n}{2}\right),
 \qquad (n_1,n_2,n_3)=(u,v,n).                                   \tag{12}
\]
特别地，\(R_3=(n^{p-1}+1)/2\) 与 \(n\) 互素。

**第一情形的整除条件。** 令 \(a=v_2(p-1)\)。若 \(p-1\) 不是二的幂则取 \(j=1\)，否则取 \(j=2\)，并置
\[
        \delta=1,\qquad v=2^{jp}-1,\qquad A=jp+a-1,\qquad u=2^A .
\]
令 \(E=p(p-1)\)。由 \(n\equiv v^p\bmod u^p\) 及 LTE，\(v_2(v^E-1)=v_2(v-1)+v_2(v+1)+v_2(E)-1=A+1<Ap\)，代入即得 \(v_2(a_1)=A\)。对 \(q\mid v\)，有 \(n\equiv u^p\bmod v^p\)。又对 \(2^{jp}\) 应用 LTE 给出 \(v_q(u^E-1)=v_q(v)+v_q(A(p-1)/j)\)。只要 \(q\nmid A(p-1)/j\)，就得到 \(v_q(a_2)=v_q(v)\)。

若 \(j=1\)，则每颗 \(q\mid v\) 均有 \(\operatorname{ord}_q(2)=p\)，故 \(q\ge2p+1>A,p-1\)。若 \(j=2\)，则 \(p=2^a+1\) 中的 \(a\) 本身为二的幂，且 \((p-1)/2\) 也是二的幂。此时 \(p\equiv2\bmod3\)、\(A\equiv a\ne0\bmod3\)，所以 \(q=3\) 不整除 \(A\)。其余 \(q\mid v\) 处的 2 都有阶 \(p\) 或 \(2p\)，从而 \(q\equiv1\bmod2p\)。由 \(2p+1<A<4p+1\)，这些素数也均不整除 \(A\)。模 \(p\) 看，\(j=1\) 时 \((u,v,n)\equiv(2^a,1,2^a+1)\)，其中 \(2^a<p-1\)。\(j=2\) 时 \((u,v,n)\equiv(-2,3,1)\)。式 (12) 的三个坐标模 \(p\) 等于 \((u,v,-n)\)，故均为单位。

**第二情形的整除条件。** 取
\[
 m=1+v_p(2^{p-1}-1),\quad s=pm-1,\quad \delta=p,\quad
 v=p^m,\quad Y=p^s,\quad
 A=v_2(Y^{p-1}-1)-1,\quad u=2^A .
\]
LTE 给出 \(A=2v_2(p-1)+v_2(p+1)+v_2(s)-2\)。因 \(m<p,\ s<p^2\)，对 \(p\ge37\) 有 \(0<A<5\log_2p<p\)。因此取 \(E=p(p-1)\)，再次应用 LTE 得 \(v_p(u^E-1)=m\)。将 \(n\equiv Y\bmod u^p,\ n\equiv u^p\bmod p^s\) 代入 (12)，由 \(Ap>A+1,\ s>m\)，得到 \(v_2(a_1)=A,\ v_p(a_2)=m\)，其余两个坐标在 \(p\) 处为单位。

两个构造已分别验证 \(u\mid a_1,\ v\mid a_2\) 及每颗根素的精确重数。因 \(a_1+a_2=n^p\) 且 \(n\) 与 \(XY\) 互素，\(a_1\) 在 \(Y\) 的各素因子处为单位，\(a_2\) 在 \(X\) 的各素因子处为单位。结合 \(a_1+a_3=-Y,\ a_2+a_3=-X\) 可知包含 \(a_3\) 的两对坐标均互素，剩下一对坐标也没有公因子 2。若奇素数同时整除 \(a_1,a_2\)，它须整除 \(X-Y\)，则 \(n\equiv2X\) 在该处为单位，与 \(2a_1\equiv n^p\) 矛盾。由此得到坐标两两互素。又 \(a_1,a_2\ge(n^p-n)/2>n\)，故 \(R_1,R_2>1\)。于是每个 \(R_i\) 在 \(z_i=-a_i/L_i\) 上均有独占素，(10) 的证明对同一组坐标及每个 \(C\) 适用。这些模型甚至满足 \((uvn)^p\mid\sum_i a_i^p\)：在普通根处用 \(L_i\mid a_j^p+a_k^p\)，在第二情形的野根处 LTE 再补一份 \(p\)，最后用三根两两互素。

两类模型违反的费马条件可以直接指出。置 \(x=\min(a_1,a_2),\ y=\max(a_1,a_2),\ H=-a_3\)，则 \(0<x\le y<H\)，但 \(2x^p>H^p\)。事实上，取 \(d=n^{1-p}\)，有 \(H/x\le(1+d)/(1-d)\) 且 \(p\log((1+d)/(1-d))\le3pd<\log2\)。因此 (H3) 所需的实不等式 \(2x^p\le H^p\) 失效，\(\sum_i a_i^p>0\)，三条非线性完整余因子等式 \((a_j^p+a_k^p)/L_i=-a_i^p/L_i\) 各自也都失效。第二个构造在 \(p^2\nmid2^{p-1}-1\) 时另有 \(v_p(a_2)=2\)，低于实际第二情形野坐标的三阶下界。[实不等式与整数余因子检验 (H3)](INDEPENDENT_PROOF_GAP_AUDIT.md#three-cofactors-at-one-third-depth) · [野坐标的必要深度](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#fourth-digit-of-the-whole-quotient)

<a id="integer-model-inside-h3"></a>

### 通过 (H3) 四条实不等式的第一情形整数模型

取 \(p=37\) 及
\[
             (u,v,d)=(214148,\ 46188637761,\ 51553901753).
\]
此时 \(d-v=25054u\)，且 \(v,d\) 是 \(25054^{37}-1\) 的两个互素因子。置 \(X=u^{37}, Y=v^{37}, Z=d^{37}\) 及
\[
              x=(Z+X-Y)/2,\qquad y=(Z-X+Y)/2,\qquad H=(Z+X+Y)/2 .
\]
三个根均以精确重数整除对面的坐标，\(x,y,H\) 两两互素且都与 37 互素。(H3) 所需的四条实不等式全部成立。每份余因子在第一次幂的非线性检验中即失败。\(5,19,21871\) 分别整除 \(R_1,R_2,R_3\)，而 \(E=x^{37}+y^{37}-H^{37}\) 在这三处的余数分别为 \(2,4,6613\)。模型还违反了更强的必要实不等式 (H29)，相同标记时该式要求 \(0<d-v<((4p)^{1/p}-1)u<u\)。[(H3) 的实界与非线性检验](INDEPENDENT_PROOF_GAP_AUDIT.md#three-cofactors-at-one-third-depth) · [根差不等式 (H29) 的证明](INDEPENDENT_PROOF_GAP_AUDIT.md#finite-search-smallest-gap-root)

```python
from math import gcd

p, t = 37, 25054
u, v, d = 214148, 46188637761, 51553901753
assert d-v == t*u and (t**p-1) % (v*d) == 0 and gcd(v, d) == 1
X, Y, Z = u**p, v**p, d**p
assert (X+Y+Z) % 2 == 0
x, y, H = (Z+X-Y)//2, (Z-X+Y)//2, (Z+X+Y)//2
assert (H-y, H-x, x+y) == (X, Y, Z) and 0 < x <= y < H
assert gcd(x, y) == gcd(x, H) == gcd(y, H) == 1 and x*y*H % p != 0
roots = (u, v, d)
coords = (x, y, H)
assert all(a % n == 0 and gcd(n, a//n) == 1 and a//n > 1
           for a, n in zip(coords, roots))
xp, yp, Hp = x**p, y**p, H**p
assert 2*H > (p+1)**p and x+y > H
assert xp >= H**(p-1) and 2*xp <= Hp <= 2*yp
ell = (5, 19, 21871)
assert all((a//n) % q == 0 for a, n, q in zip(coords, roots, ell))
assert tuple((xp+yp-Hp) % q for q in ell) == (2, 4, 6613)
```

<a id="distinct-primes-at-the-original-power"></a>

## 原始费马幂所在层的三颗不同素数

固定第一或第二情形的假想本原整点，\(p\ge37\)。沿用 (H79) 在 \(K_h\) 上的三个 Kummer 特征，置 \(h_s=v_p(R_s-1)\)、\(h=\max(2,h_1,h_2,h_3)\)、\(\Delta=\sum_s(h_s-1)\)。对**任意** \(b_i\ge h+1\)，可选三颗不同的温和素数 \(\ell_i\mid T_{i,b_i}\) 及 \(0\le k_i\le h-1\)，满足 \(\sum k_i\le\Delta\)。在各自定向素理想处，按原重数 \(e_i=v_{\ell_i}(T_{i,b_i})\) 取幂后，至少 \(p-6\) 个 \(Q_t=R_1R_2^tR_3^{t^2}\)、\(1\le t\le p\)，在三颗素上的符号阶同时为 \(p^{b_i-k_i}\)。特别在 \(b_i=h+1\) 时，原始费马幂给出的三个 (H80) 主理想可各取一颗不同素，对同一个输入均给出至少 \(p^2\) 阶的读数。[特征矩阵 (H79) 与生成元 (H80)](INDEPENDENT_PROOF_GAP_AUDIT.md#three-cofactor-artin-elements-at-the-fermat-power)

对每颗 \(\ell\) 只选一个剩余域乘法群生成元 \(\gamma_\ell\)，固定 \(R_s\bmod\ell\) 的整数离散对数 \(u_{\ell s}\)。零点素处 \(\zeta_{p^{b_i}}\) 的约化在 \(\gamma_\ell^{(\ell-1)/p^{b_i}}\) 基下具有可逆指数 \(t_{i\ell}\)，取其模 \(p^{b_i}\) 逆元的整数代表。组成整数行 \(v_{i\ell}=e_{i\ell}t_{i\ell}^{-1}(u_{\ell s})_s\)。若每个第 \(s\) 项都被 \(p^{h_s}\) 整除，则删去此行。由 (H79)，第 \(i\) 条边保留下来的行之和的第 \(s\) 项模 \(p^{h_s}\) 为 \(p^{h_s-1}(\mathbf1_{i=s}+J_i)c_s\)。行和矩阵的第 \(s\) 列除以 \(p^{h_s-1}\) 后，所得矩阵模 \(p\) 可逆，故原行列式的赋值恰为 \(\Delta\)。多线性展开中至少一项的行列式赋值不超过 \(\Delta\)。不同边若使用同一有理素，由共用整数离散对数，对应两行在 \(\mathbf Q\) 上成比例，故选中项所用三素互异。第 \(i\) 行除去公因子 \(p^{k_i}\) 后模 \(p\) 非零；保留条件给出 \(k_i<h\)，行列式给出损失和上界。三行分别与 \((1,t,t^2)\bmod p\) 配对，所得各多项式至多排除两个 \(t\)，得证。[零点素的定向和局部阶](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#rational-cofactor-symbol-matrix)

将三列深度放入指数，还能选一个**固定**有理整数通用于每层。令 \(W_t=\prod_sR_s^{p^{h-h_s}t^{s-1}}\)。其 \(p^h\) 次特征在第 \(i\) 个理想上为 \(\zeta_p^{\sum_s(\mathbf1_{i=s}+J_i)c_st^{s-1}}\)。第一情形每个 \(1\le t<p\) 均使三行指数非零。第二情形的野行是常数项可逆的至多二次式，至多再排除两个 \(t\)。固定一个剩余的 \(t\)，每边的每一层 \(b\ge h+1\) 都有一颗素，在同一 \(W_t\) 上按原重数取幂后给出至少 \(p^{b-h+1}\) 阶。每边每层选一颗这样的素，同边上因 \(x_i\) 的剩余阶而互不重复。若三条边各自任选 \(B\) 个层，所得 \(B^3\) 个层数组合中，至多 \(3B^2\) 组出现相同素数。该计数允许三个相等层上的素数重合。

上述各 \(B\) 层还至少给出 \(\lceil3B/2\rceil\) 颗不同有理素，在某个原特征上按原重数给出非平凡读数。设总素数为 \(n\)；记 \(3B\) 组边与层中仅含一颗有效素者共 \(z\) 组。这种素的循环 Frobenius 子群含有该边的阶 \(p\) Artin 元；在同一有理素之上换定向仅改变其生成元的单位次幂。(H79) 的独立性排除了两边共用同一颗唯一有效素，同边由剩余阶排除，故 \(z\le n\)。有效素与各边层的关联数至少为 \(6B-z\)，又至多为 \(3n\)，即得所述下界。

<a id="one-sided-gap-bound"></a>

## 两个较大实根之差的严格下界

第一、第二情形任一标记下，设 \(0<x\le y<H\)、\(x^p+y^p=H^p\)、\(A=H-y\)、\(B=H-x\)、\(s=x+y\)、\(\tau=x/H\)、\(r=1/p\)，其中 \(p\ge37\)。则
\[
 \frac{s^r-B^r}{(pA)^r}>\frac2p(1+\tau^2/6).
\]
令 \(l=(1-\tau^p)^r,\ a=1-l\)。因 \(\tau^p\le1/2\) 且 \(\tau^p=a\sum_{j=0}^{p-1}l^j\)，有 \(a\le2r\tau^p<\tau\) 及 \((pa)^r/\tau\le(1-\tau^p)^{-r(1-r)}\le1+3r\tau^p\)；最后一步用导数在 \([0,1/2]\) 上不超过 \(r2^{1+r}<3r\)。在 \((1+\tau)^r-(1-\tau)^r\) 的二项式展开中各奇次项均正。以 \(1+\tau-a\) 替换 \(1+\tau\)，函数值至多减少 \(ra\)。因此分子除以 \(2r\tau H^r\) 后至少为 \(1+c\tau^2-r\tau^{p-1}\)，其中 \(c=(1-r)(2-r)/6>1/6+9r/2\)。此下界大于 \((1+\tau^2/6)(1+3r\tau^p)\)，即得严格不等式。

当两个较大根的标记同为一时，此界给出 (H29) 整数区间的下端点。第一情形有 \(p(d-v)/(2u)>p^{1/p}(1+\tau^2/6)\)。第二情形若 \(x\) 为野坐标，(H31) 的约分量在整个有序实弧上满足 \(h-2B_*>B_*\tau^2/3\)。在 \(\tau\le1/2\) 时，结合已有上界，此正整数属于 \((B_*\tau^2/3,10B_*\tau^2]\)，且在 \(v_p(x)\ge2\) 时其 \(p\)-赋值恰为 \(2v_p(x)-2\)。因此在最小坐标为野坐标的除数对搜索中，可剔除 \(2B_*\) 以下整个区间。[除数对搜索与已有上界](INDEPENDENT_PROOF_GAP_AUDIT.md#reduced-denominator-divisor-pairs)

<a id="two-crossed-multiplicities"></a>

## 同一线性根在两个交叉整式中的重数

取任意素数 \(p\ge5\)，在两种情形中均使用同一个假想本原整数点的有符号记法
\(a=(x,y,-H)\)、\(L_i=a_j+a_k=t_i^p/\delta_i\)、\(t_i\mid a_i\)。
固定 \(j\)，让 \(i,k\) 为另两下标，记 \(n=|t_j|/p^{v_p(t_j)}\)。以下两数均为整数：
\[
 E_{i;k}=\frac{(t_j+t_k)^p+\delta_k L_i}{t_j},\qquad
 E_{k;i}=\frac{(t_j+t_i)^p+\delta_i L_k}{t_j}.
\]
若 \(\ell\mid n\) 且 \(\ell\nmid t_i+t_k\)，这两个分子在 \(\ell\) 处的重数至少有一个恰为 \(v_\ell(t_j)\)。**第二情形的任一非野坐标 \(j\) 上，这个结论对每个 \(\ell\mid t_j\) 成立**。因此即使两个整数都通过了根整除检验，同一素数也不能在两处都多出现一次。在第一情形，令 \(B_j\) 收集 \(\ell\mid t_j\) 中 \(-t_i/t_k\bmod\ell\) 恰有 \(p\) 阶的完整素数幂，则 \(\gcd(B_j,E_{i;k},E_{k;i})=1\)。对每个 \(\ell\mid B_j\)，这里的两个 \(E\) 与在 \(i,k\) 两边计算的 (H31) 两个除数对的余商分别只差一个 \(\ell\)-单位。[整根及其本原性 (H1)](INDEPENDENT_PROOF_GAP_AUDIT.md#three-linear-roots-and-candidate-heights) · [两根乘积的整除 (H31)](INDEPENDENT_PROOF_GAP_AUDIT.md#reduced-denominator-divisor-pairs)

**证明。** 由 \(L_i+L_k=2a_j+L_j\)、\(\delta_k L_k=t_k^p\) 和 \(t_j^2\mid L_j\) 展开分子。因各根两两互素，以下同余中所有分母均为模 \(n\) 的单位。令 \(U_k=-\delta_k(a_j/t_j)/t_k^{p-1}\)，则
\[
 E_{i;k}\equiv t_k^{p-1}(p-2U_k),\qquad
 U_k^p\equiv p\delta_k/\delta_j,\qquad
 U_i/U_k\equiv-t_i/t_k\pmod n .
\]
第二式由 \((-a_j/t_j)^p=(a_i^p+a_k^p)/(\delta_j L_j)\) 得出。因为 \(a_k\equiv-a_i\bmod n\)，几何和模 \(n\) 为 \(pa_i^{p-1}\)，而 \(a_i\equiv L_k\bmod n\)。第三式用 \(t_i^p/t_k^p\equiv-\delta_i/\delta_k\bmod n\)。取任意 \(d\mid\gcd(n,p-2U_k)\)，有 \(2U_k\equiv p\bmod d\) 为单位，于是得到整个截断重数的等式
\[
 \gcd(n,E_{i;k},E_{k;i})=\gcd(n,p-2U_k,t_i+t_k).
\]
右端取任意模 \(n\) 的整代表。它同时整除 \(p^{p-1}\delta_j-2^p\delta_k\) 和 \(\delta_i-\delta_k\)，后者由 \(-t_i/t_k\equiv1\bmod d\) 取 \(p\) 次幂得出，此处 \(d\) 取上式公因子。若 \(j\) 是第二情形的非野坐标，则 \(\{\delta_i,\delta_k\}=\{1,p\}\)。任一公共素数必须同时整除 \(p-1\) 与 \(2^p-1\)。这样的素数为奇数，其模下 \(2\) 的阶既整除素数 \(p\) 又小于 \(p\)，不可能成立。若 \(j\) 为野坐标，在 \(\ell=p\) 两个 \(E\) 都是单位，因为 \(a_j/t_j\) 是单位。该双读数结论固定同一坐标；第二情形原中央余因子 \(W\) 在两条不同边上的精细赋值另见[原余因子的两侧检验](SECOND_CASE_THE_ORIGINAL_COFACTOR_ON_BOTH_SIDE_ROOTS.md)。

例如取 \(p=5,\ \ell=3\)、\((\delta_i,\delta_j,\delta_k)=(1,1,5)\)。在 \(\mathbf Z_3\) 令 \(a_j=9,\ a_k=1,\ a_i^5=-1-9^5\)，选 \(a_i\equiv-1\bmod3\) 的根。直接计算 \(a_i\equiv5727752\bmod3^{15}\)。三根可取 \(t_i,t_j,t_k\equiv19,36,7\bmod81\)：在第 \(j\) 边先提取 \(3^{10}\)，三个单位方程均由 Hensel 提升。代入得 \(E_{i;k}\equiv6,\ E_{k;i}\equiv1\bmod9\)。所以两个分子的重数分别为三与二；同一坐标上确可有一侧多出重数。

令 \(n_0\) 为 \(n\) 中所有 \(\ell\not\equiv1\bmod p\) 的完整素数幂之积。在第一情形及第二情形的野坐标 \(j\) 上均有 \(\delta_i=\delta_k=1\)。于是
\[
 \gcd(n_0,E_{i;k},E_{k;i})=
 \begin{cases}
 \gcd(n_0,p^{p-1}-2^p),&\delta_j=1,\\
 \gcd(n_0,p-2),&\delta_j=p .
 \end{cases}
\]
事实上在每个 \(\ell^e\Vert n_0\) 的单位群内，取 \(p\) 次幂是自同构，所以 \(-t_i/t_k\equiv1\bmod\ell^e\)。对其中任一奇素数幂因子 \(d\)，\(2U_k\equiv p\bmod d\) 等价于两边的 \(p\) 次幂相等；当 \(\delta_j=p\) 时 \(U_k\equiv1\bmod\ell^e\)。在 \(2\) 处两边的最大公因数均为奇数。

<a id="two-root-height-bound"></a>

## 在除数对高度界中保留整数余商

令 \(A_0=(H-y)^{1/p}\)、\(B_0=(H-x)^{1/p}\)、\(C_0=(x+y)^{1/p}\)，故 \(A_0\le B_0<C_0<A_0+B_0\)。最后一个不等式来自 (H29) 的实数部分。按 (H31) 在第一情形任选 \(i\)，在第二情形选野坐标 \(i\)，设 \(g=\gcd(t_i,t_j+t_k)\)、\(h=|t_j+t_k|/g\)、\(B_*=|t_i|/(g\delta_i)\) 及 \(M=\delta_i^{p-1}B_*^p=|L_i|/g^p\)。保留正整数 \(\Lambda_i=|M-h^p|/|t_jt_k|\)。按 \(i=x,y,H\) 顺序取 \(c_i=1,p,p2^{p-1}\)，则
\[
       \Lambda_i B_0 C_0<c_i M,\qquad
       H<\sqrt{2p}\left(\frac{c_i\delta_i^{p-1}B_*^p}{\Lambda_i}\right)^{p/2}.
\]

在 \(i=x\) 时，\(\Lambda_i B_0 C_0=M-(C_0-B_0)^p/g^p<M\)。在 \(i=y\) 时，\(\Lambda_i A_0 C_0=M[1-((C_0-A_0)/B_0)^p]<pMA_0/B_0\)。在 \(i=H\) 时，\(\Lambda_i A_0B_0=M[((A_0+B_0)/C_0)^p-1]<p2^{p-1}MA_0/C_0\)。后两式用幂差的几何和与 \(0<A_0+B_0-C_0<A_0\)，约去 \(A_0\) 即得第一界。又 \(C_0^p>H\)、\(B_0^p\ge H/(2p)\)，故得高度界。原除数对的显式高度估计对 \(B_*\) 的指数为 \(p^2\)，此处为 \(p^2/2\)，并计入实际整数余商。该估计适用于所有高度。高于既有门槛时，尖点定理另给 \(B_*\) 自身更强的数量级。现有估计仍允许 \(\Lambda_i\) 很小且 \(B_*\) 很大。[原除数对界](INDEPENDENT_PROOF_GAP_AUDIT.md#reduced-denominator-divisor-pairs) · [高处的方向重数 (1)–(3)](FERMAT_LINEAR_CUSP_DIRECTIONS_AND_COFACTOR.md)
