# 中央循环域的属矩阵与第三层范数位

沿用深度四的中央循环域 \(E/K\)。对原二阶字符升至模 \(p^3\) 的全局障碍，可以直接从一个 \(p\) 阶理想类的主元中读取。它分成一个范数单位项和原浅素的最后一位。对原比值 \(m/v\)，两项之和只读类群中长度至少 \(p-1\) 的因子，即使原浅素阻断了底域提升也成立。本文还用实际中央素的剩余符号和一个单位根范数方程，给出计算长度一因子数量的矩阵。

## 1. 范数单位坐标

设 \(p\ge5\)、\(a^p+b^p+c^p=0\) 为假想本原解，\(v_p(c)=4\)。记 \(e=p-1,\ K=\mathbb Q(\zeta),\ \zeta=\zeta_p\)。沿用 \(m^p=a+c,\ v^p=b+c,\ -c=nR,\ n^p=p(a+b)\)。原中央和侧根理想满足
\[
 (\beta_t)=(\sigma_t I_c)^p,\quad \beta_t=\frac{a+\zeta^t b}{1-\zeta^t},
 \qquad (D+\zeta c)=J_D^p\quad(D=a,b).
\]
其中 \(NI_c=R\)，\(J_a,J_b\) 的范数分别为 \(|b/m|,|a/v|\)。取规范的 \(T_c^p=\prod_t\beta_t^{d_t}\)，\(d_t\equiv\omega(t)^{-1}\bmod p^3,\ d_1=1,\ d_{p-t}=-d_t\)。设 \(E=K(\theta),\ \theta^p=T_c\)，\(\Gamma=\langle\gamma\rangle\) 且 \(\gamma\theta=\zeta\theta\)。它由 \(K\) 与实循环 \(p\) 次域 \(F\) 合成，在 \(p\) 处分裂。令
\[
 S_R=\{\ell_1,\dots,\ell_t\}=\{\ell\mid R:p\nmid v_\ell(R)\}.
\]
这些是 \(F/\mathbb Q\) 的全部分歧素。记 \(w_j^R=v_{\ell_j}(R)\)，\(\mathfrak q_j\) 是 \(I_c\) 在 \(\ell_j\) 上选取的素，\(\mathfrak Q_j\) 是它在 \(E\) 的唯一上方素。它们的相对剩余次数为一，且 \(\ell_j\equiv1\bmod p^2\)。[原中央换域及三阶惯性](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#1-由中央理想确定的底域变换)

记 \(C=(\mathrm{Cl}(E)\{p\})_1\)，下标 \(1\) 表示 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 的 Teichmüller 权重一。写 \(\varpi=\gamma-1\)，\(C_{\rm st}\subset C^\Gamma\) 表示由 \(\Gamma\)-固定理想代表的类。以下可在理想、元素群上先张量 \(\mathbb Z_p\)，再按权重投影。底域类群的权重一为零，且 \(E,K\) 的同权全局单位均为 \(\mu_p\)，相对单位范数在此项为零。

范数单位映射 \(\nu:C^\Gamma\longrightarrow\mathbb F_p\) 用以下方法定义。取理想 \(I\) 代表固定类，写 \((\gamma-1)I=\operatorname{div} z\)。则 \(N_{E/K}z=\zeta^{\nu([I])}\)。这是良定满射，核为 \(C_{\rm st}\)。满射用 \(\zeta\) 在 \(E/K\) 中处处是局部范数及 Hasse 范数定理。前稿证明 \(C_{\rm st}\) 由 \(x_j=[\mathfrak Q_j]_1\) 生成，唯一线性关系为 \(\sum_j w_j^R x_j=0\)，并取得
\[
        C\simeq\bigoplus_{i=1}^t\mathcal O/(\varpi^{n_i}),
        \qquad \mathcal O=\mathbb Z_p[X]/(\Phi_p(X)),\quad X=\gamma .
                                                               \tag{1}
\]
[固定类及其范数单位坐标](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#4-由实际中央重数确定坐标数) [歧义类正合列，Lemmermeyer 命题 1](https://arxiv.org/pdf/1309.1071#page=2)

## 2. \(p\) 阶类的范数余项与原浅素

对 \(x\in C[p]\) 选避开 \(mv\) 的理想 \(I\) 代表 \(x\)。取权重一主元 \(\alpha,\beta\)，满足
\[
         pI=\operatorname{div}\alpha,\qquad
       N_{E/K}I=\operatorname{div}\beta .
\]
主化使用 \(p x=0\) 和底域权重一类群为零。定义 \(\tau(x)\) 为
\[
                       N_{E/K}\alpha=\beta^p\zeta^{\tau(x)} .
                                                               \tag{2}
\]
更换两个主元时，权重一全局单位是 \(\mu_p\)，分别被范数和 \(p\) 次幂消去。更换 \(I\) 为同类理想时，两主元分别乘某元素的 \(p\) 次幂与其范数，式 (2) 的商不变。因此 \(\tau\) 是良定线性泛函。

令 \(N_\Gamma=\sum_{i=0}^{p-1}\gamma^i,\ D_\Gamma=\sum_{i=0}^{p-1}i\gamma^i\)。由 \((\gamma-1)D_\Gamma=p-N_\Gamma\) 得
\[
    (\gamma-1)D_\Gamma I=\operatorname{div}(\alpha/\beta),
    \qquad \tau(x)=\nu(D_\Gamma x)=-\nu(\varpi^{p-2}x).
                                                               \tag{3}
\]
最后一式在 \(C[p]\) 成立。在模 \(p\) 群环中，\(N_\Gamma=\varpi^{p-1}\)，而 \(N_\Gamma\) 在 \(C\) 上为零，因为它经过底域权重一类群。故 \(D_\Gamma\) 在 \(C[p]\) 上作用为 \(-\varpi^{p-2}\)。

取有理数 \(A=m^{k_1}v^{k_2}\)，其中 \(k_1,k_2\in\mathbb Z\)。令 \(S\) 为 \(mv\) 的素支撑，\(w_\ell=v_\ell(A)\)，\(Q_\ell=\ell^{f_\ell}\)，\(f_\ell=\operatorname{ord}_p(\ell)\)，\(r_\ell=v_p(Q_\ell-1)\)。有 \(\log(A^e)\in p^3\mathbb Z_p\)，故底域规范的 \(\Phi_{A,2}\) 在 \(p\) 处分裂。写 \(\mathcal B_A\) 为它在 \(E\) 上的限制升阶时的障碍，三阶惯性系数取 \(-w_\ell\) 及前稿的相位。在 \(r_\ell\ge3\) 的分裂素，各上方使用同一三阶剩余坐标。在 \(r_\ell=2\) 的惰性素，上方唯一素 \(\mathfrak Q\) 的 \(\xi_3\) 满足 \(\xi_3^p=\xi_2\)，后者是 \(T_c\) 所指定的二阶坐标。以 \([\,\cdot\,]_{j,\mathfrak q}\) 表示相应的加法 \(p^j\) 次剩余指数。[旧障碍的定义](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#2-局部第三层数据与一个全局泛函)

把 \(\tau(x)\) 取整数代表。对 \(r_\ell=2,\ \mathfrak q\mid\ell\) 定义一位
\[
 H_{\mathfrak q}(x;I,\alpha,\beta)
     =\frac{[\alpha]_{3,\mathfrak Q}-p[\beta]_{2,\mathfrak q}
                    -\tau(x)(Q_\ell-1)/p}{p^2}\quad\text{于 }\mathbb F_p .
                                                               \tag{4}
\]
分子可除以 \(p^2\)，因为惰性素上的范数相容性给
\([\alpha]_{3,\mathfrak Q}\equiv[N\alpha]_{2,\mathfrak q}\bmod p^2\)，然后用 (2)。

若 \(Y\) 是 \(I\) 的射线类，则 \(pY\) 由主元 \(\alpha\) 的局部剩余读出，符号与局部 Artin 相反。故指定三阶惯性在 \(pY\) 的值为 \(\sum_\ell w_\ell\sum_{\mathfrak Q\mid\ell}[\alpha]_{3,\mathfrak Q}\)。二阶 \(\chi_2(Y)\) 由底域理想 \(N I\) 的主元 \(\beta\) 以同样方式得到。分裂处的上方指数和等于 \([N\alpha]_{3,\mathfrak q}\)，减去 \(p[\beta]_{2,\mathfrak q}\) 后只留下 \(\tau(x)(Q_\ell-1)/p\)。惰性处则用 (4)。因此得到
\[
 \boxed{\quad
 \mathcal B_A(x)=\frac{\log(A^e)}{p^3}\tau(x)
                 +\sum_{\substack{\ell\in S\\ r_\ell=2}}
                     w_\ell\sum_{\mathfrak q\mid\ell} H_{\mathfrak q}(x;I,\alpha,\beta)
                                                          \pmod p .
 \quad}                                                        \tag{5}
\]
用到 \(\sum_\ell(e/f_\ell)w_\ell(Q_\ell-1)\equiv\log(A^e)\bmod p^4\)，因为每个 \(r_\ell\ge2\)。个别 \(H_{\mathfrak q}\) 随主元可变，式 (5) 的加权和由 (2) 及旧障碍的良定性保证不变。

若每个 \(r_\ell=2\) 的 \(w_\ell\) 被 \(p\) 整除，式 (5) 的末项为零。此时对 \(A=U=m/v\)，系数 \(\log(U^e)/p^3\) 非零，于是
\[
       \mathcal B_U=0
       \quad\Longleftrightarrow\quad
                              \nu(\varpi^{p-2}C[p])=0 .
                                                               \tag{6}
\]
在 (1) 中，\(\varpi^{p-2}C[p]\) 恰为所有 \(n_i\ge p-1\) 因子的固定线之和。故在无原驯阻断的分支，只有这些因子进入障碍。若所有 \(n_i\le p-2\)，第三层提升存在。对于同一个 \(E\) 上的两个底数 \(m,v\)，若原浅素重数均被 \(p\) 整除，二者的障碍都是同一个 \(\tau\) 的倍数。这个结论保留完整二阶字符及指定三阶惯性。

对 \(U=m/v\)，还可将 (5) 的两项合并，即使原浅素存在。写
\[
  D_{\rm s}=\prod_{\ell\mid mv,\ r_\ell=2}\ell^{v_\ell(mv)},\qquad
  \chi_{\rm s}^E=\chi_{D_{\rm s}}|_E .
\]
令 \(b_3\) 为 \(U\) 在 \(E\) 所指定的三阶惯性，亦用 \(b_3(z)\) 表示 \(S\) 上单位 \(z\) 的局部惯性值之和。对 \(y\in C^\Gamma\)，取 \(I_y\) 避开 \(S\)，并取 \((\gamma-1)I_y=\operatorname{div} z_y\)。定义
\[
             \Psi(y)=-b_3(z_y)/p^2+\frac2e\,\chi_{\rm s}^E(I_y)
                                             \quad\text{于 }\mathbb F_p .
                                                               \tag{6a}
\]
因二阶字符是范数拉回，\(\chi_2((\gamma-1)I_y)=0\)，所以 \(b_3(z_y)\) 可除以 \(p^2\)。更换 \(I_y\) 为 \(I_y+\operatorname{div} u\) 时，\(z_y\) 乘 \(\gamma(u)/u\)。前稿的驯惯性共轭式给
\[
 b_3(\gamma(u)/u)=-\frac{2p^2}{e}
                 \sum_{\mathfrak Q\mid S}\chi_{\rm s}^E(\operatorname{rec}_{\mathfrak Q}u).
\]
由于 \(D_{\rm s}\) 在 \(p\) 是局部 \(p\) 次方，整体互反使 \(\chi_{\rm s}^E(\operatorname{div}u)\) 等于右侧局部和的相反数。故 (6a) 的改变为零。更换 \(z_y\) 的权重一单位也平凡。由此 \(\Psi\) 是良定线性泛函，定义时只需局部惯性和已有的二阶字符。[驯惯性的共轭差公式](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#3-共轭差与固定类均不进入泛函)

对 \(x\in C[p]\) 取 (2) 中的 \(I,\alpha,\beta\)，在 (6a) 令 \(I_y=D_\Gamma I\)，\(z_y=\alpha/\beta\)。因为 \(\chi_{\rm s}^E\) 是范数拉回，\(\chi_{\rm s}^E(D_\Gamma I)=0\) 模 \(p\)。作为 \(E\) 的底域元素，\(\beta\) 在惰性素的三阶指数等于 \(p[\beta]_{2,\mathfrak q}\bmod p^3\)，理由是 \((Q_\ell^p-1)/(p(Q_\ell-1))\equiv1\bmod p^2\)。在分裂素，上方 \(p\) 个指数和同样等于 \(p[\beta]_{2,\mathfrak q}\bmod p^3\)。故 \(b_3(\beta)=-p\chi_2(Y)\)，其中 \(Y\) 由 \(I\) 表示。又 \(b_3(\alpha)=-b_3(pY)\)，符号来自主理想互反。由 (3) 遂得
\[
 \boxed{\quad
       \mathcal B_U(x)=\Psi(D_\Gamma x)
                      =-\Psi(\varpi^{p-2}x).
 \quad}                                                        \tag{6b}
\]
这使长度 \(p-1\) 的下界适用于 \(U\) 的全部深度四配置。只须控制 \(\Psi\) 在那些 \(n_i\ge p-1\) 因子的固定线上。特别地，若 \(t=1\)，\(n_1\le p-2\) 时升阶恒可行，\(n_1\ge p-1\) 时升阶恰当 \(\Psi\) 在任一 \(\nu=1\) 的类上为零。

同样的计算也适用于 \(A=m^{k_1}v^{k_2}\)。在 \(r_\ell=2\) 处，写 \(\kappa_\ell=-e/2\) 对 \(\ell\mid m\)，\(\kappa_\ell=e/2\) 对 \(\ell\mid v\)。将 \(-(2/e)\chi_{\rm s}^E\) 换成 \(\chi^E_{\prod_{r_\ell=2}\ell^{w_\ell/\kappa_\ell}}\)，指数在模 \(p\) 取值。它正是 \(b_{3,A}(\gamma\,\cdot)-b_{3,A}\) 除以 \(p^2\) 的惯性字符，在 \(p\) 处分裂。因此 (6a) 用减去这一字符的形式，给出相应的 \(\Psi_A\)，并有 \(\mathcal B_A(x)=-\Psi_A(\varpi^{p-2}x)\)。

## 3. 由原中央素计算属矩阵

对 \(1\le i\le t\)，记 \(g_i\) 为有理数 \(\ell_i\) 的普通 Kummer 字符拉回 \(E\)。它在所有有限处不分歧。在 \(\ell_i\) 上因 \(E/K\) 全分歧，根式赋值变为 \(p\)；在 \(p\) 处 \(\ell_i\equiv1\bmod p^2\) 给出局部开根。它为权重一且 \(\Gamma\)-不变。因为有理根式 \([\ell_i]\) 彼此由赋值区分，且限制到 \(E\) 的核只由权重一根式 \([T_c]\) 生成，故这 \(t\) 个字符独立。根据 (1)，它们组成 \(C/\varpi C\) 的满对偶基。因此中央权重一的属域正是
\[
                     E(\ell_1^{1/p},\ldots,\ell_t^{1/p}) .
                                                               \tag{7}
\]
这里属域指由 \(\Gamma\)-不变的模 \(p\) 普通权重一字符切出的部分。

写 \(G_{ij}=g_i(x_j)\)，\(x_j=[\mathfrak Q_j]_1\)。对 \(i\ne j\)，由剩余次数一得 \(G_{ij}=[\ell_i]_{1,\mathfrak q_j}\)。实际坐标由 \(\zeta\bmod\mathfrak q_j\equiv-a/b\equiv(-m/v)^p\) 确定。对角线可直接以 \(\ell_i/T_c^{h_i}\) 的局部幂类计算，其中 \(h_i w_i^R\equiv1\bmod p\)。剥去有理均匀元的 \(p\) 次幂，剩余单位为 \((T_c/\ell_i^{w_i^R})^{-h_i}\)。也可用第 1 节的固定类关系消去这个未知单位，得到
\[
     G_{ij}=[\ell_i]_{1,\mathfrak q_j}\ (i\ne j),\qquad
     G_{ii}=-(w_i^R)^{-1}
                  \sum_{j\ne i} w_j^R[\ell_i]_{1,\mathfrak q_j}.
                                                               \tag{8}
\]
所以 \(\operatorname{rank} G\) 恰给由固定理想表示的类在 \(C/\varpi C\) 中的维数。特别地，原中央素与原重数足以给出全部这一部分的矩阵。

还须加一列以计入范数单位。取 \(N_{E/K}z_*=\zeta\)，选理想 \(I_*\) 使 \((\gamma-1)I_*=\operatorname{div}z_*\)。可以同时避开 \(S\cup S_R\)。为此先用理想轨道解方程，再用主理想更换代表，并同步乘 \(z_*\) 以相应的范数一元素。在惰性或全分歧的底域素，\(z_*\) 的赋值为零，因为其范数是单位。在任一分裂底域素 \(\mathfrak q\)，记上方素为 \(\mathfrak Q_k=\gamma^k\mathfrak Q_0\)，并写 \(d_k(\mathfrak q)=v_{\mathfrak Q_k}(z_*)\)。由 \(\sum_k d_k(\mathfrak q)=0\)，方程对赋值是 \(a_{k-1}-a_k=d_k(\mathfrak q)\)。解得
\[
 v_{\mathfrak q}(N I_*)\equiv
           \sum_{k=0}^{p-1}k\,d_k(\mathfrak q)\pmod p
       \qquad(\mathfrak q\text{ 分裂}).
                                                               \tag{9}
\]
该和与上方起点无关。惰性处任意固定项的范数赋值是 \(p\) 倍，全分歧处取零。因而 \(h_i=g_i([I_*]_1)=\chi_{\ell_i}(N I_*)\) 可以用 (9) 及底域的逐素剩余指数计算。也可先在 \(K\) 中取权重一主元 \(\beta_*\) 生成 \((N I_*)_1\)，然后由整体互反得 \(h_i=e[\beta_*]_{1,\mathfrak q_i}\)，符号取算术 Frobenius。该过程只用一个范数方程及指定坐标。改变 \(z_*,I_*\) 所产生的新列与 \(h\) 相差 \(G\) 的一列组合，因为 \(\nu([I_*]_1)=1\)。

令 \(\mathcal G=[\,G\mid h\,]\)，则 \(\mathcal G\) 给出 \(C^\Gamma\) 在 \(C/\varpi C\) 中的完整像。在 (1) 的每个因子，固定线在该商中非零恰当 \(n_i=1\)。所以
\[
 \boxed{\quad
      \operatorname{rank}\mathcal G=\#\{i:n_i=1\},\qquad
      \dim C[p]/(\varpi C[p]+C^\Gamma)=t-\operatorname{rank}\mathcal G .
 \quad}                                                        \tag{10}
\]
若 \(\operatorname{rank}\mathcal G=t\)，无论 \(mv\) 上原浅素是否阻断底域提升，按指定惯性升阶到 \(E\) 的全局障碍都消失。若 \(\operatorname{rank}G=t-1\)，剩余障碍至多一维。若中央只有一颗重数不被 \(p\) 整除的素，\(G\) 为零，单个 \(h_i\) 的非零性恰判定 \(n_1=1\)。

还有两项直接后果。第一，在无原驯阻断时，若 \(h\) 与 \(G\) 的列空间独立，则 \(\nu\) 在 \(C^\Gamma\) 上可由一个属字符给出，从而消去 \(\varpi^{p-2}C[p]\subseteq\varpi C\)。由 (6) 得到全局第三层提升。第二，若已知 \(pC=0\)，则 (10) 可直接用于检验一般底数的式 (5)。在 \(C/\varpi C\) 选取补空间，可用 \(g_i\) 的值识别其代表理想。每个代表的 \(p\) 倍在权重一主化，再用 (5)。这给出 \(t-\operatorname{rank}\mathcal G\) 个主元的检验上界。对 \(U\) 还可用 (6b) 省去短因子。[理想 Artin 映射与范数相容](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 4. 下降差的矩阵判据及原根理想

若已构造保持原二阶字符及指定惯性的三阶 \(\chi_3\)，记 \(M\) 为其射线群，并置
\[
 \delta(Y)=\frac{\chi_3(\gamma Y)-\chi_3(Y)}{p^2}\bmod p,
 \qquad \psi=\delta+\frac2e\chi_{D_{\rm s}}^E .
                                                               \tag{11}
\]
\(\psi\) 是 \(C\) 上的普通字符，其在 \(C^\Gamma\) 上的限制正是 (6a)。加上 \(p^2\) 倍的任意普通字符调整 \(\chi_3\)，会把 \(\psi\) 改动一个共轭差。因而 \(\psi\) 在固定类上的值独立于此调整。[下降差的实际驯惯性](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#3-共轭差与固定类均不进入泛函)

这些固定类的值可以逐个读取。在中央全分歧的 \(\mathfrak Q_j\) 上，\(\delta\) 为零，因为素本身被 \(\gamma\) 固定，所以
\[
       \psi(x_j)=\frac2e\,[D_{\rm s}]_{1,\mathfrak q_j}.
                                                               \tag{12}
\]
其加权和为零。可直接核对这一点。对 \(T_c\) 应用 \(\chi_{D_{\rm s}}\) 的整体互反，在中央给出原重数的符号，在 \(S\) 上给出按 \(m,v\) 支撑分开取的 \(\pm\frac12\log\) 项。\(m,v\) 各自深至 \(p^3\)，删除其中 \(r_\ell\ge3\) 的素后仍有同样的深度，所以两个模 \(p\) 项均为零。

对上节选取的范数单位类 \(x_*=[I_*]_1\)，\((\gamma-1)I_*=\operatorname{div}z_*\) 可直接代入互反。令 \(Y_*\) 为对应射线类，并按 \(w_\ell=v_\ell(U)\) 取 \(b_3\)。有
\[
      \psi(x_*)= -b_3(z_*)/p^2+\frac2e\,\chi_{D_{\rm s}}(N I_*)
                                         \quad\text{于 }\mathbb F_p ,
                                                               \tag{13}
\]
其中 \(b_3(z_*)\) 表示 \(S\) 上的局部惯性总值。它被 \(p^2\) 整除，因为 \(\chi_2\) 在 \(\Gamma\) 下不变。第二项可用上节的同一个范数理想计算。若无原驯阻断，\(\chi_{D_{\rm s}}=0\)，且 (13) 化为 \(\log(U^e)/p^3\)，非零。

对任意浅素配置，也可规范 \(z_*\) 使 (13) 第一项具有这个相同的值。在惰性处，取 \(K_\mathfrak q\) 的二阶单位根 \(\xi_2\) 作局部范数原像，因为 \(N_{E_\mathfrak Q/K_\mathfrak q}\xi_2=\xi_2^p=\zeta\)。于是选择局部 \(z_*\) 同余 \(\xi_2\)，使 \([z_*]_{3,\mathfrak Q}\equiv(Q_\ell-1)/p\bmod p^3\)。分裂处可让一个上方局部值为 \(\zeta\)、其余为一。将这些局部原像同任意全局原像比较，商处处在相应的局部范数核。用局部 Hilbert 90 写成 \(\gamma(u)/u\)，再用弱逼近选一个全局 \(u\) 同时满足这些有限剩余条件。这样得到新 \(z_*\)，保持 \(N z_*=\zeta\)。取权重一投影时，惰性处预先按 \(\Delta\) 相容选取 \(\xi_2\)，故条件仍成立。此规范下 (13) 为
\[
            \Psi(x_*)=\frac{\log(U^e)}{p^3}
                          +\frac2e\,\chi_{D_{\rm s}}(N I_*)
                                                 \pmod p .
                                                               \tag{13a}
\]
于是即使有原驯阻断，也可用一个范数方程及分裂素的赋值矩读取 \(\Psi\) 的末列。

记 \(\mathbf y=(\Psi(x_1),\ldots,\Psi(x_t),\Psi(x_*))\)。若找到 \(\mathbf j\in\mathbb F_p^t\) 使
\[
                           \mathbf j^{\mathsf T}\mathcal G=\mathbf y .
                                                               \tag{14}
\]
则 \(\Psi\) 在固定类上等于属字符 \(\sum_i j_i g_i\)，它消去 \(\varpi^{p-2}C[p]\subseteq\varpi C\)。所以 (14) 已足以推出全局提升。若另有 \(pC=0\)，(14) 还是能否选择第三层提升使 \(\psi\) 为属字符的充要条件。此时对 \(C\) 上的模 \(p\) 线性泛函，消去 \(C^\Gamma\) 等价于属于 \(\gamma-1\) 在对偶上的像。故若 (14) 成立，就能通过普通字符扭转使 \(\psi\) 等于该复合。反过来，从底域来的有理根式字符在 \(\Gamma\) 下不变，必给 (14)。于是可选择第三层升阶使
\[
             \delta=\chi_{D_\delta}^E,\qquad
             [D_\delta]=[D_{\rm s}]^{-2/e}\prod_i[\ell_i]^{j_i}
                                \quad\text{于 }K^\times/K^{\times p}.
                                                               \tag{15}
\]
若无原驯阻断，(14) 等价于 \(h\) 与 \(G\) 的列空间独立，因为目标向量的前 \(t\) 项都为零，末项非零。若 \(\operatorname{rank}\mathcal G=t\)，\(C\) 已由长度一的因子组成，(14) 自动成立，且 (15) 的系数唯一。

回到原根理想，对 \(D=a,b\)，写 \(J_D^{\rm in}\) 为 \(J_D\) 中 \(\ell\equiv1\bmod p^2\) 且 \(r_\ell=2\) 的带重数部分，\(J_D^{\rm sp}\) 为其余部分。由中央根式在 \(ab\) 支撑的剩余式，这两部分在 \(E/K\) 分别惰性和分裂。令 \(\widehat J_D\) 为逐素选一个上方素并保留原重数的理想。\(\widehat I_c\) 也如此取。任何 (11) 的下降差都给 \(\delta(\widehat I_c)=0\)。原有效中央素的上方是固定素，其余中央项重数被 \(p\) 整除。

在 (15) 所述情形，两个侧理想有如下精确公式
\[
        \delta(\widehat J_D)=\chi_{D_\delta}(J_D^{\rm sp})
                            =-\chi_{D_\delta}(J_D^{\rm in}) .
                                                               \tag{16}
\]
第一个等号由范数给出，惰性素的贡献乘 \(p\)。为得第二个等号，只须检查 \(\chi_{\ell_i}\) 与 \(\chi_{D_{\rm s}}\) 在完整底域 \(J_D\) 上均为零。对 \(\chi_{\ell_i}\) 用侧主元 \(T_D\) 互反。在 \(\ell_i\mid R\) 处 \(c\equiv0\)，使 \(T_D^p\equiv1\)，而 \(r_{\ell_i}\ge2\) 使其剩余 \(\mu_p\) 是 \(p\) 次方。对 \(\chi_{D_{\rm s}}\) 同用 \(T_D\)，在两组 \(mv\) 支撑按 \(m,v\) 分别出现固定的单位根指数，正好由两组浅素的模 \(p^3\) 对数消去。因此 (16) 只读实际侧余因子中 \(r_\ell=2\) 的部分。没有此类侧素时，两侧提升理想与中央提升理想均读到零，而无原驯阻断时 (13) 已给出一个非零范数单位值。[两侧的权重一剩余公式](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#3-三个实际理想在共同驯部分的坐标)

## 5. 原整数高根的范数检验

同一个实循环域 \(F\) 可用来测试原有理因子。设 \(A\in\mathbb Q^\times\) 的有理素支撑在 \(ab\) 上。则 \(A\) 是 \(F/\mathbb Q\) 的元素范数当且仅当

- 对 \(\ell\mid A\) 且 \(r_\ell=2\)，\(v_\ell(A)\) 被 \(p\) 整除。
- 对每个 \(\ell_j\in S_R\)，\([A]_{1,\mathfrak q_j}=0\)。

第一条来自惰性素的范数赋值，分裂与惰性由中央 Frobenius 的原剩余公式决定。第二条来自中央全分歧素。必要性在剩余域取范数得到，充分性可在 \(\mathbb Q_{\ell_j}\) 取 \(A\) 的 \(p\) 次根，其在 \(F\) 的局部范数就是 \(A\)。其余有限处没有障碍，因为 \(A\) 为单位且扩张不分歧，\(p\) 又完全分裂。无穷处是实分裂，最后用 Hasse 范数定理。

特别地，若 \(S_R=\{\ell_0\}\)，则对 \(A=m,v,|b/m|,|a/v|,a,b\) 第二条自动成立。在原中央理想上，对 \(\chi_A\) 用 \(T_c\) 互反。\(A\) 的支撑位于 \(a,b\) 的某一侧，其中央加权符号为 \(\pm\log(A^e)/(2p^2)\bmod p\)，等于零。唯一重数非 \(p\) 倍的中央素于是逐素取零。又 \(F\) 的 \(p\) 类群为零，故第一条成立时可在 \(F^\times\otimes\mathbb Z_p\) 中选择范数原像。在分裂素上把原赋值放到任选的一颗上方素，在惰性素上把原赋值除以 \(p\) 放到唯一上方素。指定除子可主化，其元素范数等于 \(A\)，因为有理单位在张量后消失。[单中央有效素的实类群](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#5-提升的下降差及可计算的单位判据)

## 6. 复算与剩余全局条件

[复算程序](verify_central_genus_and_tame_norm_digit.py)检查 648 个有限域范数位、2,916 个带整数权重的对数与剩余和、72 个类群因子长度及 328 个分裂素赋值矩。另在 \(p=5\)、导子素数对 \((251,61001)\) 与 \((251,28001)\) 上复算式 (8)，秩分别为 \(0,1\)。两对素均为 \(1\bmod125\)，\(5\) 是各处五次剩余。这两组矩阵可在各自用两个非零导子坐标定义的实循环域上实现，核验中央分歧部分的秩随真实素因子变化。

式 (6b) 把全局提升障碍压到长因子的固定线，式 (14) 提供避免完整类群计算的充分检验，式 (16) 给出下降差怎样出现在原两侧理想上。仍需由费马整数方程推出与这些等式不相容的独立全局关系。在 (15) 可取且原侧素全部分裂的分支，三组根理想的下降差均为零，范数单位值仍可非零。要检测这部分需再利用带重数的理想关系。一般深度四和完整的两种情形仍待排除。
