# 两侧根理想的角分量与保分支转移

在深度四的中央循环域中，原两侧的部分下降差可以用 \(p\) 上角分量直接读取。这里用的是保留原理想范数的提升，以及其 \(p\) 倍的主元。对单有效中央素，模 \((1-\zeta)^2\) 的权重一射线群是循环 \(\mathcal O\)-模，其长度恰比普通类群长 \(p-1\)。原整数幂等式给出的共同侧开根域能保留完整的主理想重数；其范数仍对中央分支取和。最后用固定中央辅助域检验哪些单分支信息可以从原局部 Barlow 条件获得。

## 1. 一个仅在 \(p\) 处分歧的射线群

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 是假想本原解，\(v_p(c)=4\)。沿用 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\)、\(K=\mathbb Q(\zeta)\)、\(\lambda=1-\zeta\)、\(e=p-1\)。中央域 \(E=K(\theta)=KF\)，\(\theta^p=T_c\)，\(\Gamma=\langle\gamma\rangle\)，\(F/\mathbb Q\) 是实循环 \(p\) 次域，\(p\) 在 \(F\) 完全分裂。令 \(C=(\operatorname{Cl}(E)\{p\})_1\)，\(\varpi=\gamma-1\)，\(\mathcal O=\mathbb Z_p[X]/(\Phi_p(X))\)。[中央导子与原权重](SECOND_CASE_CENTRAL_REFLECTION_AND_LONG_FACTOR.md#1-实子域的反射维数)

对 \(E\) 的全部 \(p\) 上素取模数 \(\prod_{s=0}^{p-1}\mathfrak p_s^2\)，其中 \(\mathfrak p_s=\gamma^s\mathfrak p_0\)。在射线 \(p\) 类群取权重一分量 \(M\)。用算术 Artin，令 \(z_s\) 是 \(\zeta\) 在 \(\mathfrak p_s\) 的局部像。射线正合列给
\[
    0\longrightarrow W\longrightarrow M\longrightarrow C\longrightarrow0,
    \qquad W=\bigoplus_s\mathbb F_p z_s\big/\mathbb F_p\sum_s z_s .
                                                                    \tag{1}
\]
因为 \(p\) 在 \(E/K\) 分裂，每个局部域都是 \(K_\lambda\)，且模 \(\lambda^2\) 的主单位 \(p\) 部分是 \(\mu_p\)。全局权重一单位只有 \(\mu_p\)，故只除去其对角像。底域 \(K\) 对模 \(\lambda^2\) 的同权射线类群为零，因为普通类群的该权重为零且单个单位根坐标被全局 \(\mu_p\) 消去。群环范数 \(N_\Gamma=\sum\gamma^j\) 对 \(M\) 是先取理想范数再延拓，故为零。因此 \(M,W,C\) 都是 \(\mathcal O\)-模，\(W\) 的长度为 \(e\)。[射线正合列与局部 Artin，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

由 Kummer 对偶，\(\operatorname{Hom}(M,\mathbb F_p)\) 对应于实虚拟单位 \(V_F\)。外素的不分歧条件给各赋值被 \(p\) 整除，\(p\) 上导子至多 \(\lambda^2\) 也要求赋值为 \(p\) 倍。因为根式可由 \(F\) 中元素表示，\(p\) 上局部根式来自 \(\mathbb Q_p^\times\)。有理单位给导子至多 \(\lambda^2\)，而有理根式的 \(p\) 赋值非 \(p\) 倍时导子为 \(\lambda^{p+1}\)。在 \(W\) 上这个对偶正是实虚拟单位的对数映射 \(L_F\)，归一化为 \(\chi_b(z_s)=L_F(b)_s\)。[实虚拟单位及局部导子](SECOND_CASE_CENTRAL_REFLECTION_AND_LONG_FACTOR.md#1-实子域的反射维数) [局部单位根坐标](SECOND_CASE_THIRD_VALUES_AND_REAL_NORM_DESCENT.md#4-属矩阵核内的有理范数与范数单位值)

对 \(x\in C[p]\)，取任意上方射线类 \(Y\) 并定义 \(\partial x=pY\in W\)。这个量良定，且
\[
   \operatorname{im}\partial=pM\cap W
           =L_F(V_F)^\perp=\varpi^{d}W,\qquad
    \dim_{\mathbb F_p}\ker\partial=\dim_{\mathbb F_p}A_F[p],
    \qquad d=\dim_{\mathbb F_p}L_F(V_F).                            \tag{2}
\]
其中 \(A_F=\operatorname{Cl}(F)\{p\}\)。第二个等号用所有模 \(p\) 字符消去 \(pM\)，第三个来自 \(W\) 的循环结构。最后的维数由
\(M[p]/W\simeq\ker\partial\)、\(\dim M[p]=\dim V_F=e+\dim A_F[p]\) 得出。特别地，一个普通模 \(p\) 字符 \(\chi:C\to\mathbb F_p\) 可以在 \(M\) 升到模 \(p^2\) 恰当它消去 \(\ker\partial\)。这是有限阿贝尔 \(p\) 群中模 \(p\) 字符可提升恰当消去 \(M[p]\) 的判据。

若只有一颗有效中央素 \(\ell_0\)，实类群 \(A_F=0\)，由原来的歧义类数公式。因此 \(M[p]=W\)，其固定线是一维。任何非零 \(\mathcal O\)-循环因子给 \(M[p]\) 至少一个固定方向，所以若 \(C\simeq\mathcal O/(\varpi^k)\)，则
\[
                         M\simeq\mathcal O/(\varpi^{e+k}).           \tag{3}
\]
这也给出了每个普通模 \(p\) 字符在这个仅准许 \(\lambda^2\) 导子的射线群中都可升至 \(p^2\)。若 \(k\le e\)，则 \(C[p]=C\)，\(\partial\) 把整个 \(C\) 嵌入 \(W\)，像为 \(\varpi^{e-k}W\)。

## 2. 原侧理想的角分量差

对一个元素 \(\alpha\) 定义 \(t_s(\alpha)\) 为 \(\mathfrak p_s\) 上剥去 \(\lambda\) 赋值后、取权重一在 \(U_1/U_2\) 的 \(\zeta\) 指数。也可以对 \(\mathbb Z_p\) 张量后的元素取此指数。若 \(x=[I]_1\in C[p]\)，取避开 \(p\) 的代表 \(I\) 及权重一主元满足 \(pI=\operatorname{div}\alpha\)，则
\[
                      \partial x=-\sum_s t_s(\alpha)z_s .          \tag{4}
\]
负号来自主元的整体 Artin 关系。改变主元只添对角向量。

若 \(x\) 固定于 \(\Gamma\)，取 \((\gamma-1)I=\operatorname{div}u\)、\(Nu=\zeta^{\nu(x)}\) 及 \(NI=(B)\) 的主元。用 \(D_\Gamma=\sum_s s\gamma^s\) 得
\[
                pI=\operatorname{div}(Bu^{D_\Gamma}).
\]
底域元素 \(B\) 的局部角分量是对角向量。又 \(\sum_s t_s(u)=\nu(x)\)，而 \(D_\Gamma=-\varpi^{p-2}\) 在 \(W\) 上成立。故
\[
      \partial x=\nu(x)\varpi^{p-2}z_0,\qquad
            t_{s+1}(\alpha)-t_s(\alpha)=\nu(x).                    \tag{5}
\]
第二式用 \(\varpi^{p-2}z_0\) 的系数为 \(-(s+1)\bmod p\)，包括 \(s=p-1\) 的零系数。此式对强歧义类的读值为零，对规范范数单位类给一个非零值。[范数单位坐标的定义](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#1-范数单位坐标)

设只有一个有效中央素，且 \(2\le k\le p-2\)。若原侧 \(I_i=J_i\) 的每个惰性素重数都被 \(p\) 整除，就可在中央域中取保范数提升 \(Y_i\)。因为底域的属值 \(\chi_{\ell_0}(I_i)\) 为零，\(x_i=[Y_i]_1\in\varpi C\)。设
\[
     x'_i=\varpi^{k-2}x_i,\qquad
                p\varpi^{k-2}Y_i=\operatorname{div}\alpha_i
\]
按权重一取主元。此时 \(x'_i\in C^\Gamma\)。对于原来的 \(A=m^{k_1}v^{k_2}\) 的三阶提升，\(k\le p-2\) 保证提升存在。其共轭差 \(\delta_A\) 加上 \((2/e)\chi_{B_{\rm s}}^E\) 为普通字符，在固定类上等于 \(\Psi_A\)。这里 \(B_{\rm s}=m_{\rm s}^{k_1}v_{\rm s}^{-k_2}\)，下标表示 \(r_\ell=2\) 的原浅部。原三组根式在两组浅部支撑上的整体互反给出 \(\chi_{B_{\rm s}}^E(Y_i)=0\)。该字符是范数拉回，也消去 \(Y_i\) 的全部正阶共轭差。于是
\[
 \boxed{\quad
          \delta_A(\varpi^{k-2}Y_i)
                =\Psi_A(x_*)\bigl(t_{s+1}(\alpha_i)-t_s(\alpha_i)\bigr).
          \quad}                                                    \tag{6}
\]
其中 \(x_*\) 以 \(\nu(x_*)=1\) 归一化。这给出原两侧的次高共轭差，只需两个 \(p\) 分支的角分量。只要原侧理想可保范数，公式也适用于原浅素阻断底域提升的配置。若 \(k=2\)，读出的就是 \(\delta_A(Y_i)\) 本身。此时 \(N Y_i=J_i\) 使 \(N_{E/K}\alpha_i\) 的除子等于原 \(i+\zeta c\) 的权重一除子。两者的比是 \(\mu_p\) 中的全局单位。式 (5) 的线性序列具有总和零，而原 \(i+\zeta c\) 的角分量也为零，故该单位的指数为零。在张量的权重一分量精确有 \(N\alpha_i=e_1(i+\zeta c)\)。其局部深度读取角分量之和，式 (6) 读取角分量之差。[原浅部消失和固定线泛函](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#4-下降差的矩阵判据及原根理想) [显式范数单位行](SECOND_CASE_CYCLIC_LIFT_AND_EXPLICIT_NORM_ROW.md#3-第三层障碍的范数单位值)

若 \(k=2\)，可以另行处理重数不能被 \(p\) 整除的惰性素。固定 \(\mathfrak p_0,\mathfrak p_1\)，在整个 \(C=C[p]\) 定义 \(d(x)=t_1(\alpha)-t_0(\alpha)\)，其中 \(pI=\operatorname{div}\alpha\)。式 (4) 使它良定，且式 (5) 给 \(d|_{C^\Gamma}=\nu\)。给指定三阶提升加上 \(p^2\chi\)，其中 \(\chi\) 是普通字符，使 \(\delta_A\) 增加 \(\chi\circ\varpi\)。在长度二的 \(C\) 中，这些变化恰为消去 \(C^\Gamma\) 的字符。因此可以选提升使其普通修正 \(\delta_A+(2/e)\chi_{B_{\rm s}}^E\) 等于 \(\Psi_A(x_*)d\)。在每颗底域素上选一个上方分支并保留原重数，定义 \(\widehat J_i\)，则 \(N\widehat J_i=J_i+(p-1)J_i^{\rm in}\)，其中 \(J_i^{\rm in}\) 为原理想的带重数惰性部分。于是此规范下有
\[
        \delta_A(\widehat J_i)=\Psi_A(x_*)d([\widehat J_i]_1)
                          +\frac2e\chi_{B_{\rm s}}(J_i^{\rm in}) .  \tag{6a}
\]
式 (6a) 使用的角差锚定在 \(\mathfrak p_0,\mathfrak p_1\)，也相应固定了三阶提升在属方向上的自由度。

## 3. 共同侧开根域中的精确主理想

用原 \(m^p=a+c,\ v^p=b+c\)，在 \(K\) 之外取 \(\rho^p=-(1-\zeta)c\)，令 \(L=K(\rho)\)。它在 \(p\) 全分歧，因为 \(\rho^p\) 的 \(\lambda\) 赋值为 \(4e+1\equiv-3\bmod p\)。有在同一个域中的两条精确范数式
\[
  N_{L/K}(m+\rho)=a+\zeta c,\qquad
  N_{L/K}(v+\rho)=b+\zeta c,\qquad
                        (m+\rho)-(v+\rho)=m-v .                    \tag{7}
\]
在 \(J_a\) 的每颗素，\(\rho\bmod\mathfrak q=-m\) 是唯一使 \(m+\rho\) 消失的简单根，\(\rho^p\) 是单位且该素含 \(\mu_p\)，故 \(L/K\) 分裂。原重数 \(w=v_{\mathfrak q}(J_a)\) 恰在指定上方素出现为 \(p w\)。对 \(J_b\) 用 \(\rho=-v\) 同理。因此在 \(L\) 中有
\[
                       (m+\rho)=\mathcal J_a^p,\qquad
                       (v+\rho)=\mathcal J_b^p,
                       \qquad N_{L/K}\mathcal J_i=J_i.              \tag{8}
\]
于 \(L E\) 延拓这两式时，\(p w\) 仍出现在每个中央上方分支各自对应的 \(\rho\) 分支。因为 \(L/K\) 在侧素分裂，所以即使 \(E/K\) 在那里惰性，\(\rho\) 的开根也不改变新相对次数。结果是
\[
                       N_{LE/E}(\mathcal J_i O_{LE})=J_i O_E .    \tag{9}
\]
这里 \(E\cap L=K\)，由 \(E\) 在 \(p\) 分裂及 \(L\) 在 \(p\) 全分歧。式 (9) 的右边是底域理想的延拓。对于保范数 \(Y_i\)，它等于 \(N_\Gamma Y_i\)，所以在 (1) 的射线群中已为零。若要用 (8) 证明 (6) 的角差为零，需要在这个公共开根域中保留一个中央分支的主理想信息；仅用 (7)–(9) 的相对范数会取整个中央轨道的和。

## 4. 固定中央域时，侧局部幂条件可与任意角差相容

以下固定一个真实的辅助中央域，取单有效中央素且 \(k=2\)。这是有具体例子的条件，例如 \(p=5,\ell_0=21001\)。设 \(H/E\) 为普通类域中对应于权重一部分 \(C\) 的子域。该权重一商在 \(\Delta\) 与 \(\Gamma\) 下都稳定，故 \(H/\mathbb Q\) 正规。由于 \(\operatorname{Gal}(E/K)\) 循环，\(\operatorname{Gal}(H/K)\) 的导群为 \((\gamma-1)C\)，阶为 \(p\)，并且是 \(\nu\) 非零的固定线。令 \(B/K\) 为任一有限阿贝尔扩张，包含 \(\mu_{p^3}\)、\(p^{1/p}\)、\((1-\zeta)^{1/p}\)。加上其 \(\mathbb Q\) 共轭可令 \(B/\mathbb Q\) 正规。因为 \(BE/K\) 阿贝尔，\((\gamma-1)C\) 固定 \(H\cap BE\)。由 Chebotarev，对任意 \(x\in(\gamma-1)C\)，有无穷多有理质数 \(q\) 及 \(K,E\) 上的指定素，使 \(q\) 在 \(BE\) 完全分裂，且指定素在 \(H/E\) 的算术 Frobenius 为 \(x\)。所有这些上方素的普通属值为零，改变 \(E\) 分支也保持 \(x\)。[Chebotarev 定理，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf) [导子 \(21001\) 的精确长度](SECOND_CASE_CENTRAL_REFLECTION_AND_LONG_FACTOR.md#6-证据范围与仍需的整数约束)

在这样的 \(q\) 处固定 \(c=1,b=q^w\)，取 \(a\equiv-\zeta\bmod q\) 的分支解 \(a^p+1+b^p=0\)。Hensel 给精确的 \(q\) 进解。\(v^p=b+1,\ m^p=a+1,\ n^p=p(a+b)\) 的剩余分别是 \(1,1-\zeta,-p\zeta\)，全有非零的 \(p\) 次根，故这三条线性等式在同一个 \(q\) 进状态同时精确成立。\(v_q(a+\zeta)=pw\)，其它标签单位，故该侧重数正好是 \(w\)。交换 \(a,b\) 得另一侧。于是可在固定辅助中央域中实现实际侧素所要求的局部条件，同时让 \(\nu([\mathfrak Q]_1)\) 取任意值，且已消去逐素普通属值。对有限多颗素可逐颗独立指定。

这些局部状态还可拼入一个本原整数三元组，保留 \(v_p(c)=4\) 及三条精确线性幂。先在 \(p\) 固定 \(m=1,\ n=p^4,\ s=n^p/p\)，写 \(c=-nT,\ a=1+nT,\ b=s-a\)。由
\[
             T^p=\frac{a^p+(s-a)^p}{ps},\qquad a=1+nT
\]
在 \(T=1\) 用严格 Hensel 得单位根，因为右边模 \(p^4\) 等于一，差式导数有赋值一。再在 \(v=-1\) 开 \(v^p=b+c\)，其偏差仍深至 \(p^4\)。在各指定有理素合并 \(m,v,n\) 的有限精度，保留前述侧重数和 \(p\) 深度。于 \(2\) 取 \(m,v\) 奇且模 \(4\) 相反，\(n\) 偶。先选实际 \(m\)，再令 \(v\equiv1\) 于 \(m\) 的未指定奇素因子，故 \(m,v\) 互素。最后选 \(n\)，使它被 \(mv\) 的未指定奇素因子整除，而与 \(m^p-v^p\) 的其余未指定素因子互素，同时保持已有条件。用
\[
       a=\frac{n^p/p+m^p-v^p}{2},\quad
       b=\frac{n^p/p-m^p+v^p}{2},\quad
       c=\frac{m^p+v^p-n^p/p}{2}
\]
复原整数。前两坐标是奇数；两两互素性由上述对 \(mv\) 与 \(m^p-v^p\) 的条件逐素给出。于是两侧在同一个整三元组中可保留全部指定的局部读值和重数。

这只固定了辅助 \(E\) 以及有限批原侧的局部数据。拼合保留三条整数线性幂和有限批精确赋值。全局费马等式与真实中央导子仍是额外约束。

## 5. 有限复算和剩余约束

对于 \(p=5,\ell_0=21001\)，以 \(\ell_0\) 的最小本原根定向 \(\gamma\)。记 \(\pi_F=N_{\mathbb Q(\zeta_{\ell_0})/F}(1-\zeta_{\ell_0})\)，取 \(u_0=\pi_F^{D_\Gamma}\)。其唯一可能非零的赋值被 \(p\) 整除，而实单位对数在 \(p\) 处为零。确实，\(\tau=\gamma^{-1}-1\) 时 \(L_F(\pi_F^{\tau^{p-3}})\) 是非零常向量，\(\tau\) 消去该向量，且 \(D_\Gamma\equiv\tau^{p-2}+N_\Gamma\bmod p\)，有理 \(\ell_0\) 的对数也为零。故 \(u_0\) 给出普通字符。其 \(\gamma\) 差是 \(\chi_{\ell_0}\)，来自 \((\gamma^{-1}-1)D_\Gamma\equiv N_\Gamma\bmod p\)。因此 \(\chi_{u_0}\) 在 \(\varpi C\) 非零，可用来检测该线上的 \(\nu\)。[周期对数的固定向量](SECOND_CASE_THIRD_VALUES_AND_REAL_NORM_DESCENT.md#6-单有效中央素的短因子及非有理下降差)

| 有理素 \(q\) | 指定 \(\zeta\bmod q\) | \(u_0\bmod q\) | \(\chi_{\ell_0}\) | \(\chi_{u_0}\) |
|---:|---:|---:|---:|---:|
| 729784751 | 640440230 | 188869260 | 0 | 0 |
| 4268453251 | 3328983027 | 252334595 | 0 | 1 |

两颗素都满足 \(q\equiv1\bmod 5^3\ell_0\)，在指定剩余嵌入下 \(5,\,1-\zeta,\,\ell_0\) 都是五次幂。以有限域乘积直接计算各圆分周期，再逐位 Hensel 提升，核对两颗素在重数 \(1,2,3\) 下的侧赋值和三条线性根式。另核对了 364 个式 (5) 的群环角分量模型。表中两行的结论限于这个固定辅助域及指定局部状态。[复算程序](verify_side_angular_ray_and_branch_transfer.py)

式 (6) 或 (6a) 将长度二分支的剩余项定位在角分量。要闭合该分支，还须利用整体商方程与真实中央导子，在原两侧完整支撑的加权角差间建立足以推出矛盾的关系。
