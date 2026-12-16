# 二阶侧字符向有效素的转移

在 \(v_p(c)\ge4\) 且只有一颗有效中央素的分支，原高因子 \(mv\) 的二阶字符可转到两个非高侧余因子。两个侧余因子的 \(p\) 倍重数部分再由有理对数读取。结合中央的互补权重公式，若侧有效素都在第三圆分层分裂，则 \([v]_2/p\) 在有效中央素上的值由三组有效素、其相位和重数决定。单有效侧素另须满足 \(p\) 和 \(1-\zeta\) 的二阶剩余条件，以及普通 Gauss 局部值的消失。

## 1. 从两条侧幂等式转到非高支撑

设 \(p\ge5\)、\(a^p+b^p+c^p=0\) 为假想本原解，\(h=v_p(c)\ge4\)。记 \(K=\mathbb Q(\zeta_p)\)、\(e=p-1\)、\(\lambda=1-\zeta_p\)。沿用
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad -c=nR,\quad
 -b=mW_a,\quad -a=vW_b,\quad A=mv .
\]
这里 \(W_D=N J_D>0\)，\(J_a^p=(a+\zeta_p c)\)、\(J_b^p=(b+\zeta_p c)\)。中央理想 \(I_c\) 满足 \(I_c^p=((a+\zeta_p b)/\lambda)\)。设它有唯一有效素 \(\ell_0\)，令 \(\mathfrak q_0\) 是 \(\zeta_p\equiv-a/b\) 的指定素，\(w=v_{\ell_0}(R)\) 是 \(p\) 单位，写
\[
         I_c=\mathfrak q_0^w\mathfrak C^p,\qquad R=\ell_0^w R_1^p,
                                               \qquad R_1=N\mathfrak C .
\]
沿用上稿的权重一主元 \(T=T_c=\alpha^w S^p\)，其中 \(\operatorname{div}\alpha=e e_1\mathfrak q_0\)，\(\alpha=\alpha_1\) 是有效素的 Gauss 规范因子，\(S=S_1\) 有除子 \(e e_1\mathfrak C\)。这里及下文允许 \(K^\times\otimes\mathbb Z_p\) 中的主元，赋值、局部剩余和 Artin 都取其 \(p\) 部分。采用算术 Frobenius。[原权重与规范分解](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#2-从有效素分出一个整除层)

对所有支撑于 \(ab\) 的有理数 \(X\)，用同一 \(T\) 选支，定义规范二阶字符 \(\Phi_{X,2}\)。在 \(X\) 的每颗下方素处，它在局部单位上给 \(-v_\ell(X)[\,\cdot\,]_{2,\mathfrak q}\)，在 \(p\) 的自由局部单位方向为零。写 \(f_\ell\) 为 \(\ell\) 在 \(K\) 的剩余次数、\(Q_\ell=\ell^{f_\ell}\)；\(T\) 在 \(\ell\mid b\) 的 \(p\) 部分是 \(\xi_2^{-e/2}\)，在 \(\ell\mid a\) 是 \(\xi_2^{e/2}\)，\(\xi_2^p=\zeta_p\)。标记 \(\kappa_a=-e/2,\ \kappa_b=e/2\)，对应 \(\ell\mid W_a,\ \ell\mid W_b\)。已有 \(v_p(Q_\ell-1)\ge2\)，且 \(\Phi_{X,2}\) 模 \(p\) 为普通 \(\chi_X\)。对 \(X=m,v,a,b,W_a,W_b\) 各自，\(\log(X^e)\in p^3\mathbb Z_p\)，故这些二阶字符均在 \(p\) 处分裂。[同一规范的惯性与三组坐标](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#3-三个实际理想在共同驯部分的坐标)

对 \(T\) 互反给
\[
 \Phi_{ab,2}(I_c)\equiv
     \frac{\log(a^e)-\log(b^e)}{2p^2}=0\pmod{p^2},
\]
因为 \(a+b\) 的赋值是 \(ph-1\)。在每个中央素上 \(ab\equiv(mv)^p\)，所以 \(\chi_{ab}\) 在 \(\mathfrak C\) 的支撑逐素为零。由 \(p\nmid w\)，得到 \(\Phi_{ab,2}(\mathfrak q_0)=0\bmod p^2\)。再用精确等式 \(ab=mv\,W_aW_b\)，有
\[
 \boxed{\quad \Phi_{A,2}(\mathfrak q_0)
        =-\Phi_{W_a,2}(\mathfrak q_0)-\Phi_{W_b,2}(\mathfrak q_0)
                                                  \pmod{p^2} .\quad} \tag{1}
\]
这一步把原问题转到非高侧支撑，那里每颗素均在 \(K\) 完全分裂且有原 \(J_D\) 指定标签。中央 \([m]_1=[v]_1=0\) 于 \(\mathfrak q_0\)，因为 \(\Phi_{m,2}(I_c)\) 和 \(\Phi_{v,2}(I_c)\) 模 \(p\) 为零。由 \(a\equiv m^p,\ b\equiv v^p\) 于 \(\mathfrak q_0\)，\(\chi_{W_a}\)、\(\chi_{W_b}\) 在该素也为零。

## 2. 只保留侧有效重数

把每个侧余因子写为
\[
 W_D=E_D Z_D^p,\qquad
 E_D=\prod_{\ell\mid W_D,\,p\nmid u_\ell}\ell^{u_\ell},\qquad
                                  u_\ell=v_\ell(W_D) .
\]
用 \(S\) 的整体互反读 \(\chi_X\)，其中 \(X\) 取 \(A,ab,W_a,W_b\)。\(p\) 局部字符平凡。\(\operatorname{div} S\) 与 \(X\) 互素，全部共轭标签给 \(e\Psi_{\mathfrak C}(X)\)。在 \(\ell\mid W_D\)，各共轭素的 \([S]_{1,\mathfrak q}\) 相同，因为 \(S\) 属权重一。用 \(ab=A W_aW_b\) 及 \(\Psi_{\mathfrak C}(ab)=0\)，得到
\[
       \Psi_{\mathfrak C}(A)=-\sum_{D=a,b}\sum_{\ell\mid W_D}
                                     u_\ell[S]_{1,\ell}.
\]
右侧只保留 \(E_D\) 的素。在 \(\ell\mid W_D\)，用 \(T=\alpha^w S^p\) 及 \(T\equiv\pm\xi_2^{\kappa_D}\) 读
\[
       k_{D,\ell}:=-[S]_{1,\ell}
            =\frac{w[\alpha]_{2,\ell}
                            -\kappa_D(\ell-1)/p^2}{p}\quad\bmod p .
\]
分子在模 \(p^2\) 中可除以 \(p\)。于是
\[
 \boxed{\quad
            \Psi_{\mathfrak C}(A)=
                C_{\rm eff}:=\sum_D\sum_{\ell\mid E_D}u_\ell k_{D,\ell}
                     \quad\bmod p .\quad}                         \tag{2}
\]
这是原非有效中央块的两侧乘积符号，与两个非高侧有效块的精确比较。

对任一 \(\ell\mid W_aW_b\)，令 \(\Phi_{\ell,2}\) 取同一规范。将它作用于 \(\alpha\) 的主理想，\(\operatorname{div}\alpha=e e_1\mathfrak q_0\)。其 \(p\) 局部像至多阶 \(p\)，因为仅取 \(\mu_p\) 惯性及由它确定的均匀元值，而 \(\alpha\) 局部可开 \(p\) 次根。在 \(\ell\) 上的 \(e\) 个单位项由同一选支给 \(-e[\alpha]_{2,\ell}\)。于是
\[
                        \Phi_{\ell,2}(\mathfrak q_0)=[\alpha]_{2,\ell}.
\]
还可直接读出全部侧非有效重数的贡献。对 \(Z_D\) 用 \(\chi_\alpha\) 互反。它的唯一驯导子是 \(\ell_0\)，局部惯性系数在指定素为 \(-1\)，且 \(p\) 处分裂。因此 \(\chi_{Z_D}(\mathfrak q_0)=\chi_\alpha((Z_D))/e\)。又 \(\chi_T=w\chi_\alpha\)，其在 \(Z_D\) 各素处的值是 \(\kappa_D(\ell-1)/p^2\bmod p\)，所以
\[
             \chi_{Z_D}(\mathfrak q_0)
           = \frac{\kappa_D}{w}\frac{\log Z_D}{p^2}\pmod p .
\]
由 (1)，所需二阶侧字符可写成
\[
 \boxed{\quad
 \frac{\Phi_{A,2}(\mathfrak q_0)}p
    =-\sum_D\left(
         \frac1p\sum_{\ell\mid E_D}u_\ell[\alpha]_{2,\ell}
           +\frac{\kappa_D}{w}\frac{\log Z_D}{p^2}
                     \right)\pmod p .\quad}                       \tag{3}
\]
每个第一项的整和均可除以 \(p\)，因为 \(\Phi_{W_D,2}(\mathfrak q_0)\) 模 \(p\) 已消失，且 \(\Phi_{W_D,2}=\Phi_{E_D,2}+p\chi_{Z_D}\)。具体地，第一项依赖有效素的二阶 Gauss 值，第二项只依赖非有效整数因子的一个有理对数。

对多个有效中央素，令 \(\mathfrak Q=\prod_{\nu}\mathfrak q_\nu^{w_\nu}\)，写 \(I_c=\mathfrak Q\mathfrak C^p\)。取 \(\alpha_{\rm eff}=\prod_\nu\alpha_{1,\nu}^{w_\nu}\) 并乘适当的 \(\mu_p\)，使 \(T=\alpha_{\rm eff}S^p\)，如上稿 (9) 的构造。这个修正须保留在浅侧素上的二阶符号中。因 \(T\) 在 \(p\) 可开根，\(\alpha_{\rm eff}\) 也可。用 \(\alpha_{\rm eff}\) 的主理想同样给 \(\Phi_{\ell,2}(\mathfrak Q)=[\alpha_{\rm eff}]_{2,\ell}\)。对 \(T\) 应用 \(\chi_{Z_D}\)，丢去中央 \(p\) 倍重数，得到 \(\chi_{Z_D}(\mathfrak Q)=\kappa_D\log Z_D/p^2\)。既有的 \(\Phi_{ab,2}(I_c)=0\) 与 \(\chi_{ab}(\mathfrak C)=0\) 仍给 \(\Phi_{ab,2}(\mathfrak Q)=0\)。因此 (2)–(3) 的加权版本是
\[
 \begin{aligned}
 \Psi_{\mathfrak C}(A)
  &=\sum_D\sum_{\ell\mid E_D}u_\ell
         \frac{[\alpha_{\rm eff}]_{2,\ell}-\kappa_D(\ell-1)/p^2}{p},\\
 \frac{\Phi_{A,2}(\mathfrak Q)}p
  &=-\sum_D\left(\frac1p\sum_{\ell\mid E_D}u_\ell
             [\alpha_{\rm eff}]_{2,\ell}
                       +\kappa_D\frac{\log Z_D}{p^2}\right)
                                                       \quad\bmod p .
 \end{aligned}
\]
第二行的每个整和可除以 \(p\)，因为 \(\Phi_{W_D,2}(I_c)=0\bmod p\) 且 \(\mathfrak C^p\) 对模 \(p\) 不贡献。在有多颗有效素时，这些公式给的是加权总值，(4) 的逐有效素读法另需跨素关系。[多个有效素的奇权重分解](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#6-多个有效中央素的共同重数系统)

## 3. 两个二阶读值的对接

若 \(\ell\equiv1\bmod p^3\) 对所有 \(\ell\mid E_aE_b\) 成立，则 \([\alpha]_{1,\ell}=0\)，因为 \(T\) 的尖点剩余是 \(\xi_2^{\kappa_D}\)，且 \(\chi_T=w\chi_\alpha\)。取 \([\alpha]_{2,\ell}/p\) 时，只要 \(\xi_2^p=\zeta_p\)，额外的 \(p\) 次根相位不起作用。换 \(\zeta_p\) 的底域嵌入时，\(\alpha\) 的权重一恰好与坐标变化相消。故这些二阶读值只需原有效素、有效中央相位及 Gauss 规范式 \(\alpha=(G^p)^{e_1/c_1}\)。计算时可在含 \(\ell_0\) 次单位根的有限剩余扩张中计算 Gauss 和的 \(p\) 次幂，再回到底域取剩余。若有浅侧有效素，其 (2)–(3) 仍成立，\([\alpha]_{2,\ell}\) 必须使用 \(T\) 选定的 \(\xi_2\)。

沿用上稿 \(U_1,L_j,F_{D_0,2}\) 的记号，这里把上稿的圆分修正单位 \(D\) 记为 \(D_0\)，以免同侧下标混淆。上稿 (7) 的 \(H_0\) 满足
\[
       H_0=[U_1]_3/p^2-e[v]_2/p-w[\alpha/\ell_0]_2/p
                                      \quad\bmod p ,
\]
三个分子各有足够深度。将 (2) 代入上稿 (8) 后，得到
\[
 \boxed{\quad
     \frac{e[v]_2}{p}
      =\frac{[U_1]_3}{p^2}-w\frac{[\alpha/\ell_0]_2}{p}
         +\frac e w C_{\rm eff}-2\sum_{i\in\mathcal I} b_i L_{p-i}
         +2\frac{F_{D_0,2}(\mathfrak q_0)}p
                                                      \pmod p .\quad} \tag{4}
\]
左边在 \(\mathfrak q_0\) 按原 \(\xi_2=-m/v\) 读。若有效侧素均在第三圆分层分裂，右边完全由有效支撑、相位和重数给出。这样可在去掉两侧 \(p\) 倍重数后，求出中央有效素处的实际二阶整数根符号。由 \(m/v\equiv-\xi_2\) 可同时求 \(m\) 的值。在深度四，对照 \(\Phi_{A,2}(I_c)/p=(c/p^4)/a\bmod p\)，尚需从全局整数式独立限制 \(C_{\rm eff}\) 或 (3) 中的对数总和。[中央的互补权重读取](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#5-两侧乘积在非有效中央块上的读值) [原深度四乘积值](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#4-深度四必须付出的第三位)

## 4. 单有效侧素的额外限制

设 \(W_D\) 也只有一颗有效素 \(\ell_D\)，原重数 \(u_D\) 是 \(p\) 单位。先只用这个侧的假设，中央可以有多个有效素。因 \(W_D\equiv1\bmod p^3\) 且非有效重数是 \(p\) 倍，\(\ell_D\equiv1\bmod p^3\)。在每个原 \(J_D\) 指定素，若 \(M_D^p=D+c\)、\(M_F^p=F+c\)，则
\[
       c\equiv M_F^p,\qquad
      (M_D/M_F)^p\equiv \lambda,\qquad
                             (-n/M_F)^p\equiv p\zeta_p .
\]
所以 \(\lambda,p\) 在所有非高侧素上逐素都是 \(p\) 次剩余。原三行普通 Artin 值给 \(\Psi_{J_D}(m)=\Psi_{J_D}(v)=0\)，因为它们按 \(\log(m^e)/p^2,\log(v^e)/p^2\) 读取。对侧权重一主元 \(T_D\) 应用 \(\chi_R\)。在中央 \(T_D^p\equiv1\)，原素上 \(\zeta_p\) 是 \(p\) 次剩余，故 \(\Psi_{J_D}(R)=0\)。再用 \(-c=nR\) 和侧局部 \(c\equiv M_F^p\)，得到 \(\Psi_{J_D}(n)=0\)。只剩一个有效重数后，\(m,v,n\) 在指定 \(\mathfrak q_D\) 都是 \(p\) 次剩余。结合 \(\ell_D\equiv1\bmod p^3\)，有
\[
                             [\lambda]_{2,\mathfrak q_D}
                         =[p]_{2,\mathfrak q_D}=0 .               \tag{5}
\]

对每个正则偶权重 \(i\)，记 \(V_i=\prod_t\lambda_t^{\omega(t)^{-i}}\)；它是实圆分单位。用中央 \(T_{c,i}\) 与侧 \(T_{D,p-i}\) 的普通 Hilbert 互反。在 \(p\) 局部可开根，在中央 \(T_{D,p-i}\) 残余为 \(\mu_p\) 且是普通 \(p\) 次剩余。在侧 \(J_D\) 上，\(T_{c,i}^p\equiv V_i^{-1}\)，因为另一单位坐标为零、\(i\) 偶且指数和为零。两权重和是 \(1\bmod e\)，所以除去全部共轭标签的公因子 \(e\)，得到 \(\Psi_{J_D}(V_i^{1/p})=0\)。其中每个符号都按原重数加权，且选择 \(p\) 次根的歧义由当地 \(\zeta_p\) 为 \(p\) 次剩余消去。因此
\[
                        [V_i]_{2,\mathfrak q_D}=0
                                   \quad (i\in\mathcal I).      \tag{6}
\]

再取底域 \(p\) 的反共轭圆分塔字符 \(F_P\)，它模 \(p\) 为 \(\chi_p\)，且 \(F_P(J_D)\in p^2\mathbb Z_p\)，由侧根主元的 \(p\) 进深度。由于 \(p\) 在每颗侧素逐素为 \(p\) 次剩余，非有效重数全贡献零于模 \(p^2\)。故 \(F_P(\mathfrak q_D)\in p^2\mathbb Z_p\)。用 \(\mathfrak q_D\) 的原相位构造 Gauss 和 \(G_D\)，取其 \(p\) 上局部值 \(G_{D,0}\)。因 \(p\) 为 \(\ell_D\) 的 \(p\) 次剩余，\(G_{D,0}\) 在 \(K_\lambda\)。对 \(G_D^p\in K\) 用 \(F_P\) 作整体互反，得到
\[
        e c_1 F_P(\mathfrak q_D)=-p F_P(\operatorname{rec}_\lambda G_{D,0}),
                 \qquad \chi_p(\operatorname{rec}_\lambda G_{D,0})=0 .
                                                                  \tag{7}
\]
这里 \(c_1\) 是 Gauss 和权重一的单位系数，符号按算术 Artin。结合 (5) 将前稿的实 \(p\) 单位首矩公式用于这个侧循环域，首矩恰为零。若权重一因子长度至多 \(p-1\)，其固定线上的非零字符在整个 \(p\) 射线塔中都不能升过模 \(p^2\)。[原侧主元的高阶 \(F_P\) 公式](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#3-第三阶-artin-值的精度) [首矩与固定线提升](SECOND_CASE_CENTRAL_WILD_RAY_GROWTH.md#5-从导子求首矩与有限复算)

前稿的 Gauss 重数条件也有侧版本。令 \(\alpha_{D,j}\) 是 \(\ell_D\) 上依第 2 节同样规范的奇权重因子，\(\mathcal J=\{1\}\cup\{p-i:i\in\mathcal I\}\)。把侧主元写成 \(T_{D,j}=\alpha_{D,j}^{u_D}S_{D,j}^p\)，其中奇权重的主化与中央完全相同。权重一的 \(\alpha_{D,1}\) 在 \(p\) 可开根，因为 \(p\) 在实 \(p\) 次导子域分裂。记 \(d_{j,t}=\omega(t)^{-j}\)，在指定素对 \(T_{D,j}/W_D\) 取 \(p\) 次幂，去掉 \(t=1\) 项后有
\[
   (T_{D,j}/W_D)^p\equiv-c^{-e}\mathcal U_j,\qquad
             \mathcal U_j=\frac{\lambda}{p}
                                  \prod_{t=2}^{e}\lambda_{t-1}^{d_{j,t}} .
\]
这是因为其余线性因子为 \(-\zeta_p c\lambda_{t-1}\) 于剩余域，且 \(\prod_{t=2}^e\lambda_{t-1}=p/\lambda_e\)。在 \(\mathfrak q_D\)，\([M_F]_1=0\)、\(c\equiv M_F^p\)。因此于模 \(p^2\) 必有 \([\mathcal U_j]_2=p u_D[\alpha_{D,j}/\ell_D]_1\)。取 \(j=1\) 时右端为零。其余行的右端由同一阶乘公式复算。若同时用正则偶主元，则同一素上两个规范因子的互补 Hilbert 互反使偶因子的普通符号等于互补奇权重的普通值。故侧的绝对行和互补行也可完全用当前有效素、相位和重数计算。[规范因子及互补权重公式](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#3-只在有效素计算的联合限制)

## 5. 三条整数幂与所测第二位的独立性

固定 \(\ell_0\equiv1\bmod p^3\)、一个使 \(\lambda\) 和 \(p\) 为普通 \(p\) 次剩余的 \(\mathfrak q_0\)，以及一个正整数 \(w\) 与 \(p\) 互素。可选择满足上稿有效素 Gauss 筛的导子及重数。以下构造本原整数 \(a,b,c,m,v,n\) 满足
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad -c/n\in\mathbb Z,\quad
 v_p(c)=4,\quad v_{\ell_0}(c)=w,\quad
                 v_{\mathfrak q_0}(a+\zeta_p b)=pw .
\]
在这个部分整数系统中，\(\Phi_{mv,2}(\mathfrak q_0)/p\) 可取任意模 \(p\) 值。这里对组成 \(mv\) 的素任取 \(\xi_2^p=\zeta_p\) 给出规范惯性，所测的值与选支无关。构造尚未施加全局中央商等式。

取 \(L=K_2(\alpha^{1/p^2})\)，\(K_2=K(\zeta_{p^2})\)，用有限精度整数指数代表前面的 Gauss 规范因子 \(\alpha\) 的模 \(p^2\) 类。在 \(\mathfrak q_0\) 的赋值模 \(p^2\) 为一，且 \(K_2/K\) 在此分裂，故 \(L/K_2\) 是循环 \(p^2\) 次。令 \(r\) 为其生成元，用 \(\xi_2=\zeta_{p^2}\) 作坐标。\(L/K\) 正规，圆分生成元的任一提升在 \(r\) 上按 \(1+p\) 共轭。因此 \(r^p\) 是非平凡的中心交换子。由 \(\alpha\) 的权重一，\(L/\mathbb Q\) 也正规，\(\Delta\) 固定 \(r^p\)，因为根式权重与单位根权重相消。该域在 \(p,\ell_0\) 外不分歧。

在任何同时满足 \(q\equiv1\bmod p^3\) 且在 \(L/\mathbb Q\) 中 Frobenius 为 \(r^{p d}\) 的素 \(q\)，\(\alpha\) 是普通 \(p\) 次剩余。由第 2 节的主理想互反，\(\Phi_{q,2}(\mathfrak q_0)/p=d\)。这一步适用于任何 \(\xi_2\) 的选支，因为余下的值被 \(p\) 整除。额外有理同余可由 Chebotarev 加入。具体地，用 \(B=\mathbb Q(\mu_M)\)，若所指定的模 \(M\) 自同构在 \(p,\ell_0\) 的导子部分是恒等，便同时相容于 \(L\)。因为 \(B\cap L\) 在其它素上不分歧，\(B\) 的这些惯性因子在交域都平凡，且 \(r^{p d}\) 固定任何阿贝尔交域。[Artin 与 Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

以下选 \(m=q\) 并先固定整数 \(v,n\)。在 \(\ell_0\) 先取 \(b=1,c=\ell_0^w\)，从 \(a\equiv-\zeta_p\) 作局部 Fermat 的简单 Hensel 提升。模 \(\ell_0\) 的三个线性根式分别是 \(-\zeta_p,1,p(1-\zeta_p)\)，都可开根。取 \(m\equiv-\xi_2\)，再以 \(m^{-p}\) 缩放三个坐标，得到 \(m=1,\ v\equiv-\xi_2^{-1}\) 的局部精确状态。此 \(v\) 是模 \(\ell_0\) 的普通 \(p\) 次剩余。在 \(p\) 处，也可固定 \(m=1,n=p^4\)，令 \(s=n^p/p,\ c=-n H,\ a=1+nH,\ b=s-a\)。由
\[
                    H^p=(a^p+(s-a)^p)/(ps)
\]
在 \(H=1\) 用严格 Hensel 得 \(H\equiv1\bmod p^3\)。右边是整系数多项式且模 \(p^4\) 等于一，差式导数的赋值为一。最后 \(v^p=b+c\equiv-1\bmod p^4\)，开 \(v\equiv-1\bmod p^3\)。取两处充分高的有限精度，保留所要求的局部赋值和原标签。[深度四的同时局部幂](SECOND_CASE_SIDE_ANGULAR_RAY_AND_BRANCH_TRANSFER.md#4-固定中央域时侧局部幂条件可与任意角差相容)

用这两处的 \(v\) 同余及 Dirichlet 取 \(v=-q_v\) 为固定负素数，\(|v|\equiv1\bmod p^3\)。取固定 \(n\) 满足两处原同余，令 \(v_2(n)=1\) 且 \(n\equiv1\bmod q_v\)。这些条件互素。要求 \(m=q\equiv1\) 在所定的 \(p,\ell_0\) 精度上，并且 \(q\equiv1\bmod q_v\)。对每个奇素 \(s\mid n,\ s\ne p\)，用 \(m\equiv-v\bmod s^{v_s(n)}\)，同时指定下一位使 \(v_s(m^p+v^p)=v_s(n)\)。因为 \(s\nmid pv\)，仅有一个下一位须剔除。于 \(2\) 令 \(m+v\equiv4\bmod8\)。这些要求都是模有限整数的可逆剩余类，满足前面关于 \(p,\ell_0\) 的相容性。选上述 Chebotarev 素时剔除整除 \(n^p-pv^p\) 的有限素。

由 \(m,v,n\) 还原三个整数。每个 \(s\mid n\) 上的深度给 \(v_s(c)=v_s(n)\)，所以 \(-c/n\in\mathbb Z\) 且商与 \(n\) 互素。\(a,b\) 在 \(2,p\) 均为单位。奇素若整除 \(a,c\)，必为 \(q\)，但 \(q\nmid n^p-pv^p\)；若整除 \(b,c\)，必为 \(q_v\)，而 \(n^p/p\equiv1/p\ne m^p\equiv1\bmod q_v\)。奇素若同时整除 \(a,b\)，必整除 \(n\)，且 \(m^p-v^p\equiv-2v^p\ne0\) 于该素。这证明本原性。最后 \(|v|\) 是模 \(\ell_0\) 的 \(p\) 次剩余，所以 \(\Phi_{|v|,2}(\mathfrak q_0)\) 是固定的 \(p\) 倍数。可变的 \(q\) 令总侧字符的第二位取遍 \(\mathbb F_p\)。对于足够大的 \(q\)，因为 \(v,n\) 固定，\(|c|^p\) 的增长超过 \(|a^p+b^p|\)，故全局 Fermat 等式确实不成立。该构造留下的独立输入正是实际中央商方程及其完整支撑。

## 6. 有限复算

以 \(p=5,\ell_0=251\) 为辅助 Gauss 域，在四颗浅素及四颗深素上直接计算 \(\alpha\) 的剩余，核对 40 个浅层、160 个深层的 \(k_{D,\ell}\) 相位读值。分别用 Gauss 局部展开和第二圆分层范数列，交叉核对 \(251,21001,26501,28001\) 上的 \(F_P/p\)。对 \(p=5\)，侧候选 \(827501,1949251,3678751\) 的全部 \(\lambda_t\) 与 \(p\) 均为 \(p^2\) 次剩余，\(F_P\bmod25\) 分别为 \(15,20,0\)，故前两颗由 (7) 排除出单有效侧素配置。另核对 \(\ell_0=1080251\) 在 \(p=5\) 时通过上稿的中央相容筛，可作为第 5 节的固定有效中央素。计算涉及辅助数域与有限剩余，所测范围不含全局原解。[复算程序](verify_effective_side_gauss_transfer.py)

还需在 (2)–(4) 中使用真正的中央商等式，把有效侧支撑与其余整数因子继续联动。一般第一情形和第二情形均未闭合。
