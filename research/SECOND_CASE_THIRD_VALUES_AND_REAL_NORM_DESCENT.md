# 三组原根理想的第三位与实范数下降

在 \(v_p(c)=4\) 的中央循环域里，只要指定的三阶字符存在，其在原中央理想的保范数提升上的完整值就由原整数的对数给出。惰性原素增加的剩余次数使二次对数项自动相消。对两侧各用自己的循环域，可取得同样的完整读值。本文还用实范数方程构造了有理型下降差的原像，并确定它如何作用在三组实际根理想上。

## 1. 原重数与保范数理想

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 为假想本原解，\(v_p(c)=4\)。记
\[
 e=p-1,\quad K=\mathbb Q(\zeta_p),\quad \zeta=\zeta_p,\quad
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad -c=nR .
\]
原根理想 \(I_c,J_a,J_b\) 分别来自
\[
 \beta_t=(a+\zeta^t b)/(1-\zeta^t),\qquad a+\zeta^t c,\qquad b+\zeta^t c .
\]
例如 \((\beta_t)=(\sigma_t I_c)^p\)，\(NI_c=R\)。这三个理想的有理支撑与 \(S=\{\ell:\ell\mid mv\}\) 均互素。对 \(\ell\in S\) 写 \(f_\ell=\operatorname{ord}_p(\ell)\)、\(Q_\ell=\ell^{f_\ell}\)、\(r_\ell=v_p(Q_\ell-1)\ge2\)。取原来的 \(T=T_c\)，规范为 \(T\equiv1\bmod(1-\zeta)^2\)，其中
\[
 T^p=\prod_{t=1}^e\beta_t^{d_t},\qquad
 d_t\equiv\omega(t)^{-1}\bmod p^3,\quad d_{p-t}=-d_t,\quad d_1=1.
\]
置 \(E=K(\theta)=KF,\ \theta^p=T\)，\(\gamma\theta=\zeta\theta\)。取 \(p\) 上一个分支使 \(\theta\equiv1\bmod(1-\zeta)^2\)，这是可行的，因为 \(T\) 在 \(p\) 是很深的局部 \(p^2\) 次幂。此处 \(F\) 是由原中央导子决定的实循环 \(p\) 次域，\(p\) 在 \(F\) 完全分裂。[原整数分解和权重一的范数](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#1-底域权重一根式) [中央开根与局部深度](SECOND_CASE_RATIONAL_CENTRAL_CORRECTION_AND_DUAL_PHASE.md#1-一个有理范数修正)

在每颗 \(\ell\mid R\) 的指定底域素 \(\mathfrak q_\ell\)，设 \(w_\ell^R=v_\ell(R)\)。若 \(p\nmid w_\ell^R\)，则 \(E/K\) 全分歧；若 \(p\mid w_\ell^R\)，则不分歧。故可以构造保范数的整数理想
\[
    Y_c=\sum_{\ell\mid R}\frac{w_\ell^R}{f(\mathfrak Q_\ell/\mathfrak q_\ell)}
                     \mathfrak Q_\ell,\qquad N_{E/K}Y_c=I_c .       \tag{1}
\]
其中 \(\mathfrak Q_\ell\) 为任意一颗上方素。惰性时剩余次数为 \(p\)，恰有 \(p\mid w_\ell^R\)，所以用实际重数除以 \(p\)。分裂时选取一个上方分支并保留重数，此时重数已被 \(p\) 整除。对理想用加法记号。

记 \(A=m^{k_1}v^{k_2}\)，\(w_\ell=v_\ell(A)\)。在 \(S\) 的每颗底域素上，二阶坐标根 \(\xi_2\) 固定由 \(T\) 决定，即 \(T\) 的剩余 \(p\) 部分等于 \(\xi_2^{\kappa_\ell}\)，其中 \(\kappa_\ell=-e/2\) 对 \(\ell\mid m\)，\(\kappa_\ell=e/2\) 对 \(\ell\mid v\)。于是 \(r_\ell=2\) 时 \(E/K\) 惰性，\(r_\ell\ge3\) 时分裂。设 \(\chi_3\) 是 \(E\) 上的权重一字符，模 \(p^3\) 取值，在 \(S\) 外不分歧，且在 \(S\) 的惯性为 \(-w_\ell[u]_{3,\mathfrak Q}\)。它模 \(p^2\) 为完整的 \(\chi_2=\Phi_{A,2}|_E\)。沿用算术 Artin。三阶根在分裂的各上方素取同一个；在惰性素，取 \(\xi_{3,\mathfrak Q}^p=\xi_2\)，使 \(\theta\) 的剩余 \(p\) 部分等于 \(\xi_{3,\mathfrak Q}^{\kappa_\ell}\)。[原素上的二、三阶惯性](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#2-局部第三层数据与一个全局泛函)

这些选支可沿 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 相容延拓。为此取 \(\omega(t)\) 的模 \(p^3\) 整数代表 \(a_t\)。\(\sigma_t\theta/\theta^{a_t}\) 在 \(K\) 中，因为它被 \(\gamma\) 固定。由 \(T^p\) 的群环公式先除一次 \(p\)，再对 \(\theta\) 除一次 \(p\)，得到这个比值是 \(\prod_s\beta_s^{c_s}\) 乘一个 \(\mu_p\) 相位，其中 \(p\mid c_s,\ c_{p-s}=-c_s\)。在规范的 \(p\) 分支上两边用模 \((1-\zeta)^2\) 比较，消去这个相位。于 \(S\) 上每对 \(\beta_s/\beta_{p-s}\) 约化为 \(\pm\zeta^{s}\) 或 \(\pm\zeta^{-s}\)，故比值的剩余 \(p\) 部分为一。这样 \(\theta\) 的剩余 \(p\) 部分具有所需的模 \(p^3\) 权重。改变一个惰性素的三阶根只会给三阶惯性添 \(p^2\) 倍的同支撑普通有理 Kummer 字符，因此不改变是否存在指定提升。[三阶选支的调整](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#3-共轭差与固定类均不进入泛函)

## 2. 中央理想的完整第三位

对任何避开 \(S\) 的射线类 \(Y\)，在权重一上有精确的转移式
\[
             \chi_3(N_\Gamma Y)=p\chi_3(Y)\pmod{p^3},
                   \qquad N_\Gamma=\sum_{r=0}^{p-1}\gamma^r .       \tag{2}
\]
取底域范数的权重一主元 \(\beta\)，利用底域该权重的普通类群为零。\(N_\Gamma Y\) 由 \(E\) 中的 \((\beta)\) 表示。对分裂的 \(\mathfrak q\mid S\)，\(\beta\) 在上方的三阶指数和为 \(p[\beta]_{2,\mathfrak q}\)。在惰性处同式成立，因为 \((Q_\ell^p-1)/(p(Q_\ell-1))\equiv1\bmod p^2\)。故 \(N_\Gamma Y\) 的值恰为 \(p\Phi_{A,2}(NY)\)。这给出 (2)；用于一般 \(Y\) 时先取权重一即可。[转移与群环差公式](SECOND_CASE_CYCLIC_LIFT_AND_EXPLICIT_NORM_ROW.md#4-改变二阶提升与检验范围)

在有效中央素上，\(\operatorname{div}_E\theta\) 的重数就是指定的 \(d_t w_\ell^R\)。在惰性而不分歧的中央素上，重数是 \(d_tw_\ell^R/p\)，与 (1) 相同。在分裂的中央素上，每个上方素重数均为 \(d_t w_\ell^R/p\)，故由 (2) 可以改成在任意一个上方素放置 \(d_t w_\ell^R\)。最后按各标签用 \(d_t\omega(t)\equiv1\bmod p^3\)，得到
\[
                         \chi_3(\operatorname{div}_E\theta)=e\chi_3(Y_c).
                                                                    \tag{3}
\]

在分裂的 \(\mathfrak q\mid S\)，\(\theta\) 的上方三阶指数和等于 \([T]_{3,\mathfrak q}=\kappa_\ell(Q_\ell-1)/p^2\)。这是因为 \(N_{E/K}\theta=T\)。在惰性处按 \(\theta\) 定三阶根后，唯一上方指数为 \(\kappa_\ell(Q_\ell^p-1)/p^3\)。惰性时 \(p\log Q_\ell\) 在 \(p^3\mathbb Z_p\)，所以
\[
              (Q_\ell^p-1)/p^3\equiv\log Q_\ell/p^2\pmod{p^3}.
\]
在分裂处用 \(v_p(Q_\ell-1)\ge3\) 同样可将 \((Q_\ell-1)/p^2\) 换成 \(\log Q_\ell/p^2\)。惰性处直接使用 \((Q_\ell-1)/p^2\) 会留下一个二次项，计算上层的剩余次数正好消去该项。于是对 \(\theta\) 作整体互反，从 (3) 得
\[
 \boxed{\qquad
       \chi_3(Y_c)=
       \frac{-k_1\log(m^e)+k_2\log(v^e)}{2p^2}\pmod{p^3}.
       \qquad}                                                     \tag{4}
\]
只要提升存在，此值与提升的选择及 (1) 的上方素选择都无关。特别地，对 \(A=m/v\)，右边等于 \(-\log R/p^2\bmod p^3\)，用原整数等式给出的 \(\log((mv)^e)\equiv2\log R\bmod p^7\)。对 \(A=mv\)，右边等于 \(-\log((m/v)^e)/(2p^2)\)，它的第二位已知非零。[原中央对数关系及深度四的非零值](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位)

## 3. 各用自己的循环域读取两侧第三位

记 \(I_a=J_a,\ I_b=J_b\)。对 \(i=a,b\)，用 \(i+\zeta^tc\) 的相同权重一开根 \(T_i\)，置 \(E_i=K(\theta_i)\)，其中 \(\theta_i^p=T_i\)，规范一个 \(p\) 分支。在 \(S\) 保持同一个二阶坐标 \(\xi_2\)（仍由 \(T_c\) 确定），写 \(T_i\) 的剩余 \(p\) 部分为 \(\xi_2^{b_{i,\ell}}\)，取
\[
 b_{i,\ell}=\kappa_{i,\ell}+p\rho_{i,\ell},\qquad
                 0\le\rho_{i,\ell}<p .
\]
原 \(\kappa_{i,\ell}\) 的两列是 \((e/2,e)\) 对 \(i=a\)，\((e,e/2)\) 对 \(i=b\)，\((-e/2,e/2)\) 对 \(i=c\)，其中第一列用于 \(\ell\mid m\)。中央的 \(\rho_{c,\ell}=0\)。这些 \(\rho_{i,\ell}\) 由原根式给出，在同一有理素的全共轭上相同，因为 \(T_i\) 的剩余 \(p\) 部分随 \(\xi_2\) 同权。在每个 \(E_i\) 的惰性素，使 \(\theta_i\) 的剩余 \(p\) 部分等于 \(\xi_{3,i}^{b_{i,\ell}}\)，用上述整数代表固定三阶选支。在分裂素，沿用同一个底域三阶根。[三组根式的实侧剩余](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#3-三个实际理想在共同驯部分的坐标) [两侧比值的低层相位](SECOND_CASE_SHARED_RATIO_THIRD_PHASES.md#3-两侧之差减中央值)

若 \([E_i:K]=p\)，对 \(I_i\) 按 (1) 作保范数提升 \(Y_i^{(i)}\)，并假设有同样形式的 \(\chi_{3,i}\) 存在，仍要求它模 \(p^2\) 完整地等于 \(\Phi_{A,2}|_{E_i}\)。第 2 节逐字应用于这一组数据。三阶相位的共轭相容性也同样成立，因为在 \(S\) 上每对 \((i+\zeta^sc)/(i+\zeta^{-s}c)\) 是符号乘 \(\zeta^s\) 或 \(\zeta^{2s}\)。若 \([E_i:K]=1\)，取 \(Y_i^{(i)}=I_i\)，此时 \(r_\ell\ge3\) 对所有 \(\ell\in S\) 成立，使用 \(T_i\) 本身的整体互反即可。于是
\[
          \chi_{3,i}(Y_i^{(i)})
            =\sum_{\ell\in S}\frac{w_\ell b_{i,\ell}}{f_\ell}
                              \frac{\log Q_\ell}{p^2}\pmod{p^3}.   \tag{5}
\]
若三个指定提升都存在，则各自的对角值比较为
\[
 \chi_{3,a}(Y_a^{(a)})-\chi_{3,b}(Y_b^{(b)})-\chi_{3,c}(Y_c)
       =p\sum_{\ell\in S}\frac{w_\ell(\rho_{a,\ell}-\rho_{b,\ell})}
                                   {f_\ell}\frac{\log Q_\ell}{p^2}
                                                        \pmod{p^3}. \tag{6}
\]
这里使用三个 \(\kappa\) 的整数线性关系。右侧在 \(r_\ell=2\) 时须保持两项的整数差，直接约化模 \(p\) 会改变第三位。这是分别在三个域所得指定读数的比较。将某个提升范数拉回共同合成域，再在别的域的根理想上使用 (5)，需额外处理相对范数带来的倍数。

## 4. 属矩阵核内的有理范数与范数单位值

回到中央 \(E=KF\)。记 \(\ell_1,\ldots,\ell_t\) 为有效中央素，令 \(G\) 为原来的强歧义属矩阵，\(h_i=g_i(x_*)\) 为范数单位列，其中 \(g_i=\chi_{\ell_i}|_E\)。选 \(I_*^\circ,z_*\) 使 \((\gamma-1)I_*^\circ=\operatorname{div}z_*\)、\(N_{E/K}z_*=\zeta\)，且 \(I_*^\circ\) 避开 \(p\) 和各指定支撑。对 \(\mathbf j=(j_1,\ldots,j_t)^{\mathsf T}\) 取 \(D=\prod_i\ell_i^{j_i}\in\mathbb Q_{>0}\)，记 \(g_D=\chi_D|_E\)。以下各式对 \(D\) 的模 \(p\) 幂类而言。[显式选择 \(I_*^\circ,z_*\)](SECOND_CASE_CYCLIC_LIFT_AND_EXPLICIT_NORM_ROW.md#1-原中央字符的二阶提升)

首先有
\[
                   G^{\mathsf T}\mathbf j=0
                      \quad\Longleftrightarrow\quad
                                      D\in N_{F/\mathbb Q}F^\times .
                                                                    \tag{7}
\]
确实，在有效中央素 \(\ell_i\)，\(g_D\) 在 \(E\) 的相应局部域不分歧，故它在该素的 Frobenius 为零恰当 \(D\) 在 \(E_{\mathfrak Q_i}\) 已为 \(p\) 次幂。这等价于 \(D\) 的底域幂类属于 \(T\) 张成的线，亦即是 \(E_{\mathfrak Q_i}/K_{\mathfrak q_i}\) 的元素范数。后一等价可用驯符号，或用局部范数子群的指数 \(p\) 以及 \(T=N\theta\)。此处 \(K_{\mathfrak q_i}=\mathbb Q_{\ell_i}\)，该条件也就是 \(F/\mathbb Q\) 的局部范数条件。其余有理素处 \(D\) 是单位且 \(F\) 不分歧，\(p\) 处与实无限处均分裂。最后用循环域的 Hasse 范数定理。[局部 Artin 和 Hasse 范数定理，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

若 (7) 成立，选 \(\epsilon\in F^\times\) 使 \(N\epsilon=D\)。记 \(\mathfrak l_i\) 为 \(F\) 的全分歧素，写
\[
     \operatorname{div}_F\epsilon=\sum_i j_i\mathfrak l_i+(\gamma-1)J,
     \qquad NJ=(B),\quad B\in\mathbb Q_{>0}.
\]
在非中央的惰性素赋值为零，在分裂素逐轨道的赋值和为零，故可取 \(J\) 如上。令 \(D_\Gamma=\sum_{r=0}^{p-1}r\gamma^r\)，置
\[
                         b_D=B\,\epsilon^{D_\Gamma}.               \tag{8}
\]
由 \((\gamma-1)D_\Gamma=p-N_\Gamma\)，得
\[
  \operatorname{div}_F b_D
     =\frac{p(p-1)}2\sum_i j_i\mathfrak l_i+pJ,\qquad
                 \frac{\gamma b_D}{b_D}=\frac{\epsilon^p}{D} .
                                                                    \tag{9}
\]
所以 \(b_D\) 在实虚拟单位空间 \(V_F\) 中，且 \(g_D=\chi_{b_D}\circ(\gamma-1)\) 在 \(p\) 外的理想上成立。反过来，若 \(b\in V_F\) 满足 \((\gamma-1)[b]=-[D]\)，在 \(E\) 的中央固定素上取 \(\chi_b\circ(\gamma-1)\) 即知 \(G^{\mathsf T}\mathbf j=0\)。由此 (7) 又刻画了有理固定根式中属于 \((\gamma-1)V_F\) 的部分。

所有 \(p\) 上局部 \(b_D\) 的 \(L_F\) 值相同，因为 \(D\in\mathbb Q_p^{\times p}\)。若把这个常向量的单个值记作 \(L_F(b_D)_0\)，则
\[
                        \mathbf j^{\mathsf T}h=-L_F(b_D)_0.        \tag{10}
\]
证明是对 \((\gamma-1)I_*^\circ=\operatorname{div}z_*\) 读 \(\chi_{b_D}\)。由 (9) 左边给 \(g_D(I_*^\circ)\)。右边由整体互反等于 \(p\) 上各处的局部符号和的负值。局部字符在相对循环群下相同，所以这个和就是对应局部字符在 \(N z_*=\zeta\) 上的值。对有理局部单位 \(u\)，普通 Kummer 字符在 \(\operatorname{rec}_\lambda\zeta\) 上的值为 \(\log(u^e)/p\bmod p\)。这可对有理整数代表用驯惯性及整体互反得到，再按局部 \(p\) 幂类约化；被 \(p\) 整除的赋值因子不贡献。由此得 (10)。改变 (8) 的选择所得差在 \(V_F^\Gamma\)，由有理 \([\ell_i]\) 生成，其 \(L_F\) 值都为零。于是对完整属矩阵还得到
\[
 \mathcal G^{\mathsf T}\mathbf j=0
            \quad\Longleftrightarrow\quad
                             [D]\in(\gamma-1)\ker L_F .             \tag{11}
\]
[实虚拟单位的反射](SECOND_CASE_CENTRAL_REFLECTION_AND_LONG_FACTOR.md#1-实子域的反射维数) [底域单位根的局部字符](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#2-保留完整字符的提升条件)

## 5. 从实范数构造第三层的有理型下降差

设 \(p\mid w_\ell\) 对所有 \(r_\ell=2\) 的原侧素成立。此时保留原赋值有底域规范三阶字符 \(\Phi_{A,3}\)，它在 \(p\) 上消去 \(U_2\)，在 \(\operatorname{rec}_\lambda\zeta\) 的读值为 \(p^2\ell_A\)，其中 \(\ell_A=\log(A^e)/p^3\bmod p\)。它的拉回与第 1 节所定的 E 上三阶惯性一致，惰性处的剩余次数因子不改变这个结论，因为 \(p\mid w_\ell\)。对任一 \(D\) 满足
\[
                 G^{\mathsf T}\mathbf j=0,\qquad
                         \mathbf j^{\mathsf T}h=\ell_A,             \tag{12}
\]
用 (8) 构造
\[
                   \chi_3=\Phi_{A,3}|_E+p^2\chi_{b_D} .            \tag{13}
\]
它具有原惯性及完整二阶约化，且在 \(p\) 分裂。确实，\(\chi_{b_D}\) 在 \(p\) 外不分歧，其 \(p\) 上局部字符由有理单位根式给出，导子至多 \(\lambda^2\)。式 (10) 消去 \(\zeta\) 上的值，\(\lambda/\bar\lambda=-\zeta\) 又消去均匀元值。由 (9) 得 \(\delta_A(Y)=(\chi_3(\gamma Y)-\chi_3(Y))/p^2=g_D(Y)\)。反过来，给定有理型下降差的指定提升，它的 \(\delta_A\) 是不分歧不变字符，来自某个此形 \(D\)。在强歧义理想上这种共轭差为零。在 \(I_*^\circ\) 上读同一差，由主元 \(z_*\) 的 \(S\) 上惯性给出，且该惯性是 \(\Phi_{A,3}\) 的范数拉回。因此其值为 \(\Phi_{A,3}(\operatorname{rec}_\lambda\zeta)/p^2=\ell_A\)，这正是 (12) 的第二项。于是 (8)–(13) 给出了有理型下降差的直接构造。[底域的惯性规范及有理单位导子](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#4-深度四必须付出的第三位)

对两侧 \(I_i=J_i\)，若每颗在 \(E/K\) 惰性的原素重数都被 \(p\) 整除，可按 (1) 取保范数提升 \(Y_i\)。在 \(Y_i\) 上，(13) 给出精确读值
\[
     \chi_3(Y_i)=\Phi_{A,3}(I_i)
             +p^2\sum_{\mathfrak q\mid I_i,\ \mathfrak q\ {\rm 分裂}}
                       v_{\mathfrak q}(I_i)\,\chi_{b_D}(\mathfrak Q_\mathfrak q)
                                                          \pmod{p^3}. \tag{14}
\]
惰性素上的 \(\chi_{b_D}\) 为零，因为其上方素是底域理想延拓，而 \(N_{E/K}b_D\in K^{\times p}\)。在分裂处可逐素读取实根式的剩余。改变全局提升但保持同一个有理型下降差，只能加 \(p^2\) 倍的普通属字符。在保范数的 \(Y_i\) 上，该属字符等于其底域值。旧稿从 \(T_i\) 的整体互反已证 \(\chi_{\ell_j}(I_i)=0\)，故 (14) 在已经固定上方分支时与全局提升的这种改变无关。

实际上，在本节的浅素重数条件下，每个指定提升都可写成 \(\Phi_{A,3}|_E+p^2\chi_b\)，其中 \(b\in V_F\)、\(L_F(b)=-\ell_A\mathbf1\)。两字符相减除以 \(p^2\) 给权重一 Kummer 字符，故根式可从 \(F\) 取。\(p\) 外无分歧，故赋值被 \(p\) 整除。\(p\) 上的局部差来自 \(\Phi_{A,3}\)，导子至多 \(\lambda^2\)，而有理根式的 \(p\) 赋值若非 \(p\) 倍，其局部开根的导子是 \(\lambda^{p+1}\)，所以这里也须有 \(p\) 倍赋值。条件 \(L_F(b)=-\ell_A\mathbf1\) 恰好消去全部 \(p\) 处分歧及均匀元值。[实根式的局部导子区分](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#5-提升的下降差及可计算的单位判据)

这时可以在**同一个中央域内**比较三组保范数理想。对 \(T_i\) 用底域 \(\Phi_{A,3}\) 互反，\(p\) 处因 \(T_i\in U_2\) 消失。在 \(r_\ell=2\) 的底域素，由 \(p\mid w_\ell\) 可保留 \([T_i]_2\) 后乘 \(w_\ell\)，且 \((Q_\ell-1)/p^2\) 换成 \(\log Q_\ell/p^2\) 的误差被 \(w_\ell\) 消去。因而 \(\Phi_{A,3}(I_i)\) 也由 (5) 的右端给出。结合 (4) 与 (14) 的 \(b\) 版本，得
\[
 \begin{aligned}
   \chi_3(Y_a)-\chi_3(Y_b)-\chi_3(Y_c)
      &\equiv p\sum_{\ell\in S}
        \frac{w_\ell(\rho_{a,\ell}-\rho_{b,\ell})}{f_\ell}
                               \frac{\log Q_\ell}{p^2}\\
      &\quad +p^2\chi_b(Y_a-Y_b)\pmod{p^3}.
 \end{aligned}                                                      \tag{14a}
\]
与分域的 (6) 相比，同域的余项就是这一个实根式的 Artin 值。若要求两侧分别保留底域第三值，精确条件是 \((-\ell_A\mathbf1,0,0)\) 属于映射 \(b\mapsto(L_F(b),\chi_b(Y_a),\chi_b(Y_b))\) 的像。

对任何原浅部配置，若存在有理型下降差 \(\delta_A=\chi_{B_{\rm s}^{-2/e}D}^E\)，上述保范数 \(Y_a,Y_b\) 也都满足 \(\delta_A(Y_i)=0\)。这是因为底域同样有 \(\chi_{B_{\rm s}}(I_i)=0\)，其证明按两组原浅素的 \(\log(m_{\rm s}^e),\log(v_{\rm s}^e)\) 消去。这个总值与单颗分支的第三位变化可以同时发生。若在某颗分裂素改用 \(\gamma^k\mathfrak Q_\mathfrak q\)，第三位改变
\[
      p^2 k\,v_{\mathfrak q}(I_i)\,
                      \chi_{B_{\rm s}^{-2/e}D}(\mathfrak q).
                                                                    \tag{15}
\]
因此对于固定的下降差，独立改动上方分支时，两侧某个第三位若可变，就可取遍整个位；恰当每颗分裂素的系数都为零时，该侧第三位与选支无关。[原侧根理想的整体消失](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#4-下降差的矩阵判据及原根理想)

## 6. 单有效中央素的短因子及非有理下降差

仍假设每颗 \(r_\ell=2\) 的原侧素有 \(p\mid w_\ell\)。设仅有一颗有效中央素 \(\ell_0\)，且
\[
              C\simeq\mathcal O/(\varpi^n),\qquad 1\le n\le p-2 .
\]
取 \(\pi_F=N_{\mathbb Q(\zeta_{\ell_0})/F}(1-\zeta_{\ell_0})\)，令 \(\tau=\gamma^{-1}-1\)、\(d=e-n\)。则 \(b=\pi_F^{\tau^{d}}\) 是实单位，\(L_F(b)\) 是非零常向量，记其单个值为 \(L_0\)。这是因为 \(\pi_F^\tau\) 生成实单位模，实单位对数像是长度 \(e-n=d\) 的单个模 \(p\) 循环因子。再作用 \(\tau^{d-1}\) 得其非零固定线。因 \(C\) 的截断长度为 \(n<e\)，这个计算只用圆分周期模 \(p^2\)。所以可以明确取
\[
      \chi_{3,A}=\Phi_{A,3}|_E+p^2 s_A\chi_b,\qquad
                                  s_A=-\ell_A/L_0\bmod p .        \tag{16}
\]
这一定在 \(p\) 分裂，且保留原惯性和完整二阶字符。[单导子的单位与周期](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#5-提升的下降差及可计算的单位判据)

对于 (16) 的下降差，有 \(\delta_{A,0}=s_A\chi_{\pi_F^{\tau^{d+1}}}\)。因此任一相同惯性及二阶约化的提升，都满足
\[
                \delta_A\circ\varpi^{n-1}
                           =s_A\chi_{\ell_0}|_E .                 \tag{17}
\]
对 (16)，证明用 \(\tau^e\equiv N_\Gamma\bmod p\) 与 \(N\pi_F=\ell_0\)。换提升时，\(\delta_A\) 加一个普通字符乘 \(\varpi\)，它的 \((n-1)\) 次差为零。若 \(s_A\ne0\)，(17) 表明整个下降差链的长度恰为 \(n\)，包括无法用有理根式给出下降差的 \(n\ge2\) 分支。

对有保范数提升的原两侧 \(Y_i\)，其类都在 \(\varpi C\)，因为 \(\chi_{\ell_0}(I_i)=0\) 且该属字符张成 \(C/\varpi C\) 的满对偶。于是 \(n\ge2\) 时，\((n-1)\) 次共轭差在这两条理想上消失，而下一项对任一相同条件的提升均为
\[
       \delta_A(\varpi^{n-2}Y_i)
                  =s_A\chi_{\pi_F^{\tau^{p-2}}}(Y_i).              \tag{18}
\]
这里 \(\delta_A\) 是普通字符。换提升时额外项消去 \(\varpi^{n-1}Y_i\)，因为 \(Y_i\) 的类在 \(\varpi C\)。式 (18) 中 \(\pi_F^{\tau^{p-2}}\) 可换为 \(\pi_F^{D_\Gamma}\)，两者的模 \(p\) 幂类相差一个有理 \(\ell_0\)，其字符在 \(Y_i\) 为零。特别地，\(n=2\) 时 (18) 就是原两侧理想本身的下降差，用一个明确实单位在原分裂素上的剩余计算。惰性素的值由实单位范数消去。

## 7. 复算与剩余约束

[复算程序](verify_third_values_and_real_norm_descent.py)以 \(p=5,7,11,13\) 的实际有限域验证了 1,296 个三阶剩余读值与 48 个浅素上的带符号进位，另检验了 500 个范数除子校正。在 \(p=5\)、导子 \(251,21001,28001\) 上用圆分周期读取 (10) 的局部值，分别为 \(1,0,1\)，与独立高斯和给出的属列 \(4,0,4\) 相反。

式 (4) 已读取中央第三位，(14a) 与 (18) 把两侧的部分下降问题转为指定实根式的剩余。要沿此途径继续排除假想解，需要从三条原整数幂等式取得固定上方分支的独立关系，约束这些实际加权和，或者证实相应的提升本身被禁止。
