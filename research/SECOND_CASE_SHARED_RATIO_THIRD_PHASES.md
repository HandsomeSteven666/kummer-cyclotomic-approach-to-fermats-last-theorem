# 深度四的共同三阶提升与中央相位

若 \(v_p(c)=4\) 且中央余因子 \(R\) 为整数 \(p\) 次幂，一个中央开根可同时指定两侧有理坐标的第三层分支。对同一个 \(M_a/M_b\) 提升，两侧 Artin 值之差减去中央 Artin 值，只取决于实际线性根支撑上的单位根相位。这条关系对全部具有指定模 \(p\) 字符的提升成立。固定完整的二阶字符后，两侧第三位已确定。第 7 节将这一比较推广到更深且 \(R\) 满足相应整数幂条件的情形。

后续证明通过新的圆分单位关系与式 (13) 矛盾，已排除本页的深度四整数幂分支及第 7 节的 \(R=R_0^{p^{h-3}}\) 分支。[中央最大整数幂的排除](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md)

## 1. 中央开根固定第三层分支

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(h=v_p(c)=4\)。沿用 \(K=\mathbb Q(\zeta_p)\)、\(e=p-1\)、\(\lambda=1-\zeta_p\)、\(L_j=\mathbb Q(\xi_j)\)，其中 \(\xi_1=\zeta_p\)、\(\xi_{j+1}^p=\xi_j\)。记 \(m=M_a,\ v=M_b\)，即 \(M_D^p=D+c\)（\(D=a,b\)）。侧理想为 \(J_D^p=(D+\zeta_p c)\)。中央记号为
\[
 \beta_t=\frac{a+\zeta_p^t b}{1-\zeta_p^t},\qquad
 I_c^p=(\beta_1),\qquad R=NI_c,\qquad -c=nR,\qquad n^p=p(a+b).
\]
设 \(R=R_0^p\)。在每个 \(\ell\mid R\) 上，\(I_c\) 只选取一个 \(K\) 一次素，重数是 \(v_\ell R\)，所以存在整理想 \(\mathfrak C\) 满足 \(\mathfrak C^p=I_c\)。有 \(\mathfrak C^{p^2}=(\beta_1)\)。沿用 \(m\mid b,\ v\mid a\)，三组非高支撑 \(J_a,J_b,I_c\) 两两互素，且 \(m,v\) 的支撑与这三组都互素。写 \(s=a+b\)。由原整数分解，
\[
 v_p(s)=4p-1,\qquad R\equiv1\bmod p^4,\qquad
 \log(D^e)\equiv p\log R\bmod p^{4p-1}.
 \tag{1}
\]
[整数分解及中央开根条件](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

取 \(d_t\equiv\omega(t)^{-1}\bmod p^5\)，\(d_1=1\)、\(d_{p-t}=-d_t\)。对两侧用上一稿的权重一根 \(T_D\)，并用同一组系数开中央二次根，
\[
 T_D^p=\prod_{t=1}^e(D+\zeta_p^t c)^{d_t},\qquad
 S^{p^2}=\prod_{t=1}^e\beta_t^{d_t},\qquad T_c=S^p .
 \tag{2}
\]
所有根均规范为在 \(\lambda\) 处同余 \(1\bmod\lambda^2\)。中央式右侧除子全为 \(p^2\) 倍，且 \(\beta_t/a-1=s\zeta_p^t/(a(1-\zeta_p^t))\) 的深度为 \((4p-1)e-1\)。每开一次根前，根式保持权重一，局部已是 \(p\) 次幂，余下的不分歧开根障碍落在 \(A_{K,0}=0\)。两次开根后 \(S\) 在 \(p\) 处仍为局部 \(p^3\) 次幂。对 \(\sigma_u:\zeta_p\mapsto\zeta_p^u\)，群环系数比较给 \(\sigma_u S/S^{\omega(u)}\) 为线性因子乘积的 \(p^3\) 次幂。这里 \(\omega(u)\) 取模 \(p^5\) 的整数代表。该精度足够用于下文，\(\mu_p\) 常数由局部规范消去。[权重一的逐次开根](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#1-任意层的权重一开根) [侧根与赋值](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#1-底域权重一根式)

在 \(\ell\mid ab\) 的素 \(\mathfrak q\) 上，成对取 \(\beta_t/\beta_{p-t}\)。若 \(\ell\mid a\) 则该比值为 \(-\zeta_p^t\)，若 \(\ell\mid b\) 则为 \(-\zeta_p^{-t}\)。令 \(\epsilon_a=1,\epsilon_b=-1\)，对于 \(\ell\mid D\) 有
\[
 S^{p^2}\bmod\mathfrak q=\pm\zeta_p^{\epsilon_D e/2}.
 \tag{3}
\]
因此 \(S\) 的剩余 \(p\) 部分有精确阶 \(p^3\)，且 \(r_\ell=v_p(\ell^{f_\ell}-1)\ge3\)，其中 \(f_\ell=\operatorname{ord}_{\mathbb F_p^\times}(\ell)\)。选 \(\mathfrak Q_\ell\) 为 \(L_3/K\) 上方唯一满足 \(S\bmod\mathfrak q=\pm(\xi_3\bmod\mathfrak Q_\ell)^{\epsilon_D e/2}\) 的分支。上述共轭比较中的修正系数关于 \(t,p-t\) 反号，故其乘积在这些素上是 \(\mu_{2p}\) 的 \(p^3\) 次幂。去掉负号后，分支可按 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 共轭延拓。以下称此为由 \(S\) 指定的分支。

## 2. 同一个有理字符在中央的读值

取 \(U=m/v\)，以 \(w_\ell=v_\ell(U)\) 记带符号的重数。用 \(\ell\mid m v\) 上由 \(S\) 指定的分支构造权重零范数列 \(Y_j\)，\(Y_1=U\)。所有这些素在 \(L_3/K\) 分裂，所以可把 \(w_\ell\) 放在所选一次素上，范数逐层保留重数。只需 \(A_{L_j,0}=0\) 与权重零单位范数满射。将上一稿的 \(\Theta_3\) 施于 \(Y_3\)，得底域权重一的三阶加法 Artin 字符 \(\Phi_U^S\)。它模 \(p\) 为 \(\chi_U\)，在 \(p\) 与 \(m v\) 支撑以外不分歧。[单权重的范数列及字符](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#2-用-t-锚定有理数的范数提升)

写 \(Q_\ell=\ell^{f_\ell}\)。若局部读值用所选 \(\xi_3\) 定坐标，则 (3) 给
\[
 [S]_{3,\mathfrak Q_\ell}
   =\kappa_\ell(Q_\ell-1)/p^3,\qquad
 \kappa_\ell=\begin{cases}-e/2&\ell\mid m,\\ e/2&\ell\mid v.\end{cases}
\]
上层根式 \(Y_3^{\Theta_3}\) 在所选素处赋值为 \(w_\ell\) 模 \(p^3\)。算术 Frobenius 约定下，局部互反的单位项为 \(-w_\ell[S]_{3,\mathfrak Q_\ell}\)。对 \(S\) 作整体互反，\(p\) 处为零，\(\mathfrak C\) 上的全部原标签贡献 \(e\,\Phi_U^S(\mathfrak C)\)。每个 \(\ell\mid m v\) 有 \(e/f_\ell\) 个底域素。因为 \(r_\ell\ge3\)，把 \(Q_\ell-1\) 换成 \(\log Q_\ell\) 后除以 \(p^3\) 仍准确到模 \(p^3\)。于是
\[
 \Phi_U^S(\mathfrak C)\equiv
 -\frac{\log((mv)^e)}{2p^3}\equiv-\frac{\log R}{p^3}\pmod{p^3}.
 \tag{4}
\]
最后一个同余使用 \((mv)^p=ab+cs+c^2\)，故
\(\log((mv)^e)\equiv(\log(a^e)+\log(b^e))/p\equiv2\log R\bmod p^7\)。
这些值在 \(I_c\) 上乘 \(p\)，保留原重数。该互反只在 \(m v\) 支撑使用 \(L_3\) 一次素，\(\mathfrak C\) 可含未在第三层分裂的素。[局部与整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 两侧之差减中央值

令
\[
 G=\frac{T_a}{T_b T_c}.
\]
在 \(\ell\mid m\)，三个 \(p\) 次幂 \(T_a^p,T_b^p,T_c^p\) 的剩余单位根指数分别为 \(e/2,e,-e/2\)。在 \(\ell\mid v\)，三个指数为 \(e,e/2,e/2\)。负号因 \(p\) 为奇数不影响加法读值。于是对每个 \(\ell\mid mv\)，存在 \(\rho_\ell\in\mathbb F_p\) 满足
\[
             G\bmod\mathfrak q=\pm\zeta_p^{\rho_\ell}.
\]
此指数与 \(\mathfrak q\mid\ell\) 的选择无关。权重一根在精度 \(p^3\) 的共轭修正项，在这些素上约化后只剩负号，故 \(G\) 的 \(p\) 部分随 \(\zeta_p\) 同权变化。改变 \(d_t\) 的模 \(p^5\) 整数代表也只添剩余负号。对原支撑定义
\[
     E(U)=
       \sum_{\ell\mid mv}\frac{w_\ell}{f_\ell}\,\rho_\ell
                               \frac{Q_\ell-1}{p^3}\quad\text{于 }\mathbb F_p .
 \tag{5}
\]
特别地，只有 \(r_\ell=3\) 且 \(p\nmid w_\ell\) 的素进入此和。

设 \(\Phi\) 是任意模 \(p^3\) 的底域权重一字符，模 \(p\) 为 \(\chi_U\)，并在 \(p\) 和 \(m v\) 支撑以外不分歧。对 \(G\) 作整体互反。在 \(p\) 处，\(G\) 是局部 \(p^2\) 次幂，而 \(\chi_U\) 在当地平凡，故局部项为零。在 \(\ell\mid mv\) 处，取当地阶 \(p^3\) 的 \(\xi_3\) 使 \(\xi_3^{p^2}=\zeta_p\)。有
\[
 \begin{aligned}
 \Phi(\operatorname{rec}_{\mathfrak q} G)
    &=p^2 \rho_\ell\,\chi_U(\operatorname{rec}_{\mathfrak q}\xi_3)\\
    &=-p^2 \rho_\ell\,w_\ell (Q_\ell-1)/p^3\pmod{p^3}.
 \end{aligned}
\]
第一行只用提升的模 \(p\) 约化，第二行是驯 Hilbert 符号。除子的其它贡献由 (2) 中三个根的赋值得到。每组标签乘上 \(d_t\omega(t)\equiv1\bmod p^3\)，整体除去 \(e\)，得到
\[
 \boxed{\ \Phi(J_a)-\Phi(J_b)-\Phi(I_c)\equiv p^2 E(U)\pmod{p^3}.\ }
 \tag{6}
\]
对由 \(S\) 指定的同一个字符，将 (4) 代入即可比较两侧第三位，
\[
        \Phi_U^S(J_a)-\Phi_U^S(J_b)
           \equiv -\frac{\log R}{p^2}+p^2 E(U)\pmod{p^3}.
 \tag{7}
\]
因此此规范下，两侧第三位相等的确切条件是 \(E(U)=\log R/p^4\bmod p\)。

## 4. 保持完整的二阶字符与只保持二阶值

若两条三阶字符具有同一个完整的模 \(p^2\) 字符，则其差为 \(p^2\psi\)，\(\psi\) 为模 \(p\) 的同权重字符。在 \(m v\) 的素上，\(T_a,T_b,T_c\) 的剩余 \(p\) 部分阶数为 \(p^2\)，且 \(r_\ell\ge3\)，所以三个剩余都是 \(p\) 次幂。逐一对 \(T_a,T_b,T_c\) 应用 \(\psi\) 的整体互反，在 \(p\) 处也为零。由此 \(\psi(J_a)=\psi(J_b)=\psi(I_c)=0\)。所以两侧和中央的三阶值由完整的二阶字符确定。

若只规定两侧此前算得的二阶值，分支仍可使它们的第三位各自变化。由 (1) 与 \(M_D^p=D+c\)，
\[
  \log(M_D^e)\equiv e p^3(c/p^4)/D\bmod p^4 .
\]
因此 \(m\) 与 \(v\) 各有一颗 \(r_\ell=3\) 且 \(p\nmid v_\ell(M_D)\) 的素。分别固定这样的 \(\ell_a,\ell_b\)。在这两颗素上改变第二层分支，并用任意相容的第三层延拓。把 \(\xi_3\) 的剩余坐标替换为其 \((1+p t_i)^{-1}\) 次幂可使加法剩余指数乘 \(1+p t_i\)。对两侧原数有 \([T_D]_3\equiv p\,\kappa_{D,i}(Q_\ell-1)/p^3\bmod p^2\)，其中
\[
 (\kappa_{D,i})=\begin{pmatrix}e/2&e\\ e&e/2\end{pmatrix},
\]
行依次为 \(T_a,T_b\)，列依次为 \(\ell_a,\ell_b\)。两颗素的较深一位改变量为
\[
 \frac1{p^2}
   \bigl(\Delta\Phi(J_a),\Delta\Phi(J_b),\Delta\Phi(I_c)\bigr)
       = e\left(\frac{x}{2}-y,\ x-\frac y2,\ -\frac{x+y}{2}\right)
                  \quad\text{于 }\mathbb F_p ,
 \tag{8}
\]
其中 \(x=t_a\,v_{\ell_a}(m)(Q_{\ell_a}-1)/(f_{\ell_a}p^3)\)，
\(y=t_b\,v_{\ell_b}(v)(Q_{\ell_b}-1)/(f_{\ell_b}p^3)\)。二者独立取遍 \(\mathbb F_p\)。前两项的行列式为 \(3e^2/4\ne0\bmod p\)。第三项恰为前两项之差，与 (6) 相符。此处变化的是完整的二阶字符，两侧的二阶读值保持原值。

## 5. 转移原 \(pD\) 修正的第三位

对单个有理整数 \(D=a,b\)，可在它的全部素因子上使用同一个 \(S\) 分支。重复 (4) 的互反得到
\[
        \Phi_D^S(\mathfrak C)\equiv
           \frac{\epsilon_D}{2}\frac{\log(D^e)}{p^3}\pmod{p^3},
        \qquad \Phi_D^S(I_c)=0\bmod p^3 .
 \tag{9}
\]
在 \(\ell\mid D\) 处，\(G_D=T_D/T_c^{2\epsilon_D}\) 的 \(p\) 次幂也约化为 \(\pm1\)。令 \(\rho_{D,\ell}\) 为 \(G_D\) 的剩余 \(p\) 部分相对于 \(\zeta_p\) 的指数，并置
\[
   E_D=\sum_{\ell\mid D}\frac{v_\ell(D)}{f_\ell}\,
                  \rho_{D,\ell}\frac{Q_\ell-1}{p^3}\quad\text{于 }\mathbb F_p .
\]
对 \(G_D\) 的互反给任意这一支撑上的 \(\chi_D\) 三阶提升
\[
          \Phi_D(J_D)-2\epsilon_D\Phi_D(I_c)
                            \equiv p^2 E_D\pmod{p^3}.
 \tag{10}
\]
由 (9)，\(\Phi_D^S(J_D)\equiv p^2E_D\)。上一稿则用 \(T_D\) 指定分支，给 \(\Phi_D^{T_D}(J_D)=0\)。由于 \(I_c=\mathfrak C^p\)，式 (10) 把同一个 \(E_D\) 精确读为 \(-2\epsilon_D\,\Phi_{D,2}^{T_D}(\mathfrak C)/p\bmod p\)，只用指定的二阶字符和除 \(p\) 后的中央重数。这里可除以 \(p\)，因为 \(D\equiv M_D^p\) 于 \(\mathfrak C\) 的各素。用 \(Y_3^S\) 构造上一稿的 \(B_{pD,3}\)，得
\[
       \sum_{\mathfrak Q\mid J_D}w[B_{pD,3}^{S}]_2
                 \equiv p\bigl(E_D-e(c/p^4)/D\bigr)\pmod{p^2}.
 \tag{11}
\]
这里沿用原 \(n\) 项的消去。改选 \(D\) 支撑上的低层分支不影响 \(J_D\) 上 \(n\) 的该加权和。[固定被积根与原修正公式](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#5-r-是整数-p-次幂时p-的第三位只剩上层修正)

中央还给出一个两侧共用的二阶值。在 \(\mathfrak C\) 的每个素上，\(D\equiv M_D^p\)，且原素在 \(L_2\) 分裂。设 \(B_{D,2}^S\) 为 \(\Phi_D^S\bmod p^2\) 的范数修正，根式为 \(D(B_{D,2}^S)^p\)。由 (9)，该字符在 \(\mathfrak C\) 上的二阶值为零。用重数 \(w_0=v_\ell R_0\) 读剩余根，得
\[
       \sum_{\mathfrak Q\mid\mathfrak C} w_0[B_{D,2}^S]_1
                                    =-\chi_{M_D}(\mathfrak C).
\]
对 \(M_D\mid F\) 取 (9) 同样的中央互反，符号是 \(\epsilon_F=-\epsilon_D\)。结合 \(\log(M_D^e)\equiv e p^3(c/p^4)/D\bmod p^4\)，得到
\[
       \sum_{\mathfrak Q\mid\mathfrak C} w_0[B_{D,2}^S]_1
                     =\frac{\epsilon_D e}{2}\frac{c/p^4}{D}
                       \quad\text{于 }\mathbb F_p .
 \tag{12}
\]
因为 \(a+b\equiv0\bmod p\)，两侧在这同一个中央根理想上的二阶修正相等，且均非零。

式 (10) 把原比较压到同一中央理想和实际单位根相位。对于 \(S\) 所固定的规范，尚需从整数费马方程独立约束 \(E_a,E_b\) 或式 (11) 的修正。式 (8) 表明比较时必须保存完整的低层字符。

## 6. 固定圆分单位在原重数及除 \(p\) 重数上的读值

取固定单位
\[
 \mathcal U=\prod_{t=2}^e\left(\frac{1-\zeta_p^{t-1}}{1-\zeta_p^t}\right)^{d_t},
 \qquad \varepsilon=\zeta_p^{-1/2}\mathcal U .
\]
在 \(\mathfrak C\) 的指定素上，前稿对主元 \(T_c\) 给出的逐素公式说明 \(\mathcal U^{1/p}\) 的剩余可以取 \(-bT_c/(vR)\)。代入 \(T_c=S^p,\ R=R_0^p,\ b\equiv v^p\)，其 \(p\) 次剩余符号就是 \(e\) 倍 \(v\) 的符号。换为 \(\varepsilon^{1/p}\) 时只多 \(\xi_2^{-1/2}\)，用 \(w_0=v_\ell R_0\) 加权的总值因 \(R_0\equiv1\bmod p^3\) 为零。用 (12) 前计算的 \(\chi_v(\mathfrak C)\) 得到
\[
   \boxed{\ \Psi_{\mathfrak C}(\varepsilon^{1/p})
                     =\frac e2\,\frac{c/p^4}{a}\ne0
                       \quad\text{于 }\mathbb F_p.\ }
 \tag{13}
\]
这里在每颗素上取任一剩余 \(p\) 次根，因 \(Q_\ell\equiv1\bmod p^2\) 而无 \(\mu_p\) 歧义。原 \(I_c\) 的同一个模 \(p\) 值因重数含 \(p\) 而消失。[固定圆分单位的逐素公式](SECOND_CASE_FIXED_CIRCULAR_CENTRAL_TEST.md#1-权重一主元及其圆分余单位)

同时可把以前的某些消失式再推进一层。对正则偶权重 \(2\le k\le p-3\)，即 \(p\nmid\operatorname{num}(B_k)\)，令 \(i=p-k\)。Herbrand 必要方向给 \(A_{K,i}=0\)。沿用旧稿的系数 \(d_{k,t},d_{i,t}\)，提升精度到模 \(p^5\)，保留系数和零与 \(d_{k,1}=d_{i,1}=1\)。记 \(V_k=\prod_t(1-\zeta_p^t)^{d_{k,t}}\)。可以对中央的 \(k,i\) 投影各开两次根，记所得为 \(S_{k,c},S_{i,c}\)。对偶权重 \(k\)，每次的处处不分歧 Kummer 障碍落在 \(A_{K,i}=0\)。对奇权重 \(i\ne1\)，根理想的类落在同一个 \(A_{K,i}=0\)，全局单位的该奇权重也为零。每一步都以 \(\lambda\) 处规范和系数精度保持原权重。对任何侧 \(D\)，原来的权重 \(i\) 根 \(T_{i,D}\) 同样存在。[互补权重开根与 Herbrand 定理的用法](SECOND_CASE_CUSPIDAL_RECIPROCITY_AND_DEPTH_THREE.md#2-互补权重的开根与互反)

在 \(J_D\) 的指定素上 \(S_{k,c}^{p^2}\equiv V_k^{-1}\)，所以 \(V_k\) 逐素可开两次剩余根。在 \(\mathfrak C\) 上 \(T_{i,D}^p\equiv1\)，当地 \(\mu_p\) 已是 \(p\) 次剩余。用 \((T_{i,D},S_{k,c})\) 的 \(p\) 次 Hilbert 互反，\(p\) 侧局部项为零，另一组侧支撑无赋值。同一有理素上的全部标签等值，因为 \(i+k\equiv1\bmod e\)。因此
\[
                     \Psi_{J_D}(V_k^{1/p^2})=0
                     \qquad (D=a,b).
 \tag{14}
\]
在侧支撑，\(\mu_{p^2}\) 也是 \(p\) 次剩余，故 (14) 与剩余根选择无关。

对旧稿的同侧圆分单位 \(Q_k\)，在 \(\mathfrak C\) 的指定素上，两次开根使 \(S_{k,c}/S_{i,c}\) 的 \(p^2\) 次幂约化为 \(\pm Q_k\)。因此 \(Q_k\) 在中央逐素可开两次剩余根。对 \((S_{i,c},S_{k,c})\) 应用同一互反，还给第二个根在这一指定选择下的加权零值。中央即使 \(r_\ell=2\) 也可这样读，根的选择使用上述全局商。另一方面，令 \(S_{3,c}\) 是中央权重三的两次开根，仍只用 \(A_{K,p-3}=0\)。配对 \(S_{3,c}\) 与旧稿的平方权重尖点函数 \(f\)，其 \(p\) 处为零，侧支撑上的 \(S_{3,c}\) 约化为 \(\mu_{2p^2}\) 中的 \(p\) 次剩余。中央的赋值分别是 \(w_0,pw_0\)，于是取单位 \(S_{3,c}^p/f\) 的局部符号。这个单位的 \(p\) 次幂约化为 \(\pm Q_{\rm quad}\)。故
\[
       \Psi_{\mathfrak C}(Q_k^{1/p})=0,\qquad
       \Psi_{\mathfrak C}(Q_{\rm quad}^{1/p})=0.
 \tag{15}
\]
式 (15) 的 \(Q_{\rm quad}\) 关系使用 Kurihara 的已知权重消失。中央的两类零值在旧稿的形式圆分坐标中均无 \(l=2\) 分量，\(\varepsilon\) 的该坐标是 \(3\)。用这些零值匹配 (13) 还须取得涉及中央权重二的关系。[平方尖点函数和形式坐标](SECOND_CASE_CUSPIDAL_RECIPROCITY_AND_DEPTH_THREE.md#5-实圆分单位的形式坐标) [Kurihara，推论 3.8](https://numdam.org/item/CM_1992__81_2_223_0.pdf#page=8)

## 7. 更深情形的同一中央关系

令 \(h=v_p(c)\ge4\)、\(j=h-1\)，假设 \(R=R_0^{p^{j-2}}\)。取 \(d_t\) 精确到模 \(p^{2j-1}\)，以 \(\mathfrak C^{p^{j-2}}=I_c\) 和 \(S^{p^{j-1}}=\prod_t\beta_t^{d_t}\) 重做第 1 节。\(T_c=S^{p^{j-2}}\)。每步开根分别使用同一个权重零坐标。由于 \(S\) 在 \(\ell\mid ab\) 的剩余 \(p\) 部分精确为 \(p^j\) 阶，\(r_\ell\ge j\)，仍可由 \(S\) 固定第 \(j\) 层分支。原整数比较给 \(R\equiv1\bmod p^{j+1}\) 与 \(\log(D^e)\equiv p\log R\bmod p^{ph-1}\)。取 \(U=m/v\) 作相同的整体互反，\(Q_\ell-1\) 和 \(\log Q_\ell\) 在模 \(p^{2j}\) 相同，故
\[
              \Phi_{U,j}^S(\mathfrak C)\equiv
                              -\frac{\log R}{p^j}\pmod{p^j}.
 \tag{16}
\]
这里 \(\log((mv)^e)-2\log R\) 深至 \(2h-1\)。同时 \(G=T_a/(T_bT_c)\) 的 \(\rho_\ell\) 仍按第 3 节定义，局部 \(\mu_p\) 值只依赖底层字符。任一同支撑的权重一提升都有
\[
   \Phi_{U,j}(J_a)-\Phi_{U,j}(J_b)-\Phi_{U,j}(I_c)
     \equiv p^{j-1}
          \sum_{\ell\mid mv}\frac{w_\ell}{f_\ell}\rho_\ell
                           \frac{Q_\ell-1}{p^j}\pmod{p^j}.
 \tag{17}
\]
在 \(p\) 处，\(G\) 是局部 \(p^{j-1}\) 次幂，底层字符又平凡，故没有损失。选择 \(S\) 的规范时，两侧之差等于右侧加 \(-\log R/p^2\)，因为 \(I_c=\mathfrak C^{p^{j-2}}\)。

对单个 \(D\) 的式 (10) 同样成立，将 \(p^2\) 换成 \(p^{j-1}\)，将 \(E_D\) 的分母 \(p^3\) 换成 \(p^j\)。由 \(T_D\) 指定的分支给 \(\Phi_{D,j}^{T_D}(J_D)=\log R/p=0\bmod p^j\)，所以相位和仍由同一个二阶接口读取，
\[
          E_D=-2\epsilon_D\,\frac{\Phi_{D,2}^{T_D}(\mathfrak C)}p
                            \quad\text{于 }\mathbb F_p .
 \tag{18}
\]
\(\log(M_D^e)\equiv e p^j(c/p^h)/D\bmod p^{j+1}\) 使每侧仍有 \(r_\ell=j\)、重数非 \(p\) 倍的原线性根素，式 (8) 的变动矩阵在这一层保留。固定单位式 (13) 的右侧换成 \(e(c/p^h)/(2a)\)，仍非零，因为 \(T_c/R=(S/R_0)^{p^{j-2}}\) 是全局 \(p\) 次幂。正则 \(k\) 的式 (14) 也可读 \(V_k^{1/p^{j-1}}\)，用的是 \(S_{k,c}\) 的 \(j-1\) 次开根。关于 \(B_{pD,3}\) 的式 (11) 保留深度四的条件。[任意整数幂深度的中央起点](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

## 8. 复算范围

[有限复算](verify_shared_ratio_third_phases.py)检查 32 个尖点剩余乘积、864 个有限域相位改动、364 个联合位变化、72 个中央有理对数加权和及 160 个固定单位投影。另在第四、第五层检查 864 个相位改动和 72 个中央对数和。样例的底域剩余次数为 \(1,2\)。这些检查复核局部相位与精度，互反及原整数支撑的推导见正文。
