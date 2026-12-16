# 从三组有效素恢复第四圆分位

设 \(p\ge5\) 且 \(v_p(c)\ge4\)。中央和两侧各有一条有理余因子比值的局部 \(p\) 次幂恒等式。把各余因子按原重数分出有效部分后，这三条恒等式都留下一个可计算的 \(p^2\) 次剩余条件。任意两组有效素全在第三圆分层分裂时，它们还确定三组非有效因子的首个有理对数位，并直接读出 \(v_p(c)=4\) 时所需的非零坐标。若中央有效素全分裂而一侧有浅素，可以由中央的伯努利关系确定该侧一个加权相位。

## 1. 原整数关系与三个局部 \(p^2\) 次幂

设 \(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(h=v_p(c)\ge4\)。记 \(K=\mathbb Q(\zeta_p)\)、\(e=p-1\)、\(\lambda_t=1-\zeta_p^t\)。沿用
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad
 -c=nR,\quad -b=mW_a,\quad -a=vW_b .
\]
记 \(P_a=W_a,\ P_b=W_b,\ P_c=R\)。原三组根理想为 \(\mathfrak A_a=J_a,\mathfrak A_b=J_b,\mathfrak A_c=I_c\)，分别满足
\[
 J_D^p=(D+\zeta_p c),\qquad
 I_c^p=((a+\zeta_p b)/\lambda_1),\qquad N\mathfrak A_X=P_X .
\]
只在原指定素 \(\mathfrak q_{X,\ell}\) 取 \(w_{X,\ell}=v_\ell(P_X)\)。令 \(E_X\) 为所有 \(p\nmid w_{X,\ell}\) 的素按原重数的乘积，\(\mathfrak Q_X\) 为相应有效理想，写
\[
        P_X=E_X Z_X^p,\qquad
        \mathfrak A_X=\mathfrak Q_X\mathfrak C_X^p,\qquad
        Z_X=N\mathfrak C_X .
\]
三组原支撑互素且 \(\ell\equiv1\bmod p^2\)，各 \(P_X\equiv1\bmod p^3\)。故 \(Z_X\equiv1\bmod p^2\) 与 \(E_X\equiv1\bmod p^3\)。记
\[
  t_X=\log Z_X/p^2,\qquad L_X=\log E_X/p^3,\qquad
  r_X=\log P_X/p^3=L_X+t_X\quad\bmod p .
\]
用 \(g=(c/p^4)/a\bmod p\)，原中央商 \(R^p=(a^p+b^p)/(p(a+b))\) 及侧余因子比的精确整数式给出
\[
                r_a=r_c-g,\qquad r_b=r_c+g .                     \tag{1}
\]
这里 \(b\equiv-a\bmod p\)，且 \(g\ne0\) 恰当 \(h=4\)。计算 \(L_X\) 可直接用 \((E_X-1)/p^3\) 读取，不要求每颗有效素单独满足该深度。[第四位的整数商推导](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#2-原整数余因子的第四位)

在中央指定素处，\(c=0,\ m^p=a,\ v^p=b,\ (-m/v)^p=\zeta_p\) 都按剩余域理解。故
\[
        (W_a/W_b)^p\equiv\bigl((v/m)^{p+1}\bigr)^p=\zeta_p^{-1}.
\]
侧组 \(D\) 中，令 \(F\) 为另一侧，令 \(M_a=m,M_b=v\)。在 \(J_D\) 的指定素上，\(D=-\zeta_p c\)、\(F=0\)、\(M_F^p=c\)。因此 \(W_F/R\equiv-\zeta_p n/M_F\)，且 \((-n/M_F)^p\equiv p\zeta_p\)。对任一原支撑素得
\[
 \begin{array}{ll}
  U_c=\zeta_p^{-1}(E_b/E_a)^p=(Z_a/Z_b)^{p^2}
       &\text{于 }\mathfrak q_{c,\ell},\\
  U_D=p\zeta_p(E_c/E_F)^p=(Z_F/Z_c)^{p^2}
       &\text{于 }\mathfrak q_{D,\ell},\quad D=a,b .
 \end{array}                                                      \tag{2}
\]
左边只含有效整数及原 \(\zeta_p\) 标签。即使原素只满足 \(\ell\equiv1\bmod p^2\)，也可检验 \(U_X^{(\ell-1)/p^2}=1\)。若 \(U_X=z^{p^2}\) 且 \(\ell\equiv1\bmod p^3\)，定义
\[
       \delta_{\mathfrak q}(U_X)=
          \log_{\zeta_p\bmod\mathfrak q}
                     \left(U_X^{(\ell-1)/p^3}\right)\in\mathbb F_p .
\]
这个值等于 \([z]_{1,\mathfrak q}\)，即普通加法 \(p\) 次剩余符号。计算不用选择三阶单位根。若 \(v_p(\ell-1)=2\)，两个 \(p^2\) 次根之比可遍历 \(\mu_{p^2}\)，其普通符号遍历 \(\mathbb F_p\)。因此单凭 (2) 的左边在这颗素上无法确定同一个第三位。

## 2. 两组足够确定三个有理对数位

对任一实际理想上的单位 \(f\)，记 \(\Psi_{\mathfrak B}(f)\) 为按其原指定素和重数求和的普通符号。令
\[
   C_c=\Psi_{\mathfrak Q_c}(Z_a/Z_b),\qquad
   C_D=\Psi_{\mathfrak Q_D}(Z_F/Z_c) \quad(D=a,b).
\]
若组 \(X\) 的有效素均为 \(1\bmod p^3\)，则 \(C_X=\sum_{\ell\mid E_X}w_{X,\ell}\delta_{\mathfrak q_{X,\ell}}(U_X)\) 由 (2) 直接计算。空有效组的值是零。

用权重一主元 \(T_X\) 证明这些数与 \(t_X\) 的关系。\(T_X^p=B_X^{e e_1}\)，其中 \(B_D=D+\zeta_p c\)、\(B_c=(a+\zeta_p b)/\lambda_1\)，\(e_1\) 为 Teichmüller 幂等元。这个开根只用底域权重零的 \(p\) 类群消失和 \(p\) 上深度。对异组有理数 \(Z_Y\) 与 \(T_X\) 用 Hilbert 互反。\(p\) 局部项为零，因为 \(Z_Y\equiv1\bmod p^2\)。在 \(\mathfrak A_X\) 上，\(T_X\) 的共轭赋值和 \(Z_Y\) 的普通符号合并得 \(e\Psi_{\mathfrak A_X}(Z_Y)\)。在 \(Z_Y\) 的支撑上，\(T_X\) 的权重一使每颗共轭素的 \([T_X]_1\) 相同，其反号贡献为 \(-e\sum_{\ell\mid Z_Y}v_\ell(Z_Y)[T_X]_{1,\mathfrak q_{Y,\ell}}\)。两部分相消，且 \(\Psi_{\mathfrak A_X}\) 在模 \(p\) 等于 \(\Psi_{\mathfrak Q_X}\)。

在另一个侧组上，\(T_D^p\equiv\zeta_p^e\)。在中央支撑上 \(T_D^p\equiv1\)。中央 \(T_c^p\) 在 \(J_a,J_b\) 的支撑上分别是 \(\zeta_p^{-e/2},\zeta_p^{e/2}\)。这由 \(a\) 或 \(b\) 消失及 \(\lambda_1/\bar\lambda_1=-\zeta_p\) 求得。因 \([T_X]_1\) 是上述单位根指数乘 \((\ell-1)/p^2\)，得到
\[
 \begin{array}{c|ccc}
      & Z_a & Z_b & Z_c\\ \hline
 \Psi_{\mathfrak Q_a} & - & e\,t_b & 0\\
 \Psi_{\mathfrak Q_b} & e\,t_a & - & 0\\
 \Psi_{\mathfrak Q_c} & -e\,t_a/2 & e\,t_b/2 & -
 \end{array}
\]
这里 \(\kappa_a=-e/2,\ \kappa_b=e/2\) 是中央在两侧的尖点系数。于是
\[
  \boxed{\quad C_a=e\,t_b,\qquad C_b=e\,t_a,\qquad
               2C_c+C_a+C_b=0\quad\bmod p .\quad}                \tag{3}
\]
这一步只用底域普通互反，保留原 \(\mathfrak C_Y\) 中的重数 \(v_\ell(Z_Y)\)。[原权重一主元及尖点剩余](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#3-三个实际理想在共同驯部分的坐标) [Hilbert 符号与整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

任意两组有效素全深时，可从 (3) 得到 \(C_a,C_b\)，并由 (1) 求第三个 \(t_X\)。明确地，
\[
 \begin{aligned}
 t_a&=C_b/e,\qquad t_b=C_a/e,\\
 t_c&=\tfrac12\bigl(L_a+L_b+(C_a+C_b)/e\bigr)-L_c,\\
 \boxed{\qquad
       g=\tfrac12\bigl(L_b-L_a+(C_a-C_b)/e\bigr)\quad\bmod p .
       \qquad}                                                    \tag{4}
 \end{aligned}
\]
若三组都全深，(3) 的最后一式是独立于 (2) 的联合检验。若只有两组全深，(3) 确定第三组的全部加权和，扣除其中深素就得到未知浅素的加权和。深度四要求 (4) 最后一行非零。因此例如 \(E_a\equiv E_b\bmod p^4\)，且两侧有效素上 \(U_D\) 均为 \(p^3\) 次剩余时，深度四分支已被排除。这项排除允许非有效因子含任意浅素。每组只有一个有效素的情况自动满足全深假设，因为 \(P_X\equiv1\bmod p^3\) 且 \(p\nmid w_{X,\ell}\)。

每个 \(t_X\) 恰是 \(\sum_{\ell\mid Z_X}v_\ell(Z_X)(\ell-1)/p^2\bmod p\)。因此算得 \(t_X\ne0\) 时，原组必须有一颗同时满足 \(v_p(w_{X,\ell})=1\) 和 \(v_p(\ell-1)=2\) 的非有效素。若从实际支撑已知 \(t_c=0\)，任一侧全深便足以恢复两侧的 \(t_a,t_b\)，因为 (1) 另给 \(t_a+t_b=2L_c-L_a-L_b\)。若三组的全部非有效素都不具备上述两项赋值，则 \(t_a=t_b=t_c=0\) 并且三个 \(C_X\) 分别为零。每组只有一颗有效素时，三个 \(U_X\) 此时还须分别为当地 \(p^3\) 次剩余。

在深有效素处还可把 (3) 写成原底域标签的线性条件。固定参考 \(\zeta_\ell^0\)，令实际标签为 \((\zeta_\ell^0)^{s_{X,\ell}}\)，\(s_{X,\ell}\in\mathbb F_p^\times\)。写 \(U_X=\zeta_p^{\epsilon_X}V_X\)，其中 \(V_X\) 为有理数且 \(\epsilon_a=\epsilon_b=1,\ \epsilon_c=-1\)。每个 \(V_X\) 都可单独检验 \(p^2\) 次剩余性，因为 \(\mu_p\) 在深素上是 \(p^2\) 次剩余。若该组全深，
\[
 C_X=\epsilon_X L_X+
      \sum_{\ell\mid E_X} w_{X,\ell}s_{X,\ell}^{-1}
                    \delta_{\zeta_\ell^0}(V_X)\quad\bmod p .       \tag{4a}
\]
这是对 \(U_X^{(\ell-1)/p^3}\) 直接换底得到的公式。当三组均全深，(3) 对所有 \(s_{X,\ell}^{-1}\) 给出一个仿射线性等式，(4) 在 \(h=4\) 另给一个仿射线性非零条件。原重数仍需同时通过前稿的互补 Gauss 条件。

## 3. 计算中央非有效块的二阶修正

先假定中央全部有效素均满足 \(\ell\equiv1\bmod p^3\)。记 \(\mathcal I=\{2\le i\le p-3:i\text{ 偶且 } B_i\not\equiv0\bmod p\}\) 为正则偶指标。按先前规范取 \(T_k^p=((a+\zeta_pb)/\lambda_1)^{e e_k}\)，以及
\[
       T_k=A_k S_k^p,\qquad
       \operatorname{div}A_k=e e_k\mathfrak Q_c,\quad
       \operatorname{div}S_k=e e_k\mathfrak C_c ,
       \qquad k\in\{1\}\cup\mathcal I\cup(p-\mathcal I).
\]
\(A_1\) 是有效权重一 Gauss 因子的乘积乘可能的 \(\mu_p\) 修正，且在 \(p\) 处可开根。每个奇 \(j=p-i\) 的 \(A_j\) 是有效规范 Gauss 因子的乘积，偶 \(A_i\) 在 \(p\) 局部归一至一。记 \(U_j^{(c)}=\prod_{t=2}^{e}(\lambda_{t-1}/\lambda_t)^{\omega(t)^{-j}}\)，以区别于 (2) 的 \(U_c\)。设
\[
  H=\Psi_{\mathfrak C_c}(E_c/A_1),\qquad
  L_{p-i}^{(c)}=\Psi_{\mathfrak C_c}(A_i/E_c).
\]
互补权重的普通互反给
\[
  H=\Psi_{\mathfrak Q_c}(S_1/Z_c),\qquad
  L_{p-i}^{(c)}=\Psi_{\mathfrak Q_c}(S_{p-i}/S_1).                \tag{5}
\]
例如用 \(S_{p-i}\) 及 \(A_i\) 互反，在 \(\mathfrak Q_c\) 贡献 \(-e\Psi_{\mathfrak Q_c}(S_{p-i})\)，在 \(\mathfrak C_c\) 贡献 \(e\Psi_{\mathfrak C_c}(A_i)\)。\(p\) 处消失是偶 \(A_i\) 的规范。端点用 \(S_1,E_c\) 及 \(Z_c,A_1\) 两对，\(p\) 处亦消失。这是原单有效素读取对全部有效重数的直接扩展。[互补分量规范及奇权重的 Jacobi 计算](SECOND_CASE_EFFECTIVE_CROSS_GAUSS_RECIPROCITY.md) [单有效中央素的两项端点](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#4-用互补权重读取非有效中央块)

在每颗有效中央指定素，\(A_j/E_c\) 是单位，且 \((T_j/R)^p\equiv-b^{-e}U_j^{(c)}\)。定义两个只涉及有效数据的底域单位
\[
 H_*=-U_1^{(c)}(E_b^{\,e}E_c/A_1)^p,\qquad
 V_j^*=(U_j^{(c)}/U_1^{(c)})(A_1/A_j)^p .
\]
由 \(vE_b=-m^p/Z_b^p\) 在原中央素成立，直接得到
\[
        H_*=\bigl((S_1/Z_c)(m/Z_b)^e\bigr)^{p^2},\qquad
        V_j^*=(S_j/S_1)^{p^2}                                    \tag{6}
\]
于各指定剩余域。这里使用实际侧等式 \(W_b=-a/v\) 和 \(a\equiv m^p\)，直接合并原 \(m,v\) 的二阶贡献。令 \(H^{\rm eff}=\sum_{\ell\mid E_c}w_{c,\ell}\delta_{\mathfrak q_{c,\ell}}(H_*)\)。原普通 Artin 值给 \(\Psi_{\mathfrak Q_c}(m)=\Psi_{\mathfrak Q_c}(v)=0\)，因为 \(\log(m^e),\log(v^e)\in p^3\mathbb Z_p\)。由 (3)、(5)–(6) 得
\[
     H=H^{\rm eff}+e\kappa_b t_b,\qquad
     L_j^{(c)}=\sum_{\ell\mid E_c}w_{c,\ell}\delta_{\mathfrak q_{c,\ell}}(V_j^*).
                                                                    \tag{7}
\]
可以逐素对 (6) 先合并再除以 \(p^2\)，所以无需知道实际 \(\xi_2=-m/v\) 的附加相位，即使各素的 \([m]_1\) 并不逐素为零也成立。[普通 Artin 值与原深度](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位)

令 \(\varepsilon_i=\zeta_p^{-1/2}U_i^{(c)}\)、\(Q_i^{(c)}=\varepsilon_i/\varepsilon_1\)。旧伯努利恒等式给 \(\varepsilon_1=D_0^p\prod_{i\in\mathcal I}(Q_i^{(c)})^{b_i}\)，其中 \(b_i\equiv B_i\bmod p\)，\(\sum_i b_i\equiv-3/2\bmod p\)。以 \(T_i/T_1\) 和 \((-1)^{1+e/2}(T_1/R)(mv)^{e/2}\) 比较这条恒等式的 \(p\) 次根。根的 \(\mu_p\) 歧义是普通剩余，在每颗非有效原素上消失。使用 (5) 及 \(\sum_i b_i\) 得
\[
 \boxed{\quad \frac e2 \Psi_{\mathfrak C_c}(mv)
    =-\frac12\bigl(H^{\rm eff}+e\kappa_b t_b\bigr)
       +\sum_{i\in\mathcal I} b_i L_{p-i}^{(c)}
       -\frac{F_{D_0,2}(\mathfrak Q_c)}{p}\quad\bmod p .\quad}       \tag{8}
\]
最后一项由固定圆分范数列的 \(F_{D_0,2}(I_c)=0\) 得到。实单位 \(D_0\) 固定后它由有效中央素计算。式 (8) 只含所需的正则类群分量和实际有效重数。中央和任一侧全深时，(3) 能算出 \(t_b\)，故 (8) 直接确定左边。原二阶非零读值 \(\Phi_{mv,2}(I_c)\equiv p g\bmod p^2\) 则给出
\[
           \Phi_{mv,2}(\mathfrak Q_c)/p
                         =g-\Psi_{\mathfrak C_c}(mv)\quad\bmod p .  \tag{9}
\]
这消去了先前对实际 \(mv\) 最后一个二阶值的依赖。[伯努利根比较与固定圆分修正](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#5-两侧乘积在非有效中央块上的读值)

若两侧均全深，即使中央有浅有效素，也可改从旧有效侧转移公式直接求 (9)。用 \(\Phi_{ab,2}(I_c)=0\) 及 \(ab=mvW_aW_b\)，把有理符号移至侧组，再以 \(t_a,t_b\) 代入，得到
\[
  \frac{\Phi_{mv,2}(\mathfrak Q_c)}p
       =-\frac1p\sum_{D=a,b}\sum_{\ell\mid E_D}
                        w_{D,\ell}[A_1]_{2,\mathfrak q_{D,\ell}}
        -\frac{C_a-C_b}{2}\quad\bmod p .                            \tag{10}
\]
在深侧素上 \([A_1]_1=0\)，故分子可除以 \(p\) 且不用原 \(\xi_2\) 的附加相位。于是任两组全深的分支均可读取 (9) 或 (10)。[原有理字符的加权转移](SECOND_CASE_EFFECTIVE_SIDE_GAUSS_TRANSFER.md#2-只保留侧有效重数)

## 4. 剩余的一组浅素相位

给定两组全深，从 (3) 可读到剩下一组的 \(C_X\)。在该组的每个浅素上取参照 \(\xi_2^p=\zeta_p\)，置 \(k_\ell=(\ell-1)/p^2\bmod p\)。若浅组是中央，原分支写为 \(-m/v=\xi_2^{1+p s_\ell}\)，用确定式
\[
       d^{\,0}_{c,\ell}
          =[\xi_2^{-(p+1)}E_b/E_a]_{2,\mathfrak q_{c,\ell}}/p .
\]
若浅组是侧 \(D\)，任取 \(x_0^p=p\zeta_p\)，将 \(-n/M_F\) 的实际分支写为 \(x_0\zeta_p^{u_\ell}\)，用
\[
       d^{\,0}_{D,\ell}
         =[\zeta_p x_0 E_c/E_F]_{2,\mathfrak q_{D,\ell}}/p .
\]
两处待取二阶符号的元素取 \(p\) 次幂恰为 (2) 的左边，故由 (2) 及 \(\mu_p\) 为 \(p\) 次剩余可知分子被 \(p\) 整除。由实际比值可知，浅素的普通符号分别为 \(d^{\,0}_{c,\ell}-k_\ell s_\ell\) 与 \(d^{\,0}_{D,\ell}+k_\ell u_\ell\)。记 \(C_X^0\) 为深素的原 \(\delta\) 加权和加上浅素的 \(d^{\,0}\) 加权和，即得
\[
   \sum_{\ell\mid E_c,\ v_p(\ell-1)=2}w_{c,\ell} k_\ell s_\ell
           = C_c^0-C_c,\qquad
   \sum_{\ell\mid E_D,\ v_p(\ell-1)=2}w_{D,\ell} k_\ell u_\ell
           = C_D-C_D^0                                                     \tag{10a}
\]
于相应唯一的浅组。这些是 \(-m/v\) 或 \(-n/M_F\) 在原素上的实际相位。每个组的浅素上 \(\sum w_{X,\ell}k_\ell=0\)，由 \(E_X\equiv1\bmod p^3\) 得出。恰有两颗浅有效素时，(10a) 确定它们相对所选参照的相位差。

当中央与一个侧组全深，还可以求剩余侧素上由中央主元 \(T_c\) 确定的相位。对每个有效侧素任选参照 \(\xi_{2,\ell}^p=\zeta_p\)，取整数 \(k_\ell=(\ell-1)/p^2\)，定义
\[
     C_{\rm ref}
        =\sum_{D=a,b}\sum_{\ell\mid E_D}
           w_{D,\ell}
              \frac{[A_1]^{\rm ref}_{2,\mathfrak q_{D,\ell}}
                                          -\kappa_D k_\ell}{p}.
\]
分子被 \(p\) 整除，因为 \(A_1\) 与 \(T_c\) 的普通符号相同。若实际由 \(T_c\) 确定的分支是 \(\xi_{2,\ell}^{\,1+p s_\ell}\)，二阶指数相对参照变为 \((1-p s_\ell)[A_1]^{\rm ref}_2\bmod p^2\)。因此旧二阶侧转移和 (8) 联合给
\[
   \boxed{\quad
    \sum_{D=a,b}\sum_{\substack{\ell\mid E_D\\v_p(\ell-1)=2}}
          w_{D,\ell}\kappa_D k_\ell s_\ell
             = C_{\rm ref}-\Psi_{\mathfrak C_c}(mv)\quad\bmod p .
   \quad}                                                         \tag{11}
\]
右边全由原有效素、重数、底域标签和参照求出。计算 \(A_1\) 可忽略未知的公共 \(\mu_p\) 修正，因为它增加的量是每组 \(\sum_{\ell\mid E_D}w_{D,\ell}k_\ell\) 的固定倍数，该和为零模 \(p\)。这一消失也说明恰有两颗浅有效素时，(11) 确定两颗素相对参照的相位差。更一般地式 (11) 只确定加权和。[实际中央主元选支及原重数公式](SECOND_CASE_EFFECTIVE_SIDE_GAUSS_TRANSFER.md#2-只保留侧有效重数)

## 5. 权重一的侧第三位

令两组全深的是中央 \(c\) 和侧 \(F\)，另一侧记为 \(D\)。写 \(T_D=A_{D,1}S_{D,1}^p\)，其中有效权重一主元含需要的 \(\mu_p\) 修正。对 \(Y=c,F\) 定义
\[
       M_{D,Y}=\sum_{\ell\mid E_Y}w_{Y,\ell}
                       [A_{D,1}]_{2,\mathfrak q_{Y,\ell}} .
\]
在中央深素上 \([T_D]_2=0\)，在另一侧深素上 \([T_D]_2=e(\ell-1)/p^2\bmod p^2\)。故两组的 \([A_{D,1}]_1\) 都逐素为零，\(M_{D,Y}/p\) 可由有效 Gauss 读值计算。取 \(S_{D,1},E_Y\) 作普通互反。由 \(\Psi_{\mathfrak C_D}(E_Y)=\Psi_{\mathfrak C_D}(P_Y)\)，得到
\[
       \Psi_{\mathfrak C_D}(W_F/R)
                   =e L_F+(M_{D,c}-M_{D,F})/p .                   \tag{12}
\]
这里从每个目标素读 \(p[S_{D,1}]_1=[T_D]_2-[A_{D,1}]_2\)，再乘原目标重数。计算包容 \(D\) 的浅有效素，因为读取 \(M_{D,Y}\) 的目标是 \(c,F\)。

在所有原侧素上令 \(x=-n/M_F\)。因 \(x^p=p\zeta_p\)、\(W_F/R=\zeta_p x\)，二阶剩余给
\[
       [W_F/R]_1=[p]_2/p+(\ell-1)/p^2 .
\]
令 \(F_P\) 是底层为 \(p\) 的固定反共轭圆分塔字符，其第二层根式写为 \(pQ_p^p\)。原来在侧原素上 \(p\) 为普通剩余，故每颗素上 \(F_P(\mathfrak q)/p=[p]_2/p+[Q_p]_{1,\widetilde{\mathfrak q}}\bmod p\)。把这个式子限制到 \(\mathfrak C_D\) 时，可用 (12) 读取第一项，并扣去 \(t_D\)。设 \(\sigma_a=1,\ \sigma_b=-1\)。无挠塔的主理想公式给 \(F_P(J_D)/p^2=-e\sigma_D g\bmod p\)，且 \(F_P(\mathfrak Q_D)\in p^2\mathbb Z_p\)。因此有
\[
 \boxed{\quad
 \Psi_{\widetilde{\mathfrak C}_D}(Q_p)
       =-e\sigma_D g-\frac{F_P(\mathfrak Q_D)}{p^2}
                     -e L_F+\frac{M_{D,F}-M_{D,c}}p+t_D
                                                  \quad\bmod p .
 \quad}                                                           \tag{13}
\]
右边的 \(g,t_D\) 由 (3)–(4) 取得。\(F_P(\mathfrak Q_D)/p^2\) 保留三位 Artin 值，遇到原浅素要用底域半线性读法，不能以上层普通 Frobenius 代替。若 (13) 非零，则原 \(W_D\) 中必须有一颗重数恰含一个 \(p\) 且 \(Q_p\) 普通符号非零的素。这里的上方一次分支选取不改变该符号，因为 \(p\) 已是当地普通剩余。[侧第三位及半线性读法](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#第三圆分层的逐素读值) [第二层 \(Q_p\) 的原定义](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#5-公共-c-支撑上的另一二阶读值)

## 6. 复算及待证条件

程序核对 53 项深素读值及 53 项浅素歧义，48 组 (2)、(6) 的有限域替换，以及浅素 \(601\) 上的 25 组实际换相位计算。侧第三位的两项修正经 20 组浅、深有限域相位复算。三种删一组读法另经 3,072 组有理对数复算。现有的深度四检验也通过了 504 组 \(p\) 进模型及 18 组第三层读值。[本稿复算](verify_effective_norm_digits.py) [深度四复算](verify_second_case_depth_four_lift.py)

在 \(p=5\) 取候选有效素 \((\ell_a,\ell_b,\ell_c)=(3678751,50796751,5277751)\) 和重数 \((1,3,2)\)。以下三种原 \(\zeta_p\) 标签都通过三个 \(p^2\) 次剩余检查。相位以各素原根的 \((\ell-1)/p\) 次幂为参照。数值均在 \(\mathbb F_5\)。

| 三组相位 | \((C_a,C_b,C_c)\) | \(2C_c+C_a+C_b\) | \(g\) |
|---|---:|---:|---:|
| \((1,1,1)\) | \((4,2,0)\) | \(1\) | \(0\) |
| \((1,1,4)\) | \((4,2,2)\) | \(0\) | \(0\) |
| \((2,1,2)\) | \((2,2,3)\) | \(0\) | \(1\) |

首行被 (3) 排除。第二行通过 (3) 但与 \(h=4\) 的 \(g\ne0\) 冲突。第三行通过这两项检查，并由 (4) 给出 \(t_a=t_b=3,\ t_c=0\)。于是若第三行的有效数据来自深度四整数状态，两侧各自都必须有原重数恰被一层 \(5\) 整除的浅非有效素。这还排除了第三行中任一侧没有这种非有效素的配置。这里的复算仅涉及给定支撑及所列公式。

式 (4) 的有效读数可能非零，仍须证明保留下来的配置不能满足原两条全局整数幂等式。两组以上含浅有效素时，仍缺足够的相位方程。不规则权重的附加主化及一般第一、第二情形也仍待解决。
