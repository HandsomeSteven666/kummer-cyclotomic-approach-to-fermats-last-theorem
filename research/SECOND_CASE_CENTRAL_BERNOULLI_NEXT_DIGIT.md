# 中央伯努利单位在原重数上的下一位

在第二情形中，中央非高余因子 \(R\) 可以有重数非 \(p\) 倍的素因子。对原理想 \(I_c\) 构造的二阶有理字符给出 \(R\) 的第四圆分位。进一步，固定圆分单位的第三阶字符与实际中央一次根的二阶剩余指数之差，可在中央未分裂于第三圆分层的素上精确读取。深度四时对数中的 \(R\) 项相消，留下 \((c/p^4)/(2a)\) 与一个明确的范数修正和。

## 1. 原支撑与两项类群坐标

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(h=v_p(c)\ge3\)。沿用 \(K=\mathbb Q(\zeta_p)\)、\(e=p-1\)、\(\lambda_t=1-\zeta_p^t\)，以及
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad
 -c=nR,\quad \beta_t=(a+\zeta_p^t b)/\lambda_t,\quad
 (\beta_1)=I_c^p,\quad NI_c=R .
\]
对每个 \(\ell\mid R\)，在 \(K\) 中选 \(\zeta_p\equiv-a/b\) 的素 \(\mathfrak q_\ell\)，原重数 \(w_\ell=v_\ell(R)\)。有 \((-m/v)^p\equiv\zeta_p\)，所以 \(\ell\equiv1\bmod p^2\)。在 \(L_j=\mathbb Q(\xi_j)\)、\(\xi_{j+1}^p=\xi_j\)、\(\xi_1=\zeta_p\) 中，给 \(I_c\) 的第二层提升选 \(\xi_2\equiv-m/v\) 的一次分支 \(\mathfrak Q_\ell\)。记 \(\widetilde I_c=\prod_\ell\mathfrak Q_\ell^{w_\ell}\)。若 \(z\) 在指定素处为单位，\([z]_{j,\ell}\) 是其 \(p^j\) 次加法剩余指数，在 \(j=2\) 时用 \(\xi_2\bmod\mathfrak Q_\ell\) 定坐标。对下方有理数仍保留这个坐标。记 \(\Psi_{\widetilde I_c}\) 为模 \(p\) 约化后的加权和。[整数分解与指定相位](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md#1-整数分解与中央理想)

取 \(d_t\equiv\omega(t)^{-1}\bmod p^3\)、\(d_1=1,\ d_{p-t}=-d_t\)。令
\[
 T^p=\prod_t\beta_t^{d_t},\qquad T\equiv1\bmod\lambda_1^2,\qquad
 \varepsilon=\zeta_p^{-1/2}
                \prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{d_t}.
 \tag{1}
\]
权重一开根只用 \(A_{K,0}=0\)，且 \(T\) 的模 \(p^2\) 类仍为权重一。若 \(\ell\mid v\)（故 \(\ell\mid a\)），\(T^p\) 剩余为 \(\pm\zeta_p^{e/2}\)。若 \(\ell\mid m\)（故 \(\ell\mid b\)），为 \(\pm\zeta_p^{-e/2}\)。这些素在 \(L_2/K\) 也分裂。对每颗 \(\mathfrak q\mid\ell\mid mv\)，用 \(T\) 的剩余 \(p\) 部分指定唯一一次分支，使 \(T\equiv\pm\xi_2^{e/2}\) 或 \(\pm\xi_2^{-e/2}\)。该选择随 \(\Delta\) 共轭相容。[选支的精确共轭](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#2-用-t-锚定有理数的范数提升)

下面用到 \(A_{L_2,0}=A_{L_2,1}=0\)。底域权重零类群由全共轭范数消去。若底域权重一类群非零，Kummer 对偶会给一个处处不分歧的权重零根式。投影到权重零的模 \(p\) 类可取有理数代表，方法是取 \(K/\mathbb Q\) 范数并除以 \(e\)。各有限赋值均被 \(p\) 整除，所以这个有理数是有理 \(p\) 次幂，矛盾。对圆分层 \(L_2/K\)，唯一全分歧素给 \(A_{L_2}/(\tau-1)A_{L_2}\simeq A_K\)，其中 \(\tau\xi_2=\xi_2^{1+p}\)。具体地，在 \(L_2\) 的 Hilbert \(p\) 类域中，商去 \(p\) 惯性群的正规闭包得到上述余不变量，正是 \(K\) 的 Hilbert \(p\) 类域。由于 \(\Delta\) 与 \(\tau\) 在 \(L_2\) 上交换，可逐权重使用这个同构。\(\tau-1\) 在模 \(p\) 类群上幂零，故底域消失的两项也在 \(L_2\) 消失。[单分歧素的类群传播](FIRST_CASE_RAMIFIED_LIFT_RECIPROCITY.md) [类域论](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 两种精确二阶范数

记 \(\mathcal V_j=L_j^\times\otimes\mathbb Z_p\)。对 \(X=m,v\) 用 (1) 指定的分支，在 \(\mathcal V_2\) 的权重零主化有理 \(X\) 的上层指定除子，原有理赋值全部放在所选一次素上。其范数等于 \(X\)，因为范数之比是 \(K\) 的权重零单位，此单位分量在张量后为零。对 \(T\) 则先取 \(T\) 的精确权重一投影，模 \(p^2\) 仍为 \(T\)。把该投影的除子放在上面由 \(-m/v\) 指定的分支及其 \(\Delta\) 共轭上。在权重一主化后，可用单位修正范数，因为权重一单位为 \(\mu_p\) 或 \(\mu_{p^2}\)，并且 \(\xi_2\) 的范数是 \(\zeta_p\)。记三个上层元素为 \(Y_m,Y_v,Y_T\)。这里的主化依靠第 1 节的两项消失。

令 \(D_\tau=\sum_{t=0}^{p-1}t\tau^t\)，\(B_X=Y_X^{-D_\tau}\bmod L_2^{\times p}\)。以 \(\Theta_2=\sum_t(1+p)^{-t}\tau^t\bmod p^2\) 作用，二阶根式为
\[
                  A_X=X B_X^p\bmod L_2^{\times p^2},
                              \qquad X\in\{m,v,T\}.
                  \tag{2}
\]
由于 \(\tau\Theta_2=(1+p)\Theta_2\bmod p^2\)，相对 Kummer 群居于底域 Galois 群的中心。对 \(m,v\)，该相对字符为权重一，圆分商权重零，故唯一延拓为底域权重一字符 \(\Phi_{X,2}\)，其模 \(p\) 为 \(X\) 的普通 Kummer 字符。对 \(T\)，相对字符为权重零，也存在模 \(p^2\) 的延拓 \(\eta_{T,2}\)。确实，若 \(\tilde\tau\) 是圆分生成元的提升，只需解 \(p\eta_{T,2}(\tilde\tau)=\chi_{A_T}(\tilde\tau^p)\)。右边可被 \(p\) 整除，因为相对字符模 \(p\) 是 \(T\) 的已有底域 Kummer 字符。再对 \(\Delta\) 平均可取权重零延拓。不同延拓仅差经过圆分商的字符，在这里的分裂素上给同值。三种字符均在各自底数的支撑与 \(p\) 之外不分歧。[群环范数投影](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#2-用-t-锚定有理数的范数提升)

## 3. 消去中央余因子的第四位

对 \(\Phi_{m,2},\Phi_{v,2}\) 逐一用主元 \(T\) 的整体互反。\(T\) 在 \(p\) 是局部 \(p^2\) 次幂。对 \(\ell\mid X\)，取 \(Q_\ell=\ell^{f_\ell}\)（\(f_\ell\) 为底域剩余次数），在指定一次分支 \(T\) 的 \(p^2\) 次剩余指数是 \(\pm(e/2)(Q_\ell-1)/p^2\)。\(A_X\) 在相应分支的赋值是 \(v_\ell X\bmod p^2\)。驯符号给负号，再对全部 \(e/f_\ell\) 底域素求和。在 \(I_c\) 的各标签按权重合并，得到
\[
       \Phi_{m,2}(I_c)=-\frac{\log(m^e)}{2p^2},\qquad
       \Phi_{v,2}(I_c)= \frac{\log(v^e)}{2p^2}
                                  \quad\bmod p^2 .
       \tag{3}
\]
替换 \(Q_\ell-1\) 为 \(\log Q_\ell\) 的误差在除去 \(p^2\) 后仍为 \(p^2\) 倍。由整数商和 \((mv)^p=ab+(a+b)c+c^2\) 得 \(\log((mv)^e)\equiv2\log R\bmod p^{2h-1}\)。对 \(m/v\) 用 (3) 模 \(p\)，左侧是 \(\log R/p^2\bmod p\)，因为 \(-m/v\equiv\xi_2\) 于 \(\widetilde I_c\)。右侧是其相反数。这也证明 \(R\equiv1\bmod p^3\)。

用 (2) 直接在 \(\widetilde I_c\) 上读 \(\Phi_{m,2}-\Phi_{v,2}\)。底数 \(m/v\) 的剩余指数为 \([\xi_2]_{2,\ell}=(\ell-1)/p^2\)。对应和为 \(\log R/p^2\bmod p^2\)。故
\[
                \Psi_{\widetilde I_c}(B_m/B_v)
                    \equiv-2\log R/p^3\pmod p .
                \tag{4}
\]
这一位只用原重数。若 \(m/v\) 是有理 \(p\) 次幂，可取 \(Y_m/Y_v\) 也是 \(p\) 次幂，因为 \(m,v\) 互素、上层分支固定且底域的权重零单位张量为零。于是 (4) 给 \(R\equiv1\bmod p^4\)。

对 \(\eta_{T,2}\) 用主元 \(R\) 的整体互反。\(R\) 在 \(p\) 处是局部 \(p^2\) 次幂，因为 \(R\equiv1\bmod p^3\)。在 \(I_c\) 的指定素，\(A_T\) 的赋值为 \(w_\ell\bmod p^2\)，而 \(B_T\) 是单位，因为 \(D_\tau\) 的恒等项为零。去掉同阶的 \(R\) 后，驯符号贡献为 \(w_\ell([T/R]_{2,\ell}+p[B_T]_{1,\ell})\)。\(\eta_{T,2}\) 的权重为零，对全共轭去掉公因子 \(e\)，得
\[
             \sum_{\ell\mid R} w_\ell [T/R]_{2,\ell}
                                 =-p\Psi_{\widetilde I_c}(B_T)
                                                     \pmod{p^2}.
             \tag{5}
\]

在 \(\mathfrak q_\ell\)，\((T/R)^p\equiv-b^{-e}\zeta_p^{1/2}\varepsilon\)。令 \(G=(-1)^{1+e/2}(T/R)(mv)^{e/2}\)，则 \(G^p\equiv\varepsilon\)，因为 \(a/b\equiv-\zeta_p\)，\(m^p\equiv a\)，\(v^p\equiv b\)。用 (2)、(3)、(5)，消去所有 \(\log R\) 线性项后获得
\[
 \begin{split}
 S_{\varepsilon,2}:=\sum_{\ell\mid R}w_\ell[G]_{2,\ell}
   &\equiv \frac{e}{4p^2}\log\left(\frac{v^e}{m^e}\right)
                     -p\Psi_{\widetilde I_c}\bigl(B_T(B_mB_v)^{e/2}\bigr)
                                                     \pmod{p^2}.
 \end{split}                                                     \tag{6}
\]
在深度四，\(\log(v^e/m^e)\equiv e(c/p)(1/b-1/a)\bmod p^4\)。因此 (6) 的算术项为 \(-p(c/p^4)/(2a)\bmod p^2\)，必非零。两个范数修正只用两个指定的类群权重。它们的加权值与所选主元的单位修正无关，因为 (3)、(5) 已固定相应的值。

同样，\(\Phi_{m,2}+\Phi_{v,2}\) 在 \(I_c\) 上的值是 \(p(c/p^4)/a\bmod p^2\)。这个二阶非零值适用于所有深度四候选，即使底数 \(mv\) 的模 \(p\) 字符在 \(I_c\) 上的总值为零。

## 4. 第三圆分层上的底域读值

取固定实圆分单位的范数列 \(\varepsilon_j\)，把 (1) 写为实单位比值后将 \(\zeta_p\) 换成 \(\xi_j\)，实相位指数取模 \(p^j\) 的半整数。设 \(F_{\varepsilon,j}\) 是对这列施以 \(\Theta_j\) 后的反共轭底域字符。各层通过范数相容。在第四层对 \((\beta_1)=I_c^p\) 用整体互反，\(\beta_1/a\) 是局部 \(p^4\) 次幂，反共轭字符也消去有理 \(a\)。于是 \(p F_{\varepsilon,4}(I_c)=0\bmod p^4\)，保留了除以 \(p\) 后的完整三位，
\[
                           F_{\varepsilon,3}(I_c)=0 .
                           \tag{7}
\]

在 \(L_3\) 写 \(u_i\equiv(1+p)^{-i}\bmod p^3\)，\(i\bmod p^2\)。对于 \(\ell\mid R\)，取 \(s_\ell\) 使 \((1+p)^{s_\ell}\equiv\ell\bmod p^3\)，令
\[
 E_\ell=\varepsilon_3^{\sum_i(\ell u_i-u_{i-s_\ell})\tau^i/p^3}.
 \tag{8}
\]
指数逐项是整数。若 \(A=\varepsilon_3^{\sum_i u_i\tau^i}\) 而 \(y^{p^3}=A\) 取实根，则圆分商的同共轭提升将 \(y\) 送到 \(y^\ell/E_\ell\)，因为两者是同一个实 \(p^3\) 次根。比较底域 Frobenius 对 \(y\) 的剩余作用得到
\[
            E_\ell\equiv \xi_3^{\,\ell F_{\varepsilon,3}(\mathfrak q_\ell)}
                         \quad\text{于选支上方素}.
\]
因 \(G^p\equiv\varepsilon\)，字符在 \(\mathfrak q_\ell\) 的值被 \(p\) 整除，所以 \(\ell F_{\varepsilon,3}\equiv F_{\varepsilon,3}\bmod p^3\)。式 (8) 适用 \(v_p(\ell-1)=2\) 的素，此时直接在高层取通常 Frobenius 会乘上剩余次数 \(p\)。[底域半线性读值](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#第三圆分层的逐素读值)

按原 \(\mathfrak Q_\ell\) 的 \(\xi_2\) 坐标定义
\[
 C_\varepsilon(\ell)=
        \log_{\xi_2\bmod\mathfrak Q_\ell}
                \left(E_\ell/G^{(\ell-1)/p^2}\right)\quad\bmod p^2 .
 \tag{9}
\]
这里是有限域中的单位根指数，式 (8) 保证括号中元素在 \(\mu_{p^2}\) 内。对任何相容的第三层上方素读得同值。它等于 \(F_{\varepsilon,3}(\mathfrak q_\ell)/p-[G]_{2,\ell}\)。若 \(\ell\equiv1\bmod p^3\)，式 (9) 直接等于固定范数修正 \(B_{\varepsilon,3}\) 的二阶剩余指数，其中 \(A=\varepsilon B_{\varepsilon,3}^p\)。结合 (6)–(7)，在 \(h=4\) 得
\[
 \boxed{\ \sum_{\ell\mid R}w_\ell C_\varepsilon(\ell)
      -p\Psi_{\widetilde I_c}\bigl(B_T(B_m B_v)^{e/2}\bigr)
                     \equiv p\,\frac{c/p^4}{2a}\pmod{p^2}.\ }
 \tag{10}
\]
故目标是在原重数上独立约束 (10) 左侧的一个整体修正差。式 (10) 包含未在 \(L_3\) 中分裂的中央素。

## 5. 伯努利组合在下一位的误差

对第 1 节的每个 \(\beta_t\) 仍可用正则偶投影及权重 \(1,p-2\) 投影开一次根 \(T_i\)，即使 \(R\) 的重数不全被 \(p\) 整除。按上一稿记 \(Q_i=\varepsilon_i/\varepsilon_{p-2}\)。则 \((T_i/T_{p-2})^p\equiv Q_i\) 于原中央指定素。取伯努利关系中的整数代表 \(b_1\equiv3/2\)、\(b_k\equiv B_k\bmod p\)，令
\[
 \varepsilon=D_0^p \prod_i Q_i^{b_i},\qquad
 \widehat G=D_0\prod_i(T_i/T_{p-2})^{b_i},\qquad D_0\in C .
\]
关系中可直接用实生成元的指数取 \(D_0\)。于是 \(\widehat G/G\equiv\zeta_p^{\rho_\ell}\) 于原指定素。令 \(B_{D_0,2}\) 为 \(D_0\) 的固定圆分范数列的二阶修正。该底域字符在 \(I_c\) 上为零，故 \(\sum w_\ell[D_0]_{2,\ell}=-p\Psi_{\widetilde I_c}(B_{D_0,2})\)。于是保持原重数的伯努利公式为
\[
 S_{\varepsilon,2}\equiv
      \sum_i b_i\sum_{\ell\mid R}w_\ell[T_i/T_{p-2}]_{2,\ell}
      -p\Psi_{\widetilde I_c}(B_{D_0,2})
      -p\sum_{\ell\mid R}w_\ell\rho_\ell\frac{\ell-1}{p^2}
                                                    \pmod{p^2}.
 \tag{11}
\]
最后一项只由 \(v_p(\ell-1)=2\) 且 \(p\nmid w_\ell\) 的实际素进入。此前模 \(C^p\) 的伯努利恒等式在下一位明确留下 \(D_0\) 的范数修正和这个相位和。更改 \(b_i\) 的整数代表时 \(D_0\) 同步修正，\(\widehat G\) 的逐素值不变，因为比值 \((T_i/T_{p-2})^p/Q_i\) 在该素恰为 1。[伯努利单位关系](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md#5-伯努利关系给出矛盾)

有一个足以消去 \(D_0\) 修正的局部化谱条件。对每个偶 \(2\le k\le p-5\)，假定 \(B_k,B_{p-k-1}\) 至少一个是 \(p\) 单位。若前者是，可用权重 \(i=k\) 的偶根；若后者是，可用权重 \(i=k+1\) 的奇根，因为 \(A_{k+1}=0\)，且它的单位分量为零。两种对应 \(Q_i\) 的第一非零偶矩都在 \(l=k+2\)。连同从 \(l=2\) 开始的 \(Q_1\)，这些行组成三角基。于是可再展开 \(D_0\bmod C^p\)，把额外的 \(Q_i\) 系数乘 \(p\) 合入 \(b_i\)，使共同修正成为 \(C^{p^2}\) 的元素。这个调整使 \(D_0\) 的式 (11) 贡献为零，并保持原 \(\widehat G\) 的逐素读值。中央若再无 \(v_p(\ell-1)=2,\ p\nmid w_\ell\) 的素，(11) 的相位校正也消失。此时仍须约束第一项中各 \(T_i/T_{p-2}\) 的二阶读值。

## 6. 侧余因子到达整数幂界时的浅素相位

设 \(h\ge4\)，某侧 \(D=a\) 或 \(b\) 的非高余因子 \(W_D\) 是整数 \(p^{h-3}\) 次幂。沿用上一稿第 6 节的侧理想 \(\mathfrak B\)、侧根 \(S_i\) 及侧圆分单位 \(U_1^+,Q_i^+,V_k\)。其中 \(S_i^{p^{h-2}}=\prod_t(D+\zeta_p^tc)^{d_{i,t}}\)。上一稿在使用中央浅素假设以前已得 \(\Psi_{\mathfrak B}(\xi_2)=0\) 和 \(\Psi_{\mathfrak B}(M_F)=2(c/p^h)/D\)。本节保留中央项。对 \(S_1\) 和有理底数 \(R\) 互反，得到
\[
       \Psi_{\mathfrak B}(R)=\Psi_{I_c}(S_1),\qquad
       \Psi_{\mathfrak B}(n)=-\Psi_{I_c}(S_1).
 \tag{12}
\]
这里 \(S_1\) 在 \(I_c\) 上是单位，\(R\) 的赋值恰为原重数。在 \(\mathfrak B\) 上 \(c\) 是 \(p\) 次剩余，故第二式由 \(nR=-c\) 得出。对于正则偶权重 \(k\)，把 \(S_{p-k}\) 和中央一次根 \(T_{k,c}\) 配对。在 \(\mathfrak B\) 上贡献为 \(-\Psi_{\mathfrak B}(V_k^{1/p})\)，在 \(I_c\) 上贡献为 \(-\Psi_{I_c}(S_{p-k})\)，均已除去全共轭给出的 \(e\)。两者之和为零。因此上一稿的侧伯努利关系给
\[
 \begin{split}
     \Psi_{\mathfrak B}((U_1^+)^{1/p})
          &=-\sum_{k\ {\rm regular\ even}}\frac{B_k}{e}
                                      \Psi_{I_c}(S_{p-k}),\\
     \Psi_{\mathfrak B}((U_1^+)^{1/p})
          &=-\Psi_{I_c}(S_1)-4(c/p^h)/D .
 \end{split}
\]
后一式用侧根的逐素公式和 (12)。等价地，在原中央理想上有精确非零值
\[
       \boxed{\ \Psi_{I_c}\left(S_1\prod_{k\ {\rm regular\ even}}
                                    S_{p-k}^{-B_k/e}\right)
                          =-4(c/p^h)/D\ne0\ .\ }
 \tag{13}
\]
指数在模 \(p\) 取值。式 (13) 将上一稿的必要条件进一步定量化。[侧余因子与伯努利关系](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md#6-侧余因子对中央素数的限制)

在深度四，设 \(\mathcal S=\{\ell\mid R:v_p(\ell-1)=2,\ p\nmid w_\ell\}\)。式 (13) 的组合在 \(\mathfrak q_\ell\) 的剩余属于 \(\mu_{p^2}\)，因为所有侧线性因子在这里约化为 \(D\)。只需在 \(\mathcal S\) 以 \(\xi_2=-m/v\) 读指数 \(\rho_\ell\bmod p\)。于是
\[
 \sum_{\mathcal S} w_\ell\,\frac{\ell-1}{p^2}=0,\qquad
 \sum_{\mathcal S} w_\ell\,\frac{\ell-1}{p^2}\rho_\ell=-4\,\frac{c/p^4}{D}
                                               \quad\text{于 }\mathbb F_p.
 \tag{14}
\]
第一式来自 \(R\equiv1\bmod p^3\)，第二式来自 (13)。故 \(\mathcal S\) 至少有两颗素，并且其中至少两颗的实际结合相位不同。若恰有两颗，另一颗的整数加权系数已由第一式确定到符号，第二式直接给两相位之差。这是在侧余因子达到整数幂界的分支中，对中央原重数更强的限制。

## 7. 复核与剩余缺口

[复核程序](verify_central_bernoulli_next_digit.py)检查 18 个第三层读值，其中 9 个底域素在第三层的相对剩余次数为 \(p\)。有限域中直接取上层 Frobenius 时，末位的两种底域指数给出同一个读值。还复核 138 个开根相位变化及 100 个深度四的有理对数计算。全称恒等式来自 (2)–(14) 的整体互反和半线性关系。

一般深度四仍需控制 (10) 的整体修正差，或展开 (11) 后建立新的全局关系。完整的第一、第二情形排除尚未取得。
