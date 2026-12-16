# 圆分范数塔与侧根理想的精确二阶 Artin 值

把底域的二阶圆分字符提升为 \(\mathbb Z_p\)-值字符后，可以在主理想关系中先除以 \(p\) 再约化。这个步骤给出两侧根理想二阶值的精确公式。上层圆分修正项在每个侧根理想上均消失，最低深度 \(v_p(c)=3\) 的差来自底域字符的非零局部项。

## 1. 任意层的范数相容开根

令 \(p\ge5\)，\(K_j=\mathbb Q(\xi_j)\)，其中 \(\xi_j\) 的阶为 \(p^j\)、\(\xi_{j+1}^p=\xi_j\)。记 \(K=K_1,\ \zeta=\xi_1,\ \lambda=1-\zeta,\ e=p-1\)。令 \(\tau_j(\xi_j)=\xi_j^{1+p}\)，\(N_j=p^{j-1}\)。在模 \(p^j\) 群环中取
\[
       \Theta_j=\sum_{i=0}^{N_j-1}(1+p)^{-i}\tau_j^i,\qquad
       A_j=Y_j^{\Theta_j},
 \tag{1}
\]
其中 \(Y_j\in K_j^\times\) 是在 \(p\) 以外各处均为单位的范数相容列，\(N_{K_j/K_{j-1}}Y_j=Y_{j-1}\)。群环指数可任取整数代表，\(A_j\) 只取模 \(p^j\) 幂类。

因 \((1+p)^{N_j}\equiv1\bmod p^j\)，有 \(\tau_j\Theta_j=(1+p)\Theta_j\)。因此 \(K_j(A_j^{1/p^j})/K\) 正规且为 \(p\) 扩张，在 \(p\) 外不分歧。对 \(j\ge2\) 按 \(i\bmod p^{j-2}\) 分组，系数在同一组中模 \(p^{j-1}\) 相同。取组内范数得
\[
                     A_j\equiv A_{j-1}\pmod{K_j^{\times p^{j-1}}}.
 \tag{2}
\]
在 \(K_j\) 上将 \(A_j\) 的 Kummer 字符用 \(\xi_j\) 作坐标。对同一个 Galois 元，式 (2) 与 \(\xi_j^p=\xi_{j-1}\) 给出字符约化相容。

设 \(P/K\) 是最大的在 \(p\) 外不分歧的 pro-\(p\) 扩张，\(K_\infty=\bigcup_j K_j\)，\(B=\operatorname{Gal}(P/K_\infty)\)。限制到 \(B\) 后，有限层字符的逆极限给出 \(F_B:B\to\mathbb Z_p\)。它在 \(\operatorname{Gal}(K_\infty/K)\) 的共轭下不变，因为 (1) 对根式的指数与圆分作用指数相同，在 Kummer 配对中相消。任选 \(\operatorname{Gal}(P/K)\) 中提升 \(1+p\) 的元素 \(s\)。其闭生成群是无限循环 pro-\(p\) 群，且投到 \(\operatorname{Gal}(K_\infty/K)\simeq\mathbb Z_p\) 满射，故该投影为同构。于是把 \(F_B\) 在此闭生成群上补零，得到连续字符 \(F:\operatorname{Gal}(P/K)\to\mathbb Z_p\)。加上任意 \(\mathbb Z_p\) 倍的圆分字符仍是延拓。

取 \(Y_j=1-\xi_j\)，其范数相容由 \(\prod_{r=0}^{p-1}(1-\xi_j(\xi_j^{p^{j-1}})^r)=1-\xi_j^p\) 给出。在第二层记 \(\xi=\xi_2,\ Y=1-\xi,\ D_\tau=\sum_{i=0}^{p-1}i\tau_2^i,\ Q=Y^{-D_\tau}=Q_\zeta(\xi)\)。式 (1) 化为 \(A_2\equiv\lambda Q^p\bmod K_2^{\times p^2}\)。因此 \(F\bmod p^2\) 与旧稿的 \(\Phi_\lambda\) 在 \(B\) 上相同。它们的差通过 \(\operatorname{Gal}(K_\infty/K)\)，可用圆分 \(\mathbb Z_p\) 字符的一个倍数精确补偿。以下固定这个匹配，故 \(F\bmod p^2=\Phi_\lambda\)。范数相容圆分元的 Kummer 方法可与同类的 Soulé 构造对照。本页的限制、延拓及归一化由 (1)–(2) 证明。[Kodani–Morishita–Terashima，§7.3](https://ems.press/content/serial-article-files/41306) [旧稿的二阶坐标](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md#6-第二圆分层上的同一个值)

## 2. 有理理想上的共轭对照

记 \(\iota\) 为复共轭，\(\Phi_\zeta\) 为 \(K_3/K\) 的加法圆分字符，以 \(1+p\) 为生成元坐标。对 \(g\) 固定 \(K_2\)，\((\Phi_\lambda+\Phi_\lambda\circ\iota)(g)\) 是 \(A_2/\overline{A_2}\) 的 \(p^2\) 次 Kummer 字符，其中 \(\Phi_\lambda\circ\iota\) 表示在 \(\iota g\iota^{-1}\) 上取值。复共轭把 \(\xi\) 逆转，故使用这个商。由 \(Y/\overline Y=-\xi\)，
\[
       A_2/\overline{A_2}\equiv(-\xi)^{\Theta_2}
                              \equiv\xi^{p}=\zeta
                                  \pmod{K_2^{\times p^2}}.
 \tag{3}
\]
每个共轭项对 \(\xi\) 的指数恰为 \(1\bmod p^2\)，奇次幂吸收负号。用 \(\xi_3^{p^2}=\zeta\) 读值，固定 \(K_2\) 的 Frobenius 的圆分坐标 \(pk\) 正好给 \(\xi^{pk}\)，因为 \((1+p)^{pk}\equiv1+p^2k\bmod p^3\)。故 \(\Phi_\lambda+\Phi_\lambda\circ\iota-\Phi_\zeta\) 在固定 \(K_2\) 的子群上为零。

对有理 \(p\) 单位 \(M\in\mathbb Q_p^{\times p}\) 的主理想 \((M)\)，它的圆分 Frobenius 指数是 \(M^e\equiv1\bmod p^2\)，所以其 Artin 元固定 \(K_2\)。又 \((M)\) 在复共轭下不变，由 (3) 有
\[
     \frac{\Phi_\lambda((M))}{p}
          =\frac{1}{2p}\Phi_\zeta((M))
          =\frac e2\,\kappa_3(M) \pmod p,\qquad
     \kappa_3(M)=\frac{M^e-1}{e p^2}\bmod p.
 \tag{4}
\]
式中除法都在 \(p\mathbb Z/p^2\mathbb Z\) 中进行。理由是 \(2\) 可逆而 \(2\Phi_\lambda((M))=\Phi_\zeta((M))\) 在该理想成立。

## 3. 侧根理想及其指定上层值

设 \(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(h=v_p(c)\ge3\)。沿用 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\) 以及 \(D=a,b\)、\(M_a=m,\ M_b=v\)，另一侧记为 \(D'\)。取 \(J_D^p=(D+\zeta c)\)，范数 \(W_D=NJ_D\)，及 \(G_D=(D+\zeta c)/(D+c)\)。已有 \(m,v\in\mathbb Q_p^{\times p}\)、\(a,b\in\mathbb Q_p^{\times p^3}\)、\(\kappa_3(m)+\kappa_3(v)=0\)。[整数输入及更高同余](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

对远离 \(p\) 的理想按算术 Frobenius 读值。记 \(\operatorname{rec}_\lambda\) 为同一约定的局部互反映射。在 \(\mathbb Z_p\) 中，主理想关系 \(J_D^p=(M_D^pG_D)\) 及全局互反给出
\[
            F(J_D)=F((M_D))-\frac{F(\operatorname{rec}_\lambda G_D)}p .
 \tag{5}
\]
右侧的除法唯一，故保留了模 \(p^2\) 的第二位。局部记 \(v_\lambda(\lambda)=1\)。令 \(H_D=\exp(p^{-2}\log G_D)\)。它可定义且 \(H_D\in1+\lambda^p O_{K_\lambda}\)，因为 \(v_\lambda(G_D-1)=he+1\)。有 \(H_D^{p^2}=G_D\)，以及
\[
               H_D\equiv1+\lambda^p\frac{c/p^3}{D}
                                         \pmod{\lambda^{p+1}}.
 \tag{6}
\]
当 \(h>3\) 时系数模 \(p\) 为零。系数来自 \((G_D-1)/p^2=-\lambda c/(p^2(D+c))\)，再用 \(p/\lambda^e\equiv-1\bmod\lambda\)。

为核对符号，若 \(H\equiv 1+d\lambda^p\bmod\lambda^{p+1}\)，将其 \(p\) 次根写成 \(1+\lambda z\)。根式方程除以 \(\lambda^p\) 后约化为 \(z^p-z=d\)。算术 Frobenius 将 \(z\) 平移 \(d\)，对根的乘数为 \(1+\lambda d\bmod\lambda^2\)，相对 \(\zeta=1-\lambda\) 的 Kummer 坐标为 \(-d\)。交换 Hilbert 符号的两项，得 \(\chi_\lambda(\operatorname{rec}_\lambda H)=d\)，这里 \(\chi_\lambda\) 为 \(\lambda\) 的 \(p\) 次 Kummer 字符。这是 \(F\bmod p\)。由 (6) 和 \(M_D^p=D+c\)，所读系数恰为 \(\kappa_3(M_D)\)。将此及 (4) 代入 (5)，得到
\[
         \boxed{\frac{\Phi_\lambda(J_D)}p
            =\left(\frac e2-1\right)\kappa_3(M_D)
            =-\frac32\kappa_3(M_D)\quad\text{于 }\mathbb F_p.}
 \tag{7}
\]
[算术 Frobenius、局部与全局互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

在 \(J_D\) 的每颗素上，\(\ell\equiv1\bmod p^2\)，且 \((M_D/M_{D'})^p\equiv\lambda\)。记 \(\widetilde J_D\) 为 \(K_2\) 中按原重数任取一次分支得到的理想，\(\mathcal S_D=\Psi_{J_D}(M_D/M_{D'})\)，其中 \(\Psi\) 是加法 \(p\) 次剩余符号。由旧稿式 (13) 得 \(\mathcal S_D=(e/2)\bigl(\kappa_3(M_D)-2\kappa_3(M_{D'})\bigr)=-(3/2)\kappa_3(M_D)\)；其式 (16) 则给出 \(\mathcal S_D=\Phi_\lambda(J_D)/p-\Psi_{\widetilde J_D}(Q)\)。因此
\[
               \boxed{\Psi_{\widetilde J_a}(Q)=
                      \Psi_{\widetilde J_b}(Q)=0.}
 \tag{8}
\]
每个上层值分别为零。再由上一稿的范数互换与互反，将 (8) 下推为 \(\Psi_{J_D}(Q_\zeta(m/v))=0\) 对 \(D=a,b\) 分别成立，以及 \(\Psi_U(T)=0\)，其中 \(U=(m-\zeta v)_{p'}\)，\(T\) 为权重二实根。对 \(3\le h<p\) 且 \(a,b,c\) 都非有理 \(p\) 次幂的分支，侧特征 \(\Xi_D^\circ(\mathfrak J'_D)\) 也分别为零，因为其二阶读值中另一项 \(\Psi_{J_D}(D^{1/p})\) 已消去。[线性根的两个读值](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) [范数互换与指定主理想](FERMAT_CYCLIC_NORM_EXCHANGE.md#5-权重二根式与-a-b-的指定主理想) [侧半直积字符](SECOND_CASE_SIDE_RATIO_CLASS_MODULE.md)

## 4. 任意深度的反共轭分量

对任一 \(\mathbb Z_p\)-值字符 \(F_Y\)，记 \(F_Y^-=(F_Y-F_Y\circ\iota)/2\)。它在有理主理想上为零。若范数列 \(Y_j\) 全实，则各层的 \(A_j\) 全实，复共轭反转 \(\xi_j\)，故各层 Kummer 字符反共轭。因此 \(F_Y^-\bmod p^j\) 在固定 \(K_j\) 的子群上恰是式 (1) 的字符。两者在 \(B\) 上相等，差须通过圆分商，而该商上的字符共轭不变，所以反共轭的差为零。特别地，\(F_Y^-\bmod p\) 是 \(Y_1\) 的 Kummer 字符。下文对 \(Y_j=1-\xi_j\) 直接用已归一的 \(F\) 取反共轭部分，其模 \(p\) 值为 \(\chi_\lambda^-=(\chi_\lambda+\chi_{\bar\lambda})/2\)。

一般 \(h\ge3\) 时取 \(H_{D,h}=\exp(p^{-(h-1)}\log G_D)\)，深度恰为 \(p\)。式 (6) 的同一计算给出首系数 \((c/p^h)/D\)。对 \(p\) 处的任一根式 \(u\)，其 \(p\) 次 Kummer 字符在 \(\operatorname{rec}_\lambda(H_{D,h})\) 上读取 \(v_\lambda(u)\cdot(c/p^h)/D\)。这是交换 Hilbert 符号后，用 \(H_{D,h}\) 的不分歧开根及式 (6) 的 Frobenius 计算得到的。因为 \(\lambda\) 和 \(\bar\lambda\) 的赋值都是一，\(\chi_\lambda^-\) 在该元上仍给 \((c/p^h)/D\)。用主理想 (5) 得
\[
       F^-(J_D)\equiv- p^{h-2}\frac{c/p^h}{D}\pmod{p^{h-1}} .
 \tag{9}
\]
若 \(F_Y\) 由一列范数相容的实全局单位构成，取其反共轭延拓后有 \(F_Y(J_D)\in p^{h-1}\mathbb Z_p\)。此时 \(Y_1\) 为局部单位，故 \(F_Y(\operatorname{rec}_\lambda H_{D,h})\equiv0\bmod p\)，由 (5) 再多得一层。

对 \(I_c^p=(\beta)\)，\(\beta=(a+\zeta b)/(1-\zeta)\)，有
\[
        v_\lambda(\beta/a-1)=(ph-1)e-1,\qquad
        \beta/a\in K_\lambda^{\times p^{ph-2}} .
 \tag{10}
\]
因为 \(a+b\) 的有理深度是 \(ph-1\)，且除去 \(p^{ph-2}\) 后的对数深度 \(e-1\) 仍大于 \(1\)。所以每个在 \(p\) 外不分歧的反共轭 \(\mathbb Z_p\)-值字符在 \(I_c\) 上都属于 \(p^{ph-3}\mathbb Z_p\)。对原 \(F\)，\(F+F\circ\iota\) 在 \(B\) 上为零。这由每层 \(A_j/\bar A_j\equiv \xi_j^{N_j}=\zeta\bmod K_j^{\times p^j}\) 得到，因 \(\zeta\) 在 \(K_\infty\) 已有各阶根。故 \(F((a))\) 是相应圆分 \(\mathbb Z_p\) 值的倍数。由 \(a\in\mathbb Q_p^{\times p^3}\)，有 \(a^e\equiv1\bmod p^4\)，给 \(F((a))\in p^3\mathbb Z_p\)。用 (10) 在 \(\mathbb Z_p\) 中评价 \(pF(I_c)=F((\beta))\)，得
\[
                              \Phi_\lambda(I_c)=0 .
 \tag{11}
\]

## 5. 公共 \(c\) 支撑上的另一二阶读值

令 \(\Delta_j\) 为 \(\operatorname{Gal}(K_j/\mathbb Q)\) 中阶 \(e\) 的子群，并取实范数列 \(P_j=\prod_{\delta\in\Delta_j}\delta(1-\xi_j)\)。其底层 \(P_1=p\)。对应的 \(\mathbb Z_p\) 字符可取反共轭延拓 \(F_p\)，由 §4 有 \(F_p(I_c)\in p^{ph-3}\mathbb Z_p\)。记 \(Q_p=P_2^{-D_\tau}\) 和 \(\Phi_p=F_p\bmod p^2\)，于是
\[
               \Phi_p(I_c)=0,\qquad \Psi_{I_c}(p)=0 .
 \tag{12}
\]
第二式使用 \(\Phi_p\bmod p=\chi_p\)，其中 \(\chi_p\) 是 \(p\) 的 Kummer 字符。它还给出有理字符的 \(\chi_c(p)=0\)。确实对权重一开根的全局互反应用主元 \(p\)，在 \(p\) 处的贡献是 \(e\chi_c(p)\)，因为 \(\chi_c\) 在 \(p\) 不分歧而 \(v_\lambda(p)=e\)。在 \(R\) 支撑处的贡献是 \(-2\Psi_{I_c}(p)\)，与旧稿对有理单位的公式使用同样的赋值权重。其它位置为零。

在 \(I_c\) 上取 \(\widetilde I_c\) 为 \(K_2\) 中 \(\xi\equiv-m/v\) 的一次分支，保留原重数。原指定相位 \(\zeta\equiv-a/b\) 给出 \((n/v)^p\equiv p\lambda\)。把 \(\Phi_p+\Phi_\lambda\) 限制到 \(K_2\)，其二阶根式是 \(p\lambda(Q_pQ)^p\)。由 (11)–(12) 及逐素读幂，得到
\[
    \boxed{\Psi_{\widetilde I_c}(Q_p Q)
            =\Psi_{I_c}(v)-\Psi_{I_c}(n).}
 \tag{13}
\]
此处 \(n\) 与 \(R=NI_c\) 互素。设 \(n_0=n/p^h\)，有理权重一字符 \(\chi_c\) 给 \(\Psi_{I_c}(n_0)=(e/2)\chi_c((n_0))\)，且 \(p\) 部分由 (12) 消去。故 (13) 的右侧等于
\[
                       -\frac e2\bigl(\kappa_3(m)+\chi_c((n_0))\bigr).
\]
在 \(\ell\mid n_0\) 时，权重一开根的 \(p\) 次幂在当地约化为 \(1\)，根本身可约化为 \(\mu_p\) 的任意相位。若 \(\ell^e\equiv1\bmod p^2\)，该相位为 \(p\) 次剩余。从而在所有这类高支撑都满足该同余的分支，\(\chi_c((n_0))=0\)，式 (13) 左侧正好是公共 \(c\) 中心值的相反数。一般第二情形的经典 Furtwängler 条件适用于两个 \(p\) 单位坐标，须另行处理 \(p\) 所整除的坐标的高支撑。[原有理权重一字符](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#2-同一个字符的两种读值) [Gras–Quême，Remark 3](https://arxiv.org/pdf/1103.4692#page=17)

在 \(h=3\) 时，\(\kappa_3(m)\equiv(c/p^3)/a\ne0\)。式 (7)–(8) 精确决定了底域圆分比较，并消去两个侧余因子上的上层项和原 \(U\) 项。公共 \(c\) 根域中，指定非高理想上的中心值仍为 \((e/2)\kappa_3(m)\)。后续的权重一主元互反已消去式 (13) 的高余因子未知项，改用固定圆分单位的中心 Artin 值读取。一般第一情形及更深的第二情形仍未闭合。[固定圆分中心值](SECOND_CASE_FIXED_CIRCULAR_CENTRAL_TEST.md) [公共 \(c\) 根域上的值](SECOND_CASE_SIDE_COMPOSITUM_AND_C_ARTIN.md)

同一个 \(Q_p\) 在两侧有精确对照。用上面 \(\chi_p(\operatorname{rec}_\lambda H_{D,h})=e(c/p^h)/D\) 及反共轭性得 \(F_p(J_D)\equiv-e p^{h-2}(c/p^h)/D\bmod p^{h-1}\)，特别有 \(\Phi_p(J_D)/p=-e\kappa_3(M_D)\)。在侧余因子上 \(p\) 有剩余 \(p\) 次根，该根的带重数符号已知为零。所以二阶根式 \(p Q_p^p\) 的 Artin 读值给出
\[
                   \Psi_{\widetilde J_D}(Q_p)=-e\kappa_3(M_D) .
 \tag{14}
\]
式 (14) 在 \(h=3\) 时逐侧非零，而 (8) 给同一两组支撑上 \(Q\) 的零值。[有理 \(p^2\) 次提升中消去 \(p^{1/p}\) 的式 (10)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 6. 核验范围

对 \(p=5,7,11,13,17,19\) 的前四层复算 16,860 个群环系数。对每个 \(p\) 各取九个完全分裂素数，计算 8,478 个二阶 Kummer 值，核对共轭、分支不变性及有理范数公式。用 20 个实际主理想独立核对局部符号的负号，累计计算 37 个剩余域符号。另以 15,220 组本地输入核对深度及 \(c/p^h\) 的系数。有限复算检验上述公式，范数塔与主理想等式给出全称推导。
