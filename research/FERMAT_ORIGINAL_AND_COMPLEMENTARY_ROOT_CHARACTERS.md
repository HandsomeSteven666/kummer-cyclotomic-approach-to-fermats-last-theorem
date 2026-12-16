# 原根理想和三个余因子的有理互反字符

第 6 节的非零符号还确定了有理 \(p\) 在侧字符塔中的元素范数性。式 (18) 的等系数提升经有理字符调整可令全共轭之和为零，从而算出其在次数 \(p^3\) 底域上产生的普通不分歧类群商。[有理 \(p\) 的范数判据](FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md) · [二阶提升的共轭模和整个射线商](FERMAT_UNRAMIFIED_ORBIT_OVER_TAME_LIFTS.md)

后续已在次数 \(p\) 的比值根域上构造循环字符，使 (14) 的非零值只需在 \(H_d\) 允许分歧就能读出。对于本稿 (18)–(20) 的提升障碍，固定第二圆分域中的范数原像还给出逐素重数公式。只用原素的原像，其权一局部系数精确落在 \(3p-2\) 位。[单余因子导子、外部分母及当地首项](FERMAT_UNRAMIFIED_GRID_AND_CYCLIC_TRANSFER_ON_ORIGINAL_SIDES.md)

设 \(p\ge11\) 是素数，\(a,b,c\) 为假想本原非零整数解，\(a^p+b^p+c^p=0\)。记 \(K=\mathbb Q(\xi),\ \xi=\zeta_p,\ \lambda=1-\xi,\ e=p-1\)。每个理想范数均为正数。算术 Frobenius 在剩余域取范数次幂。

第二情形已知两侧原根理想的权一塔读数和两个新范数的公因子界。本稿用生成余因子理想的**显式 \(p\) 次理想幂**计算另一族字符。这个计算可单独用在任一余因子上，无需另一侧为幂，也无需不规则指标的限制。第一情形则可对三边分别选原根理想或余因子，取得同一个全集的深度界。[此前的两侧分解与高层读数](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md) · [三个截线块的早先构造](SECOND_CASE_COMMON_SECANT_IDEAL_TRANSFER.md)

## 1. 从整理想抽取有理字符

对支撑在一次素、每个有理素只取一个标记的整理想 \(I\)，记
\[
 \Psi_I(x)=\sum_{\mathfrak q\mid I}v_{\mathfrak q}(I)[x]_{\mathfrak q},
 \qquad \xi^{[x]_{\mathfrak q}}=x^{(q-1)/p}\bmod\mathfrak q .
\]
输入为支撑上的单位。限于有理数时，它是模各支撑素之积的 Dirichlet 字符，以加法取值于 \(\mathbb F_p\)。其导子恰含重数非 \(p\) 倍的素。一个有理素上的不同标记只会把当地字符乘上一个非零标量。对 \(x\in\mathbb Q_p^\times\) 为单位且 \(x^e\equiv1\bmod p^{s-1}\)，设
\[
    \kappa_s(x)=(x^e-1)/(e p^{s-1})\bmod p .
\]

以下使用一个互反引理。设 \((A)=I^p\)，\(\rho\) 是 \(A/\bar A\) 乘一个单位根，且 \(\rho\in1+\lambda^2O_{K_\lambda}\)。若 \(NI\) 是整数 \(p^t\) 次幂，写 \(I'=I^{1/p^t}\)，\(j=t+1\)。则有一个在 \(p\) 不分歧的有理循环字符 \(\chi\)，对远离 \(pNI\) 的有理整数 \(x\) 满足
\[
             \chi((x))=(2/e)\Psi_{I'}(x).                            \tag{1}
\]
若对某有理素 \(r\ne p\) 的一个上方素，各共轭 \(\sigma_i\rho\) 均为单位且其剩余为 \(\pm\xi^{iD}\)，\(D\not\equiv0\bmod p\)，则
\[
            r^e\equiv1\bmod p^{j+1},\qquad
            \chi((r))=D\kappa_{j+2}(r).                             \tag{2}
\]
取权一幂等元模 \(p^{j+1}\) 的整数群环代表 \(E\)，逐层开根使 \(T^{p^j}=\rho^E\)。在 \(\lambda\) 处，每步取 \(1+\lambda^2O\) 中的根以固定相位。其权一对数属于 \(\lambda^pO\)，对应 Kummer 扩张在此不分歧。前 \(j\) 步在所有其他有限素上的赋值均为 \(p\) 倍，因此相应扩张处处不分歧。权一根式与普通类群的不变 \(p\) 部对偶，该部分由取有理范数为零，故这 \(j\) 步的根均全局存在。对 \(T\) 再开一次根所得字符下降到 \(\mathbb Q\)，因为根式与 \(\mu_p\) 的权重相同。标记素上 \(v_{\mathfrak q}(T)\equiv(2/e)v_{\mathfrak q}(I')\bmod p\)，来自原根的零点与共轭极点。有理局部与整体互反给 (1)。对 (2)，在剩余域中 \(\xi^D\) 是 \(p^j\) 次幂，再将 \(T\) 的开根字符在剩余 Frobenius 上的乘子写为 \((\rho^E)^{(r^{f_r}-1)/p^{j+1}}\)，其中 \(f_r=\operatorname{ord}_p r\)，即得所列系数。符号在奇次幂中无影响。[引理的逐层证明、相位规范及公式 (2)–(3)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [Milne，局部与整体 Artin 互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 第二情形的三个余因子都受同一重数界约束

取 \(p\mid c,\ h=v_p(c)\ge3,\ s=a+b\)，写
\[
 m_a^p=a+c,\qquad m_b^p=b+c,\qquad n^p=p(a+b).
\]
三根两两互素，\(m_a\mid b,\ m_b\mid a\)。在两侧取 \(d=a,b\)，\(f\) 为另一个 \(p\) 单位坐标。中间一行用下标 \(0\)。令
\[
\begin{array}{c|cc}
       & A & B\\ \hline
 d & d+\xi c & s+\xi(f+c)\\
 0 &(a+\xi b)/\lambda & ((a+c)+\xi(b+c))/\lambda
\end{array}
\qquad (A_i)=J_i^p,\qquad (B_i)=J_i H_i .
\]
两侧的共同因子及其重数由 \(s+\xi(f+c)=(d+\xi c)+(1+\xi)f\) 得出。中间行用 \((a+c)+\xi(b+c)=(a+\xi b)+(1+\xi)c\) 和同一赋值比较，在 \(p\) 上分子均有 \(\lambda\) 赋值一。\(NH_d\) 与 \(f\) 互素，\(NH_0\) 与 \(c\) 互素。每个 \(J_i,H_i\) 的有理支撑素均只取一颗一次素。若一条侧和在某素为零，则另一条侧和为单位。若所取侧和遗漏了这个根，则在该坐标为零的尖点直接约化，剩下 \(\xi-1\) 乘一个单位。由此 \(NB_i\) 及 \(NJ_i\) 与 \(m_am_b\) 互素。三个 \(NJ_i\) 两两互素，分别整除 \(b,a,|c|\)。[两侧完整重数](SECOND_CASE_SIDE_SUPPORT_CANONICAL_LIFT.md) · [中间块的完整重数](SECOND_CASE_Z_SUPPORT_CANONICAL_LIFT.md)

关键是
\[
          (B_i^p/A_i)=H_i^p,\qquad
          \rho_{H_i}=(B_i/\bar B_i)^p/\rho_{J_i},\qquad
          \rho_{J_i}=A_i/\bar A_i .                                 \tag{3}
\]
这里 \(\rho_{J_i},\rho_{H_i}\) 均在 \(1+\lambda^2O\)。对侧行，\(d+\xi c\) 是有理数乘 \(1+O(p^h)\)。中间行 \((a+\xi b)/\lambda=-b+s/\lambda\)，\(v_p(s)=ph-1\)。各 \(B_i\) 是 \(\lambda\) 单位，其与共轭的商在 \(1+\lambda O\)，取 \(p\) 次方即进入所需深度。故 (1) 可以**直接以 \(H_i\) 作为 \(I\)**。

在每一行任选 \(D_i=J_i\) 或 \(H_i\)，分别令 \(\epsilon_i=1,-1\)。设所选的这一行 \(ND_i\) 为 \(p^t\) 次幂，\(j=t+1\)。对所有 \(r\mid m_am_b\) 适用 (2)。对原 \(J\) 行，\(D\) 的系数为
\[
\begin{array}{c|cc}
     & r\mid m_a&r\mid m_b\\ \hline
 J_a& 1&2\\
 J_b& 2&1\\
 J_0&-1&1
\end{array} .                                                       \tag{4}
\]
例如 \(r\mid m_a\) 时 \(b=0,\ a=-c\bmod r\)，在 \(a,b\) 两侧的共轭比依次为 \(-\xi,\xi^2\)，中间行为 \(-\xi^{-1}\)。交换 \(a,b\) 得另一列。对每个相位 \(i\)，在上述素处，两条输入侧和中恰有一条为零，或两项相反，故 \(B/\bar B\) 约化为符号乘 \(\xi\) 的幂，后者给 \((1-\xi)/(1-\xi^{-1})=-\xi\)。中间的 \(\lambda\) 另贡献一个符号乘相位。故 (3) 使 \(H\) 的两列均取反，包含 \(r=2\) 的情形。设 \(K_d=\kappa_{t+3}(m_d)\)，由 (2) 它们有定义。由 (1)–(2) 得
\[
   \big(\Psi_{D_i^{1/p^t}}(m_a),\,\Psi_{D_i^{1/p^t}}(m_b)\big)
    =\epsilon_i\,\frac e2\,
          \big(d_{ia} K_a,d_{ib}K_b\big),                            \tag{5}
\]
其中 \(d_{i\cdot}\) 是 (4) 的第 \(i\) 行。每个等式只假设该行该理想为幂。

另一方面有精确的对数赋值
\[
 v_p\log_p(m_a/m_b)=h-1,\qquad
 p\log_p(m_a/m_b)\equiv c/a-c/b\bmod p^{h+1}.                      \tag{6}
\]
确实 \(p\log_p(m_a/m_b)=\log_p(a/b)+\log_p(1+c/a)-\log_p(1+c/b)\)，而 \(-a/b\equiv1\bmod p^{ph-1}\)，且 \(a\equiv-b\ne0\bmod p\)。由 (2)，\(m_a^e,m_b^e\equiv1\bmod p^{t+2}\)。与 (6) 比较得
\[
 \boxed{\quad ND_i\text{ 为整数 }p^t\text{ 次幂}\quad\Longrightarrow\quad
                     t\le h-3 .\quad}                                \tag{7}
\]
特别地，三项 \(NH_a,NH_b,NH_0\) 各自都不是 \(p^{h-2}\) 次幂，原根理想是否为幂没有影响。这比只从单个 \(H_d\) 的权一塔读数得到的重数界强一位。

若 \(t=h-3\)，则 \(K_a-K_b=2T\bmod p\)，\(T=(c/p^h)/a\ne0\bmod p\)。所以在此深度的 \(H_a,H_b,H_0\)，分别以 \(m_a^2/m_b,\ m_b^2/m_a,\ m_am_b\) 作输入，(5) 给出非零值 \(2T,-2T,-T\)。最后一数使用中间行符号。若选的是 \(J_i\)，同样读数全部取反。因此每条达到该深度的余因子都有实际有理素，完整重数的 \(p\) 赋值恰为 \(h-3\)，并在该素处检出列出的有理数不是 \(p\) 次幂剩余。在中间块，所有 \(q\mid NB_0\) 还满足 \(q\equiv1\bmod p^2\)，因为 \((-m_a/m_b)^p=\xi\bmod\mathfrak q\)。因此在中间行选出的同一颗素上，\((a+c)(b+c)\) 不是 \(p^2\) 次幂剩余。

## 3. 最低深度的联合约束

在 \(h=3\)，两坐标 \(a,b\) 属于 \(\mathbb Q_p^{\times p^3}\)，故 \(K_a=T,\ K_b=-T\)。式 (5) 对全部六个支撑无条件成立。原三行对 \(m_a,m_b\) 的取值矩阵，除以 \(T/2\)，为
\[
       \begin{pmatrix}-1&2\\-2&1\\1&1\end{pmatrix}.                 \tag{8}
\]
三条余因子各给对应负行。任何两行线性无关。例如两侧余因子给出的两字符在有理侧根上秩为二。它们的行列式是不同标记素的局部二阶行列式的加权和。同一有理素的不同标记只差纯量，局部二阶行列式为零。因此两侧一定能各选一颗**不同**的有理素，重数素于 \(p\)，使它们在 \(m_a,m_b\) 上的取值独立。[原坐标三阶局部幂，第 4 节](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

再考虑三个完整字符 \(\Psi_{(B_i)}\)。它们在 \(m_a,m_b\) 上都为零，而各自在本行 \(J_i\) 的导子素上仍非平凡，因为 \(J_i,H_i\) 的有理支撑互素。若有一个有理素同时整除三个 \(NB_i\)，令 \(x=a+b,\ y=a+c,\ z=b+c\)，三行同时消失会使 \(-x/z,-x/y,-y/z\) 都是模 \(q\) 的 \(p\) 次单位根。三者的乘除给 \(-1\in\mu_p\)，与 \(q\equiv1\bmod p,\ q\ne2\) 矛盾。这也说明三个完整字符至少张成二维，否则它们会有相同的非空导子。原三字符的导子互不相交，故张成三维，在 \(m_a,m_b\) 上的取值由 (8) 有一维核。合并全部字符，得至少四维的有理 \(p\) 阶 Dirichlet 字符空间。于是六个理想的支撑并集中至少有四颗不同的有理素在某一理想中的重数素于 \(p\)。这个结论不假设二次型的两条幂行。

## 4. 第一情形每边可独立选择支撑

设 \(p\nmid abc\)。在本节改以下标 \(i\) 表示遗漏坐标，\((i,j,k)\) 循环取值。令
\[
 s=a+b+c,\quad M_i^p=j+k,\quad A_i=j+\xi k,\quad
 B_i=(i+j)+\xi(i+k),\quad (A_i)=I_i^p,\quad (B_i)=I_i H_i .
\]
三个 \(M_i\) 是带符号整数，\(M_i\mid i\)，\(NI_i=|i/M_i|\)。为证明最后的分解，将 \(B_i=A_i+(1+\xi)i\) 用在 \(q^w\Vert NI_i\) 上，\(v_{\mathfrak q}(A_i)=pw,\ v_q(i)=w\)，故 \(v_{\mathfrak q}(B_i)=w\)。在 \(i\) 的其他素上没有 \(B_i\) 因子。在 \(p\) 上 \(B_i\equiv i\bmod\lambda\) 是单位。两侧和 \(i+j,i+k\) 互素，因此每颗 \(q\mid NB_i\) 只取一颗一次素，且均不整除 \(M_jM_k\)。所有这些素在 \(\mathbb Q(\mu_{p^2})\) 完全分裂，因为 \((-M_k/M_j)^p=\xi\) 在所取标记成立。这同样适用于 \(I_i\)。

**混合选择定理。** 在三边分别任选 \(D_i=I_i\) 或 \(H_i\)。若三个 \(ND_i\) 都是整数 \(p^t\) 次幂，\(t\ge0\)，则
\[
 \begin{gathered}
 M_a,M_b,M_c\in\mathbb Q_p^{\times p^{t+2}},\qquad
 a,b,c\in\mathbb Q_p^{\times p^{t+3}},\\
 s\equiv0\bmod p^{t+4},\qquad
 \omega(a)+\omega(b)+\omega(c)\equiv0\bmod p^{t+5}.                 \tag{9}
 \end{gathered}
\]
全取 \(I_i\) 时是原三行定理。取 \(H_i\) 的行可能在 \(j,k\) 的一些素处分歧，以下只在 \(M_j,M_k\) 的支撑使用互反，它们与两种导子均互素。[原三行定理，第 3 节](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

置 \(r_i=k/(j+k)\bmod p,\ L=t+1\)，以整数代表处理单位根指数。取
\[
 \rho_{I_i}=\xi^{-2r_i}A_i/\bar A_i,\qquad
 \rho_{H_i}=(B_i/\bar B_i)^p/\rho_{I_i}.
\]
前者的一阶 \(\lambda\) 项抵消，后者同在 \(1+\lambda^2O\)。两种行的坐标 \(D\) 系数在 \(r\mid M_j,r\mid M_k\) 处分别为 \(\epsilon_i\,2(1-r_i),\ -\epsilon_i\,2r_i\)，其中 \(\epsilon_i=1,-1\) 对应 \(I_i,H_i\)。确实两条输入侧和中有一条在该处消失，\(B_i/\bar B_i\) 的 \(p\) 次方的剩余恒为一。因为 \(r_i\ne0,1\bmod p\)，(2) 给每个 \(M_i\in\mathbb Q_p^{\times p^L}\)。

先用一次三角形提升。如果每个 \(M_i\) 是当地 \(p^L\) 次幂，则 \(s-i=M_i^p\equiv-\omega(i)\bmod p^{L+2}\)。以 \(\Omega=\sum\omega(i)\) 记，有 \(2s\equiv-\Omega\bmod p^{L+2}\)。从 \(\Omega\equiv0\bmod p\) 起，若 \(p^n\mid\Omega,\ n\le L+2\)，则 \(p^n\mid s,\ i\equiv\omega(i)\bmod p^n\)，代回费马式得 \(p^{n+1}\mid\Omega\)。所以各坐标已经是当地 \(p^{L+1}\) 次幂。

记 \(K_i=\kappa_{L+2}(M_i)\)。此时 \(NI_i=|i/M_i|\) 的相同数字为 \(-K_i\)。又
\[
      NB_i=\frac{M_k^{p^2}+M_j^{p^2}}{M_k^p+M_j^p}
                              \equiv 1\bmod p^{L+2}.
\]
分母模 \(p\) 为 \(i\ne0\)，且 \(M_j^p,M_k^p\) 都与各自的 Teichmüller 元模 \(p^{L+2}\) 同余。因此 \(\kappa_{L+2}(ND_i)=-\epsilon_i K_i\)。在每颗标记素，\(u=-M_k/M_j\) 满足 \(u^p=\xi\)。利用 \(q\equiv1\bmod p^2\) 和原重数得
\[
   \Psi_{D_i^{1/p^t}}(u)=\sum_{q^b\Vert ND_i}(b/p^t)(q-1)/p^2
                        =\kappa_{L+2}(ND_i).
\]
分别用 (2) 在 \(M_k,M_j\) 上求同一个 \(\chi_i((u))\)，得 \(-2\epsilon_i(r_i K_k+(1-r_i)K_j)\)。与 (1) 比较并用 \(e\equiv-1\bmod p\)，即 \(iK_i=jK_j+kK_k\)。循环三次给三个 \(K_i=0\)。第二次三角形提升遂给 (9)。每边的两种选择在比较前同时改变两端的符号，这是混合选择仍然成立的原因。

### 同一边上的两个低重数素

对 \(z\in\mathbb F_p^\times\setminus\{1,-1\}\)，用 \(d_p(z)\) 表示 \(-E\log_p(\omega(z)-\xi)/(pG)\) 的 \(p\) 进赋值，\(E=e_\omega,\ G=E(\xi^{-1})\)。前稿由 Brumer 定理证明它有限。对假想整数点，取六个有向比值 \(-j/k\bmod p\) 的合格值，记其 \(d_p\) 的最小值为 \(b_*\)。则上述任意混合选择均须满足
\[
                              t+1\le b_* .                            \tag{10}
\]
证明只需把选择 \(H_i\) 的边也送到原线性因子的权一对数。记 \(\Lambda\) 为上述规范化的理想字符。因为 \(B_i=-(k+\xi j)+s(1+\xi)\)，共轭在权一上取负，故
\[
 \Lambda((B_i))+\Lambda((A_i))=
   \Lambda_p\left(1-\frac{s(1+\xi)}{k+\xi j}\right)
   \equiv\frac{s(j-k)}{p(j+k)^2}\pmod{p^{v_p(s)}}.                 \tag{11}
\]
分母为当地单位。展开 \((2-\lambda)/(j+k-j\lambda)\) 的一次项，即得 \(E((1+\xi)/(k+\xi j))/G\equiv(j-k)/(j+k)^2\bmod p\)。二次以上对数项允许所列精度。由 (9)，(11) 的左端在 \(p^{t+3}\mathbb Z_p\)。若 \(D_i=H_i\)，则左端也是 \((1+1/p)\Lambda((A_i))+\Lambda(H_i)\)，后一项为 \(p^t\) 倍，故 \(\Lambda((A_i))\in p^{t+1}\mathbb Z_p\)。若 \(D_i=I_i\)，由 \((A_i)=I_i^p\) 立得同一结论。反向排序只改变符号。对 \(R=-j/k\)，(9) 使 \(R\equiv\omega(\bar R)\bmod p^{t+4}\)。替换这两个输入只使 \(\Lambda_p(R-\xi)\) 改变一个 \(p^{t+3}\) 倍，得 (10)。[权一坐标及第一情形的非消失定理，第 5–6 节](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md) · [Brumer 原定理](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

若 \(b_*=0\)，该剩余轨道排除。若 \(b_*\ge1\)，必有**同一条边** \(i\)，其 \(NI_i,NH_i\) 均不是 \(p^{b_*}\) 次幂，否则各边可任选一项幂并令 \(t=b_*\)。两数互素，所以这条边同时需要两颗不同的有理素，各自在相应整数中的重数不被 \(p^{b_*}\) 整除。尤其在 \(b_*=1\) 时，两颗重数都素于 \(p\)。仅给三个旧余因子一个共同深度上界，无法选出这样的同一条边。

## 5. 哪些素可以同时整除新余因子与原坐标

记 \(\Phi_p=1+X+\cdots+X^{p-1}\)，置
\[
 W_{p,k}=|\operatorname{Res}(\Phi_p(X),1-X-X^k)|,\qquad 1\le k<p .
\]
各 \(W_{p,k}\) 是正整数，因为 \(1-\xi-\xi^k\equiv-1\bmod\lambda\)，且 \(W_{p,k}\le3^{p-1}\)。定义 \(\mathcal V_p\) 为整除某一 \(W_{p,k}\) 且 \(q\equiv1\bmod p^2\) 的有理素集合，再取
\[
 \mathcal W_p=\{q\in\mathcal V_p:\ p^{(q-1)/p}\equiv1\bmod q\}.      \tag{12}
\]
第一情形的每个 \(\gcd(NH_i,|abc|)\) 只含 \(\mathcal V_p\) 中的素，第二情形只含 \(\mathcal W_p\) 中的素。在两个情形中，该最大公因子均整除 \(\operatorname{lcm}_{1\le k<p}W_{p,k}\)。

为证此事，先在某坐标 \(f\) 的素 \(q\) 处约化，另两坐标为 \(d,c'\)。在 \(q=p\) 没有 \(H_i\) 支撑。若 \(q\mid d+c'\)，三个坐标对和分别约化为 \(d,c',0\)，且 \(d=-c'\)。从任意两项组出的负比值均不能是本原 \(p\) 次单位根，故没有 \(B_i\) 支撑。这也给出第二情形所有 \(NB_i\) 与 \(n\) 互素，包括 \(n\) 的非 \(p\) 部分。其他可能支撑都在对应原根理想上，因此 \(q\equiv1\bmod p^2\)，第一情形见第 4 节，第二情形见原根理想的圆分分裂定理。[第二情形原三组素的分裂](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

设 \(q^w\mid \gcd(NH_i,|f|)\)，取 \(z=-d/c'\bmod q^w\)。由费马式 \(z^p=1\bmod q^w\) 且 \(z\bmod q\ne1\)。在此环中三个侧和为 \(-c'z,c',c'(1-z)\)。与原坐标 \(f\) 对应的 \(B\) 在 \(q\) 的全部因子已切入原根理想。同一颗有理素若整除另一个 \(B\) 的范数至 \(q^w\)，某一取向的两个侧和之负比值就是模 \(q^w\) 的本原 \(p\) 次单位根。因 \(q\ne p\)，这些根全由 \(z\) 生成。故 \(1-z=\pm z^\nu\)。正号时取 \(x=z,y=1-z\)，负号时取 \(x=z^{-1},y=(z-1)/z\)。两种情形中 \(x+y=1\) 且 \(x,y\) 都是非平凡 \(p\) 次单位根。因此 \(y=x^k\) 对某个 \(1\le k<p\) 成立。两多项式在 \(\mathbb Z/q^w\) 有公共零点，整系数结式恒等式给 \(q^w\mid W_{p,k}\)。各坐标两两互素，所以 \(w\) 可取整个最大公因子的 \(q\) 赋值。第二情形还有一个条件。若 \(q\) 原来在 \(J_a,J_b\)，则 \(p\) 在此是 \(p\) 次幂。若原来在 \(J_0\)，重新出现的块必为侧块，在其标记处 \(p\xi=(-n/m_f)^p\)，且 \(q\equiv1\bmod p^2\) 已使 \(\xi\) 为 \(p\) 次幂。因此得到 (12)。[两侧原支撑及侧块上的根式，第 3 节式 (4)、(6d)](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md)

**有限范围的完全分离。** 对 \(11\le p\le251\) 的全部 50 个素数，\(\mathcal W_p=\varnothing\)。逐个分解了 6014 个结式，相同整数只分解一次。将每一分解的素数幂乘回原数，验证各底数的素性，并用独立恒等式
\[
      \prod_{k=1}^{p-1} W_{p,k}
         =|\operatorname{Res}(\Phi_p(X),(1-X)^p-1)|
\]
核对整组结式。恒等式来自 \(\prod_k(1-\xi-\xi^k)=\Phi_p(1-\xi)\) 及 \(N(-\xi)=1\)。只有 20 对 \((p,q)\) 经过 \(q\equiv1\bmod p^2\) 的筛选，逐对在 \(\mathbb F_q\) 内检出 \(x+y=1\) 并检验 \(p^{(q-1)/p}\)，全部在最后一步排除。此计算对 \(q\) 没有预设上限。例如 \(p=37\) 唯一需要检验 \(q=1385429\)，\(p=233\) 则包括 \(q=289727732664030700214164726417\)。第一情形单用 \(\mathcal V_p\) 即可完全分离 34 个指数，另外 16 个指数及其候选素列在程序输出中。[可复算的整数分解及有限域检验](verify_original_complementary_root_characters.py) · [FLINT 的整数素因子分解](https://flintlib.org/doc/fmpz_factor/factor.html)

因此凡 \(\mathcal W_p\) 为空，第二情形三个 \(NH_i\) 均与 \(abc\) 互素。对任意 \(h\ge3\)，由 (7) 每行可选一颗在 \(NH_i\) 中重数不被 \(p^{h-2}\) 整除的素。三行没有公共素，故至少两颗位于 \(abc\) 以外。另三个 \(J_i\) 各在不同坐标内给出一颗同样满足重数界的素，合计至少五颗。若 \(h=3\)，两颗外部素可选得在 \(m_a,m_b\) 上给出线性无关的字符。在第一情形，若 \(\mathcal V_p=\varnothing\) 且 \(b_*\ge1\)，第 4 节的同一条边必同时在原坐标内、外各有一颗满足其重数界的素。

### 原侧字符仅有一颗导子素时

在第二情形 \(h=3\)，设 \(d=a\) 或 \(b\)，原侧字符 \(\Psi_{J_d}\) 仅有一颗导子素 \(q\)，重数为 \(w\)。若此素还整除任一 \(NH_i\)，则在原标记 \(z=-d/c\) 处有
\[
 v_p(q-1)=2,\quad p^{(q-1)/p^2}=1\bmod q,\quad
                 z^3=(1-z)^2\bmod q.                               \tag{13}
\]
事实上 \(\sum v_\ell(NJ_d)(\ell-1)/p^2=-T_d\)，其中 \(T_d=(c/p^3)/d\bmod p\)。所以 \(w(q-1)/p^2=-T_d\ne0\)。原侧开根互反式 \(\Psi_{J_d}(\sqrt[p]p)=0\) 在此只余一项，得 \(p^{(q-1)/p^2}=1\)。又 \(u=m_d/m_f\) 满足 \(u^p=1-z\)，由 (8) 得 \(\Psi_{J_d}(u)=-3T_d/2\)。在交叠素写 \(1-z=\pm z^\nu\)，则 \([u]_{\mathfrak q}=\nu(q-1)/p^2\)，因为 \((q-1)/p^2\) 为偶数。两式相除给 \(\nu=3/2\bmod p\)，即 (13)。[原侧的圆分读数 (6a)](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md) · [有理 \(p\) 的开根读数 (10)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

尤其 \(q\) 整除单个三次域范数。取 \(g(X)=X^3-X^2+2X-1,\ g(\alpha)=0\)，有
\[
 q\mid |\operatorname{Res}(\Phi_p,g)|
      =|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^p-1)| .
\]
这里 \(g(1)=1\)，且 \(g\) 无有理根，判别式为 \(-23\)。若 \(\alpha\) 为实根，则 \(0<\alpha<1\)，两复根的绝对值均为 \(\alpha^{-1/2}\)，故此整数不超过 \(4\alpha^{-p}\)。这一较小候选集只用于具有单一导子素的原侧。

## 6. 两条原边在上一层实圆分单位上各强迫秩 \(p-2\)

本节取第二情形 \(h=3\)。令 \(F=\mathbb Q(\eta)\)，其中 \(\eta\) 的阶为 \(p^2\)，\(\eta^p=\xi\)。记 \(\Delta\) 为模 \(p^2\) 的 Teichmüller 子群，\(L=F^\Delta\) 为次数 \(p\) 的实子域，\(\sigma\eta=\eta^{1+p}\)。令
\[
 b_0=N_{F/L}(1-\eta),\quad b_r=\sigma^r b_0,\quad
 \gamma=b_1/b_0,\quad \varepsilon=p/b_0^p,\quad
 U=\prod_{r=0}^{p-1}(b_r/b_0)^{p-1-r}.
\]
比值 \(b_r/b_0\) 是实圆分单位，它是 \((1-\eta^{(1+p)^r})/(1-\eta)\) 的相对范数。又 \(\prod b_r=p\)，故 \(\varepsilon,U\) 也都是由 \(\gamma\) 的共轭生成的单位。对每条原边 \(d=a,b\)，存在一颗 \(q\mid NJ_d\)，满足 \(p\nmid v_q(NJ_d)\)，且这些圆分单位在 \(q\) 上方全部 \(p\) 个 \(L\)-素处的 \(p\) 次剩余字符**合起来恰有秩 \(p-2\)**。在 \(\gamma\) 的共轭张成的 \(p-1\) 维幂类空间上，公共核恰为 \(\langle[\varepsilon]\rangle\)。两个边给出不同的有理素。

先计算 \(U\) 的符号。在 \(J_d\) 的原标记 \(\mathfrak q\) 处 \(q\equiv1\bmod p^2\)，且 \(p\) 是 \(p\) 次幂。任取 \(F\) 中延拓该标记的一颗素，\(\eta\) 的剩余写作 \(\theta\)。旧第二层公式中 \(F(\theta)=\prod b_r(\theta)^{p-1-r}\) 与 \(U(\theta)\) 相差 \(b_0^{p(p-1)/2}\)，符号相同。用式 (6a) 的原边重数求和，并减去有理 \(p\) 的开根读数 (10)，得
\[
          \sum_{\mathfrak q\mid J_d} v_{\mathfrak q}(J_d)
                [U]_{\widetilde{\mathfrak q}}=T_d\ne0.              \tag{14}
\]
这里符号一律以原标记的 \(\xi=z\) 为底。改变 \(\widetilde{\mathfrak q}\) 的选择不影响 \(U\) 的符号，因为
\(\sigma U/U=(p/b_0^p)(b_0/b_1)^{p(p-1)/2}\)，其中 \(p\) 在该处可开根。因此有一颗重数素于 \(p\) 的原素使 \([U]\ne0\)。[权一塔的第二层分解及整数求和 (3)、(6a)](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md) · [同一批原重数对 \(\sqrt[p]p\) 的消失式 (10)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

有理 \(p\) 的消失还可由本稿的两行直接复核。令 \(R=NJ_0=|c/n|\)。在 \(r\mid R\) 处，所有原侧比值均约化为一，因此第 1 节的根 \(T\) 在 \(j=1\) 时约化为 \(p\) 次单位根。因 \(r\equiv1\bmod p^2\)，再开一次根也在当地分裂，(1) 给 \(\Psi_{J_d}(R)=0\)。在 \(J_d\) 的各标记有 \(c=m_f^p\)，所以 \(\Psi_{J_d}(n)=0\)。选 \(\beta=-n/(m_f\theta)\) 则 \(\beta^p=p\)。式 (8) 给 \(\Psi_{J_d}(m_f)=T_d\)，而 \(\sum w_{\mathfrak q}[\theta]=\sum w_{\mathfrak q}(q-1)/p^2=-T_d\)。两项相消即得 \(\sum w_{\mathfrak q}[\beta]=0\)。

固定这颗素。记 \(u_r=[\sigma^r\gamma]_{\widetilde{\mathfrak q}}\)，下标模 \(p\)，置 \(P(X)=\sum_{r=0}^{p-1}u_r X^r\)。由 \(N_{L/\mathbb Q}\gamma=1\) 及 \(\varepsilon=\prod_{r=0}^{p-1}(b_r/b_0)\)，有
\[
  \sum_r u_r=0,\qquad \sum_r r u_r=0,\qquad
 [U]=\sum_r\binom{r+2}{2}u_r=\tfrac12\sum_r r^2 u_r\ne0.           \tag{15}
\]
第二式使用 \([\varepsilon]=[p]=0\) 在该素成立。第三式把 \(b_i/b_0=\prod_{r<i}\sigma^r\gamma\) 代入 \(U\)，原指数和为 \((p-2-r)(p-1-r)/2\)。故 \(P\) 在 1 恰有二重根。当地矩阵各行或各列为向量 \((u_r)_r\) 的循环移位，倒序只是重新排列。在 \(\mathbb F_p[X]/(X-1)^p\) 中这些移位张成 \((X-1)^2\)，维数为 \(p-2\)。特别，在选定的一处，至少三个不同共轭的符号非零，否则两个低阶矩已会使它们全零。

最后核对全局幂类的维数。在 \(L^\times/L^{\times p}\) 中以加法记幂类，群环计算给
\[
       [U]=(\sigma-1)^{p-3}[\gamma],\qquad
       [\varepsilon]=(\sigma-1)^{p-2}[\gamma]\ne0,\qquad
       (\sigma-1)^{p-1}[\gamma]=0 .
\]
前两式逐项比较二项式系数。最后一式是范数一。\([\varepsilon]=[p]\ne0\) 在全局成立，因为 \(L/\mathbb Q\) 阿贝尔，而 \(X^p-p\) 为 Eisenstein 多项式，实根生成的域不正规。故 \([\gamma]\) 的循环模长度恰为 \(p-1\)。从 \(L\) 进入 \(F\) 的次数与 \(p\) 互素，维数保持。局部公共核已含 \([\varepsilon]\)，秩计算给出它就是整个公共核。在不规则指标数至多 17 的范围，既有底域定理同时令原素上的底域实圆分单位全部可开 \(p\) 次根，(15) 则测出导子为 \(p^2\) 的实圆分单位在相同原素的上方必有非零符号。[底域实圆分单位分裂及指标范围](SECOND_CASE_COFACTOR_SPECTRA.md)

### 全单位群的高阶剩余和两素射线类群

令 \(E_L=\mathcal O_L^\times\)，\(\Gamma=\langle\sigma^r\gamma\rangle_r\)。Dirichlet 单位定理给 \(\dim_{\mathbb F_p}E_L/E_L^p=p-1\)。单位在 \(L^\times/L^{\times p}\) 中的幂类与 \(E_L/E_L^p\) 相同，因此刚求得的 \(p-1\) 维说明 \([E_L:\Gamma]\) 有限且素于 \(p\)。\(\gamma\) 的 \(p\) 个共轭之间唯一的整关系由范数一生成。事实上其有理关系空间为一维，而全一向量为本原向量。故下面的计算适用于该实子域的**全体单位**。[Milne，Dirichlet 单位定理](https://www.jmilne.org/math/CourseNotes/ANTe6.pdf)

固定上面选出的 \(q\)，设 \(v=v_p(q-1)\ge2\)。在全部 \(p\) 颗上方素上取 \(p^m\) 次剩余，\(1\le m\le v\)，其公共核在 \(E_L/E_L^{p^m}\) 中恰为
\[
       \big\langle[\varepsilon^{p^{m-1}}]\big\rangle\simeq C_p .
                                                                    \tag{16}
\]
具体地，取 \(p^m\) 次单位根作底，使上升的离散对数模 \(p\) 给出 (15) 的符号。将 \(\gamma_r=\sigma^r\gamma\) 的这 \(p\) 个对数在一个标记的值提升为 \(t_r\in\mathbb Z_p\)，使 \(\sum t_r=0\)。这可行是因为 \(\prod\gamma_r=1\)。则 \(T(X)=\sum t_r X^r=(X-1)D(X)\)，且 \(T\bmod p=P\) 在 1 恰有二重根。在离散赋值环 \(R=\mathbb Z_p[X]/(\Phi_p)\) 中，有
\[
                       v_{\xi-1}(D(\xi))=1 .
\]
确实 \(D(1)\in p\mathbb Z_p,\ D'(1)\notin p\mathbb Z_p\)，且 \(v_{\xi-1}(p)=p-1>1\)。把 \(\mathbb Z_p[C_p]\) 的增广理想 \((X-1)\) 经乘 \(X-1\) 与 \(R\) 识别。单位共轭乘积的所有局部读数在倒序一套下标后，正是 \(T\) 的循环卷积。故到该增广理想的整格映射等价于在 \(R\) 上乘 \(D(\xi)\)。像的指数为 \(p\)，其整初等因子为 \(1,\dots,1,p\)。增广理想是直和因子，取模 \(p^m\) 后得到像
\[
                      C_{p^m}^{\,p-2}\oplus C_{p^{m-1}} .
\]
公共核的阶为 \(p\)。\(\varepsilon\) 在所有标记都可开 \(p\) 次根，且它在全局不是 \(p\) 次幂，所以 (16) 中的元素生成此核。特别是到 \(p^2\) 层时，\(\varepsilon\) 自己在至少一颗上方素已不能开出 \(p^2\) 次根。

记 \(\mathrm{Cl}_{q}(L)\) 为模 \(q\mathcal O_L\) 的射线类群。对两条原边各选出上述一颗素，重排成 \(q_1,q_2\)，写 \(v_i=v_p(q_i-1),\ v_1\ge v_2\)。则
\[
 \begin{aligned}
  \mathrm{Cl}_{q_i}(L)\{p\}&\simeq C_{p^{v_i}}\oplus C_p,\\
  \mathrm{Cl}_{q_1q_2}(L)\{p\}
       &\simeq C_{p^{v_1}}\oplus C_{p^{v_2}}^{\,p}\oplus C_p .     \tag{17}
 \end{aligned}
\]
先看普通类群。若取 \(L\) 的 Hilbert \(p\) 类域，则它在 \(\mathbb Q\) 上 Galois，群 \(G\) 为有限 \(p\) 群。在 \(p\) 上的惯性群阶恰为 \(p\)，且其共轭正规生成 \(G\)，因为商扩张处处不分歧，而 \(\mathbb Q\) 没有处处不分歧的非平凡循环 \(p\) 扩张。非平凡有限 \(p\) 群总有阶 \(p\) 的商。于是 \(G^{\rm ab}\) 是至多 \(p\) 阶循环群。有限 \(p\) 群的 Frattini 商亦至多一维，故 \(G\) 本身循环，其阶恰为 \(p\)。这说明 \(\mathrm{Cl}(L)\{p\}=0\)。

射线正合列遂将所求的 \(p\) 群写成各标记剩余域乘法群的 \(p\) 部除以全体单位的投影像。只用一颗 \(q_i\)，(16) 和增广直和分解立即给第一式。用两颗素时，对 \(1\le m\le v_1\) 把所有群除以 \(p^m\) 倍。在较深的 \(q_1\) 处，全单位群的局部像阶为 \(p^{m(p-1)-1}\)。它的公共核由 \(\varepsilon^{p^{m-1}}\) 生成，在 \(q_2\) 的深度 \(\min(m,v_2)\) 亦消失，所以联合像具有同一阶。射线群模 \(p^m\) 的阶因此为 \(p^{m+p\min(m,v_2)+1}\)。这些阶对每个 \(m\) 唯一确定 (17) 的初等因子。特别地，这两个单素射线群的模 \(p\) 维数都为二，同时取两个模素时维数为 \(p+2\)。[Milne，射线类群正合列和 Hilbert 类域](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

### 两条原边的哪种组合可以提升

仍取 \(h=3\)。令 \(\mathcal M\) 是 \(NJ_aNJ_b\) 的全部有理素因子在 \(L\) 中的所有上方素之积。在每颗原标记 \(\mathfrak q\) 上任取 \(\widetilde{\mathfrak q}\)，把 \(p\) 个上方位置编号为 \(r\in\mathbb F_p\)，使一个单位 \(x\in E_L\) 在位置 \(r\) 的字符为 \([\sigma^r x]_{\widetilde{\mathfrak q}}\)。同一离散对数给出剩余环的局部加法字符，记作 \(\ell_{\mathfrak q,r}\)。对 \(d=a,b\) 定义
\[
       \Theta_d=\sum_{\mathfrak q\mid J_d}w_{\mathfrak q}
            \sum_{r=0}^{p-1}r\,\ell_{\mathfrak q,r},
            \qquad w_{\mathfrak q}=v_{\mathfrak q}(J_d).
\]
在每颗原素，\(\sum u_r=\sum r u_r=0\)，这两式的证明只用 \(p\) 为当地 \(p\) 次幂，允许 \([U]=0\)。故 \(\Theta_d\) 在每个 \(\sigma^j\gamma\) 上取零，进而在 \(E_L\) 上取零。两者由射线正合列给出 \(\mathrm{Cl}_{\mathcal M}(L)\) 的两个独立阶 \(p\) 字符，导子各有至少一颗不同的有理素。它们以 \(L\) 为底域，局部系数随上方位置 \(r\) 变化。

对 \(x,y\in\mathbb F_p\)，称字符可提升是指其为某个 \(\mathbb Z/p^2\)-值射线字符的模 \(p\) 约化。则有
\[
 x\Theta_a+y\Theta_b\text{ 在模 }\mathcal M\text{ 可提升}
                  \quad\Longleftrightarrow\quad x=y .                \tag{18}
\]
特别地，\(\Theta_a,\Theta_b\) 在共同模数上分别不能提升，\(\Theta_a+\Theta_b\) 可提升为阶 \(p^2\) 的字符。

为证 (18)，在每个原标记选一个与 \(\xi\) 相容的 \(p^2\) 次对数，以整数系数 \(r\) 先提升 \(\Theta\) 在剩余环上的公式。这总可行，因为各 \(q\equiv1\bmod p^2\)。若 \(\widetilde\Theta\) 是所得局部群的字符，则 \(\widetilde\Theta|_{E_L}/p\bmod p\) 定义了 \(E_L/E_L^p\) 上的线性泛函。其他选择可使该泛函改变任一来自当地模 \(p\) 字符的限制。由 (16)，所有原素在 \(E_L/E_L^p\) 上的公共核正是 \(\langle[\varepsilon]\rangle\)，因为每处都杀掉 \(\varepsilon\)，其中一处的全部标记已达到 \(p-2\) 秩。因此提升所需且只需该泛函在 \(\varepsilon\) 上取零。

写 \(t_r=[\sigma^r\varepsilon]_{p^2,\widetilde{\mathfrak q}}/p\in\mathbb F_p\)。因 \(\varepsilon\) 的范数为一，且 \(\sigma\varepsilon/\varepsilon=\gamma^{-p}\)，有 \(\sum t_r=0,\ t_{r+1}-t_r=-u_r\)。移位求和及 (15) 给
\[
  \sum_r r t_r=\tfrac12\sum_r r^2 u_r=[U]_{\widetilde{\mathfrak q}} .
\]
由 (14)，对 \(x\Theta_a+y\Theta_b\) 所得障碍等于 \(xT_a+yT_b=(x-y)T_a\)。这证明 (18)，并说明各标记的初始编号不影响判据。

同一个障碍还有理想类的读法。约定射线正合列的剩余单位映到其整数提升生成的主理想类。因 \(\mathfrak p=(b_0)\)，且 \(\prod b_r=p\) 在每个原标记都是 \(p\) 次幂，有
\[
           \Theta_d(\mathfrak p)=
            \sum_{\mathfrak q\mid J_d}w_{\mathfrak q}
                  \sum_r r[b_r]_{\widetilde{\mathfrak q}}=-T_d .
\]
这里 \([U]=-\sum_r r[b_r]\) 直接来自 \(U\) 的乘积式。故 (18) 也等价于相应的阶 \(p\) 字符在 \(\mathfrak p\) 分裂。对非零的等系数组合，其模 \(p^2\) 提升还可选得在 \(\mathfrak p\) 完全分裂。先任取一个提升，在其上加 \(p\) 乘适当倍数的 \(\Theta_a\) 即消去最后一位。

对任何非零 \(x\Theta_a+y\Theta_b\)，无论怎样增加允许分歧的素，都不可能再提升到模 \(p^3\)。确实每条取非零系数的原边都有一颗 \(w_{\mathfrak q}\not\equiv0\bmod p\)、\(v_p(q-1)=2\) 的素，因为 \(\sum w_{\mathfrak q}(q-1)/p^2=-T_d\ne0\)。取 \(r\ne0\) 的位置，该字符在惯性上非零。但 \(q\ne p\)，当地单位群的 \(p\) 部指数恰为 \(p^2\)，不能在 \(\mathbb Z/p^3\) 产生模 \(p\) 非零的值。这给出绝对的提升层数上界。[原重数的圆分数字 (6a)](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md)

**允许增加分歧素时的确切条件。** 给模数加入任意有限组不在 \(p\) 上方的新素理想，原字符在新位置取零。对 \(x\ne y\)，它在扩大后的模数可提升，当且仅当至少加入了一颗位于满足 (19) 的有理素之上的素理想。
\[
                 t\equiv1\bmod p^2,\qquad
                 p^{(t-1)/p}\not\equiv1\bmod t.                     \tag{19}
\]
确实，新位置可以加入 \(p\) 倍的任意模 \(p\) 字符。它对上述障碍能取非零值，恰当 \(\varepsilon\) 在此不是剩余 \(p\) 次幂。因 \(\varepsilon=p/b_0^p\)，这等价于有理 \(p\) 在该剩余域不是 \(p\) 次幂。若 \(t\not\equiv1\bmod p\)，剩余次数为 1 或 \(p\)，剩余域均无 \(p\) 阶元。若 \(t\equiv1\bmod p\) 而 \(t\not\equiv1\bmod p^2\)，则 \(t\) 在 \(L\) 惰性，\(\mathbb F_t^\times\) 在 \(\mathbb F_{t^p}^\times\) 中全部为 \(p\) 次幂。余下 \(t\) 在 \(F\) 完全分裂，开根条件正由 (19) 判断。一旦加入一处能在 \(\varepsilon\) 上取非零值的素，原模数的修正已处理其余的全部 \(p-2\) 个单位方向。远离 \(p\) 的模素提高幂次也不改变其 \(p\) 部。

现在可检验两条新余因子的整数来源。对 \(q\mid NB_a NB_b\)，该素若为 \(1\bmod p^2\)，所在侧标记的 \(p\xi=(-n/m_f)^p\) 强迫 \(p\) 本身为剩余 \(p\) 次幂。故这些素全部不满足 (19)。**把 \(H_a,H_b\) 的全部素因子都纳入允许分歧的模数后，(18) 仍按原式成立。** 因而若能从整数解在这个模数上构造任何非对角组合的阶 \(p^2\) 提升，即可排除 \(h=3\)。

### 在 \(p\) 处允许多深的分歧

设 \(\mathfrak p=(b_0)\) 是 \(L\) 中位于 \(p\) 上的唯一素，有 \(\mathfrak p^p=p\mathcal O_L\)。障碍单位有精确首项
\[
               \varepsilon\equiv1+b_0^{p-1}\pmod{\mathfrak p^p}.
                                                                    \tag{20}
\]
为计算它，记 \(\delta=1-\eta\)，\(v_F(\delta)=1\)。对 \(d\in\Delta\) 有
\[
 \frac{1-\eta^{(1+p)d}}{1-\eta^d}
 =1+\eta^d\frac{1-\xi^d}{1-\eta^d}
 \equiv1+\delta^{p-1}\pmod{\delta^p}.
\]
这里 \(1-\xi^d\equiv d\delta^p\bmod\delta^{p+1}\)。乘遍 \(d\) 后，\(\gamma\equiv1+(p-1)\delta^{p-1}\bmod\delta^p\)，而 \(b_0\equiv-\delta^{p-1}\bmod\delta^p\)。回到 \(L\) 中即 \(\gamma\equiv1+b_0\bmod\mathfrak p^2\)。若 \(w=1+A b_0^n+O(b_0^{n+1})\)，其中首位 \(A\) 取有理整数提升，则 \(\sigma b_0=b_0\gamma\) 给
\[
       \sigma w/w=1+nA b_0^{n+1}+O(b_0^{n+2}).
\]
这由继续用整数作系数展开 \(w\) 到 \(n+1\) 次即得。对 \(\gamma\) 连用 \(p-2\) 次，首系数为 \((p-2)!\equiv1\bmod p\)。上文群环公式中，\(\varepsilon\) 与 \(\gamma^{(\sigma-1)^{p-2}}\) 相差各 \(\sigma^r\gamma\) 的 \(p\) 次幂乘积。它们都在 \(1+\mathfrak p^p\)，因为 \(v_{\mathfrak p}(p)=p\)。由此得 (20)。

于是把 \(\mathfrak p^j\) 加入模数时，若 \(0\le j<p\)，当地所有模 \(p\) 字符仍杀掉 \(\varepsilon\)。若 \(j\ge p\)，当地已有字符在 \(\varepsilon\) 上非零。事实上单位可分解为 Teichmüller 单位乘 \(1+\mathfrak p\) 的元素，后者的 \(p\) 次幂模 \(\mathfrak p^p\) 恒为一，而 (20) 的首项非零。合并 (18)–(19)，**不等系数的组合可提升，当且仅当 \(j\ge p\) 或新增素中至少一颗满足 (19)**。若额外分歧只落在两个侧余因子和 \(\mathfrak p\)，则最小修正模数的 \(\mathfrak p\) 部恰为 \(p\mathcal O_L\)。在此最小模数，新局部项必须在 \(1+b_0^{p-1}\) 上贡献 \(-p(x-y)T_a\bmod p^2\)。

## 7. 复核与剩余问题

复算程序另核对 792 个第二情形尖点相位、24 个局部数字或投影对数等式，以及第一情形的 896 组混合选择及其互反矩阵。在 \(p=37,\ q=238207,714619,33406339\) 的三个有限域中，分别从单位积、模 \(p^2\) 离散对数及整个矩阵计算 (15)–(18) 所用的局部数据。三个 \(U\) 符号以程序的标记为底，依次是 \(22,25,34\)，三矩阵的秩均为 35。删去范数关系后，各 \(36\) 阶行列式的 \(37\) 赋值恰为一。式 (20) 另在 \(p=11,13,17,37\) 的圆分整数环直接用单位乘积复算。费马方程的局部输入在注明精度内满足原方程。结式分解独立于这些输入。[复算程序](verify_original_complementary_root_characters.py)

第一情形的混合选择仍容许正的 \(b_*\)。第二情形若能以原方程在一条边上推出 \(\sum w_{\mathfrak q}[U]=0\)，即可与 (14) 比较。在射线类群中，也可从整数解尝试直接构造一个不等系数组合的阶 \(p^2\) 提升，同时控制其分歧低于 (19)–(20) 允许的范围。全局整数解为何强迫这种单位关系或提升，仍待证明。对 \(h>3\)，(7) 仍适用。当 \(\mathcal W_p=\varnothing\) 时，第 5 节的坐标内外分离亦成立。(14) 的证明使用了 \(h=3\) 的非零总和。
