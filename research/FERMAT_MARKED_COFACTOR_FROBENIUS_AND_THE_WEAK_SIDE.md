# 用原坐标余因子的 Jacobi 和控制弱侧

设 \(p\ge37\)，\(a^p+b^p+c^p=0\) 为本原非零整数解，\(H=v_p(c)\ge3\)，\(e=p-1\)，\(K=\mathbf Q(\zeta_p)\)。对 \(1\le s\le p-2\)，记 \(J_s=\operatorname{Jac}(y^p=t(1-t)^s)\)，\(L\) 为阶 \(p\) 的有理尖点生成元，\(\mathcal O=\mathbf Z_p[\zeta_p]\)。以 \(\lambda=\zeta_p-1\) 计赋值，\(v_\lambda(p)=e\)。作纯权除法时改用同一理想的纯 \(\omega\) 权生成元 \(\pi\)。本稿的推导给出如下结果。

1. 对每侧 \(i=a,b\)，它的非线性余因子 \(C_i\) 中均有实际标记素数满足下文 (3)。此界保留圆分层的余数以及该素数的原重数。
2. 若 \(p\nmid B_{p-3}\)，每个 \(s^2+s+1\ne0\) 的商中，都有两条模 \(p\) 线性独立的有理本原类，在 \(\mathbf Q_p\) 可除 \(p^2\)。即使 \(p\mid B_{p-3}\)，当 \(D_p(s)=((1+s)^p-s^p-1)/p\not\equiv0\bmod p\) 时仍成立。这样的参数至少有 \((p-1)/2\) 个。
3. 若 \(s^2+s+1=0\)，且 \(B_{p-3},B_{p-9}\) 中至少一个分子不被 \(p\) 整除，同一几何三阶特征给两条独立的有理本原类，在 \(\mathbf Q_p\) 均可除 \(p\)，并且该特征中有一条至少可除 \(p^{H+2}\) 的本原类。因此对 \(F=K^{\langle\sigma_s\rangle}\)，有 \(\dim_{\mathbf F_p}((\mathrm{Cl}(F)/p)/C_{3,F})\ge2\)，其中 \(C_{3,F}\) 是三次 Tate 特征的杯积像。无论这两个 Bernoulli 分子是否被 \(p\) 整除，任一 \(p\equiv1\bmod3\) 的第二情形反例都要求 \(\dim_{\mathbf F_p}\mathrm{Cl}(F)/p\ge2\)。这里允许一侧全部原坐标素都有 \(q^{p-1}\equiv1\bmod p^H\)。[各商的有理整格及 \(C_{3,F}\) 的定义](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

## 1. 同一标记下的乘积公式

固定 \(i=a\) 或 \(b\)，以 \(j\) 表示另一坐标。分解 \(j+c=M_i^p,\ i=-M_i C_i\)，其中 \(C_i>0,\ (M_i,C_i)=1\)。令 \(\beta=j+c\zeta_p\)，则 \(N_{K/\mathbf Q}\beta=C_i^p\)。每个 \(q\mid C_i\) 完全分裂；它不除 \(jc\)，且 \(-j/c\bmod q\) 是本原 \(p\) 次单位根。故恰有一颗 \(\mathfrak q(q)\mid q\) 满足 \(\zeta_p\equiv-j/c\bmod\mathfrak q(q)\)。以上逐项给出
\[
 (\beta)=\mathfrak C_i^p,\qquad
 \mathfrak C_i=\prod_{q\mid C_i}\mathfrak q(q)^{m_q},\qquad
 m_q=v_q(C_i)=v_q(i).
\]
特别地，没有对 \(e\) 个共轭的 Frobenius 作平均。

写 \(\sigma_a\zeta_p=\zeta_p^a\)，\([x]_p\in\{0,\ldots,p-1\}\) 为剩余代表。Greenberg 给出算术 Frobenius 在秩一 \(\mathcal O\)-Tate 模上的标量 \(\rho_s(\mathfrak q)\) 及其整数理想指数
\[
 T_s=\sum_{\substack{1\le a<p\\a+[sa]_p<p}}\sigma_a^{-1}.
\]
\(J_s\) 与文中的 \(x^s(1-x)\) 由 \(x=1-t\) 对应。在所有好素，\(\rho_s\equiv1\bmod\lambda^3\)。主理想 \((z)\) 的标量等于 \(z^{T_s}\) 乘以单位根，因为理想相同，且 \(T_s+\overline T_s\) 是全迹，故相除的每个复绝对值均为一。对 \(z\equiv1\bmod\lambda^3\) 这个单位根等于一。对一般 \(p\) 进单位用约掉 Teichmüller 因子的对数。于是
\[
 p\sum_{q\mid C_i}m_q\log\rho_s(\mathfrak q(q))
        =T_s\log\beta .                                               \tag{1}
\]
这也直接由 Greenberg 的主理想公式取得。其第 3 节给出 Jacobi 和与单个 Frobenius 的对应，第 4 节给出乘法延拓及惯性像。[Greenberg，原刊第 352–353 页](https://www.numdam.org/article/CM_1980__42_3_345_0.pdf)

对 \(1\le k<e\) 令 \(E_k=e^{-1}\sum_a\omega(a)^{-k}\sigma_a\)，\(t_k=\sum_{a+[sa]_p<p}\omega(a)^{-k}\)。则 \(T_s E_k=t_k E_k\)。有
\[
 v_\lambda(E_k\zeta_p)=k,\qquad
 v_\lambda(E_k\log\beta)=eH+k.                                       \tag{2}
\]
第一式展开 \(\zeta_p^a=(1+\lambda)^a\)。次数 \(n<k\) 的系数模 \(p\) 等于零，因为 \(\binom an\) 的次数小于 \(k\)；次数 \(k\) 的系数模 \(p\) 为 \(1/k!\)。对第二式写 \(z=c/j\)，投影 \(\log(1+z\zeta_p)\)。若 \(p\nmid n\)，则 \(E_k\zeta_p^n=\omega(n)^k E_k\zeta_p\)；若 \(p\mid n\)，则投影为零。因此除去 \(E_k\zeta_p\) 后的标量首项是 \(z\)，其余项的 \(p\) 赋值至少 \(2H\)。有理数 \(j\) 的对数在此权为零。

若 \(t_k\) 是单位，(1)、(2) 及非阿基米德三角不等式给每个 \(i\) 一颗 \(q\mid C_i\) 使
\[
 v_\lambda(\rho_s(\mathfrak q(q))-1)+e\,v_p(m_q)\le (H-1)e+k.         \tag{3}
\]
确实 \(E_k\) 保持每个 \(\lambda\)-赋值滤过，且 \(v_\lambda(\log u)=v_\lambda(u-1)\) 对 \(u\in1+\lambda^2\mathcal O\) 成立。这里 \(m_q\) 来自同一个 \(i\) 的理想恒等式，故两侧所选的素必不同。

## 2. 确认权一和权三的系数

权 \(k\ne0\bmod e\) 时全迹为零。因此 \(-t_k\bmod p\) 等于
\[
 \sum_{a=1}^{p-1} a^{-k}
 \left(\left\lfloor(s+1)a/p\right\rfloor-\left\lfloor sa/p\right\rfloor\right).
\]
对 \(1\le d<p\)，比较 \(\prod_{a=1}^{p-1}[da]_p=\prod_a a\) 模 \(p^2\)，得 \(\sum a^{-1}\lfloor da/p\rfloor=d(d^{p-1}-1)/p\bmod p\)。所以 \(-t_1=D_p(s)\bmod p\)。\(D_p(X)\) 整系数、次数 \(p-1\)，且模 \(p\) 的导数为 \((X+1)^{p-1}-X^{p-1}\)。\(0,-1\) 是单根，其余参数若为根则至少二重。故至多 \((p-3)/2\) 个合法参数为根。三循环的 \(s\) 不会被计为非零取值，因为其 CM 型在三阶子群下不变，故 \(t_1=0\)；也可在三元组 \((a,[sa]_p,[s^2a]_p)\) 上循环求和。

还可给出随 \(p\) 增长的明确界。写 \(b=\lfloor p^{1/3}\rfloor\)，在全部 \(p-2\) 个合法参数中，\(t_1(s)\) 非单位的个数至多
\[
 \min\big\{(p-3)/2,\ \lfloor 4p/b+2\rfloor\big\}.
\]
事实上 \(D_p(s)=-f(-s)\bmod p\)，其中 \(f(X)=\sum_{j=1}^{p-1}X^j/j\)。Heath-Brown 引理 4 的证明中，若 \(AB\le p,\ D(A+2D+C)<ABC,\ D<p\)，则 \(f(X)=0\) 在 \(X\ne0,1\) 的每个根都是某个非零辅助多项式至少 \(D\) 重的根。该多项式次数至多 \(A-1+(p-1)(B-1)+p(C-1)\)。取 \(A=b^2,\ B=C=b,\ D=b(b-1)/2\)，有 \(AB=b^3\le p\)，且 \(D(A+2D+C)=b^3(b-1)<b^4\)。次数界除以 \(D\) 恰为 \(4p/b+2\)。因此即便不使用 Bernoulli 条件，除 \(O(p^{2/3})\) 个参数外都能从权一得到两条当地 \(p^2\) 可除类。[Heath-Brown，第二节及引理 4 的参数条件](https://ora.ox.ac.uk/objects/uuid%3A455db511-6d3c-433c-b391-7b7dc22b723c/files/m73afbaf3523093bee3f76580d0c32d24)

对奇数 \(3\le k\le p-2\) 置 \(n=p-k\)。比较 \(\sum_a[da]_p^n=\sum_a a^n\bmod p^2\)，用 \(\sum_a a^n\equiv p B_n\bmod p^2\)（\(2\le n\le p-3\)，由 Bernoulli 幂和展开即得），得到
\[
 \sum_a a^{-k}\lfloor da/p\rfloor
  = (d-d^k)B_{p-k}/(p-k)\bmod p,
 \qquad
 -t_k=\big(1+s^k-(1+s)^k\big)B_{p-k}/(p-k)\bmod p .                  \tag{4}
\]
权三中的多项式等于 \(-3s(s+1)\)，在全部合法参数上非零。

## 3. 从标记素到有理格的 Smith 指数

同一商的六个坐标排列给两行尖点读数 \(M_a,M_b\)。在每一侧，所有 \(q\mid i\) 给完全一致的行，因为坐标轴和作为基点的三个尖点均有理。每个 \(s^2+s+1\ne0\) 的商有两个有理点 \(D_1,D_2\)，当地都可除 \(p^H\)，而在这两列上 \(M=(M_a,M_b)\) 可逆。两条结论同时成立，与所取的具体侧素无关。当地与有理的 \(p\) 主挠点均为同一条 \(T=\langle L\rangle\)，并且 \(T\cap pJ_s(\mathbf Q_p)=0\)。以下在各群的 \(p\) 进完成内工作。[一般商第 1–3 节的局部格与两行](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

若任一 \(p\) 本原组合 \(D\) 的全局自由商可除 \(p^{H-1}\)，写 \(D=p^{H-1}Y+U,\ U\in T\)。在野素两项 \(D,p^{H-1}Y\) 均可除 \(p\)，故 \(U=0\)。从当地 \(D=p^H V\) 有 \(Y-pV\in J_s(\mathbf Q_p)[p^{H-1}]=T\)。扣除这个有理挠点后可令 \(Y\in pJ_s(\mathbf Q_p)\)，且 \(p^{H-1}Y=D\) 仍成立。

记 \(A=\mathrm{Cl}(K)/p\)。若 \(A^{(d)}=0\) 对 \(1\le d\le k<e\) 成立，则这样的 \(Y\) 属于 \(\pi^kJ_s(K)^\wedge_p\)。具体地，在步骤 \(d\) 取权 \(1-d\) 的 \(\pi^{d-1}\) 原像 \(R\)。当地 \(Y\in\pi^eJ_s(K_p)^\wedge_p\)，故同权当地原像可除 \(\pi^{e-d+1}\)。其唯一性来自 \(\pi^{d-1}\) 核挠点的权 \(0,-1,\ldots,2-d\)，故 \(R\) 的首层 Kummer 特征在野素平凡。其它有限处由好约化不分歧，因而落在 \((A^{(d)})^\vee=0\)，可再除一次。适用于 \(k=1\)，因 \(A^{(1)}=0\)；\(p\nmid B_{p-3}\) 时也适用于 \(k=3\)，因反射自 \(A^{(-1)}=0\) 给 \(A^{(2)}=0\)，Herbrand 给 \(A^{(3)}=0\)。[普通类群首层射](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md) · [权一、二的消失](FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)

由两行可逆，\(D\) 至少在一侧有非零尖点读数，选该侧的 (3) 标记素。此素完全分裂，\(\mathfrak q(q)\) 的剩余域就是 \(\mathbf F_q\)，降到这里仍是同一非零尖点倍数。若 \(D=p^{H-1}\pi^k R'\)，这个值在剩余群可除 \(\pi^{e(H-1)+k}\)。秩一 Tate 模中，非零 \(\pi\) 核点的这一级原像生成整个 \(\pi^{e(H-1)+k+1}\) 核，因此
\[
 v_\lambda(\rho_s(\mathfrak q(q))-1)\ \ge e(H-1)+k+1,
\]
与 (3) 相矛盾。由此两个 Smith 指数均至多 \(H-2\)。两点的秩与读数可逆性已经在原整格定理中核查；于是其有理饱和秩二格在当地自由商映进 \(p^2\) 倍格。按同一条有理尖点线校准，给出开头第二条。该论证可直接用于任一 \(t_k\) 是单位且上述低权类群全部消失的 \(k\)。

## 4. 三循环商的第三层挠点校准

设 \(s^2+s+1=0\) 且 \(p\nmid B_{p-3}\)。令 \(\tau\) 为有理几何三循环，按其对圆分乘法的共轭选 \(h\) 使 \(\tau\pi\tau^{-1}=\widehat h\pi\)，其中 \(h=s\) 或 \(s^{-1}\) 随循环方向而定。在有理尖点线上 \(\tau=h\)，\(\widehat h=\omega(h)\)。在几何 \(\widehat h\) 等型分量取两列，使两行满秩；所有这种投影保持原来的侧素行且两列当地可除 \(p^{H-1}\)。[三循环的投影与算术权，第 4 节](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

任一该几何特征的有理 \(Y\) 的前两个圆分除法障碍自动为零，此处无需当地 \(p\) 可除性。事实上对 \(X\in\pi^{d-1}J_s(K)^\wedge_p\) 取算术权 \(1-d\) 的原像 \(R\)，再取 \(\pi P=R\)。\(gP-P\) 的值在 \(L\) 线上。把 \(X\) 替为 \(\tau X\) 时可用 \(\widehat h^d\tau P\)，故其特征乘以 \(h^{d+1}\)，而 \(\tau X=\widehat h X\) 使其只乘以 \(h\)。两个因子在 \(d=1,2\) 不同，障碍必为零。此计算对完整的 \(G_{K,S}\) 成立，也允许野素处分歧。

在第三步，障碍落入 \(V_3=H^1_S(K,\mathbf F_p)^{(-3)}\)，负号是对函数用逆共轭作用的约定。到唯一野素的限制核嵌入 \((A^{(3)})^\vee=0\)。当地的对应特征维数为一：把系数换成 \(\mu_p\) 后是 \(K_p^\times/K_p^{\times p}\) 的 \(\omega^{-2}\) 分量；由主单位对数，非 \(0,1\) 权均恰一维。故 \(\dim V_3\le1\)。

尖点 \(L\) 的第三障碍在 \(V_3\) 中非零。由 \(J_s[\pi^3](K)=J_s[\pi^3]\) 可选相容且纯算术权的挠点 \(P_3\)，满足 \(\pi^2P_3=L\)。它的首层 Kummer 障碍是在 \(\pi^4\) 核中继续除 \(L\) 的障碍。取 \(z=1+\lambda^3\)，则 \(z\) 在 \(p\) 处是单位，由 Greenberg 的主理想公式，\(\rho_s((z))=z^{T_s}\)。因 \(\sigma_a^{-1}\lambda\equiv a^{-1}\lambda\bmod\lambda^2\)，
\[
 \rho_s((z))\equiv1+t_3\lambda^3\bmod\lambda^4 .
\]
(4) 给 \(t_3\ne0\bmod p\)，故 \(G_{K,S}\) 中此 Artin 元在第四层非平凡。具体地对 \(\pi P_4=P_3\)，\((\rho_s((z))-1)P_4\) 是非零尖点。于是 \(L\) 的障碍生成 \(V_3\)。对原来的 \(Y\)，减去某个 \(kL\) 即得 \(Y-kL\in\pi^3J_s(K)^\wedge_p\)。

若原两列的本原组合 \(D\) 在全局自由商可除 \(p^{H-1}\)，由 \(H\ge3\) 和当地至少 \(p^{H-1}\) 可除，仍有 \(D=p^{H-1}Y\) 的真等式，可取同一几何等型分量的 \(Y\)。再减 \(kL\) 不改变这个等式。现在在 \(D\) 有非零读数的一侧用 (3) 的 \(k=3\)，如第 3 节得到矛盾。故两指数均至多 \(H-2\)。由原两列当地的 \(H-1\) 层，饱和后给两条当地 \(p\) 可除的独立类。一条当地深至 \(p^{H+2}\) 的本原类直接由既证的同侧非零深点得到。普通子域类群的二维结论由同一几何特征的分次单射、三次杯积消去以及从 \(K\) 到 \(F\) 的迹给出。此处两列的初始保证是 \(H-1\)，所以所证的是两条当地 \(p\) 可除的类。

## 5. 第九层只须在同一颗标记素上除开

仍设 \(s^2+s+1=0\)，这次只要求 \(p\nmid B_{p-9}\)。则 \(1+s^9-(1+s)^9=3\)，(4) 给 \(t_9\in\mathbf Z_p^\times\)。记 \(V_d=H^1_S(K,\mathbf F_p)^{(-d)}\)，扭为 \(\mu_p\) 系数后为 \(1-d\) 权。

**全局到第八层。** 对任意 \(p\ge37\)，\(V_3\) 恰由尖点的第三层特征 \(\chi_{3,s}\) 生成。Kurihara 推论 3.8 给 \(A^{(-2)}=0\)，所以 \(S\)-Kummer 正合列在非平凡偶权 \(-2\) 上只剩一维全局单位线。由 Greenberg 和 Kurihara 命题 4.1，有 \(J_s(K)[p^\infty]=J_s[\pi^3]\)。若 \(\chi_{3,s}=0\)，尖点 \(L\) 的一个 \(\pi^2\) 原像还能在 \(K\) 再除 \(\pi\)，从而 \(K\) 含有一个阶理想 \((\pi^4)\) 的点，矛盾。这个证明也适用于 \(\chi_{3,s}\) 的野素限制为零的情形。因此可从 \(Y\) 减去 \(kL\)，得到在 \(K\) 可除 \(\pi^3\) 的有理点。[Kurihara，推论 3.8 与命题 4.1](https://www.numdam.org/item/CM_1992__81_2_223_0/)

第 4 节的几何计算消去 \(d=4,5,7,8\)。在 \(d=6\)，\(S\) 单位的 \(-5\) 权为零，因为实单位在偶权，单位根只有权一，唯一 \(p\) 上素的赋值项是平凡权。Herbrand 与 \(B_6=1/42\) 给 \(A^{(-5)}=0\)。所以 \(V_6=0\)。对 \(Y'=Y-kL\)，由纯权原像逐层得到
\[
                      Y'=\pi^8 R,\qquad R\in J_s(K)^\wedge_p
                      \text{ 的算术权为 }-8.                            \tag{5}
\]

**在侧素完成第九层。** 因 \(p\nmid B_{p-9}\)，Herbrand 给 \(A^{(9)}=0\)。像第 4 节一样限制到唯一野素，得 \(\dim V_9\le1\)。定义特征
\[
 \theta_9(g)=
 \frac{E_9\log\rho_s(g)}{E_9\zeta_p}\pmod p .
\]
分子在 \(\lambda^9\mathcal O\) 内：这是因为 \(E_9\) 保持整格，且 \(\lambda^j/\lambda^{j+1}\) 对 \(0\le j<9\) 的权均不是九。纯 \(\omega^9\) 空间在 \(K_p\) 中为一维，故比值在 \(\mathbf Z_p\) 中。(2) 给分母的精确深度。对数使 \(\theta_9\) 加法，在 \(\Delta\) 共轭下其函数权为 \(-9\)，故 \(\theta_9\in V_9\)。取 \(z=1+\lambda^9\)，主理想公式给 \(\rho_s((z))\equiv1+t_9\lambda^9\bmod\lambda^{10}\)，所以 \(\theta_9((z))\ne0\)。于是 \(V_9=\mathbf F_p\theta_9\)。

若 \(D=p^{H-1}Y\) 且在某侧读数非零，对该侧每个 \(q\mid C_i\)，\(D\) 的非零尖点约化要求 \(v_\lambda(\rho_s(\mathfrak q(q))-1)\ge e(H-1)+1\)。特别是 \(\theta_9(\mathrm{Frob}_{\mathfrak q(q)})=0\)，因为 \(E_9\) 保持该理想且右边超过九。取这侧 (3) 在 \(k=9\) 给出的标记素。\(\partial_\pi R\) 是 \(V_9\) 中的特征，因而也在该素的 Frobenius 为零。这个特征在该处不分歧，故在整个分解群上为零。于是 (5) 在 \(K_{\mathfrak q(q)}\) 可再除一层，\(D=p^{H-1}Y'\) 在同一 \(\mathbf F_q\) 可除 \(\pi^{e(H-1)+9}\)。尖点非零要求 Frobenius 深度至少为 \(e(H-1)+10\)，与 (3) 矛盾。由此恢复第 4 节的两个 Smith 指数界与二维子域杯积商界。

**除去 Bernoulli 条件后的普通类群结论。** 尚有 \(p\mid B_{p-3},B_{p-9}\) 同时成立的分支。Herbrand–Ribet 定理此时分别给出非零普通类群分量 \(A^{(3)},A^{(9)}\)。对 \(p\ge37\)，两个权互异，且都在 \(\langle\sigma_s\rangle\) 下不变。普通理想类的迹与延拓给 \(\mathrm{Cl}(F)/p\simeq A^{\langle\sigma_s\rangle}\)，故在此分支普通类群模 \(p\) 亦至少二维。结合两种整除条件下的杯积商界，即证明开头不带 Bernoulli 限制的必要条件。双重整除这一步给的是普通类群本身的秩。[Ribet，Herbrand 定理的逆](https://math.berkeley.edu/~ribet/Articles/invent_34.pdf)

第一情形下，经典 Kummer–Mirimanoff 必要条件已要求 \(p\mid B_{p-3},B_{p-9}\)，同样给这两个不同的子域分量。因此对 \(p\ge37,\ p\equiv1\bmod3\)，只要 \(F\) 的普通 \(p\) 类群是循环群（允许平凡），两种情形均排除。[Mirimanoff 1905 年原文](https://doi.org/10.1515/crll.1905.128.45) · [经典必要条件的明确陈述，第 155 页](https://projecteuclid.org/journals/tokyo-journal-of-mathematics/volume-1/issue-1/Some-Criteria-for-the-First-Case-of-Fermats-Last-Theorem/10.3836/tjm/1270216598.pdf#page=7)

## 6. 三循环商第二条类在当地再除一个 \(p\) 的判据

沿用特殊商的几何投影 \(h\)。取六排列中的一对对称和，并按野素读数校正，得 \(D_+\) 在当地可除 \(p^{2H}\)，且在两侧尖点读数相同、非零。另取 \(D_-\) 使两侧读数不同。两列均作 \(h\) 投影。因为三循环商的唯一野素读数正比两侧之差，\(D_-\) 落在第 \(H\) 层形式群，而在当地的整 \(p\) 深度恰为 \(H-1\)。这两列在两侧的读数满秩。设 \(U\) 是它们在有理无挠 \(p\) 进格 \(\Gamma\) 中的张成，\(B\) 为饱和。下文先假定已得 \(p^{H-2}B\subset U\)。第 4、5 节任一 Bernoulli 条件或两侧都有 \(v_p(q_i^{p-1}-1)\le H-1\) 均足够。若进一步 \(\dim\mathrm{Cl}(K)/p=2\)，则 \(B/pB\) 已给整个模 \(p\) 局部化核 \(W\)。[两行矩阵、二阶对称和及当地对数格](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

**有理点的一次局部计算。** 令 \(V_0\) 为整 Picard 李代数，\(\Lambda=\log J_s(\mathbf Q_p)^\wedge_p\subset V_0\)。已知 \([V_0:\Lambda]=p\)，且 \(\log P^j=p^j V_0\) 对 \(j\ge1\) 成立。在 \(\Lambda/p\Lambda\) 中置
\[
 {\cal L}=pV_0/p\Lambda,\qquad I=(\log\Gamma+p\Lambda)/p\Lambda .
\]
则 \(\dim{\cal L}=1\)。若 \({\cal L}\subset I\)，则 \(B/pB\) 的每一类都有当地可除 \(p^2\) 的有理代表。判据只须找出一个有理点 \(Q\in P^1\) 满足
\[
               \langle\omega_*,p^{-1}\log Q\bmod p\rangle\ne0.        \tag{6}
\]
对一个已知的 \(Q\)，(6) 只用其在整 Picard 群模 \(p^2\) 的取值。反过来，若 \({\cal L}\subset I\)，从有理 \(p\) 进完成取一个映至非零生成元的点，选同余模 \(p^2\) 的有理代表。在当地它与 \(P^1\) 元素仅差有理尖点挠点以及可能的素于 \(p\) 的分量。扣除尖点、必要时乘以素于 \(p\) 的整数（整模型有 \(2J_s(\mathbf Q_p)\subset P\)），得到满足 (6) 的有理点。故有理点存在性与这条线的包含等价。

证明中，\(p^{H-2}B\subset U,\ \log U\subset p^H V_0\) 给 \(\log B\subset p^2V_0\subset p\Lambda\)。在无挠格对应下，\(W=\ker(\Gamma/p\to\Lambda/p)\)。一个 \(X\in\Gamma\) 代表的核类可由模 \(p^2\) 的核提升，当且仅当
\[
            \partial[X]=(\log X)/p\bmod\big(\log\Gamma+p\Lambda\big)=0.
\]
确实另一代表为 \(X+pQ\)，调整后当地对数可除 \(p^2\) 正好是此条件。有理、当地公有的尖点线将自由格中的代表校准为群中的真 \(p^2\) 倍。对 \(X\in B\)，\(\partial[X]\) 只可能来自 \({\cal L}\)。在模 \(p^2\) 层面发现一个 (6) 中的点，因此足够同时校准整张平面。[无挠格与原群局部化核的对应](FERMAT_TWO_INDEPENDENT_SIDE_ROWS_AND_LOCALIZATION_KERNEL.md)

**一个商格指数的充要式。** 写 \(D_+=p^{b_+}R_+\)，在 \(\Gamma\) 中取本原 \(R_+\)，故 \(b_+\le H-2\)。定义 \(c_-\) 为 \(D_-\) 在秩一自由格 \(B/\mathbf Z_pR_+\) 中的精确 \(p\) 深度。投影 \(p^{H-2}B\subset U\) 给 \(0\le c_-\le H-2\)。选 \(B\) 的基 \((R_+,R_-)\)，使 \(D_-=uR_++p^{c_-}R_-\)。\(\log R_+\in p^{H+2}\Lambda\)，而 \(\log D_-\) 的 \(\Lambda\) 深度恰为 \(H-1\)。故 \(\log R_-\) 的 \(\Lambda\) 深度精确为 \(H-1-c_-\)。若 \(c_-=H-2\)，其一次除法读数 \((\log R_-)/p\bmod p\Lambda\) 正是 \({\cal L}\) 的非零生成元。因此
\[
 \text{\(B/pB\) 的每一类都有当地 \(p^2\) 可除的有理代表}
 \quad\Longleftrightarrow\quad
             c_-\le H-3\quad\text{或}\quad{\cal L}\subset I.           \tag{7}
\]
此处允许以 \(p\Gamma\) 中的点校正本原代表。只考察 \(B\) 内的固定代表会遗漏 (7) 的第二种情形。标准的 Gross–Rohrlich 二次点迹在两种三循环参数下都不能供给 (6)：原两个费马点分别被几何三循环固定，其迹的非挠类位于几何特征一，而 \({\cal L}\) 在几何特征 \(h\)。后一点也由 \(D_-\) 的非零野素读数与六点的 \(h\) 投影得出。具体说，\(p^{1-H}\log D_-\) 给 \(pV_0/p\Lambda\) 的一个非零生成元，即可看出这条线的几何特征。[二次点迹的几何特征，第 2 节](FERMAT_CYCLIC_PERMUTATION_QUOTIENT_AND_RANK_GROWTH.md)

**直接从原整数检查。** 写 \(t_0=v_p(a^{p-1}-1)\)。若 \(t_0<H\)，则两侧线性根和非线性余因子的整对数赋值均为 \(t_0-1\)。故每侧各有素 \(q_i\) 满足 \(v_p(q_i^{p-1}-1)\le t_0-1\)，本原非零读数给全局 Smith 指数至多 \(t_0-2\)。两列在当地至少可除 \(p^{H-1}\)，所以整张饱和平面在当地可除 \(p^{H+1-t_0}\)，至少两层。这只需一次模 \(p^H\) 的整数幂运算，也不要求第 4、5 节的 Bernoulli 条件。[每侧精确赋值的公式 (3)](FERMAT_TWO_INDEPENDENT_SIDE_ROWS_AND_LOCALIZATION_KERNEL.md)

另外，在 \(p\nmid B_{p-3}\) 或 \(p\nmid B_{p-9}\) 时，对 \(a,b\) 的每一侧独立作以下检查：或者存在 \(q_i\mid i\) 满足 \(v_p(q_i^{p-1}-1)\le H-2\)，或者 \(C_i\) 是整数 \(p\) 次幂。若两侧均通过，则两 Smith 指数至多 \(H-3\)，亦给两条深类。第一种由有理范数直接检测。第二种使 (3) 中所有 \(m_q\) 都被 \(p\) 整除，因此对相应 \(k=3\) 或 \(9\) 可选 \(q\mid C_i\) 满足 \(v_\lambda(\rho_s(\mathfrak q(q))-1)\le(H-2)e+k\)。若有该侧非零读数的本原 \(D=p^{H-2}Y\)，第 4 节的三层除法或第 5 节的八层全局、末层局部除法仍适用，因为 \(H-2\ge1\)、整 \(p\) 倍杀掉了尖点，且 \((H-2)e+1>9\)。这与改进后的标记素界矛盾。已知 \(C_i\) 时，第二种只须检验整数 \(p\) 次根。
