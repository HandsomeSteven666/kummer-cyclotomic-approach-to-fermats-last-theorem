# 原素支撑上的范数开根与中间两个理想的圆分单位符号

在第二情形的每个深度 \(h=v_p(c)\ge3\)，同一族实圆分单位在原中心根理想 \(J_0\) 和余因子 \(H_0\) 上的带权读数分别有精确赋值 \(ph-3\) 与 \(h-1\)。在它们的乘积上，每颗素只取整数根指定的上层分支，另一族单位的读数恰有赋值 \(h-2\)。三个首项由同一个整数剩余 \((c/p^h)/a\) 给定，见 (25)、(30)。另在 \(h=3\)，(5)、(13) 判定两侧范数在给定素支撑上能作多少次局部开根。

设 \(p\ge11\) 为素数，\(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(h=v_p(c)=3\)。在 \(K=\mathbb Q(\xi)\)、\(F=\mathbb Q(\eta)\) 中取 \(\eta^p=\xi=\zeta_p\)，写 \(e=p-1\)，\(\lambda=1-\xi,\ \pi=1-\eta\)。以 \(k=K_\lambda,\ f=F_\wp\) 表示两个在 \(p\) 处的完备化，\(N\) 表示从第二层到底层的范数，\(\sigma\eta=\xi\eta\)，\(D=\sigma-1\)。整数 \(p\) 的赋值规范为一。以下的“支撑”指分式主理想的所有零点和极点。

取 \(d=a,b\)，令 \(A_d=d+\xi c\)，\((A_d)=J_d^p\)，\(S_d\) 为 \(NJ_d\) 的有理素支撑，\(S=S_a\cup S_b\)。对 \(\Delta=\operatorname{Gal}(F/\mathbb Q)_{\mathrm{tors},\,p'}\) 用 \(\delta_j\) 表示 \(\delta_j(\xi)=\xi^j\) 的阶素于 \(p\) 的提升，\(\omega(j)\) 为 Teichmüller 提升。选 \(N_0\) 使 \(p^{N_0}\) 消去 \(\mathrm{Cl}(F)\) 的 \(p\) 部。固定准备检验的最高次数 \(r\ge1\)，取 \(M\ge\max(N_0,r+2)\)。写
\[
 \mathcal T=\sum_{j=1}^{p-1}t_j\delta_j,\qquad
 t_j\equiv \omega(j)^{-1}\pmod {p^M},\quad
 t_1=1,\quad t_{p-j}=-t_j,\qquad
 P_d^p=A_d^{\mathcal T},\quad P_d\in1+\lambda^2O_k.                 \tag{1}
\]
根 \(P_d\) 是唯一的整体元。取任意 \(M\ge\max(N_0,7)\) 即可固定本文深度四和五的全部比较。前稿已证明，有整体 \(X_d\) 支撑在 \(S_d\) 上且 \(NX_d=P_d\)。在 \(L=F^\Delta\) 置 \(b_0=N_{F/L}(1-\eta),\ b_i=\sigma^i b_0\)，以及 \(U=\prod_{i=0}^{p-1}(b_i/b_0)^{p-1-i}\)。用 \(\chi=\chi_{U,\wp}\) 记 \(f\) 在 \(U\) 上取值的加法 \(p\) 次 Hilbert 字符，采用算术互反。前稿的首项等式给出
\[
 \chi(X_a)=T,\qquad \chi(X_b)=-T,\qquad
             T=(c/p^3)/a\ \bmod p\ne0.                              \tag{2}
\]
同一等式适用于每一个相应支撑上的范数原像。整体有 \(NU=1\)、\(\sigma U/U=p\) 模 \(F^{\times p}\)。[范数原像存在性、互反方向及首项，式 (18)–(24)](FERMAT_UNRAMIFIED_GRID_AND_CYCLIC_TRANSFER_ON_ORIGINAL_SIDES.md)

## 1. 支撑和任意有限次局部开根的充要条件

给定整数 \(x,y\)，置 \(P=P_a^xP_b^y\)。设 \(S'\) 是包含 \(S\) 的有限有理素集。称素数 \(\ell\) 满足 \((*)\)，若
\[
       \ell\equiv1\bmod p^2,\qquad p^{(\ell-1)/p}\not\equiv1\bmod\ell .
                                                                    \tag{3}
\]
对 \(1\le m\le r\)，存在整体数 \(X\in F^\times\) 同时满足
\[
              NX=P,\qquad \operatorname{supp}(X)\subseteq S',
                    \qquad X\in f^{\times p^m}                      \tag{4}
\]
的充要条件是
\[
 \boxed{\qquad P\in (N_{f/k}f^\times)^{p^m},\qquad
      x\equiv y\bmod p\quad\text{或}\quad S'\text{ 含有一颗满足 }(*)\text{ 的素。}\qquad}       \tag{5}
\]
在 (3) 的选择上可以预先指定任一颗合格素。若只考察单侧 \(P_a^x\)，原素集可缩为 \(S_a\)，对 \(P_b^y\) 对称。证明也允许 \(S'\) 含 \(p\)，因为 \(P\) 在 \(p\) 是单位而 \(F\) 在此只有一处。所有原侧素都使 \(p\) 成为剩余 \(p\) 次幂，故均不满足 (3)。

### 局部范数一群

用加法记 \(p\) 进完备的局部单位群。记
\[
 E_\omega=e^{-1}\sum_{j=1}^{e}\omega(j)^{-1}\delta_j,\quad
 \mathcal H=\ker\!\left(N:E_\omega\widehat{O_f^\times}\longrightarrow
                                      E_\omega\widehat{O_k^\times}\right),
 \quad \mathcal H_0=\mathcal H/\mu_p .                              \tag{6}
\]
帽号表示取模各 \(p^n\) 次幂的逆极限，因而去掉了素于 \(p\) 的有限单位根。\(N\eta=\xi\)，故核中的全部挠元恰为 \(\mu_p\)。\(\mathcal H_0\) 是 \(R=\mathbb Z_p[s]/(\Phi_p(s))\) 上的秩一自由模，\(s\) 作用为 \(\sigma\)。事实上 \(1+\sigma+\cdots+\sigma^{p-1}\) 杀掉 \(\mathcal H\)。对深层单位取对数、再张量 \(\mathbb Q_p\)，局部正规基定理给出 \(f\) 的正则表示。权一部分有维数 \(p\)，范数的像维数为一，核维数为 \(e\)。\(R\) 是以 \(D=s-1\) 为均匀化元的离散赋值环，且 \(R[1/p]\) 为域。有限生成模 \(\mathcal H_0\) 无 \(\mathbb Z_p\) 挠，故也无 \(R\) 挠，上述维数给出秩一。

字符 \(\chi\) 杀掉 \(k^\times\) 在 \(f^\times\) 的像，因为 \(NU=1\) 且 Hilbert 配对满足范数的投影公式。它只读 \(E_\omega\) 分量，因为 \(U\) 被 \(\Delta\) 固定而 \(\mu_p\) 权重为一。又因 \(\sigma^{-1}[U]-[U]=-[p]\)，对 \(z\in\mathcal H\) 有 \(\chi(Dz)=-\chi_{p,\wp}(z)=0\)，最后一步使用 \(p\in k\) 和 \(Nz=1\)。取 \(u_a\in k\) 使 \(u_a^p=P_a\)，该根的存在也由下文 (11) 得到。于是
\[
 h_a=E_\omega(X_a/u_a)\in\mathcal H,\qquad \chi(h_a)=T .
\]
字符在 \(\mu_p\) 上为零，因为 \(\mu_p\subset f^{\times p}\)。从 \(R/DR=\mathbb F_p\) 得到
\[
    \ker(\chi:\mathcal H_0\to\mathbb F_p)=D\mathcal H_0,\quad
    \mathcal H_0=R\overline h_a,\quad
    D\mathcal H_0=R\,\overline{E_\omega(DX_a)} .                    \tag{7}
\]
这里 \(DX_a\) 指整体数 \(\sigma X_a/X_a\)，其范数为一且只用 \(S_a\)。取 \(\mathbb Z[\Delta,\sigma]\) 的整数组合可逼近 (7) 中的任意系数到任意有限 \(p\) 进精度。剩余挠元可由整体的 \(\xi\) 的幂精确调整，其范数也为一。特别地，(7) 描述了所有有限精度下可实现的修正，而非只描述模 \(p\) 的首位。对称地也可用 \(X_b\)。

### 指定一颗额外素

若预给满足 (3) 的 \(\ell\)，取 \(\mathfrak L\mid\mathfrak l\mid\ell\) 分别为 \(F,K\) 中的素，并置 \(\mathfrak A=\mathfrak L^{\mathcal T}\)。\(\mathrm{Cl}(F)\{p\}_\omega=0\)，而 \(\mathcal T\equiv eE_\omega\bmod p^M\)，故可取 \(p\nmid n\) 和 \(z\in F^\times\) 使 \((z)=\mathfrak A^n\)。该类群分量的消失由底层 Stickelberger 消去和 \(F/K\) 的唯一分歧素给出。令
\[
                G=D(z/\bar z).
\]
它是只支撑在 \(\ell\) 上的整体范数一元。每个 \(\delta_j\mathfrak l\) 上只有相邻的两支，其重数在 \(\delta_j\mathfrak L,\sigma\delta_j\mathfrak L\) 分别为 \(-2nt_j,+2nt_j\)。以 \(\xi\) 为底记有理 \(p\) 的加法剩余符号为 \([p]_{\mathfrak l}\)，则前稿 (22) 的整体互反给
\[
       \chi(G)=\sum_j2nt_jj[p]_{\mathfrak l}
                      =2ne[p]_{\mathfrak l}\ne0\pmod p .             \tag{8}
\]
所以 \(\overline{E_\omega G}\) 自身生成整个 \(R\)-格 \(\mathcal H_0\)。在已经选好原像的前提下，可只在这一颗额外有理素上调整除子。使用它的多个 \(\sigma\) 共轭时，该素的上方可能用到多于两支。[所用类群分量与加权赋值公式](FERMAT_UNRAMIFIED_GRID_AND_CYCLIC_TRANSFER_ON_ORIGINAL_SIDES.md)

### 从局部格回到精确的整体范数

要沿用 (7) 的单个权重，须先处理其余权重。取 \(B\in\mathbb Z[\Delta]\) 为 \(E_\omega\bmod p^M\) 的任一整数代表，则 \((1-B)\mathcal T/p^M\) 属于整群环，且系数和为零。令 \(Q_d=A_d^{(1-B)\mathcal T/p^M}\)。由系数和为零以及 \(A_{d,j}/d\in1+p^3 O_k\)，\(Q_d\) 是主单位且属于 \(1+\lambda^2O_k\)。同一群上 \(p\) 次幂映射单射，故 (1) 给
\[
       P_d^{1-B}=Q_d^{p^{M-1}},\qquad
       X_d'=X_d^B Q_d^{p^{M-2}},\qquad
       NX'_d=P_d,\qquad [X_d']_{p^m}=E_\omega[X_d]_{p^m}.           \tag{9}
\]
最后的幂类既可在整体取，也可在当地取。\(Q_d\) 仅使用 \(S_d\)，且 \(X'_d\) 仍满足 (2)。下文用 \(X_a',X_b'\) 作起始原像。

必要性方面，若 (4) 成立，取局部根后再取范数即有 (5) 第一项。对没有 (3) 型素的 \(S'\)，前稿式 (22) 给出 \(\chi(X)=(x-y)T\)，故须 \(x\equiv y\bmod p\)。充分性方面，(5) 第一项给出 \(Y_*\in f^{\times p^m}\) 且 \(NY_*=P\)。令 \(X_0=(X_a')^x(X_b')^y\)。则 \(E_\omega(X_0/Y_*)\in\mathcal H\)，其字符值为 \((x-y)T\)。值为零时，用 (7) 的整体范数一元及 \(\xi\) 逼近其逆，值非零时用 (8) 及 \(\xi\)。具体地可在模 \(p^m\) 的单位幂类中逼近，取整数多项式代替 \(R\) 系数，取 \(B\) 代替投影。每一因子的整体范数仍严格等于一。式 (9) 已消去其他权重，\(Y_*\) 在整个当地幂类中为零。因此修正后的 \(X\) 满足 (4)，证毕。这里用到的互反性质可参看 [Milne，Class Field Theory，第 III 章及第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)。
## 2. 两个原整数决定可开根的系数比

置 \(t=c/a,\ t'=c/b\)，取收敛于 \(p\mathbb Z_p\) 上的级数和一个局部常数
\[
 G(Z)=\sum_{n\ge1,\ p\nmid n}\frac{(-1)^{n-1}\omega(n)}{n}Z^n,
 \qquad \rho=-G(t')/G(t)\in\mathbb Z_p^\times .
                                                                    \tag{10}
\]
两项的赋值都是 \(h\)。由整数等式和奇素数的提升指数公式，\(v_p(a+b)=ph-1\)，故 \(t'=-t(1+O(p^{ph-1}))\)。前两项 \(G(Z)=Z-\omega(2)Z^2/2+O(Z^3)\) 给出
\[
             \rho=1+\omega(2)c/a+O(p^{2h}),\qquad v_p(\rho-1)=h.     \tag{11}
\]
这里及下文继续在 \(h=3\) 使用整体结论。保留 \(h\) 是为了看清各个局部赋值的来源。

令 \(g=\sum_j\omega(j)^{-1}\xi^j\)。\(\sum_j\omega(j)^{-1}=0\) 且 \(\sum_j j\omega(j)^{-1}\equiv e\bmod p\)，故 \(v_\lambda(g)=1\)。将 (1) 逐项取对数，利用 \(\sum_j\omega(j)^{-1}\xi^{nj}=\omega(n)g\) 对 \(p\nmid n\) 成立，而两组系数对 \(p\mid n\) 均给零，有
\[
 \log(P_a^x P_b^y)
    =\frac{g}{p}\bigl(xG(t)+yG(t')\bigr)
                    +p^{M+h-1}\lambda O_k .                         \tag{12}
\]
误差的额外 \(\lambda\) 来自 \(\sum_j(t_j-\omega(j)^{-1})=0\)。幂级数的所有保留分母都是 \(p\) 单位。\(k\) 中第一单位群为 \(\mu_p(1+\lambda^2O_k)\)，因为 \(\xi\) 生成第一层的剩余商。对数与指数在第二层互逆。因此 \(P\in1+\lambda^2O_k\) 是 \(k\) 中的 \(p^m\) 次幂，当且仅当 \(v_\lambda(\log P)\ge em+2\)。当 \(m\le r\)，(12) 表明，这又等价于 \(v_p(xG(t)+yG(t'))\ge m+2\)。成立时，对数除以 \(p^m\) 给出的根在 \(1+\lambda^pO_k\)。该层是 \(N_{f/k}f^\times\) 的子群，例如可把其元素开 \(p\) 次根所得的不分歧 Kummer 字符与单位 \(\xi\) 配对，再交换 Hilbert 符号。[临界层的剩余方程与范数证明](FERMAT_UNRAMIFIED_GRID_AND_CYCLIC_TRANSFER_ON_ORIGINAL_SIDES.md)

于是，\(h=3,\ 1\le m\le r\) 时，(4) 成立的全部整数对构成下列显式子格
\[
 \begin{array}{c|c|c}
 S' & \text{对 }(x,y)\text{ 的充要条件}&[\mathbb Z^2:\text{子格}]\\ \hline
 S'\text{ 无 }(*)\text{ 素} & x\equiv\rho y\bmod p^{\max(1,m-1)}
                                    &p^{\max(1,m-1)}\\
 S'\text{ 含 }(*)\text{ 素} & x\equiv\rho y\bmod p^{m-1}
                                    &p^{m-1}.
 \end{array}                                                        \tag{13}
\]
模 \(p^0\) 表示所有整数对。指数直接由 \((x,y)\mapsto x-\rho y\) 的有限商为满射得到。

* 对 \(P_a\)，只用原素时连一次根也不能开。加入任一预给的 (3) 型素后，恰可开一次根。即使允许任意素，第二次根也被 \(k\) 中的范数排除。
* 对 \(P_aP_b\)，只用 \(S\) 就能找到**同一个** \(X\) 使 \(NX=P_aP_b\) 且 \(X\in f^{\times p^4}\)。任何支撑上的原像均不属于 \(f^{\times p^5}\)。确实 \(v_p(1-\rho)=3\)，或直接在 (12) 中看到 \(v_\lambda(\log(P_aP_b))=5e+1\)。
* 任给精度 \(m\)，按 (1) 选择精度足够的整数投影，再取 \(y=1,\ x\equiv\rho\bmod p^{\max(1,m-1)}\)，即可只用原素达到这一次的要求。若固定同一个整群环指数而继续提高精度，其他权重会出现，见下一节。

## 3. 固定整数投影后，所有本原系数组合有同一有限上界

本节固定 (1) 的全部整数 \(t_j\)，允许的素支撑暂取任意。此时可对所有 \(m\) 判定，且上界来自 \(\mathcal T\) 同时作用的另一个奇权重。对 \(1\le s<e\) 的奇数记
\[
 \tau_s=\sum_jt_j\omega(j)^s,\quad
 g_s=\sum_j\omega(j)^{-s}\xi^j,\quad
 G_s(Z)=\sum_{n\ge1,\ p\nmid n}(-1)^{n-1}\omega(n)^s Z^n/n,\quad
 \rho_s=-G_s(t')/G_s(t).
\]
略去 \(\tau_s=0\) 的项，置 \(k_s=v_p(\tau_s)\)。有 \(k_1=0\)，而其余保留的项均有 \(k_s\ge M\)。记 \(\rho_1=\rho\)。用 \((1-\lambda)^j\) 展开 \(g_s\)，低于 \(s\) 次的系数都被 \(p\) 整除，第 \(s\) 次系数为 \((-1)^{s+1}/s!\bmod p\)，故 \(v_\lambda g_s=s\)。在 (12) 不取近似，直接在所有权重作 Fourier 展开，得到
\[
 \log(P_a^xP_b^y)=\frac1{ep}\sum_{s\ \mathrm{奇}}
                   \tau_s g_s G_s(t)(x-\rho_s y).                   \tag{14}
\]
偶权重因反对称性消失。不同非零项的 \(\lambda\) 赋值在模 \(e\) 下互异，因此最小项绝不能被其他项抵消。

每个 \(P_d\bar P_d=1\)。只要 \(P\) 在 \(k\) 有 \(p^m\) 次根，它在 \(1+\lambda^2 O_k\) 中的唯一根 \(u\) 也有 \(u\bar u=1\)。\(f/\mathbb Q_p\) 阿贝尔，故 \(u,\bar u\) 在 \(\operatorname{Gal}(f/k)\) 有相同的局部 Artin 像。这个像的平方为一，而群阶为奇素数，所以 \(u\) 是 \(f/k\) 的范数。因已有整体范数原像，任取一个当地的 \(p^m\) 次幂原像，与整体原像之商由局部 Hilbert 90 写为 \(\sigma z/z\)，在开子群 \(f^{\times p^m}\) 的精度以整体元逼近 \(z\) 即可。因此任意支撑上能达到的最高次数，恰由 \(k\) 的幂次判定给出。由 (14) 对非零整数对得到
\[
 m\ \le\ h-2+v_p(x-\rho_1y),\qquad
 m\ \le\ k_s+h-1+v_p(x-\rho_s y)\quad(s\ne1,\ \tau_s\ne0).        \tag{15}
\]
此处“能开 \(m\) 次根”指有一个整体范数原像属于 \(f^{\times p^m}\)。每一个 (15) 允许的 \(m\ge1\) 都能达到。

在所有 \(p\nmid\gcd(x,y)\) 的整数对中，任意支撑上可达到的**最大次数**为
\[
       B=\min_{s\ne1,\ \tau_s\ne0}
              \bigl(k_s+h-1+v_p(\rho_1-\rho_s)\bigr).               \tag{16}
\]
约定 \(v_p(0)=+\infty\)。确实，当 \(m>h-2\)，第一条件强迫 \(p\nmid y\)。若 \(m\) 超过 (16) 中一个有限项，第一条件使 \(x\) 比该项所容许的精度更接近 \(\rho_1 y\)，所以 \(v_p(x-\rho_s y)=v_p(\rho_1-\rho_s)\)，与第二条件冲突。反过来，令 \(y=1\)，取整数 \(x\) 充分接近 \(\rho_1\)，则每个 (15) 都允许 \(m=B\)。

式 (16) 一定有限。因为 \(t_j\) 是有理整数，\(\tau_{e-1}\) 是 \(\tau_1\) 在 \(\mathbb Q(\mu_e)\) 中的复共轭，亦非零。对各个 \(s\) 用 (11) 的展开得到 \(\rho_s=1+\omega(2)^s t+O(p^{2h})\)。对 \(s=e-1\) 和 \(s=1\) 的一次项相减，\(2^{-1}\not\equiv2\bmod p\)，故其差的赋值恰为 \(h\)。特别地 \(B\le k_{e-1}+2h-1\)。选择 (1) 的整数代表时，还可给 \(t_2,t_{p-2}\) 分别加减 \(u p^M\)，使 \(k_{e-1}=M\)。这是因为 \(\tau_{e-1}/p^M\bmod p\) 随 \(u\) 的增量系数为单位 \(2\omega(2)^{-1}\)。每个 \(s\ne1\) 都有 \(k_s\ge M,\ v_p(\rho_s-\rho_1)\ge h\)。对这样固定的一组整数，精确上界即
\[
                         B=M+2h-1=M+5.                              \tag{17}
\]
式 (13) 在其标明的范围内给原素支撑的精确结论。式 (16)–(17) 中最大次数的可达性允许改变原像的分母。

## 4. 三条原边全部权重的对数独立性

由假想整数解构造三个原元 \(\alpha_i\)。第一情形取 \(\alpha_i=j+\xi k\)，其中 \((i,j,k)\) 循环取值。第二情形取 \(a+\xi c,\ b+\xi c,\ (a+\xi b)/(1-\xi)\)。它们在 \(p\) 都是单位。三者的除子分别只用遗漏坐标的有理素，在每颗有理支撑素上只取 \(K\) 的一个一次标记。三个有理支撑非空且两两不交。非空性也可直接由范数看出。对相应坐标 \(u,v\)，设 \(H=\max(|u|,|v|)\)，则 \(H\ge2\)，否则由费马等式剩下的非零整数坐标不可能存在。两坐标同号时 \(|(u^p+v^p)/(u+v)|\ge H^{p-1}/2\)，异号时至少为 \(H^{p-1}\)。即使在第二情形中间一行再除以 \(p\)，范数也大于一。标记唯一性由 \(u+\xi v=0\) 指定 \(\xi\) 的剩余值及两坐标互素得到。[第一情形和第二情形的整数理想分解](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

固定 \(\overline{\mathbb Q}\hookrightarrow\overline{\mathbb Q}_p\)。对 \(0\le s<e\)，置 \(g_s=\sum_j\omega(j)^{-s}\xi^j\)，包括 \(g_0=-1\)。定义 \(3e\) 个 \(p\) 进数
\[
           C_{i,s}=g_s^{-1}\sum_{j=1}^{e}
                       \omega(j)^{-s}\log_p(\delta_j\alpha_i)
                        \ \in\mathbb Q_p .                            \tag{18}
\]
对数在局部单位根上取零。商在 \(\Delta\) 下不变。这 \(3e\) 个数在 \(\overline{\mathbb Q}\) 上**线性无关**。事实上 \(\delta_j\alpha_i\) 的 \(3e\) 个非空除子彼此支撑不交，因为同一行的不同共轭改变一次标记。若这些局部对数有有理关系，清分母后相应整体乘积的局部对数为零。它在 \(p\) 是单位，所以是单位根，取上述整体赋值便迫使所有系数为零。Brumer 的 \(p\) 进对数定理将这种有理线性无关提升为代数系数线性无关。须将输入放入对数的收敛范围时，统一取足够大的整数次幂即可。对三行各作可逆的代数 Fourier 变换，再乘以非零的代数常数 \(g_s^{-1}\)，即得所述结论。[Brumer，On the units of algebraic number fields](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

特别地，对第二情形的两侧，\(C_{a,1}=G(c/a),\ C_{b,1}=G(c/b)\)，其中用 \(a,b\) 表示该侧的首坐标。因此 (10) 的 \(\rho\) 是超越数，每个固定的非零整数对都有 \(v_p(x-\rho y)<\infty\)。对第一情形，任取一项 \(C_{i,s}\) 除全部 \(3e\) 项，所得包含 \(1\) 的 \(3e\) 个数仍在代数数域上线性无关。这给出了不同原边之间精确代数系数消去的限制；它本身不给有限同余的统一上界。

## 5. 中间一行的整数根固定了全部剩余标记

第二情形仍取 \(h=3\)。\(m_a^p=a+c,\ m_b^p=b+c\)，令
\[
 B_0=(m_a^p+\xi m_b^p)/(1-\xi),\qquad
 Y_0=(m_a+\eta m_b)/(1-\eta),\qquad N Y_0=B_0,\quad (B_0)=J_0H_0.
                                                                    \tag{19}
\]
对每个 \(q\mid NB_0\)，分子在唯一的 \(F\) 标记
\(\eta=u=-m_a/m_b\bmod q\) 为零，\(u\) 的阶恰为 \(p^2\)。标记上的重数正是 \(w_q=v_q(NB_0)\)。这里 \(q\nmid m_am_b\)，\(q\ne p\)。在 \(p\) 用 \(v_p(m_a^p+m_b^p)=v_p(a+b+2c)=3\) 得 \(v_p(m_a+m_b)=2\)。当地
\[
 Y_0=-m_b\left(1-\frac{m_a+m_b}{m_b\pi}\right).
\]
已知 \(b\in\mathbb Q_p^{\times p^3}\)，从 \(m_b^p=b+c\) 可得 \(m_b\in\mathbb Q_p^{\times p}\)。括号内修正项的赋值为 \(2-1/(pe)>1+1/e\)，故 \(Y_0\in f^{\times p}\)。

保留原来的 \(\xi=u^p\) 标记所定义的加法有理剩余字符 \(\Psi_I(z)=\sum_{q\mid NI}v_q(NI)[z]_{\mathfrak q}\)。对每个整数 \(n\ge1,\ p^2\nmid n\)，\(1-\eta^n\) 在 \(p\) 外为单位。在上述唯一标记其剩余恰为 \(1-u^n\)，因而对 \(Y_0\) 施加整体互反给出
\[
         \Psi_{J_0}(1-u^n)+\Psi_{H_0}(1-u^n)=0,\qquad u=-m_a/m_b .
                                                                    \tag{20}
\]
这整组等式在真实支撑上无需选择上层分支。此前对有理根的互反已给 \(\Psi_{(B_0)}(m_b)=0\)。故还可把 (20) 的输入换为非零整数 \(m_b^n-(-m_a)^n\)。它和 \(NB_0\) 互素，因为在每个标记上 \(u\) 的阶都是 \(p^2\)。取 \(n=p\)，在 \(J_0\) 的支撑有 \(c=0\bmod q\)，而 \(p(a+b)\) 是整数 \(p\) 次幂，故特别得到
\[
                      \Psi_{H_0}(a+b+2c)=\Psi_{J_0}(p).              \tag{21}
\]
它把原中心根理想上底数 \(p\) 的读数移到了同一行的余因子和一个显式整数上。[中间分解及 \(\Psi_{(B_0)}(m_b)\)，第 2–3 节](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

第一情形也能保留整数指定的分支，并算出对应于 (20) 右边的常数。在遗漏 \(i\) 的一行，设 \(M_i^p=j+k,\ B_i=M_k^p+\xi M_j^p,\ Y_i=M_k+\eta M_j\)，则 \(NY_i=B_i,\ (B_i)=I_iH_i\)。置 \(u=-M_k/M_j\)。取 \(1\le d<p^2\) 代表 \(M_k/M_j\bmod p^2\)。因 \(M_j,M_k\) 都是 \(\mathbb Q_p\) 的 \(p^2\) 次幂，\(d\) 即其比值模 \(p\) 的 Teichmüller 代表模 \(p^2\)，且 \(d\ne-1\bmod p\)。\(Y_i/(d+\eta)\) 在 \(p\) 是 \(M_j\) 乘以 \(1+p^2O_f\) 的元素，因而属于 \(f^{\times p}\)。对 \(1-\eta^n\) 用同一个全局符号，可得全部 \(p^2-1\) 个读数
\[
 \Psi_{I_i}(1-u^n)+\Psi_{H_i}(1-u^n)
   =\sum_{\ell^v\parallel\Phi_{p^2}(-d)}
         v\, [\,1-(-d)^n\,]_{\xi=(-d)^p\bmod\ell},
          \qquad 1\le n<p^2.                                        \tag{22}
\]
右边的每颗素都异于 \(p\)，\(-d\bmod\ell\) 的阶为 \(p^2\)。这是整体数 \(d+\eta\) 的全部带重数标记，来自其有理范数 \(\Phi_{p^2}(-d)\)。特别地，当两个整数根模 \(p\) 相等时，\(d=1\) 且该范数为一，全行读数为零。式 (20)、(22) 所给的是每行原理想和余因子之和；要把它们与单边的非零值构成矛盾，仍须控制同一批素在某个单独理想上的贡献。

## 6. 对每个深度 \(h\ge3\)，中间整数因子的首次非零读数

本节放宽为任意 \(h=v_p(c)\ge3\)。仍用 (19) 的整数和唯一标记，取相容的 \(\eta_t=\zeta_{p^t}\)，\(\eta_2=\eta\)，\(F_t=\mathbb Q(\eta_t)\)。对 \(p\nmid j,\ t\ge2\)，定义实圆分单位
\[
 W_{j,t}=(1+\eta_t^j)^2/\eta_t^j,\qquad
 V_{j,t}=\sigma W_{j,t}/W_{j,t},\qquad \sigma\eta_t=\eta_t^{\,1+p}.
                                                                    \tag{23}
\]
它们均为整体单位，因为 \(\Phi_{p^t}(-1)=1\)。两族从 \(t+1\) 到 \(t\) 的范数分别为 \(W_{j,t},V_{j,t}\)，直接对 \(1+\eta_{t+1}^j,\eta_{t+1}^j\) 取范数即得。

对 \(q\mid NB_0\)，取由 \(\eta_2=u=-m_a/m_b\bmod q\) 唯一指定的 \(\mathfrak Q_q\)。取遍 \(F_t\) 中位于 \(\mathfrak Q_q\) 上的素 \(\mathfrak L\)，记剩余域基数为 \(Q\)，定义
\[
 C_{q,t}(j)=\sum_{\mathfrak L\mid\mathfrak Q_q}[V_{j,t}]_{\mathfrak L,t}
       \quad\bmod p^t,\qquad
  (\eta_t\bmod\mathfrak L)^{[v]_{\mathfrak L,t}}
                             =(v\bmod\mathfrak L)^{(Q-1)/p^t}.
                                                                    \tag{24}
\]
每个 \(q\) 的这些值随 \(t\) 相容，给 \(C_q(j)\in\mathbb Z_p\)。事实上从 \(p^{t+1}\) 约化到 \(p^t\) 对应于把单位根升至 \(p\) 次幂。对每个 \(\mathfrak L\)，将上方的 \(p^t\) 次剩余符号相乘，所得就是范数单位在 \(\mathfrak L\) 的 \(p^t\) 次剩余符号。分裂时这是各个剩余因子的乘积，惰性时来自有限域范数的几何级数指数。也可对 \(v\) 和当地均匀化元 \(q\) 用 Hilbert 符号的投影公式。此处允许 \(q\) 在 \(F_t/F_2\) 不完全分裂。

令 \(w_q=v_q(NB_0)\)，\(T_h=(c/p^h)/a\bmod p\)。在同一组由整数指定的标记上有
\[
 \boxed{\quad \sum_{q\mid NB_0} w_q C_q(j)
            \equiv p^{h-2}j^2T_h \pmod{p^{h-1}},\qquad p\nmid j .\quad}       \tag{25}
\]
左端的 \(p\) 赋值恰为 \(h-2\)。在 \(h=3\)，右端是原侧 (2) 的读数乘以 \(p j^2\)。这同时给出 \(J_0H_0\) 的一个**已知非零**的第二层值和两侧 \(J_a,J_b\) 首层值之间的等式。在更高深度，首次非零层随 \(h\) 增长。

证明。置 \(E=pe,\ A=(m_a+m_b)/m_b\)。从整数等式
\[
         m_a^p+m_b^p=2c+a+b,\qquad v_p(a+b)=ph-1
\]
及 \(m_a\equiv-m_b\bmod p\) 得 \(v_p(A)=h-1\)。展开 \((-m_b+(m_a+m_b))^p\) 的线性项得
\[
      S_h=A/p^{h-1}\equiv 2(c/p^h)/b=-2T_h\pmod p .                \tag{26}
\]
在 \(f\) 取 \(Z=\exp(p^{2-h}\log(1-A/\pi))\)。这里除幂之后对数的 \(\pi\) 赋值为 \(E-1>p\)，仍在指数收敛域。由 \(p/\pi^E\equiv-1\bmod\pi\)，有
\[
      Y_0=(-m_b)Z^{p^{h-2}},\qquad
      Z=1+S_h\pi^{E-1}+O(\pi^E).                                   \tag{27}
\]
在系数公式中用 \(S_h\) 的任一整数代表。上述 \(p/\pi^E\) 的剩余值由 \(\prod_{i\in(\mathbb Z/p^2)^\times}(1-\eta^i)\) 逐因子除以 \(\pi\) 得到。

在固定的 \(f\) 有
\[
        V_{j,2}=1+\tfrac{j^2}2\pi^{p+1}+O(\pi^{p+2}).
\]
确实 \(W_{j,2}=4+(1-\eta^j)^2/\eta^j=4+j^2\pi^2+O(\pi^3)\)，且 \(\sigma\pi=\pi+\pi^p+O(\pi^{p+1})\)。两式均可用有理整数系数的 \(\pi\) 级数展开，因此施加 \(\sigma-1\) 后高阶项的赋值至少增加 \(p-1\)。这两个首项的深度和为 \((p+1)+(E-1)=p^2\)。用加法记 \(\{v,z\}_{1,f}\) 为以 \(\xi\) 为底、算术互反取向的 \(p\) 次局部符号。若 \(v=1+\alpha,\ z=1+\beta\)，此处的临界层公式为
\[
 \{v,z\}_{1,f}
   =v_\pi(\alpha)\ \overline{\frac{\alpha\beta}{(1+\alpha)\lambda^p}},
 \qquad\text{因而}\qquad \{V_{j,2},Z\}_{1,f}=j^2S_h/2.              \tag{28}
\]
公式由 Steinberg 关系写为 \(-\{1+\alpha\beta/(1+\alpha),-\alpha(1+\beta)\}_{1,f}\)，再用不分歧 Artin–Schreier 剩余式。这里 \(\lambda/\pi^p\equiv1\bmod\pi\)。[临界层符号及取向的推导，式 (24) 后](FERMAT_UNRAMIFIED_GRID_AND_CYCLIC_TRANSFER_ON_ORIGINAL_SIDES.md)

取 \(t=h-1\)。在 \(F_t\) 的 \(p\) 处，\(V_{j,t}\) 与有理数 \(-m_b\) 的 \(p^t\) 次 Hilbert 符号为一。两输入均被复共轭固定，而复共轭在值域 \(\mu_{p^t}\) 上取逆。由 (27)，对 \(Y_0\) 的 \(p^t\) 次符号遂等于对 \(Z\) 的 \(p\) 次符号，作为 \(\mu_p\subset\mu_{p^t}\) 的值。将 \(V_{j,t}\) 取范数至 \(F_2\)，以投影公式和 (28) 计算，局部加法指数为 \(p^{t-1} j^2 S_h/2\)。所有非 \(p\) 处仅有 \(Y_0\) 的原除子贡献，且 \(q\ne p\) 上的延拓均不分歧，重数仍为 \(w_q\)。整体互反取负号，再用 (26)，即得 (25)。

式 (25) 逐素可算。可在 \(\mathbb F_q\) 中分解 \(X^{p^{t-2}}-u\)，对各不可约因子取 \(X\) 的剩余作 (24) 的底；各因子次数为 \(\operatorname{ord}_{p^t}(q)\)。例如若希望用某项整数约束排除第二情形，只须在 \(t=h-1\) 对一个 \(p\nmid j\) 从该约束推出整组和为零。单独知道较低层消失与 (25) 完全相容。目前缺少这样的同层整数约束。

## 7. 同一族圆分单位把原中心理想与余因子分别读到不同深度

保留全部整数重数，改从 \(K=F_1\) 中的标记 \(\mathfrak q\) 起算。令
\[
 D_{\mathfrak q,t}(j)=\sum_{\mathfrak L\mid\mathfrak q}
                    [W_{j,t}]_{\mathfrak L,t},\qquad
 D(I;j)=\sum_{\mathfrak q\mid I} v_{\mathfrak q}(I)
                  \lim_t D_{\mathfrak q,t}(j)\quad\in\mathbb Z_p.    \tag{29}
\]
在 \(t=1\) 也用 (23) 的 \(W_{j,1}\)。范数相容性同 (24)。对一个 \(I\)，这是在每颗底层标记上合计全部上方分支。对 \(F_2\) 中任一支 \(\mathfrak Q\mid\mathfrak q\) 也按 (24) 定义 \(C_{\mathfrak Q}(j)\)。有
\[
              \sum_{\mathfrak Q\mid\mathfrak q} C_{\mathfrak Q}(j)
                    =p\,\lim_tD_{\mathfrak q,t}(j).
\]
事实上 \([\sigma W]_{\mathfrak L,t}=(1+p)[W]_{\sigma^{-1}\mathfrak L,t}\)，因为 \(\sigma\) 在值域的作用是 \(1+p\) 次幂。遍加 \(\mathfrak L\) 再减去 \(W\) 的贡献，恰剩系数 \(p\)。

对任意 \(h\ge3,\ p\nmid j\)，两个**单独**的整数理想有
\[
 \boxed{\begin{aligned}
   D(J_0;j)&\equiv-\tfrac12 p^{ph-3}j^2T_h &&\pmod {p^{ph-2}},\\
   D(H_0;j)&\equiv\phantom{-\tfrac12}p^{h-1}j^2T_h &&\pmod {p^h}.
 \end{aligned}}                                                     \tag{30}
\]
因而在同一个字符上，两项的确切赋值分别是 \(ph-3\) 与 \(h-1\)。

先证一个局部到整体的计算。若 \(u,v\) 为互素整数且 \(p\nmid uv,\ H=v_p(u+v)\ge2\)，令
\[
 A=(u+\xi v)/\lambda,\qquad s_0=(u+v)/(v p^H)\bmod p .
\]
\(A\) 在 \(p\) 是单位，其他除子均可用 (29)。在 \(k\) 内写
\[
 A=(-v)Z_1^{p^{H-1}},\qquad
 Z_1=\exp\!\left(p^{1-H}\log\!\left(1-\frac{u+v}{v\lambda}\right)\right)
        =1+s_0\lambda^{e-1}+O(\lambda^e).
\]
这里 \(p/\lambda^e\equiv-1\bmod\lambda\)。\(W_{j,1}\) 除以有理 Teichmüller 单位 \(\omega(4)\) 之后，第一个非零系数为 \(j^2\lambda^2/4\)，因为 \(p\ge11\)。这个有理单位根在 \(k\) 是 \(p\) 次幂。深度和为 \(2+(e-1)=p\)，照 (28) 在 \(k\) 用同一临界层公式给 \(\{W_{j,1},Z_1\}_{1,k}=j^2s_0/2\)。在 \(F_H\)，实数对 \(W_{j,H},-v\) 的局部符号为一。将 \(W_{j,H}\) 取范数到 \(K\)，再对 \(A\) 用全局互反，得到
\[
                D((A);j)\equiv-p^{H-1}j^2s_0/2\pmod{p^H}.           \tag{31}
\]

先取 \(u=a,\ v=b\)。原费马等式的最低非零项直接给
\[
     H=ph-1,\qquad
     \frac{a+b}{bp^{ph-1}}\equiv
           -\left(\frac{c/p^h}{b}\right)^p=T_h\pmod p .
\]
因为 \((A)=J_0^p\)，(31) 除以 \(p\) 即得 (30) 第一行。再取 \(u=a+c,\ v=b+c\)，这是两个互素的整数 \(p\) 次幂，且 \(A=B_0\)。此时 \(H=h,\ s_0=-2T_h\)，得到 \(D(J_0H_0;j)\equiv p^{h-1}j^2T_h\bmod p^h\)。第一行在这个精度为零，便得第二行。

特别地，\(H_0\) 的确有一颗带原重数的标记素，在第 \(h\) 层对 \(W_{j,h}\) 的上方剩余符号总和有非零贡献。对 \(J_0\) 在第 \(ph-2\) 层有相同的逐素存在结论。两理想的有理支撑不交。另一方面，(25) 是在每个标记**只留整数指定的一支**后，于第 \(h-1\) 层对 \(V_{j,h-1}\) 得到的非零和。式 (25)、(30) 同时保留了原素的位置、重数及三者共同的非零系数 \(T_h\)。

## 8. 第一情形的每条原边与对应余因子的高阶同余

回到 \(p\nmid abc\)。沿用 (22) 的 \(I_i,H_i\)，写 \(s=a+b+c,\ H=v_p(s)\)。\(s\ne0\)，因为非零整数解中可将同号的两项移到同一侧，而其绝对值之和的 \(p\) 次幂严格大于各自 \(p\) 次幂之和。以往由原三行得到 \(H\ge4\)。以下公式只用 \(H\ge1\)。令
\[
 E_-=e^{-1}\sum_{\ell=1}^e\omega(\ell)\delta_\ell,\quad
 g_-=\sum_{\ell=1}^e\omega(\ell)\xi^\ell,\quad
 D_-(I)=e^{-1}\sum_{\ell=1}^e\omega(\ell)D(\delta_\ell I;1).
\]
这是 (29) 在输入理想上的 \(\omega^{-1}\) 权重。存在仅依赖 \(p\) 和上述规范的 \(\kappa\in\mathbb Z_p^\times,\ \kappa\equiv-1/2\bmod p\)，使每个 \(p\) 局部为单位的 \(z\in K^\times\) 满足
\[
                D_-((z))=\kappa\,E_-\log_p(z)/g_- .                \tag{32}
\]
事实上，在 (29) 各层用整体互反，主理想的值等于局部与 \(W_{1,t}\) 配对所得指数的相反数；范数相容给 \(k\) 单位上的连续 \(\mathbb Z_p\) 值同态。取 \(E_-\) 后，单位对数格是 \(g_-\mathbb Z_p\)。证明是第一单位群的挠元全属权一，第二单位群上对数互逆，\(\mathbb Q_p\) 中的系数乘 \(g_-\) 后恰在模 \(e\) 的 \(e-1\) 位出现，而 \(v_\lambda(g_-)=e-1\)。其首系数为 \(1\bmod p\)，由 (14) 前的展开和 \((p-2)!\equiv1\bmod p\) 得到。在 \(k\) 用 \(\exp(g_-)\) 配对 \(W_{1,1}\)，同 (31) 的临界层计算给 \(1/2\bmod p\)，取得 \(\kappa\) 的负号与单位性。

设 \((i,j,k)\) 为 \(a,b,c\) 的一种循环排序，\(r=-j/k\)，定义有限多项式 \(L(Z)=\sum_{n=1}^{p-1}\omega(n)^{-1} Z^n\)。则有
\[
 \begin{split}
 D_-(H_i)+(p+1)D_-(I_i)
    &\equiv -\kappa s\,
       \frac{j-k}{e j k(1-r^p)}L(r)\pmod{p^{2H}},\\
 H+1&\le v_p\big(D_-(H_i)+(p+1)D_-(I_i)\big)<+\infty .
 \end{split}                                                        \tag{33}
\]
若 \(b_i=v_p(j-k)+v_p(L(r))<H\)，式 (33) 的赋值精确为 \(H+b_i\)。

证明。由 \(B_i=s(1+\xi)-(k+\xi j)\)，取
\[
 R_i=\frac{B_i}{-\xi\bar A_i}
       =1-sF(\xi),\qquad F(X)=\frac{1+X}{k+jX}.
\]
复共轭在 \(D_-\) 的输入作用为 \(-1\)，故左边的理想组合是 \(D_-((R_i))\)。在 \(O_k\)，\(\log R_i=-sF(\xi)+p^{2H}O_k\)。\(E_-O_k=g_-\mathbb Z_p\)，投影并除以 \(g_-\) 保留误差精度。由
\[
 F(\xi)=\frac1j+\frac{j-k}{j(k+j\xi)},\qquad
 (k+j\xi)^{-1}=\frac{\sum_{n=0}^{p-1}r^n\xi^n}{k(1-r^p)}
\]
即得 (33) 第一式。此处 \(k^p+j^p=-i^p\) 保证 \(1-r^p\) 是 \(p\) 单位。模 \(p\) 的有限对数满足
\[
 L(r)\equiv\frac{1-r^p-(1-r)^p}{p}
       =\frac{-i^p-(s-i)^p}{p k^p}\equiv0\pmod p ;
\]
最左同余由二项系数给出，中间分子的赋值为 \(H+1\)。因而 (33) 左边至少被 \(p^{H+1}\) 整除。\(L(r)\) 本身也非零。除去因子 \(Z\) 后的多项式首末系数都是代数整数单位，有理根只能是 \(\pm1\)，而 \(j=\pm k\) 与非零本原解冲突。

最后证明 (33) 的上界确为有限。在任一 \(q\mid NI_i\) 上，\(H_i\) 与该有理支撑互素；对 \(R_i\)，原标记的赋值为 \(w=v_q(NI_i)>0\)，复共轭标记的赋值为 \(-pw\)，其余标记为零。将各个 \(\delta_\ell R_i\) 的整数幂相乘，若积为单位根，以上赋值就给所有指数向量 \((1-p\delta_{-1})n=0\)，故 \(n=0\)。这些数在 \(p\) 均为单位，于是其局部对数有理线性无关。与 (18) 相同的 Brumer 定理保证 \(E_-\log R_i\ne0\)。由 (32) 得证。这给每个实际余因子一项有限且非零的高阶偏差；通过 (33) 作统一排除，还需对所有允许的剩余比获得进一步的界。

后续的固定域迹公式已将 (25)、(30) 中的两个指定理想分别读出，并给出任意圆分层的奇次首项。第一情形的 (33) 可写成两个原坐标比之间的精确积分，在本原六次根分支得到三条偏差最小赋值的等式。若三条边的奇字符之间有精确线性关系，原坐标还须满足显式高度界。[固定域迹与整数理想，式 (2)、(10a)、(15)、(17)、(22)](FERMAT_SEPARATE_MARKED_IDEALS_AND_CYCLOTOMIC_TRACE.md)

## 有限复核

* 在 \(p=11,13,17,37,59\) 的第二情形局部点，直接在圆分整数环模 \(p^n\) 计算 \(P_a^{px}P_b^{py}\)。两种固定投影精度共检验 160 组组合，单侧和等系数乘积的底域幂次上限逐一为一和四，式 (17) 在 \(M=4,6\) 分别达到九和十一。
* 对七组真实圆分数完整分解有理范数，依整数指定的标记逐项核对 (20) 和 (22) 的整行符号。对六组中间因子另在模 \(p^2\) 验算 (28) 的取向。对 (25) 继续计算到 \(p^{h-1}\) 的三个例子包含剩余次数五的素。对 (31) 的六个整数样本包含剩余次数七、十一、十三、二十五的素；另在 \(q=101,251\) 分别验证第 7 节分支和与 \(pD_{\mathfrak q,t}\) 的等式。
* 在 \(p=11,13,17,37\) 的混合特征整数环独立展开 (27)、(28) 的两个临界首项。对 \(p=13,19,31,37,43\) 的第一情形局部点，三行均用乘法投影独立核对 (33) 的多项式式。这十五行均有 \(H=8\)、偏差赋值九。局部点和用于互反的整体圆分数各有明确输入；完整费马排除仍需要上述必要条件之间的整数矛盾。[复算程序](verify_fixed_cyclotomic_norm_powers.py)
