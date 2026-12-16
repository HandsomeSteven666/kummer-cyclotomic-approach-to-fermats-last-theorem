# 第二情形 Barlow 互补支撑的整体互反与合并分支

沿用双根提升中的 \(p\ge5\)、\(K=\mathbb Q(\zeta)\)、\(E=K(\omega)\)、\(r=\omega\zeta^k\)（\(k\ne0\)）。\(F\) 是两种 \(\omega\) 方向和全部非零相位的截线分裂域的合成，\([F:K]\) 与 \(p\) 互素，\(F/E\) 在 \(p\) 上不分歧。记
\[
 f_r(T)=(r-T)^p+(1-T)^p+T^p,\qquad
 \tau=\frac r{1+r},\qquad S_\theta=1+r-2\theta
\]
其中 \(\theta\) 取遍 \(f_r\) 的根，\(s=S_\tau=(1+r^2)/(1+r)\)。每个 \(S_\theta\) 都是全局单位，且 \(\prod_\theta S_\theta=-(1+r)^p\)。[分支双根稿，第 1 节](SECOND_CASE_BARLOW_BRANCH_KUMMER.md#1-每个分支的整单位及其乘积)

本页给出一条由实际整数全局范数推出的结论。整个互补支撑按原重数加权后，在第三个中点因子的开根扩张中 Artin 和为零。再求合并全部分支后这些开根测试对普通类群的限制。

## 1. 实际整数范数的射线类

假定有本原整数第二情形解 \(a^p+b^p+c^p=0\)，\(h=v_p(c)\ge2\)。按选定的中点将坐标排列为 \((A,B,C)=(a,b,c),(a,c,b)\) 或 \((b,c,a)\)。记三条线性和
\[
 U=A+C=m^p/\delta,\qquad V=B+C=v^p,\qquad W=A+B=n_0^p/\delta',
 \qquad\{\delta,\delta'\}=\{1,p\}.
\]
第一种排列取 \(\delta=1\)，其余取 \(\delta=p\)。\(m,v,n_0\) 为整数。置 \(R=U/V,\ S=W/V,\ T=C/V\)。由线性幂和 \(v_p(a+b)=ph-1\)，有
\[
 R_0=
 \begin{cases}-1,&\delta=1,\\0,&\delta=p,\end{cases}
 \qquad
 h_R=v_p(R-R_0)=
 \begin{cases}h,&\delta=1,\\ph-1,&\delta=p.\end{cases}
\]
在第一种排列，\(R+1=(a+b+2c)/(b+c)\)，故等号成立。\(h\ge2\) 及线性幂的推导见原稿。[整数第二情形的局部深度，第 8 节](LOCAL_POWER_FILTRATION.md) [Barlow 整数线性幂，第 1 节](FURTWANGLER_COFACTOR_CONGRUENCES.md)

取 \(\rho^p=\delta r\)，令 \(M=F(\rho)\)。当 \(\delta=p\) 时，\(\delta r\) 的 \(p\) 上赋值为 \(p-1\)。当 \(\delta=1\) 时，\(\rho\) 会生成 \(E\) 上的下一层圆分扩张，而 \(F/E\) 次数与 \(p\) 互素。故两者均有 \([M:F]=p\)。设 \(\mathfrak B=(m-\rho v)_{p'}\) 是去掉全部 \(p\) 上素因子的主理想部分。其范数满足
\[
 N_{M/F}\mathfrak B=(\delta v^p(R-r))_{p'},\qquad
 \frac{R-r}{R_0-r}\in 1+p^{h_R} O_{F_\mathfrak p}
                      \quad(\mathfrak p\mid p).                 \tag{1}
\]
其中 \(\delta(R_0-r)\) 在所有 \(p\) 外素处为单位，因为 \(r\) 和 \(1+r\) 是单位。由局部对数和指数，\(1+p^{h_R} O_{F_\mathfrak p}\) 的任一元素都可开 \(p^{h_R-1}\) 次根。事实上 \(\lambda=1-\zeta\) 的规范化赋值满足 \(v_\lambda(p)=p-1\)，除去 \(p^{h_R-1}\) 后的对数深度仍至少为 \(p-1>1\)，在指数的收敛域内。

设 \(\chi\) 为 \(F\) 上任一仅在 \(p\) 上可能分歧、取值于 \(\mathbb Z/p^j\) 的 Artin 字符，\(j\le h_R-1\)。由全局主元的 Artin 互反，两个 \(p\) 外理想的 \(\chi\) 值相同，只需它们生成元之商在所有 \(p\) 处均为局部 \(p^j\) 次幂。由 (1) 得到
\[
 \chi\big(N_{M/F}\mathfrak B\big)=p\,\chi\big((v)_{p'}\big).
                                                                    \tag{2}
\]
特别地，整个 \(\mathfrak B\) 在从 \(F\) 拉回的每个指数 \(p\) 的此类扩张中有零 Artin 和。这一步保留实际 \(m,v,R\)，它使用了归一化主元在所有 \(p\) 处分属同一个 \(p\) 外单位的局部幂类。将 \(F\) 换成 \(E\) 时证明相同。[Milne，类域论第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 全部真实分支的符号矩阵

令 \(a_\eta=\delta' S_\eta\)。这些开根域在 \(p\) 外不分歧。对 \(\mathfrak P\mid\mathfrak B\)，\(v\) 为单位，因为 \(m,v\) 在 \(p\) 外互素且 \(\rho\) 是单位。于是 \(R\equiv r\) 且 \(f_r(T)\equiv0\bmod\mathfrak P\)。在模 \(\mathfrak P\) 与 \(T\) 重合的 \(f_r\) 根中选一个 \(\theta\)，若中点根 \(\tau\) 匹配则选 \(\tau\)。然后
\[
 (n_0/v)^p=\delta' S\equiv \delta'(1+r-2\theta)=a_\theta
                         \pmod{\mathfrak P}.                       \tag{3}
\]
将 \(\mathfrak P\) 的整个原重数赋给该 \(\theta\)。在各根约化不同的好素处，标签唯一，且与双根最大公因子保重数的构造一致。中点标签在所有素处仍是原稿中的精确中点理想。[分支双根稿，第 4 节](SECOND_CASE_BARLOW_BRANCH_KUMMER.md#4-中点双根最大公因子保留全部重数)

记 \(G=\operatorname{Gal}(F/E)\)。它通过固定 \(\rho\) 作用在 \(M\) 上，因为 \(F/E\) 的次数与 \(p\) 互素。为在根碰撞处也保留协变性，可将任一选择按 \(G\) 平均，得到带 \(\mathbb Z_{(p)}\) 重数的 \(\mathfrak B_\theta\)。这里用加法写理想群，故平均的含义是把初选分支 \(D_\eta\) 换为 \(|G|^{-1}\sum_{g\in G} gD_{g^{-1}\theta}\)。\(|G|\) 在类群的 \(p\) 部分及指数 \(p\) 的 Artin 值上可逆。平均不改变好素处的赋值和中点分支，仍有 \(\sum_\theta\mathfrak B_\theta=\mathfrak B\)，且每项的支撑都满足 (3)。

把 \(\sqrt[p]{a_\eta}\) 的算术 Frobenius 用 \(\zeta\) 标记为加法符号，写
\[
 X_{\theta,\eta}
  =\operatorname{Art}_{F(\sqrt[p]{a_\eta})/F}
                         (N_{M/F}\mathfrak B_\theta)
      \in\mathbb F_p .
\]
实际的全部加权值满足
\[
 X_{\theta,\theta}=0,\qquad
 \sum_\theta X_{\theta,\eta}=0,\qquad
 \sum_\eta X_{\theta,\eta}=0,\qquad
 X_{g\theta,g\eta}=X_{\theta,\eta}.                                  \tag{4}
\]
对角线由 (3) 及 Artin 与范数相容得到。每列的零和来自 (2)，每行的零和来自 \(\prod_\eta a_\eta=(-\delta'(1+r))^p\)。最后一个等式因为 \(G\) 固定 \(\zeta\) 且置换根标签。

取列 \(\eta=\tau\)。保留原重数的全部互补理想 \(\mathfrak V=\mathfrak B-\mathfrak B_\tau\) 满足
\[
 \operatorname{Art}_{F(\sqrt[p]{\delta' s})/F}
                           (N_{M/F}\mathfrak V)=0.                  \tag{5}
\]
在原中点转移的 \(E(\rho)\) 上，同样有 \(\operatorname{Art}_{E(\rho,\sqrt[p]{\delta's})/E(\rho)}(\mathfrak V_*)=0\)。逐素线性幂给出选中分支的开根，整个互补支撑的加权和则由实际整数的全局范数 (1)–(2) 得出。

若 \(G\) 在 \(p-1\) 个互补根上传递，\(X_{\tau,\eta}\) 在互补列常值，\(X_{\theta,\tau}\) 在互补行常值。从 (4) 的对应零和得两个常值都为零。若 \(G\) 在互补根上二重传递，则互补块的非对角项也常值，行和给出 \(p-2\) 倍该值为零，于是整个矩阵为零。第 6 节在有限范围内核验了两条推论的 Galois 群前提。

## 3. 合并分支与普通类域

记 \(A_K=\mathrm{Cl}(K)\{p\}\)，\(H_K/K\) 为 Hilbert \(p\) 类域。取 \(P^\sharp/F\) 为由 \(p,\zeta\) 和全部非零相位、两种 \(\omega\) 方向、所有 \(\theta\) 的 \(S_\theta\) 的 \(p\) 次根所生成的扩张。它包含第 2 节全部开根检验。下文也使用固定 \(k\)、两个方向的子扩张 \(P_k^\sharp/F\)。

**交域的精确归约。** \(P^\sharp\cap H_KF\) 为初等阿贝尔扩张。其根式空间等于上述生成空间中由 \(K\) 下推、且在 \(K\) 上不分歧的子空间。因为 \([F:K]\) 与 \(p\) 互素，对 \(\operatorname{Gal}(F/K)\) 取平均即是取范数后乘 \([F:K]^{-1}\)。因此可在 \(K^\times/K^{\times p}\) 中，以 \([p],[\zeta]\) 和各个分支单位轨道乘积为生成元，再取不分歧部分。这里 \(H_K\cap F=K\)，所以该交域也可写为 \(JF\)，其中 \(J\subseteq H_K\)。

所有轨道乘积都是 \(K\) 中的全局单位。在 \(K\) 的唯一 \(p\) 上素处，\([p]\) 的非零分量由赋值排除。另一方面，对 \(K\) 的任意全局单位 \(\epsilon\)，\(\epsilon/\overline{\epsilon}\) 是单位根，因为它的所有复绝对值都为 1。于是模 \(p\) 幂的奇部只有 \([\zeta]\) 方向。实单位除去 Teichmüller 部分后深度至少为 2，而 \(\zeta^a\) 在 \(a\ne0\bmod p\) 时深度为 1。若主单位可在局部不分歧扩张中开 \(p\) 次根，其深度至少为 \(p\)，这是由 \((1+\lambda u)^p\equiv1\bmod\lambda^p\) 得到的。故交域的根式空间全为偶，普通 Artin 只可能检测 \(A_K^-/pA_K^-\)。

因此 \(A_K^+\oplus pA_K^-\) 中任意普通类都可与整个 \(P^\sharp/F\) 的分裂同时实现。将该类与 \(P^\sharp\) 上恒等 Frobenius 在交域匹配，再对合成域用 Chebotarev 定理。可取绝对一次素，剔除有限坏素后，就能在任一指定分支构造给定重数的局部状态。这里的结论涉及测试所允许的普通类。实际整数所选的全局支撑仍受 (1)–(5) 和其他商方程约束。[分支双根稿，第 3 节](SECOND_CASE_BARLOW_BRANCH_KUMMER.md#3-双根域及其局部-artin-边界)

**提高开根次数仍只检测奇部的模 \(p\) 商。** 对任意 \(j\ge1\)，将 \(P^\sharp\) 换为
\[
 P^\sharp_j=F\bigl(\mu_{p^j},\sqrt[p^j]{p},\sqrt[p^j]{\zeta},
                              \sqrt[p^j]{S_\theta}\text{ 对全部标签}\bigr).
\]
则 \(P^\sharp_j\cap H_KF\subseteq H_K^{A_K^+\oplus pA_K^-}F\)。先令 \(L=K(\mu_{p^j})\)。从 \(\operatorname{Gal}(FL/F)\) 提升把 \(p^j\) 次单位根送到其 \(1+p\) 次幂的自同构。它在 Kummer 核 \(\operatorname{Gal}(P^\sharp_j/FL)\) 上的共轭作用为乘 \(1+p\)，故交换子包含该核的 \(p\) 倍。又因 \(FL/F\) 在 \(p\) 上完全分歧，Kummer 核满射到 \(P^\sharp_j\cap H_KF\) 的相对 Galois 群。所以交域指数至多为 \(p\)；\(j=1\) 直接由 Kummer 理论得出。[底域高次开根的交换子论证](FIRST_CASE_HIGHER_ARTIN_CORRECTION.md#1-底域的高次幂检验)

取此交域下降到 \(K\) 后的任一阶 \(p\) 根式 \([a]\)，\(a\in K^\times\)。在 \((FL)^\times/(FL)^{\times p^j}\) 中，\([a^{p^{j-1}}]\) 属于上述高阶开根底数的张成。对 \(FL/L\) 取范数并除以与 \(p\) 互素的次数，就能在 \(L^\times/L^{\times p^j}\) 中把它写成 \(p,\zeta\) 和 \(N_{F/K}(S_\theta)\) 的幂积。因此在 \(K(\mu_{p^{j+1}})\) 上，所需根都可在只对 \(p\) 及实单位 \(N_{F/K}(S_\theta)\overline{N_{F/K}(S_\theta)}\) 开 \(p^j\) 次根的合成域中取得。理由是单位商 \(\epsilon/\bar\epsilon\) 的阶整除 \(2p\)，其 \(p^j\) 次根已在圆分底域，且模 \(p^j\) 可除以 2。复共轭固定这些实底数的实根，而在 \(\mu_{p^j}\) 上取逆，因此在相对 Kummer 核上取逆。不分歧交域仍与圆分底域相离，故该核满射到不分歧交域的 Galois 群，复共轭在商上也取逆。这就排除了偶类。对任意给定 \(j\)，用同一个 Chebotarev 配对可使 \(A_K^+\oplus pA_K^-\) 中给定普通类与全部 \(p^j\) 次开根并存。这里的底数均在 \(F\) 中，更高圆分层中出现的额外修正因子另需分析。

**不可约时的比较。** 若 \(f_r/(T-\tau)\) 在 \(E\) 上不可约，对 \(F/E\) 取不变量时，该相位方向的互补根只给出整个乘积 \(\prod_{\theta\ne\tau}S_\theta=-(1+r)^p/s\)。因此此相位的互补根对交域没有新增贡献。两种方向都不可约时 \(P_k^\sharp\cap H_KF=F\)。若全部相位都满足此条件，合并全部分支后的交域恰是原中点交域，由其式 (7) 的圆分单位方向生成。[全部中点相位的交域](SECOND_CASE_BARLOW_BRANCH_KUMMER.md#6-合并全部中点相位时的准确交域)

## 4. 不用全局不可约性的局部矩检验

以下取 \(p\equiv2\bmod3\)，令 \(d=\operatorname{ord}_{\mathbb F_p^\times}(4)\)，\(N=p-1\)。固定一个非零 \(k\)，两种方向分别为 \(r_\pm=\omega^{\pm1}\zeta^k\)。由已知的截线约化，\(F\) 在 \(p\) 处是 \(K\) 的 \(2d\) 次不分歧局部扩张。记其 Frobenius 为 \(\sigma\)，它在 \(E\) 上交换两种方向。[互补截线的精确局部分裂](SECOND_CASE_MIDPOINT_BARLOW_TRANSFER.md#4-互补截线在-p-处的精确分裂)

先只用 \(r=r_+\)。令 \(u=S_\theta/s-1\)，中点对应 \(u=0\)。用 Barlow 的两个比值所满足的方程
\[
 \mathcal F_p(R,S)=(R+S-1)^p+(1+S-R)^p+(1+R-S)^p
\]
定义 \(h_r(U)\)（次数至多 \(p-2\)），使
\[
 2^{-p}\mathcal F_p(r,s(1+U))
             =(s/2)^p\big(U^p-pU h_r(U)\big).
                                                                    \tag{6}
\]
参见原 Barlow 比值恒等式。[两个比值的费马多项式](SECOND_CASE_BARLOW_COMPLEMENT_COUPLING.md#1-两个-barlow-比值的单位根相位)

\(h_r(0)\) 为局部单位，且模 \(\lambda=1-\zeta\) 等于 2。确切地说，旧稿的 \(z_\theta=(\theta-\tau)/\lambda\) 的非零约化满足 \(z_\theta^N=-2\bar\omega^2\)。因为 \(u/\lambda=-2 z_\theta/s\)，其非零约化满足 \((u/\lambda)^N=-2\)。再用 \(p/\lambda^N\equiv-1\) 即得 \(h_r(0)\) 的约化值。可在 \(F\) 的完备域中取 \(\pi\) 使 \(\pi^N=p h_r(0)\)，\(v_\lambda(\pi)=1\)。存在性由约化根和对单位的 Hensel 提升得到。

令 \(u(Y)\) 为满足
\[
 u(Y)=Y\big(h_r(u(Y))/h_r(0)\big)^{1/N},\qquad u(0)=0
\]
的形式幂级数。右端的括号常数为 1，\(1/N\in\mathbb Z_p\)，故系数逐次求得且局部整。互补根由 \(u(\pi\nu)\) 标记，\(\nu\in\mu_N\subset\mathbb Q_p\)，因为这些分支的 \(u/\lambda\) 约化互异。设
\[
 c_m=\frac1m[U^{m-1}]\frac{1}{1+U}
                         \left(\frac{h_r(U)}{h_r(0)}\right)^{m/N},
                      \qquad 1\le m\le N .                        \tag{7}
\]
这是形式反演所得的 \(\log(1+u(Y))\) 的系数。形式系数公式也可由留数换元和对数求导推出。在模 \(\lambda^p\) 计算主单位乘积时，可用截到 \(p-1\) 次的形式对数，分母均为 \(p\) 单位。它对乘法可加并具有形式指数作逆。因此对任意指数 \(w_\nu\in\mathbb Z\)，有
\[
 \log_{<p}\prod_\nu (S_{+,\nu}/s_+)^{w_\nu}
       \equiv\sum_{m=1}^{N}c_m\pi^m M_m\pmod{\lambda^p},
 \qquad M_m=\sum_\nu w_\nu\nu^m\in\mathbb Z_p.                      \tag{8}
\]
只需指数模 \(p\) 的值。因所有互补比值的乘积是全局 \(p\) 次幂，取全部 \(w_\nu=1\) 即知 \(c_N\pi^N\equiv0\bmod\lambda^p\)。

对 \(P_k^\sharp\cap H_KF\) 的根式取 \(\operatorname{Gal}(F/K)\) 平均。生成元的指数可取不变向量，因为群阶与 \(p\) 互素。用 \(\sigma(\pi)\) 在反向分支赋标签，表示任一平均后的根式时，两种方向的 \(w_\nu\) 相同，且 \(w_{\widehat4\nu}=w_\nu\bmod p\)，其中 \(\widehat4\) 是 \(4\) 的 Teichmüller 提升。后者因为 \(\sigma^2(\pi)=\widehat4\pi\)，它固定 \(\pi^N\)，在剩余域中将 \(\pi/\lambda\) 乘以 \(4\)。所以 (8) 中只有 \(d\mid m\) 的矩可能非零；其余矩都被 \(p\) 整除，对 \(\lambda^p\) 精度无影响。

定义
\[
 T_m=c_m\pi^m+\sigma(c_m\pi^m)\in K_\lambda
                       \qquad(d\mid m<N).
\]
取两种方向后，(8) 化为 \(\sum_{d\mid m<N}T_m M_m\)。因此在 \(d\ge3\) 时，若
\[
                  m\le v_\lambda(T_m)<m+d
                            \quad(d\mid m<N),                      \tag{9}
\]
则 \(P_k^\sharp\cap H_KF=F\)。证明如下。其余不变根式可用 \(p,\zeta,q_k=\zeta^{-k}s_+s_-\) 表示。\(p\) 的赋值排除它，\(\zeta\) 与 \(q_k\) 的单位深度分别为 1 和 2。式 (9) 使所有有效迹项的深度互异，且都在 \(3,\ldots,p-2\) 内。由各项首个非零深度逐一比较，不分歧性迫使所有这些矩模 \(p\) 为零。剩余的矩只允许 \(m=N\)，故 \(\nu\mapsto w_\nu\bmod p\) 是常数。这是乘法群上的傅里叶反演，因为 \(|\mu_N|=N\) 与 \(p\) 互素。对应的全分支乘积为 \(p\) 次幂。\(d=2\) 只发生在 \(p=5\)，此时只需直接核验唯一迹项深度大于 2 且小于 \(p\)。

## 5. 迹的有限精度公式

以下把 (9) 化成仅依赖 \(p,d,m\) 的有限系数条件。令 \(t=\zeta^k-1\)，抽象计算时把 \(t\) 当不定元，在 \(\mathbb F_{p^2}[t,U]/(t^d,U^m)\) 中求值，\(\omega^2+\omega+1=0\)。令 \(x=1+t\)，定义
\[
 \begin{aligned}
 b_1&=(1+\omega x^{-2})/2,&
 b_2&=(1+\omega^2x^2)/2,&
 b_3&=-(\omega x+\omega^2x^{-1})/2,\\
 H(U,t)&=-\omega^{-1}\sum_{j=1}^{m}
         \frac{(-1)^{j-1}}j\,(-b_1^j-\omega^2 b_2^j-\omega b_3^j)\,U^{j-1},\\
 P_m(t)&=\frac1m[U^{m-1}]\,(1+U)^{-1}H(U,t)^{-m}.
 \end{aligned}                                                     \tag{10}
\]
令 \(s_m=(-2)^m=\pm1\) 于 \(\mathbb F_p\)。横线在系数上交换 \(\omega,\omega^2\)，固定 \(t\)。如果
\[
             C_{p,m}(t)=P_m(t)+s_m\overline{P_m(t)}
                             \not\equiv0 \pmod{t^d},
                                                                    \tag{11}
\]
则 \(v_\lambda(T_m)=m+v_t(C_{p,m})\)。因 \(v_\lambda(t)=1\)，这个判据对全部 \(k\ne0\) 相同。

证明。三个相对增量 \(b_i\) 来自中点坐标 \((r^2,1,r)/(1+r)\) 与 \(S=s(1+U)\) 的三条线性表达。把 (6) 的系数除以 \(-p(s/2)^p\)，再用 \(\binom pj/p\equiv(-1)^{j-1}/j\bmod p\)。在 \(\lambda^d\) 精度，因为 \(d<N\)，三个中点坐标的 \(p\) 次幂和 \((s/2)^p\) 都等于其 \(\zeta^k=1\) 时的约化，即 \((-1,-\omega^2,-\omega)\) 与 \(\omega/2\)。所以 (10) 的 \(H\) 是 \(h_r(U)/2\) 的同精度式。

取 \(a\) 为 \(\pi/\lambda\) 约化值的 Teichmüller 提升，则 \(a^N\) 为 \(-2\) 的 Teichmüller 提升，\(\sigma(a)^m=s_ma^m\)。在 (7) 除去 \(\lambda^m a^m\) 后，括号的 \(m/N\) 幂的底数为 \((p/\lambda^N)h_r(U)/a^N\)。它的常数剩余为 1。在截断环中该底数的 \(p\) 次幂为 1，故指数 \(m/N\) 可改为 \(-m\bmod p\)。因而 \(\lambda^{-m}a^{-m}T_m\) 模 \(\lambda^d\) 等于 (11)，乘上一个由 \((p/\lambda^N)2/a^N\) 给出的 \(K_\lambda\) 单位。这证明了赋值公式。

快速检验只需 (10) 的前两层。写 \(H_0(U)=H(U,0)\) 及 \(J(U)=(v^2+v-1)/(2(1+v)(1+v+v^2))\)，\(v=U/2\)。逐项展开 \(H\) 得
\[
 H_0(U)=-\sum_{j=1}^{m}\frac{(-1)^j-1+3\mathbf1_{j\equiv2\bmod3}}
                                       {j\,2^j}\,U^{j-1},\qquad
 [t]H=(\omega-\omega^2)J(U)\pmod{U^m}.
                                                                    \tag{12}
\]
因此 \(s_m=1\) 时先检验 \(P_m(0)\)，\(s_m=-1\) 时先检验
\([U^{m-1}]\, (1+U)^{-1}J(U)H_0(U)^{-m-1}\)。若前两层不够，就用 (10)–(11) 在 \(t^d\) 的精度计算。

式 (9) 给出排除固定相位额外交域的充分条件。在这个条件下，连这种加强的分裂也兼容任意普通 \(p\) 类。合并不同相位可产生额外的不分歧方向，第 3 节给出其一般上界。仍需要由实际整数的商方程推出跨相位、跨支撑的加权关系，来约束普通 Artin 和及有限挠项。完整第二情形下降和一般第一情形仍未闭合。

## 6. 有限核验

对 \(5\le p<10000,\ p\equiv2\bmod3\) 的 616 个素数，检验 (12) 的 1623 个正号位置和 1385 个负号位置。只有 \((p,d,m,s_m)=(11,5,5,1),(41,10,10,-1)\) 的首层检验给零，分别在 (11) 的 \(t^2,t^3\) 处得到非零系数。\(p=5\) 的唯一位置深度为 \(m+1=3\)。下表给出直接在 \(\mathbb F_{p^2}[t]/t^d\) 中复算的首项。

| \(p\) | \(d\) | \(m\) | \(s_m\) | \(C_{p,m}\) 的首项 |
| ---: | ---: | ---: | ---: | --- |
| 5 | 2 | 2 | \(-1\) | \((3+\omega)t\) |
| 11 | 5 | 5 | \(1\) | \(4t^2\) |
| 41 | 10 | 10 | \(-1\) | \((6+12\omega)t^3\) |

所以在此范围，每个固定相位的两个方向合并全部分支后，仍与普通类域相离。该结论来自有限核验及第 4–5 节的充分条件，未将它推广到超出核验范围的素数。

另外，对 \(p=5,11,17,41\) 及 \(k=1,2\)，直接在特征 \(p\) 的截断局部环中 Hensel 提升全部互补根，再对截断对数作乘法群傅里叶变换。两个 \(k\) 均分别得到 \(T_m\) 的深度列表 \((3),(7),(5,8,13),(13,20,31)\)。这一复算直接使用根方程 (6)，无需反演系数 (10)。

另对 \(5\le p<100\) 的全部 23 个素数，各取两个 \(E\) 中的一次素。在第一处，互补多项式的模素次数为 \(p-1\)，在第二处为 \(1,p-2\)，都无重复根且约化的中点不同于互补根。第一个 Frobenius 使互补根群传递，第二个是固定一点且在其余点上循环的元素，故一点稳定子在其余点上传递，互补根群二重传递。\(E/\mathbb Q\) 共轭遍历所有本原 \(3p\) 次根 \(r\)，故对这些 \(p\) 的任意非零相位和方向，(4) 的整个实际符号矩阵为零，且合并所有互补分支不改变全部中点相位的普通类域交域。例如 \(p=37\) 的两处 \((\ell,\bar r)\) 可取 \((29527,22442),(17761,3512)\)。[有限复核程序](verify_barlow_branch_trace.py)

真正的高阶不分歧字符可以引入上层圆分单位修正。对圆分单位非零的特征分量，已有任意阶的局部充要判据和原非高根理想的二阶保重数转移。[上层圆分 Artin 转移](SECOND_CASE_UPPER_BARLOW_ARTIN_TRANSFER.md)
