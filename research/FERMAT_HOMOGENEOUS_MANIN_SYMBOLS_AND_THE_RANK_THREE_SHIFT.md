# 圆分杯积在两个下标都小于 Bernoulli 指标时的非消失

设 \(p\ge5\)，\(e=p-1\)，\(K=\mathbf Q(\zeta_p)\)，取偶数 \(4\le r\le p-3\)。设 \(A_a=[1-\zeta_p^a]\)（\(a\in\mathbf F_p^\times\)），\(\eta_i=e_{1-i}A_1\)，其中 \(e_j\) 为 \(\omega^j\) 的投影。用 \(\mathrm{Cl}(K)^{(\omega^{p-r})}/p\) 经一次 Tate 扭后分量上的任意线性泛函读杯积，记 \(F(a,b)=\langle A_a,A_b\rangle\)、\(x_i=\langle\eta_i,\eta_{r-i}\rangle\)。杯积值在 \(\mathbf F_p\)，下标模 \(e\)，且 \(x_{r-i}=-x_i\)。置 \(D=e+2-r=p+1-r\)，故 \(0<D<e\)。

**定理【本稿推导】。** 若 \(F\) 非零，则有奇数 \(3\le i<r/2\) 满足 \(x_i\ne0\)。于是 \(i\) 与 \(r-i\) 同时是区间 \([3,r-3]\) 内不同的真正 Tate 下标。这个结论逐一适用于实际杯积的每个非零标量投影。对于 \(A^{(\omega^{p-r})}\) 一维且相邻偶权 \(A^{(\omega^{p+1-r})}=0\) 的情况，Wake–Wang-Erickson 的定理保证非零投影存在。[逐权生成定理及其假设](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

## 1. 由低下标全零得到一级齐次模符号

Steinberg 关系 \([\zeta_p^a]\cup A_a=0\) 给 \([\zeta_p]\cup A_a=0\) 对所有 \(a\ne0\) 成立。又 \(A_a-A_{-a}=[-\zeta_p^a]\)，所以 \(F\) 分别对 \(a,b\) 为偶函数，且在两个相同的变量上为零。对 \((1-\zeta_p^a)/(1-\zeta_p^{a+b})\) 使用 Steinberg 关系给
\[
                 F(a,b)=F(a+b,b)+F(a,a+b)                         \tag{1}
\]
当 \(a,b,a+b\ne0\) 时成立。

假设所有奇数 \(3\le i\le r-3\) 的 \(x_i=0\)。由 \(A_a=\sigma_a A_1\) 对角化及 \(\zeta_p\) 项消失，在两个坐标都非零处 \(F\) 是如下整齐次多项式的评值：
\[
 P(X,Y)=x_1(Y^D-X^D)+
       \sum_{\substack{r<i<e\\i\ {\rm odd}}}
               x_i X^{e+1-i}Y^{1-r+i}.                            \tag{2}
\]
总次数为 \(D\)，每个指数都是偶数。这里单列 \(i=1,r-1\)，包括带范数 \(p\) 的配对。由于 \(P\) 交替且各变量为偶，(1) 对 \(P\) 在两轴及 \(X+Y=0\) 也成立。等式双方次数小于 \(p\)，因此它是多项式恒等式。

令 \(\Gamma=\mathrm{SL}_2(\mathbf Z)\)，\(\mathscr D_0=\mathrm{Div}^0(\mathbf P^1(\mathbf Q))\)，\(V_D\) 为二变量 \(D\) 次齐次多项式空间。以 \(\epsilon=\{\mathord0,\infty\}=[\infty]-[0]\) 为有向边，定义
\[
           \Phi(g\epsilon)(v)=P(vg),\qquad v=(X,Y),\quad g\in\Gamma .
\]
这是 \(\mathscr D_0\) 上的模符号。反向边矩阵为 \(S=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\)，而边经尖点 1 分解为 \(\left(\begin{smallmatrix}1&0\\1&1\end{smallmatrix}\right)\epsilon+\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)\epsilon\)。预设的反向关系及 (1) 恰给 Manin 的边反向与三角关系。这些关系由 Farey 三角剖分生成全部关系。于是 \(\Phi(g\delta)(v)=\Phi(\delta)(vg)\)。取 \(v_0=(0,1)\)，函子
\[
             \lambda_\Phi(\delta)=\Phi(\delta)(v_0)                 \tag{3}
\]
给 \(\Gamma_1(p)\) 不变的标量符号，等价于 \(X_1(p)\) 关于全部尖点的相对同调泛函。若 \(g\) 的底行为 \((a,b)\)，则 \(\lambda_\Phi(g\epsilon)=P(a,b)\)。复共轭 \(z\mapsto-\bar z\) 将边底行送到 \((-a,b)\)。因此这里普通同调上的取值对几何复共轭为正。以下使用有限层圆分 \(K_2\) 映射，毋须把此符号等同于未经扭转的上同调正负记号。

## 2. \(W_p\)、菱形算子与部分相对同调

采用 Lecouturier–Wang 的约定。标准 Manin 边是 \(g\epsilon=\{b/d,a/c\}\)，此处 \(g=\left(\begin{smallmatrix}a&b\\ c&d\end{smallmatrix}\right)\)。其修改符号为 \(W_pg\epsilon=\{-d/(pb),-c/(pa)\}\)。只要 \(c,d\ne0\bmod p\)，\(\varpi_p(W_pg\epsilon)=\{1-\zeta_p^c,1-\zeta_p^d\}\)。令 \(C^0_p\) 为文献定义的修改符号的尖点集，\(C'=W_p^{-1}C_p^0\)。两剩余类均非零的修改符号生成 \(H_1(X_1(p),C^0_p)\)，相应的标准符号生成 \(H_1(X_1(p),C')\)。在后一个群上，\(\lambda_\Phi\) 等于 \(\lambda=\lambda_r\circ\varpi_p\circ W_p\)，其中 \(\lambda_r\) 包含向模 \(p\) 上同调杯积的符号映射和给定的特征泛函。由 \(F\ne0\)，这个限制是非零泛函。[Lecouturier–Wang，期刊版第 1195–1197 页，§§1.1–1.4](https://doi.org/10.4153/S0008439523000267)

菱形 \(\langle t\rangle\) 由右下角 \(t\bmod p\) 的 \(\Gamma_0(p)\) 矩阵从左作用。它在普通标准符号上将底行乘以 \(t\)，所以 \(\lambda\langle t\rangle=t^D\lambda\)。\(W_p\) 共轭菱形为逆，并将 \(T_\ell\) 共轭为 \(\langle\ell\rangle^{-1}T_\ell\)（\(\ell\ne p\)）。后一式亦可由 \(W_p\) 将 \(\operatorname{diag}(1,\ell)\) 共轭为 \(\operatorname{diag}(\ell,1)\) 的双陪集看出。Fukaya–Kato 的定理在修改符号的整个部分相对同调上给 \(\varpi_p(T_\ell-1-\ell\langle\ell\rangle)=0\)。在标准符号上一并共轭，得到
\[
                   \lambda T_\ell=(\ell^D+\ell)\lambda
                       \qquad(\ell\ne p).                           \tag{4}
\]
此处 \(C'\) 对这些算子稳定。只对 \(C'\) 上的限制作本征值断言。对普通边的轴值，(2) 只是给出一个在全体相对同调上的延拓，未对任一零下标定义 \(1-\zeta_p^0\) 的 Kummer 类。[Lecouturier–Wang，定理 1.3 及式 (5.8)](https://doi.org/10.4153/S0008439523000267) · [Fukaya–Kato，定理 5.2.3(1)](https://doi.org/10.1215/21562261-2023-0018)

## 3. 级 \(p\) 的评值保持一级的标准 Hecke 归一化

对 \(\ell\ne p\)，取整数矩阵 \(\beta_i\) 表示 \(\Gamma_1(p)\operatorname{diag}(1,\ell)\Gamma_1(p)\) 的左陪集。它们同时给出 \(\Gamma\operatorname{diag}(1,\ell)\Gamma\) 的左陪集。事实上两种陪集均由 \(\mathbf P^1(\mathbf F_\ell)\) 参数化，在 \(\Gamma_1(p)\) 左陪集中所见的全部 \(\ell+1\) 个行格来自 \(\Gamma_1(p)\to\mathrm{SL}_2(\mathbf F_\ell)\) 的满性，后者由中国剩余定理与初等矩阵生成性给出。每个 \(\beta_i\bmod p\) 形如 \(\left(\begin{smallmatrix}1&*\\0&\ell\end{smallmatrix}\right)\)，故 \(v_0\operatorname{adj}(\beta_i)=v_0\bmod p\)。

按第 1 节的行变量写法，权 \(k=D+2\) 的标准算子为
\[
          (T_\ell\Phi)(\delta)(v)=
               \sum_i \Phi(\beta_i\delta)(v\,\operatorname{adj}\beta_i).
                                                                    \tag{5}
\]
该式与左陪集代表无关。其归一化可用复周期核 \(f(z)(Xz+Y)^D\,dz\) 核对：置 \(w=\beta_i z\)，并用 \((T_\ell f)(z)=\ell^{k-1}\sum_i(c_i z+d_i)^{-k}f(\beta_i z)\)，换元后正好是 (5)，没有额外的 \(\ell\) 次幂。对 (5) 在 \(v_0\) 评值即得 \(\lambda_{T_\ell\Phi}=\lambda_\Phi T_\ell\)。因此从一级模符号到 \(H_1(X_1(p),C')^\vee\) 的“评值并限制”在模 \(p\) 下同所有 \(T_\ell,\ell\ne p\) 交换。由 (4)，一级模符号空间有一个子商承载 \(\ell+\ell^D\) 这组本征值。

这里说明一级模符号模 \(p\) 的提升。取 \(V_D(\mathbf Z_p)\) 及 Manin 的二阶、三阶矩阵 \(S,U\)（例如 \(U=\left(\begin{smallmatrix}0&-1\\1&-1\end{smallmatrix}\right)\)，二者在偶次空间上的阶分别为二、三）。符号由两个平均投影 \(\pi_S=(1+S)/2,\ \pi_U=(1+U+U^2)/3\) 的共同核给出。映射 \(V_D\to V_D^S\oplus V_D^U,\ v\mapsto(\pi_Sv,\pi_Uv)\) 模 \(p\) 满射，因为其对偶的核等价于 \((V_D^\vee)^\Gamma\)，而该空间为零。具体地，\(D<p\) 使行列式配对诱导 \(V_D^\vee\simeq V_D\) 作为 \(\mathrm{SL}_2(\mathbf F_p)\)-模（极化配对的二项系数均可逆）。齐次不变多项式在 \((1,t)\) 的值为常数，由 \(D<p\) 及一个幺幂子群的平移不变可知；交换两轴后，因 \(D>0\)，其值只能全零。两个不变量直和在 \(\mathbf Z_p\) 上是直和因子，故 Nakayama 给上述投影映射在 \(\mathbf Z_p\) 上亦为满射，共同核的形成与模 \(p\) 化交换。

在这份有限自由格上取所有 \(T_\ell,\ell\ne p\) 生成的 \(\mathbf Z_p\)-代数。它是有限、无 \(p\)-扭的交换代数。其支撑中由 (4) 给出一个剩余特征。取包含在对应极大理想内的一个极小素理想，其剩余特征为零特征（\(p\) 非零因子）。对应的特征零 Hecke 本征系在符号空间上出现，并在一个 \(p\)-进素位处约化为 (4)。权 \(k>2\) 的经典 Eichler–Shimura 模符号定理表明，此系来自一级权 \(k\) 的尖点形式或 Eisenstein 级数。对 Eisenstein 边界线，(5) 的特征值也可直接求得：将边界定义为尖点 \(g\infty\) 处函数 \((v g)_1^D\) 的差，在 \(\infty\) 取上三角代表便得 \(1+\ell^{D+1}\)。[Popa–Zagier，命题 2 及其证明](https://arxiv.org/pdf/1711.00327#page=4)

## 4. 野素惯性排除这一权

Eisenstein 本征值 \(1+\ell^{D+1}\) 与 (4) 在所有 \(\ell\ne p\) 不可能相同。取 \(\ell\bmod p\) 为本原根，用 \(0<D<p-1\)，则 \((\ell-1)(\ell^D-1)\ne0\)。若来自尖点本征形式 \(f\)，取算术 Frobenius 约定，Deligne 表示的剩余迹和行列式为 \(\ell+\ell^D,\ \ell^{D+1}\)。Chebotarev 稠密性与 Brauer–Nesbitt 定理给
\[
                  \bar\rho_f^{\rm ss}\simeq\omega\oplus\omega^D .  \tag{6}
\]
在野素的惯性群上，两字符都非平凡，且均为第一级基本特征的幂。另一方面，\(2<k=D+2\le p-1\)，且 \(p\) 不除模形式的级。若 \(a_p(f)\) 是单位，Deligne 的普通性定理在惯性半单化中给出平凡字符。若它不是单位，Fontaine–Edixhoven 定理给惯性特征 \(\omega_2^{k-1},\omega_2^{p(k-1)}\)。因 \(1\le k-1<p+1\)，两者均不能写成 \(\omega=\omega_2^{p+1}\) 的幂。两种情形都同 (6) 矛盾。[Edixhoven，定理 2.5、2.6，原论文](https://websites.math.leidenuniv.nl/edixhoven/public_html_rennes/publications/weight.html) · [Buzzard–Gee，定理 1.2，含普通与非普通的归一化](https://www.ma.imperial.ac.uk/~tsg/Index_files/slopes.pdf#page=2)

由此前的反设不成立，有 \(3\le i\le r-3\) 使 \(x_i\ne0\)。其伙伴 \(r-i\) 也在区间内，并由交替性非零、异于 \(i\)。取较小者即得定理。

## 5. 秩三平移的应用及二次算子的独立核验

假定某个第二情形指数的普通类群模 \(p\) 恰为三维、Vandiver 成立，且各普通费马商具有两条独立的当地 \(p^2\) 可除有理类。在 \(C_3\ne0\)，或 \(C_3=0,\ C_5\ne0\) 时，已有整圈比例式及交替性引理给唯一主元 \(r_*\) 为三个不规则指标中最大者。对任一个其余指标 \(r<r_*\)，取 \(j=e+r-r_*>r\)，令 \(q=3\) 或 5 为活跃主元层。整圈比例式在 \(3\le i<j+q\) 给 \(x_i(r)=0\)。特别是所有 \(3\le i\le r-3\) 都为零。另一方面，Vandiver 下每个该等一维负权的圆分杯积行均非零，故第 1–4 节给出矛盾。因此在这些几何和算术前提下，任何秩三反例须同时满足 \(C_3=C_5=0\)。\(C_q=\gamma_q\cup H^1_S(K,\mu_p)\) 的定义以及两深类前提的已证情形见整圈比例稿。[整圈比例与主元最大性，第 1、3 节](FERMAT_RANK_THREE_SINGLE_CUP_PIVOT.md)

对 (4) 在 \(\ell=2\) 的标量，还可直接以单位检验。写 \(B_a=[1+\zeta_p^a]=A_{2a}-A_a\)，对 \(u=(1+\zeta_p^a)/(1-\zeta_p^{a+b})\) 用 Steinberg 关系。因 \(1-u=-\zeta_p^a(1+\zeta_p^b)/(1-\zeta_p^{a+b})\)，有
\[
       \langle B_a,B_b\rangle
        =\langle A_{a+b},B_b\rangle+\langle B_a,A_{a+b}\rangle .
\]
展开，使用 (1) 以及 \(F(2a,2b)=2^D F(a,b)\)，得到
\[
      (2+2^D)F(a,b)=F(2a,b)+F(a,2b)+F(2a,a+b)+F(a+b,2b).
\]
这里仅要求 \(a,b,a+b\ne0\)。此式适用于尚未知是否由低次数多项式表示的实际杯积行。
