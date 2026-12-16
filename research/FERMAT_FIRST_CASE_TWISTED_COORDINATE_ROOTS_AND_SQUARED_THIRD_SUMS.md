# 第一情形三条坐标边的理想根与三等分和的平方整除

设 \(p\ge59\) 为素数，\(a^p+b^p+c^p=0\) 为假想本原第一情形解。置 \(V=a^{2p}+a^pb^p+b^{2p}\)，\(F=\mathbf Q(\rho)\)，\(\rho^2+\rho+1=0\)，\(E=F(\zeta_p)\)。对 \(\ell\mid V,\ell\ne3\)，若 \(a/b,b/c,c/a\) 模 \(\ell\) 都是三次单位根，称 \(\ell\) 为公共素，否则称为非零相位素。假设每颗非零相位素的 \(v_\ell(V)\) 都被 \(p^t\) 整除，其中 \(t\ge1\)。这包括满剩余次数的秩一端点，那里可取 \(t=1\)。

**定理【本稿推导】。** 写 \(\omega\) 为模 \(p\) Teichmüller 字符，\(\varepsilon\) 为模三的二次字符，置
\[
 T_n=\sum_{u=1}^{\lfloor p/3\rfloor}\omega(u)^{-n}\in\mathbf Z_p,\qquad
 A_n=\operatorname{Cl}(E)\{p\}^{\varepsilon\omega^n}.
\]
对每个偶数 \(2\le n\le52\)，\(A_n\) 含有由非零相位素上方的实际理想产生的、阶恰为 \(p^t\) 的类。若 \(p\nmid h(E^+)/h(\mathbf Q(\zeta_p)^+)\)，则这些类分别落在 \(pA_n\) 中，故
\[
             v_p(T_n)\ge t+1\qquad(n=2,4,\ldots,52).                 \tag{1}
\]
第二个假设为满剩余次数 \(\operatorname{ord}_p(q)=p-1\) 的秩一端点的已证必要条件。特别地，满剩余次数的秩一端点强迫 26 个互异的普通循环类群分量均有阶至少 \(p^2\)。平方整除给出不涉及未知坐标的可检验分支。若上述任一 \(T_n\) 被 \(p\) 恰整除一次，则这一指数的满次数秩一分支已经排除。对 \(n=2\)，(1) 无须实相对类数假设，且这一单权数值下界也可从已有射线塔不等式直接读出。[秩一的等价条件 (2)](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md) · [二阶单权的方向不等式 (4)](FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md)

## 1. 非零相位的共同 \(p^t\) 次理想根

取三条有向边 \((A_i,B_i)=(a,b),(b,c),(c,a)\)，写
\[
 W_i=A_i-\rho\zeta_p B_i,\qquad
 \prod_{h=0}^{p-1}(A_i-\rho\zeta_p^h B_i)=A_i^p-\rho^p B_i^p .
\]
右端在 \(F/\mathbf Q\) 的范数是 \(V\)，三条边各自都如此。第一情形的既有小阶引理给 \(p\nmid V\)，故全部因子在 \(p\) 处为单位。在 \(\ell\mid V,\ell\ne3,p\)，有 \(\ell\nmid A_iB_i\)，且 \(A_i^p-\rho^p B_i^p\) 与其 \(F\)-共轭互素于 \(\ell\)。该素在 \(F\) 分裂，且在 \(E\) 不分歧。任一整除上式的素理想因而只整除一个下标 \(h\) 的因子，赋值恰为 \(v_\ell(V)\)。在公共素处，\(A_i/B_i\) 的阶为三，故对每个 \(h\ne0\) 因子都是单位。若 \(3\mid V\)，则 \(\rho\equiv1\bmod\mathfrak q\)，\(A_i/B_i\equiv1\bmod3\)，而 \(\zeta_p\bmod\mathfrak q\) 仍有阶 \(p\)，故 \(W_i\) 同样为单位。于是自由理想群中存在唯一的整理想 \(\mathfrak b_i\) 满足
\[
           (W_i)=\mathfrak b_i^{\,p^t},\qquad
       \operatorname{Supp}(\mathfrak b_i)\subset
             \{\mathfrak Q:\mathfrak Q\mid\ell,\ \ell\text{ 为非零相位素}\}.      \tag{2}
\]
同一推理给出 Eisenstein 整数中的三个元素幂：
\[
       \frac{A_i^p-\rho^pB_i^p}{A_i-\rho B_i}
          =N_{E/F}W_i\ \in\mathcal O_F^{\,p^t}.
\]
事实上取 (2) 的理想范数后，用 \(\mathcal O_F\) 的主理想性与六个单位都能开 \(p^t\) 次根即可。[第一情形的小阶排除](FIRST_CASE_CYCLIC_CUBIC_UNITS.md) · [三条边在各非零相位素的赋值](FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md)

## 2. 局部导数给出理想类的确切阶

置 \(\Phi(X)=X^2+X+1\)，定义整多项式
\[
 P_1=X,\qquad P_{n+1}=X(\Phi P'_n-n\Phi'P_n).
\]
给定任意偶数 \(2\le n\le p-3\)，若一个 \(x_i=A_i/B_i\bmod p\) 满足 \(P_n(x_i)\ne0\)，则
\[
                  \operatorname{ord}\big(e_{\varepsilon\omega^n}
                                  [\mathfrak b_i]\big)=p^t,
                  \qquad  v_p(T_n)\ge t.                              \tag{3}
\]
这个判据允许任意不规则 Bernoulli 指标，也不要求实相对类数素于 \(p\)。

为证 (3)，在 \((\mathcal O_F/p)[Z]/(Z^{p-1})\) 取 \(\zeta_p\mapsto\exp Z\) 的截断同构。它来自 \((\mathcal O_E/p)\simeq(\mathcal O_F/p)[X]/((X-1)^{p-1})\) 并在 \(p\) 分裂时同时保留两个分量。先除去各自的常数项，再取截断对数。交换 \(\rho,\rho^2\) 取差、提取 \(Z^n\) 等于取 \(\varepsilon\omega^n\) 权，差一个非零归一化因子。此处用 \(\sigma_j Z=jZ\) 以及 \(n<p-1\)。任何 \(p\) 次幂单位模 \(p\) 只有常数项。因为 \(\Phi(x_i)\ne0\)，所需导数为
\[
 \left.\partial_Z^n\log\frac{x_i-\rho e^Z}{x_i-\rho^2e^Z}\right|_{0}
   =(-x_i\partial_{x_i})^n\log\frac{x_i-\rho}{x_i-\rho^2}
   =(\rho-\rho^2)\frac{P_n(x_i)}{\Phi(x_i)^n}.                       \tag{4}
\]
最后一步用 \(n\) 偶及两个分式的一阶导数。指标 \(n=2\) 时 \(P_2=X(1-X^2)\)，例如二阶读数已足以证明不可能所有素都是公共素。

设 \(\mathrm{Sel}\) 是 \(E^\times/E^{\times p}\) 中理想赋值全为 \(p\) 倍的元素。其到 \(\operatorname{Cl}(E)[p]\) 的根理想映射的核是全局单位模 \(p\) 次幂。在 \(\chi=\varepsilon\omega^n\) 上此核为零。确实真实复共轭在 \(\chi\) 上为负，而 CM 域的单位在负部的 \(p\) 部只来自根单位，后者的 \(p\) 次幂商具有 \(\omega\) 权。由 (4)，\(e_\chi[W_i]\ne0\) 已在半局部幂类成立。因此它的根理想像 \(p^{t-1}e_\chi[\mathfrak b_i]\ne0\)。又 \(p^t[\mathfrak b_i]=0\)，阶数随即确定。逐字符类数公式 \(|A_n|=p^{v_p(T_n)}\) 给出 (3) 的后一式。[局部截断对数](FIRST_CASE_LOCAL_GLOBAL_PAIRING.md) · [逐字符类数公式 (4)](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

## 3. 全部二十六个类同时来自三条实际边

三个比值 \(x_i\) 是 \(T(X)=-1/(1+X)\) 的同一轨道，因为 \(a+b+c\equiv0\bmod p\)。且 \(x_i\ne0,-1,\ \Phi(x_i)\ne0\)。式 (4) 是三次轮换结式稿第 1 节的同一个 \(L_n\)，包含其原来的分母和三个取值点。因此可用该稿第 2 节的整结式证书：在 \(2,4,\ldots,52\) 中若有某阶三项全为零，\(p\) 必在其有限例外表内。表中 \(p>3\) 仅 1093 满足第一情形必要的 \(2^{p-1}=1\bmod p^2\)，而 \(S_2(1093)=776\) 又违反第一情形的二阶必要条件。该表还包括同一范围 \(2^{n-1}+1\) 以及偶 Bernoulli 分子的整除例外。由此每个 \(n\) 都至少有一条边适用 (3)。[轮换整结式、Bernoulli 例外和 1093 的排除](FERMAT_ROTATED_RESULTANTS_AND_COMPLEMENTARY_BRANCH.md)

固定这样一个 \(n\)。若实相对类数素于 \(p\)，则镜像权 \(\eta=\varepsilon\omega^{1-n}\) 的普通类群为零。前稿的圆分单位判据与三点相位次数界现均适用：\(A_n\) 循环，其唯一普通 \(p\) 次类域在 \(V\) 的全部上素分裂。此处用到刚核对的 \(p\nmid 2^{n-1}+1\)，以及直至 \(n\) 的偶 Bernoulli 分子全素于 \(p\)。结合 (2)，\(e_\chi[\mathfrak b_i]\in pA_n\)，且所选 \(i\) 的投影有阶 \(p^t\)，即得 (1)。二阶的循环性与逐素分裂另有无条件证明。[二阶与一般权的循环性、逐素分裂，第 3–5 节](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

还能合并这 26 个证人。对每个 \(n\) 将三条边取 (4) 的值并除去共同因子 \(\rho-\rho^2\)，得 \((l_{1,n},l_{2,n},l_{3,n})\in\mathbf F_p^3\setminus\{0\}\)。多项式 \(l_{1,n}+S l_{2,n}+S^2 l_{3,n}\) 最多有两个根。在 \(0,1,\ldots,52\) 中可选同一个整数 \(s\) 避开全部 26 个根集。由 (2)–(4)，\(\mathfrak b=\mathfrak b_1\mathfrak b_2^s\mathfrak b_3^{s^2}\) 的 26 个投影各有阶 \(p^t\)。因这些是不同的 \(p\) 整字符幂等元，\([\mathfrak b]\) 的 Galois 轨道生成的子群含有 \((\mathbf Z/p^t)^{26}\)。额外的实类数假设使这整个子群的上述 26 维部分进入各自分量的 \(p\) 倍。

同理可将 (1) 的权区间延长至已有连续消失定理中的 \(N_p\)：只取满足 \((3n)^{12n^2}<p\) 的偶数 \(n\)。该界使轮换结式非零模 \(p\)，并排除 \(2^{n-1}+1\) 和前 \(n\) 阶 Bernoulli 例外；若需要单个轨道同时给出 \(d\) 个证人，上述合并只须 \(2d<p\)。[全偶阶的整结式与区间界](FERMAT_DYADIC_CUMULANTS_AND_CONSECUTIVE_MOMENTS.md)

## 4. 指数检验与线性范数的范围

在精度 \(p^{t+1}\)，\(\omega(u)\equiv u^{p^t}\pmod {p^{t+1}}\)。所以 (1) 的必要条件可只用有理整数核验：
\[
         \sum_{u=1}^{\lfloor p/3\rfloor}u^{-n p^t}
                    \equiv0\pmod {p^{t+1}}\qquad(n=2,4,\ldots,52).
\]
例如 \(p=205129\) 的二阶和模 \(p\) 为零，除以 \(p\) 后模 \(p\) 为 364。这区分了两种精度；该样本指数原已有其他排除。对任意给定 \(p\)，如某一项仅被 \(p^t\) 整除，且实相对类数素于 \(p\)，则必有一颗非零相位素满足 \(p^t\nmid v_\ell(V)\)。[局部多项式与整数同余核验](verify_twisted_coordinate_root_sums.py)

在唯一有效公共素 \(q\) 的端点，写 \(v_3(V)=u\in\{0,1\}\)，\(V=3^u q^d w^p,\ 1\le d\le p-1\)。则 \(M=E(\sqrt[p]{3^u q^d})\)。当 \(u=0\) 可写成 \(E(\sqrt[p]q)\)。若 \(u=1\)，对 \(3,q\) 上素的赋值表明 \(3,q\) 在 \(E^\times/E^{\times p}\) 独立，因为其绝对分歧指数分别为 \(2,1\)。故此时不可消去 3。

令 \(r=\sqrt[p]V\)，\(D_j=F(\zeta_p^jr)\)。有 \([D_j:F]=p\)，且 \(D_jE=M,\ \operatorname{Gal}(M/E)\) 的 \(p\) 个作用给出 \(D_j/F\) 的全部嵌入。故对每个 \(z\in D_j^\times\)，
\[
           N_{M/E}z=N_{D_j/F}z\in F^\times.
\]
特别是 \(c^2-\rho^k\zeta_p^jr\) 的范数为 \(c^{2p}-\rho^{kp}V\)。即使使用不同 \(j\) 的元素连乘，并允许以 \(E\) 中的元素调整原像，所得范数模 \(E^{\times p}\) 仍是 \(\operatorname{Gal}(E/F)\) 的平凡权。范数原像另行满足 \(S\)-单位条件也保留此性质。因此这种纯根式线性范数不能产生 \(\varepsilon\omega^{n+1}\) 的非平凡单位范数方向（\(2\le n\le52,\ p\ge59\)）。式 (1) 的算术增量来自 \(\rho\zeta_p\) 与实际坐标一起出现的三个因子。所有 26 个和均满足平方整除且满足其余条件的指数仍须另行处理。

## 5. 另一端的 26 组全局幂恒等式

保持各非零相位的重数被 \(p^t\) 整除。这里不加实类数假设。对每个奇数 \(m=3,5,\ldots,53\)，取 \(n=p-m\)，\(w_j\equiv\omega(j)^{-n}\bmod p^t\)。则三条实际边都满足
\[
 \prod_{j=1}^{p-1}
   \left(\frac{A_i-\rho\zeta_p^j B_i}
              {A_i-\rho^2\zeta_p^j B_i}\right)^{w_j}
                      \in E^{\times p^t},\qquad i=1,2,3.                      \tag{5}
\]
整数代表 \(w_j\) 可任取；当 \(t=1\) 可取 \(w_j=j^{m-1}\)。

确实 \(S_n=T_n\bmod p\) 现在是普通的低次正幂和。Faulhaber 公式及奇 Bernoulli 多项式的反射对称性给
\[
   S_{p-m}=\sum_{v=1}^{\lfloor p/3\rfloor}v^{m-1}
     \equiv
     \begin{cases}
          B_m(2/3)/m,&p\equiv1\bmod3,\\
          -B_m(2/3)/m,&p\equiv2\bmod3.
     \end{cases}                                                           \tag{6}
\]
\(p\ge59\) 使所有分母可逆。对 \(m=3,5,7\)，右端在第一支依次为 \(-1/81,1/243,-7/2187\)。对全部 26 项，以整数分解并检验每个素因子，约分后分子合计有 54 颗不同素因子；其中没有一颗满足第一情形所需的 \(2^{p-1}\equiv1\bmod p^2\)。故 \(S_{p-m}\ne0\)，逐字符公式给 \(A_{p-m}=0\)。在 \(p^t\) 次幂版本的根理想正合列
\[
 0\longrightarrow\mathcal O_E^\times/(\mathcal O_E^\times)^{p^t}
 \longrightarrow\mathrm{Sel}_{p^t}(E)
 \longrightarrow\operatorname{Cl}(E)[p^t]\longrightarrow0
\]
取 \(\varepsilon\omega^{p-m}\) 投影，两端均为零，理由同第 2 节。由 (2)，\(W_i\) 落在中项。展开幂等元，所差的归一化因子 \(2(p-1)\) 是 \(p\) 进单位，得到 (5)。

其模 \(p\) 的局部形式可以直接检验坐标，且 \(m=3,5\) 的结论对 \(p\ge7\) 已成立。令 \(\epsilon_3(k)=0,1,-1\) 分别对应模三的 \(0,1,2\) 三类，置
\[
 D_{m,p}(Z)=\sum_{k=1}^{p-1}\frac{\epsilon_3(k) Z^k-
                           \epsilon_3(k+2p)Z^{k+1}}{k^m}\in\mathbf F_p[Z].
\]
则 (5) 使 \(D_{m,p}(B_i/A_i)=0\)。为核对公式，在特征 \(p\) 用
\[
 (Y\partial_Y)^{n-1}\frac{Y}{1-Y}
                  =\frac{\sum_{k=1}^{p-1} k^{-m}Y^k}{1-Y^p}.
\]
将 \(Y=\rho Z,\rho^2 Z\) 代入、相减，在 \(Z\in\mathbf F_p\) 通分后分子是 \((\rho-\rho^2)D_{m,p}(Z)\)，分母为 \(1+Z+Z^2\)。这差值与 (4) 只差负号。对每个指定 \(p\)，可取 \(D_{3,p}\) 与 \(Z^p-Z\) 的公因子，剔除 \(0,-1\) 及 \(\Phi=0\)，逐轨道检查 \(D_{3,p},D_{5,p}\)。例如对 \(7\le p\le5000\) 的 666 个素数，三阶单独只留下 \(p=79,\ \{1,39,77\}\)，五阶排除这一轨道。此有限范围的结果只使用两个相反端的读数。一般指数的判据在检测到无轨道时，已经迫使至少一颗非零相位素的重数不被 \(p\) 整除，从而排除公共型秩一端点。[整多项式恒等式、分子分解、逐素轨道](verify_twisted_coordinate_root_sums.py)

## 6. 在非线性坐标素的指定上素同时分裂

写 \((z_1,z_2,z_3)=(a,b,c)\)。取循环排列 \((i,j,k)\) 及 \(\ell\mid z_k\)。本原性给 \(\ell\nmid z_i z_j\)。因 \(T=-z_i/z_j\bmod\ell\) 满足 \(T^p=1\)，其阶为一或 \(p\)。以下先取阶为 \(p\) 的非线性素，因此 \(\ell\equiv1\bmod p\)。对 \(h\in\mathbf F_p\)、奇数 \(3\le m\le53\)，在 \(E\) 定义只依赖 \(p,t\) 和所选单位根的圆分单位幂类
\[
 U_h=\frac{1+\rho\zeta_p^h}{1+\rho^2\zeta_p^h},\qquad
 C_{m,t}=\prod_{a=1}^{p-1}U_{a-1}^{\,w_{a,m}},\qquad
 w_{a,m}\equiv\omega(a)^{m-1}\pmod {p^t}.
\]
\(h\ne0\) 时分子分母各是 \(1\) 减一个本原 \(6p\) 次根，都是整单位；\(U_0=\rho\)。取 \(E\) 中任一满足 \(\zeta_p\equiv T\bmod\mathfrak l\) 的 \(\ell\) 上素，在 \(\rho\) 的取向上不再加限制。式 (5) 在 \(\mathfrak l\) 的剩余恰为 \(C_{m,t}\)，因为 \(z_i=-\zeta_p z_j\bmod\mathfrak l\)。所有分母均非零，由 \(\ell\ne p,2,3\) 及 \(\mu_3\cap\mu_p=1\) 即得。故对同一颗 \(\mathfrak l\)，全部 26 个 \(C_{m,t}\) 在其剩余域都是 \(p^t\) 次幂，由 Hensel 引理在 \(E_{\mathfrak l}\) 也都是 \(p^t\) 次幂。

令 \(E_N=F(\mu_{p^N})\)，其中 \(N\ge t\)，并取
\[
 H_{N,t}=E_N\big(\sqrt[p^t]{C_{3,t}},\sqrt[p^t]{C_{5,t}},\ldots,
                                    \sqrt[p^t]{C_{53,t}}\big).
\]
因此每颗位于上述指定 \(\mathfrak l\) 上方的 \(E_N\) 素都在 \(H_{N,t}/E_N\) 完全分裂。这里用到 \(E_N\) 已含全部 \(\mu_{p^t}\)，而 \(\mathfrak l\) 在 \(E_N/E\) 的剩余次数可任意。

**次数。** 若 \(p\nmid h(E^+)/h(\mathbf Q(\zeta_p)^+)\)，则
\[
              \operatorname{Gal}(H_{N,t}/E_N)
                       \simeq(\mathbf Z/p^t)^{26}.                         \tag{7}
\]
为证此式，先在 \(E^\times/E^{\times p}\) 工作。设 \(e_d\) 是 \(\Delta=\operatorname{Gal}(E/F)\) 的 \(\omega^d\) 投影。由 \(\iota U_h=U_h^{-1}\) 及 \(U_{-h}=\rho^2/U_h\)，单位类只在 \(\iota\) 负部和奇数 \(d\) 上有分量。对奇数 \(1\le d\le p-2\)，下标平移和幂和正交性给
\[
 e_d[C_{m,t}]=
   \left(\sum_{h\ne0}(h+1)^{m-1}h^d\right)e_d[U_1]
   =-\binom{m-1}{p-1-d}e_d[U_1]\quad\bmod p.                         \tag{8}
\]
此处越界二项式取零，\(h=-1\) 项为零，且 \(d+m-1<2(p-1)\)。取 \(d_m=p+1-m\)，相应系数为 \(-(m-1)\)，而 \(d<d_m\) 的奇权都为零。\(d_m>1\) 时，\(e_{d_m}[U_1]=2e_{d_m}[1+\rho\zeta_p]\)，由 \(1+\rho^2\zeta_p=\rho^2\zeta_p(1+\rho\zeta_p^{-1})\) 即得。此线的完整字符为 \(\varepsilon\omega^{d_m}\)。在第 3 节的实类数假设及 \(p\nmid 2^{m-2}+1\) 下，圆分单位逐字符指数公式保证该值非零。确切地，取其 \(n=m-1,\ k=p-n\) 的单位 \(D_n\)，以 \(s=-\rho\) 对应其定义。故 (8) 在 26 个 \(d_m\) 上形成满秩三角矩阵。[圆分单位非零性的逐字符判据 (8)](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

\(E_N/E\) 为循环 \(p\) 扩张。\(N\ge2\) 时其唯一的次数 \(p\) 子域是 \(E(\mu_{p^2})\)，故 \(E^\times/E^{\times p}\to E_N^\times/E_N^{\times p}\) 的核仅为 \([\zeta_p]\) 这条线。该线在 \(\iota\) 上为正，所以上述 26 个负类升层后仍模 \(p\) 独立；\(N=1\) 时直接成立。在含 \(\mu_{p^t}\) 的域中，这列元素的模 \(p\) 独立意味着在模 \(p^t\) 幂类中生成 \((\mathbf Z/p^t)^{26}\)：给定关系，先模 \(p\) 判定全部指数可除 \(p\)，约去后出现的 \(\mu_p\) 已为 \(\mu_{p^t}\) 中元素的 \(p^{t-1}\) 次幂。归纳及 Kummer 对偶给 (7)。特别在 \(t=1\) 时，(8) 的实际支撑恰为 26 条独立等型线的直和，整个根式空间在 \(\operatorname{Gal}(E/\mathbf Q)\) 下稳定。因此对该层可将完全分裂推广到 \(\ell\) 的所有 \(E_N\) 上素。\(t>1\) 的指定取向分裂直接来自式 (5)；(8) 只计算了模 \(p\) 的支撑。

首层可精确识别。由于对每个 \(d_m\) 都有 \(e_{d_m}[U_1]=2D_{m-1}\)，(8) 给出 \(\langle[C_{m,1}]\rangle_m=\bigoplus_{n=2,4,\ldots,52}\mathbf F_pD_n\)。故 \(H_{1,1}/E\) 正是第 3 节 26 个普通不分歧 \(p\) 次类域的合成。对任意 \(t,N\)，\(E_N(\sqrt[p]{C_{m,t}}:m)=E_NH_{1,1}\)。特别地，\(V\) 的全部上素和三个坐标的所有非线性素的全部 \(E\) 上素在同一个次数 \(p^{26}\) 的普通不分歧扩张中完全分裂。这使每颗非线性坐标素在上述 26 个普通类群分量的投影都属于 \(pA_n\)。[原类域及 \(V\) 的逐素分裂](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

**可检测的有理素。** 若 \(\ell\equiv2\bmod3\)，则 \(\ell\equiv1\bmod p\) 使 \(U_h\bmod\mathfrak l\) 位于 \(\mathbf F_{\ell^2}/\mathbf F_\ell\) 的范数一群，其阶 \(\ell+1\) 素于 \(p\)。此时局部幂条件自动成立。若 \(\ell\equiv1\bmod 3p\)，则在 \(\mathbf F_\ell\) 中选 \(\zeta_p=T\) 及任一本原三次根 \(\rho\)，对每个 \(m\) 必有
\[
           C_{m,t}^{\,(\ell-1)/p^{\min(t,v_p(\ell-1))}}=1
                    \quad\bmod \ell.                                      \tag{9}
\]
例如 \(p=59,\ell=709,\rho=227,\zeta_p=551\) 时，\(C_{3,1}^{12}\equiv170\bmod709\)，展示了该指定剩余检验可以给出非平凡值。样本不假定存在费马点。若原坐标素属于线性支 \(T=1\)，就没有满足上述取向的 \(\mathfrak l\)；代入式 (5) 得到未平移的 \(\prod_j U_j^{w_{j,m}}\)。可取 \(w_{-j,m}=w_{j,m}\)，配对 \(U_j U_{-j}=\rho^2\) 后只剩一个六次单位根，已能开 \(p^t\) 次根。[三角系数及具体剩余的核验](verify_twisted_coordinate_root_sums.py)
