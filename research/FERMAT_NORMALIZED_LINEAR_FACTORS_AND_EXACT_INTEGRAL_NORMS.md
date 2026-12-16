# 三条线性因子的归一化与共轭乘积的整范数判据

设 \(a^p+b^p+c^p=0\) 是本原第一情形的假想整数点，\(p\ge59\)。本稿研究下述一个分支。置 \(F=\mathbf Q(\rho),\ E=F(\zeta),\ V=a^{2p}+a^pb^p+b^{2p},\ M=E(\sqrt[p]V)\)，其中 \(\rho,\zeta\) 分别为本原三次、\(p\) 次单位根。三以外恰有一颗素 \(q\) 的 \(V\) 重数不被 \(p\) 整除，三个有向坐标比在 \(q\) 都是三次单位根，且 \(\operatorname{ord}_p(q)=p-1\)。在删去 \(p\) 上素的 \(M\) 的 \(p\)-类群中，取 \(\iota\) 负、复共轭正部，其模 \(p\) 维数为一。这里 \(\iota\) 交换两本原三次根并固定 \(\zeta,\sqrt[p]V\)，\(\sigma_t\) 固定 \(\rho,\sqrt[p]V\) 且送 \(\zeta\) 到 \(\zeta^t\)。写 \(\chi_n=\varepsilon\omega^n\)，\(\varepsilon(\iota)=-1,\ \omega(\sigma_t)=t\bmod p\)。以下命题均为【本稿推导】，依赖此前对该分支的类群转移及三条坐标的实际局部导数。[类群转移，式 (1)](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md) · [一次矩与实际局部导数，§§1、4](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md)

## 1. 归一化后的线性因子

循环取 \((A_i,B_i)=(a,b),(b,c),(c,a)\)，\(d_i=A_i-B_i\bmod p\)，并定义
\[
        L_{i,t}=\frac{A_i-\rho\zeta^tB_i}{1-\rho^2\zeta^t}
         \quad(t\in\mathbf F_p^\times).
                                                               \tag{1}
\]
每个 \(L_{i,t}\) 都是 \(M/E\) 的精确元素范数，在每个有限完成都有整范数原像。若 \(d_i\ne0\)，则即使允许在 \(p\) 上有分母，\(L_{i,t}\) 也没有整范数原像。特别地，至少两条边具有这一性质。

**证明。** 分母是圆分单位，因为 \(\rho^2\zeta^t\) 的阶为 \(3p\) 且 \(\Phi_{3p}(1)=1\)。故 (1) 为代数整数，它的主理想是整理想的 \(p\) 次幂，且支撑限于 \(V\) 的非零相位素。这里非零相位指三个有向比中至少一个模该素不是三次单位根。[三条边的根理想，式 (2)](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md)

在 \(p\) 上，\(M/E\) 完全分裂。在不分歧素处，目标赋值被 \(p\) 整除即足够。若三分歧，则 \(3\mid V\)，从而 \(a,b,c\) 模三全等且非零。因 \(\rho\equiv1\) 且 \(\zeta^t\not\equiv1\)，(1) 的剩余是 \(B_i\equiv\pm1\)，故当地可开 \(p\) 次根。在 \(q\) 的两颗 \(E\) 上素中，选使 \(A_i/B_i\equiv\rho^2\) 的那颗。它存在，因为 \(q\) 分裂于 \(F\)，\(A_i/B_i\) 的模 \(q\) 阶恰为三。此处 \(L_{i,t}\equiv B_i\rho^2\)，属于 \(\mathbf F_q^\times\)，而 \(p\nmid q-1\)。剩余可开根，主单位亦可开根。因此可能剩下的局部范数障碍只有 \(q\) 的另一颗上素，这里用到了 \(q\) 在 \(E/F\) 剩余次数满。Hilbert 符号的乘积公式使最后一项也为一，循环 Hasse 范数定理遂给出精确元素范数。在单一完成域，非负目标赋值使原像赋值非负；在分裂的完成代数中可取 \((L_{i,t},1,\ldots,1)\)。[循环 Hasse 范数定理](https://doi.org/10.1112/blms.12978)

令 \(e_2\) 为 \(\chi_2\) 幂等元，\(P_2\) 为逐系数非负的整数提升。若 \(L_{i,t}=Ny\) 且 \(y\) 在 \(p\) 外整，则 \(L_{i,t}^{P_2}=N(y^{P_2})\)，右端仍有这样的原像。复共轭负部的普通单位模 \(p\) 只有根单位，且其中的 \(p\) 部被 \(\iota\) 固定，故 \(P_2\) 作用于 (1) 的分母得到一个普通单位的 \(p\) 次幂。以此单位校正原像，得到 \(\sigma_t\alpha_i\) 在 \(p\) 外整的范数原像，其中 \(\alpha_i=(A_i-\rho\zeta B_i)^{P_2}\)。逆用 \(\sigma_t\) 后，原像的非野素支撑只能在非零相位素。那些素的属域读数都为零，与 \(I(y_i)=\lambda d_i,\ \lambda\ne0\) 冲突。三条 \(d_i\) 不全为零，因为 \(a+b+c\equiv0\bmod p,\ p\nmid abc,\ p>3\)；其和为零，所以至少两条非零。[整范数与分裂素赋值的一次矩](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md)

## 2. 理想主化后精确校正元素范数

以下引理也适用于两层数域上的其他字符。设 \(M/E\) 次数 \(p\) 且为 Galois 扩张，有阶与 \(p\) 互素的有限交换群 \(H\) 在该扩张上等变作用。取 \(H\)-稳定的有限素集 \(S\) 及全部上素。对 \(x\in E^\times,\ (x)_S=\mathfrak a^p\)，称原像满足指定理想等式，是指同时有
\[
                       Ny=x,\qquad (y)_S=j\mathfrak a ,
                                                               \tag{2}
\]
其中 \(j\) 为理想延拓。若 \([x]\in E^\times/E^{\times p}\) 所在的各字符在 \(U_{E,S}/U_{E,S}^p\) 中都消失，则 (2) 成立当且仅当 \(j[\mathfrak a]=0\) 于 \(S\)-类群。特别当 \(x\) 在 \(S\) 外整时，满足 (2) 的 \(y\) 亦在 \(S\) 外整。

证明只需检查主元的单位因子。对所有满足 \(j[\mathfrak a]=0\) 的上述 \(x\)，取 \((u)_S=j\mathfrak a\)。则 \(Nu/x\in U_{E,S}\)。其在 \(U_{E,S}/NU_{M,S}\) 的类与主元选择无关，且乘 \(x\) 以 \(b^p,\ b\in E^\times\) 时可乘 \(u\) 以 \(b\)，故此类给出 \([x]\) 的 \(H\)-等变群同态。此目标是 \(U_{E,S}/U_{E,S}^p\) 的商，因而在指定字符上为零。取 \(v\in U_{M,S}\) 使 \(Nv=Nu/x\)，\(y=u/v\) 即得 (2)。反向从主理想等式直接得出。

## 3. 共轭乘积的充要条件

写 \(S_p=\{v\mid p\}\)。用实际代数整数构造
\[
 D_{i,t}=L_{i,t}L_{i,-t}
       \big(\iota L_{i,t}\,\iota L_{i,-t}\big)^{p-1},\qquad
 x=\prod_{i,t} D_{i,t}^{\,m_{i,t}},\quad m_{i,t}\in\mathbf Z_{\ge0}.
\]
则有
\[
  x\in N_{M/E}\big(\mathcal O_M[1/p]\setminus\{0\}\big)
   \quad\Longleftrightarrow\quad
          \sum_{i,t}m_{i,t}\,t^2d_i=0\quad\text{于 }\mathbf F_p.           \tag{3}
\]
满足右边时，原像还可满足 (2)，取 \(S=S_p\)。若 \(p\equiv2\bmod3\)，式 (3) 的左边亦可换为普通整范数，并可取 \(S=\varnothing\) 满足 (2)。

**证明。** 幂类 \([D_{i,t}]\) 是 \((1-\iota)(1+\sigma_{-1})[L_{i,t}]\)。所以 \([x]\) 只有 \(\chi_n\) 偶权。在普通虚单位群中，\(n=0\) 分量为零，因为普通单位的该分量消失，而 \(\mathrm{Cl}(E)\{p\}^{\chi_0}=0\)：取至 \(F\) 的范数及延拓，其复合在 \(\Delta\)-固定部分上乘 \(p-1\)，且 \(F\) 类数一。其余偶权在 \(U_{E,S_p}/U_{E,S_p}^p\) 均为零，因为普通单位在这些权为零且 \(p\) 上素被 \(\Delta\) 固定。对 \(S=\varnothing\) 亦然。

令 \((x)=\mathfrak a^p\)，根理想类由 \([x]\) 等变确定。在 \(\chi_2\) 上，三条边分别对应同一阶 \(p\) 直线的 \(d_i\) 倍元，固定一个公共非零标度。\(e_2[D_{i,t}]=4t^2 e_2[L_{i,1}]\)，故 (3) 右边恰给出根理想类的权二投影为零。于 \(S_p\)-类群，其他偶权上的阶 \(p\) 底类皆主化，而权二的阶 \(p\) 底类延拓单射。因此 (3) 右边成立时，§2 产生满足 (2) 的精确原像。若 \(p\equiv2\bmod3\)，普通类群到删素类群的核之 \(\iota\) 负部为零，故可在普通理想群作同一构造。[删素类群的延拓，式 (1)](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md) · [野素类群及惰性分支](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

为证必要性，设 \(x=Ny,\ y\in\mathcal O_M[1/p]\)。则 \(x^{P_2}=N(y^{P_2})\)，原像支撑在野素与非零相位素。另一方面，\(x^{P_2}\) 与某一固定非零权二坐标 \(\alpha_j\) 的幂 \(\alpha_j^k\) 相差一个底域 \(p\) 次幂 \(b^p\)，其中 \(k d_j=4\sum m_{i,t}t^2d_i\)。两端的非野素因子都在非零相位，故 \(b\) 也仅能在这些素有非零赋值。以 \(b\) 校正原像后，一次矩为零，因为所有可能的非野素支撑的属域读数都为零。但范数为 \(\alpha_j^k\) 的任意原像都满足 \(I=k\lambda d_j\)，这是一次矩公式的可加性（范数一元的矩为零）。故 \(k=0\bmod p\)，得到必要性。此步处理了未必满足 (2) 的任意整原像。[一次矩对范数解的不变性，§1](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md)

## 4. 一个整范数同时保留多少个非零字符

取模 \(p\) 的本原根 \(t\)。可取 \(s\in\{0,\ldots,52\}\) 使
\[
                 B=D_{1,1}D_{2,1}^{s}D_{3,1}^{s^2}
\]
在 \(n=2,4,\ldots,52\) 的每一个 \(\chi_n\) 都非零。理由是各 \([L_{i,1}]\) 的这些投影与未归一化线性因子的投影相同，\(D\) 对每个投影乘四。以前的三边导数计算给出每一权的三个读数不全为零，最多排除两个 \(s\)。共有 26 权，53 个候选足够。[三边导数与同一组系数，§§2–3](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md)

对偶数 \(j\)，记 \(h_j\) 为 \(-t^j\bmod p\) 的最小正代表，置 \(R_j(B)=(\sigma_t B)B^{h_j}\)。此运算在每个 \(\chi_n\) 上乘 \(t^n-t^j\)。于是 \(R_2(B)\) 满足 (3)，却在 \(n=4,6,\ldots,52\) 的 25 个字符全非零。这给出一个指定理想等式成立的 \(p\) 外整范数，其共轭幂类张成的空间维数至少 25。

在普通类群中，若 \(p\equiv1\bmod3\)，上述延拓的额外像位于野素类群的 \(P=\mathrm{Gal}(M/E)\) 固定部分。其 \(\iota\) 负部维数至多一，因为它包含于一个有限循环 \(\mathbf Z_p[\zeta_p]\)-模的 \((1-\zeta_p)\) 扭元。故至多有一个额外的偶权 \(n_*\) 须消去。若存在，取 \(R_{n_*}(R_2(B))\)，否则取 \(R_2(B)\)。其全部根理想分量普通主化，由 §2 取得真正的代数整数原像，仍保留上述 25 权中的至少 24 权。若 \(p\equiv2\bmod3\) 则 25 权全保留。此处的独立性指共轭幂类所张空间的维数，由阶与 \(p\) 互素的字符幂等元给出。[普通野素类的循环模证明](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

## 5. 给全部乘积固定同一颗有理分母素

对 §3 的所有非负整乘积 \(x\)，可以预先选定一颗在 \(M/\mathbf Q\) 完全分裂且不整除 \(3pV\) 的有理素 \(\ell\)，使每个 \(x\) 有精确原像，其普通分母只含 \(\ell\) 上的至多两颗固定素，每颗指数至多一。若 \(p\equiv2\bmod3\)，一颗固定的 \(M\) 素就足够。允许 \(p\) 分母时，任意 \(p\) 都只须再取一颗固定的非野素。(3) 右边非零时至少一颗非野分母素必需，其位置可从无穷多候选中预选。

为证，固定 \(S=\varnothing\) 或 \(S_p\)，记 \(J(x)=j[\mathfrak a]\)，\((x)_S=\mathfrak a^p\)。这是对幂类可加的 \(H=\langle\Delta,\iota\rangle\)-等变映射。§3 所用的转移表明，在这些 \(x\) 张成的空间上，其像有一个非零字符 \(\chi_2\)，普通分裂情形至多再有一个不同的字符 \(\chi_{n_*}\)，各自至多一维。每个 \(x\) 均为精确元素范数，由 §1 及共轭相容性即得。选一个实际乘积 \(x_0\)，使 \(J(x_0)\) 在出现的每个字符上非零。因为这些像由实际因子张成，而负指数模 \(p\) 可改为非负，此选择可行。若像二维，取 \(\mathbf F_p^\times\) 的生成元 \(t\)，再取 \(x_1=\sigma_t x_0\)。两者的 \(J\) 像线性无关，因为两字符在 \(\sigma_t\) 上不同。

取 \(\sigma\sqrt[p]V=\zeta\sqrt[p]V\)，初取解 \(Nu=x_0\)。其普通主理想有分解 \((u)=j\mathfrak a_0\,\mathfrak B^{\sigma-1}\)，这里先用普通根理想 \(\mathfrak a_0\)。由普通 Hilbert 类域的 Chebotarev 定理，可选一颗在 \(M/\mathbf Q\) 完全分裂的有理素 \(\ell\nmid3pV\)，及其 \(M\) 上素 \(\mathfrak P\)，使 \([\mathfrak P]=[\mathfrak B]\) 于普通类群。这用到普通 Hilbert 类域在 \(\mathbf Q\) 上正规，且指定 Artin 元固定 \(M\)。以适当的 \(w^{\sigma-1}\) 校正 \(u\)，保持范数且得到
\[
              (u)=j\mathfrak a_0\,\sigma\mathfrak P/\mathfrak P.
\]
特别，单独对 §1 任一 \(d_i\ne0\) 的线性因子作同一论证，原像的最小分母素数也恰为一，且可取指数一。此处单独选择的素可随线性因子改变。[差分理想的构造与完全分裂素，§§1、3](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md)

对任一 \(x\)，取 \(0\le r_0,r_1<p\) 表示 \(J(x)=r_0J(x_0)+r_1J(x_1)\)，一维时略去第二项。\([x/(x_0^{r_0}x_1^{r_1})]\) 只含 §3 的普通虚单位非平凡偶权，且根理想延拓为零。因此 §2 给出具有指定分式理想的精确原像 \(v\)。将 \(v\) 乘以 \(\prod_{k=0}^{r_0-1}\sigma^k u\)，若需要，再乘 \(\prod_{k=0}^{r_1-1}\sigma^{tk}(\sigma_tu)\)。令 \(\mathfrak P_1=\sigma_t\mathfrak P\)。各相邻因子的零、极理想相消，给出精确原像 \(y\) 及
\[
 (y)_S=j\mathfrak a\,
 \frac{\sigma^{r_0}\mathfrak P}{\mathfrak P}\,
 \frac{\sigma^{t r_1}\mathfrak P_1}{\mathfrak P_1}.
                                                               \tag{4}
\]
两分式位于同一有理素之上；二维时它们落在不同的 \(M/E\) 轨道，因为 \(\ell\) 在 \(E/\mathbf Q\) 完全分裂且 \(\sigma_t|_E\ne1\)。公式适用于整个乘法族，预选的 \(\ell,\mathfrak P,\mathfrak P_1\) 与指数 \(m_{i,t}\) 无关。

## 6. 以两层元素范数判定一层整范数

写 \(z=\pi/\bar\pi\)，\(q=\pi\bar\pi\)，\(B'=M(\sqrt[p]z)\)。对 §3 全部 \(x\)，有另一条充要条件
\[
 x\in N_{M/E}\big(\mathcal O_M[1/p]\setminus\{0\}\big)
       \quad\Longleftrightarrow\quad x\in N_{B'/E}(B'^\times).          \tag{5}
\]
尤其当 \(p\equiv2\bmod3\) 时，右边的纯元素范数问题完全判定普通整范数。这一结论可逐层使用循环范数定理证明。

若 (3) 的同余成立，取 §2 构造的 \(y\)，其在 \(p\) 外的支撑只在非零相位，\(Ny=x\)。这些位置以及 \(p\) 上素都在 \(B'/M\) 分裂，其余位置是不分歧单位范数，故循环 Hasse 定理给 \(y=N_{B'/M}\gamma\)。反过来，设 \(x=N_{B'/E}\gamma\)。以 \(P_2\) 投影，令 \(y=N_{B'/M}(\gamma^{P_2})\)；\(B'/\mathbf Q\) 正规，给群环中每个底域自同构任选一个延拓，范数相容即足够。在上层不分歧且惰性的任一素，\(v(y)\) 被 \(p\) 整除。照 §3 写 \(N_{M/E}y=\alpha_j^k b^p\)，\(b\in E^\times\) 的支撑只在非零相位，故 \(I(y/b)=0\)。由一次矩公式得 \(k=0\bmod p\)，从而 (3)、(5) 成立。[属域在野素及非零相位的分裂](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md)

更一般地，取未经过 \(\sigma_{-1}\) 对称化的乘积
\[
        X=\prod_{i,t}\big(L_{i,t}(\iota L_{i,t})^{p-1}\big)^{r_{i,t}},
        \qquad b_X=\sum_{i,t}r_{i,t}t^2d_i,\qquad r_{i,t}\ge0 .
\]
记 \(T=M(\sqrt[p]3),\ K=T(\sqrt[p]z)\)。则 \(X\) 总是 \(T/E\) 的元素范数，且
\[
                    X\in N_{K/E}K^\times\quad\Longleftrightarrow\quad b_X=0 .
                                                                    \tag{6}
\]
若 \(b_X\ne0\)，\(X\) 在 \(T/E\) 的每个全局范数原像都在 \(pV\) 以外有分母。

先验明 \(X\) 是 \(K/E\) 的处处局部范数。该扩张各处局部次数至多 \(p\)。三上 \(\iota\) 固定剩余域，故每个 \(L_{i,t}(\iota L_{i,t})^{p-1}\) 的剩余为 \(p\) 次幂；这些元素皆为单位。在两颗 \(q\) 上，普通单位均可局部开 \(p\) 次根，因为模 \(p\) 剩余单位只接收 \(\Delta\) 的权一，而底域权一的两个单位生成元 \(\zeta,J\) 在此均可开根。另外 \(1-\zeta^t\) 在此也可开根：\(\sigma_{-1}\) 在当地单位幂类上乘 \(-1\)，而 \(1-\zeta^{-t}=-\zeta^{-t}(1-\zeta^t)\) 给相同幂类。原线性因子的剩余，在两取向分别为 \(B_i\rho(1-\zeta^t)\) 及 \(B_i\rho^2(1-\rho^2\zeta^t)\)；\(B_i,\rho\) 的剩余都可开根。这就处理了 (1) 在两处的全部单位因子。野素 \(K/E\) 完全分裂，其他不分歧位置可用 \(p\) 倍赋值。[公共素处的权一单位 \(\zeta,J\)，§7 的式 (7) 后](FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md) · [三维根式域的局部次数及范数障碍，§§2–3](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

该三维扩张的局部范数模全局范数群在 \(\iota\) 的负部只有 \(\chi_2\) 权；其 \(\iota\) 正部在过到 \(T/E\) 时接收 \(\bigwedge^2\mathrm{Gal}(T/E)\) 的平凡 \(\iota\) 作用。并且 \(E^{\times p}\subset N_{K/E}K^\times\)，所以范数障碍对模 \(p\) 幂类是等变线性映射。\(X\) 的幂类为 \(\iota\) 负部，故在 \(T/E\) 的障碍为零。在 \(K/E\) 只须检查 \(e_2[X]\)，而此投影正是同一条权二线的 \(2b_X\) 倍元（取三边的共同标度）。该线的非零元素在 \(B'/E\) 已有非零范数障碍，故 (6) 成立。[奇数 \(p\) 的幂范数引理与外平方投影，§§2–3](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

最后，假如 \(X=N_{T/E}\gamma\) 且 \(\gamma\) 在 \(pV\) 以外整，取 \(y=N_{T/M}(\gamma^{P_2})/b\)，其中 \(X^{P_2}=\alpha_j^k b^p\)，仍有 \(b\) 仅支撑于非零相位，且 \(kd_j=2b_X\)。则 \(N_{M/E}y=\alpha_j^k\)。在 \(pV\) 外所有 \(y\) 的赋值均非负，而范数是单位，故全为零。在 \(pV\) 内，只有 \(M/E\) 分裂且 \(z\) 不能开根的素会贡献一次矩。这样的原素一定是三、\(q\) 以外的共同零相位，且在底域当地有 \([V]=0,\ [3]\ne0\)。所以它在 \(T/M\) 惰性，\(y\) 的赋值被 \(p\) 整除，校正因子 \(b\) 在此是单位。于是 \(I(y)=0\)，迫使 \(b_X=0\)。这证明了非零时的分母断言。[所有共同零相位的定向公式及双范数分母，§§1、5](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

要由这些等价式导出反证，尚须从费马点另行构造一件 (3) 右端非零的整范数，或一件 (6) 右端非零的 \(K/E\) 元素范数。第一种构造可以使用 (5)，免去直接证明原像的整性。
