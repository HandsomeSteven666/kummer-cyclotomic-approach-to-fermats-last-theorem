# 满剩余次数的模糊类、二阶循环升阶与转移的确切深度

设 \(a^p+b^p+c^p=0\) 为假想本原第一情形点，\(p\ge59\)。在 \(V=a^{2p}+a^pb^p+b^{2p}\) 的三以外，恰有一颗重数不被 \(p\) 整除的素 \(q\)；它是三条边的公共零相位素，并满足 \(\operatorname{ord}_p(q)=p-1\)。置 \(F=\mathbf Q(\rho)\)、\(E=F(\zeta_p)\)、\(M=E(\sqrt[p]V)\)，\(\rho\) 是本原三次单位根。令 \(P=\langle\sigma\rangle=\operatorname{Gal}(M/E)\)、\(\sigma\sqrt[p]V=\zeta_p\sqrt[p]V\)。固定正实根以延拓 \(\Delta=\operatorname{Gal}(E/F)\) 及交换 \(\rho,\rho^2\) 的 \(\iota\)。记 \(\omega\) 为圆分字符，\(\varepsilon\) 为 \(\iota\) 上的符号，\(\chi_j=\varepsilon\omega^j\)，\(c\) 为实际复共轭。\(S\) 取 \(p\) 上全部素。令
\[
  A=\operatorname{Cl}(\mathcal O_{M,S})\{p\}^{\iota=-1},\quad
  X=A^{c=1},\quad Y=A^{c=-1},\quad
  D_j=\operatorname{Cl}(E)\{p\}^{\chi_j},\quad Y_j=A^{\chi_j}\ (j\ \text{偶}).
\]
以下令 \(j_{M/E}\) 为理想延拓，\(N\) 为理想或元素范数，\(\theta=\sigma-\sigma^{-1}\)。下文的秩一指 \(\dim_{\mathbf F_p}X/pX=1\)。

**定理【本稿推导】。** 若秩一，写 \(\nu=v_p(T_2)\)，\(T_2=\sum_{u=1}^{\lfloor p/3\rfloor}\omega(u)^{-2}\)，则 \(\nu\ge2\) 且
\[
 \begin{gathered}
     Y_2\simeq\mathbf Z/p^{\nu+1},\qquad
     \theta X=Y_2[p]=j_{M/E}\big(D_2[p]\big)\ne0,\\
     (\sigma-1)A= p^\nu Y_2,\qquad
     N:Y_j\xrightarrow{\sim}D_j,\quad
     j_{M/E}|_{D_j}=p\,N^{-1}\quad (j\ne 2,\ j\ \text{偶}).             \tag{1}
 \end{gathered}
\]
由此，生成元为阶 \(p^2\) 或更高的循环分量与其阶 \(p\) 子群在延拓后主化可以同时发生。权二给出一个被迫升高一阶的分裂类群，其旧阶 \(p\) 类确实存活。对于指数至多 \(p^\nu\) 的负部类群商，\(P\) 的作用全为平凡。本文还确定 26 个实单位字符的精确 \(S\)-单位范数，并从实际坐标理想的普通主化取得至少 \(24(p-1)\) 个半局部独立的范数一普通单位幂类。

## 1. 模糊类与单位范数之间的字符移位

对 \(S=\varnothing\) 或 \(S=\{v\mid p\}\)，设 \(I_{M,S}\) 是 \(S\) 以外的分式理想群，\(U_{E,S},U_{M,S}\) 为相应单位群。模糊类指 \(P\) 固定的理想类，其中由 \(P\) 不变理想表示的子群记作 \(\mathrm{Am}_{\mathrm{st}}\)。定义
\[
       Q_S=(U_{E,S}\cap N M^\times)/N U_{M,S}.
\]
此群被 \(p\) 消去。对每个 \(j\not\equiv0\bmod(p-1)\)，有自然同构（选择上述 \(\sigma\) 后）
\[
 \frac{(\operatorname{Cl}(\mathcal O_{M,S})\{p\}^{P})^{\chi_j}}
              {j_{M/E}(D_j)}
         \simeq (Q_S)^{\chi_{j+1}}.                                    \tag{2}
\]
先在全类群中，若 \(\mathfrak a^{\sigma-1}=(b)_S\)，则 \(Nb\) 是 \(E\) 的 \(S\)-单位。选取不同的 \(b\) 只改变一个 \(S\)-单位范数，改变理想代表也不改变 \(Nb\) 的商类。若 \(Nb=Nu\)、\(u\in U_{M,S}\)，则由 Hilbert 90，\(b/u=\gamma^{\sigma-1}\)；用 \(\gamma\) 改变理想代表后它被 \(P\) 固定。反之，给定 \(b\in M^\times\) 使 \(Nb\) 为 \(S\)-单位，则 \((b)_S\) 在每个 \(P\) 置换轨道上的赋值和为零，从而是某个 \(\mathfrak a^{\sigma-1}\)。这证明 \(\operatorname{Cl}(\mathcal O_{M,S})^P/\mathrm{Am}_{\mathrm{st}}\simeq Q_S\)，亦说明对于惰性素，零和条件强迫该素赋值为零。[Lemmermeyer 的模糊类与单位范数公式](https://arxiv.org/abs/1309.1071)

在这个具体同构中，若 \(h^{-1}\sigma h=\sigma^d\)，则 \(\sigma-1\) 作用在 \(h\mathfrak a\) 上，主元可取 \(h\prod_{k=0}^{d-1}\sigma^k b\)。其范数为 \(h(Nb)^d\)。故被映到的单位商类比理想类字符多乘 \(\omega\)，因为 \(d\equiv\omega(h)^{-1}\bmod p\)；\(\iota\) 不改变字符。对 \(I_{M,S}^P/j_{M/E}I_{E,S}\) 的生成元，只须保留分歧素：在 \(q\) 上两颗素分别被 \(\Delta\) 固定，而三若分歧则每个上素被 \(\iota\) 固定。因此这个商在 \(\chi_j\)、\(j\ne0\) 上为零。又 \(E\) 的 \(p\) 上素被 \(\Delta\) 固定，底域这部分的删素类群等于普通类群。对上面的同构取 \(p\) 部及字符，即得 (2)。

## 2. 端点上的 \(P\) 作用与所有偶权的 \(S\)-单位范数

已有的整属商及秩一判据给出
\[
  X=\mathbf F_p(\chi_1),\quad \theta Y=0,\quad
  0\longrightarrow\theta X\longrightarrow Y\xrightarrow{N}
                  D^-\longrightarrow0,\quad
  \theta X\subseteq Y_2[p],
\]
其中 \(D^-=\operatorname{Cl}(E)\{p\}^{\iota=-1,c=-1}\)，并且 \(D_1=0\)。底域实相对 \(p\) 类群为零。由于 \(Y\) 被 \(P\) 固定，任一 \(y\in Y\) 满足 \(j_{M/E}Ny=p y\)。特别在每个偶 \(j\ne0\) 有 \(j_{M/E}D_j=pY_j\)。二阶矩的循环性及真实非零相位重数为 \(p\) 倍已有独立证明，故 \(D_2\) 循环且有阶 \(p^\nu,\nu\ge2\)。[整属商、秩一等价条件及范数，第 1–4 节](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md) · [坐标根理想给出的平方整除](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md)

在 (2) 取 \(S=\{v\mid p\}\)、\(j=1\)。\(\chi_2\) 在 \(c\) 上为负，在 \(\iota\) 上也为负，而底域 CM 普通单位的负部只含根单位，根单位的 \(p\) 部在 \(\iota\) 上为正。\(p\) 上素的赋值模又没有非平凡的 \(\Delta\) 分量。故 \((U_{E,S}\otimes\mathbf Z_p)^{\chi_2}=0\)，(2) 给 \((A^P)^{\chi_1}=0\)。由于 \(X=\mathbf F_p(\chi_1)\)，必有 \(\theta X\ne0\)。

再在 (2) 取 \(j=2\)。左端是 \(Y_2/pY_2\)。右端的维数至多一，因为 \(\chi_3\) 的底域普通单位格为秩一的实字符格，且允许 \(p\) 分母后该权格不变。由于 \(Y_2\) 满射到非零的 \(D_2\)，它是非零循环群。核 \(\theta X\) 的阶为 \(p\)，故 \(|Y_2|=p^{\nu+1}\)、\(\theta X=Y_2[p]\)。范数在唯一的阶 \(p^2\) 子群上满射到 \(D_2[p]\)，而延拓复合范数为乘 \(p\)，遂得 \(j_{M/E}(D_2[p])=\theta X\)。最后 \((\sigma-1)A=\theta A\) 因为 \(\sigma+1\) 是 \(\mathbf Z_p[P]\) 的单位。其余偶权没有核。这证明 (1)，包括 \(|Y|=p|D^-|\)。

对每个偶数 \(2\le j\le p-3\)，若 \(D_j\ne0\)，(2) 的左端 \(Y_j/pY_j\) 非零，而 \(\chi_{j+1}\) 底域 \(S\)-单位的 \(p\) 格等于普通的秩一格 \(\mathcal U_E^{\chi_{j+1}}\)，其中 \(\mathcal U=U\otimes\mathbf Z_p\)。右端因此必须包含该格模 \(p\) 的唯一整条线。因为底域单位的 \(p\) 次幂都已经是单位范数，得到精确等式
\[
 (N\mathcal U_{M,S})^{\chi_{j+1}}
       =(N\mathcal U_M)^{\chi_{j+1}}
       =p\,\mathcal U_E^{\chi_{j+1}}.                                \tag{3}
\]
同时这条底域单位线全部是全局元素范数，见 \(Q_S\) 的分子。已知 \(j=2,4,\ldots,52\) 的全部 26 个 \(D_j\) 非零，于是 (3) 点名 26 个 \(S\)-单位范数亏一维的实际字符。这里不需要另为每个权构造局部标量。

## 3. 何种 Heisenberg 扩张能够排除秩一

由 (1)，凡从 \(A\) 取指数不超过 \(p^\nu\) 的 \(P\) 稳定商，其 \(P\) 作用皆平凡，因为 \((\sigma-1)A=p^\nu Y_2\)。模 \(p^{\nu+1}\) 后这个作用确实非平凡。特别在实相对底域类群 \(D^+=0\) 时，
\[
    X\text{ 的秩为一}\quad\Longleftrightarrow\quad
                 P\text{ 平凡作用于 }A/pA .                           \tag{4}
\]
反向只用当 \((\sigma-1)A\subset pA\) 时，\(A/pA\) 等于 \(A/((\sigma-1)A+pA)\)。后者由整属商在 \(c=1\) 处恰有一条 \(\chi_1\) 直线。正向使用了 (2) 对权一、权二的限制和 \(D_2\ne0\)。

因此，若有一个 \(E\) 上阶 \(p^3\)、指数 \(p\) 的 Heisenberg 扩张，包含 \(M\)，在 \(M\) 上处处不分歧且全部 \(p\) 上素完全分裂，并且其相对 \(M\) 的两维阿贝尔群在 \(\iota\) 上为负，则它已排除秩一。因为该两维商上 \(P\) 必须非平凡作用：一个群模阿贝尔正规子群为循环，若对该子群的作用平凡，整个群即阿贝尔。此结论也适用于先取全部共轭后能得到该负部 \(P\) 商的构造。旧稿第 3 节用 \(z=\pi/\bar\pi\) 及元素范数构造的全局提升尚未证明这些局部条件。若只检验群环上的长度二关系，初等非阿贝尔商仍有形式模型；式 (2) 以实际模糊类排除这个模型。[显式 Heisenberg 提升及其局部条件](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

数目的限制仍有精确的代数模型。任取 \(\nu\ge2\) 和各 \(D_j\) 的给定循环阶，令 \(X=\langle x\rangle\simeq C_p\)、\(Y_2=\langle y\rangle\simeq C_{p^{\nu+1}}\)，在其余位置取 \(Y_j=D_j\)。在 \(Y\) 上令 \(\sigma=1\)，置 \(\sigma x=x+p^\nu y\)，并令 \(x,y\) 各有 \(\chi_1,\chi_2\) 字符。这个作用满足 \(h\sigma h^{-1}=\sigma^{\omega(h)\bmod p}\)，而 \(P\) 在 \(Y_2/p^\nu Y_2\) 平凡。范数在 \(Y_2\) 是按阶降低一级的商，在其余 \(Y_j\) 是恒等，在 \(X\) 为零。延拓在 \(D_2\) 把生成元送至 \(py\)，其余 \(D_j\) 上乘 \(p\)。此时 \(Nj=p,\ jN=\sum_{k=0}^{p-1}\sigma^k\)。此模型只验证这些有限群和映射的相容性。

## 4. 普通主化在野素给出的相对单位

对 \(n=4,6,\ldots,52\)，坐标根理想稿给出一个实际底域伪单位幂类 \([\alpha_n]\in E^\times/E^{\times p}\)，有字符 \(\chi_n\)，在 \(p\) 的半局部幂类中非零。其根理想 \(\mathfrak a_n^p=(\alpha_n)\) 的类具有阶 \(p\)。可由该稿三条边的乘积用整数代表投影，素赋值相应提除 \(p\) 次方。旧普通主化定理给出这些 \(\mathfrak a_n\) 中有至少 24 个在 \(M\) 普通主化；若 \(p\equiv2\bmod3\)，则有 25 个。记这些指标的集合为 \(I\)。[实际根理想的局部非零证人](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md) · [普通主化与删素主化之差，第 4 节](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

对 \(n\in I\)，取 \(\mathfrak a_n\mathcal O_M=(\gamma_n)\)，则
\[
 u_n=\sigma(\gamma_n)/\gamma_n\in\mathcal O_M^\times,\qquad Nu_n=1,\qquad
             N\gamma_n=\alpha_n v_n,\quad v_n\in\mathcal O_E^\times .
\]
记 \(D=\sigma-1\) 为 \(\mathbf F_p[P]\) 上的差分，\(\mathrm{loc}_p\) 为 \(M\) 所有 \(p\) 上素的半局部幂类联合像。在 \(\mathbf F_p[P]\) 中有
\[
                D^{p-2}[u_n]=D^{p-1}[\gamma_n]
                      =\operatorname{res}[N\gamma_n],\qquad
                D^{p-1}[u_n]=0.
\]
右边在 \(\iota=-1,c=-1\) 的投影为 \(\operatorname{res}[\alpha_n]\)，因为 \(v_n\) 是底域单位，其该符号上的幂类为零。\(M/E\) 在 \(p\) 分裂，故这些右端经投影后局部仍属于互异 \(\chi_n\) 线，彼此独立。将每个 \(u_n\) 先取与 \(P\) 交换的 \(\iota\) 负部（可取 \(u_n/\iota(u_n)\)，使首项多乘 2）。这些普通范数一单位的半局部类于是生成一个子模
\[
       \left(\mathbf F_p[D]/D^{p-1}\right)^{|I|}
       \ \subseteq\
       \mathrm{loc}_p\!\left(
        (\ker(N:\mathcal O_M^\times\to\mathcal O_E^\times)
                    \bmod(\mathcal O_M^\times)^p)^{\iota=-1}\right).     \tag{5}
\]
式中右侧表示范数一单位在模普通单位 \(p\) 次幂群中的像。为验直和，若存在关系，取各非零系数多项式的最小 \(D\) 次数 \(h\)，将关系再乘 \(D^{p-2-h}\)。首项只剩各 \(D^{p-2}\mathrm{loc}_p[u_n]\) 的非零线性组合，投影到上述底域符号即与独立性矛盾。故 (5) 迫使至少 \(24(p-1)\) 个独立的普通相对单位局部读数，惰性时为 \(25(p-1)\) 个。

## 5. 指定坐标根理想的伪单位范数障碍

设 \(\mathrm{Sel}_{p^h,S}(L)\) 是 \(L^\times/L^{\times p^h}\) 中在 \(S\) 外每个素的赋值都被 \(p^h\) 整除的类，\(h\ge1\)。各阶的根理想正合列与范数相容。对任意偶数 \(2\le n\le p-3\)，底域的 \(\chi_n\) 单位项为零，因而有规范同构
\[
 \left(\frac{\mathrm{Sel}_{p^h,S}(E)}
                    {N\mathrm{Sel}_{p^h,S}(M)}\right)^{\chi_n}
     \simeq D_n[p^h]/N(Y_n[p^h])
     \simeq
     \begin{cases}
        \mathbf Z/p,& n=2,\ h\le\nu,\\
        0,&\text{其余情形}.
     \end{cases}                                                       \tag{6}
\]
事实上，上层到其 \(S\)-类群 \(p^h\) 挠的根理想映射满射；具体地，对一个被 \(p^h\) 杀掉的类取代表理想，将其 \(p^h\) 次幂的 \(S\)-主元取为伪单位。此步及底域同构给出 (6) 的第一个同构。权二的范数是循环群 \(C_{p^{\nu+1}}\to C_{p^\nu}\) 降低一级的满射，故在 \(h\le\nu\) 时只把 \(p^h\) 挠映到下层的 \(p^{h-1}\) 挠，\(h\ge\nu+1\) 时满射。其他权直接用 (1)。

现取 \(t\ge1\) 使全部非零相位素重数被 \(p^t\) 整除，故 \(\nu\ge t+1\)。旧稿的三条实际边中有一条使 \(e_{\chi_2}[A_i-\rho\zeta_p B_i]\) 在模 \(p\) 的局部类非零。对此边在模 \(p^t\) 的幂类中取 \(\chi_2\) 投影 \(\alpha\)。根理想类的阶恰为 \(p^t\)，所以 \(\alpha\) 生成 (6) 在 \(h=t,\ n=2\) 的非零余核。它的每个元素代表同时是 \(M/E\) 的全局**元素范数**：只需对模 \(p\) 类应用循环 Hasse 范数定理。\(p\) 上 \(M/E\) 完全分裂。在 \(q\) 上各处，底域局部单位模 \(p\) 仅有 \(\omega\) 权，因为剩余域为 \(\mathbf F_{q^{p-1}}\) 且 \(\Delta\) 由 \(q\) 次 Frobenius 生成，局部赋值权为平凡字符。故 \(\chi_2\) 投影在 \(q\) 上均是局部 \(p\) 次幂。在三上 \(\iota\) 属于惯性，对局部单位的幂剩余以及赋值均平凡，故负部类为零。其他不分歧素上赋值为 \(p\) 倍，因而也是当地范数。每个底域 \(p\) 次幂本就是范数，由此得到元素层的断言。

这给出可用原坐标检验的分岔。若能将该 \(\alpha\) 写成上层伪单位的范数幂类，使其原像的 \(S\) 外素赋值全为 \(p^t\) 的倍数，便与 (6) 冲突。对 \(n=4,\ldots,52\) 的其他偶权，任何同阶底域伪单位幂类均已有这种范数原像。此处比较的是模 \(p^h\) 次幂的类；任意调整底域代表并不保证精确元素范数的原像仍具有相同的除子条件。

## 6. 从分裂类群返回普通类群的唯一可能例外

对 \(n=2,4,\ldots,52\)，记 \(B_n=(\operatorname{Cl}(M)\{p\}^{P})^{\chi_n}\)，\(W\) 是 \(A\) 的普通负部相对于删去 \(p\) 素的核。自然映射 \(B_n\to Y_n\) 满射。为证，把 (2) 分别对 \(S=\varnothing,\{v\mid p\}\) 作图。由 (3)，两个单位商在 \(\chi_{n+1}\) 上完全相同，且比较映射为同构。强模糊子群由同一个 \(D_n\) 延拓，在比较下也满射，因而得到所称满射。它的核恰为 \((W^P)^{\chi_n}\)。与 (1) 复合可知 \(N:B_n\to D_n\) 满射；且对于所有普通 \(P\) 固定类，\(j_{M/E}N\) 都是乘 \(p\)。所以在普通类群有 \(j_{M/E}D_n=pB_n\)。由 (2) 和 (3) 知 \(B_n/pB_n\simeq\mathbf F_p\)，即 \(B_n\) 本身循环。

权二由此得到 \(B_2\xrightarrow{\sim}Y_2\)：因为 \(pB_2=j_{M/E}D_2\) 的阶至多为 \(p^\nu\)，循环群 \(B_2\) 的阶至多为 \(p^{\nu+1}=|Y_2|\)。因此权二没有额外的野素固定类。对每个 \(n=4,6,\ldots,52\)，若 \(|D_n|=p^{\nu_n}\)，则 \(B_n\) 有阶 \(p^{\nu_n}\) 或 \(p^{\nu_n+1}\)。后一情形恰是该权的阶 \(p\) 底类在普通类群中仍存活，此时整条 \(D_n\) 的普通延拓单射，且 \((W^P)^{\chi_n}\) 正好是 \(B_n[p]\)。旧稿证明 \(W^P\) 的维数在 \(p\equiv1\bmod3\) 时至多为一，在 \(p\equiv2\bmod3\) 时为零；这也限定了 (5) 中唯一可能损失的一权。[野素类循环模的推导](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

以上有限群关系可独立复算。[有限群、范数和字符移位的整数核验](verify_ambiguous_transfer_depth.py)

## 7. 端点提升唯一的局部读数

保持满剩余次数及 \(D^+=0\)，此节在最后一步才加秩一。取 \(F\) 中定向素 \((\pi)\mid q\)，令 \(z=\pi/\bar\pi\)，并固定 \(\sigma\) 的取向。已有端点定理给出 \(z\) 在 \(p\) 的全部完成中是 \(p\) 次幂，且是 \(M/E\) 的全局元素范数。设 \(\kappa=\chi_{-1}\)。存在一个 \(\kappa\) 权的伪单位幂类 \([b]\in M^\times/M^{\times p}\) 满足
\[
                    (\sigma-1)[b]=-[z].                               \tag{7}
\]
所有这些伪单位在 \(p\) 上给出同一个读数
\(\lambda_0\in(\prod_{v\mid p} E_v^\times/E_v^{\times p})^\kappa\)，所在直线为一维。

为证明这些断言，先取 \(Ny=z\) 并作 \(\prod_{k=0}^{p-1}\sigma^k(y)^k\)，其差分正是 \(-[z]\)。它的模 \(p\) 除子在 \(P\) 下不变，因为 \(z\) 的素在 \(M/E\) 全分歧，故在 \(M\) 的除子已为 \(p\) 倍。将幂类取 \(\kappa\) 投影后仍满足 (7)：在差分二次为零的空间中，\(\sigma-1\) 将字符乘 \(\omega\)。对非分歧素，每个不变模 \(p\) 除子来自 \(E\) 的除子；对分歧素，\(q\) 上的除子以及三上可能的分歧除子都没有 \(\kappa\) 分量，理由同第 1 节。因底域实字符类群 \(D_{-1}=0\)，该底域除子模 \(p\) 来自一个主元。减去相应底域幂类的限制，可使 (7) 的解在所有有限素的赋值都被 \(p\) 整除。[端点范数方程及加权乘积](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

在 \(p\) 上，\(M/E\) 完全分裂，且 \([z]\) 当地为零，故由 (7) 知每个 \(P\) 轨道的所有当地读数相同，可视为上述 \(E\) 的半局部 \(\kappa\) 类。该权在局部单位无挠格中出现一次：半局部对数的有理表示为 \(E\otimes\mathbf Q_p\) 的正则表示。素赋值的 \(\Delta\) 权平凡；局部 \(p\) 次根单位的 \(\Delta\) 权为 \(\omega\)，即使 \(p\) 在 \(F\) 分裂亦无 \(\kappa\) 权。由 \(p\nmid 2(p-1)\) 取字符幂等元，得到所称一维。

两个伪单位解之差在 \(P\) 下不变。Kummer 膨胀限制列对 \(\iota\) 取负后，使这个差来自 \(E^\times/E^{\times p}\)：唯一的可能障碍 \(H^2(P,\mu_p)\) 被 \(\iota\) 固定。选择 \(\kappa\) 原像，其模 \(p\) 除子只能支撑于分歧素，而这些底域素的除子亦没有 \(\kappa\) 分量。这个差因此来自底域的 \(\kappa\) 伪单位。因 \(D_{-1}=0\)，它只是一条实际单位线，该线由前稿的 \(C_p(s)\) 张成。在第一情形中，二阶三等分矩 \(S_2=0\)，从而 \(C_p(s)\) 在所有 \(p\) 上素均可开根。故底域调整不改变 \(\lambda_0\)。[端点单位的非零性及 \(S_2\) 的局部等价式，第 2–3 节](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

若 \(\lambda_0=0\)，则 \(M(\sqrt[p]z,\sqrt[p]b)/M\) 在非野素处不分歧、在 \(p\) 完全分裂。两幂类线性无关：\([z]\) 在 \(E\) 的 \(q\) 上有赋值 \(1,-1\)，其 \(\iota\) 负部升到 \(M\) 保持非零，因为被 \(M/E\) 消去的根式线 \([V]\) 在 \(\iota\) 上为正；(7) 随即给独立性。两维根式空间在 \(P\) 下稳定且作用非平凡。\(\iota\) 固定 \(\mu_p\)，故两维 Kummer 对偶群也全在 \(\iota\) 负部。这已与 (4) 矛盾。若要识别 \(E\) 上的群，它的阶为 \(p^3\)；因 \(M/E\) 在 \(q\) 全分歧而上层在 \(M\) 上不分歧，可从驯惯性中选一个阶 \(p\) 的 \(\sigma\) 提升。于是得到两维初等群与 \(C_p\) 的非平凡幺幂半直积，\(p\) 为奇数使其指数为 \(p\)，即为 Heisenberg 群。特别地，满剩余次数的秩一端点必有 \(\lambda_0\ne0\)。

还可用第 5 节那条实际坐标根式固定这一检测。取其模 \(p\) 类 \(\alpha_2\)，在 \(E\) 的所有 \(p\) 位相乘取 Hilbert 符号
\[
              \prod_{v\mid p}(\lambda_{0,v},\alpha_{2,v})_{v,p}\ne1
                  \qquad\text{在满剩余次数的秩一情形}.                  \tag{8}
\]
半局部配对在互补的一维 \(\kappa,\chi_2\) 线上完美，因为 \(\kappa\chi_2=\omega\)。本原 \(\alpha_2\) 的局部像由坐标导数非零；故 (8) 等价于 \(\lambda_0\ne0\)。对任一上层 \(S\)-伪单位 \(w\)，\(b,w\) 在 \(p\) 外的赋值都是 \(p\) 倍，故那些位点的 Hilbert 符号全为一。由全局互反及局部范数相容，将 (8) 后项换为 \(Nw\) 时必得一。这样 (8) 正好检出 (6) 在 \(n=2,h=1\) 的唯一范数亏项。

特别地，取 \(W_1=a-\rho\zeta b,\ W_2=b-\rho\zeta c,\ W_3=c-\rho\zeta a\)。在秩一情形，对任意 \(r_i\in\mathbf F_p\) 都有
\[
 e_{\chi_2}\!\left[\prod W_i^{r_i}\right]\in
                N\mathrm{Sel}_{p,S}(M)
    \quad\Longleftrightarrow\quad
          r_1(a-b)+r_2(b-c)+r_3(c-a)=0\bmod p.                       \tag{9}
\]
底域该伪单位空间由 \(D_2[p]\) 给出，仅一维，且局部像非零，而 (6) 的范数像为零。对 \(x=A/B\) 取既有二阶导数 \(x(1-x^2)/(x^2+x+1)^2\)，再用 \(a+b+c\equiv0\bmod p\)，三条边的结果依次为 \(a-b,b-c,c-a\) 乘同一非零因子 \(abc/(a^2+ab+b^2)^2\)，即得 (9)。因此由原坐标给出一个上层 \(S\)-伪单位范数幂类，且其三个整数系数违反右端同余，便能直接排除这个端点。尚待找到这样的原像，或从端点范数方程算出 \(\lambda_0=0\)。

第 7 节的规范读数已有原坐标表达。把三条实际边的加权 Steinberg 根式放入同一个初等扩张，就能算出减去底数三修正后的读数。另一项可从固定纯域的射线特征读取。惰性指数上，原坐标与其幂的两套根式还给出可直接应用本节秩一矛盾的有理幂条件。[有限二重对数及回到原下降域的条件](FERMAT_STEINBERG_DILOGARITHM_AND_THE_ENDPOINT_AT_THREE.md) · [底数三的射线特征与惰性素主理想判据](FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)
