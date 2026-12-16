# 两个坐标素、底圆分类群的秩二条件与整幂饱和

设 \(p\ge37\) 为素数，\(e=p-1,\ K=\mathbf Q(\zeta_p)\)，\(J=\operatorname{Jac}(t(1-t)=w^p)\)。写 \(A=\operatorname{Cl}(K)/p\operatorname{Cl}(K)\)，\(\Delta=\operatorname{Gal}(K/\mathbf Q)\)，以 \((j)\) 标记 Teichmüller 特征 \(\omega^j\)。设 \(v\mid p\) 是唯一野素，\(S=\{v\}\cup S_\infty\)。置
\[
 W=\ker\big(J(\mathbf Q)/pJ(\mathbf Q)\longrightarrow
                    J(\mathbf Q_p)/pJ(\mathbf Q_p)\big).
\]

**定理一（本稿推导）。** 对所有这样的指数都有 \(\dim_{\mathbf F_p}W\le\dim_{\mathbf F_p}A\)。若第二情形有本原非零反例，则
\[
                         2\le\dim W\le\dim A.                         \tag{1}
\]
因此若圆分域的普通 \(p\) 类群是循环群（含平凡群），该指数的第二情形成立，循环群的阶任意。第一情形已有对底域权三与权五的两个非零普通理想类，属于不同分量，也要求 \(\dim A\ge2\)。合并得到两种情形在上述循环类群条件下的排除。[第一情形的两个普通理想类，第 2 节](FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md)

## 1. 第二情形给出两条独立的有理核元素

令 \(a^p+b^p+c^p=0\)，\(p\mid c,\ H=v_p(c)\ge3\)。记 \(X_a,X_b,X_c\) 为三个循环商点分别减去其在 \(p\) 处所近的尖点，\(Z=X_a-X_b\)，取
\[
                 Y=X_a-4X_c,\qquad V=aZ+6cX_a.
\]
两点在 \(J(\mathbf Q_p)\) 分别有精确整幂深度 \(H,2H\)，局部对数线性无关；有理群和局部群的 \(p\) 主挠都是同一条阶 \(p\) 的尖点线 \(\langle L\rangle\)。[整对数格，第 1–5 节](FERMAT_EXACT_WILD_DEPTHS_AT_THE_THREE_CUSPS.md) · [整数第二情形的最低深度](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

对 \(i=a,b\)，各有一颗 \(q_i\mid i\) 满足 \(v_p(q_i^{e}-1)\le H\)。事实上 \(i=-M_i C_i,\ M_i^p=j+c\)，其中 \(j\) 是另一个单位坐标，\(M_i,C_i\) 互素。若 \(i\) 的每颗素都违反该界，则 \(i^e,M_i^e\equiv1\bmod p^{H+1}\)。由 \(j\equiv-i\bmod p^{pH-1}\) 也有 \(j^e\equiv1\bmod p^{H+1}\)。但是 \((j+c)^e=(M_i^e)^p\)，这会使 \((1+c/j)^e-1\) 被 \(p^{H+1}\) 整除，与其赋值恰为 \(H\) 冲突。两颗 \(q_i\) 因 \((a,b)=1\) 而不同。

以 \(L\) 为单位，\(Y,V\) 在 \(q_a,q_b\) 分别化约为 \((-3,3a)\) 与 \((6,3a)\)，其行列式为 \(-27a\ne0\bmod p\)。有限域上的非零尖点倍数若可除 \(p^n\)，必有 \(p^{n+1}\mid q^e-1\)。证明将剩余域扩至含有 \(\mu_p\)，在秩一圆分 Tate 模上使用 \(\rho\bar\rho=q^{\operatorname{ord}_p(q)}\)。因此 \(Y,V\) 的任一 \(p\) 本原整数组合在至少一颗侧素上不可除 \(p^H\)。这条界在有理群除去挠点后仍然有效，因为 \(Y,V\) 已当地可除 \(p\)，而非零 \(p\) 挠点当地不可除 \(p\)。[两条约化行与含重数的界](FERMAT_TWO_INDEPENDENT_SIDE_ROWS_AND_LOCALIZATION_KERNEL.md) · [有限域的尖点引理](FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md)

在有理无挠群的 \(\mathbf Z_{(p)}\) 格中取 \(Y,V\) 所成平面的饱和格 \(P\)。侧素界说明 \(\langle Y,V\rangle\) 在 \(P\) 中两个初等因子的指数都至多 \(H-1\)，故 \(p^{H-1}P\subseteq\langle Y,V\rangle\)。右端在当地无挠格中已被 \(p^H\) 整除，所以 \(P\) 整体映入当地的 \(p\) 倍格。其秩二且在有理无挠群中直和分裂。两处 \(p\) 主挠线相同，扣除相应的有理尖点倍数便可将两个自由核类提升到 \(W\)，证明 (1) 的左界。这里一颗任意选的侧素至多提供一行。

## 2. 一整圈圆分除法只计每个类群权一次

令 \(\mathcal O=\mathbf Z_p[\zeta_p]\)，取 \(\varpi\) 为 \(\omega\) 权的一致化元，\(\varpi^e=-p\)。设 \(M=J(K)\otimes\mathbf Z_p\)，\(M^{\rm loc}=J(K_v)^{\wedge p}\)。\(\varpi\) 的有限商等同于 \(\lambda=1-\zeta_p\) 的相应有限商。由于 \(e\) 素于 \(p\)，取迹及 \(\Delta\) 幂等元把 \(J(\mathbf Q)/p\) 识别为 \((M/pM)^\Delta\)，当地同理。对 \(0\le m\le e\) 置 \(W_m=W\cap(\varpi^mM/pM)\)，故 \(W_0=W,\ W_e=0\)。

若 \(X\) 表示 \(W_m\) 的一个类，取 \(\Delta\) 不变的代表，选 \((-m)\) 权的 \(R\) 使 \(\varpi^mR=X\)。此权的原像唯一，因为 \(\ker\varpi^m\) 的分次权仅在 \(0,-1,\ldots,1-m\)。当地 \(X\in\varpi^e M^{\rm loc}\)，同一唯一性给 \(R_v\in\varpi^{e-m}M^{\rm loc}\)。令 \(u=\partial_\varpi(R)\in H^1_S(K,\mathbf F_p)\)，用有理尖点 \(L\) 将核识别为平凡系数。它的权是 \(-m-1\)：先取一个 \(\varpi\) 原像降低一权，再取 Galois 差。\(J\) 在 \(p\) 外好约化，使 \(u\) 在那里不分歧；在 \(v\) 处上述可除性令 \(u_v=0\)。于是 \(u\) 通过普通类群模 \(p\) 分解，因为唯一 \(p\) 上素主理想，自动在普通类域中分裂。若改换 \(X\) 的代表，\(R\) 只改变 \(\varpi^{e-m}\) 倍，\(m<e\) 时 \(u\) 不变。其核恰为 \(W_{m+1}\)。得到
\[
        W_m/W_{m+1}\ \lhook\joinrel\longrightarrow\
                        (A^{(m+1)})^\vee,\qquad 0\le m<e.              \tag{2}
\]
穷尽一整圈时 \(m+1\) 遍历全部特征一次，给 (1) 的右界。这一证明不要求 Vandiver 猜想，也不需要有限挠点域的类数。[纯权原像与首层 Kummer 的局部校准，第 2 节](FERMAT_JOINT_TRACE_AND_CHABAUTY_ATTACK.md)

## 3. 哪部分底域类群能承担这两个方向

取 \(\alpha=\chi_3\in H^1_S(K,\mathbf F_p)^{(-3)}\)，是 \(M_4=J[\varpi^4]\) 上 Tate 表示的三次系数。\(\rho=1+\alpha\varpi^3\bmod\varpi^4\)，在以 \(1\mapsto\zeta_p\) 换成 \(\mu_p\) 系数后，\(\alpha\) 对应第三个圆分单位 \(\eta_3\) 的非零倍。定义
\[
 C_3=\alpha\cup H^1_S(K,\mu_p)\ \subset\
              H^2_S(K,\mu_p)=A .                                      \tag{3}
\]
后一个同构由 Kummer 序列与 \(\operatorname{Br}(\mathcal O_K[1/p])[p]=0\) 得到，后式使用唯一有限坏位和 Brauer 不变量的和。\(C_3\) 稳定于 \(\Delta\)。[三次系数与相应圆分单位](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md) · [Greenberg 原文，第 4–5 节](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf)

**定理二（本稿推导）。** 有 \(\dim W\le\dim(A/C_3)\)。更精确，(2) 的像消去 \(C_3^{(m+1)}\)。若 \(\dim(A/C_3)\le1\)，第二情形即得反证。若 \(A=C_3\)，则对每个 \(n\ge1\)
\[
             J(\mathbf Q)\cap p^nJ(\mathbf Q_p)=p^nJ(\mathbf Q).       \tag{4}
\]

为证，先取 \(m\le e-4\)。上述 \(R_v\) 当地可除 \(\varpi^4\)，故 \(\partial_{\varpi^4}(R)\) 为一个在 \(v\) 取零的上同调类，可取紧支撑提升。在 \(M_4\) 中取链 \(\varpi P_i=P_{i-1},P_1=L\)，投影至 \(V=\langle P_1,P_4\rangle\)，补空间 \(\langle P_2,P_3\rangle\) 为常模。前者是两个常模的一次扩张，其扩张类为 \(\alpha\)。这个投影的顶坐标恰为 \(u=\partial_\varpi(R)\)。它在紧支撑一次上同调的提升 \(\widetilde u\) 唯一，因为次数零的全局到当地限制同构（无穷处用修正上同调）。紧支撑长正合列于是给 \(\alpha\cup\widetilde u=0\)。与任意 \(a\in H^1_S(K,\mu_p)\) 再配对并取迹，得 \(\langle\widetilde u,\alpha\cup a\rangle=0\)。算术对偶将 \(H^1_c(K,\mathbf F_p)\) 与 \(A^\vee\) 完美配对，按类域论即 Artin 配对（总符号不影响消失）。这证明所称消去。对最后三步，\(m=e-3,e-2,e-1\) 所对应的目标分量 \(A^{(-2)},A^{(-1)},A^{(0)}\) 已分别由 Kurihara、Herbrand 及 \(B_2=1/6\)、有理范数消去。(2) 在这三步为零。对全部分次求和即得维数界。[算术对偶，第 II 章第 2–3 节](https://www.jmilne.org/math/Books/ADTnot.pdf) · [Kurihara，推论 3.8](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf)

若 \(W=0\)，先取有理 \(p\) 原像，与当地更深原像之差属于同一有理挠点线；校准后逐层归纳，得到 (4)。更高一层把 \(\chi_5\) 与 \(\chi_3\) 同时计入，仍是针对同一 \(W_m/W_{m+1}\) 的条件。[底域双杯积及其次数 \(p\) 的范数解释](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

写 \(U=H^1_S(K,\mu_p)\)，对 \(i=3,5,7\) 用 \(c_i:U\to A\) 表示 \(\log\rho\) 的第 \(i\) 个系数 \(\chi_i\) 所给的杯积映射。此处 \(\operatorname{im}c_3=C_3\)。将同一 \(\varpi\) 原像的第六层也纳入，有无条件的整圈维数界
\[
 \dim W\ \le\
 \sum_{d\bmod e}\dim
 \frac{A^{(d)}}{c_3(U^{(d+3)})+
                   c_5(\ker c_3\cap U^{(d+5)})}.                       \tag{5}
\]
当 \(m\le e-6\) 时 \(R_v\) 可除 \(\varpi^6\)，第六层紧支撑关系给 \(u c_3=0,\ u c_5+v'c_3=0\)，其中 \(v'\in(A^{(d+2)})^\vee,\ d=m+1\)。故 \(u\) 消去式 (5) 的分母。若 \(m>e-6\)，只剩权 \(-4,-3,-2,-1,0\)。权 \(-4\) 由 \(K_8(\mathbf Z)=0\) 的圆分类群推论消失，权 \(-3\) 用 \(B_4=-1/30\)，其余已在上文处理。于是逐权合计即得 (5)。[第六层两个坐标与紧支撑对偶](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md) · [权 \(-4\) 消失的原文，推论 7.1](https://arxiv.org/pdf/1910.11598)

**秩二的进一步判据（本稿推导）。** 若 \(\dim A=2\)，第二情形反例迫使 \(c_3=c_5=c_7=0\)（三个映射均在整个 \(U\) 上为零）。确实，(1) 这时强迫每个 (2) 均为满射。第八层的第三条紧支撑关系是 \(u c_7+v' c_5+w' c_3=0\)，其中 \(w'\in(A^{(d+4)})^\vee\)；其推导需处理六次项 \(\chi_3^2/2\)。在秩二下，反射与二次子域类数界给每个非零权 \(d\) 都满足 \(A^{(d+1)}=0\)，使该项的乘数为零。尾权 \(-6\) 所需的 \(c_7(U^{(1)})=0\) 来自 \(\zeta_p\) 与圆分单位的 Steinberg 关系。逐权用满射，依次得到三个映射的消失。每一个非零值都足以排除该指数的第二情形。[含非平凡实部的证明和尾权检查，第 5 节](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

对第一情形还可直接使用 Eichler 的圆分类群定理。若相对类群的 \(p\) 秩至多 \(\lfloor\sqrt{p+1}-3/2\rfloor\)，第一情形成立。对 \(p\ge37\) 该阈值至少为四，故上述秩二三杯判据同时排除两个情形。只给出 \(\dim(A/C_3)\le1\) 而未限制 \(A\) 总秩时，所推翻的是第二情形。Škula 另有普通 \(p\) 类群循环时的第一情形证明。[Gras 对 Eichler 定理的证明，定理 3.14](https://arxiv.org/pdf/1103.4458#page=24) · [Škula，1972 年原文目录](https://geodesic.mathdoc.fr/item/JRAM_1972__253/)

### 三个杯积同时消失时的小域类群

下面继续处理判据尚允许的分支。置 \(D=A^\vee\)，令 \(V_0\subset H^1_S(K,\mathbf F_p)\) 为 \(\chi_3,\chi_5,\chi_7\) 的线性包，写 \(r=\dim V_0,\ k=\dim(V_0\cap D)\)。定义 \(E=K(J[\varpi^8])\)，令 \(B_E=\mathrm{Cl}(\mathcal O_E[1/p])/p\)。它的对偶描述在所有 \(p\) 上素分裂的普通不分歧特征。由 \(\rho\bmod\varpi^8\) 的展开，\(E\) 恰为 \(V_0\) 中特征所割出的域，\([E:K]=p^r\)。

**推论（本稿推导）。** 若底域类秩为二且第二情形有反例，则
\[
       \dim B_E\ \ge\ (2-k)+2r-\binom{k+1}{2}.                          \tag{6}
\]
此域在 \(K\) 上的次数至多为 \(p^3\)。无条件至少需要三个类群方向；当 \(r=3,\ k=0\) 时至少需要八个。

为证，对每个 \(\alpha\in V_0\) 和 \(u\in D\)，上面的秩二判据给出 \(\alpha\cup U=0\)。由紧支撑对偶，存在作用在 \(G_{K,S}\) 上、在固定野素分解群恒零的函数 \(t_{\alpha,u}\)，满足
\[
 t_{\alpha,u}(gh)=t_{\alpha,u}(g)+t_{\alpha,u}(h)+\alpha(g)u(h).
\]
在 \(G_E\) 上它是同态，且在所有野素平凡。后一个断言可用共轭核对：在固定野素的分解群与 \(G_E\) 的交上 \(\alpha,u,t\) 全为零，这在三阶上三角幺幂群中是单位元，任何共轭仍是单位元。于是限制作 \(B_E\) 的泛函。对 \([g,h]=ghg^{-1}h^{-1}\) 有
\[
 t_{\alpha,u}([g,h])=\alpha(g)u(h)-\alpha(h)u(g).
\]
所有这些交换子都在 \(G_E\) 中。取 \(V_0,D\) 的基并选每一对的函数。它们在交换子上的读数张成 \(V_0\wedge D\subset\bigwedge^2(V_0+D)\)，因为 \(G_{K,S}\to(V_0+D)^\vee\) 满射，全部交替形式的函数取值都能检验。给交 \(V_0\cap D\) 配基再分别延拓，得 \(\dim(V_0\wedge D)=2r-\binom{k+1}{2}\)。此外 \(D\) 在 \(G_E\) 上限制的核恰为 \(D\cap V_0\)，故另有 \(2-k\) 个独立特征；它们全在交换子上读零。两项相加即得 (6)。[紧支撑方程及理想范数，第 3 节](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

最后，\(\chi_3,\chi_5\) 是两个不同权的非零特征，故 \(r=2\) 或 \(3\)。若 \(r=3\)，将 \(k=0,1,2\) 代入，分别得 \(8,6,3\)。若 \(r=2,\ k=2\)，则 \(D=V_0=\langle\chi_3,\chi_5\rangle\) 只有奇权，所以 \(A^+=0\)。在此条件下 Greenberg 的主商系数 \(2-2^7=-126\) 在 \(p\ge37\) 为单位，权七圆分单位也非零，因而 \(\chi_7\ne0\)，与 \(r=2\) 矛盾。余下 \(r=2,\ k=0,1\) 分别给 \(6,4\)。式 (6) 在固定域 \(E\) 给出了下一项可证伪的必要条件；一般尚无与它相冲突的统一类秩上界。[主商第八层与权七，第 5 节](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md) · [Greenberg，定理 4 及第 4–5 节](https://www.numdam.org/item/CM_1980__42_3_345_0/)

## 4. 已能无条件使用的范围

**单个杯积的普遍满射有反例。** 在 \(p=16843\)，普通类群模 \(p\) 只有权三一维。此时 \(c_3=0,\ \operatorname{im}c_5=A\)。事实上唯一不规则指标 \(r=p-3\) 的正规化配对读数为 \(x_3/x_1=0,\ x_5/x_1=15204\bmod p\)，且 \(x_1\ne0\)。可能映到非零靶的 \(U^{(6)}\) 由对应的圆分单位张成，因为此处 Vandiver 已验证；于是三次杯积在整个源空间上为零。五次杯积与真实 Tate 系数相差非零标量。式 (5) 给 \(W=0\)，故这个指数仍有全部整幂饱和。此例表明试图对所有 \(p\) 证明 \(C_3=A\) 已有明确的算术反例；它直接检验了引入第五层系数的作用。[Hecke 非零证书、式 (21) 的唯一解与 \(16843\) 的两个坐标](FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)

**不规则度为一的已发表数据。** Hart–Harvey–Ong 对全部奇素数 \(p<2^{31}\) 验证 \(\operatorname{Cl}(\mathbf Q(\zeta_p))\{p\}\simeq(\mathbf Z/p)^{i_p}\)，其中 \(i_p\) 为不规则指标数。其表 2 有 **31,873,681** 颗 \(i_p=1\) 的素数。因而 (1) 对这整组非正则指数给出统一的第二情形反证；这组数值取自已发表计算。特别 \(16843\) 的该项反证只须底域类秩为一。这是已有固定指数覆盖中的另一条证明。[Hart–Harvey–Ong，引言及表 2](https://arxiv.org/pdf/1605.02398)

**已核验的完整区间。** 对 \(37\le p\le2003\) 的全部 293 颗素数以及 \(p=3617\)，皆有 \(C_3=A\)，从而式 (4) 对全部有理点成立。以下先给 \(p<1000\) 的 81 对；在后续 136 颗素数中，另以级一普通尖点形式的特化逐权证实 76 对的 \(x_1\ne0\)。同法处理 \(3617\) 的两个权。把连续区间的 157 行以及 \(3617\) 的 2 行分别与 Sharifi 公开数表比较，159 个归一化坐标 \(x_3/x_1\) 全部相同。实际非零性使用 Sharifi 已证的定理与 Hecke 证书。[连续验证及双算子对照](FERMAT_WEIGHT_THREE_CUP_SATURATION_THROUGH_2003.md) · [Sharifi 的原始配对数表入口](https://www.math.ucla.edu/~sharifi/cup.html)

**三次杯积的有限验证。** 对 \(37\le p<1000\) 的全部 157 颗素数，有 \(C_3=A\)，故 (4) 成立。这里的外部输入包括 Sharifi 关于实际杯积的非零性。以 McCallum–Sharifi 的下标 \(\eta_j=e_{1-j}[1-\zeta_p]\) 记圆分单位。对不规则指标 \(r\) 写 \(x_j=\langle\eta_j,\eta_{r-j}\rangle_r\)，在一维靶 \(A^{(1-r)}\otimes\mu_p\) 中取值。在这一范围，Vandiver 已核查，圆分 \(p\) 单位张成 \(S\)-单位模 \(p\) 的偶权部分。又 \(\eta_1=[p]/e\)，Sharifi 推论 5.9 给 \(x_1\ne0\) 于每个非零目标权。正规化 \(x_1=1\) 后，Steinberg 关系及反对称性给一组有限域线性方程。逐对计算在全部 81 个不规则对上都得到一维核且 \(x_3\ne0\)。因此 \(\alpha\cup\eta_{r-3}\) 在 \(A^{(1-r)}\) 的投影非零。每个非零权的一维性由 Vandiver 和 Kummer 反射的秩一上界给出，非零权恰对应不规则指标，亦可用上述已认证类群结构和 Herbrand 界（配合逐权反射）。由此得到 \(C_3=A\)。[Sharifi，推论 5.9](https://arxiv.org/pdf/math/0501236) · [McCallum–Sharifi，式 (21)](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf) · [复算程序](verify_base_cup_saturation_below_1000.py)

其中不规则度为 \(0,1,2,3\) 的素数分别有 \(93,50,11,3\) 颗。这 157 颗的局部到整体结论适用于 \(J(\mathbf Q)\) 的所有点。只有在把 (4) 与第 1 节比较时才使用反例的两个坐标素。一般反证仍需排除 \(\dim W\ge2\) 与多个底域类群方向同时成立，或从原方程排除剩余方向。没有将有限区间的计算外推至无界素数。
