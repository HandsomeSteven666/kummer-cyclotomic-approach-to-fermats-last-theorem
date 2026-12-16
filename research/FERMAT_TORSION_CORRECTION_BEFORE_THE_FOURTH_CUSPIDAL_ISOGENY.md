# 有理尖点校准使第四同源可举升，以及第三边的六类判据

设 \(p\ge37\)，\(e=p-1,\ K=\mathbf Q(\zeta_p)\)，\(C:y^p=t(1-t)^s,\ J=\mathrm{Jac}(C)\)，\(1\le s\le p-2\)。记 \(L\) 为有理 \(p\) 阶尖点生成元，\(\lambda=\zeta_p-1\)，
\[
 A_d=(J^\vee/J^\vee[\bar\lambda^d])^\vee,\quad A_0=J.
\]
相邻映射 \(A_d\to A_{d-1}\) 在 \(K\) 上可识别为 \(\lambda\)，其有理核群概型为 \(\mathbf F_p(d)\)。以下 \(d\le6<e\)，核中没有非零有理点。记 \(S=\{p,\infty\}\)。

**命题一。** 对任意 \(Y\in J(\mathbf Q)\)，恰有一个 \(l\in\mathbf F_p\) 使 \(Y-lL\) 可举到 \(A_4(\mathbf Q)\)，且其举升唯一。此命题涵盖 \(p\mid\mathrm{num}B_{p-3}\)；对 \(Y\) 在野素的整除性没有要求。

前两级在有理点上双射。第一级由闭点上 \(t\) 的范数在每个有理素处的赋值被 \(p\) 整除取得。第二级的障碍是不分歧于 \(p\) 外的 \(\mathbf F_p(2)\) 字符，其空间为零。对各级同一不分歧性来自 \(\ell\ne p\) 处的良约化，次数 \(p\) 的同源在 \(\mathbf Z_\ell\) 延为有限平展同源，整点的纤维是不分歧挠子。[首级范数](FERMAT_LIFTED_CUSPIDAL_PHASE_AND_THREE_UNCONDITIONAL_KERNEL_CLASSES.md) · [第二级及群概型的字符](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

写 \(Y_2,L_2\) 为相应的唯一有理 \(A_2\) 举升。第三步的连接映射值在 \(H^1(G_{\mathbf Q,S},\mathbf F_p(3))\)。限制至 \(K\) 并改写为 \(\mu_p\) 的 Kummer 系数后，该空间等于 \(p\) 外伪单位空间的 \(\omega^{-2}\) 分量。Kurihara 推论 3.8 消去相应理想类分量，非平凡偶权的单位模 \(p\) 维数为一，唯一野素的赋值在平凡权。故第三步障碍空间恰为一维。\(L_2\) 的第三步障碍非零：若有原像，到 \(K\) 识别后就是 \(J(K)\) 中一个 \(\lambda^3\) 倍为非零 \(L\) 的点，将有精确 \(\lambda\)-阶四。Kurihara 命题 4.1 给 \(J(K)[p^\infty]=J[\lambda^3]\)。因此存在唯一 \(l\) 使 \(Y_2-lL_2\) 的第三步障碍为零。第四步 \(H^1(G_{\mathbf Q,S},\mathbf F_p(4))=0\)：对应 Kummer 权 \(-3\) 没有单位，且其类群分量由 Herbrand 必要方向和 \(B_4=-1/30\) 消去。两步的点提升均因核的有理点为零而唯一，证毕。[Kurihara，推论 3.8 与命题 4.1](https://www.numdam.org/item/CM_1992__81_2_223_0/) · [Herbrand 原刊](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)

**命题二。** 假设有第二情形本原解 \(a^p+b^p+c^p=0,\ H=v_p(c)\ge3\)。取普通非超椭圆参数，即 \(1,s,-1-s\) 两两不同且 \(1+s+s^2\ne0\bmod p\)。记 \(X_\sigma\) 为其六个排列的商点减去对应中央尖点。任一整数组合 \(D\) 若在 \(a,b\) 两侧的四个既定读数 \(M_a,N_a,M_b,N_b\) 中至少一个非零，则在
\[
 p\nmid\mathrm{num}B_{p-3}\quad\text{或}\quad
 p\nmid\mathrm{num}B_{p-5}\quad\text{或}\quad
 D_p(s)=((1+s)^p-s^p-1)/p\not\equiv0\bmod p                         \tag{1}
\]
时，\(D\) 在有理无挠群中的整 \(p\) 深度至多 \(H-2\)。这里 \(D\) 的野素首行可以非零。两侧非线性余因子、读数与标记素均按[标记素界 (3)](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md)及[四行满秩证明](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md)定义。

记 \(N=(H-1)e\)。六点皆在当地 \(p^{H-1}J(\mathbf Q_p)\)。反设自由商可除 \(p^{H-1}\)，吸收素于 \(p\) 的有理挠点后，有理 \(p\) 主挠点等于当地挠线且与 \(pJ(\mathbf Q_p)\) 交零，故有真等式 \(D=p^{H-1}Y\)。取非零读数所在的一侧 \(i\)，在该侧每个非线性素 \(q\) 处，唯一的有理 \(A_1\) 举升 \(\widehat D\) 化约为非零 \(p\) 主点。选标记素使 \(v_\lambda(\rho_s(q)-1)\le N+k\)，其中按 (1) 依次可取 \(k=3,5,1\)。普通参数相应系数在所列正则条件下为单位。所有这些 \(q\) 在 \(K\) 完全分裂。

当 \(k=1\)，用 \(Y\) 的有理 \(A_2\) 举升。当 \(k=3\)，用命题一的有理 \(Y_4\) 举升 \(Y-lL\)。在两种情形都得到 \(A_{k+1}\) 的一个点，其 \(p^{H-1}\) 倍向 \(A_1\) 的像为 \(\widehat D\)。事实上 \(L\) 的唯一有理 \(A_1\) 举升本身阶 \(p\)，乘 \(p^{H-1}\) 消去它。剩余 \(p\) 主部上 \(A_{k+1}\to A_1\) 等于 \(\lambda^k\)，而 \(p^{H-1}\) 为 \(\lambda^N\) 乘单位。非零像要求剩余域存在阶至少 \(\lambda^{N+k+1}\) 的点，矛盾。这里使用圆分 Tate 模秩一，故 \(p\) 主剩余群的最大 \(\lambda\) 阶恰由 \(v_\lambda(\rho_s(q)-1)\) 给出。[Greenberg，圆分乘法及 Frobenius](https://www.numdam.org/item/CM_1980__42_3_345_0/)

当 \(k=5\)，只须在同一颗 \(q\) 上继续提升 \(Y_4\)。在 \(K\) 上 \(A_6\to A_4\) 的核为 \(J[\lambda^2]\)，其上 \(G_K\) 作用平凡。作为 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\) 模，它分裂为字符五和六。于是 \(Y_4\) 的障碍的两个坐标是 \(p\) 外不分歧的特征，分别属于 \(V_5,V_6\)，其中 \(V_d\) 表示 \(K\) 上、共轭次数 \(d\) 的 \(\mathbf F_p\) 特征。\(V_6=0\) 来自 Kummer 权 \(-5\) 的奇单位消失及 \(B_6=1/42\)。若 \(p\nmid\mathrm{num}B_{p-5}\)，则 \(V_5\) 限制至野素之核嵌入 \((\mathrm{Cl}(K)/p)^{(5)}\) 的对偶，由 Herbrand 消失。野素对应的 \(\omega^{-4}\) Kummer 空间一维，而 Jacobi 和对数的第五个特征 \(\chi_{5,s}\) 在该处非零，由主理想公式及普通参数的 \(1+s^5-(1+s)^5\ne0\) 得出。故 \(V_5=\mathbf F_p\chi_{5,s}\)。由 \(\widehat D=p^{H-1}\widehat Y\) 在 \(q\) 化约非零，已有 \(\rho_s(q)\equiv1\bmod\lambda^{N+1}\)，所以 \(\chi_{5,s}(q)=0\)。两坐标在不分歧的分解群上都为零。\(Y_4\) 遂在 \(K_q\) 举到 \(A_6\)。这枚当地举升的 \(p^{H-1}\) 倍向 \(A_1\) 的像为 \(\widehat D\) 的当地值；上述阶数矛盾以 \(k=5\) 原样成立。[第五个 Jacobi 特征及其野素非零性](FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md)

**对第六类的推论。** 设第三坐标的非线性余因子
\[
 C_c^p=\frac{a^p+b^p}{p(a+b)}
\]
有一颗实际素 \(q_c\ne p\) 满足 \(v_p(q_c-1)\le H-1\)。则满足 (1) 的每个普通非超椭圆商都有
\[
 \dim_{\mathbf F_p}\ker\big(J(\mathbf Q)/p\to J(\mathbf Q_p)/p\big)\ge6 .
\]
事实上，现有前四行的共同核在全六维系数空间为 \(\langle V,Z\rangle\)，其中 \(V\) 为标准反对称向量，\(Z\) 为完全对称向量。在 \(q_c\) 处底行全零；首核相位在 \(Z\) 上为零，在 \(V\) 上为非零单位乘 \(-2(uv+vw+wu)/(uvw)\)，其中 \(u=1,v=s,w=-1-s\)。故 \(V\) 系数不为零者在这一颗浅素受检。\(V\) 系数为零而 \(Z\) 系数非零者在 \(C_a C_b\) 的无条件浅素由 \(A_2\) 的二次相位检测。两种非零挠点的全局深度均至多 \(H-2\)；剩余系数向量由命题二给同一上界。所有六列当地均可除 \(p^{H-1}\)。Smith 饱和后整个六维格进当地 \(p\) 倍自由格，校准共用有理挠线便得到六个独立核类。[两条剩余方向及其二次相位](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [第三侧的逐素公式及全分裂约束](FERMAT_THIRD_COORDINATE_PHASE_AND_THE_SIXTH_LOCAL_CLASS.md)

**逐素提升至第六级。** 对每个普通参数 \(s\)，有无条件的全局等式 \(V_5=\mathbf F_p\chi_{5,s}\)。它可在 \(p\mid\mathrm{num}B_{p-5}\) 时替换命题二所用的野素单射。证明中，\(K_8(\mathbf Z)=0\) 的类群推论消去 \(A^{(-4)}\)，Kummer 正合列遂在权 \(-4\) 仅余一维实单位线。Greither 的逐权指数定理保证圆分单位生成该线模 \(p\)，Greenberg 的全商挠点域定理与 Jacobi 参数比较给 \(\chi_{5,s}=\big(1+s^5-(1+s)^5\big)\gamma_5\)，其中 \(\gamma_5\) 对应这条圆分单位线。因 \(1+s^5-(1+s)^5=-5s(1+s)(1+s+s^2)\) 在普通参数非零，结论成立。这使用全局非零性；其野素限制允许消失。[第七层稿对逐权单位线和全商域比较的推导](FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md) · [类群权 \(-4\)，推论 7.1](https://arxiv.org/pdf/1910.11598) · [Greither，推论 4.15](https://aif.centre-mersenne.org/item/AIF_1992__42_3_449_0/) · [全商 Tate 特征的单位识别](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md)

故只要 \(D=p^{H-1}Y\)，在任一完全分裂的实际坐标素上已有 \(\rho_s(q)\equiv1\bmod\lambda^{N+1}\)，命题一得到的 \(Y_4\) 就在此处举至 \(A_6\)：同一个全局双坐标障碍在此处的值为零。若 \(\widehat D\) 在 \(A_1\) 的约化非零，则该素有 \(v_\lambda(\rho_s(q)-1)\ge N+6\)；若 \(D\) 的唯一有理 \(A_2\) 举升非零，达到 \(N+5\)。后一情形的前提 \(\rho_s(q)\equiv1\bmod\lambda^{N+1}\) 也可先由 \(D\) 在 \(A_2\) 中的等式直接取得，因为前两级在有理点上双射。特别每颗检出 \(V\) 分量的 \(q\mid C_c\) 都给 \(N+6\)。这里没有 \(B_{p-5}\) 条件；在命题二以 \(k=5\) 选一颗满足**上界**的素时，仍须 \(t_5\) 为单位。

## 第七级与第八级之间的区别

若 \(A^{(-6)}=0\)，同一证明再给 \(V_7=\mathbf F_p\chi_{7,s}\)：Kummer 的 \(-6\) 权仅余圆分单位线，且
\[
 1+s^7-(1+s)^7=-7s(1+s)(1+s+s^2)^2
\]
在普通商非零。\(A_7\to A_4\) 的核对应 \(J[\lambda^3]\)，在 \(K\) 已平凡。其三个坐标分别属于 \(V_5,V_6,V_7\)。故前段的每颗素都有当地 \(A_7\) 举升，两个逐素下界分别加强为 \(N+7,N+6\)。在现有的秩五三种谱内，此项仅可能漏掉单一奇权 \(d=7\)、\(r_7=3,r_{-6}=2\) 的谱：其余两种都要求 \(d,-d\) 两个奇权同时非零，而 \(r_{-7}=0\) 由 \(B_8=-1/30\) 得出；单一奇权谱的唯一非零偶权为 \(1-d\)。特别是 \(p\equiv1\bmod3\) 的现有剩余谱全满足第七级条件。[三种谱及适用假设](FERMAT_CHARACTER_ORDERS_IN_THE_REMAINING_RANK_FIVE_SPECTRA.md)

若 \(Y_4\) 有**全局** \(A_6\) 举升，上述 \(A^{(-6)}=0\) 还给当地 \(A_8\) 举升。此时从 \(A_6\) 再上两步即可，核在 \(K\) 上平凡，两个字符空间为 \(V_7,V_8\)，后者由奇单位消失与 \(B_8\) 为零。这种全局 \(A_6\) 举升等价于 \(Y_4\) 的第五障碍为零，因为第六障碍空间恒为零。

一般从 \(A_4\) 直取 \(A_8\) 时，核在 \(K\) 上长四。以 \(\pi\) 为纯权一致化元，此核的作用是 \(1+\chi_{3,s}\pi^3\)。令 \(f(g)\) 为 \(Y_4\) 的四级除法余循环，其首坐标 \(f_5\) 属于 \(V_5\)。若 \(f_5\ne0\)，单看所有圆分乘法挠点域上的分裂，无法推出第八级障碍在一颗好素上为零。事实上 \(f_5\) 与 \(\chi_{3,s}\) 是两个不同权的非零字符。选 \(g,h\in G_{K,S}\) 使它们对这两个字符的值构成可逆矩阵，利用标量 \(\rho_s(g),\rho_s(h)\) 交换及余循环律，得到
\[
 f([g,h])=(1-\rho_s(h))f(g)+(\rho_s(g)-1)f(h)
   =\big(\chi_{3,s}(g) f_5(h)-\chi_{3,s}(h)f_5(g)\big)\pi^3\ne0.
\]
这个交换子在每一个圆分乘法挠点域上作用平凡。取任意指定的有限挠点层，加入四级除法挠子的分裂域，用 Chebotarev 定理选取交换子给出的 Frobenius 共轭类，可得在该挠点层完全分裂而第八级当地提升失败的好素。取有限正规闭包后可使底层有理素在 \(K\) 分裂。此论证说明在 \(f_5\ne0\) 的分支须使用原坐标素的额外信息；没有声称这些 Chebotarev 素整除任何一个原坐标。
