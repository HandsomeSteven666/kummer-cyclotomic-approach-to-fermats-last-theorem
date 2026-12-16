# 费马商族的插值与一个底域杯积的消失

后续的第七层标记素论证在普通类秩二时，对任意坐标深度给出了第 4 节加强结论所需的全部 \(p^2\) 深代表。因此非平凡偶权圆分单位配对全零的结论已适用于秩二的整个第二情形。它与第一圆分层杯积的已证非零性矛盾。[深代表](FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md) · [同一分量的非零性](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

设 \(p\ge37\)，\(K=\mathbf Q(\zeta_p)\)，\(e=p-1\)，\(S\) 由唯一的 \(p\) 上素和所有无穷处组成。写 \(A=\mathrm{Cl}(K)/p\)，\(D=A^\vee=H^1_c(K,\mathbf F_p)\)，\(U=H^1_S(K,\mu_p)\)。有理原方程为 \(a^p+b^p+c^p=0\)，第二情形取 \(p\mid c\)，全程以本原非零解为反设。令 \([x]\) 表示 Kummer 类。

**定理（本稿推导）。** 若 \(\dim A=2\)，第二情形反例必满足
\[
               [p]\cup[1-\zeta_p]=0\quad\text{于 }H^2_S(K,\mu_p^{\otimes2}).
                                                                  \tag{1}
\]
因此只要这个底域元素在任何一个特征分量非零，指数 \(p\) 的两种情形都排除；第一情形已由 Eichler 定理排除。条件 (1) 不要求 Vandiver。下文的较强式 (6) 逐权、逐参数给出同一类群上的消去范围。[Eichler 定理及底域首层射](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md) · [Sharifi 对 (1) 中同一配对的研究，定理 5.6、推论 5.9](https://arxiv.org/pdf/math/0501236)

## 1. 每个商上可用的全部首坐标

对 \(s\in\mathbf F_p\setminus\{0,-1\}\)，令 \(J_s\) 为 \(y^p=t(1-t)^s\) 的 Jacobian，取 \(1\le s\le p-2\) 的整数代表。称参数可用若 \(s^2+s+1\ne0\)；至多两个合法参数被删去。两个分别整除 \(a,b\) 的素数，在六个坐标排列给出的尖点差上有两条约化行。野素处可多除一层的条件由特殊纤维归一化上的 \(dz/(z-1/(1+s))^2\) 读出。对可用参数，两条约化行限制到该条件的核仍线性独立。因而有理点模 \(p\) 的局部化核 \(W_s\) 满足 \(\dim W_s\ge2\)。[一般商的局部格、三行矩阵与有理饱和](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

取纯权一致化元 \(\pi\in\mathbf Z_p[\zeta_p]\)，\(\pi^e=-p\)。写 \(D_d=(A^{(d)})^\vee\)，其特征作为函数满足 \(u(\delta g\delta^{-1})=\omega(\delta)^du(g)\)。给 \(W_s\) 按有理代表在 \(J_s(K)^{\wedge p}\) 中的 \(\pi\) 可除性加滤过。其第 \(d-1\) 个分次嵌入 \(D_d\)，\(1\le d\le e\)。这里各商都在 \(p\) 外好约化，\(J_s[\pi]\) 都由有理尖点生成，\(J_s[\pi^n]\) 的分次从下到上为 \(0,-1,\ldots,1-n\) 权。对不变代表 \(X\) 取纯权 \(1-d\) 原像 \(\pi^{d-1}R=X\)，其唯一性来自这些挠点权重。当地 \(X\) 可除 \(\pi^e\)，故 \(R\) 可除 \(\pi^{e-d+1}\)。送到 \(\partial_\pi(R)\) 即得上述嵌入，换代表给首层加入零元，其核是下个滤过项。这是此前底域首层射在 \(J_s\) 上的同一证明。[底域首层射，式 (2)](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

现在 \(\dim A=2\)，故每个可用 \(s\) 的每一个分次都是满射。置
\[
                         n_d=e-d+1.
\]
对任意 \(u\in D_d\)，皆有模 \(\pi^{n_d}\) 的 Kummer 余循环 \(f_s\)，在选定的野素分解群恒为零，其顶坐标为 \(u\)。具体以链顶的纯权基把它写在 \(\mathbf F_p[z]/z^{n_d}\) 中，\(z\) 表示乘以 \(\pi\)；\(G_{K,S}\) 在系数上按 \(J_s\) 的标量 \(\rho_s\bmod\pi^{n_d}\) 作用，顶坐标是 \(z^0\) 系数。相容基从有理尖点开始并满足 \(\pi P_j=P_{j-1}\)。纯权代表的第 \(j\) 个函数坐标的共轭权为 \(d+j\)。为了同时取得纯权与局部恒零，先减一个余边界，再在固定野素的分解群内取 \(\Delta\) 补群并按权平均。对全部可用 \(s,d\) 与 \(D_d\) 的基可在一个共同有限商内操作：合成所有所需的挠点域、仿射 Kummer 余循环的分解域及其共轭域，所得 \(\Omega/K\) 是 \(p\) 扩张；在 \(\mathrm{Gal}(\Omega/\mathbf Q)\) 中选定的野素分解群映满 \(\Delta\)，Schur–Zassenhaus 给所需的共同补群。下文把所需的阶 \(p\) 标量字符及 \(D\) 的分解域也纳入 \(\Omega\)。[同时校准的具体构造](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

## 2. 使 Tate 系数成为参数多项式

对每个奇数 \(3\le i\le p-2\)，有一个与 \(s\) 无关的加法特征 \(\gamma_i\)，使
\[
 \log\rho_s=\sum_{i=3,5,\ldots,p-2} b_i(s)\gamma_i\,z^i\bmod z^e,
 \qquad b_i(X)=1+X^i-(1+X)^i.                                         \tag{2}
\]
选择相反的统一 Frobenius 约定只会改变相应的统一取值约定。为证明 (2)，设 \(E_s=1+\sigma_s-\sigma_{1+s}\)。Greenberg 的 Jacobi 和公式给出商 \(s\) 与商 \(t\) 的 Frobenius 标量的理想分解，其指数分别为 \(E_s\Theta,E_t\Theta\)，采用该文的共同互反约定。于是一个标量的 \(E_t\) 次幂与另一个的 \(E_s\) 次幂之比是单位，且各复嵌入下的绝对值均为一。两标量又都为 \(1\bmod\pi^3\)，故这个单位根只能为一。由 Chebotarev 及连续性得到 \((\rho_s)^{E_t}=(\rho_t)^{E_s}\)。模 \(\pi^e\) 的对数在 \(\mathbf F_p[z]/z^e\) 中计算，次数均小于 \(p\)，且 \(\rho_s\bar\rho_s=1\) 在此精度成立，所以只有上述奇数次。取第 \(i\) 个系数，\(E_t\) 的作用就是乘 \(b_i(t)\)。多项式 \(b_i\) 首项为 \(-iX^{i-1}\)，且在 \(0,-1\) 为零，故某个合法 \(t\) 有 \(b_i(t)\ne0\)；用该商来除得 \(\gamma_i\)，无需主商在此权非零。[Greenberg，第 3–5 节及定理 4](https://www.numdam.org/item/CM_1980__42_3_345_0/) · [两商的 Jacobi 恒等式](FERMAT_NINTH_WEIGHT_MASSEY_AND_THE_INTEGRAL_BOCKSTEIN.md)

以 \(1\mapsto\zeta_p\) 将 \(\gamma_i\) 扭为 \(\mu_p\) 系数，其张成的线（允许为零）恰是 \(\eta_i=e_{1-i}[1-\zeta_p]\) 张成的线。确实，Greenberg 定理 4 对全部商的 \(p\) 挠点合成域作了精确描述，即实圆分单位的 \(p\) 次根域。取第 \(i\) 权，该域的特征空间由各商对数的此权系数张成；由 (2) 它就是 \(\mathbf F_p\gamma_i\)。实圆分单位模 \(p\) 次幂在非平凡偶权 \(1-i\) 的像则由 \(\eta_i\) 张成，见其生成元 \((1-\zeta^a)/(1-\zeta)\) 的各权投影。这同时包含某个圆分单位本身为 \(p\) 次幂的情形。

## 3. 归一化以后再插值

在 \(G=\mathrm{Gal}(\Omega/K)\) 上，令 \(C\) 是在固定野素分解群恒零的一次函数空间，系数为平凡模 \(\mathbf F_p\)。微分取 \(df(g,h)=f(g)+f(h)-f(gh)\)。其在 \(C\) 中的核恰为 \(D\)：一切这样的同态给在野素分裂的处处不分歧特征；反过来 \(D\) 的域已经包含在 \(\Omega\)。取一个固定的 \(\Delta\) 等变线性投影 \(P:C\to D\) 限制于 \(D\) 为恒等，用平均即可。给定 \(u\in D_d\)，在每个可用 \(s\) 将所取余循环
\[
             f_s=u+\sum_{j=1}^{n_d-1} f_{s,j}z^j
\]
归一至 \(P(f_{s,j})=0\) 对每个 \(j>0\) 成立。按 \(j\) 递增处理：\(P(f_{s,j})\in D_{d+j}\)，第一节提供它的严格局部零提升，所需的长度正好为 \(n_d-j=n_{d+j}\)。该提升乘 \(z^j\) 并减去即可，不改变前面坐标。如此获得的代表唯一，因为两个代表首个不同的坐标将属于 \(D\cap\ker P=0\)。这一步解决了不同商上的辅助余链原可独立选取的问题。

取 \(\mathbf F_p\) 线性映射 \(L:C^2(G,\mathbf F_p)\to\ker P\)，使 \(L(df)=f\) 对 \(f\in\ker P\) 成立；\(d\) 在这个子空间单射，故左逆存在。用 (2) 的右侧在 \(\mathbf F_p[X,z]/(z^{n_d})\) 形式取指数，记 \(1+\sum_j R_j(X)z^j\) 为所得的标量函数。对固定 \(u\)，递推定义函数值多项式
\[
 f_0(X)=u,\qquad
 H_j(X)=\sum_{i=1}^j R_i(X)\cup f_{j-i}(X),\qquad
 f_j(X)=-L(H_j(X)).                                                    \tag{3}
\]
此处 \((R_i\cup f)(g,h)=R_i(g)f(h)\)。每个 \(R_j\) 次数至多 \(j-1\)，在 \(0,-1\) 都为零。事实上一个贡献是若干 \(b_i(X)\) 的乘积，指数 \(i\) 的和为 \(j\)，每个因子的次数至多 \(i-1\)。归纳给 \(f_j,H_j\) 次数至多 \(j-1\)，\(j>0\) 时都在 \(0,-1\) 为零。在可用参数上，归一余循环的逐系数方程及 \(L\) 的定义保证它的实际坐标就是 \(f_j(s)\)。于是
\[
                            d f_j(X)+H_j(X)=0                           \tag{4}
\]
在每个可用 \(s\) 成立，在 \(0,-1\) 也成立。不同根至少 \(p-2\) 个，而 \(1\le j\le n_d-1\le p-2\)，次数至多 \(p-3\)。对每对 \(g,h\) 应用一元多项式的根数界，得到 (4) 在 \(\mathbf F_p[X]\) 中恒等成立。

在 \(X=0\) 作形式微分。所有含两个 \(b_i\) 因子的项为二阶零，且 \(R_i(0)=0,\ f_l(0)=0\) 对 \(i,l>0\) 成立。因此
\[
           d f'_j(0)=-R'_j(0)\cup u,\qquad
           R'_j(0)=-j\gamma_j\quad(j\ge3\text{ 为奇数}).               \tag{5}
\]
\(f'_j(0)\) 自身在野素恒零。故 (5) 给的是 \(\gamma_j\cup\widetilde u=0\) 的紧支撑等式，\(\widetilde u=(u,0)\)；复无穷处用修正上同调。对任意 \(x\in U\) 配对，算术对偶遂给
\[
      \langle u,\gamma_i\cup x\rangle=0
       \qquad(u\in D_d,\quad 3\le i<n_d,\quad i\text{ 奇}).           \tag{6}
\]
形式微分只施于有限系数多项式，未对任一族数域或未经比较的上同调类作微分。[紧支撑 Artin 配对](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md) · [有关增广滤过与高阶乘积的背景](https://www.math.ucla.edu/~sharifi/augmentation.pdf)

## 4. 终端指标恰好读到有理单位 \(p\)

取 \(3\le i\le p-2\) 为奇数。因 \([p]\in U^{(0)}\)，\(\gamma_i\cup[p]\in A^{(-i)}\)。选 \(d=e-i\)，即有 \(n_d=i+1\)。式 (6) 的最后一个可用次数正是 \(i\)，且 \(u\) 遍历整个 \(D_d\)。故 \(\gamma_i\cup[p]=0\)。第 2 节遂给对每个这样的 \(i\)，\([p]\cup\eta_i=0\)。剩下的平凡权投影为 \(\eta_1=[p]/e\)，其与 \([p]\) 的杯积由交替性为零；奇权部分由 \([\zeta_p]\) 张成，因为 \((1-\zeta_p)/(1-\zeta_p^{-1})=-\zeta_p\)。此处 \([p]\cup[\zeta_p]=0\) 来自 \(p=\prod_{a=1}^{p-1}(1-\zeta_p^a)\) 以及 \(S\) 整数上的 Steinberg 关系 \([\zeta_p^a]\cup[1-\zeta_p^a]=0\)。所有权相加即证 (1)。[McCallum–Sharifi，推论 2.6](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf)

**两侧素都较浅时。** 若可同时选 \(q_i\mid i\ (i=a,b)\) 满足 \(v_p(q_i^e-1)\le H-1\)，在每个可用商上两个局部深度至少 \(H\) 的见证点在有理饱和格中的最大初等因子至多 \(H-2\)。故其饱和秩二平面在扣除有理尖点挠以后整体映入当地 \(p^2\) 倍格。两维模 \(p\) 核类于是都能用当地可除 \(p^2\) 的有理点代表。将上文每个 \(n_d\) 替换为 \(e\) 即可：每个权的首层原像当地深度至少 \(2e-d+1\ge e\)，其余系数的校正常可截断至 \(e-j\)，跨权时下标按模 \(e\) 计算。根数界在 \(j=e-1\) 仍成立。因此 (6) 对所有奇 \(3\le i\le p-2\) 和所有 \(u\in D\) 同时成立。在此分支，每个非平凡偶权的实圆分单位与**任意** \(x\in U\) 的杯积都为零；特别是圆分 \(p\) 单位彼此的配对全零（\(\zeta_p\) 项用上述 Steinberg 关系）。这个分支包含 \(H=3\)。[两颗侧素的精度及 \(H=3\) 分支](FERMAT_TWO_INDEPENDENT_SIDE_ROWS_AND_LOCALIZATION_KERNEL.md)

相反方向需要算术输入。一个非零的 (1) 即排除秩二反例；上文既未假定它在每个非正则指数非零，也未将式 (6) 外推到不满射的高秩分次。

对 \(p=8089,43867,58741\)，已分别用 \(T_2,T_3\) 重算同一 Eisenstein 分量，所得 \((a_p-1)/p\bmod p\) 分别为 \(7629,28535,6761\)。相关广义 Bernoulli 条件也逐项核实，故 Sharifi 的判据给 (1) 的实际非零分量。对 \(9949,13411,14767\) 同样得到 \(1925,2054,11517\)。这些秩二指数都直接与 (1) 矛盾，结论覆盖第二情形的全部 \(H\)。在第一整圈之外，最低位加法出现进位，须使用带半圆分特征的提升；该步骤的侧素条件见专稿。[前三颗指数的算术证书](FERMAT_WEIGHT_THREE_CUP_SATURATION_THROUGH_2003.md) · [后三颗指数的算术证书](FERMAT_RANK_TWO_HALF_WEIGHT_BERNOULLI_CERTIFICATES.md) · [整圈进位与底域字符的提升](FERMAT_NINTH_WEIGHT_MASSEY_AND_THE_INTEGRAL_BOCKSTEIN.md)
