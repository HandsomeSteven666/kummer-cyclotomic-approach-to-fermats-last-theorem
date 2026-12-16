# 秩六时三次特征的射线类域塔与整类群范数

设 \(p\ge37,\ e=p-1,\ K=\mathbf Q(\zeta_p)\)，\(\Delta=\mathrm{Gal}(K/\mathbf Q)\)，\(\omega\) 为 Teichmüller 特征。设 \(\mathrm{Cl}(K)\{p\}^{(\omega^3)}=0\)。令 \(L=K(\eta_3^{1/p})\)，其中 \(\eta_3=e_{-2}[1-\zeta_p]\) 是非零 Kummer 类。其次数为 \(p\)，\(\Delta\) 在 \(\mathrm{Gal}(L/K)\) 上按 \(\omega^3\) 共轭。本文用 \(C(M)=\mathrm{Cl}(\mathcal O_M[1/p])\{p\}\) 表示有限整 \(p\) 群，用 \(b(M)=\dim C(M)/p\) 表示其秩。底层权三消失是秩六候选谱的已证条件。本文最后的类数下界另用第二情形与指定的谱假设。[秩六必要条件及逐首权块长表](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md) · [三次字符与圆分单位的取值](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

## 1. 三次特征的整提升与准确导子

**命题【本稿推导】。** 设 \(\mathfrak p\) 是 \(K\) 的野素。对每个 \(a\ge1\)，有
\[
 \mathrm{Cl}_{\mathfrak p^a}(K)\{p\}^{(\omega^3)}
 \simeq\mathbf Z/p^{\,\#\{j:1\le j<a,\ j\equiv3\bmod e\}} .
 \tag{1}
\]
于是 \(L/K\) 是共轭特征 \(\omega^3\)、仅在 \(p\) 处分歧的唯一 \(\mathbf Z_p\) 扩张的首层。此处唯一性指域。第 \(n\ge1\) 层的准确导子为 \(\mathfrak p^{\,4+(n-1)e}\)。选取生成字符时，仍可乘 \(\mathbf Z_p^\times\) 中的单位。

设 \(U_j=1+\mathfrak p^j\mathcal O_{K_{\mathfrak p}}\)。射线类群到普通类群的核由模 \(\mathfrak p^a\) 的单位除以整体单位像给出。整体单位的奇部分只含单位根，因为 \(u/\bar u\) 的每个复绝对值为一，且它为代数整数单位。\(p\) 主根单位只有权一。由于普通类群的权三也为零，射线类群的权三恰等于 \((U_1/U_a)^{(\omega^3)}\)。\(U_1/U_2\) 为权一，\(U_j/U_{j+1}\) 为权 \(j\) 的一维空间，这是从 \(\delta(\zeta_p-1)/(\zeta_p-1)\equiv\omega(\delta)\bmod\mathfrak p\) 读出的。在 \(U_2\) 上 \(p\) 进对数给 \(\mathfrak p^2\) 的加法格。权三格秩为一，因为局部 Galois 正规基使 \(K_{\mathfrak p}\) 为正则 \(\mathbf Q_p[\Delta]\) 模。各非零分次都在同一秩一格上，故该有限商循环，阶数如 (1)。沿 \(a\) 的自然满射取极限得 \(\mathbf Z_p\)。给定 Kummer 特征不在野素外分歧，且在野素处分歧，否则给普通权三非零商，遂由其共轭权及唯一的次数 \(p\) 商识别首层。[Stevenhagen，射线正合列 (2.3) 及导子定义](https://www.numdam.org/item/PMB_1989___1_A1_0.pdf#page=10)

若 \(3\mid e\)，置 \(H_3=\ker\omega^3\)，并在 \(\mathrm{Gal}(L/\mathbf Q)\) 选驯补群以提升 \(\Delta\)。\(H_3\) 的提升与野群可交换，且与驯补群可交换，故其像正规且与补群的选择无关。设
\[
 F=K^{H_3},\quad E=L^{H_3},\quad f=e/3,\quad
 \xi=\omega^3:\mathrm{Gal}(F/\mathbf Q)\longrightarrow\mathbf Z_p^\times .
\]
令 \(\mathfrak q\) 为 \(F\) 的野素。同样有
\[
 \mathrm{Cl}_{\mathfrak q^a}(F)\{p\}^{(\xi)}
   \simeq\mathbf Z/p^{\,\lceil(a-1)/f\rceil},\qquad a\ge1. \tag{2}
\]
事实上 \(K/F\) 次数三素于 \(p\)，故 \(F\) 的普通 \(\xi\) 群由理想延拓、范数识别到 \(K\) 的普通权三群。\(F\) 是 CM 域，\(\xi\) 在复共轭上取 \(-1\)，而 \(F\) 不含 \(\mu_p\)。从而没有整体单位的 \(\xi\) 项。局部分歧指数 \(f<p-1\)，故对数在 \(1+\mathfrak q\) 已是同构。取 \(N_{K/F}(1-\zeta_p)\) 为 \(F\) 的一致化元，第一分次的权为 \(\xi\)，第 \(j\) 分次为 \(\xi^j\)。与 (1) 同样计数即得 (2)。第 \(n\) 层准确导子为 \(\mathfrak q^{\,2+(n-1)f}\)，首层正是 \(E/F\)。特别地，\(\mathfrak q^2\) 的射线类群只需取一个明确特征的阶 \(p\) 商即可确定 \(E\)。

## 2. 各驯子群固定域的判别式和模 \(p\) 秩

令 \(H\le\Delta\) 为所选补群内指数 \(m\) 的子群，\(M=L^H\)。则
\[
 [M:\mathbf Q]=mp,\qquad |\mathrm{disc}(M)|=p^{m(p+3)-1}. \tag{3}
\]
由 (1) 首层的导子指数为四，故循环 \(p\) 扩张 \(L/K\) 唯一的上跳与下跳均为三。局部导子定理给出该等式，也可由导子–判别式公式直接算出 \(L/K\) 的不同理想指数 \(4(p-1)\)。全部分歧集中在 \(p\)，其在 \(L/\mathbf Q\) 全分歧。\(K/\mathbf Q\) 于 \(p\) 的不同理想指数为 \(e-1\)，故 \(L/\mathbf Q\) 的为 \(p(e-1)+4(p-1)=pe-1+3e\)。\(L/M\) 为次数 \(e/m\) 的驯扩张，再用不同理想的传递公式即得 (3)。当 \(m=1\) 时得到次数 \(p\)、绝对判别式 \(p^{p+2}\) 的固定域。当 \(3\mid e\) 时，(2) 还给 \(E/F\) 的下跳恰一。[Milne，局部与整体导子–判别式公式](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

令 \(n_{t,i}\) 表示 \(C(L)/p\) 中首权 \(t\)、长度大于 \(i\) 的块数，\(0\le i<p\)。首权来自 \(\sigma-1\) 余不变量，\(\sigma\) 生成 \(\mathrm{Gal}(L/K)\)。不必给全部空间选择 \(\Delta\) 稳定的 Jordan 基。用 \(\sigma-1\) 的幂过滤，映射 \((\sigma-1)^i\) 将余不变量满射到第 \(i\) 个分次，驯权平移 \(3i\)，其核按块长检测。由于 \(|H|\) 在 \(\mathbf Z_p\) 可逆，驯不变量与模 \(p\) 及取分次交换，理想延拓和范数识别 \(C(M)\simeq C(L)^H\)。因此
\[
 b(M)=\sum_t\sum_{\substack{0\le i<p\\t+3i\equiv0\pmod{\,e/m\,}}}n_{t,i}. \tag{4}
\]
这给出低次数域的逐权检验。对次数 \(p\) 固定域，当 \(3\mid e\) 且谱为 A、D 时，只需看首权 \(t=1-d\) 的两个块。令 \(r\) 为 \((d-1)/3\bmod f\) 在 \(0,\ldots,f-1\) 中的代表。\(r\ne0\)，因为底域平凡类群权消失。每块至多长 \(p=3f+1\)，故 \(b(L^\Delta)\le6\)。若 \(r\le3\) 则 (4) 迫秩至少二，若 \(r\le5\) 则至少一。这是对具体首权的条件界。

**秩六推论【本稿推导】。** 取 \(p>2^{31},\ 3\mid e\)，假定第二情形反例的底域类群为 A 或 D 型。上述 \(E\) 的 \(C(E)/p\) 恰有两个 Jordan 块，两块都至少长四，至少一个长六。对于 \(H_6\le\Delta\) 的六阶子群，
\[
 b(E)\ge10,\qquad b(L^{H_6})\ge5,\qquad
 |C(E)|\ge p^8\,|C(F)|. \tag{5}
\]
两型中首权 \(1-d\) 都有两维，且恰是全部模三为零的首权。平移 \(3i\) 保持模三剩余，因此 \(C(E)/p\) 完整保留且只保留这两块。已有逐首权的第四、六层界分别给二、一。又 \(1-d\) 可被六整除，在 \(H_6\) 上仅偶数 \(i\) 保留下来，长度至少四和六的两块至少贡献二和三。范数 \(C(E)\to C(F)\) 满射（下节给证明），从而 \(|pC(E)|\ge |pC(F)|\)。再用 \(b(F)=2\) 得整群阶下界。[A、D 两型的逐首权层数表](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md)

令 \(M=L^{H_6}\)，并用 \(+\)、\(-\) 表示 \(E/M\) 的对合 \(c\) 在整 \(p\) 群上的特征部分。还有整类数界
\[
 |C(M)|\ge p^3|C(F)|,\qquad
 \frac{|C(M)|^2}{|C(F)|}\le |C(E)|\le |C(M)|^2 . \tag{5a}
\]
两条底权皆偶，故 \(A=C(F)\) 的负部分为零。范数 \(C(E)^+\to A\) 满射，驯下降给 \(C(E)^+=C(M)\)，合并 \(b(M)\ge5,\ b(F)=2\) 得第一项。写 \(Y=(\sigma-\sigma^{-1})/2\)，则 \(Y=(\sigma-1)(1+\sigma^{-1})/2\)，第二因子在 \(\mathbf Z_p[C_p]\) 可逆。因 \(c\sigma c^{-1}=\sigma^{-1}\)，\(Y\) 互换正负部分。因此 \(C(E)/YC(E)=A\) 给出 \(Y:C(E)^+\twoheadrightarrow C(E)^-\)，且 \(Y:C(E)^-\to C(E)^+\) 的余核为 \(A\)。比较阶得到第二项。这里 \(M/F^{\langle c\rangle}\) 为次数 \(p\) 的子扩张，\(+\) 只指所选对合的不变量。

## 3. 整类群的各级范数判据

以下对 \(E/F\) 或 \(L/K\) 都适用。设 \(Y/X\) 为循环 \(p\) 次扩张，只有一颗有限素分歧，它全分歧，令此素及其上方素在类群中可逆；无穷处采用普通类群。记 \(C=C(Y), A=C(X)\)，\(N\) 是理想范数，\(\iota\) 是延拓，\(T=\sigma-1\)。此处 \(C(X),C(Y)\) 泛指对该素取 \(S\)-类群的 \(p\) 主部。则 \(C/TC\simeq A\)。确切地，取 \(Y\) 上指定素全分裂的最大不分歧阿贝尔 \(p\) 类域，所成域在 \(X\) 上正规。在给定素的分解群同构投到 \(\mathrm{Gal}(Y/X)\)，故其作为截面给半直积。阿贝尔化再杀去分解群及其共轭所得商为 \(C/TC\)。它是 \(X\) 上指定素分裂的最大不分歧阿贝尔 \(p\) 商，因为 \(X\) 的该类域与 \(Y\) 线性无交，合成后在 \(Y\) 上具有所需性质。互反相容识别诱导映射为 \(N\)。特别有整等式 \(|C^{\langle\sigma\rangle}|=|A|\)，也由单素分歧的模糊类数公式得到。[Li–Yu，Chevalley–Gras 公式，定理 2.1](https://www.numdam.org/item/10.5802/jtnb.1133.pdf#page=4)

**整范数公式【本稿推导】。** 令 \(P=\ker N=TC\)。群环范数 \(\Phi_p(\sigma)\) 杀 \(P\)，因此 \(P\) 是 \(\mathcal O=\mathbf Z_p[\zeta_p]\) 的有限长模，\(\pi=\zeta_p-1\) 的作用是 \(T\)。若 \(q_j\) 是 \(P\) 的 \(\mathcal O\) 初等因子中长度至少 \(j\) 的个数，则
\[
     p^{q_j}=[A:N(C[T^j])],\qquad pA\subseteq N(C[T^j]),\quad j\ge1. \tag{6}
\]
由于 \(\iota(A)\subset C[T]\) 且 \(N\iota=p\)，得第二式。第一式来自有限群的核余核计数
\[
 |C[T^j]|=|C/T^jC|=|A|\,|P/\pi^{j-1}P|,\qquad
 |N(C[T^j])|=|C[T^j]|/|P[\pi^j]|.
\]
同一有限 \(\mathcal O\) 模上 \(|P/\pi^jP|=|P[\pi^j]|\)，取相邻阶数商即得 (6)。

若 \(C/p\) 有 \(k\) 个块长度至少 \(j+1\)，则 \(q_j\ge k\)。事实上将整 \(T^j\) 核约化到 \(C/p\)，其范数模 \(p\) 属于 \(N((C/p)[T^j])\)。后者在 \(A/p\simeq (C/p)/T(C/p)\) 之余维恰为长度至少 \(j+1\) 的块数。结合 (5)、(6)，\(P\) 在 \(E/F\) 上有恰两个 \(\mathcal O\) 初等因子，两者长度至少三，且至少一个长度至少五。等价地，反例必须满足
\[
 N(C[T])=N(C[T^2])=N(C[T^3])=pA,\qquad
 [A:N(C[T^4])]\ge p,\quad [A:N(C[T^5])]\ge p. \tag{7}
\]
任一级实际范数超出此界即排除该指数的两型。另有一个独立的模 \(p\) 检验。因 \(N\) 满射，\(\iota(A/p)\) 的像为 \(\Phi_p(\sigma)(C/p)=T^{p-1}(C/p)\)，故其维数正是长恰 \(p\) 的块数。此处 \(\iota(A/p)\) 指延拓到 \(C/p\) 后的像。任何给定的 \(p^n\) 阶底域字符可经 \(N\) 拉回到上域，在上域保持同阶并受 \(\sigma\) 固定；反向从上域下降所需且充分的是它杀掉 \(TC\)，因为 \(C/TC=A\)。这说明实际计算中可分别检查字符阶数与块长。

单独知道底域整类群和模糊类数，尚不能给出与 (5) 冲突的块长上界。举例取 \(A=(\mathbf Z/p)^2\)，让 \(C=\mathcal O/\pi^4\oplus\mathcal O/\pi^6\)，取 \(\sigma=\zeta_p\) 乘法，范数映射为商到 \(C/TC=A\)，理想延拓在这个抽象模型取零。则 \(|C^{\langle\sigma\rangle}|=|A|\)、\(N\iota=p\)、\(\iota N=\Phi_p(\sigma)\) 及 (7) 同时成立。这个例子检验的是有限模关系。对指定数域独立算出 (5) 或 (7) 的反例，或证明相应的算术上界，仍是得到全局矛盾所需的输入。
