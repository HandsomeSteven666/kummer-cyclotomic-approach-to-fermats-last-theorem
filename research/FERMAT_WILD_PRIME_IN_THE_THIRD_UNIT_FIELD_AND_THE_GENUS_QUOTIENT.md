# 第三圆分单位域的野素理想类与最后三重障碍

**本稿推导。** 设 \(p\ge37,\ e=p-1,\ K=\mathbf Q(\zeta_p)\)，假设有费马第二情形反例且 \(\dim\mathrm{Cl}(K)/p=6\)。令 \(\eta_j=e_{1-j}[1-\zeta_p]\)，\(L=K(\eta_3^{1/p})\)，\(\Gamma=\operatorname{Gal}(L/K)=\langle\sigma\rangle\)，\(\mathfrak P\) 为 \(L\) 的唯一野素。已证第三圆分字符 \(\alpha_3\) 在野素分歧，故此处全分歧。令
\[
 A=\mathrm{Cl}(L)/p,\quad B=\mathrm{Cl}(\mathcal O_L[1/p])/p,\quad
 x=\log\sigma=\sum_{j=1}^{p-1}(-1)^{j+1}(\sigma-1)^j/j .
\]
在秩六反例下，前稿给一个线性泛函 \(c\) 于 \((\mathrm{Cl}(K)/p)^{(-6),\vee}\)：它是相对次数六的严格三重障碍，全部普通商的这个终端读数都等于 \(c\) 乘 \((XYZ)^2\)，至多差一个公共非零常数。下标按 \(e\) 取模。[终端读数的构造，第 3 节](FERMAT_TERMINAL_FROBENIUS_POLYNOMIAL_AT_CLASS_RANK_SIX.md) · [三权字符及既有块数](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md)

**定理。** 令 \(w=[\mathfrak P]\in A\)。有
\[
                     w\in x^2 A,\qquad c=0\ \Longleftrightarrow\ w\in x^3 A .       \tag{1}
\]
因此，检验 \(c\) 只需普通类群的商 \(A/x^3 A\)。若 \(w\in x^3 A\)，则 \(B\) 的六块全部长至少三，至少五块长四。若 \(w\notin x^3 A\)，则普通类群存在头权 \(-6\)、长度恰三的 Jordan 块，且 \(w\) 在该块的末端投影非零。这样的例外只可能出现在第 3 节的有限素数集合内。另将后几层一并计数，第 6 节对所有表外秩六反例给出 \(\dim B\ge26\)，也适用于 \(p\equiv2\bmod3\)。

## 1. 普通类群的亏格商与野素的头两层

令 \(N/L\) 为最大初等阿贝尔普通不分歧 \(p\) 扩张。该域在 \(\mathbf Q\) 上正规。固定一个野素，在 \(\operatorname{Gal}(N/K)\) 中惯性恰以同构映到 \(\Gamma\)：在 \(N/L\) 中惯性为零，且 \(L/K\) 此处全分歧。用这个惯性作截面给 \(\operatorname{Gal}(N/K)=A\rtimes\Gamma\)。在 \(N/\mathbf Q\) 的同一野素惯性中可取 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 的驯补群，保持上述截面及分解群。于是
\[
                  A/xA\simeq \mathrm{Cl}(K)/p                                      \tag{2}
\]
并与 \(\Delta\) 作用相容。事实上 \(xA=(\sigma-1)A\)，阿贝尔化后再除以惯性即得 \(A/xA\)，对应 \(K\) 的初等不分歧扩张。反向，\(K\) 的每个初等不分歧阿贝尔扩张与 \(L\) 的合成均包含于 \(N\)，所以已经取得最大者。(2) 的映射是理想范数。

在 \(A\) 上 \(x^p=0\)，且 \(\delta x\delta^{-1}=\omega(\delta)^3x\)，因为对一元截断对数有 \(\log(\sigma^b)=b\log\sigma\)。可选各 Jordan 块的生成元为纯权：在 \(x\) 的像核滤过中分次选取纯权基，并利用 \(\Delta\) 半单将原像投到所需的权。于是一个长度 \(m\)、头权 \(t\) 的块，其 \(x\) 核为末项一条线，权 \(t+3(m-1)\)。唯一野素的类 \(w\) 被 \(\Gamma,\Delta\) 同时固定。若它在长度一或二的块中分量非零，则 (2) 应有头权 \(0\) 或 \(-3\)。前者由范数到 \(\mathbf Q\) 为零，后者由 Herbrand 定理和 \(B_4=-1/30\) 为零。这证明 \(w\in x^2A\)。若 \(w\notin x^3A\)，其非零像必来自一个长度恰三、头权 \(-6\) 的块。

## 2. 普通余循环与严格余循环的差

取 \(\alpha_3(\sigma)=1\) 的归一化。令 \(V_3=\mathbf F_p[z]/(z^3)\)，\(\sigma\) 作用为乘 \(\exp(z)\)，驯权从常数项起分别是 \(-6,-3,0\)。最后一条线是平凡系数 \(z^2\mathbf F_p\)。对 \(\Delta\)-等变、\(\mathbf F_p[x]\)-线性的映射 \(\varphi:A\to V_3\)，由上一节半直积可构造全局余循环
\[
                  f(a\sigma^j)=\varphi(a),\qquad a\in A .
\]
它在野素惯性为零；在分解群上，来自 \(A\) 的部分由 \(N/L\) 的算术 Frobenius \(w\) 生成，各点的值落在 \(\varphi(w)\) 所张的线。由于 \(w\in x^2A\)，前两坐标在整个野素分解群都为零。若 \(w\notin x^3A\)，取第 1 节的一条三层块投影作为 \(\varphi\)，得 \(\varphi(w)\ne0\)，且其常数项是非零的普通类首字符 \(u\)。同一个首字符的严格第二坐标唯一：两解之差是野素分裂、其余素不分歧的权 \(-3\) 纯字符，而该普通类群权为零。因而这给前稿所用的三重障碍本身。局部终端非分歧字符在 \(\mathfrak P\) 的 Frobenius 非零，和 \([p]\) 配对时相乘的赋值为 \(v_{K_p}(p)=e\)，故 \(c(u)\ne0\)。

反过来，若某个首字符的三重障碍非零，取一个普通参数，前稿的实际有理点余循环给出前两坐标严格、末坐标在野素为非零非分歧字符的三层余循环。这里的三层可直接从相对 \(0,3,6\) 的三个系数取出：该首权到终端只有六格，Jacobi 表示的一、二、四次系数为零，五次系数在第六格仅乘一次修正，而归一化的一次修正为零。把三权字符乘相同非零数只重标 \(z\)。限制至 \(G_L\) 后系数作用平凡，余循环成为全体有限素不分歧的同态 \(A\to V_3\)。它是 \(\Gamma\)-等变的，杀掉 \(x^3A\)。\(L/K\) 全分歧且末线系数平凡，剩余 Frobenius 的读数保持非零，故 \(w\notin x^3A\)。这完成 (1)。

若 \(w\in x^3A\)，全部六个首字符在 \(B\) 上均有三层严格提升。既有第四层损失至多来自头权 \(-8\) 的一维障碍，于是前四个块数至少 \(6,6,6,5\)，其和给 23。若 (1) 右边失败，则在驯补群固定域 \(E=L^\Delta\) 的唯一野素 \(\mathfrak p\) 有 \([\mathfrak p]\notin p\mathrm{Cl}(E)\)，因为 \(\mathfrak p\mathcal O_L=\mathfrak P^e\)，且 \(e\) 素于 \(p\)。又 \(\mathfrak p^p=(p)\)，故 \([\mathfrak p]\) 生成 \(\mathrm{Cl}(E)\{p\}\) 的一个阶 \(p\) 直和项。一枚阶 \(p\) 而非 \(p\) 倍的元素与某个模 \(p\) 字符配对为一，提供直和的收缩映射。

## 3. 两个固定负权的有限例外

Soulé 对每个固定奇数 \(n>1\) 证明，若 \(p>v(n)\)，则完整圆分类群分量 \(C^{(p-n)}=0\)。其中 \(v(n)\) 显式可算，\(n\ge5\) 时可取 \(\log v(n)\le n^{224n^4}\)。更直接地，可能出现的这些素数整除固定有限群 \(K_{2n-2}(\mathbf Z)\) 的阶（这里 \(p\ge37\) 足以避开低素的约定）。因此 \(p>v(7)\) 已排除头权 \(-6\)，从 (1) 得一般下界 23。若 \(p>\max\{v(7),v(9)\}\)，则头权 \(-6,-8\) 同时消失，六块均至少四层，\(\dim B\ge24\)。适用范围包括 \(p\equiv2\bmod3\)，但显式界很大。当前一般表外素数的 \(K_{12}(\mathbf Z)\)、\(K_{16}(\mathbf Z)\) 的这些素因子尚未在此算出。[Soulé，§3.2 定理 4 以及导言的 Kurihara 满射](https://arxiv.org/pdf/math/9812171#page=11)

## 4. 在固定全族域中有多少颗野素

记 \(F_*=K(\eta_j^{1/p}:3\le j<e,\ j\ {\rm 奇})\)。以 \(r_t=\dim(\mathrm{Cl}(K)/p)^{(t)}\) 记底层权，\(a_j=r_{1-j},\ b_j=r_j\)。对上述 \(j\)，\(1-j\) 为非平凡偶权，普通单位的该权是秩一 \(\mathbf Z_p\) 格。圆分单位的相应子格由 \(e_{1-j}(1-\zeta_p)\) 生成，因在此权可选 \(\sigma\) 使 \(\sigma-1\) 为单位。圆分单位逐权指数公式给该子格指数的 \(p\) 部分等于同权类群的阶。因此，\(a_j>0\) 时 \(\eta_j=0\) 于 \(K^\times/K^{\times p}\)；\(a_j=0\) 时 \(\eta_j\) 张成该全单位模 \(p\) 的一维空间。[Mazur–Wiles 的逐权指数公式及其应用，Soulé §3.3](https://arxiv.org/pdf/math/9812171#page=12)

当 \(a_j=0,\ b_j>0\)，由反射 \(b_j=1\)。普通不分歧扩张的这条权 \(j\) 商有 Kummer 根式权 \(1-j\)。其伪单位的模 \(p\) 赋值类落在 \(\mathrm{Cl}(K)[p]^{(1-j)}=0\)，故根式来自全单位；于是它正是 \(\eta_j\)。底域野素主，在此不分歧扩张中完全分裂。当 \(a_j=b_j=0\)，非零的同一 \(\eta_j\) 必在野素分歧，否则会给 \(b_j>0\) 的普通类群商。各权不同，惯性子群又由 \(\Delta\) 保持，故可逐权合并。由此 \(\operatorname{Gal}(F_*/K)\) 的分解群等于惯性，商的维数正好是 \(a_j=0,b_j=1\) 的指标数。前一等式也可直接由本群各权都非平凡，而剩余扩张上的驯共轭平凡得出。[惯性补群固定域及范数判据](FERMAT_TERMINAL_FROBENIUS_POLYNOMIAL_AT_CLASS_RANK_SIX.md#5-用一个挠点子域的普通理想类检验-p-的提升)

取 \(E_*=F_*^\Delta\)，其中驯补群在选定野素惯性内。四个秩六零杯积谱中，B、C、D 均没有 \(a_j=0,b_j=1\) 的指标，因而 \(F_*,E_*\) 都只有一颗野素。全族伪单位范数筛在这些谱中只需检验 \(E_*\) 的这一颗素理想类是否为 \(p\) 倍。A 恰有一条该类的权 \(-d\)。此时 \(F_*\) 有 \(p\) 颗野素，取固定一颗为原点后按 \(\mathbf F_p(-d)\) 标号。置 \(f=\operatorname{ord}(\omega^d)\)，\(I=\operatorname{Gal}(F_*/K)\) 的野素惯性群。驯补群的轨道有一个单点，其余各长 \(f\)。故 \(E_*\) 有 \(1+(p-1)/f\) 颗野素，绝对剩余次数全为一，分歧指数分别为 \(|I|\) 及 \(|I| f\)。[秩六谱 A–D 的权表](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md#1-四种底层谱)

上述普通类群商判据不把野素的模 \(p\) 类自动置零。即使 \(L/K\) 只有一个分歧素，(2) 也只迫使其像在增广商消失；第二层由缺失头权进一步消失。第三级准确保留了 (1) 所述的野素类。

## 5. 所有分歧方向一起取增广平方

对 B、C、D 三谱，令 \(\Gamma_*=\operatorname{Gal}(F_*/K)\)，\(R=\mathbf F_p[\Gamma_*]\)，\(I\) 为增广理想，\(A_*=\mathrm{Cl}(F_*)/p\)，\(w_*\) 是唯一野素的类。则
\[
                                   w_*\in I^2A_* .                            \tag{3}
\]
A 型的多素版本见[惯性归零模及普通类群增广平方](FERMAT_SEVERAL_WILD_PRIMES_AND_THE_INERTIA_NORMALIZED_MODULE.md)。这个归属同时控制所有权；只投到若干单一循环子域时，不同生成元在 \(IA_*/I^2 A_*\) 中可能还有共同的关系。

取 \(\Gamma_*\) 的基 \(\sigma_i\) 及对偶加性字符 \(\alpha_i\)，按圆分单位的权选择；\(\alpha_i\) 是 \(\eta_i^\flat\) 的非零倍数。写 \(X_i=\sigma_i-1\bmod I^2\)。将 \(R/I^2\) 看作由 \(G_{K,S}\) 左乘作用的模，沿增广投影作 Tate 扭。于是 \([p]\in H^1_S(K,\mu_p)\) 的连接类有各坐标 \(\alpha_i\cup[p]\)：在一次余链上用常数代表提升，群作用多出的线性项正是 \(\sum_i\alpha_i X_i\)。这些杯积属于 \(H^2_S(K,\mu_p)\)，由秩六零杯积结论全为零；\([p]\) 是权零的圆分 \(p\)-单位分量。因此存在
\[
           \xi\in H^1_S(K,(R/I^2)(1)),\qquad \mathrm{aug}_*\xi=[p].
\]
对 \(A_*/I^2A_*\) 的任一标量线性泛函 \(v\)，以 \(\#\) 表示群环反演，作 \(\varphi:A_*\to (R/I^2)^\vee\)，\(\varphi(a)(r)=v(r^\#a)\)。它对 \(\Gamma_*\) 等变。在 \(F_*\) 的最大普通不分歧初等阿贝尔扩张中，唯一野素的惯性同构映到整个 \(\Gamma_*\)；故同第 1 节取得半直积，并可把 \(\varphi\) 在惯性上延为零而得到全局一次余循环。其野素分解群上的非分歧值为 \(v(w_*)\mathrm{aug}\)，因为 \(w_*\) 被 \(\Gamma_*\) 固定。在其它有限素，两类均不分歧，当地杯积为零。与 \(\xi\) 的全局杯积由互反律遂给 \(e\,v(w_*)=0\bmod p\)。这对全部 \(v\) 成立，即证 (3)。[各权的零杯积输入](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [全局和局部杯积的相容性](https://www.jmilne.org/math/Books/ADTnot.pdf)

同一证明给出一个逐层筛。若 \([p]\) 可从 \(H^1_S(K,(R/I^m)(1))\) 提升，则 \(w_*\in I^m A_*\)。而若已由理想关系直接得到 \(w_*\in I^{\lceil e/3\rceil}A_*\)，全部普通商都满足 \(W_s=T_s\)。事实上，在 \(F_*\) 上限制实际有理点的模 \(p\) 余循环，得到不分歧的 \(\Gamma_*\)-等变同态 \(A_*\to J_s[p]\)。其在 \(w_*\) 的值就是野素终端 Frobenius，每个 \(I\) 因子则因 Jacobi 标量最低非恒定项为三次而把像推进至少三层；\(\lambda^e\) 已杀死 \(J_s[p]\)。这项较深的理想关系尚未由 (3) 推出。

## 6. 表外指数的分裂类群至少二十六维

取 \(p>2^{31}\)；较小的素指数由已核的 HHO 范围覆盖。仍用四种零杯积谱 A–D。记 \(\ell_{m,t}\) 为 \(B\) 中头权 \(t\)、长度至少 \(m\) 的块数，\(\ell_m=\sum_t\ell_{m,t}\)。使用已证递推
\[
        \ell_{m+1,t}\ge\ell_{m,t}-\dim U_{t+3m},\qquad
        \dim U_j=r_j+\mathbf1_{j\ {\rm 偶}}+\mathbf1_{j=1}.
\]
最初两层各有六块，严格第三层只可能在头权 \(-6\) 损失一块。到第四层，只可能在 \(-8\) 再损失一块，第三层已取得的 \(-6\) 方向则因 \(U_3=0\) 全都保留。在小正头权 \(7,9,19,21\) 若有类群时，前三个提升直接在内部恒等式范围，故至第四层的块全都保留。[内部余链与块计数](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md) · [分层递推，第 3 节](FERMAT_RANK_FIVE_AND_THE_CLASS_GROUP_OF_THE_THIRD_CYCLOTOMIC_UNIT_FIELD.md) · [小指数的覆盖范围](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md)

* 若 \(-6,-8\) 均无，前四层共 24。考察各奇头加 12 的第五层目标。奇头 \(-11\) 不出现，因其非零需 \(p\mid\mathrm{num}(B_{12})=691\)。因此这种目标只有命中某个已占奇头才有损失。各谱至多有两个奇头，平移 \(12\) 无不动点或二循环，故至多有一个方向命中另一个。A 的奇头维数为 \(3,1\)，D 为 \(2,1\)，源至多损失源靶维数的较小者；B 的两个维数均为二，C 只有一个三维奇头。因此总有至少两块到第五层。
* 若只有 \(-6\) 出现，前四层至少 22。反射权为 \(7\)，谱 A、D 均须有非零的 \(-7\)，与 \(B_8=-1/30\) 矛盾，所以只有 B、C。C 的 \(7\) 头三块均到第五层，再因 \(U_{22}\) 一维至少两块到第六层。B 中奇头 \(7,t\) 各两块。若 \(t\ne19\)，这四块均到第五层：\(7+12\) 不是已有奇头，\(t+12=7,1\) 分别要求已排的 \(-5,-11\)。若 \(t=19\)，则 \(19\) 头的两块到第五层，\(U_{34}\) 一维，\(U_{37}=0\)，至少再得一块第六层和一块第七层。以上各支至少 26。
* 若只有 \(-8\) 出现，前四层至少 23。用 \(9\) 头；\(-9\) 由 \(B_{10}=5/66\) 排除，仍只有 B、C。C 的三块均到第五层。B 若另一头 \(t\ne21\)，四块都到第五层，因 \(t+12=9\) 要求 \(-3\)。若 \(t=21\)，取 \(21\) 头两块到第五层，\(U_{36}\) 一维再得一块第六层。
* 若两者都出现，唯一可能是 B 的 \(7,9\) 头各两块。前四层至少 21。\(U_{19}=U_{21}=0\)，四块都到第五层；\(U_{22},U_{24}\) 各一维，两头各至少有一块到第六层，总数至少 27。

把每个块按其长度逐层计数，综上得 \(\dim B\ge26\)。这个下界允许 (1) 两种互斥情况；在三循环分支还有更大的既有界。[三循环谱的 36 与 31 维界](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md#3-一个指定数域的分裂类群必须有长-jordan-块)

## 7. 次数 \(p\) 的候选域的不同理想

第 2 节的 \(E=L^\Delta\) 满足
\[
              |\operatorname{disc}(E)|=p^{p+2},\qquad
              [\mathfrak D_{E/\mathbf Q}]=2[\mathfrak p]\quad\text{于 }\mathrm{Cl}(E).
\]
在 \(K_p=\mathbf Q_p(\zeta_p)\) 记 \(\pi=\zeta_p-1\)。非零的当地 \(\eta_3\) 具有单位滤过深度 \(m=p-3\)：各 \(U^k/U^{k+1}\) 有权 \(k\bmod e\)，且 \(U^{p+1}\subset K_p^{\times p}\)，后者由第二层开始的通常对数和指数得到。在 \(1\le k\le p\) 中只有 \(p-3\) 给所需权 \(-2\)。取代表 \(1+t\) 满足 \(v_{K_p}(t)=m\)，令 \(z=(1+t)^{1/p}-1\)，此处取生成同一 \(L\) 完成域的根。模野素任一根都约化为一；分析 \((1+z)^p-1\) 的二项式，若 \(v_L(z)\ge p\)，则所有项赋值至少 \(p^2>pm=v_L(t)\)。故 \(v_L(z)<p\)，这时 \(z^p\) 是唯一最低项，给 \(v_L(z)=m\)。选 \(\sigma\) 使 \(\sigma(1+z)=\zeta_p(1+z)\)。有 \(v_L(\sigma z/z-1)=p-m=3\)。取 \(rm+sp=1\) 的整数 \(r,s\)，其中 \(p\nmid r\)；一致化元 \(z^r\pi^s\) 的对应商也恰有赋值三。这给出唯一野跳 \(3\)。

在 \(L/\mathbf Q\) 的低编号分歧群，\(G_0\) 的阶为 \(pe\)，\(G_1,G_2,G_3\) 的阶均为 \(p\)，其后平凡。由不同指数的分歧群和式，\(v_L(\mathfrak D_{L/\mathbf Q})=pe-1+3e\)。局部 \(L/E\) 全驯分歧，指数 \(e-1\)，故 \(v_E(\mathfrak D_{E/\mathbf Q})=(pe-1+3e-(e-1))/e=p+2\)。别处均不分歧，且 \(\mathfrak p^p=(p)\)，给出两式。若不同理想为主，或仅其类可除 \(p\)，即由 (1) 和第 2 节得 \(c=0\)。特别，若 \(\mathcal O_E=\mathbf Z[\theta]\)，不同理想由极小多项式的 \(f'(\theta)\) 生成，亦得此结论。因此非零的严格三重障碍将强迫这个次数 \(p\) 的域没有绝对整幂基。
## 8. 次数 \(p\) 子域的普通类秩与第一层 Hilbert 类域

Hecke 的定理给绝对不同理想的类属于 \(2\mathrm{Cl}(E)\)。第 7 节的等式已经指定一个平方根 \([\mathfrak p]\)；乘二在奇素数主部上可逆。一般平方性本身因而没有给出 \([\mathfrak p]\) 可除 \(p\) 的条件。关于奇次数域相对类群的 Hecke 互反定律具体作用在二挠部分。[Schmid，*Differents, discriminants and Steinitz classes*](https://doi.org/10.1112/blms/bds092) · [Shnidman–Siad，*Hecke reciprocity and class groups*](https://arxiv.org/abs/2506.13749)

**命题【本稿推导】。** 在本稿的秩六反例假设下，记 \(d_E=\dim_{\mathbf F_p}\mathrm{Cl}(E)/p\)，并将六条普通 Jordan 块的头权、长度分别记作 \(t_i,m_i\)。则
\[
 d_E=\sum_{i=1}^{6}\#\{\,0\le k<m_i:t_i+3k\equiv0\bmod e\,\},\qquad
 r_{-6}\le d_E\le6 .
\]
若谱为 C 且 \(a_7=3\)，则 \(3\le d_E\le6\)。若此谱有 \(d_E\ge4\)，至少一条头权 \(7\) 的普通块长度达到 \((p-5)/3\)。

事实上，\(L/E\) 的扩张和范数在 \(p\) 主类群上给 \(\mathrm{Cl}(E)\{p\}=\mathrm{Cl}(L)\{p\}^{\Delta}\)：两种复合分别为乘 \(e\) 与 \(\sum_{\delta\in\Delta}\delta\)。取 \(\Delta\) 不变分量与模 \(p\) 相容，逐块应用第 1 节的权公式即得等式。若 \(3\nmid e\)，同一块中两次命中零权只能在 \(k=0,e\)（因 \(m_i\le p=e+1\)），而头权零由 (2) 排除。若 \(3\mid e\)，四谱分类只容许 A、D，恰有两块头权被三整除。每块零权项间距为 \(e/3\)，同理若有四项将要求头权为零；故合计至多六项。[四谱和模三分量计数](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md#1-四种底层谱)

对下界，严格三层提升在头权 \(-6\) 的可损失维数至多一。若损失一维，第 2 节实际有理点的三层普通余循环补回一条具有独立首字符的普通提升。于是所有头权 \(-6\) 的普通块均到第三层，各贡献一个零权。在 \(a_7=3\) 的 C 谱，\(3\nmid e\)，只有 \(-6,7\) 两头，各三块。头权 \(7\) 首次命中零权在 \(k=(e-7)/3\)，证明所述长块界。

最后，若 \(c\ne0\) 且 \(d_E=1\)，第 2 节的阶 \(p\) 直和项已是整个 \(\mathrm{Cl}(E)\{p\}\)。最大不分歧 pro-\(p\) 扩张的群由一个元素拓扑生成，故为其自身的阿贝尔化 \(C_p\)。于是整个 Hilbert \(p\) 类域塔止于第一层 \(H/E\)。野素 \(\mathfrak p\) 在 \(H/E\) 惰性，因为其 Frobenius 生成全群；\(H\) 的 \(p\) 主类群为零，故 \([\mathfrak p]\) 在 \(H\) 主化。惰性和主化在此可以同时成立，后一事实并不回推底域的 \(c=0\)。

## 9. 全族域的等变同态、加权层数与类秩下界

取秩六第二情形的 B、C、D 谱，令 \(k=\mathbf F_p,\ N=F_*,\ H=\mathrm{Gal}(N/K),\ G=\mathrm{Gal}(N/\mathbf Q)=H\rtimes\Delta,\ R=k[H]\)，记 \(C=\mathrm{Cl}(N)/p\)，\(w=[\mathfrak P]\)。第 4 节给出 \(N/\mathbf Q\) 在唯一野素全分歧。在一个普通参数 \(s\) 上写 \(M_s=J_s[p]\)。其有理尖点线记为 \(kL_s\)，选定生成元 \(L_s\)。设 \(T_s\) 是野素当地 Kummer 类在非分歧尖点线内的有理点类，\(W_s\) 是其中当地 Kummer 类为零者。

**逐商判据【本稿推导】。** 限制到 \(G_N\) 给出同构
\[
       T_s\simeq\mathrm{Hom}_{k[G]}(C,M_s),\qquad
       W_s\simeq\mathrm{Hom}_{k[G]}(C/kw,M_s).
       \tag{4}
\]
令 \(M_s^*=\mathrm{Hom}_k(M_s,k)\)，取右 \(R\) 作用 \((\ell r)(v)=\ell(rv)\)。唯一的 \(\Delta\) 不变泛函 \(\ell_s\) 满足 \(\ell_s(L_s)=1\)。则
\[
    W_s=T_s\quad\Longleftrightarrow\quad
                    \ell_s\otimes w=0\quad\text{于 }M_s^*\otimes_R C.       \tag{5}
\]

先在 \(\mathbf Q\) 上取 Selmer 条件 \(\mathcal F_1,\mathcal F_0\)。在 \(\ell\ne p\) 处，\(J_s\) 良约化，局部 Kummer 像等于 \(H^1_{\rm ur}(\mathbf Q_\ell,M_s)\)。乘 \(p\) 在约化核上可逆，有限剩余域上的 Kummer 正合列及 Lang 定理给出所需同构。在 \(p\) 处，\(\mathcal F_1\) 是 \(\mathrm{ur}\cdot kL_s\)，取 \(\mathrm{ur}\) 在算术 Frobenius 上为一，\(\mathcal F_0=0\)。此非分歧线在局部上同调中非零，由 \(M_s^{I_p}=kL_s\) 及非分歧上同调的膨胀可见。它等于当地 \(P^1\) 的 Kummer 像，因而 \(T_s\subseteq\mathrm{Sel}_{\mathcal F_1}\)。六点定理给 \(\dim T_s=6\)。[当地非分歧线，第 3 节](FERMAT_FINAL_CUSPIDAL_ISOGENY_AND_THE_UNRAMIFIED_LOCAL_LINE.md) · [六个有理方向](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [逐权上界及 Selmer 等式，第 4 节](FERMAT_TERMINAL_FROBENIUS_POLYNOMIAL_AT_CLASS_RANK_SIX.md#4-改换野素-selmer-条件的对偶项)

在 \(G_N\) 上 \(M_s\) 作用平凡，故限制一个 \(\mathcal F_1\) 类得到处处不分歧的同态，因而得到 (4) 右端的 \(\varphi\)。限制的核来自 \(H^1(G,M_s)\)。该核的类在野素惯性上为零，而 \(I_p\to G\) 满射，从 \(H^1(G,M_s)\) 到 \(H^1(I_p,M_s)\) 的膨胀单射，所以核为零。另一方面，亏格商 \(C/IC=\mathrm{Cl}(K)/p\) 给出六个纯权 \(R\) 生成元，下面详证。每个生成元在 \(M_s\) 中的像限于一条纯权线。因此
\[
  6=\dim T_s\le\dim\mathrm{Sel}_{\mathcal F_1}
       \le\dim\mathrm{Hom}_{k[G]}(C,M_s)\le6 .
\]
这就同时给满射及六维的 Selmer 等式。野素在 \(N/\mathbf Q\) 剩余次数一，故其 Frobenius 对应 \(w\)，且当地非分歧尖点类限制后在 \(w\) 上取原值。故 \(\mathcal F_0\) 恰要求 \(\varphi(w)=0\)。最后，有限维线性对偶给
\[
           (M_s^*\otimes_R C)^*\simeq\mathrm{Hom}_R(C,M_s).
\]
张量 \(\ell_s\otimes w\) 是 \(\Delta\) 不变元，故在右边对 \(\Delta\) 平均仍能检出其非零性。其配对正是 \(\ell_s(\varphi(w))\)，证得 (5)。[全分歧时的惯性截面及增广深度](FERMAT_AUGMENTATION_DEPTH_OF_THE_WILD_PRIME_AND_STRICT_LIFTS_OF_P.md#2-普通类域给出的反向推导)

**加权充分条件【本稿推导】。** 记六个头权 \(t_i\) 为 \(\mathrm{Cl}(K)/p\) 按重数列出的正代表，\(1\le t_i\le e\)，置 \(d_0=\min_i t_i\)。第 1 节的亏格商证明对初等阿贝尔 \(H\) 仍适用：在 \(C\rtimes H\) 中阿贝尔化并除掉惯性，得 \(C/IC=\mathrm{Cl}(K)/p\)。由 \(\Delta\) 半单性可选纯权提升 \(c_1,\dots,c_6\)；因 \(I\) 幂零，它们生成 \(R\)-模 \(C\)。每个 \(M_s\) 的 \(\lambda^a/\lambda^{a+1}\) 层有权 \(a+1\)，每权只出现一次，故 \(\varphi(c_i)\in\lambda^{t_i-1}M_s\)。

对 \(H\) 的每个非零纯权 \(j\) 取生成元 \(\sigma_j\)，写 \(X_j=\log\sigma_j\)。在 \(M_s\) 上 \(X_j\) 以乘一个属于 \(\lambda^j\) 的 Jacobi 标量作用。取模 \(p\) 的纯权一致化元 \(z\)，此标量为 \(u_j b_j(s)z^j\)，其中 \(b_j(s)=1+s^j+(-1-s)^j\)，\(u_j\in k^\times\) 由生成元与统一坐标决定。由此
\[
  J_D=(\,\prod_jX_j^{a_j}:\ \sum_jj a_j\ge D\,),\qquad D=e+1-d_0,
  \qquad w\in J_D C\ \Longrightarrow\ W_s=T_s\quad\text{对每个普通 }s .
\]
事实上 \(J_D\varphi(C)\subseteq\lambda^{D+d_0-1}M_s=0\)。各 \(j\ge3\)，所以 \(w\in I^{\lceil(e+1-d_0)/3\rceil}C\) 亦足够。反演将每个 \(X_j\) 送到 \(-X_j\)，故 \(J_D\) 在反演下稳定。全族域的增广提升定理把 \(w\in J_DC\) 等价地改写为 \([p]\) 在 \((R/J_D)(1)\) 中可提升。[纯权 Jacobi 系数，第 4 节](FERMAT_ONE_DEEP_CLASS_AND_HIGH_CUP_DETERMINANTS.md#4-确定每个-jacobi-系数的比例) · [一般理想的增广提升定理](FERMAT_AUGMENTATION_DEPTH_OF_THE_WILD_PRIME_AND_STRICT_LIFTS_OF_P.md)

**指定三、五权的独立理想类【本稿推导】。** 下界可由六个生成元只在 \(X_3,X_5\) 作用下的像取得。写 \(n(D)=\#\{(a,b)\in\mathbf Z_{\ge0}^2:3a+5b\le D\}\)。则
\[
        \dim_k C\ge \sum_{i=1}^6 n(e-t_i)\ \ge\
        \begin{cases}
          (p-2)^2/30+2,&\text{谱 B},\\
          (p-2)^2/20,&\text{谱 C、D}.
        \end{cases}                                                      \tag{6}
\]
由 (4)，每个 \(s\) 的等变同态空间均为六维。取值映射 \(\varphi\mapsto(\varphi(c_i))_i\) 单射，目标是六条纯权线的直和，故满射。特别地对各 \(i,s\) 存在 \(\varphi_{i,s}\)，只在 \(c_i\) 上取给定非零纯权向量。\(X_3,X_5\) 两个方向均存在，由 \(-2,-4\) 类群的消失及圆分单位逐权指数得到。其系数分别正比于 \(S_3(s),S_2(s)S_3(s)\)，其中 \(S_3(s)=-s(1+s),\ S_2(s)=-(1+s+s^2)\)。[三、五权字符非零及其归一化](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md)

在 \(C\) 中取元素 \(X_3^aX_5^bc_i\)，其中 \(3a+5b\le e-t_i\)。若它们有线性关系，依次用 \(\varphi_{i,s}\) 孤立每个 \(i\)。对固定的 \(k'=3a+5b\)，其像在 \(M_s\) 的第 \(t_i-1+k'\) 层；各 \(k'\) 的纯权互异。该层给各个 \(s\) 上的多项式关系，系数函数是
\[
                          S_3(s)^{a+b} S_2(s)^b
\]
乘非零常数（两生成元的统一归一化）。固定 \(k'\) 时 \(a+b\) 彼此不同，所列多项式在 \(s=0\) 的消失阶不同，故在线性空间 \(k[s]\) 中独立。它们的次数 \(2a+4b\le4k'/5\le4(p-2)/5<p-7\) 对 \(p\ge37\) 成立。排除 \(0,-1\)、三种分支权重复和至多两个三循环参数之后，仍有至少 \(p-7\) 个普通参数。因此在所有普通 \(s\) 上求值仍保持独立，原关系系数全为零。

三角形 \(3x+5y\le D,\ x,y\ge0\) 被这些格点右上的单位方格覆盖，故 \(n(D)\ge D^2/30\)。一对反射头权 \(t,p-t\) 给出的两个 \(D\) 之和为 \(p-2\)，两项合计至少 \((p-2)^2/60\)。C、D 有三对，B 有两对及两条额外的头，每条至少贡献常数单项式。由此得 (6)。特别地，只保留等号 \(3a+5b=e-t_i\) 的单项式，它们都是零权，仍独立。由第 8 节的素于 \(p\) 次下降，子域 \(N^\Delta\) 的普通模 \(p\) 类群维数至少为这些等号解按六个头权计的总数。野素类 \(w\) 在张量商中的具体位置仍由 (5) 检验。
