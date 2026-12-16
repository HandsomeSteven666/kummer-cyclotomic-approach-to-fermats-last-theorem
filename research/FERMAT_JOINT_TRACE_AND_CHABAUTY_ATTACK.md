# 费马商曲线的联合迹、第五层函数与 Chabauty 检测

对每个费马商，现可在 \(2\) 处比较同一原点的六个排列。对 \(p\ge13\)，一般商产生秩六的有理子群，超椭圆商产生秩三的子群。历史的秩上界在这里可直接用于排除，详见[商曲线秩条件及 Kummer 下界](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)。

2026-11-24，第四次独立攻击，主要对应缺口第 1、9 项。对 \(p\ge7\)，本稿把第三轮的第四层同余合成同一个费马点的**无扭点平移的全局关系**。三组商曲线像的除子类之和 \(T\) 非零，并且 \(T\in\lambda^4J(K)\)。对第二情形，若 \(p\ge11\) 且 \(p\nmid\operatorname{num}(B_{p-5})\)，则 \(T\in\lambda^6J(K)\)。若唯一可能的不规则指标为 \(p-3\)，则可推出 \(T\in pJ(\mathbb Q)\)。本稿还证明第五层必须使用非尖点支撑，给出一条有明确秩输入的 Coleman 方程和统一尖点消失阶界。尚无一般两种情形的排除。

第五轮在[第五层全局读值与联合迹的整幂可除性](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md)补出一颗好素数的全局读值、三商第五层的几何独立性及两个实际剩余域函数。对唯一不规则指标为 \(p-3\) 的分支，联合迹进一步到 \(\lambda^{p+3}\)，续层对应真实有限系数的局部–全局障碍。

## 1. 同一原费马点给出的三个第四层坐标

设 \(p\ge7\)，\(\mathcal F:r^p+s^p=1\)，\(K=\mathbb Q(\zeta_p)\)，\(e=p-1\)，\(\lambda=1-\zeta_p\)。原整数三元组记为 \(A^p+B^p+C_0^p=0\)，用 \(r=-B/A,\ s=-C_0/A,\ z=-s/r\)。对商曲线
\[
C_{a,b}:\quad w^p=t^a(1-t)^b,\qquad
(t,w)=(r^p,r^as^b),\qquad 1\le a,b,\quad a+b<p ,
\]
记 \(J_{a,b}=\operatorname{Jac}(C_{a,b})\)，\(P_1=[(0,0)-\infty]\)，\(D=[(t,w)-\infty]\)。第三轮已证：存在唯一 \(k_{a,b}\in\mathbb F_p\) 使 \(D-k_{a,b}P_1\in\lambda^4J_{a,b}(K)\)。其几何第二坐标 \(W_2=f_2(r)^a/f_2(s)^b\)，其中
\[
 f_j(x)=\prod_{i=1}^{p-1}(1-\zeta_p^i x)^{i^j},\qquad
 \mathcal E=f_2(1),\qquad L=K(\mathcal E^{1/p}).
\]
实际点的三个 \(f_2\) 类都在非零单位线 \(\langle[\mathcal E]\rangle\) 上。写 \([f_2(x)]=\nu_x[\mathcal E]\)（\(x=r,s,z\)）。平方尖点关系给 \(\nu_r+\nu_s+\nu_z=1\)，实际第一权重坐标 \(f_1(r)\) 已是 \(K\) 中的 \(p\) 次幂。[第四层坐标、除子及坏素修正](FERMAT_QUOTIENT_FOURTH_SELMER_ATTACK.md#3-保留原重数并降回固定底域)

**共同标签公式。** 对同一原有序对，
\[
                        k_{a,b}=\nu_s-\frac{a}{b}\nu_r .                  \tag{1}
\]
证明时从第四层推至第三层。因 \(D\) 可被 \(\lambda^2\) 整除，\(\delta_{\lambda^3}(D)\) 来自两个提升之后的首层 Kummer 类。在第三轮的几何模型上，这条相对覆盖由 \(W_2\) 开根，比较时所有点使用同一个特征标和基尖点。可选择原 \((r,s)\) 对应的第一提升，再选 \(f_1(r)\) 的开根得到第二提升。更换第二提升只加 \(J[\lambda^2](K)\subset\lambda J(K)\)，首层坐标不变。在 \((r,s)=(0,1)\)，其商曲线像就是 \(P_1\) 所用的尖点，且 \(W_2=\mathcal E^{-b}\)，该处 \(f_1(r)=1\)。因此 \(\delta_{\lambda^3}(P_1)\) 读出的比例是 \(-b\)，非零。将 \(a\nu_r-b\nu_s\) 与 \(-b\) 相除得 (1)。归一化在无穷远使用第三轮的同一分裂纤维。此处比较的是差减去 \(k_{a,b}P_1\) 后的零类，无须给相对特征标另定正负号。

令 \(C=C_{1,1}\)，\(J=J_{1,1}\)，取三个循环坐标
\[
(r_A,s_A)=(r,s),\qquad (r_B,s_B)=(z,1/r),\qquad
(r_C,s_C)=(1/s,1/z).
\]
分别记商曲线点为 \(P_i\)，记 \(D_i=[P_i-\infty]\)。因为平方指数的倒数变换给 \([f_2(1/x)]=[f_2(x)]\)，三个标签按 (1) 为
\[
                    \nu_s-\nu_r,\quad \nu_r-\nu_z,\quad \nu_z-\nu_s .
\]
倒数变换只用 \(1-\zeta^i/x=(-\zeta^i/x)(1-\zeta^{-i}x)\) 及两组指数和 \(\sum i^2,\sum i^3\) 被 \(p\) 整除。因此
\[
 \boxed{T=D_A+D_B+D_C\in\lambda^4 J(K).}                              \tag{2}
\]
这是一条关于同一原点的关系，两种情形通用。单独使用不同商曲线时，标签不能任意组合。固定原有序对最多只需 \((\nu_r,\nu_s)\) 的 \(p^2\) 种组合。

**非平凡性。** 用 \(y=1-2t\) 得 \(C:y^2=1-4w^p\)。在无穷远，\(w,y\) 的极点阶为 \(2,p\)。对非尖点，三个 \(P_i\) 都有限。若 \(T=0\)，就有极点阶恰为 3 的函数，其极点只在 \(\infty\)。但 \(L(3\infty)=\langle1,w\rangle\)，因为此仿射光滑曲线的正则函数为 \(A(w)+yB(w)\)，两类极点阶奇偶不同。这给 \(T\ne0\)，不需要三个 \(P_i\) 互异。对有理非尖点，三个 \(w_i=BC_0/A^2,C_0A/B^2,AB/C_0^2\) 实际两两不同。例如前两项相等推出 \(A=B\)，进而 \(C_0^p=-2A^p\)，不可能于有理数中成立（在 2 处的赋值）。故 \(P_A+P_B+P_C\) 还给出一个次数 3 的约化除子，保留 \(\prod_i w_i=1\) 的原方程。

对本商曲线，\(J(K)_{\mathrm{tors}}=J[\lambda^3]\)。所用补充输入是 Tzermias 定理 1 的素于 \(p\) 扭点部分，例外只为 \(p=7\) 且 \(s=2,4\) 的商曲线，\(C_{1,1}\) 对应 \(s=1\)。若 (2) 的 \(T\) 是扭点，任何 \(\lambda^4\) 原像也是扭点，故 \(T=0\)，矛盾。所以假想费马点给 \(J(\mathbb Q)\) 中一个具有上述指定除子形状的无限阶点。单有群中无限阶元素不能满足这项条件。[Tzermias，定理 1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/325B25DC9ED904CD9569381B2EFF0C84/S0010437X00000415a.pdf/div-class-title-explicit-rational-functions-on-fermat-curves-and-a-theorem-of-greenberg-div.pdf)

## 2. 第二情形的联合迹可继续下降

设 \(p\mid C_0\)，\(h=v_p(C_0)\ge3\)，后者取自原三组整数商和经典素因子同余。则 \(P_A,P_B,P_C\) 在 \(p\) 处分别靠近 \(t=1,t=0,\infty\)。在有限尖点的光滑 \(\mathbb Z_p\) 图上有 \(v_p(w)\ge h\)，\(y\) 与该尖点的 \(\pm1\) 相差 \(p^h\) 的倍数。无穷远图取
\[
 W=1/w,\qquad Y=y/w^{g+1},\qquad Y^2=W^{p+1}-4W,\qquad g=(p-1)/2.
\]
在 \(P_C\) 有 \(v_p(W)=2h,\ v_p(Y)=h\)，因为 \(v_p(y)=-ph\)。此图在 \(W=Y=0\) 光滑，导数 \(4\) 为 \(p\) 单位。三条尖点处的 Abel–Jacobi 映射由 Néron 映射性质在这些光滑图上延伸。三条相减的尖点类为 \(-P_1,P_1,0\)，相加抵消。因此联合迹属于 Néron 模型模 \(p^h\) 的约化核。形式群对数在 \(\mathbb Z_p\) 上把第 \(i\) 级主邻域同构到 \(p^i\operatorname{Lie}\mathcal J\)（\(i\ge1,\ p\) 为奇素数）。可用积分不变微分证明。次数 \(d\) 项的分母至多有 \(v_p(d)\) 位，对 \(i\ge1,d\ge2\)，\(di-v_p(d)>i\)，故对数是恒等线性项加收缩误差，在各级逐位可逆。于是将第 \(h\) 级对数除以 \(p^{h-1}\) 仍在一级对数域。故
\[
                    T\in p^{h-1}J(\mathbb Q_p)
                      \subset\lambda^{2e}J(K_\lambda).              \tag{3}
\]
这只用各尖点的光滑局部图和 Néron 模型，不假设 \(J\) 在 \(p\) 上好约化。[第二情形的整数深度](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

**从局部深度提升到全局。** 令 \(D_0\in J(\mathbb Q)\) 且 \(D_0\in\lambda^mJ(K)\)，\(1\le m\le e-1\)。在 \(p\) 进 Mordell–Weil 模中取 \(\varpi^m R=D_0\)，其中 \(\varpi\) 为第三轮的纯权重一一致化元。取 \(\Delta\) 幂等元后，\(R\) 可选为权重 \(-m\)。于是 \(\delta_\varpi(R)\) 用 \(J[\lambda]\simeq\mu_p\) 表示时是权重 \(-m\) 的 Kummer 类，且在 \(p\) 外不分歧，因为 \(J\) 有好约化。唯一的 \(p\) 上素的赋值是平凡权重，故该类在那里也有被 \(p\) 整除的赋值。其为零恰好给这种已选全局原像再除一次的可除性。使用完备化不改变 \(J(K)/\lambda^mJ(K)\)。

若 \(D_0\) 在 \(p\) 处可再多除一层，则先在当地取一个属于 \(\varpi J(K_\lambda)^\wedge\) 的 \(\varpi^m\) 原像，再投影到权重 \(-m\)。局部群有开形式群，取 \(p\) 进完备化只丢弃素于 \(p\) 的有限部分，不增加 \(p\) 主扭点。因此这个原像与全局 \(R\) 的差在 \(J[\lambda^m](K_\lambda)\)。后者的分次权重包含于 \(0,-1,\ldots,1-m\)，因 \(\varpi^{i-1}\) 把第 \(i\) 级商送到有理的 \(J[\lambda]\)，且 \(\varpi\) 本身有权重一。在 \(m\le e-1\) 时这些权重都异于 \(-m\)，故差为零。于是该 Kummer 类在 \(p\) 处也开根，落到处处不分歧的空间，按 Kummer–Artin 扭曲只由类群权重 \(1+m\) 检测。

应用于 (2)–(3)，每一步 \(4\le m\le e-1\) 都可在 \(A_K^{(m+1)}=0\) 时提升到 \(m+1\)。下面是无需计算类群全体的两种输入。

- \(m\) 为偶数时，若 \(p\nmid\operatorname{num}(B_{p-m-1})\)，则 \(A_K^{(m+1)}=0\) 由 Herbrand 给出。使用 (3) 的局部深度后，处处不分歧的该 Kummer 类为零。
- \(m\) 为奇数且 \(m<e-1\) 时，若 \(p\nmid\operatorname{num}(B_{m+1})\)，则 \(A_K^{(-m)}=0\)。此时 \(-m\) 是异于 \(1\) 的奇权重，伪单位的奇单位核也为零，故无需 (3) 已可消去该类。

特别地，\(p\ge11\) 且 \(p\nmid\operatorname{num}(B_{p-5})\) 给 \(m=4\) 的提升，\(B_6=1/42\) 再给 \(m=5\) 的提升。这证明本稿的第六层结论。整个推导不需要 \(B_{p-3}\) 正则。这一优点来自三项共同相减后的尖点抵消，单个第四层扭点平移在 \(B_{p-3}\) 不规则时不能靠 \(p\) 上的局部值决定。更远的连续区间逐项依上面的 Bernoulli 条件，尚无任意 \(p\) 的增长窗口。

**达到一个完整 \(p\) 幂的分支。** 若 \(p\ge11\) 且不规则指标集合包含于 \(\{p-3\}\)，则上述偶数步全部通过。奇数步 \(m<p-2\) 中，只有 \(m=p-4\) 可能触发 \(B_{p-3}\)。在这一步改用 (3) 与 \(A_K^{(m+1)}=A_K^{(p-3)}=0\)，即 Kurihara 推论 3.8。最后 \(m=e-1\) 虽遇到根单位权重 \(1\)，仍可由 (3) 和 \(A_K^{(0)}=0\) 提升。权重零类群的消失来自全共轭理想积是有理范数的延拓而 \(e\) 素于 \(p\)。因此 \(T\in\lambda^eJ(K)=pJ(K)\)。若 \(pR=T\)，取 \(T-\operatorname{Tr}_{K/\mathbb Q}R\) 即得一个真正的 \(J(\mathbb Q)\) 中的 \(p\) 次原像。比如项目已复核 \(p=16843\) 的不规则集合恰为 \(\{16840\}\)，这说明该分支也覆盖实在的不规则指数。这一个除后的点尚未识别为原费马点的联合迹，不能把同一提升循环使用。[Kurihara 推论 3.8](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf) · [16843 的不规则谱核验](THIRD_COVER_SYMMETRY_AND_QUADRATIC_ROOT.md#8-不规则边界中的真实三阶单位16843-的辅助检测)

**两情形通用的第五层所在空间。** 即使不使用 (3)，对 (2) 或单个 \(D-k_{a,b}P_1\)，其第四层原像的下一个 Kummer 类仍在权重 \(-4\)。对 \(p\ge11\)，Kurihara 命题 3.7 与 \(K_8(\mathbb Z)=0\) 给 \(A_K^{(-4)}=0\)，因此该类在一条单位线上。取 \(\epsilon_{-4}\) 为这条全局单位线的任一生成元，所有商曲线的这一步都可在同一个 \(K(\epsilon_{-4}^{1/p})\) 中完成。这里的结论是对实际 Kummer 类的权重归约，尚未证明其系数在 \(K\) 中为零。[Kurihara 命题 3.7](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf) · [Kupers 的 \(K_8(\mathbb Z)\) 计算](https://arxiv.org/abs/1910.11598)

## 3. 第四层覆盖的有理模型及有限筛

对任一 \(J_{a,b}\)，下文暂写 \(J\)。\(\lambda\) 虽只在 \(K\) 上定义，其各级核因 \(\sigma_d(\lambda)/\lambda\) 为圆分单位而在 \(\mathbb Q\) 上定义。令
\[
       A_4=J/J[\lambda^{e-4}],\qquad
       q:J\to A_4,\qquad \psi:A_4\to J,\qquad \psi q=[p].
\]
这是有理同源，\(\deg\psi=p^4\)。在 \(K\) 上可把 \(A_4\) 用 \(\lambda^{e-4}\) 识别回 \(J\)，此时 \(\psi\) 等于 \(\lambda^4\) 乘单位。若 \(D_0\in J(\mathbb Q)\) 有 \(R\in A_4(K)\) 使 \(\psi R=D_0\)，则
\[
                 \psi\left(q(D_0)-\sum_{\sigma\in\Delta}\sigma R\right)
                             =pD_0-(p-1)D_0=D_0 .                     \tag{4}
\]
因此第四层同余的原像可取有理点。其唯一性也可核对。在上述 \(K\)-识别下，\(\ker\psi(K)=J[\lambda^3](K)\)，因为 \(J[\lambda^4](K)=J[\lambda^3](K)\)。\(\Delta\) 在 \(A_4\) 的分次上相比 \(J\) 扭 \(\omega^{-(e-4)}=\omega^4\)，所以该三层权重为 \(4,3,2\)，均非零模 \(e\)。因此 \(\ker\psi(\mathbb Q)=0\)。

对 \(k\in\mathbb F_p\) 定义 \(Y_k\) 为 \(\psi\) 沿 \(P\mapsto [P-\infty]-kP_1\) 的拉回。由第三轮和 (4)，这些第四层曲线的有理点不重不漏地投到 \(C_{a,b}(\mathbb Q)\)。这里用到反向恢复：对任意有理非尖点 \(t,w\)，从 \(w^p=t^a(1-t)^b\) 查各有理素处的赋值，\(t,1-t\) 的非零赋值或只有一项为正，或两项是同一个负数。分别用 \(a,b,a+b\) 模 \(p\) 可逆，二者均为有理 \(p\) 次幂。因此 \(t=r^p,\ 1-t=s^p\) 的有理原点唯一。\(Y_k\) 几何连通、无分歧，亏格为 \(1+p^4(p-3)/2\)，由已识别的同源拉回及 Riemann–Hurwitz 公式得到。在三个尖点的标签依次是 \(0,1,-a/b\)，末式来自 \(\operatorname{div}(w)\)。所以只有这三个扭曲拥有有理尖点。其余扭曲是否全无有理点仍待证。

**保留有限挠的筛。** 取有理素 \(\ell\ne p\) 及 \(v\mid\ell\) 于 \(K\)，若 \([\mathcal E]\) 在 \(K_v^\times/K_v^{\times p}\) 中非零，则 \(\delta_{\lambda^3}(P_1)_v\ne0\)。原因是其 \(\lambda^3\) 原像 \(P_4\) 的 Galois 变化在 \(J[\lambda]\) 上正由 \(L/K\) 读出，而 \(J[\lambda^3]\) 是恒定模，故这条类的包含映射单射。若原费马点在 \(\ell\) 约化到某个尖点，一次好约化让 \(D\) 和该尖点类之差落入形式群，乘 \(p\) 在该形式群上可逆。于是 \(k\) 必等于这个尖点的标签，否则 \((k-k_{\rm cusp})P_1\) 在 \(v\) 上会被 \(\lambda^4\) 整除，和上式矛盾。

因此对于任一假想原整数三元组，在使 \(\mathcal E\) 不分裂的有理素数中，素于 \(p\) 且整除 \(ABC_0\) 的素数至多出现在**同一坐标**中。非尖点标签的扭曲要求这些原支撑全部在 \(L/K\) 分裂。该必要条件利用了有限扭点类和同一个全局标签，可以与整数商的真实支撑联用。它与 \(q_p(\ell)\) 是不同的读值。例如在 \(\ell\equiv1\bmod p\) 的素数上，\(q_p(\ell)\) 判读的是 \(K(\zeta_{p^2})\)，而 \(L/K\) 的根式权重为 \(-2\)，与 \([\zeta_p]\) 的权重 \(1\) 不同。两扩张线性相离，所以 Chebotarev 允许其中一个分裂而另一个不分裂。这个存在性未指定原坐标的素支撑。

对上一轮的 \(\ell_p\) 有相反的结论。若 \(d=\operatorname{ord}_p(\ell_p)>4\)，第三轮式 (13) 说明任何 \(D\in J(\mathbb Q_{\ell_p})\) 及其所有 \(D-kP_1\) 都在 \(K_v\) 上有第四层原像。因 \([K_v:\mathbb Q_{\ell_p}]\mid e\)，使用次数与 \(p\) 的 Bézout 等式可像 (4) 一样降回 \(\mathbb Q_{\ell_p}\)。在 \(\ker\psi\) 的四个分次上，算术 Frobenius 作用为 \(\ell_p^4,\ell_p^3,\ell_p^2,\ell_p\)，沿用 (4) 的同源扭曲和第三轮的分次计算。在 \(d>4\) 时无不动向量，故上述局部原像处处唯一。这里 \(d\ge\log(p+1)/\log\ell_p\) 且 \(\ell_p<(\log p)^2\)，所以对充分大的 \(p\)，第四层有理模型在同一 \(\ell_p\) 上不会缩小第二轮压下的参数集合。若改变检测素数，可以用上一段的有限挠筛，但还须证明它在实际候选上生效。[第二轮的候选集合](FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md#4-在最小非零底数读取同一组三个整数)

## 4. 第五层必须使用非尖点支撑

第三轮仅排除了从三族线性因子的乘积继续取新不变类。这里允许**任何**仅以费马尖点为零点和极点的函数，包括三个坐标的混合函数。

在 \(\overline K\) 上记费马曲线的尖点集合为 \(\Sigma\)，令 \(D_\Sigma^0\) 为次数零尖点除子格，\(P_\Sigma\) 为其中的主除子格。各尖点切线的交除子为 \(p\) 倍单点，所以 \(pD_\Sigma^0\subset P_\Sigma\)。一个尖点支撑函数若在几何上定义无分歧 Kummer 类，则其除子在 \(pD_\Sigma^0\)，且
\[
   [f]\longmapsto[\operatorname{div}(f)/p]\quad\hbox{把这些类等变识别为 }
                     D_\Sigma^0/P_\Sigma .                             \tag{5}
\]
因为除数为 \(p\) 的主除子在代数闭常数域上恰对应 \(p\) 次方。反向任一尖点除子乘 \(p\) 都为主，故 (5) 满射。

令 \(\tau=(\zeta^b r,\zeta^{-a}s)\)。它在每组 \(p\) 个尖点上循环传递，三个位移 \(b,-a,-a-b\) 全非零。写 \(\mathcal R=\mathbb F_p[u]/(u^p)\)，其中 \(u=\tau-1\)，则
\[
            M=D_\Sigma^0/pD_\Sigma^0\ \simeq\
                       \ker(\mathcal R^3\to\mathbb F_p)
                       \simeq\mathcal R^2\oplus u\mathcal R .
\]
Rohrlich 的完整尖点关系给 \(P_\Sigma/pD_\Sigma^0\) 的六个生成元。三条是整个尖点组的和，另两条是组间的一次权重，最后一条是共同二次权重。这里仅用它们在每组的系数都是下标的至多二次多项式。改用 \(\tau\) 的轮转下标是仿射变换，仍保留该性质。这样的向量位于 \(u^{p-3}\mathcal R^3\)：在 \(x=1\) 展开 \(\sum_i h(i)x^i\) 时，小于 \(p-3\) 阶的系数都是总次数小于 \(p-1\) 的多项式在 \(\mathbb F_p\) 上的和。故
\[
                   P_\Sigma/pD_\Sigma^0\subset uM
                   \quad (p\ge7).
\]
因为 \(u^{p-3}\mathcal R^3\subset u^2\mathcal R^3\)，且 \(u\mathcal R^3\subset M\)。所以 \(D_\Sigma^0/P_\Sigma\) 的 \(\tau\) 余不变量与 \(M/uM\) 相同，维数为 3。有限向量空间上 \(\tau-1\) 的核、余核同维，故其不变量也是 3 维。[Rohrlich 的完整关系，Banerjee–Merel 定理 29](https://arxiv.org/pdf/2210.04439#page=18) · [Vélu 的独立尖点群证明](https://www.numdam.org/item/SDPP_1978-1979__20_2_A5_0/)

第三轮的 \(W_1,W_2,W_3\) 是三个独立的此类不变量（在几何常数域 \([\mathcal E]=0\)），所以它们已经张成 (5) 的全部不变部分。另一方面，第五层在 \(C_{a,b}\) 上的几何 Kummer 字符空间是 \(J[\lambda^5]\)，因为 \(5\le p-1\)。限制到 \(\mathcal F\) 时只失去由 \(t\) 张成的第一层，留下四维。故第五层独立的新坐标**没有仅在尖点支撑的代表**。这个结论已经在代数闭包上成立，常数扩张或把三组旧函数的根重新组合均不能改变它。

**第五层函数的有限构造。** 第三轮已证 \(J[\lambda^5]\) 在 \(L\) 上有理。对主商曲线 \(C:y^2=1-4w^p\) 可取 \(Q_5\in J[\lambda^5](L)\) 使 \(\lambda^4Q_5=P_1\)。在 \(C\) 上用有理 \(\infty\) 代表该线丛，由 Riemann–Roch 取 \(E\ge0\) 且 \(\deg E\le g\)，使 \(Q_5=[E-(\deg E)\infty]\)。因 \(pQ_5=0\)，可求
\[
 \operatorname{div}(G_5)=pE-p(\deg E)\infty,\qquad
                          G_5\in L(C)^\times .                         \tag{6}
\]
具体求解时，用有限的 Mumford 除子图和 \((1-\alpha)^4 Q_5=P_1\) 确定 \(E\)，其中 \(\alpha(w,y)=(\zeta w,y)\)。再在 \(L(p\deg E\,\infty)\) 中用极点阶 \(2i,p+2j\) 的 \(w^i,yw^j\) 作基，线性施加沿 \(E\) 的 \(p\) 倍重数。结果的一维函数线按无穷远首项归一。因 \(Q_5\notin J[\lambda^4]\)，该字符拉回后就是一个独立坐标，且必含非尖点支撑。对 \(D-kP_1\) 取值应在整个除子上算 \(G_5\)，含 \(kP_1\) 的尖点修正。与零、极点相交时须移动除子或用正规首项。此处已给有限的构造法及极点阶上界 \(pg\)，尚未计算其在任意原有理点上的单位系数，也未得到一条全局消失的第五层等式。

## 5. 一条联合 Coleman 方程及尖点零点界

现在取良约化素 \(\ell\ne p\)，用主商曲线 \(C_{1,1}:y^2=1-4w^p\) 的微分基
\(\omega_j=w^{j-1}dw/y\)，\(1\le j\le g=(p-1)/2\)。若找到了一个非零的
\(\omega=\sum_{j=1}^{g}a_j\omega_j\) 消去 \(\log_\ell J(\mathbb Q)\)，则所有全局有理费马点满足
\[
    \Phi_\omega(P)=\sum_{i=A,B,C}\int_\infty^{P_i}\omega
                      =\big\langle\omega,\log_\ell T(P)\big\rangle=0.       \tag{7}
\]
这里的积分是良约化处的 Abel–Jacobi Coleman 积分。线性秩小于 \(g\) 是获得非零 \(\omega\) 的充分条件。实际系数需已认证的 Mordell–Weil 对数张成空间。本稿未对任意 \(p\) 认证这个输入。由于 \(T\) 对三元坐标的循环置换不变，积分也定义在 \(\mathcal F/A_3\) 上。这个商的亏格为 \((p-1)(p-2)/6\)。三循环恰固定两个点 \((1:\xi:\xi^2),(1:\xi^2:\xi)\)，其中 \(\xi\) 是本原三次根且 \(p\ne3\)，由 Riemann–Hurwitz 得到这个数。若在该商上筛到有理点，仍须恢复其在 \(\mathcal F\) 上的有理原像。

**全部尖点的统一界。** 在尖点 \((r,s)=(0,s_0)\)（\(s_0^p=1\)）取局部参数 \(r\)，\(s=s_0(1-r^p)^{1/p}\)。该式在 \(\ell\ne p\) 的尖点剩余圆盘内有整系数展开。逐一拉回微分可算得
\[
\begin{split}
\phi_A^*\omega_j &=r^{j-1}s^{j-p}\,dr,\\
\phi_B^*\omega_j &=(-1)^{j-1} r^{p-2j-1}s^{j-p}\,dr,\\
\phi_C^*\omega_j &=(-1)^{j-1} r^{j-1}s^{-2j}\,dr.
\end{split}                                                          \tag{8}
\]
首式用 \(dw/dr=(s^p-r^p)/s^{p-1}\)。后两式改用 \((z,1/r)\)、\((1/s,1/z)\)，依次有 \(dz/dr=r^{-2}s^{-(p-1)}\)、\(d(1/s)/dr=r^{p-1}s^{-(p+1)}\)。三条拉回各保留自己的有向参数。

将 \(\omega\) 乘标量使全部 \(a_j\in\mathbb Z_\ell\)，其中至少一个是单位。在 (8) 的和中，截取 \(r^m dr\) 的偶 \(m\) 且 \(0\le m\le p-3\) 的系数。这些恰为 \(m=p-2j-1\)。第 \(j\) 行的对角系数为 \((-1)^{j-1}s_0^j\)，此外至多有来自 \(i=p-2j\) 的一项，前提是 \(1\le i\le g\)。所有更高项都多出 \(r^p\)，不进入此截断。以整数下标看，映射 \(j\mapsto p-2j\) 在所用范围内无循环。任一长度 \(d\) 的循环会给 \(j-p/3=(-2)^d(j-p/3)\)，要求 \(j=p/3\)。所以按链排序后矩阵三角且对角为单位。对任何 \(\ell\ne p\)，即使选择的 \(\omega\) 令几项相消，仍有 \(m\le p-3\) 的某个系数为单位。

因此 \(\Phi_\omega\) 非恒零，并在这些尖点的消失阶不超过 \(p-2\)。每个 \(\mathbb F_\ell\) 有理尖点在 \(\mathbb Q_\ell\) 上有其唯一对应的尖点提升，因 p 次单位根在 \(\ell\ne p\) 可分。尖点本身 \(T=0\)，所以积分常数为零。置 \(r=\ell u\)，若微分系数为 \(b_{n-1}\)，则积分系数为 \(b_{n-1}\ell^n/n\)。上述单位项的赋值不超过 \(p-2\)，故 Strassmann 给每个此类尖点圆盘上的零点上界
\[
             \max\{n\ge1:n-v_\ell(n)\le p-2\}
                       \ \le\ p-2+\lfloor\log_\ell(2p)\rfloor .       \tag{9}
\]
对 \(\ell>p\) 上界可取 \(p-2\)。另两组三个坐标的轮转换位使同样的界成立。式 (9) 只覆盖尖点圆盘。

**可以完全排空的局部分支。** 若 \(\ell\ge3\) 且
\[
 a_1(s_0+s_0^{-2})+(-1)^{g-1}a_gs_0^g
                         \not\equiv0\bmod\ell,                        \tag{10}
\]
则该圆盘的唯一零点是尖点。因为 \(\ell u\) 的一次系数有赋值 1，所有 \(n\ge2\) 的积分系数赋值至少 \(n-v_\ell(n)>1\)，分出 \(u\) 后剩余单位。若在某颗 \(\ell\) 上能逐盘排除通过整数条件及有限扭点筛的所有非尖点约化，并在剩余尖点验证 (10)，即可由这一方程排除该指数或指定分支。仅知道非零消去微分的存在不能保证 (10) 或非尖点圆盘的排除。式 (7) 是三个单张 Coleman 积分的线性和。它的价值在于同一原点的显式合成和 (8)–(10)，而没有制造额外的 Mordell–Weil 线性消去式。

## 6. 非阿贝尔路径和复乘维数估计的实际范围

### 6.1 有限挠与局部化像

\(\psi\) 在 \(V_\ell J=T_\ell J\otimes\mathbb Q_\ell\) 上给同构，且
\(\psi A_4(\mathbb Q)\supset pJ(\mathbb Q)\)。因此第四层同源像在张成 \(\log_\ell J(\mathbb Q)\) 时有与整个群相同的 \(\mathbb Q_\ell\) 线性空间，所有已知扭点平移都被对数消去。这证明第四层条件不增加**有理化首层**的线性消去式。要保留第 3 节的有限筛，须另行保存 \(\ker\psi\)-torsor 或同源的有限 Selmer 条件。

在高阶，\(Y_k\to C_{a,b}\) 对几何 \(\mathbb Q_\ell\)-幺幂基本群给满射，因为乙太群像是有限指数子群，而代数幺幂群连通。固定底曲线上一个 Coleman 函数，单作拉回只得到其在投影点的值。覆盖本身也有新的几何数据。对非平凡几何甲板字符 \(\chi\)，相应的 \(H^0(Y_k,\Omega^1)\) 分量维数为 \(g-1\)：有限乙太盖把该分量识别为 \(H^0(C,\Omega^1\otimes\mathcal L_\chi)\)，其中 \(\mathcal L_\chi\) 是非平凡次数零束，由 Riemann–Roch 和 \(H^0(\mathcal L_\chi^{-1})=0\) 得结果。用这些新分量的算术局部化像可能加强筛，但要另算全局 Selmer 数据。[Ellenberg–Hast，引理 4.2](https://arxiv.org/pdf/1706.00525)

所有 \(p-2\) 个非退化循环商的 Jacobian 在同源意义下给费马曲线的整个 \(H_1=V\)。也可从 \(\mu_p^2\) 的字符分解看出：不同商取不同的非平凡字符直线，剔除三条有固定点的退化方向，维数之和为 \(2g_{\mathcal F}\)。但在幺幂第二层，射影曲线的分次为 \(\bigwedge^2 V/\langle\Omega\rangle\)，其中 \(\Omega\) 是曲面群的极化关系。写 \(V=\bigoplus_i V_i\)，则
\[
                       \bigoplus_{i<j}V_i\otimes V_j                \tag{11}
\]
在所有单个商曲线的第二层路径中都投影为零。极化关系只在各 \(\bigwedge^2 V_i\) 内，因为 \(\mu_p^2\)-不变的配对只配对相反字符，后者必在同一条直线。因此 (11) 是一个实际被遗漏的子空间，维数为 \(\binom{p-2}{2}(p-1)^2\)。这是联合使用全部商曲线仍保留的几何差额。它不是关于该空间中算术 Selmer 像大小的断言，也不表示任意混合路径条件都是独立的。[Gross–Rohrlich 的有理同源分解，亦见 Tzermias 第 2 节](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0010437X9700016X)

### 6.2 外部定理核对

- **Coates–Kim** 对固定 \(X/\mathbb Q\) 要求属至少 2、有有理基点，几何 Jacobian 同源于 CM 因子的乘积。在原作者稿中，辅助奇素数 \(\ell\) 取良约化且在 CM 域的合成域完全分裂。对费马曲线及本稿商曲线可取分裂素数，例如 \(\ell\equiv1\bmod p\)。对 \(W=U/[U^2,U^2]\)，定理 0.1 给 \(\sum_{i\le n}\dim H^2(G_{\mathcal T},\operatorname{gr}_i W)\le B(X,\mathcal T)n^{2g-1}\)，推论 0.2 对充分大的 \(n\) 给维数不等式。这里未得到随费马指数 \(p\) 的有效 \(n\)，也未确定局部化像的定义理想或所有额外零点。原作者稿的分裂素数条件不能直接用 \(\ell_p<p\) 代替。[Coates–Kim，定理 0.1 与推论 0.2](https://arxiv.org/pdf/0810.3354)
- **第四层扭曲不自动继承 CM。** 援用 Noulas 预印本定理 1 时，可以进一步排除 \(Y_k\) 的几何 Jacobian 为 CM。第三轮 \(X_2\to\mathcal F\) 正是开 \(f_1(r)\) 的 Heisenberg 覆盖，故 \(Y_k\) 几何上支配这个曲线。几何识别也可用 \(\mathbb P^1\setminus\{0,1,\infty\}\) 的双生成元基本群。其最大指数 \(p\)、二步幂零商是阶 \(p^3\) 的 Heisenberg 群，项目的该覆盖和 Noulas 的层级 \(p\) 覆盖都实现这一商。Jacobian 的拉回在同源范畴给出非 CM 因子。这里明确使用 2026 年预印本的该项定理，不把它用于第 1–5 节的全局算术结论。[Heisenberg 根式](EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md) · [Noulas，定理 1](https://arxiv.org/pdf/2606.07315)
- **Ellenberg–Hast** 的定理 1.3 允许曲线支配一个 CM Jacobian 的曲线。\(Y_k\) 已在 \(\mathbb Q\) 上支配 \(C_{a,b}\)，故满足这一几何输入。证明对有点的扭曲可以取一个有理基点，空扭曲无须计算。它得到相对 Selmer 方法的有限性，没有给出每个 \(k\) 的点集，也没有给非尖点一个可直接复核的分离方程。[Ellenberg–Hast，定理 1.3、2.1](https://arxiv.org/pdf/1706.00525)
- **Betts** 的有效结论把 Coleman 函数的权重及零点上界归到全局、局部 Bloch–Kato 维数对应的 Hilbert 级数不等式。定理 A、B 以实际验证该不等式为前提。现有复乘维数存在性没有自动给本项目亟需的统一有效层级、局部化像计算或精确尖点计数。不在本稿中假定 Bloch–Kato、BSD 或 Sha 有限。[Betts，定理 A、B](https://arxiv.org/pdf/2106.01218)

## 7. 当前可核对的接口与未闭合部分

第一情形有无平移的全局联合迹 (2) 和第 3 节的有限同源筛。它们仍缺在实际原整数支撑上生效的辅助素数或全局函数系数。尤其对充分大的 \(p\)，不能把同一 \(\ell_p\) 上第四层自动可解再算作独立筛行。第二情形在 (3) 的精度下可以逐个权重推进，首个偶障碍为 \(B_{p-5}\)，而不再取决于 \(B_{p-3}\)。第 2 节的指定谱分支给出 \(J(\mathbb Q)\) 内的完整 \(p\) 可除性。尚未从这种可除性得到更小的原整数后继，也未排除有正秩时的次数 3 除子。

第五层函数的代数求法在 (6)。要让它成为实际算术筛，还需控制其非尖点支撑带来的分母及真实单位系数。另一条可执行的缩小任务是对指定 \(p,\ell\) 认证一个 \(\omega\) 并检验 (10)，同时用同一个原点的有限扭点标签和第二轮的必要条件排非尖点圆盘。当前没有随 \(p\) 统一认证这些输入。上述推导未调用已有完整 FLT 证明。

## 附录　两个有限复核

**显式 Coleman 实例。** 取 \(p=11,\ell=23\)。Gross–Rohrlich 第 219 页表中 \((1,1,9)\) 的 Jacobian 有理秩为零，因此 (7) 可直接取 \(\omega=\omega_5=w^4dw/y\)。模 23 的非零 11 次幂只有 \(1,-1\)，任两者之和都不是 1。故原费马曲线模 23 的点都在三个尖点组，\(\mu_{11}\) 的全部尖点都有 \(\mathbb Q_{23}\) 提升。式 (10) 在第一组等于 \(s_0^5\ne0\)，另两组由循环置换。同一个非零函数在每个允许圆盘的唯一零点都是尖点，故该固定指数的两种情形都可由此排除。此处使用已发表的秩值作为输入，只用于给 (7)–(10) 一个常数和全部圆盘都得到认证的实例。[Gross–Rohrlich，第 219 页秩表](https://doi.org/10.1007/BF01403161)

**第四标签与费马商的不同读值。** 取 \(p=7,\ell=197\equiv1\bmod49\)，\(\zeta\mapsto104\)。直接算 \(\mathcal E\mapsto134\)，且 \(134^{28}\equiv164\not\equiv1\bmod197\)。这个素数 \(q_7(197)=0\)，但第 3 节的第四标签在当地可被区分。该有限证书不把这一素数指定为任何假想费马点的支撑。

~~~python
p, ell = 11, 23
hpowers = {pow(x, p, ell) for x in range(1, ell)}
assert hpowers == {1, ell - 1}
assert all((1 - x) % ell not in hpowers for x in hpowers)
roots = [x for x in range(1, ell) if pow(x, p, ell) == 1]
assert len(roots) == p and all(pow(x, 5, ell) != 0 for x in roots)

p, ell, zeta = 7, 197, 104
assert pow(zeta, p, ell) == 1 and zeta != 1
unit = 1
for i in range(1, p):
    unit = unit * pow(1 - pow(zeta, i, ell), i * i, ell) % ell
assert unit == 134 and pow(unit, 28, ell) == 164
assert pow(ell, p - 1, p * p) == 1
~~~
