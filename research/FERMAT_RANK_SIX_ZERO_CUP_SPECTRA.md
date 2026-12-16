# 普通类秩六时零杯积谱的分类与实圆分塔

令 \(K_n=\mathbf Q(\zeta_{p^{n+1}})\)，\(A_n=\mathrm{Cl}(K_n)\{p\}\)，\(r_j=\dim_{\mathbf F_p}(A_0/p)^{(\omega^j)}\)，\(h=\sum_jr_j\)。对模 \(p-1\) 的奇数 \(d\)，记 \(a_d=r_{1-d},\ b_d=r_d\)。以下考察 \(p\ge37,\ h=6\)，底层圆分 \(p\)-单位杯积在每个奇权的实际像 \(P_d\) 都为零的分支。有限阶子域的数值界另取 \(p>2^{31}\)。

## 1. 四种底层谱

**命题。** 略去零分量，全部可能的维数分布如下。若 \(p\equiv1\bmod3\) 且费马第二情形有本原反例，则只余 A、D，且两者均有 \(d\equiv1\bmod3\)。

| 类型 | 实权维数 | 奇权维数 | \(p\equiv1\bmod3\) 时容许的 \((n_0,n_1,n_2)\) |
|---|---|---|---|
| A | \(a_d=2\) | \(b_d=3,\ b_{-d}=1\) | \((2,3,1)\) |
| B | \(a_d=a_t=1,\ d\ne t\) | \(b_d=b_t=2\) | 无 |
| C | \(a_d=3\) | \(b_d=3\) | 无 |
| D | \(a_d=2,\ a_{-d}=1\) | \(b_d=2,\ b_{-d}=1\) | \((2,2,2)\) |

反射给 \(b_d=a_d+\epsilon_d\)，其中 \(\epsilon_d\in\{0,1\}\)。若 \(b_d=1,\ a_{-d}=0\)，一维奇目标整循环，相邻实塔由控制及 Nakayama 为零，逐权杯积生成即给 \(P_d\ne0\)。故本文分支满足 \(b_d=1\Rightarrow a_{-d}>0\)。奇的自反权只能是二次权，其底层 \(p\) 类群由二次子域类数界为零。因此支撑内 \(d\ne-d\)。[逐权生成及特殊权](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md) · [反射与二次权界](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

令 \(s=\sum a_d\)，有 \(\sum\epsilon_d=6-2s\)。\(s=0\) 时全部六条单奇线均无相反实权。\(s=1\) 时四条增量中，只有占据的下标及其相反下标可以容纳增量。\(s=2\) 有两条增量。若 \(a_d=2\)，两条增量只能落在 \(d,-d\)，给 A。若 \(a_d=a_t=1\)，当 \(t\ne-d\) 时，两处均须增加，否则出现未覆盖的单奇线；当 \(t=-d\) 时，支持外的任一增量均不被覆盖。两者皆给 B。\(s=3\) 时没有增量。分拆 \(3\) 给 C，分拆 \(2+1\) 中的单线必须与二重线相反，给 D。分拆 \(1+1+1\) 要求三个不同下标组成无不动点的取负对合集，故不可能。

现在取 \(3\mid(p-1)\) 并记 \(n_i=\sum_{j\equiv i\ (3)}r_j\)。三循环商要求 \((n_0,n_1,n_2)\ge(2,2,1)\)，逐坐标比较。在 B 中，单个 \((a_d,b_d)=(1,2)\) 对三项之贡献随 \(d=0,1,2\bmod3\) 分别为 \((2,1,0),(1,2,0),(0,0,3)\)。任取两种并允许重复，均违反所需下界。C 至多占两种剩余类。A 随 \(d=0,1,2\bmod3\) 的三项分别为 \((4,2,0),(2,3,1),(0,1,5)\)；D 分别为 \((3,3,0),(2,2,2),(1,1,4)\)。由此得到表中末列。[三循环商的三条算术下界，第 4 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

## 2. 相反奇权与实权的逐因子检验

写 \(X_j=(\varprojlim_N A_n)^{(\omega^j)}\)，\(f_j\) 为 \(X_j\) 的未扭岩泽特征多项式，忽略单位，\(\iota(\gamma)=\gamma^{-1}\)。在 A、D 中，单线 \(b_{-d}=1\) 给
\[
                 (\operatorname{rad} f_{-d})^2\mid \iota(f_d),
       \qquad |A_n^{(\omega^{1-d})}|\ge p^{n+2}\quad(n\ge0).              \tag{1}
\]
事实上，对于每个非零奇目标，\(P_j=0\) 已迫使 \(f_j\) 的每个不可约因子都至少二重。对于整循环的 \(X_{-d}\)，其扭后每个因子都落在 \(X_{1-d}\) 的支撑内。岩泽伴随与秩一局部单位列再把这些因子反射到 \(X_d\)，得到 (1) 的整除。实权 \(X_{1-d}\) 因有高度一支撑而无限，且其底层秩二。精确控制 \(A_n^{(\omega^{1-d})}=X_{1-d}/(\gamma^{p^n}-1)\) 表明一次相邻等阶即令该模有限，故所有相邻层均严格增长。[重复因子、伴随和有限层控制，第 2、3、5 节](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

对多生成元的奇目标，以下长度估计给出额外的逐权检验。对非零奇权 \(j\)，在同一 \(\Lambda\) 变量中令 \(V=X_j^\#(1)\)，其中 \(\#\) 对 \(\Gamma\) 取逆，\((1)\) 是 Tate 扭。给定其特征多项式的不可约因子 \(g\)，令 \(R=\Lambda_{(g)}\)，并写
\[
        V_{(g)}=\bigoplus_{i=1}^k R/(g^{e_i}),\qquad
        1\le e_1\le\cdots\le e_k .
\]
则有
\[
    e_1+\cdots+e_{k-1}
       \ \le\ \operatorname{length}_R (X_{1-j})_{(g)}
       \ \le\ e_1+\cdots+e_k .                                          \tag{2}
\]
令 \(\mathfrak X_j\) 为容许 \(p\) 处分歧的阿贝尔岩泽模分量。秩一局部单位列局部化后给 \(0\to R\to N\to V_{(g)}\to0\)，其中 \(N=(\mathfrak X_j^\#(1))_{(g)}\)。由伴随对偶，\((X_{1-j})_{(g)}=\operatorname{Ext}^1_R(N,R)\)，其长度等于 \(N_{\rm tors}\) 的长度。该挠子模嵌入 \(V_{(g)}\)，其余核是自由秩一模 \(N/N_{\rm tors}\) 的商，因而循环。这个循环商被 \(g^{e_k}\) 杀死，长度至多 \(e_k\)，得 (2)。此论证同时说明取反变量和 Tate 扭应施于哪一侧。[Wake–Wang-Erickson，命题 2.2.6 的证明](https://arxiv.org/pdf/1510.01661#page=4)

若 \(P_j=0\) 且 \(X_{1+j}\) 有限，则 (2) 的每一个 \(k\) 均至少为二。为证，取 \(M=X_j(1)\) 的任一高度一因子 \(h\)，变量的变换保持主分量的循环性。设 \(M_{(h)}\) 循环。由于 \(X_{1+j}\) 在此处为零，\(\Upsilon_{(h)}\) 为同构。Fukaya–Kato 的导数恒等式在该处传给 \(L=\varpi\Upsilon\)，写 \(\xi=\operatorname{char}M\)，有 \(\xi'(1-L)=0\)。若 \(v_h(\xi)=m\)，循环模为 \(\Lambda_{(h)}/(h^m)\)，特征零的可分性给 \(v_h(\xi')=m-1\)。于是 \(1-L\) 在该模上作用为 \(h\) 的倍数，不能可逆。反之，底层 \(P_j=0\) 使 \(LM\subseteq(p,T)M\)，故 \(L\) 在有限自由 \(\mathbf Z_p\)-格上拓扑幂零。几何级数给 \(1-L\) 的整逆，局部化后仍可逆，矛盾。因此 (2) 的下界在每个因子均为正。[Wake–Wang-Erickson，推论 8.1.2](https://arxiv.org/pdf/1505.05128#page=48) · [Fukaya–Kato，定理 7.2.3](https://www.math.ucla.edu/~sharifi/sharificonj.pdf#page=88)

上述证明还可逐因子使用。以未扭变量记 \(G_j=\prod g\)，乘积只取 \(X_j\) 的整个 \(g\) 主分量为循环模的不同因子。对每个这样的 \(g\)，对应扭后因子处 \(X_{1+j}\) 必非零，否则导数论证仍给矛盾。把 (2) 的上界用于奇权 \(-j\)，它使 \(X_{-j}^\#(1)\) 在同一处非零；同时撤销两侧的 Tate 扭并用重复因子性质，得到 \(G_j^2\mid\iota(f_{-j})\)。这对任意底层生成元数成立。在 D 中它给出 (1) 反方向的部分整除，即 \(G_d^2\mid\iota(f_{-d})\)。若此处 \(X_d\) 的某一因子与对侧不匹配，则该主分量必须有两个初等因子：一个由导数论证排除，超过两个由底层生成元数 \(b_d=2\) 排除。

在 A、C 中 \(a_{-d}=0\)，在 B 的 \(t\ne-d\) 子型中 \(a_{-d}=a_{-t}=0\)，这些零底层实权的塔均为零。故上述论证迫使每个占据的 \(j=d\) 或 \(t\) 满足 \(X_{1-j}\) 在 \(X_j^\#(1)\) 的每个因子上都有支撑，并有
\[
          |A_n^{(\omega^{1-j})}|\ \ge p^{a_j+n}\qquad(n\ge0).
\]
特别，B 的这两条实权各自在每个相邻层严格增长。任一权在任意一层稳定就排除该子型。C 唯一的实权每层的总阶至少为 \(p^{n+3}\)。在 B 的 \(t=-d\) 子型，全部实塔同时有限仍会给奇杯积满像，故两条实权中至少有一个固定的权每层严格增长；(2) 没有把这个结论加强为两权同时增长。[逐权控制及实塔有限时的杯积生成，第 2、4 节](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

## 3. 同阶分支的数值排除

对移一位后的偶特征另有 \(K_2\) 秩界。特别当 \(p\equiv1\bmod4\)，\(g=(p-1)/2\) 两侧的奇权 \(g-1,g+1\) 在全部零杯积谱中必空。[移位特征阶的总容量与显式非零检验](FERMAT_SHIFTED_CHARACTER_ORDERS_FROM_THE_TAME_KERNEL.md)

记 \(c_j=v_p(|A_0^{(\omega^j)}|)\)，\(f=\operatorname{ord}(\omega^d)\)。非零奇权有 \(c_j\ge\max(b_j,2)\)：第一项来自底层维数，第二项由特征多项式的重复因子及 \(T=0\) 专化给出。A 要求 \(c_d+c_{-d}\ge5\)，D 要求 \(c_d+c_{-d}\ge4\)。两条奇权同阶。对于 \(f<p-1\)，该精确阶所有 \(c_j\) 之和严格小于 \(5\varphi(f)/8\)；对于 \(f=p-1\)，直接有 \(\varphi(f)\ge\sqrt{f/2}\)。故 A 要求 \(\varphi(f)\ge10\)，D 要求 \(\varphi(f)\ge8\)。在 \(3\mid(p-1)\) 分支，\(d\equiv1\bmod3\) 使 \(3\mid f\)，奇性使 \(2\mid f\)。因此 A 有 \(f\ge36\)，D 有 \(f\ge24\)。B 的两奇权若同阶则同样要求 \(\varphi(f)\ge8\)。[同阶绝对范数界](FERMAT_CHARACTER_ORDERS_IN_THE_REMAINING_RANK_FIVE_SPECTRA.md)

此外 A、D 均有 \(a_d=2\)，实特征 \(\omega^{1-d}\) 的阶至少为五。C 的对应阶 \(m\) 至少为六。事实上 \(p^3\) 整除对应 \(m\) 次实子域的类数；若 \(m\le5\)，Minkowski 界给每个理想类范数至多 \(p^2\) 的整理想代表，理想计数给 \(h(F)\le p^2(1+2\log p)^4<p^3\)。末式在 \(p=2^{31}\) 成立，此后 \(p/(1+2\log p)^4\) 递增。以上条件排除了列出的有限阶和塔层情形。尚需对可能同时满足整除、增长和阶下界的谱决定杯积或另求下降。[实子域的类数和理想计数](FERMAT_CHARACTER_ORDERS_IN_THE_REMAINING_RANK_FIVE_SPECTRA.md)

以上实权的阶数下界由相对调节子进一步加强。表外 A、D 型的二重实权不能有阶一至六、八、十、十二，C 型的三重实权不能有阶一至十或十二。在 D 型中，两实权 \(1-d,1+d\) 的阶的最小公倍数恰是 \((p-1)/2\)，因为两特征之积为 \(\omega^2\)，而两阶都整除 \((p-1)/2\)。对每个阶 \(m\)，全部实分量长度还须共同满足 \(5\varphi(m)/8\) 的严格上界。[单子群和双子群的类数](FERMAT_REAL_SUBFIELD_REGULATOR_BOUNDS_AND_LOW_ORDER_SPECTRA.md) · [十二次域](FERMAT_TWELFTH_ORDER_REAL_CLASSES_AND_THE_CYCLOTOMIC_UNIT_LATTICE.md) · [任意阶的统一界](FERMAT_REAL_CLASS_NUMBER_BOUND_FOR_EVERY_EXACT_CHARACTER_ORDER.md)

## 4. A 型对三条坐标的二阶相位限制

**命题【本稿推导】。** 设 \(3\mid p-1\)，第二情形反例的类群为 A 型，记 \(H=v_p(c)\)。在三条坐标上统一按循环次序 \((i,j,k)=(a,b,c),(b,c,a),(c,a,b)\) 确定 Heisenberg 覆盖的规范根。则有以下必要条件。

1. 存在同一个 \(\kappa_*\in\mathbf F_p\)，使每个非线性余因子 \(C_i\) 的每颗素因子 \(q\) 在 \(v_p(q-1)\le H\) 时都满足 \(\kappa_q=\kappa_*\)。这里 \(-j/k=\zeta^{d_q}\)、\(\rho(-i/k)=\zeta^{b_q}\) 均取剩余域中的值，且 \(\kappa_q=b_q/d_q^2\)。
2. 对任一线性素 \(q\ne p\)，即 \(q\mid i,\ q\mid j+k\)，在 \(K\) 的一个上方素处有 \(d_q=0\)。若 \(b_q\ne0\)，则 \(q\equiv\pm1\bmod p\) 且 \(v_p(q^{p-1}-1)\ge H+1\)。

取三循环商 \(u+v+w=uv+vw+wu=0\)，其平凡几何特征只进入算术权 \(j\equiv2\bmod3\)。A 型在这些权上共一维。取 \(Z=\sum_\sigma X_\sigma\) 与 \(V=\frac13\sum_\sigma\mathrm{sgn}(\sigma)X_\sigma\)，用 \(\mathbf Z_{(p)}\) 系数，清去 \(3\) 即得整点。输出三循环分别置换两个奇偶三元组，故这两列在平凡几何特征内。它们独立且在 \(P^H\)。若该二维原格的每个 \(p\) 本原组合在有理无挠商均不可除 \(p^H\)，则两项 Smith 指数均至多 \(H-1\)，饱和及有理尖点校准给两个独立的 \(P^1\) 类。在这两个代表上施整数迹 \(1+\rho_{\rm cyc}+\rho_{\rm cyc}^2\)，于无挠格是可逆的模 \(p\) 乘三，故可保留平凡等型和独立性。这两个类经逐层注入与 \(n_2=1\) 冲突。[三循环商的饱和与几何权，第 4 节](FERMAT_SATURATED_SIX_POINTS_IN_THE_FIRST_WILD_PICARD_GROUP.md) · [三循环商的六点独立性](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)

所以存在同一个整组合 \(D\)，其模 \(p\) 系数为 \(\alpha V+\beta Z,\ (\alpha,\beta)\ne(0,0)\)，而 \(D=p^HY\) 在 \(J(\mathbf Q)\) 成立。确切地说，无挠商中的等式可先吸收素于 \(p\) 的挠分量，再以 \(D\in P^H\subset pJ(\mathbf Q_p)\) 及尖点线与当地 \(p\) 倍群交零消去其余挠分量。前两级同源在有理点上双射，\(A_2\) 的唯一提升也满足 \(\widehat D=p^H\widehat Y\)。在一颗实际坐标素 \(q\ne p\) 处，取 \(f=\operatorname{ord}_p(q)\)，在 \(\mathbf F_{q^f}\) 上应用圆分乘法。若 \(\widehat D\) 约化为非零 \(p\) 主点，则秩一圆分 Tate 模给 \(v_\lambda(\rho_s(q^f)-1)\ge H(p-1)+1\)。用 Frobenius 与其复共轭的乘积为 \(q^f\)，得 \(v_p(q^f-1)\ge H+1\)。又 \(f\mid p-1\)，故 \(v_p(q^f-1)=v_p(q^{p-1}-1)\)。[两级有理提升及 Frobenius 的阶数检验](FERMAT_TORSION_CORRECTION_BEFORE_THE_FOURTH_CUSPIDAL_ISOGENY.md)

三轴的底行和首行在 \(V,Z\) 上全为零。于每颗非线性素，二阶读数在同一核生成元下是
\[
 \frac{d_q^2}{2}\bigl(\alpha(4\kappa_q+1)+\beta E_2\bigr),\qquad
 E_2=-\frac{(u-v)(u-w)(v-w)}{uvw}\ne0 .
\]
这些素均为 \(1\bmod p\)。前两侧的余因子中必有一颗 \(v_p(q-1)\le H\) 的素，且 \(Z\) 在其上的读数非零。因此 \(\alpha\ne0\)，否则 \(\widehat D=p^H\widehat Y\) 与上述阶数检验冲突。任一浅非线性素的读数皆须为零，故 \(\kappa_*=-(1+\beta E_2/\alpha)/4\) 对三轴同时有效。线性素处两列读数为 \(2b_q,0\)，当 \(b_q\ne0\) 时给非零读数 \(2\alpha b_q\)。有理提升的约化在 \(\mathbf F_q\) 有理，而第二核的算术字符是 \(\omega^2\)，故 \(q^2\equiv1\bmod p\)。再用同一阶数检验得第二项。反转换标时须先恢复上述循环取向。[规范根与轴上公式](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md) · [强侧素的存在](FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md)

因此一对相位相异的浅非线性素，或一颗中心非零而 \(v_p(q^{p-1}-1)\le H\) 的线性素，都足以排除 A 型。还须证明整数解一定提供这样的素，或用独立的算术条件排除 A 型。

**表外 A 型的坐标分解推论。** 写 \(Z_0=\max(|a|,|b|,|c|)\)，保持 \(H=v_p(c)\)。若 \(p>2^{31}\)，则三个坐标各自至少含 \(p-1\) 颗不同的非线性素 \(q\equiv1\bmod p^{H+1}\)。写 \(D_i\) 为第 \(i\) 轴上满足该同余的全部非线性素按其在 \(C_i\) 中的重数相乘，进一步有
\[
 \frac{\log D_i}{\log Z_0}>
 (p-1)\left(\frac{p-1}{p^2}-\frac2{p^3}\right).
\]
为证，在此指数范围，第二情形的高度下界保证每个坐标上全部 \(p\) 个相位都出现，且任一固定标签的非线性素幂乘积 \(M_{i,\kappa}\) 满足 \(\log_{Z_0}M_{i,\kappa}>(p-1)/p^2-2/p^3\)。除 \(\kappa_*\) 以外的每个标签都只能由 \(q\equiv1\bmod p^{H+1}\) 承载。不同标签的素支撑不交，乘积给所列下界；三个原坐标互素，所以三轴合计至少 \(3(p-1)\) 颗互异的这样的素。将方程写为 \(x^p+y^p=z^p,\ x\le y<z\) ，则 \(y,z\) 还各自有两颗不同的中心非零线性素，故这四颗都满足 \(q\equiv\pm1\bmod p^{H+1}\)。这一步使用 Mihăilescu–Rassias 手稿中的高度定理；上面的相位命题本身没有高度前提。[逐标签的素幂质量与线性标签，第 5 节](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [Mihăilescu–Rassias 的定理 1](https://arxiv.org/pdf/2108.08580#page=2)
