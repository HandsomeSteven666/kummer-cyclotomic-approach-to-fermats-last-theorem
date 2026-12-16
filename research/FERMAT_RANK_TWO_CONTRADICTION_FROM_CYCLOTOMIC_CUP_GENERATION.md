# 普通类群秩二时由圆分单位杯积得到矛盾

设 \(p\ge5\)，\(K=\mathbf Q(\zeta_p)\)，\(\Delta=\mathrm{Gal}(K/\mathbf Q)\)，\(e=p-1\)，\(S\) 由唯一野素和无穷处组成。写 \(A=\mathrm{Cl}(K)/p\)，\(r_d=\dim_{\mathbf F_p}A^{(\omega^d)}\)，下标模 \(e\)。写 \(\mathcal C\subset H^1_S(K,\mu_p)\) 为 \(1-\zeta_p^a\)（\(1\le a<p\)）的 Kummer 类生成的空间。定义 \(P\subset A(1)\) 为 \(\mathcal C\) 中两元素的杯积张成的空间。这里 \(H^2_S(K,\mu_p^{\otimes2})=A(1)\)：唯一野素主理想，且只有一个有限位置可以具有非零 Brauer 不变量，整体互反迫使它为零。

**逐权定理。** 若 \(d\) 为奇数，\(r_d=1,\ r_{d+1}=0\)，则
\[
                   P^{(\omega^{d+1})}=A^{(\omega^d)}(1).            \tag{1}
\]
在 Vandiver 成立的任何单个指数，所有非零负权均满足 (1)。在 \(\dim A=2\) 时，不加 Vandiver 假设，所有非零负权也均满足 (1)，且至少有一个这样的权。特别是此时存在 \(u,v\in\mathbf F_p^\times\) 使 \((1-\zeta_p^u)\cup(1-\zeta_p^v)\ne0\)。

**对费马方程的推论。** 联合第 4 节列明的深点插值必要条件，可排除所有普通类群模 \(p\) 恰为二维的指数的第二情形。第一情形在这一秩已由经典 Eichler 判据排除。证明的外部输入包括模曲线、Hida 的 Hecke 代数与圆分域上杯积的既有定理；这个推论不需要 Sharifi 猜想或费马曲线的模性定理。[Wake–Wang-Erickson，推论 5.1.2](https://people.brandeis.edu/~cwe/pdfs/opmf.pdf#page=14) · [Fukaya–Kato，§§0.6–0.12](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=3) · [第一情形的秩二排除](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

## 1. 从底层控制 Iwasawa 模的生成元

取 \(K_n=\mathbf Q(\zeta_{p^{n+1}})\)，\(A_n=\mathrm{Cl}(K_n)\{p\}\)，\(X=\varprojlim_N A_n\)（按范数），\(\Gamma=\mathrm{Gal}(K_\infty/K)\)，\(\Lambda=\mathbf Z_p[[\Gamma]]\)。取 \(\gamma\) 为 \(\Gamma\) 的生成元。本塔上范数给出 \(\Delta\)-等变同构
\[
           X/(\gamma-1)X\simeq A_0,\qquad
           X/(p,\gamma-1)X\simeq A.                               \tag{2}
\]
在有限层令 \(H_n\) 为 \(K_n\) 的 \(p\)-Hilbert 类域。\(K_n\) 的唯一野素由 \(1-\zeta_{p^{n+1}}\) 生成，故在 \(H_n/K_n\) 全分裂。\(H_n/K\) 正规，选择一颗野素后的分解群同构投到 \(\Gamma_n=\mathrm{Gal}(K_n/K)\)，故其 Galois 群是 \(A_n\rtimes\Gamma_n\)。取阿贝尔化并杀去野分解群，所得群为 \((A_n)_{\Gamma_n}\)。对应的子域恰是 \(H_0\)。一方面它在 \(K\) 全部有限素不分歧，另一方面 \(H_0\cap K_n=K\) 且 \(H_0K_n\subset H_n\)；野素在 \(H_0/K\) 分裂。因此 \((A_n)_{\Gamma_n}\to A_0\) 是同构，由 Artin 相容即是范数。相同论证以 \(K_m\) 为底，给各有限层间范数满射。于是 \(X\to A_n\) 满。若 \(x\in X\) 的底层坐标为零，每个 \(n\) 有 \(x_n\in(\gamma-1)A_n\)；使 \((\gamma-1)y\) 与 \(x\) 在第 \(n\) 层相等的 \(y\in X\) 构成非空、闭、递减的集合。紧性给 \(x\in(\gamma-1)X\)，证明 (2)。

令 \(\chi=\omega^d,\ \vartheta=\omega\chi=\omega^{d+1}\)。于是 \(r_{d+1}=0\) 由 Nakayama 给 \(X_\vartheta=0\)，而 \(r_d=1\) 给 \(X_\chi\) 为循环 \(\Lambda\)-模。Tate 扭 \(X_\chi(1)\) 只是对 \(\Gamma\) 的系数环作自同构，仍为循环模。对本文出现的非零奇权 \(d\)，有 \(d\ne1,-1\)：权一由 Stickelberger 消失，权负一由 Herbrand 及 \(B_2=1/6\) 消失。故 \(\vartheta\) 是模 \(p\) 非平凡的本原偶特征，且 \(\vartheta\ne\omega^2\)；在其余水平 \(N=1\) 满足原论文 §2.1 的全部特征条件。[Wake–Wang-Erickson，§2.1 及引理 5.2.8 的证明](https://people.brandeis.edu/~cwe/pdfs/opmf.pdf#page=2)

## 2. 从整数系数的模符号映射回到第一层杯积

Wake–Wang-Erickson 的推论 5.1.2 使用上节两个条件，得到 Sharifi 的映射
\[
         \varpi:(H^-/IH^-)_\vartheta\xrightarrow{\sim}X_\chi(1)
\]
为整系数同构。仅知反向映射 \(\Upsilon\) 单射或余核有限，不能推出模 \(p\) 满射；这里直接使用论文关于 \(\varpi\) 的第二句。其附加的 \(p\)-进 \(L\) 函数无重根假设用于断言两个映射互为逆映射。(1) 只用 \(\varpi\) 的满性。[Wake–Wang-Erickson，推论 5.1.2](https://people.brandeis.edu/~cwe/pdfs/opmf.pdf#page=14)

Fukaya–Kato §§0.9、0.12 给出所需的有限层相容性。投到 \(K=\mathbf Q(\zeta_p)\) 后，模符号 \([u:v]^-\) 映到 \(1-\zeta_p^u,1-\zeta_p^v\) 的杯积，\(u,v\in\mathbf F_p^\times\)。逆极限映射与这些有限层映射交换，\(X\to A_0/pA_0\) 满射。于是 \(\varpi\) 目标的 \(\chi\) 分量在底层的每个元素均由这些杯积生成。Fukaya–Kato 用选定的 \(\zeta_p\) 扣去一次扭，本文保留扭曲，故其普通负类群权 \(d\) 在 \(H^2_S(K,\mu_p^{\otimes2})\) 中是 \(d+1\)。这给 (1)。整个推导允许其余特征具有任意类群秩。[Fukaya–Kato，第 3–4 页，特别是 §0.12](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=4)

## 3. 秩二时核对相邻偶权

对偶数 \(j\) 用反射不等式
\[
                     r_j\le r_{1-j}\le r_j+1.                      \tag{3}
\]
在非特殊权其维数界也可直接由 Kummer 理论看出。普通不分歧扩张的权 \(1-j\) 与权 \(j\) 根式配对，而这些根式的理想是 \(p\) 次幂；在权 \(j\) 除相应类群外只有至多一维的单位。反过来，非平凡偶权 \(j\) 的不分歧扩张给奇权 \(1-j\) 根式，后者不含普通单位，故根理想类给单射。特殊 \(j=0\) 时权零、权一均为零。[Gras，反射定理](https://www.numdam.org/item/JTNB_1998__10_2_399_0/)

当全部偶权为零，(3) 给每个非零奇权恰一维，其相邻偶权当然为零。这也处理每个满足 Vandiver 的指数。当总秩二且有偶权时，(3) 迫使恰有一个非零偶权 \(1-d\) 和一个非零奇权 \(d\)，且各为一维。若 \(d+1=1-d\bmod e\)，则 \(2d=0\bmod e\)。奇数 \(d\) 此时只能为 \(e/2\)，且 \(p\equiv3\bmod4\)。该权在二次子域 \(\mathbf Q(\sqrt{-p})\) 以上的不变量中，由素于 \(p\) 的范数与延拓降到该二次域。但其类数小于 \(p\)：每一理想类有一判别式 \(-p\) 的约化正定本原二次型 \([a,b,c]\)，其中 \(1\le a\le n=\lfloor\sqrt{p/3}\rfloor,\ |b|\le a\)，而 \(c\) 由 \(a,b\) 唯一决定。因此类数至多 \(\sum_{a=1}^n(2a+1)=n(n+2)<p\)（\(p>3\)）。这与 \(r_d>0\) 冲突。故相邻偶权 \(d+1\) 仍为零，(1) 适用。若总秩二且所有奇权均零，(3) 迫使所有偶权也为零，故必存在非零奇权。

## 4. 与费马深点所得杯积消失相交

假定有第二情形反例且 \(\dim A=2\)。第七层 Kummer 论证在每个普通费马商中给两条模 \(p\) 独立、当地可除 \(p^2\) 的有理见证。整圈前的全商插值于是迫使 \(\mathcal C\) 的每个非平凡偶权与 \(H^1_S(K,\mu_p)\) 中任意元素的杯积均为零，包括那两个特殊商参数存在的情形。[第七层与全商插值，第 4 节](FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md) · [插值与圆分单位的识别](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md)

其余圆分 \(p\)-单位也可直接核权。生成元的 \(\Delta\)-轨道只有一个，故 \(\mathcal C\) 的平凡权至多一维，由 \([p]\) 张成；取范数用 \(\prod_{a=1}^{p-1}(1-\zeta_p^a)=p\)。由于 \((1-\zeta_p^a)/(1-\zeta_p^{-a})=-\zeta_p^a\)，非零的奇权只能是由 \(\zeta_p\) 张成的权一。自配对由交错性为零。\([p]\cup[\zeta_p]\) 在 \(A(1)\) 的权一即 \(A^{(0)}(1)\)，该空间由到 \(\mathbf Q\) 的范数为零。因此 \(P=0\)。第 3 节和 (1) 却使 \(P\) 至少含一个非零的负类群分量的扭曲。矛盾排除了此秩的第二情形。

在任意秩，(1) 本身仍给实际的生成性判据。上述从实际费马点推出 \(P=0\) 的步骤在本稿只用于普通类群秩二。

**引文版本。** Wake–Wang-Erickson 的论文发表于 *Proceedings of the American Mathematical Society, Series B* **4** (2017), 53–71。Fukaya–Kato 的论文发表于 *Kyoto Journal of Mathematics* **64** (2024), 277–420。上文 §§0.9、0.12 为所链接的 Fukaya–Kato 作者稿编号。[Wake–Wang-Erickson 期刊版](https://doi.org/10.1090/bproc/29) · [Fukaya–Kato 期刊版](https://doi.org/10.1215/21562261-2023-0018)

## 5. 单个非零杯积分量的第一个可用 Tate 下标

设 \(p\ge37,\ 4\le r\le p-3\) 为偶数，\(d=p-r\)。取 \(A^{(\omega^d)}(1)\) 上一个线性泛函，使第一层圆分 \(p\)-单位杯积投影后非零；第 1–3 节的逐权判据给出了这一假设的算术来源。对奇数 \(i\) 令 \(\eta_i=e_{1-i}[1-\zeta_p]\)，下标模 \(e\)。用该泛函定义标量
\[
           x_i=\langle\eta_i,\eta_{r-i}\rangle,\qquad x_{r-i}=-x_i .
\]
单位根与所有圆分 \(p\)-单位杯积为零：Steinberg 关系给 \([\zeta_p^a]\cup[1-\zeta_p^a]=0\)，且 \(a\ne0\bmod p\)。故某个 \(x_i\ne0\)。

**下标界【本稿推导】。** 必有奇数
\[
          3\le i\le r-1+2\left\lfloor\frac{p-r}{9}\right\rfloor ,
                   \qquad x_i\ne0.                                  \tag{4}
\]
若某个 \(1\le i<r\) 的 \(x_i\) 非零，则这一区间中最小的非零下标严格小于 \(r/2\)，因为自配对为零。在这个区间内总有一个可用于 Tate 系数的非零下标 \(3\le i\le r-1\)：若最小者为 1，其伙伴 \(r-1\) 非零。权一自身不属于奇次 Tate 系数 \(3,5,\ldots,p-2\)。

以下设所有 \(1\le i<r\) 的 \(x_i=0\)，令 \(m>r\) 为 \([1,e-1]\) 内最小非零奇下标，\(q=m+1-r\) 为正偶数，\(D=e+2-r=p+1-r<p\)。对 \(a,b\in\mathbf F_p^\times\)，记
\[
 F(a,b)=\langle 1-\zeta_p^a,1-\zeta_p^b\rangle .
\]
在第 \(1-i\) 权上，前一生成元的投影为 \(a^{1-i}\eta_i\)。按目标权选项，由低段全零，函数 \(F\) 由以下非零齐次多项式给出：
\[
           F(X,Y)=
             \sum_{\substack{r<i<e\\i\ {\rm odd}}}
                    x_i X^{e+1-i}Y^{1-r+i}.                         \tag{5}
\]
所有项的总次数是 \(D\)，两个指数均为偶数。交替伙伴在这个高段由 \(i\mapsto e+r-i\) 给出，故 (5) 被 \(X^qY^q\) 整除，而且两个坐标轴上的消失阶都恰为 \(q\)。

在 \(a,b,a+b\ne0\) 时，对 \(u=(1-\zeta_p^a)/(1-\zeta_p^{a+b})\) 使用 Steinberg 关系。因 \(1-u=\zeta_p^a(1-\zeta_p^b)/(1-\zeta_p^{a+b})\)，上面的单位根消去给
\[
                 F(X,Y)=F(X+Y,Y)+F(X,X+Y).                          \tag{6}
\]
这首先是在非零三项上的函数等式。在坐标轴上由 (5) 及 \(F(X,X)=0\) 仍成立；在 \(X+Y=0\) 上由各变量的偶性及 \(F(X,-X)=0\) 成立。因 \(D<p\)，齐次多项式的等式进而在 \(\mathbf F_p[X,Y]\) 成立。

由 (6)，右边的 \(F(X,X+Y)\) 被 \(Y^{q+1}\) 整除：\(F(X,Y)\) 和 \(F(X+Y,Y)\) 都含 \(Y^q\)，除去后在 \(Y=0\) 值相同。因此 \((Y-X)^{q+1}\) 整除 \(F(X,Y)\)，偶性又给 \((Y+X)^{q+1}\)。连同两个坐标轴可先得 \(4q+2\le D\)。

用一阶导数可以再加强。令 \(P(T)=F(T,1),\ Q(T)=P(T+1),\ R=P-Q=F(T,T+1)\)。有 \(\deg P=\deg Q=D-q<p\)，两者首项相同。令 \(W=P'Q-PQ'\)，则 \(\deg W\le2(D-q)-2\)，且 \(W\ne0\)。若 \(W=0\)，则 \(P/Q\in\mathbf F_p(T^p)\)，由于分子分母的次数小于 \(p\)，其约去后的商必为常数。两者首项相同迫使 \(P(T)=P(T+1)\)，这与 \(P\) 非恒定且次数小于 \(p\) 不相容。在 \(T=0,-1\) 处，\(P,Q\) 的消失阶分别至少为 \((q,q+1)\)、\((q+1,q)\)，故 \(W\) 在每处至少有 \(2q\) 重零。在 \(T=1,-2,-1/2\) 处，分别由 \(P,Q,R\) 有至少 \(q+1\) 重零知 \(W\) 至少有 \(q\) 重零；第三处使用 \(W=PR'-P'R\)。五个点互异。因此
\[
                7q\le 2(D-q)-2,\qquad
                q\le 2\left\lfloor\frac{D-1}{9}\right\rfloor.
\]
代入 \(m=r-1+q\) 得 (4)。它给一行中实际能用的坐标；几条不同权上的此类结论要给非零子式，仍要检查行权和交叉项。

**指定第三权可以消失。** 在 \(p=16843,\ r=16840\)，HHO 给该分量的 Iwasawa \(\lambda\) 不变量为一。同时用 \(B_r\equiv p^{-1}\sum_{a=1}^{p-1}a^r\bmod p^2\) 直接算得 \(B_r/p\equiv7786\bmod p\)。此同余由 Faulhaber 公式得到，因为 \(r<p-1\) 且 \(r\) 为偶数。作者所列一维 Steinberg 解线以 \(x_1=1\) 归一后，其前几个坐标为 \((1,0,15204)\)。由 (1) 该线的实际配对非零，因此 \(x_3=0,\ x_5\ne0\) 为实际值的消失型。其第三权零还可直接由 Sharifi 的反对称定理解释。该例中与 \(\eta_{p-r}\) 对应的是底域唯一不分歧、野素全分裂的特征，将该字符在泛互反值的两条 \(A/p\) 因子上同时求值，反对称性给出零。这个性质逐权也适用于更高总秩而相应不分歧权一维的情形。McCallum–Sharifi 命题 4.2 从 \(\lambda=1\) 得到的非零配对以 \(\zeta_p\) 和一个根理想类非零的伪单位为输入。[Sharifi 配对表](https://www.math.ucla.edu/~sharifi/cup.html) · [HHO 计算](https://doi.org/10.1090/mcom/3211) · [Sharifi，推论 3.1.6 和定理 3.2.1 的证明](https://www.math.ucla.edu/~sharifi/selmer.pdf#page=24) · [McCallum–Sharifi，命题 4.2](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=11)
