# 第一情形在导子 \(17p\) 上的七维相对商及指定分裂的无限不分歧塔

**定理【本稿推导】。** 设奇素数 \(p\) 是第一情形反例的指数。令 \(K=\mathbf Q(\zeta_{17p})\)。则 \(K\) 的最大处处不分歧 pro-\(p\) 扩张无限。等价地，从 \(K\) 开始逐层取 Hilbert \(p\) 类域，所得类域塔无限。更具体地，令 \(\Delta=\operatorname{Gal}(K/\mathbf Q(\zeta_{17}))\simeq\mathbf F_p^\times\)，\(\omega\) 为其在 \(\mu_p\) 上的自然字符，则 \(\mathrm{Cl}(K)/p\) 的 \(\omega\) 分量至少七维。

对任意至多 \(\lfloor4^{p-1}/24\rfloor\) 颗各自被 \(\Delta\) 固定的 \(K\) 素理想，可要求它们在同一无限塔内完全分裂，并保留一个与 \(\mathbf Q(\zeta_p)\) 的整座旧塔基变换线性无交的七维初等扩张。普通无限性已经可由基变换推出。这里从已发表的固定导子 \(17\) 的 Lerch 必要条件独立起步，直接核验圆单位的独立性与饱和指数，再用类域论、Artin–Verdier 对偶和带权 Golod–Shafarevich 不等式证明第 5 节的指定分裂结论。这座塔的存在尚未与第一情形的其他必要条件产生矛盾。[基圆分域的原无限塔](FERMAT_FIRST_CASE_EQUIVARIANT_UNRAMIFIED_TOWER.md)

## 1. 七个在 \(p\) 上处处可开根的单位

取 \(\zeta=\zeta_{17}\)，\(F=\mathbf Q(\zeta+\zeta^{-1})\)。记
\[
 w_a=(1-\zeta^a)(1-\zeta^{-a}),\qquad u_a=w_a/w_1,\quad 2\le a\le8 .
\]
这些都是 \(F\) 的全正单位，因为 \(1-\zeta^a\) 和 \(1-\zeta\) 生成相同的素理想。

Dilcher–Skula 的主定理对第一情形反例给出分母 \(17\) 的全部区间倒数和为零。令 \(\ell_1(T)=\sum_{j=1}^{p-1}T^j/j\)。把 \(j=17r-kp\) 代入，可见 \(\ell_1\bmod(T^{17}-1)\) 的各系数恰为相应区间和的 \(1/17\) 倍。故 \(\ell_1\) 在全部 \(17\) 次根处为零。因 \(p>17\)，局部域 \(\mathbf Q_p(\zeta)\) 非分歧。二项展开给
\[
 (1-\zeta^a)^p\equiv1-\zeta^{ap}-p\ell_1(\zeta^a)\pmod {p^2}.
\]
写任一局部单位 \(v=[\bar v](1+ph)\)，算术 Frobenius 为 \(\sigma\)。则 \(v^p\equiv\sigma(v)\pmod{p^2}\) 当且仅当 \(h\equiv0\pmod p\)，也即 \(v\) 是局部 \(p\) 次幂。这里 \(p\) 奇，主单位 \(1+p^2\mathcal O\) 可用 \(p\) 进对数在 \(1+p\mathcal O\) 中开 \(p\) 次根。论证适用于每颗 \(p\) 上素，故所有 \(u_a\) 在 \(K\) 的这些完备化中都是 \(p\) 次幂。[Dilcher–Skula 主定理](https://doi.org/10.1090/S0025-5718-1995-1248969-6) · [区间和及局部开根的对照](FIRST_CASE_LERCH_EXTENSIONS_AND_CLASS_CHARACTERS.md)

**独立性的有限证书。** 在 \(\mathbf F_{239}\) 取 \(z=211\) 和 \(\xi=24\)，分别为精确 \(17,7\) 次根。按七个剩余同态 \(\zeta\mapsto z^b,\ 1\le b\le7\) 评价 \(u_a\)，把所得元素的 \(34=(239-1)/7\) 次幂写为 \(\xi^{v_{ba}}\)。按 \(2\le a\le8\) 排列，矩阵为
\[
 (v_{ba})=\begin{pmatrix}
 3&0&0&5&6&5&0\\4&3&4&2&2&4&4\\6&0&5&3&0&0&5\\
 0&5&0&0&5&6&3\\0&5&2&2&2&2&1\\6&1&6&1&4&1&1\\2&2&1&2&2&5&0
 \end{pmatrix},\qquad \det(v_{ba})=2\bmod7 .
\]
若存在非零整数乘法关系，因单位全正，除去指数公因数后仍得取值一的关系。模上述七颗素约化使所有指数均被七整除，矛盾。故七个单位独立，已达全实八次域 \(F\) 的单位秩。

**饱和指数。** 对任意 \(u\in\mathcal O_F^\times,\ u\ne\pm1\)，写 \(\Lambda(u)=(\log|\sigma u|)_\sigma\)。有
\[
          \|\Lambda(u)\|_\infty\ge\log((1+\sqrt5)/2)>2/5 .
\]
否则在每个实嵌入处 \(|\sigma(u-u^{-1})|<1\)，非零代数整数 \(u-u^{-1}\) 的范数绝对值小于一。另一方面 \(4/17\le |1-\zeta^a|\le2\)，故 \(\|\Lambda(u_a)\|_\infty\le2\log(17/2)<5\)。七个向量所生成子格的基本平行体含每个商类的一个单位格点，均位于半径 \(35\) 的球中。在七维超平面内，以这些点为心作最大范数的半径 \(1/5\) 球，它们两两不交，且都在半径 \(35+1/5\) 的球中。比较同一超平面上的体积，得
\[
 [\,\mathcal O_F^\times:\{\pm1\}\langle u_2,\ldots,u_8\rangle\,]
              \le 176^7=5231047633534976<6.7\cdot10^{15}.
\]
在后一界内，已发表的底二 Wieferich 筛只有 \(1093,3511\)，二者底三的费马商依次为 \(312,7\)。所以可能的第一情形指数大于上述格指数。七个单位的类在 \(F^\times/F^{\times p}\) 中线性无关，因为单位在域中可开根时根仍为单位。[Dorais–Klyve 的有限筛](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.pdf) · [底二、底三必要条件与余数](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)

## 2. 不分歧 Kummer 商上的作用

有 \([K:F]=2(p-1)\)，故范数说明 \(F^\times/F^{\times p}\to K^\times/K^{\times p}\) 单射。将上述单位开 \(p\) 次根在 \(K\) 上给出秩七的初等阿贝尔扩张。单位保证剩余特征异于 \(p\) 的素不分歧，可在最大非分歧局部扩张内对非零剩余类开根后用 Hensel。第 1 节确保所有 \(p\) 上素完全分裂。\(K\) 全虚，无实素问题。

\(\Delta\) 逐个固定七个被开根的单位，在 \(\mu_p\) 上按 \(\omega\) 作用。由 Kummer 对偶，上述秩七商的每个维度均属 \(\omega\) 分量。Artin 互反给
\[
             d_1=\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p)^{(\omega)}\ge7 .
\]
全域复共轭另在这些 Kummer 自同构上作用为负一。以下只用 \(\Delta\)，其定义是固定全圆分域 \(\mathbf Q(\zeta_{17})\)。

## 3. 有限塔将满足的逐特征关系数

设 \(G\) 是 \(K\) 的最大不分歧 pro-\(p\) 伽罗瓦群。若逐层 Hilbert \(p\) 类域塔终止于 \(K'\)，则 \(\mathrm{Cl}(K')/p=0\)，不可能从 \(K'\) 再有非平凡有限不分歧 \(p\) 扩张。因为每个非平凡有限 \(p\) 群都有阶 \(p\) 的商，且任一待检验扩张可先与 \(K'\) 作合成。反之，有限的 \(G\) 经有限次取导群必终止，故两种有限性等价。

现反设 \(G\) 有限，令 \(Y\to X=\operatorname{Spec}\mathcal O_K\) 为上述最大塔的有限 étale Galois 覆盖。\(H^1_{\mathrm{et}}(Y,\mathbf F_p)=0\)，否则得到新的不分歧循环 \(p\) 扩张，其在 \(K\) 上的正规闭包是有限 \(p\) 扩张，仍然不分歧。Hochschild–Serre 五项正合列因此给出
\[
           H^2(G,\mathbf F_p)\hookrightarrow H^2_{\mathrm{et}}(X,\mathbf F_p).
\]
最大塔被 \(\Delta\) 保持，由 Schur–Zassenhaus 可在其伽罗瓦群中提升作用，且上式等变。Artin–Verdier 对偶给右侧对偶的自然描述
\[
 V=\{(a,I)\in K^\times\times\operatorname{Div}K:
              \operatorname{div}(a)+pI=0\}/
             \{(b^{-p},\operatorname{div}(b)):b\in K^\times\}.
\]
这里 Pontryagin 对偶在 \(p\) 阶群上取值于 \((\mathbf Q/\mathbf Z)[p]\)，域自同构对迹和这个目标的作用平凡。故 \(V\) 取通常的代数数和理想作用。投影到 \(I\) 的理想类给自然正合列
\[
    0\longrightarrow E_K/E_K^p\longrightarrow V
    \longrightarrow\mathrm{Cl}(K)[p]\longrightarrow0,\quad
                          E_K=\mathcal O_K^\times .
\]
这一步的对偶没有附加的 \(\omega\) 扭转。[Ahlqvist–Carlson，Artin–Verdier 对偶与推论 2.15](https://arxiv.org/pdf/1803.08437#page=2)

以 \(1\le j\le p-1\) 标记字符 \(\omega^j\)，平凡字符用 \(j=p-1\)。令 \(d_j\) 为 \(\mathrm{Cl}(K)/p\) 的相应重数，\(r_j\) 为 \(H^2(G,\mathbf F_p)^\vee\) 的相应重数，\(u_j\) 为 \(E_K/E_K^p\) 的相应重数。在有限 \(p\) 类群上用 \(\mathbf Z_p[\Delta]\) 的特征幂等元分解，逐分量取模 \(p\) 和取 \(p\) 扭点维数相同。于是
\[
                            r_j\le d_j+u_j.                            \tag{1}
\]
\(K\) 的无穷位在 \(\Delta\) 下组成八个自由轨道，因为基域 \(\mathbf Q(\zeta_{17})\) 有八对复嵌入且无实位。Dirichlet 单位定理的等变对数嵌入给自由单位的特征为八个正则特征减一个平凡特征。群阶 \(p-1\) 可逆，其整数格模 \(p\) 的重数亦然，可先在 \(\mathbf Z_p\) 用同样的幂等元取秩。单位的扭部分另贡献一个 \(\mu_p\)，其字符为 \(\omega\)。因此
\[
         u_1=9,\qquad u_{p-1}=7,\qquad
                      u_j=8\quad(2\le j\le p-2).                     \tag{2}
\]

## 4. 按 \(\Delta\) 特征加权的 Golod–Shafarevich 不等式

在有限局部群代数 \(A=\mathbf F_p[G]\) 的增广理想 \(I\) 中，对 \(I/I^2\) 的特征基取同特征的提升，取平均幂等元即可。因 \(I/I^2\simeq G/\Phi(G)\simeq\mathrm{Cl}(K)/p\)（第一个同构由 \(g\mapsto g-1\) 给出），有 \(d_j\) 个 \(\omega^j\) 变量。以它们为变量构造完备自由结合代数 \(T\)，增广理想为 \(T_+\)。自然满射 \(T\to A\) 的核 \(J\) 在 \(T_+^2\) 内。由于 \(I\) 幂零，\(J\) 含有 \(T_+\) 的某一幂。

极小关系空间是等变的
\[
     J/(T_+J+JT_+)\ \simeq\
         \operatorname{Tor}^{A}_2(\mathbf F_p,\mathbf F_p)
                      \simeq H^2(G,\mathbf F_p)^\vee .               \tag{3}
\]
为直接检查第一同构，以 \(U\) 为变量空间。按单词的最后一个字母分解 \(T_+=T U\)，把 \(A\otimes U\to I\) 的核识别为 \(J/JT_+\)。由于 \(J\subset T_+^2\)，这个核映入 \(I\otimes U\)。对 \(0\to I\to A\to\mathbf F_p\to0\) 及这个核列连续作两次维数移位，再模掉左侧 \(I\) 就给 (3)。右侧用有限群的 bar 分解；整个构造与 \(\Delta\) 的作用相容。在 \(J\) 中同特征提升一组商基，得到 \(r_j\) 个特征为 \(\omega^j\) 的关系。这些提升拓扑生成全部关系理想，因模去它们的闭理想后，反复使用 \(J=T_+J+JT_+\) 将余项推入任意高次幂。

给特征为 \(\omega^j\) 的变量规定正整数权 \(j\)。每个特征关系中的单词，其加权次数都同余于 \(j\bmod(p-1)\)，普通字长至少为二。故 \(j\ge2\) 的关系，其加权次数至少为 \(j\)。\(j=1\) 的关系至少为 \(p\)，因为正权和为一的单词必是单个一次变量。

Ershov 定理 4.1 的带权滤过代数不等式适用于这里的完备自由结合代数。若 \(A\) 有限维，在每个 \(0<x<1\) 上，\(1-\sum_j d_jx^j+\sum_{\rho}x^{\deg(\rho)}\) 必严格为正。由 (1)、(2) 和上述权数，它至多为
\[
   1-d_1(x-x^p)+u_1x^p+\sum_{j=2}^{p-1}u_j x^j
       \le 1-7(x-x^p)+9x^p+\frac{8x^2}{1-x}.
\]
代入 \(x=1/4\)，得到 \(-1/12+16/4^p<0\)（\(p\ge5\)）。有限性假设导致矛盾，故 \(G\) 无限。[Ershov，带权滤过代数定理 4.1](https://arxiv.org/pdf/1206.0490#page=16)

复算程序用整数计算七个剩余同态的矩阵及行列式、指数上界和最终有理数不等式。[精确复算](verify_first_case_tower_at_conductor_17p.py)

## 5. 指数规模的指定分裂素及相对的七维商

**加强定理【本稿推导】。** 在上述 \(K,\Delta\) 中，任取一个至多含 \(\lfloor4^{p-1}/24\rfloor\) 颗有限素理想的集合 \(S\)，要求每颗素理想被 \(\Delta\) 逐个固定。则 \(K\) 有一座无限的不分歧 pro-\(p\) 塔，在其中 \(S\) 的每颗素完全分裂。最大此类塔还包含第 2 节的七维初等扩张。该初等扩张与 \(\mathbf Q(\zeta_p)\) 的整个最大不分歧 pro-\(p\) 塔基变换至 \(K\) 的交恰为 \(K\)。

此前项目已由基圆分域 \(\mathbf Q(\zeta_p)\) 自身的无限塔推出 \(K\) 的普通无限性。这里新的限制是可以同时指定上述数量的 \(\Delta\)-固定素，并在同一塔保留来自导子 \(17\) 的七维相对商。证明只取固定导子 \(17\) 的七个单位作为生成方向。[已有的基圆分域无限塔及指定分裂条件](FERMAT_FIRST_CASE_EQUIVARIANT_UNRAMIFIED_TOWER.md)

记 \(G_S\) 为最大处处不分歧、且在 \(S\) 分裂的 pro-\(p\) 群，\(d'_j,r'_j\) 分别为其生成与关系空间的特征重数。在七维 Kummer 商中，\(\mathfrak q\in S\) 的 Frobenius 元被 \(\Delta\) 固定，因为该商阿贝尔而 \(\mathfrak q\) 被固定。商上的 \(\omega\) 非平凡，故这个 Frobenius 为零。因此整个七维商属于所选塔，\(d'_1\ge7\)。

反设 \(G_S\) 有限，仍记终层为 \(Y\)，用 \(S_Y\) 表示 \(S\) 上方的素。按 Frobenius 评价给出等变单射
\[
             H^1_{\rm et}(Y,\mathbf F_p)\longrightarrow
                   \mathbf F_p^{\,S_Y}.
\]
核中任何非零类都会给一个不分歧循环 \(p\) 扩张，在 \(S_Y\) 全分裂。将它在 \(K\) 上的所有共轭取合成仍具这两种性质，违背终层定义。取 \(G_S\) 不动点后，右边缩为 \(\mathbf F_p^S\)，其中 \(\Delta\) 逐点固定。这一步使用在当地剩余有限域的算术 Frobenius，它在域同构下有自然对应。

取这次覆盖的 Hochschild–Serre 五项列。写 \(D=H^1_{\rm et}(Y,\mathbf F_p)^{G_S}\)，则 \(\dim D\le |S|\)，且其 \(\Delta\) 作用平凡。序列中
\[
 0\longrightarrow H^1(G_S)\longrightarrow H^1_{\rm et}(X)
 \longrightarrow D\longrightarrow H^2(G_S)\longrightarrow H^2_{\rm et}(X)
\]
的系数均为 \(\mathbf F_p\)。对偶后逐特征计数，在 (1) 原有上界 \(d_j+u_j\) 上增加 \(\dim(D^\vee)^{(\omega^j)}\)，再扣掉
\(\dim(H^1_{\rm et}(X)/H^1(G_S))^{\vee,(\omega^j)}=d_j-d'_j\)，得到
\[
                  r'_j\le d'_j+u_j+|S|\,\mathbf 1_{j=p-1}.
\]
故第 4 节的带权多项式在 \(1/4\) 处至多
\[
             -\frac1{12}+\frac{16}{4^p}+\frac{|S|}{4^{p-1}}
                   \le -\frac1{24}+\frac{16}{4^p}<0\qquad(p\ge5).
\]
所以 \(G_S\) 无限。可以把 \(p\) 上全部素列入 \(S\)，因为它们在 \(K/\mathbf Q(\zeta_{17})\) 中全分歧，因而受 \(\Delta\) 固定。还可在 \(17\) 模下为一、在 \(p\) 模下为原根的算术级数中取有理素，其上方所有 \(K\) 素也都受 \(\Delta\) 固定。这里每颗 \(K\) 素计一个名额，任意给定的有限集合对应其自己的塔。

最后，\(H=\operatorname{Gal}(K/\mathbf Q(\zeta_p))\simeq U_{17}\) 在七个单位生成的模 \(p\) 空间上按 \(U_{17}/\{\pm1\}\) 的正则表示去掉平凡表示作用。可以直接用 \(w_a/w_1\leftrightarrow e_a-e_1\) 以及第 1 节的独立性判断。\(H\) 固定 \(\mu_p\)，故其在 Kummer 商上的作用是这个表示的对偶，没有平凡分量。另一方面，\([K:\mathbf Q(\zeta_p)]=16\) 与 \(p\) 互素，所以 \(K\) 与基圆分域的最大不分歧 pro-\(p\) 扩张在基域上线性无交。其合成域上的两群为直积，\(H\) 对基变换塔的任何阿贝尔商均作用平凡。若它与这里七维扩张有非平凡公共子域，就会有一个非零的初等 \(H\)-平凡商，矛盾。这证明所述交域等式；未断言最大标记塔在旧基变换之外已有无限相对次数。
