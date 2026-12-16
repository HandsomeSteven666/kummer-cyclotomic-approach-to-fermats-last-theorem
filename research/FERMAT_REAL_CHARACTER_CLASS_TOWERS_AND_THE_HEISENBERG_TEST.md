# 实特征的三生成元普通类域塔与二生成元的 Heisenberg 检验

取奇素数 \(p\)，\(K=\mathbf Q(\zeta_p)\)，非平凡偶特征 \(\theta\) 的阶为 \(m\)，令 \(E=K^{\ker\theta}\)。域 \(E\) 全实，\(\Delta=\mathrm{Gal}(E/\mathbf Q)\) 循环且 \(\theta\) 在其上忠实。以 \(A=\mathrm{Cl}(E)\{p\}\) 记普通 \(p\) 类群，\(T/E\) 为最大处处非分歧 pro-\(p\) 扩张，\(G=\mathrm{Gal}(T/E)\)。这些最大扩张对 \(\mathbf Q\) 正规。以下定理为本稿推导，不预设任何圆分类域塔有限性。

## 1. 同一实特征有三个生成元时

**定理一。** 若 \(r_1=\dim(A/p)^{(\theta)}\ge3\)，则 \(T/E\) 无限。其它特征的维数任意。

写 \(r_i=\dim(A/p)^{(\theta^i)}\)，\(0\le i<m\)。由到 \(\mathbf Q\) 的范数、延拓及 \(p\nmid m\)，有 \(r_0=0\)。\(G\) 的等变极小陈示中，权 \(i\) 的生成元数为 \(r_i\)，关系数至多 \(r_i+\mathbf1_{i\ne0}\)。其算术论证如下。未分歧塔的 Hochschild–Serre 五项列给 \(H^2(G,\mathbf F_p)\hookrightarrow H^2_{\rm et}(\mathcal O_E,\mathbf F_p)\)。Artin–Verdier 对偶的右端对偶是 \(\operatorname{Ext}^1(\mathbf Z/p,\mathbf G_m)\)，由单位模 \(p\) 与普通类群的 \(p\) 扭点组成。实处的 Tate 修正在奇素数 \(p\) 上为零。Dirichlet 单位定理在实循环域的每个非平凡字符中给一维，在平凡字符中为零，且 \(\mu_p\not\subset E\)。因为 \(|\Delta|\) 可逆，各整字符格的秩在模 \(p\) 下保留。这就给出所需的逐权关系数。[整数环对偶，Ahlqvist–Carlson](https://arxiv.org/abs/1803.08437) · [陈示及 Magnus 齐特征变量](FERMAT_FIRST_CASE_UNRAMIFIED_TOWERS_OF_PROPER_CYCLOTOMIC_SUBFIELDS.md)

在完备 Magnus 代数中取齐特征的变量与极小关系，给 \(\theta^i\) 变量赋正整数次数 \(i\)，\(1\le i<m\)。这一步把任意提升作驯幂等投影，线性项可逆，故仍是自由幂级数坐标。各关系均无线性项，所以权一关系的最低可能次数为 \(m+1\)，其余权 \(i\ne0,1\) 的最低次数至少为 \(i\)。将其它权的 \(r_i\) 对消，Golod–Shafarevich 表达式 \(1-H_{\rm gen}(z)+H_{\rm rel}(z)\) 在 \(0<z<1\) 的上界为
\[
    1-r_1z(1-z^m)+z^{m+1}+\sum_{i=2}^{m-1}z^i
    \ \le\ (1+z+\cdots+z^{m-1})(1-2z)^2 .                      \tag{1}
\]
这也适用于 \(m=2\) 的空和。取 \(z=1/2\)，右边恰为零。若 \(G\) 有限，则其完备群代数有限维，过滤版不等式在 \(z=1/2\) 给该表达式乘以正的有限 Hilbert 级数至少为一，矛盾。这里用的是容许等号的判别。[Ershov，定理 4.1，式 (4.2)](https://arxiv.org/pdf/1206.0490#page=16)

## 2. 野素分裂至第几层

**定理二。** 另设 \(A/p\) 恰为三份 \(\theta\)，且 \(m\ge4,\ p\ge5\)。令 \(\gamma_jG\) 为闭下中心列，\(\gamma_1G=G\)。则 \(T^{\gamma_mG}/E\) 是有限、处处非分歧且在唯一 \(p\) 上素完全分裂的扩张。它的群的幂零类恰为 \(m-1\)，且
\[
                      [T^{\gamma_mG}:E]\ge p^{m+5}.                 \tag{2}
\]

在 \(T\) 中固定一颗 \(p\) 上素。因 \(T/E\) 处分歧指数一，\(E/\mathbf Q\) 在此处全驯分歧，局部惯性是同构映到 \(\Delta\) 的补群。\(T/E\) 的局部 Frobenius \(\sigma\in G\) 与惯性群交换，因其共轭作用为 \(p\) 次幂而 \(p\equiv1\bmod m\)。每个 \(\gamma_jG/\gamma_{j+1}G\) 是 \((G^{\rm ab})^{\otimes j}\) 的商，由长度 \(j\) 的交换子给出。它是有限阿贝尔 \(p\) 群。其唯一可能的特征是 \(\theta^j\)，因为半单整字符分解及 Nakayama 给整个 \(A=G^{\rm ab}\) 都在 \(\theta\)。对 \(j<m\) 该商没有不动点，依次得到 \(\sigma\in\gamma_mG\)。又 \(G\) 无限而其每个有限步幂零商有限，故各相邻下中心层非零：若某两层相同，以后各层相同，而 pro-\(p\) 群的闭下中心列交为一。这就证明了分裂、有限性及幂零类。

再计前三层。取三个权一变量；此时标准 Magnus 次数与上述赋权相同。至三次的截断中，每条齐特征关系是齐次的，因为 \(m\ge4\)。二次关系张成空间的维数 \(s_2\le1\)，独立的三次新关系数 \(s_3\le1\)。设 \(a_i\) 为完备群代数增广理想第 \(i\) 个分次的维数，则
\[
                 a_2=9-s_2,\qquad a_3\ge27-6s_2-s_3 .
\]
三次计数扣去了二次关系各自左乘或右乘一个变量的六种可能。设 \(c_j\) 为模 \(p\) 维数子群 \(G_{(j)}/G_{(j+1)}\) 的维数。Jennings 的受限包络代数基给 \(a_2=6+c_2,\ a_3=10+3c_2+c_3\)，因为 \(p>3\)。所以 \(c_2\ge2,\ c_3\ge8-3s_2-s_3\ge4\)。在 \(j=2,3<p\) 时，维数子群的乘积公式给 \(\gamma_jG\) 满射到第 \(j\) 个模 \(p\) 分次：所有带 \(p\) 幂的因子都在 \(G_{(j+1)}\)。故下中心前三层的 \(p\) 长度分别至少 \(3,2,4\)。第 \(4\) 至 \(m-1\) 层各至少一，这给出 (2)。[Jennings–Lazard 乘积公式及其 Hilbert 级数，Ershov §5.5](https://arxiv.org/pdf/1206.0490#page=24)

若整个野素分裂塔有限，则每个权 \(2\le j\le m-1\) 必须有一条精确在 \(j\) 次开始的关系。事实上加野素分裂只需添加其 Frobenius 的一个共轭关系；它在关系模中至多贡献一份平凡角色，最低次数 \(m\)。若某一原有权 \(j\) 的关系缺席或延迟，就从 (1) 在 \(z=1/2\) 处省下至少 \(2^{-j}(1-2^{-m})>2^{-m}\)，超过新增关系的代价，反而得到无限分裂塔。此处只断言必要条件。

## 3. 二维单特征与全部 \(p+1\) 个初层

**定理三。** 设 \(m>2\)，\(A/p\) 恰为两份 \(\theta\)。取 \(H^1(G,\mathbf F_p)\) 的任意一组基 \(\alpha,\beta\)。以下条件等价。

1. \(G\) 非阿贝尔。
2. \(\alpha\smile\beta=0\) 于 \(H^2(G,\mathbf F_p)\)。
3. 存在 \(E\) 的处处非分歧、野素完全分裂的上三角 Heisenberg 扩张，群为 \(U_3(\mathbf F_p)\)，可取对 \(\mathbf Q\) 正规。
4. 在 \(E\) 的某个非分歧循环 \(p\) 次扩张 \(D\) 中，\(|\mathrm{Cl}(D)\{p\}|\ge|\mathrm{Cl}(E)\{p\}|\)。

在这些条件成立时，第 4 项对全部 \(p+1\) 个这样的 \(D\) 同时成立。若条件不成立，则它们都满足 \(|\mathrm{Cl}(D)\{p\}|=|\mathrm{Cl}(E)\{p\}|/p\)。

**证明。** 若 \(G\) 非阿贝尔，则 \(\gamma_2G/\gamma_3G\ne0\)，且由两生成元的一个交换子生成，具有纯特征 \(\theta^2\)。在 \(G/\gamma_3G\) 中将该交换子群的 \(p\) 倍杀掉，得有限群 \(B\)，其中心内的导群 \(B'\) 阶恰为 \(p\)。因 \(p\) 为奇数，且所有交换子阶至多 \(p\)，在二步幂零群 \(B\) 中 \(x\mapsto x^p\) 是取值于中心的同态。故 \(B^p\) 是 \(G^{\rm ab}\) 的商，具有纯特征 \(\theta\)。于是 \(B^p\cap B'=1\)。取 \(B/B^p\) 得两生成元、中心导群为 \(p\) 阶、幂指数为 \(p\) 的非阿贝尔群，即 \(U_3(\mathbf F_p)\)。这个商由特征子群构成，对 \(\mathbf Q\) 正规。其两个中心分次的驯特征为 \(\theta,\theta^2\)，均非平凡；按第 2 节的局部惯性论证，野素 Frobenius 的像为一。反之该商存在立即推出 \(G\) 非阿贝尔。

一个到 \(U_3\) 的同态在两条相邻上对角线上取值 \(\alpha,\beta\)，当且仅当其右上项能解非齐次余链方程，障碍正是 \(\alpha\smile\beta\)。两线独立就使同态满射。对给定上述群商，更换 \((\alpha,\beta)\) 的基只使交替杯积乘可逆行列式，故得到第 2 项的等价性。这里的杯积在普通非分歧群 \(G\) 中计算。

对任一 \(D\)，以 \(U=\mathrm{Gal}(T/D)\) 表示 \(G\) 的一个指数 \(p\) 子群。\(T\) 也是 \(D\) 的最大非分歧 pro-\(p\) 扩张，因为任一有限非分歧 Galois \(p\) 层对 \(E\) 的正规闭包仍是非分歧 \(p\) 扩张。类域论把范数识别为 \(U^{\rm ab}\to G^{\rm ab}\)，其像的指数为 \(p\)，其核为 \(G'/[U,U]\)（交换子群取闭包）。在 \(U_3\) 商中 \(U\) 的像是包含中心的指数 \(p\) 阿贝尔子群，故相对范数核满射到 \(U_3'\simeq\mathbf F_p(\theta^2)\)。若 \(G\) 阿贝尔，则范数核为零。由此得到全部等式及不等式。

## 4. 用一个圆分单位决定二步商

**定理四【经典范数障碍在本题中的推论】。** 在定理三的假设下，取 \(H/E\) 为普通初等 Hilbert \(p\) 类域，\(\mathrm{Gal}(H/E)\simeq(\mathbf Z/p)^2\)。取模 \(p\) 的一个原根 \(g\)，令
\[
        \epsilon=N_{K/E}\!\left((1-\zeta_p^g)/(1-\zeta_p)\right).
\]
则定理三的四条条件还等价于 \(\epsilon\in N_{H/E}H^\times\)。该范数方程在所有完备化上都有解。在它有整体解的分支，\(E\) 的**每个**普通单位都是 \(H\) 的元素范数。

为证明此点，先让 \(E\) 为任意全实数域、\(p\) 为奇素数，令 \(G\) 为其普通非分歧塔群，\(V=G/\Phi(G)\)，\(H=T^{\Phi(G)}\)。令 \(\mathcal U_E=\mathcal O_E^\times\)。Shirai 第 3 节引理 1、2 的无分歧情形给出如下自然正合列。
\[
 0\longrightarrow
 \mathcal U_E/(\mathcal U_E\cap N_{H/E}H^\times)
 \longrightarrow \bigwedge\nolimits^2_{\mathbf F_p} V
 \longrightarrow G'/[G,\Phi(G)]\longrightarrow0 .                     \tag{3}
\]
所有域自同构均自然作用在此列上，交换子及其生成的子群均取闭包。

确实，\(H/E\) 是未分歧阿贝尔扩张，所有分解群均循环，每个普通单位在各处都是局部范数。以 \(J_H\) 记 idèle 群，结群 \(\mathfrak K=(E^\times\cap NJ_H)/NH^\times\) 由 Tate 的类域论范数障碍公式识别为 \(H_2(V,\mathbf Z)=\wedge^2_{\mathbf F_p} V\)。具体地，\(H^\times\to J_H\to J_H/H^\times\) 的 Tate 长正合列给从 \(\widehat H^{-1}(V,J_H/H^\times)\) 到结群的满射。全局类域论基本类将其源识别为 \(\widehat H^{-3}(V,\mathbf Z)\)，而局部项是各分解群二阶整同调的像，皆因循环性而为零。基本类在底域自同构下自然。[Shirai，Central class numbers in central class field towers，§3，引理 1、2](https://projecteuclid.org/journals/proceedings-of-the-japan-academy/volume-51/issue-6/Central-class-numbers-in-central-class-field-towers/10.3792/pja/1195518560.pdf#page=2)

将处处局部范数 \(x\in E^\times\) 送到理想类：取 \(H\) 的分式理想 \(\mathfrak a\) 使 \(N\mathfrak a=(x)\)，由局部范数的赋值条件可取到。两种选择相差理想群上的增广子群，因为每个 \(E\) 素理想上方的素理想是一条 \(V\) 轨道，范数指数在同一轨道上相同。故得到 \(\mathrm{Cl}(H)_V\) 中一个到 \(\mathrm{Cl}(E)\) 范数为零的类。该映射在结群上良定义且满至这个核：若 \(N\mathfrak a=(x)\)，在所有有限处赋值均已满足，未分歧处的局部单位范数满射；由于 \(p\) 为奇数，无穷处也无障碍。若该余不变理想类为零，以增广理想的乘积修正 \(\mathfrak a\) 可使之为主、且不改变范数理想，故 \(x\) 模元素范数可由一个 \(E\) 单位代表。反向包含显然。

所得核是一个初等阿贝尔 \(p\) 群。对于它的 \(p\) 部，用 \(\mathrm{Cl}(H)\{p\}=\Phi(G)^{\rm ab}\) 及理想范数在 Artin 对应下为包含映射，便识别为 \(G'/[G,\Phi(G)]\)，证明 (3)。在二步幂零商中 \([x,y^p]=[x,y]^p\)，因此此群也等于 \((\gamma_2G/\gamma_3G)/p\)。若 \(G\) 非阿贝尔，则 \(\gamma_2G/\gamma_3G\) 为非零有限 \(p\) 群，故末项非零。若 \(G\) 阿贝尔，末项为零。

回到二维单特征的情形，\(\wedge^2 V\) 只有一维，权为 \(\theta^2\)。非阿贝尔时 (3) 首项为零；阿贝尔时它为整条 \(\theta^2\) 线。只须验证 \(\epsilon\) 投影到 \((\mathcal U_E/\mathcal U_E^p)^{(\theta^2)}\) 非零。因 \(m>2\)，\(\theta^2\) 既非平凡也不同于 \(\theta\)。在 \(K\) 的同一特征没有普通 \(p\) 类：理想延拓识别到 \(E\) 的相应特征，后者为零。非平凡偶特征的圆分单位指数公式遂使 \((1-\zeta_p)\) 的该特征投影生成圆分 \(p\)-单位模 \(p\) 的整条线。作用 \(\sigma_g-1\) 乘上单位 \(\theta^2(\sigma_g)-1\)，给一个普通单位，取到 \(E\) 的范数再乘素于 \(p\) 的 \([K:E]\)。所以 \(\epsilon\) 的投影确实生成该线。(3) 首项被 \(p\) 杀掉，故考察实际整数单位 \(\epsilon\) 即足够。由此得到定理四。[Greither，推论 4.15](https://www.numdam.org/item/10.5802/aif.1299.pdf#page=48) · [项目采用的圆分单位归一化](FERMAT_RANK_SIX_SIMULTANEOUS_CYCLOTOMIC_NORMS_AND_RELATIONS.md)

### 4.1 整个 Hilbert 类域决定交换子的精确阶【本稿推论】

更一般地设 \(A/p\) 为 \(r\ge2\) 份 \(\theta\)，仍假设 \(m>2\)。写
\[
 A\simeq\bigoplus_{i=1}^r\mathbf Z/p^{a_i},\qquad
 a_1\ge\cdots\ge a_r\ge1,\qquad H_*=T^{G'}.
\]
每一整循环分量都带同一个 Teichmüller 特征 \(\theta\)。在上述理想论证中换用完整普通 Hilbert \(p\) 类域 \(H_*\)，其群 \(A\) 仍阿贝尔，所有局部分解群仍循环。Shirai 的列现在给出
\[
 0\longrightarrow\mathcal U_E/(\mathcal U_E\cap N_{H_*/E}H_*^\times)
 \longrightarrow\bigwedge\nolimits^2_{\mathbf Z} A
 \longrightarrow\gamma_2G/\gamma_3G\longrightarrow0.                 \tag{5}
\]
首项纯属 \(\theta^2\)，因为中项为此权。该特征的普通单位 \(p\) 进格秩为一，且前述圆分单位 \(\epsilon\) 在其模 \(p\) 分量非零，故它在首项的像生成整个有限循环群。以 \(w\) 记使 \(\epsilon^{p^w}\in N_{H_*/E}H_*^\times\) 的最小非负整数，则 \(w\le a_2\)，并且
\[
  \log_p|\gamma_2G/\gamma_3G|
     =\sum_{j=2}^r(j-1)a_j-w.                                         \tag{6}
\]
这是因为中项中每对 \(i<j\) 贡献一个阶 \(p^{a_j}\) 的循环因子。在二维时，交换子的精确阶为 \(p^{a_2-w}\)。这里使用整个 \(H_*\) 的元素范数；定理四则只需在初等类域检验一次。

在二维时，对任一循环子扩张 \(D/E\subset H_*/E\)，若次数为 \(p^n\)，有可直接用于类数的下界
\[
   |\mathrm{Cl}(D)\{p\}|\ \ge\
   p^{a_1+a_2-n+\min(n,a_2-w)}.                                       \tag{7}
\]
令 \(A_D=\mathrm{Gal}(H_*/D)\)，则 \([A:A_D]=p^n\)。在二生成元格 \(\mathbf Z_p^2\to A\) 上，\(A_D\) 的原像是指数 \(p^n\) 的子格，任一基的行列式赋值为 \(n\)。故 \(\wedge^2 A_D\to\wedge^2 A\) 的像为 \(p^n\wedge^2 A\)。写 \(U=\mathrm{Gal}(T/D)\)，则 \([U,U]\) 在 \(\gamma_2G/\gamma_3G\) 中的像为其 \(p^n\) 倍。由理想范数核 \(G'/[U,U]\) 得到 (7)；范数像 \(A_D\) 的阶恰为 \(p^{a_1+a_2-n}\)。

在三维时，(6) 给 \(\log_p|\gamma_2G/\gamma_3G|\ge2a_3\)。将定理二的头两层长度换为 \(a_1+a_2+a_3\) 和 \(2a_3\)，其余各层仍按第 2 节计算，得更强的实际分裂扩张次数界
\[
                [T^{\gamma_mG}:E]\ge p^{m+a_1+a_2+3a_3}
                \qquad(m\ge4,\ p\ge5).                                \tag{8}
\]

### 4.2 三维时至少一个初层的类数额外增长【本稿推论】

设 \(A/p=V\) 是三维纯 \(\theta\)，\(m>2\)，\(H=T^{\Phi(G)}\)。对 \(p^2+p+1\) 个非分歧循环 \(p\) 次扩张 \(D/E\)，记 \(h_p(D)=|\mathrm{Cl}(D)\{p\}|\)。全体 \(D\) 都有 \(h_p(D)\ge h_p(E)\)，并且至少一个 \(D\) 满足 \(h_p(D)\ge p\,h_p(E)\)。若 \(\epsilon\in N_{H/E}H^\times\)，则全部 \(D\) 都满足后一个强界。

以平面 \(V_D\subset V\) 参数化各 \(D\)。置 \(W=G'/[G,\Phi(G)]\)，令 \(J\) 为交换子满射 \(\wedge^2V\to W\) 的核。该满射成立，因为在 \(G/[G,\Phi(G)]\) 中 \(\Phi(G)\) 中心化，交换子在 \(V\) 上交替双线性。由 (3)，\(\dim W\ge2\)，因为单位范数障碍纯属 \(\theta^2\)，维数至多一。令 \(U\) 为 \(V_D\) 在 \(G\) 的原像。由第 3 节的范数核公式，\(\ker(N_{D/E}:\mathrm{Cl}(D)\{p\}\to A)\) 满射到
\[
               \frac{\wedge^2 V}{J+\wedge^2 V_D}.
\]
这个商是纯 \(\theta^2\) 的初等阿贝尔群。若 \(J=0\)，对每个 \(D\) 商维数均为二。若 \(J\) 为线，由三维空间的每个非零二向量都是可分解的，有唯一平面 \(V_{D_0}\) 使 \(\wedge^2 V_{D_0}=J\)。具体地，任取生成元 \(z\in J\)，该平面就是 \(\{v\in V:v\wedge z=0\}\)。对 \(D_0\) 商维数为二，对其它 \(D\) 为一。乘上范数像 \(h_p(E)/p\) 即得不等式。最后，(3) 的首项同样由 \(\epsilon\) 的像生成，故给定的范数条件等价于 \(\dim W=3\)，也即 \(J=0\)。在一维障碍分支，唯一性只指上述交换子商所指定的平面；其它初层仍可能因更深的类而达到强界。

## 5. 对剩余费马谱的应用

取秩六、所有奇权圆分单位杯积消失的第二情形候选，记其奇权参数为 \(d\)，实特征为 \(\theta=\omega^{1-d}\)。C 型只有这一实权，维数三，且 \(p>2^{31}\) 时 \(m\ge11\)。因而该型迫使指定的**全实底域** \(E\) 有无限普通非分歧塔，同时有 (2) 的有限野素分裂扩张。已有的奇特征三生成元定理给另一个以 CM 子域 \(F=K^{\ker\omega^d}\) 为底的无限分裂塔。若 \(F\ne K\)，其类群仅有奇权 \(d\)：实权 \(1-d\) 在 \(\ker\omega^d\) 上限制为非平凡的 \(\omega\)。于是两个塔延拓到 \(K\) 后线性无交。事实上各原扩张都与相应的素于 \(p\) 次基变换无交；两个 pro-\(p\) 塔若有非平凡共同正规子扩张，则必有共同的初等阿贝尔商。而两者的 Frattini 商分别只有权 \(1-d\) 和 \(d\)，一偶一奇，互不相交。[秩六候选谱](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [奇三生成元塔](FERMAT_THREE_GENERATORS_IN_ONE_ODD_CHARACTER_AND_THE_SPLIT_CLASS_TOWER.md)

A 型的 \(E\) 只有二维的 \(\theta\) 分量。D 型也如此，只要 \([K:E]>2\)：另一实权 \(1+d\) 在 \(\ker\omega^{1-d}\) 上限制为 \(\omega^2\)，此时非平凡。当 \(p\equiv1\bmod3\) 时，A、D 均有 \(d\equiv1\bmod3\)，所以 \([K:E]\ge6\)，两型都满足定理三的假设。因而任取一个确定的非分歧循环 \(p\) 次初层，普通 \(p\) 类数与底层的比较就决定这个实域的普通塔是否已在第一层停止。若比较值在不同初层互相冲突，即可排除候选。在此还没有针对所有候选指数算出这些值。该检验使用的非分歧初层和第三圆分单位给出的分歧扩张各有自己的范数条件。[分歧扩张中的主化与单位范数](FERMAT_CYCLIC_DEGREE_P_CLASS_AND_S_UNIT_NORM_DEFECTS.md)

### 5.1 D 型在最大实子域中必有混合权的 Heisenberg 扩张【本稿推论】

改以 \(E_+=K^+\) 为底，记 \(\Delta_+=\operatorname{Gal}(E_+/\mathbf Q)\)，\(G_+\) 为普通非分歧塔群。D 型的 \(V=G_+/\Phi(G_+)\) 有两份 \(\theta=\omega^{1-d}\) 和一份 \(\eta=\omega^{1+d}\)，这些特征互异且非平凡。令 \(\psi=\theta\eta=\omega^2\)。则 \(E_+\) 必有处处非分歧的 \(U_3(\mathbf F_p)\) 扩张，其阿贝尔化在 \(\theta,\eta\) 上各一维，中心在忠实特征 \(\psi\) 上一维。此扩张对 \(\mathbf Q\) 正规，且 \(p\) 上素完全分裂。这个结论包括 \(\ker\theta\) 仅含复共轭的情形。

事实上 \(W=G_+'/[G_+,\Phi(G_+)]\) 是 \(\wedge^2V\) 的商。由 (3) 在 \(\psi\) 权上的维数，\(\dim W^\psi\ge2-1=1\)：\(\wedge^2V\) 的该权由两个混合交换子产生，而单位在该权只有一维。因此选取一个到 \(\mathbf F_p(\psi)\) 的等变线性泛函，在群 \(G_+/[G_+,\Phi(G_+)]\) 的中心导群 \(W\) 中杀去该泛函的核。所得群 \(B\) 的导群是 \(\psi\) 线，位于中心。其 \(p\) 次幂群是 \(G_+^{\rm ab}\) 的等变商，只含 \(\theta,\eta\)，因为类二群交换子的幂指数为 \(p\)，且 \(p\) 为奇数。由于 \(\psi\) 与两者都不同，可再除去 \(B^p\)，中心导群仍保留。

所得幂指数 \(p\) 的群在 \(V\) 上诱导非零交替形式，形式只在 \(\theta,\eta\) 之间配对，因为 \(\theta^2\ne\psi\)。其根基为 \(\theta\) 平面中的一条线。这条线在群中的原像是中心初等阿贝尔群，按素于 \(p\) 阶的 \(\Delta_+\) 分解为该 \(\theta\) 线与 \(\psi\) 导群的直和。杀去中心的 \(\theta\) 线就得到所述 Heisenberg 商。驯惯性对其阿贝尔化与中心均无不动点，所以野素 Frobenius 为一。

同一论证也适用于 B 型的两个不同实权 \(\theta=\omega^{1-d},\eta=\omega^{1-t}\)，各一维。当 \(d+t\equiv2\bmod(p-1)\) 时 \(\psi=1\)，且 \(\wedge^2V\) 为一条平凡特征线。由于 \(E_+\) 的普通单位 \(p\) 进格没有平凡分量，(3) 给出 \(W\simeq\mathbf F_p\)。仍有对 \(\mathbf Q\) 正规的普通非分歧 Heisenberg 扩张；这时野素 Frobenius 可落在平凡特征的中心，上述证明只给出它在阿贝尔化中消失。D 型和这一 B 子型的普通塔因而都越过其阿贝尔第一层。更高层的有限性与假想费马点的相容性仍待决定。

在三循环 D 型中，这个扩张与第三权射线塔的合成可以精确算出。取上述 \(H/E_+\)，令 \(F=K^{\Delta[3]}\)，\(M_n/F\) 为第三权射线塔的 \(p^n\) 次层。域 \(HK/F\) 对 \(F\) 正规，野素的分歧指数为三；\(M_n/F\) 在野素处全分歧且次数为 \(p^n\)。故 \(HK\cap M_n=F\)，从而 \(\mathrm{Gal}(HKM_n/M_n)=\mathrm{Gal}(HK/F)\) 对各层不变。这个群是 \(U_3\rtimes C_3\)。杀去驯补群及其共轭以取最大 \(p\) 商时，\(\eta,\psi\) 在 \(C_3\) 上均非平凡，\(\theta\) 在其上平凡（\(d\equiv1\bmod3\)）。中心的 \(\psi\) 及阿贝尔化的 \(\eta\) 因此消失，剩一个 \(\theta\) 的循环 \(p\) 商。这个商的域在每一层都由 \(F\) 的同一非分歧循环 \(p\) 次域延拓得到。因此拿这个具体的无分歧扩张去检验射线塔稳定性，只会重复得到底层的类；要推翻稳定分支需要在更高层产生新的相对类。[第三权塔逐层的主化与稳定公式](FERMAT_STABILIZATION_OF_THE_THIRD_RAY_TOWER_FROM_ONE_MISSING_WEIGHT.md)
