# 三条原余因子的全局范数与反射指标对

设 \(p\ge5\) 为素数，\(K=\mathbf Q(\zeta_p)\)，\(\Delta=\operatorname{Gal}(K/\mathbf Q)\)，\(g=(p-1)/2\)，\(\lambda=1-\zeta_p\)。取 \(C\) 为实子域的圆分单位群，置
\[
 L=K(\sqrt[p]{\zeta_p},\sqrt[p]{C}),\qquad L'=L(\sqrt[p]{p}).
\]
在第二情形写 \(p\mid c,\ s_a^p=b+c,\ s_b^p=a+c,\ s_c^p=p(a+b)\)，\(R_i=-i/s_i>0\)，\(i=a,b,c\)。前稿定理 2.6 给出一类指数，在这类指数上 \(R_c\) 的每个素因子在 \(L\) 完全分裂，\(R_aR_b\) 的每个素因子在 \(L'\) 完全分裂。它包括全部单不规则指标指数。本稿计算这些**整数本身**的范数障碍，保留每颗素的原重数。域的计算对所有 \(p\) 成立，应用到 \(R_i\) 时才需要相应的分裂输入。[三条原边的分裂定理](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#26-三条原边的共同分裂域与有理整数判据)

## 1. 哪些权会留下有理数的范数障碍

写 \(I=\{2,4,\ldots,p-3\}\)，\(J=\{k\in I:p\mid\operatorname{num}(B_k)\}\)。在 \(K^\times/K^{\times p}\) 中取
\[
 [U_k]=\sum_{j\in\mathbf F_p^\times/\{\pm1\}}j^{-k}[2-\zeta_p^j-\zeta_p^{-j}],
 \quad B=\{w\in J:[U_w]\ne0\},\quad A=(I\setminus J)\cup B .
\]
这些 \(U_k\) 的类由圆分单位代表，因为指数和为零模 \(p\)。实际开根只取这样的单位代表。它们生成圆分单位的全局像。各 \(k\in I\setminus J\) 在 \(K_\lambda\) 非零，各 \(w\in B\) 在 \(K_\lambda\) 已是 \(p\) 次方。这由偶权局部单位空间为一维及其首项 \(B_k/(k\,k!)\) 得到。定义无序对集合
\[
 \mathcal P=\{\{k,l\}\subset A:k<l,\ k+l=p+1,\ 
                   \{k,l\}\cap B\ne\varnothing\},\qquad u=|\mathcal P| .
                                                        \tag{1}
\]
每个权最多出现一次，故 \(u\le |B|\)。自反射的权不产生一对。允许某个不规则权的圆分单位已经在全局消失。[圆分单位的特征与首项](AUXILIARY_CHARACTER_COVERAGE.md) · [局部开根与全局存活的区别，定理 2.2](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#22-消去全部未知范数比由指数指定余因子的分裂域)

对 \(E=L,L'\)，定义 \(\mathcal K(E/K)\) 为处处局部范数的底域元素模实际元素范数 \(N_{E/K}E^\times\)。令 \(\mathcal K_{\mathbf Q}(E/K)\) 为其中可由有理数代表的子群。则
\[
          \mathcal K_{\mathbf Q}(E/K)=\mathcal K(E/K)^\Delta
                       \simeq(\mathbf Z/p)^u .                       \tag{2}
\]
这里的维数是精确值。证明如下。记 \(V=\operatorname{Gal}(E/K)\)，\(D\subset V\) 为 \(\lambda\) 处分解群。因为 \(V\) 阿贝尔，\(D\) 与上方素的选择无关。扩张只在 \(\lambda\) 可能分歧，其余分解群均循环。Tate 的范数定理及有限阿贝尔群的三阶上同调公式，经对偶给出自然的 \(\Delta\)-等变同构
\[
              \mathcal K(E/K)\simeq \bigwedge^2 V/\bigwedge^2 D.      \tag{3}
\]
同构右侧用通常的 \(\Delta\) 作用，无额外的单位根扭曲。Kummer 配对自身已有一次扭曲，故 \(V\) 中与 \(U_k\) 对偶的权为 \(1-k\bmod (p-1)\)，与 \(\zeta_p,p\) 对偶的权分别为 \(0,1\)。这些线两两不同。\(D\) 含全部正则权的对偶线以及已加入的 \(\zeta_p,p\) 两种对偶线，缺少的恰为 \(B\) 的对偶线。这里 \(\zeta_p\) 在当地不能开根，而 \(p\) 的 \(\lambda\) 赋值为 \(p-1\)。[Tate 定理及外平方公式，Frei–Loughran–Newton 定理 6.1、引理 6.4](https://pure.manchester.ac.uk/ws/portalfiles/portal/55657924/HNP.pdf#page=35)

在 (3) 取权零。两个单位权须有 \(k+l=p+1\)，且至少一个不在 \(D\)。权零线只出现一次。新添的权一线只可能同 \(U_2\) 的对偶线配对，而 \(2\) 正则，两者均在 \(D\)。故双方恰由 (1) 计数。最后，对任何不变类 \([x]\)，\(N_{K/\mathbf Q}x\) 仍处处为局部范数，其类为 \((p-1)[x]\)。由 (3) 全群指数整除 \(p\)，故所有不变类有有理代表。这证明 (2)。

## 2. 用全部原重数判定一个全局范数

对 \(E=L,L'\)，存在唯一最大的扩张 \(T_E/E\)，满足它是处处不分歧的阿贝尔 \(p\) 扩张，\(T_E/\mathbf Q\) 正规，且 \(\operatorname{Gal}(T_E/E)\) 在 \(\operatorname{Gal}(T_E/\mathbf Q)\) 中居中。记该中心子群为 \(Z_E\)。有
\[
       Z_E\simeq(\mathbf Z/p)^u .
\]
当正有理数 \(m\) 的分子分母均只含在 \(E\) 完全分裂的素时，每颗这样的素 \(\ell\) 在 \(T_E/\mathbf Q\) 的算术 Frobenius 是一个与上方选择无关的元素 \(z_E(\ell)\in Z_E\)。用加法记群运算，有
\[
 m\in N_{E/K}E^\times
       \quad\Longleftrightarrow\quad
                 \sum_{\ell}v_\ell(m)\,z_E(\ell)=0.                  \tag{4}
\]
每个 \(z\in Z_E\) 都由无穷多在 \(E\) 完全分裂的有理素取得。尤其当 \(u>0\) 时，能否成为全局范数确实会随整个素因子乘积变化。

**从理想到元素。** 写 \(\Gamma=\operatorname{Gal}(E/\mathbf Q)\)，\(C_E=\mathrm{Cl}(E)\)，\(C_{E,\Gamma}=C_E/\langle\sigma c-c\rangle\)。Hilbert 类域给 \(Z_E=C_{E,\Gamma}\{p\}\)。对上述 \(m\)，每颗 \(\ell\) 任选一颗 \(E\) 素，按 \(v_\ell(m)\) 组成分式理想 \(\mathfrak I\)。其绝对范数是 \((m)\)，它在余不变量中的类不依赖选择。理想绝对范数的核恰由 \(\sigma\mathfrak a/\mathfrak a\) 生成，因为在每颗有理素上，全部上方素有同一剩余次数，核由重数和为零的向量组成。因此 \([\mathfrak I]=0\) 于 \(C_{E,\Gamma}\) 当且仅当 \(m=N_{E/\mathbf Q}y\) 对某 \(y\in E^\times\) 成立，绝对范数为正用到了 \(E\) 全虚。[Hilbert 类域与理想的 Artin 对应](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=13)

若 \(m=N_{E/K}y\)，则 \(m^{p-1}=N_{E/\mathbf Q}y\)，其理想类的 \(p\) 部分为零。反之，若 \(p\) 部分为零，取与 \(p\) 互素的正整数 \(t\) 杀掉 \([\mathfrak I]\)，得到 \(m^t=N_{E/\mathbf Q}y\)。绝对范数也是 \(E/K\) 的元素范数，因可先对 \(\Delta\) 的一组提升取共轭乘积，再取 \(E/K\) 范数。\(m^{[E:K]}=N_{E/K}m\)，由 Bézout 等式即得 \(m\in N_{E/K}E^\times\)。这证明 (4) 的等价式。

**为何得到整个障碍群。** 上述每个 \(m\) 在 \(\lambda\) 之外均为当地范数。分裂处可任取元素，不分歧处每个单位是范数。\(E/K\) 阿贝尔，主元的局部 Artin 元之积为一，遂补足唯一的 \(\lambda\) 处。Chebotarev 定理应用于 \(T_E/\mathbf Q\) 的中心元素，给出每个 \(z\in Z_E\) 的无穷多分裂素代表。还需说明 (2) 中每个不变类均有这类支撑。取一个处处局部范数 \(x\in K^\times\) 代表该类，选取局部原像组成伊代尔，其分式理想 \(\mathfrak A\) 有 \(N_{E/K}\mathfrak A=(x)\)。在 \(\mathfrak A\) 的同一普通理想类中，选一颗位于对 \(E\) 完全分裂的有理素 \(\ell\) 上方的一次素 \(\mathfrak P\)。这是在 \(E\) 的 Hilbert 类域对 \(\mathbf Q\) 的正规扩张中，对给定理想类的共轭类应用 Chebotarev，并选一个给出该类的上方标记。写 \(\mathfrak P/\mathfrak A=(y)\)。则 \(xN_{E/K}y\) 生成 \(K\) 中 \(\ell\) 上方的一次素，故它到 \(\mathbf Q\) 的范数恰为 \(\ell\)。这给出 \([\ell]=(p-1)[x]\)，足以取遍不变部分。于是全分裂素生成的正有理数群以同一个核分别映满 \(Z_E\) 和 (2)，得所述群阶与指数。

## 3. 每一坐标在一个 \(p^3\) 次扩张内读取

对 \(\{k,l\}\in\mathcal P\) 取
\[
 P=K(\sqrt[p]{U_k},\sqrt[p]{U_l}).
\]
对这个小域重复前两节的证明，仍只在 \(\lambda\) 可能分歧，而局部分解群维数至多一。故 \([P:K]=p^2,\ [T_P:P]=p\)。进一步，\(\operatorname{Gal}(T_P/K)\) 同构于 \(\mathbf F_p\) 上三阶上单位三角矩阵群，其中心就是 \(\operatorname{Gal}(T_P/P)\)。

证明。令 \(\widetilde V=\operatorname{Gal}(T_P/K)\)。它是一个中心扩张，商的两个权为 \(s, -s\)，互异且均非零。阶数素于 \(p\) 的 \(\Delta\) 可以取补群作用。若 \(\widetilde V\) 阿贝尔，平均幂等元将其分成不变部分与增广部分，不变部分恰为阶 \(p\) 的核。因此 \(T_P\) 含一个对 \(K\) 为 \(p\) 次、对 \(\mathbf Q\) 为阿贝尔、只在 \(p\) 可能分歧的扩张。按 Kronecker–Weber，这个域必须是 \(K(\zeta_{p^2})\)。但在 \(\lambda\) 处，\(P\) 的当地根式空间只有非平凡偶权，局部次数至多 \(p\)。加入 \(\sqrt[p]{\zeta_p}\) 后当地次数再乘 \(p\)，且合成在当地全分歧。确实，若有一个不分歧次数 \(p\) 子域，其分解群商的 \(\Delta\) 作用必平凡，因为剩余域扩张的 Galois 群交换。对偶的根式只能是权一线 \([\zeta_p]\)，这条圆分线已知全分歧。这与 \(T_P/P\) 不分歧矛盾。[Kronecker–Weber 定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=58)

所以 \(\widetilde V\) 非阿贝尔，交换子群就是这个阶 \(p\) 的中心。因 \(p\) 为奇数，中心交换子公式使 \(x\mapsto x^p\) 诱导从商到中心的同态。它 \(\Delta\)-等变，而商无权零，故恒零。选取两个商基的提升及其交换子即得上述矩阵群。若 \(k\in B\)，令 \(E_l=K(\sqrt[p]{U_l})\)。这时 \(P/E_l\) 是处处不分歧扩张的基变换，\(T_P/P\) 亦不分歧。因此 \(T_P/E_l\) 处处不分歧，其群为 \(C_p^2\)。对分裂于 \(P\) 的有理素，中心值也可在这个**单根式域 \(E_l\) 的普通理想类群**中按 Artin 映射读取。

在同一代数闭包内有
\[
           T_L=L\prod_{\{k,l\}\in\mathcal P}T_P,\qquad
           T_{L'}=L'T_L .                                             \tag{5}
\]
两式中每个 \(T_P\) 只增加一条独立中心线。事实上 \(T_P\cap E=P\) 对 \(E=L,L'\) 均成立，因为 \(E/K\) 阿贝尔，矩阵群的最大阿贝尔商对应 \(P\)。合成对 \(E\) 不分歧，且其对 \(E\) 的群嵌入各个中心的乘积，在对 \(\mathbf Q\) 的群中居中。为见各线独立，在合成域任选 \(V=\operatorname{Gal}(E/K)\) 的两条对应基向量的提升，取交换子。在指定的 \(T_P\) 上，它是中心生成元。在其他每个 \(T_{P'}\) 上，两个向量投影到 \(P'/K\) 都为零，因为 (1) 的各对互不相交，故交换子为一。于是合成域对 \(E\) 的次数为 \(p^u\)，由第二节的最大性及群阶得 (5)。这也使 \(Z_L,Z_{L'}\) 经限制识别为同一群。

**降到绝对次数 \(p\) 的类群。** 仍取 \(k\in B\)。在 \(\operatorname{Gal}(T_P/\mathbf Q)\) 选一补群 \(\widetilde\Delta\)，令 \(M_l=E_l^{\widetilde\Delta}\)，所以 \([M_l:\mathbf Q]=p\)。存在处处不分歧的循环 \(p\) 次扩张 \(N_l/M_l\)。每颗在 \(P\) 完全分裂的有理素 \(\ell\)，其在 \(T_P\) 中的中心值等于 \(M_l\) 中**任意一颗** \(\ell\) 上方素在 \(N_l/M_l\) 的 Artin 元。

事实上 \(D_l=\operatorname{Gal}(T_P/E_l)\) 在补群作用下分成中心线 \(Z\) 与一条非零权线 \(W\)。取 \(N_l=T_P^{W\widetilde\Delta}\)。因 \(D_l\) 阿贝尔且 \(\widetilde\Delta\) 平凡作用于 \(D_l/W\)，子群 \(W\widetilde\Delta\) 在 \(D_l\widetilde\Delta\) 中正规，商为 \(Z\)。又 \(N_l E_l/E_l\) 不分歧，\([E_l:M_l]=p-1\)。若 \(N_l/M_l\) 在某处有分歧指数 \(p\)，塔的分歧指数公式会使 \(p\mid [E_{l,\mathfrak P}:M_{l,\mathfrak p}]\)，矛盾。无限处也无奇次分歧。分裂素的所有剩余次数均为一，且其在 \(T_P/\mathbf Q\) 中的 Frobenius 居中，故每个标记给出同一个 \(Z\) 值。特别地 \(p\mid h(M_l)\)，且 (4) 的这个坐标可用 \(M_l\) 的一个指定的普通理想类商计算。对 \(p=37\)，绝对次数只需 \(37\)。

## 4. 对原整数的推论和可检验的缺口

对定理 2.6 给出三边完全分裂的指数，用 (5) 的同一个 \(\mathbf F_p^u\) 定义
\[
 b_i=\left(\sum_{\ell\mid R_i}v_\ell(R_i)\,
          \operatorname{Frob}_\ell(T_P/\mathbf Q)\right)_{\{k,l\}\in\mathcal P}.
                                                                    \tag{6}
\]
各坐标属于对应中心，选基后写为标量。对任意整数 \(e_a,e_b,e_c\)，三边乘积 \(\prod R_i^{e_i}\) 是 \(L/K\) 的元素范数，当且仅当 \(\sum e_i b_i=0\)。对只含两侧 \(R_a,R_b\) 的乘积，把 \(L\) 换成 \(L'\) 的判据完全相同。所有这类范数都有有理数域上的等价表述。取 \(\operatorname{Gal}(E/\mathbf Q)\) 中 \(\Delta\) 的补群，令其不动域为 \(M\)。则对 \(x\in\mathbf Q^\times\)，有 \(x\in N_{E/K}E^\times\iff x\in N_{M/\mathbf Q}M^\times\)。一向由 \(KM=E\) 且线性无交。另一向先得 \(x^{p-1}=N_{E/\mathbf Q}y\)，再同 \(N_{M/\mathbf Q}x=x^{[E:K]}\) 作 Bézout 组合。

特别地，若 \(u=1\)，三条原余因子的乘积指数模 \(p\) 至少有两个独立方向给出全域的元素范数。两侧至少有一个非零方向同时是 \(L'/K\) 的范数。若 \(u=0\)，则三边逐个都是相应范数。从每个反射对删去任意一个成员，还得到对 \(K\) 次数分别为 \([L:K]/p^u,[L':K]/p^u\) 的圆分单位根式子域。在这些子域中，各条相应余因子均单独是全局范数，因 (1) 中的障碍对全部消失。

以 \(p=37\) 检查，唯一不规则权为 \(32\)，它在 \(149\) 检出，反射伙伴为 \(6\)。因此两座大域的有理范数障碍均**恰为一维**。三边只需同一座相对 \(K\) 次数 \(37^3\) 的域。删去 \(6\) 后中央、侧边分别是相对次数 \(37^{17},37^{18}\) 的单独范数。这个例子核对的是域与判据。费马指数 \(37\) 在已有覆盖内。[权 \(32\) 的有限域证书](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#22-消去全部未知范数比由指数指定余因子的分裂域)

还有一个可验证的最优性结论。由于各中心值均可由在 \(L'\) 完全分裂的有理素取得，给定三列任意中心值，都可选互异素及重数一使三列恰取这些值。将它们放入前稿第 2.7 节的整数构造，所得三元组保留三个精确线性幂和指定素处任意精度的费马等式。这只指定了部分素因子。要从 (6) 得费马矛盾，须用完整非线性整数等式限制三个**全支撑和**，并证明此限制与必要的范数或下降条件冲突。仅有 (6) 的零空间维数还推不出这一步。[指定素和重数的整数构造](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#27-在任意指定的合格素上实现原重数)

## 5. 非零坐标迫使每个小域范数原像出现特定分母

固定一对 \(\{k,l\}\)，其中 \(k\in B\)，沿用 \(P,E_l,M_l,N_l\)。设正整数 \(m\) 的素因子均在 \(P\) 完全分裂。总有 \(y\in M_l^\times\) 满足 \(N_{M_l/\mathbf Q}y=m\)。确实，\(m\) 是循环扩张 \(E_l/K\) 的处处局部范数，循环范数定理给全局原像，再用第 4 节末的互素次数论证下降。记 \(b(m)=\sum_{\ell\mid m}v_\ell(m)z_P(\ell)\)。若 \(b(m)\ne0\)，则**每个**这样的 \(y\) 都有一颗分母有理素 \(r\nmid pm\)，满足

1. \(r^{1-l}=1\bmod p\)（指数在 \(\mathbf F_p^\times\) 中解释）。
2. 在 \(K\) 中 \(r\) 上方的剩余域内，\(U_l\) 是 \(p\) 次方而 \(U_k\) 不是。对不同标记，零与非零的判断相同。
3. \(r\) 在 \(M_l\) 完全分裂，\(y\) 在其上方既有正赋值又有负赋值。

事实上可给出等式。取矩阵群中的生成元 \(X,Y,Z\)，由 \(X,Y\) 分别投影到 \(l,k\) 两条根式的对偶线，并令 \(Z=[X,Y]\)。可选提升使补群元素 \(\delta\) 按 \(X\mapsto X^t,Y\mapsto Y^{t^{-1}}\) 作用，\(t=\omega^{1-l}(\delta)\)。这是因为各自的满原像是二维初等交换群，均有唯一的指定非零权线。\(T_P/M_l\) 的群为 \(\langle Y,Z,\widetilde\Delta\rangle\)，它向 \(N_l/M_l\) 的商映射只读 \(Z\) 的指数。

对 \(r\ne p\) 选定 Frobenius \(g=X^xY^v Z^z\delta\)，将 \(M_l\) 的 \(p\) 个嵌入标为左陪集 \(X^j\langle Y,Z,\widetilde\Delta\rangle\)。由 \(Y^vX^{tj}=X^{tj}Y^v Z^{-vtj}\)，\(g\) 在这些标签上给出置换 \(j\mapsto x+tj\)，每步在商中的值为 \(z-vtj\)。每个轨道 \(O\) 对应素 \(\mathfrak p_O\mid r\)，其剩余次数 \(f_O=|O|\)，相应不分歧 Artin 值为
\[
                \rho_O=f_O z-vt\sum_{j\in O}j\pmod p .               \tag{7}
\]
若 \(t\ne1\)，以不动点 \(j_0=x/(1-t)\) 为原点求等比和，得到 \(\rho_O=f_O(z-vtj_0)\)。若 \(t=1,x\ne0\)，只有一个长度 \(p\) 的轨道，\(\rho_O=0\)。若 \(t=1,x=0\)，各轨道是单点，值为 \(z-vj\)。因此对 \(r\nmid pm\)，由 \(\sum f_O v_{\mathfrak p_O}y=v_r(m)=0\)，只有最后一种且 \(v\ne0\) 有贡献。取 \(r\) 在 \(\mathbf F_p^\times\) 的阶次幂消去 \(\delta\)，可见 \(t=1,x=0,v\ne0\) 恰给前两条剩余条件。

在 \(p\) 处，若 \(l\) 正则，\(E_l\) 及 \(M_l\) 都只有一颗 \(p\) 上素，故其赋值为零。若 \(l\in B\)，则 \(P/K\) 在 \(\lambda\) 分裂，\(P,M_l\) 各 \(p\) 上素的剩余域均为 \(\mathbf F_p\)。\(T_P/P\) 在其上的不分歧 Frobenius 因居中而在各标记相同，限制到 \(N_l/M_l\) 仍是同一值。各素对 \(y\) 的贡献总和为零。在 \(\ell\mid m\) 上，全部 \(\rho_O=z_P(\ell)\)。将主理想 \((y)\) 对 \(N_l/M_l\) 的 Artin 元写成素理想的和，得到
\[
 b(m)=\sum_{\substack{r\nmid pm\\t=1,\ x=0,\ v\ne0}}
             v\sum_{j\in\mathbf F_p} j\,v_{\mathfrak p_{r,j}}(y)
       \quad\bmod p .                                                 \tag{8}
\]
这里用 \(Z\) 识别中心与 \(\mathbf F_p\)，各 \(r\) 的标记和 Frobenius 一同选取。只有有限多项非零。若 \(b(m)\ne0\)，至少一处内和非零。在该处另有 \(\sum_jv_{\mathfrak p_{r,j}}y=0\)，故确有分母和分子同时出现。特别地，对某条 \(R_i\)，若能为每一反射对构造一个在该对规定的所有外素处均整的范数原像，就已证明整条 \(R_i\) 为大域的全局元素范数。这里的整性需要从原整数另行证明。[外平方计数和有限矩阵群轨道的复算](verify_reflected_norms_and_first_case_support.py)

## 6. 障碍为零时保留每个原标记，只用两颗辅助素

设 \(E\) 为 \(L,L'\)、第 3 节的小域 \(P\)，或由上述任意一组不同权的根式生成的正规子域，均包含 \(K\)。取正整数 \(m\)，其素因子均在 \(E\) 完全分裂。对每颗 \(\ell\mid m\)，任意指定一颗 \(E\) 素 \(\mathfrak Q_\ell\mid\ell\)。若 (4) 的和为零，可取 \(y_0\in E^\times\) 使 \(N_{E/\mathbf Q}y_0=m\)，并精确规定
\[
 (y_0)=
   \prod_{\ell\mid m}\mathfrak Q_\ell^{\,v_\ell(m)}
     \frac{\delta\mathfrak P_1}{\mathfrak P_1}
     \frac{\tau\mathfrak P_2}{\mathfrak P_2}.                         \tag{9}
\]
两颗辅助有理素可取互异、在 \(E\) 完全分裂，且避开任意指定的有限集和 \(m\)。相应类为零时略去该对分子分母。这里的 \(\delta,\tau\) 只随 \(E\) 而变。特别地，障碍为零就能按原素的**任意标记和全部重数**取得绝对范数，所用分母至多涉及两颗有理素，均只需一次。

先证明第 2 节的 \(C_{E,\Gamma}\) 完全是 \(p\) 群。设 \(V=\operatorname{Gal}(E/K)\)，在类群的非 \(p\) 部分，理想延拓和范数的合成在底域是 \([E:K]\)，在上域是 \(\sum_{\sigma\in V}\sigma\)。两式给出 \((C_E\{p'\})_V\simeq C_K\{p'\}\)，且与 \(\Delta\) 作用相容。另一方面 \((C_K)_\Delta=0\)。事实上，对应这个商的 Hilbert 类域子域在 \(\mathbf Q\) 上是循环群 \(\Delta\) 的一个中心扩张，故对 \(\mathbf Q\) 阿贝尔。它只在 \(p\) 可能分歧，由 Kronecker–Weber 及去除不分歧的导子因子，包含在某个 \(\mathbf Q(\zeta_{p^a})\) 内，在 \(p\) 全分歧。对 \(K\) 又不分歧，故它就是 \(K\)。再取 \(\Delta\) 余不变量便得到 \(C_{E,\Gamma}\{p'\}=0\)。这一步把第 2 节的有理 \(p\) 部分判据加强为绝对理想类的判据。[圆分域与 Hilbert 类域的依据](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

取 \(\delta\) 为补群的一个生成元。\(V\) 各条 \(\Delta\) 特征线只出现一次，故可取 \(\tau\in V\) 使它的各分量均非零。对 \(\delta\) 的不同特征值作插值，\(\tau\) 的 \(\delta\) 共轭张成 \(V\)。从而 \(\Gamma=\langle\delta,\tau\rangle\)。对任一 \(\Gamma\) 模 \(C_E\)，其增广作用的像是
\[
      (\delta-1)C_E+(\tau-1)C_E,
\]
这由 \((gh-1)c=(g-1)(hc)+(h-1)c\) 及逆元的同一等式得到。设 \(\mathfrak I\) 为 (9) 的原素部分。由 (4) 和上段，它在完整 \(C_{E,\Gamma}\) 中为零，故 \(-[\mathfrak I]=(\delta-1)c_1+(\tau-1)c_2\)。如第 2 节，在各 \(c_j\) 内取一颗位于完全分裂有理素上方的一次素 \(\mathfrak P_j\)。右边便是主理想，且其绝对范数为 \((m)\)。全虚性使主元的绝对范数恰为正数 \(m\)，证毕。

取 \(E=P\)，若 \(b(m)=0\)，在 (9) 中取 \(y=N_{P/M_l}y_0\)。这给 \(N_{M_l/\mathbf Q}y=m\)，而且 \(y\) 在第 5 节指定的全部外素上都是单位，因为 (9) 只用在 \(P\) 完全分裂的素。反过来，只要一份小域范数原像在 (8) 指定的全部外素上整，就有 \(b(m)=0\)。这是因为每颗外素处的总赋值为零，其上方赋值全非负时必全为零。故该整性条件与中心值为零等价，成立时还可把全部分母限于两颗能避开给定有限集的完全分裂素。对各反射对都成立时，(9) 直接在整座 \(L\) 或 \(L'\) 实现同样的原标记。
