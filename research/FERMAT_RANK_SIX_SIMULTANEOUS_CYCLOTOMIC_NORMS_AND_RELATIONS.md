# 秩六的共同圆分范数与野素理想类的关系数

设 \(p\ge37,\ k=\mathbf F_p,\ e=p-1,\ g=e/2,\ K=\mathbf Q(\zeta_p),\ \Delta=\mathrm{Gal}(K/\mathbf Q)\)。假定费马第二情形存在反例且 \(A=\mathrm{Cl}(K)/p\) 六维。写 \(r_t=\dim A^{(\omega^t)}\)，下标取模 \(e\)，\(O=\{t\text{ 奇}:r_t>0\}\)，\(J=\{d\text{ 奇}:r_{1-d}>0\}\)。四种候选谱均有 \(J\subseteq O,\ |O|\le2\)，实部维数 \(h^+=2\) 或 \(3\)，奇部维数 \(h^-=6-h^+\)。六方向定理还给每个奇目标上两圆分 \(p\)-单位的杯积为零。[六方向与杯积判据](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [四种权谱](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

## 1. 至多八个例外权

对奇数 \(3\le i\le e-1\)，令 \(\eta_i=e_{1-i}[1-\zeta_p]\)，\(\alpha_i\) 为对应的 \(\mathbf F_p\) 值 Kummer 字符，以固定的 \(\zeta_p\) 识别系数。删去这些下标中属于下列集合者：
\[
       O\ \cup\ (1-J-O)\ \cup\ -(1-J-O).                         \tag{1}
\]
所余下标集记作 \(S_0\)，\(m=|S_0|\)。因 \(J\subseteq O,\ |O|\le2\)，\(J+O\) 至多有三个不同的和。因此 \(g-9\le m\le g-1\)。

**定理【本稿推导】。** 取 \(N=K(\eta_i^{1/p}:i\in S_0)\)，则 \(H=\mathrm{Gal}(N/K)\simeq k^m\)，唯一的 \(p\) 上素全分歧。对 \(S_0\) 中任意下标以及 \(U=H^1(G_{K,\{p,\infty\}},\mu_p)\) 中任意 \(v\)，有
\[
                        \alpha_i\cup v=0\quad\text{于 }H^2_S(K,\mu_p)=A .
                                                                    \tag{2}
\]
对 \(N\) 的每个次数 \(p\) 中间域 \(L/K\)，模 \(p\) 分裂类群 \(B_L=\mathrm{Cl}(\mathcal O_L[1/p])/p\) 都有恰六个 Jordan 块，每块至少长二。这也给出检验反例的条件：若已知七个不同的 \(r_i=0\) 的奇权（\(3\le i<e\)），其各自的 \(L_i=K(\eta_i^{1/p})\) 都有一个长度一的块，则底域秩六分支矛盾。

**证明。** 对 \(i\in S_0\)，\(r_i=0\)，反射给 \(r_{1-i}=0\)。非平凡偶权 \(1-i\) 的全单位线由 \(\eta_i\) 生成，这是实单位与圆分单位的逐权指数公式，所取角色阶素于 \(p\)。特别是 \(\alpha_i\ne0\)。若其在野惯性上为零，它会给一个权 \(i\) 的普通类群商，亦矛盾。惯性上的非零特征属于互异的驯特征空间，故独立；这给出次数和全分歧性。[逐权单位指数，Greither 推论 4.15](https://www.numdam.org/item/10.5802/aif.1299.pdf) · [本稿所用的单位归一化](FERMAT_ONE_DEEP_CLASS_AND_HIGH_CUP_DETERMINANTS.md)

写 \(U_w=U^{(\omega^w)}\)。杯积到 \(A_t\) 只取 \(w=t+i\)。若 \(t\in O\)，则 \(w\) 为偶数，且 (1) 保证 \(r_w=0\)。因此 \(U_w\) 由圆分 \(p\)-单位张成，\(w=0\) 时由 \([p]\) 张成。两个圆分单位在奇目标的杯积为零。若 \(t=1-d\) 为占据的偶权，则 \(w\) 为奇数，且 (1) 保证 \(w\notin O\)。此时 \(U_w=0\)，唯一例外是 \(w=1\) 的根单位线；Steinberg 关系 \([\zeta_p^a]\cup[1-\zeta_p^a]=0\) 对各 \(a\ne0\) 消去这一线。于是 (2) 对完整的 \(U\) 成立。任一 \(L\) 对应非零线性组合 \(\alpha\)，也满足 (2)。最后一句的七个下标都避开 \(O\)，其余两组集合合计至多六个元素。[紧支撑对偶、类群范数与两层举升](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md) · [McCallum–Sharifi，圆分域上的杯积](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf)

## 2. 精确的关系空间

设 \(R=k[H]\)，\(I\) 为增广理想，\(B=B_N=\mathrm{Cl}(\mathcal O_N[1/p])/p\)，把 \(I\) 在 \(B\) 上的幂作为滤过。以下关于 \(\operatorname{Ext}\) 的公式适用于任一仅在唯一野素分歧、且该素全分歧的初等阿贝尔 \(p\) 扩张 \(N/K\)；涉及驯权时另取 \(N/\mathbf Q\) 正规，并选定驯补群。

对任何有限 \(R\)-模 \(V\)，自然地有
\[
 H^1_c(G_{K,S},V)=\operatorname{Hom}_R(B,V).                       \tag{3}
\]
这里采用无穷处的 Tate 修正。全球和野分解群在 \(V\) 上的不变量相同，都是 \(V^H\)，所以紧支撑一次类各有唯一一个在该分解群恒零的余循环代表。把它限制到 \(G_N\)，得到一个在 \(p\) 外不分歧、在野素分裂的同态，且余循环恒等式给 \(H\)-等变性。反过来，取 \(N\) 的最大初等 \(p\) 类域使野素全分裂。它在 \(K\) 上的群为 \(B\rtimes H\)，截面由选定野素的分解群给出。任一个右端同态 \(\ell\) 由 \(bh\mapsto\ell(b)\) 延为所需的严格余循环。此构造对系数模自然。

范数给 \(B/IB=A\)。由 (2)、结合律与紧支撑对偶，对任一 \(u\in A^\vee\) 都可就每个 \(i\) 选严格原函数 \(df_i=-\alpha_i\cup u\)。将它们作为 \(I/I^2\) 的独立坐标，得到 \((R/I^2)\)-余循环。对六个基向量同时用 (3) 和 Nakayama 引理，给
\[
                 B/I^2B\simeq(R/I^2)^6 .                          \tag{4}
\]
相同论证在每个次数 \(p\) 中间域给出第 1 节的块长结论。对任意一组驯齐次的六个最小生成元，写 \(P=R\otimes_k A\twoheadrightarrow B,\ K_0=\ker(P\to B)\)，则 \(K_0\subset I^2P\)。

**关系公式【本稿推导】。** 令 \(U_N=H^1(G_{N,S},\mu_p)\)。最小关系空间的对偶满足
\[
   (K_0/IK_0)^\vee=\mathrm{Ext}^1_R(B,k)
        \simeq (U/N_{N/K}U_N)^\vee .                              \tag{5}
\]
这里 \(N_{N/K}\) 为伪单位模 \(p\) 的范数。为证，取 \(k\hookrightarrow R,\ 1\mapsto\sum_{h\in H}h\)。群代数 \(R\) 是有限维 Frobenius 代数，在自身上内射。由 (3) 和系数列 \(0\to k\to R\to R/k\to0\) 的两条长正合列，\(\mathrm{Ext}^1_R(B,k)\) 正是 \(H_c^2(K,k)\to H_c^2(K,R)\) 的核。Shapiro 同构下此箭头是限制，野素全分歧保证局部项使用 \(N\) 中唯一的野素。Poitou–Tate 对偶把该核识别为 \(U_N\to U\) 的余核的对偶。第一个等号由 \(P\) 自由、\(K_0\subset IP\) 得到。所有箭头与驯共轭相容。由 \(S\)-单位 Kummer 列，\(\dim U=g+7\)，故最小关系数至多 \(g+7\)。将这个上界与 (4) 合用，可在 \(N\) 的类群中得到随 \(g\) 指数增长的维数下界。[完全交长度估计，第 4 节](FERMAT_COMPLETE_INTERSECTION_LOWER_BOUND_FOR_THE_MANY_UNIT_CLASS_FIELD.md)[算术对偶](https://www.jmilne.org/math/Books/adt.html) · [增广滤过的相关工作](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/generalized-bockstein-maps-and-massey-products/303B92F7CDE917179CC9253AAEBF2A6A)

## 3. 次数小于 \(p\) 的定量下界

写 \(C_j=\binom{m+j}{j}\)（\(j<0\) 时置零）。对 \(0\le n<p\)，\(C_n=\dim R/I^{n+1}\)，因为 \(R\) 可写成 \(m\) 个增广变量的截断多项式环，每个变量的 \(p\) 次幂为零。设 \(\rho=\dim U/N_{N/K}U_N\)，则
\[
 \dim B/I^{n+1}B\ge 6C_n-\rho C_{n-2}.                             \tag{6}
\]
这来自 \(K_0\subset I^2P\)：每个关系在该商的全部倍数所张空间维数至多 \(C_{n-2}\)。

保留 \(P\) 的奇首权生成元、把偶首权生成元投到零，得到 \(B\) 的另一商。在其自由模中，所有增广变量的首权均为奇数，故二次分次全为奇权。于是一个偶权关系在该商自由模中的像必须落入 \(I^3P^-\)；此处 \(P^-\) 表示由奇首权生成的自由直和。由 (5)，奇、偶最小关系个数分别至多 \(h^-+1,\ g+h^+\)。因此也有
\[
 \dim B/I^{n+1}B\ge h^- C_n-(h^-+1) C_{n-2}-(g+h^+)C_{n-3}.       \tag{7}
\]
这一步可选驯齐次的关系代表，因为 \(|\Delta|=e\) 在 \(k\) 中可逆。例如取 \(m\ge64,\ n=\lfloor m^{2/3}/2\rfloor\)；由 \(g\le m+9\)，\(3\le h^-\le4,\ h^+\le3\)，及 \(C_{n-j}/C_n\le(n/m)^j\)（\(j>n\) 时比值为零），式 (7) 的右端至少为 \(2 C_n\)。所有这些类都在同一个指定扩张内。其次数随 \(p\) 增长，这些下界本身尚未与类数上界冲突。

## 4. 驯固定域中的二次分次与唯一野素

令 \(E=N^{\Delta_0}\)，其中 \(\Delta_0\) 为一个驯补群。此处 \(N/\mathbf Q\) 在 \(p\) 全分歧。故 \(E\) 有唯一的 \(p\) 上素 \(\mathfrak P\)，剩余次数一。素于 \(p\) 的范数与延拓给 \(B_E=B^{\Delta_0}\)。对每个占据的偶权 \(t\)，令 \(n_t\) 为 \(S_0\) 中满足 \(i+j=-t\bmod e\) 的无序对数，允许 \(i=j\)。则
\[
 \dim\big(I^2B/I^3B\big)^{\Delta_0}
       \ \ge\ \sum_{t\ \mathrm{even}}r_t n_t-\varepsilon,\qquad
 \varepsilon=\begin{cases}
 0,&[\mathfrak P]\in p\,\mathrm{Cl}(E),\\
 1,&[\mathfrak P]\notin p\,\mathrm{Cl}(E).
 \end{cases}                                                       \tag{8}
\]
事实上 \(I^2P/I^3P\) 的平凡驯权由满足 \(t+i+j=0\) 的二次单项式计数。因 \(IK_0\subset I^3P\)，损失空间是 \(K_0/IK_0\) 的商。在平凡驯权上，(5) 把后者的维数识别为 \(\langle[p]\rangle=U^\Delta\) 模伪单位范数的余维。素于 \(p\) 的限制与核限制将 \(U_N^\Delta\) 与 \(U_E\) 识别，取范数时与 \(E/\mathbf Q\) 相容：\(N=EK,\ E\cap K=\mathbf Q\)，在 \(E\) 中的元素上可直接逐共轭相乘。若 \(x\in E^\times\) 在 \(p\) 外的赋值全为 \(p\) 的倍数，其范数的 \(p\) 赋值为 \(v_{\mathfrak P}(x)\)。存在该值素于 \(p\) 的 \(x\)，恰等价于 \([\mathfrak P]\in p\,\mathrm{Cl}(E)\)。此即 (8)，且在 \(\varepsilon=0\) 时式中维数恰等于右侧，因为它已达到自由模的上界。若 \(\varepsilon=1\)，该关系也可能在更深层首次出现。

从全体 \(g\) 个奇剩余类出发，删去至多九个。对每个 \(t\)，对合 \(i\mapsto-t-i\) 在其两端都幸存的元素至少 \(g-18\) 个，故 \(n_t\ge\max(0,\lceil(g-18)/2\rceil)\)。特别地
\[
     \dim B_E\ \ge\ h^+\left\lceil (g-18)/2\right\rceil-1 .
\]
该固定域的野素理想类同时控制平凡权的最小关系数和二次分次容许的最大损失。本式针对 (1) 的野素全分歧子域；在更大的全挠点域使用末层判据时，仍需逐域核对范数与主化。[各普通商的末层对偶与完全根式域](FERMAT_TERMINAL_FROBENIUS_POLYNOMIAL_AT_CLASS_RANK_SIX.md)
