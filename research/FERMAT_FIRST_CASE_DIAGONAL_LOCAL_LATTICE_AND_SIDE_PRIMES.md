# 第一情形对角分支的局部整格与实际侧素

设 \(p\ge11\)，\(a^p+b^p+c^p=0\) 为本原非零第一情形整数解，\(a\equiv b\bmod p\)，\(h=v_p(a-b)\)。若 \(a=b\) 则 \((c/a)^p=-2\) 的 2 进赋值不可能，故 \(h\) 有限。记 \(g=(p-1)/2,\ e=p-1\)。在 \(C:y^2=1-4w^p\) 上取无穷远点 \(O\)、\(L=[(0,1)-O]\) 及 \(D_i=[P_i-O]\)，其中对循环排列 \((i,j,k)\) 取 \(P_i=(jk/i^2,(j^p-k^p)/i^p)\)。以下两条定理均为本稿推导。

## 1. 有理点群的头两级

第一情形的 Wieferich 条件给 \(\kappa^p=4,\ \kappa\in\mathbf Q_p\)。取 \(x=\kappa w,\ \delta^2=\zeta_p-1,\ E=\mathbf Q_p(\delta)\)，并取良模型 \(x=1+\delta^2 X,\ y=\delta^pY\)。约化为 \(Y^2=X-X^p\)。写 \(J_t\) 为 \(J(E)\) 在单位元的第 \(t\) 个形式邻域，\(A_t=J_t\cap J(\mathbf Q_p)\)。剩余 Jacobian 的 \(p\) 秩为零，故 \(J(\mathbf Q_p)/A_1\) 的阶素于 \(p\)。[模型、尖点及其截断原函数](FERMAT_FIRST_CASE_CUSP_TRANSLATES_AT_NEGATIVE_PRIMES.md)

**引理。** \(A_1=\langle L\rangle\oplus A_3\)。若 \(R\in A_t\setminus A_{t+1}\)，\(t\ge3\)，则对 \(n\ge0\)
\[
 R\in p^nJ(E)\quad\Longleftrightarrow\quad R\in p^nJ(\mathbf Q_p)
 \quad\Longleftrightarrow\quad t\ge 2en+3.                         \tag{1}
\]

为计算前两个分次，在 \(E\) 加不分歧二次扩张得 \(E'\)。它在基域的不分歧二次扩张上是次数 \(2e\) 的驯分歧 Galois 扩张。事实上 \(\zeta\mapsto\zeta^b\) 的提升把 \(\delta\) 送至 \(u_b\delta\)，\(u_b^2=(\zeta^b-1)/(\zeta-1)\)；此单位的剩余 \(b\) 在 \(\mathbf F_{p^2}\) 有平方根，Hensel 引理给两个提升。其 \(\bar u_b\) 遍历 \(\mu_{2e}\)，这些自同构固定剩余域。良模型的不变微分整基为
\[
 \eta_j=X^{g-j}dX/Y=\delta^{2j-1}(x-1)^{g-j}dx/y,\qquad 1\le j\le g.
\]
对有理点 \(R\in A_t\)，以 \(\eta_j\) 配对其模 \(\delta^{t+1}\) 的切向量，所得是 \((\delta^t)/(\delta^{t+1})\) 中的元素。左侧由惯性作用成 \(\bar u_b^t\) 倍，右侧的有理点固定且微分变成 \(u_b^{2j-1}\) 倍。因此非零坐标必有 \(t\equiv2j-1\bmod 2e\)。原 \(E\) 的剩余域为 \(\mathbf F_p\)，故 \(A_1/A_2\) 至多一维，\(A_2/A_3=0\)。无穷远参数 \(z=Y/X^{g+1}\) 在 \(Q_+=(0,1)\) 的值为 \((-1)^{g+1}\delta\)，\(\eta_1\) 在无穷远不消失，故 \(L\) 在首分次非零。又 \(\operatorname{div}(1-y)=pQ_+-pO\)，于是 \(L\) 的阶为 \(p\)，得直和分解。

深度 \(t>2\) 时形式对数把 \(J_t\) 等距同构到 \(\delta^t\mathcal O_E^g\)。具体地，在整形式参数中取不变微分原函数，每次总次数 \(k\) 的项分母至多为 \(k\)；对 \(k\ge2\)，\((k-1)t>2e\,v_p(k)\)。首项为可逆整矩阵，高次项严格压缩，用逐次逼近得所述同构。若 \(R\) 在有理群中可除，原像仍在 \(A_1\)，且 \(p^nA_1=p^nA_3\) 对 \(n\ge1\) 成立，给 (1) 的必要性。反过来，在所列深度可以将对数除以 \(p^n\)，留在 \(J_3\) 的对数格。所得深层原像也有理：在 \(E'\) 的同一邻域中原像唯一，群作用保持该邻域，因而其固定性随 \(R\) 下降。若起初只有 \(E\) 上的原像，取域迹再用 \(([E:\mathbf Q_p],p)=1\) 的 Bézout 等式即有有理原像。这也证明 \(J(\mathbf Q_p)\) 的 \(p\) 初等挠部恰为 \(\langle L\rangle\)，且无更高阶 \(p\) 挠。

## 2. 三个自由方向的精确指数

**定理一。** 设 \(n\ge1\) 且 \(u_a,u_b,u_c,k\in\mathbf Z\)。有
\[
\begin{split}
 \sum_i u_iD_i+kL\ \in p^nJ(\mathbf Q_p)\quad\Longleftrightarrow\quad
 &p^n\mid u_a-u_b,\quad p^n\mid p^{h-1}u_b,\\
 &p^n\mid p^h u_c,\quad p\mid k.                                     \tag{2}
\end{split}
\]
特别地，\(S=D_a+D_b\) 可除的最高整幂为 \(p^{h-1}\)，而 \(D_c\) 为 \(p^h\)。在 \(p\) 进完备化除去挠点后，三个商点所生成格在其饱和格中的初等因子为 \(1,p^{h-1},p^h\)。

**两个局部参数。** 在 \(a/b=1\bmod p\) 时 \(\bar c/\bar b=-2\)，\(\bar y_a=3,\ \bar y_b=-3\)。\(P_a\) 与对合像 \(\iota P_b\) 同在良模型的无穷远盘。两者的 \(x\) 坐标之差为 \(\kappa(c/b)((a/b)^{-2}-a/b)\)，赋值恰为 \(h\)，因为 \(3\) 是单位。又 \(v_p(y_a+y_b)\ge h+1\)，这是在两个分母通分后用 \(a^p\equiv b^p\bmod p^{h+1}\) 得到的。对二者的 \(z/\delta=y/(x-1)^{g+1}\) 作差，其中 \(x-1\equiv-9\bmod p\)，且 \(g+1\) 为单位。因此两参数之差的 \(\delta\) 赋值恰为 \(2eh+1\)。Abel 映射在无穷远由 \(\eta_1\) 检出非零切向量。对同盘的两个参数作形式幂级数差，除以参数差后的首项仍是单位，故 \(S=[P_a-\iota P_b]\) 有相同的精确形式深度。

对第三项令 \(W=(x,y)=(1,0)\)，\(T_W=[W-O]\) 是有理于 \(\mathbf Q_p\) 的二阶类。由 \(v_p(y_c)=h+1,\ v_p(x_c-1)=2h+1\)，点 \(P_c,W\) 同在 \((X,Y)=(0,0)\) 盘，\(Y\) 为整参数，\(\eta_g=dX/Y\) 在此为单位倍的 \(dY\)。故 \(D_c-T_W\) 具有精确形式深度 \(2eh+p-2\)。由 (1)，可在深层形式群唯一地写
\[
 S=p^{h-1}U,\qquad D_c-T_W=p^h V,\qquad
 U\in A_{2e+1}\setminus A_{2e+2},\quad
 V\in A_{p-2}\setminus A_{p-1}.                                      \tag{3}
\]
特别 \(U\notin pJ(\mathbf Q_p)\)，尽管它在深层形式群内。

**校验饱和格。** \(D_a,L,V,U\) 模 \(pJ(\mathbf Q_p)\) 线性无关。对落在 \(pJ(\mathbf Q_p)\) 的组合使用 \(\eta_1,\eta_2\) 的次数小于 \(p\) 的整截断原函数。它们是 \(J_1\to\delta\mathcal O_E/\delta^p\) 的群同态，消去 \(pJ_1\)。在 \(\delta,\delta^3\) 的相应首项，\(U,V\) 均无贡献；以 \(Q_+\) 的首项为一归一化，\(D_a,L\) 给两列 \((3^{-1},3^{-3})\) 与 \((1,1)\)，行列式非零。消去这两项后，\(V\) 在深度 \(p-2\) 的切向量非零，由第 1 节的权重计算只许 \(\eta_g\) 检出。它的截断原函数在此深度等于该非零线性值，\(U\) 则在该截断下为零。最后 \(U\) 的系数由 (1) 消去。以上证明了所称独立性。

对 \(S\) 的停止层还有一个在 \(\mathbf Q_p\) 上的检验。在 \(y\equiv3,\ x\equiv-8\bmod p\) 的光滑圆盘中，\(w\) 是整参数；\(\omega_*=(1-\kappa w)^{g-1}dw/y\) 的系数是单位。在 \(P_a,\iota P_b\) 间积分，对数的此坐标遂有精确赋值 \(h\)，因为 \(w\) 参数差有赋值 \(h\)，高阶积分项的赋值更大。其他整微分的积分全属 \(p^h\mathbf Z_p\)。原模型的对数格由唯一条件 \(\omega_*(v)=0\bmod p\) 截出，故 \(S\) 在 \(h-1\) 层可除、在第 \(h\) 层停止，与 (3) 相符。[整对数格定理，第 2 节](FERMAT_EXACT_WILD_DEPTHS_AT_THE_THREE_CUSPS.md)

有理局部群的 \(p\) 进完备化是有限秩自由 \(\mathbf Z_p\) 模与 \(\langle L\rangle\) 的直和，这是第 1 节开子群的形式对数及有限生成模结构定理的推论。由上述四列独立，\(D_a,U,V\) 到无挠商的像可扩为一组基。将给定组合写成 \((u_a-u_b)D_a+p^{h-1}u_b U+p^h u_c V+kL+u_cT_W\)，其中 \(T_W\) 在每个 \(p^n\) 像中，即得 (2)。

在三个坐标模 \(p\) 两两不同的另一分支，前稿已证明 \(D_a,D_b,D_c,L\) 独立模 \(p\)。由同一有理局部挠部计算，所有 \(n\ge1\) 的相应判据为 \(p^n\mid u_a,u_b,u_c\) 且 \(p\mid k\)。这些条件还给出原有理类的显式有理原像，故此普通分支针对该子群的判据同时适用于 \(\mathbf Q\)。

## 3. 对角分支在实际侧素的反向界

沿用正整数非线性余因子根 \(C_i\)，有 \(i=-M_i C_i,\ M_i^p=j+k\)，且每个 \(q\mid C_i\) 在 \(K=\mathbf Q(\zeta_p)\) 完全分裂。费马因子分解给 \(q\mid i,\ -j/k\bmod q\) 的阶恰为 \(p\)；尤其 \(C_i\equiv1\bmod p\)。于是
\[
 (C_a/C_b)^p=(a/b)^p(a+c)/(b+c),\qquad
 v_p(C_a/C_b-1)=h-1.                                                  \tag{4}
\]
事实上第一因子减一有赋值 \(h+1\)，第二因子减一有赋值 \(h\)。再对左侧用提升指数公式。特别 \(h\ge2\)。从 (4) 得至少一颗 \(q\mid C_a C_b\) 满足 \(v_p(q-1)+v_p(v_q(C_a C_b))\le h-1\)，否则两整数均为 \(1\bmod p^h\)。[余因子的整数分解及交叉同余](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

**定理二。** 对角分支得到同一个有理除子在两地的界
\[
 D_c\in p^hJ(\mathbf Q_p),\quad S\in p^{h-1}J(\mathbf Q_p),\qquad
 D_c,\ S\ \notin p^{h-1}J(\mathbf Q).                                \tag{5}
\]
更一般地，对 \(p\nmid(u-v)\)，均有 \(uS+vD_c\notin p^{h-1}J(\mathbf Q)\)。

取 (4) 指定的 \(q\)，故 \(v_p(q-1)\le h-1\)。在 \(q\mid a\) 时 \(D_a,D_b,D_c\) 化约为 \(0,-L,L\)；在 \(q\mid b\) 时为 \(L,0,-L\)。这里 \(O\) 的辨认来自相应 \(w\) 坐标有极，有限尖点由 \(y_i\) 的符号给出。故 \(uS+vD_c\) 在其上化约为非零尖点倍数。

若这个类在有理群中可除 \(p^n\)，设其剩余原像 \(Y\) 满足 \(p^nY=kL,\ p\nmid k\)。\(Y\) 是 \(p\) 初等部中的点。\(T_pJ\) 为 \(\mathcal O_{K,p}\) 上的秩一格：复乘作用忠实且 \([K:\mathbf Q]=2g\)，张量 \(\mathbf Q_p\) 后秩一，整格在离散赋值环上自由。因 \(q\equiv1\bmod p\)，Frobenius 与圆分作用交换，在此格上为标量 \(\rho\)。在 \(K_p/\mathcal O_{K,p}\) 中 \(L\) 的湮没理想为 \((\lambda)\)，其中 \(\lambda=1-\zeta_p\)，从而 \(Y\) 的湮没理想为 \((\lambda^{en+1})\)。Frobenius 固定 \(Y\) 给出 \(\rho\equiv1\bmod\lambda^{en+1}\)。在来自主极化的 Weil 配对上，圆分作用的伴随是复共轭，故 \(\rho\bar\rho=q\)。于是 \(v_p(q-1)\ge n+1\)。取 \(n=h-1\) 即与所选 \(q\) 冲突。这证明 (5)；特别地，仅将 \(D_c\) 的当地 \(h\) 层传回 \(h-1\) 层，就足以排除此分支。

还有一颗与 \(q\) 不同的见证素。由于 \(M_a^p/M_b^p=(b+c)/(a+c)\)，两边模 \(p\) 为一且右侧减一有赋值 \(h\)，故 \(v_p(M_a/M_b-1)=h-1\)。分别取 \(p-1\) 次幂并展开素分解，必有 \(q'\mid M_aM_b\) 满足 \(v_p((q')^{p-1}-1)+v_p(v_{q'}(ab))\le h-1\)。它与 \(q\mid C_aC_b\) 不同。若 \(f=\operatorname{ord}_p(q')\)，对 \(F^f\) 用第 3 节同一标量论证给 \(v_p((q')^{p-1}-1)\ge n+1\)，所以该素也排除 (5) 中的全局除法；当 \(q'=2\) 时用良模型 \(t(1-t)=w^p,\ t=(1-y)/2\) 读出同一尖点表。[一般剩余次数的尖点引理](FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md)

由前稿权一互反的式 (5)，第一情形整数坐标都是 \(\mathbf Q_p^\times\) 的 \(p^3\) 次幂。因此若 \(a\equiv b\bmod p\)，则 \(a/b\in1+p^4\mathbf Z_p\)，实际 \(h\ge4\)。作为独立的坐标复核，在 \(p=1093,3511\) 各取 \(a=1+u p^h,\ b=1,\ u=1,2,5,\ 1\le h\le4\)，在 \(\mathbf Q_p\) 开根求 \(c,\kappa\)，直接检查了 24 组点在两张图中的三个精确赋值。它们检验局部模型的参数，也包含未满足整数条件 \(h\ge4\) 的局部点。[权一原式](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [坐标复算](verify_fermat_diagonal_and_cusp_depths.py)

普通分支的 (2) 对应式已经给出整体判据，对角分支则在确定的实际侧素上检出局部与整体的差。一般指数仍缺费马原点专有的整体下界，足以越过 (5)。该差额强迫固定整挠点域中的分裂类群商，见[第五层挠域稿](FERMAT_SPLIT_CLASS_GROUP_OF_THE_FIFTH_TORSION_FIELD.md)。
