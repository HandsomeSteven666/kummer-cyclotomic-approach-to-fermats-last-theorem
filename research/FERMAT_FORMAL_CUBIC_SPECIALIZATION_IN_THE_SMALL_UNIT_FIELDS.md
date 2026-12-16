# 形式三次单位根给出小圆分单位域的六个截断商

设 \(p\ge37,\ k=\mathbf F_p,\ e=p-1,\ K=\mathbf Q(\zeta_p)\)。假设第二情形反例的底域普通 \(p\) 类秩为六，采用已得的四个零杯积谱。记六个首生成元的权按重数为 \(t_1,\ldots,t_6\)，取正代表。写 \(\eta_j=e_{1-j}[1-\zeta_p]\)，其中 \(3\le j<e\) 为奇数。令 \(h\ge1\)，取
\[
 N_h=K\bigl(\eta_j^{1/p}:j=3,9,\ldots,6h-3,\ j<e\bigr),\quad
 H_h=\operatorname{Gal}(N_h/K),\quad R_h=k[H_h].
\]
根式类为零的指标自动略去。选一颗野素，记 \(D_h\) 为惯性归零的导出模，\(C_h=\mathrm{Cl}(N_h)/p,\ w_h\in C_h\) 为该素的类。设
\[
 L_t=\min\left(2h+1,\left\lceil\frac{e-t}{3}\right\rceil\right).
\]

**定理。** 存在 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 等变的 \(R_h\)-满射
\[
      D_h/R_hw_h \ \longrightarrow\
          \bigoplus_{i=1}^6 k[x]/(x^{L_{t_i}})\otimes k(t_i).          \tag{1}
\]
其中 \(x\) 有权三。每个实际存在的 \(X_j=\log\sigma_j\) 以乘 \(3u_jx^{j/3}\) 作用，\(u_j\) 是统一 Jacobi 坐标的非零常数。若 \(N_h\) 的野素完全分歧，则 (1) 就是野素分裂类群 \(C_h/R_hw_h\) 的商。若有未分歧方向，则为 A 型的一条线。这时可以使 \(C_h/R_hw_h\) 在 (1) 中的像恰将那个未分歧首生成元对应的 \(k[x]/x^{L_t}\) 换成 \(xk[x]/x^{L_t}\)，另外五个分量完整保留。由此有
\[
 \dim_k\mathrm{Cl}(\mathcal O_{N_h}[1/p])/p
 \ \ge\ \sum_{i=1}^6L_{t_i}-\epsilon_h,\qquad
 \epsilon_h=\dim_k\big(H_h/\mathrm{Inertia}_p\big)\in\{0,1\}.          \tag{2}
\]
在 \(p\equiv1\bmod3\) 的全部剩余谱中 \(\epsilon_h=0\)。形式三次单位根只用来计算有限域多项式的值；本定理对 \(p\equiv2\bmod3\) 同样成立。

## 1. 惯性归零模随单位域缩小的基变换

令 \(N\) 为包含全部奇权单位根式的域，\(R=k[\operatorname{Gal}(N/K)]\)，与 \(N_h\) 使用同一颗绝对野素。则有规范同构
\[
 R_h\otimes_R D_N \simeq D_h,\qquad
 R_h\otimes_R (D_N/Rw_N)\simeq D_h/R_hw_h.                           \tag{3}
\]
为证，取任意有限 \(R_h\)-模 \(V\)。对 \(N\) 或 \(N_h\) 的惯性归零导出模取到 \(V\) 的同态，都表示同一组绝对 \(G_K\) 余循环。这些余循环在指定绝对野素惯性上恒为零，在野素外各惯性上恒为零。确实所用群表示在野素外不分歧，而一旦限制到 \(G_{N_h}\)（亦可限制到 \(G_N\)），系数作用平凡，得到处处非分歧的指数 \(p\) 同态；其他野素的惯性条件经共轭成立，因为在该核上作用平凡。故它经相应域的最大普通初等非分歧扩张分解。反向由定义把有限商上的余循环拉回。此处保存实际余循环及其指定惯性归零，不再对余边界求商。两边代表同一函子，得到第一式。两域在所选素的剩余次数均为一，同一绝对算术 Frobenius 的符号在各模中都等于 \(w\)，因为改变惯性提升不改变该符号。故商去其循环模得第二式。所选驯补群可从同一绝对惯性群向下投影。[导出模、类群正合列及其泛性质](FERMAT_SEVERAL_WILD_PRIMES_AND_THE_INERTIA_NORMALIZED_MODULE.md) · [Crowell 原文](https://www.cambridge.org/core/journals/nagoya-mathematical-journal/article/corresponding-group-and-module-sequences1/29B506980C9610C1EF59F95C79932859)

## 2. 从实际费马商的全部内层关系作特化

取 \(D_N\) 的纯权首生成元 \(c_i\)。对每个普通非超椭圆参数 \(s\)，秩六等式使
\(\operatorname{Hom}_{R,\Delta}(D_N,J_s[p])\to\bigoplus_i J_s[p]^{(t_i)}\)
在取六个生成元的值后为同构。可固定一个头 \(i\)，令只有 \(c_i\) 取第 \(t_i-1\) 层的单位首向量。再模去末层 \(kL_s\)，得到从 \(D_N/Rw_N\) 出发的同态，因为 \(w_N\) 的像是非分歧尖点值。所有实际增广变量 \(X_j=\log\sigma_j\) 在这份表示里精确以
\[
      u_j b_j(s)z^j,\qquad b_j(S)=1+S^j+(-1-S)^j
\]
相乘，\(z\) 是纯权一致化元，\(u_j\in k^\times\) 与 \(s\) 无关。各权只有一维，故不会混入其他层。[秩六等式与末层取值](FERMAT_SEVERAL_WILD_PRIMES_AND_THE_INERTIA_NORMALIZED_MODULE.md) · [各商的 Jacobi 比例与 Greenberg 的根式定理](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md) · [Greenberg 原文](https://www.numdam.org/item/CM_1980__42_3_345_0/)

对一条生成元关系 \(\sum r_i c_i=0\)，把 \(r_i\) 展成 \(X_j\) 的单项式，每个指数均小于 \(p\)。固定 \(i\) 和单项式权重 \(a=\sum_j j\nu_j\le e-t_i-1\)。上段给出其系数和
\[
 P_{i,a}(S)=\sum_{\sum j\nu_j=a} r_{i,\nu}\prod_j(u_jb_j(S))^{\nu_j}
\]
在每个实际普通参数 \(s\) 上都为零。\(a=0\) 时为零常数；\(a>0\) 时它还在 \(0,-1\) 为零，并有 \(\deg P_{i,a}\le a-1\)，因为每个 \(b_j\) 的 \(j\) 次项消去。至少有 \(p-7\) 个普通参数，添入 \(0,-1\) 后至少有 \(p-5\) 个零点。实际首权均有 \(t_i\ge3\)：权零为零，权一为零，实权二由反射受权负一控制，后者由 Herbrand 与 \(B_2=1/6\) 为零。于是 \(a-1\le p-3-t_i\le p-6\)，得到多项式恒等 \(P_{i,a}=0\)。同一理由排除首权 \(t=e-1\)，故本稿各 \(L_t\ge1\)。[反射及类群权约定](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [Herbrand 原文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)

在 \(\bar k\) 中取 \(\rho^2+\rho+1=0\)。有 \(-1-\rho=\rho^2\)，故 \(b_j(\rho)\) 在 \(3\nmid j\) 时为零，在 \(3\mid j\) 时为三。现在把第 \(i\) 个形式商的生成元取为一。令 \(X_j\) 在 \(3\nmid j\) 时取零，否则取 \(3u_jx^{j/3}\)。保留的 \(x^k,\ k<L_{t_i}\) 满足 \(3k\le e-t_i-1\)，上述恒等式逐个保证所有关系相容。第一个在 \(N_h\) 以外的三倍奇指标为 \(6h+3\)，在此商中产生 \(x^{2h+1}=0\)。故这确实是 \(R_h\) 的表示；各变量的 \(p\) 次幂关系也成立，因为 \(L_{t_i}<p\)。其所有矩阵已在 \(k\) 上，毋须扩大标量。同时取全部六个头，\(c_i\) 送至相应直和基向量。三次单位权实际存在，由 \(\mathrm{Cl}(K)^{(-2)}/p=0\) 与圆分单位逐权指数公式可知，故 \(X_3\) 作用为 \(3u_3x\ne0\) 的标量倍（当 \(L_t=1\) 时该作用为零）。因此六个象生成整个右端。在 (3) 下得到 (1)。若后续的三倍奇权根式也已知为零，长度上限 \(2h+1\) 可替换为第一个实际存在但未收入 \(N_h\) 的三倍奇指标除以三；若不存在则直接使用层数上限。[三次单位权的存在](FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md)

## 3. 未分歧头只损失一个常数

设 \(U_h=H_h/\mathrm{Inertia}_p\)。导出模的正合列在商去所有野素类后给出
\[
 0\longrightarrow C_h/R_hw_h\longrightarrow D_h/R_hw_h
        \longrightarrow I_{k[U_h]}\longrightarrow0.
\]
当 \(U_h\ne0\) 时，它是 A 型非分歧权 \(j_0=-d\bmod e\) 的一条线，而 \(I_{k[U_h]}\) 有标量维数 \(p-1\)。取 \(y=\log\tau\) 为该线的群环变量，可把一个权 \(j_0\) 的首元取成投到 \(y\) 的元，其余五个纯权首元取在 \(C_h\) 中。这些首元可在全域先选再由 (3) 降低；含该方向时两域的 \(U\) 相同，投到 \(I_{k[U]}\) 后的首元完全一致。

此时 \(X_3\) 是惯性变量。否则 \(j_0=3\)，A 型另一奇权 \(d=e-3\) 的维数为三，但 Herbrand 对其要求 \(p\mid\operatorname{num}B_4\)，与 \(B_4=-1/30\) 矛盾。因此 \(X_3\) 消去 \(I_{k[U_h]}\)，例外首元乘 \(X_3\) 后也在 \(C_h\) 中。由 (1) 的构造，五个完整分量和例外分量的 \(x\) 倍都属于 \(C_h/R_hw_h\) 的像。反过来，投到 \(I_{k[U_h]}/I_{H_h}I_{k[U_h]}\) 读出例外头的常数项，所以它在这个像中恒为零。这证得精确像描述及 (2)。\(p\equiv1\bmod3\) 时，仅余 A、D，且 A 型有 \(d\equiv1\bmod3\)。此时 \(3\mid e\)，所以 \(j_0\equiv2\bmod3\)，无法出现在 \(N_h\)。[四谱与三循环限制](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [野素惯性商及各根式是否分歧](FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md)

这里获得的是野素分裂类群的有限商。它控制随保留的单位数增长而稳定的逐头长度。一般指数上仍须找出能与这些下界冲突的算术上界，或另一条严格下降。
