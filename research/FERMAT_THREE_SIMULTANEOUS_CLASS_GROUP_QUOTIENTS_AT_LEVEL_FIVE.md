# 三个有理除法点在同一挠点域的分裂类群商

设 \(p\ge37\) 为素数，\(e=p-1\)，\(K=\mathbf Q(\zeta_p)\)，\(\mathcal O=\mathbf Z_p[\zeta_p]\)，\(\pi=\zeta_p-1\)。取普通非超椭圆费马商 \(J=\mathrm{Jac}(y^p=t^u(1-t)^v)\)，即 \(u,v,w=-u-v\) 均非零、两两不同，且 \(uv+vw+wu\ne0\bmod p\)。记 \(F_n=\mathbf Q(J[p^n])\)。以下结论的假设是存在第二情形的本原解 \(a^p+b^p+c^p=0,\ H=v_p(c)\ge3\)。域 \(F_n\) 的定义只用 \(p,J,n\)。

**定理【本稿推导】。** 对每个 \(2\le n\le H+2\)，\(\mathrm{Cl}(\mathcal O_{F_n}[1/p])/p^n\) 有一个商，其内含
\[
 \bigl(\pi^{e+10}\mathcal O/\pi^{ne}\mathcal O\bigr)^3
 \ \simeq\
 (\mathbf Z/p^{\,n-1})^{3(e-10)}
       \oplus(\mathbf Z/p^{\,n-2})^{30}.                              \tag{1}
\]
特别取 \(n=5\)，在每个这样的商曲线上，\(F_5\) 的分裂类群至少有 \(3(p-11)\) 个阶不低于 \(p^4\) 的独立循环因子，另有三十个阶不低于 \(p^3\) 的因子，故其阶至少被 \(p^{12p-42}\) 整除。这里的三个方向在同一个类群中同时成立，适用于任意底层普通类秩及 \(p\) 的两个模三同余类。

## 1. 有理独立性经过圆分域仍控制三个系数

既有的三条深代表给 \(P_1,P_2,P_3\in J(\mathbf Q)\)，在有理无挠格模 \(p\) 中独立，且在 \(J(\mathbf Q_p)\) 均可除 \(p^{H+2}\)。这一几何输入来自三个校准后的对称点的饱和。写 \(M=(J(K)/J(K)_{\rm tors})\otimes\mathbf Z_p\)，它是有整复乘作用的无挠有限 \(\mathcal O\)-模。对 \(\boldsymbol a=(a_1,a_2,a_3)\in\mathcal O^3\) 只要有一个系数为单位，就有
\[
                         \sum_i a_iP_i\notin pM .                     \tag{2}
\]
为证，对 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\) 取平均。由于端同态与 \(\Delta\) 半线性相容，平均后的系数为 \(b_i=e^{-1}\mathrm{Tr}_{K_p/\mathbf Q_p}(a_i)\in\mathbf Z_p\)。扩张全分歧，每个共轭的剩余与 \(a_i\) 相同，故有一个 \(b_i\) 为单位。点的范数和将 \(M\) 映入有理无挠格的 \(p\) 进完备化，且 \(e^{-1}\) 是整数单位。若 (2) 的点属于 \(pM\)，则 \(\sum_i b_iP_i\) 在有理无挠格也被 \(p\) 整除，矛盾。[三个深代表及其自由饱和，第 4 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [Greenberg，费马商的整复乘与挠表示](https://www.numdam.org/item/CM_1980__42_3_345_0/)

## 2. 同时限制与两个整除损失

记 \(N=KF_n,\ T_n=J[p^n]\simeq\mathcal O/\pi^{ne}\)。在 \(K\) 上的 Galois 作用为复乘标量，因此 \(\Gamma=\mathrm{Gal}(N/K)\) 阿贝尔。普通商的第三、第五 Jacobi 对数字符给 \(g_3,g_5\in G_K\)，其标量 \(\rho(g_i)-1\) 分别具有精确的 \(\pi\) 赋值 \(3,5\)。这里需要两个圆分单位字符非零且驯权不同，从而可令第三个系数为零而第五个非零。参数因子分别正比于 \(s(1+s)\)、\(s(1+s)(1+s+s^2)\)，\(s=v/u\)，已经由普通性保证非零。[第三、第五单位的逐权证明，第 2 节](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md) · [Jacobi 系数与整作用，第 4 节](FERMAT_CYCLIC_TRACE_SATURATION_AND_HIGH_EXPONENT_SPLIT_CLASS_QUOTIENTS.md)

对 \(\Gamma\) 的任一余循环 \(z\)，取第三个标量对应的元素 \(\tau\)，由 \(z(\tau\sigma)=z(\sigma\tau)\) 得
\[
 (\rho(\tau)-1)z(\sigma)=(\rho(\sigma)-1)z(\tau).
\]
故 \(\pi^3 H^1(\Gamma,T_n)=0\)。限制 \(H^1(K,T_n)\to H^1(N,T_n)\) 的核也被 \(\pi^3\) 消去。另由 \(g_3,g_5\) 生成的闭 \(\mathbf Z_p\) 标量代数包含 \(\pi^8\mathcal O\)。确实每个 \(j\ge8\) 都可写作 \(3a+5b\)，相应乘积有精确赋值 \(j\)；任意该阶元素的首项均可用其 \(\mathbf Z_p\) 倍数消去，逐阶逼近即得。两处损失分别来自上同调限制和像对标量的稳定性。

在 \(G_N\) 上，三个 \(p^n\)-Kummer 类是同态，记联合像为 \(I\subset T_n^3\)。对任意本原 \(\boldsymbol a\)，配对 \(\boldsymbol a\cdot I\) 是 \(\delta_n(\sum a_i P_i)\) 限制后的像。这里 \(p\)-进系数可先模 \(p^n\) 取整端同态代表。由 (2)，其在 \(M/p^nM\) 的像有 \(\mathcal O\)-长度至少 \(ne-(e-1)\) 的循环包。因此全局 Kummer 类亦至少有该长度。限制的核至多使这个长度损失三，即
\[
             \boldsymbol a\cdot I\ \not\subset\
                         \pi^{e+3}\mathcal O/\pi^{ne}
             \qquad(\boldsymbol a\text{ 本原}).                      \tag{3}
\]
具体地，若有上述包含，则 \(\pi^{ne-e-3}\) 消去限制类，而 \(\pi^{ne-e}\) 消去全局类，违反 (2)。指数在 \(n\ge2\) 时为非负。

令 \(S=\mathcal O I\) 为整环张成的子模。由 (3) 得 \(S\supseteq\pi^{e+2}T_n^3\)：若不然，在离散赋值环的 Smith 基中有某个坐标理想包含于 \(\pi^{e+3}\)，投到该坐标就是一个本原行，违反 (3)。联合类定义于 \(K\)，故对 \(G_K\) 共轭稳定。特别 \(I\) 在两个 Jacobi 标量及其差、积下稳定，遂有
\[
             I\supseteq\pi^8 S\supseteq\pi^{e+10}T_n^3 .
\]
这一行将三个本原点的独立性转为同一像中的三个整环方向。分别给三个点各取一个高阶值不足以推出它。

## 3. 从 Kummer 像到理想类群

直接在 \(G_{F_n}\) 限制有理点的三个 Kummer 类，所得同态的联合像包含 \(I\)，因为 \(N\supseteq F_n\)。在每颗 \(\ell\ne p\) 的素处，\(J\) 有好约化，乘 \(p^n\) 的原像在最大非分歧扩张中可取。在 \(p\) 处，三个点在 \(\mathbf Q_p\) 都有 \(p^n\) 原像。于是在 \(F_n\) 上，联合同态对所有有限素的惯性以及 \(p\) 上各分解群均为零。全局类域论使该像成为 \(\mathrm{Cl}(\mathcal O_{F_n}[1/p])/p^n\) 的商。

最后，\(\pi^{e+10}T_n\) 的长度为 \((n-1)e-10\)。按一致化元幂基，恰有 \(e-10\) 个加法因子的阶为 \(p^{n-1}\)，另十个的阶为 \(p^{n-2}\)。有限阿贝尔群的子群与商群的不变因子逐项受原群控制，故 (1) 给出原分裂类群的必要条件。取 \(n=5\) 时合计长度为 \(3(4e-10)=12p-42\)。已有谱分类还能对不同首字符给逐方向细化。[首字符在挠域上的限制，第 5 节](FERMAT_CYCLIC_TRACE_SATURATION_AND_HIGH_EXPONENT_SPLIT_CLASS_QUOTIENTS.md)

## 4. 在第一挠点域的无条件下界

**定理【本稿推导】。** 在同一第二情形反例假设下，不限制底层类群的秩。对每个 \(1\le n\le H+1\)，同一 \(F_n\) 的分裂类群有一个商包含
\[
          (\pi^{11}T_n)^b,\qquad b\ge2 .
                                                                    \tag{4}
\]
若 \(p\nmid\operatorname{num}(B_{p-3})\)，可取 \(b=3\)。秩六的全部剩余谱也能取三。在第一层，(4) 给 \(\dim_{\mathbf F_p}\mathrm{Cl}(\mathcal O_{F_1}[1/p])/p\ge2(p-12)\)，上述两类指数条件下下界为 \(3(p-12)\)。取第四层，可分别得到 \(b(p-12)\) 个至少 \(p^4\) 的因子和额外 \(11b\) 个至少 \(p^3\) 的因子。

取第 1 节三条深代表的模 \(p\) 空间，按首次有理同源除法失败的层数取一组滤过基，仍以 \(P_i\) 表示对应的有理整组合。设首权为 \(t_i\)，则 \(1\le t_i\le e,\ 0\le m_i=t_i-1<e\)。存在有理同源提升 \(\widetilde P_i\in B_{m_i}(\mathbf Q)\)，满足 \(\phi_{m_i,0}(\widetilde P_i)=P_i\)。其下一层障碍限制到 \(G_K\) 给普通非分歧类字符 \(\chi_i\)。同一权上的首字符由分次单射得到线性独立性，不同权的字符由 \(\Delta\) 分解独立。因此全部三个在 \(G_K\) 上独立。将各同源在 \(K\) 上识别为乘 \(\pi^{m_i}\)，记相应的点为 \(Q_i\in J(K)\)。其 \(\pi\)-Kummer 类即 \(\chi_i\)，至多差非零常数。于是 \(Q_i\) 在 \(J(K)/\pi J(K)\) 中线性独立。[首权的确定及逐权单射](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [同源在 \(K\) 上的识别与首字符](FERMAT_CYCLIC_TRACE_SATURATION_AND_HIGH_EXPONENT_SPLIT_CLASS_QUOTIENTS.md)

在野素可直接使用**有理同源**保持所需局部深度。取 \(R_i\in J(\mathbf Q_p)\) 使 \(P_i=p^{H+2}R_i\)。因为 \(\ker\phi_{m_i,0}\) 被 \(p\) 杀，存在有理余同源 \(\psi_i:J\to B_{m_i}\) 使 \(\phi_{m_i,0}\psi_i=[p]\)。对 \(m_i<e\)，核的各分次的权为 \(1,\ldots,m_i\)，在 \(\mathbf Q_p\) 上均无不变量。故
\[
                  \widetilde P_i=p^{H+1}\psi_i(R_i)
                            \quad\text{于 } B_{m_i}(\mathbf Q_p).
\]
在 \(K_p\) 上用整同构识别扭形式后，\(Q_i\in p^{H+1}J(K_p)\)。这一论证适用于任意底层秩，亦容许 \(J(K_p)\) 含有额外挠点。[有理局部同源的单射与余同源，第 1 节](FERMAT_STRICT_CLASS_GROUP_OBSTRUCTIONS_TO_HIGHER_CUSPIDAL_ISOGENIES.md)

过渡到无挠格时至多损失一个方向。实际上 \(J(K)[p^\infty]\) 是秩一圆分除法模的有限子模，因此是循环 \(\mathcal O\)-模。故从 \(J(K)^\wedge_p/\pi\) 到 \(M/\pi M\) 的核至多一维。选择 \(b\ge2\) 个在自由商仍然独立的 \(Q_i\)。若 \(r_3=0\)，则三个都独立。为证，由精确赋值三的标量及 \(J[\pi^3]\subset J(K)\)，全局 \(p\) 挠群恰为 \(J[\pi^3]\)。其模 \(\pi\) 的 Kummer 线生成 \(K(J[\pi^4])/K\)，是非零的第三圆分单位字符。这条线只可能在野素分歧，若处处非分歧便要求 \(r_3>0\)。当 \(r_3=0\)，它与三个普通类字符张成的空间交零。由 Herbrand 定理，\(p\nmid\operatorname{num}(B_{p-3})\) 即给 \(r_3=0\)；对于秩六的四谱，该消失还可由反射与谱表得出。[第三单位与普通第三权](FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md) · [秩六时的三条整格独立性，第 6 节](FERMAT_CYCLIC_TRACE_SATURATION_AND_HIGH_EXPONENT_SPLIT_CLASS_QUOTIENTS.md)

现在将第 2 节的联合像论证用于这 \(b\) 个 \(K\) 上的点。对任何本原 \(\mathcal O\) 系数行，其组合在 \(M/\pi M\) 中非零，故 \(p^n\)-Kummer 类生成的循环 \(\mathcal O\)-模长度为 \(ne\)。限制到 \(N\) 后至多损失三，Smith 形给联合像的 \(\mathcal O\)-张成包含 \(\pi^3T_n^b\)，再用 \(\pi^8\mathcal O\) 标量得到 (4)。这里 \(F_n=N\)：Jacobian 的主极化及非退化 Weil 配对使 \(\mu_{p^n}\subset F_n\)。所有点均在 \(K\) 定义，\(K\) 的唯一野素处有实际的 \(p^n\) 原像，其余有限素处有非分歧原像，故限制至 \(F_n\) 确实经过所称分裂类群。因 \(p\nmid\operatorname{num}(B_{p-3})\) 的素数同时已由第一情形的必要整除排除，若某一个普通商在第一挠点域的分裂类秩低于 \(3(p-12)\)，该条件下两种情形即全部排除。[第一情形的高端整除](FERMAT_FIRST_CASE_CONSECUTIVE_MIRIMANOFF_WINDOW.md)

Garnek 已用阿贝尔簇的 Kummer 扩张给出挠点域类数的一般下界。这里逐层指定了野素分裂及加法不变因子，并直接证明所用的整复乘与局部除法条件。目前未能为这些固定数域证明与 (1) 或 (4) 不相容的统一上界。[Garnek 原论文](https://www.numdam.org/item/JTNB_2019__31_1_227_0/)
