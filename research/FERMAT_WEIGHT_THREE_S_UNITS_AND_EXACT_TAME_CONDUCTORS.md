# 权三 \(S\)-单位与指定坐标分裂的全部温和导子

令 \(p\ge37\) 为素数，\(K=\mathbf Q(\zeta_p)\)，\(\Delta=\mathrm{Gal}(K/\mathbf Q)\)，以 \(e_k\) 表示模 \(p\) 的 \(\omega^k\) 投影。\(S,R\) 为不交的有限有理素集，均不含 \(p\)，且 \(R\) 中各素完全分裂于 \(K\)。凡对 \(S,R\) 施加数域条件，均取其在 \(K\) 中的全部上素。以下前两节不需要费马解。第三节专取 \(S\) 为原坐标支撑，把结论应用于前稿的实际分歧向量。[原射线扩张及 Jacobi 和必要关系，第 2–3 节](FERMAT_THIRD_OBSTRUCTION_AT_COORDINATE_PRIMES.md)

## 1. 坐标支撑给出的完整权三空间

定义
\[
 \begin{split}
 U_S&=e_3(\mathcal O_{K,S}^{\times}/\mathcal O_{K,S}^{\times p}),\\
 W_S&=e_3\{[x]\in K^\times/K^{\times p}:v_P(x)\equiv0\bmod p
                                      \text{ 对所有 }P\nmid S\},\\
 r&=\#\{q\in S:q^3\equiv1\bmod p\},\qquad
 C_p=\prod_{h=1}^{p-1}(1-\zeta_p^h)^{h^2}.
 \end{split}
\]
令 \(\epsilon=1\) 当且仅当 \([C_p]\) 在 \(pS\) 的每个完备化都为零，否则置 \(\epsilon=0\)。这里 \(pS\) 表示由 \(p\) 和 \(S\) 构成的素支撑。则
\[
             U_S\subset W_S,\qquad \dim U_S=r,\qquad
             \boxed{\ \dim W_S=r+\epsilon\ }.                         \tag{1}
\]

**证明。** \(S\)-单位在 \(K^\times\) 中对开根饱和，因为 \(x^p\) 在 \(S\) 外赋值零便推出 \(x\) 也如此。全局单位的权三分量为零，因为单位与其复共轭的商为单位根，而 \(\mu_p\) 属于权一。\(S\)-单位的除子扣除全局单位后，在 \(S\) 的自由除子格中有有限指数。张量 \(\mathbf Z_p\) 后取 Teichmüller 权三，得到秩 \(r\) 的自由格：每个有理素 \(q\) 的置换格给一份该权当且仅当 \(\omega^3\) 在其分解群 \(\langle q\bmod p\rangle\) 上平凡。此条件包括剩余次数三。这个自由格自身模 \(p\) 的维数是 \(r\)，即使它在除子格中的指标被 \(p\) 整除。

把 \((x)\) 在 \(S\) 外的部分写成 \(\mathfrak a^p\)，送到 \(\mathfrak a\) 在 \(S\)-整数环的理想类，给出满的正合列
\[
   0\longrightarrow U_S\longrightarrow W_S
   \longrightarrow e_3\mathrm{Cl}(\mathcal O_{K,S})[p]\longrightarrow0 .
\]
\(\mathrm{Cl}(\mathcal O_{K,S})\) 是普通类群商去 \(S\) 上各素的类。其权三的 \(p\)-秩等于处处非分歧、在 \(S\) 完全分裂的相应初等阿贝尔类域的秩。Kummer 对偶把它等同于负二权的根式空间。在该权，所有有限赋值为 \(p\) 倍的幂类仅有单位直线 \(\langle[C_p]\rangle\)：Kurihara 的推论 3.8 给 \(e_{-2}\mathrm{Cl}(K)\{p\}=0\)，Dirichlet 单位定理与三阶圆分类的本原性给出该生成元。在 \(p\) 外，零模 \(p\) 赋值保证不分歧。在 \(p\) 上方的唯一素理想主生成，故在普通阿贝尔类域分裂。因此仅在 \([C_p]\) 于 \(pS\) 全部消失时多出一维。证得 (1)。[Kurihara，推论 3.8、命题 4.2 与备注 4.3](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf) · [三阶圆分类在第一层的具体乘积](CANONICAL_THIRD_UNIT_AND_CUBIC_FROBENIUS.md)

对只含完全分裂素的 \(S\)，这个构造也说明怎样修正 Jacobi 和。每颗 \(q\in S\) 选择一个上素及前稿的 \(J_{\mathfrak q}\)。在 \(\mathbf Z_p\) 的权三除子格中，各投影的除子分别是其独立轨道基向量乘以同一个标量
\[
        c_3=\sum_{p/2<t<p}\omega(t)^{-3}
            =(2-\omega(2)^3)B_{1,\omega^{-3}}\ne0 .
\]
这里 \(B_{1,\chi}=p^{-1}\sum_{t=1}^{p-1}t\chi(t)\)。在和中以 \(2t\bmod p\) 换元给中间等式，非平凡奇原始特征的 \(L(0,\chi)=-B_{1,\chi}\ne0\) 给末式。因此 Jacobi 和在 \(S\)-单位的权三 \(\mathbf Z_p\) 格中生成有限指标子格。取其 \(p\)-饱和再模 \(p\) 正好得到 \(U_S\)。特别在 \(p\mid\operatorname{num}B_{p-3}\) 时，直接把 Jacobi 和模掉 \(p\) 可能丢失的方向在 (1) 中全部恢复。此陈述不要求从给定的单个 Jacobi 和在 \(K\) 中总能开出 \(p\) 次根；饱和针对整个格中的乘积。[Jacobi 和的理想分解及取向](FERMAT_SINGLE_COFACTOR_JACOBI_LOGARITHMS.md)

## 2. 分歧向量的充要条件与射线商维数

令 \(T_S=K(\sqrt[p]{W_S})\)，\([T_S:K]=p^{r+\epsilon}\)。对 \(\ell\in R\) 标记一个 \(P_\ell\mid\ell\)，写 \(F_\ell=\mathrm{Frob}_{P_\ell}(T_S/K)\)，视为 \(\mathbf F_p\) 向量。\(W_S\) 在这些素的赋值都被 \(p\) 整除，所以 \(F_\ell\) 有定义。设 \(X_{S,R}\) 为所有纯负二权幂类 \([z]\)，在 \(R\) 外赋值为 \(p\) 倍，并在 \(pS\) 当地为 \(p\) 次幂。其对应的根式域恰构成在 \(pS\) 分裂、导子整除 \(\prod_{\ell\in R}\ell\mathcal O_K\) 的最大初等阿贝尔权三射线扩张。则
\[
 \begin{split}
 \mathrm{im}\bigl(X_{S,R}\xrightarrow{(v_{P_\ell})}\mathbf F_p^R\bigr)
   &=\ker\left[(d_\ell)\longmapsto\sum_{\ell\in R}d_\ell F_\ell\right],\\
 \dim X_{S,R}
   &=\epsilon+|R|-\operatorname{rank}_{\mathbf F_p}
                                    \langle F_\ell:\ell\in R\rangle . \tag{2}
 \end{split}
\]
所以指定 \(R\) 全部确实分歧的单个权三扩张存在，当且仅当右端的矩阵核含一个所有分量都非零的向量。允许其一部分不分歧时，删去对应列即可。若 \(\epsilon=0\)，每个允许的赋值向量有唯一幂类提升。

**证明。** 任给 \(d=(d_\ell)\)，先取一个在 \(R\) 外均为零模 \(p\) 赋值的负二权幂类 \(z\)，在 \(P_\ell\) 的赋值为 \(d_\ell\)。这样的提升总存在：除子模 \(p\) 映到类群模 \(p\)，取负二权后余核为零。各轨道的共轭赋值按权决定。所有提升恰差一个 \([C_p]\) 的倍数。

设 \(D\) 收集权三元素的下列数据：在 \(S\) 的各轨道取模 \(p\) 赋值，在 \(p\) 处取当地权三幂类。其维数是 \(r+1\)。最后一个局部空间为一维，因为非平凡权三没有局部赋值或单位根贡献，而 \(p\)-进对数将 \(1+(\zeta_p-1)^2\mathcal O_{K_p}\) 同构到加法格 \((\zeta_p-1)^2\mathcal O_{K_p}\)，其权三分量秩一。同理当地负二权也是一维，这两个分量被局部 Hilbert 配对完美配对。自然映射 \(W_S\to D\) 单射：核元素在所有有限素的赋值均为 \(p\) 倍且在 \(p\) 局部平凡，开根给处处不分歧的负二权类域，而 \(e_{-2}\mathrm{Cl}(K)\{p\}=0\)。这里负二权指伽罗瓦群，所开之数仍属权三。

给定 \(z\) 在 \(S\) 上赋值均为 \(p\) 倍。它在 \(pS\) 的局部 Hilbert 配对之和因此定义 \(D\) 上的线性泛函 \(\lambda_z\)。在 \(q\ne p\) 处，单位的符号仅与另一元的赋值配对。若 \(q^3\ne1\bmod p\)，负二权单位自动局部平凡，因为分解群生成元 \(q\) 对剩余单位模 \(p\) 次幂作用为乘 \(q\)，与 \(q^{-2}\) 不同。若 \(q^3=1\bmod p\)，在一个标记上素的单位剩余与赋值完美配对，整轨道求和只乘非零的轨道大小：两项的权之和为一，正好抵消符号值在 \(\mu_p\) 的共轭。于是 \(\lambda_z=0\) 当且仅当 \(z\) 在整个 \(pS\) 局部平凡。

全局 Hilbert 互反给 \(\lambda_{C_p}(W_S)=0\)，因为其余各处两项赋值均为 \(p\) 倍。由 (1)，\(W_S\) 在 \(D\) 中的余维为 \(1-\epsilon\)；按 \(\epsilon\) 的定义，\(\lambda_{C_p}\) 正在 \(\epsilon=0\) 时非零。因此 \(\mathrm{Ann}_{{D}^*}(W_S)=\langle\lambda_{C_p}\rangle\)。对一般 \(z\)，配对的其他贡献只在 \(R\) 上，且在 \(\ell\) 上的全轨道和是 \(d_\ell F_\ell\) 与 \(W_S\) 的 Kummer 配对乘同一可逆常数 \(\pm(p-1)\)。于是 \(\sum d_\ell F_\ell=0\) 当且仅当 \(\lambda_z\) 在 \(W_S\) 上为零，恰当能用 \([C_p]\) 的倍数修正 \(z\)，使 \(pS\) 全部当地平凡。零向量的全部提升有 \(\epsilon\) 维，证得 (2)。[Milne，《Class Field Theory》，局部 Hilbert 符号及整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 实际导子、两个例外指数与固定分裂条件

回到本原非零整数解 \(a^p+b^p+c^p=0\)，\(H=v_p(c)\ge3\)，并设 \(V=a^{2p}+a^pb^p+b^{2p}\) 非有理 \(p\) 次幂。取 \(S\) 为 \(abc\) 在 \(p\) 以外的全部素，\(R=\mathcal R\) 为 \(K(\sqrt[p]{G/C_p})\) 的实际有理导子支撑。由坐标素局部定理 \([G/C_p]\in X_{S,R}\)。实际向量 \(d_\ell=-2v_\ell(V)(u_\ell^2-u_\ell v_\ell+v_\ell^2)\bmod p\) 的每个分量都非零，故 (2) 给出
\[
                    \sum_{\ell\in R}d_\ell F_\ell=0.                  \tag{3}
\]
这把直接 Jacobi 和给出的关系扩展到整个 \(W_S\)。若 \(R=\{\ell\}\)，\(\ell\) 的各个上素必须在次数 \(p^{r+\epsilon}\) 的 \(T_S/K\) 全部完全分裂。\(S\) 至少包含三个独立计数的完全分裂素：每个坐标各有一颗非线性余因子素，且三个坐标两两互素。[三颗素的存在性，第 5 节](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

还可在给定 \(p\) 时预先确定一部分 \(S\)。令 \(S_0\) 由所有 \(q=mp+1\) 的素数组成，要求 \(2\le m\le1000,\ p\nmid m\)，且 \(\mathbf F_q^\times\) 的 \(p\) 次幂子群中没有和为 \(-1\) 的两元。原等式强迫每颗 \(q\mid abc\)。Furtwängler 第一定理排除 \(q\mid ab\)，因为 \(q^{p-1}\not\equiv1\bmod p^2\)。于是 \(q\mid c\)，而 \(a+c,b+c\) 均为带符号整数 \(p\) 次幂，故 \(-a/b\bmod q\) 也是 \(p\) 次幂。它的阶整除 \(p\)，但 \(q-1=mp,\ p\nmid m\)，遂 \(q\mid a+b\)，又 \(v_q(a+b)=p\,v_q(c)\)。所以这些 \(q\) 均与前述三颗非线性素不同。[Furtwängler 条件与线性分解](https://arxiv.org/pdf/1103.4692#page=17)

| \(p\) | \(|S_0|\) | \(\lfloor\log_{10}\prod_{q\in S_0}q\rfloor\) | \(\dim W_S\) 至少 |
|---:|---:|---:|---:|
| 37 | 10 | 34 | 13 |
| 16843 | 32 | 216 | 35 |
| 2124679 | 16 | 143 | 19 |

表中每一行只用整数试除、循环子群及集合作交。对于两个 Bernoulli 例外指数，第 4 节的单素证书分别在 \(m=22,64\) 处给 \([C_p]_Q\ne0\)，因此 \(\epsilon=0\) 已在 \(S_0\) 上确定。附带的整数界为
\[
              |a+b|\ \ge\ p^{pH-1}\left(\prod_{q\in S_0}q\right)^p .
\]
这里 \(a+b\ne0\)，且在 \(p\) 处的赋值由提升指数公式给出。表中十进数量级用整数幂比较核实。[完整枚举与两颗乘积证书](verify_third_obstruction_at_coordinate_primes.py) · [两颗素的局部值，第 4 节](FERMAT_THIRD_OBSTRUCTION_AT_COORDINATE_PRIMES.md)

对任何固定 \(S_0\)，在 \(\ell\equiv1\bmod p\) 的素中，还在 \(T_{S_0}\) 完全分裂的相对密度恰为 \(p^{-\dim W_{S_0}}\)。若进一步预筛 \(\ell\equiv1\bmod 3p^2\) 且 \(p\) 为模 \(\ell\) 的 \(p\) 次剩余，相对密度仍相同。事实上后两条件是完全分裂于 \(K(\zeta_3,\zeta_{p^2},\sqrt[p]p)\)；其在 \(K\) 上的 \(p\) 部根式由权一的 \([\zeta_p]\) 和权零的 \([p]\) 生成，与纯权三 \(W_{S_0}\) 线性无交，\(\zeta_3\) 只增至多二次。两个域都在 \(\mathbf Q\) 上正规，切博塔廖夫定理给所称相对比例。因此两个例外指数的单素导子，单用事先确定的坐标素，就分别位于相对密度 \(16843^{-32}\) 与 \(2124679^{-16}\) 的分裂集内。式 (3) 容许有导子素全部分裂。要由此导出费马矛盾，需证明实际加权向量违反 (3)，或给 \(a+b\) 一个与上式冲突的上界。
