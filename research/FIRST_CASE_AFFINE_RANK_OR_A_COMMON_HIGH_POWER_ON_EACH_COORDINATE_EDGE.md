# 第一情形的多导子仿射秩与原坐标的共同高次幂因子

设 \(a^p+b^p+c^p=0\) 是本原第一情形整数解，\(p\ge7\)，固定有向边 \((a,b)\)，记 \(T=-a/b\)，\(H=\max(|a|,|b|,|c|)\)。选取有限个奇素数构成集合 \(S\)，每个 \(\ell\in S\) 小于 \(p\)，并满足这条边的实际条件 \(W_{j,\ell}(T)=0\ (0\le j<\ell)\)。例如可取全部 \(\ell\le L\)，其中 \(2L^3\log(2L)<\log p\)。[低分母窗口及原导数条件，§2](FIRST_CASE_ALL_LERCH_INTERVALS_IN_A_GROWING_WINDOW.md)

令 \(N_\ell=\mathbb Q(\mu_\ell,T^{1/\ell})\)，定义
\[
 M=\mathbb Q(\mu_p)\prod_{\ell\in S}N_\ell,\qquad
 A=\prod_{\ell\in S,\ \ell\mid c}\ell,\qquad B=M(A^{1/p}).
\]
空积为一。称 \(\ell\) 对该边**有贡献**，若 \(T\notin\mathbb Q^{\times\ell}\)，且把 \(1-\zeta_\ell^i T^{1/\ell}\) 两两相除，在 \(N_\ell^\times/N_\ell^{\times p}\) 中得到非零像。记这些素数组成的集合为 \(S_1\)，余者为 \(S_0\)。

**定理【本稿推导】。** 域 \(B\) 有一个初等阿贝尔不分歧 \(p\) 扩张，其秩为
\[
                  r=\sum_{\ell\in S_1}(\ell-1).
\]
每个整除 \(pab\) 的有理素数在 \(B\) 的全部上素均在此扩张中完全分裂。对 \(x=a,b\)，设 \(G(x)\) 为 \(q\mid x\) 中满足 \(\prod_{\ell\in S_0}\ell\mid v_q(|x|)\) 的全部素数，则
\[
  \frac{|x|}{\prod_{q\in G(x)}q^{v_q(|x|)}}
       \le 2^{\sum_{\ell\in S_0}\ell/p}H^{|S_0|/p}.                 \tag{1}
\]
若 \(\sum_{\ell\in S}(\ell+1)<p-1\)，则两个端点各有一颗素的赋值被 \(\prod_{\ell\in S_0}\ell\) 整除，并且
\[
                 \sum_{\ell\in S_0}\log\ell\le\log\log_2 H .         \tag{2}
\]
这里无需从 \(S\) 剔除整除 \(abc\) 的素数，也无需选择极小原点。

## 1. 原坐标整除导子时

置 \(\beta^\ell=T,\ d_i=1-\zeta_\ell^i\beta\)。若 \(T\notin\mathbb Q^{\times\ell}\)，则 \(N_\ell/\mathbb Q\) 的群是 \(\mathbb F_\ell\rtimes\mathbb F_\ell^\times\)。其标签置换模的增广部 \(V_\ell\) 在 \(\mathbb F_p\) 上绝对不可约。扩标后平移群的全部非平凡字符线各出现一次，其余群元素传递置换它们。于是任何有贡献的 \(\ell\) 都给全部 \(\ell-1\) 个独立比值类。

若 \(\ell\mid c\)，则 \(\ell\nmid ab\)。由于 \(p>\ell\)，模 \(\ell\) 的 \(T^p=1\) 给 \(T\equiv1\)，升指数给 \(v_\ell(1-T)=p v_\ell(c)\)。局部对数使一根 \(\beta_0\in\mathbb Q_\ell\) 满足 \(v_\ell(1-\beta_0)=p v_\ell(c)-1\)。在 \(\mathbb Q_\ell(\mu_\ell)\) 归一 \(v(\ell)=\ell-1\)，其余 \(1-\zeta_\ell^i\beta_0\) 的赋值均为一。第零项与任一其余项的比值赋值模 \(p\) 为 \(-\ell\)。所以此情形的非有理根必有贡献。[单导子的合流赋值，§10](FIRST_CASE_GLOBAL_DEPTH_ON_THE_TWO_QUADRATIC_COORDINATE_EDGES.md)

现在设 \(\ell\nmid c\) 且各比值都是整体 \(p\) 次幂。取 \(C^\ell=a,D^\ell=b,L_i=D+\zeta_\ell^i C\)，把 \(\prod_i L_i=a+b=s^p\) 与 \(p\nmid\ell\) 合用，各 \(L_i\) 都有整根 \(\gamma_i^p=L_i\) 于 \(\mathbb Q(\mu_\ell,C,D)\)。记 \(J_a=\Delta(L)/\Delta(\gamma)\)，其中 \(\Delta\) 为 Vandermonde 乘积。此前的有理整数证明、无穷处下界及 \(q\ne\ell\) 处的惯性论证均适用。该证明在 \(\ell\) 处需要两件事：全部 \(L_i\) 为单位，以及 \(N_\ell\) 的剩余域为 \(\mathbb F_\ell\)。前者由 \(\ell\nmid c\) 得到，因为 \(\ell\mid a+b\) 会导致 \(\ell\mid c\)。后者对任一有理 \(T\ne0\) 都成立。若 \(\ell\nmid v_\ell(T)\)，则 \(\mathbb Q_\ell(\beta)\) 的分歧指数已为 \(\ell\)，与分歧指数 \(\ell-1\) 的单位根域合成后仍全分歧。若 \(\ell\mid v_\ell(T)\)，除去有理数的 \(\ell\) 次幂后剩一个单位。其 Teichmüller 部可开根，主单位 \(1+\ell u\) 在 \(\ell\mid u\) 时可在 \(\mathbb Q_\ell\) 开根；在 \(\ell\nmid u\) 时，\((1+X)^\ell-(1+\ell u)\) 是 Eisenstein 多项式，仍给全分歧。

特别，\(\ell\nmid J_a\)，因为整除差商的 \(\ell\) 上素会使某个 \(\gamma_i/\gamma_j\in N_\ell\) 的剩余阶为 \(p>\ell\)。故对 \(x=a,b\)，从单导子界得
\[
  \frac{|x|}{\prod_{q\mid x,\ \ell\mid v_q(|x|)}q^{v_q(|x|)}}
       \le (|a|^{1/\ell}+|b|^{1/\ell})^{\ell/p}.
\]
若 \(\ell\mid x\)，则即使 \(\ell\mid v_\ell(x)\)，仍可在此式的分母中删去 \(q=\ell\)。若 \(T\in\mathbb Q^{\times\ell}\)，互素性使两个端点本身就是带符号的 \(\ell\) 次幂，原式左边为一。逐 \(\ell\in S_0\) 相乘即得 (1)。整数间隔给每个端点 \(|x|^p\ge H^{p-1}\)。所设和界使 (1) 的右边严格小于 \(|x|\)，故交集有素数，而 \(v_q(|x|)\le\log_2 H\) 给 (2)。[单导子的整数、惯性与规模界，§4](FIRST_CASE_DISTINCT_SQUARE_PRIMES_ON_THE_TWO_QUADRATIC_EDGES.md)

## 2. 多个导子的独立性与指定分裂

设 \(K=\mathbb Q(\mu_p,\mu_\ell:\ell\in S)\)。对有贡献的 \(\ell\)，仿射群的换位子群是全部平移群，故 \(N_\ell\cap K=\mathbb Q(\mu_\ell)\)。在 \(K\) 上各非平凡根式层的次数分别为不同的素数，因而合成后平移群是其直积。\([M:\mathbb Q]\) 素于 \(p\)，每个 \(N_\ell^\times/N_\ell^{\times p}\) 到 \(M\) 的限制均单射。不同有贡献的 \(V_\ell\) 分别只在自己的平移因子上无不动向量，在其他因子上作用平凡。对各平移因子取群平均投影就得这些空间在 \(M\) 的幂类中直和。\(M\) 含 \(\mu_p\)，添 \(A^{1/p}\) 所杀的空间至多是由有理数 \(A\) 生成的一条平凡直线。故直和在 \(B\) 中仍注入。

对 \(q\ne\ell,p\)，若 \(v(\beta)\ne0\)，标签各项的赋值相同；若 \(v(\beta)=0\)，至多一项有正赋值，且 \(\prod_i d_i=(a+b)/b\) 此时的赋值是 \(p\) 倍。在 \(q=\ell\nmid c\) 时，若 \(\ell\mid ab\) 亦有 \(v(\beta)\ne0\)，其他情形各项均为单位。在 \(\ell\mid c\) 时，\(v_{\mathfrak l}(A)=e(\mathfrak l/\ell)\) 于 \(M\) 内素于 \(p\)，故添 \(A^{1/p}\) 在每个此类上素处均给分歧指数 \(p\)，同时把全部标签比值的赋值变成 \(p\) 倍。所有 \(q\ne p\) 处遂只对局部单位开 \(p\) 次根，惯性平凡。各 \(p\) 上素的局部开根来自所设实际 \(W\) 全消失与 \(T\) 为局部 \(p\) 次幂。[有限对数与局部开根，§1](FIRST_CASE_ACTUAL_DERIVATIVES_AND_GROWING_LERCH_CONDUCTORS.md)

特别在任一 \(q\mid a\) 处，\(d_i/d_j\) 约化为一；在任一 \(q\mid b\) 处，约化为 \(\zeta_\ell^{i-j}\)。这两个剩余值都是 \(p\) 次幂，\(q\ne p\) 时 Hensel 引理即给完全分裂。这包括 \(q=\ell\mid ab\)。加上 \(\mu_p\) 后没有实素位。Kummer 理论给定理所称的扩张。

**增长区间的推论。** 取 \(L/2<\ell\le L\) 的全部奇素数，假定所述实际窗口与和界成立。则
\[
 r\ \ge\ \frac{L/2-1}{\log L}
 \left(\sum_{L/2<\ell\le L,\ \ell\text{ 奇素}}\log\ell-\log\log_2 H\right)_+ .
\]
这是从 (2) 扣除无贡献素的权重，再用各有贡献素满足 \(\ell-1\ge L/2-1\) 得到的。当 \(L\to\infty\) 且某固定 \(\delta>0\) 满足 \(\log\log_2H\le(1/2-\delta)L\)，素数定理给 \(r\gg_\delta L^2/\log L\)。若原点高度超过这段范围，(1) 仍保留对两个端点的逐素赋值信息。这里的类群方向来自原坐标根式，并要求坐标素全部分裂；已有光滑圆分单位的类群秩下界使用另一族根式。[圆分单位的秩界](FIRST_CASE_UNRAMIFIED_RANK_FROM_SMOOTH_AUXILIARY_CONDUCTORS.md)

对 \(\ell=3,5,7\) 的纯域分别计算两种全分歧情形的素理想分解；在 \(p=13\) 的平移群正则表示中，三个增广空间与常数直线合计秩十三。另在 \(q^3\) 上检查了 166 个端点比值的局部开根，并对 2,401 组赋值核对了 (1) 的乘积覆盖关系。[局部与平移表示的独立复算](verify_first_case_affine_rank_and_common_high_powers.py)
