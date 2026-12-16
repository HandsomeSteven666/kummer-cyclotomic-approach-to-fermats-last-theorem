# 六根的五个剩余方向与固定层的驯属域

假设本原第一情形存在反例，\(p\ge400^5,\ n=p^D,\ D\ge1\)，并假设六个二次因子 \(L_i/g,Q_i/g\) 都是正整数的 \(n\) 次幂。写 \(S=a+b+c>0,\ R=\mathbf Z/n,\ K=\lfloor n^{4/5}/400\rfloor\)。六根定理给出有限集合 \(\mathcal L\) 及 \(v_\ell\in R^5\)。每个 \(\ell\in\mathcal L\) 满足 \(\ell\mid S,\ \ell\nmid 6pabc,\ \ell\equiv1\bmod n\)；向量记录五个根比在 \(\mathbf F_\ell^\times\) 的剩余指数，归一化后每个分量都是单位。任删至多 \(K\) 颗素，余下的向量仍张满 \(R^5\)。以下把这些直线用于驯惯性，在 \(\mathbf Q(\sqrt[p^j]{S})\) 上逐素确定所得属域。此前第九节记录同一批素在较高圆分层上的 Frobenius；下文的惯性读数采用另一座扩张。[六根定理及高层 Frobenius，§§7–9](FERMAT_ZERO_PHASE_POWER_SUMS_AND_THE_TANGENTS_OF_THE_THREE_REAL_ROOTS.md)

## 1. 允许指定素完全分裂的五维有理扩张【本稿推导】

对每颗 \(\ell\in\mathcal L\)，取 \(\mathbf Q(\zeta_\ell)\) 唯一的 \(n\) 次子域 \(J_\ell\)。这是全实循环域，只在 \(\ell\) 处分歧，且在该处全分歧。导子两两互素给出 \(\operatorname{Gal}(J/\mathbf Q)=\bigoplus_{\ell\in\mathcal L}R\,e_\ell\)，其中 \(J=\prod_\ell J_\ell\)，\(e_\ell\) 为所选的单素惯性生成元。选择各剩余根和生成元后，先以 \(e_\ell\mapsto v_\ell\) 定义商域 \(C\)。于是 \(\operatorname{Gal}(C/\mathbf Q)=R^5\)，惯性线为 \(R v_\ell\)。改变生成元可改变商域，射影直线和以下下界不变。

设 \(T\) 为任意 \(h\) 颗不属于 \(\mathcal L\) 的有理素，其中可以有 \(p\)。若 \(5h\le K\)，可选另一商域 \(C_T\subset J\)，使全部 \(T\) 素在 \(C_T/\mathbf Q\) 完全分裂，群仍为 \(R^5\)，且除至多 \(5h\) 颗外，全部惯性生成元仍精确映到原 \(v_\ell\)。

确实，写 \(\operatorname{Frob}_t(J_\ell/\mathbf Q)=f_{\ell t}e_\ell\)，形成列
\[
             w_\ell=(f_{\ell t}v_\ell)_{t\in T}\in R^{5h}.
\]
这些列生成的子模能从原列中选至多 \(5h\) 个生成元。这是因为 \(R^{5h}\) 的任一子模至多需要 \(5h\) 个生成元，再在子模模 \(p\) 的商上选基并提升。记所选指标为 \(B\)，取 \(\alpha_\ell=1\) 于 \(B\) 外，用 \(B\) 上适当的 \(\alpha_\ell\in R\) 使 \(\sum\alpha_\ell w_\ell=0\)。以 \(e_\ell\mapsto\alpha_\ell v_\ell\) 定义 \(C_T\)。等式消去每个指定 Frobenius，而 \(B\) 外的列已张满。\(B\) 内可有非单位权，各处均保留了它们的实际惯性阶。

更强地，对 \(1\le j\le D\)，\(C_T\) 的**每个** \(p^j\) 次循环子域 \(U\) 都有至少
\[
                              K+1-5h                                      \tag{1}
\]
颗全分歧的有理素。对应满射 \(R^5\to\mathbf Z/p^j\) 模 \(p\) 后为非零线性形式。若在 \(B\) 外至多有 \(K-5h\) 个非零值，则去掉它们及 \(B\)，余下的向量落入同一超平面，矛盾。对该形式取单位值意味着在 \(U\) 的惯性有阶 \(p^j\)。

三个原坐标的有理整理想 \((a_i)\) 在 \(J\) 的最大初等子域上均有平凡 Artin 符号。因 \(\ell\mid S,\ \ell\nmid abc\) 时 \(a_i\) 均为模 \(\ell\) 的 \(p\) 次幂，故在每颗 \(J_\ell\) 的 \(p\) 次子域里，\((a_i)\) 的 Artin 符号为零，乘积结论随之而来。这个断言针对整个有理理想；它允许 \((a_i)\) 内不同素的符号相消。[坐标在好素处的幂剩余，§7](FERMAT_ZERO_PHASE_POWER_SUMS_AND_THE_TANGENTS_OF_THE_THREE_REAL_ROOTS.md)

## 2. 每个循环子域的普通类群与指定分裂

对上节的 \(U\)，令 \(A\) 为 (1) 中实际全分歧的素集合，写 \(m=p^j\)。对 \(\ell\in A\) 取 \(J_\ell\) 中惟一的 \(m\) 次子域 \(J_{\ell,j}\)。合成 \(J_{A,j}=\prod_{\ell\in A} J_{\ell,j}\) 的群为 \((\mathbf Z/m)^{|A|}\)。\(U J_{A,j}/U\) 在各素均不分歧。事实上两域只在 \(A\) 上可能同时分歧；在这样的 \(\ell\)，\(U\) 已有完整的驯分歧指数 \(m\)。在严格 Hensel 化上，所有指数整除 \(m\) 的驯扩张都包含在惟一的 \(m\) 次驯扩张中。各无穷素也保持实。

因 \(U\cap J_{A,j}\) 为循环域，\(\operatorname{Gal}(UJ_{A,j}/U)\) 是 \((\mathbf Z/m)^{|A|}\) 到一个循环群的映射的核，包含至少 \(|A|-1\) 个独立的阶 \(m\) 不变因子。现在要求 \(T\) 上所有 \(U\) 素在属域中也完全分裂。\(U J_{A,j}/\mathbf Q\) 为阿贝尔扩张，且 \(T\) 在 \(U\) 全分裂，因此每个 \(t\in T\) 的所有上素只需消去同一个 Frobenius。商去至多 \(h\) 个生成元后，至少 \(|A|-1-h\) 个阶 \(m\) 因子仍存。可对群施以 \(p^{j-1}\) 后按 \(\mathbf F_p\) 维数检查该损失。故 \(U\) 的普通理想类群模掉 \(T\) 上各素类之后，有商
\[
                       (\mathbf Z/p^j)^{\max(0,K-6h)}.                 \tag{2}
\]

特别取 \(T=\{p\}\)。\(C_T\) 的每一个 \(p\) 次子域的普通不分歧 \(p\) 类域塔都无限，并可令野素在全塔完全分裂。这是固定次数 \(p\) 的结论，对任意深度 \(D\ge1\) 同时成立。记相应最大 pro-\(p\) 群的生成元数为 \(d\)，则 \(d\ge K-6\)。关系数的 Shafarevich 上界至多 \(d+p+p=d+2p\)，其中 \(U\) 的次数为 \(p\)，\(p\) 上有 \(p\) 颗指定素。因 \(p^{3/10}\ge400^{3/2}=8000\)，有 \(K-6\ge20\sqrt p-7\)，遂 \(d^2/4>d+2p\)。Golod–Shafarevich 定理排除有限群。[Hajir–Maire，§1.2，定理 1.3 与命题 1.4](https://arxiv.org/pdf/1511.09026#page=7)

## 3. 同一五维扩张移到实际坐标和的根域

回到原权 \(e_\ell\mapsto v_\ell\) 的 \(C\)。对 \(j\ge1\) 写 \(F_j=\mathbf Q(S^{1/p^j})\)，恒取正实根。令 \(k_\ell=v_\ell(S)\) 在本节表示普通正整数重数；为免与向量混淆，同一段内把剩余指数向量写作 \(\boldsymbol v_\ell\)。定义
\[
         m_{\ell,j}=p^{\max(0,j-v_p(k_\ell))}.
\]
则 \(CF_j/F_j\) 的最大处处不分歧子域之群恰为
\[
 R^5\Big/\sum_{\ell\in\mathcal L} R\,m_{\ell,j}\boldsymbol v_\ell .
                                                                         \tag{3}
\]
这里 \(j\) 不必随 \(v_p(\ell-1)\) 增长。

先证 \(F_j\) 与有理阿贝尔扩张无交。除掉 \(S\) 的全局 \(p\) 次幂后，可写 \(F_j=\mathbf Q(\alpha)\)，其中 \(\alpha^m=B>0,\ m\mid p^j\)，且 \(m=1\) 或某颗素的 \(B\) 赋值素于 \(p\)。后一情形由该赋值得 \([\mathbf Q(\alpha):\mathbf Q]=m\)。若 \(u=\sum_{r=0}^{m-1}c_r\alpha^r,\ c_r\in\mathbf Q\)，且 \(u\) 的所有共轭都实，则这些共轭 \(\sum c_r\alpha^r\zeta_m^{hr}\) 的 Fourier 反演给 \(c_r\alpha^r=c_{m-r}\alpha^{m-r}\)。对 \(1\le r<m\)，\(m\) 为奇数，\(m\nmid m-2r\)，由同一素赋值知 \(\alpha^{m-2r}\notin\mathbf Q\)，故所有 \(c_r=0\)。于是 \(F_j\) 内全实元素只有有理数。任一有理阿贝尔子域既在 \(F_j\subset\mathbf R\) 中，其所有嵌入也实，因而只能为 \(\mathbf Q\)。

在 \(\ell\in\mathcal L\) 的严格 Hensel 化上，\(S\) 的单位部分可以开 \(p^j\) 次根，\(\ell\ne p\)。故 \(F_j\) 所有在 \(\ell\) 上的完成的分歧指数恰为 \(m_{\ell,j}\)。驯惯性是循环的，基变换至分歧指数 \(m_{\ell,j}\) 的域后，其像由旧生成元的 \(m_{\ell,j}\) 次幂生成。因而 \(CF_j/F_j\) 在这些素的惯性正是 \(R\,m_{\ell,j}\boldsymbol v_\ell\)，其余处保持不分歧。商去所生成的整个子群即得 (3)。同样的公式对 \(C_T\) 成立，只须把每列换为 \(\alpha_\ell\boldsymbol v_\ell\)。

首层尤其简单。取 \(C^{(1)}\) 表示 \(C\) 的最大初等子扩张，\(W_j=\operatorname{span}_{\mathbf F_p}\{\boldsymbol v_\ell\bmod p:\ p^j\mid k_\ell\}\)。\(C^{(1)}F_j/F_j\) 内最大普通不分歧子扩张的秩恰为 \(5-\dim W_j\)。还可在**选取商之前**去掉 \(p^j\mid k_\ell\) 的素，仅以其它列构造初等商。这样的商在 \(F_j\) 上仍保持原群，且全不分歧，故原 \(F_j\) 自身的普通类群有秩至少
\[
      \dim_{\mathbf F_p}\operatorname{span}
             \{\boldsymbol v_\ell\bmod p:\ p^j\nmid k_\ell\}.           \tag{4}
\]
式 (3) 是一个预定五维域内的最大商，式 (4) 允许先重选权。若至多 \(K\) 颗好素满足 \(p^j\mid k_\ell\)，式 (4) 即给原域的五维初等类群商。反过来，若 \(\operatorname{rk}_p\mathrm{Cl}(F_j)<5\)，则至少 \(K+1\) 颗互异的 \(\ell\equiv1\bmod n\) 满足 \(\ell^{p^j}\mid S\)，从而
\[
                         S\ge (n+1)^{(K+1)p^j}.                        \tag{5}
\]
取 \(j=1\) 时，(4)–(5) 就在 \(\mathbf Q(\sqrt[p]{S})\) 上成立。更直接地，每颗 \(p^j\nmid k_\ell\) 的好素各给一个独立的普通不分歧度 \(p\) 属扩张，只须单独取 \(\mathbf Q(\zeta_\ell)\) 的 \(p\) 次子域再与 \(F_j\) 合成。这也给出不依赖各向量的总类秩下界。

若用 \(\widetilde F_j=\mathbf Q(\sqrt[p^j]{\operatorname{rad}S})\)，则所有 \(k_\ell\) 统一变为一。于是 (3) 的群为 \((\mathbf Z/p^{\min(D,j)})^5\)。\(j=1\) 时，五个初等方向无条件全数保留在次数 \(p\) 的普通属域中。用 \(C_T\) 亦然，且 \(T\) 的所有上素完全分裂。将 \(\operatorname{rad}S\) 换回 \(S\) 的代价正是 (3) 的局部因子。

对原域还能去掉 (5) 的类秩假设，换成一个明确的二择结论。令 \(u_j=\#\{\ell\in\mathcal L:p^j\nmid k_\ell\}\)。刚才构造的 \(u_j\) 个相互独立的普通属扩张均来自有理阿贝尔域。若还要求 \(F_j\) 中的所有 \(p\) 上素完全分裂，各个当地 Frobenius 只是有理素 \(p\) 在这座阿贝尔域上的同一个 Frobenius 的剩余次数幂。因此至多消去一个维数。相应的最大不分歧、野素全分裂塔的生成元数满足 \(d\ge u_j-1\)，关系数至多 \(d+2p^j\)，因 \([F_j:\mathbf Q]\le p^j\)。若此塔有限，定理 1.3 给
\[
                     u_j\le 3+2\sqrt{1+2p^j}.
\]
若塔平凡则同一结论由 \(u_j\le1\) 直接成立。现取固定首层 \(j=1\)。前提下 \(\#\mathcal L\ge K+5\)，又 \(K\ge20\sqrt p-1\)。于是只要首层的上述塔有限，至少 \(M=\lfloor4K/5\rfloor\) 颗互异素满足 \(\ell^p\mid S,\ \ell\equiv1\bmod n\)。按递增次序有 \(\ell_i\ge ni+1\)，所以
\[
              H>S>\big(n^M M!\big)^p,\qquad M=\lfloor4K/5\rfloor .       \tag{6}
\]
这是在原坐标和的固定首层得到的高度二择。指数 \(p\) 的幂来自这些素在实际整数 \(S\) 中的重数。[Shafarevich 上界与 Golod–Shafarevich 判据](https://arxiv.org/pdf/1511.09026#page=7)

## 4. 两个艾森斯坦取向在同一颗素上的投影

设 \(F=\mathbf Q(\rho),\ \rho^2+\rho+1=0\)。对互异的 \(i,j,k\)，确切的分解是
\[
 L_j-\rho L_k=(a_j-\rho^2 a_k)(a_j+\rho^2 a_k+\rho a_i).
\]
第一因子是 \(Q_i\) 的一个艾森斯坦轴，第二因子的范数是 \(S^2-3\sum_{j<k}a_ja_k\)。已经开根时，三个整数根 \(y_i^n=Q_i/g\) 正好是三个轴根 \(A_i\) 的范数，即 \(y_i=A_i\bar A_i\)。在共同分裂且两取向都可读的好素上，固定同一个 \(\xi\)，则 \(y_i/y_3\) 的两个剩余指数是 \(A_i/A_3,\bar A_i/\bar A_3\) 的相应两列之和。两列之和固定后仍可独立变动两个坐标，分别把一侧加 \(u_i\)、另一侧减 \(u_i\)。在这里范数恒等式的核恰为秩二；另外三个 \(x_i/y_3\) 的读数不出现在这个范数映射中。单独取此线性投影不能排除六根的五维张成。[轴根的两取向及其局部剩余约束，§§1–3](FERMAT_EISENSTEIN_SUCCESSOR_AND_SPLITTING_AT_THE_COORDINATE_SUM.md)

所得普通类群属于 (2) 的循环子域、实际的 \(F_j\)，或明确标出的 \(\widetilde F_j\)。这些域由坐标和及其好素确定。要排除假想整数点，仍需在同一个域证明与上述实际类群商或重数界相冲突的上界。

[独立算术核验](verify_five_residue_directions_in_fixed_genus_fields.py) 在 \(n=49\) 取 35 颗实际圆分导子并计算有理素 2 的各局部 Frobenius，检查改权后 2801 个次数七的循环商，最小全分歧素数为六。另核对四个根域层的 Smith 不变因子及 §4 的两个多项式恒等式。此处的测试向量用来检验有限群运算。
