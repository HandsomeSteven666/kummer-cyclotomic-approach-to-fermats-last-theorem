# 正则偶权上的有向主理想与六个方向的驯互反

后续已证明这些矩阵在任一固定精度的所有非对角条目可同时由真实分裂素数实现。对同一整数点的附加条件，现在可从完整余因子间的最大公因数与部分定向的有理重构读出。[有向符号的实现与整数点恢复](FERMAT_DIRECTED_SYMBOL_REALIZATION_AND_COFACTOR_LATTICE.md)

两种情形在 \(p\ge2\,147\,483\,867\) 时，每个有向对 \(R_a\leftarrow R_c\) 的每个正则偶权都在 \(R_a\) 中超过 \(0.999\log z\) 的对数重数上给非零读数。[六方向和唯一标记 (H271)–(H278)](INDEPENDENT_PROOF_GAP_AUDIT.md#all-six-families-at-the-cofactor-primes)。 这里 \(z=\max(|a|,|b|,|c|)\)。若 \(\log z\ge2.4p^3\log p\)，在每颗素数上方任取一个代表的相位在单族中仿射满秩。 [两个平方类与代表秩的新门槛](INDEPENDENT_PROOF_GAP_AUDIT.md#both-square-classes-at-each-active-weight)。

设 \(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(n=p-1,\ g=n/2,\ H=\max(|a|,|b|,|c|)\)。\(R_a^p=(b^p+c^p)/((b+c)p^{[p\mid a]})\)，其余两组循环定义。固定观测坐标 \(a\)，单独取圆分比族 \((a,b)\)，故其根理想由 \(R_c\) 支撑。记 \(\mathcal R=\{k=2,4,\dots,p-3:p\nmid\operatorname{num}(B_k)\}\)，\(j=g-1-|\mathcal R|\)。

**定理。** 对每颗 \(\ell\mid R_a\) 选一个上方素。在任何足够高的共同圆分层，每个 \(k\in\mathcal R\) 都能把该素的权重 \(k\) 投影主理想化，所得生成元在 \(p\) 处为所需的局部幂。用它可将该素的开根相位投影完全写为 \(R_c\) 的素数上的驯幂剩余符号，见 (3)。对 \(p\ge2^{96}\)，每一个有向对 \(R_a\leftarrow R_c\) 都有超过 \(g/(12\log p)\) 个不同的正则偶权使这一互反式非零。结论逐一适用于六个有向对，两种费马情形均无须预设大高度。若 \(\log_p H\ge p^2\)，每个有向对至多遗漏 \(O(p/\log p)\) 个正则偶权。第 5、6 节将其落实为可直接用两个有限域求出的 Jacobi 和矩阵；来自另两坐标的行必须同时消去同一个源重数向量的低位。

## 1. 圆分塔的正则射线分量

记 \(K_d=\mathbf Q(\mu_{p^d}),\ K=K_1,\ \Delta\) 为固定的阶 \(n\) Teichmüller 子群，\(\omega\) 为其特征，\(e_k=n^{-1}\sum_{\sigma\in\Delta}\omega(\sigma)^{-k}\sigma\)。令 \(\lambda_d\) 为唯一的 \(p\) 素。对每个 \(d\ge1,\ N\ge1,\ k\in\mathcal R\)，有
\[
                   e_k\,\mathrm{Cl}_{\lambda_d^N}(K_d)\{p\}=0.             \tag{1}
\]

先在普通类群写 \(A_d=\mathrm{Cl}(K_d)\{p\}\)。由 Herbrand 的必要方向，\(e_{1-k}A_1=0\)。这个消失传到每层。事实上 \(d>1\) 时令 \(\tau\) 生成 \(\Gamma=\operatorname{Gal}(K_d/K)\)，取 \(K_d\) 的 \(p\)-Hilbert 类域中对应 \(A_d/(\tau-1)A_d\) 的域 \(M\)。它在 \(K\) 上阿贝尔，因为相对核是中心而商循环。在唯一的 \(p\) 素处，\(M/K\) 的惯性群同构地映到 \(\Gamma\)：底层全分歧，上层不分歧。去掉此惯性群得到 \(K\) 的不分歧阿贝尔 \(p\) 扩张；反之 \(K\) 的整个 \(p\)-Hilbert 类域与 \(K_d\) 的合成包含于 \(M\)，二者在 \(K\) 上线性无交。遂有自然的 \(\Delta\)-等变同构 \(A_d/(\tau-1)A_d\simeq A_1\)。若 \(e_{1-k}A_d\ne0\)，其模 \(p\) 上 \(\tau-1\) 幂零，余不变量必非零，矛盾。[Herbrand 的方向与指标](https://math.berkeley.edu/~ribet/Articles/invent_34.pdf) · [圆分塔的余不变量](https://swc-math.github.io/aws/2018/2018SharifiNotes.pdf)

现在假设 (1) 的左边非零，则有权重 \(k\) 的次数 \(p\) 射线商，其开根底数模 \(p\) 次幂在权重 \(1-k\)，且在 \(\lambda_d\) 外的赋值均被 \(p\) 整除。此类底数映到删去 \(\lambda_d\) 的类群的 \(p\) 阶部分，核为相应的 \(S\)-单位模 \(p\) 次幂。这里 \(\lambda_d\) 为主，删去它不改变类群。新加入的赋值方向是平凡权；普通单位的奇部只来自单位根（\(u/\bar u\) 为单位且所有复绝对值为一）。其 \(p\) 部只有权重一。奇权 \(1-k\) 两端均为零，证明 (1)。这一论证也适用于任意大的 \(N\)。

## 2. 单颗素数、单个权重的互反式

用[等变开根的构造](FERMAT_LOCAL_ROOT_PHASE_RANK_ACROSS_PRIMES.md)于单族
\[
 U_i=(1+(a/b)\zeta^{-i})/(1+(a/b)\zeta^{i}),\quad
 V_\mathbf Z=\mathbf Z^g,\quad \Lambda=\{A:U^A\in K^{\times p}\},
 \quad S=\Lambda/pV_\mathbf Z.
\]
记 \(w(A)^p=U^A,\ w(pE)=U^E\)，取乘性且 \(\Delta\)-等变的一组根。对 \(\mathfrak q\mid\ell\mid R_a\)，写 \(w(A)\equiv\zeta^{\phi_{\mathfrak q}(\bar A)}\bmod\mathfrak q\)。作用于对偶的群作用为 \(T_\sigma\phi=\omega(\sigma)\phi\circ\sigma^{-1}\bmod p\)。写 \(e_k^T\) 表示对此作用的投影，非零性与上方素的选择无关。

取 \(d\ge\max_{\ell\mid R_a}v_p(\ell-1)\)，取兼容 \(\eta=\zeta_{p^d},\ \eta^{p^{d-1}}=\zeta\)。固定 \(k\in\mathcal R\)。可选同一个 \(P_k\in\mathbf Z[\Delta]\)，使其系数模 \(p^d\) 等于 \(e_k\)，并使下式对每个 \(\mathfrak Q\mid\ell\mid R_a\) 均有解：
\[
        (Y_{\mathfrak Q,k})=\mathfrak Q^{P_k},\qquad
        Y_{\mathfrak Q,k}\equiv1\pmod{\lambda_d^{(d+2)[K_d:\mathbf Q]}}.    \tag{2}
\]
确切地，对该模数的有限射线类群，将 \(P_k\) 取成模群指数的素于 \(p\) 部分系数为零，而模群指数的 \(p\) 部分及 \(p^d\) 均同余于 \(e_k\)，中国剩余定理可逐系数完成。由 (1) 它消去整个射线类群。系数可选非负，遂得 (2)，其理想没有指定素数的 \(\Delta\)-轨道以外的因子。这里仅在每颗 \(\ell\) 选择一个 \(\mathfrak Q\)，没有对 \(\Gamma\)-纤维求和。局部对数除以 \(p^d\) 后仍在指数的收敛域内，所以 (2) 在 \(p\) 处给 \(p^d\) 次幂。

令 \(\mathfrak q=\mathfrak Q\cap K,\ c_\ell=(\ell-1)/p^{v_p(\ell-1)}\bmod p\)。对 \(\mathfrak r\mid R_c\) 在 \(K_d\) 的所有素，令 \(b_{\mathfrak r}(Y)\in\mathbf Z/p^d\) 为 \(Y^{(N\mathfrak r-1)/p^d}\bmod\mathfrak r\) 以 \(\eta\) 为基的指数。于是对每个 \(A\in\Lambda\)，
\[
 \boxed{\quad p^{d-1}c_\ell (e_k^T\phi_{\mathfrak q})(\bar A)
       =\sum_{\mathfrak r\mid R_c}v_{\mathfrak r}(w(A))\,
                             b_{\mathfrak r}(Y_{\mathfrak Q,k})\pmod{p^d}.\quad}   \tag{3}
\]
右边赋值有明确的整数意义。若 \(\mathfrak r\) 在标签 \(i\) 的正、负根理想上，则分别为 \(+A_i v_{\ell'}(R_c)\)、\(-A_i v_{\ell'}(R_c)\)，其中 \(\ell'\) 在 \(\mathfrak r\) 下；其余标签在该素处是单位。两种费马情形均如此，分歧坐标对中除去的 \(1-\zeta^i\) 在共轭比的理想中相消。

为证，计算目标素处 \(w(A)\) 的 \(p^d\) 次幂剩余符号。剩余次数为 \(f=p^{d-v_p(\ell-1)}\)，故 \((\ell^f-1)/p^d\equiv c_\ell\bmod p\)。于是单个符号为 \(\zeta^{c_\ell\phi_{\mathfrak q}(\bar A)}\)。将其在 \((Y_{\mathfrak Q,k})\) 的各素处相乘，(2) 给出 (3) 左端。对 \(w(A),Y_{\mathfrak Q,k}\) 用 \(p^d\) 次幂互反：两者理想互素，在 \(p\) 处 \(Y\) 为局部 \(p^d\) 次幂，所有无穷位均为复位。因此互易后的符号恰为 (3) 右边。这也说明换取任何满足 (2) 的生成元都给同一加权和。对原根理想的有向提升，把 (3) 按 \(\ell\) 的原重数相加即可；以下直接使用单颗素数的等式，避免不同 \(\ell\) 之间相消。[幂互反与符号约定，引理 4.1–4.2](https://websites.math.leidenuniv.nl/algebra/Stevenhagen-Kummer.pdf)

## 3. 每个方向必须实际出现多少正则偶权

给定 \(J\subseteq\mathcal R\)，记 \(W_J\) 为 \(R_a\) 中所有满足 \(e_k^T\phi_{\mathfrak q}=0\ (k\in\mathcal R\setminus J)\) 的素数幂之积，保留原重数。则对充分大的 \(p\) 一致地有
\[
            |J|\le g/(12\log p)\quad\Longrightarrow\quad W_J<H^{9/10}.    \tag{4}
\]
这里每一族单独应用，不能把两族的非零信息混在一起。

把原始 \(g\) 个标签模 \(p\) 分为两部分。每个奇权的重数为一；与 \(k\in\mathcal R\) 对应的 \(1-k\) 分量在全局幂类中消失，因为奇单位根只有权一，Herbrand 使相应根理想的类群分量消失。因此 \(S\) 包含全部这些一维分量。在对 \(W_J\) 的所有上方素比较列时，记录其余 \(j+1\) 个坐标及 \(J\) 对应的 \(|J|\) 个坐标便足够：同一记录之差在 \(S\) 内，且被所有被选素的相位泛函消去。总记录数至多为 \(p^u,\ u=j+1+|J|\)，这里不再另加全局幂类秩。

具体用[单族范数判据，式 (2)–(5)](FIRST_CASE_ODD_ROOTS_AND_SPLIT_PRIME_POWERS.md)。设 \(X=H^{1/p}>p^2/4,\ B=\lfloor X/(4p)\rfloor\)，取全部 \(n\) 个嵌入。只要
\[
 (M+1)^g>p^u\binom{g+N-2}{g},\qquad
 (B+1)^N>(5NnB)^t p^{2t(t-1)},\quad M\le p,\quad 1\le t<N\le g,
\]
即得
\[
                      \log_H W_J<\frac{gM+3}{nt}.                         \tag{5}
\]
第一式的记录数替换由上一段给出。第二式消去一个局部变量的前 \(t\) 项。单族的根理想范数 \(R_c>X^{p-1}/2>(nB)^n\) 保证所得组合在整数点非零；在 \(R_a\) 的每颗被选素处该组合至少消失 \(t v_\ell(a)\) 阶。当 \(p\mid c\) 时非高理想用分歧因子正规化，展开仍使用原 \(U_i\)，不改变这个论证。

取 \(N=\lfloor g/2\rfloor,\ t=\lfloor\sqrt p/3\rfloor,\ M=\lceil(8/3)p^{u/g}\rceil\)。二项式的 \(g\) 次根至多 \(3\sqrt3/2<8/3\)，例如对 \(\binom{g+N}{N}\) 用二项展开在 \(N/g\le1/2\) 的熵界。又 \(B\ge p/32,\ \log_p(5Nn)\le3\)。第二式由 \((N-t)\log_p B>3t+2t(t-1)\) 得到：两侧除以 \(p\) 后左端下极限至少为 \(1/4\)，右端趋于 \(2/9\)。

此处要保留相对类数界中的常数。由经典 \(p^j\mid h^-\) 及奇字符平方平均，
\[
          p^{(j+1)/g}\le (2p^2)^{1/g}\sqrt{p/24}.
\]
这两个估计有只用类数公式与 Kummer 同余的推导。[相对类数界与整数整除性，式 (1)–(3)](LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md)
若 \(|J|\le g/(12\log p)\)，则 \(M=O(\sqrt p)\)，且 (5) 右端上极限至多 \(4e^{1/12}/\sqrt{24}<9/10\)。显式地，\(p\ge2^{96}\) 时 \(\log_p B\ge1-5/96,\ N-t>0.249p,\ 3t+2t(t-1)<0.224p\)，满足第二条计数式。又 \((2p^2)^{1/g}<1.001,\ M<0.594\sqrt p,\ t>0.3332\sqrt p\)，所以 (5) 小于 \(9/10\)。因 \(R_a>X^{p-1}/2=H^{1-1/p}/2\)，所有实际非零权重不能包含在这样的 \(J\) 中。这证明开头的逐方向断言。甚至对每个这样的 \(J\)，其外仍有非零正则分量的素数幂乘积在这个范围大于 \(H^{1/12}\)。

若 \(L=\log_p X\ge p\)，改取 \(t=\lfloor p/32\rfloor\)。第二计数式仍成立，因为 \(\log_p B\ge p-2\)，\(N\sim p/4\)。令 \(J\) 为实际出现的全部正则权，则 \(W_J=R_a\)。若按上式选出的 \(M>p\)，已有 \(u\ge g-O(g/\log p)\)。否则 (5) 及 \(\log_H R_a\to1\) 强制 \(M\gg p\)，得到同一下界。故 \(|\mathcal R\setminus J|=g-u=O(g/\log p)\)。在第二情形，对充分大的 \(p\)，现有圆分高度定理保证 \(L\ge p\)；第一情形的 (4) 不使用这一外部输入。[Mihăilescu–Rassias 定理 1](https://arxiv.org/html/2108.08580v1)

**有限指数。** 两列的精确判据还给出每个 \(p\ge37\) 的下界 \(|J_{\rm active}|\ge\lceil g\log_p2\rceil-j-1\)。若 \(2^g>p^u\)，可在零一指数盒内取两个不同的同记录列，直接用系数 \(1,-1\)。其根单项式之差非零：在一项指数不同的正标签处赋值不同。每处局部消去一次，原判据的共同分母范数遂给 \(W_J\le2\sqrt{R_c}<2\sqrt H<R_a\)。系数是固定的，不需第二条计数式。进一步在 \(N=\lfloor g/8\rfloor,\lfloor g/4\rfloor,\lfloor g/2\rfloor,\lfloor3g/4\rfloor,g\) 中使用 (5)，取 \(B\ge\lfloor p/16\rfloor\)，并以 \((gM+3)/(nt)\le1-2/p<\log_H R_a\) 作严格排除。对每个指数用整数幂比较确定允许的 \(t\) 和排除的 \(u\)。对 \(p<10000\) 的全部 497 个不规则素指数，每个有向对至少有两个正则权实际非零。下表只列由这些参数证得的下界。

| \(p\) | 37 | 59 | 157 | 691 | 3617 | 9923 |
|---|---:|---:|---:|---:|---:|---:|
| 每一有向对的正则权数下界 | 2 | 3 | 8 | 82 | 566 | 1674 |

## 4. 这些互反式留下什么约束

式 (3) 控制的是同一个原整数点的两个不同余因子。譬如读 \(R_a\) 使用 \((a,b)\) 族时，每个非零左端强制右边 \(R_c\) 上至少一个非零驯项；改用 \((a,c)\) 族则只涉及 \(R_b\)。再轮换观测坐标得到全部六个方向。每个正则权在单族空间中至多一维，故实际出现的权重数也是相应全部共轭行在正则部分张成的维数。

当前还缺对六组驯剩余值的共同上界，或同一素因子在正反两个方向必须满足的不相容关系。具体而言，(3) 的两边相等且非零完全可能；\(Y_{\mathfrak Q,k}\) 的零极点和 \(p\) 进性质已确定，它在另一坐标的素数上的剩余值仍携带算术信息。

大高度情形还有同时性。若 \(L\ge p\)，在全体正则权中，除 \(O(p/\log p)\) 个以外，每一个权在全部六个方向都有非零读数：对六个遗漏集合取并即可。再固定观测坐标 \(a\)。对 \(|J|=\lfloor g/4\rfloor\) 在 (5) 取 \(t=\lfloor p/32\rfloor\)，由类数上界 \(M\ll p^{3/4}\)，故 \(\log_H W_J\ll p^{-1/4}\)。在正则权中均匀选取这样的 \(J\)（对充分大 \(p\)，正则权数大于 \(g/4\)）。若某颗素只读出至多 \(m=\lfloor\log p/(32\log16)\rfloor\) 个非零正则权，它被 \(W_J\) 计入的概率至少为 \(16^{-m}\)：逐个权重的包含概率之积至少为 \((\lfloor g/4\rfloor/(2g))^m\)。取期望并对两个来向的例外相加，得到
\[
 \sum_{\substack{\ell\mid R_a:\ \text{至少一个来向}\\
                \text{读出的非零正则权不超过 }m}}
           v_\ell(R_a)\log\ell\ \ll p^{-7/32}\log H.
\]
故在同一颗素上，来自 \(R_b,R_c\) 的两组驯互反均有超过 \(m\) 个非零正则权；满足此条件的素数幂合起来占去 \(R_a\) 除上述误差外的全部对数大小。这里两组的非零权集允许不同。

## 5. 不需求射线生成元的双素数公式

式 (3) 也可完全用底层有限域的 Jacobi 和计算。设 \(s=1-k\bmod n\)，取模 \(p\) 的一个原根 \(2\le t\le p-1\)。对底域 \(K\) 中任一 \(\mathfrak v\mid q\mid R_c\)，令 \(\chi_{\mathfrak v}(x)\in\mu_p\) 在 \(\mathfrak v\) 处约化为 \(x^{(q-1)/p}\)。所有非平凡乘法特征在零处延拓为零，置
\[
 J_t(\mathfrak v)=\prod_{h=1}^{t-1}
       \left(\sum_{x\in\mathbf F_q}
             \chi_{\mathfrak v}(x)^{-h}\chi_{\mathfrak v}(1-x)^{-1}\right),
 \quad C_t=\sum_{i=1}^{p-1}\lfloor ti/p\rfloor\,\sigma_i^{-1}.
\]
零处的负次幂记号指逆特征的零延拓。则 \((J_t(\mathfrak v))=\mathfrak v^{C_t}\)。确实每个括号与其复共轭之积为 \(q\)，由非平凡 Jacobi 和的绝对值公式得到。模 \(\sigma_i^{-1}\mathfrak v\) 约化该和时，设 \(e=(q-1)/p\)，两个指数为 \((p-[hi]_p)e,(p-i)e\)。在 \(\mathbf F_q\) 展开并对 \(x\) 求和，恰在 \([hi]_p+i>p\) 时为零，否则有唯一一个次数 \(q-1\) 的项且二项式系数是单位。这里等号不可能出现。故赋值即相加时的进位，累加 \(h\) 得 \(\lfloor ti/p\rfloor\)。这也固定了所用特征的正负约定。早期手稿选取不同特征方向及固定的两三个 Jacobi 和；此处 \(t\) 选原根是为同时保留每个正则互补权。[整数根理想上的 Jacobi 因子](FERMAT_JOINT_JACOBI_WEIGHTS_ON_COORDINATES.md)

在权 \(s\) 上 \(C_t\) 作用的标量为
\[
 b_s(t)=(t-\omega(t)^s)\frac1p\sum_{i=1}^{p-1}i\,\omega(i)^{-s}.
\]
这是把 \(p\lfloor ti/p\rfloor=ti-[ti]_p\) 的第二项换元得到的。后一因子模 \(p\) 等于 \(B_k/k\)，见第 3 节所引 Kummer 同余。前一因子模 \(p\) 非零，因为 \(s\ne1\) 且 \(t\) 为原根，故 \(b_s(t)\) 是 \(p\)-进单位。取 \(D_s\in\mathbf Z[\Delta]\) 同余于 \(b_s(t)^{-1}e_s\bmod p^d\)，令
\[
                      Z_{\mathfrak v,s}=J_t(\mathfrak v)^{D_s}.
\]
其模 \(K^{\times p^d}\) 的类有权 \(s\)，其除子模 \(p^d\) 等于 \(e_s\mathfrak v\)。这两个条件唯一确定该类：若其商的全部赋值为 \(p^d\) 的倍数，根理想的类落在 \(e_s A_1[p^d]=0\)，单位核的奇部只有权一。这一唯一性在每层 \(K_d\) 也成立，由第 1 节的类群传递即可。

对上一节的 \(w(A)\) 作 \(e_s\) 投影，按相同除子的唯一性可立即写成各 \(Z_{\mathfrak v,s}^{v_{\mathfrak v}(w(A))}\) 的乘积，等式在 \(K^\times/K^{\times p^d}\) 中成立。将这式代入 \(\mathfrak Q\) 的幂剩余符号得到
\[
 p^{d-1}c_\ell(e_k^T\phi_{\mathfrak q})(\bar A)
    =\sum_{\mathfrak v\mid R_c\ {\rm in}\ K}
         v_{\mathfrak v}(w(A))\,
         \log_\eta\left(\frac{Z_{\mathfrak v,s}}{\mathfrak Q}\right)_{p^d}
                      \pmod {p^d}.                                      \tag{6}
\]
从理想权 \(k\) 转到根式权 \(s\) 是因为值群权重一。右边只需 \(R_c\) 的逐素分解、原重数及两素处的单位根标签；Jacobi 和可逐项在 \(\mathbf F_q\) 生成并在 \(\mathfrak Q\) 约化。因此所有这些加权和的前 \(d-1\) 位都必须为零，而第 3 节迫使许多互不相同的 \(k\) 在某颗 \(\ell\mid R_a\) 的最后一位非零。

还有一个逐对的转置式。把 (2) 的 \(Y\) 再提升到 \(P_k\) 次群环幂，得到 \(\widetilde Y\)；它的理想为 \(\mathfrak Q^{P_k^2}\)，其模 \(p^d\) 幂的类有权 \(k\)，且在 \(p\) 处仍是局部 \(p^d\) 次幂。对任一 \(\mathfrak v\mid R_c\) 有
\[
       \prod_{\mathfrak r\mid\mathfrak v}
              \left(\frac{\widetilde Y}{\mathfrak r}\right)_{p^d}
              =\left(\frac{Z_{\mathfrak v,s}}{\mathfrak Q}\right)_{p^d}. \tag{7}
\]
左边各素正是延拓理想 \(\mathfrak v O_{K_d}\) 的因子，\(p\) 外延拓不分歧。权 \(k\) 的根式在理想这一侧仅看互补权 \(s\)，所以可将该理想换成同余于其 \(e_s\) 投影的 \((Z_{\mathfrak v,s})\)，忽略 \(p^d\) 次幂理想。对二者应用互反，再用权 \(s\) 的根式只看 \(\mathfrak Q^{P_k^2}\) 的权 \(k\)，即得 (7)。这个转置交换的是偶权的 \(p\)-进主生成元与奇权的 Jacobi 生成元；交换两个坐标后出现的另一条费马条件仍须另行使用。

## 6. 两个坐标共用的重数核及分裂域

固定源 \(R_c=\prod_q q^{m_q}\)，令 \(\mathfrak v_q\) 是 \(I_1\) 选出的素，即 \(\zeta\equiv-a/b\bmod\mathfrak v_q\)，其中 \((a+b\zeta)=I_1^p\) 或在 \(p\mid c\) 时先除 \(1-\zeta\)。对 \(\ell\ne p\) 整除 \(ab(a+b)(a-b)\) 且 \(\ell\nmid R_c\)，取任意 \(\mathfrak q\mid\ell\) 于 \(K\)，\(f=\operatorname{ord}_p(\ell)\)，\(d_\ell=v_p(\ell^f-1)\)。在剩余域选取 \(\eta_\ell\) 为 \(\zeta\) 之上的相容 \(p^{d_\ell}\) 次单位根，即 \(\eta_\ell^{p^{d_\ell-1}}=\zeta\bmod\mathfrak q\)。按该深度计算 \(Z_{\mathfrak v_q,s}\)，并令
\[
 B^{(k)}_{\ell q}
   =\log_{\eta_\ell}\left(Z_{\mathfrak v_q,s}^{(\ell^f-1)/p^{d_\ell}}
                                        \bmod\mathfrak q\right).
\]
则**同一个**原始重数列向量 \((m_q)_q\) 满足全部同余
\[
        \sum_{q\mid R_c}B^{(k)}_{\ell q} m_q=0\pmod {p^{d_\ell-1}},
            \qquad k\in\mathcal R,\quad \ell\mid ab(a+b)(a-b).          \tag{8}
\]
式中行仍限于上述与 \(p R_c\) 互素的素。不同 \(\ell\) 允许不同深度。模 \(p\) 的矩阵项只需 \(p\) 次剩余符号，以 \(\zeta\bmod\mathfrak q\) 为基。

直接证明如下。在精度 \(p^{d_\ell+1}\) 暂记 \(T_s=\prod_q Z_{\mathfrak v_q,s}^{m_q}\)，取 \(e_s\) 的整数群环代表 \(E_s\) 并取各系数均为偶数。这可以逐系数用中国剩余定理实现。由
\[
          \operatorname{div}U_1=p\sum_q m_q(\mathfrak v_q-\bar{\mathfrak v}_q)
\]
以及奇权上除子决定幂类的唯一性，得到 \(U_1^{E_s}=T_s^{2p}\) 模 \(K^{\times p^{d_\ell+1}}\)。在 \(\ell\mid a,\ b,\ a+b,\ a-b\) 处，\(U_i\) 的约化依次为 \(1,\ \zeta^{-2i},\ -\zeta^{-i},\ \zeta^{-i}\)。这些等式对 \(\ell=2\) 的符号也成立，分母是单位。\(E_s\) 消去一次单位根权及符号，故 \(U_1^{E_s}\equiv1\bmod\mathfrak q\)。在阶的 \(p\) 部分恰为 \(p^{d_\ell}\) 的剩余乘法群中，\(T_s\) 的 \(p\) 部分因此至多有阶 \(p\)，即得 (8)。将 \(Z\) 的计算精度降回 \(d_\ell\) 不影响读数。这里把两坐标相差的线性项也纳入了测试。

设 \(h_c=\min_q v_p(m_q)\)，对 \(M\ge1\) 置
\[
 L_{c,M}=K_M\left(
     \left(\prod_q Z_{\mathfrak v_q,\,1-k}^{\,m_q/p^{h_c}}\right)^{1/p^M}:
                                          k\in\mathcal R\right).
\]
在式中用精度 \(p^M\) 的生成元，其选取不影响该域。则
\[
 [L_{c,M}:K_M]=p^{M|\mathcal R|}.
 \quad d_\ell\ge h_c+M+1
 \ \Longrightarrow\ \mathfrak q\text{ 在 }L_{c,M}/K\text{ 完全分裂}.          \tag{9}
\]
这里 \(\mathfrak q\) 仍为 (8) 中的素。为证次数，选取 \(v_p(m_q)=h_c\) 的一颗源素。在这颗源素的 \(\Delta\)-轨道上，每个底数的赋值向量都是单位倍的 \(e_{1-k}\mathfrak v_q\bmod p^M\)。\(\ell'\mid R_c\) 在 \(K/\mathbf Q\) 完全分裂，故该轨道是正则表示，各不同幂等元在 \(\mathbf Z/p^M\) 上独立，且各自有单位系数。在 \(K_M/K\) 上方仍不分歧，赋值检测保持不变。Kummer 对偶给出所列次数。分裂条件中，\(\ell^f\equiv1\bmod p^M\) 保证底层 \(K_M/K\) 在 \(\mathfrak q\) 分裂；(8) 除以 \(p^{h_c}\) 后，全部底数在其剩余域是 \(p^M\) 次幂，上层也分裂。

第二情形当被 \(p\) 整除的坐标有 \(p\)-进赋值三时，旧有[余因子重数判据](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)保证 \(h_a=h_b=h_c=0\)。三个 \(L_{i,1}/K\) 的合成域次数为 \(p^{3|\mathcal R|}\)，因为三个检测独立性的源素分别属于互不相交的余因子，另两组底数在其上赋值为零模 \(p\)。每颗源素在另外两个域完全分裂。在整数起点，三组互相分裂必须与每个有向对上许多权的下一个非零数字同时成立。

**可排除的支撑配置。** 对固定 \(k\)，给源素另选上方素只会按权 \(s\) 给相应列乘一个非零标量；给观测素换上方素或单位根基只会给行乘非零标量（模 \(p\)）。因此单权的模 \(p\) 秩可直接检验有理素数集合。若 \(d_\ell\ge2\) 的选定行给出满列秩，(8) 强制所有 \(m_q\) 被 \(p\) 整除。例如 \(p=37,\ k=2\)，源素依次为 \(5477,13691,30119\)，观测素为 \(38333,65713,82141\)，均为 \(1\bmod37^2\)。以各素的最小正原根定向后得到
\[
             \begin{pmatrix}8&11&20\\11&3&22\\18&23&34\end{pmatrix},
                 \qquad \det\equiv28\bmod37.
\]
若 \(R_c\) 的全部素因子来自这三个源素（允许个别重数为零），且三个观测素均整除 \(ab(a+b)(a-b)\)，就有 \(R_c\) 为整数 \(37\) 次幂。此配置在上述最低深度的第二情形被排除。这是一个指定支撑的排除示例。

[独立复算程序](verify_fermat_primary_oriented_reciprocity.py)还在 \(K_2=\mathbf Q(\zeta_{25})\) 逐个构造了四个不同单素轨道的权二生成元。程序用全局圆分单位调节生成元，在整数环模 \(125\) 直接乘回一，足以保证在 \(5\) 处是 \(25\) 次幂。对与它们支撑不交的全局圆分数，分别在零极点的两侧独立计算 32 组符号，全部相等，其中 24 组非零；逐对再核对 (7) 的 48 个值，40 个非零，36 个有精确阶 \(25\)。这是数域中的互反检验，所用测试数没有被当作全局费马点。
