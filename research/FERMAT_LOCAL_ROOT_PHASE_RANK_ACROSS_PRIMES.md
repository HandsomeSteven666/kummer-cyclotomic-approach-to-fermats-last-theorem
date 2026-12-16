# 三个非线性余因子上跨素数的开根相位秩

后续已将正则偶权上的单颗有向素投影主理想化，得到不含野项的驯互反、单权 Jacobi 和矩阵，以及两坐标共同满足的重数核。[有向主理想与六方向互反](FERMAT_PRIMARY_ORIENTED_PRIMES_AND_TAME_RECIPROCITY.md)

两种情形在 \(p\ge2\,147\,483\,867\) 时，每个有向对 \(R_a\leftarrow R_c\) 的每个正则偶权都在 \(R_a\) 中超过 \(0.999\log z\) 的对数重数上给非零读数。[六方向和唯一标记 (H271)–(H278)](INDEPENDENT_PROOF_GAP_AUDIT.md#all-six-families-at-the-cofactor-primes)。 这里 \(z=\max(|a|,|b|,|c|)\)。若 \(\log z\ge2.4p^3\log p\)，在每颗素数上方任取一个代表的相位在单族中仿射满秩。 [两个平方类与代表秩的新门槛](INDEPENDENT_PROOF_GAP_AUDIT.md#both-square-classes-at-each-active-weight)。

设 \(p\ge37\) 为素数，\(a^p+b^p+c^p=0\) 为假想本原非零整数解。固定坐标 \(a\)。令 \(R_a^p=(b^p+c^p)/((b+c)p^{[p\mid a]})\)，\(H=\max(|a|,|b|,|c|)\)，\(n=p-1,\ g=n/2\)。每颗 \(\ell\mid R_a\) 都是 \(1\bmod p^2\)，且 \(R_a>H^{1/2}\)。本文使用[双族范数判据的系数与高度估计](FIRST_CASE_ODD_ROOTS_AND_SPLIT_PRIME_POWERS.md)。所有结论均逐坐标成立，也涵盖第二情形的分歧坐标。

**结论。** 对每颗 \(\ell\mid R_a\)，在 \(K=\mathbf Q(\zeta_p)\) 中任取一处 \(\mathfrak q_\ell\mid\ell\)。在同一个空间的对偶中，可实际读出一个线性泛函 \(\phi_{\mathfrak q_\ell}\)，其定义是把全局 \(p\) 次根约化到所选素处。任意选择上方素以后，这些泛函的仿射包维数 \(f_a\) 均满足
\[
                 f_a+1>\frac{p^{1/12}}{8192\log p}\qquad(p\ge2^{96}).       \tag{1}
\]
选取全部上方素所得线性包的维数还满足 \(D_a\ge n/12-O(n/\log p)\)。对充分大的素指数，\(R_a\) 中只读出至多 \(\lfloor\log p/(96\log64)\rfloor\) 个非平凡字符分量的所有素数幂之积至多为 \(H^{O(p^{-1/32})}\)。这三个结论分别约束不同有理素数之间的独立性、所有共轭读数的总秩，以及单颗有理素数同时读出的权重。

## 1. 在同一空间中定义各处的相位

令 \(V_{\mathbf Z}=\mathbf Z^{2g}\)，两族标签各取 \(1\le j\le g\)，负标签表示相反的基向量。对 \(v=b,c\)，把标签送到
\[
 U_{v,j}=\frac{1+(a/v)\zeta^{-j}}{1+(a/v)\zeta^j}.
\]
记乘性延拓为 \(U^A\)。\(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 在标签上按乘法带符号地置换，\(U\) 与此作用可交换。记 \(V=V_{\mathbf Z}/pV_{\mathbf Z}\)，
\[
 \Lambda=\{A: U^A\in K^{\times p}\},\qquad
 S=\Lambda/pV_{\mathbf Z},\qquad \rho=\dim V-\dim S\le n/4+3.
\]
最后一式用两族共用的奇伪单位空间及相对类数上界，见原判据 (7)。在代数闭包给每个标签任取一个 \(p\) 次根，乘性延拓为 \(m_A\)。对 \(A\in\Lambda\)，\(m_A\in K\)，且 \(m_{pE}=U^E\)。作如下规范化
\[
 w(A)=\frac{U^A}{\prod_{\sigma\in\Delta}\sigma(m_{\sigma^{-1}A})}
                         \qquad(A\in\Lambda).
\]
因为 \(p-n=1\)，有 \(w(A)^p=U^A,\ w(pE)=U^E\)，且 \(w(\sigma A)=\sigma w(A)\)。比值 \(w(A)/m_A\) 给出 \(S\to\mu_p\) 的线性映射，可从 \(S\) 延拓到 \(V\)。用这个延拓逐标签调整原先的根，遂可取 \(m_A=w(A)\) 对全部 \(A\in\Lambda\) 同时成立。

当 \(\ell\mid R_a\) 时，所有 \(U_{v,j}\) 都约化为一，\(\zeta\) 的约化有精确阶 \(p\)。由
\[
             w(A)\equiv\zeta^{\phi_{\mathfrak q}(\bar A)}
                        \pmod{\mathfrak q}\qquad(A\in\Lambda)
\]
得到 \(\phi_{\mathfrak q}\in S^*\)。它在 \(pV_{\mathbf Z}\) 上为零正是因为 \(w(pE)=U^E\)。写 \(\chi(\sigma)\) 为模 \(p\) 圆分特征，则
\[
 \phi_{\sigma\mathfrak q}=T_\sigma\phi_{\mathfrak q},\qquad
              (T_\sigma\phi)(x)=\chi(\sigma)\phi(\sigma^{-1}x).          \tag{2}
\]
换另一组等变根会给全部 \(\phi\) 加上同一个 \(T\)-不变泛函。因此仿射关系和所有非平凡权重分量与选择无关，线性包的界对每一种选择都成立。

局部斜率也可确切定位。令 \(e_\ell=v_\ell(a)\)。在每个 \(\mathfrak q\mid\ell\) 存在唯一 \(j\ne0\bmod p\) 满足 \(-b/c\equiv\zeta^j\bmod\mathfrak q^{pe_\ell}\)，因为 \((-b/c)^p-1=(a/c)^p\)，而不同单位根模 \(\mathfrak q\) 两两不同。非零性来自 \(\ell\nmid b+c\)。在共轭素处，标号按 (2) 所用的群作用置换，固定一个标号只选出一个上方素。因此把二元展开中的 \(a/(pc)\) 换成带固定单位根的 \(a/(pb)\) 可以在这一个素处使用；同时保留许多上方素时，下面仍消去所有低阶二元项。

## 2. 同时观测任意多个有理素数

令 \(\mathcal P\) 为 \(R_a\) 的任意一部分有理素因子，每颗指定 \(k_\ell\) 个不同上方素。令 \(D\) 为这些素处所有 \(\phi\) 的线性包维数，\(X=H^{1/p},\ B=\lfloor X/(4p)\rfloor\)。设 \(M,N,t\) 为正整数，\(M\le p,\ 2\le N\le g,\ 1\le t<N\)。若
\[
\begin{split}
 (M+1)^n&>p^{\rho+D}\binom{n+N-2}{n},\\
 (B+1)^N&>(5NnB)^{t(t+1)/2}p^{4(t-1)t(t+1)/3},
\end{split}                                                            \tag{3}
\]
则
\[
       \prod_{\ell\in\mathcal P}(\ell^{e_\ell})^{t k_\ell/n}
             \le N nB (R_b R_c)^{gM/n}.                               \tag{4}
\]
为证，把标签盒 \([0,M]^n\) 按模 \(p\) 的子空间 \(S_0=S\cap\bigcap\ker\phi\) 分为余类。商空间维数恰为 \(\rho+D\)。同一余类的两列相除即 \(w(A-A')\)，在**全部**被选素处同时约化为一。因此，原双族判据的选列计数在此恰可用 (3) 第一行。它选出 \(N\) 列，使每个较早的列有一项指数严格小于所有后选列。第二行给非全零的小系数消去总次数小于 \(t\) 的二元项；因两个非高余因子均大于 \((nB)^n\)，上述严格重数经根理想的范数保证实际和非零。其 \(p\) 次方在 \(K\) 中。在每个指定素处它至少有赋值 \(pte_\ell\)，分母理想范数由 \((R_bR_c)^{pgM}\) 控制。取范数再开 \(np\) 次根即得 (4)。这保留了原判据的非零性证明，也解释了为何 (3) 第一行可以与所观测的素数个数无关。

若所有 \(k_\ell=k\ge1\)，置 \(W=\prod_{\ell\in\mathcal P}\ell^{e_\ell}\)，则
\[
                  \log_H W <\frac{2gM+3}{t k}.                       \tag{5}
\]
这里 \(\ell\mid R_a\) 的重数 \(e_\ell=v_\ell(R_a)\)，由整数线性因子与非线性根互素而得。式 (5) 用 \(NnB<X^2,\ R_b,R_c\le p^{1/p}X^{p-1},\ X>p^2/4\) 于 (4)。

## 3. 任意选取代表素时的仿射独立性

令 \(F\subset S^*\) 为维数 \(f\) 的任意仿射子空间。令 \(W_F\) 为 \(R_a\) 中有某个上方素满足 \(\phi_{\mathfrak q}\in F\) 的所有素数幂之积。若 \(p\ge2^{96}\)，则
\[
                 \log_H W_F \le
                    \frac{4096(f+1)\log p}{p^{1/12}}.                 \tag{6}
\]
给每颗被计素数选择这样的 \(\mathfrak q\)，再对所有素数统一选择 \(k\) 个群元素的共轭素。每个有理素完全分裂，故各自取得 \(k\) 个不同素。由 (2)，所选泛函全在这 \(k\) 个 \(T_\sigma F\) 的并中，因此 \(D\le k(f+1)\)。

取 \(M=\lceil2p^{1/4+3/n}\rceil\le4p^{1/4}\)，\(N=\lfloor g/8\rfloor,\ t=\lfloor(N/16)^{1/3}\rfloor\ge p^{1/3}/16\)，令 \(k=\lfloor g/(8(f+1)\log p)\rfloor\)。若 \(k\ge1\)，则 \(k\ge g/(16(f+1)\log p)\) 且 \(D\le g/(8\log p)\)。原判据证明 (11) 的两条严格计数不等式遂给 (3)。由 \(2gM+3<9g p^{1/4}\) 代入 (5) 即得 (6)。若 \(k=0\)，(6) 的右端已大于一，直接用 \(W_F\le R_a<H\)。取 \(F\) 为所有任意代表读数的仿射包，并用 \(R_a>H^{1/2}\) 即得 (1)。

特别地，若 \(f+1<p^{1/12}/(8192\log p)\)，则总有一颗新的有理素，使其**全部**上方素的读数都在指定的 \(F\) 之外。对任意选择上方素所得的 \(m+1\) 个仿射独立读数 \(\phi_0,\ldots,\phi_m\)，还可在 \(\Lambda\) 中取 \(A_1,\ldots,A_m\)，使第 \(j\) 个根在第 \(i\) 处与第零处的相位指数之差为 \(\delta_{ij}\)。这是 \(m\) 个独立线性形式 \(\phi_i-\phi_0\) 给出的满射 \(S\to\mathbf F_p^m\)。

## 4. 全部共轭素的秩与单颗素数的权重

对任意 \(\mathcal P\) 选取全部上方素，令 \(D\) 为对应的秩。只要 \(\rho+D\le n/2\)，在 (3) 可取
\[
     M=\lceil 2p^{(\rho+D)/n}\rceil,\quad
     N=\lfloor g/8\rfloor,\quad t=\lfloor(N/16)^{1/3}\rfloor.
\]
因为 \((M+1)^n/p^{\rho+D}>2^n\)，选列计数成立；系数界与上节相同。现在 \(k=n\)，由 (5) 有绝对常数 \(C\) 使
\[
       \log_H W \le C p^{(\rho+D)/n-1/3}.                             \tag{7}
\]
对 \(\mathcal P\) 取全体，\(R_a>H^{1/2}\) 给 \(\rho+D_a\ge n/3-O(n/\log p)\)；若 \(\rho+D_a>n/2\) 此下界直接成立。由 \(\rho\le n/4+3\) 得本文所述 \(D_a\) 界。在 \(L=\log_p X\ge\sqrt p\) 时，原判据 (8) 的高度估计还允许 \(t\gg\sqrt p\)，故同一论证把 \(n/3\) 换成 \(n/2\)。这里仅改变系数消去阶及其第二条计数，权重空间和相位均使用同一定义。

在 \(T\) 作用下，\(S^*\) 仅有偶权，每个权重的重数至多二。事实上每族带符号标签给一次全部奇字符，取对偶再扭以 \(\chi\) 把它们送至偶权；由于 \(p\nmid n\)，子空间取对偶不会增加任何重数。因此全体共轭至少读出 \(n/24-O(n/\log p)\) 个不同权重。

对单颗 \(\ell\)，记 \(w_\ell\) 为 \(\phi_{\mathfrak q}\) 的非平凡 \(T\)-权重中投影非零的个数。(2) 保证它与上方素无关。令 \(h=\lfloor n/48\rfloor\)，在全部 \(g-1\) 个非平凡偶权中均匀选 \(h\) 个组成 \(J\)，另加入平凡权。任一给定 \(J\)，只计非平凡权都在 \(J\) 中的素数，则 \(D\le 2(h+1)\)。式 (7) 给出相应的 \(\log_H W_J\ll p^{-1/24}\)。这里地板和 \(\rho\) 中的常数只引入有界因子 \(p^{5/n}\)。

若 \(w_\ell\le m=\lfloor\log p/(96\log64)\rfloor\)，充分大的 \(p\) 满足 \(m<h/2\)，则该素被计入的概率至少为 \((h/(2g))^{w_\ell}\ge64^{-m}\)（包含空权重集时概率为一）。对非负和 \(\log_H W_J\) 取期望得到
\[
       \sum_{\substack{\ell\mid R_a\\w_\ell\le m}}
               \frac{v_\ell(R_a)\log\ell}{\log H}
               \ll 64^m p^{-1/24}\le p^{-1/32}.                     \tag{8}
\]
特别地，由 (6) 对单点、(8) 及 \(R_a>H^{1/2}\)，具有 \(w_\ell>m\) 的有理素本身也至少有 \(\gg p^{1/12}/\log p\) 颗。更强地，对这些素任取代表所得的仿射包维数加一也是此量级的下界，因为它们的素数幂乘积对充分大的 \(p\) 大于 \(H^{1/3}\)。式 (1)、(7)、(8) 均容许有大量高维相位实际出现。要推出矛盾，仍须从整数点或互反律给出这些读数的上界或额外依赖关系。

## 5. 同时保持有限处费马等式时的局部自由度

这里给出可检验的边界。任取有限多个 \(\ell\equiv1\bmod p^2\)，在每颗选一处 \(\mathfrak q_\ell\)，指定精度 \(P_\ell\ge1\) 和任意两个长度 \(g\) 的相位向量。可在每颗 \(\ell\) 处取一个真正的 \(\mathbf Z_\ell\) 费马点 \(a_\ell,b_\ell,c_\ell\)，并在 \(K\) 内构造两个范数至实子域为一的元素 \(z_b,z_c\)，满足如下两项。

* 对 \(v=b,c,\ 1\le j\le g\)，\(z_{v,j}=\sigma_j z_v\) 在 \(\mathfrak q_\ell\) 的相位为预先指定的第 \(j\) 个值。
* 在每个选定有理素数的**所有**上方素，\(z_{v,j}^p\) 与由该局部费马点计算的 \(U_{v,j}\) 模 \(\ell^{P_\ell}\) 一致。

为证，取 \(a_\ell=\ell^e,\ b_\ell=1,\ c_\ell=-\xi(1+a_\ell^p)^{1/p}\)，其中 \(e\ge1\)、\(\xi\) 为任意非平凡局部 \(p\) 次单位根，幂根取约化为一的支。于是局部等式精确成立，且 \(\ell\nmid b_\ell+c_\ell\)。在 \(\mathfrak q_\ell\) 处，对每个 \(j=1,\ldots,g\) 取 \(U_{v,j}\) 约化为一的唯一 \(p\) 次根，再乘指定相位的单位根，记所得值为 \(y_{v,j}\)。置 \(y_{v,-j}=y_{v,j}^{-1}\)。对每个 \(v\) 在 \(\sigma_j^{-1}\mathfrak q_\ell\) 处给 \(h_v\) 指定使 \(\sigma_j h_v\equiv y_{v,j}\pmod{\mathfrak q_\ell^{P_\ell}}\) 的剩余类；在 \(\sigma_{-j}^{-1}\mathfrak q_\ell\) 处给 \(h_v\) 指定一。所有指定处两两不同。中国剩余定理给出 \(h_v\in O_K\)，取 \(z_v=h_v/\overline{h_v}\) 即可。模 \(\mathfrak q_\ell\) 的相位完全相符，任一其余上方素处的 \(p\) 次幂条件由共轭与倒数得到。

这项构造中的全局元素 \(z_{v,j}^p\) 只在指定精度内吻合圆分比。真实整数解还要求 \((1-U_{v,1})/(U_{v,1}\zeta-\zeta^{-1})=a/v\) 在全局同时还原为两项有理数，并满足同一个费马等式。该构造表明，任意有限组局部费马等式、等变性和共轭取倒数这三项允许任意预设的相位表；欲给 (1) 一个冲突的上界，还需要使用这些全局条件。

## 6. 在共同圆分层读取实际 Frobenius

令 \(d_\ell=v_p(\ell-1)\ge2\)。给定 \(d\ge2\)，置
\[
       K_d=\mathbf Q(\mu_{p^d}),\qquad
       E_d=K_d\bigl(w(A)^{1/p^d}: A\in\Lambda\bigr).
\]
\(\Lambda\) 有限生成，只需给一组整基开根。\(E_d/K_d\) 为有限阿贝尔扩张，其 Galois 群由对全部 \(w(A)\) 的 Kummer 配对忠实表示。\(\ell\mid R_a\) 处这些根式的底数都是单位且 \(\ell\ne p\)，所以不分歧。取 \(\mathfrak Q\mid\mathfrak q\mid\ell\)，令 \(F_{\mathfrak Q}\) 为算术 Frobenius。则在上述忠实表示中有
\[
  F_{\mathfrak Q}(A)=
  \begin{cases}
   1,&d<d_\ell,\\
   \zeta^{c_\ell\phi_{\mathfrak q}(\bar A)},&d\ge d_\ell,
  \end{cases}
  \qquad c_\ell=(\ell-1)/p^{d_\ell}\pmod p\ \in\mathbf F_p^\times .      \tag{9}
\]
事实上 \(\mathfrak Q\) 的剩余次数为 \(f_\ell=p^{\max(0,d-d_\ell)}\)。取 \(y^{p^d}=w(A)\)，则 \(F_{\mathfrak Q}(y)/y\) 在剩余域等于 \(w(A)^{(\ell^{f_\ell}-1)/p^d}\)，而 \(\mu_{p^d}\) 在此约化为单射。当 \(d<d_\ell\)，指数被 \(p\) 整除；当 \(d\ge d_\ell\)，将 \(1+p^{d_\ell}c\) 依次升到 \(p\) 次方，每一步首个非零 \(p\) 进数字保持为 \(c\bmod p\)，这就给出 (9)。它也证明在同一 \(\mathfrak q\) 上方选取不同 \(\mathfrak Q\) 得到完全相同的元素。[Kummer 配对与幂剩余符号](https://websites.math.leidenuniv.nl/algebra/Stevenhagen-Kummer.pdf)

取 \(d=\max_{\ell\mid R_a}d_\ell\)。则由全部这些 Frobenius 在 \(\operatorname{Gal}(E_d/K_d)\) 中**生成的子群**是初等阿贝尔群，秩恰为 \(D_a\)，因而至少为 \(n/12-O(n/\log p)\)。对每颗有理素仅取一处时，其生成子群秩也至少为 (1) 的右端减一。理由是 (9) 只对各行乘非零标量，保留线性秩。这里断言的是指定素数实际生成的子群。若预先固定 \(d\)，同理得到的秩 \(D_d\) 恰为 \(d_\ell\le d\) 的那些相位行的总秩。故只要 \(\rho+D_d\le n/2\)，便有
\[
  \log_H\!\prod_{\substack{\ell\mid R_a\\d_\ell\le d}}\ell^{e_\ell}
                         \le C p^{(\rho+D_d)/n-1/3}.                  \tag{10}
\]
此式把限制某个固定层的 Frobenius 秩，直接转成提高 \(R_a\) 其余素数的分裂深度。

**根理想整体延拓的抵消。** 对固定非零标签 \(j\)，令 \(I_j^p=(b+c\zeta^j)\)，在 \(p\mid a\) 时以 \((b+c\zeta^j)/(1-\zeta^j)\) 取代右边的生成元。每个 \(\ell\mid R_a\) 在 \(I_j\) 中恰选出一个 \(\mathfrak q_\ell\)，重数为 \(e_\ell\)；因为非零标签因子在 \(p\) 外互素，且精确有一个上方素满足 \(-b/c\equiv\zeta^j\)。对任意 \(d\ge2\)，有
\[
            \operatorname{Art}_{E_d/K_d}(I_j O_{K_d})=1.               \tag{11}
\]
每个 \(\mathfrak q_\ell\) 在 \(K_d/K\) 内分成 \(p^{d-1}/f_\ell=p^{\min(d,d_\ell)-1}\) 个素，都是非分歧的。它们在 (9) 给出同一个至多 \(p\) 阶的元素，而个数被 \(p\) 整除。因此 (11) 在每颗有理素的纤维内已经成立。特别地，借 \(I_j^p\) 主理想化后再把整个理想延拓到 \(K_d\)，这个 Artin 计算不能提供不同有理素间的新消去关系。若对每个 \(\mathfrak q_\ell\) 只取一处 \(\mathfrak Q_\ell\)，该乘积的 Artin 值则由 \(\sum_{d_\ell\le d}e_\ell c_\ell\phi_{\mathfrak q_\ell}\) 精确给出；真实反例中这一有向和受哪些额外约束仍待证明。

## 7. 这些 Frobenius 在何处产生的惯性群中

对 \(v=b,c\) 置 \(h_v'=\min_{\ell'\mid R_v}v_p(v_{\ell'}(R_v))\)。令 \(T_d\) 为 \(E_d/K_d\) 中由 \(R_bR_c\) 上方全部惯性群生成的子群。在 \(d>\max(h_b',h_c')\) 时，忠实 Kummer 表示中有
\[
   \{\, A\mapsto\zeta^{\psi(\bar A)}:\psi\in S^*\,\}
                \ \subseteq\ T_d.                                    \tag{12}
\]
特别地，满足此条件时，来自 \(R_a\) 的**全部** Frobenius 在商群 \(\operatorname{Gal}(E_d/K_d)/T_d\) 中消失。可把 \(d\) 同时取到至少 \(\max_{\ell\mid R_a} d_\ell\)，所以第 6 节的大秩与 (12) 在同一层同时成立。

为证，给 \(2g\) 个标签逐个选取一处惯性。族 \((a,b)\) 的非高根理想由 \(R_c\) 支撑，选取达到 \(h_c'\) 的一颗 \(\ell'\mid R_c\)，令 \(m=v_{\ell'}(R_c)\)。对指定正标签 \(j\)，在 \(K\) 取它的正根理想上方一处 \(\mathfrak r\mid\ell'\)。全部正负根理想两两互素，另一个族的理想亦与此互素，而 \(\ell'\ne p\) 在 \(K_d/K\) 不分歧。故在 \(\mathfrak r\) 的任何延拓上，对所有 \(A\in\Lambda\) 同时有
\[
                  v_{\mathfrak r}(w(A))=m A_{b,j}.
 \]
若以 \(U_{b,j}\) 的分母端选标签则整体多一个负号，可换取逆生成元。这里 \(U_{b,j}=\zeta^{-2j}(a+b\zeta^j)/(a+b\zeta^{-j})\)，所以可直接从主理想式除以 \(p\) 计算赋值。

在该局部域的最大非分歧扩张中，每个单位都有 \(p^d\) 次根。取统一化元 \(\pi\)，使一个惯性元素在 \(\pi^{1/p^d}\) 上的比为 \(\zeta_{p^d}\)，其对全体 \(w(A)\) 的读数便是 \(\zeta_{p^d}^{\,m A_{b,j}}\)。因为 \(v_p(m)<d\)，存在整数 \(k\) 使 \(km\equiv p^{d-1}\bmod p^d\)，取该惯性元素的 \(k\) 次幂便得到 \(A\mapsto\zeta^{A_{b,j}}\)（固定彼此相容的单位根）。对另一族用 \(R_b\) 重复；所有坐标泛函限制至 \(S\) 张成 \(S^*\)，证毕。

更精确地，在任一 \(d\) 把支撑余因子满足 \(h_v'<d\) 的标签集合记作 \(J_d\)，并把 \(S^*\) 通过 \(\psi\mapsto(A\mapsto\zeta^{\psi(\bar A)})\) 放入全部配对的环境空间。则
\[
          T_d\cap S^*=\operatorname{span}_{\mathbf F_p}
                  \{A\mapsto A_j\bmod p\text{ 在 }S\text{ 的限制}: j\in J_d\}.
                                                                         \tag{13}
\]
上面的局部计算已经给出从右到左的包含。反向，所有这些素处的惯性都由相应的统一化元作用生成，故在 \(\mu_{p^d}\) 指数坐标内，任一元素形如 \(\sum_j c_j A_j\bmod p^d\)，其中 \(j\notin J_d\) 时 \(c_j=0\)。若属于 \(S^*\)，它在每一个 \(pE\) 上都为零。逐一取 \(E\) 为标准基向量，便得所有 \(p^{d-1}\mid c_j\)，即给反向包含。这也在某一族尚未提供惯性的较低层精确确定了商群能保留的相位方向。

式 (12) 指出普通类群路线的一个具体障碍。在足够高的层上，若对这个扩张去掉另两个坐标处的全部分歧，则 (9) 所读出的独立性也同时消失。一个可能仍含信息的对象是**保留这些惯性生成元**后，同一批整数坐标规定的 Frobenius 与其他两组惯性之间的关系。第二情形若 \(v_p(c)=3\)，已有[余因子重数推论](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)表明三个 \(R_i\) 中无一是有理整数 \(p\) 次幂，因而三个 \(h_i'\) 都为零；此时从 \(d=2\) 起便可直接使用 (12)。

[独立复算](verify_fermat_local_root_phase_rank.py)在 \(p=5,7,11\) 时分别指定 \(5,7,11\) 颗不同素数，按第 5 节构造两组全局圆分数，检查全部嵌入的 1432 项开根同余，以及 36 组精确的商空间基数。另以三种分裂深度、四个圆分层，在 \(p=3,5,7,11\) 共检查 312 项 Frobenius 首数字及理想延拓抵消。对 34 种含有互相关联标签的惯性配置，穷举群元素复核了 (13) 的交空间。这些计算检验公式和局部构造。
