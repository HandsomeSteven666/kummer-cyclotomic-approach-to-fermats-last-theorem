# 非圆分方向离开圆分塔后的高阶相对类

设 \(p\ge37,\ p\equiv1\bmod3,\ F=\mathbf Q(\zeta_p)^{\Delta[3]}\)，\(m=(p-1)/3\)。在三循环 A、D 型中，\(A=\mathrm{Cl}(F)\{p\}\) 纯属非平凡偶权 \(\alpha\)，\(d_p A=2\)。令 \(F^{\rm cyc}/F\) 为圆分 \(\mathbf Z_p\) 扩张，\(F_j\) 为其 \(p^j\) 次层；\(M_\infty/F\) 为共轭特征 \(\tau=\omega^3\) 的第三权射线 \(\mathbf Z_p\) 扩张。取两群的拓扑生成元 \(\sigma,\gamma\)，置 \(S=\sigma-1,\ T=\gamma-1,\ \omega_j(S)=(1+S)^{p^j}-1\)。\(C\) 统一表示普通或野素分裂类群的 \(p\) 部分，每次对全塔采用同一种约定。

记 \(A_j=C(F_j)\)，\(X_c=\varprojlim_j A_j\)，转移为理想范数。A、D 的已证圆分增长命题给 \(X_c\) 无限：具体地，\(\mathbf Q(\zeta_{p^{j+1}})\) 的 \(\omega^{1-d}\) 分量逐层严格增长，以三阶群的素于 \(p\) 的延拓与范数降至 \(F_j\)。每个 \(F_j\) 的唯一野素为主，因为可以从完全分歧的圆分域取 \(1-\zeta_{p^{j+1}}\) 的范数，故两种 \(A_j\) 相同。以下说明这条圆分增长如何迫使一个**已指定的非圆分扩张**在离开共同圆分层之后出现新类。[A、D 谱的圆分逐层增长，第 2 节](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

## 1. 双塔的第一个完整射线相对商

令 \(\mathcal K=F^{\rm cyc}M_\infty,\ D_{j,n}=F_jM_n,\ \mathcal X=\varprojlim_{j,n} C(D_{j,n})\)，\(\Lambda_c=\mathbf Z_p[[S]]\)。两塔在 \(F\) 上线性无交，因为其共同循环商上的复共轭应同时取 \(+1,-1\)，而 \(p\) 奇。记 \(\mathcal G=\mathrm{Gal}(\mathcal K/F)=\mathbf Z_p^2\)。选 \(F\) 唯一野素的一颗上方素，记其在 \(\mathcal G\) 中的惯性为 \(I\)。有 \(I=\mathcal G\)，论证如下。固定此素后，惯性到每个正规子扩张惯性的限制满射。圆分全分歧，第三权塔全分歧来自其局部射线构造，所以 \(I\) 的两坐标投影各自满射。又因 \(\mathcal G\) 阿贝尔，共轭野素具有相同惯性；\(F\) 的野素被 \(c\) 固定，故 \(I\) 是对 \(c\) 稳定的闭 \(\mathbf Z_p\) 子模。用 \((1+c)/2,(1-c)/2\) 分别投影，推出 \(I\) 包含完整的第一、第二坐标。于是每个有限子层均只有一颗野素、其剩余次数为一，每对有限子层之间也在该处全分歧。野素以外原两塔均不分歧，因而复合亦不分歧。[第三权塔在每一层的导子与全分歧](FERMAT_RANK_SIX_RAY_TOWER_AND_INTEGRAL_NORMS.md)

**定理一【本稿推导】。** 有 \(\Lambda_c\)-线性的整模同构，兼容第三权塔群作用，
\[
 \mathcal X/T^2\mathcal X \ \simeq\
       X_c\otimes_{\mathbf Z_p}\mathbf Z_p[\varepsilon]/(\varepsilon^2),
       \qquad T=\varepsilon .                                           \tag{1}
\]
右侧常数项和一次项的驯权分别为 \(\alpha,\alpha+1\)。尤其 \(T\mathcal X/T^2\mathcal X\simeq X_c(\tau)\) 是无限群。

先回顾控制。对双塔内任意有限层的包含 \(V/U\)，其群 \(P\) 为阿贝尔 \(p\) 群。有 \(C(V)_{P}=C(U)\)，箭头为范数。取 \(V\) 的相应 Hilbert \(p\) 类域 \(B\)，则 \(B/U\) 正规。其一颗野素的惯性在 \(P\) 上满射，因 \(V/U\) 全分歧；核为一，因 \(B/V\) 不分歧。因此它给截面，\(\mathrm{Gal}(B/U)=C(V)\rtimes P\)。普通型在野素只需杀去该惯性及其共轭，所得群即 \(C(V)_P\)，可以保留野素的剩余扩张。分裂型中 \(B/V\) 的野素完全分裂，故 \(B/U\) 的该分解群等于惯性；同一商也满足完全分裂条件。\(U\) 的相应类域延拓到 \(V\) 后在 \(B\) 内，其与 \(V\) 的交为 \(U\)（一边不分歧，另一边全分歧），故两种所得的商各自都是 \(C(U)\)。

更确切地，写 \(I_H\) 为闭子群 \(H\subset\mathcal G\) 的增广理想。对开子群 \(O\) 有 \(\mathcal X/I_O\mathcal X=C(\mathcal K^O)\)：在有限层等式中取原像，至多两名生成元的增广差分给闭像，紧致性给各层相容的原像。对一般闭 \(H\)，在包含 \(H\) 的开子群上取逆极限，得 \(X(\mathcal K^H)=\mathcal X/I_H\mathcal X\)，左侧按有限子层的范数逆极限定义。事实上在 \(\mathcal X/I_H\mathcal X\) 的任一有限连续 \(\mathcal G\) 模商上，\(\mathcal G/H\) 的一个开子群作用平凡，所以这些开子群增广像的交为零。特别，该控制既适用于坐标轴，也适用于在 \(\mathbf Q\) 上并不正规的方向。

圆分方向与驯群交换，且 \(A_j/SA_j=A\)。在每个其它权 \(t\ne\alpha\)，等式 \(A_j^{(t)}=SA_j^{(t)}\) 迫使该群为零，因为 \(S\) 在有限 \(p\) 群上拓扑幂零。因此各 \(A_j\) 都纯属 \(\alpha\)。\(F_j\) 仍为 CM 域、仍不含 \(\mu_p\)，且只有一颗野素。对 \(D_{j,n}/F_j\) 重用单射线的歧义类证明：底层的 \(S\)-单位全正，塔方向负，故分裂歧义类的正部是延拓像，其范数恰 \(p^nA_j\)。普通类群由野素在 \(F_j\) 为主得到同样等式。于是
\[
 TC(D_{j,n})/T^2C(D_{j,n})=(A_j/p^nA_j)(\tau),\qquad
 C(D_{j,n})/TC(D_{j,n})=A_j .
\]
两权相异，驯幂等投影将常数项与一次项整分开；\(T\) 在其间对应自然约化，平方为零。圆分群在两个分量上的作用由范数识别，且与 \(T\) 交换。先对 \(n\)、再对 \(j\) 取极限即得 (1)，相应像的闭性仍由紧致性保证。[单射线整商的两条独立证明，第 1、2、5 节](FERMAT_INTEGRAL_DESCENT_OF_THE_FIRST_RELATIVE_LAYER_AND_COORDINATE_PRIMES.md)

## 2. 每个给定非圆分方向的逐层范数商

取 \(a\in\mathbf Z_p\setminus\{0\}\)。以 \(\sigma\mapsto g,\ \gamma\mapsto g^a\) 定义 \(\mathrm{Gal}(\mathcal K/F)\to\langle g\rangle\simeq\mathbf Z_p\)，其核固定域记作 \(L(a)\)，\(L(a)_r\) 表示其 \(p^r\) 次层。令 \(s=v_p(a)\)。此塔与圆分塔恰有 \(F_s\) 为最大共同层，且 \(L(a)_s=F_s\)。它与第三权纯射线是不同的扩张。一般的 \(L(a)\) 在 \(\mathbf Q\) 上不正规，以下关于该方向的结论只使用 \(L(a)/F\) 的循环群。

**定理二【本稿推导】。** 写 \(H_s=\omega_s X_c\)。对于所有 \(k\ge1\) 均有相容的满射
\[
 \ker\!\left(C(L(a)_{s+k})\xrightarrow{N} A_s\right)
     \twoheadrightarrow \frac{H_s}{\,\omega_sH_s+p^k H_s\,}.           \tag{2}
\]
分层增长也能检出。\(L(a)_{s+k}/L(a)_{s+k-1}\) 的范数核满射到
\[
 \frac{p^{k-1}H_s+\omega_sH_s}{p^kH_s+\omega_s H_s}.                 \tag{3}
\]
特别，A、D 两型的每个 \(L(a)_{s+1}/F_s\) 都有非零相对类。

由精确控制，\(X(L(a))\) 是 \(\mathcal X\) 模去 \(\gamma\sigma^{-a}-1\)。对 (1) 取同样的商，令 \(f_a(S)=(1+S)^a-1\)，得
\[
 X(L(a))\twoheadrightarrow Y_s=X_c/f_a(S)^2X_c=X_c/\omega_s^2 X_c .
                                                                         \tag{4}
\]
这里 \(\varepsilon=f_a(S)\)，消去 \(\varepsilon\) 即给平方；\(a=p^s u,\ u\in\mathbf Z_p^\times\)，而 \(((1+\omega_s)^u-1)/\omega_s\) 的常数项为单位 \(u\)。\(g\) 在 \(Y_s\) 上作用为 \(1+S\)。将 (4) 模 \(\omega_s\) 后是 \(A_s\) 的恒等识别。相对范数核是增广像 \(\omega_s X(L(a))/\omega_{s+k}X(L(a))\)，故满射到对应的 \(Y_s\) 增广商。由于
\[
 \omega_{s+k}=(1+\omega_s)^{p^k}-1\equiv p^k\omega_s
                          \pmod{\omega_s^2},
\]
即有 (2)。同样对相邻两个增广像取商得 (3)，因此它是相邻范数核的满商。\(H_s\ne0\)，否则 \(X_c=A_s\) 有限；而 \((p,\omega_s)\) 包含于 \(\Lambda_c\) 的极大理想。对有限生成模 \(H_s\) 用 Nakayama 即得 (2) 在 \(k=1\) 时非零。

**高指数推论。** 写 \(\lambda=\operatorname{rank}_{\mathbf Z_p} X_c\)。因 \(F/\mathbf Q\) 阿贝尔，Ferrero–Washington 定理给圆分方向 \(\mu=0\)，所以 \(X_c\) 在 \(\mathbf Z_p\) 上有限生成；由 A、D 的圆分增长知 \(\lambda>0\)。存在只由该圆分模决定的 \(s_0\)，使对所有 \(s\ge s_0,\ 1\le k\le s-s_0+1\)，(2) 的右端恰为 \((\mathbf Z/p^k)^\lambda\)，(3) 的右端恰为 \(\mathbf F_p^\lambda\)。特别，对任意所给整数 \(k\)，选择足够大的 \(s\)，再任取 \(v_p(a)=s\) 的方向，就在该**单条**非圆分塔中得到阶至少 \(p^k\) 的真实相对类，并且从首次分岔开始连续至少 \(k\) 层严格增长。[Ferrero–Washington，原论文](https://doi.org/10.2307/1971116)

为证，取 \(b\ge1\)，使 \(p^b X_c\) 无挠。有限商 \(X_c/p^bX_c\) 上的圆分作用通过有限 \(p\) 群，故可选 \(s_0\) 使 \(\omega_{s_0}X_c\subset p^b X_c\)。二项式展开逐次给 \(\omega_s X_c\subseteq p^{\,s-s_0+1}X_c\) 对所有 \(s\ge s_0\) 成立。又 \(H_s\) 为 \(X_c\) 的有限指数子群，且在无挠的 \(p^bX_c\) 内，所以在 \(\mathbf Z_p\) 上自由秩为 \(\lambda\)。再将上面的包含式乘 \(\omega_s\)，得 \(\omega_sH_s\subset p^{s-s_0+1}H_s\)。代回 (2)、(3) 即得上述两个整群。

## 3. 怎样检验纯第三权的稳定分支

令 \(X_a\) 在本节专指纯第三权塔 \(M_\infty/F\) 的类群逆极限。它是 \(\mathcal X/S\mathcal X\)。若首层缺 \(\alpha\) 权，已证 \(X_a\) 有限，且令 \(\exp A=p^h\) 时 \(M_h\) 后全部类群稳定。对任何来自 \(\mathcal K\) 的 \(\mathbf Z_p\) 方向，只要它和纯第三权塔共有第 \(h+1\) 层，范数逆极限乃至全部后续层都与 \(C(M_h)\) 同构（作为由范数识别的有限群）。事实上该方向同样只有一个全分歧素，令 \(V\) 为其类群模，\(u\) 为塔生成元。第 \(h+1\) 与 \(h\) 层等阶给 \((u^{p^h}-1)V=(u^{p^{h+1}}-1)V\)。右端是左端乘一个属于极大理想的群环迹；Nakayama 迫使两者为零。因此在这些相邻方向中任何一个证明高层出现新类，都会排除纯第三权的缺权分支。定理二中的 \(s\) 衡量靠近圆分方向的深度，并未提供靠近纯第三权方向的同一深度。

另有可直接检验的二维模限制。若 \(X_a\) 有限，\(\mathcal X\) 在 \(\Lambda_c\) 上有限生成且为挠模：模 \((p,S)\) 的商有限给有限生成（紧 Nakayama），而 \(\mathcal X/S\mathcal X=X_a\) 有限，局部化于 \((S)\) 后再用 Nakayama 给零。有限生成模若有正秩则其在 \((S)\) 的局部化非零。此时 \(\mathcal X\) 在 \(\Lambda_c[[T]]\) 上没有高度一支撑。可取一个非零 \(f(S)\) 消去它，且由有限生成和行列式技巧，某个关于 \(T\) 的整首一多项式也将它消去。\(f\) 的任一素因子在加入形式变量 \(T\) 后仍为素，且不能整除该首一多项式。故一旦从算术上证得二维模有高度一支撑，缺权分支即被排除。在这里已证的 (1) 要求第二个完整 \(X_c\) 出现在一次射线分次；它可与二维支撑余维为二同时发生。[多重 \(\mathbf Z_p\) 扩张的类群支撑与杯积，Sharifi](https://arxiv.org/abs/0801.1360)

最后可直接检验上述量词界限。取 \(h_1,h_2\ge1,\ l_1=4,\ l_2=6\)，在
\[
 P=\bigoplus_{i=1}^2\mathbf Z_p[z]/z^{l_i}
\]
的第 \(i\) 项令 \(\sigma\) 乘 \(1+p^{h_i}\)，\(\gamma\) 乘截断的 \(\exp(z)\)，驯群在 \(z^j\) 上取权 \(\alpha+j\)。因 \(l_i<p\)，各分母可逆，两种作用交换，且 \(\delta\gamma\delta^{-1}=\gamma^{\tau(\delta)}\)。\(P/TP=\mathbf Z_p^2\) 无限；\(P/SP\) 是两个有限整链，最早在第 \(\max(h_1,h_2)\) 层稳定。它在首射线层模 \(p\) 有长四及长六两条链，且 (1) 对此模成立。这个代数例子说明，沿上述非圆分方向有任意高阶的相对类，与纯射线轴本身稳定在形式逻辑上相容。尚须找到作用在靠近纯射线一侧的算术输入，或证明其二维类群模具有前述高度一支撑，才可从这条道路导出费马矛盾。

## 4. 在同一个邻近方向同时处理三轴的全部坐标素

现在固定在代数局部基上的规范化。写 \(\mathfrak p\) 为 \(F\) 的野素，\(\pi_F=N_{\mathbf Q(\zeta_p)/F}(1-\zeta_p)\)。在 \(\mathfrak p\mathcal O_{F_\mathfrak p}\) 中，平凡权和 \(\tau\) 权的局部格分别由 \(p\) 和 \(w=e_\tau\pi_F\) 生成。后者的野素赋值为一，因为 \(\mathfrak p/\mathfrak p^2\) 上的特征恰为 \(\tau\)。\(w\) 是代数数：幂等投影使用有限阶的代数根单位作系数。以 \(\exp(p),\exp(w)\) 的局部互反像定出前两节的 \(\sigma,\gamma\)。\(m<p-1\) 保证指数与对数在整个 \(\mathfrak p\) 格互逆；各权的局部互反均满到相应塔群，故所给确是生成元。

**定理三【本稿由 Brumer 定理推导】。** 在上述规范化下，取非零 \(u,v\in\mathbf Z_p\cap\overline{\mathbf Q}\)，其中至少一个是 \(p\) 进单位。由 \(\sigma\mapsto g^u,\ \gamma\mapsto g^v\) 给出的方向中，任意 \(q\ne p\) 和任意 \(\mathfrak q\mid q\) 于 \(F\)，其 Frobenius 都非零。

为证，记 \(\mathfrak q\) 在两坐标中的 Frobenius 为 \((x_{\mathfrak q},y_{\mathfrak q})\)。若 \(q\) 在 \(F/\mathbf Q\) 的剩余次数 \(f>1\)，则 \(y_{\mathfrak q}=0\)，因为忠实特征 \(\tau\) 在分解群非平凡而 \(\mathfrak q\) 固定。圆分坐标非零，因为有理数 \(q^f>1\) 的 \(p\) 进单位部分不是根单位，\(\log_p(q^f)\ne0\)。若 \(q\) 在 \(F\) 完全分裂，取 \(t\ge1,\ (z)=\mathfrak q^t\)。在算术互反约定下，两个坐标同时相差一个不影响结论的符号，且
\[
 t x_{\mathfrak q}=\pm e_0\log_p z\,/p,\qquad
 t y_{\mathfrak q}=\pm e_\tau\log_p z\,/w.
\]
各 \(\delta z\), \(\delta\in\mathrm{Gal}(F/\mathbf Q)\) 的主理想支撑在两两不同的素上，故其野素对数在 \(\mathbf Q\) 上线性无关。Brumer 定理给它们在代数数上亦无关。两条字符投影的系数向量线性无关，且 \(p,w\) 为非零代数数，因此 \(x_{\mathfrak q},y_{\mathfrak q}\) 在代数数上也线性无关，特别 \(u x_{\mathfrak q}+v y_{\mathfrak q}\ne0\)。此处须先固定所述局部基，任意超越的 \(p\) 进单位重标会改变哪些斜率具有代数系数。[Brumer，On the units of algebraic number fields](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

**缺权分支的三轴推论。** 仍取 \(h=\log_p\exp A\)，固定唯一指定的混合方向
\[
            W:\quad \sigma\mapsto g^{p^{h+1}},\qquad \gamma\mapsto g .
\]
\(W_{h+1}=M_{h+1}\)，故在缺权分支第 3 节给 \(X(W)=C(M_h)\)。令 \(d_{\mathfrak q}=v_p(p^{h+1}x_{\mathfrak q}+y_{\mathfrak q})\)，由定理三总是有限。则
\[
  \text{若 }n\ge h+d_{\mathfrak q},\quad
      [\mathfrak Q]_p=0\ \text{于普通和分裂类群，对所有 }\mathfrak Q\mid\mathfrak q
       \text{ 于 }W_n .                                                 \tag{5}
\]
确实，此射线的 \(g\) 在共同的第 \(h\) 层作用与 \(\gamma\) 相同，故 \(X(W)\) 上 \((g-1)^m=0,\ p^h X(W)=0\)。每次延拓乘范数对应的群环迹为 \(p\) 乘单位，因为 \(\sum_{i=0}^{p-1}(1+T')^i\) 的末项 \(T'^{p-1}\) 已为零，其中 \(T'=g^{p^j}-1\)。范数满射，故任意层全部 \(p\) 类经过再上 \(h\) 层都主化。到第 \(d_{\mathfrak q}\) 层后，该素逐层惰性，以上各素均为该层相应素理想的延拓，从而 (5) 成立。

特别，取一个假想本原费马解三个坐标中所有异于 \(p\) 的有理素，在同一个 \(W\) 内将全部上方 \(\mathfrak q\) 的 \(d_{\mathfrak q}\) 取最大值。达到 (5) 的共同层后，任意支撑在这些素上的分式理想，其普通理想类的 \(p\) 部分都为零。此结论还包含在纯第三权塔永久分裂的线性素。对 \(q\) 在 \(F\) 中未完全分裂的情形可直接用整数计算阈值：\(y_{\mathfrak q}=0\)，且 \(v_p(x_{\mathfrak q})=v_p(q^{p-1}-1)-1\)，因为 \(p\nmid f(p-1)\) 给 \(v_p(\log_p(q^f))=v_p(q^{p-1}-1)\)，而规范化圆分坐标的分母为 \(mp\)，其中 \(p\nmid m\)。于是 \(n\ge 2h+v_p(q^{p-1}-1)\) 即足够。

式 (5) 给出了与前三节不同的单域检验。若费马点的一条不分歧字符能在所指定 \(W_n\) 中上述支撑的任一理想上给非零读数，便排除 A、D 的缺权分支。目前已知的首层 Kummer 字符经范数拉回后，其读数会随剩余次数一起消失，尚未给出这里所需的新字符。[纯第三权上非线性与线性素的区别，第 3、4 节](FERMAT_INTEGRAL_DESCENT_OF_THE_FIRST_RELATIVE_LAYER_AND_COORDINATE_PRIMES.md)

## 5. 唯一无限方向与首层链长的二择

在首层缺 \(\alpha\) 权的分支，记**分裂**相对核 \(TC(M_1)\) 的两条圆分整链长为 \(n_1\ge n_2\)。两者均小于 \(m\)，均为奇数，且彼此不同。此节先取 \(\mathcal X\) 为分裂类群双模。

**定理四【本稿推导】。** 若 \(n_1<m-1\)，则 \(T^m\mathcal X=0\)，\(\mathcal X\) 在 \(\mathbf Z_p\) 上有限生成。双塔 \(\mathcal K/F\) 内**只有圆分方向能有无限的分裂类群逆极限**，其它每一方向最终稳定。这里的方向恰为 \(\mathcal G\) 到 \(\mathbf Z_p\) 的连续满商，两个满商相差目标的单位倍时给同一域。圆分为 \(v=0\)，纯第三权为 \(u=0\)，其余为混合方向。定理二的高阶下界仅用 \(u\) 为单位且 \(v\ne0\) 的坐标图；本定理的有限性上界对每个 \(v\ne0\) 的满商成立，不涵盖 \(\mathcal K\) 以外的 \(\mathbf Z_p\) 扩张。

事实上，单射线的 \(X_a\) 在驯权 \(\alpha+m-1\) 上为零。由缺权稳定公式，首层相对核是 \(TX_a/pTX_a\)，其中该权的维数为 \(\#\{i:n_i\ge m-1\}=0\)；又这个权不是底权，故 Nakayama 给 \(X_a^{(\alpha+m-1)}=0\)。由 \(\mathcal X/S\mathcal X=X_a\) 及第三节的 \(\Lambda_c\) 有限生成性，对同一权再用 Nakayama 得 \(\mathcal X^{(\alpha+m-1)}=0\)。取纯权变量 \(Z=e_\tau T\)，它是 \(T\) 乘可逆幂级数。连续乘 \(Z\) 至多 \(m\) 次必到这个缺失权，故 \(T^m\mathcal X=0\)。对 \(T\) 幂滤过，每项 \(T^j\mathcal X/T^{j+1}\mathcal X\) 都是底商 \(X_c\) 的像，因此有限生成于 \(\mathbf Z_p\)，全模也如此。[缺权稳定群与首层两个整链长，第 2、3 节](FERMAT_STABILIZATION_OF_THE_THIRD_RAY_TOWER_FROM_ONE_MISSING_WEIGHT.md) · [链长余数与单位缺陷，第 3、4 节](FERMAT_CUBIC_LOCAL_MODULE_ON_THE_DEGREE_P_CLASS_GROUP.md)

对非圆分方向 \(L\)，取一个塔生成元 \(g\)，写 \(\sigma\mapsto g^u,\ \gamma\mapsto g^v\) 且 \(v\ne0,\ \min(v_p(u),v_p(v))=0\)。令 \(s=v_p(v)\)，其与圆分塔的最大共同子域即 \(F_s\)（\(s=0\) 时为 \(F\)）。因 \(T=g^v-1\) 与 \(U=g^{p^s}-1\) 相差单位，故 \(U^mX(L)=0\)，而 \(X(L)/UX(L)=A_s\) 有限。每个 \(U\) 分次为 \(A_s\) 的商，逐层相乘给
\[
               |X(L)|\le |A_s|^{m},\qquad
               \exp X(L)\mid(\exp A_s)^m .                              \tag{6}
\]
写 \(p^{h_s}=\exp A_s\)。因为 \(m<p-1\)，每个相邻层群环迹从共同底层开始都在 \(X(L)\) 上等于 \(p\) 乘一个单位（同第四节）。于是
\[
 C(L_{s+k})=X(L)/p^kUX(L)\qquad (k\ge0).
\]
特别，至迟在第 \(s+m h_s\) 层稳定；对于某个固定非圆分方向，若这一层后仍增长，或有一层阶已超过 (6)，即排除 \(n_1<m-1\) 子型。此阈值随共同底层 \(s\) 变化，因此与定理二在不同方向上给出的无界高阶类相容。

同一结论也适用于普通双塔。已知同一 \(M_1\) 的普通相对链长只可能比对应分裂链长多一。\(m\) 为偶而分裂链长为奇，故 \(n_1<m-1\) 实际给 \(n_1\le m-3\)，普通两条链仍都短于 \(m-1\)。普通第三权塔也属于缺权分支，在普通双模上重复上述缺失整权的证明，即得普通版的 (6) 和稳定层上界。

**边界子型。** 若首层相对分裂类数赋值 \(V=\log_p(|C(M_1)|/|A|)<m+3\)，已知首层必属缺权分支。若再有一个非圆分方向有无限分裂类群模，则不得不有
\[
                 V=m+2,\qquad (n_1,n_2)=(m-1,3).                       \tag{7}
\]
这是因为 \(n_2\ge3\)，而 \(V=n_1+n_2\)。若出现 (7)，\(M_1\) 的野素在普通类群的 \(p\) 部分必为零。按照野素类与整链长的判据，若非零，至少一条分裂链须模 \(m\) 同余 \(2k-1\)，其中 \(d=6k+1,\ 0<2k<m\)。余数 \(m-1\) 不可能，于是 \(2k-1=3,\ d=13\)。但 A、D 均要求 \(r_{-d}>0\)，而 \(B_{14}=7/6\) 和 Herbrand 定理给 \(r_{-13}=0\)（\(p\ge37\)）。故若 \(V<m+3\) 且首层野素 \(p\) 类非零，双塔内每个非圆分方向的分裂类群模都有限。[野素类的逆判据，式 (4)](FERMAT_CUBIC_LOCAL_MODULE_ON_THE_DEGREE_P_CLASS_GROUP.md) · [\(d=13\) 的 Bernoulli 排除](FERMAT_RANK_SIX_BICYCLIC_CLASS_GROUP_AND_MIXED_NORMS.md)

**边界情形还要求圆分主化。** 在缺权分支中，即使 \(n_1=m-1\)，若 \(A\) 中没有非零类在圆分塔的任一有限层主化，定理四关于唯一无限方向和 (6) 的结论仍成立，普通和分裂型均适用。为证，令 \(H=T\mathcal X\)。对 \(0\to H\to\mathcal X\to X_c\to0\) 的乘 \(S\) 映射用蛇形引理，得正合列
\[
 X_c[S]\longrightarrow H/SH\longrightarrow X_a\longrightarrow A\to0 .
\]
中间箭头的像恰为 \(TX_a\)。按驯权取 \(\alpha\)，缺权条件使 \((TX_a)^{(\alpha)}=0\)，故 \(H^{(\alpha)}/SH^{(\alpha)}\) 是 \(X_c[S]\) 的商。若 \(X_c[S]=0\)，对 \(\Lambda_c\) 用 Nakayama 得 \(H^{(\alpha)}=0\)。连续乘 \(Z\) 的一整圈必一次落在 \(H^{(\alpha)}\)，遂有 \(T^m\mathcal X=0\)，定理四其余证明不变。

最后验证 \(X_c[S]=0\) 的主化解释。记 \(B\) 为有限生成 \(\mathbf Z_p\) 模 \(X_c\) 的挠子群。因各 \(A_j\) 有限，\(S,\omega_j\) 在 \((X_c/B)\otimes\mathbf Q_p\) 上均可逆。故 \(X_c[S]=B[S]\)，且 \(B/SB\) 单射到 \(A=X_c/SX_c\)。\(B\ne0\) 时，一个有限 \(p\) 群上作用的 pro-\(p\) 循环群有非零不变元，同时 \(B/SB\ne0\)。取 \(j\) 足够大，圆分群环迹 \(\nu_j=\sum_{i=0}^{p^j-1}\sigma^i\) 消去 \(B\)，所以 \(B/SB\) 中的类均在 \(F_j\) 主化。反之，若 \(x\bmod SX_c\) 在 \(F_j\) 主化，则存在 \(y\in X_c\) 使 \(\nu_j x=\omega_j y=S\nu_j y\)。\(\nu_j\) 在上述有理空间可逆，因此 \(x-Sy\in B\)。从而最终主化核恰为 \(B/SB\)，且其非零等价于 \(X_c[S]\ne0\)。若今后在边界 (7) 找到一个无限的非圆分方向，这个结果要求 \(A\) 还必须有真正的非零圆分主化类。
