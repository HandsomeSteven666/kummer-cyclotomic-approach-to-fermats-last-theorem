# 分子字符的消去与线性 Barlow 余因子

对假想的费马第二情形，在原中央重数下可把前稿的积分分子拆成两类字符。\(T\) 与 \(R\) 的二阶提升在实际分子上相消，剩余值来自有理数 \((mv)^{(p-1)/2}\) 的底域字符。这个值还可转移到线性 Barlow 余因子 \(m+\xi_2 v\) 上。后者的素均为绝对一次素，分支及重数由整数 \(m/v\) 固定。

## 1. 分子的有理素字符逐项公式

沿用 \(p\ge5\)、\(h=v_p(c)\ge3\)、\(e=p-1\)、\(a^p+b^p+c^p=0\) 的本原非零整数候选，取
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad -c=nR,\quad
 K=\mathbb Q(\zeta),\quad L_2=K(\xi_2),\quad \xi_2^p=\zeta.
\]
令 \(\lambda=1-\zeta\)、\(\beta_t=(a+\zeta^t b)/(1-\zeta^t)\)、\((\beta_1)=I_c^p\)、\(NI_c=R\)。用 \(d_t\equiv\omega(t)^{-1}\bmod p^3\)、\(d_1=1\)、\(d_{p-t}=-d_t\) 取 \(T^p=\prod_t\beta_t^{d_t}\) 及 \(T\equiv1\bmod\lambda^2\)。令 \(\varepsilon=\zeta^{-1/2}\prod_{t=2}^e((1-\zeta^{t-1})/(1-\zeta^t))^{d_t}\) 为前稿实单位，\(Z_0=(mv)^{e/2}\)、\(X=Z_0/R\)、\(G=(-1)^{1+e/2}XT\)。每颗 \(\ell\mid R\) 取 \(\zeta\equiv-a/b\) 的 \(\mathfrak q_\ell\) 和上方 \(\xi_2\equiv-m/v\) 的 \(\mathfrak Q_\ell\)。记 \(w_\ell=v_\ell R\)，\(\widetilde I=\prod\mathfrak Q_\ell^{w_\ell}\)。在这里 \(K_{\mathfrak q_\ell}=\mathbb Q_\ell\)，并用选定 \(\xi_2\) 读 \(p^2\) 次剩余指数 \([\,\cdot\,]_{2,\ell}\)。普通指数为它模 \(p\) 的约化。[选支与规范化](SECOND_CASE_RATIONAL_CENTRAL_CORRECTION_AND_DUAL_PHASE.md#1-一个有理范数修正)

令 \(\tau(\xi_2)=\xi_2^{1+p}\)，\(y=-m/(v\xi_2)\)、\(U=y^p\)，\(H(y)=p^{-1}\sum_{i=-e/2}^{e/2}y^i\)。对整数 \(j\ge1\) 写
\[
 P_j=G^p-\varepsilon H(y)^{p^j},\qquad C_j^+=(P_j)_{S'},\qquad
       J_j^+=N_{L_2/K} C_j^+,\qquad M_j=N_{L_2/\mathbb Q} C_j^+ .
\]
\(S\) 表示 \(pmvR\) 的上方诸素，撇号删除这些素。在每个 \(\ell\mid R\) 的选支上，\(P_j\) 具有赋值 \(w_\ell\)，且
\[
 P_j/R\equiv\varepsilon L_\ell,\qquad
 L_\ell=-\frac e2(1-\zeta^{-1})\,\frac nb.
 \tag{1}
\]
这是因为 \(H(y)=1+O((y-1)^2)\) 且 \(G^p/\varepsilon-1\) 关于 \(c/b\) 的一阶系数是 \((e/2)(1-\zeta^{-1})\)。同一底域素的其他上方分支有 \(P_j\equiv\varepsilon\)。在 \(R\) 上的其他底域标签 \(t\) 中，\(d_t<1\) 给 \(P_j/G^p\equiv1\)，而 \(d_t>1\) 给 \(P_j/(-\varepsilon H(y)^{p^j})\equiv1\)。后一情形 \(H(y)\) 是单位。对 \(\ell\mid mv\)，也有 \(P_j/(-\varepsilon H(y)^{p^j})\equiv1\)，此时 \(H(y)\) 有极点。[分子保留的赋值](SECOND_CASE_COMPLEMENT_NORM_AND_PHASE_MOMENT.md#7-只取一次-p-次幂即保留两位)

先计算有理范数在 \(\ell\mid R\) 的剩余。标签 \(1\) 的范数除以 \(R\) 给 \(\varepsilon^p L_\ell\)。极点标签的范数模局部 \(p^2\) 次幂平凡，因为 \(G^p\) 在 \(p\) 个上方分支相同。其余标签给 \(-\varepsilon^p (N_{L_2/K}H)^{p^j}\)。\(d_t\ge1\) 从每对 \(t,-t\) 恰选一个，而 \(\varepsilon\) 是实单位。因此这些 \(\varepsilon^p\) 的总积为符号，余下的 \(H\) 因子可写为
\[
 C_{\ell,j}=
 \begin{cases}
 \displaystyle\prod_{d_t>1}
        (1-\zeta_\ell^{\,1-t^{-1}})^e,& j=1,\\[3pt]
 1,&j\ge2 .
 \end{cases}
\]
这里 \(\zeta_\ell=\zeta\bmod\mathfrak q_\ell\)，\(t^{-1}\) 按模 \(p\) 取值。理由是 \(N_{L_2/K}H=(1-U)^e/(p^p U^{e/2})\) 且在 \(\sigma_t\mathfrak q_\ell\) 上 \(U=\zeta^{t-1}\) 于剩余域。在这些位置 \(\zeta\) 是 \(p\) 次剩余，故 \(j=1\) 时 \(C_{\ell,j}^p\) 给所需的二阶类。

删掉 \(S\) 中的素所得 \(M_j\)，与完整绝对范数之比在 \(\ell\mid R\) 除了 \(R\) 之外还可能有 \(p\) 的幂和其他理想的赋值。\(m,v\) 的素在绝对范数中的指数为 \(p^j[L_2:\mathbb Q]\,v_\ell H\)，被 \(p^2\) 整除。\(R\) 的极点位置的指数同样被 \(p^2\) 整除。\(p\) 处的绝对范数指数为 \(-p^j e^2\)，由 \(v_p(H)=1/p-1\) 得到。若 \(j=1\)，这个指数仍可被 \(p\) 整除，而 \(p\) 在所考察的中央素处未必逐素是 \(p\) 次剩余。因此把它保留为一个固定的 \(p\) 因子。合并得到
\[
 [M_j]_{2,\ell}
       =[L_\ell C_{\ell,j}^{\,p}]_{2,\ell}
                    +p^j e^2 [p]_{2,\ell}\pmod{p^2}.
 \tag{2}
\]

对有理 \(r\) 的二阶 Kummer 字符 \(\chi_r\)，取 \(r=\ell_0\) 是 \(R\) 的一个素因子，在 \(L_2\) 对 \(r,P_j\) 作全局互反。\(p\) 处 \(r\in1+p^2\mathbb Z_p\)，其 \(p\) 次根在 \(\mathbb Q_p\)。\(P_j\bmod L_{2,p}^{\times p}\) 由 \(-\varepsilon\) 代表，两个底域类的普通 Hilbert 符号经 \(L_{2,p}/K_\lambda\) 的次数 \(p\) 延拓后为零。故此处的二阶项为零。对 \(mv\) 的素，\(r\) 是单位，而且 \(v(P_j)=p^jv(H)\) 在 \(p\) 个上方素相同。加权二阶符号的轨道和是 \(p\) 倍普通符号，故此项也为零。在 \(R\) 的极点标签上，\(P_j/G^p\equiv1\)，底域普通符号拉回后在整个轨道上也乘 \(p\)，与 \(G^p\) 的那个 \(p\) 因子相乘消去。

余下的驯项在 \(\mathfrak Q_\ell\) 是 \(w_\ell[r/\ell^{v_\ell r}]_{2,\ell}-v_\ell(r)[P_j/\ell^{w_\ell}]_{2,\ell}\)。同一底域素的全部上方坐标之和给 \(p\) 倍普通剩余指数。在标签 \(1\)，由 \(G^p\equiv\varepsilon\) 可消去 \(p[\varepsilon]_{1,\mathfrak q_\ell}\)。其他正赋值标签的普通指数要用各自的 \(\zeta\) 坐标，记
\[
 E_{\ell,j}=p\sum_{d_t>1}\left(
 [\varepsilon]_{1,\sigma_t\mathfrak q_\ell}
 +\mathbf1_{j=1}\,e [1-\zeta^{t-1}]_{1,\sigma_t\mathfrak q_\ell}
 \right)\quad\bmod p^2 .
\]
同一标签上 \(N H\) 给 \(e[1-\zeta^{t-1}]_1\)，因为 \(U\) 为局部 \(p\) 次幂。当 \(j\ge2\)，\(H^{p^j}\) 给零。将余项与 \(P_j/R\) 的值及 \(R/\ell^{w_\ell}\) 合并，得到
\[
 \boxed{\quad
 \chi_{\ell_0}(C_j^+)=
 [L_{\ell_0}]_{2,\ell_0}+E_{\ell_0,j}+
 \sum_{\substack{\ell\mid R\\\ell\ne\ell_0}}w_\ell
       \bigl([\ell]_{2,\ell_0}-[\ell_0]_{2,\ell}\bigr)
                                                   \pmod{p^2}.\quad}
 \tag{3}
\]
两条互易项使用各自实际中央根定坐标。与 (2) 中的有理范数相比，\(E_{\ell,j}\) 记录了各底域标签采用的坐标。式 (3) 保留每个有理素根式的两个剩余位，计算只需原中央素的局部值。

用 \(w_{\ell_0}\) 对 (3) 求和时，双素项由反对称性消去。所有 \(E_{\ell,j}\) 合计为零，因为固定圆分单位及各 \(1-\zeta^k\) 的普通符号在每个 \(\sigma_t I_c\) 上的加权和为零。和 (2) 比较时，\(C_{\ell,j}\) 项和 \(\sum w_\ell[p]_{1,\ell}\) 也由这些固定范数列消去。因此各 \(j\ge1\) 都得到
\[
             \chi_R(C_j^+)=\sum_{\ell\mid R}w_\ell[L_\ell]_{2,\ell}
                          =\sum_{\ell\mid R}w_\ell[M_j]_{2,\ell}
                                                    \pmod{p^2}.
 \tag{4}
\]
这里所用的圆分底值在 \(I_c\) 上的消失由 \((\beta_1)=I_c^p\) 及 \(\beta_1/a\) 的 \(p\) 深度给出。对 \(1-\zeta^k\)，先用实底值 \((1-\zeta^k)(1-\zeta^{-k})\) 再除以二，因为 \(\zeta\) 在指定剩余域中可开一次根。[固定实范数列的消失](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#4-任意深度的反共轭分量) [Hilbert 符号的范数相容](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

式 (4) 右侧正是 \(T\) 的二阶底域字符 \(\eta_{T,2}\) 在 \(J_j^+\) 上的值。该字符的权重零使其下降到 \(\mathbb Q\)。在 \(\ell\mid R\)，有理单位 \(u_\ell\) 的惯性值为 \(-w_\ell[u_\ell]_{2,\ell}\)，因为指定支上的二阶 Kummer 根式 \(A_T\) 的赋值为 \(w_\ell\bmod p^2\)。该字符在 \(pR\) 外不分歧。为核对 \(p\) 项，设 \(u=m/v\)，直接取两级范数得
\[
 N_{L_2/\mathbb Q}H(y)
 =p^{-e^2}u^{-p e^2/2}
            \left(\frac{1+u^{p^2}}{p(1+u^p)}\right)^e .
\]
其归一化的 \(p\) 单位部分同余 \(1\bmod p^h\)，因为 \(u\equiv-1\bmod p^{h-1}\)，而括号是以 \(-u^p\equiv1\bmod p^h\) 为公比的等比和除以 \(p\)。\(P_j/(-\varepsilon H^{p^j})\) 同余一至深度至少 \(p^{j-1}e\ge4\)，取范数保持该下界。恢复 \(p\) 因子并除去 \(R\equiv1\bmod p^3\) 与其余 \(p^2\) 次幂，得 \(M_j\in\mathbb Q_p^{\times p^2}\)。对有理主元 \(M_j\) 作互反便得 \(\eta_{T,2}(J_j^+)=\sum_{\ell\mid R}w_\ell[M_j]_{2,\ell}\)。这同时给出一个用原中央素的有理驯字符读该值的办法。[底域二阶扩张](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#2-两种精确二阶范数)

## 2. 直接用权重零的范数提升消去两项

用指定分支构造有理底数 \(R\) 及 \(Z_0\) 的权重零范数主元 \(Y_R,Y_{Z_0}\)，并可取 \(Y_X=Y_{Z_0}/Y_R\)。沿用 \(D_\tau=\sum_i i\tau^i\)，\(B_R=Y_R^{-D_\tau}\bmod L_2^{\times p}\)、\(A_R=R B_R^p\bmod L_2^{\times p^2}\)。这些字符的底域提升为 \(\Phi_{R,2},\Phi_{Z_0,2}\)。在原选支上 \(A_R,T\) 的赋值均为 \(w_\ell\bmod p^2\)。对底域 \(\Phi_{R,2}\) 与主元 \(T\) 用全局互反，在 \(p\) 处 \(T\) 是局部 \(p^2\) 次幂，在原中央相位上给 \(w_\ell[R B_R^p/T]_{2,\ell}\)。其余底域相位成等值的 \(\Delta\) 轨道，可除去 \(e\)。于是
\[
 \sum_{\ell\mid R}w_\ell[T/R]_{2,\ell}
                         =p\,\Psi_{\widetilde I}(B_R)\pmod{p^2}.
 \tag{5}
\]

另一方面，在 \(L_2\) 对 \(T/R,P_j\) 使用互反。主元 \(P_j\) 的极点、\(mv\) 素和 \(p\) 项的处理与上节相同。在 \(d_t>1\) 的标签上只留下 \(-(d_t-1)w_\ell\) 乘 \(\varepsilon\) 及 \(H\) 的普通符号并再乘 \(p\)，固定单位在每种标签上的和为零。在 \(\mathfrak Q_\ell\) 上 \(T/R\) 是单位，得 \(\sum w_\ell[T/R]_{2,\ell}\)。同一底域素的其他 \(\xi_2\) 分支上二者是单位。故
\[
                 \chi_T(C_j^+)-\chi_R(C_j^+)
                   =-\sum_{\ell\mid R}w_\ell[T/R]_{2,\ell}.
 \tag{6}
\]
对 \(B_R,P_j\) 的普通互反给 \(\Psi_{C_j^+}(B_R)=-\Psi_{\widetilde I}(B_R)\)。其验证与前稿使用的分式主元相同。分子在 \(mv\) 的素和中央非选底域标签上是局部 \(p\) 次幂，至多差固定单位 \(\varepsilon\) 的局部类。若 \(d_t>1\)，该类在同一底域标签的 \(p\) 个分支上相同，而 \(B_R\) 的赋值之和是 \(-w_\ell\sum_i i=0\bmod p\)。同样的矩和在原底域素的其余 \(p-1\) 个分支上消去 \(\varepsilon\)。在 \(p\) 处 \(P_j\) 由底域 \(-\varepsilon\) 代表，\(R\) 局部开一次根后用 Hilbert 90 给 \(B_R\bmod p\) 也来自底域。两底域类在 \(L_2\) 的局部配对为零。以上只需 \(R,Z_0\) 的权重零主化。[范数主化与群环算子](SECOND_CASE_RATIONAL_CENTRAL_CORRECTION_AND_DUAL_PHASE.md#1-一个有理范数修正)

由 (5)–(6) 得到 \(\chi_T(C_j^+)=\chi_{A_R}(C_j^+)\)。因此对实际分子有以下精确消去
\[
                \boxed{\ \chi_{A_XT}(C_j^+)=\Phi_{Z_0,2}(J_j^+)\ } .
 \tag{7}
\]
也可直接对 \(N_{L_2/K}P_j\) 用 \(\Phi_{Z_0,2}\) 互反。它在 \(R\) 上不分歧，除指定 \(I_c\) 外的赋值全为 \(p^2\) 倍。在 \(mv\) 的素上，范数的局部类用 \(-\varepsilon^p (N H)^{p^j}\) 代表，\(N H\) 处处为局部 \(p\) 次幂。剩下的 \(\varepsilon^p\) 在复共轭的两个位置上因 \(\Phi_{Z_0,2}\) 的奇权重相消。\(p\) 处的范数是底域局部 \(p\) 次幂，且 \(Z_0\) 在该处为局部 \(p\) 次幂，故其值为零。这样独立得到 \(\Phi_{Z_0,2}(J_j^+)=-\Phi_{Z_0,2}(I_c)\)。此前分子给出的非零式在深度四恰等于 \(-\Phi_{Z_0,2}(I_c)\)，待证的额外约束要直接作用于这个底域值。

## 3. 线性余因子保留两个位

为避免给 \(I_c\) 目标引入高次数分子，改用
\[
 W=m+\xi_2 v,\qquad
 P=\frac{N_{L_2/K}W}{\lambda}
  =\frac{m^p+\zeta v^p}{\lambda}
  =a+\frac{\zeta(a+b)+(1+\zeta)c}{\lambda}.
 \tag{8}
\]
这里 \(P\) 是整的 \(p\) 单位。在 \(p\) 处，\(P/a-1\) 深至 \(\lambda^{he-1}\)，所以 \(P/a\) 为局部 \(p^2\) 次幂。在 \(\ell\mid R\) 上，\(P\) 只在 \(\mathfrak q_\ell\) 消失，精确赋值 \(w_\ell\)，因为 \(a+\zeta b\) 的赋值为 \(pw_\ell\)，而 \((1+\zeta)c\) 的赋值为 \(w_\ell\)。在 \(\ell\mid n\)、\(\ell\ne p\) 处 \(a+b\equiv c\equiv0\)，\(P\) 为单位。在 \(mv\) 的素上 \(P\) 也为单位。

写 \((P)=I_c J_W\)。\(J_W\) 为整理想，与 \(pmvc\) 互素。其任一底域素 \(\mathfrak q\) 都满足 \((-m/v)^p\equiv\zeta\bmod\mathfrak q\)，所以有理剩余 \(-m/v\) 的阶恰为 \(p^2\)，\(\ell\equiv1\bmod p^2\)。在 \(\mathfrak q\) 上用 \(\xi_2\equiv-m/v\) 唯一指定一次分支，保留 \(v_{\mathfrak q}(J_W)\) 的重数。它们恰是线性主元 \(W\) 在 \(pmvc\) 外的正赋值支撑。特别地，每个有理底素只给一个 \(K\) 素及一个 \(L_2\) 素。

\(J_W\) 与 \(ab\) 的公共赋值也有固定界。若 \(\mathfrak q\mid J_W\) 同时在 \(\ell\mid a\) 或 \(\ell\mid b\) 上，则写 \(z=c/v^p\) 并在费马式中代入 \((m/v)^p\equiv-\zeta\)。到公共赋值的精度，\(z\) 分别为 \(-\zeta\) 或 \(1\)。代入 \(-(\zeta+z)^p+(1-z)^p+z^p\) 得 \(\pm((1+\zeta)^p-1)\)。这个固定值非零，因为在 \(\zeta=\exp(2\pi i/p)\) 的嵌入下 \(|1+\zeta|>1\)。公共赋值因此不超过该固定元素在 \(\mathfrak q\) 的赋值。

对任意 \(D=m^\alpha v^\beta\)（\(\alpha,\beta\in\mathbb Z\)），令 \(\Phi_{D,2}=\alpha\Phi_{m,2}+\beta\Phi_{v,2}\)，用原 \(T\) 在 \(mv\) 支撑上的指定分支。全局互反于 \(P\) 的 \(p\) 项为零，因 \(\Phi_{D,2}\) 的权重一消去有理 \(a\)。在 \(\ell\mid m\) 上 \(P\equiv\zeta v^p/\lambda\)，在 \(\ell\mid v\) 上 \(P\equiv m^p/\lambda\)。两种有理幂贡献在该有理素的完整 \(\Delta\) 轨道上相消。再记 \(S_\lambda=\sum_{\mathfrak q\mid\ell}\Phi_{D,2}(\operatorname{rec}_{\mathfrak q}\lambda)\)，同样定义 \(S_\zeta\)。由 \(\bar\lambda=-\zeta^{-1}\lambda\) 及复共轭反号，\(2S_\lambda=S_\zeta\)。于是两类素上分别留下 \(S_\zeta/2,-S_\zeta/2\)。用指定 \(p^2\) 次符号的 \([\zeta]_{2,\mathfrak q}=(N\mathfrak q-1)/p\)，整体驯项为 \((-\alpha\log(m^e)+\beta\log(v^e))/(2p)\bmod p^2\)。它正等于 \(p\Phi_{D,2}(I_c)\)，由原中央互反公式。故
\[
           \boxed{\ \Phi_{D,2}(J_W)=-(1+p)\Phi_{D,2}(I_c)
                                                   \pmod{p^2}.\ }
 \tag{9}
\]
对于 \(D=Z_0\) 且 \(h=4\)，这给出 \(p(c/p^4)/(2a)\bmod p^2\)。式 (9) 把缺口转到线性余因子上的同一个底域字符。在这个余因子的支撑上，圆分根的分支可逐素直接由 \(m/v\) 给出。[原中央互反的有理对数](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位) [线性 Barlow 理想的取法](SECOND_CASE_UPPER_BARLOW_ARTIN_TRANSFER.md#3-第二圆分层上的真实非高根理想)

最后，令 \(s=a+b,\ d=(a-b)/2\)，定义偶多项式
\[
 P_d(S)=\sum_{k=0}^{e/2}\frac{\binom p{2k+1}}{p\,2^{2k}}\,
                           d^{p-2k-1}S^{2k}.
\]
由 (8) 取绝对范数得 \(R\,NJ_W=P_d(s+2c)\)，而 \(R^p=P_d(s)\)。因为 \(v_p(s)=ph-1\) 且 \(d\) 是 \(p\) 单位，二次项之差给出
\[
        \log\!\left(\frac{NJ_W}{R^{p-1}}\right)
              \equiv\frac{(p-1)(p-2)}6(c/d)^2\pmod{p^{2h+1}},
 \tag{10}
\]
首项恰有赋值 \(2h\)。更高次项在 \(p\ge5\) 时都严格更深，末项至多损失一次除 \(p\)。这给出线性余因子实际整重数和的独立二次精度。

## 4. 同一字符在另一条线性式上消失

取 \(P_-=(m^p-\zeta v^p)/(1+\zeta)\)，并令 \(J_-=(P_-)\)。因 \(1+\zeta\) 是全局单位，\(J_-\) 为整理想。\(P_-/a-1\) 在 \(p\) 处深至 \(\lambda^{he+1}\)。若 \(\ell\mid c\) 而 \(\ell\ne p\)，则 \((m/v)^p\equiv a/b\)，其 \(p\) 次幂等于 \(-1\)，所以在奇特征下不能等于 \(\zeta\)。特征二时 \(m/v\) 的有理剩余为 \(1\)，也不能等于 \(\zeta\)。故 \(J_-\) 与 \(pmvc\) 互素。在其每个素上 \(m/v\) 具有阶 \(p^2\)，从 \(m-\xi_2v\) 保留一个绝对一次分支及原重数。

复共轭给 \( (1+\bar\zeta)/(1+\zeta)=\zeta^{-1}\)，故在每个完整有理素轨道上，\(\Phi_{D,2}\) 对 \(1+\zeta\) 的和也等于 \(S_\zeta/2\)。对 \(P_-\) 用和 (9) 相同的驯互反，\(mv\) 上的局部和仍为 \(p\Phi_{D,2}(I_c)\)，而 \(p\) 处为零。于是
\[
                   \Phi_{D,2}(J_-)=-p\Phi_{D,2}(I_c)\pmod{p^2}.
 \tag{11}
\]
在 \(h=4\) 时，所有 \(D=m^\alpha v^\beta\) 的该值均为零，因为 \(\log(m^e),\log(v^e)\) 均有 \(p\) 进赋值至少三。一般深度四现在有一对具体的线性主元 \(m+\xi_2v,m-\xi_2v\)。除去前者的原中央支撑后，仍需利用整数方程联系两个余因子上的值。式 (9) 与 (11) 已精确给出这些值之差。

对 \(P_-\) 取绝对范数，得
\[
 NJ_-=\frac{m^{p^2}-v^{p^2}}{m^p-v^p}
      =\sum_{k=0}^{e/2}\binom p{2k}
                    d^{p-2k-1}\left(\frac{s+2c}{2}\right)^{2k}.
\]
这里常数项仍为 \(d^e\)，而二次项的系数含 \(p\)。和 \(R^p=P_d(s)\) 比较，得到比 (10) 多一位的精确深度
\[
        \log\!\left(\frac{NJ_-}{R^p}\right)
            \equiv\frac{p(p-1)}2(c/d)^2\pmod{p^{2h+2}} .
 \tag{12}
\]
因为 \(s\) 比 \(c\) 深，所有含 \(s\) 项及更高偶次项的赋值至少为 \(2h+2\)，首项赋值恰为 \(2h+1\)。

取 \(D=m/v\)，并记相应范数修正 \(B_D=B_m/B_v\)。在指定上方线性余因子 \(\widetilde J_W,\widetilde J_-\) 上，\(D\equiv\pm\xi_2\)，其原重数的二阶读值分别是 \(\log(NJ_W)/p^2,\log(NJ_-)/p^2\bmod p^2\)。由 (9)–(12) 和 \(\Phi_{D,2}(I_c)=-\log R/p^2\bmod p^2\)，得到
\[
  \Psi_{\widetilde J_W}(B_D)=2\log R/p^3,\qquad
  \Psi_{\widetilde J_-}(B_D)=0 \pmod p .
 \tag{13}
\]
所以有理比值 \(m/v\) 的范数修正已可逐组求出。深度四的非零障碍是乘积 \(Z_0\) 的 (9)。

## 5. 有限复算与未闭合处

[复算程序](verify_linear_barlow_tame_cancellation.py)检查 3,096 个有向驯剩余值、162 个双素反对称的重数和，以及 162 组偶多项式范数的两种二次精度。有限模型用来核对坐标与系数。全称等式依赖正文的类域论、整数分解、固定圆分单位的范数以及先前已证明的有理字符构造。一般深度四尚缺能约束线性 \(J_W\) 上指定 Artin 值的独立关系。其余深度及第一情形仍未闭合。
