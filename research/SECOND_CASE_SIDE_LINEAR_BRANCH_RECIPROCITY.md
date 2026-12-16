# 两侧线性余因子的分支互反与第三位

同一个次数 \(p-1\) 的多项式标记两侧线性余因子的全部非尖点。它在 \(p\) 处 Eisenstein，全部分支落在一个明确的驯分歧局部域中。原整数的三条线性幂在固定分支域上给出行和、列和及对角的 Artin 消失。与此同时，权重一字符的非零第三位逐分支保留。同一分支可在任意有限精度的固定开根条件下实现不同的第三位，因此闭合仍需使用完整整数支撑。

## 1. 同一个截线多项式

设 \(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(p\ge5,\ h=v_p(c)\ge4\)。用 \(K=\mathbb Q(\zeta),\ e=p-1,\ \lambda=1-\zeta\)，及 \(s=a+b\)。对 \(D=a,b\) 记另一侧为 \(F\)，且 \(M_D^p=D+c,\ M_F^p=F+c,\ n^p=ps\)。前稿使用
\[
 L_D=D+\zeta c+\lambda F=\zeta(D+c)+\lambda s,\qquad
 (L_D)=J_D\mathfrak L_D,\qquad J_D^p=(D+\zeta c).
\]
其中 \(J_D\) 是原非高侧根理想，\(N J_D=W_D\equiv1\bmod p^3\)，\(\mathfrak L_D\) 与 \(F\) 互素。按算术 Frobenius 取固定的反共轭权重一字符 \(F_P\)，其模 \(p\) 是 \(p\) 的 Kummer 字符。由于整条线的值 \(F_P((L_D))\in p^{ph-2}\mathbb Z_p\)，原侧首位给出
\[
             F_P(\mathfrak L_D)/p^{h-2}
                     \equiv e\,\frac{c/p^h}{D}\ne0\pmod p .          \tag{1}
\]
这两个原支撑及符号约定均沿用前稿。[线性余因子与第三位，式 (10)–(11)](SECOND_CASE_REAL_NORM_DIGIT_AND_WEIGHT_ONE_OBSTRUCTION.md#5-实际整数商式给出的线性余因子) [任意深度的侧首位](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#3-第三阶-artin-值的精度)

在 \((L_D)\) 的 \(p\) 外支撑上 \(x=D+c\) 是单位。否则由 \(L_D=0\) 得 \(s=0\)，于是 \(F=c=-D\) 于剩余域，费马式迫使三个坐标同为零。写 \(L_D=s+\zeta(c-F)\)，同样可见 \(c-F\) 是单位，否则 \(s=c-F=0\) 会使原三坐标同为零。因此 \(\zeta=-s/(c-F)\) 给出绝对一次素，同一有理素只选一个底域标签。置 \(u=F/x\)。在 \(L_D=0\) 上有
\[
 s/x=-\zeta/\lambda,\qquad D/x=-\zeta/\lambda-u,\qquad c/x=1/\lambda+u .
\]
费马式等价于 \(g(\lambda u)=0\)，其中
\[
 g(w)=w^p+(1+w)^p-(\zeta+w)^p=w\,H(w),\qquad
 P(U)=\lambda^{-e}H(\lambda U).
\]
\(U=0\) 给出尖点 \(F=0\)，其余分支由首一多项式 \(P(U)\) 标记。其系数满足
\[
 P(U)=U^e+\sum_{j=1}^e
              \binom pj\frac{1-\zeta^{-j}}{\lambda^{p-j}}U^{j-1},
 \qquad v_\lambda([U^{j-1}]P)=j .
                                                                    \tag{2}
\]
因为 \(v_\lambda\binom pj=e\) 及 \(v_\lambda(1-\zeta^{-j})=1\)，所以 \(P\) 在 \(\lambda\) 上 Eisenstein。特别地，它在 \(K\) 上不可约且可分。常数系数 \(p\bar\lambda/\lambda^e\equiv\lambda\bmod\lambda^2\)。取 \(\pi^e=-\lambda\) 后，代入 \(U=\pi Z\) 除以 \(\pi^e\)，得到约化 \(Z^e-1\)。其 \(e\) 个根均在 \(\mathbb F_p^\times\) 且简单。因此全部根在 \(K_\lambda(\pi)\) 内，而任一根生成次数 \(e\) 的局部域，故 \(K_\lambda(\pi)\) 正是局部分裂域。该域因 \(\mu_e\subset\mathbb Q_p\) 而为次数 \(e\) 的驯循环扩张。

令 \(E/K\) 为 \(P\) 的分裂域，\(G=\operatorname{Gal}(E/K)\)、\(d=[E:K]\)。\(G\) 传递作用于非零分支，且 \(p\nmid d\)，因为 \(d\mid e!\)。也可合并 \(K/\mathbb Q\) 共轭多项式的分裂域，仍有 \(p\nmid d\)。以下可用任一这样的 \(E\)。记根集合加上尖点为 \(\mathcal A=\{0\}\cup\{\alpha:P(\alpha)=0\}\)。式 (2) 还说明各 \(\alpha\ne0\) 在 \(p\) 外都是单位，因为它们是当地整元且常数系数在 \(p\) 外是单位。因此任何 \(p\) 外素都不能把尖点同非尖点混淆。尖点块始终是 \(J_DO_E\)。

## 2. 固定分支根式在例外素上的赋值

对每个 \(\alpha\in\mathcal A\) 定义
\[
 A_\alpha=(1+2\lambda\alpha)/\lambda,\qquad H_0=p\zeta/\lambda .
\]
若 \(\mathfrak P\mid (L_D)O_E\) 的标签是 \(\alpha\)，实际整数等式给
\[
 (M_F/M_D)^p\equiv A_\alpha,\qquad
 (-n/M_D)^p\equiv H_0 \pmod{\mathfrak P}.                            \tag{3}
\]
第二项在 \(p\) 外恒为单位。第一项在一些有限例外处可能约化为零，须先验算赋值再用 Artin。

因为 \(H\) 首一且次数 \(e\) 为偶数，代 \(w=-1/2\) 得出
\[
 \prod_{\alpha\ne0}(1+2\lambda\alpha)=2^e H(-1/2)=(2\zeta-1)^p,
 \qquad \prod_{\alpha\in\mathcal A} A_\alpha
                      =\left(\frac{2\zeta-1}{\lambda}\right)^p .    \tag{4}
\]
第二项不为零，因为 \(|\zeta|=1\)。在任一 \(p\) 外素，\(\lambda\) 为单位，各 \(\alpha\) 为整元。若某个 \(A_\alpha\) 为非单位，则特征不为二且 \(w=\lambda\alpha\equiv-1/2\)。由 \(g(-1/2)=-(\zeta-1/2)^p\) 得 \(\zeta\equiv1/2\)，此处
\[
                        g'(-1/2)=2p(1/2)^e\ne0 .
\]
因此恰有一个分支的 \(A_\alpha\) 为非单位，其赋值由 (4) 等于 \(p\,v_{\mathfrak P}(2\zeta-1)\)。这对分裂域中可能分歧的例外素也成立。于是全部 \(E(A_\alpha^{1/p})/E\) 在 \(p\) 外不分歧。

在 \(A_\alpha\) 为非单位且确为实际标签时，其不分歧 Artin 值仍为零。用该分支的固定 \(d_\alpha=-\zeta/\lambda-\alpha\) 和 \(r_\alpha=A_\alpha\) 写费马式为
\[
 d_\alpha^p+(r_\alpha-1+d_\alpha)^p+(1-d_\alpha)^p=0.
\]
当 \(\zeta\equiv1/2\) 与 \(\lambda\alpha\equiv-1/2\) 时，\(d_\alpha,r_\alpha\equiv0\)。展开得到 \(r_\alpha/d_\alpha^p=-1/U(d_\alpha,r_\alpha)\)，其中整多项式 \(U\) 在 \((0,0)\) 的值为 \(p\)。分母有定义，因 \(d_\alpha=0\) 会给 \(g(-\zeta)=\lambda^p-1=0\) 于 \(K\)，而 \(\lambda^p\ne1\) 可在 \(\Re(\zeta)<0\) 的复嵌入验证。由 (3) 第二项，\(p=H_0\bmod\mathfrak P\) 是当地 \(p\) 次剩余。因此 \(r_\alpha/d_\alpha^p\) 的剩余 \(-1/p\) 是 \(p\) 次幂，证明指定非单位分支的 Artin 值零。通常单位分支的同一结论直接来自 (3) 第一项。该处理允许保留 \(2\zeta-1\) 上的完整原重数。

## 3. 真实除子的全局分支矩阵

把 \((L_D)O_E\) 分到各标签。对每颗素 \(\mathfrak P\)，把其全部实际重数先放到与 \(F/(D+c)\) 约化相同的一根。标签碰撞时任选，然后对 \(G\) 作用取平均。这里使用 \(\mathbb Z_{(p)}\) 系数的除子，\(d\) 与 \(p\) 互素，故不损失 \(p\) 位。平均后记各块为 \(\mathfrak B_{D,\alpha}\)，有
\[
 \mathfrak B_{D,0}=J_D O_E,\qquad
 \sum_{\alpha\ne0}\mathfrak B_{D,\alpha}=\mathfrak L_D O_E,\qquad
 g_1\mathfrak B_{D,\alpha}=\mathfrak B_{D,g_1\alpha}\quad(g_1\in G).
                                                                    \tag{5}
\]
所有放入某块的素仍满足该块的约化等式。定义 \(\chi_\beta\) 为 \(A_\beta\) 的普通 Kummer 字符，取
\[
       X^{(D)}_{\alpha,\beta}=\chi_\beta(\mathfrak B_{D,\alpha}).
\]
第 2 节给对角为零，(4) 给每行和为零。每列和也为零。确实，\(L_D/(\zeta M_D^p)\) 在 \(p\) 处属于 \(1+\lambda^{(ph-1)e+1}O_{K_\lambda}\)，故在那里是 \(p\) 次幂，在 \(E\) 的每个上方完备化仍然如此。对这个比值用整体互反，由第 2 节的 \(p\) 外不分歧性，得到
\[
 \chi_\beta((L_D)O_E)=\chi_\beta((M_D)^p O_E)=0 .
\]
这里 \(\zeta\) 是全局单位，\((\zeta)=1\)，无需假定它在局部为 \(p\) 次幂。Kummer 坐标 \(\zeta\) 被 \(G\) 固定，因此还满足 \(X_{g_1\alpha,g_1\beta}=X_{\alpha,\beta}\)。归纳为
\[
 \boxed{\quad X_{\alpha,\alpha}=0,\quad
        \sum_\alpha X_{\alpha,\beta}=0,\quad
        \sum_\beta X_{\alpha,\beta}=0,\quad
        X_{g_1\alpha,g_1\beta}=X_{\alpha,\beta}.\quad}                \tag{6}
\]
由于非零标签传递，且它们的个数 \(e\) 是 \(p\) 单位，尖点行已逐项为零，尖点列也逐项为零。特别地
\[
     \chi_\beta(J_D O_E)=0\quad(\beta\in\mathcal A),\qquad
     \chi_{\lambda}(\mathfrak B_{D,\alpha})=0\quad(\alpha\in\mathcal A).
                                                                    \tag{7}
\]
式 (6) 的其余个别项可否消去取决于 \(G\) 的有序对轨道。以上只用已证的传递性。[局部与整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

式 (3) 给 \(\chi_{H_0}=0\) 逐素成立，故 \(\chi_p=\chi_\lambda-\chi_\zeta\) 于每颗实际支撑素。每个分支中 \(\chi_\zeta\) 的加权值也为零。它在尖点逐素为零，因为原 \(\ell\mid W_D\) 都是 \(1\bmod p^2\)。在非尖点，\(N L_D\equiv (M_D^p)^e\bmod p^{ph}\) 来自上述 \(p\) 局部比值及有理范数。\(M_D^e\equiv1\bmod p^3\) 和 \(W_D\equiv1\bmod p^3\) 给 \(N\mathfrak L_D\equiv1\bmod p^3\)，合成域取范数后仍成立。由传递性，\(\chi_\zeta(\mathfrak B_{D,\alpha})\) 对非零 \(\alpha\) 常值，且总和为零，故逐支为零。结合 (7) 得
\[
                       \chi_p(\mathfrak B_{D,\alpha})=0
                                             \quad(\alpha\in\mathcal A).
                                                                    \tag{8}
\]
同样的范数论证适用于前两位圆分字符。这里用的是完整理想及原重数的和，允许某颗非尖点素不在第二圆分层完全分裂。[整数根的深度](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

对权重一无挠字符则有更高精度的确定值。记 \(F_P^E=F_P\circ N_{E/K}\)，它在 \(G\) 下不变。由 (5) 达到逐分支精确等式
\[
 F_P^E(\mathfrak B_{D,\alpha})=\frac d e F_P(\mathfrak L_D)\qquad(\alpha\ne0).
\]
故每个非零标签都满足
\[
 \boxed{\quad F_P^E(\mathfrak B_{D,\alpha})/p^{h-2}
                     \equiv d\,\frac{c/p^h}{D}\ne0\pmod p.\quad}    \tag{9}
\]
这在同一个固定分支域内给出两侧相反的非零首位。保留同一个 \(s=a+b\) 还确定了联合值的更深首位。对 \(F_P(J_aJ_b)\) 的局部权重一对数，一次项含 \(c/a+c/b=cs/(ab)\)，深度超过 \(2h\)。二次项由 \(\omega(2)\equiv2\bmod p\) 和局部字符的校准常数 \(\gamma\equiv e\bmod p\) 读得
\[
 \frac{F_P(J_aJ_b)}{p^{2h-2}}\equiv
              -2e\,\frac{(c/p^h)^2}{ab}\pmod p .
\]
两条完整线的值在 \(p^{ph-2}\mathbb Z_p\)，\(ph-2>2h-2\)。故联合非尖点值为
\[
 \boxed{\quad \frac{F_P^E(\mathfrak B_{a,\alpha}\mathfrak B_{b,\alpha})}{p^{2h-2}}
                  \equiv -2d\left(\frac{c/p^h}{a}\right)^2\ne0\pmod p .\quad}
                                                                    \tag{9a}
\]
式 (9) 在 \(h=4\) 给第三位，式 (9a) 在 \(h=4\) 的首个非零位是 \(p^6\)。为了排除深度四，从实际整数商式证明任一非尖点分支的第三位消失已足够。模 \(p\) 的 (6)–(8) 不含该末位。[联合的原侧对数，式 (6)](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#3-第三阶-artin-值的精度)

还可以把同一个非尖点在两侧的差与有理范数直接比较。令 \(q_0=pe+1\)，\(\gamma\) 为上段所引权重一校准常数，记
\[
       \mathcal L(t)=\sum_{k\ge1,\ p\nmid k}
                       (-1)^{k+1}\omega(k)t^k/k .
\]
整数分解 \(-F=M_DW_D\)、\(F^e\equiv R^p\bmod p^{ph-1}\) 以及 \(N L_D\equiv(M_D^p)^e\bmod p^{ph}\) 给
\[
       \log N\mathfrak L_D\equiv p^2\log R-q_0\log W_D\bmod p^{ph}.
\]
又有 \(p\log(W_D/R)\equiv-\log(1+c/D)\bmod p^{ph-1}\)，这是原侧商式。权重一主理想公式给 \(\gamma^{-1}F_P(\mathfrak L_D)\equiv\mathcal L(c/D)/p^2\bmod p^{ph-2}\)。因此
\[
 \gamma^{-1}F_P(\mathfrak L_D)-\frac{\log N\mathfrak L_D-e\log R}{p q_0}
      \equiv\frac{\mathcal L(c/D)-\log(1+c/D)}{p^2}\bmod p^{ph-3}.
\]
两侧相减，误差深于 \(3h-2\)。一次项在各侧均消去，二次差含 \(a+b=s\)，最先留下三次差。因为 \(\omega(3)-1\equiv2\bmod p\) 且 \(b\equiv-a\bmod p\)，得到
\[
 \boxed{\quad
 \gamma^{-1}F_P(\mathfrak L_a/\mathfrak L_b)
       -\frac{\log N(\mathfrak L_a/\mathfrak L_b)}{p q_0}
 \equiv \frac43 p^{3h-2}\left(\frac{c/p^h}{a}\right)^3
                                                    \pmod{p^{3h-1}} .\quad}    \tag{9b}
\]
对 \(k\ge4\) 的尾项，除以 \(p^2\) 后的赋值至少 \(kh-2-v_p(k)\ge3h-1\)。按 (5) 与传递性，若用 \(\mathfrak B_{a,\alpha}/\mathfrak B_{b,\alpha}\) 及 \(F_P^E\) 代入 (9b) 左边，右侧同乘 \(d/e\)，范数用 \(E/\mathbb Q\) 的绝对范数。该式比较的是完整实际支撑的高阶值，使用了两个原商式和同一个 \(s\)。[原商式的精度与权重一对数](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md)

## 4. 加任意有限精度的固定分支开根

上一节使用真实整体互反。下面检验能否单靠这个分支域上的逐素开根把 (8) 提升为第三位消失。证明还适用于任意有限 Galois \(E/K\) 且 \(p\nmid[E:K]\) 的替换。

令 \(K_j=\mathbb Q(\xi_j)\) 为圆分层，\(\xi_1=\zeta,\xi_{j+1}^p=\xi_j\)。记 \(M_j^{\rm cyc}/K\) 为 \(F_P\bmod p^j\) 的循环层，其次数为 \(p^j\)，底层 \(M_1^{\rm cyc}=K(p^{1/p})\)。\(P_j\) 是 \(p\) 的固定圆分范数列，\(Q_P=P_2^{-\sum_{i=0}^{p-1}i\tau^i}\)，\(\tau\xi_j=\xi_j^{1+p}\)。在 \(K_2^\times/K_2^{\times p}\) 中
\[
       Q_P\text{ 为 }\Delta\text{ 权重零},\qquad
       (\tau-1)[Q_P]=[p],\qquad
       M_2^{\rm cyc} K_2=K_2((pQ_P^p)^{1/p^2}).
                                                                    \tag{10}
\]
给定任意有限 \(S\subset E^\times\) 和有限的 \(p\) 幂开根次数。可同时加入有理阿贝尔扩张，以及在 \(K\) 上阿贝尔、在 \(\mathbb Q\) 上 Galois 且无权重一分量的有限 \(p\) 扩张。取 \(s'\) 够大，令 \(L=K_{s'},\widetilde L=EL\)。在 \(\widetilde L\) 合成指定扩张与指定的固定底数开根，另加入 \(p^{1/p^2}\)，结果记为 \(B\)。则对任意 \(j\) 有
\[
         B\cap\bigl(M_j^{\rm cyc}\widetilde L\bigr)
                              =M_1^{\rm cyc}\widetilde L .         \tag{11}
\]

证明取 \(s'\ge j,2\) 且足以覆盖全部有限 \(p\) 幂次数的指数。因为 \([E:K]\) 与 \(p\) 互素，\(E\cap L=K\)，范数 \(N_{\widetilde L/L}\) 限制在 \(E\) 上等于 \(N_{E/K}\)。若 \(Q_P\) 在 \(B\) 中可开 \(p\) 次根，则 \([Q_P^{p^{s'-1}}]\) 属于 \(\widetilde L\) 上模 \(p^{s'}\) 的相应 Kummer 空间。素于 \(p\) 的阿贝尔部分对这个空间无贡献。把根式空间沿 \(N_{\widetilde L/L}\) 下推，来自 \(E\) 的根式成为底域 \(K\) 中的元素，来自 \(K\) 的附加扩张保留原权重。后者的根式无 \(\Delta\) 权重零，因为有理阿贝尔部分的 Galois 权重为零，其余部分没有权重一，而 Kummer 配对把根式权重 \(i\) 与 Galois 权重 \(1-i\) 配对。可先将底域有限根式集合补齐 \(\Delta\) 共轭。取权重零并除去 \(d=[E:K]\) 后，推出 \([Q_P^{p^{s'-1}}]\) 是某个 \(b\in K^\times\) 的模 \(L^{\times p^{s'}}\) 类。

因而 \(b=z^{p^{s'-1}}\) 且 \([z]=[Q_P]\) 于 \(L^\times/L^{\times p}\)。由 \(\tau z/z\in\mu_{p^{s'-1}}\) 写成 \(\xi_{s'}^{p r}\)，便有 \(z/\xi_{s'}^r\in K\)。这使 \([z]\) 在 \(\tau\) 下固定，与 (10) 矛盾，因为 \(p^{1/p}\) 生成一个有非实共轭的实数域，不能包含在 \(L/\mathbb Q\) 的阿贝尔扩张内。故 \(Q_P\) 在 \(B\) 中仍非 \(p\) 次幂。

\(M_j^{\rm cyc}\cap L=K\)，因为非平凡交域会含 \(K(p^{1/p})\)。再添与 \(p\) 互素次数的 \(E\) 不改变这条相离性。若 (11) 左侧超过首层，由循环子群链它将包含第二层。由 (10) 及 \(p^{1/p^2}\in B\)，这会给 \(Q_P^{1/p}\in B\)，矛盾。首层在 \(B\) 内，故得 (11)。本节只用已构造的 \(F_P\)，未假定 \(E\) 的类数或 \(E\) 的单位范数满射。[前稿的底域分离定理](SECOND_CASE_REAL_NORM_DIGIT_AND_WEIGHT_ONE_OBSTRUCTION.md#4-第一非有效层的精确检测条件) [Kummer 理论](https://www.jmilne.org/math/CourseNotes/ft.html) [Chebotarev 密度定理](https://www.jmilne.org/math/CourseNotes/CFTc.pdf)

用 Chebotarev 在 \(B M_j^{\rm cyc}\widetilde L/\widetilde L\) 取在 \(B\) 上恒等、在第 \(j\) 循环层取任一 \(p\) 倍数的 Frobenius。由 (11) 可以同时指定，有正密度。排除绝对剩余次数大于一及有限个坏素后，所得一次素 \(\mathfrak P\) 仍无限多。于是对应的底域一次素 \(\mathfrak q\) 可满足每个固定分支开根检验，同时 \(F_P(\mathfrak q)\) 取任一预定的 \(p\) 倍数模 \(p^j\)。可直接要求其模 \(p^2\) 消失而模 \(p^3\) 取任一 \(p^2\) 倍数。

这些素也容许真正的局部费马分支和任意指定原重数。取非零 \(\alpha\)，把 \(H_0,A_\alpha\) 加入开根检验。避去 \(P\) 的判别式、所有坐标为零的固定分支值及有限指定素。这些坐标值非零，因为 \(\alpha\ne0\)，而 \(D=0\) 或 \(c=0\) 在截线上会给 \(\lambda^p=1\)，已知在 \(K\) 中不成立。于 \(\mathbb Q_\ell\) 取 \(x=1\)，并置 \(s=-\zeta/\lambda+\ell^w,\ w\ge1\)。在 \(u\equiv\alpha\bmod\ell\) 对
\[
                 (s-u)^p+u^p+(1-s+u)^p=0
\]
应用 Hensel。导数在原分支模 \(\ell\) 非零，由 \(P\) 的简单根给出。取 \(D=s-u,F=u,c=1-s+u\)，则三坐标都是单位。三条 Barlow 幂在当地精确成立，分别开根 \(1,1-s+2u,ps\)。其剩余为 \(1,A_\alpha,-H_0\)，开根均由分裂或 \(-1\) 的奇次幂给出。此时 \(L_D=\lambda\ell^w\) 具原重数 \(w\)，且 \(J_D\) 在该处为单位。这证明 (9) 所需的末位即使在已经指定真实局部非尖点和重数时也有自由度。

## 5. 同一整组线性根可同时匹配两侧

上面的两个局部非尖点可以放入同一组整数线性幂。确切地，任选两颗不同的第 4 节一次素 \(\ell_a,\ell_b\) 分别用于两侧，指定它们的原重数 \(w_a,w_b\) 和允许的第 \(j\) 位，并固定 \(h\ge4\)。存在无穷多个两两互素的整数三元组，三个 Barlow 线性幂都在整数中精确成立，\(v_p(c)=h\)，在两颗指定素处分别匹配相应的真实局部非尖点和重数。在 \(p\) 处还可要求以任意指定精度匹配一个真实局部费马点。

证明时先把两个局部模型的 \(m\) 规范到 \(-1\)。在每个模型，\(m\) 是单位，将三个整数根同时乘 \(-1/m\)，坐标乘其 \(p\) 次方即可，线性形式的原赋值不变。在 \(p\) 处也取 \(m=-1,n=p^h n_0\)，其中 \(n_0\) 任取 \(p\) 单位，\(s=n^p/p\)。设
\[
 Q_s(T)=\frac{T^p+(s-T)^p}{ps}.
\]
这是 \(\mathbb Z_p[T]\) 中的多项式，首项为 \(T^e\)。其次各项均在 \(s\mathbb Z_p[T]\) 内，因为常数项为 \(s^{p-1}/p\) 且 \(v_p(s)=ph-1\)。方程 \(R^p=Q_s(-1+nR)\) 在 \(R=1\) 处左减右被 \(p^h\) 整除，导数赋值为一。Hensel 给单位解 \(R\equiv1\bmod p\)。令 \(c=-nR,a=-1-c,b=s-a\)，则费马式精确成立。\(b+c\equiv1\bmod p^h\) 可开 \(p\) 次根 \(v\)。所以该处模型有 \(v_p(c)=h\) 和 \((c/p^h)/a\equiv n_0\bmod p\)。

在整数中用 \(m=-1\)，按
\[
 a=(s-1-v^p)/2,\quad b=(s+1+v^p)/2,\quad c=(-1+v^p-s)/2,\quad s=n^p/p
\]
定义三坐标。先选整数 \(v<0\)，使它在 \(p,\ell_a,\ell_b\) 匹配模型，且 \(v\equiv1\bmod 4\)。再对整数 \(n>0\) 合并这三个地方的模型同余和 \(n\equiv0\bmod 4\)，在其余整除 \(v\) 的奇素数处取 \(n\equiv0\)，在其余整除 \(1+v^p\) 的奇素数处取 \(n\equiv1\)。两组新增素不重叠。在指定素处 \(v,n\) 都是单位，在 \(p\) 处 \(v^p\equiv1\)，故无冲突。用足够强的同余保留原赋值及所需精度。此时 \(a+c=-1\)，已互素。在整除 \(b+c=v^p\) 的奇素上，由 \(s\equiv0\) 得 \(b,c\) 均为单位。整除 \(a,b\) 的奇素必须同时整除 \(1+v^p\) 和 \(s\)，已排除。\(a,b\) 为奇数，故在 2 处也两两互素。保持同余并让 \(n\) 足够大，得 \(a,b>0\) 且 \(-c>\max(a,b)\)。这同时核对了精确的三条整数线性幂。

该构造拼合的是有限处的真实局部费马点。所取全局整数仍须满足原始全局费马商方程，才能对真实理想应用 (6) 或 (9)。仅用同一个 \(s\) 的线性幂和这些指定素的局部状态，可与任意给定的两侧第三位样本同存。

## 6. 核验与当前范围

[复算程序](verify_side_linear_branch_reciprocity.py)核对了 88 个 Eisenstein 系数、9 个非单位分支的完整赋值及角分量，以及 9 个保留三条整数幂的联合模型。在 \(p=5\) 取 \(\ell_a=6837251,\ell_b=23874251\)，在指定标签上直接用第三层群环指数分别读得 \(F_P=100,0\bmod125\)。这两个素的真实局部非尖点可以按第 5 节拼在同一组整数上，取 \(g=(c/p^4)/a=1,2,4\) 均可，并核对 \(1,2,3,5\) 等原赋值。有限核验用来复算全称推导中的局部公式和 CRT 拼合。

式 (9) 将第二情形的权重一比较集中到同一个固定多项式的任一指定非尖点支撑。式 (11) 和联合模型说明，任意有限个固定分支开根、圆分精度和精确三条线性幂仍不能决定这一支撑的整体值。需要从同一个全局 \(s=a+b\) 和两条原商方程推出对某一实际分支的独立整体关系。一般深度四、更深的第二情形和一般第一情形仍待排除。
