# 两个剩余类中的小素理想与圆分类群的正负部

[§4 的新界 (D1)](#logarithmic-detector-at-both-signs) 在两种符号均可使用时直接在实域检测。[§5](#detection-with-five-inert) 另指定五为平方非剩余。前几节列明的数域零点条件现由[外部定理](LITERATURE_REVIEW.md#dedekind-erh-source-20261213)供给。

令 \(p\) 为奇素数，\(K=\mathbf Q(\zeta_p)\)，\(F=K^+\)，\(A_M=\mathrm{Cl}(M)/p\mathrm{Cl}(M)\)，\(j\) 为复共轭。延拓理想给 \(A_F\simeq A_K^{j=1}\)，逆映射是二次范数乘 \(2^{-1}\)。下列解析检测与密度结论只涉及数域和类群。

## 1. 两族小 Artin 检测

**定理【本稿推导，负号部分】。** 设 \(p\ge2^{24}\)，\(L/F\) 为任一普通不分歧循环 \(p\) 次扩张。假设 \(\zeta_{KL}\) 满足 GRH，则有一颗有理素数 \(q\) 及其上的 \(F\) 素理想 \(\mathfrak l\)，使
\[
 q\equiv-1\bmod p,\qquad q\not\equiv-1\bmod p^2,\qquad
 N_F\mathfrak l=q\le100p^2(\log p)^2,\qquad
 \operatorname{Frob}_{L/F}(\mathfrak l)\ne1.                       \tag{1}
\]
在 \(K\) 中 \(\mathfrak l\) 惰性，其延拓是 \(K\) 中范数为 \(q^2\) 的素理想。对每条需要检测的 \(L/F\) 分别采用该域的假设，即得相应族在 \(A_F\) 中生成全部指定的商；对全体非零线采用该假设即生成 \(A_F\)。固定 \(p\) 时这些 \(q\) 可同时用于所有线，意思是取全部合格素数的共同核。

正号族已有较小的界：对 \(p\ge2^{18}\) 与任一不分歧循环 \(p\) 次扩张 \(T/K\)，在 \(\zeta_T\) 满足 GRH 时有 \(q\equiv1\bmod p,\ q\not\equiv1\bmod p^2,\ q\le13p^2(\log p)^2\)，以及 \(q\) 上检测 \(T\) 的 \(K\) 素理想。原定理列 \(\zeta_K,\zeta_T\) 两个 GRH 假设；\(\zeta_T/\zeta_K\) 是非平凡有限阶 Hecke \(L\) 函数之积且整，故在临界带上 \(\zeta_T\) 的 GRH 已蕴含 \(\zeta_K\) 的 GRH。若目标只是奇 Artin 部 \(A_K^{j=-1}\)，可只对该部的线作正号假设。负号假设另涉及从 \(F\) 提升的偶 Artin 线。[完全分裂素的检测定理，第 1 节](SECOND_CASE_SMALL_PRIME_DETECTION.md)

**证明 (1)。** 定义 \(d_M=\log|\operatorname{disc}M|\)，\(n_M=[M:\mathbf Q]\) 及
\[
 S_M(x)=\sum_{N\mathfrak q^a\le x}\log N\mathfrak q\,(1-N\mathfrak q^a/x)
                    \quad (a\ge1).
\]
Grenié–Molteni 的一次平滑显式公式在 \(\zeta_M\) 的 GRH 下，\(n_M>1,\ x\ge3\) 时给出以下放宽式
\[
 |S_M(x)-x/2|\le\sqrt x(0.6d_M+6)+n_M\log x+2d_M+9+(d_M+4)/x .
                                                                    \tag{2}
\]
它是该文 \(\psi^{(1)}_M(x)\) 的界除以 \(x\)。因为 \(2,p\) 互素，\(KL/F\) 为二次扩张与 \(p\) 次扩张的直积。扩张 \(KL/K\)、\(KL/L\) 和 \(L/F\) 均阿贝尔，其 Dedekind \(\zeta\) 商由整 Hecke \(L\) 函数给出，故一个 \(\zeta_{KL}\) 假设足以对四个域应用 (2)。普通不分歧扩张在基变换后仍不分歧，因此 \(d_L=pd_F,\ d_{KL}=pd_K\)。又 \(d_F=(p-3)\log p/2,\ d_K=(p-2)\log p\)。[Grenié–Molteni，定理 1.1](https://arxiv.org/pdf/1312.4465#page=2)

取
\[
             A(x)=S_F(x)-\tfrac12 S_K(x)-\tfrac1p S_L(x)
                                  +\tfrac1{2p}S_{KL}(x).
\]
在不位于 \(p\) 上的 \(F\) 素理想 \(\mathfrak l\) 的幂 \(a\) 处，经各自的相对次数归一化，扩域素理想和的系数是对应 Frobenius 的 \(a\) 次幂为一的示性函数。上述容斥恰保留 \(\mathfrak l\) 在 \(K\) 惰、在 \(L\) 不分裂、且 \(2\nmid a,\ p\nmid a\) 的项，权重非负。\(F\) 的唯一野素由 \((1-\zeta_p)(1-\zeta_p^{-1})\) 生成，故在 \(L\) 分裂，它在 \(F,L\) 中的项相消；在 \(K,KL\) 中亦相消。

主项为 \((1-1/p)x/4\)。四个误差中的对数判别式系数之和为 \(2d_F+d_K<2p\log p\)，次数系数之和为 \(4n_F<2p\)，绝对权重之和小于 2（\(p\ge5\)）。所以 (2) 给
\[
 \left|A(x)-(1-1/p)x/4\right|
 \le(1.2p\log p+12)\sqrt x+2p\log x+4p\log p+18+
                               (2p\log p+8)/x.                      \tag{3}
\]
在给定有理素数幂 \(q^e\) 处，所有 \(F\) 素理想幂的对数权重总和至多 \(n_F\log q\)。删去 \(e\ge2\) 的代价至多 \(n_F\sum_{e\ge2}\vartheta(x^{1/e})\le6n_F\sqrt x\)（\(x\ge2^{46}\)）：用 \(\vartheta(y)\le3y\)，并用 \(\log_2 x\le x^{1/6}\) 控制 \(e\ge3\) 的和。剩下 \(q\) 必在 \(F\) 完全分裂且在 \(K/F\) 惰，等价于 \(q\equiv-1\bmod p\)。再删去 \(q\equiv-1\bmod p^2\)，代价至多 \(n_F(x/p^2+1)\log x\)。

取 \(x=100p^2(\log p)^2\)。在 \(p\ge2^{24}\) 有 \(\log p>16,\ x\ge2^{46},\ \log x\le3\log p\)。除以 \(x\) 后，(3) 的首项小于 \(0.121\)，高有理素数幂的代价小于 \(0.019\)，其余误差及同余删减之和小于 \(0.001\)。三者小于 \((1-1/p)/4\)，故仍有合格的一次有理素数项，得到 (1)。又 \(p/(\log p)^2\) 在这个区间递增，从左端数值即得 \(x+1<p^3/216\)。因此，若一项独立代数判据适用于 \(q\equiv-1\bmod p,\ q\not\equiv-1\bmod p^2,\ q+1<p^3/216\)，(1) 的所有见证均在其数值窗口内。

## 2. 密度一指数上的无条件范数筛

**定理【本稿推导】。** 固定 \(c>0\)。存在相对素数密度一的指数集合 \(\mathcal D_c\)，使对其中每个充分大的 \(p\)，\(K\) 的任一非野素理想若范数不超过 \(cp^3\)，其在 \(\mathbf Q\) 上的剩余次数只可能是一或二。因而对 \(X\le cp^3\)，在 \(A_K\) 的任意商中，下列两组理想的生成像完全相等：

1. 所有范数不超过 \(X\) 的 \(K\) 素理想；
2. 所有 \(q\equiv1\bmod p,\ q\le X\) 上的素理想，加上所有 \(q\equiv-1\bmod p,\ q\le\sqrt X\) 上的素理想。

第二组中的负号自动有 \(q\not\equiv-1\bmod p^2\)，因为 \(\sqrt c\,p^{3/2}<p^2-1\)。正号族在这个等式中包含 \(q\equiv1\bmod p^2\) 的素数。在奇 Artin 商上，第二组的负号素也可以全部删去，因为复共轭固定每颗二次素，而在该商中取负。该密度一断言识别的是**既定范数窗口的生成像**，其证明并没有确定该像的指数。

证明。考虑 \(P\le p\le2P\)。若有 \(f=\operatorname{ord}_p(q)\ge4\) 且 \(q^f\le c(2P)^3\)，则 \(q\ll_c P^{3/4},\ f\ll_c\log P\)，且 \(p\mid q^f-1\)。对每个 \((q,f)\)，这样大的不同素因子至多 \(O_c(1)\) 个；由此给出 \(O_c(P^{3/4}\log P)\) 个例外指数。对 \(f=3\)，有 \(q\le c^{1/3}p\) 且 \(p\mid q^2+q+1\)。对任一固定线性窗口，存在这样的**素数** \(q\) 的指数相对密度为零：对任一固定 \(d\)，二次同余根等分布给 \(q=dn\) 的整数候选数为 \((c^{1/3}/d)\pi(P')+o_d(\pi(P'))\)（\(p\le P'\)）；对 \(d\) 为有限组小素的乘积用容斥，再令小素截断趋于无穷，即得。最后 \(f=1,2\) 分别等价于 \(q\equiv1,-1\bmod p\)，野素为主理想。以上直接得到两个生成像的等式。[Duke–Friedlander–Iwaniec，二次同余根等分布](https://annals.math.princeton.edu/1995/141-2/p08) · [三次线性窗口的完整容斥，第 3 节](SECOND_CASE_ODD_DEGREE_COVERAGE.md)

在次立方窗口不需要二次同余根的等分布定理。若 \(X\le P^\theta(\log P)^a\)，\(\theta<3\) 固定，则对全部 \(f\ge3\) 可直接使用上面的素因子计数，例外至多 \(O_{\theta,a}(P^{\theta/3}(\log P)^{1+|a|})\)。这包括 Bach 型的 \(O(p^2\log^2p)\) 窗口。Minkowski 的无条件生成界一般增长得更快，在密度一范数筛中换用它须先证明同一商可在立方窗口内生成。对忠实字符改在较小子域使用 Minkowski，可以降低判别式代价，但所得一次素只保证在该子域完全分裂。[忠实子域中的 Minkowski 检测，第 5 节](SECOND_CASE_SUBFIELD_RAY_AND_IDEAL.md) · [Grenié–Molteni，GRH 下的类群生成界](https://arxiv.org/abs/2212.09461)

## 3. 同一素理想检测一条普通不分歧线和有理数 \(2\)

**定理【本稿推导】。** 设 \(p\ge 2^{24}\)，\(T/K\) 为任一非平凡普通不分歧循环 \(p\) 次扩张，\(M=K(\sqrt[p]{2})\)，\(N=TM\)。假设 \(\zeta_N\) 满足 GRH；也可只假设 \(\zeta_T,\zeta_M\) 各自满足 GRH。置 \(x=100p^2(\log p)^2\)。存在有理素数 \(q\) 和 \(K\) 的一次素理想 \(\mathfrak q\mid q\)，同时满足
\[
 q\le x,\quad q\equiv1\bmod p,\quad q\not\equiv1\bmod p^2,\quad
 \operatorname{Frob}_{T/K}(\mathfrak q)\ne1,\quad
 2^{(q-1)/p}\not\equiv1\bmod q.                                    \tag{4}
\]
符合 (4) 的不同有理素数至少有 \(x/(25p\log x)\) 个。第 1 节已证 \(x+1<p^3/216\)。每一条 \(T\) 可使用不同的 \(\mathfrak q\)；取所有通过数值、同余和 \(2\) 的剩余检验的素理想，在对每条 \(T\) 作上述假设时，它们生成 \(A_K\)。

**证明。** 对每一颗 \(\mathfrak t\mid2\)，\(K/\mathbf Q\) 在 \(2\) 不分歧，故 \(v_{\mathfrak t}(2)=1\)，\(X^p-2\) 在 \(K_{\mathfrak t}\) 上为 Eisenstein 多项式。因此 \(M/K\) 的次数是 \(p\)，在 \(\mathfrak t\) 全分歧，又因 \(\mu_p\subset K\) 而循环。由 \(T/K\) 不分歧，\(T\cap M=K\)，从而 \(\operatorname{Gal}(N/K)\simeq C_p^2\)。由 \(T/K\) 及其基变换 \(N/M\) 不分歧，\(d_T=pd_K,\ d_N=pd_M\)。相对幂基的判别式给出
\[
 d_M/p\le d_K+n_K\bigl(\log p+(1-1/p)\log2\bigr),
 \qquad
 D:=d_K+d_T/p+d_M/p+d_N/p^2<7p\log p.                              \tag{5}
\]
这里用了 \(|\operatorname{disc}(X^p-2)|=p^p2^{p-1}\)。同时，四个次数按同一权重求和等于 \(4n_K\)。

先在 \(\zeta_N\) 的 GRH 下作精确容斥。由阿贝尔扩张的 Hecke 分解，(2) 可用于 \(K,T,M,N\)。令
\[
 B(x)=S_K(x)-p^{-1} S_T(x)-p^{-1}S_M(x)+p^{-2}S_N(x).
\]
对 \(\mathfrak q\nmid 2p\) 及幂 \(a\)，令 \(g_T,g_M\) 为其两个 Frobenius。忽略共同对数和平滑权，局部系数正是
\[
 (1-\mathbf1_{g_T^a=1})(1-\mathbf1_{g_M^a=1}).
\]
故 \(B(x)\) 的主项是 \((1-1/p)^2x/2\)。四个绝对权重之和小于 2，利用 (2)、(5)，误差至多
\[
  (4.2p\log p+12)\sqrt x+4p\log x+14p\log p+18+
                                     (7p\log p+8)/x .                \tag{6}
\]
删去 \(2,p\) 两个有理素数上的全部幂。对任意 \(E\)，固定有理素数对 \(S_E(x)\) 的贡献至多 \(n_E\log x\)，因为每一颗上方素理想连同其所有幂贡献至多 \(\log x\)。故这一步绝对代价至多 \(8p\log x\)，无需假定 \(M/K\) 在 \(p\) 的局部类型。再如第 1 节删去剩余次数与幂次之积至少二的项，以及 \(q\equiv1\bmod p^2\) 的项，代价分别至多 \(6p\sqrt x\) 与 \((x/p)\log x\)。保留下来的是所求的共同检测素理想，因为 \(\mathbf F_q\) 含 \(\mu_p\)，在 \(M\) 的非平凡 Frobenius 等价于 (4) 最后一式。

为核验所留权重，根号项除以 \(x\) 后为
\[
  0.42+\frac{12}{10p\log p}+\frac{0.6}{\log p}<0.458 .
\]
其余误差和删减除以 \(x\) 后，以 \(\log x\le3\log p,\ x\ge p^2\) 计，至多
\[
 \frac{53\log p}{p}+\frac{18}{p^2}
             +\frac{7\log p}{p^3}+\frac{8}{p^4}<0.001 .
\]
这些上界均从 \(2^{24}\) 起递减。主项系数大于 \(0.499\)，故所留权重大于 \(x/25\)。每个有理素数贡献至多 \(n_K\log x\)，得到个数下界。

最后，若只知道 \(\zeta_T,\zeta_M\) 的 GRH，可改用 \(S_K-S_T/p-S_M/p\)。在 \(2p\) 外，系数是 \(1-\mathbf1_{g_T^a=1}-\mathbf1_{g_M^a=1}\)，逐项不大于真正的共同检测系数，且正部至多 1。其主项系数 \((1-2/p)/2>0.499\)。去掉第四个绝对误差项后，(6) 和各项删减上界仍然成立，故同样留下大于 \(x/25\) 的共同检测权重。这一论证只用到 \(K,T,M\) 三个域的 (2)。[Grenié–Molteni，定理 1.1](https://arxiv.org/pdf/1312.4465#page=2)

### 3.1 同时指定 \(q\equiv2\bmod 3\)

**加强定理【本稿推导】。** 保留 (4) 的 \(p,T,M,x\)，并记 \(K_2=K(\zeta_3)\)。假设 \(\zeta_{K_2},\zeta_T,\zeta_M\) 均满足 GRH，则有多于 \(x/(100p\log x)\) 个不同有理素数 \(q\) 满足 (4) 且 \(q\equiv2\bmod3\)。在对每条 \(T\) 作上述假设时，收紧此同余后的素理想仍生成 \(A_K\)。

证明。\(p\ne3\)，\(K/\mathbf Q\) 在 \(3\) 不分歧，而 \(\mathbf Q(\zeta_3)/\mathbf Q\) 在 \(3\) 分歧，故 \([K_2:K]=2\)。由 \(X^2+X+1\) 的判别式得 \(d_{K_2}\le2d_K+n_K\log3\)。在不位于 \(2,3,p\) 上的素理想幂处，和
\[
 C(x)=S_K(x)-\tfrac12 S_{K_2}(x)-\tfrac1p S_T(x)-\tfrac1p S_M(x)
\]
的系数为 \(1-\boldsymbol 1_{g_2^a=1}-\boldsymbol 1_{g_T^a=1}-\boldsymbol 1_{g_M^a=1}\)，其中 \(g_2,g_T,g_M\) 是对应的 Frobenius。此数逐项不大于三者幂均非平凡的示性函数。在一次素理想及 \(a=1\) 处，\(g_2\ne1\) 等价于 \(q\equiv2\bmod3\)。主项为 \((1/4-1/p)x\)。

为保持 \(x=100p^2(\log p)^2\)，在平滑显式公式中先合并共同零点。设
\[
 Z_E=\sum_{\rho}\frac{m_E(\rho)}{|\rho(\rho+1)|},
\]
其中 \(\rho\) 取不同的非平凡零点，\(m_E\) 是它在 \(\zeta_E\) 的重数，无此零点时取零。Hecke 分解给 \(0\le m_K(\rho)\le m_{K_2}(\rho)\)，故
\(\left|m_K(\rho)-m_{K_2}(\rho)/2\right|\le m_{K_2}(\rho)/2\)。
于是 \(C(x)\) 的全部非平凡零点项之和的绝对值至多
\[
 \sqrt x\,\bigl(Z_{K_2}/2+Z_T/p+Z_M/p\bigr).
\]
这里用的是 Grenié–Molteni 的公式 (1.3a) 除以 \(x\)。其引理 4.1 给
\(Z_E\le0.5375d_E-1.0355n_E+5.3879\)，而定理 1.1 证明中**除零点以外**的误差经放宽由
\(n_E\log x+2d_E+9+(d_E+4)/x\) 控制。[显式公式 (1.3a) 与定理 1.1](https://arxiv.org/pdf/1312.4465#page=3) · [零点倒数和，引理 4.1](https://arxiv.org/pdf/1312.4465#page=11)

在合并后的零点项中，判别式权重由 (5) 第一式给出
\[
 \tfrac12 d_{K_2}+d_T/p+d_M/p
 \le 4p\log p+p(\log2+\tfrac12\log3).
\]
对应的次数权重恰为 \(3(p-1)\)，绝对系数权重为 \(1/2+2/p<1\)。因为
\(0.5375(\log2+\tfrac12\log3)-3\cdot1.0355<-2.4\)，总零点误差至多
\[
       \sqrt x\,(2.15p\log p-2.4p+9).
\]
对其余误差按原来四项取绝对值，次数权重为 \(4n_K\)，判别式权重小于 \(6p\log p\)，绝对系数权重小于 2。删去 \(2,3,p\) 上各项的代价至多 \(12p\log x\)，删去剩余次数与幂次之积至少二的项的正部至多 \(6p\sqrt x\)。删去 \(q\equiv1\bmod p^2\) 的代价仍至多 \((x/p)\log x\)。所以零点项连同高有理素数幂除以 \(x\) 后至多
\[
 \frac{2.15p\log p+3.6p+9}{10p\log p}<0.238 .
\]
其余误差和删减除以 \(x\) 后，用 \(\log x\le3\log p,\ x\ge p^2\) 得上界
\[
  \frac{63\log p}{p}+\frac{18}{p^2}
                    +\frac{6\log p}{p^3}+\frac8{p^4}<0.001 .
\]
以上不等式自 \(p=2^{24}\) 起成立。主项系数大于 \(0.249\)，保留的实际共同检测权重大于 \(x/100\)。每颗有理素数的权重至多 \(n_K\log x\)，得到结论。

<a id="logarithmic-detector-at-both-signs"></a>

## 4. 不指定正负号时的检测界及两个指定符号的界

**外部输入。** 以下用任意数域的 Dedekind \(\zeta\) 函数在开临界带内的零都在临界线上的结论。见 [OpenAI 的精确声明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/ExtendedRiemannHypothesis.lean#L90-L111)、[解析延拓与零点定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ExtendedRiemannHypothesis/Main.lean#L14-L22)及[版本和复核记录](LITERATURE_REVIEW.md#dedekind-erh-source-20261213)。因此前几节列出的这些零点条件均有相应的外部定理。本节另证一个常数较小的界，以便在现有计算范围的端点使用。

设 \(p\ge B=2\,147\,483\,867\) 为素数，\(K=\mathbf Q(\zeta_p),\ F=K^+,\ t=\log p\)。对下列各自的每一个非平凡普通不分歧循环 \(p\) 次扩张，表中都有一个底域的次数一素理想，范数是列出的有理素数 \(q\)，Frobenius 非平凡。所有行均要求 \(q\ne p,\ q\not\equiv\pm1\bmod p^2\)。
\[
\begin{array}{c|c|c}
 \text{扩张}& q\bmod p& q\text{ 的上界}\\ \hline
 L/F& 1\text{ 或 }-1& x_1=1.05\,p^2(t-3)^2\\
 L/F& -1& x_2=25p^2t^2\\
 T/K& 1& x_2
\end{array}                                                        \tag{D1}
\]
不同扩张可用不同的素理想。

**对数权的显式公式。** 对数域 \(M\) 记 \(n_M=[M:\mathbf Q]\)，\(d_M=\log|\operatorname{disc}M|\)，实位数、复位数为 \(r_1,r_2\)。使用通常补全
\[
 \Xi_M(s)=s(s-1)e^{d_M s/2}\Gamma_{\mathbf R}(s)^{r_1}
              \Gamma_{\mathbf C}(s)^{r_2}\zeta_M(s),\quad
 \Gamma_{\mathbf R}(s)=\pi^{-s/2}\Gamma(s/2),\quad
 \Gamma_{\mathbf C}(s)=2(2\pi)^{-s}\Gamma(s).
\]
写 \(G_M=\Xi_M'/\Xi_M\)，\(Z_M=\sum_\rho|\rho|^{-2}\)，零按重数计。由标准函数方程、阶一整性及 Hadamard 乘积，记 \(\rho=1/2+i\gamma\)，实 \(\sigma>1\) 有
\[
 G_M(\sigma)=\sum_\rho\frac{\sigma-1/2}{(\sigma-1/2)^2+\gamma^2},
 \qquad G_M(0)=-Z_M/2.
\]
确实在中心配对 \(\pm\gamma\)，偶性消去指数因子的一次项，中心零点按实际阶保留。因 \(\zeta_M'/\zeta_M(\sigma)\le0\)，逐项比较分母，取 \(\sigma=1+10^{-5}\)，得
\[
 \begin{split}
 Z_M&\le4(\sigma-\tfrac12)G_M(\sigma)\\
 &\le(2\sigma-1)\left(d_M+2/\sigma+2/(\sigma-1)
 +r_1\big(\psi(\sigma/2)-\log\pi\big)
 +2r_2\big(\psi(\sigma)-\log(2\pi)\big)\right),                       \tag{D2}
 \end{split}
\]
其中 \(\psi=\Gamma'/\Gamma\)。实项括号小于 \(-3.1\)，复项括号小于零。用 \(\psi(1/2)=-\gamma_{\rm E}-2\log2,\ \psi(1)=-\gamma_{\rm E}\) 和 \(u\ge1/2\) 时 \(0<\psi'(u)\le\pi^2/2\) 即可核对。对本节的域，次数至少 \((p-1)/2\)，且 \(d_M/n_M\le t\)，因为 \(d_F=(p-3)t/2,\ d_K=(p-2)t\)，不分歧扩张保持根判别式。于是
\[
 Z_M\le
 \begin{cases}
  1.002\,n_M(t-3)& M=F,L,\\
  1.002\,n_M t & M=K,T,KL.
 \end{cases}                                                         \tag{D3}
\]
这里 \(L/F\) 次数为奇数，仍全实。\(KL/K\) 为不分歧 \(p\) 次扩张。

置
\[
 P_M(x)=\sum_{N\mathfrak q^a\le x}\log N\mathfrak q
             \log(x/N\mathfrak q^a),\quad
 A_{M'/M}(x)=P_M(x)-P_{M'}(x)/p ,
\]
其中 \(M'/M\) 为表中的扩张或 \(KL/K\)。按素分解，\(A\) 恰计 Frobenius 的 \(a\) 次幂非平凡的正权项。在唯一野素处 Frobenius 平凡，因为 \(K,F\) 中相应素理想均为主理想。写
\[
 b(x)=x-1-\log x+\tfrac12\log^2x,\qquad
 J_M(x)=\tfrac12 Z_M\log x-\sum_\rho (x^\rho-1)/\rho^2.
\]
则
\[
 A_{M'/M}(x)=(1-1/p)b(x)+J_M(x)-J_{M'}(x)/p,\qquad
 |J_M(x)|\le Z_M(\sqrt x+1+\tfrac12\log x).                           \tag{D4}
\]
为看到第一式，在 \(\Re s=2\) 对 \(-\zeta'_M/\zeta_M\) 与相应的上域项之差乘 \(x^s/s^2\) 做 Mellin 反演。Gamma 项与判别式项逐项抵消。余下 \((1-1/p)(1/s+1/(s-1))-G_M(s)+G_{M'}(s)/p\)。用
\(G_M(s)-G_M(0)=\sum_\rho s/(\rho(s-\rho))\)。每个零项积分为 \((x^\rho-1)/\rho^2\)，其绝对积分在固定 \(x\) 下为 \(O_x(\log(2+|\rho|)/(1+|\rho|^2))\)，这是把直线上的两个一次分母分别在 \(0,\gamma\) 附近和两端估计所得。故由阶一整性可以逐项积分。两个有理极点的留数给 \(b(x)\)。这些步骤也适用于 \(x\) 恰为素数幂，因为端点的权为零。

**选择剩余次数和符号。** 第一行用 \(A_{L/F}(x_1)\)，第三行用 \(A_{T/K}(x_2)\)，第二行用
\[
             A_{L/F}(x_2)-\tfrac12 A_{KL/K}(x_2).                    \tag{D5}
\]
在 \(F\) 的素理想上，其在 \(K/F\) 分裂时两项抵消，惰性时只余奇数次幂，因为上域 Frobenius 是原来的平方。故 (D5) 仍为正权和，次数一项必有 \(q\equiv-1\bmod p\)。由 (D3)–(D4)，三行的主项分别是 \((1-1/p)b(x)\) 的 \(1,1/2,1\) 倍，误差除以 \(x\) 分别不超过
\[
 \frac{1.002}{\sqrt{1.05}}\left(1+\frac{1+\tfrac12\log x_1}{\sqrt{x_1}}\right)
 <0.979,\qquad
 \frac{2.004}5\left(1+\frac{1+\tfrac12\log x_2}{\sqrt{x_2}}\right)
 <0.402
\]
（后者适用于两行）。用到 \(b(x)\ge x\)。

最后删去非一次项及模 \(p^2\) 的例外。两种 \(x\) 均有 \(0.7p^2t^2<x\le25p^2t^2,\ \log x<2.5t\)。若有理素数幂 \(q^j\) 出现，则 \(q^j\equiv\pm1\bmod p\)，\(j\le4t\)。\(j=2\) 有至多 \(4(5t+1)\) 个可能的底数。\(j\ge3\) 时 \(q\le x^{1/3}<p\)，每个 \(j\) 至多给 \(2j\) 个底数。合计不超过 \(18t^2\)。再删去 \(q\equiv\pm1\bmod p^2\) 的次数一项，至多 \(2(x/p^2+1)\le52t^2\) 个底数。每个 \(q^j\) 的总贡献至多 \(p(\log x)^2\)，由其上各理想剩余次数之和不超过底域次数即得。总删减小于 \(500pt^4<0.001x\)，最后一步用 \(t^2/p\) 在此范围递减。每行仍有正贡献。(D1) 得证。

**奇根式的读法。** 任取非零普通不分歧奇根式 \(u\in K^\times/K^{\times p}\)。在 \(T=K(\sqrt[p]u)\) 中，复共轭在 \(\mu_p\) 和 \(u\) 两侧均作负号，故在 \(\operatorname{Gal}(T/K)\) 上共轭作用平凡。于是 \(T=KL\)，其中 \(L/F\) 是普通不分歧循环 \(p\) 次扩张。特别在野素，任一惯性群在 \(T/K\) 上平凡，故其阶至多二，在 \(L/F\) 中像为零。第一行所得 \(F\) 素理想的任一上方 \(K\) 素理想都检出 \(u\)，因为其 Frobenius 是非零元的一次或二次幂。第二行单独就检测全部奇根式。第三行联合检测全部普通不分歧根式。这里的联合检测只表示这些符号的共同核为零。

<a id="detection-with-five-inert"></a>

## 5. 同时要求五为平方非剩余

继续用 (D1) 的记号与外部输入。对任意非零普通不分歧奇根式，可在 \(q\le x_2\) 内取一颗检出它的 \(q=ep\pm1,\ p\nmid e\)，再要求
\[
                    \left(\frac5q\right)=-1.                        \tag{D10}
\]
事实上，取 §4 的 \(L/F\)，另置 \(F'=F(\sqrt5)\)。因 \(p\ne5\)，\(F\) 在 5 不分歧，\(F'/F\) 是二次扩张，且与 \(L/F\) 线性无关。用
\[
                A_{L/F}(x_2)-\tfrac12 A_{LF'/F'}(x_2).
\]
在分裂及惰性素理想上，仍分别得到零和奇次幂部分。分歧仅可能在 5，此处逐项还剩一半原权，非负。因 \(5\not\equiv\pm1\bmod p\)，次数一项不受影响。两新域仍全实，且 \(LF'/F'\) 不分歧。由 \((1+\sqrt5)/2\) 的判别式，\(d_{F'}/n_{F'}\le t+\tfrac12\log5\)，故按 (D2) 两新域均有 \(Z_M\le1.002\,n_M t\)。所以 (D5) 的后一个误差界和删减计算仍成立，得到一项次数一的正贡献。其底数 \(q\) 给出 (D10)。
