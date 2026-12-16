# 三个费马点的同时二次下降与纯域的二类群

设 \(p\ge11\) 为素数，\(\alpha=\sqrt[p]{2}>0,\ L=\mathbf Q(\alpha),\ K=\mathbf Q(\zeta_p),\ M=KL\)。记 \(r_2\mathrm{Cl}(E)=\dim_{\mathbf F_2}\mathrm{Cl}(E)/2\mathrm{Cl}(E)\)，取普通理想类群。置
\[
 m=\lfloor\log_2p\rfloor,\qquad
 \epsilon=[2^{p-1}\equiv1\bmod p^2],\qquad
 d=\begin{cases}2,&p\equiv2\bmod3\ \text{或}\ \lfloor m/2\rfloor\equiv1\bmod2,\\
                 1,&\text{其余}.\end{cases}
\]

**定理。** 若 \(a^p+b^p+c^p=0\) 有本原非零整数解，则
\[
 r_2\mathrm{Cl}(L)\ge d-\epsilon,\qquad
 r_2\mathrm{Cl}(M)\ge(p-1)(d-\epsilon).                         \tag{1}
\]
所得初等阿贝尔非分歧扩张在 \(2p\) 上方完全分裂。当 \(d-\epsilon=2\) 时，\(M\) 甚至有一座在 \(2p\) 上方完全分裂的无限非分歧二扩张塔。两种费马情形共用此结论。在超椭圆费马商的 Jacobian \(J\) 上还有更精确的必要条件
\[
 \dim_{\mathbf F_2}\ker\big(J(\mathbf Q)/2\longrightarrow J(\mathbf Q_2)/2\big)\ge d. \tag{2}
\]
这里以及下文，群后缀 \(/2\) 表示除以其二倍子群。以下依次给出积分的整格、三个点张成的局部子空间、全局饱和与非分歧性证明。

## 1. 二次下降与两个全局互反条件

取曲线 \(C:y^2=1+4x^p\)，或令 \(y=2s+1\) 写为 \(s^2+s=x^p\)。其亏格 \(g=(p-1)/2\)，无穷远点记为 \(O\)。对任一坐标排列 \((u,v,w)\) 取
\[
 x=-uv/w^2,\qquad y=(u^p-v^p)/w^p.
\]
直接用 \(u^p+v^p=-w^p\) 验证曲线方程。交换 \(u,v\) 给出超椭圆对合。奇次超椭圆曲线的标准二次下降将 \(J(\mathbf Q)/2\) 单射到 \(L^\times/L^{\times2}\) 的范数平方类核，在 \([P-O]\) 上由 \(x(P)-\theta\) 给出，\(\theta=-\alpha^{-2}\)。首一模型可取 \(X=4x,\ Y=2^{p-1}y\)，此时 \(Y^2=X^p+2^{2p-2}\)，求值只多一个平方因子 \(4\)。在 \(\mathbf Q_2\) 上同样成立，\(L_2=\mathbf Q_2(\alpha)\) 因 Eisenstein 性是域。本稿使用两个已发表输入，即超椭圆二次下降及 Stoll 算出的两个局部 Hilbert 符号。[Stoll 的二次下降](https://www.impan.pl/shop/publication/transaction/download/product/83397) · [Stoll，第 7 节，特别是引理 7.5](https://mathe2.uni-bayreuth.de/stoll/papers/ratpts-selmer-2016-12-07.pdf)

对每个全局下降平方类 \(\beta\)，其范数为平方，故在唯一实位为正。若 \(\ell\nmid2p\)，曲线的首一模型在 \(\ell\) 有好约化。每个 \(J(\mathbf Q_\ell)\) 点在最大非分歧扩张上可除以二，因为乘二在好约化的阿贝尔概形上有限 étale，特殊纤维上可解再提升。故其 Kummer 类在惯性上为零。根代数 \(L\otimes\mathbf Q_\ell\) 在此非分歧，投到各根坐标后，各对应二次扩张在惯性上也平凡，即 \(\beta\) 在 \(\ell\) 上方各赋值为偶数。

在 \(p\) 处，若 \(\epsilon=0\)，多项式 \((T+2)^p-2\) 为 \(p\)-Eisenstein，唯一素位剩余次数为一，范数条件给偶赋值。若 \(\epsilon=1\)，写 \(2=\omega(2)\langle 2\rangle\) 为 Teichmüller 分解；此时 \(\langle2\rangle\in1+p^2\mathbf Z_p\)，由 \(p\)-进对数得 \(2\) 在 \(\mathbf Q_p\) 中有 \(p\) 次根。因此局部代数为 \(\mathbf Q_p\times\mathbf Q_p(\zeta_p)\)，两个剩余次数均为一，两个赋值的奇偶相同。

取 \(t_1=\alpha-1,\ t_2=1+\alpha^3\)。两者在实位均为正，且代表单位平方类。事实上 \(N(t_1)=1,\ N(t_2)=9,\ N(1+\alpha)=3\)。在 \(3\) 上方，\(t_2\) 的约化为零恰当 \(\bar\alpha=-1\)；由于 \(T^p-2\) 模三可分，这只有一个素位，剩余次数一。故 \(t_2/(1+\alpha)^2\) 为单位。对每个 \(p\) 上方素位，\(\bar\alpha=2\)，两测试元的剩余分别为 \(1,9\)，在此都是平方。结合上一段的偶赋值与奇剩余特征处的 Hilbert 符号公式，再用全局乘积公式，得
\[
            (t_1,\beta)_2=(t_2,\beta)_2=1.                         \tag{3}
\]
下标 \(2\) 表示 \(L_2\) 的唯一位置。此结论对全体有理 Jacobian 类成立，无需先算纯域的类群。

## 2. 局部对数的整基

以 \(\eta_k=x^{k-1}dx/y,\ 1\le k\le g\) 为微分基，按此顺序取阿贝尔对数。记 \(C_0=(0,1)\)，则 \(\operatorname{div}(s)=p(C_0-O)\)。对 \(1\le j\le g\)，令 \(\tau^j=2\)，取 \(x=\tau\)、\(s\) 在极大理想中的点 \(P_\tau\)（由 Hensel 引理唯一确定），取点差 \([P_\tau-C_0]\) 从 \(\mathbf Q_2(\tau)\) 到 \(\mathbf Q_2\) 的迹 \(B_j\)。其二次下降值是下列平方类
\[
 z_j=1+\alpha^{p+2j}.
\]
确实，\(C_0\) 的根坐标值为平方，迹对应的范数是 \(\alpha^{-2j}(1-(-1)^j2\alpha^{2j})\)。两个符号的商属于 \(1+\alpha^{2p+1}\mathcal O_{L_2}\)，在这个群里每项都是平方，由强 Hensel 引理即得。各 \(p+2j\) 互异、为奇数且小于 \(2p\)。任一非空乘积的首个非零项在相应的最小奇次出现；若 \(v_\alpha(v)>0\)，则 \((1+v)^2-1\) 的赋值一旦小于 \(2p\) 必为 \(2v_\alpha(v)\)。剩余域只有两个元素，故这些平方类独立。局部二挠为零，因为根多项式不可约，分歧点的偶子集给出的二挠没有非零不变量。紧 \(2\)-进李群 \(J(\mathbf Q_2)\) 的二进完备化因而是秩 \(g\) 的自由 \(\mathbf Z_2\) 模。上述 \(g\) 个类模二独立，故其迹点在完备化中成基。

在 \(C_0\) 盘上展开 \((1+4x^p)^{-1/2}\) 后逐项积分，\(\operatorname{Tr}(\tau^l)\) 在 \(j\nmid l\) 时为零，在 \(j\mid l\) 时为 \(j\,2^{l/j}\)。于是
\[
 (\log B_j)_k=\sum_{\substack{n\ge0\\j\mid k+pn}}
 (-1)^n {2n\choose n}\frac{2^{q}}{q},\qquad q=(k+pn)/j.             \tag{4}
\]
这里的积分可在形式尖点盘上计算。两边都是以 \(x\) 为参数的收敛幂级数，由不变微分确定导数与零常数项，取迹与局部对数交换。对 \(n\ge1\)，\(q>2\)，\(q-v_2(q)\ge2\)，中央二项式为偶数。故这些项均被 \(8\) 整除。对 \(n=0\)，模四只剩 \(q=1,2\)。于是 \((\log B_j)/2\bmod2=e_j+e_{2j}\)，下标大于 \(g\) 的 \(e_i\) 记零。这组列模二为单位下三角矩阵，故
\[
 \log J(\mathbf Q_2)=2\mathbf Z_2^g,\qquad
 e_j\ \longleftrightarrow\
 \prod_{a\ge0,\ 2^a j\le g} z_{2^a j}                               \tag{5}
\]
是用 \(\log/2\bmod2\) 识别 \(J(\mathbf Q_2)/2\) 与 \(\mathbf F_2^g\) 后的根坐标平方类。

## 3. 反例在整格中决定的三维子空间

设 \(c\) 偶，\(a,b\) 奇，\(h=v_2(c)\ge1\)。奇次幂差的分解给 \(v_2(a+b)=ph\)。在以 \(c\) 为分母的点 \(P_c\) 上，\(-ab\equiv a^2\bmod 2^{ph}\)，故 \(x=w^{-2}\) 且 \(v_2(w)=h\)。在无穷远盘用 \(y=2w^{-p}(1+w^{2p}/4)^{1/2}\)，可以改变 \(w\) 的符号。代入 \(\eta_k\) 并从 \(O\) 积分得
\[
 -\sum_{n\ge0}\frac{(-1)^n{2n\choose n}}{16^n}
             \frac{w^{p-2k+2pn}}{p-2k+2pn}.
\]
为核对积分的基点，可在无穷远取整模型坐标 \(u=1/x,\ v=s/x^{g+1}\)，则 \(v^2+vu^{g+1}=u\)，\(O\) 为原点、\(v\) 为参数。在上述代入下 \(u=w^2,\ v=w(1+w^{2p}/4)^{1/2}-w^{p+1}/2\)。在 \(w\in2\mathbf Z_2\) 上该级数收敛且落在 \(O\) 的形式盘，故无穷远阿贝尔对数的常数项为零。积分的所有分母为奇数，每个 \(n\ge1\) 的项比首项多出至少 \(n(2ph-4)\) 位。故 \(\log[P_c-O]/2^h\bmod2=e_g\)。当 \(h=1\) 时，这个全局点的局部平方类由 (5) 等于 \(z_g=1+\alpha^{2p-1}\)。Stoll 引理 7.5 给 \((t_1,z_g)_2=-1\)，与 (3) 矛盾。此后 \(h\ge2\)。

其余两点的横坐标为 \(x_1=-ac/b^2,\ x_2=-bc/a^2\)，满足 \(x_2/x_1=(b/a)^3\equiv-1\bmod2^{ph}\)。通过交换分子里的两个坐标，各自取靠近 \(C_0\) 的支，记点差为 \(D_1,D_2\)，并记 \(D_3=[P_c-O]\)。前两者的第 \(k\) 个对数坐标为
\[
 I_k(x)=\sum_{n\ge0}(-1)^n{2n\choose n}\frac{x^{k+pn}}{k+pn}.
\]
当 \(n\ge1\) 时写 \(l=k+pn\ge p+1\)，用 \(v_2(l)\le l-1\) 可见各项赋值大于 \(2h\)。首项 \(x_1^k/k\) 在 \(k=1\) 有唯一最低赋值 \(h\)。两点之和的首项在奇 \(k\) 时由 \(x_2/x_1\equiv-1\bmod2^{ph}\) 消去；在偶 \(k\) 时其赋值为 \(kh+1-v_2(k)\)，唯一最小者为 \(k=2\)。于是
\[
 2^{-h}\log D_1\equiv e_1,\quad
 2^{-2h}\log(D_1+D_2)\equiv e_2,\quad
 2^{-h}\log D_3\equiv e_g\pmod2.                                   \tag{6}
\]
这是局部对数向量的标度。令 \(\Lambda=2\mathbf Z_2^g\)，令 \(H\) 为这三个向量的 \(\mathbf Q_2\) 张成空间与 \(\Lambda\) 的交。将 (6) 的三个左端各乘二，得到 \(\Lambda\) 中三个向量，在 \(\Lambda/2\Lambda\) 中线性独立，因而可扩充为 \(\Lambda\) 的基。它们遂为 \(H\) 的基，\(H/2H\) 在 (5) 的坐标下恰为 \(\langle e_1,e_2,e_g\rangle\)。

## 4. 全局饱和与非分歧核

将符号 \(+1,-1\) 分别记作位 \(0,1\)。由 Stoll 引理 7.5，在 \(z_j\) 上两个符号的位向量是 \((1,[3\mid p-2j])\)。用 (5) 后，在 \(e_g=z_g\) 上取值 \((1,0)\)，在 \(e_1+e_2=z_1\) 上取值 \((1,[p\equiv2\bmod3])\)。在 \(e_1\) 上第二位为
\[
 \#\{1\le k\le m:2^k\equiv p\bmod3\}\bmod2.
\]
当 \(p\equiv1\bmod3\) 时这就是 \(\lfloor m/2\rfloor\bmod2\)。故二符号联立作用在 \(H/2H\) 上的秩恰为 \(d\)。

令 \(F=J(\mathbf Q)\otimes\mathbf Z_2\)，它因 Mordell–Weil 定理与无有理二挠而自由且有限生成。先在 \(F\otimes\mathbf Q_2\) 内取 \(D_1,D_2,D_3\) 的张成空间，再与 \(F\) 相交得 \(U\)。式 (6) 给 \(U\) 的秩三，且它是 \(F\) 的直和项。其局部对数落在 \(H\)。由 (3)，\(U/2U\) 在 \(H/2H\) 中的像维数至多为 \(3-d\)，因为模二完备化仍由全局点代表。于是至少 \(d\) 个全局独立平方类在 \(L_2\) 成为平方，证得 (2)。这一步在全局格中取饱和后计算核，不要求 (6) 中局部除以二的点有全局二分点。

在此核上取 \(p\) 上方的赋值奇偶向量。第 1 节证明了它的秩至多为 \(\epsilon\)。取这个映射的核，即得至少 \(d-\epsilon\) 个全局独立平方类，实位为正、在二处为平方、在所有奇素位有偶赋值。逐个开平方所得扩张处处非分歧，且在二处完全分裂。由二次 Kummer 理论和普通希尔伯特类域的互反同构，即得 (1) 的第一个界。

### 4.1 反向检验严格 Selmer 条件

令 \(S\) 为通常二 Selmer 群中在二处局部化为零的子群。记 \(S_{\rm nr}\) 为其中在 \(L\) 的全部有限位诱导非分歧二次特征的子群。各处的下降检验可反向进行，得到
\[
 \begin{array}{ll}
 \epsilon=0:&S=S_{\rm nr}\simeq\mathrm{Hom}(\mathrm{Cl}(L),\mathbf F_2),\\
 \epsilon=1:&S_{\rm nr}\simeq\mathrm{Hom}(\mathrm{Cl}(L),\mathbf F_2),
 \qquad\dim_{\mathbf F_2} S/S_{\rm nr}\le1,
 \end{array}                                                       \tag{7}
\]
因此 \(S_{\rm nr}\) 的维数对所有指数都恰等于纯域普通二类秩。Wieferich 情形的额外一维来自 \(p\) 处容许的分歧局部线，是否有这样的全局 Selmer 类还须判断。

证明如下。一个普通希尔伯特类域的二次特征对应于一个正的根坐标 \(\beta\)，其有限赋值均为偶数，故范数为有理平方。二上方的唯一素理想 \((\alpha)\) 主，故完全分裂。真实位上平方类平凡。对 \(\ell\nmid2p\)，局部下降像等于非分歧上同调 \(H^1_{\rm nr}(\mathbf Q_\ell,J[2])\)。包含关系见第 1 节；等号也可由维数得到，左侧 \(J(\mathbf Q_\ell)/2\) 与 \(J[2](\mathbf Q_\ell)\) 等大，右侧为 Frobenius 减一的余核，与其核等大。偶次数条件在这里通过范数平方实现，因为根置换模在奇数次时分解为常数及增广模。若 \(\epsilon=0\)，全分歧的奇次局部扩张 \(L_p/\mathbf Q_p\) 在平方类上的范数为同构，故 \(\beta\) 在 \(p\) 处已为平方。它满足所有 Selmer 条件，反向包含也由第 1 节同一局部论证得到。

若 \(\epsilon=1\)，曲线有限分歧点在 \(\mathbf Q_p\) 上的轨道有两个，故 \(J(\mathbf Q_p)[2]\) 的维数为一。局部 \(J(\mathbf Q_p)/2\) 亦为一维。令 \(r\) 是首一模型的有理根，其余根为 \(r\zeta_p^j\)。有理分歧点类 \([(r,0)-O]\) 在第一个坐标取 \(f'(r)=pr^{p-1}\)，在第二个坐标取 \(r(1-\zeta_p)\)（可另选 \(\zeta_p\) 的共轭）。两个赋值都是奇数，故该类生成局部像。这给出 \(S/S_{\rm nr}\) 的上界；处处非分歧的类满足 \(p\) 处条件，恰须在两个素位均分裂。

记有理局部因子与 \(\mathbf Q_p(\zeta_p)\) 因子的素依次为 \(\mathfrak p_0,\mathfrak p_1\)。由 \((p)=\mathfrak p_0\mathfrak p_1^{p-1}\)，\([\mathfrak p_0]\) 在类群模二为零。绝对不同理想为 \((\alpha)^{p-1}\mathfrak p_1^{p-2}\)，由 Hecke 的不同理想平方类定理，\([\mathfrak p_1]\) 在类群模二也恒为零。因此每个普通二次类群字符已在两素分裂，得到 (7)。先前以 \([\mathfrak p_1]\ne0\bmod2\) 导出的 \(d+1\) 二秩门槛没有适用指数。[不同理想的分解，§2](FIRST_CASE_PURE_CLASS_NORM_DECOMPOSITION_AND_THREE_CHARACTERS.md) · [Hecke 定理](https://www.numdam.org/article/JTNB_2008__20_3_811_0.pdf#page=15)

式 (7) 表明，在非 Wieferich 情形，纯域的二类秩恰好是严格 Selmer 群的维数。若要把 (2) 用于二类秩已经达到门槛的指数，可进一步检验这些非分歧类能否提升为四 Selmer 类或由有理点实现。

在 Wieferich 情形，\(S/S_{\rm nr}\) 是否有一维也可由一个显式环理想类完全判定。取 \(X=(\alpha-2)^{p-1}/p,\ w=\alpha-2+(1+X)^2\)，则 \(S\) 是 \(\operatorname{Pic}(\mathbf Z[\alpha])/\langle[(w)/\mathfrak p_1]\rangle\) 的全体二次字符。此式同时指定了两颗 \(p\) 上素的分歧型；(7) 的普通类群同构亦可直接引用 Shnidman–Siad 对纯域的定理。[环类商的证明及整数检验](FIRST_CASE_STRICT_SELMER_AS_AN_EXPLICIT_RING_CLASS_QUOTIENT.md) · [Shnidman–Siad，定理 3.9](https://arxiv.org/pdf/2506.13749#page=11)

## 5. 在圆分开根域上取全部共轭

取 \(s=d-\epsilon\) 个上述平方类 \(\beta_i\)。\(K\) 在二处非分歧，\(2\) 的赋值为一，所以 \(M/K\) 的次数为 \(p\)，\(G=\mathrm{Gal}(M/\mathbf Q)\) 是仿射群 \(\mathbf F_p\rtimes\mathbf F_p^\times\)。\(L\) 的固定子群是乘法群。限制到 \(M\) 保持这些范数平方类的独立性。事实上循环扩张 \(M/L\) 的唯一二次子域由 \(\sqrt{p^*}\) 生成，\(p^*=(-1)^{(p-1)/2}p\)；该平方类的有理范数为 \((p^*)^p\)，非平方。

设 \(V\) 是 \(\mathbf F_2^p\) 的坐标和为零的子模，\(G\) 按仿射置换作用。由于 \(p\) 为奇数，置换模为 \(\mathbf1\oplus V\)。在代数闭包上，对平移群作特征分解，\(V\) 的 \(p-1\) 条不同特征线被乘法群传递置换，故 \(V\) 绝对单，\(\operatorname{End}_G(V)=\mathbf F_2\)。把第 \(i\) 个置换模的标准基映到 \([\beta_i]\) 的 \(p\) 个共轭；其坐标全一向量映为零，由范数平方可知。所诱导的 \(V^{\oplus s}\to M^\times/M^{\times2}\) 为单射。若有非零核，它含一个单子模 \(V\)，其各投影均为某个 \(c_i\in\mathbf F_2\) 倍恒等，且有一个 \(c_i\ne0\)。把单子模中对应于 \(e_0+\mathbf1\) 的向量代入，就得 \(\sum_i c_i[\beta_i]=0\)，与限制后的独立性冲突。

故全部共轭生成维数 \((p-1)s\) 的平方类空间，开平方给出 (1) 的第二个界。非分歧性与二处分裂性在基变换、共轭与合成下保持。更精确地，所得类群商为 \((V^\vee)^{\oplus s}\)，其在 \(\mathrm{Gal}(M/K)\) 下没有不变量。若 \(s=2\)，\(M\) 的实位数为零，复位对数为 \(p(p-1)/2\)。对 \(p\ge11\)，
\[
       2(p-1)>2+2\sqrt{\,1+p(p-1)/2\,}.
\]
因此 Golod–Shafarevich 类域塔判据给出 \(M\) 的无限非分歧二类域塔。还可在全塔保留指定分裂条件。由 (7) 的局部证明，\(S_{\rm nr}\) 中每个平方类在 \(p\) 上方均为平方。因此刚构造的全部共轭开根在 \(2p\) 上方均完全分裂。

为证明全塔断言，设 \(G_0\) 为 \(M\) 的最大非分歧 pro-\(2\) 扩张群，\(D_0,R_0\) 为其最小生成元数与关系数。Shafarevich 的关系界给 \(R_0-D_0\le p(p-1)/2\)。在 \(G_0\) 中为每个 \(2p\) 上方的素位添加一个 Frobenius 等于一的关系，得商群 \(G'\)，相应的最小生成元数、关系数记 \(D',R'\)。若添了 \(t\) 个关系，则
\[
 R'-D'\le R_0-D_0+t .
\]
事实上，在原最小表示中加入这 \(t\) 个关系后，模 Frattini 子群恰有 \(D_0-D'\) 个独立的线性关系；相应的关系和生成元可以成对消去，给出所述上界。二处的分歧指数至少 \(p\)，故其上至多 \(p-1\) 个素位；\(p\) 处的分歧指数至少为 \(p-1\)，其上至多 \(p\) 个素位。于是 \(t\le2p-1\)。先前的初等扩张给 \(D'\ge2(p-1)\)，直接计算对 \(p\ge11\) 有
\[
 (2(p-1))^2/4-2(p-1) > p(p-1)/2+2p-1 .
\]
因此 \(R'<(D')^2/4\)，由 Golod–Shafarevich 群不等式，\(G'\) 无限。这给出的全塔在两个指定有理素数上都保持原完备化。[Hajir–Maire，定理 1–3](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/642EE0EB7DF3C8BF2E566C7D809EDA42/S0010437X01000525a.pdf/tamely-ramified-towers-and-discriminant-bounds-for-number-fields.pdf)

### 5.1 塔底的精确根判别式

记 \(\mathrm{rd}(M)=|\operatorname{disc}(M)|^{1/[M:\mathbf Q]}\)。由局部分歧可算得
\[
 \mathrm{rd}(M)=2^{\,1-1/p}
 \begin{cases}
  p^{(p^2-2)/(p(p-1))},&\epsilon=0,\\
  p^{(p-2)/(p-1)},&\epsilon=1 .
 \end{cases}                                                      \tag{8}
\]
二处有全分歧次数 \(p\) 的纯扩张与非分歧的圆分扩张，故贡献 \(2^{1-1/p}\)。若 \(\epsilon=1\)，在 \(p\) 处局部合成仅为 \(\mathbf Q_p(\zeta_p)\)，给第二行。若 \(\epsilon=0\)，在 \(p\) 处 \(L,K\) 的全分歧次数互素，\(M\) 全分歧。先对 \(L/\mathbf Q\) 局部化；\(\alpha-2\) 的 Eisenstein 方程给出整基，导数 \(p\alpha^{p-1}\) 的 \(L\)-赋值为 \(p\)。再看 \(M/L\)，局部为全分歧的 \(p-1\) 次驯扩张，相对不同理想的 \(M\)-赋值为 \(p-2\)。不同理想的塔公式给 \(p(p-1)+(p-2)=p^2-2\)。其余有限位均非分歧，得到 (8)。以上非分歧塔每个有限层的根判别式恒为 (8)。特别是 \(\epsilon=0\) 时它随 \(p\) 增大；仅使用与 \(p\) 无关的通用根判别式下界，不能从此塔推出对大指数的矛盾。

## 6. 指数实例与尚缺的算术输入

| \(p\) | \(m\) | \(\epsilon\) | 严格核下界 \(d\) | \(r_2\mathrm{Cl}(L)\) 下界 | \(r_2\mathrm{Cl}(M)\) 下界 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 37 | 5 | 0 | 1 | 1 | 36 |
| 59 | 5 | 0 | 2 | 2 | 116 |
| 67 | 6 | 0 | 2 | 2 | 132 |
| 1093 | 10 | 1 | 2 | 1 | 1092 |
| 3511 | 11 | 1 | 2 | 1 | 3510 |

例如对 \(59,67\)，只须独立证明纯域的二类群为循环群（含平凡群），即可用此法排除两个费马情形。Stoll 推论 7.7 所用的 \(37,59\) 纯域类群计算以 GRH 为前提，本文未用其数值作无条件上界。对任一指数，即使 \(d-\epsilon=0\)，(2) 仍给至少一个局部平凡的非零有理 Kummer 类。一般非正则指数的证明尚缺独立的上界，或需要在 (2) 的严格核内排除确能由有理点生成的类。[Stoll，推论 7.6–7.7](https://mathe2.uni-bayreuth.de/stoll/papers/ratpts-selmer-2016-12-07.pdf) · [局部积分与符号秩复算](verify_fermat_simultaneous_two_descent.py) · [其他费马商的秩下界](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)
