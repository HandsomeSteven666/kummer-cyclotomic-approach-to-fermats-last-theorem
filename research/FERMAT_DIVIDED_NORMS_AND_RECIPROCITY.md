# 两个自然范数的整除商、交叉互反与精确射线阶

取素数 \(p\ge5,\ e=p-1,\ F=\mathbf Q(\xi),\ \pi=1-\xi,\ u=1+\xi,\ s=-\xi\)。令 \(a,b,c\) 为假设的非零本原整数解，采用 \(a^p+b^p+c^p=0\) 的符号。第一情形任选 \(c\)，第二情形取 \(p\mid c\)。记 \(X=a+b,\ Y=b+c,\ Z=a+c,\ d=2c,\ \alpha=a+\xi b,\ V=Z+\xi Y=\alpha+uc\)。在前稿的记号中
\[
 (\alpha)_{p'}=I^p,\quad (V)_{p'}=IJ,\quad
 (L)_{p'}=JD_Y,\quad (M)_{p'}=J\bar D_Z .
\]
这里下标表示剥去唯一的 \(p\) 素理想。以下的 \(L,M\) 始终用同一个 \(V\) 作除式。[自然余因子的构造，第 6 节](FERMAT_EXTERNAL_IDEAL_NORM_AND_LOCAL_FIBRES.md)

## 1. 在整系数多项式环中降一次

定义首一齐次型 \(R(x,y)=F_0(x,y,sy)/(x-\pi y)\)，其中
\[
 F_0(x,y,z)=(x+z-y)^p+(x+y-z)^p+(y+z-x)^p .
\]
即 \(R(x,y)=( (x-u y)^p+(x+u y)^p+(\pi y-x)^p)/(x-\pi y)\)。线性分母为首一因子，次数为 \(e\) 的商属于 \(\mathcal O_F[x,y]\)。置 \(L=R(X,Y),\ M=\bar R(X,Z)=R(X,Z/s)\)，最后的等号由交换 \(y,z\) 得到。再置多项式 \(P=(a^p+b^p)/(a+\xi b)\)。以下两个商都是 \(\mathcal O_F[a,b,c]\) 内次数 \(e-1=p-2\) 的齐次型：
\[
           U_Y=\frac{L+2^e(c^e-uP)}{V},\qquad
           U_Z=\frac{M+2^e(c^e-uP)}{V}.                                  \tag{1}
\]
确实，在 \(V=0\) 上有 \(Z=sY,\ X-\pi Y=-2c,\ \alpha=-uc\)，故
\[
 -2cL=2^p(a^p+b^p+c^p)=2^p(-ucP+c^p).
\]
这证明第一处分子的整除性。交换 \(a,b\) 并共轭，\(V,\alpha\) 分别乘 \(\xi^{-1}\)，\(uP\) 不变，得第二处。这里整除在使用费马方程之前就成立。使用方程后 \(P=-c^p/\alpha\)，所以
\[
 F_Y:=\alpha U_Y-d^e=\frac{\alpha L}{V},\qquad
 F_Z:=\alpha U_Z-d^e=\frac{\alpha M}{V},\qquad
 (F_Y)_{p'}=I^eD_Y,\quad(F_Z)_{p'}=I^e\bar D_Z.                         \tag{2}
\]
这给出了两余因子之间一个具有相同常数项的整方程，特别有 \(F_Y-F_Z=\alpha(U_Y-U_Z)\)。

## 2. 标记素的确切重数

令 \(E=U_Y+\xi U_Z\)。任取 \(\mathfrak r\mid I\)，设底素为 \(r\)，且 \(w=v_r(c)\)。则
\[
 v_{\mathfrak r}(U_Y)=v_{\mathfrak r}(U_Z)=0,\qquad
 U_Z/U_Y\equiv-\xi^{-1}\pmod{\mathfrak r^w},\qquad v_{\mathfrak r}(E)=w. \tag{3}
\]
以下计算同时求出第一项消去后的下一项。在 \(\alpha=0\) 上置 \(a=-\xi b\)。这时 \(V=uc,\ P=p\xi^{-1}b^e,\ X=\pi b,\ Z/s=b+c/s\)。写 \(R(\pi b,b+c)=\sum_{k=0}^e A_k b^{e-k}c^k\)。乘回 \(-\pi c\)，分子成为 \((-2\xi b-uc)^p+(2b+uc)^p+(\pi c)^p\)，故
\[
 A_k=2^{e-k}\binom p{k+1}u^{k+1}
             \frac{\xi^{-1-k}-1}{\pi}\qquad (0\le k<e).
\]
式 (1) 的常数由 \(A_0=2^eup\xi^{-1}\) 抵消。在 \(U_Y\) 的尖点值中留下 \(A_1 b^{e-1}/u\)；在 \(U_Z\) 中留下其 \(1/s\) 倍。于是 \(E\) 在 \(\alpha=0\) 上的首项为
\[
             \frac{(1+\xi^{-1}) A_2}{u}\, b^{e-2}c .                    \tag{4}
\]
\((\xi^{-j}-1)/\pi\) 对 \(j=2,3\) 都是单位，\(u\) 及 \(1+\xi^{-1}\) 也是单位。\(r\equiv1\bmod p\) 保证 \(r>p\)，所以 \(A_1,A_2\) 都是该处单位。原点满足 \(v_{\mathfrak r}(\alpha)=pw,\ v_{\mathfrak r}(b)=0\)，在整数多项式中替换 \(a\) 的误差至少为 \(pw\)，从而 (3) 按全部重数成立。

因此在 \(I\ne1\) 时 \(E\ne0\)，且 \((E)_{p'}=IK\)，其中 \(K\) 为与 \(I\) 互素的整理想，\([K]=[I]^{-1}\)。还能统一界住 \(\gcd(NK,|c|)\)。为此置 \(E_k=E(-\xi^k,1,0)\)，\(0\le k<p,\ k\ne1\)。在这些点 \(P=0\)，故
\[
 E_k=\frac{R(1-\xi^k,1)+\xi R(1-\xi^k,\xi^{k-1})}{\xi-\xi^k}\ne0.
\]
非零性来自前稿的根首项 \(\rho/\pi\bmod\pi=1-2z,\ z^e=2\)。两个分子项分别除以 \(\pi^e\)，其剩余均为 \((k-1)^e-2=-1\bmod p\)，故相加后仍非零。令 \(C=\prod_{k\ne1}|N_{F/\mathbf Q} E_k|\)。对每颗 \(r\ne p\) 整除 \(c\) 和每个未标记的 \(\mathfrak q\mid r\)，有 \(a\equiv-\xi^k b\bmod\mathfrak q^w\) 对某个 \(k\ne1\) 成立。理由是 \(a^p+b^p=-c^p\) 中 \(p\) 个线性因子模 \(\mathfrak q\) 两两相异，唯一非单位因子的赋值为 \(pw\)。故 \(\min(w,v_{\mathfrak q}(E))\le v_{\mathfrak q}(E_k)\)。在标记处理想 \(K\) 的赋值已为零，对 \(r\) 上各处乘剩余次数相加即得 \(\gcd(NK,|c|)\mid C\)。当 \(\mathcal T=\max(|a|,|b|,|c|)\) 时，
\[
 NK\ll_p \mathcal T^{e(e-1)}/NI,\qquad
 ND_Y,\ ND_Z\asymp_p \mathcal T^{e(e-1)}NI .
\]
第一式按次数估计每个复嵌入，第二式见前稿 (13)。这里的节省以自然余因子作比较。与原来的 \(NI\) 相比，上界仍不能给出下降。

## 3. 两个具体的库默尔扩张与整体互反

取 \(\theta_i=-dF_i\)，\(i=Y,Z\)。由 (2) 有
\[
                    \theta_i=d^p-d\alpha U_i .                           \tag{5}
\]
因而每颗 \(\mathfrak q\mid U_i,\ \mathfrak q\nmid 2pc\) 都在 \(F(\sqrt[p]{\theta_i})/F\) 中完全分裂。每颗 \(\mathfrak r\mid I\) 在两扩张中也都完全分裂，因为 \(\theta_i/d^p=1-\alpha U_i/d^e\equiv1\bmod\mathfrak r^w\)。两处均由 Hensel 引理给出实际局部根。在 \(2pc\) 外，第 \(i\) 个扩张发生分歧当且仅当 (2) 中相应余因子的重数非 \(p\) 倍。这一判别使用驯 Kummer 理论，允许该扩张退化为基域。

第二情形设 \(h=v_p(c)\ge2,\ H=ph-1=v_p(X)\)。在 \(F_\pi\) 上有
\[
 F_Y\equiv-\pi^eY^e,\qquad F_Z\equiv-\bar\pi^e Z^e
                         \pmod{F_\pi^{\times p}}.                        \tag{6}
\]
事实上 \(R(0,1)=-\pi^e\)，\(R(t,1)/R(0,1)=1+O(\pi^{eH-1})\) 对 \(v_p(t)=H\) 成立，由各根的赋值一可见；共轭式同样成立。又 \(\alpha/V=(1+uc/\alpha)^{-1}=1+O(\pi^{eh-1})\)，这两个深度均大于 \(p\)，故误差是局部 \(p\) 次幂。\(Y,Z\) 都是有理整数的带符号 \(p\) 次幂。因 \(\bar\pi=\pi/s\)，\(\theta_Y/\theta_Z=F_Y/F_Z\) 在当地的 Kummer 类为 \(\xi^{-1}\)，它生成的扩张恰是 \(F_\pi(\zeta_{p^2})\)。若 \(p\nmid h+1\)，这两个 \(\theta_i\) 的当地 Kummer 类还线性无关。其共同赋值 \(e(h+1)\) 非 \(p\) 倍，而其商是非平凡的单位类。

两余因子之间亦有一条保留共同素的整体关系。对 \(\mathfrak q\nmid p\) 任选一致化元 \(\varpi_{\mathfrak q}\)，记 \(\ell_{\mathfrak q}(x)\in\mathbf F_p\) 为 \(x\varpi_{\mathfrak q}^{-v_{\mathfrak q}(x)}\) 的剩余 \(p\) 次幂符号相对 \(\xi\) 的指数。则第二情形 \(h\ge2\) 时
\[
 \sum_{\mathfrak q\mid D_Y}v_{\mathfrak q}(D_Y)\ell_{\mathfrak q}(F_Z)
 =
 \sum_{\mathfrak q\mid\bar D_Z}v_{\mathfrak q}(\bar D_Z)\ell_{\mathfrak q}(F_Y)
                 \quad\text{于 }\mathbf F_p .                            \tag{7}
\]
在 \(\mathfrak r\mid I\) 两个 \(F_i\) 都是 \(-d^e\) 乘以 \(1+O(\mathfrak r^w)\)，其 Hilbert 符号为一，且 \(D_Y,\bar D_Z\) 在此皆为单位。在 \(\pi\) 处由 (6) 只需检查 \((\pi,\bar\pi)_p=1\)。配对交错，且 \(\pi=N_{F_\pi(\zeta_{p^2})/F_\pi}(1-\zeta_{p^2})\)，所以 \((\xi,\pi)_p=1\)，给出所需等式。其余处的驯符号公式和整体乘积公式给 (7)，共同素处更换一致化元的两项恰好抵消。在只整除一侧的素上，另一侧的单位符号还可换成 \(\ell_{\mathfrak q}(\alpha(U_Y-U_Z))\)，因为 (2) 给两者模该素相差至多一个负号。此处 \(p\) 为奇数。[Milne，III §4、V §5 的 Hilbert 配对与乘积公式](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 4. 低次型之商在射线类群中的阶

仍取第二情形 \(h\ge2\)。\(U_Y,U_Z\) 在 \(\pi\) 都有赋值 \(e-1\)，所以 \(U_Y/U_Z\) 生成一个与 \(\pi\) 互素的分式理想 \(\mathfrak U\)。令
\[
 m_0=eh-1,\qquad N=e m_0+1,\qquad
 g=\xi^2\frac{U_Y/U_Z}{\overline{U_Y/U_Z}} .
\]
对每个 \(n\ge1\)，有
\[
 v_\pi(g-1)=N,\qquad
 \operatorname{ord}_{\mathrm{Cl}_{\pi^n}(F)}
 [\mathfrak U/\bar{\mathfrak U}]
        =p^{\max(0,\lceil(n-N)/e\rceil)}.                                \tag{8}
\]
证明中须区别范数之比 \(L/M\) 和整除商之比。写 \(f_i=d^e/F_i\)，由 (2)
\[
 \frac{U_Y}{U_Z}=\frac{L}{M}\frac{1+f_Y}{1+f_Z},\qquad
 v_\pi(f_Y)=v_\pi(f_Z)=e m_0 .
\]
取 \(r=L/M\)。由第 3 节的根估计
\[
 r=\xi^{-1}(Y/Z)^e(1+O(\pi^{eH-1})).
\]
\(Y+Z=X+2c\) 有 \(p\) 赋值 \(h\)，故 \(r\equiv \xi^{-1}\bmod\pi^2\)，而且 \(\xi^2 r/\bar r=1+O(\pi^{eH-1})\)，其中有理因子精确抵消。由 \(f_Y/f_Z=r^{-1}\) 可得 \(v_\pi(f_Y-f_Z)=e m_0+1=N\)。\((1+f_Y)/(1+f_Z)-1\) 也恰有这一赋值。由于 \(N\) 是奇数，共轭在这一剩余分次上乘 \(-1\)，取共轭之商后首项乘二。又 \(eH-1-N=eh-2>0\)，所以 \(v_\pi(g-1)=N\)。

对非零整数 \(b_0\)，深主单位的对数给 \(v_\pi(g^{b_0}-1)=N+e v_p(b_0)\)。若 \(n>N\) 且有全局单位 \(\epsilon\) 使 \(\epsilon g^{b_0}\equiv1\bmod\pi^n\)，则 \(\epsilon\equiv1\bmod\pi^2\)。\(\epsilon/\bar\epsilon\) 各共轭的模都为一，为单位根；在 \(F\) 中模 \(\pi^2\) 为一的单位根只有一。再取共轭之商得 \(g^{2b_0}\equiv1\bmod\pi^n\)，故上述赋值条件也是必要条件。这证明 (8)，包括 \(n\le N\) 时阶为一。

具体而言，\([\mathfrak U/\bar{\mathfrak U}]\) 生成从模 \(\pi^{N+1}\) 降到模 \(\pi^N\) 的核。这个核是 \(\mathbf F_p\) 加法群的商，由 (8) 可知非零。它的 Galois 权是 \(N\equiv1\bmod e\)。在项目的固定权一塔 \(F_P\) 中，可以读出对应的带重数的素理想和：
\[
 v_p\left(\sum_{\mathfrak q\nmid p}
  (v_{\mathfrak q}U_Y-v_{\mathfrak q}U_Z)\,F_P(\mathfrak q)\right)
                 =eh-2 .                                                  \tag{9}
\]
为见此式，把 \(\log g\) 投影到权一。其首项深度 \(N\) 在权一，沿 \(\mathbf Z_pG_1,\ v_\pi(G_1)=1\) 的坐标赋值为 \((N-1)/e=m_0\)。已标定的局部字符在 \(pG_1\) 处取单位值，故字符赋值为 \(m_0-1\)。整体互反只改变符号，取 \(\mathfrak U/\bar{\mathfrak U}\) 使奇字符值加倍，均不改变赋值。所用固定塔的第一层为 \(F(\sqrt[p]{p})\)。[固定字符的构造与局部标定，第 1 节](SECOND_CASE_LINEAR_COMPLEMENTS_FIXED_CHARACTER.md)

这一对低次型还同时给出可用绝对范数检测的偶分量。写 \(T(n,j)=p^{\max(0,\lceil(n-j)/e\rceil)}\)，则对每个 \(n\)，\([\mathfrak U\bar{\mathfrak U}]\) 和 \([\mathfrak U/\bar{\mathfrak U}]\) 在同一射线类群生成的子群为
\[
              \mathbf Z/T(n,eh)\ \times\ \mathbf Z/T(n,N).               \tag{10}
\]
令 \(v=\xi U_Y/U_Z\)。\(Y/Z=-1+(X+2c)/Z\)，故 \((Y/Z)^e-1\) 的 \(\pi\) 赋值为 \(eh\)，其余乘法误差严格更深。于是 \(v\bar v\) 与有理数 \((Y/Z)^{2e}\) 之商属于 \(1+\pi^{eh+1}\)，相应绝对范数与 \((Y/Z)^{2e^2}\) 之商也属于此群。\(2e^2\) 是 \(p\) 进单位。故 \(v\bar v-1\) 与 \(N_{F/\mathbf Q}(v\bar v)-1\) 的 \(\pi\) 赋值都恰为 \(eh\)。每个全局单位的绝对范数都等于一，取范数可见改变生成元无法提高这条理想的阶消失深度。取整数幂的赋值如 (8)，给出第一因子。共轭在两类上分别取恒等与取逆，二者的子群阶都是奇数，交为平凡，得直积。

## 5. 非正则指数 37 的实际分支与固定塔

在下面两条局部分支上，(5) 能强制一侧的库默尔根，同时允许固定权一塔任意高层的任意 Frobenius。取 \(c=1\)，在 \(B^p=-1-A^p\) 上看 \(U_Y(A,B,1)\)，以 \(A\) 为局部参数。表内最后两列是模 \(q\) 下的 \((q-1)/37\) 次幂，\(\gamma=1,37\) 分别指定第一或中央第二情形的 Barlow 根条件。

| \(\gamma\) | \(q\) | \(\xi\) | \(A\) | \(B\) | \(dU_Y/dA\) | \(\theta_Z^{(q-1)/37}\) | \(37^{(q-1)/37}\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 6883 | 1089 | 2934 | 2611 | 943 | 2045 | 1345 |
| 37 | 5107 | 2231 | 4518 | 1960 | 3607 | 34 | 2863 |

两行均满足费马式、\(U_Y=0\) 及 \(\theta_Y=2^p\bmod q\)。\((A+1)/(B+1)\) 与 \(\gamma(A+B)/(B+1)\) 都是非零 \(p\) 次幂。三坐标同时乘以 \(1/(B+1)\) 即使 \(Y=1\) 并使其余两个指定根存在；\(\theta_i\) 齐次次数为 \(p\)，缩放保持其符号。表中导数可用隐微分求得，程序用模 \(q^2\) 的差商独立计算。它们都非零，因此可以在 \(\mathbf Q_q\) 中把 \(U_Y\) 提升到零，或者提升到任意指定的 \(q^w,\ w\ge1\)；非零单位的剩余符号和两个 Barlow 根条件均保留。此处的局部第二情形指在 \(q\ne p\) 实现乘子 \(\gamma=p\)。

这两个数值见证也给出特征零域交。对任一行，取 \(U_Y=0\) 的精确提升，把其 \(A,B\) 及上述两个比值的 \(p\) 次根添到 \(F\)，记所得域为 \(K\subset\mathbf Q_q\)。这些坐标都为代数数，因为平面费马曲线光滑且几何不可约，而非零的 \(U_Y\) 次数为 \(p-2\)，交集有限。嵌入 \(K\subset\mathbf Q_q\) 给绝对次数一的素。若 \(K\) 含 \(p^{1/p}\)，则表中最后一列必须为一。因此 \(K\) 与固定权一 \(\mathbf Z_p\) 塔的每个有限层 \(T_k/F\) 线性无交，其唯一的次数 \(p\) 子层已被排除。

于是对任意 \(k,w\ge1\)，任意 \(t\in\mathrm{Gal}(T_k/F)\)，有无穷多绝对次数一的素使同一代数分支在剩余域实现，\(F_P\bmod p^k\) 的 Frobenius 为 \(t\)，且可在当地使 \(v(U_Y)=w\)。证明是在 \(KT_k/K\) 应用 Chebotarev，去掉分母、判别式、导数等有限坏素，再依前段沿曲线提升。绝对次数大于一的素在 \(K\) 的素理想中密度为零。在 \(t\bmod p\ne0\) 时，还可同时要求另一侧的 \(\theta_Z\) 为非 \(p\) 次幂。事实上在代数点上 \(D=K(\sqrt[p]{\theta_Z})\) 是次数 \(p\) 的扩张，由表中倒数第二列可见。若它与 \(KT_k\) 无交，在合成域中指定非平凡的 \(D\) 分量；否则 \(D=KT_1\)，所选 \(t\) 已在 \(D\) 非平凡。[Chebotarev 密度定理](https://www.jmilne.org/math/CourseNotes/cft.html)

式 (9) 给出一个明确的反证目标。需要从同一整数点证明两个低次型的带重数 Artin 和在模 \(p^{eh-1}\) 一致。式 (7) 约束两个自然余因子的模 \(p\) 配对，而上面的域交说明即使 (5) 和全部三个线性根均可取，也不能逐素强迫所需的高层分裂。第一情形适用 (1)–(5)，(6)–(10) 的统一深度用到了 \(p\mid c\)。[整系数恒等式、局部赋值和表格的复算](verify_divided_norms_and_reciprocity.py)

## 6. 第一情形至少两对低次型在模 \(\pi^4\) 非平凡

设 \(p\ge7,\ p\nmid abc\)。对每个指定坐标 \(c\)，仍以 (1) 定义另外两个坐标给出的 \(U_Y,U_Z\)。此时它们在 \(\pi\) 的赋值均恰为一。置 \(r=U_Y/U_Z\)，记 \(\mathfrak U_c=(r)\)；将 \(r/\bar r\) 乘以唯一使其模 \(\pi^2\) 为一的 \(p\) 次单位根，所得生成元记为 \(g_c\)。对于
\[
 t_c=-ab/c^2\bmod p,\qquad f(t)=(2t+1)(6t^3+39t^2+17t+2)
\]
有
\[
       g_c\equiv1+\frac{f(t_c)}{3t_c^3}\pi^3\pmod{\pi^4}.               \tag{11}
\]
**至少两个不同的指定坐标有 \(f(t_c)\ne0\)。** 对这两个取法，\([\mathfrak U_c/\bar{\mathfrak U}_c]\) 在 \(\mathrm{Cl}_{\pi^n}(F)\) 的阶均为 \(p^{\max(0,\lceil(n-3)/e\rceil)}\)，特别在模 \(\pi^4\) 已非平凡。此处没有对 \(p\) 的正则性作假设。两类可以在同一个阶 \(p\) 的分次内，结论不涉及它们的线性独立性。

先计算 (11)。在 \(\mathcal O_F/(p)\) 中 \(X=-c,\ d^e=1\)，且
\[
 R(X,Y)=X/(X-\pi Y),\quad V=c-\pi Y,\quad \alpha=-c-\pi b .
\]
第一式由第 1 节中 \(F_0\) 的三个 \(p\) 次幂直接展开得出。由 (2) 的 \(U_Y=L/V+d^e/\alpha\)，通分后的分子是 \(c\pi b+\pi^2Y^2\)。故在同一环中，若 \(x=b/c,\ y=a/c=-1-x\)，有
\[
 U_Y=\frac{\pi b}{c^2}H_x(\pi),\qquad
 H_x(T)=\frac{1+((1+x)^2/x)T}{(1+xT)(1-(1+x)^2T^2)}.
\]
\(U_Z\) 是交换 \(a,b\) 并共轭后的 \(U_Y\) 乘以 \(\xi^{-1}\)。两个 \(H\) 的常数项都为一，给出两处赋值，也给出
\[
 \frac r{\bar r}\equiv
  \xi^4\frac{H_x(\pi)H_y(\pi)}{H_x(\bar\pi)H_y(\bar\pi)}
                                            \pmod{\pi^{e-1}}.             \tag{12}
\]
把整式除以一次 \(\pi\) 时精度从 \(e\) 变为 \(e-1\)；\(p\ge7\) 足以保留三次项。

在三次截断多项式环中作变量替换 \(T=1-\exp z\)。于是 \(z=-T-T^2/2-T^3/3\) 到三次，复共轭送 \(z\) 到 \(-z\)。此处的指数与对数均为形式截断，所有分母同 \(p\) 互素。\(\log(1+A(1-\exp z))\) 的三次系数为 \(j(A)=-A(1+A)(1+2A)/6\)。因此 \(\log H_x(1-\exp z)\) 的三次系数为
\[
 C(x)=j((1+x)^2/x)-j(x)+(1+x)^2 .
\]
在 (12) 取对数后，乘单位根恰可抵消一次项，偶次项由共轭抵消。置 \(t=x(x+1)=-ab/c^2\)，直接通分有 \(2(C(x)+C(-1-x))=-f(t)/(3t^3)\)。因 \(z^3\equiv-\pi^3\bmod\pi^4\)，得 (11)。一旦该系数非零，第 4 节对单位根和全局单位的论证直接给出上述各层的阶。

最后需排除两次同时消失。按对称性任选两个指定坐标为 \(c,b\)，其参数为 \(x(x+1)\) 与 \((x+1)/x^2\)。写
\[
 A(x)=f(x(x+1)),\qquad B(x)=x^8 f((x+1)/x^2).
\]
取两者的整数 Sylvester 结式，有
\[
       |\operatorname{Res}(A,B)|=2^{11}3^5 5^6 241^2 601^2 .             \tag{13}
\]
这项有限整数计算及以下各模素 gcd 可由附录程序复算。在 \(241\) 和 \(601\) 上，首一 gcd 分别为 \(x^2+90x+1\)、\(x^2-151x+1\)。后一式在 \(\mathbf F_{601}\) 无根；前一式在 \(\mathbf F_{241}\) 仅有 \(63,88\)。整数费马式还要求
\[
       \{x^p+(-1-x)^p+1\}/p\equiv0\bmod p .                              \tag{14}
\]
这里 \(x\) 取任一整数代表元：先将三坐标在模 \(p^2\) 同除以 \(c\)，再将两个单位换成其模 \(p\) 代表，\(p\) 次幂保持模 \(p^2\) 的值。在上述两根 (14) 左侧分别为 \(135,71\)，均非零。故对每个 \(p\ge7\) 都排除了这两个坐标同时消失，置换三坐标即得断言。

第一情形由此有了一个与第二情形深度不同的目标。若能从整点因子分解独立证明三对中的任意两对在模 \(\pi^4\) 平凡，即与 (11)–(14) 冲突。当前的式 (5) 给出了各自素支撑的分裂条件；第 5 节涉及的固定权一塔与此处权三分次也各有不同的 Galois 作用。[三次系数、结式和例外剩余类的复算](verify_divided_norms_and_reciprocity.py)

## 7. 读取同一权三分次的固定圆分单位

本节的分歧字符适用于 \(p\nmid B_{p-3}\)。项目先前已证明第一情形反例必须满足 \(p\mid B_{p-3}\)，因而本节的该项判据不扩大第一情形覆盖。第 6 节的射线类结论继续适用。对真正待排除的指数，若 \(p^s\) 为权三普通类群阶，则 \(s\ge2\)，有效字符阶为 \(p^{s+1}\)。其在实际素上的 Jacobi 和公式、与原根理想的关系及外部定理依赖已另行给出。[一般权三字符第 1–2 节](FERMAT_DIVIDED_NORM_JACOBI_CHARACTER_AND_BRANCHES.md)

取 \(p\ge7\)，定义与坐标无关的全局单位与域
\[
 \epsilon_p=\prod_{j=1}^{p-1}
       \left(\frac{1-\xi^j}{1-\xi}\right)^{j^2},\qquad
 D_p=F(\sqrt[p]{\epsilon_p}).
\]
若 \(B_{p-3}\not\equiv0\bmod p\)，则 \(D_p/F\) 的字符恰有导子 \(\pi^4\)，并在 (11) 的分次上为同构（将字符值识别为 \(\mu_p\)）。因此第一情形至少两个坐标方向各有一颗 \(\mathfrak q\nmid p\)，其 \(v_{\mathfrak q}(U_Y)-v_{\mathfrak q}(U_Z)\) 非 \(p\) 倍，且 \(\epsilon_p\) 在这颗素的剩余域中不是 \(p\) 次幂。同一底素可能出现在不止一个方向。

具体计算在 \(\pi^{p-2}\) 截断。取上节的形式变量 \(z\)，延长至所需次数。以 \(t/(\exp t-1)=\sum B_n t^n/n!\) 定义 Bernoulli 数。由于
\[
 \log\!\left(\frac{\exp z-1}{z}\right)
      =\frac z2+\sum_{n\ge2,\ n\ {\rm even}}\frac{B_n z^n}{n\,n!},
\]
每个次数 \(1\le n\le p-3\) 在 \(\log(\epsilon_p^e)\) 的系数来自 \(e\sum_j j^2(j^n-1)\) 乘以相应的展开系数。这里 \((1-\xi^j)/(1-\xi)\) 已先除以常数 \(j\)，所删常数的 \(e\) 次幂都模 \(p\) 为一。所有使用的分母在 \(p\) 处为单位，可直接由截断指数及对数级数看出。有限域幂和只在 \(n=p-3\) 非零，系数乘数为 \(e^2\equiv1\bmod p\)。于是
\[
 \epsilon_p^e\equiv1+
     \frac{B_{p-3}}{(p-3)(p-3)!}\,\pi^{p-3}\pmod{\pi^{p-2}}.            \tag{15}
\]
当所示系数非零，此单位开 \(p\) 次根必在 \(\pi\) 分歧。否则在不分歧局部扩张中可写 \(\epsilon_p^e=(1+\pi v)^p\)，右边减一的赋值至少为 \(p\)，矛盾。在 \(p\) 外开全局单位的 \(p\) 次根均无分歧。

模 \(p\) 次幂，\(\epsilon_p\) 等于 \(\prod_j(1-\xi^j)^{j^2}\)，因为 \(p\mid\sum_j j^2\)。\(\xi\mapsto\xi^k\) 作用于其 Kummer 类为 \(k^{-2}\) 次幂，因此对应的 Artin 字符为权三（还须计入对 \(\mu_p\) 的权一作用）。在 \(F_\pi\) 中 \(1+\pi^{p+1}\mathcal O\) 可取 \(p\) 次根，由对数除以 \(p\) 可见。对 \(1\le n\le p\)，局部单位第 \(n\) 个分次上 Galois 作用为权 \(n\bmod e\)。唯一可能被权三字符读出的分次为 \(n=3\)，且已证惯性作用非平凡。因此字符在第 3 个分次非零、在第 4 个主单位群上为零，导子结论成立。将此字符用于 (11)，再用整体互反并注意复共轭使值取逆，即得前述带重数的素因子结论。

在 \(p=37\)，模 \(\pi^{36}\) 直接乘出 \(\epsilon_{37}^{36}=1+26\pi^{34}+35\pi^{35}\)。第 5 节两行实际分支处 \(\epsilon_{37}^{(q-1)/37}\) 分别为 \(1089\bmod6883,\ 3307\bmod5107\)，均非一。故两行所构成的数域 \(K\) 也都与 \(D_{37}\) 线性无交。对第一行这直接检验 (11) 所用的**同一个**固定字符：任意指定其单素值及 \(U_Y\) 的任意正重数，均可沿同一 Barlow 分支实现，证明与第 5 节的 Chebotarev 及简单根提升相同。对整点要控制的仍是两组理想的带重数总和。若 \(B_{p-3}=0\bmod p\)，第 6 节在完整射线类群中的结论仍成立。
