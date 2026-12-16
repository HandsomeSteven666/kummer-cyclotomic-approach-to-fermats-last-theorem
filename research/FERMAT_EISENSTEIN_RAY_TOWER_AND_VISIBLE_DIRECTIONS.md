# 费马点在艾森斯坦射线类域塔中强迫出现的不同素因子

在 \(\ell\equiv1\bmod p^2\) 的原素上，第二层读值现可由一个 \(p^2\) 次剩余符号和三个显式多项式值求出。相应非阿贝尔扩张的最高一位与本稿的阿贝尔塔独立。证明和一个两者给出不同结果的整素实例见续稿。[二阶读值与实际素](FERMAT_SECOND_CYCLOTOMIC_LAYER_AT_SYMMETRIC_PRIMES.md)

取素数 \(p\ge5\)，设非零整数 \(a,b,c\) 两两互素，且 \(a^p+b^p+c^p=0\)。记 \(V=a^{2p}+a^pb^p+b^{2p}\)，\(\delta^2+\delta+1=0,\ \zeta=\zeta_p,\ F=\mathbb Q(\delta),\ E=F(\zeta)\)。前稿证明了每颗 \(\ell\mid V,\ \ell\ne p\) 的所有上素在同一个 \(p\) 次域中分裂。本稿算出这些上素在更高层的非零 Artin 值，并从三个主理想中分出至少两颗不同的有理素。下文的“第 \(j\) 层”指在 \(E\) 上次数为 \(p^j\) 的子域。[第一层及普通类群阶数的证明](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

## 1. 唯一的塔和主理想的归一化

令 \(\tau\) 为固定 \(\zeta\) 的非平凡自同构，\(\sigma_t\) 固定 \(F\) 且使 \(\zeta\mapsto\zeta^t\)。用 \(\varepsilon\) 表示 \(F/\mathbb Q\) 的二次字符，\(\omega\) 表示模 \(p\) 的 Teichmüller 字符。置
\[
 \chi=\varepsilon\omega^2,\qquad \eta=\varepsilon\omega^{-1},\qquad
 \nu=v_p\!\left(\sum_{j=1}^{\lfloor p/3\rfloor}\omega(j)^{-2}\right).
\]
最大阿贝尔、仅容许在 \(p\) 上方分歧的 pro-\(p\) 扩张群 \(X\) 满足
\[
         X^\chi\simeq\mathbb Z_p,\qquad I_p^\chi=p^\nu X^\chi.                 \tag{1}
\]
这里 \(I_p\) 由所有 \(p\) 上素的惯性群生成。确实，\(X^\chi/p\) 的 Kummer 对偶是 \(\eta\) 权上、在 \(p\) 外赋值都被 \(p\) 整除的根式。前稿第 3 节由 Keune 单射得 \(A_E^\eta=0\)。\(p\) 上各素被 \(\operatorname{Gal}(E/F)\) 固定，所以新加入的素赋值没有 \(\eta\) 权。由 \(S\)-单位与 \(S\)-类群正合列，该根式空间就是一维的全局单位线。它由 \(C_p(s)=\prod_{i=1}^{p-1}(1-s\zeta^i)^i\) 张成，\(s=-\delta\)。另一方面，由射线类群正合列，\(X^\chi\) 的惯性为半局部单位的 \(\chi\) 分量模全局单位闭包。这个奇字符不等于 \(\omega\)，全局单位没有该分量，半局部单位该分量的秩是一。普通类群分量的阶为 \(p^\nu\)。故 \(X^\chi\) 是有限生成、秩一且模 \(p\) 一维的 \(\mathbb Z_p\)-模，得到 (1)。第一层为 \(E(\sqrt[p]{C_p(s)})\)。前 \(\nu\) 层处处不分歧。

记 \(\mathcal O_{E,p}=\mathcal O_E\otimes\mathbb Z_p\)，\(D=\delta-\delta^2\)，并置
\[
 e_2=\frac{1}{p-1}\sum_t\omega(t)^{-2}\sigma_t,\qquad G=e_2\zeta,\qquad
 \mathcal L(v)=\frac{(1-\tau)e_2\log_p(v)}{DG}\quad(v\in\mathcal O_{E,p}^{\times}).
\]
此式在 \(\mathcal O_{F,p}\) 分裂时按两个因子计算，所得商仍在对角的 \(\mathbb Z_p\)。确切地，\(e_2\zeta^t=\omega(t)^2G\)，所以 \(e_2\mathcal O_{E,p}=G\mathcal O_{F,p}\)。写 \(y=\zeta-1\)，二项展开给 \(G\equiv y^2/2\bmod y^3\)。单位群的该权已落在 \(1+y^2\mathcal O_{E,p}\)，因为剩余域单位的阶素于 \(p\)，而 \(y/y^2\) 只有 \(\omega\) 权。对数在这个深度与指数互逆。再投向 \(\tau=-1\) 后得到的格是 \(DG\mathbb Z_p\)，其中 2 和 \(D\) 都是单位。故 \(\mathcal L\) 是本原的整数值坐标，例如 \(\mathcal L(\exp(DG))=2\)。由 (1) 可选取理想的 Artin 同态 \(\Lambda:I_{E,p'}\to X^\chi=\mathbb Z_p\) 的基，使
\[
                    \Lambda((v))=p^\nu\mathcal L(v)                            \tag{2}
\]
对每个在 \(p\) 处为单位的 \(v\in E^\times\) 成立。这一基同时吸收了局部互反律的符号和一个 \(\mathbb Z_p^\times\) 因子。

## 2. 每颗素因子在三条边上的读数

记 \((A_i,B_i)=(a,b),(b,c),(c,a)\)，\(\beta_i=A_i-\delta\zeta B_i\)，\(Y_i=\Lambda((\beta_i))\)。两种情形都有 \(p\nmid V\)。第二情形取 \(p\mid c\)，直接由 \(b\equiv-a\bmod p\) 得出。第一情形用已核查的小阶排除引理，故 \(Q=a^2+ab+b^2\not\equiv0\bmod p\)。同时 \(\gcd(V,abc)=1\)。[第一情形的小阶排除及其适用范围](FIRST_CASE_CYCLIC_CUBIC_UNITS.md#1-六次单位根例外的范围)

若 \(\ell\mid V,\ \ell\ne3\)，在 \(\mathbb F_\ell\) 中三条有向比值 \(A_i^p/B_i^p\) 都等于同一个三次本原根。取唯一的三次根 \(\rho\) 使 \(\rho^p=A_1^p/B_1^p\)。如果至少一个 \(A_i/B_i\ne\rho\)，则 \(\ell\equiv1\bmod 3p\)，可选唯一的 \(p\) 次本原根 \(z\) 使
\[
         A_i/B_i=\rho z^{t_i},\qquad t_1+t_2+t_3=0,
         \qquad\text{首个非零的 }t_i=1.
\]
\(t\) 表示这个归一化射影方向，\(\mathfrak Q_\ell\) 表示 \(\delta\mapsto\rho,\ \zeta\mapsto z\) 的上素。第 \(i\) 行当且仅当 \(t_i\ne0\) 有一颗上素整除 \(\beta_i\)，它是 \(\sigma_{t_i^{-1}}\mathfrak Q_\ell\)，赋值恰为 \(e_\ell=v_\ell(V)\)。这是因为 \(\prod_{j=0}^{p-1}(A_i-\delta\zeta^j B_i)=A_i^p-\delta^p B_i^p\)，右端到 \(\mathbb Q\) 的范数是 \(V\)，在所定三次根取向处只有一个因子消失。三上方的 \(\delta\) 约化为一，\(\zeta\) 的约化仍具有阶 \(p\)，故三不给 \(\beta_i\) 素因子。全零相位同样不给素因子。

定义 \(w_i(t)=\omega(t_i)^{-2}\)（\(t_i\ne0\)）及 \(w_i(t)=0\)（\(t_i=0\)）。置 \(W_t=\sum_{\ell\text{ 属于 }t}e_\ell\Lambda(\mathfrak Q_\ell)\)。由 \(\chi(\sigma_u)=\omega(u)^2\)，得
\[
          Y=\sum_t W_t w(t),\qquad
          \Lambda(\mathfrak Q_\ell)\in p\mathbb Z_p .                            \tag{3}
\]
第二个断言是第一层的逐素分裂定理，适用于第一、第二情形。因此若 \(v_p(W_t)\le m\)，这个方向确有某颗有理素 \(\ell\)，满足
\[
   1\le v_p(\Lambda(\mathfrak Q_\ell)),\qquad
   v_p(e_\ell)+v_p(\Lambda(\mathfrak Q_\ell))\le m .                             \tag{4}
\]
它在第 \(m+1\) 层未完全分裂。不同方向给出不同的有理素。以下约定 \(v_p(0)=+\infty\)。

## 3. 第一情形至少有两个方向在第 \(\nu+1\) 层被检测到

当 \(p\nmid AB(A^2+AB+B^2)\) 时直接有
\[
   \mathcal L(A-\delta\zeta B)\equiv
                -\frac{AB(A^2-B^2)}{(A^2+AB+B^2)^2}\pmod p.                    \tag{5}
\]
为计算首位，先除常数 \(A-\delta B\)。模 \(y^3\) 在 \(1+(y)\) 上用截断对数 \(z-z^2/2\) 转为加法，再取 \(e_2\)。这个截断对数在商群上可加。投影后的单位位于 \(1+(y^2)\)，其真正的 \(p\) 进对数与截断式在模 \(y^3\) 相同，故不涉及未投影对数的高次分母。由 \(e_2(y)=G,\ e_2(y^2)=(\omega(2)^2-2)G\)，首位是 \(u(1-u)\)，其中 \(u=-\delta B/(A-\delta B)\)。取其与共轭的差除以 \(D\) 即得 (5)。

第一情形中 \(a+b+c\equiv0\bmod p\)，三行的二次分母相同。于是
\[
       p^{-\nu}Y\equiv\frac{abc}{Q^2}(a-b,\ b-c,\ c-a)\pmod p .                 \tag{6}
\]
右边非零且三坐标和为零。若右边省去公因子后前两个坐标为 \(x,y'\)，则 \(x^2+xy'+y'^2=3Q\ne0\bmod p\)。

对无零坐标的方向，在 \(\mathbb F_p\) 中有
\[
 (w_1w_2+w_2w_3+w_3w_1)^2
          =4w_1w_2w_3(w_1+w_2+w_3).
\]
把 \(w_i=t_i^{-2}\) 代入清分母，即为 \(t_1+t_2+t_3=0\) 的恒等式。故 \(w_1+w_2+w_3=0\) 强迫二阶初等对称式也为零。对有一个零的方向，\(w\) 是 \((0,1,1)\) 的排列。由此 (6) 的非零向量不可能是任何一个 \(w(t)\) 模 \(p\) 的倍数。若仅一个 \(W_t\) 的赋值不超过 \(\nu\)，其赋值由 (6) 必恰为 \(\nu\)，随即与上述结论冲突。结合 (3) 得 \(\nu\ge1\)，且**至少两个不同方向各有一颗满足 (4)、\(m=\nu\) 的素**。特别在 \(\nu=1\) 时，两颗素的真实重数都素于 \(p\)，且都在第二层未完全分裂。

若某些 \(W_t\) 的最小赋值小于 \(\nu\)，则在这个最小赋值上至少有三个方向。事实上 \(t\mapsto[w(t)]\) 模 \(p\) 是单射。零坐标由像可识别。在无零坐标时，把首坐标归一后，两个原像只能逐坐标相差符号。各自三项和为零，若只翻转一个或两个符号，就会迫使某个坐标为零。故两个不同的向量不能在最低位相消。

## 4. 第二情形的精确深度和两个非中央方向

取 \(p\mid c,\ h=v_p(c)\)，则 \(v_p(a+b)=ph-1\) 由提升指数公式得到。下面的计算对 \(h\ge1\) 已成立，项目中还已证明 \(h\ge3\)。写 \(u=c/a,\ v=c/b,\ d=(a+b)/a\)，所以 \(v=-u+O(p^{h+ph-1})\)。令
\[
 H(X)=\sum_{\substack{m\ge1\\p\nmid m}}
        \frac{\delta^m-\delta^{-m}}{D}\,\omega(m)^2\,\frac{X^m}{m}.
\]
在 \(p\mathbb Z_p\) 上该级数收敛且系数整。由 \(e_2\zeta^{\pm m}=\omega(m)^2G\) 及 \(e_2(1)=0\)，分别展开两侧的 \(1-\delta\zeta v,\ 1-\delta^{-1}\zeta^{-1}u\)，得
\[
 \mathcal L(\beta_2)=-H(v),\quad \mathcal L(\beta_3)=H(u),\quad
 \frac{\mathcal L(\beta_2)-\mathcal L(\beta_3)}{u^2}
                   \equiv\omega(2)^2\equiv4\bmod p.                            \tag{7}
\]
其中提取出的根单位和有理常数的投影为零。二次系数使用 \((\delta^2-\delta^{-2})/D=-1\)。特别地两侧各有精确赋值 \(h\)，它们的差有精确赋值 \(2h\)。

中央行写为 \(a(1+\delta\zeta)(1-dR)\)，其中 \(R=\delta\zeta/(1+\delta\zeta)\)。\(1+\delta\zeta\) 是全局单位，奇权 \(\chi\) 杀掉它的对数。设有理函数 \(f(x)\) 的分子、分母均在 \(\mathcal O_{F,p}[x]\)，且其分母在 \(x=1\) 处是单位。则 \((e_2 f(\zeta))/G\bmod p\) 是 \(((x\,d/dx)^2f)(1)\bmod p\)。这个结论由模 \(y^3\) 展开的前两阶投影直接得到。取 \(f(x)=\delta x/(1+\delta x)\)，二次导数为 \(\delta(1-\delta)/(1+\delta)^3\)，与共轭之差除以 \(D\) 等于 \(-2\)。再展开 \(\log(1-dR)\)，因 \(v_p(d)=ph-1\) 且 \(e_2\mathcal O_{E,p}=G\mathcal O_{F,p}\)，二次及以后各项除以 \(d\) 均在 \(p\mathbb Z_p\)。因此
\[
             \mathcal L(\beta_1)/d\equiv2\bmod p,\qquad
             v_p(Y_1)=\nu+ph-1.                                                 \tag{8}
\]
[第二情形的整数深度及侧边的局部开根](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

称 \(t_1=0\) 为中央方向。它有 \(w_2=w_3\)，故 (7) 迫使至少一个非中央方向满足 \(v_p(W_t)\le\nu+2h\)。所有非中央方向都已归一为 \(t_1=1\)，所以 \(Y_1=\sum_{t_1\ne0}W_t\)。由 (8) 它的赋值严格超过 \(\nu+2h\)，故在这个界内至少有**两个**非中央方向。它们各给出 (4) 中 \(m=\nu+2h\) 的一颗素，且两颗都不整除 \(a^2+ab+b^2\)，因非中央即 \(a/b\ne\rho\bmod\ell\)。

还有一个只涉及 \(p\) 的三方向判据。若赋值不超过 \(\nu+2h\) 的方向总共只有两个，它们一定都是非中央。写成 \((1,t,-1-t)\) 与 \((1,t',-1-t')\)。令 \(J(x)=\omega(x)^{-2}\) 对 \(x\ne0\) 成立，\(J(0)=0\)，\(D_t=J(t)-J(1+t)\)。由 (8)，两个 \(W\) 在模 \(p^{\nu+2h+1}\) 下相反，共同赋值为 \(b\)，且由 \(Y_2\) 的精确赋值知 \(b\le\nu+h\)。因此 (7) 给
\[
                v_p(D_t-D_{t'})=\nu+2h-b\ \ge h .                              \tag{9}
\]
特别地这两个差值在 \(\mathbb Z_p\) 中不相等。令 \(g=(p-1)/2\)，\(J\) 的非零值是 \(\mu_g\) 中的根，可在 \(\mathbb Q(\mu_g)\) 上取范数。由 (9) 非零整数 \(|N(D_t-D_{t'})|\) 被 \(p^h\) 整除，各复嵌入处的绝对值均不超过四。若 \(p^h>4^{\varphi(g)}\)，就至少有三个方向在第 \(\nu+2h+1\) 层以内被检测到。

对 \(5\le p\le10000\) 的全部 1227 个素数，直接生成 \(\omega(t)^{-2}\bmod p^3\) 时，每个 \(p\) 的 \(p\) 个差 \(D_t\) 已两两不同。其中 138 个指数在仅取模 \(p^2\) 时出现重值。因 \(h\ge3\)，此范围内假想第二情形有至少三个不同方向各含一颗满足 (4)、\(m=\nu+2h\) 的素。其中至少两颗避开中央方向。该有限计算用模 \(p^3\) 的原根提升遍历整个群。[整数复核](verify_cyclotomic_ray_directions.py)

## 5. 哪些方向的整行能在无限塔中为零

不分解 \(V\) 即可写出带完整重数的方向理想
\[
 \mathfrak J_t=(a-\delta\zeta^{t_1}b,\ b-\delta\zeta^{t_2}c,\
                      c-\delta\zeta^{t_3}a)\subseteq\mathcal O_E .
\]
这里取三个主理想之和。由第 2 节的唯一标记，每个参与的素理想在三个生成元上的赋值都等于 \(e_\ell\)，包括相应 \(t_i=0\) 的行。反之能同时整除三行的素必给这个方向。因此 \(\mathfrak J_t=\prod_{\ell\text{ 属于 }t}\mathfrak Q_\ell^{e_\ell}\)，\(W_t=\Lambda(\mathfrak J_t)\)。

**无限层定理。** 固定一个 \(\overline{\mathbb Q}\hookrightarrow\overline{\mathbb Q}_p\) 的嵌入。用 (2) 的归一化，所有非空方向的 \(W_t\) 在 \(\overline{\mathbb Q}\) 上线性无关。更细地，从不同的、在 \(E/\mathbb Q\) 完全分裂的有理素中各取一个上素 \(\mathfrak Q_\ell\)，其 \(\Lambda(\mathfrak Q_\ell)\) 在该系数域上线性无关。这个较细断言与费马点存在无关。

取 \(n=|\mathrm{Cl}(E)|\) 及 \(\mathfrak Q_\ell^n=(\pi_\ell)\)。对任何有限组这些素，\(\sigma\pi_\ell,\ \sigma\in\operatorname{Gal}(E/\mathbb Q)\) 的主理想具有两两不交的支撑。故它们的 \(p\) 进对数在 \(\mathbb Q\) 上线性无关，否则关系清分母后，某个整数幂积的当地对数为零。它在 \(p\) 处是单位，故该积是单位根，全局逐素取赋值就迫使所有指数为零。Brumer 的 \(p\) 进对数定理将这种无关性提升至 \(\overline{\mathbb Q}\)。可先将所有数取同一正整数次幂，进入对数收敛邻域。由 (2)，\(n\Lambda(\mathfrak Q_\ell)\) 是该组对数按非零代数系数加权的和，这些系数包括 \(p^\nu/(DG)\) 和字符值。不同 \(\ell\) 用到不交的组，遂得结论。各非空 \(W_t\) 又用到不同的 \(\ell\)，其系数 \(e_\ell>0\)。因此这里的非零性逐颗、逐方向成立。取 \(\overline{\mathbb Q}\) 为系数域很重要，整座塔的 Galois 群本身的 \(\mathbb Z_p\)-秩仍为一。[Brumer 的原定理](https://doi.org/10.1112/S0025579300003703)

这还给出普通素在无限塔中完全分裂的充要条件。设 \(\ell\nmid3p\)，\(D_\ell\) 为 \(E/\mathbb Q\) 的分解群。则
\[
           \Lambda(\mathfrak q)=0
       \quad\Longleftrightarrow\quad
           \chi(\operatorname{Frob}_\ell)\ne1
       \quad\Longleftrightarrow\quad
           \ell^2\not\equiv\varepsilon(\ell)\pmod p .                            \tag{10}
\]
若字符在 \(D_\ell\) 非平凡，因它固定 \(\mathfrak q\)，等变性即迫使其像为零。否则到分解域 \(E^{D_\ell}\) 取 \(\mathfrak q\) 下方一次素的主化幂。它在 \(E/E^{D_\ell}\) 惰性且不分歧，升上来刚好是 \(\mathfrak q\) 的同次幂。不同共轭仍有不交支撑，字符投影中同一陪集的系数之和现在是 \(|D_\ell|\) 乘非零数。上段的对数论证给出反向。尤其，三次非零相位中的每颗素都将在某一有限层停止完全分裂。

**三个主理想的秩。** 特征零中 \(p+1\) 个射影点 \([w(t)]\) 的任意三个线性无关。为证，取这些单位根的任意复嵌入。三条轴的像是 \((0,1,1)\) 的排列，本身行列式为 \(\pm2\)。其余点有形状 \((1,x,y)\)，\(x=J(t),\,y=J(1+t)\) 均在单位圆上，\(t\ne0,-1\)。不同 \(t\) 给不同点，由第 3 节的模 \(p\) 单射可知。

考虑直线 \(A+Bx+Cy=0\)。若 \(ABC\ne0\)，圆 \(|x|=1\) 与 \(|A+Bx|=|C|\) 不同心，故它至多含两个非轴点。若恰有一个系数为零，两个未消失坐标的比值固定，约化成 \((t_i/t_j)^2\) 固定，这是一个非退化分式线性函数的平方，至多给两个非轴点。两个系数为零时完全没有非轴点。还须检查含轴的直线。由坐标置换，只需考察过 \((0,1,1)\) 的线。除 \(w_1=0\) 外，其非轴点满足 \(x-y=d\) 固定。

事实上 \(t\mapsto D_t=J(t)-J(1+t)\) 在 \(\mathbb Z_p\) 中对全部 \(t\in\mathbb F_p\) 单射。对非轴点，\(d=0\) 仅容许 \(t=-1/2\)。若两个有向单位圆弦之差为同一非零复数，即 \(x-y=x'-y'\ne0\)，则 \((x',y')=(x,y)\) 或 \((-y,-x)\)，因为单位圆与它的非零平移至多交两点，而负号交换两端给另一组。前种情况由射影单射处理。在后种情况，模 \(p\) 必有 \(j^2=-1\) 及符号 \(e,f=\pm1\) 使 \(1+t'=ejt,\ t'=fj(1+t)\)。若 \(e=f\)，相减得 \(1=-fj\)，不可能。若 \(e=-f\)，则 \(2t+1=-ej\)，再代回给 \(t'=t\)。故固定弦差至多一个非轴点。

另外两条轴对应 \(D_0=-1,\ D_{-1}=1\)，且无非轴点能取这两个值。只需证 \(y=x+1\) 不可能，另一号由 \(t\mapsto-1-t\) 互换。在复单位圆上这迫使 \(x\) 为三次本原根。约化得 \(t^6=1,\ t^2\ne1\)。若 \(t\) 为三次根，\((x,y)\bmod p=(t,t^2)\)，但 \(1+t=-t^2\)。若 \(t\) 为六次根，\(x=-t,\ 1-t=t^{-1}\)，等式将给 \((1+t)^2=t\)，实际却是 \(3t\)。两种矛盾皆因 \(p\ne2,3\)。所以任何过轴的线亦至多含两个方向，证明三点断言。

由 (3) 和非空 \(W_t\) 的代数系数线性无关性，得到精确公式
\[
 \dim_{\overline{\mathbb Q}}\langle Y_1,Y_2,Y_3\rangle
        =\min(3,\ \#\{t:\mathfrak J_t\ne\mathcal O_E\}).                        \tag{11}
\]
已有的初等短关系估计对 \(p\ge37\) 已给至少三个方向。例如记 \(r\) 为 \(1+3r(r+1)>p\) 的最小非负整数，\(H=\max(|a|,|b|,|c|)\ge2\)，则非空方向数大于二，只须 \((2p-2)-\log_2(6p)>8r+4\)。在 \(p=37\) 成立；对 \(p\ge37\) 可用 \(r\le\sqrt{p/3}+1,\ \log_2(6p)\le p/4\)，代入后差严格为正且递增。旧稿以 \(a/c,b/c\) 标记的两个相位到本稿的三个循环比值相位给二维平面的可逆线性换标，因其核要求三比值相同相位且三倍为零。因此 (11) 对 \(p\ge37\) 给秩三。旧稿也已给无界增长的非空方向数，第二情形在 \(p\ge257\) 时所有 \(p+1\) 个方向均非空。这里证明每个非空方向的射线类读数都在某层非零。第 3、4 节还对其中若干方向给出了不依赖坐标高度的具体层数。[初等方向数界和逐方向高度](FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md#2-两种情形均成立的短关系界)

对前稿多权定理中满足 \(A_E^{\eta_n}=0\) 且显式单位非零的偶权 \(2\le n\le p-3\)，同一论证还给出 \(X^{\varepsilon\omega^n}=\mathbb Z_p\)，其普通商有阶 \(p^{v_p(T_n)}\)。归一化只需在 (2) 中用 \(e_n,\ G_n=e_n\zeta,\ v_p(T_n)\) 代替 \(e_2,G,\nu\)。的确 \(e_n\mathcal O_{E,p}=G_n\mathcal O_{F,p}\)，其首层为 \(n\)，因为模 \(y^{n+1}\) 的二项展开给 \(G_n\equiv y^n/n!\)。这使对数在该分量上仍给格的同构。对不同完全分裂有理素各选一个标记，再对每个标记同时读出这些不同权的 Artin 值，所得**所有素与权的组合**在 \(\overline{\mathbb Q}\) 上线性无关。在同一颗素的主化元的全部共轭对数上，各权的系数向量是不同字符的非零标量倍，故由字符正交性线性无关。不同有理素继续由不交支撑分出。特别在前稿式 (10) 的第一情形范围内，\(V\) 的每颗非零相位素在预定的全部这些塔中均在第一层分裂、并均在某个有限层停止完全分裂。[多权第一层的精确假设及分裂定理](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md#5-同一个整数的素在任意多个独立类域中分裂)

上述非零值出现在射线类群。普通类群是 (1) 的商 \(X^\chi/p^\nu\)，第一层则是 \(X^\chi/p\)。要把这些数导向矛盾，需要对同一颗素在同一层另证一个不相容的分裂界，或由费马方程推出与 (11) 冲突的代数系数线性关系。
