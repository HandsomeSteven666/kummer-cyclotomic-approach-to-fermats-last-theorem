# 三条费马边的同一个 Steinberg 符号及其二阶圆分根式

设 \(p\ge5\) 为素数，\(a,b,c\) 是两两互素的非零整数，\(a^p+b^p+c^p=0\)。令 \((A_i,B_i,C_i)\) 依次是 \((a,b,c)\) 的三个循环排列，\(u_i=-A_i/B_i,\ v_i=-C_i/B_i,\ x_i=u_i^p\)。于是 \(1-x_i=v_i^p,\ v_i=u_{i+1}^{-1}\)。置 \(N=p^2,\ \xi=\zeta_N,\ \zeta=\xi^p,\ K=\mathbb Q(\zeta),\ K_N=\mathbb Q(\xi)\)。本稿把 \([x_i]\) 的模 \(N\) 调节子写成三个可由原坐标素因子唯一确定的幂类之积。[由此得到的对称整数素因子排除定理](FERMAT_SECOND_CYCLOTOMIC_LAYER_AT_SYMMETRIC_PRIMES.md)

## 1. 三个符号的整数重数

用加法写 Milnor \(K_2(\mathbb Q)\)，并用乘法写其驯符号。在模 \(N\) 的 Bloch 群中有
\[
   [x_1]=[x_2]=[x_3],\qquad p[x_i]=0.                                      \tag{1}
\]
取 Calegari–Garoufalidis–Zagier 的外积约定 \(d[x]=x\wedge(1-x)\)。其定理 1.7 给出 \(0\to B(\mathbb Q)/p^k\to B(\mathbb Q;\mathbb Z/p^k)\xrightarrow{\partial_k}K_2(\mathbb Q)[p^k]\to0\)。左项为零，因为 \(B(\mathbb Q)\) 秩零且其挠的素因子至多为 2、3。映射 \(\partial_k\) 先将符号的整数外积边界除以 \(p^k\)，再投到 \(K_2\)。这里 \(\partial_2[x_i]=\{u_i,v_i\}\)，由 \(d[x_i]=p^2(u_i\wedge v_i)\) 得到。Tate 的计算把 \(K_2(\mathbb Q)\) 的奇数部分由各 \(\mathbb F_\ell^\times\) 的驯符号完全区分。取约定 \(\partial_\ell\{r,s\}=(-1)^{v_\ell(r)v_\ell(s)}r^{v_\ell(s)}/s^{v_\ell(r)}\bmod\ell\)。对任意一行 \((A,B,C)\)，直接代入给
\[
 \partial_\ell\{-A/B,-C/B\}=
 \begin{cases}
 (-B/C)^{v_\ell(A)} & \ell\mid A,\\
 (-C/A)^{v_\ell(B)} & \ell\mid B,\\
 (-A/B)^{v_\ell(C)} & \ell\mid C,\\
 1 & \ell\nmid ABC .
 \end{cases}                                                               \tag{2}
\]
这些值在三行循环中相同，且阶都整除 \(p\)。在 \(\ell=p\) 时值必为一。三份符号本已被 \(N\) 杀掉，故 (2) 直接证明 (1)。称 (2) 非一的素为有效素。在 \(\ell\mid C_i\) 处，这等价于 \(u_i\bmod\ell\) 的阶为 \(p\) 且 \(p\nmid v_\ell(C_i)\)。该判据同时计入了原坐标的真实重数。[Calegari–Garoufalidis–Zagier，定理 1.7、§3、§6 式 (37)–(39)](https://www.math.uchicago.edu/~fcale/papers/CGZ.pdf#page=32) · [Milnor，《Introduction to Algebraic K-Theory》，§11](https://www.jstor.org/stable/j.ctt1b9x0xv)

## 2. 类的最大提升层与单符号的最大提升层

若有有效素，(1) 的共同类能从 \(B(\mathbb Q;\mathbb Z/p^k)\) 约化得到的最大 \(k\ge2\) 为
\[
                       1+\min_{\ell\ \mathrm{有效}}v_p(\ell-1).                \tag{3}
\]
若没有有效素，共同类为零，可提升到任意层。事实上，从 \(p^k\) 约化到 \(p^2\) 时整数外积边界相同，除数从 \(p^k\) 变为 \(p^2\)，故右端 \(K_2\) 上的映射是乘以 \(p^{k-2}\)。在阶 \(p^{v_p(\ell-1)}\) 的循环群里，一个非零 \(p\) 阶元素属于此映射的像恰在 \(k-1\le v_p(\ell-1)\) 时成立。驯符号的直和分解允许逐素提升，再用第 1 节的同构升回 Bloch 群。

两种费马情形都有 \(k\ge3\) 的类提升。第一情形中，\(A_i+C_i,B_i+C_i\) 是有符号整数 \(p\) 次幂，由各线性因子与非线性因子互素得到。于是 \(\ell\mid C_i\) 时 \(u_i\) 是模 \(\ell\) 的 \(p\) 次幂，它若有阶 \(p\)，即有 \(p^2\mid\ell-1\)。第二情形按 \(p\mid c\) 排列，对 \(\ell\mid c\) 同证。其余有效素整除 \(ab\)，既有阶 \(p\) 的剩余根，又满足 Furtwängler 的 \(\ell^{p-1}=1\bmod p^2\)，故亦为 \(1\bmod p^2\)。[第二情形的整数证明，§1 式 (1)、(3)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

对同一字面代表 \([x_i]\)，存在更严的条件。令 \(e_d=\gcd_{\ell\mid d}v_\ell(d)\)。三个坐标的绝对值均大于一，因为两个不同正整数 \(p\) 次幂之差大于一。去掉二挠后，\(\mathbb Q^\times\) 是以有理素为基的自由格。\(u_i\wedge v_i\) 的坐标由三个不交素支撑间的赋值两两相乘给出。其系数的最大公因数为 \(g=\gcd(e_a e_b,e_b e_c,e_c e_a)\)。所以字面单符号能在模 \(p^k\) 的定义域出现，恰当 \(p^{k-2}\mid g\)。特别，模 \(p^3\) 仍能使用原符号当且仅当至少两个原坐标是有符号整数 \(p\) 次幂。式 (3) 的类提升允许改用若干符号之和。

当共同类非零时，允许任意重排三坐标并对六个符号作整数线性组合，仍得相同上界。把组合按偶排列系数和减去奇排列系数和记为 \(m\)。交换两坐标将 \(u_i\wedge v_i\) 变号，三循环保持它，至多相差可忽略的二挠。因此该组合的外积边界为 \(mN(u_i\wedge v_i)\)。若它在模 \(N\) 表示原来的非零 \(p\) 阶类，须有 \(m=1\bmod p\)。于是其外积的 \(p\) 整除深度与单符号相同。添加五项关系也不改变边界。尤其在 §5 的 \(h=3\) 分支，任何模 \(p^3\) 的提升代表都必须引入六种重排以外的有理参数。

## 3. 三个由原边取根得到的幂类

以 \(b_j\in[0,N-1]\) 表示 \(j^p\bmod N\)，下标 \(j\) 取模 \(p\)。这是模 \(p^2\) 的 Teichmüller 提升，\(b_0=0\)。对本原 \(n\) 次根 \(\alpha\) 定义
\[
 C(x)=\prod_{j=1}^{p-1}(1-x\zeta^j)^{b_j},\qquad
 D_\alpha(x)=\prod_{j=1}^{n-1}(1-x\alpha^j)^j .
\]
有 \(C(u_i)=T_i^p,\ T_i\in K^\times\)，且可唯一选定 \([T_i]\in K^\times/K^{\times p}\) 为 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 的 \(\omega^{-1}\) 权。首先 \(C(u_i)\equiv D_\zeta(u_i)\bmod K^{\times p}\)。旧稿用奇权单位及 Herbrand 对 \(B_2=1/6\) 的定理，证明右端为 \(p\) 次幂，包含中央边的分歧素修正。其次，在模 \(p^2\) 时换下标使 \([C(u_i)]\) 为纯 \(\omega^{-1}\) 权。乘以 \(p\) 的映射 \(K^\times/K^{\times p}\to K^\times/K^{\times N}\) 的核由 \(\zeta\) 的类生成，只有 \(\omega\) 权。因此把任一实际根投到 \(\omega^{-1}\) 权只需乘一个 \(\mu_p\) 中的元素。[三条边的奇权开根及分歧修正](FERMAT_GAUSSIAN_AND_COMPLEMENTARY_CYCLOTOMIC_PRIMES.md#1-费马方程给出的平移恒等式)

在 \(\ell\ne p\) 的上素 \(\mathfrak q\)，\(v_\mathfrak q(T_i)\bmod p\) 仅可在 \(\ell\mid C_i\) 且 \(\bar u_i=\bar\zeta^t\ne1\) 处非零，此时其值恰为
\[
                          -t\,v_\ell(C_i)\pmod p.                              \tag{4}
\]
确实，乘积中只有 \(j=-t\) 的因子可能消失，其赋值等于 \(v_\mathfrak q(1-u_i^p)=p v_\ell(C_i)\)。若 \(t=0\)，消失的项下标为零且已省去。若 \(\ell\mid B_i\)，各因子的赋值相同，而 \(\sum b_j=0\bmod N\)。若 \(\ell\mid A_i\)，各因子均为单位。其余素不整除 \(1-u_i^p\) 的分子。分歧素固定于 \(\Delta\)，在该权上赋值亦为零模 \(p\)。赋值刻画了整个纯权幂类，因为所有赋值被 \(p\) 整除的类在此权为零。这由 \(p\)-伪单位正合列、奇权单位格为零和 \(\mathrm{Cl}(K)[p]^{\omega^{-1}}=0\) 得出。于是三个 \(T_i\) 中，非零的类具有互不相交的有效素支撑，线性无关。

## 4. 在每条边的域内计算同一个二阶根式

令 \(t_i=\sqrt[p]{u_i}\) 为实根，\(M_i=K_N(t_i)\)，\(S=T_1T_2T_3\)。有
\[
                   D_\xi(t_i)\equiv S^p\pmod {M_i^{\times N}}
                   \qquad(i=1,2,3).                                            \tag{5}
\]
证明分为下降与识别两个步骤。由 §1 及 CGZ 的模 \(N\) 调节子，三个类有同一像 \(R\in(K_N^\times/K_N^{\times N})^{\chi_{\rm cyc}^{-1}}\)，且 \(pR=0\)。因 \(\mu_p\subset K_N^{\times p}\)，乘以 \(p\) 由 \(K_N^\times/K_N^{\times p}\) 单射到模 \(N\) 群，像正是其中被 \(p\) 杀掉的部分。因此 \(R=[U^p]\) 且 \([U]\) 唯一。这个类在 \(\gamma(\xi)=\xi^{1+p}\) 下不变，且具有 \(\Delta\) 的 \(\omega^{-1}\) 权。它下降到 \(K^\times/K^{\times p}\) 的同一权。展开证明如下。写 \(\gamma U/U=y^p\)，则 \(\operatorname{Norm}_{K_N/K}(y)\in\mu_p\)，且此值与 \(y\) 及 \(U\) 的代表无关。这个障碍同态对 \(\Delta\) 等变，\(\mu_p\) 只有 \(\omega\) 权，故其值为一。由 Hilbert 90 写 \(y=\gamma z/z\)，即 \(U/z^p\in K\)。再取纯权投影，下降的核由 \([\zeta]\) 生成，在 \(\omega^{-1}\) 权上为零。

按 CGZ 命题 2.5 和定理 2.11，\(R\) 在通用根式域 \(\Phi=K_N(\sqrt[N]{\mathbb Q^\times})\) 内由 \(D_\xi(t_i)/D_\xi(1)\) 表示。配对 \(j,N-j\)，剩下根单位的指数模 \(N\) 为 \(\sum_{j=1}^{(N-1)/2}j^2=N(N^2-1)/24\)，所以 \(D_\xi(1)\in K_N^{\times N}\)。该根式等式已在 \(M_i\) 成立。事实上复共轭固定有理数的全部实 \(N\) 次根，在 \(\operatorname{Gal}(\Phi/M_i)\) 上作用为取逆。它在 \(\mu_N\) 上也取逆，故在 \(\operatorname{Hom}(\operatorname{Gal}(\Phi/M_i),\mu_N)\) 上作用平凡。Kummer 配对把从 \(M_i\) 到 \(\Phi\) 消失的幂类嵌在这个正空间中。而 \(R,D_\xi(t_i)\) 均在负空间，后者只须用 \(j\mapsto N-j\) 和 \(t_i\) 为实数。因 \(N\) 为奇数，正负空间交为零。[CGZ，调节子的取根、换根与五项关系](https://www.math.uchicago.edu/~fcale/papers/CGZ.pdf#page=11)

最后识别 \(U\)。对 \(\ell\mid C_i,\ell\ne p\)，在 \(K_N\) 的每个相应完备化里 \(u_i\) 都有 \(p\) 次根，因为其剩余值属于 \(\mu_p\)，\(\mu_N\) 已在当地，且可用 Hensel 引理。取 \(\bar t_i=\bar\xi^k\)，则 \(t_i^N=u_i^p\)，唯一消失的 \(1-t_i\xi^j\) 对应 \(j=-k\bmod N\)，赋值恰为 \(p v_\ell(C_i)\)。若该下标为零，乘积中省去此项。由 \(R=[D_\xi(t_i)]\) 可得 \(v(U)\equiv-kv_\ell(C_i)\bmod p\)，与 (4) 相等，因 \(\bar u_i=\bar\zeta^k\)。三个坐标上的素各用对面的那一行。对 \(\ell\nmid pabc\)，\(M_i/K_N\) 当地不分歧，且所有因子都是单位，故 \(v(U)=0\bmod p\)。\(K_N/K\) 在 \(p\) 外亦不分歧，计算可读回 \(K\)。\(p\) 上的赋值由权消去。于是 \(U/S\) 属于 §3 中为零的伪单位分量，得 (5)。这个识别给出原坐标在另一条边的二阶圆分根式中的贡献，全程容许任意实类数。

## 5. 最低第二情形深度的非零性与三个互为范数的根

令 \(L_i=K(\sqrt[p]{T_i})\)。这三个扩张的非 \(p\) 分歧素恰为各自的有效素上方，分歧处均为驯分歧，导子指数一。这来自 (4) 及剩余特征异于 \(p\) 的局部 Kummer 理论。若 \(\ell\) 对第 \(i\) 行有效，\(\ell\) 的所有上素在另外两座扩张完全分裂。事实上由 §2 有 \(\ell=1\bmod p^2\)。另两行分别有 \(\ell\mid A_j\) 或 \(\ell\mid B_j\)。前者 \(C(u_j)\equiv1\bmod\mathfrak q\)，故 \(T_j\) 约化为 \(\mu_p\)，是当地 \(p\) 次幂。后者先从 \(C(u_j)\) 中提取
\[
                 (-u_j)^{\sum b_k}\zeta^{\sum k b_k}.
\]
第一项是 \(N\) 次幂，第二项为一，因为 \(\sum k^2=0\bmod p\)。余下因子约化为一，因而有同一结论。

若 \(p\mid c,\ h=v_p(c)\)，三座 \(L_i\) 在 \(p\) 上的素处也完全分裂。原稿已证 \(h\ge3\)。侧边中 \(u_i\) 或其逆的 \(p\) 进赋值至少为三。需要时提取上段的因子，余下乘积属于 \(1+p^3\mathcal O_{K,p}\)，由当地对数和指数是 \(N\) 次幂。中央 \(u_1=-a/b\) 满足 \(v_p(1-u_1)=ph-1\)，故每个 \((1-u_1\zeta^j)/(1-\zeta^j)\) 属于 \(1+(1-\zeta)^{(p-1)(ph-1)-1}\mathcal O_{K,p}\)，也能开 \(N\) 次根。此外 \(C(1)\in K^{\times N}\)，因为 \(b_j+b_{-j}=N\)，两两配对后余下的 \(\zeta\) 指数模 \(p\) 为 \(\sum_{1\le j\le(p-1)/2}j^2=0\)。故三项 \(C(u_i)\) 全是当地 \(N\) 次幂。其根 \(T_i\) 的局部模 \(p\) 类只可能落入 \([\mu_p]\)，与其 \(\omega^{-1}\) 权相交为零。

两种费马情形下都有
\[
                  T_i\in\operatorname{Norm}_{L_j/K}(L_j^\times)
                  \qquad(i\ne j).                                               \tag{6}
\]
在 \(\ell\ne p\) 处，若某行为分歧行，另外一行的根已在当地。两行都不分歧时，两者的赋值均被 \(p\) 整除，两个局部幂类均可用单位代表，驯 Hilbert 符号为一。因此 \(p\) 以外的所有 Hilbert 符号为一。\(K\) 只有一个 \(p\) 上素且全虚，由整体乘积公式，最后一处的符号也为一。循环扩张的范数定理给出 (6)。[Hilbert 符号与循环范数定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

最低的 \(h=3\) 还给出精确次数。既有余因子重数定理证明，三组非线性余因子中若有一组全部重数被 \(p\) 整除，就有 \(h\ge4\)。因此当 \(h=3\)，每个 \(C_i\) 都有至少一颗有效素。三个类 \([T_i]\) 独立，\([L_1L_2L_3:K]=p^3\)，且 (1) 的共同类恰有阶 \(p\)。三个 \([x_i]\) 都有模 \(p^3\) 的类提升，但三个原坐标中没有一个是整数 \(p\) 次幂，故三个字面代表都无法在该层使用。此时 (5) 两端在各 \(M_i^\times/M_i^{\times N}\) 中也恰有阶 \(p\)。确实，\(K_N/K\) 的限制核是 \([\zeta]\)，\(M_i/K_N\) 的模 \(p\) 限制核由有理数 \([u_i]\) 生成，二者均不含 \(\omega^{-1}\) 权。故 \([S]\) 在 \(M_i\) 仍非零，而 \(\mu_p\subset M_i^{\times p}\)。若能从整数方程为这一共同类构造超过 (3) 的全局提升，就会排除 \(h=3\)。[三个非线性余因子的逐层重数界，§4](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)
