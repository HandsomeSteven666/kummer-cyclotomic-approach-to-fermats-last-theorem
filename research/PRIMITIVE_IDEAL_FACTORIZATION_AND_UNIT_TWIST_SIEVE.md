# 实子域理想因子的剥离与单位扭曲的理想大筛

日期：2026-11-14。本页继续[混合系数的二阶矩](POSITIVE_EULER_QUOTIENT_AND_MIXED_TRACE_GRAM.md)，将一次素数推广到全部复合理想系数。证明实根式字符共有的理想因子可以精确剥离；剥离保留 \(\Re s>1/2\) 的零点，且其解析代价在固定右半带上随 \(p\) 增大而趋零。另给完整有限理想族的实际核验。尚未证明有限范围检测或完整 FLT。

## 1. 实根式与扩张理想

设 \(p\ge7\)，\(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，\(n=p-1\)，\(h=n/2\)，\(c\) 为复共轭。以下全部理想均与 \(p\) 互素。

若 \(v\in F^\times/F^{\times p}\)，且其 Kummer 扩张在 \(p\) 外不分歧，它给阶整除 \(p\) 的 Hecke 字符 \(\chi_v\)。复共轭可选为固定实 \(p\) 次根的提升，于是它在相对循环群上取逆，给
\[
\chi_v(c\mathfrak a)=\chi_v(\mathfrak a)^{-1}.
\tag{1}
\]
对任一 \(F\) 理想 \(\mathfrak b\)，理想 \(\mathfrak b\mathcal O_K\) 被 \(c\) 固定；因 \(p\) 奇，(1) 推出
\[
\boxed{\chi_v(\mathfrak b\mathcal O_K)=1.}
\tag{2}
\]
这同时适用于目标偶不分歧线、正则实单位线及其全部混合字符。非单位的实伪单位代表也满足 (1)，因为这里只用根式类及不分歧处的 Artin 映射。
这里没有把 (1) 扩展到加入奇 Kummer 根式后的任意字符。

称 \(K\) 的整理想 \(\mathfrak a\) **对 \(F\) 本原**，若它不被任何非单位的扩张理想 \(\mathfrak b\mathcal O_K\) 整除。

**引理 1（唯一分解）。** 每个与 \(p\) 互素的整理想唯一写为
\[
\mathfrak a=(\mathfrak b\mathcal O_K)\mathfrak a_0,
\qquad \mathfrak a_0\text{ 对 }F\text{ 本原}.
\tag{3}
\]
在 \(F\) 的分裂素理想 \(\mathfrak q\) 处，
\(\mathfrak q\mathcal O_K=\mathfrak P\bar{\mathfrak P}\)，从两指数提取最小值；在惰性处，提取全部指数。有限分歧素理想仅在 \(p\) 上，已经删去。这给存在、唯一性和
\[
N_K(\mathfrak b\mathcal O_K)=(N_F\mathfrak b)^2.
\tag{4}
\]

## 2. 保留右半带零点的精确因子分解

上标 \((p)\) 表示删去 \(p\) 上的 Euler 因子。对满足 (1) 的字符，定义
\[
\mathcal L_v(s)=
\sum_{\mathfrak a_0\ {\rm 对}\ F\ {\rm 本原}}
\frac{\chi_v(\mathfrak a_0)}{(N_K\mathfrak a_0)^s}
\quad(\Re s>1).
\]
**定理 2。** 有
\[
\boxed{\quad
L_K^{(p)}(s,\chi_v)=\zeta_F^{(p)}(2s)\mathcal L_v(s).
\quad}
\tag{5}
\]
证明由 (2)–(4) 在绝对收敛区逐理想相乘即可。

局部也能独立验证。令 \(q=N_F\mathfrak q,\ T=q^{-s}\)。分裂处记
\(\chi_v(\mathfrak P)=a,\ \chi_v(\bar{\mathfrak P})=a^{-1}\)，则
\[
\mathcal L_{v,\mathfrak q}(s)
=1+\sum_{m\ge1}(a^m+a^{-m})T^m
=\frac{1-T^2}{(1-aT)(1-a^{-1}T)}.
\tag{6}
\]
惰性处由 (1) 有 \(\chi_v(\mathfrak P)=1\)，原局部因子为
\((1-q^{-2s})^{-1}\)，剥离后恰为 1。

\(\zeta_F^{(p)}(2s)\) 在 \(\Re s>1/2\) 绝对收敛、全纯且无零点。因此 (5) 将 \(\mathcal L_v\) 亚纯延拓到此半平面；非平凡 \(\chi_v\) 时它全纯，且
\[
\operatorname{ord}_{s=\rho}\mathcal L_v
=\operatorname{ord}_{s=\rho}L_K(s,\chi_v)
\quad(\Re\rho>1/2).
\tag{7}
\]
删去的 \(p\) 处局部因子在这个半平面也不产生零点。式 (7) 是按重数的零点等价，不只是无零点结论的单向传递。
这不把 \(\mathcal L_v\) 重新认作具有原 Hecke 函数方程的标准 \(L\) 函数；需要移线时仍须使用原 \(L\) 函数及显式的 ζ 因子。

更进一步，对上轮的检测商 \(\mathcal F=\zeta_K^nP/(VU^n)\)，先在所有因子删去 \(p\) 项，再分别使用 (5)。四组共同因子的指数为
\[
n+n-n-n=0.
\]
所以将所有因子改为对 \(F\) 本原的级数后，**检测商原样保留**；其正 Euler 乘积和亚纯函数方程也保留。剥离没有消去原来各非平凡因子的零点。

## 3. 固定右半带上，剥离因子的统一代价趋于零

这里可避免把变化数域的常数隐藏起来。对实数 \(u>1\)，置
\[
B_p(u)=
\frac{2h}{1-(p-1)^{-u}}
\sum_{f\mid h}\frac{\varphi(f)}{f}
\left((p-1)^{-u}+p^{-uf}\zeta(uf)\right).
\tag{8}
\]
**定理 3。** 对所有复数 \(z\) 满足 \(\Re z\ge u>1\)，
\[
|\log\zeta_F^{(p)}(z)|\le B_p(u),
\qquad
|\zeta_F^{(p)}(z)-1|,\ 
|1/\zeta_F^{(p)}(z)-1|
\le e^{B_p(u)}-1.
\tag{9}
\]
且对任意固定 \(u>1,\eta>0\)，
\[
B_p(u)\ll_{u,\eta}p^{1-u+\eta}.
\tag{10}
\]

证明：对有理素数 \(\ell\ne p\)，其在 \(F\) 的剩余次数为
\[
f=\operatorname{ord}_{\mathbb F_p^\times/\{\pm1\}}(\ell),\quad f\mid h.
\]
其上有 \(h/f\) 个范数 \(\ell^f\) 的素理想，而
\(\ell^f\equiv\pm1\bmod p\)，所以 \(\ell^f\ge p-1\)。给定 \(f\)，模 \(p\) 恰有 \(2\varphi(f)\) 个对应剩余类。对其中一个 \(b\in[1,p-1]\)，将 \(\ell=b+kp\) 分开：
\[
\sum_{\substack{\ell\ {\rm 素}\\\ell\bmod p=b}}\ell^{-uf}
\le (p-1)^{-u}+p^{-uf}\zeta(uf).
\tag{11}
\]
第一项只界 \(k=0\) 的可能素数；当 \(b=1\) 时该素数不存在，仍可保留此上界。其余项用 \(\ell\ge kp\) 后扩大到全部正整数。

每个 \(F\) 素理想的高幂在 Euler 对数中贡献不超过首项的
\((1-(p-1)^{-u})^{-1}\) 倍。将 (11) 乘以 \(h/f\)，再对剩余类和 \(f\mid h\) 求和即得 (8)–(9)。
又因 \(\varphi(f)/f\le1\)，
\[
B_p(u)\le
\frac{2h\,\tau(h)}{1-(p-1)^{-u}}
\left((p-1)^{-u}+p^{-u}\zeta(u)\right).
\tag{12}
\]
初等约数界 \(\tau(h)\ll_\eta h^\eta\) 给 (10)：对充分大的素因子 \(q\)，用
\(a+1\le2^a\le q^{\eta a}\)；有限多个小素因子将
\(\sup_{a\ge0}(a+1)q^{-\eta a}\) 吸收到常数。证毕。

因此对任意固定 \(\epsilon>0\)，在全部高度上一致有
\[
\boxed{\quad
\zeta_F^{(p)}(2s)=1+O_\epsilon(p^{-\epsilon}),\quad
\frac1{\zeta_F^{(p)}(2s)}=1+O_\epsilon(p^{-\epsilon})
\quad(\Re s\ge\tfrac12+\epsilon).
\quad}
\tag{13}
\]
这里在 (10) 取 \(u=1+2\epsilon,\eta=\epsilon\)。常数可以依赖固定带宽，但不依赖 \(v,p,\Im s\)。不把该断言延伸到随 \(p\) 缩到零的带宽，也不在 \(\Re s=1/2\) 上使用它。

还可准确限定这项剥离开始起作用的长度：因 \(F\) 的非单位理想范数至少为 \(p-1\)，非单位扩张理想范数至少为 \((p-1)^2\)。因此在严格小于 \((p-1)^2\) 的范数截断内，原级数与本原级数的系数逐理想相同，它们的逆系数也相同。本页的剥离不改善这一短范围内已经出现的非平凡 Artin 类重复。

## 4. 全部复合理想的精确扭曲平均

取两条独立实 Kummer 线，令它们在理想上的字符坐标为
\[
\chi_v(\mathfrak a)=\zeta_p^{X(\mathfrak a)},\qquad
\chi_u(\mathfrak a)=\zeta_p^{Y(\mathfrak a)}.
\]
不要求理想为素理想、范数为素数或完全分裂。对任意有限理想集合及复系数 \(a_{\mathfrak a}\)，定义
\[
C_{xy}=\sum_{\substack{\mathfrak a\\X(\mathfrak a)=x,\ Y(\mathfrak a)=y}}
a_{\mathfrak a},
\]
\[
D_{xy}=C_{xy}-\frac1p\sum_tC_{xt}
-\frac1p\sum_tC_{ty}+\frac1{p^2}\sum_{r,t}C_{rt}.
\tag{14}
\]
**定理 4（全部理想系数的精确式）。**
\[
\boxed{\quad
\frac1{(p-1)^2}\sum_{\alpha,\beta\ne0}
\left|\sum_{\mathfrak a}
a_{\mathfrak a}\chi_v^\alpha\chi_u^\beta(\mathfrak a)\right|^2
=\left(\frac p{p-1}\right)^2\sum_{x,y}|D_{xy}|^2.
\quad}
\tag{15}
\]
证明：\(\sum_{\alpha\ne0}\zeta_p^{\alpha(x-x')}=
p\mathbf1_{x=x'}-1\)。两个坐标分别求和，核为
\((pI-\mathbf1\mathbf1^*)^{\otimes2}/(p-1)^2\)，即去掉各行、各列均值后的正交投影乘以 \(p^2/(p-1)^2\)，得到 (15)。证毕。

若
\[
M=\max_{x,y}\#\{\mathfrak a:(X(\mathfrak a),Y(\mathfrak a))=(x,y)\},
\]
则
\[
\text{(15) 左边}\le
\left(\frac p{p-1}\right)^2M\sum_{\mathfrak a}|a_{\mathfrak a}|^2.
\tag{16}
\]
这是任意复合理想系数的无条件界。它将仍需证明的分布输入明确集中为实际 Artin 类的重复或投影后能量，而非假定不同理想的字符列正交。上轮一次素数的 Gram 核是把 (15) 的理想系数在每个完全分裂共轭轨道上合并所得。

## 5. 一个必须保留的共同偏差及剥离后的逆系数

若集合含有 \(H\) 个扩张理想 \(\mathfrak b\mathcal O_K\)，在这些位置取系数 1、其余取 0，则 (2) 使 (15) 左边恰为 \(H^2\)，而系数平方和只有 \(H\)。因此任何声称对全部理想有效的大筛常数均至少为 \(H\)。将 \(\mathfrak b\) 限制为平方自由理想仍可使用这个例子：扩张到 \(K\) 后仍平方自由。不能以排除 \(p\) 次幂理想来删掉该偏差。

全部这类理想的计数级数正是 \(\zeta_F^{(p)}(2s)\)，故 (5) 精确移除了这组共同的原级数系数。还有一个容易误用之处：**逆级数并不只支撑在本原理想上**。形式理想卷积给
\[
\frac1{\mathcal L_v(s)}
=\sum_{\mathfrak a}\frac{m_F(\mathfrak a)\chi_v(\mathfrak a)}
{(N_K\mathfrak a)^s},\qquad
m_F(\mathfrak a)=
\sum_{\mathfrak b\mathcal O_K\mid\mathfrak a}
\mu_K\!\left(\frac{\mathfrak a}{\mathfrak b\mathcal O_K}\right)
\quad(\Re s>1).
\tag{17}
\]
在惰性素理想上，所有正次幂的 \(m_F\) 都为零。在分裂对
\(\mathfrak P,\bar{\mathfrak P}\) 上，对 \(e,f\ge0\)，
\[
m_F(\mathfrak P^e\bar{\mathfrak P}^{\,f})
=\begin{cases}
1,&e=f=0,\\
2,&e=f\ge1,\\
-1,&|e-f|=1,\\
0,&|e-f|\ge2.
\end{cases}
\tag{18}
\]
直接在 (17) 中取 \(0\le k\le\min(e,f)\) 求和可证。因此后续零点检测若用逆多项式，必须采用真实的 (17)，不能把它替换为“仅保留本原理想的 Möbius 系数”。
特别地，虽然 \(\mathfrak P,\bar{\mathfrak P}\) 互素，却有
\(m_F(\mathfrak P\bar{\mathfrak P})=2\ne
m_F(\mathfrak P)m_F(\bar{\mathfrak P})=1\)。逆系数按 \(F\) 的素理想块分解，不按所有互素 \(K\) 素理想分别乘法分解。

## 6. 实际的完整复合理想核验

取 \(p=37,j=32\)，两条实际圆分单位特征线的坐标为 \(D_{32},D_2\)。前者的不规则方向及非零性见[既有材料](ODD_RESIDUE_GENERAL_IDEAL_DESCENT.md#7-必须保留的检测边界)。在 \(K\) 中穷尽范数至 \(100000\)、与 37 互素的全部整理想：

* 最小素理想范数为 149，且 \(149^3>100000\)，所以每个非单位理想至多含两个素理想因子，含重数。按所有有理素数的实际剩余次数枚举，完全得到 9522 个素理想及 13447 个整理想。
* 其中 13393 个对 \(F\) 本原。其余 54 个恰为来自 \(F\) 的非单位扩张理想：范数 \(73^2,149^2,223^2\)，每种 18 个。这个范围内，任一非单位扩张因子再乘非单位本原因子的范数已超界。
* 在全部理想中，Artin 类 \((0,0)\) 出现 55 次；剥离后只剩单位理想一次。所有 Artin 类的最大重复数由 55 降为 17。剩下的 17 仍须保留，不能因此宣称已经获得均匀等分布。
* 逐处核对 \(L\) 的原、本原局部系数与 (18)，并对全部理想、仅本原理想及 Möbius 权重三组系数，分别用精确圆分域 Fourier 求和独立核验 (15)。

这里的 \(100000\) 是检查解析系数的截断长度，并非下降所允许的辅助素数上界。没有把这组计算登记为新增指数范围或全称分布结论。

## 7. 近期大筛结果的准确接点

核读 de Faveri 的 [2026-10-02 原稿](https://arxiv.org/html/2610.04045v1)，定理 1.1 给固定阶 \(m\ge3\) 的理想幂剩余字符大筛：
\[
\Theta_m(A,B)\ll_\eta(AB)^\eta
\left(A+B+A^{1-1/m}B^{2/m}+A^{2/m}B^{1-1/m}\right).
\tag{19}
\]
原稿开头的脚注明确将 \(m,K,S\) 及构造数据固定。其第 2.3 节的理想参数族选定单位扭曲，归一化的 \(\chi_{\mathcal O}\) 为平凡字符；本题变化的非平凡、仅在 \(p\) 上可能分歧的字符属于需要另行处理的单位／伪单位扭曲。固定一个扭曲可吸收到系数中，但对许多扭曲的平均不能因此免费取得。

此外，推论 1.5 的高度因子为
\[
T^{\,1+[K:\mathbb Q](1-\sigma)/(3-2\sigma)+\eta}.
\tag{20}
\]
即使先假定常数可统一、扭曲可纳入，代入 \(m=p,\ [K:\mathbb Q]=p-1,\ T=p^\tau\)（固定 \(\tau>0,\sigma<1\)），(20) 已含
\(p^{\,\tau(p-1)(1-\sigma)/(3-2\sigma)}\)，不能给出上轮要求的固定 \(pT\) 幂指数。这里的比较限制这条现成推论，不否定其方法可能经过专门改造后适用。本页的 (5)、(13)、(15) 给出了改造所需保留的单位扭曲结构。

另核对 Liu [2026-11-04 原稿](https://hexagonmath.org/pdf/2611.00082v1)定理 1.1，所报告的新边界为
\((777-\sqrt{1081})/852\approx0.8733819666\)，优于前轮所列版本。它仍大于 \(2/3\)，故仅用该固定边界仍不能把完全分裂检测误差压入立方范围。这里只核对声明、适用范围和这个精确比较，没有宣称重证整篇论文或完成其形式化。

## 8. 本轮推进与仍缺的证明

现已将混合平均推进到任意复合理想，并精确移除全部实根式共有的扩张理想因子。该操作不损失临界带右半部的零点，在固定右半带上还具有统一趋零的解析代价；检测 Euler 商保持不变。实际完整理想枚举显示它确实消除了首要的共同重复。

尚须对剥离后本原系数及真实逆系数证明足够强、对变化 \(p\) 统一的平均估计，或直接控制检测商的分母极点。式 (16) 没有证明其重复参数足够小；(19)–(20) 也未填补这个缺口。一般奇不分歧部分及全部第一情形仍需解决。完整 FLT 保持未完成。

程序：[verify_primitive_ideal_unit_sieve.py](verify_primitive_ideal_unit_sieve.py)。可追溯有限结果：[primitive_ideal_unit_sieve_checks.json](primitive_ideal_unit_sieve_checks.json)。全部材料仅在本地保存。
