# 主理想射线字符与理想类计数

日期：2026-11-15。接续[局部带符号 Artin 计数](RIESZ_CORRELATION_KERNEL_AND_LOCAL_ARTIN_COUNTS.md)。本页给主理想上单位字符的精确有限坐标、可实现任意单位 Artin 向量的全局构造及范数界，并把一般局部计数展开为保留理想类的格点和。另证明完整生成元周期上的严格抵消及其有限 Fourier 常数，核验实际主理想和复合理想。尚未取得所需统一局部计数估计，完整 FLT 未完成。

## 1. 导子整除 \((p)\) 的含义

设 \(p\ge13,\ n=p-1,\ K=\mathbb Q(\zeta_p)\)，\(\lambda=1-\zeta_p\)，并写 \(T=\zeta_p-1\)。所有固定正则单位 \(u_2,u_4,u_6,u_8\) 的阶 \(p\) Hecke 字符导子整除 \(\lambda^n=(p)\)。这里的剩余环是
\[
R=\mathcal O_K/(p)\simeq\mathbb F_p[T]/T^n,\qquad |R|=p^n,
\tag{1}
\]
而非只有 \(p\) 个元素的 \(\mathbb F_p\)。一般理想也没有指定的生成元。

互反与理想类部分使用局部及全局 Artin 互反、射线类群的定义、前稿已推导的导子和 Galois 作用；另明确使用 Kronecker 单位根判据。不使用任何完整 FLT 证明。互反的局部—全局乘积关系参见 [Venjakob，§§3.1、4.1](https://www.mathi.uni-heidelberg.de/~otmar/papervenjakob/explizitreciprocityLaw.pdf)。

## 2. 截断对数的全部特征坐标

在 \(R\) 中令
\[
z=\log(1+T)=\sum_{r=1}^{p-2}(-1)^{r+1}T^r/r.
\]
因为次数均小于 \(p\)，所有分母可逆。截断 exp、log 互逆，且 log 给出
\[
1+TR\xrightarrow{\ \sim\ }TR
\]
的群同构。\(z=T+\cdots\)，所以也可写 \(R=\mathbb F_p[z]/z^n\)。

对 \(a\in\mathbb F_p^\times\)，Galois 作用为
\[
\sigma_a(T)=(1+T)^a-1,\qquad \sigma_a(z)=az.
\tag{2}
\]
因此每个 \(b\in R^\times\) 有唯一坐标
\[
\log(b/b_0)=\sum_{j=1}^{p-2}\ell_j(b)z^j,\qquad b_0=b\bmod T,
\tag{3}
\]
并且
\[
\ell_j(bb')=\ell_j(b)+\ell_j(b'),\qquad
\ell_j(\sigma_ab)=a^j\ell_j(b).
\tag{4}
\]
证明均在次数 \(<p-1\) 的形式幂级数内完成，无 \(p\)-进收敛交换。

**全局单位的相容性。** 对每个全局单位 \(\epsilon\)，
\[
\ell_j(\epsilon)=0\qquad(j\ge3\text{ 为奇数}).
\tag{5}
\]
证明：Kronecker 定理使 \(\epsilon/\bar\epsilon\) 为单位根；在 \(\lambda\) 处约化为 1，故它属于 \(\mu_p\)。取平方根后写 \(\epsilon=\zeta_p^r\epsilon_+\)，\(\epsilon_+\in\mathcal O_{K^+}^\times\)。复共轭使 \(z\mapsto-z\)，所以实单位只含偶坐标，\(\log\zeta_p^r=rz\) 只含第一坐标，得到 (5)。

## 3. 主理想上的字符公式

令 \(k\in\{2,4,\ldots,p-3\}\) 为正则权重，\(\chi_k\) 是实际圆分单位线的阶 \(p\) Hecke 字符，采用前稿实际幂剩余的方向。其导子为 \(\lambda^{p-k+1}\)，其 Artin 坐标按 \(a^{1-k}\) 变换。

**定理 1。** 存在唯一 \(\gamma_k\in\mathbb F_p^\times\)，使每个 \(\lambda\)-单位 \(\alpha\in K^\times\) 都满足
\[
\boxed{\quad
\chi_k((\alpha))=\zeta_p^{\,\gamma_k\ell_{p-k}(\alpha)}.
\quad} \tag{6}
\]
坐标只依赖 \(\alpha\bmod(p)\)，分母与 \(p\) 互素的情形用 \(R^\times\) 中的除法解释。

**证明。** 导子整除 \((p)\)，使主理想字符通过 \(R^\times\) 因子化。其阶为 \(p\)，故在阶 \(p-1\) 的常数群上平凡；取 (3) 的 log 后成为 \(\mathbb F_p\)-线性泛函。式 (2)–(4) 把该空间分成互异的一维特征空间。Galois 协变要求泛函权重为
\(1-k\equiv p-k\bmod n\)，因此只能是 (6)。导子为 \(\lambda^{p-k+1}\) 保证该泛函不为零，故 \(\gamma_k\ne0\)。这也与 (5) 对主理想生成元的单位不变性一致。证毕。

这里没有假设 \(\mathcal O_K\) 是主理想环。对任一处处不分歧字符 \(\chi_0\)，恒有
\[
\chi_0((\alpha))=1.
\tag{7}
\]
因此 (6) 控制的是正则单位坐标，不能从它恢复目标不分歧坐标。

\(\gamma_k\) 以任一 \(\ell_{p-k}(\alpha)\ne0\) 的实际主理想校准即可。程序用完整范数分解和独立幂剩余固定其方向；本页不需要预先采用某个 Hilbert 留数公式的符号约定或普遍 Bernoulli 规范化闭式。

## 4. 任意单位向量的全局实现与范数上界

选互异正则权重 \(k_1,\ldots,k_d\)，以及任意 \(w\in\mathbb F_p^d\)。定义
\[
b_w=\exp\left(\sum_{i=1}^d
\gamma_{k_i}^{-1}w_i z^{p-k_i}\right)\in R^\times.
\tag{8}
\]
把它写为 \(1,\zeta_p,\ldots,\zeta_p^{p-2}\) 的模 \(p\) 坐标，并取各系数在
\([-(p-1)/2,(p-1)/2]\) 中的整数提升，得到 \(\alpha_w\in\mathcal O_K\)。

**定理 2。** \(\alpha_w\) 与 \(p\) 互素，满足
\[
(\chi_{k_i}((\alpha_w)))_i=(\zeta_p^{w_i})_i,\qquad
0<N(\alpha_w)\le
\left(\frac{(p-1)^2}{2}\right)^{p-1}<p^{2(p-1)}.
\tag{9}
\]
因此每个单位 Artin 向量都可由具有明确范数上界的实际主理想实现。所有不分歧目标在这些理想上仍为零。

**证明。** 约化 \(b_w\bmod T=1\) 保证 \(\lambda\nmid\alpha_w\)。式 (6)、(8) 给字符值。任一复嵌入下，
\[
|\sigma(\alpha_w)|\le(p-1)^2/2.
\]
对全部 \(n\) 个嵌入相乘得界。复嵌入成对，范数为正整数。证毕。

**本原版本。** 用前稿唯一分解
\((\alpha_w)=\mathfrak b\mathcal O_K\cdot\mathfrak a_w\)
删除实子域扩张理想部分。对实 Kummer 根式字符有
\(\chi(\bar{\mathfrak a})=\chi(\mathfrak a)^{-1}\)，因此在共轭不变的 \(\mathfrak b\mathcal O_K\) 上平凡。于是 \(\mathfrak a_w\) 是实际 \(p\)-互素 \(K^+\)-本原整理想，保留 (9) 的全部单位 Artin 值及零目标，且范数不增。

特别地，\(w\ne0\) 时 \(\mathfrak a_w,\bar{\mathfrak a}_w\) 范数相同，Artin 向量分别为 \(w,-w\)，并且互素。因此正则单位字符即使限制在这些本原理想上，也不通过绝对范数因子化。

## 5. 完整周期上的抵消及其 Fourier 尺度

由 (3)、(6)，任意 \(w\) 在 \(R^\times\) 中的原像个数恰为
\[
(p-1)p^{p-2-d}.
\tag{10}
\]
因而非平凡单位组合在完整剩余周期上有**精确零和**。

可以更局部地说明这种抵消。设某组合的精确导子为 \(T^f\)，其中 \(2\le f\le p-1\)，用
\(R_f=\mathbb F_p[T]/T^f\)，并把其乘法字符 \(\psi\) 在非单位上延拓为零。固定前 \(f-1\) 个坐标，只让 \(T^{f-1}\) 的系数遍历 \(\mathbb F_p\)，已有
\[
\sum_{a\in\mathbb F_p}\psi(x+aT^{f-1})=0.
\tag{11}
\]
若 \(x_0\ne0\)，字符随 \(a\) 为一个非平凡加性字符；若 \(x_0=0\)，各项均为零。

**定理 3（有限 Gauss 变换）。** 令
\(\mathrm e(yx)=\exp(2\pi i[T^{f-1}](yx)/p)\)，
\[
G_\psi(y)=\sum_{x\in R_f}\psi(x)\mathrm e(yx).
\]
则
\[
G_\psi(y)=0\ (y\notin R_f^\times),\qquad
G_\psi(y)=\psi(y)^{-1}G_\psi(1)\ (y\in R_f^\times),\qquad
|G_\psi(1)|=p^{f/2}.
\tag{12}
\]
证明：单位情形作变量代换；非单位情形乘 \(1+aT^{f-1}\)，加性因子不变、乘法因子非平凡，故为零。加性配对非退化，Parseval 给
\(\sum_y|G_\psi(y)|^2=p^f|R_f^\times|\)，从而得到模长。

所以一般权重 \(F:R_f\to\mathbb C\) 的完成求和只给
\[
\left|\sum_xF(x)\psi(x)\right|
\le p^{-f/2}\sum_{y\in R_f^\times}|\widehat F(y)|.
\tag{13}
\]
精确 Gauss 尺度包含 \(p^{f/2}\)；在固定低权重单位上 \(f\) 随 \(p\) 增长。这一基本完成公式没有自动提供当前 \(p^\kappa\) 的正对数预算。对具体结构权重是否能进一步抵消，仍需证明。

## 6. 一般理想计数必须保留的类信息

为每个理想类 \(C\) 选一个与 \(p\) 互素的整理想 \(\mathfrak b_C\)。同类理想恰可写为
\(\mathfrak a=(\alpha)\mathfrak b_C\)，其中
\(\alpha\in\mathfrak b_C^{-1}\)，按全局单位商去重，且要求 \(\lambda\nmid\alpha\)。

混合字符 \(\chi=\chi_0^{a_0}\prod_i\chi_{k_i}^{a_i}\) 的上一轮局部部分和，因而有精确算术展开
\[
\boxed{\quad
Q_j(v)_\chi=
\sum_C\chi(\mathfrak b_C)
\sum_{\substack{\alpha\in\mathfrak b_C^{-1}/\mathcal O_K^\times\\
\mathfrak a=(\alpha)\mathfrak b_C\text{ 属所用非基准系数集}\\
e^{j\eta}\le N\mathfrak a<e^{(j+1)\eta},\
N\mathfrak a\le e^{j\eta+v}}}
(N\mathfrak a)^{-\sigma}
\zeta_p^{\sum_i a_i\gamma_{k_i}\ell_{p-k_i}(\alpha)}.
\quad} \tag{14}
\]
端点依原块的半开约定处理；本原及通用剥离系数集是前稿的实际本原理想子集。式 (14) 逐理想成立，未用主理想化假设。由 (5)，内部相位不依赖生成元的单位选择。目标坐标只出现在 \(\chi_0(\mathfrak b_C)\) 中。

(11) 的完整坐标周期不是 (14) 的范数壳层及单位商；后者也不保证每个理想类都有相同权重。下一步若利用互反律估计局部计数，必须控制这些实际格点区域和类权重，而不是把它们替换成均匀的有理剩余类。

## 7. 直接的实际主理想与复合理想核验

取 \(\alpha=a+\zeta_p\)，\(a+1\not\equiv0\bmod p\)。有
\[
N(\alpha)=\frac{a^p+1}{a+1}.
\tag{15}
\]
若 \(\ell\) 同时整除范数和 \(a+1\)，由 \(\Phi_p(-a)\equiv p\bmod\ell\) 将有 \(\ell=p\)，与 \(p\nmid N(\alpha)\) 矛盾。因此每个素因子上 \(-a\) 的阶恰为 \(p\)。其每个有理素因子 \(\ell\) 都满足 \(\ell\equiv1\bmod p\)，唯一对应的素理想由
\(\zeta_p\equiv-a\bmod\ell\) 指定。若范数中指数为 \(e_\ell\)，直接幂剩余给
\[
D_k((a+\zeta_p))=
\sum_{\ell\mid N(\alpha)}e_\ell D_k(\ell,-a)\pmod p.
\tag{16}
\]
此外 \((a+\zeta_p)\) 与其共轭互素：公因子将整除 \(\zeta_p-\zeta_p^{-1}\)，只能在 \(p\) 上，而该处已排除。因此它们已是实际本原理想。

[程序](verify_principal_ray_characters.py)及[证书](principal_ray_character_checks.json)用完整整数分解、递归 Lucas 素性证书和 (16)，独立校准 (6)。例如 \(p=37,a=2\) 时
\[
N(\alpha)=45812984491=1777\cdot25781083,\qquad
(D_2,D_4)=(27,10),\qquad
(\ell_{35},\ell_{33})=(18,7).
\tag{17}
\]
得到 \((\gamma_2,\gamma_4)=(20,12)\)。共轭理想范数完全相同，单位坐标为 \((-27,-10)\)；所有不分歧目标为零。

具体核验 \(p=13,37,59\) 的 10 个实际主理想，包括模 \(13\) 同余但范数分解不同的 \(a=2,15,28\) 和 \(a=3,16\)。三组分别独立重算的幂剩余向量相同，验证周期确实位于生成元剩余类中。再由已校准的四条正则线构造 12 个指定单位向量的整提升，以精确结式检查其范数及 (9)。这些提升的字符值由定理 1 推出，不声称已逐个分解其巨大范数。

有限环部分在 \((p,f)=(3,2),(5,3),(5,4),(7,3)\) 上，对全部 1102 个加性 Fourier 参数用整数圆分多项式检查 (12)，包括非单位处的严格消失和 Gauss 和平方模的精确恒等式；另检查 164 个最高坐标完整周期。24 个独立截断对数模型同时检查乘法、Galois 协变与逆构造，103 个实际实圆分单位检查所有高奇坐标为零。实际范数分解所用的 61 个素数由完整分解 \(q-1\) 的递归 Lucas 判据证明素性，没有用概率素性检查代替最终证据。

还有一个与辅助素数检测直接相关的实际检查。对 \(p=37\)，两个素理想分别取
\[
(\ell,\xi)=(21017,2389),\quad(32783,20857).
\]
其 \((D_2,D_4,D_6,D_8,D_{32})\) 分别为
\[
(0,0,14,7,3),\qquad(19,1,11,15,0).
\]
每个都不满足当前“目标非零、两单位块各非零”的检测事件，但乘积理想的向量为
\[
(19,1,25,22,3),
\tag{18}
\]
满足全部三个条件。乘积仍本原，范数为 \(689000311\)。这证明该检测事件不对理想乘法分解：找到一个合格复合理想不能据此宣称存在合格的素因子。该例不是 Fermat 状态或原检测估计的反例。

本轮完成的是实际主理想字符的局部坐标化、单位向量的有界全局实现、完整周期抵消及保留全部理想类的局部计数公式。尚未证明范数壳层中的统一抵消，也没有产生立方窗口内的全称辅助素数。完整 FLT、一般奇部和全部第一情形仍未闭合，连续指数覆盖没有扩大。材料仅在本地，不上传、不提交。
