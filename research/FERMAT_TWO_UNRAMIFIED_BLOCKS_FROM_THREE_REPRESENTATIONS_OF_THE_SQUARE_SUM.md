# 三个等幂和在平方和的纯域中给出的两个不分歧扩张

设有奇素数指数 \(p\ge59\) 的假想本原点，沿用两种情形共同的六根假设及 \(p\nmid g\)。写 \(S=a+b+c>0,\ g=(S,ab+bc+ca),\ s=v_p(S)\ge3\)。设 \(n=p^D,\ D\ge1\)，六根取正，记 \(x_i^n=Q_i/g,\ y_i^n=L_i/g\)，并令
\[
 N=(a^2+b^2+c^2)/g,\qquad A_i=x_i^{n/p},\quad B_i=y_i^{n/p},\quad R_i=-x_i/y_i .
\]
三个恒等式 \(A_i^p+B_i^p=N\) 具有同一个右端，六个底数的非单位素支撑互不相交，\(x_i\ne y_i\)。在 \(p\) 处 \(A_i^p,B_j^p\) 都同余于单位 \(-(ab+bc+ca)/g\bmod p^s\)，所以 \(p\nmid N\)。本原性及奇指数给出两奇一偶，\(ab+bc+ca\) 为奇数，故 \(g\) 为奇数，且 \(v_2(N)=1\)。置
\[
 K=\mathbf Q(\zeta_p),\quad t=\sqrt[p]{N}>0,\quad M=K(t),\quad F=\mathbf Q(t).
\]
在二处的赋值保证 \([F:\mathbf Q]=[M:K]=p\)。以下均用普通理想类群。证明不区分 \(p\bmod3\) 或 \(g\) 的大小。[六根的定义与逐素互素性](FERMAT_COMMON_AND_EXTERNAL_PRIMES_OF_THE_SIX_ROOTS.md) · [平方和的三列剩余指数，§5](FERMAT_SIX_ROOTS_AND_FROBENIUS_AT_THE_ORIGINAL_COORDINATES.md)

## 1. 定理与可用有理数直接检验的两行

对每个 \(\ell\mid N\)，六根都是单位。记 \(k_\ell=v_\ell(N)\)。三个 \(R_i\) 都是模 \(\ell^{k_\ell}\) 的 \(n\) 次单位根。选取剩余代数闭包内同一个本原 \(p\) 次根，记两个 \((R_i/R_3)^{n/p},\ i=1,2\) 的离散指数为 \(v_\ell\in\mathbf F_p^2\)。换本原根只使整行乘一个非零标量。令 \(d\) 为下列素给出的行秩
\[
 \{\ell\mid N:\ N\notin K_v^{\times p},\ v\mid\ell\}.
\]
各 \(v\) 共轭。非零行给 \(\ell\equiv1\bmod n\)，因此对影响秩的素 \(K_v=\mathbf Q_\ell\)。此时 \(N\) 当地可开根当且仅当 \(p\mid k_\ell\) 且 \(N/\ell^{k_\ell}\) 模 \(\ell\) 是 \(p\) 次幂。二处分歧，但 \(v_2\) 这一行是零。

**定理【本稿推导】。** \(M\) 有 \(d\) 个独立的长度 \(p-1\) 的不分歧 Kummer 根类块。它们给 \(M\) 一座次数 \(p^{d(p-1)}\) 的初等阿贝尔扩张，二及 \(p\) 上各素全分裂。\(F\) 有一个群为 \((\mathbf Z/p)^d\) 的普通不分歧扩张，在二及 \(p\) 上也全分裂，且与 \(F\mathbf Q^{\rm ab}\) 交于 \(F\)。

* 若 \(d=2\)，\(M\) 的普通不分歧 \(p\) 类域塔无限，并可要求 \(p\) 上全部素在全塔分裂。
* 若 \(d<2\)，写 \(N=u w^p\)，其中 \(u\) 为无 \(p\) 次幂因子的正整数。则 \(v_2(u)=1\)，并有 \(u\le 2N^{4/\sqrt p}\)。另有超过 \(n^{2/3}/10\) 颗互异的 \(\ell\equiv1\bmod n\) 整除 \(N\)，其行非零，且 \(N\in\mathbf Q_\ell^{\times p}\)。这些素所占的**完整素幂乘积**至少为 \(\frac12 N^{1-4/\sqrt p}\)。当 \(p\ge10^9\)，这样的素至少有 \(\lfloor n^{2/3}/3\rfloor+1\) 颗。

## 2. 同一个根式中，分子之比消去野素

令 \(\sigma t=\zeta_p t,\ T=\sigma-1,\ \alpha_i=A_i-t,\ \beta_i=\alpha_i/\alpha_3\ (i=1,2)\)。有 \(N_{M/K}\alpha_i=-B_i^p\)。若有有限素整除某一共轭 \(\sigma^j\alpha_i\)，它整除 \(B_i\)，素于 \(p,A_i,t\)，且其它共轭都是单位。故 \((\alpha_i)\) 是理想的 \(p\) 次幂。野素处 \(\alpha_i\) 是单位，因为其范数为单位。以 \(v(p)=1\)，从 \(A_i^p\equiv A_3^p\bmod p^s\) 得 \(v_p(A_i-A_3)\ge s-1\)。所以
\[
            v(\beta_i-1)=v\big((A_i-A_3)/\alpha_3\big)
                  \ge s-1>p/(p-1).
\]
对数与指数给 \(\beta_i\in M_v^{\times p}\)。在二上，\(A_i\) 都是奇数且 \(t\) 有正赋值，故 \(\beta_i\equiv1\)；剩余特征二处的 Hensel 引理亦给 \(p\) 次根。所有共轭同样成立。在其余素处，赋值是 \(p\) 的倍数即给不分歧扩张。这样从 \([\beta_i]\) 本身开始，整个 \(T\) 轨道已满足所需局部条件。

对不分裂的 \(\ell\mid N\)，任取 \(b_1,b_2\)，将加权乘积检验用于 \(z=\beta_1^{b_1}\beta_2^{b_2}\)。在此处 \(t\) 消失，\(\alpha_i\) 的每个共轭都约化为 \(A_i\)，真实复共轭固定 \(z\)，且 \(N_{M/K}z=B^p\)，其中 \(B=(B_1/B_3)^{b_1}(B_2/B_3)^{b_2}\)。若 \(T^{p-2}[z]=0\)，加权式及复共轭迫使 \(v_\ell\cdot(b_1,b_2)=0\)。这一步同时适用于分歧素和惰性素，因假定加权乘积可开根时，其根的剩余已在底剩余域。[加权乘积及惰性素的证明，§5](FERMAT_COMMON_AND_EXTERNAL_PRIMES_OF_THE_SIX_ROOTS.md)

行秩为 \(d\) 时，可选 \(d\) 个独立列，使相应 \(T^{p-2}[\beta_i]\) 独立。又 \(T^{p-1}[\beta_i]=[N_{M/K}\beta_i]=0\)。对任何拟议的块间关系，将最小的非零 \(T\) 次数乘至 \(p-2\)，即与末端独立矛盾。故每块都是 \(\mathbf F_p[T]/T^{p-1}\)，且直和。

还可将 §1 的 \(d\) **精确**算成仅取 \(p\nmid k_\ell\) 的行秩。对 \(\alpha_1,\alpha_2,\alpha_3\) 同时使用权负一的分歧行公式，再限制指数至 \((b_1,b_2,-b_1-b_2)\) 的平面即可。其证明把加权末端下降到 \(K\)，其中权负一的普通单位及普通类群 \(p\) 分量均消失。故不分裂的惰性素也能检出非零类，而它检出的每个方向都已出现于全分歧行的张成空间。[分歧行、非分裂行与顶类具有同一关系核，§§1–2](FERMAT_WEIGHT_MINUS_ONE_AND_SPLITTING_AT_ALL_NONZERO_PHASE_PRIMES.md)

## 3. 降至纯域与类域塔

群 \(\Delta=\operatorname{Gal}(M/F)\) 固定 \(t,\beta_i\)，并以圆分字符 \(\omega\) 作用于 \(\zeta_p\)。第 \(j\) 个逐次商 \(T^j/T^{j+1}\) 的权是 \(\omega^j\)，因为 \(\delta\sigma\delta^{-1}=\sigma^{\omega(\delta)}\)。在每块中取权 \(\omega\) 的投影 \(e_\omega T[\beta_i]\)。它在 \(T/T^2\) 的首项非零；所取的 \(d\) 项独立。它们的 Kummer 对偶群 \(C_p^d\) 上 \(\Delta\) 作用平凡。这一扩张在 \(F\) 上正规，取素于 \(p\) 的 \(\Delta\) 补的固定域，即得 \(F\) 上的 \(C_p^d\) 扩张。在 \(M\) 基变换后不分歧及所标素全分裂，由 \([M:F]=p-1\) 推回 \(F\)：任何非平凡的 \(p\) 阶惯性或分解群不可能被素于 \(p\) 的局部次数消灭。

每个长块惟一的 \(\sigma\) 不动线的权为 \(\omega^{p-2}=\omega^{-1}\)，与 \(\omega\) 不同。若上述纯域商有非平凡次数 \(p\) 子域落入 \(F\mathbf Q^{\rm ab}\)，其在 \(M\) 的基变换会落入 \(M\mathbf Q^{\rm ab}\)，后者在 \(K\) 上阿贝尔。这将给所选权 \(\omega\) 根空间中的一条 \(\sigma\) 不动线，矛盾。这里用了 \(\mu_p\subset K\)。

当 \(d=2\)，要求野素全分裂的最大不分歧 pro-\(p\) 群的生成元数 \(b\ge2(p-1)\)，\(M\) 的签名为 \((0,p(p-1)/2)\)，所标记的野素至多 \(p\) 颗。关系数至多 \(b+p(p-1)/2+p\)。对 \(p\ge59\)，有 \(b^2/4>b+p(p-1)/2+p\)，与非平凡有限 pro-\(p\) 群的关系数下界矛盾，故塔无限。[Hajir–Maire，定理 1.3 及命题 1.4](https://arxiv.org/pdf/1511.09026#page=7)

## 4. 低秩时限制整数 \(N\) 本身

把所有不分裂素及所有零行素的完整素幂积记为 \(B_0\)。当 \(d<2\)，它们的行有共同的非零消去直线。正方形 \([0,\lfloor\sqrt p\rfloor]^2\) 有超过 \(p\) 个格点，模此直线相同的两点之差给关系 \((b_1,b_2)\not\equiv0\bmod p\)，两绝对值均至多 \(\sqrt p\)。将三比 \(R_i^{n/p}\) 以指数 \(b_1,b_2,-b_1-b_2\) 相乘后减一、清分母，所得整数非零，由三组互素支撑的乘法独立性保证。它至多为 \(2N^{4/\sqrt p}\)。对 \(B_0\) 的每个 \(\ell\)，关系模 \(\ell\) 成立，且乘积本是模 \(\ell^{k_\ell}\) 的 \(p\) 次单位根。因 \(p\nmid N\)，关系提升到完整模数，故
\[
                   u\le B_0\le 2N^{4/\sqrt p}.
\]
首个不等式因为 \(p\nmid k_\ell\) 的素必在 \(M/K\) 分歧。\(N/B_0\) 正是剩余的非零行、完全分裂素的完整部分。

单颗 \(\ell^{k_\ell}\) 可在三个 \(R_i\) 上用 \([0,\lfloor n^{1/3}\rfloor]^3\) 的盒子，因像在阶至多 \(n\) 的循环群中，故有非零短关系。三个绝对值相乘独立，得到 \(\ell^{k_\ell}\le2N^{3n^{-2/3}}\le N^{4n^{-2/3}}\)，其中 \(N>2^n\)。对 \(p\ge59\)，\(1-4/\sqrt p-\log_N2>0.4\)，给出 §1 的数量。对于 \(p\ge10^9\)，原三维删素引理给更强的数量：投影至两个差后仍张满。原证明只用正整数恒等式、互素性和已有的 \(1\bmod3p\) 非平凡根素，均适用于此处的第二情形。[三维删素引理，§5](FERMAT_SIX_ROOTS_AND_FROBENIUS_AT_THE_ORIGINAL_COORDINATES.md)

当 \(u=2\) 时，三组中的任一组均给 \(A_i^p+B_i^p=2w^p\)，且 \(A_i\ne B_i\)。这是 Darmon–Merel 已排除的子情形，其证明使用模方法。在此记录为外部对照，以上圆分推导对 \(u=2\) 也成立。GitHub 上的配套范例复现了原论文中的部分计算。[Darmon–Merel，主定理](https://www.math.mcgill.ca/darmon/pub/Articles/Research/18.Merel/paper.pdf) · [GitHub 计算范例](https://github.com/jmvlangen/modular-method-package/blob/master/examples/literature/Darmon-Merel-1997.rst)

## 5. 与原下降域的关系

在 \(E=\mathbf Q(\zeta_{3p})\) 上，\(E(t)\) 在二上全分歧，\(E(\sqrt[p]V)\) 在二上不分歧，因为 \(V=a^{2p}+a^pb^p+b^{2p}\) 是奇数。这两个至多 \(p\) 次的扩张交于 \(E\)。此外，只交换两个三次单位根的对合在上述由 \(\alpha_i\) 构造并与 \(E\) 合成的扩张上可取为恒等于原根式域：它在入 \(E\) 前是 \(K\) 上的 \(p\) 扩张，与 \(E/K\) 次数互素。故这些根类在该对合的正部。原秩一目标取的是该对合的负部再取实际复共轭正部。在新域证明塔无限，与原目标的秩一上界可以同时成立。这也解释了为何单凭已有的两个独立类尚得不到全局费马矛盾。[原下降所用类群与对合的定义](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md)
