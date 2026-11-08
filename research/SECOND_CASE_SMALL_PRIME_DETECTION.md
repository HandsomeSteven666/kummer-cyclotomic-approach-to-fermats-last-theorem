# 小分裂素数覆盖第二情形的单位字符

本页将[小辅助素数界](SECOND_CASE_SHIFT_DETERMINANT_BOUND.md)接到库默尔下降。设 \(K=\mathbb Q(\zeta_p)\)、\(F=K^+\)，(P+) 表示 \(p\nmid h(F)\)，\(W_2\subseteq W_1\) 分别为深层和浅层实单位类空间。

- **第二情形的全指数条件定理。** 假设 (P+) 以及下述 Dedekind ζ 函数的 GRH，则第二情形对每个奇素数指数成立。对 \(p\ge 2^{18}\)，所需 GRH 只涉及 \(K\) 与由非零深层单位给出的非分歧循环 \(p\) 次扩张。对较小指数可用已闭合的有限范围。
- **无需 GRH 的文献辅助有限界。** 利用 Buhler–Harvey 公布的圆分单位检验和本地最小分裂素数扫描，第二情形闭合至 \(p<163{,}577{,}356\)。合并[第一情形的有限算术筛](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)后，这一范围内两种情形均闭合。两项结论都沿用手稿列明的圆分域、类域论和下降基础。

## 1. 小素数内的非平凡 Artin 元

**引理。** 设 \(p\ge2^{18}\)，\(L/K\) 是任意处处不分歧的循环 \(p\) 次扩张。假设 \(\zeta_K,\zeta_L\) 满足 GRH。则存在 \(K\) 的素理想 \(\mathfrak q\) 在 \(L/K\) 中的 Artin 元非平凡，且 \(\mathfrak q\) 的范数是有理素数 \(\ell\ne p\)，满足

\[
 \ell\equiv1\pmod p,\qquad \ell\not\equiv1\pmod{p^2},\qquad
 \ell\le 13p^2(\log p)^2\le p^3/120. \tag{1}
\]

取 \(x=13p^2(\log p)^2\)，令

\[
 S_M(x)=\sum_{N\mathfrak r^m\le x}\log N\mathfrak r\,(1-N\mathfrak r^m/x),
 \qquad A(x)=S_K(x)-S_L(x)/p.
\]

这里 \(\mathfrak r\) 遍历数域 \(M\) 的素理想，\(m\ge1\)。若 \(\mathfrak q\) 在 \(L/K\) 中分裂，\(L\) 中有 \(p\) 个同范数素理想，其贡献与 \(K\) 的贡献抵消。若 \(\mathfrak q\) 不分裂，只有一个素理想在它上面，范数是 \((N\mathfrak q)^p\)。于是差值在 \(p\mid m\) 时抵消，其余项原样保留。因此

\[
 A(x)=\sum_{\substack{\mathrm{Frob}_{L/K}(\mathfrak q)\ne1\\p\nmid m,\ (N\mathfrak q)^m\le x}}
       \log N\mathfrak q\,(1-(N\mathfrak q)^m/x). \tag{2}
\]

所有项非负。唯一在 \(p\) 上的素理想是主理想 \((1-\zeta_p)\)，在不分歧阿贝尔扩张中 Artin 元平凡，故不贡献。

记 \(n_M=[M:\mathbb Q]\)、\(d_M=\log |\operatorname{disc}(M)|\)。[Grenié–Molteni 定理 1.1](https://arxiv.org/abs/1312.4465)对 \(x\ge3\)、\(M\ne\mathbb Q\) 的一阶平滑式为 \(xS_M(x)\)。放宽其常数和负项得到

\[
 |S_M(x)-x/2|\le
 \sqrt{x}\big(\tfrac35 d_M+6\big)+n_M\log x+2d_M+9+(d_M+4)/x.
\]

由于 \(L/K\) 不分歧，绝对判别式塔公式给 \(d_L=pd_K\)。且 \(d_K=(p-2)\log p\)，\(n_K=p-1\)、\(n_L=pn_K\)。所以 \(A(x)\) 的主项为 \((1-1/p)x/2\)，除以 \(x\) 的绝对误差不超过

\[
 \frac{(6/5)p\log p+12}{\sqrt x}
 +\frac{2p\log x+4p\log p+18}{x}
 +\frac{2p\log p+8}{x^2}. \tag{3}
\]

若 \(N\mathfrak q=\ell^f\)，在固定有理素数幂 \(\ell^j\) 处，所有满足 \(fm=j\) 的 \(\mathfrak q,m\) 的对数权重至多 \(n_K\log\ell\)，因为对每个 \(\mathfrak q\) 至多有一个 \(m\)，且 \(\sum_{\mathfrak q\mid\ell}f\le n_K\)。故 \(fm\ge2\) 的总贡献至多 \(n_K\sum_{j\ge2}\theta(x^{1/j})\)，其中 \(\theta(y)=\sum_{\ell\le y}\log\ell\)。对整数 \(b\)，\(b<\ell\le2b\) 的素数均整除 \(\binom{2b}{b}\le4^b\)。对二的幂区间求和，再用紧邻的较大二次幂覆盖任意实 \(y\)，得 \(\theta(y)\le3y\)。当 \(x\ge2^{46}\) 时，\(x^{1/6}\ge \log_2 x\)，所以该总贡献至多 \(6p\sqrt x\)。

剩下的 \(f=m=1\) 项中，\(\ell\ne p\) 必满足 \(\ell\equiv1\bmod p\)。再删去 \(\ell\equiv1\bmod p^2\) 的项。至多有 \(x/p^2\) 个这样的有理素数，每个上方至多 \(p-1\) 个素理想，所以删去的权重至多 \(x\log x/p\)。

最后核对常数。对 \(p\ge2^{18}\)，\(p/(\log p)^2\) 递增，且 \(18\log 2<12.6\)。故 \(1560(\log p)^2\le p\)，即 \(x\le p^3/120\)。又 \(\log p>12\)，所以 \(x>2^{46}\)。式 (3) 与两项删减除以 \(x\) 后的总上界，其平方根项为

\[
 \frac{(6/5)p\log p+12+6p}{\sqrt x}
 =\frac{6/5+12/(p\log p)+6/\log p}{\sqrt{13}}<0.473.
\]

其余项用 \(\log x\le3\log p\)、\(x\ge p^2\)，上界为

\[
 \frac{13\log p}{p}+\frac{18}{p^2}+\frac{2\log p}{p^3}+\frac{8}{p^4}<0.001.
\]

最后一式在 \(2^{18}\) 处用 \(\log p<13\) 核验，各项随后递减。主项 \((1-1/p)/2>0.499\)，故删减后仍有正项。这证明 (1)。

## 2. GRH 下消去所有深层方向

取任意 \(0\ne v\in W_2\)，以实单位 \(u\) 代表。由 \([K:F]=2\)，若 \(u\) 在 \(K\) 中为 \(p\) 次方，取范数便得 \(u^2\) 在 \(F\) 中为 \(p\) 次方，进而 \(v=0\)，矛盾。因此 \(L=K(\sqrt[p]{u})\) 是非平凡循环 \(p\) 次扩张。因 \(u\) 是单位，非 \(p\) 素处不分歧。因 \(W_2\subseteq W_1\)，在唯一的 \(p\) 上素处已有局部根。于是可应用第 1 节。

所得 \(\mathfrak q\) 上 \(u\) 的 \(p\) 次剩余符号非平凡。另一方面 \(p\nmid e=(\ell-1)/p\) 且 \(e\le p^2/120\)。在 (P+) 下，[上一轮的平方范围](SECOND_CASE_SHIFT_DETERMINANT_BOUND.md)保证 \(\ell\) 整除任何假想整数第二情形反例的右端。因此所有满足 (1) 的素理想，在 \(W_2\) 上的剩余符号共同核为零。删去对 \(W_2\) 恒零的行，再按[深层辅助下降](MIXED_DEPTH_RESIDUE_CRITERION.md)及[新版起点判据的衔接](SECOND_CASE_SPECTRAL_AUXILIARY_SEED.md)得到严格下降，矛盾。

引理甚至对任意不分歧循环 \(p\) 次扩张成立。因此在相应 GRH 下，(1) 的素理想类张成整个 \(\mathrm{Cl}(K)/p\mathrm{Cl}(K)\)。这个类群生成推论来自不分歧 Artin 分类，本身不需要 (P+)。用于费马下降时仍需要 (P+)。

## 3. 复用有限 Vandiver 检验中的最小素数

[Buhler–Harvey 第 4 节](https://arxiv.org/pdf/0912.2121)明确报告，在其检验区间内，每个不规则指数所对应的圆分单位都在**最小的** \(\ell\equiv1\bmod p\) 上给出非平凡 \(p\) 次剩余符号。本页保守地采用其预印本摘要界 \(p<163{,}577{,}356\)。其中 (P+) 与不规则指标的完整性沿用该文或[后续期刊复算](https://doi.org/10.1090/mcom/3211)。对正则素数用既有正则下降。

这个检验测量的是[本项目的同一字符](AUXILIARY_CHARACTER_COVERAGE.md)。令 \(h=(p-1)/2\)、\(\xi\) 为剩余域的本原 \(p\) 次单位根，\(\eta_j=\xi^{(1-j)/2}(1-\xi^j)/(1-\xi)\)。则

\[
 \xi^c-\xi^{-c}=-\xi^{-1/2}(1-\xi)\eta_{2c}.
\]

对非平凡偶指标 \(k\)，\(\sum_{c=1}^h c^{-k}=0\bmod p\)，故在剩余符号中常数因子消失。乘 2 在 \(\mathbb F_p^\times/\{\pm1\}\) 上为置换，于是用 \(c^{-k}\) 加权后，\(\xi^c-\xi^{-c}\) 的符号和为 \(2^kD_k\)。[Hart–Harvey–Ong 第 7 节](https://arxiv.org/pdf/1605.02398)指出旧文印刷公式内单位根的指数应取 \(c/2\)，实际程序未受该笔误影响。采用更正后的 \(\xi^{c/2}-\xi^{-c/2}\) 时，上式中的 \(\eta_{2c}\) 改为 \(\eta_c\)，所以符号和直接为 \(D_k\)。两种下标约定给出同一个非零判据。

[本地扫描](second_case_least_split_prime_scan.cpp)用独立埃拉托斯特尼筛穷尽 \(500{,}000\le p<163{,}577{,}356\) 的 9,122,259 个素数。对每个 \(p\)，从 \(e=2\) 起递增偶数，确定首个素数 \(\ell=ep+1\)。精确素性判别使用已知大因子 \(p\)。若 \(a^{ep}\equiv1\bmod\ell\) 且 \(\gcd(a^e-1,\ell)=1\)，则 \(a^e\) 模每个素因子的阶为 \(p\)，所以所有素因子均大于 \(p\)。由 \(\ell<p^2\) 可知 \(\ell\) 自身为素数。无相应结论的候选用试除完成判定。扫出的最大 \(e\) 为 314，首次出现在 \(p=160{,}561{,}133\)。[扫描记录](second_case_least_split_prime_scan.json)保存精确计数与校验值。可在项目根目录运行以下命令复算。

```sh
g++ -std=c++17 -O3 research/second_case_least_split_prime_scan.cpp -o research/second_case_least_split_prime_scan.exe
./research/second_case_least_split_prime_scan.exe
```

因此每个扫描指数的最小分裂素数均有 \(p\nmid e\) 且 \(e\le p^2/120\)。在 (P+) 下它必进入初始支撑。它上方的共轭行按字符正交性检测每个浅层指标，故在 \(W_1\) 上共同单射，当然也在 \(W_2\) 上共同单射。辅助下降闭合该范围的第二情形。\(p<500{,}000\) 沿用[此前的深度复算](SECOND_CASE_SPARSE_DEPTH.md)，其中指数 3 另有初等处理。

有限结论采用发表的算术数据作为输入。本地重算了最小分裂素数及其适用范围，未重算这一区间内每个不规则指标的全部剩余符号。全指数条件结论仍依赖明确的 GRH 与 (P+)；一般第一情形仍有独立缺口。
