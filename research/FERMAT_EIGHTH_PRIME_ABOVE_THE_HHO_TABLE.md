# 表外第八个素指数 \(2147483857\) 的伯努利余数与四个 CM 子域

**定理【本稿计算，应用 Lehmer–Lehmer–Vandiver 判据】。** 素数 \(2147483857\) 的不规则指标恰为 \(1378660866\)。在同一辅助素数 \(\ell=10p+1\) 上，此指标的正弦乘积满足 \(Q_k^{10}\equiv5199366826\ne1\bmod\ell\)，故费马方程在该指数的两种情形均无非零本原整数解。藉前一段结论，连续区间扩大至 \(2<N<2147483867\)。[伯努利全筛证书](eighth_prime_hho_bernoulli_certificate.json) · [单位符号证书](eighth_prime_hho_unit_certificate.json)

令 \(p=2147483857,\ n=6391321,\ M=(p-1)/2=168n\)。有 \(p-1=16\cdot3\cdot7\cdot n\)，其中 \(n\) 为素数。\(5^{p-1}\equiv1\bmod p\)，且按 \(q=2,3,7,n\) 排列，\(5^{(p-1)/q}\bmod p\) 分别为 \(2147483856,1980193988,1576752636,929174747\)。每项减一都与 \(p\) 互素，故每个素因子模下 5 的阶都是 \(p-1\)，这证明 \(p\) 为素数且 5 为原根。直接模 \(p^2\) 求幂给 \(q_p(2)=1980770545\ne0\bmod p\)，Wieferich 定理排除第一情形。[Wieferich 原文](https://doi.org/10.1515/crll.1909.136.293) · [前一颗指数](FERMAT_SEVENTH_PRIME_ABOVE_THE_HHO_TABLE.md)

## 1. 四个圆分子域的整数相对类数【本稿计算】

取 \(K_b\) 为 \(\mathbf Q(\zeta_p)\) 中次数为 \(b\) 的唯一子域。下表各子域的指数为奇数，故均为 CM 域。证书给出完整整数及 168 个特征的伯努利余数。[整数周期、类数及单项证书](eighth_prime_hho_period_certificate.json)

| \(b\) | \(h^-(K_b)\) 的十进制位数 | \(h^-(K_b)\bmod p\) |
|---:|---:|---:|
| 16 | 32 | 527140398 |
| 48 | 94 | 495300113 |
| 112 | 217 | 126127320 |
| 336 | 651 | 1780032036 |

写 \(H=\langle5^{336}\rangle,\ Y_j=\sum_{x\in5^jH}[x]_p\)，其中 \([x]_p\) 为最小正代表。由有限域几何级数得 \(p\mid Y_j\)。定义 \(E_j=2Y_j/p-n\)，并令 \(T_j\) 为该陪集中奇代表的个数减去偶代表的个数。由 \(-1\in5^{168}H\)，只须取 \(0\le j<168\)。在 \(\mathbf Z[X]/(X^{168}+1)\) 上令 \(E(X)=\sum E_jX^j,\ T(X)=\sum T_jX^j\)。由 \(2^n=(5^n)^{202}\bmod p\)，倍乘二将陪集移 \(202\) 位。若 \(\chi(5)=z,\ z^{168}=-1\)，配对 \(x,-x\) 得 \(E(z)=B_{1,\chi}\)。置换 \(x\mapsto[2x]_p\) 得 \(T(z)=(2z^{202}-1)E(z)\)。整数求和与奇偶计数分别求这两个多项式，并逐个系数核对该等式。[同一恒等式的推导](FERMAT_SEVENTH_PRIME_ABOVE_THE_HHO_TABLE.md#1-利用整数周期计算两个-cm-子域的精确相对类数)

对上述四个 \(b\)，\(336/b\) 为奇数。将 \(E\) 模 \(X^{b/2}+1\) 折叠成 \(E_b\)。这些由素导子给出的真 CM 子域只有两个单位根，Hasse 单位指数为一。经典相对类数公式给
\[
 h^-(K_b)=|\operatorname{Res}(X^{b/2}+1,E_b)|/2^{b/2-1}.
\]
每次在整数上各求一次多项式结式与乘 \(E_b\) 的整矩阵行列式，核对相等后再精确除法。特别有 \(h^-(K_{16})=58935021161008509581373456076513\)。[Louboutin–Munsch 的素导子类数公式](https://arxiv.org/pdf/2205.01024#page=2) · [Louboutin 的 \(L(0,\chi)\) 类数计算](https://www.cambridge.org/core/journals/nagoya-mathematical-journal/article/computation-of-l0-and-of-relative-class-numbers-of-cmfields/C0DC557393DB837B785975F56308DF3A)

取 \(z=5^{nt}\bmod p\)，其中 \(1\le t<336\) 为奇数，令 \(k=nt+1\)。以二为乘数的 Voronoi 同余给 \(T(z)=(2^k-1)B_k/k\bmod p\)。逐项检验 \(2^k-1\ne0\bmod p\)，故 \(B_k=kE(z)\bmod p\)。最大子域的相对类数素于 \(p\)，这 168 个不同权全部非零；还用 FLINT 的单指标算法逐项比对。独立周期、四个类数及单指标比对合计 40.494 秒。[Voronoi 同余](https://arxiv.org/pdf/1605.02398#page=4) · [复算入口](verify_eighth_prime_beyond_hho.py)

## 2. 全部 \(1073741927\) 个偶权的计算方法

对 \(y=5^i\bmod p\) 及 \(x=[y/5]_p\)，定义 \(w(y)=(2\lfloor5x/p\rfloor-4)y\)。\(w(-y)=w(y)\)。用乘数 5 时，每个有效权 \(k=2\ell+2,\ 0\le\ell<M-1\) 都有
\[
 F_\ell=\sum_{i=0}^{M-1} w(5^i)\,25^{i\ell}
       =(5^k-1)B_k/k\bmod p .
\]
最后一个频率为 \(q_p(5)=1597625931\)。取 \(i=21nr+8ns+168h\bmod M\)，其中 \(r,s,h\) 分别模 \(8,21,n\)。三因子两两互素，所以这给全部下标的双射。对 168 行各作长度 \(n\) 的 Bluestein 变换，以模 \(p\) 多项式乘法计算，逐行以直接和核对零频。第一次依次作 21 阶和 8 阶变换，并以 \(j=0,1,7\) 核
\[
 \sum_{\ell=0}^{M-1} F_\ell25^{-j\ell}=M w(5^j).
\]
第二次将行按 \(21r+8s\bmod168\) 排列，直接作 168 阶矩阵变换。底数 \(2^{16}\) 的拆分使每个整内积均小于 \(168\cdot131070^2<2^{42}\)。以两个频率余数 \(\ell\bmod168,\ell\bmod n\) 通过中国剩余定理还原指标。用 \(k/(5^k-1)\) 还原伯努利余数，按小端 32 位字存储。[三轴变换与末频证明](FERMAT_THIRD_PRIME_ABOVE_THE_HHO_TABLE.md) · [整内积与直接短轴变换](verify_seventh_prime_beyond_hho.py)

此文件的零起点字序号是 \(168(\ell\bmod n)+(\ell\bmod168)\)。最后一字用 \(p\) 表示被舍弃的末频。取 \(P_p(X)=\sum_{k=0}^{p-3}(k+1)B_kX^k\)，另核 \(P_p(2)=-4\) 及 \(P_p(1/d)=-2d\sum_{j=1}^{d-1}j^{-2}-2/d\)（\(d=1,2,3,5\)）。对 \(37,691,2017\) 的小素数试例，两种短轴变换与三角递推逐权相符，零权集合依次为 \(\{32\},\{12,200\},\{1204\}\)。[五个校验式的证明](FERMAT_FOURTH_PRIME_ABOVE_THE_HHO_TABLE.md#2-提升界和相互独立的核对)

## 3. 用底数二独立重算十组指标

第二节的两种方法共用第一次生成的长轴文件。本节从整数的奇偶性重新生成输入，并颠倒长、短轴的次序。在 \(y=5^i\bmod p\) 的最小正代表上置 \(\epsilon(y)=1\)（奇）或 \(-1\)（偶），于是 \(w_2(y)=\epsilon(y)y\) 是 Voronoi 的底数二权。取 \(i=nu+168h\)，先将 \(u\bmod168\) 按模 8 的剩余聚合，再对这八项作短变换，便给出频率 \(\ell\bmod168=21j,\ 0\le j<8\) 的短轴贡献。对固定 \(j\) 再作完整的 \(n\) 阶长变换。设 \(R=5^{336}\bmod p\)。所用的循环卷积恒等式为
\[
 R^{ht}=R^{h(h+1)/2}\,R^{t(t-1)/2}\,R^{-(t-h)(t-h-1)/2}.
\]
由于 \(n\) 为奇数，三个三角数指数给模 \(n\) 的函数。每个频率所得 \(F^{(2)}_\ell\) 应满足 \(kF^{(2)}_\ell=(2^k-1)B_k\bmod p\)。2 在 \(\mathbf F_p^\times\) 的阶为 \(M\)，检验 \(2^M=1\) 及 \(2^{M/q}\ne1,\ q=2,3,7,n\) 即可。有效范围内唯一可能使 \(2^k-1=0\) 的 \(k=M\) 对应 \(\ell\bmod168=83\)。八组频率亦避开无效末频的剩余类 167，因此这个检验对所选 \(8n=51130568\) 个权逐个确定 \(B_k\)。较小的 \(p=691\) 试例在这一步重新检出不规则权 12。[独立的底数二实现](verify_eighth_prime_base_two_slices.py)

八组频率的独立计算用时 32.989 秒，与完整余数文件逐项比对用时 4.046 秒，全部相等且无零项。又将 \(u\) 按模三聚合，独立重算 \(\ell\bmod168=0,56,112\) 三组，同样避开剩余类 83 和 167。计算及文件比对分别用时 16.146 和 2.373 秒，\(19173963\) 项中只有 \(k=1378660866\) 为零，属于余数类 56。两批仅重叠余数类零，故累计有 \(10n=63913210\) 个不同权经由底数二与底数五独立计算。[八组的指纹及逐项比较](eighth_prime_hho_base_two_slices.json) · [三组的指纹与独立零权](eighth_prime_hho_base_two_thirds.json)

## 4. 实际零权、单位判据与区间端点【本稿计算】

第一遍覆盖 \(1073741927\) 个有效偶权，唯一的零权为 \(k=1378660866\)。168 次长变换用时 429.8 秒；连同两条短轴、全谱反演与单指标核对共 596.877 秒。三处反演分别为 \(0,10,156250\)，末频为 \(1597625931\)。全部 \(F_\ell<12\) 的权与预设权合计 13 项，均以 FLINT 单项 Bernoulli 函数独立复算，零项亦吻合。[第一遍的原始清单](eighth_prime_hho_bernoulli_certificate.json)

第二遍的直接 168 阶变换及完整余数导出耗时 179.947 秒，仍只得上述零项。实测 \(P_p(2)=2147483853\)，四个 \(P_p(1/d)\) 分别为 \(2147483855,2147483852,357913968,220713604\)。将 4294967712 字节的完整文件再读一遍，按字重新辨认所有零项和唯一末频标记，用时 3.755 秒。唯一零字的零起点字序号为 917126336；SHA-256 为下列值。[第二遍完整数据及指纹](eighth_prime_hho_reconstruction.json)

~~~text
651c27862d8a7a62981a040c92877fab2a0f673cf04aa97a8a2bdb14df351c16
~~~

取 \(\ell=10p+1=21474838571,\ \xi=1024,\ w=\ell-32=21474838539\)。模幂给 \(w^2=\xi,\ w^p=\xi^p=1\bmod\ell\)。由于 \(\gcd(\xi-1,\ell)=1\)，\(\ell\) 的每个素因子均为 \(1\bmod p\)，加上 \(\ell<p^2-p\) 即得 \(\ell\) 为素数。对 \(b=1,\ldots,M\) 写 \(E_b\) 为 \(b^{-k}\bmod p\) 的最小正代表，所有乘积在 \(\mathbf F_\ell^\times\) 内计算。两种归一的关系和分母的处理见第三颗指数的证明。[正弦乘积的归一](FERMAT_THIRD_PRIME_ABOVE_THE_HHO_TABLE.md#3-唯一零项与共同辅助素本稿计算)

| 乘积 | 值 | 十次幂 |
|---|---:|---:|
| \(Q_k=\prod_{b=1}^M(w^b-w^{-b})^{E_b}\) | 6133890462 | 5199366826 |
| \(U_k=\prod_{b=1}^M(2-\xi^b-\xi^{-b})^{E_b}\) | 11747061600 | 12264123438 |
| \(U_k\) 在 \(\xi\mapsto\xi^3\) 下的像 | 10987432142 | 9776228465 |

\((Q_k^{10})^2=U_k^{10}\bmod\ell\)。第三行按原根 \(5^5\) 重排，所得符号等于 \((U_k^{10})^{971152460}\)，其中 \(971152460=3^k\bmod p\)。三次全长乘积共 7.037 秒，另一次完整运行重得同值。唯一不规则权的 \(Q_k^{10}\ne1\bmod\ell\)，Lehmer–Lehmer–Vandiver 定理遂排除两种情形。[Lehmer–Lehmer–Vandiver 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC527932/) · [Johnson，第 2 节](https://doi.org/10.1090/S0025-5718-1975-0376606-9) · [分块读数及复算](eighth_prime_hho_unit_certificate.json)

在 \(p\) 与 \(2147483867\) 之间，四个奇整数 \(p+2,p+4,p+6,p+8\) 分别被 \(3,191,7,3\) 整除；试除至平方根确认 \(2147483867\) 是下一素数。由奇素因子或指数四的归约，得页首连续区间。HHO 表内使用已发表的类群与不规则权及项目已有区间证明，表外前七颗各有独立证书。历史 LLV 程序归属的条件保持见原专题。[HHO 区间证明](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) · [表内后段的归属条件](FERMAT_HHO_LEAST_AUXILIARY_PRIME_AND_HART_IMPLEMENTATION.md) · [第七颗及先前端点](FERMAT_SEVENTH_PRIME_ABOVE_THE_HHO_TABLE.md)

## 复算

以下从项目根目录执行。工作目录需容纳长轴矩阵、完整伯努利表及底数二的中间数组。前三条依次计算全谱、导出余数表、重求四个类数并从余数表核对 168 个权。接着用底数二独立核对两族频率，再复读全表指纹，最后复算 LLV 单位符号。

~~~text
python research/verify_eighth_prime_beyond_hho.py --small --full --cache E:/Codex-Temp/fermat-voronoi-hho8 --output research/eighth_prime_hho_bernoulli_certificate.json
python research/verify_eighth_prime_beyond_hho.py --reconstruct --cache E:/Codex-Temp/fermat-voronoi-hho8 --output research/eighth_prime_hho_reconstruction.json
python research/verify_eighth_prime_beyond_hho.py --period-certificate research/eighth_prime_hho_period_certificate.json --array E:/Codex-Temp/fermat-voronoi-hho8/bernoulli-2147483857-crt.u32
python research/verify_eighth_prime_base_two_slices.py --small --compute --compare --cache E:/Codex-Temp/fermat-voronoi-hho8 --output research/eighth_prime_hho_base_two_slices.json
python research/verify_eighth_prime_base_two_slices.py --order 3 --compute --compare --cache E:/Codex-Temp/fermat-voronoi-hho8 --output research/eighth_prime_hho_base_two_thirds.json
python research/verify_eighth_prime_beyond_hho.py --reconstruction-certificate research/eighth_prime_hho_reconstruction.json --cache E:/Codex-Temp/fermat-voronoi-hho8
python research/verify_common_llv_symbols_beyond_hho.py research/eighth_prime_hho_bernoulli_certificate.json --output research/eighth_prime_hho_unit_certificate.json
~~~
