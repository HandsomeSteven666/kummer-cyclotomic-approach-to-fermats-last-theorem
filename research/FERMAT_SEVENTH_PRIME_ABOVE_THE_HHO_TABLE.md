# 表外第七个素指数 \(2147483813\) 的周期类数与 Bernoulli 全谱

**定理【本稿计算，应用库默尔正则素数定理】。** \(2147483813\) 是正则素数。费马方程在此指数的两种情形均无非平凡整数解。结合此前各指数，连续区间为 \(2<N<2147483857\)。[库默尔原文](https://doi.org/10.1515/crll.1850.40.130) · [全筛证书](seventh_prime_hho_bernoulli_certificate.json) · [第二遍的全表及其指纹](seventh_prime_hho_reconstruction.json)

置 \(p=2147483813\)、\(n=12485371\)、\(M=(p-1)/2=86n\)。\(p-1=4\cdot43\cdot n\)，其中 \(n\) 为素数。对 \(s=2,43,n\)，三个 \(2^{(p-1)/s}\bmod p\) 依次为 \(2147483812,276311028,1589597492\)。每项减一均与 \(p\) 互素，且 \(2^{p-1}\equiv1\bmod p\)，故 \(p\) 为素数、\(2\) 为原根。\(q_p(2)=1785043116\bmod p\)，Wieferich 定理已排除第一情形。[Wieferich 原文](https://doi.org/10.1515/crll.1909.136.293) · [前一表外指数的证明](FERMAT_SIXTH_PRIME_ABOVE_THE_HHO_TABLE.md)

## 1. 利用整数周期计算两个 CM 子域的精确相对类数

**命题【经典相对类数公式，本稿的整数计算】。** 令 \(K_f\subset\mathbf Q(\zeta_p)\) 是次数为 \(f\) 的子域。则
\[
 h^-(K_4)=80434705,\qquad h^-(K_{172})\equiv385818724\pmod p.
\]
后一个相对类数是证书所列的 333 位正整数。两次计算均可在全部 Bernoulli 数求出前完成。其结式还通过整数矩阵独立核过。该矩阵的第 \(j\) 列为 \(X^jE(X)\bmod(X^{86}+1)\) 的系数，采用 Bareiss 整数消元逐步检验除法余数为零，所得行列式与结式完全相等。[整数系数、完整类数及逐特征证书](seventh_prime_hho_subfield_certificate.json)

取 \(f=172,d=f/2=86\)、\(H=\langle2^f\rangle\)。\(H\) 的阶 \(n\) 为奇数，\(2^{dn}=-1\)，故 \(-2^rH=2^{r+d}H\)。记 \([x]_p\) 为最小正剩余，\(Y_r=\sum_{x\in2^rH}[x]_p\)，\(T_r=\sum_{x\in2^rH}\epsilon(x)\)，其中奇代表的符号为 \(1\)，偶代表为 \(-1\)。几何级数给 \(p\mid Y_r\)。在 \(\mathbf Z[X]/(X^d+1)\) 中置
\[
 E(X)=\sum_{r=0}^{d-1}(2Y_r/p-n)X^r,\qquad
 T(X)=\sum_{r=0}^{d-1}T_rX^r .
\]
对任意 \(z^d=-1\)，取特征 \(\chi(2)=z\)。将 \(2^rH\) 与相反数的陪集配对，即得
\[
 E(z)=B_{1,\chi}=\frac1p\sum_{x=1}^{p-1}x\chi(x),\qquad
 T(z)=\tfrac12\sum_{x=1}^{p-1}\epsilon(x)\chi(x).
\]
写 \(U=\sum x\chi(x)\)，\(H_0=\sum_{x=1}^{M}\chi(x)\)。置换 \(x\mapsto[2x]_p\) 得 \(U=z(2U+pH_0)\)，另有 \(T(z)=-zH_0\)。故 \(T(z)=(2z-1)E(z)\)。实算分别从奇偶计数、从代表的整数总和得到这两个多项式，然后逐系数验证 \(T=(2X-1)E\bmod(X^d+1)\)。

经典相对类数公式在这里给出
\[
 h^-(K_f)=\frac{|\operatorname{Res}(X^d+1,E(X))|}{2^{d-1}} .
\]
事实上，\(K_f\) 为真子域，单位根只有 \(\pm1\)。Hasse 单位指数为一。否则存在满足 \(u/\bar u=-1\) 的单位，\(K_f/K_f^+\) 由实单位 \(u^2\) 的平方根生成，故不可能在奇素 \(p\) 分歧，而该处原本全分歧。将这两个因子代入经典的 \(h^-=Q_Kw_K\prod_{\chi\ {\rm odd}}(-B_{1,\chi}/2)\)，即得上式。取 \(z=i\) 又得 \(E(i)=-3949-12053i\)，其绝对范数的一半是上述四次子域相对类数。[Louboutin 对 \(L(0,\chi)\) 与相对类数的计算](https://www.cambridge.org/core/journals/nagoya-mathematical-journal/article/computation-of-l0-and-of-relative-class-numbers-of-cmfields/C0DC557393DB837B785975F56308DF3A) · [Louboutin–Munsch，素导子子域的公式 (2)](https://arxiv.org/pdf/2205.01024#page=2)

取 \(z=2^{nt}\bmod p,\ t=1,3,\ldots,171\)，则 \(z^{86}=-1\)。Voronoi 同余给 \(T(z)=(2^k-1)B_k/k,\ k=nt+1\)。\(2z-1\) 与 \(2^k-1\) 均非零，且 \(X^{86}+1\) 在 \(\mathbf F_p\) 上完全分裂为不同的一次因子。因此 \(p\nmid h^-(K_{172})\) 恰好排除这 86 个不规则权。整数周期及相对类数计算用时 8.661 秒，再用 FLINT 对 86 个权逐项复核，总用时 24.915 秒。其余权的第二情形需要额外输入。\(p\) 超过 HHO 发表的全部素数范围，第二情形的已发表坐标高度下界也需配合独立的上界。[周期及结式复算](verify_seventh_prime_period_subfields.py) · [HHO 的计算范围](https://arxiv.org/pdf/1605.02398#page=1) · [Mihăilescu–Rassias 的第二情形下界](https://arxiv.org/pdf/2108.08580#page=1)

## 2. 两种短轴变换与完整余数表

沿用整数乘法进位给出的 Voronoi 同余。对 \(y\ne0\bmod p\)，置 \(x=[y/2]_p\) 与 \(w(y)=(2\lfloor2x/p\rfloor-1)y\in\mathbf F_p\)，于是 \(w(-y)=w(y)\)。对 \(\ell=0,\ldots,M-2\)，\(k=2\ell+2\)，有
\[
 F_\ell=\sum_{i=0}^{M-1}w(2^i)4^{i\ell}=(2^k-1)B_k/k\bmod p .
\]
末项 \(\ell=M-1\) 由右端的傅里叶和定义，须等于 \(q_p(2)\)。取
\[
 i=43nr+2ns+86h,\qquad r\bmod2,\ s\bmod43,\ h\bmod n .
\]
这是模 \(M\) 的双射。每条长轴以 Bluestein 变换化为模 \(p\) 的整系数多项式乘积，用长度 \(n\) 的循环折叠取得该行的所有频率，各行的第零项须等于该行输入的直接和。第一遍对短轴依次做 43 阶与 2 阶变换；在三处原始下标 \(0,1,7\) 核对所有频率的反演。[通用 Voronoi 变换及末频证明](FERMAT_THIRD_PRIME_ABOVE_THE_HHO_TABLE.md) · [分轴全筛入口](verify_third_prime_beyond_hho.py)

第二遍重新读长轴，按 \(u=43r+2s\bmod86\) 排列各行，直接使用矩阵 \(((4^n)^{uv})_{u,v\bmod86}\)。行号 \(u\) 遍历所有模 86 的剩余类，列号 \(v\) 是 \(\ell\bmod86\)。再以 \(\ell\bmod n\) 和 \(v\) 经中国剩余定理恢复 \(\ell\)。两种矩阵乘法均将输入拆成 16 位整数，最长内积严格小于 \(86(2\cdot65535)^2<2^{41}\)。将每个 \(F_\ell\) 乘 \(k/(2^k-1)\) 后以小端无符号 32 位字写出。有效权 \(k\) 的零起点文件字序号为
\[
 86\bigl((k-2)/2\bmod n\bigr)+\bigl((k-2)/2\bmod86\bigr).
\]
最后一个字用数值 \(p\) 标记省略的末频。对 \(P_p(X)=\sum_{k=0}^{p-3}(k+1)B_k X^k\)，核 \(P_p(2)=-4\) 及 \(P_p(1/d)=-2d\sum_{i=1}^{d-1}i^{-2}-2/d,\ d=1,2,3,5\)。\(p=37,691,2017\) 三个小素数的全部权还逐项与三角递推、FLINT 及逐字节复读比较，分别检出 \(\{32\},\{12,200\},\{1204\}\)。[五个全表恒等式的证明](FERMAT_FOURTH_PRIME_ABOVE_THE_HHO_TABLE.md#2-提升界和相互独立的核对) · [直接 86 阶变换、余数表和验证](verify_seventh_prime_beyond_hho.py)

## 3. 完整数值与区间端点【本稿计算】

两种短轴计算均覆盖 \(1073741905\) 个有效偶权，得到的零权集合均为空。第一遍三处反演为 \(1073741906,1,64\)，末频为 \(1785043116\)。11 个固定或按缩放值筛出的指标经 FLINT 单独核对。86 条长轴计算用时 430.9 秒，连同第一遍短轴和单指标核对共 593.233 秒。[第一遍的完整清单](seventh_prime_hho_bernoulli_certificate.json)

直接 86 阶变换及全部余数导出用时 176.021 秒，与第一遍的短轴阶段并行。实测 \(P_p(2)=2147483809\)，四个 \(P_p(1/d)\) 依次为 \(2147483811,2147483808,1789569836,1389899231\)。全表有 4294967624 字节，随后用 3.895 秒逐字复读、重新检索全部零项并计算 SHA-256。第 1 节从整数周期单独计算的 86 项也从此文件逐项读回相符。[全表的大小、校验值及指纹证书](seventh_prime_hho_reconstruction.json)

~~~text
57ae3cffe09d7149d7ddf5a9e3652ff3701e18afd245b5add034a1e5555d8cfa
~~~

所有有效 Bernoulli 分子均素于 \(p\)，库默尔正则素数定理于是排除两种情形。随后从 \(2147483815\) 至 \(2147483855\) 的二十一个奇整数依次有素因子
\[
 5,3,13,7,3,5,11197,3,2207,11,3,157,53,3,17,5,3,7,73,3,5 .
\]
试除至平方根确认下一素数为 \(2147483857\)。结合指数四和此前各个奇素指数的结果，得到页首区间。表内部分沿用 HHO 已发表类群与不规则指标数据及本项目的几何论证。经典小辅助素路线对 HHO 后段数据的归属条件见既有专题。[表内两种费马情形](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) · [历史计算的归属条件](FERMAT_HHO_LEAST_AUXILIARY_PRIME_AND_HART_IMPLEMENTATION.md)

从项目根目录运行下列命令可分别复算两遍完整变换和独立子域结果。工作盘应能同时保存长轴矩阵与全余数表。

~~~text
python research/verify_seventh_prime_beyond_hho.py --small --full --cache E:/Codex-Temp/fermat-voronoi-hho7 --output research/seventh_prime_hho_bernoulli_certificate.json
python research/verify_seventh_prime_beyond_hho.py --reconstruct-existing --cache E:/Codex-Temp/fermat-voronoi-hho7 --output research/seventh_prime_hho_reconstruction.json
python research/verify_seventh_prime_period_subfields.py --small --full --output research/seventh_prime_hho_subfield_certificate.json
python research/verify_seventh_prime_period_subfields.py --certificate research/seventh_prime_hho_subfield_certificate.json --array E:/Codex-Temp/fermat-voronoi-hho7/bernoulli-2147483813-crt.u32
~~~
