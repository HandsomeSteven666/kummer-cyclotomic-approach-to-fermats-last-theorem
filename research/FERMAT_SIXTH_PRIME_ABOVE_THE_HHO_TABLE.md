# 表外第六个素指数 \(2147483783\) 的安全素数变换

**定理【本稿计算，使用库默尔正则素数定理】。** \(2147483783\) 是正则素数，故该指数的费马方程在第一、第二情形均无非平凡整数解。结合第五颗及此前各指数的证明，得到连续区间 \(2<n<2147483813\)。[库默尔原文](https://doi.org/10.1515/crll.1850.40.130) · [全表结果与校验值](sixth_prime_hho_bernoulli_certificate.json)

设 \(p=2147483783=2q+1,\ q=1073741891,\ N=q-1=2^{30}+66\)。将 \(N=2\cdot5\cdot13\cdot23\cdot359111\) 分解，对各素因子 \(s\) 依次求 \(6^{N/s}\bmod q\)，得 \(1073741890,438856149,789812591,241180154,629026059\)。每个值减一都与 \(q\) 互素，且 \(6^N\equiv1\bmod q\)，所以 \(q\) 为素数，\(z=6\) 是模 \(q\) 原根。又 \(5^q\equiv-1\bmod p,\ 5^2\equiv25\bmod p,\ \gcd(24,p)=1\)，故 \(p\) 为素数，\(5\) 是模 \(p\) 原根。\(2^q=1\bmod p\)，因 \(q\) 为奇素数，\(2\) 在模 \(p\) 下的阶为 \(q\)。因此对 \(2\le k\le p-3\) 的每个偶数均可除以 \(2^k-1\)。\(q_p(2)=624359397\bmod p\)，由 Wieferich 定理已可排除指数 \(p\) 的第一情形。[第五个表外素数及已有区间](FERMAT_FIFTH_PRIME_ABOVE_THE_HHO_TABLE.md) · [Wieferich 原文](https://doi.org/10.1515/crll.1909.136.293)

## 1. 安全素数的单行 Voronoi–Rader 变换【本稿推导】

记 \(\epsilon(x)\) 为最小正剩余的奇偶符号，奇数为 \(1\)，偶数为 \(-1\)。对 \(j=k-1\) 及上述偶权，Voronoi 恒等式给出
\[
 b_j=\frac{(2^k-1)B_k}{k}
 =\frac12\sum_{x=1}^{p-1}\epsilon(x)x^j\pmod p .
\]
末项 \(j=p-2\) 仅以右端定义，等于 \(q_p(2)\)。因为 \(p\equiv3\bmod4\)，每对 \(\{x,-x\}\) 恰有一个平方元，且 \(\epsilon(-x)(-x)^j=\epsilon(x)x^j\)。平方元由 \(2\) 生成。故
\[
 b_j=\sum_{u\bmod q}\epsilon(2^u)\,2^{ua},\qquad a=j\bmod q.
\]
每个 \(a\in\{0,\ldots,q-1\}\) 对应唯一的奇数 \(j\in[1,p-2]\)，当 \(a\) 为奇数时 \(j=a\)，当 \(a\) 为偶数时 \(j=a+q\)。对 \(a=0\) 直接求全行之和。对 \(a=z^h\bmod q\)，置
\[
 A_r=\epsilon(2^{z^{-r}}),\quad V_r=\operatorname{center}_p(2^{z^r}),\quad
 C_h=\sum_{r\bmod N} A_r V_{h-r}.
\]
替换 \(u=z^{-r}\)，得到 \(b_j\equiv1+C_h\bmod p\)。输入仅需迭代 \(x\mapsto x^6\bmod p\)。此推导也适用于 \(p=2q+1\) 的其他安全素数 \(p>7\)，其中平方子群的生成元统一取 \((\frac2p)2\bmod p\)。[Voronoi 同余及末频的证明](FERMAT_THIRD_PRIME_ABOVE_THE_HHO_TABLE.md#1-从整数乘法的进位得到全部偶权) · [符号行与全权恢复](sixth_prime_rader_io.cpp)

## 2. 两个长度 \(2^{30}\) 的卷积和 131 个尾项【本稿推导】

令 \(m=2^{30}\)，把 \(A,V\) 视为次数小于 \(N=m+66\) 的整系数多项式，写 \(T=AV\)。全部 \(T_j\) 仅可能分布在 \(0\le j\le2m+130\)。分别求
\[
 U=T\bmod(X^m-1),\qquad W=T\bmod(X^m+1).
\]
取辅助素数 \(Q=2^{64}-2^{32}+1\) 及模 \(Q\) 的原根 \(7\)。对后一乘积取 \(s=7^{(Q-1)/(2m)}\)，有 \(s^m=-1\)。将模 \(X^m+1\) 的两个输入的第 \(j\) 项乘以 \(s^j\)，做长 \(m\) 的循环乘积，再除以 \(s^j\)，即得 \(W_j\bmod Q\)。两遍都只需 \(32768\times32768\) 分块的精确有限域变换。[模乘、原根证书和正逆变换](second_prime_goldilocks_ntt.py)

每个 \(i\in[0,N-1]\) 在一个模 \(m\) 的输出下标处至多配两个卷积项，故
\[
 |U_j|,\ |W_j|\le 2N\lfloor p/2\rfloor
 =2305843294829027980<Q/2 .
\]
中心提升给出精确整数。约定越界的 \(T_i=0\)，对 \(0\le j<m\) 有
\[
  (U_j+W_j)/2=T_j+T_{j+2m},\qquad
  (U_j-W_j)/2=T_{j+m}.
\]
对 \(0\le t\le130\)，从两侧各取末 131 项作短点积，独立求 \(T_{2m+t}\)。由此还原全部普通乘积，再按 \(X^N-1\) 折回，就得到 \(C_h\)。计算对每个 \(j\) 检验 \(U_j,W_j\) 同奇偶，且对 \(h=0,N/2,N-1\) 的每项 \(C_h\) 另用 \(N\) 项整数点积复核。由于 \(N=q-1\)，还可在另一个有限域 \(\mathbb F_q\) 中对原始输入及整数卷积逐项求值。取 \(t=z,z^2,z^{-1}\)，均有 \(t^N=1\)，故应满足 \(A(t)V(t)=C(t)\)。尾项的第二份计算直接以 \(z^{\pm r}\bmod q\) 与底数 \(2\) 的模幂重新生成两个输入的末 131 项。[完整计算与尾项恢复](verify_sixth_prime_beyond_hho.py)

在 \(h=0\) 处还可直接预测整数卷积。加回 \(1\) 时，\(1+C_0\) 恰是平方子群上 \(\epsilon(x)\operatorname{center}_p(x)\) 之和。该函数在 \(\{x,-x\}\) 上不变，于是
\[
 1+C_0=\sum_{y=1}^q(-1)^{y+1}y=(q+1)/2 .
\]
因此 \(C_0=536870945\) 是整系数等式。

## 3. 二次域类数对中间权的独立预报

令 \(\chi=(\tfrac{\cdot}{p})\)。由于每个平方元恰出现一次，零频的整数和为
\[
 b_q^{\rm int}=\tfrac12\sum_{a=1}^{p-1}\epsilon(a)\chi(a)
 =-\chi(2)\sum_{a=1}^q\chi(a).
\]
设 \(S=\sum_{a=1}^{p-1}a\chi(a)\)、\(H=\sum_{a=1}^q\chi(a)\)。置换 \(a\mapsto[2a]_p\) 给 \(S=\chi(2)(2S+pH)\)。Dirichlet 类数公式 \(S=-p h(-p)\) 遂给出 \(b_q^{\rm int}=-\chi(2)(2-\chi(2))h(-p)\)。等价地 \(2B_{q+1}\equiv-h(-p)\bmod p\)。[二次特征类数公式在本项目中的推导](FIRST_CASE_EVEN_RESIDUE_SYMBOLS_AND_SUPPORT.md) · [Ônishi 对这一经典同余的记录](https://www.jstage.jst.go.jp/article/iis/16/1/16_1_71/_pdf)

对基本判别式 \(-p\)，逐个取 \(1\le b\le\lfloor\sqrt{p/3}\rfloor\) 的奇数，并取 \((b^2+p)/4\) 的正因子 \(a\) 满足 \(b\le a\le\sqrt{(b^2+p)/4}\)。写 \(c=(b^2+p)/(4a)\)。每组分别给出二次型 \((a,b,c),(a,-b,c)\)，仅在 \(a=b\) 或 \(a=c\) 时取正号。这遍历了每个约化型恰一次，共计 \(35121\) 个类。于是得到两个可在全筛前确定的数值
\[
  b_q^{\rm int}=-35121,\qquad B_{1073741892}\equiv1073724331\bmod p .
\]

在小素数 \(47,167,563,587\) 上，完整变换的每个有效权已与有限域三角递推和 FLINT 单指标算法分别对照，零权集合依次为 \(\varnothing,\varnothing,\varnothing,\{90,92\}\)。另以四个频谱反演、HHO 的 \(P_p(2)=-4\) 及四个 \(P_p(1/d)\) 核对全部 Bernoulli 余数，其中 \(P_p(X)=\sum_{k=0}^{p-3}(k+1)B_kX^k,\ d=1,2,3,5\)。[全表恒等式及其证明](FERMAT_FOURTH_PRIME_ABOVE_THE_HHO_TABLE.md#2-提升界和相互独立的核对)

## 4. 全谱、独立复读及费马方程【本稿计算】

全部 \(1073741890\) 个有效偶权均给出非零 Bernoulli 余数。第一遍从整数卷积恢复全部 \(B_k\)，按 \(y=1,2,3,5\) 计算四个频谱逆和，依次为 \(449382494,1972506881,1348147483,99428689\)。五项 Bernoulli 全表校验的结果为 \(P_p(2)=2147483779\) 及
\[
 (P_p(1),P_p(1/2),P_p(1/3),P_p(1/5))
 =(2147483781,2147483778,1789569811,495114302).
\]
八个固定或被筛选的单指标又由 FLINT 单独核过。实际零频整数和为 \(-35121\)，与二次型给出的整数完全相等。三个直接整数点积为 \(536870945,10452427931257,-47753862586171\)。在 \(\mathbb F_q\) 的 \(6,36,178956982\) 三点，将两个输入各自求值后相乘，再与完整整数卷积求值比较，依次得到同一余数 \(818272176,1066043716,302105856\)。[全部原始数值及卷积指纹](sixth_prime_hho_bernoulli_certificate.json)

第二遍从整卷积以不同的批次重新还原全部 \(B_k\)，写成 4294967564 字节的文件，再逐字复读。由 Rader 下标反求权，所得零权集合仍为空。文件按小端无符号 32 位整数排列，从零计数。对 \(0\le h<N,\ h\ne N/2\)，其第 \(h\) 个字是 \(a=z^h\bmod q\) 对应的 \(B_{j+1}\bmod p\)。第 \(N/2\) 个字用 \(p\) 单独标记应省略的 \(j=p-2\)，第 \(N\) 个字存放 \(B_{q+1}\)。文件名为 \(\texttt{bernoulli-rader.u32}\)，全文件 SHA-256 为

~~~text
14b896bd035f561c4b7364a2d3d85aac315627d30e05ff6677f4f971cf98ede2
~~~

实际计时中，正、负循环乘积用时 278.995 与 322.620 秒，尾项恢复与折回用时 50.046 秒。计入输入生成、两遍求值、整数点积及指纹核对，证书中八个计时段合计 771.967 秒。重新计算时用有至少 64 GiB 可用空间的工作盘保存中间量及余数表，工作目录由 \(\texttt{--cache}\) 指定。[全表导出、逐字复读及整数复算入口](verify_sixth_prime_beyond_hho.py)

由正则判据及库默尔定理，指数 \(p\) 两种情形均被排除。其后从 \(2147483785\) 至 \(2147483811\) 的十四个奇数，按顺序各有素因子
\[
5,\ 3,\ 11,\ 359,\ 3,\ 5,\ 19,\ 3,\ 31,\ 23,\ 3,\ 7,\ 17,\ 3 .
\]
下一素数 \(2147483813\) 可试除至平方根核实。结合已处理的各奇素指数和指数四的下降，得到页首严格区间。在 \(p<2^{31}\) 的部分沿用项目的 HHO 数据加几何证明，另走经典单位判据时，HHO 后段原始运行与公开实现的归属条件见既有专题。[HHO 区间的证明](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) · [HHO 后段的计算归属条件](FERMAT_HHO_LEAST_AUXILIARY_PRIME_AND_HART_IMPLEMENTATION.md)

从项目根目录可用以下命令复算。第一条重做小素数及全尺寸计算，第二条从紧凑证书单独检查固定权、类数和校验恒等式。

~~~text
python research/verify_sixth_prime_beyond_hho.py --small --full --cache E:/Codex-Temp/fermat-rader-hho6-replay --output research/sixth_prime_hho_bernoulli_certificate.json
python research/verify_sixth_prime_beyond_hho.py --certificate research/sixth_prime_hho_bernoulli_certificate.json
~~~

本节所用的两个经典定理另有公开的 Lean 表述。Bernoulli 指标的端点可与正则性判据逐项对照，正则素数的两种情形可与独立的形式化项目对照。本稿的特定指数大表采用上文的整数计算证书。[KummerCriterion 中的正则性判据](https://github.com/riccardobrasca/KummerCriterion) · [flt-regular 的正则素指数定理](https://github.com/leanprover-community/flt-regular)
