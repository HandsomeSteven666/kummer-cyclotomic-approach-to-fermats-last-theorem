# HHO 区间的最小分裂素与 Hart 的圆分单位检验

**定理 1【本稿穷尽计算】。** 设 \(163\,577\,856\le p<2^{31}\) 为素数，令 \(q\) 为满足 \(q\equiv1\bmod p\) 的最小素数，\(e=(q-1)/p\)。在区间内全部 \(95\,933\,734\) 颗素数上，
\[
       e\le418,\qquad 2^e\not\equiv1\bmod q .
\]
最大值首次出现在 \(p=2\,140\,833\,967\)，此时 \(q=894\,868\,598\,207\)，且 \(2^{418}\equiv697\,993\,046\,751\bmod q\)。特别是 \(\ell=q<p^2-p\)，且 2 可作为 Lehmer–Lehmer–Vandiver 判据中的底数。[八个区段的完整输出](hho_least_split_prime_and_base_two.json) · [确定性筛](second_case_least_split_prime_scan.cpp)

**推论 2【经典定理与发表计算的对接】。** 如果 HHO 论文第 7 节所报告的 \(V_{p,k}\) 非平凡值采用第一作者 Hart 公开实现的模数和归一，则在每个 \(p<2^{31}\) 上，库默尔正则判据或 Lehmer–Lehmer–Vandiver 小辅助素判据已排除两种情形。这里新核验的是强于 \(q<p^2-p\) 的统一小界、每个辅助根的本原性，以及与经典判据的归一关系。论文和作者的软件是两份独立可读的材料，下面说明两者对应的依据和复核边界。[HHO 第 7 节](https://arxiv.org/pdf/1605.02398#page=13) · [Hart 的固定版本](https://github.com/wbhart/vandiver/tree/5f0bb77c35a4ac0d847491e17275f89298587415) · [Johnson 第 2 节所述经典判据](https://doi.org/10.1090/S0025-5718-1975-0376606-9)

## 1. 全区间整数筛

在八个相接的半开区段，以试除取得至区段上界平方根的基素数，再以 Eratosthenes 筛标记全部合数。对每个奇素数 \(p\)，递增偶数 \(e\) 至首个素数 \(q=ep+1\)。上限预设为 \(1024<p-1\)。先试小素数，然后检验 \(u=a^e\) 对基 \(a\in\{2,3,5,7,11,13\}\) 满足的同余。若 \(u^p\equiv1\bmod q\) 且 \(\gcd(u-1,q)=1\)，则每个素因子 \(l\mid q\) 都有 \(p\mid l-1\)。由于 \(q<p^2\)，它只能本身为素数。若 \(u^p\ne1\) 或 \(\gcd(u-1,q)\) 给非平凡因子，则判合数。所有试用基都给 \(u=1\) 时，改用试除至平方根。对选出的 \(q\) 另行求 \(2^e\bmod q\)，即使素性由另一底数认证也执行此检验。乘积超过 64 位时以 128 位无符号整数作精确模乘。[实现与复算入口](second_case_least_split_prime_scan.cpp)

| 左端（含） | 右端（不含） | 素数数目 | 最大 \(e\) |
|---:|---:|---:|---:|
| 163577856 | 411566080 | 12755894 | 320 |
| 411566080 | 659554304 | 12344481 | 372 |
| 659554304 | 907542528 | 12110948 | 342 |
| 907542528 | 1155530752 | 11950535 | 332 |
| 1155530752 | 1403518976 | 11826693 | 366 |
| 1403518976 | 1651507200 | 11727933 | 410 |
| 1651507200 | 1899495424 | 11643851 | 378 |
| 1899495424 | 2147483648 | 11573399 | 418 |

两次扫描各段的素数数目、最大值、首个达到最大值的指数及全部 \((p,q)\) 的滚动校验值一致。第二遍附加的 \(2^e=1\bmod q\) 命中数为零。此前 \(500\,000\le p<163\,577\,356\) 的扫描也由同一入口按原参数重跑，并复得原公开于工作区的校验值。[此前的区间及校验值](second_case_least_split_prime_scan.json)

编译后传入任一行的左右两端，即可复得该行保存的全部数字。以下以第八段为例。

    g++ -O3 -std=c++17 research/second_case_least_split_prime_scan.cpp -o least_split
    ./least_split 1899495424 2147483648

## 2. 用作者资料确定 \(V_{p,k}\) 的含义

HHO 第 7 节报告两套独立 C 实现对每个不规则对得到相同的 \(V_{p,k},s_{p,k},t_{p,k}\)，第一作者从头实现其中一套，第二作者改编旧代码。第 7 节列出的五对例外都指 \(2^k=1\bmod p\) 对 Iwasawa 半和条件的退化。用于单位检测的 \(2^e\bmod q\) 在定理 1 中直接计算。作者随论文公布的整表包含 \(p\) 和全部不规则下标，论文表示逐项的 \(V,s,t\) 可向作者索取。[HHO 第 7 节](https://arxiv.org/pdf/1605.02398#page=14) · [Harvey 的数据目录](https://web.maths.unsw.edu.au/~davidharvey/index.php?page=research)

Hart 的同名项目含两份源码，分别计算 \(V\) 以及 \(s,t\)。在 2014 年 2 月 24 日的固定提交 \(5f0bb77c35a4ac0d847491e17275f89298587415\) 中，单指标函数和双指标函数均先从 \(p+1\) 递增 \(p\)，取第一个素数 \(q\)，再置 \(w=2^{e/2}\bmod q\)。同一个 \(p\) 的每组 \(k\) 因而使用同一个 \(q\)。主程序按对处理指标，剩一个时走单指标入口。最终打印的是
\[
   V_{p,k}=
   \left(\prod_{a=1}^{(p-1)/2}
       (w^a-w^{-a})^{\,a^{p-1-k}}\right)^e\bmod q.
\]
实际计算将指数模 \(p\) 化简。由于模 \(q\) 的非零元素在取 \(e\) 次幂后落入 \(\mu_p\)，化简保持等式。用定理 1，由 \(w^2=2^e\) 阶恰为 \(p\)，每个因子都非零。[源码注释与乘积的定义](https://github.com/wbhart/vandiver/blob/5f0bb77c35a4ac0d847491e17275f89298587415/vandiver.c#L8-L18) · [单指标选素和取根](https://github.com/wbhart/vandiver/blob/5f0bb77c35a4ac0d847491e17275f89298587415/vandiver.c#L68-L94) · [双指标选素和取根](https://github.com/wbhart/vandiver/blob/5f0bb77c35a4ac0d847491e17275f89298587415/vandiver.c#L266-L292) · [多指标主入口](https://github.com/wbhart/vandiver/blob/5f0bb77c35a4ac0d847491e17275f89298587415/vandiver.c#L495-L529)

在此提交之前，Hart 有两次提交记载按 David Harvey 指出的错误作修正。固定版的原始文件 \(\texttt{vandiver.c}\) 共 15,655 字节，SHA-256 为 \(\texttt{19a3d8b048b87e445addc391eeb0b7494700fe9c1200fdbdb880f288228aef4d}\)。在 \(p<1000\) 的 64 个不规则素数、81 个指标上，本次直接逐因子求幂重算这一归一，结果与 Buhler 的原始数表逐项相同。例如 \(p=37,k=32\) 的数值为 81，\(p=157,k=62,110\) 的数值依次为 102、1261。[Hart 的第一处修正](https://github.com/wbhart/vandiver/commit/0cff93c9434008fdd3a958df66675c5726b70c8d) · [第二处修正](https://github.com/wbhart/vandiver/commit/31088c79fe490534d6ce954117140027bbe660c8) · [Buhler 的原始对照数据](https://people.reed.edu/~jpb/bernoulli/) · [逐因子对照程序](verify_vandiver_depth_buhler_table.py)

## 3. 将非平凡剩余代入经典定理

在经典判据中选 \(t=2\)，取 \(E_a=a^{p-1-k}\)。定义 \(Q_k=t^{-e\sum aE_a/2}\prod_a(t^{ea}-1)^{E_a}\)。将每一项改写为 \(w^a-w^{-a}\)，得 \(Q_k^e=V_{p,k}\)。由定理 1，经典判据的大小界及 \(t^e\ne1\bmod q\) 成立。如果发表报告中的 \(V_{p,k}\ne1\bmod q\) 即按第 2 节的实现取得，则同一 \(q\) 对该 \(p\) 的全部不规则指标都满足判据。素数低于 \(163\,577\,856\) 的部分由 Buhler–Harvey 关于最小模数的明确陈述及先前的大小核对给出。正则素数用库默尔定理，指数四用无穷递降。合数指数按奇素因子或四约化。[前一区间及经典判据的归一](FERMAT_VANDIVER_BERNOULLI_DIGITS_IN_THE_BUHLER_TABLE.md)

论文没有列出该仓库的提交号，公开的 HHO 压缩包也未逐行列出所用 \(q,V\)。本稿据作者身份、出版前时间、两位作者共同参与修正、三项输出和输入格式来识别这套实现。本轮未取得生产运行日志或原始 \(V\) 输出，因此保留推论 2 的计算归属假设。已有全区间几何证明在此处只需发表的类群与不规则指标数据。表外头两颗素数有本地正则性证书，第三、四、五颗不规则素数分别在一、二、一条方向上有本地单位证书，连续区间达到 \(2<n<2\,147\,483\,783\)。[第四颗表外素数](FERMAT_FOURTH_PRIME_ABOVE_THE_HHO_TABLE.md) · [第五颗表外素数](FERMAT_FIFTH_PRIME_ABOVE_THE_HHO_TABLE.md)[HHO 区间的几何证明](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) · [第三个表外指数的算术证明](FERMAT_THIRD_PRIME_ABOVE_THE_HHO_TABLE.md)

2026-12-04 复核作者材料。论文第 7 节说明 Harvey 与 Hart 分别运行两套独立的 C 实现，并逐项比较三类输出；作者表示原始数值可向其索取。正文未将生产版本标为 Hart 公开仓库的某一提交。固定提交的文件、仓库历史和作者数据页也未找到这种版本对应说明；公开的不规则指标表记录的是素指数和指标。故现有文献支持两套计算结果一致，推论 2 所用的模数归属仍按该推论表述。对第二情形，Inkeri 的逐指标判据允许不同指标使用不同的小辅助素，仍需逐项确认大小界。[原文判据及量词核对](FERMAT_INKERI_SEPARATE_PRIME_WITNESSES_AND_CYCLOTOMIC_FIELDS.md) · [HHO 论文第 7 节](https://arxiv.org/pdf/1605.02398#page=14) · [Hart 的固定版本](https://github.com/wbhart/vandiver/tree/5f0bb77c35a4ac0d847491e17275f89298587415) · [Harvey 发布页](https://web.maths.unsw.edu.au/~davidharvey/index.php?page=research)
