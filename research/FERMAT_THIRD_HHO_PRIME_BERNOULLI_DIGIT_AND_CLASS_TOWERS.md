# 表外素指数 \(2147483713\) 的历史伯努利数位及各层 \(p\) 类群

**定理【本稿计算与经典判据】。** 取 \(p=2147483713,\ k=1244388280\)。有
\[
       \frac{B_{kp}}{kp^2}\equiv1768404965\pmod p .
\]
特别地，\(v_p(B_{kp})=2\)。由先前的全偶权筛和圆分单位检验，\(k\) 是唯一不规则指标，且 \(p\nmid h(\mathbf Q(\zeta_p)^+)\)。因此库默尔实单位下降给出这个指数的第二情形矛盾。另有 \(\lambda_p=\nu_p=i_p=1\)。任意 \(m\ge1\)，域 \(K_m=\mathbf Q(\zeta_{p^m})\) 的最大普通非分歧 pro-\(p\) 扩张就是它的 Hilbert \(p\) 类域，循环次数恰为 \(p^m\)。[全偶权与圆分单位证书](FERMAT_THIRD_PRIME_ABOVE_THE_HHO_TABLE.md) · [实单位深度桥梁](BERNOULLI_DEPTH_BRIDGE.md) · [历史下降](HISTORICAL_DESCENT_CONDITIONAL.md)

## 1. 从一个高次半和直接读出历史数位

记 \(n=kp\)，\(S_n=\sum_{a=1}^{(p-1)/2}a^{n-1}\)。由 Faulhaber 公式，将 \(B_n((1+p)/2)\) 在 \(1/2\) 展开，得到
\[
 S_n=\frac{B_n((1+p)/2)-B_n}{n}
       \equiv 2(2^{-n}-1)\frac{B_n}{n}\pmod{p^2}.
 \tag{1}
\]
常数项用了 \(B_n(1/2)=(2^{1-n}-1)B_n\)。一次项为零。二次项系数含 \(p^2\)，且 \(n-2\equiv k-2\not\equiv0\bmod(p-1)\) 保证 \(B_{n-2}(1/2)\) 在 \(p\) 处整。第 \(j\ge3\) 项为 \(\binom{n-1}{j-1}(p/2)^jB_{n-j}(1/2)/j\)，由 von Staudt–Clausen，其赋值至少为 \(j-v_p(j)-1\ge2\)。该展开保留了 \(p\mid n\) 时除以 \(n\) 所需的精度。

由 Kummer 同余，\(B_n/n\) 被 \(p\) 整除。将 (1) 除以 \(p\) 后只需模 \(p\) 计算系数，得到
\[
 f=2(2^{-k}-1)\equiv556351503,\qquad
 S_n/p=f\,B_n/(kp^2)\pmod p .
\]
在本例中 \(2^k\equiv831653156\ne1\bmod p\)，故 \(f\) 可逆。直接计算给
\[
 n=2672303563948083640,\quad
 S_n\bmod p^2=1323774705907073495,\quad
 S_n/p\equiv616430615\bmod p .
\]

令 \(h=n-1,\ A=2^h\bmod p^2,\ B=2^{h-1}\bmod p\)。对一个最小正代表 \(r\)，记 \(z=r^h\bmod p^2,\ u=r^{h-1}\bmod p\)，并置 \(b=\lfloor2r/p\rfloor\)。在每对 \(\{\pm r\}\) 中，半和取 \(r\) 或 \(p-r\)。因 \(h\) 为奇数且 \(h\equiv-1\bmod p\)，所取项的值以及倍乘后的状态为
\[
 (1-2b)z-bpu,\qquad
 r'=2r-bp,\qquad z'=Az+bpBu\bmod p^2,\qquad
 u'=Bu\bmod p.
 \tag{2}
\]
本例 \(g=5\) 是本原根，\(\operatorname{ord}_p(2)=268435464\)。取八个陪集代表 \(r_0=g^j\), \(0\le j<8\)。每个陪集只走 \(134217732\) 步，终点为 \(-r_0\bmod p\)。这恰好枚举全部 \((p-1)/2\) 对。每步的二元数字由有理数 \(r/p\) 的二进展开给出。将 \(w\) 步合并时，前 \(w\) 位的整数为 \(\lfloor 2^w r/p\rfloor\)，新余数为 \(2^w r\bmod p\)。按 (2) 预制各段的线性变换及和，直接按 \(w=9,12,16\) 三种宽度计算。每段使用整数模乘，各个陪集的末端另由模幂核对 \(z,u\)。[直接高次半和的分块实现](second_case_large_index_half_sum.cpp)

| 陪集起点 \(r_0\) | 对应部分和模 \(p^2\) |
|---:|---:|
| 1 | 2180088487633019145 |
| 5 | 2712816154933335271 |
| 25 | 1514085432853045188 |
| 125 | 918518606605113527 |
| 625 | 872226162946582959 |
| 3125 | 975207639777948282 |
| 15625 | 3312456497134379396 |
| 78125 | 2673434616824448834 |

## 2. 两个低指标的独立复算及唯一提升

另用本原根 \(5\) 的幂沿 \(\mathbf F_p^\times/\{\pm1\}\) 遍历。对 \(d=k-1,\ k+p-2\) 分别求半和。取 \(r=5^j\bmod p^2\)，将它适当取正负号，使其模 \(p\) 代表 \(a\in[1,(p-1)/2]\)。写该模 \(p^2\) 代表为 \(a+pc\)，则
\[
       a^d\equiv(a+pc)^d-dpc\,a^{d-1}\pmod{p^2}.
\]
在以上两种 \(d\) 上，\(a^{d-1}\bmod p\) 相同。两条模 \(p^2\) 几何递推和一条模 \(p\) 递推独立给出
\[
      s=S_k/p\equiv908465865,\qquad
      t=S_{k+p-1}/p\equiv533905645\pmod p .
\]
所有累加的临时 64 位数均小于 \(3p^2<2^{64}\)，模乘先扩至 128 位。对 \(p<1000\) 的全部 81 个不规则对，另以直接逐项模幂检查了 (2) 所给的高次和，同 Buhler 原表的两低指标插值逐项吻合。[低指标独立复算](second_case_depth_half_sum_band.cpp) · [Buhler 原表](https://people.reed.edu/~jpb/bernoulli/)

对任意非负整数 \(j\)，置 \(n_j=k+j(p-1)\)。二阶 Kummer 同余给出
\[
 \frac{B_{n_j}}{p n_j}\equiv f^{-1}\bigl(s+j(t-s)\bigr)
   \equiv 1587393649+981286200\,j\pmod p .
\]
这里 \(k\ge4\)，归一化的 Euler 因子不影响模 \(p^2\) 的值。故 \(j\equiv538965093\bmod p\) 是令 \(v_p(B_{n_j}/n_j)\ge2\) 成立的唯一提升类。在 \(j=k\) 处，\((1-k)s+kt\equiv616430615\bmod p\)，与 (1) 的直接高次读数一致。其余偶权由普通 Kummer 同余的首位非零排除。结合实类数条件，实单位下降可以继续，从而与最小支撑的选择矛盾。[二阶仿射公式及其证明](SECOND_ORDER_LIFT_DIGIT.md) · [最小支撑下降](HISTORICAL_DESCENT_CONDITIONAL.md)

## 3. 每层类群、普通非分歧塔和野素

对这一唯一的不规则指标有
\[
  2^k\equiv831653156,\quad s\equiv908465865,\quad
  t-s\equiv1772923493,\quad (2-k)s-(1-k)t\equiv990990835\bmod p .
\]
这些数满足 Ernvall–Metsänkylä 判据的四个条件。因此 \(\lambda_p=\nu_p=i_p=1\)。结合已核验的 Vandiver 条件，对每个 \(m\ge1\)，HHO 导言 (3) 的经典推论给
\[
             A_m=\mathrm{Cl}(K_m)\{p\}\simeq \mathbf Z/p^m\mathbf Z .
\]
这里 HHO 文献提供不变量判据及其推论，本例的计算输入均在文中给出。[HHO 第 7 节的精确不等式](https://arxiv.org/pdf/1605.02398#page=13) · [HHO 导言 (3) 的类群推论](https://arxiv.org/pdf/1605.02398#page=1) · [Ernvall–Metsänkylä 原文](https://doi.org/10.1090/S0025-5718-1991-1068819-7)

令 \(G_m\) 为 \(K_m\) 的最大普通非分歧 pro-\(p\) 扩张的伽罗瓦群。由类域论 \(G_m^{\rm ab}=A_m\)，故 \(G_m/\Phi(G_m)\simeq\mathbf F_p\)。由 pro-\(p\) Burnside 基定理，\(G_m\) 有一个拓扑生成元，因此为阿贝尔群，从而 \(G_m=A_m\)。唯一的野素 \(\mathfrak p_m=(1-\zeta_{p^m})\) 的类平凡，在该 \(p^m\) 次循环 Hilbert 扩张里完全分裂。

令 \(\Delta\) 是 \(\mathrm{Gal}(K_m/\mathbf Q)\) 中的 \(p-1\) 阶子群，\(\omega\) 为 Teichmüller 特征。第一层 \(A_1\) 的唯一特征为 \(\omega^{1-k}\)，这是 Herbrand–Ribet 定理与 \(i_p=1\) 的结论。第一层 Hilbert \(p\) 类域 \(H_1/K_1\) 非分歧，而 \(K_m/K_1\) 在 \(p\) 全分歧，故 \(H_1\cap K_m=K_1\)。于是 \(K_mH_1/K_m\) 给出 \(A_m\) 的 \(\Delta\)-等变商 \(A_1\)。由于 \(A_m\) 循环，此商就是 \(A_m/pA_m\)。映射 \((\mathbf Z/p^m)^\times\to\mathbf F_p^\times\) 的核为 \(p\) 群，故 \(\Delta\) 在整个 \(A_m\) 上按 \(\omega^{1-k}\) 作用。

复算时，用 C++17 编译上列两份源码。高次程序从标准输入读取 \(p,k,w\)，本例一行为 \(\texttt{2147483713 1244388280 16}\)。低指标程序以 \(\texttt{--half-sums}\) 启动，输入行只需前两个整数，依次输出 \(p,k,D,s,t\)。
