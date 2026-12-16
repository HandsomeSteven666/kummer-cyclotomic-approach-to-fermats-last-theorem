# 由对边余因子恢复原坐标的素因子与重数

取奇素数 \(p\ge5\)，设 \(a^p+b^p+c^p=0\) 为假想本原非零整数解。对 \((i,j,k)\) 为三坐标的任一排列，统一取
\[
 \kappa_i=p^{[p\mid i]},\qquad M_i^p=\kappa_i(j+k),\qquad C_i=-i/M_i>0.
\]
第一情形三个 \(\kappa_i\) 都为一。第二情形 \(p\mid c\) 时，\(C_a=W_b,\ C_b=W_a,\ C_c=R\)，下标在本稿按被遗漏的坐标取。三个 \(C_i\) 两两互素，其素因子均为 \(1\bmod p^2\)。\(p\nmid C_i\)，且 \(M_i\) 与 \(C_i\) 互素。以上分解来自 \(p\) 外线性因子与非线性因子的互素，以及第二情形在 \(p\) 处剥离一次分歧因子。[两种情形的原整数分解](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 1. 一个统一的整数最大公因子

记 \(\Phi_p(X,Y)=\sum_{t=0}^{p-1}X^{p-1-t}Y^t\)，\(\Phi_p(p)=\Phi_p(p,1)\)。用另外两组余因子构造正整数
\[
                P_i=\Phi_p(\kappa_k C_k^p,\kappa_j C_j^p).
\]
交换 \(j,k\) 不改变 \(P_i\)。则有
\[
       \boxed{\quad \gcd(|abc|,P_i)
             =\kappa_i C_i\,\gcd(|M_jM_k|,\Phi_p(p)).\quad}           \tag{1}
\]
特别地，每颗 \(q\mid C_i\) 在 \(P_i\) 的重数恰为 \(v_q(i)\)。在另外两坐标的支撑上，与 \(P_i\) 的交只能来自固定整数 \(1+p+\cdots+p^{p-1}\) 的素因子。这些素满足 \(\operatorname{ord}_q(p)=p\)。

**证明。** 在 \(\mathbf Q\) 中记
\[
       Y=\frac{\kappa_k C_k^p}{\kappa_j C_j^p}
        =\left(\frac{k}{j}\right)^p\frac{i+k}{i+j}
        =-\bigl(1+(i/j)^p\bigr)\frac{i+k}{i+j}.                     \tag{2}
\]
考察 \(q\ne p,\ q\mid i\)，写 \(r=v_q(i)\)。分母均为单位。\((-k/j)^p=1+(i/j)^p\)，而
\[
         Y+\frac{k}{j}
          =\frac{i(k-j)}{j(i+j)}-(i/j)^p\frac{i+k}{i+j}.
\]
若 \(q\mid C_i\)，则 \(-k/j\bmod q\) 恰有阶 \(p\)，故 \(k-j\) 是单位。由上式 \(v_q(Y+k/j)=r\)。两数 \(Y,-k/j\) 模 \(q\) 相同，其 \(p\) 次幂之差与自身之差有相同赋值，因为 \(q\ne p\)。又 \(v_q((-k/j)^p-1)=pr>r\)，故 \(v_q(Y^p-1)=r\)，\(Y-1\) 为单位。这给 \(v_q(P_i)=r=v_q(C_i)\)。若 \(q\mid M_i\)，则 \(j+k=0\bmod q\)，\(Y\equiv1\bmod q\)，而 \(\Phi_p(1)=p\) 为单位，故 \(q\nmid P_i\)。

若 \(q\mid C_jC_k\)，因 \(P_i\) 的两个输入互素，\(q\nmid P_i\)。现在取 \(q\ne p,\ q\mid M_k\)，\(r=v_q(k)=v_q(M_k)\)。有 \(i\equiv-j\bmod q^{pr}\)，而
\[
       Y=-\frac{i+k}{j^p}\frac{i^p+j^p}{i+j}
         \equiv p(1-k/j)\pmod{q^{pr}}.                               \tag{3}
\]
第二个分式是整系数多项式，在 \(i=-j\) 取值 \(p j^{p-1}\)。所以 \(Y\equiv p\bmod q^r\)。此时 \(P_i\) 与 \(\Phi_p(Y,1)\) 只差一个 \(q\) 单位，二者和 \(\Phi_p(p)\) 的截断赋值满足
\[
             \min(r,v_q(P_i))=\min(r,v_q(\Phi_p(p))).
\]
在 \(q\mid M_j\) 对 \(Y^{-1}\) 做同一计算。最后，若 \(p\mid i\)，则 \(\kappa_j=\kappa_k=1\)，\(C_j,C_k\equiv1\bmod p\)，由提升指数公式 \(v_p(P_i)=1\)，两输入相等时直接代入也给一。若 \(p\) 整除另外两坐标之一，\(P_i\) 恰有一个输入为 \(p\) 单位，故 \(p\nmid P_i\)。第一情形 \(p\nmid abc\)。三组坐标两两互素，逐素相乘得到 (1)。

对 \(q\mid M_k,\ q\mid\Phi_p(p)\) 还可确定何时 \(P_i\) 在这个素上会超过 (1) 记录的重数。写 \(s=v_q(\Phi_p(p))>0\)。\(\Phi_p\) 在 \(p\bmod q\) 的根是单根，因为 \(q\ne p\) 且 \(p\not\equiv1\bmod q\)。据 (3) 有 \(v_q(Y-p)=r\)，所以当 \(s\ne r\) 时 \(v_q(P_i)=\min(r,s)\)。超出 \(r\) 的额外重数只可能出现在 \(r=s\)。同理适用于 \(M_j\)。令 \(B_i=P_i/\gcd(|abc|,P_i)\)，则 \(B_i\) 与 \(abc\) 的共同素全部属于这个明确的等赋值情形。

### 与三个坐标差的共同素

设 \(\zeta=\zeta_p\)，\(K^+=\mathbf Q(\zeta+\zeta^{-1})\)，定义正整数
\[
       d_p=\bigl|N_{K^+/\mathbf Q}\bigl((1+\zeta)^p-2\bigr)\bigr|.
\]
该元素为实数，因为 \(p\) 次幂消去共轭比 \(\zeta\)。若它为零，对 \(\mathbf Q(\zeta)/\mathbf Q\) 取范数会得 \(1=2^{p-1}\)。于是 \(d_p\ne0\)。对两种费马情形，逐一有
\[
 \gcd(P_i,|j-k|)=\gcd(p,|j-k|),\qquad
 \gcd(P_i,|i-j|)\mid d_p,\qquad \gcd(P_i,|i-k|)\mid d_p .           \tag{3a}
\]
因所有 \(C_i\) 为奇数，\(P_i\) 为奇数。若奇素 \(\ell^t\mid j-k\)，则 \(j,k,i\) 在 \(\ell\) 均为单位；否则费马式及本原性将迫使 \(\ell=2\)。分母 \(i+j\) 也为单位，因为 \(k\equiv j,\ i\equiv-j\) 会令原式约化为 \(j^p=0\)。故 (2) 给 \(Y\equiv1\bmod\ell^t\)。当 \(\ell=p\) 时第二情形不可能有两个单位坐标相等模 \(p\)；在第一情形所有 \(\kappa\) 为一。因此两输入均为 \(\ell\) 单位，\(\Phi_p(Y,1)\equiv p\bmod\ell^t\)，得到第一式。

现取 \(\ell^t\mid\gcd(P_i,|i-j|)\)，\(\ell\ne2,p\)。同理坐标和 (2) 的分母都是单位，\(Y\equiv-(1+k/i)\bmod\ell^t\)，从而 \((1+Y)^p\equiv2\bmod\ell^t\)。又 \(\Phi_p(Y,1)\equiv0\bmod\ell^t\)，所以 \(Y\bmod\ell\) 恰有阶 \(p\)，且唯一的 \(\ell\) 进单位根提升 \(\xi\) 满足 \(\xi\equiv Y\bmod\ell^t\)。取 \(\zeta\mapsto\xi\) 的嵌入，\((1+\zeta)^p-2\) 在对应素有至少 \(t\) 重，故 \(\ell^t\mid d_p\)。交换 \(j,k\) 即得第三式。在 \(\ell=p\) 有 \(v_p(P_i)\le1\)；若 \(p\mid P_i\)，则 \(p\mid d_p\)，也符合所述界。

常数的 \(p\) 部可精确去除。令 \(q_p(2)=(2^{p-1}-1)/p\)，则
\[
      v_p(d_p)=(p-1)/2+\mathbf1_{p\mid q_p(2)} .                     \tag{3b}
\]
写 \(X=\zeta-1\)，从 \((2+X)^p-2\) 中减去 \((1+X)^p-1=0\)。常数项是 \(2^p-2\)，线性系数为 \(p(2^{p-1}-1)\)，二次系数为 \(\binom p2(2^{p-2}-1)\)，恰有一份 \(p\)。所有更高正次项系数亦为 \(p\) 倍，最高 \(X^p\) 项已消去。按 \(v_X(p)=p-1\) 计算，唯一最低项的深度为 \(p-1\) 或 \(p+1\)，后者出现在常数项被 \(p^2\) 整除时。全圆分域中 \(p\) 的剩余次数为一，其有理范数又是实域范数的平方，故得 (3b)。

实际计算可取 \(d_p=\sqrt{|\operatorname{Res}(\Phi_p(X),(1+X)^p-2)|}\)。例如 \(d_5=5^2,\ d_7=7^3,\ d_{11}=11^5\cdot197,\ d_{13}=13^6\cdot3^3\cdot181\)。这些例子中 \(d_p\) 的每颗异于 \(p\) 的素因子均非 \(1\bmod p\)，与上述阶 \(p\) 条件合用，立即将三个差的共同素都限制到 \(p\)。对一般指数，(3a) 给出处理 \(P_i\) 与真实坐标差重叠时只依赖于 \(p\) 的有限集合。

## 2. 实际中央素上的精确乘法阶

令 \(g_i=\min_{q\mid C_i}v_p(v_q C_i)\)，于是 \(C_i\) 为整数 \(p^{g_i}\) 次幂。第一情形和第二情形中央的 \(C_i\) 均非一。两项绝对值不全为一，若异号，差幂商至少为较大绝对值的 \(p-1\) 次幂；若同号，和幂商大于一。中央还须除以 \(p\)；此时 \(v_p(j+k)=p v_p(i)-1\) 保证较大绝对值至少是 \(p^{p v_p(i)-1}/2\)，故除以 \(p\) 后仍大于一。其余侧因子同理。

在 \(\kappa_j=\kappa_k=1\) 时，置 \(u=\min(g_j,g_k)\)，取正整数 \(A=C_k^{1/p^u},\ B=C_j^{1/p^u}\)。则
\[
 P_i=\Phi_{p^{u+2}}(A,B),\qquad
 \operatorname{ord}_q(A/B)=p^{u+2}\quad(q\mid C_i).                 \tag{4}
\]
因为 (2) 在 \(q\mid C_i\) 给出 \((A/B)^{p^{u+1}}=-k/j\bmod q\)，右边的阶恰为 \(p\)。式 (1) 同时确定了每颗这样的素在 (4) 的圆分多项式值中的完整重数。尤其在第二情形，每颗 \(q\mid R\) 都满足 \(q\equiv1\bmod p^{\,2+\min(g_a,g_b)}\)。这一步利用了两个真实侧余因子的整数根。

事实上在 (4) 中，**每颗** \(\ell\ne p,\ \ell\mid P_i\) 都使 \(A/B\) 的阶恰为 \(p^{u+2}\)，因为 \(\ell\) 处 \(A,B\) 互素，且 \(\Phi_{p^{u+2}}\) 的不同单位根在特征 \(\ell\) 仍互异。定义整数 \(V_i=P_i/(pC_i)\)。对 (4) 适用的每一行，\(V_i>1\) 且 \(p\nmid V_i\)。为证严格不等式，令 \(H=\max(|a|,|b|,|c|)\)。第二大绝对值至少为 \(H/2^{1/p}\)，故在 \(j,k\) 中可取一项 \(D\) 达到此界。又 \(|M_D|^p\le2pH\)，故 \(C_D^p\ge H^{p-1}/(4p)\)。\(H\ge p^2+1>4p\) 来自任一非平凡 \(C_i\) 的实际素，因而 \(P_i\ge H^{(p-2)(p-1)}>pH\ge p C_i\)。\(v_p(P_i)=1\) 来自两输入同为 \(1\bmod p\)。

若第二情形中 \(i\) 为一个单位坐标，则 \(\kappa_k/\kappa_j=p^{\pm1}\)。仍置 \(u=\min(g_j,g_k)\)。在 \(q\mid C_i\)，(2) 给 \(p^{\pm1}(A/B)^{p^{u+1}}=-k/j\)，右端是本原 \(p\) 次单位根。因此 \(p\) 在该处是 \(p^{u+1}\) 次剩余当且仅当 \(q\equiv1\bmod p^{u+2}\)。这个同余由另一侧及中央的权一开根逐素给出。具体地，在坐标为零的这些素，另一侧共轭比的相位为 \(\zeta^2\)，中央相位为 \(-\zeta^{\pm1}\)；相应的 \(p^{g_j+1},p^{g_k+1}\) 次全局根在此约化，给 \(q\equiv1\bmod p^{2+\max(g_j,g_k)}\)。故两组其他余因子的整数深度能提高有理 \(p\) 在本组每颗素的开根次数。[共轭比的相位与逐素开根](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

同时计入中央深度，还得到第二情形的组合限制
\[
 h\ \ge\ 3+\min(g_a,g_b)+\max(g_a,g_b,g_c),\qquad h=v_p(c).         \tag{5}
\]
每颗侧素的上述同余，与本组 \(p^{g_i}\) 倍重数相乘，给 \(v_p(C_a-1)\ge2+g_a+\max(g_b,g_c)\) 及其交换式。另一方面 \(v_p(C_a/C_b-1)=h-1\)。取较小的两个下界即得 (5)。在 \(g_c\le\max(g_a,g_b)\) 时，这恢复旧有的 \(h\ge g_a+g_b+3\)。对 \(h\ge4\)，旧稿还另外排除了 \(g_c=h-3\)。[两侧比的精确深度及旧交叉界](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md) · [中央最大整数幂的排除](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md)

例如若 \(h=8,\ g_c=4\)，则 (5) 强迫 \(g_a,g_b\) 至少一个不超过一。这排除了两侧同为整数 \(p^2\) 次幂的整个分支。

## 3. 第一情形由三组原重数决定的 Teichmüller 同余

现在取 \(p\nmid abc\)，令 \(S=a+b+c,\ \Omega=\sum_{i=a,b,c}\omega(i)\)，\(\omega\) 为 \(p\) 进 Teichmüller 提升。把三组高度排成 \(g_1\le g_2\le g_3\)，用 \(i_1,i_2,i_3\) 表示相应坐标。记 \(L=\min_i v_p(C_i-1)\)。则
\[
 \begin{split}
 L&\ge 2+g_1+g_3,\qquad v_p(\Omega)\ge L+2,\\
 2(p-1)\Omega&\equiv
       p^2\sum_{i=a,b,c}\omega(i)\sum_{q\mid C_i}v_q(C_i)\log_p q
                         \pmod {p^{2L+3}}.                            \tag{6}
 \end{split}
\]
先看 \(q\mid C_i\)。它整除 \(i\)，在另外两条原边上，相位修正后的全部共轭比在此约化为 \(\zeta^{rd}\)，其中 \(r\) 为共轭指标，\(d\ne0\bmod p\)。确实若一输入为零，两个可能系数为 \(2(1-\lambda),-2\lambda\)，\(\lambda\) 为该边第二输入占两输入之和的模 \(p\) 比。第一情形保证 \(\lambda\notin\{0,1\}\)。每条边的权一开根只用本边的重数，故 \(q\equiv1\bmod p^{2+\max(g_j,g_k)}\)。累积 \(C_i\) 的本组重数后，
\[
         v_p(C_i-1)\ge 2+g_i+\max(g_j,g_k).
\]
最小值给 (6) 第一项，另外两组 \(C_{i_2},C_{i_3}\) 至少有 \(2+g_2+g_3\) 位。[单边权一根的构造及非零剩余相位](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

精度计算仅用三个整数等式 \(i^p=(i-S)C_i^p\)。令 \(\ell_i=\log_p C_i,\ M=L+1\)。各 \(C_i^p\equiv1\bmod p^M\)，而 \(\sum i^p=0\)，故 \(2S\equiv0\bmod p^M\) 且各 \(i\equiv\omega(i)\bmod p^M\)。置 \(i=\omega(i)(1+t_i)\)。展开 \(i^p\)，在模 \(p^{2M+1}\) 下只余常数项和线性项；最高次 \(t_i^p\) 也满足该精度。由 \(\sum i^p=0\) 得
\[
                     (p-1)\Omega\equiv pS\bmod p^{2M+1}.
\]
再用精确式 \(2S=\sum(i-S)(C_i^p-1)\)。模 \(p^{2M}\) 有 \(C_i^p-1\equiv p\ell_i\)，以及 \(i-S\equiv\omega(i)\bmod p^M\)。乘 \(p\) 后合并即得 (6)。低阶的 \(pS\) 同余也与既有第四位计算相符。[第一情形第四位的原展开](FIRST_CASE_FOURTH_TEICH_LIFT.md)

当 \(d_\Omega=v_p(\Omega)<\infty\)，特别有 \(g_1+g_3\le d_\Omega-4\)，可与原三边互反给的 \(g_1\le d_\Omega-5\) 合用。若 \(d_\Omega<4+g_2+g_3\)，则必有 \(v_p(C_{i_1}-1)=d_\Omega-2\)。确实另两组至少有 \(2+g_2+g_3\) 位，三组若都达到此深度便违背 (6)；唯一较浅项在 (6) 的首位无法抵消。这把必须携带该位的素定位到一条实际边。若进一步 \(d_\Omega=4+g_1+g_3<4+g_2+g_3\)，则该边上至少一颗 \(q\) 同时满足 \(v_p(v_q(C_{i_1}))=g_1\)、\(v_p(q-1)=2+g_3\)，且所有这种素满足
\[
 \sum_q \frac{v_q(C_{i_1})}{p^{g_1}}\frac{q-1}{p^{2+g_3}}
 \equiv \frac{2(p-1)}{\omega(i_1)}\frac{\Omega}{p^{d_\Omega}}
                   \ne0\bmod p .                                     \tag{7}
\]
式 (6) 本身也覆盖 \(\Omega=0\)。对原第一情形排除这一例外的已发表小阶引理及其指数范围，见[三次单位根稿第 1 节](FIRST_CASE_CYCLIC_CUBIC_UNITS.md)。式 (1) 固定共同素，(6) 约束其所在边的重数，两式尚容许 \(\Phi_{p^{u+2}}(A,B)\) 在 \(abc\) 以外有素因子。一般非正则指数的第一情形仍待排除。[局部重数和精度复核](verify_fermat_wild_norms.py)

## 4. 在指数 37 上强迫整组三坐标及坐标差以外的素

对第一情形每一行，或第二情形的中央行，只要 \(\Phi_p(p)d_p\) 的全部素因子均非 \(1\bmod p^2\)，就有
\[
       V_i>1,\qquad
       \gcd\bigl(V_i,\;pabc(a-b)(b-c)(c-a)\bigr)=1 .                \tag{8}
\]
确实，\(C_i\) 在 \(P_i\) 中的全部重数已取出。任何其他共同坐标素均须整除 \(\Phi_p(p)\)，任何共同差素均须整除 \(pd_p\)。但 \(V_i\) 的所有素因子是 \(1\bmod p^{u+2}\)。因此 (8) 给每一行一颗满足 (4) 的真实额外素，各行取得的素可能重合。

对首个非正则指数 \(p=37\)，下面是两个固定整数的完整素分解。表中每一行的素因子均只出现一次，\(d_{37}\) 已先除去 \(37^{18}\)。

| 整数 | 其余全部素因子 | 依次模 \(1369\) |
|---|---|---|
| \(\Phi_{37}(37)\) | \(149,\ 1999,\ 7993,\ 16651,\ 17317,\ 10192715656759,\ 41903425553544839998158239\) | \(149,\ 630,\ 1148,\ 223,\ 889,\ 593,\ 519\) |
| \(d_{37}/37^{18}\) | \(5226606250133,\ 1378072403176747,\ 1206585008033404164091766950257672341\) | \(147,\ 704,\ 741\) |

于是 (8) 在这些行全部成立。程序通过整系数结式、整数平方根、乘积回代及递归的素性证明复核表中两行。[固定整数和 Lucas 素性证书的复核](verify_fermat_wild_norms.py)

在第一情形还能控制这些额外素的重数。若 \(v_p(C_i-1)=L\) 达到 (6) 的最小值，则
\[
       v_p(V_i-1)=L,\qquad
       (V_i-1)/p^L\equiv-(C_i-1)/p^L\bmod p .                       \tag{9}
\]
令 \(X=C_k^p,Y=C_j^p\)，它们都是 \(1\bmod p^{L+1}\)。在 \((X^p-Y^p)/(p(X-Y))\) 中按 \(X-Y\) 展开，常数项 \(Y^{p-1}\equiv1\bmod p^{L+1}\)，正次数项的系数仅末项可能有分母 \(p\)，其次数为 \(p-1\)，精度足够。故 \(P_i/p\equiv1\bmod p^{L+1}\)，除以 \(C_i\) 即得 (9)。乘积展开又给某颗 \(\ell\mid V_i\) 有 \(v_p(v_\ell V_i)+v_p(\ell-1)\le L\)。这颗素在 (8) 的假设下避开全部原坐标和三个差。要继续下降，需要把这样的新素同一个可回到费马方程的整数构造相连。
