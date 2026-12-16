# 用有理素数 \(p\) 的一行杯积排除两个不同根式权的非共线态

设 \(p\) 为奇素数，\(e=p-1,\ g=e/2,\ K=\mathbf Q(\zeta_p),\ F=K^+\)。\(R\) 是给出处处不分歧 Kummer 扩张的实幂类空间。下文的两个类群投影都是有限层实际的 \(S\)-杯积，\(S\) 由野素和无穷处组成。

**定理。** 假设 \(R\) 恰有两个不同的一维权 \(k_1,k_2\)，且 \(k_1+k_2\ne p+1\)。对 \(i=1,2\)，要求 \(([p],[1-\zeta_p])_S\) 在对应 \(R_{k_i}\) 的类群分量上投影非零。那么第二情形每个规范实态中的**所有** \(n_a/n_b\) 都在 \(F\) 中有 \(p\) 次根。任取不同标签便给出严格减少根理想支撑的后继。这是对任意大小的指数都适用的充分定理。对 \(p<1000\)，杯积条件可由 Sharifi 的推论 5.9 得到；对一般指数保留该条件。[Sharifi，推论 5.9](https://arxiv.org/pdf/math/0501236#page=27) · [原域后继及支撑](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

这些指数的第一情形也成立。Kummer 对偶给出相对类群的 \(p\)-秩恰为二；非正则素数 \(p\ge37\)，故此秩不超过 \(\lfloor\sqrt{p+1}-3/2\rfloor\)，可直接应用 Eichler 定理。[Gras 对 Eichler 定理的证明，定理 3.14](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24)

**从算术到两列。** 以 \(X=a^2\) 标记群 \(\Gamma=(\mathbf F_p^\times)^2\) 中的标签，\(V_X=[n_a/n_1]\)。只取权零的辅助输入 \(z=[p]\)。\((U,W)\mapsto\chi_W((z,U)_S)\) 在 \(R^2\) 上交替，两条不同权之间的项由 \(k_1+k_2\not\equiv2\bmod e\) 消去。两条非零线性泛函依次仅检测对应的 \(R_{k_i}\)，因为同一目标在另一杯积输入上选择唯一权 \(s_i=p+1-k_i\)；首段假设正使这两条泛函非零。写 \(\phi_n(X)\) 为对应读数，\(n=s_i/2\)，按大小排列两个半权为 \(h<H\)。非零根式权都是不规则偶指标；\(B_2,B_4,B_6\) 排除 \(2,4,6\)，故 \(2\le h<H\le g-3\)。联立不同分母的边等式得
\[
 f_{2h}(X,Y)\big(\phi_h(X)-\phi_h(Y)\big)+
 f_{2H}(X,Y)\big(\phi_H(X)-\phi_H(Y)\big)
                 =T(V_X)-T(V_Y).                                  \tag{1}
\]
这里 \(T\) 是同一个线性泛函，\(f_{2n}(X,Y)=\sum_{j=1}^{n-1}2\binom{2n}{2j}X^jY^{n-j}\)。两个读数构成 \(R^\vee\) 的一组基，所以 \(T(V_X)\) 也是这两个标签函数的常系数线性组合。[边等式的推导，第 1 节](SECOND_CASE_TRIANGLE_RELATIONS_FOR_COMMON_COORDINATE_CUP_VALUES.md)

对 \(n=h,H\)，令 \(C_n(j)=2\binom{2n}{2j}\) 在 \(1\le j<n\) 成立，其余 \(j\bmod g\) 取零。将 \(\phi_n\) 展开为 \(\Gamma\) 上的字符。对总频率 \(t\)，仅需比较两列
\[
  L_{n,t}(i)=C_n(t-i)-C_n(i),\qquad i\notin\{0,t\}.
\]
它们分别乘 \(\phi_n\) 的频率 \(t-n\) 的系数。(1) 的右边无混合项。若两列的非零部分总能分开，第一个标签函数定理逐坐标给 \(\phi_n=\alpha_n+\beta_n/X\)，且 \(n\ge4\) 时 \(\beta_n=0\)。随后将 \(V_X=v_0+v_1/X\) 代回 (1)。若 \(v_1\ne0\)，以 \(Y\) 固定、约去 \(X^{-1}-Y^{-1}\) 后得到一个非常数多项式在 \(g-1\) 点取同一值；其非零最高次数至多 \(g-2\)，矛盾。[单权命题及系数方程，第 2、4 节](SECOND_CASE_TRIANGLE_RELATIONS_FOR_COMMON_COORDINATE_CUP_VALUES.md)

**两列分不开的全部位置。** 对所有 \(2\le h<H\le g-3\)，若两列均非零且成比例，则 \((h,H,t)\) 属于
\[
          (2,3,4),\quad (2,4,3),\quad (2,5,4),\quad
          (3,5,4),\quad (3,6,5).                                   \tag{2}
\]
当 \(H\ge50\)，已有二项式相邻比和反射区间的证明排除成比例。对 \(H\le49\)，同一证明的起始部分给 \(t=H-1+j\) 且 \(0\le j\le\min(3,h)\)：把两个二项式行的线性组合补上位置零，使其支撑关于 \(i\mapsto t-i\) 对称；其内部不能有三个连续零，因为两行相邻项之比最多在一个位置相等。\(g-H\ge3\) 因而排除了反射区间越过末端。\(j=1\) 时大列为零。其余三个 \(j\) 中，\(H-1\le t\le H+2<g\)，删去 \(0,t\) 后两列的全部支撑均落在整数区间 \(1,\ldots,t-1\)。[大半权证明及中心缩减，第 6 节](SECOND_CASE_TRIANGLE_RELATIONS_FOR_COMMON_COORDINATE_CUP_VALUES.md)

这个有界整数问题可用下面的完整程序复算（Python 3.9 及以上，只用标准库）。两列分别除以内容。若内容被 \(p\) 整除，则原列模 \(p\) 为零，已不在所检情形。否则原列与本原列的比例关系等价。对本原列取全部二阶子式的最大公因数，去掉不超过 \(2H+6\) 的素因子。每个允许的素数满足 \(p\ge2H+7\)，故这一步同时检验所有剩余特征。计算给出五组三元组的全部整数子式为零，其余情形的剩余公因数全为一。

```python
from itertools import combinations
from math import comb, gcd

def difference_column(n, t):
    def coeff(i):
        return comb(2*n, 2*i) if 1 <= i < n else 0
    return [coeff(t-i) - coeff(i) for i in range(1, t)]

exceptions = []
for H in range(3, 50):
    for h in range(2, H):
        for j in (0, 2, 3):
            if j > h:
                continue
            t = H - 1 + j
            u, v = difference_column(h, t), difference_column(H, t)
            a, b = gcd(*u), gcd(*v)
            if a == 0 or b == 0:
                continue
            rows = [(x//a, y//b) for x, y in zip(u, v)]
            content = gcd(*(x*w-y*z for (x,y),(z,w) in combinations(rows, 2)))
            if content == 0:
                exceptions.append((h,H,t))
                continue
            for q in range(2, 2*H+7):
                while content % q == 0:
                    content //= q
            assert content == 1
assert exceptions == [(2,3,4),(2,4,3),(2,5,4),(3,5,4),(3,6,5)]
```

**用共同的 \(T\) 排除后四组。** 它们各有 \(t=H-1\)。除常数及小半权本来允许的频率 \(-1\) 外，混合项至多额外容许 \(\phi_h\) 有频率 \(t-h\)，\(\phi_H\) 有频率 \(t-H=-1\)，其系数靠 (2) 中成比例而可能抵消。频率 \(t\) 本身与 \(0,-1,t-h\) 都不同，故 \(T(V_X)\) 没有该频率。在 (1) 取纯项 \(X^tY^0\)，来源只有 \(-C_h(t)\widehat\phi_h(t-h)-C_H(t)\widehat\phi_H(t-H)\)。因 \(C_h(t)=0,\ C_H(t)\ne0\)，大半权的例外系数必零，混合方程再迫使小半权的例外系数为零。于是仍可作上面的 \(v_0+v_1/X\) 论证。最后一种 \((2,3)\) 的单行关系确实容许非共线抽象标签：取 \(T=0,\ \phi_2(X)=X^2-1,\ \phi_3(X)=-2(X-1)/5\)，由 \(f_4=12XY,\ f_6=30XY(X+Y)\) 可直接检验 (1)。

**用一条 Steinberg 关系处理 \((2,3)\)。** 此时根式权是 \(p-3,p-5\)。仅考虑前者，令 \(\langle\, ,\,\rangle\) 表示圆分杯积在这个方向的标量投影，\(A_a=[1-\zeta_p^a]\)。若唯一非零的偶权对是 \(\{0,4\}\)，则由 \(\Delta\) 等变性及交错性有 \(\langle A_a,A_b\rangle=c(b^4-a^4)\) 对 \(ab\ne0\) 成立；首段假设给 \(c\ne0\)。奇权根单位与各 \(A_a\) 的杯积已由 Steinberg 消失。令 \(B_a=A_{2a}-A_a=[1+\zeta_p^a]\)，对 \((1+\zeta_p^a)/(1-\zeta_p^{a+b})\) 用同一关系，得
\[
       \langle B_a,B_b\rangle
       =\langle A_{a+b},B_b\rangle+\langle B_a,A_{a+b}\rangle .
\]
左边按上式为零，右边为 \(15c(b^4-a^4)\)，取 \(a=1,b=2\) 即矛盾。因此有别的偶权对 \(2m,2n\) 在前一方向上非零。由交错性和单个圆分权至多一维，可取 \(n<m\)。有 \(m+n\equiv2\bmod g\)，且 \((0,2)\) 已排除、同权配对已消失，故 \(m+n=g+2,\ 3\le n<m\le g-1\)。在 \(p\ge37\) 时 \(m\ge6\)。[圆分 \(p\)-单位的 Steinberg 公式，第 5 节](FERMAT_HOMOGENEOUS_MANIN_SYMBOLS_AND_THE_RANK_THREE_SHIFT.md)

改用权 \(2m\) 的辅助单位。它对两根式权的交替修正为零：混合修正要求 \(m=4\bmod g\)。该行在两个方向的有效半权为 \(n,n+1\)，均在 \([3,g-3]\)，且前一方向读数非零。若后一方向没有读数，则直接用单权命题；若两个方向均有读数，\((n,n+1)\) 在 \(n\ge3\) 时未列于 (2)，故相应非零列都能分开。无论哪种情形，前一根式方向的标签函数仅可能有频率 \(0,-1\)。原来的 \(\phi_2\) 是同一条一维方向上的非零读数，因此它的例外频率 \(2=4-2\) 消失。原行在 \(t=4\) 的两个混合列均非零，于是 \(\phi_3\) 的例外频率 \(1=4-3\) 也消失。代回 (1)，如前排除 \(1/X\) 项。所有 \(V_X\) 恒定，且 \(V_1=0\)。定理得证。
