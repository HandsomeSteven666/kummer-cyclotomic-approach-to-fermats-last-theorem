# 第二情形规范实态中可检测纯权方向的三条直线

设 \(p\ge7\) 为素数，\(g=(p-1)/2\)，\(\Gamma=(\mathbf F_p^\times)^2\)。在任意规范实态以 \(X=a^2\in\Gamma\) 标记 \(V_X=[n_a/n_1]\)。设某仿射直线的方向由非零纯权实不分歧根式 \(U\) 生成，且一对圆分 \(p\)-单位的杯积有非零的 \(U\)-Artin 读数。令 \(T\subset\Gamma\) 为线上任意一组标签，使所对应的实际点两两不同，置 \(t=|T|\)。

**定理【本稿推导】。** 有 \(7t\le 2g+7\)。因此 \(g>21\) 时，若全部 \(g\) 个标签落在至多三条这种仿射直线上，就有不同标签的范数比在原实圆分域中开根。三条线可有不同的可检测纯权方向，未经选取的其他根式方向可任意。

## 1. 同一直线给每个有效输入一个常数

对 \(2\le h\le g-1\) 置 \(f_h(X,Y)=2\sum_{l=1}^{h-1}\binom{2h}{2l}X^lY^{h-l}\)。写 \(k\) 为 \(U\) 的权，\(a=(p+1-k)/2\)。圆分杯积多项式的高总次项对应真实非零读数的半权对 \(m+n=g+a\)。设其所有成员的集合为 \(S\)，并记
\[
       M=\max S,\qquad L=\min S,\qquad j=g-M,\qquad s=|S|.
\]
内部非消失定理给 \(S\ne\varnothing\)，且每个成员均在 \([a+1,g-1]\)，尤其 \(j\ge1\)。不同方向可有各自的 \(S\)。[各非零标量投影的内部非消失](FERMAT_HOMOGENEOUS_MANIN_SYMBOLS_AND_THE_RANK_THREE_SHIFT.md)

每个 \(h\in S\) 都有 \(C_h\in\mathbf F_p\)，使 \(f_h(X,Y)=C_h\) 对 \(T\) 内任何不同标签成立。确实，在线上自选参考标签，实际差写为非零倍数的 \(U\)。取配对伙伴 \(g+a-h\) 对应的纯权圆分输入为测试，权选择使有效范围内只有 \(h\) 一项有读数。共同分母式的实际点修正由 \(H(z,U,U)=0\) 消去，剩余常项与两标签无关。此处 \(t\le1\) 时定理直接成立。对任一 \(h\)，两分母网格界给 \(t\le\lceil h/2\rceil+1\)，以下对 \(h=L\) 使用。[直线上的共同分母等式，§6](SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md) · [网格最高次数界，§12 式 (17)](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

## 2. 反写最高成员给 \(t\le2j+1\)

取 \(X=x^2,\ Y=y^2\)，\(X\ne Y\)。费马小定理使 \((x\pm y)^{2M}=(x\pm y)^{-2j}\)，且 \(X^M=X^{-j},\ Y^M=Y^{-j}\)。将 \(f_M(X,Y)=C_M\) 清分母，得
\[
 \begin{split}
 G(X,Y)&=2X^jY^j\sum_{l=0}^{j}\binom{2j}{2l}X^lY^{j-l}
               -2(X^j+Y^j)(X-Y)^{2j},\\
 G(X,Y)&=C_M X^jY^j(X-Y)^{2j}.
 \end{split}
\]
因此 \(D=(X-Y)(G-C_MX^jY^j(X-Y)^{2j})\) 在 \(T\times T\) 上全零。若 \(C_M\ne0\)，最高总次为 \(4j+1\)，其中 \(X^{2j}Y^{2j+1}\) 的系数是 \((-1)^j C_M\binom{2j+1}{j}\)。若 \(C_M=0\)，总次为 \(3j+1\)，其中 \(X^jY^{2j+1}\) 的系数是 \(2(-1)^j\binom{2j+1}{j}\)。后一式中，第一项乘 \(X-Y\) 贡献 \(-2\)，第二项中的 \(X^j\) 部分贡献 \(2\)，两者抵消，余下正是所示系数。因 \(2j+1<p\)，两种情形所选的系数均非零。

若 \(t>2j+1\)，该最高总次单项式的两个次数都小于 \(t\)。分别对 \(X,Y\) 按 \(\prod_{u\in T}(Z-u)\) 取余只会严格降低被替换项的总次，故保留这个系数。余式却在整张网格上为零，按两变量依次插值得矛盾。

## 3. 高总次支撑与合并

已有的 Vandermonde 不等式给 \(s\ge2j\)，于是 \(L\le M-s+1\le g-3j+1\)。用第 1 节的 \(t\le\lceil L/2\rceil+1\)，可得 \(2t+3j\le g+4\)。与 \(t\le2j+1\) 合并，即 \(7t\le2g+11\)。[高总次支撑的 Vandermonde 证明，§5](SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md#5-两个权的重数可以任意)

再使用同一支撑的 Manin 多项式 \(Q(Z)=\sum_b d_b Z^b\)。此处 \(b=2(g-m)\) 经过 \(m\in S\)，\(d_b\ne0\)，最小指数是 \(2j\)，次数至多 \(r=2(g-a)<p\)。其恒等式为
\[
       Q(Z)=Q(1-Z)+\sum_b d_b Z^b(1-Z)^{r-b}.
\]
故 \(Z^{2j}\mid Q(1-Z)\)，即 \(Q\) 在 \(1\) 处至少有 \(2j\) 重零点。若 \(s\le2j\)，取从零至 \(s-1\) 阶导数，得到以互异的 \(b<p\) 为节点的下降阶乘 Vandermonde 方阵，迫使全部 \(d_b\) 为零。故 \(s\ge2j+1\)，又配对 \(m\leftrightarrow g+a-m\) 由交替性无不动点，所以 \(s\) 为偶，得到 \(s\ge2j+2\)。上述计算遂改进为 \(L\le g-3j-1\)，\(2t+3j\le g+2\)。将最后一式乘二，加上 \(3t-6j\le3\)，即得 \(7t\le2g+7\)。[Manin 多项式的系数、反互易性与恒等式，§1 式 (1)](SECOND_CASE_QUADRATIC_SUPPORT_BOUND_FROM_THE_HIGH_MANIN_POLYNOMIAL.md#1-高总次部分给出一个次数小于-p-的-manin-多项式)

若全部标签无重合，三条线合计至多有 \(3(2g+7)/7<g\) 个标签，只要 \(g>21\)。因此三线覆盖给出实际碰撞，沿该边开根会严格减小规范态的根理想支撑。此结论逐态适用；反复使用时须维持覆盖条件。分母方程和严格后继依赖第二情形的规范实态；有限域网格和 Manin 支撑估计本身也可用于其他来源的相同多项式。[原域开根与严格后继](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

对余下 \(g\le21\) 的指数，\(7\le p\le43\) 只有 \(37\) 为非正则素数，其实类数条件已核实且仅有一个不规则指标。故整个实不分歧环境至多一维，并由圆分杯积检出，全部比值开根。若在各层有固定射线子群且其根式原像为可检测纯权直线，则 §6 的 \(g-c\) 个同片标签与 \(7t\le2g+7\) 给出不等式 \(g-c>\lfloor(2g+7)/7\rfloor\) 下的严格迭代。这里 \(c\) 是子群外可进入非高因子的例外素理想数，须自某个满足饱和深度的态开始。[指数 37 及其算术输入](SECOND_CASE_A_WEIGHT_TWO_CUP_PRODUCT_CERTIFIES_A_FIXED_NONNORM_AT_37.md) · [每层的射线类，§6](SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)
