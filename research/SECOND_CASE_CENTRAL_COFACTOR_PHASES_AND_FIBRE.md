# 中央余因子的全相位分解与剩余纤维

同一个中央范数的余因子可以放入一张由原整数等式确定的 \(p\) 相位表。每个相位的剩余除子都承担同一个模 \(p^h\) 的 Artin 差。含全部分支的固定多项式在 \(p\) 处有 \(p\) 个驯域根，另有 \(p-2\) 个次数 \(p\) 的块。后者的分裂只引入上分歧断点 1 的野分歧。式 (6) 的一次素逐支转移保留原重数，而全分裂域的理想范数至少损失 \(p-2\) 位。局部根的深度还证明全部侧、标签和相位的支撑在固定坏素外两两不交。

## 1. 两条原整数乘积式

沿用[中央范数](SECOND_CASE_CENTRAL_COFACTOR_BRANCH_NORMS.md)的符号。假设 \(p\ge5,\ h=v_p(c)\ge4\)，三元组本原且非零。取 \(D=a,b\)，\(F\) 为另一侧，\(x=D+c=M_D^p\)，\(s=a+b\)，\(n^p=ps\)，\(c=-nR\)。\(E\) 是固定截线多项式 \(P\) 的分裂域，\(e=p-1,\ d=[E:K]\)。固定一个非零标签 \(\alpha\)，令
\[
 Z_\alpha=1+\lambda\alpha,\qquad B=\zeta/Z_\alpha^p,\qquad
 k=pB\lambda^e,\qquad z=\lambda c/x .
\]
这里 \(B,k\) 是固定代数数，\(z\) 取自假想整数解。对 \(i\in\mathbb Z/p\mathbb Z\) 置
\[
 X_i=D+\zeta^i F,\quad L_{D,i}=\zeta x+\lambda X_i,\quad
 W_{D,i}=x^e-B\lambda^e\prod_{j\ne i} X_j .
\]
由 \(\prod_j X_j=-c^p\) 与 \(c^p=-psR^p\)，得 \(W_{D,0}=x^e-kR^p=Q_D^\alpha\)。定义多项式
\[
 \Psi(Z)=\frac{(\lambda-Z)^p+(Z-\lambda-BZ^p)^p+Z^p}{Z^p}
        =1-\sum_{j=1}^{p}\binom pj B^j(\lambda-Z)^{p-j}Z^{p(j-1)} .
\]
它次数 \(m=pe\)，首项系数 \(-B^p\)，常数 \(1-k\)。记 \(\mathcal A=\{0\}\cup\{\beta:P(\beta)=0\}\)，对每个旧标签置 \(Z_\beta=1+\lambda\beta\)、\(P_{D,\beta}=\lambda c-Z_\beta x\)。两个整数乘积式为
\[
 \boxed{\qquad
  \prod_i W_{D,i}=x^m\Psi(z),\qquad
  \prod_i L_{D,i}=-\prod_{\beta\in\mathcal A}P_{D,\beta}.
 \qquad}                                                        \tag{1}
\]
第一式中 \(Z=z\) 的分子等于
\[
 (z-\lambda-Bz^p)^p-(\lambda F/x)^p
 =\prod_i\bigl(z-\lambda-Bz^p-\zeta^i\lambda F/x\bigr)
 =(-\lambda/x^p)^p\prod_i(X_iW_{D,i}).
\]
用 \(\prod_i X_i=-c^p\) 后约去 \(z^p\)。第二式由
\(\prod_i L_{D,i}=(D+\zeta c)^p+\lambda^p F^p=-x^p g(z-1)\)
得到，其中 \(g(w)=w^p+(1+w)^p-(\zeta+w)^p\)，其根为 \(\lambda\beta\)。逐相位还有精确联系
\[
 \lambda X_i W_{D,i}
   =x^e L_{D,i}+ B\bigl((\lambda c)^p-Z_\alpha^p x^p\bigr).        \tag{2}
\]
在 \(p\) 处，所有 \(L_{D,i}\)、\(W_{D,i}\)、\(P_{D,\beta}\) 均为单位，因 \(x,Z_\beta\) 是单位，\(B\lambda^e\) 有正赋值，且各 \(X_i\) 均为整元。

## 2. 原非尖点在全部相位上的精确重数

先只用 (1) 的第二式，在 \(p\) 外定义整数除子 \(\mathfrak B_{D,i,\beta}\)。若 \(\mathfrak P\mid P_{D,\beta}\)，则 \(x\) 是单位，否则 \(c\equiv D\equiv F\equiv0\) 与本原性矛盾。在 \(F\) 为单位的素处，至多一个 \(L_{D,i}\) 消失，因为 \(L_{D,i}-L_{D,j}=\lambda(\zeta^i-\zeta^j)F\)。此时把 \(v_{\mathfrak P}(P_{D,\beta})\) 的全部重数分给这个 \(i\)，即使多个旧标签在约化后合并也逐个保留各自主元的赋值。

若 \(F\equiv0\) 且某个 \(L_{D,i}\) 消失，则所有 \(L_{D,i}\) 消失，\(D+\zeta c\equiv0\)，且 \(z\equiv1\)。因为非零的 \(\beta\) 在 \(p\) 外都是单位，只有尖点 \(\beta=0\) 出现。此时 \(v_{\mathfrak P}(D+\zeta c)=p\,v_{\mathfrak P}(F)\)，来自 \(D^p+c^p=-F^p\) 的唯一消失因子。故每个 \(L_{D,i}\) 的赋值都是 \(v_{\mathfrak P}(F)\)。按这个重数分给 \(\beta=0\)。于是
\[
 \sum_\beta\mathfrak B_{D,i,\beta}=(L_{D,i}),\qquad
 \sum_i\mathfrak B_{D,i,\beta}=(P_{D,\beta}),\qquad
 \mathfrak B_{D,i,0}=J_DO_E .                                    \tag{3}
\]
这里等式写成加法除子，包含所有 \(p\) 外素，无需对合并标签平均。\(G=\operatorname{Gal}(E/K)\) 固定 \(i\) 并置换非零的 \(\beta\)，故每个相位的非零块在 \(F_P^E=F_P\circ N_{E/K}\) 下等值。\(i=0\) 与前稿的原分支有同一 Artin 值。(3) 此处逐素给出确定的权重。[原非尖点除子和](SECOND_CASE_SIDE_LINEAR_BRANCH_RECIPROCITY.md#3-真实除子的全局分支矩阵)

对固定非零 \(\alpha\)，在 \(pZ_\alpha\) 外，有
\[
 \min\bigl(v_{\mathfrak P}(W_{D,i}),v_{\mathfrak P}(P_{D,\alpha})\bigr)
               =v_{\mathfrak P}(\mathfrak B_{D,i,\alpha})
 \quad\text{于 }\mathfrak P\mid P_{D,\alpha}.                     \tag{4}
\]
在这些素上 \(x,c,F\) 以及各 \(X_i\) 是单位。前两者由 \(P_{D,\alpha}\) 的约化和排除 \(Z_\alpha\) 得到，\(F\) 由非零标签的分配得到，\(X_i\) 由 \(\prod X_i=-c^p\) 得到。式 (2) 给出截断于 \(v_{\mathfrak P}(P_{D,\alpha})\) 的同赋值，(3) 给出对应的 \(L_{D,i}\) 重数。于是
\(\mathfrak T_{D,i}=(W_{D,i})_{p'}-\mathfrak B_{D,i,\alpha}\)
在 \(pZ_\alpha\) 外有效。在 \(Z_\alpha\) 上这个定义保留实际的分数除子，以下 Artin 计算包含它们。以互素性给整个 \(\Psi\) 分配标签时，还需避开第 4 节的有限坏素。

## 3. 相位表中的精度

令 \(\Delta_i=F_P((L_{a,i}/L_{b,i}))\) 及 \(J=F_P(J_a/J_b)\)。由 (3)，对所有 \(i\)
\[
 b_i:=F_P^E(\mathfrak B_{a,i,\alpha}-\mathfrak B_{b,i,\alpha})
     =\frac{d}{e}(\Delta_i-J),\qquad
 \frac{b_0}{p^{h-2}}\equiv2dg\bmod p,\quad
 g=(c/p^h)/a\bmod p .
\]
前稿给出第二式及 \(\Delta_0\in p^{ph-2}\mathbb Z_p\)。对任意 \(i\)，有
\[
 \frac{L_{D,i}}x=1-\lambda\zeta^i+
                 \lambda(\zeta^i-1)c/x+\lambda\zeta^i s/x .
\]
两侧局部比值去掉有理因子后，在 \(1+\lambda^{he+2}O_{K_\lambda}\) 内。权重一投影将对数送进 \(p^{h+1}\nu\mathbb Z_p\)，故 \(\Delta_i\in p^h\mathbb Z_p\)。相比之下，若 \(i\ne0\)，\(v_\lambda(X_i)=1\)，因此
\[
 \frac{W_{D,i}}{x^e}=1-k\,\frac{s}{X_i}\,\frac{R^p}{x^e}
         \in1+\lambda^{(ph+1)e-1} O_{E,\mathfrak p}.
\]
取相对范数并作权重一投影给 \(F_P^E((W_{D,i})_{p'})\in p^{ph}\mathbb Z_p\)。这里 \(e\ge4\)，所以 \((ph+1)e-1\) 之后的第一个权重一深度为 \((ph+1)e+1\)。对于 \(i=0\)，前稿算出完整两侧范数的差在 \(p^{h+1}\) 恰有首位。写 \(t_i=F_P^E(\mathfrak T_{a,i}-\mathfrak T_{b,i})\)，归纳为
\[
 \boxed{\qquad b_i\equiv b_0\bmod p^h,\qquad
                 t_i\equiv -b_0\bmod p^h \quad(0\le i<p). \qquad}  \tag{5}
\]
特别地，所有相位的余项差都在 \(p^{h-2}\) 非零，即使单个完整非零相位在 \(p^{ph}\) 前无贡献。合并 \(p\) 个相位后 \(\sum_i b_i/p^{h-1}\equiv2dg\bmod p\)。这个一位变化也可直接从 \(P_{a,\alpha}/P_{b,\alpha}\) 的局部对数算出，因为 \(Z_\alpha\equiv1\bmod\lambda\)，\(e_1(\lambda/Z_\alpha)\equiv-\nu\bmod p\nu\)。因此在 \(h=4\)，逐相位保留 \(p^2\) 非零位，合并后该位被 \(p\) 倍数消去。式 (5) 适用于带有 \(Z_\alpha\) 修正的完整除子。[原两侧差的首位](SECOND_CASE_SIDE_LINEAR_BRANCH_RECIPROCITY.md#3-真实除子的全局分支矩阵) [主理想上的权重一公式](SECOND_CASE_CENTRAL_COFACTOR_BRANCH_NORMS.md#3-两条完整范数的权重一首位)

再提升一位，令 \(U_i=\lambda(\zeta^i-1)/(1-\lambda\zeta^i)\)，定义 \(\kappa_i=e_1(U_i)/(p\nu)\bmod p\)。对 \(L_{a,i}/L_{b,i}\) 的局部对数在 \(c/x\) 处取一次项，得 \(\Delta_i/p^h\equiv-2eg\kappa_i\bmod p\)。二次项的深度至少 \(2he+4\)，\(s\) 项的深度至少 \((ph-1)e+1\)，均不影响该位。由于完整 \(W\) 差在模 \(p^{h+1}\) 下全部消失，
\[
 \boxed{\quad (t_i-t_0)/p^h\equiv2dg\kappa_i\bmod p,\qquad
                         \sum_i\kappa_i=1\bmod p .\quad}          \tag{5a}
\]
用 \(e_1(\zeta^j)=\omega(j)\nu\)，\(\omega(0)=0\)，可直接计算
\[
 \kappa_i\equiv
 \frac1p\sum_{r=1}^{p-1}\sum_{m=0}^r(-1)^m\binom rm
       \bigl(\omega(ir+m)-\omega(i(r-1)+m)\bigr)\pmod p .
\]
这是 \(1/(1-\lambda\zeta^i)\) 的几何级数到 \(U_i\) 的 \(\lambda^p\) 项，后续项的权重一投影在 \(p^2\nu\) 以上。全相位求和给 \(\sum_i U_i=p(\lambda^p-\lambda)/(1-\lambda^p)\)，投影除以 \(p\nu\) 后余 1。故至少一个非零相位和零相位的余项差精确相隔到 \(p^h\) 位，深度四时这一位是 \(p^4\)。

## 4. 剩余分支一次范数与开根条件

下面的例外集合 \(S\) 只依赖 \(p,\alpha\)。它包含 \(p\)、\(B,k,Z_\alpha,1-k\) 的非单位处，以及 \(\Psi\) 的首项、判别式和以下固定数的非单位处，必要时收缩到它们下方的有理素。第 5 节给出 \(\Psi\) 的 \(pe\) 个不同根。

\(\mathfrak P\notin S\) 整除 \(x^m\Psi(z)\) 时，\(x,c\) 均为单位。若 \(x\equiv0\)，由本原性及费马式得 \(c\) 为单位，齐次式以首项 \(-B^p(\lambda c)^m\) 约化。若 \(c=0\) 则用常数 \(1-k\)。\(F\equiv0\) 会使 \(z=\lambda/(1-\zeta^j)\) 于某个 \(1\le j\le e\)，这些点的 \(\Psi\) 值皆非零，见第 5 节。\(D\equiv0\) 或 \(F+c\equiv0\) 会使 \(z=\lambda\)，且 \(\Psi(\lambda)=1-(B\lambda^e)^p\ne0\)。将相应固定值并入 \(S\)。这样 \(x,c,D,F,F+c,n,R,s\) 都为单位，因为 \(c=-nR,\ n^p=ps\)。于是 \(X_i\) 全为单位，且 \(X_i-X_j\) 是单位于 \(i\ne j\)。

由 (1) 的首式或其分子，可见恰有一个 \(W_{D,i}\) 非单位。它的全部重数落在 \(\Psi\) 的唯一匹配根上。无需在整个分裂域取范数。对每个首一不可约因子 \(f\) 选根 \(\tau\)，在 \(E(\tau)\) 上使用 \(f\) 约化后与 \(z\) 同余的唯一一次素。其余根与 \(z\) 的差均为单位，且 \(x\) 为单位，故
\[
 v_{\mathfrak q}(\lambda c-\tau x)=v_{\mathfrak P}(W_{D,i}),\qquad
 N_{E(\tau)/E}\mathfrak q=\mathfrak P .                            \tag{6}
\]
对每个 \(i\) 只选择它的实际素，得到 \((W_{D,i})\) 在 \(S\) 外的精确分解。对于 \(i=0\)，在 \(\tau=Z_\alpha\) 上得到 \(\mathfrak B_{D,0,\alpha}\)，其他根正是余项的支撑。在 \(S\) 内的差仍按 \(\mathfrak T_{D,0}\) 定义计入。

在相位零的分支 \(\tau\)，实际 \(s/x=-B\tau^p/\lambda\)，并有
\[
 \left(\frac{-n}{M_D}\right)^p
       =H_0\,(\tau/Z_\alpha)^p,\qquad
 \left(\frac{M_F}{M_D}\right)^p
       =A_\tau^\ast:=\frac{2\tau-\lambda-B\tau^p}{\lambda}
                  \pmod{\mathfrak q}.
                                                                    \tag{7}
\]
这由 \(n^p=ps\) 与 \(2c=x+y-s\) 得到，\(A_\tau^\ast\) 非零，因为 \(2\tau-\lambda-B\tau^p=0\) 与 \(\Psi(\tau)=0\) 联立会给 \(\tau=\lambda\)，而 \(\Psi(\lambda)\ne0\)。这两条开根及 \(R=-c/n\) 是相位零上完整实际支撑的逐素条件。

## 5. 全纤维在 \(p\) 处的分裂和断点

在 \(E\) 的任一个 \(p\) 位，完备域是 \(F_0=K_\lambda(\pi)\)，\(\pi^e=-\lambda\)，取 \(v_\lambda(\lambda)=1,\ v_\pi=e v_\lambda\)。对单位 \(Z\) 令
\[
 D_0(Z)=\lambda/Z-1+BZ^e,\qquad f_0(Z)=1-(1-\lambda/Z)^p .
\]
有 \(\Psi(Z)=f_0(Z)-D_0(Z)^p\)。模 \(\pi\) 的多项式是 \(1-Z^{pe}\)，由 Hensel 分解为 \(e\) 个互不交叠的剩余圆盘，各有 \(p\) 个根（先计重数）。第 \(j\) 个圆盘以 \(Z_j=\lambda/(1-\zeta^j)\) 为中心，余数 \(j^{-1}\)。

**第一个圆盘。** 写 \(Z=1+\pi^pY\)。多项式分子等于 \(g(\pi^pY)+(w+\zeta-BZ^p)^p-w^p\)，\(w=\pi^pY\)。系数逐项有 \(\zeta-BZ^p\in\pi^{pe+1}O_{F_0}[Y]\)，因为 \(Z,Z_\alpha\) 都在 \(1+\pi^p O_{F_0}[Y]\) 内。最后两项之差的系数赋值至少 \(e^2+2pe+1=p^2+2e^2\)。而 \(g(\pi^pY)/\pi^{p^2}\) 约化为 \(Y^p-Y\)，由 \(g'(0)=p(1-\zeta^{-1})\) 和其余中间系数的赋值得到。故第一圆盘的 \(p\) 个根都在 \(F_0\)，简单，且对每个 \(\beta\in\mathcal A\) 恰有一根 \(\tau_\beta\) 满足
\[
 v_\pi(\tau_\beta-Z_\beta)\ge p+2e^2,\qquad
 [A^\ast_{\tau_\beta}]=[(1+2\lambda\beta)/\lambda]
                       \quad\text{于 }F_0^\times/F_0^{\times p}.   \tag{8}
\]
第二式由 \(\lambda A^\ast_{\tau_\beta}-(1+2\lambda\beta)
=2(\tau_\beta-Z_\beta)+\zeta-B\tau_\beta^p\) 得到。比值在 \(1+\pi^{pe+1}O_{F_0}\)，在该深度可用对数除以 \(p\) 后取指数，所以是 \(p\) 次幂。\(\tau_\alpha=Z_\alpha\)。此外 \(Z_1=1\) 本身不在纤维上，因为 \(D_0(1)=B-\zeta\ne0\)。若相等，\(Z_\alpha\) 将为距离 1 至少 \(\pi^p\) 的非平凡 \(p\) 次单位根，与其赋值 \(v_\pi(\xi-1)=e\) 矛盾。

**其余圆盘。** 对 \(j\ne1\)，有 \(D_0(Z_j)\equiv(j-1)\lambda/2\bmod\lambda^2\)。用 \(Z_j\equiv j^{-1}(1+(j-1)\lambda/2)\bmod\lambda^2\)、\(B\equiv1-\lambda\bmod\lambda^2\) 展开得到，且 \(f_0(Z_j)=0\)。由于 \(D_0'\equiv-j\) 为单位，圆盘内有唯一 \(D_0\) 的零 \(Z_j^0\)，且 \(v_\lambda(Z_j^0-Z_j)=1\)。有 \(v_\lambda(f_0(Z_j^0))=p+1\)，因为在 \(Z_j\) 处 \(f_0\) 的线性项在这个深度取到唯一最小值。具体地，设 \(\epsilon=\lambda/Z_j-\lambda/Z_j^0\)，\(v_\lambda(\epsilon)=2\)，则 \((1-\lambda/Z_j^0)^p=(\zeta^j+\epsilon)^p\)，一阶项赋值 \(e+2\)。

在 \(Z_j^0\) 附近 \(f_0'\) 的赋值为 \(p\)，其他 Taylor 系数至少为 \(p\)，后一事实来自 \(f_0=\sum_{i=1}^p(-1)^{i+1}\binom pi\lambda^i Z^{-i}\)。设根的距离 \(t=v_\lambda(Z-Z_j^0)>0\)，则左边 \(D_0(Z)^p\) 的值为 \(pt\)。若 \(t<1\)，右边的值为 \(p+t\)，两者不相等。若 \(t=1\)，右边至少 \(p+1>pt\)。故 \(t>1\)，右边恰为 \(p+1\)，得到 \(t=(p+1)/p\)。这个分母证明每一圆盘给一个不可约的全分歧次数 \(p\) 因子。论证在任意有限不分歧扩张后仍成立。

在这一个次数 \(p\) 根域内，取一根 \(Z_*\)，令 \(Z=Z_*+\pi^p V\)。减去 \(Z_*\) 处的等式并除以 \(\pi^{p^2}\)，取 \((D_0^p-f_0)\) 的约化，得到 \(-j(V^p-jV)\)。因为 \(D'_0\equiv-j\)、\(f_0'/\pi^{pe}\equiv-j^2\)，其余项严格更深。\((D_0)^p\) 中的混合项相对于 \(\pi^{p^2}\) 的差至少为 \(e-(p-1)/(pe)>0\)，这是用 \(v_\lambda(D_0(Z_*))=(p+1)/p\) 得到的。\(V^p-jV\) 的 \(p\) 个根简单，在 \(\mathbb F_{p^{\operatorname{ord}(j)}}\) 内恰全部出现。故不分歧扩张到该剩余域后，这一个度 \(p\) 根域就已经分裂整个 \(j\) 块，且任两根差的 \(v_\pi\) 为 \(p\)。在该度 \(p\) 扩张中，归一化赋值下
\[
 v(Z_*-Z_j^0)=p^2-1,\qquad v(Z_*-\sigma Z_*)=p^2
                        \quad(\sigma\ne1).
\]
一致化素 \(\pi^p/(Z_*-Z_j^0)\) 的相对差赋值为 1。因此上、下断点同为 1。

合并所有圆盘的分裂域，在 \(F_0\) 的不分歧 \(e\) 次扩张 \(U\) 上得到 \((\mathbb Z/p)^{p-2}\)，只在上断点 1 分歧。确切秩来自剩余 Frobenius 在第 \(j\) 个惯性方向上的特征值 \(j\)：以约化的根差 \(V\) 标记平移，Frobenius 作用为 \(V\mapsto V^p=jV\)。惯性群嵌入这些循环 \(p\) 方向的乘积，满射到各方向，因特征值互异且 \(e\) 与 \(p\) 互素而等于该乘积。不分歧部分正好次数 \(e\)，因为各块的根差产生剩余域 \(\mathbb F_{p^{\operatorname{ord}(j)}}\)，其中有一个 \(j\) 的阶为 \(e\)。这里用上分歧群与商相容来判断各循环子域及整个合成域的断点。[上分歧群与商](https://math.ucla.edu/~sharifi/notes/algnum-ch06.html)

上述局部分裂域对所有非零原标签相同。在 \(\alpha,\delta\) 两标签间，\(B_\delta-B_\alpha\) 的赋值为 \(p+1/e\)，因为 \(Z_\delta-Z_\alpha\) 的赋值为 \(p/e\)，见第 6 节。在任一 \(j\ne1\) 块的 \(\alpha\)-根 \(Z_*\) 处作同一个 \(Z=Z_*+\pi^p V\) 代入。\(\Psi_\delta-\Psi_\alpha\) 来自 \(D_0^p\) 的改变，其变量扰动为 \((B_\delta-B_\alpha)Z^e\)。\(\alpha\) 的 \(D_0\) 的系数赋值至少 \((p+1)/p>1\)，故这项改变的系数赋值大于 \(p^2/e\)。可以逐项用二项式验证，混合项的赋值至少 \(e+(p-1)(p+1)/p+(p+1/e)\)，纯扰动项更深。除以 \(\pi^{p^2}\) 后，两多项式有同一个简单剩余根集合。所以 \(\delta\) 的这个块也在 \(\alpha\) 的局部分裂域中分裂。第一块始终在 \(F_0\)，对称交换两标签得两域相等。

## 6. 所有标签及两侧的支撑分离

现在让上标 \(\alpha\) 遍历非零旧标签，写 \(\Psi_\alpha,B_\alpha,D_0^\alpha,W_{D,i}^{\alpha}\)。在相位 \(i\) 的实际支撑上，除去第 4 节的坏素，有 \(z\equiv\tau\) 对某个 \(\Psi_\alpha\) 的根，且
\[
 F/x\equiv -\zeta^{-i}(\tau/\lambda)D_0^\alpha(\tau),\qquad
 (F+c)/x\equiv (\tau/\lambda)(1-\zeta^{-i}D_0^\alpha(\tau)).
\]
在固定的特征零根上，每个 \(v_\lambda(D_0^\alpha(\tau))>0\)。所以对面的归一化坐标
\[
 z^\dagger=\frac{\lambda}{1-\zeta^{-i}D_0^\alpha(\tau)}
\]
恰有 \(v_\lambda(z^\dagger)=1\)，而所有 \(\Psi_\delta\) 的根都有赋值 0。事实上 \(\Psi_\delta(z^\dagger)\) 是 \(p\) 局部的单位，因为其余项带 \(z^\dagger\)，常数 \(1-k_\delta\) 是单位。把这些非零固定值和分母的非单位处加入 \(S\)，便排除对边所有 \(W_{F,j}^\delta\) 的共同支撑。

在同一侧，两个不同的 \((\alpha,i),(\delta,j)\) 若同时出现，则需要
\[
 (B_\delta-B_\alpha)\tau^e
          =(\zeta^{j-i}-1)D_0^\alpha(\tau)
\]
在相应剩余域中成立。它在特征零的每个固定根上都不成立。若 \(\alpha=\delta\) 且 \(i\ne j\)，须有 \(D_0^\alpha(\tau)=0\)，但 \(f_0\) 的单位零点 \(Z_\ell\) 均不在纤维上。若 \(\alpha\ne\delta\)，由不同截线标签的首项知 \(v_\lambda(Z_\delta-Z_\alpha)=p/e\)，故 \(v_\lambda(B_\delta-B_\alpha)=p+1/e\)，用二项式展开即可。\(i=j\) 此时右端为零。若 \(i\ne j\) 则须 \(v_\lambda(D_0^\alpha(\tau))=e+1/e\)。实际可能深度只有
\[
 \frac{p+1}{p},\qquad \frac pe,\qquad p+\frac1e .
\]
第一项来自第 5 节的野块。第二项来自 \(\tau_\beta\)（\(\beta\ne0\)）的 \(v_\lambda(\tau_\beta-1)=p/e\)、\(D_0^\alpha(1)\) 的赋值 \(p+1/e\) 和 \(D_0^\alpha{}'(1)\) 为单位。第三项来自 \(\tau_0\) 与 1 的距离至少 \(\pi^{p+2e^2}\)，高于 \(D_0^\alpha(1)\) 的深度。三项皆不同于 \(e+1/e\)。把上述非零差的非单位处加入 \(S\)，得到所有 \(2pe\) 个 \((W_{D,i}^{\alpha})\) 在 \(S\) 外两两互素。该断言保留各自重数，只限制交集。

## 7. 与权重一塔的交域及范围

设 \(L/E\) 为一个或全部 \(\Psi_\alpha\) 的分裂域的合成域，\(K_s=\mathbb Q(\mu_{p^s})\)，\(s\ge2\)，\(M_j/K\) 为 \(F_P\bmod p^j\) 的循环域。\(L\) 的 \(p\) 处分裂域含 \(U\) 且在其上只有断点 1。另一方面，在 \(U\) 上 \(p^{1/p}\) 的断点为 \(pe\)，因为 \(v_\pi(p)=e^2\) 不被 \(p\) 整除。用 \(p^{a/p}\pi^b\)、\(ae^2+bp=1\) 为一致化素，其非平凡共轭的比值为非平凡 \(p\) 次单位根，得到该断点。对于深度 \(m_0<pe,\ p\nmid m_0\) 的单位 \(u\)，同样计算可知 \(U(u^{1/p})\) 的断点为 \(pe-m_0\)。根与 1 的差赋值为 \(m_0/p\)，并可用 \((u^{1/p}-1)^a\pi^b\) 作一致化素。特别地 \(\zeta^{1/p}\) 的断点为 \(e^2\)。

在 \(U\) 上，\(L\) 的局部分裂域与 \(U(\mu_{p^s})\) 相离，因为后者的首层断点 \(e^2>1\)。两者合成域的每个度 \(p\) 子域都已落在其指数 \(p\) 商，断点至多 \(e^2\)。它们不能包含 \(U(p^{1/p})\)。因 \(M_1=K(p^{1/p})\) 且 \(M_j/K\) 循环，这给
\[
 [LK_s M_j:LK_s]=p^j.
\]
在 \(LK_s\) 上即使同时取全部 \(A^\ast_\tau\) 的 \(p\) 次根和 \(H_0^{1/p}\)，新增扩张指数为 \(p\)，与 \(M_j\) 的交域也至多首层。

若只取一个 \(\tau=\tau_\beta\)，\(\beta\ne0\)，则连首层也相离。确实，由 (8) 及[四条局部 Kummer 类](SECOND_CASE_CENTRAL_COFACTOR_BRANCH_NORMS.md#4-单个非尖点的开根域与权重一塔相离)，在 \(U\) 上 \([H_0],[A^\ast_\tau],[\zeta],[p]\) 的张成有一个赋值方向和深度 \(e,2e,2e+1\) 的三个单位方向。每个非零方向的断点至少 \(pe-(2e+1)>1\)，按上一段的计算。因此这整个指数 \(p\) 域和 \(L\) 的局部分裂域在 \(U\) 上相离。它与 \(L\) 的局部分裂域再加 \(U(\mu_{p^s})\) 的交域仅为 \(U(\zeta^{1/p})\)，因为任何共同子域都收缩至指数 \(p\) 商。于是 \(p^{1/p}\) 在加上 \(H_0^{1/p},(A^\ast_\tau)^{1/p}\) 后仍不出现，全球交域也不含首层。

因此在真正的剩余分支 \(\tau_\beta\)（任取 \(\beta\ne0,\alpha\)），即使固定素在 \(LK_s\) 及两条自然开根上完全分裂，Chebotarev 仍允许 \(F_P\bmod p^j\) 为任意指定值。可选绝对剩余次数一并避开 \(S\)。在这样的素，归一化 \(x=1\)，取 \(z=\tau_\beta+\ell^w\) 并沿非零 \(F\) 的简单根提升费马式，按 (7) 提升 \(M_F,n\)，取 \(R=-c/n\)。式 (6) 给该残余分支的重数恰为 \(w\)，而原来的指定分支是单位。对所有根，\(\Psi(\tau)=0\) 时 \(W_0\) 与 \(L_{D,0}\) 同时为零只可能在 \(\tau=Z_\alpha\)：由 (2) 得 \(\tau^p=Z_\alpha^p\)，再用原截线各 \(Z_\beta^p\) 两两不同。这个局部构造容许真实余项分支上的首位非零。[Kummer 理论](https://www.jmilne.org/math/CourseNotes/FT.pdf) [Chebotarev 密度定理](https://www.jmilne.org/math/CourseNotes/CFTc.pdf)

强制的整体限制仍在 (5) 的 \(t_i\)。外部的局部选根信息和全纤维的浅分歧不能单独迫使某个 \(t_i\) 的首位消失。若用整个 \(L/E\) 扩张下拉，理想范数乘 \([L:E]\)，其 \(p\) 部至少 \(p^{p-2}\)，来自第 5 节。式 (6) 保留每个实际素的完整重数，但须另有约束才能控制这些一次素的总和。一般第二情形及第一情形的全局证明均仍有缺口。

[复算程序](verify_central_cofactor_phases.py)逐项核查 29 个相位提升、53 个第一圆盘的系数测试、43 个野块中心及五组 \(\kappa_i\) 向量。\(p=5\) 时，\(\kappa_i\) 向量为 \((0,0,0,0,1)\)。在 \(\ell=9001,28751,105251\) 的三处真余项分支，原截线对应因子为单位，保留三条整数线性幂的当地版本及 \(R=-c/n\)。其 \(F_P\bmod125\) 分别为 \(84,114,114\)，模 \(5\) 均非零。有限测试检验恒等式及局部模型的符号和重数，分歧断点与交域的全称推导见第 5、7 节。

[原中央因子给出的共同范数](SECOND_CASE_PHASE_NORM_AND_CENTRAL_COORDINATES.md)在同一实际相位域中实现 (4) 的余除子，保留坏素，进一步给出两侧配对及全部相位范数的精确整除范围。
