# 多个变号根式方向的对合下降与奇异矩阵张成空间

设素数 \(p\equiv1\bmod4\)，记 \(K=\mathbf Q(\zeta_p)\)、\(F=K^+\)、\(g=(p-1)/2\)。令 \(\sigma\) 为 \(F\) 上的阶二自同构，取 \(v^2=-1\bmod p\) 表示它。实不分歧根式空间按此对合分解为 \(R=R_+\oplus R_-\)。以下设 \(d=\dim R_->0\)。所得判据专用于第二情形。第一情形整数边通常已经在野完成处不能开根，未取得这里使用的 \(R_-\) 值。

## 1. 对合边的矩阵可以先取不变部分

取有限维实测试空间 \(Z\)，其元素的 \(p\) 外赋值均为 \(p\) 的倍数。固定 \(\zeta_p\) 识别字符值，写
\[
 M(y):R_-\longrightarrow Z^\vee,\qquad
 (M(y)u)(z)=\chi_u((z,y)_S).
\]
对任一 \(\sigma(t)=t\) 的规范实态，置 \(t=AB/(A+B)^2\)、\(x_b=(2-\zeta_p^b-\zeta_p^{-b})^{-1}\)。以 \(X=b^2\in\Gamma=(\mathbf F_p^\times)^2\) 作标签，记
\[
 P_X=[x_b-t],\quad C_X=[x_{vb}-x_b],\quad D_X=C_X-2[p],\quad
 \bar P=g^{-1}\sum_X P_X,\quad P_X^+=(P_X+P_{-X})/2 .
\]
这里 \(P_X^+-\bar P\in R_+\)，因为 \(P_X-\bar P\in R\)、\(P_{-X}=\sigma P_X\)，且平均 \(\bar P\) 由 \(\sigma\) 固定。设
\[
 U_X=P_{-X}-P_X=[n_{vb}/n_b]\in R_-,\qquad
 B_X=M(P_X^+-C_X),\qquad Q=M(\bar P-2[p]).
\]
以下三个式子在固定的行、列空间上同时成立。
\[
 B_X U_X=0,\qquad \frac1g\sum_{X\in\Gamma} B_X=Q,\qquad
 Q'=2B_X\quad\text{沿任一实际开根的对合边}.                   \tag{1}
\]
事实上 \(w=n_{vb}/n_b-1\) 满足 \([w]=C_X-P_X\)，补数零化等式给 \(M(P_X-C_X)U_X=0\)。由在两根式槽中的交替性，\(M(U_X)U_X=0\)，故可加上 \(M(U_X)/2\) 而保持该等式。这一步对 \(M(R_-)\) 中其余矩阵没有消失要求。又 \(C_X=C_{-X}\)，因为交换相减次序只多 \([-1]=0\)。圆分差的平凡权为 \(2[p]\)，全标签平均即为 \(2[p]\)，于是得第二式。开根时 \(U_X=0\)，故 \(P_X=P_X^+\)。取唯一实根 \(r^p=n_{vb}/n_b\) 后，后继参数 \(-r/(r-1)^2\) 仍对合不变，且 \(\bar P'=2[p]-2[r^p-1]\)，给出第三式。其高度为右端根理想的不同素理想数，每次这样的开根严格降低高度。[补数零化与交替性的证明，第 9–10 节](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md) · [均值与后继，第 4 节](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md) · [支撑严格减少及 \(J_i\) 非平凡，第 1–2 节](SECOND_CASE_INVOLUTION_DESCENT.md)

## 2. 奇异矩阵张成空间与整数初态

在 \(\operatorname{Hom}(R_-,Z^\vee)\) 中置
\[
 \mathcal T=M(R_+)+\operatorname{span}\{M(D_X):X\in\Gamma\},\qquad
 \mathcal N=\operatorname{span}\{L\in\mathcal T:\ker L\ne0\}.
\]
记 \(\pi:\mathcal T\to\mathcal T/\mathcal N\)。允许测试行数大于 \(d\)。由定义，\(\pi(L)\ne0\) 就保证 \(L\) 单射。

**定理。** 假设一个对合态满足 \(Q\in\mathcal T\)。若存在 \(X\) 使 \(\pi(B_X)\ne0\)，则该态导出矛盾。特别地，假想整数初态必有全部 \(B_X\in\mathcal N\)。

**证明。** 分解
\[
 B_X=Q+M(P_X^+-\bar P)-M(D_X)                                  \tag{2}
\]
给出 \(B_X\in\mathcal T\)。若 \(\pi(B_X)\ne0\)，则由单射性及 (1) 得 \(U_X=0\)，在 \(F\) 内开根。后继 \(Q'=2B_X\in\mathcal T\) 的商像非零，以 (1) 在商中取平均，后继至少还有一个商像非零的 \(B_Y\)。重复即给非负整数高度的无限严格下降。整数反例的 \(\bar P=2[p]\)，故 \(Q=0\) 满足起始条件。证毕。

这一步允许非零非单射矩阵。任何在 \(\mathcal T\) 的全部非单射矩阵上为零的线性读数，都通过 \(\mathcal T/\mathcal N\) 分解。当 \(\mathcal N=\mathcal T\) 时，这一平均论证没有非零线性读数可传递；切换测试行会改变这两个空间。

**整数初态的精确检验。** 令 \(e_s\) 表示权 \(s\) 的射影，\(\theta_s=e_s[1-\zeta_p]\)。非平凡不变偶权的标准代表组成集合 \(I=\{4,8,\ldots,p-5\}\)。对 \(s\in I\) 置
\[
 \gamma_s=(v+1)^s+(v-1)^s-2v^s-2
          =2^{s/2+1}(-1)^{s/4}-4 .
\]
圆分差公式给 \(D_X=\sum_{s\in I}\gamma_s X^{s/2}\theta_s\)。在整数初态 \(P_X=\sigma_bP_1\)，且 \(e_sP_1=e_s[n_1]\in R_s\) 对 \(s\in I\) 成立，因 \(n_1=(A+B)^2(x_1-t)\) 且 \(A+B\) 有理。投影到不变部分并消去平凡权，得到
\[
 B_X=\sum_{s\in I} X^{s/2}
        \{M(e_s[n_1])-\gamma_s M(\theta_s)\}.                    \tag{3}
\]
不同 \(s\) 给出 \(\Gamma\) 的不同特征。故整数反例必须逐项满足
\[
 M(e_s[n_1])-\gamma_s M(\theta_s)\in\mathcal N
                       \qquad(s\in I).                            \tag{4}
\]
所有系数都属于 \(\mathcal T\)，圆分项可由 \(M(D_X)\) 作傅里叶投影得到。若有一权满足
\[
       \gamma_s M(\theta_s)\notin\mathcal N+M(R_s),
                                                                    \tag{5}
\]
便可从整数反例推出矛盾。这里的 \(R_s\) 是整条环境特征空间，(5) 因而可在给定 \(p\) 后独立于未知坐标核验。取 \(d=1\) 时，非单射矩阵只有零，恢复一个变号方向的平均传递。[圆分差的各权系数，第 4 节](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md) · [一维传递](SECOND_CASE_PROPAGATION_OF_AN_INVOLUTION_CUP_VALUE.md)

## 3. 共用上三角形时，两条固定对合边足够

设选取 \(d\) 行以及 \(R_-\) 的一组基，可将 \(\mathcal T\) 表为方阵。若某可逆对角阵 \(H\) 及严格上三角空间 \(\mathfrak u\) 满足 \(\mathcal T\subset\mathbf F_p H+\mathfrak u\)，则 \(\mathcal N=\mathcal T\cap\mathfrak u\)。事实上矩阵的行列式为 \(\alpha^d\det H\)，其中 \(\alpha\) 是它沿 \(H\) 的唯一系数。

**纯权双边推论。** 取 \(R_-\) 的基向量权 \(k_1,\ldots,k_d\)，允许计重。固定 \(s_0\in I\)，令第 \(i\) 个测试向量的纯权为 \(\ell_i\equiv2-k_i-s_0\bmod(p-1)\)。假定

1. \(\gamma_{s_0}\ne0\)，并且 \(M(\theta_{s_0})\) 的 \(d\) 个对角元全非零。
2. \(M(R_+)\) 的全部对角元为零。
3. 把所有 \(\gamma_s M(\theta_s)\) 及 \(M(R_+)\) 中出现的非零非对角位置 \(ij\) 画为箭头 \(i\to j\)，所得有向图无环。

则预先选择任意两个满足 \(X_1^{s_0/2}\ne X_2^{s_0/2}\) 的平方标签，即可从假想整数起点每步沿这两条对合边之一严格下降。

**证明。** 按拓扑次序同时置换行列，全部所列矩阵均为上三角。由选权等式 \(\ell_i+s+k_i\equiv2\)，第 \(i\) 个对角元只能读 \(s=s_0\)；取 \(H=\operatorname{diag}M(\theta_{s_0})\)。于是每个 \(\mathcal T\) 元有上段的形式。记其沿 \(H\) 的系数为 \(\alpha\)。由 (2) 得
\[
       \alpha(B_X)=\alpha(Q)-\gamma_{s_0}X^{s_0/2}.
\]
两个所选标签的右端互异，故至少其一为非零并强制开根。后继 \(Q'=2B_X\in\mathcal T\)；从初态 \(Q=0\) 归纳即证。因为 \(0<s_0/2<g\)，确有这样的两标签。若允许全部标签，每态至少有 \((g-\gcd(g,s_0/2))/2\) 条无序对合边通过检验，每个无序对恰对应 \(X,-X\)。第二项假设在 \(R_{s_0}=0\) 时由选权自动成立。第三项是对实际读数的条件，一般指数尚需确定相应杯积。

## 4. 指数 157 的二维上三角实例

此处 \(R=R_-\) 的两条单重线权依次为 \(62,110\)，\(R_+=0\)。取实圆分测试行的权依次为 \(144,96\)，取各权的标准投影 \(\theta_{144},\theta_{96}\)。采用 \(x_{1,k}=1\) 的根式基定标，\(x_{i,k}\) 定义为先输入下标 \(i\) 的圆分单位的杯积读数，行权 \(\ell\) 所对应的 \(i=1-\ell\bmod156\)。由 \(s\equiv2-\ell-k\bmod156\) 得

| 测试权 | 根式权 \(62\) 的 \((s,x_{i,62})\) | 根式权 \(110\) 的 \((s,x_{i,110})\) |
|---:|---:|---:|
| \(144\) | \((108,107)\) | \((60,92)\) |
| \(96\)  | \((0,156)\) | \((108,103)\) |

这些值可直接由 McCallum–Sharifi 式 (21) 及 \(x_{i,k}=-x_{k-i,k}\) 算出。对 \(k=62,110\) 两组方程的反对称核均为一维，以 \(x_{1,k}=1\) 定标，分别取 \(i=13,61\) 即得上表。该定标确实给出实际非零杯积，使用 Sharifi 对 \(p<1000\) 的定理。实类群及两根式维数采用已核验的 \(p=157\) 数据。[原稿的定标与实根式维数，第 4–5 节](SECOND_CASE_A_WEIGHT_TWO_CUP_PRODUCT_CERTIFIES_A_FIXED_NONNORM_AT_37.md) · [McCallum–Sharifi，式 (21)](https://arxiv.org/pdf/math/0202161) · [Sharifi，推论 5.9](https://arxiv.org/pdf/math/0501236#page=27) · [本地关系矩阵的实现](verify_restricted_cup_16843.py)

平凡权在 \(D_X\) 中为零。由 \(\gamma_{108}=145,\ \gamma_{60}=28\bmod157\)，
\[
 M(D_X)=145X^{54}\begin{pmatrix}107&0\\0&103\end{pmatrix}
          +28X^{30}\begin{pmatrix}0&92\\0&0\end{pmatrix}.
\]
两个特征在阶 \(78\) 的 \(\Gamma\) 上相异，故 \(\mathcal T\) 恰为这两个矩阵张成的平面，\(\mathcal N=\mathbf F_{157}E_{12}\)。因 \(2^{108}=16\bmod157\)，取 \(b=1,2\) 即有不同的 \(X^{54}=b^{108}\)。在这两对 \(\{1,v\},\{2,2v\}\) 的每个已达状态，至少一对可以接着严格下降。若不限这两对，每层三十九对中至少三十六对通过此矩阵检验，因为 \(\gcd(54,78)=6\)。这一实例展示了容许一整条非零奇异矩阵线的全链传递。该指数另有使用全部分母的证明，可以开出全部范数比。[全分母证明，第 5 节](SECOND_CASE_A_WEIGHT_TWO_CUP_PRODUCT_CERTIFIES_A_FIXED_NONNORM_AT_37.md)
