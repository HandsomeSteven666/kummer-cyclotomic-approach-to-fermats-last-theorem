# 同时伸缩分子、分母标签的行列式与三权严格下降

设 \(p\) 为奇素数，\(F=\mathbf Q(\zeta_p)^+\)，\(g=(p-1)/2\)，\(\Gamma=(\mathbf F_p^\times)^2\)。标签 \(a\) 按模 \(\{\pm1\}\) 取，\(x_a=(2-\zeta_p^a-\zeta_p^{-a})^{-1}\)。第二情形规范实态决定同一参数 \(t=AB/(A+B)^2\) 和各个 \(n_a=(A+B)^2(x_a-t)\)。以下判据只须检验一条边及所选权的子集和。它适用于从整数起点出发的每一个规范后继。

## 1. 同时伸缩的一条边

设 \(R\) 为项目使用的实不分歧根式空间。取纯权基 \(U_j\)（\(1\le j\le r=\dim R\)），各自的权记成 \(2\alpha_j\)。取 \(r\) 个纯权 \(2m_i\) 的实圆分 \(p\)-单位输入 \(z_i\)。沿用 \(B_{z_i}(c,U)\) 表示杯积 \((z_i,c)_S\) 在 \(U\) 上的 Artin 值。要求 \(B_{z_i}(R,R)=0\)，例如可选 \(m_i+\alpha_j+\alpha_l\not\equiv1\bmod g\) 对每对 \(j,l\) 成立的行。写 \(M(c)_{ij}=B_{z_i}(c,U_j)\)，\(r_i=1-m_i\bmod g\)。[整体补数的逐边零化](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md) · [真实分母与平均类，第 4 节](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

固定 \(a\ne\pm b\)，置 \(D_{ab}=[x_a-x_b]-2[p]\)，方括号表示模 \(p\) 次幂的类。令 \(A_e=M(D_{ab})\)。对 \(Y=c^2\in\Gamma\)，同一状态上每条边 \((ca,cb)\) 的补数矩阵是
\[
 M(n_{ca}/n_{cb}-1)
   =\operatorname{diag}(Y^{r_i})A_e\operatorname{diag}(Y^{-\alpha_j})-C.
 \tag{1}
\]
矩阵 \(C\) 与 \(c\) 无关。事实上写 \(P_b=[x_b-t]\)、\(\bar P=g^{-1}\sum_bP_b\)，则 \(P_{cb}-\bar P\in R\)，故 \(C=M(\bar P-2[p])\)。补数类为 \([x_{ca}-x_{cb}]-P_{cb}\)，得 (1) 的常数项。另一方面 \(D_{ca,cb}=\sigma_cD_{ab}\)，其中 \(\sigma_c(\zeta_p)=\zeta_p^c\)。第 \(i,j\) 项只读取半权 \(r_i-\alpha_j\)，故该项恰乘 \(Y^{r_i-\alpha_j}\)。这里实态参数 \(t\) 无需被 \(\sigma_c\) 固定。

以下的满阶频率判据是已有同步缩放论证的一个直接形式。原论证还允许满阶频率与真子式同频，再沿不同标签比作线性分离。这里将频率条件用于第 3 节的三权实例。[原同步缩放公式，第 10 节式 (14)–(16)](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

**满阶频率判据。** 在 \(\mathbf Z/g\) 中令
\[
  \mathcal S_q=\left\{\sum_{i\in I} r_i-\sum_{j\in J}\alpha_j:
                    |I|=|J|=q\right\},\quad \mathcal S_0=\{0\}.
\]
若 \(\det A_e\ne0\)，且 \(\mathcal S_r=\{w\}\) 与 \(\bigcup_{q<r}\mathcal S_q\) 不交，则每个规范实态，都有一条 \((ca,cb)\) 使 \(n_{ca}/n_{cb}\) 在 \(F\) 中有 \(p\) 次根。因此第二情形成立。

证明中，把 (1) 的行列式按取自第一项矩阵的行集 \(I\)、列集 \(J\) 展开。每项都是 \(Y^{\sum_I r_i-\sum_J\alpha_j}\) 乘 \(A_e\) 的相应子式、\(-C\) 的互补子式和一个符号。全体行列都选入时，频率 \(w\) 的系数恰为 \(\det A_e\)，其余项的频率均避开 \(w\)。由于 \(\Gamma\) 的不同字符在 \(\mathbf F_p\) 上线性无关，此行列式不可能在全部 \(Y\) 上为零。逐边零化定理给 \(M(n_{ca}/n_{cb}-1)[n_{ca}/n_{cb}]=0\)，可逆时该比值在 \(F\) 开根。其后继的根理想由 \(J_0\prod_iJ_i\) 变为 \(J_0^2\)，不同素因子数严格减少。在可达态中取支撑最小者即得矛盾。[原域后继与严格减少，第 1 节](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

还能给出可选边数。将 \(\bigcup_{0\le q\le r}\mathcal S_q\) 的代表在模 \(g\) 圆周上从小到大排列；若相邻两点相距 \(L\)，乘一个字符就能将全部支撑放入 \([0,g-L]\)。移位后的行列式由次数至多 \(g-L\) 的非零多项式表示，故至少有 \(L\) 个 \(Y\) 使补数矩阵可逆。此处按有向标签对计数。

## 2. 整数起点的一条生成轨道

在假想整数解的第二情形平衡边上，\(\prod_b(x_b-t)=-p^{-1}(C_0/(A+B))^p\)，其中 \(A^p+B^p=-C_0^p\)。故 \(\bar P=2[p]\)，(1) 的常矩阵为零。只要 \(A_e\) 可逆，所有同步伸缩边都已开根，此处无需子集和的分离条件。若 \((a/b)^2\) 生成 \(\Gamma\)，这些边连接所有标签，沿路径相乘即得整数态的全部范数比都在 \(F\) 开根。一般后继要重新使用第 1 节的判据。[整数轨道的平凡分量，式 (4a)](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

## 3. 指数 491 的三维证书

取 \(p=491,\ g=245\)。实根式权为 \(292,336,338\)，各分量一维。三个不规则指标和相对类数的 \(491\)-赋值三已有独立计算。Herbrand–Ribet 定理保证三条负类群权都出现，故该赋值又使每条权至多一维。[不规则权和相对类数复算，第 8 节](SECOND_CASE_THREE_WEIGHT_SQUARE.md)

选辅助权 \(0,2,4\)，即 \(m_i=0,1,2\)。可能共振的辅助权 \(2-k_j-k_l\bmod490\) 为 \(306,308,310,352,354,398\)，因此 (1) 适用。以 \(z_i=e_{2m_i}[1-\zeta_{491}]\)，每条根式权的第一个杯积归一化为一。Sharifi 推论 5.9 保证实际杯积在每条目标权非零，以 McCallum–Sharifi 式 (21) 及交替性可独立复算。对每个 \(k=292,336,338\)，未知数 \(x_{j,k}\) 按全部奇数 \(j=1,3,\ldots,489\) 排列；取 \(244\) 条偶下标关系与 \(245\) 条交替关系，在 \(\mathbf F_{491}\) 中消元，各得秩 \(244\)。取 \(x_{1,k}=1\)，行 \(m=0,1,2\) 使用的下标依次为 \(1,489,487\)。所得数值与作者公布的三行相符。[Sharifi，推论 5.9](https://arxiv.org/pdf/math/0501236#page=27) · [McCallum–Sharifi，式 (21) 与定理 5.1](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=13) · [作者公布的归一化表](https://www.math.ucla.edu/~sharifi/pairs)

对应的系数矩阵、有效半权矩阵分别为
\[
  (c_{ij})=\begin{pmatrix}1&1&1\\176&395&181\\194&473&55\end{pmatrix},
  \qquad (h_{ij})=\begin{pmatrix}100&78&77\\99&77&76\\98&76&75\end{pmatrix}.
\]
沿 \(e=(2,1)\)，第 \(i,j\) 项由
\[
   c_{ij}\left(3^{2h_{ij}}+1-2\cdot2^{2h_{ij}}-2\right)\pmod{491}
\]
给出。由此
\[
 A_e=\begin{pmatrix}279&363&425\\344&444&328\\142&377&440\end{pmatrix},
 \qquad \det A_e=446\bmod491 .
\]
半权为 \(\alpha_j=146,168,169\)，而 \(r_i=1,0,-1\)。真子式与完整行列式的频率分别是
\[
\begin{aligned}
 \mathcal S_0&=\{0\},\\
 \mathcal S_1&=\{75,76,77,78,98,99,100\},\\
 \mathcal S_2&=\{152,153,154,174,175,176,177\},\\
 \mathcal S_3&=\{7\}.
\end{aligned}
\]
总支撑已经在 \([0,177]\)，且频率七的系数为 \(446\)。因此**每个规范实态中，至少 \(245-177=68\) 个分母标签 \(c\) 使 \(n_{2c}/n_c\) 在原实域有 \(491\) 次根**。任取其中一对可继续严格下降。在整数起点所有 \(245\) 条这类边都可开根。因 \(245=5\cdot7^2\) 且 \(4^{49}=381,\ 4^{35}=138\bmod491\)，\(4\) 的阶是 \(245\)，于是整数起点的所有标签比均可开根。第一情形由相对类秩三和 Eichler 定理另行排除。[Gras，定理 3.14](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24)

对一般三个权，本判据留下两个具体的算术条件，即有一条边给出非零三阶子式，且能选取辅助权使完整行列式的频率与所有真子式分开。这里没有推出每个三权谱都存在这样的选择。第一情形虽有相同的整数平均公式，但不同标签比不满足这里的野局部开根条件，故式 (1) 用于下降时限于第二情形。
