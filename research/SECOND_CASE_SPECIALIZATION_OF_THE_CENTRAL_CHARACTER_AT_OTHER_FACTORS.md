# 第二情形其余非高因子的中心字符与上素理想类

取 \(p\ge7,\ K=\mathbf Q(\zeta_p), F=K^+\)，以及规范化实下降态。固定不同标签 \(a,b\)，令 \(u=n_a/n_b,\ w=u-1\)。以下必要条件的前提为 \([w]_\lambda\ne0,\ u\notin F^{\times p}\)。沿用[次数 \(p\) 域检验，第 3、5–8 节](SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)：\(r^p=u,\ s^p=w\) 取实根，\(M_0=K(r,s)\)，\(T_m=F(sr^m)\)，\(Y_m/T_m\) 是所构造的循环 \(p\) 次扩张。它在有限处不分歧。对 \(m\notin\{0,-1\}\)，它在野素及 \(J_0J_aJ_b\) 上全部分裂。记这些底域素的集合为 \(S_*\)。

### 1. 其余标签的三种分解型【本稿推导】

取 \(c\notin\{a,b\}\)，\(x_i=(2-\zeta_p^i-\zeta_p^{-i})^{-1}\)，置
\[
 \theta=\frac{x_a-x_c}{x_b-x_c},\qquad
 u-\theta=(1-\theta)\frac{n_c}{n_b}.
\]
\(\theta\) 和 \(\theta-1\) 都是实圆分单位。各 \(x_i-x_j\) 只在野素有赋值，且该赋值总为 \(-1\)，由圆分线性差的分解得到。因而对 \(\mathfrak q\mid J_c\) 实际有 \(v_{\mathfrak q}(u-\theta)=p\,v_{\mathfrak q}(J_c)>0\)。该素的剩余域 \(k\) 包含 \(\mu_p\)，因为约去共同因子后 \(-A/B\) 在 \(K\) 的上素约化为 \(\zeta^{\pm c}\)，本来属于 \(k\)。所以 \(\mathfrak q\) 在 \(K/F\) 分裂。选择其中一支，写 \(\xi=\bar\zeta_p\)，用 \(\xi^{e(z)}=z^{(|k|-1)/p}\) 定义 \(e:k^\times\to\mathbf F_p\)。记
\[
 A_{\mathfrak q}=e(\bar\theta),\qquad B_{\mathfrak q}=e(\bar\theta-1).
\]
若二者皆零，另取任意 \(t\in k,\ t^p=\bar\theta\)，定义
\[
 C_{\mathfrak q}=e\left(\prod_{d=0}^{p-1}(\xi^dt-1)^d\right).       \tag{1}
\]
各因子非零。将 \(t\) 改为 \(\xi t\) 时，该乘积的比值为 \((t-1)^p/(\bar\theta-1)\)，故 (1) 不变。改选 \(K\) 中的另一支只涉及本原根及字符规范化，以下零性、例外下标和分解型均保持。

对每个 \(m\in\mathbf F_p\)，在 \(\mathfrak q\) 的全部 \(T_m\) 上素处有如下结论。

| 剩余数据 | \(T_m/F\) 在该素的分解 | \(Y_m/T_m\) 在这些上素的行为 |
|---|---|---|
| \(B_{\mathfrak q}+mA_{\mathfrak q}\ne0\) | 一个不分歧 \(p\) 次素 | 全分裂 |
| \((A_{\mathfrak q},B_{\mathfrak q})\ne(0,0)\)，\(B_{\mathfrak q}+mA_{\mathfrak q}=0\) | \(p\) 个一次素 | 各 Frobenius 字符取遍 \(\mathbf F_p\)，恰有一个全分裂 |
| \(A_{\mathfrak q}=B_{\mathfrak q}=0\) | \(p\) 个一次素 | \(C_{\mathfrak q}=0\) 时全部全分裂；否则全部不分裂且字符取同一非零值 |

**证明。** 记 \(H=\operatorname{Gal}(N^Z/K)\)，其中 \(Z=[G,G']\) 为原构造中最后一个非零交换子群。于是 \(H\) 是阶 \(p^3\)、指数 \(p\) 的 Heisenberg 群，\(M_0/K\) 是其最大阿贝尔子扩张。取 \(\mathfrak q\) 所选 \(K\) 上素的 Frobenius \(g\)，其在 \(H^{\mathrm{ab}}\) 的坐标为 \((A_{\mathfrak q},B_{\mathfrak q})\)。当 \(B_{\mathfrak q}+mA_{\mathfrak q}\ne0\)，\(P_m=KT_m\) 的当地剩余次数已经为 \(p\)，而 \(g^p=1\)，得到第一行。因为 \(K\) 在这里分裂，从 \(K\) 上选定的一支所得行为就是 \(T_m\) 的行为。

若 \(g\) 的阿贝尔像非零且落在 \(B+mA=0\) 直线上，它属于 \(H_m=\operatorname{Gal}(N^Z/P_m)\)。\(H_m\) 是中心的一个阶 \(p^2\) 原像，正号字符在中心上非零。取 \(h\in H\) 在商直线外，\(p\) 个一次素的 Frobenius 可写为 \(h^dgh^{-d}=g[h,g]^d\)。交换子配对为非退化交替型，故 \([h,g]\) 生成中心；字符值各出现一次。

若阿贝尔像为零，\(g\) 在中心。为计算它，写 \(L=K(r),\ \sigma r=\zeta_p r,\ D=\sigma-1\)，构造第二对标签记为 \(i,j\)。原稿第 8 节给 \(N^Z=M_0(\sqrt[p]{R^{D^{p-4}}})\)。将 \(R\) 的四个线性因子写成 \(r-1\) 的共轭，得
\[
 [R^{D^{p-4}}]=
   (i^2-j^2)D^{p-2}[r-1]+k_0 D^{p-1}[r-1]\quad(k_0\in\mathbf F_p).
\]
因 \(D^{p-1}[r-1]=[w]\)，后一项在这里消失。在模 \(p\) 群环中
\[
 D^{p-2}=-\sum_{d=0}^{p-1}(d+1)\sigma^d .
\]
本式与 \(\prod_d(\xi^dt-1)=\bar\theta-1\) 给出前一项的剩余符号为 \(-(i^2-j^2)C_{\mathfrak q}\)。该系数非零，故 \(g=1\) 恰当 (1) 为零。中心元素在 \(H\) 下无异共轭，给出末行。

### 2. 一颗真实素的理想类检验【本稿推导】

取 \(m\notin\{0,-1\}\)，在 \(C_{S_*}(T_m)/p\) 中读上表的 \(p\) 个一次素。第二行迫使它们的理想类两两不同，其任意两颗之商都给出非零类，且该商在 \(F\) 中的理想范数为单位理想。这是因为同一 \(Y_m/T_m\) 字符在它们上读到不同值。末行若 \(C_{\mathfrak q}\ne0\)，每个一次素的类都非零。故在真实 \(\mathfrak q\) 上，只要证明第二行的两颗上素之商是模 \(S_*\) 的 \(p\) 次幂理想类，或证明末行非零符号对应的一颗上素类是 \(p\) 倍，便排除了开根失败；原域中的根给真正的严格后继。理想类条件允许主化或标记素类关系，并不要求整个 \(T_m\) 的类群消失。

而且不同素间可以合用一条关系。固定 \(m\) 和 \(Y_m/T_m\) 的一个非零字符 \(\psi_m\)。对第二行的每颗 \(\mathfrak q\)，取 \(t_{\mathfrak q}^p=(\bar\theta-1)\bar\theta^m\)，将 \(sr^m\equiv \xi^e t_{\mathfrak q}\) 的一次素记为 \(\mathfrak Q_{\mathfrak q,e}\)。有一个与全部 \(\mathfrak q,e\) 无关的 \(d_m\in\mathbf F_p^\times\)，使
\[
 \psi_m(\mathfrak Q_{\mathfrak q,e+h}/\mathfrak Q_{\mathfrak q,e})
                       =d_m h A_{\mathfrak q}.                         \tag{2}
\]
事实上在 \(H^{\rm ab}\) 固定两坐标，元素 \((x,y)\) 分别使 \(r,s\) 乘 \(\zeta^x,\zeta^y\)。取 \((0,-1)\) 的固定提升，它共轭一个上素时使其分支下标增加一，因为计算新剩余要对 \(sr^m\) 施以逆自同构。其与 \(g\) 的交换子字符是固定非零常数乘 \(\det((0,-1),(A_{\mathfrak q},B_{\mathfrak q}))=A_{\mathfrak q}\)。这里所用的交替型和中心字符在整个域上固定。替换 \(t_{\mathfrak q}\) 只平移下标。故若一项实际理想关系给出
\[
 \prod_{\mathfrak q}
 (\mathfrak Q_{\mathfrak q,e_{\mathfrak q}+h_{\mathfrak q}}/
  \mathfrak Q_{\mathfrak q,e_{\mathfrak q}})^{n_{\mathfrak q}}
       \ \in p\, C_{S_*}(T_m)
 \quad\text{（左侧取理想类）},
\]
就必有 \(\sum_{\mathfrak q} n_{\mathfrak q}h_{\mathfrak q}A_{\mathfrak q}=0\bmod p\)。此处可用原重数 \(n_{\mathfrak q}=v_{\mathfrak q}(J_c)\)；能否取得对应的理想关系仍须证明。一个非零和连同这样的实际关系即可排除该标签对的开根失败。

也可用表中全分裂的素扩大共同范数检验。对两个事先确定的不同 \(j,k\notin\{0,-1\}\)，在 \(S_*\) 上加入其余标签中对这两个下标都全分裂的实际 \(\mathfrak q\)，记所得集合为 \(S'\)。对应的底域线性条件集由 \(S_{*,{\rm lin}}\) 加入所添素中 \(A_{\mathfrak q}=B_{\mathfrak q}=0\) 者组成。双零时 \(T_j,T_k\) 都有一次完成；非双零而能同时加入时，两者在该处的完成都是不分歧 \(p\) 次，底域的不分歧模 \(p\) 字符在其中消失。因此[原稿第 7 节的交集维数及式 (10)–(11)](SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md) 对 \(S'\) 与所述底域集合仍原样成立。未证的是任一最小实态都至少出现一条与这些局部值不相容的实际理想类关系。

### 3. 三阶分解群直接消去中心余项【本稿推导】

设 \(3\mid\operatorname{ord}_p(\ell)\)，其中 \(\ell\) 是 \(\mathfrak q\mid J_c\) 下的有理素。取 \(\langle\ell\bmod p\rangle\) 中一个三阶元 \(\rho\)，选择
\[
                        a=\rho c,\qquad b=\rho^2c.
\]
在本稿的无根及野局部非零假设下，**对每个 \(m\ne\rho^2\)，\(\mathfrak q\) 的所有 \(T_m\) 上素均在 \(Y_m/T_m\) 分裂**。若 \(A_{\mathfrak q}=0\)，同一结论对全部 \(m\) 成立。这无需假设实类数与 \(p\) 互素。对同一个 \(c,\rho\)，结论同时适用于 \(J_c\) 中所有满足三阶分解群条件的素。整数初态的非高素均为 \(1\bmod p\)，此处的三阶条件适用于后继实态。

先证有限域恒等式。令 \(k\) 为含本原 \(p\) 次单位根 \(\xi\) 的有限域，\(z,1-z\) 均为非零 \(p\) 次幂。写 \(C(z)\) 为 (1) 对 \(z\) 的值。因 \(-1\) 是 \(p\) 次幂，改用 \(D_\xi(x)=\prod_{j=0}^{p-1}(1-\xi^j x)^j,\ x^p=z\)，亦有 \(C(z)=e(D_\xi(x))\)。于是
\[
                    C(1/z)=-C(z),\qquad C(1-z)=-C(z).                \tag{3}
\]
第一式取 \(1/x\) 为根，把 \(1-\xi^j/x\) 写成 \(-\xi^j(1-\xi^{-j}x)/x\) 后重排。用到 \(\sum j,\sum j^2\) 都是 \(p\) 的倍数。

为证第二式，取 \(y^p=1-z\)。在 \(k^\times\) 中按循环下标解
\[
                     (1-x\xi^j)b_j=y b_{j-1}.
\]
全部因子非零，\(\prod_j(1-x\xi^j)=y^p\) 使递推相容。有限 Fourier 变换 \(\widehat b_h=\sum_j\xi^{hj}b_j\) 满足 \((1-y\xi^h)\widehat b_h=x\widehat b_{h+1}\)。变换可逆且递推因子皆非零，故每个 \(\widehat b_h\ne0\)。将两组递推分别提升至 \(j\) 次幂并相乘，可得
\[
        D_\xi(x)\equiv\prod_j b_j,\qquad
        D_\xi(y)\equiv(\prod_j\widehat b_j)^{-1}
                       \pmod {k^{\times p}} .
\]
循环矩阵 \(B=(b_{h-j})_{h,j}\) 的特征值是各 \(\widehat b_j\)，次序无关。逐行除以 \(b_h\) 后，第 \(j\) 列为以 \(\xi^h\) 代入的多项式
\[
       y^{-j}\prod_{d=0}^{j-1}(1-x\xi^{-d}T),
\]
其次数为 \(j\)。由 Vandermonde 行列式，\(\det B/\prod_h b_h\) 等于 \(\det(\xi^{hj})\) 乘各列首项系数的积。该积是 \(p\) 次幂，因为 \(\sum j\) 与 \(\sum j(j-1)/2=p(p-1)(p-2)/6\) 都被 \(p\) 整除。Fourier 矩阵的平方为 \(p\) 乘一个置换矩阵，其行列式的平方为 \(\pm p^p\)，故其行列式本身亦是 \(p\) 次幂。这证明 \(\prod_j\widehat b_j\equiv\prod_j b_j\bmod k^{\times p}\)，得到 (3)。

回到实际 \(\mathfrak q\)。取分解群元素 \(\tau\) 使 \(\tau\zeta=\zeta^\rho\)。它在剩余域上为 Frobenius 的某次幂。因 \(\tau\) 循环置换 \(c,a,b\)，有
\[
           \tau\theta=1-1/\theta,\qquad B_{\mathfrak q}
                               =(1+\rho)A_{\mathfrak q}=-\rho^2 A_{\mathfrak q}.
\]
第二式来自 \(e(\tau z)=\rho e(z)\)。若 \(A_{\mathfrak q}\ne0\)，表的第一行便适用于所有 \(m\ne\rho^2\)。若 \(A_{\mathfrak q}=0\)，则两符号均零，需要检查 (1)。按 \(\tau\xi=\xi^\rho\) 在加权乘积内重新编号，得 \(D_\xi(\tau x)\equiv(\tau D_\xi(x))^\rho\bmod k^{\times p}\)，所以 \(C(\tau\bar\theta)=\rho^2 C(\bar\theta)\)。另一方面 (3) 给 \(C(1-1/\bar\theta)=C(\bar\theta)\)。因 \(\rho^2\ne1\)，只能有 \(C_{\mathfrak q}=0\)，表的末行遂给全部分裂。

在一个三标签轨道中，至多一条无向边的 \([n_a/n_b-1]_\lambda\) 为零。它对反转边不变（\([u]_\lambda=0\)），而固定端点最多一条边为零，见[四阶分量的差，式 (7)](SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)。因此在最小实态上，该轨道至少有两条边符合本节的野局部非零前提。各相反标签的实际根理想是否有上述剩余次数的素还取决于原支撑。

三阶标签对称性单独并不强迫全部有理素上的余项为零。例如取 \(p=13,\ (a,b,c)=(3,9,1)\)，在 \(\mathbf F_{5279}\) 取 \(\xi=1891\)。直接模幂给 \((x_a,x_b,x_c)=(1154,2581,4078)\)、\(\bar\theta=2347\)，且 \(\bar\theta^{406}=(\bar\theta-1)^{406}=1\)。取 \(t=1886,\ t^{13}=\bar\theta\)，式 (1) 内的乘积为 \(4005\)，其 \(406\) 次幂为 \(1998=\xi^2\)。故 \(C_{\mathfrak q}=2\)。这里的有理素 \(5279\equiv1\bmod13\)，没有三阶剩余作用。此例检验固定圆分比值的分支边界，不假设该素属于某个费马状态。

早先的[非高素第二层分裂](SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md)用线性因子自身与复共轭的商；本稿使用两个不同实范数的商，结论针对 \(Y_m/T_m\) 的同一个中心字符。
