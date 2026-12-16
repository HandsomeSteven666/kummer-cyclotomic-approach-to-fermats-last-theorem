# 浅有效素上的 Gauss 矩阵转置

对正则偶权重 \(i\) 与其互补奇权重 \(j=p-i\)，把各原根理想的有效支撑主化后，偶权重的逐素普通符号等于奇权重 Gauss 矩阵的转置作用。这个关系在 \(\ell\equiv1\bmod p^2\) 且 \(\ell\not\equiv1\bmod p^3\) 的浅素上同样成立。把它与中央、两侧的原整数幂合并，得到统一的线性系统。对恰有两颗浅有效素的侧组，正反两条 Gauss 行还可确定两颗素的底域标签之比。

## 1. 规范主元与逐素转置公式

设 \(p\ge5\)、\(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(h=v_p(c)\ge4\)。记 \(K=\mathbb Q(\zeta_p)\)、\(e=p-1\)、\(\lambda_t=1-\zeta_p^t\)。沿用
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\qquad
 -c=nR,\quad -b=mW_a,\quad -a=vW_b .
\]
令 \(B_c=(a+\zeta_p b)/\lambda_1,\ B_D=D+\zeta_p c\)（\(D=a,b\)），\((B_X)=\mathfrak A_X^p\)，且 \(P_X=N\mathfrak A_X\) 分别为 \(R,W_a,W_b\)。原有理支撑两两互素，各 \(\ell\equiv1\bmod p^2\)，每颗 \(\ell\) 只有一个原指定素 \(\mathfrak q_\ell\)。以下 \(w_\ell=v_\ell(P_X)\) 始终按其所属组取值。记 \(\mathcal E_X=\{\ell:p\nmid w_\ell\}\)，只含实际支撑素，写
\[
  E_X=\prod_{\mu\in\mathcal E_X}\mu^{w_\mu},\quad
  \mathfrak Q_X=\prod_{\mu\in\mathcal E_X}\mathfrak q_\mu^{w_\mu},
  \qquad
  P_X=E_X Z_X^p,\quad \mathfrak A_X=\mathfrak Q_X\mathfrak C_X^p .
\]
因 \(P_X\equiv1\bmod p^3\) 且 \(Z_X\equiv1\bmod p^2\)，所以 \(E_X\equiv1\bmod p^3\)。令 \(k_\nu=(\nu-1)/p^2\bmod p\)。

在 \(K^\times\otimes\mathbb Z_p\) 中记 \(e_k=e^{-1}\sum_t\omega(t)^{-k}\sigma_t\)，开根 \(T_{X,k}^p=B_X^{e e_k}\)。张量元素的局部值和单位剩余均取其 \(p\) 部分。对任一正则偶 \(i\) 与 \(j=p-i\)，用原稿的规范主元
\[
   \operatorname{div}(\alpha_{k,\mu})=e e_k\mathfrak q_\mu,\qquad
   A_{X,k}=\prod_{\mu\in\mathcal E_X}\alpha_{k,\mu}^{w_\mu},\qquad
   T_{X,k}=A_{X,k}S_{X,k}^p .
 \tag{1}
\]
偶 \(\alpha_{i,\mu}\) 的 \(p\) 局部值规范为一。这里相应的两个类群分量消失来自 Herbrand 的必要方向与互补 Kummer 对偶，偶全局单位的一维局部像在该权重上满射。奇规范因子 \(\alpha_{j,\mu}\) 来自 Jacobi 和。权重一也有 (1)，允许在 \(A_{X,1}\) 中乘 \(\mu_p\) 修正。这个修正的普通剩余符号在所有这些素上消失。任意待检验的一次素也可取 \(\alpha_{j,\nu}\) 作测试，即使该素未进入 \(\mathcal E_X\)。[互补坐标的规范及 Jacobi 计算](SECOND_CASE_EFFECTIVE_CROSS_GAUSS_RECIPROCITY.md#1-从原根理想分出有效支撑) [Herbrand 的原论文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)

取任一已指定 \(\zeta_p\) 剩余的目标素 \(\mathfrak q_\nu\)。定义普通符号矩阵
\[
 G_j(\mu,\nu)=
   [\alpha_{j,\mu}/\mu^{\mathbf1_{\mu=\nu}}]_{1,\mathfrak q_\nu}
          \in\mathbb F_p .
\]
这里 \(\mu=\nu\) 时两者使用同一原标签。第一个指标总是 Gauss 因子的来源。令 \(w_{X,\nu}=w_\nu\) 若 \(\nu\in\mathcal E_X\)，其余为零。则有逐素等式
\[
 \boxed{\quad
 [A_{X,i}/\nu^{w_{X,\nu}}]_{1,\mathfrak q_\nu}
       =\sum_{\mu\in\mathcal E_X}w_\mu G_j(\nu,\mu) .
 \quad}                                                           \tag{2}
\]
证明是将 \(\alpha_{j,\nu}\) 和 \(A_{X,i}\) 做普通 Hilbert 互反。以 \(A_{X,i}\) 为 Kummer 底数，\(\alpha_{j,\nu}\) 为局部互反参数。在目标标签 \(\mathfrak q_\nu\)，赋值 \(1\) 乘 \(A_{X,i}\) 的单位部分符号。在 \(A_{X,i}\) 的每颗有效素，则减去 \(w_\mu\) 乘 \(\alpha_{j,\nu}\) 的单位部分符号。若标签重合，两项同时按 \(\nu\) 去掉整数赋值后计算。各共轭标签的乘数为 \(t^{1-i-j}=1\bmod p\)，所以两类贡献都可除以 \(e\)。\(p\) 处由偶主元的局部归一消去。这个证明只使用目标上的一个奇规范因子，因而读到每颗目标素的偶值。[Hilbert 符号及整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

在奇权重 \(j\) 上，以相同左侧形式读取 \(A_{X,j}\) 是 \(\sum_\mu w_\mu G_j(\mu,\nu)\)。故奇矩阵的行、列分别读取互补两权重。\(G_j(\mu,\mu)\) 用阶乘主项计算，非对角用有限域 Jacobi 和，精度均为模 \(p\) 的普通剩余。对 \(k=1\)，\(G_1(\mu,\mu)=0\)。若基标签在 \(\mu\) 上取 \(z_\mu=g_\mu^{(\mu-1)/p}\)，实际标签为 \(z_\mu^s\)，则 \(\nu\ne\mu\) 时 \(G_1(\mu,\nu)=s^{-1}\log_{z_\mu}(\nu^{(\mu-1)/p}\bmod\mu)\)。这是因为模 \(p\) 的权重一 Gauss 根式给出导子 \(\mu\) 的有理循环域。[阶乘与 Jacobi 公式](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#2-从有效素分出一个整除层) [有限域 Jacobi 读取](SECOND_CASE_EFFECTIVE_CROSS_GAUSS_RECIPROCITY.md#3-用-jacobi-和在底域计算第二位)

## 2. 三组对角的共同二阶条件

记 \(d_{k,t}=\omega(t)^{-k}\)，取
\[
 U_{c,k}=\prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{d_{k,t}},\qquad
 U_{D,k}=(\lambda_1/p)\prod_{t=2}^e\lambda_{t-1}^{d_{k,t}}\quad(D=a,b).
\]
在任一组自己的原指定素上，去掉共同赋值后有
\[
 (T_{c,k}/R)^p=-b^{-e} U_{c,k},\qquad
 (T_{D,k}/W_D)^p=-c^{-e}U_{D,k}
\]
于剩余域。在中央原标签上 \(a=-\zeta_p b\)。将每个 \(t\ge2\) 的 \((a+\zeta_p^t b)/\lambda_t\) 代成 \(-\zeta_p b\,\lambda_{t-1}/\lambda_t\)，再用 \(\sum_{t\ge2}(d_{k,t}-1)=-e\) 得第一式。侧的同样代入是 \(D+\zeta_p^t c=-\zeta_p c\lambda_{t-1}\)，以及 \(\prod_{t=2}^e\lambda_{t-1}=p/\lambda_e\)，得第二式。

令 \(F_c=E_b^e\)、\(F_D=E_{D'}^{-1}\)，其中 \(D'\) 为另一侧。则在每颗原素上有
\[
  \boxed{\qquad -U_{X,k}(F_X E_X/A_{X,k})^p
                                  \in\mathbb F_\nu^{\times p^2}
                     \quad(\nu\mid P_X).\qquad}                    \tag{3}
\]
中央情形用 \(b=v^p\)、\(vE_b=-(m/Z_b)^p\)。右边的实际 \(p^2\) 次根可取 \((S_{c,k}/Z_c)(m/Z_b)^e\)。在侧 \(D\) 上有 \(D=-\zeta_p c\)、\(c=M_{D'}^p\)、\(W_{D'}=\zeta_p M_{D'}^{p-1}\)，故 \(c^e=W_{D'}^p\)。将 \(W_{D'}=E_{D'} Z_{D'}^p\) 代入，(3) 的一个根为 \((S_{D,k}/Z_D) Z_{D'}\)。这些等式对非有效原素也成立，因为 \(T_{X,k}/P_X,A_{X,k}/E_X,S_{X,k}/Z_X\) 在原标签上均是单位。

式 (3) 先要求 \([U_{X,k}]_1=0\)。然后令
\[
   b_{X,k,\nu}=[U_{X,k}]_{2,\mathfrak q_\nu}/p,\qquad
   d_{X,\nu}=\sum_{\mu\in\mathcal E_X,\ \mu\ne\nu}
                                  w_\mu[\mu]_{1,\mathfrak q_\nu}.
\]
这个 \(b\) 不受二阶单位根换支影响。对奇 \(k=1,j\) 逐素有
\[
    \sum_{\mu\in\mathcal E_X}w_\mu G_k(\mu,\nu)
             =d_{X,\nu}+[F_X]_{1,\mathfrak q_\nu}+b_{X,k,\nu}.
 \tag{4}
\]
对偶 \(k=i\)，同样右端的左侧换成 \(\sum_\mu w_\mu G_j(\nu,\mu)\) 即为 (2)。消去有理的 \(d_{X,\nu}\) 与 \([F_X]_1\) 得
\[
 \boxed{\quad
     \frac{[U_{X,i}/U_{X,j}]_{2,\mathfrak q_\nu}}p
       =\sum_{\mu\in\mathcal E_X}w_\mu
                            \big(G_j(\nu,\mu)-G_j(\mu,\nu)\big).
 \quad}                                                           \tag{5}
\]
只有一颗有效素并在该点读取时，右边为零。多素时仅把 (5) 乘原重数总和才因反对称相消，逐素右边可以非零。

## 3. 异组行及浅素的标签比值

对异组 \(X\ne Y\)，令目标 \(\nu\mid P_Y\)。由 \(T_{X,k}^p=B_X^{e e_k}\) 的尖点剩余，可直接给出矩阵右端。对于奇 \(j\ne1\)，中央到侧的 \(\lambda_1^{e e_j}\) 为一，其余异组上的 \(T_{X,j}^p\) 也约化为一。各目标的 \(\mu_p\) 都是普通剩余，故
\[
   \sum_{\mu\in\mathcal E_X}w_\mu G_j(\mu,\nu)=0
                         \quad (X\ne Y).
 \tag{6}
\]
若源组 \(X\) 是侧，偶 \(T_{X,i}\) 在所有异组素上的剩余属于 \(\mu_p\)，故
\[
   \sum_{\mu\in\mathcal E_X}w_\mu G_j(\nu,\mu)=0
                      \quad (X=a,b,\ X\ne Y).
 \tag{7}
\]
若源组 \(X=c\) 且 \(Y\) 是侧，则 \(T_{c,i}^p=V_i^{-1}\) 于该处，\(V_i=\lambda_1^{e e_i}\) 为固定实圆分单位。由 (2) 得
\[
     [V_i]_{2,\mathfrak q_\nu}/p
                 =-\sum_{\mu\in\mathcal E_c}w_\mu G_j(\nu,\mu)
                         \quad(\nu\mid W_a W_b).
 \tag{8}
\]
这逐颗计算 \(V_i\) 的第二位，即使 \(\nu\) 是原非有效素或浅素。权重一的正向行是
\[
   \sum_{\mu\in\mathcal E_X} w_\mu G_1(\mu,\nu)=\kappa_{X,Y} k_\nu ,
 \tag{9}
\]
其中 \(\kappa_{c,a}=-e/2,\ \kappa_{c,b}=e/2,\ \kappa_{D,c}=0,\ \kappa_{D,D'}=e\)。例如侧 \(D\) 到另一侧 \(D'\) 时，\(D=0\) 给 \(T_D^p=\zeta_p^e\)，其普通符号即 \(e k_\nu\)。任意异组行都可用于实际原非有效目标素。

对每个 \(\nu\) 固定底域参照 \(z_\nu\)，实际 \(\zeta_p\) 剩余写作 \(z_\nu^{s_\nu}\)。若 \(G_j^0\) 是全部参照下的矩阵，则
\[
   G_j(\mu,\nu)=s_\mu^{-j}s_\nu^{j-1}G_j^0(\mu,\nu).
 \tag{10}
\]
因新源标签对应于 \(\sigma_{s_\mu^{-1}}\)，奇规范因子取 \(\omega(s_\mu)^{-j}\) 次幂。新目标标签对旧值应用 \(\sigma_{s_\nu}\)，产生 \(s_\nu^j\)，而新剩余根底数再除以 \(s_\nu\)。对角也按同一规律变换。

因此 (6) 的系数矩阵 \((G_j^0(\mu,\nu))_{\nu,\mu}\) 若满列秩，即排除这组有效支撑，无需各 \(s_\mu\) 或实际重数。对侧 (7) 可另用 \((G_j^0(\nu,\mu))_{\nu,\mu}\) 检查同一件事。相应核向量的每个分量都必须非零。如果侧组恰有两个有效素 \(\mu_1,\mu_2\)，两者都浅，则 \(r=w_2/w_1=-k_{\mu_1}/k_{\mu_2}\)。若有正向外部行 \((f_1,f_2)\) 与反向外部行 \((g_1,g_2)\)，各自的两个分量均非零，令
\[
   A=-f_1/(r f_2),\qquad B=-g_1/(r g_2).
\]
则 \(s=s_{\mu_2}/s_{\mu_1}\) 须满足 \(s^{-j}=A,\ s^{j-1}=B\)。这两式合起来的充要条件及唯一解为
\[
                   A^{j-1}B^j=1,\qquad s=(AB)^{-1}.              \tag{11}
\]
这里确定的是底域 \(\zeta_p\) 标签之比。两个同一底域标签上方的 \(\xi_2\) 选支有另外一位，归入此前的浅素根比公式。

若 \(s\) 已从 (11) 确定，且另一侧含任一浅原素 \(\nu\)，则 (9)–(10) 给
\[
   \frac{w_1}{s_{\mu_1}}
       \left(G_1^0(\mu_1,\nu)+\frac r s G_1^0(\mu_2,\nu)\right)
                   = e k_\nu .
\]
右侧非零，所以括号内为零便排除这一配置，或确定 \(w_1/s_{\mu_1}\)。这个值必须在另一侧的全部浅原素上相同，也决定 (9) 在其余异组素上的值。这里的目标可用非有效素，因为矩阵行是在单颗原素上成立。

## 4. 给定有效素的统一可计算条件

每套给定底域标签下，(4) 的奇偶行、(6)–(9) 及 \(\sum_{\mu\in\mathcal E_X} w_\mu k_\mu=0\) 都是原重数模 \(p\) 的线性式。上稿的三个有效比值也可一并写入。中央为 \([E_b/E_a]_1=k_\nu\)，两侧为 \([E_{D'}/E_c]_1=[p]_2/p+k_\nu\)。后者先要求 \(p\) 是普通剩余。这里所有二阶符号的分子都被 \(p\) 整除，换 \(\xi_2\) 不改变各行。

这个系统给出任意数目的浅有效素都适用的排除判据。它同时使用原三组根理想与原整数比值。即使偶 \(\alpha_{i,\mu}\) 的具体元素未构造，所用逐素符号仍由 (2) 计算。若进入不规则权重，只需替换为这次配对中实际的主化条件：存在 \(A_{X,i}\) 具有原有效除子和局部 \(p\) 次幂，确知 \(T_{X,i}/A_{X,i}\) 可开根，并在所用测试标签有奇 \(\alpha_{j,\nu}\)。此时 (2) 的同一互反给出所需行，所用奇主元是否能在底域计算还取决于实际的 Stickelberger 系数与除子。[原三组有效比值](SECOND_CASE_EFFECTIVE_NORM_DIGITS_AND_SHALLOW_PHASE.md#1-原整数关系与三个局部-p2-次幂) [不规则权重的实际开根坐标](SECOND_CASE_EFFECTIVE_CROSS_GAUSS_RECIPROCITY.md#不规则权重只检查实际坐标)

## 5. 浅侧奇主元的第二位只需一层重数

固定侧组 \(D\) 和异组 \(X\)。在 \(\nu\mid P_D\) 写 \(T_{X,j}\equiv\zeta_p^{\rho_\nu}\)，其剩余属于 \(\mu_p\) 由第 3 节给出。对 \(A_{D,i},S_{X,j}\) 互反，在 \(\mathfrak C_X\) 上 \(A_{D,i}\) 的普通剩余与 \(T_{D,i}\) 相同，均为零。在 \(p\) 处由偶归一消去，故在 \(\mathfrak Q_D\) 得 \(\sum_\nu w_\nu[S_{X,j}]_1=0\)。由 (1) 得
\[
 \boxed{\quad
 \sum_{\nu\in\mathcal E_D,\ v_p(\nu-1)=2}w_\nu k_\nu\rho_\nu
     = \frac1p\sum_{\nu\in\mathcal E_D} w_\nu
                               [A_{X,j}]_{2,\mathfrak q_\nu}
                                  \quad\bmod p .\quad}             \tag{12}
\]
右端按 (6) 逐素可除以 \(p\)，其中 \([A_{X,j}]_2\) 由 Jacobi 和求出。特别地，给每个 \(w_\mu\) 任意增加 \(p u_\mu\)，右边的改变量为
\[
         \sum_{\mu\in\mathcal E_X}u_\mu
                      \sum_{\nu\in\mathcal E_D}w_\nu G_j(\mu,\nu),
\]
而内和恰是 (7) 以 \(D\) 为源偶组、\(\mu\) 为外部目标时的零行。因此 (12) 保留了第二位，源、目标重数仍只需模 \(p\) 的一层。所有含浅素的组可以同时应用。若 \(D\) 中恰有两颗浅有效素，\(\sum_\nu w_\nu k_\nu=0\) 使 (12) 直接给出两颗素上 \(\rho_\nu\) 的差。这是奇主元上的上层位。实际整数 \(m/v,n/M_{D'}\) 的选支仍由另外的方程控制。[原二阶跨素互反](SECOND_CASE_EFFECTIVE_CROSS_GAUSS_RECIPROCITY.md#2-能消去非有效重数的方向)

## 6. 复算及范围

在 \(p=5\) 的圆分域用 \(2+\zeta_5,2-\zeta_5,3+\zeta_5\) 独立主化导子 \(11,31,61\)。偶权重在 \(p\) 处的规范通过实单位 \(1+\zeta_5\) 的偶投影消去 \(\lambda^2\) 系数。随后直接读取九对偶、奇单位剩余，与 (2) 的转置逐项相同。式 (3) 的侧归一化在浅、深素上另有 36 组有限域核对。另一项复算遍历三个给定浅素的 64 组底域标签，核对 (10) 的 576 项系数。[矩阵与浅相位复算](verify_gauss_transpose_shallow.py)

- 若 \(p=5\) 的中央组恰有 \(13451,38851\) 两颗有效素，保留其范数行与旧奇权重差行时共有四组 \((s_1,s_2,w_1,w_2)\)，分别为 \((1,4,2,1),(2,3,3,4),(3,2,3,4),(4,1,2,1)\)。它们全部违反 (5)。例如第一组的右侧转置差来自 \(G_3=\left(\begin{smallmatrix}3&3\\4&2\end{smallmatrix}\right)\)，左侧两个值均为零。故排除这对中央有效素，允许任意非有效支撑。
- 若一个侧组恰有 \(13451,19801\) 两颗有效素，外部原素取 \(15901\)，则 \(r=1\)，正向和反向参考行分别为 \((1,2),(1,4)\)。它们单独可解，合起来给 \(A=2,B=1\)，违反 (11)，从而排除这对侧有效素与该外部原素的搭配。外部原素可在中央或另一侧。
- 在 \(p=5\)、源 \(1080251\) 的第一标签及重数一、侧浅素 \(15901,38851\) 的第一标签及重数各一时，两个奇权重三的普通符号均为零，二阶符号除以 \(5\) 后分别为 \(0,1\)。式 (12) 的右端为一，说明该方向的两处 \(T_{X,3}\) 相位应相差一。这个算例检验的是 (12) 的该方向。

剩余的全局问题是将这个系统及给定支撑上的第三位条件与原全局整数商式联立。两组以上含浅素时，相位的上层位仍需进一步约束。完整的第一、第二情形证明待完成。
