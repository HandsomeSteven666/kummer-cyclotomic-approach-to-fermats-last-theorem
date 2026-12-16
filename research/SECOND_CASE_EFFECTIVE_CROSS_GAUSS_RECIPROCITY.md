# 有效中央素与侧素之间的二阶互反

在原整数起点，另有覆盖两种情形及全部原重数的[双素数 Jacobi 互反与共同重数核](FERMAT_PRIMARY_ORIENTED_PRIMES_AND_TAME_RECIPROCITY.md)。该式不要求中央深度至少四。

设 \(p\ge5\) 且 \(v_p(c)\ge4\)。对于每个正则偶权重及其互补奇权重，原中央、侧根理想之间有一个保留原重数的二阶关系。在第三圆分层分裂的有效侧素上，该关系只用有效支撑即可计算。从侧到中央的方向多出一项，由该侧重数恰被一层 \(p\) 整除的素承担。固定圆分塔还给出只涉及有效侧素的一组二阶 Artin 条件。这些结论只需指定权重的底域类群消失。

## 1. 从原根理想分出有效支撑

设 \(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(h=v_p(c)\ge4\)。记 \(K=\mathbb Q(\zeta_p)\)、\(e=p-1\)、\(\lambda_t=1-\zeta_p^t\)，取
\[
 B_a=a+\zeta_p c,\qquad B_b=b+\zeta_p c,\qquad
 B_c=(a+\zeta_p b)/\lambda_1 .
\]
写 \((B_X)=\mathfrak A_X^p\)，其中 \((\mathfrak A_a,\mathfrak A_b,\mathfrak A_c)=(J_a,J_b,I_c)\)，范数分别为 \(W_a,W_b,R\)。三组有理支撑两两互素。每个支撑素 \(\ell\equiv1\bmod p^2\) 在 \(K\) 全分裂，并在原根理想上只有一个指定标签 \(\mathfrak q_{X,\ell}\)。记原重数为 \(w_{X,\ell}\)。当 \(p\nmid w_{X,\ell}\) 时称 \(\ell\) 为该组的有效素，记集合为 \(E_X\)。写
\[
 \mathfrak A_X=\mathfrak Q_X\mathfrak C_X^p,\qquad
 \mathfrak Q_X=\prod_{\ell\in E_X}\mathfrak q_{X,\ell}^{w_{X,\ell}} .
\]
在 \(\mathfrak C_X\) 上，重数是 \(r_{X,\ell}=w_{X,\ell}/p\)。三组范数均为 \(1\bmod p^3\)。所以只含一个有效素的组中，该有效素必为 \(1\bmod p^3\)。[原根理想、重数及范数深度](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#2-原整数余因子的第四位)

计算在 \(K^\times\otimes\mathbb Z_p\) 中用乘法记号。记 \(e_k=e^{-1}\sum_t\omega(t)^{-k}\sigma_t\)，其中 \(\omega\) 是 Teichmüller 字符，\(\sigma_t\zeta_p=\zeta_p^t\)。取一个偶数 \(2\le i\le p-3\) 满足 \(B_i\not\equiv0\bmod p\)（这里 \(B_i\) 是伯努利数），令 \(j=p-i\)。对 \(k=i,j\) 定义
\[
 T_{X,k}^p=B_X^{e e_k},\qquad
 \operatorname{div}(\alpha_{X,k,\ell})=e e_k\mathfrak q_{X,\ell}.
\]
在奇权重 \(j\) 上，Herbrand 消去类群，且全局单位的该权重为零。因此 \(T_{X,j}\) 与 \(\alpha_{X,j,\ell}\) 存在且唯一。在偶权重 \(i\) 上，反射只需如下 Kummer 论证。若 \(A_i/p\) 非零，便有一个权重 \(j=1-i\bmod e\) 的不分歧根式类。它的除子全为 \(p\) 倍，\(A_j=0\) 使其来自全局单位，但该奇权重无单位。故 \(A_i=0\)。按 Dirichlet 单位定理，非平凡偶权重的全局单位秩为一，局部单位格亦秩为一。若前者的局部像模 \(p\) 为零，同样会给出权重 \(j\) 的不分歧扩张，与 \(A_j=0\) 矛盾。因此可令偶权重 \(\alpha_{X,i,\ell}\) 在 \(K_\lambda^\times\) 的 \(p\) 进完备化中为 \(1\)。此处 \(\lambda=\lambda_1\)。[Herbrand 的原论文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/) [两种权重的规范主元](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#2-从有效素分出一个整除层)

在 \(p\) 上，侧因子除以 \(D+c\) 后的深度是 \(he+1\)，中央因子除以 \(a\) 后的深度是 \((ph-1)e-1\)。投影消去有理因子。开深单位的 \(p\) 次根后，三个 \(T_{X,k}\) 仍在 \(p\) 处可开 \(p\) 次根。对偶权重，这与有限赋值同为 \(p\) 倍一起使 \(B_X^{e e_i}\) 的可能 Kummer 扩张处处不分歧，类群 \(A_j=0\) 给出全局根。于是对两种权重有
\[
 A_{X,k}:=\prod_{\ell\in E_X}\alpha_{X,k,\ell}^{w_{X,\ell}},
 \qquad T_{X,k}=A_{X,k}S_{X,k}^p,\qquad
 \operatorname{div}(S_{X,k})=e e_k\mathfrak C_X .
 \tag{1}
\]
对 \(k=j\) 从奇权重单位消失即可得到。对 \(k=i\)，除子及 \(p\) 局部条件表明剥去 \(A_{X,i}\) 后的开根障碍仍在 \(A_j\)，故也消失。[局部深度与根的精度](SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md#1-实际中央相位与所需权重)

## 2. 能消去非有效重数的方向

在 \(\mathfrak q_{X,\ell}\) 的剩余域取 \(\xi_2^p=\zeta_p\)。对单位 \(z\)，以 \(z^{(\ell-1)/p^s}=\xi_s^{[z]_{s,\mathfrak q}}\) 定义其加法剩余符号，\(s=1,2\)，\(\xi_1=\zeta_p\)。以算术 Frobenius 为约定。对于 \(X\ne Y\)，有
\[
 \boxed{\quad
 \sum_{\ell\in E_Y}w_{Y,\ell}
    \bigl([T_{X,j}]_{2,\mathfrak q_{Y,\ell}}
           -[A_{X,j}]_{2,\mathfrak q_{Y,\ell}}\bigr)
 =
 p\sum_{\ell\mid N\mathfrak C_X} r_{X,\ell}
                 [T_{Y,i}]_{1,\mathfrak q_{X,\ell}}
 \pmod{p^2} .\quad}                                               \tag{2}
\]
对 \(A_{Y,i}\) 的 Kummer 字符，以 \(S_{X,j}\) 作整体互反。\(p\) 处 \(A_{Y,i}\) 局部平凡。其余素中，只有 \(\mathfrak Q_Y\) 和 \(\mathfrak C_X\) 上的共轭素贡献。在指定标签上，驯互反项分别为 \(-w_Y[S_{X,j}]_1\) 与 \(r_X[A_{Y,i}]_1\)。所有共轭标签的乘子模 \(p\) 为 \(t^{1-i-j}=1\)，故可以除去 \(e\)。根据 (1)，在 \(\mathfrak C_X\) 上可用 \(T_{Y,i}\) 替 \(A_{Y,i}\)，普通符号相同。在 \(\mathfrak Q_Y\) 上，\(p[S_{X,j}]_1=[T_{X,j}]_2-[A_{X,j}]_2\)。这给出 (2)。过程中只在底域应用普通 Hilbert 互反，二阶差在当地由 (1) 恢复。[局部驯符号及整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

在侧理想 \(J_D\) 的任何下方素上，另一个侧根 \(T_{F,k}\)（\(F\ne D\)）的 \(p\) 次幂约化为 \(\zeta_p^{\sum_t t\omega(t)^{-k}}\)。在中央支撑上，两侧根的 \(p\) 次幂约化为 \(1\)。对 \(k=i,j\)，\(\sum_t t\omega(t)^{-k}\equiv0\bmod p\)，所以这些 \(p\) 次幂都为 \(1\) 于剩余域。中央根在侧支撑的 \(p\) 次幂为 \(V_k^{-1}\)，其中 \(V_k=\lambda_1^{e e_k}\)。若 \(k=j\)，由 \(\lambda_1/\bar\lambda_1=-\zeta_p\) 及 \(j\ne1\) 得 \(V_j=1\)。因此 \(T_{X,j}\) 在所有异组原素上的剩余属于 \(\mu_p\)，并且 \(T_{Y,i}\) 在 \(Y\) 是侧组时，同样在所有异组原素上属于 \(\mu_p\)。

现在设目标 \(Y\) 是侧组，且 \(E_Y\) 中每颗素都为 \(1\bmod p^3\)。式 (2) 的右边为零，因为 \(\mu_p\) 在每颗 \(\mathfrak C_X\) 原素上均为 \(p\) 次剩余。左边的各 \([T_{X,j}]_2\) 也为零，因为有效目标素上 \(\mu_p\) 是 \(p^2\) 次剩余。这给出只含有效素的必要关系
\[
 \boxed{\quad
 \sum_{\nu\in E_Y}\sum_{\mu\in E_X}
   w_{Y,\nu}w_{X,\mu}[\alpha_{X,j,\mu}]_{2,\mathfrak q_{Y,\nu}}
                       =0\pmod{p^2},\qquad Y\in\{a,b\},\ X\ne Y.
 \quad}                                                           \tag{3}
\]
由 (1)，每颗目标素上 \([A_{X,j}]_1=0\)，故 (3) 的整个和可先除以 \(p\)，再读取模 \(p\)。\(\xi_2\) 的换支不会影响这一位。若源、目标各只有一颗有效素，则二者重数均可消去，\(\alpha_{X,j,\mu}\) 必须在指定目标素为 \(p^2\) 次剩余。两个侧组之间可沿两个方向分别检验。整个结论容许各组同时有任意多颗非有效素。

反向取 \(Y=c,\ X=D\) 为侧组，并设有效中央素均为 \(1\bmod p^3\)。在 \(\mathfrak C_D\) 上，\(T_{c,i}^p\) 的剩余为 \(V_i^{-1}\)，所以 \([V_i]_2\) 可除以 \(p\)，且 \([T_{c,i}]_1=-[V_i]_2/p\)。由 (2) 得
\[
 \boxed{\quad
   \sum_{\nu\in E_c}w_{c,\nu}[A_{D,j}]_{2,\mathfrak q_{c,\nu}}
       =\sum_{\ell\mid N\mathfrak C_D}r_{D,\ell}
                               [V_i]_{2,\mathfrak q_{D,\ell}}
                                                   \pmod{p^2}.
 \quad}                                                           \tag{4}
\]
因此左边非零时，必须有一颗侧素，其原重数恰被一层 \(p\) 整除，且 \(V_i\) 在那里是 \(p\) 次剩余却不能开二次 \(p\) 根。无此类侧素时，(4) 给出反向的二阶零值。若有效目标含浅素，(2) 仍有效，须保留 \([T_{X,j}]_2\) 的实际相位。

## 3. 用 Jacobi 和在底域计算第二位

固定源素 \(\mu\)，在其源标签令 \(\chi(x)\in\mu_p\) 的约化为 \(x^{-(\mu-1)/p}\)。令 \(G_t=G(\chi^t)\) 是以同一原始 \(\mu\) 次单位根作加性字符的 Gauss 和，\(D_G=G_1^p\in K\)。记 \(d_t=\omega(t)^{-j}\)、\(c_j=e^{-1}\sum_{t=1}^e t d_t\)，已知 \(v_p(c_j)=1\)。有 \(\alpha_{X,j,\mu}^{c_j}=D_G^{e_j}\)。若直接用剩余符号除以 \(c_j\)，必须先读取三阶数据。可在整数根式一侧先抵消这一份 \(p\)。

令 \(L_s=\sum_{x\in\mathbb F_\mu}\chi(x)\chi(1-x)^s\in K\)，\(1\le s\le p-2\)，特征在零取零。按 \(x+y\) 重排 Gauss 乘积给出 \(G_1G_s=L_sG_{s+1}\)。另有 \(G_1G_e=\mu\)，因为 \(\chi(-1)=1\)。故
\[
 D_G=\mu\prod_{s=1}^{p-2}L_s,\qquad
 G_t/G_1^t=\prod_{s<t}L_s^{-1}.
\]
把后一式的 \(p\) 次幂代入 \(D_G^{e_j}\)，得到
\[
 \boxed{\quad
 \alpha_{X,j,\mu}
 =\left(\mu\prod_{s=1}^{p-2}
                L_s^{\,1-\frac{p}{e c_j}\sum_{t>s}d_t}\right)^{e_j}.
 \quad}                                                           \tag{5}
\]
确实，括号内取 \(c_j\) 次幂就是 \(D_G^{e_j}\)。再投影到 \(j\) 消去可能的 \(\mu_p\) 歧义，在该权重上取 \(c_j\) 次幂是单射。式 (5) 内的指数属于 \(\mathbb Z_p\)，所以对任一异组目标素，直接用底域 \(\mathbb F_\nu\) 及模 \(p^2\) 的指数即可。这个计算既不需要含 \(\mu\) 次单位根的剩余扩张，也不消耗第三个剩余位。规范数 \(c_j\) 需要模 \(p^3\) 的整数系数，属于预先可取的固定精度。改变源标签时规范因子只乘相应的 Teichmüller 指数，改变目标标签时剩余坐标也只变一个可逆系数，单个二阶符号的零值与否和这些选取无关。

### 不规则权重只检查实际坐标

即使 \(i\) 不规则，(2) 仍可在下述实际条件下使用。只需 \(e_j[\mathfrak A_X]=e_j[\mathfrak C_X]=0\)、\(e_i[\mathfrak C_Y]=0\)，以及 \(B_Y^{e e_i}\) 的实际模 \(p\) 根式类为零。前两项在无单位的奇权重上分别给出 \(T_{X,j}\) 和 \(S_{X,j}\)，并用 \(T_{X,j}/S_{X,j}^p\) 定义 \(A_{X,j}\)。后两项给出 \(S_{Y,i}\) 和 \(T_{Y,i}\)，用 \(T_{Y,i}/S_{Y,i}^p\) 定义 \(A_{Y,i}\)。这个 \(A_{Y,i}\) 在 \(p\) 处可开根，因为 \(T_{Y,i}\) 在偶权重上必是局部深根。故 (2) 的互反证明仍成立，(3) 可按 \(A_{X,j}\) 的整体剩余书写，(4) 也保持原式。这些条件只约束三条特定理想类及一个特定 Kummer 类。

若 \(v_p(c_j)=d\ge1\) 有限，把 Jacobi 的抵消写在除子层更便于读精度。令
\[
   H_{j,\mu}
     =\left(D_G^{c_j/p}
                 \prod_{s=1}^{p-2}L_s^{-\frac1e\sum_{t>s}d_t}\right)^{e_j}.
\]
则 \(H_{j,\mu}^{p}=D_G^{e_j}\)，除子为 \((c_j/p)e e_j\mathfrak q_{X,\mu}\)。即使个别有效素在此权重上没有主元，把 \(H_{j,\mu}\) 按原重数相乘仍得到 \(A_{X,j}^{c_j/p}\)，条件只是整体 \(A_{X,j}\) 已存在。因为两边除子相同，奇权重单位消失。若目标素为 \(1\bmod p^{d+1}\)，可先取乘积的 \(d+1\) 阶符号，再除以 \(c_j/p\)，读出 \(A_{X,j}\) 的二阶符号。这个算法耗费 \(d-1\) 个额外剩余位。正则情形 \(d=1\) 即回到 (5)。

## 4. 侧组的固定圆分塔条件

在 \(K_s=\mathbb Q(\xi_s)\) 中取实圆分单位 \(V_{i,s}=(1-\xi_s)^{e e_i}\)，其中 \(\Delta\) 用 Teichmüller 提升作用。这是一列范数相容的单位，底层为 \(V_i\)。其反共轭 \(\mathbb Z_p\) 值 Artin 字符记为 \(F_i\)。模 \(p\) 是 \(V_i\) 的 Kummer 字符，\(p\) 外不分歧，权重为 \(j\)。主理想 \(J_D^p=(D+\zeta_p c)\) 和局部深度给出 \(F_i(J_D)\in p^{h-1}\mathbb Z_p\)。这里在无挠的 \(\mathbb Z_p\) 中使用主理想式，再作约化。对中央同理有 \(F_i(I_c)\in p^{ph-3}\mathbb Z_p\)。[范数相容字符及局部深度](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#4-任意深度的反共轭分量)

由于 \(V_i\) 在每颗原侧素都是普通 \(p\) 次剩余，\(F_i(\mathfrak C_D)\in p\mathbb Z_p\)。故在任意有效侧组有
\[
                  \boxed{\quad F_i(\mathfrak Q_D)=0\bmod p^2 .\quad} \tag{6}
\]
特别地，只有一颗有效侧素时 \(F_i(\mathfrak q_D)=0\bmod p^2\)。它可在第二圆分层按范数群环直接读取。这个条件检测的是固定提升的二阶 Artin 值。即使底层 \(V_i\) 已是二阶剩余，固定提升的修正项仍须检验。

设中央有效素都在第三圆分层分裂。把 \(V_i\) 的二阶群环根式写为 \(V_i Q_i^p\bmod K_2^{\times p^2}\)，其中 \(Q_i=V_{i,2}^{-\sum_{t=0}^{p-1}t\tau^t}\)，\(\tau(\xi_2)=\xi_2^{1+p}\)。在侧原素的任一上方一次分支 \(\widetilde{\mathfrak q}\)，有 \(F_i(\mathfrak q)/p=[V_i]_2/p+[Q_i]_{1,\widetilde{\mathfrak q}}\bmod p\)。再用 \(F_i(J_D)\in p^3\mathbb Z_p\)、(4) 与 (6) 得到
\[
 \sum_{\ell\mid N\mathfrak C_D}r_{D,\ell}[Q_i]_{1,\widetilde{\mathfrak q}_{D,\ell}}
   =-\frac{F_i(\mathfrak Q_D)}{p^2}
    -\frac1p\sum_{\nu\in E_c} w_{c,\nu}[A_{D,j}]_{2,\mathfrak q_{c,\nu}}
       \pmod p .                                                  \tag{7}
\]
这是侧非有效重数的第二圆分层修正的一种读取方式。右边只需固定圆分塔的有效侧 Artin 位及跨素 Gauss 符号。

中央也有一个只用伯努利谱的充分条件。令 \(\mathcal I\) 为正则偶指标集。对任一中央指定素令 \(L(t)=[\lambda_t]_1\)。因 \(\mu_p\) 为普通剩余，有 \(L(t)=L(-t)\)。把 \(L\) 在 \(\mathbb F_p^\times\) 插值为 \(\sum_{k\text{ 偶},\,0\le k\le p-3}b_k t^k\)。对 \(s\in\mathcal I\cup(p-\mathcal I)\)，中央相位公式给 \([U_s]_1=0\)，其中 \(U_s=\prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{\omega(t)^{-s}}\)。因为 \((T_{c,s}/R)^p\equiv-b^{-e}U_s\)，而 \(b\) 在这颗素上是 \(v^p\)。将 \(t=1\) 项补入再减去，得
\[
 [U_s]_1=\sum_{k>0} b_k
         \bigl(1-(-1)^s\mathbf1_{k>s}{k\choose s}\bigr).
\]
若该矩阵的行空间包含 \(b_i\) 的坐标行，则 \([V_i]_1=-b_i=0\) 在每颗中央素上成立，故 \(F_i(\mathfrak Q_c)\in p^2\mathbb Z_p\)。一个充分条件是任意两个不规则偶指标（允许相同）之和都不等于 \(p-1\)。先由 \(2\in\mathcal I\) 得到 \(s=p-2\) 的行，故 \(\sum_{k>0}b_k=0\)。对 \(k=p-3,p-5,\ldots,4\)，至少有 \(s=k-2\in\mathcal I\)，或 \(s=k-1\in p-\mathcal I\)。相应行在阶数大于 \(s\) 的最小偶指标处系数为 \(\pm\binom{k}{s}\ne0\bmod p\)。按下降次序消去 \(b_k\)，最后由总和消去 \(b_2\)。这就使所有 \(V_i\) 在每颗中央素上为普通剩余。判据包括正则素数，也包括不规则指标不成上述配对的素数。

## 5. 普通剩余与二阶条件的区别

固定一个正则奇权重 \(j\) 和源素 \(\mu\)。令 \(\alpha=\alpha_{X,j,\mu}\)，取代表其模 \(p^2\) 类的底域元素，设 \(L=K_2(\alpha^{1/p^2})\)。在源标签上的赋值为 \(1\bmod p^2\)。因选择的源素在 \(K_2/K\) 分裂，\(L/K_2\) 是循环 \(p^2\) 次，且在该标签的上方素全分歧。记生成元为 \(\rho\)。\(L/\mathbb Q\) 正规，因为 \(\alpha\) 的模 \(p^2\) 类有权重 \(j\)。\(\operatorname{Gal}(K_2/K)\) 的生成元有提升 \(\tau'\)，且 \(\tau'\rho\tau'^{-1}=\rho^{1+p}\)。这是由于 \(\alpha\) 在 \(K\)，而 \(\tau'\) 对单位根的作用是 \(1+p\)。因此 \(\rho^p\) 是非平凡交换子。

设 \(A,B\) 是含 \(K_2\) 的任意有限 Galois 数域且在 \(\mathbb Q\) 上正规，\(A/K\) 在 \(\mu\) 上方各素不分歧，\(B/K\) 交换。\(AB/K\) 在源素的惯性在 \(\operatorname{Gal}(AB/K)\) 中居中。事实上惯性在 \(A\) 上的限制恒等，在 \(B\) 上与任何限制作用交换，而到两域限制的联合映射单射。若 \(AB\) 含 \(L\)，这个惯性将满射到 \(L/K\) 的源素惯性。后者含 \(\rho\)，与 \(\tau'\) 不交换。因此 \(L\cap AB\) 是 \(L/K_2\) 的真中间域，被 \(\rho^p\) 固定。

在 \(LAB/\mathbb Q\) 对 \((\rho^p,1)\) 用 Chebotarev，得无穷多颗在 \(AB\) 全分裂的有理素，源 \(\alpha\) 在这些素上是普通 \(p\) 次剩余，二阶符号非零。可在 \(A\) 中纳入第三圆分层和固定 \(p,\lambda_t\) 的二阶剩余域，在 \(B\) 中纳入与 \(\mu\) 的两条普通有理 \(p\) 次剩余条件。前者全在 \(\mu\) 不分歧，后者分别来自 \(\mu\) 次圆分域的度 \(p\) 子域与 \(K(\mu^{1/p})\)。这证明上述固定条件及异组普通符号不能推出 (3)。随目标导子变化的对角条件和实际整数商方程仍须另作分析。[惯性在子扩张中的限制与 Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 6. 核验和剩余缺口

程序对 20 组权重与相位直接算 Gauss 和并核对 Jacobi 读数。另在只分裂至第二圆分层的三颗素上，用 \(2+\zeta_5\) 的除子独立核对 12 个二阶值。对 \(p=5,7,11,37,59,67,101,157\) 的中央插值矩阵复算 20,336 个系数，所得矩阵均满列秩。[Jacobi、Gauss 和中央矩阵复算](verify_effective_cross_gauss.py)

取 \(p=5\)，以 \(3678751\) 为单有效中央候选，\(48613751\) 为单有效侧候选。前者通过原中央联合检验的 16 组相位和重数，后者通过 \(p,\lambda_t\) 的二阶剩余、对角 Gauss 符号以及 \(F_P,F_2\bmod25\) 检验。两导子互为普通五次剩余。在侧素原根给出的 \(\xi_2\) 坐标上，中央四个源相位的 \([\alpha_{c,3,3678751}]_2\) 分别为 \(15,5,20,10\bmod25\)。普通 Gauss 值均为零，二阶值均不为零，故 (3) 排除这对搭配。这里中央候选本身还满足 \(F_2\bmod25=10\)，也被第 4 节的中央判据排除。同一 \(3678751\) 若作为侧候选，通过原 \(p,\lambda_t\) 与 \(F_P\) 检查，由 (6) 排除。上述计算检验的是给定的辅助导子。

式 (3) 约束有效中央和侧支撑的搭配。式 (4) 与 (7) 将相反方向的未知缩到侧原重数只含一层 \(p\) 的部分。实际支撑较多时，仍需控制加权符号的抵消，或从原全局商方程推出和这些条件不相容的关系。\(v_p(c)=4\) 的一般分支和完整定理待证。
