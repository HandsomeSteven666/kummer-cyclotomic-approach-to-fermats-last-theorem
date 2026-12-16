# 六个排列的同态何时可除四次

设 \(p\ge37,\ K=\mathbf Q(\zeta_p)\)，分支权 \(u,v,w\in\mathbf F_p^\times\) 两两不同且和为零。记 \(B\) 为费马曲线，\(f:B\to C\) 为三点分歧的商，\(J=\operatorname{Jac}(C)\)，\(L_\sigma=f_*\sigma_*\)。沿用尖点同源 \(A_k\to J\)，它在 \(K\) 上按相容识别为 \(\lambda^k,\lambda=\zeta_p-1\)。以下是同态的几何判定，对整数费马方程的解没有前提。

**定理【本稿推导】。** 令 \(d_{\sigma,i}\) 是输入 \(i=a,b,c\) 在输出轴上的分支权，\(c_\sigma\in\mathbf Z\)。对 \(2\le k\le5\)，同态 \(\sum_\sigma c_\sigma L_\sigma\) 经过 \(A_k\) 有同态提升，当且仅当
\[
 \sum_\sigma \mathrm{sgn}(\sigma)c_\sigma
       Q(d_{\sigma,a},d_{\sigma,b})=0\quad\text{于 }\mathbf F_p
 \qquad \text{对所有总次数 }\deg Q\le k-2.                          \tag{1}
\]
对应的可提升模 \(p\) 系数空间的维数依次为 \(5,3,1,0\)。唯一的四次提升方向是全对称迹 \(Z=\sum_\sigma L_\sigma\) 的系数线。\(Z\) 有定义在 \(\mathbf Q\) 上的同态提升 \(Z_4\)，且没有第五次几何同态提升。这里的提升发生在整个 Jacobian 上。

## 1. 交错同调生成元

令 \(G=(\mu_p)^2\) 为 \(K\) 上的对角自同构群，并视其为抽象群。按 Otsubo 的定理，\(T=H_1(B(\mathbf C),\mathbf Z_p)\) 是由 \(\kappa\) 生成的 \(\mathbf Z_p[G]\) 模。设 \(I\) 是增广理想，\(T/IT\simeq\mathbf F_p\)，\(S_3\) 在其上按符号作用。确实前一级的映射 \(L_{\mathrm{id},1}:J_B\to A_1\) 具有连通核且整同调满射，给出非零的这一维商；交换两仿射轴使实路径反向，故在此商上乘以 \(-1\)。[前一级的连通核与符号特征](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [Otsubo 的整同调定理](https://doi.org/10.4153/CMB-2016-012-0)

取 \(\kappa'=\frac16\sum_{\tau\in S_3}\mathrm{sgn}(\tau)\tau_*\kappa\)。它有精确的符号作用，在 \(T/IT\) 等于 \(\kappa\) 的像。\(\mathbf Z_p[G]\) 是极大理想为 \((p,I)\) 的局部环，故由 Nakayama 引理，\(\kappa'\) 仍生成整模。圆分格 \(H_1(J,\mathbf Z_p)\) 在 \(\mathcal O=\mathbf Z_p[\zeta_p]\) 上秩一自由。\(L_{\mathrm{id},1}(\kappa')\) 在相应的 \(A_1\) 格中是生成元，因其所有 \(G\)-平移的像均是这个向量的圆分单位倍且生成整格。因此 \(L_{\mathrm{id}}(\kappa')\) 在 \(J\) 格的 \(\lambda\) 赋值恰为一。

令 \(g\) 分别将输入 \(a,b\) 乘以 \(\zeta_p^A,\zeta_p^B\)。同态在 \(g\kappa'\) 上的值等于 \(L_{\mathrm{id}}(\kappa')\) 乘以
\[
       \sum_\sigma c_\sigma \mathrm{sgn}(\sigma)
                      \zeta_p^{A d_{\sigma,a}+B d_{\sigma,b}} .        \tag{2}
\]
故提升条件为 (2) 对所有 \(A,B\) 被 \(\lambda^{k-1}\) 整除。取 \(p\) 整数代表并展开 \((1+\lambda)^z\)。因 \(k-1<p-1=v_\lambda(p)\)，逐次系数 \(\sum c_\sigma\mathrm{sgn}(\sigma)\binom{z}{j}\) 对 \(0\le j\le k-2\) 模 \(p\) 消失恰为所求。二项式与幂的基变换在此可逆；比较 \(A,B\) 的系数即得 (1)。其它素处同源为整格同构。复环面格的包含给出几何同态提升，而候选提升之差映入有限核，故唯一并下降到 \(\mathbf Q\)。[同态格判据的代数下降](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

在六个有序对 \((x,y)=(d_{\sigma,a},d_{\sigma,b})\) 上，六个函数
\[
             1,\quad x,\ y,\quad x^2,\ xy,\quad x^2y
\]
线性独立。因为一个 \(A(x)+yB(x)\) 若在六点全零，则每个固定 \(x\) 有两个不同的 \(y\)，遂使 \(\deg A,\deg B\le2\) 的多项式分别在三个节点全零。又 \(x^2+xy+y^2=-(uv+vw+wu)\)，故按总次数 \(0,1,2,3\) 截断时，各评价空间秩为 \(1,3,5,6\)。度数小于三的多项式对三个变量交错化为零，因为其交错化可被次数三的 Vandermonde 乘积整除。这证明全一向量张成第四级的线，且不能再升。

## 2. 轴上二次、三次与四次系数

在缺失输入 \(i\) 的轴上取 \(C_j=g^j C_0\)，其中 \(g\) 将下一输入坐标乘以 \(\zeta_p\)，设 \(m_\sigma=d_{\sigma,\mathrm{next}}\)，\(n_\sigma=-\mathrm{sgn}(\sigma)/d_{\sigma,i}\)。取 \(T_k\) 为各级兼容 \(\lambda\) 识别下的末端核生成元。\(F_k(j)=Z_k[C_j-C_0]\) 的权 \(k\) 分量为
\[
                \frac{j^k}{k!} E_k T_k,\qquad
                E_k=\sum_\sigma n_\sigma m_\sigma^{k-1},
                \quad 2\le k\le4 .                                   \tag{3}
\]
事实上一次提升中六和为零，故 \(F_k(j)\) 落于 \(A_k\to A_1\) 的核；在 \(k\le4\) 时该核限制到 \(K\) 平凡，并在 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\) 下分裂为权 \(2,\ldots,k\)。由 \(C_j\mapsto C_{rj}\) 及有理性，权 \(l\) 的取值必是 \(j^l\) 乘固定向量。作 \(k\) 次前向差分，在零处得 \(Z_k(g-1)^{k-1}[C_1-C_0]\)。经兼容识别此同态为 \(\sum_\sigma((\zeta_p^{m_\sigma}-1)/\lambda)^{k-1}L_{\sigma,1}\)，两边乘 \(\lambda^{k-1}\) 即得同一同态。一次读数 \(n_\sigma T_1\) 代入后得 (3)。

令 \(S_2=uv+vw+wu,\ R=uvw\)。交错行列式或 \(t^3=R-S_2t,\ 1/t=(t^2+S_2)/R\) 给出
\[
 E_2=-\frac{(u-v)(u-w)(v-w)}{uvw},\qquad E_3=0,\qquad E_4=-S_2 E_2.
\]
第二式是因为 \(t^2\) 是 \(1/t\) 的仿射函数；第三式还使用 \(\sum n_\sigma=0\)。因此四级点在非中央尖点的三权投影恒零，四权投影在 \(S_2\ne0\) 时非零。这两个量与二次项属于不同特征。对未知有理点的反对称方向，(1) 已在第二级失败，其四权值仍需算术控制。[二阶反对称方向的显式读数](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md)
