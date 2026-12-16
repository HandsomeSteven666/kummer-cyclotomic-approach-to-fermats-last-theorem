# 奇二次特征的第三 Bernoulli 数与中点左侧第二权

令 \(p\ge11\) 为 \(3\bmod4\) 的素数，\(e=p-1,\ g=e/2\)，\(\chi(a)=(a/p)\)。记 \(K=\mathbf Q(\zeta_p)\)，\(r_j=\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p)^{(\omega^j)}\)，并固定奇权 \(j=g-2\)。写 \(S_i=\sum_{a=1}^{p-1}\chi(a)a^i\)，取正整数
\[
                          B=\frac{S_3}{p}-pS_1 .
\]

**定理【本稿推导】。** 有 \(r_j\le v_p(B)\le2\)，且 \(r_j>0\) 当且仅当 \(p\mid B\)。若 \(v_p(B)=1\)，则权 \(j\) 的圆分 \(p\)-单位杯积实际像 \(P_j\ne0\)。若 \(P_j=0,\ r_j>0\)，则 \(v_p(B)=2\)，未扭 \(X_j\) 的特征多项式是一个首一不可约区别多项式的平方。特别地，秩六零杯积谱 A、C 的三维奇权都不能是 \(g-2\)。在 \(p\equiv7\bmod12\) 时，若 A 型的一对奇权为 \(g-2,g+2\)，三循环条件将三维权指定为 \(g-2\)，因此整对子型排除。[四谱及三循环限制](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md#1-四种底层谱)

## 1. 有理整数的两个来源

由定义 \(B_{3,\chi}=p^2\sum_a\chi(a)B_3(a/p)\)，\(B_3(x)=x^3-\tfrac32x^2+\tfrac12x\)。奇二次特征在 \(a\mapsto p-a\) 下变号，故 \(S_2=pS_1\)，得到 \(B_{3,\chi}=B\)。模 \(p\) 有 \(S_3=\sum_a a^{g+3}=0\bmod p\)，因 \(p\ge11\) 时 \(0<g+3<2g\)。这给出整性。由 \(B_3(x)\) 的绝对收敛正弦级数和标准二次 Gauss 和 \(i\sqrt p\)，
\[
                  B=\frac{3p^{5/2}}{2\pi^3}L(3,\chi),\qquad
                  0<B\le\frac{3\zeta(3)}{2\pi^3}p^{5/2}<p^3 .           \tag{1}
\]

相应代数 \(K\) 群在虚二次域 \(E=\mathbf Q(\sqrt{-p})\)。在 \(K\) 中唯一野素为主且 Brauer 群对该素的单处局部不变量为零，故模 \(p\) 比较给 \(K_4(\mathcal O_K)/p=(\mathrm{Cl}(K)/p)\otimes\mu_p^{\otimes2}\)。在 \(\mathrm{Gal}(K/E)\) 上取不变量，得到 \(K_4(\mathcal O_E)/p=A_{-2}\oplus A_{g-2}\) 的向量空间识别，其中 \(A_t=(\mathrm{Cl}(K)/p)^{(\omega^t)}\)；\(A_{-2}=0\) 由已知 \(K_4(\mathbf Z)=0\) 的圆分类群推论。其整数长度亦可由 \(m=3\) 的 CM 相对高次类数公式核对：二次特征的值是 \(L(-2,\chi)=-B/3\)，高次单位指数是二幂，\(p\nmid w_3(E)\) 由 \(\mathrm{Gal}(K/E)\) 的阶 \(g>3\) 得到。故此处测得 \(K_4(\mathcal O_E)\) 的 \(p\) 主部长度 \(v_p(B)\)。对应的 \(K_2\) 计算移一权，而 \(K_4\) 移两权。[Jordan 等，第 2 节](https://arxiv.org/html/1703.00108v3#S2) · [Voight，CM 域的高次相对类数公式，第 1 节](https://jvoight.github.io/articles/higherrel-062618.pdf#page=4) · [实子域 \(K_2\) 的移位](FERMAT_SHIFTED_CHARACTER_ORDERS_FROM_THE_TAME_KERNEL.md)

## 2. 主猜想的变量与杯积

取圆分塔的生成元 \(\gamma\) 满足圆分特征值 \(u=1+p\)，且在未扭的范数极限类群分量 \(X_j\) 上用 \(T=\gamma-1\)。反射后的偶特征是 \(\theta=\omega^{1-j}\)。主猜想在此约定下给特征理想生成元 \(F\)，满足 \(F(u^s-1)=L_p(\theta,s)\)。一般的 \(s=1-n\) 对应复特征 \(\theta\omega^{-n}=\omega^{1-j-n}\)。本处 \(n=3\)，故 \(\omega^{1-j-3}=\omega^{-g}=\chi\)，导子为 \(p\)，Euler 因子等于一。因此在 \(t_*=u^{-2}-1\) 有
\[
                                  F(t_*)=-B/3.                            \tag{2}
\]
其首一区别多项式 \(f_j\) 与 \(F\) 相差 \(\mathbf Z_p[[T]]\) 中的单位，在 \(t_*\) 处的赋值相等。若把圆分生成元换为 \(\gamma^{-1}\)，须同时变换多项式和 \(t_*\)。[Mazur–Wiles 原文](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0076/LOG_0020.pdf) · [Sharifi，未扭模的变量约定，6.3.1](https://math.ucla.edu/~sharifi/notes/iwasawa-ch06.html) · [特殊值的插值公式](https://doi.org/10.1007/s40993-026-00762-x)

奇权 \(X_j\) 是有限自由 \(\mathbf Z_p\) 格，且 \(X_j/TX_j\) 是底层 \(p\) 主类群分量。对任意 \(t\in p\mathbf Z_p\) 且 \(f_j(t)\ne0\)，在 \(X_j\) 上取 \(T-t\) 的余核。其长度是 \(v_p(f_j(t))\)，其模 \(p\) 维数恒为 \(r_j\)，因为 \(t\equiv0\bmod p\)。故 \(r_j\le v_p(B)\)。同一余核有非零长度当且仅当其模 \(p\) 余核非零，给出 \(p\mid B\Longleftrightarrow r_j>0\)。[有限层控制、自由格及零杯积的重复因子定理，第 2–5 节](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

若 \(P_j=0\) 且 \(r_j>0\)，已有逐因子结论使 \(f_j\) 的每个不可约区别因子重数至少二。每个这样的因子在 \(t_*\) 处有正赋值。由 (1)、(2) 可知只有一个因子 \(h\)，其重数恰为二，且 \(v_p(h(t_*))=1\)。这也证明 \(v_p(B)=1\) 时 \(P_j\ne0\)。在本项目的秩六第二情形中，要求所有奇权的 \(P_j\) 消失，因而可直接使用这个整数检验。[重复因子在多生成元分量上的结论，第 2 节](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md#2-相反奇权与实权的逐因子检验)

## 3. 仅余平方因子时的有限层

以下假定 \(P_j=0,\ r_j>0\)，因而 \(f_j=h^2,\ v_p(h(t_*))=1\)。令 \(n=\deg h\)。平移 \(h(Z+t_*)\) 是 Eisenstein 多项式，因为所有非首项系数均被 \(p\) 整除，而常数项仅被 \(p\) 整除一次。

若 \(n=1\)，写 \(h(T)=T-\alpha,\ \alpha\in p\mathbf Z_p\)。底层类群有限给 \(\alpha\ne0\)。对 \(u^s\ne1+\alpha\)，
\[
   v_p\bigl(f_j(u^s-1)\bigr)=2\bigl(1+v_p(s-s_0)\bigr),
             \qquad s_0=\log(1+\alpha)/\log u .
\]
因此恰有一个 \(s\bmod p\) 的剩余类使命中值至少四位。以 \(A_{m,j}\) 记 \(\mathbf Q(\zeta_{p^{m+1}})\) 的该权 \(p\) 主类群，有限层控制及提升指数公式给 \(v_p(|A_{m,j}|)=2(v_p(\alpha)+m)\)。

若 \(n\ge2\)，任意 \(t\in p\mathbf Z_p\) 都满足 \(h(t)\equiv h(t_*)\bmod p^2\)，故 \(v_p(f_j(t))=2\)。\(h\) 本身亦为 Eisenstein，其全部根的赋值为 \(1/n\)。置 \(q_a=\varphi(p^a)\)，则
\[
 v_p(|A_{m,j}|)=2\left(1+\sum_{a=1}^{m}\min(n,q_a)
                                      +\varepsilon_m\right).             \tag{3}
\]
当不存在 \(1\le a\le m\) 使 \(q_a=n\) 时，\(\varepsilon_m=0\)。若有此 \(a\)，它唯一，且
\[
   \varepsilon_m=
        v_p\!\left(\operatorname{Res}\bigl(h(T),\Phi_{p^a}(1+T)\bigr)\right)-n
        \ \ge0 .
\]
确实，有限层控制将长度化为 \(f_j(T)\) 与 \((1+T)^{p^m}-1\) 的结式赋值。每个本原 \(p^a\) 次根 \(\zeta\) 满足 \(v_p(\zeta-1)=1/q_a\)。当 \(n\ne q_a\) 时，\(h\) 的每个根与 \(\zeta-1\) 的差具有两赋值的较小者，合计为 \(\min(n,q_a)\)。在等赋值的那一层保留上述结式即可；它非零来自有限层类群有限。这说明每层长度均为偶数，并给出除唯一可能抵消之外的所有增量。

**相反权的同步增长【本稿推导】。** 假设剩余谱是 D 且其二重奇权 \(d=j\)，这在 \(p\equiv7\bmod12\) 且出现上述一对奇权时是 D 的唯一方向。该谱的一维反向奇权给出 \((\operatorname{rad}f_{-j})^2\mid\iota(f_j)\)，其中 \(\iota(T)=(1+T)^{-1}-1\)。由 \(f_j=h^2\)，\(f_{-j}\) 只有 \(\iota(h)\) 的区别多项式一个不可约因子，设其重数为 \(b\ge2\)。每个有限层的两权长度因而满足
\[
                2v_p(|A_{m,-j}|)=b\,v_p(|A_{m,j}|)\qquad(m\ge0).
\]
这是因为 \(\iota\) 在 \((1+T)^{p^m}=1\) 的全部根上只作置换，而单位因子的取值都是 \(p\) 进单位。任何一层偏离这一固定比例，都能排除这一 D 子型。[D 谱的反向因子整除，第 2 节式 (1)](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md#2-相反奇权与实权的逐因子检验)

## 4. 实例以及二阶值的奇偶限制

对 \(p=21319\)，以非零平方剩余集合逐项累加，得到
\[
 S_1=-1940029,\quad S_3=-805932156698269,\qquad
 B=3556009200=21319\cdot166800,\quad166800\equiv17567\bmod21319 .
\]
因此 \(r_{10657}=1\) 且 \(P_{10657}\ne0\)。在 Hart–Harvey–Ong 的原始表中，该行的两个不规则指标为 \(2872,10662\)；后者等于 \(p-10657\)。该例验证的是明确的杯积分量，素指数本身已在既有证明范围内。[HHO 原论文及数据说明](https://arxiv.org/abs/1605.02398)

对同一奇特征 \(\chi\)，有 \(B_{2,\chi}=0\)，因为 \(B_2(1-x)=B_2(x)\)。所以该二阶值不提供 \(g+2\) 权的独立估计。二次特征的另一非零低值 \(B_{1,\chi}\) 控制中点 \(g\) 本身，与该虚二次域的通常类数相连。以上结论留下 \(v_p(B)=2\) 的可能，也留下其他奇首权；(3) 给出可检验的必要增长而未排除这些分支。
