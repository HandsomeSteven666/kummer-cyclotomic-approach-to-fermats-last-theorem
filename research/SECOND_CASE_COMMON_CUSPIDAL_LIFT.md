# 二次尖点函数的共同循环提升

对第二情形的平方加权尖点函数 \(f\)，可以在第二圆分层一次性构造覆盖全部三组原支撑的范数提升。由该提升直接读出三行的二阶互反公式，无须为三条权重三根式分别求上层开根。若 \(v_p(c)=4\) 且中央余因子 \(R\) 是整数 \(p\) 次幂，则同一个构造可再升一层，并能精确读出中央非完全分裂素的贡献。一般 \(v_p(c)=4\) 仍待排除。

## 1. 记号

设 \(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(p\ge5\)、\(h=v_p(c)\ge4\)。令 \(K=L_1=\mathbb Q(\zeta_p)\)、\(L_j=\mathbb Q(\xi_j)\)、\(\xi_{j+1}^p=\xi_j\)、\(\xi_1=\zeta_p\)。写 \(e=p-1\)、\(\Delta=\operatorname{Gal}(K/\mathbb Q)\)，在各层用 Teichmüller 提升作用，记 \(e_k\) 为其权重 \(k\) 投影。沿用
\[
 \alpha_{a,j}=a+\zeta_p^jc,\qquad
 \alpha_{b,j}=b+\zeta_p^jc,\qquad
 \alpha_{c,j}=a+\zeta_p^jb .
\]
三组根理想记为 \(I_D\)（\(D=a,b,c\)），满足 \(I_a^p=(a+\zeta_pc)\)、\(I_b^p=(b+\zeta_pc)\)、\(I_c^p=((a+\zeta_pb)/(1-\zeta_p))\)。记 \(W_D=NI_D\)，并写 \(W_c=R\)。三个 \(W_D\) 两两互素。每个 \(\ell\mid W_D\) 上，在 \(\alpha_{D,1}\equiv0\) 的指定素 \(\mathfrak q\) 取原重数 \(w=v_\ell(W_D)\)。设 \(r_\ell=v_p(\ell-1)\)，已知 \(r_\ell\ge2\)。\(K\) 中同一有理素的其余 \(e-1\) 个素由标签 \(j\ne1\) 给出。[原整数因式分解与第四位](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md)

取 \(k=p-3\)（即 \(-2\bmod e\)）。令 \(s_j\) 是 \(\omega(j)^2\) 的整数代表，保留 \(s_1=1,\ s_{p-j}=s_j,\ \sum_j s_j=0\)，增加精度时保持与旧系数相容。使用前稿的尖点函数
\[
 f^p=\frac{\prod_{D,j}\alpha_{D,j}^{s_j}}
                 {\prod_j(1-\zeta_p^j)^{s_j}},\qquad f(-1:1:0)=1 .
\]
在此对每个实际非尖点取函数值 \(f=f(a:b:c)\)。若需模 \(p^n\) 的幂类，就把 \(s_j\) 取到模 \(p^{n+1}\)。前稿的尖点除子关系仍给出该函数，且其模 \(p^n\) 类有权重 \(k\)，因为在规范尖点可消去开根的常数相位。两侧改用上述标签对函数无影响，由 \(s_j=s_{p-j}\) 及 \(\sum_j js_j=0\) 得出。在原支撑上 \(f\) 的赋值为 \(s_j w\)，在其余 \(p\) 外素及 \(p\) 处为零。对三组根分别记 \(T_D=T_{3,D}\)，同样按所需精度取 Teichmüller 系数，保持标签 \(1\) 的系数为 1。权重三开根在 \(K\) 中存在，仍用 \(A_{K,p-3}=0\)。在 \(I_D\) 的指定素，\(T_D/f\) 是单位，剩余的 \(p\) 次幂为相应 \(Q_{\rm quad}\) 乘可能的负号；在其余两块，\(T_D^p\equiv\pm1\)。[尖点函数与权重三根式](SECOND_CASE_CUSPIDAL_RECIPROCITY_AND_DEPTH_THREE.md)

## 2. 同一偶权重内的单位范数

以下张量都取 \(\otimes_{\mathbb Z}\mathbb Z_p\)，在乘法群上仍用乘法记号。记 \(\mathcal V_j=L_j^\times\otimes\mathbb Z_p\)、\(\mathcal U_j=\mathcal O_{L_j}^\times\otimes\mathbb Z_p\)，以及 \(\mathcal D_j\) 为分式理想除子群的同一张量。它们是张量群；模 \(p^d\) 的元素仍可用 \(L_j^\times/L_j^{\times p^d}\) 的实际代表读值。

Kurihara 的 \(A_{K,k}=0\) 沿圆分塔传播至 \(A_{L_j,k}=0\)。只用相邻两层的唯一全分歧素条件：类群的相对余不变量由范数识别为下一低层类群。其 \(k\) 分量若为零，则在模 \(p\) 上以 \(\tau-1\) 的幂零性推出该高层分量为零。因而
\[
      0\longrightarrow \mathcal U_{j,k}
       \longrightarrow \mathcal V_{j,k}
       \overset{\operatorname{div}}{\longrightarrow}\mathcal D_{j,k}
       \longrightarrow 0 .
\]
这里只取权重 \(k\)。[Kurihara 推论 3.8](https://www.numdam.org/article/CM_1992__81_2_223_0.pdf) [单个权重的传播](FIRST_CASE_RAMIFIED_LIFT_RECIPROCITY.md)

**单位范数满射。** 相邻层的范数 \(\mathcal U_{j,k}\to\mathcal U_{j-1,k}\) 满射。先取低层一个实际全局单位 \(u\)。在 \(p\) 外其各局部都是不分歧范数，故由全局互反，在唯一的 \(p\) 素处也为局部范数。Hasse 范数定理给 \(u=N x\)。对除子取 \(k\) 投影，\(\operatorname{div}(e_k x)\in\ker N\)。相邻层若生成元为 \(\rho\)，则
\[
        \ker N\text{ 于 }\mathcal D_{j,k}
                   =(\rho-1)\mathcal D_{j,k}.
\]
在分裂的长 \(p\) 轨道上，这就是系数和为零；在固定轨道上，范数以剩余次数乘系数，核为零。用上面正合列把右侧的原像写为 \(\operatorname{div}(z)\)。将 \(e_k x\) 除以 \(z^{\rho-1}\) 得到同范数的单位。对实际单位投影再张量即得满射。因而只要指定上层 \(k\) 除子的范数已经正确，就能先主化该除子，再单用单位校正元素的范数。[循环扩张的 Hasse 范数定理，Milne 第 VIII 章定理 3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 保留原重数的范数列

令 \(Y_1=e_k f\in\mathcal V_{1,k}\)。在标签 \(1\) 上它的除子系数 \(\nu_{\mathfrak q}\) 是 \(w\) 乘一个 \(p\) 单位，且模所用 \(p^n\) 等于 \(w\)。其它标签按权重 \(\omega(j)^{-k}\) 缩放。先在每颗标签 \(1\) 的 \(\mathfrak q\) 上选相容的上方素，其它标签用 \(\Delta\) 共轭选。在 \(L_j\) 中把 \(\nu_{\mathfrak q}/f_j(\ell)\) 放到这颗选定素，其余上方素取零，其中
\[
                       f_j(\ell)=p^{\max(0,j-r_\ell)}
\]
是 \(L_j/K\) 的相对剩余次数。这样原系数经范数精确保留。各层能这样指定当且仅当 \(r_\ell+v_p(w)\ge j\) 对所有原素成立。指定的上层除子与前一层相容，属于权重 \(k\)。第 2 节逐层主化并以单位修正，得到
\[
      N_{L_j/L_{j-1}}Y_j=Y_{j-1},
\]
且 \(Y_j\) 的除子恰为指定除子。第二层所需条件由 \(r_\ell\ge2\) 自动给出。

令 \(\tau(\xi_j)=\xi_j^{1+p}\)，\(m_j=p^{j-1}\)。对各 \(j\) 取
\[
 \Theta_j=\sum_{t=0}^{m_j-1}u_t\tau^t,\quad
       u_t\equiv(1+p)^{-t}\bmod p^j,\ \ u_0=1,\qquad
                         A_j=Y_j^{\Theta_j}.
\]
于是 \(\tau A_j\equiv A_j^{1+p}\bmod L_j^{\times p^j}\)，使相对 Kummer 群在 \(K\) 上交换。其 \(\Delta\) 权重为 \(1-k=3\)，而 \(\operatorname{Gal}(L_j/K)\) 权重为零。投影到前者即得到 \(K\) 上的循环 \(\bmod p^j\) Artin 字符 \(\chi_{f,j}\)。这些字符逐层约化相容，因把 \(\Theta_j\) 按下标模 \(p^{j-2}\) 分组，组内系数模 \(p^{j-1}\) 一致，范数把组乘积送到 \(Y_{j-1}\)；底域字符之差若经圆分商，则权重不合，故为零。模 \(p\) 字符为 \(f\) 的 Kummer 字符 \(\chi_f\)。所有 \(\chi_{f,j}\) 在 \(p\) 和原支撑以外不分歧。[范数相容的 Kummer 投影](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md)

**原字符可提升到哪一层。** 放宽对精确除子的要求后，\(\chi_f\) 有循环 \(\bmod p^n\) 提升的充要条件是
\[
           r_\ell\ge n\quad\text{对每个 }p\nmid w\text{ 的原支撑素成立。}       \tag{1}
\]
必要性来自原模 \(p\) 字符在该素的驯惯性非零，而该处阿贝尔驯惯性的 \(p\) 部分只有 \(p^{r_\ell}\) 阶。充分性是先在 \(\mathcal V_{1,k}\) 除去一个 \(p\) 次幂，使 \(p\mid w\) 的全部轨道赋值清零。其所需除子可因 \(A_{K,k}=0\) 主化，且保持 \(\chi_f\)。剩余素全在 \(L_n/K\) 分裂，故能对改后的代表应用本节。这样得到的提升仍只允许在 \(p\) 和原支持处分歧。若还需保持实际 \(f\) 的全部赋值，则使用上面较精细的 \(r_\ell+v_p(w)\) 条件。

**指定的二阶字符可提升到哪一层。** 对上述构造的 \(\chi_{f,2}\)，延拓到模 \(p^n\)（\(n\ge2\)）的充要条件是
\[
   r_\ell+v_p(w)\ge n
      \qquad\text{对每个 }p^2\nmid w\text{ 的原支撑素成立。}       \tag{1a}
\]
在标签 \(1\) 的指定素，\(A_2\) 的赋值模 \(p^2\) 为 \(w\)，所以 \(\chi_{f,2}\) 对一个驯惯性生成元取 \(w\) 乘 \(p\) 单位。其在模 \(p^n\) 的提升必须被 \(p^{r_\ell}\) 杀死，这给必要性。反过来，在 \(L_2\) 用一个 \(p^2\) 次幂仅清掉 \(p^2\mid w\) 的那些轨道，并对其范数同步调整 \(Y_1\)。\(A_{L_2,k}=0\) 保证所需除子可主化，且模 \(p^2\) 的 \(A_2\) 不变。第 2 节使剩下的原重数能逐层送到 \(L_n\)，给出充分性。

因此 \(h=4\) 时，这种指定的 \(\chi_{f,2}\) **必不能提升到模 \(p^4\)**。若能提升，则 (1a) 使每个原素都有 \(r_\ell+v_p(w)\ge4\)，从而三组余因子的第四圆分位全为零，与此前三位两两不同相矛盾。如果二阶字符可提升到模 \(p^3\)，则至少两块各有 \(r_\ell+v_p(w)=3\) 的原素。这里的上界针对保留原重数的二阶字符；\(\chi_f\) 只给模 \(p\) 时使用 (1)。[第四圆分位的逐素加权和](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md)

## 4. 三条二阶关系共用一个修正根式

对第二层定义
\[
 B_2=Y_2^{(\Theta_2-\sum_{t=0}^{p-1}\tau^t)/p}
       \equiv Y_2^{-\sum_{t=0}^{p-1} t\tau^t}\pmod{L_2^{\times p}},
 \qquad A_2\equiv f B_2^p\pmod{L_2^{\times p^2}}.
\]
因为恒等项的系数为零，\(B_2\) 在每块的指定上方素处都是单位（模 \(p\) 可取单位代表）。对 \(\ell\) 上指定的 \(\mathfrak Q\) 及局部单位 \(z\)，记 \([z]_{j,\mathfrak Q}\) 为 \(z^{(\ell-1)/p^j}\) 相对于 \(\xi_j\bmod\mathfrak Q\) 的指数，先用于 \(\ell\equiv1\bmod p^j\) 的一次分支。该符号模 \(p^{j-1}\) 与前层相容。

将 \(\chi_{f,2}\) 的全局互反应用于 \(T_D\)。在标签 \(1\) 的 \(I_D\) 上，\(v(T_D)=v(f)=w\)，局部值为 \(w[f/T_D]_{2,\mathfrak Q}+pw[B_2]_{1,\mathfrak Q}\)。其它两组上 \(T_D\) 是单位，局部值为 \(-w[T_D]_{2,\mathfrak Q}\)。因为 \(T_D^p\equiv\pm1\)，该值被 \(p\) 整除。\(p\) 处 \(T_D\) 至少是局部 \(p^2\) 次幂，互反项为零。每个 \(\ell\) 的全部 \(e\) 个标签读值相同，因为 \(T_D\) 和 \(\chi_{f,2}\) 权重同为三。故
\[
 \boxed{\quad
 \sum_{\mathfrak q\mid I_D} w[T_D/f]_{2,\mathfrak Q}
  \equiv p\sum_{\mathfrak q\mid I_D}w[B_2]_{1,\mathfrak Q}
         -\sum_{E\ne D}\sum_{\mathfrak q\mid I_E}
                              w[T_D]_{2,\mathfrak Q}
                      \pmod{p^2}.
 \quad}                                                         \tag{2}
\]
三条关系由同一个 \(B_2\) 给出。把它与前稿对三条 \(T_D\) 分别开根所得的式 (10) 比较，在两种构造都存在且分支一致时，\(C_D\) 等于 (2) 右侧除以 \(-p\)；式 (2) 本身对 \(B_{p-3}\) 的正则性无要求。剩余目标变成 \(B_2\) 在各自原根理想上的三个行和，及非本行的单位根相位项。后一项在 \(\ell\equiv1\bmod p^3\) 处为零，因为当地 \(\mu_p\) 是 \(p^2\) 次方。[前稿逐行提升及修正](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#5-二次尖点互反的下一位)

## 5. \(h=4,\ R\) 是整数 \(p\) 次幂时的第三阶读值

此分支在全部原支撑上满足第三层的精确保重数条件。中央 \(p\mid w\)，两侧因 \(R\) 是整数 \(p\) 次幂而有 \(r_\ell\ge3\)，这是此前中央权重一开根给 \(\ell\mid ab\) 的同余。此外 \(R\equiv1\bmod p^4\)，而两侧的第四圆分位均非零。因此两侧各有一颗 \(r_\ell=3,\ p\nmid w\) 的素。由 (1)，\(\chi_f\) 可升到模 \(p^3\)，但任何模 \(p^4\) 字符都无法在这些原素上约化为 \(\chi_f\)。此分支的 (2) 非本行项全部消失：另一侧在 \(L_3\) 分裂，中央重数被 \(p\) 整除。[中央开根的整数后果](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) [三组第四位的比较](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#2-原整数余因子的第四位)

取 \(D=a\) 或 \(b\)。用模 \(p^4\) 的权重三系数构造 \(T_D\)，并与模 \(p^3\) 的旧系数相容。\(T_D\) 在 \(p\) 处实际上是局部 \(p^3\) 次幂。因为归一化的侧线性因子在 \(\lambda=1-\zeta_p\) 的深度为 \(he+1\)，其权重三对数的首个允许深度为 \(he+3\)。系数的模 \(p^4\) 修正更深，开一次根后仍有 \((h-1)e+3\) 的深度。以对数再除 \(p^3\) 时留下至少深度 3，可以取指数。故对 \(\chi_{f,3}\) 用主元 \(T_D\) 时 \(p\) 处仍无贡献。

置 \(B_3=Y_3^{(\Theta_3-\sum_{t=0}^{p^2-1}\tau^t)/p}\)，使 \(A_3\equiv fB_3^p\bmod L_3^{\times p^3}\)。在本行选定的 \(L_3\) 一次分支，\(B_3\) 是单位，因为恒等项系数为零。在非本行的原素，写 \(T_D\equiv\pm\zeta_p^{k_{\mathfrak q,D}}\)，指数取模 \(p\)。若 \(r_\ell\ge3\)，则该处的互反项为
\[
     -p^2 w k_{\mathfrak q,D}\,(\ell-1)/p^3\pmod{p^3}.
\]
若 \(r_\ell=2\)，该素只能在中央，在 \(L_3/K\) 的剩余次数是 \(p\)。指定上方素处的 \(A_3\) 赋值模 \(p^3\) 仍是 \(w\)：这一分支的稳定子由 \(\tau^p\) 生成，故赋值为 \((\nu_{\mathfrak q}/p)\sum_{u=0}^{p-1}(1+p)^{-pu}\equiv\nu_{\mathfrak q}\)。在局部次数 \(p\) 的扩张中可用 \(\xi_2^{k_{\mathfrak q,D}}\) 作为单位根部分的范数原像。高层驯符号于是给底域单位 \(T_D\) 的 Artin 值
\[
     -p^2(w/p)k_{\mathfrak q,D}\,(\ell-1)/p^2\pmod{p^3}.
\]
这里 \((\ell^p-1)/p^3\equiv(\ell-1)/p^2\bmod p\)。单位部分经范数读值时，中央的实际重数 \(w\) 在最后一位变成 \(w/p\)，不能用直接读一次高层 Frobenius 代替。

将上述两个非本行系数分别记入
\[
 L_D=\sum_{\substack{E\ne D,\ \mathfrak q\mid I_E\\ r_\ell\ge3}}
          w k_{\mathfrak q,D}\,\frac{\ell-1}{p^3}
     +\sum_{\substack{\mathfrak q\mid I_c\\r_\ell=2}}
          (w/p) k_{\mathfrak q,D}\,\frac{\ell-1}{p^2}\quad\text{于 }\mathbb F_p .
\]
在本行的值为 \(w[f/T_D]_{3,\mathfrak Q}+p w[B_3]_{2,\mathfrak Q}\)。逐标签求和，再用整体互反，得到
\[
 \boxed{\quad
 \sum_{\mathfrak q\mid I_D} w[T_D/f]_{3,\mathfrak Q}
       \equiv p\sum_{\mathfrak q\mid I_D} w[B_3]_{2,\mathfrak Q}
                           -p^2 L_D\pmod{p^3} .
 \quad}                                                         \tag{3}
\]
式 (3) 给出 \(R\) 为整数 \(p\) 次幂时两侧的完整三阶式。其中 \(r_\ell=2\) 的中央分支在二阶化为零，但在升阶后重新出现，重数减少一位。这个首项只需相应单位根的相位，完整未知的第三阶值集中在 \(B_3\) 的本行和。

## 6. 所得关系的范围

[有限复算](verify_common_cuspidal_lift.py)核对了 9,615 个群环提升系数、8,472 个有限惯性提升条件及 1,272 个实际有限域中的相位读值。其中 288 个中央非分裂模式的底域值非零，直接读高层时被乘 \(p\) 消去。有限复算检查范数系数、剩余域公式和群阶限制。原费马点的主理想等式及整体互反由正文证明。

式 (2) 已消去三条权重三根式的各自上层开根条件；构造依靠已知消失的同一个偶权重，而余因子的分裂和重数决定还能提升几层。一般 \(h=4\) 尚需从原三条整数幂约束本行修正，并把该修正和已知非零的 \(F_P(I_D)/p^2\) 联系起来。式 (3) 和提升上界确定了中央整数幂分支需要哪一层信息。后续证明已从中央圆分单位关系排除这一分支。[中央最大整数幂的排除](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md)
