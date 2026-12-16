# 中央循环域的反射界与长因子判据

在 \(v_p(c)=4\) 的中央循环域中，第三层提升只读取权重一类群中长度至少 \(p-1\) 的因子。反射把这类因子用实子域的 \(p\)-虚拟单位描述。若属矩阵留下一个可能的方向，该方向是否达到长度 \(p-1\) 可用导子圆分周期的有限精度读值判定。另给出适用于任意属秩的充分检验，以及由实际导子计算的整数 Stickelberger 消去元。

## 1. 实子域的反射维数

设 \(p\ge5\)，沿用深度四的 \(K=\mathbb Q(\zeta_p)\)、\(T=T_c\)、\(E=K(T^{1/p})=KF\)、\(\Gamma=\langle\gamma\rangle=\operatorname{Gal}(E/K)\) 与 \(e=p-1\)。实循环域 \(F/\mathbb Q\) 的次数为 \(p\)，\(p\) 在 \(F\) 完全分裂。它的导子为 \(N=\prod_{i=1}^t\ell_i\)，其中 \(\ell_i\mid R\) 且 \(p\nmid w_i=v_{\ell_i}(R)\)。各 \(\ell_i\equiv1\bmod p^2\)。在指定中央分支，用 \(-m/v\) 定二阶坐标，记 \(\eta_i(a)=[a]_{1,\ell_i}^{R}\) 为有理模 \(p\) 字符。与 \(N\) 互素的有理理想的算术 Artin 元在 \(F\) 上为 \(\gamma^{\eta(a)}\)，其中 \(\eta=\sum_i w_i\eta_i\)。特别地 \(\eta(p)=0\)。[中央循环域与原重数](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#1-由中央理想确定的底域变换) [有理中央字符](SECOND_CASE_CYCLIC_LIFT_AND_EXPLICIT_NORM_ROW.md#1-原中央字符的二阶提升)

记 \(\mathcal O=\mathbb Z_p[X]/(\Phi_p(X))\)，\(\varpi=X-1\) 对应 \(\gamma-1\)，并令 \(C=(\operatorname{Cl}(E)\{p\})_1\)。已有分解
\[
       C\simeq\bigoplus_{i=1}^t\mathcal O/(\varpi^{n_i}),\qquad n_i\ge1 .
\]
实子域的 \(p\) 类群记为 \(A_F\)。范数 \(\sum_{j=0}^{p-1}\gamma^j\) 经有理理想类群，故在 \(A_F\) 上为零。歧义类数公式给 \(|A_F^\Gamma|=p^{t-1}\)，因为底域类数为一，所有分歧指数为 \(p\)，无穷处实分裂，且有理单位 \(\{\pm1\}\) 都是单位范数。因此 \(A_F\) 作为 \(\mathcal O\)-模恰有 \(t-1\) 个循环因子，设其长度为 \(m_j\)。歧义类也全由固定理想表示，因为范数单位商平凡。为区分固定类与 \(p\)-扭结，写 \(a_j=\min(m_j,e)\)、\(\mu=\sum_{j=1}^{t-1}(a_j-1)\)，则 \(\dim_{\mathbb F_p}A_F[p]=t-1+\mu\)。[Lemmermeyer，歧义类数公式及范数单位正合列](https://arxiv.org/pdf/1309.1071)

在 \(F^\times/F^{\times p}\) 中取 \(V_F\)，由所有有限赋值都被 \(p\) 整除的元素类组成。将主理想除以 \(p\)，给出正合列
\[
   0\longrightarrow \mathcal O_F^\times/\mathcal O_F^{\times p}
     \longrightarrow V_F\longrightarrow A_F[p]\longrightarrow0 .
\]
按 \(F\) 的 \(p\) 个 \(p\) 进嵌入，令 \(L_F(v)\) 的第 \(s\) 项是把该处的 \(p\) 次幂赋值因子剥去后，所得单位的对数
\(\log(v_{p,s,0}^{e})/p\bmod p\)。这是良定的 \(\Gamma\)-等变映射。记 \(d=\dim_{\mathbb F_p}L_F(V_F)\)。Kummer 对偶给
\[
           \ker L_F\simeq\operatorname{Hom}(C,\mathbb F_p),\qquad
 \boxed{\quad
        \sum_{i=1}^t\min(n_i,e)=p+t-2+\mu-d .
       \quad}                                                       \tag{1}
\]
具体地，权重一的 Kummer 字符对应于 \(\Delta=\operatorname{Gal}(E/F)\) 不变的根式类，因 \([E:F]=e\) 与 \(p\) 互素，取范数可由 \(F^\times\) 表示。\(p\) 外不分歧等价于根式的赋值被 \(p\) 整除，且这条件在 \(E/F\) 下不变。每个 \(p\) 上方的完备化为 \(K_\lambda=\mathbb Q_p(\zeta_p)\)，由整个 \(\Delta\) 固定该处。局部不分歧字符是平凡权重，因此权重一的不分歧条件要求该处字符为零。对来自 \(\mathbb Q_p^\times\) 的根式，局部 \(p\) 次幂条件恰为赋值被 \(p\) 整除及单位的 \(L_F\) 项为零。最后用狄利克雷单位定理给出的单位维数 \(p-1\)，以及 \(p\mathcal O=\varpi^{p-1}\mathcal O\)。[已有单导子的局部反射读值](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#5-提升的下降差及可计算的单位判据) [Sharifi，Kummer 反射，§4.4](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

还可保留模结构。令 \(\mathscr R=\mathcal O/p\mathcal O\)。因 \(N_{F/\mathbb Q}v\in\mathbb Q^{\times p}\) 对 \(v\in V_F\) 成立，\(V_F\) 是 \(\mathscr R\)-模，且 \(L_F\) 的像在 \(\mathbb F_p^{\,p}\) 的增广子模中，后者同构于 \(\mathscr R\)。单位模 \(\mathcal O_F^\times/\mathcal O_F^{\times p}\simeq\mathscr R\)。若 \(A_F[p]\) 的一个生成元长度为 \(a\)，则其任一提升乘 \(\varpi^a\) 后落在单位模中并被 \(\varpi^{e-a}\) 消去，所以是单位模中的 \(\varpi^a\) 倍。减去相应单位可选到长度 \(a\) 的提升。因此
\[
                  V_F\simeq \mathscr R\oplus
                                 \bigoplus_j\mathscr R/(\varpi^{a_j}).
\]
全部 \(t\) 个有理类 \([\ell_j]\) 都在 \(V_F^\Gamma\)，且彼此线性独立。因为有理数若在实正规域 \(F\) 中有 \(p\) 次根，该根的所有共轭都是唯一的实根，所以在 \(\mathbb Q\) 中。这些类因此张成 \(V_F^\Gamma\)，又因 \(\ell_i\equiv1\bmod p^2\)，全被 \(L_F\) 消去。每个长度 \(a\) 因子的 \(L_F\) 像的维数至多 \(a-1\)。

记 \(\Lambda=\varpi^{p-2}C[p]\)，\(r_F=\#\{j:m_j\ge e\}\)。由 Kummer 对偶，\(\dim\Lambda\) 恰是 \(\ker L_F\) 中满长 \(e\) 因子的个数。把 \(V_F\) 分成 \(r_F+1\) 个自由 \(\mathscr R\) 因子和短因子，记两组在 \(L_F\) 下的像为 \(I_{\rm full},I_{\rm short}\subset\mathscr R\)。若 \(I_{\rm full}\subseteq I_{\rm short}\)，每个自由生成元可用短因子修正到核中。若 \(I_{\rm full}\supsetneq I_{\rm short}\)，可选一个自由生成元使其像生成 \(I_{\rm full}\)，其余自由生成元的像减去它的倍数。核的元素在这一生成元上的系数均被 \(\varpi\) 整除。故
\[
           \dim\Lambda=r_F+\mathbf 1_{I_{\rm full}\subseteq I_{\rm short}} .
                                                                    \tag{2}
\]
特别地，实类群没有长度至少 \(p-1\) 的因子时，\(\Lambda\) 至多一维。

令 \(\mathcal G\) 为 \(C^\Gamma\to C/\varpi C\) 的属矩阵，\(q=t-\operatorname{rank}\mathcal G\) 是 \(n_i>1\) 的因子数。当 \(q=1\)，唯一长于一的因子截断长度由 (1) 给出 \(e+\mu-d\)。因此 \(\Lambda\ne0\) 恰当 \(d=\mu\)，此时 \(\Lambda\) 是 \(C^\Gamma\to C/\varpi C\) 的一维核。用旧稿的 \(x_1,\ldots,x_t,x_*\) 表示 \(C^\Gamma\)，其中唯一的生成元关系为 \(\mathbf w=(w_1,\ldots,w_t,0)^{\mathsf T}\)。取任意 \(\mathbf b\in\ker\mathcal G\setminus\langle\mathbf w\rangle\)。令 \(\mathbf y_A\) 是 \(A=m^{k_1}v^{k_2}\) 的提升泛函在这些生成元上的值。在 \(q=1\) 时有
\[
    \text{指定的第三层提升不存在}
          \quad\Longleftrightarrow\quad d=\mu\ \text{且}\ \mathbf y_A\mathbf b\ne0 .
                                                                    \tag{3}
\]
\(\mathbf y_A\mathbf w=0\)，故检验与 \(\mathbf b\) 的选择无关。第 3 节将 \(d=\mu\) 变为有限精度圆分周期条件。[第三层障碍的固定线公式](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#2-p-阶类的范数余项与原浅素) [加权障碍行的显式计算](SECOND_CASE_CYCLIC_LIFT_AND_EXPLICIT_NORM_ROW.md#3-第三层障碍的范数单位值)

## 2. 实属矩阵是中央强歧义矩阵的转置

记 \(G\) 为 \(\mathcal G=[G\mid h]\) 的前 \(t\) 列，\(G_{ij}=[\ell_i]_{1,\ell_j}^{R}\) 对 \(i\ne j\)，\(G\mathbf w_{1:t}=0\)。对每个 \(\eta_i\) 取其有理循环 \(p\) 次域 \(F_i\)，则 \(F\subset F_{\rm gen}:=\prod_iF_i\)。这些域的导子互素，\(\operatorname{Gal}(F_{\rm gen}/\mathbb Q)\simeq\mathbb F_p^t\)。每个 \(\ell_j\) 的惯性为第 \(j\) 个坐标轴，且在 \(F\) 上仍有阶 \(p\)，所以 \(F_{\rm gen}/F\) 不分歧。其次数 \(p^{t-1}\) 与 \(A_F/\varpi A_F\) 的阶数相同，故 \(\eta_i|_F\) 给全部不变的普通模 \(p\) 字符。

设 \(\mathfrak l_j\) 是 \(F\) 中唯一的 \(\ell_j\) 上方素。其在 \(F_{\rm gen}/F\) 中的 Frobenius 在第 \(i\ne j\) 个坐标为 \(\eta_i(\ell_j)\)，理由是 \(\mathfrak l_j\) 的绝对剩余次数为一。第 \(j\) 个坐标由 \(\sum_i w_i(\eta_i|_F)=0\) 决定。因此，固定理想类上的实属矩阵为 \(G^{\mathsf T}\)，包括对角线。又 \(A_F^\Gamma\) 由这些 \(\mathfrak l_j\) 生成，故
\[
 \operatorname{rank}G
   =\#\{\text{\(A_F\) 的 \(\mathcal O\)-循环因子中长度恰为一者}\}.
                                                                    \tag{4}
\]
这给出 (3) 中对数检测的精确缩减。

- 若 \(\operatorname{rank}G=t-1\)，则 \(A_F=A_F^\Gamma\)，全部 \(p\) 阶类可用 \((\ell_i)=\mathfrak l_i^p\) 的有理根式代表。由于 \(\ell_i\equiv1\bmod p^2\)，这些代表的 \(L_F\) 值为零。故 \(L_F(V_F)\) 只由全局单位给出。
- 若 \(\operatorname{rank}G=t-2\) 且 \(\operatorname{rank}\mathcal G=t-1\)，则 \(A_F\) 只有一个长度 \(m\ge2\) 的因子，全局单位之外只需为该因子的 \(p\)-扭结取一个 \(\mathcal O\)-生成元并读其主元的 \(L_F\)。其余实类可由有理 \(\ell_i\) 代表。在此分支 \(h\notin\operatorname{col}G\)，所以 \(\mathbf b=(b_1,\ldots,b_t,0)^{\mathsf T}\) 来自固定理想。式 (3) 的最后一项可写为
  \[
         \mathbf y_A\mathbf b=\frac2e\sum_j b_j\eta_j(B_{\rm s}) .
                                                                    \tag{5}
  \]
  其中 \(B_{\rm s}=m_{\rm s}^{k_1}v_{\rm s}^{-k_2}\)，\(m_{\rm s},v_{\rm s}\) 保留 \(r_\ell=2\) 的原素幂。有理字符 \(\sum_j b_j\eta_j\) 拉回 \(F\) 后，是消去所有固定理想类的唯一实属方向。由 \(G(b_1,\ldots,b_t)^{\mathsf T}=0\) 即可计算。
- 若 \(\operatorname{rank}G\le t-3\)，则 \(\mathcal G\) 至少留下两个方向。式 (2) 给长因子数量界 \(\dim\Lambda\le t-\operatorname{rank}G\)。

## 3. 实单位只需检测一个圆分周期向量

以下取 \(t\ge2\)。置 \(\pi_F=N_{\mathbb Q(\zeta_N)/F}(1-\zeta_N)\)，它是真正的全局单位，因为 \(\Phi_N(1)=1\)。用加法记 \(\mathcal U=\mathcal O_F^\times\otimes\mathbb Z_p\)。这是秩一的自由 \(\mathcal O\)-模：范数消去它，且它无 \(\mathbb Z_p\)-挠，\(\mathbb Z_p\) 秩为 \(p-1\)。由实循环域的圆分单位指数公式，
\[
        [\mathcal U:\mathcal O\pi_F]
                         =p^{v_p(h_F)-1}.                         \tag{6}
\]
所用情形是次数 \(p\)，所有分歧素全分歧且驯分歧，导子为 \(N\)。这些假设均由中央域满足。式中指数的 \(-1\) 来自导子圆分单位的指数公式。[Greither–Kučera，§1 中 Theorem 2 后的 Remark](https://www.impan.pl/shop/en/publication/transaction/download/product/83198#page=4)

用 \(\lambda_j\) 记 \(F\) 的 \(p\) 个 \(p\) 进嵌入，以 \(\gamma\) 的作用排列。令
\[
 \mathcal M=\bigl\{(u_j)_{j=0}^{p-1}\in\mathbb Z_p^p:\ \sum_j u_j=0\bigr\},
 \qquad
 \mathcal L(v)=\bigl(\log(\lambda_j(v)^e)/p\bigr)_j .
\]
对全局单位 \(\mathcal L\) 为 \(\mathcal O\)-线性，\(\mathcal M\) 是循环群环的增广理想，也为秩一自由 \(\mathcal O\)-模。模 \(p\mathcal M\) 即 \(L_F\) 在单位上的检测。记 \(v=\operatorname{ord}_\varpi(\mathcal L(\pi_F);\mathcal M)\)，零值的阶取 \(+\infty\)。再令 \(k=v_p(h_F)-1\)，则 \(\pi_F\) 生成 \(\varpi^k\mathcal U\)，故单位的像秩为 \(d_U=\max(0,e+k-v)\)。

在 \(q=1\) 时，(1) 保证 \(d\ge\mu\)，而每个 \(A_F[p]\) 因子的像长至多 \(a_j-1\le\mu\)。所有像是同一个循环模 \(\mathscr R\) 的子模，彼此嵌套，所以 \(d=\mu\) 恰当 \(d_U\le\mu\)。若所有 \(m_j\le e\)，有 \(k=\mu+t-2\)。若有 \(m_j>e\)，则 \(k\ge t+e-2\)，(2) 又保证 \(\Lambda\ne0\)。两种情形给出同一个有限判据
\[
 \boxed{\quad
 q=1\ \text{时}\qquad \Lambda\ne0\quad\Longleftrightarrow\quad
          \mathcal L(\pi_F)\in\varpi^{t+p-3}\mathcal M .
 \quad}                                                            \tag{7}
\]
因此，即使实类群并非全由长度一的因子组成，\(q=1\) 时也可以用 (7) 与 \(\mathbf y_A\mathbf b\) 直接决定指定提升。式 (7) 不需要知道 \(k\) 的值。

一般 \(q\ge1\) 时，若 \(\Lambda\ne0\)，就有 \(\sum_i(\min(n_i,e)-1)\ge e-1+(q-1)\)。由 (1) 得 \(d\le\mu-(q-1)\)。用 \(k\ge\mu+t-2\) 及 \(d_U\le d\)，得到
\[
          \Lambda\ne0\quad\Longrightarrow\quad
                  v\ge t+p+q-4 .                                  \tag{7a}
\]
所以当 \(q>1\) 时，只要周期向量达不到这个阶，仍可排除长因子。按 \(p\) 进精度，比较 \(v\ge s\) 只须将周期算到模 \(p^{1+\lceil s/e\rceil}\)，在增广理想的整基中取对数。若 \(t=1\)，用旧稿的单导子模 \(p^2\) 周期判据，因为该处 \(\pi_F\) 是分歧素的生成元。

若已读出有限的 \(v\)，同一个计数还给出 \((p-3)\dim\Lambda+q\le v-t+1\)。确实，每个长因子在一个长度大于一的因子最低贡献之外另贡献 \(e-2\)，而 (1) 中剩余总长度至多 \(e-1+\mu-d_U\le v-t+1\)。

## 4. 从有效中央导子得到整数消去元

令 \(f=pN\)、\(L=\mathbb Q(\zeta_f)\)，记 \(\overline\sigma_a=\sigma_a|_E\)，其中 \(\sigma_a(\zeta_f)=\zeta_f^a\)。取
\[
       \Theta_E=\frac1{pN}
          \sum_{\substack{1\le a<f\\(a,f)=1}}a\,\overline\sigma_a^{-1}.
                                                                    \tag{8}
\]
在本问题的导子上，\(\Theta_E\) 是整数群环元素，且消去 \(C\)。这个结论可直接由高斯和给出。通常的整数消去元需外乘 \((b-\sigma_b)\)；在此权重上，取 \(\eta(b)\ne0\) 时，这个因子有恰好一个 \(\varpi\) 位。直接取范数可保留该位。

首先 \(N_{L/E}\mu_f=1\)。对 \(\mu_p\) 是因为 \([L:E]=\varphi(N)/p\) 被 \(p\) 整除。对 \(\mu_{\ell_i}\) 是因为 \(E\) 不含非平凡的 \(\ell_i\) 次单位根，由 \(\ell_i-1\ge p^2> [E:\mathbb Q]\) 得出。故每个到 \(E\) 的同一限制的 \(a\)，其模 \(f\) 代表的和为零模 \(f\)，这给出 (8) 的整性。

对任意 \(c_1\in C\)，存在一颗在 \(L\) 完全分裂的有理素 \(q_0\) 及 \(E\) 的上方素 \(\mathfrak q\)，使 \([\mathfrak q]_1=c_1\)。确实，令 \(H_C/E\) 为普通 Hilbert \(p\) 类域中由权重一商 \(C\) 对应的子域。它在 \(\mathbb Q\) 上正规，而 \(H_C\cap L\) 在 \(\mathbb Q\) 上阿贝尔，其相对 Galois 群是 \(C\) 的平凡 \(\Delta\) 权重商，故 \(H_C\cap L=E\)。在 \(H_C L/\mathbb Q\) 取具有 \((c_1,1)\) 共轭类的算术 Frobenius，再选择相应的上方素即可。[Chebotarev 和 Hilbert 类域，Milne 第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

选 \(\mathfrak l\mid\mathfrak q\) 于 \(L\)，设 \(\chi:\mathbb F_{q_0}^\times\to\mu_f\) 约化为 \(u^{-(q_0-1)/f}\bmod\mathfrak l\)，取 \(g=\sum_{u=1}^{q_0-1}\chi(u)\zeta_{q_0}^u\)。在 \(\sigma_a^{-1}\mathfrak l\) 的全分歧上方素，高斯和以 \(\zeta_{q_0}-1\) 展开，第一个非零项的次数为 \(a(q_0-1)/f\)。这是因为低次系数模 \(q_0\) 为 \(\sum_{u=1}^{q_0-1}u^{-a(q_0-1)/f}\binom uj=0\)，而在 \(j=a(q_0-1)/f\) 时为 \(-1/j!\)。低次系数被 \(q_0\) 整除，故在上方的赋值至少为 \(q_0-1\)。又 \(g(\chi)g(\chi^{-1})=q_0\chi(-1)\)，所以 \(g\) 的除子只在 \(q_0\) 上。这给出 \(g^{q_0-1}\) 在 \(L\) 中的除子 \((q_0-1)\Theta_L\mathfrak l\)，其中 \(\Theta_L\) 为 (8) 在 \(L\) 上的未限制形式。

置 \(G_{q_0}=N_{L(\zeta_{q_0})/E(\zeta_{q_0})}g\)。当 \(\zeta_{q_0}\mapsto\zeta_{q_0}^u\) 时，\(G_{q_0}\) 乘以 \(N_{L/E}(\chi(u))^{-1}=1\)，故 \(G_{q_0}\in E\)。对上述除子取范数后除去公共系数 \(q_0-1\)，得 \(\operatorname{div}_E G_{q_0}=\Theta_E\mathfrak q\)。所以 \(\Theta_E C=0\)。[高斯和的惯性与经典 Stickelberger 公式，Sharifi §4.5](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

令 \(\vartheta\) 为 (8) 在权重一的 \(\mathcal O\) 中的像，有
\[
     \vartheta=\frac1{pN}\sum_{a\in(\mathbb Z/pN)^\times}
                              a\,\omega(a)^{-1}X^{-\eta(a)} .
                                                                    \tag{9}
\]
指标 \(a\) 用 \(1\le a<pN\) 的整数代表。若 \(v_\varpi(\vartheta)=k<\infty\)，则 \(\max_i n_i\le k\)；特别地，\(\vartheta\bmod p\ne0\) 时所有第三层提升均存在。

## 5. 导子的有限调和和及圆分周期

设 \(H_j=\sum_{u=1}^j u^{-1}\in\mathbb F_p\)，\(H_{-1}=H_0=0\)。式 (9) 可在模 \(p\) 化为
\[
 \boxed{\quad
 \vartheta\equiv
  \sum_{\substack{1\le x<N\\(x,N)=1}}
        H_{(x\bmod p)-1}\,X^{-\eta(x)}\pmod p .
 \quad}                                                            \tag{10}
\]
这里 \(x\bmod p\) 用 \(0,\ldots,p-1\) 的代表；也可用 \(H_{\lfloor px/N\rfloor}\) 替换，因为 \(\eta(p)=0\) 且 \(H_{p-j-1}=H_j\)。证明时把 \(a=x+jN\)，\(0\le j<p\)，按是否被 \(p\) 整除筛选，提取 \(D(a)=(a\,\omega(a)^{-1}-1)/p\)。提取的常数方向在 \(\mathcal O\) 中为零，并且在完整的群环 \(\mathbb Z_p[X]/(X^p-1)\) 中模 \(p\) 也为零，因为其系数为 \(e\varphi(N)/(p^2N)\)，而 \(v_p(\varphi(N))\ge3\)。后一不等式对 \(t\ge2\) 来自各 \(\ell_i\equiv1\bmod p^2\)；对 \(t=1\) 则由 \(R\equiv1\bmod p^3\) 得 \(\ell_1\equiv1\bmod p^3\)。因 \(N\equiv1\bmod p^2\)，有 \(D(x+jN)\equiv D(x+j)\bmod p\)。写 \(x=kp+r\)，这一组 \(D\) 之和模 \(p\) 为 \(\sum_{u=1}^{p-1}D(u)+H_{r-1}\)，因为循环到较小的正剩余 \(u\) 时多加 \(u^{-1}\)，公因子 \(k\) 乘的全部逆元和为零。常数 \(\sum D(u)\) 的分量也为零，因为 \(\varphi(N)/p\) 被 \(p\) 整除。

实际上，(10) 与实圆分周期还有一个直接恒等式。选 \(p\) 上的嵌入，设 \(z\) 为 \(\zeta_N\) 的模 \(p\) 剩余，定义
\[
 P_s=\frac{\log\!\left(\prod_{\eta(a)=s}(1-\zeta_N^a)^{e}\right)}p
                       \bmod p,\qquad
 J(X)=\sum_{a\in(\mathbb Z/N)^\times}z^aX^{\eta(a)} ,
\]
其中 \(P_s\) 所用乘积属于 \(F\)，且在该嵌入的 \(p\) 完备化中为单位。若 \(t=1\) 它是 \(\pi_F\) 的共轭，亦可取此对数。设 \(\overline\vartheta\) 为 (10) 在完整的模 \(p\) 循环群环中的表达式，则
\[
               \sum_{s=0}^{p-1}P_s X^s=J(X)\overline\vartheta
                                  \quad\text{于 }k[X]/(X^p-1),      \tag{11}
\]
其中 \(k\) 为含 \(z\) 的有限剩余域。\(J(1)=(-1)^t\ne0\)，故 \(J\) 可逆。

为证 (11)，因 \(\eta(p)=0\)，每组 \(a\mapsto pa\) 置换分母，展开
\[
 \frac{(1-y)^p}{1-y^p}\equiv
            1-p\frac{\sum_{i=1}^{p-1}y^i/i}{1-y^p}\pmod{p^2}.
\]
取每组乘积后，减一除以 \(p\)，即得 \(P_s\)。对 \(y^N=1,\ y\ne1\)，用 \((1-y^p)^{-1}=-\sum_{j=0}^{N-1} j y^{pj}/N\)。在所得和中，\(y^x\) 的系数模 \(p\) 为 \(H_{(x\bmod p)-1}/N\)。确实，令 \(x=kp+r\)，则对 \(i=1,\ldots,p-1\)，由 \(i+pj\equiv x\bmod N\)、\(0\le j<N\) 得 \(j\equiv k+\mathbf1_{i<r}\bmod p\)。这里 \(N\equiv1\bmod p^2\)。于是系数为 \(\sum_i(k+\mathbf1_{i<r})/i\)。若 \(x\) 与 \(N\) 不互素，取任一 \(\ell_j\mid(x,N)\)，内和对该局部坐标不依赖 \(z^{ax}\)，而字符权重给因子 \((\ell_j-1)/p\)，模 \(p\) 消失。若 \(x\) 与 \(N\) 互素，替换 \(a\mapsto ax\) 得 \(J(X)X^{-\eta(x)}\)。这证明 (11)。\(J(1)\) 的值由平方自由导子的单位根和给出。

当 \(t=1\)，(11) 说明 \(\vartheta\bmod p\ne0\) 恰当 \(P_s\) 非常向量，且其首个 \(\varpi\) 位等于 \(n_1\)（只要 \(n_1<p-1\)）。因为实单位的像由 \(\pi_F\) 的共轭差生成，若 (11) 的左边首项阶为 \(j\le p-2\)，则该像的秩为 \(p-1-j\)，由 (1) 得 \(n_1=j\)。一阶 \(\varpi\) 系数也等于原属列 \(h_1\)。具体地，用 (10) 的分段权 \(H_{\lfloor px/\ell_1\rfloor}\)，令 \(M=(\ell_1-1)/p\)。分段求和 \(-\sum_x H_{\lfloor px/\ell_1\rfloor}\eta(x)\) 等于 \(\sum_{s=1}^{p-1}s^{-1}\eta((sM)!)\)，正是上一稿从高斯和单位部分得到的 \(h_1\)。[单有效素的圆分周期判据及高斯和计算](SECOND_CASE_CYCLIC_LIFT_AND_EXPLICIT_NORM_ROW.md#6-单导子的高斯和公式与复算)

## 6. 证据范围与仍需的整数约束

[复算程序](verify_central_reflection_and_long_factor.py)在 \(p=5,7\) 检查 3,360 个显式局部对数核模型，并用两种算法计算 (9)、(10)。另外直接在有限扩张中读取圆分周期模 \(25\)，对 \(p=5\)、\(N=251,21001,28001,101\cdot151\) 核对 (11)。在 \(N=101\cdot151\) 的例子，取本原根 \(2,6\) 的离散指数分别乘 \(1,3\) 后相加定义 \(\eta\)。各贡献可视为原中央二阶根坐标的不同选择。取两有效素重数均为一，则 \(N\equiv1\bmod125\)，\(\eta(5)=0\)。此例 \(G=\left(\begin{smallmatrix}3&2\\4&1\end{smallmatrix}\right)\) 的秩为一，周期对数为 \((0,2,4,1,3)\)（允许循环移位）。导子单位已生成实单位模，其对数像秩为二。式 (1) 给出 \(n_i=1,2\)，所以恰是属矩阵留下一个方向而该方向达不到长度四的情形。

另有真实的长因子例子。对 \(p=5\)、\(N=989251\)（素数），\(N\equiv1\bmod125\)，且 \(5\) 在实五次子域分裂。取本原根 \(2\) 的离散指数模 \(5\) 定向，\(\Theta_E\) 的权重一完整群环系数模 \(25\) 为 \((8,8,23,18,18)\)。模 \(5\) 为非零常向量，所以由 (11) 得单导子周期对数也为非零常向量，(1) 给 \(n_1\ge4\)。剥去 \(\Phi_5(X)\) 后按 \(1,\varpi,\varpi^2,\varpi^3\) 展开，系数模 \(25\) 为 \((10,0,5,0)\)。故 \(v_\varpi(\vartheta)=4\)，(9) 的消去关系给 \(n_1=4\)。这表明只用导子条件和 \(p\) 分裂，长因子确实可以出现。这里的有限计算用于检验辅助数域。

当属矩阵只留下一个方向，(3) 与 (7) 给出必要且充分的有限检验。属矩阵留下多个方向时，(2) 精确控制因子数量，(7a) 给出排除长因子的充分检验。若指定提升存在，仍须从原整数方程约束下降差在实侧支撑上的值；若提升受阻，也须从整数条件排除相应的周期及剩余符号配置。上述类群计算适用于满足导子条件的辅助域。
