# 有理素数 \(p\) 的全塔范数判据与原和 \(a+b\)

设 \(p\ge11\) 为素数，\(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(p\mid c\)，\(h=v_p(c)\ge3\)。以下结论均指同一个三元组。取带符号整数根
\[
 m_a^p=a+c,\qquad m_b^p=b+c,\qquad n^p=p(a+b).
\]
两侧的正整数余因子为 \(W_a=-b/m_a,\ W_b=-a/m_b\)，中央余因子为 \(R=-c/n\)。用 \(e=p-1\)，\(Q_k\) 表示 \(\mathbf Q(\mu_{p^{k+1}})\) 中次数 \(p^k\) 的子域，\(Q_0=\mathbf Q\)。对 \(D=a,b\) 令 \(S_D=\{q\mid W_D:p\nmid w_q\}\)，\(w_q=v_q(W_D)\)，在每个这样的素处令 \(z_q=-D/c\bmod q\)。它是本原 \(p\) 次单位根。沿用加法字符
\[
 [u]_q=\log_{z_q}(u^{(q-1)/p}\bmod q),\qquad
 \chi_D(u)=\frac2e\sum_{q\in S_D} w_q[u]_q .
\]
在数域元素上使用符号时，须在上方选定一次素再约化。对有理字符 \(\eta\) 记其域为 \(K_\eta\)，零字符的域是 \(\mathbf Q\)。记 \(N_L=N_{L/\mathbf Q}(L^\times)\)。[原整数分解、导子及权一互反](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 1. 两个原符号的实际值

置 \(\eta=x\chi_a+y\chi_b\)，\(x,y\in\mathbf F_p\)。则 \(p\) 在 \(Q_kK_\eta/\mathbf Q\) 处处为当地范数。对所有 \(k\ge1\)，有
\[
 \boxed{\quad
 p\in N_{Q_kK_\eta}
 \quad\Longleftrightarrow\quad
 (x-y)\frac{c/p^3}{a}=0\quad\text{于 }\mathbf F_p .
 \quad}                                                               \tag{1}
\]
在 \(h=3\) 时这恰好选出 \(x=y\) 的直线。对 \(h\ge4\)，全部侧字符组合均通过检验。

先核对当地条件。每个 \(q\mid W_D\) 满足 \(q\equiv1\bmod p^2\)，另一个坐标 \(D'\) 在此为零，故 \(c\equiv m_{D'}^p,\ D=-z_qc\)。由 \(n^p=p(a+b)\equiv pD\bmod q\)，知 \(p\) 是 \(q\) 处的 \(p\) 次剩余。因而它是 \(K_\eta\) 各分歧处的单位范数。在素数 \(p\) 处该温和域分裂。这也直接来自各导子素处 \([p]_q=0\)。其他不分歧处的单位均为当地范数。数 \(p\) 还是每个 \(Q_k\) 的全局范数，可取 \(N_{\mathbf Q(\mu_{p^{k+1}})/Q_k}(1-\zeta_{p^{k+1}})\) 作原像。合成域的当地条件由阿贝尔互反合并。[局部与整体互反，Milne 第 I、V 章](https://www.jmilne.org/math/CourseNotes/cft.html)

在 \(Q_1\) 置 \(b_0=N_{\mathbf Q(\mu_{p^2})/Q_1}(1-\zeta_{p^2})\)，\(b_i=\sigma^i b_0\)，其中 \(\sigma\) 由 \(\zeta_{p^2}\mapsto\zeta_{p^2}^{1+p}\) 诱导。定义
\[
 U=\prod_{i=0}^{p-1}(b_i/b_0)^{p-1-i},\qquad
 V=\prod_{i=0}^{p-1}b_i^i .
\]
由 \(\prod b_i=p\) 直接得到
\[
 UV=p^{p-1} b_0^{-p(p-1)/2}.
\]
因此在每个实际侧素有 \([V]_q=-[U]_q\)。该值与 \(q\) 的上方分支无关，因为 \(\sigma V/V=b_0^p/p\)，而 \(p\) 在 \(q\) 可开 \(p\) 次根。

写 \(T_D=(c/p^3)/D\bmod p\)，则
\[
                \sum_{q\mid W_D}w_q[U]_q=T_D.                       \tag{2}
\]
在 \(h=3\) 这是[原根字符稿式 (14)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)。对 \(h>3\) 可从同一底层等式重新计算。权一塔的规范坐标 \(c_\infty=v\Lambda\)，\(v\equiv1\bmod p\)，对根理想 \(J_D^p=(D+\zeta_p c)\) 满足 \(p^2\Lambda(J_D)=-L(-c/D)\)，其中 \(L(X)=X+O(X^2)\) 在 \(p\mathbf Z_p\) 上成立。各 \(q\mid W_D\) 在首层分裂，第二层坐标 \(c_2(\mathfrak q)/p\) 是 \([\beta_q]_q+[U]_q\)，其中 \(\beta_q^p=p\bmod q\)。对原重数求和得到 \(c_\infty(J_D)/p\equiv T_D\bmod p\)。这用到 \(v_p(\Lambda(J_D))=h-2\)；在 \(h>3\) 时两边都为零。各 \(\beta_q\) 的带重数符号和由有理 \(p\) 的开根互反式消失，各处选择改变一个 \(p\) 次单位根也不改符号。于是 (2) 成立。[逐素第二层及主理想公式 (4)、(5)](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md) · [开根的带重数消失式 (10)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

最后检验元素范数。取 \(b_0\) 作 \(p\) 在 \(Q_1\) 的范数原像，在每个导子素的 \(p\) 个位置以 \(\sigma^{-i}\mathfrak q\) 编号。用负的当地算术 Artin 映射约定，[坐标差稿式 (4)、(13)](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md) 给出
\[
 \mathcal B_{\chi_D}(p)=\frac2e\sum_{q\in S_D}w_q[V]_q
                 =-\frac2e T_D,\qquad
 \mathcal B_{\eta}(p)=-\frac2e(x-y)T_a .                             \tag{3}
\]
最后一步用 \(b\equiv-a\bmod p\)。这个公式的线性来自同一个范数原像和同一套编号。当地处处为范数时，\(\mathcal B_{\eta}(p)=0\) 等价于 \(p\in N_{Q_1K_\eta}\)，其证明是对每个 \(p\) 元轨道解相邻差分，再用总 Artin 和为零拼成主伊代尔。对更高层，[范数塔稿式 (11)](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md) 给 \(N_{Q_kK_\eta}=N_{Q_1K_\eta}\cap N_{Q_k}\)。这证明 (1)，包括 \(\eta=0\)。

## 2. 全塔的范数及第三个整数和

以下取 \(h=3\)。令 \(\chi_0\) 为中央余因子的原字符，\(F_k=Q_kK_{\chi_a}K_{\chi_b}K_{\chi_0}\)。则
\[
            \boxed{\displaystyle \bigcap_{k\ge1}N_{F_k}
                        =\{\pm p^{pj}:j\in\mathbf Z\}.}              \tag{4}
\]
事实上原塔的交只可能由 \(-1,p,p^p\) 中的范数生成，且总含 \(p^p\)。这也可从有理圆分塔的逐素范数判据和 \(y^p\in N_{F_k}\Longleftrightarrow y\in N_{Q_{k-1}}\) 直接得到。因 \(Q_1K_{\chi_a}\subset F_k\)，式 (1) 已排除 \(p\)。完整塔在中央导子上的当地读数无须预先知道。[原来的两种可能及判据 (12)](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md)

就原和 \(a+b\) 而言，在首层的全部侧组合中它处处为当地范数，并且
\[
  a+b\in N_{Q_1K_\eta}\quad\Longleftrightarrow\quad x=y .
                                                                         \tag{5}
\]
因为 \(a+b=n^p/p\)，而 \(n^p\) 已是每个首层的全局范数。其余两项 \(a+c=m_a^p,\ b+c=m_b^p\) 同样为全局范数。因此在两侧字符张成的射影直线上，只有 \([1:1]\) 使全部三个和在首层同时为全局范数。对任一更高层，精确条件为 (5) 再加 \(n\in N_{Q_{k-1}}\)。必要性也可由 \(a+b\in N_{Q_k}\) 和 \(p\in N_{Q_k}\) 推出。

这里确有一个在两个子域分别可实现、进入合成域即消失的范数。令 \(T=K_{\chi_a}K_{\chi_b}\)。在 \(S_a\) 有一颗 \((q-1)/p^2\not\equiv0\bmod p\) 的素，其惯性为 \(a\) 方向，其在 \(K_{\chi_b}\) 的 Frobenius 是 \(2(q-1)/p^2\bmod p\)，非零。故 \(T\) 在此有整个 \(C_p^2\) 作分解群，外平方判据给出 Hasse 范数原理。于是 \(p\in N_T\cap N_{Q_k}\)，而 \(p\notin N_{Q_kT}\)。事实上
\[
 (N_{Q_k}\cap N_T)/N_{Q_kT}\simeq C_p^2.
\]
两个子域均满足 Hasse 范数原理，它们的范数交恰是合成域的处处当地范数。局部外平方消去两个温和方向的楔积，其余两维由圆分方向和两个侧方向分别生成。在 (3) 的两个坐标中，\(p\) 就给出一对相反的非零值。[逐素分解群及外平方 (1)、(2)](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md) · [范数类向子域的函子性](https://arxiv.org/pdf/1307.5156)

由此还可数尽 \(Q_1T\) 的全部 \(p^2\) 次子域。三个原和同时为全局范数的子域恰有 \(p^2+1\) 个，其余 \(p\) 个都在 \(a+b\) 失败。事实上，有 \(p+1\) 个字符平面含 \(Q_1\) 的字符直线，(5) 恰选出其中一个。其余 \(p^2\) 个平面限制到温和群 \(\operatorname{Gal}(T/\mathbf Q)\) 都是满秩。取上面那颗 \(q\in S_a\)，其在 \(Q_1\) 分裂，分解群在温和群上却已满秩；故在每个这样的子域分解群都等于全群。这些域都满足 Hasse 范数原理。\(a+b\) 在 \(Q_1T\) 处处是当地范数，因 \(p\) 是当地范数而 \(n^p\) 是首层全局范数，所以各自通过。此计数说明，分别在许多个次数 \(p^2\) 的域中实现三个整数和，仍容许在合成域中出现非零障碍。

## 3. 反演 \(p\) 后的普通类群

令 \(G_k=\operatorname{Gal}(F_k/\mathbf Q)\)，\(N\) 是三个原字符导子支撑的素数总数。\(p\) 的各上素在余不变商中有同一个像，记为 \(P_k\)。在 \(h=3\) 时，
\[
 \operatorname{ord}(P_k)=p,\qquad
 \operatorname{Cl}(\mathcal O_{F_k}[1/p])_{G_k}\simeq C_p^{\,N}.
                                                                         \tag{6}
\]
确实，取 \(B=Q_1K_{\chi_a}\)。对它的一个不分歧中心 Heisenberg 提升 \(H/B\)，在 \(p\) 处 \(f(B/\mathbf Q)=1\)，所以 [中心范数判据 (7)](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md) 在 \(p\) 上只剩一项，即上素在 \(H/B\) 的 Frobenius。由 (3) 它非零。\(F_k/\mathbf Q\) 在 \(p\) 的剩余次数亦为一，故从 \(F_k\) 取理想范数时 \(p\) 的上素映到 \(B\) 的上素本身。这证明 \(P_k\ne0\)。原普通类群余不变商已求得为 \(C_p^{N+1}\)，反演 \(p\) 即除去 \(P_k\) 生成的子群，得 (6)。余不变函子右正合，允许先反演再取商。[普通类群余不变商 (9)–(11)](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md)

单个非零 \(\eta=x\chi_a+y\chi_b\) 给出更精细的比较。令 \(B_k=Q_kK_\eta\)，\(G=\operatorname{Gal}(B_k/\mathbf Q)\)，\(m\) 为 \(\eta\) 的导子素数目，则
\[
 \dim_{\mathbf F_p}\operatorname{Cl}(\mathcal O_{B_k}[1/p])_G
                        =m-\mathbf1_{x\ne y}.                         \tag{7}
\]
其普通余不变商为 \(C_p^m\)。其中 \(m-1\) 个字符来自各个有理导子素的 \(p\) 次圆分子域所构成的亏格域，所有这些素处 \(p\) 均为 \(p\) 次剩余，所以 \(p\) 的上素在这些方向为零。余下一维由 \(Q_1K_\eta\) 的不分歧中心提升给出，(3) 决定它是否非零。上述检测域在更高圆分层仍给出全部余不变商。特别地，(6) 的一维损失已由任意非对角侧组合见证。

在实际侧组合上，还可以直接取这座中心提升。对 \(\Theta_\eta=x\Theta_a+y\Theta_b\)，\(\sigma-1\) 给 \(-e\,\operatorname{res}_{Q_1}\eta/2\)，第二次作用为零。因此其循环域的有理正规闭包 \(H\) 在 \(Q_1\) 上的群为 \(C_p^2\)。在温和导子素 \(Q_1K_\eta\) 已吸收阶 \(p\) 惯性，在 \(p\) 处 \(H/Q_1\) 不分歧。又 \(p\) 的惯性群同构映到 \(\operatorname{Gal}(Q_1/\mathbf Q)\)，故有理群是 \(C_p^2\rtimes C_p\)，其中生成元作用为一个二阶幂零差分。因 \(p\) 为奇素数，该群指数为 \(p\)，交换子群恰是 \(\operatorname{Gal}(H/Q_1K_\eta)\)。在 \(\mathfrak p\) 的相对 Frobenius 由 \(\Theta_\eta(\mathfrak p)=-(x-y)T_a\) 直接检测。这给 (6)、(7) 中非零方向的第二种构造。[射线字符及其共轭公式 (1)](FERMAT_UNRAMIFIED_ORBIT_OVER_TAME_LIFTS.md)

## 4. 在真实余因子的素上检测同一个非零障碍

恢复 \(h\ge3\)。记
\[
        P=\Phi_{p^2}(W_a,W_b),\qquad V_c=P/(pR).
\]
由[对边余因子的整数公式 (1)、(4)](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)，\(V_c>1\)，它与 \(pR W_aW_b\) 互素。对 \(\eta=x\chi_a+y\chi_b\)，置 \(B=Q_1K_\eta\)。则
\[
 \begin{aligned}
   P\in N_B
      &\ \Longleftrightarrow\ w_\ell\eta(\ell)=0
                         \quad(\ell\mid V_c),\qquad w_\ell=v_\ell(V_c),\\
   RV_c\in N_B
      &\ \Longleftrightarrow\ w_\ell\eta(\ell)=0
                 \quad(\ell\mid V_c)\quad\text{且}\quad (x-y)T_a=0 .
 \end{aligned}                                                        \tag{8}
\]
这里每个 \(\eta(\ell)\) 都可由原两侧的有限域符号在整数 \(\ell\) 上计算。特别地 \(h=3,\ x\ne y\) 时，去掉 \(p\) 的正整数 \(RV_c\) 仍然没有全局原像。

为证第一式，取 \(F=\mathbf Q(\xi_2)\)，\(\xi_2=\zeta_{p^2}\)，令
\[
                t=N_{F/Q_1}(W_a-W_b\xi_2),\qquad N_{Q_1/\mathbf Q}t=P .
\]
在任一侧导子素 \(q\) 处，\(W_a,W_b\) 恰有一个为零模 \(q\)，它们互素。因 \(q\) 在 \(F\) 完全分裂且 \(N_{F/Q_1}\xi_2=1\)，\(t\) 在 \(Q_1\) 的 \(p\) 个位置的剩余完全相同，等于另一输入的 \(e\) 次幂。故 (3) 所用加权 Artin 和的这一轨道贡献为零，因 \(\sum_{i=0}^{p-1}i=0\bmod p\)。\(P\) 本身在 \(q\) 是 \(p\) 次剩余。对任一 \(\ell\ne p\) 整除 \(P\)，\(\ell\) 在 \(F\) 完全分裂，且只有一颗上素满足 \(\xi_2=W_a/W_b\bmod\ell\)。所以 \(t\) 的整条赋值支撑在 \(Q_1\) 也只占一处，赋值为 \(v_\ell(P)\)。它在 \(B/Q_1\) 的当地 Artin 值消失当且仅当 \(v_\ell(P)\eta(\ell)=0\)。在 \(\ell\mid R\)，因 \(c=0\bmod\ell\)，原侧比值的权一根约化为 \(p\) 次单位根，而 \(\ell\equiv1\bmod p^2\)，所以 \(\chi_a(\ell)=\chi_b(\ell)=0\)。\(B/Q_1\) 在 \(p\) 分裂。其余各位的单位均无贡献。

由此，第一式右侧恰是 \(P\) 在 \(B\) 处处为当地范数的条件。条件一旦成立，上述 \(t\) 已使全部加权和消失，范数判据给全局原像。数 \(p\) 在 \(B\) 始终为当地范数，故 \(RV_c=P/p\) 的当地条件相同；在通过时其加权和是 \(2(x-y)T_a/e\)。这就证明第二式。

取 \(h=3,\ x\ne y\)。若 (8) 的逐素条件失败，则 \(V_c\) 至少有两颗不同的素，重数均素于 \(p\)，且均在 \(K_\eta\) 不分裂。因为 \(\eta(P)=0\) 可直接在导子上由上述 \(p\) 次剩余计算，又 \(\eta(p)=\eta(R)=0\)，所以 \(\sum_{\ell\mid V_c}w_\ell\eta(\ell)=0\)。若两个侧字符在这些加权 Frobenius 向量上达到秩二，则非零向量至少有三个。

若 (8) 的逐素条件全部通过，则在 \(R V_c\) 中存在一颗重数素于 \(p\)、在 \(B\) 完全分裂却在上述 \(H\) 不完全分裂的素。确实，中心范数判据在 \(RV_c\) 上非零。其素支撑避开 \(H/\mathbf Q\) 的分歧处。未在 \(B\) 完全分裂的素剩余次数为 \(p\)，在 \(H/B\) 的 Frobenius 是有理 Frobenius 的 \(p\) 次方，因 \(H/\mathbf Q\) 指数为 \(p\) 已为一。在完全分裂的素也只有非 \(p\) 倍重数能贡献。特别地，若 \(V_c\) 是整数 \(p\) 次幂，所需非零中心读数必出现在 \(R\) 的一颗实际素上。指数 37 时，凡取自 \(V_c\) 的素都避开所有坐标及三个坐标差。

上述结论未给 \(a+b\) 在非对角组合中的元素原像，也尚未从 (8) 得到相反的 Frobenius 条件。这是用这些必要条件排除 \(h=3\) 还缺少的一步。
