# 第二情形 Barlow 差式的实不变类与中心不分歧扩张

实余因子的全部开根分支代表同一个类，其范数保留原偶类，而且可用 Galois 不变的理想代表。Barlow 三整数根还给出一个中心不分歧扩张。只要 \(|c/n|\) 不是 \(p\) 次整数幂，该扩张的相对群就是整个导群，含有 \(\operatorname{Gal}(K/\mathbb Q)\) 的每个字符各一次。

## 1. 输入与记号

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 是假想本原整数解，\(p\mid c\)，\(h=v_p(c)\ge2\)，\(s=a+b\)，\(v_p(s)=ph-1\)。取带符号的整数根 \(m^p=a+c,\ v^p=b+c,\ n^p=ps\)。三条和两两没有 \(p\) 外公因子。置 \(r=|c/n|\in\mathbb Z_{>0}\)，\(K=\mathbb Q(\zeta)\)，\(\zeta=\zeta_p\)，\(F=K^+\)，\(\lambda=1-\zeta\)，并取 \(\xi^p=\zeta\)。令 \(K_2=K(\xi)\) 和 \(F_2=K_2^+\)。[整数根及其本地深度](SECOND_CASE_BARLOW_BICYCLIC_REAL_TRANSFER.md#1-两个根式的共同域)

对 \(q\in\mathbb F_p^\times\)，写 \(z_q=\zeta^q,\ \xi_q=\xi^q,\ \lambda_q=1-z_q,\ \kappa_q=\lambda_q(1-z_q^{-1})\)，下标 \(q,-q\) 取相反的整数代表。复共轭用上划线表示。固定 \(q\) 时，下列各式略去 \(q\)。设
\[
 \beta=\frac{a+z b}{\lambda_q}=a+\frac{z s}{\lambda_q}=-b+\frac{s}{\lambda_q},
 \qquad (\beta)=I_q^p,\qquad J_qO_K=I_qI_{-q},\qquad J_q^p=(\beta\bar\beta)\text{ 于 }F .
\]
每个 \(\ell\mid r\) 在 \(K\) 完全分裂。在 \(I_q\) 中恰选取其中满足 \(-a/b\equiv z_q\) 的一颗，重数为 \(w=v_\ell(c)\)。事实上，若 \(\ell\mid c\) 且 \(\ell\nmid ps\)，则 \(-a/b\) 模 \(\ell\) 的阶为 \(p\)，恰有一个这样的标签。若 \(\ell\ne p\) 且 \(\ell\mid c,s\)，则 \((a^p+b^p)/(a+b)\) 模 \(\ell\) 等于 \(p a^{p-1}\ne0\)，故 \(v_\ell(c^p)=v_\ell(s)\)，从 \(n^p=ps\) 得 \(v_\ell(n)=v_\ell(c)\)。在 \(p\) 处也有 \(v_p(n)=h\)。若 \(\ell\mid n\) 则 \(\ell\mid c\)，这些赋值同时证明 \(n\mid c\)。因此 \(N_{K/\mathbb Q}I_q=r\)，并且任一 \(\ell\mid r\) 都在每个 \(I_q\) 上有同一重数 \(w=v_\ell(r)\)。

置 \(B_\pm=\beta\pm c\)，\((B_\pm)=I_q C_\pm\)，\(H_+=B_+\bar B_-\)，\(H_-=B_-\bar B_+\)，\(\mathfrak D_+=C_+\bar C_-\)，\(\mathfrak D_-=\overline{\mathfrak D_+}\)。已有的实余因子及精确差式为
\[
 \begin{gathered}
 Q_*=(mv)^p-s^2/\kappa_q,\qquad (Q_*)=J_q R_* \text{ 于 }F,\qquad
 (H_\pm)=I_q I_{-q}\mathfrak D_\pm,\\
 U=H_+/H_-,\qquad u=-z^{-1}U,\qquad u\bar u=1,\qquad
 (u)=\mathfrak D_+/\mathfrak D_-,\qquad (1-u)=R_*O_K/\mathfrak D_- .
 \tag{1}
 \end{gathered}
\]
\(\mathfrak D_+,\mathfrak D_-, R_*O_K\) 两两互素且均避开 \(2pc\)。\(B_\pm\) 及其共轭在 \(p\) 处都是 \(p\) 次幂。例如 \(B_+=m^p+z s/\lambda_q,\ B_-=-v^p+s/\lambda_q\)，相对误差的 \(\lambda\) 深度大于 \(p\)。\(B_\pm\) 各自与共轭的理想互素，这还使用 \(I_q\) 与 \(I_{-q}\) 互素。[共同提升的式 (2)–(5)](SECOND_CASE_BARLOW_BICYCLIC_REAL_TRANSFER.md)

## 2. 开根后的实不变类

令 \(y^p=u\)，\(L=K(y)\)。由于 \(U\) 在 \(p\) 处为 \(p\) 次幂，\(L/K\) 是循环 \(p\) 次扩张，其在 \(p\) 的完备化是 \(K_2\) 的完备化。复共轭作用为 \(\bar y=y^{-1}\)，因为 \(y\) 的每个复嵌入都在单位圆上。它和 \(L/K\) 的生成元 \(\sigma(y)=\zeta y\) 交换。故 \(E=L^{\langle\mathrm{conj}\rangle}\) 全实，\(E/F\) 循环 \(p\) 次，且 \(L=KE\)。

在 \(\mathfrak D_\pm\) 上用 \(y\) 的正负赋值构造整理想 \(\mathfrak d_\pm\) 于 \(L\)，使 \(\mathfrak d_\pm^p=\mathfrak D_\pm O_L\)。在 \(R_*O_K\) 的每颗素理想上，\(u\equiv1\)，所以 \(L/K\) 完全分裂。取 \(y\) 剩余值为 \(\zeta^{-i}\) 的分支，\(i\in\mathbb F_p\)。按 \(R_*\) 的原重数相乘得到 \(\widetilde R_i\)。对每个 \(i\)，
\[
 (1-\zeta^i y)=\widetilde R_i\mathfrak d_-^{-1}.
 \tag{2}
\]
在 \(R_*\) 处用 \(\prod_i(1-\zeta^i y)=1-u\) 保留重数，在 \(\mathfrak D_-\) 处直接取极点重数。其余有限处 \(1-\zeta^i y\) 都是单位，这也包括 \(p\) 上的 \(y\equiv-1\)。

共轭将 \(1-\zeta^i y\) 乘以 \(-\zeta^{-i}y^{-1}\)，因而保持 \(\widetilde R_i\)。\(L/E\) 在 \(p\) 外不分歧（由 \(K/F\) 基变换），故 \(\widetilde R_i=\mathfrak r_iO_L\) 对某个 \(E\) 中的理想 \(\mathfrak r_i\) 成立。\(R_*\) 的素因子在 \(E/F\) 完全分裂，因为它们在 \(L/K\) 完全分裂且 \([K:F]=2\)。于是
\[
 N_{E/F}\mathfrak r_i=R_*,\qquad \prod_i\mathfrak r_i=R_* O_E .
\]
式 (2) 相除后，\(\zeta^{(j-i)/2}(1-\zeta^i y)/(1-\zeta^j y)\) 是 \(\mathfrak r_i/\mathfrak r_j\) 的实生成元，指数在 \(\mathbb F_p\) 中取值。所有分支代表同一个 \(\operatorname{Gal}(E/F)\) 不变的类 \([\mathfrak r]\)。在普通类群中有
\[
 N_{E/F}[\mathfrak r]=-[J_q],\qquad
 p[\mathfrak r]=-\operatorname{ext}_{E/F}[J_q],\qquad p^2[\mathfrak r]=0 .
 \tag{3}
\]
该类还有不变理想代表。取共轭不变的 \(\mathfrak d_+\mathfrak d_-=\mathfrak d_E O_L\)，其在 \(\operatorname{Gal}(E/F)\) 下也不变。式 (2) 乘以其共轭得到
\[
 \big(2-\zeta^i y-(\zeta^i y)^{-1}\big)=\mathfrak r_i^2/\mathfrak d_E
 \quad\text{于 }E.
\]
因此 \(\mathfrak d_E^k\) 代表 \([\mathfrak r]\)，其中 \(2k\equiv1\bmod p^2\)。若 \([J_q]\ne0\)，式 (3) 说明 \([\mathfrak r]\) 的阶为 \(p\) 或 \(p^2\)。在 \(E\) 中 \([J_q]\) 主化时为 \(p\)，否则为 \(p^2\)。

还可检验一条属扩张。若 \(U\notin K^{\times p}\)，以 \(H\) 表示 \(K(\sqrt[p]{U})\) 的全实循环 \(p\) 次子域（相对于 \(F\)）。它在 \(p\) 处分裂，且 \(F_2H/F\) 的群为 \(C_p^2\)。\(E/F\) 对应两个开根方向均非零的那条线 \([-z^{-1}U]\)。在 \(p\) 处只有 \(F_2\) 方向分歧，其他有限素的惯性只在 \(H\) 方向。故 \(F_2H/E\) 不分歧且在 \(p\) 处分裂。其 Artin 元可通过限制到 \(F_2\) 读出，由 (3) 的理想范数等于 \(R_*\) 在 \(F_2/F\) 的 Artin 元。\(J_q\) 的素因子均满足 \(\ell\equiv1\bmod p^2\)，而 \(Q_*=(mv)^p(1-s^2/(\kappa_q(mv)^p))\) 在 \(p\) 处为 \(p\) 次幂。由主理想互反及 \(R_*=(Q_*)J_q^{-1}\)，这个 Artin 元为零。[Artin 映射与范数相容](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 精确差式的共同范数

取 \(g_q=(p\lambda_q)^{-1}\)，\(\rho_q^p=g_q\)，\(M_q=K_2(\rho_q)\)，\(t_q=n\rho_q\)。\(M_q/K\) 是 \(C_p^2\) 扩张，在 \(p\) 外不分歧，\(\tau_q\) 表示固定 \(K_2\) 且发送 \(\rho_q\) 到 \(\zeta\rho_q\) 的生成元。对每对 \(q,-q\) 取 \(\xi_{-q}=\xi_q^{-1}\)，\(\rho_{-q}=-\xi_q\rho_q\)，可取相位使 \(\rho_{-q}=\bar\rho_q\)。以下 \(N_q=N_{M_q/K_2}\)。[共同双根域](SECOND_CASE_BARLOW_BICYCLIC_REAL_TRANSFER.md#1-两个根式的共同域)

定义
\[
 P_q=(t_q-m)(t_q-v),\quad
 P_{-q}=(\xi_q t_q+m)(\xi_q t_q+v),\quad
 f_q=-\xi_q^{-1}P_{-q}/P_q .
\]
因为 \(t_q^p=s/\lambda_q\)，四个线性因子的范数依次为 \(-\bar B_+, B_-, B_+, -\bar B_-\)。故 \(N_qP_q=-H_-\)，\(N_qP_{-q}=-H_+\)。交叉项消去给出
\[
 1-f_q=\frac{(1+\xi_q)(\xi_q t_q^2+mv)}{\xi_q P_q},\qquad
 N_q f_q=u,\qquad
 N_q(1-f_q)=\frac{(1+\xi_q)^p}{1+z_q}(1-u).
 \tag{4}
\]
平方相位遍历全部根，故 \(N_q(\xi_q t_q^2+mv)=Q_*\)。式 (4) 的额外因子是 \(K_2\) 的单位，在 \(K_2/K\) 的范数为一。

在 \(I_q\) 的每个素理想上，\((-m/v)^p\equiv z_q\)，\((v/n)^p\equiv g_q\)。第一个根有阶 \(p^2\)，所以 \(\ell\equiv1\bmod p^2\)，且该素理想在 \(M_q/K\) 完全分裂。以 \(\xi_q=-m/v,\ t_q=v\) 的剩余值为分支原点。将其他分支的 \(\xi_q,t_q\) 相位分别标成 \(i,j\in\mathbb F_p\)。\(P_q,P_{-q},\xi_q t_q^2+mv\) 的正赋值位置恰为
\[
              j=0,\qquad i+j=0,\qquad i+2j=0.
 \tag{5}
\]
各线上的赋值都是 \(w=v_\ell(r)\)。前两项在对应线上各只由一个线性因子贡献，且范数的赋值为 \(w\)。最后一项的范数 \(Q_*\) 也有同样赋值。对 \(I_{-q}\) 将 \(m,v\) 交换即可。

## 4. 不分歧中心的秩及其 Galois 作用

在 \(M_q\) 置
\[
 D_q=\sum_{i=0}^{p-1}i\,\tau_q^i,\qquad V_q=P_q^{D_q}\quad(q\in\mathbb F_p^\times).
\]
由于 \(M_q=M_{-q}\) 且 \(\tau_q=\tau_{-q}\)，同一对的另一根式是 \(V_{-q}=P_{-q}^{D_q}\)。取 \(M\) 为全部 \(M_q\) 的合成域，\(N\) 为 \(M\) 加上全部 \(B_{\pm,q}\) 的 \(p\) 次根（全体 \(q\) 已含共轭），令 \(W=N(\sqrt[p]{V_q}:\ q\in\mathbb F_p^\times)\)。

**相对不分歧性。** 在任意 \(p\) 上方的完备化中，将 \(\lambda\) 的赋值仍归一为一。\(v_\lambda(t_q)=h(p-1)-1>p\)，所以 \(\tau_q^i P_q/(mv)\) 是深度大于 \(p\) 的主单位。在该深度，对数除以 \(p\) 后仍可取指数，故这些主单位都是 \(p\) 次幂。又 \(p\mid\sum_i i\)，所以 \(V_q\) 在 \(p\) 的每个上方完备化中是 \(p\) 次幂。

在 \(p\) 外，若 \(P_q\) 的某个线性因子有正赋值，由三条整数和的互素性，该因子两项均为单位。此根式所在的循环次数 \(p\) 扩张在下方素处完全分裂，因为线性因子给一个简单剩余根且底域含 \(\mu_p\)。在唯一消失的分支，该线性因子的赋值等于其对应的 \(B\) 因子的赋值。若 \(V_q\) 的赋值不被 \(p\) 整除，则至少有一个对应 \(B\) 的赋值不被 \(p\) 整除。\(M/K\) 在这些素处不分歧；加入该 \(B\) 的 \(p\) 次根，分歧指数含 \(p\)。所以 \(V_q\) 在 \(N\) 每个 \(p\) 外素处的赋值都被 \(p\) 整除。剩余特征不同于 \(p\) 时，剥去一个均匀化元的 \(p\) 次幂后，单位开根至多不分歧。综上 \(W/N\) 处处不分歧且 \(p\) 上方完全分裂。

**中心与交换子。** \(N/K\) 是初等阿贝尔 \(p\) 扩张。令 \(h_q^p=N_qP_q\)，取 \(h_q\in N\)。对 \(\gamma\) 在 \(N/K\) 的作用定义
\[
 \gamma(\rho_q)=\zeta^{d_q(\gamma)}\rho_q,\qquad
 \gamma(h_q)=\zeta^{\chi_q(\gamma)}h_q .
\]
取 \(d\in\{0,\ldots,p-1\}\) 表示 \(d_q(\gamma)\)，置 \(Z_d=\prod_{i=0}^{d-1}\tau_q^i P_q\)。由 \((\tau_q-1)D_q=p-\sum_i\tau_q^i\) 得
\[
    \frac{\gamma(V_q)}{V_q}=\left(\frac{Z_d}{h_q^d}\right)^p .
    \tag{6}
\]
于是 \(W/K\) 正规，且 \(\operatorname{Gal}(W/N)\) 在 \(G=\operatorname{Gal}(W/K)\) 中为中心子群。确实，对 \(p\) 次根 \(x_q^p=V_q\)，\(\gamma(x_q)/x_q\) 与 \(Z_d/h_q^d\) 只差一个 \(\mu_p\) 因子，因而在 \(N\) 中。

将 \(d_q,\chi_q\) 拉回到 \(G\)。用 \([g,g']=gg'g^{-1}g'^{-1}\)，从 (6) 直接有
\[
 \frac{[g,g'](x_q)}{x_q}
 =\zeta^{\,d_q(g)\chi_q(g')-d_q(g')\chi_q(g)} .
 \tag{7}
\]
比较 \(gg'(x_q)\) 与 \(g'g(x_q)\) 时，分子中的 \(Z_d\tau_q^d Z_{d'}\) 和 \(Z_{d'}\tau_q^{d'}Z_d\) 同为 \(\prod_{i=0}^{d+d'-1}\tau_q^i P_q\)，只余分母的作用。还可由 (6) 看出 \(G\) 的元素阶都整除 \(p\)。若 \(d\ne0\)，迭代 \(p\) 次时 \(Z_d\) 遍历所有相位，分子等于 \((N_qP_q)^d\)；分母为同值，单位根累积指数是 \(d\,\chi_q(g)p(p-1)/2\)。若 \(d=0\) 则迭代的因子只有 \(\mu_p\)。

若 \(r\notin \mathbb Z^p\)，固定一个 \(\ell\mid r\) 使 \(w=v_\ell(r)\not\equiv0\bmod p\)。在 \(K\) 的一个 \(I_q\) 素处，\(N_qP_q\) 和 \(N_{-q}P_{-q}\) 的赋值均为 \(w\)，其余标签的这类范数为单位。取该素处的驯惯性元 \(\delta\in G\)，以均匀化元的 \(p\) 次根上的作用归一。于是 \(d_b(\delta)=0\) 对全部 \(b\) 成立，\(\chi_q(\delta)=\chi_{-q}(\delta)=w\)，其余 \(\chi_b(\delta)=0\)。这使用局部单位开根不分歧。若 \(g(\xi)=\zeta^j\xi\)，则 \(d_{-q}(g)=d_q(g)+jq\)。由 \(M_q/K\) 的双根独立性，\((d_q(g),j)\) 可独立指定。(7) 的交换子因此在每对 \(q,-q\) 的两个坐标上满秩，且其他坐标为零。不同 \(q,-q\) 对可用同一 \(\ell\) 上的不同素理想分别实现。因为 \(\operatorname{Gal}(W/N)\) 由对全部 \(x_q\) 的作用嵌入 \(\mathbb F_p^{p-1}\)，这证明
\[
          [G,G]=\operatorname{Gal}(W/N)\simeq C_p^{p-1}.
 \tag{8}
\]
特别地，\(N\) 是 \(W/K\) 的最大阿贝尔子扩张。由不分歧性，(8) 给出 \(N\) 普通类群的一个初等商。

**圆分 Galois 作用。** \(M,N\) 在 \(\mathbb Q\) 上正规。对将 \(\zeta\) 发送到 \(\zeta^b\) 的自同构 \(\pi\)，\(\pi(\rho_q)\) 是 \(\rho_{bq}\) 的某个相位，令其相位为 \(s_0\)。则 \(\pi(\tau_q^i P_q)=\tau_{bq}^{bi+s_0}P_{bq}\)，故在 \(N^\times/N^{\times p}\)
\[
                \pi[V_q]=b^{-1}[V_{bq}].
\]
这里相位平移项是 \(N_{bq}P_{bq}\) 的幂，已在 \(N\) 开根。于是 \(W/\mathbb Q\) 正规。若 (8) 成立，记 \(e_q\) 为中心的 \(\mu_p\) 配对对偶基，取 \(\langle e_q,V_j\rangle=\zeta^{\delta_{q,j}}\)。配对相容给 \(\pi e_q=b^2e_{bq}\)，所以基 \(q^2e_q\) 被直接置换。中心是 \(\operatorname{Gal}(K/\mathbb Q)\) 的正则表示，每个字符恰出现一次，包括正、负各 \((p-1)/2\) 个。这个作用与自同构的提升无关，因为 \(G\) 作用在其中心子群上平凡。

**余因子的驯分歧判据。** 更一般地，只要某个 \(N_qP_q\) 在一个 \(p\) 外素处的赋值不是 \(p\) 的倍数，(8) 就成立。事实上，每颗 \(K\) 素在 \(p\) 外至多使一个 \(B_{+,q}\) 和一个 \(B_{-,q}\) 消失。对同一符号，方程分别为 \(z_q=(a+c)/(c-b)\) 和 \(z_q=(c-a)/(b+c)\)，分母非零由三条整数和的互素性与 \(B_\pm\) 的公式推出。因此该处 \(\chi_q(\delta)\) 至多在两个下标非零。

任意两个不同的 \(g_q,g_b\) 的 Kummer 类独立。将 \(g_j\) 归一为主单位后的模 \(\lambda^3\) 形式对数系数为 \(j/2,\ (6j-j^2)/24\)。两行行列式为 \(qb(q-b)/48\) 模 \(p\)，非零。局部 \(p\) 次幂若约化为 \(1\)，深度至少为 \(p\)，故两系数给出独立性。由此可在 (7) 中令 \(d_q(g)\) 非零，并在仅有的另一个惯性下标令 \(d_b(g)=0\)。得到一个单独的坐标，圆分 Galois 作用再给出全部坐标。[主单位系数的推导](SECOND_CASE_BARLOW_BICYCLIC_REAL_TRANSFER.md#1-两个根式的共同域)

若 \(r\in\mathbb Z^p\)，由第 1 节的唯一标签和重数可知 \(I_q,J_q\) 自身就是理想的 \(p\) 次幂。这时 \([I_q]\in A_K[p]\cap pA_K\)，\([J_q]\in A_F[p]\cap pA_F\)，其中 \(A\) 表示 \(p\) 主类群。这个分支仍须控制高阶类群中的 \(p\) 阶挠元。

**理想延拓的边界。** 第 2 节的 \(L\) 包含于 \(N\)，因为 \(\sqrt[p]{-z^{-1}U}\) 可用 \(B\) 的根和 \(\xi_q\) 表示。若 \(K\subseteq K'\subsetneq N\)，任何 \(K'\) 理想延拓到 \(N\) 后在 \(W/N\) 的 Artin 元都平凡。对底层素，若 \(e(N/K')>1\)，延拓重数被 \(p\) 整除。若 \(f(N/K')>1\)，因 \(\operatorname{Gal}(W/K')\) 的元素阶都整除 \(p\)，上方 \(f(W/K')\le p\)，所以 \(f(W/N)=1\)。若 \(e=f=1\)，则完全分裂，全部上方素的 Artin 元相同（由中心性），而其个数 \([N:K']\) 被 \(p\) 整除。取 \(K'=L\)，因 \([N:K]\ge p^2>[L:K]\)，结论适用于 \(\mathfrak r_i O_N\)。要用 \(W/N\) 对原支撑作比较，需要另求保重数的指定提升。

## 5. 两类指定素的剩余符号

固定 \(q\)。为保留指定分支的剩余次数，考虑较小的域
\[
 S_q=M_q\big(\sqrt[p]{B_+/\bar B_+},\,\sqrt[p]{B_-/\bar B_-}\big).
\]
因同号 \(B\) 和 \(\bar B\) 的理想互素，任何一个 \(B\) 的非 \(p\) 倍赋值都在相应比值上保留，故第 4 节的不分歧性亦适用于 \(S_q(\sqrt[p]{V_q},\sqrt[p]{V_{-q}})/S_q\)。在以下剩余公式中，用 \(\equiv_p\) 表示两边的比值是剩余域中的 \(p\) 次幂。对于单位根式 \(v_0\)，算术 Frobenius 在其 \(p\) 次根上的值是 \(v_0^{(\#k-1)/p}\)，其中 \(k\) 是所取底域素的剩余域。

在 \(I_q\) 的指定分支原点，\(t_q=v,\ m=-\xi_q v\) 在剩余域成立。对 \(i\ne0\)，
\[
 \frac{\tau_q^iP_q}{v^2}=(\zeta^i+\xi_q)(\zeta^i-1),\qquad
 \frac{\tau_q^iP_{-q}}{v^2}=\xi_q(\zeta^i-1)(1+\xi_q\zeta^i).
\]
零相位的权数为零，两个 \(V\) 在该分支均为单位。配对 \(i,-i\)，用 \(p\mid\sum_i i\) 并重排 \(1+\xi_q\zeta^{-i}\) 的因子，得到
\[
 V_q V_{-q}\equiv_p1,\qquad
 V_{-q}/V_q\equiv_p\prod_{i=1}^{p-1}
 \big((1+\xi_q\zeta^i)(1+\xi_q^{-1}\zeta^{-i})\big)^i .
 \tag{9}
\]
两个比值根式 \(B_\pm/\bar B_\pm\) 在该处的商为 \(U\)，其剩余值为 \(-1\)，因而这两个根式本地同类。若 \(p\nmid w\)，\(S_q/M_q\) 的相应本地扩张恰为全分歧 \(p\) 次，剩余次数为一。式 (9) 因此直接给这个 \(S_q\) 素的 Frobenius，且可乘原重数 \(w\)。若 \(p\mid w\)，相应的模 \(p\) 加权值自动为零。全合成域 \(N\) 的剩余次数则须另行计算。

在 \(R_*\) 的一个素上，先选 \(K_2\) 的上方素，再取满足 \(\xi_q t_q^2=-mv\) 的剩余分支。因为 \(({-mv}/{n^2})^p=z_q g_q^2\) 此时成立，且 \(z_q=\xi_q^p\)，\(g_q\) 在该剩余域中是 \(p\) 次幂。恰有一个 \(t_q\) 相位满足所需平方关系。全部 \(P\) 因子都是单位。置 \(x=m/t_q\)，\(D_i'=(\zeta^i-x)(\zeta^i+\xi_q/x)\)。式 (4) 在这个分支给出
\[
 \tau_q^i f_q=\zeta^{2i}D_{-i}'/D_i',\qquad
 V_{-q}V_q\equiv_p1,\qquad V_{-q}/V_q\equiv_p V_q^{-2}
 \equiv_p \Big(\prod_i (D_i')^i\Big)^{-2}.
 \tag{10}
\]
第一式是剩余域中的等式，由 \(v/t_q=-\xi_q/x\) 代入可得。两个 \(B_\pm/\bar B_\pm\) 的商在该处为 \(-z_q\)，在 \(M_q\) 的剩余域是 \(p\) 次幂。因此 \(S_q/M_q\) 在该处的剩余次数为一或 \(p\)。前者保留 (10) 的符号，后者使 (10) 的单位符号变平凡。

以下两组 \(p=5,q=1,t_q=1\) 的剩余数据各自满足费马式及三条 Barlow 整数幂的约化。表中记录 \((V_{-q}/V_q)^{(\ell-1)/5}\) 于 \(\mathbb F_\ell\)。

| \(\ell\) | \(\xi_q,\zeta\) | \(a,b,c\) | \(m,v,n\) | \(V_q,V_{-q}\) | 符号 |
|---:|---|---|---|---|---:|
| 1151 | \(968,224\) | \(927,1,0\) | \(183,1,112\) | \(921,176\) | 224 |
| 65101 | \(1999,30930\) | \(26075,8097,359\) | \(17149,21251,255\) | \(7185,25207\) | 31940 |

第一行取 \(c=1151,b=1\)，由 Hensel 提升 \(a,m,v,n,\xi\)，得 \(w=1\) 的 (9) 分支。第二行固定 \(b=8097,c=359\) 并提升 \(a,\xi\)，模 \(65101^2\) 的根为 \(a=4222346733,\ \xi=3889331042\)，所得 \(Q_*/65101\equiv10427\bmod65101\)。两比值的剩余值为 \(60372,37278\)，都是五次幂，故这给出 \(R_*\) 的重数一分支及其在 \(S_q\) 中的非平凡符号。两组都只构造各自的 \(\ell\) 进解。它们排除了用 (9) 或 (10) 的单一分支条件强制比值符号逐素消失。

## 6. 核验与未闭合处

有限复核使用 \(p=5,7,11,13,17,19,23\)。在模 \(\ell^6\) 的剩余环内以 Hensel 构造三种重数的局部解，核对 41,661 项直线赋值和 126 项指定分支剩余式。另在有限域中核对 11,664 项范数、5,832 项群环平移和 19,858 项实余因子相位恒等式。上述定理使用正文的一般推导。

使用的外部基础为整环理想与范数、Kummer 理论、Hensel 提升、局部对数及类域论的 Artin 互反。第 4 节的交换子由 (6) 直接推得。Davis 和 Pries 的论文第 4.4 节可参照类似的群环开根与 Heisenberg 构造。[类域论](https://www.jmilne.org/math/CourseNotes/CFT.pdf) [Davis–Pries](https://arxiv.org/html/1806.08352v3)

式 (3) 保留原偶类，并消去了指定的属扩张 Artin 值。式 (8) 给出新域中的非平凡初等商，其 Artin 映射消去来自 \(L\) 的全部延拓理想。用 (9)–(10) 的指定提升仍缺对真实带重数和的约束。整数余因子为 \(p\) 次幂时，还须处理 \(A[p]\cap pA\)。严格下降、一般第一情形和第二情形的全称排除均未闭合。
