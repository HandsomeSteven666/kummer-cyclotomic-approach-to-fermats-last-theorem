# 侧比值根域的不分歧类与二阶 Artin 比较

把全部 \(p\) 条扭曲根线放入同一合成域，可得二维群作用下的不分歧类秩下界。新的二阶字符还在原侧每一颗标记素的每个分支重现权一塔值。在 \(h=3\) 相加消去坐标 \(d\) 的惯性后，仅侧余因子 \(H_d\) 的素仍可能分歧。[全相位构造、共轭差和单余因子导子](FERMAT_UNRAMIFIED_GRID_AND_CYCLIC_TRANSFER_ON_ORIGINAL_SIDES.md)

[公共根域上的中心值](SECOND_CASE_SIDE_COMPOSITUM_AND_C_ARTIN.md)进一步确定了这两个半直积扩张的交域，以及它们在 \(c\) 非高根理想上的共同中心值。

沿用假想本原整数解 \(a^p+b^p+c^p=0\)、\(p\ge5\)、\(h=v_p(c)\ge3\)。两组侧余因子的上层圆分值可以在各自次数为 \(p\) 的比值根域中，用不分歧的普通 Artin 字符保重数地读取。若 \(D\) 和 \(c\) 都非有理 \(p\) 次幂，该域的模 \(p\) 类群有一个长度为 \(\min(h-1,p-1)\) 的循环 Galois 模块商。另一个以 \(\zeta_p\) 扭曲的比值根域给出显式二阶循环字符。在 \(3\le h<p\) 时，精确扣除局部项可以使它在 \(p\) 分裂，并把分歧限制在 \(D\) 的支撑。其上层值可在 \(K\) 上的一个阶 \(p^3\) 半直积扩张的中心中读取。

## 1. 记号与原余因子

记 \(K=\mathbb Q(\zeta)\)、\(\zeta=\zeta_p\)、\(\lambda=1-\zeta\)、\(e=p-1\)。取 \(D\in\{a,b\}\)，另一单位坐标记为 \(F\)。用 \(M_D^p=D+c,\ M_F^p=F+c\) 表示带符号的整数根。令
\[
 (D+\zeta c)=J_D^p,\qquad W_D=N_{K/\mathbb Q}J_D,\qquad -F=M_D W_D .
 \tag{1}
\]
这里 \(W_D^p=(D^p+c^p)/(D+c)>0\)，\((M_D,W_D)=1\)。对 \(\ell\mid W_D\) 取唯一的 \(\mathfrak q_\ell\mid\ell\) 满足 \(\zeta\equiv-D/c\)。其原重数为 \(w_\ell=v_\ell(F)\)，且 \(\ell\equiv1\bmod p^2\)。用 \(\Psi_{\mathfrak a}(x)\) 表示算术 Frobenius 约定的加法 \(p\) 次 Artin 值，坐标取 \(\zeta\)，在整理想上总是保留全部重数。上一稿的输入还包括 \(a,b\in\mathbb Q_p^{\times p^2}\)、\(m=M_a,v=M_b\in\mathbb Q_p^{\times p}\)，以及 \(\kappa_3(x)=(x^e-1)/(ep^2)\bmod p\) 在 \(1\bmod p^2\) 的 \(e\) 次幂条件下的定义。[整数输入与权重一互反](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

若 \(h=3\)，则 \(c\) 以及两个单位坐标都非有理 \(p\) 次幂。对单位坐标，若 \(F\) 为整数 \(p\) 次幂，由 (1) 的互素性可知 \(W_D\) 也是，上一稿式 (11) 遂给出 \(h\ge4\)。由于 \(D,c\) 两两互素，若二者都非有理 \(p\) 次幂，则 \([D],[c],[\zeta]\) 在 \(K^\times/K^{\times p}\) 独立。理由是在有理素因子处分别取赋值，扩张 \(K/\mathbb Q\) 的分歧指数都与 \(p\) 互素，再用 \(\zeta\) 在 \(K\) 没有 \(p\) 次根。以下需要这些类独立的地方会明确使用这一条件。

## 2. 从局部深度构造不分歧模

置 \(r=-D/c\)，在 \(L_D=K(X)\) 中取 \(X^p=r\)，以 \(\tau X=\zeta X\) 生成 \(\operatorname{Gal}(L_D/K)\)。从本节起假设 \(D,c\) 都非有理 \(p\) 次幂，故 \([L_D:K]=p\)。记 \(B_k=(\tau-1)^k\) 并置
\[
 \rho=1-X^{-1},\qquad U_k=\rho^{B_k}\quad(1\le k\le p-1),\qquad
 k_0=\max\{1,\lceil p-he/p\rceil\}.
 \tag{2}
\]
指数为群环的乘法作用。对任意 \(k\ge1\)，\(U_k\) 在所有 \(p\) 外素处赋值是 \(p\) 的倍数。为核对这一点，\(X\) 的极点只出现在 \(c\) 上，其处每个 \(\tau^i\rho\) 为单位。\(X\) 的零点只出现在 \(D\) 上，其处各相位极点等重而 \(B_k\) 的增广为零。其余可能的零点在 \(X\equiv\zeta^i\) 处，位于 \(D+c=M_D^p\) 的素因子上。各相位因子的零点互斥，且 \(X^p=-D/c\) 在这些素处为单位，故在 \(L_D/K\) 不分歧。由
\[
 \prod_{i=0}^{p-1}(1-\zeta^{-i}X^{-1})=1-X^{-p}=\frac{M_D^p}{D}
\]
知每颗这种零点的赋值为 \(p\) 倍整数。

在 \(p\) 上以绝对赋值 \(v_p(p)=1\) 计算。此处 \(v_p(X^{-1})=h/p>1/e\)，可在对数与指数互逆的范围内逐项相加。对 \(k\ge1\) 有
\[
 \log U_k
 =-\sum_{\substack{n\ge1\\p\nmid n}}
       \frac{(\zeta^{-n}-1)^k}{nX^n},
 \qquad v_p(\log U_k)=\frac hp+\frac ke .
 \tag{3}
\]
对 \(p\mid n\) 的项系数恰为零，其余项的赋值为 \(nh/p+k/e\)，首项唯一最低。若 \(k\ge k_0\)，右侧至少为 \(p/e\)。严格大于 \(p/e\) 时可以除以 \(p\) 后取指数，故该根式在 \(p\) 分裂。等号时 \(U_k\in1+\lambda^p O_{(L_D)_\mathfrak P}\)。多项式 \(((1+\lambda T)^p-U_k)/\lambda^p\) 的剩余多项式形为 \(T^p-T-\alpha\)，利用 \(p/\lambda^e\equiv-1\bmod\lambda\) 得出，故 \(U_k\) 的 \(p\) 次根在不分歧扩张内。于是每个 \([U_k]\) 对 \(k\ge k_0\) 都给出 \(L_D\) 的普通不分歧 Kummer 根式。

在 \(\mathbb F_p[\langle\tau\rangle]\) 中，\((\tau-1)^{p-1}=\sum_i\tau^i\)。因此
\[
 [U_{p-1}]=[M_D^p/D]=[c^{-1}]\ne0\quad\text{于 }L_D^\times/L_D^{\times p}.
 \tag{4}
\]
非零性来自 \([D],[c]\) 独立及限制到 \(L_D\) 的核为 \(\langle[r]\rangle\)。因 \((\tau-1)[U_k]=[U_{k+1}]\)，且 \((\tau-1)[U_{p-1}]=0\)，这些类线性无关。所生成的不分歧 Kummer 子模为长度 \(p-k_0=\min(h-1,p-1)\) 的单个幂零块。由 Kummer 与普通 Artin 的完美对偶，\(\mathrm{Cl}(L_D)/p\) 有其对偶为商。

为读出 \(\Delta\) 权重，在 \(L_D\) 中用固定 \(X\) 的提升 \(\sigma_j(\zeta)=\zeta^j\)。它把 \(\tau\) 共轭为 \(\tau^j\)。故 \([U_k]\) 的逐次商在 \(\Delta\) 的权重为 \(k\bmod e\)，类群对应权重为 \(1-k\bmod e\)。特别地，\(h=3\) 时两个实际比值根域各自在权重 \(1,2\) 有非零类群模 \(p\) 分量。这里权重 \(1\) 来自 (4)，权重 \(2\) 来自其上一层。后者在固定 \(X\) 的共轭 \(\sigma_{-1}\) 下不变，由次数二的范数及延拓可知 \(p\mid h(K^+(X))\)，其中 \(K^+=\mathbb Q(\zeta+\zeta^{-1})\)。若 \(h\ge p\)，非零类群模 \(p\) 分量还包括权重零，由 \(L_D/\mathbb Q(X)\) 的范数及延拓得 \(p\mid h(\mathbb Q(X))\)。[普通 Artin 与 Kummer 对偶](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 实际上层圆分值的普通 Artin 实现

令 \(Y_X=1-X\)、\(D_\tau=\sum_{i=0}^{p-1}i\tau^i\)、\(Q_X=Y_X^{-D_\tau}\)。它在 \(p\) 完全分裂且在其余素不分歧。确实 \(Y_X=(-X)\rho\)，而 \((-X)^{-D_\tau}\) 为 \(p\) 次幂，因为 \(\sum i\) 与 \(\sum i^2\) 均为 \(p\) 的倍数。又
\[
 -D_\tau\equiv(\tau-1)^{p-2}+(\tau-1)^{p-1}
          \quad\text{于 }\mathbb F_p[\langle\tau\rangle]
 \tag{5}
\]
逐项可核对，因为 \((\tau-1)^{p-2}\) 的第 \(i\) 项系数模 \(p\) 为 \(-(i+1)\)，而 \((\tau-1)^{p-1}\) 的各项系数均为 \(1\)。式 (3) 中 \(k=p-2\) 时严格超过 \(p/e\)，故所需的两项均在 \(p\) 分裂。

在 \(\mathfrak q_\ell\mid W_D\) 取 \(L_D\) 上方的一次素 \(X\equiv \xi\)，其中 \(\xi\) 是任取的剩余 \(p\) 次根 \(\xi^p=\zeta\)。这是允许的，因为 \(\ell\equiv1\bmod p^2\)。以原重数定义 \(\mathfrak J_D^\natural\)，其范数为 \(J_D\)。又在 \(K_2=K(\xi)\) 的相应分支取 \(\sigma\xi=\zeta\xi\)，令 \(Q=(1-\xi)^{-D_\sigma}\)，如上一稿式 (16)。逐个线性因子约化给
\[
 \Psi_{\mathfrak J_D^\natural}(Q_X)
       =\Psi_{\widetilde J_D}(Q)
       =\Psi_{\mathfrak J_D^\natural}(U_{p-2}).
 \tag{6}
\]
最后一式用 (4)–(5)，因为 \(c\equiv M_F^p\) 在该支撑为 \(p\) 次剩余。两边均与相位分支无关，因 \(\tau Q_X/Q_X=(M_D^p/c)/(1-X)^p\)，它在该支撑为 \(p\) 次剩余。这里完整 \(J_D\) 延拓的全部分支会重复 \(p\) 次，而 (6) 使用一个范数保重数的分支。

## 4. 扭曲比值域上的二阶循环字符

在同一 \(M=K_2L_D\) 中置 \(Z=X/\xi\)，\(L_D'=K(Z)\)，故
\[
     Z^p=r/\zeta,\qquad [L_D':K]=[M:L_D']=p .
\]
相对生成元 \(\upsilon\) 同时把 \(X,\xi\) 乘以 \(\zeta\)，固定 \(Z\)。用 \(Q_X\) 构造
\[
 C_0=\frac{Q_X}{1-Z},\qquad f=c^{-1}C_0^p,\qquad T^{p^2}=f,\qquad \eta=T^p/C_0 .
 \tag{7}
\]
所以 \(\eta^p=c^{-1}\)。因为 \(M=K(\xi,X)\) 且 \([c]\) 不在 \(\langle[\zeta],[r]\rangle\)，相对 Kummer 次数 \([M(T):M]\) 为 \(p^2\)。有
\[
  N_{M/L_D'}Y_X=\frac{M_D^p}{c},\qquad
  \frac{\upsilon C_0}{C_0}=\frac{M_D^p}{cY_X^p},\qquad
  \frac{\upsilon f}{f^{1+p}}=\left(\frac{M_D}{Y_X C_0}\right)^{p^2}.
 \tag{8}
\]
因此可提升 \(\upsilon\) 为 \(S\)，令 \(S(T)=T\eta M_D/Y_X\)。它固定 \(\eta\)，由第一条范数式得 \(S^p=1\)。生成元 \(V(T)=\xi T\) 固定 \(M\)，把 \(\eta\) 送至 \(\zeta\eta\)，直接比较 \(SV(T)=VS(T)\)。所以 \(M(T)/L_D'\) 的群为 \(C_p\times C_{p^2}\)。取 \(S\mapsto0,\ V\mapsto1\) 的循环字符，记作 \(\Phi_D\)。其模 \(p\) 为 \(c^{-1}\) 的 Kummer 字符。

**分歧。** 在 \(c\) 上，\(1-Z\) 与 \(Z\) 等阶，\(v(c)=-p v(Z)\)，故 \(v(c^{-1}(1-Z)^{-p})=0\)。同一处 \(v(Q_X)\) 被 \(p\) 整除，因为带权各相位有相同极点且 \(\sum i\equiv0\bmod p\)。在 \(D+c\) 的零点上，\(Q_X\) 的赋值均是 \(p\) 的倍数，由 \(N(1-X)=M_D^p/c\) 及相位互斥得出。除此之外 \(Q_X\) 在 \(p\) 外是单位。\(1-Z\) 的零点只在 \(W_D\) 上，赋值 \(p w_\ell\)，由
\[
  N_{L_D'/K}(1-Z)=\frac{D+\zeta c}{\zeta c}
\]
与唯一的根分支 \(Z\equiv1\) 得出。故 \(f\) 在所有 \(p\) 外素处的赋值皆为 \(p^2\) 倍整数。\(M/L_D'\) 来自圆分扩张，在 \(p\) 外不分歧，由此 \(\Phi_D\) 在 \(p\) 外不分歧。

## 5. 二阶字符在实际侧余因子上的读值

取 \(L_D'\) 中 \(Z\equiv1\) 的分支，保重数所得 \(\mathfrak J_D'\) 的范数为 \(J_D\)，且 \(\Phi_D(\mathfrak J_D')\in p\mathbb Z/p^2\)。这些素在 \(M/L_D'\) 分裂。对每颗支持素，把 (7) 的 \(T\) 乘以 \(F\) 得到单位的根式，具体局部修正为
\[
 A_\ell=\frac{1-Z}{F^p}
   \equiv-\frac{1}{p^2 c^p}\pmod{\mathfrak q_\ell'}.
 \tag{9}
\]
核对时从 \(\prod_{i=0}^{p-1}(D+\zeta^i c)=-F^p\) 出发。对 \(i\ne1\) 约化并取积得 \(c^{p-1}p\zeta^{p-1}\)。再用 \(1-Z=(1-Z^p)/(1+Z+\cdots+Z^{p-1})\)，在指定分支分母化为 \(p\)。因此根式在此为 \(c^{-1}(Q_X/A_\ell)^p\)，取 \(p^2\) 次剩余符号后读出 \(\eta Q_X/A_\ell\) 的 \(p\) 次符号。其中 \(\eta\equiv M_F^{-1}\) 可作局部根，单位根歧义无符号，因为 \(\ell\equiv1\bmod p^2\)。

记 \(\Phi_\lambda\) 为上一稿第 6 节用 \(Q\) 构造的二阶字符，\(\mathcal S_D\) 为 \(\lambda^{1/p}\) 的加权符号。逐素读值并求和给
\[
 \begin{split}
  \Phi_D(\mathfrak J_D')/p
   &=\Psi_{\mathfrak J_D^\natural}(Q_X)-\Psi_{J_D}(M_F)+2\Psi_{J_D}(p),\\
  \Phi_\lambda(J_D)/p
   &=\Psi_{\mathfrak J_D^\natural}(Q_X)+\mathcal S_D .
 \end{split}
 \tag{10}
\]
在上一稿的有理循环字符 \(\chi_D\) 上对主元 \(p\) 用全局互反。它在 \(p\) 分裂，在 \(\ell\mid W_D\) 的单位项恰是该稿式 (6)，故 \(\Psi_{J_D}(p)=0\)。同一式用于 \(M_F\) 给 \((2/e)\Psi_{J_D}(M_F)=2\kappa_3(M_F)\)，因为其素因子全部整除 \(D\)。于是 (10) 消去上层根式，并由上一稿式 (13) 得
\[
 \boxed{\frac{\Phi_\lambda(J_D)-\Phi_D(\mathfrak J_D')}{p}
       =\frac e2\,\kappa_3(M_D)\quad\bmod p .}
 \tag{11}
\]
两条 (11) 相减，恰得 \((c/p^3)/b\bmod p\)。这把 \(h=3\) 的比较转成同一个二阶圆分字符与两个小根域上的二阶循环字符的差。除法均在 \(p\mathbb Z/p^2\) 中进行。

## 6. 局部去掉圆分部分后的精确分歧

令 \(\Phi_\zeta\) 是 \(K(\zeta_{p^3})/K\) 的循环字符，取坐标使生成元在 \(\zeta_{p^3}\) 上的指数为 \(1+p\)，并与 \(\xi^p=\zeta\) 相容。定义
\[
 \Xi_D=\Phi_D-\Phi_\zeta\big|_{L_D'} .
\]
它在 \(p\) 外不分歧。模 \(p\) 对应 \(c^{-1}\zeta^{-1}\equiv D^{-1}\bmod (L_D'^\times)^p\)，因此模 \(p\) 也在 \(p\) 分裂。下面取 \(3\le h<p\)，这覆盖最低深度 \(h=3\)。

在 \(L_D'\) 的唯一 \(p\) 上素处，\(L_D'/K\) 全分歧，因为 \(v_\lambda(Z^p)=-he\) 与 \(p\) 互素。在上方的 \(M\) 上，\(\Xi_D\) 的局部根式是
\[
 f/\zeta=D^{-1}Q_X^{\,p}(1-Z^{-1})^{-p}.
 \tag{12}
\]
这里 \(D\) 在 \(\mathbb Q_p\) 是 \(p^2\) 次幂，且 \(Q_X\) 在 \(p\) 是 \(p\) 次幂。定义 \(u=1-Z^{-1}\)。由于 \(\Xi_D\) 局部取值于 \(p\mathbb Z/p^2\)，(12) 表明 \(\Xi_D/p\) 限制到当地的 \(M\) 上是 \(u^{-1}\) 的 Kummer 字符。可以精确求出限制到 \(M\) 时丢失的圆分项。

取 \(\delta\in\mathbb Q_p\) 满足 \(\delta^{p^2}=D\)，取 \(q^p=Q_X\) 且 \(q/(-X)^{-e/2}\) 的主单位深度大于 \(1/e\)。后者可用 (3)、(5) 对 \(\rho^{-D_\tau}\) 取对数、除以 \(p\) 并取指数。写 \(\eta_0=-X/\delta^p\)，则 \(\eta_0^p=c^{-1}\)。因 \(\upsilon(q)/q\) 与 \(\eta_0 M_D/Y_X\) 的 \(p\) 次方相同，且
\[
 \frac{\upsilon(q)}q \equiv \zeta^{-e/2},\qquad
 \frac{\eta_0 M_D}{Y_X}\equiv1
 \quad\text{于深度大于 }1/e \text{ 的主单位商},
\]
二者恰差 \(\zeta^{-e/2}\)。第二个同余使用 \(Y_X=(-X)\rho\) 和 \(M_D/\delta^p\in1+p^{h-1}\mathbb Z_p\)，后者由 \((M_D/\delta^p)^p=1+c/D\) 得出。

在当地可取 \(T=\omega\delta^{-1}qw\)，其中 \(\omega^p=\xi\)，\(w^p=u^{-1}\)，于是 \(T^p/C_0=\eta_0\)。设局部自同构 \(g\) 在 \(M\) 上为 \(\upsilon^j\)，令 \(t=\Phi_D(g)\)、\(k=\Phi_\zeta(g)\)，二者模 \(p\) 都是 \(j\)。在扩张 \(M(T)\) 中 \(g=S^jV^t\)，由第 4 节的提升公式，\(g(T)/T\) 为
\[
 \xi^{t(1+pj)}
 \frac{\eta_0^j M_D^j}{\prod_{i=0}^{j-1}(1-\zeta^i X)}.
\]
另一方面，\(g(\omega)/\omega=\xi^{k+p\binom{k}{2}}\)，\(g(w)/w=\zeta^{\chi_{u^{-1}}(g)}\)。迭代上述 \(q\) 的比值式，\(g(q)/q\) 等于同一个线性乘积商乘 \(\zeta^{-je/2+\binom j2}\)。比较两个值并用 \(t,k\equiv j\bmod p\)，得到精确的局部等式
\[
 \boxed{\Xi_D/p=\chi_{u^{-1}}-\tfrac12\chi_\zeta .}
 \tag{13}
\]

用 \(v_{L_D'}(p)=pe\) 的离散赋值，\(d=v_{L_D'}(Z^{-1})=he\) 与 \(p\) 互素且 \(d<p^2\)。对 \(y^p=1-Z^{-1}\)，二项展开强制 \(v_{L_D'}(y-1)=d/p\)，因而该 Kummer 扩张全分歧。用 \((y-1)^i\pi^j\) 作上方的均匀化元，其中 \(id+jp=1\)、\(\pi\) 为基域均匀化元。生成元 \(y\mapsto\zeta y\) 在 \((y-1)\) 上的相对误差赋值为 \(p^2-d\)，故唯一上跳跃为 \(p^2-d\)。另一方面，\(L_D'/K\) 的上跳跃为 \(p\)，可用 \(Z^i\lambda^j\) 依同法核对。\(K_2/K\) 的上跳跃为 \(p-1\)，用 \(\xi-1\) 核对。在合成域 \(M/K\) 的上分歧群中，\(p-1<t\le p\) 时仅保留扭曲根域的因子，而在 \(p-1\) 处还须满射到圆分因子，故此时上群为全群。由上编号的限制公式，\(\zeta\) 字符在 \(L_D'\) 上仍有跳跃 \(p-1\)，因为 \(L_D'/K\) 的 Herbrand 逆函数在 \(p\) 以前不改变编号。于是较小的圆分项不影响 (13) 的跳跃。
\[
 \boxed{\text{\(\Xi_D\) 在 \(p\) 的局部像为 \(p\mathbb Z/p^2\)，其唯一上跳跃为 }
           p^2-h(p-1).}
 \tag{14}
\]
特别地，最低深度的 (14) 是 \(p^2-3p+3\)。这说明从该构造直接扣掉圆分字符所得的二阶提升仍有显式野分歧。普通不分歧字符是 \(\Xi_D\bmod p\)。[Herbrand 上编号及限制公式](https://www.math.ucla.edu/~sharifi/algnum.pdf)

## 7. 在 \(p\) 分裂的半直积扩张

在 \(L_D'\) 上将 (13) 的根式作全局修正。
\[
 \Xi_D^\circ=\Xi_D-p\chi_{u^{-1}\zeta^{-1/2}} .
 \tag{15}
\]
这里 \(-1/2\) 按模 \(p\) 取指数。由 (13)，\(\Xi_D^\circ\) 在 \(p\) 分裂。\(u=1-Z^{-1}\) 在 \(p\) 外仅在 \(D\) 的素因子处有极点，零点位于原 \(W_D\) 的支撑，赋值 \(p w_\ell\)。所以 \(\Xi_D^\circ\) 在 \(L_D'\) 上只可能在 \(D\) 的素因子处分歧。\(\Xi_D^\circ\bmod p\) 仍是 \(D^{-1}\) 的不分歧字符。

在 \(M\) 上，(15) 的 \(p^2\) 次 Kummer 根式化为 \(D^{-1}Q_X^p\)。让 \(\tau\) 固定 \(\xi\) 并发送 \(X\) 到 \(\zeta X\)，也用 \(\tau\) 表示它在 \(L_D'\) 上的限制。以 \(\tau^*\) 表示与根式 \(\tau(x)\) 对应的共轭作用。对这个根式取 \(\tau\) 差值，在模 \(p^2\) 次幂中得 \(c^{-p}\)，因为 \(\tau Q_X/Q_X=M_D^p/(cY_X^p)\)。因此
\[
   (\tau^*\Xi_D^\circ-\Xi_D^\circ)/p
       =\chi_{c^{-1}}+d\,\chi_\zeta
\]
对某个 \(d\in\mathbb F_p\) 成立。两边在 \(p\) 分裂，而当地 \(\chi_{c^{-1}}=\chi_\zeta\ne0\)，所以 \(d=-1\)。得
\[
 \tau^*\Xi_D^\circ=(1+p)\Xi_D^\circ\quad\bmod p^2 .
 \tag{16}
\]
由于 \(D^{-1}\) 在 \(L_D'\) 的模 \(p\) 幂类非零，\(\Xi_D^\circ\) 定义次数 \(p^2\) 的扩张 \(H_D/L_D'\)，并因 (16) 在 \(K\) 上正规。由于 \(L_D'/K\) 在 \(p\) 全分歧而 \(H_D/L_D'\) 在 \(p\) 分裂，惯性群映到 \(\operatorname{Gal}(L_D'/K)\) 为同构。故 \(\operatorname{Gal}(H_D/K)\simeq C_{p^2}\rtimes C_p\)，作用由 (16) 给出。

在 \(\mathfrak J_D'\) 上，\(u\) 除以 \(F^p\) 的剩余是 \(1/(p^2c^p)\)，由 (9) 和 \(u=-(1-Z)/Z\) 得出。于是 \(\chi_{u^{-1}\zeta^{-1/2}}(\mathfrak J_D')=2\Psi_{J_D}(p)=0\)，因此修正 (15) 保持目标值。式 (11) 变成
\[
 \frac{(\Phi_\lambda-\Phi_\zeta)(J_D)-\Xi_D^\circ(\mathfrak J_D')}{p}
       =\frac e2\,\kappa_3(M_D).
 \tag{17}
\]
这里上一项按范数把 \(\Phi_\zeta|_{L_D'}\) 下推。也可从已经修正的根式逐素直接读出 (17)。在原指定素的 \(K_2\) 分支 \(\widetilde{\mathfrak q}_\ell\) 上，\(D^{1/p}\) 可取剩余 \(-\xi M_F\)，故 \(D^{-1}Q_X^p\) 给出的除 \(p\) 读值是 \(\Psi_{\widetilde{\mathfrak q}_\ell}\!\left(Q/(\xi M_F)\right)\)。\(\Phi_\lambda/p\) 读出 \(Q\cdot M_D/M_F\)，而 \(\Phi_\zeta/p\) 读出 \(\xi\)。所以 (17) 左侧在每颗素的值就是 \(M_D\) 的 \(p\) 次剩余符号。求和后用 \((2/e)\Psi_{J_D}(M_D)=\kappa_3(M_D)\)，即原有理字符对 \(M_D\mid D+c\) 的公式。

这些支撑素在 \(L_D'/K\) 分裂，模 \(p\) 的字符在所有分支都取零，因为 \(D\equiv-\zeta c\) 在原指定素为 \(p\) 次剩余。因此它们在 \(H_D/K\) 中的 Frobenius 位于由 \(p\) 次幂生成的中心子群，(16) 也说明所有 \(L_D'\) 分支读出同一个中心值。两条 (17) 的差仍精确读出 \((c/p^3)/b\)。

## 8. 证明范围

这个构造在 \(h=3\) 下迫使两组根域各出现一个非平凡的长度二不分歧模商，并把剩余比较写成 (17) 中两个中心 Frobenius 的带重数关系。由于所有 \(L_D'\) 分支读出同一阶 \(p\) 中心值，把整个原理想延拓再求和会乘以 \(p\)。仍需用完整整数方程取得保留单个指定分支的全局关系。任意奇素数的一般第一、第二情形仍未闭合。

外部输入为标准 Kummer 理论、局部及全局 Artin 互反、Hensel 引理、局部对数与指数、上编号的限制公式。所有指定素的重数、显式 Galois 提升及深度换算在正文推导。指数范围未借助有限素数扫描。[类域论基础](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

有限复算核对 124 项群环系数、232 项深度阈值、52,324 项局部指数换算及同数的半直积作用。另在六个模 \(p^2\) 完全分裂的剩余域中，用 \(w_\ell=1,2,3\) 的 72 个 Hensel 输入检查 (9)，复算 864 个选支的二阶 Frobenius 比较。有限输入用于验证权重、次幂和符号，普通类群商及半直积扩张由正文推导。
