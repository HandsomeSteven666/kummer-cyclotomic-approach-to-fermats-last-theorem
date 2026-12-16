# 第二情形三条 Barlow 整数幂的共同提升与实类转移

原非高根理想可以同时转移到三个两两互素的余因子。三个线性生成元位于同一个次数 \(p^2\) 的域中，且有一个共同的保重数提升。该域包含一个相对于实底域次数为 \(p\) 的实子域，可通过二次生成元的范数直接转移原根理想的偶类。奇、偶射线比较都可用实际整数和计算。

## 1. 两个根式的共同域

设 \(p\ge5\)，\(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，\(\lambda=1-\zeta_p\)，\(e=p-1\)，\(v_\lambda(\lambda)=1\)。令 \(a^p+b^p+c^p=0\) 为假想本原整数第二情形解，\(p\mid c\)，\(h=v_p(c)\)，\(s=a+b\)。已有整数分解给出
\[
 h\ge2,\qquad S=v_p(s)=ph-1,\qquad
       m^p=a+c,\quad v^p=b+c,\quad n^p=p s .
\]
其中 \(m,v,n\) 为带符号的整数。三条线性和任意两项均无 \(p\) 外公因子。若例如 \(a+c=a+b=0\bmod\ell\)，代入费马式会使 \(a,b,c\) 同时为零模 \(\ell\)，与本原性矛盾。[整数线性幂](FURTWANGLER_COFACTOR_CONGRUENCES.md) [第二情形的 \(p\) 深度](LOCAL_POWER_FILTRATION.md#8-整数第二情形还强迫-p²z)

固定 \(1\le q\le p-1\)，以下写 \(z=\zeta_p^q\)、\(\lambda_q=1-z\)、\(\kappa_q=(1-z)(1-z^{-1})\)。置
\[
 g=\frac1{p\lambda_q},\qquad \xi^p=z,\qquad \rho^p=g,\qquad
 M=K(\xi,\rho).
\]
\(M/K\) 的群为 \(C_p^2\)，在 \(p\) 处全分歧，其他有限处不分歧。它在 \(p\) 处的两个上编号跳跃为 \(p-2,p-1\)。唯一跳跃 \(p-2\) 的次数 \(p\) 子扩张是 \(K(\xi\rho^2)\)。

证明。将 \(g\) 乘以局部 \(p\) 次幂 \(\lambda^p\)，再除以模 \(\lambda\) 的 Teichmüller 单位，得主单位 \(g_0\)。有
\[
 g_0\equiv1+\frac q2\lambda\bmod\lambda^2,\qquad
 g_0\zeta_p^{q/2}\equiv1-\frac{q^2}{24}\lambda^2\bmod\lambda^3 ,
                                                                    \tag{1}
\]
其中 \(q/2\) 在 \(\mathbb F_p\) 中取整数代表。为核对 (1)，写
\[
 \lambda^p g=\Big(\prod_{i=1}^{p-1}\frac{1-\zeta_p^i}{\lambda}\Big)^{-1}
                \frac{\lambda}{1-\zeta_p^q}.
\]
对各因子除去常数后，在模 \(\lambda^3\) 下用截断多项式 \(x-x^2/2\) 计算 \(1+x\) 的形式对数。对 \((1-\zeta_p^i)/(i\lambda)\)，一次及二次系数分别为 \(-(i-1)/2\) 及 \((i-1)(i-5)/24\)。将各 \(i\) 及 \(q\) 项取负相加，得 \(q/2\) 与 \((6q-q^2)/24\)。乘上 \(\zeta_p^{q/2}\) 后，分别减去 \(q/2\) 和 \(q/4\)。除去有理常数与除去其 Teichmüller 提升在所需精度相同，因为 \(e\ge4\)。

因此 Kummer 平面 \(\langle[z],[g]\rangle\) 的非零线可以用深度 \(1\) 或 \(2\) 的主单位表示。深度 \(2\) 只发生在 \([g\zeta_p^{q/2}]\) 这一条线上，等价生成元为 \([z g^2]\)。在任意局部不分歧扩张中，单位的 \(p\) 次幂若约化为 \(1\)，其根约化为 \(1\)，且 \(p\) 次幂的深度至少为 \(p\)。故这些线都给全分歧的非平凡扩张。这也说明局部 Kummer 平面确为二维。对于深度 \(d=1,2\) 的主单位 \(u\)，在 \(K_\lambda(y)\)、\(y^p=u\) 中用上层整数赋值，\(v(\lambda)=p\)。若 \(v(y-1)\ge p\)，则二项式展开给出 \(v(u-1)\ge p^2>pd\)。若 \(v(y-1)<p\)，则 \((y-1)^p\) 是唯一最低阶项，故 \(v(y-1)=d\)。非平凡自同构使 \(y-1\) 改变一个深度 \(p\) 的量。取满足 \(id+jp=1\) 的均匀化元 \((y-1)^i\lambda^j\)，得到该循环扩张的跳跃 \(p-d\)。由上编号与商群相容，得到 \(M/K\) 的两个跳跃。各根式在 \(p\) 外均为单位，故这些局部扩张不分歧。[局部类域论与上编号](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 三个线性因子的共同指定素理想

写 \(\beta=(a+zb)/\lambda_q\)、\(d=(1+z)/\lambda_q\)，以 \(I_q\) 为 \(\beta\) 的整数根理想，故 \((\beta)=I_q^p\)。\(I_q\) 恰由 \(c\) 上方满足 \(-a/b\equiv z\) 的素理想按 \(c\) 的实际重数构成。定义
\[
 \begin{array}{lll}
 B_+=\beta+c, & X_+=m+\xi\rho n, & L_+=K(\xi\rho),\\
 B_-=\beta-c, & X_-=-v+\rho n, & L_-=K(\rho),\\
 B_0=\beta+dc, & Y=m+\xi v, & L_0=K(\xi).
 \end{array}
\]
有精确范数和一次关系
\[
 N_{L_+/K}X_+=B_+,\qquad N_{L_-/K}X_-=B_-,\qquad
 N_{L_0/K}Y=\lambda_q B_0,\qquad X_+-\xi X_-=Y.                  \tag{2}
\]
前两式使用 \(\beta=a+z s/\lambda_q=-b+s/\lambda_q\)。\(B_+,B_-,B_0\) 都在 \(p\) 处为单位。

若 \(\mathfrak q\mid I_q\) 且 \(v_{\mathfrak q}(c)=w\)，则三个 \(B\) 的赋值均恰为 \(w\)，因为 \(\beta\) 的赋值为 \(pw\)，而 \(1,-1,d\) 在该处均为单位。\(B\) 与 \(c\) 的其他支撑互素。它们在 \(2\) 处均为单位。若 \(c\) 偶，\(a,b\) 奇，\(\beta\) 模 \(2\) 等于 \(1\)。若 \(c\) 奇，\(a,b\) 中恰一项奇，则 \((\beta+c)\lambda_q\) 模 \(2\) 等于 \(1\) 或 \(z\)，且 \(d\equiv1\bmod2\)。三者的两两差都等于 \(2c\) 乘以 \(p\) 外单位。因此有保重数分解
\[
        (B_j)=I_q C_j\quad(j=+, -,0),
\]
其中 \(C_j\) 为整理想，彼此互素，且各自与 \((c)\) 互素。每个 \(C_j\) 的普通类都是 \(-[I_q]\)，在任意阶普通 Artin 字符中保留同一坐标。这里 \(C_0\) 正是原第二圆分层 \(W_l\) 的下推范数。[原第二圆分层的余因子](SECOND_CASE_UPPER_BARLOW_ARTIN_TRANSFER.md#3-第二圆分层上的真实非高根理想)

在 \(\mathfrak q\mid I_q\) 处，\(m,v,n\) 都是单位，且
\[
          (-m/v)^p\equiv z,\qquad (v/n)^p\equiv g.
\]
由于 \(-m/v\) 来自有理剩余域且阶为 \(p^2\)，下方有理素数 \(\ell\) 满足 \(\ell\equiv1\bmod p^2\)。所以 \(\mathfrak q\) 在 \(M\) 完全分裂，在上方恰有一颗 \(\mathfrak Q\) 满足 \(\bar\xi=-m/v,\ \bar\rho=v/n\)。将其他上方素理想用相对于此点的 \(\zeta_p\) 指数 \((i,j)\in\mathbb F_p^2\) 标记。\(Y,X_-,X_+\) 的正赋值位置分别是 \(i=0,j=0,i+j=0\)。在各自直线上赋值恰为 \(w\)，因为在对应的次数 \(p\) 子扩张中只有一个根使一次因子消失，范数 (2) 的赋值为 \(w\)。因此
\[
 \gcd\big((Y)_{p'},(X_-)_{p'}\big)
 =\gcd\big((Y)_{p'},(X_+)_{p'}\big)
 =\gcd\big((X_+)_{p'},(X_-)_{p'}\big)
\]
都是这批指定 \(\mathfrak Q\) 按 \(w\) 构成的理想。它的 \(M/K\) 范数恰为 \(I_q\)。这一步使用实际三个整数根，任一个完全延拓会包含 \(p^2\) 个共轭选择。

## 3. 实子域中的保重数范数与三项理想等式

可调 \(\rho\) 的单位根相位，令 \(\theta=\xi\rho^2\) 为实根。其 \(p\) 次幂为 \(-1/(p^2\kappa_q)\)。因此 \(E=F(\theta)\) 为实的次数 \(p\) 扩张，在 \(p\) 处全分歧。\(E/F\) 的次数由 \(K\cap E=F\) 及 \(K(\theta)/K\) 的次数给出。令
\[
 A=m^p,\quad B=v^p,\quad \nu=\beta\bar\beta=\frac{s^2}{\kappa_q}-ab,\quad
 Q_* = N_{E/F}(mv+\theta n^2) = AB-\frac{s^2}{\kappa_q}
                        =-\nu+c(s+c).                             \tag{3}
\]
这里实生成元在 \(p\) 处为单位，因为 \(v_\lambda(\theta)=-2\)，且 \(v_\lambda(n)=he\)。其他地方 \(\theta\) 是单位，故该生成元为非零代数整数。定义 \(J_q\) 为 \(F\) 中满足 \(J_qO_K=I_q\bar I_q\) 的整理想，故 \(J_q^p=(\nu)\) 于 \(F\)。由 (3)，在 \(J_q\) 的支撑上 \(Q_*\) 与 \(c\) 有相同的赋值。因为 \(s\) 是单位，\(c(s+c)\) 的赋值为 \(w\)，\(\nu\) 的赋值为 \(pw\)。在 \(c\) 的其他支撑上 \(\nu\) 为单位。

每颗整除 \(Q_*\) 的 \(p\) 外素理想处 \(s,m,v,n\) 均为单位。若其中一项非单位，(3) 会同时给 \(s=0\) 与 \(A B=0\) 的剩余关系，与线性和的互素性矛盾。因而实际余数 \(-mv/n^2\) 是 \(\theta^p\) 的一个指定简单 \(p\) 次根。由此根指定的上方素理想在 \(E/F\) 的相对剩余次数为一，且 \(mv+\theta n^2\) 在该处的赋值等于 \(Q_*\) 的赋值。这由 Hensel 提升及范数公式得到，因为只有该根对应 \(mv+\theta n^2\) 消失。尤其 \(J_q\) 的每颗素理想已在 \(E/F\) 完全分裂。记 \(J_q\) 的这些指定提升按原重数的乘积为 \(J_*\)，则
\[
 (mv+\theta n^2)=J_* W_*,\qquad N_{E/F}J_*=J_q,\qquad
 R_*:=N_{E/F}W_*=(Q_*)J_q^{-1},\qquad
                     [R_*]=-[J_q]\quad\text{于 }\mathrm{Cl}(F).   \tag{4}
\]
这里 \(W_*,R_*\) 均与 \((c)\) 互素，等式保留完整偶类。对 \(M\) 中第 2 节的 \((i,j)\) 表，该二次生成元在 \(I_q\) 上的正赋值位置为 \(i+2j=0\)，重数同为 \(w\)。在 \(Q_*\) 的每个 \(p\) 外素处，\(\kappa_q\equiv s^2/(AB)\) 在有理剩余域。因此 \(\bar z+\bar z^{-1}\) 也在有理剩余域，升 \(\ell\) 次幂只能固定或交换这两个单位根。于是 \(\ell\equiv\pm1\bmod p\)，其在 \(F/\mathbb Q\) 的 Frobenius 平凡。当 \(\ell\equiv-1\bmod p\) 时，所选的 \(E/F\) 素仍为一次，\(\mu_p\) 在二次剩余扩张中。[Artin 与范数](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

令 \(Q_j=B_j\bar B_j\)，写 \((Q_j)=J_q R_j\) 于 \(F\)，其中 \(R_jO_K=C_j\bar C_j\)（\(j=+,-,0\)）。实余因子 \(R_*\) 与这三个 \(R_j\) 互素。证明如下。利用 \(\beta-\bar\beta=d s\) 与 \(d^2=1-4/\kappa_q\)，有 \(Q_0+Q_*=4c(s+c)/\kappa_q\)。在 \(c\) 外的奇素共因子处，\(s+c=0\bmod\mathfrak q\) 会与 \(\nu=0\bmod\mathfrak q\) 同时成立。后者经费马式迫使 \(c=0\bmod\mathfrak q\)，矛盾。若 \(Q_+\) 消失，取上方素使 \(\beta=-c\)（另一选择取共轭）。由于 \(\beta+\bar\beta=a-b\)，此时 \(Q_*\equiv 2c(a+c)\)。再令 \(Q_*\) 消失会得 \(a+c=0\)，而 \(B_+=(a+c)+zs/\lambda_q\) 便给 \(s=0\)，矛盾。对 \(Q_-\) 用 \(\beta=c\) 得 \(Q_*\equiv2c(b+c)\)。在 \(2\) 处 \(Q_*\) 为单位，因为 \(AB\) 与 \(s^2/\kappa_q\) 恰有一项非零模 \(2\)。这证明所述互素性。

更精确地，置相对范数 \(N_{K/F}(u)=1\) 的数
\[
        u=-z^{-1}\frac{B_+\bar B_-}{B_-\bar B_+}\in K^\times .
\]
在完整普通理想群中有
\[
 (u)=\frac{C_+\bar C_-}{C_-\bar C_+},\qquad
 (1-u)=\frac{R_*O_K}{C_-\bar C_+}.                                \tag{5}
\]
第一式逐项消去 \(I_q\bar I_q\)。对第二式，直接展开得
\[
   B_+\bar B_-+z B_-\bar B_+=-(1+z)Q_* .
\]
由于 \(1+z\) 为全局单位，使用 (4) 再消去 \(I_q\bar I_q\)。式 (5) 的分子、分母和差项三个整理想两两互素。除前述互素外，只需核对 \(C_+\) 与 \(\bar C_+\) 及 \(C_-\) 与 \(\bar C_-\) 互素。若两共轭因子在 \(c\) 外同为零，则 \(d s=0\) 迫使 \(s=0\)，再由 \(B_\pm=0\) 导出 \(a\pm c=0\)，与本原性及费马式矛盾。式 (5) 还给出 \(u\equiv1\bmod R_*O_K\)，保留该实余因子的全重数。

## 4. 奇射线挠类的两个深比较

在 \(K\) 的仅在 \(p\) 处分歧的阿贝尔 pro-\(p\) 射线群取奇权重 \(3\le t\le p-2\)，记为 \(M_{K,t}\)。记 \(\mathcal L_t=e_t\log U_1(K_\lambda)\)，\(\iota_t:\mathcal L_t\to M_{K,t}\) 为惯性映射，符号取主理想类等于其对数的像。在这些奇权重，\(\iota_t\) 单射，\(\mathcal L_t\) 首深度为 \(t\)。沿用此前写法
\[
 x=e_t[I_q]=\iota_t(u_t)+\eta_t,\qquad
 u_t=p^{-1} e_t\log(\beta/a),\qquad \eta_t\in M_{K,t}[p].
\]
令 \(w_\pm=e_t[C_\pm]\)。由 (2) 得
\[
 w_\pm=-\eta_t+\iota_t\big(e_t\log(B_\pm/b_\pm)-u_t\big),
             \qquad b_+=A,\quad b_-=-B.                            \tag{6}
\]
两个实整数分母 \(b_\pm\) 均为 \(p\) 单位，且 \(B_+/A=1+zs/(\lambda_q A)\)，\(B_-/(-B)=1-s/(\lambda_q B)\)。对数的初始深度至少为 \(Se-1\)，\(u_t\) 的深度至少为 \((S-1)e-1\)。取本权重以后，(6) 给出
\[
  w_+\equiv w_-\equiv-\eta_t
     \pmod{p^{b_t}\iota_t(\mathcal L_t)},\qquad
   b_t=\begin{cases} S-2,&t=p-2,\\ S-1,&3\le t<p-2.\end{cases}      \tag{7}
\]
对剩余镜像实类群可能非零的奇权重，单个 \(C_+\) 或 \(C_-\) 的加权射线值在指定有限层已等于原挠类的负值。无需为此减去侧根理想。由于惯性格无挠，这个有限层的类为零当且仅当 \(\eta_t=0\)。[奇射线挠类与原比较](SECOND_CASE_BARLOW_CUBIC_RAY_AND_FROBENIUS.md#1-三组根理想的普通类落在有限射线挠群中)

两个余因子的差还保留可算的更深项。在 \(t=p-2\)，有
\[
 \frac{\iota_t^{-1}(w_+-w_-)}
      {p^{S+h-1}\lambda^{p-2}}
 \equiv -\frac{2}{q}
            \frac{(s/p^S)(c/p^h)}{ab}\pmod{\lambda}.              \tag{8}
\]
在 (6) 展开两个对数，一次项之差为 \(s(1/A+1/B)e_t(1/\lambda_q)\)，其余项的深度至少为 \(2Se-2>(S+h)e-1\)。由 \(A+B=s+2c\)、\(e_t(1/\lambda_q)\equiv1/(q\lambda)\bmod O_{K_\lambda}\) 及 \(p/\lambda^e\equiv-1\)，得到 (8)。

## 5. 偶射线边界与实余因子的深度

在 \(F\) 的 \(p\) 分歧射线群取非平凡偶权重 \(2\le t\le p-3\)，记为 \(M_{F,t}\)。仍用 \(\mathcal L_t\) 表示本权重的局部对数格，\(\iota_t\) 表示满足同一符号约定的惯性映射，\(\mathcal I_t=\iota_t(\mathcal L_t)\)。此处允许全局实单位使 \(\iota_t\) 有核。局部赋值继续用 \(v_\lambda\)，\(\mathcal L_t\) 仍为首深度 \(t\) 的秩一格。

令 \(j_t=e_t[J_q]\in M_{F,t}\)，并令
\[
 u_t^+=p^{-1}e_t\log\big(\nu/(-ab)\big),\qquad
 \eta_t^+=j_t-\iota_t(u_t^+).
\]
因为 \(\nu/(-ab)=1-s^2/(\kappa_q ab)\)，此除法在 \(\mathcal L_t\) 中有定义。\(J_q^p=(\nu)\) 使 \(\eta_t^+\in M_{F,t}[p]\)。由 (3) 及 (4) 有
\[
 e_t[R_*]=-\eta_t^++\iota_t\big(e_t\log(1-s^2/(\kappa_q AB))-u_t^+\big).
                                                                    \tag{9}
\]
令 \(P_+=A(A-s),\ P_-=B(B-s),\ P_*=AB\)，都是有理 \(p\) 单位。对前两个实余因子，利用 \(Q_\pm=P_\pm+s^2/\kappa_q\) 可得同式，其中对数换成 \(e_t\log(1+s^2/(\kappa_q P_\pm))\)。给定
\[
 d_t=\begin{cases}2S-2,&t=p-3,\\ 2S-1,&2\le t<p-3,\ t\ \text{偶},\end{cases}
\]
这三个余因子的射线类在 \(M_{F,t}/p^{d_t}\mathcal I_t\) 中都等于 \(-\eta_t^+\)。这是因为未投影对数的深度至少 \(2Se-2\)，而除以 \(p\) 后再取权重，最小容许深度为 \(d_t e+t\)。\(J_q\) 的普通类在该权重消失，等价于这个有限层的类属于 \(\mathcal I_t[p]\) 的像。保留最后一项是必要的，因为偶惯性可能有 \(p\) 挠。

三块实余因子还给出一个可比较的更深惯性元素。设
\[
 Z=\frac{(1+s^2/(\kappa_q P_+))(1+s^2/(\kappa_q P_-))}
           {(1-s^2/(\kappa_q P_*))^2}.
\]
则
\[
 e_t([R_+]+[R_-]-2[R_*])=\iota_t(e_t\log Z).
\]
计算一次项时用
\[
 \frac1{P_+}+\frac1{P_-}+\frac2{P_*}
                   =\frac{2c(2c-s)}{P_+P_-}.
\]
等式由 \(A+B=s+2c\) 得出。随后所有对数项深度至少为 \(4Se-4>2(S+h)e-2\)。在 \(t=p-3\)，\(1/\kappa_q\) 的首深度 \(-2\) 正在该权重，且 \(\lambda^2/\kappa_q\equiv-1/q^2\bmod\lambda\)。于是
\[
 \frac{e_{p-3}\log Z}{p^{2S+2h-1}\lambda^{p-3}}
     \equiv
     \frac{4(s/p^S)^2(c/p^h)^2}{q^2 a^2 b^2}\pmod{\lambda}.      \tag{10}
\]
(10) 是局部格中的非零首项。它在实际射线群中的像还取决于全局单位形成的核。

令 \(r_t=\dim_{\mathbb F_p} A_{K,1-t}[p]\)。在本偶权重，原根理想的普通类落在 \(M_{F,t}[p]\) 的像中，该像的维数为
\[
             r_t-\mathbf 1_{\mathcal I_t\ne0}.                    \tag{11}
\]
事实上，\(F\) 的射线群对应 \(K\) 的共轭正分量，因为二次范数与延拓的复合在正分量上是乘 \(2\)。在 \(K\) 对 \(M_{K,t}/p\) 作 Kummer 对偶，根式权重为 \(1-t\)，属奇权重且不等于 \(1\)。全局 \(p\) 单位在该权重没有分量，所以这些允许仅在 \(p\) 处分歧的根式与 \(A_{K,1-t}[p]\) 等维。因此 \(M_{F,t}\) 的模 \(p\) 商维数为 \(r_t\)。它是有限生成的 \(\mathbb Z_p\) 模，因为 \(\mathcal I_t\) 为闭的单生成模且普通类群有限。若 \(\mathcal I_t\) 为非零有限群，则 \(M_{F,t}\) 有限，\(M_{F,t}[p]\) 的维数为 \(r_t\)，投影核 \(\mathcal I_t[p]\) 的维数为一。若 \(\mathcal I_t\) 为无限循环 pro-\(p\) 群，则 \(M_{F,t}\) 秩一，\(p\) 挠维数为 \(r_t-1\)，且投影核为零。若 \(\mathcal I_t=0\)，普通类群就是 \(M_{F,t}\)。三种情况给出 (11)。

特别地，\(r_t=0\) 时原偶类为零，\(r_t=1\) 且 \(\mathcal I_t\ne0\) 时也为零。相同论证适用于两组侧根理想的实范数，因为 \((D+zc)/(D+c)\) 及其共轭的主单位深度均为 \(he+1\)，取偶权重并除以 \(p\) 仍在局部格。这些结论逐个权重适用。[带导子的反射定理](https://www.numdam.org/item/JTNB_1998__10_2_399_0/) [全局 Kummer 对偶](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 6. 复核与剩余问题

在 \(p=5,7,11,13,17\) 上取 \(\ell=1+2kp^2\) 型素数。在模 \(\ell^7\) 的同一局部费马三元组中取 \(b=1\)、\(c=\ell^w\)，提升 \(a,m,v,n,\xi,\rho\)，保留 \(p(1-z)\) 确有 \(p\) 次根的素处。159 个配置共核对四条直线的 82,428 项赋值。另复算 (1) 的 264 组局部代表，以及 (10) 的 675 组局部首项。后者用 \(m+v=p^{h-1}k\)、\(s=p^{ph-1}k^p\)、\(c=(m^p+v^p-s)/2\) 生成精确线性幂，在截断圆分整环中直接求 \(Z-1\) 的投影。另以有理式通分核对九个恒等式，包括 (5) 所用的分子等式。

对 \(\ell\equiv-1\bmod p\) 的一次素，取 \(p=7,\ \ell=13\)。在 \(\mathbb F_{13}\) 取 \((a,b,c)=(2,1,1)\)、\((m,v,n)=(3,11,5)\)，满足费马式及三条线性幂的剩余等式。取 \(\bar\kappa_q=8\)，对应的 \(\bar z+\bar z^{-1}=7\) 来自 \(\mathbb F_{13^2}\) 中阶 \(7\) 的根。此处 \(Q_*=0\)，\(\bar\theta=7=-mv/n^2\) 为所选的一次根，且 \(c\ne0\)。这核对了共轭二次剩余处也能读出真实实范数的支撑。

式 (5) 将同一实际偶类放到三个互素的指定理想上，式 (7) 和 (9) 在更深射线层读出原根理想的挠项。尚须证明其中一个真实余因子的目标 Artin 值消失，或由 (5) 构造保持合法状态的严格下降。偶惯性可能为零或镜像秩大于一，这些权重仍需额外的全局关系。一般第一情形也未闭合。
