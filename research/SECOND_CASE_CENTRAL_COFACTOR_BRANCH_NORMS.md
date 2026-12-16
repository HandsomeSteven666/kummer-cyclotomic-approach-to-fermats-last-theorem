# 中央余因子在两侧指定分支上的范数

中央余因子 \(R=-c/n\) 给出两条以同一个固定分支常数为参数的主理想。它们在原线性余因子的指定分支上保留全部重数，且两条范数在固定坏素外互素。在 \(h=v_p(c)\ge4\) 时，两条完整主理想的权重一 Artin 差首见于 \(p^{h+1}\)。单个非尖点的两条自然开根与整个权重一循环塔相离，即使加入任意圆分层也是如此。

## 1. 原整数约束与范数恒等式

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(h=v_p(c)\ge4\)。若有素数整除其中两个坐标，费马式迫使它整除第三个，故本原性给出两两互素，尤其 \(p\nmid ab\)。设 \(e=p-1\)、\(\lambda=1-\zeta\)、\(K=\mathbb Q(\zeta)\)、\(s=a+b\)。对 \(D=a,b\)，令 \(F\) 为另一侧，\(x=D+c=M_D^p,\ y=F+c=M_F^p,\ n^p=ps,\ c=-nR\)。前稿由原整数分解得到 \(R\in\mathbb Z\)、\(v_p(n)=h\)、\(R^p\equiv D^e\bmod p^{ph-1}\)，以及
\[
 L_D=\zeta x+\lambda s,\qquad (L_D)=J_D\mathfrak L_D .
\]
记 \(E/K\) 为前稿 Eisenstein 多项式 \(P\) 的分裂域，\(G=\operatorname{Gal}(E/K)\)、\(d=[E:K]\mid e!\)。分支标签为 \(\alpha=0\) 或 \(P(\alpha)=0\)。记 \(\mathfrak B_{D,\alpha}\) 为前稿按标签分配的除子。除去固定坏素后，它在每个匹配素上的系数为 \(v_{\mathfrak P}(L_D)\)，其余为零。[整数中央商式](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md) [分支与除子定义](SECOND_CASE_SIDE_LINEAR_BRANCH_RECIPROCITY.md#3-真实除子的全局分支矩阵)

固定 \(\alpha\)，置
\[
 C=C_\alpha=(1+\lambda\alpha)/\lambda,\quad
 A=A_\alpha=(1+2\lambda\alpha)/\lambda,\quad
 H_0=p\zeta/\lambda,\quad k=k_\alpha=H_0/C^p.
\]
令 \(\eta^p=H_0,\ \theta^p=A\)。第 4 节证明两条开根独立，因而下列是各次数 \(p\) 子域的相对范数。在其合成域中定义
\[
 X_D=n+\eta M_D,\qquad V_D=M_F-\theta M_D,\qquad
 Z_D=M_D^e-(\eta/C)R .
\]
由 \(e+1=p\)，三条范数及一条线性关系为
\[
\begin{aligned}
 X_0&=N_{E(\eta)/E}X_D=(p/\lambda)L_D,\\
 Y_0&=N_{E(\theta)/E}V_D=y-Ax,\\
 Q_D^\alpha&=N_{E(\eta)/E} Z_D=x^e-kR^p,\\
 -C M_D Z_D&= R X_D+\tfrac12(Y_0-X_0/p). \tag{1}
\end{aligned}
\]
最后一式使用 \(c=-nR\)、\(2c=x+y-s\) 和 \(2C=1+A+\zeta/\lambda\)。\(v_\lambda(k)=2e\)，故 \(Q_D^\alpha\) 在全部 \(p\) 位上为单位，尤其非零。

## 2. 指定分支的重数与两侧的相交

本节的例外素来自 \(p,2,e\)、\(P\) 的判别式、\(C,A\) 及下述固定代数数的分子和分母。取其有理素支撑的并为 \(S\)。这只依赖 \(p\)，与 \(a,b,c,n,R\) 无关。赋值在各数域的相应素理想处归一化，且只在 \(S\) 外使用以下支撑结论。

在 \(\mathfrak P\mid L_D\) 处，\(x\) 与 \(n\) 为单位。记
\[
 \sigma=s/x,\quad u=F/x,\quad \sigma_*=-\zeta/\lambda,\quad
 \Phi(\sigma,u)=(\sigma-u)^p+u^p+(1-\sigma+u)^p .
\]
有 \(\Phi(\sigma,u)=0,\ \Phi(\sigma_*,u)=uP(u)\) 和 \(v_{\mathfrak P}(\sigma-\sigma_*)=v_{\mathfrak P}(L_D)=w\)。若标签为 \(\alpha\)，由简单根隐函数或 Hensel 唯一性，\(u\equiv\alpha\bmod\mathfrak P^w\)。于是 \(Y_0\in\mathfrak P^w\)。选取唯一上方素，使 \(\eta\equiv-n/M_D\)、\(\theta\equiv M_F/M_D\)。这两个选择合法且独立，因为两个约化多项式的非零根已在剩余域，且合成次数为 \(p^2\)。\(X_D\) 在所选 \(\eta\) 分支上赋值正好 \(w\)，其余为零。\(V_D\) 在所选 \(\theta\) 分支上赋值至少 \(w\)，其余为零。由 (1)，同一分支上的 \(Z_D\) 也至少为 \(w\)。不同标签 \(\beta\) 使 \(Y_0/x\equiv 2(\beta-\alpha)\) 为单位。故
\[
 \min\{v(X_D),v(V_D),v(Z_D)\}=w                     \tag{2}
\]
恰在这一个同时选根的上方素取得。所有其余素的共同赋值为零。取相对范数保留 \(w\)，因为该上方素的剩余次数为一。

\(Q_D^\alpha\) 自身在匹配的原线性支撑上也恰好取 \(w\)。由 \(R^p=-c^p/(ps)\)，在 \(x,s\) 为单位处，
\[
 \frac{Q_D^\alpha}{x^e}=1+\frac{k}{p}\frac{(1-\sigma+u)^p}{\sigma}.
\]
将 \(u=u(\sigma)\) 代入，右端在 \(\sigma_*\) 消失。其一阶系数为
\[
 \sigma_*^{-1}-p C'_\alpha/C,\qquad
 C'_\alpha=-\frac{\alpha^e}{-d_\alpha^e+\alpha^e+C^e},\qquad
 d_\alpha=\sigma_*-\alpha.                                         \tag{3}
\]
分母在 \(p\) 处赋值 \(-e+1\)。因为 \(d_\alpha=1-C\)，且 \(C^e-d_\alpha^e=C^e(1-(1-C^{-1})^e)\)。括号内首项为 \(eC^{-1}\)，其赋值为 1，其余项赋值至少 2。另有 \(v_\lambda(C)=-1\) 及 \(v_\lambda(\alpha^e)=1\) 于非零根。故 (3) 两项的赋值分别为 \(1,2e+1\)。尖点的第二项为零。于是 (3) 为非零固定代数数，将其非单位处加入 \(S\) 后，Taylor 展开给出所称精确赋值。若实际标签为 \(\beta\ne\alpha\)，该值模 \(\mathfrak P\) 为 \(1-C_\beta^p/C_\alpha^p\)。固定差非零，因为 \(C_\beta/C_\alpha\ne1\) 且 \(v_\pi(C_\beta/C_\alpha-1)\ge p\)，任一非平凡 \(p\) 次单位根 \(\xi\) 都有 \(v_\pi(\xi-1)=e<p\)。把各差的非单位处也纳入 \(S\)。

还能限制两条完整范数的共同支撑。现在取 \(x=a+c,\ y=b+c\)。若 \(\mathfrak P\notin S\) 同时整除 \(Q_a^\alpha,Q_b^\alpha\)，则 \(x,y,R\) 均为单位。若其中一个非单位，由范数等式和 \(k\) 为单位可推出 \(R,x,y\) 同时非单位，与原坐标的互素性矛盾。令 \(r=y/x,\ T=c/x\)。剩余域中
\[
 r^e=1,\qquad (1-T)^p+(r-T)^p+T^p=0,\qquad
 T^p+(p/k)(1+r-2T)=0 .                                            \tag{4}
\]
在特征零取 \(r\in\mu_e\)，并在 \(p\) 处检验两个关于 \(T\) 的固定多项式。前一多项式首项系数为 \(-1\)，其根均为当地整元。若 \(r\ne-1\)，后一多项式因 \(v_\lambda(p/k)=-e\) 而强制 \(T\equiv(1+r)/2\)；前一多项式约化为 \(1+r-T^p\)，强制 \(T\equiv1+r\)，两者不相容。若 \(r=-1\)，后一式为 \(T(T^e-2p/k)=0\)，唯一整根是 \(0\)，且前一式在零处导数为 \(-2p\)。所以 \(r\ne-1\) 时两多项式的结式非零，\(r=-1\) 时各除以 \(T\) 后亦无共同根。将这些固定结式的非单位处计入 \(S\)，先在 \(E(\mu_e)\) 约化，再取回 \(\mathfrak P\)，即得 \(r=-1,T=0\) 是 (4) 的唯一可能。此时 \(n=-c/R\equiv0\)。又因
\[
 v_{\mathfrak P}(x^e-y^e)=v_{\mathfrak P}(x+y)
    =v_{\mathfrak P}\bigl(n(n^e/p-2R)\bigr)=v_{\mathfrak P}(n),
\]
两条范数的共同重数为 \(\min\{v_{\mathfrak P}(Q_a^\alpha),v_{\mathfrak P}(n)\}\)。第一步用 \(r\equiv-1\)、\(e\) 为偶数且剩余特征不整除 \(e\)。还可直接用原整数的中央商式处理这里的 \(n=0\)。在除去 \(p\) 的整数环中先除以 \(s\)，得到多项式等式
\[
 pR^p=\frac{a^p+(s-a)^p}{s}
     =\sum_{i=1}^p\binom pi(-a)^{p-i}s^{i-1}.
\]
所以在 \(n\equiv0\) 处，\(s\equiv c\equiv0\)，且 \(R^p\equiv a^e\not\equiv0\)。此时 \(Q_a^\alpha/a^e\equiv1-k\)。由于 \(v_\lambda(k)=2e\)，\(1-k\ne0\)。把 \(1-k\) 的非单位处也放入 \(S\)，得到两条完整范数在 \(S\) 外互素。对固定 \(D\)，不同标签的范数在 \(S\) 外也互素，因为它们的差是 \((k_\beta-k_\alpha)R^p\)，且共同支撑处 \(R\) 为单位。

## 3. 两条完整范数的权重一首位

取算术 Frobenius 归一化的固定字符 \(F_P\)，以及 \(F_P^E=F_P\circ N_{E/K}\)。用 \((Q)_{p'}\) 表示主除子只删去 \(p\) 位。深单位的主理想公式是
\[
 F_P((z)_{p'})=-\gamma\,\frac{e_1\log z}{p\nu},\qquad
 \nu=e_1\zeta,\qquad \gamma\equiv e\bmod p ,
\]
其中 \(e_1\) 是 Teichmüller 字符投影，\(v_\lambda(\nu)=1\)。有理主理想被反共轭字符消去。以下范数保留 \(S\) 中一切 \(p\) 外素。设 \(g=(c/p^h)/a\bmod p\)，对每一侧记 \(U_D=R^p/(D+c)^e\)。中央商式给出
\[
 U_D\equiv (1+c/D)^{-e}\pmod{p^{ph-1}},\qquad
 U_a-U_b\equiv -2e p^h g\bmod p^{h+1}.
\]
在每个 \(p\) 位，
\[
 \tau k=p\,\zeta\lambda^e(1+\lambda\tau\alpha)^{-p}
     \equiv -p^2+\tfrac12 p^2\lambda \pmod{p^2\lambda^2}
          \qquad(\tau\in G).
\]
这里 \(v_\lambda(\lambda\tau\alpha)=1+1/e\) 于非零根，故其单位的 \(p\) 次幂在 \(\lambda^2\) 下为 1。用 \(\lambda^e/p\equiv-1-\lambda/2\bmod\lambda^2\) 展开即可。消去有理因子 \((x/y)^{de}\) 后，局部范数对数为
\[
 \sum_{\tau\in G}\bigl(\log(1-\tau k\,U_a)-\log(1-\tau k\,U_b)\bigr)
   \equiv -(U_a-U_b)\sum_{\tau\in G}\tau k\bmod p^{h+4}.
\]
第 \(j\ge2\) 项由 \(U_a^j-U_b^j\) 带来 \(p^h\)，且 \(2j-v_p(j)\ge4\)。投影把 \(p^{h+2}\lambda^2 O_{K_\lambda}\) 送进 \(p^{h+3}\nu\mathbb Z_p\)，因为权重一的格为 \(\nu\mathbb Z_p\)。由 \(e_1\lambda=-\nu\)，得到
\[
 \boxed{\quad
  F_P^E\big((Q_a^\alpha/Q_b^\alpha)_{p'}\big)/p^{h+1}
                     \equiv d\,g\ne0\bmod p .
 \quad}                                                           \tag{5}
\]
计算只用固定字符及两个实际主理想的完整范数。[固定字符的归一化](SECOND_CASE_LINEAR_COMPLEMENTS_FIXED_CHARACTER.md#1-固定字符及局部校准) [中央商式与精度](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md)

## 4. 单个非尖点的开根域与权重一塔相离

写 \(F_0=K_\lambda(\pi)\)，\(\pi^e=-\lambda\)，取 \(v_\pi(\pi)=1\)。对于非零 \(\alpha\)，令 \(\rho\in\mu_e\subset\mathbb Q_p\) 为 \(\alpha/\pi\) 的 Teichmüller 剩余代表。由 \(P(\pi Z)/\pi^e\) 及其常数项，
\[
 \alpha=\rho\pi\bigl(1+\lambda/(2e)\bigr)+O(\pi^{e+2}).
\]
具体地，除首项和常数项，其余项深度至少 \(e+1\)，常数项为 \(-1-\lambda/2\bmod\pi^{e+1}\)。这是用 \(c_0=p\bar\lambda/\lambda^e\) 和 \(\bar\lambda=-\lambda/\zeta\) 得到的。于是
\[
 W_\alpha=\frac{1+2\lambda\alpha}{(1-2\rho\pi)^p}
        \equiv 1+(\rho/e)\pi^{2e+1}\pmod{\pi^{2e+2}}.             \tag{6}
\]
二项展开中混合项从 \(e^2+1\) 起，\((-2\rho)^p\equiv-2\rho\bmod p\)。在尖点令 \(W_0=1\)。

首先 \(A\) 的赋值 \(-e\) 模 \(p\) 非零。消去 \(H_0\) 的赋值，置
\[
 U=\frac{H_0 A^{-2}}{\pi^{ep}}
      =-\frac{p\zeta}{\lambda^e}(1+2\lambda\alpha)^{-2}.
\]
从 \(-p/\lambda^e\equiv 1-\lambda/2-\lambda^2/12\bmod\lambda^3\) 得
\[
 \frac{-p\zeta/\lambda^e}{\zeta^{j}}\equiv1+\lambda^2/24\bmod\lambda^3,
 \qquad 2j\equiv3\bmod p .
\]
更换单位的 \(p\) 次幂代表后，\(\zeta, U/\zeta^j, W_\alpha\) 的第一非零深度分别是 \(e,2e,2e+1\)。三者低于 \(pe\) 且均不被 \(p\) 整除。一个剩余为 1 的单位若为 \(p\) 次幂，其深度低于 \(pe\) 时必为 \(p\) 的倍数。确实，根写成 \(1+t\)，若 \(v_\pi(t)<e\) 则 \(t^p\) 是 \(p\) 次幂展开的唯一最低项，若 \(v_\pi(t)\ge e\) 则所有项的深度至少 \(pe\)。因此三条单位类独立。再用
\[
 p=H_0 A^{-1}\zeta^{-1}(1+2\lambda\alpha)
\]
得 \([H_0],[A],[\zeta],[p]\) 在 \(F_0^\times/F_0^{\times p}\) 中秩为四，故在 \(E\) 中亦然。在尖点前三条仍独立，第四条落在它们的张成内。这同时核实 (1) 及 (2) 所需的域次数。

令 \(K_s=\mathbb Q(\mu_{p^s})\)，\(s\ge2\)，\(M_j^{\rm cyc}/K\) 为 \(F_P\bmod p^j\) 的循环层。\(E\cap K_s=K\)，故在 \(EK_s/E\) 中能开 \(p\) 次根的 Kummer 类只张成 \([\zeta]\)，对应其唯一的次数 \(p\) 子域。前三条类维持 \([H_0],[A]\) 在 \(EK_s\) 中独立。对非尖点，\([p]\) 在该底域上依然独立于这两条。由 \(M_1^{\rm cyc}=K(p^{1/p})\) 及循环子域链，
\[
 \big(EK_s(\eta,\theta)\big)\cap\big(EK_s M_j^{\rm cyc}\big)=EK_s
                  \qquad(\alpha\ne0,\ s\ge2,\ j\ge1).             \tag{7}
\]
同一论证表明 \(EK_s M_j^{\rm cyc}/EK_s\) 的次数为 \(p^j\)。用 Chebotarev 在 \(EK_s\) 上取在两条开根上恒等而在循环层上为任意指定值的 Frobenius。可要求绝对剩余次数一，因为大于一的素所贡献的 Dirichlet 密度为零。避开 \(S\) 后，这些素允许在固定 \(\alpha\) 上 Hensel 提升原费马式及全部三条线性幂，并有 \(n\) 为单位。令 \(R=-c/n\) 即同时满足 (1) 中的中央约束和 (2) 的精确重数。该局部模型容许连第一位也非零，原整块的模 \(p\) 消失来自前稿的带权全局和。此处只开当前 \(\alpha\) 的根。若同时加入所有分支根或 \(p^{1/p}\)，交域需另算。[三条线性幂的局部提升](SECOND_CASE_SIDE_LINEAR_BRANCH_RECIPROCITY.md#5-同一整组线性根可同时匹配两侧) [Kummer 理论](https://www.jmilne.org/math/CourseNotes/FT.pdf) [Chebotarev 密度定理，第 V 章定理 3.23](https://www.jmilne.org/math/CourseNotes/CFTc.pdf)

## 5. 待证的全局比较

定义 \(\mathfrak T_D=(Q_D^\alpha)_{p'}\mathfrak B_{D,\alpha}^{-1}\)，允许在 \(S\) 上保留分数系数。由前稿 (9) 及 (5)，对任意非尖点有
\[
 \begin{aligned}
 F_P^E(\mathfrak T_a/\mathfrak T_b)
   &\equiv-F_P^E(\mathfrak B_{a,\alpha}/\mathfrak B_{b,\alpha})
                                 \pmod{p^{h+1}},\\
 F_P^E(\mathfrak T_a/\mathfrak T_b)/p^{h-2}
   &\equiv-2dg\ne0\pmod p .                                        \tag{8}
 \end{aligned}
\]
在 \(h=4\)，完整范数差首见于 \(p^5\)，指定分支的差从 \(p^2\) 开始。式 (8) 要求余下支撑的 Artin 值逐位抵消这一差，涵盖 \(p^2,p^3,p^4\)。要取得矛盾，仍需独立控制这些余项，包括 \(S\) 上的差及两条范数互异的支撑。(8) 依赖原中央商式与固定权重一字符，无需整个类群消失。第一情形与一般第二情形均还有独立的全局缺口。

[复算程序](verify_central_cofactor_branch_norms.py)核对 12 个分支的根式范数和重数、88 个驯分歧根的展开以及 18 个深度四和五的 \(p\) 进模型的 Artin 首位。\(p=5\) 在 \(\ell=62501,73751\) 取得两条自然开根、\(R\) 约束和三条原线性幂，按固定归一化的 \(F_P\) 分别为 \(38,29\bmod125\)。这两例属于单个非尖点的局部模型。

[全相位分解与剩余纤维](SECOND_CASE_CENTRAL_COFACTOR_PHASES_AND_FIBRE.md)式 (3) 在所有 \(p\) 外素上逐主元区分原非尖点的重数。式 (5) 扩展 (8) 到全部 \(p\) 相位。其第 5–7 节区分一次素转移与全域范数的精度，且证明真正余项的逐素首位仍可非零。
