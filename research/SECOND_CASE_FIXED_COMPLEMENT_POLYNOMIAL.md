# 固定中心扩张的余因子多项式及其指定相位

在固定圆分单位的中心读值中，直接使用线性主元 \(W-\theta\) 就可去掉所有极点的加权贡献。余下的有效理想由一个固定二元齐次式控制，并在坐标支撑外对应其中的一个指定相位。完整多项式值的 Artin 和可以消去。其实际相位依然允许非零中心坐标，且可在所有素指数上用非尖点的局部费马与 Barlow 等式实现。

## 1. 直接剥去极点

取 \(p\ge5,\ e=p-1,\ K=\mathbb Q(\zeta_p)\)，简记 \(\zeta=\zeta_p,\ \lambda_j=1-\zeta^j,\ \lambda=\lambda_1\)。沿用假想本原第二情形整数 \(a,b,c\)，\(h=v_p(c)\ge3\)，以及
\[
 m^p=a+c,\qquad v^p=b+c,\qquad n^p=p(a+b),\qquad -c=nR .
\]
令 \(\beta_j=(a+\zeta^j b)/\lambda_j,\ I_j^p=(\beta_j)\)，所以 \(I_1=I_c,\ NI_j=R\)。在 \(\ell\mid R\) 上，\(I_j\) 只选 \(-a/b\equiv\zeta^j\) 的素，重数为 \(v_\ell(c)\)，且 \(\ell\equiv1\bmod p^2\)。用前稿的整数 \(d_j\equiv\omega(j)^{-1}\bmod p^2,\ d_1=1,\ d_{p-j}=-d_j\)，取
\[
 \begin{split}
 T^p&=\prod_{j=1}^{p-1}\beta_j^{d_j},\qquad
 U=\prod_{j=2}^{p-1}(\lambda_{j-1}/\lambda_j)^{d_j},\\
 W&=-bT/(vR),\qquad E=K(\theta),\qquad\theta^p=U .
 \end{split}
\]
前稿已证明 \(U\) 是全局单位，\(\theta\) 的 \(p\) 次开根在 \(E\) 的 \(p\) 外不分歧。在 \(I_c\) 的每颗素上按原重数取 \(\theta\equiv W\) 的一次分支，得 \(\mathfrak I_E\)。在该分支上 \(W-\theta\) 的赋值恰是 \(I_c\) 的原重数，并且 \(\Psi_{\mathfrak I_E}(\theta)=(e/2)\kappa_3(m)\)，其中 \(\kappa_3(x)=(x^e-1)/(ep^2)\bmod p\)。全文 \(\Psi\) 均为算术 Frobenius 约定的加法 \(p\) 次剩余符号。[固定中心单位与逐素重数](SECOND_CASE_FIXED_CIRCULAR_CENTRAL_TEST.md)

将 \((W-\theta)_{p'}\) 分成零点、极点的整理想后，极点恰为 \(D_-\mathcal O_E\)，其中
\[
        D_-=(v)_{p'}\prod_{j=2}^{p-1} I_j^{\max(0,1-d_j)} .
 \tag{1}
\]
因为 \(T\) 的理想为 \(\prod I_j^{d_j}\)，而 \((R)=\prod I_j\)。\(v\mid a\)，与 \(b,R\) 互素，所以在 \(W\) 的负赋值处没有抵消。又 \(\theta\) 是单位，\(W-\theta\) 保留这些极点，\(E/K\) 在此不分歧。

对任一 \(p\) 外理想 \(J\) 有 \(\Psi_{J\mathcal O_E}(\theta)=\Psi_J(U)\)。逐素对所有上方剩余域范数相乘即可，因为 \(N_{E/K}\theta=U\) 且 \(p\) 外无分歧。对每个 \(I_j\) 都有 \(\Psi_{I_j}(U)=0\)。确实 \(U=\zeta^{1/2}\varepsilon\)，实单位 \(\varepsilon\) 的范数塔读值对 \((\beta_j)=I_j^p\) 使用同一深度 \(v_\lambda(\beta_j/a-1)=(ph-1)e-1\)，故其一阶值为零。单位根在 \(\ell\equiv1\bmod p^2\) 的逐素值也为零。对有理主理想 \((v)_{p'}\)，实单位的符号因共轭取逆而消去，\(\zeta\) 的值由 \(v^e\equiv1\bmod p^2\) 消去。于是 (1) 的极点项为零。[实单位的范数塔与深度](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#4-任意深度的反共轭分量)

设 \(B^+\) 是除 \(\mathfrak I_E\) 外的全部 \(p\) 外零点。\(W+1\) 在 \(p\) 处深至二，\((W-\theta)/(-1-\theta)\) 是当地 \(p\) 次幂，且 \(-1-\theta\) 的 \(p\) 外理想逐素给零值。对比值应用全局互反，得到有效余因子公式
\[
          (W-\theta)_{p'}=\mathfrak I_E B^+(D_-\mathcal O_E)^{-1},
      \qquad
                   \boxed{\Psi_{B^+}(\theta)=-\frac e2\kappa_3(m).}
 \tag{2}
\]
[主元在 \(p\) 处的开根](SECOND_CASE_FIXED_CIRCULAR_CENTRAL_TEST.md#3-保重数的主理想转移) [剩余域范数与全局互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 完整多项式与实际相位

令 \(x=-a/b,\ y=c/b\)，所以 \(x^p-y^p=1\)。沿用
\[
     F(X)=-\frac p\lambda\prod_{j=2}^{p-1}
        (\zeta^j-X)^{d_j-1}\lambda_j^{-d_j},\qquad
     W^p=\frac{F(x)}{1+y},\qquad F(\zeta)=U,\qquad F(1)=-1.
 \tag{3}
\]
写 \(F=N/D\)，把负指数全部收到 \(D\) 中。于是 \(N,D\in\mathcal O_K[1/p][X]\)，首项系数均为 \(p\) 外单位，且 \(\deg D-\deg N=e\)。它们的根是在 \(\zeta^2,\ldots,\zeta^{p-1}\) 中分开的两组，任何 \(p\) 外约化仍互素。置
\[
 \begin{split}
         g(X)&=\frac{F(X)}U-1,\\
         P(X)&=(X^p-1)(UD(X))^p-(N(X)-UD(X))^p,\qquad
         P_1(X)=P(X)/(X-\zeta).
 \end{split}
 \tag{4}
\]
\(P\) 的次数是 \(p(\deg D+1)\)。在 \(X=\zeta\) 有简单根，因 \(P'(\zeta)=p\zeta^{p-1}(UD(\zeta))^p\)。因此 \(P_1\) 的次数为 \(p(\deg D+1)-1\)，且 \(P_1(\zeta)\) 为 \(p\) 外单位。

在 \(pabc\) 之外的底域素 \(\mathfrak q\)，\(x,y,1+y\) 都是单位。最后一项因为 \(v^p=b+c\) 且 \(v\mid a\)。由于 \(x^p-1=y^p\) 是单位，\(x\) 与全部 \(p\) 次单位根的差都是单位，故 \(N(x),D(x)\) 均为单位。此处若 \(P_1(x)\) 消失，恰好有一个标签 \(j\bmod p\) 使 \(y\equiv\zeta^j g(x)\)。所有其它差式是单位，所以
\[
          v_{\mathfrak q}\bigl(y-\zeta^j g(x)\bigr)
                                  =v_{\mathfrak q}(P_1(x)).
 \tag{5}
\]
由 (3) 得，\(B^+\) 恰选标签 \(j=0\) 的素。此时 \(W^p\equiv U\)，在 \(E\) 再取唯一的分支 \(\theta\equiv W\)。这两次选择都保留原重数 \(v_{\mathfrak q}(P_1(x))\)，因为 \(1+y\) 为单位且局部根为简单根。

原坐标支撑上的 \(B^+\) 只可能来自固定的有限集合。若 \(\ell\mid b\)，则 \(W\) 消失而 \(\theta\) 为单位。若 \(\ell\mid a\)，其零点需 \(P_1(0)\equiv0\) 于下方素。若 \(\ell\mid c\)，除原 \(\mathfrak I_E\) 外只可能来自高相位 \(x\equiv1\)，并有 \(P_1(1)\equiv0\)。其余非高相位 \(x\equiv\zeta^j,\ j\ne1\) 已被 (1) 的赋值处理。另外 \(P_1(0)\ne0\)，因为 \(v_\lambda(F(0))=e\)，而 \(g(0)^p=-1\) 要求 \(F(0)/U\) 等于 \(0\) 或某个 \(1-\zeta^j\)。又 \(P_1(1)=D(1)^p(1+U)^p/\lambda\ne0\)。故例外有理素全部来自 \(N_{K/\mathbb Q}(P_1(0)P_1(1))\) 的 \(p\) 外分子。

用 \(P_1\) 齐次化再取范数，得固定二元齐次式
\[
 {\cal H}_p(X,Y)=N_{K/\mathbb Q}\!\bigl(Y^{\deg P_1}P_1(X/Y)\bigr)
                   \in\mathbb Z[1/p][X,Y].
 \tag{6}
\]
据 (5)，\(B^+\) 在 \(pabc\) 外的绝对范数整除 \({\cal H}_p(-a,b)\) 的 \(p\) 外分子。这给出只用 \(a,b\) 可核对的候选支撑。原 \(y=c/b\) 决定其中的第一道相位，\(W\) 决定 \(E\) 上的第二道相位。

完整多项式的值有一条独立的零和。对 \(P_1\) 的任一根 \(s\) 及任一 \(p\) 上嵌入，
\[
                           v_p(s-1)\le 2/e .
 \tag{7}
\]
若深于 \(2/e\)，则各 \((\zeta^j-s)/(\zeta^j-1)\) 深于 \(1/e\)，所以 \(F(s)-F(1)\) 也深于 \(1/e\)。但 \(v_p(U+1)\) 是 \(0\) 或 \(1/e\)。若 \(U\equiv-1\bmod\lambda\)，后者来自 \(U=\zeta^{1/2}\varepsilon\)，而去除有理 Teichmüller 部分后的 \(\varepsilon\) 从深度 \(2/e\) 起。因此 \(v_p(g(s)^p)\le p/e\)，与 \(v_p(s^p-1)=1+v_p(s-1)>p/e\) 矛盾。这个推导适用于所有重数。

因 \(v_p(x-1)=ph-1\)，由 (7) 将 \(P_1(x)/P_1(1)\) 写成各根 \((x-s)/(1-s)\) 的乘积，可知其为 \(K_\lambda\) 的局部 \(p\) 次幂。特别地 \(P_1(x)\ne0\)。又 \(P_1(1)\) 在 \(p\) 外的理想为 \(p\) 次方，因而全局互反给
\[
              \Psi_{(P_1(x))_{p'}\mathcal O_E}(\theta)=0 .
 \tag{8}
\]
式 (8) 包含全部余项相位及 \(E\) 上的全部分支。按第 1 节的范数公式，它在底域就是 \(\Psi_{(P_1(x))_{p'}}(U)=0\)。每个在 \(E\) 上分裂的底域素对此式的贡献单独为零，故式 (5) 所选分支的中心值并未进入这条底域等式。

## 3. 非尖点分支仍可承载中心值

任意 \(p\ge5\)，多项式 \(P_1\) 都有一个不可约因子 \(f_*\in K[X]\)，其次数 \(d\) 及重数 \(m_*\) 均与 \(p\) 互素，因为 \(\sum_f (\deg f)m_f\equiv-1\bmod p\)。若 \(s\) 是该因子的一根，\(L=K(s)\)，\(z_*=g(s)\)，则 \((s,z_*)\) 是非尖点，且 \(1+z_*,1-s,z_*-s\) 都非零。证明是 \(P_1(0),P_1(1),P_1(\zeta)\) 非零，所有 \(\zeta^j,\ j\ne0,1\) 在 \(N,D\) 中分开，因而 \(P_1\) 在这些点也非零。\(z_*=0\) 会给 \(s^p=1\)，\(z_*=-1\) 会给 \(s=0\)，\(z_*=s\) 则违背 \(s^p-z_*^p=1\)。

置 \(H_U=K_2(U^{1/p^2})\)。此扩张在 \(K\) 上为 \(C_{p^2}\rtimes C_p\)，其交换子为阶 \(p\) 的中心。论证与 \(\varepsilon\) 相同，因为 \(U/\varepsilon=\zeta^{1/2}\) 在 \(K_2\) 可开 \(p\) 次根，而 \(\varepsilon\) 在 \(K_2\) 非 \(p\) 次幂。设 \(M/K\) 是任意固定有限阿贝尔扩张，可包含任意预先给定的有限层检验，并取 \(K_2(\theta)\subset M\)。在 \(L\) 上再加 Barlow 比值所需根
\[
       A_*=\frac{z_*-s}{1+z_*},\qquad B_*=\frac{p(1-s)}{1+z_*},
             \qquad M_*=LM(A_*^{1/p},B_*^{1/p}).
 \tag{9}
\]
\(M_*/L\) 为阿贝尔扩张。还可在 \(M_*\) 中加入任意有限组在 \((s,z_*)\) 取非零有限值的 \(K\)-有理函数值的 \(p\) 次根，仍保留阿贝尔性。例如可以同时要求所有三组圆分线性比值在该非尖点上逐素开根。因 \([L:K]\) 与 \(p\) 互素，\(H_U L/L\) 保持原半直积群，且 \(H_U L\cap M_*=L K_2(\theta)\)。特别是完整的二阶中心仍存在。

在 \(L\) 上用 Chebotarev 取正密度的一次素，使其在 \(M_*\) 上分裂，在 \(H_U L\) 上取任一预定非平凡中心元。舍去分歧、各分母、\(f_*\) 的判别式及其它因子与 \(f_*\) 的结果式所涉及的有限素数。设下方有理素为 \(\ell\)。在对应完备域 \(L_{\mathfrak l}=\mathbb Q_\ell\) 中令 \(x'=s+\ell\)，再用 Hensel 引理提升 \(y'\equiv z_*\) 使 \(x'^p-y'^p=1\)。由于 \(f_*'(s)\) 为单位，有 \(v_\ell(P_1(x'))=m_*\)。现在令 \(b'=(1+y')^{-1},\ a'=-x'b',\ c'=y'b'\)。则 \(a'^p+b'^p+c'^p=0\)，且三坐标为单位。三条 Barlow 幂分别由 \(v'=1\) 和 (9) 的两个简单根给出。另设 \(T_*\) 为 \(\theta z_*/B_*^{1/p}\)。由 (3) 的代数式，它是 \(\prod_j((\zeta^j-s)/\lambda_j)^{d_j}\) 的 \(p\) 次根，故可提升为实际 \(T'\)，使 \(W'\equiv\theta\) 于此分支。

因此在该局部配置，\(y'\equiv g(x')\) 且 \(\theta\equiv W'\)，该余因子素的重数恰为 \(m_*\)，与 \(p\) 互素。它对 \(\theta^{1/p}\) 的剩余符号是所选非平凡中心值。这个结论同时保留非尖点费马关系、三条 Barlow 幂以及有限组既定的阿贝尔检验。证明使用 Kummer 对偶、Chebotarev 和 Hensel 引理。[Chebotarev 与 Kummer 对偶](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 4. 可复核的非尖点实例

取 \(p=5,\ (d_1,d_2,d_3,d_4)=(1,-7,7,-1)\)，\(\deg P_1=54\)。在素域模 \(\ell=40875001\) 取
\[
 \begin{array}{c|r@{\quad}c|r}
 \xi &36960412 &\zeta&32283417\\
 U&22911799 &\varepsilon&4529272\\
 x&33481973 &y&13453251\\
 a&28278275 &b&5117100\\
 c&35757902 &m&40398204\\
 n&32201628 &\theta&30432802\\
 v&1        &T&10885595
 \end{array}
\]
三条 Barlow 幂和费马方程均成立，且 \(F(x)/U=1+y\)，\(nT/y=\theta\)，\(x\) 是 \(P_1\) 的简单根。在选择的分支上，\(\theta^{(\ell-1)/5}=6196108=\zeta^3\)。由 \(1-\xi,\ P_2,\ \varepsilon_2\) 给出的三个二阶阿贝尔根式分别为 \(13939120,4960856,3098238\)，各取 \((\ell-1)/25\) 次幂均为 \(1\)。这里 \(P_2\) 是 \(p\) 的实范数列在第二圆分层的元。[二阶根式坐标](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#5-公共-c-支撑上的另一二阶读值)

复算中用试除核定 \(\ell\) 的素性，提升 \(\xi\) 及 \(x^5-1-g(x)^5\) 的这条简单根至模 \(\ell^2\)。按第三节平移后，\(y-g(x)\) 的赋值为一。另在九个素指数的 27 个完全分裂素上核对 (4) 的次数、两个端点及全部非零单位根相位，逐根复算了 11 个非尖点的相位选择。计算只检验实例和公式，所有指数的分支存在性来自第三节的次数与交域论证。

等式 (2) 与 (5)–(8) 已把问题落实为固定二元齐次式在实际整数上的带相位符号。第三节表明，即使对全部固定几何分支逐一控制剩余次数，仍需额外的全局加权关系。\(h=3\) 的排除及一般两种情形仍未闭合。
