# 被迫坐标素的重数与其他素上的圆分互反

设 \(p\ge5\) 是素数，\(a^p+b^p+c^p=0\) 为假想本原第二情形反例，\(p\mid c\)。设奇素 \(q\) 满足 \(p\Vert q-1,\ q\mid c,\ q\mid a+b\)，记 \(n=v_q(c)\)。原线性因子给 \(a+c,\ b+c,\ p(a+b)\) 都是有符号整数 \(p\) 次幂。在 \(q=mp+1,\ p\nmid m\) 且 \(\mathbf F_q^\times\) 中的两个 \(p\) 次幂不能相加为 \(-1\) 时，原方程与 Furtwängler 定理给出上述两项整除。[坐标素定理第 4 节](FERMAT_THIRD_OBSTRUCTION_AT_COORDINATE_PRIMES.md)

## 1. 任意正重数在当地均可提升

**引理。** 对每个 \(n\ge1\)、每个 \(e\in\mathbf Z_q^\times\)，令 \(c=q^ne,\ a=1\)，则在 \(\mathbf Z_q\) 有唯一 \(b\equiv-1\bmod q\) 使原方程成立。三项 \(a+c,\ b+c,\ p(a+b)\) 可同时开 \(p\) 次根，且 \(v_q(a+b)=pn\)。在中央尖点的两个根比标记可以独立取遍 \(\mu_p^2\)。

事实上 \(1+c^p\) 有落在 \(1+q\mathbf Z_q\) 的唯一 \(p\) 次根 \(1+y\)，取 \(b=-1-y\)。方程 \((1+y)^p=1+c^p\) 给 \(v_q(y)=pn\) 及 \(py/c^p\in1+q\mathbf Z_q\)。前两项分别约化为 \(1,-1\)，第三项除以 \((-c)^p\) 得 \(py/c^p\)。Hensel 引理给三个根。固定 \(M^p=a+c\) 的一根后，\(T^p=-(b+c)\) 与 \(N^p=p(a+b)\) 的根可以分别乘任一 \(p\) 次单位根，故 \(T/M,\ Na/(-Mc)\) 的两个剩余标记独立可选。在此局部三元组，\(V=a^{2p}+a^pb^p+b^{2p}=1+c^p+c^{2p}\) 是主单位；六方向的三个 \(j^2+jl+l^2\) 与三个 \(i^2-jl\) 均约化为一，同样可同时开根。

这可在有限个互异的此类 \(q\) 上同时实现任意重数，并添加任一给定的 \(p\) 进深度 \(H\ge3\)。在 \(p\) 取 \(c=p^H\) 并仍令 \((1+y)^p=1+c^p\)，用 \(p\) 进单位对数得 \(v_p(y)=pH-1\)。展开得 \(py/c^p\in1+p^2\mathbf Z_p\)，两侧单位除去符号也在 \(1+p^2\mathbf Z_p\)；三项均可开根。对这些局部解及根逐坐标用中国剩余定理，在任意要求的有限精度有整数同时满足所有同余，并可令 \(a=1\)。这里得到的是局部解和任意精度的同余解。

## 2. 齐次圆分值上的精确字符等式

置 \(K=\mathbf Q(\zeta_p)\)，\(C_p=\prod_{h=1}^{p-1}(1-\zeta_p^h)^{h^2}\)，\(J=K(\sqrt[p]{C_p})\)。在 \(K^\times/K^{\times p}\) 中 \(\delta_h[C_p]=h^{-2}[C_p]\)，其中 \(\delta_h\zeta_p=\zeta_p^h\)。对 \(\ell\ne p\) 及 \(z\) 为模 \(\ell\) 的本原 \(p\) 次根，用 \(\zeta_p\mapsto z\) 标记素 \(P_{\ell,z}\)，定义 \(\lambda_\ell(z)\in\mathbf F_p\) 为该处算术 Frobenius 在 \(\sqrt[p]{C_p}\) 上的乘子 \(\zeta_p^{\lambda_\ell(z)}\) 的指数。它由一个有限域幂给出，
\[
 z^{\lambda_\ell(z)}
       =\left(\prod_{h=1}^{p-1}(1-z^h)^{h^2}\right)^{(\ell-1)/p}
          \quad\bmod\ell .
\]
因 \(C_p\) 是 \(\ell\) 进单位，\(J/K\) 在 \(\ell\) 不分歧。若 \(\lambda_q\) 在某一标记非零，则所有标记皆非零：\(C_p(z^h)\) 的剩余幂与 \(C_p(z)^{h^{-2}}\) 相同，再换对数底给 \(\lambda_q(z^h)=h^{-3}\lambda_q(z)\)。前述 \(p=16843,\ q=370547\) 和 \(p=2124679,\ q=135979457\) 两对均满足这个条件。[两对数值的证书](verify_third_obstruction_at_coordinate_primes.py)

**互反等式（本稿推导）。** 取互素非零整数 \(A,B\)，\(p\nmid B\)，令 \(k\ne0,\ p^2\mid k\)，\(d=\gcd(kA,B)>0,\ X=kA/d,\ Y=B/d\)。则对齐次圆分整数 \(F_k=\Phi_p(X,Y)\)，有
\[
       \sum_{\ell\mid F_k}v_\ell(F_k)\lambda_\ell(Y/X)=0
                    \quad\text{于 }\mathbf F_p .                    \tag{1}
\]
如 \(X=Y\) 则 \(\Phi_p(X,Y)=pY^{p-1}\)，但此处 \(p\mid X,\ p\nmid Y\)，所以不会发生。每颗 \(\ell\mid F_k\) 都满足 \(\ell\equiv1\bmod p\)。

证明。取 \(\alpha=X\zeta_p-Y\)，其绝对范数为 \(F_k\)。在 \(p\) 的唯一上素 \(\pi\) 处，\(\alpha/(-Y)\in1+p^2\mathcal O_{K_\pi}\)，用对数和指数可开 \(p\) 次根。\(C_p\) 与有理数 \(-Y\) 的 \(p\) 次 Hilbert 符号为一。事实上若该符号为 \(s\in\mu_p\)，由 \(\delta_h\) 协变性对每个 \(h\) 有 \(s^{h^{-2}}=s^h\)，取 \(h^3\ne1\) 即得。因此 \(p\) 处的局部 Artin 贡献为零，\(p\) 也不除 \(F_k\)。在 \(\ell\mid F_k\) 处，由互素性知 \(X,Y\) 均为单位。若 \(X=Y\bmod\ell\) 将有 \(\ell=p\)，故 \(Y/X\) 的阶恰为 \(p\)。\(\alpha\) 只在标记 \(\zeta_p\mapsto Y/X\) 的上素有正赋值，赋值就是 \(v_\ell(F_k)\)。其余有限处的局部贡献为零。主理想的全局互反给 (1)。

## 3. 从辅助素以外的实际素读出重数

假设 \(\lambda_q\ne0\)。先取 \((A,B)=(a,-b)\)。固定 \(r\in\mu_p(\mathbf F_q)\setminus\{1\}\)。对各整数 \(j\ge0\)，仅按 \(p,q,r,j\) 预选一个正整数 \(k_j\)，使
\[
 p^2\mid k_j,\qquad k_j=r\bmod q,\qquad v_q(k_j^p-1)=pj+1.
\]
存在性由 \(r\) 的 Hensel 提升取得：在其精确根的模 \(q^{pj+1}\) 同余类中挑一个模下一幂不同的提升，再与模 \(p^2\) 的条件联立。记 \(F_{k_j}\) 如上，并以 \(F_{k_j}\) 其余素因子计算
\[
 H_j=\sum_{\ell\mid F_{k_j},\ \ell\ne q}
             v_\ell(F_{k_j})\lambda_\ell(B/(k_jA)).
\]
在求和项中，当 \(k_j A,B\) 共同被 \(\ell\) 整除时，所写有理数先按 \(d\) 约分，再取剩余。

**定理（本稿推导）。** 这族只在 \(q\) 以外求得的字符和满足
\[
        H_j=\begin{cases}
             -\lambda_q(r^{-1}),&j<n,\\
             0,&j\ge n .
             \end{cases}                                              \tag{2}
\]
因此首个 \(H_j=0\) 的指标恰为 \(n\)。证明是 \(B/A=1\bmod q\)，且
\[
 (k_j a)^p-(-b)^p=(k_j^p-1)a^p-c^p .
\]
右侧两项的 \(q\) 赋值分别为 \(pj+1,pn\)，绝不相等。又 \(q\nmid d(k_j a+b)\)。故 \(v_q(F_{k_j})=\min(pj+1,pn)\)，其模 \(p\) 值正是 \(j<n\) 的指示函数。代入 (1) 即得。

也可直接用一组原侧根读 \(n\bmod p\)。取 \(M^p=a+c,\ T^p=-(b+c)\)，它们互素；公共素将使 \(a\equiv b\equiv-c\) 并由原式推出该素整除三者。\(M,T\) 都是 \(q\) 进单位，且
\[
             v_q(M^p-T^p)=v_q(a+b+2c)=n .
\]
对 \((A,B)=(M,T)\)，选 \(p^2\mid k,\ v_q(k^p-1)>n\)，并使 \(z=T/(kM)\bmod q\) 不是一。\(T/M\bmod q\in\mu_p\)，故预备两个模 \(q\) 不同的单位根，总有一种标记可用。此时
\[
       n=-\lambda_q(z)^{-1}
           \sum_{\ell\mid F_k,\ \ell\ne q}v_\ell(F_k)\lambda_\ell(T/(kM))
                  \pmod p .                                          \tag{3}
\]
因为 \(v_q((kM)^p-T^p)=n\)，而 \(q\nmid kM-T\)。从而用侧根时，外部字符和为零与 \(p\mid n\) 等价。

式 (2) 在 \(j=0\) 恒给非零值。这迫使 \(\Phi_p(k_0a/d,-b/d)\) 中实际出现一颗 \(\ell\ne q\)，其重数未被 \(p\) 整除且 \(C_p\) 在标记上非 \(p\) 次剩余，即使 \(p\mid n\) 仍成立。对任何事先指定的有限素集 \(S\) 还可使此 \(\ell\) 避开 \(S\)：在原 \(k_0\) 的同余条件上，对于 \(t\in S\setminus\{p,q\}\)，若 \(t\nmid b\) 则加 \(k_0\equiv0\bmod t\)，若 \(t\mid b\) 则加 \(k_0\equiv1\bmod t\)。互素性使相应的原始圆分值在 \(t\) 为单位。如此可取到无穷多不同的 \(\ell\)，它们分别整除这族实际整数。若将 \(abc(a+b)(a+c)(b+c)\) 的所有素也加入排除集，这些 \(\ell\) 还同时满足
\[
 u^p=k_0^p-1,\qquad
 \frac{1+u}{u-k_0z},\quad\frac{p(1-k_0z)}{u-k_0z}
                \in(\mathbf F_\ell^\times)^p ,
 \qquad u=c/a,\quad z=-b/(k_0a).
\]
第一式来自原费马方程；后两项分别是 \((a+c)/(b+c)\)、\(p(a+b)/(b+c)\) 的约化。这里变化的是斜率 \(k_0\) 和对应的圆分值。

## 4. 两条未移位的原侧根及其公共素因子

改变共同符号取 \(c=-Z<0\)，并设 \(H=v_p(Z)\ge3\)。令 \(D=Z/N\)，其中 \(N^p=p(a+b)>0\)。两数 \(D,N\) 是 \(Z\) 的互素整数因子，且 \(p\nmid D\)，由线性因子与圆分余因子的逐素赋值即得。[中央根分解与两个原标记](FERMAT_CENTRAL_ROOT_PRIMES_IN_ALL_CUSP_DIRECTIONS.md) 置
\[
      F_1=\Phi_p(M,T),\qquad F_2=\Phi_p(MD,a).
\]
两对输入均互素，因为 \(M^p=a-Z,\ D\mid Z,\ (a,Z)=1\)。这里第一对的互素性见第 3 节。对于 \(s\ne p,\ s\mid N\)，记 \(\alpha_s=T/M,\ \beta_s=a/(MD)\bmod s\)；二者均为 \(p\) 次单位根。若 \(s\) 为奇素，则
\[
 v_s(M^p-T^p)=v_s((MD)^p-a^p)=v_s N .
\]
第一式在上节已证。对第二式，用 \(D^p=\Phi_p(a,-b)/p\) 与 \(v_s(a+b)=p\,v_s N\)，得 \(D^p\equiv a^{p-1}\bmod s^{p v_s N}\)，故 \(a^p-(MD)^p\equiv Z a^{p-1}\bmod s^{p v_s N}\)。

两对输入 \((X,Y)=(M,T),(MD,a)\) 满足 \(v_p(X-Y)=H-1\)。事实上在 \(p\) 处 \(v_p(a+b)=pH-1\)，同样将 \(-b\) 换为 \(a\)，再除以 \(p\)，得到 \(D^p\equiv a^{p-1}\bmod p^{pH-2}\)。故两对 \(p\) 次幂之差赋值均为 \(H\)。两数都是单位且模 \(p\) 相等，提升指数公式给出原断言。于是 \(\alpha=X\zeta_p-Y\) 除以 \(X(\zeta_p-1)\) 后属于 \(1+\pi^{(p-1)(H-1)-1}\mathcal O_{K_\pi}\)，\(\pi=\zeta_p-1\)。这个深度严格大于 \(p\)，故商可开 \(p\) 次根。全局上 \(C_p,\zeta_p-1\) 在 \(p\) 外均为单位，且 \(J/K\) 在这些素上不分歧，故 Hilbert 符号乘积公式给 \((C_p,\zeta_p-1)_\pi=1\)。有理因子 \(X\) 也由第 2 节的权计算消去。因此式 (1) 对 \(F_1,F_2\) **直接成立**，和式略去 \(p\)。

特别地，若 \(\alpha_q\ne1\)，在式 (3) 中可直接用 \(F_1\) 并以 \(\alpha_q\) 标记；若 \(\beta_q\ne1\)，可用 \(F_2\) 并以 \(\beta_q\) 标记。在至少一个标记非平凡时，因而能用固定的原侧根整数及 \(q\) 外的字符读出 \(n\bmod p\)。两个标记均为一时，第 1 节的局部提升仍成立。

**共同支撑定理（本稿推导）。** 对
\[
 R_p=\left|\operatorname{Res}_y
      \big(2p(1+y)^p-y,\ 2p(1-y)^p-2p+y\big)\right|
\]
有 \(R_p\ne0\)，且精确地
\[
   \gcd(F_1,F_2)
     =p\!\!\prod_{\substack{s\mid N,\ s\ne p\\ \alpha_s\ne1,\ \beta_s\ne1}}
           s^{v_s N}\cdot E,\qquad (E,pZ)=1,\quad E\mid R_p.      \tag{4}
\]
证明。在 \(p\) 两个圆分值的赋值各为一。对 \(s\mid N,\ s\ne p\)，非平凡标记使对应线性因子为单位，故圆分因子取到上面算出的完整赋值。平凡标记使相应圆分因子约化为 \(pY^{p-1}\ne0\bmod s\)，这也处理 \(s=2\)。若 \(s\ne p\) 同时整除 \(Z,F_1\)，则 \(s\mid M^p-T^p=a+b-2Z\)，所以 \(s\mid N\)。

最后取 \(\ell\nmid pZ,\ \ell^e\mid\gcd(F_1,F_2)\)，有 \(\ell\ne2\)，因为两原始圆分值都是奇数。由 \(\ell^e\mid M^p-T^p\) 得 \(a+b\equiv 2Z\bmod\ell^e\)。由 \(D^p=Z^p/[p(a+b)]\) 与 \(\ell^e\mid(MD)^p-a^p\)，取 \(y=a/Z-1\)，得 \((1+y)^p=y/(2p)\bmod\ell^e\)。原方程再给 \((1-y)^p=1-y/(2p)\bmod\ell^e\)。结式的整系数 Bézout 恒等式遂给 \(\ell^e\mid R_p\)。若这两式有共同复根，第一式迫使 \(|y|<2\)：在 \(|y|\ge2\) 时 \(2p(|y|-1)^p>|y|\)。进而 \(|1+y|<1\)，从而 \(\operatorname{Re} y<0\)。于是 \(|1-y|>1\) 且 \(|1-y|>|1-y/(2p)|\)，与第二式矛盾。这证明 (4)。因此两条原线中，除中央根和 \(p\) 之外，外部字符能共享的素及其较小重数受到单个显式整数限制。

## 5. 同一原线性商上必有严格更大的非分裂素

把有理数
\[
                   U=\frac{a+b+2c}{c}=2+\frac{a+b}{c}=\frac{X}{Y}
\]
写成既约式，\(Y>0\)。其分子是两个原侧幂 \(a+c,b+c\) 之和约分所得。\(v_q(U-2)=(p-1)n\)，故 \(q\nmid XY\)，\(U\equiv2\bmod q^2\)。在 \(p\) 处同理有 \(v_p(U-2)=(p-1)H-1\)。这些等式对两个中央标记的所有取值都成立。

**定理（本稿推导）。** 对表中任一 \((p,q)\)，令 \(d=\operatorname{ord}_q(2)/p\)。整数 \(\Phi_{pd}(X,Y)\) 中除了原辅助素 \(q\)，还必有一颗严格更大的素数 \(\ell\)，满足
\[
   \operatorname{ord}_\ell(U)=\operatorname{ord}_q(2)=pd,\qquad
   p\nmid v_\ell(\Phi_{pd}(X,Y)),\qquad
   \lambda_\ell(U^{-d})\ne0.                                        \tag{5}
\]
这里 \(\Phi_{pd}\) 是通常的一元圆分多项式的齐次化。\(q\) 在这一整数中的重数恰为一；此结论也适用于 \(p\mid v_q(c)\)。

| \(p\) | \(q\) | \(d\) | \(2^d\bmod q\) | \((2^{q-1}-1)/q\bmod q\) | 除 \(q\) 外的加权和 \(\bmod p\) |
|---:|---:|---:|---:|---:|---:|
|16843|370547|22|118287|225048|5124|
|2124679|135979457|32|79604129|46261624|1987996|

证明。两指数均满足 \(p\mid\mathrm{num}(B_{p-3})\)。野素计算给 \([C_p]_\pi=0\)，所以对任意互素整数 \(A,B\) 及未移位的 \(\Phi_p(A,B)\)，式 (1) 在略去 \(p\) 后成立。因 \(U\equiv2\bmod q^2\) 且表中费马商非零，\(v_q(U^{pd}-1)=1\)；这里 \(pd\mid q-1\)，商 \((q-1)/(pd)\) 素于 \(q\)。\(q\nmid pd\) 且剩余阶恰为 \(pd\)，故 \(q\) 在 \(\Phi_{pd}(X,Y)\) 中也取到重数一。[\(C_p\) 的野素判据，原稿第 6、8 节](FERMAT_SECOND_DIFFERENCE_OF_THE_THREE_ORIGINAL_FACTORS.md)

为了把其他非零贡献定位到同一个 \(pd\) 次单位根的阶，对每个 \(e\mid d\) 将 (1) 用于 \(\Phi_p(X^e,Y^e)\)。若 \(\ell\ne p\) 是其素因子，则 \(\operatorname{ord}_\ell(U)=p h\)，其中 \(h\mid e\)。由于 \(e\le32<p\) 且 \(\ell\equiv1\bmod p\)，故 \(\ell\nmid e\)，唯一贡献的圆分因子为 \(\Phi_{ph}(X,Y)\)，两处重数相同。标记 \(U^{-e}=(U^{-h})^{e/h}\) 使该处的字符为 \((e/h)^{-3}\lambda_\ell(U^{-h})\)。记 \(S_h\) 为所有阶恰为 \(ph\) 的 \(\ell\) 所给 \(v_\ell(\Phi_{ph}(X,Y))\lambda_\ell(U^{-h})\) 之和。于是乘回 \(e^3\) 给
\[
                           \sum_{h\mid e} h^3 S_h=0 .
\]
对 \(e\mid d\) 逐级减去真因子得到 \(S_d=0\)。因此除 \(q\) 外的和等于 \(-\lambda_q(2^{-d})\)，正是表中最后一列。至少一颗其他素贡献非零。第一行 \(\ell\equiv1\bmod370546\)，除 \(q\) 本身外只能更大。第二行 \(\ell\equiv1\bmod67989728\)；唯一小于 \(q\) 的正素数候选 \(67989729\) 可被三整除。因此 (5) 成立。若这颗 \(\ell\) 还整除 \(c\)，则它必须整除 \(a+b\)：否则 \(U\) 在 \(\ell\) 有极点；进而 \(U\equiv2\bmod\ell\)，所以 \(\ell\mid\Phi_{pd}(2,1)\)。这个附加整除发生与否由实际整数解决定。

若 \(\ell\nmid\Phi_{pd}(2,1)\)，则 \(\ell\nmid c(a+b)\)。此分支还须通过一组仅由 \(p,d\) 决定的方程。取 \(\xi=U\bmod\ell,\ w=\xi-2\ne0,\ t=a/c\bmod\ell\)。有
\[
 \operatorname{ord}_\ell(\xi)=pd,\quad
 t^p+(w-t)^p+1=0,\qquad
 \frac{1+t}{pw},\ \frac{1+w-t}{pw}\in(\mathbf F_\ell^\times)^p .
\]
后两项是侧和与中央项 \(p(a+b)\) 的比。它们非零，因为 \(t=-1\) 或 \(w-t=-1\) 代入原方程都会给 \(\xi=1\)。反之，满足这些条件的 \(t,\xi\) 经缩放取 \(c=1/(pw),\ a=ct,\ b=c(w-t)\)，便给出模 \(\ell\) 的费马等式与三个线性幂条件，且 \(p(a+b)=1\)。这说明要把严格增素继续留在 \(c\) 的支撑内，还须控制所列实际剩余方程，或处理固定整数 \(\Phi_{pd}(2,1)\) 的素因子。

一般地，对 \(p\ge7,\ m=(q-1)/p\)，若 \(\lambda_q\ne0,\ 2^m\ne1\bmod q,\ q^2\nmid2^{q-1}-1\)，无需 Bernoulli 假设，也能在固定整数 \(\Phi_p(X^{m(p-1)},Y^{m(p-1)})\) 中迫使另一颗非零字符、非 \(p\) 倍重数素。取 \(e=m(p-1)\)。\(q\) 的精确重数仍为一，因为 \(q\nmid p-1\)，\(2^e\) 的剩余阶仍为 \(p\)。在野素，\(U^e\equiv1\bmod p\)，故 \((U^e\zeta_p-1)/(\zeta_p-1)\) 属于 \(1+\pi^{p-2}\mathcal O_{K_\pi}\)。此滤过在模 \(p\) 次幂的像中只含 \(\omega^{p-2},\omega^{p-1},\omega^p\) 三个可能的权，因为从 \(\pi^{p+1}\) 起可开根。对 \(p\ge7\) 其中无 \(\omega^3\)，故与 \(\omega^{-2}\) 权的 \(C_p\) 的 Hilbert 符号为一：两权之积须为 \(\mu_p\) 的权 \(\omega\) 才可非平凡。再用第 4 节的 \((C_p,\zeta_p-1)_\pi=1\) 与有理因子的权计算，野素全部消去。由 (1) 的证明便得相应的外素。这个一般结论没有给该素与 \(q\) 的大小顺序。

还可在 \(d<p\) 时无需野素消失，保留按阶分离。将 \(S_d(U)\) 记为上述 \(S_d\)，以有理常数 \(2\) 替代 \(U\) 定义 \(S_d(2)\)。由于 \(v_p(U-2)=(p-1)H-1\)，主元 \(U^e\zeta_p-1\) 与 \(2^e\zeta_p-1\) 在野素的商是 \(p\) 次幂：后者若不是单位，\(\pi\) 赋值恰为一，而两主元之差的深度大于 \(2p\)。有理分母不贡献符号。故两条互反式的野素项相同，对差作同样的除数反演得到
\[
                            S_d(U)=S_d(2).
\]
从而只需 \(S_d(2)\ne\lambda_q(2^{-d})\)，就仍可迫使同阶且非零字符的另一颗素。以 \(p=37,q=149,d=4\) 为例，\(\Phi_{148}(2,1)=149\cdot593\cdot184481113\cdot231769777\)，总字符和 \(29\bmod37\)，在 \(149\) 的字符为 \(34\)。其余实际素上的和必为 \(32\bmod37\)，并有一颗 \(\ell>149\)。

## 6. 较大素在坐标之外的局部解

**定理（本稿推导）。** 对第 5 节两组 \((p,q,d)\)，给定任一 \(\kappa\in\mathbf F_p\) 和任一整数 \(e\ge1\)，存在正下密度的有理素 \(\ell>q,\ \ell\nmid\Phi_{pd}(2,1)\)，在 \(\mathbf Z_\ell\) 上有本原三元组满足费马方程及三个线性幂条件，且
\[
 \ell\nmid c(a+b),\qquad
 \operatorname{ord}_\ell(U)=pd,\qquad
 v_\ell(\Phi_{pd}(U,1))=e,\qquad \lambda_\ell(U^{-d})=\kappa.
\]
可用同一批 \(\ell\) 实现任意 \(e\)。取 \(\kappa=-\lambda_q(2^{-d})\) 且 \(e=1\)，即得能独自提供表中所需字符的当地解。结论对任何 \(p\ge5,\ p\nmid d,\ \operatorname{ord}_q2=pd,\ q^2\nmid 2^{pd}-1,\ \lambda_q\ne0\) 也成立。

取本原 \(pd\) 次根 \(\xi\)，标识 \(\zeta_p=\xi^{-d}\)，令 \(k=\mathbf Q(\xi),\ w=\xi-2\)。在 \(q\) 上取 \(\xi\mapsto2\) 的素；因为 \(q\equiv1\bmod pd\) 且 \(q\) 在 \(2^{pd}-1\) 中重数一，所以此处 \(w\) 是素元。置
\[
 f(T)=T^p+(w-T)^p+1,\qquad F=k(t),\quad f(t)=0 .
\]
首项和常数项分别为 \(pwT^{p-1}\) 与 \(1+w^p\)。反转多项式 \(T^{p-1}f(1/T)\) 的最高系数为单位，其余系数都被 \(w\) 整除，而常数 \(pw\) 的赋值恰为一。因 Eisenstein 判据，\([F:k]=p-1\)。令
\[
 h=(1+t)/(pw),\quad h'=(1+w-t)/(pw),\qquad L=F(\sqrt[p]h,\sqrt[p]{h'}).
\]
从 \(f(-1)=(1+w)^p\) 以及置换 \(t\mapsto w-t\)，得到两个完整范数
\[
             N_{F/k}(h)=N_{F/k}(h')
                            =\left(\frac{1+w}{pw}\right)^p .
\]
在 \(k\) 上 \([C_p]\ne0\)，由上面完全分裂的 \(q\) 及非零 \(\lambda_q\) 即知。若 \(C_p^A h^B(h')^D\) 在 \(F\) 为 \(p\) 次幂，取范数给 \(A(p-1)[C_p]=0\)，故 \(A=0\bmod p\)。因此 \([C_p]\) 不在开两根的限制核，\([L(\sqrt[p]{C_p}):L]=p\)。

在 \(L\) 中指定该循环扩张的 Frobenius 为乘 \(\zeta_p^\kappa\)。由切博塔廖夫定理，相应素理想的密度为 \(1/p\)；在按范数计数时，绝对剩余次数大于一的素理想密度为零。每个有理素至多有 \([L:\mathbf Q]\) 颗一次上素，所以所得有理素下密度至少 \(1/(p[L:\mathbf Q])\)，尤其至少为 \(1/(p^3(p-1)^2\varphi(d))\)。删去除 \(pq\Phi_{pd}(2,1)\)、各分母与 \(f\) 判别式范数的有限多个素。对所选一次上素，\(\xi,t,\sqrt[p]h,\sqrt[p]{h'}\) 给出第 5 节所列四项的实际剩余解，且其标记正好给 \(\kappa\)。

取 \(\xi\) 在 \(\mathbf Q_\ell\) 的精确单位根提升 \(\widehat\xi\)。把 \(U\) 指定为 \(\widehat\xi+\ell^e\)，用 \(U-2\) 替换 \(f\) 的参数 \(w\)。刚选的 \(t\) 为模 \(\ell\) 单根，故由 Hensel 引理可提升。两个非零侧根也可提升。置 \(c=1/[p(U-2)],\ a=ct,\ b=c(U-2-t)\)，便有原方程及三个线性幂，\(p(a+b)=1\)。\(\Phi_{pd}(T,1)\) 在 \(\widehat\xi\) 单根给出准确重数 \(e\)。

在较小的 \(p=7,q=29,d=4\) 上可直接看到这个现象。取 \(\ell=2521,\ \xi=650,\ t=675\)。\(\xi\) 的阶为 \(28\)，\(\xi^{-4}=2022\)，相应字符为 \(3\bmod7\)。剩余两根 \(h^{1/7},(h')^{1/7}\) 可取 \(213,83\)；上述简单根提升在 \(e=1,2,3\) 的整系数复算中分别给出准确重数。[局部提升复算](verify_forced_coordinate_prime_reciprocity.py)

## 7. 独立有限算例

可取 \(p=5,q=11,A=1,B=1+11^5\) 单独检验 (1) 和 (2) 的赋值切换。这个整数输入满足 \(v_{11}(A^5-B^5)=5\) 及 \(B/A=1\bmod11\)。它检验两个恒等式中用到的输入条件。对 \(k=125,79435250\)，分别有 \(v_{11}(k^5-1)=1,6\)，且两斜率模 \(11\) 均为 \(4\)。原始 \(\Phi_5(kA/d,B/d)\) 为
\[
\begin{array}{c|l|c}
 k&\text{完整素因子分解}&\text{除 }11\text{ 外的字符和}\bmod5\\ \hline
125&11\cdot101\cdot428531\cdot1414182287801&4\\
79435250&11^5\cdot211\cdot3671\cdot145991\cdot3948311\cdot34677421&0 .
\end{array}
\]
两行在 \(11\) 的同一标记给 \(\lambda_{11}=1\)。复算程序用试除证明表中因子的素性，逐项验证字符；另在 \(p=5,7,37\) 检验重数 \(1,p,p+1\) 的局部提升。为核对 (4)，以整系数 Sylvester 矩阵求得
\[
 R_5=2^{11}5^{10}\,1987\cdot7079,\qquad
 R_7=2^{15}7^{14}\,11^2\cdot19717\cdot111683683 .
\]
两者均没有 \(1\bmod p\) 的素因子，而式 (4) 中 \(E\) 的素因子必为 \(1\bmod p\)，故这两个指数均有 \(E=1\)。[整数及局部复算](verify_forced_coordinate_prime_reciprocity.py)

原解的存在因此给出 (2)、(3) 中具体的外部互反条件。要证明 \(p\nmid v_q(c)\)，尚需独立证明 (3) 的右侧非零。式 (2) 已迫使的非零项对应移位后的整数，在原三元组中没有产生严格变小的新解。
