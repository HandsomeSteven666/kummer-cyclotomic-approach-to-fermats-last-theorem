# 第一情形配对分子的互反公式与底数三的第四位

第 8、9 节的野符号在任意阶的闭式以及五、八、十、十二、二十四阶的进一步结果见[费马商多项式与圆分层类数](FIRST_CASE_FERMAT_QUOTIENT_POLYNOMIAL.md)。

设 \(a^p+b^p+c^p=0\) 是本原第一情形整数解，\(p\ge5\)。沿用[配对公式 (14)–(21)](FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md#将配对代回原三元组)。记 \(U=a+b=x_k^p,\ W=a+c=x_j^p,\ b+c=x_i^p,\ a=-x_iR_a\)，其余循环取值。令
\[
 K=\mathbb Q(\zeta_p),\quad\lambda=1-\zeta_p,\quad
 \beta_a=W+\zeta_p U,\quad A_a=a^2-bc=dM_a,\quad J_a=bW^2+cU^2 .
\]
对与 \((\beta_a)\) 互素的非零有理数 \(n\)，写 \(\chi_a(n)=(n/(\beta_a))_p\)。式 (15) 给出的另一分支的加权符号即 \(\chi_a(-J_a/A_a)\)。取 Hilbert 符号的顺序使 \((u,\pi)\) 在驯处为 \(u\) 的剩余幂符号。本页所有分解均保留素因子重数。

对真正的第一情形整数三元组，第 8 节证明 \(\chi_a(p)=\chi_a(A_a)=1\)，所以配对字符完全落在 \(L_a\) 上。第 2、3 节的显式野值与公共分母公式因此转化为原坐标必须满足的同余。第 9 节给出三阶、四阶、六阶剩余轨道上的虚二次域判据。

## 1. 消去原坐标的支撑

令 \(\epsilon_a=1\) 当 \(a\) 偶，否则为零。整数
\[
 L_a=\left|\frac{J_a}{4^{\epsilon_a}x_i}\right|
\]
大于一，且与 \(2abcA_aN_{K/\mathbb Q}\beta_a\) 互素。更有
\[
 \chi_a(-J_a/A_a)=\frac{\chi_a(L_a)}{\chi_a(d)\chi_a(M_a)} .       \tag{1}
\]

先证整数断言。置 \(X=(x_ix_jx_k)^p\)，有 \(J_a=X-a(b-c)^2\)。在奇素 \(\ell\mid x_i\) 上，\(v_\ell(a)=v_\ell(x_i)\) 且 \(b-c\) 为单位，所以 \(v_\ell(J_a)=v_\ell(x_i)\)。若 \(a\) 偶，\(b,c\) 奇，\(2^p\mid b+c\)，故 \(v_2(b-c)=1\)，给 \(v_2(J_a)=v_2(x_i)+2\)。若 \(a\) 奇，\(J_a\) 奇。在其余 \(\ell\mid abc\) 处直接约化：\(\ell\mid a\) 时 \(J_a\equiv bc(b+c)\)，\(\ell\mid b\) 或 \(c\) 时分别为 \(ca^2,ba^2\)。在奇素 \(\ell\mid A_a\) 上，\(bW^2=cU^2\)，故 \(J_a=2cU^2\ne0\bmod\ell\)。与 \(N\beta_a\) 的互素性见式 (15)。

为证大小，可同时变号使最大绝对值坐标为 \(-C\)。若 \(a=-C\)，则 \(J_a\ge b+c=|x_i|^p\)。若 \(a,b>0,\ c=-C\)，有 \(a+b>C>C-a\)，故 \(|J_a|=C(a+b)^2-b(C-a)^2>(C-b)(a+b)^2\ge|x_i|^p\)。交换 \(b,c\) 包含另一种情形。前稿式 (1) 已给 \(|x_i|>1\)，故 \(L_a>1\)。

对任一有理素 \(\ell\ne p\)，及在 \(\ell\) 上处处为单位的 \(B\in K^\times\)，记
\[
 P_\ell(B)=\prod_{\mathfrak l\mid\ell}(B/\mathfrak l)_p .
\]
有理单位的 \(P_\ell\) 为一：复共轭置换素理想并将符号取逆。写 \(q_p(z)=(z^{p-1}-1)/p\bmod p\)，其中 \(z\) 为 \(p\) 单位。由剩余次数 \(f=\operatorname{ord}_p(\ell)\) 得 \(P_\ell(\zeta_p)=\zeta_p^{q_p(\ell)}\)，因为 \((p-1)(\ell^f-1)/f\equiv\ell^{p-1}-1\bmod p^2\)。对 \(B=1\pm\zeta_p\)，复共轭给 \(\overline B=\pm\zeta_p^{-1} B\)（符号不影响 \(p\) 次幂类），故 \(P_\ell(B)^2=P_\ell(\zeta_p)\)。

前稿的权重一定理给每颗 \(\ell\mid abc\) 都有 \(q_p(\ell)=0\)，所以 \(\ell\) 本身在 \(\mathbb Q_p\) 中是 \(p\) 次幂。若 \(\ell\mid x_i\)，则 \(W/U=-1\bmod\ell\)，\(P_\ell(\beta_a)=P_\ell(1-\zeta_p)=1\)。若 \(\ell\mid x_j\) 或 \(x_k\)，则 \(\beta_a\) 分别约化成 \(\zeta_p U\) 或 \(W\)，仍给一。对 \((\ell,\beta_a)\) 用全局互反即得 \(\chi_a(\ell)=1\)，对每颗整除三个侧根之一的素数均成立。唯一的偶坐标与相应侧根具有相同的二赋值，故 \(\chi_a(2)=1\)。乘起来得到 (1)。

## 2. 将野项化为有限的有理整数计算

设 \(h_a=U/(W+U)\in\mathbb Z_p^\times\)。在第一情形中 \(W+U\equiv a\bmod p\)，并且它与 \(U\) 都是 \(\mathbb Q_p\) 中的 \(p\) 次幂，见前稿式 (7) 的证明。取 \(1\le m<p,\ m\equiv h_a\bmod p\)。置
\[
 E_p(m)=(1-m)^p+m^p,\qquad
 B_p(m)=\left(\frac{p}{(1-m+m\zeta_p)}\right)_p
          \zeta_p^{(m^p-m)/p}.
\]
前一因子可由 \(E_p(m)\) 的有理素因子计算：每颗 \(\ell\mid E_p(m)\) 只用 \(\zeta_p=1-1/m\bmod\ell\) 的次数一素，指数为 \(v_\ell(E_p(m))\)。这来自范数 \(N(1-m+m\zeta_p)=E_p(m)\)；\(m\) 与 \(E_p(m)\) 互素且 \(p\nmid E_p(m)\)。

写 \(v=v_p(n),\ n_0=n/p^v\)。则
\[
 \chi_a(n)=
 B_p(m)^v\,\zeta_p^{-m q_p(n_0)}
 \prod_{\substack{\ell\ne p\\v_\ell(n)\ne0}}
       P_\ell(\beta_a)^{v_\ell(n)} .                               \tag{2}
\]
特别地，\(p\mid J_a\) 或 \(p\mid d\) 时仍可使用同一公式。证明如下。驯处的乘积公式仅留下野符号 \((\beta_a,n)_\lambda\) 与所列因子。先记录一个也适用于后文二次底域的局部计算。令 \(E/\mathbb Q_p\) 不分歧，剩余域为 \(k\)，在 \(E(\zeta_p)\) 取同一 \(\lambda\)。对 \(h\) 为单位、\(v_0\) 为整元素，有
\[
 (1-\lambda h,1+pv_0)_p
       =\zeta_p^{\operatorname{Tr}_{k/\mathbb F_p}(\bar h\bar v_0)}. \tag{3}
\]
事实上，对 \(X=\lambda h,\ Y=pv_0\)，由 \(1-X(1+Y)=(1-X)(1-XY/(1-X))\) 和两次 Steinberg 关系知，左边为 \((X(1+Y),1-XY/(1-X))_p\)。后一符号的第二项为 \(1+\lambda^p hv_0\bmod\lambda^{p+1}\)，因为 \(p/\lambda^{p-1}\equiv-1\bmod\lambda\)。对 \(D=1+\lambda^p t\)，令 \(\sqrt[p]D=1+\lambda Z\)，约化方程为 \(Z^p-Z=\bar t\)，根为单根，故在不分歧扩张中提升。算术 Frobenius 将 \(Z\) 的剩余平移 \(\operatorname{Tr}(\bar t)\)，于是 \((D,\lambda)=\zeta_p^{-\operatorname{Tr}(\bar t)}\)，与单位的符号为一。这也处理 \(\bar t=0\)。取逆即得 (3)。[局部互反的 Frobenius 约定](https://kskedlaya.org/cft/sec_localrecip.html)

去掉 \(n_0\) 的 Teichmüller 因子，它是 \(1+pv_0\)，\(\bar v_0=-q_p(n_0)\)。由 \(\beta_a=(W+U)(1-h_a\lambda)\) 和 (3) 得 (2) 的 \(p\) 单位部分。对 \(n=p\)，有
\[
 \frac{1-h_a\lambda}{1-m\lambda}
  \equiv 1+\frac{h_a-m}{p}\lambda^p \pmod{\lambda^{p+1}}.
\]
上面的不分歧计算与 \(v_\lambda(p)=p-1\) 给该商与 \(p\) 的符号为 \(\zeta_p^{(h_a-m)/p}\)。因 \(h_a\) 是 \(p\) 次幂，\(h_a\equiv m^p\bmod p^2\)。对 \((1-m+m\zeta_p,p)\) 再用一次全局互反，其野值正是 \(B_p(m)\) 中的第一因子。由此得到全式。

## 3. 三个公共分母的共同驯项

对循环取向的三组 \(\beta_a,\beta_b,\beta_c\)，除去 (2) 的野项后，\(d\) 上三个字符的值相同。若 \(\ell\mid d,\ \ell\ne3,p\)，前稿式 (16) 的证明给 \(s=a+b+c=0\bmod\ell\)，且三坐标按比例 \(1,r,r^2\) 排列，\(r\) 是本原三次根。因此三组 \(W/U\) 在模 \(\ell\) 取同一个本原三次根。若 \(3\mid d\)，三组 \(W/U\) 均为一。若 \(p\mid d\)，前稿式 (18) 给 \(v_p(d)\ge3\)，三组 \(W/U\) 模 \(p^2\) 也取同一个三次根，因而 \(B_p(m)\) 相同。于是，写 \(d_0=d/p^{v_p(d)}\)，有消元式
\[
 \frac{\chi_a(d)}{\chi_b(d)}
       =\zeta_p^{-(\bar h_a-\bar h_b)q_p(d_0)} .                    \tag{4}
\]

共同驯项本身也能求出。写 \(d'=d/(3^{v_3(d)}p^{v_p(d)})\)，取 \(E=\mathbb Q(\omega)\)，\(\omega\) 为本原三次根。在其欧几里得整数环中取理想 \((d',W-\omega U)\) 的任一生成元 \(\delta\)（\(d'=1\) 时取一）。对 \(\ell^w\parallel d'\)，前稿已经证明 \(W/U\bmod\ell^w\) 是本原三次根。故该理想取对应的一颗素和全部重数，\(|N\delta|=d'\)。在每个 \(\nu\mid p\) 的剩余域 \(k_\nu\) 定义
\[
 Q_\nu(\delta)=\frac{\delta^{|k_\nu|-1}-1}{p}\bmod\nu .
\]
则
\[
 \prod_{\ell\mid d'}P_\ell(\beta_a)^{v_\ell(d')}
  =\zeta_p^{\sum_{\nu\mid p}\operatorname{Tr}_{k_\nu/\mathbb F_p}
        ((1+\bar\omega)^{-1}Q_\nu(\delta))}.                       \tag{5}
\]
证明是在 \(E(\zeta_p)\) 中对 \((\omega+\zeta_p,\delta)\) 用乘积公式。第一项是全局单位，因为 \(\omega/\zeta_p\) 为 \(3p\) 阶根且 \(\Phi_{3p}(-1)=1\)。\(d'\) 上选定的 \(E\) 素是次数一，其上诸素对应 \(K\) 中全部 \(\ell\) 上素，逐项给出左端。除 \(p\) 外的其它处无贡献。最后 \(\omega+\zeta_p=(1+\omega)(1-\lambda/(1+\omega))\)，第一因子是六次单位根。将 \(\delta\) 除以其 Teichmüller 部分得到 \(1+pv_0\)，其中 \(\bar v_0=-Q_\nu(\delta)\)。应用 (3)，取野项之逆即得 (5)。改变生成元只乘一个六次单位根，对 \(Q_\nu\) 无影响。素数三若出现，其独立贡献为 \(\zeta_p^{v_3(d)q_p(3)/2}\)。
算式 (5) 实际只须在 \(\mathbb Z[\omega]/p^2\) 做一次乘方。令 \(f=1\) 当 \(p\equiv1\bmod3\)，否则 \(f=2\)。若 \((\delta^{p^f-1}-1)/p=A+B\omega\bmod p\)，则 (5) 的指数为 \(A+B\)。这是因为 \((1+\omega)^{-1}=-\omega\)，且二次代数的迹将 \(-\omega(A+B\omega)\) 送到 \(A+B\)，在分裂素处这个迹正是两个分量之和。

## 4. 指数素数能否出现在分子中

设 \(w_i\) 为原坐标的 Teichmüller 提升，\(T=w_a+w_b+w_c\)，\(e_i=(R_i-1)/p^2\bmod p^2\) 为前稿式 (4) 的加权符号。若 \(p\mid L_a\)，则
\[
 p\equiv1\bmod6,\qquad p^4\mid 3^{p-1}-1,\qquad
 -w_a^{-1}\sum_i w_i e_i\equiv(3^{p-1}-1)/p^4\bmod p^2 .           \tag{6}
\]
特别地，只要 \(v_p(3^{p-1}-1)<4\)，就能对所有三个配对分子在 (2) 中删去 \(B_p(m)^v\)。反过来，单凭底数三的高整除性不足以判定 \(p\mid L_a\)；充要条件是 \(b/c\bmod p\) 的阶恰为六。

事实上 \(s=a+b+c\equiv0\bmod p\)，故 \(J_a\equiv b^3+c^3\equiv(b+c)(b^2-bc+c^2)\bmod p\)，且 \(b+c\not\equiv0\)。写 \(\theta=w_b/w_c\)，在该分支它是本原六次根，有 \((1+\theta)^2=3\theta\)。以 \(\langle u\rangle=u/\omega_p(u)\) 表示主单位部分。由 \(w_a=-w_c\omega_p(1+\theta)\) 及 \(\langle1+\theta\rangle^2=\langle3\rangle\)，有精确恒等式
\[
 T=w_c(1+\theta)\bigl(1-(3^{p-1})^{-1/(2(p-1))}\bigr).
\]
所以 \(v_p(T)=v_p(3^{p-1}-1)\)。前稿式 (3) 给 \(p^4\mid T\)，展开后一式再用前稿式 (4) 即得 (6)。当该赋值恰为四，至少一个原余因子支撑上的普通 \(p\) 次符号非平凡。对于 \(p>7\)，至多一个 \(L_i\) 被 \(p\) 整除：若 \(a^2=3bc,\ b^2=3ca\bmod p\)，则 \((a/b)^3=1\)。非平凡三次根与 \(a+b+c=0\) 给 \(a^2=bc\)，冲突；若 \(a=b\)，则 \(c=-2a\) 迫使 \(p=7\)。所以至少两个 \(L_i\) 各有一颗 \(p\) 外的素数，与三个原坐标均互素。

还能读出 \(J_a\) 的前三位可能非零的数字。记 \(r=b/c=\theta(1+\varepsilon),\ \sigma=s/c\)。前稿式 (3) 的证明给 \(a_i\equiv w_i\bmod p^3\)，故 \(\varepsilon,\sigma\in p^3\mathbb Z_p\)，且 \(p\sigma\equiv(p-1)T/c\bmod p^7\)。用 \(R_b^p=b^{p-1}/(1-s/b)\) 及对应的 \(R_c\) 等式，有
\[
 p\log(R_b/R_c)\equiv(p-1)\varepsilon-\theta\sigma\bmod p^6 .
\]
另一方面 \(J_a/c^3=r^3+1-2(r^2+1)\sigma+(1+r)\sigma^2\equiv-3\varepsilon-2\theta\sigma\bmod p^6\)。消去两个变量得到
\[
 (p-1)J_a/c^3\equiv
 -3p\log(R_b/R_c)
 -\frac{(2p+1)(2\theta-1)}{2p}(3^{p-1}-1)\pmod{p^6}.             \tag{7}
\]
这里 \(\sigma\equiv(1+\theta)(3^{p-1}-1)/(2p)\bmod p^6\)，由刚才的 \(T\) 公式及 \(w_c/c\equiv1\bmod p^3\) 得出。特别地 \(p\mid J_a\) 自动加强为 \(p^3\mid J_a\)。

## 5. 剩余分子的定向素支

若 \(\ell^w\parallel L_a,\ \ell\ne p\)，令 \(u=W/U\bmod\ell^w\)。此处 \(\ell\) 为奇数，\(a,b,c,U,W\) 都是单位。分子等式给 \(c=-bu^2\)。由 \(u(a+b)=a+c\) 有 \(a(1-u)=bu(1+u)\)，故模 \(\ell\) 的 \(u\ne1,-1\)。又 \(1+u^2=(1-u)U/b\) 为单位。归一化 \(U=1\)（即三坐标同除 \(U\)），实际剩余及约束为
\[
 \frac{(a,b,c)}{U}
 =\frac{(u(1+u),\,1-u,\,-u^2(1-u))}{1+u^2},\qquad
 F_p(u)=u^p(1+u)^p-(u^{2p}-1)(1-u)^p=0 ,
\]
\[
 u,\quad v(u)=\frac{(1-u)^2(1+u)}{1+u^2}
          \quad\text{在模 }\ell^w\text{ 的单位群中均为 }p\text{ 次幂}. \tag{8}
\]
在这些素上 (2) 的剩余贡献正是 \(P_\ell(u+\zeta_p)^w\)。固定多项式 \(F_p(X)/(X+1)\) 首一且在 \(-\zeta_p\) 处的值为 \(-\lambda^{p-1}\)，故其任何根 \(\alpha\) 对应的 \(\alpha+\zeta_p\) 都是 \(p\) 外单位。式 (8) 同时保存了根的选择和幂条件。

下面给出三个 \(q_p(\ell)=0\) 的局部例子。表内 \(\nu\) 为固定的 \(\zeta_p\bmod\ell\)。\(\ell\) 在 \(K\) 完全分裂，但 \(P_\ell\) 需在**全部** \(\ell\) 上素处相乘，每处均将结果换回同一个 \(\zeta_p\)。其在表内嵌入的值为
\(\prod_{j=1}^{p-1}(u+\nu^j)^{((\ell-1)/p)[j^{-1}]}\bmod\ell\)。

| \(p\) | \(\ell\) | \(u\) | \(\nu\) | \(P_\ell(u+\zeta_p)\) 的约化 |
|---|---|---|---|---|
| 5 | 3001 | 2180 | 1998 | 1998 |
| 7 | 146021 | 63902 | 117972 | 86363 |
| 11 | 694783 | 456751 | 388314 | 681822 |

三根均为简单根，均满足 (8)。对任意 \(w\ge1\) 可取 \(j_0=\ell^w,\ U=1\)，以
\[
 (a,b,c)=\frac{(u^2+u-j_0,\ 1-u+j_0,\ u^3-u^2+j_0)}{1+u^2}
\]
代入费马等式。所得分子在 \(j_0=0\) 处正是 \(F_p\)，所以由简单根提升可在 \(\mathbb Z_\ell\) 解出 \(u\)。三对和仍是单位 \(p\) 次幂，且 \(J_a=j_0\)。选 \(w=1\) 时三例均给非平凡的单素贡献，(2) 中该素单独作为 \(n=\ell\) 时野项为一。这样，未消去的分子支撑即使保留一处费马等式、三组线性幂及指定重数，也能给出非零值。还须约束同一整数点在**不同素**上所选根及其重数，或从其它全局关系控制这些值的乘积。
## 6. 在整数侧根上取出剩余分子的完整重数

置 \(H(X)=F_p(X)/(X+1)\)，\(D(X)=(X^{2p-1}+1)/(X+1)\)，以及
\[
 N_a=U^{3p-1}H(W/U),\qquad V_a=U^{2p-2}D(W/U),\qquad
 \iota=\mathbf1_{p\mid L_a}.
\]
这些都是用 \(U=x_k^p,W=x_j^p\) 得到的有理整数。\(H\) 首一、常数为一，且 \(W/U\ne\pm1\)（侧根互素且绝对值都大于一），故 \(N_a\ne0\)。有
\[
 p^\iota L_a\mid N_a,\qquad
 \gcd\!\left(L_a,\frac{N_a}{p^\iota L_a}\right)=\gcd(L_a,V_a)
 \ \mid\ |\operatorname{Res}(H,D)|,\qquad \operatorname{Res}(H,D)\ne0. \tag{9}
\]
因此在结式以外的素上，整个 \(L_a\) 的重数在这个侧根整数中精确出现；指数素数若出现，须先除去明示的一个 \(p\)。

为证此式，在 \(\ell^w\parallel L_a\) 上令 \(u=W/U,\ j=J_a/U^3\)，包括 \(\ell=p\)。上述归一化给精确的有理恒等式
\[
 {\cal F}(u,j)=(u^2+u-j)^p+(1-u+j)^p+(u^3-u^2+j)^p=0 .
\]
记 \(A=u^2+u,\ B=1-u,\ C=u^3-u^2\)。在这些素上它们与 \(1+u,1+u^2\) 都是单位。当 \(\ell=p\) 时仍然成立，因为此时 \(u\bmod p=b/c\bmod p\) 为本原六次根。按 \(j\) 展开，常数项为 \(F_p(u)\)，一次系数为 \(pI,\ I=-A^{p-1}+B^{p-1}+C^{p-1}\)。在模 \(\ell^w\) 下 \(A^p+B^p+C^p=0\)，故
\[
 AI\equiv(A+B)B^{p-1}+(A+C)C^{p-1}
 =(1+u^2)B^{p-1}(1+u^{2p-1}) \pmod{\ell^w}.
\]
对 \(\ell\ne p\)，取 \(F_p(u)/j\bmod\ell^w\)，即给
\(\min(w,v_\ell(N_a)-w)=\min(w,v_\ell(D(u)))\)。若 \(p\mid L_a\)，模 \(p\) 有 \(1+u^{2p-1}=1+u\ne0\)，所以 \(I\) 为单位。所有二次至 \(p-1\) 次项的系数被 \(p\) 整除，最后的 \(j^p\) 的赋值大于 \(w+1\)，故 \(v_p(N_a)=w+1\)，且 \(p\nmid V_a\)。剩下的整除性由结式的 Bézout 恒等式给出，因 \(\ell\nmid U\)。

若两多项式在特征零有公共根，则该根为 \(u=-\xi\)，其中 \(\xi\) 是阶整除 \(2p-1\) 的非平凡奇阶单位根。在二上素处 \(\xi\) 约化后保留全部奇数阶。又 \(F_p(X)\bmod2=(1+X)^p(X^{2p}+X^p+1)\)，所以该阶必为三（因 \(\gcd(p,2p-1)=1\)）。于是 \(p\equiv2\bmod3\)，\(u\) 为本原六次根。置 \(\alpha=2u-1\)，则 \(A=\alpha,\ B=u^{-1},\ C=-u,\ \alpha^2=-3\)。直接算出 \(F_p(u)=\alpha\bigl((-3)^{(p-1)/2}+1\bigr)\ne0\)，矛盾。

例外重数确会在局部出现。取 \(p=5,\ell=19,\ u\equiv15\bmod19\)，或 \(p=7,\ell=521,\ u\equiv100\bmod521\)。两处都有 \(\gcd(p,\ell-1)=1\)，所以三个单位线性和都可开 \(p\) 次方。用第 5 节的简单根提升取 \(j=\ell^w\)，当 \(w=1,2,3\) 时，两例皆有 \(v_\ell(H(u))=w+1,\ v_\ell(D(u))=1\)。这说明式 (9) 中保留的公因子在局部整数等式下确可非平凡。

## 7. 六阶分支的局部逆命题

固定 \(p\equiv1\bmod6\) 和 \(\theta\in\mathbb Z_p\) 的一个本原六次根，记 \(t=v_p(3^{p-1}-1)\)。归一化 \(a+b=1\)，记 \(u=a+c,\ j=J_a\)。在 \(u\equiv\theta\bmod p\) 的邻域：

1. \(j=0\) 的费马等式有 \(p\) 进解，当且仅当 \(t\ge2\)。这时 \(u_*\) 唯一，\(v_p(u_*-\theta)=t-1\)。它同时满足三对和均为 \(p\) 次幂，当且仅当 \(t\ge3\)。
2. 若 \(t\ge4\)，则对**任意** \(j\in p^3\mathbb Z_p\) 均可唯一解出 \(u\equiv\theta\bmod p\)。三组线性和都可开 \(p\) 次方，各原坐标与其 Teichmüller 代表模 \(p^3\) 相等，且三个原余因子全为 \(1\bmod p^2\)。反之，在这个局部剩余类中，满足费马等式、三个线性幂和三个 \(R_i\equiv1\bmod p^2\) 的单位三元组必有 \(t\ge4\)。

证明使用第 6 节的 \({\cal F}\)。因 \((\theta+\theta^2,1-\theta,\theta^3-\theta^2)=(2\theta-1,\theta^{-1},-\theta)\)，
\[
 {\cal F}(\theta,0)=(2\theta-1)((-3)^{(p-1)/2}-1).
\]
这里 \((-3)^{(p-1)/2}\equiv1\bmod p\)，因 \(2\theta-1\) 是单位且平方为 \(-3\)，故右边赋值恰为 \(t\)。对于 \(j\in p^3\mathbb Z_p\)，有 \({\cal F}(\theta,j)-{\cal F}(\theta,0)\in p^4\mathbb Z_p\)。三个底数均为单位，故 \({\cal F}_u(\theta,j)/p\equiv (2\theta+1)-1+(3\theta^2-2\theta)=3\theta^2\bmod p\)。代 \(u=\theta+pZ\)，则
\[
 \big({\cal F}(\theta+pZ,j)-{\cal F}(\theta,j)\big)/p^2
       \equiv 3\theta^2 Z\bmod p
\]
为整系数多项式的系数同余：各个 \(p\) 次幂的二次及更高项在分子内均被 \(p^3\) 整除。因此归一化后的差是 \(\mathbb Z_p\) 的保距离双射，逐位 Hensel 提升给存在、唯一及所述赋值。

若 \(j=0\)，侧根条件含 \(u_*\in\mathbb Q_p^{\times p}\)，这恰要求 \(u_*\equiv\theta\bmod p^2\)。此时第三个线性和 \(v(u_*)\equiv v(\theta)=-(1+\theta)\bmod p^2\)，也可开 \(p\) 次方，因为 \(\langle1+\theta\rangle^2=\langle3\rangle\)。若 \(t\ge4,\ j\in p^3\mathbb Z_p\)，则解满足 \(u=\theta\bmod p^3\)。第 5 节的坐标依次模 \(p^3\) 等于 \(1+\theta,-\theta,-1\)。这三数及三对和的单位部分均模 \(p^3\) 等于对应 Teichmüller 代表（\(1+\theta\) 的主单位部分深度为 \(t\)）。取线性和的 \(p\) 次根损失一位精度，而模 \(p\) 的费马等式使 \(x_i\equiv-a_i\bmod p\)，故 \(R_i=-a_i/x_i\equiv1\bmod p^2\)。反向用前稿式 (3) 的局部代数推导，此处取 \(k=2,r=1\)，即得 \(p^4\mid T\)，由第 4 节给 \(t\ge4\)。

例如素数 \(1006003\) 满足 \(p\equiv1\bmod6,\ t=2\)。脚本对这一具体指数用模幂验证存在唯一的 \(j=0\) 近根且它不能开 \(p\) 次方。第二条是对满足 \(t\ge4\) 的素数的条件定理。它说明在这种情况下，即使加上原余因子的初始同余，分子在 \(p\) 处的重数仍可任意指定为至少三。整三元组另受式 (1)、(8)、(9) 的全局约束。

[互反方向、公共因子转移、六阶展开与分子重数的精确复核](verify_first_case_paired_reciprocity.py)

## 8. 用原费马理想消去整个分母

对真实三元组有
\[
 \boxed{\quad\chi_a(p)=1,\qquad
  \chi_a(\ell)=1\ \ (\ell\mid sA_a),\qquad
  \chi_a(-J_a/A_a)=\chi_a(L_a).\quad}                              \tag{10}
\]
这里每颗素均可分别消去。特别地，式 (2) 的 \(B_p(m)=1\) 对同一原解三个方向的 \(m=\bar h_a,\bar h_b,\bar h_c\) 全都必要。

证明。取 \(\gamma=b+\zeta_p c\)，则 \((\gamma)\) 是 \(p\) 次理想幂，这是第一情形互素的圆分分解。它在 \(\lambda\) 上是单位。精确等式
\[
 \beta_a+\gamma=s(1+\zeta_p)
\]
与 \(s\in p^3\mathbb Z_p\) 给出 \(-\beta_a/\gamma\) 在 \(K_\lambda\) 中是 \(p\) 次幂：对这个主单位取对数，除以 \(p\) 后仍处在指数的收敛域。又 \(-1\) 是 \(p\) 次幂。于是两者与任意 \(n\) 的野符号相同。对 \((\gamma,p)\) 用乘积公式，\(p\) 外可能有贡献的只有 \(\gamma\) 的赋值，而这些赋值全为 \(p\) 的倍数。故 \((\beta_a,p)_\lambda=1\)，由 (2) 即得 \(\chi_a(p)=1\)。

若 \(\ell\ne p\) 整除 \(s\)，则 \(\ell\nmid R_a\)，因为 \(\ell\mid R_a\) 会给 \(a=0,\ s=x_i^p\ne0\bmod\ell\)。故 \(\gamma,\beta_a\) 在此处为单位，且 \(\beta_a\equiv-\gamma\bmod\ell\)。对 \((-\beta_a/\gamma,\ell)\) 用互反，\(\ell\) 处及野项均为一，而 \((\gamma)\) 的指数被 \(p\) 整除，于是 \(\chi_a(\ell)=1\)。

由前稿式 (16)，余下只须处理 \(\ell\mid M_a\)。此时 \(W/U=a/b\bmod\ell\)，所以
\[
 \beta_a\equiv(U/b)(a+\zeta_p b)\pmod\ell .
\]
有理单位 \(U/b\) 的 \(P_\ell\) 为一。在 \(p\) 处 \(\ell\equiv1\bmod p^2\) 本身是 \(p\) 次幂，而 \((a+\zeta_p b)\) 又是 \(p\) 次理想幂。对 \((a+\zeta_p b,\ell)\) 用互反即得 \(P_\ell(\beta_a)=1\)。用 (2) 证完 (10)。

还有一条对剩余分子的限制。在 \(\ell\mid L_a,\ \ell\ne p\) 处记 \(u=W/U\)。因为 \(c/b=-u^2\bmod\ell\)，
\[
 P_\ell(u+\zeta_p)\,P_\ell(u-\zeta_p)
     =\zeta_p^{2b\,q_p(\ell)/(b+c)}.                                \tag{11}
\]
这里的指数比值在 \(\mathbb F_p\) 中取。事实上 \((u+\zeta_p)(u-\zeta_p)\equiv-(c+\zeta_p^2 b)/b\bmod\ell\)。对原因子 \(c+\zeta_p b\) 和有理单位 \(\ell\) 用互反，因其理想是 \(p\) 次幂，由 (3) 得 \(P_\ell(c+\zeta_p b)=\zeta_p^{b\,q_p(\ell)/(b+c)}\)。自同构 \(\zeta_p\mapsto\zeta_p^2\) 将全部 \(\ell\) 上素置换，并使符号平方，故得 (11)。同理，在 \(\ell\mid L_a\) 上，另外两个原圆分因子的聚合值也分别由原坐标的一次比值与 \(q_p(\ell)\) 确定。第 5 节表内三个局部例子的原圆分因子读值不全符合这些全局条件。

增加这三项必要条件后，单个分子支仍可能非平凡。例如 \(p=5,\ell=158551,\nu=38912,\ u=117329\)，式 (8) 的简单根及两个幂条件均成立。\(q_p(\ell)=0\)，用第 5 节的直接乘积计算，\(P_\ell(a+\zeta b),P_\ell(b+\zeta c),P_\ell(c+\zeta a)\) 全为一，\(P_\ell(u+\zeta)=46571\ne1\bmod\ell\)。式 (11) 使负号那一项恰为其逆。例子只用来区分这些必要条件的强弱。

## 9. 三阶、四阶、六阶坐标比的二次域判据

对真实第一情形整数点，Gunderson 小阶引理同时排除这里三种阶。因此下列条件可作较弱输入的算术对照；回用于式 (2)、(9)–(10) 时，可直接取 \(p\nmid d,\ p\nmid L_i\)。[原文复核与符号换算](FIRST_CASE_CYCLIC_CUBIC_UNITS.md#1-六次单位根例外的范围)

设 \(b/c\bmod p\) 的阶 \(n\) 为 \(3,4,6\) 之一。取 \(E=\mathbb Q(i)\) 当 \(n=4\)，另两种取 \(E=\mathbb Q(\sqrt{-3})\)。\(p\) 在 \(E\) 中分裂；取 \((p)=(\pi)(\bar\pi)\)，\(N\pi=p\)，记 \(\tau=\pi+\bar\pi\)。则
\[
 \boxed{\quad \bar\pi^{p-1}\equiv1\bmod \pi^2,\qquad
          \tau^{p+1}-\tau^2+p\equiv0\bmod p^2.\quad}               \tag{12}
\]
两条同余等价。它们适用于这些剩余轨道上的任一潜在第一情形反例。三阶正对应 \(p\mid d\)，六阶对应 \(p\mid L_a\)。四阶还要求 \(p^4\mid2^{p-1}-1\)，因为对本原四次 Teichmüller 根 \(\theta=w_b/w_c\) 有 \((1+\theta)^2=2\theta\)，第 4 节的 \(T\) 论证逐式适用。

证明。取 \(E\) 中的 \(n\) 次根 \(k\)，使它在 \(\nu=(\pi)\) 的剩余为 \(b/c\)。在该完备化 \(E_\nu=\mathbb Q_p\) 中 \(u=W/U\) 是一个 \(p\) 次幂，且 \(u\bmod p=b/c\)，故 \(u\equiv k\bmod p^2\)。由此 \((u+\zeta_p)/(k+\zeta_p)\) 是局部 \(p\) 次幂。由 (10)、\(U=x_k^p\) 得 \(g=k+\zeta_p\) 在 \(\nu\) 上的唯一 \(E(\zeta_p)\) 素处满足 \((g,p)_\nu=1\)。\(g\) 是全局单位，因为 \(-\zeta_p/k\) 的阶含 \(p\) 和另一个素因子。对 \((g,\pi)\) 用全局互反，只有 \(p\) 上两处可能贡献，故
\[
 1=(g,p)_\nu=(g,\bar\pi)_\nu/(g,\pi)_{\bar\nu}
   =\zeta_p^{( (1+\bar k)^{-1}-(1+k)^{-1})\,q_p(\bar\pi_\nu)} .
\]
最后一步用 (3)，两个局部域与 \(\mathbb Q_p\) 的辨认使 \(\pi_{\bar\nu}=\bar\pi_\nu\)。因子 \(1+k\) 在每个这样的局部域中是有理 \(p\) 进数；两项均为有理 \(p\) 进数的 Hilbert 符号为一，由 \({\rm Gal}(K_\lambda/\mathbb Q_p)\) 等变性即可得。又 \(\bar k=k^{-1}\ne k\bmod\nu\)，故系数非零，得到 (12) 首式。由于 \(\bar\pi_\nu=\tau-p/\bar\pi_\nu\equiv\tau-p/\tau\bmod p^2\)，取 \(p-1\) 次幂得第二式。两个二次整数环均为主理想环，换生成元只影响根单位，首式不变。

对 Eisenstein 情形，脚本独立枚举 \(p\le10^6,\ p\equiv1\bmod3\) 的全部 39231 个素数。以 \(p=A^2-AB+B^2,\ A>2B>0,\ \tau=2A-B\) 计算，只有 \(13,181,2521,76543,489061\) 通过 (12)。对高斯情形，全部 39175 个 \(p\equiv1\bmod4\) 的素数中仅 \(29789\) 通过。六个素数的 \(q_p(2)\) 全非零，均由第一情形的底数二条件排除。两份例外名单也与 [Stokes 表 1](https://arxiv.org/pdf/2207.07804#page=1) 的相应范围相符。这个计算核对的是 (12) 的筛选能力；已有更大范围的第一情形指数验证。
