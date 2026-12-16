# 第二情形原高因子真相位处的外部余因子

设 \(p\ge5\) 为素，\(a^p+b^p+c^p=0\) 为本原非零整数点，\(p\mid c\)。以下命题均在这个假设下推导。令
\[
 m^p=a+c,\qquad v^p=b+c,\qquad n^p=p(a+b),\qquad -c=nR,
 \qquad h=v_p(c)\ge3,\quad R>0,\quad (n,R)=1.
\]
写 \(|n|=p^hABD\)。对 \(\ell^w\parallel n,\ \ell\ne p\)，记 \(\varepsilon=-v/m,\ \rho=R/m^{p-1}\bmod\ell\)，二者均有 \(p\) 次幂为一。给 \(A\) 分配 \(\varepsilon=\rho=1\) 的完整素幂，给 \(B\) 分配 \(\varepsilon=1,\rho\ne1\) 的完整素幂，其余分给 \(D\)。令 \(N/D=p(m+v)/n\) 为既约分数，\(\gamma=(N,2)\)，
\[
 X=N/\gamma,\quad Y=-2D/\gamma,\quad x=X/Y,\quad
 M=(p-1)(2p-1)/3,\quad
 P=\Phi_p(X,Y)/p=B^2W .
\]
此前已证 \(X,Y\) 互素，\(v_p(x-1)=2h-2\)，\(W\in\mathbf Z_{>0}\) 与 \(2pn\) 互素，每颗 \(q\mid W\) 上 \(x\) 的剩余阶恰为 \(p\)。本文给出直接判断 \(W\) 存在非 \(p\) 倍重数素的条件，并计算仅假设 \(P\) 成幂时真相位必须满足的圆分单位条件。【本稿推导】[原整数分解、相位及二次接触，§§1–2](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

## 1. 外部余因子在三个原支撑上的值

下表以加法记 \(\mathbf Q_\ell^\times/\mathbf Q_\ell^{\times p}\) 的类。各表项都是单位类，\(\varepsilon,\rho\) 取指定剩余根的唯一单位根提升。
\[
\begin{array}{c|c}
 & [W]\\\hline
 \ell\mid A &-[Y B^2]\\
 \ell\mid B & [M(c/B)^2/(2p^2Y(\rho-1))]\\
 \ell\mid D &-[pXB^2]=-[p^{2-h}B\rho(1-\varepsilon)/(\gamma A R)] .
\end{array}                                                        \tag{1}
\]
因此表中任一读数非零，必有 \(q\mid W\)，\(p\nmid v_q(W)\)，且 \(q\) 在原 \(\ell\) 处也非 \(p\) 次剩余。这由 \([W]=\sum_{q\mid W}v_q(W)[q]\) 得出。该 \(q\) 与整件 \(2pn\) 互素。特别地，\(B\) 行即使在 \(p\nmid v_\ell(B)\) 时仍检出原真相位素集之外的见证。

**证明。** 在 \(A\) 上 \(x\equiv1\bmod\ell\)：对奇素由前稿展开直接得到，对二处，\(v_2(N+2D)\ge 2v_2(c)+\min(v_2(M),2v_2(c))\ge3\)，除以 \(\gamma\) 后仍同余。故 \(P\equiv Y^{p-1}\bmod\ell\)。在 \(D\) 上 \(Y\) 约化为零，\(P\equiv X^{p-1}/p\)。再用
\[
 X=\pm p^{1-h}(m+v)/(\gamma AB),\qquad
 [m]=[\rho]-[R]
\]
得到末行；局部单位类只需检查剩余，且负号是 \(p\) 次幂。

在 \(\ell^w\parallel B\) 上 \(\ell\ge2p+1\)，故 \(2pM\) 为单位。置 \(t=c/a\)。原高因子二次展开给
\[
 x=\rho\left(1+\frac{M}{2p^2}t^2+O(\ell^{4w})\right).
\]
因此 \(x^p-1=(M/(2p))t^2(1+O(\ell^{2w}))\)，且 \(a\) 在当地为 \(p\) 次幂，因为 \(a\equiv m^p\bmod\ell\)。设 \(C=M c^2/(2p)\)。当地主单位均为 \(p\) 次幂，故有
\[
 [x^p-1]=[C],\qquad [x-\rho]=[\rho C/p],\qquad
 [P]=[C]-[pY(\rho-1)] .                                            \tag{2}
\]
最后一式来自 \(P=Y^{p-1}(x^p-1)/(p(x-1))\)。减去 \(2[B]\) 即得 (1)。若 \(W\) 在一处非幂，则它的正整数分解确有非 \(p\) 倍重数。证毕。

## 2. 野素的整重数和二处的一种外部素

令 \(e=2h-2\)。有精确等式
\[
 v_p(B^2 W-Y^{p-1})=e .                                             \tag{3}
\]
的确，对 \(s=x-1\) 展开
\[
 \frac{(1+s)^p-1}{ps}=1+\frac{p-1}{2}s+
              \sum_{k=3}^p\frac{\binom pk}{p}s^{k-1}.
\]
在 \(v_p(s)=e\) 时，一次项赋值恰为 \(e\)，其余项严格更深，包括最后带分母 \(p\) 的一项。若 \(r=v_p(Y^{p-1}-B^2)<e\)，则 \(v_p(W-1)=r\)；若 \(v_p(Y^{p-1}-B^2)>e\)，则 \(v_p(W-1)=e\)，这里 \(v_p(0)=\infty\)。两种情形都给外部素 \(q\mid W\) 满足
\[
       v_p(q-1)+v_p(v_q(W))\le v_p(W-1).                            \tag{4}
\]
否则对每颗 \(q\) 用升指数后，\(q^{v_q(W)}\) 的乘积会比 \(W\) 更接近一。

具体写 \(B\equiv1+p\beta,\ D\equiv1+p\delta\bmod p^2\)，置 \(k=2/\gamma\)，\(Q_p(k)=(k^{p-1}-1)/p\)。因 \(Y=-kD\)，有
\[
 \delta+2\beta\not\equiv Q_p(k)\pmod p
 \quad\Longrightarrow\quad
 \exists\,q\mid W:\ q\nmid2pabc,\quad q\equiv1\bmod p,\quad q\not\equiv1\bmod p^2,
                          \quad p\nmid v_q(W).                      \tag{5}
\]
这里 \(q\nmid n\) 已由支撑分解给出。若 \(q\mid R\)，则 \(-a/b\bmod q\) 的阶为 \(p\)，且 \(-a/b=(-m/v)^p\bmod q\)，所以 \(q\equiv1\bmod p^2\)。若 \(q\mid a\)，在整数 \(p\) 次幂 \(\Phi_p(a,-c)=(-b/m)^p\) 上，野相位为零，而 \(q\mid a\) 的端点相位为二。故 \(q^{p-1}\equiv1\bmod p^2\)，再用 \(q\equiv1\bmod p\) 即得同一矛盾。交换 \(a,b\) 覆盖另一轴。(5) 无须假设 \(p\mid 2h-1\) 或 \(B\) 中任一重数对齐。[四端点定理，§1](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

若 \(p\equiv3\bmod4\) 且 \(v_2(c)=1\)，则有
\[
                         W\equiv5\pmod8.                             \tag{6}
\]
确实二处属于 \(A\)，\(v_2(M)=1\)。原展开给 \(v_2(N/D+2)=2+1=3\)，因而 \(v_2(x-1)=2\)。上列有理二项式的分母 \(p\) 在二处可逆，且线性系数为奇数，所以 \(P/Y^{p-1}\equiv5\bmod8\)。此时 \(Y\) 和 \(B\) 均奇，\(Y^{p-1},B^2\equiv1\bmod8\)。由 Jacobi 符号 \((2/W)=-1\)，存在 \(q\mid W\) 使 \((2/q)=-1\) 且 \(v_q(W)\) 为奇数。这一条控制重数的奇偶性。

对 \(p\ge11\) 的本原费马点，整体二次下降已推出偶坐标被四整除，故上式的 \(v_2(c)=1\) 分支没有实际点。这里的模八公式保留为只施加所列局部条件时的检验。[二处 Hilbert 符号的整体互反，§3](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

## 3. 仅假设 \(P\) 成幂时的真相位取向

取 \(K=\mathbf Q(\zeta_p)\)，\(\lambda_i=1-\zeta_p^i\)，\(\sigma_j(\zeta_p)=\zeta_p^j\)。在 \(K^\times/K^{\times p}\) 置
\[
 E=\frac{\lambda_1^{p-1}}p
         \prod_{i=2}^{p-1}(\lambda_{i-1}/\lambda_i)^{d_i},
                  \qquad d_i\equiv i^{-1}\pmod p .
\]
其类由实圆分单位表示。固定 \(\ell\mid B\) 的标记，使 \(\rho=\zeta_p^j\)。若 \(P\) 是整数 \(p\) 次幂，必有 \(p\mid w\)，且
\[
 [C]=-[\sigma_j E]=[pY(\rho-1)],\qquad
 [\,pY(1-\rho)\sigma_j E\,]=0
               \quad\text{于 }\mathbf Q_\ell^\times/\mathbf Q_\ell^{\times p}.       \tag{7}
\]
假如整个 \(X^p-Y^p\) 为整数 \(p\) 次幂，则 \([C]=0\)，(7) 的后两个乘法因子 \(pY(1-\rho)\) 与 \(\sigma_jE\) 在当地分别可开根。

**证明。** 权一类群为零及野一次项正规化给
\[
 [\zeta_p^{-1}\!\prod_{k=1}^{p-1}(x-\zeta_p^k)^{-2/k}]=0 .
\]
此处各指数取模 \(p\) 整数代表；适用条件是 \(p\mid X-Y\)、\(P\) 成幂及两底数互素。该全局式及所用圆分单位的推导分别见[权一主化，§1](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)及[中央正规化导数，§1](SECOND_CASE_CENTRAL_DERIVATIVE_AND_THE_REAL_CIRCULAR_UNIT.md)。在 \(j\) 标记处，将第 \(j\) 项的底依 (2) 换成 \(\rho C/p\)，其余换成 \(\rho-\zeta_p^k\)。取 \(C=1\) 的正规化乘积由所引恒等式 \(j[D_j]=-2[\sigma_jE]\) 给出；新乘数贡献 \(-2[C]/j\)。于是 (7) 第一等号成立，第二等号来自 (2)。若 \(X^p-Y^p\) 成幂，则 \([x^p-1]=0\)，再用 (2)。

设 \(z\) 为所选 \(\zeta_p\) 的剩余，\(\psi(u)=\log_z(u^{(\ell-1)/p})\)，\(\delta_\ell=(\ell-1)/p\bmod p\)。令 \(e_l=(p-1)^{-1}\sum i^{-l}\sigma_i\)，\(c_l=\psi(e_l[\lambda_1])\)。消去 \(C\) 后的 (7) 恰为一元取向检验
\[
 \psi(Y)+\frac{\delta_\ell j}{2}
           +\sum_{2\le l\le p-3,\ l\ {\rm even}}(l+1)c_lj^l=0.       \tag{8}
\]
这里 \([p]+e_0[\lambda_1]=0\) 来自 \(N(1-\zeta_p)=p\)，\([\lambda_j]-[\lambda_{-j}]=[\zeta_p^j]\) 给出一次项。其余项用 \(e_l[E]=l e_l[\lambda_1]\)。故 \(\ell\not\equiv1\bmod p^2\) 时，\(j,-j\) 至多一个通过。若所有实圆分单位在该处可开根，则 (8) 的唯一候选为 \(j=-2\psi(Y)/\delta_\ell\)；当 \(Y\) 亦可开根时，所有非零取向都失败。这仅用较小圆分值 \(P\) 的幂假设，容许 \(p(X-Y)\) 独立出现非幂素。

对任何固定有理数 \(Y\ne0\)，最后一种排除条件在 \(\ell\equiv1\bmod p\) 中出现的相对自然密度是 \((p-1)/p^{r+1+e_Y}\)，其中 \(r\) 为实圆分单位像的维数，\(e_Y\) 是 \([Y]\) 在 \(K\) 中生成的维数。实圆分单位只有非平凡偶权，\([Y]\) 属平凡权，\([\zeta_p]\) 属非平凡奇权，故三个空间为直和。在相应 Kummer 合成域上用 Chebotarev，前两块读数取零，末一维恰取非零即可。条件对标记不变。这一密度不保证 \(B\) 有素因子落入该集合；当 (1)、(5) 及 (8) 的相应检验全部通过时，一般终止分支仍待解决。[切博塔廖夫与 Kummer 配对所用的同类构造，§3](SECOND_CASE_CENTRAL_DERIVATIVE_AND_THE_REAL_CIRCULAR_UNIT.md)

## 4. 在原坐标为零的两条轴上重新求值

令
\[
 H_p=\big|\operatorname{Res}_U((1-U^p)^p-1,\;
             p^{p-1}(1+U)^p-2^p(1-U^p))\big| .
\]
第一多项式的首项系数为 \(-1\)，第二式模 \(p\) 为 \(-2^p(1-U^p)\)，两者模 \(p\) 无公共根；第二式的首项系数 \(p^{p-1}+2^p\) 亦为 \(p\) 单位。因此 \(p\nmid H_p\)，特别有 \(H_p>0\)。用 \(H_p^{(+)}\) 表示只保留 \(q\equiv1\bmod p^2\) 的完整素幂积，则
\[
                  \gcd(W,ab)\mid H_p^{(+)} .                          \tag{9}
\]
令 \(q^s\mid (W,a)\)。因 \(W\) 与 \(2pn\) 互素且 \((a,c)=1\)，可在 \(\mathbf Z/q^s\mathbf Z\) 用 \(u=v/m\) 和 \(\eta=-b/c\)。原式给 \(m^p=c,\ \eta^p=1,\ u^p=1-\eta,\ (n/m)^p=-p\eta\)。又 \(q^s\mid X^p-Y^p\)，故 \((p(m+v)/n)^p=-2^p\)。合并得到 \(p^{p-1}(1+u)^p=2^p\eta\)。于是 \(u\) 是结果式中两多项式模 \(q^s\) 的公共根，整个 \(q^s\) 整除 \(H_p\)。第 2 节已经证明这类 \(q\) 全是 \(1\bmod p^2\)。在另一条轴上交换 \(a,b\) 及 \(m,v\)，以 \(u=m/v\) 同证；两原坐标互素，故得 (9)。还可以剔除在 \(\mathbf F_q\) 内无公共根的 \(q\)，以及 \(p\) 非 \(p\) 次剩余的 \(q\)：因 \(q\equiv1\bmod p^2\)，\(\eta\) 本身可开根，再用 \((n/m)^p=-p\eta\) 即得。

令 \(\xi=\zeta_{p^2}\)，\(F=\mathbf Q(\xi)^+\)，
\[
 E_p=\big|N_{F/\mathbf Q}(p^{p-1}+2^p(1-\xi^p)/(1-\xi)^p)\big| .
\]
前稿已证 \(\gcd(R,|X^p-Y^p|)\mid E_p^{(+)}\)。由于 \(W\mid X^p-Y^p\) 且 \((W,n)=1\)，(9) 给
\[
                \gcd(W,abc)\mid H_p^{(+)} E_p^{(+)}.                  \tag{10}
\]
两端均保留实际重数。[中央轴上的固定范数界，§5](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

还可用 (1) 排除 (10) 的全部可能支撑。取任意一组 \(\ell\mid ABD,\ \ell\equiv1\bmod p\)，记各处剩余读数为向量 \(\Psi\)。令 \(S_p\) 为 \(H_p^{(+)} E_p^{(+)}\) 的所有素因子，删去整除 \(2pn\) 的素。于是
\[
 \Psi(W)\notin\left\langle\Psi(q):q\in S_p\right\rangle_{\mathbf F_p}
 \quad\Longrightarrow\quad
 \exists\,q\mid W:\ q\nmid2pabc,\quad p\nmid v_q(W).
\]
事实上以线性泛函消去右侧空间并在 \(\Psi(W)\) 上取非零值，整数分解里至少一项仍在此泛函下非零。这个检验直接使用各原高因子处的单位值，包括已经在 \(B\) 出现非 \(p\) 倍重数的情形。

## 5. 保持原幂差的线性因子不变的两次求值

记 \(d=X-Y\ne0\)，\(\operatorname{rad}_{p'}(t)\) 为 \(t\) 的不同非野素因子之积。置
\[
 s=2p B^3\operatorname{rad}_{p'}(D|d|),\quad
 X_t=X+ts,\quad Y_t=Y+ts,\quad
 P_t=\Phi_p(X_t,Y_t)/p,\quad W_t=P_t/B^2 .
\]
对每一个 \(t\in\mathbf Z\)，\((X_t,Y_t)=1\)，\(X_t-Y_t=d\)，而且 \(W_t\in\mathbf Z_{>0}\) 与 \(2pn\) 互素。对 \(t=0,1\) 中的至少一个，有
\[
 \boxed{\quad \exists q\mid W_t:\quad q\nmid2pabc,\quad
   \operatorname{ord}_q(X_t/Y_t)=p,\quad v_p(q-1)=1,
                              \quad p\nmid v_q(W_t).\quad}            \tag{11}
\]
在 \(t=0,\ldots,p-1\) 中，恰有 \(p-1\) 个满足 \(v_p(W_t-1)=1\)，全部给出 (11)。

**证明。** \(d\) 的每颗素因子都整除 \(s\)，从而保留两底数的互素性。原 \(A\) 中的素整除 \(d\)，在两底数上仍有相同非零剩余；\(D\) 中的素仍只除 \(Y_t\)。对 \(\ell^w\parallel B\)，有 \(v_\ell(s)\ge3w>2w\)，故整系数多项式 \(\Phi_p(X_t,Y_t)\) 的原赋值 \(2w\) 精确保持。二处保留两底数的奇偶性。野处保留 \(v_p(X_t/Y_t-1)=e\)。这些赋值给出关于 \(W_t\) 的断言；非零底数及 \(X_t\ne\pm Y_t\) 也由互素性和 \(p^e\mid d\ne0\) 得到。

如 (3)，\(W_t\equiv (Y+ts)^{p-1}/B^2\bmod p^2\)。因 \(v_p(s)=1\)，展开一次项即知：随 \(t\bmod p\) 变化，\(W_t\bmod p^2\) 恰遍历所有 \(1+p\mathbf F_p\)。每个非一值都由 (4) 的分解给出 \(v_p(q-1)=1,\ p\nmid v_q(W_t)\) 的 \(q\)；互素性及圆分值给剩余阶恰为 \(p\)。第 2 节对原 \(a,b,R\) 的端点结论排除 \(q\mid abc\)。证毕。

还可在允许全部整数平移时避开任何给定的有限素集：只需处理其中 \(q\equiv1\bmod p,\ q\not\equiv1\bmod p^2\) 的素。若 \(q\mid s\)，它要么整除 \(2pn\)，要么整除 \(d\)；两者均不能整除 \(W_t\)。否则 \(q\nmid d\)，分式 \((X+ts)/(Y+ts)\) 在 \(\mathbf P^1(\mathbf F_q)\) 给出单射的分式线性变换。至多 \(p-1\) 个 \(t\bmod q\) 使其值为非平凡 \(p\) 次根。每个 \(q\ge2p+1\) 均可避开这些类，再以中国剩余定理同时选 \(t\) 的模 \(p\) 类令 \(v_p(W_t-1)=1\)。这给出随平移出现的无穷多不同外部见证。它们未必出现在同一对底数上。

原候选的线性因子 \(p(X_t-Y_t)=pd\) 始终相同。若 \((\max(|X|,|Y|)+s)^{p-1}<R\)，则 \(P_0,P_1<R\)，因为 \(\Phi_p(U,V)\le p\max(|U|,|V|)^{p-1}\)。一般 \(s\) 可能很大。即使两次求值都较小，(11) 所证也是其中至少一个圆分值有外部非幂素；它没有迫使 \(t=0\) 下降，也没有排除起始整数点。

复算在 \(p=5,\ell=211\) 给出 (8) 的两种地方单位读数。取最小底产生的 \(z\)，对 \(Y=-1\) 全部相位失败，对 \(Y=-2\) 仅 \(j=4\) 通过。这些是局部取值，未将它们当作整数反例。另检验了 1176 组局部费马根、384 组野处取值、1962 个有限域取向，以及 (9) 在三个指数下的整系数 Bézout 恒等式。[复算程序](verify_second_case_external_cofactor_at_the_true_high_phase.py)
