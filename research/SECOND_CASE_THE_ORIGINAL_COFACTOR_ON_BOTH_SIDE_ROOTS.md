# 原余因子在两条侧边上的同一整除式与三阶接触

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 为本原非零整数点，\(p\mid c\)。采用带符号整数根及既约分数
\[
 m^p=a+c,\qquad v^p=b+c,\qquad n^p=p(a+b),\qquad n\mid c,
 \qquad N/D=p(m+v)/n,\quad D>0,\quad (N,D)=1 .
\]
原分解还给 \(m\mid b,\ v\mid a\)，\(m,v,n\) 两两互素。令 \(\gamma=(N,2),\ X=N/\gamma,\ Y=-2D/\gamma,\ x=X/Y,\ d=X-Y\ne0\)。已证 \(p\mid d\)。写
\[
 P=\Phi_p(X,Y)/p=B^2W,\qquad B\mid n,\qquad W>0,\quad(W,2pn)=1.
\]
其中 \(B\) 收集 \(n\) 中两个原高因子相位分别为一、非一的完整素幂。[定义及原整数赋值](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md) · [中央各组的余因子读数及平移结果](SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md)

## 1. 一个整除式同时在两条侧边求值【本稿推导】

置 \(f=p^{p-1}-2^p>0\)。在原对 \((X,Y)\) 上有
\[
 \boxed{\qquad |mv|\ \mid\ 2^pX^p-p^{p-1}Y^p
             =2^p p B^2 Wd-fY^p .\qquad}                            \tag{1}
\]
为证，由 \(x=-p(m+v)/(2n)\) 得
\[
 2^p X^p-p^{p-1}Y^p
 =-p^{p-1}Y^p\frac{(m+v)^p+a+b}{a+b}.
\]
分母与 \(mv\) 互素。模 \(m\) 时，分子中的 \((m+v)^p+a+b\) 同余于 \(v^p+a+b=2b+(a+c)\equiv0\)，模 \(v\) 同理。这同时包括可能的二因子。第二个等号用 \(X^p-Y^p=pB^2 Wd\)。

对每颗 \(\ell\mid mv,\ \ell\nmid2pf\)，\(Y,d,B\) 均为当地单位。前两者的结论分别来自 \(D\mid n\) 及 (1)。在 \(\mathbf Q_\ell^\times/\mathbf Q_\ell^{\times p}\) 写加法类，有
\[
       [W]=[f/(pB^2d)],\qquad [X^p-Y^p]=[f].                         \tag{2}
\]
这是因为 (1) 的单位同余给出同一幂类。第一项非零便在实际 \(W\) 中给一颗 \(q\) 使 \(p\nmid v_q(W)\) 且 \(q\) 在 \(\ell\) 处非 \(p\) 次剩余；\(q\nmid2pn\)。第二项非零直接排除原对的幂差下降。此处没有改变 \(X\) 或 \(Y\)。另外
\[
                  \gcd(W,|mv|)\mid f^{(+)} ,                         \tag{3}
\]
其中只保留 \(q\equiv1\bmod p^2\) 的完整素幂。确实共同素避开 \(2pnY\)，逐素取两整数的最小重数，(1) 给其整除 \(f\)。又 \(q\mid W\) 使 \(x\bmod q\) 的阶为 \(p\)，而 \(q\mid mv\mid ab\) 给 \(q^{p-1}\equiv1\bmod p^2\)，故 \(q\equiv1\bmod p^2\)。后一步使用[原侧坐标的端点同余](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md#1-高圆分层的四个端点)。

实际可作检验的整数比 \(|mv|\) 大。对实根 \(\alpha^p=p\)，置
\[
 L=N^p+p^{p-1}D^p=
 N_{\mathbf Q(\alpha)/\mathbf Q}(N+D\alpha^{p-1}).
\]
因 \(n/(pD)\) 为与 \(mv\) 互素的整数，且
\[
 (m+v)^p+a+b=(n/(pD))^p L ,
\]
必有 \(mv\mid L\)。又 \(L=D^p(f-2^p(x^p-1))\) 且 \((D,W)=1\)，因此
\[
 \gcd(|L|,W)=\gcd(f,W),\qquad
 \gcd(|mv|,f)=\gcd(|mv|,W)\gcd(|mv|,d).                             \tag{3a}
\]
第二式在每颗奇素处由 (1)、\((mv,pBY)=1\) 在奇部成立以及 \((W,d)=1\) 得出。若 \(mv\) 偶，则 \(n,m+v,N\) 都奇，\(Y\) 偶且 \(d\) 奇，两边二部仍同为一。\(L\ne0\)，否则 \((-N/D)^p=p^{p-1}\) 与野赋值不符。对每颗 \(\ell\mid L,\ \ell\nmid2pf\)，必有 \(\ell\nmid YdB\)：\(D\) 与 \(L\) 互素，\(x^p\equiv p^{p-1}/2^p\not\equiv1\) 同时排除 \(\ell\mid d\) 与 \(\ell\mid B\)。故 (2) 原封不动适用于这整个范数的素因子。每颗这样的 \(\ell\) 上 \((-N/D)^p=p^{p-1}\) 还给 \(p\) 是 \(p\) 次剩余。

## 2. 真侧边剩余与例外素的准确重数【本稿推导】

固定奇素 \(\ell^w\parallel m\)。令 \(z=m/v,\ k=-b/(mv^{p-1})\)，并用 \(\varepsilon,\rho\) 表示 \(-n/v,k\bmod\ell\)。它们都是 \(p\) 的 \(p\) 次根，因为 \(v^p\equiv c,\ n^p\equiv-pc\bmod\ell\)，且 \((-b/m)^p=(a^p+c^p)/(a+c)\equiv pc^{p-1}\bmod\ell\)。对 \(\ell^w\parallel v\)，交换 \((m,b)\) 与 \((v,a)\) 使用同一公式。此处的两种标记属于侧边。

若 \(\ell\nmid f\)，由 \(x\equiv p/(2\varepsilon)\) 与 (1)，在同一当地幂类中还有不含 \(d\) 的读数
\[
 [W]=\left[\frac{2f}{pYB^2(\varepsilon^{p-1}-2)}\right].             \tag{4}
\]
的确 \(x-1=(p-2\varepsilon)/(2\varepsilon)=(\varepsilon^{p-1}-2)/2\) 在剩余域成立，且 \(P=Y^{p-1}(x^p-1)/(p(x-1))\)。在单位上 \([Y^{p-1}]=-[Y]\)，即得 (4)。

若 \(\ell\mid f\)，令 \(e=v_\ell(f)\)。这时 \(\ell\mid W\) 当且仅当 \(\varepsilon\ne p/2\bmod\ell\)，因为 \(x^p\equiv1\) 且 \(P/Y^{p-1}\equiv1\) 在 \(x\equiv1\) 时成立。假定 \(\varepsilon\ne p/2\)。由 (3)，\(\ell\equiv1\bmod p^2\)，故 \(\ell\ge2p^2+1\) 且 \(e<(p-1)/2\)。令
\[
        j=\begin{cases}1,&\rho\ne p/2\bmod\ell,\\
                         3,&\rho=p/2\bmod\ell.\end{cases}
\]
则
\[
     e\ne jw\quad\Longrightarrow\quad
              v_\ell(W)=\min(e,jw)\in\{1,\ldots,p-1\}.              \tag{5}
\]
所以 \(W\) 成幂迫使 \(e=jw\)。即使相等，单位 \(z/\ell^w\) 仍须落在至多 \(j\) 个确定的模 \(\ell^{p-e}\) 剩余类之一。

**证明。** 将 \(a/v^p=z^p-1-kz,\ b/v^p=-kz,\ c/v^p=1+kz\) 代入原方程，得精确恒等式
\[
 k^p=\frac{(1+kz)^p-(1+kz-z^p)^p}{z^p},\qquad
 x^p=K\,\frac{(1+z)^p}{1+2kz-z^p},\qquad K=p^{p-1}/2^p .
\]
第一式右端为整系数多项式。以同一字母 \(\rho\) 表示相应 \(\ell\) 进 \(p\) 次根，形式隐函数定理给唯一 \(k(z)\in\mathbf Z_\ell[[z]]\)，\(k(0)=\rho\)，在 \(z=m/v\) 时取实际 \(k\)。若 \(u=(p-1)/p\)，则
\[
 k(z)=\rho+u\rho^2z+\tfrac12u(3u-1)\rho^3z^2+O(z^3),
\]
由 \(k=\rho(1+kz)^u+O(z^p)\) 展开。取
\[
 G(z)=(K-1)(1+z)^p+
                 \big((1+z)^p-(1+2k(z)z-z^p)\big).
\]
有 \(x^p-1=G(z)/(1+2kz-z^p)\)。第二括号一次系数为 \(p-2\rho\)。若 \(\rho\ne p/2\bmod\ell\)，此为单位。若 \(\rho=p/2\bmod\ell\)，则因 \((p/2)^p-p=p f/2^p\) 及简单根，\(v_\ell(\rho-p/2)=e\)。此时第一、二次系数均被 \(\ell^e\) 整除，因为二次系数是 \(\binom p2-2u\rho^2\)。三次系数模 \(\ell\) 恰为
\[
             \binom p3-u(3u-1)(p/2)^3
                      =-p(p-1)(2p-1)/24 ,
\]
在 \(\ell\ge2p^2+1\) 时为单位。因此代入 \(v_\ell(z)=w\) 后，常数项赋值 \(e\)，第 \(j\) 项赋值 \(jw\)，低于 \(j\) 的正次项赋值大于 \(e\)，高于 \(j\) 的项赋值大于 \(jw\)。分母为单位，\(\varepsilon\ne p/2\) 时 \(pB^2(x-1)\) 也是单位，证得 (5)。

若 \(e=jw\)，则 \(G(\ell^w V)/\ell^e\) 是在 \(\mathbf Z_\ell\) 上收敛的整幂级数，其约化为 \(A+H V^j\)，\(A,H\ne0\)。所有单位零点都是简单零点。Hensel 引理给出模每个 \(\ell^s\) 至多 \(j\) 个允许的单位类；对 \(v_\ell(W)\ge p\) 取 \(s=p-e\)。若要实际求这些类，可由上面的整系数隐式方程逐位求 \(k(z)\)，再作单根提升。

## 3. 两侧共用的 \(p\) 个根类完全独立【本稿推导】

置 \(E=\mathbf Q(\zeta_p,\alpha),\ \alpha^p=p\)，并令
\[
 \theta_j=(\zeta_p^j\alpha)^{p-1}-2,\qquad
 Z_j=\frac{2f}{pYB^2\theta_j}\qquad(j\in\mathbf F_p).
\]
在 \(E^\times/E^{\times p}\) 中这 \(p\) 个 \([Z_j]\) 线性无关。实际上，对每个固定非零有理数 \(c_0\)，\([c_0/\theta_j]\) 同样线性无关。其 Kummer 扩张与 \(E(\mu_{p^s})/E\) 对所有 \(s\ge1\) 无交。

先有 \(\prod_j\theta_j=f\)，因为 \((\alpha^{p-1})^p=p^{p-1}\)。\(f\) 不是整数 \(p\) 次幂：若 \(f=t^p\)，则 \(0<t<p\) 且 \(t\equiv-2\bmod p\)，即 \(t=p-2\)。升指数给 \(v_p(t^p+2^p)=2\)，但 \(v_p(p^{p-1})=p-1\)。因此存在 \(r\mid f\) 使 \(u=v_r(f)\) 非 \(p\) 倍，且 \(r\nmid 2p\)。它不必是原点的素因子。\(E/\mathbf Q\) 仅可能在 \(p\) 分歧；在 \(r\) 上方，由于 \((p/2)^p=p\bmod r\)，\(\mathbf Q(\zeta_p)\) 各上素在 \(E\) 完全分裂。固定其中一颗底素，其在 \(E\) 的 \(p\) 颗上素中每颗有且仅有一个 \(\theta_j\) 消失：剩余 \(p\) 次根中正好一个等于 \(p/2\)。由 Galois 置换，每个 \(j\) 都出现一次，且由乘积公式消失重数恰为 \(u\)。经重排，\(c_0/\theta_j\) 在这 \(p\) 处的赋值矩阵是
\[
                 v_r(c_0)\mathbf1\mathbf1^{\mathsf T}-uI_p .
\]
模 \(p\) 可逆，因为全一矩阵的平方为零而 \(u\ne0\bmod p\)。这证明独立性，并证明其每个非平凡线性组合在至少一颗 \(r\) 上素的赋值非 \(p\) 倍。每个相应的 Kummer 次数 \(p\) 子扩张在那里分歧，而圆分塔在 \(r\) 的上方不分歧，故交域为 \(E\)。

固定 \(p,Y,B\)。在完全分裂于 \(E(\mu_{p^s})\) 的有理素中，恰有如下相对自然密度使 (4) 对所有 \(p\) 个可能取向均非零：
\[
                         (1-1/p)^p .                                  \tag{6}
\]
更精确地，恰有 \(k\) 个取向读零的相对密度是 \(\binom pk p^{-k}(1-1/p)^{p-k}\)。由独立性与无交性，Chebotarev 给出 \(p\) 个均匀独立的读数。更换上方标记只会置换这些读数并将它们同时乘以非零标量，所以零的个数是有理素的不变量。上文的具体原点在 (6) 中的任何素只要整除 \(m\) 或 \(v\)，便给原 \(W\) 的非幂证书。此陈述排除了有限个分母素及分歧素。

整个原幂差另有一个完全固定的筛。由上证 \(r\mid f,\ p\nmid v_r(f)\)，\(E(\sqrt[p]f)/E\) 有次数 \(p\) 且与圆分塔无交。因此原幂差要成幂，(2) 要求两条侧边都避开上面完全分裂素中密度为 \(1-1/p\) 的子族，此子族只依赖 \(p\)。

此条件同时适用于以下数目的实际素因子。取 \(p\ge10000\)，定义
\[
 s_p=\left\lfloor\frac{(p-1)\log_p(5/2)-20}{5}\right\rfloor,\qquad
 C_p=2\big(p(p-1)-1/100\big)p^{s_p-3}.
\]
对每一个假想第二情形点，三条原两两和合计有严格多于 \(5p^{s_p-1}\) 颗不同的 \(1\bmod p\) 素。其中特定的两条侧边各有多于 \(C_p\) 颗不同的素来自 \(E_2\) 组，即有 \(\rho\ne\varepsilon\) 的原标记。这些侧边素全部在 \(E\) 完全分裂；又因它们整除 \(mv\mid ab\)，端点同余给出 \(\ell\equiv1\bmod p^2\)，故它们也在 \(E(\mu_{p^2})\) 完全分裂。这些下界对原点的高度无需再加假设；较小指数已由引用的有限验证排除。[三条原和的统一计数、所用外部高度定理和有限验证，§§4–5](SECOND_CASE_UNIFORM_MASSES_ON_ALL_THREE_PAIR_SUMS.md)

上述两组不交，且已避开 \(2p\)。可令 \(b_p=\lfloor\log_2 f\rfloor\) 界定两组合计剔除的不同 \(f\) 素因子数。因每颗待剔除的素还满足 \(\ell\ge2p^2+1\)，也可取较小的 \(b_p=\lfloor\log_{2p^2+1} f\rfloor<(p-1)/2\)。由 (2)，若原来的 \(X^p-Y^p\) 为整数 \(p\) 次幂，则这个原点的侧边真相位素中，**每侧严格多于 \(C_p-b_p\) 颗、两侧合计严格多于 \(2C_p-b_p\) 颗** 必同时在
\[
                 \mathbf Q(\mu_{p^2},\sqrt[p]p,\sqrt[p]f)
\]
完全分裂。合计下界只扣除一次 \(b_p\)。其中任何一颗若使 \(f\) 非 \(p\) 次剩余，即可排除这一步原点下降。上述密度不保证实际侧边一定含有这样的素。

两项密度还可联合计算，因为 \(\prod_j[Z_j]\) 用乘法写等于 \([f]^{-1}\)。在上述完全分裂的素中，同时满足“\(f\) 是 \(p\) 次剩余，且至少一个取向的 (4) 为零”的相对密度恰为
\[
               \frac{p^p-(p-1)^p+(p-1)}{p^{p+1}}.                    \tag{7}
\]
确实给每个读数取对数，则 \(f\) 可开根相当于总和为零。\(p\) 个非零元的和为零共有 \(((p-1)^p-(p-1))/p\) 种，由 \(\mathbf F_p\) 加法字符的正交性得到。以零和的 \(p^{p-1}\) 组减去该数，再除以 \(p^p\) 即得 (7)。若完全下降成功，因 \(P\) 与 \(pd\) 互素，且 \((B,W)=1\)，\(W\) 本身必须为幂，故两项条件确须同时满足。[Kummer 配对与 Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

例如 \(p=5,\ Y=-101,\ B=1\)，在 \(\ell=251,2851\) 两处，\(p\) 与 \(f=593\) 都为五次剩余，且 \(\ell\equiv1\bmod25\)。在前者，\(\varepsilon=192\) 是五种取向中唯一使 (4) 为零的一个；在后者，没有一种取向通过。例子是检验局部读数的整数输入。

## 4. 一个整数同时检测两侧任意原重数，并积累高阶整除【本稿推导】

分别将 \(m,v\) 中满足 \(\rho=\varepsilon\) 的完整素幂相乘，记为 \(L_m,L_v\)。此处也包括 \(2\)：两侧标记用相同的整数比分别约化，在 \(\ell=2\) 均为一。设
\[
 K_0=\frac{a+b+c}{mvn}\in\mathbf Z,\qquad
 H(T)^p(1+2TH(T))=(1+TH(T))^{p-1},\qquad H(0)=1.
\]
三个根两两互素且各整除 \(a+b+c\)，故 \(K_0\) 为整数。幂级数 \(H(T)=\sum h_jT^j\in\mathbf Z[1/p][[T]]\) 由常数根处的非零导数 \(p\) 唯一确定。对 \(1\le t\le\lfloor(p-1)/3\rfloor\)，置
\[
 I_t=K_0-\sum_{j=0}^{t-1}h_j(-n)^j
               (m^jv^{p-3-2j}+v^jm^{p-3-2j}).
\]
则 \(I_t\in\mathbf Z\)，并有精确等式
\[
                     \gcd(|mv|^t,I_t)=(L_mL_v)^t .                   \tag{8}
\]
特别地 \(I_1=K_0-m^{p-3}-v^{p-3}\) 已能在未知的两侧支撑上同时恢复完整同相位部分。较高的 \(t\) 在同一个有理整数上保留 \(tw\) 位的整除。

**整性。** 对 \(j<p\) 有 \(p^j h_j\in\mathbf Z\)。将 \(H(pT)=1+Z\) 代回方程，模 \(T^p\) 时 \(((1+Z)^p-1)/p\) 具有整系数，关于 \(Z\) 的线性项为 \(Z\)。另两项 \(2T(1+Z)^{p+1}\) 及 \(((1+pT(1+Z))^{p-1}-1)/p\) 也整且带因子 \(T\)。于是 \(Z\) 的系数在次数小于 \(p\) 时逐项为整数。由 \(p\mid n\) 得 \(I_t\) 的整性。

**侧边展开。** 在 \(\ell^w\parallel m\) 的记号中，置 \(s=-n/v,\ y=k/s\)。\(s,k\) 都是当地单位，有精确等式
\[
 K_0/v^{p-3}=(k-z^{p-1})/s,\qquad
 s^p=p(1+2kz-z^p).
\]
将后式与第 2 节的 \(k^p\) 合并，模 \(\ell^{pw}\) 得
\[
          y^p(1+2y(sz))\equiv(1+y(sz))^{p-1}.
\]
当 \(\rho=\varepsilon\) 时，\(y\equiv1\bmod\ell\)；相应单根唯一，故 \(y\equiv H(sz)\bmod\ell^{pw}\)。因此 \(K_0\) 模 \(\ell^{tw}\) 与 \(v^{p-3}\sum_{j<t}h_j(-nm/v^2)^j\) 相等。对称补项各有因子 \(m^{p-3-2j}\)，而 \(p-3-2j\ge t\) 由 \(3t\le p-1\) 保证。若 \(\rho\ne\varepsilon\)，则 \(K_0/v^{p-3}\equiv\rho/\varepsilon\ne1\)，多项式部分除以 \(v^{p-3}\) 后约化为一，故 \(\ell\nmid I_t\)。交换 \(m,v\) 处理另一侧即得 (8)。整个证明只需 \(\ell\ne p\)，包括二处。

(8) 确定的是同相位素的重数。它和 (1)–(7) 可以施加到同一个点；当原根的素因数均通过这些检验时，本文尚未导出矛盾。[整除式、三次接触和取向的精确复算](verify_second_case_original_cofactor_on_both_side_roots.py)
