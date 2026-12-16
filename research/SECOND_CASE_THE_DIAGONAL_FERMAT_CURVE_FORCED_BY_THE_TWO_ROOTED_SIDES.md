# 两条已开根的侧边迫使一条对角费马曲线的有理雅可比具有满维野处对数

设 \(p\ge5\) 为素数，\(A^p+B^p=C^p,\ p\mid C\) 为假想本原非零整数解，\(K=\mathbf Q(\zeta_p)\)，\(\lambda=1-\zeta_p\)，\(g=(p-1)/2\)。写 \(d_A^p=A-C,\ d_B^p=B-C\)，其中 \(d_A,d_B\) 是非零有理整数。两个线性因子为带符号整幂，由各自与非线性余因子互素得到。前稿已由这两个侧根推出 \(e=v_p(C)\ge2\)。本稿的附加输入为
\[
      (A-\zeta_p C)/(A-C),\quad (B-\zeta_p C)/(B-C)\in K^{\times p}.
                                                               \tag{1}
\]
例如三条原始复轨道均已开根时满足 (1)。定义系数完全由整数点给出的光滑射影曲线及其雅可比
\[
        \mathcal X:\ X^p-Y^p=(A-B)Z^p,\qquad J=\operatorname{Jac}(\mathcal X).
\]
\(A\ne B\)，否则 \(2A^p=C^p\) 与 \(v_2\) 矛盾。[两条侧复因子的开根条件，第 4 节](SECOND_CASE_SIDE_ORBITS_AND_THE_LINEAR_PRIMES_OF_THE_HIGH_COORDINATE.md) · [整数侧根与 \(p^2\mid C\)，第 5 节](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

**定理【本稿推导】。** 在 (1) 下，\(J(\mathbf Q)\) 在 \(J(\mathbf Q_p)\) 中的闭包是开子群，且
\[
             \operatorname{rank}_{\mathbf Z}J(\mathbf Q)
                   \ \ge\ \dim J=(p-1)(p-2)/2.                    \tag{2}
\]
精确到 \(\mathbf Q\)-同源，\(J\) 有 \(p-2\) 个来自对角自同构的维数 \(g\) 的因子。本文对每一因子分别构造野处阿贝尔对数张成其整个有理切空间的一组有理点。因子的进一步分解及可能重合同源均不影响结论。

## 1. 位于同一解析圆盘的共轭点

取 \(D=A,B\)，令 \(\delta_D=C/d_D^p\)；\(p\nmid d_D,\ v_p(\delta_D)=e\)。由 (1) 可选 \(\gamma_D^p=D-\zeta_p C\)。将它乘以唯一适当的 \(p\) 次单位根，使在 \(K_\lambda\) 有
\[
           \gamma_D=d_D(1+\delta_D(1-\zeta_p))^{1/p}
\]
并以二项级数取右端近一的分支。令 \(P_0=(d_A,d_B)\in\mathcal X(\mathbf Q)\)，\(P_i=(\sigma_i\gamma_A,\sigma_i\gamma_B)\in\mathcal X(K)\)，\(1\le i<p\)，\(\sigma_i(\zeta_p)=\zeta_p^i\)。两坐标的 \(p\) 次幂之差恒为 \(A-B\)。在开圆盘 \(\lvert s\rvert_p<1\) 上，
\[
           X(s)=d_A(1+\delta_A s)^{1/p},\qquad
           Y(s)=d_B(1+\delta_B s)^{1/p}
\]
定义通向 \(\mathcal X\) 的解析圆盘；其逆参数可由 \(s=(X^p-d_A^p)/C\) 恢复。各 \(P_i\) 对应 \(s_i=1-\zeta_p^i\)，\(P_0\) 对应零。\(e\ge2\) 保证全部二项级数在该盘收敛。

对 \(a,b\ge1,\ a+b\le p-1\)，令
\(\omega_{a,b}=X^{a-1}Y^{b-p}\,dX\)（在 \(Z=1\) 图上）。这些有理正则微分构成基，由光滑平面曲线的伴随微分公式可见。置 \(q_1=[P_1-P_0]\in J(K)\)，记 \(I_{a,b}=\langle\omega_{a,b},\log_J(q_1)\rangle\)。在解析开圆盘上阿贝尔积分等于逐项原函数，因此可用上述参数计算，曲线在 \(p\) 的约化不必良好。[Katz–Rabinoff–Zureick-Brown，开圆盘上的积分比较，第 4.1.3、4.3.9 节](https://arxiv.org/pdf/1606.09618#page=33)
\[
 \frac{I_{a,b}}{c_{a,b}}
  =\int_0^\lambda(1+\delta_A s)^{a/p-1}
                    (1+\delta_B s)^{b/p-1}\,ds
  \equiv \lambda \pmod{\lambda^{p+1}\mathcal O_{K_\lambda}},
 \qquad c_{a,b}=d_A^a d_B^{b-p}\delta_A/p\in\mathbf Q^\times .       \tag{3}
\]
确实，级数中 \(s^n\) 系数的 \(p\)-赋值至少为 \((e-1)n-v_p(n!)\)：两项二项系数中的每个分子因子有赋值 \(-1\)，再用 \(k!(n-k)!\mid n!\)。积分第 \(n+1\) 项的 \(\lambda\)-赋值于是至少为
\[
      (p-1)(e-1)n-(p-1)v_p((n+1)!)+n+1.
\]
当 \(n=1\) 时此数至少为 \(p+1\)；当 \(n\ge2\) 时用 \((p-1)v_p((n+1)!)\le n\) 仍大于或等于 \(p+1\)。首项即 \(\lambda\)，得到 (3)。

## 2. 逐因子的有理点与迹配对

令 \(G=\mu_p^2\) 分别伸缩 \(X,Y\)。在 \(\omega_{a,b}\) 上的特征为 \((a,b)\)。以 \(\ell=\mathbf F_p(a,b)\) 表示模 \(p\) 比例线，只取 \(a,b,a+b\) 均非零者，恰有 \(p-2\) 条。一条线的非零特征中，正代表同时满足 \(a+b\le p-1\) 的恰有 \(g\) 个：\((a,b)\) 与 \((-a,-b)\) 各对中恰取一个。相应的有理群环幂等元可写为
\[
 e_\ell=\frac1p\sum_{h\in\ker(a,b)}h-
              \frac1{p^2}\sum_{h\in G}h .
\]
这里 \(\ker(a,b)\) 为特征核，不依赖比例代表。两个子群均受 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 保持，故 \(e_\ell J=J_\ell\) 在 \(\mathbf Q\)-同源意义下有定义。各幂等元两两正交，从微分基知它们之和在 \(J\) 上为一，且 \(\dim J_\ell=g\)。取 \(t\in G\) 为 \(X\mapsto\zeta_p X\) 的自同构。在 \(J_\ell\) 上 \(t\) 给出 \(K=\mathbf Q[t]\) 的作用，因该因子的所有微分特征上 \(t\) 的本征值均为本原 \(p\) 次根。在各 \(\omega_{a,b}\) 上 \(\alpha\in K\) 的拉回作用就是 \(\sigma_a(\alpha)\)。

固定一条 \(\ell\)。对 \(\alpha\in K\) 取有理迹点
\[
 D_\alpha=\sum_{\sigma\in\Delta}\sigma(\alpha e_\ell q_1)
                \in J_\ell(\mathbf Q)\otimes\mathbf Q .
\]
将群环分母清掉即得真正有理点。因每枚微分有理、\(K\) 在 \(p\) 上只有一素，迹点的对数满足
\[
 \langle\omega_{a,b},\log D_\alpha\rangle
  =\operatorname{Tr}_{K_\lambda/\mathbf Q_p}(\sigma_a(\alpha)\,I_{a,b})
  =\operatorname{Tr}_{K_\lambda/\mathbf Q_p}(\alpha\,\sigma_a^{-1}I_{a,b})
                  \quad ((a,b)\in\ell,\ a+b\le p-1).              \tag{4}
\]
现在 \(1-\zeta_p^i,\ 1\le i<p\) 是 \(\lambda\mathcal O_{K_\lambda}\) 的 \(\mathbf Z_p\)-基。确实 \(\zeta_p,\ldots,\zeta_p^{p-1}\) 是 \(\mathcal O_{K_\lambda}\) 的基，且 \(1=-\sum_{i=1}^{p-1}\zeta_p^i\)。换基矩阵为 \(-I-\mathbf 1\mathbf 1^t\)，行列式为 \(\pm p\)，而 \(\lambda\mathcal O_{K_\lambda}\) 的指数恰为 \(p\)。由 (3)，
\[
     \frac{\sigma_a^{-1} I_{a,b}}{c_{a,b}}
          \equiv 1-\zeta_p^{a^{-1}}
              \pmod{p\lambda\mathcal O_{K_\lambda}} .
\]
同一比例线上全部 \(a\) 互异，故右侧这些向量在 \(\lambda\mathcal O_{K_\lambda}/p\lambda\mathcal O_{K_\lambda}\) 中线性无关。相应的 \(\sigma_a^{-1}I_{a,b}\) 在 \(\mathbf Q_p\) 上线性无关。可分扩张的迹型非退化，所以 (4) 给出的映射 \(K_\lambda\to\mathbf Q_p^g\) 满射；\(K\) 的任一 \(\mathbf Q\)-基在 \(\mathbf Q_p\) 上张成 \(K_\lambda\)，从其迹点中可取 \(g\) 个，使对数在 \(\operatorname{Lie}J_\ell(\mathbf Q_p)\) 线性无关。这证明每因子有理秩至少 \(g\)，并在消去分母后仍给同一对数张成空间。阿贝尔对数在恒等元处是局部解析同构，\(g\) 个独立对数的 \(\mathbf Z_p\)-包是开格。将点同时乘以一适当正整数以落入此同构的坐标邻域，即得有理点闭包为开子群。最后用各正交幂等元合并，得到 (2) 及全 \(J\) 的开性。

所以两侧根若同时存在，通常的秩小于亏格的 Chabauty 假设在这条具体曲线及上述每个因子都失效；若能独立证其某一因子的有理雅可比秩小于 \(g\)，即排除该三元组。(2) 本身没有矛盾，也没有替首后继提供另一条已开根的边。

## 3. 实际整数差的素因子必须给出足够多的 Selmer 方向

设 \(D=A-B=u^p\delta\)，其中 \(\delta\) 是带符号的无 \(p\) 次幂因子整数，\(u\) 为正整数。由 \(A+B\equiv0\bmod p\)、\(p\nmid A\) 得 \(p\nmid\delta\)。记
\[
 R_\delta=\mathcal O_K[1/(p\delta)],\quad
 c_\delta=\dim_{\mathbf F_p}\mathrm{Cl}(R_\delta)[p],\quad
 L=\#\{j:\ 2\le j\le(p-1)/2,\ j\ {\rm 偶},\ p\nmid\operatorname{num}(B_j)\}.
\]
在 (1) 的两条侧因子开根假设下，必有
\[
    \sum_{q\mid\delta}\frac{p-1}{\operatorname{ord}_p(q)}
                    \ \ge\ L+2-c_\delta ,                           \tag{5}
\]
其中 \(q\) 遍历不同的正有理素数。等价地，仅计 \(p\nmid v_q(A-B)\) 的素数。这个界取决于原整数点的实际差，适用于非正则 \(p\)。

将两坐标除以 \(u\) 并变更第二坐标的符号，得到 \(U^p+V^p=\delta\)。映射 \(x=U^p,\ y=UV\) 给出商曲线 \(y^p=x(\delta-x)\)，其雅可比 \(J_\delta\) 与第二节中斜率 \((1,1)\) 的因子在 \(\mathbf Q\) 上同源：映射的核群是 \((U,V)\mapsto(\zeta_p^jU,\zeta_p^{-j}V)\)，且商的正则微分正是该比例线上的 \(g\) 枚。因此 \(\operatorname{rank}J_\delta(\mathbf Q)\ge g\)。这个商亦有模型 \(S^2=4y^p+\delta^2\)，其中 \(S=2x-\delta\)。

置 \(M=J_\delta(K)\otimes_{\mathbf Z}\mathbf Q\)。\(\mathcal O_K\) 的 CM 作用由 \(y\mapsto\zeta_p y\) 给出（在商上这是伸缩 \(U\) 的作用），\(\Delta\) 在 \(M\) 上半线性。Galois 下降给 \(\dim_K M=\dim_{\mathbf Q} M^\Delta=\operatorname{rank}J_\delta(\mathbf Q)\)。取 \(\Pi=1-\zeta_p\) 的自同态，和 Shu 的生成元相差一个单位。其核阶为 \(p\)，含一个 \(K\)-有理点 \([(0,0)-\infty]\)：函数 \(x\) 的除子为这项的 \(p\) 倍，两个点不同，正亏格排除它是主除子，且二者均由 \(y\mapsto\zeta_p y\) 固定。因此有限扭子群模 \(\Pi\) 的维数为一。自由部分在 \(\Pi\) 局部化是秩 \(\dim_K M\) 的自由格。由 Kummer 单射，\(\Pi\)-Selmer 群的维数至少 \(g+1\)。这一推导没有假设 Tate–Shafarevich 群有限。[Shu 的曲线、核及 Kummer 正合列，§§2、4](https://arxiv.org/pdf/1809.09285#page=36)

设 \(k(\delta)\) 为 \(K\) 中整除 \(\delta\) 的素理想数。在 Shu 的正合列 (4.10) 中，Selmer 群模 \(S\)-单位部分注入 \(\mathrm{Cl}(R_\delta)[p]\)。由 Dirichlet 定理，\(R_\delta^\times/R_\delta^{\times p}\) 的维数是 \(g+1+k(\delta)\)。在野处可从这些单位中排去 \(L+2\) 个线性独立的方向。具体地，\(A-C=d_A^p,\ p^2\mid C,\ p^2\mid A+B\) 给
\[
  D\equiv2d_A^p\bmod p^2,\qquad \delta/2\in\mathbf Q_p^{\times p}.
\]
后式用 \(p\nmid u d_A\) 及 \(1+p^2\mathbf Z_p\subset\mathbf Q_p^{\times p}\)。对 \(r=s=1\)，Shu 的临界值 \((-2)^{p-2}\delta^2=(-2)^p(\delta/2)^2\) 在 \(\mathbf Q_p\) 是 \(p\) 次幂，故其参数 \(B\equiv0\bmod p\)。定理 4.8 给野处局部像包含中间线 \(U_{g+1}\)，并排除 \(U_g\)；它也排除由 \(p,\zeta_p\) 给出的两条低线。引理 4.10 给每个计入 \(L\) 的偶权 \(j\) 一枚全局圆分单位，其当地类生成 \(U_j\)。这些方向各具不同特征且在当地像的商中独立。故 Selmer 维数至多为 \(g+1+k(\delta)-(L+2)+c_\delta\)。结合下界并用圆分域的分解律 \(k(\delta)=\sum_{q\mid\delta}(p-1)/\operatorname{ord}_p(q)\)，即得 (5)。这里直接保留整数个被排除的权，包含 \(g\) 为偶且 \(B_g\) 正则的情形。[Shu，定理 4.8、引理 4.10、式 (4.10) 及定理 4.11 的证明](https://arxiv.org/pdf/1809.09285#page=32) · [本文所用临界参数的判别，§5](https://arxiv.org/pdf/1809.09285#page=37)

特别地，在 \(p\nmid h(F),\ w\ge1,\ g\ge2B_w\) 的三边开根范围，\(w=i(p)\) 是不规则指标数，\(c_\delta\le w\)（模 \(p\) 的普通负类秩等于 \(w\)，删素后的类群是商），且 \(L\ge\lfloor(p-1)/4\rfloor-w\)。由 \(p-1\ge4B_w\ge40w\) 得
\[
       \sum_{q\mid\delta}\frac1{\operatorname{ord}_p(q)}>1/5 .      \tag{6}
\]
若仅一颗 \(q\) 在 \(D\) 中有非 \(p\) 倍重数，则 \(\operatorname{ord}_p(q)\le4\)；对奇 \(q\mid D\)，另有 \(2\in\mathbf F_q^{\times p}\)，因为原方程模 \(q\) 给 \((C/A)^p=2\)。由此排除 \(D=\pm 2^j u^p\) 的整个分支，其中 \(0\le j<p\)：无素因子时 (6) 失败，唯一素数是 \(2\) 时，\(\operatorname{ord}_p(2)\le4\) 只可能于 \(p\mid 2^j-1\ (1\le j\le4)\)，而本范围 \(p\ge93\)。其他 \(\delta\) 仍可能有一颗完全分裂的素，足以通过 (6)。[三边开根所需的指数条件](SECOND_CASE_SIDE_ORBITS_AND_THE_LINEAR_PRIMES_OF_THE_HIGH_COORDINATE.md)

另外，若只假定 \(D=d^p\) 为带符号有理整数的 \(p\) 次幂，原第二情形解便给出第一情形整数解 \(d_A^p+(-d_B)^p=d^p\)。三数均不被 \(p\) 整除；且 \(d_A,d_B\) 互素，因为同时整除二者的素将使 \(A,B,C\) 同余，代回原方程即与本原性矛盾。置 \(H=\max(|A|,|B|,|C|)\ge2\)，新坐标的每个绝对值至多 \((2H)^{1/p}<H\)。这是跨两个费马情形的整数高度严格下降。它独立于 (1)，也可直接和同一指数的第一情形排除定理联用。对一般 \(D\)，(5) 所用曲线保留的是非平凡扭转，不能作这一步整数下降。

## 4. 小分裂素数必须整除哪个坐标

仅从第一条侧边开根，已知 \(A-\zeta_p^i C\) 对所有 \(i\in\mathbf Z/p\) 都是 \(K\) 中的整元素的 \(p\) 次幂。这里 \(i=0\) 来自 \(A-C=d_A^p\)，其余来自伽罗瓦共轭。设 \(q=mp+1\) 为素数。分别记
\[
               M_0=p^2(p-2)+1,\qquad M_1=p^2(p-1)+1 .
\]

**有限域引理【本稿推导】。** 在 \(\mathbf F_q\) 取 \(T\ne0\)。若所有 \(1-TZ\)（\(Z\in\mu_p\)）的非零值都在 \(\mathbf F_q^{\times p}\) 的同一陪集中，则 \(q>M_0\)。若它们还全部非零，则 \(q>M_1\)。

**证明。** 所有非零值取 \(m\) 次幂有同一值 \(c\)。允许零时，全部标签满足 \((1-TZ)^{m+1}=c(1-TZ)\)；全非零时满足 \((1-TZ)^m=c\)。两种情形各取 \((n,k_0)=(m+1,2),(m,1)\)。在 \(\mathbf F_q[Z]/(Z^p-1)\) 中比较 \(k_0\le k\le p-1\) 的系数，并除以 \((-T)^k\)，得
\[
              \sum_{j\ge0}\binom n{k+jp}(-T)^{jp}=0.                \tag{7}
\]
置 \(s=\lceil m/p\rceil,\ x_j=k_0+jp\ (0\le j<s)\)，这些恰是 \(k_0+jp\le n\) 的全部非负移位。若 \(s\le p-k_0\)，取 \(k=k_0+i,\ 0\le i<s\)。方阵 \((\binom n{x_j+i})_{i,j}\) 在 \(\mathbf F_q\) 可逆。事实上第 \(j\) 列提取
\(\binom n{x_j}/(x_j+1)_{\overline{s-1}}\) 后，余下各行是在 \(x_j\) 处求下列多项式的值：
\[
       P_i(x)=(n-x)_{\underline i}\,(x+i+1)_{\overline{s-1-i}},
                         \qquad 0\le i<s .
\]
下划与上划分别表示下降与上升阶乘，空积取一；\(x_j+i>n\) 时恰有一个下降因子为零。各列因子非零，因 \(n+s-1\le2m<q\)。在 \(y_b=n-b,\ 0\le b<s\) 求值时，\(i>b\) 的项为零，对角元为 \(b!(n+1)_{\overline{s-1-b}}\ne0\)。故 \(P_i\) 是次数小于 \(s\) 的多项式空间的一组基，在互异的 \(x_j\) 求值也可逆。(7) 竟有首分量为一的核向量，矛盾。对两个 \(k_0\) 分别代入 \(s\le p-2,p-1\) 即得两界。

**原整数点的整除定理。** 一条侧边开根时，\(q\le M_0\) 强迫 \(q\mid AC\)，且 \(q\le M_1\) 强迫 \(q\mid ABC\)。若两条侧边均开根，则

* 每个 \(q\le M_0\) 都整除 \(C\)。
* 每个 \(q\le M_1,\ p^2\nmid q-1\) 都同时整除 \(C,A+B\)，且 \(v_q(A+B)=p\,v_q(C)\)。
* 若中央因子 \((A+\zeta_p^iB)/(1-\zeta_p^i)\) 亦全在 \(K^{\times p}\)，则 \(q\le M_0\) 时总有 \(q\mid A+B\) 及同一赋值等式，包括 \(p^2\mid q-1\)。
* 若 \(q\mid A-B\) 是完全分裂素，则 \(q>M_1\)。这一条只需一条侧边开根。

证明第一断言时在 \(q\nmid AC\) 取 \(T=C/A\)，在固定的 \(K\) 上素处约化。全部非零的 \(1-TZ\) 属于同一陪集；若又有 \(q\nmid B\)，则 \(A^p-C^p=-B^p\) 保证无一为零。有限域引理给两条结论。两条侧边都开根时交换 \(A,B\) 同用第一条结论，由本原性得第一项。证明第二项时，若 \(q\mid A\)，则 \(A-\zeta_p^i C\) 的约化为 \(-ZC\)，任两相邻标签取比会令一个本原 \(p\) 次单位根在 \(\mathbf F_q\) 成为 \(p\) 次幂，这与 \(p^2\nmid q-1\) 矛盾；同理排去 \(q\mid B\)。于是 \(q\mid C\)，且 \(A,B\) 由侧整数根给出非零的 \(p\) 次幂剩余；\(-B/A\) 又由原方程属于 \(\mu_p\)。此时 \(\mu_p\cap\mathbf F_q^{\times p}=\{1\}\)，故 \(q\mid A+B\)。用 \(q\ne p,\ q\nmid AB\) 在 \(A^p+B^p=C^p\) 取赋值即得等式。

第三项只须处理 \(q\mid C\) 且 \(-B/A=\xi^d\ne1\)，其中 \(\xi\) 是所选本原根。中央因子约化和 \(A\equiv d_A^p\bmod q\) 表明所有非零比 \((1-\xi^{i+d})/(1-\xi^i)\) 都是 \(p\) 次幂，其中 \(i\ne0,-d\)。加 \(d\) 在 \(\mathbf Z/p\) 上组成一个圈，删去顶点零后仍是一条连通路径。因此 \(1-\xi^j\ (j\ne0)\) 全在同一陪集。对 \(T=1\) 使用允许零值的引理，与 \(q\le M_0\) 矛盾。最后，奇素 \(q\mid A-B\) 时本原性给 \(q\nmid AB\)，而 \(C^p\equiv2A^p\bmod q\) 给 \(q\nmid C\)，故应用无零界得到最后一项。

例如在第 3 节 (6) 的范围，若 \(\delta\) 只有一颗素因子且它完全分裂，该素数还必须大于 \(M_1\)。上述整除对同一指数的所有合格 \(q\) 同时成立。它们只在原整数坐标上给出 \(v_q(A+B)\)；在 \(q\ne p\) 的单个完成中，取 \(A=1,\ C=q,\ B=-(1-q^p)^{1/p}\in\mathbf Z_q\) 就能实现该赋值及三条开根条件，根的存在由 Hensel 引理得出。要在后继中使用这些素，需要可保留的单位符号。

**把允许零值的区间扩大到 \(M_1\)。** 对每个素数 \(p\ge5\)，有限域引理的第一种情形实际也要求 \(q>M_1\)。只须研究 \(q\le M_1\) 且存在零值。此时 \(T\in\mu_p\)，所有 \(1-\xi^j,\ j\ne0\) 都在同一幂陪集中。取 \(j=1,-1\) 的商得 \(-\xi\in\mathbf F_q^{\times p}\)，因 \(p\) 奇，故 \(\xi\) 也是幂。继而全部实圆分单位
\[
                  \eta_j=\xi^{(1-j)/2}(1-\xi^j)/(1-\xi)
\]
都是幂。如果 \(p\ge13\)，这与实圆分单位的插值定理矛盾。它在 \(s=p-1\) 个 Cayley 变换值及其倒数处计算同一多项式导数的零重数，证明所有 \(\eta_j\) 为幂将迫使 \(2m-4\ge3(p-1)(p-4)\)，与 \(m\le p(p-1)\) 不相容。若 \(p=5,7,11\)，第 4 节已处理 \(m\le p(p-2)\)，而 \(\xi\) 是幂必有 \(p\mid m\)，只余 \(q=M_1\)。对 \(p=7,11\)，\(M_1=295,1211\) 分别被 \(5,7\) 整除。对 \(p=5,\ q=101\)，可取阶五的 \(\xi=36\)，有 \(\eta_2=78,\ 78^{20}=95\bmod101\)。证毕。[实圆分单位的两组插值点与重数界](SECOND_CASE_REAL_CIRCULAR_UNIT_RESIDUES_THROUGH_THE_CUBIC_SPLIT_PRIME_BOUND.md)

因此上面的整数整除定理可统一如下。对每颗 \(q\equiv1\bmod p,\ q\le M_1\)，若一条侧边开根则 \(q\mid AC\)；若两条侧边均开根则 \(q\mid C\)。若另有 \(p^2\nmid q-1\) 或中央复因子全开根，则 \(q\mid A+B\) 且 \(v_q(A+B)=p\,v_q(C)\)。在中央复因子全开根时，若 \(-B/A=\xi^d\ne1\)，沿前述加 \(d\) 路径会令全部非零 \(1-\xi^j\) 处于同一幂陪集；此次可用增强后的允许零值引理取 \(T=1\) 排到 \(M_1\)。这也说明只用侧根时为何 \(p^2\mid q-1\) 须区别对待：取 \(\mathbf Q_q\) 中一枚非平凡 \(p\) 次单位根 \(\xi\)，令 \(A=1,C=q,B=-\xi(1-q^p)^{1/p}\)，则全部侧因子在当地开根而 \(q\nmid A+B\)。

## 5. 小分裂素在每个规范后继保留，剩余四个权足以严格下降

设 \(p\ge7,\ p\nmid h(F),\ F=K^+\)。仍以 \(R\) 表示普通不分歧 Kummer 根式的实部，记 \(W_{\mathcal Q}\) 为它在 \(\mathcal Q\) 全部上素的局部符号的共同核。各 \(q\in\mathcal Q\) 均要求在 \(K\) 完全分裂、\(q\le M_1\) 且已整除整数起点的 \(C\)。其中最后一项可以由第 4 节两条侧边推出，也可独立得到。局部符号在赋值为 \(p\) 的倍数的代表元上先除去相应的均匀元幂，再读单位的 \(p\) 次剩余类；更换均匀元不改变它。取所有上素使 \(W_{\mathcal Q}\) 对 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 稳定。

**相对四维下降定理【本稿推导】。** 若 \(\dim W_{\mathcal Q}\le4\)，则这一第二情形整数起点不可能存在。整数起点至少有五个未被这些小素检测的圆分根式权，才可能逃过此判据。

首先，在**任何**规范实态中，每一颗满足 \(q\equiv1\bmod p,\ q\le M_1\) 的有理素，都不能在非高理想 \(J_j,\ j\ne0\) 中有标记。若有，既有分裂定理迫使其在数域 \(N_j/K\) 完全分裂。取该域定义所用任一 \(2\le i\le g\)（例如 \(i=2\)）及 \(x^p=\sigma_j c_i\)。其中 \(c_i,1-c_i\) 均为单位，故 \(x\) 的约化非零且其 \(p\) 次方不等于 1。因为 \(q\) 完全分裂，\(x\) 的约化在 \(\mathbf F_q\)，所有
\((1-\xi^t x)/(1-x),\ t\in\mathbf Z/p\) 在同一剩余域内均有 \(p\) 次根。这使 \(1-\xi^t x\) 全部非零且属于一个幂陪集，违反第 4 节的无零界。此结论也覆盖 \(q\equiv1\bmod p^2\)。[非高素在 \(N_j\) 中的分裂及定义 (1)–(2)](SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md)

整数起点的右端根理想 \(X\) 含每颗 \(q\in\mathcal Q\) 的全部标记。以上结论遂使这些标记都在 \(J_0\)，后继式 \(X'=J_0^2\) 保留所有标记。在任一这样的高标记处取分式公共理想的当地生成元，同时约去两坐标的公因子。所得两个坐标 \(a,b\) 都是当地单位，且 \(a+b\equiv0\)；实范数的共同倍数约去后，每个 \((a+b)^2/\kappa_i-ab\) 都约化为同一个非零的 \(-ab\)。故全部实际范数比都在 \(W_{\mathcal Q}\)。这一论证同样适用于每个已达后继。

实类数假设、反射及逐权圆分杯积生成定理保证 \(R\) 的每一非零权都是可检出的单重线。四权消元可限制于 \(W_{\mathcal Q}\)：双变量边方程中的向量及其差都在该空间，故在四维时每行至多四列，分母的交替修正只取自该空间的外平方，至多占六个权。当 \(g>4292\)，四权证明的高低权分离仍可消去一条线，再在所余三条线上消元。\(p\le8585\) 时不规则指标至多三个。三维大区间 \(g\ge1828\) 亦只对实际三条线应用原消元；当 \(g<1828\) 且确有三条线时，环境至多三维，原三权有限证书适用。二维和一维的同一原边消元直接限制到剩余线。因此实际空间为零，便可任取不同的标签在 \(F\) 开根。支撑随每一步严格减少，反证完成。[单权与双权消元](SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md) · [相对三权消元及有限边界](SECOND_CASE_SEPARATING_SEVERAL_NEARBY_CHARACTER_WEIGHTS.md) · [四权消元及 \(p\le8585\) 的精确计数](SECOND_CASE_FOUR_SIMPLE_WEIGHTS_AND_THE_TWO_REFLECTION_CENTERS.md)

更一般地，记 \(u=\dim W_{\mathcal Q}\ge2,\ J=u(u-1)\)，定义 \(c(z)=8z^2-2z-1,\ C(z)=(2z+1)c(z)+2,\ K(z)=(z+1)c(z)\)。若
\[
              g>\max\{2C(u),\,2K(J)+2\},                            \tag{8}
\]
则同样能在每一步开出全部比，允许 \(u>4\)。任意权数的分离定理在其第 4 节是在实际向量所在的特征子空间 \(E\) 上消元，此处取 \(E=W_{\mathcal Q}\)。在实类数假设下各权单重，故 \(u\) 就是权数，交替修正的候选无序对至多 \(\binom u2\)，从而标准界中的 \(J\) 正是 \(u(u-1)\)。该界只依赖每层共同的符号核；例如 \(u=20\) 时 \(J=380,\ 2K(J)+2=879\,682\,520\)，故任意 \(p>1\,759\,365\,041\) 而 \(u\le20\) 时也可直接迭代。这个数值来自代入界式，无需逐素试算。对 \(p\equiv1\bmod4\) 若 \(W_{\mathcal Q}\) 在实域对合下的变号分量恰一维，可改用 \(g\ge2T(u)\)：奇偶频率消元只读实际频率所在空间，所有非恒定频率都在 \(W_{\mathcal Q}\)，该线的杯积可见性来自实类数假设。[任意权数消元与按单重收紧，第 4 节](SECOND_CASE_CASORATIAN_BOUNDS_FOR_ARBITRARY_WEIGHT_SPECTRA.md) · [对合的奇数行界](SECOND_CASE_ODD_FOURIER_ROWS_AND_THE_SINGLE_ANTI_INVARIANT_DIRECTION.md)

**只依赖指数的两情形推论。** 设 \(w=i(p)\ge1,\ p\nmid h(F),\ g\ge2B_w,\ B_w=(3w+1)(8w^2-2w-1)+w+2\)。取 \(\mathcal Q\) 为全部 \(q\equiv1\bmod p,\ q\le M_1\) 的素数。若 \(\dim W_{\mathcal Q}\le4\) 或 \(u=\dim W_{\mathcal Q}\) 满足 (8)，则指数 \(p\) 的两个费马情形都被排除。事实上整数起点三条复轨道均开根；第 4 节增强后的允许零值引理对每颗 \(q\in\mathcal Q\) 均给 \(q\mid C\)。于是可在第二情形应用相对四维下降。第一情形另用 Eichler 判据：在实类数假设下相对类秩为 \(w\)，而 \(p\ge4B_w+1\) 给 \(w\le\lfloor\sqrt{p+1}-3/2\rfloor\)。一般素数仍须证明有足够多不同的权被这组具体素数检出，或者另行消去其共同核。对 \(p\equiv1\bmod4\) 若 \(W_{\mathcal Q}\) 整体受实域对合固定，则其维数可任意：任一对合态的对合标签之差同时在 \(W_{\mathcal Q}\) 和变号空间，因而为零；整数起点沿对合边取后继即可一直保留对称性。[三条复轨道的充分条件](SECOND_CASE_SIDE_ORBITS_AND_THE_LINEAR_PRIMES_OF_THE_HIGH_COORDINATE.md) · [Eichler 判据，Gras 定理 3.14](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24) · [对合后继](SECOND_CASE_INVOLUTION_DESCENT.md)

具体计算 \(W_{\mathcal Q}\) 时，只需单变量的单位符号。对每个 \(q\in\mathcal Q\) 选阶 \(p\) 的 \(\xi\in\mathbf F_q\)，定义 \(\xi^{\ell_j}=(2-\xi^j-\xi^{-j})^{(q-1)/p}\)。对每个不规则偶指标 \(k\)，其权在 \(W_{\mathcal Q}\) 中当且仅当
\[
            \sum_{j\in\mathbf F_p^\times/\{\pm1\}} j^{-k}\ell_j=0
                       \pmod p\qquad\text{对全部 }q\in\mathcal Q .
\]
这是实圆分单位特征投影的符号；实类数假设使每个不规则权在 \(R\) 中由该单位线生成，更换上素只会在该纯权上乘以非零数。因此要用 (8) 排除一般指数，只需控制同时漏检的指标数 \(u\)，其余已检出的根式权数可以大得多。[投影及高标记剩余符号](FERMAT_AUXILIARY_PRIMES_FROM_REGULAR_UNIT_VALUES.md)
