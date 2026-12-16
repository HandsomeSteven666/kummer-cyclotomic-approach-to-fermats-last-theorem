# 比较两个实后继后按剩余次数筛选原整数的素因子

设 \(A^p+B^p+C^p=0\) 是本原非零整数解，\(p\ge11,\ p\mid C\)。写 \(g=(p-1)/2,\ h=v_p(C),\ |A+B|=p^{ph-1}u^p\)，令 \(H=\mathbf F_p^\times/\{\pm1\}\)，\(F=\mathbf Q(\zeta_p)^+\)。实标签 \(k\in H\) 对应 \(x_k=(2-\zeta_p^k-\zeta_p^{-k})^{-1}\) 及 \(n_k=(A+B)^2x_k-AB\)。记 \(J\) 为 \(2\le w\le p-3\) 中 \(p\) 整除 \(B_w\) 分子的偶指标集。

取模 \(p\) 乘法阶恰为奇数 \(d\ge5\) 的 \(t\)，并假设 \(n_1/n_t\) 在 \(F\) 中有 \(p\) 次根。这只需一条实际首边。若已知这个整数起点的全部实范数比都可开根，则对每个这样的 \(t\) 都可应用。置
\[
 M=\lfloor(p-5)/6\rfloor,\quad \lambda=1+t,\quad
 Z=(1+t)^2(1+t^{-2}),\quad C_t=(1+t)^2\frac{1+t^{-4}}{1+t^{-2}} .
\]
四个 \(1+t,\ 1+t^{-2},\ 1+t^{-4},\ Z\) 均非零，因为 \(t\) 的阶为奇数。

**定理【本稿推导】。** 设 \(s_d\) 数 \(u\) 的不同有理素因子 \(\ell\)，限于 \(f_\ell=\operatorname{ord}_p(\ell)\) 为奇数且 \(d\nmid f_\ell\) 者。则
\[
\begin{split}
 s_d\ \ge\ 
 &\#\{1\le m\le M:6m\notin J,\quad Z^{2m}\ne1\}\\
 {}+{}&\#\{1\le m\le M:6m+2\notin J,\quad C_tZ^{2m}\ne1\}.       \tag{1}
\end{split}
\]
特别当 \(d=5\) 时，令 \(\phi=(1+\sqrt5)/2,\ n=\operatorname{ord}_p(Z^2)\)。有 \(n>\log p/\log\phi\)，且
\[
 s_5\ \ge\ 2M-|J|-\lfloor M/n\rfloor
                        -{\bf1}_{2\mid n}\lceil M/n\rceil .         \tag{2}
\]
若 \(5\) 是 \(g\) 的唯一奇素因子，则 (2) 计入的素数全部满足 \(\ell\equiv1\bmod p\)。原单边判据给的是全部奇数阶素因子之数；这里已从计数中去掉剩余次数被 \(d\) 整除的全部素数。[单边秩界及理想分配](SECOND_CASE_FIRST_ROOT_AND_PRIME_DIVISOR_RANK.md) · [同一素处的多个相位及 Frobenius 作用](SECOND_CASE_SIMULTANEOUS_ROOTS_AT_INTEGER_PRIMES.md)

## 1. 两条首边在同一颗原素上如何分配重数

以 \(\sigma_t(\zeta_p)=\zeta_p^t\)。取唯一的实根 \(r_1^p=n_1/n_t\)，则 \(r_2=r_1\sigma_t(r_1)\) 给 \(r_2^p=n_1/n_{t^2}\)。对 \(a=1,2\) 写
\[
 W_{a,k}=N_{F/\mathbf Q}(1+x_k(r_a+r_a^{-1}-2)).
\]
沿用单边理想分配。存在与两条边均无关的正整数 \(R=|C|/(p^hu)\)，使 \(W_{a,k}=(D_{a,k}^{\,p}/R)^2\)，其中
\[
 D_{a,k}=\prod_{\ell\mid u,\ f_\ell\ {\rm odd}}
       \ell^{f_\ell v_\ell(u)m_{a,k,\ell}},\qquad
      m_{a,k,\ell}\ge0,\qquad \sum_{k\in H}m_{a,k,\ell}\le g/f_\ell .
\]
对固定 \(\ell\)，\(m_{a,k,\ell}\) 数满足 \(r_a\bmod\mathfrak q=\bar\zeta^{\pm k}\) 的实素 \(\mathfrak q\mid\ell\)，约化时任选一个复素提升。相位为零时，该素只在后继高理想中出现。[按原整数重数计算 \(D_{a,k}\)，第 1、2 节](SECOND_CASE_FIRST_ROOT_AND_PRIME_DIVISOR_RANK.md)

若 \(f_\ell\) 为奇数且 \(d\mid f_\ell\)，则 \(t\in\langle\ell\bmod p\rangle\)。选 \(j\) 使 \(\ell^j\equiv t\bmod p\)，则在 \(\ell\) 的每个复素分支 \(\sigma_t\) 都诱导剩余域的 \(\ell^j\) 次幂作用。此处 \(r_1^p\equiv1\)，故 \(\bar r_2=\bar r_1^{\,1+t}\)。这也包含 \(\bar r_1=1\)。因此逐素得到
\[
                     m_{2,\lambda k,\ell}=m_{1,k,\ell}\quad(k\in H). \tag{3}
\]
于是比 \(D_{2,\lambda k}/D_{1,k}\) 仅含 (1) 所计的素数，且这 \(s_d\) 颗素同时支撑所有 \(k\) 的比值。以下用这些比的乘法秩估计 \(s_d\)。

## 2. 两个后继的系数如何从同一有理参数上恢复

以 \(\mathbf1\) 为第一行，给每颗 (1) 所计的素添一行 \((m_{2,\lambda k,\ell}-m_{1,k,\ell})_{k\in H}\)，记所得整数矩阵为 \(E\)，秩为 \(\rho\)。有 \(\rho\le1+s_d\)。权重 \(f_\ell v_\ell(u)\) 对同一行恒定，故每个整核向量 \(b\) 都满足 \(\prod_k(D_{2,\lambda k}/D_{1,k})^{b_k}=1\)。若 \(\rho>2M\)，(1) 已成立。以下设 \(\rho\le2M\)。

每行的绝对值和至多 \(2g\)，包括常数行。由 Hadamard 不等式全部 \(\rho\) 阶子式绝对值至多 \((2g)^\rho\)。整核有一组基满足 \(\max_k|b_k|\le g(2g)^\rho\)。具体而言，任取非零基列子式，其行列式绝对值为 \(D\)；核投影至其余坐标的像包含 \(D\mathbf Z^{g-\rho}\)。该像的约化三角 Hermite 基各坐标至多 \(D\)，再由 Cramer 公式还原基列，每项系数至多 \((2g)^\rho/D\)，最多相加 \(g-\rho\) 项。整核在 \(\mathbf Z^g\) 中饱和，所以这组基模 \(p\) 后仍张成 \(g-\rho\) 维空间。此处允许行中有负数。

在 \(Y_0=-(A+B)^2/(pAB)\) 有 \(V=v_p(Y_0)=2ph-3\ge2p-3\)。对 \(a=1,2\) 取过 1 的形式根
\[
 r_a(Y)=\left(\frac{1+pYx_1}{1+pYx_{t^a}}\right)^{1/p},\qquad
 L_{a,k}(Y)=\operatorname{Tr}_F\log(1+x_k(r_a(Y)+r_a(Y)^{-1}-2)).
\]
代入 \(Y_0\) 得到上述唯一实根在野处的像，故
\(\sum_k b_k(L_{2,\lambda k}(Y_0)-L_{1,k}(Y_0))=0\)。记 \(a_{j,k}^{(a)}=[Y^j]L_{a,k}\)，
\(b_j=\sum_k b_k(a_{j,\lambda k}^{(2)}-a_{j,k}^{(1)})\)。单边系数估计为 \(v_p(a_{j,k}^{(a)})\ge-4j/(p-1)\)，\(j!a_{j,k}^{(a)}\in\mathbf Z\) 对 \(j\le2M+1\) 成立，且 \(|a_{j,k}^{(a)}|\le gp^{3j}\)。前两项由取对数前的整系数指数生成函数及其总次数 \(j+\lfloor j/2\rfloor\) 给出，最后一个来自半径 \(p^{-3}\) 的复 Cauchy 界。[单边三个系数界的证明，第 2 节](SECOND_CASE_FIRST_ROOT_AND_PRIME_DIVISOR_RANK.md)

对上述整基，逐阶得 \(b_j=0\ (j\le2M+1)\)。确实，前项全零时，除以 \(Y_0^j\) 得 \(v_p(b_j)\ge V-4(j+1)/(p-1)>2p-5\)，因为 \(j\le(p-2)/3\) 且 \(p\ge11\)。另一方面，
\[
 |j!b_j|\le 2g^3(2g)^\rho p^{3j}j!
                 <p^{\rho+3+4j}\le p^{2p-5}.
\]
最后一步使用 \(\rho\le(p-5)/3,\ j\le(p-2)/3,\ p\ge11\)。这是有理整数，故必为零。二阶以上的两个奇偶行因而都可以按单边原来的精度读出，奇次项先除以 \(p\)。

## 3. 差向量的最高项与五阶单位

置 \(q=k^2\bmod p\)，遍历 \(g\) 个非零平方。对边 \((1,b')\) 写 \(\alpha_{b'}=(b')^{-2}-1,\ \beta_{b'}=-1-(b')^{-2}\)。在 \(1\le m\le M\)，单边偶行 \([Y^{2m}]L_{a,k}\bmod p\) 是指数在 \([-m,2m]\) 的 Laurent 多项式；单边奇行 \([Y^{2m+1}]L_{a,k}/p\bmod p\) 的指数在 \([-m,2m+1]\)。在上端点，两行的系数分别为
\[
 g\,\alpha_{b'}^{2m}\frac{2B_{6m}}{(2m)!(6m)(4m)!},\qquad
 -mg\,\alpha_{b'}^{2m}\beta_{b'}\frac{2B_{6m+2}}{(2m)!(6m+2)(4m+2)!}.
\]
所有分母在 \(p\) 处可逆。这些式子取 \(x(kz),x(z),x(b'z)\) 的有限 Laurent 乘积的常数项，所需极阶至多 \(6M+2\le p-3\)。[有限迹及两个最高系数，第 3 节式 (3)–(5)](SECOND_CASE_FIRST_ROOT_AND_PRIME_DIVISOR_RANK.md)

两边的首端参数满足
\(\alpha_{t^2}/\alpha_t=1+t^{-2}\)，
\(\beta_{t^2}/\beta_t=(1+t^{-4})/(1+t^{-2})\)。第一条边的自变量为 \(q\)，第二条为 \(\lambda^2q\)。因此差向量的偶行在 \(q^{2m}\) 处相对第一条边的因子恰为 \(Z^{2m}-1\)，奇行在 \(q^{2m+1}\) 处的因子为 \(C_tZ^{2m}-1\)。取 (1) 点出的全部行，连同常数行，其非零最高次数互异。统一乘以 \(q^M\) 后各次数至多 \(3M+1<g\)，故在 \(H\) 上的评值线性无关。第 2 节表明这些行都消去模 \(p\) 的 \(g-\rho\) 维整核，因而 (1) 的右端至多为 \(\rho-1\le s_d\)。

一般置 \(n=\operatorname{ord}_p(Z^2)\)。偶行至多损失 \(\lfloor M/n\rfloor\) 个 \(m\)，奇行至多损失 \(\lceil M/n\rceil\) 个，因为方程 \(C_t(Z^2)^m=1\) 的解若存在就同属一模 \(n\) 的剩余类。两类 Bernoulli 指标互不相同，因不规则所损失的行总数至多 \(|J|\)。当 \(d\ge5\) 固定时，令 \(\xi=e^{2\pi i/d}\)，\(z=(\xi+\xi^{-1})(2+\xi+\xi^{-1})\)。有 \(1<z\le8\)，因为 \(d\ge5\)，且每个复共轭绝对值至多 8。取 \(\mathbf Q(\xi)\) 的一个 \(p\) 上素使 \(\xi\mapsto t\)，则 \(z\mapsto Z\)。非零整数 \(|N(z^{2n}-1)|\) 被 \(p\) 整除且至多 \((8^{2n}+1)^{\varphi(d)}\)，故
\[
 n\ge\frac{\log p/\varphi(d)-\log2}{2\log8}.
\]
特别对固定 \(d\ge5\)，(1) 给 \(s_d\ge2M-|J|-O_d(M/\log p+1)\)。奇阶三时两条边是互为倒数的共轭，正是 \(Z=-1\) 的退化情形。

若 \(d=5\)，令 \(x=t+t^{-1}\)。由 \(\Phi_5(t)=0\) 得 \(x^2+x-1=0\)，故 \(Z=x(2+x)=1+x,\ Z^2-Z-1=0\)。又 \(1+t=-t^3 Z\)，而 \(C_tZ=(1+t)^4(1+t^{-4})=(1+t)^5\)，所以 \(C_t=-Z^4\)。奇行消失条件成为 \((Z^2)^{m+2}=-1\)，当 \(n\) 奇时无解。因 \(p\equiv1\bmod5\)，\(p\) 在 \(\mathbf Q(\sqrt5)\) 分裂，\(\phi^2\) 在两分支的约化分别为 \(Z^2\) 及 \(Z^{-2}\)。两者 \(n\) 次幂均为一，故
\[
             p^2\ \bigm|\ |N(\phi^{2n}-1)|
                       =\phi^{2n}+\phi^{-2n}-2<\phi^{2n}.
\]
这证明 (2) 及所述严格阶数下界。结论约束的是原高因子 \(u\) 的不同素数；由任意后继重新得到一条全局实根，还需要相应状态自身的算术条件。

## 4. 同一奇阶子群的全部分母及逐素抵消【本稿推导】

设整数点仍如上，令 \(D\subset\mathbf F_p^\times\) 为奇数阶 \(d\ge5\) 的子群，\(t\) 是其生成元。若 \(n_1/n_t\in F^{\times p}\)，则对每个 \(a\in D\) 都有唯一 \(r_a\in F\) 使 \(r_a^p=n_1/n_a\)。这是因为所有坐标共轭满足 \(\sigma_b n_a=n_{ba}\)，进而 \(r_{ab}=r_a\sigma_a r_b\)。在每个 \(q\ne p,\ q\mid u\) 上，\(n_a\equiv-AB\ne0\)，所有 \(r_a\) 都是单位且约化在 \(\mu_p\) 中。记 \(f_q=\operatorname{ord}_p(q)\)。

在 \(f_q\) 为奇数且 \(d\mid f_q\) 时，在 \(K\) 中固定任一 \(\mathfrak P\mid q\)。把 \(r_a\bmod\mathfrak P\) 写为 \(\bar\zeta^{s_a}\)。在此分支 \(\sigma_t\) 是算术 Frobenius 的某个幂，故 \(s_{ta}=s_t+t s_a\)，从而
\[
                         s_a=c_{\mathfrak P}(1-a)\quad(a\in D).       \tag{4}
\]
取 \(c_{\mathfrak P}=s_t/(1-t)\) 即可。换成同一实素上由复共轭交换的另一复素时，所有相位同时变号，对实标签没有影响。这也说明 \(c_{\mathfrak P}=0\) 时该素在每个后继都分给高因子。[圆分域中 Frobenius 与剩余次数](https://janschuetz.perso.math.cnrs.fr/lehre/ANT.pdf#page=39)

固定 \(a_0\in D\setminus\{1\}\)。用 \(d_{a,i}\) 表示首边 \((1,a)\) 在 §1 的正数 \(D_{a',i}\)，下标改为实际元素 \(a\)。对 \(a\ne1,a_0,\ k\in H\)，写
\[
 z_{a,k}=\frac{d_{a,(1-a)k}}{d_{a_0,(1-a_0)k}},\qquad
 E_d=\{q\ne p:q\mid u,\ f_q\text{ 为奇数},\ d\nmid f_q\}.
\]
由 (4) 两个分配在每个合格实素都同时匹配或同时失配，匹配时原重数相同。偶数阶的素本已不能进入非高因子，故 \(z_{a,k}\) 仅由 \(E_d\) 中的有理素支撑，且
\[
 z_{a,k}=\prod_{q\in E_d}q^{\,f_q v_q(u)e_{a,k,q}},\qquad
 \sum_k|e_{a,k,q}|\le 2g/f_q .                                      \tag{5}
\]
这里 \(e_{a,k,q}\) 是两个非负分配数之差。单个 \(q\) 对全部分母给出同一条长向量，不能按分母分别计数。

## 5. 只计满足指定分裂条件及赋值上界的素数【本稿推导】

设 \(p\ge29,\ 1\le j\le M=\lfloor(p-5)/6\rfloor\)，\(V=2pv_p(C)-3\)，令
\[
 N=2j+1,\quad L_j=NV+11j+7,\quad
 \lambda_q=v_p(q^{p-1}-1)+v_p(v_q(u)),\qquad E_{d,j}=\{q\in E_d:\lambda_q\le L_j\}.
\]
对于 \(a\in D\setminus\{1\}\)，令 \(x=a+a^{-1}\)，在 \(\mathbf F_p\) 置
\[
 A_a=(x-2)^3(x+2),\qquad U_a=-x(x-2).
\]
二者均非零，因 \(D\) 阶为奇数。用 \(J_j\) 表示不规则指标中实际落在 \(\{6m,6m+2:1\le m\le j\}\) 的集合。则有
\[
\begin{split}
 |E_{d,j}|\ \ge\
 &\#\{1\le m\le j:6m\notin J_j,\ a\mapsto A_a^m\text{ 非常数}\}\\
 +{}&\#\{1\le m\le j:6m+2\notin J_j,\ a\mapsto U_a A_a^m\text{ 非常数}\}.       \tag{6}
\end{split}
\]
所有函数的定义域是 \(D\setminus\{1\}\)。特别，\(|E_{d,j}|\ge j-|J_j|\)。

**有限精度足以给出确切消元。** 把 \((a,k)\) 全部作为列，以全一行为首行，对每个 \(q\in E_{d,j}\) 取 \((e_{a,k,q})_{a,k}\) 一行，记所得矩阵的有理秩为 \(\rho\)。列数 \(l=(d-2)g<p^2\)。由 (5) 每行的欧氏范数小于 \(p^{3/2}\)，包含全一行。若 \(\rho>2j\)，已有 \(|E_{d,j}|\ge2j\)。否则按 §2 的整核基构造，可取基向量 \(b\) 满足 \(\max|b_{a,k}|\le l p^{3\rho/2}<p^{2+3\rho/2}\)。整核饱和，约化仍有维数 \(l-\rho\)。

以 \(G_{a,k}(Y)=L_{a,(1-a)k}(Y)-L_{a_0,(1-a_0)k}(Y)\) 表示 §2 所用的两项迹之差，仍按实际元素标记边。对 \(Y_0=-(A+B)^2/(pAB)\)，共同常数 \(R\) 给出 \(G_{a,k}(Y_0)=2p\log_p z_{a,k}\)。由于 \(v_p(\log_p q)=v_p(q^{p-1}-1)\)，(5) 以及 \(b\) 消去所有浅层行，给出
\[
                    v_p\!\left(\sum b_{a,k}G_{a,k}(Y_0)\right)\ge L_j+2 .
\]
写 \(c_n=[Y^n]\sum b_{a,k}G_{a,k}\)。若低于 \(n\) 的系数均为零，§2 的单边估值给
\[
 v_p(c_n)\ge\min\{L_j+2-nV,\ V-4(n+1)/(p-1)\}\qquad(1\le n\le N).
\]
第一项至少 \(11j+9\)，第二项严格大于 \(2p-5\)。而 \(11j+9\le 2p-5\)，本处使用 \(p\ge29\)。又 \(n!c_n\) 为有理整数，满足
\[
 |n!c_n|\le 2lg\,\max|b_{a,k}|\,p^{3n}n!
                 <p^{5+3\rho/2+4n}\le p^{11j+9}.
\]
整除性和绝对值相合，故 \(c_n=0\)。归纳得到截至 \(N\) 的精确等式，从而偶行及先除 \(p\) 的奇行均消去约化整核。

**同时利用所有分母的最高项。** 在每个 \(a\)-区块视 \(y=k^2\) 为变量。由 §3，变换 \(k\mapsto(1-a)k\) 后，偶行和奇行最高项中依赖于 \(a\) 的因子分别是 \(A_a^m\) 与 \(U_a A_a^m\)。确实
\[
 (a^{-2}-1)^2(1-a)^4=(x-2)^3(x+2),\qquad
 -(1+a^{-2})(1-a)^2=-x(x-2).
\]
相减后，(6) 所计的每一行在至少一个区块上保留其最高项。与全一行一起，所得最高次数两两不同。若有非平凡线性关系，在最高次行能读出的区块比较该系数即矛盾，因为各区块统一乘 \(y^j\) 后次数至多 \(3j+1<g\)，而 \(y\) 取遍 \(g\) 个平方。其行数至多 \(\rho-1\)，证明 (6)（全一行单独占一维）。

令 \(h_D\) 为所有 \(A_a/A_{a_0}\) 在 \(\mathbf F_p^\times\) 中生成的子群的阶。如果 \(h_D\ge2\)，偶行只会因最高项相消而损失 \(\lfloor j/h_D\rfloor\) 个。奇行若在两个 \(m\) 相消，相除表明二者同余模 \(h_D\)，故至多损失 \(\lceil j/h_D\rceil\) 个。因此
\[
 |E_{d,j}|\ge 2j-\lfloor j/h_D\rfloor-\lceil j/h_D\rceil-|J_j|
             \ge j-|J_j| .                                          \tag{7}
\]
若 \(h_D=1\)，则 \(U_a\) 非常数。事实上 \(x\) 取 \((d-1)/2\) 个值，超过二个时由二次式即知。\(d=5\) 时两个 \(x\) 的和为 \(-1\)，若 \(-x(x-2)\) 的值相同则其和为 \(2\)，与 \(p\ge29\) 矛盾。此时全部奇行的首项都保留，得同一下界。另由四次式 \(A_a\) 每个值至多来自四个 \(x\)，有 \(h_D\ge\lceil(d-1)/8\rceil\)。这使 (7) 在大的开根子群上接近 \(2j-|J_j|\)。

**完全分裂素推论。** 若 \(g=(p-1)/2\) 本身是素数且 \(p\ge29\)，整数起点任一不同标签的实根经过共轭即生成整个 \(H\) 上的根。在 \(\mathbf F_p^\times\) 取唯一的 \(g\) 阶子群作为 \(D\)，其像等于 \(H\)。于是 \(E_d\) 中所有 \(q\) 都满足 \(q\equiv1\bmod p\)。因 \(h_D\ge(g-1)/8\)，有 \(M/h_D<8/3\)，(7) 给
\[
 \#\{q\mid u:q\equiv1\bmod p,\ \lambda_q\le (2M+1)V+11M+7\}
                       \ge 2M-5-|J_M| .                              \tag{8}
\]
式 (8) 与 \(M-|J_M|\) 可取较强者。若由独立的圆分论证已知存在首根，而这些完全分裂素不足，第二情形整数反例即被排除。对一般后继，\(n_a\) 未必是同一有理起点的标签共轭，(4) 与 \(G_{a,k}(Y_0)\) 的有理参数推导均须重验。第一情形整数起点没有这里的野素深度，故 (6)–(8) 只用于第二情形。
