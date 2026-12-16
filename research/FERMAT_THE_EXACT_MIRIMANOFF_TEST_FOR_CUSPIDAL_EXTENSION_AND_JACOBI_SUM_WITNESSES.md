# 第一情形全尖点延拓的逐权充要条件与三次轨道的二次域检验

设 \(p\ge5\)，\(K=\mathbf Q(\zeta_p)\)，\(\Delta=\operatorname{Gal}(K/\mathbf Q)\)，\(K_\pi=\mathbf Q_p(\zeta_p)\)。给定第一情形剩余 \(T=-a/c\bmod p\ne0,1\)。本文在能通过三侧权一检验的 \(\mathbf Q_p\) 局部点上，刻画其相对全部尖点的纤维何时来自一个野外不分歧的全局扭曲。特别地，在 \(T^2-T+1=0\) 的轨道上，若 \(p\equiv1\bmod12\)，实二次域 \(\mathbf Q(\sqrt p)\) 的一个单位便能给出排除；若 \(p\equiv7\bmod24\)，相应实二次域是 \(\mathbf Q(\sqrt{3p})\)。具体单位条件见第 5、6 节。经典 Mirimanoff 同余、反射公式与 Jacobi 和的类群理论分别已有文献。本文把它们用于指定野处纤维的延拓，并显式求出两个二次域条件的适用范围。[全尖点延拓，§6](FERMAT_FULL_CUSPIDAL_DESCENT_AND_SECOND_CASE_CLASS_MAP.md) · [Gras 的经典同余与反射论述](https://arxiv.org/abs/1103.4458) · [Anglès–Nuccio 的 Jacobi 和理论](https://arxiv.org/abs/0802.1645)

## 1. 指定野处纤维的完整逐权检验

写 \(A=\mathrm{Cl}(K)\{p\}\)，\(a_i=\dim_{\mathbf F_p}(A/pA)_{\omega^i}\)，对偶数 \(2\le k\le p-3\) 置 \(r=p-k,\ \delta_k=a_r-a_k\)。取所有有向坐标对的比
\[
 \mathcal T=\{T,\,1-T,\,1/T,\,1/(1-T),\,-T/(1-T),\,-(1-T)/T\},\qquad
 M_m(x)=\sum_{n=1}^{p-1}n^{m-1}x^n.
\]
权一的三个归一化已由三侧局部条件指定；在一个共同有理射影尺度下取实际 \(\mathbf Q_p\) 点 \((a,b,c)\)。其全尖点纤维满足上述延拓的充要条件为

1. \(a+b,b+c,c+a\) 在 \(\mathbf Q_p^\times/\mathbf Q_p^{\times p}\) 的类相等；
2. 对每个偶 \(k\) 以及所有 \(x\in\mathcal T\)，有
   \[
   \begin{array}{ll}
     M_{p-k}(x)=0 &\text{若 }\delta_k=0,\\
     M_k(x)=0 &\text{若 }\delta_k=1.
   \end{array}                                                     \tag{1}
   \]

证明。令 \(V\subset K^\times/K^{\times p}\) 为非野赋值均被 \(p\) 整除的全局类，\(L=\operatorname{loc}_\pi V\)。Hilbert 配对在 \(H=K_\pi^\times/K_\pi^{\times p}\) 上完美，权 \(j\) 与 \(1-j\) 配对。全局互反给 \(L\subset L^\perp\)，因为非野处两参数的赋值均为 \(p\) 倍数。在内权，伪单位的局部维数为 \(\dim L_k=1-\delta_k,\ \dim L_r=\delta_k\)。容许额外的野赋值只改变平凡权，因为赋值目标是平凡模，且 \(v_\pi(p)=p-1\) 模 \(p\) 非零。范数及延拓给平凡权普通类群与有理数域相同。普通伪单位的平凡权也为零，因为单位的平凡权为零。普通伪单位局部化核的 Kummer 对偶遂给权一普通类群为零。因此 \(L_0=\langle[p]\rangle,L_1=\langle[\zeta_p]\rangle\)。局部单位过滤给 \(\dim H_0=\dim H_1=2\)，每个内权一维。所得 \(\dim L=(p+1)/2\) 即给 \(L^\perp=L\)。[反射公式及其证明](FIRST_CASE_PAIRED_SPECTRUM.md)

全尖点判据要求各已在 \(O=(1:-1:0)\) 归一化的切线比与 \(L\) 配对为零，等价于这些切线比皆在 \(L\)。在 \(O\) 取出的首项只含 \(\pm1,\pm\zeta^i,1-\zeta^j,p^{\pm1}\) 的乘积，均为野外单位，去掉这些常数不改变对 \(L\) 的从属性。固定一条有理切线作分母。对 \(u\ne0\) 有 \(N_{K_\pi/\mathbf Q_p}(x+\zeta^u y)=(x^p+y^p)/(x+y)=-z^p/(x+y)\)。除以 \(p-1\) 的范数投影表明它在平凡权的类正是 \([x+y]\)，与 \(u=0\) 相同。各比是单位，平凡权的单位在 \(\langle[p]\rangle\) 中只能为零。这给条件 1。有理分母没有权一分量；共轭商在权一为倍乘二，三族的初始权一检验正要求它们投影入 \(\langle[\zeta]\rangle\)，同族其余切线由 Galois 作用给出。[权一提升，§3](FERMAT_FINITE_RANGE_AND_GLOBAL_TWISTS_OF_THE_THREE_SIDE_SIEVE.md)

对于内权 \(2\le m\le p-2\)，在 \(\mathcal O_{K_\pi}/(\pi^{p-1})=\mathbf F_p[\pi]/(\pi^{p-1})\) 作截断代换 \(1+\pi=\exp Z\)，单位除去常数再取截断对数。第 \(m\) 系数 \(d_m\) 是模 \(p\) 次幂的加法函数；\(\sigma_i\) 将它乘 \(i^m\)，它在 \(1+\pi^m\) 上非零。这只用有限级形式坐标。取 \(v=-y/x\)，对有理函数 \((1-v\exp Z)/(1-v)\) 先对 \(Z\) 求导再展开几何级数，得到
\[
 d_m(x+\zeta y)=-\frac{M_m(v)}{m!(1-v^p)}
                 =-\frac{M_m(v)}{m!(1-v)}.                         \tag{2}
\]
第一式先在 \(\mathbf F_p(v)\) 中成立，因为 \(n^{m-1}\) 模 \(p\) 周期且 \(p\mid n\) 的项为零，再代入 \(v\in\mathbf F_p\setminus\{0,1\}\)。对 \(u\ne0\) 系数乘 \(u^m\)。每一切线除以固定有理分母在内权保持原读数，而 \(M_m(1/v)=(-1)^{m-1}v^{-1}M_m(v)\)。结合 \(L\) 的维数即得 (1)。尖点的主关系使部分读数相关；上述证明直接检验生成全覆盖的全部切线比，对关系的独立性没有额外要求。

## 2. 标准圆分单位与经典条件的重合

取 \(u_a=\zeta^{(1-a)/2}(1-\zeta^a)/(1-\zeta)\)，指数按模 \(p\) 解释。以 \(Z\) 作上述参数，展开 \(\log((\exp(aZ)-1)/(a(\exp Z-1)))\) 得
\[
 d_k(u_a)=\frac{(a^k-1)B_k}{k\,k!}\qquad(2\le k\le p-3,\ k\text{ 偶}).
\]
因 \(k<p-1\)，存在 \(a^k\ne1\)。这些单位在此权恰好给出 \(B_kM_{p-k}(x)=0\) 的经典 Mirimanoff 条件。若 \(p\mid B_k\)，它们全部局部为零。式 (1) 此时使用的究竟是哪一侧，取决于反射差；若 \(\delta_k=1\)，必有 \(p\mid B_k\)，由奇权类群上的 Stickelberger 消去即得。既有双侧反射工作已对实际费马坐标给出相同的允许方向；这里额外得到指定局部点延拓的充分性。[双侧反射谱](FIRST_CASE_PAIRED_SPECTRUM.md) · [Gras，§3](https://arxiv.org/abs/1103.4458)

## 3. 一族可以直接计算的奇权伪单位

设素数 \(\ell\equiv1\bmod p\)，选原根 \(g\bmod\ell\)，取 \(\chi(g)=\zeta\)，在 0 处令 \(\chi=0\)。置 \(J=\sum_{x\in\mathbf F_\ell}\chi(x)\chi(1-x)\)，\(\xi=g^{(\ell-1)/p}\)，标记 \(\mathfrak l=(\ell,\zeta-\xi)\)。Jacobi 和的标准范数 \(J\bar J=\ell\) 由 Gauss 和的乘法及绝对值公式得到。在 \(\zeta\mapsto\xi^a\) 的素处，\(J\) 等于 \(\sum_x x^{ae}(1-x)^{ae}\bmod\ell\)，其中 \(e=(\ell-1)/p\)。次数小于 \(\ell-1\) 时和为零；次数达到 \(\ell-1\) 后仅 \(x^{\ell-1}\) 有贡献，其系数为非零二项式。因此
\[
 (J)=\mathfrak l^\Theta,\qquad \Theta=\sum_{a=1}^{(p-1)/2}\sigma_a^{-1},
 \qquad c_r=\sum_{a=1}^{(p-1)/2}\omega(a)^{-r}\in\mathbf Z_p .
\]
取 \(E\in\mathbf Z[\Delta]\) 提升模 \(p\) 的 \(\omega^r\) 幂等元。若 \(p\mid c_r\)，则 \(E\Theta\) 的每个整系数都被 \(p\) 整除，故 \(\beta_{\mathfrak l}=J^E\) 为奇权伪单位类。特别地，\(p\mid B_k\) 足以，因为 Faulhaber 半和给
\[
 c_r\equiv\sum_{a=1}^{(p-1)/2}a^{k-1}
       \equiv (2^{1-k}-2)B_k/k\pmod p.
\]
把 \(J\) 写作从离散对数求出的整多项式 \(J(X)\) 在 \(\zeta\) 的值，\(J(1)=\ell-2\) 是 \(p\) 单位。定义
\[
 j_r(\mathfrak l)=[Z^r]\log(J(\exp Z)/J(1))\bmod p.
\]
它也等于 \(d_r(J^E)\)。在 \(p\mid c_r\) 的前提下，\(J^E\) 是伪单位，故 \(j_r(\mathfrak l)\ne0\) 推出 \(\delta_k=1\)，全轨道必须有 \(M_k(x)=0\)。例如 \(p=5,k=2,\ell=11,g=2\) 时 \(c_3\equiv3\bmod5,\ j_3=1\)，但 \(\delta_2=0\)，说明该前提不能删去。

当 \(v_p(c_r)=1\) 时，这一族给出全部该权伪单位。事实上 \(A_r=e_rA\) 被 \(c_r\) 消去，因为 \(\Theta\mathfrak l\) 为主且分裂素 \(\mathfrak l\) 的投影遍历 \(A_r\)。后一句可在 \(K\) 的 Hilbert \(p\) 类域对 \(\mathbf Q\) 应用 Chebotarev，取 Frobenius 属于 \(\operatorname{Gal}(H/K)\) 并选择标记。奇 \(r\ne1\) 没有全局单位贡献，故以 \(p\) 次理想根的类把该权伪单位与 \(A_r[p]\) 等同。在此等同下
\[
 [(\beta_{\mathfrak l})^{1/p}_{\mathrm{ideal}}]
            =(c_r/p)e_r[\mathfrak l].
\]
确实根理想为 \(\mathfrak l^{E\Theta/p}\)，作 \(r\) 投影后还有因子 \(\omega^r(E)\equiv1\bmod p\)，在该 \(p\) 挠类上可去掉。此处 \(A_r[p]=A_r\)，且 \(c_r/p\) 可逆，遍历性给满射。若 \(\delta_k=1\)，局部化到一条非零线，故 \(j_r\ne0\) 的素在完全分裂有理素中相对自然密度为 \(1-1/p\)；若 \(\delta_k=0\)，则一个也没有。非零性在共轭下保持，故计有理素不会改变比例。结论的单位深度假设是 \(v_p(c_r)=1\)。文献已系统研究 Jacobi 和的奇部与类群；本节给出固定的 \(J(\chi,\chi)\)、标记、取整及首位算法。[Anglès–Nuccio，§§2–4](https://arxiv.org/abs/0802.1645)

| \(p\) | \(k\) | \(\ell\) | \(g\) | \(c_r/p\bmod p\) | \(j_r(\mathfrak l)\) | 初步野候选数 | 加该权后 |
|---:|---:|---:|---:|---:|---:|---:|---:|
|37|32|149|2|24|12|2|2|
|59|44|709|2|7|21|12|0|
|67|58|269|2|54|59|2|2|
|101|68|607|3|23|22|0|0|
|103|24|619|2|47|19|2|2|
|131|22|263|5|86|99|0|0|

初步候选只要求 \(T^p+(1-T)^p=1\bmod p^2\)。例如 \(p=59\) 只凭 \(\ell=709\) 这一伪单位就排除两个六点轨道。这十二个候选也已由此前三侧权一条件排除。表内没有扩大历史上已证费马指数范围。[有限域与 Bernoulli 复算](verify_cuspidal_mirimanoff_jacobi_witnesses.py) · [野处三侧筛](FERMAT_FINITE_RANGE_AND_GLOBAL_TWISTS_OF_THE_THREE_SIDE_SIEVE.md)

## 4. 三次轨道的全体内权

设 \(T^2-T+1=0\)，故 \(p\equiv1\bmod6\)。\(\chi_{-3}\) 为模三的非平凡 Dirichlet 字符。对 \(2\le m\le p-2\) 有
\[
 \begin{split}
 M_m(T)&=(T-1)(2^m-1)(3^m-1)B_m/(2m),&&m\ \text{偶},\\
 M_m(T)&=(T-1)(2T-1)(2^m+1)B_{m,\chi_{-3}}/(2m),&&m\ \text{奇}.
 \end{split}                                                       \tag{3}
\]
写 \(p=6h+1\)，把 \(n\) 按 \(6j+a\) 分组，\(1\le a\le6,\ 0\le j<h\)。Faulhaber 与 \(h\equiv-1/6\) 给
\[
 M_m(T)=6^{m-1}(T-1)\sum_{a=1}^6 T^a B_m(a/6)/m.
\]
偶次用 \(B_m(1-x)=B_m(x)\)，和化为 \(B_m+B_m(1/6)-B_m(1/3)-B_m(1/2)\)。奇次时和为 \((2T-1)(B_m(1/6)+B_m(1/3))\)。应用二、三等分的 Bernoulli 分布恒等式，以及奇次 \(B_{m,\chi_{-3}}=2\cdot3^{m-1}B_m(1/3)\)，即得 (3)。所用分母都在 \(p\) 处可逆。

因此在这个轨道，任何 \(\delta_k=1\) 的反射侧检验都自动成立。全部内权检验恰要求每个 \(\delta_k=0\) 的偶指标都有 \((2^{p-k}+1)B_{p-k,\chi_{-3}}\equiv0\bmod p\)。对该轨道继续寻找同一奇权内的 Jacobi 伪单位无法加强这一判据。

## 5. 判别式 \(-3p\) 的类数与实二次单位

设 \(p\equiv1\bmod12\)，取 \(k=(p-1)/2,\ m=p-k=(p+1)/2\)。设 \(h(D)\) 为基本判别式 \(D\) 的普通二次类数，则
\[
 M_m(T)=-\tfrac12 h(-3p)(T-1)(2T-1)(2^m+1)\ne0\pmod p.           \tag{4}
\]
令 \(\lambda(n)=(n/p)\)，判别式 \(-3p\) 的奇特征为 \(\eta=\chi_{-3}\lambda\)。Dirichlet 的虚二次类数公式给 \(B_{1,\eta}=-h(-3p)\)。在 \(B_{1,\eta}=(3p)^{-1}\sum_{a=1}^{3p}a\eta(a)\) 中写 \(a=b+tp,\ 1\le b\le p,\ 0\le t\le2\)。固定 \(b\) 的三个 \(\chi_{-3}\) 之和为零，而 \(\sum_t t\chi_{-3}(b+t)\) 在 \(b\equiv0,1,2\bmod3\) 时依次为 \(-1,-1,2\)。所以有整等式及模 \(p\) 等式
\[
 -h(-3p)=\sum_{\substack{1\le b<p\\b\equiv2\ (3)}}\lambda(b)
 \equiv \frac{3^{m-1}}m\big(B_m(1/3)-B_m(2/3)\big)
 =B_{m,\chi_{-3}}/m .
\]
这里把 \(\lambda(b)\) 替为 \(b^{m-1}\)，对 \(3j+2\) 求和即得中式。判别式 \(-3p\) 的约化正定型第一个系数 \(a\le\sqrt p\)，中系数 \(b\) 为奇且 \(|b|\le a\)，故 \(0<h(-3p)\le\sum_{a\le\sqrt p}(a+1)\le(p+3\sqrt p)/2<p\)。又 \(2^m=2(2/p)\)，且 \(2T-1\ne0\)。式 (3) 给出 (4)。

由 (1)、(4)，此轨道的中间两权通过当且仅当 \(\delta_k=1\)。写 \(F=\mathbf Q(\sqrt p)\)，\(\epsilon=(u+v\sqrt p)/2\) 为其基本单位。进一步有
\[
 \delta_k=1\quad\Longleftrightarrow\quad p\mid v.                  \tag{5}
\]
因为 \([K:F]\) 与 \(p\) 互素，范数及延拓使二次特征的 \(p\) 类群、单位模 \(p\) 由 \(F\) 给出。实二次域中 Minkowski 界 \(X=\sqrt p/2\) 保证每个普通类有范数 \(n\le X\) 的整理想。各 \(n\) 上理想数至多 \(d(n)\le n\)，故 \(h(p)\le X(X+1)/2<p\)。因而 \(L_k\) 由这一个基本单位生成。其共轭比 \((u+v\sqrt p)/(u-v\sqrt p)\) 的差一若 \(p\nmid v\) 在 \(K_\pi\) 恰有赋值 \(k\)，若 \(p\mid v\) 则该比属于 \(U_{p+1}\) 已为 \(p\) 次幂。这里 \(p\nmid u\)，共轭比与基本单位的平方仅差符号。故 \(\dim L_k\) 在两情形分别为一和零，这证明 (5)。按经典 Ankeny–Artin–Chowla 同余，(5) 也可表为 \(p\mid B_{(p-1)/2}\)；上述论证无需假设对所有素数的非消失。[Marko，导言中的经典同余](https://www.impan.pl/shop/publication/transaction/download/product/83190)

实际检验只需找到任一单位 \((u+v\sqrt p)/2\) 满足 \(p\nmid v\)。例如 \(p=a^2+4,\ 3\mid a\) 的奇素值有单位 \((a+\sqrt p)/2\)，该族的三次轨道全部排除。这里没有使用该多项式取素数值无穷多的命题。

## 6. \(p\equiv7\bmod12\) 的实二次单位与因子 \(1+(2/p)\)

取 \(r=(p-1)/2\) 奇，\(k=p-r=(p+1)/2\)。则 \(\delta_k=0\)。事实上 \(A_r\) 经范数及延拓来自 \(\mathbf Q(\sqrt{-p})\)；其约化型计数给 \(h(-p)\le(X^2+3X)/2<p,\ X=\sqrt{p/3}\)。于是 (1) 的这一对只要求 \(M_r(T)=0\)。设 \(\epsilon_D=(u+v\sqrt D)/2\) 为基本判别式 \(D=3p\) 的实二次域基本单位。该中间权的精确结果为
\[
 \begin{array}{ll}
 p\equiv7\bmod24: &M_r(T)=0\ \Longleftrightarrow\ p\mid v,\\
 p\equiv19\bmod24:&M_r(T)=0\quad\text{恒成立}.
 \end{array}                                                       \tag{6}
\]

证明。取 \(\rho=e^{2\pi i/3}\)，\(\zeta=e^{2\pi i/p}\)，置 \(\lambda(n)=(n/p)\)，并在 \(\mathbf Q(\rho,\zeta)\) 中定义
\[
 U(s)=\prod_{n=1}^{p-1}(1-s\zeta^n)^{\lambda(n)}.
\]
选 \(p\) 上一个嵌入使 \(s=-\rho^2\) 约化到给定的 \(T\)，这可以做到，因为 \(p\equiv1\bmod3\)，两个选择给两根。局部底域因此仍是 \(K_\pi\)。在局部 \(p\) 次幂类中，\(U(s)\) 等于 \(1-s\zeta\) 的二次特征投影乘 \(p-1\)；由 (2)，\(U(s)\) 可开根当且仅当 \(M_r(T)=0\)。因 \(\lambda(-1)=-1,\ \sum_n\lambda(n)=0,\ \sum_n n\lambda(n)=0\bmod p\)，把 \(n\) 换为 \(-n\) 得 \(U(\rho^{-1})=U(\rho)^{-1}\)。对每个因子用 \(1+x=(1-x^2)/(1-x)\)，再把 \(2n\) 换元，有
\[
 U(-\rho^2)=U(\rho)^{\lambda(2)}/U(\rho^2)=U(\rho)^{1+\lambda(2)}.
\]
这给出 \(p\equiv19\bmod24\) 的恒零。

判别式 \(D=3p\) 的本原偶字符为 \(\eta=\chi_{-3}\lambda\)。取 \(\zeta_D=\exp(2\pi i/D)\)。Dirichlet 的实二次乘积公式给
\[
 C=\prod_{a\in(\mathbf Z/D)^\times}(1-\zeta_D^a)^{\eta(a)}
   =\epsilon_D^{-2h(D)}.
\]
确实合并 \(a,-a\) 有 \(C>0\)，其对数等于 \(-\sqrt D\,L(1,\eta)=-2h(D)\log\epsilon_D\)。取 \(a=ip+3n\bmod 3p\)（\(i=1,2\)），有 \(\zeta_D^a=\rho^i\zeta^n,\ \eta(a)=\chi_{-3}(i)\lambda(3)\lambda(n)\)。故 \(C=(U(\rho)/U(\rho^2))^{\lambda(3)}=U(\rho)^{2\lambda(3)}\)。Minkowski 界 \(X=\sqrt{3p}/2\) 及 \(h(D)\le X(X+1)/2<p\)（\(p\ge7\)）保证指数 \(2h(D)\) 可逆。当 \(p\equiv7\bmod24\) 时，\(U(-\rho^2)=U(\rho)^2\) 在野处可开根当且仅当 \(\epsilon_D\) 可开根。取基本单位与其共轭之比，若 \(p\nmid v\) 则其差一的赋值恰为 \((p-1)/2\)，若 \(p\mid v\) 则它属于 \(U_{p+1}\)。这一步用到 \(\sqrt{3p}\in K_\pi\)，因全局已处于 \(\mathbf Q(\rho,\zeta)\) 且 \(p\) 分裂于 \(\mathbf Q(\rho)\)。这证明 (6)。[实二次类数公式的乘积形式](https://www.math.ac.cn/xshd/xshy/2019/202512/P020251201583020172478.pdf#page=10)

例如 \(p=3b^2+4\) 为奇素数时 \(p\equiv7\bmod24\)，且 \(((3b^2+2)+b\sqrt{3p})/2\) 为范数一单位，\(p\nmid b\)。因此这些素值的三次轨道均被排除，无须先求基本单位。连同第 5 节，四个允许的模 24 剩余类中，\(1,13\) 受 \(\mathbf Q(\sqrt p)\) 的单位检验，\(7\) 受 \(\mathbf Q(\sqrt{3p})\) 的单位检验，\(19\) 在所取中权无障碍。其余内权在四类中仍受 (1)、(3) 约束。

在此前 \(p\le10000\) 的三侧野处计数中，只有 \(p=13,181,2521\) 的三次轨道有候选。其较小根 \(T=4,49,676\) 的 \(M_{p-2}\) 分别为 \(4,18,1038\)，因 \(B_2=1/6\) 非零，仅这一个显式实圆分单位权已经阻止全部六点的野外不分歧延拓。它们此前另有 \(2\) 处障碍。复算对 \(p<200\) 的全部 21 颗 \(p\equiv1\bmod6\) 素数检验 (3) 的所有内权，对 \(p<3000\) 的全部 99 颗 \(p\equiv1\bmod12\) 素数从约化型数及 Legendre 和两路核对 (4)。[可执行证书](verify_cuspidal_mirimanoff_jacobi_witnesses.py)

## 7. 含三阶或四阶比的六点轨道

设 \(p\equiv1\bmod4,\ m=(p+1)/2\)。若 \(\mathcal T\) 中有阶 \(d=3\) 或 \(4\) 的 \(x\)，则
\[
 M_m(x)=-\tfrac12(x-1)(x-x^{-1})h(-dp)\ne0\pmod p.                \tag{7}
\]
当 \(d=3\) 时 \(p\equiv1\bmod12\)，当 \(d=4\) 时只需要 \(p\equiv1\bmod4\)。因此这些轨道要通过中间两权，必须有 \(p\mid v\)，其中 \(v\) 是第 5 节的 \(\sqrt p\) 系数。条件 \(p\nmid v\) 排除该类的所有指定纤维。若 \(p>7\)，各轨道都有六个不同点：三点退化轨道的非平凡比为 \(2,1/2,-1\)，其中有三阶或四阶只可能在 \(p=7,5\)；二点退化的两个比都有六阶。

证明。令 \(\chi=\chi_{-d}\) 为模 \(d\) 的本原奇二次字符。仿照 (3)，按 \(n=dj+a\) 求和，并利用 \(m>1\) 为奇数，得
\[
 M_m(x)=\frac{(x-1)(x-x^{-1})}{2m}\,B_{m,\chi}.
\]
在 \(d=3,4\) 时，仅 \(a=1,d-1\) 的 Bernoulli 多项式值有贡献。\(d=3\) 的类数同余已在 (4) 证明。\(d=4\) 时 \(-4p\) 为基本判别式，\(B_{1,\chi\lambda}=-h(-4p)\)。把 \(1\le a\le4p\) 写为 \(b+tp\)。\(\sum_{t=0}^3t\chi(b+t)\) 在 \(b\equiv0,1,2,3\bmod4\) 的值为 \(-2,-2,2,2\)，故
\[
 -h(-4p)=\sum_{\substack{1\le b<p\\b\equiv2,3\ (4)}}\lambda(b)
 \equiv\frac{4^{m-1}}m\big(B_m(1/4)-B_m(3/4)\big)
 =B_{m,\chi}/m .
\]
中式对两条模四数列分别求和，端点 \(B_m(1/2)\) 相消。整等式还给出 \(0<h(-4p)\le(p-1)/2<p\)；第 5 节的模三整数和同理给 \(h(-3p)\le(p-1)/3\)。这证明 (7)。因 \(\delta_k=1\) 时 \(p\mid B_k\)，为严格证明“当且仅当”的反向，还须检验偶方向 \(M_k\)。这里对 \(k=(p-1)/2\) 偶，分别在 \(d=3,4\) 按模 \(d\) 求和。对三阶根有 \(M_k(x)=(x-1)(3^k-1)B_k/(2k)\)，对四阶根有 \(M_k(x)=(x-1)\,4^{k-1}(2-2^{1-k})B_k/k\)。两式均在 \(p\mid B_k\) 时为零，但这仅自动涵盖该根和倒数。六点轨道中其他比还须满足 \(M_k(y)=0\)。因此对**整个六点轨道**，(5) 是必要条件；对**这个比及其倒数**，(5) 是中间两权的充要条件。

若 \(p\equiv7\bmod12\) 且 \(\mathcal T\) 中有三阶比 \(x\)，均由 \(\rho\) 或 \(\rho^{-1}\) 约化。第 6 节已有 \(A_r=0,\ U(\rho)^{2\lambda(3)}=\epsilon_{3p}^{-2h(3p)}\)。直接用 \(U(\rho)\) 便得 \(M_r(x)=0\Longleftrightarrow p\mid v\)，其中 \(v\) 取自 \(\epsilon_{3p}\)。这覆盖 \(p\equiv7,19\bmod24\) 两类。故即使 \(p\equiv19\bmod24\) 时六阶比的中权恒零，三阶比仍有真实单位检验。这些判据只排除命中相应乘法阶且实二次单位局部非平凡的纤维。六点轨道的剩余四个比、其他内权以及全局扭曲上的有理点仍由各自条件控制。

在两个底数二 Wieferich 指数上也可以单独观察这些读数。对于 \(1093\)，\(649296649+19639620\sqrt{1093}\) 为范数一单位，根号系数模 \(1093\) 为 \(596\)。六阶与三阶的较小根 \(152,151\) 给 \(M_{547}=394,926\)。对于 \(3511\)，整数 Pell 方程 \(X^2-10533Y^2=1\) 的最小正解有 \(Y=483218935250901706943171425860\equiv1012\bmod3511\)。六阶与三阶的较小根 \(757,756\) 给 \(M_{1755}=2379,2825\)。这些是已知指数上不同于底数二费马商的实二次单位见证。程序对 \(p<3000\) 中 \(p\equiv7\bmod12\) 的 108 颗素数以连分数独立核对三阶、六阶局部判据，对 \(p\equiv1\bmod4\) 的 211 颗素数核对每个存在的三阶、四阶根及其类数公式。[整数与有限域复算](verify_cuspidal_mirimanoff_jacobi_witnesses.py)
