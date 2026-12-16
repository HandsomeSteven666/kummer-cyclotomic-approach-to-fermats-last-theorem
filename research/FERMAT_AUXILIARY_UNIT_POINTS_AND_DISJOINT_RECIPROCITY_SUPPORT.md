# 费马曲线的整单位点与支撑可分离的交比互反式

设 \(a^p+b^p+c^p=0\) 是本原第二情形的非零整数式，\(p\ge11,\ H=v_p(c)\ge3\)。置 \(K=\mathbf Q(\zeta)\)，\(\zeta\) 为本原 \(p\) 次单位根，\(L_H=\mathbf Q(\xi_H)\)，\(\xi_H^{p^{H-1}}=\zeta\)，\(\lambda=\zeta-1,\ \pi=1-\xi_H,\ u=c/(ap^H)\bmod p\)。采用驯符号 \((\pi_Q,h)=\chi_Q(h)\) 的约定。六次单位根交比的野符号是 \(\zeta^{-2u}\)。下面首先给出同一多项式其余根的野符号，然后让截线随整数参数变化，使不同非零符号在互不相交的有理素上取得。[六次单位根与原交比，式 (6)–(9)](FERMAT_TRIANGLE_WILD_DIFFERENCES_AND_UNRAMIFIED_CLASS_FIELD.md)

## 1. 剔去六次根后的固定整数

令 \(\Psi(X)=X^p-1-(X-1)^p\)，\(e=1+[p\equiv1\bmod6]\)，并置
\[
 B_p(X)=\frac{\Psi(X)}{pX(X-1)\Phi_6(X)^e},\qquad d=p-3-2e .
\]
\(B_p\in\mathbf Z[X]\) 首一，\(B_p(0)=B_p(1)=1\)。由二项式系数的整除性先得 \(\Psi/(pX(X-1))\) 的这些性质。六次根 \(\theta\) 满足 \(\theta-1=\theta^2\)，代入 \(\Psi'\) 得它为重根恰当 \(p=1\bmod6\)，此时 \(\Psi''(\theta)\ne0\)。任意其余重根 \(\rho\) 由 \(\Psi'(\rho)=0,\ \Psi(\rho)=0\) 得 \(\rho^{p-1}=(\rho-1)^{p-1}=1\)，复平面上只能是本原六次根。因此 \(B_p\) 无重根，且它的每个根 \(\rho\) 以及 \(\rho-1\) 都是代数整数单位。

取 \(f=\Phi_6,B_p\)，或 \(B_p\) 的任意非常数首一有理因子，写 \(d_f=\deg f\)。定义
\[
 \begin{split}
 J(x)&=\frac{(a(x-1)-c)(b\zeta(x-1)+cx)}
              {(a\zeta(x-1)-c)(b(x-1)+cx)},\\
 G_f&=\prod_{f(\rho)=0}J(\rho)\in K^\times,\qquad
 W_f(a,b)=\prod_{t=1}^{p-1}a^{d_f} f(-\zeta^t b/a)\in\mathbf Z .
 \end{split}                                                          \tag{1}
\]
这些乘积非零。事实上 \(\Psi\) 的非尖点根不为实数，且无两个不同的根相差一个 \(\mu_p\) 倍数。为证后一断言，若 \(\rho'=\zeta^i\rho\ne\rho\)，由 \(\Psi=0\) 得 \(\rho'-1=\zeta^k(\rho-1)\)，其中 \(i,k,i-k\) 均非零。故 \(\rho=(1-\zeta^k)/(\zeta^i-\zeta^k)\)。在任何复嵌入下，\(\rho,\rho'\) 到 \(0,1\) 的两段距离各相等，因此互为复共轭，\(\rho^p,(\rho-1)^p\) 均为实数。选取使 \(i-k\) 变为 \(1\bmod p\) 的嵌入，此时两段长度都是 \(\sin(r\pi/p)/\sin(\pi/p)\)，\(1\le r\le(p-1)/2\)。它们均至少为一，且任何两个不同长度之差至少是 \(2\sin(\pi/(2p))\ge 2/p\)，由相邻两项的差公式即得。因此这两实数若异号，其差的绝对值至少为二；若同号，其差的绝对值或为零，或由中值定理至少为二。这与 \(\rho^p-(\rho-1)^p=1\) 矛盾。非尖点实根也不存在，直接在 \(x<0,0<x<1,x>1\) 比较两个实数的 \(p\) 次幂即可。特别，若 \(\rho^p\) 是实数，则 \(\bar\rho\) 给出所排除的另一个根。(1) 任一因子消失都会使 \(\rho^p\) 为有理数，这证明非零性。

在每个 \(p\) 进嵌入上，因 \(\rho,\rho-1\) 都是单位，有
\[
 J(\rho)-1\sim(c/a)\lambda,\qquad
 G_f-1\sim d_f(c/a)\lambda .
\]
此处 \(\sim\) 表示比值剩余为一。直接把 \(J-1\) 通分，使用 \(b\equiv-a\bmod p\) 即得第一式；第二式还用 \(0<d_f<p\)。先取收敛的对数与指数开 \(p^{H-1}\) 次根，再代 \(1+\lambda X\) 开最后一次根，剩余式是 \(X^p-X+d_fu\)。所以在 \(L_H\) 有
\[
       \prod_{Q\nmid p}\chi_{Q,H}(\pi)^{v_Q(G_f)}
                       =\zeta^{-d_f u}\ne1 .                           \tag{2}
\]
在 \(p\) 外，若 \(J(\rho)\) 不是单位，则 \(D=a^p\rho^p+b^p\) 不是单位，且两族 \(a\zeta^r(\rho-1)-c,\ b\zeta^l(\rho-1)/\rho+c\) 各有唯一零项，重数相同。因 \(\rho,\rho-1\) 为单位且原坐标本原，这些素避开 \(abc\)。若两项下标相同，它们在交比中抵消。否则约化给 \(\zeta^{l-r}=-a\rho/b\)，故非零项的有理支撑都在 \(W_f(a,b)\)。\(p\nmid W_f\) 来自 \(f(1)=\pm1\)。当 \(f=\Phi_6\) 时 \(W_f=\Phi_{3p}(a,b)\)。当 \(f=B_p\) 时，由上段复数论证，两种 \(W_f\) 的单变量齐次化多项式互素；在某些有限特征仍可能有共同根。

## 2. 参数可选的整截线

在同一费马曲线上取第二点 \((r:-(r+1):s)\)，令整数 \(s>1,\ s\equiv1\bmod p\)，且
\[
        P_s(r)=\frac{(r+1)^p-r^p-s^p}{p}=0 .
\]
这是首一整数多项式，次数 \(p-1\)。对所有根按重数取积，令
\[
 G_s=\prod_{P_s(r)=0}
      \frac{(as-cr)(b\zeta s+c(r+1))}
           {(a\zeta s-cr)(bs+c(r+1))}\in K^\times. 
\]
只排除使分子分母有零项的有限个 \(s\)。四个结式作为 \(s\) 的多项式都不恒为零，因为在 \(s=0\) 特化时，\(P_0\) 的根均不同于 \(0,-1\)。记 \(M_{ik}(s)=c+s(a\zeta^i+b\zeta^k)\)。在整数费马等式下，
\[
 \boxed{\quad
 G_s=\prod_{i,k\in\mathbf F_p}M_{ik}(s)^{
          \boldsymbol1_{i=0}-\boldsymbol1_{i=1}
                   +\boldsymbol1_{k=1}-\boldsymbol1_{k=0}} .\quad}    \tag{3}
\]
确实，\(P_s(r)=P_s(-1-r)\)，且 \(\prod_r (hs-cr)=((hs+c)^p-(hs)^p-(cs)^p)/(pc)\)。取 \(h=a\zeta^i\) 或 \(b\zeta^k\)，整数方程将分子分别化为 \(\prod_k M_{ik}\) 或 \(\prod_i M_{ik}\)，常数 \(pc\) 抵消。

根 \(r\) 在所有 \(p\) 进嵌入下均整。单项交比减一的分子恰为 \(sc(1-\zeta)[a(r+1)+br]\)，分母的单位首项是 \(ab\zeta s^2\)。因为 \(a(r+1)+br=a+(a+b)r\equiv a\)，每个因子的首项都等于 \((c/(as))\lambda\) 到剩余单位一。取积给出
\[
              G_s-1\sim (p-1)\frac{c}{as}\lambda,\qquad
              \prod_{Q\nmid p}\chi_{Q,H}(\pi)^{v_Q(G_s)}=\zeta^u.    \tag{4}
\]
这些等式保留了六次点所用的底域、交比和当地 Artin 约定，驯素处的输入随截线改变。

**有理素支撑的选择。** 任意给定有限有理素集 \(S\)。令 \(\Delta\) 是所有不同标签对 \((i,k),(i',k')\) 对应的
\(N_{K/\mathbf Q}(a(\zeta^i-\zeta^{i'})+b(\zeta^k-\zeta^{k'}))\) 的乘积。它非零，因为一个至多四项的有理多项式不能是 \(\Phi_p\) 的非零倍数，合并指数后的常系数关系也被 \(ab\ne0,\ a\ne\pm b\) 排除。用中国剩余定理取 \(s\equiv1\) 模 \(pc\) 的每颗素，而对于 \(S\) 及 \(2ab\Delta\) 中不整除 \(pc\) 的每颗素取 \(s\equiv0\)。该等差数列中可避开前面的有限例外。

在 \(q\mid c,\ q\ne p\) 上，\(s\) 是单位，四个因子在对应的数域中均为单位。在被要求整除 \(s\) 的 \(q\nmid pc\) 上，\(P_s(0),P_s(-1)\ne0\bmod q\)，故四个因子也全为单位。令 \(D_s\) 为正整数 \(\left|\prod_{i\ne k}M_{ik}(s)\right|\) 去掉 \(pabc\) 上的全部因子所得的部分。它是整数，因为所用标签集合在 Galois 作用下稳定。此时 \(\gcd(D_s,\prod_{q\in S}q)=1\)。任何 \(\ell\mid D_s\) 均不整除 \(s\Delta\)，在 \(K\) 一颗给定的 \(\ell\) 上素中至多有一个零标签。若有，其 Frobenius \((i,k)\mapsto(\ell i,\ell k)\) 必固定它。因 \(i\ne k\)，得到 \(\ell=1\bmod p\)。在其余共轭素上标签随 Galois 作用变化。在固定上素取整数 \(D_s\) 的乘积时，唯一零因子的赋值恰为 \(v_\ell D_s\)，因为 \(\ell\) 完全分裂。因此 (3) 中非零的 \(v_Q(G_s)\) 都是 \(v_\ell D_s\) 的整数倍，升到 \(L_H\) 也保持赋值。

结合 (4) 得到实际整数限制
\[
 \boxed{\quad \exists\,\ell\mid D_s,\quad \ell\notin S,\quad
       \ell\equiv1\bmod p,\qquad v_p(v_\ell D_s)\le H-1.\quad}         \tag{5}
\]
还能要求该素的带重数剩余符号在 (4) 中非一。将以前的全部支撑加入下一次的 \(S\)，便给出任意多两两互素的 \(D_s\)。取 \(S\) 初始包含 \(\Phi_{3p}(a,b)\) 的全部素，得到一个在六次点支撑以外实现 (4) 的截线，对每个 \(p\ge11\) 都成立。

## 3. 在野素完全分裂的普通类群商

同时取 \(h\ge2\) 条上述截线，得到支撑两两不交的 \(G_1,\ldots,G_h\)，下标在此仅用于列举。设 \(m=p^H,\ A=2\operatorname{rad}(\prod_i D_{s_i})\)，取任一 \(k=p^v\ge H+1\) 后置
\[
        B=1-(1-A^{p-1})^k,\qquad E=L_H(\sqrt[m]{B}).
\]
则 \(E\) 的普通 \(p\) 理想类群有一个 \(p\) 秩为 \(h\) 的商；另有一个 \(p\) 秩为 \(h-1\) 的商，在对应类域中，全部 \(p\) 上素完全分裂。

在每颗 \(q\mid A\) 上，\(v_q(B)=p-1\)，由二项式首项 \(k A^{p-1}\) 即得。这里 \(A\) 无平方因子，且 \(p\nmid A\)。在 \(p\) 上 \(B\equiv1\bmod p^{H+1}\)，所以 \(B\) 在 \(\mathbf Q_p\) 有 \(m\) 次根。于是 \(E/L_H\) 在 \(q\mid A\) 全分歧，在 \(p\) 完全分裂。在 \(L_H\) 上先开 \(G_i\) 的 \(m\) 次根，由 (4) 每一边都有一颗素使 \(m\nmid v_Q(G_i)\)，其他各 \(G_j\) 在此为单位。向各自的赋值坐标取像，得到 \(h\) 个非平凡循环群的直积。因此原来的 Kummer 生成群恰有 \(p\) 秩 \(h\)。这些根式在 \(2\) 不分歧，而 \(E/L_H\) 在 \(2\) 全分歧，所以二者交于 \(L_H\)，底变换保持整个 Kummer 群。

在 \(E\) 中，全部非 \(p\) 素处 \(v_Q(G_i)\) 已被 \(m\) 整除。在 \(p\) 则由 (4) 的 Artin–Schreier 方程得到不分歧次数 \(p\) 扩张。故开全部 \(G_i\) 的 \(m\) 次根给出所称普通阿贝尔类域。另一方面，\(G_i/G_1-1\) 的赋值严格大于 \(H+1/(p-1)\)，因为在每个 \(s_i\equiv1\bmod p\) 上，(4) 的首项相同。于是全部这些比值在 \(p\) 当地已有 \(m\) 次根。对 \(i=2,\ldots,h\) 各用自己专属的非零赋值坐标，证明比值在 \(E\) 上生成的 Kummer 群恰有 \(p\) 秩 \(h-1\)。这给出第二个普通类域。这里 \(E\) 的次数 \(\varphi(p^H)p^H\) 与 \(h\) 无关，但它的定义整数 \(B\) 随所选支撑变化。

### 3.1 有理下降与绝对次数 \(p\) 的无限塔底域

预先给定有限有理素集 \(S\)，在每次选择参数时都保留它。令
\[
                E_0=\mathbf Q(\sqrt[p]{B}),\qquad [E_0:\mathbf Q]=p .
\]
次数来自 \(v_2(B)=p-1\)。\(h\) 足够大时，\(E_0\) 有一座无限普通不分歧 pro-\(p\) 扩张，其中 \(p\) 和 \(S\) 的所有上素完全分裂。一次初等不分歧商的秩可以超过任意预定整数。

为使交比本身给出有理域上的字符，取 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 的权一投影
\[
 e_\omega=(p-1)^{-1}\sum_{t\in\mathbf F_p^\times}\omega(t)^{-1}\sigma_t
                  \quad\text{于 }(\mathbf Z/m)[\Delta],
 \qquad G_i'=G_i^{e_\omega},
\]
其中 \(\sigma_t\zeta=\zeta^t\)，群环系数取任一整数提升。每个 \(G_i'\) 仍满足 (4)，因为 \(\sigma_t G_i-1\) 的首项是原首项的 \(t\) 倍，而 \((p-1)^{-1}\sum\omega(t)^{-1}t=1\bmod p\)。其驯支撑仍限于本边的有理整数 \(D_{s_i}\)，因而各投影仍有独占的非零赋值模 \(m\)，且在 \(2\) 不分歧。

令 \(N=L_H(\sqrt[m]{G_1'},\ldots,\sqrt[m]{G_h'})\)，\(C=\operatorname{Gal}(N/L_H)\)。由各自独占的赋值，\(\dim C/pC=h\)。\(N/\mathbf Q\) 为 Galois 扩张：对 \(\sigma\in\operatorname{Gal}(L_H/\mathbf Q)\)，令 \(t\) 为其在 \(K\) 上的指标，则 \(\sigma[G_i']=\omega(t)[G_i']\) 模 \(m\) 次幂。比较开根的 \(\mu_m\) 乘子可见，\(\sigma\) 对 \(C\) 的作用为标量 \(\chi(\sigma)/\omega(t)\)，\(\chi\) 为模 \(m\) 的圆分特征。该标量模 \(p\) 等于一。于是 \(N^{pC}/\mathbf Q\) 的中心包含 \(C/pC\)，而商群 \(\operatorname{Gal}(L_H/\mathbf Q)\) 循环，故整个群阿贝尔。其最大初等 \(p\) 子域 \(Z/\mathbf Q\) 的秩至少为 \(h\)，因为其有限阿贝尔 Galois 群含有秩 \(h\) 的初等子群。

在 \(p\) 上，\(N\) 的完备化就是 \(L_{H,p}\) 的唯一次数 \(p\) 不分歧扩张，因此包含在 \(L_{H,p}\) 与 \(\mathbf Q_p\) 的次数 \(p\) 不分歧扩张的合成中。故 \(Z/\mathbf Q\) 的当地分解群秩至多二。在 \(q\in S,\ q\ne p\) 的每颗上素，若 \(q\nmid c\) 则 \(s_i=0\bmod q\) 给 \(G_i\equiv1\)，若 \(q\mid c\) 则同样由交比得 \(G_i\equiv1\)。这对所有共轭都成立，所以 \(G_i'\) 在这里已有 \(m\) 次根，剩下的分解群是 \(L_H/\mathbf Q\) 的循环群的商。在 \(Z/\mathbf Q\) 令这些分解群及 \(p\) 处分解群都作用平凡，所得子域 \(Z_0/\mathbf Q\) 的秩至少为 \(h-2-|S\setminus\{p\}|\)。

\(Z_0/\mathbf Q\) 在 \(2\) 不分歧，和在 \(2\) 全分歧的 \(E_0\) 交于 \(\mathbf Q\)。在其他可能分歧的每个素 \(q\) 上，\(E_0/\mathbf Q\) 也全分歧，且 \(q\equiv1\bmod p\)；这里 \(Z_0/\mathbf Q\) 的驯惯性阶至多 \(p\)。在 \(\mathbf Q_q\) 可将各次数 \(p\) 子域写成 Kummer 根式，因为当地含 \(\mu_p\)。底变换到 \(E_0\) 后其被开根数的赋值被 \(p\) 整除，驯单位的 \(p\) 次根可在不分歧扩张取得。因此 \(E_0Z_0/E_0\) 是同一秩的普通不分歧初等扩张，在所有指定位完全分裂。

也可直接用 (5) 检测出的有理素得到普通塔。每个 \(D_{s_i}\) 中选一颗带非零符号的 \(q_i\)，取 \(\mathbf Q(\mu_{q_i})\) 的唯一次数 \(p\) 子域。这些子域各在 \(q_i\) 全分歧、在其他所选素不分歧，所以合成域秩恰为 \(h\)。\(p\) 和 \(S\) 均不分歧，在每颗素令至多一个 Frobenius 作用平凡，上述有理初等域的秩下界遂为 \(h-|S\cup\{p\}|\)。同样底变换到 \(E_0\) 即得普通类域。

以 \(T\) 表示 \(E_0\) 中在 \(S\cup\{p\}\) 上的所有素，\(|T|\le p(|S|+1)\)。在 \(T\) 全分裂的最大不分歧 pro-\(p\) 塔中，生成元数 \(g_0\) 至少为 \(d_0=h-|S\cup\{p\}|\)。Shafarevich 的关系数上界不超过 \(g_0+p+|T|\)，这里用了 \(E_0\) 的绝对次数 \(p\) 给出的宽界。取 \(h\) 使 \(d_0\ge2,\ d_0^2/4\ge d_0+p+p(|S|+1)\)，Golod–Shafarevich 判据即给无限性。底域次数与 \(H,h,S\) 均无关，根式整数 \(B\) 则依赖所选支撑。[指定素分裂的关系数界，Hajir–Maire](https://doi.org/10.4153/CJM-2017-032-9) · [项目内的塔判据，式 (6)](FERMAT_FIRST_CASE_ORDINARY_CLASS_TOWERS_AT_SHALLOW_DEPTH.md)

## 4. 保持原截线时，非六次支撑能否与六次支撑相交

在 \(11\le p\le151\) 的全部 32 个素指数，不用改变截线就有
\[
                      \gcd(W_{B_p}(a,b),\Phi_{3p}(a,b))=1.            \tag{6}
\]
因此对这些指数，(2) 中固定的两项 \(\zeta^{-du}\) 和 \(\zeta^{-2u}\) 分别至少有一颗不同的有理素贡献。对更大的 \(p\)，以下给出一个只依赖 \(p\) 的有限检验，而第 2 节的参数截线仍可无条件避开六次支撑。

若 \(\ell\) 共用，\(\ell\nmid pabc\)。另外 \(\ell=3\) 不可能，因为 \(\Phi_{3p}=\Phi_3(X^p)/\Phi_3(X)\) 在 \(X\equiv1\bmod3\) 处的值是 \(3\) 进单位（分子分母均有赋值一），在 \(X\equiv-1\bmod3\) 处也是单位。故 \(\operatorname{ord}_\ell(a/b)=3p\)。在 \(\mathbf F_\ell\) 可取 \(\theta\) 为六次根，使 \(W_{B_p}\) 的一个零因子来自 \(x=\theta\zeta^r\)，此处 \(\zeta\) 是剩余域的本原 \(p\) 次根。因为 \(x^p=\theta^p\) 且 \(\Psi(x)=0\)，必有 \(x-1=\theta^2\zeta^k\)。若 \(r=0\)，则 \(\ell\) 整除 \(\operatorname{Res}(\Phi_6,B_p)\)。若 \(r\ne0\)，把本原 \(p\) 次根重新选为 \(\zeta^r\)，就有 \(\theta\zeta-\theta^2\zeta^k=1\)，其中 \(k\) 遍历 \(\mathbf F_p\)。取六次根的二次范数给出候选
\[
 \ell\mid\operatorname{Res}\big(\Phi_p(X),V^2+VU+U^2\big),\qquad
         V=X^k-1,\quad U=X-X^k,\qquad \ell=1\bmod 3p.                 \tag{7}
\]
这些结式均非零。否则在复数上有 \(x=\theta\zeta,\ |x|=|x-1|=1\)，迫使 \(x\) 为本原六次根，矛盾。

对每颗候选素取本原三次根 \(\omega\)。由于 \(a^{2p}+a^pb^p+b^{2p}=0\bmod\ell\)，归一化后的原三元组必须为 \((1,\omega\zeta^i,\omega^2\zeta^k)\)，或把 \(\omega\) 换作逆元。这里 \(i\ne0\)，因为 \(b/a\) 的阶为 \(3p\)。对这两组 \(2p(p-1)\) 个点，在三条边上同时检验
\[
       \left(\prod_{u'=1}^{p-1}(\zeta^{u'}-z)^{(u')^d}\right)^{(\ell-1)/p}
         =1,\qquad d=1,3,\qquad z=-b/a,-c/b,-a/c .
\]
这两个必需等式来自 \(K\) 中伪单位幂类的 \(\omega^{-1},\omega^{-3}\) 分量消失，分别用 \(B_2=1/6,\ B_4=-1/30\)。[三个坐标均适用的剩余条件及其证明，式 (7)](FERMAT_CYCLIC_TRIANGLES_AND_DISJOINT_MARKED_PRIMES.md)

32 个指数在 (7) 及 \(r=0\) 的候选中共出现 801 对 \((p,\ell)\)。枚举的 19987692 个有序点由权一条件留下 245236 个，由三次权全部排除，证明 (6)。复算逐项验证所得素因子的乘积，用递归 Lucas 判据验证素性；对 \(p\le37\) 还将候选与直接取 \(\operatorname{Res}(B_p,\Phi_6(X^p))\) 所得的整素因子相比较。另在四个有限域中，用 \(P_s\) 对交比分子分母取结式，与标记直线乘积直接比较，160 组变形截线均精确满足 (3)。[固定支撑的结式与变形截线复算](verify_fermat_auxiliary_unit_points.py)

式 (2)、(4) 的非零性均由同一野处首项导出。它们能迫使不同整数支撑出现，在目前的论证中尚不能推出原六次点式 (8) 左端为一，因此一般第二情形仍待闭合。
