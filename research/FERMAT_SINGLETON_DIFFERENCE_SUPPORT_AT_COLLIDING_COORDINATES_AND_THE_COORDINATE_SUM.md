# 一个外差有效素的大小，以及与坐标总和相交时的第三位

设 \(p\ge59\)，\(a^p+b^p+c^p=0\) 是本原第一情形非零整数点。取有符号整数根 \(x^p=b+c,\ y^p=c+a,\ z^p=a+b\)，记 \(S=a+b+c\)，\(\Phi=\Phi_p(b,a)=(b^p-a^p)/(b-a)\)。对 \(q\mid\Phi,\ q\ne p\) 写 \(w_q=v_q(\Phi)\)，称 \(p\nmid w_q\) 时为有效。前稿给出的完整标记满足
\[
  Z_q=b/a,\quad \theta_q=-c/a,\quad G_q=y/x\bmod q,\qquad
  \operatorname{ord}(Z_q)=p,\quad \theta_q^p=2,\quad
  G_q^p=\frac{1-\theta_q}{Z_q-\theta_q}.                               \tag{1}
\]
本稿据此排除两类支撑。若 \(p\mid a-b\)，唯一有效素至少为 \(4p^3+2p^2+1\)；通常还大 \(2p^2\)。对任意坐标斜率，若全部有效素都整除 \(S\)，它们的第三位满足一个带权和式，且可先从只依赖于 \(p\) 的有限集合筛选。【本稿推导】[完整的两层标记与零读数，§§2、4、6](FERMAT_TWO_NONABELIAN_RECIPROCITY_TABLES_FOR_THE_OUTER_AND_INNER_DIFFERENCES.md)

## 1. 模 \(p\) 相等坐标所给的两种加法集合

设 \(p\mid a-b\)，且 \(q\) 为 \(\Phi\) 的唯一有效素。令 \(H=\langle Z_q\rangle\subset\mathbf F_q^\times,\ T=(\mathbf F_q^\times)^p,\ G=G_q\)。则
\[
 H\subset T,\qquad 1-H\subset T\cup\{0\},\qquad
 G\in T,\qquad 1-GH\subset T .                                          \tag{2}
\]
证明取 \(K=\mathbf Q(\zeta_p),\ D=b-\zeta_p a,\ \lambda=(1-\zeta_p)\)。由 \(b-a=x^p-y^p\) 与 LTE，\(p^2\mid a-b\)。费马坐标 \(a\) 是有理野 \(p\) 次幂，因此 \(D\) 在 \(K_\lambda\) 与 \(1-\zeta_p\) 同幂类，所去单位属于 \(U_{2p-3}\)。每个全局 \(p\)-单位 \(u\in K^\times\) 与 \(1-\zeta_p\) 在唯一野处的 Hilbert 配对为一：两件元素在全部非野有限处都是单位。再对 \((u,D)\) 用一次乘积公式，得 \(u\) 在去野的完整外差理想 \((D)^\circ\) 上读数为零。唯一有效素的重数可逆，故所有 \(K\) 的 \(p\)-单位在 \(\zeta_p\mapsto Z_q\) 的剩余处都是 \(p\) 次幂。取 \(\zeta_p,1-\zeta_p^j\) 给出前两条。后两条由前稿 §4 在碰合分支得到：\(\gamma\) 和全部 \(1-\gamma\zeta_p^j\) 的整份读数为零，取 (1) 的指定根 \(\gamma\mapsto G\)。由 (1)，\(G^p\ne1\)，否则 \(Z_q=1\)。所以 \(H\cap GH=\varnothing\)。[野处两项与全部移位同为零，§4](FERMAT_TWO_NONABELIAN_RECIPROCITY_TABLES_FOR_THE_OUTER_AND_INNER_DIFFERENCES.md)

设 \(m=(q-1)/p\)。令 \(A=\{0\}\cup H\cup GH\)，有 \(|A|=2p+1\) 且 \(A-A\subset T\cup\{0\}\)。同一陪集内用 \(1-H\)，在不同陪集间用 \(1-GH\)，负号因 \(p\) 为奇数也是 \(p\) 次幂。于是
\[
       q\ge 4p^3+2p^2+1.                                                  \tag{3}
\]
若 \(q\nmid a+b+2c\)，更有
\[
       q\ge 4p^3+4p^2+1.                                                  \tag{4}
\]
事实上 \(G\in-H\) 当且仅当 \(G^p=-1\)，又当且仅当 \(q\mid y^p+x^p=a+b+2c\)。除此例外，\(A'=\{0\}\cup H\cup(-GH)\) 有 \(2p+1\) 个元素，且 \(A'\cap(-A')=\{0\}\)。\(1+H\subset T\)，因为 \(1+h=(1-h^2)/(1-h)\) 对 \(h\ne1\) 成立，而 \(2=\theta_q^p\)。因此 \(A'+A'\subset T\cup\{0\}\)。这证明 (4) 所需的更强和集条件。

给出两个数值界的统一证明。对 \(\mathcal A,\mathcal B\subset\mathbf F_q\) 满足 \(\mathcal A+\mathcal B\subset T\cup\{0\}\)，记 \(s=|\mathcal A|\)，假定 \(m+s-1<q\)。取 \(c_t=(\prod_{u\in\mathcal A\setminus\{t\}}(t-u))^{-1}\)，考虑
\[
          P(X)=\sum_{t\in\mathcal A}c_t(X+t)^{m+s-1}-1.
\]
由 Lagrange 插值，\(\sum c_t t^j=0\) 对 \(0\le j<s-1\)，而在 \(j=s-1\) 等于一，故 \(P\) 次数恰为 \(m\)。在 \(b\in\mathcal B\) 的前 \(s\) 个 Hasse 导数上，将每个非零 \((b+t)^m\) 换成一，得零阶的值为零、正阶亦为零。若有 \(t=-b\)，这项只有在最后的阶数 \(s-1\) 可能损失。故
\[
            m\ge s|\mathcal B|-|\mathcal A\cap(-\mathcal B)|.
\]
对 \((A,-A)\) 及 \((A',A')\) 即得 (3)、(4)。此处 \(m\ge2p\)，因 \(H\subset T,\ p\mid m\) 且 \(m\) 为偶数，故 \(m+2p<q\) 自动成立。[Hanson–Petridis 的素域和集界](https://arxiv.org/abs/1905.09134)

对**任意**坐标斜率，只要单一有效素还满足 \(1-H\subset T\cup\{0\}\)，同样的 (3)、(4) 便成立。因为单素已给 \(H\subset T,\ G\in T\)，而前稿 §6 的校正项 \(\Xi_s\) 是 \(\zeta_p\) 和各 \(1-\zeta_p^j\) 的乘积或商，故 (9) 的零读数给 \(1-GH\subset T\)。特别在 (3) 的阈值之下，单素支撑必有某个 \(1-Z_q^j\) 是非 \(p\) 次剩余，可以只在有理有限域中直接拒绝其余候选。

**这一坐标分支的分裂次数。** 写 \(F=K(\alpha),\ \alpha^p=2,\ C=(1-\alpha)/(\zeta_p-\alpha),\ F'=F(\gamma),\,\gamma^p=C\)。在 \(p\mid a-b\) 的分支，完整外标记在 \(F'\) 上一个指数 \(p\)、秩至少 \(2p-1\) 的扩张中具有平凡 Artin 元；单一有效素在该域中完全分裂。具体地，\(K\) 的全体 \(p\)-单位模 \(p\) 次幂有秩 \(r=(p+1)/2\)，进入 \(F\) 时无损，因核由在二处有赋值的 2 生成。在 \(F\) 中，令 \(D_\beta\) 为 \(1-\alpha\zeta_p^s\) 张成的单个移位块，秩 \(d\ge(p+1)/2\)。由完整 Artin 公式，该块的读数只由 \(p\) 及斜率 \(b/a\bmod p=1\) 决定，故其核是固定的、秩至少 \(d-1\) 的空间。它与来自 \(K\) 的部相交至多一维，因为不动部只有一维。再添入已知零读数的三，以三上赋值可见其独立。在这批总秩至少 \(r+d-1\) 的底类中，添入 \(\gamma\) 使底类秩至多损一。另一方面，§1 所用的 \(\gamma,1-\gamma\zeta_p^s\) 在 \(F'\) 有秩 \(p+1\)；它们与全部来自 \(F\) 的类相交至多一维。事实上范数将 \(\gamma\) 送至 \(C\)，各移位送至 \(1-C\)，后两者因野赋值分别为零和一且 \(C\) 非幂而独立。因此交中的元素不含 \(\gamma\)；剩余系数又须在自由移位基上恒定。合并后秩至少 \(r+d+p-2\ge2p-1\)。这不需要所有 \(1-\alpha\zeta_p^s\) 在该素逐项开根。[旧移位块的秩及完整读数，§§1、8](FERMAT_DIFFERENCE_NORM_AND_THREE_ARTIN_CONDITIONS.md) · [新移位块、指定根与二次赋值，§§1、4](FERMAT_TWO_NONABELIAN_RECIPROCITY_TABLES_FOR_THE_OUTER_AND_INNER_DIFFERENCES.md)

## 2. 原始差因子与 \(S\) 相交时的两次开根

本节允许 \(p\nmid a-b\)。对每颗 \(q\mid(\Phi,S),\ q\ne p\)，有
\[
    \theta_q=1+Z_q,\qquad G_q^p=Z_q,\qquad
    \operatorname{ord}_{q}G_q=p^2,\qquad
    q\equiv1\bmod p^2,\qquad 2\in\mathbf F_q^{\times p^2}.               \tag{5}
\]
因为 \(x^p=-a,\ y^p=-b,\ z^p=-c\bmod q\)，故 \(G_q^p=b/a\)；而 \(\theta_q=-c/a=(-z/x)^p\)。再次开幂即给 2 的指定 \(p^2\) 次根。这里没有用 \(w_q\not\equiv0\) 或单素假设。

若 \(\Phi\) 的所有有效素都整除 \(S\)，唯一野素以外有精确的第三位平衡
\[
                  \boxed{\displaystyle
              \sum_{\substack{q\mid\Phi,\ q\ne p\\p\nmid w_q}}
                   w_q\,\frac{q-1}{p^2}=0\bmod p .}                      \tag{6}
\]
事实上前稿给全部实际外标记理想的 \([\gamma/I]=0\)。在 (5) 所列素上，
\(G_q^{(q-1)/p}=Z_q^{(q-1)/p^2}\)，因此以 \(Z_q\) 表示的剩余指数正好是 (6) 内的整数，无取向常数；无效素乘过重数以后为零。等价地，取每个 \(w_q\) 模 \(p\) 的最小非负代表 \(r_q\)，有 \(\prod_{q\ne p}q^{r_q}\equiv1\bmod p^3\)。所以深度 \(v_p(q-1)=2\) 的有效素不能恰有一颗。若只有一颗有效素且它整除 \(S\)，则 \(q\equiv1\bmod p^3\)。

这些素来自可在给定 \(p\) 后预先计算的整数
\[
 R_p=\left|\operatorname{Res}\big(\Phi_p(T),(1+T)^p-2\big)\right|.
\]
由 (5)，每颗共同素均整除 \(R_p\)。\(R_p\ne0\)，因为 \(N_{K/\mathbf Q}(1+\zeta_p)=1\)，若 \((1+\zeta_p)^p=2\) 则范数会给 \(1=2^{p-1}\)。同理，第 1 节 (4) 的例外素必整除 \(\left|\operatorname{Res}(\Phi_p(T),(1+T)^p-2^{p+1})\right|\)，因 \(G_q^p=-1\) 给 \(2\theta_q=1+Z_q\)；该结式也非零。

局部判据也可搬到只含单位根的域。置 \(K_2=\mathbf Q(\xi),\ \xi=\zeta_{p^2},\ \zeta=\xi^p\)，并取前稿 §6 的 \(\Xi_s\in K^\times\)。若全部有效外素都在 \(S\) 上，则在 \(K_2\) 取指定的素 \(\xi\mapsto G_q\)，按其 \(w_q\) 相乘得 \(J\)（乘积只取有效素）。有
\[
   [\xi/J]=0,\qquad
   [(1-\xi\zeta^s)/\Xi_s\,/J]=0\quad(s\in\mathbf F_p).
\]
这是前稿的 \(p+1\) 条完整零读数逐项代入 (5)。它们在 \(K_2^\times/K_2^{\times p}\) 仍独立：乘积 \(\prod_s(1-\xi\zeta^s)=1-\zeta\) 在 \(K\) 有野赋值一，不能属于 \(K\to K_2\) 的 Kummer 核 \(\langle\zeta\rangle\)。同一循环移位模因而为自由模。若校正后的 \(p\) 类有关系，移位使其系数恒定，而全乘积在 \(K\) 的野赋值 \(2-p\) 排除该关系。再取到 \(K\) 的范数，\(\xi\) 给 \(\zeta\)，与 \(1-\zeta\) 独立。这样，对 \(R_p\) 的有限素因子可直接检查全部实际可行的 \(\xi\) 取向，所用域中无需另选二的实根。

上述不使用全局互反的逐素部分还有逆向。设 \(q\ne p\) 为奇素。存在本原的 \(\mathbf Z_q\) 单位费马点，使 \(q\mid S\)、\(v_q\Phi_p(b,a)=e\) 且三件线性和均有当地 \(p\) 次根，对任给的正整数 \(e\) 均如此，当且仅当
\[
       q\mid R_p,\qquad q\equiv1\bmod p^2,\qquad
                         2^{(q-1)/p^2}=1\bmod q.                         \tag{7}
\]
必要性见 (5)。充分性中，\(\Phi_p\) 在 \(\mathbf F_q\) 完全分裂，故 \(R_p\) 的整除给出一个本原 \(Z\) 使 \((1+Z)^p=2\)。由于 \(\mu_p\subset T\) 且二是 \(p^2\) 次幂，\(1+Z\in T\)。取 \(a=-1,\ b=-\widetilde Z(1+q^e)\)，其中 \(\widetilde Z\) 是 \(Z\) 的单位根提升。对 \(c^p=-a^p-b^p\) 取 \(c\equiv1+Z\) 的 Hensel 根。则 \(v_q\Phi=e\)，三件和的剩余分别为 \(1,Z,-(1+Z)\)，全有 \(p\) 次根。这说明 (6) 的第三位条件是整份支撑所给的进一步限制。

## 3. 原始因子的一次接触与普通差的二次接触

以下 \(q\mid S,\ q\nmid6p\)，并且 \(q\) 整除 \(b-a\) 或 \(\Phi_p(b,a)\)。各坐标都是 \(q\) 进单位：若其中一件被 \(q\) 整除，则上述整除关系和本原性将迫使 \(q=2\) 或三个坐标全被 \(q\) 整除。置
\[
      t=b/a,\quad f(T)=(1+T)^p-1-T^p,\quad k=v_q(S).
\]
因 \(-c/a=(1+t)-S/a\)，两个 \(p\) 次幂的差及 \(1+t\) 为单位给出
\[
                         k=v_q(f(t)).                                   \tag{8}
\]

**原始外差。** 设 \(q\mid\Phi\)，取唯一的本原 \(p\) 次单位根提升 \(\widetilde Z\equiv t\bmod q\)。令 \(e=v_q(\Phi)=v_q(t-\widetilde Z)\)，\(d=v_q((1+\widetilde Z)^p-2)\)。在该点
\[
           f'(\widetilde Z)\equiv
                    \frac{p(\widetilde Z-1)}{\widetilde Z(1+\widetilde Z)}
                          \pmod q
\]
为单位。于是 \(e\ne d\) 时 \(k=\min(e,d)\)，\(e=d\) 时 \(k\ge d\)。这是在 \(\widetilde Z\) 处的一阶展开，且 \(d<\infty\) 已由 §2 的范数说明。若 \(q^2\mid S\) 而对应的 \(d=1\)，则外差赋值必须恰为一，强制出现一颗有效素。

**普通差。** 设 \(q\mid b-a\)，置 \(e=v_q(t-1)\) 和 \(d=v_q(2^{p-1}-1)\)。显然 \(d\ge1\)，因为 (8) 在 \(t=1\) 处给 \(2^p=2\bmod q\)。有
\[
       \min(2e,k)\le d .
\]
若 \(q\nmid p-1\)，则更准确地有
\[
 k=\min(2e,d)\quad(2e\ne d),\qquad k\ge d\quad(2e=d).                 \tag{9}
\]
确实，写 \(w=t-1,\ B=2^{p-1}-1\)，则
\[
 f(1+w)=2B+pBw+\binom p2(2^{p-2}-1)w^2+O(w^3).
\]
在 \(q\) 处二次系数模 \(q\) 为 \(-p(p-1)/4\)。在共振情况 \(2e=d,\ q\nmid p-1\) 下，还可精确检验 (9) 是否严格，其充要条件为
\[
       (w/q^e)^2 \equiv
            \frac{8}{p(p-1)}\,\frac{2^{p-1}-1}{q^{2e}}\pmod q.          \tag{10}
\]

**排除原始内差支撑。** 若 \(q\ne p\) 整除 \(\Phi_p(y,x)\) 且 \(q^2\mid S\)，则必须同时满足
\[
     p\mid q-1,\qquad \operatorname{ord}_q(2)\mid p-1,\qquad
                              2^{q-1}=1\bmod q^2 .                        \tag{11}
\]
第一条来自 \(y/x\) 的精确阶。此时 \(q\mid b-a,\ q>p\)，故 (9) 可用，且迫使 \(d\ge2\)。由于 \(\operatorname{ord}_q(2)\) 整除 \(p-1\) 与 \(q-1\)，两者除以该阶的指标均素于 \(q\)。LTE 说明 \(v_q(2^{p-1}-1)=v_q(2^{q-1}-1)\)，证毕。这对内差的**每一颗**素因子成立，无须单素或非 \(p\) 倍重数假设。于是凡非底数二 Wieferich 素，不论多大，只要它同时整除 \(S\) 和原始内差，在 \(S\) 中就只能出现一次。Dorais–Klyve 已经核验 \(6.7\cdot10^{15}\) 以下的该类 Wieferich 素只有 1093 和 3511，二者的 \(q-1\) 均无 \(\ge59\) 的素因子。第一情形指数 \(p\) 自身也受底数二的 Wieferich 条件限制；(11) 提出的是不同素数 \(q>p\) 上的额外条件。[Dorais–Klyve 的已发表计算](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html)

若只在 \(\mathbf Z_q\) 要求原费马方程、三件线性根、\(q\) 为原始内差素及 \(q^2\mid S\)，则 (11) 也是充分的。取 \(a=-1,\ b=-1+q^e,\ 2e>d\)，再取 \(c^p=-a^p-b^p\) 中剩余为 2 的根，存在性用 \(2^p=2\bmod q\)。此时三件和的剩余为 \(1,1,-2\)。令 \(x\equiv1,\ y\equiv Z,\ z\equiv-2\bmod q\)，其中 \(Z\) 为任一本原 \(p\) 次根，再用 Hensel 提升。于是 \(q\mid\Phi_p(y,x)\)，(9) 给 \(v_q(S)=d\ge2\)。构造仅在单个完成中进行。

## 4. 三条边的一个整数整除式

记 \(N_{6p'}\) 为正整数 \(N\) 去掉 \(2,3,p\) 全部素幂后的部分，令
\[
                 R_p^+=\left|N_{\mathbf Q(\zeta_p)^+/\mathbf Q}
                                  ((1+\zeta_p)^p-2)\right|.
\]
因为复共轭把 \(1+\zeta_p\) 变为 \((1+\zeta_p)/\zeta_p\)，被取范数的元素全实，故 \(R_p=(R_p^+)^2\)。对真实整数坐标有
\[
 \gcd\!\left(|S|,\prod_{(i,j)=(a,b),(b,c),(c,a)}
                   |i-j|^2\Phi_p(i,j)\right)_{6p'}
                         \ \mid\ (2^{p-1}-1)\,R_p^+.                     \tag{12}
\]
对单条边，外差部分由 §3 的 \(\min(e,k)\le d\le v_q(R_p^+)\) 得到，普通差部分由 \(\min(2e,k)\le v_q(2^{p-1}-1)\) 得到。若 \(q\nmid6p\) 同时出现在两条不同边的这类支撑上，就有 \(a^p=b^p=c^p\not\equiv0\bmod q\)，与费马方程矛盾。同一边的普通差和原始因子在 \(q\ne p\) 也互素。因此无须把右侧再取三次方。\(S\ne0\) 可由同时变号换序写 \(a,b>0,\ c<0\) 后用 \((a+b)^p>a^p+b^p\) 看出。

## 5. 外第一层与任意一个内层的共同支撑

给定 \(j\ge2\)。\(q\ne p\) 同时整除 \(\Phi\) 与 \(\Phi_{p^j}(y,x)\) 时，\(G_q=y/x\) 的阶恰为 \(p^j\)。于是 \(q\equiv1\bmod p^j\)，而 \(G_q^{p^{j-1}}=Z_q^{k_q}\) 确定唯一的 \(k_q\in\mathbf F_p^\times\)。若 \(\Phi\) 的每颗有效素均属于这种交层，层号 \(j=j_q\) 可以因素而不同，则
\[
       \boxed{\displaystyle
       \sum_q w_q\,k_q\,\frac{q-1}{p^{j_q}}=0\bmod p .}                  \tag{13}
\]
这是 \([\gamma/I]=0\) 与 \(G_q^{(q-1)/p}=Z_q^{k_q(q-1)/p^{j_q}}\) 的直接结果。特别，若恰有一颗有效外素，它在第 \(j\) 内层出现将强迫 \(q\equiv1\bmod p^{j+1}\)。多颗时不能恰有一颗满足 \(v_p(q-1)=j_q\)，而其余全都满足 \(v_p(q-1)>j_q\)。§2 的 \(q\mid S\) 恰是 \(j=2,k_q=1\)，因为 \((a+c)/(b+c)=b/a\bmod q\) 等价于 \((a-b)S=0\bmod q\)，且 \(a-b\) 在该处可逆。

各层还有固定的整数公因子界。令 \(\tau\) 为本原 \(p^{j-1}\) 次根，对 \(1\le d\le p-1\) 写
\[
       Z_d=\tau^{p^{j-2}d},\qquad A_d=\frac{1-\tau Z_d}{1-\tau}.
\]
在 \(j=2\) 时删去 \(d=p-1\)；对应分子为零，与坐标单位矛盾。对其余 \(d\)，\(\tau,\tau Z_d\) 的阶相同，故 \(A_d\) 是圆分单位，其范数为一；共轭给 \(\overline A_d=Z_d^{-1}A_d\)，所以 \(A_d^p-2\) 全实且非零。定义
\[
  B_{p,j}=\prod_d\left|N_{\mathbf Q(\tau)^+/\mathbf Q}(A_d^p-2)\right|.
\]
外差商的自变量与内层根须成对轮换，即 \((a,b)\) 配 \((y,x)\)，\((b,c)\) 配 \((z,y)\)，\((c,a)\) 配 \((x,z)\)。有
\[
   \prod_{\mathrm{cyc}}
          \gcd\bigl(\Phi_p(b,a),\Phi_{p^j}(y,x)\bigr)_{6p'}
                         \mid B_{p,j}.                                   \tag{14}
\]
证明取一颗交素，令 \(m\) 为两个赋值的较小者。将 \(y/x\bmod q\) 的单位根提升记为 \(\widetilde G\)，把 \(\tau\) 映为 \(\widetilde G^p\)，取 \(d=k_q^{-1}\bmod p\)。两个圆分多项式在模 \(q\) 均可分，故 \(b/a\equiv Z_d,\ y/x\equiv\widetilde G\bmod q^m\)。由
\[
     (y/x)^p=\frac{1-\alpha}{\,b/a-\alpha\,},\qquad
                      \alpha=-c/a,\qquad \alpha^p=1+(b/a)^p
\]
得 \(\alpha\equiv A_d\bmod q^m\) 和 \(A_d^p\equiv2\bmod q^m\)。因此该素的 \(q^m\) 整除 (14) 右端。不同边的外差商在 \(6p\) 外支撑不交，故三个公因子可以相乘。此式限制各层的实际重数，与 (13) 的模 \(p\) 权重互补。

固定 \(p,j\) 时，还可**准确筛出能在一个完成发生的交素**。先取 \(q\mid B_{p,j}\) 且 \(q\equiv1\bmod p^j\)。枚举 \(\mathbf F_q\) 中本原 \(p^{j-1}\) 次根 \(\tau\) 和上面允许的 \(d\)。有局部费马单位点和三个线性根，使两圆分因子同时被 \(q\) 整除，当且仅当至少一个取向满足
\[
             A_d^p=2,\qquad
                (1+Z_d)/(Z_d-A_d)\in\mathbf F_q^{\times p}.              \tag{15}
\]
必要性用 \((z/x)^p=(1+b/a)/(b/a-\alpha)\)。充分性先在剩余域取
\[
       a=(Z_d-A_d)^{-1},\quad b=aZ_d,\quad c=-aA_d .
\]
此时 \(x^p=b+c=1,\ y^p=c+a=\tau,\ z^p=a+b\)。由于 \(q\equiv1\bmod p^j\)，可指定 \(x=1\) 和一个阶为 \(p^j\) 的 \(y\)，第三根由 (15) 保证。取 \(a,b\) 的有理整数提升，再依次对 \(c,x,y,z\) 用 Hensel；提升可避开两圆分因子的精确零点，因它们在坐标比上各只给有限集合。具体说，固定 \(a\) 改变 \(t=b/a\)，第三坐标由 \(\alpha^p=1+t^p\) 的唯一指定支解析给出；若 \((1-\alpha)/(t-\alpha)\) 恒为根单位 \(v\)，则 \((1-vt)^p=(1-v)^p(1+t^p)\) 将是恒等式，比较一次项即可排除。两个因子因此均可取有限正赋值。(15) 完全保留三个线性和的开根要求；(13) 还利用了来自整个整数点的互反律。

**准确重数对。** 在 (15) 选定的取向，把 \(\tau,Z=Z_d,A_d\) 的圆分值嵌入 \(\mathbf Q_q\)，并写 \(d_0=v_q(A_d^p-2)\)。令 \(e=v_q(\Phi_p(b,a)),\,f=v_q(\Phi_{p^j}(y,x))\) 都为正且有限。有
\[
       e\ne d_0\ \Longrightarrow\ f=\min(e,d_0),\qquad
       e=d_0\ \Longrightarrow\ f\ge d_0.                                \tag{16}
\]
固定该取向以后，(16) 允许的每对正整数都能在一个完成实现。为证设
\[
       H(T)=(1-\tau T)^p-(1-\tau)^p(1+T^p).
\]
对实际 \(t=b/a\)，\((1-\tau t)-(1-\tau)\alpha=(t-\alpha)((y/x)^p-\tau)\)。同一模 \(q\) 的两个单位的 \(p\) 次幂之差保留其差的赋值，所以 \(f=v_q(H(t))\)。有 \(v_q(H(Z))=d_0\)，且用 \(A_d^p=2\bmod q\) 得
\[
   H'(Z)\equiv
       -\frac{p(1-\tau)^p(1+\tau Z)}{Z(1-\tau)A_d}\pmod q .
\]
这是单位，因为 \(\tau Z\) 的阶是奇数，故不能为 \(-1\)。令 \(t_*\equiv Z\bmod q\) 为 \(H\) 的唯一 Hensel 零点，即有 \(v_q(t_*-Z)=d_0,\ f=v_q(t-t_*),\ e=v_q(t-Z)\)。这给 (16)；反过来在两个中心 \(Z,t_*\) 的剩余球中选择 \(t\)，即可实现全部所列有限距离。若 \(e=f=d_0\)，避开两中心的两个下一位即可，因为 \(q>2\)。所有坐标和可开根的条件只依赖 (15) 的非零剩余值，故这些选择保持三件线性根。

特别，若两份重数都被 \(p\) 整除，则须 \(q^p\mid |N_{\mathbf Q(\tau)^+/\mathbf Q}(A_d^p-2)|\)。写 \(n=\varphi(p^{j-1})\)。在全部复嵌入上，
\(\left|(1-\tau Z)^p-2(1-\tau)^p\right|\le3\cdot2^p\)，而 \(N_{\mathbf Q(\tau)/\mathbf Q}(1-\tau)=p\)。因此两份均为 \(p\) 倍重数还要求
\[
                 q\le \frac{2^{n/2}3^{n/(2p)}}{\sqrt p}.                \tag{17}
\]
例如 \(j=2\) 且 \(q>2^{(p-1)/2}\sqrt{3/p}\) 时，只要出现于两份支撑，它至少在其中一边有效。另一个可实际发生的筛选步骤是第三线性根。以 \(p=59,\ j=2,\ q=1956323\) 举例，\(q\mid B_{p,j}\) 且 \(q\equiv1\bmod p^2\)；遍历 (15) 的全部取向，恰有两个使 \(A_d^p=2\)，但两处的 \((1+Z_d)/(Z_d-A_d)\) 都不为 \(p\) 次剩余，故这颗素在此指数不能作为真实点的两层交素，连带 \(p\) 倍重数的情形也排除。此例检验逐素判据本身。

[普通及外差赋值、交层圆分范数、三个线性根与有限域和集的复算](verify_singleton_support_and_coordinate_sum.py)
