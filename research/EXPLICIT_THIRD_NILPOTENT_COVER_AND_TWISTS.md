# 三阶幂零覆盖的显式模型、独立性与完整扭曲族

日期：2026-11-14。本页把上一轮非零的三阶 Tate 方向实现成实际曲线覆盖，证明三个根方程几何独立，并给两种情形的全部有理费马点一个穷尽的有限下降族。没有求出该族的全局有理点，完整 FLT 仍未证明。

文献定位：[Banerjee–Merel](https://arxiv.org/pdf/2210.04439) §2.3、推论 9、命题 10 及备注 39 已研究 Heisenberg 曲线以上的三阶覆盖，并指出平方权重的作用。因此不把“三阶覆盖存在”或“使用平方权重”作为新发现。本页给出具体根方程、直接独立性证明、与既定有理 Heisenberg 模型相容的下降及全部伪单位扭曲；证明不调用该文的覆盖定理、Rohrlich 尖点子群分类或已有完整 FLT。

## 1. 三个实际根方程

全篇 \(p\ge5\) 为素数，\(K=\mathbb Q(\zeta_p)\)，基曲线为
\[
\mathcal F_p:\quad u^p+v^p=1.
\]
定义两个整数指数乘积
\[
f_r(z)=\prod_{j=1}^{p-1}(1-\zeta_p^jz)^{j^r},\qquad r=1,2.
\tag{1}
\]
它们始终是真正的有理函数，不把模 \(p\) 的权重当成整数指数。考虑函数域
\[
K(\mathcal X_p)=K(\mathcal F_p)(V,A,B),\qquad
V^p=f_1(u),\quad A^p=f_2(u),\quad B^p=f_2(v).
\tag{2}
\]
曲线指该函数域的光滑射影模型。忘记 \(A,B\) 得到前页的 Heisenberg 覆盖 \(\mathcal H_p\)。

所需的一阶根恒等式已由[前页的高斯二项式证明](SYMMETRIC_HEISENBERG_QUOTIENT.md)独立建立。记 \(n=p-1,h=n/2\)，置
\[
\begin{split}
b(u,v)&=\sum_{a=0}^{n}(-1)^a\zeta_p^{-a(a+1)/2}u^a
                 \prod_{j=1}^{n-a}(v-\zeta_p^j),\\
L&=(-1)^{hp-h(h+1)/2}\prod_{j=1}^{h}(1-\zeta_p^j),
\qquad Q(u,v)=L b(u,v)/p .
\end{split}
\]
则 \(b\) 对称，且
\[
Q^p=f_1(u)f_1(v),\qquad
Q(\zeta_pu,v)=\frac{1-u}{v}Q,\qquad
Q(u,\zeta_pv)=\frac{1-v}{u}Q.
\tag{3}
\]
后两式也可从第一式核对：两边之比是常数 \(p\) 次单位根。在 \(u=0,v=1\) 的分支用 \(u\) 作参数，
\(b(u,v)\sim p\)、\(b(u,\zeta_pv)\sim u^{p-1}\)、
\((1-v)/u\sim u^{p-1}/p\)，所以第二个比为 1；另一个由对称性取得。

**定理 1。** (2) 几何连通，在 \(\mathcal F_p\) 上次数恰为 \(p^3\)，处处无分歧；在 \(\mathcal H_p\) 上次数恰为 \(p^2\)。其亏格为
\[
\boxed{g(\mathcal X_p)=1+\frac{p^4(p-3)}2.}
\tag{4}
\]
证明不需要尖点关系的完整分类。

**证明。** 在几何函数域中令 \(s(u,v)=(\zeta_pu,v)\)、\(t(u,v)=(u,\zeta_pv)\)。直接重标整数指数得
\[
\frac{f_1(\zeta_pu)}{f_1(u)}
 =\left(\frac{1-u}{v}\right)^p,\qquad
\frac{f_2(\zeta_pu)}{f_2(u)}
 =f_1(u)^{-2}\left(v(1-u)^{p-2}\right)^p.
\tag{5}
\]
例如第二式在第 \(j\ne0\) 个因子处的指数变化为
\((j-1)^2-j^2=1-2j\)，在第零个因子处为 \((p-1)^2\)；
合并 \(\prod_{j=0}^{p-1}(1-\zeta_p^ju)=v^p\) 即得 (5)。
换 \(u,v\) 也成立。

先独立证明 \(f_1(u)\) 不是几何 \(p\) 次方。若 \(f_1(u)=a^p\)，则
\[
s(a)=\zeta_p^i(1-u)a/v,\qquad t(a)=\zeta_p^j a.
\]
于是 \(ts(a)=\zeta_p^{-1}st(a)\)，与 \(s,t\) 交换矛盾。

若 \(f_1(u)^a f_2(u)^b f_2(v)^c\) 是几何 \(p\) 次方，取其 \(s\)-比值，(5) 迫使 \(f_1(u)^{-2b}\) 为 \(p\) 次方，故 \(b=0\bmod p\)。再取 \(t\)-比值，由 (3) 有 \([f_1(v)]=-[f_1(u)]\)，故 \(c=0\bmod p\)。最后 \(a=0\bmod p\)。三个 Kummer 类因此独立。

每个 \(1-\zeta_p^j u\) 的零除子在相应尖点的阶为 \(p\)，在每个无穷远点的极点阶为 1。因
\[
\sum_{j=1}^{p-1}j=p(p-1)/2,\qquad
\sum_{j=1}^{p-1}j^2=p(p-1)(2p-1)/6
\]
均被 \(p\) 整除，(1) 中三个函数的全部除子阶被 \(p\) 整除。特征零 Kummer 覆盖遂几何处处无分歧，任意常数扭曲也如此。独立性给次数，Riemann–Hurwitz 给 (4)。证毕。

## 2. 真的三阶交换子

以下自同构均固定 \(K\)，按函数域自同构复合；\(Q\) 始终是 (3) 的函数，不是新根变量：
\[
\begin{array}{c|ccccc}
 &u&v&V&A&B\\ \hline
S&\zeta_pu&v&\dfrac{1-u}{v}V&
                  \dfrac{v(1-u)^{p-2}}{V^2}A&B\\[2mm]
T&u&\zeta_pv&V&A&
                  \dfrac{u(1-v)^{p-2}V^2}{Q^2}B .
\end{array}
\tag{6}
\]
(3)、(5) 逐项验证根方程。它们的阶均为 \(p\)。例如 \(S\) 在 \(V\) 上的 \(p\) 次乘子是
\(\prod_{r=0}^{p-1}(1-\zeta_p^ru)/v^p=1\)；在 \(A\) 上，将 \(S^r(V)\) 展开后，总乘子为
\[
\frac{v^{2p(p-1)}}{
 f_1(u)^2\prod_{r=0}^{p-2}(1-\zeta_p^ru)^{2(p-1-r)}}=1.
\]
分母每个线性因子的总指数均为 \(2(p-1)\)。在 \(T\) 上使用 \(Q/V\) 代替 \(V\) 后同理。

记甲板变换
\[
D(a,b,c):(V,A,B)\longmapsto
(\zeta_p^a V,\zeta_p^b A,\zeta_p^c B).
\]
直接代入 (6) 得到全部所需关系
\[
\begin{split}
C=[S,T]&=D(1,1,-1),\\
S D(a,b,c)S^{-1}&=D(a,b+2a,c),\\
T D(a,b,c)T^{-1}&=D(a,b,c-2a).
\end{split}
\tag{7}
\]
于是
\[
[S,C]=D(0,2,0),\qquad [T,C]=D(0,0,-2)
\tag{8}
\]
是两个独立的非零中央方向。\(p\ne2\) 使 \(C\) 和 (8) 生成整个三维甲板群。

因此 \(\mathcal X_p\to\mathbb P^1_{u^p}\) 在 \(K\) 上 Galois，群由 \(S,T\) 生成，阶为 \(p^5\)，下中心列的三个次数分别为
\[
2,\quad1,\quad2.
\tag{9}
\]
特别地，(2) 在费马曲线上虽是阿贝尔覆盖，在三尖点直线上的群却恰为三阶幂零群，不能当成三个互不相干的循环覆盖。

这个群还有指数 \(p\)。给出一个不依赖外部群计算的证明：取五维 Lie 代数，基 \(x,y,c,d,e\)，唯一非零的基本括号为
\([x,y]=c,[x,c]=d,[y,c]=e\)。在 \(p\ge5\) 时，BCH 乘法
\[
X*Y=X+Y+\tfrac12[X,Y]
     +\tfrac1{12}\bigl([X,[X,Y]]+[Y,[Y,X]]\bigr)
\tag{10}
\]
定义阶 \(p^5\) 的群，且 \(X^{*m}=mX\)，故指数 \(p\)。
三阶以下的项按次数展开便直接验证结合律，Jacobi 恒等式消去交叉项。
该群由 \(x,y\) 生成，满足“\(S,T,C,[S,C],[T,C]\) 各阶 \(p\)，最后两项中央，其余四阶交换子为一”的收集表示。
该表示通过将任何字收集为这五项的幂，阶至多 \(p^5\)。本页实际群及 (10) 的群阶均为 \(p^5\)，故两者都实现该表示，彼此同构。

## 3. 与既定有理模型相容的下降

固定原根 \(g\bmod p\)，令 \(q_r=\langle g^{-r}\rangle_p\)，定义整数
\[
d_{r,j}=\frac{\langle g^{-1}j\rangle_p^{\,r}-q_rj^r}{p},
\qquad D_r(z)=\prod_{j=1}^{p-1}(1-\zeta_p^jz)^{d_{r,j}} .
\tag{11}
\]
于是精确地
\[
\sigma_g f_r=D_r^p f_r^{q_r}.
\tag{12}
\]
在 \(V\) 上保留[前页已经固定的有理 Heisenberg 下降](ODD_REGULAR_HEISENBERG_LIFT.md)，不能任意漏掉一个根单位相位。它在本页记号中为
\[
\sigma_g(V)=E_1(u)V^{q_1},\qquad
E_1(u)=\zeta_p^{-c_0}D_1(u),\quad
c_0=\sum_{j=1}^{p-1}j\,d_{1,j}\bmod p.
\tag{13}
\]
由 \(f_1(u)\prod_j((u-\zeta_p^j)/(u-1))^j
=[(-1)^h\Phi_p(u)/(u-1)^h]^p\) 比较整数指数即得 (13)。
这保证忘记 \(A,B\) 的映射是到先前的同一条 \(\mathbb Q\) 曲线，而不只是某个几何同构模型。
在另外两根上取
\[
\sigma_g(A)=D_2(u)A^{q_2},\qquad
\sigma_g(B)=D_2(v)B^{q_2}.
\tag{14}
\]
整数指数望远镜给 (14) 的第 \(p-1\) 次为恒等；(13) 前页也已证明同阶。因此 (13)、(14) 给出阶 \(p-1\) 的下降，其固定域定义明确的 \(\mathbb Q\) 曲线。

在甲板群上的共轭为
\[
\boxed{\sigma_gD(a,b,c)\sigma_g^{-1}
=D(g^2a,g^3b,g^3c).}
\tag{15}
\]
故 (8) 的两条中央线正是 \(\mathbb F_p(3)\)，而一阶中心商是 \(\mathbb F_p(2)\)。对所有 \(p\ge5\)，\(g^2,g^3\ne1\)。

## 4. 所有有理费马点的有限第三层下降

令
\[
\mathcal V_K=\{\alpha\in K^\times:
 v_{\mathfrak q}(\alpha)\in p\mathbb Z\text{ 对所有有限 }\mathfrak q\}/K^{\times p},
\quad
W_p=\mathcal V_K^{(p-3)},\quad d_p=\dim_{\mathbb F_p}W_p.
\]
上标表示圆分字符。伪单位正合列的非平凡偶分量及 Dirichlet 单位定理给
\[
\boxed{d_p=1+\dim_{\mathbb F_p}\operatorname{Cl}(K)[p]^{(p-3)}\ge1.}
\tag{16}
\]
不假设 Vandiver，也不把圆分单位未经证明地当作全部基。择取 \(W_p\) 的一组实际乘法代表 \(\epsilon_1,\ldots,\epsilon_{d_p}\)。这是固定数域中的有限线性代数问题；本页不声称已经对全部 \(p\) 算出这些代表。

对 \(\mathbf a,\mathbf b\in\mathbb F_p^{d_p}\)，置
\(\alpha_{\mathbf a}=\prod_i\epsilon_i^{a_i}\)、
\(\beta_{\mathbf b}=\prod_i\epsilon_i^{b_i}\)，取整数代表并构造
\[
\mathcal X_{p,\mathbf a,\mathbf b}:\qquad
V^p=f_1(u),\quad A^p=f_2(u)/\alpha_{\mathbf a},\quad
B^p=f_2(v)/\beta_{\mathbf b}.
\tag{17}
\]
所有曲线仍有 (4) 的几何次数与亏格。

每个 \(\alpha=\alpha_{\mathbf a}\) 都满足
\(\sigma_g\alpha=e_\alpha^p\alpha^{q_2}\)，因为其 Kummer 类在指定字符空间。选任一实际 \(e_\alpha\in K^\times\)，用
\[
\sigma_g(A)=D_2(u)e_\alpha^{-1}A^{q_2},
\quad
\sigma_g(B)=D_2(v)e_\beta^{-1}B^{q_2}
\tag{18}
\]
及 (13) 下降。(18) 的 \(p-1\) 次在基曲线上恒等，因此属于甲板群；又与 \(\sigma_g\) 交换。由 (15) 的无不动向量性，该甲板变换只能为一。所以下降不要求猜选某个相位以使其阶正确。

**定理 2（穷尽且不重复的第三层族）。** 记上标 \({}^\circ\) 为投影不是费马尖点的有理点。则
\[
\boxed{\ \coprod_{\mathbf a,\mathbf b\in\mathbb F_p^{d_p}}
 \mathcal X_{p,\mathbf a,\mathbf b}^{\circ}(\mathbb Q)
 \ \longrightarrow\ \mathcal F_p^\circ(\mathbb Q)\ }
\tag{19}
\]
在点集上是双射。等价地，右端可换为上一轮的
\(\mathcal H_p^\circ(\mathbb Q)\)，因其与费马点集已有唯一提升。
这是 \(p^{2d_p}\) 个明确下降模型的有限族，不声称每个模型都有有理点。

**证明。** 对任何非尖点 \(P=(u,v)\in\mathcal F_p(\mathbb Q)\)，前页已经证明 \([f_1(u(P))]=0\)。对 \(r=2\)，写
\[
f_2(u)=(1-u)^{\sum j^2}
       \prod_j\left(\frac{1-\zeta_p^ju}{1-u}\right)^{j^2}.
\tag{20}
\]
第一项是实际 \(p\) 次方。后三个坐标 \((1,-v,u)\) 满足费马方程；[任意数域的因子比赋值引理](CYCLIC_NORM_TRANSFER_AND_GLOBAL_LIFT.md)使每个比值都是伪单位。故 \([f_2(u(P))]\in\mathcal V_K\)，(12) 又使其在 \(W_p\)。对 \(v\) 同理。该论证在 \(p\) 上也成立，涵盖两种情形，未预设局部不分歧开根。

两类唯一决定 \(\mathbf a,\mathbf b\)。在对应 (17) 中，三个根在 \(K\) 的纤维都存在，得到 \(\mathbb F_p^3\) 的仿射纤维。其 Galois 作用的线性部分是 (15)，故生成元作用
\(x\mapsto\operatorname{diag}(g^2,g^3,g^3)x+t\) 恰有一个不动点。
这给唯一的 \(\mathbb Q\) 提升。反之，一个有理提升在 \(K\) 上给实际根，因而强制这两类恰为索引类。证毕。

完整的 \(p^{2d_p}\) 是一个有保证的上界族，尚可用 \(p\) 处模板或其他局部条件剪枝。几何上不存在另一条“平方权重关系”把这里两个独立方向减成一条；(5) 的独立性已排除这种缩减。

## 5. 正则的三阶字符：用有限三对数确定全部扭曲

完整族还可在一个明确且常用的情形中大幅压缩。此节假设
\[
k=p-3,\qquad B_k\not\equiv0\bmod p.
\tag{21}
\]
不用 Vandiver。Herbrand 先给 \(\operatorname{Cl}(K)[p]^{(1-k)}=0\)，而奇单位只有字符一，故 \(\mathcal V_K^{(1-k)}=0\)。若偶类群的字符 \(k\) 商非零，类域论给一个该字符的初等阿贝尔不分歧 \(p\) 扩张；其 Kummer 对偶将是 \(\mathcal V_K^{(1-k)}\) 中的非零类，矛盾。因此 \(\operatorname{Cl}(K)[p]^{(k)}=0\)，从而 \(d_p=1\)。

不仅维数可知，还能指定实际基。令
\[
S_2=\sum_{j=1}^{p-1}j^2,\quad
C_p=f_2(1),\quad
\epsilon_p=C_p/(1-\zeta_p)^{S_2}.
\tag{22}
\]
\(\epsilon_p\) 是实际全局单位；\(S_2\) 被 \(p\) 整除，所以 \([C_p]=[\epsilon_p]\)。以下计算将证明这个类非零，遂给 \(W_p=\mathbb F_p[C_p]\)。

在 \(\mathcal O_K/p\mathcal O_K\) 中使用形式坐标
\(\zeta_p=E(S)=\sum_{m=0}^{p-2}S^m/m!\)，模 \(S^{p-1}\)。
这里的 \(S\) 是截断坐标，不是把根单位的实际 \(p\) 进对数当成非零。
对下述规范化单位，\(\gamma^{p-1}-1\) 的 \(\lambda\) 阶至少二，故
\(\mathscr L(\gamma)=\log(\gamma^{p-1})\bmod p\)
可以用有限对数计算；所有被省略的项的阶至少 \(p-1\)，实际 \(p\) 次方单位的像为零。与[先前的圆分单位对数](AUXILIARY_CHARACTER_COVERAGE.md)采用同一个合法截断。

设
\[
R_m(z)=\left(z\frac{d}{dz}\right)^{m-1}\frac{z}{1-z}
      =\sum_{n\ge1}n^{m-1}z^n .
\]
先在有理形式级数中展开
\(\log(1-z e^{jS})=\log(1-z)-\sum_{m\ge1}j^mR_m(z)S^m/m!\)，
再利用 \(\sum_jj^{m+2}\equiv0\)（除 \(m=k\) 外），得
\[
\mathscr L(f_2(z))=-\frac{R_k(\bar z)}{k!}S^k
\quad(\bar z\ne1).
\tag{23}
\]
其中 \(z\) 在 \(\mathbb Q_p\) 中整，且 \(1-z\) 为单位；常数 \((1-z)^{S_2}\) 是实际 \(p\) 次方，计算前可先除去。若 \(z\equiv0\bmod p\)，右端为零。

对 (22)，使用无极点的几何和
\((1-\zeta_p^j)/(1-\zeta_p)=\sum_{a=0}^{j-1}\zeta_p^a\)，
及 \(\log((e^S-1)/S)\) 的 Bernoulli 系数，给
\[
\mathscr L(\epsilon_p)=\frac{B_k}{k\,k!}S^k\ne0.
\tag{24}
\]
这些公式只比较至 \(S^{p-3}\)；除去公共 \(S\) 后尚有足够精度。故局部化在一维 \(W_p\) 上单射。

对 \(\bar z\ne1\) 定义
\[
\Theta_p(\bar z)=-\frac{k}{B_k}R_k(\bar z)
=\boxed{\frac{3}{B_{p-3}}\,
       \frac{\operatorname{li}_{3,p}(\bar z)}{1-\bar z}},
\qquad
\operatorname{li}_{3,p}(z)=\sum_{n=1}^{p-1}\frac{z^n}{n^3}.
\tag{25}
\]
第二个等号是可直接证明的有限三对数恒等式：在 \(\mathbb F_p(z)\) 中，
\[
R_{p-3}(z)=
\frac{\sum_{n=1}^{p-1}n^{-3}z^n}{1-z^p},
\]
因为幂级数系数 \(n^{p-4}\) 按 \(p\) 周期重复，\(p\mid n\) 时为零；代入 \(\bar z^p=\bar z\) 即得 (25)。不是用函数名称替代计算。

现在所有合法有理点的扭曲对只须从下列显式集合选取：
\[
\boxed{\mathcal A_p=
\{(0,0),(1,0),(0,1)\}
\ \cup\
\{(\Theta_p(t),\Theta_p(1-t)):t\in\mathcal T_p\},}
\tag{26}
\]
\[
\mathcal T_p=
\{t=2,\ldots,p-1:t^p+(1-t)^p\equiv1\bmod p^2\}.
\]
(17) 只须取 \(\alpha=C_p^a,\beta=C_p^b\)，\((a,b)\in\mathcal A_p\)；
合并重复对后仍保持点集双射。因 \(|\mathcal T_p|\le p-2\)，覆盖数至多 \(p+1\)，而不是完整一维族的 \(p^2\)。这是全部 \(p\) 处费马点的必要模板，不只是第二情形的一个坐标排序。

**证明模板。** 第一情形有 \(u,v\in\mathbb Z_p^\times\)，余数 \(t,1-t\) 及必要条件 \(t\in\mathcal T_p\)。用 (23)/(24) 及局部化单射取得 (25)。若 \(p\mid u\)，则 (23) 给 \([f_2(u)]=0\)；而
\(v_p(v-1)=p v_p(u)-1\ge p-1\)，所以每个
\[
\frac{1-\zeta_p^jv}{1-\zeta_p^j}
=1-\frac{\zeta_p^j(v-1)}{1-\zeta_p^j}
\]
位于 \(\lambda\) 深度至少 \((p-1)^2-1>p\) 的单位群，是局部 \(p\) 次方；因此 \([f_2(v)]=[C_p]\)。交换坐标得 \((1,0)\)。最后若 \(p\) 除原齐次坐标 \(Z\)，则 \(u,v\) 均有负 \(p\) 赋值。将因子倒数并用
\((p-j)^2-j^2=p(p-2j)\)，精确得到
\([f_2(u)]=[f_2(1/u)]\)、\([f_2(v)]=[f_2(1/v)]\)；
因 \(1/u,1/v\in p\mathbb Z_p\)，两个类皆零。证毕。

例如 \(p=5\) 时 \(\mathcal T_5=\varnothing\)，只留三对尖点模板；\(p=7\) 的第一情形参数为 \(3,5\)，两者都给 \((5,5)\)，连同尖点模板共四个。对 \(p=59\)，直接乘积对数仍非零，12 个第一情形参数给 12 对，连同尖点共 15 个；模型的几何次数为 205,379，亏格为 339,286,109。[模型材料](third_nilpotent_cover_models.json)保存这 15 对的完整列表。此处加入 Heisenberg 根是为了保留三阶群结构，未声称降低旧二根覆盖的亏格。

即使所有局部参数都剪枝过，这些曲线仍有待研究的全局点，不能从模板数有限推断没有费马点。若 (21) 失败，尤其本项目先前已算出的 \(p=16843\)，不得除以 \(B_k\) 或声称 (24) 单射；第 4 节保留类群重数的完整族仍然有效。

## 6. 三循环范数为何不能重用二阶消失

这里有两项准确而不同的结论。第一，(16) 说明三阶扭曲空间始终有单位方向，不能把 \(H^1(\mathbb F_p(2))=0\) 直接替换成三阶消失。第二，几何上，三循环在两条三阶线上的作用也不再平凡。

只论关联分次，不额外声称本页已经为每个扭曲构造了有理 \(S_3\) 作用。三尖点直线的一阶惯性方向 \(x,y,-x-y\) 被三循环轮换，在基 \(x,y\) 上矩阵为
\[
R=\begin{pmatrix}0&-1\\1&-1\end{pmatrix}.
\]
三阶空间是
\[
\mathfrak g_3=\langle[x,[x,y]],[y,[x,y]]\rangle
\simeq\langle x,y\rangle\otimes\det\langle x,y\rangle.
\]
\(\det R=1\)，故在这个基上仍是 \(R\)。于是
\[
\boxed{1+R+R^2=0,\qquad\det(R-1)=3\ne0\bmod p.}
\tag{27}
\]
三阶中心没有三循环不变方向；三循环范数在这一线性层上为零。上一轮在一维二阶中心上有效的范数不会给本层的非零检测。这里没有推论所有非线性三阶障碍均消失。

还可准确看出循环三次坐标域中的单位问题：若 \(L/\mathbb Q\) 为实循环三次域，且 \(L\cap K=\mathbb Q\)，则在 \(KL\) 的单位模 \(p\) 次方中，非平凡偶 \(\Delta\) 字符 \(p-3\) 的分量，作为 \(\operatorname{Gal}(L/\mathbb Q)\)-模，恰是三维正则表示。这来自 Dirichlet 单位表示：CM 域的非平凡偶字符在每个三次嵌入方向各出现一次，只有全平凡字符被去掉。
所以与双维 \(R\)-模张量再取三循环不变，单位部分维数是 2，并未被取范数消去。不包含未知类群部分的这个下界已足够否定“范数后所有三阶扭曲为零”的推测。此说明限定在线性不交的固定 \(L\)；不同点的 \(L\) 可变，不能据此声称已给 \(\mathcal B_p(\mathbb Q)\) 一个固定数域中的有限族。若 \(L\subset K\)，须用分裂 étale 代数另行处理。

## 7. 可复算检验与证明的剩余任务

[程序](verify_third_nilpotent_cover.py)和[证书](third_nilpotent_cover_checks.json)检查整数权重的平移及下降、有限域上真实根方程及 (6)–(8)、三阶 BCH 群及其指数，还从实际几何和单位与整数指数乘积独立计算全部低阶对数系数，核对 (23)–(25) 的有限三对数公式。有限域中的点不是有理费马反例，有限例子不替代上述一般独立性及全局下降证明。

在 \(p=5,\ell=151,\zeta_p\mapsto59\) 中，有 75 个非尖点费马剩余点通过一阶 \(f_1\) 的五次剩余条件；它们的两条平方权重符号却分别为
\[
(1,2),\quad(1,1),\quad(2,1)
\]
（符号以 \(\zeta_p\) 的指数计）。因此未扭曲的三阶覆盖排除这 75 个剩余点；允许适合的单位扭曲时，不能据此排除所有模型。这是实际新层信息，既不是从一阶开根自动推出三阶开根，也不是全局无解证明。

本页推进了显式三阶模型及穷尽下降，未增加连续指数覆盖。要完成原目标，仍须对 (19) 中合法扭曲排除全局非尖点，或从这些实际根方程提炼可迭代严格下降；已证明的几何连通性、非零三阶交换子或有限扭曲个数均不能替代这一步。材料只保存在本地，没有上传或提交。
