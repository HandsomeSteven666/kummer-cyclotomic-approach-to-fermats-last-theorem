# 费马点上的循环范数互换与相位重数

在 \(x^N+y^N=1\) 上构造一个显式有限和。其两个循环方向的范数有同一个 \(N\) 次幂公式，且可计算在每个原素因子上的重数。对第二情形的两个侧扩张，这将上层圆分根式化为公共 \(c\) 开根域中的线性因子，并把两侧上层 Artin 值的差合并成一次剩余符号。对于原 \(c\) 余因子，直接使用这个主元仍产生一个 \(p\) 倍损失，下面给出该损失的逐素理由。

## 1. 有限和恒等式

设 \(N\ge5\) 为与 \(6\) 互素的奇整数，\(\eta\) 为本原 \(N\) 次单位根。对 \(x^N+y^N=1\)、\(xy\ne0\)，写
\[
 P_i(x)=\prod_{k=0}^{i-1}(1-\eta^k x),\qquad
 Z(x,y)=\sum_{i=0}^{N-1}y^{-i}P_i(x),\qquad
 Q_\eta(x)=\prod_{i=0}^{N-1}(1-\eta^i x)^{-i}.
\]
这些有限乘积属于通常称为循环量子二重对数的乘积。本页只用下面的有限代数恒等式。[Calegari–Garoufalidis–Zagier 的定义与背景](https://arxiv.org/abs/1712.04887)

令 \(u_i=y^{-i}P_i(x)\)。因 \(u_N=u_0=1\)，有 \(y u_{i+1}=(1-\eta^i x)u_i\)。将此递推沿整个周期求和，也将 \(x\) 换成 \(\eta x\) 重排，得
\[
 Z(\eta x,y)=\frac{y}{1-x}Z(x,y),\qquad
 Z(x,\eta^{-1}y)=\frac{1-y}{x}Z(x,y).
 \tag{1}
\]
若 \(Z\) 在某个 \(xy\ne0\) 的费马点为零，则同一 \(x\) 上全部 \(N\) 个 \(y\) 相位都为零，而以 \(y^{-1}\) 为变量的多项式次数至多 \(N-1\)，常数项为 \(1\)，矛盾。

令 \(\mathcal N_x Z=\prod_{j=0}^{N-1}Z(\eta^jx,y)\)。式 (1) 给 \(\mathcal N_x Z=Z^N y^{-N(N-1)/2} Q_\eta(x)^{-1}\)。再记 \(t=x^N\)。在第二个方向，\(\mathcal N_x Z\) 和 \(Q_\eta(\eta y)\) 都在 \(y\mapsto\eta y\) 时乘 \(t/(1-\eta y)^N\)。因此
\[
 \frac{\mathcal N_x Z}{Q_\eta(\eta y)}
     = C_\eta\,t^{N-1}(1-t)^{-(N-1)/2},\qquad
     C_\eta=\prod_{i=1}^{N-1}(1-\eta^i)^i .
 \tag{2}
\]
这是有理函数等式。两方向不变说明左侧属于 \(\mathbb Q(\eta)(t)\)，且在 \(t=0,1,\infty\) 之外无零无极。为核定 \(t=0\)，取 \(x=0,y=1\) 的邻域，此时 \(Z(\eta^j x,y)\to N\)，而 \(1-y\sim t/N\) 在 \(Q_\eta(\eta y)\) 中以指数 \(-(N-1)\) 出现，给出次数 \(N-1\) 和首系数 \(C_\eta\)。为核定 \(t=1\)，令 \(y\to0,\ x\to1\)。对 \(j=1,\ldots,N-1\)，在相位 \(\eta^jx\) 上，\(i=N-j\) 是分母 \(y^i\) 的最深非零首项。若 \(i>N-j\)，分子已有一个深度为 \(N\) 的因子，使该项阶数提高。相位 \(j=0\) 则以 \(1\) 为首项。所以 \(\mathcal N_x Z\) 关于 \(y\) 的阶为 \(-N(N-1)/2\)，而 \(Q_\eta(\eta y)\) 在此为单位。这就核定了 (2)。

因 \(Q_\eta(\eta y)/Q_\eta(y)=x^N/(1-y)^N\)，代回得到
\[
 \boxed{Q_\eta(x)Q_\eta(y)
  =C_\eta^{-1}\left(\frac{(1-y)Z(x,y)}{x^N}\right)^{N}.}
 \tag{3}
\]
\(C_\eta\) 本身是 \(N\) 次幂。将 \(i\) 与 \(N-i\) 配对后，除去显式的 \(N\) 次幂以及奇次幂可吸收的负号，根相位是 \(\eta^{\sum_{i=1}^{(N-1)/2}i^2}\)。该和被 \(N\) 整除，因为 \((N^2-1)/24\) 是整数。恒等式清除分母后可以在特征不整除 \(N\)、\(\eta\) 保持阶 \(N\) 且分母非零的剩余域使用。多项式关系对 \(y\) 首一，故对 \(\mathbb Z[\eta,1/N]\) 中的系数可直接作约化。

## 2. 原素因子的确定重数

取 \(p\ge5\)、\(\zeta=\zeta_p\)、\(K=\mathbb Q(\zeta)\)、\(e=p-1\)。现设 \(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(h=v_p(c)\ge3\)。用 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\)，并记 \(M_a=m,\ M_b=v\)。对 \(D=a,b\) 和 \(j\bmod p\)，令 \(J_{D,j}^p=(D+\zeta^j c)\)、\(J_D=J_{D,1}\)、\(W_D=N_{K/\mathbb Q}J_D\)。记下标 \(p'\) 为从理想去掉 \(p\) 上因子。[第二情形的整数与理想输入](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md#1-整数输入与第一层投影)

在 \(N=p,\ \eta=\zeta\) 的 (3) 中令 \(x=-a/c,\ y=-b/c\)，记 \(z=Z(x,y)\)、\(g=\sum_{i=0}^{p-1}\zeta^{i(i-1)/2}\)。逐素得到精确主理想
\[
       (z/g)_{p'}=
          \prod_{j=1}^{p-1}J_{b,j}^{\,j}
          \prod_{j=1}^{p-1}J_{a,j}^{-(p-j)} .
 \tag{4}
\]
具体地，若 \(\ell\mid a\)，\(x\) 赋值为 \(w=v_\ell(a)\)，而 \(y\equiv\zeta^j\)。对 \(j\ne0\)，乘积 \(Q_\zeta(y)^{-1}\) 中的零因子指数为 \(p-j\)，该因子的赋值为 \(p w\)，由 \(1-y^p=x^p\) 精确给出。因此 \(p v(z)=p^2w-p(p-j)w\)，得 \(v(z)=jw\)。若 \(j=0\)，\(1-y\) 的分母项同时抵消上式中的 \(p^2w\)。在 \(\ell\mid b\) 则 \(y\) 小而 \(x\equiv\zeta^j\)，同一式给 \(-(p-j)w\) 或高相位的零值。远离 \(pabc\) 时，各项在式 (3) 都是单位。

在 \(\ell\mid c\)、\(\ell\ne p\) 处，两坐标均有极点。写 \(r=-a/b\)，若 \(r\equiv\zeta^j\) 于该素，逐项取主部得
\[
        z\equiv\sum_{i=0}^{p-1}\zeta^{i(i-1)/2}r^i
           =\zeta^{-j(j-1)/2}g\bmod\mathfrak q .
 \tag{5}
\]
标准二次 Gauss 和范数 \(g\bar g=p\) 也可由两变量和取 \(i-k\) 后用字符正交直接核对。因此 \(z/g\) 在这些素是单位。在 \(c\) 的高相位 \(j=0\) 时它余数为 \(1\)，在非高支撑则 \(\zeta\) 已是 \(p\) 次剩余。故 \(z/g\) 在整个 \(p\) 外 \(c\) 支撑逐素是 \(p\) 次幂。特别地，原 \(I_c\) 选 \(j=1\)，余数也为 \(1\)。

在 \(p\) 上取绝对赋值。由于 \(r\equiv1\bmod p^{ph-1}\)，逐项从 \(\prod_{k<i}(1-\zeta^k x)\) 提取 \(\prod_{k<i}(-\zeta^k x)\) 给 \(v_p(z-g)\ge h\)。且 \(v_p(g)=1/2\)，因此 \(v_p(z/g-1)\ge h-1/2>2+1/(p-1)\)，故 \(z/g\) 在 \(K_\lambda\) 为 \(p^2\) 次幂。

同样可对三个顺次排列构造 \(z_a=Z(-b/a,-c/a)\)、\(z_b=Z(-c/b,-a/b)\)、\(z_c=z\)。在每一块非高支撑上，一个排列取得 \(jw\)，另一排列的比值互逆，取得 \(-jw\)。所以 \((z_a z_b z_c)_{p'}=1\)。此外 \(z_a\) 在 \(p\) 本身为 \(p^2\) 次幂。其第 \(i\ge1\) 项的绝对赋值为
\[
        (p-i)h-1+\frac{i-1}{p-1},
\]
因为其中第一因子 \(1+b/a\) 深 \(ph-1\)，另 \(i-1\) 颗深 \(1/(p-1)\)，分母深 \(ih\)。唯一最小值来自 \(i=p-1\)，故 \(v_p(z_a-1)=h-1/(p-1)>2+1/(p-1)\)。因而 \(z_a\) 给出一个在 \(p\) 处分裂、同时保留 \(c\) 相位重数的全局 Kummer 主元。

## 3. 两个侧扩张的显式共同根式

令 \(\theta^p=c\)、\(\xi^p=\zeta\)，置 \(B=K(\theta)\)、\(B_2=K(\theta,\xi)\)。令 \(A_D^p=D\) 并写 \(X=-A_D/\theta\)、\(y=M_D/\theta\)，其中 \(M_D^p=D+c\)。此时 \(X^p+y^p=1\)，适用 (3)。设 \(\sigma\theta=\zeta\theta\)，\(D_\sigma=\sum_{i=0}^{p-1}i\sigma^i\)。于是原侧根式 \(Q_X\) 可在 \(B(A_D)\) 的模 \(p\) 幂类中写为
\[
       [Q_X]=[Q_\zeta(y)^{-1}]
            =[(M_D-\theta)^{-D_\sigma}] .
 \tag{6}
\]
最后一步重排 \(1-\zeta^iM_D/\theta=-\zeta^i(M_D-\zeta^{-i}\theta)/\theta\)。由于 \(\sum i\) 和 \(\sum i^2\) 均被 \(p\) 整除，额外的根相位和 \(\theta\) 次幂是 \(p\) 次幂。

设 \(3\le h<p\)、三坐标均非有理 \(p\) 次幂，使用前稿定义的 \(H_D\)、\(C=K((\zeta c)^{1/p})\)、\(\psi_D\)。在 \(B_2=C(\xi)\) 中，\(\psi_D\) 限制式的 \(p^2\) 次 Kummer 根式可取
\[
          D^{-1}(M_D-\theta)^{-pD_\sigma}\cdot D^{pk_D},
                \qquad k_D\in\mathbb F_p .
 \tag{7}
\]
为核对，继续加 \(A_D\) 后，\(\psi_D\) 的中心值与前稿 \(\Xi_D^\circ\) 一致，后者根式为 \(D^{-1}Q_X^p\)。由 (6)，它与 \(D^{-1}(M_D-\theta)^{-pD_\sigma}\) 相同模 \(p^2\) 次幂。在 \(B_2\) 上二者已有同样的模 \(p\) 根式 \(D^{-1}\)，所以差是一个在 \(B_2(A_D)\) 消失的阶 \(p\) 字符。该核由 \(\chi_D\) 张成，故只多 \(D^{pk_D}\)。当 \(D\) 在剩余域为 \(p\) 次方时，这个歧义不影响读值。[原侧根式](SECOND_CASE_SIDE_RATIO_CLASS_MODULE.md#7-在-p-分裂的半直积扩张) [共同循环底域](SECOND_CASE_SIDE_COMPOSITUM_AND_C_ARTIN.md)

## 4. 单一有理比值的全局剩余符号

在侧余因子 \(J_D=J_{D,1}\) 的指定素上，取 \(\theta\equiv M_F\)、\(X\equiv\xi\)，其中 \(F\) 是 \(a,b\) 中另一个坐标。因为 \(D+\zeta c=0\) 于剩余域，有 \((M_D/M_F)^p=1-\zeta\)。用 \(\Psi_{\mathfrak a}(f)\) 表示以 \(\zeta\) 为坐标、按算术 Frobenius 读取的 \(p\) 次剩余符号，理想 \(\mathfrak a\) 的各素权重取其实际重数。故有限域的 (3) 给出
\[
    \Psi_{\widetilde J_D}\bigl(Q_\zeta(\xi)\bigr)
     =-\Psi_{J_D}\bigl(Q_\zeta(M_D/M_F)\bigr).
 \tag{8}
\]
这里 \(J_D\) 及其上方分支均保留原重数。\(Q_\zeta(x^{-1})\equiv Q_\zeta(x)^{-1}\) 模 \(p\) 次幂，由 \(i\) 与 \(-i\) 重排及 \(\sum i,\sum i^2\equiv0\bmod p\) 得。令 \(t=m/v\)，两侧 (8) 相减便是
\[
 \Psi_{\widetilde J_a}\bigl(Q_\zeta(\xi)\bigr)
   -\Psi_{\widetilde J_b}\bigl(Q_\zeta(\xi)\bigr)
    =-\Psi_{J_aJ_b}\bigl(Q_\zeta(t)\bigr).
 \tag{9}
\]
因此原式 (14) 的两个上层根式值可用底域的同一个 \(Q_\zeta(t)\) 检验。

根式 \(Q_\zeta(t)\) 在 \(p\) 分裂，因为 \(t\equiv-1\bmod p^{h-1}\)，\(Q_\zeta(-1)\) 是全局 \(p\) 次幂，由对 \(i,-i\) 配对得出。所有 \(1+\zeta^i\) 在 \(p\) 都是单位。因此局部对数可对 \(Q_\zeta(t)/Q_\zeta(-1)\) 除以 \(p\) 再开根。在 \(m,v\) 的素因子上，\(t\) 的零点或极点由 \(\sum i\equiv0\bmod p\) 消去可能的分歧。其它分歧只可能在 \(\ell\mid m^p-v^p=a-b\) 的非平凡 \(p\) 相位处。这样的 \(\ell\ne p\) 与 \(abc\) 互素，且 \(2\) 是剩余 \(p\) 次方，因为原方程在 \(a=b\) 时给 \((-c/a)^p=2\)。对 \(\ell=2\)，出现的只能是平凡单位根相位。

记 \(S=(a-b)/(m-v)=(m^p-v^p)/(m-v)>0\)。其素因子恰是上述非平凡相位块，重数为 \(v_\ell(a-b)\)。确实 \(\gcd(m,v)=1\)，因为若两整数根均在同一素处为零，则 \((a,b,c)\equiv(-c,-c,c)\)，原方程迫使三者全为零。且 \(m/v\equiv-1\bmod p\) 使 \(p\nmid S\)。在 \(\ell\mid S\) 的相位 \(t\equiv\zeta^j\) 上，\(Q_\zeta(t)\) 的赋值模 \(p\) 为 \(jv_\ell(S)\)。因此根域 \(K(Q_\zeta(t)^{1/p})\) 恰在 \(S\) 中重数非 \(p\) 倍的素数 \(\ell\) 上驯分歧。若 \(S\) 是整数 \(p\) 次幂，则 \(Q_\zeta(t)\) 是伪单位。由重排知其 Kummer 权重为 \(-1\)。Herbrand 必要方向消去同权重的 \(p\) 类。单位的奇部只来自权重一的根单位，因为一个单位与其复共轭之比的各个绝对值均为一。故此时 \(Q_\zeta(t)\) 为全局 \(p\) 次幂。这证明 \(Q_\zeta(t)\in K^{\times p}\) 当且仅当 \(S\) 是整数 \(p\) 次幂。[权重 \(-1\) 伪单位的消失](CYCLIC_NORM_TRANSFER_AND_GLOBAL_LIFT.md#3-范数后的全局开根)

\(S\) 在 \(p\) 上已是 \(p^2\) 次幂。置 \(q=-m/v\)，则 \(v_p(q-1)=h-1\)，来自 \(m^p+v^p=a+b+2c\) 的赋值。直接展开
\[
 \frac{S}{(-mv)^{e/2}}
  = \frac{q^p+1}{(q+1)q^{e/2}}
  \equiv 1+\frac{p^2-1}{8}(q-1)^2\pmod{p^{3(h-1)}} .
\]
修正项的深度恰是 \(2(h-1)\)。已有 \(mv\in\mathbb Q_p^{\times p^2}\)，故 \(S\in\mathbb Q_p^{\times p^2}\)。[线性根乘积的局部深度](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 5. 权重二根式与 \(a-b\) 的指定主理想

令 \(G_D=(D+\zeta c)/(D+c)\)、\(G=G_aG_b\)。写 \(\sigma_j\zeta=\zeta^j\)。取整群环元 \(E=\sum_{j=1}^{p-1}n_j\sigma_j\)，其中 \(n_j=n_{p-j}\)，且 \(n_j\equiv e^{-1}\omega(j)^{-2}\bmod p^2\)，\(\omega\) 是模 \(p^2\) 的 Teichmüller 字符。则有唯一的实根
\[
                         T^p=G^E,\qquad T\in K^+ .
 \tag{10}
\]
确实 \(G_D\) 的分子、分母理想都是 \(p\) 次方，且 \(v_p(G_D-1)=h+1/e\)。因此 \(G^E\) 在 \(p\) 上是 \(p\) 次方，在其余有限素处赋值为 \(p\) 的倍数。若 \([G^E]\) 非零，它的 Kummer 扩张处处不分歧。因该根式类权重为 \(2\)，扩张的共轭权重为 \(-1\)。Herbrand 必要方向及 \(B_2=1/6\) 消去 \(\mathrm{Cl}(K)/p\) 的此分量，矛盾。因 \(G^E\) 实，取唯一实根即可。根 \(T\) 的 Kummer 类也有权重 \(2\)。对每个 \(k\)，写 \(d_k\) 为 \(\omega(k)^2\) 的整数代表，则 \(\sigma_k E-d_k E\) 的整数系数均被 \(p^2\) 整除，并在复共轭下不变。将此群环元除以 \(p^2\) 作用于 \(G\)，所得实元的 \(p\) 次方等于 \(\sigma_k(T)/T^{d_k}\)，由实 \(p\) 次根唯一性得出。这里引用 Herbrand 定理的必要方向，权重约定可与原论文第一节的表述对照。[Herbrand 原文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/) [权重约定](https://math.berkeley.edu/~ribet/Articles/invent_34.pdf)

令 \(U=(m-\zeta v)_{p'}\)。由 \(\prod_{j=0}^{p-1}(m-\zeta^j v)=a-b\)，\(U\) 恰在 \(\ell\mid a-b\)、\(m/v\equiv\zeta\) 的指定素上有重数 \(v_\ell(a-b)\)。\(U\) 与 \(pabc\) 互素。

使用算术 Frobenius 读出的加法剩余符号，有
\[
                 \boxed{\Psi_{J_aJ_b}\bigl(Q_\zeta(t)\bigr)
                    =e\,\Psi_U(T)\pmod p.}
 \tag{11}
\]
证明是将 \(Q_\zeta(t)\) 作为主元，对 \(T\) 的 Kummer 字符用全局互反。在 \(J_{D,j}\) 的素 \(\mathfrak q_j\) 上，原重数为 \(w\)，有 \(v_{\mathfrak q_j}(T)\equiv w j^{-2}/e\)。对应的局部项是 \(-v_{\mathfrak q_j}(T)\Psi_{\mathfrak q_j}(Q_\zeta(t))\)。根式 \(Q_\zeta(t)\) 的权重为 \(-1\)，所以从指定素 \(\mathfrak q_1\) 变为 \(\mathfrak q_j\) 时，其符号乘 \(j^2\)。对 \(j\) 求和，得到 \(-w\Psi_{\mathfrak q_1}(Q_\zeta(t))\)。在 \(a-b\) 上的非高素处记 \(t\equiv\zeta^j\)、\(w=v_\ell(a-b)\)，则 \(T\) 是单位，\(v_{\mathfrak q_j}(Q_\zeta(t))\equiv jw\)，其局部项为 \(jw\Psi_{\mathfrak q_j}(T)\)。此时权重 \(2\) 使符号乘 \(j^{-1}\)，求和得到 \(ew\Psi_{\mathfrak q_1}(T)\)。在 \(p\) 上 \(Q_\zeta(t)\) 可开根。在其余素处两个赋值均为 \(p\) 的倍数，局部项为零。相加即得 (11)。[局部符号与全局互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

若 \(\ell\mid U\) 且 \(\ell\equiv1\bmod p^2\)，置 \(u=-c/a\) 于该剩余域。因 \(u^p=2\)，有逐素公式
\[
 \zeta^{\Psi_{\mathfrak q_1}(T)}
       =\left(\prod_{i=1}^{p-1}(1-\zeta^i u)^{2n_i}\right)^{(\ell-1)/p^2} .
 \tag{12}
\]
这里 \(a=b\) 于剩余域，代入 (10) 即得，且 \(\sum_i n_i\equiv0\bmod p^2\) 消去了分母。在 \(\ell\not\equiv1\bmod p^2\) 时，\(T^p\) 的剩余不能决定所需的 \(T\) 相位。

式 (12) 可以逐素非零，即使同时保留三条 Barlow 线性幂。在 \(p=5,\ \ell=178501\) 取 \(\zeta=915,\ u=70784,\ (a,b,c)=(1,1,-u)\)，以及 \((m,v,n)=(86110,18627,18019)\)，均视为模 \(\ell\) 的数。它们满足 \(u^5=2\)、\(m^5=v^5=1-u\)、\(n^5=10\)、\(m/v=\zeta\)。取 \(n_1=n_4=19,\ n_2=n_3=6\)，得 \(G^E=19487=102866^5\) 于剩余域。式 (12) 右侧为 \(123221=\zeta^2\ne1\)。这些数据还能提升为 \(v_\ell(a-b)=1\) 的局部整数解。固定 \(a=1,b=1+\ell\)，先以 Hensel 引理提升 \(c\) 使原方程成立，再逐一提升 \(m,v,n,T\) 的五次根。这检验了式 (11) 的右侧需要利用整体求和或其它全局约束。

将 (9)、(11) 代入[权重一二阶比较的式 (16)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md#6-第二圆分层上的同一个值)，得到
\[
 \mathcal S_a-\mathcal S_b=
      \frac{\Phi_\lambda(J_a)-\Phi_\lambda(J_b)}p
            +e\,\Psi_U(T)\pmod p .
 \tag{13}
\]
又由[侧根的高一位消失式 (10)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)，二阶侧字符中 \(D^{1/p}\) 的带重数项为零。因此在第 3 节的范围内，侧余因子上的中心值满足
\[
       \Xi_a^\circ(\mathfrak J'_a)/p-\Xi_b^\circ(\mathfrak J'_b)/p
                    =-e\Psi_U(T) .
\]
后续的圆分范数塔精确算出了式 (13) 的二阶底域项，并证明 \(\Psi_U(T)=0\)。在 \(h=3\) 时剩余的圆分差仍为 \(3(c/p^3)/b\bmod p\)。公共 \(c\) 根域的指定支撑上另有待证关系。[二阶 Artin 值及其在 \(c\) 上的对照](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md)

## 6. 保重数与提升的限制

对 \(N=5,7,11,13,25,49,121\)，在每个 \(N\) 的四个完全分裂素数上共复算 73,613 个有限域费马点，逐点核对 (1)、(3) 及 \(Z\ne0\)。另核对 620 个 Gauss 相位、7,196 个求逆与权重变换输入、75,580 个群环系数和局部配对系数输入，以及 2,190 个 \(S\) 的本地展开。式 (12) 的局部模型用原等式逐项复核。全称结论由正文的有限乘积、赋值与互反推导给出。

式 (4) 是真实主理想等式，保留所有相位与素数重数。完整相位求和仍有损失。例如 \(Q_\zeta(t)\) 在 \(\operatorname{Gal}(K/\mathbb Q)\) 下的 Kummer 权重为 \(-1\)，其 Artin 值从 \(J_{D,1}\) 到 \(J_{D,j}\) 乘 \(j^2\)。式 (4) 的指数模 \(p\) 是 \(j\)，因此这一求和含 \(\sum_{j=1}^{p-1}j^3=0\bmod p\)，留下 (9) 的指定相位未被控制。

也可在包含 \(a,b,c\) 的 \(p\) 次根及 \(\xi\) 的域上取 \(N=p^2\) 评价 \((-b^{1/p}/a^{1/p},-c^{1/p}/a^{1/p})\)。在 \(c\) 的非高支撑上，后一坐标有零点，前一坐标的 \(\xi\) 相位编号由原 \(\zeta\) 相位确定至模 \(p\)。由 (3)，主元的赋值系数模 \(p\) 恰是这个编号。若原重数不被 \(p\) 整除，\(c\) 的根域全分歧，归一化赋值仍保留 \(w_\ell\)。在这些素，\(a,b\) 的根及 \(\xi\) 分裂。至少有 \(p\) 个分支重复同一个中心读值，且赋值系数模 \(p\) 相同，求和所得中心项因而为零。要用 (7) 消去公共 \(c\) 非高中心值，仍需在保留原相位的底域取得额外全局关系。
