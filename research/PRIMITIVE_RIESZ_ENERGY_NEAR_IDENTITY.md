# 本原平滑能量的全长度近恒等传递

日期：2026-11-15。接续[有限平滑能量](MELLIN_UNITARITY_AND_FINITE_RIESZ_ENERGY.md)。本页将早先的实子域理想分解推进到完整能量，而不限制固定多项式长度。证明对所有平滑阶数和所有范数上限，剥离的逐因子对数能量代价随 \(p\) 趋于零；据此把实际质量问题转移到本原理想能量。剩余本原算术抵消未证明，完整 FLT 未完成。

## 1. 精确理想分解与因果伸缩

设 \(K=\mathbb Q(\zeta_p)\)、\(F=K^+\)、\(p\ge13\)。先令所有理想都与 \(p\) 互素。对本项目仅可能在 \(p\) 上分歧的实 Kummer 有限阶字符，此求和域中有
\(\chi(c\mathfrak a)=\chi(\mathfrak a)^{-1}\)；扩张理想被 \(c\) 固定，且 \(\chi\) 的阶为奇数，所以
\[
\chi(\mathfrak b\mathcal O_K)=1 \quad(\mathfrak b\subset\mathcal O_F).
\tag{1}
\]
每个 \(K\) 整理想唯一写成
\[
\mathfrak a=(\mathfrak b\mathcal O_K)\mathfrak a_0,\qquad
N_K\mathfrak a=(N_F\mathfrak b)^2N_K\mathfrak a_0,
\tag{2}
\]
其中 \(\mathfrak a_0\) 不含非单位的 \(F\) 扩张理想因子。
分裂素处提取共轭指数的最小值，惰性素处提取全部指数，即证存在和唯一性。删 \(p\) 排除了有限分歧处。详见[早期全理想分解](PRIMITIVE_IDEAL_FACTORIZATION_AND_UNIT_TWIST_SIEVE.md)。

令
\[
W_k(Y)=(1-1/Y)_+^k,
\]
\[
R_{\chi,k}^{(p)}(Y)=\sum_{\mathfrak a}^{(p)}
\chi(\mathfrak a)W_k(Y/N\mathfrak a),\qquad
P_{\chi,k}(Y)=\sum_{\mathfrak a_0\ {\rm 本原}}^{(p)}
\chi(\mathfrak a_0)W_k(Y/N\mathfrak a_0).
\]
对函数定义因果伸缩
\[
(\mathcal C_Ff)(Y)=\sum_{\mathfrak b}^{(p)}f(Y/(N\mathfrak b)^2),
\quad
(\mathcal M_Ff)(Y)=\sum_{\mathfrak b}^{(p)}
\mu_F(\mathfrak b)f(Y/(N\mathfrak b)^2).
\tag{3}
\]
对支撑在 \(Y\ge1\) 的计数函数，每个固定 \(Y\) 的和有限。由 (1)—(2) 和 \(F\) 理想上的除数卷积，
\[
R_{\chi,k}^{(p)}=\mathcal C_FP_{\chi,k},\qquad
\mathcal M_F\mathcal C_F=\mathcal C_F\mathcal M_F=I.
\tag{4}
\]
这里是 \(\mu_F\)，不能替换成 \(K\) 理想的普通 Möbius 权重。

## 2. 所有范数上限的算子界

固定 \(\sigma>1/2\)，对 \(1\le H\le\infty\) 定义
\[
\|f\|_{\sigma,H}^2=\int_0^H|f(Y)|^2Y^{-2\sigma-1}dY.
\]
若 \(D_qf(Y)=f(Y/q)\)，代换变量给
\[
\|D_qf\|_{\sigma,H}=q^{-\sigma}\|f\|_{\sigma,H/q}
\le q^{-\sigma}\|f\|_{\sigma,H}.
\tag{5}
\]
所有向量值函数也适用，包括本项目的有限概率字符族。
置
\[
Z=\zeta_F^{(p)}(2\sigma),\qquad
M=\frac{\zeta_F^{(p)}(2\sigma)}{\zeta_F^{(p)}(4\sigma)}
=\sum_{\mathfrak b}^{(p)}
\frac{|\mu_F(\mathfrak b)|}{(N\mathfrak b)^{2\sigma}}.
\]
由 (5) 和绝对收敛，
\[
\|\mathcal C_F\|\le Z,\quad \|\mathcal C_F-I\|\le Z-1,\qquad
\|\mathcal M_F\|\le M,\quad \|\mathcal M_F-I\|\le M-1.
\tag{6}
\]
常数对所有 \(H\) 相同。有限区间先逐项证明；无穷区间由有界算子延拓或单调极限取得，未交换未知收敛的无限理想二重和。

令
\[
U_{\chi,k}=R_{\chi,k}^{(p)}-W_k,\qquad
Q_{\chi,k}=P_{\chi,k}-W_k.
\]
则
\[
U_{\chi,k}=\mathcal C_FQ_{\chi,k}+g_k,\quad
g_k=(\mathcal C_F-I)W_k,
\]
\[
Q_{\chi,k}=\mathcal M_FU_{\chi,k}+\widetilde g_k,\quad
\widetilde g_k=(\mathcal M_F-I)W_k.
\tag{7}
\]
共同项 \(g_k\) 必须保留。其范数有
\[
\|g_k\|_{\sigma,H}\le(Z-1)b_{\sigma,k},\qquad
\|\widetilde g_k\|_{\sigma,H}\le(M-1)b_{\sigma,k},
\]
\[
b_{\sigma,k}:=\|W_k\|_{\sigma,\infty}
=B(2\sigma,2k+1)^{1/2}\le(2\sigma)^{-1/2}.
\tag{8}
\]

## 3. 逐因子对数能量的近恒等定理

定义
\[
E_\chi^{(p)}(H)=\|U_{\chi,k}\|_{\sigma,H}^2,\qquad
E_\chi^{\rm prim}(H)=\|Q_{\chi,k}\|_{\sigma,H}^2.
\]
令
\[
A_\to=Z+(Z-1)b_{\sigma,k},\qquad
A_\leftarrow=M+(M-1)b_{\sigma,k}.
\]
由 (7)—(8)，在增广 Hilbert 空间中有
\[
\sqrt{1+E_\chi^{(p)}(H)}
\le A_\to\sqrt{1+E_\chi^{\rm prim}(H)},\qquad
\sqrt{1+E_\chi^{\rm prim}(H)}
\le A_\leftarrow\sqrt{1+E_\chi^{(p)}(H)}.
\tag{9}
\]
例如第一式先用
\(\|(1,\mathcal C_FQ)\|\le Z\|(1,Q)\|\)，再加
\((0,g_k)\) 的范数；因增广范数至少为 1，得到所列乘子。
于是对每个实际字符、任意 \(k\ge1\) 和任意有限 \(H\)，
\[
\boxed{\quad
-2\log A_\leftarrow
\le\log(1+E_\chi^{(p)}(H))
-\log(1+E_\chi^{\rm prim}(H))
\le2\log A_\to.
\quad} \tag{10}
\]
它不是单调性断言，剥离可能因共同项的干涉使能量增大或减小。
当 \(H=\infty\) 时，只要一边能量有限，(7) 便推出两边均有限，(10) 仍成立。本项目选定的 \(k=p\) 已由前稿无条件满足这一收敛条件；不假定任意低阶平滑的无限能量都有限。

前稿已证明，对固定 \(u>1,\eta>0\)，
\[
\log\zeta_F^{(p)}(u)\ll_{u,\eta}p^{1-u+\eta}.
\tag{11}
\]
其证明使用各素理想范数至少 \(p-1\) 和模 \(p\) 中各剩余次数的类数，不把数域次数藏入常数。取 \(u=2\sigma\)，(10) 即给
\[
\left|\log(1+E_\chi^{(p)}(H))
-\log(1+E_\chi^{\rm prim}(H))\right|
\ll_{\sigma,\eta}p^{1-2\sigma+\eta}.
\tag{12}
\]
这里可取 \(0<\eta<2\sigma-1\)，故误差趋零，且不依赖 \(\chi,k,H\)，适用范围与 (10) 相同。对 \(k=p\) 的完整能量，(7) 的逆算子还从前稿已知有限的原能量推出本原能量有限，不需预先假设它收敛。

### 3.1. 纯目标的 \(p\) 处归一化

纯目标在 \(\lambda\) 处平凡。原全理想平滑计数及基准项分别为
\[
R_{\chi,k}=\mathcal C_\lambda R_{\chi,k}^{(p)},\quad
r_{0,k}=\mathcal C_\lambda W_k,\qquad
\mathcal C_\lambda=\sum_{j\ge0}D_{p^j}.
\]
因此减去各自基准后没有额外共同项：
\[
R_{\chi,k}-r_{0,k}=\mathcal C_\lambda U_{\chi,k}.
\]
由 (5)，正、逆算子范数分别至多
\((1-p^{-\sigma})^{-1}\)、\(1+p^{-\sigma}\)。
故将 (12) 中删 \(p\) 的目标能量换回原本原 Hecke 函数对应能量，只再付
\[
2\log(1-p^{-\sigma})^{-1}=O_\sigma(p^{-\sigma}).
\tag{13}
\]
含单位的族在 \(p\) 处已经分歧，不需这一步。
在 \(\sigma=3/5\) 上，七个实际族统一得到
\[
\boxed{\quad
|\log(1+E_\chi(H))-\log(1+E_\chi^{\rm prim}(H))|
\ll_\eta p^{-1/5+\eta},\quad0<\eta<1/5.
\quad} \tag{14}
\]

## 4. 接回有限能量检测接口

沿用上一轮的完全显式上限
\[
H_{S,E}=\max\left\{64,\
\left\lceil(q_S^{15}(4p!5^{p-1})^{20})^{1/17}\right\rceil\right\}.
\]
原能量在此上限之后的逐因子尾项严格小于 1。直接在同一有限上限上用 (14)，保留对数在字符平均之前，得到
\[
\boxed{\quad
\mathcal P_p(T)\ll T+\log[p(T+3)]
+\sum_\chi\nu_\chi
\log(1+E_\chi^{\rm prim}(H_{S,E})).
\quad} \tag{15}
\]
剥离误差为 \(O_\eta(p^{-1/5+\eta})\)，已经包含在右侧统一常数中。这里没有给本原商指定原 Hecke 函数方程，也没有把其零点重新代入计数定理；函数方程和零点计数仍来自原实际函数。

因此剩余算术输入可以在本原理想上证明，长度不再限于固定 \(p^D\)，且能量传递只付趋零的对数代价。没有证明 (15) 中本原能量的所需小于线性 \(p\) 的统一对数上界。

## 5. 有效算子常数及独立数值核验

为给中等 \(p\) 的实际误差界，除 (11) 的显式版本外，也可直接计算
\(\log Z\) 和 \(\log M\) 的有限 Euler 前缀。对有理素数 \(\ell\ne p\)，设其在 \(F\) 中的剩余次数为 \(f\mid h\)，则前缀项分别为
\[
-\frac h f\log(1-\ell^{-uf}),\qquad
\frac h f\log(1+\ell^{-uf}),\quad u=2\sigma.
\]
取前缀上限 \(X>p\)。对剩余次数为 1 的尾，使用项目已列明的 [Brun–Titchmarsh 部分定理](FINITE_INVERSE_EXPANSION_AND_CRITICAL_MOMENT_TRANSFER.md)，对 \(\ell\equiv\pm1\bmod p\) 两类求和并分部积分，得
\[
\text{尾}_1\le
\frac{2uX^{1-u}}
{(u-1)\log(X/p)(1-X^{-u})}.
\tag{16}
\]
这保留了二类和 Euler 高幂因子。对 \(f\ge2\)，扩大到全部整数，给
\[
\text{尾}_{\ge2}\le
\sum_{\substack{f\mid h\\f\ge2}}
\frac{h\,X^{1-uf}}
{f(uf-1)(1-X^{-uf})}.
\tag{17}
\]
同样的尾界适用于 \(\log M\)，因为
\(\log(1+x)\le-\log(1-x)\)。前缀给下界，加 (16)—(17) 给严格上界。该计算核验算子常数，不是实际临界带 \(L\) 值。

对全部有理素数 \(\ell\le10^6\) 作 192 位区间计算，得到以下严格区间的摘要。每个 \(p\) 都计算了 78497 个非 \(p\) 有理素数的全部实子域 Euler 因子。

| \(p\) | \(\log Z\) 的下界 | \(\log Z\) 的上界 | 含单位族的正向对数能量代价上界 |
| --- | --- | --- | --- |
| 37 | 0.31286160 | 0.38705851 | 0.81967742 |
| 631 | 0.05807133 | 0.16083027 | 0.32557900 |
| 89209 | 0.02549404 | 0.33884662 | 0.67808235 |

上界的松紧取决于 \(X/p\)，此表没有断言随 \(p\) 单调。一般渐近趋零结论来自 (11)，不来自这三行前缀。

## 6. 实际本原理想、共同项与无法删除的素数

对 \(p=37\) 的 A 族，重新计算单位 \(u_2,u_4\) 的实际 Artin 坐标，并沿共轭素理想精确提取 (2) 的扩张因子。范数十万内全部 13447 个理想中，54 个非本原理想恰为
\[
18\text{ 个范数 }73^2,\quad
18\text{ 个范数 }149^2,\quad
18\text{ 个范数 }223^2.
\]
它们的本原余因子均为单位理想。因此剥离后的理想数为 13393。
在当前有限范围内，
\[
R_{\chi,k}^{(p)}(Y)-P_{\chi,k}(Y)
=18\sum_{m\in\{5329,22201,49729\}}W_k(Y/m)
\quad(Y\le100000).
\tag{18}
\]
右侧与 \(\chi\) 无关，所以这段范围内的中心化方差能量严格不变，只有共同均值能量改变。这个有限范围的精确等式不能推广到更长范围；之后扩张理想可乘非单位本原余因子，须使用 (7) 的卷积。

完整 Artin 原点的理想数由 91 降至 37，但余下包含单位理想和范数素数 21017 的 36 个素理想。后者在 A 族上仍全取字符值 1，且确实本原。故实子域剥离不能移除全部共同项，也不能由本原性推断 Artin 向量非零。

在 \(\sigma=3/5,\ 38\le Y\le100000\) 上，对全部范数相关作高精度区间积分，得到：

| \(k\) | 原有限能量 | 本原有限能量 | 本原共同均值能量 |
| --- | --- | --- | --- |
| 1 | 0.059768105247 | 0.052645089102 | 0.001094726029 |
| 2 | 0.030940897127 | 0.027763050394 | 0.000406321465 |
| 37 | 0.000733609361 | 0.000731795374 | 0.000000081020 |

方差能量三次都与原值精确相同，已先在整数 Gram 矩阵层面逐项证明，再以独立积分核验。本原共同项均仍非零。这些有限积分未覆盖原检测需要的巨大上限，不能当作全局能量的小上界。

[程序](verify_primitive_riesz_energy.py)和[证书](primitive_riesz_energy_checks.json)重新核验实际共轭分解、完整系数卷积、有限平滑能量及正逆算子常数。高阶能量保留全部范数相关，并分别报告共同项与波动；不计算实际完整 Hecke 值，不把短范围常数当作全局估计。

## 7. 证明范围

已证明：原、本原实际平滑能量在所有长度上的双向近恒等传递；纯目标的 \(p\) 处基准归一化；有限本原能量的检测接口；实际共同项剥离的精确范围与残余零 Artin 素数。

仍未证明：有限巨大区间内本原能量的统一抵消及所需随 \(p\) 的节省。通用奇部、全部第一情形及全指数检测仍未闭合，完整 FLT 未完成，连续指数覆盖没有扩大，所有材料仅在本地。
