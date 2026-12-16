# 第二情形 Barlow 分支的双根提升与不分歧交域

设 \(p\ge5\) 为素数，\(K=\mathbb Q(\zeta)\)，\(E=K(\omega)\)，其中 \(\zeta,\omega\) 分别为本原 \(p\) 次、三次单位根。固定 \(k\in\mathbb F_p^\times\)，置 \(r=\omega\zeta^k\)。在[中点的 Barlow 根域转移](SECOND_CASE_MIDPOINT_BARLOW_TRANSFER.md#3-从整数线性根提升中点保留全部重数)中，截线
\[
 f_r(X)=(r-X)^p+(1-X)^p+X^p
\]
有中点根 \(\tau=r/(1+r)\) 和 \(p-1\) 个互补根。对每个根，本页求第三个 Barlow 因子的准确局部深度及双根域与普通类域的交域。中点的结果还能同时处理两种三次根方向，并确定合并全部中点相位时可检测的普通类群分量。

## 1. 每个分支的整单位及其乘积

令 \(F\) 为 \(E\) 上全部非零 \(k\) 和两种 \(\omega\) 方向的 \(f_r\) 的分裂域的合成。由[互补多项式的局部分裂](SECOND_CASE_MIDPOINT_BARLOW_TRANSFER.md#4-互补截线在-p-处的精确分裂)，\([F:E]\) 与 \(p\) 互素，\(F/E\) 在 \(p\) 上不分歧。对每个根 \(\theta\) 定义
\[
 (A_\theta,B_\theta,C_\theta)=(r-\theta,1-\theta,\theta),\qquad
 S_\theta=A_\theta+B_\theta=1+r-2\theta,\qquad
 s(r)=S_\tau=\frac{1+r^2}{1+r}.
\]
\(-f_r\) 是整系数首一多项式，三坐标均为整元。它们的费马和为零，且 \(A_\theta+C_\theta=r,\ B_\theta+C_\theta=1,\ A_\theta-B_\theta=r-1\) 均为单位。后一项用到 \(\Phi_{3p}(1)=1\)。因此三坐标的理想两两互素。三坐标均非零，因为 \(f_r(0)=r^p+1\) 为单位，\(f_r(1)=0\) 或 \(f_r(r)=0\) 会要求 \(|1-r|=1\)，而 \(r\) 的阶为 \(3p\)。

对 \(Z\in\mu_p\)，有三条精确乘积
\[
 \begin{aligned}
 \prod_\theta(A_\theta+Z B_\theta)&=-(r+Z)^p,\\
 \prod_\theta(A_\theta+Z C_\theta)&=(r+Z-1)^p,\\
 \prod_\theta(B_\theta+Z C_\theta)&=(1-r+rZ)^p .
 \end{aligned}                                                     \tag{1}
\]
例如第一式，把线性因子写为 \((r+Z)-(1+Z)\theta\)，在 \(X=(r+Z)/(1+Z)\) 处求 \(-f_r(X)\)。此处前两坐标的 \(p\) 次幂互消，只剩 \(X^p\)。后两式用同样方法在 \(X=r/(1-Z),\,1/(1-Z)\) 处求值，\(Z=1\) 时直接相乘。第一式右侧是单位，因为 \(r/Z\) 的阶为 \(3\) 或 \(3p\)，两种圆分多项式在 \(-1\) 处均为 1。左侧各项都是整元，所以每个 \(A_\theta+Z B_\theta\) 都是全局单位。特别地，
\[
 S_\theta\in O_F^\times,\qquad
 \prod_\theta S_\theta=-(1+r)^p,\qquad
 \prod_{\theta\ne\tau}S_\theta=-\frac{(1+r)^p}{s(r)} .              \tag{2}
\]
于避开对应因子的素处，式 (1) 给出全部形式分支的 \(p\) 次剩余符号之和为零。式 (2) 将互补分支之和定为中点符号的负值。求和遍及每个根，实在支撑至多选取其中一个剩余根，需另行控制它的出现位置和重数。

## 2. 第三个 Barlow 因子在 \(p\) 处的精确深度

固定 \(F\) 在 \(p\) 上的一个素处，用 \(\lambda=1-\zeta\) 规范化赋值 \(v_\lambda\)，故 \(v_\lambda(p)=p-1\)。令 \(b_\theta=\overline{(\theta-\tau)/\lambda}\)。旧稿的剩余多项式给出，每个 \(b_\theta\) 恰出现一次，取值为 \(0\) 和 \(X^{p-1}=C_0\) 的所有根，其中
\[
 C_0=
 \begin{cases}
 1,&p\equiv1\bmod3,\\
 -2\bar\omega^2,&p\equiv2\bmod3 .
 \end{cases}
\]
因 \(\omega s'(\omega)/s(\omega)=\omega^2-2\omega\)、\(s(\omega)=\omega^2\)，有
\[
 \frac{S_\theta}{\omega^2}\equiv
 1+\lambda\bigl[-k(\bar\omega^2-2\bar\omega)
                       -2\bar\omega^{-2}b_\theta\bigr]\pmod{\lambda^2}.
                                                                    \tag{3}
\]
记 \(d_\theta=v_\lambda(S_\theta/\omega^2-1)\)。若 \(p\equiv2\bmod3\)，\(\bar\omega^2-2\bar\omega\ne0\)，且任何非零 \(b_\theta\) 都在 \(\mathbb F_{p^2}\) 外，因为 \(b_\theta^{p^2}=4 b_\theta\)。故所有 \(d_\theta=1\)。

若 \(p\equiv1\bmod3\)，所有 \(b_\theta\) 跑遍 \(\mathbb F_p\)，所以恰有一个根的一阶系数为零。它满足 \(d_\theta=2\)。为证明等号，取[两个 Barlow 比值的多项式](SECOND_CASE_BARLOW_COMPLEMENT_COUPLING.md#1-两个-barlow-比值的单位根相位)
\[
 \mathcal F_p(M,N)=(M+N-1)^p+(1+N-M)^p+(1+M-N)^p .
\]
有 \(\mathcal F_p(r,S_\theta)=0\)。在 \(k\ne0,\ j=0\) 的相位上，旧稿给出 \(v_\lambda(\mathcal F_p(r,\omega^2))=p+1\)。也可直接计算。设 \(z=\zeta^k-1\)，把 \(2^{-p}\mathcal F_p(r,\omega^2)\) 的三项各自提取基坐标的 \(p\) 次幂 \((-1,-\omega,-\omega^2)\)，余下的相对增量分别是 \(-\omega z/2,\ z/2,\ -\omega^2 z/2\)。一次、二次、纯 \(p\) 次项的和为
\[
 \frac{\omega}{2}p z+\frac{1}{4}\binom p2 z^2
                  \bigl(-\omega^2-\omega-1\bigr)
                  +\frac{\omega}{2^p}z^p .
\]
其余项都进入 \(\lambda^{p+2}\)。其中原二次系数为零。用 \((1+z)^p=1\) 消去 \(z^p\) 后，线性系数 \(\omega p(2^{-1}-2^{-p})\) 被 \(p^2\) 整除，二次项为 \(-2^{-p}\omega\binom p2 z^2\)，赋值恰为 \(p+1\)。

在 \(N=\omega^2\) 处，\(p^{-1}\partial_N(2^{-p}\mathcal F_p)(r,\omega^2)\equiv 1/2\bmod\lambda\)，因为三个基坐标的 \(p-1\) 次幂均为 1，而它们对 \(N\) 的导数是 \(1/2,1/2,-1/2\)。因此将 \(N\) 从 \(\omega^2\) 改为 \(S_\theta\) 时，若 \(d_\theta\ge2\)，线性修正的赋值恰为 \(p-1+d_\theta\)，各更高次修正的赋值严格更大。与常数项比较得到 \(d_\theta=2\)。其余 \(p-1\) 个根深度均为 1。式 (3) 还表明这个唯一根恰为中点的条件是 \(p=7,\ \bar\omega=2\)。

## 3. 双根域及其局部 Artin 边界

令 \(\{\delta,\delta'\}=\{1,p\}\)，并取
\[
 L_\theta=F\bigl((\delta r)^{1/p},\,(\delta'S_\theta)^{1/p}\bigr).
\]
在 \(p\) 上，一条根式的赋值为 \(p-1\)，另一条除去三次根后是深度 \(d\) 的主单位。其中 \(\delta=1\) 时 \(d=1\)，\(\delta=p\) 时 \(d=d_\theta\)。三次根本身为 \(p\) 次方。非平凡线性组合若含有赋值为 \(p-1\) 的根式，其赋值不被 \(p\) 整除。若只含单位根式，其深度仍为 \(d<p\)。它在任一局部不分歧扩张中均无法开 \(p\) 次根，因为可能的根必约化为 1，而 \((1+\lambda u)^p\equiv1\bmod\lambda^p\)。所以 \(L_\theta/F\) 的次数为 \(p^2\)，且在 \(p\) 上完全分歧。事实上，若存在非平凡的不分歧商，其中必有一个 \(p\) 次不分歧子扩张，已被上述检查排除。

两个上编号分歧跳跃分别为 \(p-d,p\)。对深度 \(d\) 的单位 \(a\)，在其循环 \(p\) 次扩张中令 \(\beta=a^{1/p}-1\)，取整数赋值 \(v(\lambda)=p\)。由 \((1+\beta)^p=a\) 得 \(v(\beta)=d\)：右侧减 1 的赋值是 \(p d<p^2\)，如果 \(v(\beta)\ge p\)，左侧减 1 的每项都至少为 \(p^2\)；在 \(v(\beta)<p\) 时 \(\beta^p\) 是唯一最低项。对非平凡自同构 \(\sigma\)，\(v(\sigma\beta-\beta)=p\)。用均匀化元 \(\beta^h\lambda^j\)，其中 \(dh+pj=1\)，便得唯一跳跃 \(p-d\)。对赋值不被 \(p\) 整除的根式 \(a'\)，用 \((a'^{1/p})^h\lambda^j\) 作均匀化元，\(\sigma\) 将其乘以非平凡 \(p\) 次单位根，故跳跃为 \(p\)。通过上编号对商的相容性即可读出 \(L_\theta/F\) 的两个跳跃。 [Milne，《Class Field Theory》，第 I 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

令 \(H_K\) 为 \(K\) 的 Hilbert \(p\) 类域。因 \([F:K]\) 与 \(p\) 互素，且不分歧性在基变后保持，
\[
 H_K\cap F=K,\qquad L_\theta\cap H_K F=F.                            \tag{4}
\]
因此对任意 \(w\in\mathrm{Cl}(K)\{p\}\)，由 Chebotarev 定理可选正密度的 \(F\) 素理想，使其在 \(L_\theta H_K F/F\) 的 Frobenius 为 \((1,w)\)。去掉一次以上的绝对剩余次数和有限个坏素数仍有正密度。此时 \(F_{\mathfrak P}=\mathbb Q_\ell\)，\(\mathfrak P\) 在 \(K\) 的下方素理想也具有普通 \(p\) 类 \(w\)。[Milne，《Class Field Theory》，第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

这些素处允许真正的局部双根状态。给定任意 \(e\ge1\)，设 \(V=1,\ R=r+\ell^e\)。在 \(\theta\) 的剩余方向 Hensel 提升方程 \(f_R(T)=0\)，从而得到坐标 \((A,B,C)=(R-T,1-T,T)\) 的精确 \(\mathbb Q_\ell\) 费马等式。各坐标和三条线性和均为单位，可取
\[
 m^p=\delta R,\qquad v=1,\qquad n^p=\delta'(1+R-2T)
\]
匹配指定双根的剩余分支。由于 \(p\ne\ell\)，\(v_\ell(m-(\delta r)^{1/p})=e\)。若 \(\theta\ne\tau\)，去掉根碰撞的有限坏素数即有 \(T\not\equiv\tau\bmod\ell\)，所以这是互补分支，可同时指定任意重数 \(e\) 和任意普通 \(p\) 类。这个结论针对单个分支的双根检测。它仍留下实际整数所选全部素数及其重数之间的全局关系。

## 4. 中点双根最大公因子保留全部重数

在原整数第二情形中，按中点置换坐标为 \((A,B,C)\)。用 \(U=A+C=m^p/\delta,\ V=B+C=v^p,\ W=A+B=n^p/\delta'\)。取 \(\rho^p=\delta r,\ \sigma^p=\delta' s(r)\)，令 \(L_1=E(\rho)\)，\(L_2=E(\rho,\sigma)\)。第 3 节也适用于 \(F\) 换为 \(E\) 的中点根。定义 \(L_2\) 中的理想
\[
 \mathfrak D=\gcd\bigl((m-\rho v),\,(n-\sigma v)\bigr)_{p'} .
\]
则 \(N_{L_2/L_1}\mathfrak D\) 恰等于旧稿式 (4) 从 \((m-\rho v)_{p'}\) 剥出的中点最大公因子，重数全部相同。因此 \(N_{L_2/K}\mathfrak D\) 恰为相应的二次型格点理想。

证明。若一颗素理想属于该最大公因子，记 \(R=U/V,\ T=C/V\)。由第一项知 \(R\equiv r\)，而第二项给 \(W/V\equiv s(r)\)。因 \(W/V=1+R-2T\)，得到 \(T\equiv\tau\)，恰为中点。这里 \(\ell\equiv1\bmod 3p\)，由第一项的非零圆分相位推出，故 \(2\) 为单位。反过来在 \(L_1\) 的真实中点素处，由整数 Barlow 关系 \(n/v\bmod\ell\) 确定唯一一个匹配的 \(\sigma\) 分支。该素处在 \(L_2/L_1\) 完全分裂，所选素理想的剩余次数为 1。若其在第一项中的重数是 \(e\)，旧稿已经给出 \(v_\ell(C^2-AB)=v_\ell(R-r)=e\)，从而
\[
 T-\tau=\frac{C^2-AB}{V^2(1+R)}
                         +\frac{R-r}{(1+R)(1+r)}\equiv0\bmod\ell^e .
\]
于是 \(W/V-s(r)\equiv0\bmod\ell^e\)，由 \(p\) 次幂差得 \(n-\sigma v\) 的重数至少为 \(e\)。最大公因子因此保留整个重数。范数到 \(L_1\) 时只有所选分支；展开到 \(L_2\) 的第一项自身还包含同一中点上方的其他 \(p-1\) 个分支。

**所有根在好素处的分配。** 在 \(F(\rho)\) 中，剔除依赖 \(p,r\) 的有限素数集，保留 \(f_r\) 的各根在剩余域中互不相同，并使
\[
 V_\theta^\pm=\pm A_\theta^{p-1}-B_\theta^{p-1}+C_\theta^{p-1}
\]
在该处均为单位。两者确实非零。在 \(p\) 处，\(p\equiv1\bmod3\) 时它们分别约化为 \(1,-1\)，\(p\equiv2\bmod3\) 时分别约化为 \(-2\bar\omega,2\bar\omega^2\)。每颗 \(m-\rho v\) 的好素理想 \(\mathfrak P\) 都唯一选择满足 \(T\equiv\theta\) 的根。若 \(e=v_{\mathfrak P}(m-\rho v)\)，由 \(f_R(T)=0\) 和 \(f'_r(\theta)=p V_\theta^-\) 为单位，先得 \(T-\theta\equiv0\bmod\mathfrak P^e\)。再作一次展开，得到
\[
 \frac{W}{V}-S_\theta
   \equiv\frac{V_\theta^+}{V_\theta^-}(R-r)\pmod{\mathfrak P^{2e}} .
                                                                    \tag{8}
\]
其赋值恰为 \(e\)。令 \(\sigma_\theta^p=\delta'S_\theta\)。因为 \(n/v\) 约化为一个 \(p\) 次根，在 \(L_\theta=F(\rho,\sigma_\theta)\) 中有唯一一颗上方素理想使 \(n-\sigma_\theta v\) 消失，重数也是 \(e\)。所以在好素处，整个第一项理想等于各分支带重数范数的乘积
\[
 (m-\rho v)_{\rm good}
   =\prod_\theta N_{L_\theta/F(\rho)}
       \left(\gcd\bigl((m-\rho v),(n-\sigma_\theta v)\bigr)_{\rm good}\right).
                                                                    \tag{9}
\]
中点范数在去 \(p\) 后已由本节前半证明，无需剔除判别式坏素。式 (9) 确定了互补部分在每个好素处的分支与重数，其各分支的普通理想类仍须从全局整数支撑获得。

## 5. 同时检查一个中点相位的两种三次根方向

固定 \(x=\zeta^k\ne1\)。令 \(s_+=s(\omega x),\ s_-=s(\omega^2x)\) 及 \(D(X)=1-X+X^2\)。有
\[
 s_+s_-=\frac{D(x^2)}{D(x)},\qquad
 q_k=x^{-1}s_+s_-=\frac{x^2+x^{-2}-1}{x+x^{-1}-1}.                 \tag{5}
\]
于是
\[
 M_k=E(p^{1/p},\,\zeta^{1/p},\,s_+^{1/p},\,s_-^{1/p})
\]
包含 \(k,-k\) 的两种三次根方向和 \(\delta=1,p\) 的全部中点双根域，因为 \(s(r^{-1})=s(r)/r\)。其次数为 \(p^4\)，在 \(p\) 上完全分歧。

证明。取另一个单位 \(u_k=\omega^{-1}s_+/s_-\)。在模 \(p\) Kummer 类中，由于 \(2\) 可逆，\((s_+,s_-)\) 可替换为 \((q_k,u_k)\) 并保留 \(\zeta\)。令 \(t\) 为 \(x\) 的三阶形式对数，即 \(t\equiv-k\lambda\bmod\lambda^2\)，\(x\equiv\exp(t)\bmod\lambda^4\)。在单位深度 1 时使用截至三阶的形式对数 \(\log_{<4}(1+z)=z-z^2/2+z^3/3\)，它对模 \(\lambda^4\) 的乘积可加。由 (5) 与 \(s(r^{-1})=s(r)/r\) 得
\[
 \begin{aligned}
 \log_{<4}q_k&\equiv3t^2,\\
 \log_{<4}u_k&\equiv3(\omega^2-\omega)t+3(\omega-\omega^2)t^3
                       \pmod{\lambda^4}.
 \end{aligned}                                                     \tag{6}
\]
第二式可写为 \(g(t)-g(-t)-t\)，其中 \(g(t)=\log(s(\omega e^t)/s(\omega))\) 作形式展开。直接求导得 \(g'(0)=\omega^2-2\omega,\ g'''(0)=9(\omega-\omega^2)\)。

以 \(x=\zeta^k\) 代替 \(\zeta\) 不改变生成空间。在 \(p\equiv2\bmod3\) 时，\(x,u_k\) 的一次系数在 \(\mathbb F_p\) 上线性无关，\(q_k\) 的二次系数非零。在 \(p\equiv1\bmod3\) 时，若消去一次项，二次项检测 \(q_k\)。再消去二次项，三次项检测 \(u_k\)。这里系数若模 \(\lambda\) 为零，实际属于 \(p\mathbb Z_p\)，乘 \(t\) 后的误差已超过所用精度。故任何非零单位组合在深度至多 3 处非平凡。再加上 \(v_\lambda(p)=p-1\)，得到四个局部独立的根式方向。每个非平凡循环子扩张在 \(p\) 上分歧，和第 3 节一样可推出完全分歧。由此 \(M_k\cap H_K E=E\)。即使在两种三次根方向都完成开根，并同时要求 \(p\) 与 \(\zeta\) 开根，固定相位处的普通 \(p\) 类仍可以任意指定。

## 6. 合并全部中点相位时的准确交域

令 \(M_{\rm all}\) 为所有 \(M_k\) 的合成。记 \(e_d\) 为 \(\sigma_a(\zeta)=\zeta^a\) 的模 \(p\) 特征 \(a^d\) 的幂等元，\(\gamma_d=e_d[1-\zeta]\in K^\times/K^{\times p}\)。记 \(B_d\) 为 Bernoulli 数。则 \(M_{\rm all}\cap H_K E\) 是 \(E\) 上的 Kummer 扩张，其根式空间由以下方向生成
\[
 \boxed{\quad
 \gamma_d,\qquad 2\le d\le p-3,\quad d\ {\rm even},\quad
    (2^d-1)(3^d-1)\not\equiv0\bmod p,\quad p\mid\operatorname{num}B_d .
 \quad}                                                          \tag{7}
\]
若某个 \(\gamma_d\) 在 \(K^\times/K^{\times p}\) 为零，对应方向自动省去。在 Artin 配对中，根式权重 \(d\) 对应普通类权重 \(1-d\bmod p-1\)。

证明。\(K^\times/K^{\times p}\) 嵌入 \(E^\times/E^{\times p}\)，其像是 \(\mathrm{Gal}(E/K)\) 的不变部分，这由二次范数及 \(2\in\mathbb F_p^\times\) 得到。\(H_K E\) 中的所有阶 \(p\) 根式扩张均可由 \(K\) 中的类给出，故只需求 \(M_{\rm all}/E\) 根式空间的不变部分。对两种三次根方向取范数，由 (5) 知它由 \([p],[\zeta],[q_k]\) 生成。\([p]\) 的赋值和 \([\zeta]\) 的一次深度排除它们在不分歧子空间的非零系数。

由 \(D(X)=(1-X^6)(1-X)/((1-X^3)(1-X^2))\) 得
\[
 [q_k]=(\sigma_2-1)^2(\sigma_3-1)\sigma_k[1-\zeta]-k[\zeta].
\]
所以对偶数 \(2\le d\le p-3\)，有
\(e_d[q_1]=(2^d-1)^2(3^d-1)\gamma_d\)；平凡分量为零，奇分量因 \(q_k\) 为实单位而为零。于是 \(q_k\) 生成的空间恰为这些非零乘子对应的 \(\gamma_d\) 的张成。

每个 \(q_k\) 是全局单位，故只需检查 \(p\) 处的不分歧性。\(K_\lambda\) 的唯一不分歧 \(p\) 次扩张是 \(\mathbb Q_p\) 的不分歧 \(p\) 次扩张与 \(K_\lambda\) 的合成。复共轭在扩张群上作用平凡，在 \(\mu_p\) 上取逆，故非零不分歧根式线是奇的。实单位根式要在 \(p\) 处不分歧，就须在 \(K_\lambda\) 中已经是 \(p\) 次方。

以形式参数 \(t\equiv-\lambda\bmod\lambda^2\) 写 \(\zeta=\exp(t)\) 到所需精度。展开
\[
 \log\!\left(\frac{\exp(t)-1}{t}\right)
      = t/2+\sum_{\substack{m\ge2\\m\ {\rm even}}}
                  \frac{B_m}{m\,m!}t^m
\]
并代入 (5)，得 \(\log q_k\) 的第 \(m\) 个系数为
\[
 k^m(2^m-1)^2(3^m-1)\frac{B_m}{m\,m!}.
\]
这里对 \(m\le d\le p-3\) 作形式截断，代回与实际局部对数模 \(\lambda^{d+1}\) 一致。对数的初始深度至少为 2。用 Teichmüller 提升的特征幂等元投影，模 \(\lambda^{d+1}\) 只剩次数 \(d\) 的项。因为 \(\sigma_a\) 在 \(\lambda^j/\lambda^{j+1}\) 上乘 \(a^j\)，该权重上的非零对数深度与 \(d\) 模 \(p-1\) 同余。若首项系数为零，深度至少变为 \(d+p-1\)，在实主单位群的 \(p\) 倍对数格中；若首项非零，深度是 \(d<p+1\)，无法在该格中。用实局部对数和指数的互逆性，即得 (7) 的 Bernoulli 条件。

例如 \(p=37,d=32\)，\(2^{32}\equiv7,\ 3^{32}\equiv16\bmod37\)，且 \(37\mid\operatorname{num}B_{32}\)。取 \(\ell=149,\ \zeta\mapsto16\)。令 \(c_k=36^{-1}k^{-32}\bmod37\)，于是 \(\prod_{k=1}^{36}q_k(16)^{4c_k}\equiv85\bmod149\)，其中 \(q_k(16)\) 指代入 \(\zeta=16\) 的值。该符号非 1，直接验证交域非平凡。这个方向与手稿已知的 37 次不分歧实单位同权重。[37 次辅助素理想的生成](SECOND_CASE_AUXILIARY_GENERATORS.md#4-对-37-独立证明辅助素理想生成要求)

因此若把全部中点相位一起用作辅助素数的分裂条件，允许的普通类恰为 (7) 对应交域的消灭子，仍包含 \(p\mathrm{Cl}(K)\{p\}\)。同样的结论可基变至 \(F\)，因为 \(M_{\rm all}H_K E/E\) 的次数为 \(p\) 幂而 \([F:E]\) 与 \(p\) 互素。真实整数支撑只选择其对应相位和分支。确定它的带重数普通 Artin 和，以及和低次数余项合并后的挠类，仍需使用同一个整数解的全局因式分解。第一情形的一般论证和第二情形的严格下降仍未闭合。

## 7. 有限复核

对 \(5\le p\le31\) 的八个素数，在 \(\ell=6pv+1\) 为素数且 \(1\le v\le23\) 的范围内比较 68910 个有限域结果式与式 (1)。在 \(p\le100,\ p\equiv1\bmod3\) 的两个本地方向上，将 \(\lambda^{1-p}g_r(\tau+\lambda X)\) 模 \(\lambda^2\) 的非零简单根 Hensel 提升，直接得到 65808 个深度 1、1032 个深度 2，并核对 2064 项式 (6) 的三阶展开。

对 \(p=5\)，在 \(\ell=151,331,601,1231\) 验证互补和中点的两种 \((\delta,\delta')\) 共四种局部提升。分别令 \(e=1,2,3,4\) 并提升至模 \(\ell^5\)，核对两条根式关系、中点最大公因子的重数及式 (8) 所给的两个赋值相等。第 6 节的 \(p=37\) 例另核对了 \(\gamma_{32}\) 的剩余符号为 30，取幂 \((2^{32}-1)^2(3^{32}-1)\bmod37\) 后恰为 85。

沿实际互补支撑的加权 Artin 零和，以及合并全部分支所能检测的普通类方向，见[整体互反与局部迹检验](SECOND_CASE_BARLOW_GLOBAL_BRANCH_RECIPROCITY.md)。
