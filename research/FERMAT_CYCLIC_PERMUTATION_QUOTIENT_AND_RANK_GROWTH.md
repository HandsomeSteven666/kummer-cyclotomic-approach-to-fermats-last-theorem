# 三循环费马商的有理模型与圆分三次层的秩增长

指数 37 另有[亏格十八商上的完整秩反证](FERMAT_37_GROSS_TRACE_AND_CASSELS_TATE.md)。本文亏格六的小商仍保留独立的秩问题。

设 \(p\ge13\) 为 \(1\bmod3\) 的素数，\(K=\mathbf Q(\zeta_p)\)，\(\Delta=\mathrm{Gal}(K/\mathbf Q)\)，\(H\le\Delta\) 是唯一的三阶子群，\(E=K^H\)。写 \(p-1=3^n m,\ 3\nmid m,\ s=3^{n-1}\)。令 \(D\) 为 \(K\) 内次数为 \(3^n\) 的域，\(D_0\subset D\) 为次数 \(s\) 的域。下文的秩均为 Mordell–Weil 秩。

**定理。** 第 1 节显式构造一条定义在 \(\mathbf Q\) 上的曲线 \(B\)，亏格 \((p-1)/6\)。记 \(A=\mathrm{Jac}(B)\)。同一指数若有本原非零费马解，则同时有
\[
 \operatorname{rank} A(\mathbf Q)\ge2,\qquad
 \operatorname{rank} A(D)-\operatorname{rank}A(D_0)\ge4s.             \tag{1}
\]
换言之，只须证明 \(A(\mathbf Q)\) 的秩至多一，或证明 \(A(D)\otimes\mathbf Q\) 中本原 \(3^n\) 次有理表示的重数至多一，就排除该指数的两个费马情形。这里没有 Vandiver 假设，也不需要预先知道纯域 \(\mathbf Q(\sqrt[p]{2})\) 的类数。由反例构造的点、几何分解在有理域上的下降方式以及数域次数均在下文给出。几何三因子分解有既往文献。[Hidalgo–Rodríguez](https://arxiv.org/abs/1508.00401) · [Tafazolian，三循环商的几何构造](https://arxiv.org/abs/2611.08176)

## 1. 从一个 Eisenstein 范数写下有理商曲线

在 Eisenstein 整数环分解 \(p\)，取 \(0<u\le v\) 使 \(p=u^2+uv+v^2\)。存在性来自该环的欧几里得性与 \(p\equiv1\bmod3\)，由单位与共轭可把生成元写为 \(u-v\zeta_3\) 的该种形式。\(u=v\) 只可能给 \(p=3\)。令 \(F:X^p+Y^p+Z^p=0\)。在三坐标非零处置
\[
 a=(X/Z)^u(Y/Z)^v,\qquad b=(X/Z)^{-(u+v)}(Y/Z)^u,\qquad
 [U:V:W]=[ab:b:1].
\]
于是 \(a=U/V,\ b=V/W,\ (ab)^{-1}=W/U\)。三循环 \(\rho:(X,Y,Z)\mapsto(Y,Z,X)\) 循环置换这三个比值，因而在新坐标中也为循环置换。格矩阵的行列式是 \(p\)，且
\[
 (X/Z)^p=a^u b^{-v},\qquad (Y/Z)^p=a^{u+v}b^u .
\]
代回 \(F\) 方程得到
\[
 C:\quad P=U^{u+v}V^u+V^{u+v}W^u+W^{u+v}U^u=0.                      \tag{2}
\]
以下曲线均取光滑射影正规化。环面上的单项式映射次数 \(p\)，其核为费马对角自同构群的 \(p\) 阶子群，且核的每个元素保持 \(F\)。环面上 (2) 的整条逆像恰好为原费马曲线，且映射满，故 (2) 几何既约，函数域等于核的不变域。得到上一稿指标 \((u,v,-u-v)\) 的商 \(C\)；三个指标非零互异，因为 \(p=u^2+uv+v^2\) 且 \(p\ge13\)（特别是 \(2u+v,u+2v<p\)）。\(C\) 的剩余 \(p\) 阶覆叠群在 \(K\) 上定义，底曲线为 \((X^p:Y^p:Z^p)\) 所在的直线，全分歧的三点是原三个坐标轴的像。Riemann–Hurwitz 给 \(g(C)=(p-1)/2\)。[费马商与指标约定](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)

令 \(B=C/\langle\rho\rangle\)，\(\pi:C\to B\)。底直线上 \(\rho\) 恰有两个几何不动点，均在三分歧点以外。上方的每个 \(p\) 元纤维可看成 \(\mathbf F_p\) 的仿射直线；\(\rho\) 以非平凡的三次单位根为线性部分（两行指标模 \(p\) 成比例，倍数有阶三），因而各有唯一不动点。其余点均不固定。由次数三、两个全分歧点，得 \(g(B)=(p-1)/6\)。

计算 \(B\) 时可以完全去掉群作用。令 \(e_1,e_2,e_3\) 为 \(U,V,W\) 的初等对称式，\(\delta=(U-V)(V-W)(W-U)\)，\(\mathcal D=\delta^2=e_1^2e_2^2-4e_2^3-4e_1^3e_3-27e_3^2+18e_1e_2e_3\)。以换位 \(\iota\) 交换 \(U,V\)，将
\[
 S=P+P^\iota,\qquad T=(P-P^\iota)/\delta
\]
表示为 \(e_1,e_2,e_3\) 的多项式。则 \(B\) 的有理模型是在权 \((1,2,3)\) 的射影平面中取
\[
                          S^2-\mathcal D\,T^2=0.                      \tag{3}
\]
证明可在 \(e_1\ne0,\ \delta T\ne0\) 上用 \(e_1=1\)。此处三循环不变量由 \(e_2,e_3,\delta\) 生成，\(\delta=-S/T\)。反过来，三次式的三个根给出的排序恰有三种符合该 \(\delta\)，三者由循环互换。该开集非空，因为 \(P^\iota\) 与 \(P\) 是不同的几何既约方程，且 \(P\) 不整除 \(e_1\delta\)。消元式拉回等于 \(4PP^\iota\)，换位交换两分量，其在对称商中像相同；故此式取约化正规化即得所需模型。

## 2. 在有理点上分别取三循环的不变部分与余下部分

记 \(J=\mathrm{Jac}(C)\)，并在本节张量 \(\mathbf Q\)。有
\[
 J(\mathbf Q)^\rho=\pi^*A(\mathbf Q),\qquad
 J(\mathbf Q)=J(\mathbf Q)^\rho\oplus\ker(1+\rho+\rho^2).
\]
确实 \(\pi_*\pi^*=3,\ \pi^*\pi_*=1+\rho+\rho^2\)。假定有非零本原费马点，六个排列在 \(J(\mathbf Q)\) 上给出六个线性独立的除子类，由[已有二进积分证明，第 2 节](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)。基点可取三尖点的平均，因尖点差均为挠，两种取法在张量 \(\mathbf Q\) 后相同。六点分成两个长为三的 \(\rho\) 轨道，从而生成两份有理正则表示。每个轨道的和给不变部分一个生成元，两个点差给余下部分两个生成元，六者总秩为六。若置
\[
 r=\operatorname{rank}J(\mathbf Q),\qquad r_0=\operatorname{rank}A(\mathbf Q),
\]
则对反例有 \(r_0\ge2,\ r-r_0\ge4\)。这两个点差方向的独立性对第二个不等式至关重要；单用总秩六不能推出 (1) 的秩差界。

即使不假设费马反例，\(A(\mathbf Q)\) 也有一枚显式非挠类。取 \(\delta_3=\zeta_3\)，将原曲线上两点 \((\delta_3:\delta_3^2:1),(\delta_3^2:\delta_3:1)\) 映到 \(C\)，记为 \(Q,Q'\)。两点均被三循环固定。Gross–Rohrlich 定理 2.1 给 \(Q+Q'-2C_X\) 在 \(J(\mathbf Q)\) 上非挠，因本商三个指标均不相等；这里的尖点选择只改变挠类。将其推到 \(B\)，再拉回，得到原类的三倍模挠，故 \(\pi(Q)+\pi(Q')-2\pi(C_X)\) 在 \(A(\mathbf Q)\) 上亦非挠。这给后续 Chabauty 计算一个有理基点和一个可实际求对数的 Mordell–Weil 元素。结合第 7.1 节，\(p=13,19\) 的小商有理秩都恰为一。[Gross–Rohrlich，定理 2.1](https://doi.org/10.1007/BF01403161)

## 3. 把两个有理表示换成圆分域上的实际秩

先给不依赖反例的恒等式
\[
          \operatorname{rank}A(D)=s r,\qquad
          \operatorname{rank}A(D_0)=s r_0.                            \tag{4}
\]
写 \(V=J(K)\otimes\mathbf Q\)。覆叠群作用给 \(K\) 的乘法，因为覆叠生成元各幂之和通过亏格零的底曲线。算术群 \(\Delta\) 对这个 \(K\)-向量空间半线性作用，作用在系数上是 \(K/\mathbf Q\) 的通常作用。Galois 下降给 \(\dim_K V=\dim_{\mathbf Q}V^\Delta=r\)。几何自同构 \(\rho\) 在系数上诱导 \(H\) 的一个生成元，因为它共轭一个覆叠生成元到其非平凡三阶倍数对应的幂。故同样的向量空间下降给
\[
 W=V^\rho=\pi^*(A(K)\otimes\mathbf Q),\qquad
 K\otimes_E W\simeq V,\qquad \dim_E W=r.
\]
几何 \(\rho\) 在 \(\mathbf Q\) 上定义，和所有算术 Galois 作用交换。这里要分别使用几何与算术的两个三阶作用。

令 \(S_0=\mathrm{Gal}(K/D)\)，其阶 \(m\) 与三互素。在 \(E\) 上 \(S_0\) 作用忠实，\(E^{S_0}=D_0\)。对 \(W\) 的 \(S_0\) 半线性作用作下降，得到 \(\dim_{D_0}W^{S_0}=r\)，即 (4) 第一式。再对算术 \(H\) 取不变量。\(W^H=\pi^*(A(E)\otimes\mathbf Q)\) 是 \(E\)-向量空间，算术 \(\Delta/H\) 在其上半线性作用，故 \(\dim_E W^H=r_0\)。同样在 \(W^H\) 对 \(S_0\) 作下降，就给 (4) 第二式。与第 2 节合并即证 (1)。

在 \(D\) 上，\(\mathrm{Gal}(D/\mathbf Q)\) 是 \(3^n\) 阶循环群。相对 \(D_0\) 的迹核只含其唯一的本原有理简单表示 \(\mathbf Q(\zeta_{3^n})\)，维数 \(2s\)；这由 \(T^{3^n}-1\) 的圆分多项式分解立即得到。因此该表示在 \(A(D)\otimes\mathbf Q\) 中的重数恰为 \((r-r_0)/2\)，反例至少需要两份。

## 4. 把反例的两个轨道送入三次层的迹核

令 \(\tau\) 为 \(C_K\) 的一个覆叠生成元，将 \(\zeta_p\mapsto\tau\) 解释为 \(K\) 的端同态作用。置
\[
 \gamma=\sum_{a\in S_0}\zeta_p^a\in D.
\]
对第 2 节两个轨道任选代表 \(P_1,P_2\)（已减基点），则
\[
    Z_i=\pi_*\big(\gamma(1-\rho)P_i\big)\in A(D)\otimes\mathbf Q,
    \qquad \mathrm{Tr}_{D/D_0} Z_i=0.                               \tag{5}
\]
迹为零，因为 \(\mathrm{Tr}_{D/D_0}\gamma\in D_0\subset E\) 与 \(\rho\) 交换，且 \(\pi_*(1-\rho)=0\)。可取整尖点为基点，并乘统一整数去除尖点差的挠性，得到实际有理除子类。

每个 \(Z_i\) 及其算术共轭生成恰一份本原表示，且两份独立。为证非零，\(\gamma\) 的算术共轭是 \(\{\zeta_p^a:1\le a<p\}\) 这组有理基在不同 \(S_0\) 陪集上的和，故组成 \(D\) 的有理基。若对一个有理 \(x\in V^\Delta\) 有 \(\pi_*(\gamma x)=0\)，便有 \(\pi_*(d x)=0\) 对全部 \(d\in D\)。投影 \(\pi^*\pi_*\) 与 \(E\) 交换，且 \(ED=K\)，故 \(\sum_{j=0}^2 \rho^j(k)\rho^j(x)=0\) 对所有 \(k\in K\)，其中 \(\rho^j(k)\) 指系数的域自同构。不同域自同构线性独立，在 \(V\) 的任一 \(K\)-坐标上应用即得 \(x=0\)。取 \(x=(1-\rho)P_i\) 便证 \(Z_i\ne0\)。由于原六点有理且有理线性独立，由 \(K\otimes_\mathbf Q V^\Delta\simeq V\) 它们也在 \(V\) 上 \(K\)-线性独立。两个轨道的 \(K\)-张成空间遂互不相交，各自对几何 \(\rho\) 与算术 \(\Delta\) 稳定，故 (5) 两份表示相交为零。

## 5. 三个非正则指数及一条亏格二模型

| \(p\) | \((u,v)\) | \(g(B)\) | \([D:\mathbf Q]\) | \([D_0:\mathbf Q]\) | 反例要求的秩增长 | 反例要求的 \(\operatorname{rank}A(D)\) |
|---:|---:|---:|---:|---:|---:|---:|
| 37 | (3,4) | 6 | 9 | 3 | \(\ge12\) | \(\ge18\) |
| 67 | (2,7) | 11 | 3 | 1 | \(\ge4\) | \(\ge6\) |
| 103 | (2,9) | 17 | 3 | 1 | \(\ge4\) | \(\ge6\) |

例如 \(p=37\) 可取循环式 \(U^7V^3+V^7W^3+W^7U^3=0\)，其三循环商由 (3) 给出。只须证明该亏格六 Jacobian 在 \(\mathbf Q\) 上的秩至多一；另一独立的充分条件是它在九次层的本原表示重数至多一。这里的 \(D\) 必须取九次域。只取三次域会落入 \(E\)，看不到两个秩差方向。

取 \(p=13,\ (u,v)=(1,3)\) 可对模型转换作低亏格核查。写 \(x=e_2/e_1^2,\ z=e_3/e_1^3\)。式 (3) 除去公共常数后化为
\[
 (13x^2-16x+7)z^2+(-12x^3+14x^2-7x+1)z+x^5=0 .
\]
对 \(z\) 配方并除去判别式中的平方 \((x-1)^2\)，得到
\[
 Y^2=1-12x+52x^2-104x^3+104x^4-52x^5.
\]
右侧五次式的判别式为 \(2^8 13^3\)，无重根，故该模型确有亏格二。[符号恒等式、整格与有限域商映射复算](verify_fermat_cyclic_permutation_quotient.py)

式 (4) 为域与秩的恒等式。费马反例给出的只是 (1) 的下界；第 6–7 节将给出三个非正则指数在此商上的无条件上界。其他路径已覆盖的固定指数与一般非正则指数的缺口见[项目核查](../PROOF_AUDIT_2026-11-24.md)。

## 6. 小 Jacobian 上定义在有理数域的整条 \(p\) 同源链

写 \(e=[E:\mathbf Q]=(p-1)/3=2g(B)\)，\(\lambda=1-\zeta_p,\ \eta=N_{K/E}\lambda,\ \mathfrak l=(\eta)\subset\mathcal O_E\)，\(\omega\) 为模 \(p\) 圆分特征。对 \(0\le i\le e\) 置 \(A_i=A/A[\mathfrak l^i]\)，其中 \(A_0=A\)。则 \(A_i\) 均在 \(\mathbf Q\) 上定义，各次商的同源 \(\phi_i:A_i\to A_{i+1}\) 满足
\[
 \ker\phi_i\simeq\mathbf F_p(\omega^{-1-3i}),\qquad 0\le i<e.        \tag{6}
\]
它们的合成在 \(A_e\simeq A\) 下为 \([p]\)。

先说明整端同态。\(\pi^*\) 在 Jacobian 上为单射，因为核被三杀，若非零，则一个非平凡三挠线丛给 \(B_{\overline{\mathbf Q}}\) 一座连通非分歧三次循环覆盖，其拉回 \(C\) 后平凡。于是 \(C\to B\) 通过该覆盖，按次数必为该非分歧覆盖，与第 1 节的两个分歧点冲突。故把 \(A\) 认作 \(J\) 的 \(\rho\)-固定部分的单位连通分支；\(\mathcal O_E\subset\mathbf Z[\zeta_p]\) 与 \(\rho\) 交换，保持这个子簇，给出整端同态。算术 Galois 作用取相应系数的通常共轭，保持 \(\mathfrak l\)，故各商及其商映射有理。由于 \([E:\mathbf Q]=2\dim A\)，有理同调在 \(E\) 上秩一，乘 \(\eta\) 的次数为 \(|N_{E/\mathbf Q}\eta|=p\)。又 \((p)=\mathfrak l^e\)，故得到上述合成。

以下核对式 (6) 的初始字符，以推前表示几何 \(\rho\) 的作用。记 \(C_X,C_Y,C_Z\) 为 \(C\) 上三个有理分歧点。\(T_X=[C_X-C_Z]\) 有阶 \(p\)，生成 \(J[\lambda]\)，这是因为 \(p\) 倍主除子来自底坐标函数、不同点之差在正亏格上非主，且 \(\deg(\lambda)=p\)。环面坐标 \(a\) 给关系 \(u T_X+v[C_Y-C_Z]=0\)，可由其 \(p\) 次幂在底曲线上的除子求出。几何 \(\rho\) 将 \(T_X\) 送到 \([C_Z-C_Y]=(u/v)T_X\)。写 \(h=u/v\bmod p\)。它也给出 \(\rho\) 对覆叠群的共轭作用，因对原对角指数 \((i,j)\) 的作用为 \((j-i,-i)\)，新权 \(uj-(u+v)i=h(ui+vj)\bmod p\)。

在 \(J[\lambda^{k+1}]/J[\lambda^k]\) 上用 \(\lambda^k\) 识别到 \(J[\lambda]\)。几何 \(\rho\) 的字符为 \(h^{1-k}\)，算术 Galois 的字符为 \(\omega^{-k}\)，由于后者固定 \(T_X\)，且 \(\sigma(\lambda)/\lambda\equiv\omega(\sigma)\bmod\lambda\)。在 \(k=0,1,2\) 三层中，几何不变量只在 \(k=1\) 出现。又 \((\eta)\mathcal O_K=(\lambda^3)\)，且 \(A[\mathfrak l]\) 是其中一维固定子群，所以该线上的算术字符是 \(\omega^{-1}\)。这一步仅用三个分次及三阶平均。对更高分次用 \(\eta^i\) 识别到此线，再用 \(\sigma(\eta)/\eta\equiv\omega(\sigma)^3\bmod\mathfrak l\)，即得 (6)。

## 7. 由类群与局部同源像给出秩上界

下标均按 \(p-1\) 取模。置 \(j_i=2+3i\)；这 \(e\) 个权恰为 \(j\equiv2\bmod3\) 的全部权，均异于 \(0,1\)。令
\[
 a_j=\dim_{\mathbf F_p}\mathrm{Cl}(K)[p]^{\omega^j},\qquad
 c_j=[j\text{ 为偶数}]+a_j-a_{1-j}.
\]
令 \(I\) 为那些 \(i\) 使 \(\phi_i:A_i(\mathbf Q_p)\to A_{i+1}(\mathbf Q_p)\) 不满的下标。则
\[
 \operatorname{rank}A(\mathbf Q)
 \ \le\ \sum_{j\equiv2\bmod3}a_j+\sum_{i\in I}c_{j_i},\qquad
 c_j\in\{0,1\},\quad c_j+c_{1-j}=1,\quad |I|=g(B).                 \tag{7}
\]
右端恰为全体单步 \(\phi_i\)-Selmer 群的维数之和。特别地，若右端至多一，(1) 给出该指数两个情形的费马反证。式 (7) 将圆分端同态上的下降改写成有理数域上单个字符的局部满射性问题。

为证 (7)，在 \(K\) 上用 Kummer 同构，按 \(\mathrm{Gal}(K/\mathbf Q)\) 的阶与 \(p\) 互素作限制下降。式 (6) 中核的上同调 \(H^1(\mathbf Q,\ker\phi_i)\) 遂识别为 \((K^\times/K^{\times p})^{\omega^{j_i}}\)，其中从 \(\mu_p\) 的 Kummer 同构换到核的字符时有扭转 \(\omega^{-2-3i}\)。原费马 Jacobian 在 \(p\) 以外有好约化，\(A_i\) 都是它的同源因子，因而也有好约化（用好约化的惯性判据）。在 \(\ell\ne p\) 的局部 Selmer 条件恰为非分歧性，由好约化上次数与 \(\ell\) 互素的同源及有限域上的 Lang 定理可知。实位上 \(p\) 为奇数。在 \(K\) 的唯一 \(p\) 位，赋值模 \(p\) 是平凡字符，故这些权上的赋值自动为零。于是只剩 \(p\) 处检验，候选群为虚单位，即群 \(K^\times/K^{\times p}\) 中各赋值均为 \(p\) 倍的相应子空间。

取理想的 \(p\) 次根给虚单位到 \(\mathrm{Cl}(K)[p]\) 的满射，核为单位模 \(p\) 次幂。Dirichlet 单位定理的 Galois 表示在非平凡偶权各贡献一维，其他贡献只可能在 \(\omega\) 的挠元。故权 \(j\) 的候选群有维数 \([j\text{ 偶}]+a_j\)。其在 \(K_\lambda\) 成为 \(p\) 次幂的子群，恰为处处非分歧并在 \(\lambda\) 分裂的 Kummer 特征。由于 \((\lambda)\) 主，每个非分歧阿贝尔扩张在此位完全分裂。类域论将此核识别为 \(\mathrm{Hom}(\mathrm{Cl}(K),\mu_p)^{\omega^j}\)，维数为 \(a_{1-j}\)（同权的类群模 \(p\) 与其 \(p\) 挠维数相等）。故全局候选在当地的像维数正是 \(c_j\)。

当地 \(H^1(\mathbf Q_p,\mathbf F_p(\omega^{1-j}))\) 有维数一，因为零次上同调与对偶的零次上同调都为零，局部 Euler 特征公式给出该维数。于是局部 Kummer 像在 \(i\in I\) 时为整条线，其余为零。故单层 Selmer 维数恰为 \(a_{1-j_i}+[i\in I]c_{j_i}\)。对 \(j\leftrightarrow1-j\) 求和时在本扇区内置换，且奇偶交换，得 (7) 的右端和两个 \(c\) 的互补关系。在 \(\mathbf Q_p\) 上各 \(\phi_i\) 的核均无非零有理点，复合的指数等于各指数乘积。由 (6) 滤过也有 \(A(\mathbf Q_p)[p]=0\)，紧 \(p\)-进李群的 \([p]\) 指数恰为 \(p^{g(B)}\)，故 \(|I|=g(B)\)。在 \(\mathbf Q\) 上同理，指数乘积为 \(p^{\operatorname{rank}A(\mathbf Q)}\)，再用各层 Mordell–Weil 商到 Selmer 群的单射，完成证明。

**代入非正则指数。** 用已发表的有限类群结果，在 \(p=37\) 时 \(\mathrm{Cl}(K)[p]\) 唯一非零权是 \(1-32\equiv5\bmod36\)，在 \(p=67\) 时是 \(1-58\equiv9\bmod66\)。所用输入是实部为零、相对部分的 \(p\)-秩及其不规则指标，由 Herbrand–Ribet 对应确定权。前者落入 (7) 的扇区，后者在扇区外。故对于 \(37\)，式 (7) 简化为 \(1+\#\{i\in I:j_i\in\{2,5,8,14,20,26\}\}\)；对于 \(67\)，简化为 \(\#\{i\in I:j_i\text{ 为偶数}\}\)。前者需六个给定权处局部同源都满，后者只允许至多一个偶权处不满，才可直接由这项上界反证。此处没有将 \(|I|\) 当作各个 \(i\) 的计算结果。[Hart–Harvey–Ong，圆分类群计算](https://arxiv.org/abs/1605.02398)

### 7.1 实际确定每一层的局部同源像

在本文的三循环商上，\(I\) 有统一的闭式。写 \(g=(p-1)/2\)，将 \(j_i\) 按普通整数取在 \([2,p-2]\)。则
\[
                         i\in I\quad\Longleftrightarrow\quad j_i>g.   \tag{8}
\]
先核对约化型。对 \(w=-u-v\) 及 \(q_p(t)=(t^{p-1}-1)/p\)，有
\[
 u q_p(u)+v q_p(v)+w q_p(w)=(u^p+v^p+w^p)/p\equiv0\bmod p.
\]
因为 \((u,v,w)\bmod p\) 是同一非零数乘三枚三次单位根，其 Teichmüller 提升之和为零；每个 \(t^p\) 模 \(p^2\) 等于 \(t\bmod p\) 的 Teichmüller 提升。于是有理函数归一化 \(y^p=x^u(1-x)^v\) 的判别量 \(q_p(u^u v^v w^w)\) 为零（费马底坐标的符号可吸收入奇次幂）。这正是 McCallum–Tzermias 的 tame 情形。其命题 4.2 给出在 \(K_\lambda\) 上的 \(\lambda^2\)-Kummer 像，在其两个根坐标中都只出现 \(V[g+1,p]\)。这里 \(V[k,p]\) 是从滤次 \(k\) 至 \(p\) 的局部单位特征线之和。[McCallum–Tzermias，命题 4.2 与引理 6.1](https://archive.math.arizona.edu/wmc/Research/McCallumTzermiasFinal.pdf)

为将这个界用到 \(\phi_i\)，在 \(K_\lambda\) 上用 \(\eta^i\) 将 \(A_i\) 识别到 \(A\)，用 \(\eta^{i+1}\) 将 \(A_{i+1}\) 识别到 \(A\)，同源变为乘 \(\eta\)。再将其映入 \(J\) 的乘 \(\lambda^2\) 同源。交换图的源端取 \((\eta/\lambda^2)\pi^*\)，靶端取 \(\pi^*\)，因为 \(\lambda^2(\eta/\lambda^2)\pi^*=\pi^*\eta\)。源端系数是 \(\lambda\) 乘单位。第 6 节证得 \(A[\eta]\) 位于 \(J[\lambda^2]\) 且与 \(J[\lambda]\) 交为零（固定部分在 \(k=1\)）。所以交换图在核上将 \(A[\eta]\) 单射到 \(J[\lambda]\subset J[\lambda^2]\)。\(J[\lambda^2]\) 在 \(K\) 上为常群，故这也是分裂单射，诱导的当地一次上同调映射仍是单射。在命题 4.2 的一对根坐标中，该线至少有一个坐标为非零标量；这些坐标在 \(K_\lambda\) 上都是到 \(\mu_p\) 的特征。因而 \(A\) 的 \(\eta\)-像的根坐标也在 \(V[g+1,p]\)。本段的分裂性可直接用 Greenberg 的 \(\lambda^3\) 挠点定理。[Greenberg，定理 1](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf)

从 \(\mathbf Q_p\) 限制上去是单射（扩张次数 \(p-1\)），而有理单步上同调在根坐标中只有 \(j_i\) 这个权。若 \(j_i\le g\)，其在 \(V[g+1,p]\) 中的分量为零；区间末端权 \(p\equiv1\bmod p-1\) 也不会混入本扇区。因此这些层的局部同源满。恰有 \(g(B)\) 个 \(j_i>g\)，由 (7) 的指标乘积证明知它们必须全部不满。这给出 (8)，无须逐曲线猜测局部方向。

将 (8) 代入 (7)，对合 \(j\mapsto1-j\bmod(p-1)\) 把本扇区的高、低半区双射。高半区偶权的数目为 \(\lfloor(p-1)/12\rfloor\)，由 \(i=(p-1)/6,\ldots,(p-1)/3-1\) 中的偶数个数可见。故得不需要 Vandiver 条件的闭式
\[
 \operatorname{rank}A(\mathbf Q)\le
 \sum_i\dim\mathrm{Sel}^{\phi_i}(A_i/\mathbf Q)
 =\left\lfloor\frac{p-1}{12}\right\rfloor+
      2\sum_{\substack{(p-1)/2<j\le p-2\\ j\equiv2\bmod3}}a_j .       \tag{9}
\]

**算出的上界。** 对 \(37\)，局部高权中有全局像的只有 \(20,26\)，另有一个严格类，故 \(\operatorname{rank}A(\mathbf Q)\le3\)。对 \(67\)，有全局像的高权为 \(38,44,50,56,62\)，无严格类，故秩至多五。对 \(103\) 的唯一不规则指标 \(24\)，类群权 \(79\) 在扇区之外，得秩至多八。三例均满足有理秩严格小于亏格的 Chabauty 条件。对正则 \(p=13,19\)，扇区类群为零，高半区各自只有一个偶权（分别为 \(8,14\)），故两条曲线均有 \(\operatorname{rank}A(\mathbf Q)\le1\)。与 (1) 合用即独立排除这两个指数的两种费马情形。对 \(37\) 的差距已由三个具体同源 Selmer 类给出：一个权 \(32\) 的非分歧严格类和两个高权 \(20,26\) 的单位方向。要由此商达到秩一，仍须进一步限制至少两个方向在 Mordell–Weil 群的实现。

### 7.2 满足 Chabauty 秩条件的连续计算范围

对所有 \(13\le p<2^{31},\ p\equiv1\bmod3\)，都有 \(\operatorname{rank}A(\mathbf Q)<g(B)\)。这里用 Hart–Harvey–Ong 对全区间的有限计算：实类群的 \(p\) 部分为零、总 \(p\)-秩为不规则指标数且该数至多九。若 \(p>217\)，式 (9) 至多为 \(\lfloor(p-1)/12\rfloor+18<(p-1)/6\)。在剩余的 \(13\le p\le217\) 内共 21 个素指数满足同余条件，逐项复算 Bernoulli 分子后，高半区所需的类群权只有 \(p=157,\ j=95\) 一项，来自不规则指标 \(62\)。该指数的上界为 \(15<26\)，其余的上界均为 \(\lfloor(p-1)/12\rfloor\)。这是对圆分三循环商有理秩的区间结论。该区间的费马反证仍须从商曲线的有理点中排除非尖点提升，或取得更强的秩上界。[Hart–Harvey–Ong，摘要、第 1 节与第 7 节](https://arxiv.org/abs/1605.02398)
