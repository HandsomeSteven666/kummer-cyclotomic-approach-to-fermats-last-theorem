# 第一情形在偶数剩余次数素上的全部有理尖点平移

设 \(p\ge 11\) 为奇素数，\(C:y^2=1-4w^p\)，\(J=\operatorname{Jac}(C)\)，\(g=(p-1)/2\)。记 \(O\) 为无穷远点，\(Q_+=(0,1),Q_-=(0,-1)\)，\(L=[Q_+-O]=-[Q_--O]\) 的阶为 \(p\)。取奇素数 \(\ell\ne p\)，使 \(d=\operatorname{ord}_p(\ell)\) 为偶数，并设
\[
                \ell^{d/2}+1=mp,\qquad 1\le m<p.
\]
则 \(m\) 偶，\(mp\) 消去 \(J(\mathbf F_\ell)\)。这里的等式取精确整数值，所以 \(p^2\nmid\ell^{d/2}+1\)。设 \(\|x\|_p\) 为剩余类在 \([-g,g]\) 内代表的绝对值。

## 1. 全部坐标与指定坐标差都避开辅助素

设 \(a^p+b^p+c^p=0\) 为本原第一情形整数点。则
\[
 q_p(\ell)=\frac{\ell^{p-1}-1}{p}\equiv 2m/d\ne0\pmod p.
\]
这是将 \(\ell^d=(mp-1)^2\) 取 \((p-1)/d\) 次幂得到的。Furtwängler 的坐标素结论遂给 \(\ell\nmid abc\)。其差素结论还给
\[
                    i=j\bmod\ell\ \Longrightarrow\ i=j\bmod p
                    \qquad(i,j\in\{a,b,c\}).
\]
因此若原坐标模 \(p\) 两两不同，则也模 \(\ell\) 两两不同。两次使用分别见[坐标及差素的特征证明](FIRST_CASE_FOURTH_TEICH_LIFT.md#1-特征-1-的全局根式消去)与[Gras–Quême，第 2 节](https://pmb.centre-mersenne.org/item/10.5802/pmb.a-146.pdf#page=17)。\(mp\) 消去整个剩余 Jacobian 由 \(\mathrm{Frob}_\ell^d=[-\ell^{d/2}]\) 得到。[复乘与符号的证明](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md#4-偶数剩余次数的短除子筛)

## 2. 非尖点在任意尖点平移下的不可除范围

**定理（本稿推导）。** 取 \(P=(w_0,y_0)\in C(\mathbf F_\ell)\)，其中 \(w_0 y_0\ne0\)，置 \(D=[P-O]\)。若
\[
                      D-kL\in pJ(\mathbf F_\ell),\qquad r=\|mk\|_p ,
\]
则 \(m+r\ge p\)。当 \(m>g\) 且 \(\binom{m}{m-g}\not\equiv0\bmod\ell\) 时，还必须有
\[
                             p-m\le r\le m-g.                  \tag{1}
\]
特别当 \(\ell>m,\ 2m\le3g\) 时，对任何 \(k\in\mathbf F_p\) 均不可除。在 \(\ell=mp-1\) 的情形，\(\ell>m\) 自动成立。未假定 \(\ell>m\) 时，仍可逐颗使用二项式条件。对于 \(k=\pm1\)，[基于 Frobenius 反射的单点定理](FERMAT_INDIVIDUAL_QUOTIENT_DIVISION_AND_FORCED_NEGATIVE_RESIDUE_PRIMES.md)还适用于全部 \(m<p\)。

**证明。** 可除当且仅当 \(m(D-kL)=0\)，因为 \(mp\) 消去群且 \(p\nmid m\)。选 \(\epsilon=\pm1\)，使 \(r[Q_\epsilon-O]=-mkL\)。于是存在函数，零除子恰为 \(mP+rQ_\epsilon\)，极除子恰为 \((m+r)O\)。在 \(O\)，\(w,y\) 的极阶为 \(2,p\)。若 \(m+r<p\)，函数必为 \(w\) 的多项式，有限零除子受超椭圆对合保持。\(P\) 的对合像与 \(P,Q_\epsilon\) 均不同，矛盾。

若 \(m+r\ge p\)，由 \(r\le g\) 得 \(m\ge g+1\)。写函数为 \(U(w)+yB(w)\)。在 \(Q_\epsilon\) 以 \(w\) 为参数，\(y\equiv\epsilon\bmod w^p\)。故函数可写为
\[
 w^r A(w)+(y-\epsilon)B(w),\quad
 \deg A\le\lfloor(m-r)/2\rfloor,\qquad
 \deg B\le\lfloor(m+r-p)/2\rfloor .
\]
取关于 \(y\mapsto-y\) 的范数，除去 \(w^r\)，得到某个非零标量 \(c_0\) 满足
\[
     c_0(w-w_0)^m=w^r A^2-2\epsilon AB+4w^{p-r}B^2 .          \tag{2}
\]
中项次数不超过 \(m-g-1\)，其余两项均被 \(w^r\) 整除，因为 \(p-r>r\)。若 \(r>m-g\)，右侧 \(w^{m-g}\) 系数为零；左侧为 \(c_0\binom{m}{m-g}(-w_0)^g\)，得矛盾。故有 (1)。若 \(2m\le3g\)，则 \(p-m>m-g\)，所需区间为空。

若 \(w_0\ne0,\ y_0=0\)，则 \(2D=0\)。此时 \(D-kL\in pJ(\mathbf F_\ell)\) 恰当 \(k=0\)，因为 \(m\) 为偶数而 \(mL\ne0\)。故在上述对全部 \(k\) 的排除范围，\(C(\mathbf F_\ell)\) 在 \(J(\mathbf F_\ell)/pJ(\mathbf F_\ell)\) 与尖点线相交的原像恰为 \(O,Q_+,Q_-\) 及有限的 Weierstrass 点。后者只有一个，因为 \(p\) 次幂在 \(\mathbf F_\ell^\times\) 为双射。

## 3. 第一情形与尖点线模幂的独立性

对每个循环排列 \((i,j,l)\) 令
\[
 P_i=(w_i,y_i)=\big(jl/i^2,(j^p-l^p)/i^p\big),\qquad D_i=[P_i-O].
\]
若原坐标模 \(p\) 两两不同，则第 1 节保证所有 \(w_iy_i\ne0\bmod\ell\)。所以在 \(2m\le3g,\ \ell>m\) 时，三个有理类 \(D_i\) 中的**每一个**都不属于 \(\langle L\rangle+pJ(\mathbf Q)\)。任意整体 \(p\) 可除性在好约化处都会给剩余域可除性。若模 \(p\) 恰有两个坐标相等，则至多一个 \(D_i\) 可落在这条尖点线，而这样的一项只能取 \(k=0\)。给定 \(m>3g/2\) 时，非 Weierstrass 项的可能标签仍须满足 (1)。这些结论可与全局除法判据针对同一个 \(D_i\) 直接比较。

还可由较小的 \(m\) 得到三个特定有理类模 \(p\) 的线性无关性。设原坐标模 \(p\) 两两不同，且三个 \(w_i\) 模 \(\ell\) 两两不同。后者在 \(\ell\equiv2\bmod3\) 时总成立，因为 \(w_i/w_j=(j/i)^3\)。取 \(N=\lfloor g/(3m)\rfloor\)。商群
\[
             J(\mathbf Q)/(pJ(\mathbf Q)+\langle L\rangle)
\]
中，\(\sum_i u_iD_i\) 在 \(0\le u_i\le N\) 的 \((N+1)^3\) 组整数上取互不相同的值。因此当 \((N+1)^3>p^2\) 时，\(D_a,D_b,D_c,L\) 在 \(J(\mathbf Q)/pJ(\mathbf Q)\) 线性无关。这检验的是由原点给出的子群在模 \(p\) 后的像；特征零上的三个点线性无关，并不能单独给出该结论。[原有的特征零秩三](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md#2-一个非零有理点对每个商的秩要求)

为证此式，相同像会给非零差向量 \(c_i\in[-N,N]\)。在模 \(\ell\) 乘以 \(m\) 后，用对合像替换负系数的 \(P_i\)，并用一个尖点承担至多 \(g\) 的剩余重数，得到一条主除子。其正部和负部同阶，负部只在 \(O\)，极阶至多 \(3mN+g\le2g<p\)。故相应函数必为 \(w\) 的多项式。但各 \(w_i\) 互异、各 \(y_i\ne0\)，任何非零系数的那个点在零除子中的对合伙伴均缺失。矛盾。最后 \(L\) 的像非零，因为在好约化处 \(mL\ne0\)。由基数大于 \(p^2\) 即得商中的三个像线性无关，连同 \(L\) 得四项结论。

## 4. 在整 \(p\) 之前的全局障碍

令 \(e=p-1,\ K=\mathbf Q(\zeta_p),\ \lambda=1-\alpha\)，其中 \(\alpha(w,y)=(\zeta_p w,y)\)。在第 3 节排除全部尖点平移的普通分支上，实际上对每个 \(i\) 和每个 \(k\in\mathbf F_p\) 都有
\[
                 D_i-kL\notin \lambda^{e-d}J(K).                \tag{3}
\]
取 \(M_j=J[\lambda^j]\)，其第一个分量 \(M_1=\langle L\rangle\) 有理。在 \(\ell\) 上方的 \(K\) 素点约化时剩余域是 \(\mathbf F_{\ell^d}\)。由 \(\mathrm{Frob}_\ell^d=[-\ell^{d/2}]\) 及 \(v_p(\ell^{d/2}+1)=1\)，其 Jacobian 的 \(p\) 主部分正是 \(M_e=J[p]\)。在这个群上，\(\lambda^{e-d}\) 的像是 \(M_d\)。\(\mathrm{Frob}_\ell\) 在 \(M_j/M_{j-1}\) 上的作用是 \(\ell^{1-j}\)，因为 \(\lambda^{j-1}\) 将它同构到有理的 \(M_1\)，而共轭将 \(\lambda\) 变成 \(\ell\lambda\bmod\lambda^2\)。在 \(1\le j\le d\) 只有 \(j=1\) 给不动分次，故 \(M_d(\mathbf F_\ell)=M_1\)。如果 (3) 失败，有理类 \(D_i-kL\) 的剩余 \(p\) 主分量属于 \(M_1\)，意味着 \(D_i\) 在 \(J(\mathbf F_\ell)/p\) 中落入尖点线，矛盾。第 3 节的格点计数若还给出三项线性无关，则任意 \(c_i,k\in\mathbf Z\) 且至少一个 \(p\nmid c_i\) 均满足 \(\sum_i c_iD_i-kL\notin\lambda^{e-d}J(K)\)。

现有全局第四层关系给 \(D_i-k_iL\in\lambda^4J(K)\)。因此在 (3) 的范围，对每条边的实际标签，必有一道全局提升在第四层到 \(\lambda^{e-d}\) 的途中失败。第二情形的逐项局部深度来自靠近三个尖点；第一情形各 \(w_i\) 在 \(p\) 处是单位，不能沿用这一输入。此处排除了明确的高层可除分支，尚未独立证明必须到达 (3) 的层数。[有理第四层关系与整幂判据的假设](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md#31-指定谱的保持性)

[独立复算](verify_first_case_cusp_translates_at_negative_primes.py)用 \(w-w_0\) 的幂级数对候选函数施加在 \(P\) 消失 \(m\) 阶的全部线性条件，再求矩阵秩。对 \((p,\ell,m)=(13,103,8)\) 共作 700 项检验，其中 200 项的排除使用了 (2) 的系数间隙。另核对 \((11,43,4),(11,109,10),(37,11,36)\)。末组有 \(d=6\) 且相关二项式被 \(\ell\) 整除，程序保留此范围限制。四组均无额外主除子，区间以外的有限计算只检验相应有限域。

## 5. 野素处的整幂独立性与联合迹的半阶上界

下面不再要求存在第 1 节的 \(\ell\)。第一情形必有 \(q_p(2)=0\)，故 \(4\) 在 \(\mathbf Q_p\) 中有 \(p\) 次根 \(h\)。这是单位群分解 \(\mu_{p-1}(1+p\mathbf Z_p)\) 的直接推论。置 \(x=hw\)，则 \(C:y^2=1-x^p\)。令 \(\pi=\zeta_p-1,\ \delta^2=\pi,\ E=\mathbf Q_p(\delta)\)，其一致化元为 \(\delta\)，剩余域为 \(\mathbf F_p\)。在 \(E\) 上作变换
\[
       x=1+\pi X,\qquad y=\delta^p Y,\qquad
       Y^2=\frac{1-(1+\pi X)^p}{\pi^p}.                           \tag{4}
\]
此为整系数多项式，首项为 \(-X^p\)。由 \(p/\pi^{p-1}\equiv-1\bmod\pi\)，其约化为 \(X-X^p\)。导数为一，奇次首项是单位，无穷远也光滑，故标准的光滑紧化给良约化。特殊纤维 Jacobian 没有非零几何 \(p\) 挠点：其 Hasse–Witt 矩阵的 \((i,j)\) 项是 \((X-X^p)^g\) 的 \(X^{pi-j}\) 系数，\(1\le i,j\le g\)。非零系数的次数均为 \(g\bmod p-1\)，而 \(|i-j|\le g-1\)，故全矩阵为零，其稳定秩亦为零。[Harvey–Sutherland，Hasse–Witt 系数公式](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5B804435BD9D57CBCFB1D0C4949D7B36/S1461157014000187a.pdf/computing-hassewitt-matrices-of-hyperelliptic-curves-in-average-polynomial-time.pdf#page=1)

设 \(P\in C(\mathbf Q_p)\) 具有整数坐标，\(y(P)\in\mathbf Z_p^\times\)。以横线表示模 \(p\)。由 \(1-\bar x=\bar y^2\ne0\)，\(x-1\) 为单位。故 \(P\) 在 (4) 的特殊纤维上落于无穷远；\(Q_+\) 亦然。取无穷远参数 \(z=Y/X^{g+1}\)，有
\[
 z(P)=\delta\frac{y(P)}{(x(P)-1)^{g+1}},\qquad
 \overline{z(P)/z(Q_+)}=\bar y(P)^{-1}.                          \tag{5}
\]
最后一步用 \(2(g+1)=p+1\) 与 \(\bar y\in\mathbf F_p^\times\)。

记 \(J_j\) 为 \(J(E)\) 在该良模型的第 \(j\) 个形式邻域。若 \(Z\in J_1\cap pJ(E)\)，则它的 \(p\) 次原像在 \(J_1\)，因为特殊纤维没有几何 \(p\) 挠点。对 \(1\le j\le g\) 取整微分
\[
                     \eta_j=X^{g-j}\,dX/Y .
\]
它来自良 Jacobian 的不变微分，在无穷远的展开为 \((c_j z^{2j-2}+\text{更高次})dz\)，\(c_j\) 为单位。这可由 \(X\sim-z^{-2}\)、\(Y=zX^{g+1}\) 求得。在形式 Jacobian 的原点对相应不变微分取总次数小于 \(p\) 的形式原函数，常数取零。其系数均整：齐次 \(k-1\) 次闭微分项的原函数用 Euler 向量场收缩后除以 \(k\)，而 \(1\le k<p\)。不变性保证该多项式在群加法下的差从总次数 \(p\) 开始，因为特征零形式原函数的加法恒等式在低次逐项成立。故代入 \(J_1\) 得加法映射到 \(\delta\mathcal O_E/\delta^p\)，它在 \(pJ_1\) 上为零。回拉至曲线的原函数在次数 \(2j-1\) 的首项恰为 \(c_j z^{2j-1}/(2j-1)\)。此处只计算次数小于 \(p\) 的整系数，未使用高度分歧域上的无穷对数来推断首项。

因此对于这类 \(P_i\) 的整数线性组合，\(\sum_i n_i[P_i-O]-kL\in pJ(E)\) 蕴含
\[
                  \sum_i \bar n_i\,\bar y_i^{-(2j-1)}=\bar k,
                              \qquad 1\le j\le g .                    \tag{6}
\]
这来自分别取第 \(2j-1\) 个 \(\delta\) 系数并用 (5) 约去 \(Q_+\) 的非零公因子。只取单点与 \(j=1,2\) 已得 \(\bar y^2=1\)。因第一情形三个 \(w_i\) 都是 \(p\) 进单位，实际 \(P_i\) 若 \(\bar y_i\ne0\) 即不能满足任何这样的整幂可除性。模 \(p\) 两个坐标相等时仍有两条这样的边。

**定理（本稿推导）。** 在原坐标模 \(p\) 两两不同的第一情形，\(D_a,D_b,D_c,L\) 在 \(J(E)/pJ(E)\) 中线性无关，因而在 \(J(\mathbf Q)/pJ(\mathbf Q)\) 中也线性无关。事实上三个 \(\bar y_i\) 均非零，\(\bar y_i^2=1-4\bar w_i\ne1\)。若两个 \(\bar w_i\) 相等，则坐标比是非平凡三次根，已由 Granville–Monagan 对真实第一情形坐标比的小阶引理排除；历史文献的低指数由其独立有限界覆盖。因此 \(1,\bar y_a^{-2},\bar y_b^{-2},\bar y_c^{-2}\) 四个节点互异。取 (6) 的 \(j=1,2,3,4\)，Vandermonde 行列式非零，迫使 \(n_a,n_b,n_c,k\) 全被 \(p\) 整除。[坐标比的小阶引理及适用范围](FIRST_CASE_CYCLIC_CUBIC_UNITS.md#1-六次单位根例外的范围)

对联合迹 \(T=D_a+D_b+D_c\) 还得到
\[
                       T\notin \lambda^g J(E).                       \tag{7}
\]
在良模型上 \(\alpha\) 送 \(X\) 至 \(1+\zeta_pX\)，固定 \(Y\)。在特殊纤维，\(1-\alpha^*\) 对 \(f(X)dX/Y,\ \deg f\le g-1\) 的作用是 \((f(X)-f(X+1))dX/Y\)，所以其第 \(g\) 幂为零。对偶的切空间亦如此，从而 \(\lambda^g J_1\subseteq J_2\)。若 \(T\) 有 \(\lambda^g\) 原像，其约化落在 \(\ker\lambda^g\subseteq J[p]\)，仍须属于 \(J_1\)。另一方面，(5) 与 \(\eta_1\) 的一次项表明，\(T\) 在 \(J_1/J_2\) 的一个坐标是非零单位乘以下式：
\[
 \sum_{(i,j,l)}\frac{i}{j-l}
       =\frac{9abc}{(a-b)(a+2b)(2a+b)}\ne0\pmod p .
\]
这里按 \((a,b,c),(b,c,a),(c,a,b)\) 求和，代入 \(a+b+c=0\bmod p\) 即得。因此 \(T\notin J_2\)，证得 (7)。结合既有的 \(T\in\lambda^4J(K)\)，一条实际原三元组指定的下降必在到达 \(\lambda^{(p-1)/2}\) 前失败；该上界完全不取辅助负素数。它尚未与一条达到同一层数的下界相交。

**半阶处四个类仍线性无关（本稿推导）。** 在上述普通分支中，\(D_a,D_b,D_c,L\) 在 \(J(E)/\lambda^gJ(E)\) 中也线性无关。该商被 \(p\) 杀死，故这里的系数域为 \(\mathbf F_p\)。

为证，保留 (6) 的第 \(j\) 个整微分。在多项式微分 \(f(X)dX/Y\) 上，\(\lambda^*\) 作用为 \(f(X)\mapsto f(X)-\zeta_p f(1+\zeta_p X)\)。按次数的幂基将这个算子写成对角部分与严格降次部分的和。第 \(i\) 个对角系数 \(1-\zeta_p^{i+1}\) 是 \(\delta^2\) 的倍数。作用于次数不超过 \(g-j\) 的多项式时，展开 \(g\) 次复合的任何非零项最多含 \(g-j\) 次严格降次，因而至少含 \(j\) 个对角因子。这证明 \((\lambda^g)^*\eta_j\) 作为良模型上的整微分可被 \(\delta^{2j}\) 整除。

若 \(\sum_i n_iD_i-kL=\lambda^gR\)，与 (7) 同理 \(R\in J_1\)。把 \(\eta_j\) 的次数小于 \(p\) 的原函数拉回至 \(\lambda^g R\)，等于在 \(R\) 上求 \((\lambda^g)^*\eta_j\) 的同阶原函数，模 \(\delta^p\) 成立，因常数取零且截断在形式映射下相容。后者在 \(\delta^{2j+1}\mathcal O_E\) 内，因为整原函数无常数项。故左侧的 \(\delta^{2j-1}\) 首项必须为零，又得到 (6) 的全部奇次矩。前四个矩的 Vandermonde 论证迫使 \(n_a,n_b,n_c,k\) 模 \(p\) 全零。这给普通第一情形的一条同域反证条件：原方程若能独立给出上述四类中系数不全为 \(p\) 倍的一项组合属于 \(\lambda^gJ(K)\)，其在 \(E\) 的像便与此定理冲突。

## 6. 两个坐标模 \(p\) 相等时的精确有理除法深度

对该分支的三点整格，续稿给出全部 \(p^n\) 的判据，并在两颗实际侧素处证明 \(D_c\notin p^{h-1}J(\mathbf Q)\)。[局部格与整体反向界](FERMAT_FIRST_CASE_DIAGONAL_LOCAL_LATTICE_AND_SIDE_PRIMES.md)

**命题（本稿推导）。** 设第一情形满足 \(a\equiv b\bmod p\)，\(h=v_p(a-b)\ge1\)。则第三个商点 \(D_c=[P_c-O]\) 满足
\[
 D_c\in p^hJ(\mathbf Q_p),\qquad D_c\notin p^{h+1}J(E).                 \tag{8}
\]
另两种相等情形由坐标轮换得到。假定的本原非零整数点不可能有 \(a=b\)，因为那将使 \((c/a)^p=-2\)，其 2 进赋值为一。

为避免与 \(h\) 混淆，在 (4) 中改记 \(\kappa^p=4,\ x=\kappa w\)。令 \(W=(x,y)=(1,0)\)；它是 \(\mathbf Q_p\) 上的 Weierstrass 点，\([W-O]\) 的阶为二，因而在每个 \(p^nJ(\mathbf Q_p)\) 内。对 \(P_c\) 有 \(y_c=(a^p-b^p)/c^p\)，提升指数给 \(v_p(y_c)=h+1\)。由 \(x_c^p=1-y_c^2\) 得 \(x_c\equiv1\bmod p\)，再用提升指数得 \(v_p(x_c-1)=2h+1\)。故在 (4) 的良模型上 \(P_c\) 和 \(W\) 均化约到 \((X,Y)=(0,0)\)。记 \(e=p-1\)，以 \(v_\delta(\delta)=1\) 规范赋值。该图中 \(Y\) 是在 \(W\) 的整参数，且
\[
         v_\delta(Y(P_c))=2e(h+1)-p=2eh+p-2=:t .
\]
Abel–Jacobi 嵌入在这里保持一阶参数：整微分 \(dX/Y\) 在 \(W\) 为单位倍的 \(dY\)，因为 (4) 右侧关于 \(X\) 的导数在此是单位。于是 \(D_c-[W-O]\in J_t\setminus J_{t+1}\)。

在 \(J_j,\ j>v_\delta(p)/(p-1)=2\) 上，形式对数和指数给出与相应切格的同构。故在对数中除 \(p^h\) 后所得深度为 \(p-2>2\)，得到 \(D_c\in p^hJ(E)\)。以素于 \(p\) 的 \([E:\mathbf Q_p]=2e\) 作迹下降，给所需有理原像。反过来，\(J_1\cap p^{h+1}J(E)=p^{h+1}J_1\)，因为特殊纤维 Jacobian 无几何 \(p\) 挠点。在 \(\mathcal O_E/\delta^p\) 上特征为 \(p\)，阿贝尔概形的乘 \(p\) 通过相对 Frobenius 分解；化为单位元的点在相对 Frobenius 下各形式参数均化为零。这给 \(pJ_1\subseteq J_p\)。从 \(J_p\) 起可用形式对数，故 \(p^{h+1}J_1\subseteq J_{p+2eh}=J_{t+2}\)。与 \(D_c-[W-O]\) 的精确深度相矛盾，证得 (8)。

若在某个指数已独立验证 \(J(\mathbf Q)\cap p^hJ(\mathbf Q_p)=p^hJ(\mathbf Q)\)，(8) 就给同一整点的 \(D_c\in p^hJ(\mathbf Q)\)。取奇素 \(\ell=mp^v-1\)，\(1\le m<p,\ 1\le v\le h\)，则必有 \(\ell\mid c(a-b)\)。事实上 \(m\bar D_c=0\)。若 \(P_c\) 化约到 \(O\)，则 \(\ell\mid c\)。否则主函数的极点只在 \(O\) 且极阶至多 \(m<p\)，必为 \(w\) 的多项式，零除子若只含 \(P_c\) 就要求它是 Weierstrass 点。这给 \(a^p=b^p\bmod\ell\)，因 \(\ell=-1\bmod p\) 遂有 \(\ell\mid a-b\)。当 \(v=1\) 时，第 1 节的 Furtwängler 判据已排除 \(\ell\mid c\)，故整批这样的素都须整除同一坐标差 \(a-b\)。这项整体应用保留了饱和假设；式 (8) 的局部结论只用第一情形。
