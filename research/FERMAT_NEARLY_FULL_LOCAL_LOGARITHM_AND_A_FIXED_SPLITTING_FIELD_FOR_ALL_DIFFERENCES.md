# 原根在野处的截断对数次数与三个实际差商上的半数独立条件

设 \(p\ge7\) 是素数，\(\lambda\in\mathbf F_p^\times,\ \lambda\ne\pm1\)。在 \(\mathbf F_p[T]/(T^{p-1})\) 中取
\[
     g(T)=\log\frac{\lambda\exp T-1}{\lambda-1}.
\]
指数和对数均按次数截断，分母不含 \(p\)。以次数至多 \(p-2\) 的代表定义 \(\deg g\)。本稿得到一致界
\[
                       \deg g\ge p-\lfloor\sqrt{2p}\rfloor .                    \tag{1}
\]
对每个 \(p\ge101\) 的第一情形候选点，每颗原差商素在同一份有限域读数上须通过多于 \(p/2\) 项独立的线性条件。结论适用于全部坐标高度。此前的一阶微分方程给次数约 \(p/2\) 的下界；下面改用同一全局整单位在野处的对数及其高阶导数。[原野局部次数估计与单位构造，§4](FERMAT_EQUAL_COORDINATES_AND_RADICALS_OF_TWO.md)

## 1. 两个极点的有理函数给出足够多的独立多项式【本稿推导】

记 \(Q=g',\ d=\deg Q,\ U=\exp T\)，并取整数 \(n\ge1,\ 2n<p,\ M=p-n-1>0\)。有
\[
 Q(T)=R(U)\pmod {T^{p-2}},\qquad R(X)=\frac{\lambda X}{\lambda X-1}.
\]
令 \(\mathcal D=X\,d/dX\)。对 \(0\le j<n\)，普通多项式 \(Q^{(j)}(T)\) 和 \(Q^{(j)}(-T)\) 分别在模 \(T^M\) 下等于 \((\mathcal D^j R)(U)\) 和 \((\mathcal D^j R)(U^{-1})\)。这是因为取 \(j\) 次导数至多损失 \(j\) 位，并且 \(U(-T)=U(T)^{-1}\) 在所用截断精度成立。

在变量 \(X\) 上取上述 \(2n\) 个有理函数，并加入常数一。前 \(n\) 个只在 \(\lambda^{-1}\) 有极点，阶依次是 \(1,\ldots,n\)；后 \(n\) 个只在 \(\lambda\) 有这些阶的极点。两点不同且非零，每次施加 \(\mathcal D\) 都将原极阶提高一，因 \(j! \ne0\bmod p\)。全部函数在零与无穷处正规。故它们线性独立；同乘
\[
              D(X)=(\lambda X-1)^n(\lambda-X)^n
\]
后，恰给次数至多 \(2n\) 的多项式空间的一组基。特别是，对每个 \(0\le i\le 2n\)，可在 \(\mathbf F_p\) 上取一个由 \(1,Q^{(j)}(\pm T)\) 线性组合而成的普通多项式 \(V_i(T)\)，满足
\[
                   D(U)V_i(T)=\exp(iT)\pmod{T^M},
                        \qquad \deg V_i\le d.                         \tag{2}
\]
这里 \(D(1)\ne0\)。只用常数系数作组合，不必给 \(V_i\) 附加 \(T\) 次幂以清分母。

把 \(M\) 个位置尽量平均分给 \(i=0,\ldots,2n\)，即选非负整数 \(b_i\) 满足 \(\sum b_i=M,\ \max b_i=\lceil M/(2n+1)\rceil\)。在模 \(T^M\) 下，\(T^j\exp(iT)\ (0\le j<b_i)\) 这 \(M\) 项线性独立。其在零点的全部导数矩阵，第 \(s\) 行第 \((i,j)\) 列为 \((s)_j i^{s-j}\)，\(s<j\) 时取零；它是次数小于 \(M\) 的普通多项式在不同点 \(i\) 的 Hermite 取值矩阵的转置。由于 \(M<p\)，各阶乘均可逆，而总重数 \(M\) 已超过允许的多项式次数。由 (2)，\(T^jV_i(T)\) 这 \(M\) 个普通多项式也线性独立，且其最大次数至多 \(d+\max b_i-1\)。因此有精确的参数界
\[
             \deg g=d+1\ \ge\ M-\left\lceil M/(2n+1)\right\rceil+1.
                                                                        \tag{3}
\]
取 \(n=\lfloor\sqrt{p/2}\rfloor\)，写 \(p=2n^2+r,\ 1\le r\le4n+1\)。由于 \(M=(2n+1)(n-1)+r\)，当 \(r\le2n+1\) 时 \(n+\lceil M/(2n+1)\rceil=2n\)，其余时等于 \(2n+1\)。两者均不超过 \(\lfloor\sqrt{2p}\rfloor\)。代入 (3) 得 (1)。若 \(\lambda=-1\)，只保留 \(Q^{(j)}(T)\) 一处极点，完全相同的证明用 \(n+1\) 替代 \(2n+1\)，亦给 \(\deg g\ge p-2\sqrt p-O(1)\)。

## 2. 第一情形的逐素积分根与线性数量的独立条件

取本原有符号点 \(a^p+b^p+c^p=0,\ p\nmid abc\)。置 \(K=\mathbf Q(\zeta_p),\ F=K(\sqrt[p]2)\)。采用确定的全局代数整数
\[
                 \beta_i=1-\sqrt[p]2\,\zeta_p^i,\qquad i\in\mathbf F_p .
\]
它们是单位，因为 \(\prod_i\beta_i=-1\)。记 \(d_p\) 为它们在 \(F^\times/F^{\times p}\) 中张成的维数。第一情形的 Wieferich 条件使 \(2\) 在 \(\mathbf Q_p\) 有 \(p\) 次根，其模 \(p\) 的剩余为 2。在所有 \(\sqrt[p]2\mapsto\alpha_0\zeta_p^b\) 的野嵌入处，在模 \((\zeta_p-1)^{p-1}\) 的环中取 \(T=\log\zeta_p\) 作为形式参数。投掉常数后各单位的截断对数为 \(g((i+b)T)\)，此处 \(\lambda=2\)。若一组乘积是 \(p\) 次幂，比较最高次 \(k=\deg g\) 即迫使 \(\sum m_i(i+b)^k=0\) 对所有 \(b\) 成立，故 \(\sum m_i i^j=0\) 对 \(0\le j\le k\) 均成立。因此 \(d_p\ge k+1\)。这沿用原单位的局部构造；(1) 将此前线性于 \(p\) 的可能余维压至 \(\sqrt{2p}+O(1)\)。[局部参数、添加非分歧或第二圆分层后的核，§4](FERMAT_EQUAL_COORDINATES_AND_RADICALS_OF_TWO.md)

令 \(n=\lfloor\sqrt{p/2}\rfloor,\ M=p-n-1,\ b_0=M-\lceil M/(2n+1)\rceil\)，取
\[
 \mathcal J=\{\,3\le j\le b_0:j\text{ 为奇数},\
                   p\nmid\operatorname{num}(B_{p-j})\,\},
 \quad r=|\mathcal J|.
\]
对完全分裂于 \(F\) 的素 \(q\)，给 \(\sqrt[p]2,\zeta_p\) 指定剩余 \(A,z\)，令 \(z^{P(m)}=(1-Az^m)^{(q-1)/p}\)。全部 Frobenius 的这些 \(P\) 恰为次数小于 \(d_p\) 的多项式，因 \(p\) 个单位的循环移位生成一个 Jordan 块。在原坐标差 \(a-b\) 的每个这样的奇素上，\(Az^m=-c/a\) 给 \(P(m)=P^{[j]}(m)=0\ (j\in\mathcal J)\)。在原差商 \(\Phi_p(b,a)\) 的每个非野素上，另有不同的 \(Az^n=-c/b\)，且两处的全部所列导数都为零。这里的正则性给原圆分线性因子的奇权全局幂类为零；有限域幂和把这一等式逐素化成 \(j=p-(p-j)\) 阶 Hasse 导数消失。[原幂类与导数的等式、两个标记，§1](FERMAT_REGULAR_HASSE_DERIVATIVES_AT_THE_ACTUAL_COORDINATE_DIFFERENCES.md)

由 \(b_0+1\le k\)，读数空间含次数至 \(b_0+1\) 的所有多项式。故一个中心的 \(r+1\) 项独立，两个中心的 \(2r\) 项独立：平移一中心至零，对于每个奇 \(j\) 取 \(X^j,X^{j+1}\) 两列，其对角块行列式为 \((j+1)(n-m)\ne0\)。三个坐标差及三个原差商逐一满足以上结论。对标记取并，通过单点、双点检验的两类试素在分裂素中的相对自然密度分别至多 \(p^{-r},\ p(p-1)p^{-2r}\)。这两界同样适用于完全分裂于 \(F(\mu_{p^2})\) 的试素。[标记的 Chebotarev 计数，§2](FERMAT_REGULAR_HASSE_DERIVATIVES_AT_THE_ACTUAL_COORDINATE_DIFFERENCES.md)

若 \(i(p)\) 为不规则指标总数，则
\[
 r\ge\lfloor(b_0+1)/2\rfloor-1-i(p)>
 \frac p4-\sqrt{p/2}+\frac{(p-1)\log24}{4\log p}-4-\frac{\log 2}{\log p}.
\]
最后一步使用相对类数的均方上界及 \(p^{i(p)}\mid h_p^-\)。对 \(p\ge101\)，由 \(\log p<\sqrt p/2\) 和 \(\log 24>3\)，右端严格大于 \(p/4\)。因此通过坐标差单中心检验的试素相对密度小于 \(p^{-p/4}\)，通过原差商双中心检验的试素相对密度小于 \(p(p-1)p^{-p/2}\)。三个原差商的非野部分两两互素，每个都在所取双中心试素集合中保留了全部素因子和全部重数。[相对类数估计，§1](LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md) · [三个实际整数的大小与互素性，§2](FERMAT_REGULAR_HASSE_DERIVATIVES_AT_THE_ACTUAL_COORDINATE_DIFFERENCES.md)

## 3. 一座不随坐标和标记改变的正规分裂域

设 \(k_*\) 是 \(2,\ldots,p-3\) 的首个不规则偶指标；若无不规则指标，以下可取 \(k_*=p-1\)。对原差商的任一非野素，其读数 \(P\) 的次数满足
\[
                               \deg P\le p-k_*+1 .                      \tag{4}
\]
确实，若次数 \(d'\) 超过右端，取 \(j\) 为不超过 \(d'\) 的最大奇数。旧单位精确乘积与循环二重对数关系给 \(\deg P\le p-3\)，故 \(j\le p-4\)。而 \(p-j<k_*\)，所以在两个不同标记处 \(P^{[j]}\) 均为零。若 \(d'=j\)，该导数是非零常数；若 \(d'=j+1\)，它是首系数非零的一次式。两种均矛盾。[单位的两条整关系及读数空间，§5](FERMAT_EQUAL_COORDINATES_AND_RADICALS_OF_TWO.md)

置 \(B=p-k_*+1\)。在 \(F\) 上，对每个 \(s\in\mathbf F_p\) 添加下列全局单位的 \(p\) 次根：
\[
              \prod_{i=0}^{B+1}\beta_{s+i}^{\,(-1)^{B+1-i}\binom{B+1}{i}} .
\]
下标模 \(p\)。所得域仅由 \(p\) 决定，并在 \(\mathbf Q\) 上正规。事实上 Kummer 对偶中被这些根式杀掉的 Frobenius 恰是 \((B+1)\) 阶有限差分恒零的 \(P\)，即次数至多 \(B\) 的子空间。这个子空间在仿射换标记下稳定，故其对应扩张正规。相对 \(F\) 次数恰为 \(p^{\max(0,d_p-B-1)}\)。式 (4) 表明三个原差商的每颗非野素均在这一固定域完全分裂。由 (1) 可知该域在 \(F\) 上的次数至少是 \(p^{\max(0,k_*-\lfloor\sqrt{2p}\rfloor-1)}\)，当 \(k_*>\lfloor\sqrt{2p}\rfloor+1\) 时非平凡；对于未达到次数门槛的指数仍有 §2 的两个标记条件。密度与完全分裂本身没有给出首颗允许素的下界，亦未迫使某个差商出现不允许的素。

## 4. 两个互补三次权与复算

若 \(p\equiv1\bmod3,\ p\ge37\)，令 \(f=(p-1)/3\)。两个三次反射指标 \(k=f,2f\) 给不同导数阶 \(j=p-f,p-2f\)，均不超过 \(\deg g\)。确实，(1) 与 \(p/3\ge\sqrt{2p}+7/3\) 给出较大的 \(p-f=(2p+1)/3\) 也在范围内。在一个指定标记处，这两个 Hasse 导数因此是两条独立线性泛函。实三次子域的类数素于 \(p\)，此前的单射与三条原边的至多一条例外点论证表明，每个权在至少两条原坐标差上消失。合并两个权，至少一条实际差在每颗所取的分裂素上同时通过两项检验，且标记预先由原坐标固定。这里没有预设两个 Bernoulli 指标是否正则。[实三次子域与至多一个例外，§3](FERMAT_REGULAR_HASSE_DERIVATIVES_AT_THE_ACTUAL_COORDINATE_DIFFERENCES.md)

若 \(p\equiv1\bmod24,\ p\ge73\)，可同时使用实二、三、四次子域的五个不同偶指标 \(k=(p-1)/4,(p-1)/3,(p-1)/2,2(p-1)/3,3(p-1)/4\)。最大的导数阶是 \((3p+1)/4\)，由 (1) 与 \(p/4\ge\sqrt{2p}+9/4\) 得 \((3p+1)/4\le\deg g\)。每个权至少在两条差上消失，共至少十次；三条差中至少一条在每颗所取分裂素上同时通过至少四个不同权的独立检验。选取哪四个权只依赖于原点的五份野向量。实四次子域类数的一手出处见[上述反射论证的第 3 节](FERMAT_REGULAR_HASSE_DERIVATIVES_AT_THE_ACTUAL_COORDINATE_DIFFERENCES.md)。

有限域复算对全部 \(7\le p<250,\ \lambda\ne0,\pm1\) 的 5670 组参数直接计算 \(Q=\lambda\exp T/(\lambda\exp T-1)\)，逐一核对 (3)。另在 \(p=13,19,37,59,79\) 的每个指数上取 \(\lambda=2,3,-2\)，检查各 \(Q^{(j)}(\pm T)\) 的有理式截断、同分母分子矩阵的秩和独立求得的 Hermite 矩阵秩。后两秩依次为 \((5,10),(7,15),(9,32),(11,53),(13,72)\)。在 \(p=1093,3511,\ \lambda=2\) 时，(3) 的下界为 \(1047,3428\)，实际次数为 \(1090,3508\)。这两颗 2-Wieferich 素数用于核验局部次数。[有限域复算](verify_nearly_full_local_logarithm.py)
