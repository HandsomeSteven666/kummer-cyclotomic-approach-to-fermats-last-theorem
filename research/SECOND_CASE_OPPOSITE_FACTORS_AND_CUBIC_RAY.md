# 第二情形中两种相位的实际素因子与射线类的首个非零层

本页 (4) 的整条射线读值 \(P=F(\mathfrak D)+F(\mathfrak J)\) 在后续三次域构造中还能确定五个混合根式方向的全部野惯性指数。对应的对数为 \(p^{1-h}\log_p(-v/m)\)，由 (4) 严格收缩反演得到；另四个处处不分歧方向仍需独立的全局约束。[三次域手稿 (12)–(17)](FERMAT_CANONICAL_CUBIC_FROM_LINEAR_ROOTS.md#10-从原圆分理想的射线字符读取所有损失位数)

设 \(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(p\ge5\) 为素数，\(p\mid c\)。记 \(e=p-1,\ h=v_p(c),\ H=h-1\)。整数起点已有 \(h\ge3\)。取带符号的整数根
\[
 m^p=a+c,\qquad v^p=b+c,\qquad n^p=p(a+b),\qquad
 u=(m+v)/(v-m).
\]
本页的 \(u\) 是有理数。由 \(v_p(m+v)=H\) 及 \(p\nmid mv\) 得 \(v_p(u)=H\)。令 \(D\) 为 \(p(m+v)/n\) 的既约正分母。引入下列两个互素的正整数
\[
 B=DJ=\frac{m^p+v^p}{p(m+v)},\qquad S=\frac{a-b}{m-v}=\frac{m^p-v^p}{m-v}.
\]
前稿证明 \(D,J>1\)、\((D,J)=1\)。\(S>1\) 也直接成立。两根绝对值不等，否则 \(a=b\) 或 \(m+v=0\)，前者与 \(p\mid c,\ p\nmid a\) 矛盾，后者与 \(v_p(m+v)=H\) 矛盾。令 \(M=\max(|m|,|v|)\ge2\)，同号时 \(S\ge M^{p-1}\)，异号时 \(S\ge M^{p-1}/2\)。两个圆分余因子 \(B,S\) 均为奇数且与 \(p\) 互素。在其支撑上，互素性 \((m,v)=1\) 及圆分分解分别给出 \(-m/v,\ m/v\) 恰有阶 \(p\)，故支撑不交，且各素完全分裂于 \(K=\mathbb Q(\zeta_p)\)。[整数输入与原射线等式 (4m)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md) · [反相位因子与 \(a-b\)](FERMAT_CYCLIC_NORM_EXCHANGE.md)

## 1. 一个能逐颗计算的射线字符

写 \(\zeta=\zeta_p,\ \lambda=1-\zeta,\ \sigma_i(\zeta)=\zeta^i\)，令 \(\omega\) 为模 \(p\) 的 Teichmüller 特征，\(\chi=\omega^{-1}\)。以下 \(E=e^{-1}\sum_{i=1}^{p-1}\omega(i)\sigma_i\) 是加法空间上的投影。置
\[
 d=\frac{1+\zeta}{1-\zeta},\quad d_0=Ed,\quad \eta=E\zeta,\quad
 M_j=\sum_{i=1}^{p-1}i^j\chi(i),\qquad
 \alpha=\frac{\eta}{p d_0}=-\frac1{2M_1}.
\]
\(\sigma_i d\) 的首项是 \(2/(i\lambda)\)，故 \(v_\lambda(d_0)=-1\)。又 \((1-\zeta)^{-1}=-p^{-1}\sum_i i\zeta^i\)，而 \(E\zeta^i=\chi(i)\eta\)，给出 \(\alpha\) 的公式及 \(v_\lambda(\eta)=e-1\)，因为 \(M_1\equiv-1\bmod p\)。

在与 \(p\) 互素的分式理想上取加法字符 \(F\)，约定正号为
\[
                    F((x))=\frac{E\log_p x}{p d_0}.
 \tag{1}
\]
它的像为 \(\mathbb Z_p\)，且 \(F(\sigma_i\mathfrak q)=\chi(i)F(\mathfrak q)\)。理由如下。Herbrand 定理与 \(B_2=1/6\) 给出 \(p\) 类群的 \(\chi\) 分量为零。全局单位与其复共轭的商是单位根，故不贡献奇权对数。当地 \(1+\lambda O_K\) 除去 \(\mu_p\) 后的对数格是 \(\lambda^2 O_{K_\lambda}\)，因为 \(\mu_p\) 映满第一商，而更深处对数是同构。权 \(\chi\) 的非零向量的 \(\lambda\) 赋值同余 \(-1\bmod e\)，因为 \(\sigma_i\lambda/\lambda\equiv i\bmod\lambda\)。这一特征线的局部格因此正是 \(\mathbb Z_p p d_0\)。射线类正合列取 \(p\) 部及该权投影，遂给 (1) 唯一的同权延拓。\(F\bmod p^r\) 的导子恰为 \(\lambda^{re}\)，因为最后一个看得见的局部单位等级为 \(re-1\)。[射线群的权分解](SECOND_CASE_EXACT_WEIGHTED_RAY_DEPTH.md) · [Herbrand 原文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/) · [Milne，射线类群与互反律](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

对完全分裂的有理素 \(\ell\) 及其上指定的 \(\mathfrak q\)，选 \(\psi:\mathbb F_\ell^\times\to\mu_p\)，使 \(\psi(x)\equiv x^{(\ell-1)/p}\bmod\mathfrak q\)，在零处补零。则有逐素公式
\[
 j_{\mathfrak q}=\sum_{x\in\mathbb F_\ell}\psi(x)\psi(1-x),\quad
 C_0=\sum_{i=1}^{e/2}\omega(i),\qquad
 F(\mathfrak q)=\frac{E\log_p j_{\mathfrak q}}{p d_0 C_0}.
 \tag{2}
\]
事实上 \(j_{\mathfrak q}\bar j_{\mathfrak q}=\ell\)，由 Gauss 和正交性得出。在 \(\mathfrak q\) 上约化 \(\sigma_i j_{\mathfrak q}\) 得 \(\sum x^A(1-x)^A,\ A=i(\ell-1)/p\)。\(2i<p\) 时它为零，\(2i>p\) 时仅 \(x^{\ell-1}\) 项贡献且系数非零。因此 \((j_{\mathfrak q})=\prod_{i=1}^{e/2}\sigma_i^{-1}\mathfrak q\)，应用 (1) 即得 (2)，其中 \(C_0\equiv-1/8\bmod p\)。

## 2. 两个相位的加权和

对 \(B\) 的支撑选 \(\zeta=-m/v\) 的素，对 \(S\) 的支撑选 \(\zeta=m/v\) 的素。把 \(D,J,S\) 的重数全部放到指定素，记相应整理想为 \(\mathfrak D,\mathfrak J,\mathfrak S\)。相位的唯一性给
\[
 (W)=\mathfrak D\mathfrak J,\quad W=(m+\zeta v)/(1-\zeta),\qquad
 (V)=\mathfrak S,\quad V=m-\zeta v.
\]
置 \(P=F(\mathfrak D)+F(\mathfrak J),\ Z=F(\mathfrak S),\ k=2/\omega(2)-1\)。则
\[
 \boxed{\quad v_p(P)=H-1,\qquad
             6(Z-kP)\equiv u^3\pmod {p^{3H+1}}.\quad}             \tag{3}
\]
因 \(v_p(u)=H\)，后一加权差的赋值恰为 \(3H\)。亦可从素理想读值中消去 \(u\)，得到 \(6(Z-kP)+(pP)^3\equiv0\bmod p^{3H+1}\)。

为证，取 \(t=(m+v)/v\)，则 \(u=t/(2-t)\)。从 \(W\) 提出有理因子 \(-v(1-t/2)\)，从 \(V\) 提出 \(-v(1-t/2)(1+\zeta)\)，分别余下 \(1-ud\) 与 \(1-ud^{-1}\)。所提出的因子在 (1) 中读值为零，因 \(1+\zeta\) 是全局单位。共轭将 \(d\) 变为 \(-d\)，故
\[
 pP=-\sum_{j\ {\rm odd}\ge1}\frac{u^j}{j}A_j,\qquad
 pZ=-\sum_{j\ {\rm odd}\ge1}\frac{u^j}{j}B_j,\qquad
 A_j=E(d^j)/d_0,\quad B_j=E(d^{-j})/d_0.                        \tag{4}
\]
投影不降低 \(\lambda\) 赋值，两列系数的 \(p\) 赋值均至少为 \(-\lfloor(j-1)/e\rfloor\)。有 \(A_1=1,\ B_1=k\)，因为 \(2\sigma_2 d=d+d^{-1}\)。将此恒等式立方并投影，利用 \((\sigma_2d)^3=\sigma_2(d^3)\) 得
\[
                B_3-kA_3=\frac6{\omega(2)}(A_3-1).               \tag{5}
\]

关键系数为 \(A_3-1\equiv-p/6\bmod p^2\)。具体地，\(d^3-d=4\zeta(1+\zeta)/(1-\zeta)^3\)。先在形式变量 \(X\) 中投影 \(4\sum_{n\ge1} n^2\zeta^n X^n\)，再于 \(X=1\) 取有理函数值。令 \(X=\exp x\)，按模 \(p\) 的周期分组即得
\[
 \frac{E(d^3-d)}{4\eta}=\left.\frac{d^2}{dx^2}
 \frac{\sum_{i=1}^{p-1}\chi(i)\exp(ix)}{1-\exp(px)}
 \right|_{x=0}
   =-\frac{M_3}{3p}+\frac{M_2}{2}-\frac{pM_1}{6}.
\]
\(\sum_i\chi(i)=0\) 保证商在零点正则。由此
\[
 A_3-1=\frac{2}{3M_1}
       \left(M_3-\frac32 pM_2+\frac12 p^2M_1\right).
\]
有 \(M_2\equiv0\bmod p\)，而 \(M_3\equiv\sum i^2(1-pq_p(i))\bmod p^2\)，其中 \(q_p(i)=(i^{p-1}-1)/p\)。平方和公式给 \((\sum i^2)/p\equiv1/6\bmod p\)。又 \(\sum i^2q_p(i)\equiv-1/12\bmod p\)，见[费马商的乘法 Fourier 系数，式 (4a) 的证明](FIRST_CASE_FERMAT_QUOTIENT_POLYNOMIAL.md)。所以 \(M_3/p\equiv1/4\bmod p\)，系数得证。

(4) 给 \(pP\equiv-u\bmod p^{H+1}\)。计算 \(Z-kP\) 时一次项精确消去。对 \(j\ge5\) 的奇数，除 \(p\) 后余项赋值至少为 \(jH-1-\lfloor(j-1)/e\rfloor-v_p(j)\ge3H+1\)，这里用了 \(H\ge2,\ e\ge4,\ v_p(j)\le(j-1)/e\)。在三次项代入 (5) 和刚算出的系数，即得 (3)。

**射线等式的精确终点。** 模 \(\lambda^{He-1}\) 时，\([\mathfrak D/\bar{\mathfrak D}]=[\bar{\mathfrak J}/\mathfrak J]\)，因为 \(W/\bar W\equiv1\bmod\lambda^{He-1}\)。模 \(\lambda^{He}\) 时，两边之商的阶恰为 \(p\)。确实 \(F((W/\bar W))=2P\) 在 \(F\bmod p^H\) 中的阶为 \(p\)，而相邻射线群的核是 \((1+\lambda^{He-1}O)/(1+\lambda^{He}O)\) 的商，阶至多 \(p\)。这排除了通过更换全局单位使原射线等式再提升一级的可能。

**整数重数。** 至少一颗 \(\ell\mid DJ\) 满足 \(v_p(v_\ell(DJ))+v_p(F(\mathfrak q_\ell))\le h-2\)，故 \(DJ\) 不能是整数 \(p^{h-1}\) 次幂。记 \(s_2=v_p(2^{p-1}-1)=v_p(k)\)。若 \(s_2\ne2H+1\)，则
\[
                 v_p Z=\min(H-1+s_2,3H).
\]
这是 (3) 中 \(kP\) 与三次修正赋值不同的情形。特别当 \(s_2=1\) 时，\(S\) 不能是整数 \(p^h\) 次幂。相等情形仍有 (3) 的精确差值。

### 单独计算 \(J\) 的 Jacobi 和乘积

设 \(g=e/2,\ \Theta=\sum_{i=1}^g\sigma_i^{-1}\)，并以 \(\widehat j_Q=\prod_{\ell\mid Q}(-j_{\mathfrak q_\ell})^{v_\ell(Q)}\) 归一化。每个 \(-j_{\mathfrak q}\equiv1\bmod\lambda^2\)，证明见第 4 节。下式把 \(J\) 的全部素因子及其原重数压入一个可由较小分母和原整数根计算的代数整数：
\[
  \boxed{\quad
   \widehat j_J=\left(\frac{-v}{p}\right)\frac{W^\Theta}{\widehat j_D},
   \qquad
   \widehat j_S=\left(\frac{-v}{p}\right)
                    \left(\frac{V}{1+\zeta}\right)^\Theta .
  \quad}                                                         \tag{5a}
\]
括号为 Legendre 符号，群环幂表示各共轭的乘积。确实，对 \(y=W\) 或 \(V/(1+\zeta)\)，(2) 给 \((\widehat j_{|Ny|})=(y^\Theta)\)。每对共轭恰选其一，故每个复嵌入下 \(|y^\Theta|=\sqrt{|Ny|}=|\widehat j_{|Ny|}|\)。两者之比是全局单位且所有绝对值为一，必为单位根。两个 \(y\) 均同余 \(-v\bmod\lambda^2\)，而左边同余一。模 \(p\) 的 Euler 判据确定符号为 \((\frac{-v}{p})\)，再在模 \(\lambda^2\) 消去可能的 \(\mu_p\) 因子，得到 (5a)。具体地，\((-v)^g\) 是与该符号模 \(p\) 同余的有理整数，而 \(p\in\lambda^2O_K\)。

设 \(t=(m+v)/v\)，则还有一条不含对数的首项公式
\[
 \frac{\lambda}{t}
 \left(\frac{\widehat j_D\widehat j_J}{(\frac{-v}{p})(-v)^g}-1\right)
                        \equiv \frac18 \pmod\lambda .
 \tag{5b}
\]
因为 \(\sigma_i^{-1}W/(-v)=1-t/(1-\zeta^{i^{-1}})\)，展开乘积后一次项乘 \(\lambda/t\) 的剩余为 \(-\sum_{i=1}^g i=1/8\bmod p\)，混合项的赋值更高。(5a) 和 (2) 可在不知道 \(J\) 的素因子分解时计算 \(F(\mathfrak J)\) 到任意给定精度；只须分解 \(D\)。这也给出一条全局核验条件：从另一途径得到的 \(J\) 的 Jacobi 和必须逐项相乘为这个指定代数整数。

## 3. 加入原费马方程的两个侧理想

再取 \((a+\zeta c)=\mathfrak A^p,\ (b+\zeta c)=\mathfrak B^p\)，这两个理想由原圆分因子互素分解得到。设 \(X=(F(\mathfrak A)-F(\mathfrak B))/(2\alpha)\)。当 \(p\ge7\) 时，
\[
 \boxed{\quad X-pP+\frac{p\omega(2)}6(Z-kP)
   \equiv\frac{p^2(1-\omega(3)^{-1})}{3}u^3
                    \pmod{p^{3H+3}}.\quad}                        \tag{6}
\]
左边的赋值恰为 \(3H+2=3h-1\)。它给原侧因子与两组相位素在同一循环射线塔中的联合约束。

写 \(\delta=(a+b)/(b-a),\ w=(a+b+2c)/(b-a),\ Y=w\zeta+\delta(1-\zeta)\)。由 \(v_p(a+b)=ph-1,\ p\nmid b-a\)，有 \(v_p(\delta)=ph-1\)。直接通分，
\[
 \frac{a+\zeta c}{a+c}=\frac{1-Y}{1-w},\qquad
 \frac{b+\zeta c}{b+c}=\frac{1+Y}{1+w},\qquad
 X=-\frac{E\,\operatorname{artanh}Y}{p\eta}.
\]
把 \(Y\) 换为 \(w\zeta\) 引入的最后误差在 \(p^{ph-2}\mathbb Z_p\) 内，因为 \(\operatorname{artanh}\) 在 \(p O_{K_\lambda}\) 上保持模 \(p^j\) 的同余，而 \(EO_{K_\lambda}=\mathbb Z_p\eta\)。整数根给
\[
 w=\frac{(1+u)^p-(1-u)^p}{(1+u)^p+(1-u)^p}
   =p u+(p-p^3)u^3/3+O(u^5).
\]
此有理函数的分母常数为二，故其在 \(u\) 上的展开系数均 \(p\) 整。并且 \(v_p(w)=H+1\)。用 \(E\zeta^3=\omega(3)^{-1}\eta\) 展开反双曲正切，得
\[
 X\equiv-u-\frac{1-p^2+p^2/\omega(3)}3u^3\pmod{p^{3H+3}} .
\]
上式丢弃 \(O(u^5)/p\) 有 \(5H-1\ge3H+3\)，反双曲正切的 \(j\ge5\) 项在除以 \(p\) 后的赋值至少为 \(j(H+1)-v_p(j)-1\)。对 (4) 计算 \(pP,pZ\) 到同一精度，\(j=5\) 项在 \(p\ge7\) 时系数整，\(j\ge7\) 时用第 2 节的估计即可。代入 (5)，(6) 成立。把右边除以 \(p^2u^3\)，剩余为 \(2/9\bmod p\)，故确实非零。

## 4. 单独的 \(J\) 与有限层的区别

在整个射线塔上，\(F(\mathfrak D),F(\mathfrak J),F(\mathfrak S)\) 在 \(\overline{\mathbb Q}\) 上线性无关（固定嵌入到 \(\overline{\mathbb Q}_p\)）。令 \(b\) 为 \(K\) 的类数，把三个理想各自的 \(b\) 次幂写成主理想 \((x_D),(x_J),(x_S)\)。三个支撑非空且互不相交，每颗有理素只选一个一次素。因此三组 \(\sigma_i x_D,\sigma_i x_J,\sigma_i x_S\) 的主理想两两支撑不交。它们在 \(p\) 处都是单位，任何有理线性对数关系清分母后会给出一个积，其当地对数为零，故积为单位根。逐素取赋值便知每个系数均为零。Brumer 的 \(p\) 进对数线性无关定理将该无关性提升到代数系数（可先对所有元取同一正整数幂，进入对数的收敛邻域）。每个 \(bF(\mathfrak a)\) 是相应一组对数按非零代数系数加权的和，因而三者无关。特别，单独 \(\mathfrak J\) 的读值会在某个有限层出现。[Brumer 原文](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

**一个可计算的有限层。** 令 \(b(e)\) 为 \(e\) 的不同素因子个数，\(L=2^{b(e)-1}\)。在模 \(\lambda^t\) 射线类群的 \(p\) 部，单独 \(\mathfrak J\) 在某个阶恰为 \(e\) 的特征上已有非零值，只要
\[
                        p^t>2^e J^{Le/2}.                          \tag{7}
\]
还可由一个整数范数确定一个具体的非零权。取 \(G=\mathrm{Gal}(K/\mathbb Q)\) 的生成元 \(\tau\)，在整群环中作乘积
\[
 T_*=\prod_{q\mid e,\ q\ {\rm prime}}(1-\tau^{e/q})
      =\sum_i c_i\sigma_i,\qquad
 j_*=\prod_{\ell\mid J} j_{\mathfrak q_\ell}^{v_\ell(J)},\qquad
 x=\prod_{c_i>0}\sigma_i(j_*)^{c_i}.
\]
\(T_*\) 在一个特征上非零恰当其阶为 \(e\)，非零时其值是 \(p\) 单位。因集合中包含 \(q=2\)，有 \(c_{-i}=-c_i\)。各个 \(\tau^{e/q}\) 的阶两两互素，展开中的各子集给不同群元，所以恰有 \(L\) 个正系数，都是一。于是 \(j_*^{T_*}=x/\bar x\)，且所有复嵌入下 \(|x|=J^{L/2}\)。

该商不等于一。事实上 \((j_*)=\mathfrak J^\Theta\)，其中 \(\Theta=\sum_{i=1}^{e/2}\sigma_i^{-1}\)。形式理想的 \(\omega^{-1}\) 分量在 \(\mathfrak J\) 上非零，因为有某颗完全分裂素的唯一一个取向带非零重数。此分量上 \(\Theta\) 的值为单位 \(C_0\)，\(T_*\) 的值也是单位。故 \(N=|N_{K/\mathbb Q}(x-\bar x)|\) 是正整数，且 \(N\le 2^e J^{Le/2}\)。每个 \(j_{\mathfrak q}\equiv-1\bmod\lambda^2\)：其 \(\ell-2\) 个非零求和项的指数和为零模 \(p\)，因为 \(\prod_{y\ne0,1}y(1-y)=1\) 于 \(\mathbb F_\ell\)，而 \(\ell-2\equiv-1\bmod p\)。因此 \(x/\bar x\in1+\lambda^2 O_{K_\lambda}\)，其对数的精确 \(\lambda\) 赋值为
\[
               d_*=v_\lambda(x-\bar x)=v_p(N).
\]
第二个等号使用 \(p\) 在 \(K\) 全分歧且剩余次数为一。对数首项在 \(\lambda^{d_*}/\lambda^{d_*+1}\) 上具有权 \(\omega^{d_*}\)。因对数是 \(T_*\log j_*\)，该权的阶恰为 \(e\)。在模 \(\lambda^{d_*+1}\) 的射线类群，这个主理想的该权分量非零：局部代表有非零首项，全局单位在任一奇权的对数投影为零，而 \(d_*\ge2\) 的主单位与 \(\mu_p\) 相交平凡。更明确地，若该奇权（含权一）有全局单位约化与其局部代表相同，先取反共轭商，全局一侧成为单位根；此根模 \(\lambda^2\) 为一，只能为一，矛盾。因主理想为 \(\mathfrak J^{\Theta T_*}\)，\(\mathfrak J\) 在该权亦非零。由 \(p^{d_*}\le N\) 即得 (7)。若只要求反共轭部非零，可取 \(T_*=1-\sigma_{-1}\)、\(x=j_*\)，同一证明将 (7) 中的 \(L\) 换为一。

**为什么主理想公式还不能关闭下降。** 式 (5a) 在普通类群中给 \(\Theta[\mathfrak J]=0\)。同一 \(\Theta\) 实际上消去整个 \({\rm Cl}(K)\)。确实，每个理想类都可以取一个绝对剩余次数一的代表素 \(\mathfrak q\nmid p\)：在 Hilbert 类域中为给定的类指定 Frobenius，用切博塔廖夫定理，再去掉绝对剩余次数大于一的密度零集合。\(K/\mathbb Q\) 为 Galois 扩张，故其下方有理素完全分裂。于是对该代表素使用 (2) 的理想分解即得结论。特别地，若普通 \(p\) 类群的某个权 \(t\) 非零，\(\Theta(t)=\sum_{i=1}^g\omega(i)^{-t}\) 一定在 \(p\mathbb Z_p\) 中，否则该权上消去元可逆。原不分歧障碍正可能留在这些权上。即使精确知道 (5a) 在普通类群上的像，也不能由这个消去关系推出指定类为零。

式 (3) 确定的是两支之和首次出现的层。(7) 则针对单独的 \(J\)，所检测的权由 \(v_p(N)\bmod e\) 给出。尚缺的是对指定权 \(\omega^{-1}\) 的单支读值给出只依赖 \(h\) 的控制。前稿对 \(J\) 的三组辅助字符有逐素限制及加权零值，且其正规根域与底域的有限 Galois \(p\) 扩张交域平凡。要由这些结果强制下降，仍须把同一整数解的实际重数与原不分歧比值类相联系。[辅助费马点与 Artin 关系，第 5–7 节](SECOND_CASE_AUXILIARY_FERMAT_POINT_AND_ARTIN_RELATIONS.md)

独立复算在整数圆分环中直接取对数。\(p=5,7,11,13,17,19\)，\(h=3,4,5\)，共核查 54 对相位读值，其中 \(p\ge7\) 的 45 个局部费马点同时核查 (6)。另以 \(p=5,(m,v)=(24,1)\) 直接分解两种整数范数 \(63701=11\cdot5791,\ 346201\)（后者为素数），逐素形成 Jacobi 和，在模 \(5^7\) 与主理想算法比较。此例及 \(p=7,(m,v)=(5,2)\) 又在特征零的整数圆分环核对 (5a) 的四个乘积及 (5b) 的首项，覆盖 Legendre 符号的两个取值。这两组输入用于核验一般圆分恒等式。对 \(p=5,7,13,19,31,37,43\) 另选两颗分裂素及不同重数，用整数结式复核 (7) 的范数界、非零性和 \(\gcd(d_*,e)=1\)。[复算程序](verify_second_case_opposite_ray.py)
