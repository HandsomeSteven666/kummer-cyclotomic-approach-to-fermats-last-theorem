# 原二元型在坐标与原余因子以外的部分

设 \(p\ge5\) 为素数，\((a,b,c)\) 是本原非零整数费马点，\(p\mid c\)。取 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\)，以 \(x=-p(m+v)/(2n)=X/Y\) 表既约中央比。取 \(Y>0\)。以 \(d=p(p-1)-2\) 记原二元型的次数，定义
\[
 \begin{split}
 L&=p^{p-1},\quad O=(1+T)^p-(1-T)^p,\quad E=(1+T)^p+(1-T)^p,\\
 g(T,S)&=(L+SO)^p+(L-SO)^p-(L+SE)^p,\qquad G(T)=g(T,1),\\
 F(M,V)&=(M+V)^dG\!\left((M-V)/(M+V)\right),\qquad \mathcal R=F(m,v).
 \end{split}
\]
前稿证明了 \(g((m-v)/(m+v),x^p)=0,\ \mathcal R\ne0,\ W\mid\mathcal R\)，以及 \(\Phi_p(X,Y)=p B^2W,\ B\mid n,\ \gcd(\mathcal R,B)=1\)。下面的结果适用于 \(B^2D_{\rm cen}\) 在模 \(p^2\) 的全部取值。[原型值及两段牛顿多边形，§§1–2](SECOND_CASE_THE_TWO_TAME_FACTORS_AT_THE_TRUE_COFACTOR.md)

## 1. 三个坐标和整个型值的共有素【本稿推导】

令
\[
 U_a=(M^p-V^p)^p-M^{p^2},\quad U_b=(V^p-M^p)^p-V^{p^2},
 \quad U_c=M^{p^2}+V^{p^2}.
\]
以下均用齐次二元结果式。常数
\[
             K_p=\prod_{i=a,b,c}|\operatorname{Res}(F,U_i)|
\]
非零，且 \(\gcd(\mathcal R,abc)\mid K_p\)。

在 \(\overline{\mathbf Q}_p\) 取 \(v_p(p)=1\)。令 \(T=(M-V)/(M+V)\)。\(F\) 在 \(M+V=0\) 处非零，因为 \(G\) 的最高系数非零。在 \(M+V\ne0\) 且 \(U_c=0\) 时，写 \(-V/M=\varepsilon\in\mu_{p^2}\)。除已处理的 \(\varepsilon=1\) 外，\(T=(1+\varepsilon)/(1-\varepsilon)\) 的赋值只可能是 \(-1/(p-1)\) 或 \(-1/(p(p-1))\)。若 \(U_a=0\)，则 \(M\ne0,\ (V/M)^p=1-\eta,\ \eta\in\mu_p\)。故 \(V/M\) 为零或有正赋值，从而 \(T\) 是单位。交换 \(M,V\) 即得 \(U_b\) 的结论。而 \(G\) 的全部根的赋值是 \(-s_1,-s_2\)，其中
\[
 s_1=p/(p-1)^2,\qquad s_2=1/(p-3),
\]
两数均严格大于 \(1/(p-1)\)。所以三件结果式均非零。

另一方面，由费马方程及两条线性根关系直接取模，有 \(a\mid U_a(m,v),\ b\mid U_b(m,v),\ c\mid U_c(m,v)\)。例如模 \(a\)，\(m^p=c,\ v^p=b+c,\ (-b)^p=c^p\)。三个坐标两两互素，\(m,v\) 也互素。任一素 \(q\) 处至少一个根坐标为单位；在该坐标图内，两多项式的结果式 Bézout 等式给 \(\min(v_q(F),v_q(U_i))\le v_q(\operatorname{Res}(F,U_i))\)。若取另一坐标图，结果式只可能变号，其标准齐次版本包括最高系数为零的情形。逐素即得结论。[根坐标的互素性，§1](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md)

## 2. 固定斜率后全部其余中央比【本稿推导】

对所选的每个 \(G(\theta)=0\)，多项式 \(g(\theta,S)\) 有 \(p\) 个互异的非零根。一个根为 \(1\)。对每个其余根 \(S\) 及其全部 \(u^p=S\)，若 \(v_p(\theta)=-s\)，则
\[
 v_p(u)=s+\frac{p-2}{p-1}=
 \begin{cases}
 1+1/(p-1)^2,&s=s_1,\\
 1+2/((p-1)(p-3)),&s=s_2 .
 \end{cases}                                                     \tag{1}
\]

事实上 \(v_p(O(\theta))=-ps,\ v_p(E(\theta))=b=1-(p-1)s\)。记 \(g(\theta,S)=\sum c_i S^i\)，则 \(c_0=L^p,\ v_p(c_{p-1})=v_p(c_p)=p b\)。对于 \(0<i<p\)，
\[
 v_p(c_i)=1+(p-i)(p-1)+
 \begin{cases}-ips,&2\mid i,\\i b,&2\nmid i.\end{cases}
\]
偶次系数中的 \(2O^i-E^i\) 以第一项为首。连结 \((0,p(p-1))\) 和 \((p-1,p b)\) 的线段斜率为 \(-\lambda\)，其中 \(\lambda=p-1+ps-1/(p-1)>0\)。中间偶次点比该直线高 \(1-i/(p-1)>0\)，奇次点再高 \(i(1+s)\)。最后从 \(p-1\) 到 \(p\) 的水平边给出唯一单位根 \(S=1\)。在非水平边上，取赋值 \(\lambda\) 的代数数缩放 \(S\)，并除掉公共尺度后，剩余多项式只有常数和 \(p-1\) 次项。这是剩余特征 \(p\) 中有 \(p-1\) 个非零单根的二项式。因此该边的根互异，赋值都是 \(\lambda\)；\(\lambda/p\) 即 (1)。每个 \(S\) 又有 \(p\) 个互异的特征零 \(p\) 次根。

这还确定了原三根曲线到斜率线 \([M:V]\) 的局部交数。映射在平面模型上无基点，因为 \(M=V=0\) 代入费马模型迫使 \(N=0\)。\(F=0\) 时 \(M+V\ne0\)，§1 又保证凡位于三根曲线上的原像均有 \(abc\ne0\)。特别 \(N\ne0\)，因为 \(N=0\) 意味着 \(a+b=0\)，从而 \(c=0\)。取 \(M+V=2\)，则 \(u=-p/N\)。在每个 \(T=\theta\) 上，\(g(T,u^p)=0\) 对 \(u\) 的导数非零。故 \(T-\theta\) 为每个原像上的局部参数，而 \(G\) 本身也可分。这便证明 \(F\) 在正规三根曲线上的全部零点都是简单零点，包括 \(u^p\ne1\) 的原像。

## 3. 剩余素幂在原整数点上的大小【本稿推导】

记 \(H_0=\max(|m|,|v|)\)，\(H=\max(|a|,|b|,|c|)\)。有 \(H_0\asymp_p H^{1/p}\)，并且 \(|n|,|X|,Y\ll_p H_0\)。确实若 \(|c|>H_0^p\)，则 \(a,b\) 与 \(c\) 异号，且 \(|c|^p\ge2(|c|-H_0^p)^p\)，于是 \(|c|\le H_0^p/(1-2^{-1/p})\)。另两坐标和 \(n^p\) 由根关系控制，反向直接来自 \(|a+c|,|b+c|\le2H\)。既约分子、分母也不超过原整数分子、分母的绝对值。

固定任意有限素集 \(S_0\) 与 \(\epsilon>0\)。原型值的全部外部素幂中有如下两层下界，\(q\notin S_0\) 始终指有理素：
\[
 \begin{aligned}
 \prod_{\substack{q\notin S_0\\q\nmid abcW}}q^{v_q(\mathcal R)}
 &\gg_{p,S_0,\epsilon}
 \frac{H_0^{\,d-2/p^2-\epsilon}}{W}
 \gg_{p,S_0,\epsilon}H_0^{\,d-(p-1)-2/p^2-\epsilon},\\
 \prod_{\substack{q\notin S_0\\q\nmid abc(X^p-Y^p)}}q^{v_q(\mathcal R)}
 &\gg_{p,S_0,\epsilon}
 \frac{H_0^{\,d-2/p^2-\epsilon}}{W|X-Y|}
 \gg_{p,S_0,\epsilon}H_0^{\,d-p-2/p^2-\epsilon}.                    \tag{2}
 \end{aligned}
\]
这里 \(X-Y\ne0\)，原点满足 \(v_p(x-1)=2(v_p(c)-1)<\infty\)。两行均计入每颗素的原重数。

为证，记 \([z]_\Sigma=\prod_{q\in\Sigma}q^{v_q(z)}\)。首先在任意固定有限素集 \(\Sigma\) 有
\[
                   |\mathcal R|/[\mathcal R]_\Sigma
                   \gg_{p,\Sigma,\epsilon} H_0^{\,d-2/p^2-\epsilon}.       \tag{3}
\]
说明所得很小的损失指数。原三根平面曲线几何不可约，次数为 \(p^2\)。以 \(M_*=\max(|m|,|v|,|n|)\asymp_p H_0\) 计高。设 \(l\ge p^2\)，次数 \(l\) 的限制单项式基有 \(k=\binom{l+2}{2}-\binom{l-p^2+2}{2}=p^2l+O_p(1)\) 个。在每个 \(\Sigma\cup\{\infty\}\) 处，局部归一化截面取 \(F\) 除以该处一个最大坐标的 \(d\) 次幂。靠近零点时其绝对值与代数局部参数的绝对值可比，因 §2 已验证全部交数为一；离开这些邻域则与 \(1\) 可比。局部紧性可将常数统一。在每个零点对单项式截面逐阶消元得到消失阶至少 \(0,1,\ldots,k-1\) 的代数系数线性形式基，非零点邻域外用坐标形式。于是存在有限种局部线性形式组，其在实际点的所有形式绝对值之积至多
\[
   O_{p,\Sigma,l}(1)\,M_*^{lk}
   \left(\frac{|\mathcal R|}{M_*^d[\mathcal R]_\Sigma}\right)^{k(k-1)/2}.
\]
此处在无穷处也取对应零点的消失阶；因三个根坐标本原，在有限处最大坐标为单位。在 \(\Sigma\) 进子空间定理中，先除掉单项式向量的公因子只会减少上式左侧的乘积。除有限多个真子空间外，其下界为该原始向量高度的 \(-\delta\) 次幂，因而至少 \(M_*^{-l\delta}\)，其中 \(\delta>0\) 任给。每个例外子空间在曲线上只有有限个点，因为所取单项式在曲线上线性无关。故损失的指数可取 \(2l/(k-1)+2l\delta/(k(k-1))\)，令 \(l\) 足够大得到 (3)。有限例外可吸收到常数中，因 \(\mathcal R\ne0\)。这里的常数没有有效数值。若只使用二元型的多处有理逼近，损失指数为 \(2+\epsilon\)。[三根曲线的不可约性与消失阶论证，§§2–4](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md) · [Schlickewei 原论文](https://www.numdam.org/item/CM_1992__82_3_245_0/) · [Bugeaud–Evertse–Győry，命题 3.1](https://arxiv.org/pdf/1708.08290)

在 \(\Sigma\) 中加入 \(S_0\)，以及 \(2pK_p\)、\(G\) 的最高系数和 \(\Delta_p=\left|\operatorname{Res}_T(G,\partial_Sg(T,1))\right|\) 的全部素因子。由 §1，\(\Sigma\) 外的 \(\mathcal R\) 素都与 \(abc\) 互素，故也与 \(n\) 互素。在其中每颗素 \(q\)，\(m+v\) 必为单位，否则 \(F\) 模 \(q\) 只余最高系数乘 \((m-v)^d\)，而 \(q\ne2,\ (m,v)=1\)。从而 \(t=(m-v)/(m+v)\) 整，\(x\) 为单位。若 \(q\mid X^p-Y^p\)，展开 \(g(t,x^p)\) 于 \(S=1\)，因 \(\partial_Sg(t,1)\) 是单位得到 \(v_q(\mathcal R)=v_q(X^p-Y^p)\)。对 \(q\mid W\) 此式恰为 \(v_q(W)\)；其余此类素整除 \(X-Y\)，因为 \(X^p-Y^p=(X-Y)p B^2W\) 且 \(B\mid n\)。从 (3) 删去这两组素即得 (2)。末端幂次用 \(W\le\max(|X|,Y)^{p-1}\) 及上面的高度比较。

## 4. 有正密度的素通过原斜率检验而通不过第二层检验【本稿推导】

置
\[
 h(T,S)=\frac{g(T,S)-G(T)}{S-1}.
\]
\(G,h\) 关于 \(T\) 都是偶多项式，令 \(G_0(T^2)=G(T),\ h_0(T^2,S)=h(T,S)\)，取非零整系数多项式
\[
                  J(U)=\operatorname{Res}_{Z}(G_0(Z),h_0(Z,U^p)).
\]
由 §2 及结果式的根乘积公式，它的根集恰为 (1) 的全部 \(u\)，包括所有 \(\theta\) 所给的值，允许在不同 \(\theta\) 之间重复。次数为 \(p(p-1)d/2\)，因为每个 \(\theta\) 处 \(E(\theta)\ne0\)。记 \(J^{\rm hom}\) 为相应齐次化。在 §3 扩大后的 \(\Sigma\) 外，(2) 第二行的每颗素 \(q\) 的整份 \(q^{v_q(\mathcal R)}\) 都整除 \(J^{\rm hom}(X,Y)\)。事实上在此 \(x^p-1\) 为单位，故将 \(g(t,x^p)=0\) 与 \(G(t)\equiv0\bmod q^{v_q(\mathcal R)}\) 合用，可得 \(h(t,x^p)\equiv0\) 至同样精度。评估结果式 Bézout 等式并清去 \(q\) 进单位分母即得。由 (1) 两种赋值都非整数，所以 \(J\) 没有 \(\mathbf Q_p\) 根，\(J^{\rm hom}(X,Y)\) 非零。

有正自然密度的素 \(q\)，使得 \(G\bmod q\) 至少有 \(p-3\) 个不同的根，而 \(J\bmod q\) 一个根也没有。这些素可同时满足 \(\operatorname{ord}_p(q)=(p-1)/2\)。它们因此不能整除 (2) 的第二个乘积。为证，取 \(G,J,\Phi_p\) 的共同分裂域并选其在 \(p\) 的一个完成化。记惯性群为 \(I\)，野惯性为 \(P\)，选择 \(\tau\in I\) 映至循环群 \(I/P\) 的一个生成元。旧多边形中长度 \(p-3\) 的因子给驯全分歧根域，故 \(\tau\) 在这组根上是一个 \(p-3\) 循环。于是 \(\tau^{p-3}\) 固定这 \(p-3\) 个根。

若 \(\tau^{p-3}\) 固定某个 \(J\) 根 \(u\)，记 \(I_u\) 为其惯性稳定子。根域的分歧指数是 \([I:I_u]\)，该指数的素于 \(p\) 部分等于 \([I:PI_u]\)。由于 \(I/P\) 的生成元的 \(p-3\) 次幂属于 \(PI_u/P\)，此部分整除 \(p-3\)。然而 (1) 的两个既约分母均素于 \(p\)，分别为 \((p-1)^2\) 和 \((p-1)(p-3)/2\)，都严格大于 \(p-3\)，又必须整除根域的分歧指数。矛盾。最后 \(\tau\) 在 \(\mu_p\) 上的作用阶为 \(p-1\)，所以 \(\tau^{p-3}\) 的作用阶为 \((p-1)/2\)。将此元素视为全局分裂域的一个元素，切博塔廖夫给出所求正密度；去掉有限个首系数、分歧及不同根碰撞的例外素即可。[切博塔廖夫密度定理](https://www.jmilne.org/math/CourseNotes/CFTc.pdf)

用模素多项式运算得到下表。对每个 \(u\in\mathbf F_q\)，均验证 \(\gcd(G(T),h(T,u^p))=1\)；这个检验包括 \(T\) 只在扩域中有公共根的情形。

| \(p\) | \(q\) | \(G\bmod q\) 的全部根 | \(J\bmod q\) 的根数 |
|---:|---:|---|---:|
| 5 | 59 | 12，47 | 0 |
| 7 | 2389 | 336，420，1969，2053 | 0 |
| 5 | 251 | 35，216 | 0 |
| 7 | 673 | 65，292，381，608 | 0 |
| 37 | 1777 | 813，964 | 0 |

后三行均有 \(q_0\equiv1\bmod p\)，且各有一个简单 \(G\) 根使全部原坐标及三个根为单位。例如 \(p=37,\ q_0=1777,\ t=813\) 时，标记 \(\eta=1305\) 有阶 \(37\)，归一化的 \((a,b,c)\) 约化为 \((898,938,433)\)。对任意 \(w\ge1\)，将 \(x\) 取为 \(\widehat\eta+q_0^w\)，Hensel 提升 \(t\) 后，原局部方程与三根同时成立，\(v_{q_0}(\Phi_p(x,1))=w\)。但同一颗 \(q_0\) 无法通过 \(J\) 的检验。

对于这三个指数，各自还有如下正密度结论。任给 \(j\ge1\)，在 \(q\equiv q_0\bmod p^j\) 中有正密度的素，容许上述任意指定的局部 \(W\) 重数，却不能进入 (2) 的第二个乘积。理由是可在 \(q_0\) 处为共同分裂域及 \(\mu_{p^j}\) 选一个算术 Frobenius 的提升。简单 \(G\) 根提升到 \(\mathbf Q_{q_0}\)，故被该元素固定；\(G\bmod q_0\) 的首系数非零且与 \(E\bmod q_0\) 互素，所以 \(J\) 的首系数亦是单位。若该元素固定一个 \(J\) 根，则此根整，其约化被剩余域 Frobenius 固定，产生 \(\mathbf F_{q_0}\) 根，与数表矛盾。此外元素在 \(\mu_{p^j}\) 上恰作 \(q_0\) 次幂。切博塔廖夫应用于此同一共轭类，删去有限坏素即得；在这些素处，所选简单根及标记按同一方式提升。此论证容许用于选取元素的 \(q_0\) 在共同分裂域内有分歧。

复算亦对 \(p=5,7,11\) 直接验证 §1 三个结果式非零。(2) 对第二层整数给出了须从允许素中取得的素幂总量；尚无对这些允许素的相反乘积界，也未由此构造更小的费马点。[精确复算](verify_true_cofactor_external_binary_support.py)

## 5. 固定分子域的一根时，第二投影的整条纤维亦无分歧【本稿推导】

沿用另一投影 \(u=-p(m-v)/(2n)=M/N\)，分母取正，并记 \(e=p-1\)。为区别于 §1 的二元型，以 \(F_{\rm num}\) 记分子域稿中的 \(F\)：
\[
 P(V)=(1+V)^p+(1-V)^p,\qquad F_{\rm num}(u)=L^p(P(2u^p/L)-1).
\]
固定任意 \(F_{\rm num}(u)=0\)，置 \(V=2u^p/L,\ z=x/u\)。则在这个 \(u\) 上的 \(p^2\) 个 \(z\) 互异；一个是 \(z=0\)，另外一个满足 \(v_p(z)=(p-2)/e\)，其余 \(p^2-2\) 个满足
\[
                        v_p(z)=\frac{2p-1}{e(p^2-2)}.                 \tag{4}
\]
特别，\(F_{\rm num}\) 的零除子拉回原三根曲线后全为简单零点。[另一投影及不可约的分子域，§§1–2](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

定义
\[
 A_0(z)=\big((1+z)^p+(1-z)^p\big)/2,\qquad
 B_0(z)=\big((1+z)^p-(1-z)^p\big)/2.
\]
\(P(V)=1,\ v_p(V)=-1/e\)。代入原方程得到
\[
                  Q(z)=P(VA_0(z))-(1+VB_0(z))^p=0 .
\]
常数项为零，首个非零项是 \(-p^2Vz\)，赋值 \(2-1/e\)。在系数的下牛顿多边形上，其余两个顶点恰为 \((2,1)\) 和 \((p^2,-p/e)\)。以下直接核实两条支撑线。给 \(z\) 赋正权 \(t\)；\(A_0-1\) 唯一最低项是 \(\binom p2 z^2\)。在 \(P(V)=2+2\sum_k\binom p{2k}V^{2k}\) 的非常数项中，仅次数 \(e\) 的项是单位；又 \(p\nmid e\)。所以 \(P(VA_0)-1=P(VA_0)-P(V)\) 唯一最低项次数为二，带权赋值为 \(1+2t\)。

在 \(t=(p-2)/e>1/e\) 时，\(B_0\) 以 \(pz\) 为首，\(v(VB_0)=1-1/e+t>1/e\)。故 \((1+VB_0)^p-1\) 唯一最低项次数为一，带权赋值 \(2-1/e+t=1+2t\)。在 (4) 的权 \(t\) 上，\(1/(pe)<t<2/(pe)\)（此处 \(p>4\)），\(B_0\) 以 \(z^p\) 为首，且 \(0<pt-1/e<1/e\)。这时 \((1+VB_0)^p-1\) 唯一最低项来自 \((Vz^p)^p\)，带权赋值 \(-p/e+p^2t=1+2t\)。两支撑线均只含端点，次数已经达到整个多项式的次数 \(p^2\)。去掉单根零以后，第一段长度一，第二段在缩放后只剩常数和 \(p^2-2\) 次项。因 \(p\nmid (p^2-2)\)，后者有 \(p^2-2\) 个互异的非零剩余根，故全部特征零根皆单。

投影 \(u=[-p(m-v):2n]\) 的中心 \(m=v,n=0\) 在三根平面模型上无点；否则 \(a=b,\ a+b=0\)，与射影费马方程不容。故它在正规化上的次数为 \(p^2\)。\(F_{\rm num}(u)=0\) 的纤维有 \(u\ne0,\infty\)，于是 \(n\ne0\)，此仿射图上 \(x=uz\) 给逆向坐标。上面求出的 \(p^2\) 个单根覆盖整条纤维，每个点的局部交数为一。\(F_{\rm num}\) 自身可分，且在 \(u=\infty\) 最高系数非零。

由此可提高原三件整数中的 \(\mathcal A=N^{pe}F_{\rm num}(M/N)\) 的外部素幂下界。根坐标本原，\(\gcd(p(m-v),2n)\) 仅依 \(p\) 有界：\(\gcd(m-v,n)\) 无奇素因子，若 \(2\mid n\) 则 \(v_2(m-v)=1\)，见分子域稿 §6。因而既约根坐标给的 \(\mathcal A\) 与将原两线性式直接代入次数 \(pe\) 的齐次型只差一个有界公共因子的 \(pe\) 次幂。齐次型在三根曲线上是根坐标次数 \(pe\) 的截面，刚证其零点全单。对任一固定有限素集 \(\Sigma\)，将 §3 证明 (3) 时的截面换成该截面，得到
\[
                      \mathcal A/[\mathcal A]_\Sigma
                       \gg_{p,\Sigma,\epsilon}H_0^{\,pe-2/p^2-\epsilon}.
\]
在分子域稿 §6 的定义中，\(\Sigma\) 外的 \(\mathcal A\) 再去掉 \(2pabc\,XY(m-v)(X^p-Y^p)\) 的素，只须扣 \(X\)，且所扣重数恰为相应的 \(v_r(X)\)。此外，\(u\) 和 \(x\) 的次数分别为 \(p^2\) 和 \(pe\)。若 \(l/k>e/p\)，则 \(l u^*\mathcal O(1)-k x^*\mathcal O(1)\) 次数为正，故其某倍数甚丰，相应对数高度有下界。取 \(e/p<l/k<e/p+\eta\) 并用 \(H_u=\max(|M|,N)\asymp_p H_0\)，即 \(X\le H_x\ll_{p,\eta} H_0^{e/p+\eta}\)。取任意小的 \(\eta\)，得到
\[
                         A'\gg_{p,S_*,\epsilon}
                              H_0^{\,pe-1+1/p-2/p^2-\epsilon}.         \tag{5}
\]
同一高度上界用于 (2) 的第二行，\(W|X-Y|\ll_p H_x^p\)，故三件型中对应的 \(C'\gg_{p,S_*,\epsilon} H_0^{\,p^2-2p-1-2/p^2-\epsilon}\)。两项常数均未有效化。[三型的几何不交及原重数定义，§6](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

对 \(p=5,7,11,13,17,19,37\) 的精确复算将 \(Q(z)\) 的每个系数按 \(1,V,\ldots,V^{e-1}\) 约化。因 \(v_p(V)=-1/e\)，不同基项的赋值小数部分各异，可逐系数读出确切赋值。七个指数均给出上文两个支撑线的全部端点，各线没有其他最低项。[两条支撑线的精确复算](verify_true_cofactor_external_binary_support.py)

## 6. 只有原 \(W\) 和分子余因子参与的互反式【本稿推导】

令 \(P=\Phi_p(X,Y)/p=B^2W,\ J^\sharp=\mathcal A/((2p)^pX)>0\)。记 \(e=p-1,\ Q_p(b)=(b^e-1)/p\bmod p\)。对于 \(q\mid P\) 以 \(x=X/Y\bmod q\) 本身作标记，记 \(L_q(b)=\log_x(b^{(q-1)/p}\bmod q)\)。若 \(b\) 为非零有理数，写 \(b_{(q)}=bq^{-v_q(b)}\)，则 \(L_q(b_{(q)})\) 总有意义。对每个素 \(s\ne p\) 置
\[
               C_P(s)=2\sum_{\substack{q\mid P\\q\ne s}}v_q(P)L_q(s).
\]
若 \(s\nmid P\)，它等于原有理字符的 \(e\chi_P(s)\)；若 \(s\mid P\)，它等于删去模 \(s\) 的局部字符后，在 \(s\) 上的 Frobenius 读数乘 \(e\)。对任一原整数点，有
\[
 \boxed{\ 
 \sum_{s\mid J^\sharp} v_s(J^\sharp)\big(C_P(s)-Q_p(s)\big)
     =2\sum_{q\mid W}v_q(W)L_q\big((XJ^\sharp)_{(q)}\big)
                                      \quad\text{于 }\mathbf F_p .\ }       \tag{6}
\]
证明时把左边的 \(J^\sharp\) 换成 \(XJ^\sharp\)：每颗 \(s\mid X\) 都满足 \(C_P(s)=Q_p(s)\)，所以不改变其值。又 \(Q_p(XJ^\sharp)=0\)。交换两组有限求和并用 \(q\)-单位部分，即得对 \(q\mid P\) 的和。在每一颗 \(q\mid B\)，\(XJ^\sharp\) 是当地单位且为 \(p\) 次幂，故这些项全消失。这证明 (6)，也处理了 \(W,J^\sharp\) 可能共有的全部坏素。[端点公式 (7)](SECOND_CASE_THE_TWO_TAME_FACTORS_AT_THE_TRUE_COFACTOR.md) · [分子余因子的完整局部幂及费马商，§9](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

两边都可在固定的代数点上计算。首先对 \(q\mid W,\ q\nmid J^\sharp\)，\(u=xt,\ x^p\equiv1\bmod q,\ t=(m-v)/(m+v)\) 整；\(N,2p,X,Y\) 也都是单位。因 \(F_{\rm num}(u)\) 只依赖 \(u^p\)，且 \(\mathcal A=N^{pe}F_{\rm num}(u)\)，有
\[
  G(\bar t)=0,\qquad
  [XJ^\sharp]=[F_{\rm num}(\bar t)],\qquad
  [YJ^\sharp]=[F_{\rm num}(\bar t)]-[x]
                    \quad\text{于 }\mathbf F_q^\times/\mathbf F_q^{\times p}.       \tag{7}
\]
令 \(K=\mathbf Q(\zeta_p)\)，取整数 \(E_i\equiv i^{-1}/e\bmod p\ (1\le i\le e)\)，故 \(\sum iE_i\equiv1\bmod p\)。采用原有理字符的 Kummer 代表，置
\[
   \Xi(Z)=\zeta_p^{-2}\prod_{i=1}^{e}
       \left(\frac{Z-\zeta_p^i}{Z-\zeta_p^{-i}}\right)^{E_i}.
\]
对于 \(s\mid J^\sharp,\ s\nmid P\)，有 \(s\nmid 2pnX\)，既约分母 \(N,Y\) 是单位（\(N,Y\mid 2|n|\)）。取 \(f_s=\operatorname{ord}_p(s)\)，在 \(\mathbf F_{s^{f_s}}\) 任选本原标记 \(\bar\zeta\)。由原字符的剩余 Frobenius 公式，
\[
 C_P(s)-Q_p(s)
  =\frac{e}{f_s}\log_{\bar\zeta}
       \left(\Xi(x\bmod s)^{(s^{f_s}-1)/p}\right).                    \tag{8}
\]
因为 \(\Xi=\Theta/\zeta_p\)，多去掉 \(\zeta_p\) 时，减去的读数乘 \(e/f_s\) 为 \((e/f_s)(s^{f_s}-1)/p\equiv Q_p(s)\)。各分母均不为零，因 \(s\) 不整除 \(P\)。在此素 \(F_{\rm num}(u)=0,\ \mathcal H(u,x)=0,\ x\ne0\bmod s\)。这些同余给 §5 的有限组代数点；在特征零，其非零 \(x=uz\) 均有正的野赋值，所以都不属于 \(\mu_p\)。因此 \(\Xi(x)\) 有限非零。[有理字符的构造及剩余公式，§1](SECOND_CASE_AUXILIARY_FROBENIUS_TESTS_FOR_THE_TRUE_EXTERNAL_COFACTOR.md)

**当地能实现哪些读数。** 令 \(M_W\) 为 \(K\)、\(G\) 的全部根 \(\theta\) 以及全部 \(F_{\rm num}(\theta)^{1/p}\) 生成的正规域。它在 \(p\) 驯。事实上 \(G\) 的分裂域在那里驯；其每个根都有 \(v_p(\theta)<0\)。式 (12) 的降幂排列亦给
\[
 \frac{F_{\rm num}(\theta)}{(2p)^p\theta^{pe}}
 =1+\sum_{i=1}^{(p-3)/2}\frac{\binom p{2i+1}}p
            \left(\frac{L}{2\theta^p}\right)^{2i}
      +\frac1{2p}\left(\frac{L}{2\theta^p}\right)^e .
\]
右边与一的差深度严格大于 \(p/e\)，由对数除以 \(p\) 再取指数，这本就是当地的 \(p\) 次幂。故在原驯分裂域合成 \(K\) 的完成化中，所有新根早已存在。于是给定任意 \(q\equiv c_0\bmod p^j,\ c_0\equiv1\bmod p\)，可在该类中取正密度素同时在 \(M_W\) 完全分裂；线性无交来自圆分塔在 \(K\) 上的全野分歧。在这族素上，(7) 对每一个允许标记都给 \([YJ^\sharp]=-[x]\)。

对于 \(p=5,7,11,37\)，在上述任一指定同余类内，给定标记 \(\eta=\zeta_p\) 后，(7) 的 \([YJ^\sharp]\) 的幂剩余读数还可预定为 \(\mathbf F_p\) 中任意元素，并同时实现任一正的局部 \(W\) 重数。下列模素证书每行都给一个 \(G\) 的单根，各坐标及 \(F_{\rm num}(t_0)\) 均为单位，且最后一栏不是一。

| \(p\) | \(q_0\) | \(t_0\bmod q_0\) | \(F_{\rm num}(t_0)\bmod q_0\) | \(F_{\rm num}(t_0)^{(q_0-1)/p}\bmod q_0\) |
|---:|---:|---:|---:|---:|
| 5 | 271 | 227 | 71 | 100 |
| 7 | 379 | 211 | 331 | 125 |
| 11 | 67 | 60 | 2 | 64 |
| 37 | 1777 | 813 | 534 | 1745 |

取由表中标记提升的 \(\theta\)，置 \(E_1=K(\theta)\)。所显示的非幂剩余保证 \(F_{\rm num}(\theta)\notin E_1^{\times p}\)，因为相应完成化是 \(\mathbf Q_{q_0}\)。而在 \(p\) 的选定完成化，该元素为 \(p\) 次幂，\(\zeta_p\) 却不是：当地驯域不含 \(\mu_{p^2}\)。因此二者在 \(E_1^\times/E_1^{\times p}\) 独立。在 \(E_1\) 上的 Kummer 扩张可为 \(F_{\rm num}(\theta)^{1/p}\) 指定任意平移，与圆分塔至多可能的公共首层已由独立性排除。\(E_1\) 在 \(p\) 驯，故 \(E_1\cap\mathbf Q(\mu_{p^j})=K\)。应用切博塔廖夫取正密度的次数一素理想，再投到有理素（或在绝对正规闭包内合并共轭类），即在所给同余类中取得所需任意读数。\([YJ^\sharp]\) 由 (7) 作固定平移，\([x]\) 由标记和 \(q\bmod p^2\) 决定；当 \(j=1\) 可先指定任一细化至 \(p^2\) 的类。在每个这样的素上取 \(x=\widehat\eta+q^w\) 并提升 \(t\) 的单根即可得到 \(v_q(\Phi_p(x,1))=w\)。这里所得是局部点及 (7) 右边的类。

**一族允许任意多支撑素的全局排除。** 令 \(M_J\) 为 \(K\)、§5 中全部 \((u,x)\)（\(F_{\rm num}(u)=0,\ \mathcal H(u,x)=0,\ x\ne0\)）以及全部 \(\Xi(x)^{1/p}\) 的正规闭包。存在有限坏素集 \(S_p\)，仅依赖 \(p\)，使得 \(s\notin S_p\) 且在 \(M_J\) 完全分裂时，每个实际 \(s\mid J^\sharp\) 对 (6) 左端的贡献均为零。这里取 \(S_p\) 包含三个型的共有素、首系数、判别式、不同点的碰撞以及 \(\Xi\) 的零极点坏约化素即可。正规闭包内全部根在好分裂素都可约化，故每种有限域标记都给 (8) 中的幂剩余。类似地，在 \(M_W\) 完全分裂的好素对右端给零。

在 \(p=37,\ q_0=1777\) 处，\(G\) 模 \(q_0\) 的全部根是 \(813,964\)，两者都给 \(F_{\rm num}(\bar t)=534\)，其 \(48\) 次幂为 \(1745\ne1\)。因此存在正密度的素 \(q_*\equiv1777\bmod37^j\)（每个固定 \(j\ge1\)），使 \(G\) 在剩余域有根，但其**每一颗**剩余根都给 \(F_{\rm num}\) 非幂。事实上在 \(M_W\mathbf Q(\mu_{37^j})\) 的 \(1777\) 处取算术 Frobenius 的一个提升；\(G\) 首系数为单位且约化可分，恰有两个被固定的根，两者均来自 \(\mathbf Q_{1777}\) 中的单根提升。它在相应的两组 \(F_{\rm num}(\theta)^{1/p}\) 上均作非零平移，不依赖其余因子的分歧。取此全局共轭类并舍去有限坏素即得；同样有实际局部点容许 \(W\) 的任意重数。

固定一颗这样的好素 \(q_*\)。以下三项不能同时发生于同一整数点，即使 \(B,D_{\rm cen}\equiv1\bmod p^2\)：

* \(q_*\mid W,\ p\nmid v_{q_*}(W)\)；
* 对 \(W\) 的每颗其余非 \(p\) 倍重数素，它是 \(S_p\) 外在 \(M_W\) 完全分裂的素；
* 对 \(J^\sharp\) 的每颗非 \(p\) 倍重数素，它是 \(S_p\) 外在 \(M_J\) 完全分裂的素。

事实上 (6) 左侧为零，而右侧仅余 \(q_*\) 的非零项。这里第三条和第二条均容许任意多颗素，两类完全分裂素集都有正密度。直接用 (7)–(8) 也可将完全分裂放宽为所用真实标记的读数为零。以上排除了两边读数如此配置的整数点，尚无命题迫使一般整数点采取这种配置。[模素与互反等式复算](verify_true_cofactor_external_binary_support.py)

**两侧零读数素还可同时限制在任意给定的圆分同余类。** 对每个 \(p\ge5,\ j\ge1\)，有
\[
               M_W M_J\cap\mathbf Q(\mu_{p^j})=K.                      \tag{9}
\]
因而在每个 \(q\equiv c_0\bmod p^j,\ c_0\equiv1\bmod p\) 中，均可取正密度的素在两域同时完全分裂。这个结论要比较两个不同的野分歧深度：仅知 \(M_W\) 在 \(p\) 驯，不能直接用于 \(M_J\)。

取分子域稿的局部分裂域 \(P_0/T_0\)，其中 \(v_{T_0}(p)=e\)。存在有限驯局部域 \(T'/\mathbf Q_p\)，含 \(T_0\) 及 \(M_W\) 的完成化，使 \(P_1=P_0T'\) 已包含 §5 的全部 \((u,x)\)。事实上 \(u\) 已在 \(P_0\)。式 (4) 和另一斜率的分母都素于 \(p\)，故可用驯扩张取得具有相应赋值的缩放因子。在两段上缩放后，每个非零剩余根均单；再加有限非分歧系数扩张，逐一 Hensel 提升即得所有 \(z\)。这里 \(P_0/T_0\) 全分歧，加入驯扩张后无需另外指定剩余系数：任意有限剩余域扩张都能通过再合成有理非分歧扩张取得。取有限个这样的域的正规合成仍可让 \(T'\) 驯。

置 \(h=e(T'/T_0),\ d_1=[P_1:T']\)。分子域稿已证明 \(P_0/T_0\) 的任一非平凡循环 \(p\) 次子域由深度 \(n\) 的元素给出，\(2\le n\le p-3\)，且 \(p\nmid n\)。在 \(T'\) 上其整数深度变为 \(hn\)，仍素于 \(p\)，故关系不增加，所有这些循环子域仍全分歧。其上分歧跳跃为 \(h(p-n)\le h(p-2)\)。相比之下，\(T'(\mu_{p^2})/T'\) 由深度 \(h\) 的 \(\zeta_p\) 给出，跳跃为 \(b=h(p-1)\)。特别它与 \(P_1\) 在 \(T'\) 上无交。[分子根域每个循环子域的分歧，§3](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

在基域 \(P_1\) 上，\(P_1(\mu_{p^2})/P_1\) 的跳跃为 \(\psi_{P_1/T'}(b)>h d_1\)。详细地，在直积扩张 \(P_1T'(\mu_{p^2})/T'\) 中，上编号在商上相容；到 \(P_1\) 的相对群在上层 \(b\) 仍非平凡，因为另一投影的最后跳跃至迟为 \(h(p-2)<b\)，而圆分投影在 \(b\) 处仍非平凡。在 \(b\) 之后两个投影皆平凡。子群的下编号相容和 Herbrand 塔公式把该跳跃改记为 \(\psi_{P_1/T'}(b)\)。在区间 \((h(p-2),b)\) 上，逆 Herbrand 函数导数为全分歧次数 \(d_1\)；此前的积分也为正，得严格不等式。[Herbrand 定理及塔公式，§2.3](https://people.clas.ufl.edu/rcrew/files/LCFT.pdf)

对 \(\Xi\) 的另一方向，先注意 \(\Xi(0)=1\)。从各因子的 \((1-x\zeta^{-i})/(1-x\zeta^i)\) 表达式，得到 \(v_p(\Xi(x)-1)\ge v_p(x)+1/e\)。§5 两组 \(x=uz\) 均有 \(v_p(x)>(p-2)/e\)，故 \(\Xi(x)\) 的深度严格大于一。这同样适用于全部共轭。由于 \(v_{P_1}(p)=ehd_1\)，这些类及其乘积的代表的整数深度 \(i\) 都大于 \(ehd_1\)。它们在 \(P_1\) 上给出的每个循环 \(p\) 次子域都是非分歧的，或者其跳跃严格小于 \(hd_1\)。为核实，写 \(c=hd_1=v_{P_1}(\zeta_p-1)\)。若 \(i<pc\) 且 \(p\mid i\)，可除以一个 \(p\) 次幂提高深度：取深度 \(i/p<c\) 的元素 \(v\) 并以剩余域的完美性匹配 \((1+v)^p-1\) 的首位。有限次后，若 \(i<pc,\ p\nmid i\)，同一均匀元计算给跳跃 \(pc-i<c\)。若 \(i\ge pc\)，令所开根为 \(1+(\zeta_p-1)w\)；所得方程除以 \((\zeta_p-1)^p\) 后，约化为 \(w^p+c_1w-c_2\)，其中 \(c_1\ne0\)。因此在非分歧扩张中已全分裂。

于是 \(P_1\) 上同时加入上述所有 \(\Xi\) 值的 \(p\) 次根仍不含 \(P_1(\mu_{p^2})\)：该初等阿贝尔扩张的每个循环子域由上述乘积类给出，它们的跳跃都与圆分扩张不同。这个局部域包含 \(M_W M_J\) 的一个完成化。若全局交域严格包含 \(K\)，因高层圆分塔在 \(K\) 上为循环 \(p\) 塔，它将包含 \(\mathbf Q(\mu_{p^2})\)，从而局部也含 \(\mu_{p^2}\)，矛盾。这证明 (9)。

## 7. 补范数若为幂，原分子的非平凡相位须超过平方根量级【本稿推导】

写 \(Y=\kappa D,\ \kappa\in\{1,2\}\)，其中 \(D\) 是原中央高因子中 \(-v/m\) 具有非平凡相位的部分，\((X,2pD)=1\)。本节只考虑
\[
     T=(p\kappa)^{p-1}D^p,\qquad S=T+(2/\kappa)X^p,\qquad
                          2T^p-S^p=Z^p>0                              \tag{10}
\]
的假设。原点给 \(x=X/Y>1\)。在 \(c\) 奇的分支 \(\kappa=2\)，在 \(c\) 偶的分支 \(\kappa=1\)。以下条件直接作用于同一原整数 \(X\)，并适用于 \(2^{p-1}\equiv1\bmod p^2\) 的指数。[原中央比的严格下界](SECOND_CASE_THE_STRICT_REAL_RANGE_OF_THE_CENTRAL_RATIO.md) · [原分子及其固定域，§§1–2](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

有酉因子 \(D_0\mid D\)（即 \(\gcd(D_0,D/D_0)=1\)），使
\[
       \frac{S+Z}{2T}=\kappa U^p,\qquad
       U=(p\kappa)^{p-2}\frac{D_0^p}{D}.                              \tag{11}
\]
事实上 \((S,T)=1\)，其中 \(\kappa=1\) 时 \(T\) 奇，\(\kappa=2\) 时 \(S\) 奇。因此 \(S,Z\) 为互素奇数。由 \(S^p+Z^p=2T^p\)，在 \(p\) 处 \(v_p(S+Z)=p(p-1)-1\)，在二处 \(v_2(S+Z)=1+p v_2(T)\)。每颗 \(r^w\parallel D\) 都不整除 \(2p\)，两个因子 \(S+Z,\Phi_p(S,-Z)\) 在 \(r\) 处互素；故整份 \(r^{p^2w}\) 进入其中恰一个。取进入前者的 \(r^w\) 之积为 \(D_0\)，得 \(S+Z=2p^{p(p-1)-1}\kappa^{p(p-1)}D_0^{p^2}\)，除以 \(2T\) 即为 (11)。

对于每颗 \(q^w\parallel X\)，定义**由整数确定**的剩余 \(\eta_q=Z/T\bmod q\)。因为 \(S/T\equiv1\bmod q\)，(10) 给 \(\eta_q\in\mu_p(\mathbf F_q)\)。取 \(X_1\mid X\) 为所有 \(\eta_q\ne1\) 的完整 \(q^w\) 之积，\(X_0=X/X_1\)。有
\[
 \begin{gathered}
        q\mid X_1\ \Longrightarrow\ q\equiv1\bmod p,\qquad
        [1+\eta_q]=[2\kappa]\quad\text{在 }\mathbf F_q^\times/\mathbf F_q^{\times p}
                  \quad(q\mid X),\\
        X_0^{\,2p}\mid 2T-S-Z,\qquad
        \boxed{\quad X_1>\kappa^{1/(2p)}p^{-(p-1)/(2p)}\sqrt X .\quad}   \tag{12}
 \end{gathered}
\]
幂类式由 (11) 模 \(q\) 得到：\(U\) 为 \(q\) 进单位，且因 \(p\) 奇，\(\eta_q\ne-1\)。若 \(\eta_q=1\)，置 \(d=(S-T)/T,\ z=(Z-T)/T\)，则 \(v_q(d)=pw\)。由 \((1+d)^p+(1+z)^p=2,\ q\nmid p,\ z\equiv0\bmod q\) 得 \(v_q(z)=pw\)，再模 \(q^{2pw}\) 展开即得 \(p(d+z)\equiv0\)。故 \(q^{2pw}\mid2T-S-Z\)。实处 \(0<Z<T<S\)，而 \(t\mapsto t^p\) 在正半轴严格凸，所以 \(S+Z<2T\)。又 \(2T-S-Z<T=p^{p-1}Y^p/\kappa<p^{p-1}X^p/\kappa\)，与刚证的平方重数相合即得 (12)。

任给固定有限素集 \(S_*\) 和 \(\epsilon>0\)，其中真正外在于原坐标的非平凡相位还满足
\[
       \prod_{\substack{q\mid X_1,\ q\nmid 2pabc\\q\notin S_*}}q^{v_q(X)}
                     \gg_{p,S_*,\epsilon} H_0^{\,e/(2p)-2/p^2-\epsilon}.   \tag{13}
\]
因为 \((X,c)=1,\ (X,ab)\mid 2^p-1\)，只须将 \(2^p-1\) 的素添入固定集 \(\Sigma\)。固定集对 \(X\) 的整份贡献至多 \(O_{p,\Sigma,\epsilon}(H_0^{2/p^2+\epsilon})\)：在 \(x=0\) 的纤维，\(F_{\rm num}\) 恰给 \(pe=\deg(x)\) 个不同的有限 \(u\)，且 \(F_{\rm num}'(u)\ne0\)，所以 \(x\) 的整个零除子全单。将 §3 的多处消失阶论证用于这个拉回截面，归一化绝对值为 \(|X|_r/\max(|X|_r,|Y|_r)\)；在无穷处 \(X/Y>1\)，故归一化绝对值恰是一。此即固定集贡献的上界。最后 \(X=H_x\gg_{p,\eta} H_0^{e/p-\eta}\) 由两个投影的次数比较，代入 (12) 得 (13)。此式的隐常数未有效化。

**每个圆分同余类内的局部排除。** 对任意 \(p\ge5,\ j\ge1,\ c_0\equiv1\bmod p\)，在 \(q\equiv c_0\bmod p^j\) 内有正密度素同时满足如下两项。

* 原分子局部方程允许 \(q\mid X\)，且 \(v_q(x)\) 可预先指定为任一正整数，三原坐标均可取单位。
* 在 \(\kappa=2\) 时，(12) 的幂类式对全部 \(\eta\in\mu_p(\mathbf F_q)\) 均失败，故 (10) 意味着 \(q\nmid X\)。在 \(\kappa=1\) 时，亦可选择正密度的素使该幂类式对全部 \(\eta\ne1\) 失败，故此类素均不能整除 \(X_1\)。

两种 \(\kappa\) 的素集可以分别选择。证明须保留 \((1+\zeta^i)/(1+\zeta^{-i})=\zeta^i\) 这一关系，尤其当 \(v_p(q-1)=1\) 时不能要求所有 \(1+\zeta^i\) 同时为幂。以下记 \(\zeta=\zeta_p,\ K=\mathbf Q(\zeta)\)，设 \(H=\mathbf Q(u_*)\) 为 \(F_{\rm num}\) 的一个根域，\(E=\mathbf Q(\pi)\) 为其次数 \(p-1\) 的子域，\(\pi=L/(2u_*^p)\)。前稿证明 \(E\cap K=\mathbf Q,\ [HK:EK]=p\)，并给出
\[
           HK=EK\big(\sqrt[p]{b(\pi)}\big),\qquad b(\pi)\in E^\times,
           \qquad HK\cap\mathbf Q(\mu_{p^j})=K.
\]
在 \(E\) 的二处 \(\pi\) 是均匀元，\(v_E(2)=e=p-1\)，故 \(v_E(L/(2\pi))=-p\)。剥去局部均匀元的 \(-p\) 次幂后，\(u_*^p=L/(2\pi)\) 是给一个单位开 \(p\) 次根；剩余特征二，\(p\) 为单位，此举至多引起非分歧扩张。\(K\) 在二处也非分歧。于是 \(HK\) 的每个二处都有 \(v(2)=e\)，这与 \(p\) 互素。[原根域的 Eisenstein 及圆分交域，§§2、4](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

对 \(i\in\mathbf F_p^\times\) 记实圆分单位 \(d_i=\zeta^{-i/2}(1+\zeta^i)=\zeta^{-i/2}+\zeta^{i/2}\)，二分之一在 \(\mathbf F_p\) 中取。它们的幂类均由复共轭固定，且在 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 上的轨道积为一，由 \(\prod_{i=1}^{e}(1+\zeta^i)=1\) 得知。特别这些类生成的空间不含任何非零平凡特征，因 \(p\nmid|\Delta|\)。此外 \(d_1/d_2\) 在 \(K^\times/K^{\times p}\) 中非零：写 \(\lambda=\zeta-1\)，则 \(d_i\equiv2+(i^2/4)\lambda^2\bmod\lambda^3\)，比值与一之差的首系数为 \((1-4)/8\)，深度恰二。当地 \(p\) 次幂主单位的非零深度至少为 \(p\)。

由 \([EK:K]=e\)，这些类以及奇特征的 \([\zeta]\) 原样嵌入 \(EK^\times/EK^{\times p}\)，且 \([\zeta]\) 与实单位的空间独立。到 \(HK\) 后它们仍嵌入：Kummer 核仅由 \([b(\pi)]\) 张成，而它在 \(\operatorname{Gal}(EK/E)=\Delta\) 下固定。另 \([2]\) 由前述二处的赋值独立于全部这些单位类。

若 \(j=1\)，任取一个细化至 \(p^2\) 的类。用 \(A\in\mathbf F_p\) 记所指定圆分首野层在 \(\zeta^{1/p}\) 上的平移，即 \(A=(c_0-1)/p\bmod p\)（对细化后的剩余取值）。在 \(d_i\) 张成的空间选线性泛函 \(\ell\)，要求 \(\ell([d_1]-[d_2])=A/2\)，这因其差非零总可达到。于是 \(p-1\) 个读数
\[
                R_i=iA/2+\ell([d_i]) \quad (i\in\mathbf F_p^\times)
\]
至少有两项 \(R_1=R_2\) 相同，故其像的补集中至少有一个非零值 \(C\)。取 \([2]\) 的读数为 \(C/2\)（\(\kappa=2\)）或 \(C\)（\(\kappa=1\)）。前者使 \([4]\) 的读数为 \(C\)，连 \(\eta=1\) 给出的 \([2]\) 与它也不同；后者排除了全部 \(\eta\ne1\)。

通过在 \(HK\) 上开 \(\zeta,2,d_i\) 的 \(p\) 次根可同时指定这些读数。该初等阿贝尔扩张与 \(HK(\mu_{p^j})\) 的交域至多是已指定动作的第一个 \(p\) 次层，因为后者循环而前者指数为 \(p\)。切博塔廖夫在 \(HK\) 上给正密度的一次素理想；投影到有理素仍有正自然密度，可在共同正规闭包内合并共轭类。舍去有限坏素后，\(F_{\rm num}(u)\) 有简单剩余根。令 \(x=q^w\)，在 \(\mathcal H(u,x)=0\) 上提升该根；去掉 \(2p(2^p-1)\) 的素因子即可使恢复的坐标全为单位。这在**同一颗素**上验证了两项性质。即使改变 \(\zeta\) 的剩余标记，\(\eta\) 已遍历全体，排除条件仍然成立。

因此在奇分支 (10) 将把一整类原先局部可整除 \(X\) 的素从 \(X\) 排除。在偶分支，将全部 \(q\not\equiv1\bmod p\) 的素和任意一组上述只允许平凡相位的素合并后，它们在 \(X\) 中的完整素幂乘积至多为 \(p^{(p-1)/(2p)}\kappa^{-1/(2p)}\sqrt X\)。这些结论仍容许 (12) 的非平凡相位积由其他素承担。

下表给出浅层 \(v_p(q-1)=1\) 的实际证书，包括两个基数二 Wieferich 指数。令 \(k=(q-1)/p\)。第四列数遍 \(\eta\in\mu_p(\mathbf F_q)\setminus\{1\}\) 所得的不同 \((1+\eta)^k\) 值；第五列给出一个经逐项检验在该集合外的值。在每一行另有 \(2^k\ne1\)，故 \(\eta=1\) 同样不满足奇分支。给出的 \(u\) 均为 \(F_{\rm num}\) 的简单根，并使原坐标全为单位。

| \(p\) | \(q\) | \(u\bmod q\) | 不同值个数 | 漏值 \(4^k\bmod q\) |
|---:|---:|---:|---:|---:|
| 5 | 191 | 2 | 3 | 109 |
| 7 | 379 | 87 | 4 | 86 |
| 37 | 48619 | 840 | 24 | 4164 |
| 1093 | 81056881 | 22438786 | 700 | 27641821 |
| 3511 | 63199 | 1 | 2219 | 44086 |

例如 \(p=3511,\ q=63199,\ k=18\) 时可取 \(\mu_p\) 的生成元 \(10619\)，且 \(2^{18}\equiv9348\bmod q\)。此素通过原分子局部检验，但一旦它整除原 \(X\)，奇分支的 (10) 即矛盾。两个 Wieferich 等式也在同一复算中直接作模平方验算。[五组逐相位整数复算](verify_true_cofactor_external_binary_support.py)

**在同一颗素上合并三条原局部分支。** 记
\[
 K_0=2L^p-(L+2)^p,\qquad K_1=2(2^e)^p-(2^e+1)^p,\qquad b=v_p(2^e-1).
\]
假设 \(Q_p(K_1/p^b)\ne0\)。对任意 \(j\ge1,\ c_0\equiv1\bmod p\)，在 \(q\equiv c_0\bmod p^j\) 中有正密度有理素，同时具有以下性质。

1. 在**分别取点**时，同一 \(q\) 对原三根方程均容许 \(v_q(x)=w>0\)、\(v_q(\Phi_p(x,1))=w>0\) 或 \(v_q(v)=w>0\) 的局部点。每条分支的 \(w\) 可任取。
2. 对任一 \(c\) 奇的原始整数点，若同一 \(q\) 整除 \(X\)、\(W\)、\(mv\) 中任一个，\(\Delta\) 就不能是整数 \(p\) 次幂。在 \(W\) 或 \(mv\) 的分支，这由 \(\Delta\) 在该 \(q\) 的非幂剩余直接给出，对 \(c\) 偶亦成立。在 \(X\) 的分支，\(\Delta\bmod q=T^p\)，所用阻碍是整数幂值将强制的 (11)–(12)。浅素作为坐标素时还受原方程的四端点条件限制；取 \(c_0\equiv1\bmod p^2\) 可一并满足这项要求。

关键是让原分子和原 \(W\) 的两个根同时存在而保留从 \(K\) 带来的**所有**幂类。事实上
\[
        K^\times/K^{\times p}\longrightarrow (HK)^\times/(HK)^{\times p}
                   \quad\text{单射}.                                  \tag{14}
\]
到 \(EK\) 时已有由范数给出的单射，惟一可能的损失为 \([b(\pi)]\) 的张成直线，因为 \(HK=EK(\sqrt[p]{b(\pi)})\)。在 \(p\) 的一处完成化，记 \(E_p=\mathbf Q_p(s),\ s^e=-2p,\ T_0=E_pK_p\)，此处 \(K_p=\mathbf Q_p(\zeta)\)。取 \(\lambda_0\in K_p\) 使 \(\lambda_0^e=-p\)；则 \(T_0=K_p(s/\lambda_0)\) 在 \(K_p\) 上非分歧。其算术 Frobenius \(\sigma\) 将 \(s\) 送到 \(\omega_2s\)，其中 \(\omega_2\in\mu_e\) 的模 \(p\) 剩余为 2。确实 \(w=s/\lambda_0\) 满足 \(w^e=2\)，故 \(\overline{\sigma(w)/w}=\bar w^{p-1}=2\)，而该商是 \(e\) 次单位根。

取整数赋值 \(v_{T_0}(s)=1\)。有 \(\pi=s+O(s^3)\)，\(b(\pi)=1+c s^2+O(s^3)\)，其中 \(c\equiv1/3\bmod p\)。因此 \(\sigma(b(\pi))/b(\pi)-1\) 的深度恰为二，因 \(\bar\omega_2^2-1=3\ne0\)。\(T_0\) 的绝对分歧指数为 \(p-1\)，其中主单位的非平凡 \(p\) 次幂深度至少为 \(p\)。所以 \([b(\pi)]\) 在局部模 \(p\) 幂空间中不由 \(\sigma\) 固定，其任何非零倍数也同样如此。来自 \(K^\times\) 的局部像皆由 \(\sigma\) 固定，故其全球像与上述直线仅交于零。这证明 (14)，并不限于前文的实单位和圆分单位根。

在 \(HK\) 上将 \(G\) 分解，选一个次数素于 \(p\) 的不可约因子（因总次数 \(pe-2\not\equiv0\bmod p\)），添入其中一根 \(\theta\)，记所得域为 \(H_1\)。\([H_1:HK]\) 素于 \(p\)，故 (14) 对 \(H_1\) 仍成立。尤其 \([\zeta]\) 非零，而 \(K(\mu_{p^j})/K\) 的每个非平凡子扩张均含 \(K(\mu_{p^2})\)，这给 \(H_1\cap\mathbf Q(\mu_{p^j})=K\)。

在上述 Fermat 商假设下，\([K_0],[K_1],[p],[2]\) 是四个独立有理类。二处赋值先分离 \(2\)，因 \(K_0,K_1,p\) 都奇；对于其余三项，\(K_0\) 在 \(\mathbf Q_p\) 是 \(p\) 次幂而在 \(\mathbf Q\) 不是，\(K_1\) 的野赋值为 \(b\)，其单位部分因所设 Fermat 商而非当地 \(p\) 次幂。野赋值、随后野单位类遂分开 \([p],[K_1]\)。这四类在 \(K\) 中仍独立，且是 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 的平凡特征；前面 \(d_i\) 张成无平凡特征的偶空间，而 \([\zeta]\) 属奇权一。由 (14)，这些直接和关系在 \(H_1\) 内原样保留。[固定常数的非幂证明与 Fermat 商，§4](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

在 \(H_1\) 上给全部这些元素同时开 \(p\) 次根。沿用 \(R_1=R_2\) 的碰撞选择，按指定圆分首位取 \([\zeta]\) 的读数 \(A\)，在 \([d_i]\) 空间取同一 \(\ell\)，给 \([2]\) 的读数 \(C/2\)，其中 \(C\ne0\) 是前述漏值；此外令 \([p]\) 的读数为零，\([K_0],[K_1]\) 的读数均非零。这个初等阿贝尔扩张与 \(H_1(\mu_{p^j})\) 的交域仍至多为已指定首位的第一层；所以所有更高圆分位可照给定类实现。次数一素理想的切博塔廖夫和正规闭包的投影给所需正密度有理素。在这些素处 \(F_{\rm num}\) 与 \(G\) 均有单根，按 §§4、6 及本节的 Hensel 构造分别实现原 \(W\) 分支和分子分支。因 \(p\) 是当地 \(p\) 次幂，另可取 \(c=1,a=q^w,\ b_{\rm loc}=-(1+a^p)^{1/p}\equiv-1\bmod q\)；\(b_{\rm loc}+1\) 除以 \(a^p\) 后剩余为 \(-1/p\)，故三个线性根都存在，并给 \(v_q(v)=w\)。在前述 \(W\) 分支 \([\Delta]=[K_0]\)，在 \(mv\) 分支 \([\Delta]=[K_1]\)；在分子分支则所有 \([1+\eta]=[4]\) 都失败。原有整数计算给 \(p=1093,3511\) 时 \(Q_p(K_1/p^b)\) 分别为 \(674,1696\)，所以两者都满足本定理。[两条固定读数与算例，§4](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

对这三种指定的读数，精确的条件仅为正整数 \(K_1/p^b\) 不是 \(p\) 次幂，因而每个固定 \(p\) 都可用一次整数开根判定。必要性由 \(K_1=p^b z^p\) 将使 \([p]=0\) 时 \([K_1]=0\) 立即可见。反向，在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 除去 \([p]\) 的直线后，\([K_0]\) 与 \([K_1/p^b]\) 均非零：二者的 \(p\) 赋值都是零，且自身非幂。可以在商空间上选泛函对这两个向量都非零，因为两个真超平面不能覆盖其对偶空间。此论证容许它们成比例；\([2]\) 的读数仍由二处独立选择。随后 (14) 和圆分同余的证明原样适用。对五、七、三十七次的**同一颗有理素上**的三项数值证书，见对应的补范数专题及其复算。[三项同素检验](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

上述最后的整值条件对所有素指数成立：从 \(2^{p-1}-1\) 或 \(2^{(p-1)/2}-1\) 取原始素因子，式 (13) 给出 \(K_1/p^b\) 中一颗重数严格介于 \(0,p\) 的素，有限小指数直接处理。因此三支同素筛不再需要对指数另作 Fermat 商假设。[全指数非幂证明与实算，§4](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)
## 8. 补范数与原坐标的互补素支撑【本稿推导】

写 \(g_0=2/\kappa,\ H_-=|m-v|/g_0,\ T=(p\kappa)^{p-1}D^p,\ S=T+g_0X^p\)，以及正整数 \(\Delta=2T^p-S^p=H_-^2V\)。本节与下节均从原三根方程出发。对每颗 \(s\mid V\)，不仅 \(s\nmid 2pXY\)，而且有规范取值 \(\alpha_s=S/T\bmod s,\ \alpha_s^p=2,\ \alpha_s-1=2p(x/p)^p\)。[正性、互素性与平方因子](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

取任意奇素 \(\ell\ne p\)，满足 \(\ell-1\mid p-1\)。在同一原整数点上有
\[
 \ell\mid\Delta\ \Longleftrightarrow\ \ell\nmid c,\qquad
 \ell\mid V\ \Longleftrightarrow\
    \ell\nmid c\ {\rm\ 且\ }\big(\ell\nmid a-b\ {\rm\ 或\ }\ell\mid(p-1)(2p-1)\big).       \tag{15}
\]
在第一等价式右端成立时，\(\alpha_\ell=2\)。特别地，
\[
 \prod_{\substack{\ell\ {\rm 奇素},\ \ell\ne p\\\ell-1\mid p-1}}\ell
 \quad\mid\quad |c|\Delta .
\]
两侧对所列每颗素的支撑互补。由原余因子的剩余字符公式，若 \(k_{p,\ell}=\operatorname{ord}_p(\ell)^{-1}K_\ell(1/2)\in\mathbf F_p\)，则还有
\[
   \frac{2}{e}\sum_{q\mid B^2W} v_q(B^2W)L_q(\ell)
       =k_{p,\ell}\,\mathbf1_{\ell\mid\Delta}.                         \tag{16}
\]
若 \(\ell\mid(p-1)(2p-1)\)，右边可直接改用 \(\mathbf1_{\ell\mid V}\)。例如 \((p,\ell)=(13,5),(41,5),(61,5),(61,11),(67,7),(73,5)\) 时，\(k_{p,\ell}\) 依次为 \(2,19,39,38,23,60\)。因此这几行中，\(\ell\mid V\) 时确有一颗 \(q\mid B^2W\) 的原重数不是 \(p\) 倍，且 \(\ell\) 在此处为非幂；若所有 \(B\) 项为零，则见证属于 \(W\)。[有理字符及 \(K_\ell\) 定义，§§1–2](SECOND_CASE_AUXILIARY_FROBENIUS_TESTS_FOR_THE_TRUE_EXTERNAL_COFACTOR.md)

证明 (15)。\(\ell-1\mid p-1\) 保证在 \(\mathbf F_\ell\) 上 \(p\) 次幂为恒等。\(D\) 的素均为 \(1\bmod p\)，故 \(T\) 在 \(\ell\) 是单位。若 \(\ell\mid c\)，原中央零相位给 \(x=1\bmod\ell\)；若 \(\ell\nmid c\)，原三根方程给 \(x=1/2\bmod\ell\)。由于 \(L=p^{p-1}=1\bmod\ell\)，\(\alpha=S/T=1+2x^p/L\) 在两支分别为 \(3,2\bmod\ell\)。这给第一式，也由 \(\chi_P(\ell)=0,k_{p,\ell}\) 的两支给 (16)。若 \(\ell\nmid c\)，同样有 \(m-v=a-b\bmod\ell\)。当它是单位时 \(H_-\) 是单位，第二式已得。[中央比在小素的两种约化](SECOND_CASE_AUXILIARY_FROBENIUS_TESTS_FOR_THE_TRUE_EXTERNAL_COFACTOR.md)

现设 \(\ell\nmid c,\ \ell\mid a-b\)。两根 \(m,v\) 是单位，\(m+v\) 亦为单位。置 \(t=(m-v)/(m+v),\ z=x^p/L,\ \alpha=1+2z,\ d_\ell=v_\ell(t)=v_\ell(H_-)=v_\ell(a-b)>0\)；最后一个等号由 \(m^p-v^p=a-b,\ \ell\nmid p\) 得到。由于 \(g(t,x^p)=0\)，有精确的整系数展开
\[
 \frac{\Delta}{T^p}=2-\alpha^p
  = (1+zE)^p-\alpha^p-\big((1+zO)^p+(1-zO)^p-2\big)
  = p^2(p-1)z\big(\alpha^{p-1}-4pz\big)t^2+O(t^4).                \tag{17}
\]
这里 \(E=(1+t)^p+(1-t)^p,\ O=(1+t)^p-(1-t)^p\)，余项在 \(\mathbf Z_\ell[z,t]\) 为 \(t^4\) 的倍数。代入 \(z=1/2,\alpha=2\bmod\ell\)，除去 \(t^2\) 的首项为 \(p^2(p-1)(1-2p)/2\bmod\ell\)。这给 (15) 剩余一支。

当 \(\ell\mid p-1\) 时，其实有精确重数 \(v_\ell(V)=v_\ell(p-1)\)。为看清深度，令 \(k\ge4\) 为偶数。由 \(\binom pk=p(p-1)\binom{p-2}{k-2}/(k(k-1))\)，以及 \(k-2-v_\ell(k(k-1))\ge1\)（\(\ell\) 为奇素），得
\((E-2)/((p-1)t^2)\equiv p\bmod\ell\)。同一估计也适用于 \((1+zO)^p+(1-zO)^p-2\) 中的所有 \(k\ge4\) 项，且 \(O/t\equiv2p\)。式 (17) 除以 \((p-1)t^2\) 后仍为整，剩余为 \(p^2(1-2p)/2\ne0\)。

对 \(\ell=3\)，总有 \(3\mid(p-1)(2p-1)\)，故 **\(3\mid V\) 当且仅当 \(3\nmid c\)**。在 \(3\nmid abc\) 时，三坐标模 3 相同，于是 \(d_3=v_3(a-b)>0\)。若 \(p\equiv1\bmod3\)，则 \(v_3(V)=v_3(p-1)\)。若 \(p\equiv2,8\bmod9\)，则 \(v_3(V)=1\)。对后一式，(17) 给 \(\alpha^p\equiv2\bmod9\)，从 \(p\equiv5\bmod6\) 得 \(\alpha\equiv5\bmod9\)。因 \(2z=\alpha-1\)，得 \(\alpha^{p-1}-4pz\equiv(2/\alpha)(1-p\alpha(\alpha-1))\bmod9\)；末项括号为 \(1-2p\bmod9\)，恰有一个 3。余项除以 \(t^2\) 后被 9 整除。于是除 \(p\equiv5\bmod9\) 外，\(3\nmid abc\) 时 \(V\) 均非 \(p\) 次幂。如果此时 \(\Delta\) 为 \(p\) 次幂，必有 \(2v_3(a-b)+v_3(V)\equiv0\bmod p\)。特别在 \(p\equiv2,4,7,8\bmod9\) 时，这迫使 \(v_3(a-b)\equiv(p-1)/2\bmod p\)。

## 9. 在原分母与 \(W\) 同时读取平方因子剔除后的 \(V\)【本稿推导】

在 \(r\mid D_j\) 写 \(\varepsilon=-v/m\in\mu_p\setminus\{1\},\ \rho=R/m^{p-1}=\varepsilon^j,\ R=-c/n\)。令 \(h_r=v_p(r-1)\)，在阶 \(p^{h_r}\) 的循环群 \(C_r=\mathbf F_r^\times/(\mathbf F_r^\times)^{p^{h_r}}\) 用加法记类，置 \(b_0=[m],\ A_0=[\varepsilon]\)，则 \(A_0\) 恰有阶 \(p\)。原 \(m,v,R,V,X\) 均是 \(r\) 进单位，且
\[
 [v]=b_0+A_0,\qquad [R]=(p-1)b_0+jA_0,\qquad
 [V]=(p+2)[g_0]+p^2[X]-2b_0-2[1+\varepsilon].                      \tag{18}
\]
事实上 \(\Delta\equiv(-g_0X^p)^p\bmod r\)，且 \(H_-=\pm m(1+\varepsilon)/g_0\bmod r\)。这给出最后一式；负号在奇阶群中消失。[中央各方向的两枚标记，§4](SECOND_CASE_EACH_CENTRAL_DIRECTION_AND_EXTERNAL_PRIMES_IN_A_SINGLE_NORM.md)

以下结论也能用于 \(r\equiv1\bmod p^2\) 的支撑。设 \(h_r=1\) 或 \(2\)，并假定 \(2\) 及所有 \(d_i=\zeta^{-i/2}(1+\zeta^i)\ (1\le i<p,\ \zeta^p=1,\ \zeta\ne1)\) 在 \(\mathbf F_r^\times\) 都是 \(p^{h_r}\) 次幂；这里 \(1/2\) 取模 \(p\) 的逆元。若 \(j\notin\{0,-1,-1/2\}\)，则 **\(m,v,R,V\) 至少三件在 \(C_r\) 非零**。因为它们为零所需的 \(b_0\) 值依次是
\[
                           0,\quad -A_0,\quad j A_0,\quad -A_0/2.       \tag{19}
\]
这四个值互异。前两件各有一个额外的原坐标余因子给同样的非平凡性：\(U_b=-b/m\equiv m^{p-1}\)，\(U_a=-a/v\equiv v^{p-1}\bmod r\)，因 \(c=0,a=-b\bmod r\)。因此 **\(m,U_b,v,U_a,R,V\) 至少四件** 在同一 \(C_r\) 非零。前五件两两互素，因为原坐标本原，且每侧的线性根与相应圆分余因子的公共素只能是 \(p\)，而 \(p\nmid ab\)。在一般 \(h_r\) 下 (18) 仍成立；在相同的 \(p^{h_r}\) 次剩余条件下，(19) 最后一项精确适用于 \(V/X^{p^2}\)。

可预先取只依于 \(p\) 的有限素集 \(\Sigma\)，包括 \(V\) 与 \(abc\) 的全部可能共有素。其存在性来自 \(\kappa^p\Delta=|\mathcal B|\) 与 \(abc\) 的共有重数界。对每一给定的 \(h=1,2\)，有正密度素 \(r\) 使 \(h_r=h\)，且上述所有 \(d_i,2\) 及所有 \(\Sigma\) 中的有理素为 \(p^h\) 次剩余。因此，**若原 \(D_j\) 含这样一颗 \(r\)**，则至少四颗不同素 \(s\)，分别整除上段六件整数中的不同一件 \(H\)，满足 \(p^h\nmid v_s(H),\ s\notin\Sigma,\ [s]\ne0\) 于 \(C_r\)。如果其中 \(H=V\)，该素在 \(abc\) 外，且自带 \(\alpha_s^p=2\) 的规范标记。数目来自各非零乘积必须含至少一个非零素幂项，以及移去 \(\Sigma\) 后六件整数两两互素。[原坐标与 \(\mathcal B\) 的固定共有素，§6](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

为证明密度，置 \(K_h=\mathbf Q(\mu_{p^h})\)，在它上面给 \(2,\Sigma\) 的各素和所有 \(d_i\) 开 \(p^h\) 次根得 \(M\)。各被开根元素都在实子域，且对共轭封闭，故 \(M/\mathbf Q\) 正规。复共轭在 \(\operatorname{Gal}(M/K_h)\) 上作用为取逆，这是因为可为每个实数选实的奇次根，而复共轭在根单位上取逆。相比之下它在 \(K_{h+1}/K_h\) 的群上作用平凡，故 \(M\cap K_{h+1}=K_h\)。在 \(M\) 完全分裂、在 \(K_{h+1}/K_h\) 有指定非零读数的素有正密度。省去 \(\Sigma\) 的附加分裂条件，\(p=5\) 时 \(r=4871,32051\) 分别给 \(h=1,2\) 的直接证书，阶五标记依次为 \(4693,9111\)。[切博塔廖夫定理，Milne V.3.23](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173)

还有一种用同一个整数 \(Z=\kappa^2 Vmv\) 连结 \(B,D,W\) 的写法。以下方括号仅取模 \(p\) 次幂。对 \(r\mid D_j\) 与 \(q\mid B^2W,\ q\nmid 2pK_0G(1)\)，有
\[
 \begin{array}{ll}
 [Z]=[4/(2+\varepsilon+\varepsilon^{-1})] & (r\mid D_j),\\
 [Z]=[K_0] &(q\mid B),\\
 [Z]=[K_0]+[(1-\bar t^2)/\bar t^2] &(q\mid W).
 \end{array}                                                          \tag{20}
\]
第一式代入 (18) 即得。后两式用 \(x^p=1\bmod q\)，故 \([\Delta]=[K_0]\)。在 \(B\) 处 \(-v/m=1\)，有 \(\kappa^2 mv/H_-^2=-1\bmod q\)。在 \(W\) 处 \(m+v\) 为单位，\(t=(m-v)/(m+v)\) 满足 \(G(\bar t)=0\)；\(\kappa^2 mv/H_-^2=(1-t^2)/t^2\)。已剔除 \(G(0)=K_0,\ G(1)=G(-1)\) 的素，故这些分式均为单位。例如 \(p=37,q=1777\) 的全部 \(G\) 根 \(813,964\) 都给 \((1-\bar t^2)/\bar t^2=307\)，\(K_0=444\bmod q\)。其 \(48\) 次幂分别为 \(426,995\)，乘积为 \(944\ne1\)。所以若该素整除真实 \(W\)，则 \(\kappa^2 Vmv\) 至少有一颗非 \(37\) 倍重数的素在该处为非幂。上述有限域证书仅检验所涉局部读数。[精确整数复算](verify_true_cofactor_external_binary_support.py)

## 10. 用强制分母素消去整个 Bernoulli 分母上的非倍重数【本稿推导】

由 von Staudt–Clausen 定理，(15) 的素乘积正是
\(\Pi_p=\operatorname{den}(B_{p-1})/(2p)\)，其中 Bernoulli 数取最简分母。因此 \(\Pi_p=\gcd(\Pi_p,c)\gcd(\Pi_p,\Delta)\)，右侧两因子互素。对于 \(p=1093,3511\)，还可证明
\[
 \big(p\mid v_s(\Delta)\ \text{对每颗 }s\nmid\Pi_p\big)
              \quad\Longrightarrow\quad \Delta\text{ 是 }p\text{ 次幂}.              \tag{21}
\]
因此这一整套固定素单独不能承载 \(\Delta\) 的非零幂类。结合补范数稿 §6 的偶 \(c\) 非幂结论，在两个指数的每个偶 \(c\) 原点，均须有 \(s\nmid \operatorname{den}(B_{p-1})\) 且 \(p\nmid v_s(\Delta)\)；此素自带 \(\alpha_s^p=2\) 的标记。对于任一奇偶性的 \(c\)，如 \(3\nmid abc\) 且 \(2v_3(a-b)+v_3(p-1)\not\equiv0\bmod p\)，(17) 与 (21) 同时给出两颗不同的非倍重数素，其中一颗为 \(3\)，另一颗在整个 Bernoulli 分母以外。[von Staudt–Clausen 定理](https://dlmf.nist.gov/24.10#i) · [被强制的原分母素及偶 \(c\) 的非幂证书，§6](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

置 \(\ell_1,\ldots,\ell_t\) 为 \(\Pi_p\) 的素因子，按递增排列。以下验证还给出对任一固定指数、任一指定素表的充分判据。取 \(q=1+kp,\ p\nmid k,\ H_q=(\mathbf F_q^\times)^p,\ H_q\cap(-1-H_q)=\varnothing,\ K_0\bmod q\notin H_q\cup\{0\}\)。补范数稿 (16) 证明这样的 \(q\) 确实整除 \(n\)，且 \(\Delta^k\bmod q\) 只可能为 \(1,K_0^k\)。选模 \(q\) 的任一本原根 \(u_q\)，记 \(\lambda_q(z)=\log_{u_q^k}(z^k)\in\mathbf F_p\)。若 \(\Delta\) 在表外重数全为 \(p\) 倍，令 \(b_i=v_{\ell_i}(\Delta)\bmod p\)，即有
\[
 \sum_{i=1}^t \lambda_q(\ell_i)b_i\ \in\ \{0,\lambda_q(K_0)\}        \tag{22}
\]
于每一颗所取的 \(q\)。这些 \(q>p\) 均不在本节素表，且 \(\Delta\) 是它们的单位。若行矩阵的前 \(t\) 行可逆，将该方阵的逆作用于每个二值右端，即枚举出全部 \(2^t\) 个候选向量。后续各行仅保留满足 (22) 的向量。选择不同本原根只对各自一行同乘非零数。

* \(p=1093\) 时素表为 \(3,5,7,13,29,43,53,79,157,547\)。可逆方阵取 \(q=4373,17489,43721,76511,89627,135533,168323,181439,207671,286367\)；再加 \(306041\) 一行，\(1024\) 个向量只余零。
* \(p=3511\) 时素表为 \(3,7,11,19,31,79,131,271,1171\)。可逆方阵取 \(q=35111,77243,161507,245771,266837,372167,477497,561761,603893\)；在 \(667091\) 一行余 \(2\) 个向量，加入 \(793487\) 后只余零。

每行的非相邻条件都可遍历 \(k\) 个元素检验，系数只用模素数幂运算。因 \(\Delta>0\)，零向量与表外假设合起来即证 (21)。特别地，对野深最小的假设反例，这同样排除“\(\Delta\) 非幂且非倍重数只在上述小素”的分支；(21) 对任意野深成立。它没有迫使 \(\Phi_p(X,Y)/p\) 和 \(p(X-Y)\) 同为 \(p\) 次幂，而这是原有严格下降所需的条件。[完整有限矩阵复算](verify_true_cofactor_external_binary_support.py) · [野深严格下降的两个条件，式 (9)](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

## 11. 两个固定指数的每个原点都须有 Bernoulli 分母外的非倍重数【本稿推导】

令 \(U=-4mv/(m-v)^2\)，取有理数赋值，包括分母的负重数。对 \(p=1093,3511\)，原第二情形必有一颗
\[
   s\nmid\operatorname{den}(B_{p-1}),\qquad
                 (v_s(\Delta),v_s(U))\notin p\mathbf Z^2.             \tag{23}
\]
此结论同时适用于奇、偶 \(c\)。也可把 \(U\) 换成原整数 \(\kappa^2Vmv\)，因为 \(\Delta U=-\kappa^2Vmv\)。若 \(\Delta\) 本身为 \(p\) 次幂，就有这样的 \(s\) 在 \(m,v,V\) 三件中恰有一件的重数不被 \(p\) 整除。事实上 \((m,v)=1\)，且 \(s\mid mv\) 时 \(s\nmid H_-\)，从而 \(p\mid v_s(V)\)。在 \(s\mid V,\ p\nmid v_s(V)\) 的情形，还得到 \(s\mid H_-\)，有规范根 \(\alpha_s^p=2\)。若再有 \(s\nmid p-1\)，(17) 的首项给 \(p\alpha_s(\alpha_s-1)=1\bmod s\)，因为 \(s\nmid 2p\)，且 \(t\equiv0,\ z\ne0\bmod s\)。这里 \(s\) 与 \(X,Y\) 互素来自 \(s\mid\Delta\)。

反设 (23) 失败。由 (21) 与 \((\Delta,2p)=1\)，\(\Delta\) 是 \(p\) 次幂。故下面每一颗通过 (22) 前强制条件的 \(q\) 都整除 \(D\)，因为 \(q\mid AB\) 会给 \(\lambda_q(\Delta)=\lambda_q(K_0)\ne0\)。在 \(q\mid D\)，(18) 或 \(\varepsilon=-v/m\ne1\) 直接给
\[
 \lambda_q(U)\in\mathcal S_q=
 \left\{\lambda_q\!\left(\frac{4\varepsilon}{(1+\varepsilon)^2}\right):
                \varepsilon\in\mu_p(\mathbf F_q),\ \varepsilon\ne1\right\}.          \tag{24}
\]
各处的 \(\varepsilon\) 容许独立任取。本证只使用实际 \(q\mid n\) 的初等条件与互补范数等式。[强制的原分母素，§6](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

还要限制这些表内素在 \(U\) 的可能重数。\(v_p(U)=0\)，因为 \(p\mid c,\ m\equiv-v\ne0\bmod p\)。对上节两份完整的奇素表直接逐个算得 \(\ell^{p-1}\ne1\bmod p^2\)，四端点引理给 \(\ell\nmid ab\)，从而 \(\ell\nmid mv\)。当 \(\ell\nmid m-v\) 时 \(v_\ell(U)=0\)；当 \(\ell\mid m-v\) 时必有 \(\ell\nmid c\)，否则由 \(a=b\bmod\ell\) 及费马方程得 \(\ell\mid a,b,c\)。所以 (17) 适用，且由于 \(\Delta=H_-^2V\) 成幂，\(v_\ell(U)\equiv v_\ell(V)\bmod p\)。其结果是

* 若 \(\ell\nmid (p-1)(2p-1)\)，则 \(v_\ell(U)\equiv0\bmod p\)。
* 若 \(\ell\mid p-1\)，则 \(v_\ell(U)\bmod p\) 只能是 \(0,v_\ell(p-1)\)。

由此在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 中，(23) 的反设将 \(U\) 限制在以下完整的有限表，负号对奇 \(p\) 无影响：
\[
 \begin{array}{ll}
 p=1093:&[U]=[2^A5^B3^{b_3}7^{b_7}13^{b_{13}}],\\
 p=3511:&[U]=[2^A7^B3^{3b_3}].
 \end{array}
\]
其中 \(A,B\in\mathbf F_p,\ b_\ell\in\{0,1\}\)。指数 2 的读数留为任意，没有预设 \(c\) 的奇偶性。每一行 (24) 把候选中的指数代入同一条线性式，再查其是否属于明确的集合 \(\mathcal S_q\)。

对 \(1093\)，先用 §10 的 \(11\) 行，余 \(454\) 个候选。依次加入 \(332273,365063,378179,384737,437201,443759,463433,502781\)，候选数为 \(174,73,35,15,9,3,1,0\)。对 \(3511\)，先用 §10 的 \(11\) 行，余 \(981\) 个候选。再加入 \(919883,940949,1109477,1193741,1256939,1341203,1572929\)，余 \(370,157,62,29,14,2,0\)。这证明 (23)。精确计算逐行遍历全部非平凡根以形成 (24)，并对所有 \(A,B\) 及二值位穷尽检验，另用逐对扫描对照了每一行的计数。本节没有使用这两个指数费马大定理的既有证明。[两组秩、全部相位及最终空集的复算](verify_true_cofactor_external_binary_support.py)

## 12. 临界素 \(\ell\mid2p-1\) 的精确重数【本稿推导】

沿用 §8，令 \(\ell\) 是满足 \(\ell-1\mid p-1,\ \ell\mid2p-1\) 的奇素。先考虑 \(\ell\mid a-b,\ \ell\nmid c\)。令 \(d=v_\ell(t)=v_\ell(a-b)>0\)，取唯一的 \(\alpha\in\mathbf Z_\ell^\times\) 满足 \(\alpha^p=2\)，并写 \(z_*=(\alpha-1)/2\)。定义 \(J(W)=\sum_{j\ge0} C_j W^j\in\mathbf Z_\ell[W]\) 为以下偶多项式除以 \(t^2\)：
\[
 t^2J(t^2)=(1+z_*E(t))^p-(1+z_*O(t))^p-(1-z_*O(t))^p .
                                                                    \tag{25}
\]
于是
\[
 v_\ell(V)=v_\ell(J(t^2)),\qquad
 C_0={2p^2(p-1)z_*\over\alpha}\big(1-p\alpha(\alpha-1)\big).
                                                                    \tag{26}
\]
证明是把 (17) 的方程看作 \(z\) 的方程，在 \(z=z_*\) 与实际 \(z=x^p/L\) 处取差。两者剩余均为 \(1/2\)，方程对 \(z\) 的导数剩余为 \(2p\alpha^{p-1}\ne0\)（取 (25) 的符号）。\(2-(1+2z)^p\) 在 \(z_*\) 亦为单零点，故两个差的赋值相同；除去 \(t^2\) 即得。式 (26) 只用一个固定的 \(\ell\) 进数，不用逐点提升整条费马曲线。令 \(\nu=v_\ell(1-p\alpha(\alpha-1))\)，则 \(\nu\) 有限，因为 \(X^p-2\) 在 \(\mathbf Q\) 不可约，不会与 \(pX(X-1)-1\) 有公共根。临界条件给 \(v_\ell(C_0)=\nu\ge1\)。当 \(2d>\nu\) 时总有 \(v_\ell(V)=\nu\)。

特别地，\((p,\ell)=(1093,5),(3511,7)\) 的 \(\alpha\) 分别为 \(122\bmod125,\ 170\bmod343\)，两者均有 \(\nu=1\)。所以 \(v_\ell(V)=1\)，与 \(d\) 无关。在 §11 对分母外两类同时消失的反设下，原来任取的 \(B\in\mathbf F_p\) 实际也只能取 \(0,1\)。用同一份 \(q\) 的顺序在 (24) 筛这个较小候选集，\(1093\) 在前 \(11\) 行已为空，\(3511\) 在前 \(13\) 行为空。这保留了 §11 任意奇偶性的结论。

### 12.1 指数 \(p\equiv5\bmod9\) 的三进分类

以下取 \(\ell=3,\ 3\nmid abc\)，故 \(d=v_3(a-b)\ge1\)。仍记 \(\nu=v_3(1-p\alpha(\alpha-1))\)。对 \(p\equiv5\bmod9\)：

* 若 \(p\not\equiv158\bmod729\)，则 \(v_3(V)=\nu\in\{2,3,4,5\}\)，对每个 \(d\) 均成立。
* 若 \(p\equiv158\bmod729\)，则 \(\nu\ge6\)。当 \(\nu\ne2d+4\) 时，\(v_3(V)=\min(\nu,2d+4)\)。相等时，置 \(w=(t/3^d)^2\in1+3\mathbf Z_3\)，\(H_d(w)=3^{-\nu}J(3^{2d}w)\)。总有 \(v_3(V)=\nu+v_3(H_d(w))\)，其可能的消去由下面的一次根或二次中心完全决定。

先给系数的有限证明。对 \(k=1,\ldots,6\)，\(\nu\ge k\) 等价于 \(p\bmod3^k\) 依次等于 \(2,5,23,77,158,158\)。确实，若两个奇指数 \(p,p'\) 为 \(3\) 进单位并且同余模 \(3^k\)，则因 \(\mathbf Z/3^{k+1}\mathbf Z\) 的单位群阶为 \(2\cdot3^k\)，它们开出的 \(2\) 的根同余模 \(3^{k+1}\)。所以 \(1-p\alpha(\alpha-1)\) 在三个提升类中恰有一个再多一个 3，直接对上列代表取模即可确定它。为说明手算和复算所需的系数，可以在 (25) 中先取 \(E=2+2\sum_{i>0}\binom p{2i}t^{2i}\)，\(O=2\sum_{i\ge0}\binom p{2i+1}t^{2i+1}\)，用
\[
 (1+z_*E)^p=2\sum_{k=0}^p\binom pk\big(z_*(E-2)/\alpha\big)^k,\qquad
 (1+z_*O)^p+(1-z_*O)^p=2\sum_{k\ {\rm 偶}}\binom pk(z_*O)^k.       \tag{27}
\]
对第 \(r=2,3,4,5\) 行 \(\nu\ge r\) 的代表，(27) 到八次的截断给
\[
       C_1\equiv0\bmod3^{\,r-1},\qquad C_2\equiv0\bmod3^{\max(0,r-3)} .
\]
可依次用 \(p=5,23,77,401\) 作奇整数代表。在 \(\nu\ge6\) 类用 \(887\) 作代表，算得
\[
        C_1\equiv81\bmod243,\quad C_2\equiv9\bmod27,\quad C_3\equiv0\bmod3 .
                                                                    \tag{28}
\]
这些是整类证书：计算 \(C_j\bmod3^n\) 只用到 \(\alpha\bmod3^n\) 及 \(k\le2j+2\) 的 \(\binom pk\bmod3^n\)；后者由 \(p\bmod3^{n+v_3((2j+2)!)}\) 决定。所写的代表都满足相应精度。因 \(v_3(t)\ge1\)，在 \(\nu\le5\) 时除 \(C_0\) 外的项赋值均严格大于 \(\nu\)。在 (28) 的情形，\(J(3^{2d}w)-C_0\) 恰有 \(2d+4\) 个 3：若 \(d\ge2\)，除以 \(3^{2d+4}\) 的剩余为 \(w\)；若 \(d=1\)，剩余为 \(w+w^2=2\bmod3\)。这证明前述两个不碰撞公式。

若 \(\nu=2d+4,\ d\ge2\)，写 \(c_0=C_0/3^\nu\bmod3\)。有 \(H_d(w)\equiv c_0+w\bmod3\)。如果 \(c_0=1\)，则 \(v_3(V)=\nu\)；若 \(c_0=2\)，在 \(1+3\mathbf Z_3\) 有唯一单根 \(w_0\)，且
\[
                    v_3(V)=\nu+v_3(w-w_0).                            \tag{29}
\]
式 (29) 来自单位导数和多项式取差。所有 \(w\in1+3\mathbf Z_3\) 都有该盘中的平方根。

若 \(d=1,\ \nu=6\)，则 \(H_1(w)\equiv c_0+w+w^2\bmod3\)。\(c_0=2\) 时 \(v_3(V)=6\)。\(c_0=1\) 时 \(H_1'\) 在盘 \(1+3\mathbf Z_3\) 有唯一单根 \(w_*\)，\(b_*=H_1''(w_*)/2\equiv1\bmod3\)。设 \(a_*=H_1(w_*)\)，则在该盘有精确的局部坐标 \(\xi\in3\mathbf Z_3\)，使
\[
      H_1(w)=a_*+b_*\xi^2,\qquad
      \xi=(w-w_*)\sqrt{\frac{H_1(w)-a_*}{b_*(w-w_*)^2}} .           \tag{30}
\]
根号内在 \(w_*\) 用连续值 \(1\)，整盘上取 \(1\bmod3\) 的平方根。这个换元在盘上是双射并保持距离。具体地，以 \(w-w_*=3y\) 展开，商为 \(1+3yP(3y)\)，\(P\) 的系数三进整；\(\xi/3=y+3f(y)\)，其中 \(f\) 为整系数收敛幂级数，故逐位提升给双射。因而 (30) 也是精确的重数判据：\(a_*\ne0\) 时两项赋值不同取较小者；相同且 \(-a_*/b_*\) 的首单位不是平方，仍取该值；若 \(-a_*/b_*=\lambda^2\)，则用 \(v_3(\xi-\lambda)+v_3(\xi+\lambda)\)。\(a_*=0\) 则直接取 \(2v_3(\xi)\)。所得值均须再加 \(6\)。

例如 \(p=887\)，有 \(\nu=6,\ c_0=1,\ w_*\equiv10\bmod27,\ a_*\equiv6\bmod9\)。故 \(d=1\) 时 \(v_3(V)=7\)，\(d\ge2\) 时为 \(6\)。\(p=5261\) 则有 \(\nu=6,\ c_0=1,\ w_*\equiv1\bmod27,\ v_3(a_*)=5\)；\(d=1\) 时重数只可能为 \(8,10,11\)，\(d\ge2\) 时为 \(6\)。因此这两个深例外以及所有 \(p\equiv5\bmod9,\ p\not\equiv158\bmod729\) 的原点，在 \(3\nmid abc\) 时都排除 \(V\) 为 \(p\) 次幂。若 \(\Delta\) 成幂，还须 \(2d+v_3(V)\equiv0\bmod p\)。

相对地，\(p=34421\) 有 \(\nu=8,\ c_0=2\)，在 \(d=2\) 属 (29) 的单根情形，三根方程在 \(\mathbf Q_3\) 的解可实现每个 \(v_3(V)\ge9\) 的有限值。此处的重数指 \((2-(1+2x^p/L)^p)/t^2\) 的赋值，与原整数点上的 \(v_3(V)\) 相同。确实任选 \(w\in1+3\mathbf Z_3\)，取 \(t=9\sqrt w\)，提升关于 \(z\) 的唯一单根并开 \(x^p=Lz\)，再置 \(m=1+t,v=1-t,n=-p/x\)。由三条线性根关系反解 \(a,b,c\)，(25) 对应的原方程保证 \(a^p+b^p+c^p=0\)，三项模 3 均为单位。比如 \(t=18,9,90,396,333,2520\) 的重数依次为 \(9,10,11,12,13,14\)。这些是同一局部方程的解；(29) 也允许取重数 \(34421\)，故仅靠三处重数无法对每个指数完成非幂判定。[临界系数、局部整数与有限行的逐项核对](verify_true_cofactor_external_binary_support.py)
