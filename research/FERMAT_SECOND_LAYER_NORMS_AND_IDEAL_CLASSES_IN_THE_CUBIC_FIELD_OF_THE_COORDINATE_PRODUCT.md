# 在三个坐标乘积的同一纯三次域中，把第二层理想类送回原 \(V\)

设 \(p\ge5\) 为素数，\(\sum a_i^p=0\) 为本原非零整数点。各坐标带符号，彼此互素。写
\[
 n=a_1a_2a_3,\quad y=\sqrt[3]{n}\in\mathbf R,\quad F=\mathbf Q(y),
 \qquad A_i=a_i^2,\quad B_i=a_ja_k,\quad V=A_i^p-B_i^p>0 .
\]
由费马方程，\(V=a_i^{2p}+a_i^p a_j^p+a_j^{2p}\) 与轴无关，且与 \(n\) 互素。若 \(n\) 是有理立方，各 \(a_i\) 由互素性均为带符号的整数立方。于是三个非零整数的立方和为零，与经典的指数三定理矛盾。故 \(F\) 确为三次域，签名为 \((1,1)\)。这一步只引用指数三，其 Eisenstein 整数下降已有形式化证明。[Mathlib 的指数三证明](https://github.com/leanprover-community/mathlib4/blob/master/Mathlib/NumberTheory/FLT/Three.lean)

## 1. 三份原始圆分值的显式范数原像【本稿推导】

对 \(d\ge2\) 令 \(m=p^d,\ \phi=\varphi(m)\)，\(C_{i,d}^*=\Phi_m(A_i,B_i)\) 为完整的齐次圆分值。置 \(\alpha_{i,d}=\Phi_m(a_i,y)\)，\(\beta_i=a_i^p-y^p\)。在同一固定域 \(F\) 内有
\[
 \begin{aligned}
 N\alpha_{i,d}&=a_i^\phi C_{i,d}^*,&
 N\beta_i&=a_i^p V,\\
 N\!\left(\alpha_{i,d}/\beta_i^{\,\phi/p}\right)
    &=C_{i,d}^*/V^{\,\phi/p}. &&
 \end{aligned}                                                         \tag{1}
\]
事实上 \(y,\rho y,\rho^2y\) 遍历三个嵌入，其中 \(\rho^2+\rho+1=0\)。用 \(\Phi_m(X,Y)=\prod_{\xi}(X-\xi Y)\) 对本原 \(m\) 次单位根取积，升三次幂置换这些 \(\xi\)，遂得 \(N\alpha_{i,d}=\Phi_m(a_i^3,n)\)。对 \(\beta_i\) 同理，因为 \(3\nmid p\)，得 \(a_i^{3p}-n^p=a_i^pV\)。这也验证了负坐标的符号。特别，每一层三个整数的全部两两比值均有式 (1) 给出的**实际元素范数**原像，去掉三轴共同的野因子后仍成立。另由 \(N(\beta_i/\beta_j)=(a_i/a_j)^p\) 及 \(N(a_i/a_j)=(a_i/a_j)^3\)，用 \(\gcd(p,3)=1\) 得原坐标比本身也都是 \(F\) 的元素范数。

## 2. 同一普通理想类的两组指定代表【本稿推导】

在 \(F\) 的整数环中定义唯一的整理想 \(\mathfrak a_i\) 使 \(\mathfrak a_i^3=(a_i)\)。对每颗 \(\ell\mid a_i\) 及 \(\mathfrak l\mid\ell\)，由 \(y^3=n\) 和另两坐标为单位，\(v_{\mathfrak l}(a_i)=3v_{\mathfrak l}(y)\)，故存在且唯一。于是 \(N\mathfrak a_i=|a_i|,\ \prod_i\mathfrak a_i=(y)\)。定义
\[
 \mathfrak v_i=(\beta_i)\mathfrak a_i^{-p},\qquad
 \mathfrak c_{i,d}=(\alpha_{i,d})\mathfrak a_i^{-\phi}.
\]
两者均为整理想。在 \(\ell\mid a_i\) 处，\(0<v_{\mathfrak l}(y)<v_{\mathfrak l}(a_i)\)，故 \(\beta_i\) 的低赋值项为 \(-y^p\)，\(\alpha_{i,d}\) 的低赋值项为 \(y^\phi\)，恰好去掉上述分母。其他处的整性来自定义。在普通理想类群中有
\[
 \begin{array}{c|c|c}
   &\text{绝对理想范数}&\text{理想类}\\ \hline
 \mathfrak v_i& V &-p[\mathfrak a_i]\\
 \mathfrak c_{i,d}& C_{i,d}^* &-\phi[\mathfrak a_i]
                                  =(\phi/p)[\mathfrak v_i].
 \end{array}                                                           \tag{2}
\]
特别，\(d=2,\ p\equiv2\bmod3\) 时，\(\mathfrak v_i\) 与 \(\mathfrak c_{i,2}\) 代表同一类。其有理支撑完全不交：\(p\nmid V\)，否则在三个坐标均为模 \(p\) 单位时 \(a_j^p/a_i^p\) 将为非平凡三次单位根，而有一个坐标为零时 \(p\nmid V\) 本即成立。其余 \(q\mid V\) 满足 \((B_i/A_i)^p=1\bmod q\)，而 \(q\mid C_{i,2}^*\) 必有 \(\operatorname{ord}_q(B_i/A_i)=p^2\)。对 \(p\equiv1\bmod3\)，全部 \(\phi\) 被三整除，三份 \(\mathfrak c_{i,d}\) 都有显式整生成元 \(\alpha_{i,d}/a_i^{\phi/3}\)，其元素范数为 \(C_{i,d}^*\)。在其他分支如要单独去掉 \(p\mid V\) 的野因子，应同时从完整理想中除去相应的 \(p\) 上素。式 (1) 的比值无需此调整。

对 \(q\mid C_{i,d}^*,\ q\ne p\)，还能逐素确定 \(\mathfrak c_{i,d}\)。此时 \(q\equiv1\bmod p^d,\ q\nmid3n\)。令 \(\eta\) 为 \(\mathbf F_q\) 中使 \(\eta^3=B_i/A_i\bmod q\) 的唯一 \(p^d\) 次单位根，则 \(\eta\) 是本原根。该 \(q\) 只贡献由
\[
                    y\equiv a_i\eta\bmod\mathfrak q
\]
选出的度一素 \(\mathfrak q\)，重数恰为 \(v_q(C_{i,d}^*)\)。确实 \(q\) 不整除 \(T^3-n\) 的判别式，故可按其模 \(q\) 因子分解；能使 \(\Phi_m(a_i,y)=0\) 的根必须令 \(y/a_i\) 为本原 \(m\) 次单位根，因 \(3\nmid m\) 其选择唯一。范数给精确重数。因此 (2) 直接指定了来自实际第二层的素理想。三份 \(\mathfrak c_{i,d}\) 的乘积为主理想，单由 \(\prod\mathfrak a_i=(y)\) 得到。这里的类均源自 \([\mathfrak a_i]\)。

## 3. 何时这些类必非零【本稿推导】

令 \(k\) 是三个坐标中非有理立方的个数。则
\[
     \dim_{\mathbf F_3}\langle[\mathfrak a_i]\rangle\ge k-2.           \tag{3}
\]
证明取 \(W=\langle[a_i]\rangle\subset\mathbf Q^\times/\mathbf Q^{\times3}\)；由支撑互不相交，其维数为 \(k\)。进入 \(F^\times/F^{\times3}\) 的核恰为 \(\langle[n]\rangle\)。可在 \(\mathbf Q(\rho)\) 上验证：二次基变换在有理立方类上单射，而加入 \(y\) 的 Kummer 核由 \(n\) 生成。若一组 \(\mathfrak a_i\) 的乘积为主理想，相应有理数在 \(F\) 中等于一个单位乘立方。由 Dirichlet 单位定理，签名 \((1,1)\) 的 \(F\) 仅有一维单位模立方，扭元 \(\pm1\) 已为立方。因此 \(\dim W=k\) 中至多两维落入主理想关系，得 (3)。若三个坐标都非立方且 \(p\equiv2\bmod3\)，至少一轴在 (2) 的两个互素支撑上给出同一非零普通三挠类。

有一个只看原坐标素的更强判别。称有理素 \(\ell\ne3\) 检测到非立方，若对某个 \(i\) 有 \(3\nmid v_\ell(a_i)\)，且另一个坐标 \(a_j\) 在 \(\mathbf F_\ell^\times\) 非立方。对任意带符号指数 \(u_i\) 有
\[
 \prod_i a_i^{u_i}\in N_{F/\mathbf Q}F^\times
 \quad\Longleftrightarrow\quad
 \big(\text{不存在检测素}\big)\quad\text{或}\quad \sum_i u_i=0\bmod3 .
                                                                         \tag{4}
\]
为证置 \(K=\mathbf Q(\rho)\) 及 \(L=K(y)\)。对 \(\ell\ne3\) 若 \(3\mid v_\ell(n)\)，\(L/K\) 在其上方至多不分歧，而所测有理数的赋值为三倍，故当地为范数。若 \(3\nmid v_\ell(a_i)\)，则 \(L/K\) 在该处全分歧；除去已知范数 \(n^{u_i}\) 后只须检验单位的剩余是否为立方。本原费马关系使 \((-a_j/a_k)^p=1\bmod\ell\)，故两单位 \(a_j,a_k\) 的剩余立方类相同。留下的单位类正为 \((u_j+u_k-2u_i)[a_j]=(\sum u_h)[a_j]\)。在 \(\ell\equiv2\bmod3\) 的有理剩余域各单位本是立方，在 \(\ell\equiv1\bmod3\) 的两颗上素则都用有理剩余域。唯一的三上素由共轭固定；两个参数均有理，三次 Hilbert 符号因此等于自身的逆，必为一。无穷处为复处。循环 Hasse 范数定理给出 \(L/K\) 的整体判据。再取二次范数可知所测有理数的平方为 \(F/\mathbf Q\) 范数，其立方由有理数自身提供，两者相除即得所测有理数。反向由基变换立即得到。[循环范数定理与局部 Hilbert 符号，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

若存在检测素，则三个 \(a_i\) 各自都不是整体元素范数；\(-1\) 是三次范数，所以三份 \(\mathfrak a_i\) 都非主。特别对 \(p\equiv2\bmod3\)，(2) 在三条轴上分别把非零三挠类送回原 \(V\)，而在全部 \(d\ge2\) 有 \([\mathfrak c_{i,d}]=(-1)^{d-2}[\mathfrak v_i]\)。各层可指出一颗**实际的非主度一素**。固定检测素 \(\ell\)；(4) 的逐素证明使三个 \(a_i\) 都在这个完成上非范数。由 (1)，对每条轴，\(C_{i,d}^*\) 是 \(\ell\) 处单位，其剩余非立方，因为 \(3\nmid\phi\)。所以存在
\[
 q\mid C_{i,d}^*,\qquad q\equiv1\bmod p^d,\qquad
 3\nmid v_q(C_{i,d}^*),\qquad q\notin\mathbf F_\ell^{\times3}\bmod\ell.
\]
最后一个条件使 \(q\) 不是 \(F/\mathbf Q\) 的元素范数。由 §2 选出的度一素理想在理想范数诱导的 \(\mathrm{Cl}(F)\to\mathbf Q^\times/N(F^\times)\) 中像非零。该目标被三消去，因此这颗素理想的普通类阶被三整除。固定轴上来自各 \(d\) 的见证素互异，因为对应的剩余阶各不相同。

更一般，(1)、(4) 决定每个完整 \(C_{i,d}^*\) 的元素范数类为 \(-\phi[a_i]\)。用普通零和三元组 \((2,5,-7)\) 作代数复算，\(F=\mathbf Q(\sqrt[3]{-70})\)，\(7\) 处的 \(2\) 是非立方；第二层 \(p=5\) 的三份圆分值分别有一颗只整除本轴的一重素 \(23251,101,1151\)，从而模五独立。三颗素上的指定立方根分别是 \(103,80,97\)，且三素模七均非立方，故对应的三颗度一素理想均非主。此例检验范数与定标算法，原 \(p\) 次费马点的假设只在上述定理中使用。三份圆分值模 \(p\) 独立本身没有与三挠的结论发生矛盾。[三次域行列式范数及多项式恒等式复算](verify_second_layer_coordinate_cubic_norms.py)
