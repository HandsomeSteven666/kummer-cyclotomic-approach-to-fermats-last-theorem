# 三条权一根式在有理尖点群与交替 Prym 簇上的取值

设 \(p\ge5\) 为素数，\(C:a^p+b^p+c^p=0\)，\(K=\mathbf Q(\zeta_p)\)，\(J=\operatorname{Jac}(C)\)。记三个有理尖点为 \(O_a,O_b,O_c\)，下标对应为零的坐标。Gras–Quême 的三条幂剩余公式有同一个全局参数。本稿证明这些根式给出 \(J(\mathbf Q)\) 到其有理尖点子群的一个显式收缩，并确定第三个字符在第一情形点上的值。该字符可用于检验三循环商上的一个有理除子是否被 \(p\) 整除。[Gras–Quême，定理 3.3、推论 3.6](https://doi.org/10.5802/pmb.a-146) · [三符号筛的归一化与有限证书，§7](FERMAT_PRIMITIVE_CYCLOTOMIC_MOMENTS_AT_PRIME_POWER_LEVELS.md)

## 1. 三个整体取值

取 \(\zeta=\zeta_p,\ \sigma_u(\zeta)=\zeta^u,\ E=\sum_{u=1}^{p-1}e_u\sigma_u,\ e_u\equiv-u^{-1}\bmod p\)。在 \(K(C)\) 上定义
\[
 \mathcal R(x)=\zeta^{-1}
       \prod_{u=1}^{p-1}\left(\frac{x-\zeta^u}{x-\zeta^{-u}}\right)^{e_u},
 \qquad (x_1,x_2,x_3)=(-a/c,-b/c,-a/b).
\]
其中 \(x_i\) 定义在 \(\mathbf Q\) 上。三条函数的除子都是 \(p\) 倍，因为每条线性因子在尖点处与 \(C\) 相切 \(p\) 次。其几何 Kummer 类线性无关。事实上，将任一函数的除子除以 \(p\)、模 \(p\) 记各尖点的系数，在该族的标号 \(u\) 下所得行是 \(-2u^{p-2}\)，在 \(u=0\) 取零，另两族为零。更换标号至多各自作可逆仿射变换。Rohrlich 的尖点群定理说明每条模 \(p\) 主关系在每族上都是次数至多二的多项式。由于 \(3\le p-2<p\)，三个函数的非零组合均不是常数乘一个 \(p\) 次幂。相同结论在每个好约化特征 \(\ell\ne p\) 成立，因为 \(J[p]\) 有好约化且几何特化单射。文献的 Heisenberg 层来自标签的一次权重，在此出现的是标签的逆数。[Rohrlich 原论文](https://doi.org/10.1007/BF01390104) · [Banerjee–Merel，定理 29 与命题 30](https://doi.org/10.4153/S0008414X24000476)

对次数零有理除子 \(D\)，在基变换 \(D_K\) 的各闭点上求函数值，取至 \(K\) 的域范数，按重数相乘。可移动 \(D\) 以避开函数的零极点，Weil 互反律及函数除子为 \(p\) 倍说明结果在 \(K^\times/K^{\times p}\) 内只依赖除子类。\(C\) 有有理尖点，故可这样处理每个 \(J(\mathbf Q)\) 元素。所得三个类都在 \(\langle[\zeta]\rangle\) 内，遂有同态
\[
                      \Psi:J(\mathbf Q)\longrightarrow \mathbf F_p^3,       \tag{1}
\]
三个数均表示 \([\zeta]\) 的指数。

具体地，有理基点使每个有理 Picard 类由 \(\mathbf Q\) 上的线丛 \(L\) 表出。取充分大的 \(m\)，则 \(L(mO_c)\) 和 \(\mathcal O(mO_c)\) 的截面都在全部尖点处生成纤维。对每个线丛，可在其有理截面空间中避开在任一尖点消失的有限个真线性子空间，因为 \(\mathbf Q\) 无限。两截面的零除子之差就是所需的有理代表。若需同时避开原函数的分子、分母，其几何支撑仍在这批尖点之内。

确实，在任意非野素上把闭点的齐次坐标本原化。若分子或分母 \(a+\zeta^u c\) 消失模此素，\(a,c\) 均为单位，相应 \(u\) 唯一，从 \(\prod_{j=0}^{p-1}(a+\zeta^j c)=-b^p\) 可见赋值是 \(p\) 的倍数；若 \(a,c\) 同时为非单位则费马方程使 \(b\) 亦非单位，与本原化矛盾。另两边同理。域范数保留这种整除性。三个类均有 Galois 权 \(\omega\)，因为 \(E\bmod p=e_\omega\) 且常数 \(\zeta\) 同权，而 \(D_K\) 为不变除子。唯一野素的赋值属于平凡权，所以亦为 \(p\) 倍。普通 \(p\) 类群的 \(\omega\) 分量为零，余下的负单位类由 \([\zeta]\) 生成。这就证明 (1)。在 \(K\) 上非零的取值开根给 \(K(\zeta_{p^2})\)，其在 \(\mathbf Q\) 上唯一 \(p\) 次子域即通常的第一实圆分层。[权一类群与单位的证明，§1](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

对任一条整体取值的非零代表 \(y\in K^\times\)，在唯一野素取 \(\varpi=\zeta-1,\ v(\varpi)=1,\ u=y\varpi^{-v(y)}\)。前段给 \(p\mid v(y)\)。若 \([y]=[\zeta]^h\)，则 \(u=\zeta^h b^p\)，其中 \(b\) 是野单位。因 \(b^{p-1}\in1+\varpi O_{K_p}\)，\(b^{p(p-1)}\equiv1\bmod\varpi^2\)，故从任意这样的除子代表可直接取出整数剩余
\[
             h\equiv\frac{u^{p-1}-1}{(p-1)\varpi}\pmod{\varpi}.
\]
更换代表只会乘以 \(p\) 次幂，对该式没有影响。这里先由整体权一伪单位确定取值线，再读其野处数字。

## 2. 有理尖点子群是直和因子【本稿推导】

三条函数在 \(x=0,1,\infty\) 处均为单位，分别取幂类 \([\zeta],0,-[\zeta]\)。这是因为 \(\sum ue_u=1\bmod p\)，且在 \(x=1\) 每个比值为 \(-\zeta^u\)。故三个尖点按 \(O_a,O_b,O_c\) 排列，其绝对取值向量为
\[
     c_a=(1,0,1),\qquad c_b=(0,1,-1),\qquad c_c=(-1,-1,0).
\]
在次数零除子上取这些向量的差。设
\[
    s=(-1,1,1),\qquad \lambda(v)=s\cdot v,\qquad
    P_{\rm std}(v)=v-\lambda(v)s/3,\qquad H=\ker\lambda.
\]
则 \(\Psi(O_a-O_c)=2c_a+c_b,\ \Psi(O_b-O_c)=c_a+2c_b\)。两向量在 \(H\) 中成基，因为相对于 \(c_a,c_b\) 的行列式为三。两尖点差各被 \(p\) 消去，可直接取各自切线方程之比。

令 \(\mathscr C\) 为 \(J(\overline{\mathbf Q})\) 中全部尖点差生成的子群。整个群被 \(p\) 消去，全部点定义在 \(K\)。因 \(p\nmid[K:\mathbf Q]\)，其不变部分由各尖点差的 Galois 平均生成。对每族以坐标为零的直线切出全族，将它与该族有理尖点的切线相比，知全族尖点之和线性等价于 \(pO_i\)。取 \(O_c\) 为基点，该族非有理尖点的轨道和 \(\sum_{j\ne0}[O_{i,j}-O_c]\) 因而等于 \(-[O_i-O_c]\)。故上面的两个尖点差生成整个 \(\mathscr C(\mathbf Q)\)，由其取值知
\[
  \Psi|_{\mathscr C(\mathbf Q)}:\mathscr C(\mathbf Q)\ \xrightarrow{\ \sim\ }\ H,
  \qquad
  r=(\Psi|_{\mathscr C(\mathbf Q)})^{-1}P_{\rm std}\Psi,\qquad
  J(\mathbf Q)=\mathscr C(\mathbf Q)\oplus\ker r.                    \tag{2}
\]
这是有理点阿贝尔群的分裂。第一因子为 \((\mathbf Z/p)^2\)。式 (2) 给出求两个尖点系数的方法而无需知道 Mordell–Weil 群的秩。

在三个取值坐标上，交换 \(a,b\) 的作用为 \((u,v,w)\mapsto(v,u,-w)\)，交换 \(b,c\) 的作用为 \((u,v,w)\mapsto(w,-v,u)\)。这来自 \(\mathcal R(x^{-1})\mathcal R(x)=1\)。两者均为带符号置换，均将 \(s\) 送到 \(-s\)，故 (2) 等变。\(H\) 是三尖点标准表示，\(\mathbf F_ps\) 是符号表示。特别，\(\lambda\Psi\) 是三行中唯一一条消去全部有理尖点差的非零线性组合，差一个非零标量。

## 3. 三种野轨道的精确维数【本稿推导】

设 \(P=(a:b:c)\) 是假想第一情形本原非零点，记 \(T=-a/c\bmod p\) 及 \(D_P=3[P]-[O_a]-[O_b]-[O_c]\)。三边的权一投影分别给 \(\Psi(D_P)=3v(T)\)，其中
\[
           v(T)=\left(\frac{1+T}{1-T},\frac{2-T}{T},1-2T\right).
\]
这里取的是整体幂类的指数，有限素处可观测的符号另乘当地的 \(\delta\)。点 \(P\) 的各因子对野素亦是单位，比较 \(\zeta-1\) 的一次项即给上述相位。[三符号及其一次项的直接推导，§7](FERMAT_PRIMITIVE_CYCLOTOMIC_MOMENTS_AT_PRIME_POWER_LEVELS.md)

两种投影分别满足
\[
 \lambda(v(T))=\frac{(T+1)(2T-1)(T-2)}{T(1-T)},\qquad
 P_{\rm std}(v(T))=0\ \Longleftrightarrow\ T^2-T+1=0.                 \tag{3}
\]
第二个等价式可由第三坐标等于第二坐标解出其二次式，再代回第一坐标验证。两种零点集在 \(p\ge5\) 时不交。标准表示绝对不可约；例如将它写成三坐标和为零的置换表示，换位差从任一个不恒定向量生成所有基向量之差。由于 \(6\) 可逆，交替投影可在置换群代数中实现。因此 \(D_P\) 的六个排列经 \(\Psi\) 后的张成维数为
\[
  \begin{cases}
   1 & T^2-T+1=0,\\
   2 & (T+1)(2T-1)(T-2)=0,\\
   3 & \text{其余第一情形剩余。}
  \end{cases}                                                        \tag{4}
\]
在第二行必须另有 \(2^{p-1}\equiv1\bmod p^2\)，例如 \(T=-1\) 代入 \(W_p\) 即得，另外两点由置换相同。第一行的根在 \(p\equiv1\bmod3\) 存在并属于 \(W_p\)，因为其六次单位根提升与其逆元之和恰为一。[野根集合与六次单位根，§4](ALL_CASE_REGULAR_TWISTS_AND_QUADRATIC_POINTS.md)

## 4. 三循环商上的算术条件

令 \(\pi:C\to X=C/A_3\)，\(\tau\) 是 \(X\) 上由换位诱导的对合，\(B=\operatorname{Prym}(X\to X/\langle\tau\rangle)\) 为范数核的恒等分支。三有理尖点在 \(X\) 上给同一有理点 \(O\)。设 \(\bar P=\pi(P)\)，定义 \(Z_P=[\bar P-\tau\bar P]=(1-\tau)[\bar P-O]\in B(\mathbf Q)\)。后一个包含来自 \(1-\tau\) 的像连通且在范数核内。对任一条非对角剩余 \(T\notin\{-1,2,1/2\}\)，有
\[
 \Lambda=\lambda\Psi\pi^*: B(\mathbf Q)\longrightarrow\mathbf F_p,\qquad
 \Lambda(Z_P)=6\frac{(T+1)(2T-1)(T-2)}{T(1-T)}\ne0.                 \tag{5}
\]
事实上 \(\pi^* Z_P=\sum_{\sigma\in S_3}\operatorname{sgn}(\sigma)[\sigma P]\)，而 \(\lambda\) 随奇置换取负。故 \(\Lambda\) 满射、\(Z_P\notin pB(\mathbf Q)\)。这还排除了 \(\pi^*Z_P\) 落在 \(pJ(\mathbf Q)+\mathscr C(\mathbf Q)\)。若能独立证明 \(\Lambda\) 在 \(B(\mathbf Q)\) 为零，第一情形只剩式 (4) 的对角轨道。仅知几何尖点关系无法证明此消失。

\(C\to X\) 有两个分歧点，均为由坐标三循环固定的三次单位根点，分歧指数三。\(X\) 的对合则有 \(p+1\) 个不动点，因为在 \(C\) 上指定换位固定一条直线上的 \(p\) 点及一个反不变射影点，其余两个换位给出这批点的三循环共轭；没有 \(S_3\) 共同不动点。Riemann–Hurwitz 因而给
\[
        g(X)=(p-1)(p-2)/6,\qquad
        g(X/\langle\tau\rangle)=(p-1)(p-5)/12,\qquad
        \dim B=(p^2-1)/12 .
\]
式 (5) 的判据落在这个确定的阿贝尔簇上。其取值是一个模 \(p\) 商，不能据此把 \(Z_P\) 的阶断为无限。已有针对六个排列点的秩下界使用了额外的算术论证。对 \(5\le p<500\) 的 93 个素数逐一求六行模 \(p\) 矩阵的秩，秩一、二、三的参数个数依次为 \(90,279,20976\)。这里遍历所有 \(T\ne0,1\)，未先筛去不满足 \(W_p\) 的剩余。[符号恒等式与有限域秩证书](verify_alternating_weight_one_retraction.py) · [既有排列点的秩结论](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)

## 5. 所有好素上雅可比群与 Prym 群的像

对每个 \(q\ne p\)，在 \(\mathbf F_q\) 的整个雅可比群上，三条根式的有限域评价满射到 \(\mathbf F_p^3\)。在整个 Prym 群上，交替评价满射到 \(\mathbf F_p\)。特别有
\[
  (\mathbf Z/p)^3\text{ 是 }J(\mathbf F_q)\text{ 的商},\qquad
  \mathbf Z/p\text{ 是 } B(\mathbf F_q)\text{ 的商}.                    \tag{6}
\]
这包括那些在曲线的实际有理点上连一个第一情形候选都不保留的小辅助素。

**证明。** 令 \(\alpha_i=[\operatorname{div}(\mathcal R(x_i))/p]\in J^\vee[p]\)，用雅可比的典范主极化作识别。由 §1，它们线性无关，绝对 Galois 群以模 \(p\) 圆分特征作用在每一条线上。故 \(U=\langle\alpha_1,\alpha_2,\alpha_3\rangle\simeq\mu_p^3\) 为 \(\mathbf Q\) 上的子群。取商映射 \(J^\vee\to J^\vee/U\) 的对偶，同源 \(\phi:J'\to J\) 的核为常值 \((\mathbf Z/p)^3\)。在 \(q\ne p\) 的良好整模型上，有限 étale 子群与同源皆可约化，几何秩不变。Lang 定理给 \(H^1(\mathbf F_q,J')=0\)，于是连接映射
\[
 J(\mathbf F_q)\longrightarrow H^1(\mathbf F_q,\ker\phi)
         =\operatorname{Hom}(\operatorname{Gal}(\overline{\mathbf F}_q/\mathbf F_q),
                    (\mathbf Z/p)^3)
\]
满射。以三个 \(\alpha_i\) 评 Weil 配对，这正是各自函数的除子评价。在 \(k=\mathbf F_{q^f}\) 中，评价后取 \((q^f-1)/p\) 次幂而读 \(\mu_p\) 系数；从 \(\mathbf F_q\) 限制到 \(k\) 将常值群的 Frobenius 读数同乘 \(f=\operatorname{ord}_p(q)\)，是可逆标量。乘函数以常数对次数零评价无影响。[Schaefer，§2 的同源下降与函数评价](https://wstein.org/misc/sagedays18_papers/schaefer-computing_a_Selmer_group_of_a_Jacobian_using_functions_on_the_curve.pdf) · [Lang 的有限域定理](https://wstein.org/papers/bib/Lang-Algebraic_Groups_Over_Finite_Fields.pdf)

在 \(B\) 上，令 \(\alpha=-\alpha_1+\alpha_2+\alpha_3\)。此类非零，随 \(S_3\) 取符号，故 \(\pi^*\pi_*\alpha=3\alpha\) 使 \(\pi_*\alpha\ne0\)。它是 \(J(X)^\vee[p]\) 的反不变类，限制在 \(B^\vee[p]\) 亦非零，因为限制核来自 \((J(X)/B)^\vee\)，对合在该商及其对偶上恒等，而 \(2\) 可逆。因此在 \(B^\vee\) 有一条对应的 \(\mu_p\)，对偶同源核为常值 \(\mathbf Z/p\)。\(B\) 在所有 \(q\ne p\) 好约化：它经 \(\pi^*\) 有限核映入 \(J\)，故其素于 \(q\) 的有理 Tate 模不分歧，由 Néron–Ogg–Shafarevich 判据即得。相同的有限域连接映射给出第二个满射。这说明若要从这些相位排除野参数，须保留原曲线点的像，或独立约束 \(B(\mathbf Q)\) 在 (5) 中的取值；把它放宽为整个 \(B(\mathbf F_q)\) 会失去这种区分。


## 6. 普通 Selmer 群与野处两个字符

令 \(\Gamma\) 为 \(\mathbf Q(\zeta_{p^2})\) 的唯一 \(p\) 次子域，记 \(\chi_\Gamma\in H^1(\mathbf Q,\mathbf F_p)\) 为其任一忠实字符。上节同源记为 \(\phi:J'\to J,\ \phi_B:B'\to B\)。对这类同源写 \(\mathrm{Sel}_\phi(J'/\mathbf Q)\) 表示 \(H^1(\mathbf Q,\ker\phi)\) 中属于各完备化连接映射之像的类。则
\[
 H\subseteq\mathrm{Sel}_\phi(J'/\mathbf Q)
     \subseteq\langle\chi_\Gamma\rangle^3,\qquad
 \mathrm{Sel}_{\phi_B}(B'/\mathbf Q)\subseteq\langle\chi_\Gamma\rangle.    \tag{7}
\]
左端 \(H\) 以三个 \(\chi_\Gamma\) 坐标识别。所有 \(q\ne p\) 的当地条件恰是不分歧：良好整模型的同源核有限 étale，Hensel 提升与 §5 的满射给全部不分歧类。无穷处对奇 \(p\) 平凡。Kronecker–Weber 定理说明对 \(\mathbf Q\) 的阶 \(p\) 字符，只在 \(p\) 处分歧的空间就是 \(\langle\chi_\Gamma\rangle\)。尖点差给第一式左端。

若存在非对角第一情形点，(5) 与 (2) 遂使两项 Selmer 群各达到上述上界，且
\[
       \Sha(J'/\mathbf Q)[\phi]=0,\qquad
       \Sha(B'/\mathbf Q)[\phi_B]=0.                                  \tag{8}
\]
这是因为相应正合列的左项为 \(J(\mathbf Q)/\phi J'(\mathbf Q)\) 及 \(B(\mathbf Q)/\phi_B B'(\mathbf Q)\)，其余项为 (8) 的核。非零的交替取值在 \(K\) 上开根给 \(K(\zeta_{p^2})\)，限制自 \(\mathbf Q\) 在 \(p\) 扭上单射；故给出一份真正的 \(\chi_\Gamma\)。若能独立证明 (8) 中某个核非零，即可排除非对角情形。下面说明只看其 Selmer 群通常仍能容许所需字符。[同源 Kummer 映射与 Selmer 正合列，Schaefer](https://wstein.org/misc/sagedays18_papers/schaefer-computing_a_Selmer_group_of_a_Jacobian_using_functions_on_the_curve.pdf)

**野处非分歧方向总能实现。** 取 \(t=p,\ w=(1-p^p)^{1/p}\in1+p^{p-1}\mathbf Z_p\)。该根由主单位的对数或 Hensel 提升取得。这是尖点 \(O_a\) 附近的一个 \(\mathbf Q_p\) 点 \(P_*\)。取 \(\varpi=\zeta-1,\ U_j=1+\varpi^j O_{K_p}\)。函数在零处的对数导数为
\[
       \frac{\mathcal R'(0)}{\mathcal R(0)}
       =\sum e_u(\zeta^u-\zeta^{-u})\equiv2\varpi\bmod\varpi^2 .
\]
在 \(0\) 的 Taylor 展开系数整；在 \(1\) 比较各线性因子最多损失一次 \(\varpi\)。因 \(v_p(w-1)=p-1\)，用 \(w\) 代 \(1\) 及用 \(-p/w\) 代 \(-p\) 的误差在 \(U_{p+1}\)。故三条根式在除子 \([P_*-O_a]\) 上的单位值模 \(U_{p+1}\) 为
\[
           (1+2p\varpi,\ 1,\ 1-2p\varpi).                             \tag{9}
\]
\(U_{p+1}\) 中各项都是当地 \(p\) 次幂，由对数给 \(U_2^p=U_{p+1}\)。\(U_p/U_{p+1}\) 的非零类开根得到唯一的不分歧 \(p\) 次扩张：对应 \(1+c\varpi^p\)，以 \(1+\varpi z\) 为根，模 \(\varpi\) 的方程是 \(z^p-z=\bar c\ne0\)，其中 \(p/\varpi^{p-1}=-1\bmod\varpi\)。因 \(K_p/\mathbf Q_p\) 的次数素于 \(p\) 且全分歧，它读出 \(\mathbf Q_p\) 上的不分歧字符。向量 \((1,0,-1)\) 在 \(H\) 与符号线的投影均非零，故其排列张成三维。由 (9)，\(\phi\) 当地像含三份独立的不分歧字符；取三循环商的反不变差则给 \(\phi_B\) 的一份，系数 \(6\lambda(1,0,-1)=-12\ne0\bmod p\)。

**一个野点与闭点迹。** \(\mathbf Q_p\) 的 \(H^1(\mathbf Q_p,\mathbf F_p)\) 为二维，由不分歧字符和分歧字符 \(\chi_\Gamma\) 张成，这也由局部互反律及 \(\mathbf Q_p^\times/\mathbf Q_p^{\times p}\) 的结构得出。它在 \(K_p\) 的 Kummer 值，下述一次数字在不分歧线上为零，在 \([\zeta]\) 上为一。若 \(W_p\) 有一个非对角的 \(T\)，任取提升 \(t\)，因 \((1-t^p)/(1-t)^p\in1+p^2\mathbf Z_p\)，可取 \(w\in\mathbf Q_p\) 解 \(t^p+w^p=1\)。对其反不变差的交替根式，模 \(\varpi^2\) 的一次数字为 \(6\lambda(v(T))\ne0\)。配合 (9)，\(\phi_B\) 在 \(p\) 的连接像为整个二维空间。对 \(\phi\)，尖点差另给 \(H\) 上两个分歧方向，因此全部六维均达到。(7) 中两上界此时均是等号。特别 \(p\equiv1\bmod3\) 时，可直接取两共轭的六次单位根 \(t,w=t^{-1}\)，在所选的 \(p\) 进嵌入使用其中一点。此处是当地 Jacobian 群中的加法，不能由此推出 (8)。

更一般，置
\[
        \mathcal L_p(X)=\sum_{j=1}^{p-1}X^j/j\in\mathbf F_p[X].
\]
取其一首一不可约因子 \(g\)，要求 \(g(0)g(1)\ne0\)，\(m=\deg g,\ T\) 为一根。在 \(\mathbf Q_p\) 的 \(m\) 次不分歧扩张中取 \(t\) 为任意提升。由于 \((t^p+(1-t)^p-1)/p=-\mathcal L_p(t)\bmod p\)，同样可取 \(w\)。交替除子 \([\pi(P)-\tau\pi(P)]\) 的域迹属于 \(B(\mathbf Q_p)\)，其对应根式在 \(K_p\) 中的 \(\varpi\) 一次数字为 \(6\operatorname{Tr}_{\mathbf F_{p^m}/\mathbf F_p}\lambda(v(T))\)。这是因为各共轭局部单位的约化均为一、一次数字相乘时相加，且 \(\varpi\) 被不分歧 Galois 群固定。由
\[
 \lambda(v(T))=1-2T+\frac2T-\frac2{1-T}
\]
得显式检验
\[
   \operatorname{Tr}\lambda(v(T))
       =m+2g_{m-1}-2\,g'(0)/g(0)-2\,g'(1)/g(1)\pmod p,              \tag{10}
\]
其中 \(g_{m-1}\) 是次高项系数。若该式非零，两同源在 \(p\) 的像仍然全满，(7) 中两上界亦仍为等号。对于 \(\phi\) 可直接取 \(P-O_a\) 的域迹；基尖点的贡献在交替读数中为零。不需要 \(m\) 与 \(p\) 互素。

例如 \(p=17,\ g=X^3-2X^2-X+1\) 给 (10) 为 \(14\)；\(p=107,\ g=X^2+10X+65\) 给 \(53\)。两者均有 \(W_p=\varnothing\)。所以即使原方程已在第一情形的野剩余上完全排除，这两个同源的 Selmer 群仍可全满。(8) 的断言仅在注明的整体点假设下得到。[两条不可约因子及商域中 Frobenius 迹的复算](verify_alternating_weight_one_retraction.py)


## 7. 对偶 Selmer 群在所有指数上消失【本稿推导】

令 \(\widehat\phi:J^\vee\to (J')^\vee\)、\(\widehat\phi_B:B^\vee\to (B')^\vee\) 为对偶同源，核分别是 \(\mu_p^3,\mu_p\)。对每个 \(p\ge5\)，有
\[
  \mathrm{Sel}_{\widehat\phi}(J^\vee/\mathbf Q)=
  \mathrm{Sel}_{\widehat\phi_B}(B^\vee/\mathbf Q)=0.                  \tag{11}
\]
所有非野素的良好整模型使对偶 Selmer 类不分歧，故其坐标在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 中都由 \([p]\) 生成：每个 \(q\ne p\) 的赋值为 \(p\) 倍，负号本身为 \(p\) 次幂。在 \(p\) 处，对偶同源的局部连接像与原同源的连接像在局部 Tate 配对下正交。对 \(\mathbf F_p\) 与 \(\mu_p\) 的配对，经局部互反就是将字符在该乘法类的 Artin 元上取值。均匀元 \(p\) 在未分歧 \(p\) 次扩张给 Frobenius，由 (9) 原同源已有每一坐标上的不分歧字符，故任何非零的 \([p]\) 向量都不能属于对偶 Selmer 群。这证明 (11)，无须假设 (10) 有非零迹。[一般同源的对偶局部条件与实际 Jacobian 计算，Fisher](https://www.dpmms.cam.ac.uk/~taf1000/papers/abl11.pdf)

因此 \(\widehat\phi\) 及 \(\widehat\phi_B\) 在有理点上满射，\(\Sha(J^\vee/\mathbf Q)[\widehat\phi]\) 与 \(\Sha(B^\vee/\mathbf Q)[\widehat\phi_B]\) 均为零。式 (8) 涉及反向同源的核，另需其自身的算术输入。

事实上两项**原同源**的问题可以合为一个。将评价坐标除以相应基的非零标量后，有
\[
 \dim\mathrm{Sel}_\phi(J'/\mathbf Q)=2+\dim\mathrm{Sel}_{\phi_B}(B'/\mathbf Q),
 \qquad \Sha(J'/\mathbf Q)[\phi]\simeq\Sha(B'/\mathbf Q)[\phi_B].       \tag{12}
\]
为证 (12)，在任一个完备化或在 \(\mathbf Q\)，将 \(D\in J\) 送到 \((1-\tau)\pi_*D\in B\)。其交替评价为 \(6\lambda(\Psi D)\)，因为 \(\pi^*\pi_*=\sum_{\sigma\in A_3}\sigma\)。反过来 \(Z\in B\) 的 \(\pi^*Z\) 的三个评价组成符号向量，因为它被 \(A_3\) 固定且在换位下取负。由此对局部连接像，取 \(\lambda\) 恰给 \(\phi_B\) 的连接像，后者乘 \(s/3\) 则回到 \(\phi\) 的像。这些等式来自各地连接映射的函子性，同样适用于非分歧字符，所用分母只有可逆的 \(2,3\)。在全局 Selmer 类上也成立。其余标准部分由有理尖点差完全实现，故取全局连接像的商时消去该部分，得到 (12)。两项原核同时为零或同时为一维。若右端非零，即使全部非野局部及野处同源检验均通过，第一情形仍只可能落在对角轨道。

