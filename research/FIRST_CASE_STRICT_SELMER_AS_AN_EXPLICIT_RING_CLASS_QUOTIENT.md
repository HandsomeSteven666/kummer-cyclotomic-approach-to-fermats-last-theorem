# 一个显式导子外理想决定费马商的严格二 Selmer 群

设 \(p\ge11\) 是底二 Wieferich 素数，\(\alpha^p=2,\ L=\mathbf Q(\alpha),\ O=\mathcal O_L,\ R=\mathbf Z[\alpha]\)。记 \(J\) 为 \(y^2=1+4x^p\) 的 Jacobian，\(S\) 为它的二 Selmer 群中在二处局部化为零的子群。以下构造不涉及假想费马坐标。所有实位在所用类域中分裂，类群一律取普通类群。[二次下降及严格群的局部条件，§4.1](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md) · [整序及其导子，§5](FERMAT_DIAGONALITY_OF_THE_THREE_QUADRATIC_ARTIN_CHARACTERS.md)

## 1. 导子外理想

取 \(\alpha_0\in\mathbf Q_p,\ \alpha_0^p=2\)。取 \(\pi=1-\zeta_p\)，把 \(L\) 的两个 \(p\) 进完备化按 \(\alpha\mapsto\alpha_0,\alpha_0\zeta_p\) 识别为 \(\mathbf Q_p,\mathbf Q_p(\zeta_p)\)。对应的素为 \(\mathfrak p_0,\mathfrak p_1\)，导子为 \(\mathfrak f=\mathfrak p_0\mathfrak p_1\)。令
\[
 X=\frac{(\alpha-2)^{p-1}}p,\qquad
 w=\alpha-2+(1+X)^2,\qquad
 \mathfrak j=(w)\mathfrak p_1^{-1}.
 \tag{1}
\]
在 \(\mathfrak p_0\)，因 \(\alpha_0=2\bmod p\)，\(X\) 有正赋值。在 \(\mathfrak p_1\)，\((\alpha-2)/\pi=-2\bmod\pi\)，且
\[
 p/\pi^{p-1}=\prod_{i=1}^{p-1}(1-\zeta_p^i)/(1-\zeta_p)
                  \equiv(p-1)!\equiv-1\bmod\pi.
\]
故 \(X\) 在这里是剩余为 \(-1\) 的单位。\(X\) 在其余有限素亦整，从而 \(w\in O\)，且 \(w_0=1\bmod\mathfrak p_0,\ w_1/\pi=-2\bmod\mathfrak p_1\)。这证明 \(\mathfrak j\) 是与 \(\mathfrak f\) 互素的整理想，以收缩视作 \(R\) 中的可逆理想。任何满足这两项相同剩余条件的 \(w'\) 给出同一个环理想类，因为 \(w'/w\) 在两素的剩余都是一。原来选的本原 \(\zeta_p\) 若改为 \(\zeta_p^h\)，两个识别及素元一同共轭，不改变 (1)。

## 2. 环类字符的最后一个局部条件

有自然同构
\[
        S\simeq\mathrm{Hom}\bigl(\operatorname{Pic}(R)/
                         \langle[\mathfrak j]\rangle,\mathbf F_2\bigr).
 \tag{2}
\]
为证，将一个环类二次字符写成 \(L(\sqrt\beta)/L\)。其在导子外均非分歧，并在唯一实位分裂。在唯一二上素也分裂，因为该素与导子互素且由 \(\alpha\in R\) 生成。在 \(p\) 处，导子核是 \(\mathbf F_p^\times\) 的商，故字符要么两处分歧，要么两处皆非分歧。分歧时在两处单位上均读 Legendre 符号，此时 \(\beta\) 两处的赋值均奇；非分歧时二者均偶。其余有限素处赋值也均偶。因此 \(N_{L/\mathbf Q}\beta\) 的全部有理赋值均偶，且为正，故为平方。经标准奇次超椭圆二次下降，这正给出 \(H^1(\mathbf Q,J[2])\) 的一个类。

除 \(p\) 以外，这个类已满足严格 Selmer 条件。二处根式为平方，实处为正，其余素是奇特征好约化位，J 的局部 Kummer 像等于非分歧上同调。若在 \(p\) 也非分歧，两处实际均分裂，这是 Hecke 定理的纯域推论，在 \(L\) 中也由绝对不同理想 \((\alpha)^{p-1}\mathfrak p_1^{p-2}\) 直接得到。于是它已属于 \(S\)。[Shnidman–Siad，定理 3.9](https://arxiv.org/pdf/2506.13749#page=11) · [严格局部条件与纯域不同理想](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

在两处皆分歧时，写第二处的根式平方类为 \(\pi u\)，其中 \(u\) 是单位。因 \(N(\pi)=p\)，而第二分量的单位范数模 \(p\) 是 \((p-1)\) 次幂，必为平方，范数平方迫使第一分量的平方类恰为 \(p\)。对这对根式 \((p,\pi u)\) 和 (1) 的 \(w\) 用二次 Hilbert 互反。第一处 \(w_0\) 为平方；第二处用奇剩余特征的驯公式，得到
\[
          (\pi u,w_1)_{\mathfrak p_1}
             = \left(\frac{(-1)u(-2)}p\right)
             = \left(\frac{2\bar u}p\right).
\]
实处与二处为一，其他素的乘积是非分歧 Artin 字符在 \(\mathfrak j\) 上的值。因此分歧字符取值
\[
                \chi_\beta(\mathfrak j)= (2\bar u/p).                 \tag{3}
\]
非分歧字符在 \(\mathfrak j\) 恒为一，因为其普通理想类等于 \(-[\mathfrak p_1]\) 而后者可被二除。

现在比较 \(p\) 处实际的 Kummer 像。首一模型为 \(Y^2=X^p+2^{2p-2}\)，其有理局部根 \(r=-4\alpha_0^{-2}\equiv-1\bmod p\)，在另一分量标记的根为 \(r\zeta_p^{-2}\)。有限分歧点恰有两个轨道，故 \(J(\mathbf Q_p)[2]\) 及 \(J(\mathbf Q_p)/2\) 的维数均为一。分歧点根式在第一分量为 \(pr^{p-1}\)，在第二分量为 \(r(1-\zeta_p^{-2})\)。由于 \((1-\zeta_p^{-2})/\pi\equiv-2\)，非平凡局部线就在两分量取平方类 \((p,2\pi)\)。所以 \((p,\pi u)\) 落在此线上恰当 \((2\bar u/p)=1\)，由 (3) 即为所求条件。

反之，对 \(S\) 中的类，二次下降同样给出真实位为正、二处分裂、在 \(p\) 以外非分歧的二次字符。在 \(p\) 处其根式属于上述局部线，因而要么全分裂，要么其惯性在两处单位上的乘积为两剩余的 Legendre 符号之积。它在对角单位上为一，故降到 \(\operatorname{Pic}(R)\)，而 (3) 给其在 \(\mathfrak j\) 上为一。两个方向互逆，得到 (2)。

## 3. 可以排除的分支

记 \(r=r_2\mathrm{Cl}(L)\)，\(\delta=r_2\operatorname{Pic}(R)-r\in\{0,1\}\)，\(\kappa=[[\mathfrak j]\ne0\text{ 于 }\operatorname{Pic}(R)/2]\)。由 (2) 和普通字符全体包含于 \(S\)，有
\[
                  0\le\kappa\le\delta,\qquad
                  \dim S=r+\delta-\kappa.                           \tag{4}
\]
若假想第一情形有两个坐标 \(v=u\bmod p\)，该点的缺失轴给严格 Selmer 类，在 \(p\) 取非平凡分歧线；事实上其根式 \(s^2-\alpha^2uv\) 的两局部平方类正是 \((p,2\pi)\)。故重合分支同时要求 \(\delta=1,\ \kappa=0\)。特别地，(1) 的理想在普通类群中必可被二除，在环类群中不可被二除则排除**整个重合分支**。[缺失轴的局部平方类，§1](FIRST_CASE_COLLISION_QUADRATIC_TWISTS_AND_FIXED_NORM_TESTS.md)

对费马方程的任一情形，同时二次下降给 \(\dim S\ge d\)，其中 \(d\) 由 \(p\bmod3\) 及 \(\lfloor\log_2p\rfloor\) 确定。因此环类商 \(\operatorname{Pic}(R)/\langle[\mathfrak j]\rangle\) 的二秩小于 \(d\)，即排除该指数的两种情形。在 \(\kappa=1\) 分支，(4) 将所需普通二秩从 \(d-1\) 提高至 \(d\)。本公式的额外检验是在导子外可逆理想类群中进行；只从不同理想的普通平方类无法确定 \(\kappa\)。[同时二次下降，定理 (2)](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

还可用最大整环作等价检验。由 Hecke 定理有正元 \(\gamma\) 与素于 \(2p\) 的分式理想 \(A\)，使 \((\gamma)=\mathfrak p_1 A^2\)；可用弱逼近选择 \(A\) 的代表，以 \(-1\) 调整符号。若 \(\delta=1\)，取任一分歧环类字符，其局部根式仍为 \((p,\pi u)\)。写 \(\gamma_1=\pi g\)，因 \(N\gamma=p(N A)^2\)，第一处剩余必为平方。Hilbert 互反给 \((-\,\bar u\bar g/p)=1\)。于是
\[
          \delta=1\quad\Longrightarrow\quad
          \kappa=0\quad\Longleftrightarrow\quad(\bar g/p)=(-2/p).
\]
在该前提下这个符号与许可的 \(\gamma\) 无关，由于分歧字符在 (3) 上只由 \([\mathfrak j]\) 决定。尚未得到对所有危险指数的环类上界或 \(\kappa\) 统一取值。

## 4. 用圆分值及 Fermat 商的首位计算同一理想类

令 \(e=\mathrm{ord}_p2,\ c=v_p(2^{p-1}-1)\)，置
\[
     U=\Phi_e(2)/p^c,\qquad W=(2^{p-1}-1)/p^c,\qquad
     \mathfrak a=\prod_{r\mid U}(r,\alpha-2)^{v_r(U)}.
\]
取整数 \(\nu\) 为模 \(p\) 非平方，\(\eta=1+(1-\nu)X\) 在两素的剩余为 \(1,\nu\)。令 \(z\) 为导子外的 \(O\) 主理想 \((\eta)\) 在 \(\operatorname{Pic}(R)/2\) 中的类。任何分歧环类字符在 \(z\) 上取负，普通类群字符全取正，这由两素处的单位惯性立即得到。于是 \(\delta=1\) 时 \(z\) 是环类群模二映往普通类群模二的核的生成元，\(\delta=0\) 时 \(z=0\)。

在 \(\operatorname{Pic}(R)/2\) 中有
\[
          [\mathfrak j]=[\mathfrak a]+
                \left[\left(\frac{2(-1)^c W}{p}\right)=-1\right]z .   \tag{5}
\]
为证，取 \(\lambda=\Phi_e(\alpha)\)。由结式 \(N_{L/\mathbf Q}\lambda=\Phi_e(2)\)。对 \(r\mid U\)，共有根满足 \(\alpha^e=1,\ \alpha^p=2\)，故 \(\bar\alpha=2\)，即使 \(r\mid e\) 仍成立。在 \(r\nmid2p\) 处 \(T^p-2\) 可分，故 \((\lambda)\) 离开 \(p\) 的理想部分正是 \(\mathfrak a\)。在 \(\mathfrak p_1\) 处，\(p\nmid\Phi'_e(2)\)，有
\[
          \lambda_1/\pi\equiv -2\Phi'_e(2)\pmod\pi .
\]
其赋值是一，另一处赋值遂为 \(c-1\)；写 \(\lambda_0=p^{c-1}g_0\)，由 \(N\lambda=p^cU,\ N(\pi)=p\) 及剩余单位范数为一，得 \(\bar g_0=U\bmod p\)。

对分歧字符的局部根式 \((p,\pi u)\) 与 \(\lambda\) 应用互反律，得
\[
       \chi_\beta(\mathfrak a)
          =\left(\frac{2\bar u}p\right)
             \left(\frac{(-1)^{c-1}U\Phi'_e(2)}p\right).
\]
末个化简如下。写 \(m=(p-1)/e,\ P=(2^e-1)/\Phi_e(2)\)。多项式 \(T^e-1\) 在 \(2\bmod p\) 的导数给 \(P\Phi'_e(2)\equiv e/2\bmod p\)。又 \(W\equiv mPU\bmod p\) 且 \(em\equiv-1\bmod p\)，故 \(2U\Phi'_e(2)/(-W)\equiv1/(mP)^2\bmod p\)。取二次符号即得到 (5) 的修正项。普通字符在 \((\lambda)\) 的两个 \(p\) 上素、\(\mathfrak a,\mathfrak j,z\) 上均取正。各二次字符已区分类群模二的元素，故 (5) 成立。

特别地，当 \(\mathfrak a\) 的环理想类可被二除且 \((2(-1)^cW/p)=-1\) 时，整个坐标重合分支已排除。这包括 \(U\) 为整数平方这一无需类群计算的子情形。当该符号为负且重合确实发生时，\(\mathfrak a\) 必在非零核类 \(z\) 内；每个来自重合点的分歧字符必在 \(U\) 的某个奇重数因子的标记一次素上取负。

对 \(p=1093,3511\)，依次有 \((e,c,W\bmod p,U\bmod p)=(364,2,487,558),(1755,2,51,1962)\)，两者的修正符号均为负。\(p=1093\) 时 \(\mathfrak a\) 仅由三个一次素构成；已知其普通类为平方，(5) 要用环类来区分 \([\mathfrak a]=0\) 与 \(z\)。这些整数计算给出标记理想及其修正项，尚未计算这两个大次数整序的实际环类。[三个一次素及普通类的恒等式，§5](FIRST_CASE_PURE_CLASS_NORM_DECOMPOSITION_AND_THREE_CHARACTERS.md) · [局部符号、圆分值与整数复算](verify_strict_selmer_ring_class_quotient.py)

## 5. 无需计算类群的等价整数证书

下列两项等价。第一项是一条足以排除整个重合分支的判据。

* \(S=S_{\mathrm{nr}}\)，即 \(\delta=0\) 或 \(\kappa=1\)。
* 有 \(F\in\mathbf Z[T]\)，\(\deg F<p\)，以及模 \(p\) 为本原根的奇素数 \(q\)，使
  \[
         F(2)=0\bmod p,\qquad (F'(2)/p)=-1,\qquad
         \mathrm{Res}(T^p-2,F)=p^3q^2.                              \tag{6}
  \]

**证书为何有效。** 右端结式为 \(N F(\alpha)\)。因 \(F(2)=0\bmod p\)，且 \(F'(2)\) 为单位，在 \(\mathfrak p_1\) 处有
\[
        v_1(F(\alpha))=1,\qquad F(\alpha)/\pi\equiv -2F'(2)\bmod\pi .
\]
故在 \(\mathfrak p_0\) 处的赋值为二。\(q\) 的分解型为 \((1,p-1)\)：升 \(p\) 次幂置换 \(\mathbf F_q^\times\)，唯一有理根的其余共轭由模 \(p\) 乘 \(q\) 的一个自由轨道给出。又 \(q\nmid2p\)，多项式可分。因此 \((F(\alpha))=\mathfrak p_0^2\mathfrak p_1\mathfrak q^2\)，\(\mathfrak q\) 是上述一次素；\(F(\alpha)\) 在唯一实位为正。若有指定局部型 \((p,2\pi)\) 的分歧环类字符，取其根式与 \(F(\alpha)\) 作 Hilbert 配对。写 \(F(\alpha)_0=p^2 u_0\)，由结式与另一处的单位范数为模 \(p\) 的一知 \((\bar u_0/p)=1\)。两处的配对依次是 \(1,(F'(2)/p)=-1\)。其余素的配对均为一，与互反律矛盾。

**证书为何必存在。** Hecke 定理给出 §3 的正元 \(\gamma\)，\((\gamma)=\mathfrak p_1 A^2,\ (A,2p)=1\)。若 \(\delta=1,\kappa=1\)，§3 的半理想判定给 \((\overline{\gamma_1/\pi}/p)=-(-2/p)\)。若 \(\delta=0\)，环类导子判据给出虚单位 \(v\)：它在两个 \(p\) 上素为单位，\((v)\) 为理想平方，两处剩余的 Legendre 符号相反。将 \(v\) 乘以符号使之为正。其有理范数是正平方，而第二处的单位范数模 \(p\) 为一，故 \(v\) 在 \(\mathfrak p_0\) 的剩余是平方，在 \(\mathfrak p_1\) 的剩余是非平方。必要时以 \(\gamma v\) 替代 \(\gamma\)，便能得到同一反向符号。若 \(A\) 在二上有赋值，可乘全局平方令其在二处为单位；两个 \(p\) 上素的符号不变。[环类跳跃与虚单位的双向判据，§5](FERMAT_DIAGONALITY_OF_THE_THREE_QUADRATIC_ARTIN_CHARACTERS.md)

取一次素 \(\mathfrak q\) 属于普通理想类 \([A]-[\mathfrak p_0]\)，并指定其下方有理素 \(q\) 为模 \(p\) 的任一本原根。确实 \(M=L(\zeta_p)\) 与普通 Hilbert 类域在 \(L\) 上无交，因为 \(\mathfrak p_0\) 在 \(M/L\) 全分歧。可以独立指定两者的 Frobenius，再在 \(L\) 中取一次素；次数至少二的素理想按范数计数密度零。因此这一取法至少给正下密度的有理素 \(q\)。取 \(t\in L^\times\) 使 \(\mathfrak p_0\mathfrak q=A(t)\)，则
\[
             (\gamma t^2)=\mathfrak p_0^2\mathfrak p_1\mathfrak q^2 .
\]
实符号仍正。此整元在两颗 \(p\) 上素的剩余均零，故属于 \(R\)，可写成次数小于 \(p\) 的 \(F(\alpha)\)。于是 \(p\mid F(2)\)，且 \(\overline{F(\alpha)_1/\pi}=-2F'(2)\) 与 \(\overline{\gamma_1/\pi}\) 相差一个非零平方，给出 (6) 的导数符号。取范数即得其结式。固定 \(q\bmod p\) 后真正在 (6) 中出现的有理素集合也有自然密度：在 \(H_LM\) 的正规闭包对 \(\mathbf Q\) 的有限伽罗瓦群中，条件“有一个一次上素取给定理想类与模 \(p\) 剩余”是共轭类的并，这对固定的 \(\gamma\) 已给自然正密度的证书子集。[类域及 Chebotarev 的素理想表述](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

搜寻时可先作一个小模数筛选。令 \(E=(2^{p-1}-1)/p^2\)。由 \(\alpha_0^p=2\) 在模 \(p^3\) 展开，得 \((\alpha_0-2)/p\equiv-2E\bmod p\)。所以 (6) 一定满足
\[
                F(2)/p\equiv 2E F'(2)\pmod p.                       \tag{7}
\]
当 \(p\nmid E\) 时，\(F(2)\) 非零且整除深度恰一，特别有 \(p\le(2^{\deg F+1}-1)\max_i|F_i|\)。这是对证书高度的下界，不是对所需搜索范围的上界。

还可不用素数 \(q\)。若 \(F(2)=0\bmod p,\ (F'(2)/p)=-1\)，正结式为 \(p^{2a+1}b^2,\ (b,2p)=1\)，并且对每个 \(\ell\mid b\)，\(\gcd(T^p-2,F)\) 在 \(\mathbf F_\ell[T]\) 上次数一，则同一互反证明适用。在每个这样的 \(\ell\) 上只有一个次数一素出现在主理想中，其赋值为偶数；第一处的赋值 \(2a\) 同样是偶数。若 \(\deg F\ge1\)，核查第一主子结式系数与 \(b\) 互素并且 \(\deg(F\bmod\ell)=\deg F\) 对所有 \(\ell\mid b\) 成立，是检验这一条件的充分方法。后一项只需首项系数与 \(b\) 互素；结式已保证模 \(\ell\) 有公共因子。这样在给定候选多项式时可免去大整数 \(b\) 的分解。

**每个原根剩余类中的精确密度。** 记 \(h_L=|\mathrm{Cl}(L)|\)。对模 \(p\) 的一个指定原根，满足 (6) 的有理素 \(q\) 在全体素中的自然密度是
\[
                         \frac{n_-}{(p-1)h_L}.
\]
这里 \(n_-\) 是满足 \(2[A]=-[\mathfrak p_1]\) 并能使 \((\gamma)=\mathfrak p_1 A^2,\ \gamma>0,\ (\overline{\gamma_1/\pi}/p)=-(-2/p)\) 的普通类 \([A]\) 数目，\(A\) 的代表取素于 \(2p\)。确实，这个指定剩余类中每颗 \(q\) 都恰有一颗一次上素。切博塔廖夫在 \(H_L M/L\) 上对每个许可的 \([A]-[\mathfrak p_0]\) 给密度 \(1/((p-1)h_L)\)；剔除非一次素对渐近主项没有影响。相同的论证可在模任一 \(p^j\) 的原根提升剩余类上进行，因为 \(\mathfrak p_0\) 在 \(L(\mu_{p^j})/L\) 仍全分歧，分母相应改为 \(\varphi(p^j)h_L\)。

无符号限制时，这些 \([A]\) 构成 \(\mathrm{Cl}(L)[2]\) 的主齐性空间，数目为 \(2^r\)。若有正单位在 \(\mathfrak p_1\) 的剩余是非平方，则每个类都满足两种符号，因而 \(n_-=2^r\)。若所有正单位的剩余都是平方，则每个类的符号唯一。把 \([A]\) 乘以 \([I]\in\mathrm{Cl}(L)[2]\) 时，该符号按 \((\bar v_1/p)\) 改变，其中 \((v)=I^2,\ v>0\)；这是二挠群的一个良定义字符。若此字符非平凡，\(n_-=2^{r-1}\)。若平凡，所有正虚单位在 \(\mathfrak p_1\) 均为剩余平方，故 \(\delta=1\)，此时 \(n_-=\kappa 2^r\)。特别，若对同一 \(q\) 找到两份只有导数符号相反的候选，则两整元之商直接给出范数一、在 \(\mathfrak p_1\) 为非平方剩余的全局单位；这时 \(\delta=0\)。

## 6. 同一纯域上两条曲线的严格群互补

任取 \(k\ge1,\ p\nmid k\)。令 \(S_k\) 表示 \(C_k:y^2=1+4^k x^p\) 的 Jacobian 在二处为零的严格二 Selmer 群。于是 \(S_1=S\)。各曲线共有同一根代数 \(L\)：等价的有理首一模型为 \((y/2^k)^2=x^p+4^{-k}\)，可标记根 \(-\alpha^{-2k}\)。同一个根式平方类空间里有
\[
 S_k=\mathrm{Hom}\!\left(\operatorname{Pic}(R)/
    \big\langle [\mathfrak j]+[(k/p)=-1]z\big\rangle,\mathbf F_2\right).
                                                                    \tag{8}
\]
分母的生成元在 \(\operatorname{Pic}(R)/2\) 中读。证明如下。除二和 \(p\) 外曲线均有好约化，实处仍仅有一个实根，而二进局部条件已指定为零。这些条件完全与 §2 相同。在 \(p\) 处，把 \(\alpha\) 仍送至 \(\alpha_0,\alpha_0\zeta_p\)。有理分歧点的根为 \(r=-\alpha_0^{-2k}\)，另一根的标记为 \(r\zeta_p^{-2k}\)。对应 Kummer 根式的两个平方类是
\[
 \bigl(pr^{p-1},\ r(1-\zeta_p^{-2k})\bigr)\equiv(p,2k\pi)
              \pmod{\mathbf Q_p^{\times2}\times\mathbf Q_p(\zeta_p)^{\times2}},
\]
因为 \(\alpha_0^{-2k}\) 为平方。因此环类分歧字符 \((p,\pi u)\) 被准许恰当 \((2\bar u/p)=(k/p)\)。普通字符全处于严格群；分歧字符全在 \(z\) 上取负，从而 (8) 得证。

当 \((k/p)=-1\)，将三个群都视为环类二次字符群 \(\mathcal X\) 的子空间，有
\[
       S_1\cap S_k=S_{\mathrm{nr}},\qquad S_1+S_k=\mathcal X,\qquad
       \dim S_1+\dim S_k=2r+\delta.                                \tag{9}
\]
若 \(\delta=1\)，所有分歧环类字符相差普通字符，所以它们在 \(p\) 取相同局部平方类，只能被这两条曲线中的一条准许。若 \(\delta=0\)，(9) 亦成立。特别地，在 \(C_k\) 的严格群中找到一个 \(p\) 处分歧的类，已经排除原第一情形的重合分支。此处需真正的全局类；有理点要先检查它的局部 Kummer 类，单有有理点尚不能应用。

## 7. 完备化相同的纯域对照

以下两个构造检验能否只用 \(2,p\) 两处的域和给定首项，决定 \((p,2\pi)\) 的全局存在性。两例的纯域都在二处同构于 \(\mathbf Q_2(\sqrt[p]{2})\)，在 \(p\) 处均为 \(\mathbf Q_p\times\mathbf Q_p(\zeta_p)\)，一次分量上的生成元剩余都为 \(2\)。在真实的 \(\alpha^p=2\) 题中仍需使用基数二的全局信息。以下允许任一 \(p\ge11\)。

**有全局字符的构造。** 取 \(d=4,\ b=p\)，取正整数 \(a\) 满足 \(v_2(a)=2p+1,\ a\equiv2d\bmod p\)。写
\[
       (a+ib)^p=M+iN,\qquad m=M/d^p,\qquad B=a^2+b^2,\qquad
       \alpha^p=m,\quad \beta=B-d^2\alpha^2 .
\]
实部展开中含 \(a\) 一次的项是 \(\pm p a b^{p-1}\)，其余项含 \(a^3\)，故 \(v_2(m)=1\)。二处 Eisenstein，而且 \(m/2\) 是有理二进单位的 \(p\) 次幂。另一方面 \(m\equiv(a/d)^p\bmod p^3\)，故在 \(p\) 处有根 \(\alpha_0\equiv2\bmod p\)。取前述两个标记。因 \(M^2+N^2=B^p,\ N\ne0\)，有 \(N_{L/\mathbf Q}\beta=N^2\)，且 \(\beta\) 在实位为正；\(N\ne0\) 也由 \((a+ib)/(a-ib)\) 不是 \(\mathbf Q(i)\) 的单位根得出。因 \(B\equiv1\bmod8\) 且 \(16\mid d^2\)，\(\beta\) 在二处是平方。

对奇素 \(r\mid N\)，有 \(r\nmid MB\)。实虚部互素源于 \((a,b)=1\)、二者奇偶不同，因此 \(a+ib,a-ib\) 在 \(\mathbf Z[i]\) 中互素；若 \(r\mid M,N\)，则 \(r\) 同时整除两个共轭的 \(p\) 次幂。若又 \(r\ne p\)，多项式 \(T^p-m\) 模 \(r\) 可分，在 \(\beta\) 的零点上同时有 \(\bar\alpha^2=B/d^2\) 和 \(\bar\alpha^p=m\)，故
\[
                 \bar\alpha=m(d^2/B)^{(p-1)/2}.
\]
仅此一个一次素能出现，根式的赋值因范数为平方而为偶数。在 \(\mathfrak p_1\) 有 \(v_1(\beta)=1\)，且 \(\beta/\pi\equiv2a^2\)，因为第一分量 \(B-d^2\alpha_0^2\) 被 \(p\) 整除。范数平方又给第一处的根式平方类为 \(p\)。故该模型确有指定的处处分裂或非分歧条件和 \((p,2\pi)\) 分歧线。

**没有该全局字符的构造。** 选正奇数 \(u\) 使 \((-u/p)=-1\)。选奇素 \(q\) 为模 \(p\) 的本原根，且 \(q\equiv p^{3(p-1)/2}\bmod u^p\)。由中国剩余定理和狄利克雷定理可取。再取充分大的 \(A\)，使
\[
     A\equiv p^3\bmod u^p,\quad A\equiv2u\bmod p,\quad
     A\equiv p^3+2\bmod4,\quad A\equiv1\bmod q .
\]
置 \(m=(A^p-p^3q^2)/u^p>0\)，则 \(m\) 是 \(v_2(m)=1\) 的整数，且 \(m\equiv(A/u)^p\bmod p^3\)。其纯域在 \(2,p\) 两处具有和上例相同的完备化及剩余标记。在 \(L=\mathbf Q(\sqrt[p]{m})\) 取 \(F(T)=A-uT\)，则 \(N F(\alpha)=p^3q^2,\ F(2)=0\bmod p,\ (F'(2)/p)=-1\)。因为 \(q\nmid m\)，当地仍为 \((1,p-1)\) 分解。§5 的 Hilbert 配对逐项适用，排除了任何在实位和二处分裂、在 \(p\) 以外非分歧且具有指定局部线的二次字符。可见上述局部资料容许相反的全局结果。对这些一般纯域并未假定 \(\mathbf Z[\sqrt[p]{m}]\) 在其它素处极大。

## 8. 两条伴随曲线的有限系数判定【本稿推导】

仍用真实的纯域 \(L=\mathbf Q(\sqrt[p]{2})\) 和第 6 节的 \(S_k\)。记 \(g=(p-1)/2\)，令
\[
                 H_p=p(4/\pi_{\mathbf R})^{(p-1)/p},
\]
其中 \(\pi_{\mathbf R}\) 是圆周率，局部素元仍记 \(\pi=1-\zeta_p\)。若 \(S_k\) 含有在 \(p\) 分歧的字符，则其中**每一个**均有整根式 \(\beta\in O\)，其全部共轭满足 \(|\sigma\beta|\le H_p\)。因而可以在一个仅由 \(p\) 给出的整数椭球中同时判定两个伴随群的分歧部分。

设 \(E=L(\sqrt\beta)\) 是任一这样的二次域。唯一实位和二上方唯一素均分裂。其余不在 \(p\) 上的有限素非分歧，而 \(\mathfrak p_0,\mathfrak p_1\) 的相对分歧指数均为二，且剩余特征为奇数。因此相对判别式恰为 \(\mathfrak p_0\mathfrak p_1\)，其绝对范数是 \(p^2\)。由 \(R\) 在 \(O\) 中指数为 \(p\) 得 \(|D_L|=2^{p-1}p^{p-2}\)，故 \(|D_E|=p^2|D_L|^2\)。

令 \(\iota\) 为 \(E/L\) 的对合，\(O_E^-=\{z\in O_E:\iota z=-z\}\)。在 \(L\) 的一个实嵌入和每对共轭复嵌入中选一个，分别为其选取 \(E\) 的一件延拓。由此将 \(O_E^-\) 映为 \(\mathbf R\times\mathbf C^g\) 中的满格 \(\Lambda\)。写普通实、复坐标，以实 Lebesgue 体积计算。迹诱导单射
\[
 O_E/(O_L+O_E^-)\ \lhook\joinrel\longrightarrow\ O_L/2O_L.
\]
确实，若 \(\operatorname{Tr}z=2a\)，则 \(z-a\) 反不变。将两件延拓的坐标配对，不变元及反不变元的嵌入分别为 \((x,x)\)、\((y,-y)\)；此实线性换基的行列式绝对值为 \(2^p\)。于是
\[
 \operatorname{covol}(\Lambda)\le
 \frac{2^{-2g}\sqrt{|D_E|}}{2^{-g}\sqrt{|D_L|}}
       =2^{-g}p\sqrt{|D_L|}.
\]
取一个实区间 \([-T,T]\) 与 \(g\) 个复圆盘 \(|z|\le T\) 的直积，其体积为 \(2\pi_{\mathbf R}^g T^p\)。由 Minkowski 凸体定理，只要
\[
    T^p>(2/\pi_{\mathbf R})^g p\sqrt{|D_L|}
       =(4/\pi_{\mathbf R})^g p^{p/2},
\]
此直积就含有非零反不变整元。格的离散性允许在极限处取等号。该整元 \(z\) 满足 \(E=L(z)\) 且 \(\beta=z^2\in O_L\)，所以 \(\beta\) 定义同一字符，全部共轭的绝对值至多 \(H_p\)。[Minkowski 凸体定理](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=78) · [数域嵌入格的协体积](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=82)

这件有界整元还自动属于导子。确实，在奇剩余特征处，二次 Kummer 扩张分歧迫使根式有奇赋值；整性遂给 \(\beta\in\mathfrak p_0\mathfrak p_1=\mathfrak f\subset R\)。因此可直接写 \(\beta=F(\alpha)=\sum_{j=0}^{p-1}c_j\alpha^j\)，其中每个 \(c_j\in\mathbf Z\)，且 \(F(2)=0\bmod p\)。在 \(\alpha\zeta_p^t\) 的 \(p\) 个共轭上作离散 Fourier 反演及 Parseval 求和，得到同时成立的有限界
\[
 |c_j|\le H_p\,2^{-j/p},\qquad
 \sum_{j=0}^{p-1}2^{2j/p}c_j^2
   =\frac{1}{p}\sum_{t=0}^{p-1}|F(\alpha\zeta_p^t)|^2\le H_p^2.
 \tag{10}
\]
若只需整数截止，枚举 \(\sum c_j2^j=0\bmod p\) 及 \(9\sum_j c_j^2<16p^2\) 即已涵盖 (10)，因为 \(\pi_{\mathbf R}>3\)。非零候选还可先按整数结式筛选，必须有 \(\operatorname{Res}(T^p-2,F)=p^2b^2\) 且 \(1\le b\le H_p^{p/2}/p\)，由下一项的理想分解与共轭上界可见。

对有限表中的非零根式逐个检验以下条件。

1. 在实位 \(\beta>0\)，并且 \((\beta)=\mathfrak p_0\mathfrak p_1 A^2\) 对某个整理想 \(A\) 成立。后式只需分解 \((\beta)\) 并检验各重数，且自动给出正平方范数。
2. 在二上方的完备化 \(\beta\) 是平方。具体地，去掉 \(\alpha\) 的偶次幂后，单位模 \(\alpha^{2p+1}\) 为一个单位平方即充分必要，由 \(v_\alpha(2)=p\) 和 Hensel 引理可见。
3. 在两颗 \(p\) 上素，平方类为 \((p,2k\pi)\)，由奇剩余特征的赋值与剩余二次符号可判。

反过来，任何通过三项检验的整元均直接给出 \(S_k\) 的一个分歧字符，由第 2、6 节的各处局部下降可知。对平方类做去重后，所得表恰为全部分歧字符。因而选 \((k/p)=-1\) 时，若原曲线的表为空，或伴随曲线的表非空，即排除第一情形的重合分支。此截止不依赖单位基本系、调节子或最小辅助素。前两个底二 Wieferich 素数的共轭界为 \(H_{1093}=1391.3432869\ldots\)、\(H_{3511}=4470.0364827\ldots\)。这两个次数的有限表仍然很大，本文未穷举，也未由此判定其实际严格群。[系数同余、Fourier 归一及界值复算](verify_strict_selmer_ring_class_quotient.py)

**两个实际指数的线性根式已排尽。** 常数在 \(\mathfrak p_1\) 的赋值是 \(p-1\) 的倍数。对 \(F=a+bT\)、\(b\ne0\)，先去掉 \(a,b\) 的公因子中全部 \(p\) 幂，得 \(a',b'\)。这不改变 \(\mathfrak p_1\) 赋值的奇偶性。奇赋值恰要求 \(a'+2b'=0\bmod p,\ b'\ne0\bmod p\)，因为 \(\alpha-2\) 在该处赋值一，而 \(p\) 的赋值为 \(p-1\)。遍历 \(9(a^2+b^2)<16p^2\)、\(a+2b=0\bmod p\) 及上述奇赋值条件，\(p=1093,3511\) 分别有 \(5686,18280\) 个有序候选。结式是 \(a^p+2b^p\)。对依次不超过 \(61,97\) 的全体奇素数测试此结式是否为模素数平方（含零）后，两表均空。因此两个指数上任一伴随曲线的分歧字符，若存在，有界整根式的次数都至少为二。[有限表及独立小素局部检验](verify_strict_selmer_ring_class_quotient.py)

**二次整根式也可排尽。** 取 \(F=a+bT+cT^2,\ c\ne0\)。除掉三个系数中公共的 \(p\) 幂以后，以 \(a',b',c'\) 记所得系数。若其模 \(p\) 多项式在 2 的重数是 \(j=0,1,2\)，则 \(v_{\mathfrak p_1}(F_{\rm prim}(\alpha))=j\)，这里 \(F_{\rm prim}(T)\) 仅表示去掉公共 \(p\) 幂后的多项式。事实上按 \(\alpha-2\) 展开，各低次系数都是 \(p\) 的倍数，赋值至少为 \(p-1>2\)，第 \(j\) 次系数则是单位。故奇赋值要求 \(a'+2b'+4c'=0\bmod p,\ b'+4c'\ne0\bmod p\)。

设 \(M=\lfloor(16p^2-1)/9\rfloor\)。从 \(a+2b+4c=\ell p\) 和 Cauchy 不等式得 \(|\ell|\le6\)。固定 \(c,\ell\)，写 \(h=\ell p-4c\)，球内候选等价于
\[
      a=h-2b,\qquad (5b-2h)^2\le 5(M-c^2)-h^2 .
\]
这样逐项枚举没有遗漏。结式有整数公式
\[
 N F(\alpha)=a^p+4c^p-2U_p,\qquad
 U_0=2,\quad U_1=-b,\quad U_n=-bU_{n-1}-acU_{n-2}.
\]
确实 \(U_n\) 是二次多项式 \(T^2+bT+ac\) 两根的 \(n\) 次幂和，代入结式的根乘积即得。先以奇素 \(q\le127\) 对各剩余三元组预计算结式是否为模 \(q\) 平方，再对筛余者以整递推复核。结果如下，其中末列是排除全部候选所用的最大局部素数。

| \(p\) | 球内满足奇赋值的二次式 | 经过 \(q\le127\) 的剩余数 | 末个素数 |
|---:|---:|---:|---:|
| \(1093\) | \(11\,813\,584\) | \(2\) | \(137\) |
| \(3511\) | \(122\,016\,050\) | \(3\) | \(149\) |

因此两例上若存在分歧字符，给它的有界整根式中每一件都至少是三次式。三次及以上的候选仍待检验。[二次结式、完整枚举及末批局部见证](verify_strict_selmer_ring_class_quotient.py)
