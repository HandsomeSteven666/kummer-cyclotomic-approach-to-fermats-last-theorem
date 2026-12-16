# 对称整数的素因子在非阿贝尔扩张中的二阶分裂

设 \(p\ge5,\ a^p+b^p+c^p=0\)，其中 \(p\) 为素数，\(a,b,c\) 为两两互素的非零整数。令
\[
 V=a^{2p}+a^pb^p+b^{2p},\quad N=p^2,\quad \xi=\zeta_N,\quad \zeta=\xi^p,
 \quad s=-\delta,\quad \delta^2+\delta+1=0,\quad E=\mathbb Q(\delta,\zeta),\
 B=E(\xi).
\]
对 \(\ell\mid V,\ \ell\equiv1\bmod p^2,\ \ell\ne3\)，在 \(B\) 的一次上素处选取 \(\delta\) 的取向，使三个 \(u_i=-a/b,-b/c,-c/a\) 的约化依次为 \(s\zeta^{t_i}\)，其中 \(t_1+t_2+t_3=0\bmod p\)。这总能做到，因为三个 \(({-u_i})^p\) 模 \(\ell\) 等于同一个本原三次根，而在三次根上取 \(p\) 次幂是双射。包括三个相位同时为零的情形。第二情形中，对 \(p\ge7\)，原稿已证明所有非零相位的素都满足这个模 \(p^2\) 条件。以下各式对任何满足所列条件的素成立。[第二情形的逐素同余](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

## 1. 共用第一层的两个根式

令 \(s_2\) 是 \(\mu_6\) 中唯一满足 \(s_2^p=s\) 的根。沿用前稿 \(b_j=j^p\bmod N,\ b_0=0\) 和 \(D_\alpha(x)\) 的记号，取
\[
 \begin{aligned}
 C&=\prod_{j=1}^{p-1}(1-s\zeta^j)^{b_j},\qquad D_s=D_\zeta(s_2),\\
 D^+&=D_\xi(s_2),\qquad
 D^-=\prod_{\substack{1\le u<N\\p\nmid u}}(1-s_2\xi^u)^{b_u^2/u\bmod N}.
 \end{aligned}
\]
用方括号写模 \(N\) 的加法幂类。在 \(B\) 中有
\[
                    [D^-]+[D^+]=2[C]+p[D_s],\qquad
                    D^-\equiv D^+\equiv C\bmod B^{\times p}.                  \tag{1}
\]
确实 \(b_u^2/u=2b_u-u\bmod N\)。对 \(u\equiv j\bmod p\) 合并乘积，使用 \(\prod_{u\equiv j}(1-s_2\xi^u)=1-s\zeta^j\)。\(D^+\) 中 \(p\mid u\) 的项给 \(D_s^p\)。\(C\) 的模 \(p\) 类在 \(E\) 非零，由原稿的六次单位根 Bloch 元或圆分单位指数证明。\(E\to B\) 的 Kummer 核由 \([\zeta]\) 生成，它与 \(C\) 的 \(\varepsilon\omega^{-1}\) 权不同，所以 \(C\) 在 \(B\) 仍非零。[非零单位与第一层的证明](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

令 \(\gamma(\xi)=\xi^{1+p}\)，固定 \(E\)。换下标给 \(\gamma[D^-]=(1+p)[D^-]\) 及 \(\gamma[D^+]=(1-p)[D^+]\)。两根式在 \(B\) 上均给循环 \(p^2\) 次扩张。前者在 \(E\) 上阿贝尔。事实上 \(\gamma\) 在 \(\mu_N\) 上的 \(1+p\) 与它在根式上的作用相消，故对核的共轭平凡，商群又循环。其底域 \(E\) 上的总 Galois 群阶为 \(p^3\)。令 \(\tau\) 固定 \(\xi\) 并使 \(\delta\mapsto\delta^{-1}\)。换 \(u\mapsto-u\) 得 \(\tau[D^-]=-[D^-]\)，因为余下的 \(\xi\) 指数为 \(\sum_{p\nmid u}b_u^2=0\bmod N\)，而常数根单位素于 \(p\)。所以 \(\tau\) 在循环 \(p^2\) 的核上为负，在圆分商群上为正。按 \(\tau\) 分解给出一个独立的循环 \(p^2\) 次负分量。阶 \(p-1\) 的圆分自同构在此分量上作用为 \(\omega^2\)，亦由根式指数和 Kummer 配对推得。所有因子都是 \(p\) 外单位。由已证的最大 \(\chi=\varepsilon\omega^2\) 射线群为 \(\mathbb Z_p\)，这说明 \(B(\sqrt[N]{D^-})\) 正是那座阿贝尔塔的第二层与 \(B\) 的合成。在此取 \(D^-\) 作第二层的坐标。[唯一性与第一层](FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md#1-唯一的塔和主理想的归一化)

## 2. 在原整数素因子处的分裂公式

对 \(t,j\in\mathbb F_p\)，用同系的 \(b_j\) 定义
\[
       k_t(j)=\frac{b_{j-t}-b_j+b_t}{p}\bmod p,\qquad
       U_t=\prod_{j=0}^{p-1}(1-s\zeta^j)^{k_t(j)}
                   \quad\bmod E^{\times p}.
\]
对每个相位三元组 \({\bf t}\)，只用 \(p,{\bf t}\) 定义
\[
                  H_{\bf t}=D^+ C^{-3}(U_{t_1}U_{t_2}U_{t_3})^{-p}
                    \quad\bmod B^{\times N}.                                   \tag{2}
\]
**分裂定理。** 若 \(\ell\) 是本稿开头规定的原整数素因子，则所选上素在 \(B(\sqrt[N]{H_{\bf t}})/B\) 完全分裂。

取剩余符号 \(\psi_N(y)\in\mathbb Z/N\) 由 \(y^{(\ell-1)/N}=\bar\xi^{\psi_N(y)}\) 定义，\(\psi=\psi_N\bmod p\) 用 \(\bar\zeta\) 为基。所有参与的根式在此均为单位。写 \(P(j)=\psi(1-s\zeta^j)\)，令次数至多 \(p-1\) 的插值多项式也记作 \(P\)。由 \(\prod_j(1-s\zeta^j)=1-s^p=s^{-p}\) 得 \(\sum_jP(j)=0\)，故 \(\deg P\le p-2\)。用 \(P_m\) 表示其系数，有
\[
 \begin{split}
 k_t(j)&=\sum_{k=1}^{p-1}j^kt^{p-k}/k,\qquad
 \psi(U_t)=I_P(t)=\sum_{m=0}^{p-2}\frac{P_m t^{m+1}}{m+1},\\
 C(s\zeta^t)&\equiv C(1-s^p)^{-b_t}U_t^p\pmod{B^{\times N}}.                \tag{3}
 \end{split}
\]
第一式是 \(((j-t)^p-j^p+t^p)/p\bmod p\) 的二项展开。对 \(j\) 求和时只有 \(k+m=p-1\) 留下，系数 \(-1/k=1/(m+1)\)。最后一式直接比较每个因子的指数，这里 \(C(x)=\prod(1-x\zeta^j)^{b_j}\)。

令 \(T_i^p=C(u_i)\)，\(S=T_1T_2T_3\)，按前稿选取根。由 \(\psi(C)=0\) 可取 \(Z=\psi_N(C)/p\in\mathbb F_p\)，这里的除法总对 \(p\mathbb Z/N\) 进行。确实 \(1-s^p\) 的阶素于 \(p\)，(3) 和 \(C(u_i)=T_i^p\) 即给出这个消失及
\[
                            \psi(T_i)=Z+I_P(t_i).                               \tag{4}
\]
在所定局部域，\(u_i\) 有 \(p\) 次根，其约化形如 \(s_2\xi^n\) 且 \(n\equiv t_i\bmod p\)。对 \(0\le n<N\) 重新编号得精确恒等式
\[
      D_\xi(x\xi^n)=D_\xi(x)(1-x^N)^{-n}
                         \left(\prod_{j=0}^{n-1}(1-x\xi^j)\right)^N.           \tag{5}
\]
在 \(x=s_2\) 处 \(1-x^N=1-s^p\) 是 \(N\) 次幂。前稿已证明 \(D_\xi(\sqrt[p]{u_i})\equiv S^p\) 在各自数域内模 \(N\) 次幂成立。把其中任一行约化，以 (5) 替换 \(D_\xi\) 的自变量，得 \(\psi_N(D^+)=p\psi(S)\)。对 (4) 三行求和，正给出 \(\psi_N(H_{\bf t})=0\)。[三条边的全局恒等式，§4 式 (5)](FERMAT_STEINBERG_SYMBOL_AND_SECOND_DILOGARITHM.md#4-在每条边的域内计算同一个二阶根式)

因此阿贝尔塔第二层的实际读数 \(F_2=\psi_N(D^-)\) 满足
\[
                   F_2/p=-Z-I_P(t_1)-I_P(t_2)-I_P(t_3)\quad\bmod p.            \tag{6}
\]
这是 (1) 的结果，所用 \(\psi(D_s)=0\) 来自 \(s_2=s\) 或 \(s^{-1}\)，而 \(D_\zeta(s^{-1})\equiv D_\zeta(s)^{-1}\bmod E^{\times p}\)。后式由因子取逆配对及 \(\sum j^2=0\bmod p\) 得出。式 (6) 左右使用同一 \(\xi\) 的标记。改变阿贝尔塔的 \(\mathbb Z_p\) 基只改变其读值的单位归一化。

## 3. 新分裂条件与所有阿贝尔条件的交

设 \(L_{\bf t}=B(\sqrt[N]{H_{\bf t}})\)。其在 \(B\) 上的次数为 \(p^2\)，因为 \(H_{\bf t}\equiv C^{-2}\bmod B^{\times p}\)。由 §1 的 \(\gamma\) 作用和 \(U_t,C\in E\) 得
\[
            (\gamma-1)[H_{\bf t}]=-p[C]=(p/2)[H_{\bf t}]\pmod N.                \tag{7}
\]
因此 \(L_{\bf t}/E\) 是 Galois 扩张，核的生成元在 \(\gamma\) 的任一提升共轭下变为其 \(1+p/2\) 次幂。这里指数为 \((1+p)/(1+p/2)\bmod N\)，分母来自 (7)。核和商各循环，因此交换子群恰为核的 \(p\) 倍，阶为 \(p\)。结论是
\[
             L_{\bf t}\cap E^{\rm ab}=B(\sqrt[p]C),\qquad
             [L_{\bf t}:B(\sqrt[p]C)]=p.                                       \tag{8}
\]
特别，强迫 (2) 的最高一位消失，与强迫阿贝尔塔第二层完全分裂是两个不同的条件。即使已经指定任意有限多个在 \(E\) 上阿贝尔的扩张全部完全分裂，若其中含 \(B(\sqrt[p]C)\)，(2) 仍给一个次数恰为 \(p\) 的附加条件。

这个区别在有理素上亦可实现。给定 \(E\) 的任何有限阿贝尔扩张，在其中添加 \(B(\sqrt[p]C)\)、所有 \(\sqrt[p]{1-s\zeta^j}\) 并取对 \(\mathbb Q\) 的共轭合成，得一个在 \(E\) 上仍阿贝尔的有限域 \(A\)。在 \(A\) 上 \(L_{\bf t}\) 的合成域与 \(L_{\bf 0}\) 的合成域相同，因为每个 \(U_t\) 已成为 \(p\) 次幂。根据 (8)，\(AL_{\bf 0}/A\) 恰有次数 \(p\)。对 \(E\) 应用 Chebotarev，选取在 \(A\) 上为恒等而在这个核上非平凡的 Frobenius。可以选一次素，因为剩余次数大于一的素理想密度为零。还可使所有有理共轭标记都失败。理由是 \(L_{\bf 0}/\mathbb Q\) 正规，除 (7) 外，\(\tau\) 在 \(D^+,C\) 上均为取逆，阶 \(p-1\) 的圆分自同构在二者上均为同一逆 Teichmüller 权，直接换下标即得。于是有无穷多颗 \(\ell\equiv1\bmod 3p^2\) 满足所列的全部阿贝尔完全分裂，在每个方向都不能整除任何全局费马三元组的 \(V\)。

在这些 \(\ell\) 的每一个指定相位仍有 \(\mathbb Z_\ell\) 中的费马点，并可指定 \(v_\ell(V)=m\ge1\)。具体取 \(b=1\)，先固定 \(\ell\) 进单位根 \(a_0=-s\zeta^{t_1}\)，令 \(a=a_0+\ell^m\)。多项式 \(a^{2p}+a^p+1\) 在 \(a_0\) 是简单零点，故赋值正为 \(m\)。模 \(\ell\) 取 \(c=-1/(s\zeta^{t_2})\)，此时 \(a^p+1+c^p=0\)，且 \(p c^{p-1}\) 是单位，故可提升。相位和为零及 \(s^3=-1\) 确保第三行也是指定值。这些局部点把 (2) 所需的全局输入与逐素可解性精确区分开。[先前两个阿贝尔塔的局部点构造](FERMAT_GAUSSIAN_AND_COMPLEMENTARY_CYCLOTOMIC_PRIMES.md#6-在任意有限层指定两座塔的读数和素因子重数)

要从 (6) 得到费马反证，须用同一三元组继续约束右端。例如，若第一情形 \(\nu_3=1\)，旧稿已强迫至少两颗不同方向的素在阿贝尔第二层给非零值。若能对这些方向排除 \(\ell\not\equiv1\bmod p^2\) 的分支，并从原整数推出 \(Z+\sum_i I_P(t_i)=0\)，即与该结论抵触。第二情形的旧上界依赖 \(v_p(c)\)，还须更高层的同类关系或一个独立的整除矛盾。[各真实重数的有限层上界](FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md)

## 4. 其余六个整数上的固定扩张

上述定理还给每条边的 \(W=A^{2p}-A^pB^p+B^{2p}\) 和 \(J=A^{2p}+B^{2p}\) 一个由 \(p\) 及相位确定的二阶检验。这里改用 \(s=\delta\) 对应 \(W\)，\(s=-i\) 对应 \(J\)。令 \(F=\mathbb Q(s),\ E=F(\zeta),\ B=F(\xi)\)，\(s_2\) 为 \(\langle s\rangle\) 中的 \(p\) 次根，固定 \(w^p=1-s^p\)，置 \(E'=E(w),\ B'=B(w)\)。原边上的数仍记 \(u_1=-A/B_0,\ u_2=-B_0/C_0,\ u_3=-C_0/A\)，此处用 \(B_0,C_0\) 表示整数坐标。考虑整除 \(W\) 或 \(J\) 且 \(\ell\equiv1\bmod p^2\) 的素，略去 \(\ell\mid\operatorname{ord}(s)\)。因为 \((-u_1)^p\) 具有所需的三、四或六次根取向，且 \(1-u_1^p=(-C_0/B_0)^p\)，可取 \(B'\) 的一次上素，使三个 \(u_j\) 的约化依次为
\[
      q_1=s\zeta^t,\qquad q_2=w^{-1}\zeta^r,\qquad q_3=-w\,s^{-1}\zeta^{-t-r}.
\]
有固定的根式
\[
       H_{t,r}=D_\xi(s_2)(1-s^p)^{-t}
                         \left(\prod_{j=1}^3 C(q_j)\right)^{-1}
                         \pmod {B'^{\times N}}.                                 \tag{9}
\]
\(t\) 的提升不影响幂类，因为 \(1-s^p=w^p\)。所选上素在 \(B'(\sqrt[N]{H_{t,r}})/B'\) 完全分裂。为证，在前稿全局恒等式中取这一边的 \(p\) 次根。用 (5) 平移到 \(s_2\)，其中 \(n\equiv t\bmod p\)，再用 \(S^p=\prod_j C(u_j)\) 及所选约化即得 (9)。更一般地，任取 \(\ell\equiv1\bmod N,\ \ell\nmid abc\)，只要某个 \(\bar u_i\) 在剩余域中有 \(p\) 次根 \(d\)，便有
\[
                       \psi_N(D_\xi(d))=\sum_{j=1}^3\psi_N(C(u_j)).              \tag{10}
\]
更换 \(d\) 时 (5) 的平移下标是 \(p\) 的倍数，且 \(1-d^N=v_i^p\)，所以 (10) 可直接在剩余域上使用。

式 (9) 的扩张在 \(B'\) 上恰有次数 \(p^2\)，且
\[
 B'(\sqrt[N]{H_{t,r}})\ \cap\ (E')^{\rm ab}=B'(\sqrt[p]{C(s)}).               \tag{11}
\]
这里须检查 \(q_j\) 所属数域及其特殊化。三者满足 \(q_1^p+q_2^{-p}=1,\ q_1q_2q_3=-1\)，从而给出 \(E'\) 上一个三坐标均非零的费马点，可取坐标 \((-q_1,1,-q_2^{-1})\)。在特征零费马曲线的函数域上，三条有向边的 \(D_\zeta\) 函数模 \(p\) 次幂相等。这由一次尖点除子的循环关系及有理尖点处的常数为一得到。具体以 \(A+\zeta^j B_0\) 为切线时，\(1-u_1\zeta^j=(B_0+A\zeta^j)/B_0\) 经 \(j\mapsto-j\) 将切线权同时变号。乘积的标量及根单位在模 \(p\) 时消去。故原稿的三行几何关系适用于这里的记号。各函数在该点为单位，取函数的 \(p\) 次根也在那里为单位，可以代值。于是 \(C(q_j)\equiv C(q_1)\equiv C(s)\bmod (E')^{\times p}\)，最后一步用 (3) 及 \(1-s^p=w^p\)。[尖点关系及其算术常数的证明](FERMAT_GEOMETRIC_RANK_OF_REGULAR_UNIT_TESTS.md#1-三个奇权读值相等末偶权有一条和式)

由此 \(H_{t,r}\bmod p=C(s)^{-2}\)。两种 \(s\) 的 \(C(s)\) 均为 \(E\) 中非零的 \(\varepsilon\omega^{-1}\) 权。限制到 \(B'=E(\sqrt[p]\zeta,\sqrt[p]{1-s^p})\) 的核由括号内两根式的被开方数生成，其 \(\Delta\) 权仅为 \(\omega\) 与 1。因此 \([B':E']=p\) 且 \(C(s)\) 仍非零。取固定 \(E'\) 的 \(\gamma(\xi)=\xi^{1+p}\)，(9) 中只有 \(D_\xi(s_2)\) 受其作用，于是 (7) 对 \(H_{t,r}\) 仍成立。重复交换子计算即得 (11)。在此没有要求 \(E'/\mathbb Q\) 是阿贝尔扩张。[两种 \(C(s)\) 的非零性及两座阿贝尔塔](FERMAT_GAUSSIAN_AND_COMPLEMENTARY_CYCLOTOMIC_PRIMES.md)

在 \(W,J\) 的指定上素，阿贝尔塔的第二位也有实用公式。令 \(d_0=\psi(-C_0/B_0)\)、\(P(j)=\psi(1-s\zeta^j)\)，如 (3) 写 \(I_P\)。此时 \(\sum P(j)=0\) 仍因 \(1-s^p=(-C_0/B_0)^p\bmod\ell\) 成立。由 (3)、(5) 分别得 \(\psi(T_1)=Z-t d_0+I_P(t)\) 和 \(\psi_N(D^+)/p=\psi(S)+t d_0\)。反射恒等式 (1) 适用于这两个 \(s\)，且 \(\psi(D_s)=0\)，故
\[
               F_2/p=2\psi(T_1)-\psi(S)+t d_0-2 I_P(t).                       \tag{12}
\]
以上对六个整数逐行适用。现有阿贝尔有限层定理给出的六颗素未必都为 \(1\bmod p^2\)，(9) 和 (12) 对它们另有明确的模数前提。

## 5. 两颗可直接复算的素

在 \(p=5,\ell=866851\) 取模 \(\ell\) 的原根 2，置 \(s=301584,\xi=150659\)。逐因子求 \(p^2\) 次剩余符号，得 \(\psi_N(C)=10,\ \psi_N(D^+)=20,\ \psi_N(D^-)=0\)，且五个 \(P(j)\) 全为零。因此阿贝尔第二层完全分裂，而 (2) 的符号在任一方向均为 \(20-3\cdot10=15\bmod25\)。这颗素不能整除全局费马点的 \(V\)，而 §3 给出了每个方向的局部点。对不规则指数 \(p=37,\ell=197137\)，取原根 7 及 \(s=64301,\xi=168332\)，三项符号依次为 \(259,888,999\bmod1369\)。枚举全部 \(37^2=1369\) 组 \((t_1,t_2)\)，仅 54 组通过式 (2)。交换二次取向或改变本原根的标记给相同计数。对 \(p=5,7,11,13,17\) 和 \(\ell=6mp^2+1,\ 1\le m\le250\) 的全部 381 颗素，还独立核对了反射公式、进位多项式和第二层读值。另检验了第三、四次单位根的 465 组单边相位，并在三个有限域逐乘积验证了 585 条未取幂类的平移恒等式。[有限域复算](verify_second_cyclotomic_dilogarithm.py) · [在整条曲线上的二阶覆盖与负同余类中的整除素](FERMAT_UNRAMIFIED_CYCLIC_P2_COVER.md)
