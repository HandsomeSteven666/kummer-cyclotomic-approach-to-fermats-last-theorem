# 两个乘法阶、原坐标分层及在一颗素上读取普通类域第二位

设 \(K=\mathbf Q(\zeta_p), F=\mathbf Q(\rho), E=FK\)，\(\rho\) 为本原三次根。取假设本原第二情形点 \(a^p+b^p+c^p=0\)，例外坐标的 \(p\) 赋值为 \(h\)。取项目的三循环 A 型，即普通 \(p\) 类秩六、奇权杯积均为零，奇部两权 \(d,-d\) 的维数为三、一，实部只有二维的 \(1-d\)，且 \(p\equiv d\equiv1\bmod3\)。记 \(t\in[2,p-3]\) 为 \(1+d\) 的模 \(p-1\) 偶代表，\(H_k/K\) 为 \(\omega^{-d}\) 普通循环类群分量的次数 \(p^k\) 商所对应的扩张。其最大层数记 \(c_0\)，已知 \(c_0\ge2\)。该权的 \(H_1\) 由圆分单位 \(e_t[1-\zeta_p]\) 给出。[A 型谱及阶数](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [普通首层及单例标记](SECOND_CASE_SINGLE_PRIME_FROBENIUS_IN_THE_UNRAMIFIED_GENUS_FIELD.md)

## 1. 公因子只在三处有低重数时，双退化的素指数集密度为零【本稿推导】

设 \(s=a+b+c,\ g=\gcd(s,ab+bc+ca)>0\)。在深度三的单例分支，若 \(g\) 的三外重数都是 \(p\) 倍，唯一低重数轴素 \(q\) 在 \(H_2/K\) 不完全分裂，则前稿已经证明
\[
      3\mid g,\qquad 3^d=1\bmod p,\qquad 2^{d+1}=1\bmod p .          \tag{1}
\]
特别地，这个二阶非零分支只可能出现在一个**素数自然密度为零**的指数集。若另有三外非 \(p\) 倍重数，前稿在 \(3^d\ne1\) 的情形还定位了公共素 \(u\mid g\) 及其在另一颗精确 \(p\) 倍轴素上的非零比值。[公因子上确切的局部等式与三处例外](SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md)

证明只需研究有理整数 \(2,3\)。整个 \(p\equiv7\bmod12\) 的分支已经由二次互反排除：此时 \(3\) 为二次非剩余而 \(d\) 为奇数，所以 \(3^d\ne1\)。一般地，由 (1)，\(\operatorname{ord}_p(2)\) 与 \(\operatorname{ord}_p(3)\) 分别整除互素的 \(d+1,d\)，因而互素。对每个辅助素 \(l\ge5\)，置
\[
       B_l=\mathbf Q(\mu_l,\sqrt[l]2,\sqrt[l]3).
\]
在 \(p\equiv1\bmod l\) 且 \(2,3\) 都不是模 \(p\) 的 \(l\) 次剩余时，两者的乘法阶同时被 \(l\) 整除。此 Frobenius 条件在 \(\mathrm{Gal}(B_l/\mathbf Q)\) 中占 \((l-1)/l^2\)：群的阶为 \(l^2(l-1)\)，所取元素落在两个 Kummer 坐标都非零的核中。对任何有限辅助素集 \(\mathcal L\)，这些域线性无交。事实上，在 \(\mathbf Q(\mu_{\prod_{l\in\mathcal L}l})\) 上，\(2,3\) 在各自的支撑处仍有赋值一，对每个 \(l\) 仍给 \(l^2\) 次 Kummer 扩张。不同 \(l\) 的相对次数两两互素，而圆分底域的绝对次数本身是 \(\prod(l-1)\)。合成域的绝对次数恰等于各 \([B_l:\mathbf Q]\) 的乘积。

有限 Galois 扩张上的 Chebotarev 定理遂给避开全部选定条件的素数密度为
\[
          \prod_{l\in\mathcal L}\left(1-\frac{l-1}{l^2}\right).
\]
取所有 \(5\le l\le Y\) 并令 \(Y\to\infty\)，因素数倒数和发散，此积趋零，已经给所求集合上密度零。每个判据 \(l\mid\gcd(\operatorname{ord}_p2,\operatorname{ord}_p3)\) 都是排除 (1) 的充分条件。这衡量的是全部素指数中的密度；A 型谱本身在素数中的相对分布未在此计算。[Pappalardi，有理群模素数的乘法阶与 Kummer 域](https://papparnta.github.io/pappa/papers/math_comp_2015.pdf)

还有一个对任意大小的素指数都适用的有限权区间。取绝对值最小的带符号代表 \(d_0\equiv d\bmod(p-1)\)。因 \(6\mid p-1\)，有 \(d_0\equiv1\bmod6\)，而 A 谱排除了 \(d_0=1\) 的特殊权。若 \(1<|d_0|\le60000\)，则 (1) 不可能成立。事实上，满足 (1) 的 \(p\) 必须整除两个实际整数的公因子
\[
       G_{d_0}=\gcd(2^{|d_0+1|}-1,\;3^{|d_0|}-1).
\]
对这个闭区间全部 19999 个可能代表逐个求整数最大公因子，19940 项为一，余下 59 项均为素数 683；后者是 \(2\bmod3\)，而 A 要求 \(p\equiv1\bmod3\)。59 项所在同余类为 \(d_0\equiv1891\bmod2046\)，可由 \(\operatorname{ord}_{683}2=22,\ \operatorname{ord}_{683}3=31\) 复查。该计算限制的是带符号特征指标，不限制 \(p\) 的大小。[精确整数的逐权复算](verify_primary_cyclic_lift_and_common_orders.py)

## 2. 任意野深度及多个低重数素的逐层结论【本稿推导】

现在 \(h\) 任意，假设有两条轴为 \(p^e\) 次幂，\(e\ge1\)，不规定第三轴上低重数素的颗数。记 \(\gamma\) 为三个有向艾森斯坦因子的公因子，\(N\gamma=g\)。对另外两条约分后的有向轴写 \(Z_b/\gamma=u^{p^e},\, Z_c/\gamma=v^{p^e}\)。第一轴为 \(U_a=N_F(u^{p^e}+v^{p^e})\)，其中 \(N_F=N_{F/\mathbf Q}\)。在 \(\ell\mid U_a\) 的标记 \(F\) 素有 \(b/c=\rho,\,a/c=\rho^2\eta\)，\(\eta\) 为非平凡 \(p\) 次根。选择 \(\zeta_p\mapsto\eta\) 的 \(K\) 素，记 \(\psi_\ell(z)=\log_\eta(z^{(\ell-1)/p})\)。则
\[
  \bar\theta(\mathfrak l_\ell)=\psi_\ell(s)=\psi_\ell(\gamma),
  \qquad 2\psi_\ell(\bar\gamma)=(3^t-1)\psi_\ell(\gamma)              \tag{2}
\]
对每颗 \(\ell\mid U_a\) 成立，\(\bar\theta\) 为 \(H_1\) 的统一定标字符。

事实上，A 型逐素消去仍给 \(\psi_\ell(1-\eta^j)=a_\ell j^t\)，且 \(\psi_\ell(p)=0\)，此处只涉及原边与原相位。\(\bar\theta(\mathfrak l_\ell)=a_\ell\)，而 \(s=c\rho^2(\eta-1)\) 给 \(a_\ell=\psi_\ell(s)\)。因为 \(u^{p^e}=-v^{p^e}\bmod\ell\)，取 \(\epsilon\in\mu_3\) 使 \(\epsilon^{p^e}=\rho^2\)，恒等式 \((\epsilon u)^{p^e}-v^{p^e}=s/\gamma\) 在此为 \(\rho v^{p^e}\)。再用
\[
 \left(\frac{N_Fu}{N_Fv}\right)^{p^e}=\frac{\eta-\rho^2}{\eta-\rho},
 \qquad (N_Fu)^{p^e}-(N_Fv)^{p^e}=(s/g)(c-b)
\]
的第一个局部式及第二个整数式，前稿的乘积与相减计算保持不变，得到末式。这些步骤不要求 \(u+v\) 为 \(p\) 次幂，也不要求 \(-u/v\) 在该处为本原根。[两幂轴的恒等式及标记分层，第 1、2、4 节](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md) · [正则偶权与单项剩余行](SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md)

所以满足以下任一条件时，**整条 \(U_a\) 的全部有理素因子都在 \(H_1/K\) 完全分裂**：

- \(s\in\mathbf Q^{\times p}\)，或 \(g\) 是整数 \(p\) 次幂。
- \(2^t\ne1,\ 3^t\ne1\bmod p\)。
- \(g\) 的三外重数均为 \(p\) 倍，并且 (1) 的三个条件没有同时成立。就素指数而言，第 1 节给出一个密度一的统一充分集合。

第二项来自圆分单位范数的分布系数 \((2^t-1)(3^t-1)\)。第三项中 \(\gamma/\bar\gamma\in F^{\times p}\)，(2) 因而要求 \((3^t-3)\psi_\ell(\gamma)=0\)；若 \(3\nmid g\) 则落入第一项。所用判据适用于每颗素的原标记；因 \(H_1/\mathbf Q\) 正规，一颗有理素的全部 \(K\) 上素同时分裂。

对每个 \(1\le j\le e\)，记 \(S_j\) 为 \(-u/v\bmod\ell\) 的阶恰为 \(p^j\) 的全部 \(\ell\mid U_a\)，\(n_\ell=v_\ell(U_a)\)。在该层另选 \(\zeta_p\mapsto(-u/v)^{p^{j-1}}\) 的 \(K\) 素 \(\mathfrak l_{\ell,j}\)。令 \(\Theta:\mathrm{Cl}(K)\to\mathbf Z/p^{c_0}\) 为整个 \(-d\) 权循环分量的字符。整数
\[
 N_{E/K}\bigl(u^{p^{j-1}}+\zeta_p v^{p^{j-1}}\bigr)
\]
是 \(K\) 的代数整数，其主理想恰为 \(\prod_{\ell\in S_j}\mathfrak l_{\ell,j}^{n_\ell}\)：不同 \(p\) 次根给互素线性因子，且 \(u^{p^e}+v^{p^e}\) 在每颗分裂素只取一个 \(F\) 取向。故
\[
                     \sum_{\ell\in S_j} n_\ell \Theta(\mathfrak l_{\ell,j})
                                      =0\bmod p^{c_0}.                 \tag{3}
\]
假设整轴已在 \(H_1\) 分裂。若在 \(S_j\) 有一颗 \(p\nmid n_\ell\) 的素在 \(H_2\) 不分裂，则该层必有**第二颗**重数同样素于 \(p\)、在 \(H_2\) 同样不分裂的有理素。不同层提供的见证互异。这是 (3) 除以 \(p\) 后一个非零项无法独自相消的结果。更一般，若 \(v_p(n_q)=w<c_0\)，且同层其它素的重数全是 \(p^R\) 的倍数，\(R>w\)，则
\[
        \Theta(\mathfrak l_{q,j})\equiv0\pmod{p^{\,\min(c_0,R+1)-w}}. \tag{4}
\]
这里 \(c_0-w\) 的截断来自模 \(p^{c_0}\) 等式中除去 \(n_q\) 的 \(p\) 部。因此可以在同一个反例的多个非空层分别提升；所比较的是各层有向理想的完整重数。\(S_0\) 中 \(-u/v=1\)，不能据此定义同样的非平凡 \(\zeta_p\) 标记。

**公因子两个取向。** 在原标记 (2) 的非零处，令 \(v=\psi_\ell(\gamma)\ne0\)，\(u=(3^t-1)/2\bmod p\)。对 \(E(\sqrt[p]\gamma,\sqrt[p]{\bar\gamma})/E\)，固定 \(K\) 取向而交换 \(F\) 的两个取向，其 Frobenius 在两根上的乘子指数分别为 \(v(1,u),v(u,1)\)。这是 (2) 及 \(F\)-共轭固定 \(\mu_p\) 的结果。若 \(3^t\notin\{3,-1\}\bmod p\)，行列式 \(v^2(1-u^2)\ne0\)，故两个取向联手生成整座 \(C_p^2\) 扩张的 Galois 群；这同时证明两根类在整体线性独立。若 \(3^t=3\)，两个取向均检出有理数 \(g\)，均在反圆分比 \(\gamma/\bar\gamma\) 上分裂。若 \(3^t=-1\)，两个取向均在 \(g\) 上分裂，却在 \(\gamma/\bar\gamma\) 上给一对互为相反数的非零读数。这一划分可在非零二阶位所强迫的精确 \(p\) 倍重数素上使用。

## 3. 穿过两个退化因子的单素第二位公式【本稿推导】

回到深度三单例，并取此前 \(q\mid ND_1\) 的标记 \(K\) 素 \(\mathfrak l_q\)。已知 \(q\equiv1\bmod 3p^3\)，且 \(\mathfrak l_q\) 在 \(K\) 上**所有仅可能在 \(p\) 分歧的初等阿贝尔 \(p\) 扩张中**分裂。此强条件由一个在野素当地可开根、在其余素只有该标记有非 \(p\) 倍赋值的虚单位配对得到。[单例的全虚单位互反，第 1 节](SECOND_CASE_SINGLE_MARKED_PRIME_RECIPROCITY_AND_NORM_DIFFERENCE.md)

对 \(a=1,\ldots,p-1\) 选整数 \(c_a\equiv a^{-t}/(p-1)\bmod p\)，并置
\[
 c(Z)=\prod_{a=1}^{p-1}\left(\frac{1-Z^a}{1-Z}\right)^{c_a},
 \quad C=c(\zeta_p),\quad K_2=\mathbf Q(\zeta_{p^2}),\quad
 C_i=c(\zeta_{p^2}^{(1+p)^i}),\quad
 \Pi=\prod_{i=0}^{p-1} C_i^{\,1-pi}.
\]
取 \(\xi_2\) 为模 \(q\) 本原 \(p^2\) 次根，要求 \(\xi_2^p=\xi=\zeta_p\bmod\mathfrak l_q\)，以它约化 \(\Pi\)。\(\theta\) 按 \(C\) 的 Kummer 线定标，即令 \(\theta\bmod p\) 为 \(\sqrt[p]C\) 的乘子相对 \(\zeta_p\) 的指数。则
\[
 \boxed{\quad \theta(\mathfrak l_q)/p
                =\log_\xi\left(\Pi^{(q-1)/p^2}\bmod q\right).\quad}    \tag{5}
\]
括号中属于 \(\mu_p\)；任一满足上述条件的 \(\xi_2\) 给同一值。右边只涉及 \(p,t,q\) 及原标记，在 (1) 的双退化情形也适用。原 \(q\) 在 \(H_2\) 完全分裂当且仅当该剩余值为一。

证明先构造仅在 \(p\) 容许分歧的循环提升。令 \(\tau\zeta_{p^2}=\zeta_{p^2}^{1+p}\)，\(\Gamma=\langle\tau\rangle=\mathrm{Gal}(K_2/K)\)。圆分分布给 \(N_{K_2/K}(C_0)=C\)。因 \(K(\sqrt[p]C)=H_1\) 不分歧，而 \(K_2/K\) 在野素全分歧，\(C\) 在 \(K_2\) 仍非 \(p\) 次幂。因此 \(C_0,\ldots,C_{p-1}\) 在 \(K_2^\times/K_2^{\times p}\) 线性独立。确实，\(\mathbf F_p[\Gamma]=\mathbf F_p[T]/T^p\)，其中 \(T=\tau-1\)；任何非零关系的生成理想含 \(T^{p-1}=\sum_{i=0}^{p-1}\tau^i\)，将使 \(C\) 为 \(p\) 次幂。模 \(p^2\) 次幂也得到自由的 \((\mathbf Z/p^2)^p\) 子模：先模 \(p\) 约化一个关系，再将系数除以 \(p\)，剩下可能的 \(\mu_p\) 因子在 \(K_2\) 中已是 \(p\) 次幂。

在 \(K_2(z_0,\ldots,z_{p-1}),\ z_i^{p^2}=C_i\) 中，将 \(\tau\) 提升为循环置换 \(z_i\mapsto z_{i+1}\) 的阶 \(p\) 自同构，末项回到 \(z_0\)。所取自由性保证可以任意选择这些根，单项式基及其乘法关系验证给出的自同构。置 \(W=\prod_i z_i^{1-pi}\)。\(W\) 在 \(K_2\) 上生成循环 \(p^2\) 次扩张 \(L\)，因为其指数向量本原。指标移位后
\[
              1-p(i-1)\equiv(1+p)(1-pi)\bmod p^2.
\]
故 \(\tau W/W^{1+p}\in K_2^\times\)，\(L/K\) 正规。又 \(\tau\) 在 \(\mu_{p^2}\) 上也取 \(1+p\) 次幂，因此它在 \(\mathrm{Gal}(L/K_2)\) 上的共轭作用平凡。随之 \(\mathrm{Gal}(L/K)=C_{p^2}\times C_p\)。\(\prod z_i^p=\sqrt[p]C\) 属于 \(L\)（与 \(W^p\) 只差 \(K_2\) 元），且被所选 \(\tau\) 固定。故固定 \(\tau\) 的子域 \(H^\sharp/K\) 是 \(H_1\) 的一个循环 \(p^2\) 次提升。圆分单位在全部 \(p\) 外位置是单位，故 \(H^\sharp/K\) 至多在 \(p\) 分歧。这一构造用的是 Kummer 线的圆分特征下降；一般的循环嵌入问题可参阅 Mináč–Swallow，本处给出了所需单位、补群和首层。[Mináč–Swallow，循环商的 Galois 嵌入问题](https://arxiv.org/abs/math/0309090)

选 \(H^\sharp\) 与 \(H_2\) 的特征在 \(H_1\) 上同一定标；两者之差是 \(p\) 乘一个仅在 \(p\) 容许分歧的初等字符。它在 \(\mathfrak l_q\) 上为零。因此 \(H^\sharp\) 在 \(\mathfrak l_q\) 的第二位就是原普通 \(H_2\) 的第二位。因 \(q\) 在 \(K_2/K\) 分裂，后者可用 \(W\) 的 \(p^2\) 次幂剩余符号在 \(K_2\) 的一次素读取。\(q\) 在 \(H_1\) 分裂使普通指数是 \(p\) 的倍数，故用 \(\xi\) 取对数即为除以 \(p\) 后的值。换 \(\xi_2\) 相当于作用一个 \(\tau^k\)，它固定 \(\mu_p\) 并平凡作用于 \(\mathrm{Gal}(L/K_2)\)，从而 (5) 不变。

在导言的单例，合并前稿的带权式还有同层等式
\[
 \log_\xi\big(\Pi^{(q-1)/p^2}\bmod q\big)
      =\frac1{n_q}\sum_{\substack{\ell\mid ND_1\\v_p(n_\ell)=1}}
          \frac{n_\ell}{p}\,\psi^{\,\mathrm{根}}_\ell(y)\quad\bmod p.   \tag{6}
\]
右边每个 \(\psi^{\,\mathrm{根}}_\ell\) 以 \(-x/y\bmod\ell\) 为本原根，保留原 \(x+\zeta_p y\) 的标记。相较于 (2) 使用的 \(\eta\)，这是根式的标记；把 (2) 直接用于 (6) 而遗漏换标会改变系数。[根式标记的符号与二阶等式](SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md)

在 (1) 的剩余情形且 \(g\) 的三外重数均为 \(p\) 倍时，(6) 还能只用有理底数三计算。三上公因子至多重数一，\(F\) 类数一，且各三外素只取一个取向，故 \(g=3w^p,\ [\gamma]=[1-\rho]\) 于 \(F^\times/F^{\times p}\)。由 \((1-\rho)^2=-3\rho\) 知 \(2\psi_\ell^{\rm 根}(\gamma)=\psi_\ell^{\rm 根}(3)\)。记 \(\eta=(-x/y)^{j_\ell}\bmod\ell\)；前稿 (2) 给 \(a_\ell j_\ell^t=\psi_\ell^{\rm 根}(\gamma)\)。所以
\[
  \frac{\theta(\mathfrak l_q)}p=-\frac1{2n_q}
      \sum_{\substack{\ell\mid ND_1\\v_p(n_\ell)=1}}
          \frac{n_\ell}{p}\,j_\ell^{-t}\,\psi_\ell^{\rm 根}(3) \quad\bmod p. \tag{8}
\]
特别地，若所有精确 \(p\) 倍重数素的 \(\operatorname{ord}_\ell(3)\) 都没有取得 \(\ell-1\) 的整个 \(p\) 部，原 \(q\) 在 \(H_2\) 分裂。反之若非零，必有实际 \(\ell\ne q\) 满足 \(v_p(\operatorname{ord}_\ell(3))=v_p(\ell-1)\ge2\)。在 \(q\) 自身却有严格不等式 \(v_p(\operatorname{ord}_q(3))<v_p(q-1)\)，因为 \(m\) 在三上可开根的互反定理已经给出 \(3\) 在 \(q\) 可开根。这使同一有理整数在两颗指定重数的轴素上具有相反的首层剩余行为。[原标记的符号值](SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md) · [三上也可用的单例互反](SECOND_CASE_SINGLE_MARKED_PRIME_RECIPROCITY_AND_NORM_DIFFERENCE.md)

复算以 588 组小素数的实际剩余域核对范数、移位与提升的幂指数，其中 43 组在首层分裂，40 组在所构造的循环提升中有非零第二位。例如 \(p=7,t=4,q=2647\) 和 \(p=7,t=2,q=4999\) 以程序的最小正系数代表、原根取向得到第二位 \(4,1\)。这些例子只检验循环提升的有限域读数，没有 A 型或费马坐标假设。对 (1) 的零密度边界，(5)、(6)、(8) 给出三种同层读数，尚未从坐标恒等式推出它们对每个候选都为零。[单素第二位与独立密度因子的复算](verify_primary_cyclic_lift_and_common_orders.py)

在首层只能从伪单位而非已知圆分单位取得的 D 型情形，后稿亦已给出理想修正、一次野素定标和多标记公式。A 型同一族范数相容字符同时决定该奇权的全部普通层。[任意伪单位根式和多素的普通读数](SECOND_CASE_SATURATED_NORM_LIFT_AND_THE_FINITE_MIRROR_LINE.md)
