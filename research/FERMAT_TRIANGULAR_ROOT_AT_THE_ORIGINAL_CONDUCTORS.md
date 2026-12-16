# 三角形主元在每一颗原导子上的范数阶

设 \(a^p+b^p+c^p=0\) 是本原非零整数解，\(p\ge11,\ H=v_p(c)\ge3\)。取 \(t\ge1,\ j\ge t+2,\ m=j-1,\ F=\mathbf Q(\eta),\ \eta=\xi^p,\ \operatorname{ord}\xi=p^j,\ \alpha^p=\eta-1,\ L=F(\xi,\alpha),\ \zeta=\xi^{p^{j-1}}\)。令 \(g=(p-1)/2,\ S=pg,\ D=a^p\eta+b^p,\ \rho=D/(1-\eta)\)，置
\[
 A_i=a\zeta^i\alpha-c,\quad B_i=b\zeta^i\alpha/\xi+c,\quad Z_i=a\zeta^i\xi+b,
 \quad {\mathcal D}(U)=\prod_{i=0}^{p-1}U_i^i .
\]
考察[三角形主元](FERMAT_TRIANGULAR_DIVISOR_OF_THE_THREE_LINEAR_FORMS.md)的任一选择
\[
 R^p=\frac{{\mathcal D}(B){\mathcal D}(Z)}
              {{\mathcal D}(A)\prod_i(\zeta^i\xi-1)^i}.
\]
原三根合成域为 \(\mathcal P=L(\sqrt[p^t]{h_a},\sqrt[p^t]{h_b},\sqrt[p^t]{h_0})\)，原余因子 \(W_a,W_b,W_0\) 的素支撑分别在 \(b,a,c\) 的非 \(p\) 部分，且两两不交。记 \(d(q)=v_p(v_qW_s)\) 对 \(q\mid W_s\)，\(d_s=\min_{q\mid W_s}d(q)\)。\(\mathcal P/L\) 的群为 \(G=\prod_s C_{p^{(t-d_s)_+}}\)。在 \(q\mid W_s\) 的上素，其余两条原根式完全分裂，\(v(h_s)\) 的 \(p\) 赋值为 \(d(q)\)；各域在此对 \(\mathbf Q\) 的底变换 \(L/\mathbf Q\) 不分歧。[原三根及其局部分解群](FERMAT_SIDE_RATIO_AND_THE_THREE_ORIGINAL_RADICALS.md#3-三根合成域的局部到全局障碍及一个可精确计算的元素)

**定理。** 假定 \(m\ge\max_{q\mid W_aW_bW_0}n_q,\ n_q=v_p(q-1)\)。令 \(c_*\) 是 \(L\) 的复共轭，\(V=R/c_*R\)。则每颗 \(q\mid W_s\) 都分别有一颗 \(L\) 上素，使 \(R\) 或 \(V\) 在该处的剩余模 \(p^t\) 次幂有满阶 \(p^t\)。两元分别在这些原导子上的当地 Artin 元都生成整个 \(G\)。因此
\[
\operatorname{ord}_{\,L^\times/N_{M/L}(M^\times)}R=\exp\operatorname{Gal}(M/L)
 \quad\text{对 }\mathcal P/L\text{ 的任意中间域 }M;                    \tag{1}
\]
\[
 \operatorname{ord}_{\,L^\times/N_{M/L}(M^\times)}V
             =\exp\operatorname{Gal}(M/L)
 \quad\text{对任意中间域 }M.                                          \tag{2}
\]
特别 \(R\) 在任何非平凡中间域都没有全局范数原像，两元的 \(\exp\operatorname{Gal}(M/L)\) 次幂却都从该域取得全局范数原像。对于循环域，这个指数就是扩张次数。

## 1. 每颗素上的剩余公式

对给定 \(q\mid W_aW_bW_0\)，取 \(F\) 上素 \(Q\)，令 \(K=\kappa(Q),\ \theta=\bar\eta\)。有 \(K=\mathbf F_{q^f},\ f=p^{m-n_q},\ v_p(|K^\times|)=m\)。\(\theta\) 为本原 \(p^m\) 次根，其在 \(K^\times/K^{\times p}\) 的类为基。定义 \(k\in\mathbf F_p\) 使
\[
                       [\theta-1]=k[\theta]\quad\text{于 }K^\times/K^{\times p}.
\]
取共轭 \(Q,\bar Q\) 并识别它们的剩余域，后一处的参数是 \(1-k\)，因为 \(\theta^{-1}-1=-(\theta-1)/\theta\)。在 \(\mathbf F_q\) 就能判定 \(k\)。事实上 \(\theta_0=\theta^f\) 为本原 \(p^{n_q}\) 次根，\(N_{K/\mathbf F_q}(\theta-1)=\theta_0-1,\ N_{K/\mathbf F_q}\theta=\theta_0\)；用 \(\theta_0-1,\theta_0\) 的模 \(p\) 次幂类代替即得同一 \(k\)。这里 \(q\) 的共轭轨道是 \(\theta\mu_f\)，有限域乘法群的范数将生成元送到生成元。

在 \(L/F\) 的每颗 \(P\mid Q\)，\(K'=\kappa(P)\) 对 \(K\) 的次数是 \(p\)，因为 \(\theta\) 不能在 \(K\) 取 \(p\) 次根，而 \(L/F\) 的群指数为 \(p\) 且在此不分歧。其 Frobenius 群有唯一生成元使 \(\bar\xi\mapsto\bar\zeta\bar\xi\)，相应地 \(\bar\alpha\mapsto\bar\zeta^k\bar\alpha\)。范数在 \(K'^\times/K'^{\times p^t}\to K^\times/K^{\times p^t}\) 是同构。各 \(\mu_p\) 在 \(K\) 可取 \(p^t\) 次根，因为 \(m\ge t+1\)。因此下式计算出每颗上素的完整剩余类，其中右边在 \(K^\times/K^{\times p^t}\) 取值
\[
 [N_{K'/K}\bar R]=[(\bar\rho/\theta)^g]\,
 \begin{cases}
    [\bar D^{\,g}/{\mathcal D}(\bar A)]&k=0,\\
    [{\mathcal D}(\bar B)/(-\bar D/\theta)^g]&k=1,\\
    1&k\notin\{0,1\}.
 \end{cases}                                                        \tag{3}
\]
确实 \(\bar A_i,\bar B_i,\bar Z_i,\bar\zeta^i\bar\xi-1\) 的标签分别被平移 \(k,k-1,1,1\)。当标签移动，范数就是全体标签的乘积 \(\bar D,-\bar D/\theta,\bar D,\theta-1\)。四族都按这一乘积计会给 \(N(\bar R^p)=(\bar\rho/\theta)^S\)。固定时，范数应是该项自身的 \(p\) 次幂，逐项替换并取 \(p\) 次根就得 (3)。根选择只相差可忽略的 \(\mu_p\)。所用的各项均是单位，因为 \(q\nmid pC_j\)，其中 \(C_j=\Phi_{p^j}(a,-b)/p\)。

在原导子上，普通项和真正需要的校正如下。表中省略上横，并在取 \(g\) 次幂以前列出普通项。

| 素所在的支撑 | \(\rho/\theta\) | 可能的非平凡校正 |
|---|---|---|
| \(q\mid W_a,\ b=0\bmod q\) | \(a^p/(1-\theta)\) | \(k=0\) 时的 \(A\) 项 |
| \(q\mid W_b,\ a=0\bmod q\) | \(b^p/(\theta(1-\theta))\) | \(k=1\) 时的 \(B\) 项 |
| \(q\mid W_0,\ c=0\bmod q\) | \(-a^p/\theta\) | 两项恒为一 |

前两行用到退化为常数的因子全积为该常数的 \(p\) 次幂。第三行 \(D=a^p(\theta-1)\)，两个因子族都为 \(U_i=\zeta^i U_0\)，有 \(\sum i^2=0\bmod p,\ {\mathcal D}(U)=(U_0^p)^g\)。

普通项还可稳定计算。置 \(m_0=\max(t,n_q),\ f'=p^{m-m_0},\ \theta_1=\theta^{f'}\)，将 (3) 向 \(\mathbf F_q(\theta_1)\) 取范数。模 \(p^t\) 的剩余商仍同构。表中的普通项只需将 \(\theta\) 换为 \(\theta_1\)，\(a^p,b^p\) 换为 \(a^{pf'},b^{pf'}\)，因为根单位在这一段的轨道仍为 \(\theta\mu_{f'}\)。当 \(m-m_0+1\ge t\) 时两个坐标幂的类都为一。因此普通项在给定 \(q,t\) 只需有限的底层剩余域。分裂时的 \({\mathcal D}(\bar A)\) 或 \({\mathcal D}(\bar B)\) 由 (3) 在 \(K\) 内直接计算。

**未到稳定层的原素。** 若所给 \(q\) 有 \(m<n_q\)，则 \(\eta,\xi\) 已在 \(\mathbf F_q\) 全分裂。遍历本原 \(\theta\) 及其各个 \(p\) 次根 \(x=\bar\xi\)。若 \(\theta-1\) 在 \(\mathbf F_q\) 不能开 \(p\) 次根，剩余次数为 \(p\)，Frobenius 固定 \(x\)，并循环移动 \(\bar\alpha,\bar\alpha/x\) 的标签。将 \(R^p\) 取范数再取根，得到模 \(\mu_p\) 的等式
\[
        N_{\kappa(P)/\mathbf F_q}\bar R
        =(-1/x)^S\,\prod_{i=0}^{p-1}
                       \left(\frac{a\bar\zeta^i x+b}{\bar\zeta^i x-1}\right)^i .
                                                                         \tag{3a}
\]
若 \(\theta-1\) 可在 \(\mathbf F_q\) 开根，全部分支都在素域内。对每个根 \(y=\bar\alpha\)，将 \(R^p\) 的定义直接代入 \((x,y)\)，算
\[
             (\overline{R^p})^{(q-1)/p^{t+1}}
                         =\bar R^{(q-1)/p^t}.                          \tag{3b}
\]
在 (3a) 取通常的 \(p^t\) 次剩余字符，或在 (3b) 直接取乘法阶，就给出每一颗素的完整阶。此处用到了 \(n_q\ge j\ge t+2\)，范数在剩余幂商上仍为同构。

因此对任意 \(j\ge t+2\) 和任一循环根式 \(M=L(\sqrt[p^t]{h}),\ h=\prod_s h_s^{v_s}\)，仍有一个逐素的确切公式。记 \(p^{b_P}=\operatorname{ord}[\bar R]_{\kappa(P),p^t}\)，由 (3)、(3a)、(3b) 计算。记 \(p^{e_*}\) 为各 \(\ell\mid C_j\) 在 \(\xi=-b/a\) 的指定标记上 \([\bar h^{\,v_\ell C_j}]_{\mathbf F_\ell,p^t}\) 的最大阶。则
\[
 \log_p\operatorname{ord}_{\,L^\times/N_{M/L}M^\times}R
 =\max\left(e_*,\
      \max_{\substack{s,\ q\mid W_s\\P\mid q}}
                   (b_P-d(q)-v_p(v_s))_+\right).                     \tag{3c}
\]
野处为范数，\(\ell\mid C_j\) 的全部非零赋值只在三角形各点，原导子处则由驯符号及支撑互素逐项得到 (3c)。其余素上扩张不分歧且 \(R\) 为单位，故循环的 Hasse 范数定理给出该等式。特别要得到稳定定理，对每个 \(s\) 只需一颗达到 \(d_s\) 的素满足 \(n_q\le m\)；其他导子仍可原样代入。

## 2. 两个主元的满阶分支

在 \(K^\times/K^{\times p}\) 用 \([\theta]\) 作基。对 \(R\)，中央行在每颗上素给指数 \(-g\)。对 \(q\mid W_a\)，\(k\ne0\) 时指数为 \(-gk\)。对 \(q\mid W_b\)，\(k\notin\{1,-1\}\) 时指数为 \(-g(1+k)\)。每一对共轭素至少有一颗满足相应的非零条件，因为 \(k\mapsto1-k\) 把 \(\{1,-1\}\) 送到 \(\{0,2\}\)。一个模 \(p\) 非零的类在模 \(p^t\) 自有满阶。

对于 \(V=R/c_*R\)，可取 \(c_*\alpha=-\alpha/\xi,\ c_*\xi=\xi^{-1}\)。在 \(P\) 上取 \(\bar R\) 与共轭素处 \(R\) 的剩余之比，并把两个底域用共轭识别；单位根中的不确定性仍为零幂类。中央表的比为 \(\theta^{-2g}\)，在每颗素上都有满阶。对于两侧，在 \(k\notin\{0,1\}\) 时两个共轭素都只用普通项，其比由表直接给 \((-\theta^{-1})^g,(-\theta^{-3})^g\)，均非 \(p\) 次幂。

若 \(\{k,1-k\}=\{0,1\}\)，则该对的一颗上需加真正的分裂校正，另一颗上校正恒一。取前者。改变其 \(P\) 使固定的 \(A_i\) 或 \(B_i\) 的标签循环移动一步；全部 \(p\) 种分支都存在，因为固定根在 \(K\) 中，另一个独立方向惰性。循环移位满足
\[
                 {\mathcal D}(U_{\bullet+1})/{\mathcal D}(U)
                       =U_0^p/\prod_iU_i .
\]
\(W_a\) 的分裂校正因此每步在模 \(p\) 幂类增加 \([D]=[\theta]\)，\(W_b\) 的分裂校正每步增加 \(-[-D/\theta]=[\theta]\)。共轭素上的普通项并不随分支改变。故 \(V\) 在这 \(p\) 颗上素的指数遍历整个 \(\mathbf F_p\)，其中 \(p-1\) 颗非零。同一论证给 \(R\) 在真正分裂处也恰有 \(p-1\) 颗满阶分支。

取 \(d(q)=d_s\) 的 \(q\)，该侧非平凡时在满阶分支上驯 Artin 元在第 \(s\) 坐标有阶 \(p^{t-d_s}\)，因为范数测试元是单位，驯符号把其剩余字符指数乘以 \(v_P(h_s)\)。其他两坐标在该处完全分裂。因此这些当地 Artin 元按三坐标生成 \(G\)。投影到任一商群后仍是生成族，所得当地阶的最小公倍数就是商群的指数。对循环 \(M\) 用 Hasse 范数定理即得 (1)。对于 (2)，\(c_*V=V^{-1}\)。原三根域及其每个商的分解群均循环，且复共轭在整体 Hasse 范数障碍群上作用平凡，因此处处当地为范数的反单位必是全局范数。对 \(V\) 的相应次幂应用此结论即得 (2)。[非循环三根域对反单位的全局范数判据](FERMAT_SIDE_RATIO_AND_THE_THREE_ORIGINAL_RADICALS.md#3-三根合成域的局部到全局障碍及一个可精确计算的元素)

三角形主元在野素处是整座原三根域的当地范数。在指定原导子上，(3) 已单独给出各个非平凡循环方向所允许的最大障碍阶。这样的结果与 (1) 相容；要由这些原像推出矛盾，尚须从原整数独立取得它在原导子处更深的开根或范数原像。[三角元的全范数与野符号](FERMAT_TRIANGULAR_DIVISOR_OF_THE_THREE_LINEAR_FORMS.md#7-三角形主元的全范数与野符号) · [逐剩余域验算](verify_triangular_original_conductors.py)

逐项复算直接用 \(R^p\) 的四个加权乘积，分别计算 \(R\) 及 \(R/c_*R\) 的剩余字符。五组稳定层 \((p,q,m)\) 涵盖 \(p=5,7,11\)，共比较 8412 组分支与层数，核对 92 个需校正的纤维及 184 个含分裂校正的共轭比较。第二侧另有 46 个 \(k=-1\) 的普通纤维，在这些纤维上 \(R\) 的确不能达到满阶；共轭纤维给出定理所需的分支。在 \(m<n_q\) 的三组实例中另将 (3a)、(3b) 与实际根或实际剩余范数比较，共核对 345 个分裂分支与 309 个惰性分支。

## 3. 逐处循环时的全局范数指数

**引理。** 设 \(E/k\) 是数域的有限阿贝尔扩张，\(G_1=\operatorname{Gal}(E/k)\) 的指数 \(e\) 为奇数，\(\mu_e\subset k\)，且每个分解群循环。则
\[
                         k^{\times e}\ \subset\ N_{E/k}E^\times.       \tag{4}
\]
取 \(E=M,\ k=L\)。原三根域的所有分解群循环，其商仍然如此，且 \(e\mid p^t\)。由 (4)，(1) 的上界对非循环 \(M\) 也成立；第 2 节的实际导子已经给出相等的下界。以下直接证明 (4)。

置 \(A=\bigwedge^2G_1\)，在 \(G_1\times A\) 上定义乘法
\[
           (g,u)(h,v)=(g+h,u+v+\tfrac12g\wedge h).
\]
一半的系数有定义，因为 \(e\) 为奇数。双线性给结合律，交换子为 \(g\wedge h\)，所有幂满足 \((g,u)^r=(rg,ru)\)。所得群 \(\widetilde G\) 的指数恰为 \(e\)，交换子群等于中央的 \(A\)。把这个二余循环沿 \(G_k\to G_1\) 拉回，得到 \(H^2(k,A)\) 的类。每个当地像是循环群，任意两元素的外积均为零，故这个类处处为零。\(A\) 的每个循环直因子阶 \(d\mid e\)，可作为伽罗瓦模识别为 \(\mu_d\)。由 Kummer 正合列及 Brauer–Hasse–Noether 单射，当地全零即整体为零。因而 \(G_k\to G_1\) 有到 \(\widetilde G\) 的连续提升。它是满射，因为提升的像投满 \(G_1\)，其交换子遂生成 \(A\)。记所得伽罗瓦域为 \(\widetilde E\)。其最大阿贝尔子域为 \(E\)，各地分解群均阿贝尔，因为它们落在某个循环子群的原像内，而该原像中上述外积恒零。[Milne，局部不变量及整体 Brauer 群正合列](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=229)

以 \(J_E\) 表示伊代尔群，\(C_E=J_E/E^\times\)。对 \(x\in k^\times\cap N_{E/k}J_E\)，取 \(y\in J_E\) 满足 \(N_{E/k}y=x\)，定义
\[
                 \Phi(x)=\operatorname{Art}_{\widetilde E/E}(y)\in A .
\]
若 \(z\in J_E\) 的范数为一，在每个 \(k\) 的位置 \(v\)，有 \(\prod_{u\mid v}N_{E_u/k_v}z_u=1\)。取 \(\widetilde E\) 的一个 \(w\mid v\)。因 \(\widetilde E_w/k_v\) 阿贝尔，局部互反与范数的相容性把这一等式送成相应各局部 \(A\) 值的乘积为一。把别的上素搬到 \(w\) 时只产生共轭作用，它在中央的 \(A\) 上平凡。因此 \(\Phi\) 与 \(y\) 的选择无关。主伊代尔的整体 Artin 为一，故 \(\Phi\) 降到 Hasse 范数障碍群 \(\mathfrak K(E/k)=(k^\times\cap N_{E/k}J_E)/N_{E/k}E^\times\)。

这个映射为满射。给定 \(a\in A\)，先由 \(\widetilde E/E\) 的整体互反取 \(y\in J_E\) 有 Artin 值 \(a\)。范数限制定理给 \(N_{E/k}C_E=N_{\widetilde E/k}C_{\widetilde E}\)，故 \(N_{E/k}y=x\,N_{\widetilde E/k}z\)，其中 \(x\in k^\times,\ z\in J_{\widetilde E}\)。以 \(y/N_{\widetilde E/E}z\) 代 \(y\) 就在同一 \(a\) 上得到了范数 \(x\)。另一方面，Tate 的范数障碍定理将 \(\mathfrak K(E/k)\) 的对偶识别为 \(H^3(G_1,\mathbf Z)\) 在各分解群上限制为零的部分。由于各分解群循环，这个部分就是全群；有限阿贝尔群的 \(H^3(G_1,\mathbf Z)\) 是 \(\operatorname{Hom}(A,\mathbf Q/\mathbf Z)\)。故 \(|\mathfrak K(E/k)|=|A|\)，满射 \(\Phi\) 是同构。[Milne，第 VIII 章定理 4.8，伊代尔类的范数限制](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=251) · [Frei、Loughran、Newton 的 Tate 定理陈述，定理 6.1](https://arxiv.org/pdf/1508.02518#page=34)

任取 \(x\in k^\times\)。\(\widetilde E\) 的当地分解群均阿贝尔且被 \(e\) 消去，所以当地互反给 \(x^e\in N_{\widetilde E/k}J_{\widetilde E}\)。几乎所有处均可取单位作原像。对一个这样的伊代尔原像先取到 \(E\) 的范数，便得到定义 \(\Phi(x^e)\) 的 \(y\)，其 Artin 平凡。由刚证的单射知 \(x^e\in N_{E/k}E^\times\)，即 (4)。

这个证明给出了本项目所需的 Schur 覆盖比较。一般比较定理见 Drakokhrust, *On the complete obstruction to the Hasse principle*, Amer. Math. Soc. Transl. (2) **143** (1989), 29–34, Theorem 1，亦见 Opolka, *Zur Auflösung zahlentheoretischer Knoten*, Math. Z. **173** (1980), Satz 3。Hoshi、Kanai、Yamasaki 的定理 4 明列假设为数域中 \(k\subset K\subset L\subset\widetilde L\)，\(L,\widetilde L\) 在 \(k\) 上伽罗瓦，所对应的中央扩张核 \(A_0\) 满足 \(A_0\cap[\widetilde G,\widetilde G]\simeq H_2(G,\mathbf Z)\)；结论是总障碍等于相对于该塔的首障碍。上面已对本引理直接证明所需方向，即 \(k^\times\cap N_{\widetilde E/k}J_{\widetilde E}\subset N_{E/k}E^\times\)。[覆盖定理的编号、假设和首障碍定义](https://mathweb.sc.niigata-u.ac.jp/~hoshi/Algorithm/Norm1ToriHNP/HNP.html) · [Opolka 对数域范数指数与表示群的研究](https://www.jstor.org/stable/2048393)
