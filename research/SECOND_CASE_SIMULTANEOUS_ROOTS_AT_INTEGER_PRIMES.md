# 同一颗原整数素因子上的多组实根

设 \(p\ge5,\ K=\mathbf Q(\zeta_p),\ F=K^+,\ g=(p-1)/2\)，\(H=\mathbf F_p^\times/\{\pm1\}\)。在第二情形 \(a^p+b^p+c^p=0,\ p\mid c\) 的本原整数起点，写 \(h=v_p(c)\) 和 \(|a+b|=p^{ph-1}u^p\)。本稿证明，一组已在 \(F\) 开出的实范数比，对**同一个整数 \(u\)** 有比逐对检验更强的要求。任意指定其中至多 \(p\) 对，\(u\) 必有一颗素数，使得这些实根在同一实素理想处全部约化为非平凡的 \(p\) 次单位根。证明还给出这些素数按原重数计入 \(u\) 时的乘积下界。实类数不受限制。

## 1. 一组实根在同一高理想上的共同支撑

在任意规范化实态 \((A,B,D,X,M)\) 中，置 \(\kappa=2-\zeta-\zeta^{-1}\)、\(\mathfrak p=(\kappa)\)。记 \(J_0\) 为高根理想，\(J_i\) 为标签 \(i\in H\) 的非高根理想，\(H_0=\mathrm N J_0\)。所有范数均取绝对值。写 \(x_i=(2-\zeta^i-\zeta^{-i})^{-1}\)，有
\[
 n_i=(A+B)^2 x_i-AB,\quad (n_i)=D^2J_i^p,\qquad
 (A+B)=\mathfrak p^{Mp-g}D J_0^p,\quad M\ge2 .                     \tag{1}
\]
以下允许 \(D,J_0\) 非主。对每个 \(e=\{i,j\}\) 使 \(r_e^p=n_i/n_j\) 在 \(F\) 有根，选任一取向。这个根全正，逆根给相同的判据。若 \(\mathfrak q\mid J_0\)，当地共同归一化后 \(A+B\equiv0,\ AB\ne0\)，故 \(r_e^p\equiv1\bmod\mathfrak q\)。定义
\[
 I_e=\prod_{\mathfrak q\mid J_0,\ r_e\equiv1\bmod\mathfrak q}
                  \mathfrak q^{v_{\mathfrak q}J_0},\qquad
 C_M=2^{-(p-1)/p}p^{2M-1}.
\]
从此根得到的后继态右端为 \(J_0^2\)，高理想恰为 \(I_e^2\)。因为各处的原重数只会完整进入一个后继因子，且高因子的条件恰是 \(r_e\equiv1\)。[实态的式 (1)–(4) 与单步范数不等式 (4a)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

**单对的统一界。** 有
\[
                   \log\mathrm N I_e
             < \frac1p\big(\log H_0-g\log C_M\big).                   \tag{2}
\]
事实上各实嵌入下 \(AB/(A+B)^2\le1/4\)，且
\[
 \mathrm N(x_i-1/4)=1/(4^g p).
\]
后一式的分子来自 \((1+\zeta^i)(1+\zeta^{-i})\)，其范数是 \(\Phi_p(-1)=1\)，而 \(2-\zeta^i-\zeta^{-i}\) 范数为 \(p\)。由 (1) 得
\[
              \mathrm N J_i\ \ge\ C_M H_0^2                         \tag{3}
\]
对所有标签成立。为复核 (2) 中的严格号，在每个实嵌入对 \(1,r_e,\ldots,r_e^{p-1}\) 使用严格算术几何均值。由于 \(n_i-n_j=(A+B)^2(x_i-x_j)\ne0\)，每个嵌入下 \(r_e\ne1\)。取乘积并代入 (1) 和后继高理想式，即得前稿的
\[
           (\mathrm N J_i\,\mathrm N J_j)^g (\mathrm N I_e)^{2p}
                              < H_0^{2p}.
\]
代入 (3)，用 \(2g=p-1\)，得到 (2)。若每个实嵌入下 \(AB<0\)，可直接用 \(x_i-AB/(A+B)^2>x_i,\ \mathrm N x_i=1/p\)，所以 (2)–(4) 中的 \(C_M\) 可提高为 \(p^{2M-1}\)。所有坐标为 \((r,-1)\) 的实后继都满足这个符号条件。

**定理 1。** 给定 \(s\ge1\) 个实际实根。对 \(\mathfrak q\mid J_0\)，令 \(d(\mathfrak q)\) 数这 \(s\) 个根中约化为 1 的个数。任取整数 \(k\ge0\)，由满足 \(d(\mathfrak q)\le k\) 的标记按 \(J_0\) 原重数组成 \(J_{\le k}\)。则
\[
 \log \mathrm N J_{\le k}>
  \left(1-\frac{s}{p(k+1)}\right)\log H_0
                 +\frac{sg}{p(k+1)}\log C_M .                        \tag{4}
\]
证明只须给每个标记赋权 \(v_{\mathfrak q}(J_0)\log\mathrm N\mathfrak q\)。各标记的 \(d(\mathfrak q)\) 加权之和恰为 \(\sum_e\log\mathrm N I_e\)。在未计入 \(J_{\le k}\) 的素上 \(d(\mathfrak q)\ge k+1\)，由 (2) 得 (4)。特别当 \(s\le p,\ k=0\) 时，右端为正，至少有一颗同一的标记使全部指定根不等于 1。

## 2. 原整数中必须出现的素数与重数

整数起点有 \(M=gh,\ J_0=(u),\ H_0=u^g\)，记 \(C=2^{-(p-1)/p}p^{(p-1)h-1}>1\)。把满足「至少有一颗实素 \(\mathfrak q\mid\ell\) 使 \(d(\mathfrak q)\le k\)」的全部 \(\ell\mid u\) 按 \(v_\ell(u)\) 组成正整数 \(u_{\le k}\)。由 \(\sum_{\mathfrak q\mid\ell} f(\mathfrak q/\ell)=g\) 和 (4) 得
\[
                   u_{\le k}>u^{1-\theta}C^\theta,\qquad
                   \theta=\frac{s}{p(k+1)} .                        \tag{5}
\]
只要 \(k<s\)，每颗这样的 \(\ell\) 都有奇数阶 \(f_\ell=\operatorname{ord}_p\ell\)，因为某个实根在实剩余域中已经给出非平凡 \(p\) 次单位根。若同时指定的标签对集合在 \(\operatorname{Gal}(F/\mathbf Q)\) 下稳定，\(d(\mathfrak q)\) 在 \(\ell\) 的各上素相同。因此此时 (5) 计入的每颗有理素在其**全部**实标记上通过判据。特别可以同时指定两个已开根标签对的全部共轭，两条轨道合计至多 \(2g=p-1\) 对。

**定理 2。** 设 \(I\subseteq H\) 有 \(t\ge2\) 个标签，且 \(n_i/n_j\) 对一切 \(i,j\in I\) 在 \(F\) 可开根。置
\[
    s=\binom t2,\qquad k_*=\left\lfloor\frac{s-1}{p}\right\rfloor,\qquad
    L=t-k_*,\qquad \theta_*=\frac{s}{p(k_*+1)}\le1.                 \tag{6}
\]
在 \(u\) 中，有一批不同的奇数阶有理素，按原重数的乘积大于 \(u^{1-\theta_*}C^{\theta_*}\)。对其中每一颗，存在同一个标记，使 \(I\) 上至少 \(L\) 个相位互异。若 \(\binom t2\le p\)，全部 \(t\) 个相位互异。

具体地，固定 \(i_0\in I\) 并取 \(r_i^p=n_i/n_{i_0}\)。在 \(K\) 的标记 \(\mathfrak Q\) 上记 \(\bar r_i=\bar\zeta^{v_i}\)。实根唯一，故 \(n_i/n_j\) 的实根恰为 \(r_i/r_j\)，相位是同一组数的差 \(v_i-v_j\)。在 (5) 所取标记上最多有 \(k_*\) 对发生碰撞。任一重复组有 \(b\) 个指标时损失 \(b-1\) 个不同值，却产生 \(\binom b2\ge b-1\) 次碰撞，所以至少有 \(t-k_*\) 个不同值。对 \(\theta_*\le1\) 用 (5) 即得原整数乘积的下界。

可以直接从不规则指标选取 \(I\)。设 \(T\subseteq H\) 是所有实际偶权的共同核，或用全部不规则偶权的共同核作为其子群。在整数起点有 \(n_i=\sigma_i n_1\)，各实际范数比的类只含这些权，故同一 \(T\) 陪集中的任意比已有实根。亦可从任一已知首根得到这样的标签族。若 \(n_i/n_{\tau i}\) 可开根，取全部 Galois 共轭，再沿 \(\langle\tau\rangle\) 连乘，就能开出任一 \(\langle\tau\rangle\) 陪集内的全部比值。[整数首根的权分解与共同核](SECOND_CASE_FIRST_ROOT_AND_PRIME_DIVISOR_RANK.md#4-只使用整数起点和不规则谱的推论)

## 3. 同一标记必须在许多不同的下降域中分裂

本节取 \(p\ge7\)。给 \(m\in H\)，记前稿定义的非高素分裂域为 \(N_m\)。对 \(\mathfrak Q\) 定义
\[
           S(\mathfrak Q)=\{m\in H:\mathfrak Q
                         \text{ 在 }N_m/K\text{ 完全分裂}\}.
\]
若 \(p\nmid h(F)\)，定理 2 的每个标记必须满足
\[
   \{[v_i-v_j]: v_i\ne v_j,\ i,j\in I\}\subseteq S(\mathfrak Q),
       \qquad |S(\mathfrak Q)|\ge L-1.                               \tag{7}
\]
方括号在这里把非零相位取模正负。事实上根 \(r_i/r_j\) 的后继态取坐标 \((r_i/r_j,-1)\)。若相位差非零，同一素恰在此后继的标签 \([v_i-v_j]\) 上非高。逐次使用前稿的非高素定理得包含式。对不同相位构成的集合 \(P\subset\mathbf F_p\)，Cauchy–Davenport 给 \(|P-P|\ge\min(p,2|P|-1)\)。这里 \(|P|\le t\le g\)，去零并按正负成对即得 (7)。若省去 Cauchy–Davenport 的引用，也可取 \(d=|P|\)。假如差集至多 \(2d-2\) 元，把它补到 \(2d-2\) 元的集合 \(Z\)。多项式 \(\prod_{z\in Z}(X-Y-z)\) 在 \(P\times P\) 恒零，而 \(X^{d-1}Y^{d-1}\) 系数是 \((-1)^{d-1}\binom{2d-2}{d-1}\ne0\bmod p\)。逐变量除以 \(\prod_{u\in P}(X-u),\prod_{u\in P}(Y-u)\) 不改变这个最高总次数系数，余式却必为零，矛盾。[非高素的逐标签分裂定理](SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md#1-在一颗实际非高素处分裂的数域) · [Alon、Nathanson、Ruzsa 的多项式证明](https://web.math.princeton.edu/~nalon/PDFS/anrf3.pdf)

对任意实类数，定理 1、2 和 (5) 仍然成立。对其中另外在前稿的两层域 \(B/K\) 分裂的标记，(7) 也成立。[实类数未知时非高素的分裂定理](SECOND_CASE_UNCONDITIONAL_NONHIGH_PRIME_EXCLUSION.md)

若 \(I=i_0T\) 本身是一个陪集，还有可由 \(\ell\bmod p\) 检验的加法关系。对一颗奇数阶素，取 \(D_\ell=\langle\ell\bmod p\rangle\)，它嵌入 \(H\)，\(D_0=D_\ell\cap T\) 的元素用 \(D_\ell\) 中的唯一代表取值。对 \(a\in D_0\)，Frobenius 作用给
\[
                   v_{ai}=a v_i+v_{a i_0}.
\]
这是 \(\sigma_a r_i=r_{ai}/r_{ai_0}\) 在同一标记上的约化。若 \(|D_0|>1\)，这些仿射变换有共同不动点 \(z\)，因为它们交换且任一斜率异于 1 的变换只有一个不动点。于是 \(P-z\) 在 \(D_0\) 下稳定，只要相位不全相同，就含一条非零轨道 \(bD_0\)。同时 \(S(\mathfrak Q)\) 在 \(D_\ell\) 下稳定，因为 \(\sigma_\ell\mathfrak Q=\mathfrak Q,\ \sigma_\ell N_m=N_{\ell m}\)。故在 (7) 的假设下，\(S(\mathfrak Q)\) 还必须含有 \(bD_\ell(D_0-D_0)\) 的全部非零正负标签。这个条件可用于每一颗真正贡献非高因子的有理素，即使本处没有要求所有相位互异。

## 4. 整数实例及下降中的适用范围

在 \(p=421,\ J=\{240\}\) 上，整数起点的共同核有 30 个标签。取一个完整陪集，则 \(s=435,\ k_*=1,\ L=29\)。所以假想解的 \(u\) 中，在同一标记能同时使至少 **28** 个不同 \(N_m\) 分裂的有理素，按原重数的乘积严格大于
\[
                       u^{407/842} C^{435/842}.
\]
这里 \(421\nmid h(F)\) 已由单位行列式认证。此指数的两种情形已另行闭合。本例检验一般公式的强度。[421 的实类数证书与双情形证明](SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md)

在一般指数上，可用 (5) 排除整类 \(u\)。例如有三个同类标签时，把 \(u\) 中通过单标签检验、但在每个标记至多只使一个 \(N_m\) 分裂的素也剔除。其余合格素的幂积必须大于 \(u^{1-3/p}C^{3/p}\)，前提是 \(p\nmid h(F)\)。这一必需素数来自原整数本身。可用的分裂类型仍有无穷多。要由此完成一般下降，还须把这些共享同一组相位的素在后继射线类群中的总和确定下来。

在可以约束活跃射线标记的每颗素上，还能用这些相位差选取后继。若满足[按射线类重数选根的定理 (3)](SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md#2-有限射线计数及完整的选择判据)，每一步都可保持至少一对全局实根，因而在该条件下严格下降已经闭合。

## 5. 第一情形及第二情形另两边在分歧素处的精确判别

设 \(a,b\in\mathbf Z\) 互素，\(a+b\ne0\)，继续用 \(n_i=(a+b)^2x_i-ab\)。令 \(F_v=\mathbf Q_p(\zeta_p)^+\)，这里正号表示复共轭的不动域。对于 \(p\ge7\) 及**任何**不同的 \(i,j\in H\)，有
\[
                 n_i/n_j\in F_v^{\times p}
                     \quad\Longleftrightarrow\quad p\mid a+b .       \tag{8}
\]
在 \(K_{1-\zeta}\) 中判定的答案相同，因为上面二次扩张的范数把底域元素提升后再送回平方，且 \(p\) 为奇数。式 (8) 只讨论这组归一化的实范数。

若 \(p\mid a+b\)，设 \(v_p(a+b)=d\ge1\)，则 \(ab\) 为 \(p\) 单位，\(n_j\) 为 \(F_v\) 单位，且
\[
               v_{\mathfrak p}(n_i/n_j-1)=2gd-1\ge g+1 .
\]
这里 \((x_i-x_j)=\mathfrak p^{-1}\)，\(\mathfrak p\) 的赋值取 1。由于 \(v_{\mathfrak p}(p)=g<p-1\)，当地对数与指数把 \(1+\mathfrak p\) 的 \(p\) 次幂识别为 \(1+\mathfrak p^{g+1}\)，故可开根。

若 \(p\nmid a+b\)，令 \(y=ab/(a+b)^2\in\mathbf Z_p\)。在 \(\mathcal O_K/(1-\zeta)^{p-1}\) 中，\(p=0\)，每个单位的 \(p\) 次幂都是 \(\mathbf F_p^\times\) 的常数。置 \(w=\log(1+(\zeta-1))\)，取至 \(p-2\) 次的有限展开作参数。把极点消去后，\(p\ge11\) 时得到
\[
 -i^2w^2(x_i-y)
   =1+(y-1/12)i^2w^2+\frac{i^4}{240}w^4-\frac{i^6}{6048}w^6
       \pmod {w^7}.                                                   \tag{9}
\]
它来自 \(x_i=-1/(4\sinh^2(iw/2))\)。为严明精度，可先写成
\((w/(\zeta-1))^2 i^2\zeta^i/
 [(\zeta^i-1)/(\zeta-1)]^2+i^2w^2 y\)，其分母为单位，计算六阶只须指数和对数至七次，均可模 \(p\) 约化。特例 \(p=7\) 只取至四阶，所需最高五次也在容许精度内。这里 \(y\) 是有理 \(p\) 整数，约化为常数。

如果 \(n_i/n_j\) 可在 \(K_{1-\zeta}\) 开根，(9) 两行的比是常数，且常数项为 1，故所有已列系数相等。比较四阶和六阶，得 \(i^4=j^4,\ i^6=j^6\) 于 \(\mathbf F_p\)，相除即得 \(i^2=j^2\)，矛盾。在 \(p=7\) 处只用四阶，因 \(\gcd(4,6)=2\) 仍得 \(i=\pm j\)。这证明 (8)。

端点 \(p=5\) 的唯一标签对也可完全判定。当 \(5\mid a+b\) 时仍可开根。当 \(5\nmid a+b\) 时，\(x_1,x_2=(5\pm\sqrt5)/10\)，\(v_{\sqrt5}(n_2)=-1\)，所以
\[
 v_{\sqrt5}(n_1/n_2+1)=2v_5(a^2+b^2)+1 .
\]
该比约化为 \(-1\)，而 \(1+(\sqrt5)^3\mathcal O_{F_v}\) 恰是主单位的五次幂，故此时可开根当且仅当 \(5\mid a^2+b^2\)。例如 \(a=1,b=3\) 确有当地根。

在假想第一情形中，三个两两和均为 \(p\) 单位，所以从上述任何原整数边直接开归一化实范数比都被 (8) 排除。在第二情形中，只有与 \(p\mid c\) 相对的 \(a+b\) 通过此项当地检验。第一情形中另行校正单位或改用奇因子的路线仍须各自处理其幂类。

## 6. 每一个后继标签都必须得到原素

取任一实态中 \(t\ge2\) 个两两可开根的标签 \(I\)，沿用定理 2 的共同相位 \(v_i(\mathfrak q)\)。对每个原高标记 \(\mathfrak q\)，取 \(S_{\mathfrak q}\subset H\) 包含它能进入的全部后继非高标签。可恒取 \(H\)，在 \(K/F\) 惰性时取空集，也可用第 3 节的分裂检验。令 \(s_{\mathfrak q}=|S_{\mathfrak q}|\)，令 \(h_{\mathfrak q}\) 是该标记可出现的不同相位数的任一上界。则
\[
 \sum_{\mathfrak q\mid J_0}\min(t-1,s_{\mathfrak q},h_{\mathfrak q}-1)
                        \ \ge\ g\log_2 t .                            \tag{10}
\]
固定后继标签 \(m\)，遍历从 \(I\) 选取的全部开根对。所得各个 \(J'_m\) 的素支撑的并集至少有 \(\lceil\log_2 t\rceil\) 颗不同的原高标记。此处无需界定原素的重数。

**证明。** 对每对 \(i,j\in I\)，由相应实根产生的后继有非单位理想 \(J'_m\)。所以总有一颗原高标记 \(\mathfrak q\) 使 \([v_i(\mathfrak q)-v_j(\mathfrak q)]=m\)。在每个 \(\mathfrak q\) 上，只连接满足这个条件的标签对。其图是二分图。在 \(\mathbf F_p\) 上，差为 \(\pm m\) 的边组成一个 \(p\) 圈，而实际相位至多 \(t\le g<p\) 种。去掉至少一个点以后剩下若干条路径，重复同一相位不会妨碍二染色。对固定的 \(m\)，这些二分图的边合起来覆盖 \(I\) 的所有无序对。

对每颗 \(\mathfrak q\) 准备一个二进位。对标签 \(i\)，在它参与了边的图中指定其颜色，在其余图中允许两种颜色。所得位串集合的相对大小是 \(2^{-d_i(m)}\)，其中 \(d_i(m)\) 是 \(i\) 参与了至少一条边的图数。不同标签在某一图中直接相连，所以这些集合两两不交。于是 \(\sum_i2^{-d_i(m)}\le1\)，由算术几何平均得 \(\sum_i d_i(m)\ge t\log_2 t\)，并得关于不同原标记数的断言。再对全部 \(m\) 求和。对固定 \(\mathfrak q,i\)，其他相位与 \(v_i\) 的差至多给 \(\min(t-1,s_{\mathfrak q},h_{\mathfrak q}-1)\) 个不同非高标签。比较两边并约去 \(t\)，即得 (10)。

在整数起点，若 \(S_{\mathfrak q},h_{\mathfrak q}\) 按 Galois 作用选取，记同一有理素上这两个数为 \(s_\ell,h_\ell\)。于是
\[
 \sum_{\substack{\ell\mid u\\f_\ell\ {\rm odd}}}
          \frac{\min(t-1,s_\ell,h_\ell-1)}{f_\ell}\ \ge\ \log_2t.    \tag{11}
\]
奇数阶的每颗 \(\ell\) 给 \(g/f_\ell\) 个实标记。对固定 \(m\)，其中恰有 \(s_\ell/f_\ell\) 个标记的允许集合含 \(m\)，这是因为分解群稳定允许集合而 \(H\) 在全部标签上正则作用。因此还有 \(\sum_\ell s_\ell/f_\ell\ge\lceil\log_2t\rceil\)，和式仍限于这些奇数阶原素。

同一个覆盖也保留原重数。取 \(w_{\mathfrak q}=v_{\mathfrak q}(J_0)\log\mathrm N\mathfrak q\)。对每个固定 \(m\) 有
\[
 \sum_{\mathfrak q:\,m\in S_{\mathfrak q}} w_{\mathfrak q}>
      \frac{(t-1)\sum_{i\in I}\log\mathrm N J_i}{2p\lfloor t^2/4\rfloor}.            \tag{12}
\]
事实上对一对 \(i,j\) 的后继有 \(n'_m=r+(r-1)^2x_m>r\) 于每个实嵌入。由 \((r)=J_i/J_j,\ (n'_m)=J_j^{-2}(J'_m)^p\) 及 \(J'_m=\prod_{[v_i-v_j]=m}\mathfrak q^{2v_{\mathfrak q}J_0}\)，得该对在图中用到的总权严格大于 \((\log\mathrm N J_i+\log\mathrm N J_j)/(2p)\)。遍历全部对，每张二分图最多有 \(\lfloor t^2/4\rfloor\) 条边，即得 (12)。整数起点所有 \(\mathrm N J_i=R=\big((a^p+b^p)/(p(a+b))\big)^{1/p}\)，故在上述等变选择下，
\[
       \prod_{\ell\mid u,\ f_\ell\ {\rm odd}}\ell^{\,s_\ell v_\ell(u)}
               >R^{\,\binom t2/(p\lfloor t^2/4\rfloor)} .
\]
这里每颗 \(u\) 的素因子只取自己的剩余次数、允许标签数和原重数。[后继实理想分解及 \(R\)，第 1.1–1.3 节](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)
