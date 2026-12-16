# 第一情形最深根理想的共轭类与原余因子的幂深度

设 \(a^p+b^p+c^p=0\) 为本原第一情形解，\(K=\mathbf Q(\zeta_p)\)，\(\mathcal A=\mathrm{Cl}(K)\{p\}\)。沿三条循环边写 \(X_i=B+A\zeta_p\)，并令
\[
 W_i^p=N_{K/\mathbf Q}X_i,\qquad
 d_i=\min_{q\mid W_i}v_p(v_qW_i),\qquad
 \mathfrak b_i^{p^{d_i+1}}=(X_i),\qquad C_i=[\mathfrak b_i]^- .
\]
这里 \(W_i>1\)，\(\mathfrak b_i\) 为整理想。每一条 \(A\not\equiv B\bmod p\) 的边都满足
\[
 d_i\ \le\ \frac{v_p(h^-)-i(p)}{n_1}
 \ <\ \frac{\log_p(2p)+\frac{p-1}{4}\log_p(p/24)-i(p)}{n_1},
 \qquad n_h=\max\{n\ge0:h n(n+1)\le p-4\}.                 \tag{1}
\]
利用同一边在有理素数 \(2,3\) 处的剩余阶，还能把该边 \(d_i\) 的纯数值上界改进到 \(O(\sqrt p/\log p)\)。六点轨道中至少有一条指定边满足 \(d_i=O(p^{1/3}/\log p)\)，显式常数见 (14)。式 (1) 则保留了实际类数及不规则指标数；当 \(d_i=0\) 时仍得 \(C_i,\sigma_2 C_i,\ldots,\sigma_{n_1}C_i\) 生成 \((\mathbf Z/p)^{n_1}\)。非二次六点轨道还有三个幂深度的联合界及一个由这些共轭类生成的直和。\(i(p)\) 表示不规则偶指标数。由第一情形已发表的有限排除可取 \(p>500000\)。[原余因子与最深根理想的定义](FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md) · [有限排除的范围](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)

## 1. 局部矩阵选出有确切阶的普通理想类

令 \(y_i=-A/B\bmod p,\ t_i=-y_i/(1-y_i),\ \eta_i=\omega(y_i)\)。对奇 \(3\le k\le p-2\) 取普通类群上的同态 \(\Lambda_k:\mathcal A\to\mathbf Q_p/\mathbf Z_p\)。记 \(E_k\) 为 Teichmüller 特征 \(\omega^k\) 的幂等元，\(J_k(z)=E_kz/E_k\zeta_p\)，并设
\[
 f_{ki}=\tfrac12 J_k\log\frac{1-\eta_i\zeta_p}{1-\eta_i\zeta_p^{-1}} .
\]
普通类群同态的定义及原边同余给
\[
 \Lambda_k(\sigma_b C_i)
  =\frac{\omega(b)^k f_{ki}}{p^{d_i+1}}\pmod{\mathbf Z_p},
 \qquad f_{ki}\equiv \kappa_k(t_i)\pmod p,\quad
 \kappa_1(t)=t,\quad\kappa_{k+1}(t)=t(1-t)\kappa'_k(t).      \tag{2}
\]
为核对所有奇权上的第二式，\(f_{ki}\bmod p\) 的有限和为
\(-\sum_{a=1}^{p-1}a^{k-1}y_i^a/(1-y_i)\)。在 \(\mathbf F_p(Y)\) 中对 \((1-Y^p)/(1-Y)-1\) 施 \((Y\partial_Y)^{k-1}\) 后代 \(Y=y_i\)，因 \(k\ge2\)，所得有限和除以 \(-(1-y_i)\) 即
\(- (Y\partial_Y)^{k-1}(1/(1-Y))|_{Y=y_i}\)。由 \(t=-Y/(1-Y)\) 有 \(Y\partial_Y=t(1-t)\partial_t\)，且 \(-1/(1-Y)=t-1\)，从而得 (2)。前一式的单位核、普通类群上的良定性及 \(r_i=-A/B\) 换成 \(\eta_i\) 所需的精度见原根稿式 (2)–(3)。[普通类群的奇字符](FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md#1-在同一个普通类群上计算三条边)

**命题一。** 选取若干共轭列 \(L=\{(i,b)\}\)。若矩阵
\[
       M_{k,(i,b)}=b^k\kappa_k(t_i)\in\mathbf F_p,
             \qquad 3\le k\le p-2,\ k\ {\rm odd}
\]
有列秩 \(|L|\)，则在普通类群负部中有
\[
     \big\langle\sigma_b C_i:(i,b)\in L\big\rangle
       \simeq\bigoplus_{(i,b)\in L}\mathbf Z/p^{d_i+1},       \tag{3}
\]
其中各直和基就是所列的理想类。若 \(\sum z_{ib}\sigma_b C_i=0\)，取一组给可逆子式的行，对原关系施以相应的 \(\Lambda_k\)。式 (2) 表明提升矩阵 \((\omega(b)^kf_{ki})\) 将列向量 \((z_{ib}/p^{d_i+1})\) 送入整数格。该方阵的行列式为 \(p\) 进单位，其逆也保全整数格，故每一项 \(p^{d_i+1}\mid z_{ib}\)。反向由 \((X_i)=\mathfrak b_i^{p^{d_i+1}}\) 成立。此证明容许各条边深度不同，也容许 \(\Lambda_k\) 有核。

令 \(H=\sum_i\mathbf Z_p[\mathrm{Gal}(K/\mathbf Q)]C_i\)。全体 \(\Lambda_k\) 的联合像还有下述精确公式。按上述奇 \(k\) 取直和，则
\[
 (\Lambda_k)_k(H)\simeq
 \bigoplus_k\mathbf Z/p^{e_k},\qquad
 e_k=\max_i\big(d_i+1-v_p(f_{ki})\big)_+ .                   \tag{4}
\]
每一坐标由三个数 \(f_{ki}/p^{d_i+1}\) 生成，且 \(E_k H\subset H\) 使不同坐标可分别取值，证毕。若所有这些权的正镜像 \(\mathcal A_{p-k}\) 为零，相应的 \(\Lambda_k\) 在 \(\mathcal A_k\) 上单射，故 (4) 也是 \(\bigoplus_k E_kH\) 的同构式。以三点轨道为例，\(y=-1\) 给出所有 \(f_k=0\)，另两条边的 \(y=2,1/2\) 使两个 \(f_k\) 恰好互为负数。因此在每个正镜像为零的奇权上，两条非对角边的类满足 \(E_k C_{\rm shallow}=-p^{d_{\rm deep}-d_{\rm shallow}}E_k C_{\rm deep}\)，且 \(E_k C_{\rm diag}=0\)。这同时给出了任意共轭后的等式。

## 2. 三个幂深度如何共同占用负类数

令 \(S_i=\{k:\kappa_k(t_i)\ne0,\ 3\le k\le p-2,\ k\ {\rm odd}\}\)。置 \(S=\bigcup_iS_i\)，对 \(k\in S\) 置 \(\mu(k)=\max_{i:k\in S_i}d_i\)。由 (2)，\(E_k C_i\) 在 \(k\in S_i\) 时有确切阶 \(p^{d_i+1}\)。该权对应的不规则指标为 \(p-k\)。Herbrand–Ribet 给每个其余不规则指标至少一个类数因子 \(p\)，从而
\[
 v_p(h^-)\ge i(p)+\sum_{k\in S}\mu(k),\qquad
 \sum_{k\in S}\mu(k)=\sum_{\ell=1}^{\max_i d_i}
          \left|\bigcup_{i:\,d_i\ge\ell}S_i\right| .           \tag{5}
\]
更细地，若右侧在第 \(\ell\) 层的并集有 \(r\) 个元素，\(p^\ell\mathcal A^-/p^{\ell+1}\mathcal A^-\) 至少有 \(r\) 维，因为每个不同的 \(k\) 都给一个阶至少 \(p^{\ell+1}\) 的循环因子。

现给 (3)、(5) 可直接采用的秩。每条非对角边的 \(b=1,\ldots,n_1\) 列独立。若轨道有六点，称有一个参数满足 \(u^2-u-1=0\) 时为二次轨道。在非二次六点轨道，任取 \(h=1,2,3\) 条边，取每条边的 \(1\le b\le n_h\)，则这 \(hn_h\) 列独立。在二次六点轨道，写三个逆对为 \(u,u^{-2},-u\) 的逆对，三边各取 \(b\le n_3\)，在 \(u^{-2}\) 的边删除偶 \(b\) 后得到 \(3n_3-\lfloor n_3/2\rfloor\) 个独立列。

为核对从有理函数到 (2) 的秩，写 \(M_0=p-4,\ T=e^z\)。每个 \((i,b)\) 使用
\[
 \log\frac{1-t_i+t_i T^b}{1-t_i+t_iT^{-b}}-2t_ib\log T .
\]
它的奇次 \(3\le k\le M_0\) 的 \(z^k\) 系数是 \(2b^k\kappa_k(t_i)/k!\)，至 \(M_0+1\) 的其余系数为零。所有所用阶数小于 \(p\)。假设有列关系，对相应线性组合施 \(T\partial_T=\partial_z\)。其在 \(T=1\) 至少有 \(M_0+1\) 阶零点，因为 \(T-1=z+O(z^2)\)。清分母后的次数至多 \(2\sum_{(i,b)} b\)，由各窗口不超过 \(M_0\)。因此得到有理恒等式，亦即
\[
 \sum_{(i,b)}c_{ib}\,T\partial_T
    \log\frac{T^b-y_i}{T^b-y_i^{-1}}=\text{常数}.             \tag{6}
\]
两种函数相差符号的情形可逐边改变 \(c_{ib}\)。对单边 \(y_i\ne-1\)，取最大有效 \(b\) 并取阶为 \(b\,\mathrm{ord}(y_i)\) 的根 \(\rho\) 满足 \(\rho^b=y_i\)。可从模 \(\mathrm{ord}(y_i)\) 的本原指数提升而得这样的根。在 \(\rho\) 只有该项有单极点，因为对较小 \(j\) 有 \(\mathrm{ord}(\rho^j)>\mathrm{ord}(y_i)\)。于是 \(c_{ib}=0\)，与取法矛盾。

多边情形使用六点极点分类。特别说明 \(h=2\) 的预算：在**有理函数域**先看三条边从 \(1\) 到 \(n_h\) 的完整初段。在无平方重合时，各最高阶留数的独立性只需 \(b<p\) 及既有的第一情形底数二排除。在有三次型平方重合时，对完整初段以 \(R_{u^2,2j}=R_{u,j}+R_{-u,j}\) 换列，换列后各最高阶组均独立；此步骤同样只需 \(n_h<p\)。所以 (6) 无非常数列之间的关系，其任意两条边的子集也无关系。这里只在已选两条边上推导 (6)，故清分母只计两条边。当三族本身为二次轨道时，低阶偶列的删除和剩余各组的独立性由同一极点分类直接给出。这一区分使三次型换基无需在局部增加预算。[同阶留数及单极点](FIRST_CASE_TIED_POLE_RESIDUES.md) · [三次换基与二次轨道准确列数](FIRST_CASE_DYADIC_ORBITS.md#2-三次型平方重合可以保留全部列) · [非二次六点轨道余下情形及有限算术排除](FIRST_CASE_FULL_THREE_ORBIT_RANK.md)

非二次六点轨道中，把幂深度降序记为 \(D_1\ge D_2\ge D_3\)。由三次分别可选一、二、三族的秩，
\[
 \sum_{k\in S}\mu(k)\ \ge\
 n_1(D_1-D_2)+2n_2(D_2-D_3)+3n_3D_3 .                       \tag{7}
\]
理由是每一层的活动并集至少有该层矩阵的秩那么多行。三边同取 \(n_3\) 时，(3) 给 \(\bigoplus_{i=1}^3(\mathbf Z/p^{d_i+1})^{n_3}\)。二次轨道对边 \(j\) 删去了 \(\lfloor n_3/2\rfloor\) 列，故从非零子式的一个非零排列项匹配各行和列，可得
\[
       \sum_{k\in S}\mu(k)\ge n_3\sum_i d_i-\lfloor n_3/2\rfloor d_j . \tag{8}
\]
这些界作用于实际的普通负部理想类，与正类群的消失无关。

## 3. 与标记素分裂及类数上界的联合推论

对六点轨道，(5) 的第一式可以加强为
\[
 v_p(h^-)\ \ge\
 i(p)+\max\left\{102+\sum_{k\in S}\mu(k),\
                  152(1+\min_i d_i)\right\}.                          \tag{9}
\]
对每个奇 \(3\le k\le205\)，已有结果给至少一边活动及全部三边的标记素在 \(U_{p-k}\) 开根。取该权具有最大活动深度 \(\mu(k)\) 的边。若 \(\mathcal A_{p-k}=0\)，则 \(\mathcal A_k\) 循环，标记的 Artin 字符使该边最深根类位于 \(p\mathcal A_k\)：理想的素因数仍是原标记，仅把各重数同时除以 \(p^{d_i}\)。故 \(|\mathcal A_k|\ge p^{\mu(k)+2}\)。若 \(\mathcal A_{p-k}\ne0\)，奇伪单位局部化在此权非零，反射给 \(\mathrm{rk}_p\mathcal A_k=1+\mathrm{rk}_p\mathcal A_{p-k}\ge2\)。与阶 \(p^{\mu(k)+1}\) 的元素合用也得同一结论。故全部 \(102\) 项可逐项再加一位。在 \(3\le k\le305\) 的 \(152\) 项上，已有证书仅需保证至少一条活动边在该权的所有标记开根。用这条边的深度 \(d_i\ge\min_i d_i\) 仍给至少 \(p^{2+\min d_i}\)，即 (9) 的第二项。在较高的五十项上直接使用最深活动边需要另证其分裂。[连续 \(102\) 项及三边低权消失](FIRST_CASE_CLASS_SQUARE_BLOCK.md#2-六点轨道的-102-个指定分量) · [截至 \(305\) 的逐项活动、分裂交集证书](FIRST_CASE_FILTERED_SIDE_SQUARES.md#3-六点轨道的连续高指标)

在三点轨道，两条非对角边的活动集相同，记作 \(S_*\)，令 \(D=\max_{\rm nondiag}d_i\)。已有固定整数证书给前 \(2524\) 个奇权至少 \(2523\) 个活动，且单族秩给 \(|S_*|\ge n_1\)。于是
\[
 v_p(h^-)\ \ge\ i(p)+\max\{2523,\ D\max(n_1,2523)+101\}.             \tag{10}
\]
在 \(3,\ldots,205\) 的 \(102\) 个奇权中，至多一个不活动，其余权上最深边的标记均开根，给额外 \(101\) 位，故该加数可与 \(D|S_*|\) 叠加。若 \(p\nmid h^+(K)\)，三边在全部圆分单位上均分裂，每个 \(k\in S_*\) 均得 \(p^{D+2}\mid|\mathcal A_k|\)，从而 \(v_p(h^-)\ge i(p)+(D+1)\max(n_1,2523)\)。[三点轨道的有序 Bell 数证书及正类群条件](FIRST_CASE_FILTERED_SIDE_SQUARES.md#2-三点轨道的有序-bell-数)

最后采用经典相对类数公式及奇特征的平方和。若 \(S_\chi=\sum_{a=1}^{p-1}a\chi(a)\)，则 \(\sum_{\chi\ {\rm odd}}|S_\chi|^2=(p-1)^2p(p-2)/12\)。在类数公式中对 \(|S_\chi|^2\) 用算术几何平均，得 \(h^-<2p(p/24)^{(p-1)/4}\)。对单边的 \(S_i\) 取 (5) 得 (1)。因 \(n_h=\sqrt{p/h}+O(1)\)，在非二次六点轨道中由 (7)、(9) 得
\[
 D_1+(\sqrt2-1)D_2+(\sqrt3-\sqrt2)D_3
          \le(1/4+o(1))\sqrt p,\qquad
 \sum_i d_i\le(\sqrt3/4+o(1))\sqrt p .                              \tag{11}
\]
第一式使用 (1) 给出的 \(D_i=O(\sqrt p)\) 来吸收整数取整误差。第二式也直接来自 (3) 的三族子群。二次轨道保留 (1)、(8)、(9)。三点轨道的对角边 \(y=-1\) 在这些奇对数上的值恒零，(1) 仅约束另两条边。现有界仍容许所有非对角边取 \(d_i=0\)，所以没有由此得到一般第一情形的矛盾。[类数上界的正交性证明](LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md#1-经典类数界提供多少正则权重) · [Gras 对第一情形圆分局部方法的分析](https://arxiv.org/abs/1103.4458)

## 4. 同一条边的有理素数给出更小的幂深度

非对角边有 \(p\nmid AB(A+B)(A-B)\)，而其中每个有理素因子 \(q\) 满足
\[
                    q^{p-1}\equiv1\pmod{p^{d_i+2}}.                    \tag{12}
\]
原边的权一规范根在 \(q\mid A,B,A+B,A-B\) 的剩余分别给一颗本原 \(p\) 次单位根的高次根，因而在大小 \(q^{\mathrm{ord}_p(q)}\) 的剩余域中得到阶 \(p^{d_i+2}\) 的元素。非对角条件正是 \(A\pm B\) 两项所用的相位非零条件。[四个整数的逐素结论，式 (4a) 前](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md#1-一个剩余类中的唯一零点)

**引理。** 若不同素数 \(q_1,\ldots,q_h\ne p\) 均满足 \(q_j^{p-1}=1\bmod p^s\)，令 \(I\) 为这些数在 \(\mathbf F_p^\times/\{\pm1\}\) 生成的群阶，则
\[
 s\log p\le\log 2+
 \left(\frac{2^hh!\,I\prod_{j=1}^h\log q_j}{\binom{2h}{h}}\right)^{1/h},
                 \qquad I\le(p-1)/2.                                  \tag{13}
\]
证明。将 \(\mathbf Z^h\) 送到该群，\(x\mapsto\prod q_j^{x_j}\)，核格的余体积为 \(I\)。令 \(x_j^+=\max(x_j,0),\ x_j^-=\max(-x_j,0)\)，取对称凸体
\[
 \max\left(\sum x_j^+\log q_j,\sum x_j^-\log q_j\right)\le L.
\]
在有 \(a\) 个正坐标的每一卦限，两组坐标分别给单形，因此总体积等于
\[
 \frac{L^h}{\prod_j\log q_j}
 \sum_{a=0}^h\frac{\binom ha}{a!(h-a)!}
 =\frac{\binom{2h}{h}}{h!\prod_j\log q_j}\,L^h .
\]
取体积大于 \(2^h I\)。半个凸体的体积大于一个基本区域，将其平移到基本区域有两点重合，其差是原凸体内的非零格点。这给出互素整数 \(N=\prod q_j^{x_j^+},\ M=\prod q_j^{x_j^-}\)，二者不同且均至多 \(e^L\)，并有 \(N/M=\epsilon\bmod p,\ \epsilon\in\{1,-1\}\)。由假设 \(N/M\) 是模 \(p^s\) 的 \((p-1)\) 次单位根。每个非零剩余类有唯一这种提升，所以 \(p^s\mid N-\epsilon M\)。该非零整数的绝对值至多 \(2e^L\)。令 \(L\) 从上方趋于临界值即得 (13)。

对于任何 \(A,B\)，\(2\) 和 \(3\) 都整除 \(AB(A+B)(A-B)\)，因为模二、三的非零元素均为 \(\pm1\)。在六点轨道三条边都非对角。若 \(5\nmid abc\)，三个坐标在 \(\mathbf F_5^\times/\{\pm1\}\) 的两个类内至少有两个相等，所以其公共边同样含有 \(q=5\)。若 \(5\mid abc\)，含这个坐标的两条边已经满足；剩下的一条由费马等式有 \(A^p=-B^p\bmod5\)。因 \(\gcd(p,4)=1\)，得 \(A=-B\bmod5\)。于是对下式第二行，只要 \(5\mid abc\)，每条非对角边均满足，其中也包括三点轨道的两条非对角边。分别代入 (13) 得
\[
 \begin{aligned}
 (d_i+2)\log p
 &\le \log2+\sqrt{\tfrac23(p-1)\log2\log3}
 &&\text{每条非对角边},\\
 (d_i+2)\log p
 &\le \log2+\big(\tfrac65(p-1)\log2\log3\log5\big)^{1/3}
 &&\text{每条另有 }5\mid AB(A+B)(A-B)\text{ 的非对角边}.
 \end{aligned}                                                         \tag{14}
\]
这里的 \(d_i\) 为同一个 \(W_i\) 的幂深度。将 (14) 作用于六点轨道中的一条边无需假定 \(5\mid abc\)。若另有其他已知素因子，(13) 可直接加入；对于给定 \(p\)，(13) 的精确 \(I\) 还可直接由模 \(p\) 的乘法阶计算。第一行比先前 \(p^{d_i+2}\le3^{\varphi(p-1)}\) 的代数范数界有更低的增长阶。一般反证仍需排除小深度，尤其是 \(d_i=0\)。

仅由原方程在某个固定小素数处的约化，强制出现的底数到此为止。对于 \(7\le q<p\) 的任一素数，在 \(\mathbf F_q\) 取三个 \(p\) 次幂 \(1,2,-3\)，其和为零且两两不互为正负。因 \(p\) 次幂是 \(\mathbf F_q^\times\) 的自同构，三个对应的根仍两两不互为正负，故每一条边的四因子积都可与 \(q\) 互素。对有限多个这样的 \(q\) 可用中国剩余定理同时指定这三组坐标剩余。对 \(q=5\) 的三个 \(p\) 次幂取 \(1,1,-2\)，则只有前两坐标间的边得到 \(5\)。要强迫第四个固定底数或使 \(5\) 在所有三边起作用，还需要整方程的其他信息。

## 5. 独立核算

对非正则指数 \(p=37\)，GitHub 的一份 Lean 手稿给出另一条可逐项检查的第一情形反证。其 Sophie Germain 定理要求一颗素数 \(q\) 使模 \(q\) 的非零 \(p\) 次幂没有相差一的两项，且 \(p\) 本身不是 \(p\) 次幂。取 \(q=149\)，模 \(149\) 的非零 \(37\) 次幂是四次单位根，即 \(\{1,44,105,148\}\)。它们没有相差一的两项，而 \(37^4\equiv39\pmod{149}\)。故任何假想本原解都须有 \(37\mid abc\)，这与第一情形相矛盾。这一核对针对固定提交的定理假设与模算术；一般 \(p\) 使用这一判据仍须证明合适的 \(q\) 存在。[Sophie Germain 定理的 Lean 源文](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat/SophieGermain.lean#L207-L211) · [指数 37 的代入](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat/ThirtySeven/FirstCase.lean#L15-L58)

同一判据也给出一个超出 \(2^{64}\) 的非正则指数的逐项反证。取
\[
       p=26\,315\,271\,553\,053\,477\,373,\qquad
       q=64p+1=1\,684\,177\,379\,395\,422\,551\,873 .
\]
由 \(B_{36}=-p/1919190\)，\(p\) 是非正则指数。两数的素性可用完全分解的 Lucas 判据核实。\(p-1=2^2\cdot3\cdot7\cdot17\cdot41\cdot59\cdot743\cdot8011\cdot1279877\)，所列因子可试除验素。对 \((m,g)=(p,29),(q,3)\)，均有 \(g^{m-1}=1\bmod m\)，且对每颗 \(r\mid m-1\) 有 \(\gcd(g^{(m-1)/r}-1,m)=1\)。模 \(q\) 的非零 \(p\) 次幂组成 \(64\) 元群 \(U=\{3^{pi}:0\le i<64\}\)。逐项求余给出 \(U\cap(1+U)=\varnothing\)，且 \(p^{64}\equiv1337181669320227406881\not\equiv1\bmod q\)。[确定性素性、Bernoulli 递推及 64 项剩余的复算](verify_first_case_deepest_ideal_orbits.py)

为说明这两个有限检验如何导出矛盾，假设存在第一情形本原点。其每条边的和 \(A+B\) 与余因子 \((A^p+B^p)/(A+B)\) 互素，因为可能的公素只有 \(p\)，而费马式给 \(p\nmid A+B\)。两因子因而都是带符号的整数 \(p\) 次幂。若 \(q\nmid abc\)，由费马式除以一个坐标的 \(p\) 次幂并换号，便在 \(U\) 中得到相差一的两项。故重排后 \(q\mid c\)，且 \(q\nmid ab\)。从 \(a+c,b+c\) 为 \(p\) 次幂可知 \(a,b\bmod q\in U\)。若 \(a+b\not\equiv0\)，则 \(a/b\) 和 \((a+b)/b\) 在 \(U\) 中相差一，故 \(a+b=0\bmod q\)。此时边余因子约化为 \(p a^{p-1}\)；该余因子与 \(a\bmod q\) 都是非零 \(p\) 次幂，于是 \(p\bmod q\in U\)，与上面的 \(p^{64}\) 值矛盾。这里排除的是给定指数的第一情形。式 (1)–(14) 对不具这张辅助素证书的指数依旧给出限制。

对 \(11\le p\le149\) 的素数，分别用累积量多项式求导与有限傅里叶和计算了 \(100348\) 个首位。模 \(p\) 的行消元检验了 \(2166\) 组非对角单边、\(993\) 组非二次双边、\(331\) 组非二次三边及 \(15\) 组二次轨道删列，每组均取得上述列数。另在 \(p=13,31,61,97\) 直接将 \(1-\eta\zeta^b\) 提升到模 \(p^3\) 的整群环取对数，用不同算法核对 \(\omega(b)^k f_{ki}\)，再通过整数 Smith 标准形计算深度 \(0,1,2\) 的三个局部像的合群。四例的阶 \(p,p^2,p^3\) 各自分别出现 \(1,2,3,5\) 次。这些是随意选取的有限域斜率和局部整数矩阵。普通理想类的存在及 (3) 在假想费马解上的应用由 (2) 和极点证明给出。[共轭矩阵与混合阶数组复算](verify_first_case_deepest_ideal_orbits.py)

对 (12)–(14)，程序另验模二、三的所有坐标对以及模五的全部 \(50\) 个带指数类三元组。在 \(7\le p\le149\) 的素数和 \(1093,3511\) 上，对 \(\{2,3\}\)、\(\{2,3,5\}\) 共 \(68\) 个格逐一枚举临界高度内的有符号整数关系，并在实际共同提升精度上检查整除。例如 \(p=3511\) 的三底数像阶为 \(1755\)，有 \(24576+1=7\cdot3511\)，其中 \(24576=2^{13}\cdot3\)。所以仅这条关系已排除三底数同时提升到 \(3511^2\)。
