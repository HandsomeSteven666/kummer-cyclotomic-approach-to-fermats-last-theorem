# D 型的范数修正、有限层镜像理想类及多颗标记素的普通读数

记 \(K=K_1=\mathbf Q(\zeta_p),\ K_r=\mathbf Q(\zeta_{p^r})\)，\(p\ge5\)，\(\omega\) 为 Teichmüller 特征。第二情形 D 型的奇权 \(-d\) 只有一个循环普通类群分量，其阶至少 \(p^2\)。实权 \(t=1+d\bmod(p-1)\) 也只有一个循环分量，记其阶为 \(p^b\)。令 \(e=v_p L_p(\omega^t,1)\)。前稿已证 \(e\ge b\ge1,\ e\ge2\)，并以 \(e>b\) 刻画饱和圆分单位是否生成奇权普通首层的根式。以下分别处理奇权的普通第二位和实权的全部普通位数。[D 型的实际谱](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [饱和单位与野素格，第 2 节](SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md)

## 1. 从任一首层伪单位构造循环提升【本稿推导】

设 \(H_1/K\) 为普通不分歧的循环 \(p\) 次扩张。取 \(H_1=K(\sqrt[p]U)\)，写 \((U)=\mathfrak a^p\)。这是因为 \(H_1\) 在各素无分歧，而野素 \((1-\zeta_p)\) 主，在 \(H_1\) 完全分裂。令 \(T=K_2,\ \tau\zeta_{p^2}=\zeta_{p^2}^{1+p}\)，理想延拓记 \(j\)，范数记 \(N\)。存在 \(v\in T^\times\) 满足 \(Nv=U\)：在野素 \(U\) 局部为 \(p\) 次幂，即为范数；在其余素，\(T/K\) 不分歧，单位全是范数，赋值也满足整除。循环 Hasse 范数定理给全局解。由 \(N((v)/j\mathfrak a)=1\)，在分式理想群取
\[
 (v)=j\mathfrak a\,\mathfrak B^{1-\tau},\qquad
 \mathfrak D=\mathfrak a/(N\mathfrak B),\qquad
 \Pi=\prod_{i=0}^{p-1}(\tau^iv)^{1-pi}.
 \tag{1}
\]
理想群的这个方程在每个分裂轨道上是零和向量的有限差分；惰性或分歧的单点轨道只剩零向量。则 \(H_1\) 有一个只在 \(p\) 容许分歧的循环 \(p^2\) 次提升，当且仅当 \([\mathfrak D]=0\) 于 \(\mathrm{Cl}(K)/p\)。特别地，若指定普通 \(H_2/K\) 存在，这项理想修正总可完成。在此情形取
\[
 (\gamma)\equiv\mathfrak D\bmod I_K^p,\qquad P=\Pi/\gamma^p.          \tag{2}
\]
这只需在普通类群取一个 \(p\) 倍原像并作主理想运算。由 \(\tau\) 的群环恒等式
\[
 (1-\tau)\sum_{i=0}^{p-1}(1-pi)\tau^i=p^2-p\sum_{i=0}^{p-1}\tau^i
\]
及 \(\sum(1-pi)\equiv p\bmod p^2\)，得到 \((\Pi)\equiv(j\mathfrak D)^p\bmod I_T^{p^2}\)。因此 (2) 的 \(P\) 在全部有限素均有 \(p^2\) 倍赋值。

为证明判据的两个方向，以 \(\zeta_{p^2}\) 将 \(T\) 上 \(v\) 的 Kummer 特征写作 \(\phi_v:G_T\to\mathbf Z/p^2\)，对平凡系数取余限制 \(\chi^\circ=\operatorname{cor}_{T/K}\phi_v\)。模 \(p\) 的 Kummer 余限制等于元素范数，所以 \(\chi^\circ\bmod p\) 是 \(U\) 的指定首层特征。限制回 \(T\) 时，Mackey 公式给余限制的各共轭之和；将根单位重新以原 \(\zeta_{p^2}\) 定标，第 \(i\) 个系数为 \((1+p)^{-i}\equiv1-pi\bmod p^2\)。故 \(\chi^\circ|_{G_T}=\phi_\Pi\)。若 (2) 可解，减去 \(p\chi_\gamma\)（\(\chi_\gamma\) 以 \(\zeta_p\) 定标）得到 \(\chi^\sharp\)；在 \(T\) 上即为 \(\phi_P\)。它在 \(T\) 的全部 \(p\) 外素不分歧，且 \(T/K\) 在这些素不分歧，故在 \(K\) 也一样。模 \(p\) 为非零，扩张的次数确为 \(p^2\)。反之，若已有这样的提升 \(\chi\)，则 \(\chi^\circ-\chi=p\chi_\gamma\) 对某个 \(\gamma\in K^\times\) 成立。于 \(T\) 的每颗温和素取惯性，得 \(v(P)\equiv0\bmod p^2\)。\(T/K\) 在 \(p\) 外的分歧指数一，遂得 (2) 在 \(p\) 外的理想同余；唯一野素是主理想，调整 \(\gamma\) 的野赋值即可补全。这也证明判据独立于 \(v,\mathfrak B\) 的选择。[Kummer 对偶与余限制](https://www.math.ucla.edu/~sharifi/notes/groupcoh-ch02.html) · [循环嵌入问题](https://arxiv.org/abs/math/0309090)

若 \(q\equiv1\bmod p^2\)，带标记素 \(\mathfrak l_q\) 在 \(K\) 上的全部仅在 \(p\) 容许分歧的初等阿贝尔 \(p\) 扩张中分裂，则普通 \(H_2\) 的特征 \(\theta\) 与 \(\chi^\sharp\) 在此同值，只需两者模 \(p\) 同一定标。因为差是 \(p\) 倍的 \(p\) 外不分歧初等特征。取 \(\xi_2=\zeta_{p^2}\bmod\mathfrak L\)，其中 \(\mathfrak L\mid\mathfrak l_q\)，\(\xi=\xi_2^p\)，则
\[
 \theta(\mathfrak l_q)/p=
  \log_\xi\!\left(P^{(q-1)/p^2}\bmod\mathfrak L\right).             \tag{3}
\]
此处若 \(P\) 的赋值非零，先除以当地均匀元的适当 \(p^2\) 次方再约化。所有选择给同一数。此前未修正的圆分公式是 \(U\) 有范数为它的已知上层圆分单位、且 \(\mathfrak a=\mathfrak B=(1)\) 的特例。旧稿还处理过预先指定上层除子的范数提升，其中的群环差分给出同一个 \(1+p\) 扭曲；(1)–(2) 此处容许自由选择上层除子，把全部温和处的障碍写成底域一个理想类。[A 型单素公式](SECOND_CASE_DOUBLE_DEGENERATION_AND_CYCLIC_LIFT_AT_ONE_PRIME.md) · [先指定除子的提升，第 4、5 节](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md)

在 D 型，\(e>b\) 时可取实际饱和单位为 \(U\)。若 \(e=b\)，则取实权 \(t\) 的阶 \(p\) 理想类的一个生成元，取根理想映到它的同权伪单位类 \(\alpha\)。令 \(u\) 为该权饱和真单位的模 \(p\) 生成元，\(\lambda\) 为野素同权局部幂类线上的任一非零线性坐标。此时 \(\lambda(u)\ne0\)，可直接取
\[
          [U]=[\alpha]-\frac{\lambda(\alpha)}{\lambda(u)}[u].        \tag{4}
\]
其理想类非零、野素读数为零，因此对应 \(-d\) 权唯一的普通首层。由已知普通 \(H_2\)，(1)–(3) 在这两种情形都有解，再无需假设饱和单位来自上层真单位的范数。一般 \(p\) 的理想类、范数方程及 (3) 的数值仍须按输入计算。

## 2. D 型所有有限层的准确镜像直线【本稿推导】

置 \(A_r^-=\mathrm{Cl}(K_r)\{p\}^{\omega^{-d}}\)。取 \(\tau\) 为 \(p\) 进圆分塔中在根单位上取 \(1+p\) 次幂的元；在每个有限层沿用同一符号。则
\[
  L_r=\{x\in A_r^-:\tau x=(1+p)x\}
       \ \simeq\ \mathbf Z/p^{\min(e,r)}.                            \tag{5}
\]
底域实权 \(t\) 的普通类域在其中给出的镜像子群 \(C_r\) 的阶恰为 \(p^{\min(b,r)}\)。特别当 \(e=b\) 时，**每一层的整个 \(L_r\) 均由底域这个普通分量给出**。当 \(e>b\) 时，首次额外的阶出现在 \(r=b+1\)，此后两群的指数为 \(p^{\min(e,r)-\min(b,r)}\)。

**射线类域解释。** 上式的群阶本身有直接的库莫尔证明。令 \(R^t\) 为 \(K\) 的最大仅在 \(p\) 容许分歧的阿贝尔 pro-\(p\) 群的 \(t\) 权。射线正合列中，野处局部单位格模整体单位的该权阶为 \(p^{e-b}\)，随后为阶 \(p^b\) 的普通实类群，故 \(|R^t|=p^e\)。与 \(R^t/pR^t\) 对偶的根式权为 \(-d\)：唯一野素的赋值没有该权，整体单位亦无该权，故其初等根式空间正好是 \(\mathrm{Cl}(K)[p]^{-d}\)，维数一。因此 \(R^t\) **本身循环**，其惯性是唯一的阶 \(p^{e-b}\) 子群。

任取 \(L_r\) 中生成一个阶 \(p^k\) 子群的类。在奇权 \(-d\)，取根理想使伪单位模 \(p^r\) 与该权的 \(p^r\) 挠理想类同构，得到唯一根式类。它定义的扩张 \(J/K_r\) 为 \(p^k\) 次，野素以外不分歧，且 \(J/\mathbf Q\) 正规。由 Kummer 对偶，\(\operatorname{Gal}(K_r/K)\) 在 \(\operatorname{Gal}(J/K_r)\) 共轭平凡，因为 (5) 中的作用与根单位作用相同。故 \(\operatorname{Gal}(J/K)\) 是中心循环核、循环商的阿贝尔 \(p\) 群。其上的 \(\Delta\) 作用良定；对 \(t\ne0\) 与平凡权作整幂等分解，把核的 \(t\) 权与圆分商的平凡权准确分离。所得 \(K\) 上的 \(p^k\) 次子扩张正是 \(R^t\) 的一个循环商。反之，每个这样的循环商在 \(K_r\) 上开根，其奇权根式在 \(p\) 外有 \(p^r\) 倍赋值，在唯一野素的赋值模 \(p^r\) 由非平凡 \(\Delta\) 权自动为零；根理想因而落入 \(L_r\)。\(K_r/K\) 是平凡权，与这个 \(t\) 权商无交。按根式的乘法作 Kummer 对偶，遂识别整个 \(L_r\) 与 \(R^t\) 的模 \(p^r\) 商的扭对偶。这单独证明 (5)，并将 \(e>b\) 时的额外部分定位到在野素分歧的真实扩张。以下再用岩泽主定理给出 \(L_r\) 的群环生成元。[射线群的局部单位格](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md) · [底域该格的准确指数](SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md)

先证明 (5)。令 \(X=\varprojlim_N A_r^-\)，\(\Lambda=\mathbf Z_p[[T]],\ T=\tau-1\)。唯一野素在圆分塔全分歧，故底层控制给 \(A_r^-=X/\Omega_rX\)，\(\Omega_r=(1+T)^{p^{r-1}}-1\)。该控制也可从极大不分歧阿贝尔扩张的群看出：圆分方向的惯性提升给出整个 \(\operatorname{Gal}(K_\infty/K_r)\)，杀掉此惯性并阿贝尔化只剩不分歧模的余不变商。底层奇权的秩一使 \(X\) 为整循环 \(\Lambda\) 模；负部无非零有限 \(\Lambda\) 子模。若 \(X=\Lambda/J\)，令 \((f)\) 为 \(J\) 的各高度一局部化的交，则 \((f)/J\) 是 \(X\) 的有限子模，因而 \(J=(f)\)。由 \(\mu=0\) 可取 \(f\) 为首一特征多项式。Mazur–Wiles 主定理在这个取向给 \(v_p f(p)=v_pL_p(\omega^t,1)=e\)，因为第 \(s\) 点的参数是 \((1+p)^s-1\)，而奇权是 \(1-t=-d\)。[底层控制、杯积与负权无有限子模](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md) · [Mazur–Wiles](https://doi.org/10.1007/BF01388599) · [Sharifi 对变量、特征与 \(L\) 值的定标](https://www.math.ucla.edu/~sharifi/publ/iwanot.pdf#page=6)

由此 \(A_r^-/(T-p)A_r^-\simeq\mathbf Z_p/(f(p),\Omega_r(p))\)，而 \(v_p\Omega_r(p)=r\)。取 \(k=\min(e,r)\)，核与此余核同阶 \(p^k\)。还有一个给出核的**实际循环生成元**的群环系数
\[
  D_r(T)=\frac{\Omega_r(p)}{p^k}\,\frac{f(T)-f(p)}{T-p}
          -\frac{f(p)}{p^k}\,\frac{\Omega_r(T)-\Omega_r(p)}{T-p}.
\]
两项均在 \(\mathbf Z_p[T]\)。将 \(D_r\) 作用于任一 \(\Lambda\) 生成元便得到 \(L_r\) 的生成元。确实，\((T-p)D_r=(\Omega_r(p)f-f(p)\Omega_r)/p^k\)，故其像在核中。若 \(p^mD_r=gf+h\Omega_r\) 对某个 \(0\le m<k\) 成立，则
\[
  \big(p^{m-k}\Omega_r(p)-(T-p)g\big)f
       =\big(p^{m-k}f(p)+(T-p)h\big)\Omega_r .
\]
两个括号都在 \(\Lambda\)。因 \(\Lambda/(f,\Omega_r)\) 有限，\(f,\Omega_r\) 没有公共素因子；在唯一分解整环 \(\Lambda\) 中第一个括号必为 \(\Omega_r\) 的整倍。取 \(T=p\)，其商在此等于 \(p^{m-k}\notin\mathbf Z_p\)，矛盾。故阶数正好 \(p^k\)，证得 (5)。这里用 \(\tau\) 在群环表示中的变量 \(T=\tau-1\)；相同符号在第 1 节单独表示数域 \(K_2\)。

再证 \(C_r\) 的断言。对 \(1\le r\le b\)，令 \(H_r^+/K\) 对应实权 \(t\) 的阶 \(p^r\) 商。由于 \(H_r^+/K\) 不分歧，它与 \(K_r/K\) 线性无交。由 Kummer 对偶，\(K_r H_r^+/K_r\) 的 \(p^r\) 次根式是一条阶 \(p^r\) 的线，\(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 在其上取权 \(1-t=-d\)，\(\tau\) 在其上取 \(1+p\) 次幂，因为 \(\tau\) 对 \(\operatorname{Gal}(H_r^+/K)\) 共轭平凡。取其生成元 \(W_r\)。此扩张不分歧，故 \((W_r)=\mathfrak c_r^{p^r}\)。在这个奇权，实际单位的模 \(p^r\) 商为零：CM 单位模根单位只有实部，而 \(p\) 幂根单位只有 \(\omega\) 权；\(-d\ne1\)。于是根理想映射在该权单射，\(c_r=[\mathfrak c_r]\) 具有精确阶 \(p^r\)，且位于 \(L_r\)。这给 \(C_r=\langle c_r\rangle\)。[经典镜像理论](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.234/) · [阶为任意 \(p\) 幂的 Kummer 对偶](https://www.math.ucla.edu/~sharifi/notes/groupcoh-ch02.html)

可按层相容选定根式生成元。对 \(2\le r\le b\)，由 \(W_r\equiv W_{r-1}\bmod K_r^{\times p^{r-1}}\) 得
\[
  j(c_{r-1})=p c_r,\qquad N c_r=c_{r-1}.                            \tag{6}
\]
这里第一个比较沿相容根单位定标的指定普通特征。为证范数式，\(jN c_r\) 是相对群作用之和；\(\tau^{p^{r-2}}\) 作用为 \((1+p)^{p^{r-2}}\)，其前 \(p\) 个幂之和模 \(p^r\) 为 \(p\)。此外每一步延拓在这个奇权单射：主化核嵌入相对群的一阶单位上同调，模 \(p\) 完备后的 \(-d\) 单位格为零，且 \(\Delta\) 与相对群交换。对 \(r>b\) 则定义 \(C_r=j_{K_r/K_b}C_b\)，仍有原阶 \(p^b\)。这就给出全部层的指数。对于 \(r\le b\)，\(C_r\) 与从 \(K\) 延拓的整个奇权类群之交恰为 \(j_{K_r/K}C_1\)：延拓类均被 \(\tau\) 固定，而 \(C_r\) 的固定部分只有这条阶 \(p\) 线。

这个描述同时给出实际素的普通**实权**读数。对 \(1\le r\le b,\ \ell\equiv1\bmod p^r\)，取 \(L_r\) 的一个生成元，从同权伪单位模 \(p^r\) 取其唯一根理想原像 \([W_r]\)。根理想映射在该权满射到 \(A_r^-[p^r]\)，因为被 \(p^r\) 杀掉的理想类有主的 \(p^r\) 次幂，且同权单位商为零。在 \(r\le b\) 时 \(L_r=C_r\)，所以固定生成元后，
\[
 \Theta_r^+(\mathfrak l)=
  \log_{\xi_r}\!\left(W_r^{(\ell-1)/p^r}\bmod\mathfrak L\right),
 \qquad \mathfrak L\mid\mathfrak l,\quad \zeta_{p^r}\mapsto\xi_r.     \tag{7}
\]
按 (3) 先约去 \(p^r\) 次幂的赋值。在这些一般的 \(\ell\) 上，(7) 读到的正是普通实类域，因其来源已由 (5) 和阶数确定。用 (4) 的非单位分支 \(e=b\) 时 \(b\ge2\)，所以每颗 \(\ell\equiv1\bmod p^2\) 均有这个独立的实权二层检测；若 \(b\ge3\)，已知 \(\ell\equiv1\bmod p^3\) 的标记也能读第三层。

## 3. 同一条轴上多个低重数素的加权等式【本稿推导】

令 \(\beta\in K^\times\) 的主理想为 \(\prod_{i}\mathfrak l_i^{n_i}\)，其中一次素 \(\mathfrak l_i\) 的剩余特征 \(\ell_i\equiv1\bmod p^2\)，且 \(\beta\) 在野素是当地 \(p\) 次幂。对第 1 节的任一已修正提升，取 \(\mathfrak L_i\mid\mathfrak l_i\)，定义 \(d_i=\log_{\xi_{2,i}} P^{(\ell_i-1)/p^2}\bmod\mathfrak L_i\)，这里对数施于整个约化值并按 (3) 先除去赋值。则
\[
    \sum_i n_i d_i=0\bmod p^2,\qquad
    \sum_{p\nmid n_i}n_i\{\theta(\mathfrak l_i)-d_i\}=0\bmod p^2.    \tag{8}
\]
第一式由全局 Artin 互反：野分解群在 \(\chi^\sharp\) 的像只可能是 \(p\mathbf Z/p^2\)，因 \(H_1\) 在该处分裂，故 \(\beta\) 的当地 \(p\) 次幂没有贡献。第二式将第一式与 \(\theta((\beta))=0\) 相减，再用 \(\theta-d_i\) 逐素被 \(p\) 整除。若低重数素都在 \(H_1\) 分裂，则它们的普通第二位的带权和由 \(d_i/p\) 原样给出；多颗低重数时，这一式只识别和。对第 2 节实权的 (7)，每个 \(d_i\) 本身已经是普通值，因此无需野素幂条件即可使用主理想的和式。

两条幂轴上可取 \(\beta=N_{K(\rho)/K}(m)\)，其中 \(m=(x+\zeta_p y)/(\alpha+\zeta_p)\)，在原深度三单例的标记、野素假设下恢复 (3)。对额外低重数素，(8) 只用主理想分解、各标记的剩余次数及 \(\beta\) 的野素条件。对任意幂轴层的 (7)，直接用其有向主因子取范数；同层不同位置的原始重数分别保留。上述公式给 D 型剩余支可以逐素检验的等式，未推出任意实际素上的非零位与费马方程相矛盾。[轴层的主理想分解，第 2 节](SECOND_CASE_DOUBLE_DEGENERATION_AND_CYCLIC_LIFT_AT_ONE_PRIME.md) · [单例的局部幂与完整分解](SECOND_CASE_SINGLE_MARKED_PRIME_RECIPROCITY_AND_NORM_DIFFERENCE.md)

## 4. 一次野素定标给全部标记的普通奇权第二位【本稿推导】

在 D 型还可对第 1 节施加一次野素定标，从而使每颗标记素都有属于同一普通类域的读数。让 \(\sigma_a\in\Delta\) 按 Teichmüller 元提升到 \(K_2/\mathbf Q\)，在 \(K\) 的绝对 Galois 群上可任取相应的共轭提升。先取
\[
 \chi^*(h)=\frac1{p-1}\sum_a\omega(a)^d\,
               \chi^\sharp(\sigma_a h\sigma_a^{-1})\bmod p^2,\qquad
 P_t=\prod_a(\sigma_a P)^{\,c_a},\quad
 c_a\equiv\frac{\omega(a)^{-t}}{p-1}\pmod{p^2}.
\]
该投影保留首层特征，且 \(\chi^*|_{G_{K_2}}=\phi_{P_t}\)：在 Kummer 配对中将 \(\sigma_a\) 从 \(h\) 的共轭转到根式，得到 \(\sigma_a^{-1}P\) 并多乘 \(\omega(a)\)，再以 \(a^{-1}\) 换标即得 \(t=1+d\)。令 \(\lambda_0\) 为 \(K\) 的唯一野素，定义局部群的特征 \(\eta=\chi^*|_{G_{K_{\lambda_0}}}/p\)。这是良定义的，因为首层在此处完全分裂。

选一个 \(t\) 权整体伪单位 \(w\)，使其野素幂类非零。在 D 型必能这样选：伪单位的该权由真单位线及 \(\mathrm{Cl}(K)[p]^t\) 组成，总维数二；野素局部化的核是 \(-d\) 权普通初等线，总维数一。后一事实使用普通类域在主的野素自动分裂，以及野素以外赋值为 \(p\) 倍。野素 \(t\) 权空间只有一维，因 \(t\ne0,1\)，局部赋值及根单位均不贡献此权。因此 \(\eta=\lambda\chi_w|_{G_{K_{\lambda_0}}}\) 有唯一 \(\lambda\in\mathbf F_p\)。若 \(e=b\)，可直接用 (4) 的饱和真单位 \(u\) 作 \(w\)；若 \(e>b\)，真单位已在野素可开根，任一同权且根理想类非零的伪单位都可作 \(w\)。

这项定标只须一次非平凡局部配对。取 \(x_0\in K_{\lambda_0}^\times\) 使 \(\chi_w(\operatorname{rec}x_0)\ne0\)，则 \(\lambda=\eta(\operatorname{rec}x_0)/\chi_w(\operatorname{rec}x_0)\)。按第 1 节的构造，\(\chi^\sharp(\operatorname{rec}x)\) 可由 \(K_{2,\lambda_0}\) 上 \(\phi_v(\operatorname{rec}x)\) 减去 \(p\chi_\gamma(\operatorname{rec}x)\) 计算，前者把底域 \(x\) 经自然嵌入视为上层元素；这是局部互反中群转移对应元素包含的相容性。对这个式子作上述权投影即可得到分子。

置 \(P_{\rm ord}=P_t/w^{p\lambda}\)，则 \(\chi_{\rm ord}=\chi^*-p\lambda\chi_w\) 在野素完全分裂且在其余处不分歧。故其固定域正好为 \(-d\) 权唯一的普通循环 \(p^2\) 子域。对**每颗** \(\ell\equiv1\bmod p^2\) 的标记素，按 (3) 的赋值约定有
\[
  \chi_{\rm ord}(\mathfrak l)=
    \log_{\xi_2}\!\left(P_{\rm ord}^{(\ell-1)/p^2}\bmod\mathfrak L\right).
 \tag{9}
\]
不要求各 \(\mathfrak l\) 在 \(H_1\) 或全部 \(p\) 可分歧初等类域中预先分裂。不同选择只可能使同一普通坐标整体乘以 \(1+p u\)，\(u\in\mathbf F_p\)，因为普通 \(-d\) 分量循环且所有选择的首层一致。在 \(H_1\) 分裂的各素上，除以 \(p\) 后连此歧义也消失。对任意多个轴素，(9) 可逐素代入真实重数的主理想和式，毋须额外的野素幂条件。

作为对照，在 A 型同权伪单位只有一维且全是首层普通根式，因为 \(\mathrm{Cl}(K)[p]^t=0\)。已有普通 \(H_2\) 与 \(\chi^*\) 的差为 \(p\) 倍的同权 \(p\) 外不分歧初等特征；该空间由上述伪单位给出，因为唯一野素的赋值没有 \(t\) 权。因此差本身普通，\(\chi^*\) 已在野素分裂。A 型无需额外校正即可将该权的圆分提升用于任意多颗标记素。局部化校正在 D 型恰须一个标量，真实轴素的第二位是否为零仍由 (9) 的取值决定。

**容许任意剩余次数。** (9) 还有一个直接作用于任一 \(\mathfrak l\nmid p\) 的形式。写 \(Q=N\mathfrak l,\ f=f(\mathfrak L/\mathfrak l)\)，取 \(K_\mathfrak l\) 的均匀元 \(\pi\)。这也是 \(K_{2,\mathfrak L}\) 的均匀元。对任一输入 \(y\) 以 \(y^\circ=y/\pi^{v(y)}\) 取单位部；记 \(v_t=\prod(\sigma_a v)^{c_a},\ \gamma_t=\prod(\sigma_a\gamma)^{c_a}\)。则
\[
 \chi_{\rm ord}(\mathfrak l)=
 \sum_{\mathfrak L\mid\mathfrak l}
    \log_{\bar\zeta_{p^2,\mathfrak L}}
       \big((\overline{v_t^\circ})^{(Q^f-1)/p^2}\big)
   -p\log_{\bar\zeta_{p,\mathfrak l}}
       \big((\overline{(\gamma_t w^\lambda)^\circ})^{(Q-1)/p}\big)
       \pmod{p^2}.                                                    \tag{10}
\]
这里对余限制自底域的局部互反元 \(\operatorname{rec}\pi\) 作值，它在上层每一处的转移均为该元素自然嵌入后的 \(\operatorname{rec}\pi\)。故应遍历全部上素，各自使用完整剩余域与该处根单位定标。温和 Hilbert 符号对均匀元求值只涉及单位部，可能的 \(-1\) 对奇 \(p\) 为任意 \(p\) 幂次剩余。总字符普通，故换均匀元不影响总值。该公式没有除以 \(f\)；当 \(p\mid f\) 时仍保留普通第二位。

**A 型的全部有限普通层。** 记其普通 \(-d\) 分量的阶为 \(p^{c_0}\)。取前稿的圆分单位 \(v_r=c(\zeta_{p^r})\)，它们逐层范数相容，且 \(v_1\) 的模 \(p\) 类生成首层。对每个 \(r\) 取以 \(\zeta_{p^r}\) 定标的 \(\operatorname{cor}_{K_r/K}\phi_{v_r,p^r}\)，再投影到 \(-d\) 特征：这族字符相容，因为模 \(p^r\) 后在 \(K_{r+1}/K_r\) 余限制变成 \(Nv_{r+1}=v_r\)。它们给出仅在 \(p\) 容许分歧的该权群到 \(\mathbf Z_p\) 的满射，满射性由首层非零得到。该权初等商在 A 型只有一维，故这个阿贝尔 pro-\(p\) 群为整循环，满射即同构。其阶 \(p^r\) 商对 \(r\le c_0\) 全是普通类域。因此可对所有 \(\mathfrak l\nmid p\) 用 (10) 的第一个和，将 \(K_2,p^2\) 换为 \(K_r,p^r\)，\(v_t\) 取作 \(v_r\) 的同权投影，并去掉整个第二项。所得字符在 A 型把所有普通层及所有剩余次数一次定标。它使用范数相容的圆分单位字符；这里增加的是 A 型中普通层的精确截取。[范数相容的圆分 Artin 字符](SECOND_CASE_EFFECTIVE_CROSS_GAUSS_RECIPROCITY.md) · [A 型的普通分量](SECOND_CASE_SINGLE_PRIME_FROBENIUS_IN_THE_UNRAMIFIED_GENUS_FIELD.md)

**复核。** 以 2880 个分裂除子坐标检验 (1)–(2) 的符号及 \(p^2\) 精度，另作 405 组模 \(p^2\) 的 Teichmüller 投影，比较在特征和在根式上投影的两种结果。对 42 个有限模 \(\mathbf Z_p[T]/(f,\Omega_r)\) 则分别枚举核的所有元及 \(D_r\) 的所有倍数，两个集合逐一相等；所测模的最大阶为 19683，镜像线的最大阶为 125。又对剩余次数恰为 \(p\) 的 84 个实际圆分单位剩余符号，逐一核对 (10) 的转移、限制与底层范数；其中 7 项的非零二阶位在限制至上层时消失。例如 \(p=5,\ \ell=11,\ v=(1-\zeta_{25}^3)/(1-\zeta_{25})\)，给定程序的原根取向，余限制为 \(15\bmod25\)，限制回 \(K_2\) 后为零。此项复核检验群环与剩余域公式，没有用未知的 D 型数域作数值样本。[整数格、群环与非一次剩余域的复算](verify_saturated_norm_lift_and_finite_mirror.py)
