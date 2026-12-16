# 六个有理方向在倒数第二层同源上的下降

设 \(p\ge37\)，\(e=p-1,\ K=\mathbf Q(\zeta_p),\ A=\mathrm{Cl}(K)/p,\ h=\dim_{\mathbf F_p}A\)。假设有第二情形本原解 \(a^p+b^p+c^p=0,\ H=v_p(c)\ge3\)。设 \(1,s,-1-s\) 非零、两两不同，且 \(1+s+s^2\ne0\)。令 \(J_s\) 为曲线 \(y^p=t(1-t)^s\) 的光滑射影模型的 Jacobian。取 \(A_0=J_s\) 及有理尖点同源
\[
 A_d=(J_s^\vee/J_s^\vee[\bar\lambda^d])^\vee,\qquad
 \phi_{d,j}:A_d\longrightarrow A_j,\qquad\lambda=\zeta_p-1 .
\]
在 \(K\) 上各步经相容识别为乘 \(\lambda\)。在 \(\mathbf Q\) 上把 \(A_e\) 识别为 \(J_s\)，复合 \(\phi_{e,0}\) 是 \([p]\)。

**定理【本稿推导】。** 对每个上述参数，定义
\[
 T_s=\ker\left(J_s(\mathbf Q)/p\longrightarrow
 J_s(\mathbf Q_p)/\phi_{e-1,0} A_{e-1}(\mathbf Q_p)\right).
\]
则 \(6\le\dim T_s\le h\)。在任一绝对行权 \(w\le e-1\) 的共同余链矩阵上，\(T_s\) 给出至少六个独立核方向。因此，普通类秩 \(h\le5\) 时两种费马情形均无解。若实圆分塔的岩泽类群 \(X^+\) 有限，则 \(h\le7\) 时两种情形均无解。有限性可用已证的相邻实层同阶条件，也包含该指数满足 Vandiver 的情形。

此处 \(T_s\) 包含通常的当地整 \(p\) 可除核 \(W_s\)。两者的差只可能出现在最后一级；该层在有理点上满射，在当地可以有一个非分歧障碍。内部杯积只使用行 \(w\le p-3\)。

## 1. 六个饱和方向的共同局部条件

六点在有理自由部中的饱和指数与野素除法另有一份独立证明，其中前两层同源只用到有理点上的单射性。[六点饱和的独立推导](FERMAT_SIX_POINT_SATURATION_WITHOUT_GLOBAL_ISOGENY_SURJECTIVITY.md)

以 \(\mathcal P\) 表示野素整曲线模型的零次相对 Picard 群，用 \(P^j\) 表示模 \(p^j\) 化约的核。六个排列的商点减各自趋近的中央尖点，得到六点 \(X_\sigma\in P^H\)。它们在有理无挠群中独立；可用第三坐标、前两侧和二次对称相位证明，也可用素数二的证明。对任一本原系数组合 \(D\)，若其野素第一读数非零，由精确对数格知当地不可除 \(p^H\)。若首读数为零，前两侧四行在这个五维系数核上秩四，余下仅全对称迹线。某行非零时取本侧具有 Frobenius 深度 \(<He\) 的标记素；在剩余系数线上，强侧必有一颗浅的非中央标记素，其二次对称相位非零，允许它与先前所选素重合。两种检测均排除整体 \(p^H\) 可除。每列从 \(J_s\) 到 \(A_2\) 的有理举升在相关素上约化都被 \(p\) 杀死，这一步适用于原始六列的任意整系数代表。[标记素上的整格检测](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [第三侧与秩六](FERMAT_THIRD_COORDINATE_PHASE_AND_THE_SIXTH_LOCAL_CLASS.md)

有理与当地的 \(p\) 主挠群为同一条尖点线，且它与当地 \(p\) 倍群交零。因此六点格在有理自由饱和格中的任一 \(p\) 初等因子至多为 \(p^{H-1}\)。原列对数均在 \(p^H\operatorname{Lie}(\mathcal P)\) 中，饱和格的当地对数均在 \(p\operatorname{Lie}(\mathcal P)=\log P^1\)。在模 \(p\) 的有理群中取六个基代表，可乘素于 \(p\) 的数进入整 Picard 群，再减去有理尖点挠分量使各代表确在 \(P^1\)。[六列饱和、真正有理代表及其去挠](FERMAT_SATURATED_SIX_POINTS_IN_THE_FIRST_WILD_PICARD_GROUP.md)

令 \(\mathcal O=\mathbf Z_p[\zeta_p]\)，\(\mathfrak l=(\lambda)\)。曲线的甲板自同构 \(y\mapsto\zeta_p y\) 作用在基变换的整模型上，在分歧图中局部坐标 \(U\) 被乘一个 \(\zeta_p\) 的幂，故在整个特纤维诱导恒等。于是 \([\lambda]\) 在整 Picard 群的形式坐标中写成 \(\lambda F(\mathbf X)\)，其中 \(F\) 的系数均在 \(\mathcal O\)。微分矩阵 \(dF\) 可逆：\(d[\lambda]\) 在秩 \(g=(p-1)/2\) 的整 Lie 格上各项被 \(\lambda\) 整除，而 \(\lambda^e/p\) 是圆分整环的 \(p\) 进单位，在该格上作用可逆（或直接取各不同的 CM 特征值 \(\zeta_p^j-1\) 的行列式）。因此形式逆函数定理给出
\[
     [\lambda]\widehat{\mathcal P}(\mathfrak l^j)
                    =\widehat{\mathcal P}(\mathfrak l^{j+1})\quad(j\ge1).
\]
由 \(p\mathcal O=\mathfrak l^e\)，每个 \(P^1(\mathbf Q_p)\) 的点在 \(K_{\mathfrak l}\) 有 \(A_{e-1}\) 提升。相应有限核为 \(p\) 群，限制再核限制乘以可逆的 \(e\)，故提升下降至 \(\mathbf Q_p\)。由第一节的六个代表得 \(\dim T_s\ge6\)。[临界形式层的双射与剩余域上的迹检验](FERMAT_CRITICAL_FORMAL_DIVISION_AND_THE_UNRAMIFIED_LAST_STEP.md)

## 2. 最后一层在有理点上满射

令 \(L\) 为 \(J_s\) 的有理 \(p\) 阶尖点。\(A_e\to A_{e-1}\) 经 \(A_e=J_s\) 是除以 \(\langle L\rangle\)，其对偶同源在 Jacobian 的主极化下正是 \(A_1\to J_s\)。首层局部 Kummer 像在 \(\mathbf Q_p^\times/\mathbf Q_p^{\times p}\) 中恰是单位线。包含关系来自函数 \(t\) 的闭点范数公式。若闭点赋值 \(v(t)>0\) 或 \(v(t)<0\)，分别由 \(y^p=t(1-t)^s\) 与 \(p\nmid1+s\) 得 \(p\mid v(t)\)。非零性可直接取得。多项式 \((X^p+(1-X)^p-1)/p\bmod p\) 有次数 \(p-1\)，除 \(0,1\) 外每个根至少二重。故可选 \(r\ne0,1,1/(1+s)\)，使其值非零。让 \(t\equiv r\bmod p\)，使 \(t(1-t)^s\) 等于其剩余的 Teichmüller 提升，由 Hensel 引理及非临界导数可行。若 \(t\) 亦为 \(p\) 次幂，则 \(1-t\) 也是 \(p\) 次幂，两者模 \(p^2\) 都等于各自剩余的 \(p\) 次幂，和为一，与 \(r\) 的选择矛盾。所得点减去 \(t=1\) 的有理尖点，后者首层取值一，即给一个非平凡单位类。[首同源的闭点函数与带基点的费马覆盖](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md)

局部 Tate 对偶使两同源的 Kummer 像互为正交补。末层在 \(H^1(\mathbf Q_p,\mathbf F_p)\) 的像故恰是不分歧线，由局部互反它是在全部单位上为零的特征。任一 \(A_{e-1}(\mathbf Q)\) 点的末层障碍在 \(p\) 外良约化处不分歧，在 \(p\) 处也不分歧。这样的 \(\mathbf Q\) 的阶 \(p\) 特征只能为零，因为 \(\mathbf Q\) 的类数为一且 \(p\) 为奇数。因此
\[
                 \phi_{e,e-1} A_e(\mathbf Q)=A_{e-1}(\mathbf Q).
                                                               \tag{1}
\]
这里无需假设 \(J_s\) 的 Tate–Shafarevich 群有限。也可用整模型直接核验六方向所需的最后一步：任一 \(P^1\) 代表都在野素的不分歧 \(p\) 次扩张可除 \(p\)，且 \(A_{e-1}\) 的提升在此域依然唯一；其末层连接类遂处处不分歧。[末层满射与局部非分歧直线的独立证明](FERMAT_FINAL_CUSPIDAL_ISOGENY_AND_THE_UNRAMIFIED_LOCAL_LINE.md) · [Česnavičius，局部对偶同源的 Selmer 条件正交](https://arxiv.org/pdf/1408.1151)

## 3. 普通类群的分次与内部行预算

用 \(\phi_{j,0} A_j(\mathbf Q)\) 的像过滤 \(T_s\)，并与 \(T_s\) 相交。末项 \(j=e-1\) 为零，由 (1) 与 \(\phi_{e,0}=[p]\) 得出。在 \(1\le j\le e-1\)，前 \(j\) 层的核分次是 \(\mathbf F_p(1),\ldots,\mathbf F_p(j)\)，在 \(\mathbf Q,\mathbf Q_p\) 均无非零不变元。到达第 \(j-1\) 层的代表 \(Y\) 有唯一有理提升；它和 \(Y\) 的当地 \(A_{e-1}\) 提升相容。因此下一层连接类在 \(p\) 处为零，在其它有限处不分歧。限制到 \(K\) 并取 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\) 等变部分，得到注入
\[
     \mathrm{gr}_{j-1}T_s\ \hookrightarrow\
                \operatorname{Hom}_{\Delta}(A,\mathbf F_p(j)).
                                                                    \tag{2}
\]
其中 \(pJ_s(\mathbf Q)\) 的代表在每层均有提升，故连接类与选择无关，核正是下一滤过项。各 \(j\) 互异，合计得 \(\dim T_s\le h\)。[逐层的严格局部连接](FERMAT_STRICT_CLASS_GROUP_OBSTRUCTIONS_TO_HIGHER_CUSPIDAL_ISOGENIES.md)

为对不同商使用同一个多项式矩阵，还需控制每个首字符后的余循环长度。对 (2) 的权 \(d\)，将 \(A_{e-1}\to A_{d-1}\) 拉回该有理提升，得到长度 \(e-d\) 的 Kummer 余循环。它在 \(K\) 上的系数是圆分 Tate 格模 \(\lambda^{e-d}\)，绝对权为 \(d,\ldots,e-1\)，首坐标是 (2)。由于该点在当地有 \(A_{e-1}\) 提升，可取余循环在选定的野素分解群恒零。与旧稿一样取纯权参数及补群平均，可同时保持权和当地零。在每个分次上取独立首字符，将各余循环移至其首权所在位置并以零补齐前面坐标，所得向量均有长度 \(e-1\)。在公共有限商上选一致的线性投影，按旧稿公式 (3) 逐项归一化，得到截到绝对行 \(e-1\) 的残差矩阵 \(E^{<e}(s)\) 满足
\[
                    \dim\ker E^{<e}(s)\ge\dim T_s\ge6 .
\]
这些向量由首个非零坐标逐级独立。该递推为下三角，删去末行不改变此前任何多项式、次数或在零处的导数。权零的普通类群分量为零（迹降到 \(\mathbf Q\)）；亦可将截下的未用输入保留为零列。在不同商间只需相同的维数下界。[共同余链矩阵和严格局部根重数，第 1–2 节](FERMAT_CUP_MINORS_FOR_ARBITRARY_BASE_CLASS_RANK.md)

具体地，选 \(k\) 行 \(w_i\le e-1\) 和 \(k\) 列 \(d_j\)，写 \(J_0=\sum_iw_i-\sum_jd_j\)。若首项内部杯积子式非零，则
\[
        J_0\ \ge\ (k-h+6)(p-7)+3k\qquad (k>h-6).                    \tag{3}
\]
因为行列式次数至多 \(J_0-k\)，在 \(0,-1\) 各有至少 \(k\) 重零，在至少 \(p-7\) 个普通非超椭圆参数各有至少 \(k-h+6\) 重零。所有此前用过的内部行均满足 \(w_i\le p-3\)。绝对权 \(w=e\) 的终端行涉及另外的局部条件。

## 4. 对两种费马情形的推论

* 若 \(h\le5\)，第二情形与 \(6\le h\) 矛盾。这里涵盖先前所有秩五剩余谱。
* 若 \(h=6\)，任一实际非零负权杯积投影的一个内部非零项即可排除反例。在首个非零内部指标和其互补者中取较小者，参数次数至多 \((p-3)/2<p-5\)；而 (3) 在 \(k=1\) 要求 \(J_0-1\ge p-5\)。
* 若 \(h=7\)，两个线性独立的实际负权杯积投影即可。异权时首末行定理给二阶行列式次数至多 \(p-5\)；同权时在二维投影中消去同一首行，再用两互异首行。所用行均为内部行。由 (3) 所需次数至少 \(p-3\)，矛盾。
* 若 \(X^+\) 有限，已有的逐权满像定理和反射给实际负权杯积像维数至少 \(\lceil h/2\rceil\)，足以在 \(h=6,7\) 使用前两项。第一情形在 \(h\le7,\ p\ge73\) 由 Eichler 的界 \(\lfloor\sqrt{p+1}-3/2\rfloor\ge7\) 排除，更小的素数由正则情形及已核小素数资料处理。因此在所述范围覆盖两种情形。对一般实塔、任意高秩，(2) 和 (3) 尚欠能产生矛盾的全称算术输入。[内部非消失、两列的首末行定理](FERMAT_INTERIOR_CUP_ROWS_AND_RANK_THREE_CONTRADICTION.md) · [满像的实塔假设，第 4–5 节](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md) · [Eichler 判据，第 3 节](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md)

对任意 \(h\ge6\)，选 \(k=h-5\) 个不同的实际可用负权 \(d_i=p-r_i\)。如其内部首行区间 \([d_i+3,d_i+U(r_i)]\) 两两分离，就得到三角非零子式。这里 \(U(r)=1+\max(2,2\lfloor(r-2)/12\rfloor)\) 是二次 Hecke 界。每个区间的两端均为偶数，互异区间相隔至少二，故
\[
   J_0\le\sum_i U(r_i)\le p-d_{\min}-4+k<p-7+3k .
\]
这与 (3) 矛盾。若 \(6\le h\le11\)，实际知道 \(h-5\) 个互异首行就足够，因为此时 \(k\le6\)，且 \(k\max_i U(r_i)<p-7+3k\)。对 \(h=8,9\)，另可只用最大的两列的费用界与至多四列独立性。HHO 区间中唯一需用实际指标的五行均满足同一条严格不等式。[首行的 Hecke 界](FERMAT_DYADIC_HECKE_MOMENTS_AND_EARLY_CUP_ROWS.md) · [五行的全部整数，第 5 节](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md)

## 5. 一个同时适用全体普通商的有理秩下界

**推论【本稿推导】。** 仍假定第二情形反例存在。每个普通非超椭圆商均有 \(\operatorname{rank}J_s(\mathbf Q)\ge7\)。第七点取 Gross–Rohrlich 二次点 \((1:\omega:\omega^2)\) 的商像和其共轭之和，减去 \(2Q_\infty\)，其中 \(\omega\) 是本原三次单位根。记此有理迹为 \(G\)。六个饱和代表在 \(P^1\) 中，而 \(G\) 的当地类在除去 \(P^1\)、整 \(p\) 倍及尖点挠线后仍非零。因此这七个点在有理无挠群模 \(p\) 中独立。由此，任一普通商若能独立证明有理秩至多六，同样排除该指数的第二情形。[Gross–Rohrlich 的原点](https://doi.org/10.1007/BF01403161) · [特殊纤维上的一般轨道证明](FERMAT_FIRST_CASE_SIX_REDUCTIONS_IN_THE_WILD_PICARD_GROUP.md)

事实上对每个这样的商，无须假设存在费马反例，即有 \(\operatorname{rank}J_s(\mathbf Q)\ge\dim T_s+1\)。将特殊纤维正规化参数记为 \(x\)，令 \(r=u/(u+v),\ f=x^2-x+1,\ F=x^u(1-x)^v\)。迹 \(G\) 的两个几何剩余点是 \(f\) 的两个单根；因 \(f(r)\ne0\)，其闭除子在光滑处给两个点（计剩余次数）。尖点校准容许在代表该迹的 \(f\) 上乘 \(x^A(x-1)^B\)。原环含单位 \(F\)，\(v\ne0\bmod p\)，而广义 Jacobian 的点被 \(p\) 杀死，故可将 \(B\) 消去。令 \(U=x^Af\)，使一次系数消失的唯一选择是 \(A=-r(2r-1)/f(r)\bmod p\)。置 \(X=x-r\)，令 \(\ell_j,b_j\) 分别为 \(\log(U(r+X)/U(r))\) 与 \(\log(F(r+X)/F(r))\) 的 \(j\) 次系数，只取三阶截断。原环模 \(X^4\) 由常数及 \(F-F(r)\) 生成，故 \(b_2\ne0\)，属于原环的单位必满足 \(\ell_3-\ell_2 b_3/b_2=0\)。直接求得
\[
 \ell_3-\ell_2 b_3/b_2
 =-\frac{(r-2)(r+1)(2r-1)}{3r(r-1)(r^2-r+1)^3}\ne0 .
\]
具体可置 \(a=U'/U=A/x+(2x-1)/f,\ b=F'/F=(u+v)(r-x)/(x(1-x))\)，左边为 \((a''-a'b''/b')(r)/6\)。三个分子零点各对应一对分支权相等，均已排除。由此尖点线在一次系数可见，迹 \(G\) 校准后在三阶仍可见。当地 \(\phi_{e-1,0}A_{e-1}(\mathbf Q_p)=P^1+pJ_s(\mathbf Q_p)\)，且 \(pJ_s(\mathbf Q_p)\cap P=pP\subseteq P^1\)，故尖点与 \(G\) 在这个当地商内独立。全局模 \(p\) 群维数为 \(\operatorname{rank}J_s(\mathbf Q)+1\)，以 \(T_s\) 为核，维数公式给所述普遍界。[当地同源像的等式，第 3 节](FERMAT_FINAL_CUSPIDAL_ISOGENY_AND_THE_UNRAMIFIED_LOCAL_LINE.md)

对整条费马曲线 \(B\)，令 \(\varepsilon=1\) 当 \(p\equiv1\bmod3\)，否则令 \(\varepsilon=0\)。全部 \(p-2\) 个商的 Jacobian 给出 \(\operatorname{Jac}(B)\) 的有理同源分解。三个重复权商各有至少三维，\(2\varepsilon\) 个三循环商各有至少六维，余下 \(p-5-2\varepsilon\) 个普通商各有至少七维。因此
\[
      \operatorname{rank}\operatorname{Jac}(B)(\mathbf Q)
          \ge 7p-26-2\varepsilon .
\]
在 \(K\) 上右边可乘 \(p-1\)。对每个商，\(J_s(K)\otimes\mathbf Q\) 为 \(K\) 向量空间，\(\Delta\) 的半线性作用与其在圆分乘法环上的通常作用相容；由有限 Galois 下降，该空间的 \(K\) 维数等于 \(J_s(\mathbf Q)\otimes\mathbf Q\) 的有理维数。三循环与超椭圆商的两种秩下界及整曲线的分解均见此前的二进证明。[各商的有理秩及同源分解，第 2 节](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)

同一非消失还可用二重映射独立证明。到 \(\overline{\mathbf F}_p\) 上将特纤维正规化为 \(\mathbf P^1_x\)，两点分别是 \(f(x)=x^2-x+1\) 的两个根。取 \(F(x)=x^u(1-x)^v,\ x_0=u/(u+v)\)，因 \(f(x_0)\ne0\) 两点均避开奇点。奇点处取形式坐标 \(z\)，令 \(F(x(z))=F(x_0)+c z^2,\ c\ne0,\ x'(0)\ne0\)。原环为 \(\bar k[[z^2,z^p]]\)。若 \(G\) 的特殊类在尖点线上，则某个
\[
                  U(x)=x^A(x-1)^Bf(x),\qquad A,B\in\mathbf Z,
\]
在奇点属于原环的单位群。这个单位条件来自正规化的局部单位正合列，支撑于 \(0,1,\infty\) 的校准只改变指数 \(A,B\)。因此 \(U(x(z))\) 模 \(z^p\) 为偶函数。置 \(R=d\log U/d\log F\)，则 \(R\) 在 \(x_0\) 正则，且 \(R(x(z))-R(x(-z))=O(z^{p-2})\)：取微分后两边的误差至多损失一阶，除以 \(d\log F/dz\) 再损失一阶。通分时 \(R\) 的分母是常数乘 \((x-x_0)f(x)\)，分子次数至多三；正则性消去了 \(x-x_0\)，故 \(\deg R\le2\)。由于 \(d\log U\) 在 \(f\) 的两根有留数一，\(R\) 不可能为常数。次数一会使一次系数不为零，与偶性矛盾。

若 \(\deg R=2\)，该二重覆盖可分，在 \(x_0\) 分歧，交换两支的自同构 \(\iota\) 属于 \(\operatorname{PGL}_2(\bar k)\)。在 \((x_0,x_0)\) 附近，\(R(X)-R(Y)\) 是 \((Y-X)(Y-\iota X)\) 乘一个单位，因该处两个有限根重合且二重分歧为驯分歧。代 \(X=x(z),Y=x(-z)\)，第一因子阶一，故 \(x(-z)-\iota(x(z))=O(z^{p-3})\)。由 \(F(x(-z))=F(x(z))\)，得 \(\iota^*d\log F-d\log F\) 在 \(x_0\) 的零阶至少 \(p-4\)。这个有理微分在整个射影直线至多有六个单极点，若非零则零点总阶至多四。遂有 \(\iota^*d\log F=d\log F\)。三极点 \(0,1,\infty\) 的留数 \(u,v,w\) 两两不同，\(\iota\) 必各自固定这三个点，与其非平凡矛盾。综上 \(G\) 的化约不在尖点线上。最后，\(J_s(\mathbf Q_p)/P\) 被二消去，\(pJ_s(\mathbf Q_p)\cap P=pP\subseteq P^1\)；若考虑素于 \(p\) 的挠点，它们本已是 \(p\) 倍。这证明推论。
