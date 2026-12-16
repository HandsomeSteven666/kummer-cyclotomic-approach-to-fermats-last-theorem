# 同一可见投影的全部纤维与实范数比开根

在第二情形的任一规范实态，置 \(p=2g+1\ge7\)，\(\Gamma=(\mathbf F_p^\times)^2\)。标签 \(X=a^2\) 对应范数 \(n_a\)，以 \(V_X=[n_a/n_1]\) 记其实不分歧幂类，\(E=\langle V_X:X\in\Gamma\rangle\)，\(m=\dim E\)。这里 \(V_1=0\)，实际点的仿射包也是 \(E\)。若不同标签给相同实际点，则对应比在 \(F=\mathbf Q(\zeta_p)^+\) 已有 \(p\) 次根，给出理想支撑严格减小的规范后继。

以下定理在同一纤维内同时改变分母，从矩阵秩限制一组独立杯积测试。它特别排除了三维实际空间恰有一个第一层圆分可见商方向的情形，即使已有一些标签给出相同幂类。原域规范态的存在及同一坐标的边等式是第二情形输入。[规范实态与严格后继](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md) · [共同坐标的补数杯积公式，第 9–11 节](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

## 1. 隔离一个线性泛函的测试

设 \(\mathcal V\) 为在 \(p\) 外各赋值都是 \(p\) 的倍数的实幂类空间，其中每个元素都可作补数等式的第一输入。令 \(\theta_{2h}=e_{2h}[1-\zeta_p]\)，有效指标为 \(2\le h\le g-1\)，并置
\[
 f_h(X,Y)=2\sum_{i=1}^{h-1}\binom{2h}{2i}X^iY^{h-i}.
\]
对 \(0\ne\ell\in E^\vee\)，定义
\[
 Z_\ell=\{z\in\mathcal V:H(z,\theta_{2h},v)=0
                 \quad(v\in\ker\ell,\ 2\le h\le g-1)\}.
\]
对 \(z\in Z_\ell\) 有唯一系数 \(a_h(z)\) 使 \(H(z,\theta_{2h},v)=a_h(z)\ell(v)\) 对 \(v\in E\) 成立。记这些系数行的空间维数为 \(r_\ell\)。可以只取已知的一批合法测试；其独立行数给 \(r_\ell\) 的下界。这里允许 \(H(z,E,E)\ne0\)。

**定理【本稿推导】。** 任一实际规范态对 \(m\ge1\) 及每个 \(\ell\ne0\) 均满足
\[
                                  r_\ell\le m.                      \tag{1}
\]
尤其在一个候选三维实际空间上，若四个独立测试行都隔离同一个线性泛函，该空间便不能作为实际点的张成空间。这些测试行可以来自非圆分虚单位。

置 \(u_X=\ell(V_X)\)，\(P_z(X,Y)=\sum_h a_h(z)f_h(X,Y)\)。取与两标签无关的幂类 \(P=[(A+B)^2/n_1]-e_0[\kappa]\)。共同坐标的边等式与 \(H(z,V_Y,V_Y)=0\) 给出
\[
 (u_X-u_Y)P_z(X,Y)
 =H(z,V_Y,V_X)-H(z,P,V_X)+H(z,P,V_Y).                             \tag{2}
\]
在对角 \(X=Y\) 两边均为零。固定 \(Y\) 时，右边作为 \(X\) 的函数在同一个空间
\[
  \mathcal S=\{(c+\lambda(V_X))_{X\in\Gamma}:c\in\mathbf F_p,\
      \lambda\in E^\vee\},\qquad \dim\mathcal S=m+1.
\]
对任一非空等值纤维 \(B=\{X:u_X=u_B\}\)，记 \(n=|B|\)，\(d_B=\dim\operatorname{aff}\{V_X:X\in B\}\)。限制 \(\mathcal S\) 到 \(B\) 的秩是 \(d_B+1\)，故其中在 \(B\) 消失的子空间维数为 \(m-d_B\)。因为实际点仿射张满 \(E\)，\(\ell\ne0\) 保证至少有两个非空纤维。

**先固定一个分母。** 对 \(Y\in B\)，随 \(z\) 变化的多项式 \(P_z(X,Y)\) 张成 \(r_\ell\) 维空间。每个有效 \(h\) 的最高 \(X\) 次项是 \(2\binom{2h}{2}Y X^{h-1}\)，系数非零，次数互异且至多 \(g-2\)。这些多项式都被 \(X\) 整除，除以 \(X\) 后次数小于 \(g-2\)。在 \(\Gamma\setminus B\) 的 \(g-n\) 个点上同时为零的这类多项式构成的空间维数至多 \(\max(0,n-2)\)。乘上 \(u_X-u_B\) 后其余列向量由 (2) 全在 \(\mathcal S\) 中且在 \(B\) 上为零，故
\[
                         r_\ell\le m-d_B+\max(0,n-2).              \tag{3}
\]

**再让分母遍历整个纤维。** 固定 \(z\) 及 \(B\)，令 \(X\in\Gamma\setminus B,\ Y\in B\)。式 (2) 中 \(u_X-u_B\) 是只依赖于行 \(X\) 的非零因子，全部列仍由在 \(B\) 消失的 \(\mathcal S\) 给出。另一方面，固定 \(X\) 时，右边是 \(V_Y\) 的仿射函数；限制在 \(B\) 后，所有行都属于至多 \(d_B+1\) 维的同一个函数空间。除以各行的非零因子保留矩阵的秩。因此
\[
          \operatorname{rank}\big(P_z(X,Y)\big)_{X\notin B,\ Y\in B}
                        \le \min(m-d_B,d_B+1).                     \tag{4}
\]
当该测试行非零且最高非零指标为 \(H\) 时，令 \(k=H-1\)。\(P_z(X,Y)\) 在 \(X,\ldots,X^k\) 与 \(Y,\ldots,Y^k\) 两组幂上的系数矩阵可逆。其 \(i+j>H\) 的项全为零，\(i+j=H\) 的反对角项 \(2a_H(z)\binom{2H}{2i}\) 全非零，因 \(2H\le p-3\)。于是 (4) 的矩阵是两个取值矩阵与此可逆方阵的积。两端取值矩阵的秩分别为 \(\min(g-n,k)\)、\(\min(n,k)\)，这是不同非零点的 Vandermonde 行列式。由乘积的秩下界，
\[
   \operatorname{rank}\big(P_z(X,Y)\big)_{X\notin B,\ Y\in B}
       \ge \min(g-n,k)+\min(n,k)-k
       =\min(n,g-n,k,g-k).                                       \tag{5}
\]

反设 \(r_\ell\ge m+1\)。由 (3)，每个纤维均满足 \(n\ge d_B+3\)，包括同一纤维的全部实际点相等的情形。取大小最小的非空纤维 \(B\)。因至少有两个纤维，\(g-n\ge n\)。令
\[
  j=\min(m-d_B,d_B+1)+1.
\]
因 \(B\) 落在一个 \(\ell\) 等值超平面中，\(0\le d_B\le m-1\)，故 \(2\le j\le\lfloor(m+1)/2\rfloor+1\)。同时 \(n,g-n\ge d_B+3>j\)。将测试行空间从高指标向下做消元，能取到 \(r_\ell\) 个不同的最高非零指标。在 \(1\le H-1\le g-2\) 中，区间 \([j,g-j]\) 外至多有 \((j-1)+(j-2)=2j-3\le m\) 个整数。故有一行满足 \(j\le k=H-1\le g-j\)。由 (5) 它的跨块秩至少 \(j\)，与 (4) 矛盾，证得 (1)。证明中只用标签 \(X\) 在 \(\Gamma\) 内互异，允许不同标签的 \(V_X\) 相等。

## 2. 恰有一个圆分可见商的实际空间

设 \(R_0\) 为在第一层全部圆分 \(p\)-单位杯积上取零的实不分歧根式空间。假设 \(\dim E/(E\cap R_0)=1\)，取以 \(E\cap R_0\) 为核的 \(\ell\)，并选 \(U\in E\) 使 \(\ell(U)=1\)。在有效圆分测试上有
\[
 H(\theta_{2i},\theta_{2h},v)
          =H(\theta_{2i},\theta_{2h},U)\ell(v)
                               \qquad(v\in E).
\]
故 \(r_\ell\) 至少为交替矩阵 \(\mathcal A(U)=(H(\theta_{2i},\theta_{2h},U))_{2\le i,h\le g-1}\) 的秩 \(r_U\)。取另一原像 \(U\) 不影响这个矩阵。对 \(p\ge37\)，真实可见性保证 \(r_U\ge4\)，包括 \(U\) 有多个权分量的情形。理由是在有圆分读数的最大高总次上至少有两对不同的非零无序指标，对应的四个指标以上按互补顺序给出一个对角非零的三角子矩阵。[有效圆分交替矩阵的秩与单对的排除，第 6.1 节](SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)

**推论【本稿推导】。** 对 \(p\ge37\)，实际规范态若有 \(\dim E/(E\cap R_0)=1\)，则 \(m\ge4\)。因此有两个第一层圆分不可见方向和一个可见商方向的候选三维空间，不能由这些范数比实际张成。此结论允许 \(H|_{E^3}\ne0\)，也允许不同标签的实际点已重合。一般地，(1) 及 \(r_U\) 为偶数给出
\[
                              4\le r_U\le2\lfloor m/2\rfloor .      \tag{6}
\]
例如给定 \(m\ge4\)，置 \(r=2\lfloor m/2\rfloor\)，\(K_2(r)=\lfloor(3\binom{3r-1}{2}-2)/2\rfloor\)。上述秩的既有 Bernoulli 必要条件还给出，若确实存在这个单可见商态，则
\[
            p\mid\prod_{\alpha=2}^{K_2(r)+1}
                               |\operatorname{num}(B_{2\alpha})|.
\]
这对固定 \(m\) 只留下有限组候选素数。[同一高总次的三点零阶界，第 2 节](SECOND_CASE_THE_SAME_ODD_VECTOR_IN_TWO_CUP_PRODUCTS.md)

## 3. 保持到后继的充分条件

式 (1) 和 (6) 排除的是给定的候选实际张成空间。要取得严格后继，可以用它们排除包含于某个环境 \(L\) 的每个非零实际空间，使 \(E=0\)。若已由射线标记或其他算术条件证明每个可达规范态都落在同一固定空间 \(L\) 内，可在 \(L\) 上一次检验下述条件。

取完整旗 \(0=L_0\subset L_1\subset\cdots\subset L_M=L\)，其中 \(\dim L_i=i\)。取 \(\ell_i\in L_i^\vee\) 使其核为 \(L_{i-1}\)。对每个 \(i\ge2\)，若在 \(L_i\) 上至少有 \(i+1\) 个独立测试行隔离 \(\ell_i\)，并且在 \(L_1\) 上有一个测试 \(H(z,\theta_{2h},L_1)\ne0\)，则这些规范态的全部范数比在 \(F\) 开根。反设 \(E\ne0\)，取最小 \(i\) 使 \(E\subseteq L_i\)。限制后的 \(\ell_i|_E\ne0\)，各行的系数序列原样保留。若 \(i\ge2\)，由 (1) 须 \(i+1\le r_{\ell_i|_E}\le\dim E\le i\)，矛盾。

若 \(i=1\)，实际点均在一条通过原点的直线上，故 (2) 中 \(H(z,V_Y,V_X)=0\)，且 \(H(z,P,V_X-V_Y)=c(u_X-u_Y)\) 有固定标量 \(c\)。选上述非零测试行。多项式 \(P_z(X,Y)+c\) 于不同 \(u\) 纤维之间全零。其全体列空间由第 1 节的可逆反对角系数矩阵给出，是 \(X,\ldots,X^{H-1}\) 的取值空间，若 \(c\ne0\) 还含常数。两者仅差逐坐标可逆乘法即为次数小于某个 \(0<k<g\) 的全体多项式取值空间。这样的空间不能按两个非空坐标块成直和，因为支撑在大小分别为 \(n,g-n\) 的两部分上的子空间维数之和为 \(\max(0,k-g+n)+\max(0,k-n)<k\)。跨块全零的矩阵却会给出这样的直和，矛盾。故 \(E=0\)，任选一条边即可严格降低根理想支撑；只要上述环境约束保持就可迭代。[跨块全零与多项式列空间，第 2 节](SECOND_CASE_TRIANGLE_AREAS_AND_ALTERNATING_FORMS_ON_THE_ACTUAL_SPAN.md) · [射线约束向后继的保持，第 5–6 节](SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)

特别地，若 \(L\) 三维且仅有一个圆分可见商，其可见商的四行已满足 \(i=3\) 的要求。仍需在二维盲子空间 \(L\cap R_0\) 及其中的最后一条直线上另行验证所需的虚单位测试或其他开根判据。第一情形的野素条件不提供这里使用的规范实幂类空间和严格后继。

## 4. 不选坐标的超平面判据与纯权输入

对 \(A\subset E\) 定义 \(B(A)\subset\mathcal V^\vee\)，由所有 \(z\mapsto H(z,\theta_{2h},u)\)（\(u\in A,\ 2\le h<g\)）张成。对任一超平面 \(A=\ker\ell\) 有
\[
                 \dim B(E)-\dim B(A)=r_\ell\le\dim E .
\]
确实，\(Z_\ell\) 恰为 \(B(A)\) 的零化子。取 \(\ell(U)=1\)，系数行映射的对偶像由 \(z\mapsto H(z,\theta_{2h},U)\) 在 \(Z_\ell\) 上的限制张成。其维数正是这些函数模 \(B(A)\) 后张成的维数；有限维对偶与 \(E=A+\mathbf F_p U\) 给出等式。也可事先将测试空间换为 \(\Theta\)，得到只用圆分杯积的超平面不等式。

特别地，设已知 \(E\subset L=L_0\oplus\bigoplus_{\alpha}\mathbf F_p U_\alpha\)，其中 \(L_0\subset R_0\)，各 \(U_\alpha\) 为不同单一特征的方向。令 \(S_\alpha\) 为全部有效输入半权 \(i\)，使某个 \(h\) 满足 \(H(\theta_{2i},\theta_{2h},U_\alpha)\ne0\)。对一个给定的 \(\alpha\)，若
\[
                  \#\bigl(S_\alpha\setminus\!\bigcup_{\beta\ne\alpha}S_\beta\bigr)>\dim L ,
\]
则实际空间在 \(U_\alpha\) 上的坐标恒零。事实上，这些首槽全杀其他方向；按特征选取法则，它们在 \(U_\alpha\) 上各有唯一非零列，且不同首槽的列互异。因此若该坐标在 \(E\) 上非零，便得到超过 \(\dim E\) 个独立行隔离同一泛函，违反 (1)。可以在删去该方向后的空间再作判定。这个条件只须知道每个实际输入对的非零性，无须计算不同可见方向之间的系数比。若知道更小的实际维数上界，也可直接用它代替右端的 \(\dim L\)。

## 5. 当改变分母的交替修正全为零

在任意规范态定义 \(w\) 为下列特征权的个数：存在 \(u\in E\)，其在该权上的投影可由一对圆分 \(p\)-单位检出。这等于 \(E\) 的全部伽罗瓦共轭在 \(R/R_0\) 中所占的特征权数，与不能检出的权数无关；允许单个权有重数。设 \(H(\Theta,E,E)=0\)。若 \(w>0\)，令 \(C(w)=(2w+1)(8w^2-2w-1)+2\)。则
\[
                    w>0\quad\Longrightarrow\quad g<2C(w).
\]
为证，选被检出的一个实际投影。内部非消失定理给一对纯圆分输入，半权为 \(b,h\)，\(h>g/2\)，它们的泛函 \(\lambda(u)=H(\theta_{2b},\theta_{2h},u)\) 在 \(E\) 上非零。这一对只读选定的权。标量函数 \(\lambda(V_X)\) 因 \(V_1=0\) 而非常数，取任一非零 Fourier 频率 \(\nu\) 使相应系数非零。对测试 \(z=\theta_{2b}\) 使用全部分母，交替修正依假设为零，固定项只产生单变量函数。取总频率 \(t=h+\nu\bmod g\)，在 \(i\ne0,t\) 的混合位置得到有限差分列的线性关系。同行中每一有效半权只读一个根式权，未被检出的投影不给任何系数，故至多有 \(w\) 列。所选半权 \(h\) 的系数非零，且 \(t\ne h\)。若 \(g\ge2C(w)\)，则 \(h>C(w)\ge4\)，该列非零，违反列分离定理。这个证明使大小界只依赖可能给出圆分读数的权，无须控制盲方向在实际空间中的维数或频率。[混合频率边方程，§4](SECOND_CASE_TRIANGLE_RELATIONS_FOR_COMMON_COORDINATE_CUP_VALUES.md) · [有限差分列分离，§2](SECOND_CASE_CASORATIAN_BOUNDS_FOR_ARBITRARY_WEIGHT_SPECTRA.md) · [内部非消失](FERMAT_HOMOGENEOUS_MANIN_SYMBOLS_AND_THE_RANK_THREE_SHIFT.md)

**至多五个可检测权的所有指数。** 若 \(H(\Theta,E,E)=0\) 且 \(w\le5\)，则 \(E\subset R_0\)。只需补足 \(g<2C(5)=4162\) 的指数 \(p<8325\)。已有的伯努利指标普查给 \(p\le8585\) 的每个素数至多三个不规则指标，且这个范围的实类数均素于 \(p\)。反射与逐权圆分检测定理使整个实不分歧环境至多为三个可检出的不同单权。环境二维以下用任意二维实际空间定理；恰三维时用已有的三单权全域下降定理。这样对小范围的任意规范实态亦成立。这一有限部分只使用已核过的指数资料及相应的单权证明。[指标数与可复核范围，§2](SECOND_CASE_FOUR_SIMPLE_WEIGHTS_AND_THE_TWO_REFLECTION_CENTERS.md) · [Hart–Harvey–Ong 的实类数计算](https://doi.org/10.1090/mcom/3211) · [三单权全指数定理，§7](SECOND_CASE_SEPARATING_SEVERAL_NEARBY_CHARACTER_WEIGHTS.md) · [六个有限边界](SECOND_CASE_THREE_SMALL_SINGLE_WEIGHTS_ALL_NORM_RATIOS.md) · [二维实际空间定理](SECOND_CASE_ARBITRARY_VISIBLE_ACTUAL_PLANES.md)

特别地，任意本原整数第二情形起点若 \(\dim E\le5\)，则 \(E\subset R_0\)。整数坐标的轨道在各权至多生成一条线，故 \(w\le\dim E\)；关于这个起点的四、五维定理及其低维部分给出 \(H(\Theta,E,E)=0\)。若某个实际方向被圆分配对检出，整数起点的实际维数至少六。在已核实 \(R_0=0\) 的指数，至多五维的整数起点便有全部原域实根。继承原整数轨道的论证止于首步；对一般实后继，可重新检验上述 \(H(\Theta,E,E)\) 与可见权数条件。[整数四、五维交替修正消失及其有限范围](SECOND_CASE_THE_FOUR_DIMENSIONAL_ACTUAL_INTEGER_RADICAL.md)
