# 多个圆分单位合成域的类群秩与完全交长度

设普通类群秩 \(h=6\)，且假想的第二情形反例使底层圆分 \(p\)-单位的实际奇权杯积像全零。记 \(K=\mathbf Q(\zeta_p),\ g=(p-1)/2,\ h^\pm=\dim A^\pm,\ A=\mathrm{Cl}(K)/p,\ k=\mathbf F_p\)。选取互异奇权的 \(m\) 个圆分单位根式，取合成域 \(N\)，写 \(H=\operatorname{Gal}(N/K)\simeq k^m,\ R=k[H],\ I=\ker(R\to k)\) 和 \(B=\mathrm{Cl}(\mathcal O_N[1/p])/p\)。关系空间由底域全部伪单位模上域范数给出，关系的最低次数由同时严格提升给出。[共同范数、精确关系空间及两个初始次数](FERMAT_RANK_SIX_SIMULTANEOUS_CYCLOTOMIC_NORMS_AND_RELATIONS.md)

**定理【本稿推导】。** 设这些权的选择给出下列三个算术输入：\(g-9\le m\le g\)，\(B/I^2B\simeq(R/I^2)^6\)，且极小关系的奇、偶维数分别至多 \(h^-+1,\ g+h^+\)。令
\[
 a=h^-+1,\quad c=g+7-m,\quad D=2m-a,\quad
 F(n)=\sum_{j=0}^{\min(n,D)}[T^j](1+T)^a(1+T+T^2)^{m-a}.
\]
对每个整数 \(n\ge0\) 都有
\[
   \dim_k B/I^{n+1}B\ \ge\
   \left\lceil
   \frac{F(n)}{\binom{c+\lfloor\min(n,D)/3\rfloor}{c}}
   \right\rceil .                                                     \tag{1}
\]
特别取 \(n=D<p\)，有
\[
 \dim_k B\ \ge\
 \frac{2^a3^{m-a}}{\binom{c+\lfloor D/3\rfloor}{c}}
 \ \ge\ \frac{32\cdot3^{g-14}}
 {\binom{16+\lfloor(2g-4)/3\rfloor}{16}}.                            \tag{2}
\]
这里 \(p\ge37\)，四种秩六谱均给 \(h^-\in\{3,4\}\)，故 \(a\in\{4,5\},\ m\ge9\)。进一步利用中间分次的集中性，第 4 节证明同一增广商已有
\[
             \dim_k B/I^{D+1}B\ \ge\
                       16\cdot3^{g-14}/\lceil2\sqrt g\rceil^{16}.
\]
因而同一合成域的分裂类群秩满足 \(\log\dim_k B\ge g\log3-8\log g-O(1)\)。

## 1. 从奇权生成元得到循环商

在底层 \(A=B/IB\) 选择一条奇权生成线，补足算术特征基。因 \(|\Delta|=p-1\)，每个基向量可用特征幂等元提升到 \(B\)。据此取等变极小自由表示 \(R^6\twoheadrightarrow B\)，关系子模记为 \(M\)。由模 \(I^2\) 的同构有 \(M\subset I^2 R^6\)。在 \(M/IM\) 分别取奇、偶关系的特征基，同样等变提升到 \(M\)，Nakayama 给实际的关系生成元。把其余五个自由生成元送到零，得到 \(B\) 的循环商 \(R/J\)。理想 \(J\) 由各关系沿选定生成元的坐标生成。

在 \(I/I^2\simeq H\) 上复共轭为 \(-1\)，故在 \(I^2/I^3\) 上为 \(+1\)。保留的头生成元为奇，因而任一偶关系在其坐标上的二次项恒零。补零关系并重排后，可写
\[
  J=(f_1,\ldots,f_{g+7}),\qquad
  f_1,\ldots,f_a\in I^2,\qquad f_{a+1},\ldots,f_{g+7}\in I^3.
                                                                    \tag{3}
\]
关系计数的权号可由 \(\operatorname{Ext}^1_R(B,k)=(M/IM)^\vee\) 核对：极小性保证每个 \(R^6\to k\) 在 \(M\) 上消失。紧支撑二次群对偶于 \(H^1_S(K,\mu_p)\)；取反权不改变奇偶性。Kummer 序列给后者奇维 \(h^-+1\)，其中额外一维是根单位，偶维为 \(g+h^+\)。若实际关系更少，(3) 的零关系属于任一指定的理想幂。[底层谱与 \(h^\pm\)](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [分裂类群及增广商的约定](FERMAT_RANK_SIX_BICYCLIC_CLASS_GROUP_AND_MIXED_NORMS.md)

## 2. 正特征截断与泛型取值

取 \(H\) 的基，在群环中令 \(x_i=\sigma_i-1\)，则
\[
            R=k[x_1,\ldots,x_m]/(x_1^p,\ldots,x_m^p).
\]
这是因为 \(H\) 的指数为 \(p\)，并且两侧维数均为 \(p^m\)。先扩标量至 \(\bar k\)，这保持所有有限向量空间的维数。关系的系数允许在整个仿射参数空间
\[
              \mathcal V=(I^2)^a\times(I^3)^{g+7-a}
\]
中变化。算术关系即使满足更多方程，也仍是其中一个点。

固定 \(n\)，把每组关系映入有限代数 \(R_n=R/I^{n+1}\)。取乘法矩阵 \(R_n^{g+7}\to R_n,\ (v_j)\mapsto\sum v_jf_j\)。商长度是目标维数减去矩阵秩，矩阵条目是参数的线性多项式。因此商长度在一个非空 Zariski 开集上取全局最小值。只要在另一个非空开集的每点证明同一数值下界，就可用不可约性令两开集相交，从而把下界传到每一个算术关系组。这个论证允许完成计算后返回原有限域。

把前 \(m\) 条以每个变量的指数小于 \(p\) 的单项式唯一抬升到幂级数环 \(S=\bar k[[x_1,\ldots,x_m]]\)，记极大理想为 \(\mathfrak m\)。记 \(d_i=2\ (i\le a),\ d_i=3\ (a<i\le m)\)。它们的 \(d_i\) 次齐次部分可以任取，因为 \(d_i<p\)。这些齐次部分在 \(\mathbf P^{m-1}\) 无公共零点是非空开条件：有公共零点的闭关联簇在投影下为闭集，而 \(x_i^{d_i}\) 给出一个没有公共零点的例子。于是首项构成多项式环的齐次参数系，在多项式环的齐次极大理想处为正则序列，也在整个分次环中为正则序列。后一点可逐步检验：任何齐次核元素在齐次极大理想处局部化后仍非零。[Cohen–Macaulay 环中参数系的正则性](https://stacks.math.columbia.edu/tag/02JN)

在此开集取 \(A'=S/(f_1,\ldots,f_m)\)。逐条相除给
\[
       \mathrm{gr}_{\mathfrak m} A'=
          \bar k[x_1,\ldots,x_m]/(\mathrm{in}(f_1),\ldots,\mathrm{in}(f_m)).
                                                                    \tag{4}
\]
确实在前一步的商中，\(\mathrm{in}(f_i)\) 是非零因子。任一非零 \(z\) 都满足 \(\operatorname{ord}(f_i z)=d_i+\operatorname{ord}(z)\)，因而这一步主理想的初始理想恰是 \((\mathrm{in}(f_i))\)。各步商均完备分离，归纳即得 (4)。对齐次正则序列逐条取乘法正合列，(4) 的 Hilbert 多项式为
\[
          \prod_{i=1}^m(1+T+\cdots+T^{d_i-1})
                  =(1+T)^a(1+T+T^2)^{m-a}.
\]
最高次数为 \(D=2m-a\)，故 \(\mathfrak m^{D+1} A'=\mathfrak m^{D+2} A'=0\)，第二个等号用 Nakayama。又 \(D\le2g=p-1\)，每个 \(x_i^p\) 在 \(A'\) 中已为零。于是回到原来的截断群环时，前 \(m\) 条关系的商正是 \(A'\)，没有丢失任何长度。该说明只用于上述开集；特殊关系组的长度下界由矩阵秩导回。

## 3. 余下的三次关系

令 \(A_n'=A'/\mathfrak m^{n+1}A'\)。它的长度是 \(F(n)\)，极大理想的 \((1+\min(n,D))\) 次幂为零。记 \(z_1,\ldots,z_c\) 为其余关系在 \(A_n'\) 的像，每个都在极大理想三次幂中。子代数 \(T_n=\bar k[z_1,\ldots,z_c]\) 是局部 Artin 环。设 \(l=\lfloor\min(n,D)/3\rfloor\)，则 \(z_i\) 的任一总次数 \(>l\) 的单项式都为零。因此
\[
                     \dim_{\bar k}T_n\le\binom{c+l}{c}.
\]
令 \(q_n=\dim_{\bar k}A_n'/(z_1,\ldots,z_c)A_n'\)，Nakayama 说明 \(A_n'\) 作为 \(T_n\) 模可由 \(q_n\) 元生成。于是 \(F(n)\le q_n\binom{c+l}{c}\)。这逐点控制上述开集里其余 \(c\) 条关系允许的全部取值。由第 2 节的最小值开集以及 \(B/I^{n+1}B\twoheadrightarrow R/(J,I^{n+1})\)，得到 (1)。取 \(n=D\) 时 \(F(D)=2^a3^{m-a}\)，再用 \(a\le5,\ m\ge g-9,\ c\le16,\ D\le2g-4\)，得 (2)。

特别取 \(n=m\)，上面的 Hilbert 多项式关于次数 \(D/2\) 对称，而 \(m\ge D/2\)。故 (1) 的分子已经至少是 \(2^{a-1}3^{m-a}\)。这些数值界只给合成域的分裂类群下界；要从中排除费马反例，还需要同一算术分支的不相容条件。

## 4. 利用完全交的中间分次减少多项式损失

写 \(L_0=2^a3^{m-a}\)。取 \(n=D\)，此时 \(A_D'=A'\)。除式 (2) 之外，任一整数 \(q\ge1\) 都给
\[
  \dim B\ \ge\
 L_0\,\frac{1-2c\exp(-9q^2/(8m))}{q^c}.                            \tag{5}
\]
事实上对 \(v\in\mathfrak m^{3q}A'\) 有
\[
                 \dim(vA')\le 2L_0\exp(-9q^2/(8m)).
\]
当 \(3q>D\) 时左侧为零。否则取整数 \(s=\lfloor(D-3q+1)/2\rfloor\)。把乘 \(v\) 的定义域按 \(\mathfrak m^s A'\) 分开：低阶部分维数 \(F(s-1)\)，高阶部分的像在 \(\mathfrak m^{s+3q}A'\)，按 Hilbert 函数对称性该层维数为 \(F(D-s-3q)\)，约定 \(F(-1)=0\)。两处指标均至多 \((D-3q)/2\)。\(F(t)/L_0\) 是 \(m\) 个独立均匀整数之和不超过 \(t\) 的概率，其中 \(a\) 个从 \(\{0,1\}\) 取值，其余从 \(\{0,1,2\}\) 取值，均值之和为 \(D/2\)。每个中心化变量在参数 \(b\) 的矩母函数分别为 \(\cosh(b/2)\) 或 \((1+2\cosh b)/3\)，均至多 \(e^{b^2/2}\)，可由幂级数逐项比较。以 \(b=3q/(2m)\) 作指数 Markov 估计，即得所列像维界。

只取 \(c\) 个纯幂，令 \(K_q=(z_1^q,\ldots,z_c^q)A'\)，\(J'=(z_1,\ldots,z_c)A'\)。每个纯幂都属于 \(\mathfrak m^{3q}\)，于是上述像维界之和给 \(\dim K_q\le 2cL_0\exp(-9q^2/(8m))\)。另一方面 \(A'/K_q\) 中的 \(z_i\) 各自的 \(q\) 次幂为零，它们生成的子代数维数至多 \(q^c\)。同第 3 节用 Nakayama 有
\[
                     \dim A'/K_q\ \le\ q^c\dim A'/J'.
\]
两式给 (5)，仍按第 2 节从开集传回所有算术关系。取 \(q=\lceil\sqrt{(8m/9)\log(4c)}\rceil\) 使 (5) 分子中的扣除项至多 \(1/2\)。因 \(c\le16\)，亦可直接取 \(q=\lceil2\sqrt m\rceil\)，此时 \(2c\exp(-9q^2/(8m))\le32e^{-9/2}<1/2\)，故对全部所考察的 \(p\) 都有
\[
      \dim B/I^{D+1}B\ \ge\
         \frac{2^{a-1}3^{m-a}}{\lceil2\sqrt m\rceil^{c}}
         \ \ge\ \frac{16\cdot 3^{g-14}}{\lceil2\sqrt g\rceil^{16}} .
                                                                        \tag{6}
\]
因此随 \(g\) 增长，(2) 中至多十六次的多项式分母可以换成 \(O(g^8)\)。
