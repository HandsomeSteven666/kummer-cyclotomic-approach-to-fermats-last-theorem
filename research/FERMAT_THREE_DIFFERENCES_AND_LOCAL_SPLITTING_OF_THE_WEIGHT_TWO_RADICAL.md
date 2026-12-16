# 三条幂差、权二根式在原轴素处分裂与坐标范数

设 \(a^p+b^p+c^p=0\) 是本原、非零的第一情形假想整数点，置 \(F=\mathbf Q(\rho),\ E=F(\zeta)\)，其中 \(\rho^2+\rho+1=0,\ \zeta=\zeta_p\)。记 \(V=a^{2p}+a^pb^p+b^{2p}\)、\(r^p=V,\ M=E(r)\)。保留满剩余次数、单一有效公共素 \(q\) 的秩一假设。写
\[
 A_a=a^2-bc,\quad A_b=b^2-ca,\quad A_c=c^2-ab,\qquad
 V=(a^2)^p-(bc)^p=(b^2)^p-(ca)^p=(c^2)^p-(ab)^p.                     \tag{1}
\]
三条轴 \(A_a,A_b,A_c\) 的每一颗素因子在实际权二扩张 \(E(\sqrt[p]{\alpha_2})/E\) 完全分裂。此外，对 \(p\ge107\)，三个轴整数都是同一个 \(p^{27}\) 次扩张的全局范数，而定向的 \(z=\pi/\bar\pi\) 在该扩张中有非零范数障碍。最后证明三个权二坐标幂类在通用费马曲线上给出三个独立的范数障碍，解释何以直接组合三条恒等式无法在函数域中写出 \(k_2\)。[规范 \(k_2\) 的支撑充要条件，第 8–9 节](FERMAT_PURE_FIELD_RELATIVE_UNITS_AND_THE_UNIQUE_RAMIFIED_LIFT_OBSTRUCTION.md) · [二十六个实际坐标权及联合范数，第 7 节](FERMAT_EISENSTEIN_UNIT_AT_THREE_AND_THE_HEIGHT_OF_THE_NORMALIZED_RAY_CHARACTER.md)

后续将本稿式 (3) 取到类群为零的权 \(p-3\)，得到每颗非零相位素处 \([V]=[3]\)。因此下面 (5d) 的两项在该分支不能同时成立，只有共同零相位素还可能使规范字符升层。[全部非零相位的分裂定理及整范数后果，§4](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md)

## 1. 在消失因子上保留导数

依次令 \(t_e=a/b,b/c,c/a\)，并记
\[
 Q_j(t)=\frac{t-\rho\zeta^j}{t-\rho^2\zeta^j},\quad
 H(t)=t^{2p}+t^p+1,\quad
 C_s=\frac{1-\rho\zeta^s}{1-\zeta^s}\quad(s\ne0),\quad
 C_0=p\rho^{p-1}(2\rho^p+1)(\rho-\rho^2).
\]
有 \(C_0=\pm3p\rho^{p-1}\)。对 \(\ell\mid V,\ \ell\ne3,p\)，在 \(E\) 上选一颗素 \(v\)，使三边同取正向 \(t_e^p=\rho^p\bmod v\)。总能如此选择，因为三者的 \(p\) 次幂之比在同一三次单位根上，反向由 \(\iota\) 交换。各边相位 \(h_e\in\mathbf F_p\) 由 \(t_e=\rho\zeta^{h_e}\bmod v\) 定义，且 \(\sum h_e=0\)。在 \(E_v^\times/E_v^{\times p}\) 中有精确等式
\[
                  [Q_j(t_e)]=\mathbf1_{j=h_e}[V]-[C_{j-h_e}].           \tag{2}
\]
若 \(j\ne h_e\)，直接在剩余域代入 \(t_e\) 即得，上下均为单位。若 \(j=h_e\)，置 \(t_0=\rho\zeta^j\)，在剩余域中
\[
 \frac{H(t_e)}{Q_j(t_e)}
  \equiv H'(t_0)(t_0-\rho^2\zeta^j)
  =p\rho^{p-1}(2\rho^p+1)(\rho-\rho^2)=C_0 .
\]
因 \(p\ne\ell\)，同剩余的两个单位之商为 \(p\) 次幂。若 \(t_e=x/y\)，则 \(H(t_e)=V/y^{2p}\)，给 (2)。式 (2) 按幂类成立，无须 \(V\) 在该完成可开根。每个 \(C_s,\ s\ne0\)，仅在 \(p\) 上可能有非零赋值，因为 \(1-\rho\zeta^s\) 是单位，范数到 \(F\) 是 \((1-\rho^p)/(1-\rho)\in\mu_6\)。

对偶数 \(2\le n\le p-3\) 取 \(f_n(j)=j^{-n}\)（\(j\ne0\)），另置 \(f_n(0)=0\)。定义
\[
 U_{e,n}=\sum_{j\ne0} f_n(j)[Q_j(t_e)],
 \qquad K_n(h)=\sum_{j\ne0} f_n(j)[C_{j-h}].
\]
第一式是底域幂类的 \(\chi_n=\varepsilon\omega^n\) 投影，差一个与边无关的非零标量。于是
\[
                 (U_{e,n})_v=f_n(h_e)[V]_v-K_n(h_e)_v.                 \tag{3}
\]
对于 \(n=2,4,\ldots,52\)，三条 \(U_{e,n}\) 共线，其中至少一个非零。它们的相对坐标可取在 \(p\) 表示同一特征权的已知导数
\[
  L_{e,n}=\frac{P_n(t_e\bmod p)}{(t_e^2+t_e+1)^n}\quad\bmod p.
\]
这是因为秩一时底域各偶权伪单位的野局部化单射，而其目标是一维。因此 (3) 在每颗定向 \(v\) 上还须满足 \(L_{e,n}(U_{e',n})_v=L_{e',n}(U_{e,n})_v\)。这是实际边间的同一条线在不同位置的约束。[圆分投影、导数和 26 个非零证人，第 2–3 节](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md)

## 2. 三条轴上的强制分裂和新的剩余检验

令 \(\alpha_2\) 为 \(U_{e,2}\) 张成的线的任一个生成元。此权的三个野局部坐标正比于
\[
                          (a-b,\ b-c,\ c-a)\pmod p .
\]
它们两两不同，例如前两项之差 \(a-2b+c=-3b\bmod p\) 非零。故任意两边之差 \(U_{e,2}-U_{e',2}\) 都生成同一条非零全局线。[权二三边的确切坐标，第 7 节](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md)

**轴素分裂。** 若 \(\ell\mid A_aA_bA_c\)，则 \(\ell\) 在 \(E\) 的每颗上素都在 \(E(\sqrt[p]{\alpha_2})/E\) 完全分裂。由 (1)，\(\ell\mid V\)，而 \(p\nmid V\)。在三上 \(\alpha_2\) 本来可开根，因为其赋值被 \(p\) 整除，且 \(\iota\) 在惯性中对剩余平凡、在该线作用为负。对 \(\ell\ne3,p\)，例如 \(\ell\mid A_a\)，则 \(a/b=c/a\bmod v\)。故两条对应边的相位相等，(3) 说明它们在 \(E_v\) 定义相等的幂类，差为零。由于这个差本是 \(\alpha_2\) 的生成元，就得到完全分裂。循环排列给全部三轴。其余上素由 \(E/\mathbf Q\) 的特征等变性得到。这里也覆盖 \(V\) 在 \(E_v\) 不可开根的非公共轴素。

若 \(\ell\) 为非零相位轴素，则 \(\ell\equiv1\bmod 3p\)，两相等相位非零，第三相位为其负二倍。选上素及 \(\zeta\) 的剩余取向，使相等相位为 \(1\)。式 (3) 遂给
\[
           K_2(1)_v=[V]_v,\qquad
                  K_2(-2)_v=4^{-1}[V]_v .                              \tag{4}
\]
故当 \(v\) 在 \(M/E\) 完全分裂时，两个固定圆分数 \(K_2(1),K_2(-2)\) 的幂类在此同时为零。这里 \(K_2(h)\) 写在加法幂类群中，以下给出一个实际代表。取 \(m_j\in\{1,\ldots,p-1\}\) 满足 \(m_j=j^{-2}\bmod p\)，\(M_0=\sum_{j=1}^{p-1}m_j\)，则 \(m_1=1,\ p\mid M_0\)，并有
\[
 D_1=\prod_{j=1}^{p-1}C_{j-1}^{m_j},\qquad
       \mathcal E_1=\frac{D_1}{3(1-\zeta)^{p-M_0}}\in\mathcal O_E^\times.
                                                                            \tag{5}
\]
事实上在每个三上素 \(v_3(D_1)=2\)；在每个 \(p\) 上素，\(C_0\) 的赋值为 \(p-1\)、其余 \(C_s\) 的赋值为 \(-1\)，故 \(D_1\) 的赋值为 \(p-M_0\)。没有其它素贡献。特别 \(D_1\) 在 \(E\) 不是 \(p\) 次幂。若轴素还要满足规范二阶升层的条件 \(3\notin\mathbf F_\ell^{\times p}\)，则 (4)–(5) 在该取向给出
\[
                      [\mathcal E_1]_v=-[3]_v\ne0 .
\]
这给出了用 \(p,\ell\) 计算的固定单位必要条件，取向须由实际坐标指定。未证明 \(E(\sqrt[p]{D_1})\) 与原来各项检验的合成线性无交。

可以验证，这个新条件确实会剔除旧剩余检验允许的局部费马点。取 \(p=59,\ell=709,\rho\bmod\ell=227,\zeta\bmod\ell=551\)。将 \(b=1\) 固定，用 Hensel 引理在 \(a\equiv\rho\zeta\bmod\ell\) 的支上解 \(H(a)=\ell^p\)，再在 \(c\equiv(\rho\zeta)^{-1}\bmod\ell\) 的支上解 \(c^p=-a^p-1\)。两次均为简单根，所得点在 \(\mathbf Q_\ell\) 满足费马方程，\(V=\ell^p\)，而 \(b^2-ac=0\bmod\ell\)。三的 \((\ell-1)/p\) 次幂为 \(400\)，满足支撑稿旧检验；两个新读数 \(D_1^{(\ell-1)/p},D_{-2}^{(\ell-1)/p}\) 分别为 \(181,59\bmod709\)，均不为一，所以不能来自该秩一情形的全局点。此处 \(D_{-2}\) 是 \(K_2(-2)\) 的相同整数指数代表。另按 \(\ell^2\) 上的简单根提升检验 10393 个角分量，并核对第 4 节的六组完整矩阵秩。[局部复算](verify_three_differences_weight_two.py)

### 2.1 所有非零相位上，\(V\) 的单位部分由一枚显式单位确定

对任一非零相位素 \(\ell\mid V\)，\(\ell\equiv1\bmod 3p\)，故 \(E_v=\mathbf Q_\ell\)。写
\[
 {\bf h}=(h_1,h_2,h_3),\quad {\bf f}=(f_2(h_1),f_2(h_2),f_2(h_3)),
 \quad {\bf l}=(a-b,b-c,c-a)\bmod p .
\]
一定可以在 \(\mathbf F_p^3\) 求出 \({\bf d}\) 满足
\[
                        {\bf d}\cdot{\bf l}=0,\qquad
                        {\bf d}\cdot{\bf f}=1.                          \tag{5a}
\]
事实上 \(\sum l_e=0\)。若 \(\sum f_e\ne0\)，可径取 \({\bf d}=(1,1,1)/\sum f_e\)。若某一相位为零，其它两者互为相反数且非零，已经属于此种情形。若三个相位均非零，则由 \(\sum h_e=0\) 有
\[
        \sum_e f_e
         =\frac{(h_1^2+h_1h_2+h_2^2)^2}{h_1^2h_2^2h_3^2}.
\]
右端为零只会在 \(p\equiv1\bmod3\) 且 \(h_1,h_2,h_3\) 是同一个非零数乘以三个不同三次单位根时出现。这时 \(h_e^3\) 为同一常数，故 \({\bf f}\) 正比于 \({\bf h}\)，满足 \(f_1^2+f_1f_2+f_2^2=0\)。另一方面 \(l_1^2+l_1l_2+l_2^2=3(a^2+ab+b^2)\ne0\bmod p\)，由第一情形已证的三次小阶排除。于是 \({\bf f}\) 与 \({\bf l}\) 仍线性无关，证明 (5a)。

选 \(d_e\) 的任意整数提升，仍用 (5) 的 \(m_j,M_0\)。置 \(m_0=0\) 以及
\[
 B_0=\sum_e d_e m_{h_e},\qquad B_p=pB_0-M_0\sum_e d_e,\qquad
 \mathcal E({\bf h},{\bf d})=
 \frac{\displaystyle\prod_{e=1}^{3}\prod_{j=1}^{p-1}
                  C_{j-h_e}^{\,d_e m_j}}{3^{B_0}(1-\zeta)^{B_p}}
                   \ \in \mathcal O_E^\times .                          \tag{5b}
\]
三上、\(p\) 上全部赋值分别是 \(2B_0,B_p\)，单位性同 (5)。由 (5a) 有 \(B_0=1\bmod p,\ p\mid B_p\)。在 (3) 对三边以 \(d_e\) 求和，左端在全局原已为零，因为 \({\bf d}\cdot{\bf l}=0\)。于是得到
\[
       [\,V/\ell^{v_\ell(V)}\,]_v=[\,V\,]_v
                          =[\,3\mathcal E({\bf h},{\bf d})\,]_v .        \tag{5c}
\]
第一个等号用 \(p\mid v_\ell(V)\)。因此，对这类实际素，支撑定理第 9 节所需的可升层检验等价于
\[
  \big(3\mathcal E({\bf h},{\bf d})\big)^{(\ell-1)/p}=1,\qquad
                 3^{(\ell-1)/p}\ne1\quad\bmod v .                       \tag{5d}
\]
式 (5d) 只读 \((a:b:c)\bmod\ell\) 的相位、固定圆分数的剩余、以及在上面唯一的例外类型中所需的 \((a:b:c)\bmod p\)。不必计算 \(V\) 的 \(\ell\) 进重数或更高位坐标。每个给定相位和 \({\bf d}\) 的 \(3\mathcal E\) 在三上的赋值为二，故确实定义一条非平凡 Kummer 线。不同 \({\bf d}\) 会给不同单位，但在这颗实际素上的读数都由 (5c) 固定。全零相位没有 (5a)，不在这项替换之内。

## 3. 三个轴整数在次数 \(p^{27}\) 的联合扩张中均为范数

设 \(p\ge107\)，取前述 \(\alpha_n\) 的 26 条实际非零线，令
\[
  B=E(\sqrt[p]V,\sqrt[p]{\alpha_2},\sqrt[p]{\alpha_4},\ldots,
                         \sqrt[p]{\alpha_{52}}).
\]
则 \(A_a,A_b,A_c\) 各自属于 \(N_{B/E}B^\times\)。证明先取 \(i=a\)。若 \(\ell\mid A_a\)，因坐标两两互素有 \(\ell\nmid abc\)。在 \(\ell\ne p\) 处，
\[
      \frac{V}{A_a}=\sum_{j=0}^{p-1}(a^2)^{p-1-j}(bc)^j
             \equiv p(bc)^{p-1}\not\equiv0\bmod\ell .
\]
所以 \(v_\ell(A_a)=v_\ell(V)\)。除 \(3,q\) 外这些赋值都是 \(p\) 的倍数，且 \(B/E\) 在这些非野素不分歧、当地次数至多 \(p\)。在其余非野不分歧素，\(A_a\) 是单位。三与 \(q\) 上所有 \(\alpha_n\) 均可开根，当地只剩开 \(\sqrt[p]V\)。在 \(q\) 上，若 \(q\mid A_a\) 则 \(A_a/V\) 是有理当地单位，若 \(q\nmid A_a\) 则 \(A_a\) 本身是有理当地单位；因为 \(p\nmid q-1\)，这些单位均可开根。在三上同理论证，因为 \(p\ge5\)。所需时 \(V\) 本身也是该循环扩张的范数。至于 \(p\) 上，\(V\) 当地可开根，且 \(\Delta\) 固定每颗 \(E\) 的野素，作用在当地分解群上只可有权 \(\omega^{1-n}\)（\(n=2,4,\ldots,52\)）。这些权均非平凡。由局部互反的等变性，\(\mathbf Q_p^\times\) 的像为零，尤其 \(A_a\) 为局部范数。

从局部到全局，Tate 定理给范数障碍为 \(\bigwedge^2\operatorname{Gal}(B/E)\) 的等变商。开 \(V\) 根的方向为 \(\omega\)，各 \(\alpha_n\) 方向为 \(\varepsilon\omega^{1-n}\)。混合外积在 \(\iota\) 上为负，而两个不同 \(\alpha\) 方向的外积在 \(\Delta\) 上为 \(\omega^{2-n-m}\)；因 \(2<n+m\le102<p+1\)，这也不是平凡字符。所以三个有理轴整数所属的平凡字符没有障碍。对其它两轴轮换同证。对 \(\Delta\) 的一个 Hall 补取不动域，可用互素次数下降把三个元素范数同时实现于同一个 \(F\) 上 \(p^{27}\) 次扩张。相应的定向元素 \(z=\pi/\bar\pi\) 在此仍非全局范数；因此以任意整数幂乘除这三个轴仍保持它的非零障碍。[Tate 障碍、定向非范数及下降，第 5、7 节](FERMAT_EISENSTEIN_UNIT_AT_THREE_AND_THE_HEIGHT_OF_THE_NORMALIZED_RAY_CHARACTER.md)

## 4. 三条坐标组合在函数域中均不能给出权二差分原像

这一节对每个 \(p\ge5\) 成立，不假设整数点。令 \(\mathcal C/E\) 为费马曲线，\(K=E(\mathcal C)\)，在 \(Y=1\) 取 \(t_1=X/Y,\ t_2=Y/Z,\ t_3=Z/X\)。置 \(V_0=H(t_1),\ \mathcal M=K(\sqrt[p]{V_0})\)。由于 \(V_0/H(t_e)\) 是 \(K\) 中的 \(p\) 次幂（有理函数 \(Y,Z,X\) 的比的 \(2p\) 次幂），三个 \(H(t_e)\) 定义同一循环扩张。

给三个函数 \(f_e:\mathbf F_p\to\mathbf F_p\)，满足 \(f_e(0)=0\)，并定义
\[
      W_f=\prod_{e=1}^3\prod_{j=1}^{p-1} Q_j(t_e)^{f_e(j)}
                   \quad\bmod K^{\times p}.
\]
若对某个 \(c\in E^\times\)，\(cW_f\) 是 \(\mathcal M/K\) 的元素范数，则存在 \(d\in\mathbf F_p\) 使
\[
                           f_1(t)=f_2(t)=f_3(t)=dt.                     \tag{6}
\]
特别地，在三组任意偶函数上只有零组合能成为范数，即使允许乘常数。三个单独的权二函数 \(U_{e,2}\) 在 \(K^\times/(E^\times N_{\mathcal M/K}\mathcal M^\times)\) 中因此线性独立。

为证，取 \(i,j\in\mathbf F_p\) 及曲线的 \(E\) 点
\[
       P_{i,j}=(\rho\zeta^i:1:\rho^2\zeta^{-j}).
\]
三个相位为 \((i,j,-i-j)\)。每条 \(t_e\) 都是此处的一组局部参数加一个常数，因为费马方程相应的偏导在该点非零。故 \(V_0\) 在此有简单零，\(\mathcal M/K\) 全分歧、剩余域仍为 \(E\)。若 \(b\in K^\times\)，写 \(m=v_P(b)\)，则 \(b\) 是局部范数的必要条件是
\[
                    \operatorname{res}_{P}\big(V_0^{m}/b\big)
                            \in E^{\times p}.                            \tag{7}
\]
这是因为 \(N\sqrt[p]{V_0}=V_0\)，除掉相应均匀元后，单位范数的剩余是同一个剩余元素的 \(p\) 次幂。该计算也是驯符号在此情形的直接公式。[Milnor，离散赋值的剩余映射，第 2 节](https://people.reed.edu/~ormsbyk/kgroup/resources/Algebraic_KTheory_and_quadratic_forms.pdf)

对 \(b=Q_a(t_e)\)，(7) 的左端模 \(p\) 次幂是 \(C_{a-h_e}\)，由第 1 节相同的导数计算得到。将 \(V_0\) 换成 \(H(t_e)\) 时剩余只变一个 \(p\) 次幂。固定 \(E\) 的任一三上素，归一其赋值，使 \(v_3(3)=2\)。那么 \(v_3(C_0)=2\)，\(v_3(C_s)=0\) 对 \(s\ne0\)。因此若 \(cW_f\) 为范数，则对每个 \(i,j\) 有
\[
            2\big(f_1(i)+f_2(j)+f_3(-i-j)\big)=v_3(c)\pmod p .
\]
取 \(i=j=0\) 使右侧为零。分别取一个坐标为零，得到 \(f_1(t)=f_2(t)=-f_3(-t)\)，再代回即知此函数具有加法性，给 (6)。反过来，这一组**三上剩余赋值**的共同核确实是该一维空间；其非零元素是否能实现全局范数尚须其它检验。若只用每条边的二阶权，可以仅用相位 \((0,1,-1),(1,0,-1),(1,-1,0)\) 检出三个系数，标量矩阵的行是 \((0,1,1),(1,0,1),(1,1,0)\)，行列式为二。

最后，若 \(\sigma\) 生成 \(\operatorname{Gal}(\mathcal M/K)\) 且某个 \(k\in\mathcal M^\times/\mathcal M^{\times p}\) 解 \((\sigma-1)k=-[W_f]\)，则取代表有 \(\sigma k/k=y^p/W_f\)。作范数得 \(N y=\zeta^j W_f\) 对某个整数 \(j\) 成立，仍受 (6) 限制。这排除了以三条实际权二根式的任何固定非零线性组合为右端、在整条曲线上用有理函数构造 \(k_2\) 的方案。算术专门化可使这三维降为一维，也容许全局范数原像；第 2 节记录了这一降维在实际轴素处强迫的分裂。规范 \(k_2\) 的有限支撑仍未由此给出。
