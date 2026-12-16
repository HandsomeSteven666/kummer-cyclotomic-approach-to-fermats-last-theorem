# 原坐标的逐层圆分因子、外部素与射线类

对下面由 \(\xi_j=-b/a,\ \alpha=c/a\) 选出的同一批上素，现已在任意根式层计算其加权 Frobenius，并在第 \(2H-1\) 层给出两侧乘积的首个非零值。单位比较还保留每颗素在 \(C_j\) 中的完整重数。[指定上素的互反和与范数障碍](FERMAT_RECIPROCITY_ON_THE_MARKED_PRIMES_OF_EACH_LAYER.md)

设 \(p\ge11\) 为素数，\(a^p+b^p+c^p=0\) 为本原非零整数解，\(p\mid c\)。记 \(h=v_p(c)\)，取带符号的根 \(m_a^p=a+c,\ m_b^p=b+c,\ n^p=p(a+b)\)。写 \(W_a=-b/m_a,\ W_b=-a/m_b,\ R=-c/n\)。原整数分解给出它们均为正整数，且各自与相应的线性根互素。令 \(k\) 为 \(\mathbf Q(\mu_{p^2})\) 中次数 \(p\) 的子域，\(\mathfrak p\) 为其唯一的 \(p\) 上素。[原整数分解](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 1. 直接取原整数的高次幂

后续的权一类群论证把本节的非 \(p\) 倍重数结论延至两种情形。在第二情形任意深度 \(h\)，从 \(j=h-1\) 起统一成立；第一情形的两条含偶坐标边从 \(j=v_p(2^{p-1}-1)\) 起成立。本稿的射线等式 (2) 还保留最低深度下的字符值和指定上素。[两种情形的逐层重数界及证明](FERMAT_MULTIPLICITIES_ALONG_THE_CYCLOTOMIC_TOWER.md)

对 \(j\ge2\)，用齐次圆分多项式定义
\[
       C_j=\Phi_{p^j}(a,-b)/p .
\]
当 \(h=3\) 时，每个 \(C_j\) 至少有一颗素因子的重数不被 \(p\) 整除。所有 \(C_j\) 两两互素，且与 \(pabc(a-b)\) 互素。特别地，对每个 \(m\ge2\)，
\[
        a^{p^m}+b^{p^m}=-p^{m-1}c^p\prod_{j=2}^{m}C_j .             \tag{1}
\]
左侧在 \(pabc\) 之外至少有 \(m-1\) 颗重数不被 \(p\) 整除的素。因而它不可能等于 \(t z^p\)，其中 \(t\in\mathbf Q^\times\) 只在 \(pabc\) 的素支撑上有非零赋值，\(z\in\mathbf Q^\times\)。这也证明 \(C_2,C_3,\ldots\) 在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 中线性无关。

先处理无须 \(h=3\) 的部分。\(p\mid a+b,\ p\nmid ab\)，故由提升指数公式 \(v_p(\Phi_{p^j}(a,-b))=1\)。该齐次值为正，因为是偶次全虚圆分域的范数。对任何 \(\ell\mid C_j\)，两输入均为 \(\ell\) 单位，并且 \(-b/a\bmod\ell\) 的乘法阶恰为 \(p^j\)。这来自 \(\ell\ne p\) 时全部 \(p^j\) 次单位根互异。若 \(\ell\mid c\)，原方程给 \((-b/a)^p=1\bmod\ell\)。若 \(\ell\mid a-b\)，该比值为 \(-1\)。两者都与上述阶矛盾。不等的层数也由阶数分开。因式分解给 (1)。关于非 \(p\) 倍重数的结论用下一节的式 (2)。

## 2. 在每个整数因子上读出同一个非零值

沿用两侧有效导子 \(S_D=\{q\mid W_D:p\nmid v_q(W_D)\}\)、有理字符 \(\chi_D\) 及 \(k\) 上的射线字符 \(\Theta_D\)，\(D=a,b\)。写 \(\mathcal M=\prod_{q\in S_a\cup S_b}q\mathcal O_k\)。采用剩余单位的整数提升映到其主理想的约定。这里用到的既有输入为
\[
 \Theta_D((v))=\sum_{q\in S_D}v_q(W_D)\sum_{i=0}^{p-1}i[\sigma^i v]_q,
 \qquad \Theta_D(\mathfrak p)=-T_D,\qquad
 T_D=(c/p^3)/D\bmod p .
\]
第一式对支撑避开 \(\mathcal M\) 的主理想成立。\(h=3\) 时 \(T_a=-T_b\ne0\)。前式能消去全局单位，而 \(\mathfrak p\) 的读数来自原边的互反律。这是定理使用原费马解的全局输入。[侧字符与圆分单位的符号](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md#6-两条原边在上一层实圆分单位上各强迫秩-p-2) · [射线字符的构造](FERMAT_UNRAMIFIED_ORBIT_OVER_TAME_LIFTS.md) · [野素的互反值](FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md)

任意 \(h\ge3\) 时也可直接检验单位上的消失。令 \(b_0=N_{F_2/k}(1-\xi_2)\)，则 \((b_0)=\mathfrak p,\ N_{k/\mathbf Q}b_0=p\)。\(\sigma b_0/b_0\) 的共轭生成单位群中指数素于 \(p\) 的子群。对其中任一生成元作循环差分，上式的加权和在每个 \(q\) 只剩 \(-[p]_q=0\)，因为 \(p\) 在此可开根。普通类群的 \(p\) 部分为零，故此字符延到射线类群。将 \(b_0\) 代入便是野素稿式 (2)、(3) 的单位值，允许 \(h>3\) 时为零。

取 \(F_j=\mathbf Q(\xi_j)\)，\(\xi_j\) 为本原 \(p^j\) 次单位根并满足 \(\xi_j^p=\xi_{j-1}\)。对 \(\ell\mid C_j\)，令 \(\mathfrak l_j(\ell)\) 为 \(\xi_j=-b/a\bmod\ell\) 确定的 \(F_j\) 素限制到 \(k\) 所得的素，置 \(w_\ell=v_\ell(C_j)\)。则
\[
 \boxed{\quad \sum_{\ell\mid C_j}w_\ell
     \bigl(\Theta_a(\mathfrak l_j(\ell)),\Theta_b(\mathfrak l_j(\ell))\bigr)
        =(T_a,-T_a)\quad\text{于 }\mathbf F_p^2 .\quad}               \tag{2}
\]
事实上 \(t_j=N_{F_j/k}(a\xi_j+b)\) 有绝对范数 \(pC_j\)。\(\ell\) 在 \(F_j\) 完全分裂，整条线性因子的赋值集中在上述唯一分支。因此
\[
 (t_j)=\mathfrak p\,\mathfrak D_j,\qquad
 \mathfrak D_j=\prod_{\ell\mid C_j}\mathfrak l_j(\ell)^{w_\ell}.
\]
在 \(q\in S_a\cup S_b\) 上方，\(a,b\) 恰有一个为零模 \(q\)。故 \(t_j\) 在各处的剩余全部相同，等于另一个坐标的 \((p-1)p^{j-2}\) 次幂。若留下的是 \(a\xi_j\)，使用 \(N_{F_j/k}\xi_j=1\)，因为复共轭将乘积项两两配对。这个计算对没有在 \(F_j\) 完全分裂的导子素仍成立。由 \(\sum_i i\equiv0\bmod p\)，\(\Theta_a((t_j))=\Theta_b((t_j))=0\)。这证明 (2) 以及第 1 节所需的重数结论。

同一理想保存更高精度。在 \(j\ge3\) 时，
\[
         [\mathfrak D_j]=-[\mathfrak p]\quad\text{于}\quad
         \mathrm{Cl}_{\mathcal M}(k)/p^{j-2}\mathrm{Cl}_{\mathcal M}(k).
                                                                        \tag{3}
\]
由于各导子素在 \(k\) 完全分裂，上述剩余在每处都是 \(p^{j-2}\) 次幂。射线正合列把这项关系送到 (3)。若导子非空且 \(j\ge 2+\max_{q\mid\mathcal M}v_p(q-1)\)，这些剩余在每处的 \(p\) 主分量均为一，故等式在整座射线类群的 \(p\) 主分量中成立。导子为空时该分量为零。若 \(h=3\)，且有一颗有效侧素 \(q\) 满足 \(p^{(q-1)/p^2}\not\equiv1\bmod q\)，则每个 \(j\ge4\) 都有一颗 \(\ell\mid C_j\) 重数素于 \(p\)，其标记素的 Frobenius 在指数 \(p^2\) 的射线类域中恰有阶 \(p^2\)。这是因为已有公式给 \([\mathfrak p]\) 在该商中恰有此阶，而指数至多 \(p^2\) 的群中，全部阶至多 \(p\) 的项之和仍被 \(p\) 消去。[野素在指数 \(p^2\) 商的精确阶，式 (5)](FERMAT_UNRAMIFIED_ORBIT_OVER_TAME_LIFTS.md)

范数也可逐素判别。对 \(\eta=x\chi_a+y\chi_b\) 置 \(B=kK_\eta\)，\(N_B=N_{B/\mathbf Q}(B^\times)\)。有
\[
 \begin{aligned}
  pC_j\in N_B &\ \Longleftrightarrow\
           w_\ell\eta(\ell)=0\quad(\ell\mid C_j),\\
  C_j\in N_B &\ \Longleftrightarrow\
           w_\ell\eta(\ell)=0\quad(\ell\mid C_j)
                  \quad\text{且}\quad(x-y)T_a=0 .                     \tag{4}
 \end{aligned}
\]
在每个侧导子，\(pC_j\) 的剩余是坐标的 \((p-1)p^{j-1}\) 次幂。\(t_j\) 在上方各处的共同剩余本身也是 \(p\) 次幂。以 \(q\mid W_a\) 为例，\(b=0,\ c=m_b^p,\ a=-z_qc\bmod q\)，其中 \(z_q=-a/c\) 阶为 \(p\)，而 \(p^2\mid q-1\)。故留下的坐标 \(a\) 可开 \(p\) 次根。另一侧交换 \(a,b\) 即得。其他可能的非零位置只有 \(\ell\mid C_j\) 的指定素，其不分歧 Artin 值由 \(w_\ell\eta(\ell)\) 决定。\(K_\eta\) 在 \(p\) 分裂。故逐素检验通过时 \(t_j\) 在每处都是 \(B/k\) 的当地范数，循环范数定理给全局原像。反向从 \(\ell\) 上剩余次数得到。用 \(p\) 在 \(B\) 处处为当地范数及其已知整体障碍，得第二式。特别地 \(h=3,\ x\ne y\) 时 \(C_j\notin N_B\)，无论逐素条件是否通过。[有理 \(p\) 的判据 (1)、(3)](FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md)

## 3. 原方程在每颗新素上给出的另一组根

现在仍用同一对 \(a,b\)。域及下列单位只依赖 \(p,j\)。取
\[
 L_j=F_j(\alpha),\qquad \alpha^p=\xi_j^p-1,\qquad
 \zeta=\xi_j^{p^{j-1}} .
\]
在 \(F_{j-1}\) 中，\(\xi_{j-1}-1\) 的均匀元赋值是一，而 \(\xi_{j-1}\) 为单位。因此两者的 Kummer 线不同，后者定义 \(F_j/F_{j-1}\)，前者在 \(F_j\) 中仍不能开 \(p\) 次根。故 \([L_j:F_j]=p\)。对每颗 \(\ell\mid C_j\)，原坐标指定 \(L_j\) 的一次素
\[
       \xi_j=-b/a,\qquad \alpha=c/a \pmod{\ell}.
\]
第二个剩余成立是因 \((c/a)^p=(-b/a)^p-1\)。这个指定还保留重数。设 \(w=w_\ell\)，在相应完备化中 \(v_\ell(\xi_j+b/a)=w\)，从而 \(v_\ell((c/a)^p-\alpha^p)=w\)。两者的根是单位，选择相同剩余根后导数是单位，所以 \(v_\ell(\alpha-c/a)=w\)。在其他 \(\alpha\) 分支，这一差为单位。于是两生成元理想 \((a\xi_j+b,\ a\alpha-c)\) 去掉 \(p\) 上的因子后，精确给出 \(\mathfrak D_j\) 在 \(L_j\) 的一个理想范数原像，保持每颗指定素的原重数。它的绝对范数为 \(C_j\)。

取 \(e_i\) 为 \(((p-1)i^p)^{-1}\bmod p^2\) 的最小非负代表。对 \(v=1,-\xi_j\)，置
\[
       u_v=\prod_{i=1}^{p-1}
          \left(\frac{v+\zeta^i\alpha}{v+\zeta^{-i}\alpha}\right)^{e_i}
                   \in\mathcal O_{L_j}^{\times}.                     \tag{5}
\]
事实上 \(\prod_{i=0}^{p-1}(v+\zeta^i\alpha)=v^p+\alpha^p\)，依次为 \(\xi_j^p,-1\)。所有乘数都是代数整数且为单位。将 (5) 的两个单位分别记为 \(u_a,u_b\)，下标只说明它们与原坐标的对应。令 \(\mathfrak L\) 为上述一次素。在其剩余域中，
\[
 \boxed{\qquad
 u_D^{(\ell-1)/p^2}\bmod\mathfrak L=\bar\zeta^{\,\chi_D(\ell)}
                \quad (D=a,b).\qquad}                                \tag{6}
\]
为证此式，取 \(\rho_D=(D+\zeta c)/(D+\zeta^{-1}c)\)。原权一开根引理给 \(T^p=\prod_i(\sigma_i\rho_D)^{e_i}\)，\(\sigma_i\zeta=\zeta^i\)，且 \(K(\sqrt[p]T)/K,\ K=\mathbf Q(\zeta)\)，是有理字符 \(\chi_D\) 的限制。在 \(\mathfrak L\) 以 \(a\) 约去原坐标，右边乘积正好成为 \(u_D\) 的剩余。因 \(p^2\mid\ell-1\)，可直接把 \(T^{(\ell-1)/p}\) 写成 (6) 左端，而前者是算术 Frobenius 的 Kummer 读数。未在数域中把 \(\alpha,\xi_j\) 同时当作有理数的共轭不变量，代入仅在选定剩余域进行。[权一幂等元及字符的规范化，式 (2)、(3)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

于是所有这些标记素都在 \(L_j(\sqrt[p]{u_a},\sqrt[p]{u_b})/L_j\) 完全分裂。在 \(\sqrt[p^2]{u_D}\) 上的 Frobenius 由 (6) 给出。对 \(h=3,\ x\ne y\)，令 \(u_\eta=u_a^{\tilde x}u_b^{\tilde y}\)，取 \(x,y\) 的整数代表。在实际标记上，(6) 给出的读数与代表选择无关。若 (4) 的逐素条件失败，至少有两颗不同的有效素在 \(L_j(\sqrt[p^2]{u_\eta})/L_j\) 有非平凡 Frobenius。因为 \(\eta(pC_j)=0=\eta(p)\)，带重数的 \(\eta(\ell)\) 总和为零。若条件全部通过，(2) 迫使某颗有效素在该固定单位扩张分裂，却在 \(B\) 上的中心 Heisenberg 提升具有非零 Frobenius。确实，有效素都满足 \(\eta(\ell)=0\) 且在 \(k\) 完全分裂，因此 \(\Theta_\eta=x\Theta_a+y\Theta_b\) 的非零值就在该中心。所有这些素均在 \(pabc\) 外。[中心提升及其交换子群](FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md)

### 3.1 两个二阶单位对所有指数均独立

置 \(F=F_{j-1}\)，\(\delta=\alpha/\xi_j\)，则 \(\delta^p=1-\xi_{j-1}^{-1}\)。域 \(L_j/F\) 的群是 \(C_p^2\)。取 \(\nu\) 固定 \(\xi_j\)、送 \(\alpha\) 到 \(\zeta\alpha\)，取 \(\tau\) 固定 \(\alpha\)、送 \(\xi_j\) 到 \(\zeta\xi_j\)。写 \(X=\nu-1\)，\(b_a=[1+\alpha]\)，\(b_b=[1-\delta]\)，方括号指 \(L_j^\times/L_j^{\times p}\)。则
\[
          \mathbf F_p[\nu]b_a\simeq\mathbf F_p[X]/X^{p-1},
          \qquad
          \mathbf F_p[\nu]b_b\simeq\mathbf F_p[X]/X^{p-1}.           \tag{6a}
\]
先在 \(F(\alpha)\) 中工作。\(X^{p-1}=1+\nu+\cdots+\nu^{p-1}\) 作用在 \([1+\alpha]\) 上给 \([\xi_{j-1}]\)，它非零，因为 \(\xi_j\notin F(\alpha)\)。故此处循环块长恰为 \(p\)。从 \(F(\alpha)\) 进入 \(L_j=F(\alpha)(\sqrt[p]{\xi_{j-1}})\)，Kummer 对应说明底域幂类的核正是这条范数线。故块长减一。对 \(F(\delta)\) 也成立，因为 \(\delta^p\) 在 \(F\) 中的赋值为一，其根域不同于单位 \(\xi_{j-1}\) 的根域，而 \(N_{F(\delta)/F}(1-\delta)=\xi_{j-1}^{-1}\)。这证明 (6a)。

在每个块内，(5) 的幂类由算子 \(\sum_i e_i(\nu^i-\nu^{-i})\) 给出。另一侧分子、分母中的 \(-\xi_j\) 直接约去。算子的常数项为零，\(X\) 的系数为 \(2\sum_i i e_i=2\bmod p\)。故两类各自在其块中首项次数为一。又 \(\tau\) 固定整个 \(a\) 块，在 \(b\) 块上等于 \(\nu^{-1}\)。若两单位有模 \(p\) 线性关系，施以 \(\tau-1\)，则 \(b\) 块的项首项次数为二，因 \(2<p-1\) 而非零，故其系数必为零。余下的 \(a\) 项也只能为零。这样得到对一切 \(p\ge11,\ j\ge2\) 的域次数
\[
     \mathrm{Gal}\bigl(L_j(\sqrt[p^2]{u_a},\sqrt[p^2]{u_b})/L_j\bigr)
                        \simeq C_{p^2}^2.                              \tag{6b}
\]
确实，取模 \(p\) 先使任何模 \(p^2\) 关系的两个系数都被 \(p\) 整除。开一次根的 \(\mu_p\) 歧义已经是 \(L_j\) 中的 \(p\) 次幂。再次用模 \(p\) 独立性便得 (6b)。

在 \(p=37,\ j=2,\ \ell=65713\) 可实际核对两个互不成比例的剩余符号行。表中最后一列是按各自 \(\bar\zeta=\bar\xi_2^{37}\) 读出的 \(37\) 次剩余对数。

| \(\bar\xi_2\) | \(\bar\alpha\) | \((u_a,u_b)\bmod\ell\) | 两个对数 |
| ---: | ---: | --- | --- |
| 35988 | 3457 | \((65459,59555)\) | \((32,36)\) |
| 51759 | 198 | \((49343,51968)\) | \((17,21)\) |

行列式为 \(60\equiv23\bmod37\)，独立地检出 (6b) 的两个方向。表中两颗标记用于检验固定域的次数，均不指定为来自整数反例的标记。

### 3.2 两种费马情形共有的分裂域及其精确次数

令 \(I=\{2\le k\le p-3:\ k\text{ 偶},\ p\mid\mathrm{num}(B_k)\}\)，写 \(i_p=|I|\)。对原坐标因子 \(\Phi_{p^j}(a,-b)\) 的每颗 \(\ell\ne p\)，上一节的标记素 \(\mathfrak L\) 在一座显式的初等阿贝尔 \(p\) 扩张 \(P_j/L_j\) 中完全分裂，且
\[
               [P_j:L_j]=p^{\,2p-5-4i_p}.                            \tag{6c}
\]
第二情形的域只依赖 \(p,j\)，对全部 \(h\ge3\) 适用。在第一情形再给出 \((a:b:c)\bmod p\) 的射影剩余类，就确定同样的域。此时 \(p\nmid a+b\)，\(\Phi_{p^j}(a,-b)\) 本身是 \(p\) 单位，所有标记和根仍按第 3 节构造。式 (1)、(2) 的非零结论只用于第二情形最低深度。

取标签集 \(J=\{1,\ldots,p-2\}\setminus(I\cup(p-I))\)，大小为 \(p-2-2i_p\)。对 \(k\in J\) 写
\[
      f_k(Z)=\sum_{i=1}^{p-1}[i^{-k}]_p Z^i,\qquad
      v_{D,k}=f_k(\nu)b_D\quad (D=a,b).
\]
这是加法幂类记号，对应前述各共轭单位的乘积。奇 \(k\) 直接取 \(v_{D,k}\) 作开根类。偶 \(k\) 令 \(t_i=2-\zeta^i-\zeta^{-i}\)，
\[
      V_k=\prod_{i\in\mathbf F_p^\times/\{\pm1\}}
                     (t_i/t_1)^{[i^{-k}]_p}\in\mathcal O_F^\times .
\]
取 \(v_{D,k}-c_k(D,c)[V_k]\) 作开根类，\(c_k\) 是原边正则单位公式中的标量。对第二情形的 \(D=a,b\) 该系数全为零。\(P_j\) 是这些类的 \(p\) 次根的合成。

先证分裂。在 \(\mathfrak L\) 上，\(a\) 块的 \(\nu^i(1+\alpha)\) 等于 \((a+\zeta^ic)/a\) 的剩余，\(b\) 块的 \(\nu^i(1-\delta)\) 等于 \((b+\zeta^ic)/b\) 的剩余。由于非平凡权系数总和为零模 \(p\)，分母对幂类无贡献。偶权时把 \(i,-i\) 配对，合起正是原边的实范数。原边等式给 \(v_{D,k}=c_k(D,c)[V_k]\) 于这个剩余域的幂类空间。奇 \(k\ge3\) 时，原线性因子的理想在 \(p\) 外为 \(p\) 次幂，非平凡权投影也消掉了唯一 \(p\) 素的赋值。因 \(p-k\) 正则，Herbrand 必要方向消去奇类群该分量，奇单位在 \(k\ne1\) 的分量为零，所以该投影全局为 \(p\) 次幂。\(k=1\) 时第二情形由 (6) 得到，因 \([u_D]=2(p-1)^{-1}v_{D,1}\)。第一情形先用原边一次相位修正后的权一开根引理。修正的因子在 \(\mu_p\)，而 \(\mu_{p^2}\subset L_j\)，故在此标记的剩余域它也是 \(p\) 次幂。每一个所选类在 \(\mathfrak L\) 都是剩余 \(p\) 次幂，证得分裂。[正则偶权的全局等式 (1)、(2)](FERMAT_REGULAR_UNIT_COEFFICIENTS_ON_INTEGER_EDGES.md) · [奇权的类群支撑](FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md) · [第一情形的权一相位修正](FERMAT_DIAGONAL_PRIMES_AND_KUMMER_CHARACTERS.md#6-第一情形的三个余因子及两种情形的统一计数)

再证次数。模 \(p\) 时，\(f_k(1+X)\) 的首项次数恰为 \(k\)。确实 \(\sum_i i^{-k}\binom it=0\) 对 \(t<k\) 成立，而 \(t=k\) 给 \((p-1)/k!\ne0\)。由 (6a)，这些不同次数在每侧都存活。对两侧全部校正类的一条关系先施以 \(\tau-1\)。常数校正均在 \(F\) 中，且 \(a\) 块被固定。若 \(b\) 侧有 \(k<p-2\) 的非零系数，取最小的此 \(k\)，则首项次数 \(k+1<p-1\) 不可能消失。因此 \(b\) 侧至多有顶项。再施以 \(\nu-1\) 于原关系，顶项被消去，同理排除 \(a\) 侧的所有低项。顶标 \(p-2\in J\) 对应 \(B_2=1/6\)，它是奇标且没有常数校正，两侧顶项各自非零。因此至多还会有一条关系。

这条关系确实存在，且恰为 \(v_{a,p-2}+v_{b,p-2}=0\)。在 \(L_j\) 中取费马曲线上的点 \((1:-\xi_j:\alpha)\)。顶标的系数为 \(i^{-(p-2)}=i\bmod p\)。尖点除子的一次行关系表明，三条循环边的这项幂类相等。为固定常数，可在有理尖点 \((-1:1:0)\) 归一化，三行在那里均为 \(p\) 次幂。也可逐素使用同一结果的有限域版本。在 \(L_j\) 的每颗远离 \(p\) 的一次素，此三元组约化后三项均非零，三条循环边的顶读数相等。若两条循环边的比不是 \(L_j\) 中的 \(p\) 次幂，则其循环 Kummer 域由切博塔廖夫定理给出正密度的非分裂素理想，其中可取有理剩余次数一的素，矛盾。将循环边 \((c,a)\) 改成 \((a,c)\) 会使顶行取负，因为标签变为 \(-i\)，并且 \(\sum_{i=1}^{p-1}i^2=0\bmod p\) 消去附加的根单位。于是两侧顶项恰好互为相反数。总维数等于 \(2|J|-1\)，证得 (6c)。[三条循环边的一次行及算术常数，式 (1)](FERMAT_GEOMETRIC_RANK_OF_REGULAR_UNIT_TESTS.md) · [Banerjee–Merel，定理 29、推论 30](https://arxiv.org/pdf/2210.04439#page=18)

特别在第二情形，\(P_j\) 包含 (6b) 中两个一次根的域。因 \(P_j/L_j\) 指数至多 \(p\)，它与 (6b) 的交恰是该一次根域，进入 \(P_j\) 后仍有两个独立的二阶读数。这同时说明同一颗有效外素须满足多少已证的一次分裂条件，以及 (6) 能在哪两维继续区分它。例如 \(p=37,\ I=\{32\}\) 时，(6c) 给 \(37^{65}\) 的相对分裂域，加入两条二阶根以后，相对 \(L_j\) 的次数为 \(37^{67}\)。

这些固定域及其正规闭包只在有理素 \(p\) 可能分歧，因为被开根的第一个圆分元素只在 \(p\) 上有赋值，其余都是单位。记 \(H/k\) 为上面两侧射线字符及其有理共轭给出的扩张。若 \(W/\mathbf Q\) 是任一包含 \(k\)、只在 \(p\) 可能分歧的有限正规扩张，则 \(H\cap W=k\)。事实上交域在 \(k\) 上是阿贝尔 \(p\) 扩张，在 \(p\) 不分歧由 \(H/k\) 得到，在侧导子不分歧由 \(W/k\) 得到。\(k\) 的普通类数素于 \(p\)，故交域平凡。这个交域计算容许 (4)、(6) 后的两种 Frobenius 行为。要由 (6) 排除 \(h=3\)，还须在实际两生成元理想上推出与 (2) 冲突的中心读数。[底域类数的证明](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md#3-同一个圆分底域上的一个剩余值)

### 3.3 三个线性因子分别是整座开根域的元素范数

取 \(F=F_{j-1}\)，\(\eta=\xi_{j-1}\)，\(r=|J|=p-2-2i_p\)。下表的三个 \(B_s\) 都是 \(L_j/F\) 中的次数 \(p\) 子域。在每行令 \(\sigma\) 把该行的生成元 \(\xi_j,\alpha,\delta\) 乘以 \(\zeta\)，令 \(X=\sigma-1\)，置 \(D=a^p\eta+b^p\)。

| \(s\) | \(B_s\) | \(w_s\) | 原坐标因子 \(x_s\) | \(N_{B_s/F}(w_s)\) | \(N_{B_s/F}(x_s)\) | 用于偶权的边 |
| --- | --- | --- | --- | --- | --- | --- |
| \(0\) | \(F(\xi_j)\) | \(1-\xi_j\) | \(a\xi_j+b\) | \(1-\eta\) | \(D\) | \((a,b)\) |
| \(a\) | \(F(\alpha)\) | \(1+\alpha\) | \(a\alpha-c\) | \(\eta\) | \(D\) | \((a,c)\) |
| \(b\) | \(F(\delta)\) | \(1-\delta\) | \(b\delta+c\) | \(\eta^{-1}\) | \(-\eta^{-1}D\) | \((b,c)\) |

在 \(B_s\) 的幂类空间取 \(d_{s,k}=f_k(\sigma)[w_s]\)。偶权时再减去该行原边的 \(c_k[V_k]\)。令 \(E_s\) 为在 \(L_j\) 上开这 \(r\) 个 \(p\) 次根所得的域。则对两种费马情形和每个 \(j\ge2\)，均有
\[
 \operatorname{Gal}(E_s/B_s)\simeq (C_p)^{r+1},\qquad
 x_s\in N_{E_s/B_s}(E_s^\times),\qquad
 \Phi_{p^j}(a,-b)\in\bigcap_{s=0,a,b}N_{E_s/\mathbf Q}(E_s^\times).
                                                                  \tag{6d}
\]
这里的范数均有单个非零域元素作原像。第二情形三个域都由 \(p,j\) 确定，第一情形还使用原坐标模 \(p\) 的射影类。

先在 \(F\) 的唯一 \(p\) 进完备化计算。当地 \(\eta\) 不能开 \(p\) 次根，因为下一层圆分扩张仍为 \(p\) 次，而 \(\eta-1\) 的赋值为一。这两条 Kummer 线在当地独立，故 \(L_j/F\) 的当地次数为 \(p^2\)，每个 \(B_s\) 及 \(L_j\) 都只有一个 \(p\) 上素。令 \(n_s=N_{B_s/F}(w_s)\)。在三行各自的 \(B_s\) 中，\(\sqrt[p]{n_s}\) 生成 \(L_j/B_s\)，负号因 \(p\) 为奇数可忽略，故 \([n_s]\) 在当地也非零。由 \(X^{p-1}[w_s]=[n_s]\)，\([w_s]\) 在当地幂类中生成长度恰为 \(p\) 的循环块。对 \(r\) 个校正类和 \([n_s]\) 的一条关系施 \(X\)，全部 \(F\) 中的类消失。所得各 \(Xf_k(1+X)\) 首项次数为互异的 \(k+1\le p-1\)，在此块内全部非零且独立。原关系因而至多只余 \([n_s]\)，其系数也为零。故 \(r+1\) 个类在当地、从而在全球均独立。特别地，\(E_s/B_s\) 在唯一 \(p\) 上素的分解群就是全群。这个局部论证同时说明 (6a)–(6c) 的次数在 \(L_j\) 的 \(p\) 进完备化中也保留，上界关系由全局限制到当地即可。

再证范数。表内两个范数栏分别由 \(\alpha^p=\eta-1,\ \delta^p=1-\eta^{-1}\) 和原方程计算。若 \(\mathfrak q\nmid p\) 整除某一 \(x_s\)，则其下方有 \(D=0\)，且 \(a,b,c\) 全为单位。于是 \(\eta=(-b/a)^p\) 的剩余恰有阶 \(p^{j-1}\)，有理剩余 \(-b/a\) 的阶恰为 \(p^j\)。相应的 \(F\) 上素在 \(L_j\) 完全分裂，因为 \(\xi_j=-b/a,\alpha=c/a\) 给出两条根。由本行 \(x_s=0\)，其生成元的剩余必为 \(-b/a,c/a,-c/b\) 三者中该行所列的一项。于是 \(\sigma^i w_s\) 在此分别约化为 \((a+\zeta^i b)/a,(a+\zeta^i c)/a,(b+\zeta^i c)/b\)。第 3.2 节的正则权与权一证明应用到表中相应的有序边，故所有 \(d_{s,k}\) 都有剩余 \(p\) 次根。权一的根单位修正在此可开根，因剩余域包含 \(\mu_{p^2}\)。因此 \(x_s\) 的每颗非 \(p\) 素因子在 \(E_s/B_s\) 完全分裂。

这些域在 \(p\) 外不分歧，因为 \(w_s\) 及其共轭只在 \(p\) 可能有赋值，且 \(V_k\) 是单位。因而 \(x_s\) 在每个非 \(p\) 的位置均为当地范数，在无穷处也成立。对主伊代尔 \(x_s\) 应用阿贝尔互反的乘积公式，唯一剩下的 \(p\) 位的当地 Artin 像也为一，故该处同样是当地范数。Tate 的范数判据将全局障碍群的对偶写成 \(H^3(G,\mathbf Z)\) 到各分解群的限制映射之核。在 \(p\) 位分解群等于 \(G\)，该限制已经单射，故 \(x_s\) 在整个 \(E_s/B_s\) 有全局原像。最后 \(N_{F/\mathbf Q}(-\eta^{-1})=1\)，且 \(N_{F/\mathbf Q}(D)=\Phi_{p^j}(a,-b)\)。范数传递性给出 (6d) 的最后一式。[Frei–Loughran–Newton，定理 6.1 中的 Tate 判据](https://arxiv.org/pdf/1508.02518#page=34)

这一论证还给出 \(N_{E_s/B_s}(E_s^\times)\) 的逐素判据。对 \(y\in B_s^\times\)，充要条件是，在每颗不在 \(p\) 上且未完全分裂的素处，\(p\mid v_{\mathfrak q}(y)\)。这是因为它们均不分歧，剩余次数恰为 \(p\)，而唯一的 \(p\) 位由乘积公式补上。因此 \(B_s\) 的每个 \(p\) 单位均是全局范数。按表中次序取 \(\pi_0=1-\xi_j,\ \pi_a=\alpha,\ \pi_b=\delta\)。各自只有一颗位于 \(p\) 上的素因子，绝对范数均为 \(p\)，这是分别对 \(1-\eta,\eta-1,1-\eta^{-1}\) 再取范数所得。在第二情形，\(x_s/\pi_s\) 是整数，因 \(N_{B_s/\mathbf Q}(x_s)=pC_j\) 中 \(p\) 恰出现一次。于是有
\[
 \frac{x_s}{\pi_s}\in N_{E_s/B_s}(E_s^\times),\qquad
       p,\ C_j\in\bigcap_{s=0,a,b}N_{E_s/\mathbf Q}(E_s^\times).
                                                                  \tag{6e}
\]
特别地，在 \(h=3\) 时，(6e) 和 (4) 对同一个整数 \(C_j\) 给出相反的范数判定。三个域 \(E_s\) 的正规闭包只在 \(p\) 可能分歧，(4) 的非对角域具有侧导子。第 3.2 节的交域计算说明这两项判定可以并存。若能从原坐标把 (6e) 的一个范数原像转入 (4) 的非对角域，便立即排除此深度。

### 3.4 在含原中央导子的扩张中也能实现 \(C_j\)

本节在第二情形。令 \(\chi_0\) 是原中央边的权一字符，其有效导子为 \(S_0=\{q\mid R:p\nmid v_q(R)\}\)。设 \(j\ge2\) 且 \(j>v_p(q-1)\) 对所有 \(q\in S_0\) 成立。在 \(F_j\) 中置
\[
 u_0=\prod_{i=1}^{p-1}
 \left(-\zeta^{-i}\frac{1-\zeta^i\xi_j}{1-\zeta^{-i}\xi_j}\right)^{e_i}.
\]
各线性因子只在同一颗 \(p\) 素有相同赋值，所以 \(u_0\) 是全局单位。令 \(\lambda\) 为开 \(u_0\) 的 \(p^2\) 次根得到的 \(\mu_{p^2}\) 值字符，定义 \(Z_j\) 为 \(E_0\) 与字符 \(\lambda\,\zeta^{-\chi_0|_{F_j}}\) 的域的合成。则
\[
 \operatorname{Gal}(Z_j/F_j)\simeq C_{p^2}\times C_p^{\,r},\qquad
       \frac{a\xi_j+b}{1-\xi_j}\in N_{Z_j/F_j}(Z_j^\times),
       \qquad C_j\in N_{Z_j/\mathbf Q}(Z_j^\times).                    \tag{6f}
\]
在 \(p\) 外，\(Z_j/F_j\) 恰在 \(S_0\) 上方分歧。

先看次数。因 \(\mu_{p^2}\subset F_j\)，权一相位在模 \(p\) 幂类中消失，\([u_0]=2(p-1)^{-1}d_{0,1}\)。这是第 3.3 节在 \(p\) 进完备化中也为非零的类。扭曲后的字符的 \(p\) 次方仍为 \(\lambda^p\)，故仍有阶 \(p^2\)，且它的次数 \(p\) 子域已包含在 \(E_0\) 中。\(E_0/F_j\) 指数为 \(p\)，两域的交恰是该子域，于是群型如 (6f)。同一论证在唯一的 \(p\) 位给出相同次数。扭曲前所有域在 \(p\) 外不分歧。原字符在每个有效导子上的惯性阶为 \(p\)，而 \(F_j/\mathbf Q\) 在该处不分歧，所以扭曲后精确保留了这些惯性。

令 \(y=(a\xi_j+b)/(1-\xi_j)\)。任何 \(\mathfrak l\mid y\) 位于 \(\ell\mid C_j\) 上方，且为 \(\xi_j=-b/a\) 的指定素，已在 \(E_0\) 分裂。原中央边有 \(T_0^p=\prod_i(\sigma_i\rho_0)^{e_i}\)，其中 \(\rho_0=-\zeta^{-1}(a+\zeta b)/(a+\zeta^{-1}b)\)，再开 \(T_0\) 的 \(p\) 次根给 \(\chi_0\)。在该标记上 \(u_0\equiv T_0^p\)，故 \(\lambda(\operatorname{Frob}_{\mathfrak l})=u_0^{(\ell-1)/p^2}=\zeta^{\chi_0(\ell)}\)（等号在剩余单位根中读取）。扭曲字符在每颗这样的素上平凡。[中央边的原字符与相位，第 4 节](FERMAT_DIAGONAL_PRIMES_AND_KUMMER_CHARACTERS.md)

再看 \(q\in S_0\)。令 \(s=-b/a\bmod q\)，其阶为 \(p\)，取它在 \(\mathbf Q_q\) 的同阶提升。写 \(t=v_p(q-1)\)，\(f=p^{j-t}\)。在任一 \(\mathfrak q\mid q\)，\(F_{j,\mathfrak q}/\mathbf Q_q\) 不分歧，次数为 \(f\)。\(\xi_j\) 的当地共轭是全部 \(\xi_j\mu_f\)，因为 \(q\) 生成 \(1+p^t\mathbf Z/p^j\mathbf Z\)。故
\[
 N_{F_{j,\mathfrak q}/\mathbf Q_q}(1-s^{-1}\xi_j)
        =1-(s^{-1}\xi_j)^f=1-\xi_j^f
        =N_{F_{j,\mathfrak q}/\mathbf Q_q}(1-\xi_j).
\]
而 \(y\equiv -as(1-s^{-1}\xi_j)/(1-\xi_j)\bmod\mathfrak q\)。于是 \(N_{F_{j,\mathfrak q}/\mathbf Q_q}y\equiv(-as)^f\bmod q\)，是 \(p\) 次剩余，因为 \(p\mid f\)。通过当地互反的范数相容性，限制自 \(\chi_0\) 的字符在这个单位上为零。其余不分歧字符在单位上也为零。至此 \(y\) 在 \(p\) 外均为当地范数。在 \(p\) 用乘积公式，再用已经算出的满分解群和 Tate 判据，得到 (6f)。

当 \(S_0\ne\varnothing\)，这给出带真实温和分歧的全局范数原像。\(Z_j/F_j\) 的最大初等子域仍是 \(E_0\)，而 \(Z_j\) 的有理正规闭包只可能在 \(p\) 及 \(S_0\) 分歧。它在 \(k\) 以上与两侧射线域 \(H\) 的交仍是 \(k\)，因为 \(S_0\) 与两侧导子互素，交域在所有有限位不分歧。要与式 (4) 冲突，仍需控制原来带非对角**侧**导子的域。

### 3.5 同一原理想的所有生成元为何不能同时通过两侧

仍取第二情形，写 \(m=j-1,\ F=\mathbf Q(\eta),\ \eta=\xi_{j-1}\)。三个规范化因子 \(x_s/\pi_s\) 由各自 \(B_s\) 取范数到 \(F\)，都给出下列数或其相反数，
\[
                \rho=\frac{a^p\eta+b^p}{\eta-1},\qquad
                N_{F/\mathbf Q}\rho=C_j.                               \tag{6g}
\]
用第 3.3 节的两栏范数就可直接验算。在 \(S_0\) 的每颗上素有 \(\rho\equiv a^p\)，因为 \(q\mid c\) 时 \(b^p=-a^p\bmod q\)。下面的结论确定两侧导子带来的不同限制。

设 \(q_a\in S_a,q_b\in S_b\)，并取 \(m\ge\max(v_p(q_a-1),v_p(q_b-1))\)。令 \(\chi=x\chi_a+y\chi_b\)，\(x,y\in\mathbf F_p^\times\)。对于所有 \(\varepsilon\in F^\times\) 满足分式理想 \((\varepsilon)\) 被复共轭固定，均有
\[
           \rho\varepsilon\notin N_{FK_\chi/F}\big((FK_\chi)^\times\big).
                                                                         \tag{6h}
\]
特别地，原理想 \((\rho)\) 的**全部生成元**在同一座循环扩张中均不能作元素范数。在 \(h=3\) 时两侧有效导子必均非空。结论也适用于更深情形中任何拥有两侧有效素的反例。

证明从每颗 \(q=q_a,q_b\) 上的一对共轭素开始。记 \(t=v_p(q-1)\)，\(f=p^{m-t}\)。当 \(\mathfrak q\mid q\) 遍历 \(F\) 的素时，\(z=\eta^f\bmod\mathfrak q\) 恰遍历 \(\mathbf F_q\) 中全部本原 \(p^t\) 次根。事实上这些素按原根指标模 \(p^t\) 编号，\(q\) 的幂给出每个指标在模 \(p^m\) 的全部提升。复共轭把 \(z\) 换成 \(z^{-1}\)。由第 3.4 节的当地乘积，在本支 \(N(\eta)=z,\ N(\eta-1)=z-1\) 于剩余域。若 \(q=q_a\) 则 \(b=0\bmod q\)，若 \(q=q_b\) 则 \(a=0\bmod q\)。因此从当地范数 \(N_{F_{\mathfrak q}/\mathbf Q_q}\rho\) 取模 \(q\)，略去有理 \(p\) 次幂后的二种剩余依次为
\[
         h_a(z)=z/(z-1),\qquad h_b(z)=1/(z-1).
\]
其在一对共轭素上的比值分别是 \(-z,-z^{-1}\)。\(z\) 在 \(\mathbf F_q^\times/\mathbf F_q^{\times p}\) 中阶恰为 \(p\)，因为 \(p^t\parallel q-1\)。

由 \((\varepsilon)=(\bar\varepsilon)\)，\(\varepsilon/\bar\varepsilon\) 为全局单位，所有复嵌入下的绝对值均为一。Kronecker 定理给 \(\varepsilon/\bar\varepsilon=\pm\eta^d\)，同一个整数 \(d\) 适用于全部素。对 \(\rho\varepsilon\) 在上面两支的当地范数取比，\(\varepsilon\) 额外贡献 \(\pm z^d\)。即便 \(\varepsilon\) 非整，两支的赋值也相同，取比后仍是单位。若这两支都为 \(FK_\chi/F\) 的当地范数，它们的有理当地范数都在 \(\chi\) 的当地核中，因此其比也在核中。在 \(q_a\) 或 \(q_b\) 上，\(\chi\) 在单位上的限制是非零的 \(p\) 阶剩余字符，恰消去 \(p\) 次剩余。所以 \(q_a\) 要求 \(d+1=0\bmod p\)，而 \(q_b\) 要求 \(d-1=0\bmod p\)，两者不相容。这证明 (6h)。在违反同余的一侧，全部 \(\varphi(p^t)/2\) 对共轭素中，每对都至少有一支当地失败。

从而，若要在上述 \(FK_\chi\) 构造 \(C_j\) 的原像，其中间 \(F\) 范数与 \(\rho\) 的理想之商必须在某对共轭素上有不同赋值。仅重新选择生成元、乘来自实子域的元素或作任意共轭稳定的理想调整，都无法完成这个转移。对于单侧字符，相应的一个同余仍是必要条件。式 (6h) 排除的范围是这些中间原像；从有理数取范数时，还可能有改变共轭素重数分配的原像。

在第二情形的最低深度，**从固定的第三层 \(j=3\) 起**，(6h) 对每一层都成立。已证两侧各有一颗实际有效素满足 \(p^2\parallel q-1\)，故可固定这两颗素取 \(t=2\)。在违反相位条件的一侧，每一层至少有 \(p(p-1)/2\) 对共轭素分别检出一次当地失败。这个起始层与未知坐标的大小无关。[两边各自的非零第三位及其有效素，式 (9)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

还有一个两种费马情形都适用的推论，允许使用单颗素自身的字符。分别取 \(q_a\mid W_a,\ q_b\mid W_b\)，不限制它们在 \(W_a,W_b\) 中的重数。这些正整数余因子都大于一。事实上两坐标绝对值不可能同时为一；若同号且较大绝对值为 \(M\ge2\)，线性和除 \(p\) 次幂和所得商至少为 \(M^{p-1}/2>1\)，异号时差商至少为 \(M^{p-1}\)。这里两条侧边均无例外分歧因子。各 \(q_s\equiv1\bmod p^2\) 由原边的对侧整数根得出。对这两颗不同素各取一个导子恰为 \(q_s\) 的有理 \(p\) 阶字符 \(\vartheta_s\)，令 \(\chi=x\vartheta_a+y\vartheta_b,\ xy\ne0\)。对 \(m\ge\max(v_p(q_a-1),v_p(q_b-1))\)，未除以 \(\eta-1\) 的原理想 \((D)=(a^p\eta+b^p)\) 及其任何共轭稳定主分式理想倍数，都没有 \(FK_\chi/F\) 的范数生成元。证明直接对 \(D\) 作上述计算。在第一侧 \(D/\bar D\equiv\eta^2\)，在第二侧 \(D/\bar D\equiv1\)。因而对同一个 \(d\) 分别要求 \(d+2=0\) 及 \(d=0\bmod p\)，仍有矛盾。此推论使用的是所选实际素的两个字符。若所选素还属于原侧字符的有效导子，同样的两个局部判据就用于原侧字符组合。[两种情形的原根理想、阶 \(p^2\) 条件及权一字符](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 4. 把原中央因子的全部 \(p\) 倍重数放进第二层

下面的整数构造还适用于第一情形的每一条边。在本节允许 \(p\nmid abc\) 或 \(p\mid c\)，相应取 \(R=-c/n,\ n^p=\kappa(a+b),\ \kappa=p^{[p\mid c]}\)，仍有 \(m_a^p=a+c,\ m_b^p=b+c\)。故 \(\Phi_p(a,-b)=\kappa R^p\)。每颗 \(r\mid R\) 都满足 \(r\equiv1\bmod p^2\)。取 \(1\le u<p-1\) 使 \(uR^p\equiv1\bmod p-1\)，并令
\[
       \beta=uR^p,\qquad A=b^{p-2}m_a^\beta,\qquad
       B=a^{p-2}m_b^\beta .
\]
\(R\) 与 \(p-1\) 互素，故 \(u\) 存在，\(\beta\) 为奇数且 \(p\nmid\beta\)。\(m_a\mid b,\ m_b\mid a\)，所以 \(A,B\) 互素，素因子只在 \(ab\) 上。存在正整数 \(V\) 使
\[
       \Phi_{p^2}(A,B)=pR^p V,\qquad \gcd(V,pabc)=1 .               \tag{7}
\]
第二情形时右端的 \(pR^p\) 恰是原因子 \(\Phi_p(a,-b)\)。

为核对完整重数，写 \(D=b/a,\ L=(1+c/a)/(1+c/b),\
s=p(p-2)-\beta,\ Y=(A/B)^p=D^s L^\beta\)。\(s\) 为偶数，原方程给
\[
          Y^p=(1+(c/a)^p)^s L^{p\beta}.
\]
若 \(r^w\parallel R\)，则 \(v_r(c)=w\)，而 \(r\nmid s\)，因为 \(s\equiv p(p-2)\bmod r\) 且 \(r>p^2\)。\(L\equiv1\bmod r^w\)，所以后一因子与一的差至少有 \((p+1)w\) 重，前一因子与一的差恰有 \(pw\) 重。又 \(-b/a\bmod r\) 阶为 \(p\)，\(p\nmid s\)，故 \(Y\bmod r\) 阶为 \(p\)。于是 \(\Phi_p(Y,1)\) 的 \(r\) 赋值恰为 \(pw\)。若 \(r\ne p,\ r\mid c,\ r\nmid R\)，则 \(b/a=-1,\ L=1\bmod r\)，所以 \(Y=1\bmod r\) 且 \(r\) 不出现。在 \(ab\) 上由互素性无贡献。在 \(p\) 处，第一情形有 \(m_a/m_b=b/a\bmod p\)，于是 \(A/B=1\bmod p\) 由 \(p-2+\beta\equiv0\bmod p-1\) 得出。第二情形中 \(b/a=m_a/m_b=-1\bmod p\)，结论相同。提升指数公式给该齐次值恰有一份 \(p\)。各因子均已检清，得到 (7)。

在第二情形 \(h=3\) 时，对 (7) 用 \(t=N_{F_2/k}(A-B\xi_2)\)。各侧导子仍只整除一个输入，故与 (2) 相同的两项读数成立。所有 \(r\mid R\) 带有 \(p\) 倍重数，已在两项射线字符中消失。因此 (2) 右侧的非零向量全部由 \(V\) 贡献，\(V>1\) 且 \(V\) 非整数 \(p\) 次幂。对每个 \(x\ne y\) 还有 \(V\notin N_{kK_\eta}\)。若逐素检验一处失败，此结论从当地得到。若全过，\(pR^pV\) 在每个外素处为当地范数，在侧导子处因其剩余是另一输入的 \(p(p-1)\) 次幂也通过。范数原像 \(t\) 在一个导子的全部位置有相同剩余，所以该轨道的加权 Artin 和为零，所用系数之和是 \(p(p-1)/2\)。在其余位置局部项都为零。故双循环范数判据给 \(pR^pV\) 的全局原像。\(R^p\) 是该域的元素范数，\(p\) 则由 (4) 的输入排除。这里同时用到了两个真实侧根及中央的 \(R^p\)。[加权 Artin 的范数判据 (3)、(8)](FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md) · [首层包含有理 \(p\) 次幂的证明](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md) · [修正前中央素重数为 \(w\) 的公式](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

程序复算了 108 项 (7) 的逐素重数、30 项指定上素重数、56 项中央导子的 Frobenius 乘积，以及两侧共 656 项本原根的相位限制。对 \(p=5,7,11,37\) 的第二层及 \(p=5\) 的第三层，又分别在第二情形系数和第一情形检验斜率 \((1:2:-3)\bmod p\) 下，以实际有限域的幂剩余矩阵核对 (6c)、(6d) 的次数。例如 \(p=37,j=2\) 时，双边秩为 65，三座单边范数域在各自 \(B_s\) 上的秩均为 34，后三项可分别在有理素 \(5477,223,223\) 上检出。小指数算例检验代数公式，定理在 \(p\ge11\) 的论证由正文给出。[重数、Kummer 次数与两种算术校正的复算](verify_fermat_original_prime_power_layers.py)
