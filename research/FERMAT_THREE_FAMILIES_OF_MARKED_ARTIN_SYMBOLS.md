# 三个高层圆分因子的指定理想与同层互反矩阵

式 (12) 的侧线性元素已在原边开根后的底域上取得全局范数原像。对原高层单位、原根和全部低层单位组成的扩张，现能逐个判定哪些中间域还保有这样的原像。用商根式使新素分裂时，实际原导子会测出满阶的驯障碍。[后续的最大范数子域定理](FERMAT_LINEAR_NORMS_AFTER_ADJOINING_THE_ORIGINAL_ROOT.md#5-所有混合根式中允许全局范数的最大子域)

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 为本原非零整数解。第二情形沿用项目已归约的 \(p\ge11,\ H=v_p(c)\ge3\)。第一情形取三条有序边 \((a,b),(b,c),(c,a)\)。第二情形按 \(a,b,0\) 的顺序取 \((c,a),(c,b),(a,b)\)。以 \(i\) 指测试所用的边，以 \(m\) 指被开根的边。

在每个 \(j\ge2\)，三条边各从自己的整数 \(\Phi_{p^j}(A_i,-B_i)\) 取得一个带原重数的指定理想。式 (5) 算出这三个理想在同一根式域的全部 Artin 像。第一情形的三个像生成固定的三个 \(p\) 进理想在该层的直积。第二情形的三个像恰为 \((\alpha_a,0,0),(0,\alpha_b,0),(-\alpha_a,-\alpha_b,0)\)。这些式子在整数自己的最高层 \(t=j\) 成立。中央根另有一个可以直接计算的首次非零读数，见 (10)。

## 1. 高层指定理想的九个符号

令 \(F_t=\mathbf Q(\xi_t),\ \operatorname{ord}(\xi_t)=p^t,\ \xi_{t+1}^p=\xi_t,\ K=F_1,\ \zeta=\xi_1,\ \pi_t=1-\xi_t,\ \lambda=\zeta-1\)。写 \(e=p-1,\ \Delta=\operatorname{Gal}(K/\mathbf Q)\)，\(\delta_u\) 为剩余 \(u\) 的 Teichmüller 提升，\(\omega(u)\in\mathbf Z_p^\times\) 为其特征值。固定整数群环 \(E=\sum c_u\delta_u\) 代表 \(E_\omega=e^{-1}\sum\omega(u)^{-1}\delta_u\bmod p^2\)，取 \(c_{-u}=-c_u\)。类似取 \(E_t\equiv E_\omega\bmod p^t\)。对边 \((A,B)\) 置 \(r=-A/B,\ V(r)=(1-r\zeta)/(1-r\zeta^{-1})\)。取
\[
  y_m^p=\zeta^{-\ell_m}V(r_m)^E,\qquad
  y_m\in K^\times,\quad y_m\equiv1\bmod\lambda^2,\qquad h_{m,t}=y_m^{E_t}.
\]
第一情形的 \(\ell_m=2A/(A+B)\bmod p\)，第二情形的三个 \(\ell_m=0,0,1\)。这些根由第一层根理想的权一分量及主单位规范选定，且 \(y_m\bar y_m=1\)。写 \(W_m>0\) 为该边原非线性余因子去掉分歧因子后的 \(p\) 次根。每个 \(W_m\) 都大于一。事实上若 \(M=\max(|A|,|B|)\)，则 \(\Phi_p(A,-B)\ge M^{p-1}/2\)，从同号时的正项和与异号时的 \((M^p+m^p)/(M+m)\) 分别可见，其中 \(m=\min(|A|,|B|)\)。原式排除 \(M=1\)，而 \(2^{p-2}>p\)。三个 \(W_m\) 各自整除省略的坐标，故素支撑两两不交。[第一情形的权一根与相位](FERMAT_FIRST_CASE_FINITE_LOGARITHM_AND_THREE_DESCENTS.md#2-原费马边给出当地零值和全局公差) · [第二情形的三个规范根](FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md#1-固定下层根)

记 \(\epsilon_i=[p\mid A_i+B_i]\)，对 \(j\ge2,\ t\le j\) 置
\[
 C_{i,j}=\Phi_{p^j}(A_i,-B_i)/p^{\epsilon_i},\qquad
 X_{i,j,t}=A_i^{p^{j-t}}\xi_t+B_i^{p^{j-t}}.
\]
每颗 \(l\mid C_{i,j}\) 都在 \(pabc\) 外，且 \(-B_i/A_i\bmod l\) 的阶恰为 \(p^j\)。这由圆分多项式的可分性和原式在省略坐标的素处给出的 \(p\) 次等式得到。在 \(F_j\) 选 \(\xi_j=-B_i/A_i\bmod l\) 的唯一素，记其在 \(F_t\) 的限制为 \(P_{i,j,t}(l)\)。令 \(w_l=v_l(C_{i,j})\)。由绝对范数和 \(N_{F_j/F_t}(A_i\xi_j+B_i)=X_{i,j,t}\)，
\[
  (X_{i,j,t})=(\pi_t)^{\epsilon_i}\mathfrak D_{i,j,t},\qquad
  \mathfrak D_{i,j,t}=\prod_{l\mid C_{i,j}}P_{i,j,t}(l)^{w_l}.
\]
对单位 \(h\) 记 \(\psi_{P,t}(h)=\operatorname{ind}_{\bar\xi_t}(\bar h^{(NP-1)/p^t})\)。置 \(S_{mi}(j,t)=\sum_{l\mid C_{i,j}}w_l\,\psi_{P_{i,j,t}(l),t}(h_{m,t})\)。令 \(L_t(x,h)\) 为 \(p\) 处 \(x\) 的当地算术 Artin 在 \(h\) 的 \(p^t\) 次根上的乘子指数。则
\[
 S_{mi}(j,t)=\delta_{mi}L_t(\pi_t,h_{m,t})-L_t(X_{i,j,t},h_{m,t}).
                                                                    \tag{1}
\]

为核对驯素贡献，取 \(q\mid W_m\)。该边两端 \(A_m,B_m\bmod q\) 均为非零 \(p\) 次幂，且 \(z=-B_m/A_m\) 阶恰为 \(p\)，因而 \(q=1\bmod p^2\)。第一情形用省略坐标 \(C=0\bmod q\) 和两个有理 \(p\) 次幂 \(A_m+C,B_m+C\)。第二情形中央边亦然。侧边先由中央权一根在该素的 \(p\) 次幂为 \(\bar\zeta^{\pm1}\) 得 \(q=1\bmod p^2\)，再由另一侧的线性 \(p\) 次幂和 \(z\) 得到两端均可开根。只有这样的 \(q\) 能整除 \(h_{m,t}\) 的除子。[第二情形三组支撑的计算](FERMAT_RECIPROCITY_ON_THE_MARKED_PRIMES_OF_EACH_LAYER.md#2-消去原余因子处的贡献)

若 \(i\ne m\)，\(X_{i,j,t}\bmod q\) 是一个有理 \(p\) 次幂或其乘 \(\bar\xi_t\)。固定 \(K\) 的 \(P\mid q\)，上面剩余次数为 \(f=p^{\max(0,t-v_p(q-1))}\)，素数目为 \(g=p^{t-1}/f\)。有理 \(p\) 次幂的 \(\psi\) 是 \(pf\) 的倍数，而对该纤维求和再乘入 \(\sum_{k<g}(1+p)^k\)，后者赋值为 \(v_p(g)\)。\(v_Q(h_{m,t})\) 在该纤维为常数，故这部分为零。\(\xi_t\) 给每颗上素相同的指数，\(v_Q(h_{m,t})=-v_{\bar Q}(h_{m,t})\) 消去这一项。

若 \(i=m\)，对 \(X_{i,j,t}/\pi_t\) 用互反律。在 \(j>t\) 时该商在 \(q\) 的剩余为 \(-A_i^{p^{j-t}}\)。在 \(j=t\) 时写 \(z=\bar\zeta^{k_P}\)，有 \(X_{i,t,t}\equiv B_i\sigma_P\pi_t\bmod Q\)，其中 \(\sigma_P\xi_t=\xi_t^{1-k_P p^{t-1}}\)。扣去有理 \(p\) 次幂，在 \(P\) 的纤维求和所得为 \(-k_P p^{t-1}\psi_{P,1}(1-\zeta)\bmod p^t\)。这是剩余符号的等变性及 \(N_{F_t/K}\pi_t=1-\zeta\) 给出的。配对 \(P,\bar P\) 时 \(k_P,v_P(h_{m,t}),\psi_{P,1}(1-\zeta)\) 三者都变号。最后一项使用 \(-\zeta^{-1}\bmod P\) 可开 \(p\) 次根。故加权和仍为零。在 \(C_{i,j}\) 的素处恰留下定义中的 \(S_{mi}\)。两种情况下对全局 Hilbert 符号用乘积公式即得 (1)。[同层纤维与共轭符号的展开](FERMAT_RECIPROCITY_ON_THE_MARKED_PRIMES_OF_EACH_LAYER.md#6-中央边在相同标记上的和恰为零) · [Milne 的当地及整体互反律](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 一个对所有层同时成立的当地消失引理

令 \(M_t=\mathbf Q_p(\xi_t),\ O_t=\mathcal O_{M_t}\)。对任意 \(h\in M_1^\times\) 有
\[
                    L_t(1+p^2O_t,h)=0\qquad(t\ge1).                  \tag{2}
\]
在 \(O_t\) 上考虑加法同态 \(D(z)=L_t(\exp(pz),h)\)。指数在此处收敛，且 \(D\) 连续、\(\mathbf Z_p\) 线性。对 \(\sigma\in\operatorname{Gal}(M_t/M_1)\)，因 \(\sigma h=h\)，有 \(D(\sigma z)=\chi(\sigma)D(z)\)，\(\chi\) 是模 \(p^t\) 圆分特征。\(O_t=\mathbf Z_p[\xi_t]\)。对其中任一 \(p\) 幂单位根 \(\beta\)，若其阶为 \(p^k,\ k\ge2\)，取 \(\chi(\sigma)=1+p^{k-1}\bmod p^t\)。则 \(\beta,\sigma\beta,\ldots,\sigma^{p-1}\beta\) 之和为零，因为 \(\sigma\beta/\beta\) 是由 \(\sigma\) 固定的本原 \(p\) 次单位根。故
\[
        \big(1+\chi(\sigma)+\dots+\chi(\sigma)^{p-1}\big)D(\beta)=0.
\]
括号的 \(p\) 赋值为一。若 \(k\le1,\ t\ge2\)，则改取 \(\chi(\sigma)=1+p\)，此时 \(\sigma\beta=\beta\)，仍有 \(pD(\beta)=0\)。\(t=1\) 时目标群本来即被 \(p\) 消去。由整环的生成元可知 \(pD(O_t)=0\)，而 \(\exp(p^2O_t)=1+p^2O_t\)，证毕。还会用到 \(L_t(v^p,h)=0\) 对 \(v\in\mathbf Q_p^\times\) 成立，因为 \(L_t(v,h)\) 的乘子被 \(\operatorname{Gal}(M_t/M_1)\) 固定，属于 \(\mu_p\)。

记 \(g=1+\lambda^p,\ b_t=L_t(\pi_t,g^{E_t})\)。由范数相容性及 \(N\pi_{t+1}=\pi_t\)，\(b_t\) 相容到 \(b\in\mathbf Z_p^\times\)。确实 \(g^{E_1}\) 的权一投影保留 \(\lambda^p\) 首项（可取 \(E_1=E\)）。以 \(1+\lambda Z\) 开一次根所得剩余多项式为 \(Z^p-Z-1\)，故 \(b_1=1\)。在 \(U_2(M_1)=1+\lambda^2 O_1\) 上，对数和指数互逆。由正规基，\(E_\omega M_1\) 在 \(\mathbf Q_p\) 上为一维。该权不变的非零元素其 \(\lambda\) 阶为 \(1\bmod e\)，因为每一层 \(\lambda^k/\lambda^{k+1}\) 的字符为 \(\omega^k\)。故 \(E_\omega\log g\) 以阶 \(p\) 生成 \(E_\omega\log U_2\) 的整个格。对每个 \(x\in M_t^\times,\ y\in U_2(M_1)\)，有
\[
 L_t(x,y^{E_t})=
   \frac{E_\omega\log y}{E_\omega\log g}\,L_t(x,g^{E_t})\pmod{p^t}.
                                                                    \tag{3}
\]
两个对数投影相差 \(p^t\log U_2\) 时，对应的单位相差当地 \(p^t\) 次幂，由此得到 (3)。设
\[
  \alpha_m=b\frac{E_\omega\log y_m}{E_\omega\log g},\qquad
  \nu_m=v_p(\alpha_m),\qquad d_m=\min_{q\mid W_m}v_p(v_q(W_m)).
\]
于是 \(L_t(\pi_t,h_{m,t})=\alpha_m\bmod p^t\)。

三个 \(\alpha_m\) 在 \(\overline{\mathbf Q}\) 上线性无关（固定到 \(\mathbf C_p\) 的嵌入）。给全部 \(\log\delta_v y_m\) 的有理张成空间在一颗标记 \(P\mid q\mid W_i\) 定义线性泛函 \(\log\delta_v y_m\mapsto v_P(\delta_v y_m)\)。任何有理关系清分母后可指数化为代数数的乘积等于一，故这个泛函良定。Brumer 的定理使该空间的任一有理基在 \(\overline{\mathbf Q}\) 上仍独立，泛函遂可延至代数系数的实际对数张成空间。选标记 \(\bar\zeta=-B_i/A_i\)。对不同的块泛函为零，在本块则给
\[
 v_P(\delta_v y_i)=v_q(W_i)(c_{v^{-1}}-c_{-v^{-1}}),\qquad
 E_\omega\log y_i\longmapsto
 \frac{2v_q(W_i)}{e}\sum_u c_u\omega(u)\ne0 .
\]
最后的和模 \(p\) 等于一。这逐块证明了所需独立性，特别是每个 \(\nu_m\) 有限。第一层权一类群消失，故 \(h_{m,t}\) 在 \(K\) 可开 \(p^{\min(t,d_m)}\) 次根。具体可先由整除的理想赋值开理想根，再用权一类群消失及全局奇单位只留下单位根，最后用 \(h_{m,t}\in U_2\) 消去 \(\mu_p\)。取到最小重数的标记素，其赋值除以 \(v_q(W_m)\) 后模 \(p\) 为 \(2/e\)，且其他两块在此为单位。\(F_t/K\) 在此不分歧。因此共同根式域在 \(F_t\) 上的乘子指数群恰为 \(\prod_m p^{\min(t,d_m)}(\mathbf Z/p^t)\)，并有 \(d_m\le\nu_m\)。[权一类群与幂根的详细论证](FERMAT_RECIPROCITY_ON_THE_MARKED_PRIMES_OF_EACH_LAYER.md#5-所有深度的次数与一个整幂矛盾) · [Brumer 的代数数 \(p\) 进对数线性无关定理](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

## 3. 在每个整数自己的最高层计算

对 \(\eta\in\mu_e(\mathbf Q_p)\) 定义
\[
 U(\eta)=\lim_t b_t^{-1}L_t(1-\eta\xi_t,g^{E_t})\in\mathbf Z_p .
                                                                    \tag{4}
\]
各层范数相容，因为 \(\eta^p=\eta\)。\(U(1)=1\)，其他 \(U(\eta)\) 都在 \(p\mathbf Z_p\)，因其第一层符号是在不分歧扩张上对一个单位取 Artin。

第一情形取 \(u_i=U(\omega(-A_i/B_i))\)，第二情形取 \((u_a,u_b,u_0)=(0,0,1)\)。则对一切 \(j\ge2,\ 1\le t\le j\)，
\[
       \boxed{\quad S_{mi}(j,t)=(\delta_{mi}-u_i)\alpha_m
                          \pmod {p^t}.\quad}                          \tag{5}
\]
第一情形的原单位坐标在 \(\mathbf Q_p\) 均可开 \(p\) 次根，故令 \(d=j-t,\ r=-A_i/B_i,\ \eta=\omega(r)\) 时 \(r^{p^d}=\eta\bmod p^2\)。因 \(\eta\ne1\bmod p\)，\(1-\eta\xi_t\) 为单位。\(X_{i,j,t}=B_i^{p^d}(1-r^{p^d}\xi_t)\) 与 \(1-\eta\xi_t\) 的比为有理 \(p\) 次幂乘 \(1+p^2O_t\) 的元素，二者由 (2) 给出同一符号。第二情形的两条侧边 \(X_{i,j,t}/B_i^{p^d}=1+(c/B_i)^{p^d}\xi_t\in1+p^2O_t\)，故其符号为零。中央边则有
\[
 X_{0,j,t}=-a^{p^d}\pi_t
    \left(1-\frac{a^{p^d}+b^{p^d}}{a^{p^d}\pi_t}\right).
\]
括号对一的偏差赋值为 \(pH-1+d-1/\varphi(p^t)>2\)，且 \(-a\) 在 \(\mathbf Q_p\) 可开 \(p\) 次根。于是其符号与 \(\pi_t\) 相同。代入 (1)、(3) 即得 (5)。[两种情形原坐标的当地开根](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

第一情形中，(5) 的矩阵为 \(\operatorname{diag}(\alpha_m)(I-\mathbf1 u^{\mathsf T})\)。后一个因子的行列式 \(1-\sum_i u_i=1\bmod p\)。所以三个指定理想在共同根式域真正生成的群恰为
\[
                   \prod_m p^{\min(\nu_m,t)}(\mathbf Z/p^t).         \tag{6}
\]
在最高层 \(j>\nu_i\)，第 \(i\) 个整数至少有一颗素使 \(v_p(w_l)+v_p(\psi_{P,j}(h_{i,j}))\le\nu_i\)。其中 Frobenius 的阶至少为 \(p^{j-\nu_i}\)。还有一项同时性。令 \(v=\nu_1+\nu_2+\nu_3\)。每个 \(j>v\) 都可在三个原整数中各选一颗素 \(l_i\)，使
\[
  v_p\Big(\prod_i w_{l_i}\Big)+
  v_p\det\big(\psi_{P_{i,j,j}(l_i),j}(h_{m,j})\big)_{m,i}\ \le v.   \tag{7}
\]
因为左侧行列式对各列多线性，带重数的所有行列式之和恰是 (5) 的行列式，后者在模 \(p^j\) 的赋值为 \(v\)。这里对模 \(p^j\) 的零记赋值 \(+\infty\)。若两个所选有理素相同，它们的上素相差 \(\sigma\)，而所有 \(h_{m,j}\) 在幂类中同为权一，所以改变上素把整列乘同一单位 \(\chi(\sigma)/\omega(\sigma|_K)\)。两列如此成比例时行列式为零，故所选三个有理素彼此不同。

第二情形在同一个域中，三个指定理想的像准确为
\[
  (\alpha_a,0,0),\quad(0,\alpha_b,0),\quad(-\alpha_a,-\alpha_b,0)
                                                          \pmod{p^t}. \tag{8}
\]
由两侧的首次不分歧读数，\(\nu_a=\nu_b=H-2,\ v_p(\alpha_a+\alpha_b)=2H-2\)。因此对每个 \(j\ge2H-1\)，中央 \(C_{0,j}\) 有一颗实际素在 \(F_j(\sqrt[p^j]{h_{a,j}h_{b,j}})/F_j\) 的 Frobenius 阶至少为 \(p^{j-2H+2}\)。对任意固定非零整数对 \((m,n)\)，将 \(2H-2\) 换成有限的 \(v_p(m\alpha_a+n\alpha_b)\)，同样得到最高层界。对两侧指定理想取二阶子式，亦知 \(j>2H-4\) 时两侧可各取一颗不同有理素，满足 (7) 的二阶版本，右端为 \(2H-4\)。三个理想之积在整个根式域的 Artin 像恰为零。该等式给出了原方程施加的一个额外关系，同时保留中央列在两侧乘积上的非零值。[两侧首项与乘积的首次非零值](FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md#6-两侧素支撑之间的跨层等式)

## 4. 可明确求值的第一情形斜率

记 \(\langle n\rangle=n/\omega(n)\) 对 \(p\nmid n\) 成立。由 \(\prod_{\epsilon^m=1}(1-\eta\epsilon\xi_t)=1-\eta^m\xi_t^m\)，对 \(m\mid e\) 有
\[
 \sum_{\epsilon^m=1}U(\eta\epsilon)=\langle m\rangle U(\eta^m),
 \qquad U(\eta^{-1})=U(\eta).
                                                                    \tag{9}
\]
第一式用 \(\sigma_m\xi_t=\xi_t^m\) 以及第二输入在幂类中的特征 \(\omega(m)\)。第二式对 \(1-\eta\xi_t\) 取复共轭，差的因子为一颗 Teichmüller 单位乘 \(\xi_t^{\pm1}\)。前者在各层可开任意 \(p\) 幂次根。后者与 \(g^{E_t}\) 的配对为一，因为复共轭把两个输入同时取逆、又把乘子取逆。取反对称的 \(E_t\) 即可，也可只在幂类中计算。

因此 \(U(-1)=\langle2\rangle-1\)。在相应的单位根属于 \(\mathbf Q_p\) 时，阶 \(3,4,6\) 的值分别为 \((\langle3\rangle-1)/2,\ \langle2\rangle(\langle2\rangle-1)/2,\ (\langle2\rangle-1)(\langle3\rangle-1)/2\)。这些数都非零。一般地，所有阶恰为 \(m>1\) 的值之和为 \(\prod_{q^k\parallel m}\langle q\rangle^{k-1}(\langle q\rangle-1)\ne0\)，由 (9) 对 \(m\) 的约数反演即得。特别在第一情形的六次单位根斜率上，虽然有限对数给零，另一条边在本列的和却于 \(j>\nu_m+v_p(2^{p-1}-1)+v_p(3^{p-1}-1)\) 时非零。这里 \(\nu_m\) 的下标指所测的另一条边。[原方程的有限对数零值](FERMAT_FIRST_CASE_FINITE_LOGARITHM_AND_THREE_DESCENTS.md#1-在第二圆分层算出一个当地幂类)

## 5. 第二情形中央根的首次非零层

取 \(T=(c/p^H)/a\bmod p,\ D=pH-1,\ x=-a/b-1\)，则 \(v_p(x)=D\)。对 (8) 中未出现的 \(\alpha_0\)，有
\[
          \boxed{\quad v_p(\alpha_0)=pH-3,\qquad
            \alpha_0/p^{pH-3}=T/6\bmod p .\quad}                     \tag{10}
\]
置 \(\tau=E_\omega\zeta=\lambda\bmod\lambda^2\)，\(\kappa=\sum c_u\omega(u)=1\bmod p\)。在 \(r=1\) 附近将 \(\log(V(1+x)/V(1))\) 展开，其一次项为 \(-x\,B\)，其中 \(B=(1+\zeta)/(1-\zeta)\)。注意 \(V(1)=-\zeta\)，投影后恰由定义中的相位消去。对 \(1\le u<p\)，在 \(\lambda\) 处有
\[
 \delta_u B=-\frac{2}{u\lambda}-\frac1u
              -\frac{u^2-1}{6u}\lambda+O(\lambda^2).
\]
将前三项按 \(\omega(u)^{-1}/e\) 求和。因 \(\sum_{u=1}^{p-1}u^{-2}=0\bmod p\)，前两项的赋值按 \(\lambda\) 至少为 \(e-1\)，一次项系数为 \(-1/6\bmod p\)。故 \(E_\omega B/\tau=-1/6\bmod p\)，商在 \(\mathbf Q_p\) 中。对数中第 \(n\ge2\) 项的 \(p\) 赋值至少 \(n(D-1/e)-v_p(n)>D+1/e\)。投影不降低赋值。由此
\[
  \frac{p\,E_\omega\log y_0}{x\tau}
        =\frac{\kappa}{6}\bmod p,\qquad
  \frac{E_\omega\log g}{p\tau}=-1\bmod p .
\]
后一式用 \(p/\lambda^{e}=-1\bmod\lambda\) 和投影保留 \(\lambda^p\) 的首项。结合 \(b=1\bmod p\)，得 \(p^2\alpha_0/x=-1/6\bmod p\)。又 \(a^p+b^p=p b^{p-1}(a+b)\bmod p^{D+2}\)，从原式知 \(x/p^D=(c/p^H)/b=-T\bmod p\)。这证明 (10)。

式 (10) 还给一个仅用中央余因子 \(W_0\) 素的非零和。对 \(t=pH-2\)，由 \(\pi_t\) 的全局互反，
\[
 \sum_{Q\mid W_0} v_Q(h_{0,t})\,\psi_{Q,t}(\pi_t)
             =\alpha_0=p^{pH-3}T/6\bmod p^{pH-2}.                    \tag{11}
\]
其中 \(\psi_{Q,t}\) 用实际剩余域基数 \(NQ\)，无须假定 \(Q\) 剩余次数一。同一组中央原素给出的首次非零层由此完全确定。式 (8) 的中央行则在所有指定高层理想上恒为零。要由此反证，仍需把 (11) 中这一组固定原素的带权值与原方程强迫为零的量相等。两边所用的理想及所取剩余的元素已有明确定义。

## 6. 三个线性范数对这些单位各给出什么关系

在第二情形置 \(F=F_{j-1},\ \eta=\xi_{j-1},\ D=a^p\eta+b^p\)。三条线性范数的上域为 \(B_a=F(\alpha),\ B_b=F(\delta),\ B_0=F(\xi_j)\)，其中 \(\alpha^p=\eta-1,\ \delta^p=1-\eta^{-1}\)。令 \(x_a=a\alpha-c,\ x_b=b\delta+c,\ x_0=a\xi_j+b\)。按原余因子稿的式 (6)、(12) 取三条单位 \(V_a,V_b,V_0\)，在本节都使用 \(E,E_t\) 的双重投影。在 Milnor \(K_2^M(F)/p^{t+1}\) 中，以 \(\operatorname{Cor}\) 表示从各行 \(B_s\) 到 \(F\) 的转移，有
\[
 \begin{aligned}
 \operatorname{Cor}\{x_a,V_a\}&=p\{D/(a^p\eta),h_{a,t}\},\\
 \operatorname{Cor}\{x_b,V_b\}&=p\{D/b^p,h_{b,t}\},\\
 \operatorname{Cor}\{x_0,V_0\}&=p\{D/(a^p(1-\eta)),h_{0,t}\}.
 \end{aligned}                                                       \tag{12}
\]
特别在 \(j\ge t+2\)，\(F\) 包含 \(\mu_{p^{t+1}}\)。在其唯一 \(p\) 上素对 (12) 取 \(p^{t+1}\) 阶 Hilbert 符号，三个指数恰为 \(p\alpha_a,p\alpha_b,0\bmod p^{t+1}\)，按当地 Artin 的顺序取两个输入。这是从原方程的三个线性因子得到的同一组三行读数。[三个范数原像和 \(x_s\) 的定义](FERMAT_ORIGINAL_PRIME_POWER_LAYERS_AND_RAY_CLASSES.md#33-三个线性因子分别是整座开根域的元素范数) · [原单位在指定素的取值](FERMAT_RECIPROCITY_ON_THE_MARKED_PRIMES_OF_EACH_LAYER.md#4-原方程在同一颗素还强迫什么)

证明时在次数 \(p\) 的 \(B=F(z),\ z^p=d'\) 中取 \(R\in F,\ \beta\in\mu_p\)。令 \(u=z-R,\ k=1+\beta R,\ w=1+\beta z\)，假定这些元素非零。由 \(w/k=1+\beta u/k\)，Steinberg 关系给 \(\{\beta u/k,w/k\}=0\)，因为在奇指数商中符号 \(-1\) 可略去。展开并用转移的投影公式，得到
\[
 \operatorname{Cor}\{u,w\}
  =\{d'-R^p,k\}+\{k/\beta,1+d'\}-p\{k/\beta,k\}
  =\{d'-R^p,k\}+\{k/\beta,1+d'\}.
\]
在最后一步用了交错性和 \(\beta^p=1\)。将原来的两个投影合并，写 \(V(z)=\prod_{\beta}(1+\beta z)^{n_\beta}\)，其中的每个 \((u,v)\) 对 \(\beta=\zeta^{uv},\zeta^{-uv}\) 分别贡献 \(c_uc_{v,t},-c_uc_{v,t}\)。于是 \(\sum n_\beta=0,\ \prod\beta^{n_\beta}=\zeta^2,\ NV(z)=1\)。对刚才的等式加权求和即得
\[
 \operatorname{Cor}\{z-R,V(z)\}
     =\{(d'-R^p)/(1+d'),V(R)\}-\{\zeta^2,1+d'\}.                    \tag{13}
\]
将 \(z-R\) 乘任一 \(F^\times\) 因子也不改左边。所用转移只有双线性、Steinberg 关系及一个输入来自底域时的范数公式。[Milnor 的原始符号构造](https://people.reed.edu/~ormsbyk/kgroup/resources/Algebraic_KTheory_and_quadratic_forms.pdf) · [Elman–Karpenko–Merkurjev，第 100 节的转移与投影公式](https://www.math.ucla.edu/~rse/oldbook/Kniga.pdf#page=423)

第一行令 \((z,R)=(\alpha,c/a)\)，第二行令 \((z,R)=(-\delta,c/b)\)。这两行 \(1+d'=\eta,\eta^{-1}\)，与 \(\zeta^2\) 在同一个循环单位根群，故 (13) 末项为零，并有 \(V(R)=h_{s,t}^p\)。两次代入 \(a^p+b^p+c^p=0\) 取得 (12) 中的两个分式。第三行令 \((z,R)=(-\xi_j,b/a)\)，则 \(1+d'=1-\eta\)，末项由 \(\{\eta,1-\eta\}=0\) 消掉。对 \(f(X)=(1-X\zeta)/(1-X\zeta^{-1})\) 使用 \(f(X)f(X^{-1})=\zeta^2\)，投影后的 \(V(R)=\zeta h_{0,t}^{-p}\)，而本行原来的实单位是 \(V_0=\zeta/V(z)\)。因此 \(\operatorname{Cor}\{x_0,V_0\}=\{D,\zeta\}-\operatorname{Cor}\{x_0,V(z)\}\)。代入 (13)，\(\{1-\eta,\zeta\}=\{a^p,\zeta\}=0\)，得第三式。最后对 \(p\) 上的符号取范数到 \(M_t\)。有理 \(p\) 次幂和单位根 \(\eta\) 对反单位 \(h_{s,t}\) 的贡献均为零，后者亦可直接用复共轭。\(D\) 与 \(1-\eta\) 的范数分别为 \(X_{0,j,t}\) 与 \(\pi_t\)，所以 (2)、(5) 给出 (12) 后所列三个值。

因此在两条侧边各自的 \(B_s\) 中，原线性元素 \(x_s\) 在 \(p\) 处模 \(B_s(\sqrt[p^{t+1}]{V_s})\) 的当地范数群，具有恰好 \(p^{\max(0,t-H+2)}\) 阶。这里 \(j\ge t+2\)，\(B_s/F\) 只有一颗 \(p\) 上素，局部 Brauer 不变量与转移相容，所以 (12) 直接算出上域本身的 Hilbert 符号。在 \(t=H-1\) 首次出现阶 \(p\) 的障碍，故对每个 \(j\ge H+1\)，\(x_a,x_b\) 均不能是各自这座 \(p^H\) 次开根域的元素范数。原先三条指数 \(p\) 的范数陈述与此相容。若要以其中之一反证，须从原方程取得这一更高层根式的范数原像。

数域复算在 \(\mathbf Q(\mu_{3^t}),\ t=1,2,3\) 取五个不同导子的反单位，将 \(X=A\xi_t+B\) 的全部非 \(3\) 处驯符号相加，检验了 \(177\) 个当地读数及 \(348\) 个二阶子式。以导子 \(109\) 的反单位为例，在第三层 \(\pi_3,1+\xi_3\) 的指数分别为 \(5,12\bmod27\)，正合 \(U(-1)=-3\)。中央的式 (10) 另以 \(p=5,7,11,13,19,37\) 的共 \(36\) 组当地费马点直接乘回各共轭因子复核。这些当地输入只检验相应的算式。[数域中的直接复算](verify_three_marked_artin_families.py)

对 (13) 还在 \(z^p=T\) 的有限域函数域中核对了 \(150\) 次转移。在 \(T=R^p,-1,\infty\) 的三个纤维将各实际驯符号相乘，分别得 \(V(R),\zeta^2/V(R),\zeta^{-2}\)，包含了 (13) 第二项的符号。[驯符号转移的逐纤维计算](verify_three_marked_artin_families.py)

## 7. 在实际的高层素上单独测出中央方向

第二情形原来三个 \(C_{i,j}\) 的中央行恒为零。可以从同一组原整数另写出一个测试整数，使其在每一层的指定理想只有中央分量。置
\[
 M=|abc|/p^H,\qquad k=(1+(p-1)M^{p-1})^p,\qquad
                  C_{*,j}=\Phi_{p^j}(ka,-b)\quad(j\ge2).
\]
这里 \(k\) 为正有理 \(p\) 次幂，\(k=1\bmod M,\ v_p(k)\ge p\)，故 \((ka,b)=1\)。和第 1 节一样，以 \(\xi_j=-b/(ka)\) 选各素的标记，并保留 \(C_{*,j}\) 中的完整重数。各素都在 \(pabc\) 外，因为 \(p\mid ka,\ p\nmid b\)，而在 \(q\mid c,\ q\ne p\) 这个比值的阶仍整除 \(p\)。所得指定理想在原来的同一座三根式域中有精确读数
\[
       \big(S_{a*}(j,t),S_{b*}(j,t),S_{0*}(j,t)\big)
                         =(0,0,\alpha_0)\bmod p^t.                   \tag{14}
\]
确实 \(X_{*,j,t}=(ka)^{p^{j-t}}\xi_t+b^{p^{j-t}}\) 在任一 \(q\mid W_aW_bW_0\) 上的剩余与原中央测试因子逐字相同。第 1 节对前两行用 \(X_{*,j,t}\)，对中央行用 \(X_{*,j,t}/\pi_t\) 的纤维消去故仍成立。在 \(p\) 处，\(X_{*,j,t}/b^{p^{j-t}}\in1+p^2O_t\)，且 \(b\) 在 \(\mathbf Q_p\) 可开 \(p\) 次根。因此 (2) 将 \(L_t(X_{*,j,t},h_{m,t})\) 全部消掉，中央行留下 \(L_t(\pi_t,h_{0,t})=\alpha_0\)，得 (14)。

由 (10)，对每个 \(j\ge pH-2\)，\(C_{*,j}\) 的一颗实际素在中央根的 \(p^j\) 次开根域有至少 \(p^{j-pH+3}\) 阶的 Frobenius。现在把 \(C_{*,j}\) 与原来两个侧因子合并，由 (8)、(14) 它们的指定理想生成
\[
    p^{\min(t,H-2)}(\mathbf Z/p^t)^2
                    \ \times\ p^{\min(t,pH-3)}(\mathbf Z/p^t).
\]
在 \(j>(p+2)H-7\)，由 (7) 的行列式展开也能在这三个整数中各取一颗不同有理素。权重与三颗素的符号行列式赋值之和至多为 \((p+2)H-7\)。若希望保留在原坐标素处的任意预定精度，可将 \(k\) 中的 \(M^{p-1}\) 换为 \(M^{N(p-1)}\)，上述证明不变。这样，式 (11) 的非零数既能在固定的原余因子 \(W_0\) 上读出，也能在一列明确给定且逐层不重叠的外素上单独读出。这个第四个整数来自对原系数的改动。原费马方程只对 \(a,b,c\) 成立。若用 (14) 导出矛盾，仍须对这里相同的指定理想证明独立的零值或阶上界。

直接复算还以 \(p=3\) 的两组真实导子 \(109,757\) 作此回代。对 \(A=45,\ B=-1,\ q=109\)，将 \(\Phi_{27}(45,1)\) 的实际素因子带权相加给 \(5\bmod27\)，与独立计算的 \(\pi_3\) 读数相同。取与 \(45\) 模 \(109\) 同余且模 \(27\) 等于一的系数，在第二层则回到零值。三组系数、两层共核对了十五个指定理想的读数。[第四个测试整数的实际因子分解和剩余计算](verify_three_marked_artin_families.py)

两种费马情形还有一个更简单的逐坐标检验。任给三条边的子集 \(I\)，对边 \(m\) 记其省略坐标的去 \(p\) 正部为 \(M_m=|C_m|/p^{v_p(C_m)}\)。三个 \(M_m\) 两两互素。用中国剩余定理取正整数 \(N>1\)，使 \(p^2\mid N\)，且在每个 \(M_m\) 处，若 \(m\in I\) 则 \(N=1\bmod M_m\)，否则 \(N=0\bmod M_m\)。在单变量整数 \(\Phi_{p^j}(N)\) 的各素上标记 \(\xi_j=N^{-1}\)。记 \(\mathfrak P_{I,j,t}\) 为这些素带原重数的理想，则
\[
      \operatorname{Artin}(\mathfrak P_{I,j,t})
         =\big(\mathbf1_{m\in I}\alpha_m\big)_m\bmod p^t .           \tag{15}
\]
证明只需将 \(\Phi_{p^j}(N)\) 的线性因子取为 \(Z=N^{p^{j-t}}\xi_t-1\)。它在 \(p\) 处与 \(-1\) 相差 \(1+p^2O_t\) 的因子。在 \(m\notin I\) 的每颗原导子素，\(Z\equiv-1\)。在 \(m\in I\) 的原导子素，\(Z/\pi_t\equiv-1\)。分别对这两个主元用全局互反即得 (15)。各测试素都在 \(pabc\) 之外，因为 \(\Phi_{p^j}(0)=1,\ \Phi_{p^j}(1)=p\)。在 \(t>\max_m\nu_m\) 时，八个子集实际给出八种不同的 Artin 像。因而辅助系数在三个去 \(p\) 坐标处的同余确能选出所需的任意坐标，原方程对原系数指定的列仍然是 (5)。
