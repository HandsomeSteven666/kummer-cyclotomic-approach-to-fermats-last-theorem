# 末端奇矩的艾森斯坦互反律与坐标小因子

设 \(p\ge5\) 为素数，\(F=\mathbf Q(\rho)\)，其中 \(\rho^2+\rho+1=0\)，记 \(K=F(\zeta_p)\)，\(\delta=\rho-\bar\rho\)，\(\epsilon=(\frac{-3}{p})\)，\(m=p-\epsilon\)。横线在 \(F\) 中交换两个三次根。下文的第一项恒等式适用于每颗 \(q\equiv1\bmod 3p\) 的素数。后两项把它用于假想费马解中同一整数 \(D\) 的全部素因子，并确定第二情形的秩六三循环 A、D 谱上的小因子整除条件。

## 1. 三次根方向上的精确互反系数【本稿推导】

取 \(q=1+ep\) 及其在 \(F\) 的一次素理想 \(\mathfrak l=(\pi)\)，由此固定 \(\rho\) 的约化。任选模 \(q\) 的本原 \(p\) 次根 \(\xi\)，令
\[
 \psi(x)=\log_\xi(x^e),\qquad
 M_{p-2}=\sum_{s=1}^{p-1}s^{-1}\psi(1+\rho\xi^s).
\]
对在 \(p\) 处为单位的艾森斯坦数 \(u\)，定义
\[
 \ell_p(u)=\frac{(u/\bar u)^m-1}{p\delta}\pmod p.
\]
模 \(p\) 的范数一群阶为 \(m\)，式中商为整数局部元。除以 \(\delta\) 后的剩余被共轭固定，故属于 \(\mathbf F_p\)。\(6\mid m\)，选择 \(\pi\) 的单位因子对读数无影响。则有
\[
           2M_{p-2}+e=-3\epsilon\,\ell_p(\pi)\pmod p.                 \tag{1}
\]

置 \(\zeta=\zeta_p,\ C=\prod_{s=1}^{p-1}(1+\rho\zeta^s)^{[s^{-1}]_p}\)，\(J=\zeta C^2\)。方括号为最小非负代表。各因子为 \(1\) 减一个本原 \(6p\) 次单位根，因而是单位。写 \(\sigma_t(\zeta)=\zeta^t,\ \sigma_t(\rho)=\rho\)，\(\tau(\zeta)=\zeta,\ \tau(\rho)=\rho^2\)。用加法记幂类，由重排下标和 \(1+\rho^2\zeta^s=\rho^2\zeta^s(1+\rho\zeta^{-s})\)，得到
\[
 \sigma_t[C]=t[C],\qquad \tau[C]=-[C]-[\zeta].
\]
因此 \(J\) 的根式字符为 \(\varepsilon\omega\)，其中 \(\varepsilon\) 是 \(F/\mathbf Q\) 的二次字符。Kummer 扩张 \(K(\sqrt[p]J)/K\) 的 Galois 字符为 \(\varepsilon\)。

在每个 \(p\) 上素取 \(\lambda=\zeta-1\)，忽略阶素于 \(p\) 的常数单位根。因 \(\sum_{s=1}^{p-1}s[s^{-1}]_p\equiv-1\bmod p\)，逐因子展开给
\[
 C\equiv1-\frac{\rho}{1+\rho}\lambda=1+\rho^2\lambda,\qquad
 J\equiv1-\delta\lambda\pmod{\lambda^2}.
\]
剩余域单位的 Teichmüller 代表剔除后，单位的 \(p\) 次幂无一次项，\(\delta^2=-3\) 为单位，故 \(J\) 在每个 \(p\) 上素的幂类均非零。单位非零性的这个证明对分裂与惰性 \(p\) 均有效。

由于 \(\operatorname{Gal}(K/F)\) 循环、阶 \(p-1\)，且在上述次数 \(p\) 扩张群上作用平凡，其合成域在 \(F\) 上的群为 \(C_p\times C_{p-1}\)，可下降到 \(F\) 的唯一次数 \(p\) 子域。该子域在 \(p\) 外不分歧。\(F\) 的类数为一，单位群阶六。故最大仅在 \(p\) 上容许分歧的阿贝尔 pro-\(p\) 群由 \(p\) 处主单位给出。局部对数将其负部识别为 \(p\delta\mathbf Z_p\)，秩一且无挠。所得子域恰是 \(F\) 的反圆分 \(\mathbf Z_p\) 塔的第一层。此前由低奇矩 \(M_1\) 得到的扩张具有 \(\varepsilon\omega^2\) 字符，与此处的塔首层线性无交。[早先的 \(\varepsilon\omega^2\) 塔](FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md)

为确定式 (1) 的系数，记 \(h(u)=p^{-1}\log_p(u)\bmod p\)，定义在 \(\mathcal O_F\otimes\mathbf Z_p\) 的单位上。对在 \(p\) 处初项为 \(1+A\lambda\) 的单位根式，和 \(F\) 中的 \(u\) 配对，局部 Hilbert 符号在 \(K\) 的所有 \(p\) 上素之和是同一常数乘 \(\operatorname{Tr}_{(\mathcal O_F/p)/\mathbf F_p}(A h(u))\)。这是 \(U_1/U_2\) 与 \(U_{p-1}/U_p\) 的一阶配对。\(F\) 在 \(p\) 不分歧，\(p/\lambda^{p-1}\equiv-1\)，其单位除去剩余域的提升后在 \(U_{p-1}\)。Steinberg 关系把两单位的配对化为均匀元与 \(U_p\) 的配对，后者是剩余域 Artin–Schreier 方程的迹。分裂时两个局部域以同一个 \(\zeta\) 识别，比例常数相同。[局部首项配对的逐式推导](FERMAT_THREE_CENTERS_AND_THIRD_HARMONIC_SUMS.md#7-改用任意奇数阶单位根时哪些互反式重复)

令 \(u=\pi\)。在 \(p\) 外，非平凡的局部项只可能在 \((\pi)\) 上方的 \(p-1\) 个素出现。对于 \(\zeta,J\) 两个根式，\(\operatorname{Gal}(K/F)\) 都在相应的扩张群上平凡，故同一根式的这 \(p-1\) 个读数完全相同。乘积互反律遂给每个指定素上的读数等于公共常数乘前述迹。以 \(A=1\) 的根式 \(\zeta\) 标定该常数。其读数是 \(e\)，而 \(\operatorname{Tr}h(\pi)=p^{-1}\log_p(q)=e\bmod p\)。对固定 \(p\)，可取一颗 \(q\equiv1\bmod3p,\ q\not\equiv1\bmod p^2\) 的素确定常数为一，由 Dirichlet 定理这类素存在。于是 \(J\) 给 \(\operatorname{Tr}(-\delta h(\pi))\)。又 \(m(h(\pi)-\overline{h(\pi)})=\delta\ell_p(\pi)\)，故这个迹为 \(3\ell_p(\pi)/m=-3\epsilon\ell_p(\pi)\bmod p\)。\(J\) 的有限域定义给 \(2M_{p-2}+e\)，证得 (1)。

## 2. 实际标记的乘积与非零的有限层

设 \(p>12298\)，\(a^p+b^p+c^p=0\)，三坐标非零、原始。写
\[
 V=a^{2p}+a^pb^p+b^{2p},\quad Q_{ij}=i^2+ij+j^2,\quad L_i=|i^2-jk|,
 \qquad B=\operatorname{lcm}(Q_{ab},Q_{bc},Q_{ca},L_a,L_b,L_c).
\]
在第一情形，由已证明的小阶排除 \(p\nmid V\)；在第二情形，设 \(p\mid c\)，则 \(b\equiv-a\bmod p\) 直接给 \(V\equiv a^{2p}\ne0\bmod p\)。于是 \(D=V/B>1\)。每颗 \(q\mid D\) 均有 \(q\equiv1\bmod3p\)，且 \(q\nmid B\)。这是因为每颗 \(q\mid B\) 已取足 \(v_q(V)\) 的重数，在三处 \(v_3(V)\le1\)。[坐标因子的分解](FERMAT_THREE_TRANSLATED_MOMENTS_AND_SPLITTING_OF_THE_LARGE_COORDINATE_FACTOR.md) · [第一情形的小阶排除](FIRST_CASE_CYCLIC_CUBIC_UNITS.md) · [两种情形的标记方向](FERMAT_SIX_REFLECTED_CENTRES_AND_THE_FULL_EISENSTEIN_UNIT_RANGE.md)

在 \(F\) 中取
\[
 \alpha=b^p-\rho^p a^p,\quad y=\gcd_{\mathbf Z[\rho]}(\alpha,B),
 \quad d=\alpha/y .
\]
取任一最大公因数生成元。\(N\alpha=V,\ Ny=B,\ Nd=D\)。事实上除三外 \(\alpha,\bar\alpha\) 互素，每颗 \(q\mid V\) 只在 \(F\) 的一向出现；三处 \((3)\) 为分歧素的平方，若 \(3\mid V\)，则 \(\alpha\) 在该素的重数为一，亦由最大公因数完整取走。因此 \((d,\bar d)=1\)。为每颗 \(q\mid D\) 选整除 \(d\) 的一次素，这正是使 \((b/a)^p=\rho^p\) 的取向。

令 \(n_q=v_q(D)\)。在 (1) 中按 \(n_q\) 求和，利用 \(D=\prod_{q\mid D}(1+pe_q)^{n_q}\)，得
\[
 2\sum_{q\mid D} n_q M_{p-2}(q)+\frac{D-1}{p}
                  =-3\epsilon\,\ell_p(d)\pmod p.                      \tag{2}
\]
这给真实方向及其全部重数，不依赖分解 \(D\) 后逐素计算离散对数。

写 \(d^m=A_d+B_d\rho\)。\(B_d\ne0\)，否则 \(d/\bar d\) 是单位根，与 \((d,\bar d)=1,\ Nd>1\) 矛盾。令 \(v=v_p(B_d)\)。由于 \(N(d)\) 是 \(p\) 单位，
\[
 1\le v=v_p((d/\bar d)^m-1)
       \le \log_p(2D^{m/2}/\sqrt3).
\]
由第一节的射线类群坐标，\((d)\) 在反圆分塔的 Artin 值有 \(p\) 赋值恰为 \(v-1\)，故其在第 \(v\) 层首次非零。若 \(v_{q,-}\) 是 \((\pi_q)\) 在整个塔中 Artin 值的赋值，则至少有一颗真实素 \(q\mid D\) 满足 \(v_p(n_q)+v_{q,-}\le v-1\)。这里 \(v\) 由本底域二次整数直接算出。

## 3. 在小坐标因子上验算首层与更高层

循环置换坐标，令 \(Q=Q_{ab}\) 为三个 \(Q_{ij}\) 中最小者。取 \(\beta=b-\rho a,\ z=(\sigma_p\beta)\bar y\)，其中 \(\sigma_p\rho=\rho^p\)。记
\[
                z^m=A_z+B_z\rho,\qquad Q=N\beta,\qquad Nz=QB .
\]
假设 \(a^p\equiv a,\ b^p\equiv b\bmod p^k\)，其中 \(k\ge2\)。第一情形坐标已有 \(k\ge3\) 的推导。第二情形中，若起初标为 \(p\mid c\)，已有 \(h=v_p(c)\ge3,\ a,b\in\mathbf Q_p^{\times p^3}\)，故三个坐标都可取 \(k=\min(h,4)\ge3\)，此后仍可循环重排选 \(Q\)。[第一情形的坐标精度，式 (8)](FERMAT_FIRST_CASE_THREE_POINT_AGGREGATE_RECIPROCITY.md) · [第二情形的局部幂](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

由 \(\alpha\equiv\sigma_p\beta,\ V\equiv Q\bmod p^k\) 得
\[
 D\equiv Q/B,\qquad d/\bar d\equiv z/\bar z\pmod {p^k}.              \tag{3}
\]
两式中分母均为单位。尤其 (2) 的两个外部项分别可换为 \((Q/B-1)/p\) 和 \(\ell_p(z)\)。\(B\le216H^{12}\)，\(Q\le3H^2\)，其中 \(H=\max(|a|,|b|,|c|)\)。确定 \(y\) 只需在 \(B\mathbf Z[\rho]\) 上计算 \(\alpha\bmod B\) 并取欧几里得最大公因数。

对任意 \(t\ge1\)，若所有 \(q\mid D\) 在 \(F\) 的反圆分前 \(t\) 层完全分裂，则
\[
                      p^{\min(k,t+1)}\mid B_z.                       \tag{4}
\]
若所有 \(q\mid D\) 满足 \(q\equiv1\bmod p^{t+1}\)，则
\[
                      p^{\min(k,t+1)}\mid B-Q.                       \tag{5}
\]
两被除数均严格非零。事实上三个 \(Q\) 的差有形如 \((a-c)(a+b+c)\) 的分解。坐标相等会使两个相等的本原绝对值为一，并与原方程冲突。三数和为零亦与奇数次幂的严格凸性冲突。因此 \(B>Q\)。每颗 \(q\mid Q\) 的 \(Q\) 中重数等于其在 \(V\) 中的重数，故存在 \(q\mid B,\ q\nmid Q\)。若 \(3\mid V\)，三个坐标模三均相等，三个 \(Q\) 都被三整除，因此新增的 \(q\ne3\)。它在 \(y\) 中只占一个方向，且不进入 \(\sigma_p\beta\)。故 \(z/\bar z\) 不是单位根，得 \(B_z\ne0\)。同时 \(|B_z|\le2(QB)^{m/2}/\sqrt3\)。

**第二情形的秩六三循环 A、D 型。** 六中心定理对这两型给出每颗 \(q\mid D\) 上 \(L(s)=\psi(1+\rho\xi^s)=0\) 对一切 \(s\) 成立。第二情形已有逐素的 \(q\equiv1\bmod p^2\)。于是式 (1) 给 \(\ell_p(\pi_q)=0\)，即每颗标记在反圆分首层完全分裂，两式 (4)、(5) 取 \(t=1\)，得 \(p^2\mid B_z,\ p^2\mid(B-Q)\)。其中反圆分整除 \(p^2\mid B_z\) 来自此处新增的奇矩端点；有理圆分整除对一般第二情形已有几何依据。[A、D 两型与整行消失](FERMAT_SIX_REFLECTED_CENTRES_AND_THE_FULL_EISENSTEIN_UNIT_RANGE.md) · [第二情形非零相位素的圆分分裂](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

**第一情形的条件命题。** 若在一颗第一情形的 \(q\mid D\) 亦已得到全行 \(L=0\)，则两座塔的首层也均在此分裂。事实上全局 \(\omega\) 权伪单位仅有 \(\mu_p\) 分量，这是普通 \(p\) 类群的 \(\omega\) 权为零和单位奇部的结果。用 \(\zeta-1\) 一次项计算，\(\prod_{h=1}^{p-1}(a+b\zeta^h)^{[h^{-1}]_p}\) 的幂类等于 \([\zeta]^{-b/(a+b)}\)。因 \(p\nmid ab(a+b),\ b/a=\rho\xi^r\)，左边在该标记素上的读数为零，常数 \(\psi(a)\) 的系数和为零。故 \(\psi(\xi)=e=0\)，式 (1) 再给 \(\ell_p(\pi_q)=0\)。一般第一情形仅有最初 12288 个矩的结论时，(2)、(3) 成立，尚须另证端点消失。[原边权一的单位根及其系数](FERMAT_WEIGHT_ONE_ENDPOINT_AND_COMMON_SPLITTING_TOWER.md)

**六个被约去的方向。** 有理圆分条件 (5) 还可降至二次高度。令 \(G=\gcd(a+b+c,Q)\)。它等于零相位的完整素幂乘积，且等于任意两个不同 \(Q_{ij}\) 的最大公因数。[零相位整数的证明，式 (8)](FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md#5-三条特殊方向给出可直接计算的整数和小重数素)

任一零相位的素都以 \(v_q(V)\) 在六个 \(Q_{ij},L_i\) 中全部出现。其余相位 \((r_1,r_2,r_3)\) 之和为零，落在三条 \(r_i=0\) 或三条 \(r_i=r_j\) 中的一条时，恰出现于相应一个边界因子，因这六条直线模 \(p>3\) 两两不同。三处若出现，\(v_3(V)=1\)，且三个坐标模三相同，故三处也恰被计六次。因此
\[
 B=\frac{Q_{ab}Q_{bc}Q_{ca}L_aL_bL_c}{G^5}.
\]
每个 \(i^2-jk\) 为正，因 \(jk>0\) 时 \(i\) 的绝对值严格大于其余两坐标。若三坐标均满足 \(i^p\equiv i\bmod p^k\)，由费马式 \(a+b+c\equiv0\bmod p^k\)，六个二次式因而全部同余 \(Q\)。将它们代入式 (3) 得
\[
                       D\equiv (G/Q)^5\pmod {p^k}.                    \tag{6}
\]
每个 \(Q_{ij}/G\) 和 \(L_i/G\) 的全部素均为非零相位，在 \(E=\mathbf Q(\rho,\zeta_p)\) 完全分裂，故这六个商都同余一模 \(p\)。因 \(p>5\)，在 \(1+p\mathbf Z_p\) 上取五次幂保持到一的距离。由此，在 \(q\equiv1\bmod p^{t+1}\) 对全部 \(q\mid D\) 成立时，六个商全部满足
\[
          Q_{ij}/G\equiv L_i/G\equiv1\pmod {p^{\min(k,t+1)}}.
\]
这些是对各自方向的素幂乘积的约束。尤其在 A、D 分支，可取最大一项 \(Q_{ij}\)，则 \(0<Q_{ij}-G\le3H^2\) 且 \(p^2\mid Q_{ij}-G\)。三个 \(Q_{ij}\) 互异保证其中确有严格大于 \(G\) 者。

## 4. 零相位的逐素分裂及第二情形的精确精度

式 (1) 也能读出在 \(K/F\) 惰性次数不为一的素。设 \(q\equiv1\bmod3,\ q\ne p\)，取 \(f=\operatorname{ord}_p(q)\)，在 \(\mathbf F_{q^f}\) 取 \(\xi\)，改用 \(e_f=(q^f-1)/p\) 计算 \(M_{p-2}\)。则
\[
                    2M_{p-2}+e_f=-3\epsilon f\,\ell_p(\pi).           \tag{7}
\]
事实上 \((\pi)\mathcal O_K\) 有 \((p-1)/f\) 个素因子，各自的读数相同；第一节的主理想总读数只由 \(h(\pi)\) 决定。因此式 (1) 的单素读数增加因子 \(f\)。亦可用相对 Frobenius 是底域 Frobenius 的 \(f\) 次幂直接读出它。

**零相位素。** 两种情形中，\(G\) 的每颗有向一次素均在 \(F\) 的反圆分首层分裂。对 \(q>3\) 取前文的取向。此时三个有向坐标比都等于 \(\rho\)，三个矩展开中心都是零。第一情形由第三节的权一公式，对三边得同一个 \(M_{p-2}=-t_i e_f\)，其中 \(t_i=B_i/(A_i+B_i)\)，\((A_i,B_i)=(a,b),(b,c),(c,a)\)。三个 \(t_i\) 不全相同，否则三个比 \(B_i/A_i\) 模 \(p\) 相等，且其共同值是三次单位根。共同值为一与 \(a+b+c=0\bmod p\)、\(p>3\) 冲突；共同值本原则使 \(p\mid V\)。故 \(e_f=M_{p-2}=0\bmod p\)，式 (7) 给结论。第二情形已有全部 \(q\mid V\) 满足 \(q^{p-1}\equiv1\bmod p^2\)，亦即 \(e_f=0\bmod p\)。取一条侧边（含 \(p\) 的坐标与一单位坐标），已知其权一读数是零或 \(\psi(\xi)\) 的倍数，故 \(M_{p-2}=0\)，再用 (7)。若 \(q=3\)，唯一素的生成元与其共轭为同伴，反圆分读数全层为零。[第二情形全部素的有理圆分同余](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md#5-第二情形从整行相消到逐素分裂) · [第二情形三边的权一系数](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

同一论证在第二情形涵盖任一仅有一个零中心的素，即三条 \(Q_{ij}/G\) 的全部素。取中心为零的边，其权一读数为零，若为中央边，则利用其权一幂类 \([\zeta]/2\)；两条侧边的幂类分别为零与 \([\zeta]\)。于是 (1) 给 \(\ell_p(\pi_q)=0\)。这些逐素断言均无类群秩限制。

**第一情形三个实际二次因子的局部幂。** 对每条 \((A_i,B_i)\) 令 \(\beta_i=B_i-\rho A_i,\ Q_i=N\beta_i\)。若 \(q>3\) 整除 \(Q_i\)，选择 \(\pi\mid\beta_i\)。在这条边的中心为零，故 \(M_{p-2}=-B_i e_f/(A_i+B_i)\)；(7) 给每颗素的斜率
\[
   -3\epsilon\ell_p(\pi)=
        \frac{A_i-B_i}{A_i+B_i}\,h(q),\qquad
    h(q)=\frac{q^{p-1}-1}{p(p-1)}\pmod p.                            \tag{8a}
\]
这里用了 \(e_f/f=h(q)\bmod p\)，且 \(h=p^{-1}\log_p\bmod p\)。按 \(Q_i\) 中的重数相加。令 \(u=[3\mid V]\)，三处的负部读数为零，故
\[
  -3\epsilon\ell_p(\beta_i)=\frac{A_i-B_i}{A_i+B_i}\,h(Q_i/3^u).
\]
第一情形有 \(S=a+b+c\equiv0\bmod p^2\)。依循环次序 \(\beta_{i+1}=\rho^2\beta_i+S\)，故三个 \(\ell_p(\beta_i)\) 相等，而三个 \(Q_i/3^u\) 也同余模 \(p^2\)。三个斜率因 \(p\nmid V\) 不全相等，遂强迫 \(\ell_p(\beta_i)=h(Q_i/3^u)=0\)。再用经典第一情形必要条件 \(h(3)=0\)，得到 \(h(Q_i)=0\)。二维代数 \(\mathcal O_F/p\) 的迹和反共轭部共同确定一个元素，因此 \(h(\beta_i)=0\)。这给出三个艾森斯坦整数的局部 \(p\) 次幂同余
\[
          \beta_i^{\,p^2-1}\equiv1\pmod {p^2\mathcal O_F},\qquad
          (B_i-\rho A_i)^p\equiv B_i^p-\rho^p A_i^p
                              \pmod {p^2\mathcal O_F}.                 \tag{8b}
\]
第二式利用坐标本身同余其 Teichmüller 提升模 \(p^2\)。在 \(O_F/p\) 定义有限对数 \(\mathcal L_1(T)=\sum_{j=1}^{p-1}T^j/j\)，以二项式定理将 (8b) 除以 \(p B_i^p\)，得 \(\mathcal L_1(\rho A_i/B_i)=\mathcal L_1(\rho^2A_i/B_i)=0\)。这项推论仅用第一情形的逐边权一部分、坐标精度及 \(h(3)=0\)。[原坐标的局部幂](FERMAT_FIRST_CASE_THREE_POINT_AGGREGATE_RECIPROCITY.md) · [底数三的第一情形必要条件](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)

**整份 \(V\) 的反圆分深度。** 在第二情形重新令 \(p\mid c,\ h=v_p(c)\ge3\)，且取 \(\alpha'=a^p-\rho^p c^p\)。它与上述 \(\alpha\) 为同伴，因三条 \(p\) 次幂的和为零。于是可取 \(y=\gcd(\alpha',B),\ d=\alpha'/y\) 计算相同标记。由
\[
              \alpha'-\bar\alpha'=-(\rho^p-\bar\rho^p)c^p
\]
及 \(p\nmid m\alpha'\bar\alpha'\) 得
\[
 v_p\big((\alpha'/\bar\alpha')^m-1\big)=ph,\qquad
 (d/\bar d)^m\equiv(\bar y/y)^m\bmod p^{ph}.                         \tag{8}
\]
故整份有向 \(V\) 的反圆分 Artin 值在第 \(ph\) 层首次非零。若 (4) 的反圆分分裂假设成立，写 \(y^m=A_y+B_y\rho\)，则 \(p^{\min(ph,t+1)}\mid B_y\)。取任一最小 \(Q\) 时 \(B>Q\)，且 \(y\) 含有一颗只取一向的非三素，故 \(B_y\ne0\)。当 \((y)\) 的反圆分 Artin 值在第 \(ph\) 层以前非零时，\((d)\) 的首次非零层与之相同，两者在该层的值互为相反数。

**一个只需零相位整数的证书。** 在此取向令 \(\gamma=\gcd_F(a-\rho c,b-\rho^2 c)\)。它逐素取走全部零相位重数，\(N\gamma=G\)。上一逐素定理给出
\[
             p^2\mid B_\gamma,\qquad \gamma^m=A_\gamma+B_\gamma\rho. \tag{9}
\]
这也适用于第一情形，同样按其三个循环比选取向。若 \(G>3\)，因 \(v_3(V)\le1\)，\(\gamma\) 的理想含一颗不在 \(\bar\gamma\) 中的非三素，故 \(B_\gamma\ne0\)。第二情形 \(p\ge257\) 的已有高度定理给 \(H^{2/p-4/p^2}<G<H^{2/p+4/p^2}\) 且 \(H>p^{100p^{10}}\)，故 \(G>3\)，并有
\[
               0<|B_\gamma|\le\frac2{\sqrt3}G^{m/2}
                 <\frac2{\sqrt3}H^{\,m(1/p+2/p^2)} .
\]
此处直接使用了高度手稿所引 Mihăilescu–Rassias 的第二情形界，以及手稿对零相位的双边估计。[逐方向高度及其依赖，第 3 节](FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md) · [Mihăilescu–Rassias，定理 1](https://arxiv.org/pdf/2108.08580#page=2)

在秩六 A、D 型，非零奇类群支撑正好是 \(d,-d\)，由 Herbrand–Ribet 定理恰有两个不规则 Bernoulli 指标。故“不规则指标至多三个”的既有第二情形定理还覆盖三中心重合的中点与全部其他非零相位，使 \(L=0\)。与本节的零相位结论合并，**\(V\) 的每一颗有向素，即使不在 \(D\) 中，也在反圆分首层分裂**。(8) 表明这些相同素的带重数乘积在第 \(ph\) 层确有非零值。首层的零读数与该层的非零读数相容。[秩六的四种谱](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [中点在三个指标以内的证明，第 7 节](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

例取 \(p=73,q=877,\rho\mapsto594,\zeta\mapsto588,\pi=-28+3\rho\)。取向由 \(-28+3\cdot594\equiv0\bmod877\) 给出。直接计算 \(M_{71}=10,\ e=12,\ \ell_{73}(\pi)=38\)，式 (1) 两端均为 \(32\bmod73\)。该素的一阶矩为零，反圆分首层读数为非零。再取 \(p=59\)。模 \(59^2\) 的 \(298,1,-299\) 均是 Teichmüller 元且和为零，但 \((1-298\rho)^{59}\equiv3308+2835\rho\)，而 \(1-298\rho^{59}=299+298\rho\)。这表明 (8b) 的三次扭曲在局部三角形之外另有约束。脚本逐一核对式 (1) 的 858 个一次素取向与式 (7) 的另 84 个剩余次数二至六的取向。[局部数值复核](verify_anticyclotomic_endpoint.py)
