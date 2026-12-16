# 第二情形中点相位的素数重数与奇射线类

在 \(c\) 中点，本稿得到的逐素同余已在续稿中加强。当不规则 Bernoulli 指标至多三个，\(p,a,b,c\) 均为当地 \(p\) 次幂，两侧原根式的完整轨道均分裂。对一般 \(r\) 个指标，三个中心的 Wronskian 将剩余符号行的最高次数限制到 \(8r^2-1\)。[中点次数界和无例外三指标定理，式 (12)–(15)](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

在[零纤维二维相位表](SECOND_CASE_ZERO_FIBER_PHASE_ARRAY.md)中，相位 \((2k,k),(k,2k),(k,-k)\) 使三个坐标的相位成等差数列，分别以 \(b,a,c\) 为中点。本页先用真实根式的符号迫使这三条线的二次型素数在第二层圆分域分裂，再用整条线的主理想乘积读出两个互素中点范数的重数限制。对包含低次数分量的完整格点，计算奇射线类的显式惯性修正，并用一个非轴位和两个轴位保留原奇类的有限挠项。

## 1. 三条中点线的逐素分裂

用 \((a,b,c)=(x,y,-z)\) 记假想本原第二情形整数解，\(p\mid c\)。设 \(p\ge5\)、\(K=\mathbb Q(\zeta)\)。若 \(\mathfrak q\mid\mathfrak U_{i,j}(\Omega)\) 且 \((i,j)\ne(0,0)\)，在 \(K\) 与三次单位根的合成域选相应的素理想，则
\[
              a/c=\xi^i w,\qquad b/c=\xi^j w^2
                 \qquad\text{于剩余域},
\]
其中 \(\xi=\bar\zeta\)，而 \(w\) 是一个本原三次单位根的剩余。下方有理素数 \(\ell\ne3\)：若 \(\ell=3\)，则 \(w=1\)，非零相位会给 \(\mathbb F_3\) 一个 \(p\) 阶元素。对 \(\ell\ne3\)，至少一个坐标比的阶是 \(3p\)，故 \(\ell\equiv1\bmod 3p\)，全部剩余量都可在 \(\mathbb F_\ell\) 中计算。

以 \(\varphi\) 记加法 \(p\) 次剩余符号，置 \(r_0=\varphi(\xi),c_0=\varphi(p)\)，并令
\[
 F(u)=\varphi(1+w\xi^u),\quad E(u)=\varphi(1-\xi^u)\ (u\ne0),
 \qquad E(0)=-c_0 .
\]
取次数至多 \(p-1\) 的插值。两行的值之和都是零，故实际次数至多 \(p-2\)。对 \(F\) 用 \(\prod_u(1+w\xi^u)=1+w^p\)，对 \(E\) 用 \(\prod_{u\ne0}(1-\xi^u)=p\)。又 \(E(u)-E(-u)=ur_0\)，所以 \(E'(0)=r_0/2\)。

三个原符号行 \(P_a,P_b,P_0\) 分别取自 \((a+\zeta^u c)/(a+c)\)、\((b+\zeta^u c)/(b+c)\) 和 \((a+\zeta^u b)/(1-\zeta^u)\)，沿用[原不分歧根式的完整谱](SECOND_CASE_ZERO_FIBER_QUADRATIC_ARTIN.md#1-余数及符号约定)，在 \(u=0\) 补零。逐项代入得
\[
 \begin{aligned}
 P_a(u)&=F(i-u)-F(i)+ur_0,\\
 P_b(u)&=F(u-j)-F(-j),\\
 P_0(u)&=F(u+j-i)-F(j-i)-E(u)+E(0).
 \end{aligned}                                                     \tag{1}
\]
第一式使用 \(\varphi(1+w^2\xi^u)=F(-u)+ur_0\)。第三式用 \(\varphi(p(a+b))=0\) 确定补值。\({a+c},{b+c},{p(a+b)}\) 都是非零整数的 \(p\) 次幂，因此
\[
    F(i)=F(-j)+jr_0,\qquad c_0=F(i)-ir_0-F(j-i).
 \tag{2}
\]
三条原符号行的一次项都为零，故
\[
            F'(i)=r_0,\qquad F'(-j)=0,\qquad F'(j-i)=r_0/2 .
 \tag{3}
\]

当 \((i,j)=(2k,k),(k,2k),(k,-k)\) 时，(3) 中分别有 \(j-i=-j,\ j-i=i,\ i=-j\)。因此三种情形都迫使 \(r_0=0\)。这就给出 **\(\ell\equiv1\bmod 3p^2\)**。其中前两种还由 (2) 得 \(c_0=0\)，故 \(p\) 本身是该处的 \(p\) 次剩余。

在 \(b\) 中点，\(P_0(u)-P_b(u)=-E(u)+E(0)\)，在 \(a\) 中点则为 \(P_0(u)-P_a(-u)=-E(u)+E(0)\)。所以在这两种情形，除常数外 \(E\) 只含不规则偶权重 \(J\)。特别地，对每个正则偶指标 \(d\)，实圆分单位类 \(\gamma_d=e_d[1-\zeta]\) 的符号 \(E_d\) 为零。

还可将侧根式的完全分裂写成谱判据。记 \(S=J\cup(p-J^+)\) 为原根式的允许次数。在前两种中点情形，若 \(F\ne0\) 的最高次数为 \(m\)，则 \(m\in S\)。若 \(m-1\notin S\)，由 \(P_b,P_a\) 的第 \(m-1\) 项得到 \(F_{m-1}=mjF_m=-miF_m\)。但 \(i+j=3k\ne0\)，故矛盾。因此若 \(S\) 没有相邻正次数，就有 \(F=0\)。在 \(c\) 中点，若 \(m-1\notin S\)，由 \(P_b\) 与 \(P_0\) 得 \(F_{m-1}=-mkF_m\)、\(E_{m-1}=-3mkF_m\ne0\)。由于 \(E\) 为偶行，\(m\) 为奇数且 \(p-m\in J^+\)。用[三次单位根的乘积式](SECOND_CASE_ZERO_FIBER_QUADRATIC_ARTIN.md#2-yz-及-xz-二次型上的符号行)，\(2F_{m-1}=(2^{m-1}-1)(3^{m-1}-1)E_{m-1}\)，故此时必须有
\[
            (2^{m-1}-1)(3^{m-1}-1)=2/3\pmod p .                  \tag{4}
\]
这些分裂与谱限制直接来自中点支撑上的三条符号行。有关原整数余因子的相邻型判据，见 [Quême，第 2 节](https://arxiv.org/abs/1304.6179)。

## 2. 整条线的范数及实际重数

令
\[
 A_a=a^2-bc,\quad A_b=b^2-ac,\quad A_c=c^2-ab,\qquad
 D=\gcd(a+b+c,b^2+bc+c^2)>0.
\]
三个 \(A_D\) 都为正。如果减号后的乘积为正，就由原费马式知另一坐标的绝对值大于两个同号坐标，所以其平方仍严格大于该乘积。它们也都是 \(p\) 单位。由二维表的格点最大公因子公式，\(\mathfrak U_{0,0}(\Omega)=(D)\)。三条中点线的乘积公式在此处用 \(Q_\Omega(U)=U-1\)，其生成元分别为 \(A_b,A_a,A_c\)，差一个符号。因同一条线上其余位置是任一非零代表的全部圆分共轭，令 \(N_D=A_D/D\) 得
\[
 N_a=\mathrm N_{K/\mathbb Q}\mathfrak U_{1,2}(\Omega),\qquad
 N_b=\mathrm N_{K/\mathbb Q}\mathfrak U_{2,1}(\Omega),\qquad
 N_c=\mathrm N_{K/\mathbb Q}\mathfrak U_{1,-1}(\Omega).
 \tag{5}
\]
由于 \(\Omega^{[p]}=\Omega\)、判别式为 \(-3\)，对二次型分量单独应用[好素数的相位方向唯一性](SECOND_CASE_ZERO_FIBER_PHASE_ARRAY.md#4-好素数只能落在一个相位方向)，每颗非 \(3,p\) 素数只能在这三条线之一的非零位置，或在共同零位置。素数 \(3\) 只能在零位置，\(p\) 对 \(A_a,A_b,A_c\) 都不出现。因此 \(D,N_a,N_b,N_c\) **两两互素**，且 \(D\) 是三个 \(A_D\) 任意两个的最大公因子。

由第 1 节，每个 \(N_D\) 的所有素因子都满足 \(\ell\equiv1\bmod 3p^2\)，实际指数不丢失。令 \(r=v_p(c)\)。三对差 \(A_a-A_b,A_a-A_c,A_b-A_c\) 分别为 \(a-b,a-c,b-c\) 乘 \(a+b+c\)。三个乘子都是 \(p\) 单位，而 \(v_p(a+b+c)=r\)，故三对 \(N_D\) 的差都有精确 \(p\) 赋值 \(r\)。这给出如下重数限制。至少两个 \(N_D\) 不等于 \(1\bmod p^{r+1}\)。对任一这样的 \(N_D\)，将 \(\log_p N_D=\sum_{\ell\mid N_D}v_\ell(N_D)\log_p\ell\) 模 \(p^{r+1}\) 比较，得到至少一个真正的支撑素数满足
\[
 v_p(v_\ell(N_D))+v_p(\ell-1)\le r,\qquad v_p(\ell-1)\ge2.
 \tag{6}
\]
因而至少两个互素中点范数都不是 \(p^{r-1}\) 次整数幂，见证素数也互异。例如 \(r=2\) 时两块各有一个重数不被 \(p\) 整除的素因子，且该素数分裂于第二层而不分裂于第三层圆分域。

上述三个范数还可直接用较小的整数根 \(u,v,w_0\) 取最大公因子。令 \(u^p=a+c,\ v^p=b+c,\ w_0^p=p(a+b)\)，以 \(\Phi_d^{\rm h}\) 表示第 \(d\) 个圆分多项式的齐次化。则
\[
 \begin{aligned}
 N_a&=\gcd(A_a,\Phi_{3p}^{\rm h}(w_0^p,p u^p)),\\
 N_b&=\gcd(A_b,\Phi_{3p}^{\rm h}(w_0^p,p v^p)),\\
 N_c&=\gcd(A_c,\Phi_{3p^2}^{\rm h}(u,v)).
 \end{aligned}
 \tag{6a}
\]
证明。若 \(\ell^e\mid A_D\)，本原性迫使三个坐标都是 \(\ell\) 单位，原方程也迫使两两之和都是单位。对 \(A_a,A_b,A_c\) 分别有精确同余
\[
 \frac{a+b}{a+c}\equiv a/c,\qquad
 \frac{a+b}{b+c}\equiv b/c,\qquad
 \left(\frac{u}{v}\right)^p=\frac{a+c}{b+c}\equiv a/c
 \pmod{\ell^e}.
\]
模 \(\ell\ne3,p\)，前两式的右端具有阶 \(3p\)，或第三式的左端底数具有阶 \(3p^2\)，当且仅当 \(\ell\) 属于对应中点线的二次型非零位置。正向可直接将 \(\mathfrak U_{i,j}(\Omega)\) 的相位代入；反向用 \(a^2=bc,b^2=ac\) 或 \(c^2=ab\bmod\ell\) 恢复另一个比例。由[保重数的相位公式](SECOND_CASE_ZERO_FIBER_PHASE_ARRAY.md#1-两点比较给出精确的相位)，在这些位置，模 \(\ell^e\) 的比值仍等于相应单位根，因而所示圆分因子的赋值至少 \(e=v_\ell(A_D)\)。对第三式可先取 \(p\) 次幂再用 \(T^{3p^2}-1\) 分解，唯一有正赋值的圆分因子由模 \(\ell\) 的阶数确定。最后 \(p\nmid A_D\)，而 \(\Phi_{3m}\) 在特征 \(3\) 中约化为 \(\Phi_m^2\)（\(m=p,p^2\)），在 \(\mathbb F_3^\times\) 无根。故三个最大公因子均无额外素数。

## 3. 完整余项的奇射线类

本节保留二次型和低次数部分。沿用[整数起点的局部深度](LOCAL_POWER_FILTRATION.md) \(r\ge2\)。记
\[
 \mathfrak U_{ij}=\mathfrak U_{i,j}(\Omega)^\epsilon\mathfrak U_{i,j}(R_0),
 \qquad h=i-j,\quad \lambda=1-\zeta,\quad n=p-1 .
\]
取奇权重 \(3\le t\le p-2\)，令 \(M_t\) 为最大仅在 \(p\) 处分歧的阿贝尔 pro-\(p\) 射线群的该权重，\(A_t=e_t\mathrm{Cl}(K)\{p\}\)，\(U_t=e_t\log(1+\lambda^2O_{K_\lambda})=\mathbb Z_p\eta_t,\ \eta_t=e_t\zeta\)。采用[既有射线群正合列与符号约定](SECOND_CASE_EXACT_WEIGHTED_RAY_DEPTH.md#2-转成完整非高支撑的-artin-关系)：
\[
             0\longrightarrow U_t\xrightarrow{\iota_t}M_t
                        \longrightarrow A_t\longrightarrow0 .
\]
在这个奇权重，全局单位的对数没有分量，故惯性格确实嵌入。取主理想的射线类为其 \(p\) 进单位对数的像，参见 [Milne 的 Artin 互反论述](https://www.jmilne.org/math/CourseNotes/CFT.pdf)。将 \(I_D(k)\) 的射线类写为 \(a_{D,k}=\iota_t(u_{D,k})+\tau_{D,k}\)，其中 \(u_{D,k}\) 为对应规范化根式的对数投影除以 \(p\)，而 \(\tau_{D,k}\in M_t[p]\)。此处分解使用 \(p a_{D,k}=\iota_t(pu_{D,k})\)，无需分裂正合列。\(\tau_D=\tau_{D,1}\) 且 \(\tau_{D,k}=\omega(k)^t\tau_D\)，约定 \(\omega(0)^t=0\)。写 \(B_{ij}\) 为 \(\mathfrak U_{ij}\) 的第 \(t\) 射线类。

定义 \(G_{ij}=\zeta^i/(1-\zeta^h)\) 若 \(h\ne0\)，而 \(G_{ij}=0\) 若 \(h=0\)。则在 \(M_t/p^{2r-1}\iota_t(U_t)\) 中有
\[
 \boxed{\quad
 B_{ij}+\omega(j)^t\tau_a+\omega(i)^t\tau_b+\omega(h)^t\tau_c
  \equiv \iota_t\!\left(\frac ca
         \left[e_tG_{ij}+\frac{\omega(j)^t-\omega(i)^t}{p}\eta_t\right]\right).
 \quad}                                                          \tag{7}
\]
证明。置 \(S_0=a+b\)，其 \(p\) 赋值为 \(pr-1\)。对 \(h\ne0\) 分解
\[
 L_{ij}=a\zeta^{-i}(1-\zeta^h)\left(1+\frac ca G_{ij}
                    +\frac{S_0}{a}\frac{\zeta^h}{1-\zeta^h}\right).
\]
剥去 \(\lambda\) 后，括号外因子的奇对数为零。确切地说，\((1-\zeta^h)/\lambda\) 与其共轭只差单位根，其余是有理数及单位根。括号内的增量深度至少 \(rn-1\)，对数的二次及以上项深度至少 \(2rn-2\)；投影到 \(t\) 后落入 \(p^{2r-1}U_t\)，因为该权重的非零深度同余于 \(t\bmod n\)。高项 \(S_0/a\) 也落入该格。对 \(h=0\)，用 \(L_{ii}=c+S_0\zeta^{-i}\) 并剥去 \(\lambda^{rn}\)，括号外仍无奇对数而误差落在 \(p^{2r-1}U_t\)。两个侧理想的除 \(p\) 对数分别是 \(-c\,\omega(j)^t\eta_t/(pa)\)、\(c\,\omega(i)^t\eta_t/(pa)\) 模 \(p^{2r-1}U_t\)，由 \((b+\zeta^j c)/(b+c)\)、\((a+\zeta^i c)/(a+c)\) 一次展开而得。第三个 \(u_{c,h}\) 在 \(p^{2r-1}U_t\) 内，因为 \(\beta_h/a=1+(S_0/a)\zeta^h/(1-\zeta^h)\)。代入二维表的完整主理想等式即得 (7)。这些计算使用真实重数，且继续包括判别式坏素。

在正则奇权重 \(t=p-2\)，\(A_t=0\)（\(B_2=1/6\)），且三个 \(\tau_D\) 都为零。由 \(p/(1-\zeta)=-\sum_{v=1}^{p-1}v\zeta^v\) 可得 \(e_tG_{ij}\equiv h^{-1}\eta_t/p\bmod U_t\)（\(h\ne0\)）。因此模 \(p^r U_t\) 的精确首项为
\[
          \frac{c}{pa}\bigl(h^{-1}+j^{-1}-i^{-1}\bigr)\eta_t ,
 \tag{8}
\]
其中零下标的倒数约定为零，其他倒数在 \(\mathbb F_p\) 中求。三条原轴的首项为零；三条非零中点线的首项分别为 \(3/(2k),-3/(2k),-3/(2k)\) 乘 \(c\eta_t/(pa)\)，恰在第 \(r-1\) 层。这给出另一条对**完整**真实中点支撑的重数条件：任一这样的格点至少有一颗素理想的重数不被 \(p^r\) 整除。它和第 2 节只计二次型分量的 (6) 使用不同的 Artin 层。

## 4. 用两轴一格点隔离原奇类

取 \(s\ne0,1\)，直接从 (7) 相减。侧根式项全部消去，得到
\[
 B_{s,1}-B_{0,1}-B_{s,0}
   \equiv \bigl(-1+\omega(s)^t-\omega(s-1)^t\bigr)\tau_c
          +\iota_t\left(\frac ca e_t(G_{s,1}-G_{0,1}-G_{s,0})\right)
                         \pmod{p^{2r-1}\iota_t(U_t)}.            \tag{9}
\]
当 \(2^{t-1}\ne1\bmod p\) 时可取 \(s=2\)。此时惯性项有特别简单的闭式：
\[
 \begin{aligned}
 G_{2,1}-G_{0,1}-G_{2,0}
        &=\frac{2}{1-\zeta}-\frac{1}{1-\zeta^2}-1-\zeta,\\
 e_t(G_{2,1}-G_{0,1}-G_{2,0})
        &=\bigl((\omega(2)^t-2)B_{1,\omega^t}-1\bigr)\eta_t,\qquad
 B_{1,\omega^t}=p^{-1}\sum_{v=1}^{p-1}v\omega(v)^t .
 \end{aligned}                                                    \tag{10}
\]
一般 \(s\) 可按[二维表的系数判据](SECOND_CASE_ZERO_FIBER_PHASE_ARRAY.md#5-沿直线求和对原类群坐标的约束)在 \(2,\ldots,t-1\) 中选出，使挠项的系数成为 \(p\) 单位。挠子群与 \(U_t\) 相交为零，因此扣除 (9) 右侧的显式惯性项后，有限射线商中的消失**等价于**原 \([I_c(1)]_t=0\)，包括落入 \(pA_t\) 的 \(p\) 阶类。这里仍需证明扣除后的实际比较量为零。只用中点二次型的逐素分裂或整条线的零和，尚未消去低次数部分和高阶普通 Artin 值。

## 5. 有限复算

取 \(p=5,7,11,13,17,19\) 和 \(\ell=1+6pv\) 为素数、\(1\le v\le800\)，枚举三种中点相位及两种三次根。保留三条整数线性幂的剩余约束后有 936 个配置。直接计算三个原根式的 26292 个符号值验证 (1)–(3)，其中 516 个配置的 \(r_0\ne0\)，8 个配置通过三行的一次项检验，均满足 \(\ell\equiv1\bmod3p^2\)。

另取 \(p=5,\ell=3345451,\xi=179977,w=2200351\)。此处 \(\varphi(p)=0\)、\(F=0\)、\(E=0\)，但 \(v_5(\ell-1)=2\)。用两种 \(w\)、全部 \(k\)、三种中点方向及 \(1\le e\le4\) 提升到模 \(\ell^6\)。以 \(c=1\)、\(b=\xi^j w^2+\ell^e\) 起步，再解 \(a^p+b^p+c^p=0\) 并提升 \(u,v,w_0\)，直接核对 (6a) 的 96 个非零相位及 72 个零相位的最大公因子赋值。

在整数圆分环的有限精度商中，对 \(p=5,7,11,13,17,19,23\) 和 \(r=2,3,4\) 逐次展开实际局部对数，核对 (7) 的 69918 个惯性分量、(8) 的 9258 个正则首项和 (10) 的 222 个广义 Bernoulli 比较量。局部模型用于验证赋值与展开，普通类群项及等价性由正文推导。

[整数对照与 Barlow 根域转移](SECOND_CASE_MIDPOINT_BARLOW_TRANSFER.md)用同一组整数线性根给出中点二次型理想的另一个保重数范数表示，并算出新互补多项式在 \(p\) 上的分裂次数。
