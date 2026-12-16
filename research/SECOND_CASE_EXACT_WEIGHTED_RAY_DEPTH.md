# 第二情形非高支撑的精确加权射线深度

[完整根理想的 Artin 正交](SECOND_CASE_WEIGHTED_THREE_ORBIT_ORTHOGONALITY.md)给出阶 \(p\) 符号的加权消失。这里计算三个非高支撑的加权 Artin 类在奇权重射线塔无挠商中的首个非零层。两个侧根理想各有精确的首项，它们之和因同一费马三元组的线性关系消去第一层首项，直到更深一层才非零。

## 1. 三组根式的局部对数

设 \(p\ge5\)、\(K=\mathbb Q(\zeta_p)\)、\(\lambda=1-\zeta_p\)、\(n=p-1\)，且 \(x^p+y^p=z^p,\ p\mid z\) 是假想本原整数解。用[整数起点的局部深度](LOCAL_POWER_FILTRATION.md)第 8 节的 \(r=v_p(z)\ge2\)。记 \(s=x+y,\ c=(x-z)(y-z)\)，所以 \(v_p(s)=pr-1\)，\(x,y,c\) 均为 \(p\) 单位。采用 \(v_\lambda(\lambda)=1\) 和 \(v_\lambda(p)=n\)。

取奇权重 \(3\le t\le p-2\)，\(e_t\) 为 Teichmüller 幂等元。记 \(\eta_t=e_t(\zeta_p)\)，此处幂等元作用在局部域的加法上。它有精确深度 \(t\)。事实上
\[
 \eta_t=\frac1{p-1}\sum_{a=1}^{p-1}\omega(a)^{-t}(1-\lambda)^a
      \equiv\frac{(-1)^t}{t!}\lambda^t\pmod{\lambda^{t+1}} .
\]
因为 \(\binom{a}{j}\) 对 \(a\) 是次数 \(j\) 的多项式，模 \(p\) 的乘法特征和在 \(j<t\) 时全零，在 \(j=t\) 时只保留最高项。系数中额外的 \(p\) 倍量有 \(\lambda\) 深度至少 \(n\ge t+1\)。

置 \(U_t=e_t\log(1+\lambda^2 O_{K_\lambda})=\mathbb Z_p\eta_t\)。等式用局部对数、指数及每个字符空间的一维性；\(\eta_t\) 在该空间有最小正深度 \(t\)。若某个投影的深度至少 \(jn+2\)，它属于 \(p^jU_t\)，因为该权重任一非零深度都同余于 \(t\bmod n\)。

延用 \(\beta_i=(x+\zeta_p^i y)/(1-\zeta_p^i)\)、\(\alpha_{D,i}=(D-\zeta_p^i z)/(D-z)\)（\(D=x,y\)）。在 \(\lambda\) 处使用
\[
 \alpha_{D,i}=1+\frac z{D-z}(1-\zeta_p^i),\qquad
 \alpha_{x,i}\alpha_{y,i}
    =1+\frac{z^2(\zeta_p^{2i}-1)-sz(\zeta_p^i-1)}{c}.
\]
对深度至少 2 的 \(u\)，\(\log(1+u)-u\) 的深度至少 \(2v_\lambda(u)\)。这由对数级数逐项得出：第 \(j\ge3\) 项的分母至多损失 \(n v_p(j)\le j-1\)。用 \(e_t(\zeta_p^i)=\omega(i)^t\eta_t\) 得
\[
 \begin{split}
 e_t\log\alpha_{D,i}&\equiv
       -\frac z{D-z}\omega(i)^t\eta_t\pmod{p^{2r}U_t},\\
 e_t\log(\alpha_{x,i}\alpha_{y,i})&\equiv
       \frac{z^2}{c}\omega(2i)^t\eta_t\pmod{p^{2r+1}U_t}.
 \end{split}                                                     \tag{1}
\]
在第一式中，对数余项深度至少 \(2rn+2\)。在第二式中，\(sz\) 的有理赋值 \(pr-1+r\) 至少为 \(2r+1\)，整个误差的线性首项深度至少 \(2rn+1\)，平方级的误差已进入 \(p^{2r+1}U_t\)。此外
\[
 \frac{\beta_i}{x}=1+\frac{s\zeta_p^i}{x(1-\zeta_p^i)},\qquad
 e_t\log\beta_i \in p^{2r+1}U_t ,
\]
因为括号内误差的深度是 \((pr-1)n-1>(2r)n+t\)，有理单位 \(x\) 只贡献平凡权重。故两条侧根式各有精确的第 \(r\) 层局部坐标，三组同下标乘积有精确的第 \(2r\) 层局部坐标。这里不要求在全局开根。

## 2. 转成完整非高支撑的 Artin 关系

记 \(I_{0,i}^p=(\beta_i)\)、\(I_{D,i}^p=(\alpha_{D,i})\)。每族都由[全局不分歧根式](SECOND_CASE_COFACTOR_SPECTRA.md#1-三组根式及其完整符号谱)给出。取奇权重 \(t\) 的最大仅在 \(p\) 上分歧的阿贝尔 pro-\(p\) 群 \(M_t\)。由[射线塔正合列](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md#1-不假定分裂的射线塔)，采用局部单位对应主理想射线类的符号，有
\[
 0\longrightarrow U_t\xrightarrow{\iota_t}M_t\longrightarrow A_t\longrightarrow0,
 \qquad T_t=(M_t)_{\rm tors}.
\]
在 \(t\ne1\) 的奇权重上，全局单位没有该分量，故该局部对数格确实嵌入。射线类的主理想公式是 [Artin 互反律](https://www.jmilne.org/math/CourseNotes/CFT.pdf)的应用。

令 \(a_{D,i,t}\) 为 \(I_{D,i}\) 的加权 Artin 类投影，\(D=0,x,y\)。对相应根式 \(b_{D,i}\)，有 \(p a_{D,i,t}=\iota_t(e_t\log b_{D,i})\)。右侧局部对数可在 \(U_t\) 内除以 \(p\)，故
\[
 a_{D,i,t}-\iota_t(p^{-1}e_t\log b_{D,i})\in T_t[p].
\]
在无挠商 \(\overline M_t=M_t/T_t\) 中，用横线记类，仍以 \(U_t\) 记嵌入像。由 (1) 得到
\[
 \boxed{\begin{aligned}
 \bar a_{D,i,t}&\equiv-\frac{z}{p(D-z)}\omega(i)^t\eta_t\pmod{p^{2r-1}U_t}
                    &&(D=x,y),\\
 \bar a_{0,i,t}+\bar a_{x,i,t}+\bar a_{y,i,t}
       &\equiv\frac{z^2}{pc}\omega(2i)^t\eta_t\pmod{p^{2r}U_t}.
 \end{aligned}}                                                   \tag{2}
\]
令 \(p^{b_t}=[\overline M_t:U_t]\)。两个侧块的加权类处于 \(p^{b_t+r-1}\overline M_t\) 且不在下一层；合并后的加权类处于 \(p^{b_t+2r-1}\overline M_t\) 且不在下一层。这里 \(b_t\) 使用实际无挠商的指数，允许 \(T_t\ne0\)；不能普遍把 \(p^{b_t}\) 换成 \(|A_t|\)。

这些加权类来自实际非高素理想。以 \(I_{x,i}\) 为例，先乘以分母的有理整数 \(p\) 次根所生成的主理想，便得到 \(x-\zeta_p^iz\) 的分子根理想。该有理主因子的 Artin 类在 \(t\ne0\) 投影为零。分子根理想在每个非高 \(\ell\mid y\) 上仅取满足 \(\zeta_p^i=x/z\) 的一个素理想 \(\mathfrak q_{\ell,i}\)，其指数为 \(v_\ell(y)\)。唯一性来自阶 \(p\) 的剩余根与各共轭分子的互素性；指数由分子的全范数 \((x^p-z^p)/(x-z)\) 得出。高素 \(\ell\mid y,x-z\) 处所有该分子都是单位。另两族以同样方式得到非高 \(\ell\mid x,z\) 上的重数 \(v_\ell(x),v_\ell(z)\)。因此 (2) 约束的是实际素数的高阶 Frobenius 加权和。

## 3. 可检验的分裂限制

在无挠商对应的 \(p^{b_t+r}\) 次循环层，每个侧余因子至少有一颗匹配素理想未完全分裂。否则该层的侧块加权和为零，与 (2) 矛盾。更精确地，若在给定侧块中每颗素理想的无挠 Artin 值都在 \(p^d\overline M_t\)，则至少有一个相应重数的 \(p\) 赋值不超过 \(b_t+r-1-d\)。例如，若整个侧块在次数 \(p^{b_t+r-1}\) 的层分裂，则至少一个非高素的重数不被 \(p\) 整除。

在次数 \(p^{b_t+2r}\) 的层，三块合计的加权 Artin 值也非零。第一个非零位置由同一三元组的 \(z^2/c\) 决定。这与阶 \(p\) 的逐素分裂相容，因为此处使用只允许在 \(p\) 处分歧的更高循环层。普通理想类的信息仍可留在 \(T_t[p]\)，而无挠商里的高阶限制也尚未与真实余因子的规模或分解方式形成矛盾。

## 4. 权重 \(p-2\) 的无条件整数推论

取 \(t=p-2\)。由于 \(B_2=1/6\)，Herbrand 定理给 \(A_{p-2}=0\)，故 \(M_t=U_t\) 且 \(b_t=0\)。第一层的 Kummer 线可用权重 2 的圆分单位类 \(\gamma_2=e_2[1-\zeta_p]\) 表示。为验证它非零，用 \(e_2[1+\zeta_p]=3\gamma_2\) 并置 \(u=(1+\zeta_p)/(2\zeta_p^{(p+1)/2})\)。展开得
\[
 u\equiv1+\frac{\lambda^2}{8}\pmod{\lambda^3}.
\]
乘除的有理单位与单位根不影响权重 2，故 \(e_2\log u\) 有精确深度 2。权重 2 的局部 \(p\) 次幂对数至少深 \(n+2\)，所以 \(\gamma_2\) 是非零 Kummer 类。它由全局单位表示，只可能在 \(p\) 处分歧，且其 Artin 权重为 \(p-2\)。因 \(M_t/pM_t\) 一维，就是第一层的全部检测。

在非高 \(x,y\) 两块，[侧余因子的完整符号行](SECOND_CASE_SIDE_COFACTOR_JOINT_TRANSLATION.md#1-同一素理想上的两条符号行)只有不规则偶次数，故 \(f_2=\varphi_{\mathfrak q}(\gamma_2)=0\)。因此所有侧支撑素理想在第一层分裂。代入第 3 节的重数判据，得到**两个侧余因子各自都不是 \(p^{r-1}\) 次整数幂**。若某块的全部重数都被 \(p^{r-1}\) 整除，则其加权和会进入 \(p^rM_t\)，与精确深度 \(r-1\) 矛盾。特别地，\(r=2\) 时两侧各有非高素数的指数不被 \(p\) 整除。

同一权重也可精确计算 \(z\) 块。对 \(g=\zeta_p/(1-\zeta_p)\)，各共轭首项为 \(\sigma_a(g)\equiv a^{-1}\lambda^{-1}\pmod{O_{K_\lambda}}\)。因 \(t=p-2\)，投影后有 \(e_tg\equiv\lambda^{-1}\pmod{O_{K_\lambda}}\)，故
\[
 v_\lambda(e_t\log\beta_i)=(pr-1)n-1=(pr-2)n+t.
\]
这里对数的一次项为 \((s/x)\omega(i)^t e_tg\)，二次及以上更深。于是 \(z\) 块加权和在 \(p^{pr-3}M_t\) 且不在下一层。特别地，\(z\) 的非高余因子不是 \(p^{pr-2}\) 次整数幂。若其各素理想也在第一层分裂，则它不是 \(p^{pr-3}\) 次整数幂。

这些整数重数约束适用于原始本原整数状态。若用于下降后继，须另证后继仍有这里使用的整数因式分解、支撑和局部深度。

## 5. 从同一射线层剥离有限挠类

固定 \(i,t\)，简记 \(a_D=a_{D,i,t}\)、\(a_B=a_0+a_x+a_y\)。令 \(u_x=p^{-1}e_t\log\alpha_{x,i}\)、\(u_B=p^{-1}e_t\log(\beta_i\alpha_{x,i}\alpha_{y,i})\)。两者是同一个秩一局部格中的向量，且 \(u_x\ne0\)。设 \(\rho=u_B/u_x\in\mathbb Z_p\)，由 (2) 得
\[
 \rho\in p^r\mathbb Z_p^\times,\qquad
 \rho\equiv-\frac{z\,\omega(2)^t}{y-z}\pmod{p^{r+1}} .
\]
记 \(c_x=-z\omega(2)^t/(y-z)\)。由于 \(\rho\) 被 \(p\) 整除且 \(a_x-\iota_t(u_x)\in T_t[p]\)，有
\[
 a_B-\rho a_x=\tau_B,\qquad \tau_B=a_B-\iota_t(u_B)\in T_t[p].
\]
并且 \((\rho-c_x)a_x\in p^{2r}U_t\)，因为 \(\rho-c_x\in p^{r+1}\mathbb Z_p\)，\(u_x\) 的局部层为 \(r-1\)，系数也消去 \(a_x\) 的有限挠项。因此
\[
       a_B-c_xa_x \equiv \tau_B\pmod{p^{2r}U_t}.                  \tag{3}
\]
这是一个直接比较**两组真实加权 Artin 类**的有限射线公式。\(T_t\) 与 \(U_t\) 相交为零，因此 (3) 左侧在该层全零当且仅当 \(\tau_B=0\)。亦可等价检验 \(\mathbb Z_p a_x+\mathbb Z_p a_B\) 是否无挠：它是 \(\mathbb Z_p a_x\oplus\mathbb F_p\tau_B\)，因 \(a_x\) 的无挠像非零。普通类中 \(a_B\) 的像就是 \(\tau_B\) 的像；奇权重上的不分歧根式到根理想类的映射单射。因此这些等价条件刻画了 \([B_i/B_{-i}]\) 的第 \(t\) 坐标消失，且仍能看到普通类群 \(pA_t\) 中的 \(p\) 阶方向。无挠首项只给出了 (3) 的系数，尚未证明左侧在完整射线群中消失。

有限复算使用 \(p=5,7,11,13,17,19\) 与 \(r=2,3,4\)，在整数圆分环的有限精度商中核对 2,232 个侧根式首项、1,116 个合并首项、198 个 \(\beta_i\) 在权重 \(p-2\) 的赋值以及 18 个 \(u\) 的深度 2 展开。复算输入只满足指定的 \(p\) 进深度。全局根理想及 Artin 关系由正文从假想费马解推导。
