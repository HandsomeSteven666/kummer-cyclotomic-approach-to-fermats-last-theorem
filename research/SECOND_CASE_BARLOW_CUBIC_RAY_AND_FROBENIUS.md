# 第二情形 Barlow 余因子的三次射线比较与非分裂素的 Artin 公式

对整数第二情形，原根理想的普通类在镜像实类群为零的全部奇权重上消失，适用于任意阶普通 Artin 字符。对同一组整数构造的互补理想，可以在两个正则权重上算出它与两组侧根理想的联合射线类的第一个非零项。另给出任意普通循环 \(p\) 幂字符在高圆分层的逐素求值公式，直接保留底域 Frobenius。这里的联合射线比较使用原始整数条件，无须 Vandiver 假设。

## 1. 三组根理想的普通类落在有限射线挠群中

设 \(p\ge5\)，\(\zeta=\zeta_p\)，\(K=\mathbb Q(\zeta)\)，\(\lambda=1-\zeta\)，\(e=p-1\)，并令 \(v_\lambda(\lambda)=1\)。设 \(a^p+b^p+c^p=0\) 为假想本原整数解，\(p\mid c\)，\(h=v_p(c)\)。已有整数条件给出
\[
 h\ge2,\qquad v_p(a+b)=ph-1,\qquad m^p=a+c,\quad v^p=b+c.
\]
这里 \(m,v\) 是带符号的整数根，均为 \(p\) 单位。设 \(q\not\equiv0\bmod p\)，记
\[
 \beta_q=\frac{a+\zeta^q b}{1-\zeta^q},\qquad
 \alpha_{D,q}=\frac{D+\zeta^q c}{D+c}\quad(D=a,b),
\]
其 \(p\) 次根理想分别记作 \(I_{c,q}, I_{a,q}, I_{b,q}\)。它们在 \(p\) 处的理想赋值均为零。侧根理想允许有理主分母，因为 \(D+c\) 是整数 \(p\) 次幂。以下保留这些根理想的全部重数。[整数线性幂](FURTWANGLER_COFACTOR_CONGRUENCES.md) [整数第二情形的 \(p\) 深度](LOCAL_POWER_FILTRATION.md#8-整数第二情形还强迫-p²z)

记 \(\omega\) 为模 \(p\) 的 Teichmüller 字符，\(e_t\) 为第 \(t\) 权重的幂等元，\(A_t=e_t\mathrm{Cl}(K)\{p\}\)。取 \(3\le t\le p-2\) 为奇数。写 \(M_t\) 为 \(K\) 的仅在 \(p\) 处分歧的最大阿贝尔 pro-\(p\) 射线群的第 \(t\) 分量。有正合列
\[
 0\longrightarrow \mathcal L_t
 \overset{\iota_t}{\longrightarrow} M_t
 \longrightarrow A_t\longrightarrow 0,\qquad
 \mathcal L_t=e_t\log U_1(K_\lambda)\simeq\mathbb Z_p.             \tag{1}
\]
取 \(\iota_t\) 的符号使得 \(p\) 单位 \(\eta\in K^\times\) 的主理想在 \(M_t\) 中是 \(\iota_t(e_t\log\eta)\)。局部的剩余单位部分及 \(\mu_p\) 在此权重均为零。全局单位的奇部只有单位根方向，因为 \(\epsilon/\bar\epsilon\) 是单位根。故此处没有全局单位对数商。对数在深度大于 \(1\) 时保持赋值。一个非零的第 \(t\) 权重局部元素的赋值必为 \(t\bmod e\)，因为 \(\sigma_i(\lambda)/\lambda\equiv i\bmod\lambda\)。\(\mathcal L_t\) 的首深度为 \(t\)，由 \(e_t(\lambda^t)\equiv\lambda^t\bmod\lambda^{t+1}\) 取到。[射线正合列与挠群反射](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md) [全局互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

在 \(M_t\) 中用 \(x_D=e_t[I_{D,q}]\) 表示三个射线类。定义
\[
 u_c=p^{-1}e_t\log(\beta_q/a),\qquad
 u_D=p^{-1}e_t\log\alpha_{D,q}\quad(D=a,b).
\]
这些除法在 \(\mathcal L_t\) 中有定义。\(\beta_q/a-1\) 的深度为 \((ph-1)e-1\)，两个 \(\alpha_{D,q}-1\) 的深度为 \(he+1\)。取权重以后，除以 \(p\) 仍在 \(\mathcal L_t\) 中。全局主理想关系及 \(e_t\log a=0\) 给出
\[
       x_D=\iota_t(u_D)+\eta_D,\qquad \eta_D\in M_t[p].            \tag{2}
\]
这是在完整射线群中的等式。式 (1) 使 \(M_t[p]\) 单射到 \(A_t[p]\)。

令 \(d=1-t\bmod e\)。若 \(A_d=0\)，则 \(M_t[p]=0\)。具体而言，一颗普通 \(p\) 阶类 \(z\in A_t\) 有 \(p\) 挠射线提升，当且仅当其对应的第 \(t\) 权重伪单位是局部 \(p\) 次幂。用理想 \(\mathfrak a\) 代表 \(z\)，取 \((f)=\mathfrak a^p\) 并投影到 \(t\)。射线提升乘 \(p\) 等于 \(\iota_t(e_t\log f)\)，所以可用惯性元素改成 \(p\) 挠恰当 \(e_t\log f\in p\mathcal L_t\)。在 \(t\ne0,1\) 时这就是局部 \(p\) 次幂条件。投影后的伪单位在 \(p\) 外各赋值被 \(p\) 整除，且在该奇权重没有全局单位项。因此 Kummer 理论把这个核与 \(A_d/pA_d\) 对偶。单位根配对的权重为 \(1\)。[反射的原始论述，§2.5](https://www.numdam.org/item/PMB_2010____85_0.pdf) [射线塔的首层边界](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md#2-一个边界映射与相邻两层已经足够)

故 \(A_d=0\) 时，三个 \([I_{D,q}]\) 在完整普通类群的第 \(t\) 分量都为零。这也直接接续[三组整体 Artin 正交](SECOND_CASE_WEIGHTED_THREE_ORBIT_ORTHOGONALITY.md#1-足够深的三组根理想都消去圆分单位符号)中已经得到的 \(p[I]_t\in p^2\iota_t(\mathcal L_t)\)。按 Thaine 的权重结论，凡 \(\gamma_d=e_d[1-\zeta]\ne0\) 的偶权重都满足这里的 \(A_d=0\)。所以在此前能够用实圆分单位构造高阶提升的所有方向，普通 Artin 值已经消失，任意类群指数均适用。[Thaine 的湮灭定理](https://annals.math.princeton.edu/1988/128-1/p01) [圆分单位权重推论](SECOND_CASE_PRODUCT_CLASS_WEIGHT_CONSTRAINT.md#1-两种系数受实类群约束)

## 2. 从真实 Barlow 余因子取得联合射线类

设 \(L=\mathbb Q(\xi)\)，其中 \(\xi^p=\zeta\)，取 \(l\bmod p^2\) 使 \(q=l\bmod p\ne0\)。已有保重数分解
\[
 (m+\xi^l v)_{p'}=J_l W_l,\qquad
 N_{L/K}J_l=I_{c,q},\qquad (W_l,(c))=1.                          \tag{3}
\]
每个支持素上 \(-m/v\equiv\xi^l\)，其下的有理素数都为 \(1\bmod p^2\)，因为 \(-m/v\) 在有理剩余域中已是阶 \(p^2\) 的元素。每个这样的有理素数至多有一个 \(L\) 上方素理想满足指定标签。记 \(x_W=e_t[N_{L/K}W_l]\in M_t\)。[真实根理想与余因子](SECOND_CASE_UPPER_BARLOW_ARTIN_TRANSFER.md#3-第二圆分层上的真实非高根理想)

置 \(Z_q=\zeta^q-1\)，\(B_q=1/Z_q\) 和 \(r=c/(b+c)\)。用 \(a+b\) 的深度引入
\[
 R=\frac{m^p+v^p}{v^p}=2r+\delta,\qquad
 \delta=\frac{a+b}{b+c}.
\]
规范化生成元 \(g_l=(m+\xi^lv)/(\xi^l-1)\) 在 \(p\) 处为单位，且
\[
 N_{L/K}g_l=v^p(1+RB_q).
\]
所以 (2) 和 (3) 给出
\[
 x_W=\iota_t\!\left(e_t\log(1+RB_q)-u_c\right)-\eta_c.            \tag{4}
\]
在普通类群中 \(W_l\) 的范数与 \(I_{c,q}\) 取相反值。因此第 1 节也使此前二阶公式中 \(W_l\) 的两个修正项之和为零，涵盖满足 \(\gamma_d\ne0\) 的全部真正高阶普通字符。[二阶的两项公式](SECOND_CASE_UPPER_BARLOW_ARTIN_TRANSFER.md#5-与二阶普通-artin-修正的对接)

定义与 \(q\) 无关的标量
\[
 C_t=\frac{p e_tB_q}{e_tZ_q}\in\mathbb Z_p,\qquad
 E_t=x_W-C_t(x_b-x_a).
\]
这里 \(e_tZ_q\equiv(-1)^t q^t\lambda^t/t!\bmod\lambda^{t+1}\)。展开 \((1-\lambda)^{iq}\) 后取 \(e_t\)，低次多项式项模 \(p\) 消去，得到此系数。\(e_tB_q\) 的深度至少为 \(-1\)，且非零时与 \(t\) 同余模 \(e\)，所以 \(p e_tB_q/e_tZ_q\) 整。Galois 变换 \(\zeta\mapsto\zeta^q\) 在分子、分母上乘同一个 \(\omega(q)^t\)，给出标量与 \(q\) 无关。式 (2) 和 (4) 使 \(E_t+\eta_c+C_t(\eta_b-\eta_a)\) 落在 \(\iota_t(\mathcal L_t)\) 中。其逆像 \(F_t\) 满足
\[
 F_t \equiv r^3\left(\frac83 e_t B_q^3
          -\frac23(\omega(3)^t+3)e_t B_q\right)
           \pmod{\lambda^{3he}O_{K_\lambda}}.                    \tag{5}
\]
这里 \(e_tB_q^3\) 表示对 \(B_q^3\) 作投影。

为证 (5)，从 (2) 和 (4) 得到
\[
 F_t=e_t\log(1+RB_q)-u_c-\frac{C_t}{p}e_t
                     \log(\alpha_{b,q}/\alpha_{a,q}).
\]
\(v_p(\delta)=ph-1\)，所以把 \(R\) 换成 \(2r\) 的误差深度至少为 \((ph-1)e-1\)。\(u_c\) 的深度至少为 \((ph-2)e-1\)。两者均大于 \(3he-1\)。侧因子可用
\[
 \alpha_{b,q}=1+Z_q r,\qquad
 \frac{1-(Z_q+2)r}{1-2r}
\]
分别计算两个对数。后式替代 \(\alpha_{a,q}=1+Z_q r/(-1+2r+\delta)\) 的对数误差在乘 \(C_t/p\) 后仍至少深 \((h+ph-2)e+1\)。\(1-2r\) 是有理的，取权重时消去它的对数。

复共轭送 \(B_q\) 到 \(-1-B_q\)，故 \(e_t B_q^2=-e_t B_q\)。另一方面，
\[
 Z_q^3+(Z_q+2)^3=2\zeta^{3q}+6\zeta^q .
\]
两边的对数分别得到
\[
 \begin{aligned}
 e_t\log(1+2r B_q)
   &= (2r+2r^2)e_tB_q+\frac83 r^3 e_tB_q^3+\text{余项},\\
 e_t\log(\alpha_{b,q}/\alpha_{a,q})
   &= (2r+2r^2)e_t Z_q
       +\frac23 r^3(\omega(3)^t+3)e_tZ_q+\text{余项}.
 \end{aligned}
\]
对 \(k\ge4\) 的第 \(k\) 次对数项，第一行的深度至少 \(khe-k-e v_p(k)\)，第二行乘 \(C_t/p\) 后的深度至少 \(khe-e-e v_p(k)\)。由 \(h\ge2,\ e\ge4,\ e v_p(k)\le k-1\)，两者都严格大于 \(3he-1\)。一次、二次项由 \(C_t e_t Z_q=p e_t B_q\) 抵消，得到 (5)。

## 3. 两个权重上的精确三次首项

对 \(t=p-2\)，以及 \(p\ge7\) 时的 \(t=p-4\)，Herbrand 的必要条件给 \(A_t=0\)。对应的 Bernoulli 数 \(B_2=1/6\) 和 \(B_4=-1/30\) 都是 \(p\) 单位。故在这两个权重 \(M_t=\iota_t(\mathcal L_t)\)，\(E_t=\iota_t(F_t)\)。写 \(\bar r_0=\overline{r/p^h}\in\mathbb F_p^\times\)。精确值为
\[
 \begin{aligned}
 \frac{F_{p-2}}{p^{3h-1}\lambda^{p-2}}&\equiv
     \frac{4}{9q}\bar r_0^3\pmod\lambda,\\
 \frac{F_{p-4}}{p^{3h-1}\lambda^{p-4}}&\equiv
     \frac{8}{3q^3}\bar r_0^3\pmod\lambda\qquad(p\ge7).
 \end{aligned}                                                     \tag{6}
\]
因此 \(E_t\) 在次数 \(p^{3h-1}\) 的第 \(t\) 权重射线扩张中加权值为零，在次数 \(p^{3h}\) 的层取非零值。这里的层是 \(M_t/p^j M_t\) 的类域。[Herbrand，§4](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)

对 \(t=p-4\)，\(B_q^3\) 的深度 \(-3\) 正在该权重，首项为 \(-q^{-3}\lambda^{-3}\)，而 \(e_t B_q\) 的深度至少为 \(p-4\)。代入 (5)，用 \(p/\lambda^e\equiv-1\bmod\lambda\)，即得第二式。

对 \(t=p-2\)，有 \(e_tB_q\equiv-q^{-1}\lambda^{-1}\bmod O_{K_\lambda}\)。为比较 \(e_t B_q^3\)，对 \(1\le i\le p-1\) 展开
\[
 B_i=-\frac{1}{i\lambda}-\frac{i-1}{2i}
                 -\frac{i^2-1}{12i}\lambda+O(\lambda^2).
\]
立方的 \(\lambda^{-1}\) 系数为 \(-i^{-1}+3i^{-2}/2-i^{-3}/2\)，两项更浅的负幂系数只含 \(i^{-2},i^{-3}\) 方向。取第 \(p-2\) 权重时，三个负幂中只有 \(-i^{-1}\lambda^{-1}\) 的对应系数模 \(p\) 留下。消去项的系数被 \(p\) 整除，赋值至少 \(e-3\ge1\)。由此 \(e_t B_q^3/e_tB_q\equiv1\bmod p\)，(5) 的立方系数相对于 \(e_tB_q\) 为 \(8/3-2(1/3+3)/3=4/9\bmod p\)。再用 \(p/\lambda^e\equiv-1\bmod\lambda\)，得第一式。

式 (4) 也给出未校正余因子的首项。在 \(t=p-2\) 时，
\[
 \frac{\iota_t^{-1}(x_W)}{p^{h-1}\lambda^{p-2}}
            \equiv \frac{2}{q}\bar r_0\pmod\lambda.                \tag{7}
\]
仅 \(2r e_t B_q\) 贡献这一层，因为 \(u_c\) 和所有二次以上项更深。这证明 \(N_{L/\mathbb Q}W_l\) 不是整数的 \(p^h\) 次幂。事实上，(3) 的每颗下方有理素数只在 \(W_l\) 中贡献一个一次素的重数。若范数为 \(p^h\) 次幂，则 \(x_W\) 属于 \(p^h M_t\)，与 (7) 矛盾。

在 \(3\le t\le p-6\) 的奇权重，\(e_t B_q\) 与 \(e_t B_q^3\) 的深度都至少为 \(t\)，因为原深度分别为 \(-1,-3\)，投影后深度须为 \(t\bmod e\)。于是 \(C_t\in p\mathbb Z_p\)，使 \(C_t(\eta_b-\eta_a)=0\)。式 (5) 的误差也属于第 \(t\) 权重，故其深度至少为 \(3he+t\)，给出 \(F_t\in p^{3h}\mathcal L_t\)。因此
\[
 x_W-C_t(x_b-x_a)\equiv -\eta_c\pmod{p^{3h}\iota_t(\mathcal L_t)}.
                                                                    \tag{7a}
\]
这对应模 \(\lambda^{t+(3h-1)e+1}\) 的第 \(t\) 射线群。由于惯性格无挠，左侧在这个有限层消失等价于 \(\eta_c=0\)，也等价于 \(I_{c,q}\) 的第 \(t\) 普通类消失。两个侧根理想的挠项在此比较中均被消去。

## 4. 在非完全分裂素处读出底域普通 Artin 值

此处独立设 \(L_j=\mathbb Q(\xi_j)\)、\(\xi_j^{p^{j-1}}=\zeta\)、\(P=p^j\)，且 \(H/K\) 为次数整除 \(P\) 的循环不分歧扩张。写 \(T=HL_j=L_j(y)\)，\(y^P=b_*\in L_j^\times\)。由于 \(L_j/K\) 在 \(p\) 处全分歧，\(H\cap L_j=K\)。\(K\) 的 \(p\) 上素理想是主理想，所以在 \(H\) 中完全分裂。因而 \(T/K\) 在 \(p\) 上的惯性群恰是固定 \(H\) 的 \(\operatorname{Gal}(L_j/K)\) 副本。

对 \(K\) 的 \(p\) 外素理想 \(\mathfrak q\)，记 \(Q=N\mathfrak q\)，其中 \(Q\equiv1\bmod p\)。令 \(\sigma_Q(\xi_j)=\xi_j^Q\)，用 \(\widetilde\sigma_Q\) 表示固定 \(H\) 的提升。定义
\[
 R_Q(b_*)=\frac{y^Q}{\widetilde\sigma_Q(y)}\in L_j^\times,\qquad
 R_Q(b_*)^P=\frac{b_*^Q}{\sigma_Q(b_*)}.                            \tag{8}
\]
比值落在 \(L_j\) 中，因为 \(\operatorname{Gal}(T/L_j)\) 的元素在分子、分母上乘同一个单位根。把 \(y\) 换成 \(\xi_j^i y\) 不改变比值。也可在唯一 \(p\) 上完备域中取 \(b_*\) 的任一 \(P\) 次根，按 (8) 取得同一个比值。这由 \(p\) 在 \(H\) 中完全分裂及惯性提升的定义得到。实际取驯符号时可先让 \(b_*\) 在读值的素理想处为单位。原赋值被 \(P\) 整除，故可用 \(L_j^\times\) 中一个 \(P\) 次幂同时调掉任意有限多个赋值。两种这样的归一化只使 (8) 乘 \(f^Q/\sigma_Q(f)\)，其剩余为 \(1\)。

以 \(y\) 坐标记底域的普通算术 Artin 值 \(\chi(\mathfrak q)\in\mathbb Z/P\)。即 \(\mathrm{Frob}_{\mathfrak q}(H/K)\) 的固定 \(L_j\) 提升送 \(y\) 到 \(\xi_j^{\chi(\mathfrak q)}y\)。对任一 \(\mathfrak P\mid\mathfrak q\) 在 \(L_j\) 中，有
\[
        \overline{R_Q(b_*)}
        =\bar\xi_j^{\,Q\chi(\mathfrak q)}.                         \tag{9}
\]
确实，\(T/K\) 中的 Frobenius 是固定 \(L_j\) 的普通元与 \(\widetilde\sigma_Q\) 的乘积，作用于 \(y\) 为 \(\xi_j^{Q\chi(\mathfrak q)}\widetilde\sigma_Q(y)\)，并在剩余域中等于 \(y^Q\)。单位根在 \(p\) 外的约化保持阶，\(Q\) 在模 \(P\) 中可逆，所以 (9) 保留完整底域值。直接对 \(\mathfrak P\) 取上层 Frobenius 会给 \(f(\mathfrak P/\mathfrak q)\chi(\mathfrak q)\)。[Frobenius 约化与塔公式，Milne 第 V 章 1.9–1.12](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

在已有圆分单位提升的场合，(8) 可用纯群环整数指数计算。写 \(b_*=U_j^{\Theta_j}\)，其中 \(U_j\) 为实单位，\(\Theta_j\) 取整数系数代表，且 \(\sigma_Q\Theta_j\equiv Q\Theta_j\bmod P\)。于是
\[
        R_Q(b_*)=U_j^{(Q-\sigma_Q)\Theta_j/P}.                     \tag{10}
\]
两边的 \(P\) 次幂相同。取 \(y\) 为实根，复共轭保持 \(T\) 并正规化上述惯性群。惯性群限制到 \(L_j\) 是单射，且 \(L_j/\mathbb Q\) 交换，所以复共轭与 \(\widetilde\sigma_Q\) 交换。两边均实，奇次幂的实根唯一，得 (10)。改动 \(\Theta_j\) 的整数代表产生 \(f^Q/\sigma_Q(f)\) 因子，故 (9) 良定。这里的 \(P\) 次提升判据和单位来自[上层圆分提升](SECOND_CASE_UPPER_BARLOW_ARTIN_TRANSFER.md#2-任意阶的显式不分歧提升判据)。式 (8)–(9) 也适用于需要根理想修正的 \(b_*\)，此时用 \(p\) 上的根固定单位根相位。

应用于 (3) 时，对 \(J_l,W_l\) 的每颗素理想，从其在 \(K\) 下面的素理想取 \(Q\)，在 \(L_j\) 中选择任意上方素，按 (9) 求 \(\chi(\mathfrak q)\)。因这些素在第二圆分层已分裂，原有重数直接相加。这样可以计算两块在任意实际存在的普通字符上的值，对于 \(j>2\) 也无需把支撑下方的素数假设为 \(1\bmod p^j\)。

## 5. 复核与剩余范围

用 \(p=5,7,11,13,17,19,23\) 及 \(h=2,3,4\)，在 \((\mathbb Z/p^{3h+2})[X]/(\Phi_p(X))\) 中直接求 (5) 左侧的 \(pF_t\)。取 \(v=1,\ldots,6\)，\(m=p^{h-1}k-v\)，\(k=1,2,3\)，保留非零、互素的 \(p\) 单位对。设 \(s=p^{ph-1}k^p,\ c=(m^p+v^p-s)/2,\ a=m^p-c,\ b=v^p-c\)。用 \(p/(X^q-1)=\sum_{i=0}^{p-1}iX^{qi}\) 消去分母，取 \(q=1,2,p-1\)，在 \(X=1-\lambda\) 的基中读取赋值和首系数。共 1,494 项通过 (6) 的精确检查。这些是检验对数系数的合成输入，理想等式 (2)–(4) 使用假想全局整数解。

对 \(p=37,d=32\)，用底层不分歧圆分根式 \(\varepsilon=e_d[(1-\zeta^2)/(1-\zeta)]\) 的实单位代表检验 (9)。在 \((Q,\bar\zeta)=(149,16),(5477,4191)\) 上，阶 \(37\) 的符号分别为 \(67=16^{29}\bmod149\) 和 \(4968=4191^{12}\bmod5477\)。前者在 \(L_2/K\)、后者在 \(L_3/K\) 的上方剩余次数为 \(37\)。分别取 \(b_*=\varepsilon^{37}\) 和 \(b_*=\varepsilon^{37^2}\)，(8) 的比值均为 \(\varepsilon^{(Q-1)/37}\)，给回底域两个非零值。直接的上层普通 Frobenius 在两例均为零。这里检验的是同一个实际阶 \(37\) 字符在更高圆分基域中的读值。

式 (2) 把剩余奇类限制在 \(A_{1-t}\ne0\) 时的有限挠群。式 (5) 精确约束同一批 Barlow 和侧支撑的射线类，同时保留该挠项。镜像实类群非零处的实际挠类、偶分量和可迭代的严格下降仍待解决。一般第一情形也未闭合。
