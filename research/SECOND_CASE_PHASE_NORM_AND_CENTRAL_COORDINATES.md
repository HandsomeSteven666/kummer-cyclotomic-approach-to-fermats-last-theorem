# 原中央因子给出的相位范数与类群坐标

原中央线性因子 \(D+\zeta^iF\) 同时控制第 \(i\) 相位的中央范数及其截线因子。两者在同一个次数 \(p\) 的域中有线性范数表示。余除子因而有一个保重数的整体范数原像，包含固定坏素。交换两侧时，非零相位的共同范数多出一个明确的圆分分裂条件。合并全部相位后，是否包含权重一塔的首层只取决于若干实际偶权重的根理想类和单位坐标。

## 1. 从原整数商式得到两条相对范数

沿用[全相位分解](SECOND_CASE_CENTRAL_COFACTOR_PHASES_AND_FIBRE.md)的记号。取原方程 \(a^p+b^p+c^p=0\) 的假想本原非零整数解，\(p\ge5,\ h=v_p(c)\ge4\)。\(e=p-1,\ K=\mathbb Q(\zeta),\ \lambda=1-\zeta,\ s=a+b,\ n^p=ps,\ c=-nR\)。对 \(D=a,b\) 以 \(F\) 表示另一侧，\(x=D+c=M_D^p\)。在原固定截线的分裂域 \(E/K\) 中，\(Z_\alpha=1+\lambda\alpha\)（\(\alpha\ne0\)），\(B_\alpha=\zeta/Z_\alpha^p\)。置
\[
 X_{D,i}=D+\zeta^iF,\quad
 L_{D,i}=\zeta x+\lambda X_{D,i},\quad
 W_{D,i}^\alpha=x^e+B_\alpha\lambda^e c^p/X_{D,i},\quad
 P_{D,\alpha}=\lambda c-Z_\alpha x .
\]
所有 \(X_{D,i}\ne0\) 因为 \(\prod_i X_{D,i}=-c^p\ne0\)，且 \(W_{D,i}^\alpha\) 等于前稿的相位多项式值。

定义与 \(\alpha\) 无关的实际根式
\[
 U_{D,i}=-\zeta\lambda^e/X_{D,i},\qquad
 \rho_{D,i}^p=U_{D,i},\qquad H_{D,i}=E(\rho_{D,i}).
\]
在 \(p\) 外，\(X_{D,i}\) 的赋值均为 \(p\) 倍数。两个不同因子若同余为零，由两两互素性和 \(\zeta\) 的剩余阶为 \(p\) 得矛盾，所以可由原乘积式读出单因子赋值。在 \(p\) 处，\(X_{D,i}\) 的 \(\lambda\)-赋值在 \(i\ne0\) 时恰为 1，而 \(X_{D,0}=s\) 的赋值为 \(e(ph-1)\)。两种情形均有 \(v_\lambda(U_{D,i})\equiv-2\bmod p\)。\(E\) 的局部驯分歧次数为 \(e\)，故 \(H_{D,i}/E\) 是次数 \(p\) 的循环扩张，在 \(p\) 外不分歧。

在 \(H_{D,i}\) 中置 \(A_{D,i}=M_D-\lambda/\rho_{D,i}\)，\(C_{D,i}^\alpha=M_D^e-(c/Z_\alpha)\rho_{D,i}\)。直接乘遍 \(p\) 个共轭给
\[
 \boxed{\quad
 N_{H_{D,i}/E} A_{D,i}=L_{D,i}/\zeta,\qquad
 N_{H_{D,i}/E} C_{D,i}^\alpha=W_{D,i}^\alpha .
 \quad}                                                        \tag{1}
\]
两个线性表达式还有同一域内的精确关系
\[
 C_{D,i}^\alpha
   =-\frac{\rho_{D,i}M_D^e}{\lambda}A_{D,i}
    -\frac{\rho_{D,i}}{\lambda Z_\alpha}P_{D,\alpha}.              \tag{2}
\]
这是展开右端并用 \(M_D^{e+1}=x\) 得到的。对 \(i=0\)，\(\rho_{D,0}\) 的根式类与固定 \(H_0=p\zeta/\lambda\) 相同，因为 \(U_{D,0}=-H_0(\lambda/n)^p\)。非零相位则保留了原来的 \(X_{D,i}\)。[原三组整数分解](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#2-原整数余因子的第四位)

## 2. 在所有 \(p\) 外素上保留完整除子

记 \(\mathfrak B_{D,i,\alpha}\) 为[原非尖点分支](SECOND_CASE_CENTRAL_COFACTOR_PHASES_AND_FIBRE.md#2-原非尖点在全部相位上的精确重数)。任一 \(p\) 外素 \(\mathfrak P\mid L_{D,i}\) 处，\(x\) 是单位。若 \(x\) 消失，费马式先给 \(F=0\)，再用 \(L_{D,i}=0\) 得三个坐标皆消失。故 \(X_{D,i}\equiv-\zeta x/\lambda\) 亦为单位，\(U_{D,i}\equiv(\lambda/M_D)^p\)。该素在 \(H_{D,i}\) 中分裂。唯一上方素满足 \(\rho_{D,i}\equiv\lambda/M_D\)，在这里 \(A_{D,i}\) 取 \(L_{D,i}\) 的完整重数，其余上方素取零。于是有一个唯一按 \(A_{D,i}\) 支撑选取的提升 \(\widetilde{\mathfrak B}_{D,i,\alpha}\)，逐素剩余次数一且保留完整重数。

在 \(pZ_\alpha\) 外，两个主元皆为整元，因为 \(v(c)-v(X_{D,i})/p\ge0\) 且 \(Z_\alpha\) 是单位。式 (2) 给出
\[
 N_{H_{D,i}/E}\gcd\bigl((A_{D,i}),(C_{D,i}^\alpha)\bigr)
                    =\mathfrak B_{D,i,\alpha}                   \tag{3}
\]
的当地等式。确实，若 \(A_{D,i}\) 有正赋值，则 \(\rho_{D,i},M_D,\lambda,Z_\alpha\) 均为单位，(2) 的公共赋值等于 \(A_{D,i}\) 与 \(P_{D,\alpha}\) 的公共赋值。后者按前稿相位分配就是右端。该结论在旧标签约化碰撞时仍保留每个标签主元的真实赋值。

定义实际余除子
\[
 \mathfrak T_{D,i,\alpha}=(W_{D,i}^\alpha)_{p'}-\mathfrak B_{D,i,\alpha}.
\]
在 \(Z_\alpha\) 的素上直接用完整除子，得
\[
 \boxed{\quad
 \mathfrak T_{D,i,\alpha}
  =N_{H_{D,i}/E}\bigl((C_{D,i}^\alpha)_{p'}
                           -\widetilde{\mathfrak B}_{D,i,\alpha}\bigr).
 \quad}                                                        \tag{4}
\]
这里 \(p'\) 只除去 \(p\) 位。(4) 不对固定坏素取平均。若 \(W_{D,i}^\alpha\) 在某个 \(p\) 外素有正赋值，则 \(x\) 必为单位。否则 \(c\) 和各 \(X_{D,j}\) 是单位，而 \(B_\alpha\lambda^e\) 的赋值至多为零，不能有正赋值。于是
\[
 U_{D,i}=\left(\frac{Z_\alpha M_D^e}{c}\right)^p
                         \left(1-\frac{W_{D,i}^\alpha}{x^e}\right)
\]
在该处是局部 \(p\) 次幂，括号内用 \(p\) 外的 Hensel 引理。\(W_{D,i}^\alpha\) 的此处重数由唯一满足相应剩余根式 \((c/Z_\alpha)\rho_{D,i}\equiv M_D^e\) 的上方素承担，即使 \(c\) 或 \(Z_\alpha\) 有正赋值。若 \(W_{D,i}^\alpha\) 有负赋值，则第二项独占最小值，负赋值是 \(p\) 的倍数，因为其因子由 \(c^p,Z_\alpha^p,X_{D,i}\) 给出。此时每个共轭 \(C_{D,i}^\alpha\) 的赋值相同，为原赋值除以 \(p\)。这些情形解释 (4) 在坏素处怎样保留符号和重数。

## 3. 两侧共同范数的准确整除代价

交换 \(D,F\) 后 \(X_{b,-i}=\zeta^{-i}X_{a,i}\)，故
\[
 U_{b,-i}=\zeta^i U_{a,i}.
\]
零相位的两侧已有同一个域 \(H_{a,0}=H_{b,0}\) 可用于 (4)。非零相位两域的合成域为 \(H_{a,i} E(\xi_2)\)，\(\xi_2^p=\zeta\)。它在 \(E\) 上次数 \(p^2\)，因为 \(U_{a,i}\) 的局部赋值与 \(p\) 互素，而 \(\zeta\) 是单位且在与 \(p\) 互素次数的 \(E/K\) 中仍非 \(p\) 次幂。取 \(\rho_{b,-i}=\xi_2^i\rho_{a,i}\) 后，(1)–(2) 在同一域成立。

在前稿固定集合 \(S\) 外，\(\mathfrak T_{a,i,\alpha}\) 与 \(\mathfrak T_{b,-i,\alpha}\) 的支撑互素。每个实际余素在本侧 \(H_{D,i}\) 分裂。故对 \(i\ne0\)，两侧完整差在 \(S\) 外能从共同域作理想范数下来，当且仅当
\[
  p\ \bigm|\ v_{\mathfrak P}(\mathfrak T_{D,\pm i,\alpha})
       \qquad\text{在每个 }N\mathfrak P\not\equiv1\bmod p^2
                     \text{ 的实际余素上}.                      \tag{5}
\]
在共同域上这些素的剩余次数恰为 \(p\)。分裂素的剩余次数为 1，无需除重数。这里的 \(N\mathfrak P\) 是绝对范数。包含坏素时，也有同一个确切判据，只须在 (5) 中使用差除子 \(\mathfrak T_{a,i,\alpha}-\mathfrak T_{b,-i,\alpha}\) 的完整系数。确实，若某处差系数被 \(p\) 整除，此处的共同域剩余次数只可能为 1 或 \(p\)，故必可取范数。若系数不被 \(p\) 整除，至少一侧的系数不被 \(p\) 整除，由 (4) 必在该侧域分裂。此时在共同域分裂等价于在 \(E(\xi_2)\) 分裂，即 \(N\mathfrak P\equiv1\bmod p^2\)。[前稿的支撑互素性](SECOND_CASE_CENTRAL_COFACTOR_PHASES_AND_FIBRE.md#6-所有标签及两侧的支撑分离) [理想范数与 Artin 传递](https://www.jmilne.org/math/CourseNotes/CFTc.pdf)

还可在 \(H^0=K(\rho_{D,i})\) 中按 \(A_{D,i}\) 选支提升原尖点根理想 \(J_D\)，记为 \(J^\sharp\)。因 \(E\cap H^0=K\)，\(\operatorname{Gal}(H_{D,i}/H^0)\) 固定 \(A_{D,i}\) 并传递置换非尖点标签。全体提升的非尖点块之和是 \((A_{D,i})_{p'}-J^\sharp O_{H_{D,i}}\)。各块范数相同，故在 \(\mathrm{Cl}(\mathcal O_{H^0}[1/p])\) 中
\[
 e\left[N_{H_{D,i}/H^0}
          \big((C_{D,i}^\alpha)_{p'}-\widetilde{\mathfrak B}_{D,i,\alpha}\big)
     \right]=d[J^\sharp].                                          \tag{5a}
\]
两条主元只留下一个实际提升的侧根理想坐标，且 \(d/e\) 是 \(p\) 单位。式 (5a) 给出普通类，进一步读取第三位还需要射线角分量。

## 4. 合并全部相位后首层的实际坐标

写 \([u]\) 为 \(K^\times/K^{\times p}\) 中的加法类。记 \(\ell=[\lambda]\)、\(z=[\zeta]\)、\(q=[p]\)，以及
\[
 \beta_i=(a+\zeta^i b)/(1-\zeta^i),\quad i\ne0,\qquad
 b_1=[\beta_1].
\]
用 \(\sigma_i\zeta=\zeta^i\)，则 \([\beta_i]=\sigma_i b_1\)，且 \(\sum_i[\beta_i]=0\)，因为 \(\prod_i\beta_i=R^p\)。每个 \(\beta_i\) 是在 \(p\) 上局部可开的伪单位。其理想为 \(p\) 次方，且 \(\beta_i=a+\zeta^i s/(1-\zeta^i)\)；\(a/M_a^p=1-c/M_a^p\) 在 \(1+p^h\mathbb Z_p\) 内，故 \(a\) 及比值 \(\beta_i/a\) 在 \(K_\lambda\) 是 \(p\) 次幂。因而 \(\beta_i\) 给出全局不分歧根式。

对非零 \(i\)，\([U_{a,i}]=z-\ell-\sigma_i(\ell+b_1)\)。零相位的类为 \(z-\ell+q\)。取所有非零 \(i\) 的差，可以逐个得到 \(\ell+b_1\) 的各非零 Teichmüller 投影，这是因为 \(p\nmid e\) 且 \(\sum_i\omega(i)^{-k}=0\) 对 \(k\ne0\) 成立。其不变投影为 \(-q\)，因为 \(\sum_i\sigma_i\ell=q\)、\(\sum_i\sigma_i b_1=0\) 且 \(e\equiv-1\bmod p\)。故全部相位加上 \([\zeta]\) 的空间为
\[
 \mathcal V=\left\langle z,\quad z-\ell+q,\quad
                             (\ell+b_1)_k\ (k\ne0)\right\rangle .
\]
两侧的普通开根的合成域已经含 \(\zeta^{1/p}\)，因为任取非零 \(i\) 就有上一节的比值。向上加任意有限圆分层 \(K_s=\mathbb Q(\mu_{p^s})\)（\(s\ge2\)）时，\(K\) 在 \(E K_s\) 中失去的模 \(p\) 根式仅是 \(\langle z\rangle\)，因为 \(E/K\) 为互素次数的 Galois 扩张，且 \(K_s/K\) 有唯一度 \(p\) 子域。

现在 \(\ell_0=-q\)、\(\ell_1=z/2\)，其他奇权重为零。后两条来自 \(\bar\lambda=-\zeta^{-1}\lambda\)。而 \(b_1\) 的权重一投影为零，因为该权重的处处不分歧根式和普通类群权重零对偶，后者由共轭范数消去。于是
\[
 \boxed{\quad
    q\in\mathcal V
    \quad\Longleftrightarrow\quad
     \ell_k\in\langle\ell_k+(b_1)_k\rangle\
                      \text{对每个非零偶权重 }k .
 \quad}                                                        \tag{6}
\]
原因是 \(z-\ell+q\) 的权重零投影为 \(2q\)，所有其余生成元只有一个非零权重。要消去该向量的各偶权重 \(-\ell_k\)，须且只须 (6)。这给出两侧所有实际范数域（加任意有限圆分层）是否包含 \(F_P\) 首层 \(K(p^{1/p})\) 的精确判据。因这些开根在 \(E K_s\) 上的合成扩张指数为 \(p\)，与整个权重一循环塔的交域至多首层。

还可以把 (6) 进一步限于指定的普通类和单位坐标。对 \(k\ne0\)，\(\ell_k\) 是全局单位类，因为各 \(\sigma_i(\lambda)/\lambda\) 是单位。若 \(\ell_k\ne0\)，(6) 先要求原 \(I_c\) 的 \(k\) 权重根理想类为零。确实，伪单位到根理想类的映射 \(\partial\) 杀掉 \(\ell_k\)，而 \(\partial((b_1)_k)=[I_c]_k\)。其次要求单位类 \((b_1)_k\ne-\ell_k\)。这里使用非平凡偶权重的单位模 \(p\) 空间是一维，来自 Dirichlet 单位定理的实正则表示减去平凡成分，而单位根只在奇权重一。若 \(p\nmid B_k\)，则 \((b_1)_k=0\)，来自不分歧 Kummer 对偶和 Herbrand 的必要方向。所以只须读出实际的若干不规则偶权重，其中 \(\ell_k=0\) 的权重也不需要条件。此处不假定实类群或根理想在其他权重上消失。[权重及反射约定](SECOND_CASE_COMPLETED_SUPPORT_MATRIX.md#1-状态局部符号与字符基础) [Herbrand 原文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/) [Gras，定理 2.8](https://www.numdam.org/item/PMB_2010____85_0.pdf)

## 5. 单个相位为什么读不到权重一首层

对 \(p\ge7\)，每个实际相位的 \([U_{D,i}],[\zeta],[p]\) 在 \(p\) 局部独立。对非零 \(i\) 的直接计算如下。因 \(\beta_i\) 当地是 \(p\) 次幂，将 \(U_{D,i}\) 换成 \(-\zeta\lambda^e/(1-\zeta^i)\)。令 \(r=-p/\lambda^e\)、\(d_i=(1-\zeta^i)/\lambda\)。消去与 \(p^2\) 相同的赋值方向后，单位代表为
\[
 \frac{U_{D,i}\lambda^p}{p^2}\ \sim\ -\frac{\zeta r^{-2}}{d_i}.
\]
用 Teichmüller 代表去掉常数，用 \(\zeta^{j_i}\) 去掉线性项，\(2j_i\equiv1-i\bmod p\)。余下单位在 \(\lambda^2\) 位的系数为 \(-(1+i^2)/24\)。可由 \(r^{-1}\equiv1+\lambda/2+\lambda^2/3\) 及 \(d_i/i\equiv1-(i-1)\lambda/2+(i-1)(i-2)\lambda^2/6\) 直接展开。零相位同样归一化得到 \(\zeta/r\)，除以 \(\zeta^{1/2}\) 后的首系数为 \(-1/24\)。

若 \(i^2=-1\bmod p\) 且 \(p\ge7\)，实际有 \(p\ge13\)。为继续两位，令 \(t=\sum_{j=1}^5\lambda^j/j\) 作形式代换，并令 \(f(t)=\sinh(t/2)/(t/2)\) 取至四次。由圆分多项式，\(r^{-1}\equiv t/\lambda\bmod\lambda^5\)。恒等式 \(1-e^{-t}=t e^{-t/2}f(t)\) 说明去掉常数及 \(\zeta^{j_i}\) 后的单位等于 \(1/(f(t)f(it))\) 模 \(\lambda^5\)。其对数前两项为
\[
             -\frac{1+i^2}{24}t^2+\frac{1+i^4}{2880}t^4 .
\]
此解的二次项为零而四次项为 \(1/1440\bmod p\)，非零。上述计算是短多项式代换，不把 \(p\) 进对数 \(\log\zeta\) 当成非零元。

在 \(F_0=K_\lambda(\pi)\), \(\pi^e=-\lambda\)，\(\zeta\) 的深度为 \(e\)，消去赋值和 \(\zeta\) 后另一单位的深度为 \(2e\) 或 \(4e\)，均小于 \(pe\) 且与 \(p\) 互素。故两单位类独立，加上 \(p\) 的赋值方向即得所称秩三。各次数 \(p\) 子域的断点分别由深度 \(0,e,2e\) 或 \(4e\) 读出，最小不少于 \((p-4)e>1\)。用前稿第 7 节同样的指数 \(p\) 商论证，加入全部固定纤维的浅分歧分裂域及任意圆分层后，单个相位的实际根式仍与 \(F_P\) 全塔相离。[全纤维分裂域及断点比较](SECOND_CASE_CENTRAL_COFACTOR_PHASES_AND_FIBRE.md#7-与权重一塔的交域及范围)

小素 \(p=5\) 须区分 \(i=2,3\)。此时 \(p/\lambda^4=(1+\zeta)^2\zeta^2\)，代入可得上述归一化单位分别为 \(-\zeta^2(1+\zeta)^{-5}\)、\(\zeta^4(1+\zeta)^{-5}\)。因此局部上这两个相位加 \(\zeta^{1/p}\) 确实包含首层。全局也如此，因为 \(K=\mathbb Q(\zeta_5)\) 的 Minkowski 界小于 2，\(\beta_i\) 的不分歧开根类为零。这一小指数早已在完整已证范围内。

## 6. 对第三位的含义

取 \(B'=E K_s\)，令 \(H'/B'\) 为所有实际相位根式域的合成域。其在 \(p\) 外不分歧，且指数 \(p\)，故其理想范数像恰是各单相位范数像的交。事实上逐素只需检查剩余次数，其值为 1 或 \(p\)，合成域的剩余次数就是各单域的最小公倍数。记由 (6) 判定的交层数为 \(\epsilon\in\{0,1\}\)。对 \(j\ge1\)，这个共同范数群在 \(F_P\circ N_{B'/K}\bmod p^j\) 下的像恰为
\[
                        p^\epsilon\mathbb Z/p^j .
                                                                    \tag{7}
\]
一方面，范数到达的 Artin 值必在 \(F_P\bmod p^j\) 限制到 \(H'\) 的像中，后者由交层决定。另一方面，对 \(H'\) 上的这个有限循环扩张用 Chebotarev，可用 \(p\) 外素实现该像内的每个值。此处关于共同范数群的断言不改变原余因子的支撑。[Chebotarev 密度定理](https://www.jmilne.org/math/CourseNotes/CFTc.pdf)

(4) 是原余因子的完整理想范数约束，且对同一相位的全部 \(\alpha\) 共用一个实际域。(5) 说明何处可同时保留两侧的权重。(6) 把合并后的首层问题具体落在实际 \([I_c]_k\) 及单位坐标上。即使能够证明实际余因子属于所有这些普通范数群，(7) 也至多迫使 \(F_P\) 的第一位消失。深度四在 \(p^2\) 位的非零值仍需来自原整数商式的额外完整支撑关系。一般第一、第二情形尚未闭合。

[归一化及坐标复算](verify_phase_norm_and_central_coordinates.py)检查 101 个局部相位根式和 400 个权重空间模型，包含 \(p=5\) 的两个例外及 \(i^2=-1\) 时的四次项。[全相位复算](verify_central_cofactor_phases.py)对 29 个局部模型核对 (1)、(2) 及选支重数。范数和交域结论由前述一般论证给出。
