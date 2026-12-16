# 三组根理想的共同驯射线坐标与第三层分歧

设 \(m^p=a+c,\ v^p=b+c\)。当 \(v_p(c)=4\) 时，有理比值 \(m/v\) 的二阶字符可以按中央分支选取，并规范为在 \(p\) 处分裂。若保留该完整字符并升到模 \(p^3\)，原素的驯惯性可能直接阻断提升。即使它们都允许提升，在原模数内仍有一个非零的 \(p\) 处分歧项。这个量等于中央理想上的二阶乘积字符乘一个精确系数。三组原根理想还可放在同一个射线类群中，逐素保留所有允许的位。

## 1. 一个权重的完整射线群

设 \(p\ge5,\ e=p-1,\ K=\mathbb Q(\zeta),\ \lambda=1-\zeta\)，其中 \(\zeta=\zeta_p\)。对 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\)，记 \(\omega\) 为 Teichmüller 字符，\(e_1=e^{-1}\sum_t\omega(t)^{-1}\sigma_t\) 为第 \(1\) 权重投影。以下均用算术 Frobenius。令 \(S\) 为有限个异于 \(p\) 的有理素，\(M_S\) 为 \(K\) 的最大阿贝尔 pro-\(p\) 扩张在 \(p\) 和 \(S\) 外不分歧时，其 Galois 群的第 \(1\) 权重。

底域普通 \(p\) 类群的第 \(1\) 权重为零。若它非零，存在非平凡的不分歧模 \(p\) 权重一字符。其 Kummer 根式类为权重零，可以用有理数 \(D\) 代表。具体地，取 \(K/\mathbb Q\) 范数再在模 \(p\) 幂类上除以 \(e\)。每个有限赋值都被 \(p\) 整除。因为 \(K/\mathbb Q\) 的分歧指数素于 \(p\)，有理数 \(D\) 的各有理素赋值也被 \(p\) 整除，故 \(D\in\mathbb Q^{\times p}\)，矛盾。

写 \(U_i=1+\lambda^i O_{K_\lambda}\)。\(p\) 处单位的权重一部分为 \(\mu_p\oplus e_1U_2\)。第一项在 \(U_1/U_2\) 上同构，第二项经对数是一个自由的 \(\mathbb Z_p\) 格。取 \(\nu=e_1\zeta\) 作加法投影，则 \(\nu\equiv-\lambda\bmod\lambda^2\)。同权非零元素与 \(\nu\) 的商在 \(\mathbb Q_p\) 中，故该格是 \(\mathbb Z_p p\nu\)。全局单位的同权重像正是 \(\mu_p\)，因为任一全局单位 \(u\) 的 \(u/\bar u\) 各共轭绝对值为一，故为单位根，而 \(2\) 在 \(\mathbb Z_p\) 中可逆。

对于 \(\ell\in S\)，令 \(f_\ell=\operatorname{ord}_p(\ell)\)、\(Q_\ell=\ell^{f_\ell}\)、\(r_\ell=v_p(Q_\ell-1)\)。在一颗 \(\mathfrak q_\ell\mid\ell\) 的剩余域取阶 \(p^{r_\ell}\) 的 \(\eta_\ell\)，使 \(\eta_\ell^{p^{r_\ell-1}}=\zeta\bmod\mathfrak q_\ell\)。对局部单位定义
\[
 u^{(Q_\ell-1)/p^{r_\ell}}\equiv
       \eta_\ell^{[u]_\ell}\pmod{\mathfrak q_\ell},\qquad
 [u]_\ell\in\mathbb Z/p^{r_\ell}.
\]
在 \(\sigma_t\mathfrak q_\ell\) 取 \((\sigma_t\eta_\ell)^{\omega(t)^{-1}}\) 作坐标根，故 \([\sigma_tu]_{\sigma_t\mathfrak q_\ell}=\omega(t)[u]_\ell\)。这与代表元的选择相容，因为分解群的作用由 \(\ell\) 生成，且 \(\ell\equiv\omega(\ell)\bmod p^{r_\ell}\)。取第 \(1\) 权重时，\(\omega(t)\) 由投影权数抵消，各 \(\mathfrak q\mid\ell\) 的指数变为同一个数。因此这部分是一个 \(\mathbb Z/p^{r_\ell}\)，可以用指数和作坐标，因为 \(e/f_\ell\) 是 \(p\) 单位。

应用射线类群正合列，在 \(p\) 处取逆极限，再取第 \(1\) 权重。普通类群项已为零，剩下的核由全局 \(\zeta\) 的对角像生成。以 \(\mu_p\) 的指数作 \(p\) 处的挠坐标，这个对角像是
\[
 \left(1,\ 0,\ \bigl((e/f_\ell)(Q_\ell-1)/p\bigr)_{\ell\in S}\right)
 \quad\text{于}\quad
 \mathbb Z/p\ \oplus\ e_1U_2\ \oplus\ \bigoplus_{\ell\in S}\mathbb Z/p^{r_\ell}.
 \tag{1}
\]
局部单位通过局部 Artin 映入射线群。消去第一个坐标后，得到 \(M_S\simeq\mathbb Z_p\oplus\bigoplus_{\ell\in S}\mathbb Z/p^{r_\ell}\)。此外 \(\lambda/\bar\lambda=-\zeta\)，所以任何权重一字符在 \(\operatorname{rec}_\lambda(\lambda)\) 的值是其在 \(\operatorname{rec}_\lambda(\zeta)\) 值的一半。[射线类群正合列，Milne 第 V 章定理 1.7](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=159) [局部 Artin 及与范数的相容性，定理 3.4](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=117)

## 2. 保留完整字符的提升条件

任取 \(j\ge1\)，给每个 \(\ell\in S\) 一个 \(b_\ell\in\mathbb Z/p^j\)，满足 \(p^{r_\ell}b_\ell=0\)。存在唯一模 \(p^j\) 的权重一字符 \(\Phi_{\mathbf b,j}\)，在 \(\mathfrak q\mid\ell\) 的局部单位上为 \(-b_\ell[u]_{\mathfrak q}\)，并在 \(e_1U_2\) 上为零。负号与算术 Frobenius 下有赋值的 Kummer 根式配单位的驯符号一致。由 (1)，它在 \(p\) 处的精确读值为
\[
        \Phi_{\mathbf b,j}(\operatorname{rec}_\lambda\zeta)
          =\sum_{\ell\in S}\frac e{f_\ell} b_\ell\frac{Q_\ell-1}{p}
                                            \pmod{p^j}.
 \tag{2}
\]
任意具有相同驯惯性的字符在 \(\zeta\) 上取同值。对规范字符，(2) 为零当且仅当 \(\lambda\) 完全分裂。若 (2) 非零，规范字符的局部像阶为 \(p\)，且导子恰为 \(\lambda^2\)。

设有理数 \(D\) 的赋值 \(w_\ell=v_\ell(D)\) 支撑在 \(S\) 上，且 \(r_\ell\ge2\) 对 \(\ell\in S\) 成立。取 \(b_\ell=w_\ell\bmod p^j\)，记 \(\Phi_{D,j}\)。保留这些整数赋值为惯性系数的条件恰为
\[
             r_\ell+v_p(w_\ell)\ge j\qquad(\ell\in S),
 \tag{3}
\]
其中 \(v_p(0)=+\infty\)。模 \(p\) 字符就是 \(D\) 的 Kummer 字符。它们在驯惯性上一致，在 \(p\) 处都平凡，因为 \(D\in\mathbb Q_p^{\times p}\) 且式 (2) 的各项均为 \(p\) 倍数。其差处处不分歧，由第 \(1\) 权重类群的消失归零。对 \(j=2\)，用同一分支的范数主元构出的旧字符有同样的驯惯性，故仅相差一个只在 \(p\) 分歧的权重一字符。该差在 \(e_1U_2\) 上确定。本文的 \(\Phi_{D,2}\) 固定取 (2) 的规范。[旧构造的驯惯性与算术 Frobenius](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#3-非完全分裂素的无损读取)

条件 (3) 成立时，\(w_\ell(Q_\ell-1-\log Q_\ell)/p\) 在模 \(p^j\) 为零，因为其赋值至少 \(v_p(w_\ell)+2r_\ell-1\)。因此
\[
        \Phi_{D,j}(\operatorname{rec}_\lambda\zeta)
                     \equiv\frac{\log(D^e)}p\pmod{p^j}.
 \tag{4}
\]
给定完整的 \(\Phi_{D,j-1}\)（\(j\ge2\)），任何模 \(p^j\) 提升的惯性系数与 \(w_\ell\) 相差 \(p^{j-1}\) 的倍数，故 (2) 不变。即便允许在新的 \(r_\ell\ge2\) 的有理素上分歧，仍不改变这一结论，因为新惯性值被 \(p^{j-1}\) 整除。若某原素有 \(r_\ell+v_p(w_\ell)<j\)，则 \(v_p(w_\ell)<j-1\)，任何这种提升在该原素均不可能。若 (3) 成立，式 (2) 给出最后一位在 \(p\) 处能否不分歧的充分必要条件。

## 3. 三个实际理想在共同驯部分的坐标

现在取假想本原第二情形 \(a^p+b^p+c^p=0,\ h=v_p(c)\ge3\)。沿用 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b),\ -c=nR\)，以及 \(v_p(a+b)=ph-1\)。置 \(\beta_t=(a+\zeta^tb)/(1-\zeta^t)\)，\((\beta_1)=I_c^p\)、\((a+\zeta c)=J_a^p\)、\((b+\zeta c)=J_b^p\)。令 \(S=S_m\sqcup S_v\)，即 \(mv\) 的有理素支撑。由 \(m\mid b,\ v\mid a\)、Barlow 分解及本原性，\(S,J_a,J_b,I_c\) 的有理支撑互素。[整数分解及指定素](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#1-底域权重一根式)

取 \(d_t\equiv\omega(t)^{-1}\bmod p^3,\ d_{p-t}=-d_t,\ d_1=1\)。记 \(T_a,T_b,T_c\) 为 \(\prod_t(a+\zeta^t c)^{d_t}\)、\(\prod_t(b+\zeta^t c)^{d_t}\)、\(\prod_t\beta_t^{d_t}\) 的一次 \(p\) 根，均规范到 \(U_2\)。原根式的有限赋值被 \(p\) 整除且在 \(p\) 处为局部 \(p\) 次幂，可能产生的不分歧 Kummer 字符为权重零。普通类群的全共轭乘积是有理范数的延拓，故该权重为零。三组根在 \(\mathfrak q\mid mv\) 的 \(p\) 次幂剩余为 \(\pm\zeta^{\kappa_{i,\ell}}\)（\(i=a,b,c\)），其中
\[
 (\kappa_{a,\ell},\kappa_{b,\ell},\kappa_{c,\ell})=
 \begin{cases}
   (e/2,e,-e/2),&\ell\in S_m,\\
   (e,e/2,e/2),&\ell\in S_v.
 \end{cases}
 \tag{5}
\]
故 \(r_\ell\ge2\)。令 \(\xi_2^p=\zeta\) 的剩余分支由 \(T_c\equiv\pm\xi_2^{\kappa_{c,\ell}}\) 唯一指定，选 \(\eta_\ell\) 满足 \(\eta_\ell^{p^{r_\ell-2}}=\xi_2\)。写 \(T_i\equiv\pm\xi_2^{\kappa_{i,\ell}+p\theta_{i,\ell}}\)，其中 \(\theta_{c,\ell}=0\)。模 \(p^2\) 的 Teichmüller 共轭以及 (5) 的成对分式给出同一个有理素上的相位 \(\theta_{i,\ell}\)。具体地，比较 \(\sigma_tT_i\) 与 \(T_i^{\omega(t)}\)，其余项是原线性因子乘积的 \(p^2\) 次幂。指数在复共轭下成对反号，所以该乘积在这些素的剩余 \(p\) 部分属于 \(\mu_p\)，被 \(p^2\) 次幂消去。[尖点剩余及共轭规则](SECOND_CASE_SHARED_RATIO_THIRD_PHASES.md#3-两侧之差减中央值)

在 \(M_S\) 中先取第 \(1\) 权重，再投影到 (1) 消去 \(\mu_p\) 后的驯部分。用规范字符 \(\Phi_\ell=\Phi_{\mathbf b,r_\ell}\) 读第 \(\ell\) 坐标，其中 \(b_\ell=1\)，其它系数为零。记 \(\mathfrak A_a=J_a,\ \mathfrak A_b=J_b,\ \mathfrak A_c=I_c\)。对 \(T_i\) 作整体互反。\(\lambda\) 处在 \(U_2\)，故规范字符在那里消失。在 \(\mathfrak A_i\) 的支撑上，全部标签贡献 \(\bigl(\sum_t d_t\omega(t)\bigr)\Phi_\ell(\mathfrak A_i)\)。其余只有 \(\ell\) 上的单位项，各处的值按同一坐标计算。这个单位项已被 \(p^2\) 杀死，因而 \(\sum_t d_t\omega(t)\equiv e\bmod p^2\) 足以除去标签和。得到全部驯坐标
\[
 \boxed{\quad
 \Phi_\ell(\mathfrak A_i)=
    \frac{Q_\ell-1}{f_\ell p^2}
                   \bigl(\kappa_{i,\ell}+p\theta_{i,\ell}\bigr)
                              \quad\bmod p^{r_\ell}.
 \quad}                                                        \tag{6}
\]
每颗 \(mv\) 原素的三个坐标都恰有阶 \(p^2\)，高于第二层的选支不进入 (6)。原重数随 \(\mathfrak A_i\) 的 Artin 映射保留。同一 \(D=m^\alpha v^\beta\) 的三个值由 (6) 按原整数 \(v_\ell(D)\) 加权并约化。特别地，
\[
 \Phi_{D,j}(J_a)-\Phi_{D,j}(J_b)-\Phi_{D,j}(I_c)
   =p\sum_{\ell\in S}
       \frac{w_\ell(Q_\ell-1)}{f_\ell p^2}
                              (\theta_{a,\ell}-\theta_{b,\ell})
                                    \pmod{p^j}.
 \tag{7}
\]
式 (7) 只读 \(r_\ell+v_p(w_\ell)=j\) 的素，因为 (3) 给出其余项的赋值至少 \(j\)。对 \(j=2\)，若 \(\xi_2\) 的坐标改为其 \((1+pt_\ell)^{-1}\) 次幂，则规范字符的变化恰为 \(p\chi_C\)，其中 \(\chi_C\) 是 \(C=\prod_{\ell\in S}\ell^{t_\ell w_\ell}\) 的普通 Kummer 字符。这个等式由惯性系数的变化及 \(p\) 处的相同规范唯一确定。式 (7) 在二阶因此与选支变动无关。

若 \(S_m,S_v\) 都非空，三条理想在驯部分生成的子群可由 (6) 精确判定。在第 \(\ell\) 坐标以 \((Q_\ell-1)/(f_\ell p^2)\) 为阶 \(p^2\) 子群的基，将其识别为 \(\mathbb Z/p^2\)。\(J_a,J_b\) 在各取一颗 \(S_m,S_v\) 素的两个坐标上，行列式模 \(p\) 为 \(-3e^2/4\)，故在被 \(p^2\) 杀死的子群中生成一个直和因子 \((\mathbb Z/p^2)^2\)。第三条新增的坐标是 \(J_a-J_b-I_c\)，在第 \(\ell\) 坐标为 \(p\rho_\ell\)，其中 \(\rho_\ell=\theta_{a,\ell}-\theta_{b,\ell}\)。该坐标属于前两行的张成，恰当 \(\rho_\ell\) 在 \(S_m,S_v\) 各自为常数。证明是模 \(p\) 独立性迫使任何表示 \(p\rho\) 的系数均被 \(p\) 整除，而 \(pJ_a,pJ_b\) 的张成正是两组分别为常数的子空间。否则三条理想生成 \((\mathbb Z/p^2)^2\oplus\mathbb Z/p\)。

线性余因子也可完整放入同一个驯部分。沿用 \((P_+)=I_cJ_W,\ (P_-)=J_-\)，其中 \(P_\pm=(m^p\pm\zeta v^p)/(1\mp\zeta)\)。在 \(p\) 处 \(P_\pm/a\in U_2\)，且权重一消去有理 \(a\)。在 \(\ell\mid mv\) 的完整轨道上，\(P_\pm\) 的有理部分的局部值相消。两个分母的轨道 Artin 和都等于 \(\zeta\) 的轨道和的一半，由复共轭给出。对 \(\Phi_\ell\)，\(\ell\mid m\) 时另有分子的 \(\zeta\) 项，\(\ell\mid v\) 则没有。由 (5)–(6)，同一个整体互反得到
\[
        \Phi_\ell(J_W)=-(1+p)\Phi_\ell(I_c),\qquad
        \Phi_\ell(J_-)=-p\Phi_\ell(I_c)\pmod{p^{r_\ell}}.
 \tag{8}
\]
这两条余因子在共同驯部分都已属于中央理想的循环子群。[原支撑及二阶的线性计算](SECOND_CASE_LINEAR_BARLOW_COMPLEMENT_AND_TAME_CANCELLATION.md#3-线性余因子保留两个位)

## 4. 深度四必须付出的第三位

设 \(h=4\)，置 \(U=m/v,\ Z_0=(mv)^{e/2},\ c_0=c/p^4\)。由 \(R^p\equiv a^e\equiv b^e\bmod p^{4p-1}\) 及 \(R\equiv1\bmod p^3\)，有 \(\log(m^e),\log(v^e)\in p^3\mathbb Z_p\)。且
\[
 \log(U^e)\equiv\frac e p
                 \bigl(\log(1+c/a)-\log(1+c/b)\bigr)
                 \equiv 2e\,p^3c_0/a\pmod{p^4}.
 \tag{9}
\]
所以规范的 \(\Phi_{m,2},\Phi_{v,2},\Phi_{U,2},\Phi_{Z_0,2}\) 在 \(p\) 处分裂。它们在 \(I_c,J_a,J_b\) 上与旧二阶构造的值一致，因为旧构造与规范之差仅在 \(p\) 分歧，而三个规范主元 \(T_i\) 在 \(p\) 处都是局部 \(p^2\) 次幂。式 (6) 应用于 \(Z_0\) 的中央值给出
\[
             \Phi_{Z_0,2}(I_c)
          \equiv -\frac e{4p^2}\log(U^e)
          \equiv -p\,c_0/(2a) \pmod{p^2}.
 \tag{10}
\]
这里 \(Q_\ell-1-\log Q_\ell\) 的赋值至少为 \(2r_\ell\)，除以 \(p^2\) 后，误差仍被 \(p^2\) 整除。[整数对数的深度与中央二阶值](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位)

- 若有 \(\ell\in S\) 满足 \(r_\ell=2,\ p\nmid v_\ell(U)\)，完整的 \(\Phi_{U,2}\) 没有模 \(p^3\) 提升。即使另许分歧素，也不能修复该原素的惯性。在同一组 \(S_m\) 或 \(S_v\) 中若出现这种素，则至少有两颗。原因是 \(\log(m^e)/p^2\)、\(\log(v^e)/p^2\) 均为 \(p\) 倍数，其中来自这些素的模 \(p\) 非零项必须相消。
- 若所有原素满足 (3) 的 \(j=3\)，完整的 \(\Phi_{U,2}\) 确有模 \(p^3\) 提升，但只要所有容许新增分歧的有理素满足 \(r_\ell\ge2\)，任何提升在 \(p\) 处都满足
  \[
       \boxed{\quad
       \Phi_3(\operatorname{rec}_\lambda\zeta)
          \equiv 2e p^2\,c_0/a
          \equiv-\frac{4p}{e}\Phi_{Z_0,2}(I_c)
                   \not\equiv0\pmod{p^3}.
       \quad}                                                   \tag{11}
  \]
  第一个等号由 (2)、(4)、(9) 得出。第二个由 (10) 得出。在这一分支，(7) 的二阶相位项全部消失，第三位仍有 (11) 的独立惯性限制。规范的提升恰在 \(\lambda^2\) 分歧，并以式 (11) 的一半读取 \(\lambda\) 的局部 Artin 元。

原中央和两侧非高支撑的有理素均为 \(1\bmod p^2\)，因此把这些整批支撑加入允许分歧的素集也不能消去 (11)。对不预设纯权重的提升，可先取 \(e_1\) 投影，仍保留同一个二阶字符及所规定有理支撑外的不分歧条件。

若允许辅助分歧，且原素容许第三层提升，一颗 \(r_q=1\) 的新有理素就足以修复 (11)，并能保留任意预先指定的有限批与原模数互素的理想的三个 Artin 位。选 \(q\equiv1+p\bmod p^2\)，且 \(q\equiv1\bmod L\)，其中 \(L\) 是这批理想下方的有理素之积，并令 \(q\notin S\)。由中国剩余定理和圆分扩张的 Chebotarev 定理可取这样的 \(q\)。其普通 Kummer 字符 \(\chi_q\) 在这批理想上为零，在 \(U_2\) 上也为零。后一项可由局部开根 \(w=q^{1/p}-1\) 验证。Newton 多边形在 \(K_\lambda\) 给 \(v_\lambda(w)=e/p\)，全分歧开根域内有 \(v(w)=e\)、\(v(\sigma w-w)=p\)。取 \(w^b\lambda^d\) 作均匀元，其中 \(be+dp=1\)，得到唯一跳跃 \(1\)，导子为 \(\lambda^2\)。由局部驯惯性及 (2)，\(\chi_q(\operatorname{rec}_\lambda\zeta)=e(q-1)/p\bmod p\ne0\)。因此加上唯一的 \(p^2 t\chi_q\) 能消去 (11)，并保留 \(\Phi_{U,2}\) 及这批原理想的已求值。若要求所有额外素仍满足 \(r_\ell\ge2\)，则式 (11) 证明无法修复。[Chebotarev，Milne 第 V 章定理 3.23](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173)

## 5. 两侧乘积给出同一个惯性坐标

记 \(\pi_{\mathrm t}\) 为 (1) 消去 \(\mu_p\) 后对有限驯部分的投影，括号 \([J]\) 表示一个理想的第 \(1\) 权重 Artin 元。在第 \(\ell\) 坐标，\(\operatorname{rec}_\lambda\zeta\) 由 (2) 读成 \((e/f_\ell)(Q_\ell-1)/p\)。另一方面，(5) 使 \(\kappa_{a,\ell}+\kappa_{b,\ell}=3e/2\) 对全部 \(\ell\) 成立。式 (6) 的相位项在乘 \(p\) 后都为零。因此有射线群关系
\[
 \boxed{\quad
   \pi_{\mathrm t}(\operatorname{rec}_\lambda\zeta)
       =\frac{2p}{3}\,\pi_{\mathrm t}([J_a]+[J_b]).
 \quad}                                                        \tag{12}
\]
若 \(S\ne\varnothing\)，侧理想乘积在有限驯部分的阶恰为 \(p^2\)。进一步要求 \(p\) 不分歧，就是商去 \(p\) 处的自由格及 (12) 的阶 \(p\) 直线，此时侧乘积的阶恰为 \(p\)。当 \(S_m,S_v\) 均非空时，在此商群中，三条理想生成 \(\mathbb Z/p^2\oplus\mathbb Z/p\)，若第 3 节的相位差在任一组上非常数，则多一个 \(\mathbb Z/p\) 直和项。这是因为 (12) 杀掉的是 \(J_a,J_b\) 所生成自由模 \(p^2\) 平面中的 \(p([J_a]+[J_b])\)，与第三条的额外坐标独立。

若原素都容许在深度四升第三层，\(\Phi_{U,2}\) 的二阶相位项消失。式 (6) 直接给
\[
      \Phi_{U,2}(J_aJ_b)
          \equiv\frac{3}{2p^2}\log(U^e)
          \equiv-\frac6e\,\Phi_{Z_0,2}(I_c)
                                             \pmod{p^2}.
 \tag{13}
\]
该侧乘积的值恰有 \(p\) 进赋值一。若在原模数上取得 \(p\) 不分歧的三阶提升，则侧乘积阶为 \(p\)，它的模 \(p^3\) 值必为 \(p^2\) 的倍数。这就从两个原侧理想重得 (11) 的障碍。

对规范的三阶提升，(11) 的局部分歧也保留在每个圆分层 \(L_k=\mathbb Q(\xi_k)\)，其中 \(\xi_{k+1}^p=\xi_k,\ \xi_1=\zeta\)。局部范数把 \(\xi_k\) 送到 \(\zeta\)，所以限制后的字符在 \(\xi_k\) 上仍取 (11)。同时相邻层的范数把第二主单位层送进第二主单位层。具体地，设 \(\varpi=\xi_{k+1}-1\)。任一相对共轭使 \(\varpi\) 的改变量有赋值至少 \(p^k\)。若 \(u\equiv1\bmod\varpi^2\)，把 \(u\) 用固定的 Teichmüller 剩余代表作 \(\varpi\) 级数，各共轭的改变量深至 \(p^k+1\)。于是 \(Nu\equiv u^p\equiv1\bmod\varpi^{p+1}\)。范数在下层，其上层赋值是 \(p\) 的倍数，故达到 \(2p\)。由局部 Artin 的范数相容，各层的限制字符仍恰有导子指数 \(2\)。

还可明确区分保留完整的二阶字符与保留三个二阶 Artin 值。假如 \(n/p^4\) 有一颗有理素 \(q\) 满足 \(r_q=2\)，则该法允许一项在原有理数支撑以外的修正。的确，\(c\equiv a+b\equiv0\bmod q\)，所以 \(\beta_t\equiv a\)，两侧线性因子也分别约化到有理常数。于是三个 \(T_i^p\) 均约化为 \(1\)，各 \(T_i\) 的驯坐标属于阶 \(p\) 的子群。由整体互反，支撑只取 \(q\) 的规范二阶字符 \(\Phi_q\) 在 \(I_c,J_a,J_b\) 上的值均被 \(p\) 整除，且 \(\Phi_q(\operatorname{rec}_\lambda\zeta)\) 恰有赋值一。若原三阶提升存在，加上适当的 \(p t\Phi_q\bmod p^3\) 可以使 \(p\) 分裂，三个原理想的二阶值全保留。此时完整二阶字符增加了在 \(q\) 处分歧的 \(p t\chi_q\)。这说明以三个二阶值替代完整字符，会丢掉式 (11) 所用的一项惯性约束。

以上的提升障碍也延伸到 \(h>4\)。式 (9) 的一般形式是 \(\log(U^e)\equiv 2e p^{h-1}(c/p^h)/a\bmod p^h\)。只要 \(r_\ell+v_p(w_\ell)\ge h-2\) 在原支持成立，规范的 \(\Phi_{U,h-2}\) 在 \(p\) 处分裂。升下一层时，若有原素恰达 \(h-2\)，它直接阻断提升。若原素均达到 \(h-1\)，则所有只在 \(r_\ell\ge2\) 的新素允许分歧的提升，在 \(p\) 处的单位根值恰为
\[
      \frac{\log(U^e)}p
           \equiv-\frac{4p}{e}\,\Phi_{Z_0,h-2}(I_c)
                 \not\equiv0\pmod{p^{h-1}}.
 \tag{14}
\]
这里 (6) 用 \(r_\ell+v_p(w_\ell)\ge h-2\) 保证中央对数在除掉 \(p^2\) 后仍准确。权重一射线群与整数对数的计算在所有这些深度都保留原素和原重数。

## 6. 复算及全局缺口

[有限复算](verify_common_tame_ray.py)覆盖 \(p=5,7,11,13\)，核验 3,888 项有限域坐标及选支变化、972 项保留低层字符的提升、364 个相位秩样例和 108 项深度比较。其中底域剩余次数包括 1 与 2。有限计算用于复核局部公式及线性代数。射线群、三组实际支撑和提升条件的论证见正文。

式 (11)–(13) 将同一个非零值写为中央二阶读值、两侧乘积读值及第三层局部惯性。要排除一般深度四，还需由费马整数关系独立强迫一个与这些式子不相容的性质。例如在原素都容许提升的分支，可寻找一个只在 \(r_\ell\ge2\) 的额外素处分歧且在 \(p\) 处分裂的第三层构造。第 4 节的辅助素修复表明，允许一般的新增分歧后，目标理想的有限批 Artin 值本身不能强迫这一矛盾。一般深度四和完整费马证明仍待闭合。
