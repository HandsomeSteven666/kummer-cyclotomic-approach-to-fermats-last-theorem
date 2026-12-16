# 两个侧扩张的公共根域及其在 \(c\) 支撑上的值

在 \(3\le h=v_p(c)<p\)、\(a,b,c\) 均非有理 \(p\) 次幂时，两个侧半直积扩张的交域恰为 \(K((\zeta c)^{1/p})\)，在此公共底域上它们的合成是 \((\mathbb Z/p^2)^2\) 扩张。两条循环字符在保留原重数和相位的 \(c\) 非高根理想上有同一个中心值。该值在 \(h=3\) 时必非零。完整的 \(c\) 根主理想则在两条字符上都取零。

## 1. 共同的循环底域

沿用 \(K=\mathbb Q(\zeta_p)\)、\(\zeta=\zeta_p\)，以及 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b),\ R=|c/n|\)。令 \(D=a,b\)，以 \(F\) 指另一单位坐标，\(M_a=m,\ M_b=v\)。用上一稿 \(L_D'=K(Z_D)\)、\(Z_D^p=-D/(\zeta c)\) 及 \(H_D/L_D'\) 的 \(p^2\) 次字符 \(\Xi_D^\circ\)。它模 \(p\) 为 \(D^{-1}\) 的 Kummer 字符，在 \(p\) 分裂，且在 \(L_D'\) 上仅在 \(D\) 的支撑允许分歧。低深度 \(h=3\) 自动满足三坐标非有理 \(p\) 次幂的条件。[侧半直积扩张](SECOND_CASE_SIDE_RATIO_CLASS_MODULE.md#7-在-p-分裂的半直积扩张)

在 \(H_D/K\) 中取惯性生成元 \(s_D\) 使 \(s_D Z_D=\zeta Z_D\)，取 \(t_D\) 固定 \(L_D'\) 且 \(\Xi_D^\circ(t_D)=1\)。则 \(s_D^p=1\)，且
\[
  s_D^{-1}t_Ds_D=t_D^{1+p},\qquad
  E_D=H_D^{[\operatorname{Gal}(H_D/K),\operatorname{Gal}(H_D/K)]}
      =K\bigl(D^{1/p},(\zeta c)^{1/p}\bigr).
 \tag{1}
\]
前式使用上一稿式 (16) 的共轭约定。对后式，交换子群由 \(t_D^p\) 生成，\(D^{1/p}/(-Z_D)\) 是 \(\zeta c\) 的根。根 \(D^{1/p}\) 在 \(p\) 的完备域 \(K_\lambda\) 中可取，故 \(s_D\) 固定它。\(t_D\) 则把它乘以 \(\zeta^{-1}\)。于是两生成元都把 \(\gamma=(\zeta c)^{1/p}\) 乘以 \(\zeta^{-1}\)。

令 \(C=K(\gamma)\)。\(u_D=s_D^{-1}t_D\) 固定 \(C\)，且 \(u_D^p=t_D^p\)，因为群的交换子阶为 \(p\)，而 \(p\mid\binom p2\)。所以 \(\operatorname{Gal}(H_D/C)\) 由 \(u_D\) 生成且阶 \(p^2\)。定义 \(\psi_D(u_D)=1\) 于 \(\mathbb Z/p^2\)。于是 \(\psi_D\bmod p=\chi_{D^{-1}}\)，并且 \(\psi_D\) 在中心子群上的坐标与 \(\Xi_D^\circ\) 相同。

由三坐标两两互素且都非 \(p\) 次幂，\([a],[b],[\zeta c]\) 在 \(K^\times/K^{\times p}\) 独立，可逐个在支撑素取赋值。因此 \(E_a\cap E_b=C\) 且 \(E_a\ne E_b\)。阶 \(p^3\) 的这类群的中心与交换子群都是同一个阶 \(p\) 子群。任一非平凡正规子群都与中心非平凡相交，由共轭作用的轨道计数可知。因此任何真商都是阿贝尔群。\(H_a\ne H_b\)，其交域必须包含在二者的最大阿贝尔子域中，故
\[
  H_a\cap H_b=C,\qquad
  \operatorname{Gal}(H_aH_b/C)\cong C_{p^2}^2 .
 \tag{2}
\]
两边用 \((s_a^{-1},s_b^{-1})\) 配对，得到 \(C/K\) 的一个阶 \(p\) 提升，其对两个分量的共轭指数均为 \(1+p\)。因此合成域在 \(K\) 上的群为 \(C_{p^2}^2\rtimes C_p\)，中心为 \(pC_{p^2}^2\)。

## 2. 共同底域上的分歧

在 \(\ell\mid c\) 的 \(K\) 完备域，\(D\) 局部可开 \(p\) 次根。对 \(\ell\ne p\) 由 \(D\equiv M_D^p\bmod\ell\) 与 Hensel 引理，对 \(p\) 用局部整数幂。故 \(L_D'\) 与 \(C\) 在该处有相同的局部根域。由于 \(H_D/L_D'\) 在 \(c\) 的 \(p\) 外支撑上不分歧，在 \(p\) 完全分裂，\(H_D/C\) 保持这两条性质。远离 \(pDc\) 时，底层 Kummer 根式是单位，整条扩张不分歧。

在 \(\ell\mid D\)，\(c\equiv M_D^p\bmod\ell\) 且 \(\zeta\) 是 \(K\) 剩余域的 \(p\) 次幂，后者来自 Furtwängler 同余，故 \(C/K\) 分裂。于是 \(\psi_D\) 在 \(C\) 上仅在 \(D\) 的支撑允许分歧。若 \(p\nmid v_\ell D\)，局部 \(L_D'/K\) 为完全分歧 \(p\) 次。该处 \(\xi^p=\zeta\) 已在底部完备域有根，且上一稿修正后的根式 \(D^{-1}Q_X^p\) 在 \(L_D'\) 上赋值 \(-p v_\ell D\)，因为 \(X\) 为零相位而 \(Q_X\) 是单位。因此 \(H_D/C\) 在该处的惯性群为循环 \(p^2\) 次。在 \(h=3\) 时，[第三圆分数字判据](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)给出这种惯性确实出现在两个侧余因子中未在第三圆分层分裂的素上。

## 3. \(c\) 非高根理想的两个中心值

令 \((\beta)=I_c^p\)，\(\beta=(a+\zeta b)/(1-\zeta)\)，带原重数的 \(I_c\) 满足 \(N I_c=R\)。在 \(C\) 中取整理想 \(\mathcal I\) 由
\[
               \mathcal I^p=I_cO_C,\qquad N_{C/K}\mathcal I=I_c
 \tag{3}
\]
规定。它存在，因为若 \(w_\ell=v_\ell R\) 非 \(p\) 倍，则 \(\gamma^p=\zeta c\) 在 \(\ell\) 处全分歧；若 \(w_\ell\) 是 \(p\) 倍，则延拓后的重数自然可除以 \(p\)。范数式由 \(N(I_cO_C)=I_c^p\) 及理想群无挠得出。

在每颗 \(I_c\) 支撑素 \(\mathfrak q\)，\(\zeta\equiv-a/b\) 且 \(\ell\equiv1\bmod p^2\)。此处 \(K(\xi)/K\) 分裂，\(L_D'\) 与 \(C\) 的完备域相同。在 \(\Xi_D^\circ\) 的 \(p^2\) 次 Kummer 根式 \(D^{-1}Q_X^p\) 中，\(Q_X\) 在 \(c\) 的支撑处本身是局部 \(p\) 次幂。因为 \(X\) 有极点，\(Q_X=(-X)^{-pe/2}(1-X^{-1})^{-D_\tau}\)，其中 \(e=p-1\)，后因子是 \(p\) 外深单位，故可开根。又 \(D^{1/p}\) 可取剩余 \(M_D\)；相位差被 \(\ell\equiv1\bmod p^2\) 消去。所以 \(C\) 的上方素 \(\mathfrak P\) 逐素给出
\[
 \psi_D(\mathfrak P)/p
      =-f(\mathfrak P/\mathfrak q)\,\Psi_{\mathfrak q}(M_D)\pmod p.
 \tag{4}
\]
此处 Frobenius 是中心元素，\(\Xi_D^\circ\) 与 \(\psi_D\) 的中心坐标相同。对 (3) 保留重数，(4) 求和给 \(\psi_D(\mathcal I)/p=-\Psi_{I_c}(M_D)\)。

由权重一的有理字符对 \(m\mid b\)、\(v\mid a\) 的读值，
\[
 \Psi_{I_c}(m)=-\frac e2\,\kappa_3(m),\qquad
 \Psi_{I_c}(v)=\frac e2\,\kappa_3(v).
\]
已知 \(a,b\) 是局部 \(p^3\) 次幂，且 \(\kappa_3(m)+\kappa_3(v)=0\)，故
\[
 \boxed{\psi_a(\mathcal I)/p=\psi_b(\mathcal I)/p
          =\frac e2\,\kappa_3(m)
          \equiv\frac e2\,\frac{c/p^3}{a}\pmod p .}
 \tag{5}
\]
其中最后一步用 \(m^p=a+c\)。因此 \(h=3\) 时两条中心值的公共坐标非零。也可以直接比较两条 (4)，因为 \((-m/v)^p=\zeta\) 于该支撑，差值恰为 \(-\kappa_3(R)\)，已由有理互反消去。[高一位的整数同余](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

## 4. 完整根主理想的对照

对 \(\gamma\in C^\times\) 应用 \(\psi_D\) 的全局互反。在 \(D\) 的支撑之外，只有 \(c\) 与 \(p\) 处可能有项，且 \(p\) 处取零。在 \(\ell\mid D\) 的每个 \(K\) 素 \(\mathfrak q\)，\(C/K\) 分裂，可令一分支的 \(\gamma\) 等于当地 \(\gamma_0\equiv\xi M_D\bmod\mathfrak q\)。其它分支的相位为 \(\zeta^i\)，字符的共轭乘 \(1\pm pi\)。故该 \(\mathfrak q\) 上全部分支的局部值之和为 \(p\) 倍一个分支的值模 \(p^2\)。核对时，\(\psi_D(\zeta)\) 为 \(p\) 的倍数，且 \(\sum_{i=0}^{p-1} i\equiv0\bmod p\)，所以相位项与共轭线性项都消失。该和除以 \(p\) 是 \(\chi_{D^{-1}}\) 在 \(\gamma_0\) 上的单位值，即
\[
 v_\ell(D)\bigl(\Psi_{\mathfrak q}(\xi)+\Psi_{\mathfrak q}(M_D)\bigr) .
\]
在每个 \(\ell\) 的全部 \(K\) 上方素求和，\(M_D\) 的符号消去，因为它是有理单位且 \(\mu_p\) 带非平凡 Galois 作用。若 \(f_\ell=\operatorname{ord}_{\mathbb F_p^\times}(\ell)\)，则 \(\xi\) 的值为 \((\ell^{f_\ell}-1)/p^2\bmod p\)，故其总和为 \(e\kappa_3(\ell)\)。最终所有 \(D\) 的局部项之和除以 \(p\) 等于 \(e\kappa_3(D)=0\)。由全局互反
\[
                     \psi_D((\gamma)_{p'})=0 .
 \tag{6}
\]
式 (5) 与 (6) 之差表明，在 \(h=3\) 时完整 \(c\) 支撑的其余相位恰好补偿原指定相位的非零值。还需证明一个利用原整数因式分解的额外整体关系，才能迫使 (5) 的公共值为零。

本页的群与交域由 (1)–(2) 推导，分歧与读值使用 Kummer 理论及局部和全局互反。没有使用高阶三重符号的额外对称性。[类域论基础](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

在上述九个小素指数上以 120,420 组生成元坐标核对半直积作用与 \(u_D^p=t_D^p\) 的乘法公式，并在有限域复核了 (4) 差的符号。指数范围不由这些复算限定。
