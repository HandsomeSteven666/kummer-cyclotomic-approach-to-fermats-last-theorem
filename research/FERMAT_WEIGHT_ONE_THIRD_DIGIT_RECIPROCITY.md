# 权重一互反与三组线性幂的再提升

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 为假想本原非零整数解。本页从三个线性整数幂的根，在原非高余因子上构造有理循环字符的互反式。

- 在第一情形，三个线性和的整数 \(p\) 次根在 \(\mathbb Q_p\) 都是 \(p^2\) 次幂，三个原坐标都是局部 \(p^3\) 次幂，三个 Teichmüller 提升的和模 \(p^5\) 为零。
- 在第二情形，若 \(p\mid c\)，记 \(p(a+b)=n^p\)、\(R=|c/n|\)、\(m^p=a+c\)、\(v^p=b+c\)。则 \(R\equiv1\bmod p^3\)，且 \(a,b\in\mathbb Q_p^{\times p^3}\)、\(mv\in\mathbb Q_p^{\times p^2}\)。在 \(v_p(c)=3\) 时，两组侧余因子各必须有一个 \(\ell\not\equiv1\bmod p^3\) 且重数非 \(p\) 倍的素因子。

两条结论使用同一 Artin 公式。全称推导只依赖整数分解、圆分域性质、Kummer 理论及局部与全局互反。

## 1. 任意层的权重一开根

记 \(K=\mathbb Q(\zeta)\)、\(\zeta=\zeta_p\)、\(\lambda=1-\zeta\)、\(e=p-1\)。用 \(\sigma_i\zeta=\zeta^i\) 和 Teichmüller 字符 \(\omega\) 写权重一幂等元 \(e_1=e^{-1}\sum_i\omega(i)^{-1}\sigma_i\)。局部记 \(U_d=1+\lambda^d O_{K_\lambda}\)。

**引理。** 假定 \(\rho\in K^\times\cap U_2\)，且各有限素处的赋值均为 \(p^j\) 倍，\(j\ge1\)。取 \(E\in\mathbb Z[\operatorname{Gal}(K/\mathbb Q)]\) 代表 \(e_1\bmod p^{j+1}\)。则可取 \(T\in K^\times\cap U_2\) 使 \(T^{p^j}=\rho^E\)。\(T\) 的模 \(p\) Kummer 类有权重一，故开根扩张来自有理数域上的循环字符 \(\chi:\operatorname{Gal}(\overline{\mathbb Q}/\mathbb Q)\to\mathbb F_p\)。该字符在 \(p\) 不分歧。

先说明一个局部事实。\(U_2\) 经对数识别为 \(\lambda^2O_{K_\lambda}\)。这个加法格的第 \(1\) 权重分量若非零，赋值必为 \(1\bmod e\)，因为 \(\sigma_i\lambda\equiv i\lambda\bmod\lambda^2\)。因此该分量已在 \(\lambda^p O_{K_\lambda}\) 中。一个由 \(U_2\) 表示的模 \(p\) 权重一根式，便可由 \(U_p\) 表示。对 \(H\in U_p\)，多项式 \(((1+\lambda X)^p-H)/\lambda^p\) 约化为 \(X^p-X-\alpha\)，因 \(p/\lambda^e\equiv-1\bmod\lambda\)。它可分，故 \(H\) 在某个不分歧扩张中可开根。

令 \(S_0=\rho^E\)。若已取得 \(S_i\in U_2\) 且 \(S_i^{p^i}=\rho^E\)，用 \(w_t\) 代表 \(\omega(t)\bmod p^{j+1}\)，写 \(\sigma_tE-w_tE=p^{j+1}B_t\)。那么
\[
 \frac{\sigma_tS_i}{S_i^{w_t}\rho^{p^{j+1-i}B_t}}
       \in \mu_{p^i}(K)\cap U_2=\{1\}.
\]
故 \([S_i]\) 有权重一，当地也在不分歧根式中。若 \(i<j\)，其余素处赋值均为 \(p\) 的倍数，所以它在全局也处处不分歧。权重一的不分歧 Kummer 根式与普通类群模 \(p\) 的权重零配对，而权重零类群为零。事实上，全共轭理想之积是有理范数的延拓，故在不变 \(p\) 类上乘 \(e\) 为零。于是 \(S_i\) 是全局 \(p\) 次幂。其根在 \(\lambda\) 属于 \(U_1\)，用 \(\mu_p\) 唯一消掉第一层相位可取到 \(U_2\)。这给 \(S_{i+1}\)，到 \(i=j\) 取 \(T=S_j\)。根式和 \(\mu_p\) 的权重相同，故 \(\operatorname{Gal}(K/\mathbb Q)\) 对相对循环群的共轭作用平凡。将生成元的提升调为阶 \(e\)，即可下降到有理循环字符。在 \(p\) 上的基变换次数 \(e\) 与 \(p\) 互素，故其不分歧性也下降。[局部及全局 Artin 与 Kummer 对偶](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 同一个字符的两种读值

记
\[
 \kappa_{j+2}(x)=\frac{x^e-1}{e p^{j+1}}\pmod p
 \quad\left(x\in\mathbb Q_p^\times,\ x^e\equiv1\bmod p^{j+1}\right).
 \tag{1}
\]
它对乘法可加。若 \(\ell\ne p\) 上所有 \(\sigma_i\rho\) 都是单位并约化为 \(\pm\zeta^{id}\)，其中 \(d\ne0\bmod p\)，则
\[
 \ell^{f_\ell}\equiv1\bmod p^{j+1},\qquad
          \chi(\ell)=d\,\kappa_{j+2}(\ell),\qquad
 f_\ell=\operatorname{ord}_{\mathbb F_p^\times}(\ell).
 \tag{2}
\]
因为 \(\sum iE_i\equiv1\bmod p\)，\(T^{p^j}\) 的约化给出阶 \(p\) 的单位根为 \(p^j\) 次剩余。算术 Frobenius 在 \(\sqrt[p]T\) 上读出 \(T^{(\ell^{f_\ell}-1)/p}\)，于是 \(f_\ell\chi(\ell)=d(\ell^{f_\ell}-1)/p^{j+1}\bmod p\)。将指数由 \(f_\ell\) 换成 \(e\) 即得 (2)。负号在幂指示中消失，因为 \(p\) 为奇数。

下面的 \(\rho\) 都由圆分非高因子与共轭的商构成，可能另乘单位根。其分歧只可能在一个有理余因子 \(W\) 的支撑上。记 \(w_\ell=v_\ell W\)，在每个 \(\ell\mid W\) 选唯一的 \(K\) 素 \(\mathfrak q_\ell\) 使原分子在标签 \(\zeta\) 消失。支撑素均满足 \(\ell\equiv1\bmod p^2\)。\(\rho\) 的共轭在这颗素上只有第 \(1,-1\) 个有赋值，分别是 \(p w_\ell,-p w_\ell\)，故
\[
 v_{\mathfrak q_\ell}(T)\equiv\frac2e\,\frac{w_\ell}{p^{j-1}}\pmod p.
\]
写 \(I\) 为这些 \(\mathfrak q_\ell\) 带 \(w_\ell\) 的整理想，\(\Psi\) 为算术 Frobenius 约定的加法 \(p\) 次剩余符号。对与 \(W\) 互素的有理 \(p\) 单位 \(x\)，有
\[
 \boxed{\chi((x))=\frac2e\,\Psi_{I^{1/p^{j-1}}}(x).}
 \tag{3}
\]
这里 \(\chi\) 左侧是在远离导子的有理理想上取加法 Artin 值。符号可直接核对。局部互反将均匀化元在不分歧根式上送到算术 Frobenius。交换 Hilbert 符号的两项会取逆，因此对单位 \(x\) 在 \(T\) 根式上的局部项是 \(-v_{\mathfrak q_\ell}(T)\Psi_{\mathfrak q_\ell}(x)\)。主元全局 Artin 为零，移至另一侧即得 (3) 的正号。\(p\) 处在单位上取零。

## 3. 第一情形的三个加权等式

假定 \(p\nmid abc\)。原坐标两两互素，并且 \(a+b,a+c,b+c\) 都与 \(p\) 互素，因其模 \(p\) 等于另一坐标的负值。取带符号整数根
\[
      M_a^p=b+c,\quad M_b^p=a+c,\quad M_c^p=a+b,\qquad
      W_D=|D/M_D|\quad(D=a,b,c).
\]
这些分解来自 \(p\) 外线性因子与余因子的互素，且 \(M_D\mid D\)。当 \(\ell\mid W_c\) 时，\(-a/b\) 在 \(\mathbb F_\ell\) 有阶 \(p\)，并等于 \((-M_b/M_a)^p\)。所以 \(\ell\equiv1\bmod p^2\)，可在 \(K\) 取 \(\zeta\equiv-a/b\) 的唯一素。余因子根理想 \(I_c\) 在其上的重数为 \(w_\ell=v_\ell W_c\)，等式 \((a+\zeta b)=I_c^p\) 来自各相位互素及 \((a^p+b^p)/(a+b)=W_c^p\)。其他两组通过循环重排取得。

令 \(r\equiv b/(a+b)\bmod p\)，并取
\[
    \rho_c=\zeta^{-2r}\frac{a+\zeta b}{a+\zeta^{-1}b}.
\]
一阶展开给 \(\rho_c\equiv1\bmod\lambda^2\)，因为未修正商是 \(1-2r\lambda\bmod\lambda^2\)。现取任意 \(j\ge1\)，假定三个 \(W_D\) 都是整数 \(p^{j-1}\) 次幂。于是三组 \(\rho_D\) 的全局有限赋值皆为 \(p^j\) 倍。用第 1 节构造其有理循环字符 \(\chi_D\)。在 \(\ell\mid a\) 和 \(\ell\mid b\) 时，(2) 的 \(d\) 分别是 \(2(1-r),-2r\)，二者非零。循环使用 (2) 得原三坐标的各素因子均满足 \(\ell^e\equiv1\bmod p^{j+1}\)。

因此 \(M_a,M_b,M_c\in\mathbb Q_p^{\times p^j}\)，三线性和都是局部 \(p^{j+1}\) 次幂。记 \(S=a+b+c\)、\(\Omega=\omega(a)+\omega(b)+\omega(c)\)。模 \(p^{j+2}\) 有 \(a\equiv S+\omega(a)\) 及两个循环同余，且 \(2S\equiv-\Omega\)。从 \(\Omega\equiv0\bmod p\) 起，若 \(\Omega\equiv0\bmod p^k\)、\(k\le j+2\)，则三个坐标同余其 Teichmüller 提升模 \(p^k\)，代回费马式给 \(\Omega\equiv0\bmod p^{k+1}\)。从而 \(a,b,c\in\mathbb Q_p^{\times p^{j+1}}\)。

写 \(K_D=\kappa_{j+2}(M_D)\)，故 \(\kappa_{j+2}(W_D)=-K_D\)。在 \(I_c\) 的支撑上，\(u=-M_b/M_a\) 满足 \(u^p=\zeta\) 于剩余域。设 \(W_c=V_c^{p^{j-1}}\)，其中 \(V_c\equiv1\bmod p^2\)。因此
\[
 \Psi_{I_c^{1/p^{j-1}}}(u)=\kappa_3(V_c)=\kappa_{j+2}(W_c)=-K_c.
\]
另一方面，用 (2) 在 \(M_b\mid b\) 及 \(M_a\mid a\) 的素因子上读出
\[
     \chi_c((u))=-2r K_b-2(1-r)K_a .
\]
与 (3) 比较并用 \(e\equiv-1\bmod p,\ a+b\equiv-c\bmod p\)，得
\[
                       cK_c=aK_a+bK_b .
 \tag{4}
\]
循环三次，三个加权未知数各等于另外两个之和，故全为零，因为 \(p\) 为奇数。由此三个 \(M_D\) 是局部 \(p^{j+1}\) 次幂。再做一次上面的 Teichmüller 归纳，得到
\[
       a,b,c\in\mathbb Q_p^{\times p^{j+2}},
           \qquad \Omega\equiv0\pmod{p^{j+4}} .
 \tag{5}
\]
取 \(j=1\) 无需余因子的额外幂假设，直接得到第一情形的第五位。此前的第四位来自线性幂本身。此处再用每个线性根比值在另一实际余因子上的高阶剩余。[此前的第四位及其精度边界](FIRST_CASE_FOURTH_TEICH_LIFT.md)

## 4. 第二情形的非高余因子比较

取 \(p\mid c\)，沿用 \(h=v_p(c)\ge3\)、\(s=a+b\)、\(n^p=ps\)、\(m^p=a+c,\ v^p=b+c\)。\(m\mid b,\ v\mid a\)，且 \(R=|c/n|\) 的各素因子 \(\ell\equiv1\bmod p^2\)。有 \(-c=nR\)，因为 \(a^p+b^p\) 与 \(s\) 同号，且
\[
 \beta=\frac{a+\zeta b}{1-\zeta},\qquad
 (\beta)=I_c^p,\qquad N_{K/\mathbb Q}I_c=R .
\]
原重数 \(w_\ell=v_\ell R=v_\ell c\)。\(s\) 有 \(p\) 进赋值 \(ph-1\)，所以 \(\rho_c=\beta/\bar\beta\) 在 \(\lambda\) 属于 \(U_2\)。[整数输入及原支撑](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

若 \(R=R_0^{p^{j-1}}\)，用第 1 节构造 \(\chi_c\)。由于
\[
 \rho_c=-\zeta^{-1}\frac{a+\zeta b}{a+\zeta^{-1}b},
\]
在 \(\ell\mid a\) 时 (2) 中 \(d=1\)，在 \(\ell\mid b\) 时 \(d=-1\)。所以 \(m,v\) 是局部 \(p^j\) 次幂。对 \(a,b\) 用 (3)，因它们在支撑上分别是 \(m^p,v^p\) 的剩余，\(\chi_c((a))=\chi_c((b))=0\)，故 \(a,b\) 都是局部 \(p^{j+1}\) 次幂。\(c=m^p-a\) 的两项模 \(p\) 同余，得 \(h\ge j+2\)。

再对 \(u=-m/v\) 用 (2)–(3)。在 \(I_c\) 的每颗素上 \(u^p=\zeta\) 于剩余域，故
\[
 -\kappa_{j+2}(mv)=\chi_c((u))=\frac2e\,\kappa_3(R_0).
 \tag{6}
\]
这里 \(\kappa_3(R_0)=\kappa_{j+2}(R)\)。另从整数分解有 \(R^p=(a^p+b^p)/(ps)\)。因 \(b=s-a\)，\(v_p(s)=ph-1\) 及 \(h\ge j+2\)，二项式展开给 \(R^p\equiv a^e\equiv b^e\bmod p^{j+3}\)。又
\[
 (mv)^p=ab+c(s+c)\equiv ab\pmod{p^{j+3}} .
\]
取第 \(e\) 次幂，得 \(((mv)^e)^p\equiv (R^2)^p\bmod p^{j+3}\)。因 \((mv)^e,R^2\in1+p^{j+1}\mathbb Z_p\)，LTE 给 \((mv)^e\equiv R^2\bmod p^{j+2}\)，所以
\[
 \kappa_{j+2}(mv)=\frac2e\,\kappa_3(R_0).
 \tag{7}
\]
比较 (6)–(7) 给 \(4\kappa_3(R_0)=0\bmod p\)。于是
\[
 \boxed{R_0\equiv1\bmod p^3,\quad R\equiv1\bmod p^{j+2},\quad
        a,b\in\mathbb Q_p^{\times p^{j+2}},\quad
        mv\in\mathbb Q_p^{\times p^{j+1}}.}
 \tag{8}
\]
取 \(j=1\) 时无额外整数幂条件。此时 \(R\equiv1\bmod p^3\) 还说明，若 \(R\) 有重数非 \(p\) 倍且不为 \(1\bmod p^3\) 的素因子，则这样的素因子至少有两个。若 \(h=3\)，对 \(D=a,b\) 有 \(v_p((D+c)^e-1)=3\)，因 \(D^e\equiv1\bmod p^4\) 且 \(v_p(c)=3\)。按侧余因子的旧记号 \(M_D^p=D+c,\ -F=M_D W_D\)，得
\[
 \kappa_3(M_D)=\frac{c/p^3}{D}\ne0,\qquad
 \kappa_3(W_D)=-\kappa_3(M_D),\qquad v_p(W_D-1)=2 .
 \tag{9}
\]
这里 \(W_D\) 的每个素因子都是 \(1\bmod p^2\)。故每侧至少有一个素因子同时满足 \(\ell\not\equiv1\bmod p^3\) 和 \(p\nmid v_\ell(W_D)\)。在这个深度，\(mv\) 能开局部 \(p^2\) 次根，而两个因子各有非零的第三圆分数字。

## 5. 侧余因子上的有理 \(p^2\) 次提升

沿用第二情形的侧记号 \(M_D,M_F,W_D,J_D\)。在 \(\ell\mid W_D\) 的指定素上，有
\[
       c\equiv M_F^p,\qquad D\equiv-\zeta M_F^p,\qquad
       \left(\frac{n}{-M_F}\right)^p\equiv p\zeta .
\]
因为 \(\ell\equiv1\bmod p^2\)，这说明 \(D,p\) 都在该处有剩余 \(p\) 次根。令 \(\xi^p=\zeta,\ \pi^p=p\)，取一次分支定义带原重数的符号。根相位的歧义无贡献。

原侧字符 \(\chi_D\) 对 \(R\) 取零，因为在 \(\ell\mid R\)，侧比值 \((D+\zeta c)/(D+\zeta^{-1}c)\equiv1\)，其投影根的剩余是单位根且是 \(p\) 次幂。对 \(R\) 用 (3) 的 \(j=1\) 层，得 \(\Psi_{J_D}(R)=0\)。又 \(c=-nR\) 且 \(c\equiv M_F^p\) 在该支撑，故 \(\Psi_{J_D}(n)=0\)。有 \(\Psi_{J_D}(M_F)=e\kappa_3(M_F)\)，因为 \(M_F\mid D\)。由 \(-F=M_D W_D\) 得 \(\kappa_3(W_D)=-\kappa_3(M_D)\)。于是
\[
 \begin{split}
  \Psi_{J_D}\bigl(D^{1/p}\bigr)
      &=e\kappa_3(M_F)+\kappa_3(W_D)=0,\\
  \Psi_{J_D}\bigl(p^{1/p}\bigr)
      &=-e\kappa_3(M_F)-\kappa_3(W_D)=0 .
 \end{split}
 \tag{10}
\]
这里用 (8) 的 \(\kappa_3(M_D)+\kappa_3(M_F)=0\)。符号表示在相应开根域的次数一分支读值。

由于 \(\ell\mid W_D\) 都为 \(1\bmod p^2\)，\(\chi_D\) 可提升为有理模 \(p^2\) 字符，分歧限制在原导子的素因子上。用有理射线群 \((\mathbb Z/\prod_{\ell}\ell\mathbb Z)^\times\) 的局部循环因子逐个取提升即可。任一这种提升在 \(D\) 与 \(p\) 的理想上都取零。确实二者在导子的每个局部单位群都是 \(p\) 次方，故二阶理想值除以 \(p\) 就是 (3) 对相应局部根的带权值，已由 (10) 消去。在 \(h=3\) 时 \(\chi_D\) 非平凡，所得次数 \(p^2\) 的循环域因此在 \(p\) 完全分裂。

## 6. 剩余问题

第一情形的第五位仍需和真实全局整数条件结合。当 \(p\equiv1\bmod3\)，若 \(\epsilon\in\mathbb Q_p\) 是阶三单位根，\((1,\epsilon,\epsilon^2)\) 是局部模型。三坐标的 \(p\) 次幂等于各自，任意两个坐标之和为第三个的负值，因而所有局部幂层都相容。第二情形中 (9) 给出了最低深度的逐侧非零值。还须取得一条全局关系，使两组侧根的数字相等，从而排除此深度并处理一般第二情形。本页未调用完整费马定理。

对 \(p=5,7,11,13,17,19,23,29,31\)，核对了 8,694 项第一情形的加权系数与行方向、16,740 个第二情形的本地幂输入，以及 81 个最低深度的精确同余。另在六个有限域复算 4,710 个 \(\zeta,u\) 的相位及上层读值。有限输入验证 (4)、(7)、(9) 与 \(u^p=\zeta\) 的剩余数字，全部整数范围的推导由正文互反完成。
