# 原中央余因子在逐层原始圆分因子上的独立读数

取素数 \(p\ge7\)，设本原第二情形点的中央比为 \(x=X/Y>0\)，用正互素整数表示。记 \(d=v_p(x-1)=2v_p(c)-2\)，\(e=p-1\)，\(P=\Phi_p(X,Y)/p=B^2W>1\)。在 \(q\mid P\) 的实际标记 \(x\bmod q\) 上，记
\[
 z^{(q-1)/p}=x^{\lambda_q(z)}\pmod q,\quad
 t=\min_{q\mid P}v_p(v_q(P)),\quad \chi_Q=\sum_{q\mid P}p^{-t}v_q(P)\lambda_q .
\]
即使 \(\chi_Q(z)=0\)，逐颗 \(\lambda_q(z)\) 仍可能非零。以下定理给出这些单独读数在同一原点上强制的素因子。证明不假定首次下降成立。除涉及 \(a,b,c,n\) 的断言外，只须 \(p\nmid XY,\ v_p(x-1)\ge1,\ x>0,\ x\ne1\)。[中央端点在取尽幂后的读数](SECOND_CASE_THE_DIVIDED_ENDPOINT_CHARACTERS_OF_THE_CENTRAL_COFACTOR.md)

## 1. 同一原素看到的周期【本稿推导】

取素数 \(\ell\nmid pP\)，令 \(L=\operatorname{ord}_p(\ell)\) 及
\[
 H_j(\ell)=\Phi_{p\ell^j}(X,Y),\qquad j=1,2,\ldots .
\]
各 \(H_j(\ell)>1\) 的每个素因子 \(r\) 满足
\[
 r\nmid p\ell XY,\qquad \operatorname{ord}_r(x)=p\ell^j.                \tag{1}
\]
对不同的 \((\ell,j)\) 全体支撑两两无交，亦避开 \(P\)。在实际第二情形它们都避开 \(2pn\)。对任意 \(q\mid P\) 和 \(b\ge0\) 有
\[
 \lambda_q(H_{j+L}(\ell))=\lambda_q(H_j(\ell)),\qquad
 \sum_{j=b+1}^{b+L}\lambda_q(H_j(\ell))=L\lambda_q(\ell).              \tag{2}
\]
两式可同时在全部标记上读出，也适用于任意 \(\mathbf F_p\) 线性组合。

**证明。** 置 \(k=\ell^{j-1}\)，\(D=Y^k\)，并令 \(G_\ell(z)=1+z+\cdots+z^{\ell-1}\)。模任一 \(q\mid P\)，\(z=x^k\) 恰有阶 \(p\)。多项式恒等式 \(\Phi_p(X^{\ell^j},Y^{\ell^j})/\Phi_p(X^{\ell^{j-1}},Y^{\ell^{j-1}})=H_j(\ell)\) 给出
\[
 H_j(\ell)
   =D^{e(\ell-1)}G_\ell(z^p)/G_\ell(z)
   \equiv\ell Y^{e(\ell-1)k}\frac{x^k-1}{x^{\ell k}-1}\pmod q .       \tag{3}
\]
其中等号在有理数上将 \(z\) 取为 \(x^k\)。模 \(q\) 中 \(G_\ell(z)\) 可逆。把 \(k\) 换成 \(k\ell^L\)，分式不变，\(Y\) 幂之商为 \(p\) 次幂。连乘 \(L\) 项时分式首末相消，而 \(Y\) 的总指数 \(e\ell^b(\ell^L-1)\) 被 \(p\) 整除，得到 (2)。

关于 (1)，\(XY\) 的素因子不整除齐次圆分值。特征 \(p\) 下 \(x=1\)，而 \(\Phi_{p\ell^j}(1)=1\)。若 \(\ell\nmid XY\)，在特征 \(\ell\) 下该圆分式为 \(\Phi_p(T)^{\varphi(\ell^j)}\)，而 \(\ell\nmid pP\)。其他特征下本原根的阶等于指标。圆分值为正，且因 \(X,Y\) 为不同的正整数，每一对共轭根给 \((X-Y)^2+2XY(1-\cos\theta)>1\)。在 \(n\) 的非野奇素上，原高相位分解使 \(x\) 分别约化为 \(1\)、\(p\) 次单位根或极点；故 (1) 排除它们。[原中央比在 \(A,B,D\) 上的约化](SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md)

**逐素推论。** 若一颗指定的原 \(q\mid P\) 满足 \(\lambda_q(\ell)\ne0\)，则存在 \(j_0\in[1,L]\)，使每个 \(j\equiv j_0\bmod L,\ j\ge1\) 都有一颗新的实际素 \(r_j\)，满足
\[
 r_j\mid H_j(\ell),\quad p\nmid v_{r_j}(H_j(\ell)),\quad
                   \lambda_q(r_j)\ne0.                                \tag{4}
\]
只需按 (3) 在这同一颗 \(q\) 试至多 \(L\) 次即可定出 \(j_0\)。因 \(p\nmid L\)，(2) 保证至少一次非零。将该层的值按素因子展开即得 (4)。当 \(p\ell^j\ge\max(|a|,|b|,|c|)\) 时，(1) 给 \(r_j>\max(|a|,|b|,|c|)\)，故已在整个 \(2pabc\) 外。所选各层即使在 \(\chi_Q(\ell)=0\) 时也成立。

若 \(\chi_Q(\ell)\ne0\)，还可使固定的 \(j_0\) 及固定有效素 \(q\) 同时满足
\[
 \chi_Q(H_{j_0}(\ell))\ne0,\qquad\lambda_q(H_{j_0}(\ell))\ne0 .
\]
两个层读数在这条等差数列上均保持。分别展开得到 \(\chi_Q(r)\ne0\) 及 (4) 的素因子；两者未必是同一颗。

## 2. 原点指定底数及完全抵消的例子【本稿推导】

对于每颗给定的浅素 \(q\mid P,\ v_p(q-1)=1\)，总能从真实 \(XY\) 中选到一颗 \(\ell\) 满足 (4)，即使不知道任何端点的总读数。事实上
\[
 0\ne(q-1)/p=\lambda_q(x)=\sum_{\ell\mid XY}v_\ell(X/Y)\lambda_q(\ell)
 \quad\text{于 }\mathbf F_p .
\]
故至少一项的两个因子均非零。若 \(q\mid W\)，原坐标共有素都为 \(1\bmod p^2\)，于是这条结论同时指定一颗原 \(W\) 外部素、一个真实端点素，以及无穷多颗由同一原外部素检出的新外部素。它允许 \((W^{1/p^t}-1)/p\) 的整组浅素首位完全抵消。[原支撑上的剩余阶](SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md)

若 \(\ell\mid X Y\) 且 \(v_p(\ell^e-1)=t+1\)，原端点式给
\(2\chi_Q(\ell)=\pm(\ell^e-1)/p^{t+1}\ne0\)，故 §1 的两个结论都适用。尤其在 \(c\) 奇且 \(t=v_p(2^e-1)-1\) 时，可一律取 \(\ell=2\)，新素的剩余阶恰为 \(2^jp\)。在 \(p=1093,3511\)、\(c\) 奇且原 \(P\) 是 \(p\) 次幂时，已知 \(t=1\)，两条周期 \(L\) 分别为 \(364,1755\)。这些等差数列中，达到 §1 高度界的每层都有原坐标外非 \(p\) 倍重数素，不依赖 \(p(X-Y)\) 的幂性或 \((W^{1/p^t}-1)/p\) 的首位。这一推论中的老 \(q\) 来自 \(B^2W\)；若已有一颗 \(W\) 素在该底数有非零读数，即可直接指定它。

完全抵消确实可能。一般二元算例 \(p=7,\ X=4803,\ Y=1\) 有 \(d=4\)，且
\[
 P=q_1q_2,\quad(q_1,q_2)=(9293203039,188756747341),\quad
             (\lambda_{q_1}(2),\lambda_{q_2}(2))=(6,1).
\]
在 \(\ell=2,\ L=3\) 的三个层类，两个原标记的读数依次是 \((1,6),(1,6),(2,5)\)。因此 \(\chi_Q(H_j)=0\) 对所有 \(j\) 成立，两颗老素却逐层都检出新素。第一层为 \(6663976747\cdot1841838873001\)。这两个素的标记向量依次为 \((1,6),(0,0)\)。这是输入整数的圆分复算。

## 3. 给一组实际老标记配同样多的新素【本稿推导】

任取不同 \(q_1,\ldots,q_s\mid P\)，以及有限素集 \(S\)。存在两两不同的素数 \(\ell_1,\ldots,\ell_s\equiv1\bmod p\)，使每个 \(j\ge1\) 都可分别取实际素 \(r_{1,j},\ldots,r_{s,j}\) 满足
\[
 r_{i,j}\notin S,\qquad \operatorname{ord}_{r_{i,j}}(x)=p\ell_i^j,\qquad
 p\nmid v_{r_{i,j}}(H_j(\ell_i)),\qquad
       \det\!\big(\lambda_{q_h}(r_{i,j})\big)_{h,i=1}^s\ne0 .          \tag{5}
\]
所有 \(r_{i,j}\) 随 \((i,j)\) 两两不同。特别可将 \(S\) 取为全部原坐标素，把 \(q_i\) 取为全部有效 \(W\) 素或全部有效 \(P\) 素。该结论也适用于指定读数彼此抵消的老素。

**证明。** 在每个 \(\mathbf F_{q_h}^{\times}\) 上 \(\lambda_{q_h}\) 满射。用中国剩余定理和 Dirichlet 算术级数定理选取 \(\ell_i\)，使 \(\lambda_{q_h}(\ell_i)=\delta_{hi}\) 且 \(\ell_i\equiv1\bmod p\)，并取各 \(\ell_i\) 大于 \(S\) 与 \(P\) 的全部素因子。此时 \(L=1\)，故 (2) 使每列 \((\lambda_{q_h}(H_j(\ell_i)))_h\) 恰为第 \(i\) 个基向量。按 \(H_j(\ell_i)\) 的素因子展开每列，行列式的多线性给出取值之和为一的有限展开。选非零项即得 (5)，且每个所用重数模 \(p\) 非零。由 (1)，各 \(r_{i,j}>\ell_i\)，且其阶区分所有层。\(\ell_i\) 的选择依赖所给老标记；式 (5) 没有增加原 \(W\) 的素因子个数。

## 4. 每个二次倍增层的幂深及其原端点字符【本稿推导】

以下固定 \(\ell=2,\ k=2^{j-1},\ H=H_j(2)\)。在每个 \(r\mid H\) 用 \(\eta_r=-x^k\bmod r\) 定向；它恰有阶 \(p\)。写 \(t_j=\min_{r\mid H}v_p(v_r(H))\)，以这组定向及重数 \(p^{-t_j}v_r(H)\) 定义字符 \(\psi_j\)，仿照引言的 \(\chi_Q\)。则
\[
\begin{split}
 &t_j\le d-1,\qquad t_j\le v_p(s^e-1)-1\quad(s\text{ 为任一 }XY\text{ 素因子}),\\
 &2\psi_j(s)=\pm(s^e-1)/p^{t_j+1}\pmod p
       \quad(+\text{ 于 }X,\ -\text{ 于 }Y),\\
 &\psi_j(p)=
 \begin{cases}
 0,&t_j<d-1,\\
 -k(x-1)/(4p^d)\bmod p,&t_j=d-1 .
 \end{cases}
 \qquad k\psi_j(XY)=2\psi_j(p).                                      \tag{6}
\end{split}
\]
这里 \(\psi_j\) 的导子与 \(\chi_Q\) 互素。当 \(t_j=t\) 时，两者却在 \(XY\) 的每一颗素上有同一读数。在 \(c\) 奇、\(v_p(2^e-1)=2\) 时，每一层都有 \(t_j\le1\)；若 \(t_j=1\)，还必有一颗 \(r\mid H\) 满足 \(v_p(v_r(H))=1\) 且 \(2\) 在 \(r\) 非 \(p\) 次剩余。§2 所确定的等差数列上更有 \(t_j=0\)。

**证明。** 在 \(K=\mathbf Q(\zeta_p)\) 取 \(\pi=1-\zeta_p\)、Teichmüller 权一幂等元 \(E_1\) 与
\[
 \alpha=\frac{X^k+\zeta_pY^k}{1+\zeta_p},\qquad N_{K/\mathbf Q}\alpha=H .
\]
因 \(1+\zeta_p\) 为单位，各 \(r\mid H\) 的赋值仅在指定的 \(\eta_r\) 上方出现，恰为 \(v_r(H)\)。在野处 \(\alpha/Y^k=1+(x^k-1)/(1+\zeta_p)\)。已知 \(E_1(1/(1-\zeta_p))=\pi/12+O(\pi^2)\)。由 \(1/(1-z)+1/(1+z)=2/(1-z^2)\) 和 \(E_1\sigma_2=\omega(2)E_1\)，其中 \(\omega(2)\equiv2\bmod p\)，得到
\[
 E_1\log(\alpha/Y^k)=k(x-1)\pi/4+O(\pi^{de+2}).
\]
对数二次以上项的赋值至少 \(2de\)，因为 \(v_p(x^k-1)=d\)，且 \(md-v_p(m)\ge2d\) 对 \(m\ge2\) 成立。\(x^k-1=k(x-1)+O(p^{2d})\) 也足够。

为说明取尽幂，令 \(a_1\) 为 \(E_1\alpha\) 在 \(H\) 支撑的 \(S\) 单位完备自由格（除去 \(\mu_p\)）的最大整除阶。指定素的赋值给 \(a_1\le t_j\)。按原标记互反稿 §1 的单位根消除，在野处 \(U_2\) 可取 \(p^{a_1}b=E_1\alpha\)，且 \(b\) 属于 \(U_2\)，其类本原。上式的精确 \(\pi\) 阶 \(de+1\) 给 \(a_1\le d-1\)。开 \(b\) 的 \(p\) 次根在野处不分歧，且 \(a_1<d-1\) 时完全分裂；在 \(a_1=d-1\) 时，同一 Artin–Schreier 计算把原稿首位的 \(1/12\) 换成 \(k/4\)。若 \(a_1<t_j\)，这个本原根式也在全部非野素不分歧。权一使其下降为有理数域上非平凡的处处不分歧循环 \(p\) 次扩张，矛盾。因此 \(a_1=t_j\)，原稿在主元 \(p\) 上的 Hilbert 互反求和给 (6) 的野处式。[权一开根、野处 Frobenius 和驯处求和](SECOND_CASE_MARKED_RECIPROCITY_AT_THE_PRIME_EXPONENT_AFTER_EXTRACTING_ALL_POWERS.md)

在 \(s\mid X,Y\)，有 \(\alpha/\bar\alpha=(X^k+\zeta_pY^k)/(\zeta_pX^k+Y^k)\) 分别约化为 \(\zeta_p,\zeta_p^{-1}\)。故归约后 \(2p^{t_j}b\) 在剩余 \(p\) 部等于相应带符号生成元，强迫 \(p^{t_j+1}\mid s^e-1\)。升至 \((s^f-1)/p^{t_j+1}\) 次幂并对 \(e/f\) 个上素求和（\(f=\operatorname{ord}_p s\)），得到端点式。将各 \(s\) 依原来在 \(X,Y\) 的重数相加，则 \(2\psi_j(XY)=(x^e-1)/p^{t_j+1}\bmod p\)，正是末式。[端点 Frobenius 的归一化](SECOND_CASE_THE_DIVIDED_ENDPOINT_CHARACTERS_OF_THE_CENTRAL_COFACTOR.md)

## 5. 全部高层的一个一致有限性推论【引用 Darmon–Granville】

固定 \(p,\ell\) 及任意有限素集 \(S\)。存在仅依赖于这三者的 \(J\)，使 \(j>J\) 时，所有满足引言一般二元条件及 \(\ell\nmid P\) 的 \(X,Y\) 都有一颗 \(r\mid H_j(\ell)\)，其 \(r\notin S,\ p\nmid v_r(H_j(\ell))\)。这个有限性结论不给 \(J\) 的可计算值；§1–3 的剩余符号给指定层的显式见证判据。

若不具备所述素，则 \(H_j(\ell)=C z^p\)，其中 \(C\) 仅有 \(S\) 支撑，各赋值取 \(0,\ldots,p-1\)。置 \(F=\Phi_{p\ell}\)，\(U=X^{\ell^{j-1}},V=Y^{\ell^{j-1}}\)。因 \((U,V)=1\) 且 \(C^{p-1}F(U,V)=(Cz)^p\)，Darmon–Granville 命题 2.1 使这样的正整数对 \((U,V)\) 有限。确实 \(F\) 有 \(m=(p-1)(\ell-1)\) 个简单根，\(2/m+1/p<1\)，而 \(C\) 只有有限多种。每个正有理比只给一对互素正整数。因 \(\max(U,V)\ge2^{\ell^{j-1}}\)，有限对集使 \(j\) 一致有界。这一结论依赖 Faltings 有限性，其余四节没有使用它。[Darmon–Granville，命题 2.1](https://www.math.mcgill.ca/darmon/pub/Articles/Research/12.Granville/pub12.pdf#page=10)

[逐素周期、完全抵消、行列式及二次倍增层野端点的复算](verify_original_cyclotomic_layer_marks.py)

## 6. 原取尽幂字符在每一层的闭式【本稿推导】

记 \(\delta=(Q-1)/p\bmod p,\ u=(x-1)/p^d\bmod p\)。对于 \(i\in\mathbf F_p^\times\) 令
\[
 f(i)=\sum_{q\mid P}v_q(Q)\lambda_q(1-x^i\bmod q),\qquad
 D=\begin{cases}0,&t<d-1,\\ u/12,&t=d-1.\end{cases}
\]
在同一组实际老标记上有
\[
 \boxed{\quad f(i)=-\chi_Q(p)+\frac{\delta}{2}i+D i^2.\quad}           \tag{7}
\]
特别当 \(t<d-1\) 时，\(\chi_Q(H_j(\ell))=\chi_Q(\ell)\) 对**每一层**及任意素数 \(\ell\nmid pP\) 成立。若原首位消失，每一层都不可能恰有一颗有效 \(q\) 给非零加权贡献。若原读数非零，每一层都有一颗 \(r\mid H_j(\ell)\) 满足 \(p\nmid v_r(H_j(\ell))\)、\(\chi_Q(r)\ne0\)，且有一颗老有效 \(q\) 使 \(\lambda_q(r)\ne0\)。当 \(c\) 奇、\(p=1093\) 或 \(3511\) 且原 \(P\) 是 \(p\) 次幂时，这对 \(\ell=2\) 的每个 \(j\) 都成立。在每个固定的 \(j\bmod L\) 上可另指定一颗老有效 \(q\) 使 (4) 成立。

**取尽幂仍可保留圆分单位。** 令 \(K'= \mathbf Q(\eta)\)，\(\eta^{p^t}=\zeta=\zeta_p\)，并记 \(K=\mathbf Q(\zeta)\)，\(\alpha=(X-\zeta Y)/(1-\zeta)\)。在 \(K'\) 对 \((\alpha,1-\eta^i)_{p^{t+1}}\) 作全局 Hilbert 互反。取正或负的任意整数代表 \(i\)，\(p\nmid i\)。除了唯一野处和 \(q\mid P\) 的标记上素，局部符号均平凡。对指定 \(q\) 的标记素 \(\mathfrak q\) 上方各 \(\mathfrak Q\)，未分歧，故 \(v_{\mathfrak Q}(\alpha)=p^t v_q(Q)\)。一致化元作用为算术 Frobenius，驯处符号正是
\[
 \Big((1-\eta^i)^{(N\mathfrak Q-1)/p}\Big)^{v_q(Q)}
 \quad\text{在剩余域中的 }\mu_p .
\]
对所有 \(\mathfrak Q\mid\mathfrak q\) 相乘，有限域范数的几何指数和全局范数
\(N_{K'/K}(1-\eta^i)=1-\zeta^i\) 给 \(\zeta^{v_q(Q)\lambda_q(1-x^i)}\)。这里各共轭识别在 \(\mu_p\) 上相同。故 \(f(i)\) 是唯一野处符号的负指数。这个计算保留了每一颗的 \(v_q(Q)\)，无需假设 \(q\equiv1\bmod p^{t+1}\)。

在野处 \(\pi=1-\zeta,\ v_\pi(p)=e\)。\(\alpha/Y=1+(x-1)/\pi\) 的对数有阶 \(de-1\)。若 \(t<d-1\)，除以 \(p^{t+1}\) 后仍有阶至少 \(e-1\)，故它在 \(K_\pi\) 是 \(p^{t+1}\) 次幂。野处只剩有理数 \(Y\) 与 \(1-\eta^i\) 的配对。因 \(\eta\mapsto\eta^i\) 固定 \(Y\)，该值是 \(i=1\) 时的 \(i\) 次幂。另一方面
\[
 f(-i)=f(i)-i\delta,\qquad \sum_{i=1}^{p-1}f(i)=\chi_Q(p).
\]
第一式用 \(1-x^{-i}=-x^{-i}(1-x^i)\) 及 \(\sum v_q(Q)(q-1)/p=\delta\)；第二式用 \(\prod(1-x^i)=p\bmod q\)。两式即给低层的 (7)，且 \(\chi_Q(p)=0\)。

在顶层 \(t=d-1\)，取 \(\beta=(\alpha/Y)^{1/p^t}\in K_\pi\) 的深单位根，由对数有
\[
 \beta=1-u\pi^{p-2}+O(\pi^{p-1}).
\]
这里用 \(p/\pi^e\equiv-1\bmod\pi\)。在 \(f(i)+f(-i)-f(1)-f(-1)\) 中，有理 \(Y\) 的野处贡献因 \(i+(-i)=0\) 而抵消。将 \(\beta^{p^t}\) 的 \(p^{t+1}\) 次符号改为 \(\beta\) 的 \(p\) 次符号，再用局部范数的相容性降到 \(K_\pi\)。上述差的负指数因而等于 \((\beta,E_i)_p\) 的指数，其中
\[
 E_i=\frac{(1-\zeta^i)(1-\zeta^{-i})}{(1-\zeta)(1-\zeta^{-1})}
     =i^2\left(1+\frac{i^2-1}{12}\pi^2+O(\pi^3)\right).
\]
末式可分别用二项式展开正、负两个指数。因 \(i^2\) 是素于 \(p\) 阶单位根乘 \(U_e\) 中元素，这个有理因子与 \(\beta\) 配对平凡。

为检验符号方向，在这里的算术 Frobenius 约定下，若 \(A=b\pi^v+O(\pi^{v+1})\)，\(B=a\pi^w+O(\pi^{w+1})\)，且 \(v,w>0,\ v+w=p\)，则
\[
 (1+A,1+B)_p=\zeta^{-vab}.
\]
事实上将 Steinberg 关系 \((-A(1+B),1+A(1+B))_p=1\) 展开，并用 \((-A,1+A)_p=1\)，得 \((1+A,1+B)_p=(-A(1+B),1+AB/(1+A))_p\)。右侧第二项为 \(1+ab\pi^p\bmod\pi^{p+1}\)，给不分歧根式。代 \(1+\pi Z\) 开根，算术 Frobenius 使 \(Z\) 变为 \(Z+ab\)，根的乘子是 \(\zeta^{-ab}\)。第一项的赋值为 \(v\)。若 \(v+w>p\)，第二项本身可在局部开根。代 \(v=p-2,\ b=-u,\ a=(i^2-1)/12\)，上述 \(f\) 之差为 \(2u(i^2-1)/12\)。结合 \(f(-i)=f(i)-i\delta\)，得 \(f(i)=C+i\delta/2+u i^2/12\)。最后把 \(i\) 遍历非零剩余，\(\sum i=\sum i^2=0\bmod p\)，故 \(C=-\chi_Q(p)\)，证毕。

**所有层的显式值。** 在 (3) 取 \(\chi_Q\)，用 (7) 及端点稿 (2)、(4) 的
\(\chi_Q(Y)=3\chi_Q(p)-\delta/2\)，即得
\[
 \chi_Q(H_j(\ell))=\chi_Q(\ell)-3(\ell-1)k\chi_Q(p)
                          +(1-\ell^2)k^2D,\qquad k=\ell^{j-1}.          \tag{8}
\]
顶层 \(\chi_Q(p)=-u/12\)。若 \(\ell\not\equiv\pm1\bmod p\)，(8) 在 \(k\) 上是非零二次多项式，因此一个长 \(L\) 的周期中，至多两层的原总读数为零。特别 \(\ell=2,\ t=d-1\) 即使 \(\chi_Q(2)=0\)，此时 (8) 为 \(u k(1-k)/4\)：每个 \(j\not\equiv1\bmod\operatorname{ord}_p(2)\) 都有 \(\chi_Q(r)\ne0\) 的非 \(p\) 倍重数素 \(r\mid H_j(2)\)。这项从原点的顶层野位非零数字直接推出。以上结论检出原字符与新素的配对，所涉老有效素仍可能在 \(B\) 中。

## 7. 回到原 \(W\) 的实圆分单位与两个原端点【本稿推导】

对每颗原 \(q\mid P\)，把 \(E_i\) 约化在指定的 \(\zeta=x\bmod q\) 上，记
\[
 \mathbf v_q=\bigl(\lambda_q(E_i)\bigr)_{i=2}^{(p-1)/2},\qquad
 \mathbf b=\bigl(2D(i^2-1)\bigr)_{i=2}^{(p-1)/2}.
\]
由 (7) 的偶部，
\[
                \sum_{q\mid P} v_q(Q)\mathbf v_q=\mathbf b .           \tag{9}
\]
式 (9) 针对整个实圆分单位群的模 \(p\) 像。事实上该群由符号及实单位
\(\zeta^{(1-i)/2}(1-\zeta^i)/(1-\zeta)\) 生成（半指数模 \(p\)），其平方就是 \(E_i\)；平方在模 \(p\) 类上可逆。\(E_{-i}=E_i,\ E_1=1\)。这里的 \((p-3)/2\) 个坐标无需假设 Vandiver 猜想或这些类线性独立。

* 如果只有一颗有效 \(q\) 且 \(t<d-1\)，每个实圆分单位在该标记都是 \(p\) 次剩余。共轭在整组单位上置换，故 \(q\) 在 \(K\) 上添加所有这些单位的 \(p\) 次根所得的数域里完全分裂。若 \(t=d-1\)，全部读数为 \(v_q(Q)^{-1}2D(i^2-1)\)，其中 \(i=2\) 必非零。
* 有多颗有效素且 \(t<d-1\) 时，所有非零向量必须以指定系数同时抵消。例如恰有两颗向量非零时，它们必须成同一条模 \(p\) 直线且其比例由两颗的重数决定。§2 的二元算例中，两颗素在 \(i=2,3\) 上分别为 \((4,2),(3,5)\)。
* 取 \(S_{\rm in}=\{q:q\mid B\}\cup\{q:q\mid\gcd(W,abc)\}\)。若 \(\mathbf b-\sum_{q\in S_{\rm in}}v_q(Q)\mathbf v_q\ne0\)，则原 \(W\) 有一颗 \(q\nmid2pabc,\ v_p(v_q(W))=t\)，且至少一个实圆分单位在该原 \(q\) 是非 \(p\) 次剩余。若顶层的向量 \((i^2-1)_i\) 不属内部标记向量的张成空间，该结论与它们的重数无关。若在顶层所有内部素仅把 \(E_2\) 检为 \(p\) 次剩余，亦已足够。这个判据无需 (8) 中任何辅助层素，也无需知道 \(p(X-Y)\) 的幂性。

另对 \(m\ge1,\ p\nmid m\)，写 \(J_2(m)=m^2\prod_{\ell\mid m}(1-\ell^{-2})\)，则
\[
 \boxed{\qquad
 \chi_Q(\Phi_m(X,Y))=D\big(J_2(m)-3\varphi(m)+[m=1]\big).\qquad}       \tag{10}
\]
因为此时 \(X^m-Y^m\) 与 \(P\) 互素；代 (7) 算 \(\chi_Q(X^m-Y^m)=m\chi_Q(Y)+f(m)=D(m^2-3m+1)\)。再对 \(m\) 的正约数作 Möbius 反演即得 (10)。特别 \(\chi_Q(X+Y)=\chi_Q((X-Y)/p)=0\) 对所有 \(t\) 成立；若某个端点只有一颗不被 \(p\) 整除的重数贡献非零，便不能满足该等式。若 \(t<d-1\)，全部不含 \(p\) 的指标 \(m\) 都给零读数。若 \(t=d-1\)，原点的三件正整数
\[
 X^2+XY+Y^2,\qquad X^2+Y^2,\qquad X^2-XY+Y^2
\]
的原字符依次为 \(2D,6D,18D\)，均非零。三数两两互素：前后两数均奇且差为 \(2XY\)，另两对之差为 \(\pm XY\)，而三数均与 \(XY\) 互素。因此它们各有一颗不同的素数 \(s\)，在所在整数的重数非 \(p\) 倍，且 \(\chi_Q(s)\ne0\)。这些素附着于原来的二次形式；(9) 的内部支撑判据才直接检出原 \(W\) 的外部素。

同样，顶层取 \(j\ge2,\ j\equiv1\bmod\operatorname{ord}_p(6)\)。此时 \(J_2(6^j)=24\cdot6^{2j-2},\ \varphi(6^j)=2\cdot6^{j-1}\)，故 \(\chi_Q(\Phi_{6^j}(X,Y))=18D\ne0\)。其每颗素都使 \(x\) 的阶恰为 \(6^j\)：特征二的单位群在底域只有一元，特征三的底域更无阶 \(2^j\) 元素，排除了指标的两颗素。于是每个这样的 \(j\) 有一颗 \(\chi_Q(s)\ne0\) 的非 \(p\) 倍重数素；一旦 \(6^j\ge\max(|a|,|b|,|c|)\)，它必在三原坐标外。这些素全都区别于 (1) 中的素，因为这里 \(p\nmid\operatorname{ord}_s(x)\)，而 (1) 的阶被 \(p\) 整除。

**顶层原中央下降的非幂见证。** 对所有 \(t=d-1\)，式 (10) 在 \(m=1\) 给 \(\chi_Q(X-Y)=\chi_Q(p)=-u/12\)，故
\[
       \chi_Q\bigl(p(X-Y)\bigr)=2\chi_Q(p)=-u/6\ne0.                   \tag{11}
\]
因此 \(p(X-Y)\) 总不是带符号整数 \(p\) 次幂。对实际中央点，\(d\ge4\)，而 \(P=Q^{p^{d-1}}\) 已经成幂。式 (11) 在每一个顶层原点上直接指定了阻止这次下降的那一件整数。

当 \(p\mid d+1\) 时，野赋值 \(v_p(p(X-Y))=d+1\) 本身可被 \(p\) 整除，此时仍有一颗非野素 \(s\mid X-Y,\ s\nmid pPXY\)，满足
\[
         p\nmid v_s(X-Y),\qquad\chi_Q(s)\ne0,\qquad v_p(s^{p-1}-1)\le t.
\]
事实上 \(p\) 因子的贡献此时为零，而式 (11) 非零，故其余因子中至少一项非零。若该素满足 \(v_p(s^{p-1}-1)>t\)，原端点定理在 \(s\mid X-Y\) 给 \(\chi_Q(s)=0\)，矛盾。更一般地，当 \(p\nmid d-1\) 时，使用 \(\chi_Q((X-Y)/p^d)=(1-d)\chi_Q(p)\ne0\) 也有同一非野见证。这里排除的是从该原点出发的首次整数下降。[下降的两件整数及此前的高度条件，§4](SECOND_CASE_THE_DIVIDED_ENDPOINT_CHARACTERS_OF_THE_CENTRAL_COFACTOR.md)
