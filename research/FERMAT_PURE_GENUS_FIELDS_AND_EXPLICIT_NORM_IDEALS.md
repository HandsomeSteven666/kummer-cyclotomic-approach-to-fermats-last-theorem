# 纯域本身的普通属域与野素类的范数代表

设 \(a^p+b^p+c^p=0\) 为本原第二情形解，\(p\ge11,\ H=v_p(c)\ge3\)。令
\[
 n=2(p-1),\quad d=\Phi_{3p}(a,b)/b^n,\quad
 S=\{\ell:v_\ell(d)\ne0\},\quad
 r=\min_{\ell\in S}v_p(v_\ell(d)),\quad h=H-r.
\]
式 (7) 的本原阶素给 \(0\le r<H\)，有 \(d>0,\ v_p(d-1)=pH-1\)。写 \(d=d_0^{p^r}\)，其中 \(d_0\) 为正有理数。以嵌入 \(\overline{\mathbf Q}\hookrightarrow\overline{\mathbf Q}_p\) 选取在 \(\mathbf Q_p\) 内的根 \(s^{p^h}=d_0\)。令 \(K=\mathbf Q(s)\)，则 \([K:\mathbf Q]=p^h\)。在至少一颗非 \(p\) 素上 \(v_\ell(d_0)\) 素于 \(p\)，这在无分歧添加全部 \(p^h\) 次单位根后仍然成立，故二项式在圆分底域亦不可约。[本原阶素的存在，式 (7)](FERMAT_TRIANGLE_WILD_DIFFERENCES_AND_UNRAMIFIED_CLASS_FIELD.md#6-在固定的原整数上导出一个幂深度反证) · [纯域次数与选定的野素](FERMAT_PURE_RADICAL_NORMS_AND_PRIMES_OVER_P.md#3-纯根式复合域中野素的分解与-p-单位)

## 1. 纯域的最大有理阿贝尔 \(p\) 属扩张

对 \(\ell\in S\) 定义
\[
 m_\ell=(H-v_p(v_\ell(d)))_+,\qquad
 g_\ell=\min\big(m_\ell,v_p(\ell-1)\big).
\]
令 \(J_\ell\) 是 \(\mathbf Q(\mu_\ell)\) 中次数 \(p^{g_\ell}\) 的唯一子域；\(J\) 为它们的合成。则
\[
 \boxed{\quad
 \operatorname{Gal}(KJ/K)\simeq
                 \prod_{\ell\in S} C_{p^{g_\ell}},\qquad
 KJ/K\ \text{处处不分歧} . \quad}                                    \tag{1}
\]
更准确地，任一有限有理阿贝尔 \(p\) 扩张 \(B/\mathbf Q\) 满足 \(KB/K\) 处处不分歧，当且仅当 \(B\subset J\)。因而 (1) 是普通理想类群 \(\mathrm{Cl}(K)\) 的明确商。某颗 \(\operatorname{ord}_\ell(a/b)=3p\) 的素满足 \(m_\ell\ge1\)，故这个**纯域本身**满足 \(p\mid h(K)\)。

对 \(\ell\ne p\)，在 \(\mathbf Q_\ell\) 无分歧添加 \(\mu_{p^h}\) 后，Kummer 方程 \(s^{p^h}=d_0\) 的各分支分歧指数为 \(p^{m_\ell}\)（对 \(\ell\notin S\) 取一）。这是由赋值给出的分母，而单位的 \(p\) 幂次根在不分歧扩张内可取。无分歧底变换不改这个指数。对 \(\mathbf Q(\mu_\ell)\) 的 \(p\) 部分，在 \(\ell\) 完全驯分歧，其余有限素不分歧。两个驯扩张的合成的分歧指数是两指数的最小公倍数，可在最大不分歧基域上用驯惯性为前循环群看出。因此 \(KJ_\ell/K\) 在 \(\ell\) 也不分歧。实位不复化，因为 \(J_\ell\) 奇次且全实。

反向，在 \(K\) 有一颗完成为 \(\mathbf Q_p\) 的野素，所以 \(B/\mathbf Q\) 在 \(p\) 必已不分歧。在其余素，若 \(KB/K\) 不分歧，则 \(B/\mathbf Q\) 的当地分歧指数必须整除 \(p^{m_\ell}\)。由 Kronecker–Weber，\(B\) 包含在一个圆分域中。其导子只含 \(S\) 中的非 \(p\) 素，每个仅到一次，因为所考虑的惯性群是 \(p\) 群，所有分歧皆驯。因此 \(B\) 的群是 \(\prod_{\ell\in S}(\mathbf Z/\ell)^\times\) 的商。对每个 \(\ell\) 坐标，惯性的像阶至多为 \(p^{g_\ell}\)，故该商经 \(\operatorname{Gal}(J/\mathbf Q)\) 分解。[Kronecker–Weber 与圆分域的惯性群](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

最后，\(K\) 与 \(\mathbf Q(\mu_{p^h})\) 线性无交，由开头在该底域的不可约性可知。正规闭包的群是 \(C_{p^h}\rtimes(\mathbf Z/p^h)^\times\)。其中作用为 \(-1\) 的共轭，在根移位群上给出平方的交换子，而平方为自同构。故正规闭包的最大阿贝尔子域为 \(\mathbf Q(\mu_{p^h})\)，从而 \(K\cap\mathbf Q^{\rm ab}=\mathbf Q\)。不同 \(J_\ell\) 的直积性也直接来自其两两互素的圆分导子。这证明群结构及最大性。

三条边还有共同的属数下界。对每条边 \((x,y)\)，从中选一项 \(z\) 素于 \(p\)，取 \(\mathbf Q(\sqrt[p^H]{\Phi_{3p}(x,y)/z^n})\) 的实根域。对 \((a,b)\) 取 \(z=b\)。已有一颗三边全激活的素 \(\ell_T\)，其重数不被 \(p^H\) 整除；另有一颗不同方向的素 \(\ell'\)，其重数也不被 \(p^H\) 整除。因为三个相位和为零，后一颗至少激活两条边。各根式的 \(p\) 处赋值为零，去掉完全有理幂以后，在某颗非野素的赋值素于 \(p\)，故上面的线性无交证明仍适用。选中素的分子重数也与分母互素。于是两份次数 \(p\) 的有理阿贝尔扩张在相应边的纯域上互相独立且不分歧：在 \(\ell_T,\ell'\) 用同一驯分歧指数计算，在 \(p\) 利用这两份有理扩张本来都不分歧。因此三份普通类群都有非平凡 \(p\) 部分，其中至少两份有 \(C_p^2\) 商。其余两边只在这里使用这一属数下界，第 2–4 节固定 \((a,b)\) 和开头选定的野素。[两种不同方向及三边同时的重数约束](FERMAT_SIMULTANEOUS_PRIMITIVE_MULTIPLICITIES.md)

## 2. 所有野素的属特征与临界重数

\(K\) 的 \(h+1\) 颗 \(p\) 上素的剩余次数都是一，完成依次为 \(\mathbf Q_p(\mu_{p^i})\)，\(0\le i\le h\)。因此它们在 (1) 的像全等于有理 \(p\) 在 \(J/\mathbf Q\) 的算术 Frobenius。这给出确切阶
\[
  p^b,\qquad b=\max_{\ell\in S}
   \log_p\operatorname{ord}\,[p]_{\mathbf F_\ell^\times/
                                     \mathbf F_\ell^{\times p^{g_\ell}}}.       \tag{2}
\]
每一坐标都可以用有理剩余字符直接计算。特别，若 \(b>0\)，任一只以这些野素为支撑的主分式理想 \(\prod_{\mathfrak q\mid p}\mathfrak q^{m_\mathfrak q}\) 都满足 \(p^b\mid\sum m_\mathfrak q\)。这是对 \(K\) 本身的 \(p\) 单位限制。

设这条边的每一颗本原阶素的重数 \(v_\ell(\Phi_{3p}(a,b))\) 都被 \(p^{H-1}\) 整除。则 \(b\ge1\)。为证，令 \(F(x,y)=x^2+xy+y^2\)、\(\zeta=\zeta_p\)、\(u=c/(ap^H)\bmod p\)，并取
\[
 G=\frac{F(a,c)F(b\zeta,c)}{F(a\zeta,c)F(b,c)}.
\]
以 \(D\in\mathbf Z[\operatorname{Gal}(\mathbf Q(\zeta)/\mathbf Q)]\) 代表 Teichmüller 权一幂等元模 \(p^H\)，置 \(Y=G^D\)。因 \(G-1\sim 2(c/a)(\zeta-1)\)，投影不改此首项。对 \(\pi=1-\zeta_{p^H}\) 测试 \(Y\) 的 \(p^H\) 次根，唯一野素的算术 Frobenius 为 \(\zeta^{-2u}\ne1\)。在非 \(p\) 处 \(Y\) 的赋值仍只在该边的本原阶素，且各为 \(v_\ell(\Phi_{3p}(a,b))\) 的倍数，故都被 \(p^{H-1}\) 整除。在一颗这样的 \(\ell\) 上选 \(Q\)，记 \(m_Q=v_Q(Y)/p^{H-1}\bmod p\)。其共轭标记 \(gQ\) 的 \(m_{gQ}\) 等于 \(\bar g^{-1}m_Q\)。将各剩余字符经 \(g^{-1}\) 搬回 \(Q\)，对 \(\mu_p\) 的作用消去这个因子，再由剩余范数把各 Frobenius 轨道补全。所得整颗有理素的贡献，按将驯单位的字符移到野项一侧的约定，为
\[
                  \big(p^{(\ell-1)/p}\bmod\ell\big)^{m_Q},
\]
因为 \(N_{\mathbf Q(\zeta_{p^H})/\mathbf Q}\pi=p\)。乘积公式迫使某颗 \(\ell\) 上 \(m_Q\ne0\) 且 \(p\) 不是 \(p\) 次幂。该颗素有 \(v_p(v_\ell d)=H-1,\ g_\ell=1\)，所以 (2) 非平凡。若 \(h=1\)，各 \(g_\ell\le1\)，此时 \(b=1\)。一般情形因此有一条二择结论：要么这条边已有一颗本原素的重数不被 \(p^{H-1}\) 整除，要么纯域每颗野素的普通理想类在 (1) 中有非零像。[临界层剩余范数的逐标记公式 (7)](FERMAT_SIMULTANEOUS_PRIMITIVE_MULTIPLICITIES.md#3-至少两个不同方向及临界重数)

## 3. 一个带确切野赋值的整体范数

令 \(F_H=\mathbf Q(\zeta_{p^H})\)，\(F^\circ\subset F_H\) 为次数 \(e=p^{H-1}\) 的子域，\(E^\circ=F^\circ(s),\ E=F_H(s)\)。在 \(F^\circ\) 置
\[
          \gamma=N_{F_H/F^\circ}(1-\zeta_{p^H}).
\]
\(\gamma\) 为野素的均匀元，所有其余素处均为单位。给定任意有限有理素数集 \(\mathcal A\)，取正整数 \(C\) 满足 \(C\equiv1\bmod p^3\)，并在 \((\mathcal A\cup S\cup\{q:q\mid abc\})\setminus\{p\}\) 的每颗 \(q\) 上满足
\[
        v_q(C)\ge 1+\max(0,-v_q(d_0)).
\]
中国剩余定理给出这样的 \(C\)。则实际代数整数
\[
 \beta=1+Cp\gamma-Cs,\qquad
 X=N_{E^\circ/F^\circ}\beta
      =(1+Cp\gamma)^{p^h}-C^{p^h}d_0                                  \tag{3}
\]
在所有要求避让的非 \(p\) 素处为单位。在选定的 \(\mathbf Q_p\) 嵌入，有 \(v_p(s-1)=pH-1-H\)，且 \(v_p(1-Cs)>1+1/e\)。因此在 \(E^\circ\) 的唯一完成为 \(F^\circ_p\) 的素 \(\mathfrak p_0\)，\(\beta\) 的整数赋值是 \(e+1\)。在根 \(s\mu_{p^i}^{\rm prim}\) 所对应的 \(p^{i-1}\) 颗其余野素，每颗的完成为 \(F_{H,p}\)，且 \(\beta\) 的赋值为 \(p^{H-i}\)，因为 \(v_p(1-\zeta_{p^i})=1/\varphi(p^i)<1+1/e\)。由此
\[
  (\beta)=\mathfrak p_0^{\,e+1}
           \prod_{i=1}^h\ \prod_{\mathfrak q\ {\rm of\ order}\ p^i}
                    \mathfrak q^{p^{H-i}}\ \mathfrak a,\qquad
  |N_{E^\circ/\mathbf Q}\mathfrak a|
        =\frac{|N_{F^\circ/\mathbf Q}X|}{p^{(h+1)e+1}}=:M_C.         \tag{4}
\]
这里 \(\mathfrak a\) 是整数理想，避开 \(pabc\)、\(\mathcal A\) 及 \(S\)。所有野素的剩余次数均为一。

由交比给出的处处不分歧循环扩张 \(E(\sqrt[p^H]{G})/E\)，将 \(E^\circ\) 的理想先延拓再取 Artin，得一个普通类群字符。若以 \(z\in\mu_p\) 记 \(G\) 的野 Frobenius，则每个 \(\mathfrak q\mid p\) 有同一像 \(z^{p-1}\)。因 \((h+1)e+1=1\bmod p\)，式 (4) 遂给
\[
                       \operatorname{Art}(\mathfrak a\mathcal O_E)
                                        =z^{-(p-1)}\ne1.              \tag{5}
\]
特别 \(M_C>1\)。它至少有一颗真实素因子 \(\ell\)，在相应 \(F_H\) 上素处 \(d_0\) 可开 \(p^h\) 次根，且 \(G\) 的 \(p^H\) 次剩余字符非平凡。确实若 \(\mathfrak Q\mid\mathfrak a\)，则 \(s=(1+Cp\gamma)/C\bmod\mathfrak Q\) 来自 \(F^\circ\) 的剩余域，且 \(C\) 非零，否则 \(\beta\) 为单位。被开根元素与根均是单位，且 \(\ell\ne p\)，故在含 \(\mu_{p^h}\) 的 \(F_H\) 剩余域中其二项式已完全分裂。由 (5) 选取贡献非零的一颗 \(E\) 上素即得 \(G\) 的非零字符。因 \(\mathcal A\) 可任取，在逐次避开旧整数的素支撑后，(3)–(5) 产生无穷多不同的此类有理素；每次所需素满足具体界 \(\ell\le M_C\)。这个显式范数实现了素于 \(p\) 的野赋值和，其非野理想也已由 (5) 确定了非零像。若要从相同野赋值导出矛盾，仍须独立消去该非野理想的像。[全部野素的类群字符与纯域野素的分解](FERMAT_PURE_RADICAL_NORMS_AND_PRIMES_OVER_P.md#3-纯根式复合域中野素的分解与-p-单位)

## 4. 有理素数 \(p\) 何时是纯域元素的整体范数

保留 \(K=\mathbf Q(\sqrt[p^h]{d_0})\)。以下算出 \([p]\) 在 \(\mathbf Q^\times/N_{K/\mathbf Q}K^\times\) 中的确切阶。第 2 节算的是野素的理想类；元素范数允许同一有理素上不同分支的正负赋值抵消，因此需要计算这些分支。

对 \(\ell\in S\) 写 \(v=v_\ell(d_0)\)、\(a_\ell=\min(h,v_p(v))\)、\(m=h-a_\ell\)，则 \(m=m_\ell\)。在 \(m>0\) 时置 \(u=v/p^{a_\ell}\)、\(\epsilon=d_0/\ell^v\)，并在 \(\mathbf F_\ell\) 因式分解
\[
 Z^{p^{a_\ell}}-\bar\epsilon=\prod_{j=1}^t P_j(Z),\qquad
 f_j=\deg P_j,\qquad w_j=(-1)^{f_j}P_j(0).
\]
这些可分的首一因子对应当地全部完成。令 \(C_\ell=\mathbf F_\ell^\times/\mathbf F_\ell^{\times p^m}\)，阶为 \(p^{g_\ell}\)。定义
\[
 B_\ell=\left\{\prod_j[w_j]^{n_j}:
                 n_j\in\mathbf Z,\quad\sum_j f_j n_j=0\right\}
                  \ \subset C_\ell .                                      \tag{6}
\]
在 \(m=0\) 时令 \(C_\ell=B_\ell=1\)。则
\[
 \boxed{\quad
 \operatorname{ord}_{\mathbf Q^\times/N_{K/\mathbf Q}K^\times}(p)
 =\operatorname{lcm}_{\ell\in S}
                 \operatorname{ord}_{C_\ell/B_\ell}([p]).
 \quad}                                                                    \tag{7}
\]
尤其若 (2) 中 \(b=0\)，就存在 \(x\in K^\times\) 满足 \(N_{K/\mathbf Q}x=p\)。反过来，若 \(h=1\)，所有 \(m>0\) 的地方都有 \(a_\ell=0\)，故 \(B_\ell=1\)。由第 2 节，费马假设下此时 (7) 恰为 \(p\)，连分式元素也不能取到范数 \(p\)。

**当地计算。** 在 \(K\otimes\mathbf Q_\ell\) 置 \(z=s^{p^m}/\ell^u\)。它满足 \(z^{p^{a_\ell}}=\epsilon\)。由 Hensel 引理，每个 \(P_j\) 给出一份次数 \(f_j\) 的不分歧域 \(U_j=\mathbf Q_\ell(z_j)\)。在其上 \(s_j^{p^m}=\ell^u z_j\) 的根赋值为 \(u/p^m\)，故各给一份次数 \(p^m\) 的完全驯分歧扩张 \(K_j/U_j\)。取整数 \(T,D\) 使 \(uT+p^mD=1\)。则 \(\varpi_j=s_j^T\ell^D\) 是 \(K_j\) 的均匀元。因 \(p\) 为奇数，
\[
 N_{K_j/U_j}\varpi_j=\ell z_j^T,\qquad
 \overline{N_{K_j/\mathbf Q_\ell}\varpi_j\,/\,\ell^{f_j}}=w_j^T.
\]
对当地单位，剩余范数的像是 \(\mathbf F_\ell^{\times p^m}\)：先从完全分歧层取 \(p^m\) 次幂，再从剩余域 \(\mathbf F_{\ell^{f_j}}\) 取满射范数。主单位也均可取到，因为 \(K_j/U_j\) 的次数素于 \(\ell\)，而不分歧层的单位范数满射。于是总范数为单位恰需 \(\sum f_j n_j=0\)；其中 \(n_j\) 是各分支赋值。其多出的剩余类正是 (6)，因为 \(T\) 素于 \(p\) 在 \(C_\ell\) 上给自同构。在 \(S\cup\{p\}\) 外，全部完成不分歧，\(p\) 是单位，故没有检验项；在 \(p\) 有一份完成就是 \(\mathbf Q_p\)。无穷处也有实嵌入。

**整体化。** 正规闭包群为第 1 节的 \(G=A\rtimes D\)，其中 \(A=C_{p^h}\)、\(D=(\mathbf Z/p^h)^\times\) 都循环。这个群的 Schur 乘子为零。事实上，扩张 \(A\to G\to D\) 的整系数群同调谱序列在总次数二只有三项。两外项 \(H_2(D,\mathbf Z)\) 与 \(H_0(D,H_2(A,\mathbf Z))\) 因群循环而为零；中项为 \(H_1(D,A)=A^D/N_D A=0\)，因为反演属于 \(D\) 且 \(p\) 为奇数。Hoshi–Yamasaki 定理 1.2 给出这种正规闭包的有限可分数域扩张满足 Hasse 范数原理，故所有当地检验对 \(p^k\) 也充分。这证明 (7)。[Hoshi–Yamasaki，定理 1.2，原文第 2 页](https://arxiv.org/pdf/2503.14365#page=2)

(6) 可用整数最大公因数计算。取 \(\mathbf F_\ell^\times\) 的一个生成元，记 \(w_j,p\) 在 \(C_\ell\) 的离散对数为 \(L_j,L_p\)，并令 \(F=\gcd_j f_j,\ f'_j=f_j/F\)。则
\[
 c_\ell=\gcd\left(p^{g_\ell},\,\{f'_iL_j-f'_jL_i:i<j\}\right),\qquad
 \operatorname{ord}_{C_\ell/B_\ell}([p])=c_\ell/\gcd(c_\ell,L_p).        \tag{8}
\]
这是因为 \((f'_j)\) 为本原整向量，其核由 \(f'_i e_j-f'_j e_i\) 生成：取 \(\sum b_i f'_i=1\)，对任一核向量 \(n\)，求和 \(\sum_{i,j} b_i n_j(f'_i e_j-f'_j e_i)=n\) 即得。

在本题的二项式上，(8) 还能化为单纯的模幂检验。设 \(w=v_p(\ell-1)\)，并令
\[
 t_\ell=\max\{0\le t\le\min(a_\ell,w):
                       \bar\epsilon^{(\ell-1)/p^t}=1\},\qquad
 \kappa_\ell=\min(m_\ell,w-t_\ell).
\]
当 \(m_\ell=0\) 时直接令 \(\kappa_\ell=0\)。则
\[
 c_\ell=p^{\kappa_\ell},\qquad
 p^k\in N_{K/\mathbf Q}K^\times
 \quad\Longleftrightarrow\quad
 p^{\,k(\ell-1)/p^{\kappa_\ell}}\equiv1\bmod\ell
                        \quad\text{对每颗 }\ell\in S.                       \tag{9}
\]
为证可设 \(w>0\)。若 \(t=t_\ell<\min(a_\ell,w)\)，取 \(\eta^{p^t}=\bar\epsilon\)。各 \(\eta\xi\)（\(\xi\in\mu_{p^t}\)）都是非 \(p\) 次幂，因为 \(\mu_{p^t}\subset\mathbf F_\ell^{\times p}\) 而 \(\eta\) 非 \(p\) 次幂。因而它们的乘法阶的 \(p\) 部分全是 \(p^w\)。任一 \(Z^{p^{a_\ell-t}}=\eta\xi\) 的根的乘法阶被 \(p^{w+a_\ell-t}\) 整除。由 \(v_p(\ell^f-1)=w+v_p(f)\)，根的剩余次数必须被 \(p^{a_\ell-t}\) 整除，故这个二项式不可约。这些因子的次数相等，根的范数分别为 \(\eta\xi\)。式 (6) 遂给出 \(\mu_{p^t}\) 在 \(C_\ell\) 中的像。若 \(t=a_\ell\le w\)，全部因子本来就是一次，得相同结论。若 \(t=w<a_\ell\)，则 \(\bar\epsilon\) 的阶素于 \(p\)，在 \(\mathbf F_\ell^\times\) 即可取其 \(p^{a_\ell}\) 次根；与它相差 \(\mu_{p^w}\) 的一次因子已使 \(B_\ell=C_\ell\)。三种情形都给 \(c_\ell=p^{\min(m_\ell,w-t)}\)，证毕。

这在原整数上给出明确的必要条件。设本边每颗本原阶素的重数都被 \(p^{H-1}\) 整除，且 \(p=N_{K/\mathbf Q}x\) 对某个 \(x\in K^\times\) 成立。第 2 节给出至少一颗 \(\operatorname{ord}_\ell(a/b)=3p\) 的素，上面 \(v_p(v_\ell d)=H-1\) 且 \(p^{(\ell-1)/p}\ne1\bmod\ell\)。对**每一颗**有这两项性质的素，\(m_\ell=1,\ a_\ell=h-1\)。由 (9)，
\[
 1\le w=v_p(\ell-1)\le h-1,\qquad
 \left(\frac{d_0}{\ell^{v_\ell(d_0)}}\right)^{(\ell-1)/p^w}
                       \equiv1\bmod\ell .                                \tag{10}
\]
因为 \(\gcd(b,\Phi_{3p}(a,b))=1\)，可写 \(b=b_0^{p^r}\)、\(\Phi_{3p}(a,b)=D_0^{p^r}\)，其中 \(b_0,D_0\) 均为整数。因此 (10) 的底数就是去掉 \(\ell\) 幂的 \(D_0\) 除以 \(b_0^{2(p-1)}\)。给定原整数即可计算这项条件。特别，若所有这类临界素都满足 \(\ell\equiv1\bmod p^h\)，则 \(p\) 不是整体元素范数。

**区分元素范数与野素理想类的实例。** 取 \(p=11,H=3,r=1,h=2\) 及
\[
 q=10859218994500109918476043413237357,\qquad
 d_0=2\cdot23^{11}\cdot q,\qquad d=d_0^{11}.
\]
这里 \(q\) 为素数，\(q\equiv6\bmod11,\ q\equiv12\bmod23\)，且 \(v_{11}(d_0-1)=31\)，故 \(v_{11}(d-1)=32=pH-1\)，并有 \(\mathbf Q_{11}\) 中的 \(121\) 次根。整数 \(d_0\) 在 2 的赋值为一，纯域次数确为 121。在 23，\(a_{23}=m_{23}=1\)，\(2q\equiv1\bmod23\)，故 \(Z^{11}-2q\) 分成十一个一次因子，其根走遍 \(\mu_{11}\)。任取两个分支作赋值差，产生的单位剩余类走遍 \(C_{23}\)，故 \(B_{23}=C_{23}\)。另两颗素 \(2,q\) 均有 \(g_\ell=0\)。因此 (7) 等于一，\(11\) 是 \(K^\times\) 中某个元素的整体范数。另一方面 \(\mathbf F_{23}^{\times11}=\{1,-1\}\)，所以 (2) 等于 11，每颗野素在普通理想类群中非主。这迫使每个范数为 11 的元素在某颗非野素上具有非零赋值，并在其上方的其余分支中抵消。该数域按指定分歧与野深度构造，费马三元组条件仍是额外的算术输入。

[独立复算](verify_pure_genus_and_explicit_norm_ideals.py)核对属域有限特征商、野素 Frobenius 阶、五个低次实例中 (3) 的有理范数和全部野分支，以及 (6)–(8) 的抵消子群。计算还直接用素性检验与二项式分解核对上面的次数 121 实例。
