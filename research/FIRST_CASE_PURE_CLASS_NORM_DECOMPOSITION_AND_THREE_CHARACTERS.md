# 纯域类群的精确范数分解及第一情形的三个普通字符

设 \(p\ge11\) 为奇素，\(\alpha^p=2,\ L=\mathbf Q(\alpha),\ K=\mathbf Q(\zeta_p),\ M=LK\)。令 \(K_d\subset K\) 的次数为 \(d\mid p-1\)，\(E_d=LK_d\)。先给出不依赖费马点的类群公式，再应用于第一情形。对阿贝尔群用加法记号，\(\{\ell\}\) 指素数 \(\ell\) 的主部。一般的群环范数关系可与 Biasse、Fieker、Hofmann、Page 的方法对照；这里写出这个仿射群上互逆所需的整系数计算。[范数关系的原研究](https://doi.org/10.1112/jlms.12563)

## 1. 正规闭包中除 \(p\) 以外的全部类群

对每个 \(\ell\ne p\)，有
\[
 \mathrm{Cl}(M)\{\ell\}\ \simeq\
 \mathrm{Cl}(K)\{\ell\}\ \oplus\
 \left(\mathrm{Cl}(L)\{\ell\}^{\,p}/\operatorname{diag}\mathrm{Cl}(L)\{\ell\}\right).
                                                                         \tag{1}
\]
仿射群在右端第二项上置换 \(p\) 个坐标。换言之，正规闭包的相对二类群由 \(p-1\) 个纯域二类群组成，包括每件元素的实际二幂阶。

令 \(C=\mathrm{Gal}(M/K)=C_p\)，并用 \(H_i\) 表示下标 \(i\in\mathbf F_p\) 的仿射稳定群，其固定域为 \(L_i=\mathbf Q(\alpha\zeta_p^i)\)。通过 \(\alpha\mapsto\alpha\zeta_p^i\) 识别所有 \(\mathrm{Cl}(L_i)\) 与 \(B=\mathrm{Cl}(L)\)。将第 \(i\) 件理想延拓到 \(M\) 记作 \(j_i(x)\)。全部 \(p\) 个共轭理想的积是绝对范数延拓所得的有理主理想，所以 \(\sum_i j_i(x)=0,\ N_{M/K}j_i(x)=0\)。同样在分式理想上计算，可得
\[
 N_{M/L_i}j_j(x)=
 \begin{cases}(p-1)x,&i=j,\\ -x,&i\ne j,\end{cases}                  \tag{2}
\]
右边在类群中。对非对角情形，\(H_i\) 简传递地走遍其他 \(p-1\) 个指标，所得理想的延拓等于原绝对范数除去 \(i\) 号理想；分式理想延拓单射，故原域的理想等式也成立。特别在这里每个 \(j_i\) 本身在整个普通类群上单射。

把 \(\sum_j j_j(x_j)=0\) 代入 (2)，给 \(px_i-\sum_jx_j=0\)。取 \(\ell\ne p\) 主部时只允许全部 \(x_i\) 相等，这恰是已给出的对角关系。另一方面 \(N_H=\sum_{g\in H}g\) 满足
\[
                  \sum_i N_{H_i}=p\,1+N_G-N_C ,
                  \qquad G=\mathrm{Gal}(M/\mathbf Q).                 \tag{3}
\]
事实上非单位平移没有不动点，线性部不为一的元素恰有一个不动点。对 \(M\) 的理想类，\(N_G=0\)，而 \(N_{H_i}=j_iN_{M/L_i}\)。故 (3) 在 \(\ker N_{M/K}\) 上给满射。最后 \(N_{M/K}j_K=p\) 在 \(\ell\) 主部可逆，给 (1) 的第一个直因子。

## 2. 每个中间域与环类群

有与自然范数相容的同构
\[
 \mathrm{Cl}(E_d)\{\ell\}\simeq
        \mathrm{Cl}(K_d)\{\ell\}\oplus\mathrm{Cl}(L)\{\ell\}^{\,d}.
                                                                         \tag{4}
\]
令 \(H=\mathrm{Gal}(M/E_d)\)，其阶 \(h=(p-1)/d\)，在非零指标上有 \(d\) 个自由轨道。先证相对类群 \(\ker N_{E_d/K_d}\) 延拓到 \(M\) 是单射。设其中理想 \(\mathfrak a\) 在 \(M\) 主化，记 \(\mathfrak a_i\) 为其平移到共轭域的理想。对每个非零 \(H\)-轨道 \(T\) 取 \(i\in T\)，令 \(\mathfrak b_T=N_{M/E_d}(\mathfrak a_i\mathcal O_M)\)。各 \(\mathfrak b_T\) 为主理想，延拓后为轨道中各共轭之积。于是
\[
             \mathfrak a\prod_T\mathfrak b_T=
                    (N_{E_d/K_d}\mathfrak a)\mathcal O_{E_d}.
\]
这证明单射。其相对像在 (1) 的第二项被 \(H\) 固定；每个不变类有唯一一组第零坐标为零的代表，所以这些不变类正是每个非零轨道取常值的 \(d\) 组。每一轨道常值 \(x\) 由 \(N_{M/E_d}j_i(x)\) 延拓得到。此件在 \(E_d/K_d\) 的范数主：将其范数延拓到 \(M\)，便是有理绝对范数理想的 \(h\) 次幂延拓，故在 \(K_d\) 本身也有同一理想等式。这样得到恰为全体不变类的相对像。\(N_{E_d/K_d}j_{K_d}=p\) 分离底域部分。

若 \(2^{p-1}=1\bmod p^2\)，设 \(R(F)=\mathbf Z+\prod_{\mathfrak p\mid p}\mathfrak p\)，则 \(M\) 各 \(p\) 上素及中间域的剩余域均为 \(\mathbf F_p\)。\(\operatorname{Pic}(R(F))\) 可用导子外理想除以各处剩余相等的 \(p\)-单位所生主理想表示。上述延拓、理想范数与共轭都作用于这些群；若元在各 \(p\) 上素剩余为同一 \(c\)，其范数在每个下素的剩余为 \(c^{[F:F']}\)，可用所有嵌入的乘积计算。由于 \(K_d\) 仅有一颗 \(p\) 上素且剩余域 \(\mathbf F_p\)，\(R(K_d)=\mathcal O_{K_d}\)。于是以完全相同的映射有
\[
 \operatorname{Pic}(R(E_d))\{\ell\}\simeq
 \mathrm{Cl}(K_d)\{\ell\}\oplus\operatorname{Pic}(R(L))\{\ell\}^{\,d}. \tag{5}
\]
(4)、(5) 在去掉导子条件的自然映射下可交换。两个公式也保持在同时商去一组有理素上方所有理想类之后；环类群时所商各素须与导子互素。因而先前重合分支给出的二秩跳跃 \(d\)，在每个 \(d\) 上都与纯域的跳跃一等价。即使没有假设费马点，高次域也只是重复这一纯域条件。[重合分支与纯域虚单位的剩余判据](FERMAT_DIAGONALITY_OF_THE_THREE_QUADRATIC_ARTIN_CHARACTERS.md)

还可精确还原位于指数 \(p\) 上方的素理想的普通平方类。上述局部分裂时，\(L\) 有一次非分歧素 \(\mathfrak p_0\) 与全分歧指数 \(p-1\) 的 \(\mathfrak p_1\)，二者剩余次数均一。由 \((p)=\mathfrak p_0\mathfrak p_1^{p-1}\)，\([\mathfrak p_0]\) 总可被二除。\(M\) 的每颗 \(P_j\) 到 \(K\) 的范数是主素 \((1-\zeta_p)\)，到各 \(L_i\) 的范数是一处 \(\mathfrak p_0\) 或 \(\mathfrak p_1\)，后者在 \(i\ne j\) 时出现。对 (3) 除以奇数 \(p\) 可见
\[
       [P_j]\in2\mathrm{Cl}(M)\ \text{对全部 }j
                         \quad\Longleftrightarrow\quad
                   [\mathfrak p_1]\in2\mathrm{Cl}(L).                  \tag{6}
\]
事实上两端只由 Wieferich 条件即成立。设 \(\mathfrak q_2=(\alpha)\) 为二上唯一素。在二处驯全分歧，分歧指数为 \(p\)；在 \(p\) 处，\(\mathfrak p_1\) 驯分歧，指数为 \(p-1\)，\(\mathfrak p_0\) 不分歧。多项式判别式排除了其余素的分歧。故绝对不同理想为
\[
       \mathfrak D_{L/\mathbf Q}=\mathfrak q_2^{\,p-1}\mathfrak p_1^{\,p-2}.
\]
Hecke 的不同理想平方类定理给出 \([\mathfrak D_{L/\mathbf Q}]\in2\mathrm{Cl}(L)\)。因 \(p-2\) 奇，\([\mathfrak p_1]\) 可被二除，(6) 随即给出全部 \([P_j]\) 可被二除。特别地，纯域每个普通二次类群字符均在 \(2p\) 上分裂；高域在每个 \(P_j\) 的普通二次分裂也自动成立。Shnidman–Siad 的定理 3.9 已对一般奇素次数纯域证明了 \(p\) 上素的这一分裂结论。以这些素的普通平方类寻找反证的办法由此排除，重合造成的环类秩跳跃仍是额外条件。[Simon，定理 5](https://www.numdam.org/article/JTNB_2008__20_3_811_0.pdf#page=15) · [Shnidman–Siad，定理 3.9](https://arxiv.org/pdf/2506.13749#page=11)

这也适用于每个 \(E_d\) 的每颗 \(p\) 上素 \(\mathfrak P\)。其到底域 \(K_d\) 的范数主，因为 \(K_d\) 的唯一 \(p\) 上素由 \(N_{K/K_d}(1-\zeta_p)\) 生成；延拓到 \(M\) 是若干 \([P_j]\) 的整数线性组合，因而可被二除。在 (1) 的相对项内取第零坐标为零的代表，则相对像是在 \(H\) 各轨道取常值的向量。若此代表各坐标可被二除，在每个轨道取同一半值仍为相对像，故原来的 \([\mathfrak P]\) 在 \(E_d\) 可被二除。这个论证避开了偶次延拓中一般的理想类主化问题。对二上素，\(M/K\) 全分歧指数为 \(p\)，所以在 \(M\) 的二次类群商中所有二上素类均来自 \(K\)，没有纯域相对分量。

## 3. 用辅助素同时检测全部普通轴

设 \(q>13\) 为素，满足
\[
                q=-1\bmod 21p,\qquad (2/q)=-1,\qquad 6\sqrt q<p.      \tag{7}
\]
在非零本原第一情形点上仍记 \(A=s^p,\ B=u^p,\ C=v^p\bmod q\)。由于 \(q+1<p^2\)，Furtwängler 第一定理迫 \(q\nmid abc\)。对所有可用坐标 \(s\)，第二定理排除 \(q\mid u-v\)，因为 \(q=-1\bmod p\) 且 \(p^2\nmid q+1\)。在
\[
          T_s=t_s^p=4BC/A^2,\qquad A+B+C=0,
\]
\(T_s=1\) 等价于 \(B=C\)，由此被排除。\(T_s=-1\) 会给 \((B-C)^2=2A^2\)，与 (7) 矛盾。两个不同的局部坐标 \(A\ne B\) 给不同的 \(T_s,T_u\)，因为它们相等须有 \(A^3=B^3\)，而 \(q=-1\bmod3\)。\(T_sT_u=1\) 会给 \((A-B)^2=-63C^2\)，与 \((-7/q)=(q/7)=-1\) 矛盾。[Furtwängler 两定理](https://www.numdam.org/item/10.5802/pmb.a-146.pdf#page=10)

故每条可用轴都非平凡。在无模 \(p\) 重合分支，模 \(q\) 亦无重合，而所有 \(t_s\) 均非 \(\pm1\)、互异且互不逆。对三个字符的每个非空组合，范数一环面的平方根曲线均给绝对值严格小于 \(p\) 的和，故三行独立。结论是
\[
 r_2\bigl(\mathrm{Cl}(L)/\langle 2pabc\ \text{的全部上素}\rangle\bigr)\ge3. \tag{8}
\]
因此 (7) 与左端小于三就排除整个无重合第一情形。这一结论涵盖三条半理想对角都取正的情况。按 §1，\(M\) 中相应的相对 \(3(p-1)\) 个二秩正好是从三个纯域方向波及全部共轭的结果。[环面字符和、仿射群与纯域素上的联合计数](FIRST_CASE_NORM_ONE_TORUS_AND_DEGREE_TWO_PRIME_CLASSES.md)

若仅有重合对 \(u=v\bmod p\)，两条可用轴均非平凡。它们相等只能在 \(q\mid u-v\) 时发生，因为不相等的局部坐标照样给独立的两行。因此当该严格商的二秩至多一时，每个满足 (7) 的 \(q\) 都整除同一个差 \(u-v\)，且两个字符相同。若两可用轴至少一条半理想对角为负，它们已由非对角平凡性区分，故此分支也迫二秩至少二。特别地 \(p=3\bmod8\) 时，不论重合对所对的坐标奇偶，两个符号的比均为负，可直接使用这一项。存在满足 (7) 的辅助素并且严格二秩至多一时，这些 \(p=3\bmod8\) 的指数已排除第一情形的全部坐标排列。[负对角的区分及重合轴的符号比，§3](FIRST_CASE_COLLISION_QUADRATIC_TWISTS_AND_FIXED_NORM_TESTS.md)

## 4. 满足三字符条件的指数无上界

任取固定 \(1/2<\theta<3/5\)。对充分大的 \(X\)，有 \(\gg_\theta X^\theta\) 个不同的素指数 \(p\le2X+1\)，每个至少对应一颗满足 (7) 的 \(q\)。以下只用固定模数的素数定理、Bombieri–Vinogradov 定理以及区间形式的 Brun–Titchmarsh 不等式。论证用到 Goldfeld 对位移素数大素因子的计数方法，在所需的固定模类上完整列出权重。[Goldfeld 原文](https://www.math.columbia.edu/~goldfeld/PrimeShifts.pdf) · [Bombieri–Vinogradov 的平均形式，引理 5](https://msp.org/ant/2013/7-5/ant-v7-n5-p07-p.pdf#page=7) · [Montgomery–Vaughan，定理 2](https://doi.org/10.1112/S0025579300004708)

固定 \(m=168,\ b=83\)，令 \(\mathcal Q=\{q\ \text{素}:X<q\le2X,\ q=b\bmod m\}\)。有
\[
                 \sum_{q\in\mathcal Q}\log(q+1)
                             =(1+o(1))X/\varphi(m).
\]
把 \(\log(q+1)\) 写成所有整除它的素幂 \(r^e\) 的 \(\log r\) 之和。\(e\ge2\) 的总贡献为 \(o(X)\)。事实上对于 \(r^e\le X^{1/3}\)，在有相容剩余的 \(\mathrm{lcm}(m,r^e)\) 模数下用区间 Brun–Titchmarsh 并利用 \(\sum_{r,e\ge2}\log r/\varphi(r^e)<\infty\)，得到 \(O_m(X/\log X)\)。更大素幂用 \(2X/r^e+1\) 估计：前项为收敛级数的尾乘 \(O(X)\)，后项求和 \(O(\sqrt X\log^2X)\)。\(r\mid m,\ e=1\) 的有限项也是 \(O_m(X/\log X)\)。

令 \(D=X^{1/2}(\log X)^{-B_0}\)，取足够大的固定 \(B_0\)。其余 \(r\le D\) 的贡献是
\[
 \frac{\operatorname{Li}(2X)-\operatorname{Li}(X)}{\varphi(m)}
                 \sum_{\substack{r\le D\\r\nmid m}}\frac{\log r}{r-1}
              +o(X)=\bigl(\tfrac12+o(1)\bigr)\frac{X}{\varphi(m)}.
\]
确实每个 \(r\) 对应模 \(mr\) 的一条可逆剩余类，Bombieri–Vinogradov 的误差绝对值求和后即使再乘 \(\log X\) 仍为 \(o(X)\)。对 \(D<r\le X^\theta\)，区间 Brun–Titchmarsh 给出上界
\[
 \frac{2X}{\varphi(m)}
       \sum_{D<r\le X^\theta}
           \frac{\log r}{(r-1)\log(X/(mr))}
 \le \left(\frac{2(\theta-1/2)}{1-\theta}+o(1)\right)
                        \frac{X}{\varphi(m)} .
\]
这里用了 \(\sum_{r\le y}\log r/(r-1)=\log y+O(1)\)。因 \(\theta<3/5\)，系数严格小于 \(1/2\)，所以 \(r>X^\theta\) 的总贡献 \(\gg_\theta X\)。单颗 \(q\) 给这些因子的对数总贡献不超过 \(\log(2X+1)\)，故有 \(\gg_\theta X/\log X\) 颗 \(q\) 含如此大的素因子 \(p\mid q+1\)。此时 \(p>6\sqrt q\) 对充分大 \(X\) 成立。由 \(q=83\bmod168\) 得 \(q=-1\bmod21,\ (2/q)=-1\)，且 \(p>7\)，故 (7) 全部成立。

固定 \(X^\theta<p\le X^{(1+\theta)/2}\) 时，Brun–Titchmarsh 在模 \(p\) 给 \(\ll_\theta X^{1-\theta}/\log X\) 个相应的 \(q\)。\(p>X^{(1+\theta)/2}\) 时，平凡计数 \(O(X^{(1-\theta)/2}+1)\) 更小。除去这些重复便得所称不同指数个数。这个计数既不约束 \(p\) 的不规则指标，也不给相应纯域二类群的上界。若在 (7) 的一项实际应用中纯域严格二秩已至少三，则 (8) 不会给出矛盾。

[仿射范数系数、分歧素范数与辅助素有限核验](verify_first_case_affine_class_norms.py)

## 5. 单位实符号与 \(p\) 上素的具体理想

当 \(h=(p-1)/d\) 为偶数时，\(K_d\) 完全实，每个实位在 \(E_d\) 恰有一个实延拓，余者是复共轭对（\(X^p-2\) 只有一个实根）。这给出两域实位的自然双射。任意 \(\eta\in\mathcal O_{E_d}^\times\) 在这 \(d\) 个实位的符号，逐项等于 \(N_{E_d/K_d}\eta\) 的符号，因为每对复嵌入的乘积为正。反向由底域单位延拓取得。因此两域的单位符号子群**恰相等**。\(h\) 奇时两域均全虚。对 (5) 用到的子序单位也一样：每个 \(K_d\) 单位在 \(E_d\) 全部 \(p\) 上素的剩余相同，故延拓即属于 \(R(E_d)^\times\)。因而单纯多加实圆分子域，不能改善这里的单位实符号秩。实际上 (4) 同样适用于窄类群，因为理想范数保持全正主理想，在 \(L\) 的唯一实位又可用 \(-1\) 改变符号。

对于 (6) 可给出纯整数支撑。设 \(e=\mathrm{ord}_p(2)\)，\(c=v_p(\Phi_e(2))\ge2\)，\(U=\Phi_e(2)/p^c\)。\(p\ge11\) 保证 \(e>1\)。在 \(L\) 中 \(\mathrm N\Phi_e(\alpha)=\Phi_e(2)\)，每颗 \(r\mid U\) 只出现在一次素 \(\mathfrak a_r=(r,\alpha-2)\) 上，重数为 \(v_r(U)\)：\(\alpha^p=2\) 在 \(\mu_e\) 中的根就是 \(2\)，因为 \(p=1\bmod e\)，而 \(r\nmid2p\) 处多项式可分。对 \(p\) 的两上素，\(\mathfrak p_1\) 中取 \(\alpha=\alpha_0\zeta_p\)，其中 \(\alpha_0\in\mathbf Q_p,\ \alpha_0^p=2,\ \alpha_0=2\bmod p\)。\(\Phi_e\) 模 \(p\) 在 \(2\) 是单根，\(\Phi_e(2)\) 被 \(p^2\) 整除，\(\alpha-2\) 在 \(\mathfrak p_1\) 的赋值为一，故 \(v_{\mathfrak p_1}(\Phi_e(\alpha))=1\)。用范数得另一颗 \(\mathfrak p_0\) 的赋值为 \(c-1\)。因此
\[
     [\mathfrak p_1]=\sum_{r\mid U}\big(v_r(U)\bmod2\big)[\mathfrak a_r]
                                   \quad\text{在 }\mathrm{Cl}(L)/2.   \tag{9}
\]
将 (9) 与 §2 的 Hecke 定理结合，可见右端这组显式一次素的加权和**恒为零**。因此只计算这一个普通类群乘积，无法识别坐标重合。要判断重合所需的环类秩跳跃，须保留两颗 \(p\) 上素处的单位剩余平方类信息。[圆分多项式的结式及标记一次素，§6](FIRST_CASE_COLLISION_QUADRATIC_TWISTS_AND_FIXED_NORM_TESTS.md)

例如 \(p=1093\) 时 \(e=364\)，且
\[
 \Phi_{364}(2)=1093^2\cdot4733\cdot8861085190774909\cdot556338525912325157 .
\]
后三个因子都是素数。它们在 \(L=\mathbf Q(\sqrt[1093]{2})\) 中由 \(\bar\alpha=2\) 标记的三个一次素的乘积，必为普通理想类的平方。这一具体关系不使用费马点。[整数分解、素性及三处剩余根的复算](verify_first_case_affine_class_norms.py)
