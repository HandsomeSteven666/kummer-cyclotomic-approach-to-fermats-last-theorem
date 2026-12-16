# 三组余因子字符的共同范数域与原整数的最高圆分层

设 \(p\ge5\) 为素数，\(a,b,c\) 为两两互素的非零整数，\(a^p+b^p+c^p=0\)。在第一情形，三个整数 \(a+b,b+c,c+a\) 都是同一个有理阿贝尔域的全局元素范数。在第二情形 \(p\mid c\)，同样得到 \(a+c,b+c\) 的共同范数域。所取的域包含全部三个权一余因子字符，且在 \(v_p(c)=3\) 时次数恰为 \(p^5\)。下面决定任意一项在整座圆分塔中能到达的最高层，并证明在最低深度这两个和都恰好停在第二层。

## 1. 域与两种情形的输入

令 \(Q_k\) 为 \(\mathbf Q(\zeta_{p^{k+1}})\) 中唯一的 \(p^k\) 次子域，\(Q_0=\mathbf Q\)。设 \(T\) 是原三条边的有理权一字符域的合成。在第一情形取循环边 \((A_i,B_i)=(a,b),(b,c),(c,a)\)，从
\(\zeta^{-2\lambda_i}(B_i+\zeta A_i)/(B_i+\zeta^{-1}A_i)\) 取规范化的权一根，其中 \(\lambda_i=A_i/(A_i+B_i)\bmod p\)。在第二情形沿用两侧及中央的 \(\chi_a,\chi_b,\chi_0\)。零字符不增加扩张。置
\[
 F_k=Q_kT,\qquad V=\operatorname{Gal}(T/\mathbf Q),\qquad r=\dim_{\mathbf F_p}V\le3 .
 \tag{1}
\]
各非零字符在 \(p\) 不分歧，导子两两互素。一个余因子根中的素 \(s\) 在其字符中分歧当且仅当 \(p\nmid v_s(W)\)。三组导子素均为 \(1\bmod p^2\)。后一同余来自相位 \(-A/B\) 在该素处恰有阶 \(p\)，且由另两个线性和的整数根或对应的侧分解得到它是 \(p\) 次剩余。因为 \(Q_k\) 在 \(p\) 全分歧，
\(\operatorname{Gal}(F_k/\mathbf Q)=C_{p^k}\oplus V\)。记 \(N_L=N_{L/\mathbf Q}(L^\times)\)，只讨论非零元素。[三字符的构造与精确导子，第 4、6 节](FERMAT_DIAGONAL_PRIMES_AND_KUMMER_CHARACTERS.md) · [整数分解与权一投影，第 1–4 节](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 2. 所有有理 \(p\) 次幂的精确范数判据

对每个 \(k\ge1\) 和 \(y\in\mathbf Q^\times\)，有
\[
                    \boxed{\quad y^p\in N_{F_k}\quad\Longleftrightarrow\quad
                                y\in N_{Q_{k-1}}.\quad}                    \tag{2}
\]
证明也适用于满足 §1 分歧条件的任意 \(T\)。先说明两个全局步骤。

**双循环 \(p\) 次扩张中的幂。** 设 \(L=BC\) 是数域 \(K\) 上的 \(C_p\times C_p\) 扩张，\(B,C\) 是不同的 \(p\) 次子域。则 \(K^{\times p}\subset N_{L/K}L^\times\)。取 \(\tau\) 生成 \(\operatorname{Gal}(B/K)\)。在 \(w\mid v\) 记 \(\psi_w\) 为 \(L/B\) 的当地 Artin 映射，值群嵌入 \(\mathbf F_p=\operatorname{Gal}(C/K)\)。它等于 \(C/K\) 的当地映射复合 \(N_{B_w/K_v}\)。对 \(y\in K^\times\)，若 \(v\) 不在 \(B\) 分裂，则 \(\psi_w(y)=0\)，因为当地次数为 \(p\)。若 \(v\) 分裂，把各位排为 \(w_i=\tau^{-i}w_0\)，则 \(\psi_{w_i}(y)=u_v\) 与 \(i\) 无关。

在这个分裂轨道指定 \(d_{w_i}=-iu_v\)，在其余位指定零。每个指定值都在当地像中，只有有限多项非零。每个轨道内的和是 \(-p(p-1)u_v/2=0\)，这里用到 \(p\) 为奇数。由 \(L/B\) 的全局互反，可取 \(z\in B^\times\) 同时满足 \(\psi_w(z)=d_w\)。具体地，把指定值提升为一个伊代尔，其总 Artin 像为零，故它等于一个主伊代尔乘一个范数伊代尔。于是 \(y\,\tau(z)/z\) 在 \(B\) 的每一处都是 \(L/B\) 的当地范数。循环扩张的 Hasse 范数定理给出一个全局原像。再对 \(B/K\) 取范数便是 \(y^p\)。[全局互反的范数核](https://kskedlaya.org/cft/sec_existence.html) · [循环扩张的 Hasse 范数定理](https://kskedlaya.org/cft/sec_ideles-cohom2.html)

**在合成域中检测全局障碍。** 对有理阿贝尔扩张 \(L\)，令
\[
 {\cal K}(L)=
 \bigl(\mathbf Q^\times\cap N_{L/\mathbf Q}\mathbb A_L^\times\bigr)/N_L,\qquad
 {\cal K}(L)\simeq
       \bigwedge\nolimits^2 G\,\big/\sum_v
       \operatorname{im}\bigl(\bigwedge\nolimits^2 D_v\longrightarrow\bigwedge\nolimits^2 G\bigr),
 \tag{3}
\]
其中 \(G=\operatorname{Gal}(L/\mathbf Q)\)，\(D_v\) 是分解群。所需的函子性是，往子域送同一个有理数的范数类，在 (3) 上恰由商映射的外平方给出。Tate 的描述及 Pollio 引理 11 给出这两项事实。[Tate 的定理及外平方计算，定理 6.1、引理 6.4](https://arxiv.org/pdf/1508.02518#page=34) · [Pollio，引理 11](https://arxiv.org/pdf/1307.5156#page=5)

记 \(\bar e\) 为 \(C_{p^k}/pC_{p^k}\) 的标准基，\(d\) 为相应的对偶字符。对 (1)，外平方映到
\(\bigwedge^2(\mathbf F_p\bar e\oplus V)\) 是同构，因为每一个含 \(V\) 的张量因子已被 \(p\) 杀掉。在 \(p\) 以外的分歧素，圆分坐标模 \(p\) 为零，故当地外平方的像落入 \(\bigwedge^2 V\)，记这些像的总和为 \(S\)。在 \(p\) 处惯性仅来自圆分域，\(T\) 不分歧。写 \(u_p\in V\) 为该处的算术 Frobenius，当地外平方贡献直线 \(\langle\bar e\wedge u_p\rangle\)，允许为零。所有其余处的分解群都是循环群。因此全体当地外平方之和的零化子为
\[
       d\wedge u_p^\perp\ \oplus\
       \{H\in\textstyle\bigwedge^2 V^\vee:H(S)=0\}.                    \tag{4}
\]
第一项可取由 \(d\wedge\alpha\) 组成的基。因 \(\dim V\le3\)，第二项的每个非零交错二形式均可写成 \(\alpha\wedge\beta\)（其秩为二）。每个这样的可分解基向量给 \(\operatorname{Gal}(F_k/\mathbf Q)\) 的一个二维初等商，并在所有当地分解群上外平方为零。由 (3) 的函子性，\({\cal K}(F_k)\) 到这些双循环子域障碍群的积的映射是单射，因为其对偶像包含 (4) 的一组基。

现在给定 \(y\)。对每个有理位，当地 Artin 像 \(g=(t,v)\in C_{p^k}\oplus V\) 满足 \(pg=0\) 当且仅当 \(t=0\bmod p^{k-1}\)。故 \(y^p\) 处处是 \(F_k\) 的当地范数，当且仅当 \(y\) 处处是 \(Q_{k-1}\) 的当地范数。这也是 \(y\in N_{Q_{k-1}}\) 的充要条件。在成立时，\(y^p\) 在上述每个双循环子域中已有全局原像。单射给出它在 \(F_k\) 的全局原像，证毕。\(k=1\) 与 \(r=0\) 也包含在证明内。

## 3. 原整数的最高层与第二情形的加法限制

对有理非零 \(y\) 定义
\[
 H_p(y)=\min_{\ell\ne p,\ v_\ell(y)\ne0}
       \bigl(v_p(\ell^{p-1}-1)+v_p(|v_\ell(y)|)\bigr),\qquad
 \min\varnothing=+\infty .
 \tag{5}
\]
于是 \(y^p\in N_{F_k}\) 当且仅当 \(k\le H_p(y)\)。在 \(\ell\ne p\)，不分歧的圆分 Frobenius 由 \(\log_p(\ell^{p-1})/[p(p-1)]\) 给出，其赋值为 \(v_p(\ell^{p-1}-1)-1\)。当地范数条件正是乘以 \(v_\ell(y)\) 后在 \(C_{p^{k-1}}\) 为零。所有这些条件一旦满足，主元互反给出 \(p\) 处条件，实位分裂。结合 (2) 得 (5)。特别地，所有层均通过的 \(y\) 恰为 \(\pm p^j,\ j\in\mathbf Z\)。

取第二情形 \(p\mid c\)，写 \(a+c=m^p,\ b+c=v^p,\ h=v_p(c)\ge3\)。每个 \(\ell\mid m v\) 都有 \(\ell^{p-1}=1\bmod p^2\)，因为 \(m\mid b,\ v\mid a\)，这也是侧和逐素分裂定理的结论。由 (5)，
\[
        a+c,\ b+c\in N_{F_2},\qquad
          2\le\min(H_p(m),H_p(v))\le h-1 .                           \tag{6}
\]
上界直接用同一组三个整数。置 \(s=a+b\)，由 LTE 得 \(v_p(s)=ph-1\)。又 \(-m/v\equiv1\bmod p\) 且
\[
     (-m/v)^p=1-\frac{s+2c}{b+c},\qquad v_p(-m/v-1)=h-1.
\]
若两个和均在 \(N_{F_k}\)，则 \(m,v\in N_{Q_{k-1}}\)。它们在 \(p\) 是单位，局部圆分互反给出 \(m^{p-1},v^{p-1}\equiv1\bmod p^k\)。两者相除可知 \(k\le h-1\)。因此至少有一颗 \(\ell\mid mv\) 达到 (5) 中不超过 \(h-1\) 的值。两根互素，整素的重数可直接取 \(v_\ell(mv)\)。

当 \(h=3\)，有更精确的
\[
       H_p(m)=H_p(v)=2,\qquad [F_2:\mathbf Q]=p^5 .                  \tag{7}
\]
由中央余因子互反 \(a^{p-1},b^{p-1}\equiv1\bmod p^4\)，而 \(v_p(c)=3\)，故 \((a+c)^{p-1}-1,(b+c)^{p-1}-1\) 的赋值均恰为三。再用 LTE 得 \(m^{p-1}-1,v^{p-1}-1\) 的赋值均为二。两项分别不能进入 \(N_{F_3}\)。由 (5)，在 \(m,v\) 的各自支撑中都存在 \(\ell\) 满足 \(v_p(\ell^{p-1}-1)=2,\ p\nmid v_\ell(mv)\)。三字符此时独立，给出所列域次。同一个 \(F_2\) 中还存在 \(a^p,b^p\) 的范数原像，因为两个 \(p\) 单位坐标的所有素因子均有同一模 \(p^2\) 同余。[中央余因子互反与第三位，式 (8)–(9)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [Furtwängler 逐素同余，Gras–Quême](https://arxiv.org/pdf/1103.4692#page=17)

相反，\(h=3\) 时 \(a,b\) 在 \(\mathbf Q^\times/N_{F_2}\) 的类都有阶 \(p\)。例如对 \(a\)，侧余因子 \(W_b\) 中有 \(q\) 使 \(p\nmid v_q(W_b)\) 且 \(v_p(q-1)=2\)。线性因子与余因子互素，故 \(v_q(a)=v_q(W_b)\)。在 \(Q_2\) 中此 \(q\) 的剩余次数为 \(p\)，于是 \(a\) 在该处就不是范数。对 \(b\) 用 \(W_a\)。这把 \(a\mapsto a+c,\ b\mapsto b+c\) 的改变同时定位在两组不同的实际素上。

### 3.1 两个范数之和及另加温和分歧的效果

仍取第二情形。两项 \(a^p,b^p\) 都在 \(N_{F_2}\)。它们之和 \(-c^p\) 是否也在其中，有完全由原重数给出的答案。写 \(p(a+b)=n^p,\ R=|c/n|\)，则
\[
 \begin{split}
 a^p+b^p\in N_{F_2}
 &\ \Longleftrightarrow\ p(a+b)\in N_{F_2}\\
 &\ \Longleftrightarrow\
    p\mid v_q(c)\quad\text{对每个 }q\mid c,\ q\ne p,\
                                  q^{p-1}\ne1\bmod p^2 .
 \end{split}                                                        \tag{7a}
\]
因为 \(R\) 的每颗素均为 \(1\bmod p^2\)，(5) 给 \(R^p\in N_{F_2}\)。再用 \(c^p=\pm n^p R^p\) 和 (5) 即得两条等价。对末行的每个 \(q\) 有 \(q\mid a+b\)，且 \(v_q(a+b)=p v_q(c)\)，因为 \(q\nmid R\) 而 \(n^p=p(a+b)\)。特别地，前稿给出的 \((p,q)=(37,73),(59,353),(67,401),(157,313)\) 已各自强迫 \(q\mid c\) 且 \(q^{p-1}\ne1\bmod p^2\)。若相应的范数和仍是全局范数，则 \(p^2\mid v_q(a+b)\)；若 \(p\nmid v_q(c)\)，这一颗指定素就阻止该范数和。这把辅助素的整除性直接接到了同一条加法等式。[四颗指定坐标素与其原重数](FERMAT_NEGATIVE_AUXILIARY_PRIMES_AND_COORDINATE_DIVISIBILITY.md)

对 (7) 还可允许改变数域。若 \(L/\mathbf Q\) 是在 \(p\) 的惯性阶为 \(p^j\) 的循环 \(p\) 扩张，局部互反在 \(\mathbf Z_p^\times\) 上的核恰为 \(\mu_{p-1}(1+p^{j+1}\mathbf Z_p)\)。事实上其主单位群是单生成的 \(\mathbf Z_p\)，给定指数的开子群唯一。因此只要 \(a+c,b+c\) 同时是 \(L\) 的全局范数，两者之比 \((m/v)^p\) 的主单位部分 \((-m/v)^p\) 就具有深度至少 \(j+1\)，从 §3 的精确差式得 \(j\le h-1\)。在 \(h=3\) 时两项各自都排除 \(j\ge3\)，即使允许在任意其他素处分歧。这一上界针对 \(p\) 的惯性阶，(7) 中实现范数的合成域本身可以有更大的全局次数。

## 4. 第一情形的三个线性和

取 \(p\nmid abc\)。写 \(M_a^p=b+c,\ M_b^p=c+a,\ M_c^p=a+b\)。每个 \(M_D\) 整除对应的 \(D\)，每颗坐标素均有 \(\ell^{p-1}=1\bmod p^2\)。因此
\[
   a+b,\ b+c,\ c+a,\ a^p,\ b^p,\ c^p\ \in N_{F_2},\qquad
   k_{\rm all}=\min_D H_p(M_D) .                                     \tag{8}
\]
这里 \(k_{\rm all}\) 是三个和同时成为 \(F_k\) 范数的最高层。设 \(\omega\) 为 Teichmüller 提升，\(\Omega=\omega(a)+\omega(b)+\omega(c)\)。若 \(\Omega\ne0\)，有
\[
       2\le k_{\rm all}\le v_p(\Omega)-2
       \le \left\lfloor\varphi(d)\log_p 3\right\rfloor-2,\qquad
       d=\operatorname{lcm}\bigl(\operatorname{ord}_p(b/a),\operatorname{ord}_p(c/a)\bigr).
 \tag{9}
\]
事实上，三和均在 \(N_{F_k}\) 时，各 \(M_D^{p-1}\equiv1\bmod p^k\)。故 \(S-D=M_D^p\equiv-\omega(D)\bmod p^{k+1}\)，其中 \(S=a+b+c\)，从而 \(2S\equiv-\Omega\bmod p^{k+1}\)。从 \(p\mid S\) 开始，假如 \(p^j\mid S,\ j\le k+1\)，则 \(D\equiv\omega(D)\bmod p^j\)，费马等式给出 \(\Omega\equiv0\bmod p^{j+1}\)。在 \(j<k+1\) 时上述线性同余再给 \(p^{j+1}\mid S\)。归纳至 \(j=k+1\) 证明第一条上界。非零整数范数 \(N_{\mathbf Q(\mu_d)/\mathbf Q}(\Omega/\omega(a))\) 在绝对值上至多为 \(3^{\varphi(d)}\)，且被 \(p^{v_p(\Omega)}\) 整除，因为 \(p\) 在该域完全分裂。此即最后一条上界。三个单位根和恰为零当且仅当两个比是两个不同的本原三次根，这由在复平面取绝对值得到。此时 (5)、(8) 仍逐素决定最高层。[三个整数幂与逐素同余，第 3 节](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

对原第一情形整数，上述三次根例外已被排除。Granville–Monagan 引理 13 对允许的 \(-b/a\bmod p\) 排除阶六，论文所设下界以下的指数已有独立的第一情形有限覆盖。因此 (9) 给所有尚需考察的原三元组一个有限上界。一颗实现 (8) 最小值的素必整除某个真实线性和的整数根，其原重数和圆分数字同时受 (5)、(9) 限制。[小阶引理的假设及有限覆盖](FIRST_CASE_CYCLIC_CUBIC_UNITS.md) · [Granville–Monagan，引理 13](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=13)

特别地，\(-a^p/c^p,-b^p/c^p\) 是同一 \(F_2\) 的两个全局范数，其和为一。第二情形要得到同一个范数等式，恰须 (7a)，因为 \(a^p,b^p\) 已经是范数。

还可确定 (4) 中来自原三条边的关系数。设三条 \(\theta_i\) 均非零，按循环边编号。记 \(t\) 为三组有效支撑中含有 \(q\not\equiv1\bmod p^3\) 者的组数，\(\delta=1\) 若 \((\theta_i(p))_i\ne0\)，否则 \(\delta=0\)。则
\[
                       \dim_{\mathbf F_p}{\cal K}(F_k)=6-t-\delta
                         \qquad(k\ge1).                                \tag{10}
\]
以 \(e_i\) 表示对应各字符的对偶基。第 \(i\) 组有效素处惯性为 \(e_i\) 线，其余两字符的 Frobenius 坐标是 \(2\kappa(q)(1-\lambda_{i+1},-\lambda_{i+2})\)，下标按三循环，\(\kappa(q)=(q^{p-1}-1)/[(p-1)p^2]\bmod p\)。这是因为该边的对面坐标为零，其余未校正的两个共轭比分别约化为 \(\zeta^2,1\)，在各共轭处同样成立。按 \(e_1\wedge e_2,e_2\wedge e_3,e_3\wedge e_1\) 排列，三种可能当地行去掉公因子 \(2\kappa(q)\) 为
\[
 \begin{pmatrix}
 1-\lambda_2&0&\lambda_3\\
 \lambda_1&1-\lambda_3&0\\
 0&\lambda_2&1-\lambda_1
 \end{pmatrix}.
\]
由于 \(\prod\lambda_i=\prod(1-\lambda_i)=-1\bmod p\)，行列式为 \(-2\)，每个出现的方向都贡献一个独立条件。在 \(p\) 再加上 (4) 的一行便得 (10)。对第二情形的精确四个障碍，以及 \(a-c,b-c\) 的逐素与全局判据，见[原坐标差的范数障碍](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md)。

## 5. 任意有理数在高层的范数，以及两座侧域的合成

对任意 \(k\ge1\) 有完整的范数群交公式
\[
                       N_{F_k}=N_{F_1}\cap N_{Q_k}.                    \tag{11}
\]
从 \(F_k\) 到 \(F_1\) 的群投影在外平方上为同构，每个当地分解群又满射到它的像，故 (3) 给 \({\cal K}(F_k)\to{\cal K}(F_1)\) 为同构。若 \(x\) 属于右侧，它在两个子域均处处为当地范数。局部阿贝尔互反表明，它在合成域 \(F_k=F_1Q_k\) 的每个当地 Artin 像也为零。其全局障碍映到 \({\cal K}(F_1)\) 为零，故自身为零。逆向由范数传递性成立。因此，对已经进入 \(N_{F_1}\) 的任何有理数 \(x\)，它仍为范数的最高层恰为 \(H_p(x)-1\)，以 \(+\infty-1=+\infty\) 约定。所有层范数群的交为 \(\{\pm p^j:j\in\mathbf Z,\ p^j\in N_{F_1}\}\)，且必含所有 \(\pm p^{pj}\)。有限层新出现的障碍只来自同一个有理数在 \(Q_k\) 的逐素检验。

在第二情形 \(h=3\)，令 \(L=E_aE_b\)，其中 \(E_D\) 由 \(\Lambda-p\chi_D,\chi_*\) 给出，\(\chi_*=\chi_a-\chi_b-\chi_0\)。除公共子域 \(M=Q_1K_*\) 外，令 \(B_0=Q_1K_0\)，其中 \(K_0\) 对应中央余因子字符 \(\chi_0\)。则
\[
 N_L=N_{E_a}\cap N_{E_b}\cap N_{B_0},\qquad
             [\,N_{E_a}\cap N_{E_b}:N_L\,]=p.                         \tag{12}
\]
事实上 \(L\) 的群型为 \((p^2,p,p)\)，其两个温和字符方向可取 \(\chi_b-\chi_a,\chi_0\)。按此顺序，原温和惯性基 \(e_a,e_b,e_0\) 分别投为 \((-1,0),(1,0),(0,1)\)。坐标差稿式 (1) 的第一行投为 \((-1,0)\wedge(2,-1)\ne0\)。圆分分量在温和分歧素处分解群的外平方像中恒为零，且三温和字符在 \(p\) 分裂。因此 \({\cal K}(L)^\vee\) 恰由 \(d\wedge\chi_*,d\wedge\chi_0\) 张成，其中 \(d\) 是 \(Q_1\) 的字符，\(K_*\) 是 \(\chi_*\) 的域。这两个障碍分别由 \(M,B_0\) 检测。若 \(x\) 在 \(E_a,E_b\) 均为全局范数，则它在 \(L\) 处处为当地范数，且在 \(M\) 的障碍已为零。再通过 \(B_0\) 就是 \(L\) 的全局范数。反向用子域关系。由坐标差稿第 2 节，\({\cal K}(E_a),{\cal K}(E_b)\) 到 \({\cal K}(M)\) 均为同构，所以从 \({\cal K}(L)\) 投到前两个群的共同核恰有阶 \(p\)。该核的每个类都由一个在两座侧域各自为全局范数的有理数代表，这给出精确指数。对于原解，两侧和因已在 \(N_{F_2}\) 而必通过这项额外检验。[逐素分解群、公共子域及中心判据](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md)


<a id="relative-genus-classes-and-the-original-omega-component"></a>

## 6. 相对亏格类和原圆分域的圆分特征分量

在第一或第二情形的同一假设本原整数点上，取 (H89)、(H99) 的条件。记 \(S_0=\{q_s,r_s:1\le s\le3\}\)，对 \(v\in S_0\) 置 \(k_v=v_p(v-1)>0\)，并置 \(D=\max_{v\in S_0}k_v\)、\(F=\mathbf Q(\zeta_{p^m})\)、\(m\ge\max(2,D)\)。取 (H99) 的辅助素数 \(\lambda\equiv1\bmod p^{m+D}\)。扩张 \(M'/\mathbf Q\) 阿贝尔，\(G=\mathrm{Gal}(M'/F)=\langle\tau\rangle\) 的阶为 \(p^D\)。在 \(F\) 上，六个 \(v\in S_0\) 的惯性阶分别为 \(p^{k_v}\)，\(\lambda\) 的惯性阶为 \(p^D\)，此外处处不分歧。设 \(X=\mathrm{Cl}(M')\{p\}\)、\(X_G=X/(\tau-1)X\)，并设 \(Q=\ker(N:X\to\mathrm{Cl}(F)\{p\})/(\tau-1)X\)。于是 \(Q\) 为普通类群余不变量群 \(X_G\) 的子群。\(\mathrm{Gal}(F/\mathbf Q)\) 的泰希米勒子群 \(\Delta\) 通过提升自同构作用于 \(X_G\)，不同提升之差在余不变量中消失。记 \(\omega\) 为 \(\Delta\) 在 \(p\) 幂次单位根上的特征。[三个指定素数对 (H89) 及辅助素数的选择 (H99)](INDEPENDENT_PROOF_GAP_AUDIT.md#six-residue-conditions-for-the-conjugate-quotients)

**精确群结构。** 记 \(S\) 为 \(F\) 中位于这七个有理素数之上的素理想集合，\(I_w\subset G\) 为惯性群，\(\rho_w:F_w^\times\to G\) 为按加法书写的局部 Artin 映射。相对亏格群满足
\[
 Q \simeq
 \frac{\ker(\bigoplus_{w\in S} I_w\xrightarrow{\ \sum\ }G)}
      {\rho(\mathcal O_F^\times)},\qquad
 \rho(\varepsilon)=(\rho_w(\varepsilon))_{w\in S}.
\]
事实上，取类群范数核中一个类的理想代表，其范数为 \((\alpha)\)。各有限处的赋值均为当地剩余次数的倍数，故 \(\rho_w(\alpha)\) 属于惯性群，在 \(S\) 外为零。互反律给出各分量之和为零。更换生成元只使 \(\alpha\) 乘以单位，给上层代表乘主理想只使 \(\alpha\) 乘以元素范数。若所得向量在单位像中，则可把生成元改为处处局部范数。循环扩张的 Hasse 范数定理使之成为全局元素范数。将理想代表除以相应主理想后，理想范数为一。在每个素理想轨道上，代表各重数之和便为零，故代表属于 \((\tau-1)I_{M'}\)，其中 \(I_{M'}\) 为分式理想群。反之，给定惯性群中的零和向量，逐处提升为局部单位，在 \(S\) 外取 1。由全局 Artin 互反律，此伊代尔为主伊代尔 \(\alpha\) 乘以一个范数伊代尔。于是 \(\alpha\) 的各赋值都满足理想范数的整除条件，取 \((\alpha)\) 的理想原像即可恢复给定向量。这一论证对整个类群成立，右侧为 \(p\) 群，故同样给出上述 \(p\) 部分。[全局 Artin 互反律](https://www.math.ucla.edu/~sharifi/notes/algnum-ch10.html) · [循环扩张的 Hasse 范数定理，Milne，VIII.3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

其 \(\omega\) 分量为
\[
 Q^\omega \simeq
 \left(\bigoplus_{v\in S_0}(C_{p^{k_v}})^{p^{k_v-1}}
       \ \oplus\ (C_{p^D})^{p^{m-1}}\right)
   \big/ \langle\rho(\zeta_{p^m})\rangle .
\]
作为抽象群，这等于从六个指定素数中某个深度为 \(D\) 的直和项删去一个 \(C_{p^D}\)。事实上，\(\Delta\) 在 \(G\) 上作用平凡，求和在 \(\omega\) 分量上自动为零。每个 \(v\in S_0\) 在 \(F/\mathbf Q\) 中的分解群都是 \(p\) 群，故其上每个 \(\Delta\)-轨道均自由。剩余次数为 \(f_v=p^{m-k_v}\)，所以有 \(p^{k_v-1}\) 个自由轨道。\(\lambda\) 完全分裂，故其上有 \(p^{m-1}\) 个轨道。阿贝尔群 \(\mathrm{Gal}(M'/\mathbf Q)\) 的共轭作用固定惯性群元素，因此每个轨道在 \(\omega\) 分量恰贡献一个 \(C_{|I_w|}\)。对任意全局单位 \(\varepsilon\)，代数单位 \(\varepsilon/\bar\varepsilon\) 的各无穷处绝对值均为一，故为单位根。因 \(p\) 为奇数，全局单位像的负部由 \(\rho(\zeta_{p^m})\) 生成，特征为 \(\omega\)。对 \(v\in S_0\)，由 \(v_p(v^{f_v}-1)=m\) 和温和局部互反律，\(\zeta_{p^m}\) 的像生成阶为 \(p^{k_v}\) 的剩余单位商。在 \(\lambda\) 处，该单位根在剩余域中已是 \(p^D\) 次幂。故单位像在某个深度为 \(D\) 的原指定素数直和项中给出本原生成元。

**原圆分域的理想类。** 各层均有 \(\mathrm{Cl}(\mathbf Q(\zeta_{p^m}))\{p\}^\omega=0\)。在 \(m=1\) 时，若此分量非零，类域论给出一个不分歧循环 \(p\) 次扩张，其伽罗瓦群上的 \(\Delta\) 作用特征为 \(\omega\)。取值于 \(\mu_p\) 的库默尔配对使其被开方元素张成的直线具有平凡特征。每个不变幂类均有有理代表元，方法是取范数后再取指数 \(p-1\bmod p\) 的逆元次幂。不分歧要求该代表元在 \(\mathbf Q(\zeta_p)\) 中的所有赋值被 \(p\) 整除。因有理素数的分歧指数为 1 或 \(p-1\)，其有理赋值也全被 \(p\) 整除，故代表元已是有理数的 \(p\) 次幂，矛盾。对 \(m>1\)，将上面的亏格公式用于 \(F/\mathbf Q(\zeta_p)\)。唯一分歧素理想完全分歧，故惯性求和的核为零，类群余不变量上的范数单射。由首层结论，其 \(\omega\) 分量为零。有限 \(p\) 群的 Nakayama 引理给出所求结论，因模 \(p\) 后生成元减一是幂零算子。

因此 \(Q^\omega=X_G^\omega\)。对 (H99) 的三个理想写 \(\mathrm N\mathfrak c_i=(u_i)\)、\(h_i=u_i/\bar u_i\)。由 (H96) 的带符号余类以及 (H99) 对辅助素数的选择，\([\mathfrak c_i/\bar{\mathfrak c_i}]\) 的向量在 \(w\mid q_s,r_s\) 分别为 \((J_i+\mathbf1_{i=s})\rho_w(\zeta_{p^m})\)、\((J_i-\mathbf1_{i=s})\rho_w(\zeta_{p^m})\)，在 \(\lambda\) 上全为零。系数只依赖有理素数，故这些类本身均具有特征 \(\omega\)。它们的非零组合不能由 \(\mathrm{Cl}(F)\{p\}\) 中的类扩张产生，因为理想扩张再取余不变量与 \(\Delta\) 作用可交换，而此映射的 \(\omega\) 像为零。这也适用于原始费马因子 \(x+\zeta_p y\) 归一化后经理想分解得出的 \(\mathfrak a^p\)，将其理想类 \([\mathfrak a]\) 及群环平移扩张至 \(F\) 后仍受同一限制。这就确定了两种情形中辅助域类的来源以及经普通理想类下降的界限。

**原生成元的赋值。** 在添加 \(M'\) 前的 \(F\) 中也可得到结论。设 \(e_\omega=(p-1)^{-1}\sum_{\delta\in\Delta}\omega(\delta)^{-1}\delta\)，在三份支撑的 \(\Delta\)-轨道并集的 \(p\) 进除子格中置 \(Y_i=e_\omega\operatorname{div}(h_i)\)。则 \(Y_1,Y_2,Y_3\) 生成饱和的秩三自由子模。设 \(\sum n_iY_i=0\bmod p\)，将 \(e_\omega\bmod p\) 提升为 \(\Theta\in\mathbf Z[\Delta]\)。则 \(\alpha=\prod h_i^{n_i\Theta}\) 的主理想为 \(p\) 次幂。把 \((\alpha)=\mathfrak a^p\) 的此类元素模 \(p\) 次幂映至 \(\mathrm{Cl}(F)[p]\) 中的 \([\mathfrak a]\)，其核为单位模幂。\(\alpha\) 的幂类具有特征 \(\omega\)，由已证的原类群消失及 CM 单位的计算，可写 \(\alpha=\zeta_{p^m}^a b^p\)，其中 \(b\in F^\times\)。在 \(w\mid q_s,r_s\) 的阶 \(p\) 剩余单位商中，其相对于 \(\zeta_{p^m}\) 的指数分别为 \(\sum_i J_i n_i+n_s\)、\(\sum_i J_i n_i-n_s\)。这是因为所有共轭均满足以共轭单位根替换原根的同一余类公式，且 \(\Theta\) 在单位根模 \(p\) 次幂上作用为恒等。两个指数皆应等于 \(a\bmod p\)，故每个 \(n_s=0\bmod p\)。模 \(p\) 线性无关即给出饱和性。特别地，可在三个不同 \(\Delta\)-轨道选出赋值矩阵的 \(p\) 进单位子式。其素理想的绝对剩余次数均为一，因为在 \(u_i\) 或其共轭的每个温和素因子处，(H80) 的有理数 \(A_i/B_i\) 或其倒数模该素数的阶恰为 \(p^{m+1}\)。不同轨道仍可能位于同一有理素数上。此处的秩属于主除子格，不能给出原普通类群的秩下界。



同一组六个素数还控制 \(F_D=\mathbf Q(\zeta_{p^D})\) 上的全部共轭。对 \(m\ge\max(2,D)\)，置 \(\Gamma=\mathrm{Gal}(F/F_D)\)，取支撑的 \(\Delta\Gamma\)-轨道并集的除子格。则 \(Y_1,Y_2,Y_3\) 在此格的 \(\omega\) 分量中生成 \(R=\mathbf Z_p[\Gamma]\) 上秩三的自由直和项。因此它们的 \(3p^{m-D}\) 个 \(\Gamma\)-共轭在 \(\mathbf Z_p\) 上线性无关，并生成饱和子格。事实上，每个支撑素数在 \(F/\mathbf Q\) 中完全分裂，经 \(e_\omega\) 投影后，每个 \(\Delta\Gamma\)-轨道贡献一个自由 \(R\)-坐标。对 \(\Gamma\) 取余不变量即对除子取至 \(F_D\) 的范数，因为相应剩余次数均为一。相容选取 \(\zeta_j=\zeta_{p^j}\)。用 \(\zeta_m\) 的共轭满足的多项式恒等式，\(u_i\) 的范数分子为 \(A_i^{p^{m-D+1}}-\zeta_D B_i^{p^{m-D+1}}\)，分母为 \((1-\zeta_D)^{\epsilon_i}\)。故在原六素上，\(Nh_i\) 的余类仍为 \(\zeta_D^{J_i\pm\mathbf1_{i=s}}\) 乘以正负号，因为增加的 \(p\) 次幂保持零与极点，并将非标记处的阶 \(p\) 余类化为一。又因 \(D\ge k_v\)，\(\zeta_D\) 在这六处的阶 \(p\) 剩余单位商中仍非平凡。在 \(F_D\) 上应用上一段的虚单位论证，得到三个范数除子模 \(p\) 线性无关。取 \(\Gamma\) 的生成元 \(\gamma\)，则 \(R\) 是极大理想为 \((p,\gamma-1)\) 的局部环。三列模该极大理想线性无关，故在 \(R\) 上存在单位子式，从而生成所述直和项。这里的秩所计数的是该层原主除子的共轭。
