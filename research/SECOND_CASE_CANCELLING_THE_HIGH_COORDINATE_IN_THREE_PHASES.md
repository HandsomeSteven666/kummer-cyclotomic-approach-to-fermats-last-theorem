# 第二情形在三个原高支撑上消去同一件整数

设 \(p\ge7\) 为素数，取本原非零整数点 \(a^p+b^p+c^p=0, p\mid c\)。沿用三根 \(m^p=a+c, v^p=b+c, n^p=p(a+b)\)，写 \(-c=nR, |n|=p^h ABD, h=v_p(c)\)。在 \(q\mid ABD\) 以 \(\varepsilon=-v/m, \rho=R/m^{p-1}\bmod q\) 标记两枚 \(p\) 次单位根。三类分别由 \(\varepsilon=\rho=1\)、\(\varepsilon=1\ne\rho\)、\(\varepsilon\ne1\) 定义。记 \(x=-p(m+v)/(2n)=X/Y>1, (X,Y)=1, Y=\kappa D>0, \kappa\in\{1,2\}\)，并置
\[
\begin{gathered}
d=2h-2,\quad C=(p-1)(2p-1)/6,\quad J_C=\prod_{s\mid c}s^{v_s(C)},\quad K=C/J_C,\\
P=\Phi_p(X,Y)/p=B^2W,\quad E_*=(X-Y)/(p^d A^2J_C),\\
L=p^{p-1},\qquad F(z)=2L^p-(L+2z)^p,\qquad K_0=F(1),\\
H_-=(\kappa/2)|m-v|,\qquad V=\frac{\kappa^{p(p-1)}D^{p^2}F(x^p)}{H_-^2}.
\end{gathered}
\]
这些量中 \(P,W,E_*,V\) 都是正整数。以下只用原点的等式。[三根及准确重数](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md) · [实范围与补范数](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

## 1. 在全部三个支撑上求同一幂类【本稿推导】

置 \(Z=K X^2V/(E_*W)\)。在 \(q\mid ABD, q\nmid 2pCK_0\) 处，以下所有有理数在取类时都是当地单位。方括号为 \(\mathbf F_q^\times/\mathbf F_q^{\times p}\) 的加法记号。有
\[
 \boxed{[Z]_q=\begin{cases}
 [K_0]_q,&q\mid AB,\\
 [pC]_q+2[(1-\varepsilon)/(1+\varepsilon)]_q,&q\mid D .
 \end{cases}}                                                     \tag{1}
\]
在前两种相位，甚至有模原重数两倍的同余，见下一节。这里 \(q\) 可整除 \(B\)，此时 \(P\) 在当地有正赋值；式 (1) 中使用与 \(B\) 互素的 \(W\)。

证明。在 \(q\mid A\)，中央比的展开在 \(q\nmid 2pC\) 给
\(x-1=(C/p^2)(c/a)^2(1+q\mathbf Z_q)\)。代入 \(E_*\) 得 \([E_*]=[K\kappa B^2D^3 R^2]\)，因为 \(a=m^p\bmod q\)。又 \([W]=-[Y B^2]\)，故 \([E_*W]=[K D^2R^2]\)。在 \(q\mid B\)，有 \(x=\rho\ne1\bmod q\)，故
\[
 [E_*]=[Y(\rho-1)/(p^d A^2J_C)],\qquad
 [W]=[C(c/B)^2/(p^2Y(\rho-1))].
\]
用 \(d+2=2h\) 得到同一条 \([E_*W]=[K D^2R^2]\)。两种相位下 \(H_-^2=\kappa^2m^2\bmod q, x=\rho\bmod q, [m]=[\rho]-[R]\)，因此
\([V]=[K_0]-2[\kappa]+2[R]-2[\rho]\)。结合 \(X=\rho\kappa D\bmod q\) 即得 \(1\) 首行。[真余因子在 \(A,B,D\) 的局部幂类，式 (1)](SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md)

在 \(q\mid D\)，由 \(Y=0\bmod q\) 得 \([E_*]=[X/(p^d A^2J_C)]\)、\([W]=-[pXB^2]\)。补范数在当地等于 \(-(2/\kappa)^pX^{p^2}\bmod q\)，故 \([V]=-2[(\kappa/2)m(1+\varepsilon)]\)。利用 \(X=\pm(\kappa/2)p^{1-h}m(1-\varepsilon)/(AB)\bmod q\) 和 \(KJ_C=C\) 得到次行。这里 \(1+\varepsilon\ne0\)，因为 \(p\) 奇。

## 2. 两个相位共有的二阶系数【本稿推导】

令 \(e=p-1, g=(1-3p)(1-4p)/20\)，并令
\[
 Z^\circ=\frac Z{(\kappa^{p-2}D^{p-1})^p},\qquad
 T_p=pC F'(1)+K_0\big((2-e/2)C+e-g\big).
\]
对每颗 \(q^w\parallel AB, q\nmid30pC\)，均有
\[
 Z^\circ=K_0+T_p\left(\frac{c}{pa}\right)^2
                   \pmod{q^{4w}}.                                    \tag{2}
\]
特别 \(q\nmid T_p\) 时 \(v_q(Z^\circ-K_0)=2w\)。不必剔除 \(q\mid K_0\)；此时同余在整数环中照常成立。

写 \(u=c/a, z=-b/a=(1+u^p)^{1/p}\)，根取当地约化到 1 的分支。取 \(\alpha^p=a, \alpha=m\bmod q\) 的根，记 \(U=((1+z+\cdots+z^{p-1})/p)^{1/p}=1+O(u^p)\)。在两种相位取 \(p\) 次单位根提升 \(\rho\)，则 \(R=\rho\alpha^{p-1}U\) 且
\[
 y=x/\rho=\frac{pU}{2u}\big((1+u)^{1/p}-(z-u)^{1/p}\big),\qquad
 H=\frac{(1+u)^{1/p}+(z-u)^{1/p}}2,\qquad H_-^2=\kappa^2\alpha^2 H^2.
\]
设 \(s=(u/p)^2, G=(y^p-1)/(pCs)\)。由 \(P=p^{-1}Y^{p-1}(x^p-1)/(x-1)\)，首先在有理数中有
\[
 E_*W=K\kappa^p D^{p+2}(R/a)^2G .
\]
因此在当地恰有 \(Z^\circ=F(y^p)y^2/(U^2H^2G)\)。根式的二项系数 \(\binom{1/p}{j}\in\mathbf Z_q\)。将 \(z,U\) 换作一在 \(y\) 中引入 \(O(u^{p-1})=O(u^6)\) 的误差。依次取三次、五次项得到
\[
 y=1+Cs+Cgs^2+O(u^6),\qquad G=1+(g+eC/2)s+O(u^4),
 \qquad H=1-es/2+O(u^4).
\]
由 \(q\nmid pC\)，除以 \(pCs\) 至多去两份 \(u\) 的精度。代回并取 \(s\) 的系数即得 \(2\)。余项及符号不依赖所选的 \(\rho\)。交换 \(a,b\) 时两者之比同余 \(-1\bmod q^{pw}\)，也给同一系数。

**同一有理数在野处的精确赋值。** 对所有原点，
\[
 v_p(Z^\circ-K_0)=2h-2+[p=19].                                      \tag{2a}
\]
这尤其证明 \(Z^\circ\ne K_0\)，故 (2) 给同一非零有理数的逐素整除。在 \(\mathbf Q_p\) 中取近一分支，以上恒等式仍成立，此时 \(\rho=1\)。以 \(s=(c/(pa))^2\)，有 \(v_p(s)=2h-2\)。野展开给 \(y=1+Cs(1+gs+O(p^{2h}))\)，\(U=1+O(p^{ph-2})\)。因此 \(G=1+(g+eC/2)s+O(p^{2h})\)；展开 \(y^p-1\) 的末项在除以 \(ps\) 后仍有赋值至少 \((p-1)(2h-2)-1\)。同样 \(H=1-es/2+O(p^{2h})\)，因偶数 \(j\ge4\) 的项赋值至少 \(j(h-1)-v_p(j!)\ge2h\)，由 \(z-1\) 引入的误差赋值至少 \(ph-2\)。代回给 \(Z^\circ-K_0=T_p s+O(p^{2h})\)。由 \(C\equiv1/6,\ g\equiv1/20,\ K_0\equiv-2\bmod p\) 得 \(T_p\equiv19/15\bmod p\)。在唯一例外 \(p=19\) 直接求幂得 \(T_p=4826\bmod19^3\)，恰有一份 \(19\)。余项深于所给主项，证毕。[野展开中除以二阶零点后的完整误差](SECOND_CASE_TWO_CENTRAL_DESCENTS_AND_THE_HEIGHT_FREE_WILD_UNIT.md)

## 3. 改写原坐标外素判据中的未知字符【本稿推导】

写 \(P=Q^{p^t}\)，其中 \(t=\min_{q\mid P} v_p(v_q(P))\)。对与所用支撑互素的参数，令 \(\chi_B,\chi_W\) 分别表示把原标记字符 \(\chi_Q=\sum_{q\mid P}v_q(Q)\lambda_q\) 限制到 \(q\mid B,W\) 的和。若 \(t\ge1\)，则 \(B,W\) 都是整数 \(p\) 次幂。此时精确有
\[
 \boxed{\displaystyle
 \chi_Q(E_*)=\chi_B(K D^2R^2)
       +\chi_W\left(\frac{4\kappa D^3 x^2(x-1)}{J_C(m+v)^2}\right).}
                                                                    \tag{3}
\]
式中每个参数在各自字符的全部素数上均为单位。它也包括 \(q\mid K_0\)。对 \(q\mid B\) 用 §1 的 \([E_*W]=[K D^2R^2]\)，该步只需 \(q\nmid2pC\)，这对 \(B\) 的素自动成立。对 \(q\mid W\)，有 \(q\nmid pnABD, x\ne1\bmod q\)，\((m+v)/n=-2x/p\) 表明 \(m+v\) 是单位。将 \(|n|=p^hABD\) 代入 \(E_*=Y(x-1)/(p^d A^2J_C)\)，得到 式 (3) 中的单位乘以 \(B^2\)；后者是整数 \(p\) 次幂。

特别在顶层 \(t=d-1\)，前稿式 (6) 中 \((1-d)\chi_Q(p)-\chi_Q(A^2J_C)\) 就是 式 (3) 右端。这复核了原符号，也允许把原来的未知 \(\chi_Q(A^2J_C)\) 整体换去。如要求原幂差或原余因子中至少一件有坐标外见证，可在 (3) 的第二和只保留 \(q\mid\gcd(W,abc)\)，把该值加上第一和，再扣除原式 (6) 中 \(S_+\cup S_-\) 的贡献。所得值非零时，下述两项至少一项发生。

* 原 \(W\) 有 \(q\nmid 2pabc\)，且 \(v_p(v_q(W))=t\)。
* 原 \(X-Y\) 有 \(r\nmid 2pabcP\)，且 \(p\nmid v_r(X-Y), \chi_Q(r)\ne0, v_p(r^{p-1}-1)\le t\)。

事实上若第一项不成立，省去的全部加数均为零，原幂差判据直接适用。此处保留的 \(W\) 坐标素与 \(S_+,S_-\) 均来自只依于 \(p\) 的固定整数；\(B\) 的支撑仍由原点确定。若全部有效 \(q\) 都在 \(B\)，只需 \(\chi_B(KD^2R^2)\) 与坐标交点的读数。本式没有假定被计算的字符自动非零。[原式 (6) 及固定坐标交点](SECOND_CASE_CUBIC_CONTACT_OF_THE_ORIGINAL_DIFFERENCE_AT_A_SIDE_AXIS.md) · [顶层的原标记值，式 \(11\)](SECOND_CASE_PRIMITIVE_CYCLOTOMIC_LAYERS_SEPARATED_BY_THE_ORIGINAL_MARKS.md)

## 4. 在原中央坐标上强迫多颗素数的高重数【本稿推导及有限计算】

对 \(p=1093,3511\)，令 \(\Sigma\) 为所有不超过 \(101\) 的素与 \(\operatorname{den}(B_{p-1})\) 的素因子的并。在任一奇偶性的原点上，若 \(P\) 是 \(p\) 次幂，\(X,V,E_*\) 至少有一件在 \(\Sigma\) 之外有非 \(p\) 倍重数素。更精确地，若 \(V,E_*\) 两件在表外的重数全为 \(p\) 倍，则存在下表所示数目的不同素数 \(q\)，每颗都满足
\[
 q\mid B,\qquad p^t\mid v_q(c),\qquad
            X^{(q-1)/p}\ne1\pmod q .                                \tag{4}
\]
此时 \(X\) 自身在表外有非倍重数素，并在每个 (4) 的 \(q\) 检出一个这样的素，因为 \(X\) 与 \(\Sigma\) 互素。各 \(q\) 所检出的分子素可以相同。

| \(p\) | \(\#\Sigma\) | 可用浅素数 | 不交满秩组数，即 式 (4) 的素数下界 |
|---:|---:|---:|---:|
| 1093 | 29 | 107 | 3 |
| 3511 | 30 | 319 | 10 |

证明。取 \(q=kp+1\) 素数，\(2\le k\le4p, p\nmid k, q\nmid K_0\)，并要求 \(H_q=(\mathbf F_q^\times)^p\) 与 \(-1-H_q\) 不交。该素整除 \(n\)；原方程先给 \(q\mid abc\)，若 \(q\mid ab\)，原侧端点要求 \(q\equiv1\bmod p^2\)，矛盾，故 \(q\mid c\)，又 \(q\nmid R\)。在 \(P\) 是 \(p\) 次幂时，每颗 \(D\) 素都为 \(1\bmod p^{t+1}\)，故这里 \(q\mid AB\)。[原分母端点，式 (5)](SECOND_CASE_THE_DIVIDED_ENDPOINT_CHARACTERS_OF_THE_CENTRAL_COFACTOR.md) 全部 \(K\) 素均在 \(\Sigma\)，而 (1) 强迫 \([K X^2 V/E_*]_q=[K_0]_q\)。用本原根 \(g\) 把 \(z\mapsto z^k\) 写为以 \(g^k\) 为底的离散对数。按 \(q\) 递增，以 \(\Sigma\) 及 \(K_0\) 为列，收集当前行直到列满秩，随后清空行开始新组。两组计算所得各块终端的 \(q\) 如下。

* \(1093\) 为 \(824123,1938983,3552251\)。
* \(3511\) 为 \(3342473,6670901,10041461,14044001,17793749,23039183,28389947,33677513,40292237,47370413\)。

每组的 \(K_0\) 列不在 \(\Sigma\) 的列张成空间。若两件在表外的重数全为 \(p\) 倍，至少一行有 \([X]_q\ne0\)。在 \(A\) 行 \(x=1\)，且 \(P=Y^{p-1}\bmod q\) 是 \(p\) 次幂，故 \([X]=[Y]=0\)。该行只能在 \(B\)。再用 \(v_q(P)=2v_q(B)=2v_q(c)\) 即得 \(4\)。对于这两个指数，直接检验 \(\Sigma\setminus\{2,p}\) 无素数 \(s\) 满足 \(s^{p-1}\equiv1\bmod p^2\)；而 \(X\) 为奇数、\(p\nmid X\)，其每个素因子在 \(t\ge1\) 时都必须满足此同余。证毕。

在 (4) 的分支，记块数为 \(b_0\)。由 \(|n|^p=p|a+b|\) 得 \(2\max(|a|,|b|)\ge p^{ph-1}(2p+1)^{b_0p^{t+1}}\)。该分支所给的分子素 \(s\) 若仍整除原 \(abc\)，则 \((X,c)=1,\ \gcd(X,ab)\mid 2^p-1\) 强迫 \(s\mid 2^p-1\)，故 \({\rm ord}_s(2)=p\)，而分子端点又给 \(s\equiv1\bmod p^{t+1}\)。因此只要 \(2^p-1\) 没有这种素因子，所得分子见证均在原三坐标外；例如 \(p^{t+1}\ge 2^p-1\) 已充分。[原分子的完整坐标交集](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

另取 \(p=10000000000001293,\ q=4p+1=40000000000005173\)。该 \(q\) 具有上述不交性，且 \(K_0^4=2039352450700729\bmod q\)。完整分解 \(C=2\cdot5\cdot31\cdot47\cdot229\cdot2497604797\cdot4000000000000517\)，它的 \(128\) 个单位因子 \(K\) 均有 \(K^4\ne K_0^4\bmod q\)。因此只要 \(P\) 成幂，原 \(X^2V/E_*\) 在这颗固定素就为非 \(p\) 次剩余。若 \(V/E_*\) 是 \(p\) 次幂，则 \(q^{p^t}\mid B\) 且 \([X]_q\ne0\)；在这个分支式 (2) 还给 \(v_q(Z^\circ-K_0)=2v_q(B)\)，因为 \(T_p=37905291581772164\bmod q\)。这些约束均作用于起始点。[局部高精度、全部矩阵与大素数证书](verify_second_case_cancelled_high_coordinate_character.py)

## 5. 中央余因子与补范数的逐点二择一【既有端点的合用】

记 \(\Delta=H_-^2V=2T^p-S^p,\ T=LY^p/\kappa,\ S=T+(2/\kappa)X^p\)。若 \(q=4p+1\) 为素数，或者 \(q=2p+1\) 为素数且 \(p\equiv1\bmod4\)，则每个原点的 \(P,\Delta\) 至少一件不是整数 \(p\) 次幂。若 \(q=2p+1\) 为素数、\(p\equiv3\bmod4\)，每个原点的 \(P,\kappa S/2\) 至少一件不是有理 \(p\) 次幂。

事实上这三种 \(q\) 的 \(p\) 次幂子群均通过不交检验，故 \(q\mid ABD\)。在 \(q\mid D\) 时，分母端点要求 \(p^{t+1}\mid q-1\)，而 \(v_p(q-1)=1\)。故 \(t=0\)，且在原标记的方向
\[
      2\chi_P(q)=-(q^{p-1}-1)/p\ne0\bmod p .
\]
这还指定一颗 \(r\mid P\)，使 \(p\nmid v_r(P)\) 且 \(q\) 在 \(\mathbf F_r\) 为非 \(p\) 次剩余。对于 \(q\mid AB\)，\(\Delta\) 作为当地单位的类为 \([K_0]\)。在 \(q=4p+1\)、\(q=2p+1,\ p\equiv1\bmod4\) 两支，分别有 \(K_0=2+2^p,\ 2\bmod q\)，均为非 \(p\) 次剩余。余下一支有 \(L=2,\ x^p=1\bmod q\)，从而 \(\kappa S/2=Y^p(L+2x^p)/2\) 的类为 \([2]\ne0\)。这项逐点二择一只要求列出的 \(q\) 为素，对这些素对的无穷性无所要求。[固定浅素在补范数的两个值，§§6、8](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md) · [分母的带符号端点，式 (1)](SECOND_CASE_THE_DIVIDED_ENDPOINT_CHARACTERS_OF_THE_CENTRAL_COFACTOR.md)

特别对 \(p=1093,3511\)，取 §4 的同一 \(\Sigma\)。在任一奇偶性、任一幂深，每个原点的 \(P,\Delta\) 中至少一件有 \(r\notin\Sigma\) 且原重数不是 \(p\) 倍。若 \(P\) 成幂，该结论总发生在 \(\Delta\) 上。证明是 \(t=0\) 时 \(P\) 中必有非倍重数素，其全部素皆 \(1\bmod p\)，大于 \(\max\Sigma=p\)。在 \(t\ge1\) 时，§4 的所有行均有 \(q\mid AB\)，故 \(\Delta\) 的向量就是 \(K_0\) 列，与 \(\Sigma\) 的列线性独立。实际上每个满秩块都检测到 \(\Delta\) 的表外部分。此结论与 §4 对原幂差及分子重数的限制同时成立。

若 \(t\ge1\) 且 \(V\) 的表外重数全为 \(p\) 倍，则有一颗真正的原坐标外素
\[
 s\mid H_-,\qquad s\nmid pabc\prod_{r\in\Sigma}r,\qquad
                         p\nmid v_s(H_-).
\]
由 \(\Delta=H_-^2V\)，前段的表外见证一定满足所述重数。奇数 \(H_-\) 整除 \(m-v\)，后者整除 \(a-b=m^p-v^p\)。若 \(s\mid a\) 或 \(s\mid b\) 就违反本原性；若 \(s\mid c\) 则 \(2a^p=0\bmod s\)，也不可能。若 \(E_*\) 的表外重数也都是 \(p\) 倍，由 §4 另有一颗 \(X\) 的表外非倍重数素。两颗必不同，因为 \(\Delta\) 与 \(X\) 互素。
