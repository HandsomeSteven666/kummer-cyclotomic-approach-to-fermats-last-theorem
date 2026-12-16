# 非零相位重数分支中，底数三与公共素必须满足的立方模数同余

设 \(p\ge59\)，\((a_1,a_2,a_3)\) 是本原第一情形的假想整数点，\(p\nmid V=a_1^{2p}+a_1^pa_2^p+a_2^{2p}\)。假设在 \(V\) 中所有非零相位素的重数均被 \(p\) 整除。这个条件特别包含项目的满剩余次数秩一端点。置
\[
             A_i=a_i^2,\qquad B_i=a_j a_k,\qquad V=A_i^p-B_i^p
             \quad(\{i,j,k\}=\{1,2,3\}).
\]

**定理【本稿推导】。** 在上述重数条件下，
\[
                          3^{p-1}\equiv1\pmod {p^3}.                  \tag{1}
\]
在满剩余次数秩一端点，设 \(q\) 为三以外唯一重数不被 \(p\) 整除的素，它是公共零相位素，则还有
\[
                          q^{p-1}\equiv1\pmod {p^3}.                  \tag{2}
\]
更一般，若非零相位重数均被 \(p^D\) 整除，\(D\ge1\)，两个适用结论的模数均可取 \(p^{D+2}\)。下面还给出各个轴具有不同深度时的版本。这里对模 \(p\) 的坐标重排轨道没有限制。[非零相位上 \(V,3,q\) 的局部分裂](FERMAT_WEIGHT_MINUS_ONE_AND_SPLITTING_AT_ALL_NONZERO_PHASE_PRIMES.md) · [三点重排轨道由另一机制得到的结论](FERMAT_FIRST_CASE_THREE_POINT_AGGREGATE_RECIPROCITY.md)

## 1. 从互素因子中取出权一的 \(p^D\) 次根

固定 \(i\)，略去下标。令 \(K=\mathbf Q(\zeta)\)，\(\zeta=\zeta_p,\ \Delta=\operatorname{Gal}(K/\mathbf Q),\ \sigma_t\zeta=\zeta^t\)。对 \(1\le t<p\) 写
\[
           E_t=A-\zeta^t B,\qquad Y_t=E_t/E_{-t},\qquad
           \mathcal S_i=\{\ell\mid V:\ A/B\not\equiv1\bmod\ell\}.
\]
分母在 \(\ell\mid V\) 都是单位。\(\mathcal S_i\) 的素全为非零相位，且 \(\ell\equiv1\bmod p\)。不同 \(E_t\) 的公共素只能在 \(p\) 或 \((A,B)\) 上，二者都不能整除 \(E_t\)。故 \(E_t\) 的素理想支撑位于 \(\mathcal S_i\)，且每个正赋值正是相应的 \(v_\ell V\)。设仅在这一集合已知 \(p^{D_i}\mid v_\ell V,\ D_i\ge1\)。

令 \(\omega\) 是 Teichmüller 字符。取整数 \(c_t\)，全都为偶数，模 \(p^{D_i}\) 提升幂等元 \(e_\omega=(p-1)^{-1}\sum_t\omega(t)^{-1}\sigma_t\) 的系数。特别有 \(\sum_t t c_t\equiv1\bmod p\)。置 \(Z=\prod_t Y_t^{c_t}\)。则存在 \(y\in K^\times,\ h\in\mathbf F_p\) 满足
\[
                 Z=\zeta^h y^{p^{D_i}},\qquad
                 h=-\frac{2B}{A-B}\pmod p.                           \tag{3}
\]
事实上，赋值均被 \(p^{D_i}\) 整除的幂类模全局 \(p^{D_i}\) 次幂，映到普通类群的 \(p^{D_i}\) 挠子，核为单位模幂。取 \(\omega\) 分量保持正合。类群的这一分量为零：整数 Stickelberger 元 \(p\Theta=\sum_{t=1}^{p-1}t\sigma_t^{-1}\) 湮灭类群，在权一上却按模 \(p\) 的单位 \(\sum t/t=-1\bmod p\) 作用。单位的奇部只有单位根，由任一单位与其复共轭之比在所有嵌入下绝对值为一得到。因此 \(Z\) 的幂类由 \(\zeta\) 代表，证明 (3) 的存在性；\(y\) 的一切非零赋值也只能在 \(\mathcal S_i\) 上。[Stickelberger 定理及权一的消失，定理 4.5.7](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

对 \(\delta=\zeta-1\) 展开，\(Y_t=1-2tB\delta/(A-B)\bmod\delta^2\)。因 \(Z\equiv1\bmod\delta\)，(3) 给 \(y\equiv1\bmod\delta\)，故 \(y^{p^{D_i}}\equiv1\bmod\delta^2\)。比较一次项即得所写的 \(h\)。\(A,B,A-B\) 在 \(p\) 都是单位，此处使用第一情形及 \(p\nmid V\)。

## 2. 驯符号使深度再增加一位

取有理奇素 \(b\ne p\)，满足以下三项条件。其一，\(b\) 在 \(\mathbf Q_p\) 可开 \(p\) 次根。其二，\(b\notin\mathcal S_i\)，且 \(b\) 在每颗 \(\ell\in\mathcal S_i\) 的 \(\mathbf Q_\ell\) 均可开 \(p\) 次根。其三，在 \(K\) 的每个 \(b\) 上素有同一个形式的约化 \(Z\equiv\zeta^{h_b}\)，其中 \(h_b\in\mathbf F_p\) 固定。

若 \(h_b\ne h\)，则
\[
                    v_p(b^{p-1}-1)\ge D_i+2.                          \tag{4}
\]
设 \(f=\operatorname{ord}_p b\)。每个 \(b\) 上素的剩余域阶为 \(Q=b^f\)。(3) 给 \(\bar y^{p^{D_i}}=\bar\zeta^{h_b-h}\)，右侧阶恰为 \(p\)，故 \(\bar y\) 的阶为 \(p^{D_i+1}\)，先得 \(p^{D_i+1}\mid Q-1\)。在每个 \(b\) 上素，驯 Hilbert 符号 \((y,b)_v\) 为
\[
           \zeta^{\,\pm(h_b-h)(Q-1)/p^{D_i+1}},
\]
共同符号只依赖互反映射的约定。这是把约化公式 \(\bar y^{(Q-1)/p}\) 用 (3) 改写。所有上素均按同一全局 \(\zeta\) 识别，数目 \((p-1)/f\) 素于 \(p\)。在 \(p\) 及 \(\mathcal S_i\) 上，第二个输入是当地幂；在其余有限位两个输入都是驯单位，符号为一。无穷位为复位。全局 Hilbert 乘积公式于是迫使 \(p^{D_i+2}\mid Q-1\)。提升指数给 \(v_p(Q-1)=v_p(b^{p-1}-1)\)，得证。

## 3. 代入两个实际底数

取 \(b=3\)。Mirimanoff 的第一情形定理给 \(3^{p-1}\equiv1\bmod p^2\)，等价于三在 \(\mathbf Q_p\) 可开 \(p\) 次根。非零相位分裂定理给第二项条件。若 \(3\mid a_1a_2a_3\)，恰有一个坐标被三整除。对不被三整除的坐标轴，\(B=0\bmod3,\ A\ne0\bmod3\)，于是 \(h_3=0\)，与 (3) 的非零值不同。对被三整除的坐标轴，\(A=0\bmod3,\ B\ne0\bmod3\)，于是 \(Y_t=\zeta^{2t}\bmod3,\ h_3=2\)，也与 \(h\) 不同，因为 \(A\ne0\bmod p\)。由此可在 (4) 取三轴深度中的**最大值**。[经典模平方同余的原有覆盖范围](https://www.sciencedirect.com/science/article/pii/0022314X85900332)

若 \(3\nmid a_1a_2a_3\)，三个坐标模三同号，由原方程模三即知。于是 \(A=B\ne0\bmod3\)，\(Y_t\equiv-\zeta^t\)。各 \(c_t\) 为偶数，故 \(h_3=1\)。\(h=1\) 等价于 \(a_i^2=-a_j a_k\bmod p\)。三轴不能同时满足该式，因为相乘后会给 \(1=-1\bmod p\)。实际上至多一个轴满足：两轴同时满足将给 \(a_i^3=a_j^3\)。若二者相等，第三个坐标模 \(p\) 为 \(-2a_i\)，代回即矛盾；若其比是本原三次根，由三坐标和模 \(p\) 为零，第三个比是另一个三次根，此时 \(a_1a_2a_3=a_i^3\)，仍与符号冲突。因此 \(v_p(3^{p-1}-1)\) 至少为三个 \(D_i\) 的中位数加二。若 5 在模 \(p\) 下是二次非剩余，各轴都不可能满足 \(h=1\)，因为 \(a_j/a_i,\ a_k/a_i\) 将是 \(X^2+X-1\) 的根。

在满剩余次数秩一端点取 \(b=q\)。公共零相位给每个 \(i\) 都有 \(A_i=B_i\bmod q\)，故相同的计算给 \(h_q=1\)。全部非零相位上的 \(q\) 可开根已由 \(V=3^u q^e w^p\)、\(p\nmid e\) 及 \(V,3\) 同时可开根得到。野处 \(q^{p-1}\equiv1\bmod p^2\) 由该端点的既有同余给出。实际上 \(V^{p-1}\equiv1\bmod p^2\) 及三的 Mirimanoff 同余已足够。于是同样的至多一个例外轴论证给 (2) 及其中位数加强式。[满次数端点在野处的根类，§1](FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)

故只要 \(v_p(3^{p-1}-1)=2\)，就已在任意第一情形重排轨道上排除上述重数分支。余下须处理 \(3^{p-1}\equiv1\bmod p^3\) 的素数及有非零相位重数逃出假设的分支。阶与同余均为必要条件，没有对全部素数断言统一上界。

## 4. 多个公共素的乘积也满足同一模数

**推论【本稿推导】。** 仍假设所有非零相位重数均被 \(p^D\) 整除。写 \(g=(a_1+a_2+a_3,\sum_{i<j}a_i a_j)\)，则
\[
              g^{p-1}\equiv1\bmod p^{D+2}.               \tag{5}
\]
对每颗公共素 \(b\mid g\)，每个 \(A_i/B_i\equiv1\bmod b\)：三坐标之立方相等且乘积为其共同立方，这也适用于三。故 \(h_b=1\)。选一轴使 \(h\ne1\)，由 (3) 的约化先得 \(p^{D+1}\mid b^{f_b}-1\)，其中 \(f_b=\operatorname{ord}_p b\)。故每个这样的 \(b\) 在野处是 \(p\) 次幂。\(V/g\) 是有理整数的 \(p^D\) 次幂，因为 \(g\) 正好取走各公共相位素的完整重数。[公共因子重数的精确分解](FERMAT_ANTICYCLOTOMIC_ENDPOINT_AND_SMALL_COORDINATE_FACTORS.md)

现对 \((y,g)_p\) 取全局互反。对 \(\ell\in\mathcal S_i\)，\(V\) 可开 \(p\) 次根，\(V/g\) 亦然，故 \(g\) 可开根。各 \(b\mid g\) 上所有素的指数和除以共同非零因子 \(\pm(1-h)\) 后，模 \(p\) 为
\[
 \sum_{b\mid g} v_b(g)\frac{p-1}{f_b}\frac{b^{f_b}-1}{p^{D+1}}
       \equiv \sum_{b\mid g}v_b(g)\frac{b^{p-1}-1}{p^{D+1}}
       \equiv\frac{g^{p-1}-1}{p^{D+1}}\pmod p .
\]
其余位置贡献为零，故得 \(g\) 的同余。若 \(g=1\) 结论直接成立。

对于 \(V\)，写 \(V/g=w^{p^D}\)。则 (5) 精确给出
\[
 V^{p-1}\equiv1\bmod p^{D+2}\quad\Longleftrightarrow\quad
 w^{p-1}\equiv1\bmod p^2 .
\]
此式由提升指数直接得到。两中心 Bernoulli 恒等式关于每颗 \(\ell\mid V\) 满足 \(\ell^{p-1}\equiv1\bmod p^2\) 的逐素定理以第二情形为前提。第一情形已经能对全部 \(D\) 证明这一位。每个坐标素 \(\ell\mid abc\) 代入 (3)，其剩余指数为零或二，与野指数都不同，故 \(p^{D+1}\mid\ell^{p-1}-1\)。此外至少两个不同的中点强迫 \(p^{2D+1}\mid S\)。用 \(t_i^p=S-a_i,\ t_i\mid a_i\) 再提升一次，得到每个 \(a_i\) 在模 \(p^{D+2}\) 已等于其 Teichmüller 提升。于是 \((A_i^p-B_i^p)/(A_i-B_i)\equiv1\bmod p^{D+2}\)，与中点因子相乘给 \(V/g\equiv1\bmod p^{D+2}\)。特别 \(V^{p-1}\equiv1\bmod p^{D+2}\)。普通轨道还有同一深度的三次多项式余式检验。[第一情形的精度及三次余式](FERMAT_THE_THIRD_DIGIT_OF_THE_TWO_ORIGINAL_POWER_SUMS.md) · [两中心定理的适用范围，§2](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

有限检验及其范围见[模幂、取向和驯符号的复核程序](verify_third_digit_for_three_and_the_common_prime.py)。

## 5. 从一个辅助素直接排除整条重数分支

**推论【本稿推导】。** 固定 \(p\ge59\)。若存在素数 \(\ell=kp+1\)，其中 \(p\nmid k\)，满足以下两项，则第一情形中必有一颗非零相位素的重数不被 \(p\) 整除。

1. 在 \(\mathbf F_\ell\) 中，每个满足 \(1+u+v=0,\ u^k=v^k=1\) 的对均为两个不同的本原三次根。
2. \(3^k\not\equiv1\bmod\ell\)。

若有本原第一情形点，Furtwängler 第一定理排除 \(\ell\mid abc\)：否则 \(\ell^{p-1}\equiv1\bmod p^2\)，与 \(\ell=1+kp,\ p\nmid k\) 冲突。用任意一个 \(p\) 次坐标除原等式，便有上述 \(u,v\)。它们为三次根迫使 \(\ell\mid V\)。若它是公共零相位素，则 \(\ell\mid a_i^2-a_j a_k\)，McDonnell 的第一情形条件再次要求 \(\ell^{p-1}\equiv1\bmod p^2\)。因此该素是非零相位。若它及其余非零相位素的重数全为 \(p\) 倍，则局部分裂定理给 \(3\in\mathbf F_\ell^{\times p}\)，即 \(3^k=1\bmod\ell\)，矛盾。若第一项的解集为空，最初的坐标归一化已经矛盾。[坐标素的 Furtwängler 定理](https://arxiv.org/pdf/1103.4692#page=17) · [中点素的 McDonnell 条件，§4](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

例如，只要 \(6p+1\) 是素数，就得到这一矛盾。因为六次单位根可从 \(\mathbf Z[\zeta_6]\) 提升，每个非零的 \(1+u+v\) 的代数整数范数至多为九，故在 \(\ell>9\) 不会凭空出现零和；在复数中三个单位数和为零只可能构成正三角形。又 \(3^6-1=728=2^3\cdot7\cdot13\)，没有这样的素因子。更普遍，\(\ell=kp+1>3^k,\ p\nmid k\) 时两项都满足：每个非零代数整数 \(1+\zeta_k^i+\zeta_k^j\) 的范数绝对值至多 \(3^{\varphi(k)}\)，而 \(3^k-1<\ell\)。这个充分条件按指数逐个适用，并未保证每个剩余素指数都有这样的辅助素。[此前的 \(6p+1\) 辅助素与剩余域检验，§4](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

## 6. 第二情形的原坐标与公共因子

**推论【本稿推导】。** 在第二情形设 \(p\mid c,\ h=v_p(c)\)，仍取 \(p\ge59\)，并假设全部非零相位重数都被 \(p^D\) 整除，\(D\ge1\)。则
\[
  2D+1\le h,\qquad
  a^{p-1}\equiv b^{p-1}\equiv g^{p-1}\equiv V^{p-1}\equiv1\bmod p^{D+2}.
\]
若 \(3\nmid c\)，还必有 \(3^{p-1}\equiv1\bmod p^{D+2}\)。

在这一情形仍有 \(p\nmid A_i-B_i\)：每个轴在 \(p\) 恰有 \(A_i,B_i\) 中一个为单位。故 (3) 仍成立，\(h\) 在 (3) 中的根单位指数对 \(p\)-可除的坐标轴为二，对另外两轴为零。此段暂用 \(h_i^\circ\) 表示该指数，以区别于 \(h=v_p(c)\)。第二情形中的非零相位分裂定理同样给 \(V,3\in\mathbf Q_\ell^{\times p}\)。每个公共素上 \(A_i=B_i\) 在剩余域成立，\(h_b=1\) 与这三轴的 \(h_i^\circ\) 都不同。于是 §4 对全部公共素的乘积论证原样给 \(g^{p-1}\equiv1\bmod p^{D+2}\)。第二情形的非零相位素均满足 \(\ell\equiv1\bmod p^2\)，故 \(V/g\) 及 \(L_i/g=(a_i^2-a_j a_k)/g\) 都是 \(1\bmod p^{D+2}\) 的整数。这里同时用了各素在这些因子中的完整重数。

还有较强的 \(h\ge2D+1\)。对任一轴，凡 \(\ell\mid L_i/g\)，有 \(\ell\equiv1\bmod p,\ A_i/B_i\equiv1\bmod\ell\)。式 (3) 左边约化为 \(\zeta\)，与 \(\zeta^{h_i^\circ}\) 不同，故 \(p^{D+1}\mid\ell-1\)。于是 \(L_i/g\equiv1\bmod p^{2D+1}\) 对三个中点同时成立。写 \(S=a+b+c\)，因 \(L_a-L_b=S(a-b)\) 且 \(p\nmid a-b\)，便得 \(p^{2D+1}\mid S\)。提升指数给 \(v_p(S)=v_p(c)=h\)。各轴用 \(L_j-Q_i=-Sa_k\ (i\ne j)\) 亦有 \(Q_i/g\equiv1\bmod p^{2D+1}\)。

以 \(S=a+b+c\) 记，\(v_p(S)=h\) 源于 \(v_p(a+b)=ph-1\)。因 \(L_a-L_b=S(a-b)\)，且 \(a-b\) 是野单位，得到 \(h\ge D+2\)。又 \(L_c=c^2-ab\equiv a^2\bmod p^{D+2}\)，因为 \(b\equiv-a\bmod p^{ph-1}\)。所以 \(a^{2(p-1)}\equiv1\bmod p^{D+2}\)，而 \(a^{p-1}\equiv1\bmod p\)，奇数 \(p\) 处可去平方；同理得 \(b\) 的结论。最后，若 \(3\nmid abc\)，三处读数 \(h_3=1\) 与三轴均不相同；若三整除另一个坐标，则恰有两条轴的三处读数与 \(h_i^\circ\) 不同。任取失配轴，(3) 的剩余直接先给 \(3^{p-1}\equiv1\bmod p^{D+1}\)，确保三在野处可开根，然后 (4) 再增加一位。三与 \(p\) 整除同一个坐标时，该读数逐轴相同。[第二情形两个局部根与两处指数，§6](FERMAT_WEIGHT_MINUS_ONE_AND_SPLITTING_AT_ALL_NONZERO_PHASE_PRIMES.md) · [第二情形所有相位素的模平方结论](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)
