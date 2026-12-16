# 除去乘法换元的公共因子后，每个正则奇素数幂分母均满秩

**定理【本稿推导】。** 设非单位根的代数单位 \(R\) 在一颗剩余特征 \(\lambda\ge5\) 的上素约化为 \(-1\)。若 \(\lambda\) 为正则素数，则完整 Pollaczek 矩阵在参数 \(T=1/R\) 和每个分母 \(n=\lambda^a,\ a\ge1\) 均满列秩。特别，第一情形有理不变量 \(j=-1\) 的全部六个重排均在每个 \(31^a\) 满秩。已有的带符号字符矩方法还要求 \(\operatorname{ord}_\lambda(4)=(\lambda-1)/2\) 和 \(q_\lambda(2)\ne0\)；在 \(31\) 处第一项为 \(5\) 而要求值为 \(15\)。[旧四根的正则性、乘法阶及费马商判据，§2](FIRST_CASE_SIGNED_CHARACTER_CRITERION_FOR_CONFLUENT_TOWERS.md)

## 1. 三个同余于一的零点

一般取奇数 \(n\ge5\) 且 \(\lambda\mid n\)。设特征零有非零核向量，局部按最小赋值归一。取 \(X^n=R\) 且 \(\bar X=-1\)，并令 \(L=-X,\ A=L^n-1\)。所选根存在，因为首一式 \(Z^n-R\) 在分裂环约化后仍给全部根；\(n\) 奇使 \(-1\) 为一颗剩余根。于是 \(L\equiv1\)，且 \(A\ne0\) 属于局部极大理想。已有逐列恒等式对同一个缩放后的整核向量 \(x\) 给出
\[
 Q_b(Z)=\sum_{s\in U_n}x_{[bs]_n}Z^s,\qquad
 Q_b(X^{b+nk})=0\quad(k=-2,-1,0,1).
\]
\(x\) 至少有一个单位坐标。此处及下文 \(U_n\) 取最小正整数代表。[四行原式与共用核向量](FIRST_CASE_CONFLUENT_REDUCTION_OF_THE_FOUR_COMMON_ROOTS.md)

因 \(n\) 奇，换元 \(s\mapsto[2s]_n\) 得
\[
 2Q_{[2b]_n}(V^2)=(1+V^n)Q_b(V)+(1-V^n)Q_b(-V).
\]
当 \(V=X^{b+nk},\ k=-1,0\) 时，平方对应 \([2b]_n\) 处的下标 \(2k+\lfloor2b/n\rfloor\in\{-2,-1,0,1\}\)，且 \(V^n=R^{b+nk}\ne1\)。故这两个中央点的负值也是根。在每个 \(b\) 处有三颗形如 \(L^{b+nk_i}\) 的不同根。中央 \(k=-1,0\) 都可取，两个外端 \(-2,1\) 中恰有一项使 \(b+nk\) 为偶数。三颗根都约化为一，且与 \(L^b\) 的差均属于理想 \((A)\)。它们的首一线性因子之积在局部整数环上整除 \(Q_b\)。

## 2. 全部正乘数给两个新的矩【本稿推导】

任取正整数 \(d\) 且 \((d,n)=1\)，允许 \(d>n\)。置
\[
 h_d(s;n)=\frac{d[d^{-1}s]_n-s}{n}
          =[ -s n^{-1}]_d\in\{0,\ldots,d-1\},
\]
右端取最小非负代表，\(d=1\) 直接取零。逐项有整多项式
\[
 H_{d,b}(Z)=\frac{Q_{[db]_n}(Z^d)-Q_b(Z)}{Z^n-1}
   =\sum_{s\in U_n}x_{[bs]_n} Z^s\sum_{j=0}^{h_d(s;n)-1}Z^{nj}.       \tag{1}
\]
则 \(\bar H_{d,b}(1)=\bar H_{d,b}'(1)=0\)。

取 \(z=L^b\)，令 \(N=Q_{[db]_n}(Z^d)-Q_b(Z),\ D_0=Z^n-1\)。由第 1 节的三个因子，\(Q_b(z)\in(A^3),\ Q_b'(z)\in(A^2)\)。应用在 \([db]_n\) 处，三个根也全与 \(z^d\) 同余模 \(A\)，因为 \(db\equiv[db]_n\bmod n\)。乘上链式法则的整因子，并相减，得到
\[
                         N(z)\in(A^3),\qquad N'(z)\in(A^2).
\]
而 \(D_0(z)=(1+A)^b-1\) 是 \(A\) 乘一个单位，因 \(\lambda\nmid b\)。因此 \(H_{d,b}(z)\in(A^2)\)，再由 \(D_0 H'_{d,b}=N'-D_0'H_{d,b}\) 得 \(H'_{d,b}(z)\in(A)\)。约化即证。此步使用三颗近邻根的赋值，毋需 \(z^d\) 本身恰为 \(Q_{[db]_n}\) 的零点。

因 \(\lambda\mid n\)，(1) 在一处与其一阶导数的权分别为
\[
                   h_d(s;n),\qquad s\,h_d(s;n).                         \tag{2}
\]
对每个 \(b\) 这两个权的乘法平移都被同一个非零 \(\bar x\) 消去。若 \(\lambda\nmid n\)，单个 \(h_d\) 能由 \(s\) 的平移及 \(n^{-1}\) 写出；上面的除法在 \(\lambda\mid n\) 时仍提供 (2)。

## 3. 精确降层与所有奇字符

取 \(n=N H\)，其中 \(N\) 与 \(n\) 有相同素因子集合。对任一 \(u\in U_N\) 有整数恒等式
\[
 \sum_{k=0}^{H-1}h_d(u+kN;n)=h_d(u;N)+(d-1)(H-1)/2.                   \tag{3}
\]
因 \([d^{-1}(u+kN)]_n\) 遍历 \([d^{-1}u]_N\) 的全部 \(H\) 个提升，求和 \(n h_d=d[d^{-1}s]_n-s\) 即得。对本稿的奇数 \(H\)，右侧末项为整数。若 \(\lambda\mid N\)，第二个权另带因子 \(u\bmod\lambda\)。

现固定 \(n=\lambda^a,\ N=\lambda\)。特征 \(\lambda\) 的代数闭域中，\(U_n\) 的所有乘性字符均从 \(U_\lambda\) 拉回，写为 \(\omega^k,\ \omega(s)=s\bmod\lambda\)。每个奇字符非平凡，故在 (3) 的常数项上求和为零。对于奇数 \(1\le k\le\lambda-4\)，有
\[
  \sum_{s=1}^{\lambda-1}s^k h_d(s;\lambda)
     =\frac{d^{k+1}-1}{k+1}B_{k+1}\pmod\lambda.                        \tag{4}
\]
为证，令 \(m=k+1\)。在整数上对 \(d[d^{-1}s]_\lambda=s+\lambda h_d(s;\lambda)\) 的 \(m\) 次方按 \(s\) 求和并模 \(\lambda^2\) 展开。左边为 \(d^m\sum s^m\)，右边为 \(\sum s^m+m\lambda\sum s^{m-1}h_d\)。Faulhaber 公式给 \(\sum s^m\equiv\lambda B_m\bmod\lambda^2\)，这里 \(2\le m\le\lambda-3\)，所用 Bernoulli 数及 Faulhaber 的除数 \(m+1\) 均在 \(\lambda\) 处整或可逆。除以 \(m\lambda\) 即得 (4)。末端 \(k=\lambda-2\) 取 \(d=1+\lambda\)，此时底层 \(h_d(s;\lambda)=s\)，所得和为 \(\lambda-1=-1\bmod\lambda\)。

若 \(\lambda\) 正则，(4) 中所有 \(B_{k+1}\) 非零模 \(\lambda\)。同时取一个正的模 \(\lambda\) 原根作 \(d\)，即可检测全部非末端奇字符；再取 \(1+\lambda\) 检测末端。每个偶字符乘 \(\omega\) 即为奇字符，故用 (2) 第二个权检测所有偶字符。于是这两个乘数的四个权的全部平移张满 \(\overline{\mathbb F}_\lambda[U_n]\)：否则生成的真理想含于某个极大理想，在相应字符上全部为零。该论证同样适用 \(a>1\) 的非半单群代数。第 2 节的非零约化核因此矛盾，得到定理。

若 \(\lambda\mid\operatorname{num} B_{k+1}\) 为不规则指标，奇字符 \(\omega^k\) 在全部首权 (2) 上为零，相应偶字符 \(\omega^{k-1}\) 在第二权上为零。该偶字符也在全部首权上为零：它非平凡（\(k=1\) 对应 \(B_2\)），并且 \(h_d(n-s;n)=d-1-h_d(s;n)\)。所以本稿的全部 (2) 平移生成全群代数，当且仅当 \(\lambda\) 正则；在不规则时，它们仍检测每个与正则指标对应的奇字符及其反扭转的偶字符。此处判定的是给定权的张成性。

这一充要条件也适用于 (2) 与六个旧权 \(s^i,(-1)^s s^i\ (0\le i\le2)\) 的并集。事实上每一个不规则指标 \(k+1\) 满足 \(3\le k\le\lambda-4\)。偶字符 \(\chi=\omega^{k-1}\) 与三个无符号权的配对在底层为指数 \(k-1,k,k+1\) 的幂和，它们均介于 \(1\) 与 \(\lambda-2\)；高层还要乘纤维数 \(H\)。三个带符号权中，\(i=0,2\) 的配对由 \(s\leftrightarrow n-s\) 反对称而为零，\(i=1\) 用奇分母的精确等式 \((-1)^s=1-2h_2(s;n)\) 归入刚证明消失的 \(s\) 和 \(s h_2\)。故每个不规则指标给出一个仍未检出的不同偶字符。\(k=\lambda-2\) 对应 \(k+1=\lambda-1\)，始终单独取 \(d=1+\lambda\)，它不属于不规则指标范围。\(\lambda=5\) 时常规范围只含 \(k=1\)，可取 \(d=2\) 得 \((2^2-1)B_2/2\equiv4\bmod5\)，末端 \(k=3\) 取 \(d=6\) 亦得 \(-1\equiv4\bmod5\)。

在 \(\lambda=3\) 时普通指标范围为空，惟一奇字符是末端 \(k=1\)，取 \(d=4\) 给 \(-1\ne0\)。同一个证明还覆盖 \(R\equiv-1\) 上的每个 \(n=3^a\ge4\)，即 \(a\ge2\)。

**固定余因子的同一检验。** 一般取 \(n=m\lambda^a\) 为奇数，\((m,\lambda)=1,\ N=m\lambda\)。每个剩余奇字符 \(\chi\) 仍从 \(U_N\) 提起；设 \(\widetilde\chi\) 是逐值的 Teichmüller 特征零提升。令
\[
        b_N(\widetilde\chi)=\frac1N\sum_{s\in U_N}s\widetilde\chi(s).
\]
把 \(d[d^{-1}s]_N-s\) 按 \(\widetilde\chi(s)\) 求和并除以 \(N\)，得到整等式
\[
    \sum_{s\in U_N}h_d(s;N)\widetilde\chi(s)
          =(d\widetilde\chi(d)-1)b_N(\widetilde\chi).
\]
对 \(\chi\ne\omega^{-1}\) 可选 \(d\) 使 \(d\chi(d)\ne1\)，所以 \(b_N\) 局部整；全部首权可检出该奇字符，当且仅当 \(b_N\) 为局部单位。对 \(\chi=\omega^{-1}\)，若 \(\lambda\nmid\varphi(m)\)，取 \(d=1+N\) 得 \(\varphi(N)\ne0\bmod\lambda\)。若 \(\lambda\mid\varphi(m)\)，则 \(N b_N\equiv\varphi(N)\equiv0\bmod\lambda\)，故 \(b_N\) 局部整，而 \(d\widetilde\chi(d)-1\) 对每个 \(d\) 均被 \(\lambda\) 整除。这里字符值所在域可取 \(\lambda\) 的非分歧局部扩张。式 (3) 将同一检验带到所有 \(a\ge1\)。所以当 \(\lambda\nmid\varphi(m)\) 且上述所有非末端奇字符矩均为单位时，每个 \(m\lambda^a\) 均满秩。此表述保留了非本原字符在 \(N\) 处的实际矩。

## 4. 三十一幂在原第一情形的应用

六次纤维式 \(F_j(T)=(T^2-T+1)^3-jT^2(1-T)^2\) 有 \(F_{-1}(-1)=31\)。该式不可约，其六根互为共轭且非挠，所以可在同一极小多项式的一颗上素取 \(T\equiv-1\)，其倒数 \(R\) 亦如此。\(31\) 的正则性可直接检查 \(B_2,B_4,\ldots,B_{28}\)。从而原轨道在每个 \(31^a\) 特征零满秩，在保留分母检验的实际提升中，首个失败分母不能是 \(31^a\)。[三个有理纤维的不可约性与原分母量词](FIRST_CASE_THE_THREE_RATIONAL_INVARIANTS_ON_WILD_DENOMINATOR_TOWERS.md)

在 \(\lambda=31,n=31\) 直接检验六根给的六个权 \(s^i,(-1)^s s^i\ (0\le i\le2)\)，仍缺字符 \(\omega^8,\omega^{18}\)。加入 (2) 后两者均被检出。特征 \(17\) 同样补去 \(\omega^6\)；不规则的 \(37\) 在两套权合并后仍有 \(\omega^{30}\)。[除式、降层、Bernoulli 矩与这些增秩的精确复算](verify_first_case_divided_multiplier_rows.py)
