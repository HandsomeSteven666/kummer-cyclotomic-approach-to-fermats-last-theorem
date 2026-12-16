# 六个二次因子的等幂和与非零相位重数的上界

设 \(p\ge59\) 为素数，存在本原第一情形反例 \(a^p+b^p+c^p=0\)。调整符号和顺序，使 \(0<a,b<-c=H\)。记 \(a_1=a,a_2=b,a_3=c\)，并置
\[
 S=a+b+c,\quad P=ab+bc+ca,\quad T=a^2+b^2+c^2,\quad s=v_p(S),
 \qquad V=a^{2p}+a^pb^p+b^{2p}.
\]
实数上 \(S>0\)，因为 \((a+b)^p>a^p+b^p\)。在三个不同下标 \(i,j,k\) 上取
\[
 L_i=a_i^2-a_ja_k=Sa_i-P,\qquad
 Q_i=a_j^2+a_ja_k+a_k^2=S^2-Sa_i-P,\qquad L_i+Q_i=T .
\]
设 \(g\) 为这六个正整数的最大公因数，\(\mathcal P_6\) 为六个商 \(L_i/g,Q_i/g\) 的全部有理素因子。下文证明 \(\mathcal P_6\ne\varnothing\)。定义 \(D_6=\min_{\ell\in\mathcal P_6}v_p(v_\ell(V))\)。

**定理【本稿推导】。** 有
\[
                           D_6\le s-2.                              \tag{1}
\]
特别是所有非零相位素的最小重数深度也至多为 \(s-2\)。若 \(D_6\ge1\)，置 \(n=p^{D_6}\)。存在六个两两互素的正整数 \(x_i,y_i\)，使
\[
 L_i=gx_i^n,\qquad Q_i=gy_i^n,\qquad
 x_i^n+y_i^n=T/g \quad(i=1,2,3).                                  \tag{2}
\]
三个无序对互异。六个数均为 \(1\bmod 6p^2\)，且对 \(i\ne j\) 有精确式
\[
 v_p\big((x_i+y_i)-(x_j+y_j)\big)
                 =2(s-D_6)+v_p(a_i-a_j).                           \tag{3}
\]
因此六条特殊方向中的素已足以给 (1)。例如 \(s=4\) 时，至少一颗这样的非零相位素满足 \(v_p(v_\ell(V))\le2\)。本稿用的是实际 \(s\)，第一情形已知的 \(s\ge4\) 见[原坐标的第三位互反](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)。

此前已由六个根得到同一整数的三组等幂和表示，并在大指数时证明平方和的许多素因子同时给出本原剩余。下文从六个底数的普通和之差取得精确赋值，并在第 5 节控制会满足短乘法关系的整段素幂。[已有的三组表示及平方和素因子，§§1、5](FERMAT_SIX_ROOTS_AND_FROBENIUS_AT_THE_ORIGINAL_COORDINATES.md)

## 1. 六个正整数所含的全部素幂

有 \(Q_i>0\)，且 \(L_1,L_2>0,\ L_3=H^2-ab>0\)。六个数都整除同一个 \(V\)，因为
\[
 V=a_j^{2p}+a_j^pa_k^p+a_k^{2p}=(a_i^2)^p-(a_ja_k)^p.
\]
有 \(\gcd(V,abc)=1\)，且 \(p\nmid V\)，后者来自第一情形对本原六次阶负坐标比的排除。素数 2 不整除 \(V\)。若 \(3\mid V\)，则三个坐标模 3 都相等且非零。此时 \(v_3(V)=1\)，例如对 \(u=a_j^p,\ v=a_k^p\) 将 \(V\) 写成 \(3v^2+(u-v)(u+2v)\)。六个数都被 3 整除，故 3 恰好全部约入 \(g\)。[原文的小阶排除，Granville–Monagan，引理 13](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=13)

对 \(\ell>3,\ \ell\mid V\)，三个 \(a_i^p\) 模 \(\ell\) 是同一个标量乘上三个互异的三次单位根。每个 \(Q_i\) 若被 \(\ell\) 整除，则 \(a_j/a_k\) 是本原三次根，\(\Phi_3(X^p)/\Phi_3(X)\) 在该根非零，因为 \(\ell\nmid3p\) 而 \(\Phi_3(X^p)\) 可分。每个 \(L_i\) 若被 \(\ell\) 整除，则相应的商 \(V/L_i\equiv p(a_ja_k)^{p-1}\ne0\bmod\ell\)。因此每次出现都是整个 \(\ell^{v_\ell(V)}\)。

在 \(\overline{\mathbf F}_\ell\) 中取标量 \(u\)、三次根 \(\epsilon_i\) 和本原 \(p\) 次根 \(\xi\)，写 \(a_i=u\epsilon_i\xi^{h_i}\)，其中 \(\epsilon_i\) 遍历三个三次根。这是先取 \(u=a_3\)、再分别对两个坐标比作素于 \(p\) 的三次部分分解；三个 \(h_i\) 可同时加常数。此时 \(Q_i=0\bmod\ell\) 等价于 \(h_j=h_k\)，而 \(L_i=0\bmod\ell\) 等价于 \(2h_i=h_j+h_k\)。当三个 \(h_i\) 全相等时，六个数同时收入该素的完整重数。其余情况至多满足上述六个条件中的一个，因为在 \(\mathbf F_p^3/\langle(1,1,1)\rangle\) 中它们是六条不同的直线，交叉可能重合的小特征仅有 2、3。非零相位时一条坐标比在 \(\mathbf F_\ell\) 中有阶 \(3p\)，故 \(\ell\equiv1\bmod6p\)。于是 \(g\) 收入全部零相位素幂，六个商两两互素，其素因子均位于六个指定的非零方向。[一般的相位与素幂分解](FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md)

三坐标互不相等；若 \(a=b\)，本原性迫使 \(a=b=1\)，不可能有 \(H^p=2\)。两个 \(L\) 或两个 \(Q\) 因 \(S\ne0\) 互不等。若 \(i\ne j\)，则 \(L_i-Q_j=-Sa_k\ne0\)。若 \(i=j\)，则 \(L_i-Q_i=S(2a_i-S)\ne0\)，因为任意一个正坐标与余两坐标之和异号，负坐标也与余两坐标之和异号。故六个数全异，至多一商等于一，\(\mathcal P_6\) 至少包括五颗不同的素。当 \(D_6\ge1\) 时，逐素开根给 (2)。对于三个 \(x_i\) 的各素因子，第一情形的 McDonnell 条件给 \(\ell^{p-1}\equiv1\bmod p^2\)。结合 \(\ell\equiv1\bmod6p\) 得 \(\ell\equiv1\bmod6p^2\)，故 \(x_i\equiv1\bmod6p^2\)。对三个 \(y_i\) 的素因子，此时只需上面已经证明的 \(1\bmod6p\)。[McDonnell 条件的陈述与权一证明](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md#4-第一情形的实际坐标比)

## 2. 三份等幂和与共同模数

令 \(B=\sum_i x_i^n=(S^2-3P)/g\)。有三个完整的整数恒等式
\[
 B y_i^n=x_j^{2n}+x_j^nx_k^n+x_k^{2n}.                             \tag{4}
\]
事实上，将 \(L_j=Sa_j-P,L_k=Sa_k-P\) 代入，展开得
\[
 L_j^2+L_jL_k+L_k^2=(S^2-3P)Q_i.
\]
由 \(x_i\equiv1\bmod p^2\) 及 \(n=p^{D_6}\) 得 \(x_i^n\equiv1\bmod p^{D_6+2}\)。在 (4) 中 \(B\equiv3\bmod p^{D_6+2}\) 可逆，故 \(y_i^n\equiv1\bmod p^{D_6+2}\)。已知 \(y_i\equiv1\bmod6p\)，由提指数公式得全部 \(y_i\equiv1\bmod6p^2\)。这是关于各个 \(y_i\) 本身的同余。

由于 \(p\nmid g\)，且至少有一对坐标模 \(p\) 不同（否则原方程给 \(3a^p=0\bmod p\)），取该对即有
\[
 s=v_p(L_i-L_j)=v_p(x_i^n-x_j^n)\ge D_6+2.
\]
这证明 (1)；\(D_6=0\) 时由 \(s\ge4\) 直接成立。更一般地，六个 \(L_i,Q_i\) 全都同余于 \(-P\bmod p^s\)，故其六个底数在模 \(p^{s-D_6}\) 同属一个单位剩余类。另一方面，各 \(x_i+y_i\) 两两不同：若有相同普通和，则在该和固定时 \(u^n+(v-u)^n\) 在半区间 \(0<u\le v/2\) 严格单调，故两个无序对相同，与六数全异矛盾。

## 3. 三个普通和的精确差

取 \(r\in1+p^2\mathbf Z_p\) 满足 \(r^n=T/(2g)\)。此根存在且唯一，因为 (2) 的两项均为 \(1\bmod p^{D_6+2}\)，而 \(p\) 进对数将 \(1+p^2\mathbf Z_p\) 上的 \(n\) 次幂映到 \(1+p^{D_6+2}\mathbf Z_p\)。置
\[
 z_i=(L_i-Q_i)/T=S(2a_i-S)/T .
\]
这里 \(p\nmid T\)，且 \(v_p(z_i)\ge s\)。对正整数 \(x_i,y_i\) 在 \(1+p^2\mathbf Z_p\) 的指定根展开：
\[
 \frac{x_i+y_i}{2r}=\sum_{h\ge0}\binom{1/n}{2h}z_i^{2h}.
\]
对 \(i,j\) 相减并提出 \(z_i^2-z_j^2\)。余下级数的首项 \(\binom{1/n}{2}\) 赋值为 \(-2D_6\)。第 \(h\ge2\) 项与首项之比的赋值至少为 \((2h-2)(s-D_6)-v_p((2h)!)>0\)，由 \(s-D_6\ge2\) 及 Legendre 公式即得，且下界趋于无穷。最后
\[
 z_i-z_j=2S(a_i-a_j)/T,\qquad z_i+z_j=-2Sa_k/T .
\]
有 \(p\nmid a_k\)，故得 (3)。此外 \(x_i,y_i\equiv1\bmod6\)，将它们的 \(n\) 次幂模 36 展开成 \(1+n(x_i-1)\)、\(1+n(y_i-1)\)，因 \(\gcd(n,36)=1\)，三个普通和还同余模 36。

## 4. 只用六个方向得到的全局高度不等式

令 \(\alpha_p=1-2^{-2/p}\)。六个 \(L_i,Q_i\) 全在 \([\alpha_p H^2,\,3H^2]\)。确实 \((ab)^{p/2}\le H^p/2\)，最小的 \(L_i\) 是 \(L_3=H^2-ab\)；含 \(c=-H\) 的二次型 \(Q\ge3H^2/4\)，另一项 \(a^2+ab+b^2\ge 2^{-2/p}H^2\)。上界由三项绝对值直接得到。

设六底的最大、最小为 \(M,m\)。三个不同的普通和分别落在 \([2m,2M]\)，由 (3) 及模 36 的结论，它们同余模 \(36p^{2(s-D_6)}\)。因此
\[
 36p^{2(s-D_6)}\le M-m\le M\bigl(1-(\alpha_p/3)^{1/n}\bigr)
                   \le M\,\log(3/\alpha_p)/n .
\]
代回 \(gM^n\le3H^2\)，得到无高度前提的反向界
\[
 \boxed{\displaystyle
 H^2\ \ge\ \frac g3
     \left(\frac{36\,p^{\,2s-D_6}}{\log(3/(1-2^{-2/p}))}\right)^{p^{D_6}}.} \tag{5}
\]
特别地，若
\[
 H<\sqrt{g/3}\left(36p^7/\log(3/\alpha_p)\right)^{p/2},             \tag{5a}
\]
则必有 \(\ell\in\mathcal P_6\) 满足 \(p\nmid v_\ell(V)\)。在 \(D_6=1\) 时这是 (5) 和 \(s\ge4\)。若 \(D_6\ge2\)，则 \(2s-D_6\ge D_6+4\ge6\)。令 \(b=36/\log(3/\alpha_p)>p^{-1}\)（例如 \(\alpha_p\ge1/(2p)\)），便有 \((bp^6)^p>bp^7\)，故 (5) 仍比 (5a) 的反向不等式强。这个高度门槛的对数为 \((7/2+o(1))p\log p+\tfrac12\log g\)。式 (1)、(3)、(5) 都不要求搜索相邻 Bernoulli 权。对一般第一情形，尚需能限制 \(s\) 或 \(H\) 的另一侧输入，才能把这些条件变为全称矛盾。

## 5. 同一个整数和上一颗有三个本原剩余比的素

仍令 \(D_6\ge1,\ n=p^{D_6}\)，置 \(A=T/g=x_i^n+y_i^n\)。它与六个底的乘积互素，且 \(p\nmid A\)。对任意正整数 \(R\)，令
\[
 C_R=\sum_{r=1}^R(2r^2+1),\qquad
 W_R=\sum_{r=1}^Rr(2r^2+1)=R(R+1)\big(R(R+1)+1\big)/2.
\]
则 \(A\) 有一个完整素幂因子（幺正因子） \(J_R\)，满足
\[
 J_R\ \ge\ \frac{ A^{1-3/p-W_R/n}}{2^{3+C_R}}
           \ \ge\ A^{1-3/p-(W_R+C_R+3)/n}.                         \tag{6}
\]
其每个素因子 \(\ell\) 使三个 \(\theta_i=-x_i/y_i\) 模 \(\ell\) 的阶**同时恰为 \(n\)**，且
\[
 \prod_{i=1}^3\theta_i^{b_i}\not\equiv1\bmod\ell
 \qquad (0< |b_1|+|b_2|+|b_3|\le R).                               \tag{7}
\]
例如 \(R=2\) 给 \(W_R+C_R+3=36<n(1-3/p)\)，故每次都能从原整数 \(T/g\) 取到至少一颗这样的素。它在六个二次余因子的支撑之外，且三比两两不等、两两不互为倒数。随 \(n\) 增长可取 \(R=\lfloor n^{1/4}\rfloor\)，因为 \(W_R/n\le1/2+O(n^{-1/4})\) 而 \(C_R/n=O(n^{-1/4})\)；此时 (6) 在充分大的 \(n\) 给 \(J_R>1\)。

证明。对 \(\ell^w\Vert A\)，三比在模 \(\ell^w\) 的 \(n\) 次幂都为一。若其一模 \(\ell\) 的阶小于 \(n\)，则 \(\ell^w\mid x_i^{n/p}+y_i^{n/p}\)：\(\ell\nmid n\)，故 \(n\) 次单位根的约化单射。在每个 \(\{\boldsymbol b,-\boldsymbol b\}\) 中选一个代表，用整数分子记录 \(\prod\theta_i^{b_i}-1\)，以正负指数分别换到两侧。此分子非零。事实上六底两两互素，且全异，每一对至少含一个大于一的底，故有理数 \(\theta_1,\theta_2,\theta_3\) 乘法独立。若某一关系模 \(\ell\) 成立，同一个约化单射使其分子被整个 \(\ell^w\) 整除。

三个低层和各至多 \(2A^{1/p}\)。每个关系分子绝对值至多 \(2M^{\|\boldsymbol b\|_1}\le2A^{\|\boldsymbol b\|_1/n}\)。范数为 \(r\) 的向量有 \(4r^2+2\) 个，按整体符号配对后恰为 \(2r^2+1\) 个。用这些整数乘积与 \(A\) 的最大公因数除 \(A\)，即得 (6) 第一式，其保留的素幂均满足 (7)。因六个不同正整数使 \(M\ge2\)，故 \(A\ge2^n\)，得到第二式。这个结论指定的是 \(T/g\) 的真实素因子；它与其它非零相位方向的交集没有在这里确定。

[复算程序](verify_six_quadratic_factors_and_equal_power_sums.py) 在整数多项式环展开 (4) 及判别 (3) 的两个线性因子；在 1543 个驯相位向量上独立核对六条直线与零向量，在 216 个有指定深度的局部差值上以逐位开根复核 (3)，并逐项比较 625 个模素数及其三次幂的短关系。局部试例验证估值恒等式，不假定存在整数费马反例。命令为

~~~text
python research/verify_six_quadratic_factors_and_equal_power_sums.py
~~~
