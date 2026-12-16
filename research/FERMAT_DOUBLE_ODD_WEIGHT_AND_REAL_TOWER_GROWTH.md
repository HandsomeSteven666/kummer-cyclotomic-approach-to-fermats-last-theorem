# 二重奇权上的圆分杯积与实圆分塔的增长

秩五剩余谱的分类及其在有限阶子域上的进一步限制分别见本文第 5 节和[剩余特征的阶与实子域类数](FERMAT_CHARACTER_ORDERS_IN_THE_REMAINING_RANK_FIVE_SPECTRA.md)。

令 \(K=\mathbf Q(\zeta_p)\)，\(K_n=\mathbf Q(\zeta_{p^{n+1}})\)，\(A_n=\mathrm{Cl}(K_n)\{p\}\)，\(X=\varprojlim_N A_n\)，\(\Lambda=\mathbf Z_p[[T]]\)，\(\gamma=1+T\)。考虑普通类群 \(A_0/p\) 只有奇权 \(d\) 的维数为二、偶权 \(\epsilon=1-d\) 的维数为一的谱。置 \(\chi=\omega^d,\ \theta=\omega^{1+d}\)。有 \(\theta\ne\omega^\epsilon\)，否则 \(2d=0\bmod p-1\)，非平凡奇权 \(d\) 只能是二次权，其类数 \(p\) 部由二次子域的类数界为零。权 \(1,-1\) 也都消失。令 \(M=X_\chi(1)\)，令 \(P_d\subset (A_0/p)_\chi(1)\) 为第一层所有圆分 \(p\)-单位杯积的像所张成的空间。[底层控制与特殊权核对](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

## 1. 整循环、有理循环与单个主分量

令 \(\mathfrak m=(p,T)\)。由同一控制定理及 Nakayama，\(X_\theta=0\) 且 \(\dim M/\mathfrak m M=2\)。Wake–Wang-Erickson 推论 5.1.2 的第一句给 \(\Upsilon:M\longrightarrow H^-/IH^-\) 是整同构。该推论给反向 \(\varpi\) 整同构的第二句另假设 \(M\) 整循环；本谱恰需要两个整生成元。Ferrero–Washington 的 \(\mu=0\) 及负权无非零有限 \(\Lambda\)-子模给 \(M\) 为有限自由 \(\mathbf Z_p\)-模。[Wake–Wang-Erickson，推论 5.1.2 及引理 2.2.5](https://people.brandeis.edu/~cwe/pdfs/opmf.pdf)

**满像判据。** 若 \(M_\mathbf Q=M\otimes\mathbf Q_p\) 关于 \(T\) 的作用为循环模，则 \(\dim P_d=2\)。由 \(\Upsilon\) 的同构，Fukaya–Kato §7.2.5 的 \(C(h)\) 成立。定理 7.2.8(1) 给 \(\varpi\) 从源模去其 \(\mathbf Z_p\)-扭后整同构到 \(M\)。映至底层时各有限层模符号的取值正是圆分杯积，故其像生成整个二维目标。等价的引证是 Wake 引理 5.8 与定理 5.7。特征多项式的不可约因子均无重数是这个判据的一个充分条件。[Fukaya–Kato，§§7.2.5–7.2.10，第 88–89 页](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=88) · [Wake，§5A，定理 5.7、引理 5.8](https://msp.org/ant/2015/9-1/ant-v9-n1-s.pdf#page=67)

**部分像判据【本稿推导】。** 若 \(M_\mathbf Q\) 有一个非零的循环不可约主分量，则 \(\dim P_d\ge1\)。这里是对一个不可约多项式的**整个**主分量只占一个初等因子。若 \(M\) 作为整 \(\Lambda\)-模又不可分解，则 \(\dim P_d=2\)。

为证，令 \(L=\varpi\Upsilon\in\operatorname{End}_\Lambda(M)\)，\(\xi\) 为 \(M\) 的特征幂级数。Fukaya–Kato 定理 7.2.3(1) 经 \(\Upsilon\) 传递给 \(\xi'(1-L)=0\) 在 \(M_\mathbf Q\) 上成立；导数乘以单位不影响此式，\(\xi\) 本身湮灭 \(M_\mathbf Q\)。若某一不可约因子 \(g\) 的整个主分量是 \(\mathbf Q_p[T]/g^a\)，则 \(\xi\) 在 \(g\) 处的重数恰为 \(a\)，而 \(\xi'\) 在该处为 \(g^{a-1}\) 乘以单位。\(L\) 在此循环模上是标量，\(1-L\) 的标量在理想 \((g)\) 内。故这一主分量上 \(L\) 的全部特征值为 1。[Fukaya–Kato，定理 7.2.3(1) 及引理 10.2.2](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=88)

若底层杯积像为零，则 \(L M\subseteq\mathfrak m M\)。因 \(M/pM\) 是有限长度的 \(\mathbf F_p[[T]]\)-模，存在 \(N\) 使 \(\mathfrak m^NM\subseteq pM\)。于是 \(L^{Nn}M\subseteq p^nM\)，与特征值 1 冲突。若 \(\dim P_d<2\)，则 \(L\) 在 \(M/\mathfrak m M\) 非满。将 \(L\) 模 \(p\) 的特征多项式按零根与非零根分解，再用 Hensel 引理及 Bézout 恒等式，分解
\[
             M=M_{\rm inv}\oplus M_{\rm nil}.
\]
两项均为 \(\Lambda\)-直和项；\(L\) 在第一项可逆，在第二项拓扑幂零。前文的特征值 1 保证第一项非零，底层非满保证第二项非零。因 \(M\) 恰需两个 \(\Lambda\) 生成元，两个直和项各需一个。于是存在单个循环有理主分量时，底层未满还迫使 \(M\) 整分解为两个非零循环模。

尤其若 \(P_d=0\)，\(\xi\) 的**每个**不可约因子都对应至少两个 Jordan 块，因整生成元数为二而恰为两个。仅从合成关系 \(\xi'(1-L)=0\) 不能再推出正的无条件下界。例如取抽象格 \(M=(\Lambda/(T-p))^2\)，\(\xi=(T-p)^2,\ \Upsilon=1,\ \varpi=0\)，则导数作用为零而 \(M/\mathfrak m M\) 仍二维。此例只测试所引恒等式的逻辑强度。

还有一个可由单个有限层检验的部分像判据。取 Fukaya–Kato 定理 7.2.3(2) 的相容类 \(b=(\{p,1-\zeta_{p^{n+1}}\})_{n\ge0}\) 的本特征分量，在原文的系数扭约定下视为 \(M\) 的元素。定理给 \(L b=b\)。若 \(b\) 的任意有限层坐标非零，例如该坐标经模 \(p^a\) 上同调符号检验非零，则 \(b\ne0\)。由 \(M\) 无 \(\mathbf Z_p\) 扭，\(L\) 在 \(M_\mathbf Q\) 上有特征值 1。于是上面的幂零与直和论证给 \(\dim P_d\ge1\)，且 \(M\) 整不可分解时给 \(\dim P_d=2\)。非零的有限层坐标可以高于底层。[Fukaya–Kato，定理 7.2.3(2) 及 §10.3](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=88)

## 2. 实圆分塔任一层的稳定给二维杯积

**有限层判据【本稿推导】。** 若对某个 \(n\ge0\) 有
\[
               |A_{n+1}^{(\omega^\epsilon)}|
                     = |A_n^{(\omega^\epsilon)}|,
\]
则 \(\dim P_d=2\)。反过来，若 \(\dim P_d<2\)，对每个 \(n\) 均有
\[
       |A_{n+1}^{(\omega^\epsilon)}|\ge p\,|A_n^{(\omega^\epsilon)}|,
           \qquad |A_n^{(\omega^\epsilon)}|\ge p^{n+1}.
\]

写 \(Y=X_{\omega^\epsilon}\)、\(\Omega_n=\gamma^{p^n}-1\)。圆分塔唯一野素主且全分歧，使 \(A_n^{(\omega^\epsilon)}=Y/\Omega_nY\)，层间范数是自然满射。等阶给 \(\Omega_nY=\Omega_{n+1}Y\)。由于 \(\Omega_{n+1}/\Omega_n=\sum_{i=0}^{p-1}\gamma^{ip^n}\in\mathfrak m\)，Nakayama 使 \(\Omega_nY=0\)。因此 \(Y\) 本身已等于有限层。其余实权均因底层为零而由 Nakayama 为零，故 \(X^+\) 有限。Iwasawa 的局部单位正合列与 Iwasawa 伴随对偶随即给负权分量 \(M\) 伪循环，即 \(M_\mathbf Q\) 循环。这里仅用“\(X^+\) 有限蕴含伪循环”这一已证蕴含，并没有假设 Greenberg 猜想在这个素数成立。由第 1 节满像判据得证。若底层未满，则每一对相邻实层类群都是不等阶的有限 \(p\)-群，范数满性给所列不等式。[Wake–Wang-Erickson，§2.1，推论 2.1.3 至引理 2.1.6](https://sites.pitt.edu/~caw203/pdfs/pseudogorenstein.pdf#page=8)

这些判据分别使用可核的塔层等阶、有理主分量结构或整格不可分解性。仅给底层维数谱 \((2,1)\) 时，本文尚未从该谱本身推出 \(P_d\) 至少一维。对于已验证 Vandiver 的素数，底层实权本来为零，不会出现本谱。

## 3. 两个相反的单奇权及其逐因子判据

改设 \(r_d=r_{-d}=r_{1-d}=1\)，三权互异，其余 \(r_s=0\)，其中 \(d\) 为奇数。权 \(d\) 相邻的偶权 \(1+d\) 为零，其杯积线由 Wake–Wang-Erickson 推论 5.1.2 生成。在另一条线使用他们的记号
\[
  \chi=\omega^{-d},\qquad \theta=\omega\chi=\omega^{1-d},\qquad
  M=X_\chi(1),\quad Y=X_\theta,\quad W=(H^-/IH^-)_\theta .
\]
令 \(\xi\) 为 \(M\) 的特征幂级数，变量与 \(Y\) 取自原文的同一个 \(\Lambda\)；取特征理想前已在 \(M\) 上作一次 Tate 扭。\(M\) 是非零有限自由 \(\mathbf Z_p\)-模；\(M/\mathfrak mM\) 一维，故 \(M\) 整循环。\(Y/\mathfrak mY\) 也一维，故 \(Y\ne0\)。下面的局部化均在 \(\Lambda\) 上进行。

**逐因子判据【本稿推导】。** 取 \(\xi\) 的魏尔斯特拉斯多项式，在 \(\mathbf Z_p[T]\) 中分解为首一不可约因子。若其中一个因子 \(g\) 满足下列两式之一，则 \(\varpi:W\to M\) 在整系数上满射，底层 \(P_{-d}\) 生成该一维分量。与 \(P_d\ne0\) 合用，两个不同权的子式定理排除该谱下的费马反例。
\[
                       v_g(\xi)=1\,,\qquad\text{或}\qquad Y_{(g)}=0 .
\]
允许其它所有因子均有重数或属于 \(Y\) 的支撑。若本分量的相容符号 \(b=(\{p,1-\zeta_{p^{n+1}}\})_n\) 在任一有限层非零，同样成立。[两个不同权的子式定理](FERMAT_INTERIOR_CUP_ROWS_AND_RANK_THREE_CONTRADICTION.md)

**证明。** 记 \(R=\Lambda_{(g)}\)，\(a=v_g(\xi)\)，两原始映射为 \(\Upsilon:M\to W,\ \varpi:W\to M\)。\(L=\varpi\Upsilon\) 在整循环模 \(M\) 上为一个标量 \(u\in\Lambda/\operatorname{Ann}M\)。Fukaya–Kato 给的是 \(\xi'(\Upsilon\varpi-1)=0\) 在 \(W[1/p]\) 上的恒等式。因为 \(p\notin(g)\)，它在 \(W_{(g)}\) 上成立。[Fukaya–Kato，定理 7.2.3(1)](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=88)

若 \(a=1\)，\(\xi'\) 在 \(R\) 中可逆，故 \(\Upsilon\varpi=1\) 于 \(W_{(g)}\)。该模非零。具体地，取尖点 Hecke 代数中由 \((g)\) 及 Eisenstein 理想确定的素理想 \(\mathfrak p\)；\(h_{\mathfrak p}/Ih_{\mathfrak p}=R/(\xi)\ne0\)，而 \(H^-_{\mathfrak p}\) 是非零典范模，Nakayama 给 \(H^-_{\mathfrak p}/I H^-_{\mathfrak p}\ne0\)。于是任取 \(s\ne0\) 于 \(W_{(g)}\)，有 \(\varpi s\ne0,\ L(\varpi s)=\varpi s\)。因此 \(u-1\) 非单位，否则它在所有局部化上可逆。此步没有要求 \(Y_{(g)}=0\)。[Wake–Wang-Erickson，§7.4、推论 8.1.2 的长度比较](https://sites.pitt.edu/~caw203/pdfs/pseudogorenstein.pdf#page=48)

若 \(Y_{(g)}=0\)，Wake–Wang-Erickson 推论 8.1.2(1) 给 \(\Upsilon_{(g)}\) 同构。这时才把上述导数恒等式传到 \(M_{(g)}\simeq R/(g^a)\)。在特征零中 \(g\) 可分，故 \(v_g(\xi')=a-1\)。因此 \((u-1)g^{a-1}=0\) 在 \(R/(g^a)\) 中，\(u-1\) 属于其极大理想，整模上的 \(u-1\) 也非单位。这里即使 \(a>1\) 亦可使用。[Wake–Wang-Erickson，推论 8.1.2(1)、8.1.3(1) 及证明](https://sites.pitt.edu/~caw203/pdfs/pseudogorenstein.pdf#page=49)

两种情形均有 \(u\equiv1\bmod\mathfrak m\)，从而 \(L\) 为整自同构，\(\varpi\) 满射。若有限层检出 \(b\ne0\)，Fukaya–Kato 定理 7.2.3(2) 直接给 \(Lb=b\)，同样使 \(u-1\) 非单位。通过有限层模符号与圆分单位杯积的相容性，得到所述底层满像。[底层相容性与控制](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

特别地，若 \(P_{-d}=0\)，则 **每个** \(g\mid\xi\) 均满足 \(v_g(\xi)\ge2,\ Y_{(g)}\ne0\)，且 \(b=0\)。于是 \(\operatorname{rad}(\xi)\mid\operatorname{char}_\Lambda Y\)。第 2 节的范数和 Nakayama 论证还给 \(|A_{n+1}^{(\theta)}|\ge p|A_n^{(\theta)}|\) 对所有 \(n\) 成立。两相邻层等阶即会使 \(Y\) 有限，进而使每一处 \(Y_{(g)}\) 为零。

**Bernoulli 数与负权类群的整除。** 设 \(k\in[2,p-3]\) 是 \(1+d\bmod (p-1)\) 的偶代表，故 \(\chi=\omega^{1-k}\)。记 \(s=\sum_{g\mid\xi}v_g(\xi)\)，求和只取不同首一不可约因子。若 \(P_{-d}=0\)，则 \(s\ge2\)，并且
\[
  v_p(B_m/m)\ge s\quad(m\ge2,\ m\equiv k\bmod(p-1)),\qquad
  v_p(|A_n^{(\chi)}|)\ \ge s(n+1)\quad(n\ge0).
\]
只要在此同余类中找到一个 \(v_p(B_m/m)=1\)，第一式即排除此双单奇权谱，特别可取 \(m=k\)。第二式的证明还给出每一次负权相邻层增长的 \(p\)-进赋值至少为 \(s\)。

为证，去掉一次 Tate 扭，取 \(f\) 为 \(X_\chi\) 的首一特征多项式。Tate 扭是把 \(1+T\) 乘以 \(1+p\mathbf Z_p\) 中的单位所定义的变量自同构，保留各不可约因子的重数及 \(\mathfrak m\)。所以 \(f\in\mathfrak m^s\)。由 Mazur–Wiles 主定理，其分支是 \(L_p(\omega^k,z)\)，在 \(z=1-m\) 给 \(-(1-p^{m-1})B_m/m\)。插值变量在 \(p\mathbf Z_p\) 中，乘以 \(\Lambda\) 的单位或改变拓扑生成元都保留赋值。因此 \(f\in\mathfrak m^s\) 给第一式。[Mazur–Wiles，主定理](https://doi.org/10.1007/BF01388599) · [此权下的插值公式及定理 2.5.1](https://www.math.ucla.edu/~sharifi/misc/aws-iwasawa.pdf#page=21)

模 \(p^2\) 的整条插值限制只需检验 \(m=k\) 和 \(m=k+p-1\)。实际取插值幂级数 \(F(T)=a_0+a_1T+\cdots\)，两处参数 \(t_0,t_1\) 均在 \(p\mathbf Z_p\)，且 \(v_p(t_1-t_0)=1\)，因为参数指数之差为 \(p-1\) 而拓扑生成元为 \(1+p\)。若两处值均在 \(p^2\mathbf Z_p\)，由 \(F(t_i)\equiv a_0+a_1t_i\bmod p^2\) 可知 \(p\mid a_1,\ p^2\mid a_0\)。故所有此分支插值皆在 \(p^2\mathbf Z_p\)。反向显然。这个二值检验只刻画模 \(p^2\) 的插值限制；它仍容许 \(F\) 有单因子。

对第二式，在有限自由 \(\mathbf Z_p\)-格 \(X_\chi\) 上令 \(T=\gamma-1\)。其特征多项式是 \(f\)；控制定理给 \(|A_n^{(\chi)}|=|\det(\Omega_n(T))|_p^{-1}\)。写 \(f=\prod h^{a_h}\) 且 \(\Omega_n(T)=\prod_{j=0}^n\Phi_{p^j}(1+T)\)，其中 \(\Phi_1(1+T)=T\)。对每个 \(j\)，\(h\) 与 \(\Phi_{p^j}(1+T)\) 模 \(p\) 都是 \(T\) 的正次幂，故它们的结式是 \(p\) 的倍数。所有结式非零，因为每层类群有限。每一层的新增因子因此至少贡献 \(\sum_h a_h=s\) 的赋值，包括底层；相乘即得所示下界。

**适用边界。** 底层谱给 \(Y\ne0\)，不能据此决定任一高度一素理想处 \(Y_{(g)}\) 的支撑。反射不等式比较的是底层维数。Sharifi 的跨权定理 3.2.1 要求两个不规则指标 \(k,k'\) 对应的偶类群分量均为零；此处 \(\{k,k'\}\equiv\{1-d,1+d\}\bmod(p-1)\)，其中一个恰非零。该定理所配对的共同单位指标 \(k+k'-1\equiv1\) 也只给端项。故这里没有从 \(P_d\ne0\) 直接推出 \(P_{-d}\ne0\) 的镜像等式。[Sharifi，定理 3.2.1 及证明](https://www.math.ucla.edu/~sharifi/selmer.pdf#page=26)

Ohta 原文在驯水平 \(N=1\) 陈述了 \(\Upsilon\) 的同构，其论证使用虚二次域 Hecke \(L\) 值沿反圆分扭的模 \(p\) 非零性。Sharifi 后来的论文明列这项附加输入。Vu 在 §4.3.3 定位到 Ohta 第 381 页引用的 Hida 稠密性结果，并指出所需的量词。Hida 的订正给出相关字符的 Zariski 稠密性；除有限个外的全体字符是否满足条件仍未解决。此处使用的两个逐因子分支均有独立于这项非零输入的证明。若另行确立所需的 \(\Upsilon\) 整同构，则 \(M\) 整循环已经给出有理循环，Fukaya–Kato 定理 7.2.8(1) 即给 \(\varpi\) 满射。[Ohta，第二部分定理 6.2.2 及第 411 页](https://www.jstage.jst.go.jp/article/jmath/72/2/72_333/_pdf#page=77) · [Sharifi，JEMS，§1.1](https://doi.org/10.4171/JEMS/1519) · [Vu，§4.3.3](https://escholarship.org/content/qt4th7g01n/qt4th7g01n.pdf?t=s5yp21#page=148) · [Castella–Liu–Wan，勘补 §1](https://web.math.ucsb.edu/~castella/CLW-addendum.pdf) · [Hida 的订正](https://www.math.ucla.edu/~hida/EllrevF.pdf)

## 四、实塔有限时全部奇权的杯积像与类秩四、五

**命题。** 设 \(p\ge37\)，\(X^+=\varprojlim_n A_n^+\) 有限。对每个非零底层奇权 \(d\)，圆分 \(p\)-单位的杯积像 \(P_d\) 等于整个 \(A_0^{(d)}/p\) 的 Tate 扭。特别，若 \(h=\dim_{\mathbf F_p} A_0/p\le5\)，则指数 \(p\) 的费马方程无非平凡整数解。

**证明。** 写 \(\chi=\omega^d,\theta=\omega\chi\)，取驯水平 \(N=1\)。有非零类群的奇权排除了 \(\chi=\omega,\omega^{-1}\) 两个例外，故 \(\theta\) 满足 Wake–Wang-Erickson 的特征假设。他们在推论 2.1.3 及猜想 2.1.5 后用局部单位和岩泽伴随说明，\(X^+\) 有限蕴含 \(X^-\) 伪循环。因此 \(X_\chi(1)[1/p]\) 在 \((\Lambda/\xi_\chi)[1/p]\) 上循环，因伪同构的有限核与余核均在倒转 \(p\) 后消失。另一方面 \(X_\theta\) 是 \(X^+\) 的直和因子，故有限。推论 8.1.3(2) 给出去掉源的 \(\mathbf Z_p\)-挠子群后 \(\varpi\) 到 \(X_\chi(1)\) 的整同构，特别是到这个目标的整满射。[Wake–Wang-Erickson，§2.1，第 8 页](https://arxiv.org/pdf/1505.05128#page=8) · [同文，推论 8.1.3(2)](https://arxiv.org/pdf/1505.05128#page=49)

在 \((p,\gamma-1)\) 处取商仍满。唯一分歧素点全分歧且主，给出 \((X_\chi)_\Gamma=A_0^{(d)}\) 的控制；Tate 扭在模 \(p\) 后对 \(\Gamma\) 平凡。圆分单位范数与模符号降层相容，专化的像就是底层圆分 \(p\)-单位的杯积像 \(P_d\)。因而 \(\dim P_d=\dim A_0^{(d)}/p\)。[有限层的杯积公式、源的生成及控制](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

记 \(h^\pm=\dim A_0^\pm/p\)。逐权反射不等式 \(r_j\le r_{1-j}\) 对全部偶数权 \(j\) 求和，给出 \(h^-\ge h^+\)，从而 \(h^-\ge\lceil h/2\rceil\)。当 \(h=4\)，至少一个奇权杯积像非零；当 \(h=5\)，若只有一个非零奇权，其杯积像至少三维，否则已有两个不同的非零奇权。四个局部化核类及一阶、二阶子式的次数界分别排除这两个秩的第二情形。类秩至多三的第二情形由同一核维数界直接排除。第一情形在 \(p\ge43,h\le5\) 时违反 Eichler 界，余下的 \(37,41\) 由已知的类秩一与正则性覆盖。[核维数、子式与小素核对，第 5 节](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md)

**有限层检验。** 实塔有限等价于某两相邻层有 \(|A^+_n|=|A^+_{n+1}|\)。一个方向取足够大的 \(n\) 使 \(\Gamma^{p^n}\) 在有限 \(X^+\) 上作用平凡；另一方向由第 2 节的精确控制及 Nakayama 引理。因此类秩四、五的假想反例必有一个固定偶权 \(j\)，对所有 \(n\ge0\) 均有 \(|A_{n+1}^{(j)}|\ge p\,|A_n^{(j)}|\)。这是可在有限层验证的充分排除条件；实塔对任意素数的普遍有限性仍是 Greenberg 猜想。

## 五、第五个核类给出的秩六判据与秩五剩余谱

**实塔有限时可推广到 \(h\le6\)。** 二次同源上的六点对称迹使每个非超椭圆普通商的局部化核至少五维。于是 \(h\le4\) 的第二情形直接矛盾，\(h=5\) 只需一个奇权杯积像非零，\(h=6\) 只需两个独立的杯积投影。后一结论允许同一个奇权有二维杯积像。确实，若同权两投影的内部首行相同，消去首项后仍是非零投影，由内部非消失定理知其仍有内部首行，且首行严格后移。两首行给非零三角子式。不同权时可直接用首末行判据。这两种情形都给次数至多 \(p-5\)，而至少 \(p-7\) 个普通非超椭圆参数及两个各二重的尖点要求次数至少 \(p-3\)。若 \(X^+\) 有限，第 4 节给全部奇权满像，\(h=6\) 时其总维数至少三，满足所需条件。第一情形在 \(p\ge59,\ h\le6\) 时由 Eichler 界排除；\(37\le p<59\) 的素数除 \(37\) 的类秩为一外均正则。第 4 节的相邻实层等阶检验由此也适用于秩六。[二次同源与第五个核类，第 4 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [同权及异权二阶子式](FERMAT_INTERIOR_CUP_ROWS_AND_RANK_THREE_CONTRADICTION.md) · [Eichler 界](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md) · [小素类群资料](https://arxiv.org/pdf/1605.02398#page=1)

**不假设实塔有限的秩五分类。** 对模 \(p-1\) 的奇数权 \(d\)，记 \(a_d=r_{1-d}\)、\(b_d=r_d\)。反射给 \(b_d=a_d+\epsilon_d\)，其中 \(\epsilon_d\in\{0,1\}\)。若 \(b_d=1,\ a_{-d}=0\)，则该奇权已经满足逐权杯积生成定理，故第五个核类排除反例。除这种情况外，全部可能的谱恰落入下表，表内未列的维数为零。表中是这些已证必要条件所容许的谱。

| 类型 | 实权，以 \(a\) 标记 | 奇权，以 \(b\) 标记 |
|---|---|---|
| I | \(a_d=2\) | \(b_d=3\) |
| II | \(a_d=2\) | \(b_d=2,\ b_{-d}=1\) |
| III | \(a_d=a_{-d}=1\) | \(b_d=2,\ b_{-d}=1\) |

为证，置 \(s=\sum_d a_d\)，则 \(5=2s+\sum_d\epsilon_d\)。\(s=0\) 时有五个满足逐权判据的奇权。\(s=1\) 时三个不同下标的 \(\epsilon_d=1\)，至多两个下标遇到 \(a_d>0\) 或 \(a_{-d}>0\)，故仍有一条好权。\(s=2\) 时恰有一个下标的 \(\epsilon=1\)。若实部集中于 \(a_d=2\)，该下标为 \(d,-d\) 才能避免单好权，即 I、II。若实部分布于 \(a_d=a_t=1\)，则额外下标在这两者之外时有三个单奇权，而仅有两个相邻偶权可阻挡；在其中时可设额外下标为 \(d\)，此时单奇权 \(t\) 须有 \(a_{-t}>0\)，故 \(t=-d\)，即 III。这里出现的非零奇权均不自反：\(2t=0\) 的唯一可能奇权由虚二次子域的类数小于 \(p\) 排除。[逐权杯积与二次权消失](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

若 \(p\equiv1\bmod3\)，三循环商在普通类群权 \(0,1,2\bmod3\) 上分别要求总维数至少 \(2,2,1\)。I 只有两种权，无法满足。III 在 \(d\equiv0\) 时没有余二权，在 \(d\equiv1,2\) 时余零权均仅一维。II 在且仅在 \(d\equiv1\bmod3\) 时通过此检验，此时余零权的两维全部来自实权 \(1-d\)。因此该素数同余类只余 II 的这个分支。[三循环商的三个几何特征及普通权分配，第 4 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

**Bernoulli 数的必要整除。** I 要求所有正偶数 \(k\equiv1-d\bmod(p-1)\) 都满足 \(v_p(B_k/k)\ge3\)。II、III 要求对 \(k\equiv1-d\) 与 \(k\equiv1+d\) 两条分支中的所有正偶数均有 \(v_p(B_k/k)\ge2\)。对 \(1-d\) 分支，令 \(M=X_{\omega^d}\)，它是有限自由 \(\mathbf Z_p\)-模。若 \(\gamma-1\) 在一组整基上矩阵为 \(S\)，则 \(TI-S\) 给出其平方 \(\Lambda\) 表示矩阵。模极大理想的余核维数为 \(b_d\)，消去单位主元后，留下 \(b_d\) 阶矩阵且全部元素属于 \((p,T)\)。特征多项式因而属于 \((p,T)^{b_d}\)。第 3 节的主定理与插值论证给出 \(v_p(B_k/k)\ge b_d\)。在 II、III 的 \(1+d\) 分支，\(b_{-d}=1\) 给对应整循环模，而单个非零杯积投影已会排除反例。第 3 节的逐因子证明只需目标整循环，故其特征多项式的每个不可约因子均至少二重，且属于 \(X_{\omega^{1-d}}\) 的高度一支撑。于是同一插值论证给出另一分支的二次整除。就两分支的模 \(p^2\) 整除而言，每条分支各测一对相差 \(p-1\) 的正偶指标就已充足。现有判据尚容许表列的多重零及实塔增长。

I 的整条三次整除也可精确压缩为三个有限检验。更一般地，取 \(1\le m\le p\) 和同一分支的 \(k_j=k_0+j(p-1)\)（\(0\le j<m\)），相应插值参数写为 \(t_j=pz_j\)。因圆分拓扑生成元的 \(p-1\) 次幂模 \(p^2\) 不为一，\(z_j\bmod p\) 构成公差非零的算术级数。对 \(F(T)=\sum c_iT^i\)，若 \(F(t_j)\equiv0\bmod p^m\) 对这 \(m\) 点成立，则 Vandermonde 矩阵 \((z_j^i)_{0\le j,i<m}\) 在 \(\mathbf Z_p\) 可逆，故 \(p^ic_i\equiv0\bmod p^m\) 对全部 \(i<m\) 成立。所有 \(t\in p\mathbf Z_p\) 便有 \(F(t)\equiv0\bmod p^m\)，反向由定义即得。取 \(m=3\) 检验 I，取 \(m=2\) 分别检验 II、III 的两条分支。

**两条奇权的岩泽多项式约束。** 令 \(f_d=\operatorname{char}_\Lambda X_{\omega^d}\)，不作 Tate 扭；\(\iota\) 是 \(\gamma\mapsto\gamma^{-1}\) 的变量自同构。对 II、III 的剩余反例有
\[
                 \bigl(\operatorname{rad} f_{-d}\bigr)^2
                         \ \mid\ \iota(f_d)
                        \qquad\text{（在 \(\Lambda\) 中略去单位）}.
\]
所以有一个不可约因子不匹配便足以排除。由圆分主定理，两端可由两条奇权对应的 Kubota–Leopoldt 幂级数决定。

首先，任一奇权 \(c\) 若底层 \(P_c=0\)，则 \(f_c\) 的每个不可约因子至少二重，这一步容许 \(X_{\omega^c}\) 有多个生成元。确实，第 3 节的单因子证明在 \(g\) 处先给 \(W_{(g)}\ne0\) 及 \(\Upsilon\varpi=1\)，故 \(L=\varpi\Upsilon\) 在 \(M_{(g)}\) 固定非零向量。这里 \(M=X_{\omega^c}(1)\)，\(g\) 取相应扭后素因子。若 \(P_c=0\)，则 \(LM\subseteq\mathfrak mM\)。有限自由 \(\mathbf Z_p\)-格 \(M\) 上的 \(L\) 拓扑幂零，\(1-L\) 的几何级数逆保持格且与 \(\Lambda\) 作用交换，故在上述局部化也可逆，矛盾。去掉 Tate 扭保留每个因子的重数。特别是 I 的单条、II 和 III 的两条非零奇权均有此重因子限制。

其次，对 II、III 取 \(\chi=\omega^{-d},\ \theta=\omega^{1-d}\)。第 3 节用整循环的 \(X_\chi(1)\) 得到它的每一个高度一支撑素理想均在 \(X_\theta\) 的支撑内。再令 \(\mathfrak X_{\chi^{-1}}\) 为仅容许在 \(p\) 处分歧的阿贝尔岩泽模的相应分量，\(\#\) 表示取逆的 \(\Lambda\) 作用。Wake–Wang-Erickson 命题 2.2.6 的证明给出
\[
 \operatorname{Ext}^1_\Lambda(\mathfrak X_{\chi^{-1}}^\#(1),\Lambda)
       \simeq X_\theta,\qquad
 0\longrightarrow U_{\chi^{-1}}^\#(1)\longrightarrow
   \mathfrak X_{\chi^{-1}}^\#(1)\longrightarrow
   X_{\chi^{-1}}^\#(1)\longrightarrow0 ,
\]
其中局部单位项在 \(\Lambda\) 上自由秩一。局部化到高度一离散赋值环后，\(\operatorname{Ext}^1\) 的长度等于中项挠子模的长度；这个挠子模与左端的自由项交零，故嵌入右端。于是 \(X_\chi(1)\) 的全部高度一支撑包含于 \(X_{\chi^{-1}}^\#(1)\) 的支撑。两端同时去掉 Tate 扭，再用 \(f_d\) 的每个因子至少二重，得到所示整除。此处保留 \(\iota\)，因两个未扭角色的 \(\Gamma\) 作用互逆。[Wake–Wang-Erickson，命题 2.2.6 的证明](https://arxiv.org/pdf/1510.01661#page=4)
