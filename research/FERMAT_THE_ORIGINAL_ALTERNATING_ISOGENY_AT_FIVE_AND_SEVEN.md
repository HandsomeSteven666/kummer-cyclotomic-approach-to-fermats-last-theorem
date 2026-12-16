# 五次与七次费马 Prym 簇的原同源核

设 \(C_p:a^p+b^p+c^p=0,\ J_p=\operatorname{Jac}(C_p)\)，\(\pi:C_p\to X=C_p/A_3\)，\(\tau\) 为 \(X\) 上的剩余对合，\(B=\operatorname{Prym}(X\to X/\langle\tau\rangle)\)。三边权一根式在 \(J_p^\vee[p]\) 里给出 \(U\simeq\mu_p^3\)，交替组合限制到 \(B^\vee[p]\) 给出 \(U_B\simeq\mu_p\)。取对应商映射的对偶，得到本篇的两条**原同源**
\[
       \phi:J'\to J_p,\qquad \phi_B:B'\to B,
       \qquad\ker\phi=(\mathbf Z/p)^3,\quad\ker\phi_B=\mathbf Z/p .
\]
取 \(\Gamma_p\) 为 \(\mathbf Q(\mu_{p^2})\) 的唯一 \(p\) 次子域，\(\chi_p\) 为对应的非零 \(\mathbf F_p\) 字符。对这些核写 \(\Sha(A)[\psi]\) 表示 \(\Sha(A/\mathbf Q)\to\Sha(\operatorname{cod}\psi/\mathbf Q)\) 的核。[两同源的构造、局部配对和原核比较，§§5–7](FERMAT_THE_ALTERNATING_WEIGHT_ONE_CHARACTER_AND_THE_RATIONAL_CUSPIDAL_RETRACTION.md)

## 1. 七次原核是七阶群【本稿推导】

有
\[
 \begin{aligned}
 B(\mathbf Q)/\phi_B B'(\mathbf Q)&=0,&
 \mathrm{Sel}_{\phi_B}(B'/\mathbf Q)&=\langle\chi_7\rangle,&
 \Sha(B')[\phi_B]&\simeq\mathbf Z/7,\\
 J_7(\mathbf Q)/\phi J'(\mathbf Q)&\simeq(\mathbf Z/7)^2,&
 \mathrm{Sel}_{\phi}(J'/\mathbf Q)&=\langle\chi_7\rangle^3,&
 \Sha(J')[\phi]&\simeq\mathbf Z/7.
 \end{aligned}                                                       \tag{1}
\]
整体输入是 \(J_7(\mathbf Q)\) 的有限性，以及其七初等子群恰由两个有理尖点差生成。后一群同构于 \((\mathbf Z/7)^2\)。Camara 引理 3.1.5 的证明将有限性归于 Faddeev，将七初等部分及上述生成元归于 Tzermias。该引理还确定其余部分为 \((\mathbf Z/2)^2\)，这里只需其阶与七互素。[Tzermias，1998 年原论文](https://link.springer.com/article/10.1007/s002290050116) · [Camara，引理 3.1.5 及所用生成元](https://rivieresdusud.uasz.sn/bitstream/handle/123456789/2089/camara_these_2024.pdf#page=71)

三条根式在三个有理尖点的指数向量为 \((1,0,1),(0,1,-1),(-1,-1,0)\)。两个差张成二维平面 \(H=\ker\lambda,\ \lambda(x,y,z)=-x+y+z\)。整条 \(J_7(\mathbf Q)\) 的 Kummer 像恰为 \(H\)，其余素挠均被这个七次评价消去。对 \(Z\in B(\mathbf Q)\)，其交替评价是 \(\lambda(\Psi(\pi^*Z))\)，故所有这样的取值都为零。这证明 (1) 的两条有理像。

所有 \(q\ne7\) 的同源条件恰允许不分歧字符，无穷处没有限制。因此对 \(\phi_B\) 而言，唯一待验的全局字符线是 \(\langle\chi_7\rangle\)；对 \(\phi\) 是其三份直和。在野处，取六次单位根 \(t\in\mathbf Q_7,\ t\equiv3\bmod7,\ w=t^{-1}=1-t\)，即得 \(t^7+w^7=1\)。其交替一次相位为
\[
       \frac{(T+1)(2T-1)(T-2)}{T(1-T)}=6\quad(T=3\bmod7).
\]
三循环商的反不变差另乘六，仍非零。另取 \(t=7,\ w=(1-7^7)^{1/7}\)，相对于 \(t=0,w=1\) 的三个局部不分歧方向系数为 \((1,0,-1)\) 的非零倍；其 \(S_3\) 轨道张成三维。从这组点可消去不分歧部分并取到交替分歧字符，再加入两条有理尖点差就取到全部三个分歧方向。故前述两个全局字符上界全部实现为 Selmer 类。使用
\[
 0\longrightarrow B(\mathbf Q)/\phi_B B'(\mathbf Q)
 \longrightarrow\mathrm{Sel}_{\phi_B}(B'/\mathbf Q)
 \longrightarrow\Sha(B')[\phi_B]\longrightarrow0
\]
及另一条同源的同型正合列，即得 (1)。此论证只使用同源核上的精确序列，无需假设整个 Tate–Shafarevich 群有限。[尖点野展开和局部消元，§6](FERMAT_THE_ALTERNATING_WEIGHT_ONE_CHARACTER_AND_THE_RATIONAL_CUSPIDAL_RETRACTION.md)

**一个周期和指数均为七的主齐性空间。** 取 \(e\in\ker(\phi_B)(\mathbf Q)\) 为生成元。在 \(B'_{\Gamma_7}\) 上以平移 \(e\) 来扭曲 \(\operatorname{Gal}(\Gamma_7/\mathbf Q)\) 的一个生成元，其余作用按群律延拓。所得 \(B'\) 主齐性空间的类恰为 \(\chi_7e\) 在 (1) 中的像，差一个允许的符号。它在每个完备化均有点，在 \(\mathbf Q\) 上无点，在显式的七次域 \(\Gamma_7\) 有点。它的周期为七。任一有点扩域的次数由限制–核限制被其周期整除，即次数必为七的倍数；结合七次分裂域，指数也恰为七。前稿的非对角第一情形点将迫使此原核为零，所以在 \(p=7\) 由同源法排除该分支。此指数本已处于经典结果范围。

事实上这已给出指数七第一情形的完整反证。对 \(T=2,3,4,5,6\)，\(T^7+(1-T)^7-1\bmod49\) 依次是 \(28,0,35,0,28\)。由于改动 \(T\) 的模七提升不改变该值，第一情形只能取 \(3,5\)。两者均非对角，均被 (1) 排除。

可用下式指定分裂域。取 \(\xi=\zeta_{49}\) 与 \(\theta=\sum_{h\in\{1,18,19,30,31,48\}}\xi^h\)，则 \(\Gamma_7=\mathbf Q(\theta)\)，且其极小多项式为
\[
      Y^7-21Y^5-21Y^4+91Y^3+112Y^2-84Y-97 .
\]
这六个指数构成 \((\mathbf Z/49)^\times\) 的六阶子群。对 \(\Phi_{49}\) 取结式得到上式的六次方，且上式在 \(\mathbf Q\) 上不可约；\(\xi\mapsto\xi^8\) 诱导七次群的生成元。

**原同源四维源的有理极化。** 在 \(p=7\) 有 \(\dim B=4\)。\(\pi^*:B\to J_7\) 的核被三消去，因为 \(\pi_*\pi^*=[3]\)。其有理七初等像既属于符号表示，又位于已知的有理尖点标准表示，两者不交。故 \(B(\mathbf Q)\{7\}=0\)。在 \(B\) 上限制 \(J(X)\) 的典范主极化 \(\lambda_B\)，核为与正不变子簇的交，故被二消去：对合保持主极化，正不变子簇 \((1+\tau)J(X)\) 与 \(B=(1-\tau)J(X)\) 正交，且二者维数相加为 \(g(X)\)。因此 \(B^\vee(\mathbf Q)\{7\}=0\)。\(B'\) 与 \(B\) 同源，有理点群亦有限。现在
\[
       B'(\mathbf Q)\{7\}\simeq\mathbf Z/7,\qquad
       (B')^\vee(\mathbf Q)\{7\}=0.
\]
第一式由 \(\phi_B\) 的核为常值七阶群，第二式由前稿已证的对偶 Selmer 消失，即 \(\widehat\phi_B:B^\vee(\mathbf Q)\to(B')^\vee(\mathbf Q)\) 满射得到。每个定义在 \(\mathbf Q\) 的极化 \(B'\to(B')^\vee\) 都杀掉这条七挠线。极化次数是平方，所以必被 \(49\) 整除。沿 \(\phi_B\) 拉回 \(\lambda_B\) 即得次数等于 \(49\deg\lambda_B\) 的有理极化，其七进赋值恰为二。这也解释了为什么不能在该源上通过一份次数素于七的有理极化，把已经证明的对偶核消失搬回原核。[对偶 Selmer 群无条件消失，§7](FERMAT_THE_ALTERNATING_WEIGHT_ONE_CHARACTER_AND_THE_RATIONAL_CUSPIDAL_RETRACTION.md)

## 2. 五次的交替野像只有不分歧线【本稿推导】

当 \(p=5\)，\(g(X)=2,\ g(X/\langle\tau\rangle)=0\)，故 \(B=\operatorname{Jac}(X)\)。有
\[
   \operatorname{im}\big(B(\mathbf Q_5)\to H^1(\mathbf Q_5,\mathbf F_5)\big)
       =H^1_{\mathrm{nr}}(\mathbf Q_5,\mathbf F_5),\qquad
   \mathrm{Sel}_{\phi_B}(B'/\mathbf Q)=0,\qquad
   \Sha(B')[\phi_B]=\Sha(J')[\phi]=0.                                 \tag{2}
\]
特别地，五次的原同源核与七次的 (1) 不同。以下只用野处的上界即可得两项消失。

**次数不超过六的当地闭点。** 令 \(O\) 为三个有理尖点在 \(X\) 上的共同像。由 Riemann–Roch，每个 \(D\in B(\mathbf Q_5)\) 都有 \(D=[E-2O]\)，其中 \(E\) 是有效二次有理除子；有理基点 \(O\) 保证它实际由有理线丛给出，次数二的线丛必有有理截面。每个 \(E\) 中的闭点在有理的三循环商映射 \(\pi\) 下，其几何原像或是一个三重点，或构成一个常值三阶群的扭子。因此 \(\pi^*E\) 所出现每个闭点的剩余域 \(L/\mathbf Q_5\) 的次数只可能是 \(1,2,3,6\)。其分歧指数 \(e\) 也属于这个集合，尤其 \(5\nmid e,\ 4\nmid[L:\mathbf Q_5]\)，\(L\) 不含非平凡五次单位根。拉回 \(\pi^*O\) 是三个有理尖点之和，在交替字符上取值零。

记 \(K_5=\mathbf Q_5(\zeta_5),\ \varpi=\zeta_5-1\)。对于上述闭点 \(P\)，计算三边的绝对交替值的域范数，亦即取遍 \(L\) 的所有 \(\mathbf Q_5\) 嵌入而固定 \(\zeta_5\) 后，把各函数值相乘。这一描述即使 \(K_5\cap L\ne\mathbf Q_5\) 也成立，因为它同时取 \(K_5\otimes_{\mathbf Q_5}L\) 的全部分量。只需证明交替乘积在 \(K_5\) 的 \(\varpi\) 一次数字为零：在 \(\mathbf Q_5\) 的二维字符空间中，不分歧线的 Kummer 像位于 \(U_5\)，而全分歧圆分线由 \([\zeta_5]\) 给出，一次数字等于一。这里可以去掉整体符号 \(\pm1\)，它是五次幂。五次原根不属于 \(L\)，故下面所求函数在精确尖点处亦无几何零极点，遇到 \(0,1,\infty\) 时按其单位值取值。

**三个坐标都为剩余单位。** 写 \(t=-a/c,\ w=-b/c\)，剩余域为 \(k\)，\(T=\bar t,\ W=\bar w=1-T\)。有 \(T,W\ne0,1\) 及 \(-T/W\ne1\)。定义 \(\mathcal L_5(X)=\sum_{j=1}^4X^j/j\in\mathbf F_5[X]\)。必有 \(\mathcal L_5(T)=0\)。否则，置 \(s=t+w-1\)，则
\[
 (1+s)^5-1=5J(t,w),\quad
 J(t,w)=tw(t^3+2t^2w+2tw^2+w^3),\quad \overline{J(t,w)}=\mathcal L_5(T)\ne0.
\]
右端的归一化 \(L\) 赋值为 \(e\)；左端 \(v_L(s)>0\)，要取到恰为 \(e\) 的值，只可能 \(5v_L(s)=e\)，因为中间各项的赋值均大于 \(e\)。这与 \(5\nmid e\) 矛盾。

对于任一边 \(x=t,w,-t/w\)，分母 \(1-x\) 是单位。在每个嵌入下逐因子展开即得
\[
 \mathcal R(x)=1+\left(\frac{1+x}{1-x}\right)\varpi+O(\varpi^2)
\]
于 \(K_5L\) 的整环中，常数选择和前稿一致。交替乘积的一次数字因此是 \(G(T)=(T+1)(2T-1)(T-2)/(T(1-T))\)。对全部当地嵌入相乘给 \(e\operatorname{Tr}_{k/\mathbf F_5}G(T)\)：每个剩余域嵌入出现恰好 \(e\) 次。这里
\[
 \mathcal L_5(X)=4X(X-1)(X^2-X+1).
\]
非尖点只能有 \(T^2-T+1=0\)。二次式在 \(\mathbf F_5\) 不可约，\(T^5=1-T\)，而 \(G(1-T)=-G(T)\)，所以先取至 \(\mathbf F_5\) 的二次迹已等于零，从 \(k\) 取迹也为零。

**尖点剩余盘。** 恰有一个坐标剩余为零。在齐次坐标的换位下，三条归一化根式被带符号置换，交替乘积在幂类中变成本身或其倒数；这是恒等式 \(\mathcal R(x^{-1})=\mathcal R(x)^{-1}\) 的直接结果。故这次换位在域迹的一次数字上只改变符号。重排后可设 \(v_5(t)>0,\ w\equiv1\)。若 \(t=0\)，则 \(w=1\) 因 \(L\) 不含非平凡五次单位根，直接是有理尖点，在交替取值中为零。现设 \(t\ne0\)。有
\[
                    v_5(t)\ge 1/3.                                   \tag{3}
\]
因为 \(e\in\{1,2,3,6\}\)，唯一要排除的情形是 \(e=6,\ v_L(t)=1\)。此时 \(J(t,w)\) 赋值一，故 \((1+s)^5-1\) 赋值七；若 \(v_L(s)=1\)，其赋值为五，因为 \(s^5\) 是唯一最低项。若 \(v_L(s)\ge2\)，所有项赋值至少八。两者均不取七。

由 (3)，\(v_5(t^5)>1+1/4\)。在 \(L\) 上用对数、指数取 \(w_0=(1-t^5)^{1/5}\)，得 \(v_5(w_0-1)=5v_5(t)-1\ge2/3\)。因 \(\mu_5(L)=\{1\}\)，实际坐标 \(w\) 正是 \(w_0\)。将三边与尖点 \((t,w,-t/w)=(0,1,0)\) 比较：在 \(x=0\)，\(\mathcal R\) 与其逆都具有整系数 Taylor 展开，因此 \(x=t,-t/w\) 两个相对值减一的 \(v_5\) 均大于 \(1/4\)。在 \(x=1\)，逐个线性因子比较只损失 \(v_5(1-\zeta^u)=1/4\)，故 \(w\) 的相对值减一的 \(v_5\) 至少为 \(2/3-1/4=5/12>1/4\)。这些不等式对全部嵌入都成立；相乘后其乘积在 \(K_5\)，所以属于 \(1+\varpi^2 O_{K_5}\)。尖点自身的交替幂类为零，故在这一剩余盘取域迹的一次数字仍为零。

现在 \(E\) 的每个闭点及 \(\pi^*O\) 均已经检验，得到交替野像包含于不分歧线。反向包含来自前稿 §6 中 \(t=5\) 的尖点微扰，其交替不分歧取值非零。全局阶五字符只准在五分歧，而唯一候选 \(\chi_5\) 在此是全分歧字符，因此 Selmer 群为零。用前稿的原核比较即得 (2)；这是局部推导。作为整体取值的交叉检查，Klassen–Tzermias 的定理 2 已证明 \(J_5(\mathbf Q)\) 恰为两个有理尖点差生成的 \((\mathbf Z/5)^2\)。[Klassen–Tzermias，定理 2](https://matwbn.icm.edu.pl/ksiazki/aa/aa82/aa8246.pdf) · [当地两个字符及原核比较，§§6–7](FERMAT_THE_ALTERNATING_WEIGHT_ONE_CHARACTER_AND_THE_RATIONAL_CUSPIDAL_RETRACTION.md)


## 3. 对称直线的全部有理除子在交替方向为零

对每个奇素数 \(p\ge5\)，若 \(D\) 是 \(C_p\) 上支撑于 \(a+b+c=0\) 的有理除子，则在几何除子群中已有
\[
            \sum_{\sigma\in S_3}\operatorname{sgn}(\sigma)\,\sigma D=0.       \tag{4}
\]
特别地，在有理 Mordell–Weil 群中搜集该直线上的任意次数闭点迹，均不产生新的交替 Kummer 值。此结论对其每个有理不可约因子单独成立。所用复根分布为经典的 Cauchy–Liouville–Mirimanoff 多项式结果。以下给出奇素数情形的计数证明和有理迹推论。[Tzermias 对这些多项式及费马点的研究](https://doi.org/10.4153/CMB-2007-030-7) · [Karapetyan–Hambardzumyan，定理 1.5 及更早根分布文献](https://arxiv.org/html/2510.00020v4#S1)

在该直线上 \(w=1-t\)。令 \(f(t)=t^p+(1-t)^p-1\)，次数为 \(p-1\)。\(0,1\) 均为根，两个六次单位根亦为根；在 \(p\equiv1\bmod6\) 时后两者还是 \(f'\) 的根。写 \(p=6k\pm1\)。在
\[
       t=\frac{e^{i\theta}}{2\cos\theta},\qquad \pi/3<\theta<\pi/2
\]
上有 \(1-t=\bar t\)，方程化为 \(2\cos(p\theta)=(2\cos\theta)^p\)。区间 \(p/3<j<p/2\) 恰有 \(k\) 个整数，取 \(\theta=j\pi/p\) 时左右之差的符号交替，因为 \(0<2\cos\theta<1\)。故至少有 \(k-1\) 个不同的根位于这条上半射线。

费马式给每个这种根以六个变换
\[
      t,\quad 1-t,\quad 1/t,\quad 1/(1-t),\quad t/(t-1),\quad (t-1)/t .
\]
它们均为根，且各组恰有一根在指定上半射线。事实上 \(r=|t|=|1-t|>1\)，第二个在下半射线，后四个实部分别为 \(1/(2r^2)\) 或 \(1-1/(2r^2)\)，各自成不同的共轭对。\(p=6k+1\) 时这些根与先前至少六个计重的根合计达到次数 \(6k\)；\(p=6k-1\) 时与先前四根合计达到次数 \(6k-2\)。故穷尽了全部根。

指定射线上的复共轭就是有理换位 \(t\mapsto1-t\)，经六个有理变换移动，其共轭仍为某个 \(S_3\) 换位。两个六次根也由同一个 \(t\mapsto1-t\) 互换；三个有理尖点均有换位稳定子。故对每个几何点 \(P\) 存在换位 \(\upsilon\) 使 \(\upsilon P=\bar P\)。固定这个 \(\upsilon\)，它定义在 \(\mathbf Q\) 上，所以置换 \(P\) 的整个绝对 Galois 轨道。对应的闭点除子因而由 \(\upsilon\) 固定，交替和中可将每项与右乘 \(\upsilon\) 的项配对相消。按各闭点的重数相加即得 (4)。[两个小指数的局部迹、尖点赋值及七次分裂域的直接复算](verify_fermat_prym_original_isogenies_at_five_and_seven.py)


## 4. 全部圆分平移只剩一种二次交域的可能性

记 \(G=\mu_p^2,\ K=\mathbf Q(\mu_p)\)，在 \(t,w\) 上分别乘以 \(p\) 次单位根。对称线闭点的圆分平移可产生定义在更大数域上的点。令 \(P=(T,1-T)\) 为其非尖几何点，\(L=\mathbf Q(T)\)，\(D_P\) 表示完整有理轨道除子。设
\[
 \mathcal W_p^*=\{r\in\mathbf F_p\setminus\{0,1\}:
      r^p+(1-r)^p=1\bmod p^2,\quad r^2-r+1\ne0\bmod p\}.
\]
则每个 \(\gamma\in G\) 的有理轨道除子 \(D_{\gamma P}\) 被交替字符消去，只可能例外于以下条件同时成立的输入：
\[
    [L\cap K:\mathbf Q]=2,\qquad
    \bar g(X)=\prod_{r\in S}(X-r)^2,\qquad
    S\subseteq\mathcal W_p^*,\qquad \deg g=2|S|,                      \tag{5}
\]
其中 \(g\) 是 \(T\) 的首一最小多项式。即使 (5) 成立，每条平移方向也至多剩下平方与非平方两个陪集的一个反差。对任意有理次数的除子，这里的交替字符定义为先减去同次数的有理尖点，再作次数零评价；其值与所选尖点无关。

**交域上界。** 整多项式 \(f/p=(X^p+(1-X)^p-1)/p\) 首一，而删去 \(X(X-1)\) 后在 \(0,1\) 均为单位值。故 \(T,1-T\) 均为代数单位。在模 \(p\) 下 \(f/p=-\mathcal L_p\)，其导数除符号为
\[
                \mathcal L_p'(X)=\frac{1-X^{p-1}}{1-X}.
\]
\(\mathcal L_p\) 的多重根只能是 \(\mathbf F_p\setminus\{0,1\}\) 中的根，且重数恰为二。若 \(\mathfrak p\mid p\) 是 \(L\) 的一颗素，局部极小多项式模 \(p\) 等于其一个不可约因子的幂，幂指数至少为 \(e_\mathfrak p\)：每个剩余域嵌入按分歧指数重复，且 \(\bar T\) 生成的剩余子域还可能更小。故 \(e_\mathfrak p\le2\)。\(K\) 的任意子域在 \(p\) 全分歧，遂有 \([L\cap K:\mathbf Q]\le2\)。若等于二，\(L\) 的每一颗 \(p\) 上素均有 \(e_\mathfrak p=2\)，\(\bar g\) 的每个根均为上述二重根。六次单位根对应的 \(L=\mathbf Q(\sqrt{-3})\) 本与 \(K\) 无交。当 \(p\equiv1\bmod3\) 时两个六次剩余已被特征零因子 \((X^2-X+1)^2\) 全部用去；当 \(p\equiv2\bmod3\) 时它们不在 \(\mathbf F_p\)。这证明 (5) 的多项式条件。

**平移轨道。** 置 \(M=KL\)。取 \(\gamma\ne1\)，\(H=\langle\gamma\rangle\)，\(N_H=\sum_{h\in H}h\)。若 \(L\cap K=\mathbf Q\)，由相对迹有整除子等式
\[
 [M:\mathbf Q(\gamma P)]D_{\gamma P}
         =\operatorname{Tr}_{L/\mathbf Q}\sum_{j=1}^{p-1}\gamma^jP
         =(N_H-1)D_P .                                                 \tag{6}
\]
系数 \([M:\mathbf Q(\gamma P)]\) 素于 \(p\)，因为 \([L:\mathbf Q]\le p-1\) 且 \([K:\mathbf Q]=p-1\)。右端的 \(D_P\) 由 (4) 在交替字符上取零。\(N_H\) 是从 \(C_p/H\) 的推前再拉回，在次数零除子上被三条根式的全部评价消去：若商亏格非零，群在三条边任一比值上均乘以非平凡单位根，从而 \(N_H\mathcal R(x)=1\)；若商亏格为零，拉回的次数零除子类本已为零。对一般次数，补回的 \(N_H O_c\) 是有理尖点除子，交替取值也为零。故 (6) 排除全部此类平移。[循环商的三个范数恒等式，§5](FERMAT_FINITE_RANGE_AND_GLOBAL_TWISTS_OF_THE_THREE_SIDE_SIEVE.md)

具体地，若 \(H\) 固定 \(O_c\)，则 \(N_HO_c=pO_c\)。否则其轨道是同一坐标轴上的全部 \(p\) 个尖点，和为该轴截出的超平面除子，与 \(O_c\) 处的切线截出的 \(pO_c\) 线性等价。这也直接给出上段所用的补回项。

若交域是二次域，\(\operatorname{Gal}(M/L)\) 在 \(\mu_p\) 上正好通过平方子群作用。因此对所有平方 \(j\) 的轨道迹合成第一列，非平方的合成第二列。以任一固定非平方 \(n\) 为代表，两者的和为
\[
    [M:\mathbf Q(\gamma P)]D_{\gamma P}
      +[M:\mathbf Q(\gamma^n P)]D_{\gamma^nP}=(N_H-1)D_P.
\]
两个系数仍素于 \(p\)，所以每个这样的方向至多余一个交替字符值。

**有限复核。** 对 \(5\le p<500\) 的 93 个素数，仅 \(59,79,83,179,193,227,337,419,421,443,457\) 有 \(\mathcal W_p^*\ne\varnothing\)。\(59\) 有 12 个额外野根，其余各有 6 个。在这 11 例，删去零、一及六次根后，对整数多项式精确分解均得一个因子，次数依次为
\(54,72,78,174,186,222,330,414,414,438,450\)，逐一超过 \(2|\mathcal W_p^*|\)。因此在上述全部 93 个指数上，对称线所有闭点的所有圆分平移的有理迹均不能生成原同源的交替有理像。对其余指数，(5) 本身仍是无需分解数域判别式的必要条件。[整数多项式分解与野根枚举](verify_fermat_prym_original_isogenies_at_five_and_seven.py)

