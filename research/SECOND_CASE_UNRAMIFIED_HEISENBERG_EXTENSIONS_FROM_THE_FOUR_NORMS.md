# 从四个艾森斯坦范数到第二情形的非阿贝尔不分歧扩张

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 是同指数、同情形中高度最小的本原第二情形点，重排使 \(p\mid c\)。记 \(h=v_p(c)\ge3\)，\(K=\mathbb Q(\omega)\)，\(\omega^2+\omega+1=0\)，\(\lambda=1-\omega\)。沿用四范数 \(F=Q_a,Q_b,Q_c,V\) 及其终止根 \(R_F>1\)。它们与 \(6pabc\) 互素，每项都有重数不被 \(p\) 整除的素数。\(V\) 的支撑与其余三项互斥，其他三项至多有一对交于七。可选 \(d=3\) 个支撑两两不交的 \(R_F\) 且包含 \(R_V\)；无碰撞时取全部 \(d=4\) 项。[四范数的终止深度、支撑及野素局部幂，§§1–4](FERMAT_FOUR_QUADRATIC_NORMS_AT_A_MINIMAL_POINT.md)

**定理【本稿推导】。** 存在一个由原点给出的数域
\[
 M=K(\mu_p,p^{1/p},3^{1/p},(2^bR)^{1/p}),\qquad
 R=\prod_F R_F^{k_F},\quad 1\le k_F\le3,\quad 1\le b\le2,
\]
以及处处不分歧的 Galois 扩张 \(D/M\)，使
\[
              \operatorname{Gal}(D/M)\simeq H_p^{\,d},\qquad
              H_p=\mathrm{UT}_3(\mathbf F_p).
\]
所有 \(3,p\) 上素完全分裂，\([M:\mathbb Q]\le2(p-1)p^3\)。令 \(M^{\rm ab}\) 为 \(M\) 的最大处处不分歧且 \(3,p\) 上全裂的阿贝尔 \(p\) 扩张，则 \(DM^{\rm ab}/M^{\rm ab}\) 仍有群 \(C_p^d\)。各因子的非平凡中心因而出现在指定分裂的第二层。基域 \(M\) 自身可在 \(p\) 分歧；定理中的不分歧与完全分裂均指相对于 \(M\) 的扩张。

## 1. 最后一次反射给出 Steinberg 关系

对每个所选 \(F\)，把四范数稿 §1 的反射走到终点 \(e=e_F<p\)。记终点为 \(\alpha'=D'+\omega E'=\lambda^u\gamma\)，其中 \(u=0\) 或 \(1\)，\(\gamma\bar\gamma=R_F\)，且 \((\gamma),(\bar\gamma)\) 互素。这里的 \(\gamma\) 可以是原定义中根的复共轭，此选择保持范数与支撑。起点的三条有符号坐标线中恰有一条被 \(p\) 整除，初始值为 \(\pm c^p\)。记其终点值为 \(T\)。逐步的赋值公式保留每个留下的非野素的完整重数（包括三），每步只使 \(p\) 的重数减少一。因此
\[
                     T=p^{-e}t^p\ (t\in\mathbb Z),\qquad v_p(T)=ph-e .
\]
在 \(D', E', D'+E', D'-E'\) 四种形式中取相应的 \(T\)。依次取
\[
 (\eta,k)=(\omega^2,1-\omega^2),\ (1,\omega-\omega^2),\
 (-\omega,1+\omega),\ (\omega,1-\omega),
\]
即有 \(\alpha'-\eta\bar\alpha'=kT\)。定义两个非零元素
\[
                       x=\frac{\alpha'}{kT},\qquad
                       y=\frac{-\eta\bar\alpha'}{kT},\qquad x+y=1 .       \tag{1}
\]
每个 \(k\) 都是六次单位根或三上素元的相伴元。\(\lambda^2=-3\omega\)，故在含 \(3^{1/p}\) 的域内 \(\lambda\) 已是 \(p\) 次幂（平方和 \(p\) 互素）；六次单位根也可开根。添 \(p^{1/p}\) 后 \(T\) 是 \(p\) 次幂。因此 \([x],[y]\) 在 \(M^\times/M^{\times p}\) 中分别是 \([\gamma],[\bar\gamma]\)。野处 \(\alpha',k\) 均为单位，因为在终点 \(p\nmid R_F\)，从而 \(v_p(x)=v_p(y)=-ph+e\)，其中始终按 \(v_p(p)=1\) 归一。

## 2. 全局独立性和两个端点的局部开根

按四范数稿 §3 选 \(R\)，使一旦某个 \(v_q(R_F)\not\equiv0\bmod p\)，便有 \(v_q(R)\not\equiv0\bmod p\)；并在某个 \(R_F\) 在 \(\mathbb Q_p\) 不是 \(p\) 次幂时，让 \([R]\) 生成四个有理单位的局部幂类。在后一种情形，于 \(b=1,2\) 中取一个使 \([2^bR]\ne0\)；若 \([2]=0\) 两个都可，否则至多一个不可。其余情形取 \(b=1\)。写 \(R^*=2^bR\)。现在全部 \(R_F\) 在 \(M\) 的每个 \(p\) 上素处都是 \(p\) 次幂。每个 \(\gamma/\bar\gamma\) 已在 \(K\) 的所有 \(p\) 上素处为 \(p\) 次幂，由原点局部深度 \(ph-e\) 的估计即得。乘以 \(R_F\) 得 \(\gamma^2\) 局部可开根，故 \(\gamma,\bar\gamma\) 都可开根。在三上，它们是 \(K_3\) 的单位，剩余群阶为二，主单位群为 pro-\(3\)，也可在原局部域开根。

先在 \(K_0=K(\mu_p)\) 中考察幂类。每个所选 \(F\) 有一颗 \(q_F\ne2,3,p\) 满足 \(p\nmid v_{q_F}(R_F)\)。该素在 \(K\) 分裂，在 \(K_0\) 不分歧；其两个共轭素各只整除 \(\gamma,\bar\gamma\) 中的一个。所选不同 \(F\) 的支撑互斥，故这些素给全部 \(2d\) 列的可逆对角赋值子式。\(K_0\) 已含 \(\mu_p\)，升至 \(M\) 之限制核由 \([p],[3],[R^*]\) 生成。\(K_0\) 在二不分歧，\(v_2(R^*)=b\not\equiv0\bmod p\)，而 \(p,3\) 和所有所选 \(\gamma,\bar\gamma\) 在二是单位。任何声称杀掉所选类的线性关系先在二给出 \([R^*]\) 系数为零，再读各 \(q_F\) 的共轭素即得所选类系数全为零。由 (1)，所有 \([x],[y]\) 因而仍独立。

对每列令 \(L=M(\xi,\upsilon)\)，其中 \(\xi^p=x,\ \upsilon^p=y\)。上段给 \(\operatorname{Gal}(L/M)=C_p^2\) 和 \(p,3\) 上全裂。任意 \(q\ne2,3,p\) 的上素，若 \(v_q(R_F)\not\equiv0\bmod p\)，则 \(v_q(R^*)\not\equiv0\) 迫使 \(M/K_0\) 的当地分歧指数被 \(p\) 整除。其余各处 \(\gamma,\bar\gamma\) 的赋值本已被 \(p\) 整除，在二处二者均为单位。因此 \(L/M\) 处处不分歧。

## 3. 对数型 Heisenberg 覆盖的原点特化

固定本原 \(p\) 次单位根 \(\zeta\)，令
\[
           s_i=1-\zeta^i\xi,\qquad \Theta=\prod_{i=0}^{p-1}s_i^i,
           \qquad D_F=L(\Theta^{1/p}).
\]
这个覆盖来自 Fermat 曲线的显式 Heisenberg 覆盖。此处需另外证明数域特化后的群仍有阶 \(p^3\)，且野素与三上也完全分裂。[Hirano–Morishita 的对数型覆盖](https://doi.org/10.1016/j.jnt.2018.10.010) · [Banerjee–Merel 的整模型](https://doi.org/10.4153/S0008414X24000476)

取 \(\sigma\xi=\zeta\xi,\ \sigma\upsilon=\upsilon\)，以及 \(\tau\xi=\xi,\ \tau\upsilon=\zeta\upsilon\)。恒等式 \(\prod_i s_i=1-x=y\) 给 \(\sigma\Theta/\Theta=s_0^p/y\)，且 \(\tau\Theta=\Theta\)。若 \(\rho^p=\Theta\) 已能取在 \(L\)，则 \(\sigma\rho/\rho\) 等于 \(s_0/\upsilon\) 乘一个 \(p\) 次单位根，\(\tau\rho/\rho\) 等于另一 \(p\) 次单位根。交换 \(\sigma,\tau\) 将给 \(\zeta=1\)，矛盾。故 \([D_F:L]=p\)。在 \(D_F\) 上可取提升 \(\sigma\rho=s_0\rho/\upsilon\)，\(\tau\rho=\rho\)。二者的阶均为 \(p\)，交换子使 \(\rho\) 乘本原 \(p\) 次单位根，且生成中心。由此 \(\operatorname{Gal}(D_F/M)=H_p\)。

在 \(q\ne p\) 上考察 \(D_F/L\)。若 \(v(\xi)>0\)，各 \(s_i\) 为单位；若 \(v(\xi)<0\)，则 \(v(\Theta)=p(p-1)v(\xi)/2\)。若 \(v(\xi)=0\)，因 \(\mu_p\) 约化后仍有 \(p\) 个不同元素，至多一个 \(s_i\) 具有正赋值，其赋值等于 \(v(y)=p v(\upsilon)\)。所以这些地方 \(v(\Theta)\) 皆为 \(p\) 的倍数，再开根只需对单位开根，惯性平凡。

在野素处
\[
        v_p(\xi^{-1})=h-e/p>2,qquad
        \Theta=\prod_i(-\zeta^i\xi)^i
               \prod_i(1-\zeta^{-i}\xi^{-1})^i .
\]
第一积是 \(p\) 次幂，因为 \(p\mid\sum_i i,\sum_i i^2\)（\(p\ge5\)）。第二积的每个线性因子均可开根：其对数的赋值大于二，除以 \(p\) 后仍在指数收敛域 \(v_p>1/(p-1)\)。这个论证可直接在可能已分歧的 \(M\) 的完备域中使用。因此 \(D_F/M\) 在野素完全分裂。

在三上，若 \(v_3(\xi)>0\)，则 \(\Theta\) 为主单位；若 \(v_3(\xi)<0\)，沿用上面的分解，第二积为主单位，也可开根。余下 \(v_3(\xi)=0\)，因 \(x\in K\) 且 \(K\) 的三进剩余域为 \(\mathbf F_3\)，可选 \(\xi\) 剩余为 \(1\) 或 \(-1\)，与 \(x\) 的剩余相同。事实上 \(K_3\) 的每个单位均有 \(p\) 次根；换不同的根只将 \(\Theta\) 乘以 \(L\) 中的 \(p\) 次幂。写 \(\epsilon=\pm1\) 为所选剩余值。计算 \(\Theta\) 的剩余时 \(i=0\) 项指数为零，其余各项均非零。将 \(i,p-i\) 配对，使用
\[
      1-\epsilon\zeta^{-i}=(-\epsilon)\zeta^{-i}(1-\epsilon\zeta^i),
      \qquad \sum_{i=1}^{(p-1)/2}i^2=p(p^2-1)/24\equiv0\pmod p .
\]
可见总积是各 \((1-\epsilon\zeta^i)^p\) 的积乘一个符号，而符号本身也是 \(p\) 次幂。Hensel 引理提升其剩余根，给三上完全分裂。

最后，由第 2 节，所有 \(L/M\) 的元素幂类合起来仍有秩 \(2d\)，故这 \(d\) 个阿贝尔化彼此线性无交。对 \(D_F\) 依次取合成；若下一项与此前合成有非平凡交域，该交域为 Galois \(p\) 扩张，必有循环 \(p\) 次子域。这会给此前阿贝尔化与下一项阿贝尔化一个公共循环子域，矛盾。由归纳得定理所称直积。其交换子群正是 \(C_p^d\)，固定域就是所选 \(L\) 的合成，由不分歧及指定分裂性已包含在 \(M^{\rm ab}\)。而 \(D\cap M^{\rm ab}\) 必在这一固定域内，因此基变换后中心完整保留。这里得到的是原点给出的第二层；一个数域本身可以容许这种非阿贝尔不分歧商。

复算逐项检查了 896 个反射坐标线恒等式和 663 个有限域点的 \(\sigma\Theta/\Theta\) 公式，并在九个 \(p=5,\ldots,31\) 的完整三进剩余圆分代数 \(\mathbf F_3[Z]/\Phi_p\) 内，对两种非零剩余值分别构造并验证了 \(\Theta\) 的 \(p\) 次根。[幂根、坐标线及中心变换的精确复算](verify_second_case_four_norm_heisenberg.py)

## 4. 一个固定的反号中心

写 \(M_0=\mathbb Q(\mu_p,p^{1/p},3^{1/p},(R^*)^{1/p})\)。其三上分歧指数是 \(p\) 的幂，因为 \(\mathbb Q(\mu_p)\) 在三不分歧，其余合成的次数是 \(p\) 的幂。因此 \(K\) 不包含在 \(M_0\) 内，\(M/M_0\) 是真二次扩张。记非平凡对合为 \(\iota\)。由 \(\bar k=-\bar\eta k\) 与 (1)，对每一列恰有 \(\iota x=y,\ \iota y=x\)。所选各对根类全部独立，所以在共同阿贝尔层 \(J=M(\xi_F,\upsilon_F:F\text{ 已选})\) 可同时规定 \(\iota\xi_F=\upsilon_F,\ \iota\upsilon_F=\xi_F\)。

令 \(\Theta(X)=\prod_{i=0}^{p-1}(1-\zeta^iX)^i\)。把第 3 节中每列使用的中心根式换为
\[
                    \Gamma=\Theta(\xi)/\Theta(\upsilon),\qquad \rho^p=\Gamma.
\]
在 \(L=M(\xi,\upsilon)\) 上有
\[
 \frac{\sigma\Gamma}{\Gamma}=\left(\frac{1-\xi}{\upsilon}\right)^p,
 \qquad
 \frac{\tau\Gamma}{\Gamma}=\left(\frac{\xi}{1-\upsilon}\right)^p.
\]
两个提升分别使 \(\rho\) 乘上括号内的元素，二者的 \(p\) 次方均为恒等。按 \(\sigma\tau\) 与 \(\tau\sigma\) 的顺序作用于 \(\rho\)，结果相差 \(\zeta^2\)。若 \(\rho\) 已在 \(L\)，改变两边的根单位因子不影响这个比值，与 \(\sigma\tau=\tau\sigma\) 矛盾。因此新扩张仍恰为 \(H_p\)。它包含在第 3 节的提升与交换 \(x,y\) 所得提升的合成中，故各处不分歧，在 \(3,p\) 上全裂。两个单独提升在 \(L\) 以上各循环 \(p\) 次，合成在 \(L\) 上的秩介于一和二之间；用 \(\Gamma\) 直接选出其中阶恰为 \(p\) 的商。再规定 \(\iota\rho=\rho^{-1}\)，与 \(\iota\Gamma=\Gamma^{-1}\) 相容，给出阶二的提升。因 \(\iota\) 固定 \(\zeta\)，它对中心作用为取逆。

用各列的新提升重作第 3 节的线性无交论证，得 \(D^-/M\) 的群仍为 \(H_p^d\)。中心 \(\operatorname{Gal}(D^-/J)=C_p^d\) 全取负号，\(D^-\cap M^{\rm ab}=J\)。于是 \(J\) 的不分歧 \(p\) 类群在 \(\iota\) 的负分量有一个秩 \(d\) 的商，且其对应扩张在合成 \(M^{\rm ab}\) 后完整保留。对 \(J^+=J^{\langle\iota\rangle}\)，奇数 \(p\) 下的二次范数与理想延拓还给出 \(v_p(h(J))-v_p(h(J^+))\ge d\)。

## 5. 哪些原坐标素与范数素能检出中心

令 \(q\ne3,p\) 为有理素数，记 \(\epsilon_q=1\) 若 \(q\) 在 \(K\) 分裂，\(\epsilon_q=-1\) 若其惰性（包括 \(q=2\)）。取 \(J\) 中任一 \(q\) 上素 \(\mathfrak Q\)，剩余域记 \(k_{\mathfrak Q}\)，大小为 \(Q\)。以下判据对每个已选列分别适用。

* 若 \(v_{\mathfrak Q}(x)\ne0\) 或 \(v_{\mathfrak Q}(y)\ne0\)，则该列的中心在 \(\mathfrak Q\) 完全分裂。在零点与极点，直接用 §3 的正赋值和负赋值两种分解，正主单位可以在 \(q\ne p\) 开根。在有限剩余值一处，选对应根剩余为一，用同节 \(\epsilon=1\) 的配对计算；它在任何不同于 \(p\) 的剩余特征成立。这同时处理 \(\Theta(\xi),\Theta(\upsilon)\)。
* 若 \(x,y\) 都是单位，则 \(\bar x,\bar y\ne0,1\)。对该列，算术 Frobenius 在 \(\rho\) 上的乘子是 \(\mu_p\) 中唯一约化为
\[
        \left(\frac{\prod_{i=1}^{p-1}(1-\bar\zeta^i\bar\xi)^i}
                        {\prod_{i=1}^{p-1}(1-\bar\zeta^i\bar\upsilon)^i}
        \right)^{(Q-1)/p}                                                \tag{2}
\]
的元素。所有因子均非零，更换任一端点的根只给括号乘以 \(k_{\mathfrak Q}\) 内的 \(p\) 次幂。若 \(q^2\not\equiv\epsilon_q\bmod p\)，则 (2) 必为一。证明是在 \(k_{\mathfrak Q}^\times/k_{\mathfrak Q}^{\times p}\) 中，将 \(\Theta(X)^q\) 的乘积按 \(j=qi\bmod p\) 重排，得到 \([\Theta(X)^q]=[\Theta(X^q)]^{q^{-1}}\)，这里 \(q^{-1}\) 在模 \(p\) 取值。由于 \(x,y\in K\)，\(q\) 次方在剩余域固定 \(\bar x,\bar y\) 或交换两者，相应的 \(\bar\xi^q,\bar\upsilon^q\) 只差可忽略的 \(p\) 次单位根倍。故 \([\bar\Gamma]^q=[\bar\Gamma]^{\epsilon_q q^{-1}}\)，所给必要条件随之成立。
* 若 \(\mathfrak Q\) 对应的 \(M\) 上素在该列 \(L/M\) 没有全裂，则即使通过上述同余检验，它也不能检出该中心。确实 \(D_F^-/M\) 不分歧且群为指数 \(p\) 的 \(H_p\)。在 \(L/M\) 的 Frobenius 非平凡时，其阶已为 \(p\)，再升至 \(L\) 后 Frobenius 取 \(p\) 次幂即平凡。这一结论在进一步升至 \(J\) 后保持。

特别，\(q\mid R_F\) 时 \(q\nmid T\)，因为 \(T\) 的素支撑来自原来的 \(c\)，而 \((R_F,abc)=1\)。\(q\) 分裂在 \(K\)，它的每一个上素恰使一个端点取正赋值。因此一列自身的全部范数素都在其中心完全分裂，标记线 \(T\) 的素 \(q\ne3,p\) 也因两个端点是极点而全裂。对于 \(q\mid R_V\)，\(V\) 列必全裂；要由同一颗素检出任何另一列，须有 \(q\equiv\pm1\bmod p\)，且须通过该列的阿贝尔分裂条件，剩余判别由 (2) 给出。对 \(q\mid abc\) 也有同一必要条件 \(q^2\equiv\epsilon_q\bmod p\)。因而当 \(p\equiv3\bmod4\) 时，全部艾森斯坦惰性坐标素都在所构造的每一列中心完全分裂。对通过必要条件的原坐标素，本稿没有证明其读数一定非一。

对 114 组满足 \(\bar x+\bar y=1\) 和相应 Frobenius 关系的有限域数据直接计算 (2)，同余阻碍强制的 77 个读数均为一；容许的分裂和惰性输入中分别有 24 个和 6 个非一读数。例如 \(p=5,q=2\)，在 \(\mathbf F_{16}=\mathbf F_2[z]/(z^4+z+1)\) 取 \(\bar\zeta=z^3,\bar\xi=z,\bar\upsilon=z^2\)，得到 (2) 为 \(z^3\)。这些数据验证局部判据，并未假设某个有限域样本来自整数费马解。[反号中心的有限域复算](verify_second_case_four_norm_heisenberg.py)

## 6. 对称范数素在未开根的中央边也完全分裂

**推论。** 若 \(e_{Q_c}=0\)，则每个 \(q\mid R_V\) 在 \(Q_c\) 列的反号中心完全分裂，包括 \(q\equiv\pm1\bmod p\) 的情形。此结论不要求 \(V\) 本身的终止深度为零。

先证一个圆分单位恒等性质。令 \(F=\mathbb Q(\zeta_p)\)，\(s^p=2\)，则
\[
                         \Theta(s)\in F(s)^{\times p}.                 \tag{3}
\]
\(2\) 在 \(F\) 不分歧，赋值为一，故 \([F(s):F]=p\)。假设 (3) 不成立。置 \(E=F(s,\Theta(s)^{1/p})\)。对 \(s\mapsto\zeta s\) 有 \(\Theta(\zeta s)/\Theta(s)=(-(1-s))^p\)，因为 \(1-s^p=-1\)。把该自同构提升为对 \(\Theta(s)^{1/p}\) 乘 \(-(1-s)\)，所得提升的 \(p\) 次方为恒等，因为 \(\prod_{i=0}^{p-1}(-(1-\zeta^i s))=1\)。它与中心开根作用可交换，因此 \(E/F\) 为 \(C_p^2\)。它也在 \(\mathbb Q\) 上正规：提升 \(\delta_a\in\operatorname{Gal}(F/\mathbb Q)\) 为在 \(F(s)\) 中固定 \(s\)、送 \(\zeta\mapsto\zeta^a\) 的自同构；重排乘积表明 \(\delta_a[\Theta(s)]=a^{-1}[\Theta(s)]\) 于模 \(p\) 次幂的空间。

写 \(\chi(\delta_a)=a\)。由 Kummer 理论，\(E/F\) 的二维根式空间在限制到 \(F(s)\) 后核为 \(\langle[2]\rangle\)，像为 \(\langle[\Theta(s)]\rangle\)。因 \(p\nmid p-1\)，存在非零的 \(\chi^{-1}\) 特征类 \([v]\in F^\times/F^{\times p}\)，其限制即 \([\Theta(s)]\)。每个 \(1-\zeta^i s\) 都是单位，因为它们都是代数整数，乘积为 \(-1\)。又 \(F(s)/F\) 在 \(2,p\) 外不分歧，故 \(v\) 的这些素赋值全被 \(p\) 整除。\(p\) 上的唯一素由整个群固定，而 \(2\) 的每个上素由 \(\delta_2\) 固定，\(\chi^{-1}(\delta_2)\ne1\)。这些赋值同样是 \(p\) 倍。于是 \((v)=\mathfrak a^p\)，\([\mathfrak a]\) 在类群 \(p\) 挠点中取权 \(\chi^{-1}\)。Herbrand 定理的 \(k=2\) 项及 \(B_2=1/6\) 使这个分量为零。故 \([v]\) 来自单位。对 \(F\) 内任一单位 \(u\)，\(u/\bar u\) 是各共轭模长为一的代数整数，因而为单位根。所以单位模 \(p\) 次幂的奇部只可能取 \(\mu_p\) 的权 \(\chi\)，而 \(p\ge5\) 时 \(\chi\ne\chi^{-1}\)。这与 \([v]\ne0\) 矛盾，证明 (3)。此外 \(\Theta(-1)\in F^{\times p}\) 直接由 §3 的反向指标配对得到。[Herbrand 定理的经典方向及特征约定](https://www.sas.rochester.edu/mth/sites/dinesh-thakur/BPCyclotomic.pdf#page=280)

回到 \(Q_c\)。当 \(e_{Q_c}=0\)，(1) 取 \(\alpha'=A+\omega B\)、\(T=A+B=-C\)、\(k=1+\omega\)。令 \(z=C/A\)，则
\[
                        x=\frac{3/z+1-\omega}{\omega^2-\omega}.
\]
任一 \(q\mid R_V\) 均不同于 \(2,3,p\)，且 \(A,B,C\) 是该处单位。模任一上素，\(V/A^2=z^2+z+1=0\)，故 \(z=\omega\) 或 \(\omega^2\)，依次给 \(x=2\) 或 \(-1\)，\(y=1-x\)。在式 (2) 的剩余域中已含这两个端点的根。为使用 (3)，先固定 \(F\) 的相应约化，再把 \(s^p=2\) 的一根约化至该剩余域中所取的 \(\bar\xi\) 或 \(\bar\upsilon\)；所有根只差 \(\mu_p\)，且 \(q\nmid2p\)，故所选根确定 \(F(s)\) 的一个局部嵌入到相应完备域（Hensel 引理）。(3) 的根也是单位，因而其约化给所需的 \(p\) 次根。对 \(-1\) 使用 \(\Theta(-1)\) 的配对公式，其他根的选择由 §3 的平移关系处理。于是式 (2) 的分子分母分别为剩余域中的 \(p\) 次幂，结论成立。

当 \(e_{Q_c}>0\)，令 \(r_j=x_j/y_j=-\eta^{-1}\alpha_j/\bar\alpha_j\) 表示第 \(j\) 次反射时 (1) 的点。反射式中的比例常数为有理数，故 \(r_j^p=\sigma(r_{j-1})\)，其中 \(\sigma(\omega)=\omega^p\)。因此在同一范数素处只能先断言 \(\bar r_e^{p^e}\in\{-2,-1/2\}\)。这条必要关系单独不能保证 (2) 平凡。取 \(p=5,q=19\)，在 \(\mathbf F_{19^2}=\mathbf F_{19}[w]/(w^2-w+2)\) 取 \(\bar\zeta=12-w\)。令 \(\bar r_1=4\)，则 \(\bar r_1^5=-2\)，\(\bar x=16,\bar y=4\) 并可取 \(\bar\xi=9,\bar\upsilon=16\)。式 (2) 得 \(w+11\ne1\)。这是一次反射的有限域边界例，未假定有相应的整体费马点。程序也以 \(5\le p\le19,\ q<10^4\) 的 488 组可开出端点根的分裂素验算了未反射的消失。[同素特化的数值复算](verify_second_case_four_norm_heisenberg.py)
