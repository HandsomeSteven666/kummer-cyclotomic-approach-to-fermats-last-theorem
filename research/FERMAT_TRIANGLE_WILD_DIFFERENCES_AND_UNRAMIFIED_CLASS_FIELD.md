# 三角形主元的野素首项与原圆分余因子上的普通类域

第二情形若有本原解，固定整数 \(\Phi_{3p}(a,b)\) 必有一颗素 \(\ell\)，使 \(a/b\bmod\ell\) 的阶恰为 \(3p\)，而其原重数不被 \(p^H\) 整除，\(H=v_p(c)\)。第 6 节的证明只需把一个交比在六次单位根处取值，再在第一圆分域计算其野符号。第 1–5 节保留它在高圆分层的共轭、普通不分歧扩张及各标记素上的值。

设存在本原第二情形解 \(a^p+b^p+c^p=0\)，其中 \(p\ge11,\ H=v_p(c)\ge3\)。取 \(j\ge H+2,\ \xi=\zeta_{p^j},\ \zeta=\xi^{p^{j-1}},\ \eta=\xi^p,\ \alpha^p=\eta-1,\ \delta=\alpha/\xi,\ L=\mathbf Q(\xi,\alpha)\)。写
\[
 A_i=a\zeta^i\alpha-c,\quad B_k=b\zeta^k\delta+c,\quad
 \Gamma_{ik}=\frac{A_i B_{k+1}}{A_{i+1} B_k},\quad
 C_j=\Phi_{p^j}(a,-b)/p,\qquad K_j=L(\sqrt[p^H]{C_j}).
\]
下标取模 \(p\)。三个结果均使用原坐标。首先，\(\Gamma_{00}\) 是三角形主元 \(R_j\) 在同一 Galois 方向作两次乘法差分的结果。其次，\(\sqrt[p^H]{\Gamma_{ik}}\) 在 \(p\) 处恰生成不分歧的次数 \(p\) 扩张，所有 \(i,k\) 有同一个非平凡算术 Frobenius。最后，给全部 \(\Gamma_{ik}\) 开根，在 \(K_j\) 上得到处处不分歧的扩张，群为
\[
       (C_{p^H})^{\,2p-4}\ \oplus\ (C_{p^{H-1}})^2.                \tag{1}
\]
尤其 \(K_j\) 的每个 \(p\) 上素的普通理想类都在这一具体类群商中有确切阶 \(p\)。[三角形主元及标记素上的完整赋值](FERMAT_TRIANGULAR_DIVISOR_OF_THE_THREE_LINEAR_FORMS.md)

## 1. 交比在野素处第一次不能开根的精确层

令 \(\sigma\alpha=\zeta\alpha,\ \sigma\xi=\xi\)，令 \(\tau\xi=\zeta\xi,\ \tau\alpha=\alpha\)。在 \(L\) 的唯一 \(p\) 上完备化用 \(v(p)=1\)。记 \(\lambda=\zeta-1,\ d_1=1/(p-1),\ d_j=1/\varphi(p^j)\)。有 \(v(\alpha)=v(\xi-1)=d_j\)，且 \((\xi-1)/\alpha\) 在剩余域等于一，因为 \((\xi-1)^p/(\xi^p-1)\) 的剩余为一。又 \(v(a+b)=pH-1\) 由提升指数公式得到。以 \(D_\sigma x=\sigma x/x\) 表示乘法差分，由 \(D_\sigma R_j=-\xi B_0/A_0\) 得 \(D_\sigma^2 R_j=\Gamma_{00}\)。所有 \(\Gamma_{ik}\) 正是它的共轭。直接展开给
\[
 \Gamma_{00}-1=\frac{c\alpha(1-\zeta)(a\xi+b)}{\xi B_0 A_1},
 \qquad
 \frac{\Gamma_{00}-1}{(c/a)\lambda}\equiv1\pmod{\mathfrak m_{L_v}}. \tag{2}
\]
第二式用 \(b\equiv-a\) 和 \(a\xi+b\sim a(\xi-1)\)，其中 \(\sim\) 表示比值的剩余为一。因 \(L_v/\mathbf Q_p\) 全分歧，\(\lambda,c/a\) 被上述共轭固定，所有交比有同一首项。

令 \(u\) 是 \(c/(ap^H)\) 的模 \(p\) 剩余。取 \(\gamma_{ik}=\exp(p^{1-H}\log\Gamma_{ik})\)，则 \(\gamma_{ik}^{p^{H-1}}=\Gamma_{ik}\) 且 \(\gamma_{ik}-1\sim (c/a)p^{1-H}\lambda\)。为再开一次根，代 \(1+\lambda X\)，将 \((1+\lambda X)^p-\gamma_{ik}\) 除以 \(\lambda^p\)。由 \(p/\lambda^{p-1}\equiv-1\) 得剩余多项式 \(X^p-X+u\)。其根的算术 Frobenius 为平移 \(X\mapsto X-u\)，因 \(u\ne0\) 这是一个 \(p\)-循环。Hensel 引理给出不分歧扩张，且 Frobenius 在 \(\sqrt[p^H]{\Gamma_{ik}}\) 上的乘子为 \(\zeta^{-u}\)。所以在所有 \(1\le t\le H-1\) 当地根已存在，在 \(t=H\) 恰出现上述次数 \(p\)。

## 2. 单个三角形主元在当地的全部共轭

令 \(g=(p-1)/2,\ d=(\xi-1)/\alpha,\ D_\tau x=\tau x/x\)。通过改变 \(R_j\) 的 \(\mu_p\) 因子，可使 \(U=R_j/(b/\xi)^g\) 为深主单位。其首项为
\[
   \log U=\frac{c}{a}\frac{d}{1-\zeta^{-1}} + E,\qquad v(E)>H+d_1 .
                                                                    \tag{3}
\]
确实，设 \(s=c/(a\alpha),\ z=-a\xi/b\)。将三族线性因子分别提出 \(a\zeta^i\alpha,\ b\zeta^i\alpha/\xi,\ a(\zeta^i\xi-1)\)，所得 \(U^p\) 是
\[
 \prod_{i=1}^{p-1}\left[
 \frac{1-sz\zeta^{-i}}{1-s\zeta^{-i}}
 \left(1+\frac{a+b}{a(\zeta^i\xi-1)}\right)\right]^i .
\]
\(\sum i\zeta^{-i}=-p/(1-\zeta^{-1})\)，所以前一商的对数除以 \(p\) 后的一次项是 \(s(z-1)/(1-\zeta^{-1})\)。用 \(\xi\) 替换 \(z\) 的误差有额外的 \(v(a+b)=pH-1\)。对数的 \(k\ge2\) 次项在除以 \(p\) 后赋值至少 \(k(H-d_j)-v_p(k)-1>H+d_1\)。后一因子的对数除以 \(p\) 后赋值至少 \(pH-2-d_j>H+d_1\)。取解析指数即给所需的根，其他选择仅差 \(\mu_p\)。

在模 \(p^H\) 次幂中，式 (3) 说明 \(U\) 与 \(B^{u p^{H-1}}\) 相等，这里取 \(u\) 的任一整数代表，并置
\[
                       B=\exp\left(\frac{p\,d}{1-\zeta^{-1}}\right).
\]
特别，在 \(t\le H-1\) 时 \([R_j]_{p^t}=[(b/\xi)^g]_{p^t}\)，其反单位 \(R_j/\overline{R_j}\) 的当地类为 \(\xi^{-2g}\) 的类。在 \(t=H\)，\([B]_p\) 的当地共轭恰张成五维 \(\mathbf F_p\) 空间。用加法表示模 \(p\) 次幂，基可取
\[
              [B],\quad X=D_\sigma[B],\quad Y=D_\tau[B],\quad
              Z=D_\sigma X,\quad T=D_\sigma Y.                       \tag{4}
\]
其中 \(Z\) 给不分歧线，\(T\) 给上分歧跳为一的线。为核算，取解析对数，\(X,Y,Z,T\) 的代表对数分别为
\[
           -p d,\qquad p\zeta/\delta,\qquad
           p(1-\zeta^{-1})d,\qquad -p(\zeta-1)/\delta .
\]
由于 \(d\equiv1\bmod\mathfrak m_{L_v}\)，对 \(Z\) 作第 1 节的剩余计算，得到 \(X_0^p-X_0+1\)。对 \(T\) 先在 \(B_b=\mathbf Q_p(\eta,\delta)\) 考察。这里 \(\delta\) 是均匀元，绝对分歧指数为 \(e=\varphi(p^j)\)，\(T\) 的单位深度恰为 \(pe/(p-1)-1\)。这个深度素于 \(p\)，相应 Kummer 线的唯一上跳为一。\(L_v/B_b\) 由给 \(\eta=(1-\delta^p)^{-1}\) 开根得到。将它乘以 \((1-\delta)^p\) 后首个非零项为 \(-p\delta\)，深度 \(e+1\) 亦素于 \(p\)，故此扩张的上跳是 \(e/(p-1)-1>1\)。两线的分歧跳不同，合成域的上编号与商相容；以较高跳的一线作基变换时，Herbrand 逆函数在 \([0,1]\) 为恒等，故 \(T\) 的跳在 \(L_v\) 仍为一。[Dalawat，Kummer 单位深度与上分歧跳](https://arxiv.org/pdf/0909.2541)

对数的直接差分还给 \(D_\tau X=T,\ D_\tau Y=-T\) 模 \(p\) 次幂，且 \(D_\sigma,D_\tau\) 均消去 \(Z,T\)。所舍对数的赋值都大于 \(1+d_1\)，故其指数是当地 \(p\) 次幂。由此五项张成所有共轭。\(Z,T\) 有不同分歧性，线性无关。对一个五项关系先作用 \(D_\sigma^2\) 消去 \([B]\) 的系数，再作用 \(D_\sigma\) 同时消去 \(X,Y\) 的系数，证明 (4)。

原主元在 \(L_v^\times/L_v^{\times p^H}\) 的全部共轭则恰生成 \(C_{p^H}\oplus C_p^4\)。事实上 \([b]_p=0\)，因为 \(b+c\) 是有理 \(p\) 次幂而 \(v(c)\ge3\)。\([\xi]_p\) 给下一层圆分扩张，既非零，其上跳又大于一。在 \(\mathbf Q_p(\xi)\) 上，\(\xi\) 的单位深度为一，上跳 \(p^j-1\)。同一底域上，\(L_v\) 的根式 \((\eta-1)/(\xi-1)^p\) 的单位深度为 \(e-(p-1)\)，初项来自 \(p(\xi-1)^{1-p}\)，故上跳为 \(p^{j-1}+p-1<p^j-1\)。基变换后较高的跳仍大于一。因此 \([\xi]\) 不在 \(Z,T\) 张成的空间中。它由 \(\sigma,\tau\) 模 \(p\) 次幂固定，作用 \(D_\sigma\) 即知它也不在 \(X,Y,Z,T\) 的张成空间中。又 \(\zeta\in L_v^{\times p^H}\)，所以 \(R_j\) 的各次差分恰给 (4) 后四项的 \(u p^{H-1}\) 倍。原元自身有满阶，其阶 \(p\) 子群来自 \([\xi]_p\)；这就给出所述直和。

## 3. 用原整数消去全部驯分歧

写 \(w_\ell=v_\ell C_j\)。每颗 \(\ell\mid C_j\) 都在 \(L\) 中的相关标记分支完全分裂，且至少有一颗 \(\ell_0\) 的 \(w_{\ell_0}\) 不被 \(p\) 整除。在标记为 \((r,l)\) 的分支，\(\Gamma_{ik}\) 的赋值为
\[
 w_\ell\big(\boldsymbol1_{r=i}-\boldsymbol1_{r=i+1}
              +\boldsymbol1_{l=k+1}-\boldsymbol1_{l=k}\big).
                                                                    \tag{5}
\]
其他非 \(p\) 素处均为单位。\(K_j/L\) 在这些标记处分歧指数为 \(p^H/\gcd(w_\ell,p^H)\)，因为 \(\ell\ne p\)。故在 \(K_j\) 内 (5) 的所有赋值都是 \(p^H\) 的倍数。剩余特征异于 \(p\) 时，单位的 \(p^H\) 次根在不分歧扩张内可取，这就消去了所有驯分歧。在 \(p\) 处，第 1 节已给不分歧性。实际上此处 \(C_j\in\mathbf Q_p^{\times p^H}\)。令 \(J=j-1,\ h_0=v_p(a+b)\)，对称等比和给 \(C_j=(-ab)^{g p^J}(1+\varepsilon)\)，\(v(\varepsilon)\ge2(J+h_0)-1\)。又 \((-ab)^g\equiv1\bmod p\)，所以 \(v(C_j-1)\ge J+1>H\)。故 \(K_j/L\) 的次数 \(p^H\) 在野素完全分裂，并保留原 Frobenius \(\zeta^{-u}\)。[重数存在定理](FERMAT_MULTIPLICITIES_ALONG_THE_CYCLOTOMIC_TOWER.md) · [对称等比和的展开](FERMAT_THREE_LINEAR_FACTORS_IN_THE_COMMON_FIELD.md)

## 4. 普通类群商的精确结构

先在 \(L\) 计算所有交比的模 \(m=p^H\) 幂类。设 \(e_i,f_k\) 分别为行、列指示函数，整格 \(\Lambda\) 由 (5) 去掉 \(w_\ell\) 后的表生成。所有乘积可写作 \(\prod A_i^{a_i}B_k^{b_k}\)，其中 \(\sum a_i=\sum b_k=0\)。在 \(\ell_0\) 上赋值全为 \(m\) 的倍数，恰要求 \(a_i=d,\ b_k=-d\bmod m\) 对某个 \(d\) 成立，因此 \(pd=0\bmod m\)。所剩幂类是 \((\prod A_i/\prod B_k)^d=(-\eta)^d\)，也是 \(m\) 次幂，因为 \(\eta=\xi^p\)。故实际 Kummer 群恰为该方表整格模 \(m\) 的像。加入 \(C_j\) 另给一个独立满阶类。确实 \(\ell_0\) 在 \(F=\mathbf Q(\eta)\) 完全分裂，在一颗未标记的 \(F\) 上素，所有交比都是单位，\(C_j\) 却有可逆的赋值 \(w_{\ell_0}\)。于是开根到 \(K_j\) 不改变交比群的阶与结构。

为算 \(\Lambda\) 的 Smith 因子，其饱和格是所有总和为零、形如 \(a_i+b_k\) 的整数表。事实上任一有理行列表示可用一行一列的值改为整数表示；总和为零即 \(\sum a_i=-\sum b_k\)。在饱和格中要求存在 \(\sum a_i=\sum b_k=0\) 的表示，指数为 \(p\)，由 \(\sum a_i\bmod p\) 判定。这样的表示唯一。在两组和为零时，行向量可写成 \(\sum x_i(e_i-e_{i+1})\)，列向量可写成 \(\sum y_k(f_{k+1}-f_k)\)。属于 \(\Lambda\) 恰要求两组差分系数的总和可取为相等，等价于 \(\sum x_i=\sum y_k\bmod p\)，因为两组原像都可各加一个常数。这个条件再给指数 \(p\)；相等的两个整数总和总可实现为一个整数矩阵的行和及列和。对饱和格任一表乘 \(p\)，选 \(a'_i=pa_i-\sum a_i,\ b'_k=pb_k+\sum a_i\)。两组新的系数都模 \(p\) 为常数，因此其差分原像 \(x_i,y_k\) 均模 \(p\) 为仿射函数。奇素数下这两个总和均为零模 \(p\)。所以饱和商指数 \(p^2\)、指数幂 \(p\)，两个非单位 Smith 因子都是 \(p\)。整秩为 \(2p-2\)，Kummer 对偶即给 (1)。

在 (1) 的域中再要求所有 \(p\) 上素完全分裂，所得商群的阶是 (1) 所列群阶除以 \(p\)，因为这些素的 Frobenius 按所有 \(\Gamma_{ik}\) 的坐标完全相同。由普通类域论，(1) 是 \(\mathrm{Cl}(K_j)\) 的商，其 \(p\)-赋值下界为 \((2p-2)H-2\)。基域随 \(j\) 及原解变化。若要由这个不分歧扩张导出全局反证，还需要在同一 \(K_j\) 上主化这些野素或证明与 (1) 不相容的类群上界。

## 5. 在两个圆分域中逐素读取非零野符号

上述 Frobenius 还给出一条可以只在有限剩余域中计算的必要等式。令
\[
 \Psi(X)=X^p-1-(X-1)^p,\quad
 J(X)=\frac{(a(X-1)-c)(b\zeta(X-1)+cX)}
              {(a\zeta(X-1)-c)(b(X-1)+cX)},\qquad
 I=\frac{((a+c)^p+b^p)((b\zeta+c)^p+a^p)}
           {((a\zeta+c)^p+b^p)((b+c)^p+a^p)} .
\]
取充分大的 \(j\)，使每个 \(\ell\mid C_j\) 都不整除
\(\prod_{r,l}N_{\mathbf Q(\zeta)/\mathbf Q}(a\zeta^r+b\zeta^l+c)\)。
该整数非零。若 \(r,l,0\) 各异，至多三项的多项式不能是次数 \(p-1\) 的 \(\Phi_p\) 的倍数；有两个指数重合时同理，三个都为零时用 \(a+b+c\ne0\)，因为实数上两个非零数的 \(p\) 次幂之和等于其和的 \(p\) 次幂只可能二者互为相反数（取异号时移项为同号之和）。这些退化均被 \(abc\ne0\) 排除。由于 \(\ell\equiv1\bmod p^j\)，固定原解后所有充分高层均满足要求。

记 \(\chi_Q(y)\in\mu_{p^H}\) 在剩余域约化为 \(\bar y^{(NQ-1)/p^H}\)。对 \(\ell\mid C_j\)，\(\chi_\ell\) 用 \(\xi=-b/a\bmod\ell\) 的指定圆分上素计算。另以 \(Q\) 遍历 \(\mathbf Q(\xi)\) 中整除 \(\Psi(\xi)\) 的非 \(p\) 素。则
\[
 \boxed{\quad
 \prod_{Q\mid\Psi(\xi),\,Q\nmid p}\chi_Q(J(\xi))^{v_Q(\Psi(\xi))}
 \ \prod_{\ell\mid C_j}\chi_\ell(I)^{-w_\ell}
       =\zeta^{u}\ne1,\qquad u=c/(ap^H)\bmod p .\quad}               \tag{6}
\]
特别地，两组明确指定的剩余检验至少有一项带原重数后仍非平凡。

证明。对 \(y=\alpha/(\xi-1)-1\) 和 \(\Gamma_{00}\) 应用整体 Hilbert 乘积公式，取当地算术互反的约定 \((\pi,h)=\chi(h)\)（驯处单位 \(h\)）。\(d^{-p}-1=(\xi^p-1)/(\xi-1)^p-1\) 的首项为 \(p(\xi-1)^{1-p}\)，赋值为 \(1-(p-1)d_j\)。写 \(1+y=d^{-1}\)，二项展开给 \(v(y)=(1-(p-1)d_j)/p<d_1\)：若 \(v(y)\ge d_1\)，则 \(v((1+y)^p-1)\ge1+d_1\)，不可能。在 \(L_v\) 的整数归一化下得 \(v_{L_v}(y)=(p-1)(p^{j-1}-1)\equiv1\bmod p\)。所以第 1 节的野符号为 \(\zeta^{-u}\)。

在 \(\ell\mid C_j\) 的标记表中，\(y_{rl}=-(a\zeta^r+b\zeta^l+c)/(a\zeta^r+b\zeta^l)\)，每项都是单位。分母非零由 \(\xi\) 的阶即见。沿每一行或列求积分别得 \(((a\zeta^r+c)^p+b^p)/c^p\) 和 \(((b\zeta^l+c)^p+a^p)/c^p\)。用 (5) 对 \((i,k)=(0,0)\) 合并这四个乘积就得到 \(I\)。在整个表上 \(\mu_{p^H}\subset F\) 的约化一致，因此各分支的驯符号乘积恰为 \(\chi_\ell(I)^{-w_\ell}\)。

在 \(p\) 外，\(\alpha,\xi-1\) 都是单位。故 \(y\) 的所有零都来自 \(\Psi(\xi)\)。对每个相应的 \(Q\)，恰有一个 \(L\) 上素使 \(\alpha=\xi-1\bmod Q\)；其剩余次数为一，且 \(y\) 在那里的赋值等于 \(v_Q(\Psi(\xi))\)，因为 \(p\) 是单位，其他 \(p-1\) 个根互异。此处 \(\Gamma_{00}\) 为单位，约化即 \(J(\xi)\)。即使同一下方有理素同时整除两个有理范数，充分大 \(j\) 的条件已经排除了同一上素出现在两项中。其他素均无贡献，证毕。

式 (6) 给出的非零读数必涉及无穷多颗不同的有理素。整除 \(C_j\) 的素 \(\ell\) 满足 \(p^j\mid\ell-1\)。若 \(Q\mid\Psi(\xi_j)\) 的剩余特征是 \(q\ne p\)，则本原 \(p^j\) 次根在 \(\mathbf F_q\) 上的次数 \(f=\mathrm{ord}_{p^j}(q)\) 不超过 \(\deg\Psi=p-1\)，因为其最小多项式整除 \(\Psi\bmod q\)，后者首项系数是 \(p\)。又 \(f\mid p^{j-1}(p-1)\)，故 \(f\mid p-1\)。因此两组的每一颗候选有理素都满足 \(p^j\mid q^{p-1}-1\)，固定的素在充分高层再也不能贡献。

## 6. 在固定的原整数上导出一个幂深度反证

取 \(\theta\) 为本原六次单位根，有 \(\theta-1=\theta^2\)。因 \(p\equiv\pm1\bmod6\)，恒有 \(\theta^p-1=(\theta-1)^p\)。将曲线的第二点固定为 \((1:-\theta:\theta-1)\)。对应的交比就是上节的 \(J(\theta)\)。以下结论脱离变化的 \(C_j\)，直接用原来的两个整数：
\[
 \boxed{\ \exists\,\ell\mid\Phi_{3p}(a,b),\quad
     \operatorname{ord}_{\ell}(a/b)=3p,\qquad
     v_p\!\left(v_\ell(\Phi_{3p}(a,b))\right)\le H-1 .\ }             \tag{7}
\]
这里的 \(\Phi_m(a,b)\) 是齐次圆分多项式。特别，如果 \(\Phi_{3p}(a,b)\) 在所有阶为 \(3p\) 的素上重数均被 \(p^H\) 整除，便与原费马等式矛盾。

为证明这一点，取 \(t\ge H,\ k_t=\mathbf Q(\xi_t,\theta),\ \xi_t=\zeta_{p^t},\ \pi_t=1-\xi_t\)。对每个 \(p\) 上素，\(\theta-1\) 是单位。式 (2) 的展开在这里仍有
\[
       J(\theta)-1\sim (c/a)\lambda,
\]
因为 \(a\theta+b\sim a(\theta-1)\)，而 \(b\equiv-a\bmod p\)。设 \(f\) 为该素对 \(\mathbf Q_p\) 的剩余次数。\(k_t/\mathbf Q(\xi_t)\) 在 \(p\) 不分歧，所有这些素的 \(f\) 之和为二，且 \(\pi_t\) 在每一处有赋值一。第 1 节的方程 \(X^p-X+u\) 显示，\(p^H\) 次符号 \((\pi_t,J(\theta))\) 在这颗素恰为 \(\zeta^{-fu}\)：算术 Frobenius 在剩余域上是 \(p^f\) 次幂。各野素的乘积为 \(\zeta^{-2u}\ne1\)。在 \(t=H\)，故有
\[
       \prod_{Q\nmid p}
           \chi_{Q,H}(1-\xi_H)^{\,v_Q(J(\theta))}
                            =\zeta^{-2u}\ne1 .                       \tag{8}
\]
对一般 \(t\ge H\) 用 \(p^t\) 次剩余字符替换 \(\chi_{Q,H}\)，左右两个野、驯乘积的阶均恰为 \(p^{t-H+1}\)。确实 \(p^t\) 次 Hilbert 符号的 \(p^{t-H}\) 次幂是 \(p^H\) 次符号，后者的乘积阶恰为 \(p\)。于是高阶非零读数也完全由同一有限集合的素承担。

为确定 (8) 的支撑，暂置 \(w=\theta-1,\ x=\theta,\ D=a^p\theta^p+b^p\)。仍有 \(\prod_i A_i=D,\ \prod_k B_k=-D/\theta^p\)。其绝对二次范数是
\[
      N_{\mathbf Q(\theta)/\mathbf Q}D
        =a^{2p}+a^pb^p+b^{2p}
        =\Phi_3(a,b)\Phi_{3p}(a,b).
\]
若 \(Q\nmid p\) 整除 \(D\)，其剩余特征 \(\ell\) 不整除 \(abc\)。若 \(\ell\mid c\)，则 \(a^p+b^p=0\bmod\ell\)，上式约化为 \(a^{2p}\ne0\)；若 \(\ell\mid a\) 或 \(\ell\mid b\)，则上式分别约化为 \(b^{2p}\ne0\) 或 \(a^{2p}\ne0\)。故两族各有唯一一个因子消失，设其下标为 \(r,l\)。两因子均有赋值 \(v_Q(D)\)。由定义 \(\zeta^{l-r}=-a\theta/b\bmod Q\)。若 \(\ell\mid\Phi_3(a,b)\) 或 \(\ell=3\)（此时 \(a/b=1\bmod3\)），右端的阶整除六，故 \(l=r\)。按 (5) 的行列差，\(v_Q(J(\theta))=0\)。这消除了整个低阶因子，包括分歧素 \(3\)。

其余 \(\ell\) 必有 \(\operatorname{ord}_\ell(a/b)=3p\)，因 \(a^{3p}=b^{3p}\bmod\ell\) 且 \((a/b)^p\) 是本原三次根。于是 \(\ell\equiv1\bmod 3p\)，在 \(\mathbf Q(\theta,\zeta)\) 完全分裂。\(D\) 与其二次共轭在此互素，因两者之差为单位乘 \(a^p\sqrt{-3}\)。所以 \(v_Q(D)=v_\ell(\Phi_{3p}(a,b))\)，升到 \(k_t\) 时也无分歧。由 (5)，\(v_Q(J(\theta))\) 是这个重数乘以 \(0,\pm1,\pm2\) 之一。若所有这些原重数被 \(p^H\) 整除，(8) 左端就会等于一，与右端矛盾，(7) 得证。这里仍容许某颗实际素的重数为一；要以 (8) 闭合一般第二情形，需要原方程再迫使相同的加权剩余乘积为一。

这项限制也可完全降回第一圆分域。写 \(F(X,Y)=X^2+XY+Y^2\)。因 \(\theta-1=\theta^2\)，在固定 \(\zeta\) 时分别对 \(\theta,\theta^{-1}\) 取积即得
\[
  G=N_{\mathbf Q(\zeta,\theta)/\mathbf Q(\zeta)}J(\theta)
    =\frac{F(a,c)F(b\zeta,c)}{F(a\zeta,c)F(b,c)}.                   \tag{9}
\]
在 \(\mathbf Q_p(\xi_H)\) 有 \(G-1\sim2(c/a)\lambda\)，故开 \(p^H\) 次根给不分歧次数 \(p\)，其算术 Frobenius 恰为 \(\zeta^{-2u}\)。整式 \(a^p+b^p+c^p=0\) 又给 \(F(a^p,b^p)=F(b^p,c^p)=F(c^p,a^p)\)。这说明 \(N_{\mathbf Q(\zeta)/\mathbf Q}G=(F(a,c)/F(b,c))^p\)，也说明 (7) 的同一颗 \(\ell\) 在另两条边中至少有一条的坐标比同样有阶 \(3p\)：三个坐标比的阶均为 \(3\) 或 \(3p\)，且其乘积为一。它在每一条这种边的 \(\Phi_{3p}\) 中有同一个重数，等于 \(v_\ell(F(a^p,b^p))\)。

还有一个只用一个有理根式的普通类群结论。置 \(n=\varphi(3p)=2(p-1)\) 及
\[
                E=\mathbf Q\!\left(\xi_H,\sqrt[p^H]{\Phi_{3p}(a,b)/b^n}\right).
\]
则 \(E(\sqrt[p^H]{G})/E\) 处处不分歧，且 \(E\) 中每颗 \(p\) 上素的普通理想类在该循环商中恰有阶 \(p\)。事实上，\(\Phi_{3p}(-1)=\Phi_{6p}(1)=1\)，\(a/b\equiv-1\bmod p^{pH-1}\)，故有理根式被开根的数属于 \(\mathbf Q_p^{\times p^H}\)，在 \(p\) 完全分裂。对其余素，\(v_Q(G)\) 是两个二次共轭分支赋值的和或为剩余次数所乘的底层赋值，均为 \(v_\ell(\Phi_{3p}(a,b))\) 的整数倍，且非零时 \(\ell\nmid b\)。同第 3 节的驯分歧指数计算便知 \(G\) 在 \(E\) 中的这些赋值全被 \(p^H\) 整除。于是只有野素的分解行为有待决定，而 (9) 已给其精确值。这一结论的基域只由 \(p,H,a/b\) 确定，完全省去了任意高的层数 \(j\)。

进一步取 \(\mathbf Q(\xi_H)\) 中次数 \(p^{H-1}\) 的子域 \(F^\circ\)，并在 \(\mathbf Q_p\) 中选上式有理数的 \(p^H\) 次根 \(s\)。对 \(E^\circ=F^\circ(s)\)，由所选嵌入确定的 \(p\) 上素 \(\mathfrak p^\circ\) 在普通类群中的阶也必被 \(p\) 整除。确实其完备化为 \(F^\circ_p\)，而 \(E=E^\circ(\xi_H)\) 在该处全分歧，局部次数为 \(p-1\)，已达到全局次数的上界。因此 \(\mathfrak p^\circ\mathcal O_E=\mathfrak P^{p-1}\)，其在上述不分歧循环商中仍有阶 \(p\)。若 \([\mathfrak p^\circ]\) 的阶素于 \(p\)，延拓到 \(E\) 后不能有这样的像。

[独立复算](verify_triangle_wild_class_field.py)用两次整数结式取真正数域的绝对范数，核对四组局部费马点近似值的八个交比首项，并对 \(p=3,5,7,11,13\) 算出 (5) 的全部非零整数 Smith 因子。另逐项检验剩余 Frobenius 轨道、单位深度的二项式系数、46 个标记表的带权乘积和 36 个实际辅助剩余域特化；辅助素包括 \(p=11\) 的 \(20627839\) 与 \(p=13\) 的 \(222067\)。有限域特化用于检查恒等式，非零右端由整体互反及野素首项确定。

在 (9) 中另取整数测试值 \(a=1,\ b=-1,\ c=p^H\)，以完整的圆分多项式逐素分解直接计算全部驯符号。对 \((p,H,t)=(5,2,2),(5,2,3),(5,3,3),(7,2,2)\)，分别在 36、36、38、30 个上素求积，结果相对于 \(\xi_t\) 的指数为 15、40、75、35，均与野符号首位吻合。测试整数保留了所需的野素展开；只有费马等式才能进一步把驯支撑压到 (7) 的原整数。另在六次单位根的有限域特化中逐项验证了 106 个对角分支消去及 364 个非零的本原阶分支。[完整的圆分剩余域复算](verify_triangle_wild_class_field.py)
