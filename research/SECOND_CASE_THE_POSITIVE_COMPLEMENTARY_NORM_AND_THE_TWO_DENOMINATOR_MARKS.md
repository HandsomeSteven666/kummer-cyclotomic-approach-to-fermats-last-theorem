# 第二情形中第二个范数的符号、非幂与分母的两组原素

设 \(p\ge5\) 是素数，\(e=p-1,\ L=p^e\)。假设本原非零整数点满足 \(a^p+b^p+c^p=0,\ p\mid c\)。写 \(h=v_p(c)\)，\(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\)，
\[
 x=-p(m+v)/(2n)=X/Y,\qquad X,Y>0,\quad (X,Y)=1,\quad Y=\kappa D .
\]
这里 \(c\) 偶时 \(\kappa=1\)，\(c\) 奇时 \(\kappa=2\)，\(D\) 的每颗素均为 \(1\bmod p\)，并且 \(X\) 为奇数，\(v_p(x-1)=2h-2,\ h\ge3\)。\(c\) 奇时 \(2\mid ab\) 迫使 \(2^{p-1}\equiv1\bmod p^2\)。[原分解与野深 (1)–(5)](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md) · [分子和分母的规范](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

## 1. 在原点上取得正值与二次字符【本稿推导】

定义互素正整数与带正号的范数
\[
 T=LY^p/\kappa=(p\kappa)^eD^p,\quad
 S=T+(2/\kappa)X^p,\qquad \Delta=2T^p-S^p.                           \tag{1}
\]
\(S\) 总是奇数，\((S,T)=1\)。\(S/T=1+2x^p/L\)，而实界 \(1<x<(L(2^{1/p}-1)/2)^{1/p}\) 保证 \(1<S/T<2^{1/p}\)，故 \(0<\Delta<T^p\)。这正是既有整数 \(\mathcal B=Y^{p^2}((L+2x^p)^p-2L^p)\) 的 \(-\mathcal B/\kappa^p\)；特别 \(\Delta\) 为奇数，与 \(pXY\) 互素。对 \(r\mid X\) 的奇素用 \(\Delta\equiv T^p\bmod r\)，对 \(r\mid Y\) 的奇素用 \(S\equiv(2/\kappa)X^p\bmod r\)，即可验证互素性。[实上界及唯一最大点，式 (8)](SECOND_CASE_THE_STRICT_REAL_RANGE_OF_THE_CENTRAL_RATIO.md) · [原型与精确重数，§5](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

取 \(H_- = |m-v|/\gcd(|m-v|,2)\)。这里 \(H_-\) 为奇数：\(c\) 偶时 \(v_2(m-v)=1\)，\(c\) 奇时两根不同奇偶。此前的二阶展开保证 \(H_-^2\mid\Delta\)，故可写 \(\Delta=H_-^2 V\)，\(V\) 为正奇整数。由 \(S\equiv2\bmod p\) 得
\[
          \left(\frac{V}{p}\right)=\left(\frac{-2}{p}\right).         \tag{2}
\]
因此每个 \(p\equiv5,7\bmod8\) 均强制一颗 \(s\mid V\) 有奇重数且 \((s/p)=-1\)。其在 \(\Delta\) 的重数亦奇，且 \(s\nmid2pXY\)。该结论不要求中央因子 \(B,D\) 的任何模平方读数。此素不可能整除 \(B,D,W\)，因为这些整数的每颗素是 \(1\bmod p\)。若它整除 \(abc\)，则它必须整除下面两个非零的固定整数之一：
\[
                   (L+2)^p-2L^p,\qquad (2^e+1)^p-2^{pe+1}.          \tag{3}
\]
事实上 \(s\ne1\bmod p\)。若 \(s\mid c\)，因 \(p\nmid s-1\)，升 \(p\) 次幂在 \(\mathbf F_s\) 上单射，故 \(a=-b\bmod s\)，进而 \(s\mid n\)，两根单位标记均为一，\(x\equiv1\bmod s\)。若 \(s\mid a\)（或交换 \(a,b\)），则 \(b=-c\bmod s,\ v=0\bmod s,\ m^p=c,\ n^p=-pc\bmod s\)，从而 \(x^p=L/2^p\bmod s\)。两种约化分别给 (3)。两整数非零由 \(2^{1/p}\notin\mathbf Q\) 可见。还可以在原分子和分母逐素读取同一平方类：对奇素 \(r\mid X\)，有 \((V/r)=(D/r)\)；对奇素 \(r\mid D\)，有 \((V/r)=(-2X/\kappa\,/r)\)。这是 (1) 在相应端点的约化，因 \(r\nmid H_-\)。

## 2. 假设范数为幂时的精确分解【本稿推导】

若 \(\Delta=Z^p\)，则 \(0<Z<T<S\)，\(S^p+Z^p=2T^p\)，且 \(S,Z,T\) 两两互素。对每颗 \(q\mid D\)，令 \(D_1\) 含其完整原重数当且仅当 \(-Z/S\bmod q\ne1\)，其余素幂组成 \(D_0\)。有 \(D=D_0D_1,\ (D_0,D_1)=1\)，以及
\[
       \frac{\Phi_p(S,-Z)}p=D_1^{p^2},\qquad
             S+Z=2p^{pe-1}\kappa^{pe}D_0^{p^2}.                     \tag{4}
\]
证明：模 \(p\) 有 \(Z=-S\)，升指数给 \(v_p(S+Z)=pe-1,\ v_p(\Phi_p(S,-Z))=1\)。\(S,Z\) 为奇数，故圆分因子为奇。两个整数 \(S+Z,\Phi_p(S,-Z)\) 在 \(p\) 外互素。其余每颗圆分素来自 \(q\mid D\) 且 \(-Z/S\) 在该处的剩余阶为 \(p\)；这时其重数完全等于 \(v_q(2T^p)=p^2 v_q(D)\)。乘回得到第二式。还可从 \(T<S+Z<2T\) 读出
\[
           \frac{T^e}{p}<D_1^{p^2}<\frac{2T^e}{p}.
\]
左侧严格界使用 \(S^p+Z^p>2((S+Z)/2)^p\) 和 \(S\ne Z\)。特别 \(D_1>1\)，且若 \(D\) 是素幂则 \(D_0=1\)，\(D^p<2p^{e^2-1}\kappa^{e^2}\)，从而超过该界的分母排除幂值。

四端点引理取 \((A,B)=(S,-Z),d=1,s=2\)，其野相位为一。(4) 给出引理所需的完整 \(p^2\) 次幂。因此每一颗 \(r\mid SZ\) 均满足
\[
                       r^{p-1}\equiv1\pmod {p^3}.                    \tag{5}
\]
对单个实现的幂值这是逐素条件。[四个端点的证明 (2)](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md) 下面用于排除幂值的模 \(p^3\) **整体**必要条件亦可完全从整数等式 (4) 得出。

令 \(M=\min(p-1,2h-1)\ge4,\ \Lambda=2^e\kappa^{e^2}\)。对分母的两组原素有
\[
            D^p/\Lambda\equiv D_0^{p^2}\pmod {p^M}.                  \tag{6}
\]
为证，将 \(\Phi_p(S,-Z)/p=(S^p+Z^p)/(p(S+Z))\) 按 \(S+Z\) 作二项式展开，得到 \(S^e\bmod p^M\)；中间系数整，末项 \((S+Z)^e/p\) 的赋值亦大于 \(M\)。由 \(X\equiv Y\bmod p^{2h-2}\) 得 \(X^p\equiv Y^p\bmod p^{2h-1}\)，于是 \(S^e\equiv2^e\kappa^{e^2}D^{pe}\bmod p^M\)。再以 \(D_1^{p^2}=S^e\bmod p^M\) 和 \(p^2-pe=p\) 整理即得 (6)。

## 3. 原分母模 \(p^2\) 读数为零时仍有的排除【本稿推导】

任何原点只要
\[
                    D^p\not\equiv \Lambda\pmod {p^3},                \tag{7}
\]
就使 \(\Delta\) 有一颗素的原重数不被 \(p\) 整除。因为 \(D_0\equiv1\bmod p\)，(7) 与 (6) 直接矛盾。在以下两类情形无需知道 \(D\) 的全部素因子：

* 若 \(2^{p-1}\not\equiv1\bmod p^2\)，则 \(c\) 为偶数，\(\kappa=1,\ \Lambda=2^e\)。因 \(D\equiv1\bmod p\)，(7) 一定成立；这里已在模 \(p^2\) 矛盾。
* 若 \(c\) 偶且 \(D\equiv1\bmod p^2\)，只要 \(2^{p-1}\not\equiv1\bmod p^3\)，(7) 仍成立。底二 Wieferich 的例子 \(p=1093,3511\) 均满足这个模立方检验。

若 (7) 未排除幂值，可以用更细的整数信息。设 \(D\equiv1\bmod p^2\) 且 \(D^p\not\equiv\Lambda\bmod p^4\)。若 \(\Delta\) 仍为 \(p\) 次幂，则 (6) 强制 \(v_p(D_0-1)=1\)，并由 \(D_1=D/D_0\) 得 \(v_p(D_1-1)=1\)。故在 **两组不同的原分母素** 中分别有 \(q_i\mid D_i\) 满足
\[
        v_p(q_i-1)=1,\qquad p\nmid v_{q_i}(D),\qquad i=0,1.          \tag{8}
\]
这是将 \(D_i\) 的素分解在模 \(p^2\) 展开得到的。两颗素上 \(Z/S\) 的标记不同：第一颗为 \(-1\)，第二颗为非平凡 \(p\) 次单位根的负值。在 (8) 的每一颗 \(q_i\) 上，早先的端点互反式都强制另有一颗 \(s_i\mid B^2W\) 使 \(q_i\) 在模 \(s_i\) 为非 \(p\) 次剩余，且 \(p\nmid v_{s_i}(B^2W)\)；不要求 \(s_0,s_1\) 相异。[原分母的逐素互反 (7)](SECOND_CASE_THE_TWO_TAME_FACTORS_AT_THE_TRUE_COFACTOR.md)

特别当 \(c\) 奇时 \(\kappa=2,\ \Lambda=2^{pe}\)，(6) 取有理主单位的 \(p\) 次根后给
\[
                   D/D_0^p\equiv2^e\pmod {p^{M-1}}.                 \tag{9}
\]
故 \(D\equiv1\bmod p^2\) 且 \(D\not\equiv2^e\bmod p^3\) 时，结论 (8) 适用。若 \(v_p(2^e-1)=2\)，所有 \(D\equiv1\bmod p^3\) 的该支也满足这条判据。写作 (8) 的析取形式：要么原 \(\Delta\) 含非 \(p\) 倍重数，要么同一个 \(D\) 含上述两颗可由不同剩余标记区分的浅素。

当 \(\kappa=2\) 且 \(D\equiv1\bmod p^2\)，令
\(\delta=(D-1)/p^2\bmod p,\ \rho=(2^e-1)/p^2\bmod p\)。
(9) 还给精确首位
\[
       (D_0-1)/p=\delta-\rho,\qquad (D_1-1)/p=\rho-\delta
                       \quad\bmod p.                                \tag{10}
\]
在 \(\delta\ne\rho\) 时，取 (8) 中的 \(q_1\)。由于 \(S\equiv X^p\bmod q_1\)，\(-Z/S\) 的非平凡 \(p\) 次单位根在该处不是 \(p\) 次剩余，因而 \(Z\) 也不是 \(p\) 次剩余。必有 \(r\mid Z\) 满足 \(p\nmid v_r(Z)\)，且 \(r\) 不是模 \(q_1\) 的 \(p\) 次剩余。(5) 同时给 \(r^{p-1}\equiv1\bmod p^3\)；它在原 \(\Delta\) 中的重数被 \(p\) 整除且不被 \(p^2\) 整除。特别，对奇 \(c\)，若原 \(\Delta\) 是 \(p^2\) 次幂，则必有 \(D\equiv 2^e\bmod p^3\)。因为 (7) 已先强制 \(D\equiv1\bmod p^2\)，随后 (10) 强制 \(\delta=\rho\)。

## 4. 同一个范数在原余因子与原坐标素上的固定读数【本稿推导】

两个只依赖 \(p\) 的正整数为
\[
 K_0=2L^p-(L+2)^p,\qquad K_1=2(2^e)^p-(2^e+1)^p.                   \tag{11}
\]
第一数为正由 \(x_*>1\)；第二数为正因为 \((1+2^{-e})^p\le\exp(p/2^e)<2\) 对 \(p\ge5\) 成立。若 \(q\nmid2pK_0\) 整除 \(X^p-Y^p\)，则在 \(\mathbf Q_q^\times/\mathbf Q_q^{\times p}\) 有 \([\Delta]=[K_0]\)。这是直接令 \(x^p=1\bmod q\)。若 \(q\nmid2pK_1\) 整除 \(mv\)，则 \([\Delta]=[K_1]\)：交换坐标后 \(v=0\bmod q,\ b=-c,\ a=0,\ x^p=L/2^p\bmod q\)，归一化过程中去掉的因子都是有理数的 \(p\) 次幂。故在真正的 \(W\) 素与真正的 \(mv\) 素上，只需各算一个固定整数。若 \(q\mid K_0,\ q\mid X^p-Y^p,\ q\nmid2pY\)，在 \(z=x^p=1\) 的一阶导数 \(-2p(L+2)^e\) 为单位；当 \(v_q(K_0)\ne v_q(x^p-1)\) 时，有 \(v_q(\Delta)=\min(v_q(K_0),v_q(x^p-1))\)。

两常数在 \(K=\mathbf Q(\zeta_p)\) 的模 \(p\) 次幂群中独立。首先 \(K_0\) 在 \(\mathbf Q\) 不是 \(p\) 次幂：若 \(K_0=z^p\)，便有 \((L+2)^p+z^p=2L^p\)，其圆分因子除以 \(p\) 后只能为一，因右端素因子仅为 \(2,p\)。但由 \(0<z<L<L+2\) 及 \((L+2)+z<2L\)，该圆分因子除以 \(p\) 后严格大于 \(L^e/p>1\)。奇数 \(K_0\) 与 \(p\) 互素，故有一颗非 \(2,p\) 素以非 \(p\) 倍重数出现；同时 \(K_0\) 在 \(\mathbf Q_p\) 是 \(p\) 次幂，因 \(K_0\equiv(-2)^p\bmod p^{p-1}\) 且 \(p-1\ge4\)。令 \(b=v_p(2^e-1)\)。有 \(v_p(K_1)=b\)：写 \(2^e=1+w\)，将
\(K_1/2=(1+w)^p-(1+w)(1+w/2)^p\) 展开，线性系数 \(p/2-1\) 为单位。又由 \(0<2^e-1<p^p\) 得 \(1\le b<p\)。两数在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 独立，且扩至 \(K\) 后仍独立，因为次数 \(e\) 素于 \(p\)。

取任意 \(j\ge1\) 及 \(c_0\equiv1\bmod p\)。在 \(q\equiv c_0\bmod p^j\) 的素中，有正密度的素使原 \(W\) 多项式 \(G\) 有单根，且 \(K_0,K_1\) 在该素均非 \(p\) 次剩余。证明如下。\(G\) 可分，次数 \(pe-2\) 素于 \(p\)；在 \(K\) 上至少一个不可约因子次数素于 \(p\)，取一个这样的根 \(\theta\)。\(K_0,K_1\) 的类是有理数类，\([\zeta_p]\) 属于不同的非平凡圆分特征分量。故它们的 Kummer 合成域与 \(K(\mu_{p^j})\) 在 \(K\) 上无交（非平凡交会含唯一的第一轮 \(p\) 次子域）。上述全部 \(p\) 扩张在引入 \(\theta\) 后仍有原相对次数。在含 \(\theta\) 的域上指定两个非零 Kummer 读数及所需圆分元素，对其次数一素理想使用切博塔廖夫，再去掉有限个坏素，即得所称有理素的正密度。根正规闭包中的相应条件是共轭类的并，故投影有自然密度。每个简单 \(G\) 根都允许 \(q\) 在原三根局部方程中具有任意指定的正余因子重数。[原纤维的提升，§3](SECOND_CASE_THE_TWO_TAME_FACTORS_AT_THE_TRUE_COFACTOR.md)

要在同一族 \(q\) 上另外使原坐标 \(v=0\bmod q\) 的局部支也能实现，可加上 \(p\) 是模 \(q\) 的 \(p\) 次幂。一个充分条件是
\[
           Q_p(K_1/p^b)\ne0.                                         \tag{12}
\]
在 \(\mathbf Q_p\) 中，\(p\) 与单位 \(K_1/p^b\) 的幂类由赋值和 (12) 独立，而 \(K_0\) 的幂类为零；上段的整体非幂性遂给 \(p,K_0,K_1\) 三个独立有理类。可在同一切博塔廖夫论证中令 \(p\) 的读数为零。对这样的 \(q\)，取 \(c=1,\ a=q^w,\ w\ge1\)，由 Hensel 引理令 \(b_{\rm loc}=-(1+a^p)^{1/p}\equiv-1\bmod q\)。则 \(m^p=1+a\) 可解，\(n^p=p(a+b_{\rm loc})\equiv-p\bmod q\) 可解。且 \((b_{\rm loc}+1)/a^p\equiv-1/p\bmod q\) 为非零 \(p\) 次剩余，所以 \(v^p=b_{\rm loc}+1\) 有 \(v_q(v)=w\) 的局部解。在应用于实际坐标素时，可预先取 \(c_0\equiv1\bmod p^2\) 以满足原四端点条件。同一颗素容许的两类局部点都使补范数非幂；这没有断言同一原点在该素同时取两种标记。

实际可对**每个**素指数同时附加这个局部可解条件。记 \(U=K_1/p^b\)。只须 \(U\) 不是有理 \(p\) 次幂，因为在有理幂类空间模去 \([p]\) 后，\([K_0],[K_1]=[U]\) 都非零；即使两者成比例，总能选一个线性泛函令两个值均非零。两者均为奇数，在模去 \([p]\) 后还可单独指定 \([2]\) 的读数。下段从原始素因子证明所需的非幂性，使此结论也适用于 (12) 没有给出信息的指数。

写 \(w=2^e-1\)。由上述按 \(w\) 的展开，\(w\mid K_1\) 且
\[
               K_1/w\equiv p-2\bmod w.                              \tag{13}
\]
确实用 \(2^p=2(1+w)\) 展开到 \(w^2\)，分母至多为二的幂，而 \(w\) 为奇数。对 \(p>5\)，有一颗 \(r\mid w,\ r\nmid p(p-2)\)。若 \({\rm ord}_p(2)\ne e\) 且 \(e\ne6\)，取 \(2^e-1\) 的原始素因子，有 \({\rm ord}_r(2)=e\)，故 \(r\ge p,\ r\ne p\)。若 \({\rm ord}_p(2)=e,\ e/2\ne6\)，取 \(2^{e/2}-1\) 的原始素因子。则 \(r\ne p\) 且 \(r\ge e/2+1\)。若 \(r\mid p-2=e-1\)，因 \(r>(e-1)/2\) 只能有 \(r=e-1\)，于是 \(e/2\mid r-1=e-2\)，与 \(e/2>2\) 矛盾。两个可能涉及指数 6 的小素 \(p=7,13\) 直接均取 \(r=3\)。这是 Bang–Zsigmondy 定理在底数 \(2,1\) 上的应用。[Zsigmondy 原文](https://doi.org/10.1007/BF01692444)
由 (13)，\(v_r(U)=v_r(w)\)，而 \(1\le v_r(w)<p\)，因为 \(w<2^p\)。故 \(U\) 不是 \(p\) 次幂。余下 \(p=5\) 有 \(U=135459\)，严格介于 \(10^5\) 与 \(11^5\) 之间。

连同原分子的局部标记，上述排除可以合到**三个原整数**上。具体地，对每个 \(p\ge5\) 及每个给定的 \(c_0=1\bmod p\) 的高层类，存在正密度有理素 \(q\equiv c_0\bmod p^j\) 允许下列三种原局部分支：分子 \(X\) 归零，或 \(W\) 归零，或一条侧边根 \(mv\) 归零。若 \(c\) 奇并且某个这样的 \(q\) 确实整除给定原点的 \(XWmv\)，则该原点的 \(\Delta\) 不是 \(p\) 次幂。其依据是分子支的全部 \(\eta\in\mu_p(\mathbf F_q)\) 都通不过 \([1+\eta]=[4]\)，其余两支则分别通不过 (11) 的读数。添入分子多项式的一根和 \(G\) 的一根后，原圆分域的 Kummer 类仍单射；实圆分单位与有理数模幂类的分解允许同时指定这些读数。[同一颗素上三支共存及读数的构造，§7](SECOND_CASE_THE_LARGE_EXTERNAL_PART_OF_THE_TRUE_BINARY_FORM.md) 此处 (13) 给出该构造所需的最后一个全指数非零条件。各素的正密度尚不能保证一个给定的 \(XWmv\) 必含其中一颗。

一个可独立复算的共同标记是 \(p=37,\ q=3885223\equiv1\bmod p^2\)。分子多项式与 \(G\) 的简单根分别为 \(3679466,3737024\)。取 \(\zeta=2920991\bmod q\)，\(p, K_0,K_1,4\) 的 \((q-1)/p\) 次幂分别为 \(1,1838520,1715478,1385059\)；遍历 \(0\le i<p\)，没有一个 \((1+\zeta^i)^{(q-1)/p}\) 等于最后一个值。该算例检验三个多项式及字符能同时实现。对实际容许奇 \(c\) 的两个 Wieferich 指数，下表给出分支各自的直接见证，正密度定理则保证共同见证存在。[复算](verify_second_case_positive_complementary_norm.py)

以下为两个底二 Wieferich 指数在两条原纤维的精确读数。\(q_W\) 行给 \(G\) 的简单根和 \(K_0^{(q_W-1)/p}\)，\(q_v\) 行给 \(p^{(q_v-1)/p}=1\) 下的 \(K_1^{(q_v-1)/p}\)。

| \(p\) | \(Q_p(K_1/p^b)\) | \(q_W\) | \(G\) 的简单根 | \(K_0\) 的读数 | \(q_v\equiv1\bmod p^2\) | \(K_1\) 的读数 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1093 | 674 | 65581 | 740 | 58337 | 45229411141 | 17816741080 |
| 3511 | 1696 | 21067 | 5 | 729 | 123714986357 | 46337879278 |

例如 \(65581\mid W\) 或 \(45229411141\mid mv\)，任一条件都排除 \(p=1093\) 的原 \(\Delta\) 为幂，即便 \(B,D\) 的模平方读数都为零。对于 \(p=37,\ q=1777\)，\(K_0\) 的读数为 \(995\)，原 \(W\) 标记也给出独立的分子余因子非幂读数。[两个余因子间的双向互反，§6](SECOND_CASE_THE_LARGE_EXTERNAL_PART_OF_THE_TRUE_BINARY_FORM.md)

## 5. 去掉二重交点后的实际大小【本稿推导】

记 \(H_0=\max(|m|,|v|)\)。同一个正整数 \(V\) 有双向高度界
\[
               V\asymp_p\frac{D^{p^2}}{H_0^2}.                       \tag{14}
\]
为证，在实射影点集考虑 \(\Delta/T^p=2-(1+2x^p/L)^p\)。由精确极值，其唯一零点是 \(m=v\) 对应的 \(a=b\)。在此点令 \(u=-p(m-v)/(2n),\ \alpha=2^{1/p},\ \lambda=\alpha-1\)。三根方程 \(\mathcal H(u,x)=0\) 的常数项为 \(-J_0(x)\)。其 \(u^2\) 项在 \(x=x_*\) 的系数是正因子乘 \(2p\lambda-\alpha^{p-1}\)，非零且为负：\(\alpha^{p-1}=2/\alpha\)，而 \(p\alpha\lambda<1\)，后者来自 \(p(2^{1/p}-1)\le5(2^{1/5}-1)<3/4,\ \alpha<6/5\)。因此在零点附近 \(-J_0(x)\asymp_p u^2\)；此处 \(|n|\asymp_p H_0\)。在其余实点，\(|m-v|/H_0\) 与 \(\Delta/T^p\) 都严格为正；尖点 \(c=0\) 时延拓 \(x=1\)，两根互为相反数且非零。实射影点集紧，故在全域
\(\Delta/T^p\asymp_p (|m-v|/H_0)^2\)（在唯一零点两边均为零）。用 \(T=(p\kappa)^eD^p,\ H_-\asymp|m-v|\) 即得 (14)。[原二次系数，§5](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

原 \(W\) 多项式 \(G\) 也在实数上严格为正。若 \(G(t)=0\)，取 \(m=1+t,\ v=1-t,\ n=-p\)，由三条线性根方程反解实的原三坐标，所得 \(c=(L+(1+t)^p+(1-t)^p)/2>0\)，且 \(x=1\)；与严格下界矛盾。因 \(G(0)=K_0>0\)，无根使其恒正，其最高系数亦正。故 \(\mathcal C=(m+v)^{pe-2}G((m-v)/(m+v))\asymp_p H_0^{pe-2}\)，由其齐次化在实射影直线上无零点。相同的紧性给正型 \(\mathcal A\asymp_p H_0^{pe}\)。若 \(T_*\) 是前稿 (10) 中从 \(X-Y\) 剔除已知素幂的正整数，则原点上还满足
\[
                  V/(WT_*)\asymp_p D^{(p+1)(p-2)} .
\]
这里 \(WT_*\asymp_p D^{p+2}/H_0^2\)，故此比较同时消去了原始高度，适用于所有坐标符号。[原余因子与 \(T_*\) 的乘积，§8](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

这里排除的是辅助范数为幂这一步，费马方程尚未迫使它必须为幂。作为范围对照，若调用 Darmon–Merel 关于三项同次幂等差数列的定理，则 \(S^p+Z^p=2T^p,\ 0<Z<T<S\) 对所有 \(p\ge5\) 都不可能；该外部结果也不能单凭 \(\Delta\) 非幂反驳原费马点。上面 (2)–(9) 的推导没有使用此结果。[Darmon–Merel 原文](https://perso.imj-prg.fr/wp-content/uploads/merel-pub/winding.pdf) · [整数复算](verify_second_case_positive_complementary_norm.py)

## 6. 由原方程强制出现的一颗素及其两个分母标记【本稿推导】

取素数 \(q=kp+1,\ p\nmid k\)，令 \(H_q=(\mathbf F_q^\times)^p\)，它恰有 \(k\) 个元素。设
\[
 H_q\cap(-1-H_q)=\varnothing,\qquad K_0\bmod q\notin H_q\cup\{0\}.
                                                                    \tag{15}
\]
则 \(q\mid n\)，且无须假设 \(\Delta\) 成幂便有
\[
 \Delta^{\,k}\equiv
 \begin{cases}K_0^{\,k} & q\mid AB,\\1&q\mid D\end{cases}
 \pmod q.                                                          \tag{16}
\]
这里 \(A,B,D\) 是 \(|n|/p^h\) 的三个两两互素因子。换言之，对一个实际点只需在这颗预定的素读取 \(\Delta\)，即可判定它是否整除原分母 \(D\)。

若 \(q\nmid abc\)，把费马方程除以 \(c^p\)，便与 (15) 的第一个条件矛盾。这正是 Sophie Germain 的非相邻剩余条件。原坐标素 \(q\mid ab\) 必有 \(q^{p-1}\equiv1\bmod p^2\)，而 \(q=1+kp\) 不满足该式。于是 \(q\mid c\)。在 \(c=-nR\) 中，每颗 \(r\mid R\) 满足 \(r\equiv1\bmod p^2\)，故 \(q\mid n\)。当 \(q\mid AB\)，原根展开给 \(x^p\equiv1\bmod q\)，且 \(Y\) 为单位。将 (1) 写成
\(\Delta=(Y^p/\kappa)^p\{2L^p-(L+2x^p)^p\}\)，得到 (16) 首行。当 \(q\mid D\)，\(T\equiv0,\ S\not\equiv0\)，所以 \(\Delta\equiv(-S)^p\bmod q\)，给第二行。[Germain 非相邻条件的形式化陈述](https://isa-afp.org/browser_info/current/AFP/Sophie_Germain/SG_Generalization.html) · [原坐标的限制和 \(R\) 的素因子，§1](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [原根在 \(A,B,D\) 上的展开 (2)–(3)](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

若 \(\Delta=Z^p\)，由 (15)–(16) 必有 \(q\mid D\)。再令
\[
 E_\kappa(q)=\{\eta\in\mu_p(\mathbf F_q)\setminus\{1\}:
                             1-\eta\in(\kappa/p)H_q\}.
\]
两个标记在这颗实际的原分母素上分别要求
\[
 q\mid D_0\ \Longrightarrow\ 2/\kappa\in H_q,\qquad
 q\mid D_1\ \Longrightarrow\ -Z/S\bmod q\in E_\kappa(q).           \tag{17}
\]
为证，若 \(q\mid D_0\)，则 \(-Z\equiv S\)，(4) 的第一式给 \(D_1^{p^2}\equiv S^{p-1}\bmod q\)。因 \(p\nmid p-1\)，\(S\) 在 \(\mathbf F_q^\times/(\mathbf F_q^\times)^{p^2}\) 的类为零。又 \(v_p(q-1)=1\)，\(p^2\) 次幂和 \(p\) 次幂是同一子群，且 \(S\equiv(2/\kappa)X^p\)，遂得第一式。若 \(q\mid D_1\)，则 \(S+Z=S(1-\eta)\) 为单位。用 (4) 的第二式及 \(S\equiv(2/\kappa)X^p\)，模 \(H_q\) 化简即得 \([1-\eta]=[\kappa/p]\)。实际计算 \(E_\kappa(q)\) 可只遍历 \(k\) 个 \(y\in H_q\)，检查 \((1-(\kappa/p)y)^p=1\bmod q\)。

下面两颗素同时通过 (15)，两组 \(E_\kappa(q)\) 均为空。

| \(p\) | \(q\) | \(k\) | \(K_0\bmod q\) | \(K_0^k\bmod q\) | \(2^k\bmod q\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1093 | 43721 | 40 | 10311 | 20878 | 5332 |
| 3511 | 245771 | 70 | 141984 | 178830 | 245708 |

因此在两个指数的偶 \(c\) 分支，**对任意 \(D\)**，\(\Delta\) 都有非 \(p\) 倍重数素。确实第三个读数 \(2^k\ne1\) 排除 \(D_0\)，而空集 \(E_1(q)\) 排除 \(D_1\)。这一推导只用根关系、(4) 和上表整数运算。与 §3 的底二非 Wieferich 判据合用，若引用 Dorais–Klyve 的有限筛，则对 \(5\le p<6.7\cdot10^{15}\) 的整个偶 \(c\) 分支都可在圆分路线上排除 \(\Delta\) 为幂。[有限筛原文](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html) · [群中逐元素及素性复算](verify_second_case_positive_complementary_norm.py)

奇 \(c\) 时，每颗通过 (15) 且 \(E_2(q)=\varnothing\) 的素，都必须进入同一个 \(D_0\)（仍假设 \(\Delta=Z^p\)）。若 \(M_0\) 是任何一组这样的不同素的乘积，由 \(S+Z<2T\) 与 (4) 得
\[
       D>2^{1/p}(2p)^{p-2}D_0^p\ \ge\ 2^{1/p}(2p)^{p-2}M_0^p.      \tag{18}
\]
遍历偶数 \(2\le k\le600\)，在 \(p=1093\) 恰得到 \(k=16,40,70,262,304,334,406,424,490,502,586\)，在 \(p=3511\) 恰得到 \(k=10,70,136,160,172,226,262,316,550\)。两列分别强制 \(D>10^{68016},10^{193750}\)。这些界由整数乘法比较得出。奇分支在单个这样的 \(q\) 确实有局部的 \(D_0\) 标记：给定原局部 \(D\) 支且 \(w=v_q(D)>0\)，\(\Delta\equiv(-S)^p\) 的根 \(Z\equiv-S\) 可由 Hensel 引理提升；升指数给 \(v_q(S+Z)=p^2w\)。由 \(S\equiv X^p\)，\(\Phi_p(S,-Z)/p\) 的约化是 \(p^2\) 次幂，它也可在 \(\mathbf Q_q\) 开 \(p^2\) 次根为 \(D_1\)。取 \(D_0=D/D_1\) 使 (4) 的两式同时成立。可选任一非平凡原标记 \(-v/m\) 靠近 \(c=0\) 尖点，见原展开中 \(\alpha,\varepsilon,\rho\) 的局部表示。因此从 (18) 推到矛盾还需要一个整体输入。

## 7. 奇坐标与偶坐标的有限归约【经典判据与本稿复算】

上一节对辅助范数的结论可和原费马方程的逐指数反证分开检验。若 \(5\le p<6.7\cdot10^{15}\) 且 \(p\mid c\) 而 \(c\) 奇，则 \(2\mid ab\) 强制 \(2^{p-1}\equiv1\bmod p^2\)。Dorais–Klyve 的已发表穷举只留下 \(1093,3511\)。现用经典库默尔和 Lehmer–Lehmer–Vandiver 定理，直接排除这两颗指数的**原整数点**。

* \(p=1093\) 有 545 个待检偶指标 \(2\le j\le1090\)，全部 \(B_j\not\equiv0\bmod p\)。库默尔正则素数定理排除两个情形。
* \(p=3511\) 有 1754 个待检偶指标，其中恰有 \(j=1416,1724\) 不规则。在上表同一颗 \(q=70p+1=245771<p^2-p\)，取 \(t=2,\ w=2^{35}\)，有 \(t^{70}\not\equiv1\bmod q\)。以
  \[
   Q_j=\prod_{i=1}^{(p-1)/2}(w^i-w^{-i})^{\,i^{p-1-j}}\pmod q
  \]
  计算，两行分别得到 \((Q_j,Q_j^{70})=(98577,34723),(197131,115809)\)。末项均异于一，故该非正则素数的两个情形均矛盾。此指数已有历史证明。[Lehmer–Lehmer–Vandiver 原定理](https://doi.org/10.1073/pnas.40.1.25) · [Johnson 所列判据与条件](https://doi.org/10.1090/S0025-5718-1975-0376606-9) · [此前覆盖该指数的原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC534317/)

复算既逐项读取精确有理 Bernoulli 数，又独立求全部 \(\sum_{i=1}^{p-1}i^j\bmod p^2\)。后者由 Faulhaber 公式等于 \(pB_j\bmod p^2\)，因为至 \(j\le p-3\) 的各 Bernoulli 分母都与 \(p\) 互素，\(j+1\) 亦为单位。末次圆分单位乘积另用 \(w^i-w^{-i}=w^{-i}(w^{2i}-1)\) 校验。[正则素数形式化证明](https://leanprover-community.github.io/flt-regular/blueprint/sect0004.html) · [完整复算](verify_second_case_positive_complementary_norm.py)

结合已有的第一情形有限筛，在这个指数区间中，若仍有本原非零反例，则**唯一的偶坐标也是被 \(p\) 整除的坐标**。将它记为 \(c\)，便有 \(2\mid c,\ p^3\mid c\)，底二非 Wieferich，且原 \(\Delta\) 含非 \(p\) 倍重数素。这里的大区间来自已发表的底二穷举，本稿只重算所引出的两颗例外素及上面的辅助素检验。若另采用 PrimeGrid 的分布式区间报告作为输入，同一推论的范围扩大为 \(p<2^{64}\)。一般偶 \(c\) 仍未取得原点矛盾。[第一情形的独立有限筛](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md) · [Dorais–Klyve 论文](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.html) · [PrimeGrid 项目记录](https://www.primegrid.com/forum_thread.php?id=10037&nowrap=true)

## 8. 两个实际幂类在被迫整除原点的素上互补【本稿推导】

令
\[
       U=-\frac{4mv}{(m-v)^2},\qquad \Delta U=-\kappa^2 Vmv.
\]
第二式右边是整数，因为 \(\Delta=H_-^2 V\) 且 \(\gcd(2,m-v)=2/\kappa\)。若 \(q\) 满足 (15)，并且
\[
       \frac{4\varepsilon}{(1+\varepsilon)^2}\notin H_q
           \qquad(\varepsilon\in\mu_p(\mathbf F_q),\ \varepsilon\ne1), \tag{19}
\]
则 \(\Delta,U\) 在 \(q\) 均为单位，且**恰有一个**不是当地 \(p\) 次幂。特别地，不问原点的奇偶和 \(D\bmod p^2\)，对 \(p\nmid ij\) 的任意整数 \(i,j\)，\(\Delta^iU^j\) 均不是有理 \(p\) 次幂。取 \(i=j=1\)，就迫使原整数 \(-\kappa^2Vmv\) 有一颗非 \(p\) 倍重数的素，而且这颗素可以取为模 \(q\) 的非 \(p\) 次剩余。

事实上 \(q\mid n\)，且 \(m,v\) 为单位，\(\varepsilon=-v/m\bmod q\in\mu_p\) 不可能为 \(-1\)。于是
\[
              U\bmod q=4\varepsilon/(1+\varepsilon)^2 .
\]
在 \(q\mid AB\) 上 \(\varepsilon=1\)，\(U=1\bmod q\) 而 (16) 给出 \(\Delta\) 的非平凡读数；在 \(q\mid D\) 上 \(\varepsilon\ne1\)，(19) 和 (16) 将两个读数交换。有非零剩余读数的带符号整数一定有一颗同样非零读数的非倍重数素，因 \(-1\) 是奇次幂。若两颗通过 (15)、(19) 的素分别进入 \(AB,D\)，两行读数线性独立，故 \([\Delta],[U]\) 在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 中张成二维。如果已经从独立判据得到 \(\Delta\) 非幂，则只要其中一颗进入 \(D\)，同样得到二维。对这种 \(q\mid D\)，另有 \(2\sum_{s\mid B^2W}v_s(B^2W)L_s(q)=-Q_p(q)=k\bmod p\)，故一颗原 \(B^2W\) 非倍重数素必把同一个 \(q\) 判为非幂。[分母端的互反式 (7)](SECOND_CASE_THE_TWO_TAME_FACTORS_AT_THE_TRUE_COFACTOR.md)

以下两族辅助素的 (15)、(19) 完全由 \(q\) 的形状保证。

* **\(q=4p+1\) 为素数。** 此时 \(q\equiv5\bmod8\)，\(H_q=\{1,-1,\iota,-\iota\}\)，可取 \(\iota=2^p\)，因 \(2^{2p}=-1\bmod q\)。两元素之和只能是 \(0,\pm2,\pm2\iota,\pm1\pm\iota\)，其中出现 \(-1\) 将迫使 \(q=3\) 或 \(5\)。由 \(p=-1/4\bmod q\) 得 \(L=4/4^p=-4\)，所以 \(K_0=2+\iota\bmod q\)，它非零且不在 \(H_q\)，逐项比较只可能有例外 \(q=2,5\)。对 (19)，每个 \(\varepsilon\in\mu_p\) 都是平方，故左边也是平方。\(H_q\) 中的平方只有 \(\pm1\)。若左边为一，则 \((\varepsilon-1)^2=0\)；若为负一，则 \(\varepsilon^2+6\varepsilon+1=0\)，其判别式 \(32\) 是模 \(q\) 的非平方。均不可能。
* **\(q=2p+1\) 为素数且 \(p\equiv1\bmod4\)。** 此时 \(q\equiv3\bmod8\)，\(H_q=\{\pm1\}\)，显然无两项和为 \(-1\)。\(2^p=-1,\ L=2/2^p=-2\)，故 \(K_0=2\bmod q\notin H_q\)。在 \(H_q\) 中仅有一是平方，而 (19) 的左边为平方且不等于一。

余下的 \(q=2p+1,\ p\equiv3\bmod4\) 有相应的另一对实际数。此时 \(q\equiv7\bmod8,\ 2^p=1,\ L=2\)，\(K_0=1\bmod q\)，故 \(\Delta\) 本身在两支均为幂。令 \(C=\kappa S/2\)，它是 \(q\) 进单位。在 \(q\mid AB\) 上 \(C=Y^p(L+2x^p)/2\) 的读数为 \([2]\ne0\)，在 \(q\mid D\) 上 \(C\equiv X^p\)。上段关于平方的证明仍给 (19)。故此时恰为 \(C,U\) 两类中一件在 \(q\) 非幂。三族全都以 \(q\) 确实整除原点为前提链条的一部分，无须另假设给定整数含一颗切博塔廖夫素。

例如 \(p=37,1093,3511\) 可分别取 \(q=149,4373,35111\) 使 (15)、(19) 同时成立。在后一例 \(k=10\)，对逆元配对后的 1755 个非平凡标记，(19) 左方的十次幂共有 1454 个不同的值，全部异于一。即使这些条件给出实际非幂，其上的读数与原方程的相反要求仍待建立。[复算](verify_second_case_positive_complementary_norm.py)

**不依赖辅助素存在的全局推论。** 若 \(c\) 偶，则 \([U]=0\) 当且仅当三个整数 \(m,v,H_-\) 各自都是 \(p\) 次幂。事实上 \(U=-mv/H_-^2\)，三整数两两互素，均为奇数，逐素取赋值可证，两种符号均可开奇次根。由此每颗 \(q\mid D\) 的非平凡标记 \(-v/m\) 自身为模 \(q\) 的 \(p\) 次幂，迫使 \(q\equiv1\bmod p^2\)。特别地 \(D\equiv1\bmod p^2\)。与 (6) 相合得到
\[
 c\ {\rm 偶},\quad [\Delta]=[U]=0
                 \quad\Longrightarrow\quad 2^{p-1}\equiv1\bmod p^3. \tag{20}
\]
这里的类在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 中取。尤其对任意满足 \(v_p(2^{p-1}-1)=2\) 的指数，若偶分支的 \(\Delta\) 成幂，则 \(v_p(D-1)=1\)；某颗 \(q\mid D\) 必满足 \(v_p(q-1)=1,\ p\nmid v_q(D)\)，且 \(U\) 一定非幂。在该分支，已有的分子范数分解还从 \(D\not\equiv1\bmod p^2\) 给出两颗不同的 \(2pabc\) 外非倍重数素，分别在 \(X\) 和 \(J^\sharp\) 中。[分子与其互素余因子的逐素读数，§9](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md)

若 \(c\) 奇，可交换 \(a,b\) 使 \(m\) 为奇，则 \([U]=0\) 当且仅当 \(m,4v,m-v\) 各自为带符号的整数 \(p\) 次幂。这时 \(m-v\) 为奇数，三整数的绝对值仍两两互素。故在**每颗** \(q\mid D\)，标记还须同时满足 \(4\varepsilon\in H_q,\ 1+\varepsilon\in H_q\)，此处无需 \(q\) 满足 (15)，\(H_q\) 仍指模 \(q\) 的单位 \(p\) 次幂。特别地当 \(v_p(q-1)=1\) 且 \(2\in H_q\)，这两整根的商已经排除 \([U]=0\)，因为一颗非平凡 \(p\) 次单位根不能同时为该处的 \(p\) 次幂。这个结论利用了整数分解，即使 (19) 的单个剩余读数为零也适用。

## 9. 从三个整数根的幂深返回原坐标【本稿推导】

令 \(t\ge1,\ N=p^t,\ b_p(\ell)=v_p(\ell^{p-1}-1)\)（\(\ell\ne p\) 为素数）。以下奇 \(c\) 的假设只考察 \(U\) 在奇素处的赋值，因此可在整数分解里任意改变二的指数。

**奇 \(c\)。** 取 \(m\) 奇。若对每个奇素 \(\ell\) 都有 \(N\mid v_\ell(U)\)，则
\[
   2t\le\min\{b_p(2),b_p(3)\},\qquad
                -v/m-1\equiv 2^{N}-2\bmod p^{3t}.                  \tag{21}
\]
因 \(v_p(m+v)=h-1\)，若 \(b_p(2)<3t\)，则 \(h=1+b_p(2)\)；若 \(b_p(2)\ge3t\)，则 \(h\ge3t+1\)。

证明如下。由 \(m,v,m-v\) 两两互素以及 \(N\) 为奇数，存在奇整数 \(M,J\) 使 \(m=M^N,\ m-v=J^N\)，且 \(v=M^N-J^N\) 的每个奇素重数都是 \(N\) 的倍数。由于 \(p\mid m+v\)，有 \(J\equiv2M\bmod p\)。于是 \(M,J,M-J,M+J\) 全是 \(p\) 单位。圆分因子 \(F=\Phi_N(M,J)\) 为奇数，与 \((M^N-J^N)/F=M^{N/p}-J^{N/p}\) 互素。后者的任一共有素必整除 \(p\)，因为在该素处 \(F\) 约化为 \(pJ^{N-N/p}\)；而在 \(p\) 处 \(M/J\not\equiv1\)，所以也没有公因子。因此 \(F\) 是完整的整数 \(p^t\) 次幂。

在第 \(t\) 层圆分域对 \(F\) 使用四端点引理，取幂深同为 \(t\)。野相位是 \(-2J/(M-J)=4\bmod p\)，与四个端点上的 \(0,1,2\) 全异。每颗 \(\ell\mid MJ(M^2-J^2)\) 都有 \(b_p(\ell)\ge2t\)；二、三必在其中。特别 \(M,J-M\) 都是模 \(p^{2t}\) 的 \((p-1)\) 次单位根，并且它们模 \(p\) 相等。单根提升唯一，故 \(J\equiv2M\bmod p^{2t}\)。升至 \(N\) 次幂得 \((m-v)/m\equiv2^N\bmod p^{3t}\)，即 (21)。最后 \((N-1)/(p-1)\) 与 \(p\) 互素，故 \(v_p(2^N-2)=b_p(2)\)。此处 \(v_p(m+v)=h-1\) 直接由 \(x=-p(m+v)/(2n)\) 为野单位得到。[高层四端点引理，式 (2)](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

特别地，凡 \(3^{p-1}\not\equiv1\bmod p^2\)，任意奇 \(c\) 原点都强制 \(U\) 的**奇素支撑**中有一项的重数不是 \(p\) 的倍数。这颗素异于 \(p\)，因为 \(m,v,m-v\) 都是野单位。若另有 \(3\mid c\)，则 \(m\equiv-v\not\equiv0\bmod3\)，此素也异于 3。当 \(3\nmid c\) 时，侧坐标亦为三进单位（因 \(3\mid ab\) 将违反上述底三不等式）；此时三个坐标模三相等，\(3\mid m-v\)。在 \(p=1093,3511\) 有 \(Q_p(3)=312,7\)，判据均适用。[实际整数读数](verify_second_case_positive_complementary_norm.py)

**偶 \(c\)。** 若 \(U\in\mathbf Q^{\times N}\)，写 \(m=M^N,\ v=J^N,\ (m-v)/2=K^N\)，使用带符号的整数根。这些根存在当且仅当 \(U\) 为所述幂，因 \(m,v,H_-\) 互素且均奇。此时
\[
 h\ge3t+1,\quad
 r\mid R\ \Longrightarrow\ r\equiv1\bmod p^{t+2},\quad
 q\mid D\ \Longrightarrow\ q\equiv1\bmod p^{t+1}.                 \tag{22}
\]
\(\Phi_N(M,J)\) 是 \(M^N-J^N=2K^N\) 的奇因子。由 \(J\equiv-M\bmod p\)，同上它与余下的因子互素，是 \(p^t\) 次幂。四端点野相位为一，故整除 \(MJ\) 的每颗素 \(\ell\) 满足 \(b_p(\ell)\ge2t\)。由 \(M\) 与 \(-J\) 的 Teichmüller 提升相同得 \(v_p(M+J)\ge2t\)，从而 \(h-1=v_p(M^N+J^N)\ge3t\)。在 \(r\mid R\) 上 \(-v/m\) 的阶恰为 \(p^2\)，这是因为其 \(p\) 次幂为 \(-b/a\)，后者的阶恰为 \(p\)。在 \(q\mid D\) 上其阶恰为 \(p\)。在两处它都是 \((-J/M)^N\)，给出 (22) 后两项。

若偶 \(c\) 的 \(\Delta\) 还是 \(p\) 次幂，则同时有
\[
                         b_p(2)\ge t+2.                              \tag{23}
\]
确实，(22) 逐素给 \(D,D_0\equiv1\bmod p^{t+1}\)。代入 (6)，得 \(2^{p-1}\equiv1\bmod p^{\min(p-1,2h-1,t+2)}\)。由 (22)，\(2h-1\ge t+2\)；又 \(2^{p-1}-1<p^{p-1}\)，故 \(b_p(2)<p-1\)，由此得到 (23)。这把 (20) 提高到了任意整数幂深。

**一次实际下降的像。** 若奇 \(c\) 的原点实现了中央下降，新点 \(X,-2D,c_1\) 唯一的偶侧坐标只含一个因子二。将新点重新排列为 \(a_1\) 偶、\(b_1,c_1\) 奇，由 \(b_1^p+c_1^p=-a_1^p\) 得 \(v_2(b_1+c_1)=p\)，所以新侧根 \(v_1^p=b_1+c_1\) 恰有 \(v_2(v_1)=1\)。新 \(m_1,m_1-v_1\) 为奇，故 \(v_2(U_1)=3\)，对全部 \(p\ge5\) 排除 \(U_1\) 为 \(p\) 次幂。特别地，奇 \(c\) 且 \(U\) 为幂的点不能是这种下降的像。初始点是否存在及其能否产生下降，仍取决于原点的两件整数能否同时开根。[下降充要条件 (9) 与重数传播](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

