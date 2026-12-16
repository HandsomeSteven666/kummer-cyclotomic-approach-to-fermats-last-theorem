# 二的非剩余如何迫使另一符号的原始圆分因子非幂

取素数 \(p\ge5\)，令 \(A,B\) 为非零互素整数，奇偶不同且 \(A\ne\pm B\)。写 \(t=B/A\)。对 \(\epsilon=\pm1\) 令
\[
  C_\epsilon=\Phi_p(A,\epsilon B),\quad
  P_\epsilon=C_\epsilon/p^{v_p(C_\epsilon)},\quad
  D_\epsilon=\min_{\ell\mid P_\epsilon}v_p(v_\ell P_\epsilon).
\]
\(\Phi_p(X,Y)=(X^p-Y^p)/(X-Y)\)。对 \(\ell\nmid AB\)，\(\ell\mid P_\epsilon\) 恰意味着 \(\epsilon t\) 在 \(\mathbf F_\ell^\times\) 的阶为 \(p\)，其重数是 \(v_\ell(A^p-(\epsilon B)^p)\)。圆分值为正且大于 \(p\)：对最大绝对值 \(H\ge2\)，两项同号时可用正项和，异号时下界为 \(H^{p-1}/2>p\)。\(v_p(C_\epsilon)\) 为零或一，故两个最小值都有指标。下文的费马应用满足奇偶条件，因为三个互素坐标中恰有一个偶数。

## 1. 从一颗已知素转到另一整数的原始素【本稿推导】

若存在 \(\ell\mid P_+\) 使二不是模 \(\ell\) 的 \(p\) 次幂，则 \(D_-=0\)。交换正负号也成立。因此可在 \(\Phi_p(A,-B)\) 中指出存在一颗素 \(r\ne p\)，使
\[
       \operatorname{ord}_r(-B/A)=p,\qquad
       p\nmid v_r(A^p+B^p).                                         \tag{1}
\]
这颗 \(r\) 不整除 \(2pAB(A^p-B^p)(A+B)\)。在费马应用中它还与第三个原坐标互素。

取 \(K=\mathbf Q(\zeta_p)\)，在 \(K^\times/K^{\times p}\) 写
\[
       G(t)=\prod_{j=0}^{p-1}(1+\zeta_p^j t)^j.
\]
群环重排给 \(\sigma_a[G(t)]=a^{-1}[G(t)]\)。\(K\) 唯一野素的赋值故为零模 \(p\)。在 \(t\) 的极点，每个因子的赋值都等于 \(v(t)\)，指数和 \(p(p-1)/2\) 是 \(p\) 的倍数。在其余非野素，如果某个 \(j\ne0\) 项有正赋值，则必整除 \(P_-\)，且该赋值是 \(A^p+B^p\) 在该处的完整重数。\(K/\mathbf Q\) 在此不分歧，各根的剩余互异。若 \(D_-\ge1\)，则 \(G(t)\) 的所有赋值都是 \(p\) 的倍数。权 \(\omega^{-1}\) 的这类数全是 \(p\) 次幂：该权的普通单位分量为零（奇权单位只来自权 \(\omega\) 的单位根），普通类群分量为零来自 Herbrand 的必要方向及 \(B_2=1/6\)。先将主理想的赋值除以 \(p\) 再取理想类，所得伪单位正合列给出结论。这里对不规则指标数没有附加限制。[权负一的赋值引理](FERMAT_WEIGHT_MINUS_ONE_AND_SPLITTING_AT_ALL_NONZERO_PHASE_PRIMES.md) · [Herbrand 原文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)

在 \(\ell\mid P_+\) 选定上素，以 \(\bar\zeta\) 定标，令 \(\bar t=\bar\zeta^b,\ b\not\equiv0\bmod p\)。所有 \(1+\zeta^j t\) 均为当地单位。循环移标及 \(\prod_j(1+\zeta^j)=2\) 给
\[
         [G(t)]_\ell=[G(1)]_\ell-b[2]_\ell=-b[2]_\ell .              \tag{2}
\]
这里用加法写幂类。为证最后一式，把 \(j,-j\) 配对；两因子的比为 \(\zeta^j\)，故 \(G(1)\) 的幂类是 \(\zeta^{\sum_{j=1}^{(p-1)/2}j^2}\) 的类。平方和为 \(p(p^2-1)/24\)，被 \(p\) 整除。若二在该处非幂，(2) 遂与 \(D_-\ge1\) 不相容。将 \(t\) 换为 \(-t\) 得反向。

## 2. 每一轴的两种重数不能同时过深【本稿推导】

写 \(s_2=v_p(2^{p-1}-1)\)。对给定一侧，下面的“两处指数不同”有确切含义。设 \(p\nmid A-\epsilon B\)，定义
\[
  h_p=-2\epsilon B/(A-\epsilon B)\bmod p,\qquad
  h_2=\begin{cases}0,&2\mid B,\\2,&2\mid A.\end{cases}
\]
若 \(h_2\ne h_p\)，则对任意 \(D_\epsilon\ge1\) 已有 \(s_2\ge D_\epsilon+1\)。再若 \(D_{-\epsilon}\ge1\)，则
\[
                         s_2\ge D_\epsilon+2.                        \tag{3}
\]
确实，对 \(Y_j=(A-\zeta^j\epsilon B)/(A-\zeta^{-j}\epsilon B)\) 用权 \(\omega\) 投影模 \(p^{D_\epsilon}\)，得 \(Z=\zeta^{h_p}y^{p^{D_\epsilon}}\)。权一的类群消失及奇权单位的描述给出存在性，模 \((\zeta-1)^2\) 的一次项给 \(h_p\)，当 \(p\mid A\) 或 \(p\mid B\) 时这一展开同样有效，因为 \(p\nmid A-\epsilon B\)。\(y\) 的非零赋值全在 \(P_\epsilon\) 上。由奇偶性，每个二上素都有 \(Z\bmod 2=\zeta^{h_2}\)。故在其剩余域 \(\mathbf F_{2^f}\)，\(f=\operatorname{ord}_p2\)，\(\bar y^{p^{D_\epsilon}}\) 的阶为 \(p\)。提升指数得 \(s_2\ge D_\epsilon+1\)，从而二在 \(\mathbf Q_p\) 有 \(p\) 次根。

若对侧的 \(D_{-\epsilon}\ge1\)，(2) 又使二在 \(P_\epsilon\) 上每处都是当地 \(p\) 次幂。在 \(K\) 上对 \((y,2)_p\) 用 Hilbert 乘积公式：只有二上素还有贡献；它们的驯符号均为 \(\zeta^{\pm(h_2-h_p)(2^f-1)/p^{D_\epsilon+1}}\)。共同符号由互反约定决定，二的每个上素均不分歧且赋值为一，上素数目 \((p-1)/f\) 素于 \(p\)。故每项为一并得到 (3)。这段驯符号计算允许剩余特征二，因为所用剩余符号的阶是奇素数 \(p\)。[权一投影与逐素乘积公式，§§1–2](FERMAT_THE_THIRD_DIGIT_FOR_THREE_AND_THE_COMMON_PRIME.md)

## 3. 费马原点上的分支排除【本稿推导】

对本原点 \(i^p+j^p+l^p=0\) 取 \(A=i^2,\ B=jl\)。这时
\[
             A^p-B^p=V,\qquad A^p+B^p=W_i=2i^{2p}-V .
\]
在第一情形 \(p\nmid ijl\) 且 \(p\nmid V\)；后一条使用已有小阶排除。在 \(\epsilon=+1\) 一侧，\(h_p\) 与零、二均不同。因此**每一个坐标**均满足
\[
          D_+\le s_2-2\quad\hbox{或}\quad D_-=0.                    \tag{4}
\]
这里使用第一情形的 Wieferich 必要条件 \(s_2\ge2\)，故 \(D_+=0\) 时亦包括在式内。若 \(p\nmid W_i\)，还可互换两侧得到 \(D_-\le s_2-2\) 或 \(D_+=0\)。尤其 \(s_2=2\) 时，每一轴都有一颗重数非 \(p\) 倍的原始素，来自 \(A^p-B^p\) 或 \(A^p+B^p\)；若该轴的前一侧重数全为 \(p\) 倍，则必能在后一侧的原始圆分因子找到它。在后一侧 \(r\mid W_i\) 时 \(r\nmid ijlV\)，因为 \(A,B\) 互素且两个幂和、幂差均为奇数。[第一情形野素的小阶排除及文献范围](FIRST_CASE_CYCLIC_CUBIC_UNITS.md)

第二情形若二与 \(p\) 整除不同的坐标，取这两个坐标任一个为 \(i\)。则 \(p\mid AB,\ p\nmid A\pm B\)，在两种符号上 \(h_p\) 都是与 \(h_2\) 不同的零或二。若 \(s_2=1\)，两份 \(P_\epsilon\) 分别都有重数非 \(p\) 倍的原始素。对任意 \(s_2\)，两边同时有 \(D_\pm\ge1\) 时有 \(\max(D_+,D_-)\le s_2-2\)，涵盖 \(s_2=2\) 时的同时非幂排除。二与 \(p\) 同属一坐标时，两处指数相同，本论证不提供 (3)。

还有不需要 \(s_2\) 或两处指数的结论。在任一非零相位素 \(\ell\mid V\) 上，三个 \(t_i=a_ja_l/a_i^2\) 的剩余是 \(\zeta^{b_i}\)，且至少两个 \(b_i\ne0\)：其和为零，同时为零会迫使三个坐标相位相同，因为 \(3\ne0\bmod p\)。若二在此素非幂，(1) 就在至少两个**不同的** \(W_i\) 的原始因子中分别给出真素。它们互异，因为 \(W_i+W_j=-2i^pj^p\) 且各自与全部坐标互素。这直接适用于已从反例推出二、三剩余字符秩二的临界分支。所获外部素保持 \(-a_ja_l/a_i^2\) 的精确阶 \(p\)，还未由它们得到原 \(V\) 上相反的重数结论。[两处独立读数](FERMAT_INDEPENDENT_FROBENIUS_READINGS_AT_THE_CRITICAL_PRIMES_OF_V.md) · [两种情形的另一已证配置，§4](FERMAT_THE_THREE_POWER_DIFFERENCES_AND_THE_THREE_MIDPOINT_SUMS_AT_V.md)

## 4. 在指定导子域中检测外部素【本稿推导】

给定 \(\ell\equiv1\bmod p\) 及 \(K\) 的一颗 \(\mathfrak l\mid\ell\)。有唯一的 Kummer 幂类 \([\beta_{\mathfrak l}]\in K^\times/K^{\times p}\) 满足下列三条：权为 \(\omega^2\)，在 \(p\) 的完成中为零，除子模 \(p\) 等于 \(e_{\omega^2}[\mathfrak l]\)。其中在 \(\sigma_a\mathfrak l\) 的指定赋值为 \(a^{-2}/(p-1)\bmod p\)。其根域只在 \(\ell\) 上分歧，在 \(p\) 完全分裂；域由 \(p,\ell\) 确定，选取 \(\mathfrak l\) 定标其字符。

先证存在性。普通类群的 \(\omega^2\) 分量模 \(p\) 为零，否则其阶 \(p\) 商给出不分歧循环扩张，Kummer 根类在反射权 \(\omega^{-1}\)，且所有赋值均被 \(p\) 整除，违背 §1 的伪单位消失。故指定除子在普通类群模 \(p\) 为零，可以用主除子实现模 \(p\) 的指定赋值，再投影其生成元到 \(\omega^2\)。最后可用一个全局单位校正野处。取 \(\zeta^{1/2}\in\mu_p\) 并对 \(u=(\zeta^{1/2}+\zeta^{-1/2})^{p-1}\) 取 \(\omega^2\) 投影。\(1+\zeta\) 为单位，令 \(\pi=\zeta-1\)，展开得 \(u\equiv1+(p-1)\pi^2/8\bmod\pi^3\)，其二阶项在投影后仍非零。当地 \(\omega^2\) 幂类恰为一维：主单位分解为 \(\mu_p U_2\)，对数将 \(U_2^p\) 同构到 \(\pi^{p+1}\mathcal O\)；从第 2 到第 \(p\) 层，只有第 2 层的字符是 \(\omega^2\)。赋值和剩余单位均无额外贡献。故用该单位的适当整次幂即得所需的 \(\beta_{\mathfrak l}\)。两种选择之差若非平凡，会给一个处处不分歧的扩张，Galois 权 \(\omega^{-1}\)，与 §1 所引的普通类群消失矛盾。这证明唯一性。

对 \(r\equiv1\bmod p,\ r\ne\ell\)，选 \(\mathfrak r\mid r\)，用 \(\psi_{\mathfrak r}\) 表示相对于 \(\zeta\) 的 \(p\) 次剩余对数。对于 \(\beta_{\mathfrak l}\)，它等于该不分歧 Kummer 扩张在 \(\mathfrak r\) 的算术 Frobenius 对数；若所选代表的赋值非零，可去掉素元的 \(p\) 倍幂后读取。设 \(\ell\mid A^p-B^p,\ \ell\nmid2pAB\)，在 \(\mathfrak l\) 写 \(t=\zeta^{b_\ell}\bmod\mathfrak l\)，允许 \(b_\ell=0\)。对所有 \(r\mid P_-\)，写 \(-t=\zeta^{b_r}\bmod\mathfrak r\)。有准确等式
\[
 (p-1)\sum_{r\mid P_-} b_r\,v_r(P_-)\,\psi_{\mathfrak r}(\beta_{\mathfrak l})
              =b_\ell\,\psi_{\mathfrak l}(2)\qquad\text{于 }\mathbf F_p .   \tag{5}
\]
因为 \(A,B\) 不同奇偶，两个符号的支撑在此不重合。在 \(K\) 上对 \(G(t),\beta_{\mathfrak l}\) 使用全局 Hilbert 乘积公式。驯处以共同符号写作 \(v(\beta)\psi(G_{\rm unit})-v(G)\psi(\beta_{\rm unit})\)。在 \(\ell\) 上，\(\psi_{\sigma_a\mathfrak l}(G)=a^2\psi_{\mathfrak l}(G)\)，与 \(a^{-2}/(p-1)\) 相乘后各项求和正是 (2)。在 \(r\mid P_-\) 上 \(v_{\mathfrak r}(G)=-b_r v_r(P_-)\bmod p\)，其共轭赋值乘 \(a\)，而 \(\psi_{\sigma_a\mathfrak r}(\beta)=a^{-1}\psi_{\mathfrak r}(\beta)\)，故同一有理素的 \(p-1\) 项相同。野处已在构造中消掉，其余各处的两个赋值均为零模 \(p\)。这给 (5)，同时说明左侧不依各 \(\mathfrak r\) 的选择。

特别，(1) 的外部素可以选到使 \(\mathfrak r\) 在这个**由输入 \(\ell\) 指定的循环域**中惰性。当两颗不同相位方向的 \(\ell_1,\ell_2\mid V\) 都检测到二非幂时，还有两颗来自不同 \(W_i\) 的原始素，在这两座导子域中的 Frobenius 行线性独立。确实对每个 \(i\) 将 (5) 在两颗输入素上并列；右端的两行是原相位经 \(b_i=h_j+h_l-2h_i\) 作用后，按行乘以非零的二字符。此映射在共同平移的二维相位商上单射，故右端三列张成二维。对两个独立列展开行列式，得到两颗具有所称独立性的实际外部素，且其重数均非 \(p\) 倍。两座导子域因不同素上的非零赋值而独立。若只有一颗输入素读到二非幂，(5) 只给一座域中的惰性。

## 5. 把二、三的两个独立字符同时转到同一对整数【本稿推导】

对素数 \(s\ne p,\ p\nmid s-1\)，将上文的 \(1+X\) 换为 \(\Phi_s(X)=1+X+\cdots+X^{s-1}\)，并置
\[
    G_s(t)=\prod_{j=0}^{p-1}\Phi_s(\zeta^j t)^j,\qquad
    L_s=\Phi_{sp}(A,B)/p^{v_p(\Phi_{sp}(A,B))}.
\]
这里齐次 \(\Phi_{sp}\) 使用同一对整数 \(A,B\)。若 \(r\mid L_s\)，则 \(t\bmod r\) 的阶恰为 \(sp\)。确实特征 \(s\) 时 \(\Phi_{sp}\bmod s=\Phi_p^{s-1}\)，而 \(\mathbf F_s^\times\) 没有阶 \(p\) 的元；特征 \(p\) 已除去；其它特征的圆分根按阶区分。故 \(r\equiv1\bmod sp\)。在 \(\mathfrak r\mid r\) 唯一地写 \(\bar t=\nu_r\bar\zeta^{b_r}\)，\(\nu_r\) 为本原 \(s\) 次根，\(b_r\ne0\)。对 §4 相同的 \(\ell,\mathfrak l,b_\ell\) 有
\[
  (p-1)\sum_{r\mid L_s} b_r\,v_r(L_s)\,\psi_{\mathfrak r}(\beta_{\mathfrak l})
                 =b_\ell\,\psi_{\mathfrak l}(s)\quad\text{于 }\mathbf F_p . \tag{6}
\]
输入 \(\ell\equiv1\bmod p\) 保证 \(\ell\ne s\)。证明只须核查 (5) 中改变的两处。第一，\(\prod_j\Phi_s(\zeta^j X)=\Phi_s(X^p)\)，因为升 \(p\) 次幂置换全部本原 \(s\) 次根；在 \(X=1\) 右边为 \(s\)。配对 \(j,-j\) 时的比为 \(\zeta^{j(s-1)}\)，平方和仍消去，所以 \(G_s(1)\in K^{\times p}\)。在输入素处的剩余类变为 \(-b_\ell[s]\)。第二，非野正赋值项 \(j\ne0\) 正好满足 \(\zeta^j t\equiv\nu_r\)，即 \(j=-b_r\)，它独自承受完整重数；其余有贡献的可能极点的赋值为 \((s-1)v(t)\sum_j j\)，被 \(p\) 整除。代入同一个 \(\beta_{\mathfrak l}\) 的互反式即得 (6)。

回到原费马点。设 \(\ell_1,\ell_2\mid V\) 是两颗非零相位素，且 \((\psi_{\mathfrak l_k}(s))_{k=1,2;\ s=2,3}\) 可逆。每颗输入素最多使一个轴的 \(b_{\ell_k,i}=0\)，所以可固定**同一个坐标 \(i\)**，使两行的这一项都非零。对 \(A=i^2,B=jl\)，用 \(s=2,3\) 两次 (6)。右侧矩阵行列式非零。在左侧展开两列的行列式，得到两颗不同的实际素
\[
\begin{split}
 &r_2\mid\Phi_{2p}(i^2,jl),\quad r_3\mid\Phi_{3p}(i^2,jl),\qquad
   \operatorname{ord}_{r_s}(jl/i^2)=sp,\\
 &p\nmid v_{r_s}\bigl(\Phi_{sp}(i^2,jl)\bigr),\qquad
   \det\bigl(\psi_{\mathfrak r_s}(\beta_{\mathfrak l_k})\bigr)_{k=1,2;\ s=2,3}\ne0 .
                                                                        \tag{7}
\end{split}
\]
这两颗素避开 \(6pijlV\)：在 \(V\) 上 \(t^p=1\)，与 \(t\) 的阶 \(sp\) 矛盾。两者在由同一 \(\ell_1,\ell_2\) 决定的域中给出独立 Frobenius。原独立性仅假设二、三合计两列满秩；二本身可以只在一颗输入素上非幂。相应地，若通过别的全局关系证明这两个指定原始因子上所有非 \(p\) 倍重数素的 Frobenius 列具有共同的一维像，便排除此分支。固定导子域中独立素的存在本身与类域论相容。

也可以让 \(s\) 变化以确定哪些外部字符实际出现。固定 \(A,B,p\)，设 \(d\) 是 \(P_+\) 的不同素因子个数，将它们全部标记为 \(\mathfrak l_1,\ldots,\mathfrak l_d\)。对每个 \(k\)，\(b_{\ell_k}\ne0\)。由中国剩余定理及圆分域的 Chebotarev 密度定理，在 \(s\not\equiv1\bmod p\) 的素中可任意指定 \((\psi_{\mathfrak l_k}(s))_k\)。因此在全部有理素中，有一个自然密度为 \((p-2)(1-p^{-d})/(p-1)\) 的显式素数集，其中每个 \(s\) 都使 \(L_s\) 有重数非 \(p\) 倍的素，且它在这座固定导子合成域中的 Frobenius 非零。这里所计的子集由有限多个互素模数上的剩余类明确给出；其它 \(s\) 也可能满足结论。更一般，选取 \(d\) 个不同 \(s\) 分别给标准基，(6) 的行列式展开保证从这 \(d\) 份 \(L_s\) 各选一颗低重数素，合计给整个 \(d\) 维导子群的一组基。每次可以避开任何先前指定的有限素集，因为被选素上 \(t\) 的阶是 \(sp\)。这条结论对固定的整数 \(A,B\) 本身成立，不需要假设费马反例。[Dirichlet 素数定理的圆分域表述](https://kskedlaya.org/cft/sec_zeta.html)

## 6. 外部两素在同一个普通类群中给独立类【本稿推导】

仍取 (7) 选中的轴，记 \(T=t^p\)。取下列明确的有理数和数域：
\[
 H(T)=1-\frac{\Phi_2(T)\Phi_3(T)}6
     =\frac{(1-T)(T^2+3T+5)}6,\qquad
 M_n=K\big(H(T)^{1/p^n}\big).
\]
若 \(n>\max_{k=1,2}v_p(v_{\ell_k}V)\)，则
\[
 \mathrm{Cl}(M_n)/\langle[\mathfrak P]:\mathfrak P\mid p\rangle
                          \twoheadrightarrow C_p^2 .                  \tag{8}
\]
式 (7) 的 \(r_2,r_3\) 各有一颗绝对剩余次数一的素理想，在 (8) 的像构成一组基。特别，两件指定理想之间的主理想关系即使允许乘入野素理想，也必须两个指数都被 \(p\) 整除。

由于 \(A,B\) 奇偶不同，\(v_2(t)\ne0\)。若 \(v_2(t)>0\)，则 \(v_2(H)=-1\)；若 \(v_2(t)<0\)，则 \(v_2(H)=3p\,v_2(t)-1\)。二在 \(K\) 不分歧，故每层根式的次数确为 \(p^n\)。在 \(\ell_k\) 上 \(T\equiv1\)，系数 \((T^2+3T+5)/6\) 是单位，故 \(v_{\ell_k}H=v_{\ell_k}V\)。每个当地分支的分歧指数都被 \(p\) 整除。因此 §4 的两个导子扩张在 \(M_n\) 上普通不分歧：在最大不分歧局部域上，次数 \(p\) 的温和全分歧扩张唯一；其它有限处原已不分歧，野处甚至完全分裂。在 \(r_s\) 上 \(T\) 有精确阶 \(s\)，故 \(H\equiv1\bmod r_s\)。当地二项式有约化为一的简单根，给出 \(M_n\) 在指定 \(\mathfrak r_s\) 上的一个一次分支。其 Frobenius 向量完整保留 (7) 的相应列。两个独立向量证明合成域在基变换后仍有完整的 \(C_p^2\) 群，类域论遂给 (8)。

同一层还具有严格的整体恒等式
\[
       N_{M_n/K}\bigl(1-H(T)^{1/p^n}\bigr)
                   =\Phi_2(T)\Phi_3(T)/6 .                            \tag{9}
\]
在 \(r_s\) 上，原像在根约化为一的那一支的赋值恰为 \(v_{r_s}(\Phi_{sp}(A,B))\)，其它分支赋值为零。这由 (9) 和导数是单位给出。该范数是两个**完整**圆分值的乘积，约化为一的分支也出现在每个共轭标记上。(9) 尚未在 (8) 中单独给两件指定素理想之间的关系。由 (8) 走向矛盾需要原点进一步限制其它素与标记的贡献。

例如 \(p=5,\ A=1,\ B=64\)，输入素 \(31,11\) 分别取 \(\bar\zeta=2,-2\)。二、三的读数矩阵为 \(\left(\begin{smallmatrix}1&4\\2&1\end{smallmatrix}\right)\bmod5\)。可取 \(r_2=41,\ r_3=631\)；两处的阶分别为十、十五，按 (7) 所得行列式非零。此例检查互反公式，用的是两个实际整数 \(A,B\)，没有给它们附加费马点的来源。[逐标记的有限域检验，含显式构造的导子元素](verify_two_normalizations_and_opposite_primitive_primes.py)
