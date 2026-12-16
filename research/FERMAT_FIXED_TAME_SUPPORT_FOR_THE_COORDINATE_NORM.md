# 原坐标比在给定温和支撑中能达到的最高范数层

沿用[权三固定塔，式 (11)、(13)、(19)](FERMAT_CYCLIC_LIFTS_OF_THE_THIRD_OBSTRUCTION.md) 的记号。令 \(x=a/b,\ h=H+N_3,\ W_1=K(\sqrt[p]{C_2})\)，设 \(x\) 为 \(W_1/K\) 的范数。这在二次权标量为中央坐标单位向量时已得到。所有提升均指含 \(W_1\)、对 \(\Delta\) 稳定且在 \(K\) 上循环的 \(p^n\) 次域。对固定的有限温和有理素集 \(S\)，本稿给一个有限射线类群上的充要判定，并对 \(S\subset\operatorname{Supp}(abcV)\) 剔出两条侧边互反式中无贡献的导子。

## 1. 单个有限群上的最高层

令 \(e=p-1,\ B=h-1+\max(\{0\}\cup\{v_p(\ell^2-1):\ell\in S\})\)。前稿 (13)、(19) 给接受 \(x\) 的提升均有 \(n\le B\)，包括在 \(q\mid ab\) 上容许新增分歧的情形。令 \(\mathfrak p=(1-\zeta_p)\)，取
\[
 \mathfrak m=\mathfrak p^{\,eB+2}\prod_{\ell\in S}\ell\mathcal O_K,\quad
 G=e_3\bigl(\mathrm{Cl}_{\mathfrak m}(K)\{p\}/p^B\bigr),\quad
 M=G\big/\!\left\langle e_3\operatorname{rec}_Q(x):
                       Q\mid q,\ q\in S\cup\operatorname{Supp}(ab)\right\rangle .
                                                                    \tag{1}
\]
\(\operatorname{rec}_Q(x)\) 是把 \(x\in K_Q^\times\) 置于一处的局部 Artin 元。每个轨道只取一颗上素即可。由于 \(\mathbf Q_p^\times\) 被 \(\Delta\) 固定，唯一野素处的权三读数恒为零。\(W_1\) 给 \(G,M\) 上的同一非零模 \(p\) 字符 \(\bar\chi\)。该 \(S\) 中最高的实际范数层为
\[
          n_S(x)=\min\{d\ge1:\bar\chi(M[p^d])\ne0\}.                 \tag{2}
\]
若不作首层范数假设且字符不能经 \(M\) 下降，最高层为零。

证明 (1) 的精度时，局部对数给 \(1+\mathfrak p^{eB+2}=(1+\mathfrak p^2)^{p^B}\)（等式指在完成中），所以所有指数至多 \(p^B\) 的野素字符已被纳入。温和 \(p\) 字符只需模素理想的一次方。其余素若不除 \(x\) 便无条件，故 Hasse 循环范数定理把全部提升中的肯定范数恰化为 \(\bar\chi\) 到 \(\mathbf Z/p^n\) 在 \(M\) 上的提升。在 \(M=\bigoplus_i\mathbf Z/p^{d_i}\) 的任一 Smith 分解中，非零的模 \(p\) 生成元值能提到模 \(p^n\) 当且仅当 \(d_i\ge n\)，零值可取零提升。右侧即所有带非零读值的 \(d_i\) 的最小值，得到 (2)。互素次数下降及外平方计算与前稿相同，故 \(n_S(x)\) 也适用于相应实下降和含 \(T'\) 的实合成层。[当地互反与射线类群，Milne 第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

(1) 可用普通理想计算。在 \(Q\nmid\mathfrak m\) 的一行只需 \(v_Q(x)[Q]\)。在 \(Q\mid\mathfrak m,\ Q\nmid p\) 的一行，取 \(z\in K^\times\) 使 \(z/x\equiv1\bmod Q\) 于 \(K_Q\)，在模数的其余素处令 \(z\) 落在相应模数的主单位中。则 \(\operatorname{rec}_Q(x)\) 是 \((z)\) 的模数外部分对应射线类的负值，由主元互反可见。\(Q\mid p\) 的行已知为零。这样输入为原三坐标、素分解、有限模数和 \(W_1\) 在素理想上的圆分乘积剩余符号。

## 2. 在原支撑中，哪些素能够抵消野素的读值

置 \(A=b+\zeta c,\ D=a+\zeta c\)。对任一肯定提升的字符 \(\chi:\operatorname{Gal}(\bar K/K)\to \mathbf Z/p^n\)，令 \(p^{d_p}\) 为其在 \(\mathfrak p\) 的惯性像之阶，故 \(0\le d_p\le n\)。若 \(p\nmid\operatorname{num}B_{p-3}\)，首层 \(W_1\) 已在 \(\mathfrak p\) 分歧，循环性使 \(d_p=n\)。以下用到的两处野素 Artin 像的阶分别为
\[
          |\langle\chi_{\mathfrak p}(A)\rangle|=p^{(d_p-H)_+},
    \qquad |\langle\chi_{\mathfrak p}(AD)\rangle|=p^{(d_p-2H)_+}.     \tag{3}
\]
这由 \(\omega^3\) 局部对数格秩一以及两侧对数除以其本原格生成元后赋值恰为 \(H,2H\) 得出；有理因子在该唯一地方无权三像。两侧素理想无须与新导子互素，下面直接用主元逐处互反。[野素对数的精确首项，式 (11)](FERMAT_CYCLIC_LIFTS_OF_THE_THIRD_OBSTRUCTION.md)

令 \(S\subseteq\operatorname{Supp}(abcV)\setminus\{p\}\)，\(C_a,C_b\) 是两侧非线性余因子。如下定义两组能够贡献的素：
\[
\begin{aligned}
 S_A &= S\cap\bigl(\operatorname{Supp}(C_a)\cup\operatorname{Supp}(V)\bigr),\\
 S_{AD} &= S\cap\left(\operatorname{Supp}(C_aC_b)\ \cup\
                  \{\ell\mid V:\ ab/c^2\not\equiv1\bmod\ell\}\right).
\end{aligned}
\]
对 \(\ell\in S_A\) 定义 \(\eta_\ell=v_p(\ell^2-1)\)。若 \(\ell\mid V,\ \ell=1\bmod p\)，且 \(a/b\bmod\ell\) 的阶为 \(3p\)（非零的差相位 \(u-v\)），将 \(\eta_\ell\) 再减一。则
\[
 \boxed{\quad d_p\le H+\max_{\ell\in S_A}\eta_\ell,\qquad
             d_p\le 2H+\max_{\ell\in S_{AD}}\eta_\ell .\quad}         \tag{4}
\]
第二个最大值沿用相同的 \(\eta_\ell\) 定义（包括 \(C_b\) 的素）；两处空最大值为零。对 \(p\nmid\operatorname{num}B_{p-3}\) 可在 (4) 直接置 \(d_p=n\)。

先看每个素的贡献。若 \(q\mid c\)，各共轭的 \(A,D\) 分别约化为有理单位 \(b,a\)，其在全体 \(Q\mid q\) 的局部字符和为零：\(\Delta\) 作用使该和投影到纯权三，有理常数在这一投影为零。主单位也被温和字符杀掉。若 \(q\mid a\) 且 \(q\mid b+c\)，则 \(q\nmid C_a\)，\(A\) 约化为 \(b(1-\zeta)\)，\(D\) 约化为 \(c\zeta\)。由于 \((1-\zeta)/(1-\zeta^{-1})=-\zeta\)，\(1-\zeta\) 的奇投影仅可能落在单位根的权一。故两项的轨道贡献都为零。对 \(q\mid b,\ q\mid a+c\) 对称。特别整个线性支撑 \(\operatorname{Supp}(c(a+c)(b+c))\) 在 (3) 两行都不贡献。若 \(q\mid C_b\)，\(A\) 约化为 \(c\zeta\)，因此它在 (3) 第一行仍无贡献。

若 \(\ell\mid V\) 且 \(ab/c^2\equiv1\bmod\ell\)，在其剩余域写 \(T=\zeta\bmod Q\)，得 \(AD/c^2=1+(a+b)T/c+T^2\)。这是与倒数多项式相等的二次式。商 \(AD/\overline{AD}\bmod Q=T^2\) 仅为单位根，而奇权三投影为零。两因子均为单位，因为其非野素的支撑分别包含在互素于 \(V\) 的坐标 \(a,b\) 中。特别所有零相位素都从第二行删除。若 \(ab/c^2\ne1\bmod\ell\)，由 \(V=c^{2p}-(ab)^p\) 知其阶为 \(p\)，所以 \(\ell=1\bmod p\)。可见 \(S_{AD}\) 每颗素都在 \(K\) 完全分裂。

其余素的轨道贡献是相应惯性的元素。在支撑 \(C_aC_b\) 上，可能出现的 \(A\) 或 \(D\) 非零赋值只在一支，且为 \(p v_q(a)\) 或 \(p v_q(b)\)。在这支可以乘 \(x^{\pm p}\) 消去赋值，因 \(\chi_Q(x)=0\)，局部 Artin 值保持不变。其余分支本身是单位。故未分歧素的轨道和为零，即使该素实际整除主元也成立。在 \(\ell\mid V\) 主元均为单位。纯权三温和惯性阶至多 \(p^{v_p(\ell^2-1)}\)，见前稿 (16) 必要性。若 \(x\) 在 \(\ell\) 的单位剩余有 \(p\) 阶部分，\(\chi_Q(x)=0\) 强迫剩余单位群的唯一阶 \(p\) 子群映为零，所以相应惯性阶至多 \(p^{v_p(\ell-1)-1}\)。整体互反将 (3) 的野素值表为余下轨道贡献的负和，在循环群里所需阶至多是这些惯性阶之最大，得到 (4)。

例如在非 Wolstenholme 分支，只容许 \(c(a+c)(b+c)\) 的素分歧时，任何肯定提升均有 \(n\le H\)，不论这些坐标素的个数和 \(\ell^2-1\) 的 \(p\) 赋值多大。再容许 \(c^2-ab\) 的全部素，仍有 \(n\le2H\)。在完整 \(abcV\) 支撑内若 \(n>2H\)，必须在 \(S_{AD}\) 找到完全分裂的真实素，且 \(\eta_\ell\ge n-2H\)。在 \(H=3\) 时第一条界给线性支撑上的肯定层至多三级，第二条给更大支撑上至多六级。

在 Wolstenholme 分支，可从一个不含野素的有限模数再确定 (4) 中 \(n-d_p\) 的上界。令 \(d_S^0(x)\) 为 \(W_1\) 的肯定提升中在 \(p\) 仍不分歧者的最高层，若第一层已在 \(p\) 分歧则取零。不分歧分支可将 (1) 的模数改为 \(\prod_{\ell\in S}\ell\mathcal O_K\)，保留同样的局部范数商，以 (2) 的同一 Smith 公式求得 \(d_S^0(x)\)。对任一肯定提升 \(U\)，其野惯性不动域是次数 \(p^{n-d_p}\) 的初始层，仍接受 \(x\)，故
\[
 n_S(x)\le d_S^0(x)+
       \min\left(H+\max_{S_A}\eta_\ell,\ 2H+\max_{S_{AD}}\eta_\ell\right). \tag{5}
\]
因此野素已在第一层分裂时，(4) 丢失的层数可以在普通温和射线类群中单独检验。

## 3. 从固定底域的数反复开根所能提供的循环层

取任意对 \(\Delta\) 稳定的 \(U\subset K^\times\)，容许 \(U\) 包含原三坐标、全部圆分单位及固定支撑上的全部 \(S\)-单位。令
\[
        E=K(\mu_{p^\infty},u^{1/p^m}:u\in U,\ m\ge1),\qquad
        K_\infty=K(\mu_{p^\infty}).
\]
每个 \(K\) 上阿贝尔、对 \(\Delta\) 呈非平凡纯权的 pro-\(p\) 子扩张在 \(E\) 中的 Galois 群都被 \(p\) 杀掉。确实 \(P=\operatorname{Gal}(E/K_\infty)\) 由各根移位嵌入 \(\prod_U\mathbf Z_p(1)\)。取提升 \(g\) 在 \(\operatorname{Gal}(K_\infty/K)\) 上实现 \(1+p\)。各 \(u\) 属于 \(K\)，所以 \(g\tau g^{-1}=\tau^{1+p}\) 对每个 \(\tau\in P\) 成立，不论 \(g\) 如何选择给定的根。因此交换子群含 \(pP\)。阿贝尔化模掉 \(P\) 的像后只剩平凡权的圆分方向，而 \(P\) 的像被 \(p\) 杀掉。按 \(\Delta\) 投影即得结论。于是这类数的全部根的正规闭包在固定的权三塔中至多给出 \(W_1\)。要取得更高层，需要实质用到随底域改变的单位或其他非 Kummer 的构造。由某个非阿贝尔扩张取得范数时，对任一实际包含的循环商域可用范数传递；单凭扩张次数增长无法保证它含有所需的权三商。
