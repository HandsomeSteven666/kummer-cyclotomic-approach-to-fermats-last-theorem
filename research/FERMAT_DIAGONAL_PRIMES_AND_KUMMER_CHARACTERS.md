# 哪些辅助素允许费马点的两个坐标相等

在 \(p=16843\) 的第二情形，第 4 节的三个字符在 998 颗显式素上同时消失。对这些素组成的剩余矩阵求核，并验算核的对称平方，给出三个互素导子的素因子下界。[由同时分裂到实际导子，第 8 节](FERMAT_INDIVIDUAL_QUOTIENT_DIVISION_AND_FORCED_NEGATIVE_RESIDUE_PRIMES.md)

第 7 节的循环域现可放回含三个原字符的合成域。两个侧和均有全局范数原像，两个侧差在各自 \(E_D\) 中的范数性由有效素处的一个圆分单位和一项中心 Frobenius 和精确决定。[共同域与最高层](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md) · [逐素及全局判据](FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md)

在第二情形，\(a^2-c^2\) 与 \(b^2-c^2\) 的每个素因子分别在两座明确的有理阿贝尔域中完全分裂。若 \(v_p(c)=3\)，两域的次数均为 \(p^3\)，公共子域为 \(p^2\) 次。另在每个坐标侧得到一座循环 \(p^2\) 次域，使同侧的和与差都成为全局元素范数。第 7 节的逐素证明包括素数 2 和剩余次数一的素。

取 \(p\ge5\)，\(K=\mathbf Q(\zeta_p)\)，\(\beta=\sqrt[p]2>0\)，\(L=K(\beta)\)。在 \(\ell\not\equiv1\bmod p\) 处，2 在 \(\mathbf F_\ell\) 有唯一的 \(p\) 次根。当 \(a=b\) 且 \(abc\ne0\bmod\ell\) 时，第三坐标由它唯一确定。下文计算这样的对角点通过全部已知正则奇权与权一条件的素数密度。在已知原整数的一条边时，还可把不规则权一并纳入。两项结论分别适用于只给定指数和指定同一组整数的情形。

## 1. 在每个圆分同余类中分布的独立读数

写 \(\beta_j=1-\beta\zeta^j\)，\(M=\langle[\beta_j]:j\in\mathbf F_p\rangle\subset L^\times/L^{\times p}\)，\(d_p=\dim M\)。取 \(\sigma\beta=\zeta\beta,\ \sigma\zeta=\zeta\)，并在 \(\Delta=\operatorname{Gal}(L/\mathbf Q(\beta))\) 中用 \(\delta_h\zeta=\zeta^h\) 编号。令 \(b=[\beta_0],\ x=\sigma-1\)。这是一个以 \(b\) 为生成元的循环块，\(x^p=0\)，故 \(M\simeq\mathbf F_p[x]/x^{d_p}\)。已证的上下界为
\[
                        (p+1)/2\le d_p\le p-2.                        \tag{1}
\]
上界的两个关系是 \(\prod\beta_j=-1\) 及 \(\prod\beta_j^j\in L^{\times p}\)。下界的当地检验在 \(q=(2^{p-1}-1)/p\not\equiv0\bmod p\) 时来自 \((q+Z)\,2e^Z/(2e^Z-1)\) 的有限截断。若其次数小于 \((p-1)/2\)，微分方程 \(R^2+(q+Z)R'-(1+q+Z)R=0\bmod Z^{p-2}\) 将成为普通多项式恒等式，仅有 \(0,q+Z\) 两解，均不满足 \(R(0)=2q\)。非零高系数保证相应 \(x^k b\ne0\)。在 \(q=0\) 时改用 \(\log(2e^Z-1)\)，其导数的方程 \(y'=y-y^2\) 给同一下界。[统一下界及截断范围，第 5 节](FERMAT_DIFFERENCE_PRIME_REAL_CLASSES_AND_SPLITTING.md) · [循环二重对数关系与精确秩例](FERMAT_EQUAL_COORDINATES_AND_RADICALS_OF_TWO.md)

对 \(1\le k\le p-2\) 置
\[
        b_k^*= e_k[\beta_1]
            =\frac1{p-1}\sum_{h=1}^{p-1}h^{-k}(1+x)^h b .
\]
其在循环块中的首项为 \(x^k b/k!\)，因为 \(\binom hj\) 的次数是 \(j\)，首项为 \(h^j/j!\)。所以 \(b_k^*\ne0\) 恰在 \(k<d_p\)，这些非零类线性无关，各有 \(\Delta\) 权 \(k\)。\(\sigma\)-不变空间只有 \(x^{d_p-1}b\) 一条线，\(\delta_h\) 在其上的作用是 \(h^{d_p-1}\)，由 \(\delta_h x\delta_h^{-1}=(1+x)^h-1\) 可见。

令 \(N=L(M^{1/p})\)。对一切 \(m\ge2\)，
\[
                  N\cap L(\mu_{p^m})=L.                              \tag{2}
\]
事实上 \(L/K\) 在 2 处全分歧，\(K(\mu_{p^m})/K\) 在 2 处不分歧，故 \(L(\mu_{p^m})/L\) 是循环 \(p^{m-1}\) 次扩张。若交非平凡，它必含 \(L(\mu_{p^2})\)，从而 \([\zeta]\in M\)。但 \([\zeta]\) 是 \(\sigma\)-不变的权一直线，而 (1) 给 \(2\le d_p-1\le p-3\)。由上述唯一不变线即得矛盾。

固定模 \(p^m\) 的可逆同余类 \(w\)，写 \(f=\operatorname{ord}_p(w)>1\)。在 \(\ell\equiv w\bmod p^m\) 的素数中删去 \(2,p\)。选 \(L\) 中一颗素使 \(\beta\bmod\ell\in\mathbf F_\ell\)，以 \(z=\bar\zeta\) 定符号 \(y^{(\ell^f-1)/p}=z^{\psi(y)}\)。取任何
\[
                S\subset\{k:1\le k<d_p,\ f\mid k-1\}.
\]
则 \((\psi(b_k^*))_{k\in S}\) 在选定 Frobenius 代表及单位根标定后按群计数均匀遍历 \(\mathbf F_p^{|S|}\)。对于有理素数，可直接用任何在重新标定下不变的条件。例如规定权一等于任一固定数、其余选中的读数都为零，其相对自然密度恰为 \(p^{-|S|}\)。

**证明。** \(\operatorname{Gal}(L/\mathbf Q)=\langle\sigma\rangle\rtimes\Delta\)。在 \(\delta_w\) 的陪集中，每个元素固定恰好一个 \(\beta\zeta^i\)，因为 \(w\ne1\bmod p\)。它们共轭，选择上素使固定的根为 \(\beta\)，其 Frobenius 即 \(\delta_w\)。令 \(H=\operatorname{Gal}(N/L)=\operatorname{Hom}(M,\mu_p)\)。在 \(N\) 中取 \(\delta_w\) 的阶 \(f\) 的提升 \(g\)：任意提升 \(g_0\) 的 \(f\) 次方落在 \(H^{g_0}\)，在该子空间中可用 \(f^{-1}\) 修正 \(g_0\)。由 (2)，固定 \(w\bmod p^m\) 仍允许 \(N\) 中的全部 \(hg\)，\(h\in H\)。在 \(L\) 上读到的 Frobenius 为
\[
        (hg)^f=(1+g+\cdots+g^{f-1})h .
\]
它在 \(H^g\) 上均匀分布。评价于 \(b_k^*\) 的对偶方向，其作用字符为 \(w^{1-k}\)，故条件 \(f\mid k-1\) 恰好使其可见，且该和算子在此方向为乘 \(f\)。由独立性得到所称计数。重新选择指定上素只由 \(\delta_w\) 的中心化子 \(\Delta\) 改变标定，各读数被乘以非零标量，权一标量为一。Chebotarev 将共轭不变的群计数转成有理素数密度。[Kummer 对偶与 Chebotarev 定理，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 对角点通过三条边奇权检验的精确比例

令 \(I=\{p-n:2\le n\le p-3,\ n\text{ 偶},\ p\mid\operatorname{num}B_n\}\)。规定 \(S\) 为上节可见权中所有奇数 \(k\notin I\)，记 \(r=|S|\)。权一总计入，特别 \(r\ge1\)。记 \(d=(\ell^f-1)/p\bmod p\)，它由 \(w\bmod p^2\) 决定。下述比例只计算三条边的这个奇权检验。偶权若可见，还可另加限制。

* 若 \(d=0\)，在该同余类中，三个对角点通过的相对密度恰为 \(p^{-r}\)，余下 \(1-p^{-r}\) 的素数将三个对角点一起排除。特别取 \(w=-1\bmod p^m\)，可在任意深的圆分层使用该式。
* 若 \(d\ne0\)，在第二情形 \(p\mid c\) 中只有 \(a=b\bmod\ell\) 的对角线可能通过，其通过密度为 \(p^{-r}\)。在第一情形，若指定的内部坐标满足 \(a=b\bmod p\)，同一对角线通过的密度也是 \(p^{-r}\)；若不相等，该线没有通过的素数。上述两种可能通过的素集合互不相交。

**证明。** 取 \(a=b\) 的对角点，写 \(D=\beta\bmod\ell\)。按 \(u_i=-a/b,-b/c,-c/a\) 记号，其参数为 \((-1,D^{-1},D)\)。令 \(P_v^-(j)=(\psi(1-vz^j)-\psi(1-vz^{-j}))/2\)。直接相除给
\[
       P_{-1}^-(j)=dj/2,\qquad P_{D^{-1}}^-(j)=dj-P_D^-(j).          \tag{3}
\]
且 \(P_D^-\) 的奇权系数就是 \(\psi(b_k^*)\)。在真整数解上三边的正则奇权 \(k>1\) 均须消失，权一依次为 \(d\lambda(a,b),d\lambda(b,c),d\lambda(c,a)\)。这在奇 \(f>1\) 仍成立，因为对奇部取投影只使用全局根理想分解和 \(P_v(\ell j)=\ell P_v(j)\)。若 \(d=0\)，三边通过只要求 \(S\) 的全部读数为零。若 \(d\ne0\)，第一条边必须有 \(\lambda(a,b)=1/2\)。在第二情形这只可能是中央边，另两条的规定值为 \(d,0\)。在第一情形它等价于 \(a=b\bmod p\)，从而 \(c=-2a\bmod p\)，另两条的规定值为 \(-d,2d\)。因此对 \(P_D^-\) 的权一，两类素分别要求 \(0,2d\)，其余选定权都要求零。在 \(k\ge d_p\) 时该系数已经为零；\(k\not\equiv1\bmod f\) 的权也自动消失。用 §1 即得各密度。轮换给其余两条线。[原整数的权一和正则奇权公式](FERMAT_NEGATIVE_AUXILIARY_PRIMES_AND_COORDINATE_DIVISIBILITY.md)

例如在 \(w=-1\bmod p^2\) 这一个同余类里，\(p=37,59,67,157\) 的 \(r\) 依次是 \(16,27,31,75\)。一个辅助素上的三阶矩 \(M_3(D)\ne0\) 就足以复核这些指数的全部奇权数目。它检出 \(b_{p-4}^*\ne0\)，故 \(p-4<d_p\le p-2\)，二者之间的两个可能秩给出同一组非零奇权 \(1,3,\ldots,p-4\)。四个指数的不规则指标分别是 \(\{32\},\{44\},\{58\},\{62,110\}\)。其中 \(37,59,157\) 还有整块精确秩 \(35,57,155\) 的独立证书。对 \(p=5\)，(1) 强迫 \(d_5=3\)，比例恰为 \(1/5\)。同余类内的 \(149\) 与 \(199\) 分别给出通过与被排除的实例。[精确秩证书](FERMAT_EQUAL_COORDINATES_AND_RADICALS_OF_TWO.md) · [两个矩的全曲线计算](FERMAT_NEGATIVE_AUXILIARY_PRIMES_AND_COORDINATE_DIVISIBILITY.md)

## 3. 固定同一条原整数边后，不规则权也给出独立限制

固定 \(v\in K^\times\)，写 \(v_j=\delta_j v\)，\(j\ne0\)。对任何固定的有限扩张 \(T/\mathbf Q\)，假设它正规，含 \(L\)，且 \(T/K\) 阿贝尔。可预先指定在 \(T\) 中任何与 §1 的 \(w\) 相容的 Frobenius 共轭类。对
\[
 S_0=\{1\le k<d_p-1:\ f\mid k-1\},\qquad
 R_f=1+\left\lfloor\frac{d_p-3}{f}\right\rfloor
\]
各 \(k\in S_0\) 同时满足 \(\psi(b_k^*)=\psi(e_k[v])\) 的条件相对密度恰为 \(p^{-R_f}\)。排除有限个分歧素及使 \(v_j\) 非单位的素即可。这里 \(S_0\) 可含不规则权，在奇剩余次数时还可含偶权。

**证明。** 将 \(T\) 扩成 \(T'=T(\mu_{p^m},v_j^{1/p}:j\ne0)\)，它在 \(K\) 上仍阿贝尔，在 \(\mathbf Q\) 上仍正规。固定 \(T'\) 的一个相容 Frobenius，并共轭到其在 \(L\) 上为 \(\delta_w\)。这就固定了右侧的一切读数。若 \(M\) 中的类在 \(T'\) 内可开根，其 Kummer 直线的相应子扩张在 \(K\) 上阿贝尔。因此该直线被 \(\sigma\) 稳定，阶为 \(p\) 的 \(\sigma\) 在这条 \(\mathbf F_p\) 直线上只能恒等。故 \(M\to T'^\times/T'^{\times p}\) 的核包含于唯一的底线 \(\mathbf F_p x^{d_p-1}b\)。于是所有 \(b_k^*, k\in S_0\)，在 \(T'\) 仍然独立。令 \(H'=\operatorname{Gal}(NT'/T')\)。在已选 Frobenius 的所有提升上，将提升乘以 \(h\in H'\)，其 \(f\) 次方在左侧读数上的改变量是 §1 的和算子，在每个可见方向为乘 \(f\)。不要求该素在 \(T'\) 的剩余次数等于 \(f\)，两边读数都由算术 Frobenius 的 \(f\) 次方在 \(L\) 上取值。于是每种规定值恰占 \(p^{-R_f}\)。比较两边的同权等式在重新标定下不变。对原指定共轭类的细分求和即得结论。

在假想整数点上固定 \(v=a+\zeta c\)。每颗奇素 \(\ell\ne p\) 整除 \(a-b\) 且 \(f>1\) 时，\(a,c\) 均是单位，选择 \(\bar\beta=-c/a\in\mathbf F_\ell\)。这时 \(v_j=a\beta_j\bmod\ell\)，而 \(a\in\mathbf F_\ell^\times\) 的 \(p\) 次剩余符号为零。因此该素必通过 \(S_0\) 的所有条件。特别对 \(\ell\equiv-1\bmod p\)，
\[
         R_2=\lfloor(d_p-1)/2\rfloor\ \ge\ \lfloor(p-1)/4\rfloor .   \tag{4}
\]
这解释了固定同一条整数边后，有多少约束独立于一切预先给出的圆分底域阿贝尔条件。对一个固定的非零整数 \(a-b\)，其素因子仍可能全部落入通过的集合。要得到全局矛盾，还须证明实际因子中至少出现一个无法通过的素，或利用这些因子的重数建立额外的全局关系。

## 4. 三个有理循环字符如何区分坐标和对角线

设第二情形 \(p\mid c\)。取下列三个共轭比
\[
 \rho_a=\frac{a+\zeta c}{a+\zeta^{-1}c},\quad
 \rho_b=\frac{b+\zeta c}{b+\zeta^{-1}c},\quad
 \rho_0=-\zeta^{-1}\frac{a+\zeta b}{a+\zeta^{-1}b}.
\]
第三个是 \((a+\zeta b)/(1-\zeta)\) 的共轭比。它们在 \(p\) 处均属于 \(U_2\)，各处赋值均为 \(p\) 的倍数。取 \(E\in\mathbf Z[\Delta]\) 代表权一幂等元模 \(p^2\)，取在 \(p\) 处属于 \(U_2\) 的根 \(T_i^p=\rho_i^E\)。由权一开根引理，\(K(\sqrt[p]{T_i})/K\) 给出一个有理循环 \(p\) 字符 \(\chi_i\)，允许为零。它们在 \(p\) 不分歧。令 \(W_a,W_b,R\) 依次是 \(a^p+c^p,b^p+c^p,a^p+b^p\) 的非线性余因子根，最后一组按通常约定去掉分歧因子 \(p\)。三个字符恰在各自余因子中重数不被 \(p\) 整除的素处分歧。三组导子两两互素，分歧素全都 \(1\bmod p^2\)。确实在匹配的相位素，\(v(T_i)\bmod p\) 为余因子根的原重数乘 \(\pm2/(p-1)\)，单位根修正不改变赋值。对 \(\rho_0\)，非 \(p\) 处的同一计算来自 \((a+\zeta b)/(1-\zeta)\) 的根理想。各个非零字符因导子互素而线性独立。在最低深度 \(v_p(c)=3\) 三个字符都非零，因为三组余因子若有一个为整数 \(p\) 次幂，就已有 \(p^4\mid c\)。[权一根及精确导子，第 1–3 节](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [三组余因子与最低深度](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

设 \(\ell\ne 2,p\)，\(f=\operatorname{ord}_p(\ell)>1\) 且 \(p^2\mid \ell^f-1\)。置
\[
 k_\ell=\frac{\ell^{p-1}-1}{(p-1)p^2}\bmod p
        =\frac{\ell^f-1}{fp^2}\bmod p .
\]
假如 \(\ell\) 整除下面第一列，对应的字符向量必须属于第二列，其中 \(t\in\mathbf F_p\)。

| 边界条件 | \((\chi_a(\ell),\chi_b(\ell),\chi_0(\ell))\) |
| --- | --- |
| \(\ell\mid a\) | \((2k_\ell,k_\ell,k_\ell)\) |
| \(\ell\mid b\) | \((k_\ell,2k_\ell,-k_\ell)\) |
| \(\ell\mid c\) | \((0,0,0)\) |
| \(\ell\mid a-b\) | \((t,t,0)\) |
| \(\ell\mid b-c\) | \((t,k_\ell,t-k_\ell)\) |
| \(\ell\mid c-a\) | \((k_\ell,t,k_\ell-t)\) |

**证明。** 在这些素处三个字符均不分歧。凡 \(\rho_i\) 或其乘积 \(U\) 的剩余为 \(\pm z^j\)，其相应的有理字符值便是 \(j k_\ell\)。实际上先将 \((T_i^p)^{(\ell^f-1)/p^2}\) 约化，指数是整数，且 \(\sum_h h E_h=1\bmod p\)。因为所有 \(\delta_h U\) 也须约化成相应 \(\pm z^{hj}\)，此步在本表各行都使用由有理坐标给出的逐共轭恒等式。符号 \(-1\) 被偶数指数消去。所得值为 \(\zeta^{f\chi_i(\ell)}\)，恰给所称公式，且完全消去选根的 \(\mu_p\) 歧义。

若 \(\ell\mid a\)，则 \(b=-c\bmod\ell\)，三比值依次为 \(z^2,-z,-z\)；若 \(\ell\mid b\)，则为 \(-z,z^2,-z^{-1}\)；若 \(\ell\mid c\)，则 \(a=-b\)，三者均为一。若 \(a=b\bmod\ell\)，前两比值相同且 \(\rho_0=-1\)。若 \(b=c\bmod\ell\)，有 \(\rho_b=z,\ \rho_0=-z^{-1}\rho_a\)。若 \(c=a\bmod\ell\)，有 \(\rho_a=z,\ \rho_0=-z/\rho_b\)。这些公式给出全表。

因此只要 \(k_\ell\ne0\) 且已从有限域矩证明 \(\ell\mid abc\)，三个字符就精确识别被整除的坐标。前稿四个不规则指数 \(37,59,67,157\) 的二阶辅助素依次有 \(k_\ell=25,57,59,155\)，因为对 \(\ell=-1+np^2\) 有 \(k_\ell=-n\bmod p\)。例如 \(p=37,\ell=16427\) 时，三个可能向量为 \((13,25,25),(25,13,12),(0,0,0)\)。它们也是原余因子理想上带重数的条件。对 \(D=a,b\) 有
\[
 \chi_D(\ell)=\frac{2}{p-1}\sum_{s\mid W_D}v_s(W_D)\,
       \log_{\bar\zeta_s}\big(\ell^{(s-1)/p}\bmod s\big),             \tag{5}
\]
其中 \(s\) 取有理素数，\(\bar\zeta_s=-D/c\bmod s\) 是该根理想选定的相位。这是主理想 \((\ell)\) 的全局互反式，对本表的非完全分裂 \(\ell\) 与各导子互素。[带原整数重数的互反式 (4)–(6)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

六种边界还给出一个共同字符
\[
              \chi_*=\chi_a-\chi_b-\chi_0,\qquad \chi_*(\ell)=0 .
\]
其根式的底层共轭比有对称表达式
\[
 \rho_a/(\rho_b\rho_0)
 =-\frac{(a+\zeta c)(b+\zeta a)(c+\zeta b)}
          {(c+\zeta a)(a+\zeta b)(b+\zeta c)} .
\]
坐标相等时分式两积相同，某个坐标为零且另两者相反时两积互为相反数。故共同消失也可从这一式直接核对。只要三组余因子至少一组有重数非 \(p\) 倍的素，\(\chi_*\) 就非平凡，因上述导子互素。

## 5. 同时规定这三个有理字符与对角奇权

对任意有限有理阿贝尔扩张 \(A/\mathbf Q\)，有
\[
                               N\cap LA=L.                             \tag{6}
\]
证法加强 (2)。该交域在 \(\mathbf Q\) 正规，且 \(\operatorname{Gal}(LA/L)\) 注入 \(\operatorname{Gal}(A/\mathbf Q)\)，故总群对这个相对群的共轭作用为平凡。若有非平凡交域，其相对群是初等阿贝尔 \(p\) 群，任选次数 \(p\) 的子扩张均在 \(\mathbf Q\) 正规，相对群上的作用仍平凡。Kummer 配对就要求 \(M\) 有一条既被 \(\sigma\) 固定、又有 \(\Delta\) 权一的直线。第 1 节已排除。因此即使在 §2 的进展中再固定任意相容的有理阿贝尔 Frobenius，对角奇权的比例仍精确为 \(p^{-r}\)。

例如设 \(v_p(c)=3\)，固定进展 \(\ell=-1+np^2\bmod p^3,\ p\nmid n\)。这时 \(k_\ell=-n\ne0\)。由于三个有理字符导子互素且均不在 \(p\) 分歧，在该进展上其联合值均匀分布于 \(\mathbf F_p^3\)。这是有理阿贝尔扩张中的素数进展计数，也可直接用中国剩余定理和 Dirichlet 素数定理。三个坐标条件对应三个不同的向量，单凭它们允许某个坐标为零的相对密度为 \(3/p^3\)。三条对角线对应的三个仿射直线共交于 \((k_\ell,k_\ell,0)\)，其并有 \(3p-2\) 点，且包含三个坐标向量。若向量在三个坐标向量以外，必须再通过 §2 的对角奇权才有任何一个边界标签可用。由 (6)，**这两套必要条件一起还允许至少一个边界标签**的相对密度恰为
\[
                       \frac{3+(3p-5)p^{-r}}{p^3}.                    \tag{7}
\]
式 (7) 计的是明列的有限条件，不对实际整数点的存在作假设以外的推断。特别地，若找到一颗素，其二阶覆盖已将非尖点全限制在对角线上，而其真实三个字符和对角奇权均不允许任何边界，就得到矛盾。一般指数上仍须证明存在**同一颗**满足两方面要求的素。固定覆盖的 Weil 界只在有限大小的辅助素上容许如此排除全部非对角点。[覆盖点数的定量界](FERMAT_NEGATIVE_AUXILIARY_PRIMES_AND_COORDINATE_DIVISIBILITY.md)

## 6. 第一情形的三个余因子及两种情形的统一计数

对任意循环边 \((A_i,B_i)=(a,b),(b,c),(c,a)\) 取 §2 所用的 \(\lambda_i\)。两种情形都可改用
\[
   U_i=\epsilon_i\zeta^{-2\lambda_i}
       \frac{B_i+\zeta A_i}{B_i+\zeta^{-1}A_i},\qquad
   \epsilon_i=\begin{cases}-1,&p\mid A_i+B_i,\\1,&p\nmid A_i+B_i.\end{cases}
\]
在 \(p\) 处它属于 \(U_2\)。普通边在 \(\zeta-1\) 的一次系数恰由 \(2\lambda_i\) 消去；中央边的商为 \(-\zeta\) 乘一个深层主单位。所有有限素的赋值都是 \(p\) 倍。故权一开根引理给三个有理字符 \(\theta_i\)，其非零导子的素数仍分别为三组非线性余因子根中重数非 \(p\) 倍的素。在普通边，这由原圆分因子与其共轭的互素根理想及 \(E_1-E_{-1}=2/(p-1)\bmod p\) 得出，正如 §4；在中央边只额外取一个单位根和符号。由此无论哪种情形，非零字符皆彼此独立，且其域的合成与有理 \(p\) 幂圆分塔在 \(\mathbf Q\) 上线性无交。[两种情形都可用的权一引理](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

仍取 \(f>1,\ p^2\mid\ell^f-1\)。置 \(x_i=\theta_i(\ell)+2\lambda_i k_\ell\)，用 \(k=k_\ell\) 简记。若整除 \(a,b,c\) 中的一项，三元组 \(x\) 依次必须是
\[
                (0,k,2k),\quad (2k,0,k),\quad(k,2k,0).               \tag{8}
\]
若整除 \(a-b,b-c,c-a\) 中的一项，则 \(x_1+x_2+x_3=3k\)，分别另有 \(x_1=k,x_2=k,x_3=k\)。证明时对原始共轭比取值。遇到 \(A_i=0,B_i=0,A_i=-B_i,A_i=B_i\bmod\ell\) 时，其值分别为 \(1,z^2,-z,z\)。坐标相等时，另外两边的比值乘积为 \(z^2\)。应用 §4 的逐共轭取值即可，无需为任一未经修正的比值另造全局字符。因此一切六种边界均强迫
\[
               \sum_i\theta_i(\ell)
                     =(3-2\textstyle\sum_i\lambda_i)\,k_\ell .        \tag{9}
\]
在第一情形 \(3-2\sum_i\lambda_i=-(a-b)(b-c)(c-a)/(abc)\bmod p\)，由 \(a+b+c=0\bmod p\) 直接通分。第二情形三个 \(\lambda_i\) 之和为 \(3/2\)，恢复共同字符消失。

**对实际余因子的推论。** 在第一情形，若某颗 \(k_\ell\ne0\) 的上述素已被证明整除 \(abc\)，则三个非线性余因子根中至少两个含有重数非 \(p\) 倍的素因子。若 \(a,b,c\bmod p\) 两两不同，则三个余因子根都含有这样的素。因为 \(p\nmid abc\)，所有 \(\lambda_i\) 都不为 \(0,1\)，故 (8) 中取到 \(0\) 或 \(2k\) 的两行给出非零 \(\theta_i(\ell)\)。剩余行若也有 \(\lambda_i\ne1/2\)，其字符同样非零。这是由一颗已知辅助素对另外两组或三组真实整数重数的推断，所需的有效素来自两两互素的余因子。

在 \(\ell=-1+np^2\bmod p^3,\ p\nmid n\) 的进展，令 \(s\) 为三个 \(\theta_i\) 中非零者的个数，定义
\[
  \mathcal A=\{x\in\mathbf F_p^3:\ x_i=2\lambda_i k
                        \text{ 对所有 }\theta_i=0\},\quad
  C=\{\text{(8) 的三个点}\},\quad
  \mathcal L=\{x:\ \sum_i x_i=3k,\ \text{至少一个 }x_i=k\}.
\]
字符均匀遍历大小为 \(p^s\) 的 \(\mathcal A\)，且 \(C\subset\mathcal L\)。式 (6) 保证对角奇权条件与其独立。于是对两种情形及任意有效支撑配置，以上条件允许出现至少一种边界的相对密度都是
\[
            p^{-s}\left(|\mathcal A\cap C|
                        +p^{-r}|\mathcal A\cap(\mathcal L\setminus C)|\right).
\]
当 \(s=3\) 时得到 (7)。这同时给出各种余因子素重数配置下的计数。九组二阶辅助素的六种边界还以实际二次域运算逐个共轭复算了共轭比、共同字符的消失及坐标上的第三位。[边界恒等式和第三位的直接复核](verify_negative_auxiliary_prime_sieve.py)

## 7. 两个完整整数的全部素因子在有理阿贝尔扩张中分裂

仍取第二情形。在 §4 的三个有理字符上，可以去掉对辅助素的选择，直接处理原坐标给出的**全部**素因子。每颗 \(\ell\mid(a^2-c^2)(b^2-c^2)\) 均有
\[
          \ell^{p-1}=1\bmod p^2,\qquad \chi_*(\ell)=0.                \tag{10}
\]
而且 \(\ell\mid a^2-c^2\) 时有 \(\chi_a(\ell)=k_\ell\)，\(\ell\mid b^2-c^2\) 时有 \(\chi_b(\ell)=k_\ell\)。这些式子包括剩余次数一的素和素数 2。

**证明。** 首个同余可由 \(D=a,b\) 的 \(\rho_D\) 在 \(\ell\mid D\pm c\) 处约化为 \(\pm\zeta\) 及全局权一已可开根得到。它也正是既有的逐素 Furtwängler 同余。所有这些素不同于 \(p\)。若 \(\ell\mid a-c\)，则 \(c=a\bmod\ell\) 直接给 §4 的最后一行恒等式。若 \(\ell\mid a+c\)，费马方程给 \(b=0\)，且 \(a=-c\) 已由选素给定，故 §4 的第二行恒等式仍成立。两式都没有用剩余次数。在 \(\ell\mid b\pm c\) 时交换两侧。对剩余次数一的奇素，各共轭分母均非零：坐标相等时第三坐标与等坐标的带符号比值的 \(p\) 次方为 2，故不会等于 \(p\) 次单位根；坐标相反时余下坐标为零，非零相位因子也都是单位。两类素都不在三个导子中。对 \(\ell=2\)，负号在剩余域中等于正号，余因子导子也不含 2。于是可使用原逐共轭计算。这样 (10) 对两个完整整数的每个素因子分别成立，毋须由整体 Artin 和消失推断逐项消失。[权一根及侧差素因子同余 (3)–(5)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

给出它们实际分裂的域。用算术 Frobenius 的记号，将
\[
      \Lambda(x)=\frac{\log_p(x^{p-1})}{p(p-1)}\bmod p^2
       \quad(x\in\mathbf Z_p^\times)
\]
看作导子 \(p^3\) 的有理循环字符，阶为 \(p^2\)。\(\Lambda(1+p)\ne0\bmod p\) 保证满射。若 \(x^{p-1}=1\bmod p^2\)，则 \(\Lambda(x)=p k_x\bmod p^2\)。用 \(p\chi\) 把 \(\mathbf F_p\) 字符嵌入 \(\mathbf Z/p^2\)。令 \(E_a,E_b\) 分别为以下两组字符的共同核所对应的数域
\[
       E_a:\ \langle\Lambda-p\chi_a,\ p\chi_*\rangle,\qquad
       E_b:\ \langle\Lambda-p\chi_b,\ p\chi_*\rangle.                 \tag{11}
\]
则每颗 \(\ell\mid a^2-c^2\) 在 \(E_a\) 完全分裂，每颗 \(\ell\mid b^2-c^2\) 在 \(E_b\) 完全分裂。这是 (10) 及各侧字符等式的直接结论。当 \(v_p(c)=3\)，有
\[
 [E_a:\mathbf Q]=[E_b:\mathbf Q]=p^3,\qquad
 [E_a\cap E_b:\mathbf Q]=p^2,\qquad [E_aE_b:\mathbf Q]=p^4.          \tag{12}
\]
事实上 \(\chi_a,\chi_b,\chi_0\) 三者独立。第一组的阶 \(p^2\) 生成元的 \(p\) 倍是只在 \(p\) 分歧的 \(p\Lambda\)，所以和非零的 \(p\chi_*\) 独立，第二组同理。两组阶 \(p^2\) 生成元之差为 \(p(\chi_b-\chi_a)\)，它与 \(p\chi_*\) 独立，因为 \(\chi_0\) 的系数不同。由此合成的字符群型为 \((p^2,p,p)\)，交域由 \(p\Lambda,p\chi_*\) 给出。这同时确定了两个整数共享的分裂域。

对两个线性和还多一项独立限制。凡 \(\ell\mid a+c\) 都在
\[
 \langle\Lambda-p\chi_a,\ p(\chi_b-2\chi_a),\ p(\chi_0+\chi_a)\rangle
\]
所给的有理阿贝尔域完全分裂；凡 \(\ell\mid b+c\) 都在
\[
 \langle\Lambda-p\chi_b,\ p(\chi_a-2\chi_b),\ p(\chi_0-\chi_b)\rangle
\]
所给的域完全分裂。这里分别用边界向量 \((k,2k,-k)\) 和 \((2k,k,k)\)。在最低深度，每座域在 \(\mathbf Q\) 上的次数均为 \(p^4\)，因为后两个阶 \(p\) 字符独立，而且前一生成元的唯一阶 \(p\) 线在 \(p\) 分歧。这些分裂陈述对真实整数逐素成立。域的导子随各余因子中重数非 \(p\) 倍的素变化；(12) 给的是次数，目前仍缺约束这些导子与原整数大小或支撑的全局不等式。

**两个全局元素范数。** 不必假定 \(v_p(c)=3\)。取 \(E'_a\) 为字符 \(\Lambda-p(\chi_b+\chi_0)\) 对应的有理循环 \(p^2\) 次扩张，则 \(a+c\) 和 \(a-c\) 各自都是 \(E'_a/\mathbf Q\) 的元素范数。同样，\(b+c,b-c\) 都是 \(\Lambda-p(\chi_a-\chi_0)\) 所给的循环 \(p^2\) 次域 \(E'_b\) 的元素范数。

证明第一侧。该字符等于 \(\Lambda-p\chi_a+p\chi_*\)，故 \(E'_a\subset E_a\)，所有整除 \(a+c\) 或 \(a-c\) 的素完全分裂。其余不分歧处的单位均为当地范数。\(p\) 以外的分歧素只能在 \(W_b\) 或 \(R\)，惯性阶至多为 \(p\)。前一组素 \(s\) 整除 \(a\)，故 \(a\pm c\bmod s\) 为 \(\pm c\)，其中 \(c\equiv a+c=m^p\bmod s\)。后一组素整除 \(c\)，故两数均约化为 \(a\equiv m^p\bmod s\)。符号可吸收到 \(p\) 次幂中。Hensel 引理给出当地单位的 \(p\) 次根，在阶至多 \(p\) 的惯性群上其 \(p\) 次幂的 Artin 像为一。实位因扩张次数为奇数而分裂。对每个有理主元 \(a\pm c\) 用全局互反，唯一尚未计算的 \(p\) 处 Artin 像也为一。至此两者处处是当地范数，由循环扩张的 Hasse 范数定理即给出全局元素原像。第二侧交换 \(a,b\)，中央共轭比随之取逆，并用整数 \(b+c\) 的 \(p\) 次根。此处两项分别有原像；原像间的加法关系仍须另证。[循环扩张的 Hasse 范数定理及证明](https://kskedlaya.org/cft/sec_ideles-cohom2.html)
