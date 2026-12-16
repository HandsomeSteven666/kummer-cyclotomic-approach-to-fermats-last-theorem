# 六组射线模数上的虚二次整数范数及第一情形的逐差见证

设 \(p\ge7\) 是 \(3\bmod4\) 的素数，\(a^p+b^p+c^p=0\) 是假设的本原非零整数解。记 \(K=\mathbf Q(\xi)\)，\(\xi=\zeta_p\)，\(F=\mathbf Q(\varpi)\)，\(\varpi=\sqrt{-p}\)。以下整除判据适用于两个情形。在第一情形 \(p\ge19\) 时，三个坐标差中各有一颗外部素检出该对坐标对应的原理想的二次字符，至少两个差各有一颗素检出同一个三理想乘积的二次字符。这些素全都为 \(\pm1\bmod p\)，结论不使用额外的高度假设。证明只取三个实际坐标的虚二次范数。

## 1. 三个普通主理想与唯一的整根

按循环顺序令 \((w,u,v)=(a,b,c),(b,c,a),(c,a,b)\)，\(\delta_w=1_{p\mid w}\)，\(\delta=\sum_w\delta_w\in\{0,1\}\)。令 \(I_w^p=(u+\xi v)_{(p')}\) 为去掉野素后的原根理想，\(W_w=N_{K/\mathbf Q}I_w\)。置
\[
 X_w=N_{K/F}(u+\xi v)=\prod_{i\in(\mathbf F_p^\times)^2}(u+\xi^iv),
 \qquad J_w=N_{K/F}I_w .
\]
在 \(F\) 中逐件有唯一的代数整数 \(\gamma_w\) 使
\[
     X_w=\varpi^{\delta_w}\gamma_w^p,\qquad
     (\gamma_w)=J_w,\qquad N_{F/\mathbf Q}\gamma_w=W_w.                 \tag{1}
\]
事实上若 \(p\mid w\)，则 \(p\mid u+v\)，且 \(u+\xi v=(u+v)+(\xi-1)v\) 在 \(K\) 的唯一野素的赋值恰为一。其余情形该赋值为零。野素的相对理想范数是 \((\varpi)\)，故 \(J_w^p=(X_w/\varpi^{\delta_w})\)。Minkowski 界给 \(h(F)\le X(1+\log X)<p\)，其中 \(X=2\sqrt p/\pi\)；这是用范数 \(m\) 的理想个数至多 \(d(m)\) 并对 \(m\le X\) 求和。末个不等式可由 \(X<\sqrt p\) 与 \(1+\log t<t\)（\(t>1\)）直接得出。因此 \(J_w\) 为主，选符号即可取得 (1)，因为 \(F\) 的单位为 \(\{\pm1\}\)。这一整根也适用于 \(p\equiv7\bmod8\)。[Minkowski 界](https://kconrad.math.uconn.edu/blurbs/gradnumthy/classgpex.pdf) · [另一外部模数中的二次域投影，§4](SECOND_CASE_A_THIRD_RAY_CLASS_AT_THE_EULER_FACTOR_TWO.md)

每个 \(W_w\) 满足 \(1<W_w\le |w|\)。确实
\[
   W_w^p={|w|^p\over p^{\delta_w}|u+v|}.
\]
若 \(M=\max(|u|,|v|)\)，则 \(|(u^p+v^p)/(u+v)|\ge M^{p-1}/2\)，异号时由等比和可去掉 \(1/2\)。这里 \(M\ge2\)，故去掉至多一个因子 \(p\) 后仍大于一。每颗 \(\ell\mid W_w\) 都整除 \(w\)、异于 \(p\)，且 \(-u/v\) 在 \(\mathbf F_\ell^\times\) 中阶为 \(p\)。若此比为一，等比和取值为 \(p\bmod\ell\)，与 \(\ell\mid W_w\) 冲突。因此 \(\ell\) 在 \(K\) 完全分裂，且 \(I_w\) 在其上方只取一个素。三个 \(W_w\) 两两互素。由此任何非空子集的 \(J_w\) 乘积与其共轭都互素且非单位。

特别令 \(\gamma=\gamma_a\gamma_b\gamma_c,\ W=W_aW_bW_c,\ J=(\gamma)\)，则有实际整数
\[
 A=\gamma+\bar\gamma,\qquad B=(\gamma-\bar\gamma)/\varpi,\qquad
 A^2+pB^2=4W,\quad AB\ne0.                                             \tag{2}
\]
\(A,B\) 都非零是因 \(J,\bar J\) 互素且范数大于一。对单件或两件的乘积也用其对应 \(A,B,W\)。这些整数可直接由二次周期积 (1) 计算。例如枚举 \(A^2+pB^2=4W\) 后检验 \(((A+B\varpi)/2)^p=X/\varpi^\delta\)，即可唯一确定三件乘积的 \(A,B\)，其中 \(X=X_aX_bX_c\)。

## 2. 任一子模数上，平方消去的充要条件

令 \(D=|(a-b)(a-c)(b-c)|\)。六组素取[合模数公式 (6)](FERMAT_WEIGHT_TWO_RELATIONS_AT_CUSPS_DIAGONALS_AND_CUBIC_CENTRES.md)的非二非野部分。差组在 \(\ell\) 处的指数是 \(v_\ell(D)\)；和组在 \(\ell\mid u+v\) 处的指数是 \(v_\ell(w)\)。两类互斥。对其中任意子模数，记其差部分、和部分为 \(m_d,m_s\)。设 \(Y=\gamma/\bar\gamma\)，\(T=I/\bar I,\ I=I_aI_bI_c\)。则
\[
\begin{array}{c|cc}
 &[N_{K/F}T^2]=1\text{ 在差部分的条件}
 &[N_{K/F}T^2]=1\text{ 在和部分的条件}\\ \hline
 \delta=0&m_d\mid B&m_s\mid A\\
 \delta=1&m_d\mid A&m_s\mid B .
\end{array}                                                              \tag{3}
\]
合模为零当且仅当同一行的两个整除都成立。在此范围内该类的阶为一或 \(p\)。公式 (3) 也精确给出 \(T^2\) 在 \(K\) 的二次字符投影。事实上延拓及范数在 \(F\) 方向的合成是乘 \([K:F]\)，在 \(K\) 方向的合成是平方剩余子群的范数算子；在反共轭的 \(p\) 主部除以 \([K:F]\) 就是二次字符投影。

证明。记 \(\Pi=(b+\xi c)(c+\xi a)(a+\xi b)\)。在模 \(m_d\) 的各上素，\(\xi^{-3}\Pi/\bar\Pi=1\)，在模 \(m_s\) 时为 \(-1\)，均达到上述的全部重数。这里的等号指同余。平方剩余指数的和为 \(0\bmod p\)，因为该乘法子群有非单位元；其阶 \((p-1)/2\) 为奇数。相对范数遂给
\[
 Y^p=(-1)^\delta X/\bar X\equiv
 \begin{cases}(-1)^\delta&\pmod {m_d},\\(-1)^{\delta+1}&\pmod {m_s}.\end{cases}
\]
因此 \(Y^2\) 在这两个剩余环上都是 \(p\) 次单位根，且其主理想为 \(N_{K/F}T^2\)。全局单位只有 \(\pm1\)，在任一奇素非空模数上其中只有 \(+1\) 能有 \(p\) 幂阶。射线类为零等价于 \(Y^2=1\)；结合指定符号的 \(Y^p\) 值，逐个素幂等价于 \(Y=+1\) 或 \(Y=-1\) 的相应一项。由于 \(\bar\gamma,\varpi\) 在这些素处为单位，前一条件正是模数整除 \(B\)，后一条件正是整除 \(A\)。分母为单位可由原费马方程逐素检查，亦见所引合模数公式。任何给出非零类的 \(\ell\) 在 \(F\) 的模 \(\ell\) 范数一群中含有阶 \(p\) 的 \(Y^2\)；该群阶为 \(\ell-(\frac{-p}{\ell})\)。特别 \(\ell\equiv\pm1\bmod p\)。素幂提升的核是 \(\ell\) 群，逐素检测就已决定全部重数。

## 3. 从差的整除恢复见证素的全部重数

对 \(D'\mid D\)，令 \(L(D',\gamma)\) 为下列素幂之积：取 \(\ell^{v_\ell(D')}\)，其中 \(\ell\nmid6p\)，且 \(Y^2\) 模 \(\ell\) 阶为 \(p\)。则
\[
 L(D',\gamma)\ \ge\
 \begin{cases}
 D'/(p^{1_{p\mid D'}}|B|),&\delta=0,\\
 D'/|A|,&\delta=1.
 \end{cases}                                                             \tag{4}
\]
对单个差 \(d=|u-v|\) 及其对应的 \(\gamma_w\)，以 \(\delta_w,A_w,B_w\) 替换也成立。特别 \(W_w\le|w|,\ W\le|abc|\) 在这两种估计中分别给平方根大小的分母。

为保留二、三与野素的全部重数，直接用整除。恒等式 \(\Pi-\xi^3\bar\Pi=\xi(1-\xi)(a-b)(a-c)(b-c)\) 给 \(D\mid X-\bar X\) 于 \(\mathcal O_F\)，因为每个共轭因子可整模 \(D\) 代换且 \(\prod_{i\in Q}\xi^{3i}=1\)。同样 \(d\mid X_w-\bar X_w\)，因为 \(u+\xi v\equiv\xi(u+\xi^{-1}v)\bmod d\)。在 \(F\) 的整基中 \(\varpi=2(1+\varpi)/2-1\) 的内容是一，故对有理整数 \(n,j\)，\(n\mid\varpi j\) 等价于 \(n\mid j\)。写两个整 Lucas 商
\[
 U_p={\gamma^p-\bar\gamma^p\over\gamma-\bar\gamma},\qquad
 C_p={\gamma^p+\bar\gamma^p\over\gamma+\bar\gamma}.
\]
它们都是有理代数整数。式 (1) 给出第一情形 \(D\mid B U_p\)，第二情形 \(D\mid A C_p\)，单件的两个对应式相同。每颗 \(\ell\mid D\) 都与 \(W\) 互素：对奇 \(\ell\) 而言，若一对坐标相等且第三坐标为零，原方程迫使 \(\ell\mid2\)；若该对有一个坐标为零，则同时整除两个坐标。\(W\) 的素全为 \(1\bmod p\)，所以也为奇数。在 \(\ell\ne p\) 上，如果 \(Y\) 化为对应符号，那么 \(U_p\) 或 \(C_p\) 化为 \(p\) 乘单位。因此未检出见证时，整个 \(\ell^{v_\ell(D')}\) 整除 \(B\) 或 \(A\)。二和三的剩余域次数至多二，其单位群均无 \(p\ge7\) 挠，故它们自动计入这一整除。

在 \(p\) 上 \(Y\equiv1\bmod\varpi\)。局部令 \(r=v_\varpi(Y-1)\ge1\)，取 \(v_\varpi(p)=2\)。展开 \(Y^p-1\) 得 \(v_\varpi(Y^p-1)=r+2\)：首项 \(p(Y-1)\) 的赋值严格小于所有后项，因为 \(p>3\)。故 \(v_p(U_p)=1\)；另一方面 \(Y+1\) 与 \(Y^p+1\) 均是单位，\(v_p(C_p)=0\)。这证明 (4)。对于 \(Y\) 对应负号的分支，二处的 \(C_p\) 同样化为 \(p\) 乘单位，论证无需在当地除以二。

## 4. 第一情形不附加高度假设的二次字符见证

写 \((a,b,c)=(x,y,-H)\)，其中 \(0<x<y<H\)，并令 \(d_1=H+x,\ d_2=H+y,\ d_3=y-x\)。第一情形 \(H-x=L^p,\ H-y=K^p\)，其中 \(L>K\ge1\)，这是由两线性因子与相应非线性因子之最大公因数只能为 \(p\)，而遗漏坐标与 \(p\) 互素得到的。因此 \(H>2^p\)，且
\[
 d_1,d_2>H,\qquad
 d_3=L^p-K^p\ge L^{p-1}\ge (H/(2p))^{1-1/p}.                            \tag{5}
\]
末式用 \(x^p\le H^p/2\) 及 \(1-2^{-1/p}\ge1/(2p)\)，后一式由 Bernoulli 不等式给出。这个小差估计此前已用于可变 Jacobi 权；此处所取的是固定二次字符。[循环乘积与坐标差，§3–4](FERMAT_CYCLIC_PRODUCT_AND_DIFFERENCE_PRIMES.md)

由 (2)、(4)，逐条 \(L(d_i,\gamma_w)\ge d_i/(2\sqrt{pH})\)，而任两条有
\[
              L(d_i d_j,\gamma)\ \ge\ {d_i d_j\over2\sqrt p H^{3/2}}
              \quad (i\ne j).                                             \tag{6}
\]
当 \(p\ge19\)，(5) 右端严格大于 \(2\sqrt{pH}\)。事实上只需
\(H^{1/2-1/p}>2\sqrt p(2p)^{1-1/p}\)，而 \(2^{p/2-1}>4p^{3/2}\) 在 \(p=19\) 成立且其两边之比此后递增。由此三个差中的各个单件下界均严格大于一；对任两条至少一条大于 \(H\)，其乘积的 (6) 也大于一。不同差不能共用 \(\ell\nmid6p\)，否则三个坐标模 \(\ell\) 相等，原式给 \(\ell\mid3\)。得到以下两项：

* 三个差各自有一颗不同的 \(\ell\)，检测到对应单件 \((J_w/\bar J_w)^2\) 的阶 \(p\)。同一个乘积 \((J/\bar J)^2\) 至少在三个差中的两组各有一颗阶 \(p\) 见证。
* 至少两个差上的单件见证，以及至少一组上的乘积见证，可取 \(\ell\equiv\pm1\bmod p^2\)。确实 \(p\) 至多整除一条差，且在 \(p\nmid w(u-v)\) 时，原 Jacobi 权一结论对每颗外部差素给 \(\ell^{p-1}=1\bmod p^2\)。同 (3) 的 \(\ell=\pm1\bmod p\) 合用，在 \(\mathbf Z/p^2\) 上这两个简单根唯一提升为 \(\pm1\)。单件及乘积见证是否能在同一颗素取得，(4) 单独没有断定。[差素上的权一同余，§4](FERMAT_CYCLIC_PRODUCT_AND_DIFFERENCE_PRIMES.md)

第二情形由 \(p\nmid D\)，两条大差均有单件见证且其并有乘积见证，因分母依次至多 \(2\sqrt H,2H^{3/2}\)，而 \(H>4\)（若 \(H\le4\)，则 \(x^p+y^p\le2(H-1)^p<H^p\)）。若 \(p\mid H,\ p\ge19\)，两项 \(H-x,H-y\) 仍为整数 \(p\) 次幂，故 (5) 及三差的全部单件、任两差的乘积结论同样成立。在 \(p\) 整除某个正坐标的第二情形，这里只用了两条大差。

## 5. 同一坐标的非线性因子必须满足定向的类群关系

选定 \(\varpi=\sum_{i=1}^{p-1}(\frac ip)\xi^i\) 的 Gauss 和符号；其平方为 \(-p\)。若 \(q\mid W_w\)，记 \(t_q=-u/v\bmod q\)，定义
\[
 s_q=\sum_{i=1}^{p-1}\Big(\frac ip\Big)t_q^i\bmod q,\qquad
 \mathfrak q(w)=(q,\varpi-s_q)\subset\mathcal O_F .
\]
则对**每一坐标**分别有
\[
                 \sum_{q\mid W_w} v_q(w)[\mathfrak q(w)]=0
                       \quad\text{于 }\mathrm{Cl}(F).                   \tag{7}
\]
根据 §1，\(I_w\) 在 \(q\) 上方只取 \(\xi=t_q\) 的一颗素；其限制到 \(F\) 恰是 \(\mathfrak q(w)\)。\(q\nmid u+v\) 与 \(q\ne p\) 给 \(v_q(W_w)=v_q(w)\)。所以左边正是 (1) 中 \([J_w]\) 的逐素展开。特别，若这一轴的非主素类只有一颗 \(q\)，则 \(\operatorname{ord}[\mathfrak q(w)]\mid v_q(w)\)。这个阶可由二元二次型算出，实际的多素关系还规定了类与逆类的取向。

**一族无界的重数限制。** 若辅助有理素 \(r\ne p\) 在 \(F\) 分裂，取其一颗上素 \(\mathfrak r\)，令 \(e=\operatorname{ord}[\mathfrak r]\)。\(\mathfrak r^e=(\beta)\) 的生成元非有理，否则共轭理想也整除 \(\mathfrak r^e\)。于是 \(4r^e=\operatorname{Tr}(\beta)^2+p((\beta-\bar\beta)/\varpi)^2\ge p\)，从而
\[
                   e\ \ge\ \lceil\log_r(p/4)\rceil .                     \tag{8}
\]
当 \(p\equiv7\bmod8\) 可统一取 \(r=2\)，当 \(p\equiv11\bmod24\) 可取 \(r=3\)。对这些 \(p\)，(8) 的下界随 \(p\) 无界增大。

任给 \(s\ge1\)，在 \(q\equiv1\bmod p^s\) 的有理素中，上素类对是 \(\{[\mathfrak r],[\mathfrak r]^{-1}\}\) 的相对密度为 \(\#\{[\mathfrak r],[\mathfrak r]^{-1}\}/h(F)\)。证明取 \(F\) 的 Hilbert 类域与 \(\mathbf Q(\zeta_{p^s})\) 的合成；两域在 \(F\) 上交为 \(F\)，因为后一扩张的野素全分歧，前者不分歧。在这两个阿贝尔群的直积中，对第二分量取恒等，对第一分量取指定类对，使用 Chebotarev 定理。对 \(F\) 的素理想计数时，绝对剩余次数二的素对密度贡献为零；有限分歧素以外，每个计入的有理素给恰两颗次数一的上素。由此得到上述有理素的条件密度。对实际坐标，只要其中一颗这样的 \(q\) 出现在 \(W_w\) 且 \(e\nmid v_q(w)\)，同一 \(W_w\) 必含另一颗非主上素的有理素。这里的密度刻画允许测试的有理素，(7) 单独不保证给定素必出现在反例坐标里。[Hilbert 类域与 Chebotarev 定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

**带取向的算例。** 取 \(p=59\)。这个二次域的 Minkowski 界小于 \(5\)，二惰性，三分裂，范数四的理想只有 \((2)\)。故类群由三上一颗 \(\mathfrak r=(3,\varpi+1)\) 的类及逆类连同恒等组成。范数三的元素不存在；范数九的元素只有 \(\pm3\)，它们的理想均非 \(\mathfrak r^2\)。因此该类阶恰为三。下表每行的 \(q=3x^2+xy+5y^2\) 为 \(1\bmod59\) 的素数，\(s_* =-(6x+y)/y\bmod q\)。

| \(q\) | \(x\) | \(y\) | \(s_*\) |
|---:|---:|---:|---:|
| 709 | −8 | 11 | 519 |
| 1889 | 3 | 19 | 694 |
| 2243 | −27 | 7 | 663 |

\((6x+y+y\varpi)/2\) 的范数是 \(3q\)，且它在 \(\mathfrak r\) 及 \((q,\varpi-s_*)\) 处消失。因此这三件选定的 \(q\) 上素都代表 \(-[\mathfrak r]\)。若 \(W_w\) 中的非主上素只来自表内，取 \(\sigma_q=+1\) 当 \(s_q=s_*\)，取 \(-1\) 当 \(s_q=-s_*\)。式 (7) 给 \(\sum\sigma_q v_q(w)=0\bmod3\)，求和仅及实际出现的素。特别，仅出现 \(709\) 且 \(3\nmid v_{709}(w)\) 的这种支撑已被排除。这个例子展示类群检验的取向，并未使用 \(p=59\) 的真实反例。[有限环、Lucas 商及定向理想的复算](verify_quadratic_binary_norm_witnesses.py)

六组射线上的目标仍是式 (3) 所要求的同模数整除。式 (7) 对另三组非线性坐标因子给出独立可检的支撑限制。一般情形中，(7) 尚不能推出 \(m_d\mid A,B\) 中的指定一项，或和组对应的整除。
