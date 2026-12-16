# 独立费马证明：全称缺口、两项障碍与高度接口

日期：2026-11-18。目标是不调用已有完整 FLT 证明，也不走 Frey–Ribet–Wiles 的模性与降层链条。以下定位两条主缺口，证明两项障碍，并给出替代下降的一个明确充分条件。完整目标尚未完成。

## 1. 两条必须闭合的全称命题

指数约化、指数 4 和指数 3 见[主稿](../KUMMER_PROOF_WORKING.md)及[正则下降](SECOND_CASE_DESCENT.md)。[有界证明](BOUNDED_CYCLOTOMIC_PROOF_10000.md)在列明的基础及可复算证书下处理了至 10,000 的所有素数指数的两种情形。

- **第一情形（\(p\nmid xyz\)）**：[多对数与互补乘积](TRILOG_DEPENDENCY_AUDIT.md)给出必要系统的等价压缩，不是有限域候选与整数反例的等价。尚须对任意未覆盖素数证明实际原始解会触发矛盾。证明整个必要系统无解是充分的；若系统有有限域解，也只需再排除能提升为原始整数解的那些类。
- **第二情形（置换和变号后 \(p\mid z\)）**：记 \(s=x+y\ne0\)、\(K=\mathbb Q(\zeta_p)\)、\(\beta_i=(x+\zeta_p^iy)/(1-\zeta_p^i)\)。原始条件等价于本原整数对同时满足
  \[
  ps=C^p,\qquad Q(x,y):=\frac{x^p+y^p}{ps}=B^p,\qquad B,C\in\mathbb Z\setminus\{0\}.
  \]
  由 \(v_p(s)=p v_p(z)-1\) 和 \(s,(x^p+y^p)/s\) 在 \(p\) 外互素得必要性；反之相乘得 \(z=CB\)。商方程给出规范化因子的理想 \(p\) 次幂及[实范数比的不分歧 Kummer 类](RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md)，不是全局开根。[最新正规塔](DECOMPOSITION_GROUPS_AND_UNRAMIFIED_FACTOR_OBSTRUCTION.md)表明非平凡、局部可开的类不会被当前塔吸收，却不排除它们来自原始两式。若用下降，必须证明每个原始状态都能进入，后继保持下一步所需的条件，并在同一良序集合中严格减少同一不变量。选定范数比能全局开根也不能代替后两项。

Vandiver、深单位、真实杯积和有界辅助素数组是部分方案的输入，不是所有独立路线都必须证明的命题。

## 2. 精确线性因子加任意预定有限局部开根，仍不推出商方程

**命题。** 给定素数 \(p\ge5\)、含 \(p\) 的有限有理素数集合 \(S\) 及任一素数 \(\ell\notin S\) 满足 \(\ell\equiv1\pmod p\)，存在无穷多本原正整数对 \((x,y)\)，满足：

1. \(p(x+y)=C^p\) 在整数中精确成立。
2. 对每个 \(q\in S\)，\(Q(x,y)\) 在 \(\mathbb Q_q\) 中、每个 \(\beta_i\) 在 \(K\) 的全部 \(q\) 上完备化中，都是 \(p\) 次幂。特别地，同一对整数左右坐标可补成每处的精确局部费马解。
3. \(v_\ell(Q)=1\)，并且在某个 \(\ell\) 上素处，一个规范化因子的赋值恰为 1、其余因子都是单位。因此全局商方程及全局理想 \(p\) 次幂条件都失败。

**证明。** 置 \(M=\prod_{q\in S}q\)，取充分大的整数 \(m\ge3\)，令 \(a=M^m\)、\(s=p^{p-1}a^p\)。令 \(x\equiv1\pmod a\)、\(y=s-x\)。于是 \(ps=(pa)^p\)，且 \(\gcd(x,y)=1\)，因为 \(s\) 的素因子都整除 \(a\)。用整数多项式
\[
f(X)=\frac{X^p+(s-X)^p}{ps}
=X^{p-1}+\sum_{j=2}^{p-1}\frac{\binom pj}{p}s^{j-1}(-X)^{p-j}+\frac{s^{p-1}}p.
\]
对任一 \(q\in S\)，有 \(f(x)\equiv1\pmod{q^m}\)：中间项各含 \(s\)，末项在 \(p\) 处的赋值为 \((p-1)v_p(s)-1\ge m\)，在其余 \(q\) 处分母是单位。故 \(T^p-f(x)\) 在 \(T=1\) 满足严格 Hensel 条件（\(q=p\) 时用 \(m>2\)）。局部解取 \(z_q=pa\sqrt[p]{f(x)}\)。又 \(\beta_i=x+\zeta_p^is/(1-\zeta_p^i)\)。在 \(q\ne p\) 上分母为单位；在 \(p\) 上，以 \(v_\lambda(1-\zeta_p)=1\) 规范化，
\[
v_\lambda(\beta_i-1)\ge\min\{(p-1)m,(p-1)v_p(s)-1\}>2(p-1).
\]
所以 \(\beta_i\) 也满足对应的严格 Hensel 条件。

在 \(\mathbb F_\ell^\times\) 中取阶为 \(p\) 的 \(\xi\)，指定 \(x_0=s/(1-\xi)\pmod\ell\)。此时 \(s-x_0=-\xi x_0\)，故 \(f(x_0)=0\) 且
\[
f'(x_0)=s^{-1}x_0^{p-1}(1-\xi^{-1})\ne0\quad\text{于 }\mathbb F_\ell.
\]
其 \(\ell\) 个模 \(\ell^2\) 的提升中恰有一个令 \(f=0\pmod{\ell^2}\)。选其他任一提升，与 \(x\equiv1\pmod a\) 作中国剩余合并。取代表 \(0<x<a\ell^2<s\)（末不等式对充分大 \(m\) 成立），得到正整数对。在 \(\zeta_p\equiv\xi^{-1}\) 的素处，恰有 \(x+\zeta_p y\) 消失，全部分母为单位；因 \(\prod_{i=1}^{p-1}\beta_i=Q\) 且 \(\ell\) 完全分裂，该因子的赋值为 1。最后 \(s\) 随 \(m\) 严格增加。∎

例：取 \(p=5\)、\(S=\{2,3,5\}\)、\(\ell=11\)、\(a=27000\)、\(s=5^4 a^5\)、\(x=783001\)、\(y=s-x\)。直接计算得 \(Q\equiv1\pmod{27000}\)、\(Q\equiv66\pmod{121}\)。有限复算核对了 64 组构造，包括 \(\ell^2\) 下全部规范化因子的值；全称命题由上面的证明给出。

相比[旧局部对照族](RATIONAL_NORM_SATURATION_AND_LINEAR_CLASS.md)，这里保留了精确线性类和原始局部费马解，而不只在 \(p\) 处保留局部商方程。该族不是全局伪单位状态，也不反驳在先知道全局理想条件时用有限辅助素数证明下降；它排除的是用预定有限处的开根来替代全局赋值条件。

## 3. 候选圆分证明：整除成立的精确条件

重新核读 [Bartolomé–Mihăilescu，arXiv:2108.08572v4，定义 2、引理 5–6](https://arxiv.org/html/2108.08572v4)。[旧审查](CANDIDATE_AUDIT.md)指出，从两个整除推不出乘积整除。以下加入候选稿所需的共轭支撑和配对权重，给出乘积整除的精确边界，不假定其余引理已证。

设非单位整数理想 \(\mathfrak A\) 的 \(G=\mathrm{Gal}(K/\mathbb Q)\) 共轭两两互素，\((Z)=\prod_{g\in G}\mathfrak A^g\)、\(Z>1\)。设 \(t=\sum_g n_g g\)、\(n_g\ge0\)，且 \(n_g+n_{\jmath g}=2k\)，其中 \(\jmath\) 为复共轭。候选式写为
\[
(\beta)=\mathfrak A^t,\qquad \beta-Z^k=D\chi,\qquad \chi\in O_K,\quad \gcd(D,Z)=1.
\]
\(Z\) 是候选稿的圆分范数根，不必是原始费马坐标。精确地，
\[
((\chi),(\beta))=((Z^k),(\beta))=\prod_g(\mathfrak A^g)^{\min(n_g,k)}.
\]
在 \(\mathfrak P\mid\beta\) 上，\(D\) 是单位；加减 \(\beta\) 不改变与 \((\beta)\) 的理想最大公因子。若 \(\mathfrak P\mid\mathfrak A^g\) 且 \(e=v_{\mathfrak P}(\mathfrak A^g)>0\)，则 \(Z^k\) 和 \(\beta\) 的赋值分别为 \(ke\) 和 \(n_ge\)，不存在其他标签的贡献。

所以所需的 \(\beta\mid\chi\) **当且仅当**所有 \(n_g\le k\)。由配对和为 \(2k\)，又等价于 \(t=kN\)，其中 \(N=\sum_g g\)。这恰好是候选稿不能用来获得最终矛盾的平衡算子。只要 \(t\ne kN\)，就有 \(n_g>k\) 的标签，使 \(v_{\mathfrak P}(\chi)=ke<n_ge\)。这一步不取决于怎样把 \(t\) 分成两项。

若再使用候选式 \(\beta\bar\beta=Z^{2k}\)，还能保留一个大小限制。对 \(t\ne kN\)，\(\chi\ne0\)；每个嵌入下 \(|\sigma(\beta)|=Z^k\)。将 \(|N_{K/\mathbb Q}(D\chi)|\le (2Z^k)^{p-1}\) 与 \(|N_{K/\mathbb Q}(\chi)|\ge Z^{\sum_g\min(n_g,k)}\) 比较，得
\[
|D|\le 2Z^{\sum_g(n_g-k)_+/(p-1)}.
\]
**实际圆分算例。** 取 \(p=7\)、\(\zeta=\zeta_7\)、\(\alpha_0=1+2\zeta\)，则 \(N_{K/\mathbb Q}(\alpha_0)=(1+2^7)/3=43\)，是完全分裂的素数。故 \(\mathfrak A=(\alpha_0)\) 的共轭两两互素。以原稿式 (16) 记 Fueter 元素 \(\psi_2=\sigma_3+\sigma_5+\sigma_6\)，取 \(t=2\psi_2\in J_1\)：权重为 2，且 \(2(3+5+6)\equiv0\pmod7\)。令 \(b=\alpha_0^{\psi_2}\)、\(\beta=b^2\)，则 \(b\bar b=43\)、\(\beta\equiv43\pmod{2O_K}\)，因为 \(\alpha_0\equiv1\pmod{2O_K}\)。甚至有 \(\beta\equiv1\pmod{(1-\zeta)^2}\)：各因子 \(1+2\zeta^g\equiv3-2g(1-\zeta)\)，线性项之和消失，且 \(3^6\equiv1\pmod7\)。取 \(D=2\)、\(\chi=(\beta-43)/2\)，在任一 \(\mathfrak A^{\sigma_g}\)、\(g\in\{3,5,6\}\) 上，\(v(\chi)=1<2=v(\beta)\)。这复现了有非平凡 \(D\) 的整除失败，包括候选稿用到的权重及归一化；并未声称 \(\mathfrak A\) 来自候选稿的原始商方程。

上述大小界不排除 \(D>1\)，更不推出素数 2 必须在实圆分域完全分裂。此处排除的是这条整除修复，不是否定其他圆分证明。

## 4. 可替代下降的高度输入

设本原正整数 \(x,y,z\) 满足 \(x^p+y^p=z^p\)、\(p\ge5\)。初等因子分解给出
\[
\log(x^py^pz^p)>p(p-1)\log 2.
\]
若 \(p\nmid x+y\)，因子 \(x+y\) 与商互素，故 \(x+y\) 本身是整数 \(p\) 次方，至少为 \(2^p\)。若 \(p\mid x+y\)，则 \(x+y\ge p^{p-1}>2^p\)，由 \(v_p(x+y)=pv_p(z)-1\) 得出。两种情形皆有 \(2z>x+y\ge2^p\)，即给所述下界。无需导入更强的已发表初等下界（见 [Mochizuki 等，Lemma 5.7](https://www.jstage.jst.go.jp/article/kodaimath/45/2/45_175/_article/-char/en)）。

**充分条件。** 若能独立证明每个互素正整数等式 \(A+B=C\) 满足
\[
ABC\le\max\{\exp(10^7),\operatorname{rad}(ABC)^{10000}\},\tag{H}
\]
则可与已有有界手稿合成完整 FLT。实际上只需证明 \(A=x^p,B=y^p,C=z^p\)、\(p>10000\) 的特例：此时 \(\operatorname{rad}(ABC)\le xyz=(ABC)^{1/p}\)，故第二项严格小于 \(ABC\)。第一项要求 \(\log(ABC)\le10^7\)，又与上述初等下界矛盾（用 \(\log 2>1/2\) 即可）。奇指数的有符号等式经移项归为正整数等式，偶指数由主稿约化处理。

[Zhou，arXiv:2503.14510v1](https://arxiv.org/html/2503.14510v1) 的推论 3.3 声称更强的界；取 \(\epsilon=1/10\) 时阈值的对数为 \(40000\log 10<10^7\)，根指数为 \(33/10<10000\)。这里只核对该界若有效便足够，不将其作为已证输入。该预印本的高度估计明确用到 \(\mu_6\) 版 IUT 输入；见原稿第 2.1 节、[Scholze–Stix 异议](https://www.math.uni-bonn.de/people/scholze/WhyABCisStillaConjecture.pdf)、[Mochizuki 回应](https://www.kurims.kyoto-u.ac.jp/~motizuki/Cmt2018-05.pdf)和 [LANA 2026 年 7 月中期报告](https://github.com/katobungen/LANA_report_202607)。本页的衔接不调用该预印本推论 4.5 证明中指向已知解列表的定理 4.1。

**下一步。** 圆分路线优先研究能同时使用第 1 节两条精确整数等式的全局不变量，不把预定有限局部筛或继续加深同一塔当成全局输入。若改走高度路线，首项验收是独立证明 (H) 或其费马特例。当前两条路线均未闭合，无新增指数覆盖。

<a id="all-exponent-height-window"></a>

## 5. 与现有连续区间直接衔接的高度界（2026-12-08）

令 \(B=2\,147\,483\,867\)，这是手稿两种情形连续覆盖区间所不含的右端点。对任一剩余本原正整数三元组 \(x^p+y^p=z^p,\ p\ge B\)，上节的分解给 \(z>2^{p-1}\)，并且 \(\operatorname{rad}(xyz)\le xyz<z^3\)。因此，若能从独立的圆分论证得到如下显式上界，其中的 \(C\) 与整数点、素指数均无关，
\[
 z^p\le C\operatorname{rad}(xyz)^2,\qquad
 \log_2 C\le (B-1)(B-6)=4\,611\,686\,943\,992\,886\,626 ,
\]
便会同时排除两种情形。因为第一式迫使 \(2^{(p-1)(p-6)}<z^{p-6}<C\)，而 \((p-1)(p-6)\) 在该范围递增。这个数是足够的常数阈值；尚无已核实的圆分估计达到这一步。先前的 (H) 仍是另一种充分条件。[连续区间的最后一份证书](FERMAT_EIGHTH_PRIME_ABOVE_THE_HHO_TABLE.md)

圆分域随 \(p\) 变化时，允许估计的常数及根指数也随 \(p\) 变化。具体地，只须对每个剩余素数有 \(C_p>0\)、\(0<3\lambda_p<p\)，满足
\[
 z^p\le C_p\operatorname{rad}(xyz)^{\lambda_p},\qquad
 \log_2 C_p\le(p-1)(p-3\lambda_p).
\]
上述两条初等不等式迫使 \(2^{(p-1)(p-3\lambda_p)}<z^{p-3\lambda_p}<C_p\)。可按这个阈值逐指数检验圆分因子的带重上界。

Alpöge 公布的有理 \(abc\) 声明在 \(n=0\) 时，应用于 \((x^p,y^p,z^p)\) 正好给右端指数二，但所列 \(C=2^{2^{2^{90}}}\)，超出上述衔接阈值。该文件以 \(\texttt{sorry}\) 结束。即便暂取这条声明，上述直接比较也只排除 \((p-1)(p-6)\ge\log_2 C\) 的指数，不能据此填满至 \(B\) 的区间。原包其余参数 \(n>0\) 取 \(\lambda_n=1+1/(n+1)\)、\(C_n=2^{2^{2^{12n+90}}}\)。在 \(B\le p\le2B\) 内，阈值 \((p-1)(p-3\lambda_n)<(2B)^2\) 仍小于每个 \(\log_2 C_n\)。改选这个参数也无法用上述比较填满区间。Zhou 的预印本使用另一套常数及上文列出的 IUT 前提。[原始声明包](https://alpo.ge/statements_only.tar.gz) · [有理不等式与常数的说明](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/#st-AbcInequalityRationals) · [Zhou 的陈述及证明依赖](https://arxiv.org/html/2503.14510v1)

<details>
<summary>用 Lean 复核整数幂的高度比较</summary>

令 \(u=p-1,\ k=\lambda_p\in\mathbf N,\ v=p-3k>0,\ r=\operatorname{rad}(xyz)\)，且 \(C\) 为正整数。以下定理把所需的圆分因子上界保留为假设 `upper`，用到的根估计还可放宽为 \(r\le z^3\)。Lean 4.34.0 已核过此推论。公理检查只列出 `propext`。

```lean
import Std

theorem fermatHeightIncompatible (z r C u v k : Nat) (hv : v ≠ 0)
    (lower : 2 ^ u < z) (rad : r ≤ z ^ 3)
    (upper : z ^ (3 * k + v) ≤ C * r ^ k)
    (bound : C ≤ 2 ^ (u * v)) : False := by
  have hz : 0 < z := Nat.lt_trans (Nat.pow_pos (by decide : 0 < 2)) lower
  have hr : r ^ k ≤ z ^ (3 * k) := by
    simpa only [Nat.pow_mul] using Nat.pow_le_pow_left rad k
  have h : z ^ (3 * k) * z ^ v ≤ z ^ (3 * k) * C := calc
    z ^ (3 * k) * z ^ v = z ^ (3 * k + v) := (Nat.pow_add _ _ _).symm
    _ ≤ C * r ^ k := upper
    _ ≤ C * z ^ (3 * k) := Nat.mul_le_mul_left _ hr
    _ = _ := Nat.mul_comm _ _
  have cut := Nat.le_of_mul_le_mul_left h (Nat.pow_pos hz)
  have hl : 2 ^ (u * v) < z ^ v := by
    simpa only [Nat.pow_mul] using Nat.pow_lt_pow_left lower hv
  exact (Nat.not_lt_of_ge (Nat.le_trans cut bound)) hl

#print axioms fermatHeightIncompatible
```

</details>

<a id="three-linear-roots-and-candidate-heights"></a>

## 6. 两种情形的三个整数根与候选高度（2026-12-08）

在有理整数上写 \(x^p+y^p=H^p,\ 0<x\le y<H,\ (x,y)=1\)，\(p\ge5\) 为素数。对 \(i=x,y,H\) 置 \(\delta_i=p\) 若 \(p\mid i\)，否则置一。第一情形三者均为一，第二情形恰有一个为 \(p\)，允许被 \(p\) 整除的坐标出现在任一大小位置。令
\[
 A=H-y=u^p/\delta_x,\quad B=H-x=v^p/\delta_y,\quad
 s=x+y=d^p/\delta_H,\quad N=A+B,\quad H=(s+N)/2.                 \tag{H1}
\]
根 \(u,v,d\) 均为正整数，分别整除 \(x,y,H\)，各自与所余的整数因子互素。以 \(d\) 为例，\(x+y\) 与 \((x^p+y^p)/(x+y)\) 在 \(p\) 外互素，且 \(p\mid H\) 时 \(v_p(x+y)=p v_p(H)-1\)。另外两边由有符号置换得到。特别是 \(d\mid s\)，所以 **\(d\mid N=2H-s\)**。给定两侧根 \(u,v\) 和三个系数，第三个根只须在一个已知正整数 \(N\) 的因子中寻找。[三组原重数与互素性](FERMAT_LINEAR_ROOT_SUM_AND_COORDINATE_GAP.md) · [三根到原点的映射 (4)](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md)

**候选集的大小。** 固定整数 \(P\ge5\)。把 \(p\ge P\)、\(H\le X\) 且通过上述线性根条件的不同最大坐标放入 \(\mathcal E_P(X)\)。筛选时要求 \(H>2^{p-1}\)、三原坐标两两互素，并从 (H1) 恢复 \(x=H-B,\ y=H-A\) 及其符号和大小。此处不要求费马幂和等式。对任意 \(\epsilon>0\)，
\[
                 \#\mathcal E_P(X)\ll_{P,\epsilon} X^{2/P+\epsilon}.       \tag{H2}
\]
事实上 \(p<1+\log_2 X\)，系数组合共四种，两个侧根各小于等于 \((pX)^{1/p}\)，而 \(N<2X\)。候选的 \(d\) 至多有 \(\tau(N)\) 个，每个 \(d\) 只给一个 \(H\)。对任意 \(\eta>0\)，\(\tau(N)\ll_\eta N^\eta\) 可逐素证明。充分大的 \(q\) 有 \(j+1\le q^{\eta j}\)，其余有限个素数各只损失一个常数。又 \(p^{2/p}\) 有统一上界。对各 \(p\) 求和并用 \(\eta=\epsilon/2\) 吸收对数即得 (H2)。取 \(P=2\,147\,483\,867\) 即涵盖全部剩余素指数。这里计数的是最大坐标 \(H\)，筛外每个高度同时排除两种情形。

<a id="all-integer-exponents-original-height"></a>

**回到任意整数指数的原高度。** 若奇整数 \(m\ge5\) 为合数，令 \(L\) 为三个正线性因子中的任一个，并令 \(z_L\) 为对应坐标。对 \(q\mid L\)，另两坐标都是 \(q\) 的单位。奇素数上的幂和赋值公式以及 \(m\) 为奇数时的二进赋值给出
\[
 v_q(L)=m v_q(z_L)-v_q(m),\qquad
 \delta_L=\prod_{q\mid\gcd(m,L)}q^{v_q(m)},\qquad L=n_L^m/\delta_L .
\]
这里 \(n_L=\prod_{q\mid L}q^{v_q(z_L)}\) 仍与 \(z_L/n_L\) 互素。三个 \(L\) 两两互素，因为它们的素因子分别整除三个互素坐标。每颗 \(q\mid m\) 的全幂可分给三个标记之一或不分配，至多 \(4^{\omega(m)}\le m^2\) 种。又因 \(v_q(m)\le m-1\)，\(n_L\mid L\)。同样有 \(d\mid A+B\)。对任一奇 \(m\ge P\) 的本原点，\(d\ge2\) 且 \(2H>x+y=d^m/\delta_H\ge 2^m/m\)。定义筛时只保留满足此高度下界的候选。由 \(2^{m/2}\ge m\) 得 \(m<2\log_2(2X)\)，故标记数与对 \(m\) 的求和只损失对数的幂。(H2) 的计数仍给 \(O_{P,\epsilon}(X^{2/P+\epsilon})\) 个原高度，允许全部奇 \(m\ge P\)。

对于 \(n=2m\)、\(m\ge P\) 为奇数，在原方程上取 \((x^2,y^2,H^2)\) 并用奇指数 \(m\) 的筛。若记 \(\mathcal H_P(X)\) 为通过上述奇指数筛的 \(H\le X\)，并入平方 \(H^2\) 通过奇指数筛的 \(H\le X\)，则
\[
             \#\mathcal H_P(X)\ll_{P,\epsilon} X^{4/P+\epsilon}.
             \tag{H2a}
\]
这是分别以 \(X,X^2\) 为界应用上一段，再用 \(H\mapsto H^2\) 的单射性。取 \(P=2\,147\,483\,867\)。指数 \(4\) 的倍数以及带小于 \(P\) 的奇素因子的指数已有覆盖，其余整数指数必为上述两类。因此在 (H2a) 集合之外，**对于原最大坐标 \(H\) 的所有整数指数 \(n>2\)** 都能排除反例。这个结论可在检验费马等式以前使用；集合内仍需逐点反证。

**与点数和指数密度的关系。** 对确实满足幂和等式的点，既有三根覆盖是几何整的 \(p^2\) 次平面曲线。正根两两互素，射影点 \([u:v:d]\) 唯一确定本原代表和 (H1) 的原点，其射影高度至多 \((2pX)^{1/p}\)。Castryck–Cluckers–Dittmann–Nguyen 定理 2 对次数 \(D\) 的整平面曲线给出 \(O(D^4T^{2/D})\) 的有理点数上界，常数与曲线无关。四种系数组合只是三根覆盖的置换和有理数域上的扭曲。故每个 \(p\) 至多给 \(O(p^8(2pX)^{2/p^3})\) 个本原点。固定 \(P\)，单列可能的 \(p=P\)，对 \(P+1\le p<1+\log_2 X\) 求和，余项为 \(O_P((1+\log X)^9 X^{2/(P+1)^3})\)。全部点数因此为 \(O_P(X^{2/P^3})\)。此界用于曲线上的点，(H2) 则在检验曲线方程以前就能生成候选。[三根覆盖的次数和几何不可约性，§2](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md) · [定理 2 原文](https://rcluckers.perso.math.cnrs.fr/prints/Cast-Cl-Ditt-Nguy.pdf#page=5)

若按整数指数 \(n\) 计，Brown–Freedman 定理 4 已给出两种情形共同成立的指数集具有均匀密度一。其证明用 Faltings 有限性，使每个固定素数 \(q\ge5\) 只能整除有限多个假想反例指数，再对 \(q\) 筛。这一外部结果没有指定剩余的某颗素指数。[Brown–Freedman 定理 4](https://www.sfu.ca/~vjungic/tbrown/tom-37.pdf#page=4)

<a id="three-cofactors-at-one-third-depth"></a>

## 7. 从候选高度到三条边的精确整数检验

从 (H1) 的候选取 \(a_1=x,a_2=y,a_3=-H\)，记 \(n_i=u,v,d\) 分别对应三项，\(R_i=|a_i|/n_i\)，\(E=x^p+y^p-H^p\)。三坐标两两互素，且 \((n_i,R_i)=1\)。对每个 \(i\) 自动有 \(n_i^p\mid E\)。事实上对应的另两项的 \(p\) 次幂和被它们的和整除。在 \(p\mid n_i\) 时该和的 \(p\) 赋值为 \(p v_p(n_i)-1\)，其幂和商模 \(p\) 等于零，补足一位。这个整除只用线性根条件。

**共同深度判据。** 对 \(p\ge37\)，预先保留满足以下必要实数条件的候选，
\[
 H>(p+1)^p/2,\quad x+y>H,\quad x^p\ge H^{p-1},\quad
 2x^p\le H^p\le 2y^p .
\]
第一个是文献引理 5.7 的初等结论。幂和等式给出 \((x+y)^p>H^p\)。其余两项来自排序及 \(H^p-y^p\ge(H-y)H^{p-1}\)。置
\[
 r=\lfloor p/3\rfloor,\quad (k_1,k_2,k_3)=(r,r,p-1-2r).
\]
则对这批候选有以下等价关系，无普通类秩或 Vandiver 假设，
\[
 E=0\quad\Longleftrightarrow\quad R_i^{k_i}\mid E\ \ (i=1,2,3),
 \qquad \max k_i=\lceil (p-1)/3\rceil .                            \tag{H3}
\]
证明取 \(M=\prod_i n_i^p R_i^{k_i}=\prod_i n_i^{p-k_i}|a_i|^{k_i}\)。若右侧成立，由互素性有 \(M\mid E\)。又 \(v^p\ge H-x\ge H/(2p)\)，最后一步由 \(x\le2^{-1/p}H\) 及 \((1-1/(2p))^p\ge1/2\) 得到。另有 \(d^p\ge s>H,\ u\ge1\)。对 \(M^p\) 分别代入这些不等式及 \(x^p,y^p\) 的下界，得到
\[
                 M^p>\frac{H^{p^2+1}}{2^p p^{\,p-r}}.
\]
分子中 \(H\) 的指数为 \(2p+(p-1)(2r+k_3)=p^2+1\)。对 \(p\ge37\)，\(p^r\ge 16^r=2^{4r}\ge2^{p+1}\)，所以 \(H>(p+1)^p/2>2^p p^{p-r}\)。由此 \(M>H^p>|E|\)，整除迫使 \(E=0\)。反向由等式立即得到。该文的初等引理还将 §5 随指数变化的充分阈值提高为 \(\log_2 C_p\le(p-3\lambda_p)(p\log_2(p+1)-1)\)。圆分因子的高度上界仍待证明。[引理 5.7 及三种位置的初等证明](https://wrap.warwick.ac.uk/id/eprint/165297/1/WRAP-Explicit-estimates-in-inter-universal-Teichmuller-theory-Fesenko-22.pdf#page=51)

**在同一候选上逐边取余。** 令 \(L_1,L_2\) 为包含 \(a_i\) 的两个带符号坐标和，即 \(a_i+a_j,a_i+a_\ell\)。它们都是 (H1) 中已知的线性幂，只差符号。对 \(1\le k\le p\)，
\[
 E\equiv\sum_{j=0}^{k-1}\binom pj(-a_i)^j
          (L_1^{p-j}+L_2^{p-j})\pmod{R_i^k}.                       \tag{H4}
\]
这是把另外两个坐标写成 \(L_1-a_i,L_2-a_i\) 后作二项展开。以最大坐标边为例，置 \(R=H/d,\ C=(A^p+B^p)/N\)。因 \(s=d^p/\delta_H\) 且 \((R,d)=1\)，故 \((R,s)=1\)。由 \(N=2H-s\) 得 \((R,N)=1\)。第一层要求 \(R\mid C\)。在此条件下，第二层的充要条件是
\[
 N(C/R)\equiv p d(A^{p-1}+B^{p-1})\pmod R.                       \tag{H5}
\]
在第一层通过时，对每个 \(q\mid R\)，\(q\nmid pABN\)，\(-B/A\bmod q\) 的阶为 \(p\)。因此 \(A^{p-1}+B^{p-1}\ne0\bmod q\)，否则该根等于 \(-1\)。通过第二层还强制 \((R,C/R)=1\)，保留了 \(R\) 的全部原重数。在另外两边用 (H4) 的有符号形式即可。若需进一步开根，\(q\) 处的初始根 \(-B/A\bmod q\) 已由两侧整数根确定，因 \(q\ne p\) 其逐层 Hensel 提升唯一。[此前在余因子子集上按相位重构](FERMAT_MARKED_RAY_CLASSES_AND_TWO_ORIENTATION_PHASES.md)

例取 \(p=7\)，三个系数均为一，\((u,v,d)=(2,113,145)\)。由 (H1) 得 \(H=791453567342785,\ R=5458300464433\)。三坐标两两互素、各线性根整除对应坐标且 \(d\mid N\)，但 \(C\bmod R=849422467618\)。这个算例说明第一层怎样取余。此处 \((u,x/u)=2\)，完整的线性根筛也会将它剔除。一般情形尚缺的是从三条边的相关性证明，至少一条边在 (H3) 所定深度以前出现非零余数。逐层检验的充分性与必然出现这样的余数是两个命题。

**三条边之间强制出现的非零余数。** 置 \(F_i=(a_i+a_j)^p+(a_i+a_\ell)^p\)，其中 \(\{i,j,\ell\}=\{1,2,3\}\)。若第 \(i\) 边通过首层，则 \(R_i\mid F_i\) 且
\[
 F_j-F_\ell\equiv 2a_j^p\pmod{R_i},\qquad
 \gcd(R_i,F_j-F_\ell)=1.
\]
这是因为 \(R_i\mid a_i,\ a_j^p+a_\ell^p\equiv0\bmod R_i\)。所有 \(R_i\) 都是奇数。若 \(a_i\) 为偶，另两项皆奇，故它们的和及根 \(n_i\) 均偶，\((R_i,n_i)=1\)。若三边都通过首层，则更有
\[
 \prod_{i=1}^3\gcd(R_i,F_jF_\ell)\ \mid\
 D_p=\bigl|\operatorname{Res}_T\bigl(\Phi_{2p}(T),(1+T)^p+1\bigr)\bigr|>0 .
 \tag{H6}
\]
这里 \(\Phi_{2p}(T)=(T^p+1)/(T+1)\)。证明时取 \(g=\gcd(R_i,F_j)>1\)，在 \(\mathbb Z/g\mathbb Z\) 中置 \(t=a_\ell/a_j\)。由于 \(a_j+a_\ell=\pm n_i^p/\delta_i\)，\(t+1\) 可逆。首层给出 \(\Phi_{2p}(t)=0\)，而 \(F_j\equiv0\) 给出 \((1+t)^p+1=0\)。整系数结式的 Bézout 恒等式给出 \(g\mid D_p\)，保留 \(g\) 的全部重数。交换 \(j,\ell\) 可处理 \(F_\ell\)。上述差为单位，所以这两个公因数互素；不同 \(i\) 的 \(R_i\) 也互素，得到 (H6)。复数公共根将满足 \(|t|=|1+t|=1\)，故 \(t\) 只能是本原三次单位根，与其阶 \(2p\) 矛盾。

于是每个 \(q\mid R_i\) 都使另两式至少一个非零；在 \(q\nmid D_p\) 时另两式都非零。这些余数测在 \(R_i\) 上。(H3) 排除一个点需要某个 \(F_j\) 在它自己的 \(R_j\) 上非零，或在该边更高层读到非零。式 (H6) 限制了能同时整除别边表达式的原素幂，仅凭它还没有这样的同边结论。

<a id="one-residue-for-three-second-layers"></a>

**三边的同一个二层条件。** 置 \(S=\sum_i a_i,\ L_i=S-a_i,\ V=R_1R_2R_3\)，以及
\[
 T=\sum_i L_i^p-S^p,\qquad J=2S^{p-1}-\sum_i L_i^{p-1}.
\]
由中国剩余定理唯一确定 \(b\bmod V\)，使 \(b(V/R_i)\equiv a_i/R_i\bmod R_i\)。固定的 \(S,L_i\) 都由 (H1) 的有符号线性幂给出。此时三边的首层同时通过等价于 \(V\mid T\)。在此前提下，三边的第二层同时通过当且仅当
\[
                  T/V+p bJ\equiv0\pmod V.                          \tag{H7}
\]
若通过，则有带原重数的限制
\[
 \gcd(V,T/V)=\gcd(V,J)\mid
 B_p=\bigl|\operatorname{Res}_Z\bigl(\Phi_{2p}(Z),
              (1+Z)^{p-1}-1-Z^{p-1}\bigr)\bigr|>0 .                \tag{H8}
\]

为证 (H7)，考察同一个整系数多项式
\[
 G(Z)=\sum_i(L_i-Z)^p-(S-2Z)^p+Z^p .
\]
代入任意 \(a_i\) 都有 \(G(a_i)=E\)，因为一项相消，另外两项恰给出其余两坐标的 \(p\) 次幂。又 \(G(0)=T,\ G'(0)=pJ\)。先在各 \(R_i\) 上代入零，得到共同首层；再由 \(Vb\equiv a_i\bmod R_i^2\) 同时得到 \(E\equiv T+pVbJ\bmod V^2\)。因 \(p\nmid V\) 且 \(b\) 在 \(V\) 上是单位，通过 (H7) 给出 (H8) 的等号。取 \(g=\gcd(R_i,J)>1\)，仍用 \(t=a_\ell/a_j\bmod g\)。首层给 \(\Phi_{2p}(t)=0\)；从 \(a_i\equiv0\bmod g\) 得
\(J/a_j^{p-1}\equiv(1+t)^{p-1}-1-t^{p-1}\bmod g\)。两多项式的结式是 \(g\) 的倍数。第二个多项式非零且次数为 \(p-2\)，第一个在 \(\mathbb Q\) 上不可约且次数为 \(p-1\)，故 \(B_p\ne0\)。三个 \(R_i\) 互素，(H8) 成立。在 (H3) 的正整数候选上 \(S=x+y-H>0,\ A+B<H\)，故 \(T=(H+S)^p-S^p-A^p-B^p>0\)。因此对每个 \(q\mid V,\ q\nmid B_p\)，必有 \(v_q(T)=v_q(V)\)。在任意更高的三个规定层数上，仍可取同一 \(Z\) 同时满足 \(Z\equiv a_i\bmod R_i^{k_i}\)，再检验 \(G(Z)\) 模 \(\prod R_i^{k_i}\)。一般缺口已可只对同一候选的这些整数提出。

**整数复算。** 脚本核对了 303 个带符号二项余式、20 个含野处标记或普通标记的线性根整除式、60 个奇合数指数的线性因子赋值，以及 23 个单边局部提升。局部检验用 \(p=5,7,11\)，每个模数均含两颗素数并保留重数，分别构造在指定下一层失败及达到全部 \(p\) 层的输入。16 个模型在别边表达式上有非平凡公因数，均满足 (H6) 的单边整除界。另在上述三个指数各选三处固定模数，逐一构造三边二层通过或失败的全部八种组合，共 24 组，核对了 (H7)–(H8)。其中三组可在指定模数上全部通过。它们是按中国剩余定理合成的整数数据，未要求余因子支撑完备、三条线性幂在整数中成立。[复算脚本](verify_three_linear_root_height_tests.py)

<details>
<summary>Lean 核验的互素整除、多项式消去与二层展开</summary>

Lean 4.34.0 核验了 (H3) 最后的互素整除步骤，以及 (H7) 所用的 \(G(a_i)=E\) 消去恒等式和整数幂的一阶展开（余项被增量的平方整除）。第一条引理中的三数取为 \(n_i^pR_i^{k_i}\)，其大小比较由正文证明。

```lean
import Std

theorem threeCofactorsForceZero (e : Int) (a b c : Nat)
    (hab : a.Coprime b) (hc : (a * b).Coprime c)
    (ha : (a : Int) ∣ e) (hb : (b : Int) ∣ e) (hd : (c : Int) ∣ e)
    (short : e.natAbs < a * b * c) : e = 0 := by
  have ab := hab.mul_dvd_of_dvd_of_dvd
    (Int.ofNat_dvd_left.mp ha) (Int.ofNat_dvd_left.mp hb)
  have abc := hc.mul_dvd_of_dvd_of_dvd ab (Int.ofNat_dvd_left.mp hd)
  exact Int.natAbs_eq_zero.mp (Nat.eq_zero_of_dvd_of_lt abc short)

#print axioms threeCofactorsForceZero

theorem threeGapAtCoordinate (f : Int → Int) (a b c : Int) :
    f (b+c-a) + f (a+c-a) + f (a+b-a) - f (a+b+c-2*a) + f a =
      f a + f b + f c := by
  have hc : a+c-a = c := by omega
  have hb : a+b-a = b := by omega
  have hcancel : a+b+c-2*a = b+c-a := by omega
  rw [hc, hb, hcancel]
  omega

theorem integralPowerToFirstOrder (s h : Int) (n : Nat) :
    ∃ k : Int, (s+h)^(n+1) = s^(n+1) + ((n+1 : Nat) : Int)*s^n*h + h^2*k := by
  induction n with
  | zero => exact ⟨0, by simp [Int.pow_succ]⟩
  | succ n ih =>
    obtain ⟨t, ht⟩ := ih
    refine ⟨((n+1 : Nat) : Int)*s^n + (s+h)*t, ?_⟩
    rw [Int.pow_succ (s+h) (n+1), ht, Int.pow_succ s (n+1), Int.pow_succ s n]
    push_cast
    grind

#print axioms threeGapAtCoordinate
#print axioms integralPowerToFirstOrder
```

</details>

<a id="complete-cofactors-in-one-real-cyclotomic-norm"></a>

## 8. 三个完整余因子在同一个实圆分范数中的重数

取 (H1) 的本原整数候选，\(p\ge5\) 为素数，\(a_1=x,\ a_2=y,\ a_3=-H,\ S=x+y-H>0\)。第一情形取 \(\delta=1\)，第二情形取 \(\delta=p\)，被 \(p\) 整除的坐标可在任一位置。记 \(n_i=(u,v,d)_i,\ R_i=|a_i|/n_i\)，并置
\[
 U=n_1n_2n_3,\quad V=R_1R_2R_3,\quad w=S/U,\quad
 m=(p-1)/2,\quad h=U^{p-3}/\delta,\quad k=w^3,\quad z=h/k .
 \tag{H9}
\]
这里 \(U,w,V\) 为两两互素的正整数。确实，\(L_i=S-a_i=\pm n_i^p/\delta_i\)。在 \(q\mid n_i\) 处，\(v_q(L_i)>v_q(a_i)=v_q(n_i)\)，所以 \(v_q(S)=v_q(n_i)\)。在 \(q\mid R_i\) 处，\(S\equiv L_i\) 是单位。又 \(p\nmid V,\ (h,k)=1\)，且 \(U\) 为偶数。于是
\[
 z=\frac{\prod_i L_i}{S^3},\qquad
 \lambda=-\frac{\prod_i a_i}{S^3}=\frac{V}{U^2k}.
\]
这一步只用整数线性根和完整重数。三个归一化坐标 \(r_i=a_i/S\) 是 \(X^3-X^2+(z-\lambda)X+\lambda\) 的根。既有对称商用二、三次初等对称式给出幂和递推，固定素集定理已确定 \((S,|abc|)=U\)。本节固定上式中的 \(z\)，检验由同一组根给出的 \(V\)。[对称商 §1](SYMMETRIC_PRODUCT_CHARACTER_COVER.md) · [原重数 §1](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md) · [已有的对边余因子恢复公式 (1)](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

### 8.1 一个整系数多项式与完整线性根上的限制

记 \(A_p(z,\lambda)=\sum_i r_i^p\)，按上述首一三次式的 Newton 递推取值。令 \(K^+=\mathbb Q(\zeta_p+\zeta_p^{-1})\)，\(\kappa=2-\zeta_p-\zeta_p^{-1}\)。有
\[
 \begin{aligned}
 Q(Y)&=k^m A_p\bigl(h/k,Y/(U^2k)\bigr)\in\mathbb Z[Y],&
 Q(V)&=w^{m-1}E/U^p,\\
 F_0=Q(0)&=N_{K^+/\mathbb Q}(k-\kappa h),&
 Q(Y)&\equiv k^m-(p/\delta)Y^{m-1}\pmod{(p/\delta)U^2}.
 \end{aligned}                                                      \tag{H10}
\]
最后一式逐系数成立，\(Q\) 的次数为 \(m-1\)，首项系数恰为 \(-p/\delta\)。为证整性，写
\[
 D(t)=\prod_i(1-r_it)=(1-t)(1-\lambda t^2)+zt^2 .
\]
在 \(-p[t^p]\log D(t)\) 中，纯项为一。其余每项形如 \(c_{j\ell}z^j\lambda^\ell\)，其中 \(j\ge1,\ j+\ell\le m\)。Newton 递推给出系数为整数，特征 \(p\) 下幂和等于 \((\sum r_i)^p=1\)，故 \(p\mid c_{j\ell}\)。一次 \(z\) 项为 \(-p z\sum_{\ell=0}^{m-1}\lambda^\ell\)，由对 \(-pz/((1-t)(1-\lambda t^2))\) 取 \(t^{p-2}\) 系数得到。代入 (H10)，每个这样的单项都带整数因子 \((p/\delta)U^{p-3-2\ell}h^{j-1}k^{m-j-\ell}\)。除 \((j,\ell)=(1,m-1)\) 外，它含 \(U^2\)。这证明整性、首项及同余。将 \(\lambda\) 置零，三根变为 \(0,\alpha,\beta\)，其中 \(\alpha+\beta=1,\ \alpha\beta=z\)。写 \(\psi_p(z)=\alpha^p+\beta^p\)。其零点为 \(z^{-1}=2-\zeta_p^j-\zeta_p^{-j}\)，\(1\le j\le m\)，这是把 \(\alpha/\beta=-\zeta_p^j\) 代入所得。由 \(\psi_p(0)=1\) 得到范数公式。[Newton 恒等式](https://www-users.cse.umn.edu/~garrett/m/algebra/notes_2023-24/girard-newton.pdf) · [Dickson 多项式的两根公式](https://encyclopediaofmath.org/wiki/Dickson_polynomial)

取 \(G=(\mathbb Z/U^2\mathbb Z)^\times\)。在实际费马点上 \(Q(V)=0\)，故
\[
 [w]^3=[p/\delta]\quad\bigl(G/G^{m-1}\bigr).                         \tag{H11}
\]
因 \((3,m-1)=1\)，固定 \(p,\delta,U\) 后，\(w\) 只容许一个 \((m-1)\) 次幂陪集。特别是 \(p\equiv3\bmod4\) 时，若 \(U\) 含 \(t\) 颗不同奇素数，至多有 \(2^{-1-t}\) 的可逆剩余类能通过。各奇素处的平方字符与模四的字符按中国剩余定理独立。此比例按固定 \(U\) 的剩余类计算。

### 8.2 每颗余因子素的精确赋值

令 \(b_0=0,\ b_1=1,\ b_n=b_{n-1}-z b_{n-2}\)，故 \(b_n=(\alpha^n-\beta^n)/(\alpha-\beta)\)，重根处按多项式取值。固定 \(z\) 时有
\[
 \partial_\lambda A_p(z,0)=-p z b_{p-3}(z),\qquad
                |\operatorname{Res}_z(\psi_p,z b_{p-3})|=1.         \tag{H12}
\]
第一式可在 \(\lambda=0\) 的两个非零简单根处隐微分，再作为多项式恒等式延拓。在任一特征中，有限公共根必须有 \(z\ne0\)。若 \(\alpha=\beta\)，奇特征时 \(\psi_p\ne0\)，特征二时与 \(\alpha+\beta=1\) 冲突。否则 \(t=\alpha/\beta\) 同时满足 \(t^p=-1,\ t^{p-3}=1\)，故 \(t^2=1\)，因为 \(\gcd(2p,p-3)=2\)。\(t=1\) 将给重根，\(t=-1\) 则使两根之和为零。无穷处在特征异于 \(p\) 时由 \(\psi_p\) 的首项系数 \((-1)^m p\) 排除。在特征 \(p\) 时 \(\psi_p=1\)，且 \(z b_{p-3}\) 的 \(m-1\) 次系数为 \((-1)^{m-2}(m-1)\ne0\bmod p\)。所以齐次化后在每个剩余特征都没有公共零点，结式为单位。[整系数结式及公因数](https://arnbod.github.io/fichiers/xgcd03.pdf)

对任意 (H9) 候选，三边首层同时通过等价于 \(V\mid F_0\)。三边的第二层若也通过，则
\[
  v_q(F_0)=v_q(V)\quad(q\mid V),\qquad
  \gcd\bigl(|F_0|,(xyH)^j\bigr)=V\quad(j\ge1).                      \tag{H13}
\]
事实上 \(Q'(0)=-p k^{m-1}z b_{p-3}(z)/U^2\)。\(U,k,p\) 在 \(V\) 上都是单位，所以 (H12) 使 \(Q'(0)\) 在每个整除 \(F_0,V\) 的素处可逆。由 (H10)，\(V^2\mid E\) 等价于 \(V^2\mid Q(V)\)；展开得到 \(F_0/V\equiv-Q'(0)\bmod V\)，保留全部原重数。又 \(F_0\equiv k^m\bmod q\) 对每个 \(q\mid U\) 成立。更具体地，每个 \(q\mid V\) 在 \(K^+\) 上方只有一颗素整除 \(k-\kappa h\)，因为 \(q\ne p\) 时各共轭 \(\kappa_j\) 在剩余代数闭包中互异，而该零点由 \(k/h\bmod q\) 指定。其剩余次数为一，其赋值为 \(v_q(V)\)。这里用的是 (H10) 的新范数，对它没有 (H8) 的例外素。对满足 (H3) 必要实数条件的 \(p\ge37\) 候选，\(V^{\lceil(p-1)/3\rceil}\mid Q(V)\) 亦已等价于 \(E=0\)。

<a id="unique-real-cofactor-and-external-prime"></a>

### 8.3 实根的唯一性与被迫出现的坐标外素

令 \(H_j\) 表示次数 \(j\) 的完全齐次对称多项式，\(H_0=1\)。在三次式的每个实三根点有
\[
 \partial_\lambda A_p(z,\lambda)
       =-p z H_{m-2}(r_1^2,r_2^2,r_3^2)<0\qquad(z>0).
 \tag{H14}
\]
由 \(-\partial_\lambda\log D(t)=t^2(1-t)/D(t)\)，抽取奇数次 \(p\) 的系数。把右端写为 \(t^2/(1-\lambda t^2)-zt^4/((1-\lambda t^2)D(t))\)。在 \(1/D(t)\) 的奇次部分中，分子为 \(t(1-\lambda t^2)\)，分母为 \(D(t)D(-t)=\prod_i(1-r_i^2t^2)\)，给出 (H14)。

这里 \(r_1,r_2>1\)，第三根小于 \(-1\)。正根满足 \(\lambda=r^2+zr/(r-1)\)。右端在 \(r>1\) 严格凸，唯一最小点 \(r_0\) 满足 \(z=2r_0(r_0-1)^2\)。所以可行实三根占一个闭半轴，从双根 \(r_0\) 开始。在端点幂和为 \(2r_0^p-(2r_0-1)^p\)，向右严格减小，并由 (H10) 的负首项趋于负无穷。两相等的正整数坐标不能满足费马等式，由二进赋值即知。故对本原正整数解必须有
\[
       0<\frac{U^{p-3}}{\delta w^3}
         < z_*(p)=\frac{2(2^{1/p}-1)^2}{(2-2^{1/p})^3}.            \tag{H15}
\]
该实界是尖锐的，等坐标的实解取到端点。对固定的 \(U,w,\delta,p\)，在严格范围内恰有一个可行实数 \(Y\) 使 \(Q(Y)=0\)。若它是整数，仍须恢复原坐标。令 \(K_0=U^{p-1}/\delta\)，候选必须满足 \(w\mid Y-K_0\)。置 \(D_0=(Y-K_0)/w\)，三坐标是首一三次式
\[
                  (X-Uw)(X^2-D_0)+U^p/\delta
\]
的根。这来自 \(\prod_i(S-a_i)=S\sum_{i<j}a_i a_j-a_1a_2a_3\)。此式必须在有理数上完全分裂，从而根均为整数。已给 (H1) 根时它恢复原来的三个坐标。

**范数有坐标以外的素因子。** 对 \(p\ge37\) 的假想本原点，\(F_0>pV\)。事实上 \((1+1/p)^p>2\) 蕴含 \(z<2p/(p-1)^3\)。(H10) 的各实因子 \(1-\kappa_jz\) 为正，且 \(\sum_j\kappa_j=p\)，故 \(\psi_p(z)\ge1-pz>1/2\)。又 \(H-y\le x^p/(py^{p-1})\le x/p\)，以及 \(U^p=\delta(x+y)(H-x)(H-y)\le 2p x^p H^{3-p}\)。因 \(S\ge(1-1/p)x\)，有 \(w^p\ge H^{p-3}/(8p)\)。由已证的 \(H>2^{p-1}\) 得 \(w>\sqrt H\)，于是 \(F_0>w^{3m}/2>pH^3>pV\)。

第二情形 \(p\mid U\) 时 \(p\nmid F_0\)。第一情形 \(p\mid S,\ p\nmid U\)，故 \(p\mid w\)，而 \(v_p(F_0)=1\)，由 \(F_0\equiv(-1)^m p h^m\bmod p^2\) 得出。\(q\mid w,\ q\ne p\) 时 \(q\nmid F_0\)，因为 \((k,h)=1\)。结合 (H13)，可得
\[
 N=\frac{F_0}{(p/\delta)V}>1,\qquad
 (N,p\,xyH\,w)=1,\qquad q\mid N\ \Longrightarrow\ q\equiv\pm1\bmod p .
 \tag{H16}
\]
最后的剩余类来自 \(k/h=\kappa_j\) 在 \(\mathbf F_q\) 中成立，Frobenius 必须固定 \(\{\zeta^j,\zeta^{-j}\}\)。若为第一情形且 \(p\equiv3\bmod4\)，至少有一颗 \(q\equiv-1\bmod p\) 在 \(N\) 中有奇重数。因为 \(V\equiv1\bmod p\)（每颗余因子素上原坐标比给出阶 \(p\)），而 \(F_0/p\equiv(-1)^m h^m=-1\bmod p\)。对所有 \(q\mid N\)，由完整整数点得到的 \(\bar\lambda\ne0\) 必为 \(A_p(\bar z,\lambda)/\lambda\) 的根，此处 \(\psi_p(\bar z)=0\) 且零根由 (H12) 为单根。该非零根对应的三次式还必须在 \(\mathbf F_q\) 完全分裂。

<a id="whole-complementary-norm-test"></a>

**整个余商的整数检验。** 令 \(M=U^2k,\ K_0=U^2 h\)，并定义
\[
 C_p(Z,Y)=\frac{\psi_p(Z)-A_p(Z,Y)}{p ZY},\qquad
 B_p^\circ(Y)=N_{K^+/\mathbb Q}\!\left(\kappa^{m-2}C_p(1/\kappa,Y)\right).
\]
由 §8.1 的系数计算，\(C_p\in\mathbb Z[Z,Y]\) 的总次数为 \(m-2\)，作为 \(Y\) 的多项式首一，且 \(C_p(Z,0)=b_{p-3}(Z)\)。于是 \(B_p^\circ\in\mathbb Z[Y]\)，次数 \(d=m(m-2)\)，常数项为 \(\pm1\)。最后这一点由 (H12) 得到，因为 \(\psi_p(0)=1\)，且 \(\prod_j\kappa_j=p\)。从 (H10) 减去常数项得到严格整数恒等式 \(F_0-Q(V)=(p/\delta)V M^{m-2}C_p(K_0/M,V/M)\)。在假想费马点上，(H16) 的完整余商遂满足
\[
 N=M^{m-2}C_p(K_0/M,V/M),\qquad
                    N\mid M^{d} B_p^\circ(V/M).                    \tag{H17}
\]
为证整除，取 \(q^e\Vert N\)。因 (H16) 给出 \(q\equiv\pm1\bmod p\)，\(q\) 在 \(K^+\) 完全分裂。在唯一使 \(k-\kappa h\) 消失的嵌入有 \(v_q(k-\kappa h)=e\)。故 \(K_0/M\equiv1/\kappa\bmod q^e\)。第一式使 \(C_p(K_0/M,V/M)\equiv0\bmod q^e\)。换入 \(1/\kappa\)、清单位分母并取范数，即得第二式，且每颗原素幂都被保留。这里 \(B_p^\circ\) 仅依赖 \(p\)，与 (H8) 的 \(B_p\) 含义不同。

<a id="whole-coordinate-cubic-modulo-quotient"></a>

**把整商检验移到三个原坐标。** 令 \(\nu=m-2,\ d=m\nu\)。可以消去 (H17) 右侧的 \(V/M\)，得到只依赖 \(p\) 的坐标多项式。在任何 (H16) 的假想点上都有
\[
 \begin{aligned}
 \mathcal D_p(X)&=N_{K^+/\mathbb Q}\!\left(
 [\kappa(X-1)]^\nu C_p\!\left(1/\kappa,\ X^2+\frac{X}{\kappa(X-1)}\right)\right),\\
 P_{z,\lambda}(X)&=X^3-X^2+(z-\lambda)X+\lambda,\qquad
 P_{z,\lambda}(X)\mid\mathcal D_p(X)\ \text{in }(\mathbb Z/N\mathbb Z)[X].
 \end{aligned}                                                       \tag{H18}
\]
整性可逐项看出。把 \(C_p\) 中的单项式 \(Z^jY^\ell\) 换入并清分母，所得项为 \(\kappa^{\nu-j-\ell}(X-1)^{\nu-\ell}[\kappa(X-1)X^2+X]^\ell\)。因此 \(\mathcal D_p\in\mathbb Z[X]\)，次数 \(3d\)，首项系数 \(p^\nu\)，\(|\mathcal D_p(0)|=\mathcal D_p(1)=1\)。

对任意 \(q^e\Vert N\)，在 (H17) 选出的嵌入下有 \(1/\kappa\equiv z\) 且 \(C_p(1/\kappa,\lambda)\equiv0\bmod q^e\)。在模 \(q^e\) 再除以首一多项式 \(P_{z,\lambda}(X)\) 的商环中，\(P_{z,\lambda}(1)=z\) 是单位，故 \(X-1\) 可逆。三次式关系给出 \(X^2+zX/(X-1)=\lambda\)，从而 (H18) 范数的这个因子在商环中为零。合并 \(N\) 的所有素幂，得到整个三次式整除的结论，即使两坐标模 \(q\) 重合也成立。

特别地，将 \(S^{3d}\mathcal D_p(a_i/S)\) 取在三个原坐标 \(a_i=x,y,-H\) 上，所得整数的最大公因数必须是 \(N\) 的倍数。前两项严格为正。事实上，对每个实共轭 \(\kappa_j\)，\(1/\kappa_j>1/4>z_*(p)\)，后一不等式由 \(2^{1/p}\le2^{1/5}<6/5\) 得到。给定 \(X>1\)，取 \(\lambda=X^2+X/(\kappa_j(X-1))\)，就处在 §8.3 的可行半线上。该半线上的幂和最大值已小于零，而 \(\psi_p(1/\kappa_j)=0\)，故 \(C_p(1/\kappa_j,\lambda)>0\)。这样就得到可由原坐标计算的正公因数检验。要导出矛盾，仍须对由同一组三个完整线性根给出的整数坐标证明相应的非整除。

<a id="full-quotient-quadratic-reciprocity"></a>

**全体外素的二次互反检验。** \(V,N\) 均为正奇数，且与 \(\delta w\) 互素。把全部素因子连同原重数计入，Jacobi 符号给出
\[
 \left(\frac{-\delta w}{V}\right)=1,\qquad
 \left(\frac{-\delta w}{N}\right)=
 \begin{cases}(-1)^m&\delta=1,\\1&\delta=p.\end{cases}             \tag{H19}
\]
先从实圆分范数计算。对 \(q\mid VN\)，在剩余域的代数闭包中选取使范数因子模 \(q\) 消失的嵌入。令 \(2s\equiv1\bmod p,\ D=\zeta^{s}-\zeta^{-s}\)，其中 \(\zeta\) 是该嵌入的本原 \(p\) 次根。则 \(D^2=-\kappa\)。若 \(q\equiv\epsilon_q\bmod p\)，其中 \(\epsilon_q=\pm1\)，就有 \(D^q=\epsilon_qD\)。因 \(\kappa\equiv k/h\bmod q\)，\(-\kappa\) 与 \(-\delta w\) 同平方类，故 \((-\delta w/q)=\epsilon_q\)。乘上全部原重数，得到与分母模 \(p\) 同余的符号。所有 \(q\mid V\) 均为 \(1\bmod p\)。第一情形 \(N\equiv(-1)^m\bmod p\) 见 (H16) 的计算；第二情形由下面的模 \(U^2\) 公式及 \(p\mid U\) 得 \(N\equiv1\bmod p\)。

在有理整数上独立计算会给出完全相同的两个符号。用坐标三次式、(H10) 的系数同余及 \(F_0=(p/\delta)VN\) 可得
\[
 V\equiv K_0\bmod w,\qquad N\equiv V^{m-2}\bmod U^2,\qquad
 N\equiv(-1)^m\delta^{\,2-m}U^{2m(m-2)}\bmod w .
\]
第三式用 \(F_0\equiv(-1)^m p h^m\bmod w^3\)。第一情形 \(p\mid w\) 时，除去 \(p\) 仍保留模 \(w\) 的精度。第二情形在 (H10) 中模 \(p\) 有 \(w^{3m}\equiv V^{m-1}\equiv1\)，故 \((w/p)=1\)。若 \(p\equiv1\bmod4\)，(H10) 模四给 \(V\equiv1\)，进而 \(N\equiv1\bmod4\)。将上面模 \(w\) 的两式代入二次互反律，两符号都是一。若 \(p\equiv3\bmod4\)，第一情形由 (H10) 得 \(w\equiv3\bmod4\)，从而对 \(L=V,N\) 有 \((-w/L)=(L/w)\)，依次为 \(1,-1\)。第二情形得 \(w\equiv1\bmod4\)，且 \(V,N\equiv1\bmod p\)。此时 \((-p/L)=(L/p)=1\)，又 \((L/w)=(p/w)=(w/p)=1\)。所以两种情形的完整二次特征乘积都已由原整数同余决定，仅用这个符号无法证明 (H18) 的整除失效。

**唯一实根的有理性。** 在固定非零 \(U\) 和标记 \(\delta\)、令 \(w\) 为不定元时，\(Q(Y)\) 在 \(\mathbb Q(w)[Y]\) 中不可约。\(p=5\) 时 \(Q\) 为一次式。对 \(p\ge7\)，对称商的不可约方程用 \(e_2/S^2=Z-\lambda,\ e_3/S^3=-\lambda\) 作可逆线性代换便给出 \(A_p(Z,\lambda)\)。它在 \(\mathbb Q(Z)\) 上有次数 \(m-1\)。代入 \(Z=h/w^3\) 给出次数三的函数域扩张，且 \((3,m-1)=1\)，故根的扩域次数仍为 \(m-1\)。最后对 \(\lambda\) 作 (H10) 的非零标量变换即得结论。一般参数的不可约性留下了指定整数 \(w\) 的特化问题。[对称商不可约性的原证明](SYMMETRIC_PRODUCT_CHARACTER_COVER.md)

### 8.4 两个可以逐项复算的检验

取 \(p=5,\ (u,v,d)=(137,275,232)\)，野处标记在 \(y\)。由 (H1) 得
\[
 (x,y,H)=(202909160257,469200170175,517461894632).
\]
这三数两两互素，三个根都收集对应坐标在其支撑上的完整重数，且满足 §7 所列四个实数不等式。此时 \(U=8740600,\ w=17693,\ \gcd(F_0,V)=1<V\)，故同一个范数直接淘汰该候选。此例另有 \(h/k>1\)，也违反 (H15)。它检验完整整数根的实现，指数五已在既有覆盖内。

再取连续覆盖上端的 \(p=2147483867\)，以及 \(q=10p-1=21474838669\)，两者均为素数。在 \(\mathbf F_q\) 中取 \((a,1,c)=(11,1,19432703523)\)。这时 \(a^p+1+c^p=0,\ z=21465747782,\ \psi_p(z)=0\)，三坐标、三条线性因子、坐标和均为单位。因此得到 (H16) 所需的非零分支。更强地，在该点 \((a^p+1+c^p,z)\) 对 \((a,c)\) 的 Jacobi 行列式模 \(q\) 为 \(14550657760\)。因 \(\psi_p\) 在这里有单根，换为 \((a^p+1+c^p,\psi_p(z))\) 后行列式仍为单位。对任意 \(e\ge1\)，多变量 Hensel 引理把右端 \((0,q^e)\) 提升为同一剩余点上的 \(\mathbb Z_q\) 解。分母 \(S\) 为单位，可先清去分母。又 \((p,q-1)=1,\ q\ne p\)，三条带标记线性因子在 \(\mathbb Z_q\) 都可开 \(p\) 次根。因此这一颗外素能容纳任意指定的范数重数，包括奇重数。这一计算涉及一处完备域。[多变量 Hensel 引理，定理 3.3](https://kconrad.math.uconn.edu/blurbs/gradnumthy/multivarhensel.pdf#page=3) · [整数、结式和局部提升复算](verify_complete_cofactor_norm.py)

脚本还对从 \(5\) 到 \(43\) 的十二个素指数逐一检验了 (H12)、(H14) 的多项式恒等式及两种标记的 (H10) 系数。在 \(p=11,\ q=43\) 时，取 \((a,1,c)=(875,1,1153)\)，有 \(z\equiv1228,\ \lambda\equiv1131\bmod43^2\)。费马同余和 (H17) 的多项式同余同时成立，(H18) 的三次式除法余项的三个系数也全部被 \(43^2\) 整除。另对覆盖两种标记及模四两类指数的 36 组整数剩余类检验了 (H19) 的互反计算。在上述大素数例中，将 \(e=1,2,3,5\) 各自提升至 \(q^{e+2}\) 并核验三条线性因子的带标记开根。[复算脚本](verify_complete_cofactor_norm.py)

全局尚缺的是对所有实际 \(U,w,\delta\) 排除 (H15) 下的唯一实根成为一个满足分裂和完整整数幂条件的整数 \(V\)。可用 (H18) 的三个整数值检验 (H16) 的整个互素商是否整除其最大公因数。一种反证是证明该商 \(N\) 无法由这些可分裂的非零分支素组成，或证明 \(Q\) 在该对整数参数上无可行的有理根。仅从一颗外素的存在及其模 \(p\) 剩余类，尚得不到这个结论。

<details>
<summary>同源三次式、可能的公共阶及精确重数的 Lean 引理</summary>

Lean 4.34.0 核验下列三步。`cofactorCommonOrder` 排除 (H12) 中大于二的公共阶，`completeNormMultiplicity` 把 (H13) 中的单位导数和二层整除转成完整重数。范数的识别、实界及全局算术条件见正文。

```lean
import Std

theorem integralSourceCubic (a b c t : Int) :
    (t-a)*(t-b)*(t-c) =
      (t-(a+b+c))*(t^2+(a*b+b*c+c*a))+(a+b)*(b+c)*(c+a) := by
  grind

theorem cofactorCommonOrder (p d : Nat) (hp : 3 ≤ p) (hthree : ¬ 3 ∣ p)
    (h1 : d ∣ 2*p) (h2 : d ∣ p-3) : d ∣ 2 := by
  have hd6 : d ∣ 6 := by
    have h := Nat.dvd_sub h1 (Nat.dvd_trans h2 (Nat.dvd_mul_left (p-3) 2))
    rwa [show 2*p - 2*(p-3) = 6 by omega] at h
  have hle := Nat.le_of_dvd (by decide : 0 < 6) hd6
  have hnd : ¬ 3 ∣ d := fun h => hthree (by
    have := Nat.dvd_trans h h2
    omega)
  have hd : d=0 ∨ d=1 ∨ d=2 ∨ d=3 ∨ d=4 ∨ d=5 ∨ d=6 := by omega
  rcases hd with h|h|h|h|h|h|h <;> subst d <;> omega

theorem completeNormMultiplicity (v f slope : Int) (hv : v ≠ 0)
    (h : v^2 ∣ f + v*slope) (unitSlope : v.gcd slope = 1) :
    v ∣ f ∧ v.gcd (f / v) = 1 := by
  obtain ⟨k, hk⟩ := h
  have hf : f = v*(k*v-slope) := by grind
  constructor
  · exact ⟨k*v-slope, hf⟩
  · rw [hf, Int.mul_ediv_cancel_left _ hv,
      show k*v-slope = -slope+k*v by omega, Int.gcd_add_mul_right_right]
    simpa using unitSlope

#print axioms integralSourceCubic
#print axioms cofactorCommonOrder
#print axioms completeNormMultiplicity
```

</details>

<a id="common-external-divisor-and-auxiliary-forms"></a>

## 9. 整个外素分支上的辅助多项式和实际余商的素支撑

本节沿用 (H9)–(H19)。几何结论取素数 \(p\ge7\)，在特征零上研究光滑射影曲线 \(C:E=a^p+b^p+c^p=0\)。整数结论取 \(p\ge37\)，对第一、第二情形的本原点 \((a,b,c)=(x,y,-H)\) 同时成立。记 \(S=a+b+c,\ L_i=S-a_i,\ T=L_1L_2L_3,\ m=(p-1)/2,\ \nu=m-2\)。对每个 \(q\mid N\)，(H17) 在同一个嵌入给出 \(\psi_p(z)=C_p(z,\lambda)=0\)。若只使用 (H18) 的三个范数值，不同值可以选中不同共轭因子。以下使用共同分支。

### 9.1 非零分支和三个尖点

在 \(S=1\) 取 \(D\) 为 \(\psi_p(z)=C_p(z,\lambda)=0\) 所给的全部有序三元组，其中三坐标为 \(P_{z,\lambda}\) 的根。令 \(P_i\) 为 \((0:1:-1)\) 的三个射影置换，使 \(a_i=0\)。这里 \((f)_0\) 表示齐次截面在 \(C\) 上的零除子。则
\[
 f=S^{3\nu}C_p(T/S^3,-abc/S^3),\qquad
 (f)_0=D+\nu(P_1+P_2+P_3),\qquad \#D=6m\nu .                     \tag{H20}
\]
证明如下。在 \(K^+\) 的 \(p\) 处以 \(\kappa\) 为素元。由 (H10) 的生成函数，\(A_p(Z,Y)\) 的最高总次项为 \((-1)^m p Z(Z-Y)^{m-1}\)。具体地，在对数展开的 \(m\) 次项中，从 \(((Z-Y)t^2+Yt^3)^m/(1-t)^m\) 取 \(t^{2m+1}\) 的系数即可。故首一式 \(\kappa^\nu C_p(1/\kappa,J/\kappa)\) 模 \(\kappa\) 为 \((-1)^m[1-(1-J)^{m-1}]/J\)，有 \(\nu\) 个不同根 \(1-\xi\)，其中 \(\xi^{m-1}=1,\ \xi\ne1\)。三次式判别式乘 \(\kappa^3\) 后模 \(\kappa\) 为 \(-4\xi^3\ne0\)。每个 \(z=1/\kappa_j\) 因此给出 \(\nu\) 个不同的非零 \(\lambda\)，各有六种不同的坐标排列，坐标及 \(1-a_i/S\) 都非零。

切线 \(L_i=0\) 与 \(C\) 的交为 \(pP_i\)，而 \(S\) 在该点横截。故 \(z=T/S^3,\lambda=-abc/S^3\) 的阶分别为 \(p-3,-2\)。由 \(C_p\) 总次数为 \(\nu\) 且关于 \(\lambda\) 首一，\(f\) 在每个尖点的阶为 \(\nu\)。在仿射部分，\(\psi_p\) 有单根，\(C_p\) 关于 \(\lambda\) 也有单根，三次式三根互异使有序坐标至 \((z,\lambda)\) 的雅可比可逆。于是 \(f\) 在 \(D\) 的每点均为单零。计数 \(6m\nu+3\nu=3p\nu\) 用尽 Bézout 交数，得到 (H20)。

### 9.2 任意消失重数的精确次数

对任意 \(e\ge1\) 写 \(e\nu=jp+r,\ 0\le r<p\)，其中 \(j\) 为整商。下式中两个截面在 \(C\) 上均正则，均可用有理系数齐次多项式表示。在假想整数点，\(T=U^p/\delta,\ S=Uw,\ f=U^\nu N\)，最后一式来自 (H17)。因此
\[
 \mathcal A_e=f^e/T^j,\qquad \mathcal B_e=S^{p-r}f^e/T^{j+1},\qquad
 \mathcal A_e(x,y,-H)=\delta^jU^r N^e,\quad \mathcal B_e(x,y,-H)=\delta^{j+1}w^{p-r}N^e .
                                                                    \tag{H21}
\]
对每个次数，在 \(C\) 上对 \(D\) 的每一点至少消失 \(e\) 阶的齐次式，**全由 \(\mathcal A_e,\mathcal B_e\) 乘齐次多项式再相加给出**。在平面多项式环中还可加 \(E\) 的倍式。限制到 \(C\) 不恒为零的最低次数及最优归一化次数为
\[
 d_e=3e\nu-3j+\min(0,p-r-3),\qquad
 \min_{e\ge1} d_e/e=3\nu(p-1)/p.                                  \tag{H22}
\]
为证生成性，对任一这样的 \(G\) 考察 \(J_G=GT^{j+1}/f^e\)。由 (H20) 它是正则截面，在每个 \(P_i\) 的阶至少为 \(s=p-r\)。平面曲线的限制正合列及 \(H^1(\mathbb P^2,\mathcal O(n))=0\) 对一切整数 \(n\) 成立，故可把 \(J_G\) 提为齐次多项式。次数为负时截面为零。由于切线接触阶为 \(p\ge s\)，在 \(P_i\) 处曲线与切线上长度 \(s\) 的局部展开相同。于是 \(J_G|_{L_i=0}\) 被 \(S^s\) 整除。三条直线两两交于 \(S\ne0\) 的点，故三个商在三角形顶点相等，拼成三角形 \(T=0\) 上的一个截面。同一限制正合列对这个可约三次曲线也适用，可将商提升为平面式 \(B\)。若原次数小于 \(s\)，三个限制都为零，可直接取 \(B=0\)。故 \(J_G=S^s B+T A\)，即 \(G=B \mathcal B_e+A \mathcal A_e\) 在 \(C\) 上成立。两生成元的次数立即给出 \(d_e\)。另外 \(pd_e\ge e\,\#D\)，在 \(e=p\) 取 \(\mathcal A_p=f^p/T^\nu\) 达到等号（此处指 (H21) 的截面）。[射影空间上扭层的上同调，Stacks 引理 30.8.1](https://stacks.math.columbia.edu/tag/01XS)

尤其在 \(e=1\) 时，最低次数为 \(3\nu\)，仅有 \(f\) 的常数倍。第二生成元的次数为 \(2p-8\)。对三条带标记的线性根同时作变量、并要求在 \(D\) 的**所有**取根上消失时，最低次数为 \(p d_e\)。事实上，把线性因子坐标写成固定非零常数乘 \(u^p,v^p,d^p\)，将齐次式按三个指数模 \(p\) 的余数分解为单项式乘下层式。从全部取根用 \(\mu_p^3\) 的字符投影可分出各项。在 \(D\) 三根均为单位，开根映射不分歧，每个非零下层限制都须逐点消失 \(e\) 阶。拉回下层最低次数式即达界。[三根覆盖的原构造](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md)

在实数上，\(D\) 没有有序实点。实费马非尖点归一化为 \(S=1\) 后有两个坐标大于一，(H15) 的实数界（含等号端点）要求 \(z\le z_*(p)<1/4\)，每个 \(1/\kappa_j\) 却大于 \(1/4\)。由 (H20)，截面 \(f^p/T^\nu\) 的零除子恰为 \(pD\)。在 \(\max |a_i|=1\) 的实射影代表的紧集上，其绝对值有正的最小值和有限的最大值。在 (H21) 代入 \(e=p\) 即得
\[
 c_p H^{3\nu(p-1)/p}\le \delta^{\nu/p}N
                  \le C'_p H^{3\nu(p-1)/p}\qquad(p\ge37).          \tag{H23}
\]
用三根乘积的已有高度估计及 (H16) 也能求得同一指数。这里进一步证明它恰等于 (H22) 的几何下界。所以单靠提高消失阶、另找一个对全部分支通用的齐次式，再用次数估大小，不能在 \(H\) 的指数上取得严格节省。只对部分分支的消失、整系数造成的抵消及实际整数根的算术限制仍可使用。

**可计算的常数。** 写 \(t=x/H,\ l=y/H,\ D_p(s)=1+s+\cdots+s^{p-1}\)（此处为几何级数），\(P^p=D_p(t)D_p(l)/(t+l),\ \gamma=(t+l-1)/(tl)\)。由 \(1-t=l^p/D_p(t),\ 1-l=t^p/D_p(l)\) 得 \(U=\delta^{1/p}H^{3/p}tl/P,\ V=\delta^{-1/p}H^{3-3/p}P,\ w=\delta^{-1/p}H^{1-3/p}\gamma P\)。所以
\[
 \frac{\delta^{\nu/p}N}{H^\beta}
   =\frac{\psi_p(z)}p\,\gamma^{3m}P^{\,3m-1},\qquad
 \frac1{10p}<\frac{\delta^{\nu/p}N}{H^\beta}<p^2,\qquad
 \beta=3\nu(p-1)/p .
\]
这里 \(1\le P\le p^{2/p}\)，用到 \(t+l>1\)。由 \(H-y\le x/p\) 及 \((1-t)(1-l)>0\) 有 \(1-1/p\le\gamma\le1\)。再用 \((1-1/p)^{3m}\ge\exp(-3/2)>1/5\) 及 (H16) 证明中的 \(1/2<\psi_p(z)\le1\)，即得两端常数。

<a id="forbidden-frobenius-on-the-whole-quotient"></a>

### 9.3 由实数界排除外素

令 \(L/\mathbb Q\) 为包含 \(\zeta_p\) 与 \(D\) 全部有序坐标的正规闭包。除去有限多颗分歧素、分母素及使不同点碰撞的素，(H20) 给出有限 étale 的点集。“好素”指余下的素数。在 (H16) 的整数点处有
\[
 q\mid N,\ q\text{ good}\quad\Longrightarrow\quad
            \operatorname{Fix}_{D}(\operatorname{Frob}_q)\ne\varnothing .
                                                                    \tag{H24}
\]
事实上 \(q\mid N\) 时 \(S,p,abc,T\) 都为单位。给定的三个坐标在同一个 \(z,\lambda\) 上模 \(q\) 给出 \(D\) 的有理点，故 Frobenius 固定一个**有序**点。复共轭在 \(D\) 上没有不动点，并将 \(\zeta_p\) 变为其逆。由 Chebotarev 定理，对每个 \(p\ge7\) 有正自然密度的 \(q\equiv-1\bmod p\) 排除上述局部条件。也可在 \(L(\zeta_3)\) 中取复共轭，令它们同时满足 \(q\equiv-1\bmod3\)。[Chebotarev 定理，Milne 定理 3.23](https://www.math.mcgill.ca/darmon/courses/18-19/cft/refs/milne.pdf#page=168)

正号类中也有正密度禁素。在 \(K=\mathbb Q(\zeta_p)\) 的 \(p\) 处，对于各 \(\kappa_j\) 取 \(\theta_j\in K,\ \theta_j^2=-\kappa_j\) 如 (H19)。由 §9.1，所有 \(J=\kappa_j\lambda\) 在非分歧扩张中提升。在坐标三次式中改用 \(\theta_j X\)，得到的首一式模极大理想为 \(Y(Y^2-\xi)\)。故全部有序坐标也在非分歧扩张中。该局处分解群中固定 \(K\) 的算术 Frobenius 在剩余根上为 \(v\mapsto v^p\)。若它固定一个有序点，则某个 \(\eta\) 满足 \(\eta^2=\xi,\ \eta^{p-3}=1,\ \eta\ne\pm1,\ \eta^{p-1}=1\)。这与 \(\gcd(p-3,p-1)=2\) 矛盾。该元素的全局共轭类给出所求的 \(q\equiv1\bmod p\)。

反过来，取 \(L\) 及带标记线性因子的 \(p\) 次根的正规闭包，完全分裂的好素给出正密度的可行正号素。若 \(p\equiv3\bmod4\)，负号类也含正密度的可行素。此时 \(\xi=-1\) 在 §9.1 给出 \(\kappa\lambda\equiv2\) 的单根，提升在 \(k=(K^+)_p\) 中。在 \(k(\sqrt\kappa)\) 中缩放三次式，得到模素元的 \(Y(Y^2-1)\)，三根都能提升。由于 \(-1\) 在 \(\mathbb F_p\) 非平方，此二次域与 \(k(\sqrt{-\kappa})=K_p\) 不同。故这个有序点生成的数域与 \(K\) 交于 \(K^+\)（点的 \(z=1/\kappa\) 生成 \(K^+\)）。可取一个固定该点、对 \(\zeta_p\) 取逆的 Galois 元。其共轭类给所求负号素，三条带标记的单位因子在这些素处都能开 \(p\) 次根。两类可行好素处，坐标到 \((z,\lambda)\) 的雅可比非零，\(\psi_p'\ne0,\ \partial_\lambda A_p=-pz\lambda\,\partial_\lambda C_p\ne0\) 在分支成立。剔除有限坏素后按 §8.4 提升到 \((A_p,\psi_p)=(0,q^h)\)，每个 \(h\ge1\) 均可实现。这是完备域上的存在结论。[多变量 Hensel 引理 3.3](https://kconrad.math.uconn.edu/blurbs/gradnumthy/multivarhensel.pdf#page=3)

**可直接检查的禁素。** 若 \(p\equiv1\bmod4\) 且 \(q=2p-1\) 为素数，则 \(q\) 无法整除反例的 \(N\)，无须另查坏约化。事实上在 \(\mathbb F_q\) 有 \(r^p=r\chi(r)\)，其中 \(\chi\) 为二次特征。三个单位 \(r_i\) 满足 \(\sum r_i=1,\ \sum r_i^p=0\)，故唯一符号不同的坐标为 \(1/2\)。余下两坐标 \(r_j,r_k\) 的特征相同，给出 \(z=1/4+r_jr_k/2\)，故 \(\chi(1-4z)=\chi(-2)=1\)，因为 \(q\equiv1\bmod8\)。但 \(\psi_p(z)=0\) 时二次式 \(X^2-X+z\) 的两根之比是本原 \(p\) 次根的负值，\(p\nmid q-1\) 使该二次式不可约。这要求 \(\chi(1-4z)=-1\)。例如 \(p=2\,147\,483\,929,\ q=4\,294\,967\,857\) 均为素数（逐一试除到平方根）。这里排除的是某个余商素因子。另在 \(p=7\) 的负号素中，直接枚举得 \(q=41\) 无有序非零分支，\(q=167\) 有十二个。[有限域复算](verify_complete_cofactor_norm.py)

**回到单个整数点。** 对满足 (H1) 的候选，先施加 (H15)、\(H>2^{p-1},\ w^p\ge H^{p-3}/(8p)\)，以及 (H16) 的整性与互素性，这些都是费马点的必要条件。取 \(p\ge37\)，则 \(w>H^{1-4/p},\ F_0>w^{3m}/2\)，故 \(N>H^{3m(1-4/p)-4}>H^p>|E|\)。这里用到 \(H>8p,\ V\le H^3,\ 3m(1-4/p)-4>p\)，以及 \(0<x,y<H\) 给出的 \(|x^p+y^p-H^p|<H^p\)。于是有逐点充要检验
\[
 W=f(x,y,-H)/U^\nu=M^\nu C_p(K_0/M,V/M)\in\mathbb Z,\qquad
                  E=0\ \Longleftrightarrow\ N\mid W .              \tag{H25}
\]
因为 (H10)、(H17) 的恒等式给出 \(w^{m-1}E/U^p=(p/\delta)V(N-W)\)，且 \(N\) 与所有乘除因子互素。此检验保留了实际选中的同一分支。它尚不能保证每个候选都失败。

<a id="finite-support-of-external-quotient"></a>

**任何预先固定的有限素集所能承担的重数。** 固定素数 \(p\ge37\)、有限有理素集 \(T\) 及 \(\epsilon>0\)。令 \([n]_T=\prod_{q\in T}q^{v_q(n)}\)，\(p\equiv1\bmod6\) 时取 \(\mu_p=2\)，\(p\equiv5\bmod6\) 时取 \(\mu_p=1\)。两种情形的每个假想本原整数点均满足
\[
 \begin{aligned}
 [xyH]_T[w]_T^{1/\mu_p}[N]_T&\ll_{p,T,\epsilon}H^{\,2/p^3+\epsilon},\\
 N&\asymp_p H^{\,\beta_p},&
 \frac{N}{[N]_T}&\gg_{p,T,\epsilon}H^{\,\beta_p-2/p^3-\epsilon},
 &\beta_p&=\frac{3(p-1)(p-5)}{2p}.
 \end{aligned}                                                     \tag{H26}
\]

沿用三根覆盖 \(\widetilde D\) 上对坐标和 \(S=x+y-H\) 和坐标积的重数估计。新增的零点在 \(S\ne0,\ xyH\ne0,\ \psi_p(z)=0,\ \lambda\ne0\)。上文的可分性表明，在每个这样的点，\(\partial_\lambda A_p\ne0\)，且三个坐标互异。从归一化坐标到基本对称函数的 Jacobi 行列式等于 Vandermonde 行列式乘以一个符号。 因此 \(z-z_0\) 在费马曲线是局部参数，\(\psi_p(z)\) 只消失一阶；拉回不分歧的三根覆盖仍是一阶。对 \(q\mid N\)，(H16) 保证原坐标、\(S,U,w,p\) 都是 \(q\)-进单位，由 (H10) 有 \(v_q(N)=v_q(\psi_p(z))\)。这些点的 \(q\)-进极限只会在同一单位区域内，若赋值趋于无穷，极限便是上述简单零点。它们与先前计入的坐标零点及坐标和零点不交。对固定 \(q\in T\)，用有限个零点邻域及紧性，在原局部参数不等式的左端加上 \(v_q(N)\) 后，右端仍为局部参数的赋值加 \(O_{p,q}(1)\)。[三根覆盖及原局部参数估计，§§2–4](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md)

具体地，在平面三根曲线取次数 \(d\ge p^2\) 的截面空间，维数 \(b=p^2d+O_p(1)\)。在每个选定邻域取独立消失阶至少 \(0,1,\ldots,b-1\) 的基。无穷处用单项式坐标基。本原三根的高度 \(M_0\ll_p H^{1/p}\)，于是全部线性形式的乘积至多为固定常数乘 \(M_0^{db}([xyH]_T[w]_T^{1/\mu_p}[N]_T)^{-b(b-1)/2}\)。多处子空间定理给出有限多个例外真线性子空间。每个子空间的非零线性方程在不可约曲线上拉回为非零截面，只有有限个零点，可吸收到常数中。令 \(d\) 充分大使 \(2d/(b-1)\) 趋近 \(2/p^2\)，得到第一式。[Schlickewei 的子空间定理](https://www.numdam.org/item/CM_1992__82_3_245_0/) · [多处形式的定理 1.1](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)

三根大小估计 (3) 给出 \(U\asymp_p xH^{3/p-1}\)、\(w\asymp_p H^{1-3/p}\)，而 \(y\asymp_p H\)，故 \(V=xyH/U\asymp_p H^{3-3/p}\)。用 §8.3 的 \(1/2<\psi_p(z)\le1\) 代入 \(N=w^{3m}\psi_p(z)/((p/\delta)V)\) 得第二式，再由第一式得第三式。常数依赖预先选定的 \(p,T,\epsilon\)。取 \(T\) 为随点变化的素集，尤其是 \(N\) 自身的全部素因子，超出了这一估计的量词范围。

<a id="density-of-forbidden-prime-divisors"></a>

### 9.4 对三根参数的共同排除范围

固定一个素指数 \(p\ge7\) 及 (H1) 的任意一种标记，暂让正整数 \(u,v,d\) 独立变化。用 (H1) 的线性变换从它们的带标记 \(p\) 次幂还原 \(a,b,c\)，这里允许有理坐标。取 \(\mathcal P\) 为 §9.3 中 \(L(\zeta_3)\) 的复共轭 Frobenius 素集，除去有限坏素。将 \(2p\) 处的固定分母清去，不影响 \(\mathcal P\) 处的整除。对每个固定的正整数 \(h\)，有
\[
 \lim_{B\to\infty}\frac{\#\{1\le u,v,d\le B:
       \#\{q\in\mathcal P:q\mid\Phi,\ q\nmid 2pS\,abc\,T\}<h\}}{B^3}=0
 \qquad(h\ge1),\quad \Phi=\prod_{j=1}^m(S^3-\kappa_j T).          \tag{H27}
\]
在 (H1) 的整数候选上，\(\Phi=U^{3m}F_0\)。若有 (H27) 所计的一颗 \(q\)，它整除 \(\Phi\)，同时 \(q\nmid pS\,abc\,T\)。若费马等式成立，就有 \(\psi_p(z)=0,\ \lambda\ne0,\ C_p(z,\lambda)=0\) 模 \(q\)，与该素在 \(D\) 上没有不动点矛盾。因此这确实是可在费马等式之外使用的筛。其密度分母为三个自由根参数的箱体体积；满足全部线性根整除关系的候选可以落在剩下的零密度集内。

为证 (H27)，每个 \(q\in\mathcal P\) 均有 \(q\equiv-1\bmod p\)，故在 \(\mathbb P^2(\mathbb F_q)\) 上逐坐标取 \(p\) 次幂是双射，标记和 (H1) 的线性变换也都是双射。在 \(S=1\) 的坐标 \(t_i=L_i/S\) 中，\(\sum t_i=2\)。每个 \(z=1/\kappa_j\) 要求 \(t_1t_2(2-t_1-t_2)=z\)。射影闭包在无穷远有三个互异光滑有理点。在有限处，偏导数同时为零且 \(z\ne0\) 强迫 \(t_1=t_2=2/3,\ z=8/27\)。每个 \(\kappa_j\) 是代数整数，故不等于 \(27/8\)，仅须再除去有限多颗素。这条光滑三次曲线的有理点数与 \(q+1\) 相差至多 \(2\sqrt q\)。删去三个无穷点及至多六个 \(t_i=1\) 的点，就得到 \(\Phi\equiv0\bmod q\) 且全部所需量为单位的参数类。各 \(z\) 对应的点互不相交。在仿射根三元组中每个射影点有 \(q-1\) 个代表，故被这一颗素排除的局部比例为 \(\rho_q=m/q+O_p(q^{-3/2})\)。[Hasse 的椭圆曲线点数界](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf#page=1)

对 §9.3 的 \(p=2\,147\,483\,929,\ q=4\,294\,967\,857\)，同一条曲线计数给出具体下界。即使舍去至多一个奇异的 \(z\)，一颗 \(q\) 在每种标记的全部 \(q^3\) 个根剩余三元组中排除的比例也至少为 \((q-1)(m-1)(q-8-2\lceil\sqrt q\rceil)/q^3>24.999\%\)。例如 \(S=1,\ (a,b,c)=(2,3,-4)\) 时 \(z=10,\ \psi_p(10)=0\bmod q\)，而费马幂和模 \(q\) 为一。这里的百分比计模 \(q\) 的根参数。[素性、余数及比例的整数复算](verify_complete_cofactor_norm.py)

因 \(\mathcal P\) 有正自然密度，\(\sum_{q\in\mathcal P}\rho_q\) 发散。对任一有限子集，中国剩余定理使箱体极限中的局部事件独立。若计数为 \(J\)，其小于 \(h\) 的比例至多为 \(2^h\mathbb E(2^{-J})=2^h\prod_q(1-\rho_q/2)\)。扩展有限子集，此上界趋于零。对任何固定的同余类限制，可略去整除该模数的素并作相同论证。

在范数的参数平面还有一个更简单的版本。固定任意正整数 \(U\) 和标记 \(\delta\)（第二情形取 \(p\mid U\)），对 \(q\in\mathcal P,\ q\nmid U\)，立方映射是双射。故 \(w^3=\kappa_j U^{p-3}/\delta\bmod q\) 恰给出 \(m\) 个非零 \(w\) 类。用上段的乘积可知，自然密度一的正整数 \(w\) 使 \(F_0\) 至少含任意预先指定个数的**不同**禁素。这里若要求原余因子每颗素为 \(1\bmod p\)，则这些负号禁素也不能由 \(V\) 吸收。两种密度结论都没有给出对某个指定 \(u,v,d\) 或 \(w\) 的首颗禁素上界。

**检到多大的素数。** 设 \(\Delta>0\) 为所选复共轭类在 \(L(\zeta_3)\) 中的素数密度，\(J_Y\) 只计 (H27) 中 \(q\le Y\) 的不同素数。对每个固定 \(p,h\) 及 \(\epsilon>0\)，当 \(B\) 足够大时，
\[
 Y_B=\frac{\log B}{4\log\log B},\qquad
 \frac{\#\{\text{triples in }[1,B]^3:\ J_{Y_B}<h\}}{B^3}
       \ll_{p,h,\epsilon}(\log\log B)^{-m\Delta+\epsilon}.          \tag{H28}
\]
事实上 \(M_B=\prod_{q\le Y_B,\ q\in\mathcal P}q\le Y_B^{Y_B}\le B^{1/4}\)。每个剩余三元组在箱体中至多出现 \((B/M_B+1)^3\) 次，所以可将 CRT 概率乘 \((1+M_B/B)^3\) 作上界。由 Chebotarev 密度与分部求和，\(\sum_{q\le Y_B}\rho_q=(m\Delta+o(1))\log\log Y_B\)（此和限于 \(\mathcal P\)）。将有限多颗小素略去，少于 \(h\) 次命中的概率至多为 \(\prod(1-\rho_q)\sum_{j<h}(\sum_q\rho_q/(1-\rho_q))^j/j!\)。代入即得 (H28)。

还可预先固定三根中的任意一根 \(n>0\)，并要求它在对面整数坐标 \(a_i\) 中具有完整的原重数。条件 \(n\mid a_i,\ \gcd(n,a_i/n)=1\) 以及坐标整性只依赖另外两根模一个固定整数的余数，例如 \(2p n^2\) 即可。对每个满足这些条件的剩余类，在其中用等大的二维箱体计数。略去整除该模数的素后，固定非零的一根让另两根遍历相应的射影仿射图；上述被排除的点均在该图中。故局部比例仍为 \(m/q+O_p(q^{-3/2})\)，同一证明给出 (H28) 的二维版本，常数还依赖固定根和剩余类。这使一条完整线性根的整除和重数条件可以从筛选开始就施加。另外两根的完整整除条件随参数变化，仍须同时处理。

**余下的全局命题。** (H27) 允许素数随参数变化，(H26) 约束预先固定的素集。闭合仍需要在每个实际整数候选上，以同一组线性根证明至少一颗禁素出现，或直接证明 (H25) 的不整除。

<a id="simultaneous-moving-root-conditions"></a>

## 10. 三条完整线性根的共同整除与带标记外素

<a id="finite-search-smallest-gap-root"></a>

**固定最小间隙的线性根。** 取素数 \(p\ge5\) 及 (H1) 的本原整数数据，记 \(A=H-y,\ B=H-x,\ s=x+y\)。当 \(\delta_y=\delta_H=1\) 时，费马等式要求
\[
 0< j=d-v<c_p A^{1/p},\qquad v(v+j)\mid A-j^p,\qquad
 c_p=(4p)^{1/p}-1<1.                                                \tag{H29}
\]
事实上 \(t=x/H\le2^{-1/p}\)，且 \(A^{1/p}\ge tH^{1/p}/p^{1/p}\)。函数 \(((1+t)^{1/p}-(1-t)^{1/p})/t\) 的奇次二项展开给出单调递增性。用 \(1-2^{-1/p}\ge1/(2p)\) 即得 \(s^{1/p}-B^{1/p}<c_p A^{1/p}\)。因 \(v\mid y,\ d\mid H\)，分别对 \(2y=s+B-A,\ 2H=s+B+A\) 取模，得到 (H29) 的两个互素因子。固定 \(u\) 后枚举这些 \(j\) 及满足 \(v(v+j)\mid A-j^p\) 的正因子 \(v\)。

**四种标记的共同界。** 取 \(X=u/v,\ Y=d/v,\ b=1/\delta_y,\ T=x/(uv^{p-1})\)，则归一化方程为
\[
 T^p=\delta_x^{-1}\sum_{i=0}^{p-1}(b+XT)^{p-1-i}
                (b+XT-X^p/\delta_x)^i,\qquad
 Y^p=\delta_H(b+2XT-X^p/\delta_x).
\]
在 \(X=0\) 的正实中心，\(T_0^p=pb^{p-1}/\delta_x,\ Y_0^p=\delta_H b\)。两坐标属于 \(\mathbb Q(p^{1/p})\)，若 \(\delta_x=p\) 则均为一。隐式方程对相应未知量的导数在 \(p\) 之外都是单位。记 \(U_*\) 为 \(u\) 中所有满足下列条件的整素幂之积：\(q\ne p\)，且 \((T,Y)\bmod q\) 不在该中心的 Galois 轨道的约化中。这样的 \(q\) 都是 \(1\bmod p\)，因为其余素数的剩余域中取 \(p\) 次幂是双射。对每个 \(\epsilon>0\) 有可计算的界
\[
 v\ll_{p,\epsilon} U_*^{\,p^2/(p^2-g)+\epsilon},\qquad
 g=\begin{cases}1&\delta_x=p,\\p&\delta_x=1.\end{cases}             \tag{H30}
\]
三根平面曲线几何整且次数为 \(p^2\)，其次数 \(D\) 的平面式模曲线方程构成维数 \(\ell=p^2D+O_p(1)\) 的空间。隐式方程给出的实分支系数都在一个次数 \(g\) 的域中。使前 \(K=\lfloor(\ell-1)/g\rfloor\) 个系数消失至多施加 \(gK\) 条有理线性条件，故可取非零限制类的整系数代表 \(P(X,Y)\)。在规定顺序的正实弧上 \(|P|\le C X^K\)。零点附近的正实中心唯一，由上述大小关系 \(H/v^p,T\) 有界。在远离零的部分，\(B/H\ge1-2^{-1/p}\) 给出 \(X,Y\) 有界。用实闭域消元可算出 \(C\)。\(P\) 与该曲线的交点有限且可有效求出，其中有理 \(X=u/v\) 的既约分母有界。[次数及 Hilbert 函数，§§2、4](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md)

在中心匹配的 \(q\ne p\) 处，两组单根级数在非分歧局部域上整，包括 \(q=2\)，故 \(v_q(P)\ge K v_q(u)\)。若 \(p\mid u\)，置 \(X=p^4X',\ T=1+pT',\ Y=1+pY'\)。作差并除以 \(p^2\) 后两方程整，且在原点有单根；当 \(v_p(u)>4\)，整数解的约化给出这两个根。故 \(v_p(P)\ge K(v_p(u)-4)\)。除去有限交点，就有
\((u/U_*)^K\le p^{4K}|v^DP|\le p^{4K}C u^K v^{D-K}\)。
增大 \(D\) 至 \(K>D,\ K/(K-D)<p^2/(p^2-g)+\epsilon\)，即得 (H30)。固定 \(u\) 时用 \(U_*\le u\)，在界内枚举 \(v\) 和 \(d\mid A+B\)，再逐项检验 (H1)、符号、全部线性根的精确重数及费马等式。由于 \(W=\max(u,v,d)\asymp_p v\)，\(U_*\) 的下界指数可任意逼近 \(1-g/p^2\)。在 \(W>p^{p^{21}}\) 时，已有 (3) 以 \(2/p^3\) 的双侧误差控制单位坐标乘积的指数 \(1-1/p\)，(1) 以 \(2/p^3\) 的双侧误差分别控制野坐标 \(p+1\) 个方向的指数 \((p-1)/p^2\)。(H30) 给出任意小的单侧指数损失，有效常数随精度重算。(H26) 对固定有限素集仍有单独的上界。[尖点估计 (1)–(3)](FERMAT_LINEAR_CUSP_DIRECTIONS_AND_COFACTOR.md) · [固定素集](#finite-support-of-external-quotient)

<a id="reduced-denominator-divisor-pairs"></a>

**一个分母同时限制另外两条完整根。** 设 \(p\ge5\) 为素数，\((a_1,a_2,a_3)=(x,y,-H)\) 为假设的本原非零整数费马点，\(0<x\le y<H\)。将三条带符号的完整根写作 \(t=(-u,-v,d)\)，于是 \(L_i=a_j+a_k=t_i^p/\delta_i\)，且 \(|t_i|\) 在 \(a_i\) 中保留整份素数重数。第一情形可任取 \(i\)，第二情形取唯一的 \(p\mid a_i\)。记 \(\delta=\delta_i\)，另两处的标记都为一。令 \(z_0=t_j+t_k,\ g=\gcd(|t_i|,|z_0|),\ h=|z_0|/g\)。定义 \(B_*\) 为所有满足 \(\operatorname{ord}_q(-t_j/t_k)=p\) 的 \(q\ne p,\ q\mid t_i\) 在 \(|t_i|\) 中的整素幂之积。则
\[
 \frac{|t_i|}{g}=\delta B_*,\quad (h,\delta B_*)=1,\quad
 0<h<2\delta^{1-1/p}B_*,\quad
 |t_jt_k|\ \bigm|\ \left|\frac{(\delta B_*)^p}{\delta}-h^p\right|\ne0 .
 \tag{H31}
\]
当 \(i=1,2\) 时 \(h<\delta^{1-1/p}B_*\)，当 \(i=3\) 时不等号反向。实数部分由 (H29) 证明中的 \(0<(x+y)^{1/p}-(H-x)^{1/p}<(H-y)^{1/p}\) 及三者大小次序得到；这里的实不等式与标记无关。特别地 \(z_0,t_i\) 异号。对 \(q\mid t_i,\ q\ne p\)，由 \(t_j^p+t_k^p=2a_i+L_i\) 得 \(-t_j/t_k\) 的阶为一或 \(p\)。前者有 \(v_q(z_0)=v_q(t_j^p+t_k^p)\ge v_q(t_i)\)，包括 \(q=2\)；后者有 \(q\nmid z_0\)。若 \(\delta=p\)，置 \(k=v_p(t_i)=v_p(a_i)\)。同一等式的右边赋值为 \(k\)，提升赋值得 \(v_p(z_0)=k-1\)。这给出第一式。由 \(2a_j=L_i+t_k^p-t_j^p\) 模 \(|t_j|\) 及交换 \(j,k\) 后的同余，得到 \(|t_jt_k|\mid L_i+z_0^p\)；两根互素且均与 \(g\) 互素。约掉 \(g^p\) 并使用异号即得末式。[完整重数与根和](FERMAT_LINEAR_ROOT_SUM_AND_COORDINATE_GAP.md) · [第一情形分母的精确素支撑](FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md)

因此给定 \(p,B_*\) 后，对上述有限范围内的每个 \(h\)，枚举末式右端整数的正因子有序对，要求两因子的乘积仍整除它。赋以原次序的符号后，只保留 \(h\mid |t_j+t_k|\) 且 \(t_j+t_k\ne0\) 的项。由 \(g=|t_j+t_k|/h\) 及 \(|t_i|=g\delta B_*\) 恢复三根，再由 (H1) 检验坐标的整性、次序、本原性、三条完整重数和费马等式。此枚举没有预设 \(g\) 或高度上界。若只给 \(B_*>1\)，每颗 \(q\mid B_*\) 都满足 \(p\mid q-1\)，故可能的素指数也只须作有限枚举。

枚举还给出简单的显式高度界。设 \(D_h=|(\delta B_*)^p/\delta-h^p|\)，则 \(D_h<(2^p-1)\delta^{p-1}B_*^p\)。若 \(i=1,2\)，另一根 \(d\) 满足 \(d^p=x+y>H\)；若 \(i=3\)，另一根 \(v\) 满足 \(v^p=H-x\ge H(1-2^{-1/p})\)。因这根整除 \(D_h\)，总有 \(H\le2p D_h^p\)。在第二情形，与 Mihăilescu–Rassias 定理 1 合并，对 \(p\ge257\) 明确排除整个范围 \(B_*\le p^{(5/2)^{p-1}/(2p^2)}\)：取以 \(p\) 为底的对数得 \(\log_p B_* > (5/2)^{p-1}/p^2-2\)。这是固定分母枚举在大指数处的直接必要下界；旧尖点估计还逐方向控制其素支撑。[外部高度下界](https://arxiv.org/pdf/2108.08580#page=2) · [各方向的重数](FERMAT_LINEAR_CUSP_DIRECTIONS_AND_COFACTOR.md)

第一情形还有 \(h\equiv B_*\bmod p^2\)，因为 \(p^2\mid\sum t_i\)，且 \(p\nmid g\)。第二情形在 \(k\ge2\) 时，则有 **精确值** \(v_p(h-2B_*)=2k-2\)：已有 \(v_p(pz_0+2t_i)=3k-2\)，左边括号内的整数等于 \(\pm pg(h-2B_*)\)。从而 \(p^{2k-2}<2p^{1-1/p}B_*\)。[第一情形式 (2)](FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md) · [第二情形式 (1)](FERMAT_LINEAR_ROOT_SUM_AND_COORDINATE_GAP.md)

若野坐标为 \(x\)，且 \(t=x/H\le1/2\)，还能得到 \(p^{2k-2}\le10B_*t^2\)（\(k\ge2\)）。写 \(l=(1-t^p)^{1/p},\ a=1-l\)，则 \(a\le2t^p/p\)，且 \(1\le w=(pa)^{1/p}/t\le1+2t^p\)，由 \(t^p=a\sum_{j=0}^{p-1}l^j\) 可见。函数 \(f(s)=(1+s)^{1/p}\) 在 \([-1/2,1/2]\) 上满足 \(|f'''|\le16/p\)，而 \(0\le f(t)-f(t-a)\le a/p\)。Taylor 公式给出 \(|p(f(t-a)-f(-t))-2t|\le(16/3)t^3+a\)。代入 \(h/B_*=p(f(t-a)-f(-t))/(tw)\)，即得 \(|h/B_*-2|\le10t^2\)。与上述精确赋值合并即证。

在 \(p=5,B_*=11\) 的完整枚举中，三个野坐标位置共给出 11,886 个有序因子对。恢复坐标并要求次序、本原性和三根的完整重数后仅余 \((u,v,d)=(137,275,232)\)，野坐标为 \(y\)。此时 \(g=5,h=19,k=2\)，而 \(v_5(19-22)=0\)，已被精确赋值排除。这个有限族的检验覆盖所有 \(g\) 和高度。[整数枚举及断言](verify_moving_root_obstructions.py)

<a id="effective-bound-from-one-root-support"></a>

**只规定一条根允许的素因子。** 固定 \(p\ge5\) 和任一根的下标 \(i\)，允许 \(|t_i|\) 中各素幂次数任意。置 \(R=\operatorname{rad}(|t_i|),\ s_0=1+\omega(|t_i|),\ m=(p-1)/2\)，约定 \(\operatorname{rad}(1)=1\)。两种情形在有理整数上都有显式高度界
\[
 2\log H-(2+2/p)\log 2
 \ \le\ (6ms_0)^{14p^3m^3s_0} R^{3p^2m^2}2^{8p^3m^3}.             \tag{H32}
\]
事实上令 \(Z=a_j a_k/L_i^2,\ Y=-a_i/L_i\)，则 \(\psi_p(Z)=Y^p\)，且 \(Z,Y\in\mathbb Z[1/R]\)。§8.1 给出 \(\psi_p\) 的 \(m\) 个不同根。由二根幂和的递推，系数符号交替，绝对值之和为 \(\psi_p(-1)<2^p\)（这是方程 \(T^2-T-1=0\) 两根的 \(p\) 次幂和）。在 Bérczes–Evertse–Győry 定理 2.1 中取底域 \(\mathbb Q\)、系数 \(b=1\)、指数 \(p\)，得 (H32) 右端为 \(h(Z)\) 的上界。本原性给 \(\gcd(a_j a_k,L_i)=1\)。写 \(M=\max(|a_j|,|a_k|)\)，则另一个绝对值至少为 \(M/2\)，或 \(|L_i|\ge M/2\)。所以 \(h(Z)=\log\max(|a_j a_k|,L_i^2)\ge 2\log(M/2)\)，而 \(M\ge H/2^{1/p}\)。[高度定理原文，式 (2.4)](https://arxiv.org/pdf/1301.7168#page=4)

给定一个有限素集 \(T\)，若三条根中至少一条的支撑包含于 \(T\)，便可在 (H32) 中用 \(\prod_{q\in T}q\) 及 \(1+|T|\) 取界。对所有剩余指数，也能先有限列出 \(p\)。第一情形各根含 \(q\equiv1\bmod p^2\)；第二情形在 \(p\ge257\) 时各根含 \(q\equiv1\bmod p\)，所引尖点定理的高度前提由该情形的外部下界保证。故只需检查这些 \(q\in T\) 的 \(q-1\) 的素因子及较小指数。给定 \(T\) 的问题因而可有效判定。这里控制的是原线性根，(H26) 控制的是共同余商。[第一情形式 (1)](FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md) · [第二情形式 (1)、(3)](FERMAT_LINEAR_CUSP_DIRECTIONS_AND_COFACTOR.md)

<a id="marked-kummer-obstruction-at-completely-split-primes"></a>

**在无标记分裂域完全分裂的素数上检验三条带标记幂。** 取 (H24) 的正规域 \(L\)，其中含 \(\zeta_p\)。对 \(D\) 的每个有序点，写 \(z=1/\kappa,\ \sum r_i=1\)。在满足 (H16) 的任一标记的整数费马点上，对每个整除 \(N\) 的好素数 \(q\)，可选同一剩余点及其进入 \(\mathbb Q_q\) 的嵌入，使
\[
 \beta_i=\kappa\,\frac{\delta_i^3}{\delta}(1-r_i)^3,\qquad
 \prod_i\beta_i=1,\qquad
 \beta_i\equiv(\pm n_i^3/U)^p\bmod q^e\quad(q^e\Vert N).          \tag{H33}
\]
事实上，由 (H17)，原参数满足 \(\psi_p(z)=C_p(z,\lambda)=0\bmod q^e\)。(H20) 的单根条件及三次式的三个互异根将指定余数唯一提升到一个有序代数分支，其三个坐标模 \(q^e\) 分别等于原归一化坐标。代入 \(\kappa\equiv\delta w^3/U^{p-3}\)、\(S=Uw\) 和 \(\delta_i S(1-r_i)\equiv\pm n_i^p\) 得到所述同余。乘积公式用到 \(\prod(1-r_i)=1/\kappa\)。

对每个 \(p\ge7\)，有正密度的有理素数在 \(L\) 完全分裂，而 (H33) 对每一分支和每一标记都失败。固定 \(L\) 的一处 \(p\) 上方素位，取 \(\theta_j=\zeta_p^{j/2}-\zeta_p^{-j/2}\)（半指数模 \(p\)），\(\theta=\theta_1\)。由 §9.3，此完备域在 \(\mathbb Q_p(\zeta_p)\) 上不分歧。取 \(v(\theta)=1\)，记剩余域为 \(k\)，方括号表示 Teichmüller 提升。令 \(u=x\theta^{-v(x)}\)，取 \(b(x)=(u/[\bar u]-1)/\theta\bmod\theta\)。这是到 \((k,+)\) 的群同态，消去所有 \(p\) 次幂。因 \(\theta^2=-\kappa_1\)，且实底域元素的赋值为偶数，它也消去 \((K^+)_p^\times\)。

对 \(\kappa_j\) 的一个分支置 \(J=\kappa_j\lambda\)。由 (H20)，在 \((K^+)_p\) 的不分歧扩张中有 \(J=1-[\xi]+O(\theta_j^2)\)。令 \(y=\theta_j r\)，三次式化为 \(y^3-\theta_j y^2+(J-1)y-\theta_jJ=0\)。在 \(y=\pm[\eta]\) 处展开给出 \(r_\pm=\pm[\eta]/\theta_j+1/(2[\xi])+O(\theta_j)\)。因 \(\theta_j/\theta\equiv j\)，且该比在实底域中，得到
\[
 b\!\left(\frac{1-r_+}{1-r_-}\right)=
 -j\frac{2\xi-1}{\xi\eta}\ne0,\qquad \eta^2=\xi,\quad
 \xi^{m-1}=1,\quad \xi\ne1.                                       \tag{H34}
\]
右端非零由 \(2^{m-1}\equiv\pm1/2\not\equiv1\bmod p\) 得到。在 (H34) 中让 \(j\) 及 \(\eta\) 的符号变化，这些向量总共落在至多 \(\nu=m-2<p\) 条 \(\mathbb F_p\) 直线上。在 \(k\) 的对偶空间避开各条直线的零化超平面，即可选取对它们全非零的线性泛函。

在 \(L\) 中加入所有分支及标记的全部 \(\beta_i\) 的 \(p\) 次根，所得域在 \(\mathbb Q\) 上正规。将 \(\mathbb F_p\) 与 \(\mu_p\) 对应后，所选泛函与 \(b\) 的复合由库默尔对偶给出固定 \(L\) 的自同构。各标记的 \(b\) 值为零且 \(3\ne0\bmod p\)，故该自同构对每个分支的 \(\beta_+/\beta_-\) 的 \(p\) 次根作用非平凡。由切博塔廖夫定理，其共轭类有正自然密度。这些素数上全部无标记分支完全分裂，带标记条件逐支失败。在 \(p=7,q=6287\) 时十八个有序分支全分裂，对三个无序分支分别取 \(898\) 次幂即排除每一种标记。

<a id="projective-marked-prime-count"></a>

**射影提升与根参数上的筛。** 对模好素数幂 \(q^e\) 的一个有序单位分支，存在单位 \(s\) 使三个 \(s\delta_i(1-r_i)\) 都是 \(p\) 次幂，当且仅当三个 \(\beta_i\) 都是 \(p\) 次幂。事实上 \(\beta_i/\beta_j=(\delta_i(1-r_i)/(\delta_j(1-r_j)))^3\)，且 \(\prod\beta_i=1\)。因 \(p\ge5\)，立方在单位群模 \(p\) 次幂的商中可逆。当三个带标记因子同类时，取 \(s=(\delta_1(1-r_1))^{-1}\)。此处尺度只在这一素数幂上选取。

取 (H34) 的共轭类，密度记作 \(\Delta_+>0\)。它在 \(L\) 完全分裂。§9.4 的三次曲线在齐次坐标中是 \(T_1T_2T_3=zS^3,\ \sum T_i=2S\)。在其函数域中加入 \((\delta_iT_i/(\delta_3 T_3))^{1/p}\)（\(i=1,2\)），取光滑射影正规化。在代数闭包中，直线 \(T_i=0\) 在无穷点 \(I_i\) 与三次曲线的交数为三，故 \(\operatorname{div}(T_i/T_3)=3(I_i-I_3)\)。在 \(I_1,I_2\) 取赋值可见两类模 \(p\) 次幂独立，覆盖几何连通、次数 \(p^2\)。三个无穷点各有驯分歧指数 \(p\)，因为几何局部域中的单位都有 \(p\) 次根；其余各处不分歧。Riemann–Hurwitz 给出亏格 \(1+3p(p-1)/2\)。在单位开集上，每个有理覆盖点恰给一个射影根三元组。删去无穷点及 \(T_i=S\) 的纤维只损失 \(O_p(1)\) 个点。Hasse–Weil 界给每个 \(z=1/\kappa_j\) 共 \(q+O_p(\sqrt q)\) 个可用射影根点，它们迫使 \(q\mid\Phi\)，而 (H33) 排除费马等式。故
\[
 \rho_q=\frac{m}{q}+O_p(q^{-3/2}),\qquad
 \frac{\#\{(u,v,d)\in[1,B]^3:J_{Y_B}<h\}}{B^3}
 \ll_{p,h,\epsilon}(\log\log B)^{-m(\Delta+\Delta_+)+\epsilon}.       \tag{H35}
\]
其中 \(J_{Y_B}\) 计 (H28) 的负号类和本段正号类的并，两类不交。对 \(m\) 个互异 \(z\) 求和、每个射影点取 \(q-1\) 个代表给出第一式。(H28) 的 CRT 乘积给第二式。固定一根的非零仿射图同样包含这些点。固定根乘积 \(U\) 而只变 \(w\) 的一维结果仍用 §9.4 的负号类。[Hasse–Weil 界](https://www.mathe2.uni-bayreuth.de/stoll/teaching/ArithHypKurven-SS2019/Skript-ArithHypCurves-pub-screen.pdf#page=15)

在 \(p=7,q=6287\) 处，三个 \(z=45,1065,5179\)。删去 \(T_i=S\) 后，三条三次曲线有 6153、6231、6213 个可用仿射底点。第一情形可提升到根参数的底点分别为 102、111、114 个，第二情形每个单野标记分别为 120、140、146 个，每个可提升底点给 49 个射影根三元组。这些点命中 \(\Phi\)；同素数上的十八个有序费马分支全部未通过 (H33)。[有限域计数](verify_moving_root_obstructions.py)

**仍缺的全称命题。** (H31) 对给定分母提供了有限表，(H32) 允许只规定一条根的素支撑，(H35) 增强了自由参数上的排除率。一般非正则 \(p\) 还缺对任意 \(B_*\) 的表中每个通过三根完整重数的候选统一导出矛盾。一个充分的结论是，从实际因子对证明其 \(N\) 有一颗好素数使指定分支违反 (H24) 或 (H33)，或直接证明 (H25) 的 \(N\nmid W\)。

<a id="actual-root-slope-and-external-quotient"></a>

### 10.1 三个有理斜率共同承载整个余商

对固定 \(p\ge7\)、标记 \((\delta_1,\delta_2,\delta_3)\) 和下标 \(i\)，以下多项式只依赖这些给定数据。遍历 (H20) 的有序点，在每点置 \(s_l=\delta_l(1-r_l)\)，取所有 \(A^p=s_j/s_i,\ C^p=s_k/s_i\)。定义 \(P_i(X)\) 为以这些 \(A+C\) 的**不同值**为根的首一多项式。根集在有理 Galois 群下稳定。取足够大的 \(b_i\ge0\)，写 \(F_i(X,Y)=p^{b_i}Y^{\deg P_i}P_i(X/Y)\)。则 \(F_i\) 是可计算整系数齐次式，且 \(P_i\) 没有有理根。

在 (H16) 的假设下，对 \(p\ge37\) 的两种情形的本原整数费马点，令 \(g_i=\gcd(|t_j+t_k|,|t_i|),\ n_i=(t_j+t_k)/g_i,\ d_i=t_i/g_i\)。有
\[
 0\ne G=\gcd_{i=1,2,3}\big|F_i(n_i,d_i)\big|,\qquad N\mid G .
 \tag{H36}
\]
(H31) 所选下标的斜率正是 \(-h/(\delta B_*)\)，所以 \(N\) 的**全部**原重数还必须进入非零整数 \(F_i(-h,\delta B_*)\)。这项约束只需 \(h,B_*\)、指数和标记，甚至可以在恢复 \(g\) 前检验给定的素幂。其余两式用各自的有符号既约分数。

**为何不存在有理零点。** 在 \(L\) 上加入所有分支的全部根比，得到含 \(\mu_p\) 的 Kummer 扩张。由 (H34)，每个分支的两大根（即 \(v(r_\pm)=-1\) 的两根）满足 \(s_+/s_-\) 在 \(L\) 中没有 \(p\) 次根。因此 \(A,C\) 作为该扩张群的特征向量不能同时具有平凡特征。若 \(A+C\in L^\times\)，不同特征空间的直和分解却要求两个特征都平凡；同一个非平凡特征的和也不能是非零不变量。还要排除 \(A+C=0\)，这会给 \(s_j/s_k=-1\)。在 (H34) 的素位，唯一有限根有 \(1-r_0\) 为单位，两大根的 \(1-r_\pm\) 赋值为 \(-1\)。对于一大一小，标记带来的 \(0,\pm(p-1)\) 不能抵消赋值差 \(\pm1\)；两大根标记不同时赋值差也非零。两大根标记相同时，(H34) 的首单位读数非零，而 \(-1\) 的读数为零。这证明所有式值均非零。

**为何保留坏约化处的重数。** 在 \(\mathbb Z[1/p]\) 上依次用首一方程加入 \(\kappa\)（实圆分极小式）、\(\lambda\)（\(C_p(1/\kappa,\lambda)=0\)，按首项单位归一化）和三次式 \(P_{1/\kappa,\lambda}\) 的有序三根。后一步先加一个根、再加除以其线性因子所得二次式的一个根。\(\kappa\) 的范数为 \(p\)，而 \(\prod_l(1-r_l)=1/\kappa\)，故每个 \(s_l\) 是单位。再用上述两个首一 \(p\) 次式加入 \(A,C\)。所得代数是有限自由模，特征零纤维由 (H20) 的互异点和各非零根比组成。所有 \(A+C\) 在底环上整，故 \(P_i\in\mathbb Z[1/p][X]\)；这个多项式在特征零纤维上消去 \(A+C\)，由无挠性也在整个代数中消去它。可取乘以 \(A+C\) 的矩阵的特征多项式，再在 \(\mathbb Q[X]\) 中取无重部分以计算 \(P_i\)。

对 \(q^e\Vert N\) 直接将此代数映入 \(\mathbb Z/q^e\mathbb Z\)。(H17) 在实际归一化坐标给出 \(z=1/\kappa,\ C_p(z,\lambda)=0\) 与 \(\psi_p(z)=0\)，后者使 \(\kappa=z^{-1}\) 满足所需极小式。三个 \(a_l/S\) 给出三次式的实际有序分解，两个实际根比 \(t_j/t_i,t_k/t_i\) 给出 \(A,C\)。所有分母由 (H16) 在 \(q\) 为单位。即使三次式约化有重根，这仍是环同态。故 \(q^e\mid F_i(n_i,d_i)\)，对三种 \(i\) 及 \(N\) 的所有素幂合并即得 (H36)。[模整素幂的原分支 (H17)–(H18)](#whole-coordinate-cubic-modulo-quotient)

**单个斜率的确切次数。** 在 (H31) 的下标有 \(\delta_j=\delta_k=1\)，此时 \(\deg P_i=3m\nu p^2\)。乘以固定的 \(\delta_i^{1/p}\) 把全部斜率值化为无标记值，故只须计无标记的 \(A+C\)。每个分支有 \(A/C\notin L\)：一大一小的 \(p\) 次幂比有赋值 \(\pm1\)，两大根之比由 (H34) 排除。两特征由此不同。如果 \(A+C=A'+C'\)，在所有无标记根比的同一 Kummer 扩张内逐个特征投影，就有无序对 \(\{A,C\}=\{A',C'\}\)。又由 \(1-r_i=2/(1+A^p+C^p)\) 恢复第 \(i\) 个坐标及另两坐标的无序对，从而恢复 \(z,\lambda\)。唯一重复来自交换 \(j,k\)，故 \(6m\nu/2\) 个分支各给 \(p^2\) 个不同值。

若只用斜率分子、分母 \(O_p(H^{1/p})\) 和这个次数，上界的高度指数为 \(3m\nu p\)；(H23) 给 \(N\) 的指数仅 \(3\nu(p-1)/p\)。因此这一单式的通用大小估计不足以排除整除。尚未解决的是对**同一**因子对产生的三个式值作更强的公因数估计，使 (H36) 在每个实际候选上失败。

还可定量判断单个斜率的大小比较。固定 \(p\ge37\) 及标记，写 \(D=3m\nu p^2\)。由于 \(P_i\) 无重且无有理根，对它的有限个实根分别用 Roth 定理，在 (H31) 的有界实区间上便有
\[
 |F_i(-h,\delta B_*)|\gg_{p,\epsilon}B_*^{D-2-\epsilon},
 \qquad N\ll_p B_*^{3\nu p(p-1)} .
\]
第一式在每个实根附近使用既约分母 \(\delta B_*\) 的逼近界，其余因子离零有正距离。第二式由 \(H\ll_p B_*^{p^2}\) 及 (H23) 得到。取 \(\epsilon=1\)，左边的指数严格更大。因此当 \(B_*\) 充分大时，试图令这一个非零式值的绝对值小于 \(N\) 在这些必要的大小条件下行不通。此处使用 Roth 的常数一般非有效；(H31) 的有限枚举和 (H36) 的整除均不需要它。[Roth 原文](https://doi.org/10.1112/S0025579300000644)

作为素数幂检验，在旧例 \(p=11,\ q=43,\ e=2\) 的同一分支 \((z,\lambda)=(1228,1131)\) 上，三次式以 \(878,113,859\) 为根模 \(43^2\) 完全分裂。三根均为单位。四种标记的三个下标共给十二个实际斜率。逐一把它们代入 \(\operatorname{Res}_U(U^p-s_j/s_i,(X-U)^p-s_k/s_i)\)，十二个值都被 \(43^2\) 整除。此计算检验的是指定分支的两个根比和原重数。[复算脚本](verify_moving_root_obstructions.py)

对于 \(p=7,\ q=6287\)，还能完整枚举消去式的根。取 \(\mathbb F_q^\times\) 的生成元 \(b\)，在 \(\mathbb F_q[w]/(w^7-b)\) 中写出十八个有序分支上全部 \(A+C\) 并去重。两分子标记相同时观测到 441 个值，标记不同时有 882 个；均达到相应几何计数上界，十二种标记与下标组合都没有底域值。由 (H36) 的有限自由代数，这也验证了相应特征零次数。对 (H31) 所选下标，没有一个值满足 \(1+\delta X^7=0\)。[扩域枚举](verify_moving_root_obstructions.py)

<a id="external-quotient-and-divisor-pair-integer"></a>

**同一因子表与外素余商的公因数。** 取 (H31) 的下标，记 \(D_h=|(\delta B_*)^p/\delta-h^p|,\ J_h=D_h/|t_jt_k|\)。清除 \(p\) 的分母后令 \(\widehat P_i=p^{b_i}P_i\) 并取
\[
 \begin{aligned}
 C_{p,i}&=|\operatorname{Res}_X(\widehat P_i(X),1+\delta X^p)|>0,\\
 \gcd(N,D_h)&\mid C_{p,i},\qquad
 \gcd(|t_jt_k|,J_h)\mid |p^{p-1}-2^p|.                         \tag{H37}
 \end{aligned}
\]
第一项在 (H36) 的范围内成立，第二项适用于 (H31) 的全部素指数及两种情形。若两多项式有公共根 \(T\)，其无标记倍数 \(\delta^{1/p}T\) 是 \(-1\) 的 \(p\) 次根，属于 \(L\)。但每个无标记 \(A+C\) 都不在 \(L^\times\)，矛盾。对 \(q^e\Vert N\)，既约斜率 \(T=-h/(\delta B_*)\) 的分母在 \(q\) 为单位。模 \(q^{\min(e,v_q(D_h))}\)，(H36) 给 \(\widehat P_i(T)=0\)，同时 \(1+\delta T^p=0\)。由结式的 Bézout 等式即得第一项。

证明第二项。若 \(q\mid t_j,\ a=\min(v_q(t_j),v_q(J_h))>0\)，则 \(q\ne p\)，且 \(t_k\) 在该处为单位。在 \(\mathbb Z_q\) 置 \(Z=a_j/(t_j t_k^{p-1})\)。由 \(a_i=t_j^p-a_k\) 代入费马等式，展开并除以 \(t_j^p\)，得到 \(Z^p\equiv-p\bmod q^a\)，这里 \(a_k\equiv-t_k^p\bmod q^a\) 来自 \(2a_j=L_i+t_k^p-t_j^p\) 及 \(L_i=a_j+a_k\)。又 \(L_i+(t_j+t_k)^p=\pm g^pD_h\)，整除 \(q^a\) 的 \(J_h\) 使右边除以 \(t_j t_k^{p-1}\) 后仍为零模 \(q^a\)。展开左边得 \(2Z+p\equiv0\bmod q^a\)。取 \(p\) 次幂并与前式比较，得 \(q^a\mid p^{p-1}-2^p\)。交换 \(j,k\) 并用两根互素，即得整式。故在仅依指数的明列例外素之外，\(D_h\) 在两根原素因子上的重数恰为原重数。要逼出全局矛盾，仍须限制 (H36) 三个斜率式在 \(D_h\) 之外所容纳的共同素幂。

这一结论也控制了 \(N\) 在一个随点变化的素集上的全部重数。令 \(N_{\rm in}=\prod_{q\mid D_h}q^{v_q(N)}\)。由 (H37)，其素支撑落在固定整数 \(C_{p,i}\) 的素支撑中，故在 (H26) 中取此固定素集即得
\[
 N_{\rm in}\ll_{p,\epsilon} H^{2/p^3+\epsilon},\qquad
 N/N_{\rm in}\gg_{p,\epsilon}H^{3\nu(p-1)/p-2/p^3-\epsilon}.
\]
第一情形可对三个 \(D_h\) 的并同时使用此式，只需合并三个固定结式的素支撑。这样便能迫使几乎全部余商重数落在实际因子表所用整数之外，仍须从这些外素中迫使至少一个违反带标记分支条件。

## 11. 三个斜率的分支匹配与整个公因数

<a id="exact-orders-at-all-three-slope-indices"></a>

**每个斜率的精确重数。** 对 (H16) 中 \(p\ge37\) 的本原整数点，固定任一标记和任一指标 \(i\)。存在仅由它们与 \(p\) 决定的可计算正整数 \(D_i\)，满足
\[
 \gcd\!\left(N,\frac{|F_i(n_i,d_i)|}{N}\right)\mid D_i,\qquad
 q\mid N,\ q\nmid D_i\ \Longrightarrow\ v_q(F_i(n_i,d_i))=v_q(N).
 \tag{H38}
\]
特别地，\(\gcd(N,G/N)\mid\gcd_i D_i\)。在例外素处，此式控制两个整数重叠的重数。

先确定三个斜率的切向。沿用 (H34) 的 \(p\) 进嵌入和第一单位系数 \(b\)。记 \(l_a=1-r_a,\ s_a=\delta_a l_a\)。小根在 \((K^+)_p\) 的非分歧扩张中由单根提升给出，故 \(b(s_0)=0\)。将 (H34) 中 \(r_\pm\) 的展开分别代入 \(s_\pm\)，得 \(b(s_\pm)=\mp j(2\xi-1)/(2\xi\eta)\)；这里的 \(j\) 是 \(\kappa_j\) 的共轭标签。标记 \(p\) 及实单位 \(\theta_j/\theta\) 的读数均为零。这三个读数两两不同。因此 \(A/C\notin L\)，所有标记的 \(A,C\) 都在公共 Kummer 扩张的不同特征空间中。两个和相等时，向各特征空间投影恢复同一无序对 \(\{A,C\}\)。若分子标记相等，(H36) 的计数给 \(\deg P_i=3m\nu p^2\)。若分子标记不等，交换后未标记间隙之比将来自 \((l_i,(\delta_k/\delta_j)l_k,(\delta_j/\delta_k)l_j)\)。其最大与最小赋值之差至少为 \(2(p-1)-1\)，而所有实际分支的差都是一。故此时交换不可能，\(\deg P_i=6m\nu p^2\)。

置 \(R=\mathbb Z[1/p]\)。在 \(R[z^{\pm1},\lambda^{\pm1}]\) 上令 \(\mathscr B\) 由 \(A_p(z,\lambda)=0\)、\(\prod_l(X-r_l)=P_{z,\lambda}(X)\) 的系数关系及 (H36) 的两条开根方程给出。因 \(\prod_l l_l=z\)，各分母均可逆。记 \(\psi=\psi_p(z)\)。则 \(\mathscr B/(\psi)\) 正是 (H36) 的有限自由代数 \(\mathscr T\)。事实上 \(\kappa=1/z\) 满足实圆分极小式，\(A_p=\psi-pz\lambda C_p\)，而在 (H36) 的自由代数中 \(\lambda\) 已经可逆：由 (H12)，\(C_p(z,0)=b_{p-3}(z)\) 为单位，再用 \(C_p(z,\lambda)=0\) 即得。故 \(P_i(A+C)=\psi W_i\) 在 \(\mathscr B\) 中成立。用此整系数局部化环上的多项式理想成员表示可求出 \(W_i\)。

在泛纤维的每个标记外分支，(H20) 给出 \(\psi\) 的单零点，开根覆盖在此非分歧。取底曲线局部参数，\(d\log(s_j/s_i),d\log(s_k/s_i)\) 的系数属于 \(L\)，且不同时为零，因为这两个比值是原平面的射影坐标。斜率的微分为两者分别乘 \(A/p,C/p\) 之和。两项的字符不同，因此微分非零。又 \(P_i\) 平方自由，故 \(W_i\) 在每个外分支均非零。

取 \(D_i\) 为 \(\bar W_i\) 在 \(\mathscr T\) 上的乘法行列式的分子绝对值，再去掉 \(p\) 的因子；上述单零性保证该数非零。若 \(q^e\Vert N\)，实际整数点在 \(\mathbb Z_q\) 上给出 \(\mathscr B\) 的取值，所需分母都是单位。由 (H10)、(H16)，\(\psi/N=(p/\delta)V/k^m\) 也是单位，故 \(v_q(W_i)=v_q(F_i(n_i,d_i))-e\)。令 \(a=\min(e,v_q(W_i))>0\)。模 \(q^a\) 取值经 \(\mathscr T\) 分解且消去 \(\bar W_i\)。将乘法算子的特征方程作用于一并取值，即得 \(q^a\mid D_i\)。这给出全部素数上的 (H38)。

<a id="three-root-slopes-match-one-branch"></a>

**三个单独消元的坐标必须匹配。** 固定一种标记及素数 \(p\ge37\)。沿用 (H24) 的正规域 \(L\)。对 (H20) 的每个有序点 \(r\) 和其在 \(\overline{\mathbb Q}\) 上的每个带标记射影提升 \(t\)，置
\[
 s_i=\delta_i(1-r_i),\quad t_i^p:t_j^p:t_k^p=s_i:s_j:s_k,\quad
 f_i=\frac{t_i}{t_1+t_2+t_3},\quad
 \beta_i=\frac{\kappa s_i^3}{\delta}.
\]
则 \(s_j/s_i,s_k/s_i\) 在 \(L^\times/L^{\times p}\) 中线性无关。特别地，\(f_i\) 的分母均非零。令 \(Z_i\) 为各提升上同一标签 \(f_i\) 的不同取值组成的集合，则
\[
 \{(u_1,u_2,u_3)\in Z_1\times Z_2\times Z_3:
                 u_1+u_2+u_3=1\}
 =\mathcal Z_{\boldsymbol\delta} .                                  \tag{H39}
\]
这里 \(\mathcal Z_{\boldsymbol\delta}\) 是由同一带标记提升得到的全部归一化三元组，包含同标记标签的置换。

*两个独立的根类。* 三个 \(\beta_i\) 乘积为一，且 \(\beta_j/\beta_i=(s_j/s_i)^3\)。因 \(p\ne3\)，它们生成的空间等于两个根比类生成的空间（在两个形式独立的坐标上，线性变换的行列式与 \(p\) 互素）。只须在 \(L\) 的一处 \(p\) 进完备域证明两个 \(\beta\) 类独立。取 \(v(\kappa)=2,\ v(p)=p-1\) 及 (H34) 的第一层单位同态 \(b\)。在 \(\kappa=\kappa_j\) 的分支上，一个三次根 \(r_0\) 有限且 \(1-r_0\) 为单位，另两个根 \(r_\pm\) 的赋值为 \(-1\)。(H34) 的展开给出 \(b(1-r_\pm)=\mp j(2\xi-1)/(2\xi\eta)\ne0\)，两数互为相反数。\(b(\kappa)\) 与 \(b(p)\) 均为零。第一情形三个 \(\beta\) 的赋值按有限根、大根、大根的顺序为 \((2,-1,-1)\)。两个大根之比的单位读数非零，故赋值与单位给出两个独立读数。若一个大根为野标记，按有限根、野根、另一大根排序的赋值模 \(p\) 为 \((3,-3,0)\)，其中另一大根的 \(\beta\) 有非零第一层单位读数，仍得独立性。

若有限根带野标记，写 \(k=\kappa_j,\ s=1-r_0,\ s_0=1/\xi,\ c=(p-1)(p-2)/24\)。\(J=k\lambda\) 属于 \((K^+)_p\) 的一个不分歧扩张；多项式 \(kX^3-kX^2+(1-J)X+J\) 模 \(k\) 有单根，故其有限根也在这个扩张内。这里 \(k\) 为素元，以方括号记 Teichmüller 提升，写 \(s=[s_0]\,(1+Dk)+O(k^2)\)，\(D\) 取剩余系数。由 \(\prod\kappa_a=p\) 和 \(k\) 的 Eisenstein 最小多项式可得
\[
 \sigma=\sum_{a=1}^m1/\kappa_a=(p^2-1)/24,\qquad
 p/k^m=(-1)^{m+1}(1+\sigma k)+O(k^2).
\]
事实上最小多项式除首项外的系数全被 \(p\) 整除，一次项系数除以常数项为 \(-\sigma\)。利用 \(1/\kappa_a=-\zeta^a/(1-\zeta^a)^2\)，将 \(1+X+\cdots+X^{p-1}\) 的对数导数及其导数在 \(1\) 处求值即得上述 \(\sigma\)。

另两根为 \(s/2\pm H\)，其中 \(H^2=(1-s/2)^2-1/(sk)\)。在费马幂和 \((1-s)^p+2\sum_{\ell=0}^m {p\choose2\ell}(s/2)^{p-2\ell}H^{2\ell}\) 中，有限根项与 \(\ell=0\) 项之和模 \(k^2\) 为一。这两个 \(p\) 次幂在此精度可用 Teichmüller 常数的幂替代；所得和在不分歧系数域内模 \(p\) 为一。\(\ell=1,\ldots,m-2\) 各项的 \(k\) 赋值至少二。末两项之和为 \(-s^{1-m}(1+[\sigma-ms(1-s/2)^2-cs^3]k)+O(k^2)\)，因为末项为 \(psH^{2m}\)，前一项与之比为 \(cs^2/H^2\)。由 \([s_0]^{m-1}=1\)，比较一次项并代入模 \(p\) 的 \(m=-1/2,\ \bar\sigma=-1/24,\ \bar c=1/12\)，得到
\[
 0=(1-m)D+\bar\sigma-m s_0(1-s_0/2)^2-\bar c\,s_0^3,\qquad
 2\bar\sigma+3D=-s_0(s_0^2-12s_0+12)/12 .                         \tag{*}
\]
此系数在 \(p\ge37\) 时非零。否则 \(12\xi^2-12\xi+1=0\)，且由 \(p=2(m-1)+3\) 有 \(\xi^p=\xi^3\)。若 \(\xi^3=\xi\)，则 \(\xi=-1\)，使 \(p\mid25\)。否则 \(\xi^3\) 为另一根 \(1-\xi\)，因而 \(\xi^4=1/12\)。同时 \(\xi^{p^2}=\xi^9=\xi\)，得 \(\xi^8=1\) 和 \(p\mid143\)。在此标记下 \(\beta_0/k^p=(p/k^m)^2s^3\)，其单位部分除以自身剩余类的 Teichmüller 提升后，\(k\) 的系数恰为 \(2\bar\sigma+3D\)。在 \(\mathbb Q_p(\zeta_p)\) 上不分歧的 \(L_{\mathfrak P}\) 内，一个 \(p\) 次幂单位除以其剩余类的 Teichmüller 提升后由二项展开为 \(1+O(\theta^p)\)，其中 \(v(\theta)=1\)。由 \(v(k)=2\) 和 (*) 知 \(\beta_0\) 的根类非零。其第一层单位读数为零，而大根的 \(\beta\) 有非零读数，故二类独立。以上秩二论证对所有素数 \(p\ge37\) 均成立。

*由特征分组得到 Laurent 恒等式。* 以下论证适用于一切素数 \(p\ge37\)。将待匹配的三个值写作 \(u_i=1/L'_i,\ L'_i=1+A_i+C_i\)。先以六个形式变量表示特征向量 \(A_i,C_i\)，使指数格 \(\Lambda=\mathbb Z^6\) 映入共同初等阿贝尔库默尔扩张在 \(L\) 上的特征群。清分母后得到 \(\sum_{i<j}L'_iL'_j-L'_1L'_2L'_3=0\)，每个单项式在每对变量上的指数仅有 \((0,0),(1,0),(0,1)\) 三种。用支撑中所有具有相同实际特征的指数之差生成 \(R\)，置 \(R'=(R\otimes\mathbb Q)\cap\Lambda\)。

记 \(r=\operatorname{rank}R\)。因至少一对特征独立，上述差向量生成矩阵模 \(p\) 秩至多四。若 \(r=6\)，则由 Smith 标准形每个六阶子式都被 \(p^2\) 整除，但 Hadamard 界给出绝对值至多 \(6^3=216\)。若 \(r=5\)，所选五列必含两个完整变量对和一个单列。对完整对取 Gram 矩阵 \(\left(\begin{smallmatrix}1&1/2\\1/2&1\end{smallmatrix}\right)\)，单列取通常范数。因为每对内的非零差在相差符号下只有 \((1,0),(0,1),(1,-1)\)，每一行的平方范数至多三。故每个五阶子式的绝对值至多 \(3^{5/2}/(3/4)=12\sqrt3<p\)，但它们又都被 \(p\) 整除。两种情形均与秩矛盾。于是 \(r\le4\)，非零极大子式的绝对值至多 \(16<p\)（\(r=0\) 时指数为一）。由此 \([R':R]\) 与 \(p\) 互素，\(R'\) 仍在特征映射的核中。

取劈裂 \(\Lambda=R'\oplus\Lambda_0\)。将 \(R'\) 中的单项式在实际根处求值为 \(L^\times\) 中的系数，其余部分保留为形式单项式。在有限支撑内，两个指数在补格上的投影相同，当且仅当它们的特征相同，这分别由 \(R'\) 在核中及 \(R\) 的定义得到。原恒等式逐特征空间为零，故在 \(L[\Lambda_0]\) 中给出 Laurent 恒等式。各对投影指数在有理数上仍独立，否则一条本原整系数关系将给出两个原特征模 \(p\) 的非平凡关系。

每个三项式几何不可约。其两个指数的有理张成面与补格之交是秩二饱和直和项，可将其整基扩为整个格的基。两指数向量模 \(p\) 独立，作整数可逆单项式代换并按需反射坐标，可使其形如 \(1+cX^a+dX^eY^b,\ a,b>0\)。取 \(1+cX^a\) 的一个非零单根对应的赋值，对 \(Y\) 用 Eisenstein 判据即得在 \(\overline L(X)\) 上不可约，再用本原性得到 Laurent 环中的结论。如果某不可约分母没有其他项共用，其极点不能在和式中消去。三项情况下，三个分母因此全为相伴元。任取其一作公分母，三个分子便各为一个非零常数乘单项式。其和须等于含三个不同单项式的公分母，故各分子逐一等于其中一项。三个值恰来自该提升的三个归一化坐标。第二情形取野标签所属项的分母，只有另两个同标记位置可以交换。

*约化。* 在有限且可有效界定的有理素集之外，上述有限集恒等式在剩余域仍成立。在共同的正规分裂域中，排除分歧素、分母素、非零根坐标归一化分母的零点素、每个 \(Z_i\) 内不同根碰撞的素，以及有限笛卡尔积中所有非零 \(u_1+u_2+u_3-1\) 的范数素因子（可先清分母）。对每个剩余的 \(q\)，即使模 \(q^e\)，三个值各自通过其单根多项式检验且满足和为一时，亦在未分歧局部分裂代数内来自同一带标记三元组。因为每个剩余根有唯一真实根提升到所检精度，而三者之和模 \(q\) 为一已足以由上述排除判定其特征零提升的匹配。本结论用于归一化分母可逆的坐标图，尚不能对每个实际 \(N\) 指出一个必然失败的素幂。

在 \(p=7,q=6287\) 的七次剩余域扩张中另作了直接检验。四种标记各有 \(18\cdot49=882\) 个有序提升。分别独立取三列中的值再要求和为一，每种标记都恰好恢复原来的 882 个三元组。对 \(p=37,41,43\)，Newton 递推还逐个核对了 (*) 的 16、18、19 个分支。[整数及扩域复算](verify_moving_root_obstructions.py)

<a id="common-slope-test-on-integral-candidates"></a>

### 11.1 在实际候选上恢复费马误差的重数

固定 \(p\ge37\) 和标记。取 (H25) 检验之前的 (H1) 本原整数候选，满足其中的实数界、\(N\) 的整性和互素条件，暂不假设 \(E=x^p+y^p-H^p=0\)。以 (H36) 的三个式值计算 \(G\)。存在只依赖指数和标记的可计算整数 \(1\le C\le p^{p^{14}}\)，使
\[
 D=\gcd(N,E),\qquad D\mid\gcd(N,G)\mid C D,\qquad
 \frac{N}{\gcd(N,C)}>H^p\quad\Longrightarrow\quad
               (\,N\mid G\ \Longleftrightarrow\ E=0\,).                 \tag{H40}
\]
特别地，两种情形在 \(H\ge p^{p^{14}}\) 时都有这个充要检验。对 \(p\ge257\) 的第二情形，在候选筛中先施加 Mihăilescu–Rassias 定理 1 的必要高度下界，全部保留的候选都达到上述高度。这里的充要检验尚须证明每个指定候选实际失败。[原高度与误差界 (H25)](#forbidden-frobenius-on-the-whole-quotient) · [第二情形的高度定理](https://arxiv.org/pdf/2108.08580#page=2)

**从局部误差到三个斜率。** 对 \(q^a\mid D\)，由范数定义有 \(\psi_p(z)=0\bmod q^a\)，且 \(A_p(z,\lambda)=E/S^p=0\bmod q^a\)。这里 \(q\nmid 2pU SxyH\)，因而 \(pz\lambda\) 可逆，得到 \(C_p(z,\lambda)=0\bmod q^a\)。以这些实际坐标及根比，重复 (H36) 的有限自由代数求值即得 \(q^a\mid G\)。这一步只使用模该素幂的费马等式。

**反向整除。** 在 \(R=\mathbb Z[1/(2p)]\) 上取三个无重首一斜率多项式构成的有限自由代数 \(\mathscr T=\bigotimes_{i=1}^3 R[X_i]/(P_i)\)。记 \(d'_i=1+X_i,\ Y_i=d'_j d'_k,\ J=d'_1d'_2d'_3-\sum_iY_i\)。令 \(\mathcal E(v)\) 为将 \(L_l=v_l^p/\delta_l,\ a_l=(\sum L)/2-L_l\) 代入 \(\sum_l a_l^p\) 所得的 \(p^2\) 次齐次式。所有特征零斜率根的 \(d'_i\) 均非零。在任一几何三元点，若 \(J=0\)，(H39) 给出同一分支，故 \(\mathcal E(Y)=0\)。以该代数中乘以 \(p^3J\) 的特征多项式除去零根的全部幂，所得首一多项式记作 \(K(Z)\)。于是 \(\mathcal E(Y)K(p^3J)=0\) 在每个特征零三元点成立，因泛纤维为域之积，且 \(\mathscr T\) 无挠，恒等式在 \(\mathscr T\) 成立。[域上的有限 étale 代数](https://stacks.math.columbia.edu/tag/00U3)

令 \(M=\gcd(N,G)\)、\(\Sigma=\sum t_i\)。三个实际斜率 \(\sigma_i=(t_j+t_k)/t_i\) 给出 \(\mathscr T\to\mathbb Z/M\mathbb Z\)，因为 \(M\) 与 \(2pU\) 互素。代入有 \(J=0\) 及 \(Y_i=\Sigma^2 t_i/(t_1t_2t_3)\)，所以
\(M\mid K(0)\Sigma^{2p^2} E\)。为了消去 \(\Sigma\)，令 \(e_i=\deg P_i,\ B_0=|p^{e_1}P_1(-1)|>0\)。由 \(\sigma_1+1=\Sigma/t_1\) 及 \(P_1(\sigma_1)=0\bmod M\)，得 \(\gcd(M,\Sigma)\mid B_0\)。逐素取赋值就能用 \(B_0^{2p^2}\) 代替 \(\Sigma^{2p^2}\)，即 \(M\mid C E\)，其中 \(C=|K(0)|B_0^{2p^2}\)。因 \(M\mid N\)，这也给出 \(M\mid C D\)。若 \(N\mid G\) 且 \(N/\gcd(N,C)>H^p>|E|\)，则 \(E=0\)。

**常数的显式界。** 各分支的 \(pX_i\) 都是代数整数。(H36) 已给出 \(p\) 以外的整性，在 \(p\) 处以 \(v(p)=p-1\) 归一化，两条带标记 \(s_l\) 的赋值差的绝对值至多为 \(p\)，开 \(p\) 次根后可乘 \(p\) 清去分母。因此 \(p^3 J\) 整，\(K\in\mathbb Z[Z]\)，且 \(B_0\) 为整数。对每个复嵌入有 \(1/4\le |z|\le p^2\)。Newton 递推 \(A_n=A_{n-1}-(z-\lambda)A_{n-2}-\lambda A_{n-3}\) 给出系数绝对值之和 \(\|A_p\|_1\le3\cdot4^p\)，故 \(\|C_p\|_1\le6\cdot4^p\)。以 \(C_p\) 关于 \(\lambda\) 首一及其次数 \(\nu\) 取 Cauchy 根界，得 \(|\lambda|\le p^{3p}\)。同样用坐标三次式及 \(\prod(1-r_l)=z\) 得 \(|1-r_l|\le p^{5p}\)、\(|1-r_l|^{-1}\le4p^{10p}\)。两个带标记根比的绝对值遂各至多 \(p^{16}\)。故 \(|d'_i|\le p^{18},\ |p^3J|\le p^{60}\)。由 \(e_i\le6m\nu p^2<2p^4\)，得到
\[
 |K(0)|\le p^{480p^{12}},\qquad B_0\le p^{38p^4},\qquad
 C\le p^{480p^{12}+76p^6}\le p^{p^{14}} .
\]
由 (H25) 的 \(N>H^{3m(1-4/p)-4}>H^{p+1}\) 可用所述高度门槛。在 \(p\ge257\) 时 \((5/2)^{p-1}>p^{14}\)（起点直接比较，随后对数差单调递增）。

<a id="whole-gcd-of-the-three-root-values"></a>

**反例上的整个公因数。** 存在可计算正整数 \(C'_{p,\boldsymbol\delta}\)，使 (H16) 两种情形的每个本原整数费马点都满足
\[
                 N\mid G\mid C'_{p,\boldsymbol\delta}\,N .              \tag{H41}
\]
这里还控制了 \(G\) 中不整除 \(N\) 的素因子。证明时在根射影平面用未约分齐次式 \(H_i=F_i(t_j+t_k,t_i)\)，其值等于 \(g_i^{e_i}F_i(n_i,d_i)\)。三个式的公共几何零点全部位于根的单位开集。若 \(t_i=0\)，首项非零迫使 \(t_j+t_k=0\)，另两斜率为 \(-1\)，与 (H36) 冲突；若 \(\Sigma=0\) 且三根非零，也是同一矛盾。因此可取 \(\Sigma=1\)，用 (H39) 得公共点恰为带标记外素分支。其公共零点概形约化，因为在此图上三个方程只差可逆因子就是各坐标的无重一元多项式，再取 \(\sum f_i=1\) 是从域的有限直积取商。

将 (H20) 的齐次式 \(f=S^{3\nu}C_p(z,\lambda)\) 拉回根平面，清固定分母。在三个仿射图 \(t_k=1\) 各自的有理多项式环中，\(f\) 属于三个 \(H_i\) 的理想，因为它在上述所有点为零而理想约化。该理想添入任一 \(t_s\) 后又含一，因为公共点无零坐标。清分母可在各图取非零整数 \(c,c'\)，分别有 \(cf\in(H_1,H_2,H_3)\)、\(c'\in(H_1,H_2,H_3,t_s)\) 对所有 \(s\) 成立。可用多项式理想成员算法计算，再对各图取公倍数。对 \(q^a\Vert G\)，选 \(t_k\) 为 \(q\) 单位的图，得到 \(a\le v_q(c)+v_q(f)\) 与 \(\min(a,v_q(t_s))\le v_q(c')\)。在整数点上，未清分母的 \(f=U^\nu N\)，且三个 \(t_s\) 两两互素。若 \(a>v_q(c')\)，则 \(v_q(U)\le v_q(c')\)；其余情形已有 \(a\le v_q(c')\)。将清 \(f\) 的固定分母计入 \(c\)，即得 \(a\le v_q(N)+v_q(c)+\nu v_q(c')\)，证明 (H41)。这给出随点变化的公因数相对 \(N\) 的双向控制，尚未给出排除反例所需的严格不整除。

<a id="specified-ideal-and-oriented-characters"></a>

## 12. 指定外部理想与两个坐标对的正则权

对 \(p\ge37\)，沿用 (H16) 的两种情形及 (H24) 的无标记正规域 \(L\supset K=\mathbf Q(\zeta)\)。本节把真整数点的全局开根条件限制到 (H20) 的同一有序点。以下的秩均指 \(L^\times/L^{\times p}\) 中所列元素的维数。

**指定理想。** 固定 \(\kappa=2-\zeta-\zeta^{-1}\)，在 \(K^+\) 取 \(\mathfrak n=\prod_{q\mid N}\mathfrak q(q)^{v_q(N)}\)，其中 \(\mathfrak q(q)\) 由 \(\kappa\equiv k/h\) 唯一确定。以相同规则对 \(R_i\) 定义 \(\mathfrak j_i\)。保留原重数有
\[
 [\mathfrak n]=-\sum_i[\mathfrak j_i]\quad\text{于 }\mathrm{Cl}(K^+)[p],
 \qquad(\mathcal U)=\mathfrak n^p,\quad
 \mathrm N_{K^+/\mathbf Q}\mathcal U=N^p. \tag{H42}
\]
显式全正生成元 \(\mathcal U\) 在第一情形的实野处有非零幂类，首项深度为一或二；在第二情形该处可开根。无分歧类群特征在 \(\mathfrak n\) 上的取值随三个原根理想类之和确定。[逐素等式及野处证明](OUTER_QUOTIENT_IDEAL.md#outer-ideal)

直接以 (H1) 的整数代入 (H33)，在 \(r_i=a_i/S,\ S=Uw,\ \delta_i L_i=t_i^p\) 处有
\[
 \frac{\kappa\,\delta_i^3(1-r_i)^3}{\delta}
     =\frac{\kappa h}{k}\left(\frac{t_i^3}{U}\right)^p .
\]
三个特化类相等，且在 \(k-\kappa h\) 的指定外素幂上共同消去。要得到独立检验，可保留原费马因子的一对共轭方向。

<a id="regular-weights-at-the-whole-quotient"></a>

**在整个 \(N\) 上可以检验的正则权。** 写 \(m=(p-1)/2,\ \nu=m-2\)，令 \(\mathcal R=\{\ell=2,4,\ldots,p-3:p\nmid\operatorname{num} B_\ell\}\)，\(s=|\mathcal R|\)。对 \(X=a_i/a_j\) 定义
\[
 \rho_c(X)=\frac{1+\zeta^cX}{1+\zeta^{-c}X},\qquad
 W_\ell(X)=\prod_{c=1}^m\rho_c(X)^{[c^{\ell-1}]_p}.
\]
在每个本原非零整数费马点的六个有向坐标比上，\(W_\ell(X)\in K^{\times p}\) 对所有 \(\ell\in\mathcal R\) 成立。原稿已有这个整数开根结论。其依据是每个 \(p\) 外素处的分子与分母赋值均为 \(p\) 倍，唯一野素在共轭比上赋值为零。这个幂类的 Galois 权为 \(\omega^{1-\ell}\)，其根理想类由 Herbrand 定理消去，而单位的奇权只可能为 \(\omega\)。[原稿 §§1、7](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [Herbrand 定理](https://www.math.ucla.edu/~sharifi/misc/aws-iwasawa.pdf#page=14)

在 \(A_N=(\mathbf Z/N)[Z]/(Z^2-(2-k/h)Z+1)\) 中以 \(Z\) 代 \(\zeta\)。对每个 \(q^a\Vert N\)，(H17) 选择的实素位模 \(q^a\) 使 \(\kappa\equiv k/h\)，二次代数即 \(K/K^+\) 在该处的基变换；\(q\ne p\)，故为 étale。分母为单位，因为若有 \(a_j+\zeta^{-c}a_i=0\bmod\mathfrak q\)，费马同余将迫使第三坐标被 \(q\) 整除，违背 (H16)。令 \(\epsilon_q\in\{1,-1\}\) 满足 \(q\equiv\epsilon_q\bmod p\)。于是两种情形均须满足
\[
 \quad W_\ell(a_i/a_j)\in A_N^{\times p}
 \quad\Longleftrightarrow\quad
 W_\ell(a_i/a_j)^{(q-\epsilon_q)/p}=1\text{ 于 } A_q
 \quad(\text{每个 }q\mid N).                                      \tag{H43}
\]
这里 \(A_q=A_N\otimes\mathbf F_q\)。共轭比在 \(A_q\) 中的范数为一，此循环群阶为 \(q-\epsilon_q\)。分裂时在两个因子同时开根，惯性时另一因子 \(q-1\) 素于 \(p\)。可逆根用 Hensel 引理提升至原重数，再用中国剩余定理合并。因此即使有分支在约化后相合，整数上的必要条件仍作用于整个 \(N\)。

**在三个原余因子处保留取向。** 对每个 \(q\mid R_i\)，在 (H42) 的指定实素位的两个上素中，选使 \(X=a_j/a_k\equiv-\zeta\) 的那一处。它存在，因为 \(a_j,a_k\) 为单位且 \((a_j+a_k)^2/(a_j a_k)\equiv\kappa\bmod q\)。在 \(W_\ell(X)\) 中只有 \(c=1\) 的分母消失，指数为一。记 \(e_c=[c^{\ell-1}]_p\)。由 \(\prod_{d=0}^{p-1}(1+\zeta^dX)=-(a_i/a_k)^p\)，去掉消失因子后其余因子的乘积模该素为 \(p\)。故有精确的单位剩余值
\[
 (a_i/a_k)^p W_\ell(X)\equiv
 C_\ell=-p\,
 \frac{\prod_{c=1}^m(1-\zeta^{1+c})^{e_c}}
      {\prod_{c=2}^m(1-\zeta^{1-c})^{e_c}}\pmod{\mathfrak Q}.
\]
于是 \(C_\ell\) 在该处必须是剩余域 \(p\) 次幂。此处只需 \(q\ne p\)；不舍去 \(q\mid R_i\) 的原重数。若取三条有向边 \(a_1/a_2,a_2/a_3,a_3/a_1\) 的循环乘积，另两边的单位剩余值均为一，由 \(X=0,\infty\) 及 \(\sum_{c=1}^m c^\ell=0\bmod p\) 得到。在 \(q\mid N\) 上，令 \(M(u)=\prod_{\mathrm{cyc}}(a_j+u a_i)\)，并以 \(M_{\rm rev}\) 表示三边反向后的乘积。循环读数为 \(\prod_c(M(\zeta^c)/M_{\rm rev}(\zeta^c))^{e_c}\)，因为 \(\prod_{\rm cyc}\rho_c=\zeta^{3c}M(\zeta^c)/M_{\rm rev}(\zeta^c)\)。把六个方向全乘会使读数恒为一。这给出了在 (H42) 的指定外素处与三个余因子处比较循环符号的两个输入；要迫使某处违背开根仍需整数条件。

<a id="fixed-cyclotomic-weights-at-original-cofactors"></a>

还可确定上述固定剩余值的哪些部分在每颗原余因子素处都须消失。在 \(K^\times/K^{\times p}\) 中用加法记号定义 \(T_b=\sum_{d=1}^{p-1} d^b[1-\zeta^d]\)。将 \(p=\prod_{d=1}^{p-1}(1-\zeta^d)\) 代入 \(C_\ell\)，以 \(d=1\pm c\) 重排，得到
\[
 [C_\ell]=\sum_{d=1}^{p-1}\bigl(1+(d-1)^{\ell-1}\bigr)[1-\zeta^d]
 =-\sum_{\substack{2\le b\le\ell-2\\ b\ {\rm even}}}
               {\ell-1\choose b}T_b.                                  \tag{H43a}
\]
常数项相消；奇数 \(b\le p-4\) 的 \(T_b\) 为零，因为配对 \(d,-d\) 后只剩 \([-\zeta^d]\)，且 \(\sum_{c=1}^m c^{b+1}\equiv0\bmod p\)。故 \(C_2\) 总能全局开根。对连续正则偶权 \(4,\ldots,2a\)，此三角组的对角元为 \(-(\ell-1)\)，在 \(\mathbf F_p\) 可逆。逐权求解得每颗 \(q\mid V\) 处的 \(T_2,T_4,\ldots,T_{2a-2}\) 全为剩余域 \(p\) 次幂类中的零。每个 \(T_b\) 张成的子空间在 Galois 作用下稳定（允许为零），故结论从选定上素传到 \(q\) 的全部上素。特别地，在所有剩余指数上，实际三个 \(R_i\) 的每个素因子都完全分裂于 \(K\) 及在 \(K\) 上添入 \(T_2,T_4,\ldots,T_{24}\) 的代表元的 \(p\) 次根所得的固定域。这里没有假定这些圆分幂类全局线性无关。

<a id="rank-of-the-two-oriented-edges"></a>

**两个坐标对的秩。** 在 \(L\) 的固定野处取 (H34) 的有序分支，记 \(r_0\) 为有限根、\(r_\pm\) 为两个大根，\(X_\pm=r_0/r_\pm\)。令 \(P\) 为 (H39) 的二维标记根比空间。固定任一标记。若 \(\xi\notin\mathbf F_p\)，则
\[
 \dim\langle [\rho_c(X_\pm)] :1\le c\le m\rangle=2m-1,\qquad
 \dim\big(P+\langle[W_\ell(X_\pm)]:\ell\in\mathcal R\rangle\big)
      =2+(2s-1).                                                  \tag{H44}
\]
对每个 \(\xi\) 和标记，正则权在 \(P\) 之外的秩至少为
\[
 D=s+\#\{\ell\in\mathcal R:\ell>2,\ 2^{\ell-2}\not\equiv1\bmod p\}.
                                                                    \tag{H44a}
\]
特别地，每个剩余 \(p\ge2\,147\,483\,867\) 的前十三个偶指标 \(2,\ldots,26\) 在两条边上恰给 **25** 个额外独立条件。前十三个 Bernoulli 数的相应既约分子依次为 \(1,-1,1,-1,5,-691,7,-3617,43867,-174611,854513,-236364091,8553103\)；这里 \(2^{24}-1<p\)。此外已有 \(s=m-1-i(p)>m/2-1\) 的统一下界。[相对类数界 §1](LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md)

令 \(l=\mathrm{lcm}(2,\mathrm{ord}_p(2))\)。在 \(\ell>2\) 的偶权中，例外至多 \(\lfloor(p-5)/l\rfloor\) 个；由 \(2^{\mathrm{ord}_p(2)}\ge p+1\) 得 \(D\ge2s-1-\lfloor(p-5)/l\rfloor\)。结合上述类数界，每个分支上额外独立条件的下界至少为 \((p-1)/2-3-(p-5)/\log_2(p+1)\)。

*首项计算。* 写 \(\pi=\zeta-1,\ v(\pi)=1\)。对非零 \(e\in\mathbf F_p^m\)，取整提升 \(e_c\)，令 \(d\) 为 \(\sum e_c c^d\ne0\bmod p\) 的首个正奇数。对 \(c^2\) 的 Vandermonde 行列式给 \(d\le p-2\)。置 \(B_e(T)=\sum e_c(T^c-T^{-c})\)。在 \(T=1\) 展开，\(j\) 次系数由次数至多 \(j\) 的奇多项式 \(\binom cj-\binom{-c}j\) 给出，奇数 \(j\) 的最高系数为 \(2/j!\)。所以 \(v(B_e(\zeta))=d\)，且对 \(p\nmid n\)，\(B_e(\zeta^n)/B_e(\zeta)\equiv n^d\bmod\pi\)。此前为 \(p\) 倍的系数因 \(v(p)=p-1>d\) 不贡献。令 \(H_e(X)=\prod_c\rho_c(X)^{e_c}\)，则
\[
 \log H_e(X)=\sum_{\substack{n\ge1\\p\nmid n}}
     \frac{(-1)^{n+1}}{n} X^n B_e(\zeta^n).
\]
因 \(v(X_\pm)=1\)，单边首项深度为 \(d+1\)。对同指数的双边乘积，由 \((X_++X_-)/(X_+X_-)=(1-r_0)/r_0\equiv1/(\xi-1)\)，以及 \(X_+^2+X_-^2\equiv-2X_+X_-\bmod\pi^3\)，除以 \(X_+X_- B_e(\zeta)\) 后首系数为 \(1/(\xi-1)+2^d\)。该数非零时深度为 \(d+2\)。对 \(1+\pi^2\) 中的单位，对数保深度；在这个对 \(\mathbf Q_p(\zeta)\) 不分歧的完备域里，主单位的 \(p\) 次幂属于 \(1+\pi^p\)。故深度 \(2,\ldots,p-1\) 互异的首项给出独立幂类。

当 \(\xi\notin\mathbf F_p\) 时，用各奇数 \(d=1,3,\ldots,p-2\) 的单边组合，再取 \(d\le p-4\) 的双边组合，恰得 \(2m-1\) 个不同深度。上界来自费马曲线上的确切函数恒等式 \(W_2(X_+)W_2(X_-)\in L^{\times p}\)：取 \(t=r_0/r_+,\ z=-r_-/r_+\)，在原稿 (4) 中用 \(z^p=1+t^p\) 即得。因有向因子和原稿乘积只差 \(p\) 次幂，此关系正是系数向量 \((c,c)_{c=1}^m\)。它生成完整两组的关系核。[显式互补根 (3)–(4)](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [Banerjee–Merel，第 4.3–4.4 节的尖点除子与覆盖](https://arxiv.org/pdf/2210.04439#page=18)

对权 \(e_c=c^{\ell-1}\) 首个奇矩为 \(d=p-\ell\)，由偶幂在 \(\mathbf F_p^\times\) 上的和得到。所有正则权均在深度四以上（含四）。第一情形或大根带野标记时，(H39) 的赋值和第一单位系数在 \(P\) 上联合单射。有限根带野标记时，(H39) 用一条单位首项深度为一的类和一条去除一致化元的 \(p\) 次幂后首项深度为二的类给出基。因此这批正则权与 \(P\) 交为零。若 \(\xi\in\mathbf F_p\)，由 \(\xi^{m-1}=1,\xi\ne1\) 及 \(\gcd(m-1,p-1)\le2\) 得 \(\xi=-1\)。双边首项仅在 \(2^{\ell-2}\equiv1\bmod p\) 时可能消失。取全部单边权，再取 (H44a) 中的双边权，其深度互异且小于 \(p\)。这也证明了 (H44a)。在任一 \(\xi\)，十三权的上界都由同一条权二关系给出。

<a id="new-forbidden-primes-after-marking"></a>

**通过旧标记而仍被排除的素数。** 固定任一标记及一个有序分支。在剩余指数范围内，有正自然密度的有理素数完全分裂 \(L\)，其中所选分支在某个上素处通过 (H33)，而每个有序分支都违反至少一项 (H43)。把所有分支的根比及上述权的 \(p\) 次根加到 \(L\)，并取其共轭，得对 \(\mathbf Q\) 正规的域。在其对 \(L\) 的 Kummer 群中，条件于消去所选平面 \(P\)，任一其他分支至少仍有 \(D-2\) 个独立权读数。因此条件于该平面的上素中，存在任一分支通过全部正则权的比例至多
\[
                   6m\nu\,p^{-(D-2)}<1.                           \tag{H45}
\]
所用不等式已由 \(D\ge25\) 保证。分支的有限个坏素可删去。取满足所述条件的群元素的共轭类，用切博塔廖夫定理即得有理素数断言。反过来，在这个有限正规域完全分裂的素上所有这些检验都通过。

更一般地，对固定 \(p\)，容许作为 (H16) 中外素的有理素有一个由有限 Galois 扩张定义的包含集，其自然密度至多 \(6\nu p^{-D}\)。取上文同一正规扩张，在 \(h\in\mathrm{Gal}(L/\mathbf Q)\) 的提升中计数。若该素实现一个有序点，去掉有限坏素后，\(h\) 固定其三个坐标且 \(h\zeta=\zeta^\epsilon\)，\(\epsilon=\pm1\)。该分支有 \(D\) 个独立的正则权乘积 \(\alpha\)，每个都实际满足 \(h\alpha=\alpha^\epsilon\)。选 \(y^p=\alpha\)，写提升 \(g y=\zeta^d y^\epsilon\)。随提升变化，\(D\) 维读数均匀分布。正号素通过开根要求 \(d=0\)；负号素通过开根要求根在 \(\mathbf F_{q^2}\)，而 \(g^2 y=\zeta^{-2d}y\)，也须 \(d=0\)。对每个固定点计至多 \(p^{-D}\)，再对 \(h\) 平均。Burnside 引理给固定点数的平均为有序分支的轨道数。每个轨道投影到全部 \(m\) 个共轭 \(\kappa\)，故至多有 \(6\nu\) 个轨道。所计的包含集取为某个固定点通过全部有向权的 Frobenius 条件，因而在共轭下不变。

对于真实的 \(N\)，应在 (H42) 指定的素位检验 (H43)；目前还缺迫使同一个整数 \(N\) 含一处失败或给出严格下降的论证。

这套检验在无标记层的每个可行 Frobenius 类上仍容许某些提升。事实上 \([L:\mathbf Q]\) 素于 \(p\)：在圆分域上依次分裂次数 \(\nu<p\) 的互补多项式及三次式，各步群阶的素因子均小于 \(p\)。若 \(h\) 阶为 \(n\)，任取提升，其阶为 \(n\) 乘一个 \(p\) 幂。取一个模 \(n\) 为一且被这个 \(p\) 幂整除的幂次，得同阶提升。此提升在每个固定分支的权根上满足 \(n\epsilon^{n-1}d=0\bmod p\)，故 \(d=0\)。两个模 \(p\) 符号的原可行类都保留了通过全部正则权的提升。

**有限例。** 对坐标对 \((j,k)=(2,3),(1,3),(1,2)\)，依次使用 \(X=a_k/a_j\)。在旧的 \(p=11,\ q=43\) 负号模型 \((875,1,1153)\) 中，四种标记均通过模 \(43^2\) 的三条线性开根。取 \(Z^2-36Z+1=0\) 于 \(\mathbf F_{43^2}\)，则 \(W_2^{(43+1)/11}\) 的三个 \(Z\) 指数为 \((1,10,1)\)。在正号 \(p=7,\ q=1429\) 的枚举中，唯一容许旧标记的无序三元组为 \((413,1030,1416)\)，野标记在第一个根。取 \(\zeta=1238\)，依照同一顺序的权二符号指数为 \((4,3,4)\)，因而它的六个重排也全部被排除。[复算](verify_moving_root_obstructions.py)

<a id="oriented-reciprocity-on-the-actual-quotient"></a>

**实际余商上的符号乘积。** 取 \(X=a_j/a_k\)，令 \(i\) 为第三个指标，\(f=k_0-\kappa h\)，这里 \(k_0=w^3\) 与指标 \(k\) 区别。记 \(\mathfrak Q_i(q)\) 为 (H43a) 中 \(X\equiv-\zeta\) 的取向。对任一偶数 \(2\le\ell\le p-3\)，用素理想的 \(p\) 次幂剩余符号有
\[
 \prod_{\mathfrak Q\mid\mathfrak n\mathcal O_K}
  \left(\frac{W_\ell(X)}{\mathfrak Q}\right)_p^{v_{\mathfrak Q}(\mathfrak n\mathcal O_K)}
 =
 \prod_{q\mid R_i}
  \left(\frac{C_\ell}{\mathfrak Q_i(q)}\right)_p^{-2v_q(R_i)} .
                                                                    \tag{H46}
\]
这条恒等式的推导只用原费马因子的赋值和局部取值。对 \((W_\ell(X),f)\) 用 Hilbert 乘积公式。在 \(p\) 外，\(W_\ell\) 的赋值均为 \(p\) 倍。\(f\) 为单位时驯符号平凡，其余位置由 (H42) 给出。在 \(q\mid R_jR_k\) 处，\(X\) 为零或无穷，剩余值为一；在 \(q\mid R_i\) 处去掉坐标的 \(p\) 次幂后剩余值为 \(C_\ell\)。因为 \(\overline{W_\ell}=W_\ell^{-1}\) 且 \(f\) 为实数，两个共轭上素的 Hilbert 符号相同，得到指数中的二。

在唯一的野处 \(\pi\)，\(W_\ell(X)\) 的根类为权 \(\omega^{1-\ell}\)。与任一有理数配对都平凡，因为该数权零、符号值权一，而 \(\ell\not\equiv0\bmod (p-1)\)。第一情形 \(p\mid w,\ p\nmid U\)，有 \(f/(-\kappa h)=1-k_0/(\kappa h)\in1+\pi^{p+1}\mathcal O\)。第二情形 \(p\mid U,\ p\nmid w\)，有 \(f/k_0=1-\kappa h/k_0\in1+\pi^{p+1}\mathcal O\)。这个深度可用局部对数开 \(p\) 次根。第一情形余下的 \((W_\ell,\kappa)_\pi\) 也为一，因为 \(\kappa\) 在 \(p\) 外为单位，所有驯符号由 \(p\) 倍赋值消去，再用乘积公式。于是两种情形的野项均为一，得到 (H46)。三边循环乘积对应将三个等式相乘。[Hilbert 符号及互反律，Milne《类域论》](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

对每个正则 \(\ell\)，(H43a) 前的原余因子条件使右侧逐项为一。故计算整份 \(\mathfrak n\) 上的单边或循环一次符号，均恢复同一个相容等式。剩余问题是从同一整数点强迫一颗实际素的条件失败，或保留规范 \(p\) 次根在各素位的取值，比较下一层符号与原余因子的根相位。

**第一次开根后仍然保留的读数。** 取原稿 (1) 的规范根 \(\rho(x)^p=\prod_{d=1}^{p-1}(1-\zeta^d x)^d\)，置 \(G_i=\rho(-a_i/a_j)\rho(-a_i/a_k)\)。对第一、第二情形均有
\[
 G_i\equiv \zeta^{-1/2}\pmod{\mathfrak j_i\mathcal O_K},\qquad
 \left(\frac{G_i/\bar G_i}{\mathfrak j_i\mathcal O_K}\right)_p
       =\zeta^{-2(R_i-1)/p}.                                       \tag{H47}
\]
第一式指各局部整环内的素幂同余；\(1/2\) 按模 \(p\) 解释。事实上，在 \(q^a\Vert R_i\) 的两个指定上素处，(H42) 给 \(-a_k/a_j\equiv\zeta^d\)，其中 \(d=\pm1\)。取 \(t=a_i/a_j\)，有 \(v_q(t)\ge a\)。原稿 (5) 的局部公式给 \(G_i=\zeta^{-d^2/2}A(t)A(-t/z)\)，其中 \(z=-a_k/a_j\)，两个整系数局部根取常数项一。因此同余保留全部 \(a\) 阶。两上素对共轭稳定，故 \(G_i/\bar G_i\equiv\zeta^{-1}\)；且 \(q\equiv1\bmod p\)，两份剩余域均为 \(\mathbf F_q\)。乘积符号的指数为 \(-2\sum_{q\mid R_i}v_q(R_i)(q-1)/p\)，由原重数相乘模 \(p^2\) 即得 (H47)。

对所有 \(q\mid R_i\)，其实 \(b_q=v_p(q-1)\ge2\)。第一情形及第二情形的非野坐标，用 Furtwängler 第一定理 \(q^{p-1}\equiv1\bmod p^2\) 和已知 \(q\equiv1\bmod p\)。第二情形野坐标处，模 \(q\) 的另两坐标由两条未带野标记的线性幂给出，其比的负值既为 \(p\) 次幂又有阶 \(p\)。故 (H47) 的一次符号在实际点总为一，而在每个指定素位的剩余域上能精确指出首个失败的根次数：
\[
 \overline{G_i/\bar G_i}=\zeta^{-1}\in
 (\mathbf F_q^\times)^{p^{b_q-1}}\setminus(\mathbf F_q^\times)^{p^{b_q}} .
                                                                    \tag{H47a}
\]
左端的横线在此表示取剩余值，分母中的横线表示复共轭。结论由 \(\mathbf F_q^\times\) 循环及 \(\zeta\) 有阶 \(p\) 得到。因此每颗原余因子素都有非平凡的高次读数，其层数随素数而变。尚须将这些指定素位上的读数与同一实际 \(\mathfrak n\) 相比，并控制其余支撑、野处以及可能的原重数相消。[规范根及相位恒等式 (1)、(4)、(5)](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [野坐标余因子 §2](FURTWANGLER_COFACTOR_CONGRUENCES.md) · [Furtwängler 第一定理的适用情形，注 3.5](https://www.numdam.org/item/10.5802/pmb.a-146.pdf#page=17)

在 \(p=7,q=197\) 的局部模型上，以原稿 (5a) 的多项式直接代入 \(t=q^2,\ z=\zeta^{\pm1}\bmod q^3\)。两取向在模 \(q^2\) 恢复同一共轭商 \(\zeta^{-1}\)，七次幂检验通过，四十九次幂检验在 \(\mathbf F_{197}\) 取值 \(191\ne1\)。[精确复算](verify_moving_root_obstructions.py)

<a id="oriented-divisor-and-fixed-prime"></a>

## 13. 同一个实际余商、定向除子与固定素数 \(2\)

设 \(p\ge37\) 为素数，在任一情形假设存在本原非零整数反例。沿用 (H9)、(H16)、(H42)，特别是 \(R_1R_2R_3=V,\ (N,V)=1,\ z=h/k,\ f=k-\kappa h,\ K=\mathbf Q(\zeta_p),\ F=K^+\)。以下各个根的要求均施于指定的素位。

**三个规范根。** 写 \(Z_i=G_i/\bar G_i\)。对 \(q\mid N\)，令 \(\epsilon_q\in\{\pm1\}\) 满足 \(q\equiv\epsilon_q\bmod p\)，\(b_q=v_p(q-\epsilon_q)\)。倒数坐标对的进位等式给精确相位；对指定剩余域中的范数一群取幂即得
\[
 \prod_i Z_i=\zeta^{1/2},\qquad
 \prod_i Z_i^{(q-\epsilon_q)/p^{b_q}}
       =\zeta^{(q-\epsilon_q)/(2p^{b_q})}\ne1 .                    \tag{H48}
\]
故在**每颗实际外素**至少有一个 \(Z_i\) 不能开 \(p^{b_q}\) 次根。对 \(q\mid R_i\)，(H47a) 已指定失败的顶点 \(i\)。三商在三个原支撑上的赋值由专题 (2) 给出；在一个支撑上投影到逆 Teichmüller 角色，其非零读数等于另外两份原余因子的逐素幂剩余符号按原重数相乘。各 \(R_i\) 还能由一个显式正整数与去 \(p\) 的坐标积取最大公因数精确恢复。[三商的除子、全局开根层及异边读数 (1)–(9)](CANONICAL_ROOT_QUOTIENT_DIVISORS.md#canonical-root-divisors) · [实际外素相位](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#top-phase-at-each-outer-prime)

令 \(\epsilon=\prod_{q\mid N}\epsilon_q^{v_q(N)}\)。原整数的权一互反给两种情形共同的同余
\[
 V\equiv\epsilon N\equiv1\bmod p^3,\qquad N^2V^5\equiv1\bmod p^4 . \tag{H49}
\]
特别地，若 \(v_p(V-1)=3\)，则某颗实际 \(q\mid N\) 有 \(b_q+v_p(v_q N)\le3\)。对满足额外整数幂条件的原余因子，这两个精度同步提升。分别计算每个外素时 (H48) 非平凡，但在统一层次上合并素数及重数时确实可能相消。[整商的逐层证明及假设](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#fourth-digit-of-the-whole-quotient) · [几何分支上的单位及其与既有权的独立范围](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#projected-value-and-old-weights)

**原线性根能选到多少外部重数。** 第一情形任取 \(i\)，第二情形取野坐标 \(i\)，余下 \(j,k\) 有 \(L_j=t_j^p,L_k=t_k^p\)。在第二圆分层取 \(t_j+\zeta_{p^2}t_k\)，其相对范数为 \(T_i=L_j+\zeta L_k\)。它在每个指定的 \(q^a\Vert R_i\) 上方选出一颗重数恰为 \(a\) 的素。令 \(B_i=\mathrm N_{K/\mathbf Q}\gcd(\mathfrak n\mathcal O_K,(T_i))\)。专题 (2) 的同一个非零整数 \(D_p\) 对所有可取的 \(i\) 有效，故
\[
 B_*=\operatorname{lcm}_{i} B_i\mid\gcd(N,D_p),\qquad
                  N/B_*>2^{\,p^2/12-51p}.                           \tag{H50}
\]
此处允许为 \(N\) 的不同素因子选不同的 \(i\)，公重数逐素取最大值。对每个 \(i\)，另有不依赖高度的有理整数公因子界 \(\gcd(N,|\Phi_{p^2}(-t_j,t_k)|)\mid C_p^*\)，覆盖不同圆分嵌入。在只需高度估计时还可直接用 \(|\Phi_{p^2}(-t_j,t_k)|\le p(2H)^{p-1}\) 与 (H25)。在 (H26) 取 \(T\) 为所有这些固定 \(C_p^*\) 的素支撑之并，得 \(N\) 中由这些有理圆分值的素因子承担的**全部**重数之积为 \(O_{p,\varepsilon}(H^{2/p^3+\varepsilon})\)。这一步的常数依赖 \(p\)。式 (H50) 自身只界定公重数。[选定提升、黄金方程结式及显式界](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#golden-intersection) · [不同嵌入的整除](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#all-embeddings)

<a id="quadratic-orientation"></a>

**保留全部 \(VN\) 的一个定向。** 由 (H15) 有 \(0<z<1/4\)。取实根 \(\alpha,\beta\) 满足 \(\alpha+\beta=1,\ \alpha\beta=z\)，令 \(E=\mathbf Q(\alpha)\)（两根有理时 \(E=\mathbf Q\)），\(\theta=-\alpha/\beta\)。取 CM 二次扩张
\[
 D=F((\alpha-\beta)(\zeta-\zeta^{-1})),\quad
 I=[\delta=1],\quad g=f/\kappa^I,\quad
 A=\frac{h}{\kappa^I}(\zeta/\theta+\theta/\zeta-2).
\]
横线表示复共轭。令 \(B=\beta\zeta^{1/2}+\alpha\zeta^{-1/2}\)，其中半指数按模 \(p\) 解释。由 \(B+\bar B\in F,\ B-\bar B\in D\) 有 \(B\in D\)，而 \(B\bar B=f/k,\ A=-kB^2/\kappa^I\)。特别地 \(A\in D\)，并有
\[
 A\bar A=g^2,\qquad
 A+\bar A=(k\kappa-2k-2h\kappa)/\kappa^I,\qquad
 \Psi=B/\bar B=-A/g.                                                \tag{H51}
\]
式 (H42) 给 \((g)=\mathfrak n\prod_i\mathfrak j_i\)。迹也为整，因为第一情形 \(p\mid k\)。故 \(A\) 为代数整数。对 \(q^a\Vert VN\) 的指定实素 \(\mathfrak q(q)\)，有 \(k\equiv\kappa h\bmod\mathfrak q^a\)，所以上述迹约化为 \(h\kappa^{1-I}(\kappa-4)\ne0\bmod\mathfrak q\)。这里 \(q\ne p\)，且本原 \(p\) 次根不可能与其逆相等。\(A\) 的二次方程模 \(\mathfrak q\) 有两个不同的根，恰为零与此迹，故 \(\mathfrak q\) 在 \(D/F\) 分裂。记零根一侧为 \(\mathfrak q^+\)，共轭为 \(\mathfrak q^-\)。范数等式给 \(v_{\mathfrak q^+}(A)=2a,\ v_{\mathfrak q^-}(A)=0\)；其余各有限素处 \(A\) 均为单位。由 \(g\) 的除子立得
\[
 (\Psi)=\prod_{q^a\Vert VN}(\mathfrak q^+/\mathfrak q^-)^a .        \tag{H52}
\]
这保留了负号外素及原重数，在 \(p,U,w\) 上都没有额外项。把 \(\mathfrak n,\mathfrak j_i\) 分别提升到所有正侧素得 \(\mathfrak n^+,\mathfrak j_i^+\)。它们的乘积的平方是 \((A)\)，故在 \(\mathrm{Cl}(D)\) 的 \(p\) 主部中 \([\mathfrak n^+]=-\sum_i[\mathfrak j_i^+]\)。这个等式选定了每个分裂对的一侧。

**在同一颗 \(2\) 上检验此主除子。** 对任意 \(\ell\mid U,\ \ell\ne p\)，有 \(z\equiv0\bmod\ell\)。多项式 \(X^2-X+z\) 在 \(\mathbf Q_\ell\) 有两个整根，分别约化为零、一。因此 \(D\) 在 \(\ell\) 的完备域与 \(K\) 的对应完备域同构。在一处这样的嵌入中，若 \(\alpha\) 约化为零，\(\Psi\equiv\zeta\)；若 \(\beta\) 约化为零，\(\Psi\equiv\zeta^{-1}\)。令 \(f_\ell=\operatorname{ord}_p(\ell)\)，\(b_\ell=v_p(\ell^{f_\ell}-1)\)。在阶为 \(\ell^{f_\ell}-1\) 的剩余乘法群中，上述值可开 \(p^{b_\ell-1}\) 次根而不能开 \(p^{b_\ell}\) 次根。因为 \(2\mid U\)，同一有理素数 \(\ell=2\) 对每个剩余 \(p\) 和两种情形都适用。赋值与首个开根失败因而同时得到，且分别位于 \(VN\) 与 \(2\)。

设 \(t=\min_{q\mid VN}v_p(v_q(VN))\)，以 (H52) 定义分式理想 \(\mathfrak J=(\Psi)^{1/p^t}\)。若 \(E\) 为二次数域，则在 \(\mathrm{Cl}(D)^-\) 中有
\[
 p^{\max(0,t-b_2+1)}\mid\operatorname{ord}[\mathfrak J],
                 \qquad \operatorname{ord}[\mathfrak J]\mid p^t .    \tag{H53}
\]
确实，若其阶为 \(p^a\)，写 \(\mathfrak J^{p^a}=(u)\)。因 \(\bar{\mathfrak J}=\mathfrak J^{-1}\)，\(\Psi^2/(u/\bar u)^{p^{t-a}}\) 是代数单位，其每个复嵌入绝对值为一，故为单位根。若 \(\mu_p\not\subset D\)，单位根可开任意层 \(p\) 次根。在 \(2\) 上的检验给 \(t-a<b_2\)。若 \(\mu_p\subset D\)，由 \([D:\mathbf Q]=p-1\) 得 \(D=K\)，且 \(\alpha-\beta\in F\)。二次数域 \(E\subset F\) 在 \(2\) 分裂，两个素都能提升到 \(K\)。同一单位根的 \(p\) 主部为同一 \(\zeta^c\)，而 \(\Psi^2\) 分别约化为 \(\zeta^2,\zeta^{-2}\)；因 \(p\ge37\)，至少一处仍有阶 \(p\) 的相位，仍得 \(t-a<b_2\)。两根皆有理时，(H51)–(H52) 与 \(2\) 上的检验仍成立，(H53) 的最后一个去扭论证需要另行处理。

**下一条互反等式的两个输入。** 置 \(r_i=a_i/S,\ Y_i=(r_i-\alpha)/(r_i-\beta)\)。由 (H9) 的坐标三次式，
\[
 \prod_iY_i=-1/\theta,\qquad
 (r_i-\alpha)(r_i-\beta)=(1-r_i)r_jr_k .                           \tag{H54}
\]
在 \(\mathfrak q^+\) 上进一步置入 \(EK\)，有 \(\theta\equiv\zeta\bmod\mathfrak q^a\)，因为 \(\theta+\theta^{-1}=2-k/h\) 与 \(\zeta+\zeta^{-1}\) 同余，根可分，\(A\) 选零的一侧。因此在每颗 \(q^a\Vert N\) 的这一定向上，
\[
 Y_i\equiv-\frac{a_i+\zeta L_i}{L_i+\zeta a_i}
                \pmod{\mathfrak q^a},\qquad L_i=S-a_i .
\]
(H54) 使分子分母在此为单位。在 \(q\mid R_i\) 的正侧则 \(Y_i\equiv-\zeta\)。当 \(E\not\subset K\) 时，交换 \(\alpha,\beta\) 而固定 \(K\) 使 \(Y_i,\Psi\) 都取逆，故两处伴素对这两项的 Hilbert 符号相同。后一节用 (H55) 逐处算出这一对的符号。要与 (H48) 的失败相冲突，仍须在同一素位、同一层取得独立的开根条件。

第一情形中 (H53) 也覆盖 \(E=\mathbf Q\)。把两根写成 \(\alpha=u/(u+v),\ \beta=v/(u+v)\)，\(u,v\) 是互素正整数。因 \((h,k)=1\)，有 \(uv=h,\ (u+v)^2=k=w^3\)，且 \(p\mid u+v\)。在 \(K\) 的野处取 \(\pi=\zeta-1\)。由
\(\Psi=(v\zeta+u)/(v+u\zeta)\) 可见分母的 \(\pi\) 阶为一，而 \(\Psi+1=(u+v)(1+\zeta)/(v+u\zeta)\) 的阶至少 \(p-2\)。故 \(\Psi^2\equiv1\bmod\pi^2\)。当 \(t-a\ge1\) 时，(H53) 证明中的单位根扭转必无 \(\mu_p\) 分量：先剥去素于 \(p\) 的 Teichmüller 单位，在 \(K_\pi\) 中主单位的 \(p\) 次幂模 \(\pi^2\) 为一，非平凡 \(\mu_p\) 在此商中可见。再用 \(2\) 上的检验即得结论。第二情形两根皆有理时 \(p\mid uv\) 且 \(p\nmid u+v\)。模 \(\pi^2\)，\(\Psi\) 同余于由 \(p\mid u\) 或 \(p\mid v\) 选定的 \(\zeta^{\pm1}\)。若 \(2\) 与 \(p\) 分别整除不同的 \(u,v\)，同一扭转在两处也不能消去相反的相位，故仍有 (H53)。同侧时仍须补充输入。

有理分裂亦给两个直接排除。写 \(u+v=C^3,\ w=C^2\)。第一情形有 \(u=X^{p-3},\ v=Y^{p-3}\)，\(p\nmid XY,\ p\mid C\)。模 \(p\) 得 \((X/Y)^2=-1\)，故排除 \(p\equiv3\bmod4\)。第二情形若 \(h=U^{p-3}/p\) 为整数立方，则 \(u,v\) 各为立方，而 \(u+v=C^3\) 与已结的指数三下降矛盾。Darmon–Merel 主定理 (3) 加有理椭圆曲线的完整模性可从外部排除第一情形的全部有理分裂指数；本项目的圆分覆盖只计入上面直接给出的范围。[Darmon–Merel，主定理 (3)](https://www.math.mcgill.ca/darmon/pub/Articles/Research/18.Merel/paper.pdf#page=2) · [Breuil–Conrad–Diamond–Taylor，定理 A](https://math.stanford.edu/~conrad/papers/tswfinal.pdf#page=1)

**同一组二次坐标能否直接给出新符号。** 写 \(M_y(t)=(y-t)/(1-yt)\)。由 Hilbert 符号的双线性、反对称性及 Steinberg 关系 \((u,1-u)=1\)，在任一含 \(\mu_{p^b}\) 的局部域中有
\[
 (t,M_y(t))_{p^b}
     =(y,t+t^{-1}-y-y^{-1})_{p^b}.                                \tag{H55}
\]
将 \(M_y(t)=y(1-t/y)/(1-ty)\) 代入，即可把三个因子合为 \((y,(1-t/y)(1-ty)/t)\)。这里取非零且分母非零的输入。因为 \(\Psi=M_\zeta(\theta)\)，故 \((\theta,\Psi)=(\zeta,-f/h)\) 逐素成立。更一般地 \(Y_i=M_x(\theta)\)，其中 \(x=-a_i/L_i\in\mathbf Q\)。置 \(y=M_x(\zeta)\)，则 \(M_y(Y_i)=-\Psi\)，而 \(-1\) 有任意奇次根；所以
\[
 (Y_i,\Psi)_{p^b}
       =(y,Y_i+Y_i^{-1}-y-y^{-1})_{p^b}.
\]
右边第一项来自 \(K\)，第二项来自 \(F\)。当 \(E\) 为二次数域时，每个 \(Y\in E^\times,\ N_{E/\mathbf Q}Y=1\) 都可这样参数化，取 \(x=(Y+\theta)/(1+Y\theta)\in\mathbf Q\)，并另取 \(x=\infty\) 处理 \(Y=-1/\theta\)。因此单用该二次域的范数一元作互反输入，在各个高层都只恢复来自底层的两个参数。下一问是对 (H52) 的同一除子，找出由原整数点选定、在高圆分层不同上素取不同值的参数，并在 \(2\) 或实际 \(N\) 的一颗素上独立迫使同层开根；另一条可检验的途径是从原重数得到 \(\mathfrak J\) 的上阶界，与 (H53) 比较。[Hilbert 符号与范数判据，Milne《类域论》](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

**有理分裂时对原重数的直接限制。** 在上述有理分裂情形中还能直接限制 \(t\)。写 \(b_\ell=v_p(\ell^{\operatorname{ord}_p(\ell)}-1)\)，其中 \(\ell\ne p\)。第一情形对每个 \(\ell\mid uv\) 都有 \(t<b_\ell\)，特别是 \(t<b_2\)。第二情形取 \(p\mid u\)，则每个 \(\ell\ne p,\ \ell\mid v(u-v)(u+v)\) 均有 \(t<b_\ell\)，包括 \(w\) 的全部素因子。为证 \(t\ge1\) 时的断言，将 \(\Psi\) 投影到 \(K^\times/K^{\times p^t}\) 的 \(\omega\) 分量。在野处取符号与扭转 \(\zeta^{-c}\) 使 \(\pm\zeta^{-c}\Psi\equiv1\bmod\pi^2\)。其全部有限赋值为 \(p^t\) 倍，故已有权一开根引理使其 \(\omega\) 投影在 \(K\) 可开 \(p^t\) 次根。因此 \(\Psi\) 的投影模 \(p^t\) 次幂等于这同一 \(\zeta^c\)。幂等元为 \((p-1)^{-1}\sum_d\omega(d)^{-1}\sigma_d\)。在 \(\Psi\equiv\zeta^{\pm1}\) 的素上，各共轭将剩余值取 \(d\) 次幂，故投影保留该相位。在 \(u-v\) 或 \(u+v\) 的素上，剩余值为一或负一。上述野处计算在第一情形确定 \(c=0\)，在第二情形确定 \(c\) 为 \(u\) 侧相位。逐素检验其余所列剩余值即得。首层限制亦见广义 Furtwängler 定理的特殊情形与第二情形。[整数点的权一开根](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [Gras–Quême 推论 2.15–2.16](https://www.numdam.org/item/10.5802/pmb.a-146.pdf#page=10)

<a id="whole-original-source-at-a-moving-level"></a>

**全部原余因子按原重数相乘仍有非平凡读数的共同层。** 对 \(b\ge2\) 取 \(p^b\) 阶本原根 \(\eta\)，使 \(\eta^{p^{b-1}}=\zeta\)，置 \(K_b=\mathbf Q(\eta)\)，使用
\[
 Y_{i,b}=(a_i+\eta L_i)/(L_i+\eta a_i).
\]
高层专题 (9) 的第二项可改用 \(g=f/\kappa^I\)，原素与外素处的驯除子和重数相同，在新增的圆分值素处使用 \(g\) 本身。设 \(q\mid R_i,\ l=v_p(q-1),\ d=p^{\max(0,b-l)},\ s=p^{\min(b,l)-1}\)。固定 \(K\) 的一个指定素，因 \(Y_{i,b}\) 约化为 \(\eta\)，\(K_b\) 所有上素的读数乘积为 \(\eta^{s(q^d-1)/p^b}\)。其指数模 \(p^b\) 等于 \(\log_p(q)/p\)：\(sd=p^{b-1},\ v_p(q^d-1)=\max(b,l)\)，将 \(q^d-1\) 换成 \(\log_p(q^d)\) 时指数误差被 \(p^b\) 整除。另两个顶点的坐标比在该素互逆，标记 \(d'=\pm1\) 相反，专题 (8) 给出的两个符号恰好相消。把三条互反恒等式相乘，并计入指定实素以上的两颗 \(K\) 素，得到原支撑的精确总因子
\[
 \prod_{\text{all original places}}\prod_{i=1}^3
       (Y_{i,b},g)_{p^b}
   =\eta^{\,2\log_p(V)/p}.                                          \tag{H56}
\]
指数按模 \(p^b\) 解释。即便原素没有在 \(K_b\) 全分裂，等式仍成立。由 (H49)，\(b_* =v_p(V-1)\ge3\)，又三份 \(R_i>1\)，故 \(b_*\) 有限。对**每一个**假想原点，取同一层 \(b=b_*\)，(H56) 在计入全部原重数后恰有阶 \(p\)；对 \(2\le b<b_*\) 则为一。因此在 \(b_*\) 层，实际外部理想、野处和新增圆分值素的贡献相乘必须给出相反的非平凡值；这三部分如何分担尚未确定。[逐素公式 (6)–(10) 与新增支撑](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#higher-layer-ratio)

作一项对照，常数单位 \(\eta\) 在 \(\mathfrak n\) 上按原重数的符号总积为 \(\eta^{2\log_p(\epsilon N)/p}\)。对 \(q\mid N\)，它在 \(K\) 的剩余次数 \(f_q\) 为一或二；将前述对数计算用于 \(q^{f_q}\)，再计入指定实素以上的 \(2/f_q\) 颗底素即得。此式仍未决定三个 \(Y_{i,b}\) 在 \(\mathfrak n\) 的总积。

**可以消去野项的层。** 在外部分支专题 (1) 的整数幂假设下，对 \(j\ge1\) 有
\[
 g\in K_\pi^{\times p^{j+1}},\qquad
          (Y_{i,b},g)_{\lambda_b,p^b}=1\quad(2\le b\le j+1).         \tag{H57}
\]
特别是 \(b=2\) 时，两种情形的野项均无条件为一。第一情形中，权一定理给 \(h=U^{p-3}\) 在当地为 \(p^{j+1}\) 次幂，且 \(v_p(k)\ge3(j+3)\)。在 \(v_p(p)=1\) 的归一化下，\(g/(-h)=1-k/(\kappa h)\) 与一之差的深度大于 \(j+1+1/(p-1)\)。第二情形中，\(w\equiv\pm V/|ab|\bmod p^{j+3}\)，其中 \(V\equiv1\bmod p^{j+2}\)，且 \(a,b\) 为当地 \(p^{j+2}\) 次幂，故 \(k=w^3\) 是当地 \(p^{j+1}\) 次幂。又 \(v_p(h)\ge(p-3)(j+2)-1\)，\(g/k=1-\kappa h/k\) 也有足够深度。用局部对数及指数即在升到 \(K_b\) 之前取得所需根。对单边，\(b=2\) 时本边原贡献为 \(\zeta^{2(R_i-1)/p^2}\)；若为第二情形且 \(v_p(a_{\rm wild})=3\)，既有权一式 (9) 保证两条非野边各自非平凡，而三边总积在此层依 (H56) 为一。[整商同余与整数输入](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#fourth-digit-of-the-whole-quotient) · [两条侧边的非零数字 (9)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

(H56) 的其余素位也有一个可以直接求值的元素。令 \(C_b=\prod_iY_{i,b},\ \kappa_\eta=2-\eta-\eta^{-1},\ f_b=k-\kappa_\eta h\)。则
\[
 C_b=M_\eta\!\left(-\frac{\kappa_\eta V}{U^2 f_b}\right).
                                                                    \tag{H58}
\]
事实上令 \(P(X)=\prod_i(a_i+XL_i),\ Q(X)=\prod_i(L_i+Xa_i)\)。用 \(S=\sum a_i\) 展开可得
\[
 P-XQ=(1+X)(1-X)^3\prod_i a_i,\qquad
 XP-Q=(X^2-1)\bigl(XS^3+(X-1)^2\prod_i L_i\bigr).
\]
在 \(X=\eta\) 相除，代入 \(\prod_i a_i=-UV,\ S^3=U^3k,\ \prod_iL_i=U^3h\)，再用对合 \(M_\eta\) 即得。因 \(0<h/k<1/4\)，且 \(\kappa_\eta\) 各共轭在 \((0,4)\) 中，故 \(f_b\ne0\)。在 \(p\) 外，\(1+\eta,1-\eta\) 均为单位。于 \(N\) 的任一上素，第一式使 \(P(\eta)-\eta Q(\eta)\) 为单位，包括该素也整除新增圆分值的情形。在 \(q^a\Vert N\) 的指定素，\(f_b\equiv(\kappa-\kappa_\eta)h\bmod\mathfrak q^a\)，其中 \(\kappa-\kappa_\eta\) 是单位，因为两单位根在剩余域的阶不同。于是 (H58) 把实际外素处的三边乘积写成只用 \(\delta V/U^{p-1}\) 和两个圆分标记的表达式。差为单位之后仍须计算其幂剩余符号。[整数与多项式复算](verify_moving_root_obstructions.py)

在外部理想上，\(\delta V/U^{p-1}=\lambda/z\equiv\kappa\lambda=J\)，即 (H34) 的互补多项式参数；因此 (H58) 无须选择坐标三次式的三个根的次序。反过来，设 \(\mathfrak P\) 是 \(pUVw\) 外的一颗新增素，令 \(n=|v_{\mathfrak P}(C_b)|>0\)，\(s=\operatorname{sgn}v_{\mathfrak P}(C_b)\)。由 \(C_b=M_\eta(X)\) 得 \(X\equiv\eta^s\bmod\mathfrak P^n\)，因为 \(\eta-\eta^{-1}\) 在此为单位；若 \(X\) 有极点，\(C_b\) 本为单位。于是
\[
 g\equiv \frac{(\kappa_\eta-\kappa)h-\eta^{-s}\kappa_\eta V/U^2}
                    {\kappa^I}\pmod{\mathfrak P^n}.                 \tag{H59}
\]
当 \(g\) 是当地单位，这个剩余值决定该处的驯符号。交素的两个角分量见专题 (11)–(12)，野素及充分高层的总积见下节。[交素处的单位](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#overlap-angular-components)

<a id="wild-and-new-prime-support"></a>

## 14. 三条原边在每个充分高的层上都要出现什么素数

设 \(p\ge37\)，固定第一或第二情形的同一个假想本原整数点。沿用 §13 的 \(K_b,\eta_b,\kappa,g,N,V\) 以及三份两两互素的整数 \(R_i>1\)。记 \(J_i=1\) 当且仅当 \(i\) 是第二情形的野坐标，否则为零。令 \(x_i=-a_i/L_i=A_i/B_i\) 为既约分数，\(T_{i,b}=\Phi_{p^b}(A_i,B_i)\)，其中 \(\Phi\) 表示齐次圆分多项式。在 \(K_b\) 置 \(W_{i,b}=\eta_b^{J_i}Y_{i,b}\)。所有符号均采用 §13 的算术 Frobenius 约定。

**野素和外商的交素。** 对每条边、每个 \(b\ge2\)，
\[
 (W_{i,b},g)_{\lambda_b,p^b}=1.                                     \tag{H60}
\]
局部计算用 \(1+p\mathcal O_{K_{b,\lambda_b}}\) 与 \(1+p\mathcal O_{K_{1,\lambda_1}}\) 这两个群的正交性。去掉扭转后，三条原边在野处的乘积在第一情形为一，在第二情形为 \(\eta_b^{2\log_p(VN)/p}\)。故连同 (H56)，第二情形在 \(B=v_p(V-1)\) 的合积只可能在 \(B=2v_p(a_{\rm wild})\) 且满足专题 (10) 下方的指定位数时抵消。外商与 \(T_{i,b}\) 相交时，(11)–(12) 已用 \(N,T_{i,b}\) 各自去掉该素幂后的单位求出角分量。[野处逐层计算及抵消条件](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#wild-symbol-at-every-layer) · [交素的角分量](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#overlap-angular-components)

**每条原序列上的素数。** 另令
\[
 G=1-\kappa\,\frac{\prod_j L_j}{S^3}=1-\kappa h/k .
                                                                        \tag{H61}
\]
取 \(D\) 为专题 (14) 的周期。对每个 \(F_0'\in\{g,G\}\)、每条原边 \(i\)、每个 \(r\bmod D\)，均有依赖于该点的可计算整数 \(d_{i,r}(F_0')\ge0\)。对每个充分大的 \(b\equiv r\bmod D\)，所有 \(\ell\mid T_{i,b}\)、\(\ell\nmid pUVwN\) 上的局部符号 \((W_{i,b},F_0')_{p^b}\) 按其实际素位相乘，所得阶恰为
\[
 p^{\,b-d_{i,r}(F_0')}.                                                \tag{H62}
\]
特别地，至少一颗这样的 \(\ell\) 满足 \(\operatorname{ord}_\ell(x_i)=p^b\)，且在 \(\eta_b\equiv x_i\bmod\ell\) 的上素，其单位 \(F_0'\) 的幂剩余符号有阶至少 \(p^{b-d_{i,r}(F_0')}\)。在此素令 \(m_\ell=v_\ell(T_{i,b})\)，写 \(\overline{F_0'}=\gamma^{e_\ell}\)，\(\gamma\) 是 \(\mathbf F_\ell^\times\) 的生成元。可选择 \(\ell\) 使 \(v_p(m_\ell)+v_p(e_\ell)\le d_{i,r}(F_0')\)。因为零、极两素贡献相等，乘积中的这对素给出剩余符号的 \(\pm2m_\ell\) 次幂。每条边在不同层的这些素彼此不同。两种第二输入分别选素。

证明的非消失步骤如下。将原层投影到低 \(H\) 层，其中 \(p^H\) 消去 \(x_i\bmod q\) 在所有 \(q\mid N\) 的 \(p\) 部分。在固定周期类上，外商的指数是 \(N\) 支撑的代数数之 \(p\) 进对数的代数线性组合，系数由 Coleman 迹式 (17) 给出。每边的原余因子还贡献 \(2\log_p(R_iV^{J_i})/p\)。切换到 \(G\) 时，\(\ell\mid w,\ \ell\ne p\) 上 \(x_i\equiv1\)，故新项为 \(-3J_i(p-1)\log_p(w)/p\)；野处将 \(W\) 范数投影到任一固定层后最终是相应次幂。三份 \(R_i\) 与 \(Nw\) 均互素，原素上取赋值证得相应对数的有理线性无关性，Brumer 定理将其提升为代数线性无关性。这给出每条边指数的非零极限，实际符号的阶由该极限的首个非零位确定。三条极限在商去 \(Nw\) 支撑的对数张成空间后仍线性无关，因为原支撑上的系数矩阵除去 \(2/p\) 为 \(I+(J_i)_i(1,1,1)\)，行列式为 \(1+\sum J_i\)。起算层依赖于所给整数点。[原 \(T_{i,b}\) 的逐层定理与 (16)–(18)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#outer-logarithms-and-original-prime-towers) · [归一化参数的各处贡献](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#normalized-parameter-at-new-primes) · [外商三边积的互逆配对判据](OUTER_QUOTIENT_IDEAL.md#outer-prime-inverse-pairs)

<a id="new-prime-local-conditions"></a>

**固定一层时，三个线性根与最大阶相容。** 固定任一 \(b\ge2\) 及任一实际允许的标记 \((\delta_i,\delta_j,\delta_k)\)，即全为一或恰有一个为 \(p\)。在 (H62) 的新增素上取 \(\eta=\bar x_i,\ u=a_j/L_i,\ 1-u=a_k/L_i\)。费马方程和三个根给出
\[
 u^p+(1-u)^p=\eta^p,\qquad
 A=(\delta_j/\delta_i)(1-u-\eta),\quad
 B=(\delta_k/\delta_i)(u-\eta)\quad\in(\mathbf F_\ell^\times)^p .
                                                                        \tag{H63}
\]
在此
\[
 G_\eta=1-\kappa\,\frac{(u-\eta)(1-u-\eta)}{(1-\eta)^3}.
\]
对上述每个 \(b\) 和每种标记，都有无穷多有理素数 \(\ell\) 及其上的 \((\eta,u)\) 满足 (H63)，其中 \(\eta\) 有阶 \(p^b\)，而 \(G_\eta^{(\ell-1)/p^b}\) **恰有阶 \(p^b\)**。

取特征零中的本原 \(\eta=\eta_b,\ \zeta=\eta^{p^{b-1}}\)，并令 \(u\) 为 \(X^p+(1-X)^p-\eta^p\) 的任一根。写 \(\nu(1-\eta)=1,\ e=\nu(p)=(p-1)p^{b-1}\)。常数项赋值 \(p\)，次数 \(1,\ldots,p-1\) 的系数赋值均为 \(e\)。一段牛顿多边形给出 \(\nu(u)=(p-e)/(p-1)\)，约分后的分母为 \(p-1\)。扩张 \(K_b(u)/K_b\) 因而有次数 \(p-1\) 且在野处全分歧。在其整值赋值 \(v=(p-1)\nu\) 下，
\[
 v(u-\eta)=v(1-u-\eta)=p-e,\qquad
 v(A),v(B)\in p\mathbf Z,\qquad v(G_\eta)=3-p .                       \tag{H64}
\]
最后一个等式来自 \(v(\kappa)=2e,\ v(1-\eta)=p-1\)，且 \(3-p<0\)。所以 \([G_\eta]\) 在 \(K_b(u)^\times/K_b(u)^{\times p}\) 中独立于 \([A],[B]\) 的张成空间。由 Kummer 对应，在 \(M=K_b(u)(A^{1/p},B^{1/p})\) 中 \(G_\eta\) 仍无 \(p\) 次根。因 \(\mu_{p^b}\subset M\)，有
\[
 [M(G_\eta^{1/p^b}):M]=p^b.                                           \tag{H65}
\]
在这个循环扩张中选生成元 Frobenius。切博塔廖夫定理给出正密度的 \(M\) 的素理想，删去有限个坏素和绝对剩余次数大于一的零密度集合，便可在 \(\mathbf F_\ell\) 中同时约化 \(\eta,u,A^{1/p},B^{1/p}\)。取 \(L_i=1/\delta_i\) 并把三坐标取成 \(L_i(-\eta,u,1-u)\)，则三个 \(\delta_sL_s\) 分别为 \(1,A,B\)。生成元 Frobenius 恰给 \(G_\eta\) 的最大阶剩余符号。这里 \(\ell,u,\eta\) 可随层改变；(H62) 固定同一组有理数 \(a_i/L_i\) 后要求每层都有见证。因此，若要用这条路线取得矛盾，须再用同一有理点在多层之间的约束或一个独立下降步骤。[切博塔廖夫定理，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf) · [有限域复算](verify_moving_root_obstructions.py)

<a id="one-point-across-layers"></a>

**同一整点的跨层比较。** 固定上述整点，取 \(C\ge0\) 为固定整数，令 \(D_{j,n}=|A_j^{p^n}-B_j^{p^n}|\)，含第 \(j\) 边至第 \(n\) 层的全部圆分值。以 \(h(x)=\log\max(|A|,|B|)\) 表示既约分数的高度。设 \(j,k\ne i,\ j\ne k\)。则
\[
 \log\gcd\bigl(|T_{i,b}|,D_{j,b+C}D_{k,b+C}\bigr)=o(p^b),\qquad
 \log |T_{i,b}|=(1-1/p)p^b h(x_i)+o(1).                              \tag{H66}
\]
事实上，每份 \(R_s>1\) 含有一颗素数，其在 \(x_s\) 上赋值为正，在另外两个坐标比上赋值为零，故三比值乘法独立。将 Corvaja–Zannier 命题 2 用于 \(x_i^{p^b},x_j^{p^{b+C}}\)，它们在任何一维代数子群之外。在共同素因子处两个分母都是单位。该命题的局部和给出两个整数差的对数公因子上界，对 \(k\) 再用一次即得。第二式由齐次圆分和直接展开，因 \(|A_i|\ne |B_i|\)。这里取两边赋值的较小者，起算层没有有效估计。因此只要在无穷多层上推出该公因子的对数 \(\ge c p^b\)（某个固定 \(c>0\)），便得到矛盾。完整整数整除能否推出这一**下界**仍未解决。[跨边证明及重数](OUTER_QUOTIENT_IDEAL.md#cross-edge-common-divisors) · [Corvaja–Zannier 原文，命题 2](https://arxiv.org/pdf/math/0311030#page=7)

同一边内有一个精确的比较。若 \(\ell\mid T_{i,b},\ \ell\ne p,\ m=v_\ell(T_{i,b})\)，则对任意 \(c>b\) 有
\[
 \Phi_{p^c}(x_i,1)\equiv p\bmod\ell^m,\qquad
 v_\ell\bigl(\Phi_{p^c}(x_i,1)-p\bigr)=m .                           \tag{H67}
\]
因为 \(v_\ell(x_i^{p^b}-1)=m\)，升到 \(x_i^{p^{c-1}}\) 不改变该赋值。设后者为 \(1+y\)，则 \(\sum_{r=0}^{p-1}(1+y)^r=p+\binom p2 y+O(y^2)\)，且 \(\ell\equiv1\bmod p^b\) 使 \(\binom p2\) 为单位。又 \(p^b\mid\varphi(p^c)\)，还原齐次值时的分母幂为 \(p^b\) 次幂。因此在此素，所有后层**同一边**整数 \(T_{i,c}\) 的 \(p^b\) 次幂剩余符号均等于有理数 \(p\) 的符号。这解释了只把若干后层值当作不同测试元时损失了什么信息。

逐素比较另外两边时，(H63) 的数域模型还可让两者永远避开所选的 \(\ell\)。在 \(L_i=1\) 的尺度下，两比值 \(x_j,x_k\) 到 \(K_b\) 的范数都是 \((1-\eta^p)/(1-\eta)^p\)。这个实圆分数的共轭同时有正值和负值，故两比值都不是平方。可取在两平方类上同时非平凡的 Frobenius，并保留各标记和 \(g,G\) 的最大阶。所得模型的两比值在 \(\mathbf F_\ell^\times\) 都有偶数阶，故另两条边在**任何** \(p\) 幂层都不会于该素取零。所选边还可精确指定 \(\ell\) 的重数，选择一时整个有理素的贡献仍有满阶。另一方面，在实际整数点上，带全部重数的固定非零整数边权组合在各充分高层有 \(p^{b-O(1)}\) 阶，跨固定多个层的边权只要在至少一条边上的总和非零，投影到同层后仍有此增长。它给出与 (H66) 的公因子下界互补的另一条反证途径。[同一素避开其余两条完整塔](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#one-edge-without-collisions) · [全部标记及驯符号](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#maximal-symbols-on-one-layer) · [边权与周期差](OUTER_QUOTIENT_IDEAL.md#three-independent-new-supports) · [有限局部条件的整数拼接](OUTER_QUOTIENT_IDEAL.md#finite-marked-local-data)

例如 \(p=37,\ b=2,\ \ell=260111\)，在 \(\mathbf F_\ell\) 取 \(\eta=129792,\ u=73424\)。将三坐标按 \(S=1\) 归一后得到 \(107684,77475,74953\)。三个线性差 \(1-a_s\) 的 \(37\) 次根为 \(671,16509,1349\)。此时 \(G=6031,\ G^{190}=213464,\ 213464^{37}=202612\ne1\)，所得剩余符号的阶恰为 \(1369\)。专题另附含四种标记的 \(p=5\) 检验及模 \(\ell^2\) 的提升。[数值与提升](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#maximal-symbols-on-one-layer)

**实际整数上的二次互反。** 在每条原边去掉 \(p\) 部分，写 \(M_{i,b}=|T_{i,b}|/p^{1-J_i}\)。对任一 \(j\ne i\)，两种情形均有
\[
 \left(\frac{\delta_jR_j}{M_{i,b}}\right)=1\qquad(b\ge2).              \tag{H68}
\]
这里 \(x_j\) 的有理平方类就是 \(\delta_jR_j\)。专题 (22) 用二次互反从 \(R_j\) 的素上求出这个 Jacobi 符号，再用已有的 \(4\mid S\) 定理得到 (H68)。若将另外两条比值在每颗 \(\ell\mid M_{i,b}\) 的两个 Legendre 符号记录为二进向量，则三种非零向量在奇重数素中出现的次数同奇偶。该等式约束同一整点所选整批素数。[全部边的二次读数](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#quadratic-parity-across-original-edges) · [已有的二进下降](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

这个正号也容许某颗局部素同时避开另外两条完整塔。沿用上述 \(F=K_b(u)\) 以及含全部标记根的奇次 \(p\) 扩张 \(E/F\)。因为 \([F:K_b]=p-1\) 为偶数，\(x_s\) 与 \(-x_s\) 到 \(K_b\) 有同一异号范数，\(s=j,k\)。故二者的平方类均在 \(E(\sqrt{-1})\) 中保持非零。在这个底域同时添入 \(x_j,x_k\) 的四次根。先选在两个平方根上均非平凡的自同构并提升到四次根域，再取其平方。所得自同构固定两个平方根，而在两件四次根上均乘 \(-1\)。把它与五个 \(p\) 剩余符号的生成元条件合并，因二次幂扩张与奇次 \(p\) 扩张线性无交，仍有正密度素理想，且可取绝对剩余次数一。因而在这些素，另外两条比值均为平方且均非四次幂，仍有偶数阶；所选边的 \(g,G\) 仍可有满阶。对四次根的这个补充说明 (H68) 在单素上逐一成立也与高阶相容。[五个剩余值与两个平方类](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#one-edge-without-collisions)

<a id="complete-roots-and-higher-errors"></a>

## 15. 三份完整根、固定幂式和逐素变化的指数

固定素数 \(p\ge37\) 及第一或第二情形的同一个假想本原整数点。沿用 (H66) 的 \(x_i=-a_i/L_i=A_i/B_i>0\)、\(T_{i,b}=\Phi_{p^b}(A_i,B_i)>0\)，分子分母互素。写 \(E_r=\sum_s a_s^{p^r}\)。三份完整余因子 \(R_s\) 各有一颗独占有理素。在这三处取赋值，再用 \(|L_s|\) 两两互素且至多一个等于一，可得五数
\[
 a_1/a_3,\quad a_2/a_3,\quad x_1,\quad x_2,\quad x_3
 \quad\text{乘法独立}.                                                   \tag{H69}
\]
事实上写关系为 \(\prod a_s^{c_s}x_s^{e_s}=1,\ \sum c_s=0\)。独占素给出 \(e_s=-c_s\)，继而 \(\prod L_s^{c_s}=\pm1\)，即各 \(c_s=0\)。真正的费马等式给 \(E_1=0\) 和 \(E_r<0\ (r\ge2)\)。令 \(D_{s,r}=L_s^{p^r}-a_j^{p^r}-a_k^{p^r}\)，其中 \(\{s,j,k\}=\{1,2,3\}\)，则对固定整数 \(C\ge0\)，有
\[
 \log\gcd\!\left(T_{i,b},
   \prod_{r=2}^{b+C}|E_r|\prod_{s=1}^3\prod_{r=1}^{b+C}|D_{s,r}|\right)
 =o(p^b).                                                               \tag{H70}
\]
对实际外商 \(g,G\)，并入各层非零 \(\operatorname{num}N_{K^+/\mathbf Q}(\alpha^{p^r}-1)\) 的绝对值也保持此界。这里及下文均按整数重数计算。由专题 (24)、(28) 及 \(\gcd(M,uv)\mid\gcd(M,u)\gcd(M,v)\) 得证。[误差与范数的证明](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#higher-fermat-errors-at-the-original-primes) · [任意五元 Laurent 多项式的精确式](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#fixed-laurent-tests-on-the-five-invariants)

仅假定三条 \(\delta_i L_i=t_i^p\)、\(t_i\mid a_i\) 及根与余因子互素，两种标记均有本原整数模型，三个根的绝对值都大于一。这些模型的 \(T_{i,b}\) 仍满足 (H66) 的小公因子界。第一情形 \(p=37\) 时，根 \((214148,46188637761,51553901753)\) 甚至满足 (H3) 的全部实数界，但三个余因子分别含 \(5,19,21871\)，在三处 \(E_1\) 分别为 \(2,4,6613\) 模该素。此例违反更精细的 (H29)。允许一根为一时，两种情形还有无限多个本原模型。[三根均非单位的构造](OUTER_QUOTIENT_IDEAL.md#integer-models-with-three-nonunit-roots) · [满足 (H3) 实界的证书](OUTER_QUOTIENT_IDEAL.md#integer-model-inside-h3) · [单位根差的无限族](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#unit-gap-integer-models)

<a id="rational-input-power-tests"></a>

### 15.1 所有固定有理输入的重数公式

任选有限多个非零有理输入，包括所选 \(x_i\)，也可加入原坐标、根和完整余因子。取包含其分子分母所有素因子的有限集 \(\mathcal S\)。设 \(s=\gcd_{q\in\mathcal S}|v_q(x_i)|=p^\sigma k,\ (k,p)=1\)，写 \(x_i=\gamma^s\)。正 \(\mathcal S\)-单位群是自由阿贝尔群，\(\gamma\) 的赋值向量本原，可延拓成整基 \(\boldsymbol\beta=(\gamma,\beta_2,\ldots,\beta_t)\)。将每个输入写成带符号的基单项式，再代入所选的固定有理函数。因 \(p\) 为奇素数，各输入同时升至 \(p^r\) 次幂时符号不变。要求原表示的分母代入后不恒为零。设代入并约去公因子后所得 \(F\in\mathbf Q(Z,Y_2,\ldots,Y_t)^\times\) 有定义且非零。若原式约分前在某层无定义，略去该层。独立正基的不同单项式取互异正实值，按大小比较主项可知任一非零分子或分母只有有限个零值。

设 \(\gamma=A/B\) 为正的既约分数。齐次圆分分解给出
\[
 T_{i,b}=\prod_{d\mid k}T_d,\qquad T_d=\Phi_{d p^{b+\sigma}}(A,B),
 \qquad \frac{\log T_d}{\log T_{i,b}}\longrightarrow\frac{\varphi(d)}k .
                                                                         \tag{H71}
\]
最后一步由 Möbius 展开及 \(A\ne B\) 得 \(\log T_d=\varphi(dp^{b+\sigma})\log\max(A,B)+o(1)\)。在有理函数域中令 \(h_{d,j}=\operatorname{ord}_{\Phi_{dp^j}(Z)}F\)，极点的阶取负号。记 \(u_+=\max(0,u)\)。对固定整数 \(C\ge0,m\ge1\)，有
\[
 \begin{split}
 k_d&=(C-\sigma+1)_+h_{d,0}+
       \sum_{j\ge\max(1,\sigma-C)} h_{d,j},\\
 \lim_{b\to\infty}
 \frac{\log\gcd\!\left(T_{i,b}^{\,m},
    \left|\operatorname{num}\prod_{1\le r\le b+C}^{*}
                 F(\boldsymbol\beta^{p^r})\right|\right)}{\log T_{i,b}}
 &=\sum_{d\mid k}\frac{\varphi(d)}k\min\{m,(k_d)_+\}.
 \end{split}                                                             \tag{H72}
\]
星号略去零值及极点，\(\operatorname{num}\) 在整份乘积约分后取分子。所有系数与输入对该点固定，不能依赖素因子、层或 \(r\)。

**证明。** 在 \(T_{i,b}\) 上，\(p\) 的重数至多为一，此外任一固定素只出现于有限层。充分高层时，若 \(\ell^e\Vert T_d,\ \ell\ne p\)，则 \(\ell\nmid kAB\)，且 \(\gamma\bmod\ell\) 恰有阶 \(d p^{b+\sigma}\)。故不同 \(d\) 的温和支撑互不相交。在 \(r\le b+C\) 处，\(\gamma^{p^r}\) 恰有阶 \(dp^j,\ j=\max(0,b+\sigma-r)\)。提升赋值引理给 \(v_\ell(\Phi_{dp^j}(\gamma^{p^r}))=e\)：两端乘法阶的比只有 \(p\) 的幂，\(\ell\) 不整除它。任一固定的其他圆分因子在该点均为单位，只需避开其指标的有限素支撑。于是剥出 \(F\) 的有限多个 \(\Phi_{dp^j}\) 因子后，它们对整份乘积在 \(\ell\) 处恰贡献 \(ek_d\)。被略去的有限层对充分大 \(b\) 无贡献。

剩余分子分母分别清除 Laurent 单项式。对固定偏移 \(r-b\)，取 \(n=p^{\min(r,b+\sigma)}\)，在 \(\boldsymbol\beta^n\) 处检验剩余多项式与 \(\Phi_{dp^{b+\sigma}/n}(Z)\)（下标意为 \(d(p^{b+\sigma}/n)\)）。当 \(r>b+\sigma\) 时还要在剩余多项式所有变量中代入 \(p^{r-b-\sigma}\) 次幂。两多项式互素：固定一个测试多项式的本原单位根零点，对应的第一坐标升幂后仍为被剥出指标的本原根，而其余变量升幂的代入是单射。测试多项式的常数项非零。常数剩余项在避开有限素后直接为单位。Levin 的多元公因子定理给出每一固定偏移的截断对数公重数 \(o(p^b)\)，其例外是有限个真子群的平移，每个平移至多容纳一个基的幂点。固定素集外，清除单项式不改变赋值。对较早的 \(r\le b-K\)，全部剩余分子分母的高度和为 \(O(p^{b-K})\)。在每个 \(\ell^e\Vert T_d\) 处，将总赋值截到 \([0,me]\)，误差至多是各项绝对误差截到 \(me\) 后之和；截到 \(me\) 的公重数至多为截到 \(e\) 的 \(m\) 倍。先令 \(b\to\infty\)，再令 \(K\to\infty\)，总误差为 \(o(p^b)\)。合并 (H71) 得 (H72)。[Levin 的定理](https://doi.org/10.1007/s00222-018-0831-z) · [Xiao 定理 1.1 的陈述](https://arxiv.org/pdf/2110.01751#page=1)

例如取 \(p=5,\ x_i=2^{10},\ C=m=1\)，作为公式自身的有理输入检验。\(F=(Z-1)^2/(Z+1)\) 在 \(d=1,2\) 上分别给 \(k_d=2,-1\)，故比例为 \(1/2\)。换为 \(F=\Phi_5(Z)/(Z-1)\) 时，\(d=1\) 上相邻层的零、极点相消，比例为零。

<a id="distinct-primes-in-a-window"></a>

### 15.2 同一整点上必须同时出现的不同素

任取固定整数 \(J\ge0,\ M\ge1\)。对 \(0\le s\le J\) 及每条边 \(i\)，令 \(P_i\) 为另两边直至第 \(b+J\) 层的所有 \(T_{j,c}\) 的乘积，再乘入 (H70) 中直至该层的各非零误差及两个范数序列的分子绝对值。对每个充分大 \(b\)，在 \(T=T_{i,b+s}\) 的素中有
\[
 \sum_{\ell:\, v_\ell(T)>M v_\ell(P_i)}
          v_\ell(T)\log\ell=\log T-o(p^b).                              \tag{H73}
\]
因为 (H66)、(H70) 给 \(\log\gcd(T,P_i)=o(p^b)\)，不满足严格不等式的素所贡献的对数至多为 \(M\log\gcd(T,P_i)\)。去掉可能的野素仍有正贡献。每个位置可以各取一颗，\(3(J+1)\) 颗素必互异。同一边不同层的温和素剩余阶不同；不同边若共用一颗入选素，它的两个重数将各自严格大于对方。以这些素的赋值为行、窗口内各值为列，所得矩阵以所选重数为对角元，按行严格对角占优。因此任意固定宽度的充分高窗口中，全部 \(3(J+1)\) 个整数乘法独立。此论证容许某颗入选素也以较小重数整除另一边。(H62) 的高阶符号见证是否可选在 (H73) 的这批素中仍需证明。

另有逐素变化的指数下界。任取相位 \(b\equiv a\bmod D\)，其中 \(a\ge2,D\ge1\) 固定。在其中存在无穷多 \(b\)，对所有 \(0\le s\le J\) 和所有温和 \(\ell\mid T_{i,b+s}\) 同时有
\[
             (\ell-1)/p^{b+s}\ \ge c_{p,a,D,J}\log b.                  \tag{H74}
\]
给定整数 \(B_0\ge1\)，令 \(N=1+B_0p^{a+J}\)，取 \(b=a+D\,\mathrm{lcm}(1,\ldots,N)\)。对 \(1\le k_0\le B_0\) 任选 \(q\mid 1+k_0p^{a+s}\) 为素数。因 \(\operatorname{ord}_q p\mid b-a\)，该 \(q\) 为 \(1+k_0p^{b+s}\) 的真因子。故每颗候选素的指数都大于 \(B_0\)。又 \(\log\mathrm{lcm}(1,\ldots,N)=O(N)\)：把 \(N\) 向上取到二的幂，利用 \(\mathrm{lcm}(1,\ldots,2n)\mid\binom{2n}n\mathrm{lcm}(1,\ldots,n)\) 逐次减半即得。故 \(\log b=O_{p,a,D,J}(B_0)\)。该列无界，得到 (H74)。此结论也适用于 (H62) 的实际见证。余下的共同问题是利用原点的 \(E_1=0\) 控制这些实际素在 \(K_b\) 上带原重数的 \(G\) 剩余符号乘积；其指数随 \(\ell\) 变化，(H72) 的固定有理函数公式并未给出所需的上界。

对 (H73)，若一个整数系数乘法关系只涉及三条原塔、最高层为 \(b\)、全部系数绝对值至多为固定的 \(M\)，取最高层中非零系数的位置。其入选素在同边较低层的赋值为零，另两边贡献的绝对值之和至多为 \(M v_\ell(P_i)\)，不足以抵消。故对每个系数界 \(M\)，末层充分高时，任意跨度都无这种关系。

(H74) 还可在所取子列上使左端除以 \(\log b\) 一致趋于无穷。把上述周期换为 \(L_N=\mathrm{lcm}_{q\le N,\ q\ {\rm prime}}(q-1)\)。它仍是每个所需 \(\operatorname{ord}_q p\) 的倍数，而且 \(\log L_N=o(N)\)。证明如下。所有 \(r^e\mid L_N,\ e\ge2\) 对素幂对数和的贡献至多为 \(O(\sqrt N\log N)\)。对固定 \(K\)，素数 \(r\le N/K\) 的一次项为 \(O(N/K)\)。对于 \(r>N/K\)，存在 \(k_0\le K\) 使 \(k_0r+1\le N\) 为素。对每个固定 \(k_0\)，这类 \(r\) 在素数中相对密度为零：任取一组不整除 \(k_0\) 的不同小奇素 \(t\)，每个模 \(t\) 排除一个非零类，仅有有限个例外。固定模数的算术级数素数定理给出相对上密度至多 \(\prod_t(1-1/(t-1))\)，扩大素集即趋于零。因此大素的一次项是 \(o_K(N)\)，再令 \(K\to\infty\) 即得。\(L_N\) 无界，取 \(b=a+D L_N\) 得所述子列。[Montgomery–Vaughan，固定模数的素数定理，§11.1](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=1)

<a id="fixed-field-artin-test"></a>

### 15.3 在一个固定的数域中定位高阶见证

固定边 \(i\) 和相位 \(r\bmod D\)。取 \(d=d_{i,r}(G)\) 如 (H62)，\(h=d+1\)，\(F=K_h,\ L=F(\sqrt[p^h]{G})\)，并兼容选取 \(\zeta_{p^h}=\eta_b^{p^{b-h}}\)。当 \(b\ge h\) 时令
\[
 \alpha_b=A_i^{p^{b-h}}-\zeta_{p^h}B_i^{p^{b-h}},\quad
 N_{F/\mathbf Q}(\alpha_b)=T_{i,b},\quad
 \operatorname{ord}\operatorname{Art}_{L/F}(\mathfrak a_b)=p
 \quad(b\equiv r\bmod D,\ b\gg1).                                     \tag{H75}
\]
\(\mathfrak a_b\) 是 \((\alpha_b)\) 在去掉 \(pUVwN\) 上诸素后的整理想部分。\(L/F\) 是固定的循环 Kummer 扩张。范数等式为齐次圆分等式。对 \(\ell^e\Vert T_{i,b},\ \ell\nmid pUVwN\)，\(\ell\) 在 \(F\) 完全分裂；恰有一颗 \(\lambda\mid\ell\) 满足 \(\zeta_{p^h}\equiv x_i^{p^{b-h}}\)，从而 \(v_\lambda(\alpha_b)=e\)。该素不分歧。记 \(f_\ell\) 为其算术 Frobenius 在 \(L/F\) 中的阶。对 \(G\bmod\lambda=\gamma_\ell^{u_\ell}\)，其中 \(\gamma_\ell\) 生成 \(\mathbf F_\ell^\times\)，有 \(f_\ell=p^{\max(0,h-v_p(u_\ell))}\)，零指数按 \(v_p(0)=+\infty\) 处理。在 (H62) 于 \(\eta_b\equiv x_i\) 的素上，投影到 \(\mu_{p^h}\) 即把 \((\ell-1)/p^b\) 改为 \((\ell-1)/p^h\)。用 Kummer 特征 \(\chi_G(\tau)=\tau(\sqrt[p^h]{G})/\sqrt[p^h]{G}\)。按照 (6) 的 Hilbert 符号约定，零点处 \(v(W_{i,b})=e\)，投影后贡献 \(\chi_G(\mathrm{Frob}_\lambda)^{-e}\)。共轭极点处赋值变号，复共轭固定实元 \(G\) 而在单位根上取逆，故贡献相同。整个投影恰为 \(\chi_G(\operatorname{Art}(\mathfrak a_b))^{-2}\)。原乘积有阶 \(p^{b-d}\)，投影取 \(p^{b-h}\) 次幂后恰有阶 \(p\)；\(2\) 与 \(p\) 互素，(H75) 随之成立。[两素的同向贡献和确切阶](#wild-and-new-prime-support)

同一颗素以原重数 \(e\) 给出阶至少为 \(p^{b-d}\) 的见证，当且仅当 \(f_\ell\nmid e\)。这将 (H73) 的交叠问题化为固定域的整理想范数判据。取第 \(b\) 层、\(J=0\) 的 \(P_i\)，固定 \(M\ge1\)。保留 \(\mathfrak a_b\) 中满足 \(e>M v_\ell(P_i)\) 的素理想幂组成 \(\mathfrak u_b\)。这批素中没有上述见证，当且仅当 \(\mathfrak u_b\) 是 \(L/F\) 中某个整理想的范数：不分歧素上整理想范数的指数恰是 \(f_\ell\) 的非负倍数。此时补理想 \(\mathfrak a_b/\mathfrak u_b\) 的 Artin 元恰有阶 \(p\)，其绝对范数整除 \(\gcd(T_{i,b},P_i^M)\)，其中至少一颗素 \(\ell\equiv1\bmod p^b\) 承载非平凡读数。两种情形的未决问题因此可以在单一数域上陈述。若能从三个完整费马因子的非线性等式迫使 \(\mathfrak a_b\) 在某个充分高的同相位层落入此固定 Artin 核，即与 (H75) 直接矛盾。若只使补理想落入核，则得到两批素的交叠，尚须进一步排除其高阶读数。

**从一个有理整数公因子直接恢复带标记的理想。** 令 \(\epsilon=1\) 当 \(p\nmid A_iB_i\) 且 \(A_i\equiv B_i\bmod p\)，否则 \(\epsilon=0\)。对充分高 \(b\)，有
\[
 n=p^{b-h},\quad u_b=\alpha_b/(1-\zeta_{p^h})^\epsilon,\quad
 \mathfrak a_b=(u_b),\quad M_b=T_{i,b}/p^\epsilon,\quad
 \mathcal O_F/\mathfrak a_b\simeq\mathbf Z/M_b\mathbf Z,\qquad
 \zeta_{p^h}\longmapsto (A_i/B_i)^n\bmod M_b .                       \tag{H76}
\]
事实上 \(1-\zeta_{p^h}\) 生成唯一野素。若 \(\epsilon=1\)，则 \(A_i^n-B_i^n\) 在该素的赋值至少为 \(\varphi(p^h)>1\)，故 \(v_{1-\zeta}(\alpha_b)=1\)；其余情形为零。其他固定坏素在所有充分高层都消失。在 \((u_b)\) 的商环中，\(B_i\) 是单位且 \(\alpha_b=0\)。因 \(\gcd(B_i,M_b)=1\)，其逆可取为有理整数，故 \(\zeta_{p^h}\) 的像是有理整数的像。\(\mathcal O_F=\mathbf Z[\zeta_{p^h}]\) 给出从 \(\mathbf Z\) 的满射，商环基数为 \(M_b\)，得 (H76)。

因此，给定固定正整数 \(M\)，只需计算一个整数公因子及一个双生成元理想：
\[
 D_b=\gcd(M_b,P_i^{\,p^h M}),\qquad \mathfrak d_b=(D_b,u_b)
 \subset\mathcal O_F,\qquad N\mathfrak d_b=D_b .                      \tag{H77}
\]
对每颗标记素 \(\lambda\mid\mathfrak a_b\)，记 \(e=v_\ell(T_{i,b}),\ t=v_\ell(P_i)\)。则 \(\mathfrak a_b/\mathfrak d_b\) 在该素的指数为 \((e-p^hMt)_+\)。因 \(f_\ell\mid p^h\)，它的 Artin 元正好是所有 \(e>p^hMt\) 的原 Frobenius 的 \(e\) 次幂之积。特别地，若 \(\operatorname{Art}(\mathfrak d_b)\ne\operatorname{Art}(\mathfrak a_b)\)，便有一颗 (H62) 的带权见证同时满足 \(e>p^hMt\)。若没有这样的见证，\(\operatorname{Art}(\mathfrak d_b)=\operatorname{Art}(\mathfrak a_b)\) 恰有阶 \(p\)，而 \(\log D_b=o(p^b)\)。固定的非平凡 Artin 元可能由一颗素承担，故这个上界尚未排除后一情形。(H76)–(H77) 用原始分子分母、误差序列及固定扩张给出可检验的目标。

<a id="three-cofactor-artin-elements-at-the-fermat-power"></a>

### 15.4 三份原余因子的 Artin 元在费马指数这一层已经独立

两种情形共用以下固定域。写 \(J_i=1\) 当且仅当 \(i\) 是野坐标，否则为零。由原因子分解，\(R_s>1,\ R_s\equiv1\bmod p\)，各 \(R_s\) 两两互素。记
\[
 d_s=v_p(R_s-1)-1,\quad h_s=d_s+1,\quad h=\max(2,h_1,h_2,h_3),\qquad
 F=K_h,\quad L=F\big(R_s^{1/p^{h_s}}:1\le s\le3\big).                \tag{H78}
\]
此处的 \(h,F,L\) 按三份有理余因子选定。对任意独立选取的 \(b_i\ge h+1\)，令 \(n_i=p^{b_i-h}\)，令 \(\epsilon_i=1\) 若 \(p\nmid A_iB_i,\ A_i\equiv B_i\bmod p\)，否则令其为零。保留全部温和素，取主理想
\[
 \mathfrak b_i=\left(\frac{A_i^{n_i}-\zeta_{p^h}B_i^{n_i}}
                                 {(1-\zeta_{p^h})^{\epsilon_i}}\right).
\]
这些理想均与 \(L/F\) 的导子互素。令 \(\sigma_i=\operatorname{Art}_{L/F}(\mathfrak b_i)\)，\(\chi_s(\sigma)=\sigma(R_s^{1/p^{h_s}})/R_s^{1/p^{h_s}}\)。则
\[
 \chi_s(\sigma_i)=\zeta_p^{\,(\mathbf1_{i=s}+J_i)c_s},\qquad
 c_s=\frac{(p-1)\log_p R_s}{2p^{h_s}}\in\mathbf Z_p^\times,\qquad
 \langle\sigma_1,\sigma_2,\sigma_3\rangle
      =\operatorname{Gal}(L/F)[p]\simeq(\mathbf Z/p)^3 .               \tag{H79}
\]
因此这些带标记主理想的 Artin 元各有阶 \(p\)，且任一非零模 \(p\) 的系数组合都有非平凡 Artin 元。层数不必属于同一相位。

**证明。** 专题 (29) 在 \(b_i\ge2h\) 给出阶 \(p^h\) 的完整符号矩阵。要得到 (H79)，只须保留第 \(s\) 列至 \(p^{h_s}\)，这使 \(b_i=h+1\) 已足够。事实上在 \(\mathbf Q_p\) 中 \(R_s\) 是一个 \(p^{h_s-1}\) 次幂，由 \(v_p(\log_p R_s)=h_s\) 及 \(p\) 进指数即得。在 (13) 中取 \(j=b_i-h\ge1\)，其投影后的第一输入为 \(\eta_h^{J_i}Y_{x_i^{p^j}}(\eta_h)\)。对非野边，它与 \(-1\) 的差之 \(p\) 进赋值至少为 \(2-1/\varphi(p^h)\)；野边它与 \(1\) 的差有赋值 \(-p^j v_p(x_i)+1/\varphi(p^h)\)。两者均大于 \(1+1/(p-1)\)，故该输入在野完成是 \(p\) 次幂。Hilbert 符号的双乘法遂使野处投影到 \(p^{h_s}\) 后为一。对 \(q\mid R_s\)，\(x_i=0\bmod q\) 或有阶 \(p\)，故 \(j\ge1\) 时源项已是 (29) 的源项；这样的 \(q\) 不整除 \(T_{i,b_i}\)。在其他温和素只剩 \(\mathfrak b_i\) 的原重数。以 (29) 相同的零、极点方向计入，得到 (H79) 的第一式。三特征合起来在 \(\operatorname{Gal}(L/F)\) 上忠实。投到 \(\mu_p^3\) 后，三行的行列式为 \((1+\sum_iJ_i)\prod_s c_s\bmod p\)，两种情形中首因子分别为一、二。因此三行生成全部 \(\mu_p^3\)，而整个群的 \(p\)-扭也只能注入这一群，得证。[低层投影 (13)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#periodic-outer-symbols) · [有理余因子符号的正号及源项 (29)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#rational-cofactor-symbol-matrix)

现在三条边同时取 \(b_i=h+1\)。令 \(g_i=\gcd(|a_i|,|L_i|)\)。此时 \(n_i=p\)，原费马等式直接给出三个理想的生成元
\[
 \frac{\operatorname{sgn}(L_i)\,[a_j^p+a_k^p-
                       \zeta_{p^h}(a_j+a_k)^p]}
      {g_i^p(1-\zeta_{p^h})^{\epsilon_i}},\qquad \{i,j,k\}=\{1,2,3\}.
                                                                         \tag{H80}
\]
任意一点若能让这三件具体主理想的某个非零模 \(p\) 组合在 \(L/F\) 的 Artin 核内，即与 (H79) 矛盾。主理想落入射线类域的 Artin 核还需要同余条件；(H80) 本身只给出了主生成元。这把共同缺口定位到原始 \(p\) 次幂上，免去对一般高层误差的推测。

**同时用同一个有理数检测三条边。** 令 \(\Delta=\sum_s d_s\)，任取 \(b_i\ge2\max(2,\Delta+1)\)。专题 (30) 用 (29) 的行列式选出互异的 \(\ell_i\mid T_{i,b_i}\)，并能给它们分配三个不同的 \(R_s\) 作高阶检验。还可保留同一个由三份余因子组成的输入
\[
 Q_t=R_1 R_2^t R_3^{t^2},\qquad 1\le t\le p .                        \tag{H81}
\]
对每组三层，至少 \(p-6\) 个 \(t\) 使所选三颗素在**同一** \(Q_t\) 上、按各自 \(e_i=v_{\ell_i}(T_{i,b_i})\) 幂计入后的符号阶为 \(p^{b_i-k_i}\)，其中 \(\sum_i k_i\le\Delta\)。证明是取 (30) 展开中行列式赋值至多 \(\Delta\) 的三条带权局部行。从每行除去共同 \(p\) 因子 \(p^{k_i}\)，得非零的模 \(p\) 三元向量。与 \((1,t,t^2)\) 配对的二次以下多项式每行至多有两个根，三行共排除至多六个 \(t\bmod p\)。行列式给出所述损失和。特别是取 \(b_i=b\) 后，至少一个固定 \(t\) 在上自然密度至少 \(1-6/p\) 的层数上同时有效：在每个初始区间累计各 \(t\) 的成功次数，再对有限个 \(t\) 取上极限即可。三个 \(R_s\) 的普通整数幂都参与这个有理检验。(H81) 的 \(t\) 可依赖该点。此结论没有识别 (H73) 的重数占优素，也没有将 \(Q_t\) 的见证等同于 \(G\) 的见证。[带原重数的行列式展开 (30)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#rational-cofactor-symbol-matrix)

**三理想乘积在野素上的位置。** 令 \(D_p\subset\operatorname{Gal}(L/F)\) 为唯一野素之任一上素的分解群。上述扩张阿贝尔，\(D_p\) 因而与该选择无关。两种情形均有
\[
 D_p=\langle\sigma_1\sigma_2\sigma_3\rangle,\qquad |D_p|=p.
                                                                         \tag{H82}
\]
在 \(L^{D_p}/F\) 中野素完全分裂，三个像的任意两个线性无关，唯一一维关系由 \((1,1,1)\) 张成。此处是固定 Kummer 扩张的分解群和 Artin 像，未使用普通类群秩的假设。

为证 (H82)，在 \(\mathbf Q_p\) 置 \(\rho_s=\exp(\log_p(R_s)/p^{h_s-1})\)，其深度为一。\(\rho_s\) 在 \((1+p\mathbf Z_p)/(1+p\mathbf Z_p)^p\) 中是 \(1+p\) 的 \(\log_p(R_s)/p^{h_s}\bmod p\) 次幂。进入 \(F\) 的野完成后，三件局部 Kummer 扩张的合成只须添入 \((1+p)^{1/p}\)。这个根尚不在此完成中：用 \((1+X)^p-(1+p)\) 的 Eisenstein 性知其在 \(\mathbf Q_p\) 上次数为 \(p\)，且该扩张因不含 \(\mu_p\) 而非正规；圆分完成在 \(\mathbf Q_p\) 上阿贝尔。故 \(D_p\) 确有阶 \(p\)，在 (H79) 的三个 \(\mu_p\) 坐标上对应于 \((c_1,c_2,c_3)\) 所张的直线。将 (H79) 的三行相加，得到 \((1+\sum_iJ_i)(c_1,c_2,c_3)\)，在两种情形中都是该线的生成元。结合三行独立即得商上的唯一关系。于是对于同一层 (H80) 的三个生成元，若从原始非线性方程能证明其**乘积**对应的主理想在任一单独的 \(F(R_s^{1/p^{h_s}})/F\) 中具有平凡 Artin 元，就已与 (H82) 冲突。野素完全分裂的商域恰好看不到这个乘积，必须在保留该直线的扩张中作检验。

**三个生成元在整个 \(V\) 上的同一条二阶同余。** 令 \(S=\sum a_i,\ E_2=\sum_{i<j}a_i a_j,\ E_3=\prod a_i,\ V=\prod R_i\)，置 \(P(X)=\prod_i(X-x_i^p)\)。在所有分母与 \(V\) 互素的有理数所成的环中，有
\[
 \omega=\frac{pE_3 S}{E_2^2},\qquad
 P(X)\equiv X(X-1)^2+\omega X(X-1)\pmod {V^2}.                        \tag{H83}
\]
事实上，对 \(q^e\Vert R_s\) 有 \(v_q(a_s)=e\)，而 \(a_j,a_k,L_s,S,E_2\) 全是单位，并且 \(x_s^p\equiv0\bmod q^{2e}\)。从真正的 \(a_j^p+a_k^p=-a_s^p\) 得
\[
 x_j^p=\frac{1+(a_s/a_k)^p}{(1+a_s/a_k)^p}
       \equiv1-p\,a_s/a_k\pmod{q^{2e}},
\]
对 \(x_k^p\) 交换 \(j,k\)。因此一次修正量为 \(p a_s(1/a_j+1/a_k)\)。利用 \(S\equiv L_s,\ E_2\equiv a_ja_k\bmod q^e\)，以及 \(q^e\mid E_3\)，该量等于 \(\omega\bmod q^{2e}\)。中国剩余定理给出 (H83)。特别地，置 \(\zeta=\zeta_{p^h}\)，则
\[
 Z=\frac{P(\zeta)}{\zeta(\zeta-1)^2},\qquad
 (\zeta-1)(Z-1)\equiv\omega\pmod{V^2},\qquad
 v_{\lambda}(Z-1)=v_q(V)\quad(\lambda\mid q,\ q\mid V).               \tag{H84}
\]
同余在 \(V\) 上方诸素的局部环中理解。各 \(q\ne p\) 在 \(F\) 不分歧且 \(S,E_2\) 均为单位，故最后一式为精确等式。这同时检验三份完整余因子的原重数。另取 \(\xi=\zeta_{p^{h+1}}\) 且 \(\xi^p=\zeta\)，有
\(Z=N_{K_{h+1}/F}\big(\prod_i(\xi-x_i)/[\xi(\xi-1)^2]\big)\)。
这里的范数来自圆分塔；在 \(p\) 处，(H82) 的局部扩张含有 \((1+p)^{1/p}\)，它不在任何圆分完成中。因此该范数本身未提供所需的 \(L/F\) Artin 消失。\(q\mid V\) 处的扩张为温和扩张，第一主单位群上的 Artin 映射已经平凡；继续提高这些素上的同余精度，只能提供额外的整数整除信息。要检验 (H82) 的矛盾，仍须约束 (H80) 乘积的实际带标记素理想，或给该乘积一条在相应 Kummer 扩张内有效的全局范数关系。

在野完成中还可核实这个范数的剩余符号。记 \(J=\sum_iJ_i\)。对非野坐标，\((\zeta-x_i^p)/(\zeta-1)\) 与一的差有深度至少 \(2-1/\varphi(p^h)\)；对野坐标，\((\zeta-x_i^p)/(-x_i^p)\) 是局部 \(p\) 次幂。因此在野完成模 \(p\) 次幂有 \([Z]=[(\zeta-1)^{1-J}/\zeta]\)。沿用 (H82) 的 \(\rho_s\)，复共轭固定 \(\rho_s\) 并反转 \(\mu_p\)，且将 \(\zeta-1\) 送到 \(-(\zeta-1)/\zeta\)，故 \((\zeta-1,\rho_s)_p^2=(\zeta,\rho_s)_p\)。当地互反把 \(\rho_s\) 通过 \(\rho_s^{\varphi(p^h)}\) 的逆作用于 \(\zeta_{p^{h+1}}\)，给出 \((\zeta,\rho_s)_p=\zeta_p^{-2c_s}\)。于是
\[
 (Z,R_s)_{\lambda_p,p^{h_s}}
       =(Z,\rho_s)_{\lambda_p,p}=\zeta_p^{(1+J)c_s}.                   \tag{H85}
\]
在 \(q\mid V\) 上 (H84) 使 \(Z\) 是第一主单位，所以上述配对在那里为一。两处合起来准确重现了 (H82) 已有的非平凡字符。这项局部检验已经完成。[局部 Artin 映射与 Hilbert 符号，Milne 定理 4.4、注 4.5](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=122)

最后可用有理整数直接追踪这个共同来源。对 \(m\ge1\)，写 \(Q_m=N_{K_m/\mathbf Q}\big(P(\zeta_{p^m})/[\zeta_{p^m}(\zeta_{p^m}-1)^2]\big)=p^{-2}\prod_i\Phi_{p^{m+1}}(x_i)\)，其中右端为非齐次值。对每个 \(q^e\Vert V\)，有
\[
 v_q(Q_m-1)=e,\qquad v_q(Q_{m+1}-Q_m^p)=2e,\qquad
 \gcd\big(|\operatorname{num}(Q_{m+1}-Q_m^p)|,V^3\big)=V^2.           \tag{H86}
\]
将 (H84) 在共轭根处相乘，利用 \(1/(\zeta-1)+1/(\zeta^{-1}-1)=-1\)，即得 \(Q_m\equiv1-\varphi(p^m)\omega/2\bmod V^2\)。\(q\equiv1\bmod p,\ q>p+1\)，故首个赋值为 \(e\)。在 \(q\mid R_i\) 取 \(n=p^{m-1}\)，写 \(U_n(T)=p^{-1}\sum_{v=0}^{p-1}(1+T)^{nv}\)。二项展开给
\[
 U_{pn}(T)/U_n(T)^p=1+\frac{p(p-1)(p^2-1)n^2}{24}T^2+O(T^3).
\]
在 \(T_j=x_j^p-1,\ T_k=x_k^p-1\) 分别代入；另一因子 \(\Phi_{p^{m+1}}(x_i)\) 模 \(q^{3e}\) 为一。(H83) 的展开给 \(T_j^2+T_k^2\equiv p^2 a_i^2(a_k^{-2}+a_j^{-2})\bmod q^{3e}\)。若括号模 \(q\) 为零，则 \(-a_j/a_k\) 模 \(q\) 有阶四，而原余因子素要求其有阶 \(p\)。故二次项赋值恰为 \(2e\)，证明其余两式。这个公因子比较的是两层的有理范数与原 \(V\)，(H66) 比较的是同点不同边的大圆分值。

有限复算取 \(p=5,\ V=101\cdot151^2\cdot251=578028151\)。同一组 CRT 坐标满足 \(E_1=0\bmod V^3\)，同时 \(E_1=4\bmod13\)。在 \(m=1,\dots,5\) 的首偏差及四个相邻层差中，实际公因子分别为 \(V\) 和 \(V^2=334116543348478801\)。这个整数例检验了多颗素共用同一组坐标时 (H83)、(H86) 的重数计算；真实整数费马等式仍是全局论证的必要输入。[复算脚本](verify_moving_root_obstructions.py)

<a id="two-tame-primes-for-the-original-product"></a>

## 16. 在野素完全分裂的扩张中检验同一乘积

固定第一或第二情形的一个假想本原整数点，\(p\ge37\)，沿用 (H78)–(H80) 的 \(a_i,L_i,t_i,R_i,x_i=A_i/B_i,J_i\)。每个 \(A_i/B_i\) 取正的既约表示。对所有选定的有理素 \(v\ne p\) 置
\[
 w_v=v^{p-1},\quad k_v=v_p(w_v-1)\ge1,\quad
 c_v=\frac{(p-1)\log_p w_v}{2p^{k_v}}\in\mathbf Z_p^\times,\qquad
 a(v)c_v\equiv1\bmod p,\quad 1\le a(v)<p .
\]
选 \(m\ge2\) 不小于这些 \(k_v\)，令 \(F=\mathbf Q(\zeta_{p^m})\)。始终取同一层 \(m+1\) 的 (H80) 理想 \(\mathfrak b_i\)，只去掉野因子，记 \(\mathfrak B=\prod_i\mathfrak b_i\)。升高 \(m\) 会改变底域和理想，但三个生成元中的幂始终是原始的 \(p\)。

**同一坐标的零点与极点。** 对 \(q\mid R_s\) 及素数 \(r\mid |t_k|,\ r\ne p\)，分别在 \(F(w_v^{1/p^{k_v}})/F\) 中用 \(v=q,r\) 的标准 Kummer 特征读取 Artin 元。有
\[
 \chi_q(\mathfrak b_i)=\zeta_p^{(J_i+\mathbf1_{i=s})c_q},\qquad
 \chi_r(\mathfrak b_i)=\zeta_p^{(J_i-\mathbf1_{i=k})c_r}.              \tag{H87}
\]
这里 \(\chi_v(\mathfrak a)\) 是算术 Artin 元对给定根的作用与该根之比。对 \(q\) 按 (29) 单独保留一颗原素，将原支撑权取为 \(v_q(w_q)=p-1\)。对 \(r\)，有 \(v_r(a_k)=v_r(t_k)>0,\ v_r(L_k)=p v_r(t_k)\)，故 \(x_k\) 在 \(r\) 有极点；其余两个比值是单位并且模 \(r\) 等于一。将 (13) 投到底层，第一输入为 \(\zeta_{p^m}^{J_i}Y_{x_i^p}(\zeta_{p^m})\)，其中 \(Y_T(X)=(X-T)/(1-XT)\)。当 \(i=k\) 时在 \(r\) 的剩余值是 \(\zeta_{p^m}^{J_i-1}\)；其余为 \(-\zeta_{p^m}^{J_i}\)。在 \(q\mid R_s\) 时相同的计算给出 \(J_i+1\) 或 \(J_i\) 的指数，因为本边的值是零，另外两边在升 \(p\) 次幂后为一。符号中的 \(-1\) 是奇次幂。对任一 \(v\mid w_v\)，将 \(\zeta_{p^m}\) 在其全部上素的贡献相加，按 (20) 为 \((p-1)\log_p(v)/p\bmod p^m\)。野完成的投影第一输入为 \(p\) 次幂，第二输入 \(w_v\) 为 \(p^{k_v-1}\) 次幂，理由同 (H79)。新支撑的零、极两处各贡献所选 Frobenius 的负原重数次幂，所以除以二给出 (H87)。所有这些支撑素与各 \(\mathfrak b_i\) 互素，计算也适用于 \(r=2\)。[规范第一输入与互反](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#periodic-outer-symbols) · [零点的正号](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#rational-cofactor-symbol-matrix)

设置一个正有理数和一个循环扩张
\[
 D_{q,r}=\frac{w_q^{\,a(q)p^{m-k_q}}}{w_r^{\,a(r)p^{m-k_r}}},
 \qquad E_{q,r}=F(D_{q,r}^{1/p^m}),\qquad
 \chi_{q,r}(\mathfrak b_i)=\zeta_p^{\,\mathbf1_{i=s}+\mathbf1_{i=k}},
 \quad \chi_{q,r}(\mathfrak B)=\zeta_p^2.                              \tag{H88}
\]
事实上 \(\log_p(D_{q,r})\in p^{m+1}\mathbf Z_p\)，且 \(D_{q,r}\equiv1\bmod p\)，故在 \(\mathbf Q_p\) 已有 \(p^m\) 次根。野素在 \(E_{q,r}/F\) 完全分裂。Kummer 特征由 (H87) 的两列取 \(a(q),-a(r)\) 的组合得到，\(J_i\) 逐行消去，无须选取相位。\(F\) 在 \(q,r\) 不分歧。当地的两个赋值分别为 \((p-1)a(q)p^{m-k_q}\) 和 \(-(p-1)a(r)p^{m-k_r}\)，故温和惯性阶分别为 \(p^{k_q}\)、\(p^{k_r}\)。这是因为在最大不分歧扩张中，单位都有所需的根，分歧指数只由赋值决定。取 \(d=\max(k_q,k_r)\)；\(D_{q,r}\) 已是有理数的 \(p^{m-d}\) 次幂，且至少一处惯性阶为 \(p^d\)，所以 \([E_{q,r}:F]=p^d\)，其余有限素均不分歧。定理给出了每对所选原有理素上的精确阶和读数。

**四颗素或六颗素。** 记 \(e\) 为唯一偶坐标的下标。按整数因子分解，\(2\mid t_e\)。对每个 \(s\) 任选 \(q_s\mid R_s\)，取共同的 \(r=2\)。三列 \(\chi_{q_s,2}(\mathfrak b_i)\) 对应的模 \(p\) 矩阵为 \(I+\mathbf e_e(1,1,1)\)，行列式是二。因此 \(p\) 在这三个 \(E_{q_s,2}\) 的合成域中完全分裂，而三理想的 Artin 元仍生成其整个秩三的 \(p\)-扭。这个结论适用于两个情形中的每个 \(p\ge37\)，只需 \(2,q_1,q_2,q_3\) 四个有理分歧素。在 \(2\) 上的惯性是循环群，三个字符值的坐标相同，因为三个分母中的 \(w_2\) 及其指数相同；惯性阶恰为 \(p^{k_2}\)。由 (H88)，\(\mathfrak B\) 的像生成该惯性群中唯一的阶 \(p\) 子群。

对第一情形、以及第二情形 \(p\ge257\)，前文分别为每个 \(|t_s|\) 给出了 \(r_s\equiv1\bmod p\) 的素因子。这里用到第二情形的高度下界和项目的根支撑定理。这涵盖所有剩余指数。六颗 \(q_s,r_s\) 互异，取对应的三对。此时
\[
 \big(\log_{\zeta_p}\chi_{q_s,r_s}(\mathfrak b_i)\big)_{i,s}=2I_3,
 \qquad
 \operatorname{Gal}\!\left(\prod_s E_{q_s,r_s}/F\right)
   \simeq\prod_s C_{p^{\,\max(k_{q_s},k_{r_s})}}.                    \tag{H89}
\]
每个循环扩张在本对的一颗素上全分歧，另两扩张的合成在那里不分歧。因此三个扩张逐一线性无交。三个理想乘积在三个分量中都给出 \(\zeta_p^2\)，任何单一有限素的惯性群至多投到其中一个非平凡分量。与 (H82) 合起来，这说明乘积由野素分解群承担是前三余因子扩张的性质；加入来自真实线性根的字符后，可以同时让野素分裂且将其读数置于三处互不相交的分歧支撑。[第一情形式 (1)](FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md) · [第二情形根素定理](FERMAT_LINEAR_CUSP_DIRECTIONS_AND_COFACTOR.md) · [Mihăilescu–Rassias 高度下界，定理 1](https://arxiv.org/pdf/2108.08580#page=2)

<a id="two-prime-cyclic-base-change"></a>

### 16.1 在有理数上的循环扩张中比较实际素重数

取 (H89) 的一对 \(q,r\)，二者都为 \(1\bmod p\)，故 \(k_v=v_p(v-1)\)。记 \(d=\max(k_q,k_r)\)。对 \(v=q,r\) 取模 \(v\) 的离散对数 \(z_v\)，相对于指定原根并约化模 \(p^{k_v}\)。对任意 \(p\)-进单位系数 \(a,b\)（只需模 \(p^d\)），
\[
 \theta(n)=a p^{d-k_q}z_q(n)+b p^{d-k_r}z_r(n)\pmod {p^d}
\]
给出有理循环域 \(K_\theta\subset\mathbf Q(\mu_{qr})\)，取 \(\ker\theta\) 的不动域。由中国剩余定理，此域次数为 \(p^d\)，在 \(q,r\) 的惯性阶为 \(p^{k_q},p^{k_r}\)。置 \(M=FK_\theta\)。\(K_\theta\) 与 \(F\) 相交为 \(\mathbf Q\)，因导子互素。又 \(M/\mathbf Q\) 阿贝尔，而复共轭在 \(\operatorname{Gal}(E_{q,r}/F)\) 上取逆（根式为正有理数的根）。于是 \(M\cap E_{q,r}=F\)，因公共商同时满足取逆和平凡作用，且其阶为奇数。在 \(M\) 上，\(E_{q,r}M/M\) 处处不分歧，所有 \(p\) 上素完全分裂。的确，两处温和分歧指数已分别被基变换的分歧指数整除；在最大不分歧完成中，温和惯性为顺循环群，故原分歧均消去。特别地，该扩张给 \(M\) 的普通类群一个阶 \(p^d\) 的循环商。仅凭这个普通类群商的存在尚不能排除该点。

以下二选一检验保留了 \(\mathfrak B\) 本身。对有理素 \(\ell\mid N\mathfrak B\)，令 \(n_\ell=\gcd_{\lambda\mid\ell,\ \lambda\mid\mathfrak B}v_\lambda(\mathfrak B)\)。各 \(\ell\) 在 \(F\) 完全分裂。可用 (31) 核算不同边出现在同一 \(\lambda\) 时的总重数，也可先提高 \(m\) 直到三边的定向理想两两互素，此时同一有理素上的不同标记仍须分别保留。置
\[
 U_\ell=n_\ell p^{d-k_q}z_q(\ell),\qquad
 W_\ell=n_\ell p^{d-k_r}z_r(\ell)\quad\bmod p^d.
\]
则存在上述某个 \(M\) 及整理想 \(\mathfrak c\subset\mathcal O_M\) 使 \(N_{M/F}\mathfrak c=\mathfrak B\)，当且仅当
\[
  U_\ell=t W_\ell\bmod p^d\quad\text{对每个 }\ell\mid N\mathfrak B,
  \qquad t\in(\mathbf Z/p^d)^\times\text{ 与 }\ell\text{ 无关}.         \tag{H90}
\]
这是因为每颗标记素不分歧，其在 \(M/F\) 的剩余次数为 \(\theta(\ell)\) 的加法阶。该阶必须整除 \(n_\ell\)，且此条件逐素充分。于是 (H90) 对应 \(a=1,b=-t\)。取值为零的截断赋值记为 \(d\)。若同一行两项截断赋值不同，一颗素就排除全部选择。否则去掉两个均为零的行，每行给出一个单位 \(t\) 模 \(p^{d-v_p(W_\ell)}\) 的剩余类。模数都是同一素的幂，故若无共同 \(t\)，有两行在较小的模数下不一致。若全部行一致，则最强一行给出可用的域，空行集合时任取单位。对任意理想范数原像 \(\mathfrak c\)，不分歧扩张 \(E_{q,r}M/M\) 中的 Artin 元限制到 \(E_{q,r}\) 恰为 \(\mathfrak B\) 的元，阶为 \(p\)。故每个原像的普通理想类均有被 \(p\) 整除的阶。[同一标记素的精确公因子 (31)–(33)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#same-marked-prime-at-the-fermat-power) · [理想范数与 Artin 映射，Milne 第五章](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=165)

**剩余的全局蕴含。** 若能从费马整数关系给一对 \(q,r\) 及一个 \(M\) 构造 \(\mathfrak B\) 的主理想范数原像，(H88) 与不分歧互反立即矛盾。(H90) 只决定整理想原像。它留下两种具体障碍：一至两颗实际有理素排除这类基变换的全部整理想原像，或每个原像在同一普通类群中有非平凡的 \(p\) 部分。下一步需要消去前者并控制后者，或直接在两素域 \(E_{q,r}\) 证明乘积的总 Frobenius 为一。复共轭、原模数 \(V\) 与野处的已知计算各自保留。

<a id="opposite-unit-residues-at-the-two-primes"></a>

### 16.2 范数原像的普通理想类和同一生成元的两处剩余值

在 (H90) 有解时，范数原像还确定一个与选择无关的普通理想类商元素。取 \(\tau\) 生成 \(\operatorname{Gal}(M/F)\)，则
\[
 [\mathfrak c]\ \in\
 \ker\!\left(N_{M/F}:\mathrm{Cl}(M)\longrightarrow\mathrm{Cl}(F)\right)
       /(\tau-1)\mathrm{Cl}(M)                                        \tag{H91}
\]
在不分歧商 \(\operatorname{Gal}(E_{q,r}M/M)\) 中的像恰有阶 \(p\)。这是因为 \(\mathfrak B\) 主，且两个原像的比是范数一的分式理想。在每个素轨道上其各指数和为零，所以可写成某组整数指数的连续差，整个比属于 \((\tau-1)I_M\)。反过来，不分歧 Artin 映射在 \((\tau-1)\mathrm{Cl}(M)\) 上为一，因为 \(E_{q,r}M/F\) 阿贝尔。证明这个指定类商元素为零已足以得到矛盾，较强的“构造主原像”可以放宽。

可以直接看清只用两处单位范数为什么还缺少整数输入。令 \(u=\prod_i u_i\) 为 (31) 去野生成元的乘积，\(J=\sum J_i\)。在 \(F\) 的每颗 \(q\) 上素，\(u\bmod q\) 为 \(-\zeta(1-\zeta)^{J-1}\) 乘一个有理单位的 \(p\) 次幂；在每颗 \(r\) 上素则是 \((1-\zeta)^{J-1}\) 乘一个有理单位的 \(p\) 次幂。前式用 \(x_s=0,\ x_j^p=x_k^p=1\bmod q\)，后式用 \(B_s=0\bmod r\)，并保持 \(A_s^p\) 为单位。这里 \(\zeta=\zeta_{p^m}\)。因此在相应剩余域中分别有
\[
  u/\bar u=(-1)^{J-1}\zeta^{\,J+1}\quad(q),\qquad
  u/\bar u=(-1)^{J-1}\zeta^{\,J-1}\quad(r).                           \tag{H92}
\]
若改用另一生成元 \(\varepsilon u\)，则 \(\varepsilon/\bar\varepsilon\) 在所有阿基米德嵌入的绝对值均为一，由 Kronecker 定理是同一件 \(\pm\zeta^a\)。若 \(\varepsilon u\) 是 \(M/F\) 的元素范数，其共轭商也必须是范数。对 \(v=q,r\)，扩张在此处的分歧指数为 \(p^{k_v}\)，单位范数的剩余必须为 \(p^{k_v}\) 次幂。\(F\) 的剩余次数 \(f=\operatorname{ord}_{p^m}(v)\) 满足 \(v_p(v^f-1)=m\)；故 (H92) 分别要求 \(a+J+1=0\bmod p^{k_q}\) 和 \(a+J-1=0\bmod p^{k_r}\)。二者模 \(p\) 相差二。在一个已满足原素局部条件的点，单靠改换主生成元不能消去这个类商障碍。

此外，对 \(M_i=N\mathfrak b_i\)，直接取有理范数后，在 \(v=q,r\) 两边得到**相同**的剩余类
\[
  M_i\equiv p^{\,J_i-\mathbf1_{i=s}}
       \pmod{(\mathbf F_v^\times)^{p^{k_v}}}.                          \tag{H93}
\]
式中表示两数之比为该次幂。在本边，\(q\) 处的 \(-\zeta B_i^p\) 或 \(r\) 处的 \(A_i^p\) 取所有共轭乘积后都是模该次幂的单位元；旁边的 \(1-\zeta\) 的有理范数是 \(p\)。再除以 \(p^{\epsilon_i}\)，\(\epsilon_i=1-J_i\)，即得结论。若先增大 \(m\) 使三理想两两互素，则 \(\mathfrak B\) 为 \(M/F\) 整理想范数强制每个 \(\mathfrak b_i\) 都为整理想范数。对非野坐标 \(s\)，(H93) 因而给出 \(\theta(p)=0\)，即 \(p\) 在 \(K_\theta\) 中完全分裂。具体地，\(p\) 模 \(q,r\) 的乘法阶的 \(p\) 部分必须相等，才能用两个单位权配出这样的 \(\theta\)。当两者相等，\(p\) 自身还给 (H90) 中的斜率一条可直接计算的同余。这个必要条件在分解 \(M_i\) 之前就能检查。

<a id="exact-first-principal-norm-power"></a>

### 16.3 校正后的乘积第一次成为主理想范数的幂

保留同一对 \(q,r\) 和一个给定的 \(\theta\)，允许选 \(m\ge2d\)。记 \(\mathfrak C=(1-\zeta)^{1-J}\mathfrak B=(v)\)，其中 \(v=(1-\zeta)^{1-J}u\)。对 \(\ell\mid N\mathfrak B\) 记 \(s_\ell=v_p(\operatorname{ord}\theta(\ell))\)，此处为加法阶，\(\theta(\ell)=0\) 时阶为一；同样定义 \(s_p\)。设
\[
 A=\max\!\left(\{0,(1-J)s_p\}
              \cup\{s_\ell-v_p(n_\ell):\ell\mid N\mathfrak B\}\right),
 \qquad k_*=\min(k_q,k_r).
\]
则两个最小正整数分别为
\[
 \begin{aligned}
 \min\{n:\mathfrak C^n=N_{M/F}\mathfrak c,\ \mathfrak c
                   \text{ 为整理想}\}&=p^A,\\
 \min\{n:\mathfrak C^n=(N_{M/F}y),\ y\in M^\times\}
                   &=p^{\max(A,k_*)}. 
 \end{aligned}                                                         \tag{H94}
\]
第二式允许主分式理想。对任意 \(N_{M/F}\mathfrak c=\mathfrak C^{p^A}\) 的整理想，(H91) 中 \([\mathfrak c]\) 的**确切阶**为 \(p^{\max(0,k_*-A)}\)。

第一式逐素比较剩余次数和重数即可。\(p\) 处 \(F/\mathbf Q\) 全分歧，\(M/F\) 不分歧且剩余次数为 \(\operatorname{ord}\theta(p)\)，校正因子在此处重数为 \(1-J\)。证明第二式时，若 \(\varepsilon v^n=N_{M/F}y\) 且 \(\varepsilon\) 为全局单位，(H92) 对共轭商给 \(a+2n=0\bmod p^{k_q},\ a=0\bmod p^{k_r}\)，故 \(p^{k_*}\mid n\)，而第一式的赋值条件仍然必要。反过来，若 \(p^{\max(A,k_*)}\mid n\)，可选 \(z\) 使 \(z+n=0\bmod p^{k_q},\ z=0\bmod p^{k_r}\)。在 \(q\) 处 \(v\) 的剩余是 \(-\zeta\) 乘一个有理单位的 \(p\) 次幂，在 \(r\) 处是有理单位的 \(p\) 次幂。对 \(l=q,r\)，有 \(v_p((l^f-1)/(l-1))=m-k_l\ge k_l\)，故在剩余域 \(\mathbf F_{l^f}\) 内每件有理单位的剩余都是 \(p^{k_l}\) 次幂。因此 \(\zeta^z v^n\) 在两处所有上素都为单位范数：在温和扩张中单位范数的剩余像恰为分歧指数次幂，第一主单位上的范数满射。其余不分歧处的估值条件已由 \(p^A\mid n\) 满足，复处无条件。循环扩张的 Hasse 范数定理给出全局 \(y\)。最后，\([\mathfrak c]^j\) 属于 \((\tau-1)\mathrm{Cl}(M)\) 当且仅当 \(\mathfrak C^{p^A j}\) 为主分式理想范数：两个范数原像的比属于 \((\tau-1)I_M\)，反向则取理想范数即可。于是得到确切阶。[Hasse 范数定理，Milne 第八章定理 3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

对多对原素亦可选一个有理循环域，取所有原素上满 \(p\) 部分的模素数特征之和，每项系数均为单位。各处不分歧重数确定 \(A\)，(H94) 保持成立，只需将 \(k_*\) 改为所有选定余因子素深度的最大值与所有选定线性根素深度的最大值之较小者。证明中对每类素的同余共用同一个 \(z\)，故取最大深度已足够。这个确切范数幂说明，仅用原有的两类剩余、乘以单位或提高圆分底层，都不会使一次幂成为主理想范数。真正可能的反证需要从**同一整数解**额外导出更小的范数幂、相反的普通类群关系，或在 (H88) 的两素域直接取得带重数的消失。三根曲线在特征零水平除子上还给出一个独立限制：对原先只添余因子根的三个扩张，通用函数范数恒等式已被非平凡剩余次数与一阶零点排除。[原三根覆盖的函数域检验](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#cofactor-norms-on-the-three-root-cover)

**有限复算。** 在 \(p=3\) 的辅助整数模型中，(H90) 的两种失败都可出现。一例由素数 \(14851\) 单独排除全部单位斜率；另一例中 \(37628321721895030663\) 与 \(18307\) 分别要求模 \(3\) 斜率为 \(1,2\)。相容例 \(14-13\zeta_9\) 的范数为 \(19\cdot967627\)，局部单位条件首次同时通过的正幂是 \(3\)。这些算例检验斜率与局部条件的实现；(H94) 对原假想点的结论来自上述证明。[复算入口](verify_moving_root_obstructions.py)

<a id="one-auxiliary-prime-for-all-three-ideals"></a>

### 16.4 一颗辅助素数同时给出三个整理想范数原像

在 (H89) 的范围内固定同一假想本原整数点、三对独占素数及圆分层 \(F=K_m\)。令 \(D=\max_s(k_{q_s},k_{r_s})\)，\(E=\prod_s E_{q_s,r_s}\) 表示合成域。固定有理素数集 \(P=\{p\}\cup\{\ell:\ell\mid N_{F/\mathbf Q}\mathfrak B\}\)。六颗原素互异且全部在 \(P\) 外。存在无穷多颗辅助素数 \(\lambda\)，每颗都给出一个实循环域 \(K'/\mathbf Q\)，其次数为 \(p^D\)，导子为 \(\lambda\prod_s q_sr_s\)，且 \(P\) 中每一颗素数在 \(K'\) 完全分裂。设 \(M'=FK'\)，\(\tau\) 生成 \(\operatorname{Gal}(M'/F)\)，则
\[
 \begin{gathered}
 EM'/M'\ \text{处处未分歧，且在 }p\text{ 上完全分裂},\qquad
 \operatorname{Gal}(EM'/M')\simeq\operatorname{Gal}(E/F),\\
 N_{M'/F}\mathfrak c_i=\mathfrak b_i,\qquad
 \bigl(\log_{\zeta_p}\chi_s(\operatorname{Art}_{EM'/M'}\mathfrak c_i)\bigr)_{i,s}
       =2I_3\bmod p .
 \end{gathered}                                                          \tag{H95}
\]
每个 \(\mathfrak c_i\) 都可取整理想。它在
\(Q(M'/F)=\ker(N:\mathrm{Cl}(M')\to\mathrm{Cl}(F))/(\tau-1)\mathrm{Cl}(M')\)
中的类与原像选择无关。三个类生成的子群在上述未分歧扩张中的像恰为 \((\mathbf Z/p)^3\)；其原像的阶未由此确定。

**构造。** 对六颗原素，取各自模素数离散对数 \(z_v\) 的一个基。令 \(\theta_0=\sum_v p^{D-k_v}z_v\) 取值于 \(\mathbf Z/p^D\)。这是一个满字符，在 \(v\) 的惯性阶为 \(p^{k_v}\)。在 \(B=\mathbf Q(\mu_{p^D})\) 上令 \(T=B(t^{1/p^D}:t\in P)\)。各有理素数 \(t\) 在 \(B^\times/B^{\times p}\) 中独立：在 \(t\ne p\) 用赋值，在 \(p\) 用 \(p^{1/p}\notin B\)，因为实非正规域 \(\mathbf Q(p^{1/p})\) 不能嵌入阿贝尔扩张。逐次抽取 \(p\) 次根即得模 \(p^D\) 的满独立性，每步剩余的 \(p\) 次单位根在尚需的精度下均有根，因为 \(\mu_{p^D}\subset B\)。因此可指定 \(\sigma\in\operatorname{Gal}(T/B)\) 在各 \(t^{1/p^D}\) 上的字符指数为 \(-\theta_0(t)\)。另外 \(T\cap B(\mu_{p^{D+1}})=B\)：复共轭反演全部有理根式的 Kummer 群，而圆分扩张上共轭作用平凡，群阶为奇数。

由切博塔廖夫定理，可取无穷多有理素数 \(\lambda\)，并选定其上方一个素，使前述两扩张中的算术 Frobenius 分别为 \(\sigma\) 和一个非平凡的下一层圆分自同构。这些 \(\lambda\) 在 \(B\) 完全分裂，且 \(v_p(\lambda-1)=D\)。用所选素上 \(\zeta_{p^D}\) 的剩余作为基，将 \(u^{(\lambda-1)/p^D}\bmod\lambda\) 的指数记为 \(z_\lambda(u)\)。这是模 \(\lambda\) 的满字符，且对所有 \(t\in P\) 都有 \(z_\lambda(t)=-\theta_0(t)\)。于是 \(\theta'=\theta_0+z_\lambda\) 的核给出所需 \(K'\)。其阶为奇数故 \(K'\) 全实；各素处的惯性阶由各个模素数分量读出。[切博塔廖夫定理，Milne 定理 8.31](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148)

与 §16.1 相同，\(M'\cap E=F\) 且六处温和分歧均在换底后消失。辅助素在 \(E/F\) 未分歧，故不会给 \(EM'/M'\) 增添分歧。每个 \(\mathfrak b_i\) 的全部支撑在 \(M'/F\) 完全分裂，逐素任选一个上方素并保留重数即得整理想原像。Artin 映射与范数相容，(H89) 给出 (H95)。同一范数的两个原像之商在 \((\tau-1)I_{M'}\) 中，证明类的唯一性。所有这些结论均在同一个 \(M'\) 中成立。任取整数 \(e_1,e_2,e_3\)，只要它们不全被 \(p\) 整除，(H95) 就排除 \(\prod_i[\mathfrak c_i]^{e_i}=1\) 于 \(Q(M'/F)\)。

这一构造解决了任许一颗辅助分歧素时的整理想原像存在性。原先固定导子 \(qr\) 的斜率检验与 (H94) 的准确主范数幂次仍适用于原域。共同缺口现在可以直接在 \(Q(M'/F)\) 中表述：能否从 **同一个本原整数点** 的三个 (H80) 生成元导出上述被排除的关系？特别地，乘积类若为一即得全局矛盾。只由规范根的局部剩余、普通类群有非零元素，或所选有理素全分裂，均不能推出该关系。

<a id="class-relations-at-the-seven-primes"></a>

### 16.5 指定类的关系与七颗分歧素

仍用 (H95) 的同一域。令 \(u_i\) 为 \(\mathfrak b_i\) 的 (H80) 生成元，\(b_s=\min(k_{q_s},k_{r_s})\)。任意整数向量 \(e=(e_i)\) 满足
\[
 \prod_i[\mathfrak c_i]^{e_i}=1\text{ 于 }Q(M'/F)
       \quad\Longrightarrow\quad p^{b_s}\mid e_s\quad(s=1,2,3).
                                                                         \tag{H96}
\]
因此三个指定类生成的子群有商 \(\prod_s C_{p^{b_s}}\)；该子群的指数（各元素阶的最小公倍数）整除 \(p^D\)，其 \(p\)-秩恰为三。这里的群在依赖于原点与辅助素的 \(M'\) 上。

确实，设 \(u(e)=\prod_i u_i^{e_i}\)。按 (H91) 的逐素轨道论证，关系成立当且仅当对某个全局单位 \(\varepsilon\)，\(\varepsilon u(e)\) 是 \(M'/F\) 的元素范数。取共轭商；\(\varepsilon/\bar\varepsilon=\pm\zeta^a\)。在 \(q_s\) 与 \(r_s\) 逐边计算，\(u_i/\bar u_i\) 依次为符号乘 \(\zeta^{J_i+[i=s]}\) 与 \(\zeta^{J_i-[i=s]}\)，由 (H92) 证明中的分子和分母直接相除即得。写 \(T=\sum J_i e_i\)。因 \(m\ge D\)，(H92) 的剩余域计算要求同一个 \(a\) 满足
\[
 a+T+e_s=0\bmod p^{k_{q_s}},\qquad
 a+T-e_s=0\bmod p^{k_{r_s}}\qquad(s=1,2,3).
\]
相减且 \(p\) 为奇数，得到 (H96)。每个 \([\,\mathfrak c_i\,]^{p^D}=1\)，因为 \(u_i^{p^D}=N_{M'/F}(u_i)\)。故将 \([\mathfrak c_i]\) 映到各自循环因子的标准生成元确实给出所述满射。若三对中所有深度均相等，则三个类的子群恰为 \((C_{p^D})^3\)。

对共轭商还可给出必要且充分的有限检验。令 \(h(e)=u(e)/\bar u(e)\)，\(\mathfrak d_i=\mathfrak c_i/\bar{\mathfrak c_i}\)。在六颗原素与 \(\lambda\) 上的每颗 \(F\)-素理想 \(\mathfrak l\) 取剩余域乘法群模其 \(p^{k_w}\) 次幂，\(w\) 是下方有理素，\(k_\lambda=D\)。则 \(\prod_i[\mathfrak d_i]^{e_i}=1\) 在 \(Q(M'/F)\) 中成立，当且仅当存在同一个 \(z\)，使 \(\zeta^z h(e)\) 在上述每个剩余群中为一。充分性由温和范数的单位判据和循环 Hasse 范数定理给出。其余未分歧处的赋值条件自动满足，因为 \(h(e)\) 的支撑全在 \(P\) 上方。反之若 \(\varepsilon h(e)\) 为范数，取共轭商可知 \(\pm\zeta^a h(e)^2\) 是范数。各剩余商为奇数 \(p\)-群，负号消失且平方可逆；取 \(2z=a\bmod p^D\) 即得同一个校正。此检验保留 \(\lambda\) 上每颗素理想的剩余，(H94) 的双素等号不自动适用于新域。[同一辅助素修复两种斜率失败的有限证书](verify_moving_root_obstructions.py)

将这个检验写成可直接计算的类阶。对每个上述 \(\mathfrak l\mid w\)，令 \(b_{\mathfrak l i}\in\mathbf Z/p^{k_w}\) 为 \(u_i/\bar u_i\) 相对于 \(\zeta=\zeta_{p^m}\) 的剩余指数。由于 \(v_p(w^{\operatorname{ord}_{p^m}(w)}-1)=m\)，\(\zeta\) 在该商中是生成元。三个共轭商类生成的群同构于下列三列在有限群中的像
\[
 \bigl((b_{\mathfrak l i})_{\mathfrak l}\bigr)_{i=1}^3
 \quad\text{于}\quad
 \left(\bigoplus_{\mathfrak l\mid\lambda\prod_s q_sr_s}
                   \mathbf Z/p^{k_w}\right)\big/\langle(1)_{\mathfrak l}\rangle.
                                                                         \tag{H97}
\]
特别地，给定 \(e\)，置 \(B_{\mathfrak l}=\sum_i b_{\mathfrak l i}e_i\)。相应类的精确阶为 \(p^t\)，其中
\[
 t=\max_{\mathfrak l\mid w,\ \mathfrak l'\mid w'}
  \bigl(\min(k_w,k_{w'})-v_p(B_{\mathfrak l}-B_{\mathfrak l'})\bigr)_+ .
\]
最大值遍历上述各素位对，差为零取赋值 \(+\infty\)，任意整代表给出同一结果。确实，\(p^t B_{\mathfrak l}\) 必须在任意两个模数的最小者上相等；模数全是 \(p\) 的幂，这也充分。由此共同问题中的任一候选类关系均有逐素可核的必要条件；(H97) 计算的是共轭商类的整个关系群。

<a id="independence-of-the-rational-norms-modulo-powers"></a>

### 16.6 固定宽度内全部有理范数模 \(p\) 次幂独立

固定两种情形之一的同一个假想本原整数点，\(p\ge37\)。令 \(\epsilon_i=1-J_i\)，取任意固定整数 \(C\ge0\)。在所有充分大的 \(m\)，下列 \(3(C+1)\) 个正整数在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 中线性独立：
\[
 M_{i,m+1+j}=p^{-\epsilon_i}\Phi_{p^{m+1+j}}(A_i,B_i),
 \qquad 1\le i\le3,\quad 0\le j\le C .                                \tag{H98}
\]
等价地，有 \(3(C+1)\) 颗不同的有理素数，其在这些范数上的赋值矩阵模 \(p\) 可逆。由于 \(p\) 已剥离，这些素数都异于 \(p\)。阈值可以依赖于本原点、\(p\) 和 \(C\)。取 \(C=0\)，特别得到一颗实际素数，它在同层三件理想的有理范数乘积中的**总重数**不被 \(p\) 整除。这与从单颗有向素理想的剩余字符读到一个阶 \(p\) 元是不同的条件。

**证明。** 若否，固定一个反复出现的非零向量 \(e_{ij}\in\{0,\ldots,p-1\}\)。定义正有理数幂和
\[
 U(n)=\prod_{i,j}\left[
 p^{-\epsilon_i} B_i^{(p-1)p^j n}\,
 \Phi_p(x_i^{p^j n})\right]^{e_{ij}}.
\]
在无穷多个 \(n=p^m\) 处 \(U(n)\) 为有理 \(p\) 次幂。由 Corvaja–Zannier 的幂和定理，某条正整数等差数列上 \(U(an+b)\) 恒为一个有理幂和的 \(p\) 次方。必要时再取偶指标使所有底数均为正。把两边出现的有限多个底数以及 \(x_i,B_i\) 放入其生成的无挠乘法群 \(\Gamma\)。不同底数的指数序列线性独立（Vandermonde 行列式），故该恒等式在 Laurent 群环 \(\mathbf C[\Gamma]\) 中成立。[Corvaja–Zannier 的定理，Bilu 推论 4.2 及证明](https://www.numdam.org/item/AST_2008__317__1_0.pdf#page=15)

由 (H69)，三个 \(x_i\) 是独立的字符。先在以它们为坐标 \(X_i\) 的三维环面上考察除子。忽略处处可逆的常数和单项式，\(U(an+b)\) 的各因子为 \(\Phi_p((x_i^b X_i^a)^{p^j})\)。在第 \(i\) 轴方向上，\(x_i^b X_i^a\) 的零点条件是其值恰有阶 \(p^{j+1}\)；不同 \(j\) 给出不相交的水平集，且每个零点均为简单零点。不同 \(i\) 的水平集无共同除子分量。取 \(e_{ij}\ne0\)，该分量的重数为 \(e_{ij}\)。从 \(\langle x_1,x_2,x_3\rangle\) 扩大到 \(\Gamma\)，Smith 标准形将环面映射化为坐标投影与各坐标的正整数次幂；在特征零的环面上该映射光滑满射，拉回保留重数。因此在 \(\mathbf C[\Gamma]\) 中仍有不被 \(p\) 整除的除子重数，矛盾。有限多个非零向量给出共同的最终阈值。最后，正有理数模 \(p\) 次幂由各有理素的赋值模 \(p\) 完全刻画，故矩阵中存在所述可逆子式。

<a id="six-residue-conditions-for-the-conjugate-quotients"></a>

**在另一种辅助素选择下消去全部辅助剩余。** 仍用 (H89) 的三对素。取 \(F'=K_{m+D}\) 并令 \(h_i=u_i/\bar u_i\)。只需原始同层 \(m\ge\max(2,D)\)，即能选无穷多 \(\lambda\equiv1\bmod p^{m+D}\)，同时实现 (H95) 的支撑分裂，且所有 \(\sigma(h_i)\) 在 \(\lambda\) 成为 \(p^D\) 次幂。确实，在 \(F'^\times/F'^{\times p^D}\) 中，有理数的类由复共轭固定，而所有 \(\sigma(h_i)\) 生成的群被复共轭反演。奇数阶使两群交平凡。有理支撑数的规定字符与在后一群上的平凡字符因此相容；按 (H95) 应用 Kummer 对偶和切博塔廖夫定理。在这个选择下 \(\zeta_{p^m}\) 自身在 \(\lambda\) 也是 \(p^D\) 次幂。于是沿用 (H97) 的逐处范数证明，在该域中得到仅含六处原始深度的准确关系：
\[
 \prod_i[\mathfrak c_i/\bar{\mathfrak c_i}]^{e_i}=1
 \ \Longleftrightarrow\
 \exists z\in\mathbf Z:\quad
 e_s\equiv z\bmod p^{k_{q_s}},\qquad e_s\equiv-z\bmod p^{k_{r_s}}
 \quad(s=1,2,3).                                                       \tag{H99}
\]
这里已将 \(\sum J_i e_i\) 与共同单位指数合并到 \(z\)。若取 \(e=(n,n,n)\)，允许的最小正 \(n\) 恰为 \(p^{\min(\max_s k_{q_s},\max_s k_{r_s})}\)。这是共轭商类的结论，适用于上述每个 \(m\)。实际修正乘积的完整类阶在充分高的层也可取得该值：在 (34) 的相容性证明中再加入所有 \(\sigma(h_i)\)，因为对含复共轭的 \(\Delta\) 取平均消去每个这样的因子，其余证明不变。故 (35) 与 (H99) 在充分高层可以由同一颗辅助素同时实现。[修正乘积的准确阶 (34)–(35)](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#auxiliary-prime-with-the-minimal-principal-norm-power)

<a id="bottom-cyclotomic-layer-and-transfer"></a>

## 17. 从第一圆分层检验同一整数点

仍取 (H89) 的三对独占素数，适用于第一情形 \(p\ge37\)、第二情形 \(p\ge257\)，包括两种情形全部剩余指数。记 \(D=\max_v k_v\)，六颗素均 \(v\equiv1\bmod p\)，故 \(k_v=v_p(v-1)\)。取相容的 \(\zeta_t=\zeta_{p^t}\)，令 \(F_t=\mathbf Q(\zeta_t)\)。给定任意**有限**层顶 \(T\ge1\)，以下比较可用同一个依赖于点及 \(T\) 的实循环域 \(K'/\mathbf Q\)。在 \(M_t=F_tK'\) 上写 \(Q_t=\ker(N:\mathrm{Cl}(M_t)\to\mathrm{Cl}(F_t))/(\tau-1)\mathrm{Cl}(M_t)\)，其中 \(\tau\) 来自 \(\operatorname{Gal}(K'/\mathbf Q)\) 的固定生成元。

对 \(1\le t\le T,\ j\ge1\)，设
\[
 U_{i,t,j}=\frac{A_i^{p^j}-\zeta_t B_i^{p^j}}{(1-\zeta_t)^{1-J_i}},
 \qquad h_{i,t,j}=U_{i,t,j}/\bar U_{i,t,j}.
\]
初始取 \(j=1\)，保留原始费马幂。也可同时包括任意有限个 \(j\)，特别可包含全部 \(j\le T+1\)。令 \(y_{i,t,j}\in Q_t\) 为主分式理想 \((h_{i,t,j})\) 的范数原像类。两原像之比在 \((\tau-1)I_{M_t}\)，故类唯一。下面均用加法写类群商。

**选域及六处判据。** 如 (H95)，在六颗原素取满惯性分量。将全部所选输入的有理支撑及 \(p\) 同时列入 \(P\)。它们在六处都是单位。取辅助素 \(\lambda\equiv1\bmod p^{T+D}\)，令其抵消 \(P\) 上的有理字符，并令所有 \(h_{i,t,j}\) 及其共轭在 \(\lambda\) 为 \(p^D\) 次幂。相容性由 (H99) 的复共轭论证给出；此处可将所有反演元一起放进 \(K_{T+D}^\times/K_{T+D}^{\times p^D}\)。所以各理想的全部支撑均在 \(M_t/F_t\) 分裂。一个共轭商的乘积在 \(Q_t\) 为零，当且仅当乘以一个根单位后在每个分歧素位的剩余都是惯性阶次幂。这来自 (H97) 证明中的单位共轭商、奇数阶消二及循环 Hasse 范数定理。

在六颗素 \(v\) 处，剩余域乘法群的 \(p\) 部分有阶 \(p^{\max(t,k_v)}\)，因为剩余次数为 \(\operatorname{ord}_{p^t}(v)\)。故 \(\zeta_t\) 在模 \(p^{k_v}\) 次幂的剩余商中恰有阶 \(p^{\min(t,k_v)}\)。各 \(h_{i,t,j}\) 在 \(q_s,r_s\) 的剩余分别是符号乘 \(\zeta_t^{J_i+[i=s]},\zeta_t^{J_i-[i=s]}\)，对所有 \(j\ge1\) 相同。由此 \(y_{i,t,j}=y_{i,t,1}=:y_{i,t}\)，且
\[
 \sum_i e_i y_{i,t}=0
 \ \Longleftrightarrow\
 \exists z\in\mathbf Z:\quad
 e_s\equiv z\bmod p^{\min(t,k_{q_s})},\qquad
 e_s\equiv-z\bmod p^{\min(t,k_{r_s})}\quad(1\le s\le3).               \tag{H100}
\]
在底域 \(F_1=\mathbf Q(\zeta_p)\) 三个 \(y_{i,1}\) 因而生成 \((\mathbf Z/p)^3\)，对起算层无高度条件。记 \(Y_t=\sum_i y_{i,t}\)。其阶为 \(p^{\min(t,k_*)}\)，其中 \(k_*=\min(\max_s k_{q_s},\max_s k_{r_s})\)。

**换层的两个方向。** 对 \(1\le s\le t\le T\)，理想范数 \(N\) 及理想延拓 \(\iota\) 在这些类上满足
\[
 N_{M_t/M_s}y_{i,t}=y_{i,s},\qquad
 \iota_{s,t}y_{i,s}=p^{t-s}y_{i,t}.                                    \tag{H101}
\]
两个映射均与 \(\tau\) 及相对范数相容。第一式使用生成元的精确等式 \(N_{F_t/F_s}U_{i,t,1}=U_{i,s,1+t-s}\) 和同层不同 \(j\) 的已证相等性。对于第二式，在六处用 \(\zeta_s=\zeta_t^{p^{t-s}}\) 比较两个共轭商，在辅助素处二者均为幂，其余处的范数条件已满足。因此 (H101) 是类群商中的等式。若一次选 \(T\ge k_*+1\)，底层 \(Y_1\) 的延拓首次在 \(t=k_*+1\) 的 \(Q_t\) 中消失。按 (H47a) 及 Furtwängler 第一定理，所有 \(q_s\) 与至少两条非野边的 \(r_s\) 均为 \(1\bmod p^2\)，所以 \(k_*\ge2\)。特别地 \(Y_1\) 在第二层的像仍有阶 \(p\)。这里算的是相对类群商中的消失层。普通理想类本身的主化另需证明。[原素的深度](#oriented-reciprocity-on-the-actual-quotient) · [Furtwängler 定理的适用情形，Gras–Quême 注 3.5](https://www.numdam.org/item/10.5802/pmb.a-146.pdf#page=17)

<a id="the-two-exceptional-markings-at-the-bottom"></a>

### 17.1 未取幂的乘积、两个特殊标记与一条元素范数恒等式

在 \(F_1\) 写 \(\zeta=\zeta_p,\ \Delta=\operatorname{Gal}(F_1/\mathbf Q),\ \sigma_a\zeta=\zeta^a\)。令
\[
 Y_x(Z)=\frac{Z-x}{1-Zx},\qquad
 G_0=\prod_iY_{x_i}(\zeta),\quad G_1=\prod_iY_{x_i^p}(\zeta),
 \qquad h=G_0/G_1 .
\]
三者均被复共轭反演。在类群商中，\(G_1\) 的范数原像类正是 \(Y_1\)，因为它与 \(\prod_i h_{i,1,1}\) 只差根单位，生成同一理想。

固定 \(q=q_s\mid R_s\)，在 \(\mathbf Q_q\) 取 \(\xi\in\mu_p\) 提升 \(-a_j/a_k\bmod q\)。其阶为 \(p\)。每个 \(q\) 上素用 \(\zeta\) 的剩余作标记。对 \(\zeta\mapsto\xi^{\pm1}\) 的两处，\(G_0\) 的一个分子与一个分母同时消失。令 \(b=a_j,\ c=a_k,\ A=a_s/c,\ e=v_q(A)=v_q(R_s)\)。由 **原费马等式**，\((-b/c)^p=1+A^p\)，所以 \(-b/c=\xi+O(A^p)\)。三个比值中的两个满足
\[
 x_j=\xi/(1+A)+O(A^p),\qquad x_k=(\xi-A)^{-1}+O(A^p).
\]
在 \(\zeta=\xi\) 处，\(\zeta-x_j\) 与 \(1-\zeta x_k\) 都恰有赋值 \(e\)。它们的比模 \(q^e\) 为 \(-\xi^2\)，而 \((\zeta-x_k)/(1-\zeta x_j)\) 模 \(q^e\) 为 \(-1/\xi\)。于是两个因子的乘积是 \(\xi\bmod q^e\)。交换 \(j,k\) 处理逆标记。在其余标记，\(x_j,x_k\) 模 \(q^e\) 互逆，\(Y_xY_{1/x}=1\)，且各个因子都是单位。选中边 \(x_s=0\bmod q^e\)。故 \(h\) 在所有 \(q\) 上方都是单位，且
\[
 h\equiv
 \begin{cases}
 \zeta & \zeta\mapsto\xi\ \text{或}\ \xi^{-1},\\
 1 & \text{其他标记}
 \end{cases}
 \pmod{q^e},\qquad
 h\equiv1\bmod\mathfrak r\quad(\mathfrak r\mid r_s).                    \tag{H102}
\]
在根素 \(r_s\)，选中比值为极点，另外两个为一；在 \(G_0,G_1\) 中分别贡献 \(\zeta^{-1},-1,-1\)。这个计算保留了 \(G_0\) 中被约去的两个真实重数。在普通标记 \(G_0\equiv\zeta\)，在特殊标记 \(G_0\equiv\zeta^2\)，而 \(G_1\) 在全部 \(q\) 标记都是 \(\zeta\)。

将 \(G_0,G_1\) 及其共轭同时加入 §17 的选域；(H102) 保证它们在六处的赋值为零。记 \(d\) 为 \((h)\) 的范数原像在 \(Q_1\) 的类，\(c_0\) 为 \((G_0)\) 的原像类，则 \(c_0=Y_1+d\)。对每个 \(1\le a<p\) 取 \(n_a\in\{1,\ldots,p-1\}\) 使 \(a n_a=1\bmod p\)，记 \(L=\sum_a n_a\sigma_a\)。有
\[
 \zeta^{-1}\prod_{a=1}^{p-1}\sigma_a(G_0)^{n_a}\ \in\
 N_{M_1/F_1}(M_1^\times),\qquad
 Ld=Y_1,\qquad Lc_0=0,\qquad LY_1=-Y_1\ne0.                           \tag{H103}
\]
确实，在任一 \(q\) 的一个固定标记处，\(\sigma_a h\) 的剩余相对于 \(\zeta\) 的指数仅在两个 \(a\) 处非零，且均为 \(a\)。所以 \(Lh\)（群环按乘法作用）在每个 \(q\) 的剩余是 \(\zeta^2\)，在每个 \(r\) 是一。\(G_1\) 在两组素处的剩余是 \(\zeta,\zeta^{-1}\)，故 \(Lh/G_1\) 在两组均为 \(\zeta\)；乘以 \(\zeta^{-1}\) 即满足六处的范数条件。\(LG_1\) 在两组分别为 \(\zeta^{-1},\zeta\)，于是 \(LG_0\) 在两组均为 \(\zeta\)。辅助素上的全部剩余均为幂，支撑上的剩余次数为一；循环 Hasse 范数定理给出第一式和类关系。\(\Delta\) 在 \(Y_1\) 上按模 \(p\) 分圆特征 \(\omega(a)=a\) 作用，此由六处读数及公共根单位校正直接得到。\(Y_1\) 有阶 \(p\)，故 \(LY_1=(p-1)Y_1=-Y_1\)。

\(\sigma_a d\) 按 \(a\) 模正负任选代表给出 \((p-1)/2\) 个独立的阶 \(p\) 类：在同一 \(q\) 上其非零读数各占一对互不相交的标记，根素上的零读数固定了公共单位校正。各类乘 \(p\) 后处处满足范数条件，且复共轭取负。故 \(d\) 的轨道生成所有奇特征各一份。特别地，在这个指数为 \(p\) 的子群上 \(e_\omega=L/(p-1)\) 是投影；\(e_\omega d=-Y_1\)，而 \(e_\omega c_0=0\)。这给出了由整数费马等式导出的实际范数恒等式，适用于未取幂的 \(G_0\)。反证所需的 \(G_1\) 在同一底域有精确的非零偏差 \(Ld\)。

在任何 \(t\ge2\) 的有限比较中，取 \(G_{0,t}=\prod_iY_{x_i}(\zeta_t)\)。因 \(\zeta_t\) 的阶大于 \(p\)，六颗原素上再没有上述两个例外，它与 \(\prod_iY_{x_i^p}(\zeta_t)\) 给同一类 \(Y_t\)（将 \(G_{0,t}\) 的支撑及共轭也列入选域）。实际恒等式 \(N_{F_2/F_1}G_{0,2}=G_1\) 因而将高层的类送至 \(Y_1\)。这条范数不会把 \(G_0\) 在 (H103) 的消去传给 \(G_1\)。下一个独立的整点问题是：三个原始 Fermat 因子的 \(p\) 次幂理想分解，能否使明确的修正 \(Lh\) 成为主分式理想范数？若是则与 \(Ld=Y_1\ne0\) 矛盾。[原始幂的生成元](#three-cofactor-artin-elements-at-the-fermat-power) · [局部证书](verify_moving_root_obstructions.py)

<a id="a-prime-in-the-divisor-of-the-bottom-correction"></a>

### 17.2 在原圆分域中定位修正项的素因子

本节只用第一、第二情形的 \(p\ge37\) 假想本原整数点，无需选取辅助域。设 \(V=\prod R_i\)，令
\[
 k_Q=\min_{q\mid V}v_p(q-1),\qquad
 k_R=\min_{r\mid\prod_i |t_i|,\ r\ne p}v_p(r^{\operatorname{ord}_p(r)}-1),
 \qquad b_\omega=\max(k_Q,k_R).
\]
这两个集合都非空，根素中含 \(2\)。对任意 \(\ell\nmid p\,S\prod_i a_i\) 且 \(\ell\equiv1\bmod p\)，选定 \(\mu_p(\mathbf F_\ell)\) 的生成元 \(\gamma_\ell\)。对 \(j=0,1\)，只保留 \(\operatorname{ord}_\ell x_i=p^{j+1}\) 的 \((i,j)\)；定义 \(d_{ij}\in\mathbf F_p^\times\) 和正整数 \(m_{ij}\) 如下：
\[
 x_i^{p^j}\equiv\gamma_\ell^{d_{ij}}\bmod\ell,\qquad
 m_{ij}=v_\ell\bigl(\Phi_{p^{j+1}}(A_i,B_i)\bigr),\qquad
 S_\ell(\chi)=\sum_{i,j}(-1)^j\chi(d_{ij})^{-1}m_{ij}.
\]
这里 \(\chi\) 是 \(\Delta\) 的奇 Teichmüller 特征，取值于 \(\mathbf Z_p^\times\)。更换 \(\gamma_\ell\) 只将整行乘以单位。对于 \(\chi\ne\omega\)，令 \(p^{\nu_\chi}\) 为原底域 \(\mathrm{Cl}(F_1)\{p\}^\chi\) 的幂指数（平凡群取 \(\nu_\chi=0\)）。则
\[
 \begin{array}{ll}
 \text{某个 }\ell:\ S_\ell(\omega)\not\equiv0\bmod p^{b_\omega},\\
 \text{对每个奇 }\chi\ne\omega,\ \text{某个 }\ell:\
            S_\ell(\chi)\not\equiv0\bmod p^{\,k_Q+\nu_\chi}.
 \end{array}                                                           \tag{H104}
\]
不同特征允许同一颗素作见证。特别地 \(\chi=\omega^{-1}\) 由 \(B_2=1/6\) 满足 \(\nu_\chi=0\)，因此这一行的检验也不含未知类群参数。

**证明。** 写 \(C_{ij}=A_i^{p^j}-\zeta B_i^{p^j}\)。有 \(h=\prod_{i,j}(C_{ij}/\bar C_{ij})^{(-1)^j}\)。在上述实际素因子 \(\ell\) 上，\(C_{ij}\) 只在 \(\zeta\mapsto\gamma_\ell^{d_{ij}}\) 的一个标记消失，且重数为 \(m_{ij}\)，由 \(\ell\ne p\) 以及其余共轭为单位即得。令 \(e_\chi=(p-1)^{-1}\sum_a\chi(a)^{-1}\sigma_a\)。在 \(\zeta\mapsto\gamma_\ell\) 处，\((p-1)e_\chi\operatorname{div}(h)\) 的系数为 \(2S_\ell(\chi)\)，每个共轭标记的系数与此仅差单位。原坐标素的赋值全为零，由 (H102) 的约去与根素计算可知，根素无须分裂；\(p\) 上唯一素位被共轭固定。其余 \(S\) 上的素有 \(x_i\equiv1\)，故不在支撑。于是这些行穷尽底层修正项的整个除子。

若某个奇 \(\chi\ne\omega\) 的全部行都被 \(p^{k_Q+\nu_\chi}\) 整除，在除子群张量 \(\mathbf Z_p\) 后除去这个幂，再乘 \(p^{\nu_\chi}\) 即得主除子。奇单位的 \(p\) 部分只有 \(\mu_p\)，其特征是 \(\omega\)。由主理想正合列，\((p-1)e_\chi h\) 在 \(F_1^\times\otimes\mathbf Z_p\) 中可除以 \(p^{k_Q}\)。在达到 \(k_Q\) 的一颗 \(q\) 上，取 \(\xi=\gamma_q^d\) 的标记；(H102) 的两个特殊项在剩余群给出相对于 \(\zeta\) 的指数 \(2d\,\chi(d)^{-1}\not\equiv0\bmod p\)。这颗 \(q\) 的剩余群 \(p\) 部分恰有阶 \(p^{k_Q}\)，该剩余不能是 \(p^{k_Q}\) 次幂。这里张量中的除法可等价地在有限幂商中处理，因该处没有赋值项。

最后 \(\mathrm{Cl}(F_1)\{p\}^\omega=0\)，故若第一行也全部整除，\((p-1)e_\omega h\) 在模 \(p^{b_\omega}\) 次幂时是一个根单位 \(\zeta^a\)。在达到 \(k_Q\) 的 \(q\) 上其剩余强制 \(a=2\bmod p\)，在达到 \(k_R\) 的 \(r\) 上，(H102) 给 \(a=0\bmod p\)。这证明 (H104)。于是 \(\Delta\) 作用在实际 \(\operatorname{div}(h)\) 上的 \(\mathbf Q_p\) 线性张成空间含全部奇特征，维数为 \((p-1)/2\)。普通类群只出现在精确的模幂界中。[原类群的 \(\omega\) 分量](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md#relative-genus-classes-and-the-original-omega-component) · [Herbrand 定理，Sharifi 定理 2.2.3](https://www.math.ucla.edu/~sharifi/misc/aws-iwasawa.pdf#page=14)

因此一个纯整数的反证出口是从同一费马点推出第一行所有 \(S_\ell(\omega)\) 被 \(p^{b_\omega}\) 整除，或对 \(\omega^{-1}\) 推出全部行被 \(p^{k_Q}\) 整除。两行只涉及前两个圆分值的原始有理素数及重数。现有三份规范 Fermat 因子的理想 \(p\) 次幂分解仅控制原坐标支撑；要利用它还须约束这里坐标以外的 \(\ell\)。[原曲线及其圆分值的分离](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#separating-two-cyclotomic-values-on-the-fermat-curve)

<a id="six-integers-for-the-bottom-correction"></a>

**将底层检验写成六个坐标支撑以外的整数。** 置 \(g_i=|t_i|,\ U=\prod_i g_i,\ w=S/U\)，并定义整数多项式
\[
 W_p(X,Y)=\frac{(X+Y)^p-X^p-Y^p}{pXY(X+Y)} .
\]
因为 \(p\) 为奇素数，二项式混合系数都被 \(p\) 整除，且约去 \(XY\) 后在 \(Y=-X\) 为零。令 \(F_i=W_p(a_j,a_k)/w,\ H_i=p^{-(1-J_i)}\Phi_{p^2}(A_i,B_i)\)。则
\[
 \Phi_p(A_i,B_i)=p^{1-J_i}R_jR_k F_i,\qquad
 F_i\equiv F_j\bmod U,\qquad
 (F_1F_2F_3H_1H_2H_3,\,p S a_1a_2a_3)=1.                              \tag{H105}
\]
确实 \(g_i^{p-1}\Phi_p(A_i,B_i)=(a_i^p+L_i^p)/S\)。代入 \(a_i^p=-a_j^p-a_k^p,\ |L_i|=g_i^p/\delta_i\) 以及 \(a_ja_kL_i>0\) 得第一式。专题中的尖点计算表明 \(R_jR_k\) 在该整数中恰按原重数出现，\(p\) 的精确赋值为 \(1-J_i\)。故 \(F_i,H_i\) 都是正整数；检查其余坐标素及 \(S\) 上素如 (H104) 即得互素性。多项式 \(W_p(X,Y)\) 等于 \((X^p+Y^p+Z^p)/(pXYZ)\) 在 \(Z=-X-Y\) 的限制，因此替换 \(X\) 为 \(-X-Y\) 保持其值。由 \(a_i+a_j+a_k=S\)，三个 \(W_p(a_j,a_k)\) 两两模 \(S\) 相同，除以共同的 \(w\) 得第二式。

六个整数的任意两个的公因子均整除只依赖于 \(p\) 的有效整数
\[
 E_p^{(2)}=E^*_{p,1,1}E_{p,2,1}E_{p,2,2}.
\]
交叉边用专题的两个固定层的结式；同边的两层在 \(p\) 以外因剩余阶不同而互素。因此在每个 \(\ell\nmid E_p^{(2)}\) 上，(H104) 的非空行只包含六整数中一项的真实重数乘一个单位。对 \(\ell\mid E_p^{(2)}\) 须保留所有实际标记。该分离没有推出每一行在所需模数下都消失；它把需要另找的整数约束限定到明确的因子及有限的交叉素。[有效结式与尖点重数](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#separating-two-cyclotomic-values-on-the-fermat-curve)

<a id="which-small-powers-give-the-bottom-norm"></a>

### 17.3 哪些小幂会保留已证范数

仍在 (H103) 的两种情形及其共同底层，令 \(P_n=\prod_iY_{x_i^n}(\zeta_p)\)，\(1\le n\le p\)。将这有限多个乘积及共轭同时列入 §17 的选域，使同一个 \(M_1\) 足以比较它们。以 \([P_n]\) 表示主分式理想 \((P_n)\) 的范数原像在 \(Q_1\) 中的类。则 \(P_1=G_0,\ P_p=G_1\)，并且
\[
 [P_n]=Y_1+\sigma_{n^{-1}}d,\qquad
 e_\omega[P_n]=(1-n^{-1})Y_1\quad(1\le n<p),\qquad
 [P_p]=Y_1.                                                            \tag{H106}
\]
其中 \(n^{-1}\) 取模 \(p\) 的逆。在 \(q_s\) 上仍用 (H102) 的 \(\xi,A\)。两个比值取 \(n\) 次幂后，其剩余为 \(\xi^n,\xi^{-n}\)。对标记 \(\zeta=\xi^n\)，二者的一阶展开为 \(\xi^n(1-nA)+O(A^2)\) 和 \(\xi^{-n}(1+nA/\xi)+O(A^2)\)。因 \(q_s>p>n\)，两处被约去的重数仍是 \(v_{q_s}(A)\)；约去后的两个因子乘积为 \(\xi\bmod q_s\)。逆标记交换两条边。其余标记两个因子互逆。因此 \(P_n/G_1\) 在六处的剩余与 \(\sigma_{n^{-1}}h\) 相同；在根素处两者都为一。选辅助素如 (H103)，即得第一式。投影后用 \(e_\omega d=-Y_1\) 即得第二式。

因此 \(1\le n\le p\) 中，已证的 \(\omega\) 加权主理想范数只在 \(n=1\) 通过。对 \(1\le n<p\)，又有 \(P_nP_{p-n}/P_p^2\in N_{M_1/F_1}(M_1^\times)\)，因为两个修正互为共轭逆元的剩余相消，在全部原始分歧素均为一。特别可改用平方输入测试一个独立的整数推论：若原费马分解能迫使 \(e_\omega[P_2]=0\)，也将与 \(e_\omega[P_2]=Y_1/2\ne0\) 矛盾。仅将三个参数换幂所得的类关系已由 (H106) 算尽。

<a id="jacobi-sums-on-the-three-second-layer-values"></a>

## 18. 三个二层圆分值本身的重数与原余因子的反向检验

取第一或第二情形的假想本原整数点，\(p\ge37\)，在 \(K=\mathbf Q(\zeta)\)，\(\zeta=\zeta_p,\ \pi=1-\zeta\) 中工作。沿用 (H105) 的 \(x_i=A_i/B_i=-a_i/L_i,\ L_i=S-a_i,\ S=\sum a_i,\ J_i=[p\mid a_i],\ J=\sum_iJ_i\)。每边任选 \(q_s\mid R_s\)，三颗素互异。令 \(k_s=v_p(q_s-1)\)。每颗余因子素均为一模 \(p^2\)，故 \(k_s\ge2\)。对任意独立选择的 \(b_i\ge2\)，置 \(N_i=p^{b_i-1}\) 及 \(M_i=p^{-(1-J_i)}\Phi_{p^{b_i}}(A_i,B_i)\)。特别可同时取 \(b_i=2,\ M_i=H_i\)。取 \(m_{\ell i}=v_\ell(M_i)\)。在非空项，\(\ell\equiv1\bmod p^{b_i}\) 且 \(x_i^{N_i}\bmod\ell\) 有阶 \(p\)。以下矩阵的列对应三个整数，秩与普通类群的总秩无关。[原素的分裂与重数](FERMAT_SINGLE_COFACTOR_JACOBI_LOGARITHMS.md) · [此前须从较高层起算的三素结果](OUTER_QUOTIENT_IDEAL.md#distinct-primes-at-the-original-power)

**一个不含单位歧义的乘积。** 对每颗分裂素 \(\ell\) 选 \(\gamma_\ell\in\mathbf F_\ell^\times\) 有阶 \(p\)。将 \(\chi_\ell:\mathbf F_\ell^\times\to\mu_p(K)\) 定为在 \(\zeta\mapsto\gamma_\ell\) 处约化成 \(u\mapsto u^{(\ell-1)/p}\) 的字符，在零处置零。写 \(d_{\ell i}\in\mathbf F_p^\times\) 使 \(x_i^{N_i}\equiv\gamma_\ell^{d_{\ell i}}\)。令 \(\sigma_a\zeta=\zeta^a,\ \Theta=\sum_{a=1}^{p-1}a\sigma_a^{-1}\)，\(J(\chi,\psi)=\sum_x\chi(x)\psi(1-x)\)。定义
\[
 U_\ell=\prod_{t=1}^{p-2}
 \frac{J(\chi_\ell^{-t},\chi_\ell^{-1})}
      {\overline{J(\chi_\ell^{-t},\chi_\ell^{-1})}},\qquad
 Z_i=(-1)^{1-J_i}\zeta^{J_i}Y_{x_i^{N_i}}(\zeta).
\]
则在 \(K^\times\) 中有精确等式
\[
                 Z_i^\Theta=\prod_{\ell\mid M_i}
           (\sigma_{d_{\ell i}^{-1}}U_\ell)^{m_{\ell i}} .             \tag{H107}
\]

证明取 \(g_\ell=-\sum_{x\ne0}\chi_\ell^{-1}(x)\zeta_\ell^x\)。由 Gauss 和乘积公式 \(U_\ell=(g_\ell/\bar g_\ell)^p\)，且 \(g_\ell^p\in K,\ g_\ell\bar g_\ell=\ell\)。\(\bar{\phantom g}\) 是复共轭。对 \(\mathfrak l_d=(\ell,\zeta-\gamma_\ell^d)\)，将 \(\zeta_\ell=1+T\) 展开。在 \(d=1,\ldots,p-1\) 时，模 \(\mathfrak l_d\) 首个非零系数的次数恰为 \(d(\ell-1)/p\)。事实上各系数为 \(-\sum_{x=1}^{\ell-1}\chi_\ell(x)^{-1}\binom{x}{j}\)，在剩余域中按单项式求和即得。较早的系数被 \(\ell\) 整除，其 \(T\)-赋值至少为 \(\ell-1\)。故 \(v_{\mathfrak l_d}(g_\ell^p)=d\)，即 \((U_\ell)=(\mathfrak l_1/\bar{\mathfrak l}_1)^\Theta\)。又有 \(g_\ell\equiv1\bmod\pi\)，所以 \(U_\ell\equiv1\bmod\pi^2\)。Gauss 与 Jacobi 和的通用乘积公式另可对照 mathlib 中带本原加法字符假设的定理。[Conrad 的证明](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf) · [mathlib 固定版本，定理原文](https://github.com/leanprover-community/mathlib4/blob/81afe3a0946c01d15986110352287a067ed4f2e4/Mathlib/NumberTheory/JacobiSum/Basic.lean#L341-L350)

每颗 \(\ell\mid M_i\) 在 \(Z_i\) 的除子中给 \(m_{\ell i}(\mathfrak l_{d_{\ell i}}-\bar{\mathfrak l}_{d_{\ell i}})\)，野素赋值相消。非野边 \(x_i\equiv1\bmod p\)，\(x_i^{N_i}-1\in p^2\mathbf Z_p\)，从 \(Y_y+1=(1+\zeta)(1-y)/(1-\zeta y)\) 得 \(Z_i\equiv1\bmod\pi^2\)；野边 \(v_p(x_i)<0\)，用 \(Y_yY_{1/y}=1\) 得同一结论。于是 (H107) 两端理想相同，各复嵌入的绝对值为一，其商为单位根。只有一在 \(K\) 中等于一模 \(\pi^2\)，得证。

**在原素 \(q_s\) 上读取全部外素。** 固定 \(z_s\in\mathbf F_{q_s}\) 有阶 \(p\)，取满同态 \(\log_s:\mathbf F_{q_s}^\times\to\mathbf Z/p^{k_s}\) 使 \(\log_s z_s=p^{k_s-1}\)。对 \(D\in K^\times\) 在 \(q_s\) 之上处处为单位，记 \(D(z_s^a)\) 为相应约化。令 \(\omega\) 为 Teichmüller 特征，置
\[
 C_{s\ell}=\frac1{p-1}\sum_{a=1}^{p-1}\omega(a)^{-1}\log_s U_\ell(z_s^a),
 \qquad D_{\ell i}=\omega(d_{\ell i})^{-1}m_{\ell i}
\]
并在空项取 \(D_{\ell i}=0\)。两种情形都满足
\[
                \sum_{\ell} C_{s\ell}D_{\ell i}
             \equiv-(\mathbf1_{s=i}+J_i)p^{k_s-1}\pmod {p^{k_s}}.     \tag{H108}
\]
左端系数由两个有限域中的运算确定。共轭 \(\sigma_{d^{-1}}\) 使投影后的对数乘 \(\omega(d)^{-1}\)。在 \(q_s\) 上，\(x_s=0\)，另外两个比值有阶 \(p\)，故 \(Z_i\) 的剩余为 \((-\zeta)^{J_i+\mathbf1_{s=i}}\)。\(\Theta\) 对 \(\mu_p\) 的标量是 \(\sum_a a\,a^{-1}=-1\bmod p\)。这就证明 (H108)，包括对角线的符号。

令 \(K_0=\max_s k_s\)。三个不同的有理素数可配给三边，使
\[
 \ell_i\mid M_i,\qquad v_p(m_{\ell_i i})<K_0,\qquad
 \sum_i v_p(m_{\ell_i i})\le\sum_s(k_s-1).                            \tag{H109}
\]
可将 \(p^{K_0}\mid m_{\ell i}\) 的所有项置零，再把 \(C,D\) 提升到 \(\mathbf Z_p\)。乘积矩阵第 \(s\) 行除以 \(p^{k_s-1}\) 后模 \(p\) 为 \(-(\mathbf1_{s=i}+J_i)_i\)，行列式模 \(p\) 为 \(-(1+J)\)，在两种情形都非零。对 \(CD\) 用 Cauchy–Binet 公式，必有三颗不同素对应的 \(D\) 子式赋值至多为右端之和。展开这个子式的一个排列项即得 (H109)。单看第 \(i\) 个对角元还得到，对任意 \(q\mid R_i\)，\(M_i\) 自身绝非整数 \(p^{v_p(q-1)}\) 次幂。这个逐边结论无须排除任何交叉素；(H109) 同时给出互异性。

未取幂的三个因子也可在同一行比较。以 \(d_{\ell i}^{(0)}\) 标记 \(x_i\bmod\ell\)，令 \(D_\ell^{(0)}=\sum_{i:\ell\mid F_i}\omega(d_{\ell i}^{(0)})^{-1}v_\ell(F_i)\)。由 (H102)、(H105)，归一化 \((-1)^{3-J}\zeta^J G_0\) 的除子只留下这三项。它在野处一模 \(\pi^2\)。在 \(q_s\) 上除公共符号外通常为 \(\zeta^{J+1}\)，另两处为 \(\zeta^{J+2}\)。加权平均把后两项的额外贡献化为 \(2/(p-1)\equiv-2\bmod p\)，再作用 \(\Theta\) 得
\[
                 \sum_\ell C_{s\ell}D_\ell^{(0)}
                        \equiv(1-J)p^{k_s-1}\pmod {p^{k_s}}.
\]
取全体 \(b_i=2\) 并减去 (H108) 的三列和，差是 \(2p^{k_s-1}\)。因此 (H104) 对 \(\omega\) 的界可由 \(b_\omega\) 加强到 \(k_Q=\min_{q\mid\prod R_s}v_p(q-1)\)，不用根素的深度。第一情形单独的下层行亦非零，第二情形下层行在每颗 \(q\) 都为零。三项 \(F_i\) 中二次型与 Cauchy–Mirimanoff 剩余因子的完整分解及其较强的公因子界已有专证。[三个二元型，式 (2)–(5)](FERMAT_COORDINATE_SUM_AND_EXTERIOR_FACTORS.md)

<a id="original-cofactors-tested-on-the-second-layer-primes"></a>

### 18.1 把三个原费马因子的 \(p\) 次幂理想分解代回同一批外素

式 (H108) 的首位有一个较简单的读法。记 \(u_s=(q_s-1)/p^{k_s}\) 且 \(\chi_\ell(q_s)=\zeta^{h_{s\ell}}\)。则 \(C_{s\ell}\equiv2u_s^{-1}h_{s\ell}\bmod p\)。确实，在 \(q_s\) 上，算术 Frobenius 固定 \(K\)，将 \(g_\ell/\bar g_\ell\) 乘以 \(\chi_\ell(q_s)^2\)。对其 \(p\) 次幂取 \((q_s-1)/p\) 次方，再用 \(\log_s(z_s)=p^{k_s-1}\)，即得未投影的首位。换共轭时此位随 \(a\) 同乘，投影后仍为原值。因 \(k_s\ge2\)，(H108) 的对角和首位为零，其第 \(k_s\) 位非零。

反方向固定循环排列 \((s,j,k)\)，置 \(B_s^0=(a_j+\zeta a_k)/(a_j+\zeta^{-1}a_k)\)。乘以唯一的 \(\mu_{2p}\) 元使其一模 \(\pi^2\)，所得记为 \(B_s^{\rm lin}\)。该归一化存在，因为原商模 \(\pi\) 是 \(1\) 或 \(-1\)，且 \(\mu_p\) 映满 \((1+\pi)/(1+\pi^2)\)。对**全部** \(q\mid R_s\) 写 \(-a_j/a_k=\gamma_q^{d_{sq}}\bmod q,\ e_q=v_q(R_s)\)，定义 \(K\) 中的元素和定义在与 \(R_s\) 互素的整数上的字符
\[
 T_s=\prod_{q\mid R_s}(\sigma_{d_{sq}^{-1}}U_q)^{e_q},\qquad
 \lambda_s(t)=\prod_{q\mid R_s}\chi_q(t)^{\,2d_{sq}^{-1}e_q}.
\]
原分解 \((a_j^p+a_k^p)/L_s=p^{J_s}R_s^p\) 给
\[
 T_s^p=(B_s^{\rm lin})^\Theta,\qquad
 \lambda_s(\ell)\bmod\mathfrak l=((B_s^{\rm lin})^\Theta\bmod\mathfrak l)^{(\ell-1)/p^2},
 \qquad
 \prod_{\ell\mid M_i}\lambda_s(\ell)^{m_{\ell i}}
                    =\lambda_s(p)^{\,J_i-\mathbf1_{s=i}}.             \tag{H110}
\]
中式适用于每个 \(\ell\equiv1\bmod p^2,\ \ell\nmid R_s\) 和每颗 \(\mathfrak l\mid\ell\)（取 \(\ell\ne p\)）。第一式用的是原素 \(q\) 在指定线性因子中的完整重数 \(p e_q\)；(H107) 的理想比较及野处归一化给出元素等号。中式对各 \(q\) 在 \(\ell\) 处对相应 Gauss 和商施 Frobenius，其作用标量为 \(\chi_q(\ell)^{2d_{sq}^{-1}}\)。故 \(\lambda_s(\ell)\) 在 \(K\) 中独立于 \(\mathfrak l\)。末式只须在每颗 \(q\mid R_s\) 计算
\[
 M_i\equiv p^{J_i-\mathbf1_{s=i}} B_i^{\varphi(p^{b_i})}\pmod q .
\]
这里 \(B_i\) 是 \(x_i\) 的整数分母，其指数是 \(p\) 的倍数。两种情形均有 \(\lambda_s(p^{1-J}\prod_iM_i)=1\)。这个恒等式检验了实际旧因子和全部新素；它与 (H108) 中 \(- (1+J)p^{k_s-1}\) 的三列和采用不同字符。

还可在不分解 \(R_s\) 的情况下计算末式的常数。写
\[
 c_s=\frac{(B_s^{\rm lin})^\Theta-1}{p\pi^p}\bmod\pi,\qquad
                              \lambda_s(p)=\zeta^{-c_s}.               \tag{H111}
\]
在 \(K(\mu_{\prod_{q\mid R_s}q})\) 中，取 \(T_s\) 的由上述 Gauss 和商给出的 \(p\) 次根 \(\beta\)。它一模 \(\pi\)，在 \(K_\pi\) 的一个不分歧扩张内。写 \(\beta=1+\pi t\)；因为 \(p/\pi^{p-1}\equiv-1\bmod\pi\)，有 \(T_s\equiv1+\pi^p(t^p-t)\bmod\pi^{p+1}\)。再取 \(p\) 次幂即得 \(c_s=\bar t^p-\bar t\)，这里的横线仅表示剩余类。野素的不分歧 Frobenius 将 \(\beta\) 乘以 \(\lambda_s(p)\)，而其商模 \(\pi^2\) 是 \(1+\pi(t^p-t)\)，证得 (H111) 的符号。第二情形 \(h=v_p(a_w)\ge3\) 时三个 \(c_s\) 全为零。含野坐标的坐标对约去单位根后，原商与一的差有深度至少 \((p-1)h+1\)，由 \(a_w/a_j\in p^h\mathbf Z_p\) 及 \(\zeta-\zeta^{-1}\in\pi O_K\) 即得。剩下的一对满足 \(v_p(L_w)=ph-1\)，从 \(a_j+\zeta a_k=L_w-\pi a_k\) 知深度至少为 \((p-1)(ph-1)-1\)。两界均大于 \(2p-1=v_\pi(p\pi^p)\)。故第二情形中全部九个反向乘积都为一。[野坐标的已证深度](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

<a id="local-points-with-prescribed-jacobi-readings"></a>

### 18.2 标记整点的局部条件与更高一位

以下给出逐素办法的界限。固定 \(p\ge37,\ r\ge1\) 和一条边。有一个只依赖这些选择的有限坏素集。对集外任意有限多个不同的 \(q_s\equiv1\bmod p^2\)，每组指定的 \(C_{s\ell}\in\mathbf Z/p^{k_s}\) 都由正密度的有理素 \(\ell\) 实现，可同时要求 \(\ell\) 在任意事先指定的有限阿贝尔数域中完全分裂，包括 \(\ell\equiv1\bmod\prod_s q_s\)。每颗 \(\ell\) 在适当标记下有一个本原 \(\mathbf Z_\ell\) 费马点。所选边在二层圆分值的重数可任给为 \(m\ge1\)，其余五项在该素的重数全为零。三条线性和的四种标记都能开根，所有原线性因子 \(a_j+\zeta^d a_k\) 的单位值也能在该处开 \(p^r\) 次根。这里的 \(q_s\) 是指定的检验素。

证明的几何部分使用 (11) 的二层纤维 \((u,1-u,-\eta)\)，其中 \(\eta^p=\zeta,\ u^p+(1-u)^p=\zeta\)。在此点所有坐标、线性和及原费马线性因子均非零，其余两边不取 \(p\) 或 \(p^2\) 阶值。取正规数域 \(L/\mathbf Q\)，包含该点、所需的单位根及上述全部非零因子和带标记线性和的 \(p^r\) 次根。将 \(L\) 的分歧素及纤维的坏约化素排除即可。[简单纤维和两边分离](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#separating-two-cyclotomic-values-on-the-fermat-curve)

算术部分取模数 \(\pi^2\prod_s q_s\) 的射线 \(p\)-类群在 \(\omega\) 上的分量。由射线正合列、\(\mathrm{Cl}(K)\{p\}^{\omega}=0\) 及整体单位奇部的 \(p\) 部分为 \(\mu_p\)，此分量为
\[
 \big(C_p\oplus\bigoplus_s C_{p^{k_s}}\big)/
       \langle(1,(p^{k_s-1})_s)\rangle
                  \ \simeq\ \bigoplus_s C_{p^{k_s}}.                 \tag{H112}
\]
第一坐标来自 \(\pi^2\)，其余坐标是分裂素的剩余群取 \(\omega\) 投影后在选定标记上的对数。每颗 \(q_s\) 的惯性生成自己的整个直和项。记对应的、在 \(\mathbf Q\) 上正规的射线域为 \(E\)。因 \((U_\ell)=(\mathfrak l_1/\bar{\mathfrak l}_1)^\Theta,\ U_\ell\equiv1\bmod\pi^2\)，在将剩余类送到主理想的约定下，\(C_{s\ell}\) 正是 \(\mathfrak l_1\) 的射线坐标乘 \(2\sum_a a\omega(a)^{-1}\)，此数模 \(p\) 非零。若 \(A/\mathbf Q\) 为指定的有限阿贝尔域，则 \(LA/\mathbf Q\) 在 \(q_s\) 的惯性嵌入 \(1\times\mathrm{Gal}(A/\mathbf Q)\)，因此在中心。在 \(E\cap LA\) 上这些惯性一方面在中心，另一方面被复共轭反演，奇数阶迫使它们都消失。(H112) 遂给 \(E\cap LA=K\)。用切博塔廖夫定理指定 \(E/K\) 的向量并固定 \(LA\)，在所得素上选相应标记 \(\gamma_\ell\)。把第三坐标改为 \(-\eta+\ell^m\)，用 Hensel 引理提升另外两个坐标及全体单位根式，就得到所称的准确重数。三个输入可换序。[原类群分量](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md#relative-genus-classes-and-the-original-omega-component) · [局部提升及重数](NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#maximal-symbols-on-one-layer)

一个小指数核验为 \(p=5,\ q=101,\ \ell=60601\)。取最小正原根来选两边的标记及对数，得到 \(\chi_\ell(q)=\chi_q(\ell)=1,\ C_{q,\ell}=10\bmod25\)。在 \(\mathbf F_\ell\) 取 \((11781,48821,34668)\)，三个线性和为 \((22888,46449,1)\)，原费马等式成立，标记 \((1,5,1)\) 能开根。三个 \(x_i\) 的阶为 \(30300,60600,25\)，第三项用 \(\eta=25933\)，有 \(\eta^5=\gamma_\ell\)。前述纤维导数为 \(50580\bmod\ell\)，故该标记下任意正重数均可提升。这个数例只核验所列一套标记；一般定理由 (H112) 给出。[Jacobi 和与原重数复算](verify_moving_root_obstructions.py)

因此一条余因子素与一颗外素之间，即使两个方向的普通 \(p\) 次符号均为一，并保留这些局部开根条件，仍可有非零的更高一位。全局反证可集中到同一整点的全部 \(M_i\) 上，例如只需独立迫使 (H108) 的一个对角和为零。(H110)–(H111) 已给出原理想 \(p\) 次幂分解在反方向的完整乘积；尚缺把三条原等式同时用于实际支撑及其重数的进一步关系。

<a id="recovering-a-coordinate-ratio-from-one-marked-external-value"></a>

### 18.3 由一条别边的完整外素乘积恢复原坐标

第一、第二情形均取 \(p\ge37\)，不预设高度。在 (H107) 中以 \(\mathcal J_i\) 记右端。固定 \(s\ne i\)，\(k\) 为剩余下标。给定**未标记的** \(R_s\) 及边 \(i\) 的全部 \((\ell,d_{\ell i},m_{\ell i})\)，已足以恢复有符号比 \(a_s/a_k\)；计算 \(\mathcal J_i\) 只须保留模 \(R_s^3\) 的精度。若给定情形及相应的野坐标，便可唯一恢复整个本原整数三元组，至多差同时变号。这是实际点的必要条件。

令 \(N=N_i,\ u=a_s/a_k\)。在 \(q^e\Vert R_s\) 处 \(v_q(u)=e\)。原整数等式以及 \(p\mid N\) 给出一个不含单位根选择的**有理等式**
\[
 x_i^N=\psi_N(u),\qquad \psi_N(U)=\frac{(1+U^p)^{N/p}}{(1+U)^N}.
\]
令 \(f(U)=(-Y_{\psi_N(U)}(\zeta))^\Theta\)，群环只作用于系数。由 (H107) 得 \(f(u)=\mathcal J_i/((-\zeta)^{J_i})^\Theta\)。在每个 \(q\) 上方，\(f\) 在 \(U=0\) 的分母为单位，\(f(0)=1\)，并且
\[
 f'(0)=-N\,T,\qquad
 T=\sum_{a=1}^{p-1}a\,\frac{1+\zeta^{a^{-1}}}{1-\zeta^{a^{-1}}}.
\]
每颗 \(q\mid R_s\) 至少有一个标记使 \(T\) 为单位。事实上 \(1/(1-\zeta)=-p^{-1}\sum_{d=1}^{p-1}d\zeta^d\)，所以表示 \(T\) 的次数不超过 \(p-1\) 的多项式中，一次项与 \(p-1\) 次项的系数之差为 \(-2p^{-1}\sum_a a(2a-p)=-(p-1)(p-2)/3\)。它在 \(q>p\) 处是单位。若所有标记值为零，该多项式模 \(q\) 必为 \(\Phi_p\) 的常数倍，系数之差将为零。

同边也有精确重数。在 \(q^e\Vert R_s\) 的所有标记中取最小赋值，有
\[
 \min_{\mathfrak q\mid q}
 v_{\mathfrak q}\!\left(\frac{\mathcal J_i}
 {((-\zeta)^{J_i+\mathbf1_{s=i}})^\Theta}-1\right)
  =
 \begin{cases}p^{b_i-1} e & i=s,\\ e & i\ne s.\end{cases}             \tag{H113}
\]
别边用上述一阶项。同边 \(x_s=A_s/B_s\) 的赋值为 \(e\)，除去常数后将 \(Y_y/\zeta=(1-\zeta^{-1}y)/(1-\zeta y)\) 在 \(y=0\) 展开。其群环乘积的一次系数是 \(\sum_a a(\zeta^{a^{-1}}-\zeta^{-a^{-1}})\)；写成 \(\zeta^d\) 的多项式，常数为零且有系数为一，故不可能在全部标记上被 \(q\) 整除。这就得到第一行。

在别边选一个 \(T\) 可逆的标记，将 \(\zeta\) 提升至模 \(q^{3e}\) 的唯一相应单位根。设 \(X=\mathcal J_i/((-\zeta)^{J_i})^\Theta-1,\ A=f'(0),\ B=f''(0)/2\)，均取于此标记。有
\[
             u\equiv A^{-1}X-B A^{-3}X^2\bmod q^{3e}.                \tag{H114}
\]
这是把 \(X=A u+B u^2+O(u^3)\) 反解到二次。对全部 \(q\mid R_s\) 用中国剩余定理，得到 \(a_s/a_k\bmod R_s^3\)。写 \(H=\max_i|a_i|\)，有 \(H^{p-1}\le2pR_s^p\)：若 \(a_s\) 是负坐标，则用 \(R_s^p=H^p/(p^{J_s}(x+y))\)；若 \(a_s\) 为正，则用 \(R_s^p=(H^p-t^p)/(p^{J_s}(H-t))\)，其中 \(t\) 为另一个正坐标。取 \(H_0=(2pR_s^p)^{1/(p-1)}\)。因为 \(R_s\) 有素因子 \(q\equiv1\bmod p^2\)，且 \(p\ge37\)，有 \(R_s^{(p-3)/(p-1)}>2(2p)^{2/(p-1)}\)，即 \(2H_0^2<R_s^3\)。两个分子、分母绝对值不超过 \(H_0\) 的既约分数若给同一剩余，其交叉行列式被 \(R_s^3\) 整除而绝对值小于该数，故二者相等。分母在 \(R_s\) 处可逆，本原性遂唯一给出 \((a_s,a_k)\) 至多差同时变号。最后 \(t_s=-a_s/R_s,\ a_i=t_s^p/p^{J_s}-a_k\)，所以第三坐标也已确定。[完整根的符号及坐标高度](FERMAT_COORDINATE_SUM_AND_EXTERIOR_FACTORS.md) · [恢复的有限精度复算](verify_moving_root_obstructions.py)

对同一个 \(R_s\) 分别用另两条边作 (H114)，两次所得的 \(a_s\) 必相同（选定共同符号后），三个坐标还须给出另两份指定的完整余因子和外素乘积。这个条件比较全体素幂上的同一个小有理数。(H112) 说明各素单独可实现；尚须排除在三次轮换中都给出同一非零本原整数点的数据。

<a id="recovering-the-original-ideal-marking-from-two-leading-terms"></a>

**两条外边的首项给出原线性理想的标记。** 固定循环顺序 \((s,j,k)\)。给定没有标记的 \(R_s\)，用另两条边的 \(\mathcal J_j,\mathcal J_k\)，所需的公共模数还可以降到 \(R_s\operatorname{rad}(R_s)\)。对每个 \(q^e\Vert R_s\)，选同一个使 \(T\) 为单位的标记，取 \(X_i=\mathcal J_i/((-\zeta)^{J_i})^\Theta-1\)。两项 \(X_j/q^e,X_k/q^e\) 都是单位。定义
\[
 \rho_{sq}=-\frac{N_k(X_j/q^e)}{N_j(X_k/q^e)}\bmod q .
 \qquad
 \rho_{sq}=-a_j/a_k\bmod q,\qquad
 -a_j/a_k\equiv\widehat\rho_{sq}\pmod{q^{pe}},
 \quad \widehat\rho_{sq}^{\,p}=1\pmod{q^{pe}}.                       \tag{H115}
\]
事实上，(H113) 的两个一次项分别是 \(-N_jT\,a_s/a_k\) 和 \(-N_kT\,a_s/a_j\)，取比后消去了 \(T\) 及 \(a_s\)。所以 \(\rho_{sq}\) 与所选单位标记无关，其阶恰为 \(p\)，因为 \(q\mid R_s,\ q\nmid L_s a_k\)。又有精确等式 \((-a_j/a_k)^p=1+(a_s/a_k)^p\)，右边一模 \(q^{pe}\)。Hensel 引理给出 (H115) 中唯一提升所取的 \(\rho_{sq}\) 的根。对所有 \(q\) 合并得到 \(-a_j/a_k\bmod R_s^p\)；上述 \(2H_0^2<R_s^3\) 已足以唯一恢复有界既约分数。按共同符号取得 \(a_j,a_k\) 后，检验 \(p^{J_s}(a_j+a_k)=t_s^p\) 并取 \(a_s=-R_st_s\)。

这也从外边给出了 (H110) 中所有原标记 \(d_{sq}=\log_{\gamma_q}\rho_{sq}\)，因而确定原字符 \(\lambda_s\) 和原理想乘积 \(T_s\)。若同一个 \(R_s\) 上从这两项读出的阶、共同标记下的比值、提升分数的高度和线性根均通过，得到的整点仍须与另两个 \(R_s\) 的恢复结果一致，并产生原来给定的全部带标记素因子。排除这种循环相容性仍是两种情形的共同缺口。[有限精度及两条外边首项复算](verify_moving_root_obstructions.py)

<a id="one-rational-trace-on-all-three-original-cofactors"></a>

### 18.4 三个未标记余因子对同一个有理迹的约束

令 \(P_i=p^{J_i}R_i^p=(a_j^p+a_k^p)/(a_j+a_k)\)， \(W_i=\mathcal J_i/((-\zeta)^{J_i})^\Theta\)，并以 \(f_N\) 表示 (H114) 中指数为 \(N\) 的函数。已有的原坐标定理从 \(P_j/P_k\) 读出 \(-a_j/a_k\bmod q\)。它还证明只要素幂子积 \(S\mid R_s\) 满足 \(S^p>2H_0^2\)，在 \(S\) 上给出的原标记就足以重构坐标。将 (H115) 用于这个子积，就能从两条外边提供旧定理所需的输入。[原余因子定理，第 4、6 节及式 (8)–(11)](FERMAT_DIRECTED_SYMBOL_REALIZATION_AND_COFACTOR_LATTICE.md)

在两种情形下，三份 \(R_i\) 和野坐标位置还能独立预言外边乘积模 \(R_s^p\) 的值。令 \(\tau=P_j/P_k\)。在每个 \(q^e\Vert R_s\)，取模 \(q^{pe}\) 的唯一 \(p\) 次单位根 \(\xi_s\)，要求 \(\xi_s\equiv\tau\bmod q\)，再合并。置
\[
 U_s=\frac{\xi_s-\tau}{1+\tau}\bmod R_s^p,\qquad
 W_j\equiv f_{N_j}(U_s),\qquad
 W_k\equiv f_{N_k}(-U_s/\xi_s)\pmod{R_s^p}.                          \tag{H116}
\]
这里及以下，代数数的同余在模数诸素处的局部环中取。证明中写 \(u=a_s/a_k,\ r=-a_j/a_k\)，则 \(r^p=1+u^p,\ \tau=r^p(r-u)/(1+u)\)。由 \(r\equiv\xi_s\bmod q^{pe}\) 得 \(u\equiv U_s\bmod q^{pe}\)，且 \(1+\tau\) 是单位，因为 \(\xi_s\bmod q\) 的阶为奇素数 \(p\)。代入 (H113) 前的恒等式即得。左侧可由外素的 Jacobi 和及重数独立计算。

**一个在三份余因子上均恰好消去两次的有理数。** 取三条边同一 \(N=p^{b-1},\ b\ge2\)，特别可取 \(N=p\)。置 \(V=\prod_iR_i,\ c_N=N(p-1)(p-2)/3\)，并令
\[
 E_N=\frac1p\operatorname{Tr}_{K/\mathbf Q}\!\left[
 (\zeta^{-1}-\zeta)\sum_i P_i(P_j+P_k)^2(W_i-W_i^{-1})\right],
 \qquad \{j,k\}=\{1,2,3\}\setminus\{i\}.
\]
对每个循环顺序 \((s,j,k)\) 和每个 \(q^e\Vert R_s\) 同时有
\[
 E_N\equiv c_N P_jP_k^2(1+\xi_s^{-1})(a_s/a_k)^2
                \pmod{q^{3e}},\qquad
 v_q(E_N)=2e,\qquad
 \gcd(|\operatorname{num}E_N|,V^m)=V^2\quad(m\ge2).                 \tag{H117}
\]
\(E_N\) 无需知道原坐标，即可从三份未标记的 \(R_i\) 和三个带标记外素乘积写出。右端的 \(a_s/a_k\) 可换成 (H116) 的 \(U_s\)。特别地，在 \(q\) 处，\(E_N/V^2\) 与 \(c_N(P_j+P_k)\) 属于同一非零平方类。

为证，设 \(f_N(U)=1+A U+B U^2+O(U^3)\)，其中 \(A=-NT\)。代换 \(U'=-U/(1+U)\) 后，\(\psi_N(U')\psi_N(U)=1+O(U^p)\)；而 \(Y_yY_{1/y}=1\)。由 \(f_N(U')f_N(U)=1+O(U^p)\) 得 \(2B=A^2-A\)。于是
\[
 G(U):=f_N(U)-f_N(U)^{-1}=2A U-A U^2+O(U^3).
\]
在 \(q\mid R_s\)，第 \(s\) 项含 \(P_s\)，它在模 \(q^{3e}\) 下消失。其余两项之和模 \(q^{3e}\) 为 \(P_jP_k^2[G(u)+\tau G(-u/r)]\)。用 \(r=\xi_s+O(q^{pe})\) 和 \(\tau=\xi_s-(1+\xi_s)u+O(u^2)\) 得方括号为 \(A(1+\xi_s^{-1})u^2+O(u^3)\)。对任意 \(\sum_{d=0}^{p-1}c_d\zeta^d\)，线性泛函 \(p^{-1}\operatorname{Tr}((\zeta^{-1}-\zeta)\,\cdot\,)\) 等于 \(c_1-c_{p-1}\)。由 (H113) 的系数计算，它将 \(A\) 送到 \(c_N\)。因 \(q>p\)，这里除 \(u^2\) 外的因子均为单位，得到准确赋值。又 \(P_j/P_k\equiv\xi_s\bmod q\)，且 \(u/V\) 为单位，即得平方类结论。

这给出一项具体的共同反证目标：若能在同一整点独立证明任意一颗 \(q^e\Vert V\) 满足 \(v_q(E_p)>2e\)，就同时排除两种情形。(H116) 的局部展开本身给出准确的 \(2e\)。在 \(p=5,\ R=101\cdot151^2\) 的有限精度试算中，两个原标记分别为 \(36\bmod101,\ 8\bmod151\)，恢复的分数为 \(-16120307/11\)。在该局部模型的两处，\(E_p/q^{2e}\) 模 \(q^e\) 分别为 \(100,22170\)，均为单位。[有限精度复算](verify_moving_root_obstructions.py)

<a id="integer-numerator-and-the-primes-two-and-p"></a>

### 18.5 迹的整数分子及在 \(2,p\) 处的值

仍在第一或第二情形取相同的 \(N=p^{b-1},\ b\ge2\)。令 \(\Lambda(z)=p^{-1}\operatorname{Tr}_{K/\mathbf Q}((\zeta^{-1}-\zeta)z)\)，并置 \(D=(M_1M_2M_3)^{p-2}\)。对每条边，\(\Lambda(W_i)\) 的既约正分母**恰为** \(M_i^{p-2}\)。因而可取如下有符号整数：
\[
 \nu_i=M_i^{p-2}\Lambda(W_i),\qquad (\nu_i,M_i)=1,\qquad
 I_N=\frac{D E_N}{8V^2}
 =\frac1{V^2}\sum_i P_i\left(\frac{P_j+P_k}{2}\right)^2
                    \nu_i\!\prod_{h\ne i}M_h^{p-2}.
\]
在每个 \(q\mid R_s\)，\(I_N\) 是单位，且有普通二次剩余符号
\[
 \left(\frac{I_N}{q}\right)
     =\left(\frac{2c_N\,p^{1-J}(P_j+P_k)}q\right).                    \tag{H118}
\]

确实，\(\Lambda\) 是两个整系数之差，保持各素处的整性。若 \(\ell^m\Vert M_i\)，在 \(\ell\) 上方的全部 \(p-1\) 个标记中，(H107) 给 \(W_i\) 的赋值为 \(m(2a-p),\ 1\le a<p\)，次序由定向决定。最小值 \(-(p-2)m\) 只出现一次，且 \((\zeta^{-1}-\zeta)/p\) 在各标记均为单位，所以取迹保留这个最小赋值。其余素处整，得到分母断言。\(\Lambda(W_i^{-1})=-\Lambda(W_i)\)，每个 \(P_i\) 都是奇数，且 \(D\) 与 \(2V\) 互素，故 (H117) 及上式给 \(I_N\in\mathbf Z\)。在 \(q\mid R_s\)，(H110) 证明中的普通同余给出 \(D\) 和 \(p^{1-J}\) 属于同一平方类，因各 \(\varphi(p^b)\) 为偶数。与 (H117) 合并即得 (H118)，允许 \(M_i\) 之间有公共素因子。

写 \(S=\sum a_i,\ \epsilon_p=(-1)^{(p-1)/2}\)，两种情形都满足 \(I_N\) 为奇数。在 \(p\) 处有
\[
 \begin{array}{ll}
 J=0: & I_N/(N S)\in\mathbf Z_p,\qquad
 I_N/(N S)\equiv-\dfrac{(p-1)(p-2)}3\sum_i a_i^{-1}\pmod p,\\[4pt]
 J=1: & v_p(I_N)=1,\qquad I_N/p\equiv\epsilon_p\pmod p .
 \end{array}                                                          \tag{H119}
\]
在第一情形，若 \(\sum_i a_i^{-1}\ne0\bmod p\)，即有 \(v_p(I_N)=v_p(S)+b-1\)。

为算奇偶，取唯一偶坐标 \(a_s\)，设 \(u=a_s/a_k\)。由奇数次幂在 \(2\) 进单位上的因子分解，\(v_2(a_j+a_k)=p\,v_2(a_s)\)，故 \(a_j\equiv-a_k\bmod4\)。原整数等式于是给 \(P_j+P_k\equiv a_k^{p-1}((1+u)^{-1}+(1-u)^{-1})\equiv2\bmod4\)。另外两条边的 \(x_i\) 是奇单位，\(W_i\equiv1\bmod2\)。偶坐标那一边 \(v_2(x_s)<0\)，故 \(W_s\equiv(-\zeta^{-1})^\Theta=\epsilon_p\zeta\bmod2\)。这里 \(1-\zeta\) 在 \(2\) 上方为单位。取 \(\Lambda\) 后只有第 \(s\) 项为奇，\(V,D\) 也为奇。

在 \(p\) 处，\(V,D\equiv1\bmod p\)。第一情形取 \(d=v_p(S)+b-1\ge2\)。写 \(y=x_i^N\)，则 \(y-1\equiv-NS/(S-a_i)\bmod p^{d+1}\)。在 \(y=1\) 展开 \((-Y_y)^\Theta\)，一次系数为 \(T\)，第 \(h\) 系数在 \(\pi^{-h}O_{K,\pi}\) 中。因此二次及以上项在此输入均属于 \(p^{d+1}O_{K,\pi}\)。再用 \(\Lambda(T)=-(p-1)(p-2)/3,\ P_i\equiv1\bmod p\) 即得第一行。第二情形令 \(a_w\) 为野坐标，\(v_p(a_w)\ge3,\ v_p(S-a_w)=p\,v_p(a_w)-1\)。两条驯边有 \(W_i\equiv1\bmod p^2\)。野边 \(v_p(x_w)<0\)，代入 \(1/x_w^N\) 的展开给 \(W_w\equiv\epsilon_p\zeta\bmod p^2\)。又 \(P_w/p\equiv P_j\equiv P_k\equiv1\bmod p\)，得到第二行。[三个坐标的原整除](FERMAT_COORDINATE_SUM_AND_EXTERIOR_FACTORS.md) · [Jacobi 分母及有限精度复算](verify_moving_root_obstructions.py)

因此在对 \(I_p\) 和 \(V\) 应用有理二次互反时，所有二层值造成的分母已经消去。余下需要独立控制的是这个有符号奇整数在 \(pV\) 以外、以奇重数出现的素因子及相应符号。

<a id="quadratic-reciprocity-for-the-integral-trace"></a>

**两种情形共同的外素乘积。** 上述奇偶计算还给 \(I_N\equiv p^{1-J}\bmod4\)。事实上，偶坐标 \(s\) 满足 \(P_s\equiv p\bmod4\) 且 \((P_j+P_k)/2\) 为奇数。在两个奇坐标上，\(\Lambda(W_i)\equiv0\bmod4\)：在 \(y=1\) 的一次系数 \(\Lambda(T)=-(p-1)(p-2)/3\) 为偶数，其余项至少含 \((y-1)^2\)。偶坐标上的 \(\Lambda(W_s)\equiv\epsilon_p\bmod4\)。计算 \(D\) 时，偶边 \(B_s\) 被四整除，其未归一化圆分值为一模四。另两边的 \(x_i\) 都同余于 \((1+u)^{-1}\bmod4\)，未归一化的两个圆分值因此是同一个奇数模四。这里 \(B_i\) 为奇数时 \(B_i^{\varphi(p^b)}\equiv1\bmod4\)。三个二层或更高层圆分值的归一化因子合为 \(p^{J-3}\)，故 \(D\equiv p^{1-J}\bmod4\)。用 \(\epsilon_p\equiv p\bmod4\) 得所称同余。

令 \((\,\cdot\,/R_s)\) 为 Jacobi 符号，\(r\) 始终为正有理素数。由 (H118) 得到
\[
 \prod_{\substack{r\nmid 2pV\\ v_r(I_N)\ {\rm odd}}}
              \left(\frac Vr\right)
     =\prod_{s=1}^3
           \left(\frac{2c_N(P_j+P_k)}{R_s}\right),
       \qquad \{j,k\}=\{1,2,3\}\setminus\{s\}.                        \tag{H120}
\]
为看清符号，将 \(I_N\) 写成 \((-1)^\delta p^h B\)，其中 \(B>0\) 为奇数且与 \(pV\) 互素。令 \(\eta(t)=(t-1)/2\bmod2\) 作用于带符号奇数。因 \(V\equiv1\bmod p\)，二次互反给
\((I_N/V)=(-1)^{\eta(I_N)\eta(V)}(V/B)\)。又 \(\eta(I_N)=(1-J)\eta(p)\)，正好抵消 (H118) 右边 \((p^{1-J}/V)\)。这就证明了 (H120)，负的 \(I_N\) 也适用。右端仅需三个未标记的 \(R_i\)、指数和情形。这里使用的标准互反律在 mathlib 中以两个奇自然数为输入；上述分解另行处理整数的符号。若 \(V\) 是平方，因三个 \(R_i\) 两两互素而各自为平方，(H120) 两边恒为一。在这个子类上仍保留 (H108) 的非零行列式和 (H113)–(H116) 的重构条件。[mathlib 的 Jacobi 二次互反原文](https://github.com/leanprover-community/mathlib4/blob/81afe3a0946c01d15986110352287a067ed4f2e4/Mathlib/NumberTheory/LegendreSymbol/JacobiSymbol.lean#L419-L421)

左边的单个负号与三条线性根相容。例如取 \(p=37,\ r=73,\ N=p\)。在模 \(73^2\) 取
\[
 (a_1,a_2,a_3)=(1,6,445),\quad
 (\Lambda(W_1),\Lambda(W_2),\Lambda(W_3))=(4745,5183,365),\quad
 E_p=1460=20\cdot73\pmod{73^2}.
\]
复算在 \((\mathbf Z/73^2)[v]/(v^2-5)\) 取 \(\zeta=(22+3v)^{73^2}\)。三条边的 \(x_i\) 模 \(73\) 为 \(28,54,72\)。三坐标满足费马等式模 \(73^2\)，对第三坐标的导数为单位，因此有保持该读数的 \(\mathbf Z_{73}\) 点。因 \(37\nmid72\)，每一单位均有唯一 \(37\) 次根，四种野坐标标记下 \(t_i^{37}=37^{J_i}(a_j+a_k)\) 均可解。用 \(R_i=-a_i/t_i\) 计算得 \((V/73)=-1\)；亦可由 \(V\) 与 \(37^J\prod x_i\) 同平方类及 \((37/73)=1\) 得到。每个 \(M_i\) 在 \(73\) 为单位，故 \(v_{73}(I_p)=1\)。这是对单素分裂推断的局部反例。要得到全局矛盾，仍须从同一整数点的全部原理想独立限定 (H120) 左边的乘积，或排除三次坐标恢复的相容性。[模 \(73^2\) 的完整复算](verify_moving_root_obstructions.py)

<a id="a-function-field-norm-test-at-73"></a>

在 (H120) 中比较 \(N\) 和 \(pN\)，按重数奇偶相乘，对 \(I_{pN}/I_N\) 的同一外素乘积正好是 \((p/V)\)，因为 \(c_{pN}=pc_N\)。若 \(p\equiv V\equiv3\bmod4\)，这给每一对相邻层至少一颗在 \(\mathbf Q(\sqrt V)\) 不分裂、且在两层分子中重数奇偶不同的外素。该素可以随层变化。

**同一局部点还检验函数域范数。** 固定 \(p=37\)，在仿射片 \(a_1=1\) 上以 \(t=a_2\) 为参数，令 \(a_3(t)\equiv7\bmod73\) 为费马等式选定的 \(73\) 进分支。上一计算和同一分支在相邻参数处的值给
\[
 \begin{array}{c|cc}
 t\bmod73^2&6&79\\
 a_3(t)\bmod73^2&445&518\\
 E_p(t)/73\bmod73&20&9
 \end{array}
 \qquad E_p'(6)\equiv-11\bmod73.                                     \tag{H121}
\]
所有分母和隐函数求导所需的 \(37a_3^{36}\) 在该剩余圆盘都是单位，表中两列作差即可得到导数。Hensel 引理于是给出：在 \(t\equiv6\bmod73\) 的同一个圆盘，对每个 \(m\ge1\) 都有一个开子集满足 \(v_{73}(E_p)=v_{73}(I_p)=m\)。例如解 \(E_p(t)=73^m\) 后在足够小的邻域取值。四种标记下三条线性根均可唯一提升，而且 \(V\) 始终为非平方单位。

在三条线性根的覆盖上，取 \(A_i=-a_i/t_i,\ B_i=t_i^{p-1}/p^{J_i}\)，用这些函数定义 \(M_i\) 后 \(I_N\) 给出有理函数。对该圆盘所到达的三条线性根覆盖的不可约曲线分支 \(C\)，任取 \(c\in\mathbf Q^\times\)，都有 \(I_p/c\notin N_{\mathbf Q(C)(\sqrt V)/\mathbf Q(C)}(\mathbf Q(C)(\sqrt V)^\times)\)。若有函数域范数表达式，取 \(m\not\equiv v_{73}(c)\bmod2\)，在上述开集避开表达式的有限极点后特化。非平方单位确定的非分歧二次扩张在 \(\mathbf Q_{73}\) 上只给偶赋值的范数，与 \(v_{73}(I_p/c)=m-v_{73}(c)\) 冲突。同一个素还排除 \(I_{p^2}/I_p\) 的常数倍函数域范数。在 (H121) 的两列，\(E_{p^2}/73\bmod73\) 依次为 \(24,53\)。在 \(t=6+73n,\ n\equiv35\bmod73\) 的子圆盘内，\(E_p/73\equiv20-11n=0\bmod73\)，而 \(E_{p^2}/73\equiv24+29n\equiv17\bmod73\)。在该子圆盘能实现所有 \(v_{73}(I_p)=m\ge2\)，\(v_{73}(I_{p^2})\) 却恒为一。对 \(1-m\) 再作奇偶比较即得。结论对每种标记在此处经过的分支成立，排除了涵盖 \(p=37\) 的这两类统一函数域范数方案。对剩余指数，仍可寻找整数理想所特有的总乘积约束。[相邻参数的模平方复算](verify_moving_root_obstructions.py)

后续的原幂理想筛已重新判定这份局部证据。 [原标记筛及全部单位剩余点 (H154)–(H156)](#the-same-wild-normalization-at-every-shallow-trace-prime)

<a id="quadratic-unit-characters-on-the-original-and-outer-ideals"></a>

## 19. 原根理想的二次字符与完整余因子的平方条件

在第一或第二情形取同一假想本原整数点，\(a_1^p+a_2^p+a_3^p=0\)，\(p\ge37\) 为素数。以下结论对 \(K=\mathbf Q(\zeta_p)\) 的普通类群总 \(p\)-秩没有假设。沿用第 18 节的 \(R_s,B_s,x_s=R_s/B_s,P_s=p^{J_s}R_s^p,V=\prod_sR_s\) 及 \(I_N\)。记 \(D_s=[2\mid a_s],\ J_s=[p\mid a_s],\ J=\sum J_s\)，并令 \(\pi=1-\zeta_p\)。恰有一个 \(D_s=1\)。该坐标被四整除，这是对三个实际有理点作二次下降的已有推论。若 \(q\mid R_s\)，取有序补指标 \(j,k\)，记 \(\xi_{sq}=-a_j/a_k\bmod q\)。它是本原 \(p\) 次单位根，指定 \(K\) 中 \(\zeta_p\mapsto\xi_{sq}\) 的一颗素理想。对 \(b\ge2,\ N=p^{b-1}\)，令 \(M_s=\Phi_{p^b}(R_s,B_s)/p^{1-J_s}\)。每个 \(\ell\mid M_s\) 由 \(\zeta_p\mapsto x_s^N\bmod\ell\) 标记。[四整除的证明，第 3 节](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md) · [Stoll，引理 7.5](https://mathe2.uni-bayreuth.de/stoll/papers/ratpts-selmer-2016-12-07.pdf) · [原标记及其恢复](#recovering-the-original-ideal-marking-from-two-leading-terms)

对每个普通单位 \(u\in\mathcal O_K^\times\)，在上述标记取二次剩余符号，有
\[
 \prod_{q\mid R_s}\left(\frac{u(\xi_{sq})}{q}\right)^{v_q(R_s)}
 =\left(\frac{u\bmod\pi}{p}\right)^{D_s+J_s}
 =\prod_{\ell\mid M_s}\left(\frac{u(x_s^N)}{\ell}\right)^{v_\ell(M_s)}. \tag{H122}
\]
事实上，\(\alpha_s=(a_j+\zeta_p a_k)/\pi^{J_s}\) 的理想是上述原标记素的乘积，各重数为 \(p v_q(R_s)\)，绝对范数为 \(R_s^p\)。在二处，\(\alpha_s\) 模四等于 \(c\zeta_p^h\pi^{D_s-J_s}\)，其中 \(c\) 为奇有理整数。偶坐标的补指标满足 \(4\mid a_j+a_k\)，故可取 \(c=-a_k,\ h=0\)；在其余边直接保留唯一的奇坐标项。\(\zeta_p\) 为平方，任一二进单位 \(1+4z\) 开平方只给平凡或非分歧二次扩张，因为 \(T^2-T-z\) 模二可分。因此这两类因子与局部单位配对为一。范数相容性给 \(\prod_{v\mid2}(u,c)_v=(N_{K/\mathbf Q}u,c)_2=1\)，因为 \(K\) 全虚，单位的绝对范数为 \(+1\)。对 \((u,\pi)\) 使用 Hilbert 乘积公式给 \(\prod_{v\mid2}(u,\pi)_v=(u\bmod\pi\,/\,p)\)，唯一可能的奇处贡献在 \(\pi\)。再对 \((u,\alpha_s)\) 用乘积公式便得第一个等号。对 \(\beta_s=(R_s^N-\zeta_p B_s^N)/\pi^{1-J_s}\) 重复此法。其范数为 \(M_s\)，各素因子恰落在指定外标记上。偶边 \(4\mid B_s\)，奇边 \(R_s\equiv B_s\bmod4\)，因为 \(4\mid\sum a_i\) 且 \(x_s=-a_s/(\sum a_i-a_s)\)。故二处的 \(\pi\) 指数变为 \(J_s-D_s\)，奇偶相同，得到第二个等号。[Hilbert 符号、范数及乘积公式](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

取 \(u_d=(1-\zeta_p^d)/(1-\zeta_p)\)，\(1\le d<p\)，其模 \(\pi\) 为 \(d\)。若 \(D_s\ne J_s\)，任选模 \(p\) 的二次非剩余 \(d\)，则 \(R_s\) 及每一层 \(M_s\) 均有一颗**奇重数**素，在相应标记上 \(u_d\) 为非平方。因 \(R_s\) 两两互素，第一情形的 \(V\) 总为非平方。第二情形若偶坐标与被 \(p\) 整除的坐标不同，则这两条边各自的 \(R_s\) 均为非平方。

<a id="trace-symbols-on-linear-roots-and-cofactors"></a>

### 19.1 三条完整余因子和三条线性根上的外素乘积

写 \(h_N=v_p(I_N),\ U_N=|I_N|/p^{h_N},\ c_N=N(p-1)(p-2)/3\)。以下分母为正奇数，分母一的 Jacobi 符号取一。则
\[
 \left(\frac{R_s}{U_N}\right)
 =\left(\frac{2c_N}{R_s}\right)\left(\frac2p\right)^{D_s+J_s},
 \qquad V\equiv p^{1-J}\pmod8,\qquad
 \left(\frac V{U_N}\right)=\left(\frac{c_N}{V}\right).                 \tag{H123}
\]
在 \(q\mid R_s\)，\(P_j\equiv a_k^{p-1},\ P_k\equiv a_k^{p-1}/\xi_{sq}\bmod q\)，且 \(\xi_{sq}\) 是平方。故 \(((P_j+P_k)/q)=((1+\xi_{sq})/q)\)。对 \(u_2=1+\zeta_p\) 用 (H122) 得这项在整条边上的符号。在偶坐标 \(w\) 处，\(a_j\equiv-a_k\bmod 2^{p v_2(a_w)}\)，故 \(P_w\equiv p\bmod8\)。置 \(v=a_w/a_k\in4\mathbf Z_2\)，其余两项 \(P_j,P_k\bmod8\) 为 \((1+v)^{-1},(1-v)^{-1}\)，乘积为一。因此 \(p^J V^p=\prod P_i\) 给出上式模八的结论，逐边还有 \(R_s\equiv p^{D_s-J_s}\bmod4\)。对与 \(pI_N\) 互素的正奇数 \(m\)，带符号互反给
\[
 (m/U_N)=(I_N/m)(-1)^{\eta(I_N)\eta(m)}(m/p)^{h_N},
 \qquad \eta(t)=(t-1)/2\bmod2 .
\]
取 \(m=R_s\)，用 \(R_s\equiv1\bmod p\)、(H118) 和 \(I_N\equiv p^{1-J}\bmod4\)，得到逐边等式。将三式相乘时 \((2/V)=(2/p)^{1-J}\)。特别地，当 \(p\equiv3\bmod4\)，第一情形的总符号在每一对相邻层变号。第二情形偶、野坐标不同，则恰在这两条边变号，因逐边商为 \((p/R_s)\)。[分母及 \(p\) 处赋值](#integer-numerator-and-the-primes-two-and-p) · [Jacobi 互反的 Lean 命题](https://github.com/leanprover-community/mathlib4/blob/81afe3a0946c01d15986110352287a067ed4f2e4/Mathlib/NumberTheory/LegendreSymbol/JacobiSymbol.lean#L419-L421)

在 \(t_s^p=p^{J_s}(a_j+a_k),\ a_s=-R_s t_s\) 中令 \(T_s=|t_s|/(2^{v_2(t_s)}p^{v_p(t_s)})\)，并令 \(\epsilon_p=(-1)^{(p-1)/2}\)。则
\[
 \gcd\!\left(U_N,\,\prod_i a_i\right)=1,\qquad
 (I_N/r)=(\epsilon_p p^J/r)\ \ (r\mid T_s,\ r\ {\rm prime}),\qquad
 (T_s/U_N)=(T_s/p)^{h_N+J}.                                         \tag{H124}
\]
若 \(r^e\Vert T_s\)，则 \(a_s\equiv0\bmod r^e,\ a_j\equiv-a_k\bmod r^{pe}\)，故 \(P_s,P_j,P_k\bmod r^e\) 分别为 \(pa_k^{p-1},a_k^{p-1},a_k^{p-1}\)。\(x_s\) 有极点，另两边 \(x_i\equiv1\bmod r^e\)；第 18 节的 \(W_s\equiv(-\zeta_p^{-1})^\Theta=\epsilon_p\zeta_p\bmod r^e\)，另两项为一。因此 \(E_N/8\equiv\epsilon_p p a_k^{3(p-1)}\bmod r^e\)。清分母因子 \(D=(\prod M_i)^{p-2}\) 是单位，平方类为 \(p^{1-J}\)：极点处 \(M_s\equiv p^{J_s-1}R_s^{\varphi(p^b)}\bmod r\)，另两处 \(M_i\equiv p^{J_i}B_i^{\varphi(p^b)}\bmod r\)。这给出素处符号，与 (H118) 一起给互素性，再由带符号互反得到末式。第二情形 \(h_N=1\)，故三个线性根的符号全为一。在 \(r\mid U_N\) 上方取全部素理想时，有限域范数与二次符号相容，故 \(\alpha_s\) 在整条纤维上的符号乘积总是 \((N\alpha_s/r)=(R_s/r)\)。共轭的乘积在这种取法下只留下指数和的奇偶。要独立约束 (H123)，还须使用原点决定的特定标记或另一个全局条件。

<a id="square-cofactors-in-the-cyclic-two-power-subfield"></a>

### 19.2 在固定的二幂次圆分子域中开平方

写 \(p-1=dm\)，其中 \(d=2^{v_2(p-1)}\)，\(m\) 奇，\(H\le\mathbf F_p^\times\) 为阶 \(m\) 的子群。取 \(L=K^H,\ F=L^+,\ \Pi=N_{K/L}(1-\zeta_p)\)。\(L/\mathbf Q\) 为 \(d\) 次循环扩张，\(K/L\) 的次数为奇数。对任何 \(D_s=J_s\) 的边，取上一证明在二处给出的奇数 \(c_s\)，唯一选 \(\delta_s=\pm1\) 使 \(\delta_s c_s\equiv1\bmod4\)。则
\[
 R_s\in\mathbf Z^2\quad\Longleftrightarrow\quad
 Z_s=N_{K/L}(\delta_s\alpha_s)
 =\frac{\delta_s}{\Pi^{J_s}}\prod_{h\in H}(a_j+\zeta_p^h a_k)
 \in L^{\times2}.                                                       \tag{H125}
\]
证明用到 \(L\) 没有处处有限非分歧的非平凡二次扩张。若有，取它在 \(\mathbf Q\) 上的正规闭包 \(B\)。在 \(L\) 上，\(B\) 为若干有限非分歧二次扩张的合成，故 \(\operatorname{Gal}(B/\mathbf Q)\) 是二群，且只可能在 \(p\) 有有限分歧。有理数域只有一个二次域的判别式仅以奇素 \(p\) 为素因子，即 \(\mathbf Q(\sqrt{(-1)^{(p-1)/2}p})\)。非循环有限二群至少有两个指数二子群，因为模平方与换位子所得的 Frattini 商维数至少二。因此该群循环。在循环群内，若 \(p\) 的惯性群为真子群，它的固定域会含一个在所有有限素都非分歧的有理二次域，判别式公式排除了这一点。于是 \(p\) 在 \(B\) 完全分歧，和 \(B/L\) 非平凡且在 \(p\) 非分歧矛盾。

若 \(R_s\) 为平方，每颗标记原素的重数 \(p v_q(R_s)\) 均为偶数，故 \(Z_s\) 在所有有限素处的赋值为偶。在二处 \(\delta_s\alpha_s\) 模四为一个单位平方，取范数仍是模四单位平方。因此 \(L(\sqrt{Z_s})/L\) 在每个有限素均非分歧，刚证的结论给 \(Z_s\) 为平方。反向只须取 \(L/\mathbf Q\) 的范数，得到 \(R_s^p\) 为平方。这个判据不要求 \(K\) 的二类群消失。

<a id="fixed-splitting-fields-for-square-cofactors"></a>

### 19.3 同一野边的平方限制其他坐标的全部素因子

由 (H122)，\(V\) 为平方时只剩第二情形 \(2p\mid a_w\)，且每个 \(R_i\) 为平方。此时 \(8\mid a_w\)：两条奇边 \(P_j,P_k\) 是奇平方，把它们代入 (H123) 证明中的模八同余即得。以下第一项仅需 \(2p\mid a_w\) 及 \(R_w\) 为平方。对奇素 \(r\) 有
\[
 r\mid a_j a_k,\quad \{j,k,w\}=\{1,2,3\}
 \quad\Longrightarrow\quad r^m\equiv (-1)^{(r-1)/2}\pmod p .          \tag{H126}
\]
事实上，\(D_0=\Pi\bar\Pi\in F\) 全正，且 \(Z_w\bar Z_w\) 在 \(F\) 为平方，由 (H125) 的平方根取复范数即可。模 \(r\) 上方任一素理想，野边的分子范数积等于另一奇坐标的 \(2m\) 次幂，因一个坐标为零，单位根经共轭相消。因此 \(D_0\) 在 \(F\) 中 \(r\) 上方每个剩余域都为平方。这里 \(r\nmid2p\)。写 \(s_H=\sum_{h\in H}h\bmod p\)，则 \(\bar\Pi=-\zeta_p^{-s_H}\Pi\)，且 \(\zeta_p^{-s_H/2}\Pi\in L\) 平方为 \(-D_0\)，其中指数二分在 \(\mathbf F_p\) 中取。这是非实数，故 \(L=F(\sqrt{-D_0})\)。在 \(L(i)\) 中，\(F(\sqrt{D_0})\) 是两个复共轭同时作用的不动域。\(i\notin K\)，所以它在 \(\mathbf Q\) 上为 \(d\) 次循环扩张。非平凡循环二子群总包含唯一的阶二子群，故 \(r\) 在 \(F(\sqrt{D_0})/F\) 的各处都分裂，就必须在 \(F(\sqrt{D_0})/\mathbf Q\) 完全分裂。其 Frobenius 在 \(L\) 和 \(\mathbf Q(i)\) 同为恒等或同为共轭，正是 (H126)。

再设三个 \(R_i\) 均为平方。置
\[
 \mathcal D_p=K\big(\sqrt{\sigma\Pi}:\sigma\in\operatorname{Gal}(L/\mathbf Q)\big).
 \qquad q\mid R_jR_k\ \Longrightarrow\
            \operatorname{Frob}_q(\mathcal D_p/\mathbf Q)=1.          \tag{H127}
\]
证明取 \(q\mid R_j\)，则 \(a_j\equiv0\bmod q\)，另两坐标为单位，且 \(q\equiv1\bmod p^2\)。把 \(Z_w\) 的所有共轭在 \(q\) 的任一标记约化，\(\sigma\Pi\) 的符号都等于同一个带符号奇坐标的符号，因 \(m\) 奇而 \(p\) 次单位根为平方。由 \(\bar\Pi/\Pi=-\zeta_p^{-s_H}\) 可知 \((-1/q)=1\)。第三条边 \(k\) 的 \(Z_k\) 为平方，模 \(q\) 为 \(\delta_k a_w^m\) 乘一个 \(p\) 次单位根，故 \((a_w/q)=1\)。由费马等式，另一个非零坐标与 \(a_w\) 的比为负的 \(p\) 次单位根，故亦为平方。这就确定每个 \(\sigma\Pi\) 的符号为一。交换 \(j,k\) 得另一条边。若只知 \(R_w\) 为平方，前半段仍给每个 \(\sigma\Pi/\Pi\) 在这两条边的所有素处为平方。

此固定分裂条件的次数可精确计算：
\[
 [\mathcal D_p:K]=2^{1+d/2},\qquad
 \operatorname{dens}\big(q\ {\rm split\ in}\ \mathcal D_p
                         \mid q\equiv1\bmod p^2\big)=2^{-1-d/2}.         \tag{H128}
\]
取循环生成元 \(\sigma\) 作用在 \(\Pi\) 的共轭平方类上，令 \(T=\sigma-1\)。在模二群代数中 \(T^{d/2}[\Pi]=[\bar\Pi/\Pi]=[-1]\ne0\)，而 \(T^{d/2+1}[\Pi]=0\)，因为 \(K\) 不含 \(i\)。于是这个循环模的维数恰为 \(1+d/2\)。二次 Kummer 理论给出所示次数。\(\mathcal D_p/\mathbf Q\) 正规，与 \(K(\zeta_{p^2})\) 在 \(K\) 上的次数分别为二幂及奇素 \(p\)，交为 \(K\)。在合成域应用完全分裂的密度公式即得相对密度。此密度的分母计所有 \(q\equiv1\bmod p^2\) 的素。[Milne，完全分裂素的密度，推论 8.32](https://www.math.ucsd.edu/~csorense/teaching/math204B_W19/Milne_ANT.pdf#page=148)

当 \(p\equiv3\bmod4,\ p\ge37\)，\(d=2,\ m>1,\ s_H=0\)。此时 \(\bar\Pi=-\Pi,\ \Pi^2=-p\)，(H127) 等价于 \(q\equiv1\bmod4\) 且 \(-p\) 模 \(q\) 为四次幂，仍预设 \(q\equiv1\bmod p^2\)。以连续覆盖的端点 \(p=2\,147\,483\,867\) 为例，\(q=kp^2+1\) 在 \(k=64\) 时通过，\(k=84\) 时为一模四但未通过四次幂检验，\(k=90\) 时为三模四。三数的素性均以阶含有 \(p^2>\sqrt q\) 的模素因子单位核验。另在 \(p=37,41,97\) 的实际分裂素及其标记上，\(\sigma\Pi\) 的符号矩阵秩分别为 \(3,5,17\)。这些是固定域的计算样例，素数来自给定等差数列。[符号、秩及素性复算](verify_moving_root_obstructions.py)

<a id="marked-unit-test-on-the-wild-square-cofactor"></a>

### 19.4 第三条完整余因子的原标记

仍取第二情形 \(2p\mid a_w\) 且三个 \(R_i\) 均为平方。在野边的 \(q\mid R_w\) 取原标记 \(\zeta_p\mapsto\xi=-a_j/a_k\)。对 \(\mathbf F_p^\times/H\) 中每个陪集 \(A\ne H\)，有圆分单位
\[
 U_A=\prod_{h\in A}\frac{1-\zeta_p^{h-1}}{1-\zeta_p^h},\qquad
 \left(\frac{U_A(\xi)}q\right)=1,\qquad U_A\bmod\pi=1-g^{-m}
      \quad(A=gH).                                                      \tag{H129}
\]
事实上，选 \(w\) 的分子为 \(a_j+\zeta_pa_k\)，使 \(\delta_w(-a_k)\equiv1\bmod4\)。边 \(j\) 的奇坐标为 \(a_k\)，所以 \(\delta_j=-\delta_w\)。在 \(q\mid R_w\) 处，平方 \(Z_j\) 化为 \(\delta_j a_k^m\) 乘一个 \(p\) 次单位根，因此 \(\delta_j a_k\) 为平方。平方 \(Z_w\) 的 \(A\) 共轭化为 \(\delta_w(-a_k)^m\xi^m U_A(\xi)\)，其系数是平方，得所称符号。\(1\notin A\) 保证分子分母均为单位。末个等式由 \(\prod_{h\in A}(X-h)=X^m-g^m\) 得到。若 \(p\equiv3\bmod8\)，取 \(A=-H\) 时 \(U_A\bmod\pi=2\) 为非平方，故这里确实检验 \(K\) 中一个非平凡平方类。

(H126) 限制两个奇坐标的所有素因子，(H127) 加严其中来自完整余因子的素，(H129) 检验第三条边的实际标记。仍须从同一组整数坐标推出至少一次检验失败，或用这些局部数据排除 (H115) 三次有界恢复的循环一致性。

对每个 \(p\ge37\)，(H129) 至少有一个 \(U_A\) 在 \(K\) 中属于非平凡平方类。若 \(p\equiv1\bmod4\)，取 \(g\) 为模 \(p\) 原根，\(z=g^m\) 为二次非剩余。陪集 \(gH,g^{-1}H\) 不同，两个剩余值 \(1-z^{-1},1-z\) 的比为 \(-z^{-1}\)，故恰有一个为非平方。若 \(p\equiv3\bmod8\) 已由 \(A=-H\) 处理。若 \(p\equiv7\bmod8\)，仍取 \(A=-H\)，但用实嵌入。实单位 \(\zeta_p^{m/2}U_A\) 在 \(\zeta_p=e^{2\pi i/p}\) 下为负，在 \(\zeta_p=e^{4\pi i/p}\) 下为正。确实，逐个因子乘上 \(\zeta_p^{1/2}\) 后，第 \(t\) 个嵌入给 \((-1)^t\sin(\pi t(h-1)/p)/\sin(\pi th/p)\)，其中 \(2\le h<p\)。在 \(t=2\) 时只有 \(h=(p+1)/2\) 的因子会变负，而 \(2\) 为模 \(p\) 平方，该 \(h\) 属于 \(H\)。在 CM 域 \(K\) 中，一个实数若为 \(y^2\)，则 \(\bar y=y\) 或 \(\bar y=-y\)，所有实嵌入下其符号相同。两个异号嵌入排除了平方。

因此对每个 \(p\) 可固定一个 \(A\ne H\)，使
\[
 \operatorname{dens}_{K}\!\left(
       (U_A/\mathfrak q)=-1\ \middle|\ 
       f(\mathfrak q/\mathbf Q)=1,\
       N\mathfrak q\equiv1\bmod p^2\right)=\tfrac12.                   \tag{H130}
\]
这是按标记计的素理想密度。证明只用二次扩张 \(K(\sqrt{U_A})/K\) 与 \(K(\zeta_{p^2})/K\) 线性无交，以及高剩余次数素理想按范数计密度为零。若 \(p\not\equiv7\bmod8\)，上面选出的 \(U_A\bmod\pi\) 为非平方。在 \(K\) 上把它的所有共轭同时开平方，\(\pi\) 在这个多二次扩张中非分歧，其 Frobenius 把每个共轭的平方根变号，因为所有共轭在 \(\pi\) 有相同剩余值。该元素在整个有理 Galois 群的共轭下不变，它由这些符号唯一决定。与 \(K(\zeta_{p^2})\) 合成后取在后者恒等的延拓，Chebotarev 给正密度的 \(q\equiv1\bmod p^2\) 在**所有**标记失败。若 \(p\equiv7\bmod8\)，唯一的 \(A=-H\) 满足 \(N_{K/L}U_A=1\)：它是 \(\mathbf Q(\sqrt{-p})\) 的单位 \(\pm1\)，而模 \(\pi\) 为 \(2^m=1\bmod p\)。所以在每个完全分裂素的任何一个 \(H\)-标记轨道上，符号乘积为一，轨道长度 \(m\) 为奇数，总有一个标记通过。此时必须保留原整点指定的标记。[密度定理](https://www.math.ucsd.edu/~csorense/teaching/math204B_W19/Milne_ANT.pdf#page=148)

<a id="three-independent-cofactor-characters-even-for-square-products"></a>

### 19.5 两种情形共用的三个独立二次字符

对每条边的 \(R_s>1\)，令 \(k_s=\min_{q\mid R_s}v_2(v_qR_s)\)，定义正整数 \(C_s\) 使 \(R_s=C_s^{2^{k_s}}\)。这给出两种情形全部原点（包括平方 \(V\)）上同一检验：
\[
 [\mathbf Q(\sqrt{C_1},\sqrt{C_2},\sqrt{C_3}):\mathbf Q]=8,\qquad
 \prod_{\substack{r\mid U_N\\v_r(U_N)\ {\rm odd}}}
            \left(\frac{C_s}{r}\right)
 =\left(\frac{2c_N(P_j+P_k)}{C_s}\right),\qquad s=1,2,3.             \tag{H131}
\]
独立性来自每个 \(C_s\) 含有一颗奇重数素，且其余两条边与它互素。在 \(K\) 上乃至任意 \(p\) 幂导子的圆分域上仍独立，因为这些素均异于 \(p\)，在底域不分歧。互反式由 (H118) 在 \(q\mid C_s\) 以 \(v_q(C_s)\) 为权相乘得到；因 \(C_s\equiv1\bmod p\)，(H123) 证明中的符号校正同样相消。相邻层的逐边商为 \((p/C_s)\)。若 \(k_s>0\)，(H122) 使用的原重数全为偶数，其乘积已经失去这些素处的符号，不能从该式对乘积开平方来决定新权重。现在即使 \(V\) 为平方，也有三个独立的有理二次字符可在同一批真实外素上计算。仍缺从原点限制这些外素的三个符号向量，使它们的带重乘积与 (H131) 的指定值冲突。

<a id="removing-the-forced-coordinate-sum-from-the-trace"></a>

### 19.6 每一层共有的坐标和因子

回到 (H9) 的 \(w=S/\prod_i|t_i|\)，令 \(w_0=|w|/p^{v_p(w)}\)（\(w\) 为奇数）。它与 \(2p\prod_i a_i\) 互素，对第一、第二情形及每层 \(N\) 均有
\[
 w_0\mid U_N,\qquad B_N^\circ=U_N/w_0,\qquad
 (C_s/B_N^\circ)=\big(2c_N(P_j+P_k)/C_s\big)(C_s/w_0).                \tag{H132}
\]
末个修正也由原整数根确定。置 \(e_\ell=v_\ell(S),\ f_{\ell s}=v_\ell(t_s)\)。由 \(S=t_s(B_s-R_s)\) 以及 (H124) 的 \(T_i\)，普通互反给
\[
 (C_s/w_0)=(-1)^{\eta(C_s)\eta(w_0)}
 \left(\frac{\operatorname{sgn}(S t_s)\,2^{e_2+f_{2s}}
          p^{e_p+J_s+f_{ps}}\,T_jT_k}{C_s}\right).
\]
确实，\(w_0=|S|/(2^{e_2}p^{e_p}\prod_i T_i)\)，且 \(S\equiv t_s^p/p^{J_s}\bmod C_s\)。因 \(T_s\) 出现两次，符号中只留下另外两条线性根。相邻层的逐边商仍为 \((p/C_s)\)。

若 \(r^e\Vert w_0\)，则 \(e=v_r(S)\)，所有 \(a_i,V,M_i\) 为 \(r\) 进单位，\(x_i=1+S/a_i+O(S^2)\)。对 (H113) 的单位乘积使用其在一处的一次系数得
\[
 \frac{E_N}{8S}\equiv
 -c_N\sum_i \frac{a_i^{p-1}}{a_i}
          \left(\frac{a_j^{p-1}+a_k^{p-1}}2\right)^2 \pmod r .
\]
这里 \(P_i\equiv a_i^{p-1}\bmod r\)，且 \(\Lambda(W_i)=-c_N S/a_i+O(S^2)\)。因此 \(v_r(U_N)\ge e\)，上式右侧非零时恰等于 \(e\)。在 \(r\mid w_0\) 处有无超额重数只依赖于原坐标和指数 \(p\)，因为 \(r\nmid N\)。这既证明 (H132)，也给出了逐素剥除共有因子的检验。[原坐标和的互素分解 (H9)](#complete-cofactors-in-one-real-cyclotomic-norm) · [迹的一阶项](#recovering-the-original-ideal-marking-from-two-leading-terms)

同一消去还可提高复合迹在 \(w_0\) 和 \(V\) 上的重数。令 \(\mathcal T E_N=E_{pN}\)。对每个整数 \(j\ge1\) 置 \(E_N^{[j]}=\prod_{\ell=0}^{j-1}(\mathcal T-p^{2\ell+1})E_N\)。在两种情形有
\[
 v_r(E_N^{[j]})\ge(2j+1)v_r(w_0)\quad(r\mid w_0),\qquad
 v_q(E_N^{[j]})\ge\min(p,2j+1)v_q(V)\quad(q\mid V).                  \tag{H133}
\]
零的赋值取正无穷。为证，记 \(f(X)=\Lambda(((X-\zeta_p)/(1-X\zeta_p))^\Theta)\)，使 \(\Lambda(W_i)=f(x_i^N)\)。有 \(f(X^{-1})=-f(X)\)，故 \(f(\exp t)\) 在零的有理形式幂级数只有奇次项。以上算子用 \(t\mapsto pt\) 逐项消去前 \(j\) 个可能的次数，从而所得有理函数在 \(X=1\) 至少有 \(2j+1\) 阶零。所用有理函数在 \(r,q\ne p\) 的此处均有整 Taylor 系数，因为 \(1-\zeta_p\) 是当地单位，\(\Lambda\) 的分母 \(p\) 亦为单位。于是代入 \(x_i^N\) 得第一式。对 \(q^e\Vert R_s\)，另两边 \(x_i\bmod q\) 为互逆的本原 \(p\) 次单位根；由 (H113) 前的恒等式有 \(x_i^p\equiv1\bmod q^e\)，故 \(p\mid N\) 给 \(x_i^N\equiv1\bmod q^e\)。第 \(s\) 项已有因子 \(P_s\) 含 \(q^{pe}\)，且 \(f\) 在 \(X=0\) 整。得第二式。这个提高的重数发生在层的线性组合上，原单层仍具有 (H117) 的准确重数。由此反证还需对同一线性组合得到不相容的界。在 \(p=47,\ r=751\) 的本地试算中，前两次组合的准确重数为三及五。[模素数幂的复算](verify_moving_root_obstructions.py)

<a id="local-symbol-vectors-after-the-coordinate-sum-is-removed"></a>

### 19.7 除去共有因子后仍可出现的外素符号

取第二情形的野标记 \(J_1=1\)，先只要求在一个奇素 \(r\) 的完备化满足费马等式与全部线性根、余因子平方根条件。令 \(a_1=1,\ a_2=t\)，由费马等式提升第三坐标。下表给出模 \(r^2\) 的精确读数，两行使用同一分支与相邻参数：
\[
 \begin{array}{c|r|r|r|r|r}
 p&r&t&a_3\bmod r^2&E_p/r\bmod r&E_{p^2}\bmod r\\ \hline
 67&2411&192&4047264&49&1450\\
 67&2411&2603&1737526&585&1450
 \end{array}                                                           \tag{H134}
\]
在第一行 \(R_i\bmod r=(847,125,1429)\) 均是平方，\(r\nmid S\prod a_i\)，故 (H132) 的因子在此是单位。这里 \(r\equiv-1\bmod p\)，\(K\) 的相应二次子域 \(L=\mathbf Q(\sqrt{-67})\) 在 \(r\) 惰性。\(N_{L/\mathbf Q} Z_i=R_i^p\) 的剩余值是平方，故 \(Z_i\) 在 \(L\) 的此处也是平方。三个 \(t_i\) 因 \(p\nmid r(r-1)\) 可唯一提升。又 \(r\equiv3\bmod4\)，其单位平方剩余群阶为奇数。对任意预定 \(k_i\ge1\)，在 \(R_i=C_i^{2^{k_i}}\) 的局部覆盖上，每条边有两个符号相反的根可独立选择并提升。因此同一个圆盘容许全部八种 \(((C_1/r),(C_2/r),(C_3/r))\)。这检验的是预定指数的局部幂方程；全局正根及 \(k_i\) 的最大性还受所有其他素约束。

两行相减给 \(E_p'(192)\equiv536\bmod2411\)。由 Hensel 引理，对每个 \(h\ge1\) 该圆盘都有 \(v_r(E_p)=v_r(I_p)=h\) 的开子集，而 \(E_{p^2}\) 始终是单位。\(I_N/E_N\) 在场点处为单位，因为 \(r\nmid 2pV,\ r\not\equiv1\bmod p\) 且所有分母 \(B_i\) 为单位。上述八组符号在这些开集上均可实现。若要求选择平方根的正负不影响剩余符号，还可取 \(p=59,\ r=353\equiv1\bmod4,\ J_1=1\)。在 \((1,272,106216)\) 与 \((1,316,87816)\bmod r^2\)，\(E_p/r\bmod r\) 分别为 \(159,342\)，局部导数为 \(-32,130\bmod r\)。两点的三个一次平方根符号，用 1 表示非平方，分别是 \(110,101\)。用一个非平方单位同时缩放三坐标，若缩放量为 \(\rho^p\)，三个平方根均乘上 \(\rho^{(p-1)/2}\)，故还给 \(001,010\)。四个向量张成 \(\mathbf F_2^3\)，两处 \(r\nmid S\)。

这些局部点排除了企图在上述指数靠逐颗外素的平方根符号落入一个固定真子空间来完成反证的推断。它们保留了任意整点特有的总乘积限制作为独立问题。复算在 \((\mathbf Z/r^2)[v]/(v^2-2)\) 对 \(p=67\) 取 \(\zeta=(1157+1467v)^{r^2}\)；对 \(p=59\) 取 \(v^2=3,\ \zeta=(292+279v)^{r^2}\)。[两种剩余域、导数及根的复算](verify_moving_root_obstructions.py)

后续的原幂理想筛已重新判定这份局部证据。 [原标记筛及全部单位剩余点 (H154)–(H156)](#the-same-wild-normalization-at-every-shallow-trace-prime)

<a id="an-inert-prime-away-from-the-whole-coordinate-sum"></a>

### 19.8 每对相邻层迫使一颗远离全部坐标和因子的不分裂素

对 \(r\mid w_0\) 还有 \((R_s/r)=(p/r)^{J_s}\)，因为 \(R_s=x_s t_s^{p-1}/p^{J_s}\) 的平方类为 \(p^{J_s}x_s\)，而 \(x_s\equiv1\bmod r\)。特别地，每个驯边的原符号可去掉 \(S\) 的**全部**素因子，包括超过 \(v_r(w_0)\) 的部分。若 \(p\equiv3\bmod4\) 且偶坐标 \(a_e\) 满足 \(p\nmid a_e\)，则 \(R_e\equiv3\bmod4,\ (p/R_e)=-1\)。故在第一情形的每个原点、第二情形偶野不同的每个原点，凡 \(p\equiv3\bmod4\)，每对相邻层都有一颗
\[
 r\nmid 2pS a_1a_2a_3,\qquad
 (R_e/r)=-1,\qquad v_r(I_{pN})\not\equiv v_r(I_N)\pmod2.             \tag{H135}
\]
确实，(H123) 逐边商为负，(H124) 排除了坐标素，刚算出的符号排除了坐标和素。该素可以随相邻层而变。

<a id="power-sum-polynomial-of-the-original-trace"></a>

## 20. 原层迹分子的独立重数与同一整数点上的跨素符号

取第一或第二情形的一个假想本原整数点，素数 \(p\ge37\)，\(K=\mathbf Q(\zeta_p)\)，普通类群总 \(p\)-秩任意。以下固定这个点，改变层数。沿用 (H118) 的 \(I_N,P_i,R_i,B_i,x_i=R_i/B_i,V,J\)。令 \(L_i^*=P_i((P_j+P_k)/2)^2>0,\ d=(p-1)(p-2)\)，以下 \(\Phi_p(X)=1+\cdots+X^{p-1}\)。取 (H133) 的有理函数 \(f(X)\)，置
\[
 \begin{split}
 Q_p(X)&=\Phi_p(X)^{p-2} f(X),\\
 H(\mathbf X)&=\sum_i L_i^* Q_p(X_i)\prod_{j\ne i}\Phi_p(X_j)^{p-2},\\
 I_N&=\frac{(\prod B_i)^{dN}}{V^2p^{(3-J)(p-2)}}\,
             H(x_1^N,x_2^N,x_3^N).                                    \tag{H136}
 \end{split}
\]
这里 \(Q_p,H\) 均为整系数多项式。确实，将群环幂 \(W(X)=((X-\zeta_p)/(1-X\zeta_p))^\Theta\) 的各项按根重新归并，得
\[
 \Phi_p(X)^{p-2}W(X)=\epsilon_p\zeta_p
       \prod_{a=1}^{p-1}(X-\zeta_p^{a^{-1}})^{2a-2}.
\]
对其施加取两系数之差的整线性泛函 \(\Lambda\)，即得 \(Q_p\)。在 (H118) 的公式中清分母得 (H136)。这使 \(I_N\) 成为底数全为正有理数的幂和。原层 \(N=p^b,\ b\ge1\) 取值与原稿相同。下文另在正奇数 \(p\mid N\) 上使用同一公式，此时相应的整层值取 \(M_{i,N}=\Phi_p(R_i^N,B_i^N)/p^{1-J_i}\)。三正数 \(x_i\) 乘法独立。对每条边，在任意 \(q\mid R_i\) 取赋值，只有该 \(x_i\) 的赋值非零。[三个坐标比的乘法独立性与层间公因数 (H66)](#one-point-across-layers) · [原迹的整数化](#integer-numerator-and-the-primes-two-and-p)

<a id="independent-valuations-in-every-high-window-of-the-original-tower"></a>

### 20.1 原塔的每个充分高窗口都需要新的素重数

任取整数 \(m\ge2\)，固定互异的非负整数 \(h_1,\ldots,h_k\)，以及任意有限有理素集 \(T\)。在两种情形，对每个充分大的 \(b\)，都有单射
\[
 (\mathbf Z/m)^k\longrightarrow\bigoplus_{r\notin T}\mathbf Z/m,\qquad
 (u_j)_j\longmapsto
 \left(\sum_j u_j\,v_r(I_{p^{\,b+h_j}})\bmod m\right)_{r\notin T}.      \tag{H137}
\]
下界可以依赖于整数点、\(m,T\) 和所选窗口。特别地，任给 \(k\)，原塔每个充分高的连续 \(k\) 层都能在 \(T\) 外选出 \(k\) 颗不同素，使重数矩阵模二可逆。取 \(k=2\)，每对充分高的相邻层都在 \(T\) 外有奇偶不同的素。结论也适用于 \(B_N^\circ\)，只须先把 \(p w_0\) 的所有素加入 \(T\)。这是各层真实整数的结论。

证明先在特征零三维环面上取 \(H_v(\mathbf X)=H(X_1^v,X_2^v,X_3^v)\)，其中 \(v\) 为正整数。在 \(\mathbf1=(1,1,1)\) 附近，\(\prod\Phi_p(X_i^v)^{p-2}\) 为单位。以 \(X_i=\exp z_i\) 作形式坐标，由 \(f(X^{-1})=-f(X)\) 及 \(a=f'(1)=-(p-1)(p-2)/3\ne0\)，有
\[
 f(\exp z)=az+c z^u+O(z^{u+1}),\qquad u\ge3\text{ odd},\quad c\ne0 .
\]
这样的首个非线性项必存在，否则有理函数 \(f'(X)=a/X\)，与 \(f\) 在零处正则矛盾。令 \(\ell=\sum_i L_i^*z_i,\ H_u^*=\sum_i L_i^*z_i^u\)。每个 \(H_v=0\) 在 \(\mathbf1\) 光滑，故恰有一个通过此点的几何不可约分支，重数一。不同 \(v\) 的这些分支两两不同。除去单位后，两方程的线性项分别为 \(av\ell,av'\ell\)。若相差一个形式单位，其常数必须为 \(v'/v\)。在超平面 \(\ell=0\) 上比较首个非零齐次项 \(cv^u H_u^*\)、\(c(v')^u H_u^*\)，就会有 \(v^{u-1}=(v')^{u-1}\)。这里 \(H_u^*|_{\ell=0}\ne0\)，因为用前两个变量消去 \(z_3\) 后，\(z_1^{u-1}z_2\) 的系数非零。于是任取非零 \((u_j)\bmod m\)，用 \(0,\ldots,m-1\) 作代表，\(\prod H_{p^{h_j}}^{u_j}\) 在至少一个几何素因子上的重数不被 \(m\) 整除。乘非零常数或环面单项式保留这个性质。沿特征零环面的满同态与平移拉回同样保留它：Smith 标准形把满同态分解成坐标投影和幂映射，幂映射在环面上处处非分歧。

若 (H137) 失败无穷多次，取固定非零权向量。由于 \(T\) 有限，再取子列使 \(T\) 上的重数模 \(m\) 及乘积的符号固定。于是有固定 \(\delta\in\mathbf Q^\times\)，使 \(\delta\prod I_{p^{h_j}n}^{u_j}\) 在无穷多 \(n=p^b\) 为有理数的 \(m\) 次幂。由 (H136) 它是有理系数、正有理底数的幂和。Corvaja–Zannier 的幂和定理推出，在一个等差数列上该幂和恒为另一个幂和的 \(m\) 次幂。原定理对主底数的绝对值有要求时，可先乘 \(D^{mn}\)，取正整数 \(D\) 使合并同底项后的最大底数大于一。取两边底数与原有理数 \(x_i,B_i,D\) 共同生成的有限生成乘法群，必要时再取子等差数列杀掉挠元。不同底数的指数序列线性独立（Vandermonde 行列式），所以所得相等式是自由群的 Laurent 多项式恒等式。三个 \(x_i\) 乘法独立，故相应环面到三维环面的映射为满同态再接平移。恒等式将上述乘积拉成 \(m\) 次幂，与其素因子重数矛盾。这也说明不能把起算层读成对所有指数或所有原点的统一界。[Corvaja–Zannier，定理 2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/2F6BB76838F610EB90B204764335ABCA/S0010437X02000258a.pdf/div-class-title-some-new-applications-of-the-subspace-theorem-div.pdf#page=4) · [Bilu 对正有理底数情形的推论 4.2](https://arxiv.org/pdf/0907.2098#page=13)

实际三条边的层值可以一并计入。在 (H137) 的每个偏移 \(h_j\) 同时取四个整数
\[
 I_{p^{b+h_j}},\quad M_{1,p^{b+h_j}},\quad M_{2,p^{b+h_j}},\quad M_{3,p^{b+h_j}} .
\]
它们给出的 \(4k\) 列在 \(T\) 外同样模 \(m\) 独立。证明中另加入三个方向上的多项式 \(\Phi_p(X_s^{p^{h_j}})=\Phi_{p^{h_j+1}}(X_s)\)，清分母因子仍为常数乘环面单项式。它们均不通过 \(\mathbf1\)，故不改变含迹列的证明。若仅有层值列，则不同边或不同偏移的多项式在环面上有互异的几何素因子 \(X_s=\zeta_{p^{h_j+1}}^t\)，每个重数均为一。相同的幂和定理即给单射。尤其 \(m\) 是素数时可选 \(4k\) 颗不同素给出可逆方阵。这项结论不指定这些素在 \(\mathbf Q(\sqrt{C_s})\) 中的 Frobenius。

<a id="when-a-single-inert-prime-can-recur-on-the-original-layers"></a>

### 20.2 原层的不分裂素能否反复出现

仍取 (H135) 的 \(p\equiv3\bmod4,\ p\nmid a_e\)，其中 \(e\) 是偶坐标。对 \(r\nmid2pS\prod a_i\) 定义
\[
 d_r=\operatorname{lcm}_i\operatorname{ord}_{\mathbf F_r^\times}(x_i),\quad
 m_r=r\,d_r/p^{v_p(d_r)},\qquad
 t_r=\min\{t>0:p^t\equiv1\ \text{or}\ -1\bmod m_r\}.
\]
若全部相邻层中以不同奇偶出现且 \((R_e/r)=-1\) 的外素只有有限多颗，则至少一颗有偶数 \(t_r\)。证明取任意有限个 \(t_r\) 为奇数的此类素，选 \(b\) 使 \(p^b\) 消去各 \(d_r\) 的 \(p\) 部分。给定精度，模 \(m_r r^u\) 的相应带符号周期整除 \(t_r r^u\)。故可用同一个奇数 \(h\) 使每颗素上 \(x_i^{p^{b+h}}\) 与 \(x_i^{p^b}\) 在所需精度下同时相同或同时取逆。多项式形式给 \(H(\mathbf X^{-1})=-(X_1X_2X_3)^{-d}H(\mathbf X)\)；在这里单项式和 (H136) 的前因子都是单位。因此在有限组内两端的赋值完全相同。偶边的 (H123) 在奇数个层移后翻号，(H135) 排除坐标和及坐标素，必有组外不分裂素在端点间改变重数奇偶。

同一素在所有相邻对上均检测到变号，确与局部费马等式相容。取 \(p=271,\ r=541=2p-1\)，在 \(\mathbf Z_r\) 使 \(a_1=1,\ a_2=582\) 并由费马等式唯一提升 \(a_3\equiv146653\bmod r^2\)。\(p\nmid r(r-1)\)，所有标记的线性根均可提升。取偶边标签 \(e=1,\ J_1=0\)，容许第一情形标记或第二情形任一其他野标记。三个 \(x_i\bmod r\) 为 \(365,301,540\)，故 \((R_1/r)=(365/r)=-1,\ r\nmid S\prod a_i\)。每个 \(b\ge1\) 都有
\[
 v_{541}(I_{271^b})=
 \begin{cases}1 & b\text{ odd},\\0 & b\text{ even}.\end{cases}        \tag{H138}
\]
因为 \(p^2\equiv1\bmod r-1\)，偶 \(b\) 时 \(E_{p^b}\equiv327\bmod r\)。奇 \(b\) 时各 \(x_i^{p^b}\bmod r\) 固定，写成 Teichmüller 单位乘主单位，模 \(r^2\) 的一次展开表明 \(E_{p^b}/r\bmod r\) 为 \(p^b\bmod r\) 的仿射函数。在 \(b=1,3\) 的实际值为 \(528,316\)，由此解得该函数是 \(65+385p^b\bmod541\)，其唯一零点 \(316\) 是平方，而奇 \(b\) 的 \(p^b\) 为非平方。\(I_N/E_N\) 在 \(r\) 处总为单位。\((d_r,m_r,t_r)=(540,292140,540)\)。此例只在 \(\mathbf Z_{541}\) 上，说明 (H137) 保证的组外素还须单独判定不分裂性。[逐层符号的精确复算](verify_moving_root_obstructions.py)

后续的原幂理想筛已重新判定这份局部证据。 [原标记筛及全部单位剩余点 (H154)–(H156)](#the-same-wild-normalization-at-every-shallow-trace-prime)

<a id="a-simple-adic-zero-at-each-prime-of-the-three-cofactors"></a>

### 20.3 每颗原余因子素上的单零点

令 \(\mathcal Q=\{q:q\mid V\}\)，且 \(e=e_q=v_q(V)\)。每颗 \(q\in\mathcal Q\) 仅整除一条边 \(R_s\)，并且 \(q\equiv1\bmod p^2\)。对 \(i\ne s\)，令 \(u_i\) 为 \(x_i\) 的主单位部分。由 (H113) 有 \(x_i^p\in1+q^e\mathbf Z_q\)，故 \(u_i=(x_i^p)^{1/p}\in1+q^e\mathbf Z_q\)，这里在主单位群取唯一根。因 \(x_i\bmod q\) 的阶为 \(p\)，只要 \(p\mid N\)，就有 \(x_i^N=u_i^N\)。写 \(D_N=(\prod_i M_{i,N})^{p-2}\)。对每个正奇数 \(N\) 满足 \(p\mid N\)，有
\[
 \begin{split}
 G_q(t)&=\frac{L_s^* f(0)+\sum_{i\ne s} L_i^*f(\exp_q(t\log_q u_i))}{V^2},
       \quad t\in\mathbf Z_q,\\
 I_N/D_N&=G_q(N)+O\!\left(q^{(p+N-2)e}\right),\\
 G_q(\nu_q)&=0,\qquad v_q(\nu_q)=(p-2)e,\qquad
 \frac{G_q(t)}{t-\nu_q}\equiv G_q'(0)\not\equiv0
              \pmod q\quad(t\ne\nu_q).                                \tag{H139}
 \end{split}
\]
最后一行的 \(\nu_q\) 是 \(\mathbf Z_q\) 中唯一的零点。误差来自 \(s\) 边，因 \(v_q(x_s)=e,\ v_q(L_s^*)=pe\)，而 \(f\) 在零处有整展开。这里 \(P_j/P_k\equiv\xi_s\bmod q\)，其中 \(\xi_s\) 的阶为 \(p\)，故 \(P_j+P_k\) 是单位。又 \(f(0)=-\epsilon_p\)，从而 \(v_q(G_q(0))=(p-2)e\)。

为验单根，把 \(G_q(t)\) 写为 \(A+Bt+q^et^3 H_q(t)\)，其中 \(H_q\in\mathbf Z_q\langle t\rangle\)（系数趋于零的幂级数）。确实 \(f(\exp z)\) 为奇函数，\(j\) 次系数的 \(q\) 进赋值至少为 \(-v_q(j!)\)，因为 \(f\) 在一处有整 Taylor 系数。代入后，\(j\ge3\) 时 \(je-v_q(j!)\ge3e\)，且 \(je-v_q(j!)\) 随 \(j\) 趋于无穷。取 \(t=p\)，(H117) 和误差式给 \(G_q(p)\) 为单位。因此 \(B\) 是单位。任意两点的差商模 \(q\) 都等于 \(B\)。从模 \(q\) 的零逐位唯一提升即得 (H139)。

这些 \(N\) 仍给出非零奇整数 \(I_N\equiv p^{1-J}\bmod4\)。(H136) 在 \(pV\) 以外直接清分母。在 \(q\mid V\) 用 (H139)。在 \(p\) 处，两条或三条驯边趋近 \(1\) 的精度至少为 \(v_p(S)+v_p(N)\)，野边对 \(1/x_w^N\) 在零处展开，故 (H119) 的整性计算适用。模四的计算只用 \(N\) 为奇数、\((p-1)N\) 为偶数及原坐标的奇偶。(H132) 在 \(r\mid w_0\) 的整除也只用 \(x_i^N\equiv1\bmod r^{v_r(w_0)}\)。在 \(q\mid R_s\)，\(M_{s,N}\equiv p^{J_s-1}B_s^{(p-1)N}\bmod q\)，其余两个 \(M_{i,N}\equiv p^{J_i}B_i^{(p-1)N}\bmod q\)。因此 \(D_N\) 为单位，平方类恒为 \(p^{1-J}\)。[原点的迹与首项](#one-rational-trace-on-all-three-original-cofactors) · [二进与野素计算](#integer-numerator-and-the-primes-two-and-p)

<a id="all-original-prime-characters-on-one-fixed-multiple-of-the-tower"></a>

### 20.4 固定一次倍率后，全部原素字符在任意有限集之外张满

取 \(D=\operatorname{lcm}_{q\in\mathcal Q}(q-1),\ g=p^D,\ h_q=v_q(g-1),\ d_q=(p-2)e_q\)。由 CRT 取最小正整数 \(u\) 满足
\[
 u\equiv1\bmod 2p,\qquad u\equiv\frac{\nu_q}{pV^{p-2}}\bmod q^{h_q}
   \quad(q\in\mathcal Q),\qquad \mu=V^{p-2}u,\quad N_n=p\mu g^n .
\]
各右端均为 \(q\) 进单位。倍率 \(\mu\) 只取一次，取决于该整点，与后面排除的素集无关。对每颗 \(q\)，设 \(\tau_q=\log_q(\nu_q/(p\mu))/\log_q g\in\mathbf Z_q\)。对 \(n\ge0\) 有
\[
 v_q(N_n-\nu_q)=d_q+h_q+v_q(n-\tau_q).                                \tag{H140}
\]
在 \(n\ne\tau_q\) 时，\((N_n-\nu_q)/(q^{d_q+h_q}(n-\tau_q))\) 的剩余类恒为非零常数。两断言均由 \(N_n=\nu_q\exp_q((n-\tau_q)\log_q g)\) 得出。取 \(v_q(0)=+\infty\)。

任给有限有理素集 \(T\)，对每个符号向量 \((\epsilon_q)_{q\in\mathcal Q}\) 可找到任意大的 \(n_\epsilon\) 和所有向量共用的任意大的基准 \(n_*\)，使 \(X=I_{N_{n_\epsilon}}/I_{N_{n_*}}\) 在 \(\mathcal Q\) 和 \(T\setminus\{2,p\}\) 均为单位，并且
\[
 \prod_{\substack{r\notin T\\r\nmid2pV}}
       \left(\frac q r\right)^{v_r(I_{N_{n_\epsilon}})-v_r(I_{N_{n_*}})}
      =\epsilon_q\qquad(q\in\mathcal Q).                               \tag{H141}
\]

证明先说明如何固定 \(T\) 处的重数。若 \(r\mid\prod a_i,\ r\nmid2pV\)，则它在线性根上，(H124) 的证明给任一上述 \(N\) 的 \(I_N\) 均为单位（该边有极点，另外两边 \(x_i^N\equiv1\bmod r\)）。对余下的 \(r\in T,\ r\nmid2pV\)，(H136) 中 \(x_i,B_i\) 均为单位，模 \(r^j\) 的值取决于 \(N_n\bmod(r-1)r^j\)。当 \(n\) 充分大，\(g^n\) 消去 \(r-1\) 的 \(p\) 部分，余下的周期整除 \(K_r r^j\)，其中 \(K_r=(r-1)\varphi((r-1)/p^{v_p(r-1)})\)。这是 Euler 定理分别用于 \(r^j\) 和 \(r-1\) 的去 \(p\) 部分所得的界。

选 \(c_q\ge0\) 大于等于全部有关 \(v_q(K_r)\)。由 CRT 取 \(n_*\) 充分大，且同时满足 \(v_q(n_*-\tau_q)=c_q\)。(H139) 的误差因此落在所需精度以外。因基准的迹分子非零，可为每个 \(r\) 选 \(j\) 固定其准确重数。在 \(n_\epsilon\) 上保留这些周期同余，同时在每个 \(q\) 指定 \((n_\epsilon-\tau_q)/q^{c_q}\bmod q\) 为非零剩余。周期的 \(q\) 部分最多为 \(q^{c_q}\)，所以新指定的那一位可以独立选择。CRT 给出任意大的整数组成的等差数列。(H139)–(H140) 与 \(D_N\) 的固定平方类给 \(v_q(X)=0,\ (X/q)=\epsilon_q\)。

对每个 \(q\mid V\) 用有理 Hilbert 符号的乘积公式计算 \((q,X)\)。在 \(q\) 处它为 \(\epsilon_q\)。在其他 \(q'\mid V\) 两个输入都是单位。在 \(p\) 处 \(q\equiv1\bmod p\) 是局部平方。在 \(2\) 处 \(X\equiv1\bmod4\)，在实处 \(q>0\)。其余奇素处的因子即 \((q/r)^{v_r(X)}\)。由此得到 (H141)。[有理数域的互反律与局部符号](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

因此固定这一个倍率，对任意有限 \(T\)，在某层以奇重数出现、与 \(2pV\) 互素且在 \(T\) 外的素数，其 \(((q/r))_{q\mid V}\) 张成整个 \(\mathbf F_2^{|\mathcal Q|}\)（符号用加法表示）。可选至少 \(|\mathcal Q|\) 颗不同素给出满秩矩阵。对 \(\mathcal Q\) 的任意非空子集，其素数乘积所定的二次域均有无穷多这样的不分裂素。这包括 (H131) 的任意非平凡字符积。量词允许外素分布在不同层。把它用于反证，需要原整数幂理想独立强制某一字符在这族数上的外素乘积恒定。对 \(p=5\) 的三个局部分支，取 \((q,e)=(101,1),(151,2),(251,1)\)。有 \(D=1500,\ u=21465171,\ h_q=1\)，数值试算在固定三个重数 \(d_q+2\) 后复现全部八组单位符号。[三处零点与全部符号的有限精度复算](verify_moving_root_obstructions.py)

<a id="the-p-adic-limit-and-primes-outside-the-high-original-layer-values"></a>

### 20.5 原层的野素极限与三条高层圆分值以外的真因子

令 \(N=p^b,\ b\ge1\)。第一情形置 \(Z=\prod_i x_i^{L_i^*}\)，第二情形令 \(w\) 为野边，\(j,k\) 为另外两边，\(\epsilon_p=(-1)^{(p-1)/2}\)。在 \(\mathbf Q_p\) 有
\[
 \begin{array}{ll}
 J=0:& p^{-b} I_{p^b}\ \longrightarrow\
   \alpha=\dfrac{f'(1)}{V^2}\log_p Z,\qquad
   v_p(I_{p^b})=b+v_p(Z-1)\quad(b\gg1),\\[4pt]
 J=1:& p^{-1} I_{p^b}\ \longrightarrow\
   \beta=\epsilon_p\dfrac{R_w^p(P_j+P_k)^2}{4V^2},
   \qquad v_p(\beta)=0 .
 \end{array}                                                          \tag{H142}
\]
第一行也覆盖 (H119) 的首系数模 \(p\) 为零的原点。每条驯边的 \(R_i,B_i\in1+p\mathbf Z_p\)，故 \(M_{i,p^b}\to1\)。在野边，\(B_w\in p\mathbf Z_p,\ R_w\in1+p\mathbf Z_p\)，同样得 \(M_{w,p^b}\to1\)。所以 \(D_{p^b}\to1\)。驯边满足 \(p^{-b}f(x_i^{p^b})\to f'(1)\log_p x_i\)，野边满足 \(f(x_w^{p^b})\to f(\infty)=\epsilon_p\)。代入三项迹即得两个极限。在第一情形，\(Z\in1+p\mathbf Z_p\)，在每颗 \(q\mid R_s\) 有 \(v_q(Z)=e_q L_s^*>0\)，故 \(Z\ne1\)。又 \(f'(1)/V^2\) 是 \(p\) 进单位，且 \(v_p(\log_p Z)=v_p(Z-1)\)。

记去除 \(p\) 次数后所得正整数为 \(U_N=|I_N|/p^{v_p(I_N)}\)。则 \(\lambda=\lim_{b\to\infty}U_{p^b}^{p-1}\) 存在，且对每个正整数 \(c\) 都有 \(\lambda\ne c^{p-1}\)。第一情形中，若非零的 \(\log_p Z\) 为代数数，Mahler 定理将使其指数 \(Z\) 超越，与 \(Z\in\mathbf Q\) 矛盾。于是 \(\lambda=(\alpha/p^{v_p\alpha})^{p-1}\) 超越。第二情形中 \(\lambda=\beta^{p-1}\) 是非整有理数。任取 \(q\mid R_jR_k\)，在分子中 \(R_w\) 和 \(P_j+P_k\) 均为单位，故 \(v_q(\beta)=-2e_q<0\)。[Mahler 的 \(p\) 进指数定理，Nesterenko 定理 4](https://ems.press/content/book-chapter-files/27396#page=8)

任给有限有理素集 \(T\)（可先加入 \(2pS\prod a_i\) 的全部素因子），存在关于 \(b\) 的无穷等差数列和有限整数 \(d_T\)，使该数列上每个充分大的 \(b\) 均有
\[
 r\notin T,\quad r\ne p,\quad r\mid I_{p^b},\qquad
 v_p(v_r(I_{p^b}))+v_p(r^{p-1}-1)\le d_T.                              \tag{H143}
\]
为证，利用 (H136) 在 \(T\setminus\{2,p\}\) 的有限周期，固定充分大的 \(b_0\) 在这些素上的准确重数。在 \(q\mid V\) 上 (H117) 给原层为单位，在线性根上用 (H124)，其余素处的周期由 §20.4 的论证取 \(g=p\) 得到。令 \(c=\prod_{r\in T,\ r\ne p}r^{v_r(I_{p^{b_0}})}\)。沿所得等差数列 \(c\mid U_{p^b}\)，而 \(d_T=v_p(\lambda-c^{p-1})\) 有限且至少为一。于是 \(v_p((U_{p^b}/c)^{p-1}-1)=d_T\) 最终成立。如果每颗余下素都违反 (H143)，逐个使用奇素数的升幂赋值公式，得到乘积同余于 \(1\bmod p^{d_T+1}\)，矛盾。

当 \(T\) 只含 \(2,p\) 和原坐标素时，\(c=1\)，可取原塔的每个充分高层。任取 \(r\mid M_{i,p^h}\)，有 \(r\ne p\)，且 \(x_i\bmod r\) 的阶为 \(p^{h+1}\)，故 \(r\equiv1\bmod p^{h+1}\)。因此 (H143) 中的 \(r\) 不整除任何 \(h+1>d_T\) 的三条层值。任意有限排除集都容许这样的真迹素，因而在各自同层三条圆分值以外出现的真迹素有无穷多颗。(H143) 控制的是重数的 \(p\) 进赋值，奇重数的检验另见 (H137)、(H141)。

<a id="simultaneous-quadratic-signs-and-cyclotomic-depth-on-the-fixed-multiple"></a>

### 20.6 同一倍率上的二次符号与有界圆分深度

(H139) 的单零点还允许改变一颗原素的重数，同时保持所有指定外素的重数。取使 \(t=\min_{q\mid V}v_p(q^{p-1}-1)\) 达到的 \(q_0\)，沿用 §20.4 的固定 \(N_n\)。任给有限素集 \(T\)、精度 \(l\ge1\)、符号 \((\epsilon_q)_{q\mid V}\)，以及 \((1+p^t\mathbf Z_p)/(1+p^{t+l}\mathbf Z_p)\) 的任一元素 \(\gamma\)，存在任意大的两层 \(n_*,n'\)。令 \(\Delta_r=v_r(I_{N_{n'}})-v_r(I_{N_{n_*}})\)，则
\[
 P=\prod_{\substack{r\notin T\\r\nmid2pV}} r^{\Delta_r},\qquad
 (q/P)=\epsilon_q\quad(q\mid V),\qquad
 P^{p-1}\equiv\gamma\bmod p^{t+l}.                                     \tag{H144}
\]
这里 \((q/P)=\prod (q/r)^{\Delta_r}\)，允许负重数差。基准可对给定 \(T,l\) 的全部目标共用。特别地，存在无穷多不同的外素，在这个固定族的某层整除迹分子，并满足 \(v_p(r^{p-1}-1)\le t\)。界 \(t\) 仅由三个原余因子给出，先于有限排除集选定。

证明中只改变 §20.4 在 \(q_0\) 处的选择。因 \(p\) 为奇数，\(q_0^{-2(p-1)}\) 在以上阶 \(p^l\) 的商群中是生成元。取 \(0\le k<p^l\)，使其 \(k\) 次幂等于 \(\gamma\)。在 \(q_0\) 指定 \(v_{q_0}(n'-\tau_{q_0})=c_{q_0}+2k\)，在其他 \(q\) 仍用 \(c_q\)。每个壳层的下一位仍可独立指定。在 \(T\) 的其余素上固定重数，取 \(n_*,n'\) 都足够大。由 (H139)–(H140)，原素的重数差只有 \(\Delta_{q_0}=2k\) 可能非零。用有理平方 \(q_0^{2k}\) 除去该因子后，(H141) 的 Hilbert 符号证明逐字适用，给出所选二次符号。

在 \(p\) 处，沿固定 \(N_n=\mu p^{1+Dn}\) 的去 \(p\) 单位之 \((p-1)\) 次幂收敛到一个固定单位。(H142) 的证明中，第一情形只将归一后的极限 \(\alpha\) 乘 \(p\) 进单位 \(\mu\)，第二情形的极限 \(\beta\) 相同。故任意两个充分高层的去 \(p\) 单位之商的 \((p-1)\) 次幂为 \(1\bmod p^{t+l}\)。从该商再除去 \(q_0^{2k}\) 即得 (H144)。取 \(l=1,\ k=1\)，乘积中必有某颗 \(r\) 满足 \(v_p(\Delta_r)+v_p(r^{p-1}-1)\le t\)，因而可避开任意有限集。若 \(r\mid M_{i,N_n}\)，其剩余阶的 \(p\) 部分恰为 \(p^{1+v_p(N_n)}\)，故这些外素也避开本族中 \(1+v_p(N_n)>t\) 的所有层值。原塔也有同一个高层剩余阶下界。两族中深度至多 \(t\) 的低层只有有限个，把这些层值的全部素因子加入 \(T\)，即可得到无穷多在两族任何边上都从未出现的迹素。二次分量和 \(p\) 进分量指定在同一对迹的全部外素乘积上，分解乘积以后，两者可能由不同的素承担。

<a id="removing-the-common-denominator-and-the-opposite-pair-of-edges"></a>

### 20.7 约去共同分母后，只剩对边交集和同阶极点消去

仍对两种情形令 \(N\) 为 \(p\) 的任意正奇倍数。简写 \(M_i=M_{i,N},\ \nu_i=M_i^{p-2}f(x_i^N)\)。沿用 (H118) 得 \(\nu_i\in\mathbf Z,\ (\nu_i,M_i)=1\)。在 \(r\mid M_i\) 的证明只需 \(x_i^N\bmod r\) 是本原 \(p\) 次根。在 \(r\) 上方的共轭中，恰有一项取最小赋值 \(-(p-2)v_r(M_i)\)，使取迹保留此值。在其余素处用 (H118)–(H119) 的整性计算。置
\[
 \ell_N=\operatorname{lcm}_i M_i,\qquad G_N=\frac{\prod_i M_i}{\ell_N},
 \qquad \widehat I_N=\frac{I_N}{G_N^{p-2}}
 =\frac1{V^2}\sum_i L_i^*\nu_i(\ell_N/M_i)^{p-2}\in\mathbf Z .         \tag{H145}
\]
这里 \(\ell_N^{p-2}\) 是三个单项 \(f(x_i^N)\) 的分母的最小公倍数。对 \(G_N\) 的素因子，式右端的 \(V\) 是单位，逐素即得整除。置 \(m_i=v_r(M_i),\ m=\max_i m_i>0\)。在 \(r\nmid 2pV\prod_iL_i^*\) 处，\(\widehat I_N\) 与 \(M_1M_2M_3\) 仍有公因子 \(r\) 的充要条件为
\[
 \sum_{i:m_i=m} L_i^*\nu_i(\ell_N/M_i)^{p-2}\equiv0\bmod r.
\]
因各首项均为单位，这要求至少两条边的最高极点同阶。若最大值唯一，则原来的准确重数为 \(v_r(I_N)=(p-2)(\sum_i m_i-m)\)，全部来自清公分母。

对原边 \(s\)，令 \(\rho_s=p^{J_s}R_s\)，另两边记 \(j,k\)。对同一 \(N\) 有
\[
 (\rho_s/G_N)=(\rho_s/\gcd(M_j,M_k)),\qquad
 G_N\equiv1\bmod p^{1+v_p(N)} .                                        \tag{H146}
\]
确实，在 \(r\mid M_i\) 处，\(x_i\bmod r\) 的阶整除奇数 \(pN\)，且其阶的 \(p\) 部分恰为 \(p^{1+v_p(N)}\)。因此 \(x_i\) 是平方，\(\rho_i=x_i t_i^{p-1}\) 在该处也是平方。又
\(G_N=\prod_{i<j}\gcd(M_i,M_j)/\gcd(M_1,M_2,M_3)\)。以 \(\rho_s\) 取符号时，含边 \(s\) 的两个两两公因数和三边公因数都只给 \(+1\)，得第一式。第二式由每颗 \(r\mid G_N\) 的剩余阶直接给出。(H142) 的极限、(H143) 的组外素及 (H144) 的 \(p\) 进分量由此全都保留到 \(\widehat I_N\)。对于 (H144) 的二次分量，用 \(\rho_s\) 检验时，原分子与 \(\widehat I_N\) 的差只须计算对边的一个公因数，素数 \(p\) 的字符可按其出现次数单列。根 \(C_s\) 若满足 \(k_s>0\)，则它在此处的符号仍需要原根标记的额外信息。

具体地，若 \((\rho_s/r)=-1\)，则 \(r\nmid M_s\)。在上述权重例外素之外，若这样的 \(r\) 同时整除 \(\widehat I_N\) 和某个层值，则必有 \(m_j=m_k>0\)，且恰是这两项的首项之和模 \(r\) 为零。这将原整点还需控制的分母贡献缩到一对指定边。取 \(p=5,r=101,N=5\) 的二元分式试算，三边重数 \((1,2,0)\) 时约分将迹的重数从 \(3\) 降至 \(0\)。重数同为 \((1,1,0)\) 的两组输入分别给 \(3\to0\)、\(4\to1\)，末一组保留一次首项消去。三例仅检验分母公式。另在 §20.5 的两类分式输入上，模 \(5^8\) 的原层归一迹分别为 \(156750,265251\)，乘固定倍率 \(7\) 后分别为 \(316000,265251\)。§20.6 的三个局部分支还通过了八组单位符号及五种 \(5\) 进剩余值的四十组检验。[分母、极限及局部位数的精确复算](verify_moving_root_obstructions.py)

<a id="a-point-independent-integer-for-every-opposite-pair"></a>

### 20.8 全部对边公因数整除一个先于整数点确定的整数

给定 \(p\ge5\) 及正奇数 \(N\) 满足 \(p\mid N\)。令 \(F_N(X)=\Phi_p(X^N)\)，\(d=(p-1)N\)，并置
\[
 \begin{split}
 A&=X(Y-1),\qquad B=Y(X-1),\qquad C=1-XY,\\
 H_p(X,Y)&=A^p+B^p+C^p,\qquad
 \mathcal R_{p,N}=\prod_{F_N(\xi)=F_N(\eta)=0}H_p(\xi,\eta),\\
 \mathcal D_{p,N}&=|\mathcal R_{p,N}|/p^{2pd}\in\mathbf Z_{>0},
 \qquad p\nmid\mathcal D_{p,N},\qquad
 |\mathcal R_{p,N}|\le(3\cdot2^p)^{d^2}.                               \tag{H147}
 \end{split}
\]
积遍历全部有序根对。对两种情形的任一假想本原整数点、每一对不同边 \(j,k\)，
\[
 H_p(x_j,x_k)=0,\qquad
 \gcd(M_{j,N},M_{k,N})\mid\mathcal D_{p,N},\qquad
 G_N\mid\mathcal D_{p,N}^{\,2}.                                        \tag{H148}
\]
因此每个给定层的对边修正只涉及一个与原点无关的明确有限素表，重数上界也在表内。

为证非零，取 \(L=\mathbf Q(\mu_{pN})\)，在它的任一 \(p\) 上素以 \(v(p)=1\) 归一。每个根的阶的 \(p\) 部分恰为 \(p^{1+v_p N}\)。若根的去 \(p\) 部分非平凡，\(v(1-\xi)=0\)，否则 \(v(1-\xi)=1/\varphi(p^{1+v_p N})\)。恒等式 \(A+B+C=(X-1)(Y-1)\) 与二项式定理给 \(H_p\equiv((X-1)(Y-1))^p\bmod p\)。在任意根对上，右边的赋值至多 \(2p/\varphi(p^{1+v_p N})<1\)。故每个 \(H_p(\xi,\eta)\) 非零，且其赋值恰为 \(p(v(1-\xi)+v(1-\eta))\)。因 \(F_N(1)=p\)，在全部根对上相加得 \(v(\mathcal R_{p,N})=2pd\)。在复数域 \(|A|,|B|,|C|\le2\)，得所列上界。

又 \(a_i/S=x_i/(x_i-1)\)。因此在 \(X=x_j,Y=x_k\) 时，\(A,B,C\) 是 \(a_j,a_k,a_s\) 的同一非零倍数，给出 (H148) 的零式。在自由整代数 \(\mathbf Z[X,Y]/(F_N(X),F_N(Y))\) 中，乘 \(H_p\) 的行列式等于上述全部根的乘积。伴随矩阵（或特征多项式）给 \(\mathcal R_{p,N}\in(F_N(X),F_N(Y),H_p(X,Y))\)。若 \(r^m\) 同时整除两个 \(M\)，则 \(r\nmid pB_jB_k\)。代入 \(x_j,x_k\in\mathbf Z_r\)，两个 \(F_N\) 都被 \(r^m\) 整除，\(H_p\) 为零。于是 \(r^m\mid\mathcal D_{p,N}\)。在三边重数中，\(v_r(G_N)\) 为两个较小重数之和，各不超过 \(v_r(\mathcal D_{p,N})\)。

在 \(\mathcal D_{p,N}\) 的素因子中，只须保留 \(r\equiv1\bmod p^{1+v_p N}\) 者，再用点的标记筛选。对 \(X=x_j,Y=x_k\bmod r\)，有 \(x_s=(XY-1)/(2XY-X-Y)\)。在真实交素处此处分子、分母均为单位，由 (H118)、(H124) 及 \(r\mid M_j\) 时 \(x_j^N\) 的阶为 \(p\) 可知。故 \((\rho_s/r)\) 可直接读为 \(((XY-1)(2XY-X-Y)/r)\)。在原塔上，既有 (H68) 给整条边的符号为正，(H146) 所需的是两条边的交集。另一个三轴专题用的是 \(a_ja_k/a_i^2\)，其乘积为一；此处的三个比值则由 (H66) 乘法独立。[原边的公因数上界与整边符号](#one-point-across-layers) · [三条不同坐标轴上的公共素定理](FERMAT_COMMON_PRIMES_OF_THE_THREE_EXACT_PRIME_POWER_LAYERS.md)

<a id="marked-inert-common-poles-in-both-cases"></a>

### 20.9 两种情形各有可提升的原标记，使不分裂交素在约分后保留任意重数

在 \(\mathbf Z_r\) 取 \(a_1=1,\ a_2=a+rt\)，依 \(a_3\equiv b\bmod r\) 唯一提升费马等式。表中 \(N=p\)，\(X=x_1,Y=x_2\) 的剩余阶都为 \(p^2\)，\((x_3/r)=-1\)，\(S\prod a_i\) 为单位。用未缩放坐标算 \(P_i=-a_i^p/(S-a_i)\)，置 \(J(t)=r^{p-2}E_p/8\)。最后两列依次给 \(J(t_0)/r,\ J(t_0+r)/r\bmod r\)。
\[
 \begin{array}{c|r|r|r|r|r|r|r}
 \text{case}&p&r&a&b&t_0& J(t_0)/r&J(t_0+r)/r\\ \hline
 \mathrm{II},\,w=3&37&38333&12521&7845&12693&27788&34149\\
 \mathrm{I}&97&3274333&2746146&1746789&2065487&1073950&2963832
 \end{array}                                                           \tag{H149}
\]
三个 \(x_i\bmod r\) 分别为 \((751,3990,3829)\) 及 \((2966996,1726666,900072)\)。在两行内，三个 \(p^{J_i}(S-a_i)\) 的 \(p\) 次幂剩余类相同，同时乘上第一项的逆即全可开根。这一个单位缩放可用于整个提升圆盘，三个线性根均可由 Hensel 引理提升。缩放对 \(J\) 只乘一个单位。两条相交边在 \(t\equiv t_0\bmod r\) 的分母重数均为一，第三边为零，各权为单位。

精确计算可只用模 \(r^3\) 的坐标。若 \(y=x_i^p\) 在相交边，令 \(z\) 为 \(y\bmod r\) 在模 \(r^2\) 的 \(p\) 次单位根提升。(H136) 的乘积在取迹时只有漏掉 \(z\) 的共轭项在模 \(r^2\) 存留，故
\[
 Q_p(y)\equiv
  \frac{\epsilon_p(z^{-1}-z)z}{p}
           \prod_{h=2}^{p-1}(y-z^{h^{-1}\bmod p})^{2h-2}\pmod{r^2}.
\]
用两条边的 \(Q_p(y)/(\Phi_p(y)/r)^{p-2}\) 与原权求和即得表值。在该圆盘上，\(\Phi_p(x_i^p)/r\) 为解析单位。坐标的 Hensel 展开对 \(a_2-a=rt\) 有整系数，除一次 \(r\) 后这些分母在 \(t\) 上仍有整系数。因此 \(J\) 在圆盘上可逐位提升，其导数模 \(r\) 分别为 \(6361,1889882\)，均非零。两个圆盘各有一个单零点，故每一 \(h\ge1\) 均可在本圆盘中实现 \(v_r(J)=h\)。在这些局部条件下，(H145) 的约分迹赋值就是 \(v_r(J)\)。这说明仅靠一颗对边交素的费马等式、全部线性根及极点首项，两种情形都容许任意正的剩余重数。跨素约束须使用全局根和同一个恢复的整数点。

在 \(p=N=5\) 时，(H147) 的 \(400\) 个有序根对分成 \(20\) 个 Galois 轨道。逐轨道算出的范数均恰含 \(5^{10}\)，总积恰含 \(5^{200}\)。共有素 \(151,251,1051\) 在总积中各恰为二重。[两例完整位数和全部轨道的复算](verify_moving_root_obstructions.py)

后续的原幂理想筛已重新判定这份局部证据。 [原标记筛及全部单位剩余点 (H154)–(H156)](#the-same-wild-normalization-at-every-shallow-trace-prime)

<a id="three-character-products-after-both-common-factors-are-removed"></a>

### 20.10 三个原根在约去两种共有因子后的同一整商上

回到两种情形的原层 \(N=p^b,\ b\ge1\)。令 \(g_{jk,N}=\gcd(M_{j,N},M_{k,N})\)。全部三个 \(g_{jk,N}\) 都由本原坐标模 \(\mathcal D_{p,N}\) 的值确定。具体地，对 \(r^u\Vert\mathcal D_{p,N}\)，若 \(r\mid2pS\prod a_i\)，则三条边在 \(r\) 均为单位。对原余因子素用 §20.3，对线性根素用 (H124) 的分母计算，对其余坐标和素用 \(x_i\equiv1\bmod r\)。其余 \(r\) 处每个 \(S-a_i\) 都是单位，因为 \(r\mid S-a_i\) 会由费马等式推出 \(r\mid a_i\)。各 \(B_i\) 也是单位。于是计算 \(F_N(x_j),F_N(x_k)\bmod r^u\)，取两个截断赋值与 \(u\) 的最小值，即得 \(v_r(g_{jk,N})\) 的准确值。三边公因数由任意两项 \(g_{jk,N}\) 的最大公因数给出，故 \(G_N\) 也已确定。这里有限表针对清分母因子，(H149) 显示余下迹的重数可超出表的精度。

取 (H131) 的三个经反复开整平方根得到的正整数 \(C_s\)，以及 (H132) 的坐标和因子 \(w_0\)。对 \(r\mid w_0\) 各 \(M_{i,N}\) 均为单位，故 \(\gcd(w_0,G_N)=1\)。从而
\[
 \widehat B_N=\frac{U_N}{w_0G_N^{p-2}}\in\mathbf Z_{>0},\qquad
 \left(\frac{C_s}{\widehat B_N}\right)=
 \left(\frac{2c_N(P_j+P_k)}{C_s}\right)
 \left(\frac{C_s}{w_0}\right)\left(\frac{C_s}{G_N}\right)
 \quad(s=1,2,3).                                                       \tag{H150}
\]
由 \(p-2\) 为奇数，在 (H132) 中消去 (H145) 的因子即得。给定全局正根，最后一项可用原坐标和 \(C_s\) 在 \(\mathcal D_{p,N}\) 的素处的剩余值计算。在 \(\rho_s\) 上 (H146) 进一步只用一份对边公因数。(H150) 将原层的新问题精确定位在同一 \(\widehat B_N\) 上。是否有独立的原理想关系限制其三个奇重数符号乘积，仍须证明。第二情形 \(V\) 为平方时，三个 \(C_s\) 同样适用。

<a id="original-power-ideal-characters-on-the-reduced-trace"></a>

### 20.11 原幂理想的字符能直接读到同一约分迹

令 \(\chi_q:\mathbf F_q^\times\to\mu_p\) 为 (H110) 固定的原标记字符，\(\lambda_s=\prod_{q\mid R_s}\chi_q^{\,2d_{sq}^{-1} e_q}\)。在与相应模数互素的有理分数上乘法延拓。原层 \(N=p^b\) 上写 \(h_N=v_p(I_N)\)。对每颗原素、每条原边均有
\[
 \begin{split}
 \chi_q(I_{pN}/I_N)&=\chi_q(p)\qquad(q\mid V),\\
 \lambda_s(\widehat B_{pN}/\widehat B_N)
   &=\lambda_s(p)^{\,1-h_{pN}+h_N}
                      \lambda_s(G_{pN}/G_N)^2 .                       \tag{H151}
 \end{split}
\]
证明直接比较 (H117) 在 \(q^e\Vert R_s\) 的两层首项。各除去 \(q^{2e}\) 后，\(E_{pN}/E_N\equiv p\bmod q^e\)。(H139) 下方的分母同余给 \(D_{pN}/D_N\bmod q\) 为 \(p\) 次幂，因为变化的 \(B_i\) 的指数均被 \(p\) 整除。故第一式成立。再去掉 \(p\) 部分、公共 \(w_0\) 与 \(G_N^{p-2}\)，得第二式。绝对值的符号对奇阶字符为一，且 \(-(p-2)\equiv2\bmod p\)。

第一情形每个充分高原层满足 \(h_{pN}-h_N=1\)，故第一因子为一，此时连每个单独 \(\chi_q(U_{pN}/U_N)\) 也都是一。第二情形在**每个**原层均有 \(\lambda_s(p)=1\)，这是原幂理想的野处等式 (H111)，故第一因子同样为一。因此在两种情形，三个原标记字符在真实余商之比上的取值全部化为有限对边修正的平方。这条关系已涉及约分迹的全部奇素及重数。(H150) 则涉及同一批素的二次字符，二者的阶分别为 \(p\) 和 \(2\)。[原标记及野处计算 (H110)–(H111)](#original-cofactors-tested-on-the-second-layer-primes) · [两层的非零首项](#one-rational-trace-on-all-three-original-cofactors)

在固定倍率族上可检验这两个阶之间是否自动相互限制。对 (H144) 中同一正有理外素乘积 \(P\)，除 \(\epsilon_q,\gamma\) 外，还可同时任意指定每个
\[
                         \chi_q(P)=\zeta_q^*\in\mu_p
                            \qquad(q\mid V).                            \tag{H152}
\]
沿 (H144) 的两层，把 \(X=I_{N_{n'}}/I_{N_{n_*}}\) 除以 \(q_0^{2k}\) 后记为 \(X'\)。它在每个 \(q\mid V\) 是单位，其模 \(q\) 的值由 (H139) 的自由单位位、已知单位及 \(D_{N_{n'}}/D_{N_{n_*}}\) 给出。该分母之比在模 \(q\) 是 \(2p\) 次幂，由 §20.3 的显式同余及 \(p\mid N_n,\ 2\mid(p-1)\) 可知。\(X'=\pm p^{\Delta h}P\)，因为所有指定的外素重数已固定。第二情形 \(\Delta h=0\)，第一情形在这两个充分高层有 \(\Delta h=D(n'-n_*)\)，且 \(p\mid D\)。故 \(\chi_q(P)=\chi_q(X')\)。由 (H141) 的乘积公式，\((q/P)=(X'/q)\)。循环群 \(\mathbf F_q^\times\) 上阶为二和阶为 \(p\) 的两个字符共同满射到 \(\{\pm1\}\times\mu_p\)，两者可用同一自由单位位同时指定。原先的 \(\gamma\) 由 \(2k\) 指定，得以保留。

(H151) 已把原理想字符传给原层的迹素。现在须解释同一整点是否使阶 \(p\) 的限制与 (H150) 的阶二限制产生矛盾，或能否将一条固定的原理想字符限制传到 (H152) 的倍率族。倍率族的 \(N\) 被 \(V^{p-2}\) 整除，(H117) 的两层单位首项仅在原层使用。

<a id="one-cyclic-subgroup-for-all-original-prime-readings"></a>

**原层的全部读数落在一个阶至多 \(2p\) 的循环陪集。** 对与 \(2pV\) 互素的正有理数 \(U\)，令
\(\Psi(U)=((q/U),\chi_q(U))_{q\mid V}\)，第一个分量按分子、分母的有理素因子乘法定义。在任何一个原层步长，所有 \(q\mid V\) 同时满足
\[
 \Psi(U_{pN}/U_N)=
 \big((p/q),\ \chi_q(p)^{\,1-h_{pN}+h_N}\big)_{q\mid V}.              \tag{H153}
\]
确实，(H117)–(H118) 在每个 \(q\) 给 \((I_{pN}/I_N\,/q)=(p/q)\)。对 \(q,I_{pN}/I_N\) 用 Hilbert 乘积公式，两有符号迹之商在二处为一模四，\(q\) 在 \(p\) 处是平方，在实处为正，其余原素均为单位，故这个值等于 \((q/(U_{pN}/U_N))\)。第二分量由 (H151) 的逐素式给出。

于是第一情形在充分高的原层，\(\Psi(U_N)\) 至多取两个值。第二情形从 \(b=1\) 起至多取 \(2p\) 个值，因为 \(h_N=1\)，相邻比恒为同一固定向量。两个界都是对全部 \(q\) 同时的界。乘回 (H150) 中已知的因子即可将这句话用于 \(\widehat B_N\)。在 (H152) 的固定倍率族上，外素乘积的这些读数可取全部 \((2p)^{\omega(V)}\) 组。两族的差发生在倍率被原素整除的地方，直接从原层外推会丢失 (H139) 的单零点。若能从同一整点的原幂理想，在这些含原素的层仍证明一个真子群约束，就会与满射性矛盾。这一跨指标的蕴含仍然未证。在三个 \(p=5\) 的局部分支上，已联合复算全部 \(10^3\) 个二次与五次字符组合。[全部单位位的复算](verify_moving_root_obstructions.py)

还可以直接算出 (H110) 的整条有理 Artin 读数在固定倍率上的像。令 \(A=\{s:\exists q\mid R_s,\ p\nmid e_q\}\)，这里的 \(A\) 仅为边标集合。则在 (H152) 的 \(P\) 上，三个 \(\lambda_s(P)\) 的取值恰为在 \(A\) 上任意、在补集上全为一的向量，并可同时保留预定的二次符号及 \(\gamma\)。对每个 \(s\in A\) 选一颗 \(p\nmid e_q\) 的原素。其系数 \(2d_{sq}^{-1}e_q\) 非零，并且不同边的支撑不交，可由 (H152) 逐边指定。其余边按定义给一。这说明将 (H110) 的各行在整个外素有理除子上相乘之后，剩余的每个非平凡方向都已经取满。要从同一关系取得更多信息，应保留 \(r\mid\gcd(M_j,M_k)\) 时两条对边不同或重合的原标记和 (H145) 的两个首项，或者寻找一条把表内标记和表外约分迹素联系起来的新等式。

<a id="marked-power-ideal-sieve-on-the-two-opposite-poles"></a>

### 20.12 原幂理想的逐标记筛排除两份可提升的交素证书

固定第一或第二情形的同一整数点，\(p\ge37,\ K=\mathbf Q(\zeta_p)\)，普通类群总 \(p\)-秩任意。对每个循环排列 \((s,j,k)\) 及 \(r\equiv1\bmod p^2,\ r\nmid\prod a_i\)，令 \(z\in\mathbf F_r^\times\) 为本原 \(p\) 次根，置
\[
 \begin{split}
 W_s(z)&=\prod_{h=1}^{p-1}
   \left(\frac{a_j+z^{h^{-1}}a_k}{a_j+z^{-h^{-1}}a_k}\right)^h,\\
 W_s(z)^{(r-1)/p}&=1,\qquad
 \left(\frac{W_s(z^c)}{W_s(z)^c}\right)^{(r-1)/p^2}=1
       \quad(1\le c<p).                                                \tag{H154}
 \end{split}
\]
各逆指数模 \(p\) 取。在 (H148) 的对边交素上，可直接取 \(z=x_j^N\bmod r,\ z^c=x_k^N\bmod r\)。这两个标记可能相同。原点使各分母非零，因为若 \(a_j/a_k\) 是负的 \(p\) 次单位根，则 \(r\mid a_s\)。未归一化的 \((B_s^0)^\Theta\) 在该标记的值就是 \(W_s(z)\)。从 \(B_s^0\) 到 \(B_s^{\rm lin}\) 的归一化经 \(\Theta\) 后只乘 \(\pm\zeta_p^{d_s}\)。在 \(r\equiv1\bmod p^2\) 它是 \(p\) 次幂，(H110) 的第一式给第一项检验。再取 (H110) 中式在两个标记上的值，同一 \(\lambda_s(r)\in\mu_p\) 的两份剩余值互为 \(c\) 次幂。归一化的 \(p\) 次单位根按同样方式变化，符号在偶指数 \((r-1)/p^2\) 下消去，即得第二项检验。它们都可用模 \(r\) 的三个坐标直接求值。

对 (H149) 的两份证书，以第一条交边的 \(z\) 作离散对数底。第二情形 \(p=37,\ r=38333\) 给 \(z=35728,\ c=18\)，三条边在第一项检验的对数为 \((27,30,26)\)，第二项为 \((27,31,27)\)。第一情形 \(p=97,\ r=3274333\) 给 \(z=1999330,\ c=1\)，第一项为 \((75,75,68)\)。故两份线性根圆盘都被原幂理想的必要条件排除，所有提升均如此。(H149) 描述的是加上这一条件之前的局部解。在给定层的 \(\mathcal D_{p,N}\) 表上可逐个删除这样的剩余分支。[原幂理想的元素等式与同一 Frobenius (H110)](#original-cofactors-tested-on-the-second-layer-primes) · [分裂素上的两份标记复算](verify_moving_root_obstructions.py)

<a id="the-same-wild-normalization-at-every-shallow-trace-prime"></a>

### 20.13 浅外素恢复同一个野处相位，深外素满足开根条件

给定 \(r\nmid 2p\prod a_i\)，令 \(f_r=\operatorname{ord}_p(r)\)，\(k_r=(r^{f_r}-1)/p\)。在 \(\mathbf F_{r^{f_r}}\) 任选本原 \(p\) 次根 \(z\)，用 (H154) 的同一有理函数。写 \(d_s\in\mathbf F_p\) 为上段的归一化指数，它独立于 \(r,z\)。则
\[
 W_s(z)^{k_r}=z^{-d_s k_r},\qquad
 d_s=
 \begin{cases}
  2a_k/(a_j+a_k)\bmod p,&p\nmid a_j+a_k,\\
  1,&p\mid a_s\quad(\mathrm{II}).
 \end{cases}                                                          \tag{H155}
\]
的确，(H110) 的第一式在该剩余域是一个 \(p\) 次幂，故升 \(k_r\) 次为一。若 \(L_s=a_j+a_k\) 在 \(p\) 为单位，取 \(\pi=\zeta_p-1\) 展到二阶前，\(B_s^0\equiv1+2a_k\pi/L_s\bmod\pi^2\)。其归一化因子因此是 \(\zeta_p^{-2a_k/L_s\bmod p}\)。因 \(\Theta\) 在 \(\mu_p\) 的作用指数为 \(\sum h h^{-1}\equiv-1\bmod p\)，得第一行。野边 \(v_p(L_s)=p\,v_p(a_s)-1\)，故 \(B_s^0\equiv-\zeta_p\bmod\pi^2\)，归一化因子为 \(-\zeta_p^{-1}\)，得 \(d_s=1\)。

当 \(p\nmid k_r\) 时，每个 \(r\) 单独给出三数 \(d_s(r)=-\log_z(W_s(z)^{k_r})/k_r\bmod p\)，所有这些素必须恢复同一三元组。第一情形因 \(a_1+a_2+a_3\equiv0\bmod p\)，它满足 \(d_s=-2a_k/a_s,\ d_{s+1}(2-d_s)=4\bmod p\)（下标循环）。第二情形设 \(w\) 为野边，有 \((d_w,d_{w+1},d_{w+2})=(1,0,2)\)。当 \(p\mid k_r\)，(H155) 要求 \(W_s(z)^{k_r}=1\)。这里 \(v_p(r^{f_r}-1)=v_p(r^{p-1}-1)\)，故 (H143)、(H144) 的真迹素可按同一深度使用这两种检验，包括不分裂于 \(K\) 的外素。

(H121) 的 \(p=37,r=73\) 读作 \((12,36,33)\)。在 (H134) 中，\(p=67,r=2411\) 的圆盘读作 \((45,48,44)\)，另两份 \(p=59,r=353\) 的圆盘读作 \((28,50,17)\) 与 \((33,44,11)\)。(H138) 反复出现的 \(p=271,r=541\) 读作 \((175,166,218)\)。五份剩余类均不符合任一情形的野处相位。因此这些模型保留其对较弱局部方程的结论，但不能再作为通过原幂理想检验的候选。

对这四组 \((p,r)\) 还可以穷尽全部单位剩余点。因 \(r\equiv-1\bmod p\)，每个 \(a_1=1,\ a_2=t\in\mathbf F_r^\times\setminus\{-1\}\) 唯一确定 \(a_3=(-1-t^p)^{1/p}\ne0\)。对每个点计算 (H155)，检验第一情形的循环关系及第二情形的三种野标记。得到
\[
 \begin{array}{c|r|r|c|c}
 p&r&\#(t,a_3)&\mathrm I& \mathrm {II}\ (w=1,2,3)\\ \hline
 37&73&71&0&(0,0,0)\\
 59&353&351&0&(0,0,0)\\
 67&2411&2409&0&(0,0,0)\\
 271&541&539&0&(0,0,0)
 \end{array}                                                           \tag{H156}
\]
余下若 \(r\mid a_s\)，原本原性给另外两坐标为单位。因 \(p\nmid r-1\)，费马等式迫使 \(a_j\equiv-a_k\bmod r\)。这时三个未归一化的二项商在相应标记分别为 \(-z,1,z^2\)（从 \(s\) 起循环），所以 (H155) 恢复 \((1,0,2)\)。各分母仍为单位，前述证明适用。第一情形的循环关系失败，第二情形只能有 \(s=w\)。因此单用原幂理想检验，四个已覆盖指数各在第一情形被排除，假想的第二情形各必须将所列辅助素放在野坐标。表中共有 \(3370\) 个归一化单位剩余点。完整枚举已写入复算程序。此前 (H135) 允许的外素须重新通过 (H155)，特别是 \(r=541\) 不能在 \(p=271\) 的真实原层承担该角色。[四个完整剩余域及每个野标记的复算](verify_moving_root_obstructions.py)

对一般剩余 \(p\)，待证的是所有真实外素在同一个 \(d_s\) 下的限制，是否能与 (H150)–(H153) 所要求的整商读数冲突。有限表中的四个指数早在项目的连续覆盖范围内。

在辅助素整除与 \(p\) 互素的坐标时，还可与 Gras 定理 3.20(ii) 在相应伪单位假设下的经典 Wieferich 必要条件对照。表中三个坐标均为单位的各行使用 (H155) 的显式三边取值。[Gras，定理 3.20](https://www.numdam.org/article/PMB_2010____85_0.pdf#page=30)

<a id="reading-the-actual-prime-in-any-residue-degree"></a>

## 21. 同一颗素上的完整原字符、圆分深度和迹重数

以下两种情形均取 \(p\ge37,\ K=\mathbf Q(\zeta_p)\)，不限制 \(K\) 的普通类群总 \(p\)-秩。§21 的结论以一个固定的假想本原整数点为前提。§22 另行讨论只给定有限多个局部点的情形。

### 21.1 每个剩余次数上的第二个读数

沿用 (H110)、(H155)。对 \(r\nmid2p\prod_i a_i\)，写 \(f_r=\operatorname{ord}_p(r),\ k_r=(r^{f_r}-1)/p\)。在 \(\zeta\mapsto z\) 的标记上，写
\[
 B_{s,j}=(-1)^{J_s}z^{-j d_s}
          \frac{a_{s+1}+z^j a_{s+2}}{a_{s+1}+z^{-j}a_{s+2}},
 \qquad D_s(z)=\prod_{h=1}^{p-1} B_{s,h^{-1}}^{h}.
\]
下标循环。把 \(T_s,\lambda_s(r)\) 的相应约化记为 \(T_s(z),\lambda_s(r)(z)\)。在 \(\mathbf F_{r^{f_r}}\) 有
\[
 T_s(z)^p=D_s(z),\qquad T_s(z)^{k_r}=\lambda_s(r)(z)^{f_r}.
 \tag{H157}
\]
取 (H111) 的 Gauss 和商乘积 \(\beta_s\)，使 \(\beta_s^p=T_s\)。在 \(r\) 处它是单位。算术 Frobenius 的 \(f_r\) 次幂固定 \(K\)，在每个 \(q\mid R_s\) 的加性单位根上为升 \(r^{f_r}\) 次。换求和变量，单个 Gauss 和商乘上 \(\chi_q(r)^{2f_r}\)。再作用原标记 \(\sigma_{d_{sq}^{-1}}\) 并保留 \(e_q\) 次数，得到 \(\beta_s^{r^{f_r}-1}=\lambda_s(r)^{f_r}\) 的剩余等式。第一式来自 (H110)。

浅素 \(p\nmid k_r\) 时，(H155) 即 \(D_s(z)^{k_r}=1\)。给定任意 \(\lambda_s(r)\)，(H157) 此时唯一确定 \(T_s(z)\)，因为 \(p,k_r\) 互素。深素 \(p\mid k_r\) 时，直接得到
\[
                  D_s(z)^{k_r/p}=\lambda_s(r)(z)^{f_r}.             \tag{H158}
\]
因 \(p\nmid f_r\)，即使 \(r\) 不在 \(K\) 完全分裂，原标记的有理字符值仍由这一颗素上的三个坐标确定。(H154) 的两个标记比较是 \(f_r=1\) 时消去右端的结果。

<a id="valuation-at-a-prescribed-exterior-prime"></a>

### 21.2 使一颗指定外素进入分子

取 \(r\nmid2pS\prod_i a_i,\ r\equiv3\bmod4\)。记 \(b_r=(r-1)/2,\ \varepsilon_i=(x_i/r)\)，分数的符号按乘法延拓。以下 \(N\) 是 \(p\) 的正奇倍数且 \(b_r\mid N\)。有
\[
\begin{split}
 c_+&=f'(1)=-(p-1)(p-2)/3,\qquad c_-=-f'(-1)=\epsilon_p(p-1),\\
 Z_r&=\prod_i x_i^{\,c_{\varepsilon_i}L_i^*},\qquad
 h_r^\circ=v_r(\log_r Z_r)<\infty,\\
 v_r(I_N)&=v_r(N)+h_r^\circ\qquad\bigl(v_r(N)\ge h_r^\circ\bigr).
\end{split}                                                          \tag{H159}
\]
这里 \(\log_r\) 取单位的主单位部分。因 \(b_r\) 为奇数，\(x_i^N\equiv\varepsilon_i\bmod r\)，故三条 \(M_{i,N}\) 都是单位。\(r\) 也避开 \(w_0\) 和全部对边公因数，故留下同样的约分迹重数。若再有 \(r\equiv-1\bmod p\)，则剩余域中没有阶 \(p\) 的元，从而该素避开所有层的三条圆分值。

为证导数，正号见 (H119)。在 \(-1\) 处，群环乘积的值是 \(\epsilon_p\)，其对数导数为
\(\sum_h h(\zeta^{h^{-1}}-1)/(1+\zeta^{h^{-1}})\)。
由 \(2/(1+\zeta)=\sum_{j=0}^{p-1}(-1)^j\zeta^j\)，取 \(\Lambda\) 后得 \(-2\sum_{h=1}^{p-1}h(-1)^h=-(p-1)\)。两处 \(f(\pm1)=0\)。又 \(x_i\) 乘法独立，\(L_i^*>0\)，所以 \(Z_r\) 是异于一的正有理单位，不能是单位根。对 \(m=v_r(N)\)，有
\[
 f(x_i^N)= f\bigl(\varepsilon_i\exp_r(N\log_r x_i)\bigr)
       \equiv c_{\varepsilon_i}N\log_r x_i\pmod {r^{2m+2}} .
\]
由 (H136)，除三个 \(f\) 的加权和外其余因子都是单位。主项赋值 \(m+h_r^\circ<2m+2\)，即得 (H159)。[局部对数和指数的收敛](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf)

<a id="one-prime-with-the-full-character-of-a-layer"></a>

### 21.3 一颗素给出整层所有字符值

记 \(\mathcal Q=\{q:q\mid V\},\ D=\operatorname{lcm}_{q\in\mathcal Q}(q-1),\ g=p^D,\ t=\min_qv_p(q-1)\ge2\)。对与 \(2pV\) 互素的正有理数 \(P\)，写
\[
 {\cal R}_l(P)=\bigl(\Psi(P),P^{p-1}\bmod p^{t+l}\bigr),\qquad
 \mathcal A=\prod_{q\in\mathcal Q}(\{\pm1\}\times\mu_p).
\]
\(\Psi\) 如 (H153)。设 \(\lambda\) 为 (H142) 后的去野极限。固定 \(l\ge1,\ \rho\in\mathcal A\)，任取模 \(p^{t+l}\) 的 \(\gamma\equiv\lambda\bmod p^t\)，使 \(\gamma\not\equiv1\bmod p^{t+1}\)。此选择总可行。存在任意大的素数 \(r\)，对每一颗这样的素都可选一次正奇倍率 \(\mu\)，满足 §20.4 对倍率的同余（无需要求取最小正代表），使 \(N_n=p\mu g^n\) 的无穷多层同时满足
\[
 \begin{gathered}
 P_n=\prod_{u\nmid2pV}u^{v_u(I_{N_n})},\quad
 {\cal R}_l(P_n)={\cal R}_l(r^{v_r(I_{N_n})})={\cal R}_l(r)=(\rho,\gamma),\\
 r\equiv-1\bmod p,\qquad v_p(r^{p-1}-1)\le t,\qquad
 v_r(I_{N_n})\equiv1\bmod 2p^{t+l}.
 \end{gathered}                                                       \tag{H160}
\]
乘积中的 \(u\) 只遍历有理素数。其余素的带重联合值为单位元，允许各自非平凡。

在 \(p\) 处将 \(-1\) 提升为 \(X^{p-1}=\gamma\bmod p^{t+l}\) 的解。再要求 \(r\equiv3\bmod4,\ \Psi(r)=\rho\)。二次互反将每个 \((q/r)\) 化为规定 \((r/q)\)，它与 \(\chi_q(r)\) 的任一联合纤维有 \((q-1)/(2p)>1\) 个元素，故可避开 \(r\equiv1\bmod q\)。中国剩余定理和 Dirichlet 定理给任意大的此种素。取 \(r\nmid2pS\prod_i a_i\)。此时 \(b_r\) 与 \(2pV\) 互素，可在 §20.4 的倍率条件之外加
\[
 \mu\equiv1\bmod p^{t+l},\quad b_r\mid\mu,\quad
 v_r(\mu)=m\ge h_r^\circ,\quad m+h_r^\circ\equiv1\bmod 2p^{t+l}.
\]
这就在**每层**给出 (H159) 的指定重数。

剩下的是在原素处控制整层。沿此族 \(U_{N_n}^{p-1}\equiv\lambda\bmod p^{t+l}\) 最终成立，由 (H142) 的同一展开，第一情形的极限多出因子 \(\mu^{p-1}\equiv1\)，第二情形不变。由 (H139)–(H140)，每个 \(v_q(I_{N_n})\) 都可独立取任意预定的充分大整数，并独立指定除去该幂后的首个单位位在模 \(2p\) 次幂商中的值。确切地说，固定 \(v_q(n-\tau_q)\) 后自由指定下一位，再取 \(n\) 充分大使误差不影响该位。分母 \(D_{N_n}\) 在此商中的类不随 \(n\) 变化。取 \(q_0\) 达到 \(t\)，则 \(q_0^{p-1}\) 生成 \((1+p^t\mathbf Z_p)/(1+p^{t+l}\mathbf Z_p)\)。调整这一重数即可使 \(P_n^{p-1}\equiv\gamma\)。

最后 \(I_{N_n}=\pm p^{h_{N_n}}P_n\prod_q q^{v_q(I_{N_n})}\)。对 \(\chi_q\)，符号无影响，\(h_{N_n}\bmod p\) 最终固定。对 \((q/P_n)\)，在保留 \(I_{N_n}\) 符号的情况下对 \((q,I_{N_n})\) 用 Hilbert 乘积公式。二处的校正由 \(I_{N_n}\equiv p^{1-J}\bmod4\) 固定。在 \(p\) 处因 \(q\equiv1\bmod p\) 该项为一，在 \(q\) 处得到去幂单位的符号乘 \((-1/q)^{v_q(I_{N_n})}\)。两个字符可由同一个自由单位位给出任意一对值。这就证明了 (H160)。

在这个构造中，\(r\) 的重数不随 \(n\) 变化，故它在同倍率的两层之比中消去。下节改变指标族，§22 则保留固定倍率并明确放宽哪一条全局条件。

<a id="one-or-two-primes-for-the-whole-changing-product"></a>

### 21.4 同一个整点、一个预先固定的变倍率族与一至两颗素

固定任一满足 §20.4 同余的 \(\mu\)，令 \(h_q=v_q(g-1)\)。只加一个随层数线性增长的因子，取
\[
 C=2p\prod_{q\in\mathcal Q}q^{h_q+1},\qquad
                 N_n=p\mu g^n(1+Cn).                                  \tag{H161}
\]
整个序列在指定外素及目标以前选定。任给有限素集 \(T\)、\(l\ge1,\ \rho\in\mathcal A,\ \gamma\in(1+p^t\mathbf Z_p)/(1+p^{t+l}\mathbf Z_p)\)，用 (H144) 的 \(P,\Delta_r\) 而改取 (H161) 的两个指标。有任意大的 \(n_*,n'\) 及两颗不同素数构成的集合 \(R\)，满足
\[
 \begin{gathered}
 r\notin T,\quad r\nmid2pS\prod_i a_i,\quad r\equiv-1\bmod p,\quad
 v_p(r^{p-1}-1)=1,\quad\Delta_r=1\qquad(r\in R),\\
                  {\cal R}_l(P)={\cal R}_l\Big(\prod_{r\in R}r\Big)
                         =(\rho,\gamma).
 \end{gathered}                                                       \tag{H162}
\]
若 \(\gamma\not\equiv1\bmod p^{t+1}\)，亦可只取一颗素，深度恰为 \(t\)。所有选中素都避开三边全部层值，并且自动满足同一点的 (H157)，其中 \(\lambda_s(r)\) 由 \(\Psi(r)\) 给出。

**证明。** 在每个 \(q\in\mathcal Q\) 上，函数
\[
 n\longmapsto \frac{n\log_q g+\log_q(1+Cn)}{q^{h_q}}
\]
的任意差商都模 \(q\) 等于 \(\log_q(g)/q^{h_q}\ne0\)。这是 \(\mathbf Z_q\) 到自身的等距双射，满射可逐位提升。因此 (H140) 及自由单位位的证明保持，只把 \(\tau_q\) 换成此函数在 \(\log_q(\nu_q/(p\mu))/q^{h_q}\) 处的逆像。\(p\) 处另规定 \(n'\equiv n_*\bmod p^{t+l}\)，则 (H142) 中去野单位之比的 \(p-1\) 次幂最终为 \(1\bmod p^{t+l}\)。确实 \(1+Cn\) 恒为 \(p\) 进单位，(H142) 展开在这些单位上一致，第一情形的首项乘 \(\mu(1+Cn)\)，第二情形的首项不变。

如 (H160) 选素。要两颗深度一的素时，把 \(\gamma\) 分成两个深度一因子的乘积，例如 \(1+p\) 与 \(\gamma/(1+p)\)。把 \(\rho\) 任意拆成两份。每颗素都取 \(3\bmod4\)，要求 \(q\nmid r-1\) 对所有原素成立。按递增顺序选得比 \(T\) 中各素及 \(\mu\) 都大，并使第二颗不为一模第一颗。此时 \(b_r\) 与 \(C\) 及所选各素均互素。对两个层数均规定 \(b_r\mid1+Cn\)，另规定
\[
        v_r(1+Cn_*)=m_r,\qquad v_r(1+Cn')=m_r+1,\qquad m_r\ge h_r^\circ .
\]
由 (H159) 已有 \(\Delta_r=1\)。

对 \(T\) 中其余需要固定重数的素 \(u\nmid2pV\)，如 §20.4 用周期 \(K_u u^j\)；线性因子 \(1+Cn\) 也保留这个周期，因为 \(K_u\) 含 \(u-1\)。先在每颗原素取 \(v_q(n_*-\tau_q)\) 足以吸收全部 \(K_u\) 的 \(q\) 部分。按前段选定 \(n_*\) 后，取 \(j\) 足以保持各处准确重数，再令 \(n'\equiv n_*\) 模这些周期。选中素大于所有 \(u\)，所以不整除任何周期。两个层数共有的 \(b_r\) 条件与保持周期相容，也不涉及原素、\(p\) 或选中素。对原素按 (H144) 改变 \(q_0\) 处的重数 \(2k\) 以给出 \(\gamma\)，再由 (H152) 的自由单位位同时给出 \(\rho\)。各步选取可用任意大的代表，确保 (H139) 的误差及野处误差均不影响计算。这证明 (H162)。

这里的变倍率恰好使选中素上的指数重数可以变化。在原层或 §20.4 的固定倍率族中，不能用上述选择 \(v_r(1+Cn)\) 的步骤。

<a id="fixed-multiplier-and-local-points-at-prescribed-depth"></a>

## 22. 固定倍率的局部检验能否限制联合乘积

本节不假设存在费马整点。固定素数 \(p\ge37\)，在 \(K=\mathbf Q(\zeta_p)\) 中使用两种情形任一组 \(J_s,d_s\)，普通类群总 \(p\)-秩任意。固定非空有限集 \(\mathcal Q\) 中互异的 \(q\equiv1\bmod p^2\)、它们的边标、正重数、(H110) 的标记和字符。把这些数据给出的正整数记为 \(R_s^{\rm ref}\)，定义 \(\Psi,\lambda_s,D,g,t\) 同前。此处的 \(R_s^{\rm ref}\) 只规定字符和平方类。各处的线性根及 \(R_s=-a_s/t_s\) 由当地坐标求出，**未强加 \(R_s=R_s^{\rm ref}\) 这个有理数等式**。

**定理。** 给定任意深度 \(1\le h\le t\) 和要避开的有限素集。可取 \(\#\mathcal Q+1\) 颗集外不同素 \(r\equiv3\bmod4,\ r\equiv-1\bmod p,\ v_p(r+1)=h\)，每处固定一个 \(\mathbf Z_r\) 费马点，三坐标、三个线性和及 \(S\) 均为单位。它们满足三条线性根条件、\((R_s/r)=(R_s^{\rm ref}/r)\)，以及每个标记上的 (H155)、(H157)。可取同一个正奇倍率 \(\mu\) 兼容 §20.4 给定的原素单位同余，令 \(N_n=p\mu g^n\)。在这些固定点上，任给每个选中素的整数 \(\delta_r\)，可以用同两个任意大的层数使
\[
          v_r(I_{N_{n'}})-v_r(I_{N_{n_*}})=\delta_r
                              \qquad\text{对全部选中素}.              \tag{H163}
\]
这里 \(I_N\) 在每个选中素按当地坐标计算。因而对每个 \(l\ge1\)，选中素的乘积 \(\prod_r r^{\delta_r}\) 的 \({\cal R}_l\) 取遍
\(\mathcal A\times (1+p^h\mathbf Z_p)/(1+p^{t+l}\mathbf Z_p)\)。可同时在 \(\mathcal Q\) 及 \(p\) 上对两个层数各自施加任意有限精度的同余，包括 (H144)、(H152) 选层用的同余。全部选中素都避开各层的三条圆分值。以下证明分开处理剩余点、固定提升和公共层数。

### 22.1 三族切线的幂类

在 \(r\equiv-1\bmod p\) 处，取 \(\mathbf F_{r^2}\) 的本原 \(p\) 次根 \(z\)。在光滑费马曲线 \(X\) 上，§21.1 的 \(B_{s,j}\) 是范数一环面 \(U\) 的有理函数。这里 \(U(\mathbf F_r)=\ker(\mathbf F_{r^2}^{\times}\to\mathbf F_r^\times)\)，箭头为范数。在每族只取 \(1\le j\le(p-1)/2\)，负标签取逆。记 \(P_{s,j}\) 为 \(a_s=0,\ a_{s+1}+z^j a_{s+2}=0\) 的点，则
\(\operatorname{div}B_{s,j}=p(P_{s,j}-P_{s,-j})\)。

若 \(\prod B_{s,j}^{m_{s,j}}\) 在几何函数域中为 \(p\) 次幂，则
\[
             \sum_{j=1}^{(p-1)/2}j\,m_{s,j}=0\bmod p
                           \qquad(s=1,2,3).                            \tag{H164}
\]
确实，其根在第 \(s\) 族的除子系数为 \(m_{s,j}\) 的奇延拓，在 \(0\) 处填零。把该除子依次作用另两坐标分别乘 \(z\) 的自同构减一。其余两族消去，在第 \(s\) 族得到循环二阶差分，仍为主除子。仅在此族支撑的主除子，其各系数模 \(p\) 相同。因为令 \(a_s\) 乘 \(z\) 固定该族每个点，函数在此作用下只乘常数，而局部参数 \(a_s/a_{s+2}\) 在每点都乘 \(z\)。因此循环二阶差分模 \(p\) 恒定，原系数是标签的至多二次多项式。奇性使它为一次单项式，(H164) 由半组平方和为零得到。若上述乘积为 \(p^2\) 次幂，则逐个 \(P_{s,j}\) 取赋值直接给 \(p\mid m_{s,j}\)。这两项只需尖点关系的一部分，已在剩余特征中直接证明。[完整尖点关系的对照](FERMAT_CUSPIDAL_FUNCTION_CLASSIFICATION_AND_DIRICHLET_WINDOW.md)

取 \(m=p\)（\(h=1\)）或 \(m=p^2\)（\(h\ge2\)）。规定 \(B_{s,j}\) 在 \(U(\mathbf F_r)/U(\mathbf F_r)^m\) 的目标 \(\eta_{s,j}\)。在深度一取全一。在更深处，选生成元 \(b\) 并令 \(z=b^{k_r}\)，它有阶 \(p\)，因为 \(p\nmid r-1\)。写 \(\lambda_s(r)(z)=z^{u_s}\)，取
\[
                  \eta_{s,j}= b^{-2p u_s j}\bmod U(\mathbf F_r)^{p^2}.
\]
这样在浅处 \(D_s(z^c)\) 是 \(p\) 次幂，(H157) 中的根可唯一选定。在深处
\(D_s(z^c)^{k_r/p}=z^{-2u_sc(p-1)}=z^{2cu_s}\)，正是 (H158)。因 \(D_s(z^c)^{k_r}=1\)，可在剩余域开 \(p\) 次根，任一根均满足 (H157)。此处 \(f_r=2\)。每种深度的 \(B_{s,j}\) 本身都能在 \(U(\mathbf F_r)\) 开 \(p\) 次根。

**所需剩余点存在。** 在删去各 \(B_{s,j}\) 的零极点后，考虑 \(U\) 中的覆盖 \(Y_{s,j}^{m}=B_{s,j}/\eta_{s,j}\)，取上述具体代表。因 \(m\mid r+1\)，几何甲板群 \(U[m]\) 上 Frobenius 的作用是升 \(-r\) 次，故平凡。用有理尖点 \(Q=(0:1:-1)\) 作基点，各 \(B_{s,j}(Q)\) 均为 \(\pm z^{b_s j}\)，其中 \(b_s\) 与 \(j\) 无关。对任一几何 \(m\) 次幂关系，其指数向量作用在 \(B(Q)/\eta\) 上所得元素都在 \(U(\mathbf F_r)^m\)。浅处用 (H164)，深处用各指数被 \(p\) 整除及 \(B_{s,j}(Q),\eta_{s,j}\in U(\mathbf F_r)^p\)。

具体地，在 \(Q\) 的纤维取一个几何点，Frobenius 对它的平移属于 \(U[m]^{3(p-1)/2}\)。几何单值群的消灭子恰由几何 \(m\) 次幂关系组成，因为对应的根单项式不随几何单值变化恰当它在几何函数域中。上段说明每个这样的单项式在该纤维都由 Frobenius 固定。有限阿贝尔群对偶遂使此平移属于几何单值群，每个几何连通分量都定义在 \(\mathbf F_r\) 上。

另规定三个 \(x_i\) 的任意二次符号。它们的几何平方类独立，因为在 \(P_{s,j},\ j\ne0\) 处只有 \(x_s\) 的赋值为一，余者为零。三个经常数扭曲的平方根给出次数八的几何连通覆盖，与上述任一分量的奇数次覆盖线性无交。所得分量的次数仅以 \(p\) 为界，分歧温和且仅在尖点。Riemann–Hurwitz 公式给只依赖于 \(p\) 的属上界。由 Weil 界，所有充分大的此类 \(r\) 上都有满足要求的有理剩余点，且可去掉只依赖于 \(p\) 的有界个数的额外点。因 \(p\nmid r(r-1)\)，三条线性和乘 \(p^{J_i}\) 都能唯一开单位根。令 \(\varepsilon_i=(p/r)^{J_i}(R_i^{\rm ref}/r)\) 即给所需的 \(R_i\) 平方类。[Riemann–Hurwitz 公式](https://stacks.math.columbia.edu/tag/0C1B) · [Serre，Weil 界](https://www.numdam.org/item/CJPS_1985__6_/)

<a id="fixed-local-points-and-two-common-indices"></a>

### 22.2 一次选定当地坐标，随后只动两个层数

在上节的开集上再避开 \(S=0\)、任何非空带符号子和 \(\sum e_i L_i^*=0\)（\(e_i=0,\pm1\)）以及微分
\[
             \Omega_\varepsilon=\sum_i c_{\varepsilon_i}L_i^*
                                                \frac{dx_i}{x_i}       \tag{H165}
\]
的零点。齐次权相同，取仿射片计算即可。这些例外的个数只以 \(p\) 为界。验证非恒零时在第 \(s\) 族取参数 \(v=a_s\)，令 \(a_k=1,\ a_j=-\xi(1+v^p)^{1/p}\)，其中 \(\xi\ne1\) 为 \(p\) 次单位根。在零处 \(L_s^*=0,\ 4L_j^*=\xi^{-2},\ 4L_k^*=\xi^{-1}\)，所以非空带符号子和均非恒零。若两系数不同，选择这样的 \(j,k\)，则 \(\Omega_\varepsilon/dv\) 的常数项为 \((c_{\varepsilon_k}-c_{\varepsilon_j})/(4\xi^2)\)。若三者同为 \(c\)，则
\[
  \frac{\Omega_\varepsilon}{c\,dv}
           =-\frac{v^{p-1}}{\xi(1-\xi)}+O(v^p).
\]
确实，\(P_s=-v^p/(1-\xi)+O(v^{2p})\)，另两项 \(P_j,P_k\) 模 \(v^p\) 为 \(1/(1+v),1/(\xi-v)\)。两个对数导数为 \(-1/(1+v)+v^{p-1}\) 与 \(1/(\xi-v)-v^{p-1}\) 模 \(v^p\)，首两分式的加权贡献互消。加上第 \(s\) 项后，\(v^{p-1}\) 系数为 \((1-\xi)/(4\xi^2)-(1+\xi)^2/(4\xi^2(1-\xi))=-1/(\xi(1-\xi))\)。只须剔除有限多个小特征。

设 \(b_r\mid\mu,\ r\nmid\mu\)。在选中点的光滑剩余圆盘用一个坐标 \(v\) 作局部参数，令 \(\theta_i\) 为 \(x_i\bmod r\) 的 Teichmüller 提升，\(\ell_i(v)=\log_r(x_i(v)/\theta_i)\)。当 \(u=p\mu g^n\) 时，\(\theta_i^u=\varepsilon_i\)。在 \(u_0=p\mu\) 附近对指数作解析延拓
\[
          F_r(u,v)=\sum_i L_i^*(v)
                    f\bigl(\varepsilon_i\exp_r(u\ell_i(v))\bigr).
\]
在 \(u=u_0\) 有 \(F_r\equiv0\bmod r\)，对 \(v\) 的导数模 \(r\) 为 \(u_0\Omega_\varepsilon/dv\)，是单位。Hensel 引理和隐函数定理给 \(u_0\) 邻域内解析的唯一根 \(v=H_r(u)\)。

这个函数在任何小圆盘都非常数。否则固定其值 \(v_*\)，清分母得到一个在 \(u\) 的开集为零的有限指数和。不同指数的 \(\exp_r(u\ell)\) 线性独立，在开集内任一点依次微分即得 Vandermonde 矩阵。取三个 \(\ell_i(v_*)\) 所生成的无挠有限生成加法群的一组整基，以 Laurent 单项式 \(X^{m_i}\) 表示它们。因此在特征零的有理函数域有
\[
                 \sum_i L_i^*(v_*) f(\varepsilon_i X^{m_i})=0 .
\]
若某个 \(m_i\ne0\)，把变量代成同一个不定元的整数次幂，令所有非零 \(m_i\) 对应的幂次非零。令不定元趋零。因 \(f(0)=-\epsilon_p,\ f(\infty)=\epsilon_p,\ f(\pm1)=0\)，得到被排除的非空带符号子和。若全部为零，则各 \(x_i(v_*)\) 都是单位根。它们都异于一，且由定义满足 \(\sum_i x_i/(x_i-1)=1\)。嵌入复数后左边实部为 \(3/2\)，矛盾。

对有限组所选素，把 \(e\) 取为所有 \(\operatorname{ord}_r(g)\) 的公倍数，再增加所需的有限个 \(r\) 因子，使 \(u_e=p\mu g^e\) 同时在上述邻域。可使所有 \(H_r'(u_e)\ne0\)。事实上取这样的正整数 \(e\) 趋近各处的零，\(u_e\) 逐处趋近 \(u_0\) 且互异。非零解析导数的零点孤立。现在固定每个当地坐标 \(v_*=H_r(u_e)\)。由隐微分，\(\partial_u F_r(u_e,v_*)\ne0\)。对 \(n\equiv e\bmod\operatorname{ord}_r(g)\) 且 \(v_r(n-e)\) 充分大而有限，有
\[
                    v_r(I_{N_n})=A_r+v_r(n-e)                         \tag{H166}
\]
其中 \(A_r\) 是固定整数。因为 (H136) 的其余因子都是单位，且 \(v_r(g^{n-e}-1)=v_r(g^{\operatorname{ord}_r(g)}-1)+v_r(n-e)\)。\(e\) 层为当地的精确零，实际比较只取不等于 \(e\) 的两层。[解析零点与局部幂级数](https://kconrad.math.uconn.edu/blurbs/gradnumthy/strassmannapplication.pdf)

### 22.3 同一有限组上的全部联合值

按 §21.3 逐次取足够大的素数。前 \(\#\mathcal Q\) 颗在 \(\Psi\) 下分别为 \(\mathcal A\) 的各个阶 \(2p\) 因子的生成元，末颗在 \(\Psi\) 下为一。各素均有 \(v_p(r+1)=h,\ r\equiv3\bmod4\)，且 \(r-1\) 不被任何 \(q\in\mathcal Q\) 或较早所选素整除。可同时使各 \(b_r\mid\mu,\ r\nmid\mu\)，并保留 §20.4 的原素和奇偶同余。这里 \(\mu\) 可在相应的同余类中选择。每个 \(\operatorname{ord}_r(g)\) 都与 \(p\)、各原素和全体选中素互素。对每个 \(r\) 把 \(v_r(n_*-e)\) 和 \(v_r(n'-e)\) 取为相差 \(\delta_r\) 的两个充分大整数，再合并所有周期及原素同余，中国剩余定理给任意大的层数。由 (H166) 得 (H163)。最后一颗素的 \(r^{p-1}\) 生成 \(1+p^h\mathbf Z_p\) 的每个有限层商，故先指定 \(\Psi\) 再用它调整最后一个分量即得全部目标。

**证明的边界。** 甚至把所有原标记在深素处的第二读数 (H158)、同一固定倍率、同层重数差、三份平方类及同一组 \(d_s\) 都列入，所选局部点仍容许全部联合值。这是对所列逐素条件的检验。它没有规定未选中素的重数，也没有使这些固定的当地坐标成为同一有理点的像。对事先指定的最小倍率、原塔 \(N=p^b\) 或同一整点产生的全部支撑，(H163) 不能代替全局定理。§21.3 和 §21.4 使用同一假想整数点，分别保留了单层或改变了指标族。

<a id="integral-stickelberger-tests-at-all-markings"></a>

### 22.4 同一条边的标记必须来自同一个根

回到 §21 的同一假想整数点。令 \(\sigma_c\zeta=\zeta^c\)，取任意正整数 \(c\) 与 \(p\) 互素。定义
\[
 H_c=\frac{(c-\sigma_c)\Theta}{p}
     =\sum_{h=1}^{p-1}\left\lfloor\frac{ch}p\right\rfloor\sigma_h^{-1},
 \qquad E_{s,c}=(B_s^{\rm lin})^{H_c}.
\]
则有整群环给出的等式及其剩余检验
\[
 E_{s,c}=T_s^c/\sigma_c T_s\ \in K^{\times p},\qquad
 E_{s,c}(z)^{k_r}=1\qquad\text{对 §21.1 的每个 }r,z.                 \tag{H167}
\]
事实上，\(\sigma_c\Theta\) 在 \(\sigma_h^{-1}\) 前的系数是 \(ch\) 模 \(p\) 的最小正剩余。对第一个等号的两边取 \(p\) 次幂后由 (H110) 相等。两边又都一模 \(\pi^2\)，由 \(B_s^{\rm lin}\) 的归一化及 (H111) 的证明可知，故不差非平凡的 \(p\) 次单位根。将 \(\sigma_c\) 延拓为固定 (H111) 中所有加性单位根的自同构。此时 \(\beta_s^c/\sigma_c\beta_s\) 在 \(K\) 上的每个自同构下不变，因为 \(\beta_s\) 所乘标量在 \(\mu_p\) 内，且圆分扩张在有理数上为阿贝尔扩张。这给出 \(E_{s,c}\) 在 \(K\) 内的 \(p\) 次根，剩余检验随即成立。这里只用经典整 Stickelberger 算子。[与逐权检验的比较](FERMAT_NEGATIVE_AUXILIARY_PRIMES_AND_COORDINATE_DIVISIBILITY.md)

在一颗素处，(H167) 的末式恰能补齐从一个标记构造所有 \(T_s\) 剩余值所需的相容性。固定一边并略去 \(s\)。若已有一个 \(\tau^p=D(z),\ \tau^{k_r}=\lambda(r)(z)^{f_r}\) 的解，取
\(\tau_c=\tau^c/E_c(z)\)。由 \(H_{c+p}=H_c+\Theta\) 及 \(H_{ab}=aH_b+\sigma_b H_a\)，可知 \(\tau_{c+p}=\tau_c,\ \tau_{ab}=\tau_b^a/E_a(z^b)\)。所有 \(\tau_c\) 满足相应的 (H157)。再令 \(A=\tau_r/\tau^r\in\mu_p\)，由上式和有限域 Frobenius 得 \(\tau_{cr}=A^c\tau_c^r\)。迭代得
\(\tau=\tau_{r^{f_r}}=A^{f_r r^{f_r-1}}\tau^{r^{f_r}}\)，故 \(A=1\)。这正给出标记间的 Frobenius 关系。此处只断言有限域的等式。深素处 (H167) 的剩余式已由各标记的 (H158) 相除给出。浅素处若逐个标记任意开根则可能漏掉 (H167)。§22.1 所选 \(B_{s,j}\) 全是 \(p\) 次幂，因而 (H163) 在加入 (H167) 的剩余式后仍成立。

**可复核算例。** [有限域和提升脚本](verify_fixed_multiplier_local_characters.py) 在 \(p=37,\ r=240943,\ z=12015+148509i,\ i^2=-1\) 处取 \((1,109622,233777)\)。三边全部标记均通过 (H155)。对 \(c=1,2\) 读出 \((2c)^{-1}\log_z D_s(z^c)^{k_r/p}\)，第二情形方向 \(d=(1,0,2)\) 得 \((30,32),(5,12),(33,21)\)，第一情形方向 \(d=(18,9,10)\) 得 \((35,0),(12,19),(31,19)\)。同一边两数都不相等，故均被排除。浅素处，脚本对两种方向分别取两颗素和两处固定坐标。能逐标记解 (H157)，同两个指标的两处重数分别为 \((4,5),(4,6)\)，但 \(c=2\) 的 (H167) 失败。这些例子检验条件之间的差别。加入 (H167) 后的存在性由上面的覆盖证明保证。

<a id="a-finite-height-range-from-effective-abc"></a>

## 23. 由有效 \(abc\) 及其单点证明限定全部剩余指数

**输入及范围。** 本节将 OpenAI 数学仓库 2026 年 12 月 12 日发布版本中的有效 \(abc\) 作为外部输入，给出两种情形共同的有限范围。使用的是对互素正整数的算术估计，不用费马方程的模性定理。以下 \(B=2\,147\,483\,867\)，且 \(B\le p\) 为素数。普通类群总 \(p\)-秩任意。设 \(x^p+y^p=z^p,\ 0<x\le y<z\) 为本原解，记自然对数
\[
       H=p\log z,\qquad R=\log\operatorname{rad}(xyz).
\]
§4 的线性因子分解以及根基的定义给
\[
                 H>p(p-1)\log2,\qquad R<3H/p .                    \tag{H168}
\]

**第一层上界。** [有效估计的精确声明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/EffectiveABC.lean#L15-L57)与[证明入口](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Main.lean)使用 \(0<\eta<1/2\)。置
\[
 s_0=2^{\lceil64000/\eta\rceil},\qquad d_0=2^{s_0^{50}},
 \qquad H_0=2^{d_0^3}.
\]
若互素正整数 \(a+b=c\) 有 \(\log c\ge H_0\)，则 \(\log\operatorname{rad}(abc)>(1-\eta)\log c\)。取 \(\eta=64000/128001\) 与 \((a,b,c)=(x^p,y^p,z^p)\)。按 (H168)，\(R<H/2\)，故
\[
                p\log z<H_0,\qquad s_0=2^{128001}.                 \tag{H169}
\]
此处直接使用对数定理，其门槛不同于[英文预印本定理 A](https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L124-L155)的六层塔。对版本、外部检查及其界限见[文献核对](LITERATURE_REVIEW.md#effective-abc-source-20261213)。

**直接用单点证明降低上界。** 设
\[
 \epsilon=\frac{1-3/B}{100},\quad
 s=\lceil\exp(40/\epsilon)\rceil,\quad
 k=2^{\lceil s^{300}/\log2\rceil},\quad H_*=\exp(1000 k^{10000}).
\]
则
\[
                    p\log z < H_* < H_0 .                           \tag{H170}
\]
这里用到原证明内部一个比最终声明更灵活的命题。为便于独立检查，逐项说明其接口与代入。

1. [有理三元组](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Rational/Base.lean#L15-L38)按小加数在前，指定其对数高度和根基对数。[单点参数](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Params.lean#L12-L35)要求 \(s\ge10^{10}\)，\(k\) 为二的幂且 \(k\ge\exp(s^{300})\)，\(X\ge\exp(k^{10000})\)，\(H=X^{1000}\)，正整数 \(q,T\) 满足 \(H^3\le q\le H^4,\ T=k^6q/s^3\)。[例外数据](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Rational/Case.lean#L19-L35)另要求 \(0<\epsilon\le1/100,\ 40\le\epsilon\log s,\ R\le(1-100\epsilon)H\)。
2. 原证明排除了**任一组**上述数据。[有理归约中的 build 和末段](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Rational/Deduction.lean#L103-L150)先以直线非消失定理将任意这样的例外数据变成单目标判据的反例，再用判据排除。所需两项分别为 [Line.nonvanishing](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Line/Nonvanishing.lean) 与 [one_target](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/OneTarget.lean)。这里直接使用构造与判据，不需要最终声明中对任意 \(\eta\) 的统一放缩。该构造在源文件内是局部引理，本节是对它的数学引用，没有另行导入或编译这个引理。
3. 假设 \(H\ge H_*\)，取 \(X=H^{1/1000},\ q=s^3\lceil H^3\rceil,\ T=k^6\lceil H^3\rceil\)。前两项界由定义给出。\(H\ge2s^3\) 使 \(q\le2s^3H^3\le H^4\)。又 \(40\le\epsilon\log s\)，且 \(R<3H/p\le3H/B=(1-100\epsilon)H\)。故全部条件满足，矛盾。
4. 为比较两个阈值，\(s<2^{6000}\)，因为 \(40/\epsilon<4001\) 且 \(\log2>0.69\)。故 \(\log_2 k<2^{1800002}\)，\(\log_2\log H_*<2^{1800017}\)，而 \(\log_2\log H_0=3\cdot2^{6400050}+\log_2\log2\)。得 (H170)。

**尚须检查的精确有限区间。** 两种情形仅余
\[
 B\le p<\frac{1+\sqrt{1+4H_*/\log2}}2,\qquad
           2^{p-1}<z<\exp(H_*/p).                                  \tag{H171}
\]
第二情形若引用 [Mihăilescu–Rassias 定理 1](https://arxiv.org/pdf/2108.08580#page=2)，则 \(H\ge p(5/2)^{p-1}\log p\)，还须满足
\[
             B\le p<1+\frac{1000k^{10000}}{\log(5/2)}.               \tag{H172}
\]
若只采用外部主定理而不引用内部构造，(H171) 改用 \(H_0\)，(H172) 分子改用 \(\log H_0\)。按素指数和坐标的整数界即可作停机的枚举，实际也可先用 (H1)–(H2a) 的三边筛。上述区间极大，本文没有完成这项枚举。§5 所需的高度估计仍要强到连区间左端也能排除。

<a id="two-slot-pade-and-simple-zeros"></a>

## 24. 两层 Witt 坐标上的显式 Padé 多项式

这里直接处理三个数都是高次幂的情形。[有效 \(abc\) 的单点判据](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Criterion.lean)把两件事分开。一件是在有限特征构造同一组多项式，在很多整数中心给出相同的截断展开。另一件是证明带有指定高度节省的数据不可能存在。§§24–26 给出第一件事的另一种证明及参数选择，仍引用第二件事的外部定理。本节只涉及有限特征代数。

### 24.1 有限对数的两个多项式

用 \(l>2\) 表示辅助素数，与费马指数 \(p\) 无关，工作在 \(\mathbf F_l\)。令 \(m=(l-1)/2\)，设
\[
 L(T)=\sum_{i=1}^{l-1} T^i/i,\qquad
 Q(T)=\sum_{j=0}^m\binom mj^2(1-T)^j,\qquad
 P(T)=[Q(T)L(T)]_{\le m}.
\]
末一符号表示只保留次数至多 \(m\) 的项。则
\[
 Q L-P\equiv0\bmod T^l,\qquad
 (1-T)(P'Q-PQ')-Q^2=-T^{l-1}.                                     \tag{H173}
\]
事实上 \(Q_j=[T^j]Q=(-1)^j\binom mj\binom{2m-j}{m}\)，由 Vandermonde 求和即得。对 \(m<d\le2m\)，\([T^d]QL=\sum_{j=0}^m Q_j/(d-j)\)。多项式 \(\binom{2m-J}m\) 在 \(J=d\) 为零，故除以 \(d-J\) 后次数为 \(m-1\)。其 \(m\) 阶差分为零，给第一式。又 \(Q(0)=\binom{2m}m\ne0\)，且 \((1-T)L'=1-T^{l-1}\)。因此第二式左边在零点有阶至少 \(l-1\)。\(P'Q-PQ'\) 次数至多 \(2m-2\)，而 \(Q_m=(-1)^m\)，故最高项确为 \(-T^{l-1}\)。

### 24.2 三个方向与非消失

记长度二的 Witt 变元为 \(X=(X_0,X_1),Y=(Y_0,Y_1)\)，两层权分别为 \(1,l\)。记 \(W=X+Y\)，其加法公式为
\[
 W_0=X_0+Y_0,\qquad W_1=X_1+Y_1-C_l(X_0,Y_0),\quad
 C_l(A,B)=\frac{(A+B)^l-A^l-B^l}{l}.
\]
最后一个多项式先在整数上除，再约化。乘积的第二坐标为 \(X_0^lY_1+Y_0^lX_1\)。对次数至多 \(m\) 的 \(R\) 记 \(R_h=X_0^mR(W_0/X_0)\)。由 (H173)，\(S=(P-LQ)/T^l\) 是次数至多 \(m-1\) 的多项式。令
\[
 \begin{split}
 F&=(X_0^lY_1-Y_0^lX_1)Q_h-(X_0Y_0)^lP_h,\\
 \mathscr D&=\partial_{Y_0}-Y_0^{l-1}\partial_{Y_1}.
 \end{split}                                                        \tag{H174}
\]
则
\[
 F=X_0^l Q_h W_1-W_0^l Q_h X_1+
                   X_0^l W_0^l(S_h-P_h).                            \tag{H175}
\]
确实 \(C_l(X_0,W_0-X_0)=-X_0^l L(W_0/X_0)\)，因为 \(\binom li/l\equiv(-1)^{i-1}/i\bmod l\)。代入给出 (H175)。

在每个 \(X_0Y_0W_0\ne0\) 的点，不论第二坐标为何，\(F,\mathscr D F\) 中至少一个非零。令 \(T=W_0/X_0,\ V=Y_1/Y_0^l-X_1/X_0^l\)。若 \(F=0\)，则 \(VQ(T)=P(T)\)；由 (H173) 第二式 \(Q(T)\ne0\)。因为 \(\mathscr D V=-1/Y_0,\ \mathscr D T=1/X_0\)，
\[
             \mathscr D(VQ-P)
                 =\frac{T^{l-1}}{X_0(1-T)Q(T)}\ne0
                         \qquad(F=0).                               \tag{H176}
\]
前面的归一化因子 \(X_0^{l+m}Y_0^l\) 非零，结论成立。

记 \(F^\circ\) 为 \(F,\mathscr D F\) 的任一个。它至多一次含第二坐标，权次至多 \(2l+m\)。按 (H174) 的表达，每一项分别含 \(X_0^l\) 或 \(X_1\)，以及 \(Y_0^{l-1}\) 或 \(Y_1\)。按 (H175) 的表达，每项含 \(W_0^{l-1}\) 或 \(W_1\)，因为 \(\mathscr D W_1=-W_0^{l-1}\)。这两种表达都适用于同一个多项式。它们给出在三个方向上同时保留整除的办法。以 \(G=BR^{100}\) 为例，
\[
 G_0=B_0R_0^{100},\qquad
 G_1=B_1R_0^{100l}+100 B_0^l R_0^{99l}R_1.
\]
当 \(l\ge101\) 时，\(G_0^{l-1}\) 和 \(G_1\) 均可被 \(R_0^{99l}\) 整除。该论证只利用两层。下文还须处理整数中心的加法关系在变元扰动后不再是恒等式的影响。

<a id="two-block-certificates-for-every-integer-center"></a>

## 25. 高次幂的两组整数矩阵与所有中心的共同展开

**范围及参数。** 对两种情形，沿用 §23 的 \(a=x^p,\ b=y^p,\ c=z^p,\ a+b=c,\ H=\log c,\ p\ge B\)。这里只用正整数、互素和 \(a\le b\)。以下参数替代 §23 对一般三元组所作的选择，\(s,k\) 在本节重新定义。置
\[
 \begin{split}
 s&=10^{10},\qquad k=2^{\lceil s^{300}/\log2\rceil},\qquad
 H_\dagger=\exp(1000 k^{10000}),\\
 \mathcal X&=H^{1/1000},\quad q_0=s^3\lceil H^3\rceil,\quad
 T=k^6\lceil H^3\rceil,\quad \rho=s^{-3},\quad J=\lfloor\rho T\rfloor.
 \end{split}                                                        \tag{H177}
\]
将证明 \(H<H_\dagger\)。反设 \(H\ge H_\dagger\)，则
\(\mathcal X\ge\exp(k^{10000}),\ H^3\le q_0\le H^4,\ T=k^6q_0/s^3\)。记号 \(T\) 从此表示正整数，§24 的局部变量不再使用。令 \(\mathcal L\) 为 \([H^{50},H^{100}]\) 中的全部素数。下面的中心包括原点 \(*\) 和每个 \(\ell\in\mathcal L\) 对应的一个点。辅助特征 \(l\) 在这些中心选定后再任意取充分大的素数。

### 25.1 一组整系数多项式和中心

令 \(x_1=x,x_2=y,x_3=z,\ a_i=x_i^p\)。作精确分解
\[
       a_i=b_i r_i^{100},\qquad
       b_i=x_i^{p\bmod100},\qquad r_i=x_i^{\lfloor p/100\rfloor}.
\]
以 \(h=\lceil e^{H/k}\rceil\) 为底，给六个数各用自己的数字变量，只共享底数变量。所有变量合记为 \(\mathbf t\)，个数为 \(f\)。对应的数字多项式写作 \(B_i,R_i\)，即 \(\sum_{j=0}^{d-1} t_j t_h^j\)，\(d\) 为各数的实际位数，故全次数正是 \(d\)。置 \(A_i=B_i R_i^{100}\)，\(d_i=\deg A_i\)，\(d_*=\max d_i\)。在原中心 \(\mathbf z_*\) 用实际底数与数字。有
\[
 f\le k,\qquad \|\mathbf z_*\|_\infty\le e^{2H/k},\qquad
 d_i\le101+k\log a_i/H,\qquad d_*\le k+101.                          \tag{H178}
\]
事实上每数的位数至多 \(1+k\log(\text{该数})/H\)，而 \(\log r_i\le H/100,\ \log b_i\le99H/p\)。六个位数加一给 \(f\le7+3k(1/100+99/p)\)。

**替代中心。** 对 \(\ell\in\mathcal L\) 写 \(M=\ell^s\)。可取整数中心 \(\mathbf z_\ell\) 满足
\[
 \mathbf z_\ell\equiv\mathbf z_*\bmod M,\quad
 \log\max(1,\|\mathbf z_\ell\|_\infty)\le\mathcal X^5,\qquad
 A_1+A_2=A_3,\quad \prod_i A_i\ne0                                  \tag{H179}
\]
（末两式在该中心取值）。构造如下。先找与 \(r_i\) 同余的小正整数 \(r_i'\)。因 \((r_1,r_2)=1\)，可暂交换前两个标号，使 \(r_1\) 是 \(\ell\)-单位。取 \(r_1',r_3'\in[1,M]\)，再使 \(1\le r_2'\le M^2,\ r_2'\equiv1\bmod r_1'\)，用中国剩余定理即可。给 \(b_i\) 取正代表 \(b_i^0\le M\)。保留 \(b_3'=b_3^0\)，令 \(b_1'=b_1^0+Mu,\ b_2'=b_2^0+Mv\)。线性方程
\[
 u(r_1')^{100}+v(r_2')^{100}
    =\big(b_3^0(r_3')^{100}-b_1^0(r_1')^{100}-b_2^0(r_2')^{100}\big)/M
\]
右边整，系数互素。取 \(0\le u<(r_2')^{100}\)，若 \(b_2'=0\) 则给 \(u\) 再加 \((r_2')^{100}\) 并相应改变 \(v\)。所得两数非零且绝对值至多 \(M^{305}\)。

给底数和每个多项式的非常数位各取原值在 \([1,M]\) 的代表。最后各自调整常数位，精确恢复上述 \(r_i',b_i'\)。常数位仍有原同余类，全部坐标绝对值至多 \(M^{3k}\)。由于 \(3k\log M\le300ks\log H\le \mathcal X^5\)，(H179) 成立。辅助点无需保持正性或互素性，只需要上述整数条件。

### 25.2 两个矩阵的定义

对两个分块分别取次数界 \(D_i\) 及固定因子 \(h_i\)（本段下标 \(i=1,2\) 指矩阵）：
\[
 \begin{array}{ll}
 D_1=\lfloor T(d_1+d_2+\tfrac12\max(d_1,d_2))\rfloor+J,&
 h_1=R_1^{98T}R_2^{98T},\\
 D_2=\lfloor(5/2)T d_*\rfloor+J,& h_2=R_3^{98T}.
 \end{array}                                                        \tag{H180}
\]
行指标是两个不相交的表。第 \(i\) 表列出所有 \(h_i(\mathbf t)\mathbf t^\alpha\)，其中 \(\alpha\) 非负且 \(|\alpha|\le D_i-\deg h_i\)。列指标是所有非负 \(\beta\) 满足 \(|\beta|\le J\)。定义 \(S_i(\mathbf z)\) 在另一表的行上为零，自己表内为
\[
   S_i(\mathbf z)_{\alpha,\beta}
       =[\mathbf v^\beta]\,h_i(\mathbf z+\mathbf v)
                                     (\mathbf z+\mathbf v)^\alpha . \tag{H181}
\]
所有表均非空，因为 \(d_j\ge100\deg R_j\)。矩阵在选择特征 \(l\) 之前已固定。

**共同展开命题。** 任给上述一个中心 \(\mathbf z_0\) 作为目标，任给充分大素数 \(l\)，存在多项式矩阵 \(G\)，行数是 \(S_i\) 的列数，列数是 \(S_i\) 的行数。它用 \(f\) 个长度 \(s\) 的 Witt 变元，系数在 \(\mathbf F_l\)。若 \(P_l=l^{s-1}\)，则每项权次至多 \(s^2TP_l\)，且通过权 \(\rho TP_l\) 有
\[
 \begin{split}
 G S_1(\mathbf z)&\equiv G S_2(\mathbf z)
                      &&\text{在每个中心 }\mathbf z,\\
 G S_1(\mathbf z_0)&\equiv I &&\text{在目标 }\mathbf z_0.
 \end{split}                                                        \tag{H182}
\]
整数中心按整数映射送进 Witt 环，加形式 Witt 增量后展开。第 \(j\) 层增量权为 \(l^j\)，第零层权为一。合同指所有不超过所列权次的项相等。矩阵 \(G\) 可随目标和 \(l\) 而变，必须同时适用于全部中心。

### 25.3 两层证明与升层

先作长度二的版本，权次及截断界中的 \(P_l\) 换为 \(l\)。设 \(\mathbf Z=(\mathbf Z_0,\mathbf Z_1)\) 为 \(f\) 个 Witt 变元。将 \(A_1,A_2,A_3\) 在 Witt 环中代入，得到 \(X,Y,Z'\)。记 \(W=X+Y,\ E=W-Z'\)。取 \(l\ge101\) 且不整除任何中心的 \(\prod A_i\)，排除的素数有限。按 (H176) 选 \(F^\circ\)，使它在目标非零。考虑
\[
                              (F^\circ(X,Y))^T .                     \tag{H183}
\]
任一整系数多项式 \(R\) 在 Witt 环代入后，两层的权次至多 \(\deg R,l\deg R\)，第二层至多一次含 \(\mathbf Z_1\)。这是对单项式用乘法公式，对相加用 \(C_l\) 齐次性得到的。常系数在 Witt 环中取整数映射，第二层允许非零常数。

在原表达 (H174) 中，\(X,Y\) 两个变量各自花费的权至少是 \(l,l-1\)，更精确地，两个主项在两变量上各花费 \(l\)，余下的 \(Q_h,P_h\) 花费 \(m\)。微分只会降低一个变量的权。故 (H183) 的第一种表达权次至多 \(lT(d_1+d_2+\max(d_1,d_2)/2)\)，且每项含
\[
                        R_1(\mathbf Z_0)^{99Tl}R_2(\mathbf Z_0)^{99Tl}.
\]

在第二种表达 (H175) 及其微分中，把每个单出的 \(W_1,W_0^l,W_0^{l-1}\) 用 \(W=Z'+E\) 展开。保留 \(P_h,Q_h,S_h\) 及其偏导中原来的 \(W_0=X_0+Y_0\)。把 \(E_0,E_1\) 暂作权 \(1,l\) 的独立变元。只保留它们的总权次至多 \(\rho Tl\) 的项。因为每个中心有 \(E=0\) 作为 Witt 向量的等式，删掉的各项不影响任何中心要求的截断。具体地，Witt 加法增量下，\(E\) 的两层分别至少有增量权 \(1,l\)。对乘积用第二层公式中出现的 \(l\) 次幂，对和用减去常值后的 Witt 增量及 \(C_l\) 的齐次性，按表达式归纳即得。

若单个被展开的因子使用了 \(E\) 权 \(j\)，它至少保留 \(R_3(\mathbf Z_0)\) 的 \(99l-100j\) 次幂。对 \(W_0^{l-1}\) 用 \(100(l-1-j)\ge99l-100j\)，对 \(W_1\) 用
\(Z'_1+E_1-C_l(Z'_0,E_0)\) 及 §24.2 末式。故在 \(T\) 个因子中至少保留
\[
                R_3(\mathbf Z_0)^{\lfloor(99-100\rho)Tl\rfloor}.
\]
这里负的单项下界仍可相加。把 \(E\) 重新代回，第二种表达权次至多 \((5/2)lTd_*\)。两种表达都至多 \(T\) 次含 \(\mathbf Z_1\)。

**分出普通变量。** 在上述表达各自的每个单项式中，先从指定 \(R_j\) 的幂取出所有整组 \(l\) 次幂，再把剩余的 \(\mathbf Z_0\) 单项式每个指数除以 \(l\) 取余。得到积的和
\[
        \mathbf Z_0^\alpha\mathbf Z_1^\beta\,B(\mathbf Z_0^l),
        \qquad 0\le\alpha_i<l,\quad |\beta|\le T .
\]
这里 \(B\) 是普通多项式，次数至多 \(D_i-J\)，两表中分别含指定的两个或一个 \(R_j\) 各至少 \(\lfloor(99-100\rho)T\rfloor\) 次。用到 \(R_j(\mathbf Z_0)^l=R_j(\mathbf Z_0^l)\) 在 \(\mathbf F_l\) 成立。引入独立普通变量 \(\mathbf A\)，把 \(B\) 在 \(\mathbf A\) 处作多项式 Taylor 展开，只取
\[
           \sum_{|\gamma|\le2J} B^{[\gamma]}(\mathbf A)
                              (\mathbf Z_0^l-\mathbf A)^\gamma .    \tag{H184}
\]
方括号表示取增量的系数，不除以任何可能为零的阶乘。于每个中心令 \(\mathbf A=\mathbf z+\mathbf v,\ \mathbf Z=\mathbf z+\boldsymbol\Delta\)，后者按 Witt 加法。差为 \(\boldsymbol\Delta_0^l-\mathbf v\)。若 \(|\gamma|>2J\)，每项或普通增量次数大于 \(J\)，或 Witt 增量权大于 \(\rho Tl\)。所以在同时截断中，(H184) 仍表示原式，且原式与 \(\mathbf v\) 无关。

在 (H184) 中取系数最多消耗 \(2J\) 个 \(R_j\) 因子，而
\(\lfloor(99-100\rho)T\rfloor-2J\ge98T\)。展开最后一个差因子后，每个普通变量系数仍含 \(h_i(\mathbf A)\)，普通总次数不超过 \(D_i-J\)。乘以任一个 \((\mathbf A-\mathbf z_0)^\delta,\ |\delta|\le J\)，仍在第 \(i\) 表的张成空间里。按两张表把所得系数排成一行，遍历 \(\delta\) 得矩阵 \(G_0\)。其 Witt 权次至多
\[
                    f(l-1)+Tl+2Jl\le3Tl .
\]
按 (H181)，乘 \(S_i(\mathbf z)\) 就是对普通变量取各个 \([\mathbf v^\beta]\)。两表所代表的量在共同截断中相等。在目标处 \((\mathbf A-\mathbf z_0)^\delta=\mathbf v^\delta\)，故所得矩阵为 (H183) 乘单位阵。

**归一化和升层。** (H183) 在目标有非零常数，故其在目标 Witt 增量中的展开在权 \(\rho Tl\) 的截断环内可逆。取逆元的截断代表，用 Witt 减法 \(\boldsymbol\Delta=\mathbf Z-\mathbf z_0\) 表回变元，权次不增加。以此多项式乘整个 \(G_0\)，得到 (H182) 的两层版本，次数至多 \(4Tl\)。最后把矩阵看成长 \(s\) 的前两层变量多项式，逐项取 \(l^{s-2}\) 次幂。截断到前两层是 Witt 环同态，矩阵 \(S_i\) 的常系数约化在 \(\mathbf F_l\)，故 (H182) 的两条结论同时升到权 \(\rho TP_l\)，次数至多 \(4TP_l\le s^2TP_l\)。共同展开命题得证。

<a id="a-smaller-threshold-for-three-high-powers"></a>

## 26. 从显式多项式得到两种情形共用的较小高度上界

**结论。** §25 的记号下
\[
                H=p\log z<H_\dagger=\exp(1000k^{10000}),
                \qquad k=2^{\lceil10^{3000}/\log2\rceil}.           \tag{H185}
\]
这里引用 OpenAI 推导有效 \(abc\) 时的[单目标排除定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/OneTarget.lean)，不再引用其一般三元组的非消失定理。以下逐项核实该单目标定理的前提，便于将有限特征的计算与外部结果分开检查。

**外部定理的有理特例。** 使用[参数](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Params.lean)、[尺度](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Scale.lean)、[矩阵要求](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Probes.lean)、[高度与同余条件](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Controlled.lean)、[多项式证书](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Certificate.lean)及[所有量词](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Criterion.lean)。对满足 §25 开头条件的 \(s,k,H,\mathcal X,q_0,T\)，以下数据不能同时存在。取 \(f\le k^3\) 个整数坐标，在中心 \(*\) 及各 \(\ell\in\mathcal L\) 有 (H178)–(H179) 的大小与同余。每个中心给两张 \(r\times d\) 整数矩阵，行支撑不交，\(r,d\ge1\)。两张属于同一中心，大小在所有中心通用。要求
\[
 \begin{gathered}
 \log r,\log d\le\mathcal X^5,\qquad \log(r/d)\le k^6,\qquad
        S_i(\mathbf z_\ell)\equiv S_i(\mathbf z_*)\bmod\ell,\\
 \log\max(1,\|S_i(\mathbf z_*)\|_\infty)\le3TH,\qquad
 \log\max(1,\|S_i(\mathbf z_\ell)\|_\infty)\le3T\mathcal X^{995},\\
             \sum_v\min_{i=1,2}\log\|S_i(\mathbf z_*)\|_v
                                \le-TH/s .                           \tag{H186}
 \end{gathered}
\]
矩阵范数为最大元素绝对值，有限处取 \(|r|_r=1/r\)（这里 \(r\) 指有理素数）。最后还要求对任意大素数特征中的无界一族，每个中心都能作为 (H182) 的目标。在有理数域，普通素数上的整数约化就是所需的剩余映射。最后一行给出源文件中要求的有限支撑实值函数，因为两个矩阵非零且为整数矩阵。上面是单目标定理的一个特例，整数中心的加法等式只用于构造证书。

**行列数与同余。** 在 (H180) 有 \(D_i\le3kT\)。于是
\[
 r\le2\binom{3kT+f}{f},\qquad d=\binom{J+f}{f},\qquad
 r/d\le 2(8ks^3)^f .
\]
最后一步逐因子相除，用 \(J\ge T/(2s^3),\ f\le k\le T\)。故 \(\log(r/d)\le k^6\)。又 \(k\le\log H,\ T\le H^4\)，所以两对数均小于 \(10(\log H)^2<\mathcal X^5\)。矩阵项是中心的整系数多项式，(H179) 给同余。

**无穷处。** 每个数字多项式系数的绝对值之和至多 \(k\)。按 (H181)，在任一中心 \(\mathbf z\)，矩阵各项的绝对值至多为
\[
       k^{196T}\,2^{D_i}\max(1,\|\mathbf z\|_\infty)^{D_i}
\]
这是二项式展开给出的界。在替代中心用 (H179)，立即小于 \(\exp(3T\mathcal X^{995})\)。在原中心用更精确的 \(\log h\le H/k+\log2\)，得到
\[
 \begin{aligned}
 \log\|S_1(\mathbf z_*)\|_\infty
                 &\le T(\log a+\tfrac32\log b+0.01H),\\
 \log\|S_2(\mathbf z_*)\|_\infty&\le 2.51TH .
 \end{aligned}                                                       \tag{H187}
\]
确实 \(D_1/T\le 254+k(\log a+1.5\log b)/H\)，\(D_2/T\le254+2.5 k\)。常数项 \(254H/k\) 与取系数费用 \(196\log k+6k\log2\) 之和小于 \(0.01H\)，由 (H177) 即得。

**有限处。** 每个 \(\mathbf v^\beta\) 至多消耗 \(|\beta|\le J\) 个固定因子。第一组所有矩阵项都被 \((r_1r_2)^{97T}\) 整除，第二组所有项都被 \(r_3^{97T}\) 整除。三个整数两两互素，又
\[
              97\log r_i\ge 0.97(1-99/p)\log a_i
                                   \ge0.96\log a_i.
\]
所以按素数分别选含该因子的矩阵，在无穷处选第一张，得
\[
 \begin{aligned}
  T^{-1}\sum_v \min_i\log\|S_i(\mathbf z_*)\|_v
     &\le \log a+1.5\log b+0.01H-0.96(\log a+\log b+H)\\
     &\le-0.37H .
 \end{aligned}                                                       \tag{H188}
\]
这甚至与小坐标 \(\log a/H\) 无关。至此 (H186) 全部成立，加上 §25 的 (H182) 即与单目标定理矛盾，证明 (H185)。

**区间。** 因此 (H171) 可用 \(H_\dagger\) 替换 \(H_*\)，(H172) 分子可改为 \(\log H_\dagger\)。为直接比较，在 §23 有 \(s>\exp(4000)\)，这里 \(s=10^{10}\)，其余上界表达式对 \(s\) 严格递增。具体地
\[
 \log\log H_\dagger
   =\log1000+10000\lceil10^{3000}/\log2\rceil\log2
   <2\cdot10^{3004}.                                                 \tag{H189}
\]
这个数仍远大于排除 \(p=B\) 所需的量级。两层 Padé 计算改善了有限特征的辅助多项式和外部单目标判据的参数代入，未降低该判据本身对 \(s,k,\mathcal X\) 的要求。

**复核。** [独立脚本](verify_two_slot_pade_and_centers.py)在从 3 到 127 的 30 个素数特征中由整数进位公式构造多项式，核对 (H173)–(H175)，并在单项式表中检查三个方向的因子。取 \(X_0=1,X_1=0\)，对 \(F\) 的 1516 个归一化零点直接计算 \(\mathscr D F\ne0\)。另在 240 个整数模型中构造 (H179) 的替代中心，并核对 195 组 (H184) 的双重截断。模型只要求三个带余因子的百次幂满足加法关系，未使用任何费马整数点。外部单目标定理的独立检查范围见[版本记录](LITERATURE_REVIEW.md#effective-abc-source-20261213)。

<a id="a-dyadic-determinant-in-both-cases"></a>

## 27. 用偶坐标同时处理两种情形的高度下界

本节不引用 (H172) 所用的双指数下界。设 \(p\ge B=2\,147\,483\,867\) 为素数，\(K=\mathbf Q(\zeta_p)\)，普通类群总 \(p\)-秩任意。两种情形均用本原非零整数点
\[
             A^p+B_1^p=C^p,\qquad
             z=\max(|A|,|B_1|,|C|),\qquad H=p\log z.
\]
三坐标带符号，故可任选一个作为右端。我们将证明
\[
             \log z>\frac{p^2}{101\log p},
       \qquad H>\frac{p^3}{101\log p}.                               \tag{H190}
\]
第二情形还将得到 \(\log z>(p^2-9p)\log p\)。这里没有使用模性或数域零点定理。

### 27.1 一个理想生成元与所有局部相位

用 \(\zeta=\zeta_p,\ \lambda=1-\zeta,\ \sigma_i(\zeta)=\zeta^i\)。置
\[
 \delta=\mathbf1_{p\mid C},\qquad
 \alpha=\frac{A+\zeta B_1}{\lambda^\delta},\qquad
 s^p=\frac{A^p+B_1^p}{p^\delta(A+B_1)},\qquad
 T=\frac{A+B_1}{B_1}.
\]
则 \((\alpha)=I^p,\ NI=s,\ 1\le s\le |C|\)。事实上，除 \(p\) 外，不同线性因子的理想互素，每项赋值是 \(p\) 的倍数。若 \(p\mid C\)，则 \(v_p(A+B_1)=p v_p(C)-1\)，\(\alpha\) 中已除去唯一一次的 \(\lambda\)。取绝对范数即得结论。定义
\[
 \begin{split}
 d(T)&=\frac{1-T/(1-\zeta)}{1-T/(1-\zeta^{-1})}
       =-\zeta^{-1}\frac{A+\zeta B_1}{A+\zeta^{-1}B_1},\\
 \psi&=(2-\sigma_2)\frac1p\sum_{k=1}^{p-1} k\sigma_k^{-1}
       =\sum_{p/2<k<p}\sigma_k^{-1}.
 \end{split}                                                        \tag{H191}
\]
按 [Stickelberger 定理，定义 4.5.1 及定理 4.5.6](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)，有 \(I^\psi=(J)\)。于是存在 \(\epsilon\in\mu_p\) 和 \(\Gamma=\pm J/\bar J\) 满足
\[
                  d(T)^\psi=\epsilon\Gamma^p,\qquad
                  s\,\Gamma,\ s/\Gamma\in\mathcal O_K.              \tag{H192}
\]
因为 \(d(T)\) 与 \(\alpha/\bar\alpha\) 只差单位根，除掉 \((J/\bar J)^p\) 后的单位在每个复嵌入下绝对值为一，故是单位根。符号吸入 \(\Gamma\)。再用 \((J\bar J)=I^{\sum\sigma_i}=(s)\) 即得整性。

取非零整数 \(a,b\)，\(p\nmid ab,\ r=a/b\bmod p,\ r\ne\pm1\)，置 \(L=|a|+|b|\le p\)。记 \(\widehat r\) 为任一整数代表，模 \(p^2\) 是 \(r\) 的 Teichmüller 提升。写
\[
 \theta=(a-b\sigma_r)\psi,\qquad
 \gamma=\epsilon^{(a-b\widehat r)/p}
                 \Gamma^a(\sigma_r\Gamma)^{-b}.
\]
则
\[
 \gamma^p=d(T)^\theta,\qquad |\sigma_i\gamma|=1,\qquad
                         s^L\gamma\in\mathcal O_K .                 \tag{H193}
\]
第一式用到 \(\sigma_r\epsilon=\epsilon^r\)。对所有满足
\[
       \ell\mid A+B_1,\qquad\ell\ne p,\qquad
         r\in\langle\ell\bmod p\rangle                              \tag{H194}
\]
的有理素数，\(\gamma\) 在每个 \(\ell\) 上方都约化为一。事实上 \(\Gamma^p\equiv\epsilon^{-1}\)，故 \(\Gamma\) 的剩余阶整除 \(p^2\)。可取 \(j\ge0\) 使 \(\ell^j\equiv\widehat r\bmod p^2\)。若 \(\ell^{j_0}\equiv r\bmod p\)，取 \(j=pj_0\) 即可。于是每个该处都有 \(\sigma_r\Gamma\equiv\Gamma^{\widehat r}\)，代入即可。这里的同一个单位根修正适用于全部 (H194)，不能只把指数模 \(p\) 约化。所有共轭也同时约化为一。

### 27.2 可逆的系数矩阵

更一般地，令 \(\theta=\sum_i c_i\sigma_i\) 为 §27.1 中的算子，或单取 \(\theta=\psi,\ L=1\)。令 \(b_i=c_i-c_{-i}\)，则 \(|b_i|\le L\)。在 \(n=0,\ldots,p-2\) 及 \(j=1,\ldots,p-1\) 上定义
\[
 M_{nj}=[X^n]G_j(X),\qquad
 G_j(X)=\prod_{i=1}^{p-1}
          \left(1-\frac{p\lambda}{1-\zeta^{ij}}X\right)^{b_i/p}.
\]
这些系数属于 \(\mathcal O_K\)。在 \(p\) 外，二项式指数为当地整数，且 \(1-\zeta^{ij}\) 是单位。在 \(p\) 处，次数 \(k<p\) 的单个因子系数为
\[
 \frac{(-1)^k}{k!}\left(\frac{\lambda}{1-\zeta^{ij}}\right)^k
                   \prod_{h=0}^{k-1}(b_i-hp).
\]
于是
\[
 M_{nj}\equiv\frac{(-c/j)^n}{n!}\pmod\lambda,\qquad
 c=\sum_i b_i/i=
 \begin{cases}
      (a-b/r)/4 &\theta=(a-b\sigma_r)\psi,\\
      1/4       &\theta=\psi
 \end{cases}
                   \quad\text{于 }\mathbf F_p .                     \tag{H195}
\]
这里用了 \(\sum_{p/2<k<p} k=1/8\bmod p\)。因为 \(c\ne0\)，前 \(m\) 行配任意 \(m\) 列均为模 \(\lambda\) 可逆的 Vandermonde 型矩阵，\(1\le m\le p-1\)。

对所有复嵌入，有 \(|p\lambda/(1-\zeta^{ij})|\le p^2/2\)，由 \(\sin(\pi/p)\ge2/p\) 即得。因 \(|b_i/p|\le1\)，二项式系数的绝对值至多一。系数卷积用 \(\binom{n+p-2}{n}\le p^n\) 已足够，但还可改用 \(\binom{|b_i|/p+k-1}{k}\) 作各项上界。对 \(\theta=(2-\sigma_2)\psi\) 及 \(\theta=\psi\)，有 \(\sum |b_i|/p\le3\)，所以
\[
 |M_{nj}|\le\binom{n+2}2(p^2/2)^n
               \le p^{2n+2}\qquad(0\le n\le p-2).                 \tag{H196}
\]
一般 \(L\le p\) 则使用 \(|M_{nj}|\le p^{3n}\)。故选定前 \(m\) 行及 \(m\) 列，行列式 \(\Delta\) 和全部余子式在每个嵌入下的绝对值均至多 \(e^{E_m}\)，其中可以取
\[
 E_m=\begin{cases}
       (m^2+2m)\log p&\theta=(2-\sigma_2)\psi\ \text{或}\ \psi,\\
       2m^2\log p&\text{一般情形}.
      \end{cases}
\]
这是逐行相乘后再乘 \(m!\le p^m\)。以下估计会把余子式带进一个和，故需另计 \(\log m\)。

### 27.3 保留一行，留出后续精度

令 \(Q\) 为满足 (H194) 的全部素数在 \(A+B_1\) 中的完整幂次之积。用 \(M\) 的前 \(m\) 行及前 \(m\) 列，取 \(0\le n_0<m\)，用 \(w_j\) 表示第 \(n_0\) 行各项的代数余子式。令
\[
                 \Lambda=s^L\sum_{j=1}^m w_j\sigma_j\gamma .
\]
它是代数整数。在每个 (H194) 上方，\(X_0=T/(p\lambda)\) 位于极大理想，\(G_j(X_0)=\sigma_j\gamma\)。事实上两者的 \(p\) 次幂相同，且都约化为一，而 \(p\) 是当地单位。于是
\[
         \Lambda/s^L=\Delta X_0^{n_0}+O(X_0^m)                    \tag{H197}
\]
在这些地方同时成立，余项除以 \(X_0^m\) 为当地整数。若 \(\Lambda=0\)，则 \(\Delta\in Q^{m-n_0}\mathcal O_K\)，因为 \(B_1\) 与 \(A+B_1\) 互素。若 \(\Lambda\ne0\)，则 \(\Lambda\in Q^{n_0}\mathcal O_K\)。取范数得到
\[
 \boxed{\quad
  (m-n_0)\log Q\le E_m\quad\text{或}\quad
  n_0\log Q\le L\log s+E_m+\log m .
       \quad}                                                       \tag{H198}
\]
这里使用了 \(\Delta\ne0\)，并未对任一齐次短解假定指定坐标非零。

**偶坐标。** 任选偶坐标为 \(C\)，取 \(a=2,b=1\)，故 \(L=3\)。有 \(v_2(A+B_1)=p v_2(C)\ge p\)，于是 \(\log Q\ge p\log2\)。取
\[
      m=2\left\lfloor\frac{p\log2}{8\log p}\right\rfloor,\qquad
                n_0=m/2 .
\]
则 \(m+2<p\log2/(2\log p)\)，故 (H198) 左项不成立。右项给
\[
 \begin{aligned}
 3\log s
   &\ge m p(\log2)/2-(m^2+2m)\log p-\log m\\
   &\ge p^2(\log2)^2/(16\log p)-(2m+5)\log p
    >3p^2/(101\log p).
 \end{aligned}
\]
第二行配方，使用 \(0\le p\log2/(4\log p)-m<2\)。末式用 \(\log2>0.693\)，\(2m+5<p\)，且 \((\log p)^2/p<10^{-6}\)。这就证明 (H190)，实际上给出了该边的 \(s\) 的下界。

<a id="the-wild-place-and-all-decomposition-groups"></a>

## 28. 野素上的下界与三个坐标和上剩余次数大于二的部分

### 28.1 第二情形的野素

在 §27 取 \(p\mid C\)，令 \(v=v_p(A+B_1)=p v_p(C)-1\)，当地赋值按 \(v_p(p)=1\) 归一。先有 \(v_p(C)\ge2\)。事实上，展开 \((-B_1+(A+B_1))^p\) 给出 \(s^p\equiv B_1^{p-1}\bmod p^2\)，因 \(v\ge p-1\)。故 \(s\equiv1\bmod p\)，进而 \(B_1^{p-1}\equiv1\bmod p^2\)，\(A^{p-1}\) 也如此。另一方面 \(A-C\) 是有符号整数 \(p\) 次幂，因为 \(A^p-C^p=-B_1^p\) 且 \(p\nmid B_1\)。故 \(A-C\equiv A^p\equiv A\bmod p^2\)，如所需。

现单取 \(\theta=\psi\)。由 \(d(T)-1\) 的赋值至少 \(v-1/(p-1)\)，\(d(T)\) 在 \(K_\lambda\) 是 \(p\) 次幂。故 (H192) 的 \(\epsilon\) 是当地 \(p\) 次幂，从 \(K_\lambda\) 不含本原 \(p^2\) 次单位根知 \(\epsilon=1\)。将 \(\Gamma\) 乘以适当的 \(p\) 次单位根，使之等于 \(G_1(X_0)\)，此处 \(X_0=T/(p\lambda)\)。级数收敛，因为在任一 \(G_j\) 中，次数 \(n\) 的系数赋值至少 \(-v_p(n!)\ge-n/(p-1)\)，而 \(v_p(X_0)=v-1-1/(p-1)\)。共轭后也有 \(G_j(X_0)=\sigma_j\Gamma\)，直接对展开中的 \(T/(1-\zeta^i)\) 作共轭即可。

用 §27 的代数余子式，取 \(m=p-1,\ n_0=p-2\)，改令 \(\Lambda=s\sum w_j\sigma_j\Gamma\)。因 \(\Delta\) 在 \(\lambda\) 处是单位，次数 \(n_0\) 的项恰有赋值 \(n_0 v_p(X_0)\)。更高次项的赋值至少
\[
              m\big(v_p(X_0)-1/(p-1)\big)>n_0 v_p(X_0).
\]
故 \(\Lambda\ne0\)，且 \(v_p(\Lambda)=n_0 v_p(X_0)\)，因为 \(p\nmid s\)。\(K\) 在 \(p\) 全分歧，取范数及 (H196) 给
\[
 \begin{split}
 \log s
   &\ge \left((p-2)(v-1-1/(p-1))-(p-1)(p+1)\right)\log p-\log(p-1)\\
   &>(p^2-9p)\log p .                                                \tag{H199}
 \end{split}
\]
最后使用 \(v\ge2p-1\)。该证明保留了完整的 \(v\)，并给出 \(\log z\) 的同一下界。

### 28.2 任一有序边的全部非低次素数

在两种情形的任意排列中写 \(h=\log z\)。记
\[
 N_{>2}(A+B_1)=
       \prod_{\substack{\ell\mid A+B_1,\ \ell\ne p\\
                             \operatorname{ord}_p(\ell)>2}}
                    \ell^{v_\ell(A+B_1)},\qquad
 t_p=\#\{d:d\mid p-1,\ d=4\ \text{或为奇素数}\}.
\]
则有
\[
 \log N_{>2}(A+B_1)\le
       t_p\left(\frac{4\sqrt p}{p-1}\log s+4(p-1)\log p
                   +\frac{2\log(p-1)}{p-1}\right).                 \tag{H200}
\]
这里使用 \(K/\mathbf Q\) 的剩余次数，保留各素的完整重数。为证此式，对所列 \(d\) 各固定一个阶为 \(d\) 的 \(r\in\mathbf F_p^\times\)。可取 \(r=a/b\bmod p\)，\(0<|a|,|b|\le\lfloor\sqrt p\rfloor\)。事实上格 \(a-rb\equiv0\bmod p\) 的指数为 \(p\)，用方盒的 Minkowski 定理，半边长从大于 \(\sqrt p\) 处趋于该数即可。又因 \(r\ne\pm1\)，符合 (H193)。由循环群的子群唯一性，(H194) 同时包括全部满足 \(d\mid\operatorname{ord}_p(\ell)\) 的 \(\ell\mid A+B_1,\ \ell\ne p\)。在 (H198) 取 \(m=p-1,\ n_0=m/2\)，两个分支都给出每一组的括号内上界。每个大于二的剩余次数都被这些 \(d\) 之一整除。对各组求和即可，重复计入只放宽上界。

野素部分若存在，由 (H199) 第一行给
\[
 v_p(A+B_1)\log p \le \frac{\log s+\log(p-1)}{p-2}
                      + (p+4)\log p .                              \tag{H201}
\]
因此 \(t_p\le1+\log p/\log2\) 与 (H190) 给出两种情形下，对每个坐标和都有
\[
 \log\left(\prod_{\substack{\ell\mid A+B_1\\
                          \ell\not\equiv\pm1\bmod p}}
           \ell^{v_\ell(A+B_1)}\right)
     =O\left(h\frac{\log p}{\sqrt p}\right).                         \tag{H202}
\]
常数与点和排列无关。事实上对正整数 \(x^p+y^p=z^p,\ x\le y\)，有 \(x+y>z\) 且 \(x\le z\,2^{-1/p}\)，故 \(z-x\ge z(1-2^{-1/p})\ge z/(2p)\)。从而至少两个坐标和的对数为 \(h+O(\log p)\)。由 (H202)，在这两条边上的 \(\ell\equiv\pm1\bmod p\) 部分均有对数 \((1-o(1))h\)。对第三条边仍有 (H200)–(H202)，误差相对于 \(h\) 衡量。这些结论尚不能排除次数一或二的素数承担大部分重数。

**复核。** [计算脚本](verify_fermat_dyadic_determinant.py)从有理 Stickelberger 元生成系数，直接卷积并计算 \(792\) 个子式及相应余子式恒等式，另在分裂剩余域验证 \(198\) 个展开取 \(p\) 次幂后的结果。模 \(p^2\) 检查 \(424460\) 个群作用，其中 \(422816\) 个在选定代表及本原测试相位下需要 (H193) 的单位根修正。这里检验的是代数公式，不假设存在费马反例。关于早期手稿引用的另一项高度输入，见[短向量非消失核查](LITERATURE_REVIEW.md#checking-the-short-vector-nonvanishing)。

<a id="degree-one-mass-on-the-central-edge"></a>

## 29. 第二情形中央边几乎全部重数来自完全分裂素数

在 (H199) 的第二情形整数点，取 \(p\ge B,\ p\mid C\)。本节在中央和 \(A+B_1\) 中同时控制次数二的素数和次数一中两个尖点剩余皆为一的素数。早先[逐方向公式 (1)](FERMAT_LINEAR_CUSP_DIRECTIONS_AND_COFACTOR.md)在其大高度输入下给出各方向的精确得多的估计。这里从 (H199) 出发，只对所有非零方向的总重数给出下界，不调用双指数下界。

取两两互素的有符号整数根
\[
 S^p=p(A+B_1),\quad R^p=B_1-C,\quad D^p=C-A,\quad
 W=\log\max(|S|,|R|,|D|),\quad m=\lfloor p^{1/3}\rfloor .
\]
这些整数根及互素性由 §27 的分解或直接比较三边得到。若一颗素数同时整除两边，三个坐标由两个线性和确定至同一单位和符号，代入方程即强制该单位为零，违背本原性。另有
\[
 \log z-\log2\le pW\le\log z+\log(2p),\qquad
 W\ge(p-10)\log p .                                                \tag{H203}
\]
第一式用三个线性和反解原坐标，第二式用 (H199)。

令 \(t=C/B_1,\ X=S/R,\ U=D/R\)。在每个 \(\ell\mid S,\ \ell\ne p\) 处有 \(v_\ell(t)=v_\ell(X)=v_\ell(S)\)，是因为 \(v_\ell(A+B_1)=p v_\ell(C)\)。记
\[
 M=\prod_{\substack{\ell\mid S,\ \ell\ne p\\
                         X/t\equiv U\equiv1\bmod\ell}}
                \ell^{v_\ell(S)},\qquad
 M_*=\frac{|S|}{p^{v_p(S)}M}.
\]
则
\[
 \boxed{\quad\log M_*\ge(1-10/m)W,\qquad
       \ell\mid M_*\ \Longrightarrow\ \ell\equiv1\bmod p.\quad}       \tag{H204}
\]
从而在 \(A+B_1\) 中，仅这些完全分裂素数的完整幂次之积就有对数至少 \((1-10/m)(\log z-\log2)\)。这是对整组素数连同原重数的结论。

### 29.1 一个有理展开及其秩

用独立变量 \(x\)，所有根式取常数一的形式支：
\[
 b(x)=(1-x^p)^{1/p},\quad
 L(x)=\left(\frac{p(1-b(x))}{x^p(1-x)}\right)^{1/p},\quad
 V(x)=\left(\frac{b(x)+x}{1-x}\right)^{1/p}.                         \tag{H205}
\]
在每个 \(\ell\mid S,\ \ell\ne p\) 处三者系数均为当地整数，因所用二项式指数是 \(\ell\)-进整数。由 \(b(t)=-A/B_1\) 模 \(\ell\) 为一的唯一性可知，\(X/t\) 与 \(U\) 的 \(p\) 次幂分别为 \(L(t)^p,V(t)^p\)。故两个剩余都属于 \(\mu_p\)，立即给出 (H204) 的素数条件。在 \(M\) 上两者分别等于 \(L(t),V(t)\)，因为此处要求的局部根都约化为一。

取 \(0\le i<m,\ 1\le j\le m\)，考察下列 \(n=m^2\) 列：
\[
 F_{ij}(Z)=Z^{2i}L(pZ)^{2i}V(pZ)^{j-i},\qquad N=(2m-1)m .
\]
其次数 \(0,\ldots,N-1\) 的系数矩阵为整矩阵，模 \(p\) 满列秩。事实上 \(N<p\)，在 \(Z^N\) 以下可写为
\[
 Z^{2i}(1+pZ)^{(j-i)/p}(1-pZ)^{-(i+j)/p}
    \equiv Z^{2i}\exp(2jZ)\pmod p .                                \tag{H206}
\]
每项分母中的 \(p\) 已由代入消去，阶乘为 \(p\)-单位，其他素处整性由 (H205) 给出。补入同样的 \(Z^a\exp(2jZ)\) 各列，\(0\le a\le2m-2\)。把第 \(k\) 行乘 \(k!\)，该方阵转置后正是次数小于 \(N\) 的多项式在互异点 \(2j\) 取 \(0,\ldots,2m-2\) 阶导数的矩阵。核中多项式被 \(\prod_j(Y-2j)^{2m-1}\) 整除，只能为零。

在复圆盘 \(|x|\le1/4\) 上，\(b(x)=1-x^p/p+O(x^{2p}/p)\)，余项的绝对值至多 \(2|x|^{2p}/p\)。这是因为 \(k\ge1\) 时 \(|\binom{1/p}{k}|\le1/p\)。于是 \(L^p,V^p\) 在盘上解析且绝对值介于 \(1/2\) 和 \(2\) 之间，故两支解析。由 \(3m<p\)，\(|Z|\le1/(4p)\) 时 \(|F_{ij}(Z)|\le4\)，各列第 \(k\) 项系数绝对值至多 \(4(4p)^k\)。

### 29.2 联合估计实处和零相位处

置 \(K_0=\lfloor n/2\rfloor,\ A_0=p^n\)。有不全为零的整数 \(c_{ij}\)，绝对值至多 \(A_0\)，使
\[
     F=\sum c_{ij}F_{ij},\qquad K_0\le\nu=\operatorname{ord}_0 F<N .
\]
事实上把 \(\{0,\ldots,A_0\}^n\) 映到前 \(K_0\) 个整数系数上，可能像数至多 \((10nA_0(4p)^{K_0})^{K_0}<(A_0+1)^n\)，用 \(4p\le p^{1.1},\ 10n\le p\) 即可。取碰撞之差，(H206) 的秩保证上界。特别地
\[
     a_\nu=[Z^\nu]F\in\mathbf Z\setminus\{0\},\qquad
                   |a_\nu|\le 4nA_0(4p)^\nu<p^{4n}.               \tag{H207}
\]
在原整数点定义
\[
      Y=R^{2m}D^m \sum c_{ij}(X/p)^{2i}U^{j-i}\in\mathbf Z.
\]
整性来自 \(p\mid S\)，各项除系数外为
\((S/p)^{2i} R^{2m-i-j}D^{m+j-i}\)。由 (H205)，在 \(M\) 所含素上，和式等于 \(F(t/p)\)。当 \(|t|\le1/8\) 时，在实处也等于这个值，因实奇次根唯一。记 \(T_0=\max(0,-\log|t|)\)。

* 若 \(Y\ne0\)，则 \(M^{K_0}\mid Y\)。通常界为 \(|Y|\le nA_0\exp(3mW)\)。若 \(|t|\le1/8\)，用系数界对 \(F(t/p)\) 从 \(K_0\) 次求和，另得 \(|Y|\le8nA_0\exp(3mW)(4|t|)^{K_0}\)。合并两者给
\[
       K_0(\log M+T_0)\le 3mW+\log(8nA_0)+K_0\log8 .
\]
* 若 \(Y=0\)，由 (H207) 及当地整系数展开，\(M\mid a_\nu\)，所以 \(\log M<4n\log p\)。若 \(|t|\le1/8\)，首项须被尾项抵消。除以 \(|t/p|^\nu\) 得
\[
           1\le |a_\nu|\le 8nA_0(4p)^{\nu+1}|t|/p.
\]
故 \(T_0<4n\log p\)，在 \(|t|>1/8\) 时也成立。

又有 \(W-\log|S|\le T_0+2\)。事实上
\(|C|^p\le p z^{p-1}|A+B_1|\) 且 \(z\le2^{1/p}\max(|C|,|B_1|)\)，再用 (H203)。野素部分由 (H201) 给
\[
 v_p(S)\log p=(v_p(A+B_1)+1)\log p/p\le 5W/p .
\]
最后 \(m\ge1290,\ K_0\ge0.49n,\ n\log p\le1.001W/m\)。两个分支均给
\(\log M+T_0+2+5W/p\le10W/m\)，代回 \(M_*\) 即得 (H204)。证明利用了中央边的 \(S^p=p(A+B_1)\)，这个因子使 (H205) 中的 \(L\) 有常数一。第一情形及非中央边没有这一归一化，不能照搬 (H206)。

[复算](verify_fermat_dyadic_determinant.py)用有理二项式系数逐项计算 (H206) 的 \(849\) 列，核对 \(50\) 个满列秩矩阵。另在 \(p\nmid\ell-1\) 的素数幂环中直接开根，核对 \(1008\) 个当地展开。

<a id="weighted-spans-at-the-linear-primes"></a>

## 30. 两种情形中线性素数的加权行空间

取 §27 的 \(p\ge B\)、本原点、\(\delta,\alpha,s,T\)。记 \(F=K^+,\ g=(p-1)/2,\ h=\log z,\ t=\log p,\ \lambda_i=1-\zeta^i\)。普通类群的两个符号都不设秩限。本节给出两种必要条件。一是即使丢掉一部分地方，实际取值也必须是剩余各行的线性组合。二是所有行的任一无关子集必丢掉一定总权。这里同时使用实际取值和局部开根相位，不假定短整数关系有某一指定非零读数。

### 30.1 所用的两类边

* 在任一情形，取满足以下条件的非中央边
\[
 \delta=0,\qquad A\not\equiv B_1\bmod p,\qquad
                   |A+B_1|\ge z/(2p).                                \tag{H208}
\]
  这样的边总是存在。由 §28.2 至少两条边满足大小条件。在第一情形，若三坐标按和为零的符号排列后有两对分别相等模 \(p\)，则三者全等，因 \(p>3\) 而全为零，矛盾。第二情形至多一条为中央边，另两条各有一个且只有一个加数被 \(p\) 整除。
* 第二情形还取 \(p\mid C\) 的中央边。这里不先对 \(|A+B_1|\) 加限制。

非中央边用全部 \(\ell\mid A+B_1,\ \ell\equiv\pm1\bmod p\)；中央边用 (H204) 的 \(\ell\mid M_*\)。对每颗所取素数使用 \(F\) 上方的全部 \(g\) 个地方。设素数有 \(n\) 颗，地方集为 \(\mathcal V\)，定义
\[
 k=gn,\quad w_v=\frac{v_\ell(A+B_1)\log\ell}{g},\quad
 M=\sum_{v\in\mathcal V}w_v,\qquad w_{\max}\le M/g .                 \tag{H209}
\]
最后一个不等式因为同一 \(\ell\) 的 \(g\) 个权相等。下文使用
\[
 \begin{array}{c|c|c}
   &M/h&\ell\\ \hline
 \text{(H208)} &>0.995&\ell\equiv\pm1\bmod p^2\\
 p\mid C       &>0.992&\ell\equiv1\bmod p
 \end{array} .                                                       \tag{H210}
\]
中央边直接用 (H204)、\(m\ge1290\) 和 (H199)。在 (H208)，由 (H190)、(H200) 及 \(t_p\le1+t/\log3\)，被删去部分的对数除以 \(h\) 至多
\[
 (1+t/\log3)\left(\frac{4\sqrt p}{p-1}
                  +\frac{404t^2}{p}+\frac{202t^2}{(p-1)p^2}\right)
 <0.004 .
\]
括号内三项分别与首因子相乘后均递减，在 \(B\) 代入即可。再扣去 \(\log(2p)/h<0.001\)。

为证明非中央边的平方模数，记 \(\mathcal N=\sum_i\sigma_i\)，\(r=B_1/(A+B_1)\bmod p\)（中央边令 \(r=0\)）。设 \(\theta=\sum_i c_i\sigma_i\) 属于整 Stickelberger 理想，\(m_\theta=\sum_i i c_i\bmod p\)。由 §27.1 的理想和单位根论证，有 \(\Gamma_\theta\in K^\times\) 使
\[
 d(T)^\theta=
 \begin{cases}
 \zeta^{(2r-1)m_\theta}\Gamma_\theta^p&\delta=0,\\
 \Gamma_\theta^p&\delta=1.
 \end{cases}                                                         \tag{H211}
\]
确实 \(I^\theta\) 主，取生成元与其复共轭之比，符号最后调整。调整前该比为 \(\lambda\) 处的单位，模 \(\lambda\) 等于一，故其 \(p\) 次幂模 \(\lambda^2\) 等于一。非中央边有 \(\alpha/\bar\alpha\equiv\zeta^{2r}\bmod\lambda^2\)，再用 \(d=-\zeta^{-1}\alpha/\bar\alpha\)。中央边有 \(d\equiv1\bmod\lambda^2\)。这就确定了单位根。

存在 \(m_\theta\ne0\) 的 \(\theta\)。用 \(\vartheta=p^{-1}\sum_{i=1}^{p-1}i\sigma_i^{-1}\)，取 \(\theta=(a-\sigma_a)\vartheta\)，其整系数为 \(\lfloor ai/p\rfloor\)（在 \(\sigma_i^{-1}\) 处）。置换 \(1,\ldots,p-1\) 的积给
\[
   (p-1)!=\prod_i(ai-p\lfloor ai/p\rfloor)
   \equiv (p-1)!\,a^{p-1}(1-pm_\theta/a)\pmod{p^2}.
\]
所以 \(m_\theta=a q_p(a)\bmod p\)，取 \(a=p-1\) 即可。因 \(d\equiv1\) 在每个所取素数上方成立，(H211) 与 \(2r\ne1\) 给剩余域中阶 \(p^2\) 的元素。剩余次数为一或二，故 (H210) 得证。

### 30.2 同一组实际值、常数行和一次行

取下列全部指标或其中含零的任意子集 \(\mathcal B\)：
\[
 b=(b_i)_{i\in\mathbf F_p^\times},\quad b_{-i}=-b_i,\quad
 b_i\in\{-1,0,1\},\qquad
 P_b^p=\prod_i(1-T/\lambda_i)^{b_i}\quad\text{在 }K\text{ 内有解}.     \tag{H212}
\]
每个指标固定一个实际根，\(P_0=1\)。任一复嵌入下 \(|P_b|=1\)，且 \(sP_b\) 整。前者用奇性。后者用 §27 的理想 \(I\)，因为 \(\alpha_i=\sigma_i\alpha=(-B_1)\lambda_i^{1-\delta}(1-T/\lambda_i)\)，\(\prod_i\lambda_i^{b_i}\) 是单位根，故 \((P_b)=\prod_i(\sigma_i I)^{b_i}\)，而 \(\prod_i\sigma_i I=(s)\)。

特别地，对任意 \(a,d,a+d\ne0\bmod p\)，算子
\(\theta_{a,d}=(\sigma_a+\sigma_d-\sigma_{a+d})\vartheta\)
的系数在 \(\{0,1\}\) 中，且 \(\theta_{a,d}+\bar\theta_{a,d}=\mathcal N\)，这里横线表示乘以复共轭。取两个这种算子的差 \(b=\theta-\theta'\)。中央边一律可用，非中央边在 \(m_\theta=m_{\theta'}\) 时可用。因为 (H212) 右边的平方为 \(d(T)^b\)，由 (H211) 是 \(p\) 次幂，再用 \((2,p)=1\)。这给出不依赖未知理想类的 Jacobi 和之比的指标族。

记 \(\mathcal T(\xi)=(\xi+\bar\xi,\zeta\xi+\zeta^{-1}\bar\xi)\in F^2\)。它在 \(F\) 上单射。对每个 \(v\) 选一个 \(K\) 的上方地方。令
\[
 G_b(X)=\prod_i(1-X/\lambda_i)^{b_i/p},\qquad
 c_b=-\sum_i b_i/\lambda_i,\qquad
 P_b=\zeta^{\rho_v(b)}G_b(T)                                        \tag{H213}
\]
于该完备化，形式根均取常数一。除 \(p\) 外级数系数整且 \(T\) 在极大理想中，故相位唯一。因 \(\bar P_b=P_b^{-1}\) 和 \(\bar G_b=G_b^{-1}\)，相反地方给同一标号。定义 \(F\) 上的行
\[
 U=(\mathcal T(sP_b))_b,\quad
 R_{v,0}=(\mathcal T(\zeta^{\rho_v(b)}))_b,\quad
 R_{v,1}=(\mathcal T(c_b\zeta^{\rho_v(b)}))_b .
\]
则在 \(F_v\) 中
\[
                  U=s\{R_{v,0}+(T/p) R_{v,1}+O_v(T^2)\}.            \tag{H214}
\]
误差逐项除以 \(T^2\) 当地整，\(s\) 为当地单位。特别是一次行来自同一个 \(c_b\)，没有另选相位。使用两个实分量把每颗有理素数的地方数降至 \(g\)，仍能恢复 \(P_b\)。

**结论。** 给每行 \(R_{v,j}\) 权 \(w_v\)。取
\[
       \tau=
       \begin{cases}
          1.60&\text{(H208)},\\
          1.85&p\mid C .
       \end{cases}
\]
则有
\[
 \begin{split}
 &\sum_{v\in\mathcal V}d_v w_v>\tau M,\quad d_v\in\{0,1,2\}
 \quad\Longrightarrow\quad
 U\in\langle R_{v,j}:0\le j<d_v\rangle_F,\\
 &\max_{\mathcal I\ {\rm independent}}\ 
           \sum_{(v,j)\in\mathcal I} w_v\ <\ \tau M .               \tag{H215}
 \end{split}
\]
第二行取全部 \(2k\) 行的任意线性无关子集，不要求包含某行时也包含它的前行。第一行例如允许在非中央边删掉总权小于 \(M/5\) 的地方，在余处各保留两行。它给出对所有 \(b\) 同时成立的精确等式
\[
              s P_b=\sum_v (e_v+f_v c_b)\zeta^{\rho_v(b)},
              \qquad e_v,f_v\in F ,                                 \tag{H216}
\]
其中没有保留的行系数取零。这是对全局根的等式，不只是有限域表示。

### 30.3 行高与两个方向的证明

对 \(F\) 上的非零外积用射影高度，有限处取坐标最大范数，实处取欧氏范数。对各处对数按局部次数除以 \(g\) 加权求和，记为 \(H_\wedge\)。任一非零坐标的乘积公式给 \(H_\wedge\ge0\)。在 \(F\) 上对行空间作基变换只把外积乘以非零数，故可用同一高度表示子空间。每次只需至多 \(2k+1\) 列。确实，从一个非零子式选列，或对所考虑的整个行空间选使投影单射的列即可。下述估计在任何这样的投影中都成立，与 (H212) 的列数无关。

置
\[
 a_0=\tfrac12\log(2k+1)+\log2,\qquad
 L_1=\log(p(1+t)/2)+t/(p-1),\qquad a_1=a_0+L_1.
\]
各行局部范数的加权对数和对 \(U,R_{v,0},R_{v,1}\) 分别至多 \(h+a_0,a_0,a_1\)（零行不用）。事实上在任一复嵌入
\[
 |c_b|\le 2\sum_{i=1}^g p/(4i)\le p(1+t)/2 .
\]
在 \(p\) 上方至多有一次 \(\lambda\) 分母，给 \(t/(p-1)\)。其余各处用整性和 \(s\le z\)。同一估计也给外积高度的逐行上界，因为逐处均有 \(\|B\wedge R\|\le\|B\|\|R\|\)。

**若 \(U\) 不在指定张成空间内。** 取其基的外积 \(D\)，从所列各行中选基，保留 \(U\wedge D\) 的一个非零子式所用列。由 (H214)，在每个 \(v\) 可由 \(U\) 减掉所取前 \(d_v\) 项而不改变外积。故
\[
           0\le H_\wedge(U\wedge D)
              \le h+a_0+k(a_0+a_1)-\sum_v d_v w_v .                \tag{H217}
\]
其中 \(d_v=0\) 时只用 \(U\) 当地整。减掉的行即使不是选出的基行，也在基的张成空间中。

**估计最大无关行权。** 按权从大到小排列，同一地方的零次行放在一次行之前。先放入 \(U\)，再依次放入使秩增长的行。每加入一行 \(R_{v,j}\)，外积高度的增量至多
\[
                              a_j-w_v.                              \tag{H218}
\]
在 \(v\) 处，加入零次行时可减去 \(U/s\)。加入一次行时可减去 \((p/T)(U/s-R_{v,0})\)，这在前面各行的当地张成空间里，即使零次行已因相关而跳过。两次的余量均属 \(T\mathcal O_{F_v}\)，给出所减的 \(w_v\)。其余地方直接用原行。局部的替换系数无需在其他地方满足高度界。所用投影在整个行空间上单射，故所有计入的外积都非零。

不预放 \(U\) 时，相同的贪心选择达到无关行的最大总权，因为任一前缀所选数目等于该前缀的秩。预放 \(U\) 至多损失 \(w_{\max}\)，因为每个前缀所选数目至多减少一，按相邻权的差求和即可。因此
\[
       \max_{\mathcal I\ {\rm independent}}\sum_{\mathcal I}w_v
                       \le h+a_0+k(a_0+a_1)+M/g .                  \tag{H219}
\]
这里不把未增秩的行也算作收益。

### 30.4 与列数无关的常数

写 \(x_0=\log k\)，非中央边取 \(e=2\)，中央边取 \(e=1\)。按 (H210)，第 \(j\) 小的所取素数至少 \(j p^e-1\)，因为 \(p\) 为奇数且乘在 \(p^e\) 前的系数为正偶数。每颗在 \(A+B_1\) 中的阶至少 \(p\)。由 \(\log(n!)\ge n\log n-n\) 得
\[
 \frac{M}{k}>2(x_0+(e-1)t-0.32),\qquad
 a_0+a_1< x_0+t+\log(5(1+t)).                                       \tag{H220}
\]
第一式用 \(jp^e-1\ge0.99jp^e,\ \log(p/g)>\log2\)。第二式代入定义，并用 \(2k+1\le2.01 k,\ \exp(t/(p-1))<1.001\)。两种情形都有 \(a_0/M+1/g<10^{-6}\)，由第一式、\(k\ge g,\ t>21.48\) 可见。

非中央边 \(x_0\ge t-0.70\)，故 \(k(a_0+a_1)/M<0.57\)。中央边 \(M>0.991p^2t\)。当 \(k\le p^2/5\) 时直接代入得 \(k(a_0+a_1)/M<0.65\)；当 \(k>p^2/5\) 时用 (H220) 得此比小于 \(0.83\)。所用数值分别由
\[
 \frac{2t-0.70+\log(5(1+t))}{2(2t-1.02)},\quad
 \frac{3t+\log(5(1+t))}{4.955t},\quad
 \frac{3t-\log5+\log(5(1+t))}{2(2t-\log5-0.32)}
\]
在 \(t=21.48\) 的值给出上界。这些函数递减，由求导可见。结合 (H210)、(H217)、(H219) 即得 (H215)。

<a id="one-row-for-positive-jacobi-values"></a>

## 31. 第二情形中央边的一行版本

仍用 §30 的中央边和同一个 \(\mathcal V,M,k\)。取整 Stickelberger 理想中任意一族非负算子 \(\theta=\sum c_i\sigma_i\)，满足 \(\theta+\bar\theta=\mathcal N\)，至少取一个。包括 §30.2 中的全部 \(\theta_{a,d}\)。在 \(K\) 中可选
\[
                J_\theta^p=\alpha^\theta,\quad J_\theta\bar J_\theta=s,
                \qquad (J_\theta)=I^\theta .
\]
确实 \((\alpha^\theta)^2=(s\Gamma_\theta)^p\) 由 (H211) 给出。取 \(J_\theta=(s\Gamma_\theta)^{(p+1)/2}/\alpha^\theta\)，即可验证三式。特别地 \(J_\theta\) 整，且在所有复嵌入下绝对值均为 \(\sqrt{s}\)。

取 \(G_\theta\) 为 (H213) 中把 \(b_i\) 换成 \(c_i\) 的级数。积 \(G_\theta\bar G_\theta=G_{\mathcal N}\) 的系数有理。在每个 \(v\) 令 \(Q=s/G_{\mathcal N}(T)\)，由 (H191) 前的定义有 \(Q^p=(-B_1)^{p-1}\)。故 \(\kappa_v=(-B_1)^g/Q^g\in F_v\) 是单位，\(\kappa_v^p=(-B_1)^g,\ \kappa_v^2=Q\)。于是
\[
 J_\theta=\kappa_v\zeta^{\nu_v(\theta)}G_\theta(T),\qquad
 U^+=(\mathcal T(J_\theta))_\theta,\quad
 R^+_v=(\mathcal T(\zeta^{\nu_v(\theta)}))_\theta .
\]
由 \(J_\theta\bar J_\theta=s\) 得 \(\bar J_\theta=\kappa_v\zeta^{-\nu_v(\theta)}\bar G_\theta(T)\)。故 \(U^+/\kappa_v=R^+_v+O_v(T)\)，两个实分量使用同一标量。

**结论。** 对任意 \(\mathcal W\subseteq\mathcal V\)，
\[
 \begin{split}
  \sum_{v\in\mathcal W}w_v>0.78M
  &\ \Longrightarrow\quad U^+\in\langle R^+_v:v\in\mathcal W\rangle_F,\\
  \max_{\{R^+_v:v\in\mathcal I\}\ {\rm independent}}\sum_{v\in\mathcal I} w_v
  &<0.78M .                                                          \tag{H221}
 \end{split}
\]
复用 (H217)–(H219) 的证明，去掉一次行，把 \(h+a_0\) 换成 \(h/2+a_0\)。上界成为 \(h/2+a_0+k a_0+M/g\)。这里 \(ka_0/M<0.27\)。事实上 \(a_0\le x_0/2+\log3\)，在 \(k\le p^2/5\) 时用 \(M>0.991p^2t\)，在其余范围用 (H220) 和 \(x_0>2t-\log5\)。代入 (H210) 即证。

**尚需的反向结论。** (H215)、(H221) 都是对实际标号的限制。若能在相应列族上找到总权达到阈值的无关行，或证明删去所允权重后实际取值不在剩余行空间，即可排除该点。现有证明没有这样的秩下界。地方很多时，行数可能比列数大得多，单凭相位互异也不能推出行无关。

[复核程序](verify_weighted_jacobi_spans.py)在模 \(\ell^{2p}\) 的二次代数中同时核对 (H214) 与 (H221) 前的局部展开。两种剩余次数各检验 \(1224\) 组。在合成整数矩阵上核对 \(378\) 个子式的整除，包含 \(96\) 次前行被跳过而一次行增秩的选择。它们检验的是推理中的恒等式和计数。

<a id="triangular-jacobi-columns-in-both-cases"></a>

## 32. 两种情形的独立列与秩一等式

本节取 \(p\ge B\)，普通类群总 \(p\)-秩任意。第一情形使用 (H208) 的一条边，第二情形使用 \(p\mid C\) 的中央边。因此 (H209) 的 \(w_v,M\) 仍适用。秩下界说的是实际相位及其一次系数在 \(K=\mathbf Q(\zeta_p)\) 上的矩阵秩。先给出可取的列数 \(m\)，再给出矩阵。

### 32.1 带有区分赋值的列

使用 \(\theta=\sum_i c_{\theta,i}\sigma_i\) 的非负 Stickelberger 算子，满足 \(\theta+\bar\theta=\mathcal N\)。第一情形再要求 \(m_\theta=0\)。下列两族中，按正整数 \(j\) 从小到大排列算子 \(\theta_j\)。每列有一个与它同标号的素理想方向 \(i_j=j^{-1}\bmod p\)，且
\[
          c_{\theta_j,i_j}=0,\qquad
          c_{\theta_{j'},i_j}=1\quad(j'>j).                         \tag{H222}
\]

**第一情形。** 此时 \(q_p(2)=0\)。确实暂在 (H211) 中把偶坐标排作 \(B_1\)，此时 \(r\ne0,\ d\equiv-\zeta^{-1}\) 于二上方。取 §30.1 的 \(m_\theta\ne0\)，剩余域中 \(\zeta^{-2r m_\theta}\) 是 \(p\) 次幂，故 \(p^2\mid2^{p-1}-1\)。于是 (H191) 的 \(\psi\) 满足 \(m_\psi=2q_p(2)=0\)，每个共轭也如此。回到原选的边，取
\[
 m=\lfloor\sqrt{p/2}\rfloor,\qquad 1\le j\le m,\qquad
        u_j=\lceil p/(2j)\rceil,\qquad \theta_j=\sigma_{-u_j}\psi .  \tag{H223}
\]
有 \((j-1)u_j<p/2<ju_j<p\)，左式用 \(j(j-1)<p/2\)。在方向 \(i_l=l^{-1}\) 读到的系数等于 \([-lu_j]_p>p/2\) 的示性函数，其中 \([\,]_p\) 取最小正剩余。这就给出 (H222)。

**第二情形。** 除 (H223) 外还能用以下族。令 \(D=\lfloor p^{1/3}\rfloor\)，取
\[
 \begin{gathered}
  2\le d\le D,\quad 1\le a<d,\quad (a,d)=1,\quad
  1\le r'<d,\quad ar'\equiv-p\bmod d,\qquad j=(p+ar')/d,\\
  b+1\equiv d/a\bmod p,\quad 1\le b\le p-2,\qquad
                       \theta_j=\theta_{-b,-1}.                    \tag{H224}
 \end{gathered}
\]
同一 \(j\) 只取一个代表，\(m\) 为不同 \(j\) 的数目。这里 \(r'<j<p\)。在 \(i_l\) 处，(H224) 的系数是 \([bl]_p+l<p\) 的示性函数。于 \(l=j\)，因 \([(b+1)j]_p=r'<j\)，发生进位。若 \(1\le l<j\) 已发生进位，记 \(u=[(b+1)l]_p<l\)，则 \(dl-au\) 是严格介于零和 \(p+ar'<2p\) 之间的 \(p\) 的倍数，只能等于 \(p\)。于是 \(u\equiv r'\bmod d\) 且 \(0<u<r'\)，矛盾。这证明了整组三角条件。

该族满足
\[
  \frac{\sum_{2\le d\le D}\varphi(d)}
       {\max_{1\le n\le D^2}\tau_0(n)}
     \le m\le D(D-1)/2,\qquad m=p^{\,2/3-o(1)},                      \tag{H225}
\]
其中 \(\tau_0\) 为正因子个数。因 \(ar'<D^2<j\)，从 \(j\) 唯一恢复 \(d=\lceil p/j\rceil\)，继而恢复 \(ar'\)，故重复数受分母控制。下界的分子为 \(\gg D^2\)，因为方盒中不互素的数对至多 \(D^2\sum_{n\ge2}n^{-2}<0.65D^2\)，再按大小排序。对任意 \(\varepsilon>0\)，大素数 \(q\) 满足 \(a+1\le2^a\le q^{\varepsilon a}\)，有限个小素数各补一个固定常数，故 \(\tau_0(n)\ll_\varepsilon n^\varepsilon\)。这给出渐近式，也可直接按 (H224) 计数。

### 32.2 正算子的实际值和相位

以下 \(\Theta\) 可用上节任一整族，也可添入更多满足相同非负性、权及第一情形矩条件的算子。对每个 \(\theta\in\Theta\)，在 \(K\) 中选 \(J_\theta\) 满足
\[
 (J_\theta)=I^\theta,\quad J_\theta\bar J_\theta=s,\quad
 J_\theta^p=(-B_1)^g H_0^{1-\delta}G_\theta(T)^p,\qquad
 H_0=\prod_{i=1}^g(\lambda_i\zeta^{-i/2}),\quad H_0^2=(-1)^g p .     \tag{H226}
\]
这里 \(i/2\) 在 \(\mathbf F_p\) 中计算，最后的幂级数的 \(p\) 次幂以有理函数解释。中央边已在 §31 证明。第一情形，(H211) 及 \(m_\theta=0\) 给
\((\alpha^\theta)^2=(-1)^g s^p\Gamma_\theta^p\)，故 \(\alpha^\theta\) 在 \(K\) 内有 \(p\) 次根。又 \((\prod_i\lambda_i^{c_{\theta,i}})^2=(-1)^g p\)，只需调整根的正负号。取理想及与复共轭的积即得前两式。

写 \(\epsilon=(-1)^{g(1-\delta)}\)，\(\xi=1\) 当 \(\epsilon=1\)，否则取 \(\xi=\zeta-\zeta^{-1}\)。对于 \(v\in\mathcal V\)，沿用 §31 的 \(Q=s/G_{\mathcal N}(T)\)，令
\[
 \kappa_v=\frac{(-B_1)^g H_0^{1-\delta}}{(\epsilon Q)^g},
 \qquad J_\theta=\kappa_v z_{v,\theta}G_\theta(T),\qquad
                    z_{v,\theta}\in\mu_p .                         \tag{H227}
\]
由于 \(Q^p=(-B_1)^{2g}p^{1-\delta}\)，有 \(\kappa_v^2=\epsilon Q,\ \kappa_v^p=(-B_1)^g H_0^{1-\delta}\)。同时 \(\bar J_\theta=\epsilon\kappa_v z_{v,\theta}^{-1}\bar G_\theta(T)\)。因此 \(v\) 之上的两个地方若不同，它们给同一个 \(z_{v,\theta}\in K\)，且 \(\xi\kappa_v\in F_v^\times\) 为当地单位。

特别地 (H221) 也适用于本节第一情形，实际行改取 \((\mathcal T(\xi J_\theta))_\theta\)。只在实际行的高度上多加 \(\log2\)，每条相位行不变。在 (H220) 用 \(e=2\) 得
\(ka_0/M\le (x_0/2+\log3)/(2(x_0+t-0.32))<0.25\)，故仍可取 \(0.78M\)。

### 32.3 对任意足够重的地方集给出列秩下界

定义 \(K\) 上的列向量和对角矩阵
\[
 u=(J_\theta)_{\theta\in\Theta},\qquad
 a_v=(z_{v,\theta})_{\theta\in\Theta},\qquad
 D_0=\operatorname{diag}\!\left(-\sum_i c_{\theta,i}/\lambda_i\right)_\theta .
\]
给 \(v\) 指定 \(d_v\in\{0,1,2\}\)，按次序选 \(a_v,D_0a_v\) 的前 \(d_v\) 个向量。用 \(\mathcal A\) 表示这些向量构成的矩阵。则
\[
 \boxed{\quad
     u\in\operatorname{im}_K\mathcal A
      \quad\text{或}\quad \sum_v d_v w_v>0.51M
     \quad\Longrightarrow\quad
      \operatorname{rank}_K\mathcal A\ge m .\quad}                  \tag{H228}
\]
更准确地，只保留 (H222) 指定的 \(m\) 个坐标就有满行秩。这与 (H215) 的行矩阵不同。这里每个算子给一个坐标，(H215) 则同时使用算子差。

**证明。** 只看指定的 \(m\) 个坐标。若秩为 \(l<m\)，从 \(l\) 个独立向量及 \(l+1\) 个坐标用子式得到非零线性型 \(L\)，消去全部选中向量。对每个一次向量先乘以 \(\lambda=1-\zeta\)，这样子式均为代数整数。令
\[
 E_m=m\left(\tfrac12\log m+\log\!\big(p(1+t)/2\big)+t/(p-1)\right).
\]
则各系数绝对值的最大值与一再取最大值，在全部复嵌入的对数平均至多 \(E_m\)。确实，先抽出所有一次向量的共同因子，再用 §30.3 的复估计及 Hadamard 不等式，\(\lambda\) 每次平均贡献 \(t/(p-1)\)。若使用与一的最大值，上述统一乘积界在每处本身至少为一，因为 \(|\sigma\lambda|\ge4/p\)。\(l=0\) 时取单个坐标即可。

有
\[
       \log s\ge(1-1/p)h-\log(4p)/p>0.99h,\qquad
                   (p-1)E_m<0.98h .                                \tag{H229}
\]
第一式用 \(\max(|A|,|B_1|)\ge 2^{-1/p} z\) 和
\((A^p+B_1^p)/(A+B_1)\ge \max(|A|,|B_1|)^{p-1}/2\)。第二式在 (H223) 由 \(\log((1+t)/2)+t/(p-1)<0.12t\) 及 (H190) 得到，因为 \(1.37\cdot101t^2/\sqrt{2p}<0.98\)。两处比值在 \(t\ge21.48\) 递减。在 (H224) 用 \(m\le p^{2/3}/2\)、(H199) 直接给 \((p-1)E_m/h<p^{-1/3}\)。

由 (H222) 必有 \(L(u)\ne0\)。否则取 \(L\) 在指定顺序的首个非零系数 \(L_j\)。不同 \(\sigma_i I\) 两两互素，\(J_{\theta_j}\) 与 \(\sigma_{i_j} I\) 互素，更晚的项全被该理想整除。故 \(L_j\in\sigma_{i_j}I\)，从而 \(s\le |N_{K/\mathbf Q}L_j|\le\exp((p-1)E_m)\)，违反 (H229)。这排除了 (H228) 的第一个前提。

由 (H227) 的展开，若取前 \(d_v\) 项，则 \(L(u)\) 在 \(v\) 上方每处都被 \(T^{d_v}\) 整除。即使 \(v\) 在 \(K/F\) 分裂，两个地方也使用同一组被 \(L\) 消去的向量。因此取范数后有
\[
          \sum_v d_v w_v\le\tfrac12\log s+\log m+E_m<0.51M .         \tag{H230}
\]
最后一步用 (H210)、(H229)、\(\log m\le t\) 及 (H190)。这又排除了第二个前提，得证。

<a id="rank-one-representations-after-deletions"></a>

## 33. 允许删行后仍必须有的秩一表示

令星号表示共轭转置。对 §32 的同一族，写
\[
 D_1=D_0+(g/2)I_{\Theta},\qquad D_1^*=-D_1 .
\]
后式由 \(1/\lambda_i+1/\bar\lambda_i=1\) 及每个算子系数之和为 \(g\) 给出。在 (H215) 中给每个地方选择前 \(d_v\) 行，满足 \(\sum d_v w_v>\tau M\)。于是存在 \(e_v,f_v\in F\)，\(d_v=0\) 时两者为零，\(d_v=1\) 时 \(f_v=0\)，且
\[
       uu^*=\sum_v\big\{ e_v a_va_v^*
              + f_v\big((D_1 a_v)a_v^*+a_v(D_1a_v)^*\big)\big\}.   \tag{H231}
\]
事实上 (H212) 可用全部 \(b=\theta-\theta'\)。在 (H216) 取 \(P_b=J_\theta/J_{\theta'}\)，其相位为 \(z_{v,\theta}/z_{v,\theta'}\)，\(c_b\) 为两个对角元之差，且 \(sP_b=J_\theta\bar J_{\theta'}\)。同一差的不同写法给出的根若相差单位根，等式两边同时乘以这个单位根即可，不改动系数。

记 \(\mathcal E=\{v:f_v=0,\ e_v\ne0\},\ \mathcal D=\{v:f_v\ne0\}\)。由 \(\mathcal E\) 的 \(a_v\) 和 \(\mathcal D\) 的 \(a_v,D_1a_v\) 组成矩阵 \(B_0\)。**任一**表示 (H231) 都满足
\[
 m\le r=\operatorname{rank}_K B_0
              \le\frac{1+|\mathcal E|+2|\mathcal D|}{2}.             \tag{H232}
\]
而且在每一个实嵌入 \(\sigma:F\to\mathbf R\)，
\[
 |\mathcal D|+\#\{v\in\mathcal E:\sigma e_v>0\}\ge r,\qquad
 |\mathcal D|+\#\{v\in\mathcal E:\sigma e_v<0\}\ge r-1 .             \tag{H233}
\]
证明如下。由 (H231) 的像空间可知 \(u\in\operatorname{im} B_0\)。有常数列时，用 \(D_1\) 或 \(D_0\) 不改变张成空间，故 (H228) 给下界。将 \(-u u^*\) 移入和式，写成 \(B' H B'^*=0\)，其中 \(B'=[u\mid B_0]\)，\(H\) 为分块对角矩阵，分块依次为
\[
                -1,\qquad e_v,\qquad
                   \begin{pmatrix} e_v&f_v\\ f_v&0\end{pmatrix}.
\]
最后一种块行列式为 \(-f_v^2<0\)，恰有一个正方向和一个负方向。矩阵 \(H\) 非退化，\(B'\) 的 \(r\) 维行空间在此 Hermite 型下全迷向，故在正、负子空间上的投影都单射。分别计维数给 (H233)，相加给 (H232)。

这回答了秩一限制中的一部分问题。每次允许的删行之后，所选向量中必须有一组实际参与表示的向量，它们的数目至少 \(2m-1\)，而秩至多为其数目加一的一半。另一方面，(H228) 对超过 \(0.51M\) 的任一组前缀行要求指定子矩阵满秩。二者尚无矛盾，一颗完全分裂素数本身就有 \(g\) 个实域地方，而 (H225) 保证的列数仍小于 \(g\)。

[复核程序](verify_weighted_jacobi_spans.py)对 \(5\le p<1200\) 的 \(194\) 个素数直接检查 (H223) 的 \(2890\) 列和 (H224) 的 \(3562\) 对参数。后者共给出 \(2231\) 个不同的列标号，按素数分别计数。另核对 \(72\) 组有限域共轭斜率和矩阵秩。在 \(B=2\,147\,483\,867\) 处，第一族有 \(32768\) 列，第二族从 \(505955\) 对参数得到 **\(160259\) 列**。小素数计算只核查算子系数和线性代数，不假定这些素数实际满足 \(q_p(2)=0\)。

<a id="weighted-determinants-at-two-and-at-p"></a>

## 34. 同一标号组的全部独立行与更强的高度下界

本节仍取 \(p\ge B\)，两种情形、普通类群总 \(p\)-秩任意，沿用 §§27、30 的 \(h=\log z,\ t=\log p\)。下界提高到
\[
 \boxed{\qquad
 h>\frac{6p^2}{25\log p}\quad\text{（两种情形）},\qquad
 h>(4p^2-11p)\log p\quad\text{（第二情形）}.\qquad}                   \tag{H234}
\]
第一式的系数 \(6/25\) 取在 \((\log2)^2/2\) 之下。使用正的 Jacobi 算子使实际值的对数大小降到 \((\log s)/2\)。由 (H218) 的逐行办法，既无需指定哪个系数首先非零，也不必在两个次数之间预留间隔。以下还给出能同算的素数组。

### 34.1 在一组分解群上固定同一局部支

仍用 \(d(T)\) 表示 (H191) 的函数。取非负 Stickelberger 算子 \(\theta=\sum_i c_i\sigma_i\)，使 \(\theta+\bar\theta=\mathcal N\)，并设
\[
        m_\theta=\sum_i i c_i=0,\qquad
        c=\sum_i c_i/i\ne0\qquad\text{于 }\mathbf F_p .             \tag{H235}
\]
这一小节不要求边满足 (H208) 的长度或不等条件。由 (H226) 可取 \(J\) 使 \((J)=I^\theta,\ J\bar J=s\)，且 \(J^p=\pm\alpha^\theta\)。写 \(\epsilon=(-1)^{g(1-\delta)}\)，则 \(Z=\epsilon J/\bar J\) 满足 \(Z^p=d(T)^\theta\)。

对 \(D\le\Delta=\mathbf F_p^\times\) 记 \(A_D\) 为 \(\sum_{a\in D}a^{-1}\sigma_a\) 的整群环提升。若
\[
                 \sum_{i\in bD}i c_i=0\bmod p
                         \quad\text{对每个陪集 }bD,                 \tag{H236}
\]
则 \(A_D\theta=pB_D\) 为 \(p\) 的倍数，因为在 \(\sigma_b\) 的系数模 \(p\) 正是上述和除以 \(b\)。此时
\(Z^{A_D}/d(T)^{B_D}\in\mu_p\)，且与提升无关。

先取 \(D=\Delta\)，由 (H235) 条件成立。将 \(J\) 乘以一个 \(p\) 次单位根，使
\[
             Z^{A_\Delta}=d(T)^{B_\Delta}.
\]
这是唯一可行的调整，因为相应指数为 \(2|\Delta|\ne0\bmod p\)。此后对每个满足 (H236) 的子群都有 \(Z^{A_D}=d(T)^{B_D}\)。确实，取陪集代表集 \(R\)，以 \(A_R\) 表示 \(\sum_{a\in R}a^{-1}\sigma_a\) 的任意整提升。因 \(A_R A_D\) 可用作 \(A_\Delta\)，上述小群的单位根商的 \(|R|\) 次幂为一，而 \(p\nmid |R|\)。

令 \(\mathcal Q\) 收入所有 \(\ell\ne p,\ \ell\mid A+B_1\) 使 \(D=\langle-1,\ell\bmod p\rangle\) 满足 (H236)。在每个 \(\ell\) 上方 \(Z^p\equiv1\)。在剩余值上 \(\sigma_\ell\) 按 Frobenius 作用，复共轭因 \(\bar Z=Z^{-1}\) 也按对应指数作用。因此 \(Z^{A_D}\equiv Z^{|D|}\)，而 \(d(T)\equiv1\)，故 \(Z\equiv1\)。同一结论适用于全部共轭。

对 \(1\le j\le p-1\) 选 \(J_j=\pm\sigma_j J\)，将 \(J_j^p\) 中的公共因子统一为 \((-B_1)^g H_0^{1-\delta}\)，如 (H226)。在 \(\mathcal Q\) 上各个 \(J_j^p\) 的剩余相同，且 \(J_j^2\equiv\epsilon s\)。因 \(p\) 为奇数，所有 \(J_j\) 剩余相同。于是置
\[
        X_0=T/(p\lambda),\qquad
        G_j(X)=\prod_i (1-p\lambda X/\lambda_{ij})^{c_i/p},
\]
就在每个上述地方有 \(J_j=\kappa G_j(X_0)\)，其中当地单位 \(\kappa\) 与 \(j\) 无关。事实上商的 \(p\) 次幂相同，商又有相同的剩余。

**算子 \(\psi\)。** 当 \(q_p(2)=0\) 时，(H235) 由 (H191)、(H195) 和 §32.1 成立，\(c=1/8\)。所有满足 \(2\in D\) 的地方都在上述判据内。为此取 \(a^{-1}\) 在模 \(p^2\) 下的 Teichmüller 提升作 \(A_D\) 的系数。此时 \(\sigma_2 A_D\equiv2 A_D\bmod p^2\)，故 \(A_D\psi=A_D(2-\sigma_2)\vartheta\in p\mathbf Z[\Delta]\)。特别地，以偶坐标为右端时，\(\mathcal Q\) 必包含素数二。

### 34.2 野素可以单算，也可以一起算

当 \(\delta=1\)，令 \(v=v_p(A+B_1)=p\,v_p(C)-1\)。在野素启用上面的 \(G_j\)。此处不要求 \(m_\theta=0\)，因为 (H211) 的中央边已有无修正项的等式。单算野素可直接用 \(\psi\)。各 \(G_j(X_0)\) 收敛，且 \(G_j(X_0)-1\) 的 \(p\) 进赋值至少 \(v-1-1/(p-1)\)。这是 §28.1 的阶乘估计。由 §31 的 \(J_j\) 以及 \(Q=s/G_{\mathcal N}(T)\) 取同一 \(\kappa=(-B_1)^g/Q^g\)，分别调整 \(p\) 次单位根即可得到 \(J_j=\kappa G_j(X_0)\)。

若还满足 (H235)，上述局部指定的 \(J_1\) 恰好符合 §34.1 的唯一调整。事实上 \(J_1/\bar J_1\) 和 \(d(T)\) 均模 \(\lambda^2\) 为一，故全群的单位根商必为一。各 \(j\) 也如此，因共轭保持唯一的野素和调整等式（群环交换）。所以可在 §34.1 的同一组全局数上同时计入野素。

### 34.3 每一个增秩项的收益

写
\[
 W=\sum_{\ell\in\mathcal Q} v_\ell(A+B_1)\log\ell
       +\delta\big(v-1-1/(p-1)\big)t .                              \tag{H237}
\]
非中央边省略最后一项。单算野素时前一项取零。对 \(1\le m\le p-1\) 有
\[
           \log s\ \ge\
   2(m-1)W-\{2m(m-1)+m+1\}t .                                      \tag{H238}
\]
证明如下。取 \(J_1,\ldots,J_{p-1}\) 作初始行，依次尝试加入
\(R_n=([X^n]G_j)_{j=1}^{p-1}\)，\(0\le n<m\)。如 (H195) 有
\(R_n(j)\equiv(-c/j)^n/n!\bmod\lambda\)，故这 \(m\) 行独立，至多一行不使已有的秩增长。每行 \(R_n\) 整，每个复嵌入下元素绝对值不超过 \(p^{2n}\)，因为 \(\sum c_i/p<1\)，用 (H196) 的卷积即可。

若 \(R_n\) 增秩，在 §34.1–2 所取的每个地方都可减去
\[
           X_0^{-n}\left(\kappa^{-1}(J_j)_j
                         -\sum_{l<n} X_0^l R_l\right)
\]
而不改与以前各行的外积。余项逐项除以 \(X_0\) 后当地整。野素处需核对次数 \(k\ge p\) 的尾项。它们在再除以 \(X_0\) 后的赋值至少
\((k-n-1)v_p(X_0)-k/(p-1)>0\)，因为 \(n\le p-2\)。故每次增秩都可扣除 \(W\)，与 (H218) 一样在其余地方用原行。初始行的高度至多 \((\log s+t)/2\)，第 \(n\) 行的费用至多 \((2n+1/2)t\)。对最终非零外积应用乘积公式即得 (H238)。

### 34.4 代入数值

在第一情形取偶坐标为 \(C\)，不要求这条边满足 (H208)。§32.1 给 \(q_p(2)=0\)，于是用 \(\psi\) 时 \(W\ge P=p\log2\)。在 (H238) 中取 \(n=m-1=\lfloor P/(2t)\rfloor\)。由配方
\[
 \log s\ge 2nP-(2n^2+3n+2)t
          \ge P^2/(2t)-(3n+4)t
          >\frac{6p^2}{25t}.                                       \tag{H239}
\]
末步用 \(\log2>0.693,\ (3n+4)t<p^2/(10^5t)\)，后者由 \(t^2/p<10^{-6}\) 即得。

在第二情形取中央边。用[已有的三次整除](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) \(v_p(C)\ge3\)。也可从 (H211) 直接核对。分别排 \(A-C\)、\(B_1-C\) 为非中央和，对应的两个 \(s\) 的素因子均为 \(1\bmod p\)，因为其处有一个阶 \(p\) 的非平凡坐标比。每颗这样的素数 \(\ell\) 整除另一条 \(p\) 单位坐标。暂把这条坐标排作第二加数，把 \(-C\) 作第一加数，此时 (H211) 中 \(r=1\)，而 \(d\equiv-\zeta^{-1}\) 于 \(\ell\) 上方。故取 \(m_\theta\ne0\) 即知 \(\zeta^{-2m_\theta}\) 在剩余域是 \(p\) 次幂。因剩余次数为一，\(\ell\equiv1\bmod p^2\)。因此两边的 \(s^p\equiv1\bmod p^3\)。设 \(D=A,B_1\) 依次代入，得
\[
                D^{p-1}\equiv1-C/D\pmod{p^3}.
\]
因 \(B_1\equiv-A\bmod p^3\)，两式相减即得 \(p^3\mid C\)。

单用野素、\(\theta=\psi,\ m=p-1\)，(H238) 给出保留完整深度的估计
\[
 \frac{\log s}{t}\ge
  2(p-2)\big(p\,v_p(C)-p-1-1/(p-1)\big)-p
           >4p^2-11p .                                             \tag{H240}
\]
因 \(s\le z\)，(H239)、(H240) 证明 (H234)。这也把 (H185) 以下共同待排除的区间收紧为
\[
             \frac{6p^3}{25\log p}<H=p\log z<H_\dagger ,
 \quad \text{第二情形还需}\quad (4p^3-11p^2)\log p<H.                \tag{H241}
\]
上述证明独立于短解的指定非消失和外部高度上界，只有区间的右端使用 (H185)。对于 \(D=\{\pm1\}\)，(H236) 要求 \(c_i=c_{-i}\bmod p\)，与 \(c_i+c_{-i}=1,\ c_i\in\{0,1\}\) 冲突。故该固定相位办法仍不能处理 (H210) 的主要部分。

[复核程序](verify_fermat_dyadic_determinant.py)直接比较 \(3588\) 组算子与子群的陪集和、群环乘法，其中 \(1884\) 组满足 (H236)，\(696\) 组还满足非零斜率。对 \(1093,3511\) 另验 \(\langle-1,2\rangle\) 的全部陪集，分别为三个和一个。正算子的 Vandermonde 展开另验 \(9820\) 个系数。

<a id="all-phase-fibres-from-a-wronskian"></a>

## 35. 每个实际相位纤维的统一重数界

这里对 §§30–34 换一种用法。取 \(p\ge B\)，第一或第二情形，本原整数点的任意排列，普通类群总 \(p\)-秩任意。仍在 \(K=\mathbf Q(\zeta_p)\) 上，取 \(h=\log z,\ t=\log p,\ T=(A+B_1)/B_1\)。本节对所有实际开根关系同时适用，包括有理素数 \(\ell\equiv\pm1\bmod p\) 的情形。对于任一非零关系，任一指定相位的全部权重小于 \(h/48\)，第二情形小于 \(h/1000\)。再给出一组关系的全相位出现条件。与[早先的多权重数估计](FERMAT_LINEAR_CUSP_DIRECTIONS_AND_COFACTOR.md)所用的尖点坐标有别，这里只计下式中的线性因子，量化条件直接用 \(h\)。

### 35.1 相位的定义和权重

记 \(I_0=\mathbf F_p^\times,\ f_i(X)=1-X/\lambda_i\)，在 \(K^\times/K^{\times p}\) 中定义
\[
       \mathcal B_T=\ker\left(\mathbf F_p^{I_0}
         \longrightarrow K^\times/K^{\times p},\quad
                         b\longmapsto\sum_i b_i[f_i(T)]\right).       \tag{H242}
\]
对 \(\mathcal B_T\) 的整提升固定相乘相容的根 \(P_b\)，令 \(P_b^p=\prod_i f_i(T)^{b_i}\)，并规定 \(P_{p e_i}=f_i(T)\)。具体取模 \(p\) 的一组基的整提升，为各基向量选根。其余整向量先按基写出整数线性组合，再按差的 \(p\) 倍指数补乘各 \(f_i(T)\)。若改变组合系数，改变的量是 \(p\) 的倍数，根的定义不变。

下列权均按 \(K\) 的局部次数除以 \(p-1\) 分配到各个对应地方。复处可逐嵌入各取 \(1/(p-1)\)。表中列的是分配前的权，零权处略去。
\[
 \begin{array}{c|l}
  \ell\ne p,\quad\ell\mid A+B_1 & v_\ell(A+B_1)\log\ell\\
  p & \max(0,v_p(T)-1-2/(p-1))\,t\\
  \infty & \max(0,-\log|T|-3t)
 \end{array}                                                         \tag{H243}
\]
记所得权为 \(w'_v\)。其和 \(W'\) 满足
\[
                         h-5t<W'\le h+\log2 .                        \tag{H244}
\]
事实上有限处之和至多 \(\log|A+B_1|\)，至多损失 \((1+2/(p-1))t\)。加上实绝对值项得到 \(\log\max(|A+B_1|,|B_1|/p^3)\) 减去该损失。由 \(\max(|A|,|B_1|)\ge2^{-1/p}z\) 知 \(\max(|A+B_1|,|B_1|)\ge z/4\)。

在每个正权处定义 \(\rho_v\in\mathcal B_T^\vee\)，使
\[
      P_b=\zeta^{\rho_v(b)}
             \prod_i f_i(T)^{b_i/p} .                               \tag{H245}
\]
右边的分数次幂一律从 \(X=0\) 的常数一支取值。非野有限处由整性收敛，野素及复处由下文的系数界收敛。因相乘规则成立，\(\rho_v\) 是线性泛函。若重新选定基向量的根，所有 \(\rho_v\) 同时平移同一个泛函。

### 35.2 同一读数上的估计

取 \(E\subseteq\mathcal B_T\) 维数 \(d\ge1\)，\(\eta\in E^\vee\)，记
\[
       W_E(\eta)=\sum_{\rho_v|_E=\eta} w'_v .
\]
对整数 \(2\le m\le p^d,\ 1\le n\le 2p^p\)，令
\[
       N=m(n+1),\qquad L=N+(p-2)m(m-1)/2 .
\]
则
\[
 \boxed{\quad
       \frac{W_E(\eta)}{h}\le \frac1m+\frac{p}{mn}
                              +\frac{(2L+3p)t}{h} .\quad}           \tag{H246}
\]
这里不要求 \(E\) 是 Galois 子模，也不要求 \(E\) 中的向量在各标号处互异。

**函数及秩。** 任取 \(m\) 个不同的 \(b\in E\)，用 \(0\le b_i\le p-1\) 的代表。令
\[
   F_b(X)=\prod_i f_i(X)^{b_i/p},\qquad
   X^j F_b(X)\quad (0\le j\le n)
\]
为所用的 \(N\) 列。各 \(f_i\) 有不同的单零点，故在 \(\overline{\mathbf Q}(X)\) 上按模 \(p\) 次幂独立，Kummer 理论给出 \(F_b\) 在该有理函数域上线性独立。

这些列的前 \(L\) 个系数行满列秩。取非零组合 \(Y=\sum_b Q_b(X) F_b(X)\)，\(\deg Q_b\le n\)，删去零项后有 \(l\) 个函数。它们在常数域上线性独立，所以通常的 Wronskian 非零。也可对幂级数作常数列变换，令首项次数互异，首项行列式就是非零的下降阶乘 Vandermonde。令 \(D(X)=\prod_i(\lambda_i-X)\)。由 \(F_b'/F_b\) 的简单分母逐阶求导，得
\[
     D^k(Q_b F_b)^{(k)}/F_b
           \quad\text{为次数至多 } n+(p-2)k\text{ 的多项式}.
\]
逐行乘 \(D^k\)，再逐列除 \(F_b\)，不改变 Wronskian 在零处的阶。所得多项式次数至多 \(l\cdot n+(p-2)l(l-1)/2\)。在原行列式中把一列换成总和 \(Y\)，可见其零点阶至少 \(\operatorname{ord}_0Y-(l-1)\)。所以
\[
          \operatorname{ord}_0Y
          \le l(n+1)-1+(p-2)l(l-1)/2\le L-1 .                      \tag{H247}
\]
若使用 \(E\) 的全部 \(m=p^d\) 列标号，还可把 \(L\) 换成 \(\min(L,m(n+p-1)+1)\)。事实上在这些函数生成的次数 \(m\) 的 Kummer 扩张上取 \(Y\) 的范数。它是非零多项式，因为 \(F_b\) 在有限点整。每个因子在无穷远的极点阶按底域计至多 \(n+(p-1)^2/p\)，故范数次数小于 \(m(n+p-1)\)。在零处的阶至少为原支的阶。这个补充用到完整的子空间，小 \(m\) 的估计则使用 (H247)。

**各处的大小。** 令 \(a=p\lambda^2,\ X=a Z\)，取 \(R_k\) 为各列的 \(Z^k\) 系数行。它们都是代数整数。在野素处，二项式中的第 \(j'\) 次乘上 \((a/\lambda_i)^{j'}\) 后，赋值至少 \(j'/(p-1)-v_p(j'!)\ge0\)，其余素处的整性显然。令
\[
                       U=(T^j\zeta^{-\eta(b)}P_b)_{b,j}.
\]
则 \(p B_1^{\,n+p-1} U\) 整。事实上 \(\sum_i b_i\le(p-1)^2\)，取 \(p\) 次幂后，\(B_1\) 清除普通分母，\(p^p\) 清除 \(\lambda_i\) 的分母。在复处有 \(|f_i(T)|\le p z/(2|B_1|)\)。由乘积公式及 \(|A+B_1|\le2z\) 得到
\[
 H_\wedge(U)\le (n+p-1)h+(p+n)t+\tfrac12\log N .                    \tag{H248}
\]
每个复嵌入 \(\sigma\) 有 \(|\sigma a|,|\sigma(a/\lambda_i)|\le p^2|\sigma\lambda|^2/4\)，每个二项式系数的绝对值至多一。用 \(\binom{k+p-2}k\le2^{k+p}\) 得
\[
                \|\sigma R_k\|_\infty\le 2^p C_\sigma^k,\qquad C_\sigma=p^2|\sigma\lambda|^2/2 .                     \tag{H249}
\]
此处为最大元素范数。由于 \(\log C_\sigma\) 的平均为 \(2t-\log2+2t/(p-1)<2t\)，故每行的复处欧氏范数的对数平均至多 \(2kt+p\log2+(\log N)/2\)。

**逐行计入精度。** 从 \(U\) 开始，依次加入 \(R_0,\ldots,R_{L-1}\) 中使秩增长的行。按 (H247)，恰好要加入 \(N-1\) 行。在 \(\rho_v|_E=\eta\) 的每个地方，置 \(Z_0=T/a\)。加入第 \(k\) 行时可以从它减去
\[
            Z_0^{-k}\left(U-\sum_{i<k}Z_0^i R_i\right).
\]
这是因为较早的每一行都属于此前的张成空间。此处 \(U=\sum_{i\ge0} Z_0^i R_i\)。故在有限处保留的误差逐项被 \(Z_0\) 整除，正好给 (H243) 的收益。复处有
\[
    C_\sigma|\sigma Z_0|=p|T|/2,\qquad
    \frac{C_\sigma|\sigma Z_0|}{1-C_\sigma|\sigma Z_0|}
            \le p|T|\le p^3 |T| .
\]
用 (H249) 估计尾和，所得误差的最大元素至多 \(2^p C_\sigma^k p^3|T|\)，也能扣掉 (H243) 的权。其他地方照用原行。特别地，较早的行若相关，跳过它不会破坏下一次的精度。

如 (H218)，对最后的外积计高度，得到
\[
     (N-1)W_E(\eta)
       \le H_\wedge(U)+(N-1)\big(2(L-1)t+p\log2+\tfrac12\log N\big).
\]
因为 \(N-1\ge mn\)，第一项中 \(h\) 的系数除以 \(N-1\) 至多 \(1/m+p/(mn)\)。由 \(d\le p-1,\ n\le2p^p\) 得 \(\log N\le2pt\)，其余附加项至多 \(3pt\)（已经除以 \(N-1\)）。这证明了 (H246)。

### 35.3 三个可直接使用的范围

1. **无附加高度条件。** 对任意一维或更高维的 \(E\) 和任意 \(\eta\) 都有
\[
 \frac{W_E(\eta)}h<
     \begin{cases}
       1/48 &\text{两种情形},\\
       1/1000 &\text{第二情形}.
     \end{cases}                                                     \tag{H250}
\]
分别取 \((m,n)=(83,9p),(1600,40p)\)。写 \(n=kp\)。由 (H234)、(H246)，两次只需比较
\[
  \frac{1+1/k}{m}+
   \frac{2mk+m(m-1)+3+2m/p}{p}
       \begin{cases}
             25t^2/6,\\
             1/3.99 .
       \end{cases}
\]
自 \(B\) 起递减，在 \(B\) 处代入 \(t<21.49\) 分别小于 \(0.02083,0.00096\)。

2. **随指数增长。** 即使只用一维的关系，取 \(n=mp\)，\(m\) 为 \((h/(pt))^{1/3}\) 向下取整后与 \(p\) 的较小者，得到
\[
 \frac{W_E(\eta)}h=O\left(\frac1p+
                 \left(\frac{p\log p}{h}\right)^{1/3}\right).        \tag{H251}
\]
常数与边、关系和标号无关。这是任一纤维的上界。

3. **全部相位出现。** 若 \(d=\dim E,\ m=p^d,\ h\ge20p m^4t\)，则对每个 \(\eta\) 都有
\[
           \frac{1}{4m}<\frac{W_E(\eta)}h
                 \le \frac1m+\frac{3}{4m^2}.                         \tag{H252}
\]
在 (H246) 取 \(n=2pm\)，则 \(2L+3p\le5pm^2\)，即得上界。由 (H244) 对其他 \(m-1\) 条纤维扣除此上界，得下界。这里的全部地方包括 (H243) 所计的野素和复处，不能不经检查便称为 \(m\) 颗有理素数。

<a id="full-support-on-every-heavy-set"></a>

## 36. 实际相位在任意大权重集合上的秩

### 36.1 全部排列都适用的结论

给 (H242) 中的整数向量用 \(\sigma_a e_i=e_{ai}\) 的作用。相乘相容的选根还可要求与 \(\Delta\) 作用相容。事实上 §35.1 的选择构成以 \(\mathcal B_T^\vee\) 为平移空间的仿射空间，\(\Delta\) 保持它，因为 \(T\) 有理且 \(\sigma_a f_i=f_{ai}\)。任取一点，在仿射空间内对其轨道按群元素平均即可，因 \(p\nmid|\Delta|\)。这样选定后有
\[
 b_k=(i^{-k})_{i\in I_0}\in\mathcal B_T
  \quad\Longrightarrow\quad
 \rho_{v\circ\sigma_a}(b_k)=a^{k-1}\rho_v(b_k) .                    \tag{H253}
\]
对 (H245) 作 \(\sigma_a\) 即得，\(v\circ\sigma_a\) 表示嵌入预合成。若 \(v\) 在 \(\ell\ne p\) 上且读数非零，取 \(a=\ell\bmod p\) 得 \(\ell^{k-1}=1\bmod p\)。事实上该处的常数一支在分解群作用下相容。偶 \(k\) 在野素和复处的读数都为零，分别用当地复共轭与实值的唯一性。具体说，偶向量可取 \(\pm i\) 两个位置相等的整数代表，实际根为实数，复处的常数一支也为实数。

由 (H250)，两种情形的任一集合 \(\mathcal V_0\) 只要 (H243) 总权至少 \(h/48\)，则
\[
       \operatorname{Aff}_{\mathbf F_p}
            \{\rho_v:v\in\mathcal V_0\}=\mathcal B_T^\vee .         \tag{H254}
\]
第二情形阈值可取 \(h/1000\)。否则这些读数都在某个仿射超平面内，取定义它的非零关系一维空间就违反 (H250)。特别地，对 \(h\ge20p^{4d+1}t\) 的任意 \(d\) 维子空间，(H252) 保证全部 \(p^d\) 种联合读数都出现。

两种情形的任一排列都有 \(b_{p-2}\in\mathcal B_T\)。事实上取 \(\alpha\) 和 \(\psi\) 如 (H191)。由 (H211) 有
\[
     \prod_i f_i(T)^{c_i-c_{-i}}=d(T)^\psi
                    \in\mu_p K^{\times p},\qquad
          \psi=\sum_i c_i\sigma_i .
\]
按权 \(p-2\) 投影消去权一的单位根，且指数向量在该权的分量非零，因为 \(\sum_i (c_i-c_{-i})/i=1/4\bmod p\)。由 (H253)，该读数非零的有限非野素必为 \(\pm1\bmod p\)。在 (H208) 的长边，复处没有权重，因 \(|T|\ge1/(2p)\)。故在这些边上，非零读数的 \(\pm1\bmod p\) 素数贡献超过 \(0.97h\) 的对数。这条结论还指明同一个权必须非零。

### 36.2 第二情形的中央边

现在取 \(p\mid C\)。令 \(J\) 为 \(2,\ldots,p-3\) 内满足 \(p\mid\operatorname{num}B_j\) 的偶指标集，\(R\) 为同一范围内其他偶指标。则
\[
             b_k\in\mathcal B_T\quad(k\in R),\qquad 2\in R.         \tag{H255}
\]
事实上 \(u_i=(A+\zeta^iB_1)/(\lambda_i p(A+B_1))\) 的类 \(U_i\) 全部不分歧，见[有符号标号的证明 (S9) 后 §8.1](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#signed-norm-moment-for-a-real-state)。由 Kummer 对偶、反射和 Herbrand 必要方向，不分歧根式的非平凡偶权只在 \(J\) 上出现，参见[两条 Artin 行的谱](SECOND_CASE_SIDE_COFACTOR_JOINT_TRANSLATION.md)。而 \(f_i(T)/u_i\) 与 \(i\) 无关，\(\sum_i i^{-k}=0\)，所以权 \(k\in R\) 的乘积类为零。最后用 \(B_2=1/6\)。

对 \(k=2\)，(H253) 使非零标号只可能来自 \(\ell\equiv1\bmod p\)。因此
\[
 \sum_{\substack{\ell\mid A+B_1,\ \ell\ne p\\
             \rho_v(b_2)\ne0\ (v\mid\ell)}}
      v_\ell(A+B_1)\log\ell
     \ \ge W'-W_{\langle b_2\rangle}(0)>0.998h .                   \tag{H256}
\]
求和条件在同一有理素数上方同时成立或同时不成立。对这些素数，非零的 \(b_2\) 标号随嵌入恰好遍历 \(\mathbf F_p^\times\) 一次。式 (H256) 和 (H204) 使用不同标号。

还有一个同时性结论。存在总对数重数超过 \(0.96h\) 的完全分裂素数，每颗都在权二上有非零读数，且在 \(R\) 中至少 \(97\%\) 的指标上有非零读数。因为把所有 \(k\in R\) 的零读数权相加，总和小于 \(|R|h/1000\)。于是零读数比例超过 \(3\%\) 的地方权重小于 \(h/30\)，再用 (H256) 即可。

若 \(E\) 为这些偶方向张成空间中含 \(b_2\) 的 \(d\) 维子空间，且 \(h\ge20p^{4d+1}\log p\)，则至少有 \(p^{d-1}\) 颗不同的完全分裂有理素数整除 \(A+B_1\)。事实上 (H252) 保证所有满足 \(\eta(b_2)=1\) 的读数都出现，刚证的唯一性使每颗有理素数只能负责其中一个。这里及 §35 均未使用双指数下界。

[核算脚本](verify_phase_fibre_bounds.py)在辅助分裂素数处验了 132 个形式级数矩阵、2684 列，其中 44 个使用完整子空间的范数界。至少有一个约化矩阵的前 \(N\) 行不足秩，延长到给定的 \(L\) 行后 132 个全部满列秩。脚本还核算了 23844 个重标号及 (H250) 的有理常数界。计算只核对公式，不假定存在整数反例。

<a id="first-order-reduction-of-the-jacobi-rows"></a>

## 37. 从相位的仿射秩到 Jacobi 取值行和导数行的秩

仍取 \(K=\mathbf Q(\zeta_p),\ F=K^+,\ p\ge B,\ g=(p-1)/2\)，普通类群总秩任意。第一情形取 (H208) 的边，第二情形取 \(p\mid C\) 的中央边。地方集、权和 \(M\) 用 (H209)，\(h=\log z,\ t=\log p\)。使用 §32 的全部列，以下论证只需要 \(\theta_i=\sigma_i\psi,\ i\in I_0=\mathbf F_p^\times\)，以及 (H222) 的一族。允许第二情形的 \(\psi\) 有 \(m_\psi\ne0\)。我们先得到对**任意地方子集**的两条秩下界，再看同一有理素数的全部子集。

### 37.1 选根和取一次项

写 \(c_\theta\) 为群环系数向量，取 \(b=\psi-\bar\psi\) 的系数，\(b^{(i)}=\sigma_i b\)，并写
\[
 b=\sum_{k\ {\rm odd}}\beta_k b_k,\qquad
 b_k=(j^{-k})_{j\in I_0},\qquad
 k_*=p-2,\quad
 \mathcal K=\{k\text{ 奇}:\beta_k\ne0,\ k\notin\{1,k_*\}\}.           \tag{H257}
\]
按 \(1,\ldots,p-2\) 取非零权的代表。由 (H211)、(H222) 前的假设，\(b^{(i)}\in\mathcal B_T\)。\(\mathcal B_T\) 在 \(\Delta\) 下稳定，故每个 \(\beta_k\ne0\) 的 \(b_k\) 都是实际关系。用 (H253) 选根。对每一实域地方 \(v\) 选 \(K\) 上方一处，定义
\[
  s_i(v)=\tfrac12\rho_v(b^{(i)})
       =\sum_{k:\beta_k\ne0}x_{v,k} i^k,\qquad
  x_{v,k}=\tfrac12\beta_k\rho_v(b_k),\qquad
  X_v=(1,(x_{v,k})_{k\in\mathcal K}).
                                                                    \tag{H258}
\]
奇 \(k\) 时 (H253) 保证选取哪一处都一样。

可把 (H227) 选成 \(z_{v,\theta_i}=\zeta^{s_i(v)}\)。先为每对 \(i,-i\) 取 \(J_{\theta_{-i}}=\epsilon\bar J_{\theta_i}\)。则相位互逆，且 \(J_{\theta_i}/J_{\theta_{-i}}\) 的 \(p\) 次幂为指数 \(b^{(i)}\) 对应的乘积。将两个 \(J\) 各乘互逆的单位根，即可使商等于 (H245) 的根，因为平方在 \(\mu_p\) 上可逆。这些算子互异，由 (H195) 的非零斜率及其 \(1/i\) 倍即得。重选根只给各坐标同时乘一个固定单位根，保留所有秩和 (H231)。

对任意地方集 \(\mathcal D\subseteq\mathcal P\subseteq\mathcal V\)，写 \(r_X(\mathcal P)\) 为 \(X_v,\ v\in\mathcal P\) 的 \(\mathbf F_p\)-秩，\(r_{XX}(\mathcal P)\) 为 \(X_v\otimes X_v\) 的秩。置 \(Q_v=a_va_v^*,\ Q'_v=(D_1 a_v)a_v^*+a_v(D_1 a_v)^*\)。则有
\[
 \boxed{\begin{aligned}
 \operatorname{rank}_K\big(\{a_v:v\in\mathcal P\}
                   \cup\{D_1a_v:v\in\mathcal D\}\big)
    &\ge r_X(\mathcal P)+r_X(\mathcal D),\\
 \operatorname{rank}_K\big(\{Q_v:v\in\mathcal P\}
                   \cup\{Q'_v:v\in\mathcal D\}\big)
    &\ge r_{XX}(\mathcal P)+r_{XX}(\mathcal D).
 \end{aligned}}                                                       \tag{H259}
\]
第二行的矩阵当作向量计秩。

**证明。** 置 \(\lambda=1-\zeta\)，以 \(A_i\) 表示坐标 \(\theta_i\) 上的线性函数。由 (H195)，\(D_1\) 在这些坐标上的对角元 \(d_i\) 满足
\[
                  d_{-i}=-d_i,\qquad \lambda d_i\equiv-1/(8i)
                                             \pmod\lambda .
\]
在所有导数向量上先乘 \(8\lambda^2\)。下表是分别在 \(a_v\) 与 \(8\lambda^2 D_1 a_v\) 上的读数模 \(\lambda\)，各读数都在野素处整。
\[
 \begin{array}{c|cc}
        &a_v&8\lambda^2D_1a_v\\ \hline
   (A_1+A_{-1})/2 &1&0\\
   (A_i-A_{-i})/(-2\lambda)&s_i(v)&i^{-1}\\
   (A_i+A_{-i}-A_1-A_{-1})/\lambda^2
           &s_i(v)^2-s_1(v)^2 &2(s_i(v)/i-s_1(v))
 \end{array}                                                        \tag{H260}
\]
这是 \(\zeta^s-\zeta^{-s}\equiv-2s\lambda\bmod\lambda^2\) 和
\(\zeta^s+\zeta^{-s}\equiv 2+s^2\lambda^2\bmod\lambda^3\) 的直接展开。

以第一行及第二行关于 \(i\) 的各权 \(k\in\mathcal K\) Fourier 系数为第一组测试 \(L\)，在第三行取 \(k-1\) 次系数的一半，再以第二行的 \(k_*\) 次系数补入常数坐标，得第二组 \(N\)。系数提取可在 \(K\) 中用任意野素整提升作线性组合。于是两组读数模 \(\lambda\) 是
\[
 \begin{array}{c|cc}
          &a_v&8\lambda^2D_1a_v\\ \hline
        L & X_v&0\\
        N & *  &X_v
 \end{array} .                                                       \tag{H261}
\]
分块消元即得 (H259) 第一行。特别地，由 (H254)，若 \(\mathcal P\) 的权至少为 \(h/48\)，第二情形用 \(h/1000\)，则 \(r_X(\mathcal P)=1+|\mathcal K|\)。这里把 \(F\) 的每个地方换成 \(K\) 中它上方的全部地方，权按次数相加正好不变。

用 \(-j\) 标号替代矩阵的第二坐标 \(j\)。在选定的子矩阵上，\(Q_v\) 成为 \(a_v\otimes a_v\)，同时 \(Q'_v\) 成为
\((D_1a_v)\otimes a_v+a_v\otimes(D_1a_v)\)，因为第二坐标先共轭再取相反标号。用 \(L\otimes L,\ L\otimes N\) 重复 (H261)，两次对角块都换成 \(X_v\otimes X_v\)，第二个上三角零块仍为零。由约化秩不超过原秩即证 (H259) 第二行。

<a id="a-single-rational-prime-cannot-carry-the-identity"></a>

## 38. 排除单颗素数的秩一表示，保留多素数的精确检验

沿用 §37。先证明
\[
                  |\mathcal K|>g(1/2+0.89/t).                     \tag{H262}
\]
令 \(j\) 为全部不规则偶指标数。对奇 \(k\ne1\)，置 \(r=p-k\)，则
\[
        (p-1)\beta_k
          =2\sum_{a=g+1}^{p-1} a^{r-1}
          =2(2-2^{1-r}) B_r/r\qquad\text{于 }\mathbf F_p .          \tag{H263}
\]
先用 (H191) 和奇性，再对 \(1,\ldots,g\) 用 Bernoulli 求和及 \(B_r(1/2)=(2^{1-r}-1)B_r\)。设 \(d=\operatorname{ord}_p4\)。在 \(r=2,4,\ldots,p-3\) 内，\(2^r=1\) 有 \(g/d-1\) 项。扣去 \(k_*\) 后
\[
             |\mathcal K|\ge g-1-j-g/d,\qquad
             d\ge\log(p-1)/\log2 .
\]
后式用 \(2^d\equiv\pm1\bmod p\)。

为明确常数，由 [Herbrand–Ribet 定理](https://math.berkeley.edu/~ribet/Articles/invent_34.pdf) 和[相对类数公式 (1.1)](https://cage.ugent.be/~kdbaene/Homepage_files/classnumber.pdf#page=1)，
\[
 p^j\le h^-(K)=2p\prod_{\chi\ {\rm odd}}
               \frac{|\sum_{a=1}^{p-1} a\chi(a)|}{2p}
          \le 2p\,\left(\frac{\sqrt p}{2\sqrt6}\right)^g .          \tag{H264}
\]
中间式也可从文献中的 \(L(1,\chi)\) 形式直接得到。把
\(\sum_{n\ge1}\sin(2\pi an/p)/n=\pi(1/2-a/p)\) 乘以 \(\bar\chi(a)\) 后相加，用原始 Gauss 和模长 \(\sqrt p\)，即
\(\sqrt p\,|L(1,\chi)|=\pi|\sum a\bar\chi(a)|/p\)。奇字符正交给分子平方的平均值 \(\sum_a a(2a-p)=p(p-1)(p-2)/6\)，再用均方界。代入 \(t=\log p\) 并用 \(p\ge B\)，有
\(\log(2\sqrt6)-t\log2/\log(p-1)-(\log(2p)+t)/g>0.89\)，证明 (H262)。

### 38.1 可同时保留的有理素数

每颗 (H209) 中的有理素数 \(\ell\) 上方有 \(g\) 个 \(F\) 的地方。用 \(a\in H=\mathbf F_p^\times/\{\pm1\}\) 标号，先任取一个基准地方，由 (H253) 有
\[
    X_{\ell,a}=(1,(x_{\ell,k}a^{k-1})_{k\in\mathcal K}),\qquad
    I_\ell=\{k\in\mathcal K:x_{\ell,k}\ne0\}.                        \tag{H265}
\]
令 \(\mathcal L_0\) 收集满足 \(|I_\ell|>g(1/2+0.40/t)\) 的素数，\(W_\ell=v_\ell(A+B_1)\log\ell\)。则
\[
             \sum_{\ell\in\mathcal L_0}W_\ell>0.949h .              \tag{H266}
\]

为证此式，先将 (H250) 的阈值改写为
\[
       W_E(\eta)/h<
        \begin{cases}
          0.007/t &\text{第一情形},\\
          0.021/t &\text{第二情形}.
        \end{cases}                                                   \tag{H267}
\]
第一情形使用[已发表的费马商筛](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)给 \(p\ge6.7\cdot10^{15}\)，第二情形仍用 \(p\ge B\)。在 (H246) 取 \(n=40p,\ m=\lfloor ct\rfloor\)，分别用 \(c=220,75\)。用 (H234) 后，\(tW_E(\eta)/h\) 至多
\[
  \frac{1.025\,t}{ct-1}+
  \frac{t}{p}\left(ct(80+ct)+3+2ct/p\right)
                \begin{cases}25t^2/6,\\1/3.99.\end{cases}
\]
两行在各自范围递减，在左端分别以 \(36.44<t<36.45,\ 21.48<t<21.49\) 代入，小于 \(0.0067,0.0206\)。由 (H262)，每颗不在 \(\mathcal L_0\) 的素数有超过 \(0.49g/t\) 个零读数。对全部 \(k\in\mathcal K\) 相加 (H267)，用 \(|\mathcal K|<g\)，被删去的总权小于 \(0.021h/0.49\)。再用 (H210) 即得 (H266)。这里的保留集已经足以两行全取时使用 (H231)，因为 \(M\le h+\log 2\) 且两种所需比例分别为 \(0.80,0.925\)。

### 38.2 一个轨道的全体子集

固定 \(\ell\in\mathcal L_0\)，地方集 \(\mathcal P,\mathcal D\) 都取在该素数上方，\(\mathcal D\subseteq\mathcal P\)，置 \(N=|\mathcal P|+|\mathcal D|\)。则
\[
 \begin{aligned}
 \operatorname{rank}_K\big(\{a_v:v\in\mathcal P\}
                \cup\{D_1a_v:v\in\mathcal D\}\big)
       &\ge \frac{1+|I_\ell|}{g}\,N,\\
 \operatorname{rank}_K\big(\{Q_v:v\in\mathcal P\}
                \cup\{Q'_v:v\in\mathcal D\}\big)
       &=N .
 \end{aligned}                                                        \tag{H268}
\]
第一式的有限域证明只需字符矩阵。所有 \(g\) 行的秩为 \(1+|I_\ell|\)。固定一组行基，乘以 \(H\) 的任意元素仍为行基，因这只把各列乘以单位。所有这样的平移基与 \(\mathcal P\) 的交的平均大小为 \((1+|I_\ell|)|\mathcal P|/g\)，故 \(r_X(\mathcal P)\) 不小于此数。对 \(\mathcal D\) 同理。又这些列所给的字符多于 \(H\) 的全部字符的一半，所以两两乘积已给全部字符。于是 \(X_v\otimes X_v\) 的 \(g\) 行独立。应用 (H259) 即证。

**推论。** 对 (H231) 任一表示，若实际参与的素数都在 \(\mathcal L_0\)，则至少有两颗不同的有理素数参与。事实上若只有一颗，令 \(\mathcal P=\mathcal E\cup\mathcal D\)。由 (H232)、(H268)，
\[
            m\le r\le (N+1)/2,\qquad
                         r>(1/2+0.40/t)N .
\]
于是 \(N<1.25t\)，但 \(N\ge 2m-1\)，且 \(m\ge\lfloor\sqrt{p/2}\rfloor\)。在第二情形不要求 \(q_p(2)=0\) 才能用 (H223) 的三角列，因为中央边允许任意 \(m_\theta\)。故矛盾。事实上，若两颗素数的 **\(X_v\) 行集合相同**，对只用它们的分析还需区分原来的 \(a_v\)。若原来的相位向量集本身也相同，合并重复向量的系数后仍只有一颗，仍被排除。

### 38.3 多颗素数的一个必要条件

在 (H265) 添常数栏 \(x_{\ell,1}=1\)，置 \(I^+=\mathcal K\cup\{1\}\)。对每个偶权 \(b\bmod p-1\)，构造 \(\mathbf F_p\) 上的矩阵
\[
    Z_b=\left(x_{\ell,k}x_{\ell,k'}\right)_{
              \ell\in\mathcal L_0,\quad k,k'\in I^+,\quad k+k'-2=b}.
                                                                       \tag{H269}
\]
这里 \(x_{\ell,1}\) 只是常数栏，与 (H258) 中可能存在的权一系数无关。基准地方的选择只将一整行乘以单位。以 \(W_\ell\) 为各行权，记 \(M_b\) 为行基最大总权。则
\[
                  \frac1g\sum_{b\ {\rm even}} M_b
       <\begin{cases}0.80 M &\text{第一情形},\\
                     0.925 M&\text{第二情形}.
         \end{cases}                                                    \tag{H270}
\]

按 \(W_\ell\) 递减排列 \(\mathcal L_0\)，对每个前缀一起取所有 \(g\) 个地方。逐个有理素数对 (H265) 的张量平方作字符变换，所得行空间按 \(b\) 直和分解，恰给同一前缀上各 \(Z_b\) 的行秩之和。由 (H259)，在全部 \(Q_v,Q'_v\) 上，前缀秩至少是此和的两倍。这里的 \(Q_v,Q'_v\) 只是 (H214) 中取 \(b=\theta-\theta'\) 的两组行的坐标限制。为免混淆，此处 \(b\) 暂指指数向量。对相同向量的不同写法，可以复制坐标并乘对应的固定单位根；从两项实迹坐标中在 \(K\) 上可线性恢复复坐标。因此 (H215) 中原实行在 \(F\) 上的秩也至少为该下界。由各前缀秩乘相邻权差再求和，最大无关行总权至少为 \(2\sum_b M_b/g\)。用 (H215) 即得 (H270)。

因 (H266)，这些矩阵的平均加权秩不能接近所有行的总权。尤其至少一个 \(Z_b\) 存在跨有理素数的非零行关系，且 (H268) 在单个有理素数上已排除这种关系。尚不能仅从 (H267) 排除跨素数关系，因为每个素数的行由同一相位列中的**乘积**构成。

[独立核算](verify_phase_character_ranks.py)检查 (H263) 的 4042 个系数。在辅助分裂素数处直接计算 Jacobi 相位向量和对角元，核对 240 组 (H259) 的两条秩不等式和 2580 个 (H269) 分块。形式数据包括同一轨道的不同基准点，479 个分块确实不足行秩。此外用有理数上界复核 (H267) 的端点。

<a id="all-six-families-at-the-cofactor-primes"></a>

## 39. 三个非线性余因子的六个方向都检测每个正则偶权

取两种情形的任一有符号排列
\[
   a^p+b^p+c^p=0,\quad
   S_a^p=p^{[p\mid a]}(b+c),\quad R_a=|a/S_a|,\qquad
   h=\log\max(|a|,|b|,|c|),\quad t=\log p .
\]
仍取本原非零整数，\(p\ge B,\ K=\mathbf Q(\zeta_p)\)，普通类群总 \(p\)-秩任意。这里的 \(S_a\) 是带符号整数，\(R_a\) 是正整数，二者互素，见[三条线性因子的分解](FERMAT_LINEAR_ROOT_SUM_AND_COORDINATE_GAP.md)。\(p\) 不整除 \(R_a\)。本节研究[有向互反式 (3)](FERMAT_PRIMARY_ORIENTED_PRIMES_AND_TAME_RECIPROCITY.md) 的 \(R_a\leftarrow R_c\)，用 \(R_a\) 的素数读出由 \(a,b\) 产生的根。排列任意，故同时处理六个方向。

对任一坐标都有 \(|a|^p\ge z^p-(z-1)^p\ge z^{p-1}\)，其中 \(z=\exp h\)。又 \(|S_a|^p\le2pz\)，故
\[
        \log R_a>(1-3/p)h,\qquad
                \ell\mid R_a\ \Longrightarrow\ \ell\equiv1\bmod p^2 .
                                                                      \tag{H271}
\]
第二式先用 \(-c/b\) 模 \(\ell\) 的阶为 \(p\)。若 \(p\mid a\) 或在第一情形，则 \(a+b,a+c\) 都是整数 \(p\) 次幂，约化后 \(-c/b\) 也有 \(p\) 次根。否则交换 \(b,c\) 使 \(p\mid b\)。对 \(A=b,B_1=a,C=-c\) 用 (H211)，其中 \(r=1\) 且 \(d(T)\equiv-\zeta^{-1}\) 于 \(\ell\) 上方，取 \(m_\theta\ne0\) 即得。

### 39.1 以坐标为变量的相位

令
\[
   x=a/b,\quad f_i(X)=1+\zeta^i X\quad(i\in\mathbf F_p),\qquad
   \mathcal B_x=\{d\in\mathbf F_p^{\mathbf F_p}:
                      \textstyle\sum d_i[f_i(x)]=0\}.
\]
本节的标号**包含零**。在 \(\mathcal B_x\) 的整提升上如 (H245)、(H253) 选相乘相容的等变根。保留下列总权，再按局部次数分配到 \(K\) 的各处
\[
 \begin{array}{c|l}
  \ell\ne p,\quad \ell\mid a & v_\ell(a)\log\ell\\
  p & (v_p(x)-1-1/(p-1))_+\, t\\
  \infty & (-\log|x|-\log4)_+
 \end{array} .                                                        \tag{H272}
\]
权和 \(W\) 满足 \(h-5t<W\le h\)。这是因为 \(\max(|a|,|b|)\ge2^{-1/p}z\)，计入复处相当于在扣除野素损失前取 \(\log\max(|a|,|b|/4)\)。以常数一支比较同一组根，读数仍记 \(\rho_v\in\mathcal B_x^\vee\)。

若 \(E\subseteq\mathcal B_x\) 有维数 \(d_0\ge1,\ \eta\in E^\vee\)，仍用 \(W_E(\eta)\) 表示这个相位的总权。取 \(2\le m\le p^{d_0},\ 1\le n\le 2p^{p+1},\ N=m(n+1)\)，则
\[
  \frac{W_E(\eta)}h\le\frac1m+\frac p{mn}
                       +\frac{(1.04 L+3p)t}{h},\qquad
  L=N+(p-1)m(m-1)/2 .                                                \tag{H273}
\]
若 \(m=p^{d_0}\)，可改用 \(L=m(n+p-1)+1\)。

逐项核对 §35.2 的证明。\(p\) 个不同的线性因子使 (H247) 中每次求导的次数增加至多 \(p-1\)。完整子空间取范数时，\(\sum d_i/p\le p-1\)，故范数的次数至多 \(m(n+p-1)\)。实际取值行用 \(b^{n+p-1}\) 即可清分母，复处清分母后的最大绝对值至多 \(2^{p-1}z^{n+p-1}\)。取 \(X=p\lambda Z\)。第 \(j\) 项的野素赋值至少 \(j/(p-1)-v_p(j!)\)，各处整性及 (H272) 的收敛成立。按 (H249) 取上界 \(2^p C_\sigma^k\)，这次 \(C_\sigma=2p|\sigma\lambda|\)，对数平均 \(t+\log2+t/(p-1)<1.04t\)。在正权复处，
\(C_\sigma|\sigma Z_0|=2|x|<1/2\)，几何尾项因子至多 \(4|x|\)。逐行扣权得到 (H273)，因为 \(\log N\le(2p+2)t\)，两处欧氏范数的 \((\log N)/2\) 等附加项在除以 \(N-1\) 后仍可用 \(3pt\) 覆盖。特别地，(H267) 的两条上界全部适用，用相同的 \(m,n\)，因为 \(1.04L\) 小于 (H246) 中原来的 \(2L\)。

还有一个确定标签。写 \({\bf 1}\) 为全部 \(p\) 个位置都是一的向量。因
\[
              \prod_{i\in\mathbf F_p}f_i(x)=1+x^p=(-c/b)^p,
\]
等变根必须为 \(-c/b\)，因它是有理数且没有非平凡有理 \(p\) 次单位根。故
\[
 \rho_v({\bf 1})\ne0\quad\Longleftrightarrow\quad v\mid R_a
               \qquad\text{在 (H272) 的正权地方}.                     \tag{H274}
\]
确实在非野处直接比较 \(-c/b\) 与一的剩余，野素及复处常数一支的乘积为有理局部域中的根，分别用 \(\mathbf Q_p\) 和 \(\mathbf R\) 中根的唯一性。每颗 \(\ell\mid R_a\) 在 \(K\) 的 \(p-1\) 个地方中，恰有一处给指定的非零读数，因该处有 \(-c/b\equiv\zeta^{\rho_v({\bf 1})}\bmod v\)。

### 39.2 全部正则方向和任意代表素

令 \(g=(p-1)/2\)，记
\[
 U_i=\frac{1+(a/b)\zeta^{-i}}{1+(a/b)\zeta^i}\quad (1\le i\le g),
 \qquad
 S=\ker(\mathbf F_p^g\longrightarrow K^\times/K^{\times p},
                           \quad e_i\longmapsto[U_i]).
\]
按 \(e_i\mapsto e_{-i}-e_i\) 把 \(S\) 等变地嵌入 \(\mathcal B_x\)。在 \(\mathfrak q\mid R_a\) 处，\(\rho_{\mathfrak q}|_S\) 恰为[原根相位](FERMAT_LOCAL_ROOT_PHASE_RANK_ACROSS_PRIMES.md) \(\phi_{\mathfrak q}\) 的这一族限制。若先已指定原稿的相乘相容根，两个选择只差固定泛函，仿射秩不变。若都等变，非平凡对偶权的分量也不变。设 \(\mathcal R\) 为 \(2,4,\ldots,p-3\) 中的正则偶指标。由奇伪单位的根理想映射及 Herbrand 必要方向，\(S\) 含所有 \(s=1-k,\ k\in\mathcal R\) 的方向，因为 \(s\ne1\)，相应奇类群分量为零，单位的奇部只有权一。于是
\[
 \begin{split}
 &\dim S\ge|\mathcal R|=g-1-j,\\
 &\boxed{\ \sum_{\substack{\ell\mid R_a\\
                   e_k^T\phi_{\mathfrak q}\ne0,\ \mathfrak q\mid\ell}}
                   v_\ell(R_a)\log\ell>0.999h
                 \qquad(k\in\mathcal R).\ }                         \tag{H275}
 \end{split}
\]
这里 \(e_k^T\) 是 (3) 使用的对偶作用，读数的源权为 \(1-k\)。同一 \(\ell\) 上方该投影同时为零或同时非零。在一维方向上用 (H267) 及 (H271)，因 \(3/p+0.021/t<0.001\)，即得 (H275)。

更一般地，任意 \(\ell\mid R_a\) 的一批素数只要合计对数重数至少 \(0.021h/t\)，把它们在 \(K\) 上方的**全部**地方都计入，则这些相位在 \(S^\vee\) 中仿射满秩。这是因为 (H273) 也适用于任一非零的非纯权关系。特别地，(H275) 使原互反式 (3) 对每个正则 \(k\) 都有相应的非零末位。还可把两族中固定的各一个正则偶权同时计入，所用 \(R_a\) 素数总权超过 \(0.998h\)，由两次零值估计即得。这两族的关系空间不必是直和。

如果
\[
            h\ge7 p^3t,                                             \tag{H276}
\]
则对每颗 \(\ell\mid R_a\) **任取上方一处**，这些读数在单族 \(S^\vee\) 中仍仿射满秩，故 \(R_a\) 至少有 \(g-j\) 个不同素因子。事实上在任意一维方向用 \(m=p,\ n=3p\) 的完整子空间版本。由 (H273)，每个给定读数的权少于 \(1.94h/p\)。若所选全部代表被某个仿射超平面包含，由奇指数关系在相反地方取同值，同时计两处，得到该读数的权至少
\(2\log R_a/(p-1)>1.94h/p\)，矛盾。这个断言只关于仿射张成，不要求所有读数等频。

### 39.3 唯一定向后的联合出现

对 \(d\) 维子空间 \(E_0\subseteq S\)，用 \(\rho_v({\bf 1})=1\) 给每颗 \(\ell\mid R_a\) 唯一定向，所得地方记为 \(v_\ell^*\)。若 \(d\ge1\) 且
\[
                    h\ge20p^{4d+5}t,                               \tag{H277}
\]
则每个 \(\eta\in E_0^\vee\) 都满足
\[
 \frac{p-1}{4p^{d+1}}h
   <\sum_{\substack{\ell\mid R_a\\\phi_{v_\ell^*}|_{E_0}=\eta}}
           v_\ell(R_a)\log\ell
   \le (p-1)\left(\frac1{p^{d+1}}+\frac3{4p^{2d+2}}\right)h .        \tag{H278}
\]
事实上取 \(E=E_0\oplus\langle{\bf 1}\rangle\)，\(m=p^{d+1},\ n=2pm\)。由于 (H273) 中 \(1.04 L+3p\le 5pm^2\)，(H252) 的证明不变。把 \(\eta\) 延拓到在 \({\bf 1}\) 上读一，用 (H274) 并按局部次数乘回 \(p-1\) 即证。因此每个 \(R_a\) 至少有 \(p^d\) 颗不同素数。这里 (H276)、(H277) 的高度门槛都保留为明文假设，(H275) 不需要这些门槛。

[核算脚本](verify_phase_fibre_bounds.py)另验含零标号的 192 组定向、4522 个地方值、61766 个奇性检查及 91 个完整子空间的系数矩阵。

<a id="one-arbitrary-place-per-prime"></a>

## 40. 任取代表素位的秩下界与低维相位的总权

本节取两种情形的本原点 \(a^p+b^p+c^p=0,\ p\ge B,\ K=\mathbf Q(\zeta_p)\)，普通类群总 \(p\)-秩任意。用 §39 的 \(h,t,g,j,R_c\)。分别考虑下列两类变量，标号取 \(I=\mathbf F_p^\times\)
\[
 \begin{array}{c|c|c|c}
 & x_0 & f_i(X)&w_\ell\\ \hline
 X&a/b&1+\zeta^i X&v_\ell(a)\log\ell\\
 T&(a+b)/b&1-X/\lambda_i&v_\ell(a+b)\log\ell .
 \end{array}                                                        \tag{H279}
\]
在每一类任取 \(w_\ell>0,\ \ell\ne p\) 的一组有理素数 \(\mathcal L\)，并为每颗素数**任取一个** \(K\) 上方地方 \(\mathfrak q_\ell\)。设 \(M_0=\sum_{\ell\in\mathcal L}w_\ell\)。把 \(I\) 上的奇向量空间记作 \(V\)，令
\[
 S=\{u\in V:\textstyle\prod_i f_i(x_0)^{u_i}\in K^{\times p}\},
 \qquad \tau=\dim V/S,\qquad
 R=\dim\operatorname{Aff}\{\rho_{\mathfrak q_\ell}|_S:\ell\in\mathcal L\}.
\]
幂次用整数提升，读数用 (H245) 或 (H272)。这里 \(R\) 是所选代表读数的仿射维数。两类均有 \(\tau\le j+1\)。事实上 \(f_i((a+b)/b)\) 取第二行的定义，与第一行的 \(f_{-i}(a/b)\) 之比为 \(-\zeta^i/\lambda_i\)，后者乘积的奇部幂类只在权一。对 \(X\) 用 (H275) 前的奇伪单位论证即得。

当 \(M_0\ge0.92h\) 时有
\[
 \boxed{\quad R\ \ge
       \left\lfloor\frac{\lfloor0.45\sqrt p\rfloor\log5}{t}\right\rfloor-j-1 .\quad}
                                                                     \tag{H280}
\]
此外在 (H265) 的范围，取 \(T\) 类，把 \(R_X\) 定为所选代表的 \(X_{\mathfrak q_\ell}\) 的仿射维数。则
\[
 \boxed{\quad R_X\ \ge
       \left\lfloor\frac{\lfloor0.25\sqrt p\rfloor\log5}{t}\right\rfloor-j-1 .\quad}
                                                                     \tag{H281}
\]
这里没有扣除 \(g/\operatorname{ord}_p4\) 项。在 \(p=B\) 处两式中减去 \(j+1\) 前的整数分别为 \(1561,867\)。这两条下界在 \(j\) 大时可以为空，特别是第一情形已知的[不规则指标数下界](../OPEN_PROBLEMS.md#case-i-global)会超过这里的平方根除以对数。下一小节给出含实际余维的版本，适用于较少的权重和较小的维数。这里不用 (H276) 的额外高度假设。

### 40.1 有限支撑的任意线性限制

若 \(D\subset V\) 是一个线性子空间，且
\[
   D\subset S,\qquad
   (\rho_{\mathfrak q_\ell}-\rho_{\mathfrak q_{\ell'}})|_D=0
                      \quad(\ell,\ell'\in\mathcal L),              \tag{H282}
\]
则在这些代表处，\(D\) 上的读数相同。对 (H280) 取满足条件的最大空间，有 \(\operatorname{codim}_V D=\tau+R\)。对 (H281) 先限制到 (H257) 的 \(\mathcal K\) 各方向之和 \(V_0\subset S\)，再取该空间内满足条件的最大子空间，此时 \(\operatorname{codim}_{V_0}D=R_X\)，因各 \(\beta_k\) 非零。

令 \(s\le g\)，取模 \(p\) 的一个原根 \(\gamma\)。在 \(i=\gamma^u,\ 0\le u<s\) 处各取 \(0,\ldots,4\) 中的一个整数，按奇性补足负标号，其余为零，得到 \(e\)。对 (H280) 使用 \(A e=e\)，对 (H281) 使用
\[
    A e=2e-\sigma_2 e,\qquad
            (\sigma_2 e)_i=e_{i/2}.
\]
两种情况分别记 \(b_0=1,3\)。若 \(B_D\) 是这些 \(A e\) 在 \(V/D\) 中的线性张成维数，则
\[
   B_D\le\tau+R\quad\text{或}\quad B_D\le j+1+R_X .                  \tag{H283}
\]
第二式因为 \(2-\sigma_2\) 杀掉所有满足 \(2^k=2\) 的权 \(k\)，特别是权一。其余奇权由 (H263) 仅须扣去来自 \(J\) 的权和 \(k_*=p-2\)。\(B_D\) 也可直接取限制到 \(s\) 个标签后的秩。

令 \(N_s\) 为下列集合中第 \(s\) 小的非负整数，若不足 \(s\) 项则不使用此参数组
\[
 \begin{array}{c|l}
 X,\ A=1 & 1,3,5,\ldots,p-2\\
 T,\ A=1 & n=0,2,\ldots,p-3,\quad n\notin J\\
 T,\ A=2-\sigma_2 & n=0,2,\ldots,p-3,\quad n\notin J,\quad 2^{n-1}\ne2\bmod p .
 \end{array}                                                        \tag{H284}
\]
对任意 \(2\le m<p\) 满足
\[
              5^s\ge m p^{B_D},\qquad N_s(m-1)<p-1,                \tag{H285}
\]
都有
\[
 \boxed{
    \frac{M_0}{g}\le
       \frac{4b_0 s\log R_c}{(p-1)(m-1)}
       +2(m-1)t+4s\log2+\frac{m\log m}{2(m-1)} .
 \ }                                                                \tag{H286}
\]
若计入这些有理素数上方满足同一读数的更多地方，左端可用它们按局部次数所得的实际权重。

**证明。** 采用[短支撑行列式 (R39)–(R41)](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#the-root-of-unity-at-central-linear-primes)的方法。第一条 (H285) 使 \(A e\) 在某个固定陪集中有 \(m\) 个原向量。写 \(d=A(e-e^0)\)，其中 \(e^0\) 是其中一个。对每个 \(d\) 取 \(P_d^p=\prod_i f_i(x_0)^{d_i}\) 的相容根，再乘 \(\zeta^{-\eta(d)}\)，其中 \(\eta\) 为 (H282) 中的共同读数。这些修正后根组成初始行 \(U\)。它们在选定地方都是常数一支，在复共轭地方亦然，因为所有 \(d\) 为奇向量，任一个实际根的复共轭均为它的逆。因此 (H272) 或 (H243) 的选中权重至少为 \(M_0/g\)，若共轭固定该地方，则当地次数至少为二。

在 \(T\) 类中根的理想是 \(\prod_i\mathfrak c_i^{d_i}\)，其中
\[
      \big((a+\zeta^i b)/\lambda_i^{[p\mid c]}\big)
                =\mathfrak c_i^p,\qquad N\mathfrak c_i=R_c .
\]
对 \(X\) 类先把 \(\mathfrak c_i\) 换为 \(\mathfrak c_{-i}\)，因为
\(b+a\zeta^i=\zeta^i(a+b\zeta^{-i})\)。共同有理因子及 \(\lambda_i\) 的理想均由奇性消去。各复处根的模为一。每对标号上的指数变化宽度在 \(A=1\) 时为四，\(A=2-\sigma_2\) 的两组分别给八和四，重叠时相加仍为上界。由 (R40) 的公共分母计数，
\[
              H_\wedge(U)\le4b_0s\log R_c/(p-1)+(\log m)/2 .
\]
对 \(X,T\) 分别以 \(X=p Z,\ X=p\lambda Z\) 展开 \(G_d(X)=\prod f_i(X)^{d_i/p}\)，取前 \(m\) 个系数行 \(R_k\)。式 (R41) 仍成立，节点改为
\[
     \theta_d=\sum d_i\zeta^i\quad\text{或}\quad
     \theta_d=-\lambda\sum d_i/\lambda_i .
\]
这些行整且每个复嵌入下的欧氏范数至多
\(\sqrt m\,2^{4s}p^{2k}\)，因为非零位置至多 \(4s\)，\(|d_i|\le12\)，而 \(|p\lambda/\lambda_i|\le p^2/2\)。这里 \((4s+k-1)\) 取 \(k\) 的二项式上界为 \(2^{4s+k}\)。

任意两原向量之差 \(e-e'\) 不是模 \(p\) 零向量。现在证明
\[
                 \operatorname{ord}_\lambda
                         (\theta_{Ae}-\theta_{Ae'})\le N_s .        \tag{H287}
\]
在 \(\mathbf F_p[[Y]]\) 截至次数 \(N_s\)，用 \(\zeta=\exp Y\) 作局部参数，即将 \(\lambda\) 换成 \(1-\exp Y\)。在 \(X\) 类，奇次系数依次读取
\(\sum (e_i-e'_i)i^n\)，乘以 \(1/n!\)。在 \(T\) 类，除去公共单位级数 \(\lambda/Y\) 后，由 \(Y/(\exp Y-1)\) 的展开，偶次系数为
\[
 \frac{B_n}{n!}\,
 \begin{cases}
      1 & A=1,\\
      2-2^{n-1}& A=2-\sigma_2
 \end{cases}
                  \ \sum_i(e_i-e'_i)i^{n-1}.                       \tag{H288}
\]
包括 \(n=0\)。只需指数级数至 \(N_s+1\le p-2\)（\(T\) 类），所有分母均可逆。两张表里被选中的 \(s\) 个读数去掉可逆系数后，都是以不同的 \(\gamma^n\) 或 \(\gamma^{n-1}\) 为节点的 Vandermonde 矩阵乘列向量 \(2(e_{\gamma^u}-e'_{\gamma^u})\)，不可能全零。这证明 (H287)。特别地，即使 \(\sigma_2\) 将部分标签移到已有标签上，分组所得 \(m\) 个 \(d\) 也各不相同。

由 (H285) 及 (R41) 的逆矩阵论证得前 \(m\) 个系数行的满秩。以 \(U\) 及令秩增长的 \(m-1\) 行作行列式，像 (R39) 一样扣除 (H279) 的目标权重，即得 (H286)。

### 40.2 实际可取的参数

令 \(s=\lfloor0.45\sqrt p\rfloor,\ m-1=\lceil2.2s\rceil\)，或 \(s=\lfloor0.25\sqrt p\rfloor,\ m-1=\lceil6.6s\rceil\)，按两结论先后使用。若 (H280) 或 (H281) 失效，由整数性及 (H283)，
\[
        B_D+1\le\lfloor s\log5/t\rfloor,\qquad
                        j\le0.075s .
\]
故 (H285) 第一式成立。第一组在两类都有 \(N_s\le 2(s+j)\le2.15s\)。第二组取不超过 \(2.25s\) 的非负偶数，因 \(\operatorname{ord}_p4\ge31\)，额外删去的至多 \(1+1.125s/31\) 个，仍有至少 \(s\) 项。因此 \(N_s\le2.25s\)。两组均有 \(N_s(m-1)<0.97p<p-1\)，因为 \(s\ge11585\)。

将 (H286) 乘以 \((p-1)/h\)。对两组，第一项均至多 \(20/11\)，因 \(\log R_c\le h\)。其余项合计小于 \(0.01\)，事实上可用 \(4p^{3/2}t/h\)。第二情形用 \(h>3.99p^2t\)，第一情形用 (H234) 和 \(p\ge6.7\cdot10^{15}\)，此时 \( (50/3)t^2/\sqrt p<0.001\)。故 \(2M_0/h<1.83\)，矛盾，(H280)、(H281) 得证。

特别地，(H266) 保留的同一组有理素数对每一种代表选择都满足 (H281)，且由 (H259) 得取值行秩至少 \(1+R_X\)。若用 \(Z_b\) 的所有二次乘积，则所有分块的秩之和至少为所有代表行 \(X_{\mathfrak q_\ell}\otimes X_{\mathfrak q_\ell}\) 的秩，后者又至少为 \(1+R_X\)，因为第一栏恒为一。这尚不保证 (H270) 中按 \(g\) 取平均的加权秩达到所需阈值。

[复核脚本](verify_phase_fibre_bounds.py)用求逆和 Bernoulli 递推两种方式比较 (H288) 的 511848 个系数，核对 2441 个分块（1038 个含移位重合）、9 个不规则指标和 380 组辅助素数上的级数秩，再用整数幂复核 (H280)、(H281) 的端点。

<a id="the-second-moment-of-all-local-phases"></a>

## 41. 所有相位重数的平方偏差

取两种情形的本原整数点 \(a^p+b^p+c^p=0,\ p\ge B=2\,147\,483\,867\)，\(K=\mathbf Q(\zeta_p)\)，不限制普通类秩。仍取 \(h=\log\max(|a|,|b|,|c|),\ t=\log p\)。使用 §35 的 \(T=(a+b)/b\) 或 §39 的 \(x=a/b\)，分别简称为 \(T,X\) 两类。按 (H242) 或 (H272) 取**任意**关系子空间 \(E\)，\(1\le d=\dim E,\ m=p^d\)，在 \(X\) 类允许零标号。用 (H243) 或 (H272) 的全部地方，按局部次数分配权重，令 \(W_\eta=W_E(\eta)\) 为 \(\rho_v|_E=\eta\) 的总权，\(W=\sum_\eta W_\eta\)，故 \(h-5t\le W\le h+\log2\)。有
\[
 \boxed{\quad
  \sum_{\eta\in E^\vee}\left(\frac{W_\eta}{h}-\frac1m\right)^2
      \le C\,\frac{pt}{h},\qquad
 C=
 \begin{cases}
     4-2.5/t+d/p&T,\\
     2.2+d/p&X .
 \end{cases}
 \quad}                                                            \tag{H289}
\]
\(T\) 类在 \(d=1\) 时还可取 \(C=4-2.5/t\)。下面允许在不同相位指定不同的展开长度。行列式中扣掉全部入选列的次数，这样行的费用只含各长度相对其均值的平方偏差。

### 41.1 同时指定不同长度的展开

写 \(x_0=T\) 或 \(x\)。在 \(T\) 类取 \(f_i(X')=1-X'/\lambda_i,\ i\in\mathbf F_p^\times,\ u=p\lambda^2\)，在 \(X\) 类取 \(f_i(X')=1+\zeta^i X',\ i\in\mathbf F_p,\ u=p\lambda\)，其中 \(\lambda=1-\zeta\)。置 \(Z_0=x_0/u\)。对 \(e\in E\) 各坐标取 \(0,\ldots,p-1\) 的代表，置
\[
 B_e(Z)=\prod_i f_i(uZ)^{e_i/p},\qquad
 b_e=\sum_i e_i/p,\quad
 V_{e,j}(Z)=Z^j B_e(Z)\quad(0\le j\le D-\lceil b_e\rceil).
\]
取常数一支。给每个 \(\eta\) 任意非负整数 \(k_\eta\)，令 \(L=\sum k_\eta\ge1\)。若 \(D\ge p-1,\ L\le m(D-p+2)\)，则下面 \(L\) 行在 \(K\) 上线性独立
\[
 R_{\eta,k}=\big(\zeta^{\eta(e)}[Z^k] V_{e,j}\big)_{e,j},
                \qquad 0\le k<k_\eta .                              \tag{H290}
\]

**证明。** 假设存在行关系，其系数记为 \(a_{\eta,k}\)。编码成负次 Laurent 多项式
\[
 A_\eta=\sum_{k<k_\eta}a_{\eta,k} Z^{-1-k},\quad
 A_e'=\sum_\eta\zeta^{\eta(e)}A_\eta,\quad
 P_e=[A_e' B_e]_{<0}.
\]
每列的关系使 \(P_e\) 中的 \(Z^{-1},\ldots,Z^{-1-D+\lceil b_e\rceil}\) 系数全零。在次数 \(m\) 的 Kummer 函数域中考虑 \(Y=\sum_e P_e/B_e\)。各 \(f_i\) 的单零点互异，故幂类有预期的独立性，\(1/B_e\) 属于两两不同的特征线。若有非零 \(A_\eta\)，由 Fourier 反演有非零 \(A'_e\)，乘常数一支保留最低次数，故 \(Y\ne0\)。

在零处的各个分支，\(P_e/B_e\) 的原分支主部是 \(A'_e\)。把分支换为 \(B_e\mapsto\zeta^{\eta(e)}B_e\) 后，\(Y\) 的主部恰为 \(m A_\eta\)。因而范数在零处的极阶至多为 \(L\)。在每个 \(f_i\) 的零点，每项的极阶按底域计至多 \((p-1)/p\)，其余有限非零点没有极。故范数全部有限极阶之和至多 \(L+m(p-1)\)。而在无穷远每个非零项的零阶按底域计至少为 \(D-\lceil b_e\rceil+2+b_e>D+1\)。范数的零阶严格大于 \(m(D+1)\)，与 \(L\le m(D-p+2)\) 矛盾。这证明 (H290)。

### 41.2 各列次数在行列式中的抵消

以下取 \(D=\lceil L/m\rceil+p\)，定义
\[
 \begin{array}{c|ccc}
      & C_\sigma & \gamma & A\\ \hline
 T & p^2|\sigma\lambda|^2/4 &2t-1.3 &(20+d/2)t\\
 X & 3p|\sigma\lambda| &t+1.1 &(p+3)\log2+(d/2)t .
 \end{array}                                                         \tag{H291}
\]
每个 \(C_\sigma>1\)，\(\log C_\sigma\) 的嵌入平均至多为 \(\gamma\)，因为 \(\log|\sigma\lambda|\) 的平均为 \(t/(p-1)\)。用 \(P_e^*\) 表示与相位相配的实际根，其 \(p\) 次幂为 \(\prod f_i(x_0)^{e_i}\)。先取 \(U=(Z_0^j P_e^*)_{e,j}\)，再按各相位内部的次数递增加入使秩增长的 (H290) 行。至多跳过一行，保留一个非零的满行子式。则
\[
 \sum_\eta k_\eta W_\eta
 \le D h+W+(6D+2)t+\tfrac12\log(L+1)+L A+
          \frac{\gamma}{2}\sum_\eta(k_\eta-L/m)^2 .                 \tag{H292}
\]

逐处证明如下。初始行乘 \(p\,u^D b^D\) 后整，理由同 (H248)，这里用 \(j+b_e\le D\)。每个复嵌入下乘后最大元素至多 \(p^{3D+1}\exp(Dh)\)，由 \(|u|\le4p,\ |b x_0|\le2\exp h,\ |b f_i(x_0)|\le p\exp h\) 即得。其他行按 (H247) 之后及 (H273) 的整性估计都是整行。在 \(\rho_v|_E=\eta\) 的任一正权处，每个保留的 \(R_{\eta,k}\) 可同时减去
\[
              Z_0^{-k}\Big(U-\sum_{j<k} Z_0^j R_{\eta,j}\Big).
\]
这是与 (H218) 相同的逐行变换，使用变换前的行。跳过的行也在它以前的张成空间中。有限处因此每行收益一次当地权。唯一可能跳过的行至多损失 \(W\)。乘 \(U\) 的整数因子只用于估计原行，可在变换中用其倒数还原 \(U\)。

在复处，将列 \((e,j)\) 乘 \(C_\sigma^j\)，将每个保留的系数行乘 \(C_\sigma^{-k}\)。初始行额外花费至多 \(D\log C_\sigma\)。其他行在这样缩放后欧氏范数至多 \(e^A\)，若该处正权且标号相符，再乘 \(e^{-w}\)，其中 \(w\) 是按局部次数分配**前**的权。为核实这点，先对无单项式因子的 \(B_e\) 取系数界
\[
       |[Z^r]\sigma B_e|\le M_0\, C_0^r,\quad
       (M_0,C_0)=
       \begin{cases}
          (p^{16},\ p^2|\sigma\lambda|^2/5)&T,\\
          (2^p,\ 2p|\sigma\lambda|)&X .
       \end{cases}                                                  \tag{H293}
\]
在 \(T\) 类，\(\binom{e_i/p}{j}\) 的绝对值至多为一。按 \(\sigma\zeta^i\) 的最小绝对标号 \(s\) 分组，\( |u/\lambda_i|/C_0\) 经该嵌入后等于 \(5/(2p\sin(\pi s/p))\)。在 \(s=1\) 它小于 \(5/6\)，在 \(s\ge2\) 至多 \(5/(4s)\)。以几何级数取乘积，前一对给至多 \(36\)，其余用 \(-\log(1-y)\le y/(1-y)\) 给对数至多 \((20/3)\log p\)，足以得到 (H293)。在 \(X\) 类每个几何比为 \(1/2\)。

所以未作减法时各项至多 \(M_0(C_0/C_\sigma)^{k-j}\) 于 \(j\le k\)，其余为零。作减法时令 \(q_0=C_0|\sigma Z_0|\)，则 \(q_0\le1/2,\ C_\sigma|\sigma Z_0|\le3/4\)。当 \(j\le k\) 时再乘 \(q_0/(1-q_0)\le e^{-w}\)。当 \(j>k\) 时由尾和直接得到
\[
 \frac{M_0(C_\sigma|\sigma Z_0|)^{j-k}}{1-q_0}
          \le 2M_0 e^{-w}(3/4)^{j-k-1}.
\]
这里分别用了 \(e^{-w}=p^3|T|\) 或 \(4|x|\)。平方后按 \(j\) 求和，再计 \(m\) 组，范数至多 \(8 M_0\sqrt m\) 乘相应的节省因子，由 (H291) 足够。

最后恢复子式的缩放。保留列至少 \(L\) 个，每一次数 \(j\) 至多出现 \(m\) 次，故其和至少 \(L^2/(2m)-L/2\)，由依次填满最小次数即得。被选 \(k\) 的和至多 \(\sum k_\eta(k_\eta-1)/2\)，两者相减至多为 \(\frac12\sum(k_\eta-L/m)^2\)。将复处的 Hadamard 界与有限处合用，乘积公式给 (H292)。

### 41.3 选取各相位的长度

令 \(k_\eta=\lfloor W_\eta/\gamma\rfloor,\ L=\sum k_\eta\)。若 \(L=0\)，直接用 \(\sum W_\eta^2\le\gamma W\)。其余情形用恒等式
\[
\begin{split}
 2\gamma\sum k_\eta(W_\eta-W/m)-\gamma^2\sum(k_\eta-L/m)^2
   ={}&\sum(W_\eta-W/m)^2-\sum(W_\eta-\gamma k_\eta)^2\\
      &+(\gamma L-W)^2/m .
\end{split}                                                         \tag{H294}
\]
最后才从实际均值 \(W/m\) 换到 \(h/m\)，平方和增加 \((W-h)^2/m\)。取整误差的平方和至多 \(\gamma W\)。又 \(L\le W/\gamma,\ D\le p+1+L/m,\ m\ge p\)，由 (H234) 有 \(h>6p^2/(25t)\)。于是
\[
 D h-LW/m\le(p+1)h+5t L/m,\qquad
 (6D+2)t+5tL/m+\tfrac12\log(L+1)<h .
\]
将 (H292) 代入 (H294)，并用 \(W\le h+1,\ (W-h)^2/m\le25t^2/p\)，得到
\[
 \sum (W_\eta-h/m)^2
      \le \big(2\gamma(p+6)+2A\big)h .                             \tag{H295}
\]
其中把 \(2AW\) 换为 \(2Ah\) 所需的 \(2A\) 由 \(\gamma h\) 覆盖。除以 \(pth\)，在 \(T\) 类用 \(64/p<0.1/t\)，在 \(X\) 类用 \((2.2+2\log2)/t+20/p<0.2\)。这给 (H289)，且 \(T,\ d=1\) 时同样有 \(65/p<0.1/t\)。

<a id="both-square-classes-at-each-active-weight"></a>

## 42. 第二情形每条适用奇权都读到两个平方类

### 42.1 两种情形的高度常数

在 §34 的假设下可将 (H234) 改为
\[
 \boxed{\quad h>\frac{(\log2)^2p^2}{2t-1.7}\quad\text{（两种情形）},
       \qquad h>p^2(4t+1.6)\quad\text{（第二情形）}.\quad}            \tag{H296}
\]
事实上在 (H238) 的证明中，\(p-1\) 个共轭有共同的缩放 \(p\lambda\)，无须逐个嵌入取同一最坏值。因 \(2\sin(\pi/p)>6/p\)，每个嵌入下的第 \(n\) 行最大元素至多
\((p^2|\sigma\lambda|/6)^n\)。这里所有正指数之和 \(g/p<1\)，用 \(|\binom{x}{r}|\le (x)_r/r!\)（\((x)_r\) 为上升阶乘）及负二项卷积。只用了 \(n\le p-2\) 的整行，证明的有限处不变。于是令 \(D_0=2t-1.78\)，由 \(\log6-t/(p-1)>1.78\)，(H238) 变为
\[
       \log s\ge2(m-1)W-D_0m(m-1)-(m+1)t .                         \tag{H297}
\]
第二情形在 (H240) 的下界上增加 \(1.78(p-1)(p-2)\)，超过 \(p^2(4t+1.6)\)。两种情形的共同界取 \(P=p\log2,\ n=m-1=\lfloor P/D_0\rfloor\)，得 \(\log s\ge P^2/D_0-D_0-(3n+2)t\)。因 \(p\ge B\) 时 \(D_0+(3n+2)t<3p\)，而 \(0.08 P^2/(4t^2)>3p\)，即得 (H296)。

### 42.2 平方类的重数

使用 (H253) 的等变选择，令 \(k\) 为任一奇权，要求 \(b_k=(i^{-k})_{i\ne0}\) 属于所用类型的实际关系空间，在 \(X\) 类补零号位零。在一颗有理素数上方，\(\rho_v(b_k)\) 的 Legendre 符号与地方无关，因为 \(a^{k-1}\) 是平方。以下在**第二情形的整数点**取任意 \(\epsilon=\pm1\)，均有
\[
 \boxed{\begin{aligned}
 X:\quad&\sum_{\substack{\ell\mid R_a\\
          (\rho_v(b_k)/p)=\epsilon}}v_\ell(R_a)\log\ell>0.12h,\\
 T:\quad&\sum_{\substack{\ell\ {\rm in}\ {\rm(H209)}\\
          (\rho_v(b_k)/p)=\epsilon}}v_\ell(a+b)\log\ell>
                                                   0.05h/t .
 \end{aligned}}                                                      \tag{H298}
\]
括号内为 Legendre 符号。首式适用于全部六个有向排列，尤其包括 (H275) 中每个正则偶指标 \(r\) 对应的 \(k=1-r\)。次式适用于 (H208) 的非中央长边和 \(p\mid c\) 的中央边，后者仅计 (H204) 的素数。两类均可取 \(k=p-2\)。当 \((k-1,p-1)=2\) 时，遍历这些素数上方的地方，读数遍及 \(\mathbf F_p^\times\)，因为此时 (H253) 的乘子遍及所有非零平方。

**证明。** 在 (H289) 取一维子空间，记两个符号的总权为 \(W_+,W_-\)，用 \(W_0\) 记零读数的权。Legendre 符号在全域求和为零，故 Cauchy 不等式给
\[
       \frac{|W_+-W_-|}{h}\le\sqrt{(p-1)Cpt/h},
       \qquad W_0/h\le 1/p+\sqrt{Cpt/h}.
\]
在 \(X\) 类由 (H296) 第一项小于 \(0.746\)，第二项小于 \(1/p+1/\sqrt p\)。按 (H271)–(H274)，删去不在 \(R_a\) 上的权，损失至多 \(3h/p+\log2\)，得到首式。

在 \(T\) 类用 (H296) 得
\[
 \frac{|W_+-W_-|}{h}
     <\sqrt{\frac{4t-2.5}{4t+1.6}}<1-\frac{0.46}{t},
 \qquad W_0/h<1/p+1/\sqrt p .
\]
于是两符号各有超过 \(0.228 h/t\) 的权。删到 (H209) 时所损小于 \(0.17 h/t\)。对中央边由 (H203)–(H204)，损失至多 \(10h/\lfloor p^{1/3}\rfloor+2\log 2\)。用 \(\lfloor p^{1/3}\rfloor\ge p^{1/3}-1\)，在 \(B\) 处代入 \(t<21.49\) 后相对 \(h/t\) 的上界递减。对 (H208) 用 (H210) 证明中未取整的界，乘以 \(t\) 后仍递减，在 \(B\) 处小于 \(0.08\)，另计 \(t\log(4p)/h<0.001\)。这给次式。以上只强制每条奇权各自的符号，没有把不同权上选出的素数假设为同一颗。

<a id="joint-phases-and-the-weighted-product-blocks"></a>

## 43. 唯一标记的联合取值与乘积矩阵的加权秩

重新允许两种情形。用 (H289) 可直接处理指定多个读数的缺失。对任意 \(\mathcal A\subset E^\vee,\ N=|\mathcal A|\)，有
\[
 \left|\sum_{\eta\in\mathcal A}\frac{W_\eta}h-\frac Nm\right|
                   \le\sqrt{N Cpt/h}.                              \tag{H299}
\]
若 \(\mathcal A\) 小，保留 \(N\) 有益。若相反，亦可对补集应用并计入 \(|W-h|\)。下面有三项应用。

**每颗任取代表。** 在 (H276) 可把门槛 \(7p^3t\) 换为 \(2.4p^3t\)。事实上 \(X,\ d=1\) 时 (H299) 在单点的上界小于 \(1.96/p\)，而代表全落在同一超平面时，该权重除以 \(h\) 大于 \(1.99/p\)，如 (H276)。同理在 (H265) 上，若 \(h\ge6p^3t\)，则在任意总权超过 \(0.92h\) 的一组素数上各取一个 \(F\) 的代表，读数 \((x_{v,k})_{k\in\mathcal K}\) 仿射满秩。否则某一维方向的同一读数权重超过 \(0.92h/g\)，但 \((1+\sqrt{4/6})/p<0.92/g\)。这里用奇权的两共轭地方读数相同，并用 (H258) 中的非零比例。

**联合取值。** 在 §39.3 取 \(d\) 维 \(E_0\subseteq S\)，以 \(\rho_v({\bf1})=1\) 唯一定向，置
\[
     V_\eta=\sum_{\substack{\ell\mid R_a\\
          \phi_{v_\ell^*}|_{E_0}=\eta}}v_\ell(R_a)\log\ell .
\]
则
\[
 \begin{aligned}
 &h\ge13p^{2d+3}t,\quad\text{或 }\
      E_0\ \text{在 }\Delta\text{ 下稳定且 }h\ge13p^{2d+2}t\\
 &\hspace{25mm}\Longrightarrow\qquad
  \frac{p-1}{2p^{d+1}}h<V_\eta<\frac{3(p-1)}{2p^{d+1}}h
                  \qquad(\eta\in E_0^\vee).                         \tag{H300}
 \end{aligned}
\]
由 (H274)，对 \(E=E_0\oplus\langle{\bf1}\rangle\) 有 \(V_\eta=(p-1)W_{(\eta,1)}\)。单点用 (H299) 即得第一种门槛。若 \(E_0\) 稳定，则由等变性 \((\eta,1)\) 的轨道有 \(p-1\) 个不同成员，因为最后一栏受全部非零乘子作用。各成员的权相等。故其单项平方偏差至多为 \(3.2pt/((p-1)h)\)，用 \(3.2p/(13(p-1))<1/4\) 得第二种门槛。每种情形都给 \(R_a\) 至少 \(p^d\) 颗不同素数。这里只改善保证全部出现的门槛，若需 (H278) 更紧的上端仍查该式。

**逐个乘积块。** 在 (H269) 把次序互换的两列只计一次，令 \(c_b\) 为该块的无序列数。对任意整数 \(r\ge1\)，有
\[
 \boxed{\quad h\ge16p^{2r}t\quad\Longrightarrow\quad
 \operatorname{rank}_{\mathbf F_p} Z_b|_{\mathcal P}
        \ge\min(r,c_b)\quad\text{对每个偶 }b .\quad}                  \tag{H301}
\]
这里 \(\mathcal P\subseteq\mathcal L_0\) 是任意总权 \(>0.90h\) 的素数集合。实际上其上**任意至多 \(r\) 个不同的无序列**都独立。若有非零关系，则它是至多 \(2r\) 个不同相位坐标上的非零二次或更低次多项式。因合并了交换次序且常数坐标只有一处，单项式确实互异。非零常数不能是关系。把这 \(d\le2r\) 个非常数坐标对应的 \(b_k\) 取作 \(E\) 的基，(H258) 的非零因子只缩放变量。关系在每颗有关素数的全部地方都成立，因为同一块中的各列变换时乘相同的 \(a^b\)。多项式在 \(\mathbf F_p^d\) 的零点数至多 \(2p^{d-1}\)，按最后一个变量取首项并归纳即可。代入 (H299)，这些地方的总权除以 \(h\) 至多
\[
      2/p+\sqrt{10p^d t/h}\le2/p+\sqrt{10/16}<0.90 ,
\]
矛盾。若 \(c_b=0\)，结论直接成立。

更精确地，按 \(W_\ell\) 递减排列 \(\mathcal L_0\)，将第 \(i\) 颗的权记为 \(w_i\)。在 (H301) 的高度假设下，置
\[
   I_j=\min\left\{i:\sum_{a=1}^i w_a>
                 h\big(2/p+\sqrt{10p^{2j}t/h}\big)\right\}.
\]
对 \(1\le j\le r\)，由 (H266) 及上述常数知 \(I_j\) 存在。每个非空块均有
\[
      M_b\ \ge\ w_1+\sum_{j=2}^{\min(r,c_b)}w_{I_j}.                \tag{H302}
\]
事实上首行非零由 (H268) 的全字符出现保证。对第二项，只要前缀达到 \(I_j\)，上述零点权上界便排除该前缀上至多 \(j\) 个不同列间的关系。按权贪心选基时第 \(j\) 次增秩因此至迟在 \(I_j\)。这里下界中的重复权只表示多个已选行分别不轻于同一阈值。若有理素数很多且每颗权小，下界仍可低于 (H270) 的阈值，故尚未排除所有实际分布。

[精确复核程序](verify_phase_fibre_bounds.py)在两种变量和一、二维关系空间中直接展开，比较 \(336\) 个 (H290) 矩阵的 \(9148\) 行，其中 \(288\) 个矩阵各分支的展开长度不全相等。另核对 (H294) 的 \(2560\) 个权重表以及 (H296)、(H298) 的常数余量。
