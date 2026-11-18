# 不规则射线挠群、相邻层提取与实际 Jacobi 和证书

日期：2026-11-16。接续[根理想的深正则射线约束](ROOT_IDEALS_AND_DEEP_REGULAR_RAY_CONSTRAINTS.md)。本页保留不规则射线正合列的扩张关系，证明有限挠群可以从任意相邻两层提取，并在 p=67 的唯一非零普通奇分量上计算真实边界。结果约束合法全局状态，不以局部相容参数代替全局理想条件。没有新增指数覆盖，也没有完成全指数 FLT。

## 1. 不假定分裂的射线塔

设 p≥5、K=Q(ζ_p)、λ=1−ζ_p、n=p−1，ω 为 Teichmüller 特征。固定奇数 3≤t≤p−2，允许 t=p−k 来自不规则偶权重。令

\[
 A_t=e_t\operatorname{Cl}(K)_p,\qquad
 s_t(q)=t+(q-1)n+1,\qquad
 B_q=e_t\operatorname{Cl}_{\lambda^{s_t(q)}}(K)_p\quad(q\ge1).
\tag{1}
\]

前页的全局单位及局部对数论证不要求正则性：奇全局单位只贡献权重 1，故本分量没有单位商；局部格 U≅Z_p 首赋值为 t，乘 p 增深 n。于是有相容正合列

\[
 0\longrightarrow U/p^qU\longrightarrow B_q\longrightarrow A_t
 \longrightarrow0.
\tag{2}
\]

这里不把 B_q 写成两个端点的直积。取逆极限，并用各局部商的满射消去逆极限障碍，得到

\[
 0\longrightarrow U\longrightarrow M_t\longrightarrow A_t\longrightarrow0,
 \qquad B_q=M_t/p^qU,\qquad M_t\simeq\mathbb Z_p\oplus T_t.
\tag{3}
\]

T_t 为有限群。M_t 有限生成，是因为它是有限生成的 U 对有限 A_t 的扩张；秩为 1。U 与 T_t 相交为零。本页只使用本奇分量，无须援引 Leopoldt。射线群记加法，局部核采用“局部单位对应其主理想射线类”的符号约定。

## 2. 一个边界映射与相邻两层已经足够

**定理 1（精确持续部分）。** 令 δ_t:A_t[p]→U/pU 为首层边界：a 的提升 x∈M_t 满足 px∈U，置 δ_t(a)=px mod pU。则

\[
 T_t[p]\ \xrightarrow{\sim}\ \ker\delta_t\subset A_t[p],
 \qquad
 B_q[p]=\operatorname{im}(T_t[p])\oplus p^{q-1}U/p^qU.
\tag{4}
\]

特别地，对任意 q>s≥1，

\[
 \operatorname{im}\bigl(B_q[p]\longrightarrow B_s\bigr)
   =\operatorname{im}(T_t[p]),\qquad
 \operatorname{im}\bigl(B_q[p]\longrightarrow A_t\bigr)=\ker\delta_t.
\tag{5}
\]

证明。改变提升 x 只使 px 改变 pU，因此 δ_t 定义良好。δ_t(a)=0 恰表示 px=pu、u∈U；x−u∈M_t[p]=T_t[p]。因 U 无挠，这样的提升唯一，得到第一个同构。

更精确地，若 b∈B_q[p]，选 x∈M_t 提升它，写 px=p^qu、u∈U。则 x−p^{q−1}u∈T_t[p]。改变提升不改变这个有限挠元素。反向相加明显仍被 p 杀死；交集为零，因为若 τ∈T_t[p] 与 p^{q−1}u 模 p^qU 相等，则 τ∈U，因此 τ=0。得到直和分解 (4)。向 B_s 约化时 q>s 使 p^{q−1}U 落入 p^sU；T_t 则在每层都单射，因为它与 U 相交为零。证毕。

这是关于 **p 挠子群及其过渡映射** 的直和，不是关于整个 B_q 的分裂断言。特别是 T_t[p] 在 B_1 中的像已经等于 B_2[p]→B_1 的像；不需要知道 A_t 的阶、指数或初等因子。向普通类群投影时，可能方向从第一层起就是同一个 ker δ_t，任意加深模数都不会继续缩小它。

若 A_t 的 p 秩为 r，则

\[
 \dim_{\mathbb F_p}T_t[p]=r-\operatorname{rank}\delta_t,
 \qquad\operatorname{rank}\delta_t\in\{0,1\}.
\tag{6}
\]

因此当 r≥2 时，单靠本条深同余链不可能消去全部普通类方向。r=1 时也必须实际判定 δ_t，不能用群阶代替扩张关系。核验程序以关系 p^{s_i}x_i=a_i u 的整数表示，同时检查分裂、非分裂和多初等因子情形。

## 3. 合法费马根理想的持续障碍

沿用前页合法状态的根理想 I_i、C_i=I_i/\bar I_i，满足

\[
 C_i^p=(Q_i),\qquad Q_i\equiv1\pmod{\lambda^L},
 \qquad L=(2M-1)p,\quad M\ge2.
\tag{7}
\]

令 q=max(0,ceil((L−t)/n))。因 L≥3p，有 q≥3；第 t 个模 λ^L 射线群即 B_q。因 t 奇，C_i 的本分量为 2[I_i]_t，2 在 Z_p 中可逆，因此 [I_i]_t∈B_q[p]。由定理 1，其在 B_s 中的像对每个 1≤s<q 都属于 T_t[p]；其普通类属于 ker δ_t。

若 T_t=0，则比正则情形还多利用了普通类群的长度：写 |A_t|=p^m，M_t=Z_pe、U=p^mZ_pe，故

\[
 B_q\simeq\mathbb Z/p^{q+m}\mathbb Z,\qquad
 [I_i]_t\in p^{q+m-1}B_q.
\tag{8}
\]

全部阶≤p^{q+m−1} 的本分量字符消失，普通类分量也为零。若 T_t 非零，深同余留下的正是该有限 p 挠方向，不能宣布根理想因此主化。这个论证逐个约束根理想的完整射线类，不把其素因子的 Artin 值逐一置零。

## 4. 持续障碍为何不能免费消去

这里的挠群属于经典 p 分歧理论；[Gras，2019 修订稿，第 3 节](https://arxiv.org/pdf/1808.03443)讨论其与实类群的反射关系。本页不将该结构或 Jacobi 和方法宣称为新理论。

本设置可以直接看见对应关系。a∈ker δ_t 时，取理想代表 C、C^p=(α)，在 K×/K×p 中投影到权重 t。该权重的全局单位商为零，所以 α 的根式类由 a 唯一确定。δ_t=0 表示其局部对数属于 pU；t≠0,1 又去掉了剩余单位及 μ_p，因此 α 在 p 处是局部 p 次幂。在其余素处，C^p=(α) 使 Kummer 扩张不分歧。故根式给出全局不分歧扩张。

反之，不分歧扩张中的 λ 的 Frobenius 为零，因为 λ 是主理想，所以该处完全分裂。对应 Kummer 根式在 p 处为局部 p 次幂，给出上述核中的类。Kummer 配对中的单位根权重为 1，因而对偶类群权重是 1−t。这给出完美配对

\[
 \ker\delta_t\ \times\ A_{1-t}/pA_{1-t}\longrightarrow\mu_p,
 \qquad
 \dim T_t[p]=\dim A_{1-t}/pA_{1-t}.
\tag{9}
\]

下标模 p−1。于是对所有这些奇 t 宣布 T_t=0，就同时要求对应全部非平凡实分量为零。这正是不能暗中加入的 Kummer–Vandiver 型输入；本页没有证明其对所有 p 成立，也没有把它当成 FLT 的必要条件。所需费马根理想也许只能占据 T_t[p] 的更小部分，仍须额外利用因子之间的耦合。

## 5. 指数 67：直接计算不规则边界

此处不给有利的扩张类型作假设，而是给全局代数数和理想的实际证书。

**普通类群输入。** 旧[二十二维迹格证书](PRIMITIVE_IDEAL_PROJECTION_AND_SATURATED_DETECTION.md)证明 29 上每个共轭素理想在 A_9 中非零，最小正交长度比为 201/154>1。普通类的唯一不规则偶权重为 58，对应 t=9。用原始根 g=2、h=33、P(Z)=Σ_{j=0}^{32}(2(2^j mod 67)−67)Z^j，重新计算完整相对类数

\[
 h^-(\mathbb Q(\zeta_{67}))
  =\frac{|\operatorname{Res}(Z^{33}+1,P(Z))|}{134^{32}}
  =853513=67\cdot12739,
 \qquad A_9\simeq C_{67}.
\tag{10}
\]

这个整数并非 67；只是其 67 部分恰为 67。结式公式由普通相对类数公式、配对 a 与 p−a 直接得到。所用标准类数公式可核对 [Agoh，2012，式 (1.2)](https://mathsapplication.com/wp-content/uploads/2023/07/10.13164-ma-2012-01.pdf)。不需要逐字符主猜想来计算本例阶数。

**实际 Jacobi 和。** 在 k=F_{29³} 中取旧证书相同的 67 次单位根 ξ；定义 χ(x)=ζ_{67}^{log_ξ(x^{364})}，并置

\[
 J=\sum_{x\in k\setminus\{0,1\}}\chi(x(1-x))\in K.
\tag{11}
\]

枚举 24387 个非特殊元素给 J=Σ_{i=0}^{66}c_iζ^i，完整 67 个整数 c_i 存入 JSON。逐项恒等式 c_{29i}=c_i 使 J 属于次数 22 的固定域 E=K^{\langle29\rangle}。程序在 Z[Z]/Φ_67(Z) 中直接乘法验证 J\bar J=29³，故其整数理想只支撑在 29 上，无须引用 Stickelberger 分解公式。

令 η_j=Σ_{h∈{1,29,37}}ζ^{2^jh}，则 J=Σ_j(c_{2^j}−c_0)η_j。取旧 q_0 的整提升评价，并在所有 q_r=σ_2^r q_0 处计算模 29⁴ 的值。实际赋值为

```
(2,0,3,2,2,2,2,2,0,1,1,1,3,0,1,1,1,1,1,3,2,2).
```

每个值均小于 4，且 e_r+e_{r+11}=3、Σe_r=33。这与 J\bar J=29³ 一起给完整理想分解 (J)=∏q_r^{e_r}，不是只有模素数的零值测试。程序另重放 484 个整周期乘法恒等式及全部对应评价同余；q_r 随后延拓到 K，记号不变。

**真实理想 p 次根。** 置 w=1342=ω(2) mod 4489。对 r=0,…,10 取 d_r 为 w^{−9r} 的中心整数代表，令 d_{r+11}=−d_r；置 D=Σ_{r=0}^{21}d_rσ_2^r、Γ=J^D。D 反共轭且增广为零，在 E 的奇字符上模 67² 等于 22e_9。定义

\[
 b_j=\frac1{67}\sum_{r=0}^{21}d_r e_{j-r},\qquad
 C=\prod_{j=0}^{21}q_j^{b_j},\qquad C^{67}=(\Gamma).
\tag{12}
\]

所有 b_j 均为整数，b_{j+11}=−b_j。这是实际分式理想及全局主理想等式。用非零 [q_0] 作为 A_9 的基，σ_2 的作用为 2^9 mod 67，得到

\[
 [C]=\left(\sum_j b_j2^{9j}\right)[q_0]=49[q_0]\ne0.
\tag{13}
\]

**局部边界。** 以 ζ=1−λ 展开到 λ^10。J_r=σ_2^rJ 满足 J_r≡−1 mod λ²：常数来自 29³−2≡−1 mod 67；线性项为零也由程序逐个检查。更直接地，∏_{x≠0,1}x(1−x)=1 保证其字符指数和为零。因此 log(−J_r) 可在 U_2 中安全截断。项 k 的 λ 赋值至少 2k−66v_67(k)，所有 k≥10 均≥10：若 v=0 明显；若 v≥1，则 2·67^v−66v≥68 且随 v 增长。这排除了在 U_1 错误截断造成的伪边界。

因为 Σd_r=0，常数符号相消，计算得

\[
 \log\Gamma=\sum_r d_r\log(-J_r)
      \equiv24\lambda^9\pmod{\lambda^{10}},\qquad
 \Gamma\equiv1+24\lambda^9\pmod{\lambda^{10}}.
\tag{14}
\]

前一个式子用截断对数相加，后一个用含负指数的独立乘法计算，两者一致。λ^9 的首系数即本地 U_9/pU_9 的坐标：其他权重被投影消去，p 的局部赋值为 66，无法在此深度造成混淆。由 (12)，δ_9([C])=24；再由 (13)，

\[
 \delta_9([q_0])=24\cdot49^{-1}=21\pmod{67}.
\tag{15}
\]

因此 δ_9:C_67→F_67 是同构，T_9[p]=0，进而 T_9=0。结合 (8)，得到该真实不规则射线塔的完整结构

\[
 B_{q,9}\simeq C_{67^{q+1}}\quad(q\ge1),\qquad
 [I_i]_9\in67^q B_{q,9}.
\tag{16}
\]

在旧合法状态 M=2 时 L=201、q=ceil((201−9)/66)=3；群为 C_{67⁴}，根理想被全部阶≤67³ 的本分量字符消去，普通权重 9 类为零。原始整数第二情形 M≥33 时 q≥66，所以本不规则分量至少消去阶≤67^66 的字符。这比前页正则分量的统一下限 67^64 更深，但 67 已在旧覆盖内，不计作新增指数。

## 6. 核验、文献边界与下一问题

运行：

```text
python research/verify_irregular_ray_stabilization.py
```

输出 [irregular_ray_stabilization_checks.json](irregular_ray_stabilization_checks.json)。本轮通过 102 个整数表示模型、45372 个 p 挠过渡点检查、13 个相对类数计算、484 个整周期乘法恒等式，以及全部 22 个实际素理想评价及两个独立局部计算。证书保存完整 Jacobi 系数、素理想赋值、整数算子和根理想指数。对非主理想的认定明确复用先前全局迹格证书，未用浮点类群计算代替证明。

本轮也检索到题为 *The local structure of refined class groups in cyclotomic Iwasawa theory* 的 2026 年 10 月预印本条目，检索标识为 arXiv:2610.17649；正文和官方摘要页本轮均未能取得，因此不把搜索摘要中的任何定理当作输入，不据此宣称新进展已解决本问题。2019 年文献明确表明，挠群、反射与 Gauss/Jacobi 和检测已有深厚先例；本轮交付的是可复核的结构推导及 67 的明确全局证书，未认证新的数学创新。

后续实质问题已收紧为：当真实 T_t[p] 非零时，合法费马各因子是否必须使其像进一步消失，或能否直接对它们建立严格下降。泛泛加深单个 Q_i 的同余不会完成此事，因为 (4)–(5) 精确说明持续部分不会改变。普遍 T_t=0 也未证明。高复杂度第一情形及全指数覆盖仍开放，完整 FLT 未完成。本轮仅保存本地，不提交、不上传。
