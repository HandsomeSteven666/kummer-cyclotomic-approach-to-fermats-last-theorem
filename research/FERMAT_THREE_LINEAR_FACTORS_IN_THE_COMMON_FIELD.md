# 共同根式域中三条原线性因子的范数类

设 \(a^p+b^p+c^p=0\) 是第二情形的本原非零整数解，\(p\ge11,\ H=v_p(c)\ge3\)。取 \(t\ge1,\ j\ge t+2,\ N=p^{t+1}\)。以 \(\xi=\xi_j,\ \eta=\xi^p,\ \zeta=\xi^{p^{j-1}},\ F=\mathbf Q(\eta)\) 表示相容的单位根和分圆域。令 \(\alpha^p=\eta-1,\ \delta=\alpha/\xi\)，取
\[
 L=F(\alpha,\xi),\qquad B_a=F(\alpha),\quad B_b=F(\delta),\quad B_0=F(\xi),
\]
\[
 x_a=a\alpha-c,\qquad x_b=b\delta+c,\qquad x_0=a\xi+b .
\]
\(L/F\) 的群为 \(C_p^2\)，在 \(p\) 全分歧。对 \(s=a,b\)，以 \(\sigma\) 乘本侧根 \(\alpha\) 或 \(\delta\) 以 \(\zeta\)，令 \(w_a=1+\alpha,\ w_b=1-\delta\)。设
\[
 n(S)=\sum_{u,v=1}^{p-1}c_uc_{v,t}(S^{uv}-S^{-uv}),\qquad V_s=w_s^{n(\sigma)},\qquad T_s=L(\sqrt[N]{V_s}).
\]
其中 \(c_u,c_{v,t}\) 是原权一投影模 \(p^2,p^t\) 的整数代表，故 \(\sum uc_u=\sum vc_{v,t}=1\bmod p\)。由前稿，\(V_s\) 为全局单位，且 \(N_{B_s/F}V_s=1\)。[各侧原单位和野符号](FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md#6-三个线性范数对这些单位各给出什么关系) · [共同域在 \(p\) 的次数与分歧](FERMAT_LINEAR_NORMS_AFTER_ADJOINING_THE_ORIGINAL_ROOT.md#2-同时保留低层的全部单位根式)

## 1. 用原线性因子表示三个范数类的准确阶

置 \(C_j=\Phi_{p^j}(a,-b)/p,\ m_\ell=v_\ell C_j\)。在每个 \(\ell\mid C_j\) 以 \(\bar\xi=-b/a\) 标记素处，\(\bar\zeta=\bar\xi^{p^{j-1}}\)。这些素数均在 \(pabc\) 外且 \(\ell\equiv1\bmod p^j\)。写 \([y]_{\ell,N}\) 为 \(y\) 在 \(\mathbf F_\ell^\times/\mathbf F_\ell^{\times N}\) 的类。以 \(s=a,b\) 的原权一根 \(h_{s,t}\in\mathbf Q(\zeta)\) 定义两个非负整数
\[
 \begin{aligned}
 p^{f_s}&=\max_{\ell\mid C_j}\ \operatorname{ord}[\bar h_{s,t}^{\,p m_\ell}]_{\ell,N},\\
 p^{e_s}&=\max_{\ell\mid C_j,\ z\in\mathbf F_p}
           \operatorname{ord}\left[
             \left(\frac{s+\bar\zeta^{\,z}c}{s+c}\right)^{m_\ell}
           \right]_{\ell,N}.
 \end{aligned}                                                        \tag{1}
\]
各分母均为单位，因为 \(1+(c/s)^p=-(s'/s)^p\) 于剩余域中非零，\(s'\) 为另一侧。记 \(d_+=\max(d,0)\)。

**定理。** 在 \(L^\times/N_{T_s/L}(T_s^\times)\) 中，按 \(x_s,x_{s'},x_0\) 顺序取生成元，所得子群为内直和
\[
                 C_{p^{f_s}}\ \oplus\ C_{p^{e_s}}\ \oplus\ C_{p^{e_s}},
       \qquad           e_s\ge f_s\ge(t-H+2)_+.                       \tag{2}
\]
同一内直和已经出现在 \(\ell\mid C_j\) 的各当地范数商之积中。特别在第一层 \(t=H-1\)，共同域上三条因子在 \(p\) 都是两座各自循环域 \(T_s\) 的当地范数，但从三个原因子生成的模 \(p\) 方向中，每个非平凡组合都有一颗 \(C_j\) 上素阻止其成为全局范数。这里是指指数向量至少有一个坐标为 \(p\) 进单位。

**野处投影。** 若 \(i\in\{a,b,0\}\setminus\{s\}\)，则 \(B_i,B_s\) 为两条不同的次数 \(p\) 子域。对 Milnor 符号连续应用两次投影公式有
\[
 \operatorname{Cor}_{L/F}\{x_i,V_s\}
 =\{N_{B_i/F}x_i,N_{B_s/F}V_s\}=0.                                  \tag{3}
\]
第一步沿 \(L/B_s\) 取 \(x_i\) 的范数，此范数正是 \(N_{B_i/F}x_i\)。因 \(p\) 上素唯一，当地 Brauer 不变量与转移相容，故 \((x_i,V_s)_{L_p,N}=1\)。在对角线上，前稿的 \(B_{s,p}\) 不变量以 \(N\) 为分母、分子为 \(p\alpha_s\)；到 \(L_p\) 的限制把分子乘以 \(p\)。由 \(v_p(\alpha_s)=H-2\)，其在 \(L_p\) 的阶为 \(p^{(t-H+1)_+}\)。[原侧野符号与其深度](FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md#6-三个线性范数对这些单位各给出什么关系)

**标记素上的三条直线。** 令 \(D=a^p\eta+b^p\)。三条线性因子向 \(F\) 的范数为 \(D,-D/\eta,D\)，依次对应 \(a,b,0\)。\(p\) 外，它们只在每颗 \(\ell\mid C_j\) 的唯一一颗 \(F\) 素 \(Q=(\ell,\eta-(-b/a)^p)\) 上方可能有正赋值，且 \(v_Q(D)=m_\ell\)。在 \(Q\) 上 \(\xi,\alpha\) 的两个方程都完全分裂，有 \(p^2\) 颗 \(L\) 素，用 \((r,v)\in\mathbf F_p^2\) 写作
\[
 \bar\alpha=(c/a)\bar\zeta^r,\qquad \bar\xi=(-b/a)\bar\zeta^v,\qquad
 \bar\delta=(-c/b)\bar\zeta^{r-v}.                                    \tag{4}
\]
在这张表上，\(v(x_a),v(x_b),v(x_0)\) 分别于 \(r=0,\ r-v=0,\ v=0\) 上为 \(m_\ell\)，各自的其余处为零。确切重数来自各条子域上唯一零分支及其范数，全分裂底变换保持赋值。这三条直线两两只交于 \((0,0)\)。[原标记及重数](FERMAT_LINEAR_NORMS_AFTER_ADJOINING_THE_ORIGINAL_ROOT.md#1-逐层的范数商)

对列 \(s=a\) 取 \(z=r\)，对列 \(s=b\) 取 \(z=r-v\)。写
\[
 F_{s,\ell}(z)=1+(c/s)\bar\zeta^z,\qquad
 A_{s,\ell}(z)=\prod_{u,v=1}^{p-1}
       \left(\frac{F_{s,\ell}(z+uv)}{F_{s,\ell}(z-uv)}\right)^{c_uc_{v,t}} .
\]
\(V_s\) 在该点的剩余就是 \(A_{s,\ell}(z)\)。原主根的标记同余给 \(A_{s,\ell}(0)=\bar h_{s,t}^p\)。每个轨道满足 \(\prod_{z}A_{s,\ell}(z)=1\)，故去掉 \(z=0\) 不改变所有 \([A_{s,\ell}(z)^{m_\ell}]_{\ell,N}\) 所生成的子群。两个交叉直线各经过 \(z\) 的全部取值一次。本侧直线全取 \(z=0\)，去掉共同点还剩 \(p-1\) 颗相同读数的素。在这些素上 \(T_s/L\) 不分歧，一条直线上的局部符号，按统一的 Frobenius 约定，正是 \([A_{s,\ell}(z)^{m_\ell}]_{\ell,N}\) 的字符值。其阶等于这个剩余类的阶。

**消去单位投影。** 在 \(R=(\mathbf Z/N)[C_p]\) 中以 \(S\) 移动 \(z\)。把 \(n\) 在整数 Laurent 多项式环分解为 \((S-1)Q(S)\)。有
\[
 Q(1)=2\sum_{u,v}uv\,c_uc_{v,t}=2\bmod p .
\]
因 \(R/pR=\mathbf F_p[S]/(S-1)^p\)，\(Q\) 模 \(p\) 可逆；再由 \(pR\) 幂零，\(Q\) 在 \(R\) 中可逆。于是 \(n\) 和 \(S-1\) 作用于向量 \(\big([F_{s,\ell}(z)^{m_\ell}]_{\ell,N}\big)_z\) 后，其各坐标所生成的子群相同，因任一结果可由另一个的平移整数线性组合取得。全部相邻比值和全部相对 \(z=0\) 的比值也生成同一子群，证明其指数恰为 (1) 的 \(e_s\)。这一论证逐颗 \(\ell\) 保留原重数。

各条直线去掉交点后的独占素，已经分别检测 \(x_s,x_{s'},x_0\) 的最大阶 \(p^{f_s},p^{e_s},p^{e_s}\)。故由这些素得到三个循环直和。加回共同点不会增加任一生成元的阶。原标记互反给
\[
    \sum_{\ell\mid C_j} m_\ell\,\psi_{\ell,t}(\bar h_{s,t})
                         =-\alpha_s\bmod p^t .
\]
取同一标记上的相容字符，有 \(\psi_{\ell,t+1}(\bar h_{s,t}^p)=p\psi_{\ell,t}(\bar h_{s,t})\)。故 \(f_s\ge(t-H+2)_+\)，且由全轨道包含 \(z=0\) 有 \(e_s\ge f_s\)。这已经覆盖野处对角符号的阶。\(pC_j\) 外各元均为当地范数，因为单位根式在这些素不分歧且 \(x_i\) 均为单位。循环扩张的 Hasse 范数定理遂给 (2)。[中央测试行的精确列和](FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md#3-在每个整数自己的最高层计算)

## 2. 两项和为一的同域恒等式

在 \(L\) 中有
\[
       a\xi x_b=b x_a+c x_0,\qquad
       U=-\frac{b x_a}{c x_0},\qquad W=\frac{a\xi x_b}{c x_0},\qquad U+W=1 .
                                                                         \tag{5}
\]
共同点 \((0,0)\) 上的两个商都有明确剩余
\[
                         \bar U=-(b/c)^p,\qquad \bar W=-(a/c)^p .
\]
事实上 \(D=(a\alpha)^p-c^p=(a\xi)^p+b^p\)，且 \(-D/\eta=(b\delta)^p+c^p\)。将三式分别除以 \(x_a,x_0,x_b\)，其剩余依次为 \(pc^{p-1},pb^{p-1},pc^{p-1}\)。代入 (5) 便给出上述两值。故共同点保留了原整数经除以 \(c^p\) 的加法关系。另两条侧臂的非共点分别给 \(U=0,W=1\) 与 \(U=1,W=0\) 的剩余，中央臂的非共点则有 \(U,W\) 同阶极点。

于是 \(\{U,W\}=0\) 于 \(K_2^M(L)\)。对任一侧 \(s\)，在 \(\ell\mid C_j\) 上方的当地范数商之积中，这两个元素仍生成 \(C_{p^{e_s}}\oplus C_{p^{e_s}}\)。事实上 \(a,b,c,\xi\) 在这些素上全是单位，各处扩张不分歧。\(U^uW^v\) 在原三条直线上的指数为 \(u,v,-u-v\)。当 \(s=a\) 时，两条交叉臂读出 \(v,-u-v\)；当 \(s=b\) 时读出 \(u,-u-v\)。两次变换行列式均为单位，所以这些地方上确切的阶为
\[
                  p^{(e_s-\min(v_pu,v_pv))_+},\qquad v_p(0)=+\infty. \tag{6}
\]
若两指数皆零，阶取一。该结论一直容许把任一单项式乘以在全部 \(C_j\) 上素为单位的元素。

令 \(Z=L(\sqrt[N]{U},\sqrt[N]{W})\)。在 \(Z/L\) 的**每个循环子扩张**，所有 \(U^uW^v\) 均是全局范数。事实上每个此类子扩张可由一个 \(U^iW^k\) 的 \(N\) 次根生成。双线性、(5) 及奇阶符号的交错性说明 \((U^uW^v,U^iW^k)_{v,N}\) 在每处为一，再用循环 Hasse 范数定理。在单个 \(L(\theta),\theta^N=U\) 内，\(W\) 的原像还可直接写出。将 \(\mu_N\) 按 \(\operatorname{Gal}(L(\theta)/L)\) 作用于 \(\theta\) 所给的子群取陪集代表 \(\lambda\)，便有 \(W=N_{L(\theta)/L}\big(\prod_\lambda(1-\lambda\theta)\big)\)。

这个由原整数实际给出的范数族与目标单位塔的交有一致上界
\[
       [T_s:T_s\cap Z]\ge p^{e_s},\qquad
       [T_s\cap Z:L]\le p^{t+1-e_s}\le p^{H-1}.                     \tag{7}
\]
根据 (6)，可选一颗 \(C_j\) 上素，使 \(U\) 的 Artin 元在 \(T_s/L\) 中有阶 \(p^{e_s}\)。同一处 \(U\) 对 \(U,W\) 的符号均为一，故它在 \(Z\) 上作用平凡。把这个当地 Artin 元限制到 \(T_s Z/L\)，得到 (7)。当 \(t\ge H-1\) 时，(7) 排除了 \(T_s\subset Z\)。若要用 (5) 作反证，仍需原整数把某个高层单位根式与已给范数原像联系起来。

**整座合成域的范数。** 置 \(r=(2(t+1)-j)_+\)，则 \(U^{p^r},W^{p^r}\) 同时是 \(Z/L\) 的元素范数。特别在 \(j\ge2t+2\) 时，\(U,W\) 都有从整座 \(Z\) 出发的全局范数原像。令 \(y^N=U,\ B=L(y)\)。在 \(K_2^M(B)/N\) 内对 \(1-y^N\) 分解并逐项用 Steinberg 关系得
\[
       \{y,W\}=\sum_{\lambda\in\mu_N}\{y,1-\lambda y\}
              =-\sum_{\lambda\in\mu_N}\{\lambda,1-\lambda y\}.
\]
因为 \(\mu_{p^j}\subset L\)，每个 \(\lambda^{p^r}\) 都是 \(L\) 中的 \(N\) 次幂。故 \(\{y^{p^r},W\}=0\bmod N\)。\(Z/B=B(\sqrt[N]{W})/B\) 循环，故 \(y^{p^r}\) 是这一层的全局范数。设 \(d=[B:L]\mid N\)，\(\operatorname{Gal}(B/L)\) 以 \(\mu_d\) 乘 \(y\)，且 \(d\) 为奇数，故 \(N_{B/L}y=y^d\)。对刚得的原像取 \(N/d\) 次幂并用范数传递性，得到 \(U^{p^r}\in N_{Z/L}(Z^\times)\)。交换 \(U,W\) 得另一结论。证明只在上层循环扩张调用局部到全局。这使 (7) 同时适用于两条原坐标确已从整座合成域取得范数的塔层。

## 3. 原线性因子彼此的交叉野符号

把单位列也换成原线性因子，则共同域唯一的 \(p\) 上素可以检测任意高阶。设 \(J=j-1,\ h_0=v_p(a+b)=pH-1\)，令
\[
                   \kappa=v_p((ab)^{p-1}-1).
\]
这里 \(p\nmid ab\)，且 \(|ab|>1\)，否则原方程无非零整数 \(c\)。以 \(\langle x,y\rangle=(x,y)_{L_p,N}\) 记野符号，则
\[
 \langle x_a,x_0\rangle=1,\qquad
 \langle x_a,x_b\rangle=\langle x_0,x_b\rangle=(D,\eta)_{F_p,N}^{-1},
 \qquad
 \operatorname{ord}\langle x_a,x_b\rangle
   =p^{(t+1+J-v_p(C_j-1))_+}.                                         \tag{8}
\]
两次投影与 (3) 同理，把各比较化为 \(F_p\) 上的 \((D,D)\) 或 \((D,-D/\eta)\)。奇数阶下 \(-1\) 是 \(N\) 次幂且自配对平凡。再取 \(D\) 的范数到 \(\mathbf Q_p\)，得 \(\Phi_{p^J}(a^p,-b^p)=pC_j\)。\(\eta\) 的 \(N\) 次根有阶 \(p^{J+t+1}\)，故当地圆分互反给它的像是其 \(C_j^{-1}\) 次幂，这里统一取算术 Frobenius。其与原根之比的阶正是 (8)。[Milne，圆分扩张中当地互反的显式作用，第 I 章例 3.13 与第 VII 章例 8.2](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=230)

准确的稳定深度只与原坐标乘积 \(ab\) 有关。当 \(J+2h_0>\kappa\)，有
\[
              v_p(C_j-1)=J+\kappa,\qquad
              \operatorname{ord}\langle x_a,x_b\rangle=p^{(t+1-\kappa)_+}.  \tag{9}
\]
为证，置 \(d=(p-1)/2,\ u=(-b/a)^{p^J}\)，则 \(v_p(u-1)=J+h_0\)。直接对称化等比级数得
\[
          C_j=(-ab)^{d p^J}\,\frac{1}{p}\sum_{i=-d}^{d}u^i .
\]
因为 \((-ab)^d\equiv a^{p-1}=1\bmod p\)，且 \(v_p((-ab)^d-1)=\kappa\)，第一因子与一相差的赋值恰为 \(J+\kappa\)。这里用到 \(((-ab)^d)^2=(ab)^{p-1}\)。第二因子与一相差的赋值恰为 \(2(J+h_0)\)。事实上 \(u^i+u^{-i}-2=i^2(u-1)^2+O((u-1)^3)\)，而 \(\sum_{i=1}^d i^2=p(p^2-1)/24\) 的 \(p\) 赋值等于一。除以 \(p\) 后误差赋值严格大于 \(2(J+h_0)\)，因为 \(J+h_0>1\)。两主项赋值不等便得 (9)。若 \(J+2h_0<\kappa\)，同理有 \(v_p(C_j-1)=2(J+h_0)\)；两赋值相等时仍用 (8)。

于是对任何 \(t\ge\kappa\)，选择足够大的 \(j\)，\(x_a,x_0\) 都不是 \(L(\sqrt[N]{x_b})/L\) 在 \(p\) 的当地范数；\(x_a/x_0\) 在此处则始终是范数。这三条结论用的是原线性元素作根式，层数由可直接从 \(ab\) 计算的 \(\kappa\) 决定。

[逐点复算](verify_common_field_linear_norms.py)在 564 个网格点比较三个零集、两个单位的完整共轭轨道、原比值和各条直线上删去交点后的阶数，验证 4812 对指数的 (6) 及每一对的四组三元组合。对共同点在 36 组局部参数下提升后约分，得回 \(-(b/c)^p,-(a/c)^p\)。对上层 Steinberg 分解另在 416 个一次因子处核对驯符号及单位根的幂深度。计算取的是剩余域或当地的费马点；整体条件给出的下界来自标记互反。对 (8)、(9) 另用模 \(p\) 幂运算直接求二元分圆值并检查 128 组圆分自同构的阶，其中 8 组非平凡。
