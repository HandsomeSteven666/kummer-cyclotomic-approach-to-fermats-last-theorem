# 第二情形余项根的相位恢复与一次素支撑

[逐分量范数关系](SECOND_CASE_REFLECTED_SECANT_COMPONENT_NORMS.md)把两块根理想的类和转移到 \(R_\theta\) 余项。这里证明，不同截线相位和不同截线根产生的余项多项式两两无公共根，并计算其判别式与两两结式的精确 \(p\) 进深度。于是三对余项都可用一个固定的有理整系数多项式筛分。其每个根还唯一确定原截线相位，在固定例外外迫使真实余项只由一次素理想承载。

## 1. 两位局部信息确定不同截线相位

取 \(p\ge5\)、\(n=p-1\)、\(K=\mathbb Q(\zeta_p)\)、\(\lambda=1-\zeta_p\)。记 \(g_i=g_{\zeta_p^i}\) 为[原截线多项式](SECOND_CASE_Z_SUPPORT_SECANT_FIELD.md#2-截线分裂域的结构)，\(1\le i<p\)。设 \(\mathcal T\) 为所有带相位的根 \((i,\theta)\)，其中 \(g_i(\theta)=0\)。在共同分裂域 \(E\) 上固定一个 \(p\) 上素处，赋值归一化为 \(v_\lambda(\lambda)=1\)。由截线的局部缩放，所有 \(g_i(\lambda U)/\lambda^n\) 约化为 \(U^n-2\)，每相位恰有一根对应其每个简单剩余根 \(\bar u\)。其中 \(\bar u^n=2\)，\(\theta/\lambda\bmod\lambda=\bar u\)。

展开 \(g_i\) 的低次项：
\[
 g_i(T)=T^n+\sum_{k=1}^{p-1}\binom pk\bigl(1+(-\zeta_p^i)^{p-k}\bigr)T^{k-1}.
\]
当 \(T=\theta\) 时，\(k=2\) 的系数中 \(1-\zeta_p^{-2i}\) 含 \(\lambda\)，而所有 \(k\ge3\) 的项均含 \(p\theta^2\)。因此
\[
          \theta^n+p(2+i\lambda)\equiv0\pmod{\lambda^{n+2}}.       \tag{1}
\]
若两个带相位的根有不同的剩余 \(\theta/\lambda\bmod\lambda\)，它们之差的 \(\lambda\) 赋值恰为 1。若剩余相同且相位为 \(i,i'\)，两式 (1) 相减，使用 \(p/\lambda^n\equiv-1\bmod\lambda\) 和 \(\bar u^n=2\)，得到
\[
           \frac{\theta'-\theta}{\lambda^2}
                   \equiv-\frac{i'-i}{2}\bar u\pmod{\lambda}.
\]
所以相位不同且剩余相同的两根之差恰有赋值 2。相位与剩余均相同时，由 Hensel 唯一性本来就是同一根。特别地，\(\mathcal T\) 的 \(n^2\) 个带相位根在特征零中全部不同。

立即可得，对 \(i\ne i'\)，有 \(n\) 对根之差在 \(\lambda^2\) 而不在 \(\lambda^3\)，其余 \(n(n-1)\) 对恰在 \(\lambda\) 层。因此 \(v_\lambda(\operatorname{Res}(g_i,g_{i'}))=n(n+1)=p(p-1)\)，可除去恰好 \(p^p\) 的有理因子，余下的结式在 \(p\) 上为单位。

## 2. 余项两两不交及精确判别式

沿用逐分量范数稿的 \(h=(p-1)/2\) 和 \(P_p\in\mathbb Z[W]\)，满足
\[
 T^p-(T+1)^p=-1+pP_p(T(T+1)),\qquad P_p(0)=0,\quad P_p'(0)=-1 .
\]
对带相位根定义
\[
 a_\theta=\theta(\theta+1),\qquad c_\theta=P_p(a_\theta),\qquad
 R_\theta(W)=\frac{P_p(W)-c_\theta}{W-a_\theta}.
\]
任意两个不同根的 \(a_\theta\) 之差和 \(c_\theta\) 之差的赋值均等于 \(\theta-\theta'\) 的赋值。前者用因子 \(1+\theta+\theta'\)，后者用 \(P_p'(0)\) 是单位。这也证明三组元素都各自两两不同。

对 \(a=a_\theta,b=a_{\theta'}\)、\(c=c_\theta,c'=c_{\theta'}\)，多项式 \(P_p(W)-c\) 与 \(P_p(W)-c'\) 的结式是 \(\pm(c-c')^h\)。剔除两个线性因子 \(W-a,W-b\)，由结式乘法性得
\[
       \operatorname{Res}(R_\theta,R_{\theta'})
                 =\pm(a-b)(c-c')^{h-2}.                          \tag{2}
\]
例如交叉项 \(R_{\theta'}(a),R_\theta(b)\) 均为 \((c-c')/(a-b)\)。所以不同余项之间无公共根，其结式的 \(\lambda\) 赋值是 \((h-1)v_\lambda(\theta-\theta')\)。

定义三个有理整系数多项式
\[
 \mathscr A_p(W)=\prod_{\mathcal T}(W-a_\theta),\qquad
 \mathscr C_p(V)=\prod_{\mathcal T}(V-c_\theta),\qquad
 \mathscr R_p(W)=\prod_{\mathcal T}R_\theta(W).
\]
整性来自各根整，系数有理来自所有相位在 Galois 下的稳定性。它们满足
\[
              \mathscr C_p(P_p(W))=\mathscr A_p(W)\mathscr R_p(W).
\]
前两个多项式的判别式均有
\[
     v_p(\operatorname{disc}\mathscr C_p)
         =v_p(\operatorname{disc}\mathscr A_p)=n(n-1)(n+2).
\]
这是因为 \(n^2\) 个根按第一位剩余分成 \(n\) 组，每组 \(n\) 个。同组的根差赋值为 2，异组为 1，判别式把所有无序根对的赋值加两次。

记 \(m\) 为 \(P_p\bmod p\) 与 \(P_p'\bmod p\) 的共同根数。由[余项导数](SECOND_CASE_REFLECTED_SECANT_COMPONENT_NORMS.md#5-余项在-p-上至多二次驯分歧)，\(P_p'\bmod p\) 的全部根都在 \(\mathbb F_p\) 且简单，故其特征零提升均在 \(\mathbb Q_p\)。对任何一个提升 \(b_*\)，\(P_p(b_*)\) 的 \(\lambda\) 赋值是 0 或至少 \(p-1\)，而 \(c_\theta\) 的赋值恰为 1。因此 \(P_p(b_*)-c_\theta\) 在相应剩余根也使 \(P_p\bmod p\) 为零时赋值为 1，其他时候为 0。用导数结式计算判别式，可得 \(v_\lambda(\operatorname{disc}(P_p-c_\theta))=m\)。剔除 \(W-a_\theta\) 不改变赋值，因为 \(R_\theta(a_\theta)=P_p'(a_\theta)\) 是 \(p\) 单位。再合并 (2) 的全部交叉结式，得到
\[
       v_p(\operatorname{disc}\mathscr R_p)
            =n\bigl(m+(h-1)(n-1)(n+2)\bigr).                     \tag{3}
\]
因此 \(\mathscr R_p\) 可分，且其判别式中精确的 \(p\) 部分只需 \(p\) 与有限域多项式 \(P_p\bmod p\) 两个输入即可计算。

## 3. 余项根唯一确定原相位

在 \(E/\mathbb Q\) 中，固定 \(\theta\) 的自同构必固定 \(\zeta_p^i\)，因为不同相位的根集不交。固定 \(a_\theta\) 或 \(c_\theta\) 的自同构同样固定 \(\theta\)，因为三个坐标在 \(\mathcal T\) 上都是单射。因此
\[
       \mathbb Q(\theta)=\mathbb Q(a_\theta)=\mathbb Q(c_\theta)\supset K.
\]
若 \(\beta\) 是 \(R_\theta\) 的一个根，则 \(P_p(\beta)=c_\theta\)。所以 \(\mathbb Q(\beta)\) 包含 \(\mathbb Q(\theta)\) 及原相位域 \(K\)。从任何余项根都可恢复其唯一的原截线根和相位。特别地，\(\mathscr R_p\) 没有有理根。

现在取原假想费马三元组的一个反射坐标对，令 \(w=YZ/(Y-Z)^2\) 为上一稿的公共参数。排除 \(\Sigma_p\) 与 \(\mathscr R_p\) 判别式的素因子。取 \(\ell\) 上一个属于该反射对的余项素理想。此处 \(w\) 是局部整数，因为上一稿已证明实际余项在这些素处避开 \(xyz\)，而 \(Y-Z\) 的素因子都整除其中一个原变量。向 \(\mathscr R_p\) 的分裂域取一个上方素，约化至多有一个 \(\beta\) 与 \(w\) 匹配。因 \(w\) 是有理数，算术 Frobenius 固定该约化根；判别式条件把约化根的固定提升为 \(\beta\) 本身的固定。又因 \(\mathbb Q(\beta)\supset\mathbb Q(\theta)\supset K\)，Frobenius 固定这两个子域。因此：

- \(\ell\) 在 \(K\) 中完全分裂，且 \(\ell\equiv1\bmod p\)。
- 所选 \(\mathfrak q\) 在 \(\mathbb Q(\theta)\) 与 \(\mathbb Q(\beta)\) 中的对应上方素均为一次素。
- 在该上方素处，\(w-\beta\) 的赋值就是原余项的完整重数，因为 \(R_\theta(w)\) 的其他根因子都是单位。取相对理想范数时重数保持。

这给出了将真实余项再放入其根域的一次素提升，并证明在同一个上方嵌入中，\(w\) 至多选中一个相位和一个余项根。一次性只对所选上方素成立。所用 Frobenius 与剩余域的关系见 [Milne，《Algebraic Number Theory》第 3 章](https://www.jmilne.org/math/CourseNotes/ANT.pdf)。

## 4. 每一线下标的绝对范数是一个有理最大公因子

在相位 \(\xi=\zeta_p^i\) 与线下标 \(j\) 上，取比值 \(\kappa=j/i\in\mathbb F_p\)。相位和线下标在 Galois 作用下同乘一个单位，故这个比值不变。令 \(v=X/(Y-Z)\) 为反射对共用的另一坐标，定义有理整系数多项式
\[
 \mathscr B_{p,\kappa}(V)=\prod_{(i,\theta)\in\mathcal T}
                    \bigl(V-\xi^{-\kappa}(\theta-\xi)\bigr).
\]
它是首一的，且因为 \((\theta-\xi)^p=-1+pc_\theta\)，有
\[
       \prod_{\kappa\in\mathbb F_p}\mathscr B_{p,\kappa}(V)
            =p^{n^2}\mathscr C_p\bigl((V^p+1)/p\bigr).           \tag{4}
\]
不同带相位根给出的 \(V\) 值互异，因为 \(V^p\) 决定 \(c_\theta\)；同一根上不同 \(\kappa\) 也互异。

可进一步算出它们的 \(p\) 判别式深度。若 \(\theta/\lambda\bmod\lambda=\bar u\)，则
\[
   \xi^{-\kappa}(\theta-\xi)
                \equiv-1+\bigl(\bar u+(1-\kappa)i\bigr)\lambda
                          \pmod{\lambda^2}.
\]
不同的 \(\bar u\) 之差不能是非零的 \(\mathbb F_p\) 元素，因为 \(\bar u^p=2\bar u\)。于是 \(\kappa\ne1\) 时，任意两根之差的赋值都是 1。若 \(\kappa=1\)，同一 \(\bar u\) 下的两值已相同模 \(\lambda^2\)，其 \(p\) 次方之差为 \(p(c_\theta-c_{\theta'})\)，赋值 \(n+2\)。两个单位差在 \(\lambda^2\) 或更深时，取 \(p\) 次幂使差的赋值正好加 \(n\)，所以同组的根差恰有赋值 2。故
\[
 v_p(\operatorname{disc}\mathscr B_{p,\kappa})=
 \begin{cases}
 n(n^2-1), & \kappa\ne1,\\
 n(n-1)(n+2), & \kappa=1.
 \end{cases}
\]

除前节例外外，再排除 \(\mathscr C_p\) 判别式的素因子。对任一个好素数 \(\ell\) 若 \(v_\ell(\mathscr R_p(w))=e>0\)，在共同分裂域选一个上方素。唯一的余项根 \(\beta\) 选定唯一 \((i,\theta)\)。此处 \(P_p(w)\equiv c_\theta\)，而 \(v^p=-1+pP_p(w)\)，故在 \(\ell\) 的剩余域有唯一的 \(\kappa\) 使
\[
                      v\equiv \xi^{-\kappa}(\theta-\xi).
\]
此处各值为单位。确切地说，这样的 \(\ell\) 不能整除 \(XYZ\)：若 \(Y-Z\) 被 \(\ell\) 整除，\(w\) 有负赋值；若 \(Y\) 或 \(Z\) 被整除而分母是单位，则 \(w\equiv0\)，与排除所有 \(R_\theta(0)\) 的素因子矛盾；若 \(X\equiv0\) 且分母为单位，则 \(v^p\equiv(\theta-\xi)^p\) 与 \(\theta-\xi\) 为单位矛盾。

由于 \(w-a_\theta\) 是单位，\(v_\ell(P_p(w)-c_\theta)=e\)。用两个相等模 \(\ell\) 的单位的 \(p\) 次幂差，得 \(v-\xi^{-\kappa}(\theta-\xi)\) 的赋值也为 \(e\)。不同带相位根无法给出第二个匹配值，因为取 \(p\) 次幂会使不同 \(c_\theta\) 模 \(\ell\) 重合。因此
\[
 v_\ell(\mathscr B_{p,\kappa}(v))=e,
 \qquad v_\ell(\mathscr B_{p,\kappa'}(v))=0\ \ (\kappa'\ne\kappa).
\]
改变上方嵌入会同时改变 \(i,j\)，比值 \(\kappa\) 保持。由于 \(\ell\) 在 \(K\) 完全分裂，同一相位 \(i\) 在 \(\ell\) 上恰对应一个 \(K\) 中的素理想。于是固定 \(i\) 与 \(j=\kappa i\) 后，上一稿的完整余项范数 \(\prod_L N_{L/K}\mathcal R_{\theta,j}\) 的绝对范数恰是
\[
      \gcd\bigl(\operatorname{num}\mathscr R_p(w),
                \operatorname{num}\mathscr B_{p,\kappa}(v)\bigr)
                       \quad\text{的好素数部分}.                 \tag{5}
\]
这里 \(\operatorname{num}\) 取既约分子的绝对值。式 (5) 逐素包含实际的全部重数，只用两次有理多项式求值便可恢复该余项分支的绝对范数。

分支的唯一性、相对范数的精确重数及指定下标的绝对范数均已确定。余项根域中的**指定子理想**仍须控制其整体类；整个主理想 \(w-\beta\) 的主性没有直接给出这个子理想的主性。一般严格下降和第一情形尚未闭合，无新增指数覆盖。

有限复算用整数结式重建了 \(p=5,7,11,13\) 的 \(\mathscr A_p,\mathscr C_p,\mathscr R_p\) 并直接算出判别式深度，还检查了 142 个非分裂好素处没有一次根。对 \(p=5,7,11\) 构造全部 \(\mathscr B_{p,\kappa}\)，核对式 (4)、判别式深度及 69 组保重数的局部最大公因子分配。复算没有把局部模型当作全局费马整数解。
