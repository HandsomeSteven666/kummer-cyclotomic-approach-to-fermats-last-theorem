# 第一情形三个线性根的和与逐坐标分裂素数

六组因子的素数个数有进一步下界。每个 \(R_i\) 在充分大的素指数下无条件需要 \(\gg p^{1/12}/\log p\) 颗；较大的两个 \(D_i\) 也有依赖实际奇秩的估计。[两族圆分比与完整重数](FIRST_CASE_ODD_ROOTS_AND_SPLIT_PRIME_POWERS.md)

式 (15) 中分子 \(J_a\) 的后续推导见[配对分子的互反公式与底数三的第四位](FIRST_CASE_PAIRED_NUMERATOR_RECIPROCITY.md)。该稿保留原重数计算公共分母与野项，并给出六阶分支的局部逆命题。

设 \(p\ge5\) 为素数，\(a_1^p+a_2^p+a_3^p=0\) 为假设的本原非零整数解，\(p\nmid a_1a_2a_3\)。循环取 \(\{i,j,k\}=\{1,2,3\}\)。令 \(s_i=a_j+a_k\)，由模 \(p\) 的原方程知 \(s_i\equiv-a_i\ne0\)。线性因子与 \((a_j^p+a_k^p)/s_i\) 互素，因为可能的公因子只能是 \(p\)。因而可唯一写成
\[
 s_i=x_i^p,\quad a_i=-x_i R_i,\quad R_i>0,\quad
 R_i^p=(a_j^p+a_k^p)/s_i,\quad (x_i,R_i)=1 .
\]
余因子的正性来自奇次幂的严格单调性。三个 \(x_i\) 两两互素。以下以 \(S=x_1+x_2+x_3\) 记带符号根之和。

**定理。** 令 \(D_i\) 为 \(S/x_i\) 的既约正分母，则
\[
 D_i=\prod_{\substack{\ell\mid x_i\\ -x_j/x_k\ \text{在}\ \mathbb F_\ell^\times\ \text{中阶为}\ p}}
       \ell^{v_\ell(x_i)},\qquad
 |S|\ge p^2\prod_i\frac{|x_i|}{D_i},\qquad
 0<|S|<3\min_i|x_i|.                                      \tag{1}
\]
每个 \(D_i>p^2/3\)。\(D_1,R_1,D_2,R_2,D_3,R_3\) 是六个两两互素的大于一的整数，其每颗素因子均为 \(1\bmod p^2\)。特别是每个 \(a_i\) 至少含两颗不同的这类素数。一颗在原线性和 \(s_i\) 上，另一颗在原非线性余因子上。

### 权重一字符与根之和

先回到[最小费马商稿第 4 节](FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md#4-在最小非零底数读取同一组三个整数)的全局投影。若 \(\ell\mid a_i\)，取
\[
 U=(a_j+a_i\zeta)/(a_j+a_i\zeta^{-1}).
\]
原理想分解使 \(U\) 为奇伪单位；权重一类群分量的 Stickelberger 消去及 \(1-\zeta\) 处的一次项给 \(e_1[U]=(2a_i/(a_j+a_i))[\zeta]\)。该系数模 \(p\) 非零。此处可取任意大小的 \(\ell\)：在每个 \(\ell\) 上方，\(U\) 的每个共轭都是单位且约化为一，故投影的剩余 \(p\) 次幂符号为零。若 \(f=\operatorname{ord}_p(\ell)\)，便得 \(p^2\mid \ell^f-1\)。因此 \(\ell^{p-1}\equiv1\bmod p^2\)。此推导用到第一情形的 \(p\nmid a_i\)，没有对 \(v_\ell(a_i)\) 取模或要求它非零模 \(p\)。

由乘法性，每个带符号的 \(a_i,x_i\) 都满足 \(z^p\equiv z\bmod p^2\)。于是
\[
 S\equiv\sum_i x_i^p=2\sum_i a_i\equiv2\sum_i a_i^p=0\pmod {p^2}.     \tag{2}
\]
为证 \(S\ne0\)，取唯一偶坐标 \(a_i\)。另两项为奇数，\(R_i^p\) 是奇数项的交错和，共有 \(p\) 项，故 \(w=v_2(x_i)=v_2(a_i)\ge1\)。又 \(x_j,x_k\) 为奇数，\(x_j^p+x_k^p=x_i^p+2a_i\) 的赋值恰为 \(w+1\)。因 \((x_j^p+x_k^p)/(x_j+x_k)\) 为奇数，\(v_2(x_j+x_k)=w+1\)，故 \(v_2(S)=w\)。

### 分母在每颗素上的重数

在 \(\ell\mid x_i\) 处，\(x_j,x_k\) 是单位，且 \(x_j^p+x_k^p=x_i^p+2a_i\) 被 \(\ell^{v_\ell(x_i)}\) 整除。若 \(-x_j/x_k=1\bmod\ell\)，则线性和的余因子约化为单位 \(p x_k^{p-1}\)，故整个 \(\ell^{v_\ell(x_i)}\) 都约入 \(S\)。否则该比值恰为 \(p\) 阶且 \(\ell\nmid S\)，即得 (1) 的分母公式。三个 \(|x_i|/D_i\) 两两互素且与 \(p\) 互素；用 (2) 和 \(S\ne0\) 即得乘积下界。

### 实数大小与六颗不同素数

同时变号并重排，使坐标为 \(a\ge b>0,-C<0\)。有 \(C^p=a^p+b^p\)。记 \(M=(C-a)^{1/p},\ V=(C-b)^{1/p},\ N=(a+b)^{1/p}\)，则 \(S=N-V-M\)，\(0<M\le V<N\)。因 \(b\le C2^{-1/p}\)，有 \(V^p\ge C(1-2^{-1/p})> C/(2p)\)，最后一步来自 \((1-1/(2p))^p>1/2\)。同时 \(b^p=C^p-a^p\le pC^{p-1}(C-a)\)，故 \(M\ge b/(pC^{p-1})^{1/p}\)。用根函数在 \(V^p\) 的导数估计
\[
 0<N-V\le\frac{a+2b-C}{pV^{p-1}}
 <\frac{2b}{p V^{p-1}}< 2\cdot 2^{(p-1)/p} M<4M .
\]
于是 \(-M<S<3M\)，证完 (1)。由 \(p^2 |x_i|/D_i\le|S|<3|x_i|\) 得到逐坐标分母下界。

对 \(\ell\mid D_i\)，阶条件给 \(p\mid\ell-1\)，前面的权重一投影遂给 \(p^2\mid\ell-1\)。对 \(\ell\mid R_i\)，则 \(-a_j/a_k\) 才是模 \(\ell\) 的 \(p\) 阶元，因为 \(\ell\nmid s_i\)；同理 \(p^2\mid\ell-1\)。每个 \(R_i>1\)：同号时余因子为 \(|a_j|^{p-1},|a_k|^{p-1}\) 的正权平均，至少一项绝对值大于一时严格大于一；若二者绝对值都是一，则另一坐标的 \(p\) 次幂绝对值为二，不可能。异号且和非零时，余因子为两个不同正整数 \(p\) 次幂的差商，严格大于一。六组的互素性由 \((x_i,R_i)=1\) 与坐标两两互素得到。

### 同一个侧根比值的两层精确阶

写 \(q_i=-x_j/x_k\)。在 \(\ell\mid R_i\) 处还有 \(q_i^p=-a_k/a_j\bmod\ell\)，故 \(q_i\) 恰为 \(p^2\) 阶。在 \(\ell\mid D_i\) 处则为 \(p\) 阶。两个读值都保留原重数。具体地，\(\ell\mid D_i\) 时 \(v_\ell(x_j^p+x_k^p)=v_\ell(2a_i+x_i^p)=v_\ell(a_i)\)，因 \(\ell\) 为奇数。\(\ell\mid R_i\) 时，
\[
 x_j^{p^2}+x_k^{p^2}=(a_k+a_i)^p+(a_j+a_i)^p
 \equiv p a_i(a_k^{p-1}+a_j^{p-1})\pmod{a_i^2}.
\]
这里常数项为 \(-a_i^p\)；线性系数在 \(\ell\) 处是单位，因为 \(r=-a_j/a_k\) 恰为奇素数 \(p\) 阶，\(1+r^{p-1}=1+r^{-1}\ne0\)。故 \(v_\ell(q_i^{p^2}-1)=v_\ell(R_i)\)。

令 \(\Phi_d(X,Y)=Y^{\varphi(d)}\Phi_d(X/Y)\) 为齐次圆分多项式。\(a_i\) 的所有素数均不等于 \(p\)，在其上 \(q_i\) 的阶按上述分解分别只能为 \(1,p,p^2\)。所以在整数中有
\[
 D_i=\gcd(|a_i|,\Phi_p(-x_j,x_k)),\qquad
 R_i=\gcd(|a_i|,\Phi_{p^2}(-x_j,x_k)).
\]
由此也可确定剩余幂符号首次可见的层数。设 \(d=v_p(\ell-1)\)，对 \(1\le k\le d\) 读取 \(q_i^{(\ell-1)/p^k}\)。在 \(D_i\) 处首次非平凡恰为 \(k=d\)，在 \(R_i\) 处恰为 \(k=d-1\)。这是由两个精确阶直接得到。例如若 \(R_i\not\equiv1\bmod p^3\)，其中必有 \(d=2\) 的素数，从而在该真实支撑上 \(q_i\) 的普通 \(p\) 次剩余符号非平凡。仍须将这些读值与首分母字符的目标行联系起来，才能从此排除一般第一情形。
### 两位剩余符号与原三角形的提升

下列推导沿用上文的 \(x_i,R_i,q_i\) 及循环次序。令 \(w_i=\omega(a_i)\in\mathbb Z_p^\times\) 为同剩余的 \((p-1)\) 次单位根，\(T=w_1+w_2+w_3\)，\(A=a_1+a_2+a_3\)。设 \(k\ge2\)，若三个 \(R_i\) 同余于同一个 \(r\bmod p^k\)，取 \(r\in1+p^2\mathbb Z_p\) 的任一这样的代表，并置 \(b_i=(R_i/r-1)/p^k\)。则
\[
 T\in p^{k+2}\mathbb Z_p,\qquad
 2(p-1)\frac{T}{p^{k+2}}\equiv\sum_{i=1}^3 w_i b_i\pmod{p^2}.       \tag{3}
\]
条件只比较三个余因子的相对值。特别地，总能取 \(k=2,r=1\)，此时 (3) 把已有的[第四位整除](FIRST_CASE_FOURTH_TEICH_LIFT.md)加强为随后两位的读值公式。

**证明。** 令 \(\alpha\in1+p^2\mathbb Z_p\) 满足 \(\alpha^{p-1}=r^p\)，取 \(y_i=a_i/\alpha,\ Z=\sum y_i,\ B_i=(R_i/r)^p\)。由 \(a_i^p=(a_i-A)R_i^p\) 和原费马方程严格得到
\[
 y_i^p=(y_i-Z)B_i,\qquad (\textstyle\sum B_i-1)Z=\sum y_i(B_i-1).
\]
因为 \(B_i\equiv1+p^{k+1}b_i\bmod p^{k+3}\)，第二式先给 \(Z\in p^{k+1}\mathbb Z_p\)。第一式遂给 \(y_i^{p-1}\equiv1\bmod p^{k+1}\)，即 \(y_i=w_i+O(p^{k+1})\)。再代入第二式得到 \(2Z\equiv p^{k+1}\sum w_i b_i\bmod p^{k+3}\)。另一方面 \(w_i^{p-1}=1\)，故 \(y_i^p=w_i+p(y_i-w_i)+O(p^{2k+3})\)。三式相加用 \(\sum y_i^p=0\)，有 \((p-1)T\equiv p Z\bmod p^{2k+3}\)。合并后即得 (3)，误差在除以 \(p^{k+2}\) 后仍被 \(p^2\) 整除。

**实际理想的读值。** 固定 \(K_2=\mathbb Q(\xi)\)，其中 \(\xi\) 为本原 \(p^2\) 次单位根，置 \(\zeta=\xi^p\)。定义整理想
\[
 \mathfrak A_i=(a_k+\zeta a_j,\ x_j+\xi x_k)\subset O_{K_2}
\]
（这里下标 \(k\) 指循环第三个坐标）。它在每颗 \(\ell\mid R_i\) 上方取唯一满足 \(\xi\equiv q_i\) 的素，赋值恰为 \(v_\ell(R_i)\)，并无其他支撑。事实上第一生成元在 \(\mathbb Q(\zeta)\) 的范数为 \(R_i^p\)，在该域由 \(\zeta\equiv-a_k/a_j\) 指定的唯一支具有重数 \(p v_\ell(R_i)\)。\(\ell\equiv1\bmod p^2\) 使该支继续完全分裂。上节的精确阶和 \(v_\ell(q_i^{p^2}-1)=v_\ell(R_i)\) 表明，第二生成元在指定提升支恰取一次原重数。故最大公因子恢复上述理想。

令 \(e_i\in\mathbb Z/p^2\) 为 \(q_i\) 在 \(\mathfrak A_i\) 上的 \(p^2\) 次剩余符号相对于 \(\xi\) 的指数（每个素的符号取算术 Frobenius 约定，再按重数相乘）。由于指定支的剩余域就是 \(\mathbb F_\ell\)，直接有
\[
 e_i=\sum_{\ell\mid R_i}v_\ell(R_i)\frac{\ell-1}{p^2}
     \equiv\frac{R_i-1}{p^2}\pmod{p^2}.
\]
后一等式来自把 \(R_i\) 写成素数幂乘积并模 \(p^4\) 展开。取 (3) 的 \(k=2,r=1\)，即得同一原三元组的加权关系
\[
 \boxed{\quad \sum_i w_i e_i\equiv 2(p-1)T/p^4\pmod{p^2}.\quad}       \tag{4}
\]
若 \(v_p(T)=4\)，至少一组 \(R_i\) 上的普通 \(p\) 次符号非平凡，且三个 \(e_i\bmod p\) 不能全相同。若 \(v_p(T)\ge5\) 且三个 \(e_i\bmod p\) 中有两个相等，则三个全相等，因为 \(\sum w_i=0\bmod p\) 且各权非零。若 \(T\ne0\)，取 \(k=\min_{i<j}v_p(R_i-R_j)\)（\(R_i\) 两两互素且大于一，所以有限），又有 \(k\le v_p(T)-2\)。这些是实际支撑上的约束；(4) 右端仍依赖原参数，并未证明它必非零。
**三点轨道的底数二。** 若重排后 \(a_1\equiv a_2\bmod p\)，则 \((w_1,w_2,w_3)=w_1(1,1,-\omega(2))\)。式 (3) 给 \(2-\omega(2)\in p^4\mathbb Z_p\)，于是 \(p^4\mid 2^{p-1}-1\)，并有两位整数同余
\[
 e_1+e_2-2e_3\equiv4\frac{2^{p-1}-1}{p^4}\pmod{p^2}.
\]
事实上 \(2^{p-1}-1\equiv(p-1)2^{p-2}(2-\omega(2))\bmod p^8\)，且 \(2^{p-2}\equiv1/2\bmod p^2\)。故若底数二的深度恰为四，则三组指定支撑在模 \(p\) 上的这条符号组合必非零。

### 指定两个余因子的局部逆定理

固定三个非零剩余及其提升 \(w_i\)，满足 \(T\in p^{k+2}\mathbb Z_p\)，\(k\ge2\)。任取 \(r\in1+p^2\mathbb Z_p\) 和两个指定单位 \(R_1,R_2\in r(1+p^k\mathbb Z_p)\)。则在同一邻域存在唯一 \(R_3\)，使这三个余因子来自一组三坐标剩余为 \(w_i\bmod p\) 的 \(p\) 进费马解，且满足三个线性幂等式。进一步，三个 \(b_i\bmod p^2\) 的可能组合恰由 (3) 描述。这个逆命题只在 \(\mathbb Q_p\) 上成立；整余因子的素因子、正负号和互素性是另加的全局条件。

证明。令 \(u_i=R_i/r\)，仍取 \(\alpha^{p-1}=r^p,\ \alpha\equiv1\bmod p\)。暂固定三个 \(u_i\in1+p^k\mathbb Z_p\)，独立于费马方程求解
\[
 y_i^p=(y_i-Z)u_i^p,\qquad Z=\sum y_i,\qquad y_i\equiv w_i\pmod p .
\]
在指定剩余处这三式已模 \(p\) 成立，左减右关于 \(y\) 的 Jacobian 模 \(p\) 为全一矩阵减单位阵，特征值为 \(2,-1,-1\)。逐位 Hensel 提升给出唯一 \(y\)。在 \(w_i\) 处三式的误差已在 \(p^{k+1}\mathbb Z_p\)，故 \(y_i-w_i\in p^{k+1}\mathbb Z_p\)，剩下的费马和 \(F=\sum y_i^p\) 初始被 \(p^{k+2}\) 整除。

只将 \(u_3\) 改为 \(u_3+p^t d\)，其中 \(t\ge k\)。则其 \(p\) 次幂之差为 \(p^{t+1}d\bmod p^{t+2}\)。由同一可逆矩阵，新旧 \(y\) 之差均被 \(p^{t+1}\) 整除。记 \(v_i=\Delta y_i/p^{t+1}\)。将三个方程相减、除以 \(p^{t+1}\) 后模 \(p\) 化简，得到 \(0=v_i-\sum_j v_j+\mathbf1_{i=3}w_3d\)。故 \(\sum v_i=w_3d/2\bmod p\)，并且
\[
 \Delta F\equiv p^{t+2}w_3d/2\pmod {p^{t+3}}.
\]
在 \(t=k,k+1,\ldots\) 各步，恰有一个新数字令 \(F\) 再多消失一位。完备性和逐位唯一性给出所需 \(u_3\)。取 \(a_i=\alpha y_i,\ x_i=-a_i/R_i\) 便恢复全部原等式。最后，给定前两个 \(b_i\) 的任意提升，式 (3) 唯一确定 \(b_3\bmod p^2\)，所以局部逆构造确能实现关系允许的每个两位组合。
### 指定理想的补因子与野 Hilbert 符号

取上文的 \(K_2,\xi,q_i=-x_j/x_k\)，写 \(e=p-1\)，定义
\[
 \beta_i=x_j+\xi x_k,\qquad H_i=N_{K_2/\mathbb Q}\beta_i
 =\frac{x_j^{p^2}+x_k^{p^2}}{x_j^p+x_k^p},\qquad C_i=H_i/R_i .
\]
分母模 \(p\) 不为零，因为 \(x_j+x_k\equiv a_i\bmod p\)。取 \(p^2\) 次 Hilbert 符号的约定为在驯处 \((u,\pi)=u^{(N\mathfrak l-1)/p^2}\)（以剩余根单位辨认其提升）。令 \(L_i\in\mathbb Z/p^2\) 为在 \(K_2\) 的唯一 \(p\) 处 \((q_i,\beta_i)\) 相对于 \(\xi\) 的指数。则
\[
 L_i\equiv\frac{x_j^{pe}-1}{p^2}-\frac{H_i-1}{p^2}\pmod{p^2},
 \qquad
 \frac{L_i}{p}\equiv\frac{w_k}{w_j+w_k}(e_j-e_k)\pmod p .       \tag{5}
\]
后一式用上文的实际符号指数 \(e_j,e_k\)。特别地，此野符号平凡等价于 \(e_j=e_k\bmod p\)，也等价于 \(q_i\in\mathbb Q_p^{\times p^2}\)。

**先分清两种驯支撑。** \(\beta_i\) 的范数为正且与 \(p x_jx_k\) 互素。每颗 \(\ell\mid H_i\) 上，\(q_i\) 的阶恰为 \(p^2\)（用 \(\Phi_{p^2}\) 的约化），所以 \(\ell\equiv1\bmod p^2\)。\(\beta_i\) 只在约化为 \(\xi=q_i\) 的唯一支有正赋值，恰为 \(v_\ell(H_i)\)。上文的精确重数定理给 \((C_i,R_i)=1\) 且 \((C_i,a_i)=1\)。在来自 \(R_i\) 的支，\(q_i\) 的加权符号为 \(e_i\)；在来自 \(C_i\) 的支，按同样计算其指数为 \((C_i-1)/p^2\bmod p^2\)。两块之和即 \((H_i-1)/p^2\bmod p^2\)。

在 \(\ell\mid x_j\) 处 \(\beta_i\equiv\xi x_k\)，\(v_\ell(q_i)=v_\ell(x_j)\)。把 \(\ell\) 上的驯 Hilbert 符号全部相乘，来自有理单位 \(x_k\) 的剩余符号相消：复共轭置换各素，在根单位上作取逆；若某素被固定，则该项本身为一。来自 \(\xi\) 的指数为
\[
 -v_\ell(x_j)\frac{pe}{f}\frac{\ell^f-1}{p^2}
 \equiv -v_\ell(x_j)\frac{\ell^{pe}-1}{p^2}\pmod{p^2},
 \qquad f=\operatorname{ord}_{p^2}(\ell).
\]
这使用 \((1+p^2z)^m\equiv1+mp^2z\bmod p^4\)。在 \(\ell\mid x_k\) 处 \(\beta_i\equiv x_j\) 为有理单位，同样求积全部相消。在两者皆为单位的驯处符号为一。对所有有穷处用 Hilbert 乘积公式即得 (5) 首式，\(x_j\) 的符号不影响偶次幂。[手稿已用的局部及全局互反公式](FERMAT_CYCLIC_NORM_EXCHANGE.md#5-权重二根式与-a-b-的指定主理想)

**野项及补因子的首位。** 写 \(x_s=-w_s(1+p^2d_s)\)。由上文 (3) 证明中的 \(k=2,r=1\) 有 \(a_s\equiv w_s\bmod p^3\)，故 \(d_s\equiv-e_s\bmod p\)。直接代入范数分式可得
\[
 \frac{H_i-1}{p^3}\equiv-\frac{w_jd_j+w_kd_k}{w_j+w_k}\pmod p,
 \qquad \frac{x_j^{pe}-1}{p^3}\equiv-d_j\pmod p .
\]
两量均在 \(\mathbb Z_p\)。相减即得 (5) 次式。主单位 \(1+p^2d_j,1+p^2d_k\) 的商为 \(p^2\) 次幂当且仅当 \(d_j=d_k\bmod p\)，这也验证了平凡性的等价判据。由 \(H_i=R_i C_i\) 还得到 \((C_i-1)/p^2\equiv-e_i\bmod p\)。若 \(v_p(T)=4\)，由 (4) 知三个 \(e_i\bmod p\) 不全相同，故至少两个 \(L_i\) 非零；同时至少有一个 \(e_i\ne0\bmod p\)，对应的 \(R_i,C_i\) **各有**一颗 \(v_p(\ell-1)=2\) 的素数，且这两颗素数不同。

**全局互反在这一层给出的限制。** 对任意两个互素整数 \(x_j,x_k\)，只要它们是 \(p\) 单位、其主单位部分属于 \(1+p^2\mathbb Z_p\)，且 \(p\nmid x_j+x_k\)，(5) 首式及用 \(d_j,d_k\) 表达的局部计算就已成立。费马整数解在此额外给出 \(R_i\) 与 \(C_i\) 的划分，以及三个 \(d_s\equiv-e_s\) 的同步关系。因此不能仅凭互反乘积为一断言指定支撑上的 \(e_i\) 消失。
即使 \(e_i=0\bmod p\)，补因子 \(C_i\) 也非平凡。记 \(B=\max_s |a_s|\)。前述六颗素数界给 \(B>(2p^2)^2\)。对每一对侧根，\(M_i=\max(|x_j|^p,|x_k|^p)>B/(2p)\)：若 \(a_i\) 为异号的最大坐标，用实数大小一节的 \(V^p\) 下界；另两种选择均包含同号两坐标之和。对任意实数 \(u,v\) 与奇素数 \(p\)，其和非零时，差商 \((u^p+v^p)/(u+v)\) 介于 \(\max(|u|,|v|)^{p-1}/2\) 与 \(p\max(|u|,|v|)^{p-1}\) 之间（同号按正项估计，异号用幂差分解）。因此
\[
 C_i>\frac{B^{(p-1)(1-1/p)}}{2p^{1/p}(2p)^{p-1}}>1 .
\]
末式用 \(B^{1-1/p}>4p\) 与 \(2^{p-1}>2p^{1/p}\)。这样每个 \(i\) 均有一颗 \(p^2\) 阶相位素位于 \(a_i\) 之外；此估计没有排除它整除另一坐标的可能。

### 沿圆分塔的相容公式

取相容本原根 \(\xi_s\)（\(\xi_2=\xi\)），置 \(K_s=\mathbb Q(\xi_s)\)，\(s\ge1\)，并记
\[
 H_{i,s}=\frac{x_j^{p^s}+x_k^{p^s}}{x_j^{p^{s-1}}+x_k^{p^{s-1}}},
 \qquad
 \xi_s^{L_{i,s}}=(q_i,x_j+\xi_s x_k)_{K_{s,p},p^s}.
\]
设 \(l_j=\log(x_j/(-w_j)),\ l_k=\log(x_k/(-w_k))\)，两者均属 \(p^2\mathbb Z_p\)。则所有层的野项由同一个数给出：
\[
 L_{i,s}\equiv\frac{p-1}{p}\frac{w_k}{w_j+w_k}(l_j-l_k)\pmod{p^s}.  \tag{6}
\]
特别地，若 \(l_j\ne l_k\)，令 \(t=v_p(l_j-l_k)-1\)，则前 \(t\) 层的符号均为一，此后在第 \(s\) 层的阶恰为 \(p^{s-t}\)。在原整数起点 \(l_j=l_k\) 会使有理数 \(x_j/x_k\) 是根单位，即 \(x_j=\pm x_k\)；这与两根互素且绝对值均大于一矛盾。所以每一对最终都有非平凡层。首个非平凡层也可由整数 \(v_p(x_j^{p-1}-x_k^{p-1})\) 直接给出。

证明中将 (5) 首式的 \(p^2,pe\) 分别换成 \(p^s,p^{s-1}e\)，其余驯符号聚合不变：\(\ell\mid H_{i,s}\) 当且仅当单位比值在该处恰为 \(p^s\) 阶（只考虑 \(\ell\nmid px_jx_k\)），而 \(p\nmid H_{i,s}\)。置 \(u=p^{s-1}\)，\(b=(w_j l_j+w_k l_k)/(w_j+w_k)\)。由于 \(({-w_j})^u=-w_j\)，有
\[
 x_j^u+x_k^u=-(w_j+w_k)(1+ub+O(p^{2s+2})).
\]
余项估计由 \(v_p(ul_j),v_p(ul_k)\ge s+1\) 的指数级数逐项得到。分子取 \(pu\) 后做商，得 \(H_{i,s}=1+(p-1)u b+O(p^{2s+2})\)。同样 \(x_j^{ue}=1+ue l_j+O(p^{2s+2})\)。相减除以 \(p^s\) 即证 (6)。奇素数上的主单位对数保持差的一阶赋值，给出整数形式的检测层。各层野项相容还说明：不断升层能读出这条对数差的后续数字；新的全局关系仍须区分各层范数内的实际指定理想与其补因子。
### 补因子在底域分歧素根式上的读值

置 \(K=\mathbb Q(\zeta),\ \lambda=1-\zeta,\ e=p-1\)。将 \(R_i,C_i\) 的每个素数幂放到 \(K\) 内满足 \(\zeta\equiv q_i^p\) 的唯一支，得 \(\mathfrak R_i,\mathfrak C_i\)。从 \(K_2\) 向 \(K\) 取范数，给出
\[
 (b)=\mathfrak R_i\mathfrak C_i,\qquad b=x_j^p+\zeta x_k^p.
\]
在底域的非平凡扩张 \(K(\lambda^{1/p})/K\) 中，每颗 \(\mathfrak q\mid\mathfrak R_i\) 都完全分裂，并有
\[
 \operatorname{Art}_{K(\lambda^{1/p})/K}(\mathfrak C_i)=1.       \tag{7}
\]
这里 \(v_\lambda(\lambda)=1\) 保证扩张次数为 \(p\)。\(\mathfrak R_i\) 的逐素断言来自 \(a_i\equiv0\)：令 \(u=x_k^p=a_i+a_j\)，则 \(x_i^p/u=(a_j+a_k)/u\equiv1-\zeta\bmod\mathfrak q\)，且 \(u\) 是单位 \(p\) 次幂。

为证乘积断言，在唯一 \(p\) 处令 \(b_0=x_j^p+x_k^p\)。因 \(x_s\equiv-w_s\bmod p^2\) 且 \(T\in p^4\mathbb Z_p\)，有 \(b_0\equiv-w_j-w_k\equiv w_i\bmod p^3\)。故 \(b_0\) 在 \(\mathbb Q_p\) 中是 \(p\) 次幂，\(u/b_0\) 也是。写 \(b=b_0(1-\lambda u/b_0)\)，由 Hilbert 符号的 Steinberg 关系 \((z,1-z)_p=1\) 得 \((\lambda,b)_{K_\lambda,p}=1\)。在其余有限处 \(\lambda\) 都是单位；Hilbert 乘积公式遂给 \(\operatorname{Art}((b))=1\)。约去已逐素分裂的 \(\mathfrak R_i\) 即得 (7)。所以若 \(\mathfrak C_i\) 仅有一颗素具有非零读值，该素的重数一定被 \(p\) 整除。

**实际补因子上的多项式。** 在 \(\ell^w\parallel C_i\) 的指定支上，令 \(t=a_i/u\)。它是当地单位，因为 \((a_i,C_i)=1\)。以 \(u\) 归一化原坐标，利用 \(x_j^p/u\equiv-\zeta\bmod\mathfrak q^w\)，得到三坐标分别为 \(t,1-t,-\zeta-t\bmod\mathfrak q^w\)。设
\[
 G(Z)=\big((Z+\zeta)^p-Z^p-(1-Z)^p\big)/Z .
\]
这是首一整系数（在 \(O_K\) 中）多项式，次数 \(e\)，常数 \(p(1+\zeta^{-1})\)。原解同时给
\[
 G(t)\equiv0,\qquad (x_i/x_k)^p\equiv\lambda-2t\pmod{\mathfrak q^w}.     \tag{8}
\]
因 \(1+\zeta^{-1}\) 为单位，\(p\) 外零分支与 \(G\) 的根不重合。式 (8) 保留给定重数，并未在判别式坏素处断言简单提升。

**哪些根合起来可以检测底域。** \(G(\lambda Y)/\lambda^e\) 是当地整系数首一多项式，约化为 \(Y^e-2\)：所有中间系数来自 \(p\) 的倍数，且 \(p/\lambda^e\equiv-1\)。其根简单；所以 \(G\) 在特征零也无重根，每个根 \(z\) 在 \(K_\lambda\) 的不分歧扩张内，\(z/\lambda\) 的剩余满足 \(Y^e=2\)。特别地 \(1-2Y\ne0\) 在剩余域成立（\(1/2\in\mathbb F_p^\times\) 的 \(e\) 次幂为一）。于是 \(v_\lambda(\lambda-2z)=1\)，每个对应的 \(p\) 次根在当地给出全分歧的 \(p\) 次扩张。

全部互补根满足精确乘积
\[
 \prod_{G(z)=0}(\lambda-2z)=2^eG(\lambda/2)=-\lambda^e,           \tag{9}
\]
因为 \(\zeta+\lambda/2=1-\lambda/2\)。因此将全部这些根及其 \((\lambda-2z)^{1/p}\) 合成，所得域包含 \(K(\lambda^{1/p})\)：负号是 \(p\) 次幂，且 \(e\) 与 \(p\) 互素。相反，(8) 对每颗实际素只提供一个匹配根的读值，故 (9) 本身不能把 (7) 升为 \(\mathfrak C_i\) 上逐素分裂。
**单支不能直接代替乘积的局部核验。** 例如 \(p=5,\ell=251\)，取 \(\xi\mapsto123,\ \zeta\mapsto20,\ t=111\)。此时 (8) 两式在剩余域成立，\(G\) 在 \(t\) 有简单根，\((1-20)^{50}=113\ne1\bmod251\)。这组局部数据可在保持原费马方程和三组线性幂的同时提升：令 \(x_k=1,\ x_j^p=-\zeta+\ell^w\)，在 \(\mathbb Z_\ell\) 中解
\[
 t^p+(1-t)^p+(-\zeta+\ell^w-t)^p=0
\]
并取 \(x_i^p=1-\zeta+\ell^w-2t\)。简单根与非零剩余 \(p\) 次幂均可 Hensel 提升，\(x_j^p+\zeta x_k^p\) 的重数恰为指定的 \(w\ge1\)。因此不能仅由一处的完整费马等式和线性根推出 \(\lambda\) 在该处开根。此例是局部点。

### 不同坐标的补因子能在哪里相交

任取两个不同下标，由对称性记为 \(1,2\)。令 \(E(U,V)=(1+U-V)^p+(1-U+V)^p-(1+U+V)^p\)，定义正整数
\[
 M_p=\operatorname{lcm}_{1\le d<p}
 \left|N_{K/\mathbb Q} E(\zeta,\zeta^d)\right|.
\]
各范数均非零，因为在 \(\lambda\) 上 \(E(\zeta,\zeta^d)\equiv2-3^p=-1\bmod\lambda\)。有
\[
 \gcd(H_1,H_2)\mid (M_p)_{1\bmod p^2},\qquad
 \gcd(H_1,H_2,H_3)=1,                                      \tag{10}
\]
其中下标只保留 \(1\bmod p^2\) 的素数幂。因 \(C_i\mid H_i\)，同样控制各对补因子。

事实上若 \(\ell^w\mid\gcd(H_1,H_2)\)，三个 \(x_s\) 均为单位。\(U=-x_1^p/x_3^p,\ V=-x_2^p/x_3^p\) 在模 \(\ell^w\) 的单位群中均恰为 \(p\) 阶，来自 \(H_1,H_2\) 的圆分因子与线性分母的互素性。取 \(K\) 的支使 \(\zeta\equiv U\bmod\ell\)，再取唯一 \(d\) 使 \(V\equiv U^d\bmod\ell\)。简单根唯一提升，两式在该支上都精确到模 \(\ell^w\)。由三个线性幂还原 \(2a_i/x_3^p\) 后，原方程恰为 \(E(U,V)=0\)，故 \(\ell^w\mid N E(\zeta,\zeta^d)\)。三者同时相交则要求三个 \(q_i\) 在同一剩余域均为奇数阶，而 \(\prod_i q_i=-1\)，不可能。

若 \(\ell^w\mid\gcd(C_i,|a_j|)\) 且 \(j\ne i\)，则 \(\ell\nmid x_j\) 因 \(\ell\mid H_i\)，所以 \(\ell^w\mid R_j\mid H_j\)，可用 (10)。还有一个更小的候选集：模 \(\ell^w\) 令 \(r=-a_k/a_i\)，其中 \(k\) 是余下坐标。由 \(\ell^w\mid R_j\) 及原方程知 \(r\) 是本原 \(p\) 次根模 \(\ell^w\)。另一方面 \(-(a_i+a_k)/(a_i+a_j)\equiv r-1\) 亦是本原 \(p\) 次根（它是 \(q_i^p\) 或其倒数）。于是
\[
 \gcd(C_i,|a_j|)\mid
 \big|\operatorname{Res}_X(\Phi_p(X),\Phi_p(X-1))\big|_{1\bmod p^2}.     \tag{11}
\]
该结式非零，因为复数中 \(|r|=|r-1|=1\) 强制 \(r\) 为本原六次根。对 \(p=5,7\)，(11) 右端均为一，故每个补因子都与三个原坐标互素；(10) 的两两公因子上界分别为 \(2254801\) 和 \(867884729447\)。这两个数是上界，未据此断言全局反例实现交点。
### 少数补因子分支的底域交域

固定上文 \(G\) 的分裂域 \(B/K\)，\(e=p-1\)，\(f=\operatorname{ord}_p(2)\)。对任意一组互异根 \(J\)，令
\[
 L_J=B\big(\zeta_{p^2},\ (\lambda-2z)^{1/p}:z\in J\big).
\]
取正偶数 \(m\le p-3\)，要求 \(m<f\)，且有理数
\[
 d_m=[s^m]\log(\tanh(s)/s)=
 \frac{2^m(2-2^m)B_m}{m\,m!}
\]
的模 \(p\) 值非零。若 \(|J|\le m\)，则 \(L_J\) 中包含的最大阿贝尔 \(p\) 扩张（相对 \(K\)）恰为 \(K(\zeta_{p^2})\)。因而即便已给出全部 \(G\) 根，同时取这些指定分支的 \(p\) 次根仍不足以给出 \(K(\lambda^{1/p})\)。后一个域与 \(K(\zeta_{p^2})\) 不同，因为 Kummer 类 \([\lambda]\) 和 \([\zeta]\) 的赋值不同模 \(p\)。

**当地展开。** 选 \(B\) 在 \(\lambda\) 上的一处。由上文的简单剩余根计算，其完备化是 \(K_\lambda\) 的不分歧扩张，剩余域由 \(Y^e=2\) 的根生成。固定其中一根 \(\theta\)，全部根为 \(t\theta\)，\(t\in\mathbb F_p^\times\)，且 \(\theta^p=2\theta\) 给出 \([\mathbb F_p(\theta):\mathbb F_p]=f\)。给 \(z_t\) 编号使 \(Y=z_t/\lambda\) 的剩余为 \(t\theta\)。记 \(b_t=1-2t\theta\ne0\)。

在 \(\lambda^{m+1}\) 精度内，取 \(s=-\log(1-\lambda)/2\) 的形式截断作为均匀元。把剩余常数通过不分歧系数环约化嵌入截断环：因 \(v_\lambda(p)=e\)，直至模 \(\lambda^{m+2}\) 都可在特征 \(p\) 中计算。若 \([b_t]\) 表示其 Teichmüller 提升，则
\[
 \log\!\left(\frac{1-2Y}{[b_t]}\right)
 =\log\!\left(\frac{\tanh(b_t s)}{b_t s}\right)
  -\log\!\left(\frac{\tanh(s)}{s}\right)
 \pmod {\lambda^{m+1}}.                                       \tag{12}
\]
所有对数在此均指对主单位的**形式截断**。为核对精度，先在 \(G(\lambda Y)=0\) 的原分子中分离最高项 \((\lambda Y)^p\)。其余项的系数为 \(\binom pj(\zeta^{-j}-(-1)^j)\)，\(1\le j<p\)。用 \(\binom pj/p\equiv(-1)^{j-1}/j\bmod p\)，以及
\[
 -\lambda^e/p=\sum_{j=1}^{p-1}(-1)^{j-1}\binom pj\lambda^{j-1}/p
 \equiv-\log(1-\lambda)/\lambda\pmod{\lambda^{m+1}},
\]
将分子方程除去共同尺度后得
\[
 Y^p[-\log(1-\lambda)]
 \equiv\log(1-\lambda+\lambda Y)-\log(1-\lambda)-\log(1-\lambda Y)
 \pmod{\lambda^{m+2}} .
\]
左边可取 \(Y^p=2t\theta\)。截断指数给 \((1-\lambda+\lambda Y)/(1-\lambda Y)\equiv(1-\lambda)^{b_t}\) 到同一精度。解一次式得到 \(1-2Y\equiv\tanh(b_t s)/\tanh(s)\bmod\lambda^{m+1}\)；这里除掉了一个一阶零点，所以此前多保留一位。即得 (12)。对数级数的导数为 \(2/\sinh(2s)-1/s\)，代入 Bernoulli 生成函数即给上述 \(d_m\)。

**下降到 \(K\) 所需的矩条件。** 若 \(K(\sqrt[p]{a})\subset L_J\)，则在 \(B^\times/B^{\times p}\) 中
\[
 [a]=h[\zeta]+\sum_{t:z_t\in J} c_t[\lambda(1-2z_t/\lambda)]
 \quad(h,c_t\in\mathbb F_p).
\]
\(a\) 来自底域，故在上述完备化中当地 Frobenius 作用前后的商为 \(p\) 次幂。\(\zeta,\lambda\) 固定，剩余根单位都是 \(p\) 次幂。一个单位的 \(p\) 次幂除去其 Teichmüller 部分后模 \(\lambda^{m+1}\) 为一，因为主单位的 \(p\) 次幂在 \(1+(\lambda)^p\) 内。由 (12) 取 \(s^m\) 系数，用 \(d_m\ne0\)，得
\[
 \sum_{j=1}^m\binom mj(-2)^j(2^j-1)\theta^j
           \sum_t c_t t^j=0 .
\]
\(m<f\) 保证 \(2^j-1\ne0\)，且 \(\theta,\ldots,\theta^m\) 在 \(\mathbb F_p\) 上线性无关。于是 \(\sum_t c_tt^j=0\) 对 \(1\le j\le m\) 全部成立。\(|J|\le m\) 时，前 \(|J|\) 行是可逆 Vandermonde 矩阵乘以非零列因子，故所有 \(c_t=0\)。

最后，\([B:K]\mid e!\) 与 \(p\) 互素，故底域的 Kummer 类限制到 \(B\) 仍为单射。因此全部底域循环 \(p\) 次子域只给 \([\zeta]\) 一线。对任意包含于 \(L_J\) 的底域阿贝尔 \(p\) 扩张，和 \(B\) 合成保持其 Galois 群，而 \(L_J/B\) 是初等阿贝尔扩张，所以也没有更高指数的循环子域。若在 \(L_J\) 的定义中删去 \(\zeta_{p^2}\)，同一证明取 \(h=0\)，与任意底域阿贝尔 \(p\) 扩张的交域均平凡。

**分支数。** \(d_2=-1/3,\ d_4=7/90\)。对所有 \(p\ge5\) 可取 \(m=2\)；对 \(p\ge11\) 可取 \(m=4\)，因为阶至多四的例外素数只来自 \(2^j-1,1\le j\le4\)。对每个固定正偶数 \(m\)，\(B_m\ne0\)，除有限多个素数外三个条件均成立。故对充分大指数，要在这些分支中得到第二条底域 Kummer 线，所需分支数趋于无穷。上界 (9) 的全部 \(e\) 个根确实给出 \([\lambda]\)；此处没有求出最小充分分支数。
还可给上述下界一个无条件增长率。对充分大的 \(p\)，取不超过 \(\log p/(4\log\log p)\) 的最大偶数 \(m\)。此时 \(2^m<p-1\)，故 \(m<f\) 且 \(p\nmid 2-2^m\)。用第二类 Stirling 数的有限式
\[
 B_m=\sum_{j=0}^m(-1)^j\frac{j!}{j+1}
          \left\{\begin{matrix}m\\j\end{matrix}\right\}
\]
（将 \(\log(1+X)/X\) 代入 \(X=e^s-1\) 比较系数），可知分母整除 \((m+1)!\)。记第二类 Stirling 数为 \(S(m,j)\)。满射计数给出 \(j!S(m,j)\le j^m\)。故非零分子的绝对值至多 \((m+1)!(m+1)m^m\)，其对数至多 \((2+o(1))m\log m<\log p\)。因而 \(d_m\ne0\bmod p\)。这给出至少 \(m+1\) 个指定分支的必要条件。

**实际筛法的边界。** 取有限阿贝尔 \(p\) 扩张 \(A/K\) 含 \(K(\zeta_{p^2})\)。对每个固定该子域的 \(\tau\in\operatorname{Gal}(A/K)\)，在 \(|J|\le m\) 时均有正密度的 \(K\) 中素，使 \(G\) 完全分裂、指定的各分支根式在选定上方支取 \(p\) 次幂，同时在 \(A\) 上的 Frobenius 为 \(\tau\)。事实上 \(A\cap L_J=K(\zeta_{p^2})\)，可先在 \(A L_J\) 上把 \(\tau\) 延拓为固定 \(L_J\) 的元素，再在正规闭包上应用切博塔廖夫定理并选择相应上方支。可去掉坏素及在 \(\mathbb Q\) 上剩余次数大于一的素（后者在 \(K\) 的素理想中密度为零）。这项结论描述固定多项式的分裂检验；原解在不同素处如何选取分支仍有全局约束，如 (7) 的加权乘积。[前稿使用的切博塔廖夫论证](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#18-两侧共同提升的精确理想与根域的阿贝尔交域)
**何时必须用齐所有根。** 若 \(2\) 在模 \(p\) 的阶为 \(e\)，且 \(d_{p-3}\ne0\bmod p\)，可取 \(m=e-2\)。此时当地 Frobenius 的 \(t\mapsto2t\) 在全部标签上传递。若另在某个好素上 \(G\) 的不可约因子次数不全相同，则要得到 \([\lambda]\) 必须使用全部 \(e\) 个根式，即使预先给出 \(B,\zeta_{p^2}\) 也是如此。

为证这一点，在 \(B^\times/B^{\times p}\) 中考虑 \(a_t=[\lambda-2z_t]\) 模去 \([\zeta]\) 后的关系空间。若 \(\sum c_t a_t=h[\zeta]\)，在 \(\lambda\) 上取赋值得 \(\sum c_t=0\)，加上已证的 \(1\le j\le e-2\) 的矩条件。这 \(e-1\) 条 Vandermonde 行独立，核至多是一维，恰容许向量 \((t)_{t\in\mathbb F_p^\times}\) 的倍数（各次幂和为零）。关系空间受 \(\operatorname{Gal}(B/K)\) 的根置换保持。保持这一向量直线的置换只有 \(t\mapsto ct\)，每个这种置换的所有循环长度相同。好素处不同的因子次数给一个具有不同循环长度的 Frobenius，故关系空间只能为零。于是 \(a_t\) 模 \([\zeta]\) 全部独立；由 \(\sum a_t=e[\lambda]\)，表达 \([\lambda]\) 的每一个系数都必须为 \(1/e\)。再由根上传递性，任何来自 \(K\) 的类模 \([\zeta]\) 在这个空间内的系数均须为常数。因此全体根给出的底域线恰由 \([\zeta],[\lambda]\) 张成，而任意真子集仅保留 \([\zeta]\)。

以下分别给出有理素数 \(\ell\equiv1\bmod p\)、\(\zeta\) 的选定约化以及无重因子分解的次数，故能复核精确的最小充分分支数。四个指数均直接满足上述阶和系数条件。

| \(p\) | \(\ell\) | \(\zeta\bmod\ell\) | 因子次数 | 得到 \([\lambda]\) 的最少分支 |
|---|---|---|---|---|
| 5 | 11 | 4 | 1,1,2 | 4 |
| 11 | 23 | 2 | 1,1,2,2,2,2 | 10 |
| 13 | 79 | 18 | 八个 1，一个 4 | 12 |
| 19 | 191 | 52 | 2,2,7,7 | 18 |

[截断恒等式及分解型的精确复核](verify_first_case_complement_moments.py)

### 补因子根的配对及不正则指数上的精确分支数

记 \(n=(p-1)/2\)。根之间有一个在 \(K\) 上定义的对合。对 \(G(z)=0\)，令 \(u=1/z,\ A=1+\zeta u,\ D=\zeta(1-u),\ S=1+\zeta\)。原式除以 \(z^p\) 恰给
\[
 A+D=S,\qquad A^p+D^p=1.
\]
交换 \(A,D\) 得另一根 \(z'=1/u'\)，其中 \(u'=1-\zeta^{-1}-u\)。\(u=0\) 会给 \(A^p+D^p=2\)，故变换没有极点。按前节标签，\(z_t'/\lambda\) 的剩余为 \(-t\theta\)，所以配对无不动点。置 \(V=AD\)，递推
\[
 P_0=2,\quad P_1=S,\quad P_j=SP_{j-1}-VP_{j-2},\qquad H(V)=P_p-1 .
\]
由 \(P_j=A^j+D^j\) 可知 \(H\) 的每个根恰给一对 \(\{t,-t\}\)；递推给 \(\deg H\le n\)，上述 \(n\) 对给出互异的 \(V\)，故等号成立。配对范数也有封闭式
\[
 (\lambda-2z)(\lambda-2z')=\lambda^2+\frac{2\zeta(1+\zeta^2)}{V-\zeta}.
 \tag{13}
\]
这是将 \(u+u'=-\lambda/\zeta,\ uu'=(V-\zeta)/\zeta^2\) 代入左边得到的。式 (13) 在原整数点的指定支上也可直接代入式 (8) 给出的 \(t\) 作剩余域计算，此处 \(t\) 指式 (8) 的坐标。

**配对判据。** 设 \(p\ge7\)。若 \(\operatorname{Gal}(B/K)\) 在 \(n\) 对上二重传递，且含有仅交换一对根、固定其余根的置换，则所有 \(p-1\) 个 \(a_t=[\lambda-2z_t]\) 模 \([\zeta]\) 独立。此时得到 \([\lambda]\) 恰需全部 \(p-1\) 个分支。判据只用二阶当地展开，故对 \(2\) 的乘法阶和高阶 Bernoulli 数均无额外假设。

事实上，任一关系向量 \(c\) 都满足 \(\sum c_t=\sum c_tt=\sum c_tt^2=0\)。首式来自赋值，后两式取前节 \(m=2\)。由传递性，共轭给出每一对的单独交换。将 \(c\) 减去它在这一交换下的像，所得关系的一阶矩给 \(2t(c_t-c_{-t})=0\)。故系数在各对内相等，记为 \(b_U\)，其中 \(U=\{t,-t\}\)。现在 \(\sum_U b_U=0,\ \sum_U b_U t^2=0\)。若有 \(b_{U_0}\ne0\)，将关系在 \(U_0\) 的稳定子下取平均。群阶整除 \((p-1)!\)，可在 \(\mathbb F_p\) 中作此平均。二重传递保证所得向量在其余 \(n-1\) 对上均取同一值 \(b_*=-b_{U_0}/(n-1)\)。各对的 \(t^2\) 恰遍历非零平方，和为零，故二阶矩化为 \((b_{U_0}-b_*)t_0^2=0\)，与 \(p\nmid n\) 矛盾。由此关系空间为零。全根传递性与式 (9) 再给底域 Kummer 子空间恰为 \(\langle[\zeta],[\lambda]\rangle\)，任何真子集仅给 \(\langle[\zeta]\rangle\)（均预先加入 \(\zeta_{p^2}\)）。

下表每格为 \((\ell,\zeta\bmod\ell)\)，依次使 \(H\) 不可约、使 \(H\) 分解成次数 \(1,n-1\) 的两因子、使 \(G\) 恰有一个偶次因子且其次为二。取各好素处的 Frobenius，前两列给出传递性及一个点的稳定子在其余点上的传递性。第三列将 Frobenius 提到所有奇循环长度的公倍数次幂，即得一个对换；因置换保持配对，它必交换同一对的两根。表中 \(\ell\) 均完全分裂于 \(K\)，下附脚本检查约化次数、无重根和各分解条件。

| \(p\) | \(H\) 不可约 | \(H\) 分解为 \(1,n-1\) | 单对交换 | 最少分支 |
|---|---|---|---|---|
| 37 | (593,232) | (1481,1011) | (2221,650) | 36 |
| 59 | (1181,1137) | (4721,3682) | (3187,2154) | 58 |
| 67 | (269,169) | (1609,951) | (1609,1172) | 66 |
| 101 | (8081,6968) | (5051,4261) | (4243,2337) | 100 |
| 103 | (7211,3925) | (2267,261) | (2267,1583) | 102 |
| 131 | (2621,1482) | (12577,6349) | (787,161) | 130 |
| 149 | (13709,6108) | (1193,727) | (1193,727) | 148 |
| 157 | (14759,3028) | (24179,12108) | (11933,1797) | 156 |

表中囊括直至 157 的全部八个不正则素数。脚本逐项检查这个范围内的 Bernoulli 分子，名单也可与 [David Harvey 的计算讲义](https://web.maths.unsw.edu.au/~davidharvey/talks/beeger2021.pdf) 对照。上述最少分支是关于固定根域的精确结论。式 (7) 的加权乘积和式 (8) 的指定根来自同一个整数三元组。怎样利用这一共同来源排除全局点，仍属一般第一情形的缺口。

### 将配对代回原三元组

写 \((a,b,c)=(a_i,a_j,a_k)\)，\(U=a+b=x_k^p,\ W=a+c=x_j^p\)，本节以 \(s=a+b+c\) 记**原坐标**之和。定义
\[
 A_a=a^2-bc,\qquad J_a=bW^2+cU^2
       = (a+b)(a+c)(b+c)-a(b-c)^2.
\]
在 \(\ell^w\parallel C_i\) 的指定支，\(\zeta=-W/U,\ t=a/U\) 均取模 \(\ell^w\)。式 (13) 的另一根与其根式底数满足
\[
 t'=\frac{Wa}{A_a},\qquad \lambda-2t'=-\frac{J_a}{UA_a}\pmod{\ell^w}.
 \tag{14}
\]
直接验证可在有理数上作变换 \((a,b,c)\mapsto(a,-Wb/U,-Uc/W)\)。三个两两和依次为 \(A_a/U,A_a/W,-J_a/(UW)\)。在指定支上变换的后两坐标分别等于 \(\zeta b,c/\zeta\)，故原费马等式仍模 \(\ell^w\) 成立。第一式也由 \(t'=-\zeta t/(\lambda t+\zeta)\) 得到。若 \(\ell\mid A_a,H_i\)，则三个原坐标是单位，令 \(r=b/a\)，有 \(c/a=r^{-1},\ W/U=r^{-1}\)。此处 \(U\) 是单位，由 \(H_i\) 得 \((-W/U)^p=1\)，所以 \(r^p=-1\)，与 \(1+r^p+r^{-p}=0\) 冲突。故 \(A_a\) 与 \(H_i\) 互素。若 \(\ell\mid C_i,J_a\)，式 (14) 使另一根等于 \(\lambda/2\)，与式 (9) 矛盾。在 \(R_i\) 支上 \(a=0\)，而 \(A_a=-bc,\ J_a=bc(b+c)\)，也都是单位。于是
\[
 \gcd(H_i,A_aJ_a)=1,\qquad
 \left(\frac{-J_a/A_a}{\mathfrak C_i}\right)_p
 =\left(\frac{-J_a/A_a}{(W+\zeta U)}\right)_p .                 \tag{15}
\]
这里是按原重数求积的 \(p\) 次剩余符号。因为 \(b+c=x_i^p\)，约掉的 \(\mathfrak R_i\) 上每颗素的符号都为一。左端正是配对后另一支的加权符号，因式 (14) 中 \(U\) 为 \(p\) 次幂。式 (15) 将原来各素处分别选根的问题化为同一有理数的读值。

### 三个配对分母的公共因子及精确重数

置 \(q=ab+bc+ca,\ d=\gcd(s,q)>0,\ M_a=A_a/d\)，循环定义 \(M_b,M_c\)。同时变号、重排后可设 \(a,b>0,\ c=-C,\ \max(a,b)<C<a+b\)，故 \(0<s<\min(a,b)\)。三个 \(A_i\) 均大于 \(s\)：前两个分别为 \(a^2+bC,b^2+aC\)，第三个为 \(C(C-a)+a(C-b)\)。因此 \(M_i>1\)。三个分母满足
\[
 d,\ M_a,\ M_b,\ M_c\ \text{两两互素},\qquad
 \ell\mid M_i\ \Longrightarrow\ \ell\equiv1\bmod 3p^2,\qquad
 M_a-M_b=(a-b)s/d .                                              \tag{16}
\]
在第二情形的[中点范数](SECOND_CASE_MIDPOINT_PHASE_RAY.md#2-整条线的范数及实际重数)中也出现 \(A_i\)。第一情形允许 \(p\mid d\)，并且三个线性和全为整数 \(p\) 次幂。以下同时处理这些差异。

因 \(A_a=as-q\)，有 \(d\mid A_a\)。在 \(\ell\mid A_a\) 处三个坐标均为单位。素数 \(2\) 不出现，因为恰有一个坐标为偶数。若 \(\ell=3\)，费马式迫使三个单位模三相等，故 \(3\mid d\)。由
\[
 (a^2)^p-(bc)^p=b^{2p}+b^pc^p+c^{2p}
\]
右边的三赋值恰为一（两个单位 \(b^p,c^p\) 模三相同，展开即得），左边赋值为 \(v_3(A_a)\)，故 \(v_3(d)=1\)。

设 \(\ell>3,\ w=v_\ell(A_a)\)，则 \(r=b/a,\ c/a\equiv r^{-1}\bmod\ell^w\)。若 \(\ell\ne p\)，原方程给 \(\Phi_3(r^p)=0\bmod\ell^w\)。模 \(\ell\) 的 \(r\) 恰有阶 \(3\) 或 \(3p\)。前者有 \(\Phi_3(r)=0\bmod\ell^w\)（对 \(r^{3p}-1\) 用提幂赋值），故 \(\ell^w\mid s,d\)。后者 \(s\) 是单位，而 \(W/U\equiv r^{-1}\bmod\ell\) 是 \(p\) 次幂，故 \(x_j/x_k\) 的阶为 \(3p^2\)。若 \(\ell=p\)，则模 \(p\) 的 \(r\) 为本原三次根，并且 \((bc/a^2)^p\equiv1\bmod p^{w+1}\)。原方程给 \(\Phi_3(r^p)=0\bmod p^{w+1}\)，提幂赋值再次给 \(\Phi_3(r)=0\bmod p^w\)。故这类因子全归入 \(d\)。最后 \(A_a-A_b=(a-b)s\)，在阶 \(3p\) 的分支 \(a-b,s\) 都是单位。由此得 (16)，并且每个 \(M_i\) 给一颗与三个原坐标及本侧 \(H_i\) 互素的不同素数。因为总有一对 \(a-b\) 是 \(p\) 单位，(16) 还给出 \(p^2\mid s/d\)。

**公共因子的重数。** 对 \(\ell\mid d,\ \ell>3\)，有精确式
\[
 v_\ell(s)=
 \begin{cases}
 2v_\ell(d)+v_\ell(p-1),&p\equiv1\bmod3,\\
 v_\ell(d),&p\equiv2\bmod3 .
 \end{cases}
 \qquad
 3\mid d\ \Longrightarrow\ v_3(s)=1+v_3(p-1).                    \tag{17}
\]
取 \(r=b/a,\ \sigma=s/a,\ f(X)=1+X^p-(1+X)^p\)。由原方程及 \(\ell\mid s\)，用奇素数的提幂赋值于 \(1+r\) 和 \(1+r-\sigma\)，得 \(v_\ell(s)=v_\ell(f(r)/p)\)，包括 \(\ell=p\)。当 \(\ell>3\) 时，取本原三次根 \(\omega\in\mathbb Z_\ell\) 与 \(r\) 同剩余，置 \(\delta=r-\omega\)。有 \(f(\omega)=0\)。若 \(p\equiv2\bmod3\)，一次系数 \(f'(\omega)/p=\omega-\omega^2\) 为单位。若 \(p\equiv1\bmod3\)，一次项消失，二次系数为 \(-(p-1)/2\)。所有 \(k\ge2\) 的系数均为 \(\binom pk/p\) 乘整元素，且 \(\binom pk/p=(p-1)\binom{p-2}{k-2}/(k(k-1))\)。因 \(\ell\ge7,\ k\ge3\) 时 \(v_\ell(k(k-1))< k-2\)，高次项比所保留的首项赋值严格更大。又 \(q/a^2=(1+r)\sigma-(1+r+r^2)\)，故 \(v_\ell(d)=v_\ell(\delta)\)。以上给 (17) 的两支。若 \(\ell=3\)，则 \(r=1\bmod3\)。在 \(1\) 处展开，常数 \(f(1)/p=(2-2^p)/p\) 的三赋值为 \(1+v_3(p-1)\)，一次系数 \(1-2^{p-1}\) 有相同赋值。对 \(k\ge2\) 有 \(k-v_3(k(k-1))\ge2\)，故所有余项的赋值严格更高。

特别地，\(p\equiv1\bmod3\) 时 \(d^2\mid s\)，而 \(p\equiv2\bmod3\) 时 \(\gcd(d,s/d)=1\)。另一方面 \(s=a+x_i^p=x_i(x_i^{p-1}-R_i)\)，所以每颗 \(\ell\mid x_i\) 在 \(s\) 中的赋值恰为 \(v_\ell(x_i)\)。各 \(x_i\) 两两互素且与 \(d\) 互素。这给前一分支的整数大小约束 \(d^2|x_1x_2x_3|\le s\)。

**当 \(p\mid d\) 时联系原余因子。** 此时 \(p\equiv1\bmod3\)。记 \(h=v_p(d),\ r=b/a,\ \omega\equiv r\bmod p\) 如上。对任一有序对 \(a,b\)，令 \(R_a,R_b\) 为原非线性余因子。则
\[
 v_p(s)=2h,\qquad v_p(R_b-R_a)=h-1,\qquad v_p(M_b-M_a)=h,
\]
\[
 \frac{s}{a}\equiv
 \frac{\omega^2}{2(p-1)}
       \bigl(p\log(R_b/R_a)\bigr)^2\pmod{p^{3h}} .                  \tag{18}
\]
事实上 \(\sigma=s/a=(p-1)\delta^2/2+O(p^{3h})\)，由
\(0=f(r)+p(1+r)^{p-1}\sigma+O(p\sigma^2)\) 及 \((1+\omega)^{p-1}=1\) 得到。这里 \(p\ge7\)，展开到二阶的余项除以 \(p\) 后仍在 \(p^{3h}\) 内。又 \(R_a^p=a^{p-1}/(1-s/a)\)，故
\[
 p\log(R_b/R_a)=(p-1)\delta/\omega+O(p^{2h}).
\]
代回即得 (18)，第三个赋值由 (16) 得出。原余因子均为 \(1\bmod p^2\)，所以 \(h\ge3\)。三个 \(M_i\) 的两两差均恰有赋值 \(h\)，故至少两个 \(M_i\not\equiv1\bmod p^{h+1}\)。每个这样的 \(M_i\) 都有一颗真实素数 \(\ell\) 满足 \(2\le v_p(\ell-1)\le h-v_p(v_\ell(M_i))\)，否则逐项乘积会给 \(M_i\equiv1\bmod p^{h+1}\)。式 (18) 将这些乘积的差与原余因子的首个不相同的数字联系起来。一般原三元组仍须约束式 (15) 中分子的字符，或以这些不同支撑上的读值推出矛盾。
### 用原余因子的比值读出三个配对分母

进一步对坐标倒数使用负指数 \(-p\)，可在 (17) 中同时确定 \(q=ab+bc+ca\) 的赋值，得到 \(d^3\mid sq\) 及商在每颗 \(\ell\mid d\) 的精确赋值。实际整数点的 \(p\mid d\) 分支已由小阶引理排除。[双侧公式 (7)–(8)](FIRST_CASE_CYCLIC_CUBIC_UNITS.md)

式 (16) 的每一颗新素数都同时检测另外两组原余因子。令
\[
 n_p=\begin{cases}p^2,&p\equiv1\bmod3,\\3p^2,&p\equiv2\bmod3,\end{cases}
\]
并记 \(\Phi_n^{\rm h}\) 为齐次圆分多项式。则有整数等式
\[
 \gcd\big(A_a,\Phi_{n_p}^{\rm h}(R_b,R_c)\big)
      =p^{\mathbf1_{p\mid d}}\,M_a .                              \tag{19}
\]
特别地，存在三颗两两不同、与 \(abc\) 互素的素数，分别使另外两组原余因子之比的阶**恰为** \(n_p\)。这些素数均为 \(1\bmod3p^2\)。

证明用到同一对整数的和与差。\(J_a=bW^2+cU^2\)，而
\[
 bW^2-cU^2=(b-c)A_a .
\]
故在 \(A_a\) 上有 \(R_b/R_c=(x_j/x_k)^{-2p-1}\)，因为 \(b=-x_jR_b,\ c=-x_kR_c\)。这里各分母可逆：若 \(\ell\mid A_a,U\)，则 \(b=-a,\ c=-a\bmod\ell\)，违背原方程；对 \(W\) 同理。在 \(\ell^w\parallel M_a\) 上，\(y=x_j/x_k\) 的模 \(\ell\) 阶为 \(3p^2\)，且 \(y^p\equiv r^{-1}\bmod\ell^w\) 以及 \(\Phi_3(r^p)\equiv0\bmod\ell^w\) 保证 \(y^{3p^2}=1\bmod\ell^w\)。因而 \(R_b/R_c\) 到原重数仍有阶 \(n_p\)，其它圆分因子模 \(\ell\) 均非零。若 \(\ell\mid d,\ \ell\ne3,p\)，则 \(r\) 的阶降为三，\(y\) 的阶整除 \(3p\)，不能贡献。若 \(3\mid d\)，模三亦无 \(p^2\) 阶元，去掉指标中的三因子再约化可知没有贡献。最后，若 \(p\mid d\)，则 \(n_p=p^2,\ R_b/R_c\equiv1\bmod p\)，提幂赋值给 \(\Phi_{p^2}^{\rm h}(R_b,R_c)\) 恰有一个 \(p\)。证毕。

式 (19) 还有保留重数的字符形式。取 \(F=\mathbb Q(\eta)\)，\(\eta\) 为本原 \(3p^2\) 次单位根。在每颗 \(\ell^w\parallel M_a\) 上选 \(\eta\equiv x_j/x_k\bmod\ell\) 的唯一素理想，以原重数相乘成 \(\mathfrak M_a\)。记 \(\zeta_{p^k}=\eta^{3p^{2-k}}\)，则
\[
 \left(\frac{R_b/R_c}{\mathfrak M_a}\right)_{p^k}
    =\zeta_{p^k}^{-(2p+1)(M_a-1)/(3p^2)},\qquad k=1,2 .           \tag{20}
\]
按 Euler 判据在每颗剩余次数一的素上取幂即可。求积时 \(\sum w(\ell-1)/(3p^2)\equiv(M_a-1)/(3p^2)\bmod p^2\)。例如在式 (18) 的 \(h=3\) 分支，至少两个不同的 \(\mathfrak M_a\) 给出非平凡的 \(p^2\) 次符号，读的是各自另两组原余因子之比。模 \(p^2\) 的非平凡性只由整数 \(M_a\) 决定，无须猜测哪颗素的重数可约去。

**两个圆分值的商。** 式 (19) 还可区分两种重数。置
\[
 B_x=\Phi_{3p^2}^{\rm h}(x_j,x_k),\quad B_R=\Phi_{n_p}^{\rm h}(R_b,R_c),
 \quad k=\eta^p,\quad \omega=k^p,\quad
 D_p=1-p\omega^2+k(\omega-p\omega^2).
\]
则 \(M_a\) 整除两个整数，并且
\[
 \gcd(M_a,B_x/M_a)=1,\qquad
 \gcd(M_a,B_R/M_a)\mid
     \left|N_{\mathbb Q(k)/\mathbb Q}D_p\right| .                   \tag{21}
\]
右端非零。若 \(D_p=0\)，则 \(k\in\mathbb Q(\omega)\)，但 \(k\) 的阶为 \(3p\)，而 \(\mathbb Q(\omega)\) 仅含六次单位根。

为核对 (21)，固定 \(\ell^w\parallel M_a\) 的上述嵌入，置 \(r=b/a,\ z=c/a\)。在 \(\mathbb Z_\ell\) 中于 \((r_0,z_0)=(k^{-1},k)\) 附近解 \(1+r^p+z^p=0\)，再解 \(y^p=(1+z)/(1+r)\)，\(y(r_0)=\eta\)。两式关于待求量的导数均为单位，故有以 \(r-r_0\) 为参数、系数整的展开；在实际点 \(y=x_j/x_k\)。在中心 \(z'=-k^{2-2p}\)，故 \(1-rz\) 的导数为 \(k(\omega-1)\)，是单位。这给出 \(v_\ell(r-r_0)=w\)。另外在中心有
\[
 p\,y'/y=-k(1+k\omega)/(1+k),\qquad
 p\,\rho'/\rho=kD_p/(1+k),\qquad \rho=(r/z)/y .
\]
第一式为单位，因为 \(k\omega\) 的剩余阶为奇数。于是 \(v_\ell(y-\eta)=w\)，确给 \(B_x\) 的全部赋值。在实际点 \(\rho=R_b/R_c\)，其中心值 \(\rho_0=\eta^{-2p-1}\)。其它本原根与它模 \(\ell\) 不同，所以 \(v_\ell(B_R)=v_\ell(\rho-\rho_0)\)。由一次展开还有
\[
 \min\{w,v_\ell(B_R)-w\}=\min\{w,v_\ell(D_p)\}.
\]
在每颗选定的素上取值后即得 (21)。因此同一批 \(M_a\) 素在侧根圆分值中完全保留原重数，在原余因子的圆分值中，可能多出来的重数与原重数的公共部分由只依赖 \(p\) 的整数控制。

在例外素数的筛选中，第三个线性幂还要求 \((b+c)/(a+b)=(1+k^2)/(1+k)\bmod\ell\) 为 \(p\) 次幂。例如 \(p=5,7,11,13\) 时，直接用 \(\Phi_{3p}(X)\) 与 \(1-pX^{2p}+X(X^p-pX^{2p})\) 的结式计算 (21) 的范数，分解后满足 \(\ell\equiv1\bmod3p^2\) 的只剩 \(p=11,\ell=4283401\)。在这颗素上 \(\omega=147235,4136165\)；两种情形分别由 \(D_p=0\) 唯一确定 \(k\)，均有 \(((1+k^2)/(1+k))^{(\ell-1)/11}=352484\ne1\bmod\ell\)。故这四个指数的 \(M_a\) 在两种圆分值内都与商互素。一般指数的判别式界及第三个线性幂筛选同样有效。

[式 (14) 及式 (16) 至 (21) 的局部整数复核](verify_first_case_complement_branches.py)
