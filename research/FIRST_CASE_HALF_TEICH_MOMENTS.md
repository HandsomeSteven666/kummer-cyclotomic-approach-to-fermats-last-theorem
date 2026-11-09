# 第一情形的进位矩、短区间多项式与连续块上界

取奇素数 \(p\ge7\)，设 \(\omega\) 为 Teichmüller 提升，\(B_m^\ast=B_{1,\omega^{-m}}=p^{-1}\sum_{a=1}^{p-1}a\omega(a)^{-m}\)。对奇 \(3\le m\le p-2\)，[负类群分量阶数公式](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md)使 \(p^2\mid |A_m|\) 等价于 \(B_m^\ast\equiv0\bmod p^2\)。上一轮[连续二次整除](FIRST_CASE_CLASS_SQUARE_BLOCK.md)给出从 \(m=3\) 起的 21 或 102 项必要条件。本页把这些项转成显式短区间多项式条件，并给出一个统一的上界。进位和与经典 Voronoi 型同余有关，下面直接从剩余置换证明所需的精确等式。[Voronoi 型同余背景](https://doi.org/10.1016/S0166-218X(00)00184-0)

## 1. 精确进位矩与原根检验

置 \(h=(p-1)/2\)。对整数 \(b\ge2,\ p\nmid b\)，令
\[
 W_b(a)=b-1-2\lfloor ba/p\rfloor,\qquad
 M_{b,m}=\sum_{a=1}^{h}W_b(a)\omega(a)^{-m}.
\]
对每个奇 \(m\) 有精确等式
\[
 M_{b,m}=(\omega(b)^m-b)B_m^\ast. \tag{1}
\]
确实，把广义 Bernoulli 的求和变量替换为 \(ba-p\lfloor ba/p\rfloor\)，得
\[
 (\omega(b)^m-b)B_m^\ast
 =-\sum_{a=1}^{p-1}\lfloor ba/p\rfloor\,\omega(a)^{-m}.
\]
将 \(a,p-a\) 配对，利用 \(\lfloor b(p-a)/p\rfloor=b-1-\lfloor ba/p\rfloor\)，便得 (1)。若 \(b\) 是模 \(p\) 原根且 \(3\le m\le p-2\)，右边的乘子模 \(p\) 非零。因此 \(M_{b,m}\equiv0\bmod p^2\) 和该分量的二次整除完全等价。这给出一个单底数的无遗漏检验。

对 \(b=2\)，\(W_2(a)=1\)，于是 \(M_{2,m}=S_m=\sum_{a=1}^h\omega(a)^{-m}\)。若 \(2^{p-1}\equiv1\bmod p^2\)，则 \(2\equiv\omega(2)\bmod p^2\)。当 \(m\equiv1\bmod\operatorname{ord}_p(2)\) 时，(1) 的乘子模 \(p^2\) 已为零，故不能反推 \(B_m^\ast\equiv0\bmod p^2\)。例如 \(p=1093\) 时，\(m=365,729\) 的半区间矩模 \(p^2\) 为零，但两个 \(B_m^\ast\) 甚至模 \(p\) 非零。若检验的范围是 \(m=3,5,\ldots,2r+1\)，且 \(p\ge 2^r\)，这种遗漏不会出现。否则存在 \(m-1\le2r\) 使 \(p^2\mid 2^{m-1}-1\)，与 \(0<2^{m-1}-1<p^2\) 矛盾。

## 2. 半区间多项式的第二位

设 \(2r+1\le p-4\)，并假设 \(B_m^\ast\equiv0\bmod p^2\) 对 \(m=3,5,\ldots,2r+1\) 成立，同时 \(2^{p-1}\equiv1\bmod p^2\)。置
\[
 A(X)=\prod_{a=1}^{h}(1-X/\omega(a)).
\]
正负 Teichmüller 根成对，因此 \(A(X)A(-X)=1-X^{p-1}\)，且所有 \(2\le m\le p-3\) 的偶数 \(S_m\) 都为零。第一权重须单独处理：\(pB_1^\ast\equiv-1\bmod p\)，由 (1) 得 \(S_1\in p\mathbb Z_p\)。更精确地，若 \(q_2^{(2)}=(2^{p-1}-1)/p^2\bmod p\)，则
\[
 S_1\equiv-2p q_2^{(2)}\pmod{p^2}.
\]
这来自 \(\omega(2)\equiv 2^{p^2}=2(2^{p-1})^{p+1}\bmod p^3\)。已知的底数 2 必要同余不强制 \(q_2^{(2)}=0\)。

用 \(\log A=-\sum_{m\ge1}S_mX^m/m\)，在次数至多 \(2r+2<p\) 截断。所有 \(m=2,\ldots,2r+2\) 的矩都为零模 \(p^2\)，而 \(S_1^2\equiv0\bmod p^2\)，故
\[
 A(X)\equiv1+2p q_2^{(2)}X\pmod{(p^2,X^{2r+3})}. \tag{2}
\]
若再有 \(p\ge2^r\)，则在底数 2 同余下，(2) 与整个奇权重块的二次整除等价。反向使用截断对数和第 1 节的单位乘子。

模 \(p\) 的 \(A\) 有根 \(1,\ldots,h\)，满足 \(A(h+1-X)=(-1)^h A(X)\)。由 (2)，其导数在 \(0,h+1\) 都有至少 \(2r+2\) 重零点，而导数非零且次数 \(h-1\)。因此 \(4r+4\le h-1\)，即 \(p\ge 8r+11\)。下一节得到更强上界。

## 3. 六分之一区间与更强上界

在 \(1\le a\le h\) 上，直接按 \(a<p/6\)、\(p/6<a<p/3\)、\(p/3<a<p/2\) 分段，得
\[
 W_6(a)-W_3(a)-W_2(a)=2\,\mathbf 1_{a<p/6}.
\]
因此若 \(H=\lfloor p/6\rfloor\)，\(S^{(6)}_m=\sum_{a=1}^H\omega(a)^{-m}\)，则
\[
 2S^{(6)}_m
 =(\omega(6)^m-\omega(3)^m-\omega(2)^m-1)B_m^\ast.
 \tag{3}
\]
假定上述连续块整除，再假定 \(2^{p-1}\equiv3^{p-1}\equiv1\bmod p^2\)，这两条均为[第一情形必要条件](FIRST_CASE_FOURTH_TEICH_LIFT.md)。式 (3) 给 \(S^{(6)}_m\equiv0\bmod p^2\) 对每个奇 \(3\le m\le2r+1\) 成立，且 \(S^{(6)}_1\equiv0\bmod p\)。后一条用 \(\omega(6)=\omega(2)\omega(3)\) 及 \(v_p(B_1^\ast)=-1\)。

设 \(P(X)=\prod_{a=1}^{H}(1-X/\omega(a))\)。从
\(\log(P(X)/P(-X))=-2\sum_{m\ \mathrm{奇}} S^{(6)}_m X^m/m\) 得到精确的第二位约束
\[
 P(X)-P(-X)
 \equiv -2S^{(6)}_1X\,P(-X)
 \pmod{(p^2,X^{2r+3})}. \tag{4}
\]
特别地，模 \(p\) 的差多项式有至少 \(2r+3\) 重的原点零点。差多项式非零，因为 \(P(X)\) 与 \(P(-X)\) 的根集 \(\{1,\ldots,H\}\) 和 \(\{-1,\ldots,-H\}\) 互不相交且非空。差多项式是奇式，故次数至多不超过 \(H\) 的最大奇数。于是
\[
 \boxed{\qquad 2r+3\le H-\mathbf 1_{H\text{ 为偶数}},
 \qquad p\ge12r+18. \qquad}
\]
因此，在底数 2 和 3 的第一情形同余下，指定的连续块至多有 \((p-18)/12\) 项。模 \(p\) 的度数上界其实只需要块的第一位消失，二次整除的额外信息保留在 (2)、(4) 的第二位。

## 4. 核验与边界

[复算程序](first_case_half_teich_moment_checks.py)以整数模 \(p^3\) 的幂独立构造 Teichmüller 根，核对 (1)、半区间乘积、Newton 恒等式和 (3) 的进位权重。另核验 \(1093,3511\) 的第一权重确有非零第二位，以及 \(1093\) 的两个底数 2 遗漏权重。[复算证书](first_case_half_teich_moment_checks.json)

上界仍随 \(p\) 线性增长，尚不能与上一轮的固定块或平方根量级的密度下界形成一般矛盾。这里未扩大已证指数范围。进一步加强上界需利用 (4) 的第二位或其他费马约束。
