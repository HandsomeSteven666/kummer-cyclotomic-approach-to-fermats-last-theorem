# 底数 127 所需的五个复合 Pollaczek 分母

设 \(p\) 为奇素数，满足第一情形的底二 Wieferich 必要条件 \(2^{p-1}=1\bmod p^2\)。对于
\[
 n\in\{57,58,60,62,63\},\qquad
 \Omega=\{1,2,\ldots,30\}\cup\{32\},
\]
若 Granville–Monagan 定理 4(a) 的整组 \(2\varphi(n)\) 行在 \(t\in\mathbf F_p^\times\) 处列秩小于 \(\varphi(n)\)，则
\[
                          \operatorname{ord}_p(t)\in\Omega.                 \tag{1}
\]
以下给出五组完整的整数证书。由已发表的 \(n\le56\) 结果和另稿的 \(n=59,61\) 证书，这覆盖底数 \(127=2\cdot63+1\) 的剩余复合分母。[Granville–Monagan，印刷页 343–344](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=16) · [素分母 \(59,61\) 的复算](verify_first_case_pollaczek_large_prime_denominators.py) · [Suzuki 原文](https://projecteuclid.org/journals/proceedings-of-the-japan-academy-series-a-mathematical-sciences/volume-70/issue-7/On-the-generalized-Wieferich-criteria/10.3792/pjaa.70.230.pdf)

## 1. 从三个子式到两个整数

对 \(U_n=\{1\le b<n:(b,n)=1\}\)，按递增顺序取行列。以 \(m=b\) 的行组成首块 \(H\)。任取 \(b_0\in U_n\)，将其中标号 \(b_0\) 的行换成模数 \(m=n+b_0\) 的对应尾行，得 \(H_{b_0}\)。各首行的条目为 \(T^{\alpha(j,n,b)-1}\)，各尾行的条目为 \(T^{\alpha(j,n,n+b)-2}\)，其中 \(\alpha\) 表示最小正代表。这是从 Granville–Monagan 齐次等式逐行除以 \(t\) 或 \(t^2\) 得到的两类行。因 \(t\ne0\)，整组列秩亏蕴含每一个上述子式取值为零。[子式定义、次数及整数重建](FIRST_CASE_COMMON_FACTORS_OF_THE_TWO_POLLACZEK_MINORS.md)

记任一子式的行列式为 \(D(T)\)。首行达到最大次时其列标 \(j\ge b\)，尾行达到最大次时 \(j=b\)，故能同时达到各行最大次的置换仅为 \(j=b\)。同理最低次仅由 \(j=n-b\) 达到，所以 \(D\) 首一且常数项为单位。每一行均有 \(\alpha(j,n,m)+\alpha(n-j,n,m)=m+1\)。反排各列，得 \(D\) 与它的系数逆序多项式相差符号。

用整数精确长除法从 \(D\) 中除尽全部 \(\Phi_q,\ q\in\Omega\)，记商为 \(C\)。若 \(\operatorname{ord}_p(t)\notin\Omega\)，任何被除去的因子在 \(t\) 处都非零。事实上 \(\Phi_q\bmod p\) 的根阶为 \(q/p^{v_p(q)}\)，而 \(\Omega\) 对正因数封闭。归一化后 \(C\) 仍首一、常数项为单位，且 \(\pm1\) 已非其根。逆序对称关系于是强制 \(\deg C=2d\) 为偶数且系数正向、反向相同：反对称蕴含 \(C(1)=0\)，奇次数的对称式蕴含 \(C(-1)=0\)。存在唯一的 \(c\in\mathbf Z[Z]\) 使
\[
                           C(T)=T^d c(T+T^{-1}).
\]
可在整系数环用 \(L_0=2,L_1=Z,L_{i+1}=ZL_i-L_{i-1}\) 得到 \(c=C_d+\sum_{i=1}^d C_{d+i}L_i\)。

对三个子式 \(H,H_u,H_v\) 得到 \(a,c_u,c_v\)。当整组秩亏而 \(\operatorname{ord}_p(t)\notin\Omega\)，模 \(p\) 时 \(a,c_u,c_v\) 都在 \(z=t+t^{-1}\) 消失，因此
\[
 p\mid I_n=\gcd\bigl(|\operatorname{Res}(a,c_u)|,\ 
                       |\operatorname{Res}(a,c_v)|\bigr).                    \tag{2}
\]
两个结式都直接在 \(\mathbf Z\) 计算。\(n=63\) 时要换的两行是 \(b=62,31\)，对应首块中两个被 \(31\) 整除的模数。此处 \(\Phi_{31}\) 全程保留在原来的多项式运算中。

## 2. 整数证书【本稿计算】

位数均为二进制位数。最后一列为 \(I_n\) 的最大素因子。

| \(n\) | \(u,v\) | 三个迹多项式的次数 | 两个结式的位数 | \(I_n\) 位数 | 最大素因子 |
|---:|:---|:---|:---|---:|---:|
| 57 | 1, 56 | 297,310,341 | 20626,22055 | 212 | 83701 |
| 58 | 1, 57 | 282,309,306 | 17724,17946 | 307 | 42676875557 |
| 60 | 1, 59 | 207,235,224 | 5797,5681 | 96 | 139 |
| 62 | 1, 61 | 336,352,364 | 22576,23315 | 303 | 24368941 |
| 63 | 62, 31 | 371,391,401 | 27066,27260 | 270 | 211 |

各整数的素因子分解为
\[
\begin{aligned}
I_{57}={}&3^{33}7^7(13\cdot19\cdot73\cdot97\cdot109\cdot163\cdot487\cdot757\cdot83701)^2,\\
I_{58}={}&2^{159}3^5 5^2 7^2 43^6(127\cdot173\cdot17837\cdot71317\cdot117517\cdot42676875557),\\
I_{60}={}&2^4 5^4 7^6 (13\cdot17\cdot23\cdot41)\,109^4\,113\,139^2,\\
I_{62}={}&2^{36}3^{22}5^{10}7^6 11^4 13^2 31^5 41^9
             (67\cdot151\cdot251\cdot13591\cdot85711\cdot2302381\cdot24368941),\\
I_{63}={}&2^{38}5^9 7^{18}13^2 19^{10}
             (37\cdot67\cdot109\cdot127\cdot163\cdot181\cdot193\cdot211)^2 .
\end{aligned}
\]
复算程序先将各积同 (2) 的实际整数核等，再对上列每个底数试除到整数平方根证明其素性。最后用模平方的二进制幂计算独立核实，每个奇素因子 \(r\) 均满足 \(2^{r-1}\ne1\bmod r^2\)。这与 (2) 及 \(p\) 的底二条件矛盾，证明 (1)。[五项证书与逐素核验程序](verify_first_case_pollaczek_composite_denominators_for_127.py)

~~~powershell
python research/verify_first_case_pollaczek_composite_denominators_for_127.py
~~~

