# 第一情形必有有限特征的共同首败分母

设 \(a^p+b^p+c^p=0\) 是第一情形的原始非零整数解，\(p\) 是奇素数，\(p\nmid abc\)。取 \(t=-a/c\bmod p\)，\(O=\{t,1-t,1/t,1/(1-t),-t/(1-t),-(1-t)/t\}\)。称底数 \(r\) 在坐标 \(s\) 上共振，是指 \(s^{r-1}=1\)。本文使用自然对数。以下定理均为本稿推导，所用外部引理逐项列出。

**定理 1。** 对每个可能的第一情形指数 \(p\)，在 \(Y=100(\log p)^2\) 以下的全部素数中，超过三分之二的素数 \(r\) 同时满足 \(q_p(r)\ne0\) 和至少一个 \(s\in O\) 不共振。因此整个轨道上确有首个非零 Granville–Monagan 导数分母 \(N\)，且
\[
       4\le N<50(\log p)^2,\qquad p\mid I_N .
\]
若六个坐标互异，必有 \(p^2\mid I_N\)。在三点轨道还存在 \(4\le m<50(\log p)^2\) 满足 \(p\mid F_m(2)\)。这里 \(I_n\) 是特征零混合矩阵的正整数特化证书，\(F_n\) 是普通矩阵首一的尾子式。既有 \(n\le135\) 的有限检验保证素底数 \(r\le271\) 的费马商全为零，其对单个首败参数的结论带有乘法阶限制。[全分母特化及平方整除，§4](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md) · [原点的有限前缀，§§4–6](FIRST_CASE_THREE_ORDERS_AND_GENERALIZED_WIEFERICH_BASES.md)

第一情形六点轨道令 \(n\) 为共同首个非零导数分母。满足 [(L1)](FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md#commuting-lerch-sums-beyond-twice-the-first-denominator) 的 \(w\ge0\) 将加权 Bernoulli 和的全消失推到 \(2n+w\)；同一范围内凡非全轨道共振的素底数，费马商均为零。

## 1. 验证到同一个原点的传递

记 \(W_{j,m}(s)\) 为 \(e^{jX}/(1-se^{mX})\) 在零点的 \(p-2\) 阶导数，取模 \(p\)。Granville–Monagan 的引理 7 把实际轨道的每个成员放入 \(H_p^*\)，并使任意有序对满足混合行的前提。其引理 18 对任一奇素数 \(r<p\) 都给出
\[
 q_p(r)\ne0,\quad s^{r-1}\ne1
 \quad\Longrightarrow\quad
 W_{j,m}(s)\ne0\text{ 对某个 }m\le(r-1)/2,\ 0\le j<m.                 \tag{1}
\]
这是引理 18 取 \(n=(r+1)/2\) 的逆否命题。定理 3 给出所有 \(m\le3\) 的消失。对这样的 \(s\) 可在该坐标取最小 \(m_s\)，由定理 4(a) 得 \(F_{m_s}(s)=0\bmod p\)。要使用定理 4(b) 的所有混合行，则对**整条轨道**取最小 \(N\)。此时所有较小分母在全部坐标消失，承载 \(N\) 的任一坐标的实际导数向量使加行矩阵降秩。全分母特化定理给 \(p\mid I_N\)。六元轨道时，承载点及其倒数是两个不同的几何坏点，余秩计数给 \(p^2\mid I_N\)。[Granville–Monagan，引理 7、18，定理 3、4](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf) · [余秩计数](FIRST_CASE_CORANK_WEIGHTED_SPECIALIZATION_OF_THE_MIXED_MATRIX.md)

置三个逆对的乘法阶为 \(u,v,w\)，重新排列使 \(u\le v\le w\)，置 \(D=\operatorname{lcm}(2,u,v,w)\)。任两对的代表连同 \(-1\) 生成第三对，因为原来的三个代表是 \(t,1-t,-t/(1-t)\)。原等式给 \(t,1-t\) 的 Teichmüller 提升在模 \(p^2\) 相加为一。在 \(\mathbf Q(\zeta_D)\) 中取约化为它们的单位根 \(A,B\)，则
\[
        p^2\mid N_{\mathbf Q(\zeta_D)/\mathbf Q}(1-A-B),\qquad
        2\log p\le\varphi(D)\log3\le D\log3 .                         \tag{2}
\]
该范数非零，因为复数中的 \(A+B=1\) 迫使 \(A^2-A+1=0\)，原文引理 13 排除了这样的原点。每个共轭的模至多三，而 \(p\) 在此域全分裂。对奇素数 \(r\)，整条轨道共振等价于 \(D\mid r-1\)。若有两个逆对共振，包含 \(-1\) 的 \(\mu_{r-1}\) 也包含第三对。在三点轨道 \(\{-1,2,1/2\}\)，整轨道不共振时 \(2,1/2\) 均不共振。[三个阶与模 \(p^2\) 提升](FIRST_CASE_THREE_ORDERS_AND_GENERALIZED_WIEFERICH_BASES.md)

## 2. 带常数的素底数计数

写 \(L=\log p,\ h=\log(10L),\ k=\lfloor L/h\rfloor\)。项目已证明的 \(p>1890497025391940893463742561400970\) 给 \(L>75\)。故 \(Y=(10L)^2<p,\ k\ge1,\ Y^k\le p^2\)。设 \(V\) 是 \(r\le Y\) 中费马商为零的素数个数。若 \(V>0\)，从这 \(V\) 个素数可重复地选取 \(k\) 个因子，唯一分解给出 \(\binom{V+k-1}{k}\) 个不同正整数。它们都小于 \(p^2\)（因子均小于 \(p\)），其模 \(p^2\) 类均在阶 \(p-1\) 的 Teichmüller 子群。于是
\[
       V\le (k!)^{1/k}e^{L/k}\le \tfrac{k+1}{2}e^{L/k}.
\]
再用 \(\pi(Y)>Y/\log Y,\ L/k\le h+h^2/(L-h)\)，得到
\[
 \frac V{\pi(Y)}\le\frac{1+h/L}{10}\exp\!\left(\frac{h^2}{L-h}\right)<0.213 .
\]
末式用 \(h/L<0.09,\ h^2/(L-h)<2/3\)。在 \(L=75\) 直接成立，此后前一比值递减；后一比值的导数符号为 \(2-h-h/L<0\)。由式 (2)，整条轨道共振的奇素数的比例至多 \(Y/(D\pi(Y))\le h\log3/L<0.099\)。素数 \(2\) 已因 Wieferich 条件计入 \(V\)。两类并集比例小于三分之一。将余下底数代入 (1) 便证得定理 1。在三点轨道取 \(s=2\) 自己的最小分母 \(m\)，可用整数 \(0<|F_m(2)|\le4^{2m^2}\)。[Rosser–Schoenfeld，推论 1，式 (3.5)](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=6) · [尾子式在 2 处的界](FIRST_CASE_POLLACZEK_MINORS_AND_THE_LEAST_NONWIEFERICH_BASE.md)

## 3. 同时作用于每个坐标的小素数

**定理 2。** 固定 \(A>\kappa=5977/3276\)，置 \(Y=(\log p)^A\)。在每个充分大的假想指数上，至少 \((3/4-o(1))\pi(Y)\) 个素数 \(r\le Y\) 同时满足 \(q_p(r)\ne0\)，且在六元轨道的**每一个**坐标都不共振。三点轨道对 \(2,1/2\) 的相应比例为 \(1-o(1)\)。这批素底数取得的不同费马商值数至少为 \(Y^{1/\kappa-1/A-o(1)}\)。因此六个坐标各有自己的普通失败分母 \(m_s<Y/2\)，整条轨道的共同首败 \(N<Y/2\)。

先证费马商的统一纤维界。固定 \(\kappa<\beta<\min(2,A)\)，令 \(K=\lfloor p^\beta\rfloor,\ G=\ker q_p\subset(\mathbf Z/p^2)^\times\)。对每个乘法陪集 \(cG\)，
\[
             \#\{1\le m\le K:[m]\in cG\}\ll_\beta K/p .                \tag{3}
\]
说明文献中的输入与指数计算。BFKS 引理 8 对任意陪集成立，取群大小 \(p-1\)，令 \(Z\le p^{2+\xi}/K\)，其中固定 \(\xi>0\) 可任意取小。记 \(M(w)\) 为该引理的重数，\(N_*(Z)\) 计 \(gx=y\bmod p^2,\ g\in G,\ 0<|x|,|y|\le Z\)。有 \(\sum M\ll Zp,\ \sum M^2=(p-1)N_*(Z)\)。正交性给 \(\sum_w|\sum_{g\in cG} e^{2\pi i gw/p^2}|^4=p^2 E(G)\)，与 \(c\) 无关。Hölder 不等式使引理 8 的余项至多常数乘
\[
   \frac{K}{p^3}\big[(Zp)^2\,p N_*(Z)\,p^2E(G)\big]^{1/4}.
\]
Shkredov–Solodkova–Vyugin 定理 24 给 \(E(G)\le p^{32/13+o(1)}\)。BFKS 引理 9 取 \(\nu=6\) 给 \(N_*(Z)\le (Zp^{1/84}+Z^2p^{-1/6})p^{o(1)}\)。因 \(2-\kappa<5/28=1/6+1/84\)，可取 \(\xi\) 使第一项占优。将余项除以 \(K/p\)，取四次幂，得到至多 \(p^{3+32/13+1/84-3\beta+3\xi+o(1)}\)。因 \(3\kappa=3+32/13+1/84\)，式 (3) 成立。若单用 BFKS 第 6 节的旧四阶矩，则同证给 \(\kappa=463/252\)。[BFKS，引理 8、9 及式 (8)–(12)](https://www.ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf#page=6) · [Shkredov–Solodkova–Vyugin，定理 24、28](https://arxiv.org/pdf/1302.3839#page=16)

设 \(V_\lambda\) 个素数 \(r\le Y\) 满足 \(q_p(r)=\lambda\)，取 \(j=\lfloor\log K/\log Y\rfloor\)。这些素数的 \(j\) 重乘积在 \(K\) 以下，都落于 \(q_p=j\lambda\) 的同一陪集。若 \(V_\lambda>0\)，唯一分解和 (3) 给 \((V_\lambda/j)^j\le \binom{V_\lambda+j-1}{j}\ll K/p\)。因此
\[
  V_\lambda\le Y^{1/A+1-1/\beta+o(1)}=o(\pi(Y))                     \tag{4}
\]
一致于 \(\lambda\)。其中 \(\log j/\log Y=1/A+o(1)\)，且 \(\log(K/p)/(j\log Y)=1-1/\beta+o(1)\)。特别可删除所有零商底数而只损失 \(o(\pi(Y))\)。

其次，\(D=\operatorname{lcm}(2,u,v)\le2uv\le2v^2\)，故 \(v,w\gg\sqrt{\log p}\)。模这两个阶等于一的素数各至多 \(Y/v,Y/w=o(\pi(Y))\)。对六元轨道，经典引理 13 和非碰撞条件排除 \(u=1,2,3,4,6\)，故 \(\varphi(u)\ge4\)。一致于这些 \(u\)，有 \(\pi(Y;u,1)\le(1/4+o(1))\pi(Y)\)。对有界 \(u\) 使用固定模数的算术级数素数定理；对于趋向无穷且 \(u\le\sqrt Y\) 的模数，Brun–Titchmarsh 不等式给比例至多 \((4+o(1))/\varphi(u)=o(1)\)；对于 \(u>\sqrt Y\) 用整数计数。三点时，\(p^2\mid 2^{\operatorname{ord}_p(2)}-1\) 由底二 Wieferich 性质和 \(p\nmid p-1\) 得到，故这一个需要检查的阶至少为 \(2\log p/\log2\)。以上误差对所有轨道一致。取所余素数总量除以 (4)，再让 \(\beta\downarrow\kappa\)（对每个固定的指数损失先选定 \(\beta\)），得到不同商值数的断言。[Granville–Monagan，引理 13 与定理 3](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=14) · [Brun–Titchmarsh 不等式，引理 1](https://api.repository.cam.ac.uk/server/api/core/bitstreams/6d8f793e-1ea0-4b81-bb1c-ee3037f19c29/content#page=6)

## 4. 每个短区间至多一颗例外素数

**定理 3。** 给定 \(A>59/35,\ 0<\eta<9/32\)，可取 \(\delta>0\)，使得对充分大的 \(Q\)，在 \(Q^{1-\delta}<p\le Q\) 中，至多一颗假想指数可有如下轨道：对全体六个坐标（碰撞时取 \(2,1/2\)）同时不共振且费马商非零的素数 \(r\le Y=(\log Q)^A\) 少于 \((9/32-\eta)\pi(Y)\)。同一区间内使用同一个 \(Y\)。

取 \(X=Q^{59/24-3\delta}\)。对区间内两颗不同素数 \(p_1,p_2\)，记 \(\widetilde G_i\) 为模 \(p_i^2\) 的 Teichmüller 子群在整数中的原像。BFKS 第 7.2 节的集合估计给
\[
            |[1,X]\cap\widetilde G_1\cap\widetilde G_2|\le Q^{1+\delta}. \tag{5}
\]
具体地，若集合超过右侧，将其中整数映入模 \(p_1,p_2\) 的剩余对。此映射单射，因为两项若给同一对，Teichmüller 唯一性使其差被 \((p_1p_2)^2>X\) 整除。原文引理 14 按两方向纤维大小分层；设保留层的两个上界是 \(k_2\ge k_1\)，则引理 13 的配对数与纤维上界之比 \(\gg Q^{1+\delta} k_2/(k_1\log Q)>Q\)。这是原文式 (28) 至 (29) 的论证，只使用集合大小、取值区间及两个子群条件。原文式 (29) 随后要求 \(p_1^{2/3}Z^{1/3}N_*(Z)^{1/3}\gg Q\)，其中 \(Z=\lfloor X/p_2^2\rfloor\le p_1^{11/24-\delta/2}\)。原文引理 9 取 \(\nu=2\) 给左侧至多 \(Q^{1-\delta/3+o(1)}\)，矛盾。原文用光滑数取得式 (28) 所需的集合大小，下述乘积直接提供该大小。[BFKS，第 7.2 节，式 (28)–(29)](https://www.ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf#page=15)

若两颗素数均有例外轨道，至少 \((9/16-o(1))\pi(Y)\) 个底数在两个轨道上均逐坐标不共振。事实上，除去第 3 节已控制的 \(o(\pi(Y))\) 个底数，每条六元轨道至多有一个有界阶需要检查。若两个阶 \(u_1,u_2\) 都固定，置 \(a_i=1/\varphi(u_i)\le1/4\)。两个剩余类 \(r\equiv1\bmod u_i\) 的交叠密度是 \(1/\varphi(\operatorname{lcm}(u_1,u_2))\ge a_1a_2\)，因为自然映射到两个单位群的乘积为单射。其补集密度至少 \((1-a_1)(1-a_2)\ge9/16\)。若其中某个阶趋于无穷，用第 3 节的统一估计；碰撞轨道也只损失 \(o(\pi(Y))\)。沿任一序列取子序列，使每个阶固定或趋于无穷，即得一致下界。再删除任一轨道的非零商底数，留下至少 \((2\eta-o(1))\pi(Y)\) 个在两素处商同时为零的素底数。取 \(j=\lfloor\log X/\log Y\rfloor\)，记剩下的素数数目为 \(V\)。不同的 \(j\) 重乘积至少有
\[
  (V/j)^j = Q^{(59/24-3\delta)(1-1/A)+o(1)} .
\]
取 \(\delta\) 充分小，右侧超过 \(Q^{1+\delta}\)，违反 (5)。这证明定理 3。

**推论。** 在 \(\sqrt Q<p\le Q\) 的一段内，除 \(O_A(1)\) 颗素数外，实际反例均整除 \(\prod_{4\le n\le(\log Q)^A/2} I_n\)，六元轨道要求至少一个因子被 \(p^2\) 整除。可取有限个定理 3 的幂次短区间覆盖该段，并用端点最大的 \(Y\) 包含全部首败分母。若要用仅依赖 \(p,Q\) 的算术检验标出例外，可取 \(r\le Y\) 中非零商的比例小于 \(1/3\) 的素数；此处每个短区间使用自己的 \(Y\)。任两颗此种素数有超过三分之一的共同零商底数，同一乘积论证给矛盾。其余素数的非零商底数超过任何一个原轨道的共振比例 \(1/4+o(1)\)。用 \(\log I_n\le2n^3\log(2n)\) 和原有分段计数，得到 \(O_\varepsilon((\log x)^{201/35+\varepsilon})\) 的候选集，可删去原筛中整轨道共振用的结式乘积。在三点轨道只乘 \(0<|F_m(2)|\le4^{2m^2}\)，得到 \(O_\varepsilon((\log x)^{142/35+\varepsilon})\)。[原特化整数、尾子式及分段计算，§4](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md)

## 5. 两颗原素同时指定商值

在定理 3 的区间内，取任意不同的 \(p_1,p_2\)，给定任意 \(\lambda_i\in\mathbf F_{p_i}\)。记 \(V_{12}\) 为 \(r\le Y\) 中同时给出指定两个费马商的素数个数。则一致地有
\[
 V_{12}\le Y^{\,1/A+(1+\delta)/(59/24-3\delta)+o(1)}.                 \tag{6}
\]
说明 (5) 对任意的两个乘法陪集 \(c_i G_i\) 同样成立。对第二个陪集，模 \(p_2\) 的相等仍自动升为模 \(p_2^2\) 相等。对第一个陪集，BFKS 引理 13 的证明按两项的差 \(s p_2^2\) 分组，改为统计 \(G_1\) 中差等于 \(s p_2^2/c_1\bmod p_1^2\) 的有序对。乘 \(c_1^{-1}\) 置换陪集，不改变频数序列的平方和，且引理 12 对任意不同陪集的代表统一成立。所以原式 (17)–(24) 的同一上界依旧成立，第 7.2 节的矛盾照用。取 \(j=\lfloor\log X/\log Y\rfloor\)，这些素数的 \(j\) 重积在两个商值 \(j\lambda_i\) 的陪集中。用 (5) 的陪集版本得 \((V_{12}/j)^j\le Q^{1+\delta}\)，即 (6)。[BFKS，引理 12–14 及差的计数](https://www.ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf#page=10)

给定 \(0<\theta<(35/59-1/A)/2\)，可将 \(\delta>0\) 取得充分小。在区间内至多有一颗假想原素，其某轨道上全部不共振的小素底数取得的**不同非零商值**少于 \(Y^\theta\)。事实上，若在两个原素上有此种轨道，将两个轨道共有的 \((9/16-o(1))\pi(Y)\) 个逐坐标不共振底数按商值对分组。计入零值后最多 \((1+Y^\theta)^2\) 组；由 (6)，其总数为 \(o(\pi(Y))\)，矛盾。两轨道可选不同的坐标、不同的商值集合。

对于任意固定的 \(0<\varepsilon<1\)，这个短区间里除至多 \(\lfloor1/\varepsilon\rfloor\) 颗素数外，每一个商值的素底数纤维都小于 \(\varepsilon\pi(Y)\)。否则从每颗例外素数各选一条大纤维，取固定 \(m=\lfloor1/\varepsilon\rfloor+1\) 颗。式 (6) 在上述 \(\delta\) 下给任意两纤维交叠为 \(o(\pi(Y))\)。用并集前两项容斥，至少有 \((m\varepsilon-o(1))\pi(Y)>\pi(Y)\) 个素底数，矛盾。特别，剔除这些素数，定理 3 在六元轨道上的比例达到 \(3/4-\varepsilon-o(1)\)，碰撞时达到 \(1-\varepsilon-o(1)\)。

定理 1 消除了挑选首败分母时整轨道共振的障碍。剩下的问题可统一表为：在实际 \(p\mid I_N\) 处，混合行和全部较小分母分配行所容许的非零向量，能否等于同一原三元组的导数向量。单独一个底数仍可能在整条轨道共振。例如在非原点的局部模型 \(p=757,t=4\) 中，两个 Teichmüller 提升相加为一，三个阶为 \(378,18,378\)；素底数 \(379\) 给非零商且整条轨道共振，素底数 \(11\) 则给非零商且三个逆对均不共振。此例只检验模 \(p^2\) 的加法与共振条件。计数允许无限多实际坏约化素。[常数、陪集及局部模型复算](verify_first_case_nonresonant_prime_bases.py)
