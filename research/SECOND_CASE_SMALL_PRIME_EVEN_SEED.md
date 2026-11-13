# 用奇根式与偶范数迫使小辅助素数进入支撑

令 \(p\ge5\) 为素数，设 \(x^p+y^p=z^p\) 是假想本原第二情形反例，\(p\mid z\)。取有理素数 \(\ell\ne p\)，设 \(f=\operatorname{ord}_p(\ell)>1\)，\(e=(\ell^f-1)/p\)，并要求 \(p\nmid e\)。本页的起点判据适用于两种模 \(4\) 的指数，不以实子域类数为输入。

当 \(p\ge7\) 时，[偶符号的完整分布方程](SECOND_CASE_EVEN_DISTRIBUTION_SEEDS.md)去掉了 \(p\nmid e\) 的要求，并给出更宽的附加条件。

## 1. 整数起点的奇谱与偶谱

设 \(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，\(h=(p-1)/2\)，\(\lambda=1-\zeta_p\)。记 \(\xi\) 为 \(\zeta_p\) 在一个 \(\ell\) 上素理想处的剩余，\(\psi(v)=\log_\xi(v^e)\)。写
\[
\beta_i=\frac{x+\zeta_p^iy}{1-\zeta_p^i},\qquad
\alpha_{A,i}=\frac{A-\zeta_p^iz}{A-z}\quad(A=x,y),\qquad i\ne0.
\]
这三组都是伪单位。对 \(\beta_i\) 使用[圆分因子的赋值分解](SECOND_CASE_INVOLUTION_DESCENT.md#1-用根理想记录右端)。对 \(\alpha_{A,i}\)，\(A^p-z^p\) 是整数 \(p\) 次方，且各线性因子在 \(p\) 外互素，在 \(p\) 上是单位。特别地，整数 \(A-z\) 本身也是 \(p\) 次方。

比值 \(\beta_i/\bar\beta_i\) 和 \(\alpha_{A,i}/\bar\alpha_{A,i}\) 均模 \(\lambda^p\) 为 1，因此是奇不分歧根式。这里用[局部单位判别式](REAL_REFLECTION_PRINCIPALIZATION.md#3-构造反射所需的不分歧扩张)。每一组是其 \(i=1\) 项在 \(\sigma_i(\zeta_p)=\zeta_p^i\) 下的轨道。奇根式的 \(\omega\) 分量为零，因为 Kummer 对偶将它配到类群的平凡分量，而后者由向 \(\mathbb Q\) 的范数消去。因此，若 \(b_i\) 是任意一组的符号行，则
\[
\sum_{i\in\mathbb F_p^\times} i^{-1} b_i=0.
\tag{1}
\]
此处只用经典类域论的对偶与 Artin 映射。[Gras，定理 2.8](https://arxiv.org/pdf/1103.4458#page=10)

三组的偶范数也给出不分歧根式。对于 \(\alpha_{A,i}\)，元素本身模 \(\lambda^p\) 为 1，故在 \(K\) 中不分歧。对于 \(n_i=\beta_i\bar\beta_i\)，所有 \(n_i/n_1\) 在 \(p\) 上可开 \(p\) 次根，见[范数差的 Hensel 论证](SECOND_CASE_INVOLUTION_DESCENT.md#2-对合配对并下降)。另一方面，
\[
\prod_{i=1}^h n_i=\frac{z^p}{p(x+y)}
\]
是有理 \(p\) 次方。确实 \(v_p(x+y)=p v_p(z)-1\)，其他素数在 \(x+y\) 中的赋值是 \(p\) 的倍数，由整数因子 \(x+y\) 和 \((x^p+y^p)/(x+y)\) 在 \(p\) 外互素得到。取局部类，上式给出 \(h[n_1]=0\)，故每个 \(n_i\) 都是偶不分歧根式。

对任何正则偶指标 \(2\le k\le p-3\)，偶不分歧根式的 \(\omega^k\) 分量为零。因为它配对的类群分量是 \(\omega^{1-k}\)，Herbrand 定理说明该分量非零会推出 \(p\mid\operatorname{num}(B_k)\)。因此三组偶范数符号在半区间的权重和 \(\sum_{i=1}^h i^{-k} b_i\) 均为零。这里没有把伪单位主化成全局单位。 [Herbrand 原文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)

在三个坐标均为 \(\ell\) 单位的分支，还可用整条谱行。令 \(J\) 为不规则指标集。各奇符号行只可能出现 \(i^{1-k}\) 且 \(k\in J,\ f\mid k\) 的项。理由是奇不分歧根式的根理想映射单射，非零的 \(\omega^{1-k}\) 奇根式给出同权重的负类群分量，再用 Herbrand；其配对的正 Artin 分量权重为 \(k\)，被剩余次数限制为 \(f\mid k\)。各偶范数行只可能出现 \(i^k\) 且 \(k\in J,\ f\mid k-1\) 的项，平凡项由两组 \(\alpha\) 及 \(\beta\) 的总范数都是有理 \(p\) 次方消去。这里沿用[剩余次数筛的类群分量论证](SECOND_CASE_RESIDUE_DEGREE_CLASS_FILTER.md#1-自动分裂判据)。以下小素数判据只用奇谱的权重一消失和偶谱的一个正则权重。

## 2. 不依赖类群投影的奇谱筛

若 \(\ell\mid x\) 或 \(\ell\mid y\)，\(\beta_i/\bar\beta_i\) 的符号为 \(ei\) 或 \(-ei\)，与 (1) 矛盾。故 \(\ell\nmid xy\)。这一部分与第二情形下 Furtwängler 的必要条件一致。 [Gras–Quême，Remark 3](https://arxiv.org/pdf/1103.4692#page=17)

假设 \(\ell\nmid z\)，令 \(t=-z/y,\ u=-z/x\) 为剩余坐标比。两组重排奇符号为
\[
L_i(t)=\psi\left(\frac{1+t\xi^i}{1+t\xi^{-i}}\right),
\]
其权重一矩均为零。因 \(p\nmid\ell-1\)，无零因子。直接有
\[
L_i(1)=L_i(-1)=ei,\qquad L_i(t^{-1})=2ei-L_i(t).
\]
所以 \(t,u\) 均非 \(\pm1\)，且不能互为倒数。

设 \(a=x^p/z^p\)、\(b=y^p/z^p\) 在 \(\mathbb F_\ell^\times\) 中的值。则 \(a+b=1\)，\(t^{-p}=-b\)，\(u^{-p}=-a\)。由于取 \(p\) 次幂是 \(\mathbb F_\ell^\times\) 的自同构，上述排除恰给
\[
a,b\notin\{1,-1\},\qquad ab\ne1.
\tag{2}
\]
对 \(\ell=2,3\)，这些条件已无非零候选。对 \(\ell=5,7\)，只剩 \(a=b=1/2\)。

## 3. 偶范数的圆分乘积

记 \(s=x/y\)，并设
\[
A_i(r)=\psi\big((1+r\xi^i)(1+r\xi^{-i})\big),\qquad
v_i=\psi\left(\xi^{(1-i)/2}\frac{1-\xi^i}{1-\xi}\right),\qquad
D_k=\sum_{i=1}^h i^{-k}v_i .
\]
对于正则 \(k\)，第 1 节使 \(A_i(t),A_i(u),A_i(s)-2v_i\) 的权重 \(k\) 和为零。归一化分母只贡献常数，而 \(\sum_{i=1}^h i^{-k}=0\)。其中 \(\psi((1-\xi^i)(1-\xi^{-i}))=2v_i+\mathrm{const}\)。

若 \(s=1\)，则 \(A_i(s)-2v_i=2v_{2i}-4v_i+\mathrm{const}\)，故
\[
2(2^k-2)D_k=0.
\tag{3}
\]
更一般地，设 \(s,t,u\) 中出现了某阶 \(m\ge3\) 的全部本原根逆元对，每对选一个代表 \(r\)。设这些根取负后的本原阶为 \(d\)，并设 \(b_0=1\) 表示所选代表使用了 \(s\)，否则 \(b_0=0\)。由于
\[
(1+rX)(1+rX^{-1})=r X^{-1}(1+rX)(1+r^{-1}X),
\]
相应乘积是常数乘 \(X^{-\varphi(d)/2}\Phi_d(X)\)。展开 \(\Phi_d(X)=\prod_{c\mid d}(1-X^c)^{\mu(d/c)}\) 后，线性指数恰被 \(X^{-\varphi(d)/2}\) 抵消，因为 \(\sum_{c\mid d}\mu(d/c)c=\varphi(d)\)。故对正则 \(k\)，上述范数的零和给出
\[
\left(\sum_{c\mid d}\mu(d/c)c^k-2b_0\right)D_k=0.
\tag{4}
\]
这一步可将来自不同坐标对的偶谱相加。

## 4. 小辅助素数的统一起点判据

设某个正则偶指标 \(k\) 满足 \(D_k\ne0\)。在本页的 \(f>1,\ p\nmid e\) 前提下，下表各行的附加条件足以推出 \(\ell\mid z\)。

| \(\ell\) | 对 \(k\) 的附加条件 |
|---:|---|
| 5、7 | \(2^k\not\equiv2\bmod p\) |
| 11 | \(2^k\not\equiv2,\quad 5^k\not\equiv1,3\bmod p\) |
| 13 | \(2^k\not\equiv1,2,\quad 3^k\not\equiv1\bmod p\) |

对 \(5,7\)，式 (2) 只剩对角，应用 (3)。对 \(11\)，式 (2) 剩下无序对 \(\{3,9\},\{4,8\},\{5,7\},\{6,6\}\)。最后一对用 (3)。其他三对的 \(s,t,u\) 都含两类不同的本原十次根逆元对。式 (4) 中 \(d=5\)，系数为 \(5^k-1\) 或 \(5^k-3\)。

对 \(13\)，无序候选为 \(\{3,11\},\{5,9\},\{6,8\},\{7,7\}\)。最后一对用 (3)。其余三对中，至少一个重排比 \(t,u\) 的阶为 4 或 6，分别在 (4) 中给 \(d=4\) 或 \(3\)，系数为 \(4^k-2^k\) 或 \(3^k-1\)。核对这些阶时可先取 \(s^p=a/b,\ t^p=-1/b,\ u^p=-1/a\)。取 \(p\) 次根置换所有同阶逆元对，因此不改变上述覆盖。

四条算例分别为 \((\ell,p,f,k,D_k)=(5,101,25,26,18),(7,37,9,10,5),(11,157,39,40,25),(13,103,17,18,93)\)。这些结论是对假想整数起点的支撑约束。若要用于[对合下降](SECOND_CASE_PROJECTED_MOMENTS.md)，还需核验正类群投影和对所需偶根式的检测。

    python research/verify_second_case_small_prime_even_seed.py

[复算证书](second_case_small_prime_even_seed_checks.json)在全部允许的素域指数类上核对阶分类，并直接计算四个实例的奇符号和偶范数权重。

## 5. 连续区间的双公式复算

另外，使用[既有作者表切片](SECOND_CASE_INVOLUTION_DESCENT.md#4-可复算的指数)补齐 \(163600183\le p<163605023\)。独立枚举得到 260 个素数。用[费马商差分](SECOND_CASE_QUOTIENT_BAND_EXTENSION.md)和进位公式逐项复算全部 100 个不规则对的深度数字，两种结果一致，均非零。已发表的实子域类数检验和这些非零深度数字给出[历史下降](HISTORICAL_DESCENT_CONDITIONAL.md)所需的两项输入。第一情形由[已有整数同余筛](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)覆盖，故两种情形的连续范围延至 \(p<163605023\)。这段核验使用既有有限下降，和第 4 节的小辅助素数判据分别成立。[作者数据来源](https://arxiv.org/abs/1605.02398)

    python research/verify_second_case_depth_involution_gap.py

[区间证书](second_case_depth_involution_gap_checks.json)保存全部深度数字和输入摘要。
