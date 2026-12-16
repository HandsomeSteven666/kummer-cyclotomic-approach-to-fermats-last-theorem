# 三等分特征和对非零相位素重数的限制

设 \(p\ge59\) 为素数，\(a^p+b^p+c^p=0\) 为假想的本原第一情形整数解。记 \(F=\mathbf Q(\rho)\)、\(E=F(\zeta_p)\)，其中 \(\rho\) 为本原三次单位根。令 \(V=a^{2p}+a^pb^p+b^{2p}\)。称 \(\ell\mid V\) 为非零相位素，若 \(\ell\ne3\) 且 \(a/b,b/c,c/a\) 在 \(\ell\) 处至少一个不是三次单位根。置
\[
 D=\min_{\ell\ {\rm 非零相位}}v_p(v_\ell(V)),\quad
 h=(p-1)/2,\quad m=\lfloor p/3\rfloor,\quad
 T_n=\sum_{a=1}^{m}\omega(a)^{-n},\qquad b_n=v_p(T_n),
\]
其中 \(\omega\) 是 Teichmüller 字符，\(n\) 遍历 \(2,4,\ldots,p-3\)。非零相位素的存在已有证明。本文定理均为本稿推导，算术输入是实际根理想的逐字符阶数及三等分和的类数公式。[非零相位素及无条件平方根界](FERMAT_NONZERO_PHASE_MULTIPLICITIES_AND_QUADRATIC_CHARACTER_TEST.md) · [根理想与逐权阶数，式 (2)–(4)](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md) · [三等分和与相对类数](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

## 1. 全部偶特征的平方和与坐标例外集

令 \(B=\sum_n b_n\)，则
\[
 B\le B_*=\frac{h-1}{2}\log_p\frac{m(h-m)}{h-1}<\frac{h-1}{2}. \tag{1}
\]
取 \(G=\mathbf F_p^\times/\{\pm1\}\)，区间 \(1,\ldots,m\) 给出其中互异的 \(m\) 个元素。对全部复特征求和，正交性给 \(\sum_\chi|\sum_{a=1}^m\chi(a)|^2=hm\)。平凡特征占 \(m^2\)，其余 \(h-1\) 项的平方平均恰是 (1) 的对数真数。各和均为非零代数整数，非零性来自奇特征类数公式。它们的乘积在伽罗瓦作用下不变，为非零有理整数；选择一个 \(p\) 进嵌入，全部非平凡偶字符恰给所有 \(T_n\)。用几何平均不超过平方平均即得 (1)。对数真数小于 \(p\) 来自 \(m(h-m)\le h^2/4\)。

实际边比的三个模 \(p\) 值为
\[
 \mathcal C(x)=\{x,-1/(1+x),-(1+x)/x\},\qquad
 x(x+1)\Phi(x)\ne0,\quad \Phi(X)=X^2+X+1.
\]
取 \(P_1=X,\ P_{n+1}=X(\Phi P_n'-n\Phi'P_n)\)。已有的局部矩判据给
\[
    P_n(y)\ne0\text{ 对某 }y\in\mathcal C(x)
               \quad\Longrightarrow\quad D\le b_n .                  \tag{2}
\]
具体地，若 \(D\ge d\ge1\)，则 \(A-\rho\zeta_p B\) 在三条实际边的理想均有 \(p^d\) 次理想根。在有非零读数的 \(\varepsilon\omega^n\) 分量，其中一条边的理想根投影阶恰为 \(p^d\)。该分量的普通类群阶为 \(p^{b_n}\)。在 \(D=0\) 时 (2) 自动成立。此处无须实类数假设。[局部导数与实际理想根](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md#2-局部导数给出理想类的确切阶)

对任意 \(d\ge1\)，从 \(n=2\) 起取第一个 \(b_n<d\) 的偶权。由 (1) 知此权存在，且 \(n\le2(\lfloor B/d\rfloor+1)\)。在此指标上 \(D\ge d\) 迫使 \(\mathcal C(x)\) 的三个值都是 \(P_n\) 的根。故允许 \(D\ge d\) 的全部坐标剩余类都包含在一个显式集合中，其大小满足
\[
    \#\{x\text{ 通过此检验}\}\ \le\ 4\lfloor B/d\rfloor+1
                              \ \le\ 4\lfloor B_*/d\rfloor+1.         \tag{3}
\]
事实上 \(P_n\) 的次数为 \(2n-1\)，首项系数为 \((-1)^{n-1}\)，由递推直接归纳。它有因子 \(X\)。又 \(P_n/\Phi^n=(X\partial_X)^{n-1}(X/\Phi)\)，初始函数在 \(X\mapsto1/X\) 不变，故偶权在 \(X=-1\) 取零。删去不许可的 \(0,-1\)，只剩至多 \(2n-3\) 个根，得 (3)。

由于 \(m(h-m)/(h-1)=p/9+O(1)\)，对固定 \(d\)，(3) 右端至多
\[
 \frac pd\left(1-\frac{\log9}{\log p}\right)+O(1).
\]
因此对每个 \(p\)，在全部约 \(p\) 个允许位置中，至少 \(p(1-1/d)+(\log9/d)p/\log p-O(1)\) 个位置强迫真实非零相位素的深度小于 \(d\)。取 \(d=1\) 已有 \(\gg p/\log p\) 个位置强迫一颗重数素于 \(p\) 的素；取 \(d=2\) 则对充分大 \(p\) 超过一半的位置强迫深度至多一。这里按所有 \(x(x+1)\Phi(x)\ne0\) 的剩余类计数。还须检验满足费马模 \(p^2\) 或更高同余的子集是否集中在例外集。

## 2. 各个特征阶分开计算

给定 \(s\mid h,\ s>1\)，设 \(\mathcal W_s\) 为 \(\omega^n\) 的精确阶为 \(s\) 的偶权集合，\(r=\varphi(s)\)。这些 \(T_n\) 是同一非零圆分整数的全部共轭值，故
\[
 B_s=\sum_{n\in\mathcal W_s} b_n
       =v_p\left(\left|N_{\mathbf Q(\zeta_s)/\mathbf Q}
                   \sum_{a=1}^m\chi(a)\right|\right)<r               \tag{4}
\]
对任一阶 \(s\) 的模 \(p\) 复字符 \(\chi\) 成立。因每个复绝对值至多 \(m<p\)，范数严格小于 \(p^r\)。若在该组中有 \(k\) 个权在三条边上至少一个读数非零，由 (2) 即得 \(kD\le B_s\)。这允许不同权由不同边给出。

* \(s=2\) 时，唯一的偶权只要被读到，就有 \(D=0\)。
* \(s=3,4,6\) 且 \(s\mid h\) 时，互为逆字符的两权统一满足 \(b_n+b_{p-1-n}\le1\)。任一权被读到便有 \(D\le1\)，两权均被读到便有 \(D=0\)。两个结论均无须另算类数。
* 对任意 \(s\)，只要该组全部权在三边被读到，同样有 \(D=0\)。

若 \(p\ge2^{52}\) 且 \(r\le10\)，还有 \(B_s\le\lfloor r/2\rfloor\)。对 \(r=1\) 直接用 (4)；其余 \(r\) 为偶数。非平凡乘法字符模 \(p\) 的 Gauss 和绝对值是 \(\sqrt p\)，这是展开绝对值平方、再以一个非零变量作商并对另一变量求和的正交关系。因此由加法傅里叶反演和等比和界，
\[
 \left|\sum_{a=1}^m\chi(a)\right|
    \le p^{-1/2}2\sum_{j=1}^{h}1/\sin(\pi j/p)
    \le \sqrt p\sum_{j=1}^{h}j^{-1}
    \le \sqrt p(1+\log h).
\]
在 \(p=2^{52}\) 时，由 \(\log2<7/10\) 及整数不等式 \(367^{10}<10^{10}2^{52}\)，得 \((1+\log(p/2))^{10}<p\)。函数 \(x-10\log(1+x-\log2)\) 在 \(x\ge52\log2\) 严格递增。因此 \((1+\log h)^{10}<p\)，任一上述范数均严格小于 \(p^{r/2+1}\)。在每个这样的组内，只要超过一半的权在三边被读到，实际重数便有一处素于 \(p\)。例如 \(5\mid h\) 时四个五次特征中读到三个就足够。

## 3. 全体共轭给出线性多个独立分量的位置

固定 \(1\le K\le h-1\)。记 \(R_K(x)\) 为 \(n=2,4,\ldots,2K\) 中在 \(\mathcal C(x)\) 上有非零读数的权数。则
\[
 \sum_{x:\,x(x+1)\Phi(x)\ne0} (K-R_K(x))\le K(2K-1).
 \tag{5}
\]
第 \(j\) 项可失败的 \(x\) 至多 \(4j-3\) 个，逐项求和即得。在 \(D\ge d\) 的假设下，(2) 的理想根在这 \(R_K(x)\) 个不同的整 \(p\) 进幂等分量各给一条阶 \(p^d\) 的线。这些线直和嵌入由实际三条理想根的全体共轭生成的子群。若需单个理想的全轨道，可对三条边赋指数 \((1,z,z^2)\)；每个非零的局部三元读数至多排除两个 \(z\in\mathbf F_p\)，而 \(2R_K(x)\le p-3\)。

取 \(K=\lfloor p/8\rfloor\)。由 (5)，除至多 \(4K-2\) 个 \(x\) 外，都有 \(R_K(x)\ge K/2\)。因此对每颗 \(p\)，至少 \(p/2-O(1)\) 个坐标位置一旦满足全重数被 \(p^d\) 整除，就会在普通负类群强迫至少 \(p/16-O(1)\) 个独立的阶 \(p^d\) 分量。固定费马坐标、尤其是秩一剩余支是否处在这些位置，仍须由该点的算术关系判断。

## 4. 精确复核

令 \(g\) 为模 \(p\) 原根，把 \(1,\ldots,m\) 写成 \(g^{j(a)}\bmod\{\pm1\}\)，置 \(C(X)=\sum_a X^{j(a)}\)。全体非平凡偶特征和的乘积是 \(\operatorname{Res}((X^h-1)/(X-1),C)\)，阶 \(s\) 的乘积是 \(\operatorname{Res}(\Phi_s,C)\)。复核程序在整数上求这两个结式，另以模 \(p^{B+1}\) 的 Teichmüller 提升逐权求值，比对所有 \(p\) 进长度之和。再直接枚举三条边的有限域读数，检验 (3)、(5)。[独立的整数与有限域复核](verify_third_character_budget_and_phase_depth.py)

~~~text
python research/verify_third_character_budget_and_phase_depth.py --limit 751
~~~

从 59 到 751 的 117 个素数全部通过，其中 35 个指数的 \(B\) 为正。
