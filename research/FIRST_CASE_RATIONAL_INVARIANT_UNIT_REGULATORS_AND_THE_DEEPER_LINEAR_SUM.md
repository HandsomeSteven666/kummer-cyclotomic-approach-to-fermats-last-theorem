# 三个有理不变量的全部单位、分歧群与原坐标的高位方向

设 \(p\ge59\) 为第一情形原点的素指数，负坐标比为 \(t\)，取
\[
 v=t(1-t),\qquad j_0=(1-v)^3/v^2,\qquad f_j(X)=X^3-jX+j.
\]
考虑 \(j_0\equiv j\pmod p\)，其中 \(j=-1,1,2\)。写 \(F_j\) 为 \(f_j\) 的六次分裂域，\(\alpha_1,\alpha_2,\alpha_3\) 为三根，\(\epsilon_i=\alpha_i-1\)。沿用原坐标深度假设，\(D\ge1\)，\(R=D+2,\ T=\max(5,2D+2)\)。在此前提下原点的两项和给
\[
 [t]+[1-t]\equiv1\pmod {p^T},\qquad
 1-[t]+[t]^2\equiv[1-v]\pmod {p^R}.                                    \tag{1}
\]
此外 \(2^{p-1}\equiv1\bmod p^{D+1}\)。这里 \([\ ]\) 取剩余类的 Teichmüller 提升。固定有理 \(j\) 可直接由**原剩余**判定，故无需假定任何特化好素。[原坐标精度与权一互反的假设](FERMAT_THE_THIRD_DIGIT_OF_THE_TWO_ORIGINAL_POWER_SUMS.md) · [三个有理分支与有理素分裂判据，§4](FIRST_CASE_CM_EXCEPTIONAL_UNITS_AND_THE_THREE_RATIONAL_INVARIANTS.md)

### 1. 任意固定提升的导数检验【本稿推导】

先容许 \(j\in\mathbb Z_p\) 为 \(j_0\) 的任意提升，亦可取自固定数域的一颗一次非分歧上素。假定 \(p\nmid j(4j-27)\)；由 \(t\) 提供的三颗不同剩余根，\(f_j\) 在 \(\mathbb Z_p\) 分裂且各 \(f_j'(\alpha_i)\) 为单位。\(\epsilon_i=\alpha_i^3/j\) 也是单位，\(\prod\epsilon_i=-1\)。置
\[
 b=v_p(j^{p-1}-1),\quad W_i=f_j'(\alpha_i)(\epsilon_i^{p-1}-1),
 \quad W_0=j(j^{p-1}-1);
\]
约定 \(v_p(0)=+\infty\)。在任意 \(1\le r\le 2b\)，原线性、二次两式同时成立到 \(r\) 位，当且仅当
\[
                W_1\equiv W_2\equiv W_3\equiv W_0\pmod {p^r}.             \tag{2}
\]
特别地，这是一条在 \((\mathbb Z/p^r)[X]/(f_j)\) 中可直接作的整系数余式检验，其靶值由原选的 \(j\) 决定。

置 \(J=[j_0],\ \delta=J-j\)，则 \(v_p(\delta)=b\)。使 \(f_J\) 的根 \(\widetilde\alpha_i\) 与 \(\alpha_i\) 有相同剩余。简单根展开给
\[
 \widetilde\epsilon_i=\widetilde\alpha_i-1\equiv
 \epsilon_i(1+\delta/f_j'(\alpha_i))\pmod {p^{2b}},
 \qquad (p-1)\delta\equiv-j(j^{p-1}-1)\pmod {p^{2b}} .
\]
第二式从 \((J/j)^{p-1}=j^{1-p}\) 展开得出。原来的三次余式判据说两项和到 \(r\) 位等价于全部 \(\widetilde\alpha_i^{p-1}=1\bmod p^r\)；也可直接将三个 Teichmüller 根取有序比验证。由 \(\widetilde\alpha_i^3=J\widetilde\epsilon_i\) 且三素于 \(p\)，这与每个 \(\widetilde\epsilon_i^{p-1}=1\bmod p^r\) 等价。右侧展开先给 \(\epsilon_i^{p-1}=1\bmod p^{\min(r,b)}\)，反向 (2) 也给同一式。于是与 \(\delta\) 相乘时可把 \(\epsilon_i^{p-1}\) 换成一，得 (2)。当 \(J=j\) 时直接取 \(\widetilde\alpha_i=\alpha_i\)，所有精度适用。[原三次余式与 Newton 标量的等价](FIRST_CASE_SCALAR_NEWTON_TEST_FOR_A_LIFTED_ORBIT_INVARIANT.md)

还有一个单独保留深层线性和的检验。令
\[
 e=\min\{b,v_p(\epsilon_1^{p-1}-1),v_p(\epsilon_2^{p-1}-1),v_p(\epsilon_3^{p-1}-1)\}.
\]
对于任何 \(1\le m\le2e\)，仅有线性和 \([t]+[1-t]=1\bmod p^m\) 的充要条件是
\[
                    W_1\equiv W_2\equiv W_3\pmod {p^m}.                  \tag{3}
\]
这里的公共值可以不同于 \(W_0\)。为证，令 \(L_i=\log_p\epsilon_i\)，对数取零于单位根，其和严格为零。又 \(3\log_p\alpha_i=L_i+\log_p j\)，每项对数的赋值均至少 \(e\)。三个 \([\alpha_i]\) 与 \(([t],[1-t],-1)\) 成比例，故线性和条件等价于 \(\sum[\alpha_i]=0\bmod p^m\)。将 \([\alpha_i]=\alpha_i\exp(-\log_p\alpha_i)\) 展开、用 \(\sum\alpha_i=0\)，得到 \(\sum\alpha_iL_i=0\bmod p^m\)。该式与 \(\sum L_i=0\) 的公共核由向量 \((1/f_j'(\alpha_i))_{i=1}^3\) 生成，这由 Lagrange 插值及两根差皆为单位可知。因此 \(f_j'(\alpha_i)L_i\) 三个数相等模 \(p^m\)。最后 \(\epsilon_i^{p-1}-1\equiv(p-1)L_i\bmod p^{2e}\)，得 (3)。以上指数和对数的二阶余项界使用 \(p\ge5\)。

对三个有理值设 \(H=R\)（\(j=\pm1\)）或 \(H=\min(R,b)\)（\(j=2\)）。由 (1)–(3)，每个 \(\epsilon_i^{p-1}=1\bmod p^H\)，(2) 到 \(R\) 位成立，(3) 到 \(\min(T,2H)\) 位成立。这里 \(j=2\) 用 \(b\ge D+1\)，故 \(2b\ge R\)。当 \(b<R\)，(2) 还强迫三个 \(v_p(\epsilon_i^{p-1}-1)\) **都恰好等于** \(b\)。

**任意精度的线性条件。** 还可以消去 (3) 中的二阶误差。设 \(m\ge1\)，取整数 \(k\) 满足 \(3(p-1)k\equiv-1\bmod p^{m-1}\)，在 \(\mathbb Z/p^m\) 中计算
\[
 S_i=\epsilon_i^{(p-1)k},\qquad B=(S_1+S_2+S_3)/3 .
\]
原线性和到 \(m\) 位成立，当且仅当有一个标量 \(C\) 使
\[
                    f_j'(\alpha_i)(S_i-B)=C\quad(i=1,2,3).               \tag{3a}
\]
此时若 \(\Delta=j^2(4j-27)\)，则
\[
                 \Delta(B^3-1)-3jBC^2-C^3=0\pmod {p^m}.                \tag{3b}
\]
事实上，\(S_i=\exp(-L_i/3)\bmod p^m\)，故 \([\alpha_i]\) 与 \(\alpha_i S_i\) 相差一个对三根相同的单位因子 \(\exp(-\log_p j/3)\)。用 \(\sum(S_i-B)=\sum\alpha_i=0\) 及前述插值核即得 (3a)。由于 \(\prod S_i=1\)，代入 \(S_i=B+C/f_j'(\alpha_i)\) 便得 (3b)。三个导数倒数的基本对称和依次为 \(0,-3j/\Delta,-1/\Delta\)，其中用 \(\prod f_j'(\alpha_i)=-\Delta\) 与 \(\sum f_j'(\alpha_i)=3j\)。在 \(j=2,D=1,b=2\) 的边界情形，(3) 可以检验四位，(3a) 仍精确保留原第五位。式 (3b) 是 (3a) 的必要条件，单独使用会丢失三根与原坐标的配对。

### 2. 三颗根生成全部单位的 \(p\) 部分【本稿推导】

\(F_j/\mathbb Q\) 是完全虚的 \(S_3\) 扩张，固定一颗根得到签名 \((1,1)\) 的三次域 \(k\)。对三个 \(j\) 唯一实根分别落在 \((2/3,3/4),(-3/2,-1),(-2,-3/2)\)。所以 \(1<\max(|\epsilon|,|\epsilon|^{-1})<4\)。若一个三次单位 \(\eta\) 经反号和取逆使其实嵌入值 \(y>1\)，则其复共轭的模为 \(y^{-1/2}\)，故
\[
               1\le |N_{k/\mathbb Q}(\eta-1)|<4(y-1).
\]
从 \((5/4)^7>4\) 可知 \(p\ge7\) 时 \(\epsilon\) 在 \(k\) 中模挠点不可能为 \(p\) 次幂。它在 \(F_j\) 中仍有此性质，因为 \(F_j/k\) 的范数将其变为 \(\epsilon^2\)，且 \(p\) 为奇数。

令 \(E=\mathcal O_{F_j}^\times/\mu(F_j)\)，其秩为二。\(A_3\) 范数取值于虚二次子域的有限单位群，故 \(1+\sigma+\sigma^2=0\) 作用于 \(E\)，其中 \(\sigma\) 生成 \(A_3\)。在 \(E/pE\) 上无 \(A_3\) 不动向量。\(S_3\) 的每个一维表示在 \(A_3\) 平凡，且 \(p>3\)，所以此二维表示不可约。已证非零的 \(\epsilon\) 及其共轭遂张成 \(E/pE\)，也生成 \(E\otimes\mathbb Z_p\)。于是对每个分裂素 \(p\) 及任意 \(h\ge0\)，
\[
 \epsilon_i^{p-1}\equiv1\bmod p^{h+1}\ (i=1,2,3)
 \quad\Longleftrightarrow\quad
 \mathcal O_{F_j}^\times\subset F_{j,\mathfrak p}^{\times p^h}
                  \quad\hbox{对每一颗 }\mathfrak p\mid p .                 \tag{4}
\]
在此六个局部域均为 \(\mathbb Q_p\)，其素于 \(p\) 的挠单位可任意开 \(p\) 次根。左侧三根在任一嵌入同时检验，Galois 共轭给出全部六颗素。(1) 强迫 (4) 至少在 \(h=H-1\) 时成立。

### 3. 六次域的类数与分歧群的准确阶【本稿推导】

三个 \(F_j\) 的类数均为一。其绝对判别式依次为 \(31^3,23^3,19\cdot76^2\)。这从上引分裂域稿的惯性也可直接算出：前两个域只有一颗有理素的驯分歧指数为二，第三个域在二、十九处的驯分歧指数为三、二。在六次 Galois 域，驯判别式素指数为 \(6(1-1/e)\)。Minkowski 界 \((4/\pi)^3(6!/6^6)\sqrt{|\Delta|}\) 依次严格小于 \(6,4,11\)。第一域在二、三、五的剩余次数依次为 \(3,2,3\)，第二域在二、三的剩余次数均为三，因此二者均无所需小范数素理想。

第三域在五、七的剩余次数为三。在二处，二次子域 \(\mathbb Q(\sqrt{-19})\) 的二惰性，故六次域只有一颗范数四的二上素。因 \(\alpha_i^3=2\epsilon_i\)，它由每一个 \(\alpha_i\) 生成。在三处为分解型 \((1,2)\)，给三个范数九的素。三次式在 \(\mathbb F_3\) 的唯一根是二；模每个三上素，三个 \(\alpha_i\) 中恰有一个约化为二。\(N_{F_j/\mathbb Q}(\alpha_i-2)=36\)，且二上素取值一。于是三个 \((\alpha_i-2)/\alpha_i\) 分别生成三颗三上素，也全为主理想。

现取上述任一 \(F=F_j\) 的完全分裂素 \(p\ge59\)。设 \(s_p\) 是 \((X-1)^{p-1}-1\) 除以 \(f_j\) 的三项整数余式系数的最小 \(p\) 赋值减一。由于剩余根互异，
\[
             s_p+1=\min_i v_p(\epsilon_i^{p-1}-1).
\]
此数有限，因为 \(\epsilon_i\) 非挠。记 \(X_F(p)\) 为 \(F\) 上全部只在 \(p\) 上素允许分歧的阿贝尔 pro-\(p\) 扩张的 Galois 群，则
\[
          X_F(p)\simeq\mathbb Z_p^{\,4}\ \oplus (\mathbb Z/p^{s_p}\mathbb Z)^2 .  \tag{5}
\]
确实，类数一及射线类正合列把它写为六个局部主单位的直积商掉整体单位的闭像。将主单位用 \(\log_p/p\) 识别为 \(\mathbb Z_p\)。由 (4) 所得整体单位对数矩阵全被 \(p^{s_p}\) 整除，除去后其模 \(p\) 的映射不为零。映射保持 \(S_3\) 作用，源为第 2 节的二维不可约模，所以模 \(p\) 秩恰二。两条 Smith 不变量的赋值因而都为 \(s_p\)，得 (5)。这个证明同时验证了所需的 \(p\) 进单位秩。[射线类群及其正合列](https://math.mit.edu/classes/18.785/2021fa/LectureNotes21.pdf)

因此，若 \(s_p=0\)，该有理分支对于此指数被排除。更精确地，\(j=\pm1\) 须有 \(s_p\ge D+1\)；\(j=2\) 须有
\[
                \min(s_p+1,D+2)=\min(v_p(2^{p-1}-1),D+2).
\]
即使 (5) 有所需大小的挠群，其单位对数仍须通过 (3) 的高位方向。

### 4. 指定野素分裂的类群商【本稿推导】

取 \(1\le h\le s_p\)，\(B=F(\mu_{p^h})\)。则 \(B\) 的理想类群有商 \((\mathbb Z/p^h\mathbb Z)^2\)，且所有 \(p\) 上素的类在此商为零。构造为在 \(B\) 上加入 \(F\) 的全部单位的 \(p^h\) 次根。先证开根没有额外的整体关系。\(F\) 在 \(p\) 完全分裂而 \(\mathbb Q(\mu_{p^h})\) 在 \(p\) 全分歧，所以 \(\operatorname{Gal}(B/F)=(\mathbb Z/p^h)^\times\)。若 \(a\in F^\times\) 是 \(B\) 中的 \(p^h\) 次幂，任选根 \(y\)；取 \(c\) 在 \(B/F\) 作用为圆分反演。\(c(y)/y\in\mu_{p^h}\)，乘 \(y\) 以其在 \(\mu_{p^h}\) 中的平方根即可使 \(c(y)=y\)。任意 \(g\in\operatorname{Gal}(B/F)\) 与 \(c\) 交换，故 \(g(y)/y\) 既是 \(p\) 幂单位根又被反演固定，只能为一。于是 \(y\in F\)，若 \(a\) 为单位则 \(y\) 也为单位。Kummer 理论给所构造群恰为 \((\mathbb Z/p^h)^2\)。在远离 \(p\) 的素，单位的素于剩余特征阶开根只给不分歧扩张；在每颗 \(p\) 上素则因 (4) 完全分裂。类域互反给出所述商。此处的基域是随 \(p,h\) 变化的 \(B\)，与固定六次域的类数一相容。

程序用 Hensel 提升及原两项 Teichmüller 和复核了 65,744 组 (2)，并分别核验同样多的 (3)、(3a)，含 56 个两项同时通过至少二位的检验。它也以判别式、有理数界和有限域因式分解复核了三个类数证明。一般分裂素的 \(s_p\) 仍须逐素计算，以上结论尚未证明这三个分支在所有指数上消失。[复算程序](verify_first_case_rational_invariant_unit_regulators.py)
