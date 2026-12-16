# 实际整数根式与有效圆分单位在同一个域中取范数

令 \(K=\mathbf Q(\zeta_p)\)，\(p\) 为奇素数。记 \(\mathcal V\) 为由实元素表示、在 \(p\) 外赋值均为 \(p\) 倍数的幂类空间，\(R\subset\mathcal V\) 为处处不分歧的实根式。令 \(E\subset R\) 是第二情形整数起点的实际根式空间，\(C=E+\langle\theta_s:4\le s\le p-3,\ s\text{ 偶}\rangle\)，其中 \(\theta_s=e_s[1-\zeta_p]\)。下面明确假设已得到全部外部测试消失：
\[
  H(z,c,v)=(\chi_v\otimes\log_{\zeta_p})((z,c)_S)=0
                   \qquad(z\in\mathcal V,\ c\in C,\ v\in E).        \tag{1}
\]
只知道 \(H(E,E,E)=0\) 时，(1) 尚需另证。

**定理【本稿推导】。** 对每一固定的 \(z_0\in\mathcal V\)，置 \(M=K(\sqrt[p]{E+\mathbf F_p z_0})\)。在 (1) 下，对每个 \(c\in C\) 的每个代表 \(c_0\in K^\times\)，存在 \(y\in M^\times\) 使 \(N_{M/K}y=c_0\)。原像可依赖 \(c_0\)，可为分式元素。

**局部条件与代表的选择。** 野素在 \(K(\sqrt[p]{E})\) 全裂，因为它是主素理想。故 \(M/K\) 在野素的完成只有 \(z_0\) 可能贡献，次数至多为 \(p\)；非野处不分歧且分解群为循环群，亦至多 \(p\) 次。无穷处均为复处。取 \(c\) 的实伪单位代表，非野处它的赋值为 \(p\) 的倍数，单位是局部范数。野处若有非平凡扩张，局部范数条件为 \((z_0,c)_\lambda=1\)；复共轭固定两实幂类而在符号值群 \(\mu_p\) 上取逆，这一条件成立。

对任何各处局部分解群循环的初等阿贝尔 \(p\) 扩张 \(M/K\)，记其范数障碍群为
\[
 \mathcal K(M/K)=
   (K^\times\cap N_{M/K}\mathbb A_M^\times)/N_{M/K}M^\times
     \simeq H_2(\operatorname{Gal}(M/K),\mathbf Z)
     =\bigwedge^2\operatorname{Gal}(M/K).
\]
此同构中，将同一个底域元素送到子扩张的障碍群，对应于伽罗瓦商映射的外平方。故一个处处局部范数是全局范数，当且仅当它在所有 \(C_p^2\) 商的障碍均为零。理由是非零外平方向量在某个二维坐标商中投影非零；维数至多一时障碍群本来就为零。[Tate 公式，Frei–Loughran–Newton 定理 6.1、引理 6.4](https://arxiv.org/pdf/1508.02518#page=34) · [同一底域元素到子域的自然性，Pollio 预印本推论 4、引理 5](https://arxiv.org/pdf/1307.5156#page=3)

对任一 \(x\in K^\times\)，\(x^p\) 已是处处局部范数。在任一上述双循环子域，选一个循环中间层 \(L\)，可直接取底域元素 \(x\in L\) 为 \(x^p\) 的第一层范数原像。在 \(L/K\) 的分裂处，各分支的局部 Artin 读数相同，其加权和含因子 \(\sum_{i=0}^{p-1}i\equiv0\bmod p\)；在未分裂处，双循环域在 \(L\) 上局部全裂。一次矩判据及上述二维商判据给 \(x^p\in N_{M/K}M^\times\)。这一步允许在证明中任选实伪单位代表，也证明定理所说的所有其他代表都有原像。[一次矩的充要性及底域 \(p\) 次幂，第 2 节](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

**每个二维商。** 对 \(E+\mathbf F_p z_0\) 中任一二维根式平面，可以取基 \(v,z\)，其中 \(0\ne v\in E\)，因为 \(E\) 的余维至多一。置 \(L=K(\sqrt[p]v),\ P=K(\sqrt[p]z),\ B=LP\)。扩张 \(B/P\) 不分歧且在野素全裂。对上面的实代表，\(c_0\) 是 \(P/K\) 的处处局部范数。循环 Hasse 范数定理给 \(N_{P/K}y=c_0\)。令 \((c_0)=\mathfrak b^p\) 为删去野素后的分式理想等式，按第一个 Kummer 输入 \(z\) 的生成元 \(\sigma\) 编号。McCallum–Sharifi 的理想公式给 \((y)=\mathfrak a^{1-\sigma}\mathfrak b\mathcal O_{P,S}\)，且 \((z,c)_S=[N_{P/K}\mathfrak a]\otimes\zeta_p\)（共同反定向只改符号）。对 \(\chi_v\) 取值，这就是 \(B/K\) 的一次矩至多差一个符号。在分裂的非野素上，\(y\) 的分支赋值为 \(a_i-a_{i-1}+b\)；加权后为 \(-\sum_i a_i\bmod p\)，常数 \(b\) 不贡献。在不分裂的非野素上 \(B/P\) 局部全裂；在野素也全裂。普通与删野素的 Artin 读数相同。因而 (1) 使 \(c_0\) 在该双循环子扩张是元素范数。现在是在同一个 \(M\) 的全部二维商中得到了零障碍，前面的自然性才给出 \(M/K\) 的单个范数原像。[McCallum–Sharifi 定理 2.4，适用于伪单位](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=7) · [实际补数、一次矩与理想 Artin，第 7–10 节](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

**任意数目辅助根式的充要判据【本稿推导】。** 对任意有限维 \(W\subset\mathcal V\)，置 \(I=W\cap R\)，\(M_W=K(\sqrt[p]{W})\)。对任意 \(c\in\mathcal V\) 和任一代表 \(c_0\in K^\times\)，有
\[
 c_0\in N_{M_W/K}M_W^\times
 \ \Longleftrightarrow\
 H(z,c,v)=0\quad \text{对所有 }v\in I,\ z\in W.                 \tag{2}
\]
因此在 (1) 下，只要 \(W\cap R\subseteq E\)，每个 \(c\in C\) 的每个代表就是这个 \(M_W/K\) 的单个元素范数。可以同时取在 \(\mathcal V/R\) 中线性独立的任意多个辅助方向；若 \(E=R\)，甚至可取 \(W=\mathcal V\)。

固定 \(\zeta_p\) 后，写 \(G=W^\vee\)。局部化 \(W\to K_\lambda^\times/K_\lambda^{\times p}\) 的核恰为 \(I\)：根式在野处全裂则处处不分歧；反之，不分歧循环域中的野素主理想全裂。故唯一野分解群为 \(D=I^\perp\subset G\)。实代表 \(c_0\) 在野处与每个 \(z\in W\) 的 Hilbert 符号均平凡；局部互反律说明它属于整个局部阿贝尔扩张的范数群。非野处及无穷处如前。任意代表只差 \(x^p\)，在所有局部互反像中为零，因为 \(G\) 的指数整除 \(p\)。

Tate 公式与商映射自然性给出 \(\mathcal K(M_W/K)=\bigwedge^2G/\bigwedge^2D\)，因为其余分解群均循环。将 \(I\) 的一组基延为 \(W\) 的基，取相应的对偶基。商空间的基恰由两指标中至少一个来自 \(I\) 的对偶外积给出。对应的二维根式子空间含基向量 \(v\in I\)，其余基向量记为 \(z\)。每个这样的二维子扩张在野处至多循环，上一段的理想公式与一次矩判据给其障碍坐标为 \(\pm H(z,c,v)\)。该公式先用于实代表，任意其他代表所差的 \(x^p\) 在每个这样的二维子扩张也是全局范数，已由前述一次矩计算证明。因此所有这些坐标为零即得充分性。反向对任意线性无关的 \(v\in I,z\in W\) 取相应子扩张，由范数传递性得到该一次矩为零。若 \(z\) 与 \(v\) 线性相关，则 \(H(z,c,v)=0\) 随 \(H(v,c,v)=0\)；后者是相同不分歧方向上的对角消失（见所引补数专题第 9 节），也可在上面理想公式中取 \(P=K(\sqrt[p]v)\)，直接利用 \(\chi_v(N_{P/K}\mathfrak a)=0\)。这就证明了 (2)。[结群与商映射，Pollio 推论 4、引理 5](https://arxiv.org/pdf/1307.5156#page=3)

**可推出原域根的条件。** 在固定的不分歧域 \(U=K(\sqrt[p]{R})\) 中，记 \(\nu_U(c)\) 为上述障碍，用固定的 \(\zeta_p\) 将它写为 \(R\) 上的交替形式。在 (1) 下，同一二维商证明适用于 \(v\in E, z\in R\)，故每个 \(c\in C\) 都满足
\[
       E\subseteq\operatorname{rad}\nu_U(c),\qquad
       \nu_U(c)\in\bigwedge^2 (R/E)^\vee .
\]
因此若 \(\operatorname{codim}_R E\le1\)，所有 \(c\in C\) 的所有代表也是同一 \(U/K\) 的元素范数。若能独立证明有效圆分单位的这些交替形式在 \(R\) 中的公共核为零，则 \(E=0\)，整数起点全部实际范数比都在 \(F=K^+\) 有 \(p\) 次根，可沿任一不同标签的边取得严格后继。某一有效单位的形式非退化已足够。未有此核的独立输入时，元素范数结论本身不给 \(F\) 中的根；本文没有据此无条件排除一个新的素指数分支。
