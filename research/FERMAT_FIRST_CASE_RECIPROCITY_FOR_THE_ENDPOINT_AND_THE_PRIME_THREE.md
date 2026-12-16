# 端点野符号的三次互反与三上修正

设 \(a^p+b^p+c^p=0\) 为假想本原第一情形点，\(p\ge59\)。沿用满剩余次数端点：在 \(V=a^{2p}+a^pb^p+b^{2p}\) 的三以外恰有一个重数非 \(p\) 倍的素 \(q\)，其三相位全为零，\(\operatorname{ord}_p(q)=p-1\)。写
\[
 F=\mathbf Q(\rho),\quad E=F(\zeta_p),\quad q=\pi\bar\pi,\quad
 z=\pi/\bar\pi,\quad V=3^u q^d w^p,\quad
 u\in\{0,1\},\quad1\le d\le p-1 .
\]
取 \(\pi\) 定向，\(F\) 的单位只改变一个 \(p\) 次幂。设 \(D^+=\operatorname{Cl}(E)\{p\}^{c=1,\iota=-1}=0\)，满剩余次数的秩一情形必满足此条件。记 \(\chi_j=\varepsilon\omega^j\)、\(\kappa=\chi_{-1}\)。取前稿的非零 \(\chi_2\) 伪单位线的一组生成元 \(\alpha\)。该线由 \(p\) 唯一决定，模 \(p\) 当地非零的三次扭曲坐标根式给出一个可用代表。记 \(\mathfrak q_+\mid(\pi)\)、\(\mathfrak q_-\mid(\bar\pi)\) 为 \(E\) 的两颗 \(q\) 上素。下文 \(s\) 取 \(3,q,V\)，记 \(L_s=E(\sqrt[p]s)\)。

**定理【本稿推导】。** 可给每个 \(s\) 构造 \(H_{s,\alpha}/E\)，其群为阶 \(p^3\)、指数 \(p\) 的 Heisenberg 群，最大阿贝尔子域为 \(L_sE(\sqrt[p]\alpha)\)。上层在 \(L_s\) 的所有非野素不分歧。在 \(\mathfrak q_+\) 上方，\(H_{s,\alpha}/L_s\) 的 Frobenius 有一个规范的中央读数 \(R_s(q)\in\mathbf F_p\)。归一化的选择不影响该数。对前稿的野局部线 \(\lambda_0\)，有
\[
 \sum_{v\mid p}\operatorname{inv}_v(\lambda_{0,v}\cup[\alpha]_v)
          =2R_V(q)=2\big(uR_3(q)+dR_q(q)\big).                        \tag{1}
\]
这里用第 3 节的局部杯积约定固定中央 Artin 读数的符号。满剩余次数秩一迫使右端非零。\(s=3\) 的域可以只按 \(p,\alpha\) 预选；\(s=q\) 的域允许依赖 \(q\)。三上各个局部二次上同调项都为零，包括 \(3\mid V\) 的分支。[端点局部线与其非零判据，§7](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md) · [坐标给出的底域伪单位，§§1–3](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md)

## 1. 三组局部幂类及两种根式提升

在所有 \(v\mid p\)，\(3,q,V,z\) 全是 \(p\) 次幂。对 3 用第一情形的 \(3^{p-1}=1\bmod p^2\)，对 \(V,z\) 用端点定理，再由 \(p\nmid d\) 得 \(q\) 的结论。在三上，\(z\) 来自 \(F\) 的单位，剩余域为 \(\mathbf F_3\)，故可当地开根。半局部 \(\alpha\) 也为零：其赋值为 \(p\) 倍，\(\iota\) 属于惯性群，对单位的剩余幂类平凡。在 \(q\) 上，\(\alpha\) 当地为零。确实每一颗上素的局部赋值权为平凡字符，局部单位模 \(p\) 次幂的 \(\Delta\) 权为 \(\omega\)；其生成元来自 \(\mathbf F_{q^{p-1}}^\times\)，而 \(\Delta\) 由 \(q\) 次 Frobenius 生成。在 \(\mathfrak q_\pm\) 处有 \([z]=\pm[q]\)，因所有来自 \(\mathbf Q_q\) 的单位皆是 \(p\) 次幂。特别有 \([3]=0,\ [V]=d[q]\) 于这两处。[底数三必要同余](FIRST_CASE_FOURTH_TEICH_LIFT.md) · [满次数处的局部及范数说明，§§1、3](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

对 \(t=z,\alpha\)，\(t\) 是 \(L_s/E\) 的全局元素范数。在 \(p\) 处该扩张分裂。在三上 \(t\) 当地为幂；在 \(q\)，\(t=\alpha\) 时当地为幂，\(t=z\) 时或 \(s=3\) 已当地为幂，或 \(z\) 的幂类是 \(s\) 的倍数，\(s=N\sqrt[p]s\)。其余不分歧处 \(v(t)\in p\mathbf Z\)。故可用循环 Hasse 范数定理。取 \(Ny=t\)、\(\sigma\sqrt[p]s=\zeta_p\sqrt[p]s\)，先设
\[
  b=\prod_{j=0}^{p-1}\sigma^j(y)^j,\qquad
        (\sigma-1)[b]=-[t]\quad\bmod L_s^{\times p}.
\]
对 \(t=z\) 取 \(\kappa=\chi_{-1}\) 投影；对 \(t=\alpha\) 取 \(\chi_1\) 投影。因差分二次为零，\(\sigma-1\) 将字符乘 \(\omega\)，故投影保留右端。第一种记归一化后的类为 \(b_{s,z}\)，第二种为 \(k_{s,\alpha}\)。

对 \(b_{s,z}\)，去掉支撑在 \(p,3,q\) 的素后，其模 \(p\) 除子被 \(P_s=\operatorname{Gal}(L_s/E)\) 固定；这些素以外没有分歧，故来自底域模 \(p\) 除子。底域 \(\kappa\) 类群为零，由底域主元修正可使 \(b_{s,z}\) 在 \(p,3,q\) 以外成为伪单位。这里容许在 \(q\) 上有非 \(p\) 倍的赋值。例如 \(s=3\) 时 \(L_s/E\) 在 \(q\) 分裂，差分等式本身已要求这些赋值沿 \(P_s\) 轨道变化。若 \(s=V\)，可沿用前稿的全处伪单位解。

对 \(k_{s,\alpha}\)，\(\alpha\) 原已是伪单位，故模 \(p\) 除子在所有素上不变。若 \(q\) 在 \(L_s/E\) 分歧，则其上两颗素各被 \(\Delta\) 固定，除子模没有 \(\chi_1\)；若三分歧，\(\iota\) 固定每颗上素，同样没有 \(\chi_1\)。再用 \(D_1=0\)，这里可以在**所有素**上消去除子模 \(p\) 的部分。定义
\[
       H_{s,\alpha}=L_s(\sqrt[p]\alpha,\sqrt[p]{k_{s,\alpha}}).
\]
两条幂类独立，因为 \([\alpha]\) 在 \(L_s\) 非零，由 \(s\) 的有理字符与 \(\alpha\) 的 \(\iota\) 负字符可见；差分随即给独立性。故此域在 \(L_s\) 上为初等 \(p^2\) 扩张，非野素全不分歧。其 \(\mathbf Q\) 共轭稳定，由三条根式线的完整字符及差分等式得到。\(L_s/E\) 在三或 \(q\) 至少一处分歧，从该处驯惯性选一个阶 \(p\) 的 \(\sigma\) 提升，即得所述 Heisenberg 群。中心在 \(\Delta,\iota\) 上的字符为 \(\omega/\chi_1=\varepsilon\)。

两种归一化的歧义可分别控制。两解之差是 \(P_s\) 固定的 \(\iota\) 负幂类，来自 \(E\)，因膨胀限制中的 \(H^2(P_s,\mu_p)\) 在 \(\iota\) 上为正。把底域原像取相应字符。它至多在 \(p,3,q\) 有非幂除子；底域的这些除子没有 \(\kappa\) 或 \(\chi_1\) 分量。故底域原像是伪单位，且两处实类群皆零。于是 \(b_{s,z}\) 的歧义只来自 \(\kappa\) 普通单位线，它在每颗 \(p\) 上素局部为 \(p\) 次幂。\(k_{s,\alpha}\) 的歧义只来自 \(\chi_1\) 普通单位线。其生成元 \(J\) 在公共零相位素 \(q\) 的上素处局部为 \(p\) 次幂，因为 \(E(\sqrt[p]J)\) 是 \(F\) 的首层反圆分域的基变换，该素的定向生成元满足相应零相位同余。因此两种归一化分别给出明确的野读数和中央 Frobenius；并未据此断言 \(H_{s,\alpha}\) 本身与选择无关。[两条底域单位线与端点调整](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md) · [单位 \(J\) 与零相位素的局部分裂](FERMAT_ANTICYCLOTOMIC_ENDPOINT_AND_SMALL_COORDINATE_FACTORS.md)

## 2. 在同一个全局二次余圈中交换两个读数

固定 \(\zeta_p\) 将 Kummer 余圈写为 \(\mathbf F_p\) 值的字符，记 \(S=[s],\,Z=[z],\,B=[\alpha]\) 对应的绝对 Galois 字符。令 \(c_{s,t}\) 为前节扩张的中央坐标，其上三角群乘法是
\[
 (a,b,c)(a',b',c')=(a+a',b+b',c+c'+ab').
\]
在此约定下 \(\partial c_{s,t}=-S\cup[t]\)，且在 \(\ker S\) 上 \(c_{s,t}\) 是前节上层根式的 Kummer 字符。核对符号时，令 \(\sigma\) 在 \(\sqrt[p]b\) 上乘 \(y/\sqrt[p]t\)；交换子 \([\sigma,\tau]\) 在根上乘 \(\zeta_p^{\mathrm{k}_t(\tau)}\)，其中 \(\mathrm{k}_t\) 为 \(t\) 的 Kummer 字符。底域幂类修正相当于给中央坐标加一个全局字符。更换 \(\sigma\) 提升或坐标时可额外加 \(S\) 的倍数，这在下面保留的局部项不影响结果。

对 \(b_{s,z}\) 只在 \(p,3,q\) 以外限制分歧时，同样可用指数 \(p\) 的上述中央坐标：原始范数构造的提升有阶 \(p\)，因为 \(Ny=z\)。在幂类投影时，将原始各共轭中央上链按字符及交换子的变换规则取归一化线性组合，所解的余边界仍为 \(-S\cup Z\)。也可只用下述群论检验。归一化根式在 \(L_s\) 上给二阶初等群，所成 \(E\) 上群具有两生成元及一维中心。一个提升的 \(p\) 次方作为从阿贝尔化到中心的映射是线性的，因为交换子阶为 \(p\) 且 \(p\) 奇数。中心的字符为 \(\chi_2\)，阿贝尔化的两个字符则为 \(\omega,\chi_1\)；它们均异于中心，故该 \(p\) 次方映射为零。这里用归一化后的根式空间在 \(\Delta,\iota\) 下稳定。

把 \(c_{z,s}=ZS-c_{s,z}\)，其中 \(ZS\) 是两个数值函数的逐点乘积。由上式 \(\partial c_{z,s}=-Z\cup S\)。于是
\[
          \mathcal C=c_{z,s}\cup B+Z\cup c_{s,\alpha},
                    \qquad \partial\mathcal C=0.                        \tag{2}
\]
事实上两项的余边界分别为 \(-Z\cup S\cup B\) 和 \(+Z\cup S\cup B\)。将 \(\mathbf F_p\) 以所选 \(\zeta_p\) 视为 \(\mu_p\)，则 (2) 是一个全局 Brauer 类，可对其各局部不变量应用总和为零的互反律。这个计算直接指定了在野素使用的上链。Kim–Morishita 的一般三重符号定理给驯且满足相应局部条件的字符；这里 \(\alpha\) 在 \(p\) 有非零局部类，故不由该驯性定理直接推出 (1)。[Kim–Morishita，三重符号的上链构造及定理 1 的条件](https://link.springer.com/article/10.1007/s40993-025-00648-4)

## 3. 四类位点及三项分解

以下将局部不变量乘 \(p\) 后记在 \(\mathbf F_p\)，一直使用同一 \(\zeta_p\) 识别。对 \(v\mid p\)，\(S,Z\) 当地为零。把 \(b_{s,z}\) 在 \(L_s\) 上某个相应完成处的类记为 \(\lambda(s,z)_v\)；不同 \(P_s\) 延拓因 \(Z_v=0\) 给出同一类，且联合值在 \(\kappa\) 权上。于是 (2) 的当地项是 \(-\lambda(s,z)_v\cup B_v\)。在三上恰有 \(Z_v=B_v=0\)，所以 (2) 两项逐项为零，无论 \(S_v\) 是否非零。不在 \(p,3,q\) 的各素，全部上链均可取经过最大不分歧商，后者的 \(p\) 上同调维数为一，故 (2) 的二次类为零。复位也为零。

在两颗 \(q\) 上，\(B_v=0\)，故 \(c_{s,\alpha}|_v\) 是一个真正的字符。若 \(s=3\)，则 \(S_v=0\)，此字符就是 \(H_{3,\alpha}\) 的不分歧中央字符。若 \(s=q,V\)，则 \(L_s/E\) 在 \(v\) 处完全驯分歧，而 \(H_{s,\alpha}/L_s\) 在其上不分歧。从 \(c_{s,\alpha}|_v\) 减去一个 \(S_v\) 的倍数，即可除去惯性，使所得字符 \(C_v^{\rm ur}\) 不分歧。它在 \(L_s\) 当地的限制未改变，剩余次数为一，故其 Frobenius 值正是 \(H_{s,\alpha}/L_s\) 的中央值。\(Z_v\) 与 \(S_v\) 皆是同一 \([q]_v\) 的倍数，故扣去的部分与 \(Z_v\) 的杯积为零。当 \(s=3\) 时直接取原来的不分歧字符。

归一化定义 \(R_s(q)=\operatorname{inv}_{\mathfrak q_+}([q]\cup C^{\rm ur}_{\mathfrak q_+})\)，这与选定算术 Frobenius 的值相差至多杯积惯例的共同符号。共轭 \(\iota\) 固定 \(\zeta_p\)，交换两颗素，并在中心上作用为负。因此 \(C^{\rm ur}_{\mathfrak q_-}\) 的剩余 Frobenius 值是另一处的相反数；同时 \(Z_{\mathfrak q_-}=-[q]\)，两个负号相消。由全部局部项之和为零，得到
\[
        \sum_{v\mid p}\operatorname{inv}_v(\lambda(s,z)_v\cup B_v)
                                  =2R_s(q).                             \tag{3}
\]
若分别取 \(s=3,q,V\) 的归一化，则
\(\partial(c_{V,z}-u c_{3,z}-d c_{q,z})=0\)，因为 \([V]=u[3]+d[q]\)。这个全局字符不分歧于 \(p,3,q\) 以外的素；取底域 \(\kappa\) 分量后，三组候选素的除子都消失，故它来自底域 \(\kappa\) 普通单位，所有 \(p\) 上局部类皆零。三个 \(\lambda(s,z)\) 原已全在 \(\kappa\) 权上，遂有
\[
                   \lambda(V,z)=u\lambda(3,z)+d\lambda(q,z).
\]
\(\lambda(V,z)\) 正是旧端点局部线的读数，(3) 给出 (1)。特别在 \(u=0\) 时，固定域 \(H_{3,\alpha}\) 的项没有出现；在 \(u=1\) 时，若该固定域在 \(\mathfrak q_+\) 完全分裂，式 (1) 仍须检查 \(R_q(q)\)。

## 4. 权二类域塔与中央读数的区别

在底域任何 Galois 群为 \(\chi_2\) 的阿贝尔 \(p\) 类域层，\(\mathfrak q_+\) 的 Artin 元均为零。理由是 \(\mathfrak q_+\) 被整个 \(\Delta\) 固定，而 \(\omega^2\ne1\)；对 \(p\) 处分歧的相应射线塔也一样。这包括底域的第二层。式 (1) 允许非零的中央字符却为 \(\varepsilon\)，在 \(\Delta\) 上平凡。[权二射线塔与逐层主理想的 Artin 映射](FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md)

对此差异可给一个确定的 Galois 理论检验。固定 \(H=H_{3,\alpha}\) 的一组选择，取任一在 \(\mathbf Q\) 上正规、在 \(E\) 上阿贝尔的有限扩张 \(K\)，可先并入 \(L_3E(\sqrt[p]\alpha)\)。则 \(H\cap K=L_3E(\sqrt[p]\alpha)\)，因为该域已是 \(H/E\) 的最大阿贝尔子域。于是 \(HK/K\) 的阶为 \(p\)，给出的正是上述中心。若某个 Frobenius 提升 \(g\in\operatorname{Gal}(HK/\mathbf Q)\) 在 \(E\) 上投为 \(\Delta\) 的生成元且在 \(F\) 上平凡，则 \(g\) 作用在中心上平凡。若其 \(p-1\) 次方在 \(L_3E(\sqrt[p]\alpha)\) 上为平凡，则改用 \(g h\)，其中 \(h\) 遍历中心，所得
\[
                        (gh)^{p-1}=g^{p-1}h^{p-1}
\]
遍历全部中央读数，且在 \(K\) 上的 Frobenius 始终是同一元素。Chebotarev 定理对每个这样的提升给出有理素，选择相应上素可保持所需取向。故任何这类有限阿贝尔底域检验，包括权二第二层的分裂，单独不能决定 \(R_3(q)\)。这些实现的素不保证整除某个费马点的 \(V\)。还需利用实际坐标使 (1) 的两项之和消失；目前尚未推出这种消失。[上链符号和 Heisenberg 群运算的有限核验](verify_endpoint_prime_three_reciprocity.py)

若 \(K/E\) 为 \(p\) 扩张，上述变动可同 \(K/E\) 的**完全分裂**同时实现。事实上，在 \(\operatorname{Gal}(HK/F)\) 取 \(\Delta\) 生成元的任一提升，其阶为 \((p-1)p^a\)。取一个指数在模 \(p-1\) 为一、模 \(p^a\) 为零，就得到同一生成元的阶 \(p-1\) 提升 \(g\)。所有 \(gh\) 的 \(p-1\) 次方在 \(K\) 上平凡。因而即使一并规定任意有限层的圆分、反圆分及权二普通类域分裂，只要这些试验合成后在 \(E\) 上仍阿贝尔，也允许任意 \(R_3(q)\)。这里讨论的仍是给定有限层；同一有理素在无限多个圆分层完全分裂并非该结论的含义。

## 5. 在次数 \(2p\) 的域检验三的修正项

置 \(D=F(r),\ r=\sqrt[p]3>0\)。可以将 \(R_3(q)\) 化为 \(D\) 中一颗剩余次数一素的普通射线 Artin 值。更确切地，对每个 \(v\mid p\) 的 \(F\) 素，\(D\) 有两个相应完成，分别为 \(F_v\) 及 \(F_v(\zeta_p)\)。记后一完成的素为 \(\mathfrak p_{v,*}\)。存在一个按下文归一化唯一确定的循环 \(p\) 次扩张 \(J_{3,\alpha}/D\)，其确切有限导子为
\[
                         \mathfrak f=\prod_{v\mid p}\mathfrak p_{v,*}^{\,p-1}.
                                                                            \tag{4}
\]
若 \(\mathfrak q_0\) 是 \(\pi\) 之上将 \(r\) 送至 \(\mathbf F_q\) 中 3 的唯一 \(p\) 次根的素，则 \(R_3(q)=0\) 等价于 \(\mathfrak q_0\) 在 \(J_{3,\alpha}\) 完全分裂。这里 \(J_{3,\alpha}\) 及其导子独立于候选 \(q\)；更换 \(\alpha\) 的非零标量也不改变所得域。

具体取 \(k=k_{3,\alpha}\)。对每个 \(v\mid p\)，令 \(r_p\) 是 \(\mathbf Q_p\) 中 3 的唯一 \(p\) 次根，以 \(r\mapsto r_p\zeta_p^j\) 对 \(L_3/E\) 的 \(p\) 个当地因子编号。在 \(j=0\) 的因子，\(k_0\) 的半局部幂类具有 \(\chi_1\) 字符。其一次层 \(U_1/U_2\) 的该分量是一维：以 \(\zeta_p-1\) 作参照，其系数是 \(\mathcal O_F/p\) 中被 \(\iota\) 取负的直线。旧单位 \(J\) 在该层首项为 \(-(\rho-\rho^2)(\zeta_p-1)\)，故可以唯一地以 \(J\) 的幂调整 \(k\)，同时消去全部 \(j=0\) 完成中的一次项。这不影响公共 \(q\) 的读数。调整后，\(k_0\) 各地开根不分歧：在特征权一，过滤 \(U_i/U_{i+1}\) 的 \(2\le i\le p-1\) 均无此权，故类可由 \(U_p\) 元代表。对 \(1+(\zeta_p-1)^p b\) 开 \(p\) 次根，写根为 \(1+(\zeta_p-1)Y\)，约化为 \(Y^p-Y=\bar b\)，根简单，给不分歧扩张或平凡扩张。

在这组固定编号下，第 1 节的差分等式 \((\sigma-1)[k]=-[\alpha]\) 给 \(k_j=k_0-j[\alpha]_v\)，这里各项用加法记局部幂类。两种分裂方式均适用：当 \(p\) 在 \(F\) 分裂时，两颗 \(v\) 由 \(\iota\) 交换且其 \(\alpha\) 当地读数相反，当 \(p\) 惰性时只有一颗 \(v\)。因此非零的 \(\alpha\) 半局部读数在每个 \(v\) 都非零。因 \(\chi_2\) 权，\(\alpha_v\) 恰在 \(U_2/U_3\) 非零。故 \(j\ne0\) 处的 \(k_j\) 同样有精确深度二。

由于 \(\Delta=\operatorname{Gal}(L_3/D)\) 在 \(k\) 所生根式的 Galois 群上平凡，\(L_3(\sqrt[p]k)/D\) 为 \(C_{p-1}\times C_p\) 扩张：商循环并在核上平凡，阶数互素。取其唯一次数 \(p\) 子域即 \(J_{3,\alpha}\)。此前两种归一化的差来自 \(J\) 线，而 \(j=0\) 的一次项已唯一固定。因此在这个构造中所得域唯一。\(F_v\) 中 \(X^p-3\) 的分解是线性项乘以经缩放的 \(\Phi_p\)，后者在不分歧的 \(F_v/\mathbf Q_p\) 上不可约。在线性素，素于 \(p\) 的基变换已经给出不分歧，故下降仍不分歧。在非线性素，\(D_{\mathfrak p_{v,*}}=F_v(\zeta_p)\)，可选 \(j=1\) 直接计算。对深度 \(i=2\) 的代表 \(x\) 设 \(h=\sqrt[p]x\)，\(\lambda=\zeta_p-1\)。归一上层赋值有 \(v(h-1)=i,\ v(\lambda)=p\)，由 \((1+(h-1))^p=x\) 比较首项即得，其中 \(i<p\) 且不被 \(p\) 整除，扩张全分歧。取整数 \(A,B\) 使 \(Ai+Bp=1\)，则 \((h-1)^A\lambda^B\) 为上层均匀元。任意非平凡根自同构使此均匀元与原值之比减一的赋值恰为 \(p-i\)，因为 \(\tau(h)-h=(\zeta_p^j-1)h\)，且 \(p\nmid A\)。故唯一上下编号分歧断点均为 \(p-i\)，非平凡字符的导子指数为 \(p-i+1=p-1\)。其他有限素因 \(L_3(\sqrt[p]k)/L_3\) 不分歧且 \([L_3:D]\) 素于 \(p\)，下降仍不分歧，证 (4)。

\(\mathfrak q_0\) 在 \(L_3/D\) 的剩余次数恰为 \(p-1\)，因为 \(q\) 模 \(p\) 为原根。因此第 3 节所用中央 Frobenius 正是 \(\operatorname{Frob}_{\mathfrak q_0}(J_{3,\alpha}/D)\) 的 \(p-1\) 次幂，这一倍数对 \(p\) 可逆。

还可只在底域完备化中计算射线字符对主理想的值。设 \(x\in D^\times\) 在 \(p\) 为单位。全局互反使 \((x)\) 的 Artin 值由所有 \(p\) 处的单位配对确定。在 \(F_v\) 的线性因子，所取归一化不分歧，故贡献为零；在非线性因子，\(k_1=k_0-[\alpha]_v\) 而 \(k_0\) 不分歧，故只剩 \(-[\alpha]_v\) 与 \(x(r_p\zeta_p)\) 的当地 Hilbert 符号。这样，若能将 \(\mathfrak q_0/\bar{\mathfrak q}_0=(x)\mathfrak b^p\) 写成与 \(p\) 互素的理想等式，计算这几个已知配对就判定 \(R_3(q)\) 是否为零；取共轭之比使 Artin 乘以 2，仍为可逆系数。一般情形仍需知道这颗定向线性素的射线类。

对 \(x=f(r)\)、\(f\in\mathcal O_{F,(p)}[X]\) 且 \(f(3)\) 在所有 \(p\) 上处为单位的情形，其主理想 Artin 值为零的判据还有如下有限式：
\[
 [T^{p-2}]\log\!\left(
 \frac{f(3e^T)/f(3)}{\bar f(3e^T)/\bar f(3)}
                    \right)=0
       \quad\text{于 }(\mathcal O_F/p)[T]/(T^{p-1})\ \text{的系数域中}.    \tag{5}
\]
系数环在 \(p\) 分裂时是两个素域的乘积。确实 \(r_p\equiv3\bmod p\)，而 \(\zeta_p\mapsto e^T\) 给当地整环模 \(p\) 的截断表示。在非线性完成 \(r\mapsto r_p\zeta_p\) 处，局部 \(\chi_2\) 幂类只与互补的 \(\kappa=\varepsilon\omega^{-1}\) 一维空间配对，且此配对完美。取 \(\iota\) 差后，\(\kappa\) 在截断对数中正由 \(T^{p-2}\) 系数检测。常数项已在式 (5) 中去除。该式也可对这类多项式的商通过相减使用；对其他 \(p\)-整元素仍可直接在完成处读值，不要求它已属于 \(\mathcal O_{F,(p)}[r]\)。[局部截断对数与字符](FIRST_CASE_LOCAL_GLOBAL_PAIRING.md)

## 6. 实际端点在纯域中的主理想检验

第 5 节的下降、归一化、导子证明同样适用于 \(s=V\)：用 \(D_V=F(r_V)\)、\(r_V=\sqrt[p]V>0\) 替代 \(D\)。\(s\) 在 \(\mathbf Q_p\) 非零且可开 \(p\) 次根，故仍有同样的线性和非线性完成；第 1 节已对 \(k_{V,\alpha}\) 证明全部所需的非野局部条件。得到确定的次数 \(p\) 射线扩张 \(J_{V,\alpha}/D_V\)。在 \((\pi)\) 上，\(D_V/F\) 因 \(p\nmid v_q(V)\) 完全分歧，有唯一的 \(\mathfrak Q\)；其共轭记为 \(\bar{\mathfrak Q}\)。由于 \(L_V/D_V\) 在 \(\mathfrak Q\) 的剩余次数仍为 \(p-1\)，\(R_V(q)=0\) 当且仅当 \(\mathfrak Q\) 在此射线域分裂。设 \(\mathfrak a=\mathfrak Q/\bar{\mathfrak Q}\)，则 \(\mathfrak a^p=(z)\)。\(J_{V,\alpha}\) 的 Galois 群在 \(\iota\) 上为负，故 \(\operatorname{Art}(\mathfrak a)=2\operatorname{Art}(\mathfrak Q)\)。

若满剩余次数端点秩一，则 \(\mathfrak a\) 在 \(\mathcal O_{D_V}[1/p]\) 中必为主理想。确实，延拓到 \(M=L_V\) 后删去全部 \(p\) 素，其类在 \(\iota\) 上为负、在 \(\Delta\) 上平凡。前稿证明秩一时该分量 \(Y_0\simeq D_0=0\)。因为 \([M:D_V]=p-1\) 且 \([\mathfrak a]\) 已被 \(p\) 消去，范数与延拓的复合立即把主化降回 \(D_V\)。若 \(p\equiv2\bmod3\)，\(M\) 的普通负部类群与其删去 \(p\) 素的负部类群相同：每颗野素都由 \(\iota\) 固定。故这时 \(\mathfrak a\) 在普通理想群中已有主元。[秩一时 \(Y_0\) 的范数同构及野素类，第 2、6 节](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md) · [惰性 \(p\) 时野素的逐颗固定，第 4 节](FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

因此在惰性 \(p\) 的满次数秩一分支，任取 \((x)=\mathfrak a\)，它在 \(p\) 是单位。令 \(r_{V,p}\in\mathbf Q_p\) 为 \(V\) 的唯一 \(p\) 次根，则必须有
\[
 e_{\kappa}\,[x(r_{V,p}\zeta_p)]\ne0
       \quad\text{于 } \prod_{v\mid p}E_v^\times/E_v^{\times p}.        \tag{6}
\]
这里 \(x(r_{V,p}\zeta_p)\) 表示相应非线性完成中的像。否则第 5 节的主理想局部公式给 \(\operatorname{Art}(\mathfrak a)=0\)，再由 (1) 与局部完美配对得到 \(\lambda_0=0\)，和秩一矛盾。换另一个主元只乘全局单位，其联合 Artin 读数为零，故不改变判定。若 \(x=f(r_V)\) 具有 (5) 的整性，则在同式把 3 换为 \(V\bmod p=a^2+ab+b^2\bmod p\)，得到 (6) 的单个有限系数检验。一般分裂 \(p\) 情形只保证上述删素主化，野素赋值的修正仍须保留。

## 7. 用共轭素的非分歧 Frobenius 代替自项

式 (1) 中 \(s=q\) 时，\(q\) 已在 \(L_q/E\) 分歧。将 \(q=\pi\bar\pi\) 展开，可把该项改成一颗在整个扩张中不分歧的素的 Frobenius。确切地，置 \(L_\pi=E(\sqrt[p]\pi)\)。存在按下文归一化的 Heisenberg 扩张 \(H_{\pi,\alpha}/E\)，在 \(L_\pi\) 的所有非野素处不分歧，并使
\[
  R_q(q)=-R(\pi;\bar{\mathfrak q}),\qquad
  \sum_{v\mid p}\operatorname{inv}_v(\lambda_{0,v}\cup[\alpha]_v)
         = 2uR_3(q)-2dR(\pi;\bar{\mathfrak q}).                        \tag{7}
\]
此处 \(\bar{\mathfrak q}=\mathfrak q_-\) 在 \(L_\pi E(\sqrt[p]\alpha)\) 完全分裂，\(R(\pi;\bar{\mathfrak q})\) 是它在 \(H_{\pi,\alpha}\) 的中央 Frobenius，符号仍按 \(\operatorname{inv}_{\bar{\mathfrak q}}([q]\cup C^{\rm ur})\) 定向。特别当 \(u=0\) 时，满剩余次数秩一必迫使这颗共轭素在该中央层不完全分裂。

首先 \([\pi]=([q]+[z])/2\)、\([\bar\pi]=([q]-[z])/2\) 在模 \(p\) 幂类成立，故两者都在 \(p\) 上可开根。在三上都来自 \(F\) 的单位；在对方的素上均来自 \(\mathbf Q_q^\times\) 的单位，亦能开根。于是 \(\bar\pi,\alpha\) 都是 \(L_\pi/E\) 的元素范数，用第 1 节同样的局部检验即可。应用其加权乘积，现在仅对 \(\Delta\) 投影，因为 \(\iota\) 交换两个底域根式。对 \(\bar\pi\) 取 \(\omega^{-1}\) 权、容许 \(p,q,3\) 分母；对 \(\alpha\) 取 \(\omega\) 权、消去全部模 \(p\) 除子。唯一的分歧素 \(\mathfrak q_+\) 在 \(L_\pi/E\) 完全分歧且被 \(\Delta\) 固定，不给 \(\omega\) 除子。两个所需的底域普通 \(\Delta\) 类群均为零：\(\iota\) 负部是前证的 \(D_{-1},D_1\)；正部降到 \(\mathbf Q(\zeta_p)\)，其 \(\omega^{-1}\) 类群由 Herbrand 定理与 \(B_2=1/6\) 消失，\(\omega\) 类群的消失也可由 Kummer 对偶直接证明。后者若非零，则一条不分歧根式可从 \(\mathbf Q^\times\) 取代表，其所有有理素赋值被 \(p\) 整除（圆分域的分歧指数素于 \(p\)），矛盾。所得 \(H_{\pi,\alpha}\) 用 \(\omega\) 权根式开根，和先前一样给满 Heisenberg 群。

在检验该中央 Frobenius 的选择时，底域 \(\Delta\) 权一的普通单位幂类由 \([\zeta_p],[J]\) 张成。\(\iota\) 正部降到 \(\mathbf Q(\zeta_p)\) 的真实复共轭负单位，故只余 \(\mu_p\)；负部正是前用的实单位线。此处 \(q\in\mathbf Q_p^{\times p}\)，因而 \(p^2\mid q^{p-1}-1\)，\(\zeta_p\) 在 \(\bar{\mathfrak q}\) 的剩余也能开根；\(J\) 的剩余已由公共相位处理。更完整地，两个纯权解之差在膨胀限制中可能遇到的 \(H^2(\operatorname{Gal}(L_\pi/E),\mu_p)\) 对 \(\Delta\) 的权为零，所以两个非平凡权的差均从 \(E\) 拉回。在权一的伪单位修正中，其底域模 \(p\) 除子仅可支撑于分歧素 \(\mathfrak q_+\)，又因该素的 \(\Delta\) 权为零而消失。故所得 \(\bar{\mathfrak q}\) 读数确实与选择无关。

为证明系数及符号，令 \(A=[\pi],\,A'=[\bar\pi]\) 为 Kummer 字符。若 \(\partial c=-A\cup A'\)，则 \(\partial(AA'-c)=-A'\cup A\)。对重复输入取 \(c_{A,A}=A^2/2\) 作同一约定的上链，在 \(p\) 处其限制为零；\(A'\) 也如此。任何上述上链的两种归一化相差一个在 \(p,q,3\) 外不分歧的全局字符。其野值取 \(\kappa\) 后为零，由第 3 节的底域伪单位论证。于是只要在 \(p\) 上取 \(\kappa\) 分量，这两个输入对中央上链的局部值构成交替双线性函数。由 \([q]=A+A',\ Z=A-A'\)，得
\[
             \lambda(q,z)=-2e_\kappa\lambda(\pi,\bar\pi).
\]
把 (2) 的三个字符依次改为 \(A',A,[\alpha]\)，同样的闭上链在 \(\mathfrak q_+\) 处两项都为零，因为当地 \(A'=[\alpha]=0\)；三上两项也都为零。在 \(\bar{\mathfrak q}\)，\(A=[\alpha]=0\)，\(A'=[q]\)，故只留下上述不分歧中央 Frobenius。与 \(\alpha\) 的半局部配对自动只取野值的 \(\kappa\) 分量。这样其野配对为 \(R(\pi;\bar{\mathfrak q})\)。再用 (3) 即得 (7)。

这个共轭素读数同样可下降到 \(F(\sqrt[p]\pi)\) 的一个循环 \(p\) 次域。每个 \(p\) 上的 \(F_v\) 含 \(\pi\) 的唯一 \(p\) 次根，以此在全部线性完成取编号零。权一一次层在这组完成上由 \(1,\rho-\rho^2\) 张成，故可用 \(\zeta_p,J\) 两条互补的一次项唯一归一化。非线性完成仍给深度二的 \(-j\alpha\)，故精确导子仍为各非线性 \(p\) 素的 \(p-1\) 次幂之积。现在读 \(\bar\pi\) 上唯一的线性素；其在加入 \(\zeta_p\) 后的剩余次数仍为 \(p-1\)。本节把全部非野输入都化为非分歧且已在阿贝尔底层分裂的实际素。尚无证据使 (7) 的两个定向二级读数无条件相消。
