# 第一情形浅层根理想与普通非分歧类域塔

设 \(p>500000\) 为假想本原第一情形反例的素指数，\(K=\mathbf Q(\zeta_p)\)。三条边的正整数余因子记作 \(W_i\)，其幂深度为 \(d_i=\min_{q\mid W_i}v_p(v_qW_i)\)。以下结论区分重排轨道与原余因子的幂深度。

* 若参数的重排轨道有六点，则底域 \(K\) 本身有无限普通非分歧 pro-\(p\) 扩张。可以预先选定至多 \(\lfloor\sqrt p/20\rfloor\) 颗 \(K\) 的素理想及至多 \(\lfloor p/20\rfloor\) 颗类在 \(\mathrm{Cl}(K)/p\) 为零的素理想，要求它们在同一座无限塔中全部完全分裂。前一组可以选原边的实际标记，后一组可以选 \((1-\zeta_p)\)。该定理在三个 \(d_i\) 全为零时同样成立。
* 任意轨道只要有一边 \(d_i=0\)，令 \(c_i\) 为该边未出现的坐标，则 \(\mathbf Q(\zeta_{p^2},\sqrt[p]{c_i})\) 的普通 \(p\)-类秩至少为 \(p(p-1)/2-1\)，并有使全部 \(p\) 上素完全分裂的无限普通非分歧 pro-\(p\) 扩张。若三边均为浅层，还可把底层圆分域降到 \(K\)：\(\mathbf Q(\zeta_p,\sqrt[p]{abc})\) 有同样的全塔分裂性质。
* 若 \(d_a=d_b=d_c=0\)，还存在一座来自三个原坐标的普通非分歧塔，塔中各层 \(L_n\) 均满足 \(\dim_{\mathbf F_p}\mathrm{Cl}(L_n)/p\ge [L_n:\mathbf Q]/(2p)-1\)。可任意指定 \(W_c\) 中一颗重数素于 \(p\) 的 \(q_c\)。该素在构造的中间塔每层完全分裂，随后在每层开同一颗 \(c\) 的 \(p\) 次根时全部分歧。

这给出一条第一情形排除判据：若 \(K\) 的普通 \(p\) 类域塔有限，则六点轨道不可能。余下可行轨道为三点；二点轨道已由此前的独立判据排除。本文没有得到这些塔必须有限的结论。[轨道分类的范围](FIRST_CASE_FILTERED_SIDE_SQUARES.md)

## 1. 普通类群同态的定义与核

令 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\)，\(\lambda=(1-\zeta_p)\)，\(A=\mathrm{Cl}(K)\{p\}\)。对奇数 \(3\le k\le p-2\) 以 \(E_k\) 表示 \(\omega^k\) 的幂等元，\(J_k(z)=E_kz/E_k\zeta_p\)。对素于 \(\lambda\) 的分式理想 \(\mathfrak a\)，取正整数 \(m\) 及 \(\mathfrak a^m=(v)\)。定义
\[
 \Lambda_k([\mathfrak a])=\frac{J_k(\log v)}{m}\pmod{\mathbf Z_p}.
                                                               \tag{1}
\]
\(v\) 在 \(\lambda\) 是单位。该地的单位可先除去 \(\mu_{p-1}\) 与 \(\mu_p\) 的元素，再在 \(U_2=1+\lambda^2\mathcal O_{K_\lambda}\) 取对数。此处 \(\log U_2=\lambda^2\mathcal O_{K_\lambda}\)，因为 \(v_p(\lambda^2)>1/(p-1)\)。\(J_k\) 在整数环上取 \(\mathbf Z_p\) 值，可在整幂基上用 \(J_k(\zeta_p^b)=\omega(b)^k\) 核查。其在 \(\log U_2\) 的像恰为 \(\mathbf Z_p\)，因为 \(E_k\zeta_p\in\lambda^2\mathcal O_{K_\lambda}\) 且 \(J_k(E_k\zeta_p)=1\)。后一包含关系可由 \(\zeta^b=1+b(\zeta-1)\bmod\lambda^2\) 和 \(k\ne0,1\bmod p-1\) 验证。

对整体单位 \(\epsilon\)，\(\epsilon/\bar\epsilon\) 是全部复绝对值均为一的代数整数单位，由 Kronecker 定理是单位根，故 \(J_k\log\epsilon=0\)。改变 \(v\) 的选择遂不影响 (1)。两种 \(m\) 用共同倍数比较，得到相同的有理 \(p\) 进数。两个素于 \(\lambda\) 的同类代表相差 \((x)\)，其中 \(x\) 必为当地单位，(1) 的变化为 \(J_k\log x\in\mathbf Z_p\)。每个普通类可选素于 \(\lambda\) 的代表。相乘两个理想时用共同的 \(m\)，即得加法性。它杀掉素于 \(p\) 的部分，且 \(\Lambda_k(\sigma_b c)=\omega(b)^k\Lambda_k(c)\)。这说明 (1) 在**普通**类群上良定。[最深根理想的同态原式](FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md#1-在同一个普通类群上计算三条边)

还有一个不预设正类群消失的核描述。令 \(\mathfrak X\) 为在 \(\lambda\) 以外非分歧的最大阿贝尔 pro-\(p\) 扩张的 Galois 群。有限模数 \(\lambda^n\) 的射线类群正合列取 \(p\) 部和逆极限，再取 \(E_k\)，给出
\[
 0\longrightarrow\mathbf Z_p
 \xrightarrow{\iota}\mathfrak X_k\longrightarrow A_k\longrightarrow0 .
                                                               \tag{2}
\]
左项是 \(E_k U_1\) 经 \(J_k\log\) 的坐标。射线列中要除去的整体单位闭包在该奇权为零，\(\mu_p\) 只有权一。在局部射线核可用局部单位的剩余类映到其一个整体近似代表所生成的普通主理想的射线类，由此固定 \(\iota\) 的符号。把 (2) 张量 \(\mathbf Q_p\)，用 \(\iota(1)\mapsto1\) 识别所得直线。取 \(\mathfrak a\) 的射线提升，\(m\) 倍是 \((v)\)，在这条直线中的坐标就是 \(J_k\log v\)。所以把射线提升的直线坐标模 \(\mathbf Z_p\)，所得正是 (1)。特别地
\[
 \ker(\Lambda_k|A_k)\simeq\operatorname{tor}_{\mathbf Z_p}\mathfrak X_k,\qquad
 A_k/\ker\Lambda_k\simeq p^{-e_k}\mathbf Z_p/\mathbf Z_p               \tag{3}
\]
其中 \(p^{e_k}\) 是 \(\iota(\mathbf Z_p)\) 在 \(\mathfrak X_k/\operatorname{tor}\) 中的指数。实际上，直线坐标落在 \(\mathbf Z_p\) 的提升可唯一减去一个惯性元而成为扭元。因此该扭群映入 \(A_k\) 且恰给全核。在 \(\mathfrak X_k\) 所给的惟一自由 \(\mathbf Z_p\) 商塔中，普通非分歧的最大底层次数就是 \(p^{e_k}\)。式 (3) 不把该核当作正部整个有限类群；一步 Kummer 对偶只给核的 \(p\) 阶元与正镜像的模 \(p\) 对偶。[圆分域中的 \(p\) 分歧类域背景，Gras](https://arxiv.org/abs/1103.4458)

## 2. 在六点分支跨过基域的类域塔阈值

记 \(r=\dim_{\mathbf F_p} A/pA\)，\(h=(p-1)/2\)。在非二次六点轨道取 \(3n(n+1)\le p-4\) 的最大 \(n\)，有 \(r\ge 3n\)。这些独立的 \(p\) 阶元可取为三条最深根的负部共轭各自乘以 \(p^{d_i}\)。子群嵌入给 \(p\)-秩下界，毋须假定这些具体元在 \(A/pA\) 中逐个非零。这里还可在二次六点轨道中用更紧的预算。令 \(u^2-u-1=0\) 为表示该轨道的点，三族逆对用 \(u,u^{-2},-u\) 表示。对每族取 \(b=1,\ldots,n\)，在 \(u^{-2}\) 族只取奇数 \(b\)，令 \(v=\lfloor n/2\rfloor\)。所选
\[
 D=3n-v,\qquad 2\sum b=3n(n+1)-2v(v+1) .                            \tag{4}
\]
最高阶极点证明表明删列后的函数对任意 \(n<p\) 在有理函数域模常数线性独立。从局部截断导出有理恒等式，只须 (4) 的实际分母次数不超过 \(p-4\)，此后共轭类提升仍能使用。因此在这个预算下 \(r\ge D\)。[二次轨道的有理函数独立性](FIRST_CASE_DYADIC_ORBITS.md#3-统一秩界和二次轨道的准确损失) · [从局部矩阵到普通理想类的直和](FERMAT_FIRST_CASE_GALOIS_ORBITS_OF_DEEPEST_IDEAL_CLASSES.md#1-局部矩阵选出有确切阶的普通理想类)

二次情形 (4) 的成本至多 \(5(n+1)^2/2\)。取 \(n=\lfloor\sqrt{2(p-4)/5}\rfloor-1\)，即得 \(r\ge\sqrt{5(p-4)/2}-5\)。非二次情形同理 \(r\ge\sqrt{3(p-4)}-6\)。在 \(p>500000\) 两者均给
\[
                          r\ge (31/20)\sqrt p .                        \tag{5}
\]
令 \(T\) 为要求完全分裂的有限素理想集，\(a(T)\) 为这些类在 \(A/pA\) 所占的维数，\(G^T\) 为 \(K\) 的处处非分歧且在 \(T\) 全分裂的最大 pro-\(p\) 扩张群。其生成元数 \(g=r-a(T)\) 由普通类域论的一次层得到。Shafarevich 的关系数上界及 Golod–Shafarevich 定理给
\[
      R(G^T)-g\le h+|T|,\qquad
      g>0,\quad g^2/4\ge g+h+|T|\quad\Longrightarrow\quad G^T
          \text{ 无限}.                                                \tag{6}
\]
这里 \(K\) 全虚且含 \(\mu_p\)。若 \(T\) 含 \(t\le\sqrt p/20\) 颗任意素理想及 \(s\le p/20\) 颗模 \(p\) 类为零的素理想，则 \(g\ge(3/2)\sqrt p\)。在 \(g\ge2\) 上 \(g^2/4-g\) 单调，从而 (6) 中两边的余量至少为 \(p/80-31\sqrt p/20+1/2>0\)。这证明第一项结论；特别地 \(\lambda\) 为主素理想，可列入第二组。先指定素位，再按 (6) 取同一塔，保障它们在每一有限层完全分裂。[Hajir–Maire，定理 2.3、命题 2.4](https://doi.org/10.4153/CJM-2017-032-9)

## 3. 从一颗浅层原素出发

对缺位坐标 \(c_i\) 的边 \((A,B)\)，因 \(p\nmid A+B\)，
\(\gcd(A+B,\Phi_p(A,-B))=1\)（绝对值意义）。原式给 \(A+B=s_i^p,\ \Phi_p(A,-B)=W_i^p,\ -c_i=s_iW_i\)，且 \(\gcd(s_i,W_i)=1\)。若 \(d_i=0\)，可取一颗 \(q\mid W_i\) 使 \(p\nmid v_q(W_i)=v_q(c_i)\)。于 \(q\) 的原标记有 \(\mathrm{ord}(-A/B\bmod q)=p\)，故 \(q\equiv1\bmod p\)。第一情形原坐标素的 Furtwängler 条件给 \(q^{p-1}\equiv1\bmod p^2\)，从而 \(q\equiv1\bmod p^2\)。因此 \(q\) 在 \(F=\mathbf Q(\zeta_{p^2})\) 完全分裂。上述论证也适用于参数模 \(p\) 对角的边。[标记素与模 \(p^2\) 分裂](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md#1-每个圆分因子支撑上的平移恒等式)

更一般，取 \(1\le s\le3\) 条浅层边及各自的标记 \(q_i\)。它们属于不同的互素坐标，故两两不同。令 \(a_*=\prod_i c_i\)，可取 \(F=\mathbf Q(\zeta_p)\) 或 \(\mathbf Q(\zeta_{p^2})\)，\(N=[F:\mathbf Q]\)，\(L=F(\sqrt[p]{a_*})\)。在每个 \(q_i\) 上方的 \(N\) 颗素，\(a_*\) 的赋值皆素于 \(p\)，故 \(L/F\) 为循环 \(p\) 次扩张，这些素均完全温和分歧。循环扩张的属论下界给
\[
 \dim_{\mathbf F_p}\mathrm{Cl}(L)/p\ \ge\ sN-1-N/2 .                  \tag{7}
\]
具体地，扩域中不变理想模来自 \(F\) 的理想，由每颗分歧素贡献一个 \(\mathbf F_p\)。除去不变主理想发生的总损失至多 \(1+\dim_{\mathbf F_p}(\mathcal O_F^\times/\mathcal O_F^{\times p})=1+N/2\)，得到 (7)；这是属论对整个普通类群的 \(p\)-秩界。[Hajir–Maire，定理 2.5](https://doi.org/10.4153/CJM-2017-032-9)

原坐标是 \(\mathbf Q_p\) 中的 \(p\) 次幂：每颗坐标素 \(q\) 的 \(q^{p-1}\equiv1\bmod p^2\) 已给各坐标的同一同余，而 \(1+p^2\mathbf Z_p=(1+p\mathbf Z_p)^p\)。故 \(L/F\) 中唯一的 \(p\) 上素分裂成 \(p\) 颗。对 \(F=\mathbf Q(\zeta_{p^2})\)，可同时要求它们及所选 \(s-1\) 个 \(q_i\) 上方的全部素在 \(L\) 的普通 \(p\) 塔中完全分裂；哪一个 \(q_i\) 不加入均可。此时 \(|T|=p+(s-1)N\)，因每个 \(q_i\) 处 \(L/F\) 全分歧。(7) 给 \(g\ge N/2-p-1\)。将 (6) 中的 \(h\) 改为 \(pN/2\)，条件仍成立：取 \(N=p(p-1)\)，有 \(g\ge N/3\)，而 \(g^2/4-g\) 至少为 \(N^2/36-N/3\)，大于 \(pN/2+p+2N\) 在 \(p>500000\) 显然成立。这证明任意单浅层边的断言。[原坐标的局部幂性](FERMAT_FIRST_CASE_FINITE_LOGARITHM_AND_THREE_DESCENTS.md#2-原费马边给出当地零值和全局公差)

在更小的 \(F=K\) 中，若有两条浅层边，(7) 给 \(g\ge3(p-1)/2-1\)（\(T\) 空），已经保证 \(L\) 的普通 \(p\) 塔无限。若三边均浅，(7) 给 \(\dim\mathrm{Cl}(L)/p\ge5(p-1)/2-1\)。让 \(T\) 为全部 \(p\) 上素后仍有 \(g\ge3p/2-7/2\)，而 \(h_L=p(p-1)/2,\ |T|=p\)。代入 (6) 便得全塔完全分裂。三个坐标与 \(p\) 决定的这个域因而同时反映三颗不同的实际温和原素。

## 4. 三条浅层边给出的类秩线性增长

固定 \(p\nmid v_{q_i}(W_i)\) 的 \(q_i\mid W_i\)，\(i=a,b,c\)，并置
\[
 F=\mathbf Q(\zeta_{p^2}),\quad N=p(p-1),\quad
 L_0=F(\sqrt[p]{ab}),\quad L=L_0(\sqrt[p]{c}).
\]
前两颗有理素在 \(L_0/F\) 中提供至少 \(2N\) 个完全分歧位。在 \(q_c\) 则有相反行为。\(a+c,b+c\) 都是有理整数的 \(p\) 次幂，因此 \(a,b\) 是 \(\mathbf F_{q_c}\) 的非零 \(p\) 次幂。又 \(q_c\equiv1\bmod p^2\)，Hensel 提升给 \(q_c\) 在 \(L_0/\mathbf Q\) 完全分裂。[原边的两条线性幂与交叉剩余](FIRST_CASE_THREE_SIDE_LEADING_WEIGHT.md)

令 \(T(F)\) 为 \(F\) 的全部 \(q_c\) 上素及唯一的 \(p\) 上素，\(|T(F)|=N+1\)，在 \(L_0\) 上方共有 \(|T(L_0)|=p(N+1)\) 个素位。使用**带指定分裂位的属论判据**：若 \(L_0/F\) 中有 \(\rho\) 个分歧位，对这里全部分裂的 \(T(F)\)，在两个全虚且含 \(\mu_p\) 的域上，该判据的充分条件为
\[
 \rho\ \ge\ 3+N/2+|T(F)|+
                   2\sqrt{pN/2+|T(L_0)|+1}.                          \tag{8}
\]
满足时，\(L_0\) 有使全部 \(T(L_0)\) 在各层分裂的无限普通非分歧 pro-\(p\) 扩张。代入 \(\rho\ge2N\)，只须 \(N/2-4\ge2\sqrt{3pN/2+p+1}\)，对 \(p>500000\) 成立。这一步将 \(N+1\) 计在根号外、\(p(N+1)\) 计在根号内；仅用 (7) 再逐个杀去 \(p(N+1)\) 个生成元无法导出 (8)。[Hajir–Maire，定理 2.6](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AC22FB298FC118401575692724F13D67/S0008414X00055516a.pdf/on-the-invariant-factors-of-class-groups-in-towers-of-number-fields.pdf#page=7)

在所给塔中取次数趋向无穷的有限 Galois 层 \(M/L_0\)。\(q_c\) 在每层均完全分裂，故 \(c\) 在该有理素的每个上方素处仍有赋值 \(v_{q_c}(c)\not\equiv0\bmod p\)。因此 \(LM/M\) 的次数恰为 \(p\)，其中全部 \([M:\mathbf Q]\) 个 \(q_c\) 上素完全分歧。按 (7) 所用属论，
\[
 \dim_{\mathbf F_p}\mathrm{Cl}(LM)/p\ \ge\
       [M:\mathbf Q]-1-\tfrac12[M:\mathbf Q]
       =\frac{[LM:\mathbf Q]}{2p}-1.                                  \tag{9}
\]
另一方面，\(LM/L\) 由 \(M/L_0\) 作基变换，处处非分歧，\(p\) 上各素完全分裂。\(L/L_0\) 在 \(q_c\) 处分歧而 \(M/L_0\) 非分歧，故交为 \(L_0\)，\([LM:L]=[M:L_0]\) 无界。得到的各层属于 \(L\) 的同一无限普通塔。(9) 比单纯的塔无限更强，且对塔中任一这样的中间层都成立。

## 5. 复核与范围

配套程序在 \(\mathbf Q(\zeta_{37})\) 的实际素理想 \((149,\zeta-16)\) 上，经五次不同的主理想代表变换，再作 \(60\) 个整体单位与相位变换，所得权五普通字符均为 \(23/37\bmod\mathbf Z_{37}\)。另在 \(35\) 个二次六点有限域轨道验证 (4) 的实际删列预算，在 \(14293\) 个整预算端点检验 (6)–(8)；例如 \(p=401\) 时取三族到 \(b=12\)，删除低阶族的偶列，剩余 \(30\) 列全独立。类域塔的无限性来自一般定理；有限秩检验没有构造假想费马解。单凭一座非分歧塔无限，不能推出费马等式矛盾。[普通同态及塔判据复算](verify_first_case_ordinary_class_towers.py)
