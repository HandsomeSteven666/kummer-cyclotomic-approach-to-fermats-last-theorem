# 三个坐标的非对角 Artin 配对全部平凡

设 \(p\ge11\) 为素数，\(a^p+b^p+c^p=0\) 为假想的本原非零整数解。取 \(L=\mathbf Q(\alpha)\)，\(\alpha^p=2\)。对坐标 \(s\) 及另两坐标 \(u,v\)，若 \(p\nmid u-v\)，则 \(B_s=s^2-\alpha^2uv\) 定义普通理想类群上的二次字符 \(\chi_s\)，且 \((B_s)=\mathfrak b_s^2\)。以下定理是对这些指定字符和指定理想类的项目内推导。所用有理 Hilbert 符号满足各地乘积公式。[字符的构造、Jacobi 符号与有理互反分解](FERMAT_EXPLICIT_UNRAMIFIED_QUADRATIC_CHARACTERS_AND_THEIR_ARTIN_MATRIX.md)

**定理。** 对任意两个不同的可用下标 \(s,t\)，有 \(\chi_t(\mathfrak b_s)=+1\)。令 \(d_s=u-v\)，把 \(d_s\) 除去二的幂，再在正负两种选择中取模四为一的奇数 \(d_s^\star\)。在全部可用下标上，配对的二元矩阵为
\[
  \operatorname{diag}\left(\frac{1-(d_s^\star/p)}2\right)_s .
  \tag{1}
\]
因此负对角项数目恰为此矩阵的秩。每个负项给出一件阶恰为二的半理想类和只在该件上取负的指定字符。

## 1. 实处和二处

取有序对 \(t,s\)，第三坐标记为 \(v\)。置
\[
 F=2t^p+s^p=t^p-v^p,\quad D=t-s,\quad Q=t^2+ts+s^2,\quad G=tDQ,
 \quad L_0=\begin{cases}2t+s,&p\equiv1\bmod3,\\D,&p\equiv2\bmod3.\end{cases}
\]
这些数均非零。设 \(\eta=(p/3)\)，\(h=v_3(F)\)，对 \(\nu=2,3,\infty\) 写
\[
 K_\nu=(F,G)_\nu(t,D)_\nu(Q,L_0)_\nu(t,-1)_\nu(3,DL_0)_\nu .
\]
由有理互反分解，所求非对角项为 \(\eta^h K_2K_3K_\infty\)。在实处 \(Q>0\)，\(G\) 的符号是 \(tD\) 的符号，\(F\) 的符号是 \(t-v\) 的符号。若 \(t>0\)，\(K_\infty=-1\) 要求 \(t<\min(s,v)\)；若 \(t<0\)，\(K_\infty=-1\) 要求 \(t>\max(s,v)\)。两种情形都令三坐标同号，与原等式冲突。因此 \(K_\infty=1\)。

证明 \(K_2=-\eta\)。用偶坐标被四整除的局部下降结论。以下平方类均在 \(\mathbf Q_2\) 中计算，两奇数单位的 Hilbert 符号只看它们模四的值。

* 若 \(t\) 偶，\(s\) 奇，则 \(F\) 的平方类为 \(s\)，\(G\) 的平方类为 \(-ts\)。用 \((s,-s)=1\)，得到
  \[
  (F,G)_2(t,D)_2(t,-1)_2=(t,1-t/s)_2=(s,1-t/s)_2=1 .
  \]
  中间等号用 \((t/s,1-t/s)_2=1\)，末式用 \(1-t/s\equiv1\bmod4\)。此时 \(Q\equiv1\bmod4\)，\(L_0\) 为奇数。若 \(L_0=D\)，余下两因子为一。若 \(L_0=2t+s\)，则 \(DL_0\equiv-1\bmod4\)，故 \((3,DL_0)_2=-1\)。
* 若 \(s\) 偶，\(t\) 奇，\(G/t^4=1-(s/t)^3\equiv1\bmod8\)，且 \((t,D)_2(t,-1)_2=(t,1-s/t)_2=1\)。仍有 \(Q\equiv1\bmod4\)。若 \(L_0=D\)，得 \(K_2=1\)。若 \(L_0=2(t+s/2)\)，令 \(e=[v_2(s)=2]\)。由 \(Q\equiv1+4e\bmod8\) 及 \(DL_0/2\equiv1+2e\bmod4\)，得 \((Q,L_0)_2=(-1)^e\)，\((3,DL_0)_2=-(-1)^e\)，故 \(K_2=-1\)。
* 若 \(s,t\) 均奇，则 \(v\) 偶，且 \(v_2(t+s)=p v_2(v)\ge2p\)，因两奇数的奇次幂和除以其和为奇数。故 \(F,G,D,Q\) 的平方类依次为 \(t,2,2t,1\)。此时 \((t,2)_2(t,2t)_2(t,-1)_2=1\)。若 \(L_0=D\)，末个符号为一；若 \(L_0=2t+s\)，其平方类为 \(t\)，末个符号为 \((3,2)_2=-1\)。

三种排列均给出所称的同一常数。[偶坐标被四整除的模型与积分证明，§3](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

## 2. 三处

记 \(\lambda(x)=(x/3)\)，用于三进单位。先设三整除某个坐标，此时 \(h=0\)。若三整除 \(t\)，写 \(k=v_3(t)\)。在 \(D,Q,F\bmod3\) 中分别读出 \(-s,s^2,s\)，故前三个涉及 \(t,F\) 的符号 \((F,G)_3(t,D)_3(t,-1)_3\) 的乘积为 \(\{\lambda(s)\lambda(-s)\lambda(-1)\}^k=1\)。若三整除 \(s\)，这三项都是单位的配对。若三整除 \(v\)，则 \(s\equiv-t\bmod3\)，同样是单位的配对。三种排列中 \(Q,L_0\) 均为单位，\(DL_0\bmod3\) 在 \(L_0=D\) 时为一，在 \(L_0=2t+s\) 时为负一。故 \(K_3=-\eta\)。

若三不整除 \(abc\)，模三原方程给出三个单位同余。写
\[
 k=v_3(D)\ge1,\quad d=D/3^k,\quad f=F/3^h,\qquad h\ge1 .
\]
现在 \(Q=3t^2-3tD+D^2\)，所以 \(Q/3\equiv1\bmod3\) 是三进平方。由双线性，
\[
 (Q,L_0)_3(3,DL_0)_3=(3,D)_3 .
\]
由 \(G=tDQ\) 得 \(v_3(G)=k+1\)，其单位部模三为 \(td\)。用三处驯符号逐项相乘得
\[
  K_3=(-1)^{h(k+1)+k}
       \lambda(f)^{k+1}\lambda(t)^{h+k}\lambda(d)^{h+1}.               \tag{2}
\]
当 \(k\ge2\) 时，\(F=2t^p+(t-D)^p\equiv3t^p\bmod9\)，故 \(h=1,\ f\equiv t\bmod3\)，式 (2) 给 \(K_3=-1\)。因此 \(\eta^hK_2K_3=1\)。当 \(k=1\) 时，由 (2) 与 \(K_2=-\eta\) 得
\[
 \eta^h K_2 K_3=\{\eta\lambda(td)\}^{h+1}.
\]
若 \(h=1\)，上式为一。若 \(h\ge2\)，则 \(0\equiv F/3\equiv t^p-pt^{p-1}d\bmod3\)，故 \(pd\equiv t\bmod3\)，\(\lambda(td)=\eta\)。这给出所有三进接近程度下的同一结论。结合 \(K_\infty=1\) 及已证的对角 Jacobi 公式，即得 (1)。

## 3. 直因子与第二情形的分支

设 \(r\) 是负对角项数，\(S\) 是 \(L\) 中所有位于 \(2pabc\) 上的素理想。对应的 \(r\) 个字符把相应的 \(r\) 个至多二阶半理想类送到 \(\mathbf F_2^r\) 的标准基。这给出截面，故 \(\mathrm{Cl}(L)\) 和 \(\mathrm{Cl}(L)/\langle S\rangle\) 各有 \((\mathbf Z/2)^r\) 为直因子。

在第二情形固定偶坐标 \(a\)，并设 \(\varepsilon=(-1)^{(c-1)/2}\)。若 \(p\mid a\)，三个对角 Legendre 符号都等于 \((\varepsilon c/p)\)，故当它为负时，迫使有**三个**精确阶二的循环直因子。若 \(p\mid c\)，设 \(\theta=(\varepsilon a/2\,/p)\)（分子在 \(\mathbf F_p\) 内计算），\(\rho=(-2/p)\)。三个对角符号依次为 \(\theta,\theta\rho,\theta\)。当 \(\rho=-1\) 时，\(\theta=1,-1\) 分别给 \(r=1,2\)；当 \(\rho=1\) 时，\(\theta=1,-1\) 分别给 \(r=0,3\)。这些计数只针对三个指定配对。若独立算得类群中精确阶二的循环因子少于 \(r\)，相应分支便被排除。

对 \(d\mid p-1\)，令 \(K_d\) 是 \(\mathbf Q(\zeta_p)\) 中的 \(d\) 次子域，\(E_d=LK_d\)。各共轭半理想与字符的范数计算将上述 \(r\) 个负项放大为 \(\mathrm{Cl}(E_d)\) 中 \(dr\) 个精确阶二的直因子。[各中间域的理想范数与 Artin 配对](FERMAT_EXACT_TWO_CLASS_FACTORS_IN_EVERY_CYCLOTOMIC_SUBFIELD_OF_THE_NORMAL_CLOSURE.md)

## 4. 三个负项在较小域上给出的无限二塔

若 \(r=3\)，下列两类域 \(E_d\) 各有无限处处非分歧 pro-\(2\) 扩张，且 \(2,p\) 的所有上素完全分裂：

* \(p\equiv1\bmod3,\ p\ge31,\ d=(p-1)/3\)；
* \(p\equiv1\bmod4,\ p\ge101,\ d=(p-1)/4\)。

设 \(t_0\) 是 \(E_d\) 在 \(2,p\) 上的素位总数。二处 \(L\) 全分歧，加入 \(d\) 次域后至多有 \(d\) 个素位。若 \(2^{p-1}\not\equiv1\bmod p^2\)，在 \(p\) 处 \(L\) 与 \(K_d\) 是互素次数 \(p,d\) 的全分歧域，合成只有一处。否则 \(L\) 的局部代数为 \(\mathbf Q_p\times\mathbf Q_p(\zeta_p)\)，与 \(K_d\) 的唯一完备化张量后有 \(1+d\) 处。因此 \(t_0\le 2d+1\)。[野素上的两个局部分解，§1](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

记 \(n_\infty=r_1(E_d)+r_2(E_d)\)。普通最大非分歧 pro-\(2\) 群的最小关系数减生成数至多为 \(n_\infty\)。再将 \(t_0\) 个 Frobenius 置为一，所得商的最小生成数 \(m\) 至少为 \(3d\)，由 §3 在指定素位分裂的字符可知。商的最小关系数减生成数至多为 \(n_\infty+t_0\)，因为添加 \(t_0\) 个关系后，线性独立的次数一关系可以与相应生成元成对消去。因此只需
\[
 (3d)^2/4-3d>n_\infty+2d+1
\]
即可由 Golod–Shafarevich 不等式推出无限性。第一个分支的 \(K_d\) 为全虚域，故 \(n_\infty=pd/2\)，两端之差为 \((p^2-24p+11)/12\)。第二个分支的 \(K_d\) 全实且 \(E_d\) 恰有 \(d\) 个实嵌入，故 \(n_\infty=d(p+1)/2\)，两端之差为 \((p^2-98p+33)/64\)。在各自给出的范围内两式均为正。此推论说明反例会迫使指定中间域出现无限塔。排除相应反例还要独立限制该域的类群或这种带分裂条件的扩张。[Hajir–Maire，第 2.1 定理及关系数估计](https://members.femto-st.fr/christian-maire/sites/members.christian-maire/files/content/fichiers/hajir_maire_ja.pdf#page=4)

## 5. 两坐标模 \(p\) 重合时的环类字符

现设 \(p\mid u-v\)。这是第一情形中唯一可能在前面矩阵中缺失的下标 \(s\)。记 \(e=v_p(u-v)\ge1\)，\(N_s=u^p-v^p\)，则 \(v_p(N_s)=e+1\)。又 \((-s/v)^p\equiv2\bmod p^2\)，故 \(2^{p-1}\equiv1\bmod p^2\)，二在 \(\mathbf Q_p\) 有 \(p\) 次根 \(\alpha_0\)。记 \(\mathfrak p_0,\mathfrak p_1\) 分别对应于 \(\mathbf Q_p,\mathbf Q_p(\zeta_p)\)。置 \(z=\alpha_0^2 uv/s^2\equiv1\bmod p\)。恒等式 \(1-z^p=(N_s/s^p)^2\) 及 \(v_p(1-z^p)=1+v_p(1-z)\) 给出 \(\mathfrak p_0\) 处 \(B_s\) 的赋值 \(2e+1\)。在另一分量可取 \(\alpha=\alpha_0\zeta_p\)，则 \(1-z\zeta_p^2\) 的赋值为一，因为 \(z-1\) 被 \(p\) 整除，\(1-\zeta_p^2\) 是素元。因此
\[
 (B_s)=\mathfrak p_0^{2e+1}\mathfrak p_1\,\mathfrak m_s^2,\qquad
 (\mathfrak m_s,p)=1 .                                                  \tag{3}
\]
这里 \(p\) 以外的半理想仍等于原稿 §1 的局部乘积。\(L(\sqrt{B_s})\) 在 \(\mathfrak p_0,\mathfrak p_1\) 均为驯分歧二次扩张，在其余各处非分歧，唯一实位分裂。所得字符 \(\chi_s\) 的有限导子恰为 \(\mathfrak f=\mathfrak p_0\mathfrak p_1\)。

令 \(O=\mathcal O_L,\ R=\mathbf Z[\alpha]\)。在 \(2\) 处 \(\alpha\) 是 Eisenstein 素元，给出局部整基。\(T^p-2\) 的判别式在 \(p\) 处赋值为 \(p\)，而 \(O\) 的局部判别式由 \(p-1\) 次全驯分歧分量给出，赋值为 \(p-2\)。故 \([O:R]=p\)。由两个上素均有 \(\bar\alpha=2\)，\(R\) 在 \(O/\mathfrak f=\mathbf F_p\times\mathbf F_p\) 的像是对角 \(\mathbf F_p\)。对角的原像已是指数 \(p\) 的子环，故等于 \(R\)，而 \(\mathfrak f\) 正是其导子。

在两颗 \(p\) 上素，驯分歧二次字符均在剩余单位上给 Legendre 符号。因此对局部剩余单位对 \((x_0,x_1)\)，其惯性读数为
\[
 \left(\frac{x_0x_1}{p}\right)=\left(\frac{x_0/x_1}{p}\right).
 \tag{4}
\]
这个字符在对角单位上平凡，故由模 \(\mathfrak f\) 的射线类群降到 \(R\) 的普通可逆理想类群 \(\operatorname{Pic}(R)\)。具体说，导子外理想在 \(R,O\) 间延拓与收缩互逆；环主理想关系允许主元在两颗素上取相同的非零剩余。式 (4) 正在这些主元上取一。导子正合列给出
\[
 A=\ker\bigl(\operatorname{Pic}(R)\longrightarrow\mathrm{Cl}(O)\bigr)
 \simeq\mathbf F_p^\times/
       \{\,\bar\epsilon_0/\bar\epsilon_1:\epsilon\in O^\times\,\}.
 \tag{5}
\]
特别，\(A\) 是阶整除 \(p-1\) 的循环群，\(\chi_s\) 限制到 \(A\) 是非平凡二次字符。由 (4)，每个全局单位都要满足 \((\bar\epsilon_0\bar\epsilon_1/p)=1\)。又 \(\bar\epsilon_0\equiv N_{L/\mathbf Q}\epsilon\bmod p\)，因为另一个局部范数的剩余是 \(\bar\epsilon_1^{p-1}=1\)。所以只要找到一件范数为一而在 \(\mathfrak p_1\) 的剩余为二次非剩余的单位，便排除整个重合分支。[导子的 Picard 群正合列，Proposition 2.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C03697B681D7010A1B99703D60AC1388/S1461157000000875a.pdf/picard-groups-and-refined-discrete-logarithms.pdf#page=3)

记 \(r_2(H)=\dim_{\mathbf F_2}H/2H\)。因为 \(\chi_s\) 检出 \(A\) 的生成元，\(A/2A\) 在 \(\operatorname{Pic}(R)/2\) 中的像有一维；由 (5) 得到仅由指数 \(p\) 决定的必要等式
\[
 r_2(\operatorname{Pic}(\mathbf Z[\sqrt[p]2]))=r_2(\mathrm{Cl}(L))+1 .
 \tag{6}
\]
若这两个二秩相等，则模 \(p\) 两坐标重合已被排除。当 \(p\equiv3\bmod4\) 时，\(A\) 的二主部恰有二阶，字符在这个二阶子群上给同构，故 \(\operatorname{Pic}(R)_{(2)}\simeq\mathrm{Cl}(O)_{(2)}\oplus\mathbf Z/2\)。当 \(p\equiv1\bmod4\) 时，(6) 仍然成立。

更一般地，固定任一满足上述 Wieferich 条件的 \(p\)，可直接由最大整环的单位和二挠理想类判定 (6)。令 \(V\) 为所有满足 \(v_{\mathfrak p_0}\gamma=v_{\mathfrak p_1}\gamma=0\) 且 \((\gamma)\) 是分式理想平方的 \(\gamma\in L^\times\)。则
\[
 \text{(6) 成立}\quad\Longleftrightarrow\quad
 \left(\frac{\bar\gamma_0/\bar\gamma_1}{p}\right)=1\quad(\gamma\in V).
\]
为证，取导子外分式理想群 \(I\)，其主理想子群记为 \(P\)。若右端成立，特别对所有单位成立，故 \((\gamma)\mapsto(\bar\gamma_0/\bar\gamma_1\,/p)\) 在 \(P\) 上良定义。它在 \(P\cap I^2\) 上为一，所以是 \(I/I^2\) 的子空间 \(P/(P\cap I^2)\) 上的线性泛函，可延拓到全空间。所得字符在满足对角剩余的主元上取一，因而定义 \(\operatorname{Pic}(R)\) 的字符，并在 (5) 的核上给出指定非平凡字符。反之，(6) 意味着存在一个环类二次字符在循环群 \(A\) 上非平凡，故在 \(P\) 上读出的就是 (4)，在 \(I^2\) 上取一，给出右端。实际检验只需要单位的生成元及 \(\mathrm{Cl}(O)[2]\) 一组基的导子外理想代表的平方主元：任意 \((\gamma)=\mathfrak c^2\) 模这些主元后是单位乘上一个平方。

环类字符还恢复缺失的矩阵行与列。取缺失列的理想为 (3) 的 \(\mathfrak m_s\)，可用列仍取 \(\mathfrak b_t\)，它们都与导子互素。对缺失行以外的可用行，删掉 \(p\) 的处理不改变非对角项，因为 \(p\mid F\) 时 \(s\equiv-2t\bmod p\)，从而 \(G\equiv9t^4\bmod p\)。对缺失行和可用列，列理想本来就与 \(p\) 互素。于是同一互反公式与 §§1–2 仍给出全部非对角项为一。缺失的对角项是
\[
 \chi_s(\mathfrak m_s)=
 \left(\frac{-1}{p}\right)\left(\frac{D^\star}{p}\right),\quad
 k=v_2(u-v),\quad D=\frac{u-v}{2^k p^e},\quad
 D^\star=(-1)^{(D-1)/2}D .                                            \tag{7}
\]
事实上它等于 \((p/|J|)\)，其中 \(J=N_s/(2^k p^{e+1})\) 是奇数。展开 \(u^p-v^p\) 得 \(J\equiv Dv^{p-1}\equiv D\bmod p\)。由两奇坐标之和被八整除以及奇数的奇次幂保持模八剩余，得 \(N_s/2^k\equiv(u-v)/2^k\bmod4\)，故 \(J\equiv pD\bmod4\)。这给 \(J^\star\equiv(-1)^{(p-1)/2}D^\star\bmod p\)，二次互反即给 (7)。式 (3) 单独并不赋予 \(\mathfrak m_s\) 的普通理想类二阶。这里的 (6) 来自导子核中的字符。[在 \(p=1093,3511\) 的 90 组局部数据上核验 (3)、(7)](verify_colliding_coordinate_ring_class_character.py)

## 6. 一个重合坐标对在每个中间域所迫使的环类二秩

仍设 \(p\mid u-v\)。沿用 \(d\mid p-1,\ h=(p-1)/d,\ E_d=LK_d,\ M=L\mathbf Q(\zeta_p)\)。记 \(\mathfrak f_d=\prod_{\mathfrak q\mid p}\mathfrak q\) 为 \(E_d\) 中的不同上素之积，令 \(R_d=\mathbf Z+\mathfrak f_d\subset\mathcal O_{E_d}\)。这正是要求各 \(p\) 上素剩余相等的整环子序。则
\[
 r_2(\operatorname{Pic}(R_d))=r_2(\mathrm{Cl}(E_d))+d
 \qquad (d\mid p-1).                                                   \tag{8}
\]
特别在正规闭包中，环类群二秩须恰比普通类群二秩大 \(p-1\)。条件 (8) 同时适用于原矩阵没有负对角项的分支。

具体地，\(p\) 在 \(M/\mathbf Q(\zeta_p)\) 完全分裂，标记它的 \(p\) 颗上素 \(P_j\)，使在 \(P_j\) 处 \(\alpha\zeta_p^j=\alpha_0\)（等号指局部嵌入）。置 \(B_i=s^2-(\alpha\zeta_p^i)^2uv\)。由 §5 的赋值计算及 \(M_{P_j}=\mathbf Q_p(\zeta_p)\)，
\[
 v_{P_j}(B_i)=
 \begin{cases}(p-1)(2e+1),&i=j,\\1,&i\ne j.\end{cases}                \tag{9}
\]
其中 \(H=\operatorname{Gal}(M/E_d)\) 固定指标零，其余指标分成 \(d\) 个长度为 \(h\) 的自由轨道。由 §4 的局部分解，\(E_d\) 有 \(d+1\) 颗 \(p\) 上素，均有剩余域 \(\mathbf F_p\)。\(M/E_d\) 在零号素的分歧指数为 \(h\)，在其余素完全分裂。对每个非零轨道 \(T\) 取 \(\beta_T=\prod_{i\in T}B_i=\mathrm N_{M/E_d}(B_j)\)（\(j\in T\)）。由 (9)，\(\beta_T\) 在 \(E_d\) 的 \(p\) 上素处的赋值模二行向量为
\[
           (1,\ e_T+(h\bmod2)\mathbf 1)\in\mathbf F_2^{1+d}.           \tag{10}
\]
零号坐标由 \(h/h=1\) 给出；任一非零轨道中，根据是否含 \(T\) 的同一指标，取到 \(h-1\) 或 \(h\) 个奇赋值。因 \(dh=p-1\) 为偶数，(10) 的行和均为零，非零号坐标的方块 \(I+hJ\) 可逆。故这 \(d\) 个向量张成全部偶权向量。

在 \(p\) 以外，各 \(B_i\) 在 \(M\) 中有偶赋值、在二处为平方。范数保持这些性质。在 \(E_d\) 的实位，实嵌入的 \(B_i\) 为正，复嵌入项成共轭对，故范数为正。于是 \(E_d(\sqrt{\beta_T})/E_d\) 的二次字符在 \(p\) 以外非分歧，在 \(p\) 处对单位的评价是把 (10) 与 \(d+1\) 个剩余 Legendre 位作内积。这些偶权行在对角单位上全取一，故字符均降至 \(\operatorname{Pic}(R_d)\)。导子正合列将 \(\operatorname{Pic}(R_d)\to\mathrm{Cl}(E_d)\) 的核表示为 \((\mathbf F_p^\times)^{d+1}/\operatorname{diag}(\mathbf F_p^\times)\) 的商，其二秩至多为 \(d\)。由 (10)，有 \(d\) 个字符在此核上仍独立，故该核在 \(\operatorname{Pic}(R_d)/2\) 中的像恰有维数 \(d\)，这就证明 (8)。

因此任取一件 \(p\)-单位 \(\gamma\in E_d^\times\)，若其分式理想为平方，则 \(\gamma\) 在这 \(d+1\) 颗上素的 Legendre 符号必须全部相同。证明是把所有 (10) 的字符作用在 \((\gamma)\) 上，或应用 §5 的主理想延拓判据。只要一件这样的元素在两处取异号，便排除了重合分支。若 \(p\equiv3\bmod4\)，式 (8) 还给
\[
    \operatorname{Pic}(R_d)_{(2)}
      \simeq \mathrm{Cl}(E_d)_{(2)}\oplus(\mathbf Z/2)^d .
\]
确实，导子核的二主部此时指数至多二，且被 (10) 的 \(d\) 个字符检测，所得截面使核成为直因子。这里增加的阶二因子位于环类群中；(8) 本身不要求 \(\mathrm{Cl}(E_d)\) 有非零二秩。

若同时在两个类群中商去位于 \(2abc\) 上的素理想类，(8) 的二秩之差仍恰为 \(d\)。所有 \(B_i\) 在这些素上都是局部平方，故各 \(\beta_T\) 的字符也在这些素上完全分裂；商去它们后，导子核在模二上的像继续被全部 \(d\) 个字符检测，且仍是原导子核的商。等价地，检验一件 \(p\)-单位 \(\gamma\) 的各地 Legendre 符号时，只需其在 \(2abc\) 以外有偶赋值。即使没有任何坐标分解，也可单独放宽二处的赋值条件。
