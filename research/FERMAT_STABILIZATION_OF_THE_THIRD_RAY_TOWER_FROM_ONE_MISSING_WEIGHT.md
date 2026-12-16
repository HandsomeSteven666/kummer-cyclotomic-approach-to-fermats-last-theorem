# 第三权射线塔的类群稳定判据与第一层的无限野素分裂类域塔

设 \(p\ge37,\ p\equiv1\bmod3,\ m=(p-1)/3\)，\(F=\mathbf Q(\zeta_p)^{\Delta[3]}\)。在第二情形秩六 A、D 候选谱中，\(F\) 的普通 \(p\) 类群只在非平凡偶权 \(\alpha=(1-d)/3\)，且恰需两个生成元。取第三权的唯一 \(\mathbf Z_p\) 射线扩张 \(M_\infty/F\)，第 \(n\) 层为 \(M_n,\ M_0=F\)。其第 \(n\ge1\) 层在唯一野素全分歧，其余有限素不分歧，导子为 \(\mathfrak p_F^{\,2+(n-1)m}\)。驯补 \(\Gamma\) 循环、阶 \(m\)，以忠实 Teichmüller 特征 \(\tau\) 作用于 \(\mathrm{Gal}(M_\infty/F)\)。这条射线塔单独由第三权确定。[射线塔的构造与各层导子](FERMAT_RANK_SIX_RAY_TOWER_AND_INTEGRAL_NORMS.md)

以下 \(A_n\) 表示各层的普通 \(p\) 类群，或同时表示各层的野素分裂 \(p\) 类群。记 \(B_1=\ker(A_1\to A_0)\)，箭头为范数，\(X=\varprojlim_N A_n\)。令 \(\exp(A_0)=p^h\)。底域的野素为主，两种 \(A_0\) 相同。

第 5 节证明一个对 A、D 两个候选谱都成立的必要条件，独立于首层缺权与否。每个 \(n\ge1\)，\(M_n\) 的最大处处非分歧、野素完全分裂 pro-\(p\) 扩张均为无限次。若 \(J/F\) 是完整普通 Hilbert \(p\) 类域，\(a=[J:F]\ge p^2\)，则分裂类群的相对范数核在 \(JM_n/J\) 上还有显式商 \((\mathbf Z/p^n)^{a-1}\)。第 1 至 4 节讨论各基域 \(M_n\) 自身的阿贝尔类群；其稳定与从同一个 \(M_n\) 开始迭代取分裂类域所得的无穷性可以同时成立。

**定理【本稿推导】。** 若第一层分裂相对核的 \(\alpha\) 分量为零，则下列结论对普通和分裂两条类群塔同时成立。

1. \(X\) 是有限群，且 \(\exp X=\exp A_0\)。第 \(h\) 层已经稳定，即 \(X\to A_n\) 对一切 \(n\ge h\) 都是同构。
2. 对每个 \(n\)，\(A_0\) 向 \(A_n\) 的主化核恰是 \(A_0[p^n]\)。特别所有底层 \(p\) 类在第 \(h\) 层均主化。
3. 存在驯群纯权的整参数 \(Z\)，\(Z^m X=0\)，且有与范数相容的显式公式
\[
          A_n=X/p^n ZX,\qquad
          \ker(A_n\to A_0)=ZX/p^n ZX.                                 \tag{1}
\]
沿 \(\alpha,\alpha+1,\ldots,\alpha+m-1\) 各权，乘 \(Z\) 从 \(X^{(\alpha)}=A_0\) 起给逐项满射，末项再乘 \(Z\) 为零。故每一个权的整群都可由至多两个底层类生成。

假设正是主化与单位范数二择中的 \(b_\alpha=0\)。特别当首层分裂相对类数的 \(p\) 赋值 \(V<m+3\) 时，几何给出的两条独立首块已强迫这个假设成立。一个直接的排除条件是，对某个 \(n\ge h\)，任一类群塔的第 \(n+1\) 层仍严格增长，并且前述 \(V<m+3\)。[首层二择的证明](FERMAT_CYCLIC_DEGREE_P_CLASS_AND_S_UNIT_NORM_DEFECTS.md) · [普通与分裂相对核的精确区别](FERMAT_CUBIC_LOCAL_MODULE_ON_THE_DEGREE_P_CLASS_GROUP.md)

## 1. 有限层精确控制

记 \(\gamma\) 为 \(\mathrm{Gal}(M_\infty/F)\) 的拓扑生成元，\(\Lambda=\mathbf Z_p[[T]],\ T=\gamma-1\)，\(\omega_n=\gamma^{p^n}-1\)。对 \(N\ge n\)，理想范数给
\[
                            A_N/\omega_n A_N=A_n.                      \tag{2}
\]
取 \(M_N\) 的普通或分裂 Hilbert \(p\) 类域。其在 \(M_n\) 上的伽罗瓦群由 \(A_N\) 扩张循环群 \(\mathrm{Gal}(M_N/M_n)\)。唯一野素的一个惯性子群同构映往该循环群，因为 \(M_N/M_n\) 全分歧而上域在 \(M_N\) 上不分歧。杀去此惯性、其共轭及交换子，就得到普通不分歧阿贝尔商 \(A_N/\omega_n A_N\)；分裂版本的分解群等于惯性，论证相同。\(M_n\) 的相应类域延拓到 \(M_N\) 又包含在所取类域内，Artin 互反把商映射识别为理想范数。

尤其范数满射。在 (2) 取逆极限，得 \(X/\omega_n X=A_n\)。具体地，若兼容元 \(z\in X\) 在第 \(n\) 层为零，各层均有 \(\omega_n y_N=z_N\) 的解；任意有限批兼容的解可在其中最高层一次选择后取范数，用紧致性得到兼容的全部原像。\(X\) 作为紧 \(\Lambda\)-模有限生成，因为 \(X/(p,T)X=A_0/p\) 有限，由拓扑 Nakayama，或从有限层同时提升若干生成元可得。[Sharifi，岩泽模的紧 Nakayama 与结构理论](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch02.html)

## 2. 驯权之间的整控制

对驯群在 \(\Lambda\) 上的共轭作用取幂等投影
\[
 Z=e_\tau(\gamma-1),\qquad Z_n=e_\tau(\gamma^{p^n}-1).
\]
\(\delta\in\Gamma\) 将 \(\gamma\) 送到 \(\gamma^{\tau(\delta)}\)。因此 \(Z=T+O(T^2)\)，给出整形式参数 \(\Lambda=\mathbf Z_p[[Z]]\)，且 \(\delta Z=\tau(\delta)Z\)。同一个变量代换给 \(Z_n=\omega_n\) 乘 \(\Lambda\) 单位，而它的 \(T\) 一次系数为 \(p^n\)。于是
\[
      Z_n/Z\in R=\mathbf Z_p[[Z^m]],\qquad
      Z_n/Z=p^n+Z^m u_n,\quad u_n\in R.                               \tag{3}
\]
这里不变环的等式逐次幂检验，因为 \(\tau\) 有精确阶 \(m\)。\(\Lambda\) 在 \(R\) 上自由秩 \(m\)。

由 (2)，\(A_0=X/ZX\)，\(B_1=ZX/(Z_1/Z)ZX\)。在 \(R\) 上取 \(\alpha\) 幂等分量得到 \((ZX)^{(\alpha)}/(Z_1/Z)(ZX)^{(\alpha)}=0\)。\(Z_1/Z\in(p,Z^m)\) 在 \(R\) 的极大理想中，且 \((ZX)^{(\alpha)}\) 是有限生成 \(R\)-模。Nakayama 给
\[
                              (ZX)^{(\alpha)}=0 .                      \tag{4}
\]
从任何权开始，连续乘 \(Z\) 的前 \(m\) 步内必一次落在 \(\alpha\)，且该向量同时在 \(ZX\)。因此 \(Z^mX=0\)。分裂塔直接适用。普通首层相对核向分裂首层相对核的核由野素类生成，纯驯权为零，而 \(\alpha\ne0\)。所以普通塔也满足同一个假设。

因为 \(A_0\) 仅有 \(\alpha\) 权，式 (4) 说明 \(X^{(\alpha)}\to A_0\) 为同构，任一其他 \(X^{(\alpha+j)}\) 都是 \(ZX^{(\alpha+j-1)}\)。各权的 \(p\) 指数均不超过 \(p^h\)，每权均有限，故 \(X\) 有限且与 \(A_0\) 同指数。由 (3) 与 \(Z^mX=0\) 得 \(Z_nX=p^n ZX\)，代入 (2) 即得 (1)。理想延拓 \(A_0\to A_n\) 保持 \(\alpha\) 权；\(A_n^{(\alpha)}=A_0\) 的识别由范数给出，而范数与延拓的复合是乘 \(p^n\)，故主化核正是 \(A_0[p^n]\)。

上述推理还给适用于任意底层谱的一条结论。在一条只有一个分歧素、且该素全分歧的 \(\mathbf Z_p\) 塔中，若有阶 \(m\mid p-1\) 的驯群以忠实特征作用在塔群，且首层相对核缺失任何一个驯权，则 \(Z^mX=0\) 且 \(X\) 有限。事实上 (4) 适用于该缺失权，得到幂零性；\(X/ZX=A_0\) 有限，再对 \(Z\) 幂滤过即可。故在这种塔中，若类群任意高层仍不稳定，首层相对核必须在所有 \(m\) 个权上都非零。对于三循环 A、D 型，单凭已知资料仍不能排除这里证明的稳定分支。

## 3. 从首层最长链确定整座塔的增长形式

令 \(e=p-1,\ H=TX=ZX\)。记 \(n_{\max}\) 为 \(B_1\) 作为 \(\mathbf Z_p[\zeta_p]\) 模的最长一致化元链的长度，零群取零。

**定理【本稿推导】。** 若 \(n_{\max}<e\)，则 \(H,X\) 都是有限生成 \(\mathbf Z_p\) 模，并且对所有 \(n\ge0\) 都有
\[
            A_n=X/p^nH,\qquad \ker(A_n\to A_0)=H/p^nH.                 \tag{5}
\]
于是设 \(W\) 为 \(H\) 的有限挠子群，\(q=\operatorname{rank}_{\mathbf Z_p}H\)，则逐层相对类数满足
\[
 v_p\frac{|A_n|}{|A_{n-1}|}
       =q+\dim_{\mathbf F_p}p^{n-1}W/p^n W,\qquad n\ge1 .             \tag{6}
\]
序列单调不增，最终等于 \(q=mu\)，其中 \(0\le u\le\min_t\dim_{\mathbf F_p}B_1^{(t)}\)。对每个权 \(t\) 还精确有 \(\dim_{\mathbf F_p}W^{(t)}/pW^{(t)}=\dim_{\mathbf F_p}B_1^{(t)}-u\)。特别，只要首层相对类数赋值 \(V<e\)，全部结论都适用。已知两条链时更精确的判别只需其中较长的一条短于 \(e\)。普通塔也可用普通的首层链长单独判定。

**证明。** 令 \(D_j=\sum_{a=0}^{p-1}\gamma^{a p^{j-1}}\ (j\ge1)\)，于是 \(\omega_n X=D_1\cdots D_nH\)。由 (2)，\(B_1=H/D_1H\)。在 \(\mathbf F_p[[T]]\) 中 \(D_1=T^{e}\)，因此 \(\overline H=H/pH\) 满足
\[
         \overline H/T^e\overline H=B_1/pB_1.
\]
右端被 \(T^{n_{\max}}\) 消去，因为 \(\sigma-1\) 在首层的圆分环中为一致化元。故 \(T^{n_{\max}}\overline H=T^e\overline H\)。两次幂的差为正，对有限生成 \(\mathbf F_p[[T]]\) 模 \(T^{n_{\max}}\overline H\) 应用 Nakayama 得其为零。于是 \(\overline H\) 是有限维 \(\mathbf F_p\) 空间，\(T^{e-1}H\subset pH\)。紧 Nakayama 给 \(H\) 在 \(\mathbf Z_p\) 上有限生成，\(X/H=A_0\) 有限使 \(X\) 也如此。具体地，从 \(\overline H\) 的一组基取提升，其 \(\mathbf Z_p\) 张成是闭模，所得商等于其自身的 \(p\) 倍；紧阿贝尔 pro-\(p\) 群的任一非零商都有阶 \(p\) 商，所以此商为零。

写 \(T'=\gamma^{p^{j-1}}-1\in T\Lambda\)。展开
\[
         D_j=p+\binom p2 T'+\cdots+\binom p{p-1}T'^{p-2}+T'^{e}.
\]
中间各项把 \(H\) 送入 \(pTH\)，末项亦然，因为 \(T^eH\subset pTH\)。所以 \(D_jH\subset pH\)，且 \(pH=D_jH+T(pH)\)。对 \(pH/D_jH\) 用 Nakayama 即得 \(D_jH=pH\)。各 \(D_j\) 可交换，逐项得 \(\omega_n X=p^nH\)，从而 (5)、(6) 成立。

在 \(H\otimes\mathbf Q_p=X\otimes\mathbf Q_p\) 上，乘 \(Z\) 为自同构，因为 \(ZX=H\) 的指数有限。它把权 \(t\) 送到 \(t+1\)，故所有权的有理维数均为同一整数 \(u\)。由 (5)，\(B_1=H/pH\)。将各权有限生成的 \(\mathbf Z_p\) 模按自由和有限挠分解，即得上述维数及上界。证毕。

对于第二节的缺权分支，还能只用有限资料给 \(X\) 的阶设上界。把底层写为 \(A_0=\mathbf Z/p^{h_1}\oplus\mathbf Z/p^{h_2}\)，\(h_1\ge h_2\)，按 \(n_1\ge n_2\) 排列同种首层的两个链长。两者皆小于 \(m\)，故由 (1) 的 \(B_1=H/pH\)，第 \(\alpha+j\) 权的 \(X\) 在 \(1\le j<m\) 时，其 \(p\) 秩为 \(\#\{i:n_i\ge j\}\)。该权群是 \(A_0\) 的商。把各权群可取到的最大长度相加得
\[
             v_p|X|\le (1+n_1)h_1+(1+n_2)h_2.                         \tag{7}
\]
若 \(A_0\) 为初等阿贝尔群，第一级已稳定，且 (7) 为等式。这里的条件均为塔增长和主化所必须满足的限制；目前仍需从费马几何中独立推出与其中某项相抵触的事实，才能排除相应分支。

## 4. 次数 \(p^n\) 非正规域的全部 \(p\) 秩

固定同一个驯补群 \(\Gamma\)，取 \(L_n=M_n^\Gamma\)，故 \([L_n:\mathbf Q]=p^n\)。记 \(C(L_n)\) 为与 \(A_n\) 同种的普通或分裂类群的 \(p\) 部分。在第三节的假设下，对每个 \(n\ge1\) 有
\[
 C(L_n)=H^{(0)}/p^nH^{(0)},\qquad
 d_p C(L_n)=d_p C(L_1),\qquad
 \exp C(L_n)\mid p^n.                                                  \tag{8}
\]
事实上，驯次数的延拓与范数识别 \(C(L_n)=A_n^\Gamma\)，而 \(X^\Gamma=H^\Gamma\)，因 \(A_0\) 无平凡权。取 (5) 的平凡分量就得到 (8)。在层间，这些同构也与范数相容，因为 \(M_{n-1},L_n\) 在 \(L_{n-1}\) 上线性无交，且其复合为 \(M_n\)，理想范数与向 \(M_n\) 的基变换相容。故如果首个次数 \(p\) 域的分裂类群的 \(p\) 部分为零，则整串次数 \(p^n\) 的分裂类群的 \(p\) 部分均为零，普通情形亦然。若首层非零，整串域的 \(p\) 秩仍完全由同种首层秩确定。

在缺权分支还可写成 \(H^{(0)}=Z^{2k}X^{(\alpha)}\)，由 \(A_0\) 满射，所以 (8) 中的群都只有至多两名生成元且指数同时整除 \(p^h\)。更具体地，设 \(H^{(0)}=\bigoplus_i\mathbf Z/p^{a_i}\)，则 \(C(L_n)=\bigoplus_i\mathbf Z/p^{\min(a_i,n)}\)，并且 \(d_pC(L_1)=\#\{i:n_i\ge2k\}\)。这把首层链长度条件落实为可在这些次数逐层乘 \(p\) 的非正规子域上核验的限制。

## 5. 第一射线层即有无限野素分裂塔

令 \(C(E)=\mathrm{Cl}(\mathcal O_E[1/p])\{p\}\)，\(J\) 为 \(F\) 的完整普通 Hilbert \(p\) 类域，\(a=[J:F]=|A_0|\)，\(Y_n=JM_n\)。以 \(c\) 记给定复嵌入的复共轭，负分量用上标 \(-\) 表示。

**定理【本稿推导】。** 对三循环 A、D 两型及任意 \(n\ge1\)，有满射
\[
   \bigl(\ker (N_{Y_n/J}: C(Y_n)\longrightarrow C(J))\bigr)^-
                \twoheadrightarrow(\mathbf Z/p^n)^{a-1}.               \tag{9}
\]
对每个 \(n\ge1\)，\(M_n\) 的最大处处非分歧且野素完全分裂的 pro-\(p\) 扩张是无限次的。

**底层 Hilbert 类域的复共轭。** \(J/\mathbf Q\) 正规，\(\mathrm{Gal}(J/F)=A_0\) 只有偶权，故 \(c\) 在 \(A_0\) 上的作用为一。复共轭是 \(\mathrm{Gal}(F/\mathbf Q)\) 中相应元在 \(J\) 上唯一的二阶提升，因为任一别的提升形如 \(s c\)，其中 \(s\in A_0\) 且 \((s c)^2=s^2\)。因此它在 \(\mathrm{Gal}(J/\mathbf Q)\) 中中心化，\(J\) 为 CM 域。野素在 \(F\) 是主理想，故在 \(J/F\) 完全分裂，\(J\) 有 \(a\) 颗野素。每颗的分解群同构映往 \(\mathrm{Gal}(F/\mathbf Q)\)；其二阶元即 \(c\)，故每颗均被 \(c\) 固定。又因 \([K:F]=3\) 且 \([J:F]\) 为 \(p\) 幂，\(J\) 不含 \(\mu_p\)。对任一全局单位 \(u\)，\(u/c(u)\) 的全部共轭绝对值均为一，故为单位根，阶素于 \(p\)。于是全局单位的 \(p\) 进完备群只有正分量。

**同时指定各颗野素的局部商。** 记 \(P_\infty=\mathrm{Gal}(JM_\infty/J)=\mathrm{Gal}(M_\infty/F)\simeq\mathbf Z_p\)，这由全分歧及 \(J/F\) 非分歧给出。每颗 \(v\mid p\) 处的 \(Y_n/J\) 均全分歧，局部单位的 \(p\) 进完备群 \(U_v\) 由局部互反满射到 \(P_\infty\)。记映射为 \(f_v\)。\(c\) 在 \(P_\infty\) 上作用为 \(-1\)，因为射线特征 \(\tau\) 为奇。于是 \(\oplus f_v:\oplus_{v\mid p}U_v\to P_\infty^{\,a}\) 逐坐标消去所有全局单位。

令 \(\mathfrak X_J\) 为 \(J\) 上野素外非分歧的最大阿贝尔 pro-\(p\) 扩张群。射线正合列经 \(p\) 进完备后为
\[
 \overline{\mathcal O_J^\times}\longrightarrow
 \bigoplus_{v\mid p}U_v\longrightarrow\mathfrak X_J
 \longrightarrow\mathrm{Cl}(J)\{p\}\longrightarrow0 .
\]
首项意指全局单位的局部闭包。将 \(\mathfrak X_J\) 除去 \(\oplus_v\ker f_v\) 的像，再取 \(c\) 负分量为商群 \(D\)。上述闭包已包含于这一直和核，且每个局部商均纯负。随之有正合列及满射
\[
 0\longrightarrow I=\bigoplus_{v\mid p} I_v
   \longrightarrow D\longrightarrow\mathrm{Cl}(J)\{p\}^{-}\longrightarrow0,
 \qquad D\xrightarrow{\ \ell\ }P_\infty,\qquad I_v\simeq\mathbf Z_p. \tag{10}
\]
这里 \(I_v\) 是 \(v\) 的惯性。因 \(JM_\infty/J\) 本身为该射线扩张的负商，\(\ell\) 存在；按 \(f_v\) 识别后，\(\ell\) 在每个 \(I_v\) 均为恒等，各坐标在 \(I\) 上按和相加。对于 \(D\) 对应的域，任一 \(v\) 的分解群模 \(I_v\) 来自局部不分歧扩张，\(c\) 在其上平凡。事实上 \(c\) 固定 \(v\)，在剩余域上与 Frobenius 交换。分解群由阿贝尔性不依赖上方素的选择。该分解群模惯性同时是纯负 pro-\(p\) 群的子商，\(p\) 奇，故为零。于是 (10) 中各颗野素的分解群均等于 \(I_v\)。

**野素分裂的有限商与相对范数。** 令 \(\Omega_n/J\) 对应 \(D/p^nI\)。它包含 \(Y_n\)，其每颗野素的分解群 \(I_v/p^nI_v\) 同构映往 \(\mathrm{Gal}(Y_n/J)=\mathbf Z/p^n\)，故 \(\Omega_n/Y_n\) 处处非分歧且所有野素完全分裂。由 (10)，其阿贝尔群 \(Q_n=\mathrm{Gal}(\Omega_n/Y_n)\) 满足
\[
 0\longrightarrow I_n^0\longrightarrow Q_n
   \longrightarrow\mathrm{Cl}(J)\{p\}^{-}\longrightarrow0,\qquad
 I_n^0=\ker\big((\mathbf Z/p^n)^a\xrightarrow{\,\sum\,}\mathbf Z/p^n\big).
                                                                         \tag{11}
\]
末映射满是因为可调整一个惯性坐标，使任一提升的 \(\ell\) 值模 \(p^n\) 为零。每个 \(v\mid p\) 在 \(J\) 的类均为正权，所以 \(\mathrm{Cl}(J)\{p\}^{-}=C(J)^{-}\)。Artin 映射 \(C(Y_n)\twoheadrightarrow Q_n\) 的负分量仍满，因 \(Q_n\) 纯负。它与 (11) 末箭头的复合就是理想范数到 \(C(J)^{-}\)，由 Artin 互反的范数相容性可见。对 \(I_n^0\) 中任一元取负分量原像，即得范数核的满射 (9)。特别 \(d_p C(Y_n)\ge a-1\)，因为有限阿贝尔 \(p\) 群的子群所需生成元数不超过全群的生成元数。

**从第一射线层推出无穷性。** \(a\ge p^2\)，因为 \(A_0\) 的 \(p\) 秩为二。域 \(Y_1\) 有 \(a\) 颗野素、没有实嵌入，\(r_2(Y_1)=apm/2\)。令 \(d,r\) 分别为其野素分裂 pro-\(p\) 塔的极小生成元数和关系数，未附加分裂条件的二数记为 \(d_0,r_0\)。Shafarevich 的普通非分歧关系界给 \(r_0\le d_0+r_2(Y_1)\)。杀去 \(a\) 颗野素的 Frobenius 至多添 \(a\) 条关系且至多损失 \(a\) 名生成元，故
\[
              d\ge a-1,\qquad r\le r_0+a\le d+r_2(Y_1)+2a .
\]
把一个有限陈示化为极小陈示只会减少关系数。对 \(d\ge a-1\)，函数 \(d^2/4-d\) 单调递增，且
\[
 (a-1)^2-4\big(a-1+apm/2+2a\big)
       =a(a-2pm-14)+5>0
\]
由 \(a\ge p^2,\ m=(p-1)/3,\ p\ge37\) 得到。故 \(r<d^2/4\)，Golod–Shafarevich 定理给 \(Y_1\) 的野素分裂塔无限。[普通关系数与分裂关系](FERMAT_FIRST_CASE_ORDINARY_CLASS_TOWERS_AT_SHALLOW_DEPTH.md) · [Golod–Shafarevich 判别，Ershov 定理 4.1](https://arxiv.org/pdf/1206.0490#page=16)

\(Y_1/M_1\) 是 \(J/F\) 的基变换，在所有有限素不分歧，野素完全分裂，且为 Galois \(p\) 扩张。\(Y_1\) 的最大分裂塔具有这些同样的局部条件，其对 \(M_1\) 正规且仍为 pro-\(p\) 扩张。因此 \(M_1\) 也有无限分裂塔。再向每个 \(M_n\) 作有限基变换，不分歧和完全分裂均保留，无限次性也保留。式 (9) 给出 \(Y_n/J\) 的相对阿贝尔类；判定 \(M_n/F\) 自身的相对阿贝尔类是否继续增长，仍需该塔上的额外输入。

**可独立使用的 CM 域推论【上述证明的一般形式】。** 设 \(J\) 为 CM 域，\(p\) 为奇素数。设其 \(b\) 颗 \(p\) 上素都被复共轭固定，\(Y_\infty/J\) 是仅在这些素处分歧、各处均全分歧的 \(\mathbf Z_p\) 扩张，并且复共轭在扩张群上取逆。则对各 \(n\ge1\)，式 (9) 中的 \(a\) 可换成 \(b\)。若进一步有
\[
        b\ge3,\qquad (b-1)^2>4\bigl(b-1+p[J:\mathbf Q]/2+2b\bigr),
\]
则每个 \(Y_n\) 均有无限的处处非分歧、全部 \(p\) 上素完全分裂的 pro-\(p\) 塔。确实，每个单位 \(u\) 的 \(u/c(u)\) 是单位根，它在每个无挠的局部 \(\mathbf Z_p\) 商内为零。因 \(p\) 为奇数且 \(c\) 取逆，这已使 \(u\) 自身的局部像为零，故此一般形式也容许 \(J\) 含 \(p\) 次单位根。其余局部射线群、范数及关系数论证逐项如 (9)–(11)，此时第一层的复位数为 \(p[J:\mathbf Q]/2\)。本题取 \(b=a,\ [J:\mathbf Q]=am\) 即回到前述数值界。
