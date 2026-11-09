# 第二情形的作用核商域与小素数检测

设 \(p\ge7\)，\(K=\mathbb Q(\zeta_p)\)，\(\Delta=\operatorname{Gal}(K/\mathbb Q)\)。取一个非零的实单位字符类 \(k\)，假定相应的 \(L/K\) 是不分歧循环 \(p\) 次扩张。浅层和深层实单位都满足这个不分歧前提。本文只研究该字符的检测。使用检测行进行费马下降仍需 (P+) 以及[初始支撑判据](SECOND_CASE_CUSP_AND_TWO_RATIO_SEEDS.md)。

记 \(N=\operatorname{Gal}(L/K)\)，\(m=1-k\bmod(p-1)\)，\(U=\ker(\omega^m:\Delta\to\mathbb F_p^\times)\)，\(d=|U|\)，\(a=(p-1)/d\)。这里的 \(d\) 是作用核阶，与范数纤维文中的参数不同。\(m\) 为奇数，故 \(d\) 为奇数，\(a\) 为偶数。

## 1. 取商、判别式及准确的素数测试

如[有限零点窗口](SECOND_CASE_FINITE_ZERO_WINDOW.md)所述，\(p\) 上的分解群给出 \(G=N\rtimes\Delta\) 的补群。该补群中的 \(U\) 是 \(G\) 的中心子群。置
\[
E=K^U,\qquad B=L^U,\qquad M=L^\Delta.
\]
于是 \(B/E\) 是不分歧循环 \(p\) 次扩张，\(B/\mathbb Q\) 的群为 \(C_p\rtimes C_a\)，作用忠实，且 \(M\subseteq B,\ [M:\mathbb Q]=p\)。具体地，\(p\) 上的惯性群为 \(C_a\)，在 \(B\) 中也是分解群，在 \(E\) 上的相对惯性平凡。其余素数在 \(L/\mathbb Q\) 中不分歧。驯分歧判别式公式给出
\[
D_E=p^{a-1},\qquad D_B=p^{p(a-1)},\qquad
D_M=p^{(p-1)(1-1/a)}.
\]
最后一式来自 \(C_a\) 在 \(M\) 的 \(p\) 个嵌入上的仿射作用。它固定 0，在非零元素上有 \((p-1)/a\) 个自由轨道；惯性轨道数就是驯分歧判别式指数从总次数中扣除的量。

在 \(C_p\rtimes C_a\) 上，正规表示减去 \(C_a\) 的膨胀正规表示，等于仿射置换表示减去平凡表示后的 \(a\) 倍。确实，仿射变换 \(x\mapsto v+bx\) 在 \(b\ne1\) 时恰有一个不动点，在 \(b=1\) 时依 \(v=0\) 或 \(v\ne0\) 有 \(p\) 或 0 个不动点。对 Frobenius 的每次幂和在 \(p\) 处的惯性平均应用这个等式，给出
\[
\frac{\zeta_B(s)}{\zeta_E(s)}=
\left(\frac{\zeta_M(s)}{\zeta(s)}\right)^a. \tag{1}
\]
左边是 \(B/E\) 的非平凡 Hecke \(L\) 函数之积，故 \(\zeta_M/\zeta\) 全纯，其零点是 \(\zeta_M\) 的零点。

对 \(\ell\ne p\)，令 \(f=\operatorname{ord}_p(\ell)\)。若 \(\ell\bmod p\notin U\)，则 \(M\) 中恰有一个 \(\ell\) 上的次数一素理想，且原字符不可能在 \(K\) 上检测到。若 \(\ell\bmod p\in U\)，即 \(f\mid d\)，则 \(M\) 中次数一素理想个数为 \(p\) 或 0，分别对应原字符平凡或非平凡。后者用到 \(K/E\) 在 \(\ell\) 上的剩余次数为 \(f\)，故 \(K\) 上的 Artin 元是 \(E\) 上 Artin 元的 \(f\) 次幂，且 \(f\) 与 \(p\) 互素。

**二阶作用不存在。** 若 \(a=2\)，则 \(E\) 为判别式 \(-p\) 的虚二次域。不分歧 \(B/E\) 将迫使 \(p\mid h(E)\)。Minkowski 界给每个理想类一个范数不超过 \(X=(2/\pi)\sqrt p\) 的整理想。范数为 \(n\) 的整理想至多有 \(\tau(n)\) 个，逐素数看分裂、惰性、分歧即可。故
\[
h(E)\le \sum_{n\le X}\tau(n)\le X(1+\log X)
<\sqrt p(1+\log\sqrt p)<p,
\]
矛盾。因此真实不分歧单位字符的作用阶至少为 4。

## 2. 两种不同的检测范围

**允许不完全分裂。** 假设 \(\zeta_E,\zeta_M\) 满足 GRH。则存在绝对常数 \(C\)，使某个检测该字符的有理素数满足
\[
\ell\le C a^2(\log p)^2,\qquad \operatorname{ord}_p(\ell)\mid d. \tag{2}
\]
由 (1) 可对 \(\zeta_B\) 使用 GRH。用[小素数检测](SECOND_CASE_SMALL_PRIME_DETECTION.md)的权重 \(1-N\mathfrak q^j/x\) 比较 \(S_E(x)-S_B(x)/p\)。沿用 [Grenié–Molteni 的显式公式](https://arxiv.org/abs/1312.4465)，主项为 \((1-1/p)x/2\)，误差为
\[
O\big(a\log p\,\sqrt{x}+a\log x+a\log p\big)
\]
且常数绝对，因为 \(n_E=a,\ n_B=pa,\ \log D_B=p\log D_E\)。该差逐项非负，仅保留 Artin 非平凡且幂次不被 \(p\) 整除的项。\(p\) 在 \(B/E\) 中完全分裂，不贡献。去掉所有总剩余幂次至少二的项损失 \(O(a\sqrt{x})\)，由 \(\theta(y)\ll y\) 和 \(\sum_{j\ge2,\ 2^j\le x}x^{1/j}\ll\sqrt{x}\) 得到。取 \(x=C a^2(\log p)^2\)，对充分大的绝对 \(C\)，剩余主项为正。这给 \(E\) 的一个素数范数检测理想。因 \(E/\mathbb Q\) 是 Galois，\(\ell\) 在 \(E\) 中完全分裂，故 \(\ell\bmod p\in U\)，并由第 1 节传给 \(K\)。

式 (2) 不保证 \(\ell\) 进入初始支撑。若 \(f=1\)，还需核对 \(p^2\nmid\ell-1\) 和分裂范围；若 \(f>1\)，可逐颗使用[无例外范数判据](SECOND_CASE_NORM_FIBRE_NO_EXCEPTIONS.md)或[两比值判据](SECOND_CASE_CUSP_AND_TWO_RATIO_SEEDS.md)。将 \(E\) 上次数一误读为 \(K\) 上次数一会跳过这一缺口。

**保留完全分裂并排除 \(\ell\equiv1\bmod p^2\)。** 无需 GRH，存在绝对常数 \(C'\)，使某个检测素数满足
\[
\ell\equiv1+p\bmod p^2,\qquad \ell\le p^{C'a}. \tag{3}
\]
令 \(K_2=\mathbb Q(\zeta_{p^2})\) 并取 \(L_2=LK_2\)。因为 \(K_2/K\) 在 \(p\) 上全分歧而 \(L/K\) 不分歧，交集是 \(K\)。记 \(\widetilde U\) 为 \(U\) 在 \(\operatorname{Gal}(K_2/\mathbb Q)\) 中的原像，则
\[
H=\operatorname{Gal}(L_2/E)=N\times\widetilde U,\qquad |H|=p^2d.
\]
目标取 \(\operatorname{Gal}(L_2/\mathbb Q)\) 中 \((v,1+p)\) 的共轭类，其中 \(v\in N\setminus\{0\}\)。该元素在 \(H\) 中，并且其 \(K_2\) 投影在共轭下不变。

每个 \(H\) 的一维特征是 \(B/E\) 的不分歧特征与 \(K_2/E\) 的特征之积。后者诱导到 \(\mathbb Q\) 后分解为 \(a\) 个导子整除 \(p^2\) 的 Dirichlet 特征。导子归纳公式给 \(D_E\,N_{E/\mathbb Q}\mathfrak f\le p^{2a}\)，不分歧扭曲不改变有限处导子，故 \(N\mathfrak f\le p^{a+1}\)。[Thorner–Zhang §1.1–1.2](https://arxiv.org/html/2412.01802v2#S1.SS2) 的参数在阿贝尔子群 \(H\) 上为 \(d_H=1\)、\(q=D_E(\max N\mathfrak f)^2\le p^{3a+1}\)，以及 \(\mathcal Q\le a^a p^2d\,p^{3a+1}\)。代入其定理 1.3，因 \(a\le p-1,\ d<p\)，所得上界为 \(p^{O(a)}\)，即 (3)。这里使用的是该定理中已有的阿贝尔子群范围。对固定 \(a\) 得到关于 \(p\) 的多项式界，但给出的指数不能保证 \(\ell\le p^3/120\)。近期相对误差定理据此尚未补上所需的无条件下降。

## 3. 复算

[程序](second_case_action_kernel_detection_checks.py)枚举半直积模型的 Frobenius 幂，分别检查惯性轨道、置换字符等式、所有剩余次数的检测传递，以及加上模 \(p^2\) 条件后的阿贝尔子群和共轭类。另对 \(p=67,\ k=58\) 直接计算两个剩余域的圆分单位字符，分别使用完全分裂和三次剩余的素数。该例验证真实浅层检测的两种形态，未断言存在对应的非零深层类。[证书](second_case_action_kernel_detection_checks.json)

这一阶段把检测的有效参数从圆分域次数 \(p-1\) 缩到实际作用阶 \(a\)，并分开了短界与完全分裂要求。仍需证明有检测行通过初始支撑判据，或建立足够强的其他下降。已有指数覆盖不变。
