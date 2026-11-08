# 从独立算术筛推出第一情形的有限覆盖

第一情形的两条必要条件分别由本项目的反射差和特征消去推出。与已发表的两项有限算术结果组合，得到 \(p<10^{11}\) 的两条排除路径，其中费马商路径覆盖 \(p<6.7\cdot10^{15}\)。引用的计算只筛整数同余。本页的费马方程推导在手稿中逐步展开。

## 高指标 Bernoulli 路径

若 \(p\ge5\) 有第一情形反例，在 \(t=Y/(X+Y)\bmod p\) 的重排轨道上，\(\Delta_{p-3}=0\) 将强迫 \(\kappa_3(t)=t(1-t)(1-2t)\) 恒为零。由于 \(t\ne0,1\)，这要求每个参数均为 \(1/2\)，但其倒数为 \(2\ne1/2\)（\(p\ge5\)）。所以 \(\Delta_{p-3}=1\)。由 Stickelberger 消去，\(p\mid\mathrm{num}(B_{p-3})\)。这个步骤沿用 [反射差与结式手稿](FIRST_CASE_CUMULANT_INCIDENCE.md) 的基础。

[Booker、Hathi、Mossinghoff 和 Trudgian 的定理 1.1](https://doi.org/10.1007/s11139-021-00438-3) 对 \(p<10^{11}\) 穷尽此 Bernoulli 条件，只剩 \(16843,2124679\)。另一方面，第一情形还要求 \(q_p(2)=0\)，见 [特征消去手稿第 1、4 节](FIRST_CASE_FOURTH_TEICH_LIFT.md)。两指数的 \(q_p(2)\) 分别为 \(4352,1913833\)，均非零。指数 3 由主稿的初等证明覆盖。

## 费马商路径

同一特征消去手稿还推出 \(q_p(3)=0\)。[Dorais 和 Klyve 的有限筛](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.pdf) 在 \(p<6.7\cdot10^{15}\) 的范围将 \(q_p(2)=0\) 的候选缩到 \(1093,3511\)。这两个指数的 \(q_p(3)\) 分别为 \(312,7\)，均非零。因此引用该项有限筛可覆盖这个更大范围的第一情形。

[PrimeGrid 的分布式计算记录](https://www.primegrid.com/forum_thread.php?id=10037&nowrap=true) 另报告 \(p<2^{64}\) 未发现新增底数 2 的 Wieferich 素数。若把其区间覆盖声明也作为有限输入，同一推论覆盖 \(p<2^{64}\)。本页单独登记这一计算报告，正式的文献辅助界采用上面期刊论文的范围。

## 复算四个指数

以下脚本仅用 Python 标准库。素性用试除，模幂分别用内置函数和手写递推复算。表中费马商取 \((a^{p-1}-1)/p\bmod p\) 的最小非负代表。

~~~python
from math import isqrt

def binary_power(base, exponent, modulus):
    result = 1
    for bit in bin(exponent)[2:]:
        result = result * result % modulus
        if bit == "1":
            result = result * base % modulus
    return result

expected = {
    1093: (0, 312),
    3511: (0, 7),
    16843: (4352, 9972),
    2124679: (1913833, 1547524),
}
for p, quotients in expected.items():
    assert all(p % d for d in range(2, isqrt(p) + 1))
    for a, q in zip((2, 3), quotients):
        residue = pow(a, p - 1, p * p)
        assert residue == binary_power(a, p - 1, p * p) == 1 + p * q
~~~

候选全集的穷尽性来自各自文献。项目内部逐素数复算的第一情形界为 \(10^7\)，两种情形都逐素数闭合的界为 \(10^4\)。本页两条推导只覆盖第一情形。
