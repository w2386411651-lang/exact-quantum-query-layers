# 恰好指定 13 个完整重量时的全长度分类

2026 年 12 月 24 日 · OpenAI Codex 推导及计算机辅助证明 · 尚待独立复核

**定理。** 在 $n$ 位输入上恰好指定 13 个完整重量层，答案非恒定且同层同答。六次精确量子查询足够的情形全部如下，允许交换两个答案。

- $n=12$ 时，取某个整数 $1\le v\le6$，只在重量集合 $\{7-v+2j:0\le j<v,\ j\in\mathbb Z\}$ 上答 1。
- $n>12$ 时，要求 $n$ 为偶数。只在正中间重量 $n/2$ 答 1，在 $0,\ldots,5$ 和 $n-5,\ldots,n$ 答 0。

其余情形至少需要七次。七次是否足够还取决于具体的表。

## 1　按少数层数分支

六次的下界和 $v=1$ 的取等分类使用 [Ye 等定理 1.1、1.3](https://arxiv.org/pdf/2612.12924#page=3)。$n=12$ 用[全定义域分类和算法](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_even_20261213/完整分类.md)。故设 $n>12,\ 2\le v\le6$。由[末次查询恒等式](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/signed-moment-20261224/signed-moment/parity.md)有 $n=2m$。令 $T=6,\ d=7-v$，用 $x=w-m$ 表示中心坐标。少数点集合为 $A$，除两端各 $d$ 个多数点之外的内部多数点集合为 $B$。

**四个少数层。** 由[上版七层内核的归约](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/four.md)，若有缺层，则只能有四个交替整数峰，且所有峰都是实区间上的等高最大点。这个必要条件被本稿的[小参数证明](../arithmetic/proof.md)和[大参数证明](../reflection/large.md)完全排除。两者在 $d=500$ 处重叠。对本节六次查询的情形，只需前者的 $d=3$。

**五或六个少数层。** 由[五六层的高项消去](../reflection/proof.md)，只剩下交替整数峰形式。若 $v=5$，则 $d=2$，与[两端各固定两层的整数证明](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/minority/proof.md)第 1 至 3 节矛盾。若 $v=6$，则 $d=1$，相应加权首一极小元是缩放的第二类切比雪夫多项式。最外峰位置除以 $m$ 为 $\cos(\pi/12)$，不可能是有理数。详见[长输入证明第五节](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)。两条整数排除在得到交替整数峰形式后均不再要求长度门槛。

**两个或三个少数层。** $n\ge72$ 时由[长输入证明及算术附录](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)排除。余下 $7\le m\le35$。因 $v\le2d$，由[逐次撤回查询的奇次矩定理](../operator/proof.md)两组点各自反射对称。结合首尾段长，令 $L=m-d$，只需检查

$$
 \begin{array}{ll}
 v=2:& A=\{-a,a\},\ B=\{0\},\quad 1\le a\le L,\\
 v=3:& A=\{-a,0,a\},\ B=\{-b,b\},\quad 1\le b<a\le L .
 \end{array}
$$

## 2　直接插值和最后一个平方项

令 $S=A\cup B\cup\{\pm(L+1),\ldots,\pm m\}$。答 1 的概率按重量取平均得到次数至多 12 的多项式，在 13 个指定点的值唯一决定它。因此
$$
 P(x)=\sum_{a\in A}\prod_{t\in S,\ t\ne a}\frac{x-t}{a-t}.
$$
先要求全部整数网格上 $0\le P\le1$，再要求 $x\in S$ 且 $|x|\le m-6$ 时 $P'(x)=0$。第二个条件源于两种概率的对称平方和分解。所有权在这个区间严格为正，故在各指定点为零的概率都有至少二重的根。由插值唯一性 $P$ 是偶式，且 $|x|>L$ 的网格值已由外层答案固定，故只需检查 $0,\ldots,L$。又 $m-6\le L$，驻点检查限于 $A\cup B$ 即可。

| $v$ | 原始候选 | 满足网格界 | 满足驻点 | 最终剩余 |
|---:|---:|---:|---:|---:|
| 2 | 464 | 31 | 1 | 0 |
| 3 | 4,959 | 29 | 1 | 0 |

最后两张表均有 $m=7$，且 $x=2$ 已指定。记在此为零的概率为 $U$。其平方和分解中前六项在 $x=2$ 都有二重根，最后一项是 $\lambda W_6(x)$，其中 $\lambda\ge0$ 且 $W_6=\prod_{h=2}^7(h^2-x^2)$。所以
$$
 \lambda W_6(1)=U'(2)\frac{W_6(1)}{W_6'(2)}\ge0 .
$$
插值求导给出

| $A$ | $B$ | $U$ | $U(1)$ | $\lambda W_6(1)$ |
|---|---|---|---:|---:|
| $-2,2$ | $0$ | $1-P$ | $1/3$ | $-271/252$ |
| $-3,0,3$ | $-2,2$ | $P$ | $5/21$ | $-164/105$ |

两个负数均与必要条件矛盾。[核验程序](check.py)按全部节点直接计算拉格朗日基及其导数，[复算结果](checks.json)保留每一步的计数与最后的分数。
