# 三个少数层的边界情形与完整归约

2026 年 12 月 24 日 · OpenAI Codex 推导、编程与写作 · 尚待独立复核

**定理。** 设 $T\ge3,\ n>2T$。在 $n$ 位上有 $2T+1$ 个指定的完整重量层，三层答 1，余下答 0。则保证正确需要至少 $T+1$ 次量子查询。

反设至多 $T$ 次足够。由[末次查询定理](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/signed-moment-20261224/signed-moment/parity.md)及[首尾段长](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)，$n=2m$。记 $d=T-2$、$L=m-d\ge3$、$x=w-m$，两端各 $d$ 层均答 0。内部三层答 1 的坐标为 $A$，两层答 0 的坐标为 $B$。有 $\sum A=\sum B$，且 $B$ 严格位于 $A$ 两端之间。

## 对称性的来源

$d\ge2$ 时，由[逐次撤回查询](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/linear-layers-20261224/linear-layers/operator/proof.md)的 $v\le2d$ 推论，两组各自关于零对称。$d=1$ 时，$T=3$，$m\ge9$ 已由[长输入定理](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)排除。余下 $4\le m\le8$ 用[直接插值](boundary.py)检查。枚举 $[1-m,m-1]$ 内互不相交且满足上段条件的三元集 $A$、二元集 $B$，共 1,171 组。用七个指定点插值次数不超过六的答 1 概率 $P$。要求整网格上 $0\le P\le1$，剩五组。再要求 $|x|\le m-3$ 的指定点有 $P'(x)=0$，因为此处两种概率的平方和分解中所有权都严格为正。只剩

$$
             m=4,\qquad A=\{-3,0,3\},\qquad B=\{-2,2\}.
$$

所以各分支均只需考虑 $A=\{-a,0,a\},\ B=\{-b,b\}$，其中 $1\le b<a\le L$。

## 排除答 1 概率中的多余项

记 $W_j(x)=\prod_{h=m-j+1}^m(h^2-x^2)$。由[对称平方和分解及计根](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)可写

$$
 P=\lambda W_d(x)(x^2-b^2)^2+\mu W_{d+2}(x),\qquad
 \lambda,\mu\ge0.
$$

低于 $d$ 的项全零。第 $d$ 项中每个被平方式至多二次且在 $\pm b$ 处为零。第 $d+1$ 项中的一次式也须在这两处为零，故消失。第 $d+2$ 项为常数乘权，若 $b\le L-2$ 则必消失。

若 $b=L-1$，则 $a=L$。代入 $P(L)=1$ 得 $\lambda=1/(W_d(L)(2L-1)^2)$。于是

$$
 1=P(0)\ge\frac{W_d(0)}{W_d(L)}\frac{(L-1)^4}{(2L-1)^2}.
$$

$L\ge4$ 时，$(L-1)^2>2L-1$，不等式不成立。$L=3$ 时只取权中的 $h=4$ 因子，右侧至少为 $256/175>1$。这也排除了 $d=1$ 的最后一个候选。以下必有 $\mu=0$。

## 驻点和边界

在 $1-P$ 的分解中，第 $d+2$ 项因在 0 为零而消失。若 $a<L$，其余每项在 $a$ 处权严格为正，因而各有至少二重根。于是 $P'(a)=0$，结合 $P(a)=P(0)=1$，由[三峰整数证明](three.md)得矛盾。

余下 $a=L,\ d\ge2$。此时 $1-P$ 的第 0 至 $d$ 项同理在 $L$ 处导数为零。第 $d+1$ 项是 $W_{d+1}$ 乘非负式，其在 $L$ 处导数非正，因为 $W_{d+1}=(L^2-x^2)W_d$。故 $P'(L)\ge0$。令 $y=L^2-b^2$。由等高和对数求导，

$$
 \frac{b^4}{y^2}=\frac{W_d(L)}{W_d(0)}<1,\qquad
 \frac1{2L+1}\le\sum_{h=L+1}^{L+d}\frac1{h^2-L^2}\le\frac2y .
$$

于是 $L^2/2<y\le4L+2$，即 $3\le L\le8$。固定 $L$，随 $d$ 增大，等高条件右边严格递减，且有精确表达式

$$
 r_L(d)=\prod_{h=L+1}^{L+d}(1-L^2/h^2)
   =\frac{\binom{m+L}L}{\binom mL\binom{2L}L}
   \ \longrightarrow\ \binom{2L}L^{-1}.
$$

余下七对 $(L,b)$ 用有理数比较即得下表，记 $u=b^4/y^2$。

|位置|参数|
|---|---|
|$u\le r_L(\infty)$|$(3,1),(4,1)$|
|$u>r_L(2)$|$(3,2),(5,3),(6,4)$|
|$r_L(4)<u<r_L(3)$|$(4,2)$|
|$r_L(7)<u<r_L(6)$|$(5,2)$|

所有合格参数均不能等高。证毕。
