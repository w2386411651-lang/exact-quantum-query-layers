# 三个等高整数峰的排除

2026 年 12 月 24 日 · OpenAI Codex 推导、计算、撰写 · 未经独立人工评审

**命题。** 取整数 $d\ge1$，$T=d+2$，$m>T$，$L=m-d$。不存在整数 $0<b<a\le L$ 使

$$
 W(x)=\prod_{h=L+1}^m(h^2-x^2),\qquad P(x)=(x^2-b^2)^2 W(x)
$$

满足 $P(0)=P(a)$ 和 $P'(a)=0$。在 $n=2m>2T$ 的量子问题中，本命题仅处理已经得到上述刚性结构的三峰情形。

当 $m\ge T^2$ 时，直接使用 [v0.3.0 的三峰证明](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/three/proof.md)。该文从式 (1) 开始仅使用这里的两个等式及整数条件。以下假定 $m<(d+2)^2$。

## 1　外峰与整数段

置 $y=a^2-b^2$，$H=\prod_{h=L+1}^m h$。等高和驻点条件给出

$$
 H b^2=y\sqrt{W(a)},\qquad
 \sum_{h=L+1}^m\frac1{h^2-a^2}=\frac2y .
$$

所以 $b^2<y$，即 $a^2<2y$。由 $d/(m^2-a^2)\le 2/y<4/a^2$ 得

$$
                    a^2<\frac{4m^2}{d+4}.                        \tag{1}
$$

$d=1$ 时令 $w=1-a^2/m^2\in(0,1)$，则 $y=2wm^2$。等高条件给出 $4w^3=(1-3w)^2$，即 $(w-1)^2(4w-1)=0$，故 $a/m=\sqrt3/2$，矛盾。下设 $d\ge2$。

令 $t=\min(d,2a)$，$\Delta=\max(d,2a)$。把上面的倒数和乘以 $2a$，拆开并抵消重叠项，得到

$$
 \sum_{x\in I}\frac1x-\sum_{z\in J}\frac1z
 =2\left(\frac1{a-b}+\frac1{a+b}\right),\quad
 I=[L-a+1,L-a+t]\cap\mathbb Z,\quad J=I+\Delta .
$$

记 $Q=\operatorname{lcm}(a-b,a+b)\le a^2-b^2<a^2$，$C_k=\operatorname{lcm}(1,\ldots,k)$，$B_I=\binom{L-a+t}t$，$B_J=\binom{m+a}t$。需要下面三个条件。

$$
\begin{aligned}
 2a\le d&:\quad B_J\mid C_tB_I,\qquad
 B_J\mid C_t C_{\lfloor\sqrt{d+t}\rfloor},\\
 d\le 2a&:\quad B_J\mid C_dQ C_{\lfloor\sqrt{d+2a}\rfloor},\\
 d\le 2a&:\quad B_J^2\mid
 C_d C_{2d-1} Q^2\binom{2a+d-1}{2d-1}.
\end{aligned}                                                    \tag{2}
$$

为核实这些整除式，固定素数 $p$，记赋值为 $\nu$，令 $q=\nu(C_t)$，$s=\nu(Q)$，$f=\max_{z\in J}\nu(z)$。每阶素幂在连续 $t$ 项中的倍数个数与对应的向下取整相差 0 或 1，故 $f-q\le\nu(B_J)\le f$。任意正整数连续段也有相应估计。

若 $f>\max(q,s)$，则 $I$ 中最高赋值也必须为 $f$，否则两段合并的最高赋值仅出现在一项，倒数等式不可能。两段中分别只有一项的赋值超过 $q$，记作 $x,z$。剥去余项得

$$
 2f-\max(q,s)\le\nu(z-x),\qquad 0<z-x<d+2a.                    \tag{3}
$$

当 $2a\le d$，有 $s\le q$，所以 $\nu(B_I)\ge f-q$ 且 $p^{2(f-q)}<d+t$。当 $2a\ge d$，若 $f>q+s$，则 $p^{2(f-q-s)}<d+2a$。其余低赋值情形由 $\nu(B_J)\le f$ 直接覆盖，得到 (2) 前两行。

对最后一行，置 $r=\nu(C_{2d-1})\ge q$。若 $f\le\max(q,s)$，则 $2f\le q+r+2s$。否则 (3) 中 $z-x$ 落在正整数段 $[2a-d+1,2a+d-1]$，该段对应的二项式系数赋值至少 $\nu(z-x)-r\ge 2f-\max(q,s)-r$。加上 $q+r+2s$ 已足够。合并所有素数即得 (2)。

## 2　排除 $d\ge600$

由 (1) 得 $a<m/12$。沿用[四峰大参数证明](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/linear-layers-20261224/linear-layers/reflection/large.md)中的 $C_k\le4^k$ 与 $(k/e)^k\le k!\le ek(k/e)^k$，其中 $27/10<e<11/4$。

**当 $2a\le d$。** 两段分别以 $L+1/2,m+1/2$ 为中心。关于中心配对比较乘积，得 $B_J/B_I\ge((m+1/2)/(L+1/2))^t$。由 (2) 第一行可知 $d\le3L+3/2$，故 $L\ge199$。另一方面，

$$
 2<\frac{2a^2}{y}=a^2\sum_h\frac1{h^2-a^2}
 \le \frac{a^2}{L(1-a^2/(L+1)^2)},
$$

最后一步用 $\sum_{h>L} h^{-2}\le1/L$。因此 $t^2=4a^2\ge8L/(1+2/L)>7L$，$t\ge37$，进而

$$
 \frac{d+t}{t^2}\le\frac{3L+3/2}{7L}+\frac1{37}<\frac{49}{100}.
$$

由 (2) 第一行有 $B_J^{1/t}\le4^{17/10}<11$。但 $J$ 中每项大于 $11m/12$，$m/t>6$，且 $(et)^{1/t}\le(37e)^{1/37}<6/5$，故

$$
 B_J^{1/t}>\frac{11em}{12t(et)^{1/t}}>11,
$$

矛盾。

**当 $2a\ge d$。** 此时 $m<(d+2)^2<d^3$，故 $Q<d^6$。$J$ 中项关于中心配对，每对乘积大于 $m^2(1-1/144)>0.99m^2$，因为中心至少为 $m+1/2$，距中心的最大距离小于 $d/2\le a<m/12$。若有单独中心项也大于 $m$。所以

$$
 B_J\ge\frac{(0.99em/d)^d}{ed}.
$$

将 (2) 最后一行的二项式系数分子以 $2a$ 为中心配对，

$$
 \binom{2a+d-1}{2d-1}
 \le\frac{(2a)^{2d-1}2d}{(2d)!}
 \le\frac da(ea/d)^{2d}\le2(ea/d)^{2d}.
$$

代入 (2)，再用 $\sqrt2 e<4$，得

$$
 11<0.99m/a\le8(4d^7)^{1/d}<11 .
$$

右端随 $d$ 递减，$d=600$ 时已经严格小于 11。矛盾。

## 3　有限核验 $2\le d\le600$

[独立程序](three.py)只用 Python 标准库。为简化筛法，实际允许 $d+2\le m\le(d+2)^2-1$，比命题多检查了 $m=T$ 的边界。

* $2a<d$ 时，逐个枚举 $a\ge2$，从 $m=d+a$ 起检验 (2) 第一行的两项大小条件。若 $B_J>C_t C_{\lfloor\sqrt{d+t}\rfloor}$，则此后 $B_J$ 只增，可直接停止对该 $a$ 的枚举。
* $2a\ge d$ 时，令 $r=\max(2,\lceil d/2\rceil)$。由 $m\ge d+r$ 和 (1) 的 $4m^2>r^2(d+4)$ 确定起点，将剩余 $m$ 划为连续整数段 $[x,z]$。令 $u=\min(z-d,\lfloor\sqrt{(4z^2-1)/(d+4)}\rfloor)$。由 (1) 有 $r\le a\le u$，故 (2) 第二行要求
$$
 \binom{x+r}d\le C_d C_{\lfloor\sqrt{d+2u}\rfloor}u^2 .
$$
仅保留满足这一条件的整段。

对两分支所留 $(d,m)$ 的并集，重查全部 $2\le a\le L$。记 $P_a=W(a)$，$S_a=\sum_h P_a/(h^2-a^2)$。由 $y=2P_a/S_a$，等高条件等价于

$$
 2P_a\sqrt{P_a}=(a^2 S_a-2P_a)H .
$$

若右侧非正，左侧较大。否则平方比较，两边均为整数。两侧之差除以正数 $S_a$ 等于 $y\sqrt{P_a}-(a^2-y)H$，随 $a$ 严格递减，因为 $P_a,y$ 均严格递减。因此可以按符号二分查找，不会跳过零点。遇到相等程序立即报出参数。

本目录运行 `python -I -B -X utf8 three.py`，得到

~~~text
Constant comparisons: 10
d values: 599
Last d with candidates: 33
Pairs: 642
Sign tests: 2741
Unresolved: 0
~~~

第 2 节的常数同时用有理数及整数幂比较。所有有限候选均已排除，命题得证。
