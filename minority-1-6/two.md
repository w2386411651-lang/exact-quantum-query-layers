# 两个少数层且存在缺层时，只有六位输入例外

2026 年 12 月 24 日。OpenAI Codex 推导与复算，待独立复核。

**定理。** 在 $n>2T$ 位输入上指定 $2T+1$ 个完整重量层，同层同答，少数答案恰占两层。允许交换两个答案。至多 $T$ 次量子查询能精确求解，当且仅当

$$
                  n=6,\quad T=2,\quad
       \text{答 1 的重量为 }1,5,\quad \text{答 0 的重量为 }0,3,6 .
$$

## 1　只有两种可能的峰位置

由[末次查询定理](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/signed-moment-20261224/signed-moment/parity.md)有 $n=2m$。记 $d=T-1\ge1$，$L=m-d\ge2$，以 $x=w-m$ 为中心坐标。两端各有 $d$ 层答 0。因 $2\le2d$，由[逐次撤回查询定理](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/linear-layers-20261224/linear-layers/operator/proof.md)得内部答 1 的两点为 $\{-a,a\}$，余下答 0 的点为 0，其中 $1\le a\le L$。

令 $W_j(x)=\prod_{h=m-j+1}^m(h^2-x^2)$。在[对称平方和分解](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)中，权重 $W_j$ 乘上若干次数至多 $T-j$ 的实多项式的平方和。答 1 概率 $P$ 在 $j<d$ 时的各项消失，因为每个分量至少有 $2d+1-2j>T-j$ 个答 0 的根。$j=d$ 时每个分量正比于 $x$，$j=d+1$ 时是常数且在 0 为零。因此

$$
 P(x)=\frac{W_d(x)x^2}{W_d(a)a^2},\qquad
 P'(a)=\frac2a\left(1-a^2\sum_{h=L+1}^{m}\frac1{h^2-a^2}\right).
$$

若 $a=L$，则 $R=1-P$ 的前 $d+1$ 项在 $L$ 有至少二重的零点，因为所乘权重均为正。末项为 $\lambda W_{d+1}(x)=\lambda W_d(x)(L^2-x^2)$，$\lambda\ge0$。故 $R'(L)\le0$，即

$$
 L^2\sum_{h=L+1}^{m}\frac1{h^2-L^2}\le1 .
$$

$L\ge3$ 时第一项 $L^2/(2L+1)>1$。$L=2,\ d\ge2$ 时前两项之和为 $4/5+4/12>1$。只剩 $L=2,\ d=1$，即定理中的六位输入。此例的两次查询构造见[相邻次数变换第 5 节](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/linear-layers-20261224/linear-layers/operator/rotation.md)，其接受概率为 $(9-x^2)x^2/20$，在五个指定重量上逐点正确。

若 $a<L$，则连末项的权重也为正，故 $R'(a)=0$。必须有

$$
                 1=a^2\sum_{h=L+1}^{m}\frac1{h^2-a^2}.            \tag{1}
$$

当 $d<2a$ 时，已有[短区间倒数和引理](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/reciprocal.md)排除此式，取该文 $s=a$ 即可。以下排除所有 $d\ge2a$。

## 2　两个连续整数段

令 $t=2a$，$C_j=\operatorname{lcm}(1,\ldots,j)$。将 (1) 拆为部分分式，抵消重叠项后有

$$
 \sum_{x\in I}\frac1x-\sum_{y\in J}\frac1y=\frac2a,\qquad
 I=[L-a+1,L+a]\cap\mathbb Z,\quad J=I+d .
$$

两段不交，各含 $t$ 个正整数。记 $B_I=\binom{L+a}{t},\ B_J=\binom{m+a}{t}$。沿用[连续两段的赋值比较](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/linear-layers-20261224/linear-layers/reflection/large.md)第 2 节，在本情形可直接推出

$$
 B_J\mid C_t B_I,\qquad
 B_J\mid C_t C_{\lfloor\sqrt{d+t}\rfloor}.                        \tag{2}
$$

为核对右端 $2/a$ 的影响，给出推导。固定素数 $p$，写 $\nu=\nu_p,\ q=\nu(C_t),\ f=\max_{y\in J}\nu(y)$。长度 $t$ 的每个连续段中，$p^i$ 倍数的个数为 $\lfloor t/p^i\rfloor$ 或多 1，因此

$$
                f-q\le\nu(B_J)\le f .
$$

对 $I$ 同理。若 $f\le q$，两式已成立。若 $f>q$，每段至多一个数的赋值超过 $q$。因 $\nu(2/a)\ge-q$，另一段的最大赋值必须也为 $f$，否则倒数和中最小赋值只出现一次。对应的 $x,y$ 满足 $\nu(1/x-1/y)\ge-q$，故

$$
 \nu(B_I)\ge f-q,\qquad
 p^{2(f-q)}\le p^{2f-q}\le y-x<d+t.
$$

逐素数合并得 (2)。

## 3　把无界参数压到 65 次整除检验

使用 $C_j\le4^j$。可由 $C_j\mid C_{\lceil j/2\rceil}\binom{j}{\lfloor j/2\rfloor}$ 归纳得到。确实，超过半段上界的每个新素数幂都使中央二项式的对应赋值至少增加 1，而同一素数不可能引入两个新幂。$j$ 为奇数时两项中央二项式相等，各至多 $2^{j-1}$，偶数时用 $2^j$ 即可。

将 $I,J$ 的各项关于各自中心 $L+1/2,m+1/2$ 配对。每对的乘积之比至少为两个中心之比的平方。因此由 (2)，

$$
 \left(\frac{m+1/2}{L+1/2}\right)^t
 \le B_J/B_I\le C_t\le4^t,
 \qquad d\le3L+1 .
$$

另一方面，用 $\sum_{h>L}h^{-2}\le1/L$ 代入 (1)，得

$$
 L<a^2+\frac{a^2 L}{(L+1)^2}.
$$

若 $L\ge a^2+1$，右端严格小于 $a^2+1$，矛盾。故 $L\le a^2$，因 $L>a$ 有 $a\ge2$。于是 $d+t\le3a^2+1+2a<(t+1)^2$，第二个整除条件简化为

$$
             \binom{m+a}{2a}\mid C_{2a}^2 .                       \tag{3}
$$

由 $\binom Nt\ge(N/t)^t$ 及 $C_t^2\le16^t$ 得 $m+a\le16t$，即 $m\le31a$。在 (1) 中以最小项乘 $d$ 得 $(d+1)a^2\le m^2$。因 $2a\le d$，故 $2a+1\le961$，即 $2\le a\le480$。对每个 $a$，还须

$$
 m\ge\max\{3a+1,\lceil\sqrt{(2a+1)a^2}\rceil\}.
$$

从该下界开始逐个增加 $m$，一旦二项式超过 $C_{2a}^2$ 就停止，因为左端严格递增。满足大小限制的区间如下，未列出的 $a$ 均无候选。

| $a$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 16 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 最小 $m$ | 7 | 10 | 13 | 17 | 22 | 28 | 33 | 40 | 46 | 60 | 92 |
| 最大 $m$ | 7 | 11 | 19 | 21 | 28 | 37 | 36 | 46 | 56 | 63 | 98 |

共 65 对，均不满足 (3)。[复算程序](two.py)只用整数与有理数，同时核对边界例外和五个概率值。内部峰全部排除，定理得证。
