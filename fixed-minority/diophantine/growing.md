# 固定少数层数时，交替整数峰不能延续到任意大预算

2026 年 12 月 24 日 · OpenAI Codex 推导和撰写 · 尚无独立人工复核

**命题。** 令 $v\ge2,d\ge1,T=d+v-1,m\ge T,L=m-d$ 全为整数。设

$$
 W(x)=\prod_{h=L+1}^{m}(h^2-x^2),\qquad P(x)=W(x)D(x)^2/K ,
$$

其中 $K>0$，$D$ 是 $v-1$ 次首一多项式。假定 $0\le P\le1$ 在整个实区间 $[-L-1,L+1]$ 上成立，内部存在 $v$ 个整数峰值点使 $P=1$，与 $D$ 的 $v-1$ 个整数根严格交替，且峰与根各自关于 0 对称。则固定 $v$ 后，可能的 $d$ 有上界，不依赖 $m$。事实上 $d=O(v\log(v+1))$，隐含常数为绝对常数。

这是对上述多项式结构的限制。只有在另有论证给出该结构时，才能用于精确量子查询。单凭 $m\ge T$ 并没有推出任意取等问题都具有这种形式。

## 一　最外峰的尺度

记 $a$ 为最大峰值点。则 $1\le a\le L$，$L\ge v-1$。下证当 $d\ge v$ 时

$$
                  \frac{\sqrt L}{2}\le a<3m\sqrt{\frac vd}. \tag{1}
$$

令 $b$ 遍历 $D$ 的全部根。每个 $b$ 都严格介于 $-a,a$ 之间。在 $a$ 取对数导数，得

$$
  \sum_b\frac1{a-b}=a\sum_{h=L+1}^m\frac1{h^2-a^2}. \tag{2}
$$

若 $a>L/2$ 则下界已成立。否则左边至少为 $(v-1)/(2a)$，右边至多为 $4a/(3L)$，因为 $\sum_{h>L}h^{-2}\le1/L$。

为证上界，令 $H=\sum_{h=L+1}^m h^{-2}$，$w=\sqrt{v/H}/2$。积分比较给出

$$
 H(L+1)^2\ge\frac{d(L+1)}{d+L+1}\ge v/2 .
$$

故 $w^2\le(L+1)^2/2$。在 $[-w,w]$ 上由 $\log(1-y)\ge-2y$ 对 $0\le y\le1/2$ 成立，有 $W(x)\ge W(0)e^{-v/2}$。把这个区间等分为 $k=v-1$ 段，对 $D$ 作 $k$ 阶差分得 $k!(2w/k)^k$。差分系数绝对值之和为 $2^k$，故 $\max_{|x|\le w}|D(x)|\ge(w/3)^k$，其中用了 $k!\ge(k/3)^k$。

另一方面 $W(a)\le W(0)e^{-Ha^2}$ 且 $|D(a)|\le(2a)^k$。由 $W(a)D(a)^2$ 是全局最大值，令 $z=a\sqrt{H/v}$，得到

$$
 z^2\le \frac12+\frac{2k}{v}\log(12z).
$$

若 $z\ge3$，右边至多为 $1/2+2\log(12z)$，在 3 处小于 9，且其导数小于 $2z$，矛盾。用 $H\ge d/m^2$ 即得 (1)。

## 二　抵消重叠后的两段整数

记 $t=\min(2a,d)$，$\Delta=\max(2a,d)$。把 (2) 乘以 2 后拆成部分分式。两列 $h-a,h+a$ 如有重叠，完全抵消，得到

$$
  \sum_{x\in I}\frac1x-\sum_{y\in J}\frac1y
       =2\sum_b\frac1{a-b},\qquad
  I=\{L-a+1,\ldots,L-a+t\},\quad J=I+\Delta .
$$

两段各含 $t$ 个正整数，互不相交，$J$ 的末项为 $m+a$。定义

$$
 B_I=\binom{L-a+t}t,\qquad B_J=\binom{m+a}t,\qquad
 C_j=\operatorname{lcm}(1,\ldots,j),\qquad
 Q=\operatorname{lcm}_{b}(a-b).
$$

**两个整除条件。**

$$
 B_J\mid C_t Q B_I,\qquad
 B_J\mid C_t Q C_{\lfloor\sqrt{2m}\rfloor}. \tag{3}
$$

固定素数 $p$，用 $\nu$ 记其赋值。令 $q=\nu(C_t)$，$s=\nu(Q)$，$e$ 为 $J$ 中单项的最高赋值。每阶 $p^j$ 的倍数在连续 $t$ 项内有 $\lfloor t/p^j\rfloor$ 或 $\lceil t/p^j\rceil$ 个。除去 $t!$ 后，每一阶对二项式系数的赋值贡献为 0 或 1。当 $q<j\le e$ 时贡献恰为 1。因此

$$
                     e-q\le\nu(B_J)\le e ,
$$

且 $I$ 也有同样估计。若 $e\le\max(q,s)$，两式均显然。否则 $J$ 内有唯一一项 $y$ 的赋值为 $e$。$I$ 中的最高赋值也必须为 $e$。不然两段中较大的最高赋值超过 $q,s$，且只出现一次，倒数和之差的分母赋值必超过 $s$，与等式右边矛盾。设 $I$ 内相应项为 $x$。已得 $\nu(B_I)\ge e-q$，故第一式成立。

除 $x,y$ 外各项赋值至多为 $q$。剥去这两项得 $\nu(1/x-1/y)\ge-\max(q,s)$。因为 $0<y-x<2m$，于是

$$
 2e-\max(q,s)\le\nu(y-x)\le\log_p(2m).
$$

所以整数 $e-q-s\le\lfloor\log_p\sqrt{2m}\rfloor$，这正给出第二式。该证明没有把重叠整数之差当成非零数。

## 三　固定 $v$ 时的矛盾

只需排除 $d\to\infty$ 的序列。使用 $\binom Nt\ge(N/t)^t$、$\binom Nt\le(3N/t)^t$ 及 $C_j\le4^j$。前两式分别由逐因子比较与阶乘下界得到；第三式的初等证明见[四组整数的加权论证](proof.md)第四节。

**情况一，$t=2a\le d$。** 此时 $Q\mid C_t$。由 (3) 的第一式，

$$
 ((m+a)/t)^t\le 4^{2t}(3(L+a)/t)^t,\qquad m\le96L .
$$

由 (1) 有 $\sqrt{2m}\le14t$，再用 (3) 的第二式得 $m/t\le4^{16}$。因 $t=2a$，这与 $a/m\to0$ 矛盾。

**情况二，$t=d\le2a$ 且 $m\le T^2$。** 可假设 $d\ge v$，于是 $m\le4d^2$ 且 $\sqrt{2m}\le3d$。由 $Q\le(2m)^{v-1}$ 和 (3) 的第二式，

$$
                  (m/d)^d\le4^{4d}(8d^2)^{v-1}. \tag{4}
$$

固定 $v$ 时 $m/d$ 有界。因 $d\le2a$，再次与 $a/m\to0$ 矛盾。

**情况三，$m\ge T^2$。** 若 $v\ge4$，由[四组整数的加权论证](proof.md)有 $d<4096v$。若 $v=2,3$，分别用[两个少数层的倒数和界](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)第五节及[三个少数层的整除论证](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/three/proof.md)。两者在得到本文开头的多项式结构后，只需 $m\ge T^2$。以上三段覆盖所有参数。

## 四　显式的增长阶

情况一的 $m/t\le4^{16}$ 与 (1) 给出 $d<36\cdot4^{32}v$。情况二中若 $d\ge v\log(d+1)$，则 $(8d^2)^{(v-1)/d}\le e^4$，因为 $8d^2\le(d+1)^4$。由 (4) 与 (1)，$d<36(4^4 e^4)^2v$。若 $v\le d<v\log(d+1)$，设 $r=d/v\ge1$，则

$$
             r<\log(d+1)\le\log(v+1)+\log r\le\log(v+1)+r/2.
$$

由此 $d<2v\log(v+1)$。结合其余情况以及 $d<v$ 的平凡情形，得 $d=O(v\log(v+1))$。这些常数只为证明增长阶，未作最优性判断。
