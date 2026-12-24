# 四个整数峰时排除全部 $d\ge500$

2026 年 12 月 24 日 · OpenAI Codex 完成推导与复核 · 未经独立人工评审

设整数 $m=L+d$，$0<c<b<a\le L$ 为整数，$d\ge500$。写

$$
 W(x)=\prod_{h=L+1}^{m}(h^2-x^2),\qquad
 D(x)=x(x^2-b^2).
$$

**命题。** $W D^2$ 不可能在实区间 $[-L-1,L+1]$ 的四个点 $\pm a,\pm c$ 同时达到全局最大值 $K$。

假定存在这样的四点，则 $K$ 是正整数。记 $C_j=\operatorname{lcm}(1,\ldots,j)$。使用 $C_j\le4^j$（[初等归纳证明](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/diophantine/proof.md)第 4 节）及

$$
 (t/e)^t\le t!\le et(t/e)^t,\qquad 27/10<e<11/4.
$$

阶乘界来自上下积分比较。文末各常数可用[整数核验](large_check.py)复算。

## 1　外峰位置

置 $u=b^2/a^2$。外峰的对数导数为零，即

$$
 a^2\sum_h\frac1{h^2-a^2}=1+\frac2{1-u}.                  \tag{1}
$$

断言 $a^2<5m^2/d$。否则左边大于 5，从而 $u>1/2$。用 $x=b/\sqrt3$ 与 $a$ 处的函数值比较，得到

$$
 (1-u)^2\ge\frac{4u^3}{27}\frac{W(x)}{W(a)}
 \ge\frac{4u^3}{27}\exp\!\left(\frac{d(a^2-x^2)}{m^2}\right)
 >\frac{e^3}{54}>\frac14 .
$$

中间一步用 $\int_{x^2}^{a^2}(h^2-y)^{-1}dy\ge(a^2-x^2)/m^2$，矛盾。特别地 $a<m/10$。

## 2　把两个倒数段的赋值控制转为新的整除式

令 $t=\min(d,2a)$，$\Delta=\max(d,2a)$。由 (1) 拆分部分分式、抵消公共项，得

$$
 \sum_{x\in I}\frac1x-\sum_{y\in J}\frac1y
 =2\left(\frac1a+\frac1{a-b}+\frac1{a+b}\right),\qquad
 I=[L-a+1,L-a+t]\cap\mathbb Z,\quad J=I+\Delta.
$$

两段不交。写 $Q=\operatorname{lcm}(a,a-b,a+b)$，$B_I=\binom{L-a+t}t$，$B_J=\binom{m+a}t$。对任一素数 $p$，记赋值为 $\nu$，令 $q_p=\nu(C_t)$，$s=\nu(Q)$，$f=\max_{y\in J}\nu(y)$。逐阶计算素幂倍数，连续 $t$ 项中 $p^i$ 的倍数在 $\lfloor t/p^i\rfloor$ 和 $\lceil t/p^i\rceil$ 之间，故

$$
 f-q_p\le\nu(B_J)\le f.
$$

对任何连续正整数段也有相应估计。若 $f>\max(q_p,s)$，则 $I$ 中的最高赋值也必须为 $f$，否则两段合并后的最高赋值只在一项出现，倒数等式不可能。取对应的 $x\in I,y\in J$，其余项赋值至多为 $q_p$，故

$$
 2f-\max(q_p,s)\le\nu(y-x),\qquad 0<y-x\le\Delta+t-1 .   \tag{2}
$$

**若 $t=2a\le d$**，有 $s\le q_p$。当 $f>q_p$，得到 $\nu(B_I)\ge f-q_p$ 且 $p^{2(f-q_p)}\le d+t$。当 $f\le q_p$ 无需额外因子。因此

$$
 B_J\mid C_t B_I,\qquad B_J\mid C_t C_{\lfloor\sqrt{d+t}\rfloor}.     \tag{3}
$$

**若 $t=d\le2a$**，得到一个对 $m$ 更有效的整除式

$$
 B_J^2\ \mid\ C_d C_{2d-1}Q^2\binom{2a+d-1}{2d-1}.             \tag{4}
$$

事实上置 $r=\nu(C_{2d-1})\ge q_p$。若 $f\le\max(q_p,s)$，则 $2f\le q_p+r+2s$。否则 (2) 的 $y-x$ 属于正整数段 $[2a-d+1,2a+d-1]$，该段对应二项式系数的赋值至少为 $\nu(y-x)-r\ge2f-\max(q_p,s)-r$，仍足够。对所有素数合并即得 (4)。

## 3　$2a\le d$

两段分别以 $L+1/2,m+1/2$ 为中心。关于中心配对比较乘积，每一对给出

$$
 \frac{(m+1/2)^2-z^2}{(L+1/2)^2-z^2}\ \ge\
 \left(\frac{m+1/2}{L+1/2}\right)^2 .
$$

由 (3) 得 $m+1/2\le4(L+1/2)$，故 $L\ge(d-3/2)/3\ge166$。由 (1) 及 $\sum_{h>L}h^{-2}\le1/L$，

$$
 3\le \frac{a^2}{L(1-a^2/(L+1)^2)},\qquad
 t^2=4a^2\ge\frac{12L}{1+3/L}>11L .
$$

因此 $t\ge42$，且 $(d+t)/t^2\le(3L+3/2)/(11L)+1/42<9/25$。因 $m/t>5$ 且 $J$ 中每项大于 $0.9m$，(3) 给出

$$
 \frac{0.9\,e\,m}{t(et)^{1/t}}\le B_J^{1/t}\le4^{8/5}.
$$

但 $(et)^{1/t}\le(42e)^{1/42}<6/5$，左边大于 10，右边小于 10。矛盾。

## 4　$d\le2a$ 且 $m\le d^3$

$J$ 的中心至少为 $m+1/2$，距中心的最大距离小于 $d/2\le a<m/10$。每对乘积大于 $0.99m^2$，如有单项也大于 $m$，故

$$
 B_J\ge\frac{(0.99\,em/d)^d}{ed}.
$$

对 (4) 末项的分子以 $2a$ 为中心配对，再用 $(2d)!$ 的下界，得到

$$
 \binom{2a+d-1}{2d-1}\le\frac{(2a)^{2d-1}(2d)}{(2d)!}
 \le\frac da\left(\frac{ea}{d}\right)^{2d}\le2\left(\frac{ea}{d}\right)^{2d}.
$$

代入 (4) 并用 $Q\le(2m)^3\le8d^9$，可得

$$
 9.9<0.99\,m/a\le8(32d^{10})^{1/d}<9.9.
$$

末项随 $d$ 递减，在 500 处已严格小于 9.9。矛盾。

## 5　$m\ge d^3$

此时沿用[四组整数的加权证明](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/diophantine/proof.md)第 2、3 节的整除式，只需重新核实峰间距及大小估计。设 $q=d-1$。对 $2WD^2/K-1$ 作 $x=(L+1)\cos\theta$ 的代换，得到绝对值至多 1、次数至多 $2(d+3)$ 的三角多项式。由该文第 1 节证明的三角导数界，换回后在 $[-a,a]$ 上的导数绝对值至多

$$
 \frac{2(d+3)}{\sqrt{(L+1)^2-a^2}}<\frac{4(d+3)}m .
$$

这里用了 $a<m/10$ 和 $m\ge d^3$。相邻峰之间有一个根，变差至少为 4，故间距超过 $m/(d+3)>d$。于是 $2a,2c,a+c,a-c$ 全部超过 $q$，所引整除式 (4) 的条件满足。

具体地，令 $R$ 为该文第 3 节定义的二项式系数乘积。取其整除式的 $4q^2$ 次根，得到

$$
 K\le 2(q!)^2 C_{2q}^2 D(a)^4D(c)^4 R^{1/(4q^2)} .
$$

按同一权重计数，段数为 $M=8q^2$，总长度 $S=(2q+1)(10q^2-2q)/3$，满足 $S/(4q^2)<5d/3$ 及 $S/M>3d/4$。每组权重关于零对称，配对后 $R$ 的分子至多为 $(2a)^S$。每段长度 $\ell$ 的分母是 $\ell!$，由 $x\log x$ 的凸性，分母乘积至少为 $(S/(eM))^S$。于是

$$
 R^{1/(4q^2)}
 \le\left(\frac{8e\sqrt5\,m}{3d^{3/2}}\right)^{5d/3}
 <\left(\frac{17m}{d^{3/2}}\right)^{5d/3}.
$$

再用 $K\ge(0.98m^2)^d$（每个因子 $h^2-a^2\ge(m-d)^2-m^2/100$，且 $|D(a)|\ge1$），$q!\le e(d/e)^d$，$|D(a)|,|D(c)|\le a^3$，得

$$
 (0.98m^2)^d
 \le 2e^2(d/e)^{2d}4^{4d}(5m^2/d)^{12}
       (17m/d^{3/2})^{5d/3}.
$$

化简并代入 $m\ge d^3$，

$$
 d^{3/2-60/d}\le m^{1/3-24/d}d^{1/2+12/d}
 \le\frac{4^4\,17^{5/3}}{0.98e^2}(2e^2 5^{12})^{1/d}.
$$

左端递增，右端递减。在 $d=500$ 时左端已超过 5000，右端小于 4500，矛盾。命题得证。
