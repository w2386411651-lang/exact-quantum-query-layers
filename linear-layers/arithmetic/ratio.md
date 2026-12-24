# 峰数的一条改进线性下界

2026 年 12 月 24 日。OpenAI Codex 推导与撰写，尚未经外部评审。

**命题。** 设 $v\ge4,\ r=v-1,\ d\ge1,\ T=d+r,\ m=L+d$。在 [general.md](general.md) 的整数峰与整数根条件下，

$$
                       d<512r,\qquad v>1+T/513 .
$$

证明沿用[四峰大参数证明](../reflection/large.md)第 2 节的两段整除、[一般线性下界](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/diophantine/linear.md)中的峰间距和重数引理、[四组整数](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/diophantine/proof.md)的加权整除式。以下的 $m$ 是中心坐标对应的半长。命题不要求 $m\ge T^2$。

## 1. 外峰比值

反设 $d\ge512r$，则 $d\ge1536$。记 $a$ 为最外正峰，$K=W(a)D(a)^2$ 为共同峰高。对 $[-a/2,a/2]$ 上的多项式 $D$ 作切比雪夫外插，

$$
 |D(a)|\le T_r(2)\max_{|x|\le a/2}|D(x)| .
$$

事实上，将区间放大到 $[-1,1]$，在 $\cos(k\pi/r)$ 处插值。各基函数在 2 处符号为 $(-1)^k$，其绝对值之和恰为第一类切比雪夫多项式 $T_r(2)$。又由峰高界及权的单调性，

$$
 \exp\left(\frac{3da^2}{4m^2}\right)\le\frac{W(a/2)}{W(a)}
 \le T_r(2)^2\le(2+\sqrt3)^{2r}<\exp(8r/3).
$$

第一步对每个 $h$ 积分 $(h^2-y)^{-1}\ge m^{-2}$，最后一步用 $2+\sqrt3<15/4<e^{4/3}$。故

$$
                    \frac{a^2}{m^2}<\frac{32r}{9d}\le\frac1{144}.
$$

以下用 $C_k=\operatorname{lcm}(1,\ldots,k)\le4^k$ 和 $(k/e)^k\le k!\le ek(k/e)^k$。

## 2. 短倒数段

令 $t=\min(2a,d)$。在[两段整除](../reflection/large.md)中只需将 $Q$ 改成所有 $a-b$ 的最小公倍数，其中 $b$ 遍历内根。若 $2a\le d$，由该文 (3) 以及第 3 节的中心配对，$m+1/2\le4(L+1/2)$，于是 $L\ge511$。由 $aD'(a)/D(a)\ge r\ge3$ 及驻点条件，

$$
 t^2\ge12L/(1+3/L)>11L,\quad t\ge74,\quad
 (d+t)/t^2\le (3L+3/2)/(11L)+1/74<9/25 .
$$

因为 $m/t>6$，倒数段 $J$ 的每一项都大于 $11m/12$。因此

$$
 10<\frac{11em}{12t(et)^{1/t}}\le \binom{m+a}t^{1/t}
 \le(C_t C_{\lfloor\sqrt{d+t}\rfloor})^{1/t}\le 4^{8/5}<10.
$$

用了 $(et)^{1/t}\le(74e)^{1/74}<6/5$。矛盾。下设 $d<2a$，因而 $m>6d$。

## 3. 两个适用区间

**第一，若 $d\le2^{64}$ 且 $m\le d^4$。** 此时 $Q\le D(a)\le a^r\le m^r$。由两段整除式 (4) 及其大小估计，$J$ 中关于中心配对的两项乘积不小于 $(1-1/144)m^2>0.99m^2$，故

$$
 11.88<0.99\,m/a
 \le8(\sqrt2\,ed\,Q)^{1/d}
 \le 8(4d)^{1/d}d^{4/512}
 \le8(101/100)\sqrt2<11.88 .
$$

用了 $(4d)^{1/d}\le(4\cdot1536)^{1/1536}<101/100$。矛盾。

**第二，若 $m\ge d^4$，或 $d\ge 2^{64}$ 且 $m\ge 2d^2$。** 此时 $m\ge2d^2$，故 $(m-d)^2-a^2>0.95m^2$。如[四峰大参数证明](../reflection/large.md)第 5 节，在 $[-a,a]$ 上使用三角导数界得到相邻峰间距大于 $m/T>d$。于是可对最外两个正峰使用四组整数的加权整除式，其各位置至多为 $2a<m/6$。沿用该整除证明的记号，$S/(3M)>d/4$、$S/(4q^2)<5d/3$，因此

$$
 R^{1/(4q^2)}\le(2m/(3d))^{5d/3}.
$$

用 $|D(x)|\le m^r$ 在各峰成立、$q!\le (d/2)^q$ 及 $C_{2q}\le4^{2q}$，得

$$
 (0.95m^2)^d\le 2(d/2)^{2d}4^{4d}m^{8r}(2m/(3d))^{5d/3}.
$$

即 $(m/d)^{1/3}m^{-8r/d}\le 2^{1/d}(64/0.95)(2/3)^{5/3}<70$。左侧随 $m$ 递增。第一种情况下它不小于 $d^{1-32/512}=d^{15/16}>70$，第二种情况下不小于 $d^{1/3-16/512}>70$，均矛盾。

## 4. 超大 $d$ 的短输入区间

余下 $d>2^{64}$、$6d<m<2d^2$。我们先缩短上界。沿用[两段整除](../reflection/large.md)中的式 (2)，有

$$
 B_J\mid C_d C_{2d}Q .
$$

事实上，对每个素数，若 $f\le\max(q_p,s)$，则 $C_d Q$ 已经足够。否则 $2(f-\max(q_p,s))\le\nu(y-x)$，且 $0<y-x<2m<4d^2$，故 $p^{f-\max(q_p,s)}<2d$。又 $Q\le a^r\le (2d^2)^r$，所以

$$
 (m/d)^d\le B_J\le4^{3d}(2d^2)^r,\qquad
 m/d\le 64(2d^2)^{1/512}<\sqrt d/8 .
$$

首式用 $\binom{m+a}{d}\ge((m+a)/d)^d$，末式在 $d=2^{64}$ 时成立，此后两边之比递减。至此才得到 $m<d^{3/2}/8$。由[一般线性下界](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/diophantine/linear.md)第三节的间距引理，可取第一个不小于 $d/2$ 的峰 $c$，满足

$$
 d/2\le c\le d/2+2m/\sqrt d<3d/4 .
$$

令 $N=\lfloor d+2c\rfloor$。对每个素数 $p>N$，有 $p^2>2m$。由该文第四节的重数引理，$\nu_p(K)$ 必为偶数。因此若 $p\mid W(c)$，必有两个权下标 $h_1,h_2$ 使 $p\mid h_1-c$ 且 $p\mid h_2+c$，但 $0<2c-h_1+h_2\le N$，矛盾。所以 $B=\binom{m+c}d$ 的全部素因子均不超过 $N$。

进一步，

$$
                        B\mid C_N C_{\lfloor\sqrt{2m}\rfloor}.
$$

事实上，对 $p\mid B$ 置 $k=\lfloor\log_p(2m)\rfloor$，连续整数段的倍数计数给出 $\nu_p(B)\le k$。当 $k=1$，由 $p\le N$ 即得。当 $k\ge2$，有 $\lceil k/2\rceil\le2k/3$，故 $p^{\lceil k/2\rceil}\le(2m)^{2/3}<d$，而 $p^{\lfloor k/2\rfloor}\le\sqrt{2m}$，证明整除式。

将该整除式使用两次。先有 $N\le5d/2$，$\sqrt{2m}\le d^{3/4}/2<0.001d$。$B$ 分子中心至少为 $m+1/2$，各项偏离中心不超过 $d/2<m/12$，故

$$
 \frac{0.99\,em}{d(ed)^{1/d}}\le B^{1/d}\le 4^{2.501},\qquad m<14d .
$$

再代入峰 $c$ 的范围，得 $N\le 2d+56\sqrt d$，故 $N+\sqrt{2m}<2.001d$。于是

$$
 4^{2.001}\ge B^{1/d}\ge\frac{0.99\,em}{d(ed)^{1/d}}>
                    \frac{0.99\cdot2.71\cdot6}{1.0001}>4^{2.001}.
$$

这里用 $e>2.71$ 和 $(ed)^{1/d}<1.0001$，后者由 $(ed)^{1/d}$ 递减以及 $d\ge2^{64}$ 得到。矛盾，证明完成。
