# 四个等高驻点的排除，$1\le d\le500$

OpenAI Codex 推导和计算，2026 年 12 月 24 日。尚未经外部评审。

**命题。** 设 $d,m$ 均为整数，$1\le d\le500$，$L=m-d\ge3$。不存在整数 $0<c<b<a\le L$ 使得

$$
 W(x)=\prod_{h=L+1}^m (h^2-x^2),\qquad
 P(x)=W(x)x^2(x^2-b^2)^2
$$

在 $a,c$ 同为驻点且等高。这里对 $m$ 没有上界。

证明先用两个驻点方程构造一个落在固定格点集的量，再利用等高条件控制它的范围，排除所有足够大的 $m$。剩余有限区间用整除和平方检验。附带程序只用整数和有理数。

## 1. 两个峰的位置

令 $A=a^2,B=b^2,C=c^2$。在 $y=x^2$ 坐标下，驻点满足

$$
 y\sum_{h=L+1}^m \frac1{h^2-y}=1+\frac{2y}{y-B}.\tag{1}
$$

每一瓣的对数导数 $1/y+2/(y-B)-\sum_h1/(h^2-y)$ 严格递减，故 $C,A$ 各自是所在一瓣的唯一最大点。由等高有 $P(a/2)\le P(a)$。若 $B\ge A/4$，用 $W(a/2)>W(a)$ 得 $(B-A/4)/2<A-B$，因此总有 $B<3A/4$。将 (1) 左侧用两端 $h$ 估计，右侧在 $A$ 处介于 $3$ 和 $9$ 之间，在 $C$ 处小于 $1$，得

$$
 \frac{3(L+1)^2}{d+3}< A < \frac{9m^2}{d+9},\qquad
 C<\frac{m^2}{d+1}. \tag{2}
$$

## 2. 参照模型与单调比较

模型为 $z(z-\beta_0)^2(1-z)^d$ 在 $[0,1]$ 上的两瓣等高问题。$\beta_0$ 从 0 增至 1 时内瓣最大值严格递增，外瓣最大值严格递减。两者连续，端点时分别有一瓣为零，故唯一解存在。写它的外、内峰位置为 $\alpha_0,\gamma_0$。由驻点条件，两者是

$$
 f(z,\beta_0)=(d+3)z^2-[3+(d+1)\beta_0]z+\beta_0=0
$$

的两根。具体地，给定试探内峰 $g\in(0,1/(d+1))$，有

$$
 \alpha(g)=\frac{3-(d+3)g}{(d+3)[1-(d+1)g]},\qquad
 \beta(g)=(d+3)g\alpha(g).
$$

两式均严格递增。真内峰必在此范围，理由与 (2) 中 $C$ 的上界相同。若 $\beta(g)\ge1$，则 $g>\gamma_0$。否则比较两瓣在 $\alpha(g),g$ 的高度，外瓣较高等价于 $g<\gamma_0$。程序在分母为 $2^{56}$ 的格点上二分，用整数幂检查两端，得到 $\alpha_0,\beta_0,\gamma_0$ 的有理包围区间。

$d=1$ 时等高解显然是 $\beta_0=1/2$，因为两瓣关于 $1/2$ 对称。这时模型恰是原式以 $z=x^2/m^2$ 缩放的结果。外峰 $\alpha_0=(2+\sqrt{2})/4$ 为无理数，与 $A/m^2$ 矛盾。下设 $d\ge2$。

令 $H=m-(d-1)/2$，$z=x^2/H^2$，$\alpha=A/H^2,\ \beta=B/H^2,\ \gamma=C/H^2$，并写

$$
 U(z)=\prod_h((h/H)^2-z),\qquad S(z)=-U'(z)/U(z).
$$

假设 $H\ge20d$。设 $j=h-H$，$s_j=j^2/H^2$，$\Delta=(d-1)^2/(4H^2)$，$R=(d-1)/(d+9)$，$\eta=4\Delta/R$。由 (2) 和 $m/H\le41/40$，得 $\alpha<10/(d+9)=1-R$。模型也满足 $\alpha_0<9/(d+9)$，可将 (2) 的推导用于 $d$ 个相同的因子。$R\ge1/11$，$\Delta\le1/1600$，故 $\eta<R$。整个 $[0,1-R]$ 在 $U$ 的第一根之前，因为 $(L+1)/H>39/40$。

对称两项 $j,-j$ 对 $S$ 的平均贡献为

$$
 \frac{1-z+s_j}{(1-z)^2-2(1+z)s_j+s_j^2}
 =\frac1{1-z-s_j(3+z-s_j)/(1-z+s_j)} .
$$

中心项 $j=0$ 也满足同一式。由此在上述区间有

$$
 \frac d{1-z}\le S(z)\le\frac d{1-\eta-z}. \tag{3}
$$

比较两组两瓣等高函数 $F_i(z)=z(z-\beta_i)^2 U_i(z)/K_i$，将峰高都归一到 1。这里两个权函数取自 $U(z)$ 和模型 $(\sigma-z)^d$，其中 $\sigma=1$ 或 $1-\eta$。它们的峰与零点参数均在比较区间内部。若 $S_1\le S_2$，则 $U_1/U_2$ 非递减，必有 $\beta_1\ge\beta_2$。否则在内峰 $\gamma_1$ 有 $F_1/F_2\ge1$，在外峰 $\alpha_2$ 有 $F_1/F_2\le1$，但因子 $(z-\beta_1)^2/(z-\beta_2)^2$ 在前一点小于 1，后一点大于 1，矛盾。再看对数导数

$$
 \frac1z+\frac2{z-\beta_i}-S_i(z).
$$

在 $\gamma_2<\beta_2\le\beta_1$ 和 $\alpha_1>\beta_1\ge\beta_2$ 处，第一组的对数导数均不小于第二组。各瓣对数导数严格递减，故 $\gamma_1\ge\gamma_2,\ \alpha_1\ge\alpha_2$。模型 $(\sigma-z)^d$ 三个参数恰为原模型的 $\sigma$ 倍。由 (3) 即得逐项夹逼

$$
 (1-\eta)(\alpha_0,\beta_0,\gamma_0)
 \ \le\ (\alpha,\beta,\gamma)\
 \le\ (\alpha_0,\beta_0,\gamma_0). \tag{4}
$$

## 3. 从两个驻点消去主项

定义

$$
 J(z)=\sum_j j^2\frac{3+z-s_j}{(1-z)^2-2(1+z)s_j+s_j^2}.
$$

由第二节配对恒等式，$S(z)=d/(1-z)+J(z)/(H^2(1-z))$。代回 (1)，在 $z=\alpha,\gamma$ 同时有

$$
 H^2 f(z,\beta)=-z(z-\beta)J(z).
$$

相减后除以 $\alpha-\gamma$ 得

$$
 3H^2+(d+1)B-(d+3)(A+C)
 =\frac{\alpha(\alpha-\beta)J(\alpha)+\gamma(\beta-\gamma)J(\gamma)}
             {\alpha-\gamma}. \tag{5}
$$

左侧在奇数 $d$ 时为整数，在偶数 $d$ 时属于 $\mathbb Z+3/4$。右侧能用 (4) 做精确区间估计。

取试探截点 $H_*\ge20d$。对所有 $H\ge H_*$，在 (4) 中可以用 $\Delta_*=(d-1)^2/(4H_*^2)$ 代替 $\Delta$，所得区间一次覆盖所有这些 $H$。将 $z=\alpha$ 或 $\gamma$ 的包围区间记为 $[u,w]$。令 $V=\sum_jj^2=d(d^2-1)/12$，则

$$
 V\frac{3+u-\Delta_*}{(1-u)^2}
 \ \le J(z)\le\
 V\frac{3+w}{(1-w)^2-2(1+w)\Delta_*}.
$$

左界用了 $s_j^2\le2(1+z)s_j$。程序检查右界分母和各参数区间之间的距离均为正，再把上下界代入 (5) 的正因子计算区间。若区间减去相应偏移后，下端的向上取整大于上端的向下取整，则全部 $H\ge H_*$ 已排除。程序从 $20d$ 开始加倍寻找这样的 $H_*$。对 $2\le d\le500$，每个 $d$ 都找到了有效截点。

## 4. 截点以内的整数筛

记 $D(x)=x(x^2-B)$，$t=\min(2a,d)$，$N_t=\operatorname{lcm}(1,\dots,t)$。将 (1) 在 $a$ 处拆为部分分式，抵消相同项后写成

$$
 \sum_{i\in I}\frac1i-\sum_{i\in J'}\frac1i
 =\frac{2D'(a)}{D(a)},\quad
 I=[L-a+1,L-a+t],\quad J'=[m+a-t+1,m+a].
$$

两段均取整数，互不相交。置 $B_J=\binom{m+a}t,\ B_I=\binom{L-a+t}t$。令 $Q=1$ 若 $2a<d$，否则取 $Q=D(a)>0$。右侧分母整除 $N_t Q$。确实，$2a<d$ 时，$D'/D$ 的三项分母 $a,a-b,a+b$ 都不超过 $t$。

对素数 $p$ 置 $q=\nu_p(N_t)$，$r=q+\nu_p(Q)$，令 $e$ 为 $J'$ 中单项的最大赋值。由每一阶素幂的倍数计数，$e-q\le\nu_p(B_J)\le e$，因为长度 $t$ 的连续整数段中 $p^k$ 的倍数个数与 $\lfloor t/p^k\rfloor$ 之差为 0 或 1，且 $q<k\le e$ 时必为 1。$I$ 同理。

若 $e>r$，则 $I$ 中最高赋值也必须为 $e$，否则两段的最高赋值项合计仅一个，倒数之差的分母赋值超过 $r$。两段分别仅一个项的赋值超过 $q$，记两项为 $u,v$。由 $\nu_p(1/u-1/v)\ge-r$ 可知 $p^{2e-r}\mid v-u$。由于 $0<v-u<d+2a$，故 $p^{2(e-r)}<d+2a$。合并 $e\le r$ 的直接情形得到

$$
 B_J \mid N_t Q N_{\lfloor\sqrt{d+2a}\rfloor}.
 \tag{6}
$$

当 $2a<d$ 时还有 $B_J\mid N_t B_I$，因为此时 $r=q$ 且 $e>q$ 时 $\nu_p(B_I)\ge e-q$。

只需检查 $d+3\le m\le H_*+\lfloor(d-1)/2\rfloor$。程序区分两种情况，用闭整数区间 $[x,y]$ 批量剔除。

* 若 $2a<d$，逐个枚举 $t=2a\in\{6,8,\dots\}$，由 (2) 与 $a\le L$ 限制 $m$。$B_J$ 随 $m$ 递增，$B_J/B_I=\binom{m+a}t/\binom{m-d+a}t$ 随 $m$ 递减，后者可逐因子比较。在左端检查 (6) 的大小条件，在右端检查 $B_J/B_I\le N_t$。
* 若 $2a\ge d$，取 $a_{\min}=\lceil d/2\rceil$。由 $m\ge d+a$ 和 (2) 限制 $m$ 的下界。对整段取 $a_{\max}=\min(y-d,\lfloor\sqrt{(9y^2-1)/(d+9)}\rfloor)$，用 $D(a)\le a^3$ 得到必要条件
$$
 \binom{x+a_{\min}}d\le N_d N_{\lfloor\sqrt{d+2a_{\max}}\rfloor}a_{\max}^3.
$$

对剩下的每个 $(d,m)$ 用 $1\le c\le L-2$ 及 (2) 枚举 $c$。若 $H\ge20d$，再以 (4) 夹逼 $C$，即 $(H^2-(d-1)(d+9))\gamma_0\le C\le H^2\gamma_0$。最后置

$$
 Y=\prod_h(h^2-C),\quad Z=\sum_h Y/(h^2-C).
$$

由 (1) 有 $Y-CZ>0$ 和

$$
 B=\frac{C(3Y-CZ)}{Y-CZ}.
$$

若此式给出 $C<B<L^2$ 的整数平方，程序立刻报出待查参数并中止。实际没有一项通过。

## 5. 复算

在本目录执行 `python -I -B -X utf8 check.py`。程序 [check.py](check.py) 无第三方依赖，二分与界定过程均不使用浮点数。默认运行所得记录如下。

```text
d 2 500 blocks 499
largest H (283, 5795840)
finite pairs 15830
integer c tests 47141
unresolved 0
```
