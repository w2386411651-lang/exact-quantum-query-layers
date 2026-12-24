# 在任意多项式长度范围内，交替整数峰只有有限多组

2026 年 12 月 24 日 · OpenAI Codex 推导与写作 · 待独立复核

**定理。** 固定实数 $C,q\ge1$。取整数 $T=d+v-1$，$d\ge1,\ v\ge2$。对满足
$$
 T\le m\le T^q,\qquad d\le Cv
$$
的整数 $m$，考虑区间 $[-m+d-1,m-d+1]$ 上的多项式
$$
 P(x)=K^{-1}\prod_{h=m-d+1}^{m}(h^2-x^2)D(x)^2,\qquad K>0 .
$$
$D$ 是 $v-1$ 次首一多项式，有 $v-1$ 个互异整数根。假定全区间有 $0\le P\le1$，且内部有 $v$ 个互异整数点满足 $P=1$，与 $D$ 的根严格交替。则满足上述条件的参数及多项式总共只有有限多组。

峰和内部零点都是整数。我们将证明，它们也是同一个局部解析函数在等距节点上的值。高阶差分迫使函数的极限成为多项式，但全体根均为实数又排除了这种可能。

## 1　缩放和因式分解

反设有无穷多组，取 $T\to\infty$ 的序列。这是因为固定 $T$ 后 $m$ 及两组整数点各只有有限种可能，一个峰就确定 $K$。以 $z=x/m$ 为新坐标，仍记缩放后概率为 $P$。令
$$
 h_j=1-(j-1)/m,\quad X_j=h_j^2,\quad 1\le j\le d,\qquad
 \eta=h_d\ge v/T\ge\eta_0:=1/(C+1).
$$
记 $A,B$ 为缩放后峰和内部零点的首一根多项式。两组点分别关于零对称。事实上，在 $[-\eta,\eta]$ 上 $B$ 是权 $\sqrt{\prod(h_j^2-z^2)}$ 下唯一的同次首一极小元。若另一同次首一式不增大范数，在全部峰上对二者之差插值并比较最高次系数。各项因交替而同号，又合计为零，所以各项均为零。反射后配上适当符号仍为首一式，故 $B$ 有正确的奇偶性。根间 $\log P$ 严格凹，每段峰唯一，所以峰也对称。

写 $w(t)=\prod_{j=1}^d(X_j-t)$。由峰处均为驻点及偶性，
$$
 P(z)=\lambda w(z^2)B(z)^2,\qquad 1-P(z)=A(z)^2H(z^2),\qquad \deg H=d-1 .
$$
这里 $\lambda>0$，$H$ 在 $X_j$ 上插值函数
$$
 f(t)=1/A(\sqrt t)^2=\prod_{\ell=1}^v(t-\alpha_\ell)^{-1},
 \qquad 0\le\alpha_\ell<X_d ,
$$
其中 $\alpha_\ell$ 为各峰坐标平方，含重数。$P'$ 在每个内部零点、每个峰、每对相邻正外根之间及每对相邻负外根之间都有根，合计 $(v-1)+v+2(d-1)=2T-1$。故
$$
 P'(z)=c\,A(z)B(z)R(z^2),\qquad
 R(t)=\prod_{j=1}^{d-1}(Y_j-t),\quad X_{j+1}<Y_j<X_j,\quad c\ne0 .
$$

## 2　统一的解析半径

消去公共零点后，
$$
 V(z)=\frac{P'(z)^2}{4P(z)(1-P(z))}
     =\frac{c^2}{4\lambda}\frac{R(z^2)^2}{w(z^2)H(z^2)}.
$$
要控制 $V(z)/V(0)$，只需控制 $R/w$ 与 $H/w$ 相对变化。

**第一项。** 对 $|t|<\eta_0^2$，
$$
 \log\frac{R(t)w(0)}{R(0)w(t)}
 =\sum_{\ell\ge1}\frac{t^\ell}{\ell}
 \left(\sum_{j=1}^d X_j^{-\ell}-\sum_{j=1}^{d-1}Y_j^{-\ell}\right).
$$
括号内的数由交错性位于 $[0,X_d^{-\ell}]$，故绝对值级数由 $-\log(1-|t|/\eta_0^2)$ 控制。

**第二项。** 依降序节点作牛顿插值
$$
 H(t)=\sum_{k=0}^{d-1} c_k\prod_{j=1}^k(X_j-t),\qquad
 c_k=(-1)^k f[X_1,\ldots,X_{k+1}]>0 .
$$
令 $b_k=c_k\prod_{j=1}^k X_j$。关键估计为
$$
 \frac{b_{k-1}}{b_k}\le\frac{k}{v+k-1}\le\frac{2C}{2C+1}=:\rho<1
 \qquad(1\le k<d).                                      \tag{1}
$$

展开 $f(t)=\sum_{p\ge v} e_p t^{-p}$，系数非负，各节点处绝对收敛。置 $u_j=1/X_j$。对单项 $t^{-p}$，$c_k$ 的相应值为
$$
 \left(\prod_{j=1}^{k+1}u_j\right) H_{p-1}(u_1,\ldots,u_{k+1}),
$$
其中 $H_\ell$ 是所有次数 $\ell$ 单项式之和，各项系数为 1。对 $(t-s)^{-1}$ 作差商再取 $s^{p-1}$ 系数即可验证。由于 $u_{k+1}$ 最大，
$$
 H_\ell(u_1,\ldots,u_{k+1})\ge
 \frac{k+\ell}{k} H_\ell(u_1,\ldots,u_k).
$$
事实上，记旧变量的和式为 $H_\ell^{[k]}$。将每个单项式中每一个因子分别换成新变量后，乘积只会增大。按换掉一个因子后所剩的单项式归组，有 $\ell H_\ell^{[k]}\le(k+\ell-1)u_{k+1}H_{\ell-1}^{[k]}$。用递推 $H_\ell^{[k+1]}=H_\ell^{[k]}+u_{k+1}H_{\ell-1}^{[k+1]}$ 对 $\ell$ 归纳即得。于是 $c_k/c_{k-1}\ge u_{k+1}(v+k-1)/k$，乘以 $X_k$ 得 (1) 第一步。第二步用 $v-1\ge v/2$。

因此 $(H/w)(t)/(H/w)(0)$ 是各项 $\prod_{j=k+1}^d(1-t/X_j)^{-1}$ 的凸组合，权重 $b_k/\sum b_i\le\rho^{d-1-k}$。特别地 $H(0)>0$，且这一比值与 1 之差的绝对值至多为
$$
 \sum_{s\ge1}\rho^{s-1}\left((1-|t|/\eta_0^2)^{-s}-1\right).
$$
这个几何级数之差在 $|t|/\eta_0^2<1-\rho$ 收敛，在原点趋于零。因此存在只依赖 $C$ 的 $0<2\delta<\eta_0$，使得在复圆盘 $|z|<2\delta$ 上可以解析取
$$
 U(z)=\sqrt{V(z)/V(0)},\qquad |U(z)-1|\le1/4,\qquad U(0)=1 .
$$
这是实系数偶解析函数。

## 3　相位的尺度和逆函数

令 $\omega=\sqrt{V(0)}>0$，$\phi(z)=\omega\int_0^z U(s)\,ds$。则 $P$ 在此圆盘上等于 $\sin^2\phi$ 或 $\cos^2\phi$。中心为内部零点或峰，$P$ 或 $1-P$ 在此有恰好二重零点。对有二重零点者先取解析平方根，再取局部反正弦，所得导数平方为 $V$，适当选符号后导数为 $\omega U$。用恒等定理延伸。

对 $0<y<2\delta$，写 $\phi(iy)=i\omega u(y)$，其中 $3/4\le u'(y)\le5/4$。全部 $2T$ 个根 $r_j$ 均为实数且在 $[-1,1]$，按重数计。因而
$$
 \frac{2T\delta}{1+\delta^2}
 \le\frac{d}{dy}\log|P(iy)|\bigg|_{y=\delta}
 =\sum_{j=1}^{2T}\frac{\delta}{r_j^2+\delta^2}
 \le \frac{2T}{\delta}.
$$
中间的量等于 $2\omega u'(\delta)$ 乘 $\tanh(\omega u(\delta))$ 或 $\coth(\omega u(\delta))$。由 $\coth t\le1+1/t$ 得 $\omega$ 至少按 $T$ 的量级增长。故两种双曲因子均趋于 1，另一个不等式给出 $\omega=O(T)$。对充分大的 $T$ 有 $0<c_1\le\omega/T\le c_2$。

令 $\theta=\phi/T$。它们在圆盘内一致有界，导数实部下界为 $3c_1/4$，沿线段积分可知单射。因 $|\theta(z)|\ge 3c_1|z|/4$，在 $|z|=\delta$ 上应用鲁歇定理可知每个像都包含一个固定的中心小圆盘。记逆函数为 $X$。在更小的固定闭圆盘内，$X$ 任意固定阶导数均有一致上界。由解析函数正规族定理，沿子列令 $\theta,X$ 在各自小圆盘内局部一致收敛，记极限为 $\theta_*,X_*$，两者在零点附近仍互逆。

## 4　整点强迫极限为多项式

对小圆盘内的实数节点 $s_j=j\pi/(2T)$，$P(X(s_j))$ 是 0 或 1。这些点来自给定的内部零点或峰，因为全区间内的根和驻点均已列完。因而 $mX(s_j)$ 是整数。

取整数 $k>q$。步长为 $\pi/(2T)$ 的任意 $k$ 阶前向差分，只要所有节点都在上述固定实小区间内，就满足
$$
 |m\Delta^k X(s_j)|\le m\left(\frac{\pi}{2T}\right)^k
   \sup|X^{(k)}|=O(T^{q-k})\to0 .
$$
左边是整数，故最终全部等于零。缩小区间后，在任一点附近取趋向该点的网格节点。除以步长的 $k$ 次方并利用解析函数导数的局部一致收敛，得 $X_*^{(k)}=0$。故 $X_*$ 是次数不超过 $k-1$ 的多项式。

## 5　实根与对数增长给出矛盾

再取子列，使 $2T$ 个根的经验概率测度弱收敛到 $[-1,1]$ 上的概率测度 $\mu$。在小圆盘的上半部，
$$
 \frac{P'(z)}{2T P(z)}
 =\frac1{2T}\sum_{j=1}^{2T}\frac1{z-r_j}
 \ \longrightarrow\ \int_{-1}^1\frac{d\mu(r)}{z-r}.
$$
由 $\theta'$ 的实部下界，$\operatorname{Im}\theta(z)\ge3c_1\operatorname{Im}z/4$。故 $\cot(T\theta(z))$ 与 $-\tan(T\theta(z))$ 均趋于 $-i$。从正弦或余弦表达式得
$$
 \theta_*'(z)=i\int_{-1}^{1}\frac{d\mu(r)}{z-r}.
$$
右边在整个上半平面解析，有单值原函数。取原函数的常数使它与 $\theta_*$ 一致，即把 $\theta_*$ 延拓到了上半平面。由于 $X_*$ 是多项式，恒等式 $X_*(\theta_*(z))=z$ 也在整个上半平面成立。但 $|\theta_*'(iy)|\le1/y$，所以 $|\theta_*(iy)|=O(1+\log y)$ 对 $y\ge1$ 成立。任何固定次数的多项式作用在其上都不可能等于 $iy$。矛盾，定理得证。

## 推论

[前期线性界](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/diophantine/linear.md)给出 $d<2^{26}v$，所以对全部上述交替型整数峰，在任何固定多项式长度范围内都只剩有限多组参数。特别地，由[长输入反射定理及其附录](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)和[两峰估计](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/fixed-minority-20261224/fixed-minority/diophantine/proof.md)，在 $2T^2\le n\le 2T^q$ 的精确查询取等问题中，少数答案占至少两层的例子只有有限多张表。这里 $v$ 可以随 $T$ 增长。该推论没有断言所有更短的取等问题都具有交替型。
