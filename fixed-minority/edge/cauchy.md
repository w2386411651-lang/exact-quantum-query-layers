# 用复变量把局部常数从 8 降到 4

下沿用[不同重量子空间之间的高阶差分界](proof.md)中的 $F,S,\delta,H$。本附录只改变交换子范数估计。所有推导由 OpenAI Codex 完成，尚待外部审阅。

**结论。** 如果重量 $i$ 与 $i+t_1,\ldots,i+t_r=u$ 的答案相反，$1\le t_1<\cdots<t_r\le2r-1$，则

$$
 \min_{i<j\le u}\sqrt{j(n-j+1)}<4T .
$$

因此在 $2T+1$ 层的取等问题中，$d=T+1-v$ 时，只需

$$
 d(n-d+1)\ge16T^2
$$

即可代替原来的 $64T^2$，推出反射性、偶数长度和给定少数层数后的候选唯一性。若 $v\le T/2+1$，则 $n\ge33T$ 已充分。

## 一　每次查询的代价

令 $z$ 为复变量，$\mathcal E_z(A)=e^{z S_{\rm out}}A e^{-z S_{\rm in}}$。由于提升算子幂零，$\mathcal E_z(A)$ 是矩阵值多项式，$z^r$ 项系数为 $\delta^r A/r!$。并且 $\mathcal E_z(AB)=\mathcal E_z(A)\mathcal E_z(B)$。所有与输入寄存器无关的运算都保持不变。

在每个地址块内，按被读输入位的 0、1 次序排列，

$$
 \mathcal E_z(O)=
 \begin{pmatrix}V_0&0\\ z(V_0-V_1)&V_1\end{pmatrix}.
$$

此处 $V_0,V_1$ 是酉门。两个输入分量的范数若为 $a,b$，输出分量的范数分别至多为 $a,2|z|a+b$。于是该块的算子范数至多为

$$
 \left\|\begin{pmatrix}1&0\\2|z|&1\end{pmatrix}\right\|
 =\sqrt{1+|z|^2}+|z|=\exp(\operatorname{arsinh}|z|).
$$

等号中第一步直接取转置乘原矩阵的最大特征值的平方根。不同地址为直和。对查询的伴随门应用同样的分块计算即可，无需把 $\mathcal E_z$ 与取伴随交换。

## 二　系数界

由 $F$ 的乘积表示可知 $\|\mathcal E_z(F)\|\le\exp(T\operatorname{arsinh}|z|)$。对任意单位向量所夹出的标量矩阵元用柯西系数公式，再取上确界，得

$$
 \frac{\|\delta^r F\|}{r!}\le
 \frac{\exp(T\operatorname{arsinh}\rho)}{\rho^r}\qquad (\rho>0).
$$

取 $\rho=r/T$ 且用 $\operatorname{arsinh}\rho\le\rho$，得到 $(eT/r)^r$。若需更紧的有限参数界，可与上一节的乘积求导界取小者。对 $1\le r<T$，最优半径为 $\rho_*=r/\sqrt{T^2-r^2}$，因对数导数为 $T/\sqrt{1+\rho^2}-r/\rho$。因此

$$
 \left(\frac{\|\delta^r F\|}{r!}\right)^2\le
 \min\left\{4^r\binom Tr^2,\quad
 \frac{(T+r)^{T+r}}{(T-r)^{T-r}r^{2r}}\right\}.
 \tag{3}
$$

当 $r=T$，令半径趋向无穷，约定 $0^0=1$，结论仍成立。$r>T$ 时该交换子恒为零。

## 三　任意节点与密集节点

原证明第三节的插值权重可直接核查。若插入 $y$ 后去掉末点 $b$，首点 $a$ 的重心系数变为原来的 $(a-b)/(a-y)$ 倍。故这一支必须乘 $(y-a)/(b-a)$。去掉首点的分支同理须乘 $(b-y)/(b-a)$。两项对 $y$ 的系数刚好抵消，其他节点的系数也与原式相同。

不断展开，令 $c_k$ 为落在连续节点 $k,\ldots,k+r$ 的总权重。它们非负且和为 1。下文取 $1\le r\le T$。写 $C_{T,r}$ 为 (3) 右侧的正平方根。由[矩阵差分公式 (2)](proof.md)得任意节点版

$$
 1\le \left(\prod_{\ell=1}^r t_\ell\right) C_{T,r}
       \sum_{k=i}^{u-r}\frac{c_k}{\sqrt{(k+r)_{\underline r}(n-k)_{\underline r}}}.
$$

这里保留了不同连续窗口的归一化因子。若只用 $D=\min_{i<j\le u}\sqrt{j(n-j+1)}$ 且 $u-i\le2r-1$，则

$$
 1\le \frac{(2r)!}{2\,r!}\left(\frac{eT}{rD}\right)^r .
$$

由于 $\log x$ 严格递增，用每个单位区间左端值与积分比较，再将首项 $\log r$ 替换为末项 $\log(2r)$，得

$$
 \sum_{j=r+1}^{2r}\log j
 <\int_r^{2r}\log x\,dx+\log2=r\log(4r/e)+\log2 .
$$

由此 $1<(4T/D)^r$，即得所述结论。

## 四　即使不能全部消去，高项也只能集中在低下标

回到取等问题，考虑任意非零高项 $j=d+h$，其中 $h\ge1$。此处 $j$ 是[反射定理](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_long_20261224/long.md)第二节中平方和权 $w_j$ 的下标。即使 $d(n-d+1)<16T^2$，仍有

$$
 j+1<\frac{32eT^2}{n-T+1}.
$$

事实上，根计数给出的锚点满足 $i\ge d-1$，$u\le T-1$ 且 $h\le2r$。任一所用窗口的归一化因子满足

$$
 \big((k+r)_{\underline r}(n-k)_{\underline r}\big)^{1/r}
 \ge(n-T+1)\left(\prod_{\ell=1}^r(d-1+\ell)\right)^{1/r}
 \ge(n-T+1)\left(d-1+\frac{r+1}e\right).
$$

第二步先对凸函数 $x\mapsto\log(d-1+e^x)$ 在 $x=\log\ell$ 上取平均，再用 $\log(r!)\ge\int_1^r\log x\,dx=r\log r-r+1$ 得到 $(r!)^{1/r}\ge r\exp(1/r)/e>(r+1)/e$。

将上一节中的 $D$ 换成最右边的平方根，得到 $(n-T+1)(d-1+(r+1)/e)<16T^2$。由 $j+1\le d+2r+1\le2e(d-1+(r+1)/e)$ 可得所需结论。故当 $n/T$ 趋于无穷时，所有非零高项的下标都为 $o(T)$。这里不对基础项 $P_d$ 施加同一下标界。

若至少有一个非零高项，取其最大下标 $J$。此时两个输出的所有非零项下标都不超过 $J$，在开区间 $(J-1,n-J+1)$ 上两种概率均非负。因此 $[J,n-J]$ 内的所有承诺重量都是 $P$ 的驻点，至少有 $2T+1-2J$ 个。按重量依次排列这些承诺层，每两个在这份排序中相邻且同标的层之间还各有一个驻点。因为非恒定的 $P$ 有 $\deg P'\le 2T-1$，这样的同标对至多有 $2J-2$ 个。这给出了内侧承诺序列偏离交替的次数上界。
