# Exact quantum queries for alternating promises on Hamming layers

Research draft, 24 December 2026. AI assisted with the derivation, implementation, and checks. The proof has not undergone independent peer review.

**Theorem.** Let $T\ge1$ and $n\ge2T$. Prescribe Boolean values on $2T+1$ distinct Hamming layers of the $n$-bit cube, with consecutive *prescribed* weights receiving opposite values. An exact algorithm using at most $T$ queries exists precisely in the following cases, up to exchanging the two outputs.

1. For $n=2T$, the function is parity on the entire cube.
2. For $T=1$ and $n$ even, the task is to distinguish weight $n/2$ from weights $0,n$.
3. For $T=2$ and $n=6$, the task is to distinguish weights $1,5$ from weights $0,3,6$.

The hypothesis permits arbitrarily many unspecified weights between consecutive prescribed ones. We derive a real interval bound from both output probabilities. An analytic phase then controls the integer spacings near the center. Comparing derivatives near the ends leaves 41 configurations for exact interpolation.

## 1. Reflection and the central interval

Call the less frequent output 1 and put $m=n/2$, initially allowing half-integers. By [Theorem 1.1 of Ye et al.](https://arxiv.org/pdf/2612.12924#page=3), a nonconstant task on more than $2T+1$ full layers requires more than $T$ queries. Thus every weight on which the algorithm gives a fixed deterministic answer is already prescribed.

Project the purified final state onto output 1 and average the vector over inputs of weight $w$. This gives a vector polynomial of degree at most $T$. Indeed, each query raises multilinear degree by at most one, and a degree-$k$ multilinear monomial averages to $\binom wk/\binom nk$. The average vanishes at the $T+1$ prescribed zeros, hence identically. At weights $0,n$ each layer is a singleton, so both endpoints are prescribed zeros.

Write $x=w-m$ and let $P(x)$ be the layer average of the acceptance probability. Choose the sign of $f=\pm(1-2P)$ so that $f$ equals 1 at the median prescribed point. We have $|f|\le1$ on the translated grid. Alternation gives $2T$ distinct zeros, so $\deg f=2T$. The difference $f(x)-f(-x)$ has degree below $2T$. Its divided difference of order $2T$ on the prescribed nodes vanishes. The numerator at each node has the weak sign of $f$ there, and the denominators alternate in sign. All summands therefore vanish, proving $f(x)=f(-x)$ by interpolation. Every reflected prescribed point has a deterministic answer and is itself prescribed. The set has odd cardinality, so its median is $x=0$ and $n=2m$ is even. Write the nodes as

$$
-y_T,\ldots,-y_1,0,y_1,\ldots,y_T,\qquad
0=y_0<y_1<\cdots<y_T=m,\qquad f(y_i)=(-1)^i.
$$

If $m=T$ we have case 1. Suppose $m>T$. Let $J$ count the consecutive prescribed integers starting at $m$ and proceeding inward. Set

$$
M=m-J+1,\qquad r=T-J+1.
$$

At least one pair of weights is missing. Thus $1\le J\le T$, $r\ge1$, $y_{r+j}=M+j$ for $0\le j<J$, and $M-1$ is unspecified.

**Interval bound.** We claim that $|f(x)|\le1$ throughout $[-M,M]$. Averaging the squared real and imaginary parts of the projected amplitudes over permutations gives a symmetric sum of squares of polynomials of degree at most $T$. By the [Blekherman decomposition](https://arxiv.org/pdf/1601.02311#page=8), each output probability averaged over a layer has the form

$$
\sum_{s=0}^T W_s(x)\|V_s(x)\|^2,\qquad
W_s(x)=\prod_{i=0}^{s-1}((m-i)^2-x^2),\qquad \deg V_s\le T-s.
$$

See also [a direct proof, Sections 2 and 3](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/signed-moment-20261224/signed-moment/parity.md). The probabilities sum to 1 identically by interpolation on $n+1$ points, since $2T\le n$. For $s>J$, each outer block of $s$ grid points contains at most $s-1$ prescribed points. Starting at either endpoint their labels alternate from 0. The two blocks together contain at most $2\lfloor(s-1)/2\rfloor\le s-1$ ones and $2\lceil(s-1)/2\rceil\le s$ zeros. At least $T-s+1$ points of each label remain where $W_s>0$. At those of the opposite label every component of $V_s$ must vanish, since all terms are nonnegative on the grid. Thus the term at index $s$ vanishes identically for both outputs. The remaining weights are nonnegative throughout $[-M,M]$, proving the claim.

## 2. An analytic phase and decreasing gaps

For $-1<u<1$, each interval between consecutive prescribed nodes contains a root of $f(z)=u$. This accounts for all $2T$ roots. Continuity of roots gives the same reality assertion at $u=\pm1$. Hence $f$ maps the open upper half-plane into $\mathbb C\setminus[-1,1]$.

There the equation $\xi+\xi^{-1}=2f(z)$ has a unique solution of modulus greater than 1. It is nonvanishing and analytic. Put $H(z)=\mathrm i\log\xi(z)$, so $\cos H=f$ and $\operatorname{Im}H=\log|\xi|>0$. The boundary values are continuous. Away from $f=\pm1$ the two roots are locally analytic, and at those exceptional points both approach the same nonzero value, admitting a continuous local logarithm. Choose the branch with $H(0)=0$. The boundary imaginary part is the nonnegative even function

$$
V(t)=
\begin{cases}
0,&|f(t)|\le1,\\
\log\big(|f(t)|+\sqrt{f(t)^2-1}\big),&|f(t)|>1.
\end{cases}
$$

Reflect across $(-M,M)$ by Schwarz reflection. For $-M<x<M$, Cauchy's formula gives

$$
H'(x)=\frac1\pi\int_{\mathbb R}\frac{V(t)}{(t-x)^2}\,dt,\qquad
H'''(x)=\frac6\pi\int_{\mathbb R}\frac{V(t)}{(t-x)^4}\,dt. \tag{1}
$$

Indeed, integrate in a disk slit along the two exterior real rays. The jump is $2\mathrm i V(t)$ and $H$ is bounded near the finite ends of the slits. Since $\xi=2f+O(1/f)$ on large upper semicircles, $H=O(\log|z|)$ there and on the reflected arcs. The outer integrals vanish and both real integrals converge absolutely.

As $V$ is positive for large $|t|$, $H'$ is positive and even, and $H'''>0$. Thus $H'$ increases strictly on $(0,M)$. Each $y_i$ for $0\le i<r$ is a critical point of $f$. No extra half-period fits between consecutive prescribed points, since that would give an additional zero of $f$. Consequently

$$
H(y_i)=i\pi\quad(0\le i\le r),\qquad
y_1>y_2-y_1>\cdots>y_r-y_{r-1}\ge2. \tag{2}
$$

The final inequality uses the missing point $M-1$. With $h(k)=k(k+3)/2$, integrality yields

$$
M-y_{r-i}\ge h(i)\qquad(1\le i\le r). \tag{3}
$$

## 3. Exterior critical points and curvature

If $J=1$ all exterior lists in this section are empty. For $J\ge2$ and $1\le j<J$ choose $p_j\in(M+j-1,M+j)$ by the mean value theorem. The sign of $f'(p_j)$ is the sign of the value at the right endpoint. The interval bound implies that $f'(M)$ is zero or has the sign of $f(M)$. Hence $f'$ has roots $c_1\in[M,p_1)$ and $c_j\in(p_{j-1},p_j)$ for $2\le j<J$. Counting the $2r-1$ central roots and the pairs $\pm c_j$ gives $2T-1$ distinct roots. All are simple and

$$
f'(x)=C x\prod_{i=1}^{r-1}(x^2-y_i^2)
\prod_{j=1}^{J-1}(x^2-c_j^2),\qquad C\ne0. \tag{4}
$$

Every $c_j$ is an extremum of absolute height at least 1. The interval between the two neighboring mean value points contains their common grid endpoint of height $\pm1$ and just one critical point, of the corresponding type. For $c_1$ use $M$ and $p_1$. Let $\alpha_j,\beta_j$ be the crossings of the corresponding signed unit level on either side, coinciding at $c_j$ if its absolute height is 1. Strict monotonicity between extrema and the value at $m$ give

$$
M\le\alpha_1\le c_1\le\beta_1<\alpha_2\le\cdots
\le c_{J-1}\le\beta_{J-1}<m.
$$

Together with their reflections, the central double contacts, and $\pm m$, these account for all $4T$ roots of $1-f^2$ with multiplicity. Canceling the central factors in $H'^2=f'^2/(1-f^2)$ and comparing leading coefficients gives

$$
H'(x)=\frac{2T}{\sqrt{m^2-x^2}}
\prod_{j=1}^{J-1}
\frac{c_j^2-x^2}{\sqrt{(\alpha_j^2-x^2)(\beta_j^2-x^2)}}
\qquad(0\le x<M). \tag{5}
$$

If $J=1$, integration gives $H(x)=2T\arcsin(x/m)$. For $T=1$ this is case 2. Otherwise $y_{T-1}/m=\cos(\pi/(2T))$. Twice the right side is an algebraic integer, being a sum of roots of unity, and lies strictly between 1 and 2. It cannot be rational. We may assume $J\ge2$.

At zero each product factor in (5) is at least $\alpha_j/\beta_j$. Its ratio to its value at zero is at most $\sqrt{(1-x^2/\beta_j^2)/(1-x^2/\alpha_j^2)}$. Multiplication using the endpoint order gives

$$
H'(0)\ge\frac{2TM}{m^2},\qquad
1\le\frac{H'(x)}{H'(0)}\le\frac1{\sqrt{1-x^2/M^2}}.
$$

Integrating to $M$ and using $H(M)=r\pi$ gives $H'(0)\ge2r/M$. Thus for $1\le i\le r$,

$$
y_i\le\frac{i\pi}{2}\min\left(\frac Mr,\frac{m^2}{TM}\right). \tag{6}
$$

For $r\ge3$, (2) and $H(y_2)=2H(y_1)$ imply

$$
1\le 2y_1-y_2
\le\frac{H(y_2)-H'(0)y_2}{H'(0)}
\le\int_0^{y_2}\left(\frac1{\sqrt{1-x^2/M^2}}-1\right)dx
\le\frac{y_2^3}{6(M^2-y_2^2)}. \tag{7}
$$

The last step uses $(1-u)^{-1/2}-1\le u/(2(1-u))$. For $r\ge4$, $y_2\le\pi M/r<M$, giving

$$
M\pi^3\ge6r(r^2-\pi^2). \tag{8}
$$

## 4. At most seven consecutive prescribed weights at either end

Write $\sigma=f(M)$. Strict monotonicity on $(y_{r-1},M)$ and the last gap of at least 2 give

$$
\int_0^1|f'(M-s)|\,ds<2,\qquad
-\sigma\int_0^1 f'(M+s)\,ds=2.
$$

Some $0<s<1$ therefore satisfies

$$
-\sigma f'(M+s)>0,\qquad |f'(M+s)|>|f'(M-s)|. \tag{9}
$$

At this point $M+s>c_1$ and, if $J\ge3$, $M+s<c_2$. Indeed the derivative changes sign at each simple root and all later exterior roots exceed $M+1$.

Take the logarithm of the ratio of absolute derivatives in (9) and divide by $2s$. For $t>1$ the power series gives

$$
\frac{\operatorname{arctanh}(s/t)}s\le\operatorname{arctanh}(1/t)
\le b(t),\qquad b(t)=\frac1t+\frac1{3t(t^2-1)}.
$$

In (4) the root at zero contributes at most $b(M)$. The pair $\pm y_{r-i}$ contributes at most $b(h(i))+b(2M-h(i))$. Indeed, convexity of $\operatorname{arctanh}(1/t)$ implies that the sum of its values at $M\pm y$ increases with $y\ge0$. Now use (3).

The root $c_1$ contributes a nonpositive amount since $0\le c_1-M<s$, and $-c_1$ contributes at most $b(2M)$. For $2\le j<J$ put $D=c_j-M$, so $s<D<j$. The contribution of $\pm c_j$ is

$$
-\frac{\operatorname{arctanh}(s/D)-\operatorname{arctanh}(s/(2M+D))}{s}
\le-\frac1D+\frac1{2M+D}\le-\frac1j+\frac1{2M+j}.
$$

Positivity of the logarithm now requires

$$
b(M)+b(2M)+\sum_{i=1}^{r-1}\big(b(h(i))+b(2M-h(i))\big)
>
\sum_{j=2}^{J-1}\left(\frac1j-\frac1{2M+j}\right). \tag{10}
$$

The left side decreases with $M$, while the right side increases with $M$ and $J$. Suppose $J\ge8$. For $1\le r\le7$ direct rational substitution at $J=8,M=h(r)$ violates (10) in all seven cases. For $r\ge8$ we have $M\ge44$ and $r/(M-1)\le8/43$. Using $b(t)\le1/(t-1)$ and $b(t)\le73/(72t)$ for $t\ge5$, the left side is at most

$$
\frac59+\frac{73}{72}\frac{13}{18}+\frac8{43}+\frac1{87}
<\sum_{j=2}^7\left(\frac1j-\frac1{90}\right).
$$

Here $b(2)=5/9$ and $\sum_{i=2}^\infty 1/h(i)=13/18$ by telescoping. The last sum bounds the right side of (10) from below, a contradiction. Hence $J\le7$.

## 5. Finite verification

Since $J\ge2$, the algorithm distinguishes the all-zero input from each input with just one 1. Let $p_{ti}$ be the probability of querying address $i$ at step $t$ on the all-zero trajectory. By the triangle inequality, a query increases the Euclidean distance between the two trajectories differing at $i$ by at most $2\sqrt{p_{ti}}$. Fixed unitaries preserve distance. Orthogonality of the final states and Cauchy–Schwarz give $2\le4T\sum_t p_{ti}$. Summing over $i$ yields $2m\le2T^2$. Hence $M\le T^2\le(r+6)^2$. For $r\ge13$,

$$
6r(r^2-(22/7)^2)>(r+6)^2(22/7)^3.
$$

This holds at 13 and both $r^3/(r+6)^2$ and $1-(22/7)^2/r^2$ increase thereafter. Since $\pi<22/7$, this contradicts (8). We are left with

$$
1\le r\le12,\qquad 2\le J\le7,\qquad
h(r)\le M\le(r+J-1)^2-J+1.
$$

[check.py](check.py) uses rational arithmetic, replacing $\pi$ by the upper bound $22/7$ in (6) and (8). After testing (8) and (10), it generates strictly decreasing integer gaps ending at 2 or more, using (6) and (7). Upon choosing $y_i$ there remain $l=r-i$ smaller gaps, so

$$
h(l)\le M-y_i\le l(y_i-y_{i-1})-l(l+1)/2.
$$

The last gap is determined by $M$, and the exterior nodes are fixed.

Let $q$ interpolate the values $(-1)^i$ at $y_i^2$ with degree at most $T$. Evenness forces $f(x)=q(x^2)$. Lagrange interpolation tests $q'(y_i^2)=0$ for $1\le i<r$, the bound on the entire integer grid, and $(-1)^r q'(M^2)\ge0$, in that order.

| Stage | Count |
|---|---|
| Parameter triples | 5,436 |
| Triples retained | 714 |
| Complete node lists | 41 |
| Rejected by interior derivatives | 33 |
| Rejected by the grid bound | 1 |
| Rejected by the boundary derivative | 6 |
| Remaining | 1 |

The only remaining nonnegative node list is $(0,2,3)$. [checks.json](checks.json) records each verdict. Run both checks in this directory with the Python 3.12 standard library.

~~~sh
python -I -B -X utf8 check.py
python -I -B -X utf8 crosscheck.py
~~~

[The second enumeration](crosscheck.py) uses neither (8) nor (10) within the finite range. It bounds only the first gap by (6), replacing $\pi$ by $16/5$ and rounding down to an integer $g$. For $r\ge3$ it tests (7) with the upper bound $2g-1$ for $y_2$. It chooses the remaining $r-1$ gaps as distinct elements of $\{2,\ldots,g-1\}$ in decreasing order and recovers the first from the total length. Newton interpolation on the full signed grid of prescribed nodes gives 86 lists, rejecting 64, 15, and 6 respectively. All 41 common verdicts agree, and only $(0,2,3)$ survives.

## 6. Algorithms

In case 1, pair the bits and obtain the XOR of each pair with one phase query. Their XOR is parity. In case 2, query the uniform superposition once and test for orthogonality to the initial state.

For case 3 let $z_i=(-1)^{b_i}$ for input bits $b_i$, $u=(1,\ldots,1)/\sqrt6$, $Q=uu^\dagger$, and $x=w-3$. The first phase query on $u$ gives $a_i=z_i/\sqrt6$. Apply the fixed map

$$
a\longmapsto
\left(Q-\tfrac45(I-Q)\right)a\ \oplus\
\left(\tfrac{3}{5\sqrt6}(a_i-a_j)\right)_{i<j}.
$$

The identity $\sum_{i<j}|a_i-a_j|^2=6\|(I-Q)a\|^2$ makes this an isometry, implementable by a unitary with ancillas. Measure which summand was obtained, resolving the second summand into individual pairs.

In the six-dimensional branch query the original addresses again and accept on projection onto $u^\perp$. With $c=\sum_i z_i/6=-x/3$, the unnormalized amplitudes after this query are $((9/5)c z_i-4/5)/\sqrt6$. The contribution to acceptance is $(81/25)c^2(1-c^2)=(9-x^2)x^2/25$.

A pair outcome $(i,j)$ certifies unequal bits. Query a uniform superposition over the other four addresses and accept on projection onto that uniform state. Each unequal pair occurs with probability $1/25$, and there are $w(6-w)=9-x^2$ such pairs. The mean phase on the four remaining bits is $-x/2$, so these branches contribute $(9-x^2)x^2/100$ in total.

Every path uses two queries. The total acceptance probability $(9-x^2)x^2/20$ is 1 at weights $1,5$, zero at $0,3,6$, and $2/5$ at the unspecified weights $2,4$. [six.py](six.py) verifies the 36 inner products of the isometry and the branch probabilities for all 64 inputs, including the 34 prescribed inputs, using rational arithmetic.
