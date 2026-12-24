# Exact quantum queries on alternating Hamming layers

**Research preview · 24 December 2026**  
[Proof in English](alternating/proof.en.md) · [中文证明](alternating/proof.md) · [内层交替的有限性](boundary.md) · [Reproduce the finite checks](verify.py)

## 哪些任务恰好能用 T 次查询完成？

输入是一个由 0 和 1 组成的字符串。只看它有多少个 1，就知道它属于哪个重量层。我们选定 $2T+1$ 个重量层，按重量从小到大，要求算法依次答 0、1、0、1，直至最后一个 0。允许跳过任意重量，跳过的层不要求答对。每一次量子查询都可以把多个位置放在叠加态中一起访问。

本稿证明，在允许整体交换 0 与 1 的意义下，只有下列三种情形能用 $T$ 次查询精确作答。前两种在 $T=1,n=2$ 时重合。

| 输入位数 | 指定重量 | 何时输出 1 | 最少查询次数 |
|---|---|---|---|
| $n=2T$ | 全部 | 1 的个数为奇数 | $T$ |
| 偶数 $n$ | $0,n/2,n$ | 恰好一半是 1 | 1 |
| 6 | $0,1,3,5,6$ | 有 1 个或 5 个 1 | 2 |

**因此，当 $T\ge3$ 时，只要还留有任何一个免答层，就至少要查询 $T+1$ 次。** 这一推论要求指定答案严格交替。例如从八位输入的九个重量层中任选七个，依次要求答 0、1、0、1、0、1、0，就至少要查询四次。

在另一个方向，[第二份证明](boundary.md)允许最外侧连续多个重量都答 0。它证明一类边界相邻的任务总共只有有限多个例外，尚未列出完整清单。

## Scope and evidence

[Ye et al., Theorem 1.1 and Section 5](https://arxiv.org/pdf/2612.12924#page=7) give the general layer bound and ask which symmetric partial Boolean functions attain it. This manuscript treats **strict alternation in the order of promised weights**. The three constructions are witnesses. The main result is the exclusion of every other alternating pattern, including those with arbitrarily long gaps. The broader equality problem remains open here.

The proof uses the [Blekherman sum-of-squares decomposition](https://arxiv.org/pdf/1601.02311#page=8) to obtain a continuous interval on which both probabilities are bounded. A complex phase forces strictly decreasing integer spacings. A comparison of derivatives at the boundary and a query hybrid argument reduce the remaining cases to a finite set.

Run the following command in this directory with Python 3.12. Only the standard library is used.

~~~sh
python -I -B -X utf8 verify.py
~~~

- [Lagrange interpolation](alternating/check.py) filters 5,436 parameter triples down to 714 and tests 41 complete node sequences. The [archive](alternating/checks.json) records every verdict.
- [Newton interpolation](alternating/crosscheck.py) uses looser bounds and tests 86 sequences. The two enumerations agree on all 41 shared sequences and leave only the centered nonnegative nodes $0,2,3$.
- [Six-bit construction](alternating/six.py) verifies the isometry and all 64 input strings with rational arithmetic. The output probabilities by Hamming weight are $0,1,2/5,0,2/5,1,0$.

The [stored report](verified.json) covers the finite calculations. The analytic arguments and the separate finiteness theorem require mathematical review.

**审阅说明**　OpenAI Codex 参与研究推导、写作、编程和内部复核。尚未经独立人工同行评审，未确认学术优先权。  
**Disclosure**　OpenAI Codex contributed to the derivations, writing, implementation and internal checks. Independent human review and priority assessment are pending.
