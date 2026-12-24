# How many Hamming layers can an exact quantum algorithm solve?

**Research preview · 24 December 2026**  
[English manuscript](signed-moment.tex) · [中文证明](parity.md) · [Checks](verify.py) · [PDF and offline edition](https://github.com/w2386411651-lang/exact-quantum-query-layers/releases/tag/signed-moment-20261224)

## The result

For a positive query budget $T$ and $n\ge2T$, our proof gives a maximum of **$2T+1$ layers on even inputs and $2T$ layers on odd inputs**. Here a layer contains every string of a given Hamming weight. The algorithm must be exact on each promised string, and both output labels must occur.

More generally, choose $N$ complete layers of an $n$-bit cube and their nonconstant labels to minimize the exact query count. For $2\le N\le n+1$ we obtain

$$
 C(n,N)=\lfloor N/2\rfloor+\mathbf1_{\{n\ \mathrm{odd},\,N\ \mathrm{odd}\}}.
$$

Suppose $T$ queries suffice on $2T+1$ specified weights $S$. The new step reverses the last query and compares two polynomial coefficients. It yields

$$
 \sum_{w\in S}(-1)^{f(w)}(2w-n)=0.
$$

An odd number of odd integers cannot sum to zero. This removes the input-length threshold from the odd-length conclusion of the [earlier draft](https://github.com/w2386411651-lang/exact-quantum-query-layers/releases/tag/v0.3.0). The earlier reflection theorem remains stronger in its own range. The general lower bound appears in [Ye et al.](https://arxiv.org/abs/2612.12924) and [Xu et al.](https://arxiv.org/abs/2612.09507). The upper construction is due to [Qiu and Zheng](https://doi.org/10.1103/PhysRevA.97.062331).

## 中文导读

假设输入是一串 0 和 1。写下其中 1 的个数，就得到了这串输入的重量。现在允许你自己挑选若干重量，并规定每种重量应该答 0 还是 1，两种答案都要有。算法必须对每个符合条件的输入保证答对。哪种设计最省查询？

| 输入位数 | 指定层数 | 答 1 的重量 | 答 0 的重量 | 最少查询 |
|---:|---:|---:|---|---:|
| 14 | 11 | 7 | 0 至 4 和 10 至 14 | 5 |
| 15 | 11 | 8 | 0 至 5 和 11 至 14 | 6 |
| 22 | 15 | 11 | 0 至 6 和 16 至 22 | 7 |
| 23 | 15 | 12 | 0 至 7 和 17 至 22 | 8 |

最后一行有 24 个可能的重量，其中 9 层免答。此前按缺层数逐个分析的证明不直接覆盖它。现在只要输入位数和指定层数都是奇数，就能用同一个恒等式说明为何要多查一次。

**范围。** 公式给出所有设计里最省查询的代价。指定某一张具体答案表时，所需查询次数可能更高。[第 7 节](parity.md)给出了只需五个指定层就能说明这一差别的例子。偶数长度上哪些具体表能达到最低次数，仍有待完整分类。

## Reproduction

From this directory, run the following with Python 3.12 and its standard library.

~~~sh
python -I -B -X utf8 verify.py
~~~

* The [layer audit](audit/parity_check.py) checks projections, the restricted-coordinate identity and double roots on $1\le n\le8$ using integer matrices. [Methods](audit/parity_check.md)
* The [coefficient check](audit/coefficients.py) tests 106,470 choices of inner labels for free dimension $2\le m\le13$ using finite differences. These include candidates that do not correspond to an algorithm. It also checks the upper construction for all 5,050 choices of $1\le n\le100$ and $2\le N\le n+1$ with exact rational probabilities.
* The [saved report](verified.json) records the expected outputs. These finite tests check identities used in the proof. The theorem for arbitrary parameters rests on the analytic argument.

**Disclosure.** OpenAI Codex developed the arguments, code, checks and text. This research draft has not received independent human review. Priority has not been established. It makes no claim about measured hardware speed.

本稿由 OpenAI Codex 参与推导、编程、复核与撰写，尚未经过独立人工评审或确认学术优先权。GitHub 研究预览不代表期刊录用。
