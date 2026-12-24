# 少数答案占一至六层时，哪些题能达到查询下界？

**2026 年 12 月 24 日 · 研究补记。** OpenAI Codex 完成推导、编程与写作。未经独立人工评审，学术优先权未核实。本补记写在[六次查询与十三层预览](https://github.com/w2386411651-lang/exact-quantum-query-layers/releases/tag/linear-layers-20261224)之后。该预览的附件保留原样。

给定一串 $n$ 位的 0 和 1。把其中 1 的个数相同的输入归为一层。在恰好 $2T+1$ 层上指定两种答案，其他层免答，并且至少有一层免答。记较少出现的答案占 $v$ 层。量子算法要在每个指定输入上保证答对。只数查询输入的次数。

**结论。** 若 $1\le v\le6$，则刚好用 $T$ 次查询的可能情形如下。可以把所有答案一起对调。

| 较少出现的答案占几层 | 可以达到下界的全部情况 |
|---|---|
| 1 | 输入长度为偶数。中间一层答 1，最左和最右各 $T$ 层答 0。 |
| 2 | 仅限六位输入、两次查询。重量 1 和 5 答 1，重量 0、3、6 答 0，重量 2 和 4 免答。 |
| 3 至 6 | 全部至少需要 $T+1$ 次。 |

第一行来自 [Ye 等的定理 1.3](https://arxiv.org/pdf/2612.12924#page=3)。六位例外已有[具体算法](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/pdf/quantum-two-missing-weights.pdf)。本补记要解决的是两个、三个少数层在任意长输入上是否还有别的例子。

**新增证明。** [两个少数层](two.md)把长倒数段压到 65 次整除检验。[三个少数层](bridge.md)先处理边界，再用[三个整数峰](three.md)排除内部解。前稿已处理[四至六个少数层](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/linear-layers-20261224/linear-layers/README.md)。拼合各分支即得上表。表中没有给出 $v\ge7$ 的完整分类。没有免答层时应使用[全定义域分类](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/v0.3.0/quantum_even_20261213/完整分类.md)。

**复核。** 在本目录运行以下命令，用 Python 3.12 标准库即可。它检查本补记的有限计算。前期引理和无穷范围论证仍需阅读证明。

~~~text
python -I -B -X utf8 verify_small.py
~~~
