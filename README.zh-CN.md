# 对称布尔函数的精确量子查询

本包研究固定 2T+1 个重量层时，哪些非恒定问题恰好可以用 T 次查询求解。每个重量层包含所有具有相同 1 的个数的输入。前五份研究稿处理相邻的五种长度，第四份也给出按给定输入长度和承诺层数计算最小查询成本的推论。

**补记。** 存在免答层，且少数答案占两至六层时，只有六位输入、两次查询的已知例外能刚好达到下界。详见[一至六层分类](minority-1-6/README.md)。另行运行[复核程序](minority-1-6/verify_small.py)可检查三组新增计算。

**六次查询与 13 个指定层。** 超过 12 位时，只有偶数长度可能刚好用六次。此时只能把正中间那层与两端各六层区分开。另给出适用于任意查询次数的反射定理，将充分条件改进到线性增长阶。常数较大，实际使用时可与原来的二次界取较小者。

[三道题的例子](linear-layers/README.md) · [英文短稿](linear-layers/linear-length.pdf) · [13 层证明](linear-layers/thirteen/proof.md) · [一般长度证明](linear-layers/phase/linear.md) · [复核入口](linear-layers/verify.py) · [另一个版本的末次查询引理](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/signed-moment-20261224/signed-moment/parity.md)

**固定少数层数的有限性定理。** 至少有一个重量免答时，如果较少出现的答案固定占两层或更多层，恰好达到 $T$ 次精确查询下界的例子只有有限多个。这里要求恰好指定 $2T+1$ 个重量，允许长度和查询预算同时变化。一般例外表还未列完。另给出恰好 11 层的全长度分类。

[通俗例子](fixed-minority/README.md) · [中文总证明](fixed-minority/finite.md) · [英文稿](fixed-minority/finiteness.pdf) · [11 层分类](fixed-minority/eleven/proof.md) · [复算](fixed-minority/verify.py)

[长输入定理](quantum_long_20261224/long.md) · [英文证明](pdf/quantum-long-inputs.pdf) · [源码](quantum_long_20261224/long-input.tex)

**v0.3.0** 新增长输入的反射定理。若 $n\ge 2T^2$，在 $2T+1$ 个指定重量上恰用 $T$ 次查询精确作答，两个答案的重量集合都必须关于中心对称。因此 $n$ 必为偶数。例如在 21 个指定重量上，200 位输入最少 10 次，201 位最少 11 次。这里取所有非恒定承诺表的最小值。另附[两个少数层的整数引理](quantum_long_20261224/reciprocal.md)与[三个少数层的排除证明](quantum_long_20261224/three/proof.md)。

**v0.2.0** 新增[四缺层分类](quantum_fourgap_20261213/四缺层.md)。例如，14 位输入的 15 个重量中指定 11 个，若要 5 次查询保证答对，只能免答 5、6、8、9，区分重量 7 和其他指定重量。另给出适用于任意免答层数的[中位层引理](quantum_fourgap_20261213/central/proof.md)。

| 输入长度 | 取等情况 | 中文说明 | 英文证明 |
|---|---|---|---|
| 2T | 全部取等函数的分类和构造 | [完整分类](quantum_even_20261213/完整分类.md) | [全定义域](pdf/quantum-even-classification.pdf) |
| 2T+1 | 缺一层时一律至少 T+1 次 | [单缺层](quantum_even_20261213/单缺层.md) | [单缺层证明](pdf/quantum-one-missing-weight.pdf) |
| 2T+2 | 广义 Deutsch–Jozsa 和一个六比特例外 | [两缺层](quantum_twogap_20261213/两缺层.md) | [两缺层证明](pdf/quantum-two-missing-weights.pdf) |
| 2T+3 | 缺三层时一律至少 T+1 次，且下界可达 | [三缺层及统一推论](quantum_threegap_20261213/三缺层.md) | [三缺层证明](pdf/quantum-three-missing-weights.pdf) |
| 2T+4 | 免答中心两侧最近的各两层，区分中心与其余指定层 | [四缺层](quantum_fourgap_20261213/四缺层.md) | [四缺层证明](pdf/quantum-four-missing-weights.pdf) |

前两份稿件采用解析证明。后三份采用计算机辅助证明，分支覆盖和精确有理数证书是证明的一部分。五缺层及以上的一般取等函数分类仍待研究。各篇的结论应在其假设范围内理解。

运行 `python -I -B -X utf8 verify.py` 可核对文件摘要并复算八组检查。也可在本目录依次执行下列命令，用 Python 3.12 标准库复核。复算不调用证书搜索程序，不需数值优化软件或量子硬件。

~~~text
python -I -B -X utf8 quantum_even_20261213/replay.py
python -I -B -X utf8 quantum_even_20261213/supplement/replay.py
python -I -B -X utf8 quantum_twogap_20261213/replay.py
python -I -B -X utf8 quantum_threegap_20261213/replay.py
python -I -B -X utf8 quantum_fourgap_20261213/replay.py
python -I -B -X utf8 quantum_long_20261224/replay.py
python -I -B -X utf8 fixed-minority/verify.py
python -I -B -X utf8 linear-layers/verify.py
~~~

归档完整性可依据 SHA256SUMS.txt 核对。可选的 interior/search.py 和 central/generate.py 会覆盖相应证书，需要 NumPy 和 SciPy，宜仅在副本中使用。英文证明的 main.tex 位于各自 review 或 supplement 子目录，排版使用 Tectonic 和 Latin Modern 字体。guide.py 用于在原 Windows 工作区中给首篇拼接中文导读。

另附[相邻异色层的一个通用下界](quantum_threegap_20261213/inner/depth.md)，它不依赖三缺层定理的计算机筛查，另可运行 quantum_threegap_20261213/inner/check_depth.py 检查示例。早期研究目录仅选收相关证明和依赖。OpenAI Codex 完成了主要推导、程序、检验与文字工作。稿件在 GitHub 公开供复核，未经外部同行评审，未确认优先权，未向期刊投稿。
