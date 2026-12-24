"""Optional search with SciPy. The exact verifier far.py does not need SciPy."""
from far import HERE, partitions, check_form, polynomial
import sys
import json
from litefind import find


def search(residual):
    roots, _, _ = partitions(residual)
    data = {}
    pending = []

    def visit(word, suffix):
        v = {i: int(c) for i, c in enumerate(word+suffix, -9) if c != '?'}
        for cut in range(6, max(max(v), 6)+1):
            cert = find(v, [13, 26, None], cut=cut)
            if max(polynomial(check_form(v, cert), 13)) < 0:
                data[word+'/'+suffix] = cert
                return
        if max(v) == 9:
            pending.append(word+'/'+suffix)
        else:
            for bit in '01':
                visit(word, suffix+bit)

    for word in roots:
        visit(word, '')
    if pending:
        raise ArithmeticError(pending)
    return data


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    residual = json.loads((HERE/'tails.json').read_text())['residual']
    data = search(residual)
    (HERE/'far_separators.json').write_text(json.dumps(data, indent=1)+'\n', encoding='utf8')
    print(json.dumps(dict(separators=len(data))))
