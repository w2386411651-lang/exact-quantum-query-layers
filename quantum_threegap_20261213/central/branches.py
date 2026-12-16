"""Independent branch coverage check. Run python -B branches.py.

This checks the geometry orbits and the exact partition of legal completions
after the two tail filters. Coefficient signs are checked separately.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
import json
import runpy


HERE = Path(__file__).resolve().parent
TRIPLES = {'6.1.2.4.3/00': -3, '8.2.4.6.4/0': 4}


def legal(word):
    return word.count('?') <= 3 and '01' not in word and '10' not in word


def split_roots():
    # Generate the full six-site strip before taking four-site orbits.
    roots = set()
    for letters in product('01?', repeat=6):
        strip = ''.join(letters)
        if not legal(strip) or set(strip[1:-1]) < {'0', '1', '?'}:
            continue
        core = strip[1:-1]
        other = core.translate(str.maketrans('01', '10'))
        roots.add(min(core, core[::-1], other, other[::-1]))
    return roots


def geometries(d, holes):
    """Generate actual missing sites before folding the reflected endpoints."""
    result = set()
    for right in range(3, d-1):
        left = right-d
        for gaps in combinations(range(left+1, right), holes):
            if (right == 3 and 2 not in gaps) or (left == -2 and -1 not in gaps):
                continue
            direct = (right, *(right-g for g in reversed(gaps)))
            mirror = (1-left, *(g-left for g in gaps))
            a, *dist = min(direct, mirror)
            result.add((d, *dist, a))
    return result


def roots(count):
    for word in sorted(split_roots()):
        yield 'split', 'S'+word, -1, word
    for folder, holes, maximum in [('inner', 2, 14), ('length', 3, 23)]:
        mod = runpy.run_path(str(HERE.parent/folder/'tails.py'))
        pending = mod['result']()['residual']
        assert len(set(pending)) == len(pending)
        for d in range(5, maximum+1):
            all_cases = geometries(d, holes)
            assert all_cases == set(mod['cases'](d))
            count[folder+'_geometries'] += len(all_cases)
            todo = {z for z in pending if z[0] == d}
            assert todo <= all_cases
            for z in sorted(todo):
                _, *dist, a = z
                core = '1'+''.join('?' if t in dist else '0' for t in range(d-1, 0, -1))+'1'
                yield folder, '.'.join(map(str, z)), a-d, core
        assert all(5 <= z[0] <= maximum for z in pending)


def check():
    data = json.loads((HERE/'separators.json').read_text(encoding='utf-8'))
    assert not set(data).intersection(TRIPLES)
    pool = defaultdict(set)
    for key in [*data, *TRIPLES]:
        name, suffix = key.split('/')
        pool[name].add(suffix)
    count = Counter()
    for family, name, left, word in roots(count):
        tags = pool.pop(name)
        count[family+'_roots'] += 1
        # Sort all outside coordinates at once. Negative sites win ties.
        pts = [x for x in range(-7, 9) if not left <= x < left+len(word)]
        pts.sort(key=lambda x: (abs(2*x-1), x))
        depth = max(map(len, tags))
        assert depth <= len(pts)
        used = set()
        base = dict(enumerate(word, left))
        # Enumerate every possible completion to the *same* depth, allowing
        # any remaining holes to lie strictly outside this neighborhood.
        for ext in product('01?', repeat=depth):
            if ext.count('?')+word.count('?') > 3:
                continue
            coords = {**base, **dict(zip(pts, ext))}
            if not legal(''.join(coords.get(x, '-') for x in range(-2, 4))):
                continue
            masks = [''.join(ext[:t]) for t in range(depth+1)]
            matches = tags.intersection(masks)
            assert len(matches) == 1, (name, ext, matches)
            tag = matches.pop()
            count['legal_completions'] += 1
            if tag in used:
                continue
            used.add(tag)
            key = name+'/'+tag
            assigned = {**base, **dict(zip(pts, tag))}
            if key in TRIPLES:
                x = TRIPLES[key]
                assert ''.join(assigned[t] for t in (x-1, x, x+1)) == '010'
                for h in (1, 2, 3):
                    assert sum(assigned.get(t) == '0' for t in range(-h, h+2)) >= h
                count['analytic_triples'] += 1
            else:
                assert len(data[key]['coeff']) == sum(v != '?' for v in assigned.values())
                count[family+'_certificates'] += 1
        assert used == tags, (name, tags-used)
    assert not pool and count['analytic_triples'] == 2
    count['certificates'] = len(data)
    return dict(verified=True, **count)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(check(), indent=2))
