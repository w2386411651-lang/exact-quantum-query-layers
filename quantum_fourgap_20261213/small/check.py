"""Audit stored coverage counts and compare the final tables with GDJ."""
from fractions import Fraction as R
from math import comb, prod
from pathlib import Path
import json


def audit():
    files = sorted(Path(__file__).resolve().parent.glob('m[0-9][0-9].json'))
    assert len(files) >= 14
    fields = ['orbits', 'gap_sets', 'total', 'all_centers', 'bounded', 'exterior']
    totals = dict.fromkeys(fields, 0)
    data = []
    for m, path in enumerate(files, 3):
        row = json.loads(path.read_bytes())
        assert row['m'] == m and row['T'] == m-2
        assert row['gap_sets'] == comb(2*m+1, 4)
        assert 2*row['orbits'] == row['gap_sets']+comb(m, 2)
        assert row['total'] == row['gap_sets']*((1 << (2*m-4))-1)
        detailed = 'first' in row
        keys = (['first'] if detailed else [])+fields[-3:]
        counts = dict.fromkeys(keys, 0)
        seen = set()
        for record in row['sparse']:
            gaps, c, mult, values = tuple(record[:4]), record[4], record[5], record[6:]
            reverse = tuple(-x for x in gaps[::-1])
            assert gaps == tuple(sorted(set(gaps))) and gaps <= reverse
            assert gaps not in seen and all(abs(x) <= m for x in gaps)
            seen.add(gaps)
            assert mult == 1+(gaps != reverse)
            assert c == next(x for x in [2, -2, 1, -1, 0] if x not in gaps)
            assert values[0] > 0 and values[-1] >= 0
            assert values == sorted(values, reverse=True)
            for name, value in zip(keys, values, strict=True):
                counts[name] += mult*value
        assert all(row[k] == counts[k] for k in counts)
        assert row['exterior'] == 1 == len(row['remaining'])
        gaps = [-2, -1, 1, 2]
        table = row['remaining'][0]
        assert table['gaps'] == gaps
        assert table['ones'] == [x for x in range(-m, m+1) if abs(x) >= 3]
        # Direct evaluation of the GDJ polynomial on all missing positions.
        assert table['probabilities'] == [
            str(1-prod(1-R(x*x, j*j) for j in range(3, m+1))) for x in gaps]
        data.append([m]+[row[k] for k in fields])
        for k in fields:
            totals[k] += row[k]
    return dict(verified=True, columns=['m']+fields, rows=data, totals=totals)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(audit()))
