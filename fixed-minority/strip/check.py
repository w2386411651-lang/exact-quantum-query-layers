"""Exact coverage of all small matrix sizes for the adjacent-layer lemma."""
import json
from fractions import Fraction as F
from math import comb as C, factorial as fac


def test(h, a, y, k):
    b = y-h
    unit = F(fac(2*h)*fac(b-1), fac(y+h))
    # Coefficients of (1+z)^(2h+b) (1-z)^(-b).
    c = [sum(C(2*h+b,j)*C(b+i-j-1,i-j) for j in range(i+1)) for i in range(k+1)]
    bound = 2*(y+h+1)*(y+h)*unit*sum(F(z*z,C(2*h,i)) for i,z in enumerate(c))/4**h
    if bound < 1:
        return []
    xs = [x for x in range(-h,h+1) if x%2==y%2 and x not in (a,a-1)]
    mom = [sum(F(C(2*h,h+x)*x**s,(x-a)*(x-a+1)) for x in xs)-unit*y**s
           for s in range(2*k+1)]
    matrix = [[mom[i+j] for j in range(k+1)] for i in range(k+1)]
    pivots = []
    for i in range(k+1):
        z = matrix[i][i]
        assert z > 0, (h,a,y,i,z)
        pivots.append(str(z))
        for j in range(i+1,k+1):
            factor = matrix[j][i]/z
            for l in range(i+1,k+1):
                matrix[j][l] -= factor*matrix[i][l]
    return pivots


def main():
    assert 512*50*4**50 < 5**50
    h = 50
    assert C(3*h+2,h+2) >= (2*h+1)*4**(h+1)
    assert F(3**3,4)*F(h**3,(h+3)*(2*h+2)*(2*h+1)) > F(2*h+3,2*h+1)
    rows = []
    total = allg = 0
    for h in range(2,50):
        for a in range(h+1,2*h+3,2):
            gmin = max(2,(a-1)//2)
            assert 2*gmin+2 >= a and (gmin==2 or 2*gmin<a)
            for y in (a,a-1):
                if y<=h:
                    continue
                p = test(h,a,y,h-gmin)
                total += 1
                allg += h-gmin+1
                if p:
                    rows.append(dict(h=h,a=a,y=y,gmin=gmin,pivots=p))
    return dict(all_parameters=allg,degree_maxima=total,scalar=total-len(rows),
                matrices=len(rows),pivots=sum(len(r["pivots"]) for r in rows),records=rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(json.dumps(main(),indent=2))
