"""Rational checks of the inequalities in linear.md. No numerical quadrature."""
from fractions import Fraction as F
from math import factorial

# pi in (3,22/7), log 2 > 2/3 and e < 11/4.
pi0, pi1 = 3, F(22, 7)
u = F(1, 2**38)  # T/n
b = F(1, 2**28)  # upper bound on D/T and 1/T
assert 32*F(11,4)/(1-u) < 100
assert 800*u < b
# Count central intervals, then blocks and discarded exceptional sets.
assert 2 - 6*b/8 - pi1/3 - 2*b > F(9,10)
assert F(9,120) - (b/2+b) > F(1,15)
exception = F(2,100) + F(200,10**6) + 2*pi1/(500*F(2,3))
assert exception < F(1,25)
assert F(1,15)-F(1,64)-exception/6 > F(1,25)
# Analytic inverse and arithmetic contradiction.
s = F(1,2**14)  # r D
assert 128*b <= F(1,2**21) < s/2
assert s < F(1,200) and 1000+2*s*10**6 <= 2048
assert 1024*s == F(1,16) and 1/(1-1024*s)-1 < F(1,8)
assert 6*pi0/(128*F(9,8)) > F(1,10)
assert F(7,160)>F(1,40) and 20*pi1 < 64
assert factorial(12)*64**12*(2**14*2**10)**11 < 2**365
assert 2**365*u**10 < 1 and 11*b < F(1,25)
print("Linear threshold constants verified.")
