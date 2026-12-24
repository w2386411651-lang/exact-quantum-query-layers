"""Exact rational comparisons from section 4, extend.md."""
from fractions import Fraction as F

def check(name,ok):
    if not ok:
        raise ArithmeticError(name)
    print(name, "OK")

d=2000
e0,e1=F(27,10),F(11,4)
check("outer", 25*81<=d+25)
check("inner", F(d,3)-F(1,2)>=666 and F(16,1)/(1+F(4,666))>15 and 15*666>99**2)
check("short", (3+F(3,2*666))/15+F(1,99)<F(1,4))
check("factorial", 99*e1<F(6,5)**99 and 4*e0/F(6,5)>8)
check("pair", 1-F(1,81)>F(98,100) and (1-F(1,d**2))**2-F(1,81)>F(98,100))
check("middle", 2*e1**2*32**2<128**2 and 8**d*128*d**16<F(882,100)**d)
check("base", 8*e1*5<37*3)
check("long lower", d**29>50000**20)
check("long upper", 37**5<420**3 and 2*e1**2*25**20<F(11,10)**d and
      4**4*420*F(11,10)/(F(98,100)*e0**2)<20000)
