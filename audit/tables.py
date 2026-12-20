"""Independent exact table; (1-z)^(-4) is NOT included."""
from math import factorial as fac,comb
from fractions import Fraction as F
from pathlib import Path
I,J=52,50
# B(n+3/2,j+2) = 4^(j+2)*(2n+2)! (j+1)! (n+j+3)! / ((n+1)! (2n+2j+6)!)
def beta(n,j):
    return F(4**(j+2)*fac(2*n+2)*fac(j+1)*fac(n+j+3),fac(n+1)*fac(2*n+2*j+6))
assert beta(0,0)==F(4,15)
bs=[[beta(n,j) for n in range(I+2)] for j in range(J+3)]
def root(i):
    return F(1) if i==0 else -F(comb(2*i,i),4**i*(2*i-1))
# expand (1-s/2)^i directly in s
T={}
for i in range(I+1):
    v=[F(comb(i,k),(-2)**k) for k in range(i+1)]
    for j in range(J+3):
        for a in range(2):
            T[a,i,j]=root(i)*sum(x*y for x,y in zip(v,bs[j][a:]))
def coeff(i,j):
    def r(a,l=0,b=0):return T.get((a,i-l,j+b),0)
    return (r(0)-2*r(0,1,1)+r(0,2,2),
            (2*r(1)-r(1,1)-r(1,1,1))/3,
            r(1)-r(1,1,1))
def enclose(x):
    f=float(x)
    assert abs(F(f)-x)<=abs(x)/2**52
    return f.hex()
# bound sqrt coefficients in absolute sum by 2, other factors by 4
d,u=F(13,32),F(33,4)
zrest=d**(I+1)
urest=(u**(J+1)/fac(J+2))/(1-u/(J+3))
tail=8*(zrest*sum(u**j/fac(j+1) for j in range(J+1))+urest)
assert tail < F(1,10**16)
with Path('exact.h').open('w') as f:
    print('constexpr double raw[53][51][3]={',file=f)
    for i in range(I+1):
        print('{',file=f)
        for j in range(J+1):
            print('{'+','.join(enclose(x/fac(j+1)) for x in coeff(i,j))+'},',file=f)
        print('},',file=f)
    print('};',file=f)
    print('constexpr double choose[212][19]={',file=f)
    for i in range(212):
        print('{'+','.join(enclose(F(comb(i,j))) for j in range(19))+'},',file=f)
    print('};',file=f)
print("Rational check, omitted series bound",float(tail))
