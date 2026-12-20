"""Exact coefficients for the three matter integrals. Python 3, standard library."""
from fractions import Fraction as F
from math import factorial, comb
from pathlib import Path
K,J,L=64,58,251
def exact_float(x):
    f=float(x)
    assert x>0 and abs(F(f)-x) <= x/F(2**52)
    return f.hex()

# M[k][i][j] = int s^(1/2+k) (1-s)^(1+j) (1-s/2)^i ds
M=[]
for k in range(2):
    row=[F(2,3+2*k)]
    for j in range(1,J+K+5):
        row.append(row[-1]*F(2*j,2*j+3+2*k))
    table=[row[1:]]
    for i in range(K):
        a=table[-1]
        table.append([(v+w)/2 for v,w in zip(a,a[1:])])
    M.append(table)
b=[F(1)]
for i in range(K):
    b.append(b[-1]*F(2*i-1,2*(i+1)))
def coeff(k,i,j):
    def A(i,h=0):
        return b[i]*M[int(k>0)][i][j+h] if i>=0 else F(0)
    if k==0:
        return A(i)-2*A(i-1,1)+A(i-2,2)
    if k==1:
        return (2*A(i)-A(i-1)-A(i-1,1))/3
    return A(i)-A(i-1,1)
with Path('moments.h').open('w') as out:
    print('constexpr double co[3][K+1][J+1]={',file=out)
    for k in range(3):
        B=[[coeff(k,i,j) for j in range(J+1)] for i in range(K+1)]
        # four successive partial sums multiply by (1-z)^(-4)
        for _ in range(4):
            for i in range(1,K+1):
                for j in range(J+1):
                    B[i][j]+=B[i-1][j]
        print('{', file=out)
        for row in B:
            print('{'+','.join(exact_float(v/factorial(j+1)) for j,v in enumerate(row))+'},', file=out)
        print('},', file=out)
    print('};', file=out)
    print('constexpr double bc[L+1][L+1]={', file=out)
    for i in range(L+1):
        print('{'+','.join(exact_float(F(comb(i,j))) for j in range(i+1))+'},',file=out)
    print('};',file=out)

# Rigorous tail majorant for the omitted coefficients, on the full complex boxes.
d,u=F(421,1000),F(33,4)
def positive_tail(first,ratio):
    assert 0<ratio<1
    return first/(1-ratio)
z_tail=positive_tail(comb(K+4,3)*d**(K+1),d*F(K+5,K+2))
U_tail=positive_tail(u**(J+1)/factorial(J+2),u/(J+3))
full=sum(u**j/factorial(j+1) for j in range(J+1))+U_tail
tail=8*(z_tail*full+U_tail/(1-d)**4)
assert tail < F(3,10**14)
print('Exact rational moment tables checked. Tail below 3e-14.')
