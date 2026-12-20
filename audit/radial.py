"""Independent non-rigorous diagnostic: integrate unscaled m,N,y in log r.
No series tables, transformed ODE or candidate coefficients are used."""
from math import pi
import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import struct
s,w=leggauss(48)
s=(s+1)/2; w=w/2
def star(d,u,A0=1.0):
    depth=-np.log1p(-d)
    a=u/d
    def matter(y):
        if y.real<=0: return 0.,0.,0.
        vmax=np.sqrt(np.expm1(2*y))
        v=vmax*s
        eps=np.sqrt(1+v*v)
        # 1-exp(-y)*eps, avoiding cancellation at small y
        f=A0*np.expm1(a*(-np.expm1(-y)-np.exp(-y)*v*v/(eps+1)))
        dv=4*pi*vmax*w*v*v*f
        return np.dot(eps,dv),np.dot(v*v/(3*eps),dv),np.sum(dv)
    rho,p,n=matter(depth)
    scale=np.sqrt(depth.real/(4*pi*rho.real))
    start=scale*1.e-7
    initial=np.array([depth-2*pi*(rho/3+p)*start**2,4*pi/3*rho*start**3,4*pi/3*n*start**3],complex)
    def rhs(t,state):
        y,m,num=state
        r=scale*np.exp(t)
        rho,p,n=matter(y)
        g=1-2*m/r
        return [-(m/r+4*pi*r*r*p)/g,4*pi*r**3*rho,4*pi*r**3*n/np.sqrt(g)]
    def event(t,state):return state[0].real
    event.terminal=True
    sol=solve_ivp(rhs,[np.log(1.e-7),15.],initial,method="DOP853",atol=2.e-18,rtol=8.e-13,events=event,max_step=.10)
    assert sol.status==1 and len(sol.y_events[0])==1
    return sol.y_events[0][0][1:]
def original(d,u):
    # cutoff surface motion contributes zero to both integrals
    eps=5e-7
    sd=star(d+1j*eps,u); su=star(d,u+1j*eps)
    M,N=sd.real
    md,nd=sd.imag/eps; mu,nu=su.imag/eps
    return np.array([M,N,-u*nu/N,u*(md*nu-mu*nd)/(M*M)])
def trial(k,d,u,dx,du):
    # Read the last polynomial and differentiate only at the box centre
    vals=np.zeros((3,3))
    with open('trials/%s.bin'%k,'rb') as f:
        f.seek(-4*969*8,2)
        a=np.fromfile(f,dtype=np.float64).reshape(4,969)
    h=0
    for i in range(17):
        for j in range(17-i):
            for l in range(17-i-j):
                if j+l<=1: vals[:,j+2*l]+=a[:3,h]
                h+=1
    vals[:,1:]/=np.array([dx,du])*9/16
    X,Y,Z=vals[:,0]
    C=Z/Y
    M=(16*pi*pi*np.sqrt(2))**(-.5)*d**.75*u**(-.5)*X**1.5*Y
    N=M*(1+d*C)
    ld,lu=1.5*vals[0,1:]/X+vals[1,1:]/Y
    cd,cu=(vals[2,1:]-C*vals[1,1:])/Y
    return np.array([M,N,.5-u*(lu+d*cu/(1+d*C)),(C+d*cd)*(.5-u*lu)+u*cu*(.75+d*ld)])
if __name__=='__main__':
    tests=[0,1,12,23,47,72,117,130,166,190,212,237,261,294,324,356,400,426,456,471,474,475,480]
    worst=np.zeros(4)
    print('cell d u M N D J relativeM relativeN absD absJ')
    for k in tests:
        dx,du=5/256,21/64
        d,u=(k//24+.5)*dx,(k%24+.5)*du
        if k==480:d,u,dx,du=.375,7.75,1/128,1/8
        z=original(d,u)
        ref=trial(k,d,u,dx,du)
        e=abs(ref-z);e[:2]/=z[:2]
        worst=np.maximum(worst,e)
        print(k,d,u,*['%.12g'%f for f in [*z,*e]])
    print('Max errors:',*worst)
    assert np.max(worst)<2e-6
