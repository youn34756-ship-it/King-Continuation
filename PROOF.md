# Continuation for the isotropic King law

This note explains the proof presented for review. It uses Propositions 10.2 and 10.3 of [Z. Lin and Y. Wang, *Binding Energy and Radial Stability in the Einstein–Vlasov System*, arXiv:2612.26846v1](https://arxiv.org/abs/2612.26846v1). The corresponding question is Conjecture 8.3 in that version.

## 1. Setting and claim

Set the particle rest mass and $G,c$ to one. Write $E=e^\mu\sqrt{1+|\xi|^2}$, $y=\log E_0-\mu$, $\kappa=y(0)$ and use the static isotropic law

$$
f=A_0[\exp(a(1-E/E_0))-1]_+,\qquad A_0,a>0.
$$

With $\epsilon=\sqrt{1+|\xi|^2}$, the densities $\rho,p_{\rm phys},n$ are the integrals of $f$ against $\epsilon,|\xi|^2/(3\epsilon),1$ in the local momentum measure. The mass, potential and particle number satisfy

$$
m'=4\pi r^2\rho,\qquad
y'=-\frac{m+4\pi r^3p_{\rm phys}}{r^2(1-2m/r)},\qquad
N'=\frac{4\pi r^2 n}{\sqrt{1-2m/r}}.
$$

Use $M,N$ for the surface values. Scaling $r,m,N(r)$ by $\sqrt{A_0}$ reduces the equations to unit amplitude and leaves $b=1-M/N$ invariant. The remaining number parameter is $\sqrt{A_0}N_*$. The argument below accepts every positive value.

**Claim.** The germ with $N=N_*$ and $a\to0$ as $\kappa\downarrow0$ continues as a regular graph with $N_a<0$ through its first strict binding maximum and for some interval to the right. Its peak depth is less than $\log(64/39)$.

## 2. A finite region and two signs

Following the coordinates of equation (10.47) in Lin and Wang, put $d=1-e^{-\kappa}$ and $u=ad$. Define the trapezoid and its exit edges by

$$
0\le d\le 25/64,\qquad 0\le u\le U(d)=63/8-4d,\qquad
\Gamma=\{d=25/64\}\cup\{u=U(d)\}
$$

where the edges are restricted to this trapezoid. Section 4 yields positive surface factors

$$
M=c_0 d^{3/4}u^{-1/2} e^\ell,\quad N=MQ,\quad Q=1+dC,\quad c_0=(16\pi^2\sqrt2 A_0)^{-1/2}.
$$

Only the normalized quantities are evaluated on the axes. The following matrix is obtained by applying $d\partial_d,u\partial_u$ to $M,N-M$ and dividing the rows by $M,dM$, respectively.

$$
\begin{pmatrix}p&r_1\\q&s\end{pmatrix}
=\begin{pmatrix}
3/4+d\ell_d&-1/2+u\ell_u\\
C(p+1)+dC_d&Cr_1+uC_u
\end{pmatrix}.
$$

Define

$$
D=-\frac{r_1+ds}{Q}=-\frac{aN_a}{N},
\qquad
J=ps-r_1q=\frac{u}{M^2}(M_dN_u-M_uN_d).
$$

The Jacobian of $(d,u)$ with respect to $(\kappa,a)$ is $(1-d)d$. Implicit differentiation at fixed number gives

$$
\frac{d\widehat b}{d\kappa}
=-\frac{M_\kappa N_a-M_a N_\kappa}{N_* N_a}
=\frac{(1-d)J}{DQ^2}.
$$

**Computer-assisted lemma.** $D>0.30$ on the entire trapezoid and $J<-0.01$ on $\Gamma$. The code tests strict inequalities over closed rectangles. The [recorded bounds](audit/records/sse.log) summarize the check detailed below.

## 3. Deduction of the claim

Fix $A_0,N_*>0$. By the regular normalized surface factors, $N(d,U(d))$ tends to zero at the left endpoint. Let $d_e$ be its first positive encounter with $N_*$, or $25/64$ if no encounter occurs. Before $d_e$ the edge value is smaller than $N_*$. At $d_e$ it is at most $N_*$. For each such positive $d$, $N(d,u)$ diverges as $u\downarrow0$ and decreases strictly with $u$ by the bound on $D$. Hence there is exactly one root in $0<u\le U(d)$. At $d_e$ the root lies on $\Gamma$. No monotonicity along the sloping edge is needed.

The identity $u=c_0^2d^{3/2}e^{2\ell}Q^2/N_*^2$ gives $a=u/d\to0$. This identifies the curve with the weak-field germ of Proposition 10.2, which has positive initial binding slope. Proposition 10.3 supplies regular compact stars, a transverse surface, asymptotic normalization and real analytic observables at positive parameters. Since $N_a<0$, the implicit function theorem gives an analytic graph on the positive interval and local continuation past its endpoint.

The terminal binding slope is strictly negative by the edge bound. The infimum of depths at which the slope is negative is interior. The slope is analytic and initially positive, so its zeros are isolated there. It is positive immediately to the left and negative immediately to the right of that infimum. Earlier stationary points cannot be strict maxima. This proves the claimed strict first peak, with room to its right. The argument makes no nondegeneracy assumption.

## 4. Regular equations used by the checker

Let $w=1-t$, $z=1-e^{-y}=dw^2$, $h=1-z$. The radial variable $t$ runs from zero to one. In the momentum integral use $\epsilon=1+z\sigma/h$ with $0\le\sigma\le1$. Put

$$
B=1-z(1-\sigma),\qquad
W=\sqrt{\sigma}(1-\sigma)\sqrt{1-z(1-\sigma/2)}
\frac{\exp[uw^2(1-\sigma)]-1}{uw^2(1-\sigma)} .
$$

The quotient takes its continuous value at zero. Write

$$
(R,P,G)=\int_0^1 W\left(w^5 B^2,\frac{w^7\sigma(2h+z\sigma)}3,w^7\sigma B\right)d\sigma .
$$

Directly from $d^3\xi=4\pi\epsilon\sqrt{\epsilon^2-1}\,d\epsilon$, the three densities are $4\pi\sqrt2 A_0 a d^{5/2}h^{-4}$ times $(R,dP,R-dG)$. The audit keeps the factor $h^{-4}$ outside the integrals. Set

$$
r=c_0 d^{-3/4}a^{-1/2}\sqrt{tX},\quad v=\frac{m}{rd}=tXY,\quad N(r)-m=rd^2tXZ .
$$

At the surface $\ell=(3/2)\log X+\log Y$ and $C=Z/Y$. Define $H=\sqrt{1-2dv}$, $I_*=2v/[H(1+H)]$, $g=2wH^2$, $E_1=Xh(h^4Y+dP)$ and $S=R-dG$. With a dot denoting $t\partial_t$, the exact solution makes all four residuals vanish:

$$
\begin{aligned}
e_X&=h(h^4Y+dP)(\dot X+X)-2gh^4,\\
e_Y&=E_1\dot Y-g(R-3h^4Y),\\
e_Z&=E_1\dot Z-g(SI-G-3h^4Z),\\
e_I&=H^2 I(2+dI)-2v=(I-I_*)[H^2(1+dI)+H].
\end{aligned}
$$

For an arbitrary trial polynomial $I$, add $|gS e_I|/|H^2(1+dI)+H|$ to the bound on $|e_Z|$. The denominator is checked away from zero. The exact centre data are $Y_0=R_0/(3h_0^4)$, $Z_0=-G_0/(3h_0^4)$ and $X_0=12h_0^4/[h_0(R_0+3dP_0)]$.

## 5. How to audit the finite computation

The [checker](audit/verify.cpp) reads trial coefficients and step lengths from separate files. Its error bounds do not rely on accuracy of the trial construction. The following steps give the proof obligations. The [audit report](audit/King_audit.pdf) contains the comparison matrix and further details in Chinese.

1. **Matter functions.** [Exact rational tables](audit/tables.py) use the binomial expansion in $\sigma$ and half-integer beta integrals. They keep degrees 52 and 50 in $z,uw^2$ respectively. On $|d|\le13/32,\ |u|\le33/4$, the script proves a joint tail below $10^{-16}$ before the extra powers of $w$. This follows by bounding the absolute coefficient sums of the square root and polynomial factors by 2 and 4, then summing the factorial tail. The script checks conversion to binary64 against exact fractions.
2. **Polynomial enclosures.** Parameter disks have radii $9/16$ of the full real box widths. Local radial time runs over $[0,1]$. Truncation at total degree 16 uses absolute coefficient sums for discarded products and a left-end derivative bound for the radial remainder of each power of $w$. Each retained coefficient is rounded outward. The distance between its lower and upper bounds goes into the remainder. Trial derivatives act only on exact binary trial coefficients.
3. **Centre.** In $\tau=\log t$, use $(A,L,C)=(\log X,\log Y,Z/Y)$. The centre linearization is triangular with diagonal $-1,-3/2,-3/2$. Its positive-time exponential is integrable. Subtracting the linear part leaves a remainder of order $O(e^\tau+|b|^2)$ for deviation $b$, with derivative $O(e^\tau+|b|)$. Integration from $-\infty$ gives a contraction on a small ball sufficiently far to the left. Iteration gives holomorphic dependence on the disk parameters. The checker bounds the initial deviation from the exact centre and controls the first interval by a constant supersolution.
4. **Continuation and seams.** Write $F=gh^4/E_1$, $K=R/(h^4Y)$, $U=(SI_*-G)/(h^4Y)-KC$. The logarithmic vector field is $(2F-1,(K-3)F,FU)$. At the first step starting at $t\ge1/8$, replace $L$ by $A+L$. In each of 16 slices per step the checker encloses the Jacobian throughout the error tube of radius $2^{-14}$. Take real-part upper bounds on its diagonal and modulus bounds off the diagonal, giving a comparison matrix $B_1$. In the first chart the defect bounds are $|e_X/E_1|$, $|e_Y/(E_1Y)|$ and $(|e_Z|_{\rm corrected}+|Ce_Y|)/|E_1Y|$. In the second chart add the first defect bound to the second. Thus $tD^+e\le B_1e+r$ for componentwise error moduli and defect vector $r$. For the affine supersolution $v=x+(t-t_0)s/\delta$ it suffices to test $t s/\delta\ge B_1v+r$ at both ends. Staying strictly inside the assumed tube closes the continuation argument. At each seam the checker directly bounds the jump between polynomials.
5. **Surface derivatives.** The real box lies within normalized radius $8/9$. Cauchy's estimate permits ten times the uniform function error divided by the corresponding parameter radius for each derivative. At the surface $\ell=A/2+(A+L)$. The checker combines these enclosures with derivatives of the trial polynomials and tests the determinants in Section 2.
6. **Coverage.** The $20\times24$ grid has spacings $5/256,21/64$. A rectangle with indices $i,j$ is omitted only if $20i+84j>2016$. The remaining 444 rectangles are subdivided by alternating bisection as needed. A boundary test applies to every retained rectangle meeting either exit edge. Step lengths are positive multiples of $2^{-16}$ and must sum to one. Failure to certify within the limits aborts the check.

## 6. Scope and limitations

The directed bounds rely on IEEE 754 binary64 arithmetic on x86-64 with subnormals enabled and the prescribed build flags. SSE2 and AVX-512F runs share the same mathematical verifier. The [direct radial diagnostic](audit/radial.py) is supplementary and contributes no interval bound.

At $(d,u)=(3/8,31/4)$, the auxiliary test gives $-0.567526<D<-0.567521$. This point lies outside the trapezoid. It disproves global negativity of $N_a$ on the whole King sheet and leaves the first-peak statement intact. No claim about the onset of instability follows solely from the location of a binding maximum.
