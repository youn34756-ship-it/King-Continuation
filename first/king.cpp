// Computer-assisted continuation for the isotropic King law.
// Build: g++ -O3 -std=c++17 -march=native -ffp-contract=off -fopenmp king.cpp -o king
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <cstdlib>
#include <cfenv>
#include <cassert>
#include <limits>
using namespace std;
#ifndef ORDER
#define ORDER 17
#endif
constexpr int n=ORDER, m=n+1, sz=m*(m+1)/2, tot=sz*(m+2)/3;
static_assert(n>=12 && n<=20 && numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);

int idx(int t,int p=0,int q=0){int k=m-t;return tot-k*(k+1)*(k+2)/6+p*k-p*(p-1)/2+q;}
struct Poly{
 double c[tot]={},e=0;
 double &at(int t,int p=0,int q=0){return c[idx(t,p,q)];}
 double val(int t,int p=0,int q=0)const{return c[idx(t,p,q)];}
 double norm()const{double r=0; for(double x:c)r+=abs(x);return (r+e)*1.000000000001+1e-270;}
 Poly(double a=0){c[0]=a;}
};
#define LOOP for(int i=0;i<=n;i++)for(int j=0;j<=n-i;j++)for(int k=0;k<=n-i-j;k++)
Poly operator+(const Poly&a,const Poly&b){
 Poly z;for(int i=0;i<tot;i++)z.c[i]=a.c[i]+b.c[i];
 z.e=(a.e+b.e+2e-16*z.norm())*1.000000000001+1e-270;return z;
}
Poly operator-(const Poly&a,const Poly&b){
 Poly z;for(int i=0;i<tot;i++)z.c[i]=a.c[i]-b.c[i];
 z.e=(a.e+b.e+2e-16*z.norm())*1.000000000001+1e-270;return z;
}
Poly operator*(double a,const Poly&b){
 Poly z;for(int i=0;i<tot;i++)z.c[i]=a*b.c[i];
 z.e=(abs(a)*b.e+2e-16*z.norm())*1.000000000001+1e-270;return z;
}
inline void addrow(double * __restrict__ z,const double * __restrict__ x,double a,int len){
 #pragma omp simd
 for(int j=0;j<len;j++)z[j]+=a*x[j];
}
void mulrow(Poly &z,const Poly &a,const Poly &b,int t){
 for(int l=0;l<=t;l++)for(int p=0;p<=n-t;p++)for(int q=0;q<=n-t-p;q++){
 double v=a.val(l,p,q); if(v==0)continue;
 for(int h=0;h<=n-t-p-q;h++)addrow(&z.at(t,h+p,q),&b.c[idx(t-l,h)],v,m-t-p-q-h);
 }}
double tail(const Poly&a,const Poly&b,int limit=n){
 double u[m]={},v[m]={};
 LOOP {u[i+j+k]+=abs(a.val(i,j,k));v[i+j+k]+=abs(b.val(i,j,k));}
 double sum=0,r=0;for(int i=0;i<=n;i++){if(i==0){for(int j=limit+1;j<=n;j++)sum+=v[j];}else sum+=v[limit+1-i]; r+=sum*u[i];}
 return r;
}
Poly operator*(const Poly&a,const Poly&b){
 Poly z;for(int t=0;t<=n;t++)mulrow(z,a,b,t);
 // At most 7*8*8=448 contributions per output coefficient for order <=20.
 z.e=(tail(a,b)+a.norm()*b.e+b.norm()*a.e+1.2e-13*a.norm()*b.norm())*1.00000000001+1e-260;return z;
}
// h^-4 weighted moments, global expansion in z=d*w^2 and U=u*w^2.
constexpr int K=64, J=58, L=2*(K+J)+7;
#include "moments.h"
struct Matter{
 double a[3][sz][L+1]={},err[3]={};
 Matter(double d,double u,double dr,double ur){
 // Real inputs are dyadic, disks may extend below zero.
 assert(d>=0 && u>=0 && d+dr<=.421 && u+ur<=8.25);
 double D[K+1][m]={},U[J+1][m]={};
 D[0][0]=U[0][0]=1;
 for(int i=1;i<=K;i++)for(int p=0;p<=min(n,i);p++)
 D[i][p]=D[i-1][p]*d+(p?D[i-1][p-1]*dr:0);
 for(int i=1;i<=J;i++)for(int p=0;p<=min(n,i);p++)
 U[i][p]=U[i-1][p]*u+(p?U[i-1][p-1]*ur:0);
 // Translate into normalized parameter coordinates on enlarged disks.
 for(int i=0;i<=K;i++)for(int j=0;j<=J;j++)for(int k=0;k<3;k++){
 int l=2*(i+j)+(k?7:5);
 for(int p=0;p<=min(n,i);p++)for(int q=0;q<=min(n-p,j);q++)
 a[k][idx(0,p,q)][l]+=double(co[k][i][j])*D[i][p]*U[j][q];
 }
 // sum positive majorants over p+q>n
 double dd[K+1][K+1]={},uu[J+1][J+1]={};dd[0][0]=uu[0][0]=1;
 for(int i=1;i<=K;i++)for(int p=0;p<=i;p++)dd[i][p]=dd[i-1][p]*d+(p?dd[i-1][p-1]*dr:0);
 for(int i=1;i<=J;i++)for(int p=0;p<=i;p++)uu[i][p]=uu[i-1][p]*u+(p?uu[i-1][p-1]*ur:0);
 for(int j=0;j<=J;j++)for(int q=j-1;q>=0;q--)uu[j][q]+=uu[j][q+1];
 for(int i=0;i<=K;i++)for(int j=0;j<=J;j++)for(int p=0;p<=i;p++){
 int q=max(0,n+1-p); if(q>j)continue;
 for(int k=0;k<3;k++)err[k]+=abs(double(co[k][i][j]))*dd[i][p]*uu[j][q];}
 }
 void eval(double w,double h,Poly &r,Poly &p,Poly &g)const{
 // Taylor in w-h*s; integral remainder uses derivatives at w, not w+h
 Poly *b[]={&r,&p,&g};double pw[L+1],hs[m+1];pw[0]=hs[0]=1;
 for(int i=1;i<=L;i++)pw[i]=pw[i-1]*w;
 for(int i=1;i<=m;i++)hs[i]=-h*hs[i-1];
 double T[m+1][L+1]={};
 for(int i=0;i<=m;i++)for(int l=i;l<=L;l++)T[i][l]=double(bc[l][i])*pw[l-i]*hs[i];
 for(int k=0;k<3;k++){
 Poly &v=*b[k];double err0=0;
 for(int j=0;j<=n;j++)for(int z=0;z<=n-j;z++){
 auto y=a[k][idx(0,j,z)];
 for(int i=0;i<=m-j-z;i++){
 double s=0,ab=0;
 for(int l=max(i,2*(j+z)+(k?7:5));l<=L;l++){
 double u=y[l]*T[i][l];s+=u;ab+=abs(u);}
 if(i+j+z<=n){v.at(i,j,z)=s;err0+=ab*4e-13;}else err0+=ab;
 }}
 v.e=(err0+(err[k]+3e-14)*pw[k?7:5])*1.000000001+1e-250;
 }}
};
// Construct a trial polynomial. No accuracy of this routine assumed.
void divrow(Poly&x,int i,const Poly&b,double mult=1,double add=0){
 for(int j=0;j<=n-i;j++)for(int k=0;k<=n-i-j;k++){
 double a=x.at(i,j,k);
 for(int p=0;p<=j;p++)for(int q=0;q<=k;q++)if(p+q)a-=mult*b.val(0,p,q)*x.at(i,j-p,k-q);
 x.at(i,j,k)=a/(mult*b.val(0)+add);}
}
void construct(double start,double step,Poly&X,Poly&Y,Poly&Z,Poly&I,const Poly&rho,const Poly&P,const Poly&G,const Poly&d,const Poly&t,const Poly&w,const Poly&h){
 Poly D,E,g,v,xy,di,I2,vi,b2,b3,dx,dy,dz,A=d*P,B=rho-d*G;
 double a=start/step;
 for(int i=0;i<=n;i++){
 if(i>0){
 if(!start)mulrow(xy,X,Y,i-1);else mulrow(xy,X,Y,i);
 for(int j=0;j<=n-i;j++)for(int k=0;k<=n-i-j;k++)v.at(i,j,k)=start*xy.at(i,j,k)+step*xy.at(i-1,j,k);
 }else{mulrow(xy,X,Y,0);for(int k=0;k<sz;k++)v.c[k]=start*xy.c[k];}
 // I solves I=v+2vdI+vd^2 I^2-d I^2/2
 if(i==0){
 for(int j=0;j<=n;j++)for(int k=0;k<=n-j;k++){
 double q=0;
 for(int s=0;s<=j;s++)for(int l=0;l<=k;l++)q+=d.val(0,s,l)*v.val(0,j-s,k-l);
 di.at(0,j,k)=q;}
 Poly H;
 for(int j=0;j<=n;j++)for(int k=0;k<=n-j;k++){
 double s=0;
 for(int a1=0;a1<=j;a1++)for(int b=0;b<=k;b++)if((a1+b)&&(a1+b<j+k))s+=H.at(0,a1,b)*H.at(0,j-a1,k-b);
 H.at(0,j,k)=j+k?(-2*di.at(0,j,k)-s)/(2*H.c[0]):sqrt(1-2*di.c[0]);}
 Poly hh=H+(1-2*di);
 for(int k=0;k<sz;k++)I.c[k]=2*v.c[k];divrow(I,0,hh);
 }else mulrow(di,d,v,i);

 // g=2w(1-2dv)
 for(int j=0;j<=n-i;j++)for(int k=0;k<=n-i-j;k++){
 double f=(i+j+k==0)-2*di.at(i,j,k);
 g.at(i,j,k)=2*(w.c[0]*f+(i?w.val(1)*((i==1&&j+k==0)-2*di.at(i-1,j,k)):0));}
 if(i>0){
 // I + d I^2/2 = v (1+dI)^2. Jacobian at s=0 equals H0.
 Poly tmp;mulrow(tmp,I,I,i);for(int h1=idx(i);h1<idx(i+1);h1++)I2.c[h1]=tmp.c[h1];
 Poly c;mulrow(c,d,I2,i);
 for(int l=idx(i);l<idx(i+1);l++)vi.c[l]=2*I.c[l]+c.c[l];
 Poly product;mulrow(product,di,vi,i);
 for(int l=idx(i);l<idx(i+1);l++)I.c[l]=v.c[l]+product.c[l]-0.5*c.c[l];
 // use constant row of H (calculated from di)
 Poly H;
 for(int j=0;j<=n-i;j++)for(int k=0;k<=n-i-j;k++){
 double s=0;for(int a1=0;a1<=j;a1++)for(int b=0;b<=k;b++)if((a1+b)&&(a1+b<j+k))s+=H.at(0,a1,b)*H.at(0,j-a1,k-b);
 H.at(0,j,k)=j+k?(-2*di.at(0,j,k)-s)/(2*H.c[0]):sqrt(1-2*di.c[0]);}
 divrow(I,i,H);
 }
 for(int l=idx(i);l<idx(i+1);l++)I2.c[l]=vi.c[l]=0;
 mulrow(I2,I,I,i);mulrow(vi,d,I2,i);for(int l=idx(i);l<idx(i+1);l++)vi.c[l]+=2*I.c[l];
 mulrow(b3,B,I,i);
 for(int l=idx(i);l<idx(i+1);l++){b3.c[l]-=G.c[l]+3*Z.c[l]; b2.c[l]=rho.c[l]-3*Y.c[l];}
 if(!start){
 Poly ry,rz;mulrow(ry,g,b2,i);mulrow(rz,g,b3,i);
 Poly ty,tz;mulrow(ty,E,dy,i);mulrow(tz,E,dz,i);
 for(int l=idx(i);l<idx(i+1);l++){Y.c[l]=ry.c[l]-ty.c[l];Z.c[l]=rz.c[l]-tz.c[l];}
 divrow(Y,i,E,i,6);divrow(Z,i,E,i,6);
 for(int l=idx(i);l<idx(i+1);l++){
 b2.c[l]-=3*Y.c[l];b3.c[l]-=3*Z.c[l];dy.c[l]=i*Y.c[l];dz.c[l]=i*Z.c[l];}
 }
 for(int l=idx(i);l<idx(i+1);l++)A.c[l]+=Y.c[l];mulrow(D,h,A,i);
 if(!start){
 Poly q;mulrow(q,D,dx,i);for(int l=idx(i);l<idx(i+1);l++)X.c[l]=2*g.c[l]-q.c[l];
 divrow(X,i,D,i+1);for(int l=idx(i);l<idx(i+1);l++)dx.c[l]=(i+1)*X.c[l];
 }
 mulrow(E,X,D,i);
 if(!start||i==n)continue;
 Poly ry,rz;mulrow(ry,g,b2,i);mulrow(rz,g,b3,i);
 Poly ty,tz,tx;mulrow(ty,E,dy,i);mulrow(tz,E,dz,i);mulrow(tx,D,dx,i);
 for(int l=idx(i);l<idx(i+1);l++){dx.c[l]=2*g.c[l]-tx.c[l];dy.c[l]=ry.c[l]-ty.c[l];dz.c[l]=rz.c[l]-tz.c[l];}
 divrow(dx,i,D);divrow(dy,i,E);divrow(dz,i,E);
 for(int j=0;j<n-i;j++)for(int k=0;k<n-i-j;k++){
 X.at(i+1,j,k)=(dx.at(i,j,k)-(i+1)*X.at(i,j,k))/(a*(i+1));
 Y.at(i+1,j,k)=(dy.at(i,j,k)-i*Y.at(i,j,k))/(a*(i+1));
 Z.at(i+1,j,k)=(dz.at(i,j,k)-i*Z.at(i,j,k))/(a*(i+1));}
 }
}
struct Ball{
 double x,r;
 Ball(double a=0,double b=0):x(a),r(b){}
 double hi()const{return (abs(x)+r)*1.000000000001+1e-260;}
 double lo()const{return (x-r)*.999999999999-1e-260;}
};
Ball operator+(Ball a,Ball b){double y=a.x+b.x;return {y,1.000000000001*(a.r+b.r+2e-16*abs(y))+1e-260};}
Ball operator-(Ball a,Ball b){return a+Ball(-b.x,b.r);}
Ball operator*(Ball a,Ball b){double y=a.x*b.x;return {y,1.000000000001*(a.hi()*b.r+abs(b.x)*a.r+2e-16*abs(y))+1e-260};}
Ball inv(Ball b){if(!(b.lo()>0))throw 1;double x=1/b.x;return {x,1.000000000001*(x*b.r/b.lo()+2e-16*x)+1e-260};}
Ball operator/(Ball a,Ball b){return a*inv(b);}
Ball root(Ball b){if(!(b.lo()>0))throw 2;double x=sqrt(b.x);return {x,1.000000000001*(b.r/(x+sqrt(b.lo()))+2e-16*x)+1e-260};}
Ball range(const Poly&v,double mid,double rad){
 // Horner on the constant parameter term; l1 on parameter variation.
 double z=0;Ball b;
 for(int i=n;i>=0;i--){
 double r=0;for(int l=idx(i)+1;l<idx(i+1);l++)r+=abs(v.c[l]);
 z=z*(mid+rad)+r;
 b=b*Ball(mid,rad)+v.val(i);}
 return b+Ball(0,(v.e+z)*1.000000000001+1e-250);
}
struct Err{double a=0,b=0,c=0;};

void propagate(Err&z,Ball J[3][3],double *r,double dt){
 double A[3][3];double x[]={z.a,z.b,z.c},f[3],s[3]={};
 for(int i=0;i<3;i++){
 double e=r[i],u=r[i];
 for(int j=0;j<3;j++){
 Ball v=J[i][j];double a=i==j?v.x+v.r:v.hi();
 a+=v.hi()*1e-12+1e-250; A[i][j]=a;e+=x[j]*a;u+=x[j]*abs(a);}
 f[i]=max(0.,e+1e-12*u+1e-250);if(!isfinite(e+u))throw 3;
 }
 bool zero=dt<0;
 for(int count=0;count<120;count++){
 bool ok=true;
 for(int i=0;i<3;i++){
 double a=f[i];
 for(int j=0;j<3;j++)if(i!=j)a+=A[i][j]*s[j];
 if(zero&&!(A[i][i]<0))throw 4;
 double v=zero?a/(-A[i][i]):dt*(a+max(0.,A[i][i])*s[i]);
 if(!(v*1.000000001+1e-240<=s[i])){s[i]=v*1.03+1e-220;ok=false;}
 if(!(s[i]<1e-4))throw 5;
 }
 if(ok){z={(x[0]+s[0])*1.000000001,(x[1]+s[1])*1.000000001,(x[2]+s[2])*1.000000001};return;}
 }
 throw 6;
}
Poly deriv(const Poly&a,double t0,double h){
 Poly z;double r=0;
 LOOP {double x=i*a.val(i,j,k),y=i+j+k<n?(t0/h)*(i+1)*a.val(i+1,j,k):0;
 z.at(i,j,k)=x+y;r+=abs(x)+abs(y);}
 z.e=1e-15*r+1e-250;return z;
}
void endpoint(Poly&X,double &r){
 Poly x;
 for(int j=0;j<=n;j++)for(int k=0;k<=n-j;k++){
 double s=0;for(int i=n-j-k;i>=0;i--)s+=X.val(i,j,k);
 x.at(0,j,k)=s;}
 r=X.norm()*4e-15+1e-235;X=x;
}
void checkstep(Err&err,Poly&X,Poly&Y,Poly&Z,const Matter&mat,const Poly&d,double t0,double step,bool ab){
 Poly t(t0);t.at(1)=step;
 Poly w=1-t,h=1-d*(w*w),rho,P,G,I;
 mat.eval(1-t0,step,rho,P,G);
 construct(t0,step,X,Y,Z,I,rho,P,G,d,t,w,h);
 Poly D=h*(Y+d*P),E=X*D,v=t*(X*Y),g=(2*w)*(1-2*(d*v)),R=rho-d*G;
 Poly e1=D*(deriv(X,t0,step)+X)-2*g;
 Poly e2=E*deriv(Y,t0,step)-g*(rho-3*Y);
 Poly e3=E*deriv(Z,t0,step)-g*(R*I-G-3*Z);
 Poly f=1+d*I,ei=I*(1+f)-2*(v*(f*f));
 if(!t0){
 auto B0=[&](const Poly&p){return range(p,0,0);};
 if(!(B0(E).lo()>1 && B0(Y).lo()>0 && B0(X).lo()>0 && B0(h).lo()>0 &&
 (B0(rho-3*Y)/(3*B0(Y))).hi()<1e-7 &&
 (B0(h*(rho+3*(d*P))*X-12)).hi()<1e-7 &&
 ((B0(G+3*Z)+B0(Z)/B0(Y)*B0(rho-3*Y))/B0(rho)).hi()<1e-7))throw 13;
 }
 double a=e1.norm(),b=e2.norm(),c=e3.norm(),l=ei.norm();
 Ball db(d.c[0],d.val(0,1));
 const int sub=8;
 for(int k=0;k<sub;k++){
 double mid=(k+.5)/sub,rad=.5/sub;
 auto B=[&](const Poly&p){return range(p,mid,rad);};
 Ball x=B(X),y=B(Y),z=B(Z),mn=B(v),m0=B(E),i=B(I),H=root(1-2*db*mn);
 if(!(m0.lo()>0&&x.lo()>0&&y.lo()>0))throw 7;
 Ball den=(1-2*db*mn)*(1+db*i)+H;
 if(!(den.lo()>0))throw 8;
 double ea=a/m0.lo(),el=b/m0.lo()/y.lo();
 double ec=(c+B(g).hi()*B(R).hi()*l/den.lo()+b*(z/y).hi())/m0.lo()/y.lo();
 double res[]={ea*1.00000001,(el+(ab?ea:0))*1.00000001,ec*1.00000001};
 // Enclose the segment of logarithmic errors
 Ball Y0=y*Ball(1,.000201),v0=mn*Ball(1,.000201),C=z/y+Ball(0,.0001);
 Ball H2=1-2*db*v0,hs=root(H2),eta=inv(H2),ii=2*v0/(hs*(1+hs));
 Ball q=Y0/(Y0+B(d*P)),p=B(d*P)/(Y0+B(d*P));
 auto ratio=[&](const Poly&a,const Poly&b){double v=B(a).x/B(b).x;return v+B(a-v*b)/B(b);};
 Ball F=ratio(g,E)*(1-2*db*mn*Ball(0,.000201)/(1-2*db*mn))*Ball(1,.000101)*(1-y*Ball(0,.000201)/(Y0+B(d*P)));
 Ball K0=ratio(rho,Y)*Ball(1,.000201),U=(B(R)*ii-B(G))/Y0-K0*C,V=B(R)/Y0*v0*eta/hs;
 Ball J[3][3];
 if(!ab){
 J[0][0]=-2*F*eta;J[0][1]=-2*F*(eta-p);
 J[1][0]=F*(3-K0)*eta;J[1][1]=F*((3-K0)*(eta-p)-K0);
 J[2][0]=F*(V-eta*U);J[2][1]=F*(V-(eta+q)*U);
 }else{
 J[0][0]=-2*F*p;J[0][1]=-2*F*(eta-p);
 J[1][0]=F*(K0*q+p);J[1][1]=F*((1-K0)*(eta-p)-K0);
 J[2][0]=F*q*U;J[2][1]=F*(V-(eta+q)*U);
 }
 J[2][2]=Ball(0)-F*K0;
 double left=t0+step*k/sub;
 double dt=left==0?-1:step/sub/left*1.000000001;
 propagate(err,J,res,dt);
 if(!(max({err.a,err.b,err.c})<.000099))throw 9;
 }
 double rx,ry,rz;endpoint(X,rx);endpoint(Y,ry);endpoint(Z,rz);
 Ball x=range(X,0,0),y=range(Y,0,0),z=range(Z,0,0);
 if(!(x.lo()>2*rx&&y.lo()>2*ry))throw 10;
 err.a=(err.a+3*rx/x.lo())*1.000000001;err.b=(err.b+3*ry/y.lo()+(ab?3*rx/x.lo():0))*1.000000001;
 err.c=(err.c+3*(rz+ry*(z/y).hi())/y.lo())*1.000000001;
 if(!(max({err.a,err.b,err.c})<.000099))throw 14;
}
struct Jet {Ball v,d,u;};
Jet evaljet(const Poly &X,Ball p,Ball q,double dr,double ur){
 Jet a;
 for(int i=n;i>=0;i--){
 Ball b,c;
 for(int j=n-i;j>=0;j--){c=c*q+b;b=b*q+X.val(0,i,j);}
 a.d=a.d*p+a.v;a.u=a.u*p+c;a.v=a.v*p+b;
 }a.d=a.d/dr;a.u=a.u/ur;return a;
}
struct Result{double D=100,negJ=100,maxerr=0;int leaves=0;};
constexpr double edge=25./64, top=7.875;
void verify(const Poly&X,const Poly&Y,const Poly&Z,Err err,double dc,double uc,double dr,double ur,
 double left,double low,double dx,double du,int depth,Result&out){
 if(low+4*left>top)return;
 bool side=left+dx==edge || (low+du+4*(left+dx)>=top);
 Ball d(left+dx/2,dx/2),u(low+du/2,du/2);
 Ball p=(d-dc)/dr,q=(u-uc)/ur;
 if(!(p.hi()<.9&&q.hi()<.9))throw 11;
 Jet x=evaljet(X,p,q,dr,ur),y=evaljet(Y,p,q,dr,ur),z=evaljet(Z,p,q,dr,ur);
 Ball C=z.v/y.v,cd=(z.d-C*y.d)/y.v+Ball(0,11*err.c/dr),cu=(z.u-C*y.u)/y.v+Ball(0,11*err.c/ur);
 C=C+Ball(0,err.c);
 Ball ld=1.5*x.d/x.v+y.d/y.v+Ball(0,11*(.5*err.a+err.b)/dr);
 Ball lu=1.5*x.u/x.v+y.u/y.v+Ball(0,11*(.5*err.a+err.b)/ur);
 Ball D=.5-u*(lu+d*cu/(1+d*C));
 Ball J=(C+d*cd)*(.5-u*lu)+u*cu*(.75+d*ld);
 double neg=(Ball(0)-J).lo();
 if(D.lo()>.25&&(!side||neg>.006)){
 out.D=min(out.D,D.lo());if(side)out.negJ=min(out.negJ,neg);out.leaves++;return;}
 if(depth>=13)throw 12;
 for(int i=0;i<2;i++)for(int j=0;j<2;j++)
 verify(X,Y,Z,err,dc,uc,dr,ur,left+i*dx/2,low+j*du/2,dx/2,du/2,depth+1,out);
}
Result solve(double left,double low,double dx,double du,bool outside=false){
 double dc=left+dx/2,uc=low+du/2,dr=.59375*dx,ur=.59375*du;
 Poly X,Y,Z,d(dc);d.at(0,1)=dr;
 Matter mat(dc,uc,dr,ur);Err err;bool ab=false;
 double t=0;
 while(t<1){
 if(!ab&&t>=.0625){ab=true;err.b=(err.a+err.b)*1.000000001;}
 double h=1./16;
 while(h>.125*(t+.02)||h>.125*(1-t+.05)||t+h>1)h/=2;
 checkstep(err,X,Y,Z,mat,d,t,h,ab);t+=h;}
 Result out;out.maxerr=max({err.a,err.b,err.c});
 if(outside){
 Ball p=0,q=0;
 Jet x=evaljet(X,p,q,dr,ur),y=evaljet(Y,p,q,dr,ur),z=evaljet(Z,p,q,dr,ur);
 Ball C=z.v/y.v,cu=(z.u-C*y.u)/y.v+Ball(0,11*err.c/ur);
 C=C+Ball(0,err.c);
 Ball lu=1.5*x.u/x.v+y.u/y.v+Ball(0,11*(.5*err.a+err.b)/ur);
 Ball D=.5-uc*(lu+dc*cu/(1+dc*C));
 if(!((Ball(0)-D).lo()>.1))throw 15;
 printf("External point d=%.9g u=%.9g D in %.12g +/- %.8g\n",dc,uc,D.x,D.r);
 }else verify(X,Y,Z,err,dc,uc,dr,ur,left,low,dx,du,0,out);
 return out;
}
int main(){
 if(fegetround()!=FE_TONEAREST)return 2;
#ifdef RECHECK
 constexpr int nd=32,nu=28;
#else
 constexpr int nd=16,nu=21;
#endif
 try{solve(.375-1./256,7.75-1./16,1./128,1./8,true);}catch(int e){printf("External check failed %d\n",e);return 3;}
 Result cert[nd*nu];int fail=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:fail)
 for(int l=0;l<nd*nu;l++){
 double dx=edge/nd,du=top/nu,left=dx*(l/nu),low=du*(l%nu);
 if(low+4*left>top)continue;
 try{cert[l]=solve(left,low,dx,du);}
 catch(int e){fprintf(stderr,"FAIL %d left %.8g low %.8g code %d\n",l,left,low,e);fail++;}
 }
 if(fail){printf("FAILED %d\n",fail);return 1;}
 Result r;int nb=0;
 for(int l=0;l<nd*nu;l++){
 Result a=cert[l];if(!a.leaves){if((top/nu)*(l%nu)+4*(edge/nd)*(l/nu)<=top)return 4;continue;}
 printf("%03d %d %.12g %.12g %.12g\n",l,a.leaves,a.D,a.negJ,a.maxerr);
 r.D=min(a.D,r.D);r.negJ=min(a.negJ,r.negJ);r.maxerr=max(a.maxerr,r.maxerr);r.leaves+=a.leaves;nb++;}
 printf("PASS cells=%d leaves=%d D_lower=%.12g minus_J_lower=%.12g max_endpoint_error=%.12g\n",nb,r.leaves,r.D,r.negJ,r.maxerr);
 return 0;
}
