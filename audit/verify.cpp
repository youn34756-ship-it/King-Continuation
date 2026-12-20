// Independent checker. No calls to the old integrator or its error routines.
// IEEE binary64 bounds by AVX-512 embedded rounding (including subnormals).
#include <immintrin.h>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <algorithm>
#include <limits>
#include <vector>
#include "exact.h"
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==8);
inline void need(bool ok,int what){if(!ok)throw what;}
#ifndef SSE_ONLY
#define UP (_MM_FROUND_TO_POS_INF|_MM_FROUND_NO_EXC)
#define DOWN (_MM_FROUND_TO_NEG_INF|_MM_FROUND_NO_EXC)
#define OP(name,inst,mode) inline double name(double a,double b){return _mm_cvtsd_f64(inst(_mm_set_sd(a),_mm_set_sd(b),mode));}
OP(add,_mm_add_round_sd,UP)
OP(mul,_mm_mul_round_sd,UP)
OP(divu,_mm_div_round_sd,UP)
OP(low,_mm_add_round_sd,DOWN)
OP(prod,_mm_mul_round_sd,DOWN)
OP(divl,_mm_div_round_sd,DOWN)
double sr(double x,bool up){
 __m128d a=_mm_set_sd(x);
 return _mm_cvtsd_f64(up?_mm_sqrt_round_sd(a,a,UP):_mm_sqrt_round_sd(a,a,DOWN));
}
#else
// SSE2 option: explicit scalar instructions with MXCSR round toward +infinity.
// Lower bounds use sign reversal. No C++ reassociation in these primitives.
inline double add(double x,double y){asm volatile("addsd %1,%0":"+x"(x):"x"(y));return x;}
inline double mul(double x,double y){asm volatile("mulsd %1,%0":"+x"(x):"x"(y));return x;}
inline double divu(double x,double y){asm volatile("divsd %1,%0":"+x"(x):"x"(y));return x;}
inline double low(double x,double y){return -add(-x,-y);}
inline double prod(double x,double y){return -mul(-x,y);}
inline double divl(double x,double y){return -divu(-x,y);}
inline double sr(double x,bool up){
 double z;asm volatile("sqrtsd %1,%0":"=x"(z):"x"(x));
 if(up)return z;
 // x>0; x/z is a lower bound.
 return divl(x,z);
}
#endif
void platform(){
#ifdef SSE_ONLY
 _MM_SET_ROUNDING_MODE(_MM_ROUND_UP);
 need(_MM_GET_ROUNDING_MODE()==_MM_ROUND_UP,100);
#endif
 need((_mm_getcsr() & ((1<<6)|(1<<15)))==0,101);
 need(add(1,0x1p-55)>1 && low(1,0x1p-55)==1 && mul(0x1p-1074,.5)>0 && prod(0x1p-1074,.5)==0,102);
 need(divu(1,3)>divl(1,3)&&sr(2,true)>sr(2,false),103);
}
struct Disk {
 double c,r;
 Disk(double x=0,double y=0):c(x),r(y){need(isfinite(x)&&isfinite(y)&&y>=0,104);}
 double inf()const{return low(c,-r);}
 double sup()const{return add(c,r);}
 double mag()const{return add(abs(c),r);}
};
Disk operator-(Disk a){return {-a.c,a.r};}
Disk operator+(Disk a,Disk b){
 double h=add(a.c,b.c),l=low(a.c,b.c);
 return {h,add(add(a.r,b.r),add(h,-l))};
}
Disk operator-(Disk a,Disk b){return a+(-b);}
Disk operator*(Disk a,Disk b){
 double h=mul(a.c,b.c),l=prod(a.c,b.c);
 return {h,add(add(h,-l),add(mul(abs(a.c),b.r),mul(b.mag(),a.r)))};
}
Disk operator/(Disk a,Disk b){
 need(b.inf()>0,105);
 double h=divu(1,b.c),l=divl(1,b.c);
 return a*Disk(h,add(add(h,-l),divu(mul(h,b.r),b.inf())));
}
Disk sqrtD(Disk a){
 need(a.inf()>0,106);
 double h=sr(a.c,true),l=sr(a.c,false);
 return {h,add(add(h,-l),divu(a.r,low(l,sr(a.inf(),false))))};
}
// File layout i=radial power, j=first parameter, k=second parameter.
// Build index lookup and convolution lists by enumeration, no index formula.
constexpr int N=16,M=969;
int at[17][17][17],deg[M],nparam;
struct Pair{uint16_t i,j;};
vector<Pair> terms[M];
void index_init(){
 int m=0;int tri[M][3];
 for(int i=0;i<=N;i++)for(int j=0;j<=N-i;j++)for(int k=0;k<=N-i-j;k++){
  at[i][j][k]=m;deg[m]=i+j+k;tri[m][0]=i;tri[m][1]=j;tri[m][2]=k;++m;
 }
 need(m==M,107);nparam=at[1][0][0];
 for(int i=0;i<M;i++)for(int j=0;j<M;j++)if(deg[i]+deg[j]<=N){
  auto a=tri[i],b=tri[j];
  terms[at[a[0]+b[0]][a[1]+b[1]][a[2]+b[2]]].push_back({(uint16_t)i,(uint16_t)j});
 }
}
#define TRI for(int i=0;i<=N;i++)for(int j=0;i+j<=N;j++)for(int k=0;i+j+k<=N;k++)
struct TM {
 double a[M]={},err=0;
 TM(double q=0){a[0]=q;}
 double val(int i,int j=0,int k=0)const{return a[at[i][j][k]];}
 void set(int p,double l,double h){
  need(isfinite(l)&&isfinite(h)&&h>=l,108);
  a[p]=h;err=add(err,add(h,-l));
 }
 double size()const{double s=err;for(double x:a)s=add(s,abs(x));return s;}
 Disk eval(double m,double r)const{
  Disk v;
  for(int i=N;i>=0;i--){
   double rad=0;
   for(int j=0;i+j<=N;j++)for(int k=(j?0:1);i+j+k<=N;k++)rad=add(rad,abs(val(i,j,k)));
   v=v*Disk(m,r)+Disk(val(i),rad);
  }
  return v+Disk(0,err);
 }
};
TM operator+(const TM&x,const TM&y){
 TM r;r.err=add(x.err,y.err);
 for(int p=0;p<M;p++)r.set(p,low(x.a[p],y.a[p]),add(x.a[p],y.a[p]));
 return r;
}
TM operator-(const TM&x,const TM&y){
 TM r;r.err=add(x.err,y.err);
 for(int p=0;p<M;p++)r.set(p,low(x.a[p],-y.a[p]),add(x.a[p],-y.a[p]));
 return r;
}
TM operator*(double x,const TM&y){
 TM r;r.err=mul(abs(x),y.err);
 for(int p=0;p<M;p++)r.set(p,prod(x,y.a[p]),mul(x,y.a[p]));
 return r;
}
TM operator*(const TM&x,const TM&y){
 TM r;double s[17]={},t[17]={};
 r.err=add(mul(x.size(),y.err),mul(y.size(),x.err));
 for(int p=0;p<M;p++){
  s[deg[p]]=add(s[deg[p]],abs(x.a[p]));
  t[deg[p]]=add(t[deg[p]],abs(y.a[p]));
 }
 for(int i=1;i<=N;i++)for(int j=N+1-i;j<=N;j++)r.err=add(r.err,mul(s[i],t[j]));
 for(int p=0;p<M;p++){
  double h=0,l=0;
  for(auto ij:terms[p]){
   double u=x.a[ij.i],v=y.a[ij.j];
   h=add(h,mul(u,v));l=low(l,prod(u,v));
  }
  r.set(p,l,h);
 }
 return r;
}
// Multiply by t after taking derivative w.r.t. t. Only for exact trial coefficients.
TM dot(const TM&x,double start,double step){
 TM r;need(x.err==0,109);
 TRI{
  double l=prod(i,x.val(i,j,k)),h=mul(i,x.val(i,j,k));
  if(i+j+k<N){
   double b=x.val(i+1,j,k);
   double f=divl(start,step),g=divu(start,step);
   l=low(l,prod(prod(b>=0?f:g,i+1),b));h=add(h,mul(mul(b>=0?g:f,i+1),b));
  }
  r.set(at[i][j][k],l,h);
 }
 return r;
}
TM end_value(const TM&x){
 TM a;need(x.err==0,110);
 for(int j=0;j<=N;j++)for(int k=0;k+j<=N;k++){
  double h=0,l=0;
  for(int i=0;i+j+k<=N;i++){h=add(h,x.val(i,j,k));l=low(l,x.val(i,j,k));}
  a.set(at[0][j][k],l,h);
 }
 return a;
}

// Keep h^4 outside all three integrals. Use directed endpoints for real
// coefficients. All complex-parameter remainders are uniform absolute bounds.
struct Span{double l=0,h=0;};
Span plusS(Span x,Span y){return {low(x.l,y.l),add(x.h,y.h)};}
Span timesS(Span x,Span pos){
 need(pos.l>=0,111);
 return {prod(x.l,x.l<0?pos.h:pos.l),mul(x.h,x.h<0?pos.l:pos.h)};
}
Span cv(double x){
 double r=mul(abs(x),0x1p-51);
 return {low(x,-r),add(x,r)};
}
void powers(Span (&p)[53][53],double x,double r){
 p[0][0]={1,1};
 for(int i=1;i<=52;i++)for(int j=0;j<=i;j++){
  p[i][j]=timesS(p[i-1][j],{x,x});
  if(j)p[i][j]=plusS(p[i][j],timesS(p[i-1][j-1],{r,r}));
 }
}
constexpr int length=212;
struct Source{
 double a[3][153][length]={},tail[3]={};
 Source(double d,double u,double dr,double ur){
  need(d>=0&&u>=0&&add(d,dr)<=13./32&&add(u,ur)<=8.25&&nparam==153,112);
  Span p[53][53]={},q[53][53]={};
  powers(p,d,dr);powers(q,u,ur);
  double us[51][52]={};
  for(int i=0;i<=50;i++)for(int j=i;j>=0;j--)us[i][j]=add(us[i][j+1],q[i][j].h);
  for(int f=0;f<3;f++){
   tail[f]=0x1p-53;
   for(int i=0;i<=52;i++)for(int j=0;j<=50;j++){
    Span b=cv(raw[i][j][f]);int l=2*(i+j)+(f==0?5:7);
    for(int r=0;r<=i;r++){
     Span term=timesS(b,p[i][r]);
     double bound=mul(max(abs(term.l),abs(term.h)),us[j][max(0,N+1-r)]);
     tail[f]=add(tail[f],bound);
     for(int s=0;s<=j&&s+r<=N;s++){
      double& y=a[f][at[0][r][s]][l];
      Span v=plusS({y,y},timesS(term,q[j][s]));
      y=v.h;tail[f]=add(tail[f],add(v.h,-v.l));
     }
    }
   }
  }
 }
 void evaluate(double w,double step,TM* R)const{
  Span wp[length],hp[18],B[18][length];
  wp[0]=hp[0]={1,1};
  for(int i=1;i<length;i++)wp[i]=timesS(wp[i-1],{w,w});
  for(int i=1;i<=17;i++)hp[i]=timesS(hp[i-1],{step,step});
  for(int i=0;i<=17;i++)for(int l=i;l<length;l++)B[i][l]=timesS(cv(choose[l][i]),timesS(wp[l-i],hp[i]));
  for(int f=0;f<3;f++){
   int b=f?7:5; TM&y=R[f]; y.err=mul(tail[f],wp[b].h);
   for(int j=0;j<=N;j++)for(int k=0;k+j<=N;k++){
    auto v=a[f][at[0][j][k]];
    for(int i=0;i<=N+1-j-k;i++){
     double l0=0,h0=0;
     for(int l=max(b+2*(j+k),i);l<length;l+=1){
      double z=v[l]; if(z==0)continue;
      if(i+j+k>N)h0=add(h0,mul(abs(z),B[i][l].h));
      else{
       l0=low(l0,prod(z,z<0?B[i][l].h:B[i][l].l));
       h0=add(h0,mul(z,z<0?B[i][l].l:B[i][l].h));
      }
     }
     if(i+j+k>N)y.err=add(y.err,h0);
     else if(i&1)y.set(at[i][j][k],-h0,-l0);
     else y.set(at[i][j][k],l0,h0);
    }
   }
  }
 }
};

using Vec=double[3];
struct Tube{
 Vec x={};
 double peak=0;
 bool alt=false;
 void check(){
  for(double y:x){need(y>=0&&y<0x1p-14,113);peak=max(peak,y);}
 }
 void change(){
  x[1]=add(x[0],x[1]);alt=true;check();
 }
 // For e <= v, prove v is a continuous supersolution. Test both
 // endpoints of t*v' >= B*v+defect in physical t. At t=0 use constant v.
 void advance(double t,double step,Disk J[3][3],Vec defect){
  double B[3][3];
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)
   B[i][j]=(i==j?J[i][j].sup():J[i][j].mag());
  Vec s={};
  for(int it=0;it<=200;++it){
   bool ok=true;
   for(int i=0;i<3;i++){
    if(t==0)need(B[i][i]<0,114);
    double needed=0;
    for(int end=(t==0);end<=1;end++){
     double rhs=defect[i];
     for(int j=0;j<3;j++){
      rhs=add(rhs,mul(B[i][j],x[j]));
      if(end&&i!=j)rhs=add(rhs,mul(B[i][j],s[j]));
     }
     // v_i=x_i+s_i for first subinterval, else x_i+lambda*s_i
     double denom=(t==0)?-B[i][i]:low(divl(t,step),end?low(1,-B[i][i]):0);
     need(denom>0&&isfinite(rhs),115);
     needed=max(needed,divu(rhs,denom));
    }
    if(s[i]<=needed){
     ok=false;s[i]=add(mul(needed,1.0625),0x1p-100);
     need(s[i]<0x1p-14,116);
    }
   }
   if(ok){
    for(int i=0;i<3;i++)x[i]=add(x[i],s[i]);
    check();return;
   }
  }
  throw 117;
 }
 void seam(const TM *prev,const TM *now,bool final=false){
  // log(X), log(Y) or log(XY), Z/Y at a radial interface.
  TM jump[3];
  for(int j=0;j<3;j++){
   jump[j]=prev[j];
   for(int k=0;k<nparam;k++){
    double y=final?0:now[j].a[k];
    jump[j].set(k,low(prev[j].a[k],-y),add(prev[j].a[k],-y));
   }
   if(final){for(double &v:jump[j].a)v=0;}
  }
  Disk y=now[1].eval(0,0);
  double rx=jump[0].size(),ry=jump[1].size(),rz=jump[2].size();
  double lx=low(now[0].eval(0,0).inf(),-rx),ly=low(y.inf(),-ry);
  need(lx>0&&ly>0,118);
  x[0]=add(x[0],divu(rx,lx));
  x[1]=add(x[1],divu(ry,ly));
  if(alt)x[1]=add(x[1],divu(rx,lx));
  x[2]=add(x[2],divu(add(rz,mul(ry,(now[2].eval(0,0)/y).mag())),ly));
  check();
 }
};
double logbound(double q){need(q<1,119);return divu(q,low(1,-q));}
void validate(Tube &tube,const Source &source,Disk param,const TM* v,double t0,double step){
 const TM &X=v[0],&Y=v[1],&Z=v[2],&I=v[3];
 TM d(param.c);d.a[at[0][1][0]]=param.r;
 TM t(t0);t.a[at[1][0][0]]=step;
 TM w=1-t,h=1-(w*w)*d,h2=h*h,h4=h2*h2,RPG[3];
 source.evaluate(1-t0,step,RPG);
 auto &R=RPG[0],&P=RPG[1],&G=RPG[2];
 TM dp=d*P,Y4=h4*Y,den=h*(Y4+dp),E=den*X,V=t*(X*Y),K2=1-2*(d*V),g=2*(w*K2);
 TM S=R-d*G, gf=g*h4;
 double erX=(den*(dot(X,t0,step)+X)-2*gf).size();
 double erY=(E*dot(Y,t0,step)+g*(3*Y4-R)).size();
 double erZ=(E*dot(Z,t0,step)+g*(3*(h4*Z)+G-I*S)).size();
 // Equivalent quadratic K2 * (2I + d I^2) - 2V = 0.
 double erI=(K2*(2*I+d*(I*I))-2*V).size();
 if(t0==0){
  auto B=[](const TM&a){return a.eval(0,0);};
  // bounds for log(Xtrial/Xtrue), log(Ytrial/Ytrue), Ctrial-Ctrue
  tube.x[0]=logbound((B(X*(h*(R+3*dp))-12*h4)/B(12*h4)).mag());
  tube.x[1]=logbound((B(3*Y4-R)/B(R)).mag());
  tube.x[2]=(B(Z*R+G*Y)/(B(R)*B(Y))).mag();
  tube.check();
 }
 // Improve division enclosures by subtracting a real multiple before evaluation.
 double f0=gf.a[0]/E.a[0],k0=R.a[0]/Y4.a[0];
 TM fd=gf-f0*E,kd=R-k0*Y4;
 const int slice=16;
 for(int l=0;l<slice;l++){
  auto B=[&](const TM&a){return a.eval((l+.5)/slice,.5/slice);};
  Disk Xb=B(X),Yb=B(Y),Cb=B(Z)/Yb,eb=B(E),Vb=B(V),hb=B(K2);
  need(Xb.inf()>0&&Yb.inf()>0&&eb.inf()>0&&B(h).inf()>0,120);
  Disk iDen=hb*(1+param*B(I))+sqrtD(hb);
  need(iDen.inf()>0,121);
  double ax=divu(erX,eb.inf()),ay=divu(erY,prod(eb.inf(),Yb.inf()));
  double rz=add(erZ,mul(mul(B(g).mag(),B(S).mag()),divu(erI,iDen.inf())));
  double ac=divu(add(rz,mul(Cb.mag(),erY)),prod(eb.inf(),Yb.inf()));
  Vec defect={ax,tube.alt?add(ax,ay):ay,ac};
  // For ||error||_infty < 2^-14: exp(z)-1 <= |z|/(1-|z|).
  Disk a(0,0x1.01p-14),b(0,0x1.01p-13);
  Disk yy=Yb*(1+b),vv=Vb*(1+b),cc=Cb+Disk(0,0x1p-14);
  Disk ym=B(Y4),press=B(dp),sum=ym*(1+b)+press;
  Disk p=press/sum,q=ym*(1+b)/sum;
  Disk hh=1-2*param*vv,H=sqrtD(hh),eta=1/hh,ii=2*vv/H/(1+H);
  Disk F=(f0+B(fd)/eb)*(1+a)*(1-2*param*Vb*b/hb)*(1-ym*b/sum);
  Disk K=(k0+B(kd)/ym)*(1+b);
  Disk U=(B(S)*ii-B(G))/(B(h4)*yy)-K*cc;
  Disk W=B(S)*vv/(B(h4)*yy*hh*H);
  Disk A[3][3];
  if(!tube.alt){
   A[0][0]=-2*eta; A[0][1]=2*(p-eta);
   A[1][0]=(3-K)*eta; A[1][1]=(K-3)*(p-eta)-K;
   A[2][0]=W-eta*U; A[2][1]=W-(eta+q)*U;
  }else{
   A[0][0]=-2*p; A[0][1]=2*(p-eta);
   A[1][0]=p+q*K; A[1][1]=(K-1)*(p-eta)-K;
   A[2][0]=q*U; A[2][1]=W-(eta+q)*U;
  }
  A[2][2]=-K;
  for(auto& row:A)for(auto& e:row)e=e*F;
  tube.advance(t0+l*(step/slice),step/slice,A,defect);
 }
}

struct Bounds{
 int leaves=0,steps=0,edges=0;
 double minD=10,minNeg=10,tube=0,end=0,minQ=10;
};
struct Jet{
 Disk f,dd,du;
};
Jet eval(const TM&v,Disk a,Disk b,double dr,double ur){
 Disk y,y1,y2;
 for(int j=N;j>=0;j--){
  Disk s,r;
  for(int k=N-j;k>=0;k--){
   r=r*b+s;s=s*b+v.val(0,j,k);
  }
  y1=y1*a+y;y2=y2*a+r;y=y*a+s;
 }
 return {y,y1/dr,y2/ur};
}
struct Cell{
 Disk d,u;TM V[3];Tube tube;
 Bounds bounds;
 void test(double left,double right,double bottom,double top,int depth,bool ext){
  if(!ext&&4*left+bottom>7.875)return;
  bool side=right==25./64||4*right+top>=7.875;
  auto split=[&](){
   need(depth<25,130);
   if(depth%2==0){
    double mid=(left+right)/2;
    test(left,mid,bottom,top,depth+1,ext);test(mid,right,bottom,top,depth+1,ext);
   }else{
    double mid=(bottom+top)/2;
    test(left,right,bottom,mid,depth+1,ext);test(left,right,mid,top,depth+1,ext);
   }
  };
  Disk x((left+right)/2,(right-left)/2),y((bottom+top)/2,(top-bottom)/2);
  Disk a=(x-d.c)/d.r,b=(y-u.c)/u.r;
  need(a.mag()<.9&&b.mag()<.9,131);
  Jet X=eval(V[0],a,b,d.r,u.r),Y=eval(V[1],a,b,d.r,u.r),Z=eval(V[2],a,b,d.r,u.r);
  if(X.f.inf()<=0||Y.f.inf()<=0){split();return;}
  double ca=tube.x[2],la=add(mul(.5,tube.x[0]),tube.x[1]);
  auto pad=[](double e,double r){return Disk(0,divu(mul(10,e),r));};
  Disk C0=Z.f/Y.f,C=C0+Disk(0,ca);
  Disk Cd=(Z.dd-C0*Y.dd)/Y.f+pad(ca,d.r);
  Disk Cu=(Z.du-C0*Y.du)/Y.f+pad(ca,u.r);
  Disk p=.75+x*(1.5*X.dd/X.f+Y.dd/Y.f+pad(la,d.r));
  Disk r=-.5+y*(1.5*X.du/X.f+Y.du/Y.f+pad(la,u.r));
  Disk q=C*(p+1)+x*Cd,s=C*r+y*Cu,Q=1+x*C;
  if(Q.inf()<=0){split();return;}
  Disk D=-(r+x*s)/Q,neg=r*q-p*s;
  if(ext){
   need(D.inf()>-.56754&&D.sup()<-.56751,132);
   printf("External D [%.17g, %.17g]\n",D.inf(),D.sup());return;
  }
  if(!(D.inf()>.30&&(!side||neg.inf()>.01))){split();return;}
  bounds.leaves++;
  bounds.minD=min(bounds.minD,D.inf());
  bounds.minQ=min(bounds.minQ,Q.inf());
  if(side){bounds.edges++;bounds.minNeg=min(bounds.minNeg,neg.inf());}
 }
 void run(int index){
  platform();
  const bool outside=index==480;
  double L=(index/24)*(5./256),B=(index%24)*(21./64);
  double dx=5./256,du=21./64;
  if(outside){L=.375-1./256;B=7.75-1./16;dx=1./128;du=1./8;}
  d={L+dx/2,dx*9/16};u={B+du/2,du*9/16};
  Source src(d.c,u.c,d.r,u.r);
  char path[64];snprintf(path,sizeof path,"trials/%d.bin",index);
  FILE* in=fopen(path,"rb");need(in,140);
  uint32_t t=0,ds=0;
  while(t<65536){
   need(fread(&ds,4,1,in)==1&&ds>0&&ds<=65536-t,141);
   TM cur[4];
   for(auto &v:cur){
    need(fread(v.a,8,M,in)==M,142);
    for(double x:v.a)need(isfinite(x)&&abs(x)<1e10,143);
   }
   if(t)tube.seam(V,cur);
   if(t>=8192&&!tube.alt)tube.change();
   validate(tube,src,d,cur,t/65536.,ds/65536.);
   for(int i=0;i<3;i++)V[i]=end_value(cur[i]);
   t+=ds; bounds.steps++;
  }
  need(fgetc(in)==EOF&&feof(in)&&tube.alt,144);fclose(in);
  TM last[3];
  for(int i=0;i<3;i++){last[i]=V[i];V[i].err=0;}
  tube.seam(last,V,true);
  bounds.tube=tube.peak;bounds.end=max({tube.x[0],tube.x[1],tube.x[2]});
  if(outside)test(d.c,d.c,u.c,u.c,0,true);else test(L,L+dx,B,B+du,0,false);
 }
};
bool inside(int k){
 // scaled by 256: 4*5*i + 84*j <= 2016.
 return 20*(k/24)+84*(k%24)<=2016;
}
int main(int argc,char **argv){
 index_init();
 int lo=0,hi=480;
 if(argc==2){lo=hi=atoi(argv[1]);need(lo>=0&&hi<=480,150);}
 Bounds results[481]; int bad=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:bad)
 for(int k=lo;k<=hi;k++){
  if(k!=480&&!inside(k))continue;
  Cell c;
  try{c.run(k);results[k]=c.bounds;}
  catch(int err){fprintf(stderr,"FAILED cell=%d code=%d radial=%d e=%.3g %.3g %.3g\n",k,err,c.bounds.steps,c.tube.x[0],c.tube.x[1],c.tube.x[2]);bad++;}
 }
 if(bad)return 1;
 int total=0;Bounds r;
 for(int k=lo;k<=hi&&k<480;k++)if(inside(k)){
  Bounds s=results[k];
  need(s.leaves>0&&s.steps>0,151);
  if(k/24==19||20*(k/24+1)+84*(k%24+1)>=2016)need(s.edges>0,152);
  printf("%d %d %d %d %.13g %.13g %.13g %.13g %.13g\n",k,s.steps,s.leaves,s.edges,s.minD,s.minNeg,s.minQ,s.tube,s.end);
  total++;r.leaves+=s.leaves;r.edges+=s.edges;r.steps+=s.steps;
  r.minD=min(r.minD,s.minD);r.minNeg=min(r.minNeg,s.minNeg);r.minQ=min(r.minQ,s.minQ);
  r.tube=max(r.tube,s.tube);r.end=max(r.end,s.end);
 }
 if(argc==1)printf("PASS grid=%d steps=%d leaves=%d outer=%d Dmin=%.14g negJmin=%.14g Qmin=%.14g tube=%.12g end=%.12g\n",total,r.steps,r.leaves,r.edges,r.minD,r.minNeg,r.minQ,r.tube,r.end);
}
