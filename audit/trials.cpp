// Approximation generator only. The checker never includes this code.
#define ORDER 16
#define main unused_original_main
#include "original/king.cpp"
#undef main
#include <cstdint>
void write_cell(int k){
 double dx=5./256, du=21./64;
 double dc=((k/24)+.5)*dx, uc=((k%24)+.5)*du;
 if(k==480){dc=.375;uc=7.75;dx=1./128;du=1./8;}
 if(k!=480 && 4*(k/24)*dx+(k%24)*du>7.875)return;
 double dr=dx*9/16,ur=du*9/16;
 char path[64];snprintf(path,sizeof path,"trials/%d.bin",k);
 FILE *out=fopen(path,"wb");if(!out)abort();
 Poly X,Y,Z,d(dc);d.at(0,1)=dr;
 Matter mat(dc,uc,dr,ur);
 for(double t=0;t<1;){
  double step=1./16;
  while(step>.125*(t+.02)||step>.125*(1-t+.05)||t+step>1)step/=2;
  Poly T(t); T.at(1)=step;
  Poly w=1-T,h=1-d*(w*w),rho,P,G,I;
  mat.eval(1-t,step,rho,P,G);
  construct(t,step,X,Y,Z,I,rho,P,G,d,T,w,h);
  uint32_t ds=lround(step*65536);
  if(fwrite(&ds,4,1,out)!=1)abort();
  for(auto r:{&X,&Y,&Z,&I})if(fwrite(r->c,8,tot,out)!=tot)abort();
  double tmp; endpoint(X,tmp);endpoint(Y,tmp);endpoint(Z,tmp);
  t+=step;
 }
 if(fclose(out))abort();
}
int main(){
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<=480;++k)write_cell(k);
}
