#include <cmath>
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <limits>
#include <cfenv>
#include <cfloat>
#include <cstdint>
#include <cstring>
using namespace std;
const int D=8, ORDER=20;
struct I{double l,h;I(double a=0):l(a),h(a){if(!isfinite(a))throw runtime_error("nonfinite interval");} I(double a,double b):l(a),h(b){if(!isfinite(a)||!isfinite(b)||a>b)throw runtime_error("invalid interval");} };
inline double dn(double x){return nextafter(x,-INFINITY);} inline double up(double x){return nextafter(x,INFINITY);}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};} I operator-(I a){return {-a.h,-a.l};} I operator-(I a,I b){return a+(-b);} I operator*(I a,I b){double v[4]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return {dn(*min_element(v,v+4)),up(*max_element(v,v+4))};} I operator/(I a,double b){if(b<=0)throw runtime_error("div");return {dn(a.l/b),up(a.h/b)};}
I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};} bool contains(I a,I b){return a.l<b.l&&a.h>b.h;} I inflate(I a){double r=up((a.h-a.l)*.1+1e-14);return {dn(a.l-r),up(a.h+r)};}
struct V{array<I,D+1> a;V(double x=0){a[0]=I(x);} V(I x){a[0]=x;}};
V operator+(V a,V b){V c;for(int j=0;j<=D;j++)c.a[j]=a.a[j]+b.a[j];return c;} V operator-(V a){for(auto &i:a.a)i=-i;return a;} V operator-(V a,V b){return a+(-b);} V operator*(V a,V b){V c;c.a[0]=a.a[0]*b.a[0];for(int j=1;j<=D;j++)c.a[j]=a.a[0]*b.a[j]+a.a[j]*b.a[0];return c;} V operator*(I a,V b){for(auto &i:b.a)i=a*i;return b;} V operator/(V a,double b){for(auto &i:a.a)i=i/b;return a;}
using State=array<V,D>;using Series=array<V,ORDER+1>;using SState=array<Series,D>;
V cv(const Series&a,const Series&b,int n){V c;for(int j=0;j<=n;j++)c=c+a[j]*b[n-j];return c;}
struct Taylor{SState U;Series nx,ny,nz,by,u,v,h; Taylor(State a){for(int i=0;i<D;i++)U[i][0]=a[i];}
State coef(int n){auto &w=U[0],&x=U[1],&y=U[2],&z=U[3],&X=U[4],&Y=U[5],&Z=U[6],&tau=U[7];I a(10), b=I(1)/20, n1(2),n2=I(1)/20,n3=I(3)/20,l(5), bx=I(3)/5,bz=I(-4)/5;nx[n]=I(2)*(cv(x,z,n)+cv(w,y,n));ny[n]=I(2)*(cv(y,z,n)-cv(w,x,n));nz[n]=V(n==0?1:0)-I(2)*(cv(x,x,n)+cv(y,y,n));by[n]=(I(2)*bx)*(cv(x,y,n)+cv(w,z,n))+bz*ny[n];u[n]=-a*Y[n];v[n]=b*X[n];h[n]=(-l*bx)*by[n];State F;
F[0]=I(-.5)*(cv(u,x,n)+cv(v,y,n)+cv(h,z,n));F[1]=I(.5)*(cv(w,u,n)+cv(v,z,n)-cv(h,y,n));F[2]=I(.5)*(cv(w,v,n)+cv(h,x,n)-cv(u,z,n));F[3]=I(.5)*(cv(w,h,n)+cv(u,y,n)-cv(v,x,n));F[4]=cv(v,Z,n)-cv(h,Y,n)-nx[n]-n1*X[n];F[5]=cv(h,X,n)-cv(u,Z,n)-ny[n]-n2*Y[n];F[6]=cv(u,Y,n)-cv(v,X,n)+V(n==0?1:0)-nz[n]-n3*Z[n];F[7]=V(0);for(int i=0;i<7;i++)F[i]=tau[0]*F[i];return F;}
void calc(int p){for(int n=0;n<p;n++){State F=coef(n);for(int i=0;i<D;i++)U[i][n+1]=F[i]/double(n+1);}}
};
State picard(State start,double h){State box=start; for(auto &v:box)for(auto &a:v.a)a=inflate(a); for(int j=0;j<100;j++){Taylor t(box);State f=t.coef(0);bool ok=true;State next;for(int i=0;i<D;i++)for(int k=0;k<=D;k++){I a=start[i].a[k]+I(0,h)*f[i].a[k]; if(!contains(box[i].a[k],a)){ok=false;next[i].a[k]=inflate(hull(box[i].a[k],a));}else next[i].a[k]=box[i].a[k];} if(ok)return box;box=next;}throw runtime_error("Picard failed");}
double readbits(){uint64_t v;if(!(cin>>v))throw runtime_error("missing input bits");double d;memcpy(&d,&v,sizeof d);return d;} uint64_t bits(double d){uint64_t v;memcpy(&v,&d,sizeof v);return v;}
int main(){if(!numeric_limits<double>::is_iec559||fegetround()!=FE_TONEAREST||FLT_EVAL_METHOD!=0||nextafter(0.,1.)==0.)throw runtime_error("unsupported floating point environment");int m;cin>>m;double h=readbits(),r=readbits();if(m<=0||h<=0||r<=0||!isfinite(h)||!isfinite(r))throw runtime_error("bad input");for(int j=0;j<m;j++){State a,box;for(int i=0;i<D;i++){double x=readbits();a[i]=V(x);box[i]=V(I(dn(x-r),up(x+r)));a[i].a[i+1]=I(1);box[i].a[i+1]=I(1);} State path=picard(box,h);Taylor mid(a),wide(box),rem(path);mid.calc(ORDER-1);wide.calc(ORDER-1);rem.calc(ORDER);for(int i=0;i<D;i++){for(int k=0;k<=D;k++){I tail=rem.U[i][ORDER].a[k]; // Horner p = sum_{n<order} coeff * h^n + rem*h^order
I cv1=tail,cv2=tail;for(int n=ORDER-1;n>=0;n--){cv1=cv1*I(h)+mid.U[i][n].a[k];cv2=cv2*I(h)+wide.U[i][n].a[k];}I out=k==0?cv1:cv2;cout<<bits(out.l)<<' '<<bits(out.h)<<' ';}}cout<<'\n';}}
