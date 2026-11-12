#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <unordered_map>
#include <vector>
#include <omp.h>
using namespace std;
using Clock=chrono::steady_clock;
static auto started=Clock::now();
double elapsed(){return chrono::duration<double>(Clock::now()-started).count();}
double envd(const char* k,double v){ const char* s=getenv(k);return s?atof(s):v; }
int envi(const char* k,int v){const char*s=getenv(k);return s?atoi(s):v;}
const string alphabet="ARNDCQEGHILKMFPSTWYV";
const double AA_BACKGROUND[21]={.074216205,.051614486,.044645809,.053626001,.024687457,.034259651,.054311926,.074146941,.026212985,.067917368,.098907868,.058155682,.024990198,.047418460,.038538003,.057229029,.050891365,.013029956,.032281512,.072919098,1.};
const int B62[20][20]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};
#include "matrices.hpp"
struct Seq{string name,s;vector<int> aa;};
struct Entry{int j;float p;};
struct Sparse{int n=0,m=0;vector<vector<Entry>> row;Sparse(){} Sparse(int a,int b):n(a),m(b),row(a+1){} };
Sparse trans(const Sparse&a){Sparse b(a.m,a.n);for(int i=1;i<=a.n;i++)for(auto e:a.row[i])b.row[e.j].push_back({i,e.p});return b;}
struct Model{
 double emit[21][21]; double op,ex,op2,ex2,top,tex;
 Model(int mat=-1,double bet=-1,double go=-1,double ge=-1,int norm=-1){double beta=bet>0?bet:envd("MSA_BETA",.30),off=envd("MSA_OFFSET",0.0);
  int matrix=mat>=0?mat:envi("MSA_MATRIX",0);
  for(int a=0;a<=20;a++)for(int b=0;b<=20;b++){
   double score=-.5;
   if(a<20&&b<20){switch(matrix){case 1:score=BLOSUM50[a][b];break;case 2:score=BLOSUM45[a][b];break;default:score=B62[a][b];}}
   emit[a][b]=exp(beta*(score-off));
  }
  if(norm<0)norm=envi("MSA_NORMALIZE",0);
  if(norm){
   const double bg[20]={.074216205,.051614486,.044645809,.053626001,.024687457,.034259651,.054311926,.074146941,.026212985,.067917368,.098907868,.058155682,.024990198,.047418460,.038538003,.057229029,.050891365,.013029956,.032281512,.072919098};
   double u[20];fill(u,u+20,1.);
   for(int it=0;it<200;it++){double v[20],err=0;for(int a=0;a<20;a++){double sum=0;for(int b=0;b<20;b++)sum+=bg[b]*emit[a][b]*u[b];double row=u[a]*sum;v[a]=u[a]/sqrt(row);err=max(err,abs(row-1));}copy(v,v+20,u);if(err<1e-10)break;}
   for(int a=0;a<20;a++)for(int b=0;b<20;b++)emit[a][b]*=u[a]*u[b];
   for(int a=0;a<=20;a++)emit[a][20]=emit[20][a]=1;
  }
  op=exp(-beta*(go>=0?go:envd("MSA_OPEN",11.0)));ex=exp(-beta*(ge>=0?ge:envd("MSA_EXT",.6)));
  op2=exp(-beta*envd("MSA_OPEN2",23.0));ex2=exp(-beta*envd("MSA_EXT2",.04));
  top=exp(-beta*envd("MSA_TERMOPEN",1.0));tex=exp(-beta*envd("MSA_TERMEXT",.03));
 }
};
struct GapRates{
 vector<double>ao,ae,al,ax,bo,be,bl,bx;
 GapRates(int n,int m,const Model&h,const vector<float>*ga,const vector<float>*gb):ao(n+1,h.op),ae(n+1,h.ex),al(n+1,h.op2),ax(n+1,h.ex2),bo(m+1,h.op),be(m+1,h.ex),bl(m+1,h.op2),bx(m+1,h.ex2){
  if(ga)for(int i=1;i<=n;i++){double v=max(.03f,(*ga)[i]);ao[i]=pow(h.op,v);ae[i]=pow(h.ex,v);al[i]=pow(h.op2,v);ax[i]=pow(h.ex2,v);}
  if(gb)for(int j=1;j<=m;j++){double v=max(.03f,(*gb)[j]);bo[j]=pow(h.op,v);be[j]=pow(h.ex,v);bl[j]=pow(h.op2,v);bx[j]=pow(h.ex2,v);}
 }
};

// Exact forward/backward partition function for a two-component affine gap model.
// Values are scaled one row at a time; match forward values are retained.
template<bool variable_gaps>
Sparse posterior_impl(const Seq& a,const Seq& b,const Model& h,double cutoff,const vector<float>* custom=nullptr,const vector<float>*ga=nullptr,const vector<float>*gb=nullptr,bool aa_rows=false){
 int n=a.s.size(),m=b.s.size(),w=m+1;GapRates gr(variable_gaps?n:0,variable_gaps?m:0,h,ga,gb);
 vector<double> f(size_t(n+1)*w),scale(n+1);
 array<vector<double>,5> pr,cu;
 for(int s=0;s<5;s++){pr[s].assign(w,0);cu[s].assign(w,0);}
 cu[0][0]=1;
 for(int j=1;j<=m;j++)cu[4][j]=j==1?h.top:cu[4][j-1]*h.tex;
 for(int j=0;j<=m;j++)f[j]=cu[0][j];
 pr.swap(cu);
 for(int i=1;i<=n;i++){
  for(int s=0;s<5;s++)fill(cu[s].begin(),cu[s].end(),0);
  cu[3][0]=h.top*pr[0][0]+h.tex*pr[3][0];
  const double* em=h.emit[a.aa[i-1]];const float*cr=custom?custom->data()+size_t(aa_rows?a.aa[i-1]:i)*w:nullptr;double mx=cu[3][0];
  for(int j=1;j<=m;j++){
   cu[0][j]=(cr?cr[j]:em[b.aa[j-1]])*(pr[0][j-1]+pr[1][j-1]+pr[2][j-1]+pr[3][j-1]+pr[4][j-1]);
   if(j==m){cu[1][j]=0;cu[3][j]=h.top*pr[0][j]+h.tex*pr[3][j];}
   else{cu[1][j]=(variable_gaps?gr.ao[i]:h.op)*pr[0][j]+(variable_gaps?gr.ae[i]:h.ex)*pr[1][j];cu[3][j]=(variable_gaps?gr.al[i]:h.op2)*pr[0][j]+(variable_gaps?gr.ax[i]:h.ex2)*pr[3][j];}
   if(i==n){cu[2][j]=0;cu[4][j]=h.top*cu[0][j-1]+h.tex*cu[4][j-1];}
   else{cu[2][j]=(variable_gaps?gr.bo[j]:h.op)*cu[0][j-1]+(variable_gaps?gr.be[j]:h.ex)*cu[2][j-1];cu[4][j]=(variable_gaps?gr.bl[j]:h.op2)*cu[0][j-1]+(variable_gaps?gr.bx[j]:h.ex2)*cu[4][j-1];}
   for(int s=0;s<5;s++)mx=max(mx,cu[s][j]);
  }
  if(mx<1e-280)mx=1e-280;
  double inv=1/mx;for(int s=0;s<5;s++)for(int j=0;j<=m;j++)cu[s][j]*=inv;
  scale[i]=scale[i-1]+log(mx);
  copy(cu[0].begin(),cu[0].end(),f.begin()+size_t(i)*w);
  pr.swap(cu);
 }
 double zz=0;for(int s=0;s<5;s++)zz+=pr[s][m];
 double logz=log(max(zz,1e-300))+scale[n];
 for(int s=0;s<5;s++)fill(pr[s].begin(),pr[s].end(),0);
 double bscale=0;
 Sparse out(n,m);int rowcap=envi("MSA_ROWCAP",80);
 for(int i=n;i>=0;i--){
  for(int s=0;s<5;s++)fill(cu[s].begin(),cu[s].end(),0);
  double mx=0;const float*br=(i<n&&custom)?custom->data()+size_t(aa_rows?a.aa[i]:i+1)*w:nullptr;
  for(int j=m;j>=0;j--){
   if(i==n&&j==m){for(int s=0;s<5;s++)cu[s][j]=1;}
   else{
    double mt=(i<n&&j<m)?(br?br[j+1]:h.emit[a.aa[i]][b.aa[j]])*pr[0][j+1]:0;
    bool xterm=j==0||j==m,yterm=i==0||i==n;
    int ai=min(i+1,n),bj=min(j+1,m);
    double ox=xterm?0:(variable_gaps?gr.ao[ai]:h.op),ex=xterm?0:(variable_gaps?gr.ae[ai]:h.ex),ox2=xterm?h.top:(variable_gaps?gr.al[ai]:h.op2),ex2=xterm?h.tex:(variable_gaps?gr.ax[ai]:h.ex2);
    double oy=yterm?0:(variable_gaps?gr.bo[bj]:h.op),ey=yterm?0:(variable_gaps?gr.be[bj]:h.ex),oy2=yterm?h.top:(variable_gaps?gr.bl[bj]:h.op2),ey2=yterm?h.tex:(variable_gaps?gr.bx[bj]:h.ex2);
    cu[0][j]=mt+(i<n?ox*pr[1][j]+ox2*pr[3][j]:0)+(j<m?oy*cu[2][j+1]+oy2*cu[4][j+1]:0);
    cu[1][j]=mt+(i<n?ex*pr[1][j]:0);cu[3][j]=mt+(i<n?ex2*pr[3][j]:0);
    cu[2][j]=mt+(j<m?ey*cu[2][j+1]:0);cu[4][j]=mt+(j<m?ey2*cu[4][j+1]:0);
   }
   for(int s=0;s<5;s++)mx=max(mx,cu[s][j]);
  }
  mx=max(mx,1e-280);double inv=1/mx;
  for(int s=0;s<5;s++)for(int j=0;j<=m;j++)cu[s][j]*=inv;
  bscale+=log(mx);
  if(i>0){double logfactor=scale[i]+bscale-logz;
   auto &r=out.row[i];double factor=exp(min(700.,logfactor));
   for(int j=1;j<=m;j++){
    double p=f[size_t(i)*w+j]*cu[0][j]*factor;
    if(logfactor>700&&f[size_t(i)*w+j]>0&&cu[0][j]>0)p=exp(log(f[size_t(i)*w+j])+log(cu[0][j])+logfactor);
    if(p>=cutoff)r.push_back({j,float(min(1.,p))});
   }
   if((int)r.size()>rowcap){nth_element(r.begin(),r.begin()+rowcap,r.end(),[](Entry x,Entry y){return x.p>y.p;});r.resize(rowcap);sort(r.begin(),r.end(),[](Entry x,Entry y){return x.j<y.j;});}
  }
  pr.swap(cu);
 }
 return out;
}
Sparse posterior(const Seq& a,const Seq& b,const Model& h,double cutoff,const vector<float>* custom=nullptr,const vector<float>*ga=nullptr,const vector<float>*gb=nullptr,bool aa_rows=false){
 return ga||gb?posterior_impl<true>(a,b,h,cutoff,custom,ga,gb,aa_rows):posterior_impl<false>(a,b,h,cutoff,custom,ga,gb,aa_rows);
}

template<bool variable_gaps>
Sparse local_posterior_impl(const Seq&a,const Seq&b,const Model&h,double cutoff,const vector<float>* custom=nullptr,const vector<float>*ga=nullptr,const vector<float>*gb=nullptr,bool aa_rows=false){
 int n=a.s.size(),m=b.s.size(),w=m+1;GapRates gr(variable_gaps?n:0,variable_gaps?m:0,h,ga,gb);size_t cells=size_t(n+1)*w;
 vector<double>f(cells),scale(n+1);
 array<vector<double>,5>pr,cu;for(int s=0;s<5;s++){pr[s].assign(w,0);cu[s].assign(w,0);}
 double logz=-1e300;
 auto ladd=[](double a,double b){double hi=max(a,b),lo=min(a,b);return hi+log1p(exp(lo-hi));};
 for(int i=1;i<=n;i++){
  for(int s=0;s<5;s++)fill(cu[s].begin(),cu[s].end(),0);
  double start=exp(-min(700.,scale[i-1])),mx=0;const float*cr=custom?custom->data()+size_t(aa_rows?a.aa[i-1]:i)*w:nullptr;
  for(int j=1;j<=m;j++){
   cu[0][j]=(cr?cr[j]:h.emit[a.aa[i-1]][b.aa[j-1]])*(start+pr[0][j-1]+pr[1][j-1]+pr[2][j-1]+pr[3][j-1]+pr[4][j-1]);
   cu[1][j]=(variable_gaps?gr.ao[i]:h.op)*pr[0][j]+(variable_gaps?gr.ae[i]:h.ex)*pr[1][j];cu[3][j]=(variable_gaps?gr.al[i]:h.op2)*pr[0][j]+(variable_gaps?gr.ax[i]:h.ex2)*pr[3][j];
   cu[2][j]=(variable_gaps?gr.bo[j]:h.op)*cu[0][j-1]+(variable_gaps?gr.be[j]:h.ex)*cu[2][j-1];cu[4][j]=(variable_gaps?gr.bl[j]:h.op2)*cu[0][j-1]+(variable_gaps?gr.bx[j]:h.ex2)*cu[4][j-1];
   for(int s=0;s<5;s++)mx=max(mx,cu[s][j]);
  }
  mx=max(mx,1e-280);double inv=1/mx;
  for(int s=0;s<5;s++)for(int j=0;j<=m;j++)cu[s][j]*=inv;
  scale[i]=scale[i-1]+log(mx);copy(cu[0].begin(),cu[0].end(),f.begin()+size_t(i)*w);
  double sum=accumulate(cu[0].begin(),cu[0].end(),0.);logz=ladd(logz,log(sum)+scale[i]);pr.swap(cu);
 }
 for(int s=0;s<5;s++)fill(pr[s].begin(),pr[s].end(),0);
 double bscale=0;Sparse out(n,m);
 for(int i=n;i>=1;i--){
  for(int s=0;s<5;s++)fill(cu[s].begin(),cu[s].end(),0);
  double stop=exp(-min(700.,bscale)),mx=0;const float*br=(i<n&&custom)?custom->data()+size_t(aa_rows?a.aa[i]:i+1)*w:nullptr;
  for(int j=m;j>=1;j--){
   double mt=i<n&&j<m?(br?br[j+1]:h.emit[a.aa[i]][b.aa[j]])*pr[0][j+1]:0;
   int ai=min(i+1,n),bj=min(j+1,m);
   cu[0][j]=stop+mt+(variable_gaps?gr.ao[ai]:h.op)*pr[1][j]+(variable_gaps?gr.al[ai]:h.op2)*pr[3][j]+(j<m?(variable_gaps?gr.bo[bj]:h.op)*cu[2][j+1]+(variable_gaps?gr.bl[bj]:h.op2)*cu[4][j+1]:0);
   cu[1][j]=mt+(variable_gaps?gr.ae[ai]:h.ex)*pr[1][j];cu[3][j]=mt+(variable_gaps?gr.ax[ai]:h.ex2)*pr[3][j];
   cu[2][j]=mt+(j<m?(variable_gaps?gr.be[bj]:h.ex)*cu[2][j+1]:0);cu[4][j]=mt+(j<m?(variable_gaps?gr.bx[bj]:h.ex2)*cu[4][j+1]:0);
   for(int s=0;s<5;s++)mx=max(mx,cu[s][j]);
  }
  mx=max(mx,1e-280);double inv=1/mx;for(int s=0;s<5;s++)for(int j=0;j<=m;j++)cu[s][j]*=inv;
  bscale+=log(mx);double lf=scale[i]+bscale-logz,fac=exp(min(700.,lf));
  auto&r=out.row[i];for(int j=1;j<=m;j++){double p=f[size_t(i)*w+j]*cu[0][j]*fac;if(lf>700&&f[size_t(i)*w+j]>0&&cu[0][j]>0)p=exp(log(f[size_t(i)*w+j])+log(cu[0][j])+lf);if(p>=cutoff)r.push_back({j,float(min(1.,p))});}
  int cap=envi("MSA_ROWCAP",80);if((int)r.size()>cap){nth_element(r.begin(),r.begin()+cap,r.end(),[](Entry a,Entry b){return a.p>b.p;});r.resize(cap);sort(r.begin(),r.end(),[](Entry a,Entry b){return a.j<b.j;});}
  pr.swap(cu);
 }
 return out;
}
Sparse local_posterior(const Seq&a,const Seq&b,const Model&h,double cutoff,const vector<float>* custom=nullptr,const vector<float>*ga=nullptr,const vector<float>*gb=nullptr,bool aa_rows=false){
 return ga||gb?local_posterior_impl<true>(a,b,h,cutoff,custom,ga,gb,aa_rows):local_posterior_impl<false>(a,b,h,cutoff,custom,ga,gb,aa_rows);
}

struct ProfileGraph{
 int m;vector<vector<Entry>>pred,succ;vector<float>start;
 ProfileGraph(int m):m(m),pred(m+1),succ(m+1),start(m+1,1){}
};
// Local forward/backward alignment to a weighted acyclic profile graph.
Sparse graph_posterior(const Seq&a,const Model&h,const vector<float>&emit,const ProfileGraph&g,double cutoff){
 int n=a.s.size(),m=g.m,w=m+1;Sparse out(n,m);if(n==0||m==0)return out;
 vector<double>f(size_t(n+1)*w),scale(n+1);array<vector<double>,5>pr,cu;
 for(int s=0;s<5;s++){pr[s].assign(w,0);cu[s].assign(w,0);}
 double logz=-1e300;
 auto ladd=[](double a,double b){double hi=max(a,b),lo=min(a,b);return hi+log1p(exp(lo-hi));};
 for(int i=1;i<=n;i++){
  for(int s=0;s<5;s++)fill(cu[s].begin(),cu[s].end(),0);
  double start=exp(-min(700.,scale[i-1])),mx=0;const float*er=emit.data()+size_t(a.aa[i-1])*w;
  for(int v=1;v<=m;v++){
   double prev=0,mc=0,ys=0,yl=0;
   for(auto e:g.pred[v]){int u=e.j;double p=e.p;prev+=p*(pr[0][u]+pr[1][u]+pr[2][u]+pr[3][u]+pr[4][u]);mc+=p*cu[0][u];ys+=p*cu[2][u];yl+=p*cu[4][u];}
   cu[0][v]=er[v]*(start*g.start[v]+prev);
   cu[1][v]=h.op*pr[0][v]+h.ex*pr[1][v];cu[3][v]=h.op2*pr[0][v]+h.ex2*pr[3][v];
   cu[2][v]=h.op*mc+h.ex*ys;cu[4][v]=h.op2*mc+h.ex2*yl;
   for(int s=0;s<5;s++)mx=max(mx,cu[s][v]);
  }
  mx=max(mx,1e-280);double inv=1/mx;for(int s=0;s<5;s++)for(int v=0;v<=m;v++)cu[s][v]*=inv;
  scale[i]=scale[i-1]+log(mx);copy(cu[0].begin(),cu[0].end(),f.begin()+size_t(i)*w);
  double sum=accumulate(cu[0].begin(),cu[0].end(),0.);logz=ladd(logz,log(sum)+scale[i]);pr.swap(cu);
 }
 for(int s=0;s<5;s++)fill(pr[s].begin(),pr[s].end(),0);double bs=0;
 for(int i=n;i>=1;i--){
  for(int s=0;s<5;s++)fill(cu[s].begin(),cu[s].end(),0);
  double stop=exp(-min(700.,bs)),mx=0;const float*er=i<n?emit.data()+size_t(a.aa[i])*w:nullptr;
  for(int v=m;v>=1;v--){
   double mt=0,ys=0,yl=0;
   for(auto e:g.succ[v]){int t=e.j;double p=e.p;if(er)mt+=p*er[t]*pr[0][t];ys+=p*cu[2][t];yl+=p*cu[4][t];}
   cu[0][v]=stop+mt+h.op*(pr[1][v]+ys)+h.op2*(pr[3][v]+yl);
   cu[1][v]=mt+h.ex*pr[1][v];cu[3][v]=mt+h.ex2*pr[3][v];
   cu[2][v]=mt+h.ex*ys;cu[4][v]=mt+h.ex2*yl;
   for(int s=0;s<5;s++)mx=max(mx,cu[s][v]);
  }
  mx=max(mx,1e-280);double inv=1/mx;for(int s=0;s<5;s++)for(int v=0;v<=m;v++)cu[s][v]*=inv;
  bs+=log(mx);double lf=scale[i]+bs-logz,fac=exp(min(700.,lf));auto&r=out.row[i];
  for(int v=1;v<=m;v++){double p=f[size_t(i)*w+v]*cu[0][v]*fac;if(lf>700&&f[size_t(i)*w+v]>0&&cu[0][v]>0)p=exp(log(f[size_t(i)*w+v])+log(cu[0][v])+lf);if(p>=cutoff)r.push_back({v,float(min(1.,p))});}
  int cap=envi("MSA_ROWCAP",80);if((int)r.size()>cap){nth_element(r.begin(),r.begin()+cap,r.end(),[](Entry a,Entry b){return a.p>b.p;});r.resize(cap);sort(r.begin(),r.end(),[](Entry a,Entry b){return a.j<b.j;});}
  pr.swap(cu);
 }
 return out;
}

Sparse blend(const Sparse&a,const Sparse&b,double mix,double cutoff){
 Sparse out(a.n,a.m);
 for(int i=1;i<=a.n;i++){size_t k=0,l=0;while(k<a.row[i].size()||l<b.row[i].size()){
  int j;float p;
  if(l==b.row[i].size()||(k<a.row[i].size()&&a.row[i][k].j<b.row[i][l].j)){j=a.row[i][k].j;p=(1-mix)*a.row[i][k++].p;}
  else if(k==a.row[i].size()||a.row[i][k].j>b.row[i][l].j){j=b.row[i][l].j;p=mix*b.row[i][l++].p;}
  else{j=a.row[i][k].j;p=(1-mix)*a.row[i][k++].p+mix*b.row[i][l++].p;}
  if(p>=cutoff)out.row[i].push_back({j,p});
 }}return out;
}

Sparse fuse(const Sparse&a,const Sparse&b,double mix,double cutoff,int mode,bool bounded){
 Sparse out(a.n,a.m);vector<float>rs(a.n+1,0),cs(a.m+1,0);
 for(int i=1;i<=a.n;i++){size_t k=0,l=0;while(k<a.row[i].size()||l<b.row[i].size()){
  int j=min(k<a.row[i].size()?a.row[i][k].j:a.m+1,l<b.row[i].size()?b.row[i][l].j:a.m+1);
  float av=0,bv=0;if(k<a.row[i].size()&&a.row[i][k].j==j)av=a.row[i][k++].p;if(l<b.row[i].size()&&b.row[i][l].j==j)bv=b.row[i][l++].p;
  float p=mode==1?av+mix*bv*(1-min(1.f,av)):max(av,float(mix)*bv);
  if(p>=cutoff){out.row[i].push_back({j,p});rs[i]+=p;cs[j]+=p;}
 }}
 if(bounded)for(int i=1;i<=a.n;i++)for(auto&e:out.row[i])e.p/=max(1.f,max(rs[i],cs[e.j]));return out;
}

float mea(const Sparse&p){
 vector<float>fenwick(p.m+1,0);vector<pair<int,float>>batch;
 auto query=[&](int j){float best=0;for(;j>0;j-=j&-j)best=max(best,fenwick[j]);return best;};
 for(int i=1;i<=p.n;i++){
  batch.clear();for(auto e:p.row[i])batch.push_back({e.j,query(e.j-1)+e.p});
  for(auto e:batch)for(int j=e.first;j<=p.m;j+=j&-j)fenwick[j]=max(fenwick[j],e.second);
 }
 return query(p.m);
}

struct Profile{vector<int> ids;vector<string> s;vector<int> origin;int width()const{return s.empty()?0:s[0].size();}};
vector<vector<int>> maps(const Profile&a){vector<vector<int>>r(a.s.size());for(size_t k=0;k<a.s.size();k++){r[k].push_back(-1);for(int c=0;c<a.width();c++)if(a.s[k][c]!='-')r[k].push_back(c+1);}return r;}
Profile extract(const Profile&a,const vector<int>&keep){
 Profile b;for(int k=0;k<(int)a.ids.size();k++)if(keep[a.ids[k]]){b.ids.push_back(a.ids[k]);b.s.push_back("");}
 for(int c=0;c<a.width();c++){bool any=false;for(int k=0;k<(int)a.ids.size();k++)if(keep[a.ids[k]]&&a.s[k][c]!='-'){any=true;break;}if(!any)continue;
  b.origin.push_back(c);int t=0;for(int k=0;k<(int)a.ids.size();k++)if(keep[a.ids[k]])b.s[t++].push_back(a.s[k][c]);
 }return b;
}
Profile align_profiles_sparse(const Profile&a,const Profile&b,const vector<Sparse>&pp,int N,const vector<double>&weights,bool refine,bool*improved){
 int n=a.width(),m=b.width();auto ma=maps(a),mb=maps(b);
 struct Cross{const Sparse*p;const vector<int>*map;float wt;};vector<vector<Cross>>cross(a.ids.size());
 for(int x=0;x<(int)a.ids.size();x++)for(int y=0;y<(int)b.ids.size();y++)cross[x].push_back({&pp[a.ids[x]*N+b.ids[y]],&mb[y],float(weights[a.ids[x]]*weights[b.ids[y]])});
 vector<vector<pair<int,int>>>occ(n+1);for(int x=0;x<(int)a.ids.size();x++)for(int i=1;i<(int)ma[x].size();i++)occ[ma[x][i]].push_back({x,i});
 vector<int>oldj(n+1,0);if(refine){int i=0,j=0;while(i<n&&j<m){if(a.origin[i]<b.origin[j])i++;else if(a.origin[i]>b.origin[j])j++;else{oldj[i+1]=j+1;i++;j++;}}}
 struct Trace{double val;int i,j,prev;};vector<Trace>nodes;vector<int>fenwick(m+1,-1),touched,created;vector<float>acc(m+1,0);double old=0;
 auto better=[&](int x,int y){if(x<0)return false;if(y<0)return true;if(nodes[x].val>nodes[y].val+1e-10)return true;if(nodes[y].val>nodes[x].val+1e-10)return false;return nodes[x].j>nodes[y].j||(nodes[x].j==nodes[y].j&&nodes[x].i>nodes[y].i);};
 auto query=[&](int j){int best=-1;for(;j>0;j-=j&-j)if(better(fenwick[j],best))best=fenwick[j];return best;};
 for(int i=1;i<=n;i++){
  touched.clear();created.clear();
  for(auto xr:occ[i])for(const auto&c:cross[xr.first])for(auto e:c.p->row[xr.second]){
   int j=(*c.map)[e.j];if(acc[j]==0)touched.push_back(j);acc[j]+=c.wt*e.p;
  }
  if(refine&&oldj[i])old+=acc[oldj[i]];
  for(int j:touched){int prev=query(j-1);double val=acc[j]+(prev<0?0:nodes[prev].val);int id=nodes.size();nodes.push_back({val,i,j,prev});created.push_back(id);acc[j]=0;}
  for(int id:created)for(int j=nodes[id].j;j<=m;j+=j&-j)if(better(id,fenwick[j]))fenwick[j]=id;
 }
 int last=query(m);double score=last<0?0:nodes[last].val;bool ok=!refine||score>old+max(1e-7,abs(old)*1e-8);if(improved)*improved=ok;if(!ok)return Profile();
 vector<pair<int,int>>anchors;for(int t=last;t>=0;t=nodes[t].prev)anchors.push_back({nodes[t].i,nodes[t].j});reverse(anchors.begin(),anchors.end());
 vector<unsigned char>path;int ai=0,bj=0;
 auto interval=[&](int da,int db){while(da>db){path.push_back(1);da--;}while(db>da){path.push_back(2);db--;}while(da-->0)path.push_back(0);};
 for(auto ij:anchors){interval(ij.first-ai-1,ij.second-bj-1);path.push_back(0);ai=ij.first;bj=ij.second;}interval(n-ai,m-bj);
 Profile out;out.ids=a.ids;out.ids.insert(out.ids.end(),b.ids.begin(),b.ids.end());out.s.resize(out.ids.size());for(auto&s:out.s)s.reserve(path.size());ai=bj=0;
 for(auto d:path){for(int k=0;k<(int)a.ids.size();k++)out.s[k].push_back(d==2?'-':a.s[k][ai]);for(int k=0;k<(int)b.ids.size();k++)out.s[k+a.ids.size()].push_back(d==1?'-':b.s[k][bj]);if(d!=2)ai++;if(d!=1)bj++;}
 return out;
}

Profile align_profiles(const Profile&a,const Profile&b,const vector<Sparse>&pp,int N,const vector<double>&weights,bool refine=false,bool* improved=nullptr){
 int n=a.width(),m=b.width(),w=m+1;size_t cells=size_t(n+1)*w;
 if(cells>size_t(envd("MSA_SPARSE_CELLS",2000000)))return align_profiles_sparse(a,b,pp,N,weights,refine,improved);
 vector<float>sc(cells,0);auto ma=maps(a),mb=maps(b);
 for(int x=0;x<(int)a.ids.size();x++)for(int y=0;y<(int)b.ids.size();y++){
  int ix=a.ids[x],iy=b.ids[y];const auto&p=pp[ix*N+iy];float weight=weights[ix]*weights[iy];
  for(int i=1;i<=p.n;i++){
   float* row=sc.data()+size_t(ma[x][i])*w;
   for(auto e:p.row[i])row[mb[y][e.j]]+=weight*e.p;
  }
 }
 double old=0;
 if(refine){int i=0,j=0;while(i<n&&j<m){if(a.origin[i]<b.origin[j])i++;else if(a.origin[i]>b.origin[j])j++;else{old+=sc[size_t(i+1)*w+j+1];i++;j++;}}}
 vector<unsigned char>tr(cells);vector<double>pr(w,0),cu(w,0);
 for(int j=1;j<=m;j++)tr[j]=2;
 for(int i=1;i<=n;i++){
  cu[0]=0;tr[size_t(i)*w]=1;const float*sr=sc.data()+size_t(i)*w;
  for(int j=1;j<=m;j++){
   double best=pr[j-1]+sr[j];unsigned char d=0;
   if(pr[j]>best+1e-10){best=pr[j];d=1;}if(cu[j-1]>best+1e-10){best=cu[j-1];d=2;}
   cu[j]=best;tr[size_t(i)*w+j]=d;
  }swap(pr,cu);
 }
 bool ok=!refine||pr[m]>old+max(1e-7,abs(old)*1e-8);
 if(improved)*improved=ok;if(!ok)return Profile();
 vector<unsigned char>path;int i=n,j=m;
 while(i||j){unsigned char d=tr[size_t(i)*w+j];path.push_back(d);if(d==0){i--;j--;}else if(d==1)i--;else j--;}
 reverse(path.begin(),path.end());
 Profile out;out.ids=a.ids;out.ids.insert(out.ids.end(),b.ids.begin(),b.ids.end());out.s.resize(out.ids.size());
 for(auto&s:out.s)s.reserve(path.size());i=j=0;
 for(auto d:path){for(int k=0;k<(int)a.ids.size();k++)out.s[k].push_back(d==2?'-':a.s[k][i]);for(int k=0;k<(int)b.ids.size();k++)out.s[k+a.ids.size()].push_back(d==1?'-':b.s[k][j]);if(d!=2)i++;if(d!=1)j++;}
 return out;
}
struct Node{vector<int> ids;int a=-1,b=-1;double height=0;};
vector<Node> tree(const vector<double>&sim,int N,int override_method=-1){
 vector<Node> nodes;for(int i=0;i<N;i++)nodes.push_back({{i},-1,-1,0});
 int W=2*N;vector<double>d(W*W,0);vector<int>active(N);iota(active.begin(),active.end(),0);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)d[i*W+j]=max(.0001,1-sim[i*N+j]);
 while(active.size()>1){int x=0,y=1;double best=1e10;
  for(int i=0;i<(int)active.size();i++)for(int j=i+1;j<(int)active.size();j++){double q=d[active[i]*W+active[j]];if(q<best){best=q;x=i;y=j;}}
  int a=active[x],b=active[y],k=nodes.size();Node node;node.ids=nodes[a].ids;node.ids.insert(node.ids.end(),nodes[b].ids.begin(),nodes[b].ids.end());node.a=a;node.b=b;node.height=max({best/2,nodes[a].height,nodes[b].height});nodes.push_back(node);
  for(int t:active)if(t!=a&&t!=b){
   double dd=(d[a*W+t]*nodes[a].ids.size()+d[b*W+t]*nodes[b].ids.size())/node.ids.size();
   int method=override_method<0?envi("MSA_TREEMETHOD",0):override_method;if(method==1)dd=min(d[a*W+t],d[b*W+t]);else if(method==2)dd=max(d[a*W+t],d[b*W+t]);
   d[k*W+t]=d[t*W+k]=dd;
  }
  active.erase(active.begin()+y);active.erase(active.begin()+x);active.push_back(k);
 }return nodes;
}
vector<double> treeweights(const vector<Node>&nodes,int N){vector<double>w(N,0);for(int k=N;k<(int)nodes.size();k++)for(int c:{nodes[k].a,nodes[k].b}){double v=max(0.,nodes[k].height-nodes[c].height)/nodes[c].ids.size();for(int i:nodes[c].ids)w[i]+=v;}
 double mean=accumulate(w.begin(),w.end(),0.)/N;if(mean<=0)mean=1;for(auto&x:w)x=max(.05,x/mean);return w;}
void consistency(vector<Sparse>&pp,const vector<double>&sim,const vector<double>&weights,int N,double cutoff,int rounds){
 vector<pair<int,int>>pairs;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)pairs.emplace_back(i,j);
 int maxz=envi("MSA_INTER",N<=40?N:24);
 for(int it=0;it<rounds;it++){
  vector<Sparse>np(N*N);
  #pragma omp parallel for schedule(dynamic,1)
  for(int pi=0;pi<(int)pairs.size();pi++){
   int x=pairs[pi].first,y=pairs[pi].second;const Sparse&orig=pp[x*N+y];int n=orig.n,m=orig.m;
   vector<int>zs;for(int z=0;z<N;z++)if(z!=x&&z!=y)zs.push_back(z);
   if((int)zs.size()>maxz){stable_sort(zs.begin(),zs.end(),[&](int a,int b){return min(sim[x*N+a],sim[y*N+a])>min(sim[x*N+b],sim[y*N+b]);});zs.resize(maxz);}
   double self=envd("MSA_CONSELF",2.0);double total=self;bool weighted=envi("MSA_WEIGHTCONS",0);
   double simpower=envd("MSA_RELPOWER",0.0);
   vector<double> zw(N,0);for(int z:zs){zw[z]=(weighted?weights[z]:1)*pow(max(.001,min(sim[x*N+z],sim[y*N+z])),simpower);total+=zw[z];}
   Sparse out(n,m);vector<float>acc(m+1,0);vector<int>touched;touched.reserve(m+1);
   for(int i=1;i<=n;i++){
    touched.clear();
    for(auto e:orig.row[i]){if(acc[e.j]==0)touched.push_back(e.j);acc[e.j]+=self*e.p;}
    for(int z:zs){const auto &az=pp[x*N+z],&zy=pp[z*N+y];float wz=zw[z];
     for(auto e:az.row[i])for(auto f:zy.row[e.j]){if(acc[f.j]==0)touched.push_back(f.j);acc[f.j]+=wz*e.p*f.p;}
    }
    auto&r=out.row[i];for(int j:touched){float p=acc[j]/total;if(p>=cutoff)r.push_back({j,p});acc[j]=0;}
    int cap=envi("MSA_CONSCAP",100);if((int)r.size()>cap){nth_element(r.begin(),r.begin()+cap,r.end(),[](Entry a,Entry b){return a.p>b.p;});r.resize(cap);}
    sort(r.begin(),r.end(),[](Entry a,Entry b){return a.j<b.j;});
   }
   np[x*N+y]=move(out);np[y*N+x]=trans(np[x*N+y]);
  }
  pp.swap(np);cerr<<"consistency "<<it+1<<" "<<elapsed()<<"s\n";
 }
}
void transform_scores(vector<Sparse>&pp,int N){
 vector<pair<int,int>>pairs;for(int x=0;x<N;x++)for(int y=x+1;y<N;y++)pairs.emplace_back(x,y);
  double spower=envd("MSA_SCOREPOWER",1.0),pnorm=envd("MSA_PAIRNORM",0.0),rnorm=envd("MSA_ROWNORM",.5);
  if(spower!=1||pnorm!=0||rnorm!=0)for(auto pair:pairs){
   int x=pair.first,y=pair.second;auto&p=pp[x*N+y];vector<float>rm(p.n+1,0),cm(p.m+1,0);double sum=0;
   for(int i=1;i<=p.n;i++){for(auto e:p.row[i]){rm[i]=max(rm[i],e.p);cm[e.j]=max(cm[e.j],e.p);}sum+=rm[i];}
   double norm=pow(max(.01,sum/max(1,min(p.n,p.m))),-pnorm);
   for(int i=1;i<=p.n;i++)for(auto&e:p.row[i])e.p=norm*pow(e.p,spower)/pow(max(.001f,rm[i]*cm[e.j]),rnorm*.5);
   pp[y*N+x]=trans(p);
  }
}
// Only scalar probabilities need saving while assembly uses calibrated scores.
// Restore them before consistency or profile estimation resumes.
class ScoreScope{
 vector<Sparse>&matrices;vector<float>original;
 public:
 ScoreScope(vector<Sparse>&p,int N):matrices(p){
  if(envd("MSA_SCOREPOWER",1.0)==1&&envd("MSA_PAIRNORM",0.0)==0&&envd("MSA_ROWNORM",.5)==0)return;
  size_t count=0;for(const auto&m:p)for(const auto&r:m.row)count+=r.size();original.reserve(count);
  for(const auto&m:p)for(const auto&r:m.row)for(auto e:r)original.push_back(e.p);
  transform_scores(matrices,N);
 }
 ~ScoreScope(){if(original.empty())return;size_t k=0;for(auto&m:matrices)for(auto&r:m.row)for(auto&e:r)e.p=original[k++];}
 ScoreScope(const ScoreScope&)=delete;
 ScoreScope&operator=(const ScoreScope&)=delete;
};
vector<Node> neighbor_tree(const vector<double>&sim,int N){
 int W=2*N;vector<double>d(W*W,0);vector<Node>nodes;vector<int>active(N);iota(active.begin(),active.end(),0);
 for(int i=0;i<N;i++){nodes.push_back({{i},-1,-1,0});for(int j=0;j<N;j++)d[i*W+j]=-log(max(.001,sim[i*N+j]));}
 while(active.size()>2){
  int K=active.size();vector<double>sum(W,0);for(int a:active)for(int b:active)sum[a]+=d[a*W+b];
  int ai=0,bi=1;double best=1e100;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++){int a=active[i],b=active[j];double q=(K-2)*d[a*W+b]-sum[a]-sum[b];if(q<best){best=q;ai=i;bi=j;}}
  int a=active[ai],b=active[bi],k=nodes.size();Node node;node.a=a;node.b=b;node.ids=nodes[a].ids;node.ids.insert(node.ids.end(),nodes[b].ids.begin(),nodes[b].ids.end());nodes.push_back(node);
  for(int t:active)if(t!=a&&t!=b)d[k*W+t]=d[t*W+k]=max(0.,.5*(d[a*W+t]+d[b*W+t]-d[a*W+b]));
  active.erase(active.begin()+bi);active.erase(active.begin()+ai);active.push_back(k);
 }
 if(active.size()==2){Node root;root.a=active[0];root.b=active[1];root.ids=nodes[root.a].ids;root.ids.insert(root.ids.end(),nodes[root.b].ids.begin(),nodes[root.b].ids.end());nodes.push_back(root);}return nodes;
}
double alignment_score(const Profile&ali,const vector<Sparse>&pp,const vector<double>&weights,int N){
 auto mm=maps(ali);vector<vector<int>>byid(N);for(int k=0;k<N;k++)byid[ali.ids[k]]=move(mm[k]);double score=0;
 for(int x=0;x<N;x++)for(int y=x+1;y<N;y++){
  const auto&p=pp[x*N+y];double wt=weights[x]*weights[y];for(int i=1;i<=p.n;i++)for(auto e:p.row[i])if(byid[x][i]==byid[y][e.j])score+=wt*e.p;
 }return score;
}

Profile single_alignment(const vector<Seq>&seq,const vector<Node>&nodes,const vector<Sparse>&pp,int N,const vector<double>&weights,unsigned seed){
 Profile result;
  vector<Profile>prof(nodes.size());for(int i=0;i<N;i++){prof[i].ids={i};prof[i].s={seq[i].s};}
  for(int k=N;k<(int)nodes.size();k++){
   prof[k]=align_profiles(prof[nodes[k].a],prof[nodes[k].b],pp,N,weights);
   prof[nodes[k].a]=Profile();prof[nodes[k].b]=Profile();
  }
  result=move(prof.back());cerr<<"progressive length "<<result.width()<<" "<<elapsed()<<"s\n";
  int iterations=envi("MSA_REFINE",N<30?80:100);mt19937 rng(seed);vector<int>splits;
  for(int k=0;k<(int)nodes.size()-1;k++)splits.push_back(k);shuffle(splits.begin(),splits.end(),rng);
  int accepted=0,stale=0;
  for(int it=0;it<iterations;it++){
   if(elapsed()>(N<=34?450:2400))break;
   vector<int>keep(N,0);
   if(it<(int)splits.size()*2){int k=splits[it%splits.size()];for(int i:nodes[k].ids)keep[i]=1;}
   else if(it%3==0){keep[rng()%N]=1;}
   else{int count=0;for(int i=0;i<N;i++){keep[i]=rng()%2;count+=keep[i];}if(count==0||count==N)continue;}
   auto a=extract(result,keep);for(auto&x:keep)x=1-x;auto b=extract(result,keep);
   bool ok=false;auto r=align_profiles(a,b,pp,N,weights,true,&ok);
   if(ok){result=move(r);accepted++;stale=0;}else stale++;
   if(it>2*N&&stale>max(20,N))break;
  }
  cerr<<"refined "<<accepted<<" times "<<elapsed()<<"s\n";
 return result;
}

Profile build_alignment(const vector<Seq>&seq,const vector<Node>&nodes,vector<Sparse>&probabilities,int N,const vector<double>&weights,const vector<double>*similarities=nullptr){
 ScoreScope scores(probabilities,N);const auto&pp=probabilities;
 unsigned seed=envi("MSA_SEED",19790531);Profile best=single_alignment(seq,nodes,pp,N,weights,seed);
 int restarts=envi("MSA_RESTARTS",N<=40?2:0);if(restarts>0){
  double bestscore=alignment_score(best,pp,weights,N);
  for(int r=1;r<=restarts;r++){
   if(elapsed()>(N<=34?420:2300))break;vector<Node>alt=nodes;
   if(similarities){if(r%3==1)alt=tree(*similarities,N,2);else if(r%3==2)alt=neighbor_tree(*similarities,N);else alt=tree(*similarities,N,1);}
   auto candidate=single_alignment(seq,alt,pp,N,weights,seed+r*7919);double val=alignment_score(candidate,pp,weights,N);
   if(val>bestscore+1e-7){bestscore=val;best=move(candidate);}
  }
  cerr<<"assembly score "<<bestscore<<"\n";
 }
 return best;
}

// Register each sequence against a profile of nearby sequences, excluding itself.
// Linear and acyclic-graph representations provide complementary evidence.
void rethread_library(vector<Sparse>&pp,const Profile&ali,const vector<Seq>&seq,const vector<double>&weights,int N,double cutoff,const vector<double>&sim){
 const int L=ali.width();vector<vector<int>>colres(N,vector<int>(L+1,0));
 for(int k=0;k<N;k++){int pos=0;for(int c=1;c<=L;c++)if(ali.s[k][c-1]!='-')colres[ali.ids[k]][c]=++pos;}
 const double beta=envd("MSA_RBETA",.4),off=envd("MSA_ROFFSET",.2),graphmix=envd("MSA_RGRAPH",.5);
 Model h(envi("MSA_RMATRIX",1),beta,envd("MSA_ROPEN",9),envd("MSA_REXT",.4),1);
 vector<Sparse>registration(N);
 #pragma omp parallel for schedule(dynamic,1)
 for(int x=0;x<N;x++){
  vector<int>near;for(int y=0;y<N;y++)if(y!=x)near.push_back(y);
  stable_sort(near.begin(),near.end(),[&](int a,int b){return sim[x*N+a]>sim[x*N+b];});
  int count=min(int(near.size()),max(1,envi("MSA_RNEIGHBORS",8)));vector<int>keep(N,0);for(int k=0;k<count;k++)keep[near[k]]=1;
  vector<double>queryweights=weights;double qp=envd("MSA_RQUERYPOWER",1);
  for(int y=0;y<N;y++)queryweights[y]*=pow(max(.01,sim[x*N+y]),qp);
  Profile target=extract(ali,keep);int m=target.width(),w=m+1,n=seq[x].s.size();
  vector<array<float,21>>freq(m+1);vector<float>occ(m+1,0);double total=0;
  for(int k=0;k<(int)target.ids.size();k++){
   float wt=queryweights[target.ids[k]];total+=wt;
   for(int j=1;j<=m;j++)if(target.s[k][j-1]!='-'){auto z=alphabet.find(target.s[k][j-1]);int aa=z==string::npos?20:int(z);freq[j][aa]+=wt;occ[j]+=wt;}
  }
  for(int j=1;j<=m;j++)for(auto&v:freq[j])v/=max(1e-20f,occ[j]);
  vector<float>graphEmit(21*w),linearEmit(21*w),fraction(m+1),linearPrior(m+1);float graphPrior=exp(-beta*off);
  for(int j=1;j<=m;j++){fraction[j]=occ[j]/total;linearPrior[j]=exp(-beta*off*fraction[j]);}
  for(int aa=0;aa<=20;aa++)for(int j=1;j<=m;j++){
   double v=0;for(int b=0;b<=20;b++)v+=h.emit[aa][b]*freq[j][b];
   graphEmit[size_t(aa)*w+j]=graphPrior*v;
   linearEmit[size_t(aa)*w+j]=linearPrior[j]*(fraction[j]==1?v:pow(max(1e-30,v),fraction[j]));
  }
  Sparse reg;
  if(graphmix>0){
   ProfileGraph graph(m);for(int j=1;j<=m;j++)graph.start[j]=occ[j]/total;
   for(int k=0;k<(int)target.ids.size();k++){int prev=0;float wt=queryweights[target.ids[k]];for(int j=1;j<=m;j++)if(target.s[k][j-1]!='-'){if(prev)graph.pred[j].push_back({prev,wt});prev=j;}}
   for(int j=1;j<=m;j++){
    auto&r=graph.pred[j];sort(r.begin(),r.end(),[](Entry a,Entry b){return a.j<b.j;});int t=0;
    for(auto e:r){if(t>0&&r[t-1].j==e.j)r[t-1].p+=e.p;else r[t++]=e;}r.resize(t);
    for(auto&e:r){e.p/=max(1e-20f,occ[e.j]);graph.succ[e.j].push_back({j,e.p});}
   }
   Model gh=h;gh.op=exp(-beta*envd("MSA_RGRAPH_OPEN",6));reg=graph_posterior(seq[x],gh,graphEmit,graph,cutoff);
  }
  if(graphmix<1){
   Seq dummy;dummy.s.assign(m,'X');dummy.aa.assign(m,20);
   auto linear=posterior(seq[x],dummy,h,cutoff,&linearEmit,nullptr,&fraction,true);
   if(graphmix>0)reg=blend(linear,reg,graphmix,cutoff);else reg=move(linear);
  }
  Sparse out(n,L);for(int i=1;i<=n;i++)for(auto e:reg.row[i])out.row[i].push_back({target.origin[e.j-1]+1,e.p});registration[x]=move(out);
 }
 vector<pair<int,int>>pairs;for(int x=0;x<N;x++)for(int y=x+1;y<N;y++)pairs.emplace_back(x,y);vector<Sparse>np(N*N);
 #pragma omp parallel for schedule(dynamic,1)
 for(int k=0;k<(int)pairs.size();k++){
  int x=pairs[k].first,y=pairs[k].second;Sparse cross(seq[x].s.size(),seq[y].s.size());
  for(int i=1;i<=cross.n;i++)for(auto e:registration[x].row[i]){int j=colres[y][e.j];if(j)cross.row[i].push_back({j,.5f*e.p});}
  for(int j=1;j<=cross.m;j++)for(auto e:registration[y].row[j]){int i=colres[x][e.j];if(i)cross.row[i].push_back({j,.5f*e.p});}
  for(int i=1;i<=cross.n;i++){auto&r=cross.row[i];sort(r.begin(),r.end(),[](Entry a,Entry b){return a.j<b.j;});int c=0;for(auto e:r){if(c>0&&r[c-1].j==e.j)r[c-1].p+=e.p;else r[c++]=e;}r.resize(c);}
  np[x*N+y]=fuse(pp[x*N+y],cross,envd("MSA_RMIX",.8),cutoff,1,true);np[y*N+x]=trans(np[x*N+y]);
 }
 pp.swap(np);cerr<<"profile registrations "<<elapsed()<<"s\n";
}

int main(int argc,char**argv){
 try{
 if(argc<3){cerr<<"usage: run.sh input.fasta output.afa threads\n";return 1;}
 int threads=argc>3?max(1,atoi(argv[3])):1;omp_set_num_threads(threads);omp_set_dynamic(0);omp_set_max_active_levels(1);
 ifstream in(argv[1]);if(!in)throw runtime_error("cannot open input");vector<Seq>seq;string line;
 while(getline(in,line)){size_t first=line.find_first_not_of(" \t\r");if(first==string::npos)continue;if(line[first]=='>'){seq.push_back({line.substr(first+1),"",{}});}else{if(seq.empty())throw runtime_error("invalid FASTA");for(unsigned char c:line)if(!isspace(c)&&string("-~.+#").find(c)==string::npos)seq.back().s.push_back(toupper(c));}}
 if(seq.empty())throw runtime_error("empty input");
 vector<Seq>original=move(seq);seq.clear();vector<int>owner;owner.reserve(original.size());unordered_map<string,int>unique_sequences;
 for(const auto&s:original){auto it=unique_sequences.find(s.s);if(it==unique_sequences.end()){int k=seq.size();unique_sequences.emplace(s.s,k);seq.push_back({s.name,s.s,{}});owner.push_back(k);}else owner.push_back(it->second);}
 int N=seq.size();
 for(auto &s:seq)for(char c:s.s){auto p=alphabet.find(c);if(c=='U')p=4;if(c=='O')p=11;s.aa.push_back(p==string::npos?20:int(p));}
 Profile result;
 if(N==1){result.ids={0};result.s={seq[0].s};}
 else{
  Model model;vector<Model> models;
  if(const char* spec=getenv("MSA_MODELS")){stringstream st(spec);string part;while(getline(st,part,',')){replace(part.begin(),part.end(),':',' ');stringstream ps(part);int mat;double beta,go,ge;if(ps>>mat>>beta>>go>>ge)models.emplace_back(mat,beta,go,ge);}}
  if(models.empty()){if(!getenv("MSA_MATRIX")){models.emplace_back(2,.4,10,.8);models.emplace_back(1,.35,14,.6);}else models.push_back(model);}
  vector<Sparse>pp(N*N);vector<double>sim(N*N,0);vector<pair<int,int>>pairs;for(int i=0;i<N;i++){sim[i*N+i]=1;for(int j=i+1;j<N;j++)pairs.emplace_back(i,j);}
  double cutoff=envd("MSA_CUTOFF",.005);
  #pragma omp parallel for schedule(dynamic,1)
  for(int k=0;k<(int)pairs.size();k++){
   int i=pairs[k].first,j=pairs[k].second;
   for(int t=0;t<(int)models.size();t++){
    auto p=posterior(seq[i],seq[j],models[t],cutoff);
    if(t==0)pp[i*N+j]=move(p);else pp[i*N+j]=blend(pp[i*N+j],p,1./(t+1),cutoff);
   }
   double s=mea(pp[i*N+j])/max(1.,double(min(seq[i].s.size(),seq[j].s.size())));
   sim[i*N+j]=sim[j*N+i]=min(1.,s);pp[j*N+i]=trans(pp[i*N+j]);
  }
  double avsim=0;for(auto pair:pairs)avsim+=sim[pair.first*N+pair.second];avsim/=pairs.size();
  cerr<<"posteriors "<<N<<" sequences mean_similarity "<<avsim<<" "<<elapsed()<<"s\n";
  auto nodes=tree(sim,N);auto weights=treeweights(nodes,N);if(envi("MSA_WEIGHTS",1)==0)fill(weights.begin(),weights.end(),1.);
  consistency(pp,sim,weights,N,cutoff,envi("MSA_CONS",2));
  result=build_alignment(seq,nodes,pp,N,weights,&sim);
  for(int r=0;r<envi("MSA_RETHREAD",1);r++){
   rethread_library(pp,result,seq,weights,N,cutoff,sim);
   consistency(pp,sim,weights,N,cutoff,envi("MSA_RCONS",1));
    result=build_alignment(seq,nodes,pp,N,weights,&sim);
  }
 }
 vector<string>out(N);for(int i=0;i<N;i++)out[result.ids[i]]=move(result.s[i]);
 size_t width=out[0].size();for(int i=0;i<N;i++){string s;for(char c:out[i])if(c!='-')s+=c;if(s!=seq[i].s||out[i].size()!=width)throw runtime_error("internal alignment integrity error");}
 ofstream fout(argv[2]);if(!fout)throw runtime_error("cannot open output");for(int i=0;i<(int)original.size();i++){const auto&row=out[owner[i]];fout<<'>'<<original[i].name<<'\n';for(size_t p=0;p<row.size();p+=100)fout<<row.substr(p,100)<<'\n';}
 return 0;
 }catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
}
