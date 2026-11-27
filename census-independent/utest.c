// utest.c : given one length-L sequence, derive its (D,labels) profile, run mitm's setD/tab
// key accumulation in one forward pass, and print PAF_u reps Kx,Ky. For debugging mitm.c.
// usage: utest r
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
#define MAXP 24
static int p,L,halfp;
static int ord[MAXP],wt[MAXP],nd,ns;
static int reptab[MAXP][MAXP], tabx[MAXP][MAXP][3][3], taby[MAXP][MAXP][3][3];
static void setD(u64 D){
  nd=0;ns=0;
  for(int k=0;k<p;k++) if(D>>k&1){ord[nd]=k;wt[nd]=2;nd++;}
  int t=nd; for(int k=0;k<p;k++) if(!(D>>k&1)){ord[t]=k;wt[t]=-1;t++;ns++;}
  static const int WX[3]={1,0,-1},WY[3]={0,1,-1};
  for(int i=0;i<p;i++) for(int tt=i+1;tt<p;tt++){
    int d0=((ord[tt]-ord[i])%p+p)%p; int rep=d0<=p-d0?d0:p-d0; int conjf=d0>p-d0; int self=(2*d0==p);
    reptab[i][tt]=rep; int coef=wt[i]*wt[tt];
    for(int ci=0;ci<3;ci++) for(int ct=0;ct<3;ct++){ if(self){ int e=((ci-ct)%3+3)%3; tabx[i][tt][ci][ct]=coef*(e==0?2:-1); taby[i][tt][ci][ct]=0; } else { int e=conjf?((ct-ci)%3+3)%3:((ci-ct)%3+3)%3; tabx[i][tt][ci][ct]=coef*WX[e]; taby[i][tt][ci][ct]=coef*WY[e]; } }
  }
}
int main(int argc,char**argv){
  char*r=argv[1]; L=strlen(r); p=L/2; halfp=p/2;
  // derive D and labels per position
  u64 D=0; int lofpos[MAXP];
  for(int k=0;k<p;k++){ int a=r[k]-'0', b=r[k+p]-'0';
    if(a==b){ D|=1ULL<<k; lofpos[k]=a; }
    else { int c=(0+1+2)-a-b; lofpos[k]=c; }  // excluded symbol
  }
  setD(D);
  int Kx[MAXP]={0},Ky[MAXP]={0};
  // labels by depth
  int labd[MAXP]; for(int t=0;t<p;t++) labd[t]=lofpos[ord[t]];
  for(int t=0;t<p;t++) for(int i=0;i<t;i++){ int rp=reptab[i][t]; Kx[rp]+=tabx[i][t][labd[i]][labd[t]]; Ky[rp]+=taby[i][t][labd[i]][labd[t]]; }
  printf("p=%d nd=%d D=%llx\n",p,nd,(unsigned long long)D);
  for(int d=1;d<=halfp;d++) printf("rep d=%d  Kx=%d Ky=%d\n",d,Kx[d],Ky[d]);
  return 0;
}
