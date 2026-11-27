// mitm.c -- INDEPENDENT compression meet-in-the-middle census of ternary Legendre
// pairs of even length L = 2p.  Written from scratch; shares no code with ../src/cmitm.c.
//
// Independence vs cmitm.c:
//   * PSD filter (|u-hat(t)|^2 <= 2L+2) applied to BOTH sides (cmitm filters one side only);
//   * both sides reduced under cyclic SHIFT only (necklace D-sets) -- so the join key is the
//     exact PAF_u vector itself and there is NO "recover" phase (cmitm reduces one side under
//     the full affine group AGL(1,p) and needs a recovery pass);
//   * join key = deterministic 64-bit mix of the EXACT integer Z[w] PAF_u vector (cmitm uses a
//     random linear combination of the lags); every compressed match is lifted and the FULL
//     length-L PAF condition is re-checked exactly, so hash collisions can only add work.
//   Validated against brute.c (NO compression) at l=14 and l=20.
//
// Math (derived independently, see census-independent.md):
//   u_k = X_k + X_{k+p}, X_j = w^{r_j}.  double (r_k=r_{k+p}=c): u_k = 2 w^c, weight +2.
//   single ({r_k,r_{k+p}} = the two symbols != c): u_k = -w^c, weight -1.
//   PAF_u(d) = PAF_X(d) + PAF_X(d+p).  Legendre pair => PAF_uA(d)+PAF_uB(d) = -4, d=1..p-1.
//   PAF_u(p-d) = conj(PAF_u(d)) so only reps d=1..floor(p/2) are independent.
//   n2A+n2B = 2(p-1)/3 (from lag s=p);  composition of each full seq = (h-1,h,h), h=(L+1)/3.
//   PSD_uA(t)+PSD_uB(t) = 4p+2 (t!=0), = 2 (t=0)  =>  PSD_u(t) <= 4p+2 necessary for each side.
//
// usage: mitm p n2A n2B           -> prints "PAIR A B" (digit strings) for that case
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
typedef int8_t i8;

#define MAXP 24
static int p, L, halfp, cnt[3];     // cnt = target composition (h-1,h,h)
static double PSDBND;

static inline u64 mix(u64 h){ h^=h>>33; h*=0xff51afd7ed558ccdULL; h^=h>>33; h*=0xc4ceb9fe1a85ec53ULL; h^=h>>33; return h; }

// ---------- per-D precomputed tables ----------
static int ord[MAXP], wt[MAXP], nd, ns;          // ord: doubles asc then singles asc
static u64 curD;
static int reptab[MAXP][MAXP];                    // rep lag for pair (depth i, depth t)
static int tabx[MAXP][MAXP][3][3], taby[MAXP][MAXP][3][3];
static double ur[MAXP][3][MAXP], ui[MAXP][3][MAXP]; // contribution of cell at depth t, label c, to u-hat(f)

static void setD(u64 D){
  curD=D; nd=0; ns=0;
  for(int k=0;k<p;k++) if(D>>k&1){ ord[nd]=k; wt[nd]=2; nd++; }
  int t=nd;
  for(int k=0;k<p;k++) if(!(D>>k&1)){ ord[t]=k; wt[t]=-1; t++; ns++; }
  // w^e in (x,y): 0->(1,0) 1->(0,1) 2->(-1,-1)
  static const int WX[3]={1,0,-1}, WY[3]={0,1,-1};
  for(int i=0;i<p;i++) for(int tt=i+1;tt<p;tt++){
    int d0 = ((ord[tt]-ord[i])%p + p)%p;          // in 1..p-1
    int rep = d0 <= p-d0 ? d0 : p-d0;
    int conjf = d0 > p-d0;
    int self = (2*d0==p);        // p even, d0=p/2: lag p-d0 == d0, so pair adds T + conj(T) = 2Re(T)
    reptab[i][tt] = rep;
    int coef = wt[i]*wt[tt];
    for(int ci=0;ci<3;ci++) for(int ct=0;ct<3;ct++){
      if(self){
        int e = ((ci-ct)%3+3)%3;              // 2*Re(w^e): e==0 -> 2, else -> -1 (real)
        tabx[i][tt][ci][ct] = coef*(e==0?2:-1);
        taby[i][tt][ci][ct] = 0;
      } else {
        int e = conjf ? ((ct-ci)%3+3)%3 : ((ci-ct)%3+3)%3;  // phase of (conj of) u_i conj(u_t)
        tabx[i][tt][ci][ct] = coef*WX[e];
        taby[i][tt][ci][ct] = coef*WY[e];
      }
    }
  }
  for(int tt=0;tt<p;tt++) for(int c=0;c<3;c++) for(int f=1;f<p;f++){
    double ang = 2*M_PI*((double)c/3.0 - (double)((ord[tt]*f)%p)/(double)p);
    ur[tt][c][f] = wt[tt]*cos(ang);
    ui[tt][c][f] = wt[tt]*sin(ang);
  }
}

// ---------- DFS enumeration ----------
static int Kx[MAXP], Ky[MAXP];                 // exact PAF_u reps 1..halfp
static int lab[MAXP];                          // label chosen at each depth
static int dc[3], rem[3];
static double pre[MAXP+1][MAXP], pim[MAXP+1][MAXP];
static int mode;                               // 0=store (insert), 1=stream (lookup)

// store table: dynamic array of (keyhash, code), sorted for binary search on stream pass
typedef struct { u64 h; u64 code; } ent;
static ent *ST=NULL; static u64 nST=0, capST=0;
static int ecmp(const void*a,const void*b){ u64 x=((const ent*)a)->h,y=((const ent*)b)->h; return x<y?-1:x>y; }

static u64 nleaf=0, nkept=0;

static u64 keyhash_from(const int*kx,const int*ky){ // hash exact PAF_u rep vector
  u64 h=0x9e3779b97f4a7c15ULL;
  for(int d=1;d<=halfp;d++){ h=mix(h ^ (u64)(uint32_t)(kx[d]+1000)); h=mix(h ^ (u64)(uint32_t)(ky[d]+1000)); }
  return h;
}
static u64 code_pack(void){
  u64 code = curD;                 // low p bits = D
  for(int t=0;t<p;t++) code |= (u64)(lab[t]&3) << (p + 2*t);
  return code;
}

static void onhit(u64 code_store, u64 code_stream);  // forward (lift)

static void leaf(void){
  nleaf++;
  // PSD check both sides (necessary condition)
  int lastc = lab[p-1];
  for(int f=1;f<p;f++){
    double x=pre[p-1][f]+ur[p-1][lastc][f], y=pim[p-1][f]+ui[p-1][lastc][f];
    if(x*x+y*y > PSDBND) return;
  }
  if(mode==0){
    u64 h=keyhash_from(Kx,Ky);
    if(nST==capST){ capST = capST? capST*2 : (1u<<20); ST=realloc(ST,capST*sizeof(ent)); }
    ST[nST].h=h; ST[nST].code=code_pack(); nST++; nkept++;
  } else {
    // complement implied PAF_uA = (-4 - x, -y)
    int cx[MAXP], cy[MAXP];
    for(int d=1;d<=halfp;d++){ cx[d]=-4-Kx[d]; cy[d]=-Ky[d]; }
    u64 h=keyhash_from(cx,cy);
    u64 lo=0,hi=nST; while(lo<hi){ u64 m=(lo+hi)/2; if(ST[m].h<h) lo=m+1; else hi=m; }
    u64 mycode=code_pack();
    for(u64 i=lo;i<nST && ST[i].h==h;i++) onhit(ST[i].code, mycode);
  }
}

static void rec(int t){
  if(t==nd){ for(int c=0;c<3;c++){ rem[c]=ns - cnt[c] + 2*dc[c]; if(rem[c]<0) return; } }
  if(t==p){ leaf(); return; }
  for(int c=0;c<3;c++){
    if(t<nd){ if(2*(dc[c]+1) > cnt[c]) continue; dc[c]++; }   // double label c needs 2*dc[c] <= cnt[c]
    else { if(rem[c]==0) continue; rem[c]--; }
    // apply key deltas from pairs (i<t, t) with label c at t
    for(int i=0;i<t;i++){ int r=reptab[i][t]; Kx[r]+=tabx[i][t][lab[i]][c]; Ky[r]+=taby[i][t][lab[i]][c]; }
    if(t<p-1) for(int f=1;f<p;f++){ pre[t+1][f]=pre[t][f]+ur[t][c][f]; pim[t+1][f]=pim[t][f]+ui[t][c][f]; }
    lab[t]=c;
    rec(t+1);
    for(int i=0;i<t;i++){ int r=reptab[i][t]; Kx[r]-=tabx[i][t][lab[i]][c]; Ky[r]-=taby[i][t][lab[i]][c]; }
    if(t<nd){ dc[c]--; } else { rem[c]++; }
  }
}

static void enum_side(u64 *Ds, u64 nDs){
  for(int d=0;d<=halfp;d++){ Kx[d]=Ky[d]=0; }
  for(int f=0;f<p;f++){ pre[0][f]=0; pim[0][f]=0; }
  for(u64 i=0;i<nDs;i++){ setD(Ds[i]); dc[0]=dc[1]=dc[2]=0; rec(0); }
}

// ---------- canonical D subsets of popcount n2 ----------
// shift-canonical (stream side) or affine-canonical AGL(1,p) (store side).
// Using AGL on the store side is complete because the stream side enumerates ALL
// shift-canonical profiles, which already includes every multiplier-image (the pair
// equivalence has a COMMON multiplier): for any pair there is a multiplier t making
// A's D affine-canonical, and (B o t)'s shift-canonical form is among the stream profiles,
// with keys reindexed by the SAME t so complementarity is preserved.
static int units[MAXP], nun;
static void init_units(void){ nun=0; for(int a=1;a<p;a++){ int x=a,y=p; while(y){int t=x%y;x=y;y=t;} if(x==1) units[nun++]=a; } }
static int is_shift_min(u64 D){
  for(int b=1;b<p;b++){ u64 E=0; for(int k=0;k<p;k++) if(D>>k&1) E|=1ULL<<((k+b)%p); if(E<D) return 0; }
  return 1;
}
static int is_agl_min(u64 D){
  for(int ia=0;ia<nun;ia++){ int a=units[ia]; for(int b=0;b<p;b++){ u64 E=0; for(int k=0;k<p;k++) if(D>>k&1) E|=1ULL<<((a*k+b)%p); if(E<D) return 0; } }
  return 1;
}
static u64* gen_D(int n2, int agl, u64 *nout){
  u64 cap=256,m=0; u64 *out=malloc(cap*8);
  for(u64 D=0; D<(1ULL<<p); D++){ if(__builtin_popcountll(D)!=n2) continue;
    if(agl ? !is_agl_min(D) : !is_shift_min(D)) continue;
    if(m==cap){cap*=2;out=realloc(out,cap*8);} out[m++]=D; }
  *nout=m; return out;
}

// ---------- lift: reconstruct, try single orientations, exact full-PAF check ----------
static void unpack_cells(u64 code, int *Dmask, int *lof){ // lof[position] = label
  *Dmask = (int)(code & ((1ULL<<p)-1));
  // rebuild ord to know depth->position, then read labels by depth and store per position
  int o[MAXP], n=0; for(int k=0;k<p;k++) if((*Dmask)>>k&1) o[n++]=k; for(int k=0;k<p;k++) if(!((*Dmask)>>k&1)) o[n++]=k;
  for(int t=0;t<p;t++){ int c=(code>>(p+2*t))&3; lof[o[t]]=c; }
}
static void build_seq(int Dmask, const int*lof, u64 orient, i8 *r){
  int si=0;
  for(int k=0;k<p;k++){ int c=lof[k];
    if(Dmask>>k&1){ r[k]=c; r[k+p]=c; }
    else { int b=(orient>>si)&1; si++; r[k]=(c+1+b)%3; r[k+p]=(c+2-b+3)%3; }
  }
}
static void full_sig(const i8*r, i8*key){
  for(int s=1;s<L;s++){ int n[3]={0,0,0}; for(int j=0;j<L;j++) n[((r[j]-r[(j+s)%L])%3+3)%3]++;
    key[2*(s-1)]=(i8)(n[0]-n[2]); key[2*(s-1)+1]=(i8)(n[1]-n[2]); }
}
static u64 sighash(const i8*key){ u64 h=1469598103934665603ULL; for(int i=0;i<2*(L-1);i++){ h^=(u64)(uint8_t)key[i]; h*=1099511628211ULL; } return h; }
static u64 sighash_comp(const i8*key){ i8 cb[128]; for(int i=0;i<2*(L-1);i++){ int t=key[i]; cb[i]=(i8)((i&1)?-t:-2-t); } return sighash(cb); }
static int exact_pair(const i8*a,const i8*b){
  for(int s=1;s<L;s++){ int na[3]={0,0,0},nb[3]={0,0,0};
    for(int j=0;j<L;j++){ na[((a[j]-a[(j+s)%L])%3+3)%3]++; nb[((b[j]-b[(j+s)%L])%3+3)%3]++; }
    if((na[0]-na[2])+(nb[0]-nb[2])!=-2) return 0; if((na[1]-na[2])+(nb[1]-nb[2])!=0) return 0; }
  return 1;
}
typedef struct{ u64 h; u64 orient; } le;
static int lcmp(const void*a,const void*b){ u64 x=((const le*)a)->h,y=((const le*)b)->h; return x<y?-1:x>y; }
static u64 npair=0;
static void onhit(u64 codeA, u64 codeB){
  int DA,DB,lofA[MAXP],lofB[MAXP]; unpack_cells(codeA,&DA,lofA); unpack_cells(codeB,&DB,lofB);
  int sA=p-__builtin_popcountll((u64)DA & ((1ULL<<p)-1)); // singles in A
  int sB=p-__builtin_popcountll((u64)DB & ((1ULL<<p)-1));
  u64 nA = sA? (1ULL<<(sA-1)) : 1;   // fix first single of A (shift-by-p flips all)
  u64 nB = 1ULL<<sB;
  le *T=malloc(nA*sizeof(le)); i8 r[2*MAXP], key[128];
  for(u64 x=0;x<nA;x++){ build_seq(DA,lofA, x<<(sA?1:0), r); full_sig(r,key); T[x].h=sighash(key); T[x].orient=x<<(sA?1:0); }
  qsort(T,nA,sizeof(le),lcmp);
  for(u64 y=0;y<nB;y++){ i8 rb[2*MAXP], kb[128]; build_seq(DB,lofB,y,rb); full_sig(rb,kb); u64 h=sighash_comp(kb);
    u64 lo=0,hi=nA; while(lo<hi){u64 m=(lo+hi)/2; if(T[m].h<h) lo=m+1; else hi=m;}
    for(u64 i=lo;i<nA && T[i].h==h;i++){ build_seq(DA,lofA,T[i].orient,r);
      if(exact_pair(r,rb)){ npair++; printf("PAIR "); for(int j=0;j<L;j++) putchar('0'+r[j]); putchar(' '); for(int j=0;j<L;j++) putchar('0'+rb[j]); putchar('\n'); }
    }
  }
  free(T);
}

int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: mitm p n2A n2B\n"); return 1; }
  p=atoi(argv[1]); L=2*p; halfp=p/2; int h=(L+1)/3;
  if((L+1)%3!=0){ fprintf(stderr,"need L+1 divisible by 3\n"); return 1; }
  cnt[0]=h-1; cnt[1]=h; cnt[2]=h; PSDBND = 4.0*p+2.0 + 1e-6;
  int n2A=atoi(argv[2]), n2B=atoi(argv[3]);
  if((p-1)%3 || n2A+n2B!=2*(p-1)/3){ fprintf(stderr,"need n2A+n2B = 2(p-1)/3 = %d\n",2*(p-1)/3); return 1; }
  init_units();
  u64 nDA,nDB; u64 *DA=gen_D(n2A,1,&nDA), *DB=gen_D(n2B,0,&nDB);  // store=AGL, stream=shift
  fprintf(stderr,"p=%d case (%d,%d): store Dnecklaces=%llu stream Dnecklaces=%llu\n",p,n2A,n2B,(unsigned long long)nDA,(unsigned long long)nDB);
  mode=0; enum_side(DA,nDA);
  fprintf(stderr,"store: leaves(PSD ok)=%llu entries=%llu\n",(unsigned long long)nleaf,(unsigned long long)nST);
  qsort(ST,nST,sizeof(ent),ecmp);
  nleaf=0; mode=1; enum_side(DB,nDB);
  fprintf(stderr,"stream: leaves(PSD ok)=%llu ; pairs=%llu\n",(unsigned long long)nleaf,(unsigned long long)npair);
  return 0;
}
