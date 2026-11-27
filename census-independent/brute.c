// brute.c -- INDEPENDENT uncompressed brute-force census of ternary Legendre pairs.
// No compression of any kind: every length-l sequence with composition (h-1,h,h),
// h=(l+1)/3, over symbols (0,1,2) is generated, its exact PAF signature computed, and
// all complementary pairs are joined by sort-and-binary-search.  Only for small l
// (used to validate the compression math used by mitm.c, which does NOT share code).
//
// PAF(X,s) = sum_j w^{(r_j - r_{j+s}) mod 3}, written in the basis x + y*w as
// (n0-n2, n1-n2) where n_d = #{j : (r_j - r_{j+s}) mod 3 == d}.  A Legendre pair needs
// PAF_A(s)+PAF_B(s) = -2 = (-2,0) for every s=1..l-1, i.e. for B the signature must be
// the exact complement  (-2-(n0-n2)_A, -(n1-n2)_A).
//
// Writes "A B" digit strings to stdout (A with r[0]=0 pinned to cut shift-copies of A;
// B over all rotations) -- reduced to classes afterwards by ../src/canon.py.
//
// usage: brute l            -> all pairs, A pinned r[0]=0
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
typedef int8_t i8;

static int L, HALF;
static int comp[3];           // composition counts for symbols 0,1,2

// signature packed into bytes: 2*(L-1) signed bytes.  We store a 64-bit FNV hash of it
// for the join, and keep the packed sequence to recompute/verify exactly.
typedef struct { u64 h; u64 seq; } ent;
static ent *T; static u64 nT = 0, cap = 0;

static void sig_of(const i8 *r, i8 *key){           // key has 2*(L-1) entries
  for(int s=1;s<L;s++){
    int n[3]={0,0,0};
    for(int j=0;j<L;j++) n[((r[j]-r[(j+s)%L])%3+3)%3]++;
    key[2*(s-1)]   = (i8)(n[0]-n[2]);
    key[2*(s-1)+1] = (i8)(n[1]-n[2]);
  }
}
static u64 fnv(const i8 *key, int n){
  u64 h=1469598103934665603ULL;
  for(int i=0;i<n;i++){ h ^= (u64)(uint8_t)key[i]; h *= 1099511628211ULL; }
  return h;
}
// complement hash: key_B(i) such that key_A+key_B = (-2,0) repeated.
static u64 fnv_comp(const i8 *keyA, int n){
  i8 cb[256];
  for(int i=0;i<n;i++){ int t = keyA[i]; cb[i] = (i8)( (i&1)? (0 - t) : (-2 - t) ); }
  return fnv(cb,n);
}

static i8 r[64]; static int cnt[3];
static u64 packseq(const i8 *s){ u64 v=0; for(int j=0;j<L;j++) v |= (u64)s[j]<<(2*j); return v; }
static void unpackseq(u64 v, i8 *s){ for(int j=0;j<L;j++) s[j]=(v>>(2*j))&3; }

static void gen(int j){
  if(j==L){
    i8 key[256]; sig_of(r,key);
    if(nT==cap){ cap = cap? cap*2 : (1u<<20); T = realloc(T, cap*sizeof(ent)); }
    T[nT].h = fnv(key, 2*(L-1)); T[nT].seq = packseq(r); nT++;
    return;
  }
  for(int c=0;c<3;c++) if(cnt[c]){ cnt[c]--; r[j]=c; gen(j+1); cnt[c]++; }
}
static int cmpent(const void*a,const void*b){ u64 x=((const ent*)a)->h,y=((const ent*)b)->h; return x<y?-1:x>y; }

// exact full re-check of a candidate pair (guards against FNV collisions)
static int is_pair(const i8*a,const i8*b){
  for(int s=1;s<L;s++){
    int na[3]={0,0,0}, nb[3]={0,0,0};
    for(int j=0;j<L;j++){ na[((a[j]-a[(j+s)%L])%3+3)%3]++; nb[((b[j]-b[(j+s)%L])%3+3)%3]++; }
    if( (na[0]-na[2])+(nb[0]-nb[2]) != -2 ) return 0;
    if( (na[1]-na[2])+(nb[1]-nb[2]) != 0  ) return 0;
  }
  return 1;
}

int main(int argc,char**argv){
  if(argc<2){ fprintf(stderr,"usage: brute l\n"); return 1; }
  L=atoi(argv[1]); HALF=L/2;
  if(L%3!=2){ fprintf(stderr,"need l == 2 (mod 3) for composition (h-1,h,h)\n"); return 1; }
  int h=(L+1)/3; comp[0]=h-1; comp[1]=h; comp[2]=h;
  cnt[0]=comp[0]; cnt[1]=comp[1]; cnt[2]=comp[2];
  gen(0);
  fprintf(stderr,"l=%d sequences=%llu\n",L,(unsigned long long)nT);
  qsort(T,nT,sizeof(ent),cmpent);
  u64 npairs=0;
  i8 a[64],b[64],key[256];
  for(u64 i=0;i<nT;i++){
    unpackseq(T[i].seq,a);
    if(a[0]!=0) continue;                 // pin r[0]=0 for A (cuts shift-copies of A)
    sig_of(a,key);
    u64 hc = fnv_comp(key, 2*(L-1));
    u64 lo=0,hi=nT; while(lo<hi){ u64 m=(lo+hi)/2; if(T[m].h<hc) lo=m+1; else hi=m; }
    for(u64 k=lo;k<nT && T[k].h==hc;k++){
      unpackseq(T[k].seq,b);
      if(is_pair(a,b)){
        npairs++;
        for(int j=0;j<L;j++) putchar('0'+a[j]); putchar(' ');
        for(int j=0;j<L;j++) putchar('0'+b[j]); putchar('\n');
      }
    }
  }
  fprintf(stderr,"l=%d pairs(A pinned r0=0)=%llu\n",L,(unsigned long long)npairs);
  return 0;
}
