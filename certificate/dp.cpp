#include <bits/stdc++.h>
using namespace std;
using i64=long long; using I=__int128_t;
const i64 Q=100000000000000LL;
int main(int argc,char**argv){
 int N=atoi(argv[1]), E=atoi(argv[2]),Umax=atoi(argv[3])*N, M=atoi(argv[4]);
 // R0 is the lower bound on log(g)/log(S), in units 1/N.
 int R0=atoi(argv[5]), K=atoi(argv[6]), Cap=atoi(argv[7]);
 vector<i64> pw; i64 zz; ifstream fi("powers.txt");while(fi>>zz)pw.push_back(zz);
 // b = 9/40 * eta*(1-eta)
 const i64 bn=9LL*E*(1000-E),bd=40LL*1000*1000;
 int O=N+R0, Xmax=2*Umax+3*N;
 vector<i64> vr(Xmax+2),vn(Xmax+2),pr(Xmax+3),pn(Xmax+3),tr(Xmax+3),tn(Xmax+3),rr(Xmax+2),rn(Xmax+2);
 auto reward=[&](int u,int v,int x,int m){
  int g=N+(m-2)*v-u-1, s=g+x;
  I num=I(g)*s*bd+I(E)*x*s*(bd/1000)-I(bn)*x*x;
  i64 r=(I(pw[s])*num)/(I(N)*s*bd);
  if(K){
    // z = min((R0+u)/N, Cap/1000 * (g+x)/N)
    int z1000=min(1000*(R0+u),Cap*s);
    int c=(z1000+999)/1000; // round up only in the lower power factor
    i64 bon=I(pw[c])*z1000/(1000*N);
    r+=I(K)*bon/1000;
  }
  return r;
 };
 i64 total=0;
 for(int u=N;u<Umax;u++){
   for(int v=u+1;v<=u+N-1;v++){
     int B=u+v+2-N; int H=B+N;
     fill(vr.begin()+v,vr.begin()+H+1,0);fill(vn.begin()+v,vn.begin()+H+1,0);
     auto readynow=[&](int x,int m){
        if(u+1<=O)return true;
        if(x+1>u+O)return false;
        // first q and m-2 extra candidates, upper bound by current x
        return (O+u-v-1)+(m-2)*(O+u-x-1)>=u+1-O;
     };
     for(int m=M;m>=2;m--){
        if(m<M){
          pr[v]=pn[v]=tr[v]=tn[v]=0;
          for(int y=v+1;y<=H;y++){
             auto val=readynow(y,m+1)?vr[y]:vn[y];
             pr[y]=pr[y-1]+vr[y]/(1LL*y*(y+1));
             pn[y]=pn[y-1]+val/(1LL*y*(y+1));
             tr[y]=tr[y-1]+(y>=B?Q/(1LL*y*(y+1)):0);
             tn[y]=tn[y-1]+(y>=B&&readynow(y,m+1)?Q/(1LL*y*(y+1)):0);
          }
        }
        for(int x=v;x<=H;x++){
           if(x>=B && m>=3)rr[x]=reward(u,v,x,m);
           else if(m<M){
              int h=min(H,x+N-1);
              rr[x]=h>x?x*(pr[h]-pr[x]):0;
              if(m>=3 && h>x)rr[x]+=I(x)*(tr[h]-tr[x])*55*(x-v)/(100*N);
           }else rr[x]=0;
           if(m<M && x+1<=u+O){
              int h=min(H,x+N-1);
              rn[x]=h>x?x*(pn[h]-pn[x]):0;
              if(m>=3 && h>x)rn[x]+=I(x)*(tn[h]-tn[x])*55*(x-v)/(100*N);
           }else rn[x]=0;
        }
        swap(vr,rr);swap(vn,rn);
     }
     i64 val=readynow(v,2)?vr[v]:vn[v];
     total+=I(N)*val/(1LL*(u+1)*v*(v+1));
   }
 }
 cout<<N<<" "<<E<<" "<<R0<<" "<<K<<" "<<Cap<<" "<<total<<" "<<fixed<<setprecision(12)<<double(total)/Q<<"\n";
}
