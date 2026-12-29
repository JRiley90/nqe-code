#include <bits/stdc++.h>
using namespace std; using ll=long long; using i128=__int128_t;
struct Pt{int x,y;};
ll det(Pt a,Pt b,Pt c){return (ll)(b.x-a.x)*(c.y-a.y)-(ll)(b.y-a.y)*(c.x-a.x);} // affine determinant
ll det3(array<ll,3>a,array<ll,3>b,array<ll,3>c){return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
ll gcdv(vector<ll> v){ll g=0;for(ll x:v)g=gcd(g,llabs(x));return g;}
struct Rec{ll num=0,den=1,s=0;vector<int> ids;vector<ll>w;};
bool greaterRec(ll num,ll den,const Rec&r){return (i128)num*r.den>(i128)r.num*den;}
int main(int argc,char**argv){int N=atoi(argv[1]);vector<Pt>P;for(int i=0;i<=N;i++)for(int j=0;j<=N-i;j++)P.push_back({i,j});int m=P.size();vector<ll>Q(m);for(int i=0;i<m;i++){ll x=P[i].x,y=P[i].y;Q[i]=-x*x+x*y+y*y;}
Rec best4,best3;ll n4=0,n4rank=0,n4nonmin=0,n4above=0,n3=0,n3above=0;
for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++)for(int d=c+1;d<m;d++){
 vector<int> ids={a,b,c,d}; vector<array<ll,3>> z;for(int i:ids)z.push_back({1,P[i].x,P[i].y});vector<ll>w(4);
 for(int k=0;k<4;k++){vector<array<ll,3>>t;for(int j=0;j<4;j++)if(j!=k)t.push_back(z[j]);w[k]=(k%2?-1:1)*det3(t[0],t[1],t[2]);}
 if(count_if(w.begin(),w.end(),[](ll x){return x!=0;})==0)continue;n4rank++;
 if(any_of(w.begin(),w.end(),[](ll x){return x==0;})){n4nonmin++;continue;}
 ll g=gcdv(w);for(auto &x:w)x/=g;if(w[0]<0)for(auto &x:w)x=-x;
 ll den=0,s=0;for(int k=0;k<4;k++){den+=llabs(w[k]);s+=w[k]*Q[ids[k]];}ll num=2*llabs(s);n4++;if((i128)num*4>(i128)den*N*N)n4above++;
 if(greaterRec(num,den*N*N,best4)){best4={num,den*N*N,s,ids,w};}
}
for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++){
 if(det(P[a],P[b],P[c])!=0)continue;vector<int>ids={a,b,c};vector<ll>co={P[a].x,P[b].x,P[c].x};if(co[0]==co[1]&&co[1]==co[2])co={P[a].y,P[b].y,P[c].y};vector<ll>w={co[1]-co[2],co[2]-co[0],co[0]-co[1]};if(gcdv(w)==0)continue;ll g=gcdv(w);for(auto &x:w)x/=g;if(w[0]<0)for(auto &x:w)x=-x;ll den=0,s=0;for(int k=0;k<3;k++){den+=llabs(w[k]);s+=w[k]*Q[ids[k]];}ll num=2*llabs(s);n3++;if((i128)num*4>(i128)den*N*N)n3above++;if(greaterRec(num,den*N*N,best3))best3={num,den*N*N,s,ids,w};}
Rec r=greaterRec(best4.num,best4.den,best3)?best4:best3;
auto frac=[&](ll x,ll den){ll g=gcd(llabs(x),den);return to_string(x/g)+"/"+to_string(den/g);};
cout<<"N="<<N<<" points="<<m<<" rank3_four_subsets="<<n4rank<<" nonminimal_skipped="<<n4nonmin<<" minimal_four_circuits="<<n4<<" four_above_1_4="<<n4above<<" collinear_triples="<<n3<<" triple_above_1_4="<<n3above<<"\n";
cout<<"best="<<frac(r.num,r.den)<<" weightedQ_scaled="<<r.s<<" sumAbsWeights=";ll denw=0;for(ll x:r.w)denw+=llabs(x);cout<<denw<<" support="<<r.ids.size()<<"\npoints=";for(int i:r.ids)cout<<" ("<<P[i].x<<"/"<<N<<","<<P[i].y<<"/"<<N<<")";cout<<"\nweights=";for(ll x:r.w)cout<<" "<<x;cout<<"\n";
}
