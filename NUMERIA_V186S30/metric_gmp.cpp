// Exact endpoint arithmetic. Parallel workers write distinct output cells.
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <algorithm>
int main(){
 std::ios::sync_with_stdio(false);std::cin.tie(nullptr);int n,m,mode;
 if(!(std::cin>>mode>>n>>m)||n<1||m<1||n>1000||m>1000)return 1;
 std::vector<mpz_class>a(n*n),aa(n*n),z(n*m),w(n*m);
 if(mode==0){for(int i=0;i<n;++i)for(int k=i;k<n;++k){if(!(std::cin>>a[i*n+k]))return 2;aa[i*n+k]=abs(a[i*n+k]);}}
 else if(mode!=1)return 2;
 for(int i=0;i<n*m;++i)if(!(std::cin>>z[i]>>w[i])||w[i]<0)return 3;
 std::string extra;if(std::cin>>extra)return 4;
 if(mode==0){std::vector<mpz_class>l(n*m),h(n*m);
 #pragma omp parallel for schedule(dynamic,2)
 for(int i=0;i<n;++i)for(int j=0;j<m;++j){mpz_class s=0,t=0;for(int k=i;k<n;++k){mpz_addmul(s.get_mpz_t(),a[i*n+k].get_mpz_t(),z[k*m+j].get_mpz_t());mpz_addmul(t.get_mpz_t(),aa[i*n+k].get_mpz_t(),w[k*m+j].get_mpz_t());}l[i*m+j]=s-t;h[i*m+j]=s+t;}
 for(int i=0;i<n*m;++i)std::cout<<l[i]<<' '<<h[i]<<'\n';
 }else{std::vector<mpz_class>lo(n*m),hi(n*m),l(m*m),h(m*m);
 for(int k=0;k<n*m;++k){lo[k]=z[k]-w[k];hi[k]=z[k]+w[k];}
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<m;++i)for(int j=i;j<m;++j){mpz_class s=0,t=0,x,y,q,r,mn,mx;for(int k=0;k<n;++k){int u=k*m+i,v=k*m+j;const auto &a=lo[u],&b=hi[u],&c=lo[v],&d=hi[v];
 if(i==j){x=a*a;r=b*b;mn=(a<=0&&b>=0)?mpz_class(0):std::min(x,r);mx=std::max(x,r);}
 else{x=a*c;y=a*d;q=b*c;r=b*d;mn=std::min(std::min(x,y),std::min(q,r));mx=std::max(std::max(x,y),std::max(q,r));}s+=mn;t+=mx;}
 l[i*m+j]=s;h[i*m+j]=t;}
 for(int i=0;i<m;++i)for(int j=i;j<m;++j)std::cout<<l[i*m+j]<<' '<<h[i*m+j]<<'\n';
 }return 0;}
