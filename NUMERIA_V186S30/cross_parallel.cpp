// Exact integer products for candidate coordinates. No floating point.
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <stdexcept>
int main(){
  std::ios::sync_with_stdio(false); std::cin.tie(nullptr);
  int n,m;if(!(std::cin>>n>>m)||n<1||m<1||n>1000||m>1000) return 1;
  std::vector<mpz_class> r(n*n),ar(n*n),c(n*m),e(n*m);
  for(int k=0;k<n;++k)for(int i=k;i<n;++i){if(!(std::cin>>r[k*n+i]))return 2; ar[k*n+i]=abs(r[k*n+i]);}
  for(int k=0;k<n*m;++k){if(!(std::cin>>c[k]>>e[k])||e[k]<0)return 3;}
  std::string extra;if(std::cin>>extra)return 4;
  std::vector<mpz_class> sums(n*m), errors(n*m);
  #pragma omp parallel for schedule(dynamic,4)
  for(int i=0;i<n;++i)for(int j=0;j<m;++j){mpz_class s=0,t=0;
    for(int k=0;k<=i;++k){mpz_addmul(s.get_mpz_t(),r[k*n+i].get_mpz_t(),c[k*m+j].get_mpz_t());mpz_addmul(t.get_mpz_t(),ar[k*n+i].get_mpz_t(),e[k*m+j].get_mpz_t());}
    sums[i*m+j]=s; errors[i*m+j]=t;
  }
  for(int k=0;k<n*m;++k)std::cout<<sums[k]<<' '<<errors[k]<<'\n';
  return 0;
}
