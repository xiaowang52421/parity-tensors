// Segmented exact enumeration for the large-prime rows.
// This executable takes a list of even N on stdin. It has no file I/O.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <vector>
#include <cstdlib>
#include <stdexcept>
using i64 = std::int64_t;
using std::vector;

static void counts(i64 N) {
    if (N < 1024 || N%2 || N>(1LL<<31)) throw std::invalid_argument("even 1024 <= N <= 2^31");
    const int R = (int)std::sqrt((double)N);
    assert((i64)R*R<=N && (i64)(R+1)*(R+1)>N);
    vector<bool> small(R+1,true);
    vector<int> ps;
    for(int p=2;p<=R;++p) if(small[p]){
        ps.push_back(p);
        for(i64 j=(i64)p*p;j<=R;j+=p) small[j]=false;
    }
    const int seg=1<<17;
    vector<char> prime(seg);
    vector<int> rem(seg),sign(seg);
    vector<int> labels;
    labels.reserve((size_t)(N/(4*std::log((double)N))));
    int K=0,base=0,base_s=0,raw=0,rprime=0;
    for(i64 lo=N/3+1;lo<=N/2;lo+=seg) {
        const int b=(int)std::min<i64>(seg,N/2+1-lo);
        for(int i=0;i<b;++i) {
            prime[i]=1; rem[i]=(int)(lo+i); sign[i]=1;
        }
        for(int p:ps) {
            for(int i=(int)((N-lo)%p);i<b;i+=p) prime[i]=0;
        }
        for(int p:ps) {
            for(int i=(int)((p-lo%p)%p);i<b;i+=p) if(prime[i]) {
                do {rem[i]/=p; sign[i]*=-1;} while(rem[i]%p==0);
            }
        }
        for(int i=0;i<b;++i) if(prime[i]) {
            ++K;
            if(rem[i]>1) {
                assert(rem[i]>R);
                sign[i]*=-1;
                labels.push_back(sign[i]*rem[i]);
                rprime+=rem[i]==lo+i;
            } else { ++base; base_s+=sign[i]; }
            raw+=sign[i];
        }
    }
    std::sort(labels.begin(),labels.end(),[](int a,int b){return std::abs(a)<std::abs(b);});
    int isolated=0,U=std::abs(base_s),repeated=0,other=0;
    vector<vector<int>> hist(9,vector<int>(9));
    long double top=0,bot=0,ct=0,cb=0;
    auto record=[&](int k,int s) {
        assert(k>=std::abs(s) && (k+s)%2==0);
        long double v=std::pow((k+s)/2,2.L/3)+std::pow((k-s)/2,2.L/3);
        long double w=std::pow(k,2.L/3);
        i64 a=(int)std::cbrt(k);
        while(a*a*a<k) ++a;
        while(a>0 && (a-1)*(a-1)*(a-1)>=k) --a;
        assert(k==0 || (a-1)*(a-1)*(a-1)<k);
        top+=v; bot+=w; ct+=a*v; cb+=a*w;
    };
    record(base,base_s);
    for(size_t i=0;i<labels.size();) {
        int q=std::abs(labels[i]),s=0,k=0;
        while(i<labels.size() && std::abs(labels[i])==q) {
            s+=labels[i]>0?1:-1; ++k; ++i;
        }
        U+=std::abs(s); isolated+=k==1; repeated+=k>=2;
        if(k>=2 && k<=8) ++hist[k][(k+s)/2];
        else if(k>8) ++other;
        record(k,s);
    }
    assert((int)labels.size()+base==K && rprime<=isolated && isolated<=U && U<=K && (K-U)%2==0);
    std::cout<<N<<' '<<K<<' '<<raw<<' '<<rprime<<' '<<base<<' '<<base_s<<' '<<isolated
             <<' '<<U<<' '<<repeated<<' '<<other<<' '<<std::setprecision(15)
             <<(1.5L*std::log(top/bot))<<' '<<(1.5L*std::log(ct/cb))<<' '<<(top-bot);
    for(int k=2;k<=8;++k) for(int j=0;j<=k;++j) std::cout<<' '<<hist[k][j];
    std::cout<<std::endl;
}
int main(){
    i64 N;
    while(std::cin>>N) counts(N);
    if (!std::cin.eof()) throw std::runtime_error("expected integer input");
}
