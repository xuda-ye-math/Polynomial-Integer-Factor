#include "batch.hpp"
#include <numeric>

namespace sp::large {
namespace {
// Candidate generation only. Initial rows are the pure moduli and then
// the rows (2^w e_i, a_i). They have an explicit Gram-Schmidt system.
// The row operations use unsigned wraparound. No floating-point result
// or claim about the sequence of row operations is trusted by verify().
using Row=std::vector<uint64_t>;
using Real=std::vector<double>;
using Small=std::vector<int32_t>;
#include "prune.hpp"
struct ShortBasis {
    const int r,k,m,s,w;
    std::vector<Row> B,A;
    std::vector<Real> mu;
    Real norm;
    int swaps=0;
    bool fresh=true;
    ShortBasis(const Columns& cols,int precision,int weight):
        r(cols.front().size()),k(cols.size()),m(r+k),s(precision),w(weight),
        B(m,Row(m)),A(r,Row(k)),mu(m,Real(m)),norm(m){
        for(int i=0;i<k;++i){B[i][r+i]=1ULL<<s;norm[i]=std::ldexp(1.,2*s);}
        for(int i=0;i<r;++i){
            B[k+i][i]=1ULL<<w;norm[k+i]=std::ldexp(1.,2*w);
            for(int a=0;a<k;++a){
                int64_t x=int64_t(fmpz_get_ui(cols[a][i]));
                if(x>=(1LL<<(s-1)))x-=1LL<<s;
                A[i][a]=B[k+i][r+a]=uint64_t(x);
                mu[k+i][a]=std::ldexp(double(x),-s);
            }
        }
    }
    bool shorten(int i,int j){
        double z=mu[i][j];
        if(std::abs(z)<=0.51)return true;
        if(!(std::abs(z)<0x1p52))return false;
        const double t=std::nearbyint(z);
        const uint64_t c=uint64_t(int64_t(t));
        for(int a=0;a<j;++a)mu[i][a]-=t*mu[j][a];
        mu[i][j]-=t;
        if(c==1){for(int a=0;a<m;++a)B[i][a]-=B[j][a];}
        else if(c==UINT64_MAX){for(int a=0;a<m;++a)B[i][a]+=B[j][a];}
        else{for(int a=0;a<m;++a)B[i][a]-=c*B[j][a];}
        return true;
    }
    bool reduce(double delta){
        // While the row h has not entered the active prefix, its component
        // in that prefix lies in the k modulus directions. Update their
        // projections instead of modifying every untouched row after a swap.
        const bool lazy=fresh && active.schedule;
        fresh=false;
        std::vector<Real> pending;
        int reached=lazy?k:m;
        if(lazy){
            pending.assign(m,Real(k));
            for(int j=0;j<k;++j)pending[j][j]=1.;
        }
        int i=1;
        while(i<m){
            if(i==reached){
                Real row(k);
                for(int a=0;a<k;++a)row[a]=mu[i][a];
                for(int a=0;a<i;++a)
                    mu[i][a]=std::inner_product(row.begin(),row.end(),pending[a].begin(),0.);
                ++reached;
            }
            const int j=i-1;
            if(!shorten(i,j))return false;
            const double a=mu[i][j],b=norm[i]+a*a*norm[j];
            if(!(b>0 && std::isfinite(b)))return false;
            if(b<delta*norm[j]){
                if(++swaps>m*m*24)return false;
                const double c=norm[j]/b,d=a*c;
                norm[i]*=c;norm[j]=b;
                B[i].swap(B[j]);
                for(int l=0;l<j;++l)std::swap(mu[i][l],mu[j][l]);
                mu[i][j]=d;
                for(int h=i+1;h<reached;++h){
                    const double e=mu[h][j]-a*mu[h][i];
                    mu[h][j]=mu[h][i]+d*e;
                    mu[h][i]=e;
                }
                if(reached<m){
                    double* __restrict f=pending[j].data();
                    double* __restrict g=pending[i].data();
                    for(int h=0;h<k;++h){
                        const double e=f[h]-a*g[h];
                        f[h]=g[h]+d*e;
                        g[h]=e;
                    }
                }
                if(i>1)--i;
            }else{
                for(int h=i-2;h>=0;--h)if(!shorten(i,h))return false;
                ++i;
            }
        }
        return true;
    }
    bool member()const{
        const auto mask=(1ULL<<(s+w))-1;
        for(int i=0;i<m;++i){
            for(int j=0;j<r;++j)if(B[i][j]&((1ULL<<w)-1))return false;
            for(int l=0;l<k;++l){
                uint64_t z=0-(B[i][r+l]<<w);
                for(int j=0;j<r;++j)z+=B[i][j]*A[j][l];
                if(z&mask)return false;
            }
        }
        return true;
    }
    // Guess a triangular transformation by orthogonalizing over R. Every
    // entry used in the proof below is recomputed using integers.
    bool guess(std::vector<Real>& T,std::vector<Small>& Y,Ids& bits,int precision){
        std::vector<Real> q(m,Real(m));
        for(int i=0;i<m;++i){
            T[i][i]=1;
            for(int j=0;j<m;++j){
                int64_t v=std::bit_cast<int64_t>(B[i][j]);
                if(v<-(1<<24)||v>(1<<24))return false;
                q[i][j]=double(v);Y[i][j]=int32_t(v);
            }
            for(int j=0;j<i;++j){
                double c=std::inner_product(q[i].begin(),q[i].end(),q[j].begin(),0.)/norm[j];
                mu[i][j]=c;
                for(int a=0;a<m;++a)q[i][a]-=c*q[j][a];
                for(int a=0;a<=j;++a)T[i][a]-=c*T[j][a];
            }
            norm[i]=std::inner_product(q[i].begin(),q[i].end(),q[i].begin(),0.);
            if(!(norm[i]>1e-8&&std::isfinite(norm[i])))return false;
            // Scale rows independently. A long vector should not reduce
            // the precision available for the orthogonalization of a short one.
            double peak=1,coeff=1;
            for(double x:q[i])peak=std::max(peak,std::abs(x));
            for(double x:T[i])coeff=std::max(coeff,std::abs(x));
            bits[i]=std::clamp(std::min(precision-1-std::ilogb(peak),29-std::ilogb(coeff)),0,29);
        }
        return true;
    }
    // Return the length of a certified prefix, or -1 on failure.
    //
    // U=T B where T is integral lower triangular with diagonal Q_i.
    // Subtract upward-rounded weighted off-diagonal row sums from
    // the diagonal of U U^t. Positive remainders D_i imply
    // full rank and U U^t >= diag(D_i). The product of squared lengths
    // bounds det(U)^2. Membership and index < 2 certify the entire basis.
    int verify(uint64_t bound){
        if(!member())return -1;
        if(m>=116 && active.proof>=7)return certify<int64_t,__int128_t,41>(bound);
        return certify<int32_t,int64_t,26>(bound);
    }
    template<class Unit,class Wide,int precision>
    int certify(uint64_t bound){
        std::vector<Real> T(m,Real(m));
        std::vector<Small> Y(m,Small(m)),integral(m,Small(m));
        std::vector<std::vector<Unit>> U(m,std::vector<Unit>(m));
        Ids bits(m);
        if(!guess(T,Y,bits,precision))return -2;
        // |Y_ij|<=2^24, |T_ij|<=2^30 and m<=256 imply a sum <=2^62.
        std::vector<int64_t> v(m);
        for(int i=0;i<m;++i){
          for(;;){
            const int64_t Q=1LL<<bits[i];
            std::fill(v.begin(),v.end(),0);
            for(int j=0;j<=i;++j){
                double g=std::nearbyint(T[i][j]*Q);
                if(!(std::abs(g)<=0x1p30))return -3;
                int64_t t=j==i?Q:int64_t(g);
                integral[i][j]=int32_t(t);
                for(int a=0;a<m;++a)v[a]+=t*Y[j][a];
            }
            if(std::any_of(v.begin(),v.end(),[](int64_t x){return std::abs(x)>=(1LL<<precision);})){
                if(!bits[i])return -4;
                --bits[i];continue;
            }
            for(int a=0;a<m;++a)U[i][a]=Unit(v[a]);
            break;
          }
        }
        // Inner products have magnitude below 2^60 or 2^90.
        auto inner=[&](int i,int j){
            Wide d=0;
            for(int a=0;a<m;++a)d+=Wide(U[i][a])*U[j][a];
            return d;
        };
        Z product(1),diag;
        std::vector<__uint128_t> D(m);
        std::vector<int> scale(m);
        // Use weights 2^(-floor(log2 ||U_i||)). Rounding the product
        // upward maintains the bound even where row scales differ.
        auto weighted=[](__uint128_t a,int shift)->__uint128_t{
            if(shift>0)return (a>(~__uint128_t(0)>>shift))?~__uint128_t(0):a<<shift;
            if(!shift)return a;
            return (a>>(-shift))+bool(a&((__uint128_t(1)<<(-shift))-1));
        };
        for(int i=0;i<m;++i){
            D[i]=inner(i,i);
            if(!D[i])return -5;
            fmpz_set_uiui(diag,ulong(D[i]>>64),ulong(D[i]));
            if(active.proof>=7)scale[i]=(diag.bits()-1)/2;
            fmpz_mul(product,product,diag);
            for(int j=0;j<i;++j){
                Wide b=inner(i,j);
                __uint128_t a=b<0?-b:b;
                __uint128_t x=weighted(a,scale[i]-scale[j]);
                __uint128_t y=weighted(a,scale[j]-scale[i]);
                if(D[i]<=x || D[j]<=y)return -6;
                D[i]-=x;D[j]-=y;
            }
        }
        if(product.bits()>2*(std::accumulate(bits.begin(),bits.end(),0)+k*s+r*w)+2)return -7;
        int take=0;
        for(int i=0;i<m;++i)if(__uint128_t(D[i])<=(__uint128_t(bound)<<(2*bits[i])))take=i+1;
        if(active.proof>=7 && take>=r/2)return Suffix(integral,bits,D).take(bound);
        return take;
    }
    Groups classes(int take)const{
        Groups parts;
        for(int j=0;j<r;++j){
            auto same=[&](const Ids& row){
                for(int i=0;i<take;++i)if(B[i][j]!=B[i][row.front()])return false;
                return true;
            };
            auto p=std::find_if(parts.begin(),parts.end(),same);
            if(p==parts.end())parts.push_back({j});
            else p->push_back(j);
        }
        return parts;
    }
};
}

// The long single-column version uses rounded slices. If the original
// sum is within floor(h/2) modulo 2^s, an additional rounding at shift
// t costs at most h/2 + floor(h/2)/2^t; we choose t large enough for
// this to have the same integer floor. At shift zero nothing is rounded.
static Groups compact(const Columns& in,slong s,bool asymmetric,Run& run,int shorter){
    if(in.empty())return {};
    int r=in.front().size();
    if(r<2||r>240||s<12||s>4096)return {};
    int w=std::clamp(run.conf.weight,0,8);
    int width=active.proof==2?40:active.proof==3?32:active.proof==4?50:
              active.proof==5?52:active.proof==6?26:46;
    if(active.proof==7)width=r<68?50:r<105?46:r<115?42:40;
    if(active.proof>=9)width=active.proof==9?36:active.proof==10?32:39;
    if(shorter)width=shorter;
    Columns sliced;
    if(s>52){
        if(in.size()!=1)return {};
        int k=(s+width-1)/width;
        if(r+k>256)return {};
        width=s/k;
        sliced.resize(k,Column(r));
        for(int j=0;j<k;++j){
            slong shift=width*j;
            if(shift && (shift<=slong(std::bit_width(ulong(r)))))return {};
            for(int i=0;i<r;++i){
                auto& x=sliced[j][i];
                if(!shift)fmpz_set(x,in[0][i]);
                else{
                    fmpz_fdiv_q_2exp(x,in[0][i],shift-1);
                    fmpz_add_ui(x,x,1);fmpz_fdiv_q_2exp(x,x,1);
                }
                fmpz_fdiv_r_2exp(x,x,width);
            }
        }
    }else width=s;
    const Columns& cols=sliced.empty()?in:sliced;
    int k=cols.size();
    if(k+r>256||k<1 || int64_t(width)+w>=64)return {};
    int len=asymmetric?r:r/2;
    uint64_t bound=(uint64_t(len)<<(2*w))+uint64_t(k)*(len/2)*(len/2);
    auto start=run.tick();
    ShortBasis b(cols,width,w);
    bool ok=b.reduce(run.conf.delta);
    if(run.conf.detailed)trace.lll_ns+=slong(now()-start);
    if(std::getenv("PRISM_TRACE_REDUCE"))fprintf(stderr,"LLL fast seed=%lu leaves=%ld bits=%ld\n",(ulong)run.conf.seed,(slong)r,(slong)width);
    ++run.st.lll;++trace.fast;
    int take=-8;
    for(int pass=0;ok&&pass<2;++pass){
        start=run.tick();
        take=b.verify(bound);
        if(run.conf.detailed)trace.proof_ns+=slong(now()-start);
        if(pass || (take>=0&&take<r/2) || (take<0 && take>=-2))break;
        // A full QR pass in verify also refreshes the working Gram-Schmidt
        // data. Retry the last swaps if a noisy update left a very short
        // vector near the end. Verification starts from scratch.
        start=run.tick();
        ok=b.reduce(std::max(.96,run.conf.delta));
        if(run.conf.detailed)trace.lll_ns+=slong(now()-start);
        if(!ok)take=-8;
    }
    trace.swaps+=b.swaps;
    if(take<0){++trace.failed;trace.fault=-take;return {};}
    trace.last_rank=take;
    if(!trace.batches)trace.first_rank=take;
    ++trace.batches;
    trace.width=width;
    return b.classes(take);
}

Groups fast_rows(const Columns& in,slong s,bool asymmetric,Run& run){
    auto result=compact(in,s,asymmetric,run,0);
    // Narrower slices sometimes avoid loss of precision while generating
    // a candidate. The second basis must pass the same integer proof.
    if(result.empty() && in.size()==1 && in.front().size()>=90 &&
       active.proof==7 && s>52 && !run.expired())
        return compact(in,s,asymmetric,run,36);
    return result;
}
}
