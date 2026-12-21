// Small-field Euclidean division and squarefreeness tests.
// Included inside the anonymous namespace of finite.cpp.
struct Binary {
    std::vector<ulong> v;
    int degree=-1;
    explicit Binary(int n):v(1+(std::max(n,0)>>6)){}
    explicit Binary(const nmod_poly_struct* f):Binary(int(f->length)-1){
        degree=f->length-1;
        for(int i=0;i<=degree;++i)v[i>>6]|=(f->coeffs[i]&1)<<(i&63);
    }
    void set(int i){v[i>>6]|=1UL<<(i&63);degree=std::max(i,degree);}
    void trim(){
        int i=degree>>6;
        while(i>=0&&!v[i])--i;
        degree=i<0?-1:64*i+63-std::countl_zero(v[i]);
    }
    // Subtract X^s times b where the leading terms cancel.
    void subtract(const Binary& b,int s){
        const int words=(b.degree>>6)+1;
        const ulong* __restrict a=b.v.data();
        ulong* __restrict z=v.data()+(s>>6);
        const int t=s&63;
        if(t==0){
            for(int i=0;i<words;++i)z[i]^=a[i];
        }else{
            z[0]^=a[0]<<t;
            for(int i=1;i<words;++i)z[i]^=(a[i]<<t)|(a[i-1]>>(64-t));
            if((b.degree&63)+t>=64)z[words]^=a[words-1]>>(64-t);
        }
        trim();
    }
    void rem(const Binary& b,Binary* div=nullptr){
        if(b.degree<0)throw std::logic_error("zero binary divisor");
        while(degree>=b.degree){
            const int d=degree-b.degree;
            if(div)div->set(d);
            subtract(b,d);
        }
    }
    void put(nmod_poly_struct* f)const{
        nmod_poly_fit_length(f,degree+1);
        for(int i=0;i<=degree;++i)f->coeffs[i]=(v[i>>6]>>(i&63))&1;
        f->length=degree+1;
    }
    static Binary gcd(Binary a,Binary b){
        while(b.degree>=1){a.rem(b);std::swap(a,b);}
        return b.degree==0?std::move(b):std::move(a);
    }
    static bool squarefree(const nmod_poly_struct* f){
        // f = A^2 + X B^2, f' = B^2. The common divisor is trivial
        // precisely when A and B are coprime.
        Binary a(f->length/2),b(f->length/2);
        for(int j=0;j<f->length;++j)if(f->coeffs[j])((j&1)?b:a).set(j/2);
        return gcd(std::move(a),std::move(b)).degree==0;
    }
    static void frobenius(ModPoly& v,const ModPoly& u,const nmod_poly_struct* f){
        Binary a(int(u.a.length)*2);
        for(int j=0;j<u.a.length;++j)if(u.a.coeffs[j])a.set(j*2);
        a.rem(Binary(f));a.put(v);
    }
};

// For p<=127 the unreduced sum is at most p(p-1)<2^14.
// The high half of d*floor(2^16/p) underestimates d/p by less than 1.
struct Bytes {
    const unsigned p,recip;
    Buffer v;
    int degree;
    explicit Bytes(const nmod_poly_struct* f):p(f->mod.n),recip(65536/p),
        v(f->length),degree(f->length-1){
        for(int i=0;i<=degree;++i)v[i]=f->coeffs[i];
    }
    void put(nmod_poly_struct* f)const{
        nmod_poly_fit_length(f,degree+1);
        for(int i=0;i<=degree;++i)f->coeffs[i]=v[i];
        f->length=degree+1;
    }
    void trim(){while(degree>=0 && !v[degree])--degree;}
    inline void axpy(Byte* __restrict dst,const Byte* __restrict src,
                     int size,uint16_t c)const{
        const auto ip=uint16_t(recip),prime=uint16_t(p);
        for(int j=0;j<size;++j){
            uint16_t t=uint16_t(dst[j]+src[j]*c);
            uint16_t a=uint16_t((uint32_t(t)*ip)>>16);
            t=uint16_t(t-a*prime);
            dst[j]=Byte(t>=prime?t-prime:t);
        }
    }
    void rem(const Bytes& b){
        if(b.degree<0)throw std::logic_error("zero byte divisor");
        if(degree<b.degree)return;
        const unsigned inv=n_invmod(b.v[b.degree],p);
        while(degree>=b.degree){
            auto c=uint16_t(p-(v[degree]*inv)%p);
            axpy(v.data()+degree-b.degree,b.v.data(),b.degree,c);
            --degree;trim();
        }
    }
    void gcd(Bytes& b){
        while(b.degree>0){
            rem(b);v.swap(b.v);std::swap(degree,b.degree);
        }
        if(b.degree==0){
            if(v.empty())v.push_back(1);
            v[0]=1;degree=0;
        }
        else if(degree>=0){
            const auto inv=n_invmod(v[degree],p);
            for(int i=0;i<=degree;++i)v[i]=v[i]*inv%p;
        }
    }
};

// A repeated nonzero root is detected by f(a)=a*f'(a)=0. Fold degrees
// modulo p-1 first. Missing this cheap test only costs another gcd.
static bool simple_points(const nmod_poly_struct* f){
    const unsigned p=f->mod.n;
    if(f->length<2)return f->length>0;
    if(!f->coeffs[0] && !f->coeffs[1])return false;
    if(f->length<128||p>127)return true;
    ulong val[128]{},der[128]{};
    for(slong i=0;i<f->length;++i){
        auto j=i%(p-1);
        val[j]+=f->coeffs[i];der[j]+=f->coeffs[i]*i;
    }
    for(unsigned a=1;a<p;++a){
        ulong y=0,t=0,w=1;
        for(unsigned j=0;j<p-1;++j){
            y+=val[j]*w;t+=der[j]*w;w=(w*a)%p;
        }
        if(y%p==0&&t%p==0)return false;
    }
    return true;
}
