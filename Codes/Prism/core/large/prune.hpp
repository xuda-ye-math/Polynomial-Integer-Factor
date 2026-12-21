// Necessary conditions on the last few integer row coefficients.
// T is lower triangular with T_ii=2^bits_i, U=TB, and UU^t >= diag(D).
// For z integral and y=z T^-1, a short zB must have sum D_i y_i^2 <= L.
// A depth or work limit means "possible". Only an empty exact search
// excludes an index as the last nonzero coefficient.
struct Suffix {
    const std::vector<Small>& T;
    const Ids& bits;
    const std::vector<__uint128_t>& D;
    std::vector<Z> numerator;
    Ids power;
    int top=0,remaining=4096;
    Suffix(const std::vector<Small>& t,const Ids& b,const std::vector<__uint128_t>& d)
        : T(t),bits(b),D(d),numerator(b.size()),power(b.size()) {}

    // The remaining budget is scaled by 2^(2*shift). Each y_j already
    // chosen has denominator 2^power[j] dividing 2^shift.
    bool possible(int i,slong shift,const Z& budget){
        if(i<0 || top-i>=24 || --remaining<0)return true;
        Z center,x,allow,radius,lo,hi,d;
        fmpz_set_uiui(d,ulong(D[i]>>64),ulong(D[i]));
        for(int j=i+1;j<=top;++j)if(T[j][i]){
            fmpz_mul_si(x,numerator[j],T[j][i]);
            fmpz_mul_2exp(x,x,shift-power[j]);
            fmpz_add(center,center,x);
        }
        fmpz_mul_2exp(allow,budget,2*bits[i]);
        fmpz_fdiv_q(radius,allow,d);fmpz_sqrt(radius,radius);
        fmpz_sub(lo,center,radius);fmpz_cdiv_q_2exp(lo,lo,shift);
        fmpz_add(hi,center,radius);fmpz_fdiv_q_2exp(hi,hi,shift);
        // z and -z have equal norm. At the top use z_i>=1.
        if(top==i && fmpz_sgn(lo)<=0)fmpz_one(lo);
        power[i]=shift+bits[i];
        for(;fmpz_cmp(lo,hi)<=0;fmpz_add_ui(lo,lo,1)){
            Z& a=numerator[i];
            fmpz_mul_2exp(a,lo,shift);fmpz_sub(a,a,center);
            fmpz_mul(x,a,a);fmpz_mul(x,x,d);fmpz_sub(x,allow,x);
            if(fmpz_sgn(x)<0)throw std::logic_error("invalid suffix interval");
            if(possible(i-1,power[i],x))return true;
        }
        return false;
    }
    int take(uint64_t bound){
        Z limit;fmpz_set_ui(limit,bound);
        for(top=int(bits.size())-1;top>=0;--top){
            if(__uint128_t(D[top])>(__uint128_t(bound)<<(2*bits[top])))continue;
            if(possible(top,0,limit))return top+1;
        }
        return 0;
    }
};
