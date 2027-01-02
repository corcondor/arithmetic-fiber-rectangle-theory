// Nonnegative binary numbers n*2^e with 63 significant bits.
// No hardware floating point. One global rounding direction per pass.
using Word = unsigned long;
using Wide = __uint128_t;
constexpr Word one=Word(1)<<62;
static bool upper;
struct Real{
    Word n=0;
    int e=0;
    Real()=default;
    Real(int x) {
        assert(x>=0);
        if(!x)return;
        int s=__builtin_clzl(Word(x))-1;
        n=Word(x)<<s;e=-s;
    }
    static Real make(Word a,int b){
        assert(one<=a && a<=2*one);
        Real x;
        if(a==2*one){a=one;b++;}
        x.n=a;x.e=b;
        return x;
    }
    static Real fromZ(const Z &a,int b,bool up){
        if(a==0)return Real();
        assert(a>0);
        int s=int(mpz_sizeinbase(a.get_mpz_t(),2))-63;
        Z t;
        if(s>0) {
            t=a>>s;
            if(up&& !mpz_divisible_2exp_p(a.get_mpz_t(),s))t++;
        } else t=a<<(-s);
        return make(t.get_ui(),b+s);
    }
    static Real frac(const Z& q,const Z& d,bool up){
        Z a=q<<384;
        if(up)a+=d-1;
        return fromZ(a/d,-384,up);
    }
    Z fixed(bool up)const{
        int s=e+192;
        if(s>=0)return Z(n)<<s;
        if(up)return -((-Z(n))>>(-s));
        return Z(n)>>(-s);
    }
    Real shift(int s)const{Real x=*this;x.e+=s;return x;}
    void operator+=(Real y){
        if(!y.n)return;
        if(!n){*this=y;return;}
        if(e<y.e)swap(*this,y);
        int s=min(63,e-y.e);
        Word a=n+(y.n>>s);
        bool lost=(y.n&((Word(1)<<s)-1))!=0;
        if(a>=2*one){lost|=(a&1);a>>=1;e++;}
        *this=make(a+(upper&&lost),e);
    }
    Real operator*(Real y)const{
        if(!n||!y.n)return Real();
        Wide w=Wide(n)*y.n;
        int s=62+int(w>>125);
        return make(Word(w>>s)+(upper && (w&((Wide(1)<<s)-1))),e+y.e+s);
    }
    Real operator/(int d)const{
        assert(d>0);
        if(!n)return Real();
        int s=63-__builtin_clzl(Word(d));
        if(n<(Word(d)<<(62-s)))s++;
        Wide a=Wide(n)<<s;
        return make(Word((a+(upper?d-1:0))/d),e-s);
    }
    void operator/=(int d){*this=*this/d;}
};
