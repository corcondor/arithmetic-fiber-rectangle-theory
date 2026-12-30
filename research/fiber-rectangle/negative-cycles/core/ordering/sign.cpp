// Interval checks for a four-row parity exchange.
// Original questions by Yuta Shibahara (corcondor).
// Joint work by Yuta Shibahara and AI. Research draft.
// Compile with g++ -O3 -std=c++17 sign.cpp -o sign (signed __int128 needed).
// No library headers or nonstandard numerical packages are needed.
// See the paper for the common absolute error budget and the reductions.

extern "C" int printf(const char*, ...);
extern "C" void abort(void);

using I = __int128;
constexpr I scale = I(1) << 80;
constexpr I cap = scale * 16384;
constexpr I error = 1000000000;
static int states = 0;

static void test(bool valid) {
    if (!valid) {
        printf("Certificate rejected\n");
        abort();
    }
}

static I checked(I x) {
    test(-cap < x && x < cap);
    return x;
}

static I smaller(I x, I y) { return x < y ? x : y; }

// Each entry is a lower bound for N^4 times the difference divided by lambda^4.
// Only convert the conservative integer margin after the sign test.
static int bound(int n, I x) {
    if (x <= 0) printf("Failure at N=%d\n", n);
    test(x > 0);
    I unit = scale;
    for (int i = 0; i < 4; ++i) unit = (unit + n - 1) / n;
    test(x / unit >= 49);
    return int(smaller(100000, x / unit));
}

// The first four of the five counts have sum at most t. The last is implicit.
static int choose[80][5];

static int rank4(int a, int b, int c, int d) {
    return a + choose[a+b+1][2] + choose[a+b+c+2][3] + choose[a+b+c+d+3][4];
}

constexpr int degree = 24;
struct Series {
    I jet[degree+1];
    I value;
};

static int small_case(int n, int& count) {
    test(9 <= n && n <= 48);
    const int len = choose[n+4][4];
    Series *last = new Series[len], *now = new Series[len];
    last[0] = {};
    last[0].jet[0] = last[0].value = scale;
    for (int t = 1; t <= n; ++t) {
        const int g = t == n ? 1 : t*(n-t);
        for (int a=0; a<=t; ++a)
        for (int b=0; b<=t-a; ++b)
        for (int c=0; c<=t-a-b; ++c)
        for (int d=0; d<=t-a-b-c; ++d) {
            int e = t-a-b-c-d;
            int u = 4*(e-a) + 2*(d-b);
            if (u > 4*(n-t) || u < -4*(n-t)) continue;
            const int m[] = {a,b,c,d,e};
            int index = rank4(a,b,c,d);
            test(index >= 0 && index < len && g+u > 0);
            Series sum = {};
            for (int i=0; i<5; ++i) if (m[i]) {
                int j = rank4(a-(i==0),b-(i==1),c-(i==2),d-(i==3));
                const auto& p = last[j];
                for (int k=0; k<=degree; ++k) sum.jet[k] += m[i]*p.jet[k];
                sum.value += m[i]*p.value;
            }
            ++states;
            auto& v = now[index];
            v.value = checked(g*sum.value / (t*(g+u)));
            I prev = 0;
            for (int k=0; k<=degree; ++k) {
                prev = checked((g*sum.jet[k] - t*u*prev) / (t*g));
                v.jet[k] = prev;
            }
        }
        Series* swap = last;
        last = now;
        now = swap;
    }
    int t = n-8, result = 100000;
    for (int a=0; a<=t; ++a)
    for (int b=0; b<=t-a; ++b)
    for (int c=0; c<=t-a-b; ++c)
    for (int d=0; d<=t-a-b-c; ++d) {
        int e = t-a-b-c-d;
        if (2*(e-a)+d-b != 0) continue;
        const auto& plus = last[rank4(a+1,b,c+6,d)];
        const auto& minus = last[rank4(a,b+4,c,d+4)];
        I running = 0, low = cap, tail = minus.value;
        for (int k=0; k<=degree; ++k) {
            tail -= minus.jet[k];
            if (k >= 4) {
                running += plus.jet[k]-minus.jet[k];
                low = smaller(low,running);
            }
        }
        ++count;
        const I margin = low - tail - (3*degree+5)*error;
        result = int(smaller(result,bound(n,margin)));
    }
    delete[] last;
    delete[] now;
    return result;
}

// Values, coefficients in u up to 2, or coefficients up to u^2 v^4.
// Coordinates with count 0 cost no storage.
template<int U, int V>
struct Jet {
    I a[U+1][V+1];
};

template<int U, int V>
static Jet<U,V> block(int n,int b,int c) {
    constexpr int f = U ? 1 : 0;
    constexpr int j = V ? 1 : 0;
    int z = n-2*(b+c+f+j);
    test(z >= 0 && n<=336);
    // A 4-pair, then a 2-pair, zeros, a u-pair and a v-pair.
    const int m[] = {b,b,c,c,z,f,f,j,j};
    int stride[9];
    stride[8]=1;
    for (int i=7;i>=0;--i) stride[i]=stride[i+1]*(m[i+1]+1);
    const int len = stride[0];
    auto *tab = new Jet<U,V>[len];
    // Read the previous outer slice before replacing its entry.
    int i[9];
    Jet<U,V> val = {};
    for (i[0]=0;i[0]<=b;++i[0]) {
        int at = 0;
        for (i[1]=0;i[1]<=b;++i[1])
        for (i[2]=0;i[2]<=c;++i[2])
        for (i[3]=0;i[3]<=c;++i[3])
        for (i[4]=0;i[4]<=z;++i[4])
        for (i[5]=0;i[5]<=f;++i[5])
        for (i[6]=0;i[6]<=f;++i[6])
        for (i[7]=0;i[7]<=j;++i[7])
        for (i[8]=0;i[8]<=j;++i[8],++at) {
            int t=0;
            Jet<U,V> sum = {};
            for (int k=0;k<9;++k) if (i[k]) {
                t+=i[k];
                const auto& pred = tab[k==0 ? at : at-stride[k]];
                for (int l=0;l<=U;++l)
                for (int w=0;w<=V;++w)
                    sum.a[l][w] += i[k]*pred.a[l][w];
            }
            if (!t) {
                val = {};
                val.a[0][0] = scale;
            } else {
                ++states;
                int g = t == n ? 1 : t*(n-t);
                int d = g + 4*(i[0]-i[1])+2*(i[2]-i[3]);
                test(d > 0);
                for (int l=0;l<=U;++l)
                for (int w=0;w<=V;++w) {
                    I a = l ? (i[5]-i[6])*val.a[l-1][w] : 0;
                    I r = w ? (i[7]-i[8])*val.a[l][w-1] : 0;
                    val.a[l][w] = checked((g*sum.a[l][w]-t*(a+r))/(t*d));
                }
            }
            tab[at]=val;
        }
        test(at==len);
    }
    delete[] tab;
    return val;
}

static int middle_case(int n) {
    int pairs=(n-8)/2;
    auto bases=block<2,4>(n,0,0);
    I lower=192*(bases.a[0][4]-error);
    const I upper=block<0,0>(n,pairs,4).a[0][0]
        -4*block<0,0>(n,pairs,1).a[0][0]
        +3*block<0,0>(n,pairs,0).a[0][0]+8*error;
    I diff=lower-upper;
    {
        I q2 = block<2,0>(n,0,4).a[2][0]
            -4*block<2,0>(n,0,1).a[2][0]
            +3*block<2,0>(n,0,0).a[2][0]-8*error;
        I p2=192*(bases.a[2][4]-error);
        diff += 16*pairs*smaller(q2,p2);
    }
    return bound(n,diff);
}

int main() {
    for (int n=0;n<80;++n) {
        choose[n][0]=1;
        if (n) for (int j=1;j<=4;++j)
            choose[n][j] = choose[n-1][j-1]+choose[n-1][j];
    }
    int count=0;
    int low=100000, low_n=0;
    for (int n=9;n<=48;++n) {
        int b=small_case(n,count);
        if (b<low) {low=b;low_n=n;}
        if (n==9 || n==41 || n==48 || n==49 || n==50 || n%40==0 || n==336) printf("N %3d bound %4d\n",n,b);
    }
    printf("Small %d histograms. Worst integer bound %d at N=%d\n",count,low,low_n);
    low=100000;
    for (int n=49;n<=336;++n) {
        int b=middle_case(n);
        if (b<low) {low=b;low_n=n;}
        if (n==9 || n==41 || n==48 || n==49 || n==50 || n%40==0 || n==336) printf("N %3d bound %4d\n",n,b);
    }
    printf("Middle. Worst integer bound %d at N=%d\n",low,low_n);
    printf("States checked %d. All lower bounds exceed 48.\n",states);
}
