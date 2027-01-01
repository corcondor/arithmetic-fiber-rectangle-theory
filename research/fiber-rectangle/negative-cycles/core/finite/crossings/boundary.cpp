// Extension of the integer certificate to each prescribed edge.
// Example: plantri -bc4a 14 | ./boundary 14
#define EDGE_TEST 1
#include "partitions.cpp"

// Coordinates in s are in elimination order (a.ord).
bool check_face(Scan& a, B four){
    int pick=-1;
    int at[4],k=0;
    for(int j=0;j<a.n;++j){
        int v=a.ord[j];
        if(four&bit(v))at[k++]=j;
        else if(pick<0 && a.w[j]==1)pick=v;
    }
    assert(k==4 && pick>=0);
    a.omit=pick;
    a.r=0;
    B rep[16]={};
    int typ=0;
    for(int pass=0;pass<=a.n;++pass){
        int begin=a.r;
        for(B x:a.save)for(int c=0;c<2;++c){
            B s=(c?x^(bit(a.n)-1):x);
            int m=0;
            for(int i=0;i<4;++i)m=2*m+((s>>at[i])&1);
            assert(s && m>0 && m<15);
            if(!rep[m]){
                rep[m]=s;
                ++typ;
            }else if(a.r<a.n-5){
                a.base=rep[m];
                a.offer(s);
            }
            if(a.r==a.n-5 && typ==10)return true;
        }
        if(begin==a.r)break;
    }
    assert(typ==10 && a.r<=a.n-5);
    return false;
}
int main(int argc,char** argv){
    assert(argc==2);
    int n=stoi(argv[1]);
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int64_t graphs=0,edges=0,missing=0;
    string s;
    while(getline(cin,s))if(!s.empty()){
        Scan a;
        a.keep=true;
        a.parse(s,n);
        bool ok=a.solve();
        assert(ok && a.save.size()==(size_t)a.total);
        ++graphs;
        for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(a.e[i]&bit(j)){
            ++edges;
            B four=bit(i)|bit(j)|(a.e[i]&a.e[j]);
            if(!check_face(a,four)){
                if(++missing<=3)cerr<<"uncertified "<<s<<" "<<i<<" "<<j<<" "<<n-5-a.r<<endl;
            }
        }
    }
    assert(cin.eof() && edges==(3*n-6)*graphs);
    assert(graphs>0 || n==7 || n==9);
    cout<<"dual "<<n<<" graphs "<<graphs<<" edges "<<edges
        <<" missing "<<missing<<"\n";
    return missing?1:0;
}
