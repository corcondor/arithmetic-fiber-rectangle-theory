#include "paths.hpp"
template<int N> void countsmall(const vector<U>& v){
    using V=array<int,N-2>;
    vector<pair<V,U>> a(v.size());
    U prev=U(-1),mask=(U(1)<<ix(N-1))-1;
    Paths<N-1> p;
    for(size_t i=0;i<v.size();i++){
        U g=v[i],h=g&mask;
        if(h!=prev){
            p={};p.compute(Graph<N-1>(h));prev=h;
        }
        a[i]={p.ncv(int(g>>ix(N-1))<<1),g};
        if(i%503==0 || N<=8){
            assert(a[i].first==direct<N>(g));
            assert(a[i].first[0]==Graph<N>(g).b3());
        }
    }
    sort(a.begin(),a.end());
    map<int,int> freq;
    ofstream file("collisions_"+to_string(N)+".txt");
    int maxf=0,cnt=0;
    for(size_t i=0;i<a.size();){
        size_t j=i+1;
        while(j<a.size()&&a[j].first==a[i].first)j++;
        freq[j-i]++;cnt++;
        if(j-i>1){
            file<<(j-i)<<" NCV";print_vec(a[i].first,file);file<<" classes";
            for(size_t k=i;k<j;k++)file<<" "<<a[k].second;
            file<<"\n";
        }
        maxf=max(int(j-i),maxf);
        i=j;
    }
    cout<<N<<" I="<<v.size()<<" V="<<cnt<<" M="<<maxf<<" histogram";
    for(auto [f,t]:freq)cout<<" "<<f<<":"<<t;
    cout<<endl;
}
int main(){
    auto v=parents(7);
    countsmall<7>(v);
    v=grow<8>(v,243);countsmall<8>(v);
    v=grow<9>(v,2038);countsmall<9>(v);
    v=grow<10>(v,33120);countsmall<10>(v);
    v=grow<11>(v,1182004);countsmall<11>(v);
    cerr<<sec()<<" seconds\n";
}
