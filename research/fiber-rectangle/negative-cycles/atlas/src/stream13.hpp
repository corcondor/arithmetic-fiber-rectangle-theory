#pragma once
#include "row13.hpp"
#include <sstream>
namespace Tree { namespace Full {
inline int worker(){
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}
// The ID is a reversible 42-bit name for a representative, including the
// index of the 11-vertex root. It is NOT a hash of the negative cycle vector.
struct Sweep {
    U parents=0,active=0,roots=0,reps=0,classes=0,id_sum=0,value_sum=0;
    U cnt[144]={};
    void add(const Sweep& y){
        parents+=y.parents;active+=y.active;roots+=y.roots;
        reps+=y.reps;classes+=y.classes;id_sum+=y.id_sum;value_sum+=y.value_sum;
        for(int i=0;i<=143;i++)cnt[i]+=y.cnt[i];
    }
    void report(int L,int H,ostream& o=cout)const{
        o<<"range "<<L<<".."<<H<<" roots "<<roots<<" parents "<<parents
         <<" active "<<active<<" rows "<<reps<<" weighted "<<classes
         <<" id-sum "<<id_sum<<" signature-sum "<<value_sum<<endl;
        o<<"b3";
        for(int i=L;i<=H;i++)o<<" "<<i<<":"<<cnt[i];
        o<<endl;
    }
};
template<bool need,class Sink>
Sweep scan(const vector<U>& par,int L,int H,int threads,int step,Sink& sink,int interval=25000){
    assert(step>=1&&L>=0&&L<=H&&H<=143&&threads>=1);
    double t0=sec();
    vector<Sweep> stats(threads);
    atomic<U> processed{0};
    #pragma omp parallel num_threads(threads)
    {
        int tid=worker();
        Sweep& st=stats[tid];
        unique_ptr<Join> J;
        if constexpr(need)J=make_unique<Join>();
        Automorphisms autom;
        #pragma omp for schedule(dynamic,12)
        for(int j=0;j<int(par.size());j++){
            if(step!=1&&mix(j+714)%step)continue;
            // Maximum triangle-degree deletion 13->12->11.
            Graph<11> g(par[j]);
            int x=g.b3(),max12=10*H/13;
            if(12*x>9*max12||x+121<L)continue;
            Row q[1024];int Q=fast_expand(g,x,max(0,L-66),max12,q);
            if(!Q)continue;
            U z=++processed;
            if(interval&&z%interval==0){
                #pragma omp critical
                {cerr<<"roots tried "<<z<<" in "<<sec()-t0<<" s"<<endl;}
            }
            bool ready=false;
            unordered_multimap<U,U> distinct;
            for(int i=0;i<Q;i++){
                U v=par[j]|(U(q[i].r>>1)<<45);int b=q[i].t;
                Graph<12> h(v);
                U key=h.key();bool dup=false;
                auto eq=distinct.equal_range(key);
                for(auto it=eq.first;it!=eq.second;it++)if(h.iso(Graph<12>(it->second))){dup=true;break;}
                if(dup)continue;
                distinct.emplace(key,v);st.parents++;
                Row r[2048];int m=fast_expand(h,b,L,H,r);if(!m)continue;
                st.active++;
                if(!ready){
                    if constexpr(need)J->compute(g);
                    ready=true;st.roots++;
                }
                autom.compute(h);
                if(autom.n){
                    int ct=0;for(int l=0;l<m;l++)if(autom.keep(r[l].r))r[ct++]=r[l];
                    assert(ct);m=ct;
                }
                U vals[2048];
                if constexpr(need)J->eval(q[i].r).split(m,r,vals);
                const U base=(U(j)<<21)|(U(q[i].r>>1)<<11);
                for(int k=0;k<m;k++){
                    U id=base|(r[k].r>>1);int t=r[k].t;
                    st.id_sum+=mix(id);
                    st.reps++;st.classes+=1+(t<143);
                    st.cnt[t]++;
                    if constexpr(need){
                        st.value_sum+=vals[k];sink(tid,vals[k],id,t);
                    }
                }
            }
        }
    }
    Sweep total;
    for(auto& x:stats)total.add(x);
    cerr<<"finished "<<L<<".."<<H<<" in "<<sec()-t0<<" s, cumulative "<<sec()<<" s"<<endl;
    return total;
}
}}
