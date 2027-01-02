#pragma once
// Four-column multiplicity patterns, quotienting independent translations.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using L=long long;
using Key=array<int,3>;
using Col=array<int,4>;
struct Part{
    Col x;
    Key v;
    int a,b;
    Part(int i,int j,int k,int h){
        x={i,j,k,h};
        int p=i+j-k-h,q=i-j+k-h,r=i-j-k+h;
        v={p*p,q*q,r*r};a=p*p+q*q+r*r;b=p*q*r;
        assert(v[0]>=v[1]&&v[1]>=v[2]);
    }
};
vector<Part> parts(int n){
    vector<Part> v;
    for(int h=0;4*h<=n;h++)for(int k=h;3*k+h<=n;k++)
        for(int j=k;2*j+k+h<=n;j++)v.emplace_back(n-j-k-h,j,k,h);
    return v;
}
using Pattern=array<pair<int,int>,3>;
Pattern canon(const Key &x,const Key &y){
    Pattern q;
    for(int i=0;i<3;i++)q[i]=make_pair(x[i],y[i]);
    sort(q.begin(),q.end());return q;
}
