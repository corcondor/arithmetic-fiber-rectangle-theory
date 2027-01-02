from math import comb
p=227
def Q(z):return 625*(z-1)**2+266
def P(z):return 1250*z*z-9375*z+14553
def g(z):
    def series(q,c):
        for j in range(p):
            yield c
            if j<p-1:c=c*(q-7*j)*pow(7*(j+1),-1,p)%p
    return [(-sum(r)*pow(5,4,p)*pow(3750*7**4,-1,p))%p for r in zip(series(-8,625*z*z),series(-18,-1250*z),series(-28,891))]
both=[x for x in range(p) if P(x)%p==Q(x)%p==0]
assert len(both)==1
z=both[0]
G=g(z)
assert z==186 and G[:3]==[0,127,0]
print("p =",p,"common z =",z,"G[0..9] =",G[:10])
def obstruction(Y):
    a=[1,0,0,0]
    for i in range(4,p):
        val=6*sum(a[h]*a[i-h] for h in range(1,i))+G[i-4]
        if i==p-1:return -val%p
        if i==6:assert val%p==0
        a.append(Y if i==6 else val*pow((i-6)*(i+1),-1,p)%p)
vals=[obstruction(i)for i in range(38)]
for j in range(38):
    if j>=35:
        assert vals[0]==[31,187,0][j-35]
        print("difference",j,vals[0])
    vals=[(b-a)%p for a,b in zip(vals,vals[1:])]