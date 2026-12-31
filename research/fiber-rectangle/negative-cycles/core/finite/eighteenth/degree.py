"""All first variations through r=9. Standard Python 3."""
from moment import bracket
from math import comb

if not __debug__: raise RuntimeError("Enable assertions")
for r in range(2,10):
    values={}
    for mask in range(2**r):
        def Q(i,j): return ((mask*2>>i)^(mask*2>>j))&1
        v=bracket(r,Q,lambda i,j:(i+j)*Q(i,j))
        if v:values[mask]=v
    expected=({1:-2,2:1,3:1} if r==2 else
              {2**(j-1):(-1)**j*(r+1)*comb(r-2,j-1) for j in range(1,r)})
    assert values==expected
    print(r,len(values),*values.values())
