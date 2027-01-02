from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"orbittrace"))
from ranks import *
for p in primerange(13,258):
    if p%6==5:
        H,J=polys(p)
        d,w=ranks(p)
        assert w
        print(p,1+p*(p//6),d,len(H.factor()[1]),*w)
