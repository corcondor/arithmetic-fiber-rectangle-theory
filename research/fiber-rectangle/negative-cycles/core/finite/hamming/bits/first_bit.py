"""Find the two reference words and construct a prescribed valuation gap.

python first_bit.py              # reproduce first_bit.txt
python first_bit.py 9 10 3       # b, N, odd branch modulo four

This implements Theorem 4, not a general all-depth nonvanishing test.
"""
from swap import R, v

if not __debug__:
    raise SystemExit("Enable assertions")


def residue_u(b, r, digits):
    D = 1 << b
    m = 20*D*D + r*D
    # R(m) is 1-Lipschitz. The division by 4 costs two digits.
    red = m % (1 << (digits+2))
    return (m//D)**2*(m+1)*(R(red, digits+2)//4) % (1 << digits)


def reference(b, branch):
    assert b >= 9 and branch in (1,3)
    r = branch
    for j in range(2, b+2):
        # Match u == 5 one digit further at each step.
        u = residue_u(b, r, j+2)
        assert (u-5) % (1 << (j+1)) == 0
        if u != 5:
            r += 1 << j
    assert residue_u(b, r, b+3) == 5
    return r


def witness(b, N, branch):
    assert 2 <= N <= b+1 and b >= 9 and branch in (1,3)
    root = reference(b, branch)
    r = root ^ (1<<N)
    assert v(root-r)==N
    assert v(residue_u(b, r, b+3)-5)==N+1
    D = 1<<b
    m, k = 12*D*D+r*D, r*D
    assert (m ^ (m+8*D*D)) == 24*D*D
    return dict(reference=root, r=r, depths=(m,m+8*D*D),
                minimum_indices=(k,k+4*D*D), normalized_valuations=(0,N))


def examples():
    for b in (9,10):
        for branch in (1,3):
            print('b',b,'branch',branch,witness(b,b+1,branch))
            root = reference(b, branch)
            u = residue_u(b, root, 20)
            assert u != 5
            h = v(u-5)-1
            # Check the stronger (untruncated) comparison on the exact word.
            assert h >= b+2
            assert 10*(1+root.bit_count()+h-b+2) < 1<<(b-1)
            print("matched word",root,"v(h2)",h)
            for r in range(branch,4<<b,4):
                if r!=root:
                    assert v(r-root)==v(residue_u(b,r,b+3)-5)-1


if __name__=='__main__':
    import sys
    if len(sys.argv)==1:
        examples()
    elif len(sys.argv)==4:
        print(witness(*map(int,sys.argv[1:])))
    else:
        raise SystemExit("Use: python first_bit.py b N branch")
