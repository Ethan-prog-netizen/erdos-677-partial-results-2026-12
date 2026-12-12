"""Independent verifier for the positive-matrix chains at length seven.

Only integer arithmetic. No continued fractions and no private GMP routines.
The starting matrix is checked separately by forms.py.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
import sys
from forms import read_integer, RATIOS, FIVE

def multiply(A,B):
    a,b,c,d=A;e,f,g,h=B
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h

def balanced(mats):
    if len(mats)==1:
        return mats[0]
    weights=[max(x.bit_length() for x in m) for m in mats]
    target=sum(weights)//2
    j=1
    while j+1<len(mats) and sum(weights[:j])<target:
        j+=1
    return multiply(balanced(mats[:j]),balanced(mats[j:]))

def certify(a,b,pair,path,five=False):
    assert Fraction(b,a) in (FIVE if five else RATIOS)
    with open(pair,'rb') as fp:
        h=sha256()
        p,q,r,s=[read_integer(fp,h) for _ in range(4)]
    E=16800000 if five else 151000000
    assert q.bit_length()>E-256
    digest=sha256()
    mats=[]
    with open(path,'rb') as fp:
        while fp.peek(1):
            M=tuple(read_integer(fp,digest) for _ in range(4))
            assert all(x>0 for x in M)
            mats.append(M)
    # The full product, computed with a split based only on the bit sizes.
    assert balanced(mats)==(q,s,p,r)
    # Bound (1,0) M_1 ... M_i entry by entry, independently of chain.cpp.
    ranges=[]
    for i,(A,B,C,D) in enumerate(mats):
        if i:
            x,y=A+C,B+D
            lo+=min(x,y).bit_length()-1
            hi+=max(x,y).bit_length()
        else:
            lo=min(A,B).bit_length()-1
            hi=max(A,B).bit_length()
        ranges.append((lo,hi))
    tests=[(65536,1999999,150),(2000000,15000000,195)] if five else [(65536,499999,60),(500000,133000000,120)]
    for start,stop,g in tests:
        allowed=[]
        for lo,hi in ranges:
            x=-(-(hi+7)*1000//(1000+g))
            y=min((lo-1)*1000//(1000-g)-1,(2*E-538-hi)*1000//(1000-g)-1)
            if x<=y:allowed.append((x,y))
        right=start-1
        for x,y in sorted(allowed):
            if x<=right+1:right=max(right,y)
        assert right>=stop
    print(a,b,len(mats),lo,hi,digest.hexdigest(),'PASS',flush=True)

if __name__=='__main__':
    assert len(sys.argv) in (5,6) and __debug__
    assert len(sys.argv)==5 or sys.argv[5]=='--five'
    certify(int(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]),Path(sys.argv[4]),len(sys.argv)==6)
