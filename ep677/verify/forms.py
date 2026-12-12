"""Fresh verification of the integer matrices. No dependence on the half-gcd."""
import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from flint import fmpz

RATIOS = sorted({Fraction(2)**i * Fraction(3)**j * Fraction(5)**l
                 for i in range(-2, 3) for j in (-1,0,1) for l in (-1,0,1)
                 if Fraction(2)**i * Fraction(3)**j * Fraction(5)**l > 1})
FIVE = sorted({Fraction(b,a) for b in range(2,13) for a in range(1,b)
               if 12 % a == 0 and 12 % b == 0})
if len(RATIOS) != 22 or len(FIVE)!=7 or not __debug__:
    raise RuntimeError("Do not disable assertions")

def read_integer(fp, digest):
    pref=fp.read(4)
    assert len(pref)==4
    length=int.from_bytes(pref,"big",signed=True)
    assert 0<length<=51000000
    data=fp.read(length)
    assert len(data)==length and data[0]!=0
    digest.update(pref); digest.update(data)
    return fmpz(int.from_bytes(data,"big"))

def certify(a,b,E,path,k=7):
    digest=sha256()
    with open(path,'rb') as fp:
        p,q,r,s,t=[read_integer(fp,digest) for _ in range(5)]
        assert fp.read(1)==b""
    S=fmpz(1)<<(2*E)
    assert S//2<t<S and q.bit_length()<=E+256 and s.bit_length()<=E+256
    assert abs(p*s-r*q)==1
    residuals=[abs(q*t-(p<<(2*E))),abs(s*t-(r<<(2*E)))]
    assert all(i.bit_length()<=E+256 for i in residuals)
    # Distinct from the directed endpoints and addition chain in seven.cpp.
    # 0 <= t^k/S^(k-1) - u < k-1 by downward roundings and t/S<1.
    u=t
    for _ in range(k-1):
        u=(u*t)>>(2*E)
    err=abs(b*u-a*S)
    assert err<65536
    print(a,b,E,q.bit_length(),s.bit_length(),*(i.bit_length() for i in residuals),
          err,digest.hexdigest(),"PASS",flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument('directory',type=Path,nargs='?')
    ap.add_argument('--list',action='store_true')
    ap.add_argument('--five',action='store_true')
    ap.add_argument('--one',nargs=3,type=int,metavar=('a','b','E'))
    args=ap.parse_args()
    ratios=FIVE if args.five else RATIOS
    degree=5 if args.five else 7
    if args.list:
        for x in ratios:
            print(x.denominator,x.numerator)
    elif args.one:
        assert Fraction(args.one[1],args.one[0]) in ratios
        certify(*args.one,args.directory,degree)
    else:
        for x in ratios:
            a,b=x.denominator,x.numerator
            certify(a,b,16800000 if args.five else 151000000,args.directory/f'pair-{a}-{b}.bin',degree)
