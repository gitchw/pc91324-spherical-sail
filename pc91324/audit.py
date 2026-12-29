"""Independent lower check using reflection about each edge midpoint.
No calls to lower.py. Coordinates and beam parameters use fractions.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

S = 10**8
P = 10**12
R = 10**16


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def floor_root(x):
    return isqrt(x.numerator*R**2//x.denominator)


def power(x, upper):
    if x <= 0:
        return 0
    return floor_root(x*x*x)+int(upper)


def audit(n):
    data = json.loads(Path(__file__).with_name("design%d.json" % n).read_text("ascii"))
    k = F(data["k"],S)
    coeff = [F(b,S) for b in data["cosine"]]
    pts = []
    for j in range(2049):
        q = F(min(j,2048-j),1024)
        x = (1-q*q)/(1+q*q) * (1 if j<=1024 else -1)
        y = 2*q/(1+q*q)
        # Clenshaw evaluation on exact rationals.
        b, c = F(0), F(0)
        for a in coeff[:0:-1]:
            b,c = a+2*x*b-c,b
        r = coeff[0]+x*b-c
        pts.append((F((r*x*P)//1,P),F((r*y*P)//1,P)))
    require(pts[0][0]>0>pts[-1][0] and pts[0][1]==pts[-1][1]==0, "endpoints")
    require(all(y>0 for x,y in pts[1:-1]),"arc")
    require(all((x*x+y*y)*k**4<16 for x,y in pts),"radius")
    require(all(x*v>u*y for (x,y),(u,v) in zip(pts,pts[1:])),"orientation")
    rays = []
    for w,t,d in data["orbits"]:
        q = F(d,S)
        h = F(t,S)
        for sign in ((1,-1) if d else (1,)):
            rays.append((F(w,2*S if d else S),h,(1-q*q)/(1+q*q),2*q*sign/(1+q*q)))
    require(len(rays)==n-1 and sum(a[0] for a in rays)==1,"beams")
    # Per-ray lower bound on 2 f(mid) - f(opposite endpoint).
    # Accumulate scaled integers with a separate downward rounding per ray.
    hi = [0]*len(pts)
    mid = [0]*(len(pts)-1)
    for w,t,a,b in rays:
        root = floor_root(t)
        def val(v, upper):
            c = t+3*v/2
            r = root+int((c<0) if upper else (c>=0))
            z = w*(power(t+v,upper)-c*r)
            return -((-z)//1) if upper else z//1
        old = None
        for i,(x,y) in enumerate(pts):
            v = a*x+b*y
            hi[i] += val(v,True)
            if i:
                mid[i-1] += val((old+v)/2,False)
            old = v
    worst = None
    for i,f in enumerate(mid):
        for j,l in [(i,i+1),(i+1,i)]:
            x,y = pts[j]
            margin = 4*F(2*f-hi[l],R)-k*(1+3*(x*x+y*y))
            require(margin>0,("edge",n,i,j,margin))
            worst = margin if worst is None else min(worst,margin)
    print("Midpoint audit:",n,"beams | min margin * 10^12 (floor)",(worst*P)//1)


if __name__ == "__main__":
    for count in (4,5,33):
        audit(count)
