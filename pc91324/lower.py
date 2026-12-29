"""Rational polygon and tangent certificates. Python 3.9+, no dependencies."""
import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

D = 10**8
P = 10**12
M = 1024
GOALS = {4: 1944, 5: 2034, 33: 2156}  # units of 1/100000


def require(condition, message):
    if not condition:
        raise ValueError(message)


def nodes(coeffs, m):
    # Rational unit vectors, then a rational cosine polynomial via Chebyshev.
    for j in range(2*m+1):
        i = min(j, 2*m-j)
        a = m*m+i*i
        x = (m*m-i*i)*(1 if j <= m else -1)
        y = 2*m*i
        prev, cur = 1, x
        total = coeffs[0]*a+coeffs[1]*x
        power = a
        for b in coeffs[2:]:
            prev, cur = cur, 2*x*cur-a*a*prev
            power *= a
            total = total*a+b*cur
        require(total > 0, "nonpositive radial factor")
        yield (P*total*x//(D*power*a), P*total*y//(D*power*a))


def check(data, count, m=M):
    wsum, beams, k = 0, [], data["k"]
    require(count == data["beams"] and isinstance(k, int) and k > 0, "bad k or count")
    require(2*k**4*100000 > GOALS[count]*D**4, "stated target not reached")
    hx = hy = F(0)
    seen = set()
    for w, t, d in data["orbits"]:
        require(all(type(v) == int for v in (w,t,d)), "noninteger input")
        require(w > 0 and t > 0 and d >= 0 and d not in seen, "bad orbit")
        seen.add(d)
        wsum += w
        A, B, E = D*D-d*d, 2*D*d, D*D+d*d
        T = t*(P//D)
        R = isqrt(T*P)
        hx += F(w*A*A*P, D*E*E*(R+1))
        hy += F(w*B*B*P, D*E*E*(R+1))
        for b in ([B,-B] if B else [0]):
            beams.append((w if B else 2*w,T,R,A,b,E))
    require(wsum == D and len(beams)+1 == count, "wrong mass or beam count")
    require(min(hx,hy) > F(2*k,D), "strict well not certified")
    coeffs = data["cosine"]
    require(len(coeffs) >= 2 and all(type(b) == int for b in coeffs), "bad radius")
    points = list(nodes(coeffs,m))
    require(points[0][0] > 0 > points[-1][0] and points[0][1] == points[-1][1] == 0,
            "bad endpoints")
    require(all(y > 0 for x,y in points[1:-1]), "arc left the upper half-plane")
    require(all(k*k*(abs(x)+abs(y)) < 4*D*D*P for x,y in points), "outside domain")
    worst = None
    for j, ((x,y),(u,v)) in enumerate(zip(points,points[1:])):
        require(x*v-y*u > 0, "not a radial graph")
        left = right = 0
        for w,T,R,A,B,E in beams:
            l, r = A*x+B*y, A*u+B*v
            # Tangent at (a/P)^2, with a chosen near the positive mid-argument.
            a = isqrt(max(0, (2*T*E+l+r)*P//(2*E)))
            cube = a**3*E
            for side,V in enumerate((l,r)):
                s = 2*T*E+3*V
                num = 3*a*(T*E+V)*P-cube-s*(R+int(s >= 0))*P
                value = w*(num//(2*E*P*P))
                if side:
                    right += value
                else:
                    left += value
        margin = min(2*P*left-k*(P*P+3*(x*x+y*y)),
                     2*P*right-k*(P*P+3*(u*u+v*v)))
        require(margin > 0, "edge %d not certified" % j)
        worst = margin if worst is None else min(worst,margin)
    require(worst is not None, "empty polygon")
    print("C_%d > %d/100000 | edges %d | min margin * 10^12 (floor) %d"
          % (count, GOALS[count], 4*m, worst//(D*P)))


def load(count):
    return json.loads(Path(__file__).with_name("design%d.json" % count).read_text("ascii"))


if __name__ == "__main__":
    for n in GOALS:
        check(load(n), n)
