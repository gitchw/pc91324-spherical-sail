"""PC-91324. Exact integer certificate for three rim atoms. Python 3.9+."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

N = 10**10
L = 949*N//1000
H = 5946035580
K = 31602*N//100000


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate():
    require(N == 10**10 and 4*(L//4) == L and L > 0, "invalid scale")
    require(8*H**4 > N**4 and 2*K**4*100000 < 1995*N**4, "unsafe H or K")
    require(depths and depths[0][0] == 0 and depths[-1][1] is None,
            "missing depth tail")
    require(all(a >= 0 and (b is None or a < b) for a,b in depths)
            and all(x[1] == y[0] for x,y in zip(depths, depths[1:])),
            "depth gap or overlap")
    require(cells and cells[0][0] == 0 and cells[-1][1] == N
            and all(0 <= a < b <= N for a,b in cells)
            and all(x[1] == y[0] for x,y in zip(cells, cells[1:])),
            "projection gap or overlap")


def ceil(a, b):
    return -(-a//b)


def root(x):
    """Floor of N sqrt(x), for rational x >= 0."""
    return isqrt(x.numerator*N*N//x.denominator)


def hlow(q):
    return root(q/(2+q*q))


def product(z):
    """Upper bound on N times the product-radius factor."""
    return root(16*z**3/(1+3*z*z)**2)+1


def loss(q, t):
    """Lower bound in units 1/N, for the loss below the optimum in depth."""
    if t*q*(q*q+2) >= 1:
        return 0
    v = (t+q)**3/(1+q*q)**2
    return max(0, hlow(q) - root(v) - 1 + root(t**3))


@lru_cache(None)
def envelope(t):
    """Upper bound on N E(t') for all t' >= t."""
    if 32*t*t <= 1:
        return H
    # a is increasing in t. Bracket a with integer bisection.
    i, j = 0, N
    d, n = t.denominator, t.numerator
    while j-i > 1:
        m = (i+j)//2
        R = (N-m)**2*(9*m*m+2*m*N+N*N)
        if 3*m**4*d*d <= n*n*R:
            i = m
        else:
            j = m
    if 3*i < N:
        return H
    R = (N-i)**2*(9*i*i+2*i*N+N*N)
    return isqrt(isqrt(27*R//256))+1


C = [0]+[i*N//100 for i in range(70, 101)]
S = [0]+[i*N//100 for i in range(16, 31)]+[None]
cells = list(zip(C, C[1:]))
depths = list(zip(S, S[1:]))
powers = {c: isqrt(c**3//N)+1 for c in C}


def cap(g, lo=0, hi=N):
    """Upper bound on N max_{lo/N <= c <= hi/N} ((g/N)c^1.5 - (L/N)c^2)."""
    top = 9*g*g*N
    bot = 16*L*L
    if lo*bot <= top <= hi*bot:
        return ceil(27*g**4, 256*L**3)
    c = lo if top < lo*bot else hi
    return ceil(g*powers[c]*N - L*c*c, N*N)


@lru_cache(None)
def outer(s, hi):
    return envelope(F(s, hi))


def outer_table():
    return [[max(cap(outer(s, hi)+outer(t, hi), lo, hi) for lo, hi in cells)
             for t, _ in depths] for s, _ in depths]


@lru_cache(None)
def depth_loss(q, z, s, lo):
    if s is None or not lo:
        return 0
    return loss(q, F(s, lo)/z)


def middle(qhi, h, z, scale):
    return [max(cap(H+ceil(scale*(h-depth_loss(qhi, z, s, lo)), N), lo, hi)
                for lo, hi in cells) for _, s in depths]


def check():
    validate()
    table = outer_table()
    worst = 0
    count = 0

    def test(a, b, c):
        nonlocal count, worst
        # Enlarging small coefficients keeps the elementary quadratic formula valid.
        a, b, c = max(a, N//6), max(b, N//6), max(c, N//6)
        require(max(a,b,c)*2 < a+b+c, "triangle failure")
        d = 2*(a*b+b*c+c*a)-a*a-b*b-c*c
        require(d > 0, "bad denominator")
        k = L//4 + ceil(a*b*c, d)
        worst = max(worst, k)
        count += 1
        require(k < K, ("upper bound failed", k, a, b, c))

    free = cap(2*H)
    test(free, cap(H+hlow(F(4,5))+1), free)  # q >= 5/4
    for i in range(200,250):
        u, v = F(i,200), F(i+1,200)
        hp, hm = hlow(v)+1, hlow(1/u)+1
        tail = max(product(F(88,100)), product(F(114,100)))
        test(cap(H+ceil(tail*hp,N)), cap(H+ceil(tail*hm,N)), free)
        for j in range(88,114,2):
            z, end = F(j,100), F(j+2,100)
            scale = product(min(end, max(z, F(1))))
            row = middle(v, hp, z, scale)
            col = middle(1/u, hm, z, scale)
            for a, line in zip(row, table):
                for b, c in zip(col, line):
                    test(a,b,c)
    require(count == 1+50*(1+13*len(depths)**2), "incomplete coverage")
    print("Checked coefficient triples:", count)
    print("Largest rounded upper bound for N k:", worst)
    print("N =", N)
    print("PASS: C_4 < 0.01995")


if __name__ == "__main__":
    check()
