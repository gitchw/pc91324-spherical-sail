"""Exact arithmetic for universal and directional-moment estimates."""
from fractions import Fraction as F


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check():
    N = 10**18
    term = integral = N
    for j in range(1, 8001):
        term = term*abs(4*j-7)*(2*j-1)//(8*j*j)
        integral -= term
    I = F(55642,100000)
    require(F(integral,N) < I, "cosine integral")
    pi_lo, pi_hi = F(314159,100000), F(314160,100000)

    def atan_bounds(q):
        u = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(6))
        return u, u+F(1, 13*q**13)

    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    require(pi_lo < 16*a-4*d < 16*b-4*c < pi_hi, "Machin bounds")
    J = 4/(5*pi_hi*I)
    f, g = F(168179,100000), F(173205,100000)
    require(f**4 < 8 and g*g < 3, "root bounds")

    def test(k, goal, m=None):
        p = k*f
        if m is None:
            m = F(2,3)+F(7,3)*(I-p)/I
        require(0 <= m <= 1, "invalid moment bound")
        energy = 4/(3*pi_lo)-2*J*J*(1-m*m)
        bound = (I+energy/(30*p))/g
        require(bound < k and 2*k**4 < goal, "ineffective contradiction")
        print("k >=", k, "implies k <", (bound*10**8).__floor__()+1,
              "/ 100000000 | contradiction | C <", goal)

    test(F(3283,10000), F(2324,100000))
    test(F(3222,10000), F(2156,100000), F(22,100))
    test(F(3215,10000), F(2137,100000), F(0))


if __name__ == "__main__":
    check()
