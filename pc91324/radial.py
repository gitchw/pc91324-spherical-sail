"""Independent coarse enclosure for the radial comparison."""
from math import isqrt

S = 10**14


def cosine_grid():
    # Enclosures for S cos(j pi/n), j=0,...,n.
    grid = [(S,S), (-S,-S)]
    for _ in range(12):
        first = [(isqrt((S+a)*S//2), min(S, isqrt((S+b)*S//2)+1))
                 for a,b in grid]
        grid = first + [(-b,-a) for a,b in reversed(first[:-1])]
    return grid


def pow_lo(v):
    return isqrt(max(0,v)**3//S)


def check():
    grid = cosine_grid()
    n = len(grid)-1
    depth = 23*S//100
    lower = sum(pow_lo(depth+a) for a,_ in grid[1:])//n-pow_lo(depth)-1
    step = S//128
    uppers = [sum(pow_lo(t+b)+1 for _,b in grid[:-1])//n+1-pow_lo(t)
              for t in range(0,S+1,step)]
    upper = max(uppers)+pow_lo(step)+1
    if not (len(uppers)==129 and 128*step==S and 0<lower<upper
            and 2*lower**4*100000 > 1995*S**4
            and 2*upper**4*100000 < 2034*S**4
            and 16*depth*lower**2 < S**3):
        raise ValueError(("radial separation failed", lower, upper))
    print("Radial h enclosure, scale", S, ":", lower, upper)
    print("PASS: 0.01995 < C_rad < 0.02034")


if __name__ == "__main__":
    check()
