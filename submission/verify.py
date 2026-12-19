"""Exact finite part of a weighted sphere inequality for PC-90234."""
from fractions import Fraction as F
from math import isqrt, factorial

if not __debug__:
    raise SystemExit("Enable Python assertions")

A, B, E = F(33,5), F(11,13), F(619,1000)
P = [0,250,405,505,585,647,700,740,775,805,835,865,900,950,
     1020,1130,1300,1590,2090,None]
G = [9999,9316,8968,8732,8550,8407,8292,8200,8121,8049,7977,
     7899,7799,7660,7457,7154,6690,5988,1]
UNIT = 10**12
NZ, NA = 4096, 32
TARGET = F(28,5)


def ceil_div(x,y):
    return -((-x)//y)


def up(x):
    return ceil_div(x.numerator * UNIT, x.denominator)


def atan_sum(q, count):
    return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(count))


PI = F(31415926535,10**10)
assert 16*atan_sum(5,10)-4*atan_sum(239,5) > PI
rl, rh = F(43588989435,10**10), F(43588989436,10**10)
assert rl**2 < 19 < rh**2
C1, C2 = (13-rh)/30, (13+rl)/30


def frequency():
    # Lower bound on the determinant times A+B*y.
    assert (13+rh)**2 < F(4035583,10**6)*(13-rh)**2
    U,V = F(9,8), F(3,8)
    assert U > B
    def det(x):
        y = x + (1-x)*F(4035583,10**6)
        u,v = U - (x*A+(1-x)*E), U-B
        return (A+B*y)*(u*v-V**2) + x*(A*A*v+B*B*u+2*V*A*B)
    vals = det(0), 2*det(F(1,2))-(det(0)+det(1))/2, det(1)
    assert min(vals) >= 0
    print("Frequency determinant Bernstein coefficients", *vals)


def cos_upper(j):
    x = 2*PI*j/NA
    poly = sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(13))
    return min(UNIT,up((1+poly)/2))


COS = [cos_upper(j) for j in range(NA//2+1)]


def angular(a,b,d):
    # Arguments are upper bounds in units of 1/UNIT.
    U = UNIT
    assert a >= b > 0 and d >= 0
    root = isqrt((a+d)*(b+d)) + 1
    if not d:
        return U*U//root
    # h <= 0.99 times the positive discriminant threshold at r=a.
    cap = (99*(U + isqrt((d+a)*U**2//d))*U)//(200*a)
    h = min(131*U**2//(100*a), 2*U**2//(a+b), cap)
    S = U + 2*d*h//U
    pos = U*S//root
    neg = 0
    for j,c in enumerate(COS):
        r = b + ceil_div((a-b)*c,U)
        rad = U**4 + 4*d*h*(U**2 - h*r)
        assert rad >= 0
        den = S + isqrt(rad)//U
        term = ceil_div(2*d*h*h, U*den)
        neg += term if j in (0, NA//2) else 2*term
    return pos - ceil_div(neg,NA)


def sphere(m,n,p):
    if not m:
        return F(0)
    ma,mb,mp = up(m+n), up(m-F(1,2)), up(p)
    total = 0
    N = NZ*NZ
    for j in range(NZ):
        t = N-j*j
        a = UNIT + ceil_div(t*ma,N)
        b = UNIT + ceil_div((t if mb>=0 else N-(j+1)**2)*mb,N)
        d = ceil_div(t*mp,N)
        total += angular(a,b,d)
    return F(total,UNIT*NZ)


def run():
    frequency()
    assert len(G)+1 == len(P) and P[0] == 0 and P[-1] is None
    values = []
    for i,g in enumerate(G):
        l = F(P[i],1000)
        if P[i+1] is None:
            u,v = F(0), 3*l/2
        else:
            r = F(P[i+1],1000)
            assert r > l
            u = F(3,2)/(l+r)
            v = l*r*u
        s = F(g,10000)
        assert 0 < s < 1
        t = F(9,8) - F(9,64)/(F(9,8)-s)
        assert t > 0
        J1 = sphere(u/A,u/s,u/E-u/A)
        J2 = sphere(v/B,v/t,F(0))
        val = 4*PI*(u*C1*J1+v*C2*J2)
        values.append(val)
        print(f"{P[i]!s:>4} {P[i+1]!s:>4}   {int(10**6*val)//10**6}.{int(10**6*val)%10**6:06d}")
    assert min(values) >= TARGET
    print("All ratio intervals pass. J >=", TARGET)


if __name__ == "__main__":
    run()
