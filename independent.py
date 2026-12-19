if not __debug__:
    raise SystemExit("Enable Python assertions")
from fractions import Fraction as R
from math import isqrt

# Parameters in the candidate specification. Everything computed here uses
# exact integers, only rounding outward to a dyadic mesh.
weights = (9999,9316,8968,8732,8550,8407,8292,8200,8121,8049,7977,
           7899,7799,7660,7457,7154,6690,5988,1)
endpoints = tuple(R(i,1000) for i in
    (0,250,405,505,585,647,700,740,775,805,835,865,900,950,1020,
    1130,1300,1590,2090))
alpha,beta,eps = R(33,5),R(11,13),R(619,1000)
U,V = R(9,8),R(-3,8)
assert U > beta
mesh = 1<<40
nlat = 4096
def atan(q, count):
    h = R(0)
    for j in reversed(range(count)):
        h = (R(1,2*j+1) - h/(q*q))
    return h/q
pi0 = 16*atan(5,14) - 4*atan(239,7)
sqrt19_floor = R(isqrt(19*mesh**2),mesh)
slow0 = (13-sqrt19_floor-R(1,mesh))/30
fast0 = (13+sqrt19_floor)/30
ratio2 = R(4035583,1000000)
assert ((13+sqrt19_floor+R(1,mesh))/(30*slow0))**2 < ratio2

def full_determinant(x):
    scale = alpha + beta*(x+(1-x)*ratio2)
    xx = U - eps - (alpha-eps)*x + x/scale*alpha**2
    xy = V + x/scale*alpha*beta
    yy = U - beta + x/scale*beta**2
    return (xx*yy-xy**2)*scale

first,last = map(full_determinant,[R(0),R(1)])
middle = (9*full_determinant(R(1,3))-4*first-last)/4
print("det",first,middle,last)
assert min(first,middle,last) >= 0

# Nonnegative upper and lower enclosures of cos(k pi / 16)
# for 0 <= k <= 8 by interval half-angle recursion.
def cos_interval(k,steps):
    if k == 0:
        return mesh,mesh
    if k == steps:
        return -mesh,-mesh
    if 2*k > steps:
        a,b = cos_interval(steps-k,steps)
        return -b,-a
    x,y = cos_interval(k,steps//2)
    return isqrt(mesh*(mesh+x)//2),isqrt(mesh*(mesh+y)//2)+1

def divide_up(x,y):
    return (x+y-1)//y
grid = tuple(divide_up(mesh+cos_interval(k,16)[1],2) for k in range(17))
assert len(grid)==17 and max(grid)==mesh and min(grid)==0
def upper(coef,ilat):
    n = ilat if coef>=0 else ilat+1
    return divide_up(mesh*(nlat**2 - n**2)*coef.numerator,nlat**2*coef.denominator)

def mean(a,b,d):
    assert a>=b>0
    if d:
        top = isqrt(mesh*mesh*(a+d)//d)
        h = min(mesh*(mesh+top)*99//(200*a),
                (2*mesh**2)//(a+b), (131*mesh**2)//(100*a))
    else:
        h = 0
    S2 = mesh**2 + 2*d*h
    upperroot = 1+isqrt((a+d)*(b+d))
    positive = S2 // upperroot
    if h==0:
        return positive
    twice_correction = 0
    factor = 4*d*h**2
    for k,coefficient in enumerate(grid):
        r_d = b+d+divide_up((a-b)*coefficient,mesh)
        root4 = S2**2-factor*r_d
        assert root4>0
        corr_twice = divide_up(factor,S2+isqrt(root4))
        twice_correction += corr_twice * (1 if k%16==0 else 2)
    ans = positive - divide_up(twice_correction,64)
    assert ans>0
    return ans

def mean_g(m,n,p):
    total = sum(mean(mesh+upper(m+n,i),mesh+upper(m-R(1,2),i),upper(p,i))
                for i in range(nlat))
    return R(total,nlat*mesh)

bottom = 50
assert len(endpoints)==len(weights)
for i,(l,w) in enumerate(zip(endpoints,weights)):
    sigma = R(w,10000)
    tau = U-V**2/(U-sigma)
    assert 0<tau<U and 0<sigma<U
    if i == len(weights)-1:
        u,v = R(0),3*l/2
        assert v/l == R(3,2)
    else:
        r = endpoints[i+1]
        assert l<r
        u = R(3,2)/(l+r)
        v = u*l*r
        assert u*r+v/r==R(3,2)
        if l:
            assert u*l+v/l==R(3,2)
    val = R(0)
    if u:
        val += slow0*u*mean_g(u/alpha,u/sigma,u/eps-u/alpha)
    if v:
        val += fast0*v*mean_g(v/beta,v/tau,R(0))
    val *= 4*pi0
    bottom = min(bottom,val)
    print(1000*l, int(val*10**9), flush=True)
print("lowest",int(bottom*10**12))
assert bottom>R(28,5)
