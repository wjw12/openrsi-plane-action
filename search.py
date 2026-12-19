"""Optional reconstruction of the trial G values. Never used by verify.py."""
import numpy as np
from scipy.optimize import minimize_scalar

# Endpoints, in thousandths, with a fine mesh near the minimum.
endpoints = [0,250,405,505,585,647,700,740,775,805,835,865,900,950,
             1020,1130,1300,1590,2090,None]
c1,c2 = (13+np.array([-1,1])*np.sqrt(19))/30
z,weight = np.polynomial.legendre.leggauss(60)
T = 1-z*z
az = np.cos(np.pi*(np.arange(24)+.5)/48)**2


def lens(m,n,p):
    a = 1+(m+n)*T
    b = 1+(m-.5)*T
    d = p*T
    h = np.minimum(1.28/a,.99*(1+np.sqrt(1+a/np.maximum(d,1e-8)))/(2*a))
    r = (a-b)*az[:,None]+b
    return np.sum(weight*np.mean((1+2*d*h+np.sqrt(1+4*d*h*(1-r*h)))/(2*(r+d)),axis=0))/2


def data(lo,hi):
    l,r = lo/1e3,hi/1e3 if hi else 1e9
    u = 1.5/(l+r)
    v = u*l*r
    def negative_floor(s):
        t = 1.125-.375**2/(1.125-s)
        slow = u*c1*lens(u/6.6,u/s,u/.619-u/6.6)
        fast = v*c2*lens(v*13/11,v/t,0)
        return -4*np.pi*(slow+fast)
    result = minimize_scalar(negative_floor,bounds=(1e-6,.999999),method="bounded")
    return max(1,min(9999,round(result.x*10000)))


if __name__=="__main__":
    print([data(l,r) for l,r in zip(endpoints,endpoints[1:])])
