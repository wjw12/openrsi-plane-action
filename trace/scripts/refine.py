import numpy as np
from scipy.optimize import minimize_scalar
def test(c,q):
 a=1+(m+n)*(1-z);b=1+(m-.5)*(1-z);d=p*(1-z)
 h=np.minimum(c/a,q*2/(a+b))
 h=np.minimum(h,.995*(1+np.sqrt(1+a/d))/(2*a))
 t=np.cos(np.pi*(np.arange(32)+.5)/64)**2
 r=(a-b)*t[:,None]+b
 return np.sum(weight*np.mean((1+2*d*h+np.sqrt(np.maximum(0,1+4*d*h*(1-r*h))))/(2*(r+d)),axis=0))
from fixedag import *
u=1.5/1.64;m=u/6.6;n=u/.8049;p=u/.619-m
print(test(1.28,10))
for c in [1.28,1.29,1.3,1.31,1.32]:
 for q in [1.0,1.05,1.1]:
  print(c,q,test(c,q))
