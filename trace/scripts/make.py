import fixedag as f
from scipy.optimize import minimize_scalar
f.A=6.6;f.B=11/13;f.E=.619
P=[0,250,405,505,585,647,700,740,775,805,835,865,900,950,1020,1130,1300,1590,2090,None]
def data(lo,hi):
 l=lo/1e3; r=hi/1e3 if hi else 1e9
 a=1.5/(l+r);b=a*l*r
 def fun(t):
  q=1.125-.375**2/(1.125-t)
  return f.funfix([max(a,1e-10),max(b,1e-10),a/t,b/q],0)
 t=round(minimize_scalar(fun,bounds=(1e-6,.999999),method='bounded').x*10000)
 t=max(1,min(9999,t))
 return t,-fun(t/1e4)
for l,r in zip(P,P[1:]):
 t,y=data(l,r);print(l,r,t,y)
