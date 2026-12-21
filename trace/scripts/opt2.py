import numpy as np
import scipy as sp
from scipy.optimize import minimize
c1,c2=(13+np.array([-1,1])*np.sqrt(19))/30
R=(c2/c1)**2
M=np.array([[9,-3],[-3,9]])/8
z,weight=np.polynomial.legendre.leggauss(60)
z=z*z
weight=weight/2
x=np.linspace(0,1,31); y=(1-x)*R+x
def L(m,n): return np.sum(weight/np.sqrt((1+(m+n)*(1-z))*(1+(m-.5)*(1-z))))
def fun(X,k):
 w1,w2,m1,m2,n1,n2=X
 return -(w1*L(m1,n1)*c1+w2*L(m2,n2)*c2)*4*np.pi
def cst(X,k):
 w1,w2,m1,m2,n1,n2=X
 A=w1/m1; B=w2/m2; E=w1/n1; F=w2/n2; G=2*(w1+w2/k**2)
 # post-angle projection residual quadratic, diag A,B minus x/(A+By)[A,B]^[A,B]
 a=A-x*A*A/(A+B*y); b=B-x*B*B/(A+B*y); d=-x*A*B/(A+B*y)
 a=np.r_[a,E]; b=np.r_[b,F]; d=np.r_[d,0.]
 D=G+a+b/k**2-2*d/k
 a1=1.125-a+(a-d/k)**2/D; b1=1.125-b+(d-b/k)**2/D; d1=-.375-d+(a-d/k)*(d-b/k)/D
 return np.r_[1e-10-abs(w1*k*k-w2),1.5-w1*k-w2/k,a1,b1,a1*b1-d1*d1]
def solve(k,X=[1,1,1.,1.,2.,2.]):
 a=minimize(fun,[.75/k,.75*k,1.,1.,2.,2.],args=(k,),method='SLSQP',bounds=[(1e-7,100)]*6, constraints=[dict(type='ineq',fun=cst,args=(k,))], options=dict(ftol=1e-11,maxiter=300))
 print(k,-a.fun,a.x,np.min(cst(a.x,k)),a.success,flush=True)
 return a.x
if __name__=='__main__':
 for k in [.2,.3,.4,.5,.6,.7,.8,.9,1.,1.2,1.5,2]: solve(k)
