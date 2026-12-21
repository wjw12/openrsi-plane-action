from phase4 import *
from phase import solve as solve_orig
def solve(k,X=[1.,1.,1.,1.,2.,2.,2.,2.]):
 a=minimize(fun,X,args=(k,),method='SLSQP',bounds=[(1e-6,100)]*8, constraints=[dict(type='ineq',fun=cst,args=(k,))], options=dict(ftol=1e-9,maxiter=300))
 print(k,round(-a.fun,6),a.x.round(5),np.min(cst(a.x,k)),a.success,flush=True)
 return a.x
def cst(X,k):
 w1,w2,m1,m2,n1,n2,p1,p2=X
 A=w1/m1; B=w2/m2; E=w1/n1; F=w2/n2
 cm=w1/(m1+p1);cn=w2/(m2+p2)
 a=x*y*B+(1-x)*cm;b=x/y*B+(1-x/y)*cn;d=-x*B
 a=np.r_[a,E]; b=np.r_[b,F]; d=np.r_[d,0.]
 a1=1.125-a; b1=1.125-b; d1=-.375-d
 return np.r_[1.5-w1*k-w2/k,a1,b1,a1*b1-d1*d1]
if __name__=='__main__':
 X=[1.6,.3,.00001,.5,2.,.75,1.5,.18]
 for k in [.4,.5,.6,.7,.75,.8,.85,.9,1.,1.1,1.25,1.35,1.5,2,3]:
  X=solve(k,X)
