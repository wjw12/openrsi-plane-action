from phase import *
def lens(m,n,p):
 a=1+(m+n)*(1-z);b=1+(m-.5)*(1-z);d=p*(1-z)
 # clipped h
 h=np.minimum(1.28/a, .99*(1+np.sqrt(1+a/np.maximum(d,1e-8)))/(2*a))
 t=np.cos(np.pi*(np.arange(24)+.5)/48)**2
 r=(a-b)*t[:,None]+b
 return np.sum(weight*np.mean((1+2*d*h+np.sqrt(np.maximum(0,1+4*d*h*(1-r*h))))/(2*(r+d)),axis=0))
def fun1(X,k):
 w1,w2,m1,m2,n1,n2,p1,p2=X
 return -(w1*lens(m1,n1,p1)*c1+w2*lens(m2,n2,p2)*c2)*4*np.pi
def funfix(X,k):
 w1,w2,n1,n2= X
 return fun1(expand(X),k)
def expand(X):
 w1,w2,n1,n2=X
 return np.array([w1,w2,w1/A,w2/B,n1,n2,0,w2*(1/E-1/B)])
def cstf(X,k):
 w1,w2,n1,n2= X
 a=1.125-w1/n1;b=1.125-w2/n2
 return np.r_[1.5-w1*k-w2/k,a,b,a*b-.375**2]
def solvef(k,X=[1.,1.,1.,1.],verbose=True):
 a=minimize(funfix,X,args=(k,),method='SLSQP',bounds=[(1e-6,100)]*4, constraints=[dict(type='ineq',fun=cstf,args=(k,))], options=dict(ftol=1e-11,maxiter=300))
 if verbose:print(k,round(-a.fun,6),a.x.round(6),np.min(cstf(a.x,k)),a.success,flush=True)
 return a.x,a.fun
def testpar(t):
 global A,B,E
 B=t;A=t*.75/(t-.75)
 def f(u):
  global E
  E=u
  a1=cst(expand([1.,.3,1.4,.6]),.9)[1:].reshape(3,-1)[:,:-2].min()
  return a1
 if f(.00001)<0: return
 E=sp.optimize.brentq(f,.00001,1.)
 E*=.998
 res=sp.optimize.minimize_scalar(lambda k:-solvef(k,verbose=False)[1],bounds=(.35,1.3),method='bounded')
 print(A,B,E,res.fun,res.x)
if __name__=='__main__':
 for t in [3,4,5,6,7,8,10,15,30,1000]:testpar(t)
 for k in [.25,.4,.5,.6,.7,.8,1.25,1.5,2.]:solvef(k)
