from phase4 import *
def solve2(k,X):
 def expand(x): return np.r_[.75/k,.75*k,x]
 a=minimize(lambda x:fun(expand(x),k),X,method='SLSQP',bounds=[(1e-6,100)]*6, constraints=[dict(type='ineq',fun=lambda x:cst(expand(x),k)[1:])], options=dict(ftol=1e-9,maxiter=300))
 print(k,round(-a.fun,6),a.x.round(5),np.min(cst(expand(a.x),k)),a.success,flush=True)
 return a.x
if __name__=='__main__':
 for k in [.15,.25,.35,.4,.45,.5,.55,.6,.65,.7,.75,.8,.85,.9,.95,1.,1.1,1.25,1.5,2]:
  X=solve2(k,[.4,.4,1.,1.,1.,1.])
