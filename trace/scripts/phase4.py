exec(open('phase.py').read().split("if __name__")[0])
from phase3 import lnew
def lens(m,n,p): return lnew(m,n,p,.15)
x=np.linspace(0,1,201);y=x+(1-x)*R
def check():
 X=[1.6,.3,.3,.5,2.,.75,1.5,.18]
 for k in np.arange(.49,.65,.01):
  X=solve(k,X)
 X=[.3,.75,.42,.4,.65,1.,.36,.8]
 for k in np.arange(.65,.49,-.01):
  X=solve(k,X)
if __name__=='__main__': check()
