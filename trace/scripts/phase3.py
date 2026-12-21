from phase import *
def lnew(m,n,p,h0=0):
 a=1+(m+n)*(1-z);b=1+(m-.5)*(1-z);d=p*(1-z)
 h=np.minimum((1+h0)/a,(1+np.sqrt(1+a/d))/(2*a))
 def D(r,h): return 2*(r+d)/(1+2*d*h+np.sqrt(np.maximum(0,1+4*d*h*(1-r*h))))
 return np.sum(weight/np.sqrt(D(a,h)*D(b,h)))
def best(m,n,p):
 h0=np.linspace(0,.5,400).reshape(-1,1)
 a=1+(m+n)*(1-z);b=1+(m-.5)*(1-z);d=p*(1-z)
 h=np.minimum((1+h0)/a,(1+np.sqrt(1+a/d))/(2*a))
 def D(r,h): return 2*(r+d)/(1+2*d*h+np.sqrt(np.maximum(0,1+4*d*h*(1-r*h))))
 return np.sum(weight*np.max(1/np.sqrt(D(a,h)*D(b,h)),axis=0))
if __name__=='__main__':
 for k in [.4,.45,.5,.525,.55,.575,.6,.625,.65,.7,.75]:
  for w,c in [(1.5/k,c1),(1.5*k,c2)]:
   print(k,w,*[round(4*np.pi*c*w*lnew(0,w,w,h),6) for h in [0,.05,.1,.15]],round(4*np.pi*c*w*best(0,w,w),6))
