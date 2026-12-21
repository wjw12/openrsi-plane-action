import numpy as np
from phase4 import *
def lfix(m,n,p):
 zz=(np.polynomial.legendre.leggauss(60)[0]+1)*.5
 a=1+(m+n)*(1-zz**2);b=1+(m-.5)*(1-zz**2);d=p*(1-zz**2)
 h0=np.linspace(0,.35,401).reshape(-1,1,1)
 h=np.minimum((1+h0)/a,(1+np.sqrt(1+a/d))/(2*a))
 t=np.cos(np.pi*(np.arange(64)+.5)/128)**2
 r=(a-b)*t[:,None]+b
 val=np.mean((1+2*d*h+np.sqrt(np.maximum(0,1+4*d*h*(1-r*h))))/(2*(r+d)),axis=1)
 print('mean',np.sum(weight*val.max(axis=0)),np.sum(weight*val[170,:]),'params',h0[:,0,0][val.argmax(axis=0)][::5])
for m,n,p in [(.15,1.2,1.46),(0,1.22,2.02),(.43,1.2,1.05),(0,.75,.75)]:
 print(lens(m,n,p)); lfix(m,n,p)
