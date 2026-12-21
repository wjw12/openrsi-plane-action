import fixedag as f
import numpy as np
f.A=6.6; f.B=11/13; f.E=.619 
def chk(x):
 A,B,E=f.A,f.B,f.E
 y=x+(1-x)*4.035583
 a=x*A+(1-x)*E; b=B;L=A+B*y
 return L*((1.125-a)*(1.125-b)-.375**2)+x*(A*A*(1.125-b)+B*B*(1.125-a)+.75*A*B)
print(chk(0),chk(.5),chk(.99999),chk(1.))
for k in [.29,.4,.51,.6,.67,.71,.75,.78,.8,.81,.82,.84,.88,.93,1.,1.10,1.27,1.6,2.,2.4]:
 X,cost=f.solvef(k,verbose=False)
 c=np.array([.75/k,.75*k]);print(k,-cost,X,'B',c,flush=True)
