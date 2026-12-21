from opt import *
def lens(m,n,p):
 a=m+n;b=m-.5
 # midpoint h(z). D=D0+p t(1-hD)^2; Dmax,min enlarged with uniform bias E0(t)
 t=1-z
 h=1/(1+(a+b)*t/2)
 E=p*t*((a-b)*t*h/2)**2
 # instead choose h such that both extrema within, h'=1/(1+(a+b)*t/2 + E), E safe
 return np.sum(weight/np.sqrt((1+a*t+E)*(1+b*t+E)))
def fun(X,k):
 w1,w2,m1,m2,n1,n2,p1,p2=X
 return -(w1*lens(m1,n1,p1)*c1+w2*lens(m2,n2,p2)*c2)*4*np.pi
def cst(X,k):
 w1,w2,m1,m2,n1,n2,p1,p2=X
 A=w1/m1; B=w2/m2; E=w1/n1; F=w2/n2
 # diagonal H after projected gauge
 cm=w1/(m1+p1);cn=w2/(m2+p2)
 L=A+B*y
 a=A-x*A*A/L-(1-x)*(A-cm); b=B-x*B*B/L-(1-x/y)*(B-cn); d=-x*A*B/L
 a=np.r_[a,E]; b=np.r_[b,F]; d=np.r_[d,0.]
 a1=1.125-a; b1=1.125-b; d1=-.375-d
 return np.r_[1.5-w1*k-w2/k,a1,b1,a1*b1-d1*d1]
def solve(k,X=[1.,1.,1.,1.,2.,2.,2.,2.]):
 a=minimize(fun,X,args=(k,),method='SLSQP',bounds=[(1e-6,100)]*8, constraints=[dict(type='ineq',fun=cst,args=(k,))], options=dict(ftol=1e-9,maxiter=300))
 print(k,round(-a.fun,6),a.x.round(5),np.min(cst(a.x,k)),a.success,flush=True)
 return a.x
if __name__=='__main__':
 for k in [.2,.25,.3,.35,.375,.4,.425,.45,.475,.5,.525,.55,.6,.7,.8,.9,1.,1.2,1.5,2]: solve(k)
