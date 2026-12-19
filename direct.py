"""Optional floating-point cross-check, separate from the exact proof."""
import math
from pathlib import Path

import numpy as np

# Check the determinant correction and the real-linear source decomposition.
# The input includes arbitrary first derivatives at one point per sample.
def local_checks():
    rng = np.random.default_rng(291)
    def real():
        return rng.normal(size=4000)
    def complex_sample():
        return real()+1j*real()
    u, v, H, X1, X2 = [complex_sample() for _ in range(5)]
    K, e, o, chi, chi_t, chi_x = [real() for _ in range(6)]
    N = 1.3
    def weight(w):
        return e*w.real+1j*o*w.imag
    b = np.conj(v)
    t1 = H*u+K*np.conj(u)+weight(v)/N-1j*X1
    t2 = -H*b-K*v-weight(np.conj(u))/N-1j*X2
    norm = abs(u)**2+abs(v)**2
    phase = np.exp(-1j*chi)

    def det(sign, rotate):
        z = sign*1j
        angle = chi_t+z*chi_x
        A, B = t1+z*X1, t2+z*X2
        if rotate:
            A = phase*(A-1j*angle*u)
            B = np.conj(phase)*(B+1j*angle*b)
            return (np.conj(phase)*b*A-phase*u*B)/norm
        return (b*A-u*B)/norm
    alpha = 2*u*b/norm
    gamma = (u**2+b**2)/norm
    expected = H*alpha + 2*K*(u*v).real/norm + (e+o+(e-o)*gamma)/(2*N)
    np.testing.assert_allclose(det(1,False),expected,atol=2e-12)
    for sign in (1,-1):
        expected = det(sign,False)-1j*alpha*(chi_t+sign*1j*chi_x)
        np.testing.assert_allclose(det(sign,True),expected,atol=2e-12)
    print("Local source and rotation checks passed")


def frequency_check(A,B,E,c1,c2):
    # Build the residual matrix from projected real 2-vectors, then test its spectrum.
    theta = np.linspace(0,np.pi,4097)
    M = np.array([[9,-3],[-3,9]])/8
    floor = 1
    for t in theta:
        v = np.array([np.cos(t), c1*np.sin(t)])
        w = np.array([np.cos(t), c2*np.sin(t)])
        psi = np.array([A,B])*v[0]/(A*v@v + B*w@w)
        chi = (1-E/A)*v[1]/(v@v)*np.array([1,0])
        L = np.array([[1.,0],[0,0]])-np.outer(v,psi)+np.outer([-v[1],v[0]],chi)
        R = np.array([[0.,1],[0,0]])-np.outer(w,psi)
        F = A*L.T@L+B*R.T@R+A*E/(A-E)*(v@v)*np.outer(chi,chi)
        floor = min(floor,np.linalg.eigvalsh(M-F)[0])
    assert floor > -1e-12
    print("Frequency matrix sample passed")


def sphere(m,n,p):
    # Evaluate the quadratic root directly on a finer azimuthal grid.
    if m==0:
        return 0
    z = np.arange(4097)/4096
    a = 1+(m+n)*(1-z[:-1]**2)
    b = 1+(m-.5)*(1-(z[:-1] if m>=.5 else z[1:])**2)
    d = p*(1-z[:-1]**2)
    h = np.zeros_like(d)
    if p>0:
        h = np.minimum(1.31/a,2/(a+b))
        h = np.minimum(h,.99*(1+np.sqrt(1+a/d))/(2*a))
    phi = (np.arange(128)+.5)*np.pi/256
    r = np.cos(phi[:,None])**2*a+np.sin(phi[:,None])**2*b
    delta = (1+2*d*h)**2-4*(r+d)*d*h**2
    assert delta.min()>0
    g = (1+2*d*h+np.sqrt(delta))/(2*(r+d))
    return np.mean(g)


def main():
    local_checks()
    A,B,E = 6.6,11/13,.619
    c1,c2 = (13+np.array([-1,1])*math.sqrt(19))/30
    frequency_check(A,B,E,c1,c2)
    # Use only the endpoints, weights and reported floors as input data.
    gvals = (9999,9316,8968,8732,8550,8407,8292,8200,8121,8049,7977,
             7899,7799,7660,7457,7154,6690,5988,1)
    lines = Path(__file__).with_name("check_output.txt").read_text().splitlines()[1:-1]
    assert len(gvals)==len(lines)
    estimates = []
    for line,G in zip(lines,gvals):
        lo,hi,val = line.split()
        l = float(lo)/1000
        if hi=="None":
            u,v = 0,1.5*l
        else:
            r = float(hi)/1000
            u,v = 1.5/(l+r),1.5*l*r/(l+r)
        s = G/10000
        t = 1.125-.375**2/(1.125-s)
        total = 4*np.pi*(u*c1*sphere(u/A,u/s,u/E-u/A) + v*c2*sphere(v/B,v/t,0))
        assert total >= float(val)-1e-9
        estimates.append(total)
    print(f"Minimum direct estimate over {len(lines)} rows {min(estimates):.8f}")


if __name__=="__main__":
    main()
