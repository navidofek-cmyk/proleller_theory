# -*- coding: utf-8 -*-
# Zukovskeho virova teorie vrtule + variacni optimum cirkulace (Lagrange K).
# Verne prepsano z tveho skriptu do Py3 (jen print + fsolve[0], zadny plot).
import numpy as np
from scipy.optimize import fsolve

def cirkulation_solve_newton(K,v_oo,n_sec,p_mot,rho,d,D,mu,n_r):
    omega = 2*np.pi*n_sec
    r0 = d/2.0; rk = D/2.0
    r0b = r0/float(rk); rkb = rk/float(rk)
    rb = np.linspace(r0b,rkb,n_r)
    V0b = v_oo/(rk*omega)
    Cb0 = 0.00002
    CbK = np.zeros(n_r)
    def make_fce(i):
        return lambda Cb: (2.0*rb[i]-2.0*Cb/rb[i]-2.0*mu[i]*(1.0/2.0*V0b+1.0/2.0*pow(V0b*V0b+4.0*Cb-4.0*Cb*Cb,0.5))+2.0*Cb*(-1.0/rb[i]-1.0/4.0*mu[i]/pow(V0b*V0b+4.0*Cb-4.0*Cb*Cb,0.5)*(4.0-8.0*Cb))+2.0*K*rb[i]*(1.0/2.0*V0b+1.0/2.0*pow(V0b*V0b+4.0*Cb-4.0*Cb*Cb,0.5)+mu[i]*(rb[i]-Cb/rb[i]))+2.0*K*Cb*rb[i]*(1.0/4.0/pow(V0b*V0b+4.0*Cb-4.0*Cb*Cb,0.5)*(4.0-8.0*Cb)-mu[i]/rb[i]))
    for i in range(n_r):
        CbK[i] = fsolve(make_fce(i),Cb0)[0]
    V1b=np.zeros(n_r); U1b=np.zeros(n_r); dNrb=np.zeros(n_r)
    for i in range(n_r):
        V1b[i] = V0b/2.0 + pow(V0b*V0b/4.0 + CbK[i]*(1-CbK[i]),0.5)
        U1b[i] = rb[i] - CbK[i]/rb[i]
        dNrb[i] = 2*CbK[i]*(V1b[i] + mu[i]*U1b[i])*rb[i]
    dNb = np.array([(dNrb[i]+dNrb[i+1])*abs(rb[i]-rb[i+1])/2.0 for i in range(n_r-1)])
    S = np.pi*(rk*rk - r0*r0)
    N = 2.0*rho*S*pow(rk*omega,3)*sum(dNb)
    return N - p_mot, CbK, N

def cirkulation_solve(K,v_oo,n_sec,p_mot,rho,d,D,mu,cl,n_r,k):
    omega = 2*np.pi*n_sec
    r0 = d/2.0; rk = D/2.0
    rb = np.linspace(r0/rk,1.0,n_r); rr = np.linspace(r0,rk,n_r)
    V0b = v_oo/(rk*omega); Cb0 = 0.00002
    CbK = np.zeros(n_r)
    def make_fce(i):
        return lambda Cb: (2.0*rb[i]-2.0*Cb/rb[i]-2.0*mu[i]*(1.0/2.0*V0b+1.0/2.0*pow(V0b*V0b+4.0*Cb-4.0*Cb*Cb,0.5))+2.0*Cb*(-1.0/rb[i]-1.0/4.0*mu[i]/pow(V0b*V0b+4.0*Cb-4.0*Cb*Cb,0.5)*(4.0-8.0*Cb))+2.0*K*rb[i]*(1.0/2.0*V0b+1.0/2.0*pow(V0b*V0b+4.0*Cb-4.0*Cb*Cb,0.5)+mu[i]*(rb[i]-Cb/rb[i]))+2.0*K*Cb*rb[i]*(1.0/4.0/pow(V0b*V0b+4.0*Cb-4.0*Cb*Cb,0.5)*(4.0-8.0*Cb)-mu[i]/rb[i]))
    for i in range(n_r):
        CbK[i] = fsolve(make_fce(i),Cb0)[0]
    V1b=np.zeros(n_r); U1b=np.zeros(n_r); W1b=np.zeros(n_r); beta1=np.zeros(n_r)
    dTrb=np.zeros(n_r); dNrb=np.zeros(n_r); dQrb=np.zeros(n_r)
    phi=np.zeros(n_r); clr=np.zeros(n_r); alfa=np.zeros(n_r); br_b=np.zeros(n_r); br=np.zeros(n_r)
    for i in range(n_r):
        V1b[i] = V0b/2.0 + pow(V0b*V0b/4.0 + CbK[i]*(1-CbK[i]),0.5)
        U1b[i] = rb[i] - CbK[i]/rb[i]
        W1b[i] = pow(V1b[i]*V1b[i] + U1b[i]*U1b[i],0.5)
        beta1[i] = np.arctan(V1b[i]/U1b[i])*180/np.pi
        dTrb[i] = 2*CbK[i]*(U1b[i] - mu[i]*V1b[i])
        dNrb[i] = 2*CbK[i]*(V1b[i] + mu[i]*U1b[i])*rb[i]
        dQrb[i] = 2*CbK[i]*(V1b[i] + mu[i]*U1b[i])
    for i in range(n_r):
        clr[i]=cl[i]; alfa[i]=10.5384155*clr[i]-4.3312500; phi[i]=alfa[i]+beta1[i]
        br_b[i]=2*CbK[i]/(clr[i]*W1b[i]); br[i]=4*np.pi*rk*br_b[i]/k
    dTb=np.array([(dTrb[i]+dTrb[i+1])*abs(rb[i]-rb[i+1])/2.0 for i in range(n_r-1)])
    dNb=np.array([(dNrb[i]+dNrb[i+1])*abs(rb[i]-rb[i+1])/2.0 for i in range(n_r-1)])
    dQb=np.array([(dQrb[i]+dQrb[i+1])*abs(rb[i]-rb[i+1])/2.0 for i in range(n_r-1)])
    S=np.pi*(rk*rk-r0*r0)
    N=2.0*rho*S*pow(rk*omega,3)*sum(dNb)
    T=2.0*rho*S*pow(rk*omega,2)*sum(dTb)
    Q=2.0*rho*S*pow(rk*omega,2)*sum(dQb)
    ny=v_oo*T/N
    return N-p_mot,CbK,N,T,N/(2*np.pi*n_sec),ny,N/p_mot,rb,phi,br,rr,dTrb,dTb,None,None,U1b,V1b

def optimal(v_oo,n_sec,p_mot,rho,d,D,mu,cl,n_r,k):
    x=np.zeros(100); efce=np.zeros(100)
    x[0]=-0.1; x[1]=-0.15
    efce[0]=cirkulation_solve_newton(x[0],v_oo,n_sec,p_mot,rho,d,D,mu,n_r)[0]
    efce[1]=cirkulation_solve_newton(x[1],v_oo,n_sec,p_mot,rho,d,D,mu,n_r)[0]
    i=1
    for i in range(1,100):
        if abs(x[i]-x[i-1])<1e-8: break
        efce[i]=cirkulation_solve_newton(x[i],v_oo,n_sec,p_mot,rho,d,D,mu,n_r)[0]
        df=(efce[i]-efce[i-1])/(x[i]-x[i-1])
        x[i+1]=x[i]-efce[i]/df
    K=x[i]
    out=cirkulation_solve(K,v_oo,n_sec,p_mot,rho,d,D,mu,cl,n_r,k)
    return K,out

if __name__=="__main__":
    n_r=20; v_oo=50.1; n_sec=2100/60.0; p_mot=70000.0; rho=1.225
    D=1.8; d=D*0.3
    mu=np.array([0.023]*n_r); cl=np.array([0.7]*n_r); k=2
    K,out=optimal(v_oo,n_sec,p_mot,rho,d,D,mu,cl,n_r,k)
    _,CbK,N,T,Mk,ny,nymot,rb,phi,br,rr,dTrb,dTb,_,_,U1b,V1b=out
    print("  Lagrange K       = %.5f" % K)
    print("  TAH   T          = %8.1f N" % T)
    print("  vykon N          = %8.1f W  (motor %.0f)" % (N,p_mot))
    print("  ucinnost ny      = %8.4f" % ny)
    print("  Mtip             = %.3f" % (2*np.pi*n_sec*D/2.0/340.0))
    print("  M075             = %.3f" % (2*np.pi*n_sec*D/2.0*0.75/340.0))
    print("  optimum cirkulace Cb(r/R):")
    for i in range(0,n_r,2):
        print("    r/R=%.2f  Cb=%.4f  beta=%.1f  chord=%.3f" % (rb[i], CbK[i], phi[i], br[i]))

    print("\n// C++ arrays (r/R absolutni na R=0.9):")
    print("const std::vector<double> xi_z = {" + ", ".join(f"{v:.4f}" for v in rb) + "};")
    print("const std::vector<double> b_z  = {" + ", ".join(f"{v:.4f}" for v in phi) + "};")
    print("const std::vector<double> c_z  = {" + ", ".join(f"{v:.4f}" for v in br) + "};")
