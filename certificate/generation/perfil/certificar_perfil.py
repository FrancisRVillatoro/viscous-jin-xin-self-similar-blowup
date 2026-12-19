#!/usr/bin/env python3
"""Encierro nodal riguroso por disparo múltiple y Cauchy. Sólo enteros en los tests."""
import csv, hashlib, os, gzip, sys
from fractions import Fraction as Q
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
B=Path(__file__).resolve().parent
SEM=B.parent/'semilla'/'semilla.txt'
GRA=B.parent/'cola'/'grafo.csv'
D=10**95  # factor de escala de todos los coeficientes reales del modelo
RHO=D//10**16  # polidisco para Cauchy
RAD=D//10**26  # encierro nodal final
NUD=96
N=6*NUD+2
CINV=2**72
def test(ok,message='revisar'):
    if not ok: raise ArithmeticError(message)
def up(x,d): # techo de x/d
    test(d>0)
    return -((-x)//d)
def rep(x,d=D):
    # presentación decimal de una cota positiva, por exceso a 5 cifras significativas
    test(x>=0 and d>0)
    if x==0:return "0"
    e=len(str(x))-len(str(d))
    if x*10**max(-e,0)<d*10**max(e,0):e-=1
    m=up(x*10**max(4-e,0),d*10**max(e-4,0))
    return f"{m}e{e-4:+d}"
def semilla():
    lines=SEM.read_text().splitlines()
    test([len(s.split()) for s in lines]==[2]+[6]*NUD,'formato semilla')
    a=[Q(t)*D for s in lines for t in s.split()]
    test(all(v.denominator==1 for v in a),'escala de los datos')
    return [v.numerator for v in a]
def centro(a,b,lado):
    # F = ±a, H = a²/4−b, P regular en r=0.
    z=[[lado*a,a*a//(4*D)-b,0],[lado*D,a//2,0],[0,-D,0]]
    # Cota, multiplicada por D, de la parte no incluida al fijar H.
    e=up(RHO*RHO,4*D)+2
    return z,e
def coef(K,s,n,ini):
    # z=sr−K, 0≤z≤1. Parte constante en las perturbaciones, luego parte lineal.
    T=[]
    for j,(f,h,p) in enumerate(ini):
        F=[f];H=[h];P=[p] if K else [0]*(n+1)
        B=F if j==0 else T[0][0]
        m=1 if j==0 else 2
        for i in range(n+1):
            c=m*sum(u*v for u,v in zip(B,F[::-1]))
            if K==0:P[i]=c//(D*(i+4))
            if i==n:break
            F.append((K*F[i]+(F[i-1] if i else 0)+2*s*(P[i]-H[i]))//(2*s*s*(i+1)))
            H.append((-F[i])//(s*(i+1)))
            if K:P.append((c//D-(4+i)*P[i])//(K*(i+1)))
        T.append((F,H,P))
    return T
def residuos(K,s,T):
    # RN para F,H en escalas 2s²D y sD, RN para P en D².
    out=[]
    for j,(F,H,P) in enumerate(T):
        n=len(F)-1
        test(n>=2)
        A=T[0][0]
        m=1 if j==0 else 2
        F=F+[0,0];H=H+[0,0];P=P+[0,0]
        rf=sum(abs(2*s*s*(i+1)*F[i+1]-K*F[i]-(F[i-1] if i else 0)-2*s*(P[i]-H[i])) for i in range(n+2))
        rh=sum(abs(s*(i+1)*H[i+1]+F[i]) for i in range(n+1))
        rp=0
        for i in range(2*n+1):
            c=m*sum(u*v for u,v in zip(A[max(0,i-n):min(i,n)+1],F[max(0,i-n):min(i,n)+1][::-1]))
            if i<=n:c-=D*(K*(i+1)*P[i+1]+(4+i)*P[i])
            rp+=abs(c)
        out.append((up(rf,2*s*s),up(rh,s),up(rp,D)))
    A=sum(abs(x) for x in T[0][0])
    B=up(RHO*sum(abs(x) for v in T[1:] for x in v[0]),D)
    ef,eh,ep=[out[0][j]+up(RHO*sum(row[j] for row in out[1:]),D) for j in range(3)]
    return ef,eh,ep+up(B*B,D),A+B
def error(K,s,e,dF,dH,dP,C):
    # Bootstrap e<=1, en escala D.
    L=max(up(K+1+4*s,2*s*s),1)
    if K:
        L=max(L,up(2*C+5*D,K*D))
        test(L<100,'coeficiente de Lipschitz')
        bound=3**L*(e+max(dF,dH,up(dP,K)))
    else:
        test(s==4)
        # a = h²/2 + h + h(2C+1)/4 ; denominador para a es 32D
        den=32*D-(D+8*D+2*(2*C+D))
        test(den>0,'contracción central')
        e1=up(32*D*(e+max(dF+up(dP,16),dH)),den)
        bound=max(e1,up((2*C+D)*e1+dP*D,4*D))
        L=0
    test(2*bound<D,'continuación')
    return bound,L
def cola(y):
    f,h,p=y
    test(abs(h)+RHO<10*D and abs(p)+RHO<D,'dominio de cola')
    with GRA.open() as fp:
        rd=csv.DictReader(fp)
        terms=[tuple(int(r[x]) for x in ('n','i','j','c')) for r in rd]
    g=gh=gp=rem=0
    den=D**17*24**64*12
    for n,i,j,c in terms:
        test(0<=n<=32 and min(i,j)>=0 and i+j<=17)
        t=c*(D**(17-i-j))*24**(64-2*n)
        g+=t*h**i*p**j
        if i:gh+=t*i*h**(i-1)*p**j
        if j:gp+=t*j*h**i*p**(j-1)
        if i+j>=2:
            rem+=abs(c)*24**(64-2*n)*10**i*2**(i+j)
    # f−G/12 en valor, derivadas. Error de redondeo en derivadas ≤1/D por componente.
    df=abs(f*den-D*g)
    err=up(df,den)+up(rem*RHO**2,12*24**64*D)+D//10**26+2
    return [D,-(gh*D**2//den),-(gp*D**2//den)],err
def idx(k,lado):
    return 2+(k-1)*6+(0 if lado==1 else 3)
def binom(n):
    from math import comb,lcm
    # T_i = Σ a_j binom(i,j)/binom(n,j) en Bernstein, con denominador común.
    d=lcm(*(comb(n,j) for j in range(n+1)))
    return d,[[comb(i,j)*(d//comb(n,j)) for j in range(i+1)] for i in range(n+1)]
from functools import lru_cache
binom=lru_cache(None)(binom)
def bern(f,q):
    d,b=binom(len(f)-1)
    return up(max(abs(sum(a*t for a,t in zip(f,row))) for row in b),q*d)
def cotas(K,s,T,e):
    # Bernstein sobre el componente independiente de las perturbaciones.
    f,h,p=T[0]
    def porx(a):return [K*i+j for i,j in zip(a+[0],[0]+a)]
    rF=porx(f)
    fp=[i+2*s*(k-j) for i,j,k in zip(rF,h+[0],p+[0])]
    b=max(sum(abs(x) for t in T[1:] for x in t[j]) for j in range(3))
    u=e+up(RHO*b,D)
    local=e+up(RAD*b,D)
    M=bern(rF,2*s)+up((K+1)*u,2*s)
    P=bern(f,1)+u
    Qt=bern(porx(fp),4*s*s)+up((K+1)*(K+1+4*s)*u,4*s*s)
    B3=(bern(porx(porx(rF)),s**3)+up((K+1)**3*u,s**3)) if K>=14*s else 0
    return P,Qt,M,B3,local

def construir(x):
    limites=[0,0,0,0,0]
    filas=[];err=[];datos=[]
    for k in range(NUD):
        for lado in [1,-1]:
            if k==0:
                u,e=centro(*x[:2],lado);old=0
            else:
                old=idx(k,lado);u=[x[old:old+3],[D,0,0],[0,D,0],[0,0,D]];e=0
            m=4 if 1<=k<=3 else 1
            s=4*m
            n=110 if k<5 else 78
            for q in range(m):
                K=k*m+q
                T=coef(K,s,n,u)
                R=residuos(K,s,T)
                e,L=error(K,s,e,*R)
                P,Q,M,A3,u0=cotas(K,s,T,e)
                limites=list(map(max,limites,[P,Q,M,A3,u0]))
                datos.append(dict(lado=lado,P=rep(P),Q=rep(Q),M=rep(M),A3=rep(A3),desvio=rep(u0),K=K,s=s,n=n,L=L,defecto_F=rep(R[0]),defecto_H=rep(R[1]),defecto_P=rep(R[2]),error_tramo=rep(e)))
                u=[[sum(p) for p in t] for t in T]
            ini=idx(k+1,lado)
            for i in range(3):
                row={old+j:-a[i] for j,a in enumerate(u[1:])}
                row[ini+i]=D
                filas.append(row)
                err.append(e+abs(x[ini+i]-u[0][i]))
    for lado in (1,-1):
        a=idx(NUD,lado)
        J,d=cola(x[a:a+3])
        filas.append({a+j:t for j,t in enumerate(J)})
        err.append(d)
    print("P Q M A3 desvío local",*[rep(x) for x in limites])
    test(all(a*b<c*D for a,b,c in zip(limites,[1000,1000,1000,1,10**28],[27813,58650,61349,9647,2325])),"normas del perfil en [0,24]")
    return filas,err,datos
def inversa(filas,err):
    test(len(filas)==len(err)==N,'dimensión')
    archivo=B/'inversa.txt.gz'
    if archivo.exists() and '--nueva-inversa' not in sys.argv:
        with gzip.open(archivo,'rt',encoding='ascii') as fp:
            A=[[int(c) for c in line.split()] for line in fp]
        test(len(A)==N and all(len(row)==N for row in A),'tamaño inversa')
        return auditar(filas,err,A)
    import numpy as np
    J=np.zeros((N,N),dtype=float)
    for i,f in enumerate(filas):
        for j,c in f.items():J[i,j]=c/D
    C=np.linalg.inv(J)
    # A es el entero obtenido, sin hipótesis sobre el error de np.linalg.inv.
    A=[[int(CINV*c) for c in row] for row in C.tolist()]
    valor=auditar(filas,err,A)
    if '--nueva-inversa' in sys.argv:
        datos=''.join(' '.join(str(c) for c in row)+'\n' for row in A)
        archivo.write_bytes(gzip.compress(datos.encode('ascii'),mtime=0))
    return valor
def auditar(filas,err,A):
    Bmax=Qmax=Emax=Kmax=0
    for i,r in enumerate(A):
        res=[0]*N
        res[i]=CINV*D
        for c,fil in zip(r,filas):
            for j,d in fil.items():res[j]-=c*d
        q=sum(abs(c) for c in res)
        e=sum(abs(c)*d for c,d in zip(r,err))
        Bmax=max(Bmax,sum(abs(c) for c in r))
        Qmax=max(Qmax,q)
        Emax=max(Emax,e)
        Kmax=max(Kmax,q*RHO+e*D)
    print("A",rep(Bmax,CINV),"I−AJ",rep(Qmax,CINV*D),"A error",rep(Emax,CINV*D),"razón",rep(Kmax,CINV*D*RHO))
    print("Radio de la imagen",rep(Kmax,CINV*D**2))
    test(Bmax<171*CINV and Qmax*10**12<CINV*D,'inversa')
    test(Kmax*10**30<9950*CINV*D**2 and Kmax<CINV*D*RAD,'imagen')
    test(2*RAD<RHO and Kmax*10**10<CINV*D*(RHO-RAD),'Cauchy')
    return Kmax
def main():
    test(sys.argv[1:] in ([],['--nueva-inversa']),'uso python3 certificar_perfil.py [--nueva-inversa]')
    from subprocess import run
    from sys import executable
    run([executable,str(GRA.parent/'verificar_cola.py')],check=True)
    x=semilla()
    test(10**15*RAD<10**15*x[0]-98168083664714*D<D-10**15*RAD, 'valor central')
    test(10**15*RAD< -10**15*x[1]-109390732600869*D<D-10**15*RAD, 'pendiente central')
    print('n',N,'radio',rep(RHO))
    print("sha256 pasos",hashlib.sha256(SEM.read_bytes()).hexdigest())
    print("sha256 cola",hashlib.sha256(GRA.read_bytes()).hexdigest())
    f,e,t=construir(x)
    test(len(t)==210 and max(e[:-2])*10**33<4610*D,'defectos del interior')
    print('saltos',rep(max(e[:-2])),'cola',rep(max(e[-2:])))
    print('tramos',len(t))
    with (B/'tramos.csv').open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=t[0]);w.writeheader();w.writerows(t)
    inversa(f,e)
    print("NODOS_OK")
if __name__=='__main__':main()
