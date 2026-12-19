"""Desarrollos del perfil por intervalos diádicos y verificación con enteros.

Hipótesis de entrada: la solución exacta del perfil en cada nudo i/4 difiere
de semilla.txt en a lo sumo 10⁻²⁴ por componente en f,H,P.
"""
from pathlib import Path
from fractions import Fraction
from decimal import Decimal
import csv
D=Path(__file__).resolve().parent
K=1<<156
Esc=1<<58
grado=20
Radio=10**24
def rnd(a,b):
    return (2*a+b)//(2*b)
def techo(a,b):
    return -((-a)//b)
def red(f):
    return rnd(f*Esc,K)
def dyad(R,d):
    return str(Decimal(R)/d)
def panel(v,R,d):
    """x=d*(r_superior−r), radio actual (R−x)/d. Coeficientes en unidades 1/K."""
    f,H,p=[[n] for n in v]
    for j in range(grado):
        z=sum(f[t]*f[j-t] for t in range(j+1))
        f.append(rnd(2*d*(H[j]-p[j])-R*f[j]+(f[j-1] if j else 0),2*(j+1)*d*d))
        H.append(rnd(f[j],(j+1)*d))
        p.append(rnd((j+4)*p[j]*K-z,(j+1)*R*K))
    return f,H,p
def inicial(c):
    F=Fraction(c)*K
    return rnd(F.numerator,F.denominator)
def norma(v):
    return sum(map(abs,v))
def defecto(f,H,p,R,d):
    """Cota redondeada por exceso, en unidades 1/K, de la norma máxima del defecto."""
    n=len(f)-1
    ff=f+[0]*(n+2)
    HH=H+[0]*(n+2)
    pp=p+[0]*(n+2)
    cf=cH=cp=0
    for j in range(2*n+1):
        cf+=abs(2*d*d*(j+1)*ff[j+1]-2*d*(HH[j]-pp[j])+R*ff[j]-(ff[j-1] if j else 0))
        cH+=abs(d*(j+1)*HH[j+1]-ff[j])
        z=sum(f[t]*f[j-t] for t in range(max(0,j-n),min(j,n)+1))
        cp+=abs(K*(R*(j+1)*pp[j+1]-(4+j)*pp[j])+z)
    return max(techo(cf,2*d*d),techo(cH,d),techo(cp,K*(R-1)))
def verifica(f,H,p,R,d,e,fj):
    """Los errores se representan por enteros en unidades 1/K."""
    if R<=1 or d<1:raise ValueError('Panel singular')
    if max(map(abs,fj))>=1<<63:raise OverflowError('No cabe en int64')
    delta=defecto(f,H,p,R,d)
    # Cota de la norma inf de la jacobiana en el tubo de radio uno.
    L=max(techo(K*(4*d+R),2*d*d),techo(K,d),techo(6*K+2*norma(f),R-1))
    if L>=2*K:raise ValueError('La cota exponencial no es aplicable')
    # Para 0<=z<2, exp(z) <= (2+z)/(2-z), al comparar coeficientes.
    fin=techo((2*K+L)*(e+delta),2*K-L)
    if fin>=K:raise ValueError('El tubo no se cierra')
    redondeo=norma([a-b*(K//Esc) for a,b in zip(f,fj,strict=True)])
    if delta*10**34>=1356*K or L*16>13*K:raise ValueError('Defecto o Lipschitz')
    if fin*10**26>=4045*K:raise ValueError('Error interno')
    if (fin+redondeo)*10**20>=1451*K:raise ValueError('Error de perfil excesivo')
    return fin,delta,L,redondeo
def main():
    datos=(D.parent/'semilla'/'semilla.txt').read_text().splitlines()
    out=[];tabla=[]
    if len(datos)!=97 or K%Esc:raise ValueError('Entradas')
    for lado in range(2):
        for i in range(88,2,-1):
            v=list(map(inicial,datos[i].split()[3*lado:3*lado+3]))
            e=techo(K,Radio)+1
            d=16 if i>32 else 32 if i>16 else 64 if i>8 else 128 if i>4 else 256
            for R in range(i*d//4,(i-1)*d//4,-1):
                f,H,p=panel(v,R,d)
                fj=list(map(red,f))
                fin,delta,L,redondeo=verifica(f,H,p,R,d,e,fj)
                tabla.append(dict(lado=1-2*lado,r=dyad(R,d),h=dyad(1,d),entrada=e,
                    defecto=delta,L=L,salida=fin,redondeo=redondeo,total=fin+redondeo))
                out.append(' '.join([dyad(R,d),dyad(1,d)]+list(map(str,fj))))
                v=list(map(sum,(f,H,p)));e=fin
    if len(out)!=1472:raise ValueError('Número de paneles')
    (D/'coef.txt').write_text('\n'.join(out)+'\n')
    with (D/'cotas.csv').open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=tabla[0].keys());w.writeheader();w.writerows(tabla)
    print('Paneles',len(out),'K',K)
    for k in ('defecto','L','salida','redondeo','total'):
        v=max(tabla,key=lambda r:r[k]);print(k,v[k],format(v[k]/K,'.10g'),v['lado'],v['r'])
    print('COEFICIENTES_OK')
if __name__=='__main__':main()
