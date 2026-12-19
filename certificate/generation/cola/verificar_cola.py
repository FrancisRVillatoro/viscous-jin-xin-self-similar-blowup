#!/usr/bin/env python3
"""Certificado de cola estacionaria para r>=24. Sólo aritmética entera y racional.
Sin argumentos comprueba grafo.csv. Con --generar escribe la tabla tras verificar.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys
import hashlib

aqui = Path(__file__).resolve().parent
R, N = 24, 32
A, B, E = 13, 2, Q(1,4)         # cotas ponderadas de h, p, a
t0 = Q(1,R**2)
W = A + B + E                    # cota de w
M = Q(114,10**27)                # cota de w menos el grafo polinómico

def exigir(condicion, texto):
    if not condicion:
        raise ArithmeticError(texto)

def sumar_producto(u,v,w,a):
    # Suma a*v*w a u. Cada término de u[i,j] multiplica h^i p^j.
    for (i,j),c in v.items():
        for (k,l),d in w.items():
            idx = (i+k,j+l)
            u[idx] = u.get(idx,0)+a*c*d

def derivada(v,h):
    # h=1 deriva en h, h=0 deriva en p
    return {(i-h,j-1+h): c*(i if h else j)
            for (i,j),c in v.items() if (i if h else j)}

def polinomios(N):
    g = [{(1,0):1,(0,1):-1}]
    cuadrados = []
    for n in range(N):
        u = {k:-2*(2*n+1+4*k[1])*c for k,c in g[n].items()}
        v = {}
        for i in range(n+1):
            sumar_producto(u,g[i],derivada(g[n-i],1),-4)
            sumar_producto(v,g[i],g[n-i],1)
            if i<n:
                sumar_producto(u,cuadrados[i],derivada(g[n-1-i],0),8)
        g.append({k:c for k,c in u.items() if c})
        cuadrados.append(v)
    return g

def norma(v):
    return sum(abs(c)*A**i*B**j for (i,j),c in v.items())

def techo(q,n=14):
    # Redondeo al alza solo para presentación
    f = 10**n
    x = -((-q*f)//1)
    return '%d.%0*d'%(x//f,n,x%f)

def comprobar(g):
    exigir(len(g)==N+1,'Número de coeficientes')
    exigir(all(c and i>=0 and j>=0 and i+j>0 for v in g for (i,j),c in v.items()),'Monomios')
    # Invariancia y contracción en el polidisco |h0|<=10, |p0|<=1.
    mapa = [(10+B+E)/A,(1+2*t0*W**2)/B,2*t0*(3*A+7*B+4*t0*W**2)/E]
    lips = [(B+E)/A,4*t0*W**2/B,2*t0*(3*A+7*B+8*t0*W**2)/E]
    exigir(max(mapa)<1 and max(lips)<Q(81,100),'Contracción exterior')
    print('Razones del mapa, por exceso', *(techo(x,8) for x in mapa))
    print('Lipschitz, por exceso', *(techo(x,8) for x in lips))
    a = [t0**i*norma(v) for i,v in enumerate(g)]
    b = [t0**i*norma(derivada(v,1)) for i,v in enumerate(g)]
    c = [t0**i*norma(derivada(v,0)) for i,v in enumerate(g)]
    # Mide el defecto que queda desde t^(N+1) inclusive.
    F1 = 2*t0*((2*N+1)*a[-1]+4*B*c[-1])
    F2 = 4*t0*sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j>=N)
    F3 = 8*t0*t0*sum(x*y*z for i,x in enumerate(a) for j,y in enumerate(a)
                     for k,z in enumerate(c) if i+j+k>=N-1)
    F = F1 + F2 + F3
    K = 1+2*(1-sum(b[1:]))-4*t0*(W+sum(a))*sum(c)
    exigir(F < M,'Cota residual')
    exigir(K>2,'Cota inferior del exponente')
    print('Normas de G, G_h, G_p, por exceso',techo(sum(a)),techo(sum(b)),techo(sum(c)))
    print('Parte real adicional, por defecto',str((K*10**10)//1)+'/10^10')
    print('Defecto por exceso, unidades 1e-25',techo(10**25*F,12))
    print('Cota adoptada para el error de w',M)
    exigir(2*M/R<Q(1,10**26),'Radio f')
    exigir(20*M/R<Q(1,10**25) and 200*M/R<Q(1,10**24),'Radios f_h y f_p')
    exigir(2*W==Q(61,2) and R*E==6,'Cotas exteriores')
    print('Error de f menor de 1e-26 en el polidisco 10,1')
    print('Errores de f_h y f_p menores de 1e-25 y 1e-24 en el polidisco 9.9,0.99')

def main():
    g = polinomios(N)
    comprobar(g)
    tabla = ('n,i,j,c\n'+''.join(f'{n},{i},{j},{a}\n' for n,v in enumerate(g)
                   for (i,j),a in sorted(v.items()))).encode('ascii')
    p = aqui/'grafo.csv'
    if sys.argv[1:]==['--generar']:
        p.write_bytes(tabla)
    elif sys.argv[1:]:
        raise SystemExit('Uso python3 verificar_cola.py [--generar]')
    exigir(tabla==p.read_bytes(),'grafo.csv difiere de la recurrencia')
    print('SHA256 grafo.csv', hashlib.sha256(tabla).hexdigest())
    print('COLA_OK')

if __name__=='__main__':
    main()
