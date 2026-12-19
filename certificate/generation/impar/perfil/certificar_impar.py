#!/usr/bin/env python3
"""Encierro nodal de odd_1 en el espacio completo de dos semiejes.
Reutiliza la propagación y el grafo de la prueba de referencia.
"""
from pathlib import Path
import sys, csv, gzip, hashlib, subprocess
sys.dont_write_bytecode=True
B=Path(__file__).resolve().parent
RAIZ=B.parents[1]
sys.path.insert(0,str(RAIZ/'perfil'))
import certificar_perfil as c
# El modelo común lee esta ruta. El grafo conserva su ruta original.
c.SEM=B.parent/'semilla'/'semilla.txt'
D,N,CINV,RHO,RAD=c.D,c.N,c.CINV,c.RHO,c.RAD
test,rep=c.test,c.rep
def comprobar_inversa(filas,err,nueva):
    """Prueba en enteros del producto A J y del radio de la imagen."""
    archivo=B/'inversa.txt.gz'
    test(len(filas)==len(err)==N,'dimensión del problema')
    if nueva:
        import numpy as np
        J=np.zeros((N,N))
        for i,row in enumerate(filas):
            for j,d in row.items():
                J[i,j]=d/D
        A=[[int(CINV*a) for a in row] for row in np.linalg.inv(J).tolist()]
    else:
        with gzip.open(archivo,'rt',encoding='ascii') as fp:
            A=[[int(y) for y in row.split()] for row in fp]
    test(len(A)==N and all(len(row)==N for row in A),'tamaño de la inversa')
    # q representa la suma absoluta de cada fila de I-AJ en escala CINV*D.
    # e representa el término de |A| por los errores en la misma escala.
    Bmax=Qmax=Emax=Kmax=0
    for i,row in enumerate(A):
        res=[0]*N
        res[i]=CINV*D
        for a,fila in zip(row,filas):
            for j,d in fila.items():
                res[j]-=a*d
        q=sum(map(abs,res))
        e=sum(abs(a)*d for a,d in zip(row,err))
        Bmax=max(Bmax,sum(map(abs,row)))
        Qmax=max(Qmax,q)
        Emax=max(Emax,e)
        Kmax=max(Kmax,q*RHO+e*D)
    print("A",rep(Bmax,CINV),"I−AJ",rep(Qmax,CINV*D),"A error",rep(Emax,CINV*D),"razón",rep(Kmax,CINV*D*RHO))
    print("Radio de la imagen",rep(Kmax,CINV*D**2))
    test(Bmax<172*CINV and Qmax*10**12<CINV*D,'inversa impar')
    test(Kmax*10**30<9950*CINV*D**2 and Kmax<CINV*D*RAD,'imagen')
    test(2*RAD<RHO and Kmax*10**10<CINV*D*(RHO-RAD),'Cauchy')
    if nueva:
        texto=''.join(' '.join(map(str,row))+'\n' for row in A)
        archivo.write_bytes(gzip.compress(texto.encode('ascii'),mtime=0))
    print('sha256 inversa',hashlib.sha256(archivo.read_bytes()).hexdigest())

def main():
    test(sys.argv[1:] in ([],['--nueva-inversa']),'uso python3 certificar_impar.py [--nueva-inversa]')
    subprocess.run([sys.executable,str(c.GRA.parent/'verificar_cola.py')],check=True)
    x=c.semilla()
    test(x[0]==0,'a distinto de cero')
    test(all(x[i:i+3]==x[i+3:i+6] for i in range(2,N,6)),'ternas distintas')
    test(10**15*RAD < -10**15*x[1]-218140068000712*D < D-10**15*RAD,'pendiente impar')
    print('n',N,'radio',rep(RHO),'simetría exacta OK')
    print('sha256 pasos',hashlib.sha256(c.SEM.read_bytes()).hexdigest())
    print('sha256 cola',hashlib.sha256(c.GRA.read_bytes()).hexdigest())
    f,e,t=c.construir(x)
    test(len(t)==210 and max(e[:-2])*10**33<4610*D,'defectos del interior')
    print('saltos',rep(max(e[:-2])),'cola',rep(max(e[-2:])))
    print('tramos',len(t))
    comprobar_inversa(f,e,'--nueva-inversa' in sys.argv)
    with (B/'tramos.csv').open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=t[0]);w.writeheader();w.writerows(t)
    print('NODOS_IMPAR_OK')
if __name__=='__main__':main()
