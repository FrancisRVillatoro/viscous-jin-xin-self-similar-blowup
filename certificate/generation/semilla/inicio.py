"""Datos iniciales de doble precisión para el disparo múltiple."""
from pathlib import Path
import sys
aqui=Path(__file__).resolve().parent
sys.path.insert(0,str(aqui.parent/'base'/'base'))
from control_perfiles import resolver,np
p=resolver('reference',100,1.e-9,0.0125,14,900)
with Path(sys.argv[1]).open('w') as fp:
    np.savetxt(fp,p.p.reshape(1,2),fmt="%.17e")
    np.savetxt(fp,p.sol(np.arange(1,97)*.25).T,fmt="%.17e")
