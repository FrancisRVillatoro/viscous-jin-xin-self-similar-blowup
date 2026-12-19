"""Datos aproximados de odd_1, simetrizados exactamente."""
from pathlib import Path
import sys
aqui=Path(__file__).resolve().parent
sys.path.insert(0,str(aqui.parents[1]/'base'/'base'))
from control_perfiles import resolver,np
p=resolver('odd_1',100,1.e-9,0.0125,14,900)
with Path(sys.argv[1]).open('w') as fp:
    np.savetxt(fp,[[0,p.p[1]]],fmt="%.17e")
    m=p.sol(np.arange(1,97)*.25).T[:,:3]
    np.savetxt(fp,np.column_stack([m,m]),fmt="%.17e")
