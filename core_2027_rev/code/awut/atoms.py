"""Independent recomputation of the hydrogen correspondences from CODATA constants. Measured inputs throughout."""
import numpy as np
import mpmath as mp
from scipy import constants as K
P = lambda k: K.physical_constants[k][0]
al, me, mpr, md, mmu = P('fine-structure constant'), P('electron mass'), P('proton mass'), P('deuteron mass'), P('muon mass')
cR = P('Rydberg constant times c in Hz')
MEAS = dict(f1S2S=2466061413187035., lamb=1057.8e6, hfs=1420405751.768, ae=0.00115965218059)


def compute():
    mu = 1/(1+me/mpr); muD = 1/(1+me/md)
    bohr = cR*mu*.75
    mp.mp.dps = 40; a = mp.mpf(al)
    def dirac(n, j2):
        k = mp.mpf(j2+1)/2; d = k-mp.sqrt(k*k-a*a)
        return 1/mp.sqrt(1+(a/(n-d))**2)-1
    unit = 2*mp.mpf(cR)*mp.mpf(mu)/a**2
    dir12 = float((dirac(2, 1)-dirac(1, 1))*unit); fs = float((dirac(2, 3)-dirac(2, 1))*unit)
    gp = P('proton g factor'); hf = 4/3*gp*(me/mpr)*al**2*2*cR*mu**3
    return dict(bohr_1S2S=bohr, bohr_residual=bohr/MEAS['f1S2S']-1, dirac_1S2S=dir12, dirac_residual=dir12/MEAS['f1S2S']-1,
                fine_2P=fs, lamb_shell=0.0, lamb_measured=MEAS['lamb'], hfs_fermi=hf, hfs_with_ae=hf*(1+MEAS['ae']),
                hfs_residual=hf*(1+MEAS['ae'])/MEAS['hfs']-1, schwinger=al/2/np.pi, schwinger_residual=al/2/np.pi/MEAS['ae']-1,
                isotope_HD=cR*(muD-mu)*.75, mu_muonic=mmu*mpr/(mmu+mpr)/me)
