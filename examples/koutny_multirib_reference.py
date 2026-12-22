"""Load-controlled rigid-road contact with the full §5.2 radial modal operator.

Each stripe has its own inextensible ring. This is a reference solver using
normal-force collocation. It is separate from the Rust runtime and does not
supply vertical stiffness to the vehicle.
"""
import argparse
import csv
import sys
import numpy as np
from scipy.linalg import cho_factor, cho_solve

def active_contact(compliance, gap, load):
    nearest = gap.argmin()
    active = np.array([nearest])
    multiplier = np.array([load])
    for _ in range(1600):
        factor = cho_factor(compliance[np.ix_(active,active)])
        unit, free = cho_solve(factor,np.column_stack([np.ones(len(active)),gap[active]])).T
        depth = (load + free.sum())/unit.sum()
        trial = depth*unit-free
        if np.min(trial) < -1.e-7:
            negative = trial < 0
            step = np.min(multiplier[negative]/(multiplier[negative]-trial[negative]))
            multiplier += step*(trial-multiplier)
            keep = multiplier > 1.e-9
            active, multiplier = active[keep], multiplier[keep]
            continue
        multiplier=trial
        distance=gap+compliance[:,active]@trial-depth
        j=distance.argmin()
        if distance[j] >= -1.e-10:
            result=np.zeros(len(gap))
            result[active]=trial
            return result, depth, distance
        if j in active:
            raise ArithmeticError("active constraint residual failed")
        active=np.append(active,j)
        multiplier=np.append(multiplier,0.)
    raise RuntimeError("contact active set exceeded iteration limit")

def footprint(radius,width,crown,tension,radial,shear,force,camber,ribs,stations):
    phi=np.linspace(-.62,.62,stations)
    m=np.arange(1,257)
    s=np.exp(1j*phi[:,None]*m)*(-np.cos(phi[:,None])+1j*np.sin(phi[:,None])/m)
    s*=np.cos(camber)
    # u=-dv/dphi, giving k_v/n² when the energy is written for radial u.
    stiffness=tension*(m/radius)**2+radial+shear/m**2
    stride=width/ribs
    kernel=((s*(2/(2*np.pi*radius*stride*stiffness)))@s.conj().T).real
    compliance=np.kron(np.eye(ribs),kernel)
    y=-width/2+stride*(.5+np.arange(ribs))
    u2=(y/(width/2))**2
    r=radius-u2*(crown[0]+u2*(crown[1]+u2*crown[2]))
    gap=radius-r[:,None]*np.cos(phi)*np.cos(camber)+y[:,None]*np.sin(camber)
    pressure,h,residual=active_contact(compliance,gap.ravel(),force)
    assert abs(pressure.sum()-force) < 1e-6 and residual.min() >= -1e-10
    normal=pressure.reshape(ribs,stations)
    assert np.max(normal[:,[0,-1]]) < 1e-7
    result=[]
    for pos,strip,radius_y in zip(y,normal,r):
        ids=np.flatnonzero(strip>1.e-8)
        length=0. if not len(ids) else radius_y*(np.sin(phi[ids[-1]]+(phi[1]-phi[0])/2)-np.sin(phi[ids[0]]-(phi[1]-phi[0])/2))
        result.append((pos,length,strip.sum()))
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("tension","radial","shear"):
        parser.add_argument("--"+key,type=float,required=True,help="support or tension per unit tread width")
    p=parser.parse_args()
    wr=csv.writer(sys.stdout)
    wr.writerow(["camber_deg","force_N","ribs","stations","y_m","contact_length_m","rib_force_N"])
    for ribs,stations in [(8,81),(16,121)]:
        for camber in (0,3):
            for force in (4000,8000):
                for row in footprint(.355,.38,[.003,.004,.014],p.tension,p.radial,p.shear,force,np.deg2rad(camber),ribs,stations):
                    wr.writerow((camber,force,ribs,stations,*row))
