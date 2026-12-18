"""Range/height ODE (Schiller-Naumann + Clift) for the projectile sizes Buller (1934, VI) reports for his record shots."""
import numpy as np
rho_a, mu, g = 1.2, 1.8e-5, 9.81
def fly(m, d, U0, th, dt=2e-5):
    A=np.pi*d*d/4; x=y=ymax=0; u=U0*np.cos(th); v=U0*np.sin(th)
    while True:
        U=np.hypot(u,v); Re=rho_a*U*d/mu
        Cd=24/Re*(1+0.15*Re**0.687)+0.42/(1+42500*Re**-1.16) if Re>0 else 0
        k=0.5*rho_a*Cd*A*U/m
        x+=u*dt; y+=v*dt; u-=k*u*dt; v-=(g+k*v)*dt; ymax=max(ymax,y)
        if y<0 and v<0: return x, ymax
sph=lambda d,rho=1100: rho*np.pi/6*d**3
print("Buller VI: vertical max 1.84 m, horizontal max 2.45 m (P. kleinii), 2.63 m (P. longipes), 45-50 deg; largest sporangia (d 0.54 mm) + large sap drop")
for lab,m,d in [("d 282 um, 16.13 ug (our old case)",16.13e-9,282e-6),
                ("P&C projectile 11 ug, d 282 um",11e-9,282e-6),
                ("d 540 um sphere, rho 1100 (91 ug)",sph(540e-6),540e-6),
                ("d 540 um + 90 nL sap hidden (181 ug)",sph(540e-6)+90e-12*1000,540e-6),
                ("d 540 um + 90 nL as one sphere",sph(540e-6)+90e-12*1000,(6*(sph(540e-6)/1100+90e-12)/np.pi)**(1/3))]:
    out=[]
    for U0 in (10,14,20):
        X,_=fly(m,d,U0,np.radians(45)); _,H=fly(m,d,U0,np.radians(89.9)); out.append(f"{U0:>2} m/s: {X:4.2f} / {H:4.2f}")
    print(f"{lab:40s} | "+" | ".join(out))
print("(horizontal at 45 deg / vertical height, m)")
