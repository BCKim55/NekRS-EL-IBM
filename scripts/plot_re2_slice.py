"""Plot element edges of a 3D .re2 in the z = 0 plane (sphere faces drawn as arcs)."""
import sys, struct, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
def read_re2(fn):
    b=open(fn,'rb').read(); nel=int(b[5:14]); o=84
    xyz=np.zeros((nel,8,3))
    for e in range(nel):
        xyz[e]=np.frombuffer(b[o+8:o+8+192],'<f8').reshape(3,8).T; o+=200
    nc=int(struct.unpack('<d',b[o:o+8])[0]); o+=8
    cur={}
    for _ in range(nc):
        v=struct.unpack('<7d',b[o:o+56]); cur[(int(v[0])-1,int(v[1]))]=v[2:6]; o+=64
    return xyz,cur
EDGES=[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
EFACE={(0,1):(5,),(1,2):(5,),(2,3):(5,),(3,0):(5,),(4,5):(6,),(5,6):(6,),(6,7):(6,),(7,4):(6,)}
def edges_z0(xyz,cur):
    segs=[]
    for e,v in enumerate(xyz):
        for a,b in EDGES:
            if abs(v[a,2])<1e-9 and abs(v[b,2])<1e-9:
                f=EFACE.get((a,b),(None,))[0]
                if f and (e,f) in cur:
                    r=cur[(e,f)][3]; t0,t1=np.arctan2(v[a,1],v[a,0]),np.arctan2(v[b,1],v[b,0])
                    if abs(t1-t0)>np.pi: t1+=2*np.pi*np.sign(t0-t1)
                    t=np.linspace(t0,t1,12); segs.append(np.c_[r*np.cos(t),r*np.sin(t)])
                else: segs.append(v[[a,b],:2])
    return segs
if __name__=='__main__':
    xyz,cur=read_re2(sys.argv[1]); segs=edges_z0(xyz,cur)
    fig,axs=plt.subplots(1,2,figsize=(15,5.2),gridspec_kw=dict(width_ratios=[1.75,1]))
    for ax,(xl,yl) in zip(axs,[((-10.3,25.3),(-10.3,10.3)),((-2.2,2.2),(-2.2,2.2))]):
        for s in segs: ax.plot(s[:,0],s[:,1],color='#257de0',lw=0.5)
        ax.add_patch(plt.Circle((0,0),0.5,color='#3b3b3b',zorder=3))
        ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect('equal'); ax.set_xlabel('x / d'); ax.set_ylabel('y / d')
    axs[0].set_title(f'z = 0 slice, {len(xyz)} elements (flow +x)'); axs[1].set_title('near the sphere: 4 spherical shells + 2 transition layers')
    fig.tight_layout(); fig.savefig(sys.argv[2],dpi=140)
