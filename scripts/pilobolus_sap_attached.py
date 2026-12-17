"""Sap volume trailing the sporangium in Video S3 (sporangium_tracking.mp4 frames, see pilobolus_video_sheet.py).
  python3 scripts/pilobolus_sap_attached.py <frames dir parent> docs/img/pilobolus_sap_attached_videoS3.png
Dark height per column (blur-corrected so the sporangium reads 411 um), counted as an axisymmetric filled cylinder.
The red trail/marker drawn by make_video.py is removed first (alpha a=(R-G)/255, under=G/(1-a); opaque pixels filled from neighbours)."""
import numpy as np, glob, sys
from PIL import Image
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
L=sys.argv[1]; T="/Users/byeong-cheonkim/Library/CloudStorage/OneDrive-UniversityofFlorida/Spore/results/trajectory.csv"
tr=np.genfromtxt(T,delimiter=",",names=True); fs=sorted(glob.glob(L+"/frames/f_*.png"))
def gray(p):
    im=np.asarray(Image.open(p).convert("RGB")).astype(float); R,G,B=im[...,0],im[...,1],im[...,2]
    a=np.clip((R-0.5*(G+B))/255,0,1); u=np.where(a>0.02,0.5*(G+B)/np.maximum(1-a,1e-3),(R+G+B)/3)
    u[a>0.8]=np.nan
    for _ in range(6):
        with np.errstate(all="ignore"): nb=np.nanmean(np.stack([np.roll(u,s,ax) for ax in (0,1) for s in (-1,1)]),axis=0)
        u=np.where(np.isnan(u),nb,u)
    return np.clip(np.nan_to_num(u,nan=128.0),0,255)
X0,X1,Y0,Y1=248,881,96,254; sx=(X1-X0)/16.5; sy=(Y1-Y0)/4.0
bg=np.mean([gray(fs[i]) for i in range(2,12)],axis=0)
def frame(fr):
    im=gray(fs[fr-108])
    j=np.argmin(abs(tr["frame"]-fr)); return im, X0+(tr["x_mm"][j]+4)*sx, Y0+(3-tr["y_mm"][j])*sy
ts,V1,V3=[],[],[]
for fr in range(138,186):
    im,cx,cy=frame(fr); d=bg-im; xs,hs=[],[]
    for c in range(max(X0,int(cx-3.5*sx)),int(cx+0.6*sx)):
        rows=np.arange(int(cy-0.45*sy),int(cy+0.45*sy)); xs.append((c-cx)/sx); hs.append((d[rows,c]>25).sum()/sy)
    x,h=np.array(xs),np.array(hs); blur=h[(x>-0.05)&(x<0.25)].max()-0.411; hc=np.clip(h-blur,0,None)
    v=lambda a,b: np.sum(np.pi*(hc[(x<-a)&(x>-b)]/2)**2/sx)*1e3
    ts.append((fr-123)*20); V1.append(v(0.25,0.6)); V3.append(v(0.25,3.0))
fig=plt.figure(figsize=(15,7.5)); gs=fig.add_gridspec(2,5,height_ratios=[1,1.1])
for k,fr in enumerate([143,153,163,173,183]):
    im,cx,cy=frame(fr); ax=fig.add_subplot(gs[0,k])
    x0,x1,y0,y1=int(cx-3.2*sx),int(cx+0.5*sx),int(cy-0.6*sy),int(cy+0.6*sy)
    ax.imshow(im[y0:y1,x0:x1],cmap="gray",extent=[(x0-cx)/sx,(x1-cx)/sx,-(y1-cy)/sy,-(y0-cy)/sy])
    ax.axvspan(-3.0,-0.25,color="C1",alpha=.08); ax.axvspan(-0.6,-0.25,color="C0",alpha=.15)
    ax.set_title(f"t = {(fr-123)*20} µs"); ax.set_xlabel("x behind sporangium (mm)")
ax=fig.add_subplot(gs[1,:3])
ax.plot(ts,V3,"C1",label="sap within 3 mm behind (orange band)"); ax.plot(ts,V1,"C0",label="sap in the neck 0.25–0.6 mm (blue band)")
ax.axhline(np.pi/6*0.411**3*1e3,color="k",ls="--",lw=1); ax.text(30,38,"sporangium, d 411 µm (video): 36 nL",fontsize=8)
ax.axhline(np.pi/6*0.282**3*1e3,color="k",ls=":",lw=1); ax.text(30,13.5,"sporangium, d 282 µm (Fischer): 12 nL",fontsize=8)
ax.axvspan(460,520,color="grey",alpha=.2); ax.text(465,230,"sheet breaks up",fontsize=8)
ax.set(xlabel="t (µs)",ylabel="volume (nL), axisymmetric, blur-corrected",title="Sap volume carried behind the sporangium (upper bound: sheets counted as filled)",ylim=(0,260)); ax.legend(fontsize=8)
ax=fig.add_subplot(gs[1,3:]); ax.axis("off")
ax.text(0,1,"Video S3, 50 000 fps, 65 µm/px (sporangium = 6 px)\n\n"
"• the sheet/ligaments collapse onto the axis behind the\n  sporangium by 0.9–1.2 ms and travel with it\n"
"• volume within 3 mm behind falls 230 → 30 nL from\n  1.0 to 1.2 ms (sap left behind or thinned below 1 px)\n"
"• at 1.2 ms: ~20–30 nL still within 3 mm, ~5 nL in the neck\n"
"• counted as a filled cylinder → upper bound\n  (film 1–7 µm while it is a sheet)\n"
"• video ends at 1.24 ms (<1 % of the flight)",va="top",fontsize=9.5,family="monospace")
fig.tight_layout(); fig.savefig(sys.argv[2],dpi=110)
for t,a,b in zip(ts,V1,V3):
    if t%200==0: print(t,round(a,1),round(b,1))
