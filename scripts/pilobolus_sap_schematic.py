"""Video S3 frames next to a same-scale schematic of the sporangium and trailing sap at 0.3/0.5/1.0/1.2 ms.
  python3 scripts/pilobolus_sap_schematic.py <frames dir parent> docs/img/pilobolus_sap_schematic_videoS3.png
Volumes in the captions come from pilobolus_sap_attached.py."""
import numpy as np, glob, sys, warnings; warnings.filterwarnings("ignore")
from PIL import Image
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Rectangle
plt.rcParams["font.family"]=["AppleGothic","DejaVu Sans"]; plt.rcParams["axes.unicode_minus"]=False
L=sys.argv[1]; T="/Users/byeong-cheonkim/Library/CloudStorage/OneDrive-UniversityofFlorida/Spore/results/trajectory.csv"
tr=np.genfromtxt(T,delimiter=",",names=True); fs=sorted(glob.glob(L+"/frames/f_*.png"))
X0,X1,Y0,Y1=248,881,96,254; sx=(X1-X0)/16.5; sy=(Y1-Y0)/4.0
SAP="#378ADD"; SP="#444441"
def line(ax,pts,lw=3): p=np.array(pts); ax.plot(p[:,0],p[:,1],color=SAP,lw=lw,solid_capstyle="round",solid_joinstyle="round")
def dots(ax,pts,r=0.045):
    for x,y in pts: ax.add_patch(Circle((x,y),r,fc=SAP))
def sch(ax,k):
    ax.add_patch(Rectangle((-3,-0.95),2.75,1.9,fill=False,ls=":",ec="0.6"))
    ax.plot([-3.2,-0.3],[0,0],color=SAP,lw=0.8)
    if k==0:
        line(ax,[(-0.62,0.95),(-0.55,0.5),(-0.5,0.15)]); line(ax,[(-0.5,-0.15),(-0.55,-0.5),(-0.6,-0.95)])
        ax.add_patch(Ellipse((-0.42,0),0.42,0.3,fc=SAP,alpha=.85))
    if k==1:
        line(ax,[(-0.45,0.12),(-0.7,0.4),(-0.95,0.75),(-1.1,1.0)]); line(ax,[(-0.45,-0.12),(-0.75,-0.45),(-0.95,-0.8),(-1.05,-1.0)])
        dots(ax,[(-0.95,0.75),(-0.75,-0.45),(-0.95,-0.8),(-1.3,0.3),(-1.35,-0.2)])
        ax.add_patch(Ellipse((-0.4,0),0.35,0.24,fc=SAP,alpha=.85))
    if k==2:
        line(ax,[(-0.5,0.05),(-1.0,0.2),(-1.6,0.3)],lw=4); line(ax,[(-0.6,-0.05),(-1.2,-0.3),(-1.6,-0.55)])
        line(ax,[(-1.0,0.0),(-1.9,0.12)],lw=2.5); dots(ax,[(-1.75,0.35),(-2.0,-0.35),(-2.3,0.1),(-2.6,0.0),(-1.3,0.33)],0.06)
        ax.add_patch(Ellipse((-0.38,0),0.3,0.22,fc=SAP,alpha=.85))
    if k==3:
        ax.add_patch(Ellipse((-0.6,0.0),0.7,0.22,fc=SAP,alpha=.85)); ax.add_patch(Ellipse((-1.3,-0.04),0.8,0.18,fc=SAP,alpha=.7))
        dots(ax,[(-1.9,-0.06),(-2.2,-0.08),(-2.6,-0.12)],0.06)
    ax.add_patch(Circle((0,0),0.205,fc=SP,ec="k",zorder=5))
    ax.annotate("",xy=(0.5,0.75),xytext=(0.1,0.75),arrowprops=dict(arrowstyle="->",color="0.3"))
rows=[(138,"0.3 ms","목 85 nL · 3 mm 내 110 nL\n막이 비행 방향에 수직으로 펼쳐짐 (옆에서 본 원판)"),
      (148,"0.5 ms","목 32 nL · 3 mm 내 104 nL\n막 가장자리가 뒤로 젖혀지며 실·방울로 쪼개짐"),
      (173,"1.0 ms","목 19 nL · 3 mm 내 233 nL (최대)\n실·방울이 축으로 모여 포자를 따라옴"),
      (183,"1.2 ms","목 6.5 nL · 3 mm 내 31 nL\n축을 따라 늘어선 구슬 꼬리 (영상 끝)")]
fig,axs=plt.subplots(4,2,figsize=(12,11))
for k,(fr,lab,txt) in enumerate(rows):
    im=np.asarray(Image.open(fs[fr-108]).convert("RGB")); j=np.argmin(abs(tr["frame"]-fr))
    cx=X0+(tr["x_mm"][j]+4)*sx; cy=Y0+(3-tr["y_mm"][j])*sy
    x0,x1,y0,y1=int(cx-3.2*sx),int(cx+0.6*sx),max(int(cy-1.0*sy),0),int(cy+1.0*sy)
    ax=axs[k,0]; ax.imshow(im[y0:y1,x0:x1],extent=[(x0-cx)/sx,(x1-cx)/sx,-(y1-cy)/sy,-(y0-cy)/sy])
    for xv,c in ((-0.25,"C0"),(-0.6,"C0"),(-3.0,"C1")): ax.axvline(xv,color=c,lw=.7,ls="--")
    ax.set_ylabel(f"{lab}\n\ny (mm)",fontsize=11)
    sch(axs[k,1],k); axs[k,1].text(-3.15,-1.0,txt,fontsize=9.5,va="bottom")
    for a in axs[k]: a.set_xlim(-3.2,0.6); a.set_ylim(-1.1 if a is axs[k,1] else -1,1); a.set_aspect("equal"); a.tick_params(labelsize=8)
axs[0,0].set_title("Video S3 프레임 (포자 중심 기준, 65 µm/px)",fontsize=11)
axs[0,1].set_title("모식도 (같은 축척)",fontsize=11)
for a in axs[-1]: a.set_xlabel("포자 뒤 거리 x (mm)")
fig.text(0.02,0.012,"빨간 선·원: 추적 영상의 궤적/마커 표시 (sap 아님). 파란 점선: 목 구간 0.25–0.6 mm, 주황 점선: 측정 창 끝 3 mm.\n"
"부피는 빨간 표시를 제거한 뒤 축대칭 원기둥으로 계산한 상한. 축의 가는 선: 해상도(65 µm) 이하의 실. 포자 d 411/282 µm = 36/12 nL.",fontsize=9)
fig.tight_layout(rect=(0,0.04,1,1)); fig.savefig(sys.argv[2],dpi=120)
