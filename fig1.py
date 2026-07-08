import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({"font.family":"DejaVu Sans"})
fig,ax=plt.subplots(figsize=(9.4,3.5)); ax.set_xlim(0,100); ax.set_ylim(0,42); ax.axis("off")
def box(x,y,w,h,title,sub,fc,ec="#333",tc="#111",fs=8.5):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.3,rounding_size=1.4",
        fc=fc,ec=ec,lw=1.1))
    ax.text(x+w/2,y+h-3.0,title,ha="center",va="top",fontsize=fs,fontweight="bold",color=tc)
    if sub: ax.text(x+w/2,y+h-6.6,sub,ha="center",va="top",fontsize=6.9,color="#333")
def arrow(x0,y0,x1,y1,color="#444"):
    ax.add_patch(FancyArrowPatch((x0,y0),(x1,y1),arrowstyle="-|>",mutation_scale=11,lw=1.2,color=color))
B="#dfe7f2"; G="#e2efe3"; O="#f6ead2"; GR="#ececec"
# main pipeline row (y~24)
y=25;h=12;w=17.5;gap=1.3;x=1.5
box(x,y,w,h,"Data","Multi-site rs-fMRI\nREST-meta-MDD (primary)\nAAL-116 / Power-264",B); x1=x+w
box(x1+gap,y,w,h,"Connectivity","Pearson FC\n(no Fisher-z, unit diag.)\neigenvalue spectrum",B); x2=x1+gap+w
box(x2+gap,y,w+2,h,"Corrected noise edge","per-ROI phase-randomized\nsurrogates; pooled 99th\npercentile (autocorr-aware)",O); x3=x2+gap+w+2
box(x3+gap,y,w,h,"Validation","i.i.d./AR(1) nulls,\nparallel analysis,\nsimulation grid",G); x4=x3+gap+w
box(x4+gap,y,w-0.5,h,"Signal-mode count","corrected, low-dim.\nscan-length &\nsite characterization",B)
for (xa,xb) in [(x+w,x1+gap),(x2,x2+gap),(x3,x3+gap),(x4,x4+gap)]:
    arrow(xa,y+h/2,xb,y+h/2)
# downstream row (y~6) - smaller, muted, labelled supplementary/external
yd=5.5;hd=11;wd=32
box(6,yd,wd,hd,"External directional comparison","Re-run pipeline on ABIDE\n(independent consortium, different disorder)",GR,ec="#888",tc="#333",fs=8)
box(58,yd,wd,hd,"Downstream probe (Supplementary)","Untrained spectral-GNN stability\n(architectural probe, not a classifier)",GR,ec="#888",tc="#555",fs=8)
# connect from count box down to the two downstream boxes
arrow(x4+gap+ (w-0.5)/2, y, 22, yd+hd, color="#999")
arrow(x4+gap+ (w-0.5)/2, y, 74, yd+hd, color="#999")
ax.text(50,40.5,"Autocorrelation-Corrected Spectral Characterization of FC Dimensionality",
        ha="center",fontsize=9.5,fontweight="bold")
fig.savefig("Fig01_new.pdf",bbox_inches="tight"); fig.savefig("Fig01_new.png",dpi=150,bbox_inches="tight")
print("fig1 saved")
