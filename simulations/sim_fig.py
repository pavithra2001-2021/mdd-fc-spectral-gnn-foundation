import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9,"axes.splines.top" if False else "axes.grid":False,
 "savefig.bbox":"tight","font.family":"DejaVu Sans"})
g=json.load(open("sim_min_results.json")); sig=json.load(open("sim_signal_results.json"))
noise={r["rho"]:r for r in g["grid"] if r["block"]=="noise" and r["N"]==116 and r["T"]==190}
rhos=[0.0,0.4,0.6,0.8]
naive=[noise[r]["naive"] for r in rhos]; corr=[noise[r]["corr99"] for r in rhos]
C_NAIVE="#c44e52"; C_CORR="#4c72b0"; C_T="#55a868"
fig,ax=plt.subplots(1,3,figsize=(9.2,2.9))
# A: false modes vs rho
ax[0].axhline(0,color="#888",lw=1,ls=":")
ax[0].plot(rhos,naive,"-o",color=C_NAIVE,label="naive MP",ms=5)
ax[0].plot(rhos,corr,"-s",color=C_CORR,label="corrected (99th)",ms=5)
ax[0].set_xlabel(r"AR(1) autocorrelation $\rho$"); ax[0].set_ylabel("false signal modes\n(pure noise, truth = 0)")
ax[0].set_title("A  Specificity under autocorrelation",fontsize=9,loc="left"); ax[0].legend(frameon=False,fontsize=8)
ax[0].set_ylim(-1,13)
# B: recovery at amp=0.25
s={ (r["k"],r["amp"]):r for r in sig }
ks=[3,5]; amp=0.25
truth=ks; corrk=[s[(k,amp)]["corr99"] for k in ks]; naivek=[s[(k,amp)]["naive"] for k in ks]
x=np.arange(len(ks)); w=0.26
ax[1].bar(x-w,truth,w,color=C_T,label="true rank")
ax[1].bar(x,corrk,w,color=C_CORR,label="corrected")
ax[1].bar(x+w,naivek,w,color=C_NAIVE,label="naive")
ax[1].set_xticks(x); ax[1].set_xticklabels([f"k={k}" for k in ks])
ax[1].set_ylabel("estimated signal modes"); ax[1].set_title(r"B  Recovery (planted signal + AR $\rho$=0.6)",fontsize=9,loc="left")
ax[1].legend(frameon=False,fontsize=8)
for xi,v in zip(x-w,truth): ax[1].text(xi,v+0.1,str(int(v)),ha="center",fontsize=7)
for xi,v in zip(x,corrk): ax[1].text(xi,v+0.1,str(v),ha="center",fontsize=7)
for xi,v in zip(x+w,naivek): ax[1].text(xi,v+0.1,str(v),ha="center",fontsize=7)
# C: B sensitivity
bs=g["bsens"]; Bv=[b["B"] for b in bs]; cB=[b["corr99"] for b in bs]; nB=[b["naive"] for b in bs]
ax[2].plot(Bv,nB,"-o",color=C_NAIVE,label="naive",ms=5)
ax[2].plot(Bv,cB,"-s",color=C_CORR,label="corrected",ms=5)
ax[2].set_xlabel("number of surrogates B"); ax[2].set_ylabel("signal modes (AR pure noise)")
ax[2].set_title("C  Stability in B",fontsize=9,loc="left"); ax[2].set_ylim(-1,11); ax[2].legend(frameon=False,fontsize=8)
for a in ax:
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig("Fig_simulation.pdf"); fig.savefig("Fig_simulation.png",dpi=150)
print("figure saved")
