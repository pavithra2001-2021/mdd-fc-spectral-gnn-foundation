import numpy as np, json, time, os, sys
SEED=20260629; TIME_BUDGET=36.0; t0=time.time()
OUT = os.environ.get("MDD_FC_SIM_OUT",
                     os.path.join("run", "simulations", "sim_results.jsonl"))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
def phase_randomize(x,rng):
    T,N=x.shape;Xf=np.fft.rfft(x,axis=0);amp=np.abs(Xf);nf=Xf.shape[0]
    ph=rng.uniform(0,2*np.pi,size=(nf,N));ph[0]=0.0
    if T%2==0: ph[-1]=0.0
    return np.fft.irfft(amp*np.exp(1j*ph),n=T,axis=0)
def corr_eig(x):
    s=x.std(0,ddof=1);keep=s>1e-10;z=(x[:,keep]-x[:,keep].mean(0))/s[keep]
    return np.linalg.eigvalsh(np.corrcoef(z,rowvar=False))
def naive_edge(N,T):c=N/T;return (1+np.sqrt(c))**2
def corr_edges(x,B,rng):
    pool=[corr_eig(phase_randomize(x,rng)) for _ in range(B)];pool=np.concatenate(pool)
    return np.percentile(pool,95),np.percentile(pool,99),pool.max()
def ar1(T,N,rho,rng):
    e=rng.standard_normal((T,N));x=np.empty((T,N));x[0]=e[0];s=np.sqrt(1-rho**2)
    for t in range(1,T):x[t]=rho*x[t-1]+s*e[t]
    return x
def make(T,N,rho,k,amp,rng):
    x=ar1(T,N,rho,rng)
    if k>0:
        F=ar1(T,k,rho,rng);V=rng.standard_normal((k,N));V/=np.linalg.norm(V,axis=1,keepdims=True);x=x+amp*(F@V)
    return x
def run_cell(T,N,rho,k,amp,R,B,seed):
    rng=np.random.default_rng(seed);ne=naive_edge(N,T);kn=[];k99=[];k95=[];kmx=[]
    for _ in range(R):
        x=make(T,N,rho,k,amp,rng);eig=corr_eig(x);e95,e99,emx=corr_edges(x,B,rng)
        kn.append(int((eig>ne).sum()));k99.append(int((eig>e99).sum()));k95.append(int((eig>e95).sum()));kmx.append(int((eig>emx).sum()))
    kn,k99,k95,kmx=map(np.array,(kn,k99,k95,kmx))
    return dict(T=T,N=N,rho=rho,k_true=k,amp=amp,R=R,B=B,
        naive_mean=round(float(kn.mean()),2),corr99_mean=round(float(k99.mean()),2),
        corr95_mean=round(float(k95.mean()),2),corrmax_mean=round(float(kmx.mean()),2),
        naive_bias=round(float(kn.mean()-k),2),corr99_bias=round(float(k99.mean()-k),2),
        corr99_exact=round(float((k99==k).mean()),2),naive_exact=round(float((kn==k).mean()),2))
# build cell list
R=40;B=100;cells=[]
for rho in [0.0,0.2,0.4,0.6,0.8]:
  for T in [190,230]:
    for N in [116,264]:
      cells.append(dict(block="noise",T=T,N=N,rho=rho,k=0,amp=0.0,R=R,B=B))
for k in [3,5]:
  for rho in [0.4,0.8]:
    cells.append(dict(block="signal",T=190,N=116,rho=rho,k=k,amp=0.35,R=R,B=B))
for B2 in [20,50,100,200]:
    cells.append(dict(block="bsens",T=190,N=116,rho=0.6,k=0,amp=0.0,R=40,B=B2))
def key(c):return f"{c['block']}_{c['T']}_{c['N']}_{c['rho']}_{c['k']}_{c['B']}"
done=set()
if os.path.exists(OUT):
    for ln in open(OUT):
        try: done.add(json.loads(ln)["key"])
        except: pass
todo=[c for c in cells if key(c) not in done]
n_done=0
with open(OUT,"a") as f:
    for i,c in enumerate(cells):
        k=key(c)
        if k in done: continue
        if time.time()-t0>TIME_BUDGET: break
        r=run_cell(c["T"],c["N"],c["rho"],c["k"],c["amp"],c["R"],c["B"],SEED+hash(k)%100000)
        r["block"]=c["block"];r["key"]=k
        f.write(json.dumps(r)+"\n");f.flush();n_done+=1
print(f"this_call_done={n_done} total_done={len(done)+n_done}/{len(cells)} elapsed={round(time.time()-t0,1)}s")
