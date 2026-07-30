import numpy as np, json, time
SEED=20260629; t0=time.time()
def pr(x,rng):
    T,N=x.shape;Xf=np.fft.rfft(x,axis=0);amp=np.abs(Xf);ph=rng.uniform(0,2*np.pi,size=Xf.shape);ph[0]=0
    if T%2==0: ph[-1]=0
    return np.fft.irfft(amp*np.exp(1j*ph),n=T,axis=0)
def ce(x):
    s=x.std(0,ddof=1);k=s>1e-10;z=(x[:,k]-x[:,k].mean(0))/s[k];return np.linalg.eigvalsh(np.corrcoef(z,rowvar=False))
def ne(N,T):c=N/T;return (1+np.sqrt(c))**2
def edges(x,B,rng):
    p=np.concatenate([ce(pr(x,rng)) for _ in range(B)]);return np.percentile(p,95),np.percentile(p,99),p.max()
def ar1(T,N,rho,rng):
    e=rng.standard_normal((T,N));x=np.empty((T,N));x[0]=e[0];s=np.sqrt(1-rho**2)
    for t in range(1,T):x[t]=rho*x[t-1]+s*e[t]
    return x
def cell(T,N,rho,k,amp,R,B,seed):
    rng=np.random.default_rng(seed);e0=ne(N,T);KN=[];K99=[];K95=[];KM=[]
    for _ in range(R):
        x=ar1(T,N,rho,rng)
        if k>0:
            F=ar1(T,k,rho,rng);V=rng.standard_normal((k,N));V/=np.linalg.norm(V,axis=1,keepdims=True);x=x+amp*(F@V)
        eig=ce(x);e95,e99,em=edges(x,B,rng)
        KN.append((eig>e0).sum());K99.append((eig>e99).sum());K95.append((eig>e95).sum());KM.append((eig>em).sum())
    KN,K99,K95,KM=map(np.array,(KN,K99,K95,KM))
    return dict(T=T,N=N,rho=rho,k_true=k,B=B,R=R,naive=round(KN.mean(),2),corr99=round(K99.mean(),2),
        corr95=round(K95.mean(),2),corrmax=round(KM.mean(),2),
        naive_bias=round(KN.mean()-k,2),corr99_bias=round(K99.mean()-k,2),corr99_exact=round((K99==k).mean(),2))
R=12;B=40;res=[]
grid=[("noise",190,116,0.0,0,0),("noise",190,116,0.4,0,0),("noise",190,116,0.6,0,0),("noise",190,116,0.8,0,0),
      ("noise",190,264,0.6,0,0),("noise",230,116,0.6,0,0),
      ("signal",190,116,0.6,3,0.35),("signal",190,116,0.6,5,0.35)]
for i,(blk,T,N,rho,k,amp) in enumerate(grid):
    r=cell(T,N,rho,k,amp,R,B,SEED+i); r["block"]=blk; res.append(r)
bs=[]
for B2 in [20,50,100,200]:
    r=cell(190,116,0.6,0,0,12,B2,SEED+99); bs.append({"B":B2,"corr99":r["corr99"],"naive":r["naive"]})
out={"grid":res,"bsens":bs,"R":R,"seed":SEED,"runtime_s":round(time.time()-t0,1)}
json.dump(out,open("sim_min_results.json","w"),indent=1)
print("DONE",out["runtime_s"],"s")
