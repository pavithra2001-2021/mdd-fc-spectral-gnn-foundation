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
    p=np.concatenate([ce(pr(x,rng)) for _ in range(B)]);return np.percentile(p,99)
def ar1(T,N,rho,rng):
    e=rng.standard_normal((T,N));x=np.empty((T,N));x[0]=e[0];s=np.sqrt(1-rho**2)
    for t in range(1,T):x[t]=rho*x[t-1]+s*e[t]
    return x
def cell(T,N,rho,k,amp,R,B,seed):
    rng=np.random.default_rng(seed);e0=ne(N,T);KN=[];K99=[]
    for _ in range(R):
        x=ar1(T,N,rho,rng)
        F=ar1(T,k,rho,rng);V=rng.standard_normal((k,N))            # NOT normalized -> real cross-ROI power
        x=x+amp*(F@V)
        eig=ce(x);e99=edges(x,B,rng)
        KN.append((eig>e0).sum());K99.append((eig>e99).sum())
    KN,K99=np.array(KN),np.array(K99)
    return dict(k=k,amp=amp,naive=round(KN.mean(),2),corr99=round(K99.mean(),2),
        naive_bias=round(KN.mean()-k,2),corr99_bias=round(K99.mean()-k,2),corr99_exact=round((K99==k).mean(),2))
res=[]
for k in [3,5]:
    for amp in [0.15,0.25,0.4]:
        res.append(cell(190,116,0.6,k,amp,12,40,SEED+k*10+int(amp*100)))
json.dump(res,open("sim_signal_results.json","w"),indent=1)
for r in res: print(f"k={r['k']} amp={r['amp']:>4} | naive={r['naive']:>5} (bias {r['naive_bias']:>5}) | corr99={r['corr99']:>4} (bias {r['corr99_bias']:>5}) exact={r['corr99_exact']}")
print("runtime",round(time.time()-t0,1))
