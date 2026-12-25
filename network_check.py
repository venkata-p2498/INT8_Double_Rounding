import numpy as np
from sklearn.datasets import load_digits
from sklearn.neural_network import MLPClassifier
from sklearn.model_selection import train_test_split
X,y=load_digits(return_X_y=True); X=X/16
def qm(r):
    m,e=np.frexp(r); M=np.round(m*2**31).astype(np.int64); o=M==2**31; M=np.where(o,2**30,M); e=e+o
    s=(-e).astype(np.int64); dead=s>31; M=np.where(dead,0,M); s=np.where(dead,31,s)
    print("dead",int(dead.sum()),end=";") if dead.any() else None
    return M,s
def rq(a,M,s,mode):
    p=a*M
    if mode=='single':
        return np.sign(p)*((np.abs(p)+(1<<(30+s)))>>(31+s))
    h=(p+(1<<30))>>31
    return np.sign(h)*((np.abs(h)+((1<<s)>>1))>>s)
res={}
for perch in (False,True):
  rows=[]
  for seed in range(20):
    Xtr,Xte,ytr,yte=train_test_split(X,y,test_size=0.3,random_state=seed,stratify=y)
    c=MLPClassifier((64,32),max_iter=600,random_state=seed).fit(Xtr,ytr)
    # calibrate ranges on training data
    acts=[Xtr]; h=Xtr
    for i,(W,b) in enumerate(zip(c.coefs_,c.intercepts_)):
        h=h@W+b
        if i<2: h=np.maximum(h,0)
        acts.append(h)
    sc=[];zp=[]
    for a in acts:
        lo,hi=min(a.min(),0),max(a.max(),0); S=(hi-lo)/255; sc.append(S); zp.append(int(np.round(-128-lo/S)))
    out={}
    for mode in ('single','double'):
        q=np.clip(np.round(Xte/sc[0])+zp[0],-128,127).astype(np.int64); ch=[];
        for i,(W,b) in enumerate(zip(c.coefs_,c.intercepts_)):
            sw=np.abs(W).max(0)/127 if perch else np.full(W.shape[1],np.abs(W).max()/127)
            Wq=np.round(W/sw).astype(np.int64); bq=np.round(b/(sc[i]*sw)).astype(np.int64)
            acc=(q-zp[i])@Wq+bq; M,s=qm(sc[i]*sw/sc[i+1]); assert (s>=1).all(), s
            v=rq(acc,M,s,mode)+zp[i+1]
            q=np.clip(v,zp[i+1] if i<2 else -128,127); ch.append((acc,M,s,i))
        out[mode]=(q,ch)
    qs,qd=out['single'][0],out['double'][0]
    # layerwise same-input comparison
    diff=tot=0; ss=[]
    for acc,M,s,i in out['single'][1]:
        lo=zp[i+1] if i<2 else -128
        a=np.clip(rq(acc,M,s,'single')+zp[i+1],lo,127); d=np.clip(rq(acc,M,s,'double')+zp[i+1],lo,127)
        diff+=(a!=d).sum(); tot+=a.size; ss+=list(np.atleast_1d(s))
    ps,pd=qs.argmax(1),qd.argmax(1)
    rows.append((diff,tot,(qs!=qd).any(1).sum(),(ps!=pd).sum(),len(yte),(ps==yte).mean(),(pd==yte).mean(),min(ss),max(ss)))
  r=np.array(rows,float)
  print('perchannel' if perch else 'pertensor','acts %d/%d = %.4f%%'%(r[:,0].sum(),r[:,1].sum(),100*r[:,0].sum()/r[:,1].sum()),
   'logitvec %d pred %d of %d'%(r[:,2].sum(),r[:,3].sum(),r[:,4].sum()),'acc %.3f %.3f'%(100*r[:,5].mean(),100*r[:,6].mean()),'s',r[:,7].min(),r[:,8].max())
