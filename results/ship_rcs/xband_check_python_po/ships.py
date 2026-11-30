import sys, time, json; sys.path.insert(0,'.')
import numpy as np
from po import PO, direction
f=9.41e9; EL=0.5; AZ=np.arange(0,360,0.1)
def prep(T, axis_y=False):
    T=T.copy()
    if axis_y: T=T[...,[1,0,2]]*np.array([1,-1,1])   # put length along x
    keep=T[:,:,2].mean(1)>0                          # above waterline only
    return T[keep]
com=np.load('commando.npy'); fr=np.load('fremm.npy')
cases=[('commando 8 m (native)',prep(com),1.0),
       ('commando scaled to 45 m',prep(com),45/7.98),
       ('FREMM scaled to 103 m',prep(fr,True),103/142.3),
       ('FREMM 142 m (native)',prep(fr,True),1.0)]
res={}
for name,T,s in cases:
    t=time.time(); p=PO(T*s); sig=np.array([p.rcs(f,direction(a,EL)) for a in AZ])
    L=np.ptp(p.T[:,:,0]); res[name]=dict(L=L,sig=sig.tolist())
    print(f'{name:26s} L={L:6.1f} m  tris={len(p.T)}  {time.time()-t:5.1f}s  median {10*np.log10(np.median(sig)):5.1f} dBsm')
json.dump(res,open('ships.json','w'))
