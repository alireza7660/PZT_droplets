"""Finite-support native interpolation and table utilities; no alternative-width exports."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
HERE=Path(__file__).resolve().parents[1]

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def rows_csv(path,rows):
    rows=list(rows)
    with Path(path).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def json_out(path,value):
    def clean(v):
        if isinstance(v,dict):return {str(k):clean(a) for k,a in v.items()}
        if isinstance(v,(list,tuple)):return [clean(a) for a in v]
        if isinstance(v,np.generic):return clean(v.item())
        if isinstance(v,float) and not np.isfinite(v):return None
        return v
    Path(path).write_text(json.dumps(clean(value),indent=2),encoding='utf-8')

def stencil(c,s,y):
    """Four native-corner interpolation, inclusive physical boundary tolerance."""
    ss,yy=np.meshgrid(np.atleast_1d(s),np.atleast_1d(y),indexing='ij');points=np.stack([-ss,yy],axis=-1)@c['Q']+c['origin'];shape=ss.shape
    x=c['lab']['x_mm'][0];order=np.argsort(c['lab']['y_mm'][:,0]);v=c['lab']['y_mm'][order,0];px=points[...,0];py=points[...,1]
    supported=(px>=x[0]-1e-10)&(px<=x[-1]+1e-10)&(py>=v[0]-1e-10)&(py<=v[-1]+1e-10)
    px=np.clip(px,x[0],x[-1]);py=np.clip(py,v[0],v[-1]);j=np.clip(np.searchsorted(x,px,side='right')-1,0,len(x)-2);i=np.clip(np.searchsorted(v,py,side='right')-1,0,len(v)-2)
    wx=(px-x[j])/(x[j+1]-x[j]);wy=(py-v[i])/(v[i+1]-v[i]);rows=np.stack([order[i],order[i],order[i+1],order[i+1]],axis=-1);cols=np.stack([j,j+1,j,j+1],axis=-1);weights=np.stack([(1-wx)*(1-wy),wx*(1-wy),(1-wx)*wy,wx*wy],axis=-1)
    return dict(rows=rows,cols=cols,weights=weights,supported=supported,shape=shape,lab_points_mm=points)

def interpolate(a,st):
    values=a[st['rows'],st['cols']];good=st['supported']&np.isfinite(values).all(axis=-1);return np.where(good,np.sum(values*st['weights'],axis=-1),np.nan)
