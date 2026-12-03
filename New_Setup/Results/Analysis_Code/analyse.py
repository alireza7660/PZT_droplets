"""Reusable original native sampling and single rigid plume-axis fit."""
from pathlib import Path
import hashlib
import numpy as np

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()

def native_sample(z,points):
    x=z['x_mm'][0];order=np.argsort(z['y_mm'][:,0]);y=z['y_mm'][order,0];answer=np.full((len(points),2),np.nan)
    for k,(xx,yy) in enumerate(points):
        if xx<x[0]-1e-10 or xx>x[-1]+1e-10 or yy<y[0]-1e-10 or yy>y[-1]+1e-10:continue
        xx=np.clip(xx,x[0],x[-1]);yy=np.clip(yy,y[0],y[-1]);j=int(np.clip(np.searchsorted(x,xx,side='right')-1,0,len(x)-2));i=int(np.clip(np.searchsorted(y,yy,side='right')-1,0,len(y)-2));wx=(xx-x[j])/(x[j+1]-x[j]);wy=(yy-y[i])/(y[i+1]-y[i]);w=np.array([[(1-wx)*(1-wy),wx*(1-wy)],[(1-wx)*wy,wx*wy]])
        blocks=[z[name][order[i:i+2],j:j+2] for name in ['mean_u','mean_v']]
        if all(np.isfinite(a).all() for a in blocks):answer[k]=[np.sum(w*a) for a in blocks]
    return answer

def fit_peak_axis(z,settings):
    centres=[];y=z['y_mm'][:,0];order=np.argsort(y);t=y[order];entry=float(z['x_mm'].max())
    for j,x in enumerate(z['x_mm'][0]):
        v=-z['mean_u'][order,j];good=np.isfinite(v)&(z['N'][order,j]>=2);i=int(np.argmax(np.where(good,v,-np.inf)))
        if i==0 or i==len(y)-1 or not good[i-1:i+2].all() or v[i]<settings['minimum_positive_peak_m_s']:continue
        a,b,c=np.polyfit(t[i-1:i+2]-t[i],v[i-1:i+2],2)
        if a>=0:continue
        delta=-b/(2*a)
        if abs(delta)>np.median(np.diff(t)):continue
        lo=hi=i
        while lo>0 and good[lo-1] and v[lo-1]>=.5*v[i]:lo-=1
        while hi<len(y)-1 and good[hi+1] and v[hi+1]>=.5*v[i]:hi+=1
        if hi-lo+1<settings['minimum_connected_halfmax_native_nodes'] or lo==0 or hi==len(y)-1:continue
        centres.append(dict(native_row=int(order[i]),native_column=j,lab_x_mm=float(x),lab_y_peak_mm=float(t[i]+delta),s_mm=entry-float(x),halfmax_lower_y_mm=float(t[lo]),halfmax_upper_y_mm=float(t[hi]),halfmax_centroid_mm=float(np.average(t[lo:hi+1],weights=v[lo:hi+1])),peak_leftward_velocity_m_s=float(v[i])))
    def fit(interval,key='lab_y_peak_mm'):
        rows=[r for r in centres if interval[0]<=r['s_mm']<=interval[1]]
        if len(rows)<5:raise ValueError('Insufficient resolved centres')
        s=np.array([r['s_mm'] for r in rows]);v=np.array([r[key] for r in rows]);b,a=np.polyfit(s,v,1);res=v-(a+b*s)
        return dict(requested_interval_mm=interval,actual_interval_mm=[float(s.min()),float(s.max())],centres=len(rows),slope=float(b),intercept_mm=float(a),downward_angle_from_left_horizontal_deg=float(-np.degrees(np.arctan(b))),residual_RMS_mm=float(np.sqrt(np.mean(res**2))),residual_max_abs_mm=float(np.max(abs(res))))
    main=fit(settings['fit_interval_downstream_mm']);sensitivity=[fit(v) for v in settings['sensitivity_intervals_downstream_mm']];secondary=fit(settings['fit_interval_downstream_mm'],'halfmax_centroid_mm')
    # A small proper rotation levels the leftward measured plume. It stays leftward.
    angle=np.arctan(main['slope']);Q=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]]);origin=np.array([entry,main['intercept_mm']])
    return centres,main,sensitivity,secondary,Q,origin


def fit_centres(z,settings):
    """One rigid field axis from reliable Gaussian profile centres, not row shifts."""
    centres,seed_fit,_,_,seed_Q,seed_origin=fit_peak_axis(z,settings)
    if settings.get('axis_estimator')!='Gaussian_profile_centres':return fit_peak_axis(z,settings)
    import json
    from gaussian_spreading import fit_gaussian
    from downstream_analysis import stencil,interpolate
    root=Path(__file__).resolve().parents[1];fitcfg=json.loads((root/'Methods/gaussian_configuration.json').read_text());labx=z['x_mm'][0];laby=seed_fit['intercept_mm']+seed_fit['slope']*(seed_origin[0]-labx);points=np.c_[labx,laby];s=-((points-seed_origin)@seed_Q.T)[:,0];order=np.argsort(s);s=s[order];dy=abs(float(np.median(np.diff(z['y_mm'][:,0]))));y=np.arange(-fitcfg['fit_half_window_mm'],fitcfg['fit_half_window_mm']+dy*.1,dy);c=dict(lab=z,Q=seed_Q,origin=seed_origin);projected=-(seed_Q[0,0]*z['mean_u']+seed_Q[0,1]*z['mean_v']);profiles=interpolate(projected,stencil(c,s,y));gaussian=[]
    for k,(distance,values) in enumerate(zip(s,profiles)):
        fit,_=fit_gaussian(y,values,fitcfg)
        if not fit['fit_accepted']:continue
        point=np.array([-distance,fit['centre_y_mm']])@seed_Q+seed_origin
        gaussian.append(dict(seed_native_column=int(order[k]),seed_s_mm=float(distance),seed_profile_centre_y_mm=float(fit['centre_y_mm']),lab_x_mm=float(point[0]),lab_y_mm=float(point[1]),downstream_lab_x_distance_mm=float(seed_origin[0]-point[0]),R_squared=fit['R_squared']))
    def fit_axis(interval):
        used=[a for a in gaussian if interval[0]<=a['downstream_lab_x_distance_mm']<=interval[1]]
        if len(used)<5:raise ValueError('Insufficient reliable Gaussian centres for one straight axis')
        distance=np.array([a['downstream_lab_x_distance_mm'] for a in used]);trans=np.array([a['lab_y_mm'] for a in used]);b,a=np.polyfit(distance,trans,1);res=trans-(a+b*distance)
        return dict(requested_interval_mm=interval,actual_interval_mm=[float(distance.min()),float(distance.max())],centres=len(used),slope=float(b),intercept_mm=float(a),downward_angle_from_left_horizontal_deg=float(-np.degrees(np.arctan(b))),residual_RMS_mm=float(np.sqrt(np.mean(res**2))),residual_max_abs_mm=float(np.max(abs(res))),estimator='Reliable Gaussian profile centres; equal-weight straight-line least squares')
    main=fit_axis(settings['fit_interval_downstream_mm']);sensitivity=[fit_axis(a) for a in settings['sensitivity_intervals_downstream_mm']];main['Gaussian_centres_lab']=gaussian;main['seed_peak_fit']=seed_fit
    for a in centres:
        match=next((g for g in gaussian if g['seed_native_column']==a['native_column']),None)
        a.update(gaussian_centre_lab_x_mm=match['lab_x_mm'] if match else np.nan,gaussian_centre_lab_y_mm=match['lab_y_mm'] if match else np.nan,gaussian_centre_R_squared=match['R_squared'] if match else np.nan)
    angle=np.arctan(main['slope']);Q=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]]);origin=np.array([seed_origin[0],main['intercept_mm']])
    return centres,main,sensitivity,seed_fit,Q,origin

if __name__=="__main__":
    from workflow import run
    run()
