"""Single Gaussian profile fit and centred comparison; no alternative half-width analyses."""
from pathlib import Path
import numpy as np
from plotting import plt
from downstream_analysis import rows_csv
HERE=Path(__file__).resolve().parents[1]/"Gaussian_Profiles"

def model(y,p):
    C,la,mu,ls=p;A=np.exp(la);sigma=np.exp(ls);t=(y-mu)/sigma;e=A*np.exp(-.5*t*t)
    return C+e,np.column_stack([np.ones(len(y)),e,e*t/sigma,e*t*t])

def combined_profiles(rows):
    """Profile-centred chart: y=0 at each fitted Gaussian centre, no field warp."""
    radius=np.floor(min(min(float(r['centre_y_mm'])-float(r['fit_y_min_mm']),float(r['fit_y_max_mm'])-float(r['centre_y_mm'])) for r in rows)*10)/10
    if radius<=0:raise ValueError('No common symmetric profile-centred measured support')
    y=np.linspace(-radius,radius,501);y[len(y)//2]=0.;curves=[];original_coordinates=[]
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained');colors=['#1f77b4','#ff7f0e','#2ca02c','#d62728','#9467bd','#8c564b']
    for r,color in zip(rows,colors):
        mu=float(r['centre_y_mm']);original_y=y+mu;p=np.array([float(r['C_m_s']),np.log(float(r['A_m_s'])),mu,np.log(float(r['sigma_mm']))]);values=model(original_y,p)[0];values[(original_y<float(r['fit_y_min_mm']))|(original_y>float(r['fit_y_max_mm']))]=np.nan;curves.append(values);original_coordinates.append(original_y)
        accepted=bool(r['fit_accepted']) if not isinstance(r['fit_accepted'],str) else r['fit_accepted']=='True'
        label=rf'$s={float(r["s_mm"]):g}\,\mathrm{{mm}}$'+('' if accepted else ' (poor fit)')
        ax.plot(y,values,color=color,lw=1.6,ls='-' if accepted else '--',label=label)
    ax.axhline(0,color='.6',lw=.6);ax.axvline(0,color='.7',lw=.6,ls=':',zorder=0);ax.set(xlabel=r'$y\ (\mathrm{mm})$',ylabel=r'$\overline{U}\ (\mathrm{m\,s^{-1}})$',xlim=(float(y.min()),float(y.max())));ax.legend(frameon=False,fontsize=9,ncol=2,loc='upper right')
    stem='gaussian_profiles_combined'
    for ext in ['pdf','svg','png']:fig.savefig(HERE/(stem+'.'+ext),dpi=600,bbox_inches='tight')
    plt.close(fig)
    np.savez_compressed(HERE/(stem+'.npz'),y_mm=y,centred_y_mm=y,original_rigid_frame_y_mm=np.array(original_coordinates),original_gaussian_centre_y_mm=[float(r['centre_y_mm']) for r in rows],s_mm=[float(r['s_mm']) for r in rows],Gaussian_U_m_s=np.array(curves),fit_accepted=[str(r['fit_accepted'])=='True' for r in rows],coordinate_definition='y_centred=y_original-mu(s); per-profile comparison only, original field unchanged')
    rows_csv(HERE/(stem+'.csv'),(dict(s_mm=float(r['s_mm']),y_centred_mm=float(yy),original_rigid_frame_y_mm=float(original_coordinates[i][j]),original_gaussian_centre_y_mm=float(r['centre_y_mm']),Gaussian_U_m_s=float(curves[i][j]),fit_accepted=str(r['fit_accepted'])=='True') for i,r in enumerate(rows) for j,yy in enumerate(y)))
    rows_csv(HERE/'profile_centring.csv',[dict(s_mm=float(r['s_mm']),original_fitted_centre_y_mm=float(r['centre_y_mm']),displayed_Gaussian_centre_y_mm=0.,translation_y_mm=-float(r['centre_y_mm']),common_centred_lower_mm=-radius,common_centred_upper_mm=radius,original_fit_lower_y_mm=float(r['fit_y_min_mm']),original_fit_upper_y_mm=float(r['fit_y_max_mm'])) for r in rows])
    caption=r'Gaussian profiles at s=2,5,10,15,20,23 mm, individually expressed about their fitted centres: displayed $y=y_{\rm original}-\mu(s)$, so every Gaussian maximum is at $y=0$. Amplitudes, backgrounds, widths and original fitted centre offsets are unchanged and exported. The symmetric comparison window lies inside every shifted measured fit support. Dashed 2 and 5 mm curves remain diagnostic poor fits. This profile-coordinate translation does not shift rows, straighten or symmetrise the measured field.'
    return stem,caption

def fit_gaussian(y,U,settings,zero_background=False):
    """Bounded multistart damped least squares, signed observations unchanged."""
    y=np.asarray(y);U=np.asarray(U);mask=np.isfinite(y)&np.isfinite(U)&(abs(y)<=settings['fit_half_window_mm'])
    result=dict(fit_status='insufficient_support',fit_converged=False,fit_accepted=False,n_points=int(mask.sum()),C_m_s=np.nan,A_m_s=np.nan,centre_y_mm=np.nan,sigma_mm=np.nan,half_width_G_mm=np.nan,half_width_zero_reference_mm=np.nan,R_squared=np.nan,RMSE_m_s=np.nan,normalized_RMSE=np.nan,max_absolute_residual_m_s=np.nan,halfmax_supported=False,zero_halfmax_supported=False,fit_y_min_mm=np.nan,fit_y_max_mm=np.nan,solver_iterations=0)
    if mask.sum()<settings['minimum_points']:return result,np.full(U.shape,np.nan)
    x=y[mask];v=U[mask];span=float(np.ptp(x));dy=float(np.median(np.diff(x)));spread=max(float(np.ptp(v)),1e-8)
    # The supported component about the strongest measured core is fitted; a
    # missing interval is never silently bridged by the displayed model.
    peak=int(np.argmax(np.where(mask,U,-np.inf)));lo=hi=peak
    while lo>0 and mask[lo-1]:lo-=1
    while hi<len(y)-1 and mask[hi+1]:hi+=1
    mask[:lo]=False;mask[hi+1:]=False;x=y[mask];v=U[mask]
    if len(x)<settings['minimum_points']:return result,np.full(U.shape,np.nan)
    span=float(np.ptp(x));dy=float(np.median(np.diff(x)));spread=max(float(np.ptp(v)),1e-8)
    baseline=0. if zero_background else float(np.median(np.r_[v[:max(2,len(v)//10)],v[-max(2,len(v)//10):]]));weights=np.maximum(v-baseline,0);mu0=float(np.sum(x*weights)/np.sum(weights)) if weights.sum()>0 else float(x[np.argmax(v)]);sig0=float(np.sqrt(np.sum(weights*(x-mu0)**2)/weights.sum())) if weights.sum()>0 else span/4
    amplitude=max(float(v.max()-baseline),spread/2,1e-8);smin=max(.5*dy,1e-6);smax=max(span,smin*2);active=np.array([1,2,3]) if zero_background else np.arange(4);best=None
    bounds_lo=np.array([v.min()-2*spread,np.log(1e-10),x.min(),np.log(smin)]);bounds_hi=np.array([v.max()+2*spread,np.log(max(10*spread,amplitude*10,1.)),x.max(),np.log(smax)])
    for centre in [mu0,float(x[np.argmax(v)])]:
        for scale in [.5,1.,2.]:
            p=np.array([baseline,np.log(amplitude),centre,np.log(np.clip(sig0*scale,smin*1.01,smax*.99))]);lam=1e-3;converged=False;iterations=0
            for iterations in range(settings['maximum_iterations']):
                pred,J=model(x,p);r=v-pred;error=float(r@r);J=J[:,active];matrix=J.T@J;gradient=J.T@r
                if np.max(abs(gradient))<1e-10*max(1.,len(v)*spread):converged=True;break
                try:delta=np.linalg.solve(matrix+lam*np.diag(np.maximum(np.diag(matrix),1e-12)),gradient)
                except np.linalg.LinAlgError:break
                trial=p.copy();trial[active]+=delta;trial=np.clip(trial,bounds_lo,bounds_hi)
                if zero_background:trial[0]=0.
                new,_=model(x,trial);new_error=float(np.sum((v-new)**2))
                if new_error<error:
                    p=trial;lam=max(lam/3,1e-12)
                    if abs(error-new_error)<=1e-12*max(1.,error) or np.max(abs(delta))<1e-9:converged=True;break
                else:
                    lam*=10
                    if lam>1e14:break
            pred,J=model(x,p);error=float(np.sum((v-pred)**2))
            if best is None or error<best[0]:best=(error,p.copy(),converged,iterations+1)
    error,p,converged,iterations=best;C,la,mu,ls=p;A=float(np.exp(la));sigma=float(np.exp(ls));b=sigma*np.sqrt(2*np.log(2));total=float(np.sum((v-v.mean())**2));r2=1-error/total if total>0 else np.nan;rmse=np.sqrt(error/len(v));nrmse=rmse/A;res=v-model(x,p)[0];half_supported=(mu-b>=x.min()) and (mu+b<=x.max());at_bound=abs(mu-x.min())<1e-7 or abs(mu-x.max())<1e-7 or sigma<=smin*1.001 or sigma>=smax*.999
    ratio=(A-C)/(2*A);bzero=float(sigma*np.sqrt(-2*np.log(ratio))) if 0<ratio<1 else np.nan
    accepted=converged and not at_bound and half_supported and r2>=settings['minimum_R_squared'] and nrmse<=settings['maximum_normalized_RMSE'] and np.max(abs(res))/A<=settings['maximum_relative_absolute_residual']
    reasons=[]
    if not converged:reasons.append('not_converged')
    if at_bound:reasons.append('parameter_at_bound')
    if not half_supported:reasons.append('half_maximum_outside_fit_support')
    if r2<settings['minimum_R_squared'] or nrmse>settings['maximum_normalized_RMSE'] or np.max(abs(res))/A>settings['maximum_relative_absolute_residual']:reasons.append('profile_not_well_described_by_single_Gaussian')
    result.update(fit_status='accepted' if accepted else ';'.join(reasons),fit_converged=bool(converged),fit_accepted=bool(accepted),n_points=len(v),C_m_s=float(C),A_m_s=A,centre_y_mm=float(mu),sigma_mm=sigma,half_width_G_mm=float(b),half_width_zero_reference_mm=bzero,R_squared=float(r2),RMSE_m_s=float(rmse),normalized_RMSE=float(nrmse),max_absolute_residual_m_s=float(np.max(abs(res))),halfmax_supported=bool(half_supported),zero_halfmax_supported=bool(np.isfinite(bzero) and mu-bzero>=x.min() and mu+bzero<=x.max()),fit_y_min_mm=float(x.min()),fit_y_max_mm=float(x.max()),solver_iterations=iterations)
    fitted=np.full(U.shape,np.nan);fitted[mask]=model(x,p)[0]
    return result,fitted

if __name__=="__main__":
    from workflow import gaussian_outputs
    gaussian_outputs()
