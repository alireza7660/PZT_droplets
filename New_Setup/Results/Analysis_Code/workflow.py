"""Curated PZT analysis: categorised outputs and one Gaussian half-width."""
from pathlib import Path
import sys,json,csv
sys.dont_write_bytecode=True
import numpy as np
from plotting import plt
from calibrated import calculate
from analyse import fit_centres,native_sample
from downstream_analysis import sha,rows_csv,json_out,stencil,interpolate
from gaussian_spreading import fit_gaussian,combined_profiles
ROOT=Path(__file__).resolve().parents[1]
CATEGORIES=['Mean_Velocity_Contours','Fluctuations','Velocity_Profiles','Gaussian_Profiles','Half_Width','Instantaneous_Fields','Distributions','Data','Methods','Analysis_Code','Notebook']
FIGURES={'Mean_Velocity_Contours':['mean_axial_velocity','mean_transverse_velocity','magnitude_mean_vector','mean_instantaneous_velocity_magnitude'],'Fluctuations':['axial_RMS','transverse_RMS','axial_transverse_covariance','correlation'],'Velocity_Profiles':['axial_profile','transverse_axial_velocity_profiles','transverse_velocity_profiles'],'Gaussian_Profiles':['gaussian_profiles_combined'],'Half_Width':['gaussian_half_width_downstream'],'Distributions':['axial_velocity_pdf','transverse_velocity_pdf'],'Methods':['axis_fit']}
for frame in ['1','1076','2151']:FIGURES.setdefault('Instantaneous_Fields',[]).extend(f'frame_{frame}_{q}' for q in ['axial_velocity','transverse_velocity','velocity_magnitude','quiver'])
LABELS={'mean_axial_velocity':r'$\overline{U}\ (\mathrm{m\,s^{-1}})$','mean_transverse_velocity':r'$\overline{V}\ (\mathrm{m\,s^{-1}})$','magnitude_mean_vector':r'$|\overline{\mathbf{v}}|\ (\mathrm{m\,s^{-1}})$','mean_instantaneous_velocity_magnitude':r'$\overline{|\mathbf{v}|}\ (\mathrm{m\,s^{-1}})$','axial_RMS':r'$u_{\mathrm{rms}}\ (\mathrm{m\,s^{-1}})$','transverse_RMS':r'$v_{\mathrm{rms}}\ (\mathrm{m\,s^{-1}})$','axial_transverse_covariance':r'$\overline{u^{\prime}v^{\prime}}\ (\mathrm{m^2\,s^{-2}})$','correlation':r'$\rho_{uv}$'}


def save(fig,category,stem):
    for ext in ['pdf','svg','png']:fig.savefig(ROOT/category/(stem+'.'+ext),dpi=600,bbox_inches='tight')
    plt.close(fig)


def contour(x,y,a,label,category,stem,bounds,signed=False,limits=None):
    m=max(float(np.nanmax(abs(a))),1e-12);limits=limits or ([-m,m] if signed else [0,m]);levels=np.linspace(*limits,41)
    if signed:levels[20]=0.
    fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained');im=ax.contourf(x,y,np.ma.masked_invalid(a),levels=levels,cmap='RdBu_r' if signed else 'viridis',corner_mask=False,antialiased=False);ax.set(xlabel=r'$x\ (\mathrm{mm})$',ylabel=r'$y\ (\mathrm{mm})$',xlim=bounds[:2],ylim=bounds[2:],aspect='equal');ax.set_autoscale_on(False);fig.colorbar(im,ax=ax,label=label,shrink=.65);save(fig,category,stem)


def fit_context():
    z=dict(np.load(ROOT/'Data/statistics.npz'));lab=dict(np.load(ROOT/'Data/original_lab_statistics.npz'));axis=np.atleast_1d(np.genfromtxt(ROOT/'Velocity_Profiles/axial_profile.csv',names=True,delimiter=','));dy=abs(float(np.median(np.diff(lab['y_mm'][:,0]))));y=np.arange(np.floor(z['y_mm'].min()/dy),np.ceil(z['y_mm'].max()/dy)+1)*dy
    return dict(z=z,lab=lab,Q=z['rotation_lab_to_levelled'],origin=z['origin_lab_mm'],s=axis['s_mm'],y=y)


def selected_parameter_rows(rows):
    omit={'half_width_G_mm','half_width_zero_reference_mm','zero_halfmax_supported'}
    return [{k:v for k,v in row.items() if k not in omit} for row in rows]


def half_width_rows(rows):
    output=[]
    for r in rows:
        accepted=r['fit_accepted'] if not isinstance(r['fit_accepted'],str) else r['fit_accepted']=='True'
        output.append(dict(s_mm=float(r['s_mm']),half_width_mm=float(r.get('half_width_G_mm',r.get('half_width_mm',np.nan))) if accepted else np.nan,R_squared=float(r['R_squared']),fit_accepted=bool(accepted),fit_status=str(r['fit_status']),C_m_s=float(r['C_m_s']),A_m_s=float(r['A_m_s']),centre_y_mm=float(r['centre_y_mm']),sigma_mm=float(r['sigma_mm'])))
    return output


def plot_half_width(rows):
    s=np.array([r['s_mm'] for r in rows]);b=np.array([r['half_width_mm'] for r in rows]);fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained');ax.plot(s,b,color='red',lw=1.6);ax.set(xlabel=r'Leftward axial distance $s\ (\mathrm{mm})$',ylabel=r'Gaussian half-width $b_G\ (\mathrm{mm})$',xlim=(float(s.min()),float(s.max())));save(fig,'Half_Width','gaussian_half_width_downstream')


def gaussian_outputs():
    c=fit_context();settings=json.loads((ROOT/'Methods/gaussian_configuration.json').read_text());y=c['y'];profiles=interpolate(c['z']['mean_axial_velocity'],stencil(c,c['s'],y));rows=[]
    for s,a in zip(c['s'],profiles):r,_=fit_gaussian(y,a,settings);rows.append(dict(s_mm=float(s),**r))
    half=half_width_rows(rows);rows_csv(ROOT/'Half_Width/gaussian_half_width.csv',half);plot_half_width(half)
    selected=settings['selected_stations_mm'];profiles=interpolate(c['z']['mean_axial_velocity'],stencil(c,selected,y));selected_rows=[]
    for s,a in zip(selected,profiles):r,_=fit_gaussian(y,a,settings);selected_rows.append(dict(s_mm=float(s),**r))
    rows_csv(ROOT/'Gaussian_Profiles/selected_fit_parameters.csv',selected_parameter_rows(selected_rows));combined_profiles(selected_rows)
    return rows,selected_rows


def centre_measured_profiles():
    """Translate comparison-profile coordinates only; retain original field y."""
    parameters=np.atleast_1d(np.genfromtxt(ROOT/'Gaussian_Profiles/selected_fit_parameters.csv',names=True,delimiter=',',dtype=None,encoding='utf-8'));offsets={float(r['s_mm']):float(r['centre_y_mm']) for r in parameters};path=ROOT/'Velocity_Profiles/transverse_profiles.csv';data=np.atleast_1d(np.genfromtxt(path,names=True,delimiter=',',dtype=None,encoding='utf-8'));rows=[]
    for r in data:
        distance=float(r['s_mm']);mu=offsets[distance];original=float(r['original_field_y_mm']) if 'original_field_y_mm' in data.dtype.names else float(r['y_mm']);rows.append(dict(s_mm=distance,y_mm=original-mu,original_field_y_mm=original,profile_centre_in_field_y_mm=mu,U_m_s=float(r['U_m_s']),V_m_s=float(r['V_m_s'])))
    rows_csv(path,rows);limits=[]
    for distance in sorted(offsets):
        y=np.array([r['y_mm'] for r in rows if r['s_mm']==distance]);limits.append(min(-y.min(),y.max()))
    radius=np.floor(min(limits)*10)/10
    for key,stem,label in [('U_m_s','transverse_axial_velocity_profiles',LABELS['mean_axial_velocity']),('V_m_s','transverse_velocity_profiles',LABELS['mean_transverse_velocity'])]:
        fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained')
        for distance in sorted(offsets):
            group=[r for r in rows if r['s_mm']==distance];ax.plot([r['y_mm'] for r in group],[r[key] for r in group],label=rf'$s={distance:g}\,\mathrm{{mm}}$')
        ax.axvline(0,color='.7',lw=.6,ls=':',zorder=0);ax.set(xlabel=r'$y\ (\mathrm{mm})$',ylabel=label,xlim=(-radius,radius));ax.legend(frameon=False,fontsize=8);save(fig,'Velocity_Profiles',stem)


def run():
    for category in CATEGORIES:(ROOT/category).mkdir(exist_ok=True)
    cfg=json.loads((ROOT/'Methods/configuration.json').read_text());settings=json.loads((ROOT/'Methods/alignment_configuration.json').read_text());raw=(ROOT/cfg['conditions'][0]['path']).resolve();input_hash=sha(raw);r=calculate(raw,cfg);f=r['fields'];z=dict(x_mm=r['xy'][0],y_mm=r['xy'][1],mean_u=f['mean_V'],mean_v=f['mean_U'],variance_u=f['rms_V']**2,variance_v=f['rms_U']**2,covariance=f['covariance'],N=r['N'])
    np.savez_compressed(ROOT/'Data/original_lab_statistics.npz',**z,mean_instantaneous_velocity_magnitude=f['mean_instantaneous_velocity_magnitude'],magnitude_mean_vector=f['magnitude_mean_vector'])
    centres,fit,sensitivity,secondary,Q,origin=fit_centres(z,settings);position=np.stack([z['x_mm'],z['y_mm']],axis=-1);velocity=np.stack([z['mean_u'],z['mean_v']],axis=-1);p=(position-origin)@Q.T;v=velocity@Q.T;C=np.empty(z['N'].shape+(2,2));C[...,0,0]=z['variance_u'];C[...,1,1]=z['variance_v'];C[...,0,1]=C[...,1,0]=z['covariance'];Cp=np.einsum('ab,...bc,dc->...ad',Q,C,Q)
    fields=dict(mean_axial_velocity=-v[...,0],mean_transverse_velocity=v[...,1],magnitude_mean_vector=np.hypot(v[...,0],v[...,1]),mean_instantaneous_velocity_magnitude=f['mean_instantaneous_velocity_magnitude'],axial_RMS=np.sqrt(Cp[...,0,0]),transverse_RMS=np.sqrt(Cp[...,1,1]),axial_transverse_covariance=-Cp[...,0,1],correlation=-Cp[...,0,1]/np.sqrt(Cp[...,0,0]*Cp[...,1,1]),sample_count=z['N'])
    np.savez_compressed(ROOT/'Data/statistics.npz',x_mm=p[...,0],y_mm=p[...,1],mean_horizontal_u=v[...,0],mean_vertical_v=v[...,1],**fields,N=z['N'],original_lab_x_mm=position[...,0],original_lab_y_mm=position[...,1],original_lab_mean_u=z['mean_u'],original_lab_mean_v=z['mean_v'],covariance_tensor_lab=C,covariance_tensor_levelled=Cp,rotation_lab_to_levelled=Q,inverse_rotation=Q.T,origin_lab_mm=origin,gravity_levelled_m_s2=Q@np.array([0,-9.80665]))
    ii,jj=np.indices(z['N'].shape);rows_csv(ROOT/'Data/spatial_statistics.csv',(dict(native_row=int(ii.ravel()[k]),native_column=int(jj.ravel()[k]),lab_x_mm=float(position.reshape(-1,2)[k,0]),lab_y_mm=float(position.reshape(-1,2)[k,1]),x_mm=float(p.reshape(-1,2)[k,0]),y_mm=float(p.reshape(-1,2)[k,1]),**{name:float(a.ravel()[k]) for name,a in fields.items()}) for k in range(z['N'].size)))
    radius=0.
    for a in centres:
        pts=np.array([[a['lab_x_mm'],a['halfmax_lower_y_mm']],[a['lab_x_mm'],a['halfmax_upper_y_mm']]]);radius=max(radius,float(np.max(abs(((pts-origin)@Q.T)[:,1]))))
    step=settings['report_crop_rounding_mm'];w=float(np.ceil((radius+settings['report_crop_margin_mm'])/step)*step);low=-np.inf;high=np.inf
    for k,(lo,hi) in enumerate([(z['x_mm'].min(),z['x_mm'].max()),(z['y_mm'].min(),z['y_mm'].max())]):
        a=Q[0,k];b=Q[1,k]
        if abs(a)>1e-14:
            ends=[(lo-origin[k]+abs(b)*w)/a,(hi-origin[k]-abs(b)*w)/a];low=max(low,min(ends));high=min(high,max(ends))
    bounds=[float(low),float(high),-w,w]
    for category in ['Mean_Velocity_Contours','Fluctuations']:
        for key in FIGURES[category]:contour(p[...,0],p[...,1],fields[key],LABELS[key],category,key,bounds,key in ['mean_axial_velocity','mean_transverse_velocity','axial_transverse_covariance','correlation'],[-1,1] if key=='correlation' else None)
    labx=z['x_mm'][0];laby=fit['intercept_mm']+fit['slope']*(origin[0]-labx);labpoints=np.c_[labx,laby];s=-((labpoints-origin)@Q.T)[:,0];order=np.argsort(s);s=s[order];labpoints=labpoints[order];a=native_sample(z,labpoints)@Q.T;U=-a[:,0];V=a[:,1];rows_csv(ROOT/'Velocity_Profiles/axial_profile.csv',[dict(s_mm=float(s[k]),lab_x_mm=float(labpoints[k,0]),lab_y_mm=float(labpoints[k,1]),U_m_s=float(U[k]),V_m_s=float(V[k]),supported=bool(np.isfinite(U[k]) and np.isfinite(V[k]))) for k in range(len(s))]);fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained');ax.plot(s,U,color='red');ax.set(xlabel=r'Leftward axial distance $s\ (\mathrm{mm})$',ylabel=LABELS['mean_axial_velocity']);save(fig,'Velocity_Profiles','axial_profile')
    stations=[a for a in settings['transverse_stations_y_p_mm'] if s.min()<=a<=s.max()];trans=np.arange(-w,w+.04,.08);sections=[]
    for distance in stations:
        points=np.c_[np.full(len(trans),-distance),trans]@Q+origin;a=native_sample(z,points)@Q.T;sections.append(dict(s_mm=distance,y_mm=trans,U_m_s=-a[:,0],V_m_s=a[:,1]))
    rows_csv(ROOT/'Velocity_Profiles/transverse_profiles.csv',(dict(s_mm=a['s_mm'],y_mm=float(trans[k]),U_m_s=float(a['U_m_s'][k]),V_m_s=float(a['V_m_s'][k])) for a in sections for k in range(len(trans))))
    for key,stem,label in [('U_m_s','transverse_axial_velocity_profiles',LABELS['mean_axial_velocity']),('V_m_s','transverse_velocity_profiles',LABELS['mean_transverse_velocity'])]:
        fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained')
        for a in sections:ax.plot(trans,a[key],label=rf'$s={a["s_mm"]:g}\,\mathrm{{mm}}$')
        ax.set(xlabel=r'$y\ (\mathrm{mm})$',ylabel=label);ax.legend(frameon=False,fontsize=8);save(fig,'Velocity_Profiles',stem)
    frames={k:np.einsum('ab,bij->aij',Q,a) for k,a in r['frames'].items()};ul=max(float(np.nanmax(abs(a[0]))) for a in frames.values());vl=max(float(np.nanmax(abs(a[1]))) for a in frames.values());ml=max(float(np.nanmax(np.hypot(*a))) for a in frames.values())
    for key,a in frames.items():
        np.savez_compressed(ROOT/'Instantaneous_Fields'/f'frame_{key}.npz',x_mm=p[...,0],y_mm=p[...,1],horizontal_u=a[0],vertical_v=a[1],axial_U=-a[0],transverse_V=a[1],original_us_scaled=r['frames'][key][0],original_vs_scaled=r['frames'][key][1]);contour(p[...,0],p[...,1],-a[0],r'$U\ (\mathrm{m\,s^{-1}})$','Instantaneous_Fields',f'frame_{key}_axial_velocity',bounds,True,[-ul,ul]);contour(p[...,0],p[...,1],a[1],r'$V\ (\mathrm{m\,s^{-1}})$','Instantaneous_Fields',f'frame_{key}_transverse_velocity',bounds,True,[-vl,vl]);contour(p[...,0],p[...,1],np.hypot(*a),r'$|\mathbf v|\ (\mathrm{m\,s^{-1}})$'.replace(r'\mathbf v',r'\mathbf{v}'),'Instantaneous_Fields',f'frame_{key}_velocity_magnitude',bounds,False,[0,ml]);fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained');d=cfg['quiver_stride'];sel=(slice(None,None,d),slice(None,None,d));q=ax.quiver(p[...,0][sel],p[...,1][sel],a[0][sel],a[1][sel],angles='xy',scale_units='xy',scale=ml/1.2,width=.002);ax.quiverkey(q,.7,.93,1.,r'$1\ \mathrm{m\,s^{-1}}$',labelpos='E');ax.set(xlabel=r'$x\ (\mathrm{mm})$',ylabel=r'$y\ (\mathrm{mm})$',xlim=bounds[:2],ylim=bounds[2:],aspect='equal');save(fig,'Instantaneous_Fields',f'frame_{key}_quiver')
    samples=np.einsum('ab,tsb->tsa',Q,r['samples']);samples[:,:,0]*=-1;np.savez_compressed(ROOT/'Data/station_samples.npz',axial_U=samples[:,:,0],transverse_V=samples[:,:,1],flags=r['station_flags'],frame_keys=r['frame_keys'],station_ids=[a['id'] for a in cfg['stations']]);rows_csv(ROOT/'Data/stations.csv',[dict(**a,lab_x_mm=float(z['x_mm'][a['row'],a['column']]),lab_y_mm=float(z['y_mm'][a['row'],a['column']]),x_mm=float(p[a['row'],a['column'],0]),y_mm=float(p[a['row'],a['column'],1])) for a in cfg['stations']])
    for k,name,label in [(0,'axial_velocity_pdf',r'$U\ (\mathrm{m\,s^{-1}})$'),(1,'transverse_velocity_pdf',r'$V\ (\mathrm{m\,s^{-1}})$')]:
        a=samples[:,:,k];bins=np.linspace(np.nanmin(a),np.nanmax(a),cfg['histogram_bins']+1);fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained')
        for j,st in enumerate(cfg['stations']):
            values=a[:,j];values=values[np.isfinite(values)];density,_=np.histogram(values,bins,density=True);ax.stairs(density,bins,label=f'{st["id"]}, N={len(values)}')
        ax.set(xlabel=label,ylabel=r'Probability density $(\mathrm{s\,m^{-1}})$');ax.legend(frameon=False,fontsize=8);save(fig,'Distributions',name)
    flags=[]
    for code,g in r['flag_fields'].items():
        gc=np.empty(z['N'].shape+(2,2));gc[...,0,0]=g['rms_V']**2;gc[...,1,1]=g['rms_U']**2;gc[...,0,1]=gc[...,1,0]=g['covariance'];gcp=np.einsum('ab,...bc,dc->...ad',Q,gc,Q);gv=np.einsum('ab,bij->aij',Q,np.stack([g['mean_V'],g['mean_U']]));np.savez_compressed(ROOT/'Data'/f'flag_{code}_statistics.npz',N=r['flag_N'][code],mean_axial_U=-gv[0],mean_transverse_V=gv[1],axial_RMS=np.sqrt(gcp[...,0,0]),transverse_RMS=np.sqrt(gcp[...,1,1]),covariance=-gcp[...,0,1])
        for j,st in enumerate(cfg['stations']):
            a=samples[:,j];good=np.isfinite(a).all(axis=1)&(r['station_flags'][:,j]==code);a=a[good];flags.append(dict(flag=code,station=st['id'],N=len(a),mean_U_m_s=float(a[:,0].mean()),mean_V_m_s=float(a[:,1].mean()),axial_RMS_m_s=float(a[:,0].std()),transverse_RMS_m_s=float(a[:,1].std())))
    rows_csv(ROOT/'Data/flag_population_sensitivity.csv',flags);vectors=[]
    for a in r['verification']:
        vv=Q@np.array([a['transverse_V_m_s'],a['axial_U_m_s']]);i,j=a['row_zero_based'],a['column_zero_based'];vectors.append(dict(frame=a['frame_key'],native_row=i,native_column=j,stored_us=a['stored_us'],stored_vs=a['stored_vs'],original_lab_u_m_s=a['transverse_V_m_s'],original_lab_v_m_s=a['axial_U_m_s'],axial_U_m_s=float(-vv[0]),transverse_V_m_s=float(vv[1]),flag=a['flag_code'],lab_x_mm=float(z['x_mm'][i,j]),lab_y_mm=float(z['y_mm'][i,j]),levelled_x_mm=float(p[i,j,0]),levelled_y_mm=float(p[i,j,1])))
    rows_csv(ROOT/'Data/vector_comparison.csv',vectors);rows_csv(ROOT/'Methods/extracted_centres.csv',centres);rows_csv(ROOT/'Methods/fit_interval_sensitivity.csv',sensitivity)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained');limit=float(np.nanmax(abs(z['mean_u'])));im=ax.contourf(z['x_mm'],z['y_mm'],-z['mean_u'],levels=np.linspace(-limit,limit,41),cmap='RdBu_r',corner_mask=False);gc=fit.get('Gaussian_centres_lab',[])
    if gc:ax.plot([a['lab_x_mm'] for a in gc],[a['lab_y_mm'] for a in gc],'k.',ms=3)
    else:ax.plot([a['lab_x_mm'] for a in centres],[a['lab_y_peak_mm'] for a in centres],'k.',ms=3)
    ax.plot(labx,laby,'k--',lw=.9);ax.set(xlabel=r'$x_{\mathrm{lab}}\ (\mathrm{mm})$',ylabel=r'$y_{\mathrm{lab}}\ (\mathrm{mm})$',aspect='equal');fig.colorbar(im,ax=ax,label=r'$-\overline{u}_{\mathrm{lab}}\ (\mathrm{m\,s^{-1}})$',shrink=.8);save(fig,'Methods','axis_fit')
    corners=np.array([[low,-w],[low,w],[high,-w],[high,w]])@Q+origin
    for k,a in enumerate([z['x_mm'],z['y_mm']]):assert np.all(corners[:,k]>=a.min()-1e-10) and np.all(corners[:,k]<=a.max()+1e-10)
    meta=json.loads((ROOT/'Methods/transformation.json').read_text());meta.update(input=str(raw),input_sha256=input_hash,frames=r['metadata']['frames'],native_shape=r['metadata']['shape'],N_range=[int(z['N'].min()),int(z['N'].max())],rotation_lab_to_levelled=Q.tolist(),inverse_rotation=Q.T.tolist(),reference_point_lab_mm=origin.tolist(),fit=fit,sensitivity=sensitivity,secondary_fit=secondary,crop_bounds_x_y_mm=bounds,crop_corners_original_lab_mm=corners.tolist(),rotation_angle_deg=-fit['downward_angle_from_left_horizontal_deg'],axial_coverage_fraction=float((high-low)/np.ptp(s)),gravity_levelled_m_s2=(Q@np.array([0,-9.80665])).tolist(),field_y_zero_definition='Single straight axis fitted to reliable Gaussian profile centres; no row-wise shifts',profile_y_zero_definition='Each transverse comparison uses y_profile=y_field-mu(s); original field coordinates exported');json_out(ROOT/'Methods/transformation.json',meta);assert sha(raw)==input_hash;gaussian_outputs();centre_measured_profiles();write_index();verify();print('Replaced the categorised outputs using the Gaussian-centred rigid field frame and centred comparison profiles.')


def write_index():
    meta=json.loads((ROOT/'Methods/transformation.json').read_text());z=dict(np.load(ROOT/'Data/statistics.npz'))
    meta.update(figure_count=sum(map(len,FIGURES.values())),mean_axial_range_m_s=[float(np.nanmin(z['mean_axial_velocity'])),float(np.nanmax(z['mean_axial_velocity']))])
    json_out(ROOT/'Methods/transformation.json',meta)
    summary=json.loads((ROOT/'Methods/summary.json').read_text());summary.update(meta);json_out(ROOT/'Methods/summary.json',summary)
    methods=ROOT/'Methods/methods.tex';text=methods.read_text();extra=r"""
The field reference $y=0$ is one straight axis fitted to reliable Gaussian profile centres
in the configured 5--22 mm downstream fitting interval. Positions and vectors undergo
one rigid transformation; individual field rows are never shifted. The downward-left
axis inclination is ANGLE degrees. In transverse comparison plots only, the fitted local
centre is subtracted from the profile coordinate; original field coordinates and offsets
are exported for inversion. Spatial axis labels remain $x$ (mm) and $y$ (mm).
""".replace('ANGLE',f"{meta['fit']['downward_angle_from_left_horizontal_deg']:.6f}")
    marker='\nThe field reference $y=0$';text=text.split(marker)[0];methods.write_text(text.rstrip()+'\n'+extra)
    captions=[]
    for category,names in FIGURES.items():
        for name in names:
            if category=='Mean_Velocity_Contours' or category=='Fluctuations' or category=='Instantaneous_Fields':
                caption=r'PZT droplet field in the single rigid Gaussian-centre frame, with the fitted straight axis at $y=0$. Motion is right-to-left; signed components, native support and genuine asymmetry are retained.'
            elif name.startswith('transverse_'):
                caption=r'Measured transverse velocity profiles at the indicated downstream stations. Each comparison coordinate subtracts its fitted Gaussian centre; original field coordinates are retained in the CSV. No field rows are shifted.'
            elif name=='gaussian_profiles_combined':
                caption=r'Gaussian profile comparisons with fitted centres at $y=0$, for $s=2,5,10,15,20,23$ mm. Dashed 2 and 5 mm fits are diagnostic poor single-Gaussian approximations.'
            elif category=='Half_Width':caption=r'Single Gaussian excess half-width $b_G=\sigma\sqrt{2\ln2}$. Only supported fits meeting the stated quality criteria are shown.'
            elif name=='axial_profile':caption=r'Mean axial velocity sampled along the fixed straight fitted axis $y=0$, versus leftward distance from the measurement reference plane.'
            elif name=='axis_fit':caption=r'Original laboratory field with reliable Gaussian centres and the fitted straight axis; the reference plane is not the atomiser surface.'
            else:caption=r'Signed PZT droplet velocity distribution at documented native stations in the Gaussian-centre rigid frame.'
            captions.append('% '+category+'/'+name+'\n'+r'\caption{'+caption+'}')
    (ROOT/'Methods/captions.tex').write_text('\n\n'.join(captions)+'\n')
    source_path=ROOT/'Methods/source_manifest.json';source=json.loads(source_path.read_text());source['current_statistics_sha256']=sha(ROOT/'Data/statistics.npz');source['current_code_sha256']={p.name:sha(p) for p in (ROOT/'Analysis_Code').glob('*.py')};json_out(source_path,source)
    entries=[]
    for category,names in FIGURES.items():
        for name in names:entries.append(dict(category=category,stem=name,files=[f'{category}/{name}.{ext}' for ext in ['pdf','svg','png']]))
    json_out(ROOT/'Methods/manifest.json',dict(figures=entries,total_figure_count=len(entries),one_half_width='Half_Width/gaussian_half_width_downstream.pdf',half_width_definition='b_G=sigma sqrt(2 ln 2), fitted Gaussian velocity excess above fitted background C',files=sorted(str(p.relative_to(ROOT)).replace('\\','/') for p in ROOT.rglob('*') if p.is_file())))
    text='# New_Setup PZT droplet analysis\n\nOne Gaussian half-width result is retained: **b_G = sigma sqrt(2 ln 2)**. The centre of each displayed Gaussian profile is y=0.\n\n'
    for category,names in FIGURES.items():text+=f'- [{category}]({category}/): '+', '.join(name.replace('_',' ') for name in names)+'.\n'
    text+='\n[Data](Data/) contains original/calibrated full fields, native sample counts, station samples and vector checks. [Methods](Methods/) contains calibration, the single rigid transformation, fit settings and validation. [Analysis_Code](Analysis_Code/) contains reusable functions. [Notebook](Notebook/New_Setup_analysis.ipynb) is the executed analysis.\n\nCalibration: 5 um/pixel, 25 us, 0.200 m/s per pixel displacement, applied once. PZT droplets move right-to-left; the measured 6.96-degree downward inclination is removed by one rigid rotation. Original signed data, true asymmetry, native sample selection and support are retained. Gaussian profile comparisons subtract their fitted centre without warping the field. Poor single-Gaussian fits remain labelled in the combined profile chart; accepted half-widths alone appear in the half-width curve. No alternative width definitions, background comparisons, block-width packages, duplicate single-station fit plots or preview collages are retained.\n\nRebuild from PZT_droplets:\n```powershell\n.\\.venv\\Scripts\\python.exe New_Setup/Results/run_analysis.py\n```\n'
    transform=json.loads((ROOT/'Methods/transformation.json').read_text());text=text.replace('6.96-degree',f"{transform['fit']['downward_angle_from_left_horizontal_deg']:.2f}-degree");text+='\nThe field y=0 axis is fitted to reliable Gaussian profile centres with one rigid transformation. Transverse measured-profile comparisons use their own fitted Gaussian centre at zero, with original field y coordinates retained in the CSV. Axis labels are simply x (mm) and y (mm). Genuine curvature and asymmetry are preserved.\n';text+='\nFor students: open Notebook/New_Setup_analysis.ipynb and run its numbered calculation sections in order. The notebook recalculates from raw displacement samples; transfer this complete Results folder and ../New_Setup_Cam1.h5 together.\n';(ROOT/'README.md').write_text(text,encoding='utf-8')


def verify(check_numerics=False):
    from PIL import Image
    for category,names in FIGURES.items():
        for name in names:
            for ext in ['pdf','svg','png']:assert (ROOT/category/(name+'.'+ext)).stat().st_size>1000
            with Image.open(ROOT/category/(name+'.png')) as im:assert min(im.info['dpi'])>599
    assert len(list((ROOT/'Half_Width').glob('*.pdf')))==1
    z=dict(np.load(ROOT/'Data/statistics.npz'));lab=dict(np.load(ROOT/'Data/original_lab_statistics.npz'));Q=z['rotation_lab_to_levelled'];np.testing.assert_allclose(Q@Q.T,np.eye(2),atol=1e-15);np.testing.assert_allclose(np.linalg.det(Q),1,atol=1e-15);original=np.stack([lab['mean_u'],lab['mean_v']],axis=-1);rot=original@Q.T;np.testing.assert_allclose(z['mean_axial_velocity'],-rot[...,0],atol=1e-12);np.testing.assert_array_equal(z['N'],lab['N'])
    g=np.load(ROOT/'Gaussian_Profiles/gaussian_profiles_combined.npz')
    for a in g['Gaussian_U_m_s']:assert g['centred_y_mm'][np.nanargmax(a)]==0
    checks=dict(categorised_paths_verified=True,one_Gaussian_half_width=True,Gaussian_centres_zero=True,original_counts_preserved=True,rotation_consistent=True,all_figures_PDF_SVG_600dpi_PNG=True)
    if check_numerics:
        cfg=json.loads((ROOT/'Methods/configuration.json').read_text());raw=(ROOT/cfg['conditions'][0]['path']).resolve();before=sha(raw);r=calculate(raw,cfg)
        for new,old in [('mean_u','mean_V'),('mean_v','mean_U')]:np.testing.assert_allclose(lab[new],r['fields'][old],atol=1e-12)
        np.testing.assert_array_equal(lab['N'],r['N']);settings=json.loads((ROOT/'Methods/alignment_configuration.json').read_text());_,_,_,_,qq,origin=fit_centres(lab,settings);np.testing.assert_allclose(qq,Q,atol=1e-15);np.testing.assert_allclose(origin,z['origin_lab_mm'],atol=1e-12);c=fit_context();fitcfg=json.loads((ROOT/'Methods/gaussian_configuration.json').read_text());selected=np.atleast_1d(np.genfromtxt(ROOT/'Gaussian_Profiles/selected_fit_parameters.csv',names=True,delimiter=',',dtype=None,encoding='utf-8'));a=interpolate(z['mean_axial_velocity'],stencil(c,selected['s_mm'],c['y']))
        for row,profile in zip(selected,a):
            fit,_=fit_gaussian(c['y'],profile,fitcfg)
            for key in ['C_m_s','A_m_s','centre_y_mm','sigma_mm','R_squared']:np.testing.assert_allclose(fit[key],row[key],atol=1e-10)
        assert sha(raw)==before;checks.update(original_HDF5_recomputed_means_match_retained_data=True,axis_transform_reproduced=True,selected_Gaussian_parameters_reproduced=True,raw_HDF5_unchanged=True)
    old=json.loads((ROOT/'Methods/validation.json').read_text());old['categorised_package']=checks;json_out(ROOT/'Methods/validation.json',old);return checks


def notebook():
    import os,tempfile,asyncio
    import nbformat as nb
    from nbclient import NotebookClient
    from jupyter_client import AsyncKernelManager
    from jupyter_client.kernelspec import KernelSpecManager
    if sys.platform=='win32':asyncio.set_event_loop_policy(asyncio.WindowsSelectorEventLoopPolicy())
    from notebook_content import build_notebook
    book=build_notebook()
    with tempfile.TemporaryDirectory(prefix='pzt_curated_') as runtime:
        os.environ['JUPYTER_RUNTIME_DIR']=runtime;manager=KernelSpecManager();spec=manager.get_kernel_spec('python3');spec.argv=[sys.executable,'-m','ipykernel_launcher','-f','{connection_file}'];manager.get_kernel_spec=lambda name:spec;client=NotebookClient(book,timeout=1800,resources={'metadata':{'path':str(ROOT)}});client.km=AsyncKernelManager(kernel_name='python3',kernel_spec_manager=manager)
        try:client.execute()
        finally:nb.write(book,ROOT/'Notebook/New_Setup_analysis.ipynb')
    print('Executed the streamlined categorised notebook.')
