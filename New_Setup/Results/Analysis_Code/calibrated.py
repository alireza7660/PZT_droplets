"""Provisional calibrated PIV: paired statistics, flag sensitivity and plots.

Internal Cartesian plot basis is [transverse V, axial U], in that order.
Every physical quantity is derived from once-converted instantaneous samples.
"""
import csv
import importlib.metadata
import json
import platform
from pathlib import Path
import numpy as np
import h5py
from plotting import contour_map, quiver_map, shared_limits, save_figure
import matplotlib.pyplot as plt


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2), encoding='utf-8')


def write_csv(path, rows):
    rows = list(rows)
    if not rows:
        return
    with Path(path).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def matrices(cfg):
    base_c = np.asarray(cfg['component_mapping'], float)
    base_x = np.asarray(cfg['coordinate_mapping'], float)
    common = np.asarray(cfg['transform'], float)
    for m in (base_c, base_x, common):
        if m.shape != (2,2) or not np.allclose(m @ m.T, np.eye(2)):
            raise ValueError('Mappings must be 2x2 orthogonal matrices')
    return common @ base_c, common @ base_x


def mapping_description(cfg):
    cm,_=matrices(cfg)
    formula=lambda row:' + '.join(f'({cfg["velocity_scale"]*row[i]:.9g}) {name}' for i,name in enumerate(cfg['components']))
    return f'V={formula(cm[0])} and U={formula(cm[1])}'


def coordinates(f, cfg):
    _, xm = matrices(cfg)
    horizontal, vertical = np.meshgrid(f['PARAMETERS/x'][:], f['PARAMETERS/y'][:])
    base = np.stack([horizontal,vertical]).astype(float)*cfg['coordinate_scale']
    base -= np.asarray(cfg['origin'])[:,None,None]
    return np.einsum('ab,bij->aij',xm,base)


def converted(group, cfg):
    """Scale once before calculating any statistics; do not read stored moments."""
    cm, _ = matrices(cfg)
    native = np.stack([group[k][:].astype(float) for k in cfg['components']])
    good = np.isfinite(native).all(axis=0)
    values = np.einsum('ab,bij->aij',cm,native)*cfg['velocity_scale']
    values[:,~good] = np.nan
    return values


class Moments:
    def __init__(self, shape):
        self.n = np.zeros(shape, dtype=np.int64)
        self.mean = np.zeros((2,*shape))
        self.m2 = np.zeros((2,*shape))
        self.cross = np.zeros(shape)
        self.velocity_magnitude = np.zeros(shape)

    def add(self, q, mask):
        n = self.n + mask
        delta = np.where(mask[None],q-self.mean,0.)
        self.mean += np.divide(delta,n[None],out=np.zeros_like(delta),where=n[None]>0)
        self.m2 += np.where(mask[None],delta*(q-self.mean),0.)
        self.cross += np.where(mask,delta[0]*(q[1]-self.mean[1]),0.)
        self.velocity_magnitude += np.divide(np.where(mask,np.hypot(*q)-self.velocity_magnitude,0.),n,
                                out=np.zeros_like(self.velocity_magnitude),where=n>0)
        self.n = n

    def finish(self, minimum):
        valid = self.n >= minimum
        var = np.divide(self.m2,self.n[None],out=np.full_like(self.m2,np.nan),where=valid[None])
        assert np.all(var[np.isfinite(var)] >= -1e-12)
        rms = np.sqrt(np.maximum(var,0))
        cov = np.divide(self.cross,self.n,out=np.full_like(self.cross,np.nan),where=valid)
        rho = np.divide(cov,rms[0]*rms[1],out=np.full_like(cov,np.nan),where=(rms[0]*rms[1])>0)
        finite = np.isfinite(rho)
        assert np.all(abs(rho[finite]) <= 1+1e-10)
        mean = np.where(valid[None],self.mean,np.nan)
        result = dict(mean_U=mean[1],mean_V=mean[0],
                      magnitude_mean_vector=np.hypot(*mean),
                      mean_instantaneous_velocity_magnitude=np.where(valid,self.velocity_magnitude,np.nan),
                      rms_U=rms[1],rms_V=rms[0],covariance=cov,correlation=rho)
        assert np.all(result['mean_instantaneous_velocity_magnitude'][valid]+1e-12 >= result['magnitude_mean_vector'][valid])
        return result


def calculate(path, cfg):
    with h5py.File(path,'r') as f:
        keys = sorted(f['PIV FIELDS'],key=int)
        xy = coordinates(f,cfg)  # xy[0] transverse y; xy[1] axial x
        shape = xy[0].shape
        total = Moments(shape)
        groups, flags_n = {}, {}
        frames = {}
        chosen = {keys[round(q*(len(keys)-1))] for q in cfg['representative_quantiles']}
        stations = cfg['stations']
        samples = np.full((len(keys),len(stations),2),np.nan)
        station_flags = np.zeros((len(keys),len(stations)),dtype=int)
        verify = []
        for t,key in enumerate(keys):
            g = f['PIV FIELDS'][key]
            q = converted(g,cfg)
            finite = np.isfinite(q).all(axis=0)
            assert q.shape == (2,*shape)
            total.add(q,finite)
            flags = g['flag'][:]
            for code in np.unique(flags):
                k = int(code)
                if k not in groups:
                    groups[k] = Moments(shape)
                    flags_n[k] = np.zeros(shape,dtype=np.int64)
                groups[k].add(q,finite & (flags==k))
                flags_n[k] += flags==k
            for s,station in enumerate(stations):
                i,j = station['row'],station['column']
                samples[t,s] = q[:,i,j]
                station_flags[t,s] = flags[i,j]
            if key in chosen:
                frames[key] = q.copy()
            for point in cfg['verification_vectors']:
                if str(point['frame']) != key:
                    continue
                i,j = point['row'],point['column']
                verify.append(dict(frame_key=key,row_zero_based=i,column_zero_based=j,
                    exported_x=float(f['PARAMETERS/x'][j]),exported_y=float(f['PARAMETERS/y'][i]),
                    axial_x_mm=float(xy[1,i,j]),transverse_y_mm=float(xy[0,i,j]),
                    stored_us=float(g['us'][i,j]),stored_vs=float(g['vs'][i,j]),
                    axial_U_m_s=float(q[1,i,j]),transverse_V_m_s=float(q[0,i,j]),flag_code=int(flags[i,j])))
        fields = total.finish(cfg['minimum_samples'])
        flag_fields = {k:a.finish(cfg['minimum_samples']) for k,a in groups.items()}
        cm,_ = matrices(cfg)
        expected_mean = np.einsum('ab,bij->aij',cm,np.stack([f['STATISTICS/U'][:],f['STATISTICS/V'][:]]))*cfg['velocity_scale']
        # This exporter-specific check is enabled only for the supplied us/vs population.
        stored_checks = {}
        if cfg['components'] == ['us','vs']:
            for index,key in [(0,'mean_V'),(1,'mean_U')]:
                np.testing.assert_allclose(fields[key],expected_mean[index],rtol=1e-10,atol=1e-10)
                stored_checks[key] = float(np.nanmax(abs(fields[key]-expected_mean[index])))
        checks = []
        for s,station in enumerate(stations):
            for code in [None,*sorted(groups)]:
                mask = np.isfinite(samples[:,s]).all(axis=1)
                if code is not None:
                    mask &= station_flags[:,s]==code
                a = samples[mask,s]
                if len(a)<cfg['minimum_samples']:
                    continue
                ff = fields if code is None else flag_fields[code]
                i,j = station['row'],station['column']
                expected = [a[:,1].mean(),a[:,0].mean(),a[:,1].std(),a[:,0].std(),np.mean((a[:,1]-a[:,1].mean())*(a[:,0]-a[:,0].mean()))]
                actual = [ff[k][i,j] for k in ['mean_U','mean_V','rms_U','rms_V','covariance']]
                np.testing.assert_allclose(actual,expected,rtol=1e-10,atol=1e-10)
                checks.append({'station':station['id'],'population':'finite_pair' if code is None else f'flag_{code}',
                               'N':len(a),'passed':True})
        np.testing.assert_array_equal(sum(a.n for a in groups.values()),total.n)
        return dict(xy=xy,fields=fields,N=total.n,frames=frames,samples=samples,
                    station_flags=station_flags,frame_keys=keys,verification=verify,
                    flag_fields=flag_fields,flag_N={k:a.n for k,a in groups.items()},
                    flag_fraction={k:a/len(keys) for k,a in flags_n.items()},
                    metadata={'frames':len(keys),'shape':list(shape),'population':'finite-pair population',
                              'N_min':int(total.n.min()),'N_max':int(total.n.max()),
                              'independent_station_checks':checks,'converted_stored_mean_checks':stored_checks,
                              'flag_counts':{str(k):int(a.n.sum()) for k,a in groups.items()}})



