"""Teaching notebook generated from the same staged calculation as the command-line rebuild."""
import ast, inspect, textwrap
import nbformat as nb


def build_notebook():
    from workflow import run
    cells=[]
    def md(text): cells.append(nb.v4.new_markdown_cell(text))
    def code(text): cells.append(nb.v4.new_code_cell(text))
    md("""# New_Setup: PZT droplet velocity and spreading

Run sections **in order**, using the project Python environment. This notebook performs the calculation, rather than only displaying saved images. Later sections can be rerun after their inputs exist in memory. A fresh kernel requires rerunning the earlier sections.

Keep the `Results` directory together with `../New_Setup_Cam1.h5`. Open this notebook from `Results/Notebook`, or launch Jupyter from the project root. Dependencies: NumPy, h5py, Matplotlib, Pillow, nbformat, nbclient and ipykernel. The existing `.venv` contains these dependencies.

**Scope:** PZT droplets only; no ZNMF or interaction predictions. Executing this notebook replaces the current categorized outputs in place. Raw HDF5 is read only. PDF, SVG and 600-dpi PNG exports are retained; there is one Gaussian half-width result.

**Conventions:** droplets travel right-to-left. Laboratory horizontal velocity is right-positive and vertical velocity is upward-positive. One rigid transformation aligns the field; displayed axial velocity $U$ is left-positive, transverse velocity $V$ upward-positive. Spatial labels are simply $x$ (mm), $y$ (mm); downstream distance is $s=-x$. Calibration is **5 micrometres/pixel, 25 microseconds**, hence **0.200 m/s per pixel displacement**, applied once to instantaneous samples before statistics.

Stored `us/vs` are interpreted as horizontal/vertical pixel displacements under the inherited processing convention. Their means are checked against exported statistics. Flag definitions are unresolved: finite paired samples are the analysis population, not independently validated vectors. No flag group is automatically rejected.
""")
    code(r'''from pathlib import Path
import sys, json
import numpy as np
from IPython.display import display, Image, Markdown
sys.dont_write_bytecode = True
candidates = [Path.cwd(), *Path.cwd().parents,
              Path.cwd() / 'New_Setup' / 'Results']
project = next((p for p in candidates if (p / 'Analysis_Code' / 'workflow.py').is_file()), None)
if project is None:
    raise FileNotFoundError('Open from Results/Notebook, Results, or the PZT_droplets root.')
sys.path.insert(0, str(project / 'Analysis_Code'))
from workflow import (ROOT, CATEGORIES, FIGURES, LABELS, save, contour,
                      gaussian_outputs, centre_measured_profiles, write_index, verify)
from plotting import plt
from calibrated import calculate
from analyse import fit_centres, native_sample
from downstream_analysis import sha, rows_csv, json_out
print('Results:', ROOT)
def show_figures(category, names=None):
    for name in (FIGURES[category] if names is None else names):
        display(Markdown('**' + name.replace('_', ' ') + '**'))
        display(Image(filename=str(ROOT / category / (name + '.png')), width=850))
''')
    md("""## 1. Settings and input checks
Inspect the three settings files before changing an experiment. The calculation below uses the saved settings without changing them. Modify paths, calibration, native station indices and fit criteria centrally, rather than editing individual plotting cells. Changing calibration requires recalculation from raw displacements; never multiply saved calibrated velocities again.
""")
    code("for filename in ['configuration.json', 'alignment_configuration.json', 'gaussian_configuration.json']:\n    print(filename)\n    print(json.dumps(json.loads((ROOT/'Methods'/filename).read_text()), indent=2))")
    stages=[
      ('2. Raw displacement samples and ensemble statistics','for category in CATEGORIES:', 'centres,fit,sensitivity,secondary,Q,origin=',
       'Streams all frames, applies calibration once, and accumulates paired population moments. RMS and covariance use population normalization. Representative actual frames, station samples and flag populations are retained. The original laboratory statistics are saved separately.'),
      ('3. One fitted axis and rigid coordinate/vector transformation','centres,fit,sensitivity,secondary,Q,origin=', 'radius=0.',
       'Reliable Gaussian centres define one straight axis over the configured fitting interval. The earlier peak-axis estimate is only an initialization. Positions and vectors use the same orthonormal matrix Q; covariance uses Q C Q?. All native nodes are retained. The origin is the fitted axis at the rightmost supported measurement plane, not the atomiser surface. Genuine curvature and asymmetry remain.'),
      ('4. Rectangular measured-support view and mean/fluctuation contours','radius=0.', 'labx=z[',
       'The symmetric transverse view lies entirely within rotated measurement support. Cropping changes the view only. Mean components and covariance retain signs, RMS is nonnegative, and correlation uses [-1,1]. No unmeasured corners are filled.'),
      ('5. Fixed-axis axial profile and transverse section extraction','labx=z[', 'frames={',
       'Sample the straight fitted axis and documented downstream stations using supported bilinear interpolation. No extrapolation, smoothing, row-wise field shifts or side averaging. Transverse comparison coordinates are centred in Section 9; the original rigid-frame positions remain exported.'),
      ('6. Actual instantaneous fields and vector arrows','frames={', 'samples=np.einsum',
       'Rotate actual selected instantaneous components using Q. Comparable frames share component limits. Quivers use the rotated Cartesian vectors, not reconstructions from mean quantities.'),
      ('7. Velocity distributions, flag diagnostics and vector verification','samples=np.einsum', 'fig,ax=plt.subplots(figsize=(8,5)',
       'Export native-station distributions, per-flag population diagnostics, and stored/converted vector examples. Flag sensitivity is diagnostic and does not establish physical validity.'),
      ('8. Axis diagnostic and transformation metadata','fig,ax=plt.subplots(figsize=(8,5)', None,
       'Overlay fitted Gaussian centres on the original laboratory contour. Check rectangular crop corners, save inverse coordinates and transformed gravity, and verify the raw-file hash. The original laboratory measurements are not overwritten by aligned fields.')]
    body=textwrap.dedent(inspect.getsource(run)).split('\n',1)[1]
    body=textwrap.dedent(body)
    # Split only at complete source lines; expand semicolon-packed reusable code for teaching.
    lines=body.splitlines()
    for title,start,end,description in stages:
        first=next(i for i,line in enumerate(lines) if line.startswith(start))
        last=next((i for i,line in enumerate(lines) if i>first and end and line.startswith(end)), len(lines))
        chunk='\n'.join(lines[first:last])
        if end is None:
            chunk=chunk.split(';gaussian_outputs();')[0]
        md('## '+title+'\n'+description)
        code(ast.unparse(ast.parse(chunk)))
        if title.startswith('3.'):
            code("print('Downward-left angle (degrees):', fit['downward_angle_from_left_horizontal_deg'])\nprint('Laboratory reference point (mm):', origin)\nprint('Axis residual RMS (mm):', fit['residual_RMS_mm'])")
        if title.startswith('4.'):
            code("print('Plot bounds [xmin,xmax,ymin,ymax] (mm):', bounds)\nshow_figures('Mean_Velocity_Contours')\nshow_figures('Fluctuations')")
        if title.startswith('6.'):
            code("show_figures('Instantaneous_Fields', ['frame_1076_axial_velocity', 'frame_1076_transverse_velocity', 'frame_1076_quiver'])")
        if title.startswith('8.'):
            code("show_figures('Methods')")
    md(r"""## 9. Gaussian profiles, centring and the single half-width
Fit the signed measured profile with $U(y)=C+A\exp[-(y-\mu)^2/(2\sigma^2)]$ using finite supported observations. The sole half-width is $b_G=\sigma\sqrt{2\ln2}$, relative to the fitted background C. Fit thresholds and station locations are in `gaussian_configuration.json`.

Poor single-Gaussian fits remain labelled in the comparison; they are not included as accepted half-widths. The near-field two-peaked profiles should not be interpreted as Gaussian merely because a model can be fitted.

For transverse **comparison plots only**, subtract each fitted centre from its y coordinate. The field itself retains the one rigid transformation. `original_field_y_mm` and centre offsets preserve the exact mapping. This distinguishes local profile centring from bending or symmetrising the measured field.
""")
    code("all_gaussian_fits, selected_gaussian_fits = gaussian_outputs()\ncentre_measured_profiles()\nshow_figures('Velocity_Profiles')\nshow_figures('Gaussian_Profiles')\nshow_figures('Half_Width')")
    md('## 10. Reproducibility and scientific checks\nCheck inverse positions, vector magnitudes, covariance eigenvalues/trace, native counts, and the inverse mapping for centred profile coordinates. Export the current manifest, methods and captions.')
    code('''np.testing.assert_allclose(p @ Q + origin, position, atol=1e-12)
np.testing.assert_allclose(np.linalg.norm(v,axis=-1), np.linalg.norm(velocity,axis=-1), atol=1e-12)
np.testing.assert_allclose(np.trace(Cp,axis1=-2,axis2=-1),np.trace(C,axis1=-2,axis2=-1),atol=1e-12)
np.testing.assert_allclose(np.linalg.eigvalsh(Cp),np.linalg.eigvalsh(C),atol=1e-12)
retained = np.load(ROOT/'Data/statistics.npz')
np.testing.assert_array_equal(retained['N'],z['N'])
profiles = np.genfromtxt(ROOT/'Velocity_Profiles/transverse_profiles.csv',names=True,delimiter=',')
np.testing.assert_allclose(profiles['y_mm']+profiles['profile_centre_in_field_y_mm'],profiles['original_field_y_mm'],atol=1e-12)
assert sha(raw) == input_hash
write_index()
print(json.dumps(verify(),indent=2))
print('Inverse transforms, magnitude, covariance and centred-profile mapping: passed.')
''')
    md("""## 11. Further work by students
Use the exported native arrays as starting points. Document any new sample selection, station choice or model before comparing it with these results. Array `statistics.npz` contains aligned coordinates, original laboratory coordinates, means, covariance tensors, sample counts, rotation and inverse transformation. Missing support must remain missing. The fixed-axis profile and individually centred transverse profiles sample different lines/coordinates.

Rebuild the complete package and execute this notebook from the project root:
```powershell
.\\.venv\\Scripts\\python.exe New_Setup/Results/run_analysis.py
```
Read-only independent raw-data check (recomputes statistics without regenerating figures):
```powershell
.\\.venv\\Scripts\\python.exe New_Setup/Results/run_analysis.py --check-numerics
```
Transfer the whole Results folder plus the raw HDF5 file, not the notebook alone. No interaction predictions or unmeasured droplet-size inference are included.
""")
    return nb.v4.new_notebook(cells=cells,metadata=dict(kernelspec=dict(display_name='Python PZT',language='python',name='python3')))
