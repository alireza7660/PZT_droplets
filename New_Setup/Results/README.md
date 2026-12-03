# New_Setup PZT droplet analysis

One Gaussian half-width result is retained: **b_G = sigma sqrt(2 ln 2)**. The centre of each displayed Gaussian profile is y=0.

- [Mean_Velocity_Contours](Mean_Velocity_Contours/): mean axial velocity, mean transverse velocity, magnitude mean vector, mean instantaneous velocity magnitude.
- [Fluctuations](Fluctuations/): axial RMS, transverse RMS, axial transverse covariance, correlation.
- [Velocity_Profiles](Velocity_Profiles/): axial profile, transverse axial velocity profiles, transverse velocity profiles.
- [Gaussian_Profiles](Gaussian_Profiles/): gaussian profiles combined.
- [Half_Width](Half_Width/): gaussian half width downstream.
- [Distributions](Distributions/): axial velocity pdf, transverse velocity pdf.
- [Methods](Methods/): axis fit.
- [Instantaneous_Fields](Instantaneous_Fields/): frame 1 axial velocity, frame 1 transverse velocity, frame 1 velocity magnitude, frame 1 quiver, frame 1076 axial velocity, frame 1076 transverse velocity, frame 1076 velocity magnitude, frame 1076 quiver, frame 2151 axial velocity, frame 2151 transverse velocity, frame 2151 velocity magnitude, frame 2151 quiver.

[Data](Data/) contains original/calibrated full fields, native sample counts, station samples and vector checks. [Methods](Methods/) contains calibration, the single rigid transformation, fit settings and validation. [Analysis_Code](Analysis_Code/) contains reusable functions. [Notebook](Notebook/New_Setup_analysis.ipynb) is the executed analysis.

Calibration: 5 um/pixel, 25 us, 0.200 m/s per pixel displacement, applied once. PZT droplets move right-to-left; the measured 5.19-degree downward inclination is removed by one rigid rotation. Original signed data, true asymmetry, native sample selection and support are retained. Gaussian profile comparisons subtract their fitted centre without warping the field. Poor single-Gaussian fits remain labelled in the combined profile chart; accepted half-widths alone appear in the half-width curve. No alternative width definitions, background comparisons, block-width packages, duplicate single-station fit plots or preview collages are retained.

Rebuild from PZT_droplets:
```powershell
.\.venv\Scripts\python.exe New_Setup/Results/run_analysis.py
```

The field y=0 axis is fitted to reliable Gaussian profile centres with one rigid transformation. Transverse measured-profile comparisons use their own fitted Gaussian centre at zero, with original field y coordinates retained in the CSV. Axis labels are simply x (mm) and y (mm). Genuine curvature and asymmetry are preserved.

For students: open Notebook/New_Setup_analysis.ipynb and run its numbered calculation sections in order. The notebook recalculates from raw displacement samples; transfer this complete Results folder and ../New_Setup_Cam1.h5 together.
