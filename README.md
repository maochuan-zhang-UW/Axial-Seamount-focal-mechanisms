# Axial Seamount composite focal mechanisms: code

MATLAB and Python scripts for

> Zhang, M., Wilcock, W. S. D., Waldhauser, F., Wang, K., Schaff, D. P., Tolstoy, M., & Tan, Y. J.
> *Caldera Dynamics at Axial Seamount Revealed by Automated Composite Focal Mechanism Solutions.*
> Submitted to Journal of Geophysical Research: Solid Earth.

The focal mechanism catalogue (1-D and 3-D solutions, P-wave polarities, S/P amplitude ratios) and the stress
inversion inputs and outputs are archived on Zenodo: https://doi.org/10.5281/zenodo.24800536.

## Contents

| Folder | What it holds |
|---|---|
| `figures/` | One script per figure: Figures 1–12 of the paper and S1–S38 of the supporting information. `FIGURE_MAP.md` lists them. |
| `pipeline/` | From waveforms to earthquake groups: waveform cutting and S/P amplitudes, cross-correlation, SVD polarities, final polarities, hierarchical clustering. See `pipeline/README.md`. |
| `processing/` | Scripts that regroup the earthquakes, assemble the composite catalogue, export and run the stress inversions, and compute Tables S5 and S6. |
| `helpers/` | Functions shared by the scripts (map base, focal mechanism plotting, take-off angle tables, Kagan angle, stress plots). |
| `data/` | Empty. `data/README.md` lists the input files the scripts expect and where they come from. |

## Running a figure

```matlab
addpath('<repository>/figures');
fm4root();                          % puts the repository on the path; inputs are read from <repository>/data
run('figures/Figure11_Temperature_Share.m')
Figure07_West('1D')                 % Figures 5, 7, 8, 9, 12 and S13 are functions that take '1D' or '3D'
```

The scripts are the ones used for the paper. They read the authors' MATLAB working files, which are not part
of this repository, so they document how each figure was made rather than run as downloaded; see
`data/README.md` for the files required. Requires MATLAB R2024a with the Statistics and Machine Learning
Toolbox (and the Signal Processing Toolbox for Figures 3 and S3); Python 3 for `processing/*.py`.

## Software not included

- SKHASH (Skoumal et al., 2024), used to compute the focal mechanisms.
- STRESSINVERSE 1.1.3 (Vavryčuk, 2014), used for the stress inversions. `helpers/StressInverse_P.m` and the
  `plot_*_no_figurev2.m` functions are adapted from its MATLAB programs and call them.
- The Axial Seamount base-map functions (`axial_calderaRim`, `axial_lava2011`, `axial_lava2015`,
  `axial_sills`, `axial_stationsNewOrder`) from W. S. D. Wilcock's Axial-Endeavour-AutoLocate code.

## License

MIT (see `LICENSE`).
