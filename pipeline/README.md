# Processing pipeline: waveforms to earthquake groups

Run in order. Each stage reads the output of the one before.

| Stage | Script | What it does |
|---|---|---|
| A | `A1_read_catalog_cut_waveforms.m` | Reads the P and S picks and the relocated catalogue and cuts the waveforms around the picks at the seven stations. |
| A | `A2_cut_waveforms_SP_amplitudes.m` | Single-pass version of A1 that also measures noise, P and S amplitudes. |
| A | `A3_SP_amplitude_ratios.m` | Computes the S/P amplitude ratios from the cut waveforms. |
| A | `obtain_*.m` | Functions that extract P and S windows from the hourly waveform files. |
| A | `A4_divide_regions.m` | Partitions the earthquakes into the regions that are analysed separately. |
| B | `B_cross_correlation.m`, `B_cross_correlation_parallel.m` | Cross-correlates the P waveforms of all earthquake pairs at each station; the second is a parallel version. |
| C | `C_SVD_polarity.m` | Builds the signed correlation matrix and takes the first singular vector to obtain relative polarities. |
| D | `D_manual_polarity_picks.m` | Interactive display used to pick the polarities that fix the sign of each SVD solution. |
| E | `E_final_polarities.m` | Combines the SVD result with the manual picks into the final polarities. |
| F | `F_hierarchical_clustering.m` | Groups earthquakes by location, S/P ratio and polarity for the composite focal mechanisms. |

The composite focal mechanisms were then computed with SKHASH (not included; see the main README) and assembled
by the scripts in `processing/`.

The scripts contain the file names of the authors' working directory and are provided as a record of the method.
