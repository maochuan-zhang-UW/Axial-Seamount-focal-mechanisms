# Input files expected by the scripts

No data are stored in this repository. The scripts read the authors' MATLAB working files, which must be
placed under this folder at the paths below (the layout mirrors the authors' working directory; `fm4root()`
returns this folder). The focal mechanism catalogue and the stress inversion inputs and outputs are published
in open formats on Zenodo (see the main README); third-party data must be obtained from their sources.

| Path under `data/` | Origin |
|---|---|
| `01-scripts/AnalyseWest/I_fitting_WW_slices.mat` | authors' working file (this study) |
| `01-scripts/HASH_Manual1/02-data` | authors' working file (this study) |
| `01-scripts/SKHASH_STATION_CORR/02-data` | authors' working file (this study) |
| `02-data/A_All/Felix_DD_NSP.mat` | authors' working file (this study) |
| `02-data/A_All/Station_velo.mat` | authors' working file (this study) |
| `02-data/BOTPT_DEF_B_D_E_F_2015_2026.mat` | OOI bottom pressure / vent temperature (processed) |
| `02-data/East_fitting_contour.mat` | authors' working file (this study) |
| `02-data/Event_1024600_AXEC2.mat` | authors' working file (this study) |
| `02-data/G_FM/G_2015Erp_polished.mat` | authors' working file (this study) |
| `02-data/High_T.mat` | OOI bottom pressure / vent temperature (processed) |
| `02-data/Kagan_digitized_data_xypixs.mat` | authors' working file (this study) |
| `02-data/Kent2025_funnels.mat` | Kent et al. (2025) magma funnels |
| `02-data/Mw_from_MLDD_ext2026.mat` | magnitudes from the Wang et al. (2024a) catalogue |
| `02-data/Mw_lookup_ext2026.mat` | magnitudes from the Wang et al. (2024a) catalogue |
| `02-data/South_contour_data.mat` | authors' working file (this study) |
| `catalog/`, `stress_inversion/` | the Zenodo dataset, unzipped here (catalogue CSVs; stress inversion inputs and outputs) |
| `02-data/TakeOffAzimuth0203_ext2026.mat` | authors' working file (this study) |
| `02-data/West_Fitting.mat` | authors' working file (this study) |
| `02-data/gapfilter_ref_1D_Loose.mat` | authors' working file (this study) |
| `02-data/globe_inset.png` | authors' working file (this study) |
| `02-data/kameanBoundary.mat` | authors' working file (this study) |
| `02-data/plot_data_CC1_Figure02.mat` | authors' working file (this study) |
| `02-data/plot_data_cc_fig02.mat` | authors' working file (this study) |
| `ColormapZMC.mat` | authors' working file (this study) |
| `E_Po_ALL_RT2026AGUV2.mat` | authors' working file (this study) |
| `Event1D_3D_Extend_SKAHSH_Loose.mat` | authors' working file (this study) |
| `Event1D_3D_Extend_SKAHSH_Loose_QC_regroup.mat` | authors' working file (this study) |
| `Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup.mat` | authors' working file (this study) |
| `Event1D_3D_Extend_SKAHSH_Po_Clu_Loose_QC_regroup_final.mat` | authors' working file (this study) |
| `F_Cl_Merge_withFM.mat` | authors' working file (this study) |
| `F_Cl_Merge_withFM_Mw.mat` | authors' working file (this study) |
| `G_HASH_Merge_final.mat` | authors' working file (this study) |
| `MJ03C_vent_fluid_temperature_2022_to_2026.nc` | OOI bottom pressure / vent temperature (processed) |
| `external/FM/01-scripts/HASH_Manual/velmod2.dat` | Baillard et al. (2019) velocity model |
| `external/FM/02-data/Alldata/Axial-1998-Fissures.txt` | Clague et al. (2017) fissure outlines |
| `external/FM/02-data/Alldata/Axial-em300-gmt-25m.grd` | EM300 bathymetry grid |
| `external/FM/02-data/Alldata/Bailard3DV/JdF_Axial_Wilcock/3D_Baillard.mat` | Baillard et al. (2019) velocity model |
| `external/FM/02-data/Alldata/Bailard3DV/vel` | Baillard et al. (2019) velocity model |
| `external/FM/02-data/Alldata/Fissures2011/JdF_Axial_Clague/Axial-2011-fissures-points-geo-v2.txt` | Clague et al. (2017) fissure outlines |
| `external/FM/02-data/Alldata/Fissures2015/JdF_Axial_Clague/Axial-2015-fissures-points-geo-v2.txt` | Clague et al. (2017) fissure outlines |
| `external/FM/02-data/Alldata/magma_chamber_dimensions/axial_amc_Arnulf.mat` | Arnulf et al. (2018) magma-chamber surface |
| `external/FM/02-data/F_Cl_W.mat` | authors' earlier working files |
| `external/FM/02-data/Pre_data_Felix/A_Felix_W.mat` | authors' earlier working files |
| `external/FM/02-data/Pre_data_Felix/Con_AS1_W.mat` | authors' earlier working files |
| `external/FM/02-data/Pre_data_Felix/Con_AS2_W.mat` | authors' earlier working files |
| `external/FM/02-data/Pre_data_Felix/Con_CC1_W.mat` | authors' earlier working files |
| `external/FM/02-data/Pre_data_Felix/Con_EC1_W.mat` | authors' earlier working files |
| `external/FM/02-data/Pre_data_Felix/Con_EC2_W.mat` | authors' earlier working files |
| `external/FM/02-data/Pre_data_Felix/Con_EC3_W.mat` | authors' earlier working files |
| `external/FM/02-data/Pre_data_Felix/Con_ID1_W.mat` | authors' earlier working files |
| `external/FM/02-data/V_wave_manual_picked_W.mat` | authors' earlier working files |
| `external/FM3/02-data/A_All/evMw.txt` | magnitudes from the Wang et al. (2024a) catalogue |

Figures are written to `data/03-output-graphics/`.
