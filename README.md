# Seg-Free-Pipeline-for-Diffusion-Simulations

## Associated Submission
**Towards Multimodal Diffusion Simulations in Brain Microstructure: A Segmentation-Free Approach**

---

## Overview
This repository contains the code accompanying the submission:

*Towards Multimodal Diffusion Simulations in Brain Microstructure: A Segmentation-Free Approach.*

The project implements a segmentation-free framework for simulating diffusion in brain microstructure using histology-derived geometries. 

## Dependencies

The following external repositories are required:
 
- Monte Carlo Simulation 3D RMS Exchange  
  https://github.com/leehhtw/monte-carlo-simulation-3D-RMS-exchange  

- RaW-seg  
  https://github.com/NYU-DiffusionMRI/RaW-seg  

- EM Image Segmentation Toolbox (MATLAB) 
https://www.mathworks.com/matlabcentral/fileexchange/10956-em-image-segmentation 

These are not included in this repository.

---

## Main Code Files Description

- **EM_preprocess_map_gen.m**  
  Preprocess the electron microscopy data and produce the mesoscopic diffusivity map for simulation. Plot the simulation results (mean diffusivity and mean kurtosis with time).

- **setup_wide_pulse_simulation.m**  
  Produces the job.sh file to run wide pulse simulations on EM or HiP-CT.

- **hip_ct_dsi_odf_gen.m**  
  Calculate the orientation distribution function via diffusion spectrum imaging analysis.

- **dsi_odf_plotting.m**  
  Plot the thresholded DSI-based ODF on a sphere and its corresponding glyph.  

- **hip_ct_dt_based_odf_gen.m**  
  Preprocess HiP-CT and produce thresholding-based mask. Orientation analysis by fitting a diffusion tensor via a sliding window FT.

- **dt_based_odf_glyph.m**  
  Use the directions output from the diffusion tensor-based analysis to plot the ODF glyph.

---