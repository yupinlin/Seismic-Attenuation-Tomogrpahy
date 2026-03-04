This repository contains the numerical implementation for constructing and 
inverting 3-D seismic attenuation (Q) structures. 

The code provides a comprehensive workflow for seismic attenuation imaging using P- and S-wave spectral amplitudes. 
It utilizes a multi-frequency inversion framework to resolve spatial variations in the quality factor (Q).

Key Features:

G Matrix Construction: Builds the sensitivity (Fréchet) kernels based on ray theory within a 3-D velocity grid.

LSQR Inversion: Implements the Iterative Least-Squares (LSQR) algorithm to solve the large, sparse system of equations for 3-D Q perturbations.

Workflow:

Data Preprocessing: Calculate logarithmic amplitude residuals from wavelet-transformed spectra.

1-D Reference Model: Execute 1-D inversion to determine the regional \alpha and baseline Q.

Kernel Generation: Compute the ray-based G Matrix using a pre-defined 3-D velocity model.

3-D Inversion: Solve for spatial Q perturbations relative to the 1-D background using the LSQR solver.
