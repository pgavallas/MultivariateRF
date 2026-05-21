## Generation of multivariate (cross-correlated) Gaussian random fields

### Input parameters: 
- Domain size ($Lx,Ly$)
- **Random field data**:
- Number of cross-correlated random fields $n$
- Vectors containings the means, standard deviations, correlation lengths ($x$ and $y$ directions)
- Cross correlation coefficient matrix
- Matern smoothness parameter for the adopted Matern kernel

### Method:
1. Compute cross- correlation matrix
2. Convert to positive semi definite if it is not
3. Perform eigenvalue decomposition
4. Generate Multivariate random fields via discrete KL expansion


### Example

- For the considered application ($n = 8$ cross-correlated ABD matrix components):

<h3 align="center">$8\times8$ Cross-correlation matrix </h3>

<p align="center">
  <img src="https://github.com/user-attachments/assets/596a5901-f0b7-443c-b924-1f0f4c4c5867" width="400"/>
</p>

- Autocorrelations lie on the diagonal region
- Strong correlations between components are evident (light green/ yellow regions)

<h3 align="center">Generated multivariate random field realization </h3>

<p align="center">
  <img src="https://github.com/user-attachments/assets/024a9f2c-9aa1-4acc-aed5-dabde04c34de" width="600"/>
</p>

- Standard Gaussian random fields are depicted
- Strongly correlated random fields are remarkably similar (e.g., $A_{11}, D_{11}$)
