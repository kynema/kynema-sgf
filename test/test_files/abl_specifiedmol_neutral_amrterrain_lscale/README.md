# abl_specifiedmol_neutral_amrterrain_lscale

## Purpose
Regression deck of the opt-in KLAxell forms of the amrTerrain 1-D column: the
surface length `KLAxell_coeffs.length_scale_type = amrterrain` and the TKE
diffusivity `mu_t` (`KLAxell_coeffs.sigma_k = 1.0`). The defaults stay
`lambda30` and `sigma_k = 0.5`, so `abl_specifiedmol_neutral` keeps its answers.

## Files
- `abl_specifiedmol_neutral_amrterrain_lscale.inp`: `abl_specifiedmol_neutral.inp`
  plus `KLAxell_coeffs.length_scale_type = amrterrain` and
  `KLAxell_coeffs.sigma_k = 1.0`.
- `rans_1d.info`: copied from `abl_specifiedmol_neutral`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf abl_specifiedmol_neutral_amrterrain_lscale.inp
```

## Expected Results
With z0 = 0.1 m, G and f of the deck, l_max = min(0.00027 G/|f|, 100 m) is
printed at start-up (`KLAxell: amrterrain surface length scale`). The plot
files differ from those of `abl_specifiedmol_neutral` in the eddy viscosity
and k (different length and TKE diffusivity).

## CTest
`add_test_r(abl_specifiedmol_neutral_amrterrain_lscale)` in
`test/CMakeLists.txt`; compares with its own gold file.
