# abl_specifiedmol_neutral_lscale_file

## Purpose
Check of `KLAxell_coeffs.length_scale_file`. The table holds the `lambda30`
surface length `lambda kappa z / (lambda + kappa z)` (lambda = 30 m,
kappa = 0.41) at the 32 cell centres, so the interpolation returns the table
values and the run equals `abl_specifiedmol_neutral` (default length and TKE
diffusivity) to round-off.

## Files
- `abl_specifiedmol_neutral_lscale_file.inp`: `abl_specifiedmol_neutral.inp`
  plus `KLAxell_coeffs.length_scale_file`.
- `lscale_lambda30.info`: the table, written with 17 significant digits.
- `rans_1d.info`: copied from `abl_specifiedmol_neutral`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf abl_specifiedmol_neutral_lscale_file.inp
```

## Expected Results
The plot files equal those of `abl_specifiedmol_neutral` to round-off. Checked
by hand with `amrex_fcompare -a` on an Apple M-series CPU (Release), on 2 ranks
after 10 steps and on 4 ranks after 6 steps: the largest relative difference
is 2.6e-16 to 1.3e-15 in `turb_lscale`, `mu_turb` and `tke` (the table is
computed in Python, the default length in the kernel). The large relative
values in `gpx` and `velocityz` are fields near zero (absolute differences
below 2e-14).

## CTest
`abl_specifiedmol_neutral_lscale_file` (`add_test_r`). Like the other
`add_test_r` decks it is compared with its own gold file when
`KYNEMA_SGF_TEST_WITH_FCOMPARE` is on, and otherwise only has to run. CTest
does not compare it with `abl_specifiedmol_neutral`; that comparison is the
manual check above. The unit tests `test_1eqKrans_length_scale_file` and
`KLAxellTerrainTest.length_scale_file_sets_the_surface_length` pin the
interpolation, the end values and the height reference.
