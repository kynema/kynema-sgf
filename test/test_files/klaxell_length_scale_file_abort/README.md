# klaxell_length_scale_file_abort

## Purpose
`KLAxell_coeffs.length_scale_file` must hold strictly increasing heights.
This deck gives a table with the height 100 m twice and must abort.

## Files
- `klaxell_length_scale_file_abort.inp`: `abl_specifiedmol_neutral.inp` plus
  `KLAxell_coeffs.length_scale_file`.
- `lscale_bad.info`: the table; its fourth line repeats the height 100 m.
- `rans_1d.info`: copied from `abl_specifiedmol_neutral`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf klaxell_length_scale_file_abort.inp
```

## Expected Results
The run aborts with
`KLAxell_coeffs.length_scale_file: line 4 of lscale_bad.info: heights must increase`.

## CTest
`klaxell_length_scale_file_abort` passes when the output matches that message
(`PASS_REGULAR_EXPRESSION`).
