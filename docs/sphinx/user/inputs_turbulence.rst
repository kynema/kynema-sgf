.. _inputs_turbulence:

Section: turbulence
~~~~~~~~~~~~~~~~~~~

This section is for setting turbulence model parameters

.. input_param:: turbulence.model

   **type:** String, optional, default = Laminar

   Specifies which turbulence model to use, by default "Laminar" is
   chosen (effectively no turbulence model).  Currently the supported
   turbulence models are "Smagorinsky", "AMD", "Kosovic", 
   "OneEqKsgsM84", "KOmegaSST", "KOmegaSSTIDDES" or "KLAxell".

   
.. input_param:: Smagorinsky_coeffs.Cs

   **type:** Real, optional, default = 0.135

   Specifies the coefficient used in the `Smagorinsky` turbulence model.

The `Kosovic` model adds the nonlinear backscatter stress of Kosovic (1997) to
a Smagorinsky eddy viscosity. The nonlinear stress acts through the
`NonLinearSGSTerm` momentum source, which must be listed in
`ICNS.source_terms`. With `C_1 = C_2` the stress is

.. math::

   \tau^{NL}_{ij} = -(C_s \Delta)^2 C_1
   \left( S_{ik} S_{kj} + S_{ik} R_{kj} - R_{ik} S_{kj} \right),

where :math:`S` and :math:`R` are the symmetric and antisymmetric parts of
the velocity gradient :math:`\partial u_i / \partial x_j`, and the isotropic
part is absorbed in the pressure. The model also reads
:input_param:`ABL.surface_roughness_z0`, :input_param:`ABL.kappa`,
`ABL.mo_beta_m`, `ABL.mo_gamma_m` and :input_param:`ABL.surface_stability_type`.

.. input_param:: Kosovic.Cb

   **type:** Real, optional, default = 0.36

   Backscatter coefficient. It sets :math:`C_s = \sqrt{8 (1 + C_b) / (27 \pi^2)}`
   and :math:`C_1 = C_2 = \sqrt{960}\, C_b / (7 (1 + C_b) S_k)` with
   :math:`S_k = 0.5`. Must be >= 0; 0 turns the nonlinear stress off.

.. input_param:: Kosovic_coeffs.Cs

   **type:** Real, optional, default = value set by `Kosovic.Cb`

   Replaces the Smagorinsky coefficient computed from `Kosovic.Cb`. It does
   not change :math:`C_1`. Must be > 0.

.. input_param:: Kosovic.surfaceRANS

   **type:** Boolean, optional, default = false

   Blends the LES length scale with the near-wall RANS length scale
   :math:`(\kappa z / \phi_m(z/L))^2`, where :math:`z` is the height of the
   top face of the cell above the ground (the lower domain face, or the
   terrain with `TerrainDrag`).

.. input_param:: Kosovic.switchLoc

   **type:** Real, optional, default = 24.0

   Height (m) of the RANS-LES blend, :math:`f = \exp(-z/z_{switch})`. Read
   only with `Kosovic.surfaceRANS = true`. Must be > 0.

.. input_param:: Kosovic.surfaceRANSExp

   **type:** Real, optional, default = 2.0

   Exponent :math:`n` of the blend, :math:`(1-f)^n` for LES and :math:`f^n`
   for RANS. Read only with `Kosovic.surfaceRANS = true`. Must be > 0.

.. input_param:: Kosovic.LESTurbOff_transition_zaglstart

   **type:** Real, optional, default = no limit

   Height above the ground (m) where the model starts to be tapered off with
   a cosine-squared function. Must be <= `Kosovic.LESTurbOff_transition_zaglend`.

.. input_param:: Kosovic.LESTurbOff_transition_zaglend

   **type:** Real, optional, default = no limit

   Height above the ground (m) above which the eddy viscosity and the
   nonlinear stress are zero. Equal start and end heights give a step.

.. input_param:: Kosovic.muCoeff

   **type:** Real, optional, default = 3.0

   Ratio of the turbulent thermal diffusivity to the eddy viscosity (the
   inverse turbulent Prandtl number). Must be >= 0. The stability correction
   of the eddy viscosity, :math:`\sqrt{|S|^2 - 3 N^2}`, keeps the factor 3
   whatever this value is.

.. input_param:: Kosovic.writeTerms

   **type:** Boolean, optional, default = false

   Adds the fields `Nij` (the tensor
   :math:`4 (S_{ik} S_{kj} + S_{ik} R_{kj} - R_{ik} S_{kj})`, unscaled) and
   `divNij` (the momentum source) to the plot files.


   

.. input_param:: KLAxell_coeffs.Cmu

   **type:** Real, optional, default = 0.556

   Neutral stability constant :math:`C_\mu` of the `KLAxell` model. It sets the
   eddy viscosity, and the `KransAxell` source uses the same value for the
   dissipation and for the wall value of the turbulent kinetic energy. Must be
   > 0; the run aborts otherwise. `ABL.Cmu`, if given, must equal it.

.. input_param:: KLAxell_coeffs.Cb_stable

   **type:** Real, optional, default = 0.25

   Coefficient of the buoyancy length scale :math:`C_b \sqrt{k}/N` in stable
   stratification. Must be > 0; the run aborts otherwise.

.. input_param:: KLAxell_coeffs.Cb_unstable

   **type:** Real, optional, default = 0.35

   Coefficient of the length scale in unstable stratification. Must be > 0;
   the run aborts otherwise.

.. input_param:: KLAxell_coeffs.sigma_k

   **type:** Real, optional, default = 0.5

   Schmidt number :math:`\sigma_k` of the turbulent kinetic energy: the TKE
   equation diffuses with :math:`\mu_t / \sigma_k`. The default 0.5 keeps the
   earlier diffusivity :math:`2 \mu_t`. 1.0 is the value of Axell and Liungman
   (2001) and of the 1-D column of amrTerrain, which writes it into the decks
   it makes. Must be finite and > 0; the run aborts otherwise.

.. input_param:: KLAxell_coeffs.long_tail_length

   **type:** Real, optional, default = 0

   Long-tail stable mixing of the ECMWF model (Beljaars and Viterbo 1998;
   IFS documentation Part IV, cycle 50r1, equations 3.55 and 3.57) in stable cells,
   with :math:`\lambda` this value (m), :math:`Ri = N^2/S^2`, :math:`S` the
   strain-rate magnitude and :math:`z` the height above the ground:

   .. math::

      \frac{1}{l} = \frac{1}{\kappa z} + \frac{1}{\lambda}, \quad
      K_m = \frac{l^2 S}{1 + 2 b\, Ri / \sqrt{1 + d\, Ri}}, \quad
      K_h = \frac{l^2 S}{1 + 2 b\, Ri \sqrt{1 + d\, Ri}}, \quad
      b = 5,\ d = 1.

   :math:`\mu_t` is at least :math:`\rho K_m` and the heat diffusivity
   :math:`\mu_t / Pr_t` at least :math:`\rho K_h`; the buoyancy production
   of :math:`k` uses the larger heat diffusivity. Unlike the
   :math:`k`-:math:`l` closure this mixing vanishes neither with :math:`k`
   nor at a critical Richardson number. Above a stable boundary layer
   :math:`k` and :math:`\mu_t` otherwise go to zero, and in a wide domain
   roll structures a few km apart can grow. The extra mixing weakens and
   raises a low-level jet.

   Notes. :math:`S` is the full strain-rate magnitude
   :math:`\sqrt{2 S_{ij} S_{ij}}`, not only the vertical shear of the ECMWF
   model, so horizontal deformation lowers :math:`Ri`. :math:`\mu_t` is one
   value, so horizontal mixing is raised with vertical mixing. The raised
   :math:`\mu_t` and heat diffusivity enter the shear and buoyancy
   production of :math:`k`, so the floor feeds :math:`k`. The floor is zero
   for :math:`N^2 \le N^2_0 = 10^{-6}\ \mathrm{s^{-2}}` (a gradient of
   about :math:`3 \times 10^{-5}` K/m at 300 K) and rises linearly, by the
   factor :math:`(N^2 - N^2_0)/N^2_0`, to the full value at
   :math:`2 N^2_0`; stable layers (:math:`N^2` of :math:`10^{-4}` to
   :math:`10^{-3}\ \mathrm{s^{-2}}`) are not affected. The functions tend to the neutral
   :math:`l^2 S` as :math:`N^2 \to 0^+`, and in a neutral layer the
   potential temperature carries solver noise (:math:`|N^2|` up to about
   :math:`6 \times 10^{-7}\ \mathrm{s^{-2}}`); a floor starting at
   :math:`N^2 = 0` switched on and off from cell to cell there. The ramp
   keeps the floor continuous where noise exceeds :math:`N^2_0`. Above
   :math:`Ri \approx 0.5` the heat flux :math:`K_h N^2` falls as :math:`N^2` grows, a property of these functions
   that can sharpen an inversion. :math:`K_m` grows faster than :math:`S`
   (:math:`d \ln K_m / d \ln S` up to 2.3), and :math:`\mu_t` is evaluated
   from the previous step's velocity, so the Crank-Nicolson diffusion of
   momentum stays stable only for :math:`K_m \Delta t / \Delta z^2` below
   about 0.2 (backward Euler: about 0.37). The terrain face stress and the
   canopy limit act after the floor and can lower :math:`\mu_t` in drag
   cells. The same form and cutoff as the amrTerrain 1-D column's
   ``oneDSolverLongTailLength`` (its ``LT_N2_MIN``), and the form of ERF's
   ``erf.rans_long_tail_length``, which has no cutoff; with ``auto``
   amrTerrain writes the Coriolis length (97 to 100 m for the stable Reunion
   cases) for a stable case and 0 for neutral and unstable ones. 0 (default): off. Must be finite and
   :math:`\ge 0`, and needs :input_param:`KLAxell_coeffs.legacy_alphaeff` =
   false; the run aborts otherwise.

.. input_param:: KLAxell_coeffs.length_scale_type

   **type:** String, optional, default = ``lambda30``
   (``table`` when :input_param:`KLAxell_coeffs.length_scale_file` is given)

   The surface (geometric) length scale :math:`l_s(z)`, :math:`z` the height
   above the ground as for :input_param:`KLAxell_coeffs.length_scale_file`.

   - ``amrterrain``: the length of the amrTerrain 1-D column,
     :math:`1/l_s^2 = 1/(\kappa (z + z_0))^2 + 1/l_{max}^2` with
     :math:`l_{max} = \min(0.00027\, G / |f|, 100\ \mathrm{m})`.
     :math:`z_0` is the wall model's roughness (``ABL.surface_roughness_z0``,
     or ``ABL.aerodynamic_roughness_length`` when the aerodynamic and
     thermal lengths are both given), :math:`G` the horizontal
     speed of ``GeostrophicForcing.geostrophic_wind`` and :math:`f` the
     Coriolis parameter of ``CoriolisForcing``. Without both of those
     momentum sources, :math:`l_{max} = 100` m.
   - ``lambda30``: :math:`\lambda \kappa z / (\lambda + \kappa z)` with
     :math:`\lambda = 30` m (default), the form used before this input
     existed.
   - ``table``: :input_param:`KLAxell_coeffs.length_scale_file`.

   Any other value aborts. ``table`` without a file, or a file with another
   type, aborts. ``amrterrain`` aborts if :math:`z_0` is not finite and > 0,
   if ``GeostrophicForcing`` is active without
   ``GeostrophicForcing.geostrophic_wind`` (for example with a time table),
   or if :math:`G` is 0 with ``CoriolisForcing`` active (without it,
   :math:`l_{max} = 100` m whatever :math:`G`).

.. input_param:: KLAxell_coeffs.length_scale_file

   **type:** String, optional, default = none

   Table of the surface length scale :math:`l_s(z)`, with :math:`z` the
   height above the ground: the distance from the wall at ``geometry.prob_lo``
   on flat ground; with ``TerrainDrag``, the height above the terrain height,
   or above the top face of the blanked column with
   :input_param:`KLAxell.terrain_blanked_face_length`, and at least
   :math:`\Delta z / 2` in either case. Each line holds two numbers,
   the height in m and the length in m; blank lines and lines that start
   with ``#`` are skipped. :math:`l_s` is interpolated linearly in the table
   and held at its end values outside it. Giving the file selects
   ``table`` in :input_param:`KLAxell_coeffs.length_scale_type`.

   The 1-D column of amrTerrain writes this table (``rans_1d_lscale.info``)
   with the length it used to make the initial profile in
   ``ABL.rans_1dprofile_file``. With ``lambda30`` the model's
   length differs from the column's (by a factor of 0.47 at 100 m for a
   column with a 87 m asymptotic length), and the precursor moves away from
   the profile with an inertial oscillation. The table, or the ``amrterrain``
   form with the same :math:`z_0`, :math:`G` and :math:`f`, removes that
   difference. Other differences between the two closures remain, for
   example the neutral switch below :input_param:`ABL.meso_sponge_start`,
   the default stable length coefficient (0.25 here, 0.35 in the column) and
   the wall condition for :math:`k`.

   The run aborts when the file cannot be opened, when a line does not hold
   exactly two finite numbers, when a height is negative or does not
   increase, when a length is not > 0, or when there are fewer than two
   rows.

.. input_param:: KLAxell_coeffs.legacy_alphaeff

   **type:** Boolean, optional, default = false

   The turbulent heat diffusivity is :math:`\mu_t / Pr_t(R_t)`. By default
   :math:`R_t` is the value used for the eddy viscosity in the same step,
   including the neutral switch (:math:`R_t = 0` when the magnitude of
   `ABL.surface_temp_flux` is below :math:`10^{-5}` and the height is at or
   below :input_param:`ABL.meso_sponge_start`). The heat flux then
   matches the buoyancy production, which uses :math:`C_\mu'(R_t)`. With
   `true`, :math:`R_t` is recomputed from the updated length scale without
   the neutral switch, as in earlier versions.

`KLAxell_coeffs.Cmu_prime` and `KLAxell_coeffs.prandtl` were read but never used: the
stability function :math:`C_\mu'` and the turbulent Prandtl number follow from `Cmu` and
the turbulent Richardson number. Setting either key now aborts the run. The `KLAxell`
length scale uses :input_param:`ABL.kappa`, like the `KransAxell` wall boundary condition.

The following inputs change how the ``KLAxell`` model treats the cells next to
the terrain with ``TerrainDrag`` (binary blanking). They are all off by
default, and with every one of them off the model is unchanged;
:input_param:`TerrainDrag.wall_treatment` ``= improved`` turns them all on.
They have no effect on flat ground; turned on without ``TerrainDrag`` in
:input_param:`incflo.physics` they abort. Use them with
``incflo.diffusion_type = 2`` (see :input_param:`TerrainDrag.wall_treatment`).

.. input_param:: KLAxell.terrain_wall_stencil

   **type:** Boolean, optional, default = false (true with
   :input_param:`TerrainDrag.wall_treatment` ``= improved``)

   Computes the strain rate of the fluid cells next to the blanked cells with
   the stencil flat ground uses at its bottom wall, the wall being the face of
   the blanked cell. A central difference into a blanked cell reads the
   near-zero velocity that the drag holds there, which for a horizontal wall
   gives :math:`\partial U/\partial z = U_{k+1}/(2\Delta z)`,
   :math:`\ln(1.5\Delta z/z_0)/4` times the log-law shear (1.4 at
   :math:`\Delta z` = 2 m, :math:`z_0` = 0.01 m), and a wall-cell TKE above the value flat ground reaches.
   With this option, in each direction that has a blanked neighbor the
   tangential velocity takes the one-sided derivative
   :math:`(-3u_0 + 4u_1 - u_2)/(2\Delta x)` over the wall cell and the next
   two fluid cells, and the wall-normal velocity the derivative through its
   zero wall value, :math:`(u_0 + u_1/3)/\Delta x`. Between two blanked
   neighbors the derivative is zero; at a domain face the usual boundary
   stencil is kept.

.. input_param:: KLAxell.terrain_blanked_face_length

   **type:** Boolean, optional, default = false (true with
   :input_param:`TerrainDrag.wall_treatment` ``= improved``)

   Measures the mixing length from the top face of the blanked column instead
   of the terrain height. A cell is blanked when its center is at or below
   the terrain height :math:`h`, so the resolved wall is the face at
   :math:`z_f = z_{lo} + \max(0, \Delta z\,\lfloor (h - z_{lo})/\Delta z + 1/2 \rfloor)`,
   and the height entering the mixing length is
   :math:`\max(z_c - z_f, \Delta z/2)`, as flat ground measures it from its
   wall. The count of blanked cells is checked against the same test that
   ``TerrainDrag`` uses, so that it also matches when :math:`h` is at a cell
   center. Not available in the ocean-wave mode of ``TerrainDrag`` (aborts
   if set there). Measured from :math:`h` it is up to :math:`\Delta z/2` smaller in the
   first fluid cells, depending on where :math:`h` falls within its cell.

.. input_param:: KLAxell.terrain_face_stress

   **type:** Boolean, optional, default = false (true with
   :input_param:`TerrainDrag.wall_treatment` ``= improved``)

   Sizes the turbulent viscosity of the drag cells (the first fluid cell above
   a blanked column) so that the face above each one carries the wall stress
   of the ``DragForcing`` wall law. ``DragForcing`` relaxes the drag cell
   toward the log-law velocity of the cell above it, which fixes the velocity
   difference across that face; with the model viscosity the resolved flux
   through it falls short of :math:`u_*^2`. With this option

   .. math::

      u_* = \frac{\kappa |U_{k+1}|}{\ln(1.5\Delta z/z_0) - \psi_m(1.5\Delta z/L)},
      \qquad
      \mu_f = \frac{\rho u_*^2 \Delta z}{\max(|U_{k+1} - U_k|, 10^{-2})},
      \qquad
      \mu_k = \max(2\mu_f - \mu_{k+1}, 0),

   where :math:`U` is the horizontal velocity, :math:`\mu_f` the face value
   (the mean of the two cells) and :math:`z_0` is floored at
   :math:`10^{-4}` m, as in ``DragForcing``. :math:`\psi_m` is used only with
   ``ABL.wall_het_model = mol``, and :math:`\kappa`, :math:`L` and the
   stability constants (``ABL.kappa``, ``ABL.monin_obukhov_length``,
   ``ABL.mo_beta_m``, ``ABL.mo_gamma_m``) are the ``ABL`` inputs the model
   already reads for its stability functions. With
   :input_param:`ABL.surface_stability_type` ``= heat_flux``, :math:`u_*` is
   that of the surface layer solved per drag cell for
   :input_param:`ABL.surface_temp_flux`, from the wind and potential
   temperature of the cell above (as in ``DragForcing``). The shear production
   of the drag cell keeps the model viscosity.

.. input_param:: KLAxell.terrain_face_heat_flux

   **type:** Boolean, optional, default = false (true with
   :input_param:`TerrainDrag.wall_treatment` ``= improved``)

   With ``ABL.wall_het_model = mol``, sizes the heat diffusivity of the drag
   cells so that the face above each one carries the surface heat flux given
   by the Obukhov length, as :input_param:`KLAxell.terrain_face_stress` does
   for the stress. ``DragTempForcing`` relaxes the drag cell toward the
   surface-layer temperature from the cell above it, which fixes the
   temperature difference across that face. With :math:`u_*` as above,

   .. math::

      \theta_* = \frac{\theta_k u_*^2}{\kappa g L}, \qquad
      q = -u_*\theta_*, \qquad
      \alpha_f = \frac{\rho q \Delta z}{\theta_k - \theta_{k+1}}, \qquad
      \alpha_k = \max(2\alpha_f - \alpha_{k+1}, \alpha_{lam}).

   With :input_param:`ABL.surface_stability_type` ``= heat_flux``, :math:`q` is
   the flux of the surface layer solved per drag cell: the input
   :input_param:`ABL.surface_temp_flux`, or, where the wind is too weak for it,
   the largest flux the surface layer at :math:`1.5\Delta z` can carry.

   The diffusivity is left unchanged where the temperature difference is below
   :math:`10^{-4}` K or runs against the flux. Near neutral (large
   :math:`|L|`) :math:`q` is small and the floor :math:`\alpha_{lam}` is
   reached. Without ``mol`` the option is turned off when it comes from
   :input_param:`TerrainDrag.wall_treatment`, and aborts when set on its own.
