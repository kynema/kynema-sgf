.. _inputs_ocean_waves:

Section: Ocean Waves
~~~~~~~~~~~~~~~~~~~~

This section is for setting up wave forcing and relaxation zones.

In multiphase simulations, the target velocity (``ow_velocity``) is the liquid velocity.
Calculating the target velocity in cells that are partially liquid (as well as the initial velocity) requires additional treatment to
be accurate, and the approach differs depending on the wave type.

For ``LinearWaves`` and ``StokesWaves``, the analytical solution is used for this. In cells near the free surface, the free-surface
elevation ``eta`` is known at each cell's horizontal position, so the wave kinematics are evaluated at
the midpoint of the liquid column under a locally
horizontal surface. This is the cell center for full cells and never lies above the free surface, so the
kinematics are not extrapolated above the surface.

For ``W2AWaves``, where there is no analytical solution, the velocities are first reconstructed at cell centers. In partially filled cells the wave velocity
is evaluated at the approximate vertical position of the liquid centroid, ``z_bottom + 0.5 * vof * dz``,
by interpolating between the cell-centered values of the current cell and the cell below. This centroid
never lies above the cell center, so the result is always an interpolation and reduces the overestimate of
evaluating wave kinematics at cell centers above the free surface. 

.. input_param:: OceanWaves.label

   **type:** String

   Name for Ocean Waves instance. As a placeholder, the label 'label' will be used in this documentation.

.. input_param:: OceanWaves.label.type

   **type:** String

   Type of wave to be used. Options include LinearWaves, StokesWaves, and W2AWaves. 
   Linear and stokes waves are monochromatic waves. W2AWaves uses the Waves2AMR library to read 
   and transform HOS-Ocean wave data into the Kynema-SGF domain, and this option requires the Waves2AMR 
   library (abbreviated W2A) to be enabled at compile time.

.. input_param:: OceanWaves.label.relax_zone_gen_length

   **type:** Real, optional, default = 4.0

   Length of region, in x-direction, over which the wave profile will be forced. 
   The region begins at the low x boundary and extends in the positive x direction, covering
   the entire width of the domain in the y direction and applying to all liquid at all depths
   (in z). Always on, even if argument is not specified.

.. input_param:: OceanWaves.label.numerical_beach_length

   **type:** Real, optional, default = 8.0

   Length of region, in x-direction, over which the waves will be forced to a flat interface. 
   The region begins at the high x boundary and extends in the negative x direction, covering
   the entire width of the domain in the y direction and applying to all liquid at all depths
   (in z). Always on, unless relax_zone_out_length is included in the input file.

.. input_param:: OceanWaves.label.numerical_beach_length_factor

   **type:** Real, optional, default = 1.0

   Length factor for numerical beach region. Following the formulation suggested by `Chen, Kelly, and Zang 
   (2019) <https://www.sciencedirect.com/science/article/pii/S0029801819303919>`_, this factor increases the 
   effective length of the numerical beach while keeping it as the same physical length. This approach stems
   from the observation that waves are typically fully absorbed in the first half of the numerical beach,
   leaving the second portion basically unused. Therefore, using a numerical beach length factor can
   reduce the size of the required domain while still achieving the same results. For example, if a numerical beach
   length of 2 wave lengths is needed, ``numerical_beach_length`` could be set to 1 wave length, and then
   ``numerical_beach_length_factor`` would be set to 2.

.. input_param:: OceanWaves.label.relax_zone_out_length

   **type:** Real, optional, default = 8.0

   Length of region, in x-direction, over which the wave profile will be forced. This input argument
   replaces, and thereby turns off, the numerical beach.
   The region begins at the high x boundary and extends in the negative x direction, covering
   the entire width of the domain in the y direction and applying to all liquid at all depths
   (in z). Only on when included in the input file.

.. input_param:: OceanWaves.label.zero_sea_level

   **type:** Real, optional, default = 0.0

   Default location (in z) of the liquid surface. Where the water would rest in the absence of waves.

.. input_param:: OceanWaves.label.water_depth

   **type:** Real, optional, default = 0.5

   The depth of the water in the simulation, used for calculating analytical wave profiles (linear 
   and stokes waves). Should be equal to the difference between the zero_sea_level and the low z boundary location.

.. input_param:: OceanWaves.label.timeramp_period

   **type:** Real, optional

   An initial ramp-up period for the wave forcing. Without specifying a period, the wave 
   forcing will begin at full strength.

.. input_param:: OceanWaves.label.initialize_wave_field

   **type:** Boolean, optional, default = false (true if relax_zone_out_length is specified)

   By default, the domain will be initialized with a flat interface; if this option
   is turned on, the wave profile will be initialized over the entire domain. If there is a specified
   relax_zone_out_length, this option is turned on by default. It can still be set to false, in which
   case the wave profile is initialized only within the generation and outlet zones, and the rest of
   the domain starts with a flat interface and no liquid velocity.

.. input_param:: OceanWaves.label.current

   **type:** Real, optional, default = 0.0

   Signed velocity in m/s of a uniform current in the x-direction. Compatible
   with LinearWaves and with W2AWaves using HOS-Ocean wave-only modes. StokesWaves
   and HOS-NWT W2AWaves do not support a nonzero current.

   For HOS-Ocean, use the same current as the precursor's uniform-current
   configuration (``i_curr = 1``, dimensional ``u_0``). The SWENSE header does
   not identify the precursor current; the user must verify this match.
   Spatially varying currents (``i_curr = 2``) are not supported.

The following input arguments are only valid for the LinearWaves and StokesWave wave types:

.. input_param:: OceanWaves.label.zero_mass_transport

   **type:** Boolean, optional, default = true

   For LinearWaves and StokesWaves. Wave kinematics for zero mean Eulerian current
   (Stokes' first approximation to the wave speed) carry a net mass transport in the
   direction of propagation, so wave generation adds water to the domain; in a numerical
   tank this water has to leave through the outlet or accumulate, which raises the mean
   water level ahead of the numerical beach and induces a return current that the target
   wave theory does not include. By default, a uniform return current is added that
   cancels the mass transport (no depth-averaged mass transport, Stokes' second
   approximation; Fenton 1990, equations 1, 2, 7, and 10), as in a closed physical wave flume.
   The current is applied to the fluid velocity and to the wave speed, so for a specified
   ``wave_period`` the wavelength is computed accordingly, and it is reported in the
   output; the numerical beach still relaxes to still water. Set to false to use the
   kinematics for zero mean Eulerian current instead. Comparisons with theory or
   experiments should use the same definition. Only applies to multiphase simulations;
   when waves are represented as moving terrain (single phase), it is always off.

.. input_param:: OceanWaves.label.wave_length

   **type:** Real, mandatory

   The wave length of the wave profile. This argument can be omitted for Stokes waves if
   the wave period is provided instead.

.. input_param:: OceanWaves.label.wave_height

   **type:** Real, mandatory

   The amplitude of the wave profile

.. input_param:: OceanWaves.label.wave_phase_offset_radians

   **type** Real, optional, default = 0.

   This specifies a phase offset to the target wave profile.
   It is in terms of phase (radians) relative to the wave, not
   in terms of time. Note that this argument should be retained
   when restarting a simulation so that the phase of the wave forcing
   is consistent with the preceding simulation.

.. input_param:: OceanWaves.label.wave_phase_offset_degrees

   **type** Real, optional, default = 0.

   This specifies a phase offset to the target wave profile
   in terms of degrees. If the offset is specified in both radians
   and degrees, the code will abort; only one of these arguments
   can be used at a time.

The following input arguments are only valid for the StokesWave wave type:

.. input_param:: OceanWaves.label.order

   **type:** Integer, mandatory

   The order of the Stokes wave formula being used. All Stokes wave theory (wave profile and
   dispersion relation) is applied from `Fenton (1985)
   <https://ascelibrary.org/doi/10.1061/%28ASCE%290733-950X%281985%29111%3A2%28216%29>`_.
   The minimum order is 2, and the maximum order is 5.

.. input_param:: OceanWaves.label.wave_period

   **type:** Real, optional

   If the wave period is provided and the wave length is not, the wave length will be solved
   iteratively using the wave height, the wave period, and the Stokes waves dispersion relation.
   If the wave length is not provided, this argument becomes mandatory.

.. input_param:: OceanWaves.label.stokes_wavelength_order

   **type:** Real, optional

   Specifies the order of the dispersion relation used to calculate the wave length. By default,
   this is equal to the ``order`` of the waves. Practically, the minimum value is 1, and the
   maximum is 5. With ``zero_mass_transport``, the return current in the dispersion relation
   always has the ``order`` of the waves, as the current applied in the simulation.

.. input_param:: OceanWaves.label.stokes_wavelength_tolerance

   **type:** Real, optional, default = 1e-10

   Convergence tolerance of the iterative process to calculate the wave length, applied to the
   residual of the dispersion relation in angular frequency (rad/s).

.. input_param:: OceanWaves.label.stokes_wavelength_iter_max

   **type:** Integer, optional, default = 40

   Maximum number of iterations during the process to calculate the wave length.

The following input arguments are only valid for the W2AWaves wave type:

.. input_param:: OceanWaves.label.HOS_modes_filename

   **type:** String, mandatory

   The name of the modes file, output by HOS-Ocean or HOS-NWT, in the SWENSE format.

   Only the I/O rank opens and parses the fixed-width ASCII file. Metadata
   and compact coefficients are broadcast to all ranks, including ranks not
   currently intersecting wave zones, so regridding does not require a changing
   reader communicator. Requests for the already-distributed timestep reuse
   the coefficients without parsing or broadcasting them again.
   EOF resets the reference-data offset consistently on all ranks; malformed
   headers, retained coefficients, partial records and I/O failures are fatal
   rather than treated as EOF. Files must not change while the simulation runs.
   Field averaging and ghost exchanges are unchanged.

.. input_param:: OceanWaves.label.HOS_simulation_is_ocean

   **type:** Boolean, optional, default = true

   Specify whether the modes file is from HOS-Ocean or HOS-NWT. If this is specified incorrectly,
   the code will abort by detecting mismatched parameters in the modes file.

.. input_param:: OceanWaves.label.HOS_init_timestep

   **type:** Integer, optional, default = 0

   The time step in the modes file for the Kynema-SGF simulation to start at.

.. input_param:: OceanWaves.label.interpolation

   **type:** String, optional, default = "cubic"

   Spatial interpolation for both HOS-Ocean and HOS-NWT, during initialization
   and subsequent updates. ``cubic`` uses four-point Lagrange interpolation in
   each horizontal direction (bicubic for 3D sources) and cubic interpolation
   across four adjacent, nonuniform velocity heights. It interpolates values
   reconstructed from Fourier modes; it does not evaluate Fourier series at
   solver coordinates. ``linear`` preserves legacy bilinear horizontal and
   linear vertical interpolation. Invalid choices are fatal.

   Periodic horizontal stencils wrap. Nonperiodic coordinates clamp to the
   actual source sample extent, with one-sided stencils at boundaries; this
   differs from legacy linear endpoint handling. Fewer than four available
   samples reduce polynomial degree. Vertical stencils are one-sided near
   endpoints; extrapolation outside the available heights remains linear,
   retaining the existing above-top velocity zeroing rule. These polynomials
   are not monotonicity-limited and can overshoot.

.. input_param:: OceanWaves.label.time_interpolation

   **type:** String, optional, default = "cubic"

   Temporal interpolation between consecutive records of the modes file, for
   both HOS-Ocean and HOS-NWT. ``cubic`` uses cubic Hermite interpolation:
   the values at the two bracketing records are combined with their time
   derivatives, which are reconstructed from the time-derivative modes written
   by HOS (no additional records are needed). ``linear`` preserves legacy
   linear interpolation. Invalid choices are fatal.

   ``cubic`` adds two fields, ``w2a_dlevelset_dt`` (1 component) and
   ``w2a_dvelocity_dt`` (3 components), each with two states, so the wave
   interpolation storage grows by 8 components per cell on every level. It also
   roughly doubles the reconstruction cost at each modes-file read, which is
   typically negligible relative to the flow solve.

.. input_param:: OceanWaves.label.fft_max_padding_level

   **type:** Integer, optional, default = -1

   For both HOS-Ocean and HOS-NWT, choose a virtually zero-padded reconstruction grid for
   elevation and velocity so horizontal spacing is no larger than the finest
   configured AMR cell spacing. Each direction is doubled independently as
   needed. ``-1`` allows uncapped padding, ``0`` disables padding (legacy
   behavior), and a positive integer ``p`` caps expansion at ``2**p`` per
   direction. A cap can leave reconstruction coarser than the target mesh.
   Padding preserves the retained Fourier modes; it adds no shorter waves.
   NWT grids include both endpoints: doubling intervals changes ``n`` samples
   to ``2*(n-1)+1``. A single transverse row is never expanded. Original
   cosine/sine endpoint normalization and wavemaker terms are preserved.

   Both source types stream velocity heights: each rank retains three
   local horizontal velocity arrays plus local interpolation
   stencils, rather than full horizontal planes at every height. Stencils
   require 12 values per local grown-box horizontal cell for cubic (four heights
   times three components), or 24 for linear, summed across boxes
   and AMR levels (including vertically stacked boxes). Velocity scratch
   memory is independent of the number of interpolation heights.
   Initialization is deferred until local mesh boxes exist; processing levels
   separately can repeat FFTs. Original compact spectral arrays remain on
   each rank. Local elevation and velocity use the reconstruction method
   selected below; no distributed FFT is used. Cubic support can require more
   nodes and heights than linear despite smaller stencil storage.

.. input_param:: OceanWaves.label.fft_reconstruction

   **type:** String, optional, default = "auto"

   Reconstruction method for both HOS-Ocean and HOS-NWT: ``full`` uses a full horizontal
   inverse FFT then gathers needed nodes; ``pruned`` uses separable FFTs of
   occupied frequency rows and required output columns (or the transposed
   order). Both evaluate exactly the same padded-grid nodes before the existing
   interpolation, with possible floating-point roundoff differences.

   NWT uses even/odd reflection of the cosine/sine basis before the shared
   FFT backend. Its internal periodic extension has ``2*(n-1)`` nodes per
   nontrivial axis, so full workspace can exceed that of a native DCT/DST.
   The additional wavemaker modes retain their nonperiodic x dependence,
   evaluated only at requested grid x nodes, with full 1D cosine/sine FFTs
   in y. ``pruned`` applies to ordinary modes, not these additional 1D FFTs.
   Automatic timing compares the reflected full/pruned methods, not legacy
   real-to-real transforms.

   ``auto`` chooses independently on each rank. It rejects methods exceeding
   the scratch budget, uses an operation estimate to exclude candidates costing
   more than four times the cheapest feasible candidate, then warms and times
   two executions of each remaining method. A later candidate must improve
   timing by at least 10% to replace the current best. FFT plans and selection
   are reused until the local node footprint or accounted local storage changes.
   NWT elevation reserves the velocity reconstruction's larger scratch
   requirement too, so both can reuse the same plan on an unchanged footprint.
   Initial per-level setup and regridding can therefore trigger recalibration.
   Selection diagnostics report method, footprint, scratch estimate and timing.
   ``pruned`` also times the two transform orders, so it is not deterministic.

   ``pruned_deterministic`` chooses the feasible pruned order with the lowest
   operation estimate, without timing; ties choose x first. It requires
   ``fftw_planner_flag = estimate`` and fails for other planner flags. It uses
   the same scratch budget and plan reuse rules as the other methods. For fixed
   inputs, decomposition, executable and environment, its choice is repeatable;
   this does not guarantee bitwise reproducibility of the full simulation or
   across architectures. The deterministic choice may not be the fastest.

.. input_param:: OceanWaves.label.fft_scratch_memory_mb

   **type:** Real, optional, default = 512.

   Positive per-rank accounted reconstruction scratch budget in MiB
   (1 MiB = 1048576 bytes). Applies to forced methods as well as ``auto``.
   Counts compact working spectra, local depth coefficients, FFT work arrays,
   returned host samples, three local device velocity arrays, device index maps
   and velocity stencils. For NWT it also counts reflected compact coefficients,
   depth arrays, returned velocity components and wavemaker FFT buffers.
   Source HOS mode arrays, destination solver fields,
   allocator overhead and FFTW's opaque plan storage are excluded. This is not
   a hard cap on total process memory. Failure to fit any permitted method is
   fatal; increase the budget, reduce padding or reduce the local footprint.

.. input_param:: OceanWaves.label.HOS_init_time

   **type:** Integer, optional, default = 0

   The physical time in the modes file for the Kynema-SGF simulation to start at.
   This argument is only active if HOS_init_timestep is omitted. Kynema-SGF will pick the
   time step in the modes closest to the specified time.

.. input_param:: OceanWaves.label.HOS_domain_offset_x

   **type:** Real, optional, default = 0.

   A physical space offset for mapping between the HOS domain and the Kynema-SGF domain.
   The coordinates of the HOS domain always start at (x,y) = (0,0), but often the setup
   of an Kynema-SGF domain is not constrained in this way, and also the Kynema-SGF domain
   may only represent a portion of the HOS domain. This parameter, :math:`x_textrm{off}`, 
   contributes to the mapping such that :math:`x_\textrm{Kynema-SGF} = x_\textrm{HOS} + x_\textrm{off}`.

.. input_param:: OceanWaves.label.HOS_domain_offset_y

   **type:** Real, optional, default = 0.

   A physical space offset for mapping between the HOS domain and the Kynema-SGF domain.
   This parameter, :math:`y_textrm{off}`, contributes to the mapping such that
   :math:`y_\textrm{Kynema-SGF} = y_\textrm{HOS} + y_\textrm{off}`.

.. input_param:: OceanWaves.label.fftw_planner_flag

   **type:** String, optional, default = estimate

   When setting up a plan for the inverse Fourier transform within the Waves2AMR library,
   the FFTW algorithm can use different techniques to choose among available methods. Some of these
   are faster than others, and the optimal choice can also depend on the architecture. The
   default, "estimate", which corresponds to FFTW_ESTIMATE, is deterministic. The other
   options are "exhaustive", "patient", and "measure". Variations from nondeterministic
   approaches are tiny, on the order of machine precision. ``estimate`` alone does
   not make the timing-based ``auto`` or ``pruned`` reconstruction selection
   deterministic.

.. input_param:: OceanWaves.label.number_interp_points_in_z

   **type:** Integer, mandatory

   When Waves2AMR converts mode data to spatial data, the z locations to perform the transformation
   must be chosen. Kynema-SGF does this by creating a geometric series from the water surface
   to the lower z boundary, starting with a small spacing between points near the surface and 
   then expanding downward. This argument is the total number of z locations where wave modes will be
   transformed to inform the wave velocity field. After the transformation step, the data is then interpolated
   to the Kynema-SGF mesh. More points means better resolution over the whole depth, but more points
   also means more work for the solver.

.. input_param:: OceanWaves.label.interp_spacing_at_surface

   **type:** Real, mandatory

   The physical spacing between interpolation points at the water surface.
   This is the most influential parameter for the geometric series that dictates the location of the points in z.
   This should be set to near the mesh spacing in z around the water surface.

.. input_param:: OceanWaves.label.number_interp_above_surface

   **type:** Integer, optional, default = 1

   The number of points placed above the mean water surface for the velocity transformation process. The spacing
   between the points above the surface is equal to the ``interp_spacing_at_surface``. When setting this value, the wave height
   should be considered so that velocity can be accurately computed for portions of the waves above the mean surface.
