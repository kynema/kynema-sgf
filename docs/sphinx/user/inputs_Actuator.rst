.. _inputs_actuator:

Section: Actuator
~~~~~~~~~~~~~~~~~

This section controls  the actuator type models. This includes the actuator
disk and line models. The prefix is the label set in
``incflo.physics``. For example
``incflo.physics = FreeStream Actuator``
Actuator models are meant to simulate aerodynamic objects by using body forces
in the momentum equation.
There are capabilities to simulate fixed wings as actuator lines and wind
turbines as actuator disks and actuator line models.

The points of an actuator where the velocity is sampled must be inside the
domain. The run stops when one of them is beyond a boundary that is not
periodic; a point on a high boundary counts as outside.


.. input_param:: Actuator.labels

   **type:** String, mandatory

   This string is used as an identifier for the current actuator.


.. input_param:: Actuator.type

   **type:** String, mandatory

   This string identifies the type of actuator to use. The ones currently
   supported are: ``UniformCtDisk``, ``JoukowskyDisk``, ``TurbineFastLine``,
   ``TurbineFastDisk``, ``TurbineKynemaFMBLine``, ``TurbineKynemaFMBDisk``, ``FixedWingLine``,
   ``ActuatorSector``, ``Drone``, and ``CoupledLine``.

   The Kynema-FMB coupled actuator turbine types are documented in the
   dedicated reference page :doc:`inputs_Actuator_KynemaFMB`.


.. input_param:: Actuator.load_accuracy

   **type:** String, optional, default = model dependent

   Time accuracy of the actuator loads; see :ref:`the actuator forcing theory
   <actuator_forcing>`. The loads come from the fluid velocity sampled at
   :math:`t^n`.

   - ``first``: loads at :math:`t^n`, with the prescribed motion of the
     actuator also at :math:`t^n`. The fluid gets them as they are, and a
     Kynema-FMB turbine advances its structure with them.
   - ``mixed``: loads with the prescribed motion of the actuator at
     :math:`t^{n+1/2}`, given as they are. Only for actuators with
     prescribed motion (wings, ``ActuatorSector``, ``Drone``).
   - ``second``: loads as for ``first``, extrapolated with those of the step
     before. The fluid gets the force at :math:`t^{n+1/2}`, and a Kynema-FMB
     turbine advances its structure with the loads at :math:`t^{n+1}`.

   The default is ``mixed`` for ``ActuatorSector`` and ``Drone``, ``second``
   for every other type. Given here, it applies to every actuator;
   ``Actuator.[type].load_accuracy`` and ``Actuator.[label].load_accuracy``
   override it.

   The outputs of wings, disks, ``ActuatorSector`` and ``Drone`` do not depend
   on it: an output at time :math:`t` holds the fluid velocity sampled at
   :math:`t` and the loads computed from it, with the prescribed motion of the
   actuator at :math:`t`.

It is recommended to group common parameters across actuators using the ``Actuator.[type].[param]``. For example::

   Actuator.Turb1.type            = UniformCtDisk"
   Actuator.Turb1.epsilon         = 5.0 5.0 5.0"
   Actuator.Turb2.type            = UniformCtDisk"
   Actuator.Turb2.epsilon         = 5.0 5.0 5.0"

becomes::

   Actuator.UniformCtDisk.epsilon = 5.0 5.0 5.0"
   Actuator.Turb1.type            = UniformCtDisk"
   Actuator.Turb2.type            = UniformCtDisk"


FixedWingLine
"""""""""""""

Example for ``FixedWingLine``::

   incflo.physics = FreeStream Actuator
   Actuator.labels = F1
   Actuator.type = FixedWingLine
   Actuator.FixedWingLine.num_points = 21
   Actuator.FixedWingLine.epsilon = 3.0 3.0 3.0
   Actuator.FixedWingLine.epsilon_chord = 0.25 0.25 0.25
   Actuator.FixedWingLine.fllc = 0
   Actuator.FixedWingLine.pitch = 4.0
   Actuator.FixedWingLine.span_locs = 0.0 1.0
   Actuator.FixedWingLine.chord = 2.0 2.0
   Actuator.FixedWingLine.airfoil_table = DU21_A17.txt
   Actuator.FixedWingLine.airfoil_type = openfast
   Actuator.F1.start = 0.0 -4.0 0.0
   Actuator.F1.end = 0.0 4.0 0.0
   Actuator.F1.output_interval = 10
   ICNS.source_terms = ActuatorForcing

.. input_param:: Actuator.FixedWingLine.num_points

   **type:** int, mandatory

   This is the number of actuator points along the wing to be used in the
   simulation.

.. input_param:: Actuator.FixedWingLine.epsilon

   **type:** List of 1 or 3 real numbers, optional

   This is the value of epsilon in the chord, thickness and spanwise
   directions. A single value is used in all three directions. Either
   ``epsilon`` or ``epsilon_chord`` must be given; with ``fllc = 1`` both
   are required. The three values act along the x axis and the z axis, both
   turned by ``pitch`` about the span, and along the y axis: these are the
   chord, thickness and span directions of a wing whose span is along y. For
   a span in another direction the third value does not act along the span.

.. input_param:: Actuator.FixedWingLine.epsilon_chord

   **type:** List of 1 or 3 real numbers, optional

   This is the value of epsilon/chord. This value will be used to compute
   epsilon as a function of the chord at every actuator point. A value of
   epsilon / chord ~ 0.25 is recommended for an optimal representation of the
   blade aerodynamics. When this variable is specified, the code will choose
   the maximum value between ``epsilon_chord * chord`` and ``epsilon`` for
   every actuator point.

.. input_param:: Actuator.FixedWingLine.fllc

  **type:** Bool, optional, default = false

  This option will activate the filtered lifting line correction (fllc).
  The correction follows the implementation of `Martinez-Tossas and Meneveau (2019)
  <https://doi.org/10.1017/jfm.2018.994>`_ and `Blaylock et al (2022)
  <https://doi.org/10.2514/6.2022-1921>`_. The use of the fllc requires ``epsilon``
  and an optimal ``epsilon_chord`` as an input. The recommended value is 0.25
  in all directions for ``epsilon_chord`` and a value of ``epsilon`` in all directions
  that would be greater than at least 2.5 times the grid size ``dx``.
  The correction is computed from the lift at the actuator points, so these
  points have to resolve the optimal epsilon (``epsilon_chord * chord``). When
  the correction starts, a warning is printed if the optimal epsilon is smaller
  than the spacing of the actuator points somewhere along the line: use more
  actuator points or a larger ``epsilon_chord`` in that case. The chord must be
  larger than `0` at every actuator point. FLLC is off by default.
  Once the correction has started, its state is written into every
  checkpoint (directory ``actuator`` inside it), and a run that restarts
  from the checkpoint goes on from that state (see :ref:`alm_fllc`).

.. input_param:: Actuator.FixedWingLine.fllc_type

  **type:** String, optional, default = ``variable_chord``

  This option tells whether to use the original fllc formulation outlined in
  `Martinez-Tossas and Meneveau (2019) <https://doi.org/10.1017/jfm.2018.994>`_,
  which assumes a constant chord length across blade (specified as ``constant_chord``), or
  to use a new formulation outlined in `Martinez-Tossas et al. (2023)
  <https://www.nrel.gov/docs/fy24osti/85343.pdf>`_, which accounts for chord
  variations (specified as ``variable_chord``).

.. input_param:: Actuator.FixedWingLine.fllc_relaxation_factor

  **type:** Double, optional

  The relaxation factor to be applied to the updated velocity see:
  `Martinez-Tossas and Meneveau (2019) <https://doi.org/10.1017/jfm.2018.994>`_
  It must be larger than `0` and not larger than `1`.
  The default value is `0.1`.

.. input_param:: Actuator.FixedWingLine.fllc_start_time

  **type:** Double, optional

  The time in the simulation from when to start using the correction.
  The default value is `0`.

.. input_param:: Actuator.FixedWingLine.fllc_nonuniform

  **type:** Bool, optional, default = true

  The flag to specify if the actuator points used to compute the correction should be
  non-uniformly distributed. This helps in using less points for the fllc while
  still maintaining the accuracy of the fllc.

.. input_param:: Actuator.FixedWingLine.fllc_epsilon_dr_ratio

  **type:** Double, optional, default = 3

  The ratio of the optimal epsilon (``epsilon_chord`` times the chord) to the
  spacing of the non-uniform points that the fllc uses when
  ``fllc_nonuniform`` is true. It must be larger than `0`. Values from `1`
  to `3` are recommended.

.. input_param:: Actuator.FixedWingLine.pitch

   **type:** Real number, mandatory

   This is the pitch angle of the blade in degrees. All coordinates will be
   pitched by this angle. In the case of a fixed wing, this would be the angle
   of attack of the wing with respect to the inflow velocity. This argument is mandatory unless
   a pitch timetable is specified.

.. input_param:: Actuator.FixedWingLine.span_locs

   **type:** List of real numbers, mandatory

   These are non-dimensional span locations from 0 to 1. These locations are
   used to specify the chord values at every span location of the blade.

.. input_param:: Actuator.FixedWingLine.chord

   **type:** List of real numbers, mandatory

   These are the chord values at every span location. The length of this array
   needs to be the same length as ``span_locs``.

.. input_param:: Actuator.FixedWingLine.airfoil_table

   **type:** String, mandatory

   This is the name of the file that contains the lookup table for lift and drag
   coefficients.

.. input_param:: Actuator.FixedWingLine.airfoil_type

   **type:** String, mandatory

   This is the type of airfoil table lookup. The currently supported options are
   ``openfast`` and ``text``.

.. input_param:: Actuator.F1.start

   **type:** List of 3 real numbers, mandatory

   This is the starting point of the wing where the first actuator point will be.

.. input_param:: Actuator.F1.end

   **type:** List of 3 real numbers, mandatory

   This is the end point of the wing where the last actuator point will be.

.. input_param:: Actuator.F1.output_interval

   **type:** int, optional, default = 10

   Number of time steps between actuator outputs. The legacy input argument
   ``output_frequency`` is still accepted with a warning; use
   ``output_interval`` instead.

.. input_param:: Actuator.FixedWingLine.motion_type

   **type:** String, optional, default is ``none``

   The FixedWingLine actuator allows for motion,
   though other aspects of the actuator remain fixed (such as the orientation and
   the dimensions). The currently supported options are ``none`` (default), ``linear``,
   and ``sine``. Linear motion moves the actuator at a constant velocity in a straight
   line whereas sine motion oscillates the actuator according to a temporal sine signal.

.. input_param:: Actuator.FixedWingLine.velocity

   **type:** List of 3 real numbers, mandatory when motion_type = ``linear``

   This vector provides the prescribed constant velocity of the actuator motion.

.. input_param:: Actuator.FixedWingLine.sine_vector

   **type:** List of 3 real numbers, mandatory when motion_type = ``sine``

   This vector provides the actuator displacement from its initial, specified location as it
   moves according to the oscillatory sine signal. The range of motion of the actuator
   will be between (initial location + sine vector) and (initial location - sine vector).

.. input_param:: Actuator.FixedWingLine.sine_period

   **type:** Real number, mandatory when motion_type = ``linear``

   This value specifies the temporal period of the sine signal.

.. input_param:: Actuator.FixedWingLine.pitch_timetable

   **type:** String, optional

   File name of pitch timetable. This file must specify pitch angles
   at different times below a one-line header. When this argument is present,
   the ``pitch`` argument is no longer mandatory, and it will not be used.

.. input_param:: Actuator.FixedWingLine.disable_spanwise_gaussian

   **type:** Boolean, optional, default = false

   When this option is turned on, the actuator Gaussian is disabled in the spanwise Gaussian,
   making the force distribution uniform in that direction. This option enables quasi-2D simulations
   with a fixed wing. The code will print warning statements if the detected spanwise direction is
   not periodic.

.. input_param:: Actuator.FixedWingLine.normalize_spanwise

   **type:** Boolean, optional, default = true

   When the ``disable_spanwise_gaussian`` is true, the default behavior is to normalize the
   Gaussian and force quantities in the spanwise direction, preventing the number of actuator points
   or the actuator point spacing from affecting the results. When this option is false, the
   ordinary treatment of the Gaussian and force quantities in the spanwise direction is used instead.
   Setting this option to false can be useful for verification studies.

.. input_param:: Actuator.FixedWingLine.prescribed_uinf

   **type:** Real, optional, default = -1.0

   This input allows the freestream velocity sampled by the actuator routines to be overwritten with
   a user-prescribed value. This feature becomes active when the prescribed value is non-negative.

.. input_param:: Actuator.FixedWingLine.active_force_dirs

   **type:** List of 3 real numbers, optional, default = 1.0 1.0 1.0

   By default, the actuator force is computed and applied in every coordinate direction.
   This input allows actuator force coordinate directions to be deactivated by specifying a 0.0 in
   for the x, y, or z component of this vector.

Prescribed actuator motion
""""""""""""""""""""""""""

``ActuatorSector`` and ``Drone`` support constant or time-dependent rigid-body
motion. Timetable files are whitespace-delimited text files. The first line is
a header and each subsequent line begins with time in seconds. Times must be
strictly increasing. Values are linearly interpolated; velocity histories are
integrated with the corresponding piecewise-linear, trapezoidal rule.

Translation must be specified using no more than one of
``translation_velocity``, ``velocity_timetable``, and ``position_timetable``.
When a velocity source is used, ``center`` is the position at time zero.
``center`` must not be combined with ``position_timetable`` because the
position history supplies the complete position.

Similarly, orientation must be specified using no more than one of a constant
angular velocity, ``angular_velocity_timetable``, and
``orientation_timetable``. Angular velocities are expressed in the global
frame; this is currently the only supported angular-velocity frame.

For example, a position history has three coordinates in meters::

   Time X Y Z
   0.0  0.0 0.0 1.0
   1.0  0.0 0.0 2.0

The recommended orientation format is roll, pitch, and yaw in degrees::

   Time Roll Pitch Yaw
   0.0  0.0 0.0  0.0
   1.0  0.0 5.0 10.0

These angles define the body-to-global rotation
``Rz(yaw) Ry(pitch) Rx(roll)``. A quaternion history is also supported using
scalar-first ``W X Y Z`` unit quaternions. Input quaternions are normalized
before they are interpolated. Both orientation formats are interpolated with
quaternion spherical linear interpolation.

.. input_param:: Actuator.ActuatorSector.position_timetable

   **type:** String, optional

   File containing ``Time X Y Z``, where position is in meters in the global
   frame.

.. input_param:: Actuator.ActuatorSector.velocity_timetable

   **type:** String, optional

   File containing ``Time U V W``, where translational velocity is in m/s in
   the global frame. ``center`` is required and supplies the initial position.

.. input_param:: Actuator.ActuatorSector.orientation_timetable

   **type:** String, optional

   File containing either ``Time Roll Pitch Yaw`` in degrees or
   ``Time W X Y Z``, as selected by ``orientation_format``.

.. input_param:: Actuator.ActuatorSector.orientation_format

   **type:** String, optional, default = ``roll_pitch_yaw``

   Format of ``orientation_timetable``. Valid values are
   ``roll_pitch_yaw`` and ``quaternion``.

.. input_param:: Actuator.ActuatorSector.angular_velocity_timetable

   **type:** String, optional

   File containing ``Time OmegaX OmegaY OmegaZ``, where angular velocity is in
   rad/s in the global frame.

.. input_param:: Actuator.ActuatorSector.angular_velocity_frame

   **type:** String, optional, default = ``global``

   Coordinate frame for constant and tabulated body angular velocity. Only
   ``global`` is currently supported.

.. input_param:: Actuator.ActuatorSector.rotor_speed_timetable

   **type:** String, optional

   Rotor-speed history in rad/s. For ``ActuatorSector`` the file contains
   ``Time Omega`` and replaces ``omega``. For ``Drone`` it contains one
   angular-speed column per rotor and replaces ``rotor_omegas``. Rotor azimuth
   is obtained by integrating this history.

.. input_param:: Actuator.ActuatorSector.initial_azimuth_degrees

   **type:** Real number, optional, default = 0.0

   Initial blade azimuth in degrees. A Drone accepts either one value shared by
   every rotor or ``num_rotors`` values.

.. input_param:: Actuator.ActuatorSector.timetable_extrapolation

   **type:** String, optional, default = ``hold``

   Behavior outside a timetable's time range. ``hold`` holds the nearest
   endpoint value and prints a warning the first time each bound is crossed.
   ``error`` terminates the simulation instead.


ActuatorSector
""""""""""""""

The ``ActuatorSector`` model represents rotating blades by computing blade
loads with the blade kinematics at the midpoint of the time step and sweeping
those loads through the time step during Gaussian projection. The velocity for
the loads is sampled at the blade positions at the start of the time step. If the time step is small enough, the adaptive
swept quadrature uses one point per radial station and the model naturally
reduces to an actuator-line-like projection.

Example for ``ActuatorSector``::

   incflo.physics = FreeStream Actuator
   ICNS.source_terms = ActuatorForcing
   Actuator.labels = R1
   Actuator.type = ActuatorSector
   Actuator.ActuatorSector.rotor_diameter = 0.10
   Actuator.ActuatorSector.root_radius_fraction = 0.18
   Actuator.ActuatorSector.num_blades = 2
   Actuator.ActuatorSector.omega = 2500.0
   Actuator.ActuatorSector.center = 0.0 0.0 0.0
   Actuator.ActuatorSector.translation_velocity = 0.0 0.0 0.0
   Actuator.ActuatorSector.rotor_normal = 1.0 0.0 0.0
   Actuator.ActuatorSector.rotor_rotation_degrees_per_revolution = 0.0 2.0 0.0
   Actuator.ActuatorSector.epsilon_chord = 0.5
   Actuator.ActuatorSector.epsilon_dr = 1.5
   Actuator.ActuatorSector.epsilon_dl = 1.5
   Actuator.ActuatorSector.min_chord_dr = 2.0
   Actuator.ActuatorSector.span_locs = 0.0 1.0
   Actuator.ActuatorSector.chord = 0.01 0.006
   Actuator.ActuatorSector.twist = 12.0 4.0
   Actuator.ActuatorSector.airfoil_table = airfoil.txt
   Actuator.ActuatorSector.airfoil_type = openfast
   Actuator.ActuatorSector.gaussian_type = table
   Actuator.ActuatorSector.gaussian_table_error = 1.0e-4
   Actuator.ActuatorSector.output_interval = 1

.. input_param:: Actuator.ActuatorSector.rotor_diameter

   **type:** Real number, mandatory

   Rotor diameter in meters.

.. input_param:: Actuator.ActuatorSector.root_radius_fraction

   **type:** Real number, optional, default = 0.18

   Inboard cutoff radius divided by rotor radius. The generated radial grid
   covers ``root_radius_fraction * rotor_radius <= r <= rotor_radius``.

.. input_param:: Actuator.ActuatorSector.num_blades

   **type:** int, optional, default = 2

   Number of rotor blades.

.. input_param:: Actuator.ActuatorSector.omega

   **type:** Real number, mandatory

   Rotor angular speed in rad/s. Positive values follow the clockwise-positive
   blade convention used by the actuator-sector theory.

.. input_param:: Actuator.ActuatorSector.center

   **type:** List of 3 real numbers, optional, default = 0.0 0.0 0.0

   Initial rotor hub center in meters in the global frame.

.. input_param:: Actuator.ActuatorSector.translation_velocity

   **type:** List of 3 real numbers, optional, default = 0.0 0.0 0.0

   Prescribed drone/body translational velocity in m/s in the global frame.

.. input_param:: Actuator.ActuatorSector.rotor_normal

   **type:** List of 3 real numbers, optional, default = 1.0 0.0 0.0

   Initial rotor-axis normal direction in the fixed frame. The vector is
   normalized internally and must be nonzero. The default places the rotor disk
   in the fixed-frame y-z plane, with the rotor normal pointing along +x.

.. input_param:: Actuator.ActuatorSector.rotor_rotation_degrees_per_revolution

   **type:** List of 3 real numbers, optional, default = 0.0 0.0 0.0

   Prescribed rotor-frame/body rotation rate in fixed-frame XYZ degrees per
   blade revolution. This is converted to ``rotor_angular_velocity``
   internally using ``omega``. For example, the vector ``0.0 2.0 0.0``
   rotates the rotor normal about fixed-frame y by two degrees per blade
   revolution.

.. input_param:: Actuator.ActuatorSector.rotor_angular_velocity

   **type:** List of 3 real numbers, optional

   Rotor-frame/body angular velocity in rad/s in the global frame. If specified,
   this overrides ``rotor_rotation_degrees_per_revolution``.

.. input_param:: Actuator.ActuatorSector.epsilon

   **type:** Real number, optional

   Fixed Gaussian width in meters. At least one of ``epsilon`` or
   ``epsilon_chord`` must be specified. When ``epsilon`` is specified, the same
   constant width is used at every radial station. If both ``epsilon`` and
   ``epsilon_chord`` are specified, ``epsilon`` takes precedence and a warning
   is printed.

.. input_param:: Actuator.ActuatorSector.epsilon_chord

   **type:** Real number, optional

   Gaussian width divided by local chord. At least one of ``epsilon`` or
   ``epsilon_chord`` must be specified. When ``epsilon_chord`` is used, the
   local Gaussian width is ``max(epsilon_min, epsilon_chord * chord)``.

.. input_param:: Actuator.ActuatorSector.epsilon_min

   **type:** Real number, optional, default = 0.0

   Minimum Gaussian width in meters when using ``epsilon_chord``. This value is
   ignored when constant ``epsilon`` is specified.

.. input_param:: Actuator.ActuatorSector.epsilon_dr

   **type:** Real number, optional, default = 1.5

   Radial grid requirement. The radial grid is built automatically so that
   ``epsilon / dr >= epsilon_dr``. Users do not specify the number of radial
   stations directly; it is derived from the local smoothing width, chord, and
   rotor radius.

.. input_param:: Actuator.ActuatorSector.epsilon_dl

   **type:** Real number, optional, default = 1.5

   Swept arc length requirement. Swept quadrature is selected automatically so
   that ``epsilon / dl >= epsilon_dl`` over the rotor sweep in the current
   timestep. When the timestep is sufficiently small, each radial station uses
   one swept point and the projection reduces to an actuator-line-like limit.

   .. note::

      The actuator-sector model is intended to permit larger timesteps than a
      conventional actuator-line representation of a rotating blade. The swept
      forcing sector is set by the CFD timestep, ``delta_theta = omega * dt``,
      so increasing ``dt`` increases the azimuthal sector covered during each
      force update.

      In practice, the timestep is still limited by the CFD stability
      constraint. Users may often run sector-model cases with a larger CFL
      number than an actuator-line case, but the final timestep will depend on
      the mesh spacing, resolved and induced velocities, solver settings, and
      boundary conditions. If the CFD timestep becomes small, for example after
      grid refinement, the swept sector narrows and the model naturally
      approaches the actuator-line limit.

.. input_param:: Actuator.ActuatorSector.min_chord_dr

   **type:** Real number, optional, default = 2.0

   Additional radial grid requirement. The radial grid also satisfies
   ``chord / dr >= min_chord_dr``.

.. input_param:: Actuator.ActuatorSector.span_locs

   **type:** List of real numbers, optional, default = 0.0 1.0

   Non-dimensional radial locations for chord and twist interpolation.

.. input_param:: Actuator.ActuatorSector.chord

   **type:** List of real numbers, optional, default = 1.0 1.0

   Chord distribution in meters at ``span_locs``.

.. input_param:: Actuator.ActuatorSector.twist

   **type:** List of real numbers, optional, default = 0.0 0.0

   Twist distribution in degrees at ``span_locs``.

.. input_param:: Actuator.ActuatorSector.airfoil_table

   **type:** String, mandatory

   Airfoil lookup table. The same loader as ``FixedWingLine`` is used.

.. input_param:: Actuator.ActuatorSector.airfoil_type

   **type:** String, optional, default = ``openfast``

   Airfoil lookup table format. The currently supported options are the same as
   for ``FixedWingLine``.

.. input_param:: Actuator.ActuatorSector.support_radius_over_epsilon

   **type:** Real number, optional, default = 3.0

   Compact Gaussian support radius divided by the local Gaussian width. Force
   contributions are ignored outside this radius.

.. input_param:: Actuator.ActuatorSector.radial_quadrature

   **type:** String, optional, default = ``midpoint``

   Radial quadrature rule used to place blade-section force points. The current
   implementation supports ``midpoint``.

.. input_param:: Actuator.ActuatorSector.swept_quadrature

   **type:** String, optional, default = ``midpoint``

   Swept-sector quadrature rule used to distribute the blade-section force
   through the timestep. The current implementation supports ``midpoint``.

.. input_param:: Actuator.ActuatorSector.gaussian_type

   **type:** String, optional, default = ``direct``

   Gaussian evaluation mode. Valid options are ``direct`` and ``table``. The
   table mode interpolates the normalized ``exp(-r^2)`` kernel.

.. input_param:: Actuator.ActuatorSector.gaussian_table_error

   **type:** Real number, optional, default = ``1.0e-4``

   Maximum absolute interpolation error for the tabulated ``exp(-x)`` Gaussian
   kernel, where ``x = (r / epsilon)^2``. The code derives the number of table
   intervals from the linear interpolation error bound over
   ``0 <= x <= support_radius_over_epsilon^2``.

.. input_param:: Actuator.ActuatorSector.swirl_correction

   **type:** Boolean, optional, default = ``false``

   The velocity is sampled at the blade positions at the start of the time
   step, while the loads are evaluated with the blade at the middle of the
   step. When ``true``, the deviation of the sampled velocity from its average
   over the rotor (the induced swirl, which turns with the blades) is carried
   from the blade frame at the sample time to the blade frame at the middle of
   the step; the rotor average (the freestream) is left unchanged. This reduces
   the time-step error of the loads in axial and hover-like inflow. Also
   available for ``Drone`` rotors.

.. input_param:: Actuator.ActuatorSector.output_interval

   **type:** int, optional, default = 1

   Blade-load NetCDF output interval in timesteps. The legacy input argument
   ``output_frequency`` is still accepted with a warning; use
   ``output_interval`` instead. The output is written under
   ``post_processing/actuatorXXXXX/<label>.nc`` and includes the blade radial
   grid, section loads, integrated thrust and torque, local relative velocity
   components ``vel_rel_theta`` and ``vel_rel_normal``, angle of attack, and
   airfoil coefficients.


Drone
"""""

The ``Drone`` actuator is a rigid-body composite of ``ActuatorSector`` rotors.
All rotors share the drone position and orientation, while each rotor retains
its own signed speed, azimuth, hub location, and blade-mirroring choice. Rotor
aerodynamic and force-projection inputs use the ``Actuator.Drone`` namespace
and are passed directly to every child sector.

The drone center is the origin of its body frame. Arms lie in the body x-y
plane, and each rotor axis initially points along body +z. Viewed from body +z,
positive arm angles proceed from body +x toward body +y::

                         body +y
                            ^
                            |
                       R2   |   R1
                          \ | /
             body -x <-----+-----> body +x
                          / | \
                       R3   |   R4
                            |

                         body +z: out of page

The sketch shows a four-rotor X layout with ``arm_phase_degrees = 45``.
``R1`` is placed at the phase angle and subsequent rotors are placed at
increasing, uniformly spaced angles. A positive arm angle therefore denotes a
counterclockwise geometric placement in this view; it does not specify rotor
spin direction.

Example for a stationary X-layout quadcopter::

   incflo.physics = FreeStream Actuator
   ICNS.source_terms = ActuatorForcing
   Actuator.labels = Q1
   Actuator.Q1.type = Drone

   Actuator.Drone.num_rotors = 4
   Actuator.Drone.arm_length = 0.075
   Actuator.Drone.arm_phase_degrees = 45.0
   Actuator.Drone.rotor_omegas = 2500.0 -2500.0 2500.0 -2500.0
   Actuator.Drone.initial_azimuth_degrees = 0.0 90.0 180.0 270.0
   Actuator.Drone.mirror_blades = false true false true

   Actuator.Q1.center = 0.0 0.0 1.0
   Actuator.Q1.body_orientation_degrees = 0.0 0.0 0.0

   Actuator.Drone.rotor_diameter = 0.10
   Actuator.Drone.root_radius_fraction = 0.18
   Actuator.Drone.num_blades = 2
   Actuator.Drone.epsilon_chord = 0.5
   Actuator.Drone.epsilon_dr = 1.5
   Actuator.Drone.epsilon_dl = 1.5
   Actuator.Drone.min_chord_dr = 2.0
   Actuator.Drone.span_locs = 0.0 1.0
   Actuator.Drone.chord = 0.01 0.006
   Actuator.Drone.twist = 12.0 4.0
   Actuator.Drone.airfoil_table = airfoil.txt
   Actuator.Drone.airfoil_type = openfast

For unequal arm lengths, replace the scalar with one value per rotor::

   Actuator.Drone.arm_length = 0.075 0.080 0.075 0.080

For an irregular layout, provide one base angle per rotor. The phase can then
rotate the complete pattern without changing its relative geometry::

   Actuator.Drone.arm_angles_degrees = 0.0 90.0 190.0 295.0
   Actuator.Drone.arm_phase_degrees = 20.0

.. input_param:: Actuator.Drone.num_rotors

   **type:** int, mandatory

   Number of rotors. The value must be positive.

.. input_param:: Actuator.Drone.arm_length

   **type:** Real number or list of real numbers, mandatory

   Body-center to rotor-hub distance in meters. One value is applied to every
   rotor. Alternatively, provide exactly ``num_rotors`` positive values in
   rotor order.

.. input_param:: Actuator.Drone.arm_phase_degrees

   **type:** Real number, optional, default = 0.0

   Body-frame angle of the first rotor, measured in degrees from body +x toward
   body +y when the default uniform pattern is used. More generally, this
   value is added to every base angle in ``arm_angles_degrees``, rotating the
   complete arm pattern without changing the relative angles.

.. input_param:: Actuator.Drone.arm_angles_degrees

   **type:** List of real numbers, optional

   Base body-frame arm angles in degrees. The list must contain ``num_rotors``
   distinct angles. If omitted, the base pattern is uniformly spaced at
   ``0, 360 / num_rotors, ...``. ``arm_phase_degrees`` is added to every base
   angle.

.. input_param:: Actuator.Drone.center

   **type:** List of 3 real numbers, conditionally mandatory

   Initial body-center position in meters in the global frame. It is required
   unless ``position_timetable`` supplies the complete position history, and
   cannot be combined with that history.

.. input_param:: Actuator.Drone.body_orientation_degrees

   **type:** List of 3 real numbers, optional, default = 0.0 0.0 0.0

   Initial body-to-global roll, pitch, and yaw angles in degrees. The rotations
   are composed as ``Rz(yaw) Ry(pitch) Rx(roll)``. This input cannot be combined
   with ``orientation_timetable``.

.. input_param:: Actuator.Drone.translation_velocity

   **type:** List of 3 real numbers, optional, default = 0.0 0.0 0.0

   Constant body translational velocity in m/s in the global frame. This input
   is mutually exclusive with ``position_timetable`` and
   ``velocity_timetable``.

.. input_param:: Actuator.Drone.angular_velocity

   **type:** List of 3 real numbers, optional, default = 0.0 0.0 0.0

   Constant body angular velocity in rad/s in the global frame. This input
   is mutually exclusive with ``orientation_timetable`` and
   ``angular_velocity_timetable``.

.. input_param:: Actuator.Drone.rotor_omegas

   **type:** List of real numbers, conditionally mandatory

   Signed rotor angular speeds in rad/s, with exactly one value per rotor.
   Specify exactly one of ``rotor_omegas`` and ``rotor_speed_timetable``.
   Positive values follow the clockwise-positive blade convention used by
   ``ActuatorSector``.

.. input_param:: Actuator.Drone.initial_azimuth_degrees

   **type:** Real number or list of real numbers, optional, default = 0.0

   Initial blade azimuth in degrees. One value is applied to every rotor, or
   exactly ``num_rotors`` values may be supplied.

.. input_param:: Actuator.Drone.mirror_blades

   **type:** List of Boolean values, optional, default = ``false`` for every
   rotor

   One value per rotor. A mirrored rotor reverses the sign of its blade twist.
   This permits geometrically paired counter-rotating propellers without a
   separate rotation-direction input.

The Drone accepts the prescribed-motion parameters described above using
either the ``Actuator.Drone`` defaults or the individual
``Actuator.<label>`` namespace. In addition, the following
``ActuatorSector`` inputs are shared by all rotors:
``rotor_diameter``, ``root_radius_fraction``, ``num_blades``, ``epsilon``,
``epsilon_chord``, ``epsilon_min``, ``epsilon_dr``, ``epsilon_dl``,
``min_chord_dr``, ``span_locs``, ``chord``, ``twist``, ``airfoil_table``,
``airfoil_type``, quadrature options, Gaussian options, and
``output_interval``. See the ``ActuatorSector`` parameter descriptions for
their units and defaults.

At ``output_interval``, the Drone writes the standard actuator NetCDF file
``<label>.nc``. The ``force`` and ``moment`` variables contain the total
aerodynamic load acting on the vehicle in global-frame coordinates. These loads
are equal and opposite to the force applied to the fluid, and the moment is
taken about the instantaneous drone center. Within the Drone group, the
``R1``, ``R2``, and subsequent rotor subgroups contain the same blade-load
variables as a standalone ``ActuatorSector`` output. All Drone and rotor data
are therefore contained in the single ``<label>.nc`` file.


TurbineFastLine
"""""""""""""""

This actuator type requires an Kynema-SGF build with OpenFAST coupling
enabled. Kynema-SGF provides flow quantities at the actuator point
locations to OpenFAST and OpenFAST provides the actuator point
locations and forces at those points. This tight coupling happens at
every time step.

Each OpenFAST turbine needs an MPI rank of its own, because OpenFAST counts
the time steps of all the turbines of a process together. Use at least as
many ranks as there are actuators; the run stops at start-up otherwise.

Example for ``TurbineFastLine``::

   incflo.physics = FreeStream Actuator
   Actuator.labels = WTG01
   Actuator.type = TurbineFastLine
   Actuator.TurbineFastLine.rotor_diameter = 126.0
   Actuator.TurbineFastLine.hub_height = 90.0
   Actuator.TurbineFastLine.num_points_blade = 64
   Actuator.TurbineFastLine.num_points_tower = 12
   Actuator.TurbineFastLine.force_point_distribution_type = chord_clustered
   Actuator.TurbineFastLine.epsilon = 10.0 10.0 10.0
   Actuator.TurbineFastLine.epsilon_chord = 0.25 0.25 0.25
   Actuator.TurbineFastLine.fllc = 0
   Actuator.TurbineFastLine.epsilon_tower = 5.0 5.0 5.0
   Actuator.TurbineFastLine.openfast_start_time = 0.0
   Actuator.TurbineFastLine.openfast_stop_time = 1.0
   Actuator.TurbineFastLine.nacelle_drag_coeff = 0.0
   Actuator.TurbineFastLine.nacelle_area = 0.0
   Actuator.TurbineFastLine.output_interval = 10
   Actuator.TurbineFastLine.density = 1.225
   Actuator.WTG01.base_position = 5.0191 0. -89.56256
   Actuator.WTG01.openfast_input_file = "fast_inp/nrel5mw.fst"
   ICNS.source_terms = ActuatorForcing

.. input_param:: Actuator.TurbineFastLine.rotor_diameter

   **type:** Real number, required

   This is the rotor diameter of the turbine to be simulated. With
   ``base_position`` and ``hub_height`` it places the region of the mesh
   that receives the forces of the turbine: a box of 1.25 rotor radii around
   the turbine, enlarged by 4 times the largest epsilon. These three inputs
   must agree with the OpenFAST model. A warning is printed when the force
   of an actuator point reaches beyond this region, where it is lost.

.. input_param:: Actuator.TurbineFastLine.hub_height

   **type:** Real number, required

   This is the hub height of the turbine.

.. input_param:: Actuator.TurbineFastLine.num_points_blade

   **type:** int, required

   This is the number of actuator points (force points) along each blade.
   OpenFAST places them along the blade and returns the force at each of
   them. The velocity is sampled at the AeroDyn blade nodes, whose number
   comes from OpenFAST; the two numbers do not have to be equal (see
   :ref:`alm_fllc`).

.. input_param:: Actuator.TurbineFastLine.num_points_tower

   **type:** int, required

   This is the number of actuator points along the tower.

.. input_param:: Actuator.TurbineFastLine.force_point_distribution_type

   **type:** String, optional, default = ``uniform``

   Specifies the spacing distribution of actuator force points along a blade
   (this does not affect tower force point spacing distribution).  The
   options are ``uniform`` or ``chord_clustered``.  The ``uniform`` option
   creates uniformly spaced actuator force points from root to tip of length
   :math:`\delta = L_b / (N_a-1)`, where :math:`\delta` is the actuator element
   length, :math:`L_b` is the blade length, and :math:`N_a` is the number of
   blade actuator force points. (Note that the velocity sampling and force
   application points need not be the same.  Velocity sampling points are
   dictated by the AeroDyn blade input file.)  The ``chord_clustered`` option
   creates a local blade actuator force point spacing distribution that
   scales with the local blade chord.  In other words, where the blade chord
   is small, the actuator spacing will be small; where the chord is large,
   the actuator spacing will be large.  This option should be used with a
   chord-scaled epsilon (when ``Actuator.TurbineFastLine.epsilon_chord`` is
   specified.  Note that the blade actuator force point distribution is not
   calculated within kynema-sgf but rather inside of OpenFAST.  This setting
   simply sends a flag to OpenFAST during initialization as to what type
   of blade actuator force point spacing distribution to compute, pass back
   to kynema-sgf, and use. The ``chord_clustered`` option is especially
   useful when ``epsilon_chord`` is specified because the dimensional 
   :math:`\epsilon` becomes small in regions of small chord, such as near
   the blade tip.  To provide adequate overlap of force point projection,
   fine blade actuator force point spacing is required in these small
   chord and small :math:`\epsilon` regions.  With ``uniform`` spacing, the
   spacing requirement would be dictated by this need for fine spacing at the
   tip, so fine spacing would have to be used everywhere.  The
   ``chord_clustered`` options greatly reduces the number of actuator force
   points required when operating in this mode.

.. input_param:: Actuator.TurbineFastLine.epsilon

   **type:** List of 1 or 3 real numbers, optional

   This is the value of epsilon in the chord, thickness and spanwise
   directions of the blade points. A single value is used in all three
   directions. Either ``epsilon`` or ``epsilon_chord`` must be given; with
   ``fllc = 1`` both are required. The directions are the axes of the
   orientation that OpenFAST sends for each actuator point. Per direction,
   a blade point uses the largest of ``epsilon``, ``epsilon_chord`` times
   the chord and ``epsilon_min``, and a tower point the largest of
   ``epsilon``, ``epsilon_tower`` and ``epsilon_min``. With
   ``TurbineFastDisk`` the blade points are spread with a single width,
   normal to the rotor, taken from the thickness value (the second) of
   ``epsilon``, ``epsilon_chord`` and ``epsilon_min``.

.. input_param:: Actuator.TurbineFastLine.epsilon_chord

   Same as :input_param:`Actuator.FixedWingLine.epsilon_chord`.

.. input_param:: Actuator.TurbineFastLine.fllc

   Same as :input_param:`Actuator.FixedWingLine.fllc`.
   The correction uses scalar widths: the optimal epsilon is the second
   value of ``epsilon_chord`` times the chord, and the resolved epsilon is
   the largest of the first value of ``epsilon``, the first value of
   ``epsilon_min`` and the optimal epsilon (a fixed wing has no
   ``epsilon_min`` and uses the first value of the other two inputs). Give
   ``epsilon``, ``epsilon_chord`` and ``epsilon_min`` the same value in all
   three directions when the correction is on; the run prints a warning
   when they differ.
   Once the correction has started, its state is written into every
   checkpoint (directory ``actuator`` inside it), and a run that restarts
   from the checkpoint goes on from that state, unless the external solver
   starts the turbine anew (OpenFAST with ``openfast_sim_mode = init``,
   Kynema-FMB without ``kynema_fmb_restart_step``).

.. input_param:: Actuator.TurbineFastLine.fllc_relaxation_factor

   Same as :input_param:`Actuator.FixedWingLine.fllc_relaxation_factor`.

.. input_param:: Actuator.TurbineFastLine.fllc_type

   Same as :input_param:`Actuator.FixedWingLine.fllc_type`.

.. input_param:: Actuator.TurbineFastLine.fllc_start_time

   Same as :input_param:`Actuator.FixedWingLine.fllc_start_time`.

.. input_param:: Actuator.TurbineFastLine.fllc_nonuniform

   Same as :input_param:`Actuator.FixedWingLine.fllc_nonuniform`.

.. input_param:: Actuator.TurbineFastLine.fllc_epsilon_dr_ratio

   Same as :input_param:`Actuator.FixedWingLine.fllc_epsilon_dr_ratio`.

.. input_param:: Actuator.TurbineFastLine.epsilon_min

   **type:** List of 1 or 3 real numbers, optional, default = 0 0 0

   Lower bound of the epsilon of the blade points, the tower points and the
   nacelle point, per direction, in the order of ``epsilon``. With
   ``fllc = 1`` its first value is also the lower bound of the epsilon that
   the correction takes as resolved.

.. input_param:: Actuator.TurbineFastLine.epsilon_tower

   **type:** List of 1 or 3 real numbers, optional, default = 0 0 0

   Epsilon of the tower points, in the order of ``epsilon``. A tower point
   uses, per direction, the largest of ``epsilon_tower``, ``epsilon`` and
   ``epsilon_min``, so a value smaller than ``epsilon`` has no effect; a
   warning says so. The run stops if all three are 0 in some direction.

.. input_param:: Actuator.TurbineFastLine.num_blades

   **type:** int, optional, default = 3

   Number of blades given to OpenFAST when the turbine is initialized. The
   actuator then uses the number of blades that OpenFAST returns.

.. input_param:: Actuator.TurbineFastLine.openfast_sim_mode

   **type:** String, optional

   How OpenFAST starts: ``init``, ``restart`` or ``replay``. The default is
   ``restart`` when ``openfast_start_time`` is larger than 0, and ``init``
   otherwise. ``init`` and ``replay`` read ``openfast_input_file``.
   ``replay`` then advances OpenFAST to ``openfast_start_time`` with the
   velocities that an earlier run stored for this turbine in
   ``fast_velocity_data/<label>.nc``. ``restart`` reads the OpenFAST
   checkpoint ``openfast_restart_file``. An OpenFAST checkpoint
   ``<fst root>.<OpenFAST step>.chkp`` is written with every checkpoint of
   the flow solver, the final one included.

.. input_param:: Actuator.WTG01.openfast_restart_file

   **type:** String, required with ``openfast_sim_mode = restart``

   OpenFAST checkpoint file to restart from, without the extension
   ``.chkp``. ``openfast_input_file`` is not read in this mode.

.. input_param:: Actuator.TurbineFastLine.override_density_check

   **type:** Bool, optional, default = false

   The run stops when ``density`` differs from ``incflo.density`` or from
   ``ConstValue.density.value``, when either of them is given. With this
   input set to true, a warning is printed instead.

.. input_param:: Actuator.TurbineFastLine.openfast_start_time

   **type:** Real, required

   This is the time at which to start the openfast simulation.

.. input_param:: Actuator.TurbineFastLine.openfast_stop_time

   **type:** Real, required

   This is the time at which to stop the openfast run.

.. input_param:: Actuator.TurbineFastLine.nacelle_drag_coeff

   **type:** Real, optional

   This is the drag coefficient of the nacelle. If this and the area of the
   nacelle are specified, a value of epsilon for the nacelle is computed that
   would provide an optimal momentum thickness of the wake.
   This is also used to correct the sampled velocity at the location of the
   nacelle actuator point.

.. input_param:: Actuator.TurbineFastLine.nacelle_area

   **type:** Real, optional, default=0

   This is the frontal area of the nacelle which is used to compute the force.

.. input_param:: Actuator.TurbineFastLine.output_interval

   **type:** int, optional, default=10

   Number of time steps between actuator outputs. The legacy input argument
   ``output_frequency`` is still accepted with a warning; use
   ``output_interval`` instead.

.. input_param:: Actuator.TurbineFastLine.density

   **type:** Real, required

   This is the density of the fluid specified in openfast. This is used to
   non-dimensionalize the forces from openfast. It must be larger than `0`.

.. input_param:: Actuator.WTG01.openfast_input_file

   **type:** String, required

   This is the name of the openfast input file with all the turbine information.

TurbineKynemaLine
"""""""""""""""""

This actuator type requires an Kynema-SGF build with Kynema coupling
enabled. This is a similar coupling to OpenFAST, but Kynema
acts as the turbine solver in this instance. Some turbine quantities
that the OpenFAST interface needs from the Kynema-SGF input file
are instead found directly by the code within the Kynema input file,
whereas other quantities that OpenFAST has stored within its inputs
need to be directly supplied through the Kynema-SGF input file for Kynema,
especially for initialization.

Example for ``TurbineKynemaLine``::

   incflo.physics = FreeStream Actuator
   Actuator.labels = WTG01
   Actuator.type = TurbineKynemaLine
   ## Turbine discretization parameters
   Actuator.TurbineKynemaLine.num_struct_nodes_blade = 6
   Actuator.TurbineKynemaLine.num_struct_nodes_tower = 6
   Actuator.TurbineKynemaLine.num_points_blade = 64
   Actuator.TurbineKynemaLine.num_points_tower = 7
   ## Turbine setup
   Actuator.TurbineKynemaLine.rot_speed_rpm    = 12.1
   Actuator.TurbineKynemaLine.yaw_deg = 30
   Actuator.WTG01.kynema_input_file = NREL-15MW-aero.yaml
   Actuator.WTG01.base_position = 5.0191 0. -89.56256
   ## Turbine - flow coupling parameters
   Actuator.TurbineKynemaLine.epsilon = 10.0 10.0 10.0
   Actuator.TurbineKynemaLine.epsilon_chord = 0.25 0.25 0.25
   Actuator.TurbineKynemaLine.fllc = 0
   Actuator.TurbineKynemaLine.nacelle_drag_coeff = 0.0
   Actuator.TurbineKynemaLine.nacelle_area = 0.0
   Actuator.TurbineKynemaLine.density = 1.225
   ## Turbine controller parameters and initial state
   Actuator.TurbineKynemaLine.controller_shared_library_path = /path/to/libdiscon.so # or libdiscon.dylib
   Actuator.TurbineKynemaLine.generator_power_init = 5e6
   Actuator.TurbineKynemaLine.hub_wind_vector_init = 9.8726896031426 5.7 0.0
   Actuator.TurbineKynemaLine.generator_efficiency = 0.944
   ## Turbine solver numerical parameters
   Actuator.TurbineKynemaLine.dt = 0.01
   Kynema.abs_err_tol = 1e-6

   Actuator.TurbineKynemaLine.output_interval = 10

   ICNS.source_terms = ActuatorForcing

.. input_param:: Actuator.TurbineKynemaLine.num_struct_nodes_blade

   **type:** Int, required

   This is the number of structural nodes for Kynema to use when modeling each turbine blade.

.. input_param:: Actuator.TurbineKynemaLine.num_struct_nodes_tower

   **type:** Int, required

   This is the number of structural nodes for Kynema to use when modeling the turbine tower.

.. input_param:: Actuator.TurbineKynemaLine.num_points_blade

   **type:** Int, required

   This is the number of aerodynamic sections for Kynema to use when modeling each turbine blade.
   This will correspond to the number of force points and velocity points on each blade in Kynema-SGF.
   This must be the same number as provided in the Kynema input file.

.. input_param:: Actuator.TurbineKynemaLine.num_points_tower

   **type:** Int, required

   This is the number of aerodynamic sections for Kynema to use when modeling the tower. Setting this
   value to zero will disable aerodynamic representation of the tower and any forces from the tower.
   If nonzero, this must be the same number of points as provided in the Kynema input file under
   the tower outer shape.

.. input_param:: Actuator.TurbineKynemaLine.rot_speed_rpm

   **type:** Real, optional, default = 0

   This is the initial rotational speed of the turbine in RPM. This parameter can
   alternatively be set in radians per second using the input parameter
   :input_param:`Actuator.TurbineKynemaLine.rot_speed_radps`.

.. input_param:: Actuator.TurbineKynemaLine.rot_speed_radps

   **type:** Real, optional, default = 0

   This is the initial rotational speed of the turbine in radians per second.
   If this argument is present,
   :input_param:`Actuator.TurbineKynemaLine.rot_speed_rpm` will be ignored.

.. input_param:: Actuator.TurbineKynemaLine.yaw_deg

   **type:** Real, optional, default = 0

   This is the initial yaw angle of the turbine in degrees, counterclockwise
   from the -x direction. This parameter can alternatively be set in radians
   using the input parameter :input_param:`Actuator.TurbineKynemaLine.yaw_rad`.

.. input_param:: Actuator.TurbineKynemaLine.yaw_rad

   **type:** Real, optional, default = 0

   This is the initial yaw angle of the turbine in radians. If this argument is
   present, :input_param:`Actuator.TurbineKynemaLine.yaw_deg` will be ignored.

.. input_param:: Actuator.TurbineKynemaLine.kynema_input_file

   **type:** String, required

   This is the input file used to initialize the Kynema turbine model. It
   conforms to the WindIO format. A pre-processing tool is provided in the
   Kynema repository to change the number of aerodynamic sections per blade,
   if needed, as well as to address some format edge cases.

.. input_param:: Actuator.TurbineKynemaLine.controller_shared_library_path

   **type:** String, optional, default = empty

   This is the path to the controller shared library (typically ROSCO).
   If this parameter is not provided, no controller will be created in
   the turbine model, and the controller-related input parameters will not be used.

.. input_param:: Actuator.TurbineKynemaLine.generator_power_init

   **type:** Real, optional, default = 0

   Power of the generator at the start of the simulation.

.. input_param:: Actuator.TurbineKynemaLine.hub_wind_vector_init

   **type:** Vector<Real>, optional, default = 0 0 0

   This is the initial wind vector that the turbine hub is exposed to.
   It does not have to be the actual wind there at initialization; this
   number is converted to a wind speed that is used as the controller's
   initial guess.

.. input_param:: Actuator.TurbineKynemaLine.generator_efficiency

   **type:** Real, optional, default = 1

   This is the efficiency of the generator. If not populated,
   the efficiency is assumed to be 1, i.e., 100%.

.. input_param:: Actuator.TurbineKynemaLine.dt

   **type:** Real, optional, default = same as Kynema-SGF dt

   This is the time step size chosen for the Kynema turbine model. It must
   be a factor of the Kynema-SGF time step so that Kynema can take an integer
   number of sub-steps for each Kynema-SGF time step. If not populated, the Kynema time
   step size will be the same as the flow solver time step, and, due to the
   robustness of Kynema, this is typically fine.

.. input_param:: Actuator.TurbineKynemaLine.output_interval

   **type:** Int, optional, default = 10

   Number of time steps between Kynema-SGF actuator outputs. The legacy input
   argument ``output_frequency`` is still accepted with a warning; use
   ``output_interval`` instead.
   Note, this does not govern how often Kynema outputs turbine data. Kynema
   automatically outputs data every Kynema-SGF time step.

.. input_param:: Kynema.abs_err_tol

   **type:** Real, optional, default = 1e-5

   This turbine solver parameter is not turbine-specific; rather, it informs the
   solution parameters of Kynema overall. This, in particular, sets the absolute
   tolerance of the Kynema solver.

.. input_param:: Kynema.rel_err_tol

   **type:** Real, optional, default = 1e-4

   This parameter sets the relative tolerance of the Kynema solver.

.. input_param:: Kynema.max_nonlinear_iterations

   **type:** Int, optional, default = 12

   This parameter sets the maximum number of nonlinear iterations for the Kynema solver.

.. input_param:: Kynema.damping_factor

   **type:** Real, optional, default = 0

   This parameter sets the numerical damping (time-based) of the Kynema solver.
   Counterintuitively, full damping corresponds to 0 and no damping corresponds to 1.

CoupledLine
"""""""""""

Actuator points whose positions and forces come from another module of a coupled
simulation, such as a turbine solver run by the Kynema driver. The other module
computes the aerodynamic loads: Kynema-SGF sends it the fluid velocity and density at
the points, and applies the forces it sends back to the fluid. This type has no
aerodynamic model of its own, so the standalone executable cannot use it.

Example for ``CoupledLine``::

   incflo.physics = FreeStream Actuator
   Actuator.labels = T1
   Actuator.type = CoupledLine
   Actuator.CoupledLine.num_points = 60
   Actuator.CoupledLine.epsilon = 5.0
   Actuator.CoupledLine.density = 1.225
   Actuator.T1.bounding_box_lo = -100.0 -100.0 0.0
   Actuator.T1.bounding_box_hi = 100.0 100.0 200.0
   ICNS.source_terms = ActuatorForcing

.. input_param:: Actuator.CoupledLine.num_points

   **type:** Int, mandatory

   Number of actuator points. The other module must send this many positions and
   forces.

.. input_param:: Actuator.CoupledLine.epsilon

   **type:** List of 1 or 3 real numbers, mandatory

   Gaussian smearing factor. Three values act along the global x, y and z axes, also
   when the points move.

.. input_param:: Actuator.CoupledLine.density

   **type:** Real, mandatory

   Density that the forces are divided by, as the source term is a force per unit
   density.

.. input_param:: Actuator.CoupledLine.bounding_box_lo

   **type:** List of 3 real numbers, mandatory

   Low corner of the region where the actuator acts on the fluid. Patches outside of it
   receive no force, so it must extend at least 4 ``epsilon`` beyond every position that
   the points can reach. The run stops when a point is outside of it.

.. input_param:: Actuator.CoupledLine.bounding_box_hi

   **type:** List of 3 real numbers, mandatory

   High corner of that region.

.. input_param:: Actuator.CoupledLine.output_interval

   **type:** Int, optional, default = 10

   Number of time steps between outputs of the positions, velocities and forces in
   NetCDF format.

The modules exchange JSON messages with SI units in the global frame. Every message has
``version`` (1) and a list ``actuators`` with one entry per actuator, named by its
``label``; lists of points have the form ``[[x, y, z], ...]``.

- Kynema-SGF first sends a description: ``provider``, ``units``, ``frame``, ``step``,
  ``time``, ``time_step``, and for every actuator ``num_points``.
- It then sends for every actuator ``time``, ``positions``, ``velocities`` and
  ``densities``: the fluid at the points at that time, which is the end of the step
  just taken.
- It receives for every actuator ``position_time`` and ``positions``, and ``force_time``
  and ``forces``. For example::

     {"version": 1,
      "actuators": [
        {"label": "T1",
         "position_time": 0.5, "positions": [[0.0, 0.0, 90.0], [0.0, 0.0, 95.0]],
         "force_time": 0.5, "forces": [[120.0, 5.0, 0.0], [130.0, 6.0, 0.0]]}
      ]}

The forces are those of the fluid on the actuator, in newtons, at ``force_time``; the
fluid gets the opposite force. They must not be extrapolated in time before they are
sent: with ``load_accuracy = second`` (default) Kynema-SGF extrapolates them, from the
time they belong to, to the middle of the fluid step. With ``first`` it uses the latest
forces as they are. A coupled simulation may repeat a time step with the data received
since the last iteration. Forces at the end of the step then replace the extrapolation:
with ``second`` the fluid gets the mean of those at both ends of the step, and with
``first`` those at its end. The positions are linear in time between and beyond the last two
received, whatever the load accuracy is.

The first positions must arrive before the first time step. The forces may follow
later and are zero until then. Data sent again for the same time replace the earlier
ones. The run stops for data that go back in time or do not fit, and when the latest data
are more than one step older than the start of the step. Checkpoints hold the received
data, so a restarted run continues with them.


Active Wake Control with Joukowsky Disk
"""""""""""""""""""""""""""""""""""""""

There is preliminary support for exploring Active Wake Control (AWC) strategies with
the Joukowsky disk model. The current implementation follows `Cheung et. al (2024)
<https://doi.org/10.3390/en17040865>`_. The following input options allow for enabling AWC:

.. input_param:: Actuator.WTG01.awc_angular_frequency

   **type:** Real, optional, default=0

   Sets the temporal angular frequency for AWC (in radians)


.. input_param:: Actuator.WTG01.awc_amplitude

   **type:** Real, optional, default=0

   Sets the amplitude of the forcing term in AWC relative to the axial force


.. input_param:: Actuator.WTG01.awc_azimuthal_mode

   **type:** Int, optional, default=0

   Sets the azimuthal mode for the AWC (e.g. 0 denotes a pulse mode, 1 denotes a helical mode)


.. input_param:: Actuator.WTG01.awc_clocking_angle

   **type:** Real, optional, default=0

   Sets the clocking angle to adjust the orientation of the modes in the azimuthal direction (in radians)


ActuatorSourceTagging
"""""""""""""""""""""

It is possible to seed a passive scalar in the flow field at locations
where the actuator source term value is above a certain
threshold. This is useful for wake visualization and for dynamic
adaptation of the mesh to the wake location. This is activated by
adding ``ActuatorSourceTagging`` to ``incflo.physics``. It has the
following input options:

.. input_param:: ActuatorSourceTagging.actuator_source_threshold

   **type:** Real, optional, default=0.1

   Threshold value for the actuator source term above which the passive scalar will be set to 1.0.


Additional input parameters are
``transport.passive_scalar_laminar_schmidt`` and
``transport.passive_scalar_turbulent_schmidt`` to set the diffusion of
the passive scalar. This can be combined with the ``FieldRefinement``
criteria for mesh adaptation:

.. code-block:: console

   tagging.labels = tracer
   tagging.tracer.type = FieldRefinement
   tagging.tracer.field_name = passive_scalar
   tagging.tracer.field_error = 0.3 0.3 0.3 0.3

where the ``field_error`` is the value above which the cells should be
tagged for refinement. Here is an example using the
``uniform_ct_disk_dynamic_adaptation`` regression test:

.. image:: ./uniform_ct_disk_dynamic_adaptation.gif
   :width: 300pt

.. warning::

   This is an experimental feature and there is no guidance yet on the
   values that should be used for the passive scalar and tagging
   criteria.
