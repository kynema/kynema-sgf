.. _inputs_multiphase:

Section: MultiPhase
~~~~~~~~~~~~~~~~~~~~

This section is for the MultiPhase physics module, which is required for flows that solve air and water together using the volume-of-fluid method.

.. input_param:: MultiPhase.density_fluid1

   **type:** Real, optional, default = 10.

   Density of the liquid phase, i.e. the one that the vof variable refers to. Recommended value for water is near 1000.

.. input_param:: MultiPhase.density_fluid2

   **type:** Real, optional, default = 1.

   Density of the gas phase, i.e. the one that the vof variable does not refer to. Recommended value for air is near 1.

.. input_param:: MultiPhase.verbose

   **type:** Integer, optional, default = 0

   Verbosity of the ``MultiPhase`` physics output. Verbosity greater than 0 will output conservation statistics, recording the
   total water volume and air volume in the domain, the differences between these and the initial volumes, and the difference
   between the initial momentum and the current momentum. These quantities can be used to confirm conservation properties
   in periodic cases without source terms.

.. input_param:: MultiPhase.water_level

   **type:** Real, optional, default = 0.

   Reference water level of the simulated flow. This value is used by the ``MultiPhase`` physics module to create
   a reference density field, which enables the use of a perturbational gravity term through the ICNS source
   term ``GravityForcing``. This parameter is also used to adjust how the ``GeostrophicForcing`` and ``ABLForcing``
   source terms act in the presence of water. However, this parameter is not needed if the ``OceanWaves`` physics
   module is being used because; the ``water_level`` value is automatically populated in that case from the ``OceanWaves``
   setup parameters.

Notes
-----

Terrain-blanked cells
^^^^^^^^^^^^^^^^^^^^^

When the ``terrain_blank`` int field is present (i.e., when a physics module such as
:doc:`TerrainDrag <inputs_terraindrag>` or ``ChannelBuilder`` is active), the volume-of-fluid
post-solve step extrapolates the vof field into the cells that are inside the terrain body
(``terrain_blank = 1``). This keeps the interface within the solid from drifting away from the
surrounding flow, which would otherwise lead to spurious density gradients and forcing near the
terrain surface.

The extrapolation is performed after the vof solve and before the density is computed from vof:

- Blanked cells with at least two lateral neighbors (in x and y, including diagonals) that are
  not blanked take the average vof of those unblanked neighbors. Valid cells on the x or y domain
  boundary may be used as sources, but ghost cells outside the domain are excluded.
- Blanked cells without such neighbors take the average of the laterally neighboring blanked
  cells that have already been assigned a value. This is repeated in sweeps, so values propagate
  one layer deeper into the terrain per sweep until every reachable blanked cell has been
  assigned.
- Only lateral neighbors are used, so each horizontal plane of cells is filled independently of
  the planes above and below it.
- Blanked cells that are not reachable from any non-blanked cell keep their existing vof value.
- In a plane where every contributing value (after the clipping described below) is 0, or every
  one is 1, all blanked cells of the plane are set to that value directly, without sweeps. This
  gives the same result as the sweeps for every reachable cell, and it also sets blanked cells in
  that plane that are not reachable. Only the planes near the free surface, which have other
  contributing values, are swept.
- In a swept plane, a box (grid) that has no unblanked cells in that plane, and whose neighboring
  boxes have none either, is filled as a whole: once at least two cells of the ring of cells
  around the box have values, every blanked cell of the box takes their average. The fill then
  crosses such a box in a single sweep instead of one sweep per cell. Boxes that hold, or are
  next to, unblanked cells are swept cell by cell, so cells near the fluid get the same values
  as without this step; terrain farther from the fluid can get different values.
- The value an unblanked cell contributes is clipped using its unblanked neighbors directly above
  and below it. A cell beneath a cell with vof of at least 0.99 is treated as submerged and
  contributes 1; otherwise, a cell above a cell with vof below 0.01 is treated as above the free
  surface and contributes 0. Only cells at the free surface contribute their own vof, so small
  departures from 0 or 1 away from the free surface are not spread into the terrain.
- With mesh refinement, each level is filled using only its own cells that are not covered by a
  finer level. The levels are processed from the finest to the coarsest; before a level is
  filled, its blanked cells that are covered by the next finer level are set to the average of
  the finer-level vof.

This step is a no-op when no ``terrain_blank`` field exists, and it does not modify the vof values
of non-blanked cells.
