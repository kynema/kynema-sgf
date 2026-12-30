.. _flather_boundary:

Flather open boundary condition
-------------------------------

The Flather boundary condition :cite:p:`flather:1976` is a radiation-type
open boundary for free-surface
flows. It allows surface gravity waves generated inside the domain to leave through
a lateral boundary while still driving the flow toward an externally specified
state. Compared to a simple extrapolation (Neumann) outflow, it avoids the spurious
reflection of long waves back into the domain, and compared to a pure Dirichlet
inflow, it does not over-constrain the interior solution. Comparisons of open
boundary conditions for regional tidal simulations have found this formulation to
be among the better performing choices :cite:p:`carter-merrifield:2007`.

Kynema-SGF uses the condition in a depth-integrated form, which makes it
well suited to the volume-of-fluid representation of the free surface described in
:ref:`multiphase`. All quantities used by the boundary condition are column
integrals taken along the vertical direction, so the boundary condition considers
the transport of the liquid phase rather than focusing on individual cells in isolation.
Though the Flather condition is formulated in two dimensions, it must be applied in the
three-dimensional domain of Kynema-SGF, which involves scaling the local velocity 
with depth-integrated quantities, enabling the preservation of the vertical velocity profile.
This is established practice for regional oceanic models, in which the
Flather condition is applied to the depth-integrated mode while the vertical
structure of the flow is treated separately :cite:p:`marchesiello:2001`.

Depth-integrated quantities
~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a given column of cells normal to a lateral boundary, the liquid height and the
depth-integrated normal velocity (a volumetric flux per unit width) are

.. math::

   h = \sum_k \alpha_k\, \Delta z, \qquad
   (uh) = \sum_k u_k\, \alpha_k\, \Delta z,

where :math:`\alpha_k` is the volume fraction of liquid and :math:`u_k` is the
boundary-normal velocity component in cell :math:`k`. Because the volume fraction
appears as a weight, cells that contain only gas make no contribution. These sums
are accumulated across all levels of the AMR hierarchy so that the resulting
profiles are independent of the grid decomposition and of the local refinement.

Two interior column integrals are accumulated separately: :math:`(uh)^{\rm int}_{\rm liq}`
over cells that are entirely liquid, and :math:`(uh)^{\rm int}_{\rm mix}` over
interfacial cells that contain both phases. The corresponding integral in the
boundary (ghost) cells, :math:`(uh)^{\rm ext}`, represents the externally
prescribed state, and :math:`h^{\rm ext}` is its liquid height.

Boundary formulation
~~~~~~~~~~~~~~~~~~~~

The target depth-integrated flux at the boundary is

.. math::

   (uh)^{\rm target} = (uh)^{\rm ext} \pm c \left( h^{\rm int} - h^{\rm ext} \right),
   \qquad c = \sqrt{g\, h^{\rm int}},

where :math:`c` is the shallow-water wave speed, :math:`g` is the magnitude of the
vertical component of :input_param:`incflo.gravity`, and the sign is negative on a
low-side boundary and positive on a high-side boundary. The difference in liquid
height between the interior and the boundary is what radiates the outgoing wave.

Rather than imposing a uniform velocity, the interior velocity profile is rescaled
so that its depth integral matches the target. Only fully liquid cells are
rescaled; interfacial cells are left unchanged, because scaling interfacial cells
have the undesirable consequence of accelerating the gas phase. The scaling factor 
applied to the interior profile is

.. math::

   f = \frac{(uh)^{\rm target} - (uh)^{\rm int}_{\rm mix}}
                 {(uh)^{\rm int}_{\rm liq}}.

The interior velocity is also clipped so that it never drives inflow at an
outflow boundary, which keeps the applied profile consistent with the column
integrals used to construct it.

Only the normal velocity is rescaled. Where the normal velocity follows the
interior profile and leaves the domain, the tangential velocities in the boundary
cells are also taken from the adjacent interior cells, without scaling. Together,
these act as an outflow condition for all components. 

The Flather boundary condition does not only act on outflow conditions; it also
modifies inflow velocities according to the target depth-integrated flux. This
helps reduce reflections at inflow boundaries. Because these values are prescribed
and not extrapolated from the interior, the mixture and liquid cells can be grouped together without
concern for stability problems. The scaling factor applied to the exterior profile is

.. math::

   f = \frac{(uh)^{\rm target}}{(uh)^{\rm ext}}.

Lateral variation at outflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The formulation above fixes the flux of every column, so an eddy that is not part of the
external data is blocked at an outflow boundary. When
:input_param:`Flather.lateral_variation_factor`, :math:`\alpha`, is above 0, the target flux
of each outflow column also includes the deviation of the interior from the external state,

.. math::

   (uh)^{\rm target} = (uh)^{\rm ext} \pm c \left( h^{\rm int} - h^{\rm ext} \right)
   + \alpha \left[ (uh)^{\rm int} - (uh)^{\rm ext} - h^{\rm int}\, \overline{U} \right],
   \qquad
   \overline{U} = \frac{\sum \left[ (uh)^{\rm int} - (uh)^{\rm ext} \right]}
                       {\sum h^{\rm int}},

where the sums are over the outflow columns of the boundary on the base level. Subtracting
the mean deviation :math:`\overline{U}` leaves the net flux through the outflow columns equal
to that of the Flather condition. The interior profile is shifted, rather than scaled or
clipped, to match the target. For :math:`\alpha = 1`, the boundary-normal velocity is

.. math::

   u_k = D(u^{\rm int}_k) - \overline{U}
   \pm \frac{c \left( h^{\rm int} - h^{\rm ext} \right)}{h^{\rm int}},

which is a Neumann outflow condition constrained to satisfy the Flather condition overall.
The function :math:`D` multiplies velocities that point into the domain by
:input_param:`Flather.return_flow_factor` and leaves the others unchanged. Without it, returning
flow can feed on itself and grow. The column integrals use the same damped velocity. Tangential
velocities are copied from the interior without damping. Inflow columns are not affected.

Limiting and edge cases
~~~~~~~~~~~~~~~~~~~~~~~

The scaling above is undefined or poorly conditioned in several situations, so the
implementation falls back to the externally prescribed profile or to a plain
outflow condition in the following cases.

* If the interior column contains no fully liquid cells, there is nothing to
  rescale, and the externally specified profile is used instead.
* If :math:`f` falls outside the range set by
  :input_param:`Flather.min_velocity_scale_factor` and
  :input_param:`Flather.max_velocity_scale_factor`, the externally specified
  profile is used instead. This limit is most relevant during startup, when the
  interior and exterior states can differ substantially and an unbounded scaling
  would produce rapid, nonphysical acceleration.
* If the depth-integrated boundary velocity is essentially zero, the scaling based
  on external quantities is undefined, and the interior profile is retained.
* If the boundary column contains no liquid, the computed wave speed and target
  flux are unreliable, and a standard extrapolation outflow is applied.

Finally, when the depth-integrated boundary flux indicates inflow, the externally
prescribed profile is used. Inflow is assessed from the column integral rather than
from individual cells, so a single cell does not switch the character of the
boundary.

Additional limits are considered when the external profile is being used,
which happens when inflow is indicated or when the interior scaling factor falls
outside the specified limits.In these cases, the external scaling factor :math:`f`
is limited by :input_param:`Flather.max_velocity_scale_factor` as its upper bound
to prevent rapid accelerations or large dramatic deviations from the external profile,
and by 0 as its lower bound to prevent the Flather condition from reversing the flow
direction dictated by the known exterior velocity.
