.. _source_terms:

Source terms
------------

Gravity Forcing
~~~~~~~~~~~~~~~~

The implementation of this source term allows the user to choose the full gravity term (:math:`\rho g`) or a perturbational form (:math:`(\rho - \rho_0) g`). By default, the full term is used, but the perturbational form can be turned on by adding ``ICNS.use_perturb_pressure = true`` to the input file.

The reference density (:math:`\rho_0`) is defined as ``1.0`` by default, can be defined as a constant through the input argument, ``incflo.density``, or can be defined as a spatially varying field within the flow setup (see physics/multiphase/Multiphase.cpp).

Using the perturbational form implies that the hydrostatic pressure is removed from the pressure variable, including its output. This means that the solution to the Poisson equation is actually the perturbational pressure, :math:`p'`, not :math:`p`. If the full pressure, :math:`p`, is desired for analysis or postprocessing purposes, the hydrostatic pressure can be added back to the pressure field via the input argument ``ICNS.reconstruct_true_pressure = true``. In order for this to operate in the code, the reference pressure field must be defined for the specific flow case being run. 

- An example of this is in physics/multiphase/Multiphase.cpp. To construct the reference pressure field, the reference gravity term must be integrated. This particular example assumes that the reference density only varies in z (or is constant), gravity acts only in z, and the hydrostatic pressure at the high z boundary is equal to 0. 

- In mathematical form, the derivation and calculation of the full pressure is as follows:

.. math:: \nabla p = \nabla p' + \rho_0 \boldsymbol{g}

- assume :math:`\boldsymbol{g} = g\hat{k}` and :math:`\frac{dp_0}{dz} = g\hat{k}`

.. math:: p = p' + \int_{z_{min}}^z \rho_0 g dz + p(z = z_{min}) 

- change reference frame to the top boundary, and assume :math:`p(z = z_{max}) = 0`
   
.. math:: p = p' - \int_z^{z_{max}} \rho_0 g dz + p(z = z_{max}) = p' - \int_z^{z_{max}} \rho_0 g dz

.. _mesoscale_forcing:

Mesoscale Forcing
~~~~~~~~~~~~~~~~~

To incorporate larger-scale atmospheric dynamics under real conditions,
Kynema-SGF offers two approaches. If mesoscale momentum and/or temperature
source terms are known exactly, e.g., from a numerical weather prediction (NWP)
model, then these may be directly applied. These mesoscale source terms would
come from the RHS of the mesoscale equations of motion and may also include the
effects of additional modeled physics such as radiation or moisture. This
mesoscale forcing approach is called the "tendencies" (or "mesoscale budget
components") approach. For more information, see `Draxl et al. (BLM 2021)
<https://doi.org/10.1007/s10546-020-00584-z>`_

If the mesoscale source terms are not known a priori, they may be derived on
the fly with a profile assimilation technique. This is an engineering approach
that applies a proportional controller to drive the instantaneous planar
averaged wind and/or temperature profiles towards known time--height data. This
approach can be used with NWP model output or observational data. For more
information, see `Allaerts et al. (BLM 2020)
<https://doi.org/10.1007/s10546-020-00538-5>`_

The application of these forcing approaches is detailed :ref:`here <inputs_meso_forcing>`.

.. _actuator_forcing:

Actuator Forcing
~~~~~~~~~~~~~~~~

Calculating actuator forces relies on sampling the velocity field at actuator points.
At the end of each fluid step, from *n* to *n+1*, the velocity at *n+1* is sampled at the
actuator points at *n+1*, and the actuator forces are computed from it; before the first
step, this is done at the initial time. Actuator-based models, i.e., actuator lines
and actuator disks, rely on internal implementations (e.g., Joukowsky disk, actuator-line wing)
or external turbine tools (OpenFAST, Kynema-FMB) that use these sampled velocities to calculate forces
and the motion of actuator points. At the beginning of the next step, models with prescribed
motion (wings, actuator sectors, drones) set the motion for the step and recompute their forces
with it, and external turbine tools advance the turbine to the end of the step.

The loads have three levels of time accuracy, set with
:input_param:`Actuator.load_accuracy`. All of them use the fluid velocity sampled at
:math:`t^n`:

- ``first``: the loads :math:`\mathbf{f}^n` use the prescribed motion of the actuator at
  :math:`t^n` as well, and the fluid and the structure get them as they are.
- ``mixed``: models with prescribed motion (wings, actuator sectors, drones) compute the
  loads with their motion at :math:`t^{n+1/2}`. The motion is then at the half step, but
  the fluid velocity is not, so the loads are of first-order accuracy in time, with an
  error from the fluid alone.
- ``second``: the loads of the step, :math:`\mathbf{f}^n` as for ``first``, and those of
  the step before, :math:`\mathbf{f}^{n-1}`, predict the loads at the end of the step by
  extrapolation, as in the Kynema-FMB fluid-structure interaction algorithm:

.. math::

   \mathbf{f}^{n+1} \approx \mathbf{f}^{n} + \frac{\Delta t^{n+1}}{\Delta t^{n}}
   \left( \mathbf{f}^{n} - \mathbf{f}^{n-1} \right).

With ``second``, Kynema-FMB advances the turbine structure with the predicted loads at its
nodes (in substeps, with loads interpolated linearly between :math:`\mathbf{f}^{n}` and
:math:`\mathbf{f}^{n+1}`), and the fluid gets the force at the half time step,
:math:`\mathbf{f}^{n+1/2} = (\mathbf{f}^{n} + \mathbf{f}^{n+1})/2`. Actuator sectors
extrapolate the loads of the blade sections in the blade frame, then spread them over the
sector swept in the step. In the first time step, and in the first step after a restart
from a checkpoint without the load history, the loads are not extrapolated.
Actuators coupled to another module (``CoupledLine``) receive their loads with the time
they belong to, and ``second`` extrapolates from that time to :math:`t^{n+1/2}`.
When the Godunov method is used, the motion of actuator points must be incorporated
into the application of actuator forces. This is because the Godunov method discretizes source terms
at the half time step (*n+1/2*). Therefore, the actuator force vectors are calculated using 
fluid velocities at *n*, and these actuator forces are applied at locations corresponding
to *n+1/2*.

