#include "src/turbulence/LaminarModel.H"
#include "src/turbulence/TurbModelDefs.H"
#include "src/core/field_ops.H"

namespace kynema_sgf {
namespace turbulence {

namespace {

// For laminar models we just copy the dynamic viscosity and thermal diffusivity
// into the effective/turbulent viscosity fields to satisfy the API. However, we
// use template specializations on the transport models to bypass an extra field
// creation/copy overhead when the properties are constant. The functions below
// perform a direct update using setVal for constant properties, but a copy from
// laminar field to effective field for non-constant transport properties.

template <typename Transport>
void laminar_visc_update(
    Field& evisc, Laminar<Transport>& /*unused*/, const Transport& transport)
    requires Transport::constant_properties
{
    evisc.setVal(transport.viscosity());
}

template <typename Transport>
void laminar_visc_update(
    Field& evisc, Laminar<Transport>& lam, const Transport& /*unused*/)
    requires(!Transport::constant_properties)
{
    auto mu = lam.mu();
    field_ops::copy(evisc, *mu, 0, 0, evisc.num_comp(), evisc.num_grow());
    amrex::Gpu::streamSynchronize();
}

template <typename Transport>
void laminar_alpha_update(
    Field& evisc, Laminar<Transport>& /*unused*/, const Transport& transport)
    requires Transport::constant_properties
{
    evisc.setVal(transport.thermal_diffusivity());
}

template <typename Transport>
void laminar_alpha_update(
    Field& evisc, Laminar<Transport>& lam, const Transport& /*unused*/)
    requires(!Transport::constant_properties)
{
    auto alpha = lam.alpha();
    field_ops::copy(evisc, *alpha, 0, 0, evisc.num_comp(), evisc.num_grow());
    amrex::Gpu::streamSynchronize();
}

template <typename Transport>
void laminar_scal_diff_update(
    Field& evisc,
    Laminar<Transport>& /*unused*/,
    const Transport& transport,
    const std::string& name)
    requires Transport::constant_properties
{
    evisc.setVal(transport.viscosity() / transport.laminar_schmidt(name));
}

template <typename Transport>
void laminar_scal_diff_update(
    Field& evisc,
    Laminar<Transport>& lam,
    const Transport& /*unused*/,
    const std::string& name)
    requires(!Transport::constant_properties)
{
    auto diff = lam.scalar_diffusivity(name);
    field_ops::copy(evisc, *diff, 0, 0, evisc.num_comp(), evisc.num_grow());
    amrex::Gpu::streamSynchronize();
}

} // namespace

template <typename Transport>
void Laminar<Transport>::update_turbulent_viscosity(
    const FieldState /* fstate */, const DiffusionType /*unused*/)
{
    // Empty function as there is no turbulent field
}

template <typename Transport>
void Laminar<Transport>::update_mueff(Field& mueff)
{
    laminar_visc_update(mueff, *this, this->m_transport);
}

template <typename Transport>
void Laminar<Transport>::update_alphaeff(
    Field& alphaeff, const FieldState /*fstate*/)
{
    laminar_alpha_update(alphaeff, *this, this->m_transport);
}

template <typename Transport>
void Laminar<Transport>::update_scalar_diff(
    Field& deff, const std::string& name)
{
    laminar_scal_diff_update(deff, *this, this->m_transport, name);
}

template <typename Transport>
TurbulenceModel::CoeffsDictType Laminar<Transport>::model_coeffs() const
{
    return TurbulenceModel::CoeffsDictType{};
}

} // namespace turbulence

INSTANTIATE_TURBULENCE_MODEL(Laminar);

} // namespace kynema_sgf
