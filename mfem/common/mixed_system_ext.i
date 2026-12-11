//
// Copyright (c) 2020-2026, Princeton Plasma Physics Laboratory, All rights reserved.
//
//  Common SWIG directives for fem/mixed_system (serial and parallel).
//

// std::function callback overload cannot be called from Python
%ignore mfem::MixedSystemHybridization::ReconstructTotalFlux(
   const BlockVector &sol, const Vector &sol_r,
   total_flux_fun ut_fx, GridFunction &ut) const;

namespace mfem {

// keep FE spaces alive while the form/reduction/hybridization exists
%pythonappend MixedSystemForm::MixedSystemForm %{
    self._link = (fes_u, fes_p)
%}
%pythonappend MixedSystemHybridization::MixedSystemHybridization %{
    self._link = (fes_u, fes_p, fes_c)
%}

// The sub-forms are owned by C++, but PyMFEM keeps integrators added to a
// (Mixed)BilinearForm alive through its Python proxy. Cache the proxies on
// the owning object, so chained calls like
//    form.GetFluxMassForm().AddDomainIntegrator(...)
// do not free the integrators together with a temporary proxy.
%define MIXED_SYSTEM_CACHE_PROXY(CLS, METHOD)
%pythonappend CLS::METHOD %{
    if val is not None:
        if not hasattr(self, "_proxies"):
            self._proxies = {}
        old = self._proxies.get("METHOD")
        if old is not None and int(old.this) == int(val.this):
            val = old
        else:
            self._proxies["METHOD"] = val
%}
%enddef
MIXED_SYSTEM_CACHE_PROXY(MixedSystemForm, GetFluxMassForm)
MIXED_SYSTEM_CACHE_PROXY(MixedSystemForm, GetPotentialMassForm)
MIXED_SYSTEM_CACHE_PROXY(MixedSystemForm, GetFluxDivForm)
MIXED_SYSTEM_CACHE_PROXY(MixedSystemForm, GetFluxRHS)
MIXED_SYSTEM_CACHE_PROXY(MixedSystemForm, GetPotentialRHS)
MIXED_SYSTEM_CACHE_PROXY(MixedSystemForm, GetRHS)
MIXED_SYSTEM_CACHE_PROXY(MixedSystemForm, GetReduction)
MIXED_SYSTEM_CACHE_PROXY(MixedSystemForm, GetHybridization)
#ifdef MFEM_USE_MPI
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetFluxMassForm)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetPotentialMassForm)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetFluxDivForm)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetFluxRHS)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetPotentialRHS)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetParFluxMassForm)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetParPotentialMassForm)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetParFluxDivForm)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetParFluxRHS)
MIXED_SYSTEM_CACHE_PROXY(ParMixedSystemForm, GetParPotentialRHS)
#endif

// MixedSystemForm takes ownership of the constraint integrator
%pythonappend MixedSystemForm::EnableHybridization %{
    if constr_flux_integ is not None:
        constr_flux_integ.thisown = 0
    self._hyb_link = (constr_space, constr_flux_integ)
%}

// MixedSystemHybridization takes ownership of the constraint integrators
%pythonappend MixedSystemHybridization::SetConstraintIntegrators %{
    if c_flux_integ is not None:
        c_flux_integ.thisown = 0
    if c_pot_integ is not None:
        c_pot_integ.thisown = 0
%}
%pythonappend MixedSystemHybridization::AddBdrFluxConstraintIntegrator %{
    args[0].thisown = 0
    if not hasattr(self, "_bdr_markers"):
        self._bdr_markers = []
    self._bdr_markers.append(args[1:])
%}
%pythonappend MixedSystemHybridization::AddBdrPotConstraintIntegrator %{
    args[0].thisown = 0
    if not hasattr(self, "_bdr_markers"):
        self._bdr_markers = []
    self._bdr_markers.append(args[1:])
%}

// HDG integrators keep references to the coefficients
%pythonappend HDGConvectionCenteredIntegrator::HDGConvectionCenteredIntegrator %{
    self._coeff = u_
%}
%pythonappend HDGConvectionUpwindedIntegrator::HDGConvectionUpwindedIntegrator %{
    self._coeff = args
%}
%pythonappend HDGDiffusionIntegrator::HDGDiffusionIntegrator %{
    self._coeff = args
%}

// the estimator stores references to the integrator and grid functions
#ifdef MFEM_USE_MPI
%pythonappend HDGErrorEstimator::HDGErrorEstimator %{
    self._link = args
%}
#else
%pythonappend HDGErrorEstimator::HDGErrorEstimator %{
    self._link = (integ, solr, solp)
%}
#endif

}  // namespace mfem

// instantiate template methods for a given operator type
%define MIXED_SYSTEM_FORM_TEMPLATES(OsType)
%template(FormLinearSystem) mfem::MixedSystemForm::FormLinearSystem<OsType>;
%template(FormSystemMatrix) mfem::MixedSystemForm::FormSystemMatrix<OsType>;
%enddef
