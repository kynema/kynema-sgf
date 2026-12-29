#ifndef INCFLO_H
#define INCFLO_H

#include <AMReX_AmrCore.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParmParse.H>
#include <AMReX_iMultiFab.H>
#include <hydro_NodalProjector.H>

#include "src/incflo_enums.H"
#include "src/CFDSim.H"
#include "src/core/SimTime.H"
#include "src/core/FieldRepo.H"
#include "src/overset/OversetOps.H"

#include "src/boundary_conditions/field_boundary_fill/ReadERFFunction.H"
class MultiBlockContainer;
namespace kynema_sgf {
namespace pde {
class PDEBase;
}
class RefinementCriteria;
class RefineCriteriaManager;
} // namespace kynema_sgf

/*
 *  Kynema-SGF driver code
 *
 *  Code that implements initialization and time-stepping logic.
 *
 *  This module documents the high-level driver code that is manages the
 *  initialization and execution of the time-integration algorithm when invoked
 *  from the executable. Currently there are two phases during Kynema-SGF
 * execution:
 *
 *
 *
 *  - **Initialization** incflo::ReadParameters "Read input parameters",
 *  incflo::InitData "initialize mesh, physics modules, etc.".
 *
 *  - **Time loop** Run user-defined number of timesteps incflo::Evolve
 *  "in a loop" that incflo::advance "advances" the flow-field.
 *
 *
 */

/* Kynema-SGF driver class */
class incflo : public amrex::AmrCore
{
public:
    incflo();
    ~incflo() override;

    // Initialize multilevel AMR data
    void InitData();

    // Evolve solution to final time through repeated calls to Advance()
    void Evolve();

    // Tag cells for refinement
    void
    ErrorEst(int lev, amrex::TagBoxArray& tags, amrex::Real time, int ngrow)
        override;

    // Make a new level from scratch using provided BoxArray and
    // DistributionMapping Only used during initialization
    void MakeNewLevelFromScratch(
        int lev,
        amrex::Real time,
        const amrex::BoxArray& new_grids,
        const amrex::DistributionMapping& new_dmap) override;

    // Make a new level using provided BoxArray and DistributionMapping,
    // and fill with interpolated coarse level data
    void MakeNewLevelFromCoarse(
        int lev,
        amrex::Real time,
        const amrex::BoxArray& ba,
        const amrex::DistributionMapping& dm) override;

    // Remake an existing level using provided BoxArray and DistributionMapping,
    // and fill with existing fine and coarse data
    void RemakeLevel(
        int lev,
        amrex::Real time,
        const amrex::BoxArray& ba,
        const amrex::DistributionMapping& dm) override;

    // Delete level data
    void ClearLevel(int lev) override;

    void init_mesh();
    void init_kynema_sgf_modules();
    void prepare_for_time_integration();
    bool regrid_and_update();

    // Timestep lifecycle, named after the hooks shared by the Kynema modules.
    // The caller starts the timestep with SimTime::new_timestep(), which also
    // decides whether to continue.

    // Regrid and compute the timestep size
    void set_inputs();

    // Advance the clock
    void predict_inputs();

    // Pre-advance work of physics, boundaries and OpenFAST. Follows overset
    // connectivity, if any.
    void prepare_solution_exchange();

    // Advance the solution to the new time. Only fixed point iteration zero
    // rotates the state history.
    void advance_states(int fixed_point_iteration);

    // Whether the velocity is prescribed instead of solved for
    [[nodiscard]] bool prescribed_velocity() const { return m_prescribe_vel; }

    // Post-advance work and output
    void finalize_time_step();

    // Steps of advance_states()
    void prepare_time_step();
    void advance(int fixed_point_iteration);
    void prescribe_advance();

    kynema_sgf::CFDSim& sim() { return m_sim; }
    const kynema_sgf::SimTime& time() const { return m_time; }
    kynema_sgf::FieldRepo& repo() { return m_repo; }
    const kynema_sgf::FieldRepo& repo() const { return m_repo; }

    kynema_sgf::pde::PDEBase& icns() { return m_sim.pde_manager().icns(); }
    const kynema_sgf::pde::PDEBase& icns() const
    {
        return m_sim.pde_manager().icns();
    }
    kynema_sgf::pde::PDEMgr::TypeVector& scalar_eqns()
    {
        return m_sim.pde_manager().scalar_eqns();
    }
    const kynema_sgf::pde::PDEMgr::TypeVector& scalar_eqns() const
    {
        return m_sim.pde_manager().scalar_eqns();
    }

    kynema_sgf::Field& velocity() const { return m_repo.get_field("velocity"); }
    kynema_sgf::Field& density() const { return m_repo.get_field("density"); }
    kynema_sgf::Field& temperature() const
    {
        return m_repo.get_field("temperature");
    }
    kynema_sgf::Field& pressure() const { return m_repo.get_field("p"); }
    kynema_sgf::Field& grad_p() const { return m_repo.get_field("gp"); }

    void compute_dt();
    void compute_prescribe_dt();
    void advance_time() { m_time.advance_time(); }

    void ApplyPredictor(
        bool incremental_projection = false, int fixed_point_iteration = 0);
    void ApplyCorrector();
    void ApplyPrescribeStep();

    void ApplyProjection(
        amrex::Vector<amrex::MultiFab const*> density,
        amrex::Real time,
        amrex::Real scaling_factor,
        bool incremental);

    // Initialize Physics instances as well as PDEs (include turbulence models)
    void init_physics_and_pde();

    void ReadCheckpointFile();

    void SetMultiBlockPointer(MultiBlockContainer* mbc) { m_sim.set_mbc(mbc); }
    void set_read_erf(ReadERFFunction fcn)
    {
        m_sim.set_read_erf(std::move(fcn));
    }

private:
    //
    // member variables
    //

    kynema_sgf::CFDSim m_sim;
    kynema_sgf::SimTime& m_time;
    kynema_sgf::FieldRepo& m_repo;
    kynema_sgf::OversetOps m_ovst_ops;

    std::unique_ptr<kynema_sgf::RefineCriteriaManager> m_mesh_refiner;

    // Be verbose?
    int m_verbose = 0;

    // Initial projection / iterations
    bool m_do_initial_proj = true;
    int m_initial_iterations = 3;

    bool m_use_godunov = true;

    // Prescribe advection velocity
    bool m_prescribe_vel = false;

    // Perform a dry run (0 steps, output plotfile)
    bool m_dry_run = false;

    // Fixed point iterations every timestep
    int m_fixed_point_iterations{1};

    // number of cells on all levels including covered cells
    amrex::Long m_cell_count{-1};

    DiffusionType m_diff_type = DiffusionType::Crank_Nicolson;

    // reconstruct true pressure
    bool m_reconstruct_true_pressure{false};

    //
    // end of member variables
    //

    amrex::FabFactory<amrex::FArrayBox> const& Factory(int lev) const
    {
        return m_repo.factory(lev);
    }

    bool need_divtau() const
    {
        return (m_use_godunov || (DiffusionType::Implicit != m_diff_type));
    }
    ///////////////////////////////////////////////////////////////////////////
    //
    // setup
    //
    ///////////////////////////////////////////////////////////////////////////

    void CheckAndSetUpDryRun();
    void ReadParameters();
    void InitialProjection();
    void InitialIterations();

    ///////////////////////////////////////////////////////////////////////////
    //
    // utilities
    //
    ///////////////////////////////////////////////////////////////////////////
    void PrintMaxValues(const std::string& header);
    void PrintMaxVelLocations(const std::string& header);
    void PrintMaxVel(int lev) const;
    void PrintMaxGp(int lev) const;
    void CheckForNans(int lev) const;
};

#endif
