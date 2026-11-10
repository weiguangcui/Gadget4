/*******************************************************************************
 * \copyright   This file is part of the GADGET4 N-body/SPH code developed
 * \copyright   by Volker Springel. Copyright (C) 2014-2020 by Volker Springel
 * \copyright   (vspringel@mpa-garching.mpg.de) and all contributing authors.
 *******************************************************************************/

/*! \file  mesh.cc
 *
 *  \brief start-up of the moving-mesh solver, and placeholders for the parts that are not ported yet
 *
 *  This file is new in GADGET-4 and has no counterpart in AREPO. The placeholders at its end stand for
 *  functions of AREPO (public version, commit 351aa81). Each of them moves into the GADGET-4 file named
 *  in documentation/moving_mesh_design.md, section 3.2, when it is ported.
 */

#include "gadgetconfig.h"

#ifdef VORONOI

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/simparticles.h"
#include "../domain/domain.h"
#include "../main/main.h"
#include "../mesh/mesh.h"
#include "../system/system.h"

/*! \brief Prepares the mesh solver at start-up.
 *
 *  Called from sim::init() once the neighbour tree exists. At present the function only reports the
 *  configuration and stops the run if it contains gas, because the solver is not ported yet.
 */
void voronoi::mesh_init(void)
{
#ifdef ONEDIMS
  D->mpi_printf("VORONOI: moving-mesh hydrodynamics in 1D\n");
#else
  D->mpi_printf("VORONOI: moving-mesh hydrodynamics in %dD, exact geometric predicates use GMP %s\n", DIMS, gmp_version);
#endif

  Mesh      = {};
  DeRefMesh = {};

  if(Tp->TotNumGas > 0)
    Terminate(
        "VORONOI: the simulation contains %lld gas cells, but the mesh construction and the finite-volume solver are not ported "
        "yet.\nAt present a code built with VORONOI can only run simulations without gas.",
        (long long)Tp->TotNumGas);
}

/*! \brief Marks a function of the mesh solver that is not ported yet.
 *
 *  Returns silently if the simulation contains no gas cells, because then there is nothing to do for the
 *  mesh solver. Otherwise the run is stopped.
 */
void voronoi::not_ported_yet(const char *func)
{
  if(Tp->TotNumGas > 0)
    Terminate("VORONOI: %s() is not ported yet, but the simulation contains %lld gas cells", func, (long long)Tp->TotNumGas);
}

/* placeholders, in the order in which the main loop calls them */

void voronoi::create_mesh(void) { not_ported_yet(__func__); }

void voronoi::mesh_setup_exchange(void) { not_ported_yet(__func__); }

void voronoi::exchange_primitive_variables_and_gradients(void) { not_ported_yet(__func__); }

void voronoi::compute_interface_fluxes(tessellation *T) { not_ported_yet(__func__); }

void voronoi::update_primitive_variables(void) { not_ported_yet(__func__); }

void voronoi::exchange_primitive_variables(void) { not_ported_yet(__func__); }

void voronoi::calculate_gradients(void) { not_ported_yet(__func__); }

void voronoi::set_vertex_velocities(void) { not_ported_yet(__func__); }

#ifdef REFINEMENT
void voronoi::do_derefinements_and_refinements(void) { not_ported_yet(__func__); }
#endif

void voronoi::free_mesh(void) { not_ported_yet(__func__); }

#endif /* #ifdef VORONOI */
