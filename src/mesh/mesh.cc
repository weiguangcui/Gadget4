/*******************************************************************************
 * \copyright   This file is part of the GADGET4 N-body/SPH code developed
 * \copyright   by Volker Springel. Copyright (C) 2014-2020 by Volker Springel
 * \copyright   (vspringel@mpa-garching.mpg.de) and all contributing authors.
 *******************************************************************************/

/*! \file  mesh.cc
 *
 *  \brief start-up of the moving-mesh solver
 *
 *  This file is new in GADGET-4. Its start-up functions do for the cells what AREPO (public version, commit
 *  351aa81) does in begrun() (src/init/begrun.c), init() (src/init/init.c) and read_ic() (src/io/read_ic.c);
 *  the statements taken from there are marked.
 *  of AREPO that are not ported yet. Each of them moves into the GADGET-4 file named in
 *  documentation/moving_mesh_design.md, section 3.2, when it is ported.
 */

#include "gadgetconfig.h"

#ifdef VORONOI

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <algorithm>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/mymalloc.h"
#include "../data/simparticles.h"
#include "../domain/domain.h"
#include "../main/main.h"
#include "../mesh/mesh.h"
#include "../mpi_utils/mpi_utils.h"
#include "../system/system.h"

/*! \brief Sets up what the mesh solver needs independently of the initial conditions.
 *
 *  Called by mesh_init() at start-up, and by the first create_mesh() of a run that is resumed from restart
 *  files. In AREPO these statements are in begrun() and init().
 */
void voronoi::mesh_prepare(void)
{
  if(MeshPrepared)
    return;

  MeshPrepared = 1;

  /* the mesh box is the periodic box of GADGET-4 */
  boxSize_X = All.BoxSize;
  boxSize_Y = All.BoxSize;
  boxSize_Z = All.BoxSize;
  boxHalf_X = 0.5 * boxSize_X;
  boxHalf_Y = 0.5 * boxSize_Y;
  boxHalf_Z = 0.5 * boxSize_Z;

  /* AREPO: begrun() */
  EgyInjection = 0;

  init_gradients();

  double meanweight = 4.0 / (1 + 3 * HYDROGEN_MASSFRAC); /* note: assuming NEUTRAL GAS */

  if(All.MinEgySpec == 0)
    {
      All.MinEgySpec = 1 / meanweight * (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS) * All.MinGasTemp;
      All.MinEgySpec *= All.UnitMass_in_g / All.UnitEnergy_in_cgs;

      D->mpi_printf("BEGRUN: MinEgySpec set to %g based on MinGasTemp=%g\n", All.MinEgySpec, All.MinGasTemp);
    }

  /* AREPO: init() */
  Mesh      = {};
  DeRefMesh = {};

  DeRefMesh.Indi.AllocFacNdp = MIN_ALLOC_NUMBER;
  DeRefMesh.Indi.AllocFacNdt = MIN_ALLOC_NUMBER;

  Mesh.Indi.AllocFacNdp = 1.2 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacNdt = 8.0 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacNvf = 8.0 * Tp->NumGas + MIN_ALLOC_NUMBER;

  Mesh.Indi.AllocFacNvc = 16.0 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Nvc                   = 0;

  Mesh.Indi.AllocFacNinlist     = 1.2 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacN_DP_Buffer = 0.2 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacNflux       = 0.01 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacNradinflux  = 0.01 * Tp->NumGas + MIN_ALLOC_NUMBER;
}

/*! \brief Prepares the cells at start-up.
 *
 *  Called from sim::init() once the neighbour tree exists, for runs that start from initial conditions or from
 *  a snapshot. The function takes the place of GADGET-4's SPH density loop and entropy initialisation: it
 *  constructs the mesh and sets the conserved variables of the cells from the quantities read in
 *  (AREPO: read_ic() and init()).
 */
void voronoi::mesh_init(void)
{
#ifdef ONEDIMS
  D->mpi_printf("VORONOI: moving-mesh hydrodynamics in 1D\n");
#else
  D->mpi_printf("VORONOI: moving-mesh hydrodynamics in %dD, exact geometric predicates use GMP %s\n", DIMS, gmp_version);
#endif

  /* GADGET-4: the global number of cells is counted anew. (With GENERATE_GAS_IN_ICS, upstream GADGET-4 counts the generated
   * gas twice, once in advance when the initial conditions are read or made and once when the gas is generated.) */
  long long totnumgas;
  sumup_large_ints(1, &Tp->NumGas, &totnumgas, D->Communicator);
  if(totnumgas != Tp->TotNumGas)
    {
      D->mpi_printf("VORONOI: the global number of gas cells was given as %lld, but is %lld; corrected\n", (long long)Tp->TotNumGas,
                    totnumgas);
      Tp->TotNumGas = totnumgas;
    }

  if(Tp->TotNumGas == 0)
    return;

  mesh_prepare();

  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  /* cell masses change with time: they are always stored for each cell, also in snapshot files (AREPO: read_ic()) */
  All.MassTable[0] = 0;

  /* AREPO: read_ic() */
  if(All.RestartFlag == RST_BEGIN)
    {
      if(All.InitGasTemp > 0)
        {
          for(int i = 0; i < Tp->NumGas; i++)
            {
              if(D->ThisTask == 0 && i == 0 && SphP[i].Utherm == 0)
                printf("READIC: Initializing u from InitGasTemp!\n");

              if(SphP[i].Utherm == 0)
                SphP[i].Utherm = All.InitGasU;
            }
        }
    }

  for(int i = 0; i < Tp->NumGas; i++)
    SphP[i].Utherm = std::max<double>(All.MinEgySpec, SphP[i].Utherm);

#ifdef REFINEMENT
  /* AREPO: init(), the global variables that depend on the mean cell mass (computed, as in AREPO, from the masses as
   * they are read, i.e. before READ_MASS_AS_DENSITY_IN_INPUT converts them) */
  {
    long long num = 0, glob_num;
    double mass = 0, glob_mass;

    for(int i = 0; i < Tp->NumGas; i++)
      if(P[i].getType() == 0)
        {
          num += 1;
          mass += P[i].getMass();
        }

    MPI_Allreduce(&num, &glob_num, 1, MPI_LONG_LONG, MPI_SUM, D->Communicator);
    MPI_Allreduce(&mass, &glob_mass, 1, MPI_DOUBLE, MPI_SUM, D->Communicator);

    if(All.ReferenceGasPartMass == 0)
      {
        if(!All.ComovingIntegrationOn)
          Terminate("In non-comoving runs, ReferenceGasPartMass must be set to a non-zero value");

        All.ReferenceGasPartMass = glob_mass / glob_num;

        D->mpi_printf("REFINEMENT: The mean cell mass, which is used as a reference, is %g\n", All.ReferenceGasPartMass);
      }
    else
      D->mpi_printf("REFINEMENT: The given reference cell mass is %g\n", All.ReferenceGasPartMass);

    All.TargetGasMass = All.TargetGasMassFactor * All.ReferenceGasPartMass;
    D->mpi_printf("REFINEMENT: setting All.TargetGasMass=%g\n", All.TargetGasMass);
  }
#endif

  /* AREPO: init(), initialization of the cell properties. In AREPO the centre of mass is read from a snapshot if it
   * is stored there (RestartFlag == 2 sets it to the position only in the same way); here it always starts at the
   * position of the mesh-generating point, and create_mesh() below computes it. */
  for(int i = 0; i < Tp->NumGas; i++)
    {
      double pos[3];
      Tp->intpos_to_pos(P[i].IntPos, pos);

      for(int j = 0; j < 3; j++)
        SphP[i].Center[j] = pos[j];

      /* (SphP.Hsml and SphP.MaxDelaunayRadius were set by sim::setup_smoothinglengths()) */
      SphP[i].ActiveArea        = 0;
      SphP[i].SurfaceArea       = 0;
      SphP[i].first_connection  = -1;
      SphP[i].last_connection   = -1;
      SphP[i].CurrentMaxTiStep  = 0;
      SphP[i].Csnd              = 0;
      SphP[i].Grad              = {};

#if defined(REGULARIZE_MESH_FACE_ANGLE) || defined(OUTPUT_MESH_FACE_ANGLE)
      SphP[i].MaxFaceAngle = 0;
#endif
#if defined(REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED) || defined(OUTPUT_CURLVEL)
      SphP[i].CurlVel = 0;
#endif
#if defined(OUTPUT_DIVVEL)
      SphP[i].DivVel = 0;
#endif
#ifdef REFINEMENT_SPLIT_CELLS
      for(int j = 0; j < 3; j++)
        SphP[i].SepVector[j] = 0;
#endif
    }

  /* AREPO: init(), from here on */
  create_mesh();
  mesh_setup_exchange();

  double mass = 0;

  for(int i = 0; i < Tp->NumGas; i++)
    {
      if(All.RestartFlag == RST_BEGIN)
        {
#ifdef READ_MASS_AS_DENSITY_IN_INPUT
          P[i].setMass(P[i].getMass() * SphP[i].Volume);
#endif /* #ifdef READ_MASS_AS_DENSITY_IN_INPUT */
        }

      SphP[i].Density = P[i].getMass() / SphP[i].Volume;

      if(SphP[i].Density < All.MinimumDensityOnStartUp)
        {
          SphP[i].Density = All.MinimumDensityOnStartUp;

          P[i].setMass(SphP[i].Volume * SphP[i].Density);
        }

      SphP[i].Momentum[0] = P[i].getMass() * P[i].Vel[0];
      SphP[i].Momentum[1] = P[i].getMass() * P[i].Vel[1];
      SphP[i].Momentum[2] = P[i].getMass() * P[i].Vel[2];

      /* utherm has been loaded from IC file */
      SphP[i].Energy = P[i].getMass() * All.cf_atime * All.cf_atime * SphP[i].Utherm +
                       0.5 * P[i].getMass() * (P[i].Vel[0] * P[i].Vel[0] + P[i].Vel[1] * P[i].Vel[1] + P[i].Vel[2] * P[i].Vel[2]);

      for(int j = 0; j < 3; j++)
        SphP[i].VelVertex[j] = P[i].Vel[j];

      mass += P[i].getMass();
    }

  update_primitive_variables();

  update_primitive_variables();

  exchange_primitive_variables();

  calculate_gradients();

  exchange_primitive_variables_and_gradients();

  free_mesh();

  double masstot;
  MPI_Allreduce(&mass, &masstot, 1, MPI_DOUBLE, MPI_SUM, D->Communicator);

  D->mpi_printf("VORONOI: start-up of %lld cells done, total gas mass = %g\n", (long long)Tp->TotNumGas, masstot);
}

#ifdef VORONOI_STATIC_MESH
/*! \brief Constructs the static mesh if it does not exist.
 *
 *  With VORONOI_STATIC_MESH the mesh is kept from one synchronization point to the next. It is constructed at
 *  the first synchronization point of a run, and again after a domain decomposition, which changes the storage
 *  order of the cells (sim::run() frees the mesh before it). The mesh must hold all cells, also when only some
 *  of them are active. Therefore all cells are declared active while it is constructed, as AREPO's run() does
 *  for the mesh that it constructs after a restart.
 */
void voronoi::create_static_mesh(void)
{
  if(Tp->TotNumGas == 0 || MeshExists)
    return;

  particle_data *P = Tp->P;

  int n_hydro_backup   = Tp->TimeBinsHydro.NActiveParticles;
  /* (movable, because they are freed while the mesh, allocated after them, still exists) */
  int *time_bin_hydro  = (int *)Mem.mymalloc_movable(&time_bin_hydro, "time_bin_hydro", Tp->NumGas * sizeof(int));
  int *hydro_particles = (int *)Mem.mymalloc_movable(&hydro_particles, "hydro_particles", n_hydro_backup * sizeof(int));
  for(int j = 0; j < Tp->TimeBinsHydro.NActiveParticles; j++)
    hydro_particles[j] = Tp->TimeBinsHydro.ActiveParticleList[j];

  for(int j = 0; j < Tp->NumGas; j++)
    {
      time_bin_hydro[j] = P[j].getTimeBinHydro();
      P[j].setTimeBinHydro(All.HighestActiveTimeBin);
      Tp->TimeBinsHydro.ActiveParticleList[j] = j;

      /* GADGET-4: the mesh-generating points of a static mesh do not move, so that the drift only updates the time */
      if(P[j].get_Ti_Current() != All.Ti_Current)
        Tp->drift_particle(&P[j], &Tp->SphP[j], All.Ti_Current);
    }
  Tp->TimeBinsHydro.NActiveParticles = Tp->NumGas;

  create_mesh();
  mesh_setup_exchange();

  for(int j = 0; j < Tp->NumGas; j++)
    P[j].setTimeBinHydro(time_bin_hydro[j]);

  Tp->TimeBinsHydro.NActiveParticles = n_hydro_backup;
  for(int j = 0; j < Tp->TimeBinsHydro.NActiveParticles; j++)
    Tp->TimeBinsHydro.ActiveParticleList[j] = hydro_particles[j];

  Mem.myfree_movable(hydro_particles);
  Mem.myfree_movable(time_bin_hydro);
}
#endif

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

#endif /* #ifdef VORONOI */
