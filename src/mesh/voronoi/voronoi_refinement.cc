/*!
 * \copyright   This file is part of the public version of the AREPO code.
 * \copyright   Copyright (C) 2009-2019, Max-Planck Institute for Astrophysics
 * \copyright   Developed by Volker Springel (vspringel@MPA-Garching.MPG.DE) and
 *              contributing authors.
 * \copyright   Arepo is free software: you can redistribute it and/or modify
 *              it under the terms of the GNU General Public License as published by
 *              the Free Software Foundation, either version 3 of the License, or
 *              (at your option) any later version.
 *
 *              Arepo is distributed in the hope that it will be useful,
 *              but WITHOUT ANY WARRANTY; without even the implied warranty of
 *              MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *              GNU General Public License for more details.
 *
 *              A copy of the GNU General Public License is available under
 *              LICENSE as part of this program.  See also
 *              <https://www.gnu.org/licenses/>.
 *
 * \file        src/mesh/voronoi/voronoi_refinement.c
 * \date        05/2018
 * \brief       Contains routines for refinement.
 * \details     contains functions:
 *                static void refine_add_ngb(int i, int j)
 *                int do_refinements(void)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_refinement.c.
 * The functions are members of class voronoi (mesh/mesh.h).
 * - A new cell is inserted into GADGET-4's neighbour tree next to the cell it was split from, as in AREPO; the tree
 *   is allocated with room for MaxPartSph cells under REFINEMENT_SPLIT_CELLS (voronoi::treeallocate() in mesh/mesh.h),
 *   and the bounding boxes of the nodes are updated with ngb_update_rangebounds() (mesh/refinement.cc).
 * - The particle storage is not enlarged here (AREPO: domain_resize_storage()), because the tree and the mesh are
 *   allocated behind it. GADGET-4 keeps at least 20 per cent of free space after every domain decomposition; if less
 *   than half of that is left after a refinement step, a domain decomposition is requested for the next step. If the
 *   cells that want to be split do not fit, as many as fit are split, and the others at their next active step.
 * - The position of the new mesh-generating point is set in GADGET-4's integer coordinates.
 * - New IDs are taken from All.MaxID, as in GADGET-4's star formation.
 * - The branch of AREPO's USE_SFR option is that of GADGET-4's STARFORMATION.
 * - Left out: the branches of AREPO's VERBOSE option (those of OPTIMIZE_MEMORY_USAGE and REFINEMENT_HIGH_RES_GAS
 *   are ported in M11, that of MHD in M11b; there, the offset P[j].Pos - P[i].Pos of the new point is pos_j - pos_i).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 23.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(REFINEMENT_SPLIT_CELLS) && !defined(ONEDIMS)

#include <gsl/gsl_linalg.h>
#include <gsl/gsl_math.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <algorithm>

#include "../../data/allvars.h"
#include "../../data/dtypes.h"
#include "../../data/mymalloc.h"
#include "../../data/simparticles.h"
#include "../../domain/domain.h"
#include "../../logs/logs.h"
#include "../../logs/timer.h"
#include "../../mesh/mesh.h"
#include "../../mpi_utils/mpi_utils.h"
#include "../../sort/cxxsort.h"
#include "../../system/system.h"
#include "../../time_integration/driftfac.h"

static int *ref_SphP_dp_index;
static int *first_ngb, *last_ngb, first_free_ngb;

/*! \brief Linked list for neighbor data.
 *
 */
static struct ngb_data
{
  int index;
  int next_ngb;
} * ngb;

/*! \brief Add element to linked neighbor list.
 *
 *  \param[in] i Index of existing cell.
 *  \param[in] j Index of new cell.
 *
 *  \return void
 */
void voronoi::refine_add_ngb(int i, int j)
{
  if(i >= 0 && j >= 0)
    {
      if(i >= Mesh.Ndp || j >= Mesh.Ndp)
        {
          Terminate("i>= Ndp || j>= Ndp");
        }

      if(first_ngb[i] >= 0)
        {
          ngb[last_ngb[i]].next_ngb = first_free_ngb;
          last_ngb[i]               = first_free_ngb;
        }
      else
        {
          first_ngb[i] = last_ngb[i] = first_free_ngb;
        }

      ngb[first_free_ngb].index    = j;
      ngb[first_free_ngb].next_ngb = -1;
      first_free_ngb++;
    }
}

/*! \brief Loops through active cells and refine cells if needed.
 *
 *  Splits the cell in random direction; moves mesh-generating point by
 *  0.025 cell radius and inserts a second mesh-generating point opposite to
 *  split the cell into two.
 *
 *  \return Number of cells that were refined.
 */
int voronoi::do_refinements(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int idx, i, j, k, count, countall;
  double rad, fac;
  MyIDType newid = 0;

  TIMER_START(CPU_REFINE);

  ref_SphP_dp_index = (int *)Mem.mymalloc_movable(&ref_SphP_dp_index, "ref_SphP_dp_index", Tp->NumGas * sizeof(int));

  int NActiveParticles = Tp->TimeBinsHydro.NActiveParticles; /* save this since refinement is going to change it */
  for(idx = 0, count = 0; idx < NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      if(should_this_cell_be_split(i))
        {
          ref_SphP_dp_index[i] = -1;
          count++;
        }
    }

  MPI_Allreduce(&count, &countall, 1, MPI_INT, MPI_SUM, D->Communicator);
  D->mpi_printf("REFINE: want to refine %d cells\n", countall);

  /* GADGET-4: the particle storage cannot be enlarged while the tree and the mesh exist (see the file header). If not all
   * cells fit, as many as fit are split now (in the order of the list of active cells), the others at their next active
   * step, and a domain decomposition, which enlarges the storage, is requested for the next step (AREPO: the storage is
   * enlarged here with domain_resize_storage()). */
  int count_limit = std::min<int>(Tp->MaxPart - Tp->NumPart, Tp->MaxPartSph - Tp->NumGas) - 1;
  if(count_limit < 0)
    count_limit = 0;

  int deferred = 0, deferred_all;
  if(count > count_limit)
    {
      deferred = count - count_limit;
      count    = count_limit;
    }

  MPI_Allreduce(&deferred, &deferred_all, 1, MPI_INT, MPI_SUM, D->Communicator);
  if(deferred_all)
    {
      MPI_Allreduce(&count, &countall, 1, MPI_INT, MPI_SUM, D->Communicator);
      D->mpi_printf("REFINE: not enough free storage: %d cells are refined now, %d later\n", countall, deferred_all);
      NeedDomainDecomposition = 1;
    }

  int count_allowed = count;

  if(countall)
    {
      int nchanged       = 0;
      int *nodelist      = (int *)Mem.mymalloc_movable(&nodelist, "nodelist", D->NTopleaves * sizeof(int));
      char *flag_changed = (char *)Mem.mymalloc_movable_clear(&flag_changed, "flag_changed", D->NTopnodes * sizeof(char));

      if(All.MaxID == 0) /* MaxID not calculated yet */
        calculate_maxid();

      int *list = (int *)Mem.mymalloc("list", D->NTask * sizeof(int));

      MPI_Allgather(&count, 1, MPI_INT, list, 1, MPI_INT, D->Communicator);

      newid = All.MaxID + 1;

      for(i = 0; i < D->ThisTask; i++)
        newid += list[i];

      /* new in GADGET-4: the IDs must stay below the bit that marks formerly most bound particles (idstorage.h) */
      if((unsigned long long)All.MaxID + (unsigned long long)countall > (unsigned long long)ID_MAX)
        Terminate("refinement: the new cell IDs would exceed the largest ID (MaxID=%llu, new cells %lld); use larger IDs",
                  (unsigned long long)All.MaxID, (long long)countall);

      All.MaxID += countall;

      Mem.myfree(list);

      /*  create explicit list of neighbors */

      first_ngb = (int *)Mem.mymalloc("first_ngb", Mesh.Ndp * sizeof(int));
      ngb       = (struct ngb_data *)Mem.mymalloc("ngbs", 2 * Mesh.Nvf * sizeof(struct ngb_data));
      last_ngb  = (int *)Mem.mymalloc("last_ngb", Mesh.Ndp * sizeof(int));

      for(i = 0; i < Mesh.Ndp; i++)
        {
          first_ngb[i] = last_ngb[i] = -1;

          if(Mesh.DP[i].task == D->ThisTask)
            {
              int li = Mesh.DP[i].index;
              if(li >= 0 && li < Tp->NumGas)
                if(ref_SphP_dp_index[li] < 0)
                  ref_SphP_dp_index[li] = i; /* only guaranteed to be set for active cells */
            }
        }

      for(i = 0, first_free_ngb = 0; i < Mesh.Nvf; i++)
        {
          refine_add_ngb(Mesh.VF[i].p1, Mesh.VF[i].p2);
          refine_add_ngb(Mesh.VF[i].p2, Mesh.VF[i].p1);
        }

      Mem.myfree(last_ngb);

      int NActiveParticles = Tp->TimeBinsHydro.NActiveParticles;
      for(idx = 0, count = 0; idx < NActiveParticles; idx++)
        {
          i = Tp->TimeBinsHydro.ActiveParticleList[idx];
          if(i < 0)
            continue;

          if(count < count_allowed && should_this_cell_be_split(i))
            {
              int addToGravList = Tp->TimeBinSynchronized[P[i].TimeBinGrav];
              if(Tp->NumPart > Tp->NumGas)
                {
                  move_collisionless_particle(Tp->NumPart + count, Tp->NumGas + count);
                  if(Tp->TimeBinSynchronized[P[Tp->NumPart + count].TimeBinGrav] && P[i].getMass() > 0)
                    addToGravList = 0;

                  /* there is already an entry in the list of active particles for
                     gravity that points to the index that we will use for our new cell */
                }

              /* now split the gas cell */

              j = Tp->NumGas + count;

              P[j]    = P[i];
              SphP[j] = SphP[i];

              P[j].ID.set(newid++);

              rad = get_cell_radius(i);

              double dir[3];
#ifdef TWODIMS
              double phi = 2 * M_PI * get_random_number();

              dir[0] = cos(phi);
              dir[1] = sin(phi);
              dir[2] = 0;
#else  /* #ifdef TWODIMS */
              double theta = acos(2 * get_random_number() - 1);
              double phi   = 2 * M_PI * get_random_number();

              dir[0] = sin(theta) * cos(phi);
              dir[1] = sin(theta) * sin(phi);
              dir[2] = cos(theta);
#endif /* #ifdef TWODIMS */
              fac = 0.025 * rad;

              /* GADGET-4: the displacement is added in integer coordinates; pos_i and pos_j are the positions of the two
               * points as the auxiliary mesh below needs them (pos_j is not wrapped into the box) */
              double pos_i[3], pos_j[3], displacement[3] = {fac * dir[0], fac * dir[1], fac * dir[2]};
              MySignedIntPosType delta[3];

              Tp->intpos_to_pos(P[i].IntPos, pos_i);
              Tp->pos_to_signedintpos(displacement, delta);

              for(k = 0; k < 3; k++)
                {
                  P[j].IntPos[k] = P[i].IntPos[k] + delta[k];
                  pos_j[k]       = pos_i[k] + delta[k] * Tp->FacIntToCoord;
                }

              SphP[j].SepVector[0] = SphP[i].SepVector[0] = dir[0];
              SphP[j].SepVector[1] = SphP[i].SepVector[1] = dir[1];
              SphP[j].SepVector[2] = SphP[i].SepVector[2] = dir[2];

              /**** create the voronoi cell of i as an auxiliary mesh */

              int jj = ref_SphP_dp_index[i]; /* this is the delaunay point of this cell */
              if(jj < 0)
                Terminate("jj < 0");

              initialize_and_create_first_tetra(&DeRefMesh);

              DeRefMesh.DTC = (tetra_center *)Mem.mymalloc_movable(&DeRefMesh.DTC, "DeRefDTC", DeRefMesh.MaxNdt * sizeof(tetra_center));
              DeRefMesh.DTF = (char *)Mem.mymalloc_movable(&DeRefMesh.DTF, "DeRefDTF", DeRefMesh.MaxNdt * sizeof(char));
              for(k = 0; k < DeRefMesh.Ndt; k++)
                DeRefMesh.DTF[k] = 0;

              int tlast = 0;

              k = first_ngb[jj];
              while(k >= 0)
                {
                  int q = ngb[k].index;

                  if(DeRefMesh.Ndp + 2 >= DeRefMesh.MaxNdp)
                    {
                      DeRefMesh.Indi.AllocFacNdp *= ALLOC_INCREASE_FACTOR;
                      DeRefMesh.MaxNdp = DeRefMesh.Indi.AllocFacNdp;
                      DeRefMesh.DP -= 5;
                      DeRefMesh.DP = (point *)Mem.myrealloc_movable(DeRefMesh.DP, (DeRefMesh.MaxNdp + 5) * sizeof(point));
                      DeRefMesh.DP += 5;
                    }

                  DeRefMesh.DP[DeRefMesh.Ndp] = Mesh.DP[q];

                  double r =
                      sqrt(pow(DeRefMesh.DP[DeRefMesh.Ndp].x - Mesh.DP[jj].x, 2) + pow(DeRefMesh.DP[DeRefMesh.Ndp].y - Mesh.DP[jj].y, 2) +
                           pow(DeRefMesh.DP[DeRefMesh.Ndp].z - Mesh.DP[jj].z, 2));

                  if(r < 2 * fac)
                    Terminate("We are trying to split a heavily distorted cell... We better stop. Check your refinement criterion.");

#ifndef OPTIMIZE_MEMORY_USAGE
                  set_integers_for_point(&DeRefMesh, DeRefMesh.Ndp);
#endif /* #ifndef OPTIMIZE_MEMORY_USAGE */
                  tlast = insert_point(&DeRefMesh, DeRefMesh.Ndp, tlast);

                  DeRefMesh.Ndp++;
                  k = ngb[k].next_ngb;
                }

              /* now add also the point jj itself (the one that is to be split */

              DeRefMesh.DP[DeRefMesh.Ndp] = Mesh.DP[jj];
#ifndef OPTIMIZE_MEMORY_USAGE
              set_integers_for_point(&DeRefMesh, DeRefMesh.Ndp);
#endif /* #ifndef OPTIMIZE_MEMORY_USAGE */
              tlast = insert_point(&DeRefMesh, DeRefMesh.Ndp, tlast);
              DeRefMesh.Ndp++;

              /* and finally, add the newly generated point */

              DeRefMesh.DP[DeRefMesh.Ndp].x  = Mesh.DP[jj].x + (pos_j[0] - pos_i[0]);
              DeRefMesh.DP[DeRefMesh.Ndp].y  = Mesh.DP[jj].y + (pos_j[1] - pos_i[1]);
              DeRefMesh.DP[DeRefMesh.Ndp].z  = Mesh.DP[jj].z + (pos_j[2] - pos_i[2]);
              DeRefMesh.DP[DeRefMesh.Ndp].ID = P[j].ID.get();
#ifndef OPTIMIZE_MEMORY_USAGE
              set_integers_for_point(&DeRefMesh, DeRefMesh.Ndp);
#endif /* #ifndef OPTIMIZE_MEMORY_USAGE */
              tlast = insert_point(&DeRefMesh, DeRefMesh.Ndp, tlast);
              DeRefMesh.Ndp++;

              /* compute circumcircles */
              compute_circumcircles(&DeRefMesh);

              double *Volume = (double *)Mem.mymalloc("Volume", DeRefMesh.Ndp * sizeof(double));

              derefine_refine_compute_volumes(Volume);

              double voli = Volume[DeRefMesh.Ndp - 2];
              double volj = Volume[DeRefMesh.Ndp - 1];

              Mem.myfree(Volume);

              Mem.myfree(DeRefMesh.DTF);
              Mem.myfree(DeRefMesh.DTC);
              DeRefMesh.DTC = NULL;

              Mem.myfree(DeRefMesh.DT);
              Mem.myfree(DeRefMesh.DP - 5);
              Mem.myfree(DeRefMesh.VF);

              /* now split the conserved variables according to the volume ratio of the split */

              double faci = voli / (voli + volj);
              double facj = volj / (voli + volj);

              P[i].setMass(P[i].getMass() * faci);
              P[j].setMass(P[j].getMass() * facj);
              SphP[i].OldMass *= faci;
              SphP[j].OldMass *= facj;

              SphP[i].Energy *= faci;
              SphP[j].Energy *= facj;

#ifdef MHD
              for(k = 0; k < 3; k++)
                {
                  SphP[i].B[k] = SphP[i].BConserved[k] / (voli + volj);
                  SphP[j].B[k] = SphP[i].B[k] + SphP[i].Grad.dB[k][0] * (pos_j[0] - pos_i[0]) +
                                 SphP[i].Grad.dB[k][1] * (pos_j[1] - pos_i[1]) +
                                 SphP[i].Grad.dB[k][2] * (pos_j[2] - pos_i[2]); /* extrapolate B to the position of the new cell */

                  /* update conserved variables */
                  SphP[i].BConserved[k] = SphP[i].B[k] * voli;
                  SphP[j].BConserved[k] = SphP[j].B[k] * volj;
                }
#endif /* #ifdef MHD */

              for(k = 0; k < 3; k++)
                {
                  SphP[i].Momentum[k] *= faci;
                  SphP[j].Momentum[k] *= facj;
                }

#ifdef STARFORMATION
              /* AREPO: USE_SFR */
              SphP[i].Sfr *= faci;
              SphP[j].Sfr *= facj;
#endif /* #ifdef STARFORMATION */

#ifdef MAXSCALARS
              for(int s = 0; s < N_Scalar; s++)
                {
                  *(MyFloat *)(((char *)(&SphP[i])) + scalar_elements[s].offset_mass) *= faci;
                  *(MyFloat *)(((char *)(&SphP[j])) + scalar_elements[s].offset_mass) *= facj;
                }
#endif /* #ifdef MAXSCALARS */

#ifdef REFINEMENT_HIGH_RES_GAS
              /* the change in the SphP[].HighResMass is treated as part of the Scalars loop above */
              SphP[i].AllowRefinement += 2; /* increment the refinement "generation" of both cells */
              SphP[j].AllowRefinement += 2;
#endif /* #ifdef REFINEMENT_HIGH_RES_GAS */

              /* add the new particle into the neighbour tree */
              int no      = Nextnode[i];
              Nextnode[i] = j;
              Nextnode[j] = no;
              Father[j]   = Father[i];

              ngb_update_rangebounds(j, &nchanged, nodelist, flag_changed);

              /* now add the new particle into the link-lists for the time integration */

              Tp->TimeBinsHydro.timebin_add_particle(j, i, P[i].getTimeBinHydro(), 1);
              Tp->TimeBinsGravity.timebin_add_particle(j, i, P[i].TimeBinGrav, addToGravList);

              SphP[j].first_connection = -1;
              SphP[j].last_connection  = -1;

              count++;
            }
        }

      Tp->NumPart += count;
      Tp->NumGas += count;
      Tp->TotNumPart += countall;
      Tp->TotNumGas += countall;

      Mem.myfree(ngb);
      Mem.myfree(first_ngb);

      ngb_finish_rangebounds_update(nchanged, nodelist);

      Mem.myfree_movable(flag_changed);
      Mem.myfree_movable(nodelist);

      /* GADGET-4: ask for a domain decomposition, which enlarges the storage, if the free space gets small */
      int flag = 0, flagall;
      if(Tp->NumPart > (1.0 - 0.5 * ALLOC_TOLERANCE) * Tp->MaxPart || Tp->NumGas > (1.0 - 0.5 * ALLOC_TOLERANCE) * Tp->MaxPartSph)
        flag = 1;
      MPI_Allreduce(&flag, &flagall, 1, MPI_INT, MPI_MAX, D->Communicator);
      if(flagall)
        NeedDomainDecomposition = 1;
    }

  Mem.myfree_movable(ref_SphP_dp_index);

  TIMER_STOP(CPU_REFINE);

  return countall;
}

#endif /* #if defined(VORONOI) && defined(REFINEMENT_SPLIT_CELLS) && !defined(ONEDIMS) */
