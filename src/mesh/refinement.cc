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
 * \file        src/mesh/refinement.c
 * \date        05/2018
 * \brief       Driver routines that handle refinement and de-refinement.
 * \details     contains functions:
 *                void do_derefinements_and_refinements()
 *                void refinement_prepare()
 *                void refinement_cleanup()
 *                void move_collisionless_particle(int new_i, int old_i)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/refinement.c.
 * The functions are members of class voronoi (mesh/mesh.h).
 * - move_collisionless_particle() uses GADGET-4's time-bin lists.
 * - New in GADGET-4: calculate_maxid() (AREPO: init/init.c), and ngb_update_rangebounds() and
 *   ngb_finish_rangebounds_update() (AREPO: ngbtree/ngbtree.c), which enlarge the bounding boxes of the nodes of
 *   GADGET-4's neighbour tree for a new cell.
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 06.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && (defined(REFINEMENT_SPLIT_CELLS) || defined(REFINEMENT_MERGE_CELLS))

#include <gsl/gsl_linalg.h>
#include <gsl/gsl_math.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <algorithm>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/mymalloc.h"
#include "../data/simparticles.h"
#include "../domain/domain.h"
#include "../logs/logs.h"
#include "../logs/timer.h"
#include "../mesh/mesh.h"
#include "../mpi_utils/mpi_utils.h"
#include "../sort/cxxsort.h"
#include "../system/system.h"
#include "../time_integration/driftfac.h"

/* AREPO's global variable FlagDoNotRefine is a member of class voronoi (mesh/mesh.h) */

/*! \brief Main routine to trigger refinement and de-refinements.
 *
 *  Called in main run loop (run.c).
 *
 *  \return void
 */
void voronoi::do_derefinements_and_refinements()
{
  refinement_prepare();

#ifdef REFINEMENT_MERGE_CELLS
  do_derefinements();
#endif /* #ifdef REFINEMENT_MERGE_CELLS */

#ifdef REFINEMENT_SPLIT_CELLS
  do_refinements();
#endif /* #ifdef REFINEMENT_SPLIT_CELLS */

  refinement_cleanup();

}

/*! \brief Prepares for refinement.
 *
 *  Determines quantities needed by refinement routine;
 *  Allocates additional arrays.
 *
 *  \return void
 */
void voronoi::refinement_prepare()
{
  TIMER_START(CPU_REFINE);

#ifdef REFINEMENT_VOLUME_LIMIT
  sph_particle_data *SphP = Tp->SphP;
  int idx, i;
#endif /* #ifdef REFINEMENT_VOLUME_LIMIT */

#if defined(REFINEMENT_MERGE_CELLS) && defined(REFINEMENT_SPLIT_CELLS)
  FlagDoNotRefine = (char *)Mem.mymalloc_movable(&FlagDoNotRefine, "FlagDoNotRefine", Tp->NumGas * sizeof(char));
#endif /* #if defined (REFINEMENT_MERGE_CELLS) && defined (REFINEMENT_SPLIT_CELLS) */

#ifdef REFINEMENT_VOLUME_LIMIT
  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      SphP[i].MinNgbVolume = MAX_REAL_NUMBER;

      int q = SphP[i].first_connection;
      while(q >= 0)
        {
          int dp       = DC[q].dp_index;
          int particle = Mesh.DP[dp].index;

          if(particle < 0)
            {
              if(q == SphP[i].last_connection)
                break;

              q = DC[q].next;
              continue;
            }

          if(particle >= Tp->NumGas && Mesh.DP[dp].task == D->ThisTask)
            particle -= Tp->NumGas;

          double Volume;
          if(DC[q].task == D->ThisTask)
            Volume = SphP[particle].Volume;
          else
            {
              Volume = PrimExch[particle].Volume;
            }

          if(Volume < SphP[i].MinNgbVolume)
            SphP[i].MinNgbVolume = Volume;

          if(q == SphP[i].last_connection)
            break;

          q = DC[q].next;
        }
    }
#endif /* #ifdef REFINEMENT_VOLUME_LIMIT */

  TIMER_STOP(CPU_REFINE);
}

/*! \brief Cleans up after refinement.
 *
 *  Frees memory allocated by refinement_prepare().
 *
 *  \return void
 */
void voronoi::refinement_cleanup()
{
#if defined(REFINEMENT_MERGE_CELLS) && defined(REFINEMENT_SPLIT_CELLS)
  Mem.myfree_movable(FlagDoNotRefine);
#endif /* #if defined (REFINEMENT_MERGE_CELLS) && defined (REFINEMENT_SPLIT_CELLS) */
}

/*! \brief Moves collisionless particle from index old_i to new_i.
 *
 *  Needed if new cell is introduced, as cells have to be at the beginning of
 *  the P array and all other particles have to be located after the last
 *  gas cell. This routine moves not only data in P and SphP, but also updates
 *  the time-bin data consistently.
 *
 *  \param[in] new_i New index of particle in P.
 *  \param[in] old_i Previous index of particle in P.
 *
 *  \return void
 */
void voronoi::move_collisionless_particle(int new_i, int old_i)
{
  particle_data *P        = Tp->P;

  int prev, next, bin;
  TimeBinData *tbData;

  P[new_i] = P[old_i];

  /* (AREPO also copies the SUBFIND data here, from an array that is freed after the group finding: in GADGET-4 these data exist
   * only while the group finder runs, never during the refinement) */

  if(P[old_i].getMass() == 0 && P[old_i].ID.get() == 0)
    return;

  if(P[old_i].getMass() == 0 && P[old_i].getType() == 4)
    return;

  tbData = &Tp->TimeBinsGravity;
  bin    = P[old_i].TimeBinGrav;

  if(Tp->TimeBinSynchronized[bin])
    {
      /* particle is active, need to add it to the list of active particles again
         we assume here, that the new particle at the old index in this list is also active! */
      tbData->ActiveParticleList[tbData->NActiveParticles] = new_i;
      tbData->NActiveParticles++;
    }

  /* now move it in the link list of its timebin
     we only need to change the gravity timebin here */

  tbData->NextInTimeBin[new_i] = tbData->NextInTimeBin[old_i];
  tbData->PrevInTimeBin[new_i] = tbData->PrevInTimeBin[old_i];

  prev = tbData->PrevInTimeBin[old_i];
  next = tbData->NextInTimeBin[old_i];

  if(prev >= 0)
    tbData->NextInTimeBin[prev] = new_i;
  else
    {
      if(tbData->FirstInTimeBin[bin] != old_i)
        Terminate("strange");
      tbData->FirstInTimeBin[bin] = new_i;
    }

  if(next >= 0)
    tbData->PrevInTimeBin[next] = new_i;
  else
    {
      if(tbData->LastInTimeBin[bin] != old_i)
        Terminate("strange");
      tbData->LastInTimeBin[bin] = new_i;
    }
}

/*! \brief Determines the largest particle ID of the simulation.
 *
 *  AREPO: calculate_maxid() in src/init/init.c.
 *
 *  \return void
 */
void voronoi::calculate_maxid(void)
{
  MyIDType maxid = 0;
  for(int i = 0; i < Tp->NumPart; i++)
    if(Tp->P[i].ID.get() > maxid)
      maxid = Tp->P[i].ID.get();

  MyIDType *tmp = (MyIDType *)Mem.mymalloc("tmp", D->NTask * sizeof(MyIDType));

  MPI_Allgather(&maxid, sizeof(MyIDType), MPI_BYTE, tmp, sizeof(MyIDType), MPI_BYTE, D->Communicator);

  for(int i = 0; i < D->NTask; i++)
    if(tmp[i] > maxid)
      maxid = tmp[i];

  All.MaxID = maxid;

  Mem.myfree(tmp);
}

/*! \brief Enlarges the bounding boxes of the tree nodes that contain a new cell.
 *
 *  AREPO: ngb_update_rangebounds() in src/ngbtree/ngbtree.c. In GADGET-4's neighbour tree, the bounding box of a node is
 *  stored as integer offsets from the centre of the node.
 *
 *  \param[in] i Index of the new cell.
 *  \param[in, out] nchanged Number of changed top-level nodes.
 *  \param[out] nodelist Top-level nodes that were changed.
 *  \param[in, out] flag_changed Marks the top-level nodes in nodelist.
 *
 *  \return void
 */
void voronoi::ngb_update_rangebounds(int i, int *nchanged, int *nodelist, char *flag_changed)
{
  int no = Father[i];

  while(no >= 0)
    {
      ngbnode *nop = get_nodep(no);

      if(nop->Ti_Current != All.Ti_Current)
        nop->drift_node(All.Ti_Current, Tp);

      int flag = 0;

      for(int j = 0; j < 3; j++)
        {
          MySignedIntPosType offset = Tp->P[i].IntPos[j] - nop->center[j];

          if(nop->center_offset_min[j] > offset)
            {
              nop->center_offset_min[j] = offset;
              flag                      = 1;
            }

          if(nop->center_offset_max[j] < offset)
            {
              nop->center_offset_max[j] = offset;
              flag                      = 1;
            }
        }

      if(flag == 0)
        break;

      if(no < FirstNonTopLevelNode) /* top-level tree-node reached */
        {
          int top_no = no - MaxPart;

          if(flag_changed[top_no] == 0)
            {
              flag_changed[top_no] = 1;

              nodelist[*nchanged] = no;
              *nchanged           = *nchanged + 1;
            }
          break;
        }

      no = nop->father;
    }
}

/*! \brief Sends the changed bounding boxes of top-level nodes to all ranks.
 *
 *  AREPO: ngb_finish_rangebounds_update() in src/ngbtree/ngbtree.c; written along GADGET-4's ngbtree::finish_vounds_update().
 *
 *  \param[in] nchanged Number of changed top-level nodes.
 *  \param[in] nodelist Top-level nodes that were changed.
 *
 *  \return void
 */
void voronoi::ngb_finish_rangebounds_update(int nchanged, int *nodelist)
{
  struct leafnode_data
  {
    MySignedIntPosType center_offset_min[3];
    MySignedIntPosType center_offset_max[3];
  };

  int *recvcounts = (int *)Mem.mymalloc("recvcounts", sizeof(int) * D->NTask);
  int *recvoffset = (int *)Mem.mymalloc("recvoffset", sizeof(int) * D->NTask);
  int *bytecounts = (int *)Mem.mymalloc("bytecounts", sizeof(int) * D->NTask);
  int *byteoffset = (int *)Mem.mymalloc("byteoffset", sizeof(int) * D->NTask);

  MPI_Allgather(&nchanged, 1, MPI_INT, recvcounts, 1, MPI_INT, D->Communicator);

  for(int task = 0; task < D->NTask; task++)
    bytecounts[task] = recvcounts[task] * sizeof(leafnode_data);

  recvoffset[0] = 0;
  byteoffset[0] = 0;
  for(int task = 1; task < D->NTask; task++)
    {
      recvoffset[task] = recvoffset[task - 1] + recvcounts[task - 1];
      byteoffset[task] = byteoffset[task - 1] + bytecounts[task - 1];
    }

  leafnode_data *loc_leaf_node_data = (leafnode_data *)Mem.mymalloc("loc_leaf_node_data", nchanged * sizeof(leafnode_data));

  for(int i = 0; i < nchanged; i++)
    for(int j = 0; j < 3; j++)
      {
        loc_leaf_node_data[i].center_offset_min[j] = get_nodep(nodelist[i])->center_offset_min[j];
        loc_leaf_node_data[i].center_offset_max[j] = get_nodep(nodelist[i])->center_offset_max[j];
      }

  int tot_nchanged = 0;
  for(int task = 0; task < D->NTask; task++)
    tot_nchanged += recvcounts[task];

  int *tot_nodelist                  = (int *)Mem.mymalloc("tot_nodelist", tot_nchanged * sizeof(int));
  leafnode_data *glob_leaf_node_data = (leafnode_data *)Mem.mymalloc("glob_leaf_node_data", tot_nchanged * sizeof(leafnode_data));

  myMPI_Allgatherv(nodelist, nchanged, MPI_INT, tot_nodelist, recvcounts, recvoffset, MPI_INT, D->Communicator);
  myMPI_Allgatherv(loc_leaf_node_data, bytecounts[D->ThisTask], MPI_BYTE, glob_leaf_node_data, bytecounts, byteoffset, MPI_BYTE,
                   D->Communicator);

  if(TreeSharedMem_ThisTask == 0) /* only one of the shared memory threads needs to update the toplevel tree */
    {
      for(int i = 0; i < tot_nchanged; i++)
        {
          int no = tot_nodelist[i];

          ngbnode *nop = get_nodep(no);

          if(nop->Ti_Current != All.Ti_Current)
            nop->drift_node(All.Ti_Current, Tp);

          for(int j = 0; j < 3; j++)
            {
              nop->center_offset_min[j] = glob_leaf_node_data[i].center_offset_min[j];
              nop->center_offset_max[j] = glob_leaf_node_data[i].center_offset_max[j];
            }

          /* the father nodes have other centres: the box of the changed node is translated into their offsets */
          MyIntPosType range_min[3], range_max[3];
          for(int j = 0; j < 3; j++)
            {
              range_min[j] = nop->center[j] + nop->center_offset_min[j];
              range_max[j] = nop->center[j] + nop->center_offset_max[j];
            }

          no = nop->father;

          while(no >= 0)
            {
              ngbnode *nopf = get_nodep(no);

              if(nopf->Ti_Current != All.Ti_Current)
                nopf->drift_node(All.Ti_Current, Tp);

              int flag = 0;

              for(int j = 0; j < 3; j++)
                {
                  MySignedIntPosType omin = range_min[j] - nopf->center[j];
                  MySignedIntPosType omax = range_max[j] - nopf->center[j];

                  if(nopf->center_offset_min[j] > omin)
                    {
                      nopf->center_offset_min[j] = omin;
                      flag                       = 1;
                    }

                  if(nopf->center_offset_max[j] < omax)
                    {
                      nopf->center_offset_max[j] = omax;
                      flag                       = 1;
                    }
                }

              if(flag == 0)
                break;

              no = nopf->father;
            }
        }
    }

  Mem.myfree(glob_leaf_node_data);
  Mem.myfree(tot_nodelist);
  Mem.myfree(loc_leaf_node_data);
  Mem.myfree(byteoffset);
  Mem.myfree(bytecounts);
  Mem.myfree(recvoffset);
  Mem.myfree(recvcounts);
}

#endif /* #if defined(VORONOI) && (defined(REFINEMENT_SPLIT_CELLS) || defined(REFINEMENT_MERGE_CELLS)) */
