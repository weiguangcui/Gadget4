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
 *
 * \file        src/time_integration/timestep_treebased.c
 * \date        05/2018
 * \brief       Algorithm to compute non-local time-step criterion.
 * \details     This is necessary for local time-stepping if material that
 *              would require a short time-step is arriving in cells that
 *              would formally be integrated at a large time-step.
 *              contains functions:
 *                void tree_based_timesteps(void)
 *                int evaluate(...) (AREPO: timestep_evaluate())
 *                void tree_based_timesteps_setsoundspeeds(void)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/time_integration/timestep_treebased.c.
 * GADGET-4 has a tree-based timestep criterion for SPH (time_integration/timestep_treebased.cc). It is not used for
 * cells: it differs from AREPO's in the criterion for opening a node, in the minimum distance and in the cosmological
 * factors, and it is tied to the SPH particle data and to the fetching of tree nodes through shared memory. This file
 * holds AREPO's algorithm instead, so that cells get the same timesteps as in AREPO.
 * - The communication uses GADGET-4's generic_comm pattern (AREPO: generic_comm_helpers2.h); timestep_evaluate() is the
 *   function evaluate() of the communication class.
 * - The walk goes through GADGET-4's neighbour tree. The bounding box of a node comes from the integer coordinates of
 *   its centre and the offsets of the box, the bounds of the fluid velocities from the members fluid_vmin and
 *   fluid_vmax that the nodes have under VORONOI (ngbtree/ngbtree.h).
 * - The distance between two cells is taken from GADGET-4's integer coordinates.
 * - The criterion for opening a node is replaced by a strictly conservative one, and before the walk the velocity
 *   and sound-speed bounds of the tree nodes are updated with the active cells. With AREPO's criterion and bounds
 *   the walk can miss the cell that sets the timestep, depending on the layout of the tree
 *   (documentation/moving_mesh_design.md, section 16). The timestep criterion itself is unchanged.
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 11.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(TREE_BASED_TIMESTEPS)

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/mymalloc.h"
#include "../data/simparticles.h"
#include "../domain/domain.h"
#include "../logs/logs.h"
#include "../logs/timer.h"
#include "../mesh/mesh.h"
#include "../mpi_utils/generic_comm.h"
#include "../mpi_utils/mpi_utils.h"
#include "../system/system.h"
#include "../time_integration/driftfac.h"

/*! \brief Local data structure for collecting particle/cell data that is sent
 *         to other processors if needed.
 */
struct tbtsdata_in : data_in_generic
{
  MyIntPosType IntPos[3];
  MyFloat Vel[3];
  MyFloat Csnd;
  MyFloat cellrad;
  MyFloat CurrentMaxTiStep;
};

/*! \brief Local data structure that holds results acquired on remote
 *         processors.
 */
struct tbtsdata_out
{
  MyFloat CurrentMaxTiStep;
};

class tbtsdata_comm : public generic_comm<tbtsdata_in, tbtsdata_out, voronoi, domain<simparticles>, simparticles>
{
 public:
  typedef generic_comm<tbtsdata_in, tbtsdata_out, voronoi, domain<simparticles>, simparticles> gcomm;
  using gcomm::D;
  using gcomm::Thread;
  using gcomm::Tp;
  using gcomm::Tree;

  /* need to call the base class constructor explicitly */
  tbtsdata_comm(domain<simparticles> *dptr, voronoi *tptr, simparticles *pptr) : gcomm(dptr, tptr, pptr) {}

  /*! \brief Routine that fills the relevant particle/cell data into the input
   *         structure defined above.
   *
   *  \param[out] in Data structure to fill.
   *  \param[in] i Index of particle in P and SphP arrays.
   *
   *  \return void
   */
  void particle2in(tbtsdata_in *in, int i) override
  {
    for(int k = 0; k < 3; k++)
      {
        in->IntPos[k] = Tp->P[i].IntPos[k];
        in->Vel[k]    = Tp->P[i].Vel[k];
      }

    in->Csnd             = Tp->SphP[i].Csnd;
    in->cellrad          = Tree->get_cell_radius(i);
    in->CurrentMaxTiStep = Tp->SphP[i].CurrentMaxTiStep;
  }

  /*! \brief Routine to store or combine result data.
   *
   *  \param[in] out Data to be moved to appropriate variables in global
   *  particle and cell data arrays (P, SphP,...)
   *  \param[in] i Index of particle in P and SphP arrays
   *  \param[in] mode Mode of function: local particles or information that was
   *  communicated from other tasks and has to be added locally?
   *
   *  \return void
   */
  void out2particle(tbtsdata_out *out, int i, int mode) override
  {
    if(mode == MODE_LOCAL_PARTICLES) /* initial store */
      {
        Tp->SphP[i].CurrentMaxTiStep = out->CurrentMaxTiStep;
      }
    else /* combine */
      {
        if(Tp->SphP[i].CurrentMaxTiStep > out->CurrentMaxTiStep)
          Tp->SphP[i].CurrentMaxTiStep = out->CurrentMaxTiStep;
      }
  }

  /*! \brief The 'core' of the tree-based timestep computation.
   *
   *  A target particle is specified which may either be local, or reside in the
   *  communication buffer. AREPO: timestep_evaluate().
   *
   *  \param[in] target Index of particle/cell.
   *  \param[in] mode Flag if it operates on local or imported data.
   *  \param[in] thread_id ID of thread.
   *  \param[in] action Not used.
   *  \param[in] target_data Data of the particle/cell.
   *  \param[in] numnodes Number of tree nodes to start from.
   *  \param[in] firstnode The tree nodes to start from (imported data).
   *  \param[out] out Result.
   *
   *  \return cost, i.e. number of nodes that had to be opened.
   */
  int evaluate(int target, int mode, int thread_id, int action, tbtsdata_in *target_data, int numnodes, node_info *firstnode,
               tbtsdata_out &out) override
  {
    particle_data *P        = Tp->P;
    sph_particle_data *SphP = Tp->SphP;

    int k, cost = 0;
    double dxp, dxm, dyp, dym, dzp, dzm, pos_m[3], pos_p[3];
    int no, p;
    ngbnode *current;
    double dx, dy, dz, dist, csnd, cellrad;

    MyIntPosType *intpos = target_data->IntPos;
    MyFloat *vel         = target_data->Vel;
    csnd                 = target_data->Csnd;
    cellrad              = target_data->cellrad;

    double pos[3];
    Tp->intpos_to_pos(intpos, pos);

    out.CurrentMaxTiStep = target_data->CurrentMaxTiStep;

    pos_m[0] = pos[0] - Tree->boxSize_X;
    pos_p[0] = pos[0] + Tree->boxSize_X;
    pos_m[1] = pos[1] - Tree->boxSize_Y;
    pos_p[1] = pos[1] + Tree->boxSize_Y;
    pos_m[2] = pos[2] - Tree->boxSize_Z;
    pos_p[2] = pos[2] + Tree->boxSize_Z;

    /* Now start the actual tree-walk computation for this particle */

    for(k = 0; k < numnodes; k++)
      {
        if(mode == MODE_LOCAL_PARTICLES)
          {
            no = Tree->MaxPart; /* root node */
          }
        else
          {
            no = firstnode[k].Node;
            no = Tree->get_nodep(no)->nextnode; /* open it */
          }

        while(no >= 0)
          {
            cost++;

            if(no < Tree->MaxPart) /* single particle */
              {
                p  = no;
                no = Tree->Nextnode[no];

                if(P[p].getType() > 0)
                  continue;

                if(P[p].getMass() == 0 && P[p].ID.get() == 0) /* skip eliminated cells */
                  continue;

                if(P[p].get_Ti_Current() != All.Ti_Current)
                  {
                    Tp->drift_particle(&P[p], &SphP[p], All.Ti_Current);
                  }

                double dxyz[3];
                Tp->nearest_image_intpos_to_pos(P[p].IntPos, intpos, dxyz); /* converts the integer distance to floating point */

                dx = dxyz[0];
                dy = dxyz[1];
                dz = dxyz[2];

                dist = sqrt(dx * dx + dy * dy + dz * dz);

                if(dist > 0)
                  {
                    double vsig = csnd + SphP[p].Csnd -
                                  ((P[p].Vel[0] - vel[0]) * dx + (P[p].Vel[1] - vel[1]) * dy + (P[p].Vel[2] - vel[2]) * dz) / dist;

                    if(vsig > 0)
                      {
                        dist += cellrad; /* take one cell radius as minimum distance in order to protect against unreasonably small
                                            steps if two mesh-generating points are extremely close */
                        if(out.CurrentMaxTiStep > dist / vsig)
                          out.CurrentMaxTiStep = dist / vsig;
                      }
                  }
              }
            else if(no < Tree->MaxPart + Tree->MaxNodes) /* internal  */
              {
                if(mode == MODE_IMPORTED_PARTICLES)
                  {
                    if(no < Tree->FirstNonTopLevelNode) /* we reached a top-level node again, which means that we are done with the
                                                           branch */
                      break;
                  }

                current = Tree->get_nodep(no);

                int nosaved = no;

                /* GADGET-4: the root node is always opened (its full node length can't be stored in the integer type) */
                if(current->level > LEVEL_ALWAYS_OPEN)
                  {
                    if(current->not_empty == 0) /* GADGET-4: a node without cells */
                      {
                        no = current->sibling;
                        continue;
                      }

                    if(current->Ti_Current != All.Ti_Current)
                      {
                        current->drift_node(All.Ti_Current, Tp);
                      }

                    /* GADGET-4: the bounding box of the particles of the node (AREPO: range_min, range_max) */
                    double range_min[3], range_max[3];

                    for(int i = 0; i < 3; i++)
                      {
#ifdef RANDOMIZE_DOMAINCENTER
                        /* without the random shift of the box, as intpos_to_pos() gives the position of the target (see
                         * ngb_treefind_ghost_search()) */
                        double center = ((MyIntPosType)(current->center[i] - Tp->CurrentShiftVector[i])) * Tp->FacIntToCoord;
#else
                        double center = current->center[i] * Tp->FacIntToCoord;
#endif

                        range_min[i] = center + current->center_offset_min[i] * Tp->FacIntToCoord;
                        range_max[i] = center + current->center_offset_max[i] * Tp->FacIntToCoord;
                      }

                    if(pos[0] > range_max[0] && pos_m[0] < range_min[0])
                      {
                        dxp = pos[0] - range_max[0];
                        dxm = pos_m[0] - range_min[0]; /* negative */
                      }
                    else if(pos_p[0] > range_max[0] && pos[0] < range_min[0])
                      {
                        dxp = pos_p[0] - range_max[0];
                        dxm = pos[0] - range_min[0]; /* negative */
                      }
                    else
                      dxp = dxm = 0;

                    if(pos[1] > range_max[1] && pos_m[1] < range_min[1])
                      {
                        dyp = pos[1] - range_max[1];
                        dym = pos_m[1] - range_min[1]; /* negative */
                      }
                    else if(pos_p[1] > range_max[1] && pos[1] < range_min[1])
                      {
                        dyp = pos_p[1] - range_max[1];
                        dym = pos[1] - range_min[1]; /* negative */
                      }
                    else
                      dyp = dym = 0;

                    if(pos[2] > range_max[2] && pos_m[2] < range_min[2])
                      {
                        dzp = pos[2] - range_max[2];
                        dzm = pos_m[2] - range_min[2]; /* negative */
                      }
                    else if(pos_p[2] > range_max[2] && pos[2] < range_min[2])
                      {
                        dzp = pos_p[2] - range_max[2];
                        dzm = pos[2] - range_min[2]; /* negative */
                      }
                    else
                      dzp = dzm = 0;

                    /* GADGET-4: the node is discarded only if none of its cells can lower the timestep. A cell j in the node
                     * lowers it if (dist_ij + cellrad) / vsig_ij < CurrentMaxTiStep. Here dist_ij is not smaller than the
                     * distance of the target from the bounding box of the node, and vsig_ij is not larger than csnd + MaxCsnd
                     * plus the largest velocity difference to a cell in the node.
                     *
                     * AREPO tests the three dimensions separately, each with the velocity bound of that dimension only
                     * ("flag >= 3"). That test can discard a node with a cell that approaches the target diagonally and
                     * would have set the timestep; whether this happens depends on how the cells are grouped into nodes,
                     * and so on the number of MPI ranks (documentation/moving_mesh_design.md, section 16). */
                    double dbox2 = 0, dvmax2 = 0;

                    double gap[3] = {dxp < -dxm ? dxp : -dxm, dyp < -dym ? dyp : -dym, dzp < -dzm ? dzp : -dzm};

                    for(int i = 0; i < 3; i++)
                      {
                        dbox2 += gap[i] * gap[i];

                        double dv1 = fabs(current->fluid_vmax[i] - vel[i]);
                        double dv2 = fabs(current->fluid_vmin[i] - vel[i]);
                        double dv  = dv1 > dv2 ? dv1 : dv2;

                        dvmax2 += dv * dv;
                      }

                    double vsig = csnd + current->MaxCsnd + sqrt(dvmax2);

                    if(sqrt(dbox2) + cellrad >= out.CurrentMaxTiStep * vsig)
                      {
                        /* in this case the node can be discarded */
                        no = current->sibling;
                        continue;
                      }
                  }

                /* need to open */

                /* GADGET-4: a top-level leaf of another rank that shares the memory with this rank is linked directly to the
                 * branch of that rank, instead of to a pseudo particle. The mesh code does not read the memory of other
                 * ranks: the walk is exported, as for a pseudo particle. */
                p = current->nextnode;

                if(p < Tree->MaxPart || (p >= Tree->FirstNonTopLevelNode && p < Tree->MaxPart + Tree->MaxNodes))
                  {
                    if(current->nextnode_shmrank != Tree->TreeSharedMem_ThisTask)
                      {
                        if(mode == MODE_IMPORTED_PARTICLES)
                          Terminate("mode == 1");

                        int task = D->ThisTask + current->nextnode_shmrank - Tree->TreeSharedMem_ThisTask;

                        if(target >= 0) /* if no target is given, export will not occur */
                          Tree->tree_export_node_threads_by_task_and_node(task, nosaved, target, &Thread);

                        no = current->sibling;
                        continue;
                      }
                  }

                no = current->nextnode;
                continue;
              }
            else if(no >= Tree->ImportedNodeOffset) /* point from imported nodelist */
              {
                Terminate("do not expect imported points here");
              }
            else /* pseudo particle */
              {
                /* GADGET-4: a top-level leaf without particles holds a pseudo particle also on the rank that it belongs to,
                 * so that an imported walk can arrive here (AREPO stops in this case); there is nothing to do then */
                if(mode == MODE_LOCAL_PARTICLES)
                  if(target >= 0) /* if no target is given, export will not occur */
                    Tree->tree_export_node_threads(no, target, &Thread);

                no = Tree->Nextnode[no - Tree->MaxNodes];
                continue;
              }
          }
      }

    return cost;
  }
};

/*! \brief Main function to call tree-based timesteps.
 *
 *  This function is called in sim::find_hydro_timesteps() and sim::find_global_timesteps() (time_integration/timestep.cc;
 *  AREPO: find_timesteps_without_gravity()).
 *
 *  \return void
 */
void voronoi::tree_based_timesteps(void)
{
  if(Tp->TotNumGas == 0)
    return;

  TIMER_START(CPU_TREE_TIMESTEPS);

  particle_data *P = Tp->P;

  tree_based_timesteps_setsoundspeeds();

  /* GADGET-4: the bounds of the fluid velocities and of the sound speeds in the tree nodes are brought up to date with
   * the cells that were just updated: the criterion for opening a node needs bounds that hold for the present state of
   * the cells. (AREPO uses the bounds of the last tree construction or of the previous step.) */
  update_velocities();

  double t0 = Logs.second();

  /* AREPO: the loop of kernel_local() */
  int *TargetList = (int *)Mem.mymalloc("TargetList", Tp->TimeBinsHydro.NActiveParticles * sizeof(int));
  int ntargets    = 0;

  for(int idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      int i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      if(P[i].getMass() == 0 && P[i].ID.get() == 0)
        continue;

      TargetList[ntargets++] = i;
    }

  tbtsdata_comm commpattern{D, this, Tp};

  commpattern.execute(ntargets, TargetList, MODE_DEFAULT);

  Mem.myfree(TargetList);

  double t1 = Logs.second();

  D->mpi_printf("TIMESTEPS: timestep-treewalk: sec=%g\n", Logs.timediff(t0, t1));

  TIMER_STOP(CPU_TREE_TIMESTEPS);
}

/*! \brief Sets local sound speed and time-step limits from local conditions.
 *
 *  This is a sort of initialization of the tree-based time-steps algorithm.
 *
 *  \return void
 */
void voronoi::tree_based_timesteps_setsoundspeeds(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int idx, i;
  double rad, csnd;
  double hubble_a, atime;

  if(All.ComovingIntegrationOn)
    {
      hubble_a = Driftfac.hubble_function(All.Time);
      atime    = All.Time;
    }
  else
    hubble_a = atime = 1;

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      csnd = get_sound_speed(i);

      if(csnd <= 1.0e-30)
        csnd = 1.0e-30;

      SphP[i].Csnd = csnd;

      rad = get_cell_radius(i);

#ifdef VORONOI_STATIC_MESH
      csnd += sqrt(P[i].Vel[0] * P[i].Vel[0] + P[i].Vel[1] * P[i].Vel[1] + P[i].Vel[2] * P[i].Vel[2]) / All.cf_atime;
#else  /* #ifdef VORONOI_STATIC_MESH */
      csnd += sqrt((P[i].Vel[0] - SphP[i].VelVertex[0]) * (P[i].Vel[0] - SphP[i].VelVertex[0]) +
                   (P[i].Vel[1] - SphP[i].VelVertex[1]) * (P[i].Vel[1] - SphP[i].VelVertex[1]) +
                   (P[i].Vel[2] - SphP[i].VelVertex[2]) * (P[i].Vel[2] - SphP[i].VelVertex[2])) /
              All.cf_atime;
#endif /* #ifdef VORONOI_STATIC_MESH #else */

      SphP[i].CurrentMaxTiStep = rad / csnd;

      /* note: for cosmological integration, CurrentMaxTiStep stores  1/a times the maximum allowed physical timestep */

      if(SphP[i].CurrentMaxTiStep >= All.MaxSizeTimestep / (atime * hubble_a) / All.CourantFac)
        SphP[i].CurrentMaxTiStep = All.MaxSizeTimestep / (atime * hubble_a) / All.CourantFac;
    }
}

#endif /* #if defined(VORONOI) && defined(TREE_BASED_TIMESTEPS) */
