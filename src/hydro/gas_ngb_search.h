/*******************************************************************************
 * \copyright   This file is part of the GADGET4 N-body/SPH code developed
 * \copyright   by Volker Springel. Copyright (C) 2014-2020 by Volker Springel
 * \copyright   (vspringel@mpa-garching.mpg.de) and all contributing authors.
 *******************************************************************************/

/*! \file gas_ngb_search.h
 *
 *  \brief generic search for the gas elements within a radius of a point, for SPH particles and Voronoi cells alike
 *
 *  New in GADGET-4's moving-mesh port (documentation/moving_mesh_design.md, section 13.1, item 4). Baryon models need
 *  "the gas elements within radius h of this point" (feedback deposition, accretion, enrichment). This class finds them
 *  with the neighbour tree, which exists in both builds, independently of the SPH density loop; search spheres that
 *  reach into the domain of another MPI rank are sent there with GADGET-4's generic communication pattern.
 *
 *  A model derives from gas_ngb_search<T_in, T_out>, where T_in derives from gas_ngb_in (centre and radius of the
 *  search sphere, plus the model's data) and T_out holds the model's result for one centre, and defines
 *    - particle2in(T_in *in, int i):   fills in the data of search centre i (any particle; its position and radius),
 *    - init_out(T_in *in, T_out &out): sets the result of a centre before neighbours are found,
 *    - interact(T_in *in, T_out &out, int j, const double dx[3], double r):
 *                                      called once for each gas element j within the search radius, on the rank that
 *                                      stores j (j may be changed there, e.g. to deposit energy with gas_access.h); dx is
 *                                      the vector from the centre to j (nearest periodic image) and r its length,
 *    - out2particle(T_out *out, int i, int mode): stores (mode MODE_LOCAL_PARTICLES) or adds (MODE_IMPORTED_PARTICLES)
 *                                      the result of the rank that is done into the data of centre i.
 *  The search is started with run(ncentres, list_of_centres) on all ranks. The neighbour tree must be up to date (it is,
 *  between the synchronization points of the main loop); positions of gas elements and tree nodes are drifted to the
 *  current time as needed. A model that kicks or heats gas elements outside their active step must afterwards call
 *  gas_update_tree_bounds() (gas_access.h).
 */

#ifndef GAS_NGB_SEARCH_H
#define GAS_NGB_SEARCH_H

#include "gadgetconfig.h"

#include <math.h>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/simparticles.h"
#include "../domain/domain.h"
#include "../mpi_utils/generic_comm.h"
#include "../sph/sph.h"
#include "../system/system.h"

/*! data of a search centre; the input structure of a model derives from it */
struct gas_ngb_in : data_in_generic
{
  MyIntPosType IntPos[3]; /*!< centre of the search sphere */
  MyFloat SearchRadius;   /*!< radius of the search sphere */
};

template <typename T_in, typename T_out>
class gas_ngb_search : public generic_comm<T_in, T_out, sph, domain<simparticles>, simparticles>
{
 public:
  typedef generic_comm<T_in, T_out, sph, domain<simparticles>, simparticles> gcomm;
  using gcomm::D;
  using gcomm::Thread;
  using gcomm::Tp;
  using gcomm::Tree;

  gas_ngb_search(domain<simparticles> *dptr, sph *tptr, simparticles *pptr) : gcomm(dptr, tptr, pptr) {}

  /*! sets the result of a search centre before any neighbour is found */
  virtual void init_out(T_in *in, T_out &out) = 0;

  /*! called once for every gas element j on this rank within the search radius */
  virtual void interact(T_in *in, T_out &out, int j, const double dx[3], double r) = 0;

  /*! starts the search for the n search centres in list; collective */
  void run(int n, int *list)
  {
    /* In SPH runs on several shared-memory nodes, the top-level leaves of ranks on other nodes may still point to tree nodes
     * that the last SPH loop fetched. They are reset to pseudo particles, so that the search is exported to those ranks, as
     * the SPH density loop does at its start. */
    Tree->tree_initialize_leaf_node_access_info();
    MPI_Barrier(Tree->TreeSharedMemComm);

    gcomm::execute(n, list, MODE_DEFAULT);
  }

  /*! the tree walk for one search centre, which is either local or imported from another rank */
  int evaluate(int target, int mode, int thread_id, int action, T_in *in, int numnodes, node_info *firstnode, T_out &out) override
  {
    init_out(in, out);

    double h          = in->SearchRadius;
    double h2         = h * h;
    MyIntPosType inth = h * Tp->FacCoordToInt;

    MyIntPosType search_min[3], search_range[3];
    for(int i = 0; i < 3; i++)
      {
        search_min[i]   = in->IntPos[i] - inth;
        search_range[i] = inth + inth;
      }

    int cost = 0;

    for(int k = 0; k < numnodes; k++)
      {
        int no;

        if(mode == MODE_LOCAL_PARTICLES)
          no = Tree->MaxPart; /* root node */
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
                int p = no;
                no    = Tree->Nextnode[no];

                if(Tp->P[p].getType() > 0) /* e.g. a cell or SPH particle that star formation has turned into a star */
                  continue;

                if(Tp->P[p].getMass() == 0 && Tp->P[p].ID.get() == 0) /* swallowed or eliminated */
                  continue;

                if(Tp->P[p].get_Ti_Current() != All.Ti_Current)
                  Tp->drift_particle(&Tp->P[p], &Tp->SphP[p], All.Ti_Current);

                double dx[3];
                Tp->nearest_image_intpos_to_pos(Tp->P[p].IntPos, in->IntPos, dx);

                double r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

                if(r2 < h2)
                  interact(in, out, p, dx, sqrt(r2));
              }
            else if(no < Tree->MaxPart + Tree->MaxNodes) /* internal node */
              {
                if(mode == MODE_IMPORTED_PARTICLES)
                  {
                    if(no < Tree->FirstNonTopLevelNode) /* a top-level node again: this branch is done */
                      break;
                  }

                ngbnode *current = Tree->get_nodep(no);

                int nosaved = no;

                if(current->level > LEVEL_ALWAYS_OPEN) /* the root node is always opened */
                  {
                    if(current->not_empty == 0)
                      {
                        no = current->sibling;
                        continue;
                      }

                    if(current->Ti_Current != All.Ti_Current)
                      current->drift_node(All.Ti_Current, Tp);

                    /* overlap of the bounding box of the node with the cube around the search sphere, as in the SPH density
                     * loop (sph_density_evaluate_particle_node_opening_criterion() in sph/density.cc) */
                    MyIntPosType left[3], right[3];

                    left[0]  = Tp->nearest_image_intpos_to_intpos_X(current->center_offset_min[0] + current->center[0], search_min[0]);
                    right[0] = Tp->nearest_image_intpos_to_intpos_X(current->center_offset_max[0] + current->center[0], search_min[0]);
                    left[1]  = Tp->nearest_image_intpos_to_intpos_Y(current->center_offset_min[1] + current->center[1], search_min[1]);
                    right[1] = Tp->nearest_image_intpos_to_intpos_Y(current->center_offset_max[1] + current->center[1], search_min[1]);
                    left[2]  = Tp->nearest_image_intpos_to_intpos_Z(current->center_offset_min[2] + current->center[2], search_min[2]);
                    right[2] = Tp->nearest_image_intpos_to_intpos_Z(current->center_offset_max[2] + current->center[2], search_min[2]);

                    if((left[0] > search_range[0] && right[0] > left[0]) || (left[1] > search_range[1] && right[1] > left[1]) ||
                       (left[2] > search_range[2] && right[2] > left[2]))
                      {
                        no = current->sibling; /* no overlap: the node is discarded */
                        continue;
                      }
                  }

                /* the node is opened. A top-level leaf of another rank that shares the memory with this rank is linked directly
                 * to the branch of that rank: the search is exported to that rank, as for a pseudo particle. */
                int p = current->nextnode;

                if(p < Tree->MaxPart || (p >= Tree->FirstNonTopLevelNode && p < Tree->MaxPart + Tree->MaxNodes))
                  {
                    if(current->nextnode_shmrank != Tree->TreeSharedMem_ThisTask)
                      {
                        if(mode == MODE_IMPORTED_PARTICLES)
                          Terminate("mode == MODE_IMPORTED_PARTICLES");

                        int task = D->ThisTask + current->nextnode_shmrank - Tree->TreeSharedMem_ThisTask;

                        if(target >= 0)
                          Tree->tree_export_node_threads_by_task_and_node(task, nosaved, target, &Thread);

                        no = current->sibling;
                        continue;
                      }
                  }

                no = current->nextnode;
              }
            else if(no >= Tree->ImportedNodeOffset) /* point from imported nodelist */
              {
                Terminate("do not expect imported points here");
              }
            else /* pseudo particle: a top-level leaf of another rank */
              {
                if(mode == MODE_LOCAL_PARTICLES)
                  if(target >= 0)
                    Tree->tree_export_node_threads(no, target, &Thread);

                no = Tree->Nextnode[no - Tree->MaxNodes];
              }
          }
      }

    return cost;
  }
};

#endif
