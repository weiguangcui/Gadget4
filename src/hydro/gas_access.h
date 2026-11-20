/*******************************************************************************
 * \copyright   This file is part of the GADGET4 N-body/SPH code developed
 * \copyright   by Volker Springel. Copyright (C) 2014-2020 by Volker Springel
 * \copyright   (vspringel@mpa-garching.mpg.de) and all contributing authors.
 *******************************************************************************/

/*! \file gas_access.h
 *
 *  \brief solver-neutral access to gas elements (SPH particles or Voronoi cells) for baryon models
 *
 *  New in GADGET-4's moving-mesh port (documentation/moving_mesh_design.md, section 13.1). A baryon model (cooling,
 *  star formation, feedback, ...) that reads and changes gas only through these functions runs with SPH and with the
 *  moving mesh (VORONOI). With SPH they act on the entropy, with the mesh on the specific internal energy and on the
 *  conserved variables of the cell (mass, momentum, total energy, advected scalars), which they keep consistent with
 *  the primitive ones.
 *
 *  Units are those of the code: comoving density, specific internal energy per unit mass (as returned by
 *  simparticles::get_utherm_from_entropy()), velocities and momenta in the internal velocity variable (P.Vel).
 *
 *  GADGET-4's cooling and star-formation module uses the underlying functions of simparticles and of the gas structure
 *  directly (get_utherm_from_entropy(), set_entropy_from_utherm(), set_thermodynamic_variables()), which exist in both
 *  builds; the functions here are the same operations under solver-neutral names.
 *
 *  Elements changed outside their own active step (e.g. neighbours of a star that receive feedback): the neighbour tree
 *  keeps bounds of the velocities (and, for cells, of the sound speeds) of the elements in each node, which drifting and
 *  the tree walks rely on. After kicking or heating such elements, all ranks must call gas_update_tree_bounds() with the
 *  list of their changed elements. GADGET-4 has no timestep limiter: a changed element keeps its timestep until its next
 *  active step.
 */

#ifndef GAS_ACCESS_H
#define GAS_ACCESS_H

#include "gadgetconfig.h"

#include <math.h>

#include "../data/simparticles.h"
#include "../ngbtree/ngbtree.h"

/*! specific internal energy of gas element i */
inline double gas_get_utherm(simparticles *Sp, int i) { return Sp->get_utherm_from_entropy(i); }

/*! sets the specific internal energy of gas element i; with the mesh, the total energy of the cell changes by the
 *  same amount (as in AREPO's cooling); pressure and sound speed are updated */
inline void gas_set_utherm(simparticles *Sp, int i, double utherm)
{
  Sp->set_entropy_from_utherm(utherm, i);
  Sp->SphP[i].set_thermodynamic_variables();
#ifdef VORONOI
  Sp->SphP[i].Csnd = Sp->SphP[i].get_sound_speed(); /* (in SPH, set_thermodynamic_variables() sets it) */
#endif
}

/*! adds du to the specific internal energy of gas element i */
inline void gas_add_utherm(simparticles *Sp, int i, double du) { gas_set_utherm(Sp, i, gas_get_utherm(Sp, i) + du); }

/*! (comoving) density of gas element i */
inline double gas_get_density(simparticles *Sp, int i) { return Sp->SphP[i].Density; }

/*! pressure of gas element i */
inline double gas_get_pressure(simparticles *Sp, int i) { return Sp->SphP[i].Pressure; }

/*! sound speed of gas element i */
inline double gas_get_sound_speed(simparticles *Sp, int i) { return Sp->SphP[i].get_sound_speed(); }

/*! size of gas element i: the smoothing length in SPH, the radius of a sphere with the volume of the cell on the mesh
 *  (the field Hsml of a cell is the search radius of the mesh construction, not a size; design section 7) */
inline double gas_get_size(simparticles *Sp, int i)
{
#ifdef VORONOI
  return Sp->SphP[i].get_cell_radius();
#else
  return Sp->SphP[i].get_Hsml();
#endif
}

/*! removes the fraction 1 - fac of the mass of gas element i (0 <= fac <= 1), e.g. for a spawned star or wind particle.
 *  The element keeps its velocity, specific energy and scalars per unit mass; with the mesh, momentum, total energy and
 *  the conserved scalars are scaled with the mass (as in AREPO's spawn_star_from_cell()). */
inline void gas_scale_mass(simparticles *Sp, int i, double fac)
{
#ifdef VORONOI
  Sp->scale_conserved_variables_of_cell(i, fac);
#endif
  Sp->P[i].setMass(fac * Sp->P[i].getMass());
}

/*! adds the momentum dp (mass times internal velocity variable) to gas element i, e.g. a kick by feedback. With the mesh,
 *  the kinetic part of the total energy of the cell changes accordingly (so that the specific internal energy derived
 *  at the next update of the primitive variables is unchanged), and the primitive velocity changes by dp / m. */
inline void gas_add_momentum(simparticles *Sp, int i, const double dp[3])
{
  double m = Sp->P[i].getMass();

  if(m <= 0)
    return;

#ifdef VORONOI
  double ekin_old = 0, ekin_new = 0;

  for(int k = 0; k < 3; k++)
    {
      ekin_old += Sp->SphP[i].Momentum[k] * Sp->SphP[i].Momentum[k];
      Sp->SphP[i].Momentum[k] += dp[k];
      ekin_new += Sp->SphP[i].Momentum[k] * Sp->SphP[i].Momentum[k];
      Sp->P[i].Vel[k] += dp[k] / m;
      Sp->SphP[i].VelPred[k] = Sp->P[i].Vel[k];
    }

  Sp->SphP[i].Energy += 0.5 * (ekin_new - ekin_old) / m;
#else
  for(int k = 0; k < 3; k++)
    {
      Sp->P[i].Vel[k] += dp[k] / m;
      Sp->SphP[i].VelPred[k] += dp[k] / m;
    }
#endif
}

/*! brings the velocity and sound-speed bounds of the neighbour tree up to date for the n gas elements in list (indices on
 *  this rank) that were changed outside their own active step; collective: all ranks must call it */
inline void gas_update_tree_bounds(ngbtree *Tree, int n, const int *list) { Tree->update_velocities_of_list(n, list); }

#endif
