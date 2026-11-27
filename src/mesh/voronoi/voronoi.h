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
 * \file        src/mesh/voronoi/voronoi.h
 * \date        05/2018
 * \brief       Header for Voronoi mesh-construcion
 * \details     Ported to GADGET-4 from AREPO (public version, commit 351aa81), file
 *              src/mesh/voronoi/voronoi.h.
 *
 *              This file holds the data types of the Delaunay/Voronoi construction. It is included by
 *              mesh/mesh.h, after the definition of the face type. AREPO's global variables and function
 *              prototypes of this header become members of class voronoi (mesh/mesh.h); they are added
 *              there together with the code that uses them.
 *
 *              Left out for now: the struct members of AREPO's options DOUBLE_STENCIL and
 *              TETRA_INDEX_IN_FACE (not offered yet), and intersection_list (only used by voronoi_utils.c,
 *              which is not ported). Those of OPTIMIZE_MEMORY_USAGE are ported (M11).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 29.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#ifndef HAVE_H_VORONOI
#define HAVE_H_VORONOI

#include "gadgetconfig.h"

#ifndef ONEDIMS
#include <gmp.h> /* exact geometric predicates; the 1D mesh does not need them */
#endif

#include "../../data/constants.h"
#include "../../data/dtypes.h"

#define STACKSIZE_TETRA 10000
#define MIN_ALLOC_NUMBER 1000
#define ALLOC_INCREASE_FACTOR 1.1
#define ALLOC_DECREASE_FACTOR 0.7
#define MAX_VORONOI_ITERATIONS 500

#define GENTLE_DEREFINE_FACTOR 1.2

#define USEDBITS 52

#if USEDBITS > 31
typedef signed long long int IntegerMapType;
#else
typedef signed long int IntegerMapType;
#endif

#define DOUBLE_to_VORONOIINT(y) ((IntegerMapType)(((*((long long *)&y)) & 0xFFFFFFFFFFFFFllu) >> (52 - USEDBITS)))

/*    Prerequisites for this function:
 *    sizeof(double)==sizeof(unsigned long long)
 *    doubles must be stored according to IEEE 754
 */
static inline IntegerMapType double_to_voronoiint(double d)
{
  union
  {
    double d;
    unsigned long long ull;
  } u;
  u.d = d;
  return (u.ull & 0xFFFFFFFFFFFFFllu) >> (52 - USEDBITS);
}

static inline double mask_voronoi_int(double x)
{
  union
  {
    double d;
    unsigned long long ull;
  } u;
  u.d   = x;
  u.ull = u.ull & (~((1llu << (52 - USEDBITS)) - 1));
  return u.d;
}

#ifndef TWODIMS

#define EDGE_0 1  /* points 0-1 */
#define EDGE_1 2  /* points 0-2 */
#define EDGE_2 4  /* points 0-3 */
#define EDGE_3 8  /* points 1-2 */
#define EDGE_4 16 /* points 1-3 */
#define EDGE_5 32 /* points 2-3 */
#define EDGE_ALL 63

#else /* #ifndef TWODIMS */

#define EDGE_0 1 /* points 1-2 */
#define EDGE_1 2 /* points 0-2 */
#define EDGE_2 4 /* points 0-1 */
#define EDGE_ALL 7

#endif /* #ifndef TWODIMS #else */

#define HSML_INCREASE_FACTOR 1.3

#ifdef TWODIMS /* will only be compiled in 2D case */
#define DIMS 2
#else /* #ifdef TWODIMS */
#define DIMS 3
#endif /*#ifdef TWODIMS #else */

typedef struct
{
  double x, y, z;  // The 3-space position of the point
  MyIDType ID;
  int task;   // The MPI task owning this cell
  int index;  // The hydro quantity index of the cell
  int originalindex, timebin;
  unsigned int image_flags;

#ifndef OPTIMIZE_MEMORY_USAGE
  double xx, yy, zz;
  IntegerMapType ix, iy, iz;
#endif /* #ifndef OPTIMIZE_MEMORY_USAGE */
} point;

typedef struct tetra_data
{
  int p[DIMS + 1];           /*!< oriented tetrahedron points */
  int t[DIMS + 1];           /*!< adjacent tetrahedrons, always opposite to corresponding point */
  unsigned char s[DIMS + 1]; /*!< gives the index of the point in the adjacent tetrahedron that
                                lies opposite to the common face */

  /* Note: if t[0] == -1, the tetrahedron has been deleted */
} tetra;

typedef struct tetra_center_data
{
#ifndef OPTIMIZE_MEMORY_USAGE
  double cx, cy, cz; /*!< describes circumcircle center */
#else                /* #ifndef OPTIMIZE_MEMORY_USAGE */
  MyFloat cx, cy, cz;
#endif               /*#ifndef OPTIMIZE_MEMORY_USAGE */
} tetra_center;

typedef struct tri_data
{
  double p[DIMS + 1][DIMS];
  int owner;
} triangle;

struct list_export_data
{
  unsigned int image_bits;
  int origin, index;
  int nextexport;
};

struct area_list_data
{
  int task, index;
  double darea;
};

struct list_P_data
{
  int firstexport, currentexport;
};

typedef struct connection_data
{
  int task;
  int index;
  int image_flags;
  int next;

  int dp_index; /*!< this seems to be needed always the way voronoi_makeimage is implemented at the moment */
  int vf_index; /*!< index to the corresponding face */
  MyIDType ID;
} connection;

typedef struct individual_alloc_data
{
  double AllocFacNdp;
  double AllocFacNdt;
  double AllocFacNvf;
  double AllocFacNinlist;
  double AllocFacN_DP_Buffer;
  double AllocFacNflux;
  double AllocFacNradinflux;
  double AllocFacNvc;
} mesh_alloc_facs;

typedef struct tessellation_data
{
  int Ndp;    /*!< number of delaunay points */
  int MaxNdp; /*!< maximum number of delaunay points */
  point *DP;  /*!< delaunay points */

  int Ndt;
  int MaxNdt;        /*!< number of delaunary tetrahedra */
  tetra *DT;         /*!< Delaunay tetrahedra */
  tetra_center *DTC; /*!< circumcenters of delaunay tetrahedra */
  char *DTF;

  int Nvf;    /*!< number of Voronoi faces */
  int MaxNvf; /*!< maximum number of Voronoi faces */
  face *VF;   /*!< Voronoi faces */

  mesh_alloc_facs Indi;
} tessellation;

#ifndef ONEDIMS
/* mesh/voronoi/mpz_extension.cc (AREPO: utils/mpz_extension.c) */
void MY_mpz_set_si(mpz_t dest, signed long long int val);
void MY_mpz_mul_si(mpz_t prod, mpz_t mult, signed long long int val);
void MY_mpz_sub_ui(mpz_t prod, mpz_t mult, unsigned long long int val);
#endif

/* quick function to compare a point to the infinity point */
static inline int isInfinity(point *p) { return p->x == MAX_DOUBLE_NUMBER; }

#endif /* HAVE_H_VORONOI */
