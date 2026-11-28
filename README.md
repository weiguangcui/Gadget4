

GADGET-4
========

![](documentation/img/top.jpg)

GADGET-4 is a massively parallel code for N-body/hydrodynamical
cosmological simulations. It is a flexible code that can be applied to
a variety of different types of simulations, offering a number of
sophisticated simulation algorithms.  An account of the numerical
algorithms employed by the code is given in the original code paper,
subsequent publications, and this documentation.

GADGET-4 was written mainly by
[Volker Springel](mailto:vspringel@mpa-garching.mpg.de), with
important contributions and suggestions being made by numerous people,
including [Ruediger Pakmor](mailto:rpakmor@mpa-garching.mpg.de),
[Oliver Zier](mailto:ozier@mpa-garching.mpg.de), and
[Martin Reinecke](mailto:martin@mpa-garching.mpg.de).


Documentation
=============

For documentation of the code as well as the code paper, please refer
to the [code's web-site](https://wwwmpa.mpa-garching.mpg.de/gadget4).


Moving-mesh hydrodynamics (work in progress)
============================================

On the branch `moving-mesh`, AREPO's moving Voronoi-mesh hydrodynamics is
being ported to GADGET-4 as a compile-time alternative to SPH (option
`VORONOI`). At present gas in a periodic box can be simulated in 1D, 2D and
3D, with local timesteps, self-gravity (periodic or open), refinement and
derefinement, passive scalars, ideal MHD, and GADGET-4's cooling and star
formation, in static and comoving coordinates, on any number of MPI ranks;
FoF, SUBFIND, merger trees and light-cones work with gas cells. See [documentation/12_moving_mesh.md](documentation/12_moving_mesh.md)
for usage, status and test results, and
[documentation/moving_mesh_design.md](documentation/moving_mesh_design.md)
for the design.


contributes to Gadget4-Simba
============================

The default Gadget4-Simba branch is set to Gadget4-Simba. Please leave 
the master branch untouched for automatic pulling from Volker's repository.
You are more than velcome to branch your own and make pull request to 
the Gadget4-Simba branch.