/**
# Aslam Extrapolations

This module implements the PDE-based extrapolation methods of
[Aslam (2004)](#aslam2004partial). A field known only in a portion
of the domain is extended along the normal to the boundary of this
region, using a polynomial of arbitrary degree: constant, linear,
quadratic, and so on.

The three extrapolations of the paper share the same PDE. They differ
only in the source term, which is the (extrapolated) normal derivative
of the field. Therefore, a single solver is applied recursively, from
the highest normal derivative down to the field itself.

These methods are expensive if the PDE is solved to steady state.
However, most of the time they are used just for a few steps, in
order to extend the field for a few cells across the interface,
without covering the whole domain.
*/

#ifndef ASLAM_H
#define ASLAM_H

#include "mapregion.h"
#include "redistance.h"
#include "fractions.h"

void vof_to_ls (scalar f, scalar ls, int imax = 3) {
#if 0
  double weight = 0.1;
  foreach()
    if (f[] > 1e-6 && f[] < 1. - 1e-6) {
      coord n = interface_normal (point, f);
      normalize (&n);
      double alpha = plane_alpha (f[], n);
      ls[] = (1. - weight)*ls[] + weight*Delta*alpha;
      ls[] *= -1;
    }

  redistance (ls, imax = imax);
#endif
  double deltamin = L0/(1 << grid->maxdepth);
  foreach()
    ls[] = -(2.*f[] - 1.)*deltamin*0.75;
#if TREE
  restriction({ls});
#endif
  redistance (ls, imax);
}

/**
## The extrapolation PDE

Given a level set field $\phi$, such that $\phi \leq 0$ is the region
where $u$ is known and $\phi > 0$ is the region where it must be
extrapolated, all the extrapolations of
[Aslam (2004)](#aslam2004partial) solve, up to steady state, the PDE

$$
\dfrac{\partial u}{\partial t}
+ H(\phi)\left(\hat{\mathbf{n}}\cdot\nabla u - s\right) = 0
$$

where $\hat{\mathbf{n}} = \nabla\phi/|\nabla\phi|$ is the unit normal,
$s$ is a source term, and $H(\phi)$ is the Heaviside function

$$
H(\phi) =
\begin{cases}
  1 & \text{if } \phi > 0,\\
  0 & \text{if } \phi \leq 0,
\end{cases}
$$

which leaves the known values of $u$ untouched. At steady state,
$\hat{\mathbf{n}}\cdot\nabla u = s$ in the extrapolation region:
$u$ is constant along the normal if $s = 0$, and it has the
prescribed normal derivative otherwise.

The pseudo-time step is local, $\Delta t = \text{CFL}\,\Delta$, since
only the steady state matters. The function *aslam_rate()* computes
the right-hand side $-H(\hat{\mathbf{n}}\cdot\nabla u - s)$ using an
upwind discretization of the gradient, either first order or second
order with a MinMod limiter (as in the paper).
*/

static inline double aslam_minmod (double a, double b) {
  return a*b <= 0. ? 0. : (fabs (a) < fabs (b) ? a : b);
}

static void aslam_rate (scalar u, scalar H, vector n, (const) scalar s,
    scalar du, bool second)
{

  /**
  With the second order scheme, *d2* stores the second derivatives
  used by the MinMod limiter. At the domain boundaries the normal
  component of a vector is antisymmetric, so the limiter vanishes and
  the scheme falls back to first order. */

  vector d2[];
  if (second)
    foreach()
      foreach_dimension()
        d2.x[] = (u[1] - 2.*u[] + u[-1])/sq(Delta);

  foreach() {
    double ngu = 0.;
    foreach_dimension() {
      double gu;
      if (second)
        gu = (n.x[] <= 0.) ?
          (u[1] - u[])/Delta - 0.5*Delta*aslam_minmod (d2.x[], d2.x[1]) :
          (u[] - u[-1])/Delta + 0.5*Delta*aslam_minmod (d2.x[-1], d2.x[]);
      else
        gu = (n.x[] <= 0.) ? (u[1] - u[])/Delta : (u[] - u[-1])/Delta;
      ngu += n.x[]*gu;
    }
    du[] = -H[]*(ngu - s[]);
  }
}

/**
The function *aslam_solve()* advances the PDE for *nmax* pseudo-time
steps, using the explicit Euler method with the first order scheme,
or the second order TVD Runge-Kutta method with the second order
scheme. */

static void aslam_solve (scalar u, scalar H, vector n, (const) scalar s,
    double cfl, int nmax, bool second)
{
  scalar du[];
  if (!second) {
    for (int ts = 0; ts < nmax; ts++) {
      aslam_rate (u, H, n, s, du, false);
      foreach()
        u[] += cfl*Delta*du[];
    }
  }
  else {
    scalar u0[];
    for (int ts = 0; ts < nmax; ts++) {
      foreach()
        u0[] = u[];
      aslam_rate (u, H, n, s, du, true);
      foreach()
        u[] += cfl*Delta*du[];
      aslam_rate (u, H, n, s, du, true);
      foreach()
        u[] = 0.5*(u0[] + u[] + cfl*Delta*du[]);
    }
  }
}

/**
## Recursive extrapolation

The extrapolation of degree $k$ follows the pattern of the paper
(sections 2.2–2.4). The normal derivative
$u_n = \hat{\mathbf{n}}\cdot\nabla u$ is computed in the region where
$u$ is known, using centered differences. It is then extrapolated
with degree $k-1$, by a recursive call. Finally, $u$ is extrapolated
solving the PDE with source $s = u_n$. The recursion ends with the
constant extrapolation ($k=0$), whose source is the user-defined
source term (zero by default).

For example, the quadratic extrapolation ($k=2$) computes $u_n$ and
$u_{nn} = \hat{\mathbf{n}}\cdot\nabla u_n$, then it solves:

$$
\begin{aligned}
&\partial_t u_{nn} + H_2\,\hat{\mathbf{n}}\cdot\nabla u_{nn} = 0\\
&\partial_t u_n + H_1\left(\hat{\mathbf{n}}\cdot\nabla u_n - u_{nn}\right) = 0\\
&\partial_t u + H_0\left(\hat{\mathbf{n}}\cdot\nabla u - u_n\right) = 0
\end{aligned}
$$

A centered derivative is not valid in the cells next to the
extrapolation region, since its stencil uses unknown values.
Therefore, the Heaviside function $H_{k+1}$ of each derivative is
the Heaviside function $H_k$ dilated by one cell, which corresponds
to the $H(\phi + \Delta)$ and $H(\phi + \sqrt{2}\Delta)$ used in the
paper. Using the dilation instead of the level set, the same
procedure works with a region defined by a volume fraction field. */

static void aslam_dilate (scalar H, scalar Hd) {
  foreach() {
    bool on = H[] > 0.;
    foreach_dimension()
      on = on || H[-1] > 0. || H[1] > 0.;
    Hd[] = on ? 1. : 0.;
  }
}

static void aslam_recursive (scalar u, scalar H, vector n, (const) scalar s,
    int degree, double cfl, int nmax, bool second)
{
  if (degree > 0) {
    scalar un[], Hn[];
    foreach() {
      un[] = 0.;
      foreach_dimension()
        un[] += n.x[]*(u[1] - u[-1])/(2.*Delta);
    }
    aslam_dilate (H, Hn);
    aslam_recursive (un, Hn, n, s, degree - 1, cfl, nmax, second);
    aslam_solve (u, H, n, un, cfl, nmax, second);
  }
  else
    aslam_solve (u, H, n, s, cfl, nmax, second);
}

/**
## User interface

The function *aslam_extrapolation()* extrapolates the field *f* from
the region $\phi \leq 0$ to the region $\phi > 0$, with a polynomial
of degree *degree* along the normal. If *inverse* is true, the roles
of the two regions are exchanged.

If a volume fraction field *c* is given, the extrapolation region is
instead defined by [mapregion()](mapregion.h): the cells with $c < 1$
(or $c > 0$ if *inverse*), possibly including *nl* layers of full
cells, and excluding the interfacial cells if *nointerface* is true.
The level set is still used for the normals.

The source term *s* is the normal derivative of the highest normal
derivative of *f* in the extrapolation region (zero by default). With
*degree = 0* it is the normal derivative of *f* itself.

*nmax* is the number of pseudo-time steps of each PDE: about $10$
steps per cell of the band to fill with *cfl = 0.5*. *second*
selects the second order upwind scheme with second order Runge-Kutta
of the paper, instead of the default first order upwind scheme with
explicit Euler.
*/

trace
void aslam_extrapolation (
    scalar f,                   // field to extrapolate
    scalar ls,                  // level set field
    int degree = 0,             // 0 constant, 1 linear, 2 quadratic, ...
    double cfl = 0.5,           // CFL number
    int nmax = 10,              // number of pseudo-time steps per PDE
    (const) scalar s = {-1},    // source term, default zero
    (const) scalar c = {-1},    // vof field, optional
    int nl = 0,                 // from which layer of cells (optional, min=0, max=2)
    int nointerface = 0,        // remove the interface from the heaviside (default false)
    int inverse = 0,            // extrapolate toward ls < 0 (or toward c = 1)
    double tol = 1e-10,         // tolerance which defines the interface
    bool second = false         // second order scheme (default first order)
)
{
  scalar H[];
  vector n[];

  if (s.i < 0)
    s = zeroc;

  /**
  We compute the normals from the gradient of the level set. They
  point toward the extrapolation region. */

  gradients ({ls}, {n});

  foreach() {
    double maggf = 0.;
    foreach_dimension()
      maggf += sq (n.x[]);
    maggf = sqrt (maggf);
    foreach_dimension()
      n.x[] /= inverse ? -(maggf + 1.e-10) : (maggf + 1.e-10);
  }

  /**
  We compute the Heaviside function $H$, which is non-null in the
  region where the field must be extrapolated. */

  if (c.i >= 0)
    mapregion (H, c, nl = nl, nointerface = nointerface, inverse = inverse,
        tol = tol);
  else
    foreach()
      H[] = ((inverse ? -ls[] : ls[]) <= 0.) ? 0. : 1.;

  aslam_recursive (f, H, n, s, degree, cfl, nmax, second);
}

/**
The constant, linear, and quadratic extrapolations are the
corresponding special cases. */

void constant_extrapolation (
    scalar f, scalar ls, double cfl = 0.5, int nmax = 10,
    (const) scalar s = {-1}, (const) scalar c = {-1}, int nl = 0,
    int nointerface = 0, int inverse = 0, double tol = 1e-10,
    bool second = false)
{
  aslam_extrapolation (f, ls, 0, cfl, nmax, s, c, nl, nointerface, inverse,
      tol, second);
}

void linear_extrapolation (
    scalar f, scalar ls, double cfl = 0.5, int nmax = 10,
    (const) scalar s = {-1}, (const) scalar c = {-1}, int nl = 0,
    int nointerface = 0, int inverse = 0, double tol = 1e-10,
    bool second = false)
{
  aslam_extrapolation (f, ls, 1, cfl, nmax, s, c, nl, nointerface, inverse,
      tol, second);
}

void quadratic_extrapolation (
    scalar f, scalar ls, double cfl = 0.5, int nmax = 10,
    (const) scalar s = {-1}, (const) scalar c = {-1}, int nl = 0,
    int nointerface = 0, int inverse = 0, double tol = 1e-10,
    bool second = false)
{
  aslam_extrapolation (f, ls, 2, cfl, nmax, s, c, nl, nointerface, inverse,
      tol, second);
}

#endif

/**
## References

~~~bib
@article{aslam2004partial,
  title={A partial differential equation approach to multidimensional extrapolation},
  author={Aslam, Tariq D},
  journal={Journal of Computational Physics},
  volume={193},
  number={1},
  pages={349--355},
  year={2004},
  publisher={Elsevier}
}
~~~
*/
