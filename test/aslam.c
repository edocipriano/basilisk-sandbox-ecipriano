/**
# Aslam Extrapolations

We reproduce the test case of [Aslam (2004)](#aslam2004partial), using
the constant, linear, and quadratic extrapolations defined in
[aslam.h](../src/aslam.h). The domain is $(-\pi,\pi)\times(-\pi,\pi)$,
with the level set function $\phi = \sqrt{x^2 + y^2} - 2$. The field
*u* is known only inside the circle, and it must be extrapolated
outside:

$$
u =
\begin{cases}
  0 & \text{if } \phi > 0,\\
  \cos(x)\sin(y) & \text{if } \phi \leq 0.
\end{cases}
$$

Since the normals are radial, the exact extrapolations are known.
Calling $\mathbf{x}_\Gamma = 2\,\mathbf{x}/|\mathbf{x}|$ the projection
of a point on the circle, the extrapolation of degree $k$ is the
Taylor polynomial of $u$ along the radius $r$:

$$
u_k(\mathbf{x}) = \sum_{j=0}^{k}
\dfrac{(r - 2)^j}{j!}\,\partial_r^j u(\mathbf{x}_\Gamma)
$$

We compute the errors in the band of cells $0 < \phi \leq 3\Delta$,
which are the values used in practice (ghost fluid methods, velocity
extensions). These errors are robust to round-off, unlike global sums
of the field, and they should converge with order $k+1$ using the
second order scheme ([Aslam 2004](#aslam2004partial), Tables 1–3).
*/

#include "grid/multigrid.h"
#include "utils.h"
#include "aslam.h"
#include "view.h"

#define R0 2.

scalar levelset[], u[];

/**
Exact solution and its radial derivatives on the circle. */

double exact (double x, double y, int degree) {
  double r = sqrt (sq(x) + sq(y)), ct = x/r, st = y/r;
  double xg = R0*ct, yg = R0*st, d = r - R0;
  double u0 = cos(xg)*sin(yg);
  double ur = - sin(xg)*sin(yg)*ct + cos(xg)*cos(yg)*st;
  double urr = - cos(xg)*sin(yg) - 2.*sin(xg)*cos(yg)*st*ct;
  return u0 + (degree > 0 ? d*ur : 0.) + (degree > 1 ? sq(d)/2.*urr : 0.);
}

void initialize (void) {
  foreach()
    u[] = (levelset[] <= 0.) ? cos(x)*sin(y) : 0.;
}

/**
Average and maximum errors in the band $0 < \phi \leq 3\Delta$. */

void band_error (int degree, double * eavg, double * emax) {
  double sum = 0., max = 0.;
  int n = 0;
  foreach (reduction(+:sum) reduction(max:max) reduction(+:n))
    if (levelset[] > 0. && levelset[] <= 3.*Delta) {
      double e = fabs (u[] - exact (x, y, degree));
      sum += e, n++;
      if (e > max)
        max = e;
    }
  *eavg = sum/n, *emax = max;
}

/**
Picture with the field and its isolines. */

void write_picture (char * name) {
  vertex scalar phi[];
  foreach_vertex()
    phi[] = (u[] + u[-1] + u[0,-1] + u[-1,-1])/4.;
  clear();
  isoline ("levelset", val = 0., lw = 2.);
  isoline ("phi", n = 20, min = -1.5, max = 1.5);
  squares ("phi", spread = -1);
  box();
  save (name);
}

int main (void) {
  size (2.*pi);
  origin (-pi, -pi);

  char * names[] = {"constant", "linear", "quadratic"};

  /**
  We loop over the first order (default) and the second order
  schemes, the three extrapolations, and the grid resolutions. The
  number of pseudo-time steps is large enough to reach steady state
  in the band. */

  for (int second = 0; second <= 1; second++)
    for (int degree = 0; degree <= 2; degree++) {
      fprintf (stderr, "# %s, %s order scheme\n", names[degree],
          second ? "second" : "first");
      fprintf (stderr, "# N  E_avg  R_avg  E_max  R_max\n");
      double eavg0 = 0., emax0 = 0.;
      for (int N = 64; N <= 512; N *= 2) {
        init_grid (N);
        foreach()
          levelset[] = sqrt (sq(x) + sq(y)) - R0;
        initialize();
        aslam_extrapolation (u, levelset, degree, cfl = 0.5, nmax = 100,
            second = second);
        double eavg, emax;
        band_error (degree, &eavg, &emax);
        if (N == 64)
          fprintf (stderr, "%d %.1e - %.1e -\n", N, eavg, emax);
        else
          fprintf (stderr, "%d %.1e %.1f %.1e %.1f\n", N, eavg,
              log(eavg0/eavg)/log(2.), emax, log(emax0/emax)/log(2.));
        eavg0 = eavg, emax0 = emax;

        /**
        The pictures show the solution of the second order scheme
        at steady state in the whole domain. */

        if (second && N == 128) {
          initialize();
          aslam_extrapolation (u, levelset, degree, cfl = 0.5, nmax = 1000,
              second = true);
          char name[80];
          sprintf (name, "%s.png", names[degree]);
          write_picture (name);
        }
      }
      fprintf (stderr, "\n");
    }

  initialize();
  write_picture ("initial.png");
}

/**
## Results

![Initial field](aslam/initial.png)

![Constant extrapolation](aslam/constant.png)

![Linear extrapolation](aslam/linear.png)

![Quadratic extrapolation](aslam/quadratic.png)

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
