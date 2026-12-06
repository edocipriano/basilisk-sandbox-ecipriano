/**
# Aslam Extrapolations from a VOF field

This test case is similar to [aslam.c](aslam.c). However, instead of
starting from the level set field, we start from a volume fraction
field, which is converted into a level set with *vof_to_ls()*. The
extrapolation region is defined by the volume fraction field: the
field is known only in the full cells ($f = 1$), and it is
extrapolated in the interfacial and gas cells.

The errors are computed with respect to the exact extrapolations of
[aslam.c](aslam.c), in the extrapolated cells within $3\Delta$ from
the interface. They also include the errors of the level set
reconstructed from the VOF field, which defines the normals: the
constant and linear extrapolations keep their first and second order
convergence, while the quadratic extrapolation is limited to about
second order by the accuracy of the reconstructed normals.
*/

#include "grid/multigrid.h"
#include "utils.h"
#include "aslam.h"
#include "view.h"

#define R0 2.

scalar levelset[], u[], f[];

double exact (double x, double y, int degree) {
  double r = sqrt (sq(x) + sq(y)), ct = x/r, st = y/r;
  double xg = R0*ct, yg = R0*st, d = r - R0;
  double u0 = cos(xg)*sin(yg);
  double ur = - sin(xg)*sin(yg)*ct + cos(xg)*cos(yg)*st;
  double urr = - cos(xg)*sin(yg) - 2.*sin(xg)*cos(yg)*st*ct;
  return u0 + (degree > 0 ? d*ur : 0.) + (degree > 1 ? sq(d)/2.*urr : 0.);
}

/**
The field is initialized only in the full cells. */

void initialize (void) {
  foreach()
    u[] = (f[] >= 1.) ? cos(x)*sin(y) : 0.;
}

void band_error (int degree, double * eavg, double * emax) {
  double sum = 0., max = 0.;
  int n = 0;
  foreach (reduction(+:sum) reduction(max:max) reduction(+:n)) {
    double phi = sqrt (sq(x) + sq(y)) - R0;
    if (f[] < 1. && phi <= 3.*Delta) {
      double e = fabs (u[] - exact (x, y, degree));
      sum += e, n++;
      if (e > max)
        max = e;
    }
  }
  *eavg = sum/n, *emax = max;
}

void write_picture (char * name) {
  vertex scalar phi[];
  foreach_vertex()
    phi[] = (u[] + u[-1] + u[0,-1] + u[-1,-1])/4.;
  clear();
  draw_vof ("f", lw = 2.);
  isoline ("phi", n = 20, min = -1.5, max = 1.5);
  squares ("phi", spread = -1);
  box();
  save (name);
}

int main (void) {
  size (2.*pi);
  origin (-pi, -pi);

  char * names[] = {"constant", "linear", "quadratic"};

  for (int degree = 0; degree <= 2; degree++) {
    fprintf (stderr, "# %s, second order scheme\n", names[degree]);
    fprintf (stderr, "# N  E_avg  R_avg  E_max  R_max\n");
    double eavg0 = 0., emax0 = 0.;
    for (int N = 64; N <= 256; N *= 2) {
      init_grid (N);

      /**
      We initialize the volume fraction field and we reconstruct the
      level set field. */

      fraction (f, sq(R0) - sq(x) - sq(y));
      vof_to_ls (f, levelset, imax = 300);

      initialize();
      aslam_extrapolation (u, levelset, degree, cfl = 0.5, nmax = 100,
          c = f, second = true);
      double eavg, emax;
      band_error (degree, &eavg, &emax);
      if (N == 64)
        fprintf (stderr, "%d %.1e - %.1e -\n", N, eavg, emax);
      else
        fprintf (stderr, "%d %.1e %.1f %.1e %.1f\n", N, eavg,
            log(eavg0/eavg)/log(2.), emax, log(emax0/emax)/log(2.));
      eavg0 = eavg, emax0 = emax;

      if (N == 128) {
        initialize();
        aslam_extrapolation (u, levelset, degree, cfl = 0.5, nmax = 1000,
            c = f, second = true);
        char name[80];
        sprintf (name, "%s.png", names[degree]);
        write_picture (name);
      }
    }
    fprintf (stderr, "\n");
  }

  clear();
  draw_vof ("f", lw = 2.);
  squares ("levelset", spread = -1);
  box();
  save ("levelset.png");

  initialize();
  write_picture ("initial.png");
}

/**
## Results

![Level set reconstructed from the VOF field](aslamvof/levelset.png)

![Initial field](aslamvof/initial.png)

![Constant extrapolation](aslamvof/constant.png)

![Linear extrapolation](aslamvof/linear.png)

![Quadratic extrapolation](aslamvof/quadratic.png)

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
