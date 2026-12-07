/**
# Aslam Extrapolations of interfacial fields

We apply the constant [Aslam extrapolation](#aslam2004partial) to a
field which is known only in the interfacial cells of a VOF field,
like the velocity jump or the phase change source terms in
[phasechange.h](../src/phasechange.h). The field is extended toward
the gas and toward the liquid phase, using the option *nointerface*,
which keeps the interfacial values unchanged.

The interfacial field is $m = R^2 xy/r^2 = R^2\cos\theta\sin\theta$,
which is constant along the normals of the circle of radius $R$.
Therefore, the exact constant extrapolation is $m$ itself, and we
compute the errors in the bands of $3$ cells on both sides of the
interface. */

#include "grid/multigrid.h"
#include "utils.h"
#include "aslam.h"
#include "view.h"

#define R0 0.4
#define mexact(x,y) (sq(R0)*(x)*(y)/(sq(x) + sq(y)))

/**
We define the volume fraction field `f`, the function that we want to
extrapolate `m`, and the Heaviside function `H` which defines the
extrapolation region (just for visualization). */

scalar f[], m[], H[];

bool interfacial (double f) {
  return f > 1.e-10 && f < 1. - 1.e-10;
}

/**
Average and maximum errors in the band of non-interfacial cells
within $3\Delta$ from the interface, on the side of *phase* (1 for the
liquid, 0 for the gas). */

void band_error (int phase, double * eavg, double * emax) {
  double sum = 0., max = 0.;
  int n = 0;
  foreach (reduction(+:sum) reduction(max:max) reduction(+:n)) {
    double phi = R0 - sqrt (sq(x) + sq(y));
    if (!interfacial (f[]) && fabs (phi) <= 3.*Delta
        && (phi > 0.) == (phase == 1)) {
      double e = fabs (m[] - mexact (x, y));
      sum += e, n++;
      if (e > max)
        max = e;
    }
  }
  *eavg = sum/n, *emax = max;
}

void write_picture (char * name) {
  clear();
  draw_vof ("f", lw = 1.5);
  squares ("m", spread = -1);
  save (name);
}

int main (void) {
  origin (-0.5, -0.5);

  fprintf (stderr, "# N  E_avg(gas)  E_max(gas)  E_avg(liq)  E_max(liq)\n");
  for (int N = 32; N <= 128; N *= 2) {
    init_grid (N);
    fraction (f, sq(R0) - sq(x) - sq(y));

    /**
    We convert the VOF field to a level set, which defines the
    normals. */

    scalar ls[];
    vof_to_ls (f, ls);

    /**
    The function to extrapolate is initialized just at the
    interface. */

    foreach()
      m[] = interfacial (f[]) ? mexact (x, y) : 0.;
    if (N == 64)
      write_picture ("initial.png");

    /**
    We extrapolate `m` from the interface toward the gas phase, then
    toward the liquid phase, using enough steps to fill the bands. */

    constant_extrapolation (m, ls, 0.5, 30, c = f, nl = 0,
        nointerface = true);
    if (N == 64)
      write_picture ("extrapolated1.png");
    constant_extrapolation (m, ls, 0.5, 30, c = f, nl = 0,
        nointerface = true, inverse = true);
    if (N == 64)
      write_picture ("extrapolated2.png");

    double eg, eg_max, el, el_max;
    band_error (0, &eg, &eg_max);
    band_error (1, &el, &el_max);
    fprintf (stderr, "%d %.1e %.1e %.1e %.1e\n", N, eg, eg_max, el, el_max);
  }

  /**
  We print the Heaviside function used for the first extrapolation.
  This function is non-null in the region where `m` must be
  extrapolated. */

  mapregion (H, f, nl = 0, nointerface = true);

  clear();
  draw_vof ("f", lw = 1.5);
  squares ("H", spread = -1);
  save ("heaviside.png");
}

/**
## Results

![Initial field](aslamsharp/initial.png)

![Extrapolation toward the gas](aslamsharp/extrapolated1.png)

![Extrapolation toward the liquid](aslamsharp/extrapolated2.png)

![Heaviside function without interface](aslamsharp/heaviside.png)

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
