/**
# Test the functions to shift and smear a localized volumetric source */

#include "axi.h"
#include "navier-stokes/low-mach.h"
#include "contact-small.h"
#include "two-phase.h"
#include "tension.h"
#include "fixedflux.h"
#include "view.h"

#ifndef CELLS
# define CELLS 4.
#endif

double theta0 = 90.;
vector h[];
h.t[left] = contact_angle (theta0*pi/180.);
h.n[left] = contact_normal (theta0*pi/180., f);
f[left] = contact_fraction (theta0*pi/180.);

int main (void) {
  rho1 = 10., rho2 = 1.;
  f.height = h;
  double angles[] = {30., 90., 140.};
  for (int k = 0; k < 3; k++) {
    theta0 = angles[k];
    run();
  }
}

#define circle(x,y,R) (sq(R) - sq(x) - sq(y))

/**
intexp_explicit() already includes the metric factor cm[] in *dirac*,
so the conserved integral is $\sum s\,dv/cm$ (as in low-mach.h), not
$\sum s\,dv$, which would count cm (i.e. y in axi) twice. */

double check_mass (scalar s) {
  double m = 0.;
  foreach (reduction(+:m))
    m += s[]*dv()/cm[];
  return m;
}

void write_picture (char * name) {
  clear();
  view (tx = -0.5, ty = -0.5);
  draw_vof ("f", lw = 2.);
  squares ("d", spread = -1);
  save (name);
}

event init (i = 0) {
  fraction (f, -circle (x - 0.3 [1]*cos (theta0*pi/180.), y, 0.3));
  heights (f, h);

  scalar d[];
  foreach()
    d[] = 0.;   // intexp_explicit() only writes interfacial cells

  mEvapVal = -1;
  phasechange_rate();
  intexp_explicit (d, f, mEvap);

  int dir = 0;
  char name[80];
  fprintf (stderr, "theta = %3g, integral initial = %+.6e, error = %+.6e\n",
           theta0, check_mass (d), 0.);
  sprintf (name, "base-%g.png", theta0);
  write_picture (name);

  /**
  ![Initial field, 30°](shift/base-30.png)
  ![Initial field, 90°](shift/base-90.png)
  ![Initial field, 140°](shift/base-140.png) */

  double err = 0.;
  shift_field (d, f, dir = dir, err = &err);
  fprintf (stderr, "theta = %3g, integral shifted = %+.6e, error = %+.6e\n",
           theta0, check_mass (d), err);
  sprintf (name, "shifted-%g.png", theta0);
  write_picture (name);

  /**
  ![Shifted field, 30°](shift/shifted-30.png)
  ![Shifted field, 90°](shift/shifted-90.png)
  ![Shifted field, 140°](shift/shifted-140.png) */

  err = 0.;
  shift_diffusion (d, f, dir, cells = CELLS, err = &err);
  fprintf (stderr, "theta = %3g, integral smeared = %+.6e, error = %+.6e\n",
           theta0, check_mass (d), err);
  sprintf (name, "smeared-%g.png", theta0);
  write_picture (name);

  /**
  ![Smeared field, 30°](shift/smeared-30.png)
  ![Smeared field, 90°](shift/smeared-90.png)
  ![Smeared field, 140°](shift/smeared-140.png) */

  mEvapVal = 0.;
  phasechange_reset();
}
