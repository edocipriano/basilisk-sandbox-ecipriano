/**
# Boiling

Temperature-gradient-driven phase change of pure liquids. The vaporization rate
follows from the interface energy balance
$$
  \dot{m} = \dfrac{\lambda_l\nabla T_l\cdot\mathbf{n}_\Gamma
    - \lambda_g\nabla T_g\cdot\mathbf{n}_\Gamma}{\Delta h_{ev}}
$$
where $\mathbf{n}_\Gamma$ is the interface normal pointing towards the liquid,
and $\dot{m}$ is positive when the liquid loses mass: the heat conducted from
the superheated phase towards the interface is used for the phase change. The
gas is at saturation, $T_{g,\Gamma} = T_{sat}$, while the liquid can depart
from it because of the [heat transfer
resistance](#heat-transfer-resistance) $R_\Gamma$:
$$
  [T]_\Gamma = \dot{m}\,\Delta h_{ev}\,R_\Gamma
$$
By default $R_\Gamma = 0$ and $[T]_\Gamma = 0$: both phases are at the saturation
temperature *TIntVal*. This module includes [phasechange.h](phasechange.h),
computes the vaporization rate and the interface heat fluxes, and sets the phase
change model parameters (`pcm`) for boiling.

With `IMPLICIT`, the interface temperatures are imposed implicitly in the
diffusion (see *plic_flux()* in [gradients.h](gradients.h)), and the
resistance can be used (see [below](#interfacial-resistance)). */

#ifndef IMPLICIT
# define IMPLICIT 0
#endif

#include "phasechange.h"
#include "gradients.h"

/**
With `IMPLICIT`, the interface gradients of this module are consistent with
*plic_flux()* (see *plic_gradient_implicit()* in [gradients.h](gradients.h)).
The macro is undefined at the end of the file. */

#if IMPLICIT
# define plic_gradient plic_gradient_implicit
#endif

scalar mEvap[], * mEvapList = {mEvap};
scalar TLInt[], TGInt[];

/**
## Heat transfer resistance

The heat transfer resistance $R_{Int}$ (e.g. from the Hertz--Knudsen or Schrage
theory) is applied by default at the gas-liquid interface (see
[below](#interfacial-resistance)). With `pcm.resistance = false`, or without
`IMPLICIT`, it is applied at the solid wall by [conjugate.h](conjugate.h)
instead, never in both places. */

double RInt = 0.;

/**
## Phase change

The volume and face fractions of each phase are restricted to the fluid
region with embedded boundaries. */

scalar fgas[];
face vector fsgas[];

static void boiling_fractions (scalar c, face vector fs, bool inverse) {
  scalar_clone (c, f);
  c.nodump = true;
  foreach() {
    c[] = inverse ? 1. - f[] : f[];
#if EMBED
    c[] *= cs[];
#endif
  }
  c.inverse = inverse;
  face_fraction (c, fs);
}

/**
## Interfacial resistance

With `IMPLICIT`, the heat transfer resistance $R_{Int}$ of
[above](#heat-transfer-resistance), if `pcm.resistance` (the default), is
applied at the gas-liquid interface instead of the solid wall of
[conjugate.h](conjugate.h). It corresponds to the inverse of
the kinetic mobility of [Juric and Tryggvason, 1998](#juric1998computations)
times $\Delta h_{ev}$, and it gives a temperature jump at the interface: the
gas is at saturation, while the liquid interface temperature is
$$
  T_{l,\Gamma} = T_{sat} - R_{Int}\,\Delta h_{ev}\,\dot{m}
$$
with $\dot{m}$ negative when the liquid evaporates. Using the rate computed
below, with the derivatives $\partial_n$ along the normals leaving each phase
(as returned by *plic_gradient()*), we obtain a Robin condition for the
liquid
$$
  T_{l,\Gamma} + R_{Int}\lambda_l\partial_n T_l =
  T_{sat} - R_{Int}\lambda_g\partial_n T_g
$$
imposed with *navier()* (Dirichlet without resistance). The gas is diffused
before the liquid (see *phasechange_diffusion()*), therefore the right-hand
side uses the new gas temperature, with the gas fractions `fgas` and `fsgas` of
the rate. The interface temperatures *TLInt* and *TGInt* are the interfacial
values of the phase temperatures. */

#if IMPLICIT
static inline double resistance (void) {
  return pcm.resistance ? RInt : 0.;
}

static double resistance_temperature (Point point) {
  scalar TG = gas->T, lambdag = gas->lambda;
  if (!resistance())
    return TIntVal;
  double gtrgrad = plic_gradient (point, TG, fgas, fsgas, TIntVal,
      vof_gradients, NULL);
  return TIntVal - resistance()*lambdag[]*gtrgrad;
}

static double resistance_length (Point point) {
  scalar lambdal = liq->lambda, deltahev = liq->dhev;
  return (deltahev[] > 0.) ? resistance()*lambdal[] : 0.;
}

static void phasechange_resistance (void) {
  boiling_fractions (fgas, fsgas, true);
  if (resistance()) {
    scalar lambdal = liq->lambda, deltahev = liq->dhev;
    boundary ({fgas, fsgas, lambdal, deltahev});
  }
}
#endif

void phasechange_rate (void) {
  phase_tracers_to_scalars (liq, f, tol = F_ERR);
  phase_tracers_to_scalars (gas, f, tol = F_ERR);

  foreach()
    TLInt[] = TGInt[] = TIntVal;

  scalar fl[];
  face vector fsl[];
  boiling_fractions (fl, fsl, false);
#if !IMPLICIT
  boiling_fractions (fgas, fsgas, true);
#endif

  /**
  The function *plic_gradient()* returns the derivative along the normal
  entering each phase, i.e. $\nabla T_l\cdot\mathbf{n}_\Gamma$ for the liquid
  and $-\nabla T_g\cdot\mathbf{n}_\Gamma$ for the gas: the two contributions
  are therefore summed. The rate is set to zero where the enthalpy of
  evaporation is not positive. */

  foreach_interfacial (f, F_ERR) {
    scalar TL = liq->T, TG = gas->T;
    bool vof = vof_gradients;
#if IMPLICIT
    TLInt[] = plic_navier (point, TL, fl, fsl,
        resistance_temperature (point), resistance_length (point), vof);
#endif
    double ltrgrad = plic_gradient (point, TL, fl, fsl, TLInt[], vof, NULL);
    double gtrgrad = plic_gradient (point, TG, fgas, fsgas, TGInt[], vof, NULL);

    scalar lambdal = liq->lambda, lambdag = gas->lambda;
    scalar deltahev = liq->dhev;

    mEvap[] += (deltahev[] > 0.) ? lambdal[]*ltrgrad/deltahev[] : 0.;
    mEvap[] += (deltahev[] > 0.) ? lambdag[]*gtrgrad/deltahev[] : 0.;
  }

  /**
  Without `IMPLICIT`, the interface conductive heat fluxes enter the
  temperature equation of each phase as explicit source terms. */

#if !IMPLICIT
  foreach_interfacial_plic (f, F_ERR) {
    scalar TL = liq->T, TG = gas->T;
    bool vof = vof_gradients;
    double ltrgrad = plic_gradient (point, TL, fl, fsl, TIntVal, vof, NULL);
    double gtrgrad = plic_gradient (point, TG, fgas, fsgas, TIntVal, vof, NULL);

    scalar slT = liq->STexp, sgT = gas->STexp;
    scalar lambdal = liq->lambda, lambdag = gas->lambda;

    slT[] += lambdal[]*ltrgrad*dirac;
    sgT[] += lambdag[]*gtrgrad*dirac;
  }
#endif

  phase_scalars_to_tracers (liq, f);
  phase_scalars_to_tracers (gas, f);
}

/**
## Order of integration

The boiling problem is difficult from the evaporation, since the interfacial temperature
is often known a-priori. This allows using a different time integration scheme. Below, we
overwrite the default time integration of [phasechange.h](phasechange.h). */

#if IMPLICIT
macro phasechange_vof() {
  phasechange_transport();
}

macro phasechange_tracer_diffusion() {
  phasechange_reset();
  phasechange_resistance();
  phasechange_diffusion();
  phasechange_rate();
  phasechange_expansion();
  phasechange_regression();
  phasechange_properties();
  if (resistance())
    phasechange_resistance();
  phasechange_divergence();
  phasechange_reset_sources();
}
#endif

/**
## Phase change model parameters

We set the `pcm` parameters for boiling: the expansion term is shifted to the
gas, `pcm.boiling` selects the boiling treatment of the expansion term, and
the interface regression velocity uses the liquid density. */

// fixme: check compatibility with restore
event init (i = 0) {
  pcm.shifting = SHIFT_TO_GAS;
  pcm.boiling = true;
  pcm.byrhogas = false;

  /**
  The interface temperatures are the interfacial values of the temperatures of
  the phases (see *phasechange_tracers()* in [regression.h](regression.h)). */

  TLInt.nodump = TGInt.nodump = true;
  foreach()
    TLInt[] = TGInt[] = TIntVal;
  if (!liq->isothermal) {
    scalar TL = liq->T;
    TL.interfacial = TLInt;
#if IMPLICIT
    TL[interface] = navier (resistance_temperature (point),
        resistance_length (point));
#endif
  }
  if (!gas->isothermal) {
    scalar TG = gas->T;
    TG.interfacial = TGInt;
#if IMPLICIT
    TG[interface] = dirichlet (TIntVal);
#endif
  }
}

#undef plic_gradient

/**
## References

~~~bib
@article{juric1998computations,
  title={Computations of boiling flows},
  author={Juric, Damir and Tryggvason, Gr{\'e}tar},
  journal={International Journal of Multiphase Flow},
  volume={24},
  number={3},
  pages={387--410},
  year={1998},
  publisher={Elsevier}
}
~~~
*/
