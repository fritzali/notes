/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Contains basic functions for problem initialization.

  The init.c file collects most of the user-supplied functions useful
  for problem configuration.
  It is automatically searched for by the makefile.

  \author A. Mignone (mignone@ph.unito.it)
  \date   Sep 10, 2012

 \modified by M. Cemeljic (miki@camk.edu.pl)
 \date August 2025
 Setup for pluto 4.4.3 by Miki, plus Sukalpa Kundu's cooling. Based
 on the setup described in Appendix of "Atlas" paper, Cemeljic, 2019,
 A&A, 624, A31.

 \modified by F. A. Agildere (fritz.agildere@udo.edu)
 \date December 2026
 Black hole version: absorbing (diode) inner boundary, Paczynski-Wiita
 potential, units set by BH_MASS. Radiation (M1, nonrel.) with Kramers,
 Thomson and Compton as effective absorption. Viscosity and opacities
 follow the passive tracer, which is advected with the scalar fix in
 rhs.c and update_stage.c and set at the outer boundary. Budget terms
 are written to budget.out, see modifications.h.
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"
#include "modifications.h"

#ifdef PARALLEL
 #include <mpi.h>
#endif

/* cfa--code units from definitions.h: UNIT_LENGTH=R_g, UNIT_VELOCITY=c,
   so GM=1 as in the corona and KK disc below. Constants of the radiation
   module are set in SetPhysicalUnits(), afterwards GetTemperature()
   gives T in K and Blackbody() a_R T^4 in code units. */
#define X_MASSFRAC 0.70    // hydrogen
#define Z_MASSFRAC 0.02    // metals
#define Y_MASSFRAC (1.0 - X_MASSFRAC - Z_MASSFRAC)

#define T_OPAC_MIN 1.0e4   // K, lower limit for Kramers
#define T_GAS_MIN  1.0e4   // K, gas temperature floor

#define BETA_DECOUPLE 0.9  // v/c where matter and radiation decouple
#define BETA_WIDTH    0.03

#define T_COMPTON_MAX 1.0e9   // K, Compton rate fixed above this T_g
#define F_OPAC_MIN    0.05    // no absorption/Compton below this tracer value

/* ************************************************************** */
static double MeanMolWeight (void)
/* fully ionized gas */
{
  return 1.0 / (2.0*X_MASSFRAC + 0.75*Y_MASSFRAC + 0.5*Z_MASSFRAC);
}

/* ************************************************************** */
static void SetPhysicalUnits (void)
/* cfa--radiation constants in code units, called from Init() so it
   is also set on restart */
{
#if RADIATION
  g_radiationConst = 4.0 * CONST_sigma / CONST_c
                     / (UNIT_DENSITY * UNIT_VELOCITY * UNIT_VELOCITY);
  g_idealGasConst  = MeanMolWeight() * CONST_amu / CONST_kB
                     * UNIT_VELOCITY * UNIT_VELOCITY;
  g_radC           = CONST_c / UNIT_VELOCITY;    // =1 here
  g_reducedC       = g_inputParam[REDUCED_C] * g_radC;
#endif
}

#if RADIATION
/* ************************************************************** */
static double LTETemperature (double rho, double ptot)
/* cfa--T where gas + radiation pressure in LTE give ptot,
   rho T/g_idealGasConst + a_R T^4/3 = ptot. Newton from the smaller
   of the pure gas and pure radiation guess, converges from above. */
{
  double T, Tg, Tr, f, df;
  int    n;

  Tg = g_idealGasConst * ptot / rho;
  Tr = pow(3.0 * ptot / g_radiationConst, 0.25);
  T  = MIN(Tg, Tr);

  for (n = 0; n < 100; n++) {
    f  = rho * T / g_idealGasConst + g_radiationConst * T*T*T*T / 3.0 - ptot;
    df = rho / g_idealGasConst + 4.0 / 3.0 * g_radiationConst * T*T*T;
    T -= f / df;
    if (fabs(f) < 1.e-12 * ptot) break;
  }

  return T;
}
#endif

/* cfa--choice of inner boundary: star surface or BH diode */
#define BOUNDARY_STAR 1
#define BOUNDARY_BH   2

#ifndef INNER_BOUNDARY
 #define INNER_BOUNDARY BOUNDARY_BH
#endif

/* cfa--radial index of the cell in the implicit radiation step, set in
   rad_step.c, so the opacities know the position (x1,x2) */
int          g_i_rad   = 0;
static Grid *g_radGrid = NULL;

/* cfa--budget accumulators, local to each rank and reduced only when
   an output is written */
static double g_budget[NBUDGET];
static double g_budgetTbeg = -1.0;

void BudgetAdd (int n, double val)
{
  g_budget[n] += val;
}

Grid *BudgetGrid (void)
{
  return g_radGrid;
}

/* ************************************************************** */
void BudgetWrite (void)
/* cfa--called from ComputeUserVar(), once per output. One line per
   output with the interval and the terms of modifications.h, new
   file at step 0 and appended after a restart. */
{
  static double t_last = -1.0;
  double glob[NBUDGET];
  char   fname[512];
  FILE  *fp;
  int    n;

  if (g_time == t_last) return;
  t_last = g_time;

#ifdef PARALLEL
  MPI_Allreduce(g_budget, glob, NBUDGET, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#else
  for (n = 0; n < NBUDGET; n++) glob[n] = g_budget[n];
#endif

  if (prank == 0) {
    snprintf(fname, sizeof(fname), "%s/budget.out", RuntimeGet()->output_dir);
    fp = fopen(fname, g_stepNumber == 0 ? "w" : "a");
    if (fp == NULL) {
      print ("! BudgetWrite(): cannot open %s\n", fname);
    } else {
      fprintf(fp, "%.10e %.10e", MAX(g_budgetTbeg, 0.0), g_time);
      for (n = 0; n < NBUDGET; n++) fprintf(fp, " % .10e", glob[n]);
      fprintf(fp, "\n");
      fclose(fp);
    }
  }

  for (n = 0; n < NBUDGET; n++) g_budget[n] = 0.0;
  g_budgetTbeg = g_time;
}

/* ************************************************************** */
static void ViscousHeating (const Data *d, Grid *grid)
/* cfa--volume integral of Phi = 2 nu1 (e:e - (div v)^2/3) over one
   step, e the strain rate in spherical coordinates (axisymmetric),
   central differences inside the local box and one sided at its
   edges, since the ghost zones are not current between steps */
{
  int    i, j, k, ip, im, jp, jm, nv;
  double *r = grid->x[IDIR], *th = grid->x[JDIR], *x3 = grid->x[KDIR];
  double vi[NVAR], nu1, nu2, sum = 0.0;
  double vr, vt, vp, s, ct, drr, dth;
  double err, ett, epp, ert, erp, etp, div;
  double ***Vr = d->Vc[VX1], ***Vt = d->Vc[VX2], ***Vp = d->Vc[VX3];

  DOM_LOOP(k, j, i) {
    NVAR_LOOP(nv) vi[nv] = d->Vc[nv][k][j][i];
    Visc_nu(vi, r[i], th[j], x3[k], &nu1, &nu2);
    if (nu1 <= 0.0) continue;

    ip = (i < IEND) ? i + 1 : i;  im = (i > IBEG) ? i - 1 : i;
    jp = (j < JEND) ? j + 1 : j;  jm = (j > JBEG) ? j - 1 : j;
    drr = r[ip] - r[im];
    dth = th[jp] - th[jm];

    vr = vi[VX1]; vt = vi[VX2]; vp = vi[VX3];
    s  = sin(th[j]); ct = cos(th[j]);

    err = (Vr[k][j][ip] - Vr[k][j][im]) / drr;
    ett = (Vt[k][jp][i] - Vt[k][jm][i]) / (dth * r[i]) + vr / r[i];
    epp = (vr + vt * ct / s) / r[i];
    ert = 0.5 * (r[i] * (Vt[k][j][ip] / r[ip] - Vt[k][j][im] / r[im]) / drr
               + (Vr[k][jp][i] - Vr[k][jm][i]) / (dth * r[i]));
    erp = 0.5 * r[i] * (Vp[k][j][ip] / r[ip] - Vp[k][j][im] / r[im]) / drr;
    etp = 0.5 * s / r[i] * (Vp[k][jp][i] / sin(th[jp]) - Vp[k][jm][i] / sin(th[jm])) / dth;
    div = err + ett + epp;

    sum += 2.0 * nu1 * (err*err + ett*ett + epp*epp
                        + 2.0 * (ert*ert + erp*erp + etp*etp) - div*div / 3.0)
           * grid->dV[k][j][i];
  }

  BudgetAdd(BUD_Q_VISC, sum * g_dt);
}

/* ************************************************************** */
void Init (double *v, double x1, double x2, double x3)
/*
 *
 **************************************************************** */
{
  double coeff, eps2, pc, rcyl;
  double lambda;

  SetPhysicalUnits();

  rcyl = x1 * sin(x2);
  eps2 = g_inputParam[EPS] * g_inputParam[EPS];
  coeff = 0.4 / eps2 * (1.0 / x1 - (1.0 - 2.5 * eps2) / rcyl);
  lambda = 2.2 / (1.0 + 2.56 * g_inputParam[BETAV] * g_inputParam[BETAV]);

/* initial non-rotating adiabatic corona in hydrostatic equilibrium  */
  v[RHO] = g_inputParam[RHOC] * pow(x1, -1.5);
  v[PRS] = 0.4 * g_inputParam[RHOC] * pow(x1, -2.5);
  pc     = v[PRS];

  v[VX1] = 0.0;
  v[VX2] = 0.0;
  v[VX3] = 0.0;

/* Keplerian adiabatic disk in vertical pressure equilibrium with the
   adiabatic corona, as given by Kluzniak & Kita (2000) */
  v[PRS] = eps2 * pow(coeff, 2.5);

  if (v[PRS] >= pc && rcyl > g_inputParam[RD]) {
    v[RHO] = pow(coeff, 1.5);
    v[VX1] = -g_inputParam[BETAV] / sin(x2) * eps2 * (10.0 - (32.0 / 3.0)
             * lambda * g_inputParam[BETAV] * g_inputParam[BETAV]
             - lambda * (5.0 - 1.0 / (eps2 * tan(x2) * tan(x2)))) / sqrt(rcyl);
    v[VX3] = (sqrt(1.0 - 2.5 * eps2) + (2.0 / 3.0) * eps2
             * g_inputParam[BETAV] * g_inputParam[BETAV]
             * lambda * (1.0 - 1.2 / (eps2 * tan(x2) * tan(x2)))) / sqrt(rcyl);
    v[TRC] = 1.0;     /* Track the disc material */
  } else {
    v[PRS] = 0.4 * g_inputParam[RHOC] * pow(x1, -2.5);
    v[TRC] = 0.0;     /* Track the corona */
  }

#if PHYSICS == MHD
#if BACKGROUND_FIELD == YES
  v[BX1] = 0.0;
  v[BX2] = 0.0;
  v[BX3] = 0.0;

  v[AX1] = 0.0;
  v[AX2] = 0.0;
  v[AX3] = 0.0;
#else
//ccm--dipole stellar field without background field
  v[BX1] = 2.0 * g_inputParam[MU] * cos(x2) / (x1 * x1 * x1);
  v[BX2] = g_inputParam[MU] * sin(x2) / (x1 * x1 * x1);
  v[BX3] = 0.0;

  #if MHD_FORMULATION == CONSTRAINED_TRANSPORT
   v[AX1] = 0.0;
   v[AX2] = 0.0;
   v[AX3] = g_inputParam[MU] * sin(x2) / (x1 * x1);
  #endif
#endif
#endif//if MHD loop

  #if RADIATION
//cfa--the KK disc pressure is the total one, shared by gas and radiation
// at a common T (LTE), so the disc starts radiation pressure dominated.
// Corona starts without radiation (transparent, opacities gated off).
  if (v[TRC] > 0.5) {
    double T = LTETemperature(v[RHO], v[PRS]);
    v[PRS] = v[RHO] * T / g_idealGasConst;
    v[ENR] = Blackbody(T);
  } else {
    v[ENR] = RADIATION_MIN_ERAD;
  }
  v[FR1] = 0.;
  v[FR2] = 0.;
  v[FR3] = 0.;
  #endif
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*!
 * Assign initial condition by looping over the computational domain.
 * Called after the usual Init() function to assign initial conditions
 * on primitive variables.
 * Value assigned here will overwrite those prescribed during Init().
 *
 *
 *********************************************************************** */
{
  g_radGrid = grid;   //cfa--grid for the opacities and the budget, also set on restart
}

/* **************************************************************** */
void Analysis (const Data *d, Grid *grid)
/*
 *
 * PURPOSE
 *
 *   Perform some pre-processing data
 *
 * ARGUMENTS
 *
 *   d:      the PLUTO Data structure.
 *   grid:   pointer to array of GRID structures
 *
 **************************************************************** */
{
  ViscousHeating(d, grid);   //cfa--every step, see pluto.ini
}

#if PHYSICS == MHD
/* ************************************************************** */
void BackgroundField (double x1, double x2, double x3, double *B0)
/*
 *
 * PURPOSE
 *
 *   Define the component of a static, curl-free background
 *   magnetic field.
 *
 **************************************************************** */
{
/* power law field for BH (Mishra: mm=-1.25, Zhu & Stone: -2.25)
  double mu   = g_inputParam[MU];
  double rmin = 1.0 * g_inputParam[RD];
  double mm   = -1.25;

  if (x1 <= rmin) {
    B0[0] = mu * cos(x2) * pow(rmin, mm) * (1.0 + sin(x2));
    B0[1] = -mu * sin(x2) * pow(rmin, mm);
  } else {
    B0[0] = mu * pow(x1 * sin(x2), mm) * cos(x2) * (1.0 + sin(x2));
    B0[1] = -mu * pow(x1 * sin(x2), mm) * sin(x2);
  }
  B0[2] = 0.0;
*/

/* dipole */
  B0[0] = 2.0 * g_inputParam[MU] * cos(x2) / (x1 * x1 * x1);
  B0[1] = g_inputParam[MU] * sin(x2) / (x1 * x1 * x1);
  B0[2] = 0.0;

/* quadrupole
  B0[0] = 1.5 * g_inputParam[MU] * (3.0 * cos(x2) * cos(x2) - 1.0) / (x1 * x1 * x1 * x1);
  B0[1] = 3.0 * g_inputParam[MU] * cos(x2) * sin(x2) / (x1 * x1 * x1 * x1);
  B0[2] = 0.0;
*/

/* octupole
  B0[0] = 2.0 * g_inputParam[MU] * (5.0 * cos(x2) * cos(x2) * cos(x2) - 3.0 * cos(x2)) / (x1 * x1 * x1 * x1 * x1);
  B0[1] = 0.5 * g_inputParam[MU] * (15.0 * cos(x2) * cos(x2) * sin(x2) - 3.0 * sin(x2)) / (x1 * x1 * x1 * x1 * x1);
  B0[2] = 0.0;
*/
}
#endif

/* ************************************************************** */
static double GasEnergy (const Data *d, int k, int j, int i)
/* cfa--internal plus kinetic energy density of one cell */
{
  double v2 = d->Vc[VX1][k][j][i]*d->Vc[VX1][k][j][i]
            + d->Vc[VX2][k][j][i]*d->Vc[VX2][k][j][i]
            + d->Vc[VX3][k][j][i]*d->Vc[VX3][k][j][i];

  return d->Vc[PRS][k][j][i] / (g_gamma - 1.0) + 0.5 * d->Vc[RHO][k][j][i] * v2;
}

/* ************************************************************** */
void UserDefBoundary (const Data *d, RBox *box, int side, Grid *grid)
/*
 *
 * PURPOSE
 *
 *   Define user-defined boundary conditions.
 *
 **************************************************************** */
{
  int i, j, k;
  double *x1, *x2, *x3, *r;
  double a1, a2, a, rcyl, eps2, coeff, lambda;
  double dvar1dr, dvar2dr, dvardr;
  double cs2, dden, dfact;

  RBox dom_box;

  if (g_budgetTbeg < 0.0) g_budgetTbeg = g_time;   //cfa--start of the first budget interval

  if (side == 0) {
/* -- Impose conditions for the solution inside domain -- */
/*MC130421: changing a primitive variable in an active zone requires
recomputing the conservative variables in that zone as well, by the call
to PrimToCons3D() --see bottom of page 51 Userguide */
    x1 = grid->xgc[IDIR];
    x2 = grid->xgc[JDIR];
    x3 = grid->xgc[KDIR];

/* cfa--floors only count in the domain, weight 1 before the state is
   saved as U0 (stage 1) and the RK2 weight in the later stage */
    double wfl = (g_intStage == 1) ? 1.0 : BUDGET_W;
    double e0;

    TOT_LOOP(k, j, i) {
      int convert_to_cons = 0;
      int in_dom = (i >= IBEG && i <= IEND && j >= JBEG && j <= JEND && k >= KBEG && k <= KEND);
      double dVc = grid->dV[k][j][i];

//ccm--density floor, keep cs and momentum. cfa--whole domain, not only near the star
      if (d->Vc[RHO][k][j][i] < g_inputParam[DFLOOR]) {
        dden = d->Vc[RHO][k][j][i];
        e0   = GasEnergy(d, k, j, i);
        cs2  = g_gamma * d->Vc[PRS][k][j][i] / d->Vc[RHO][k][j][i];

        d->Vc[RHO][k][j][i] = g_inputParam[DFLOOR];
        dfact = dden / d->Vc[RHO][k][j][i];

        d->Vc[PRS][k][j][i] = cs2 * d->Vc[RHO][k][j][i] / g_gamma;
        d->Vc[VX1][k][j][i] *= dfact;
        d->Vc[VX2][k][j][i] *= dfact;
        d->Vc[VX3][k][j][i] *= dfact;

//ccm--ensure that TRC=0.0 in corona
        if (x2[j] < 0.5 * CONST_PI - atan(3.0 * g_inputParam[EPS]) ||
            x2[j] > 0.5 * CONST_PI + atan(3.0 * g_inputParam[EPS])) {
          d->Vc[TRC][k][j][i] = 0.0;
        }

        if (in_dom) {
          BudgetAdd(BUD_M_DFLOOR, wfl * (d->Vc[RHO][k][j][i] - dden) * dVc);
          BudgetAdd(BUD_E_DFLOOR, wfl * (GasEnergy(d, k, j, i) - e0) * dVc);
        }
        convert_to_cons = 1;
      }

#if RADIATION
//cfa--gas temperature floor, no recombination/molecules in the model.
// Without it the surface layers cooled to ~1e3 K and collapsed.
      if (GetTemperature(d->Vc[RHO][k][j][i], d->Vc[PRS][k][j][i]) < T_GAS_MIN) {
        e0 = d->Vc[PRS][k][j][i];
        d->Vc[PRS][k][j][i] = d->Vc[RHO][k][j][i] * T_GAS_MIN / g_idealGasConst;
        if (in_dom) BudgetAdd(BUD_E_TFLOOR, wfl * (d->Vc[PRS][k][j][i] - e0) / (g_gamma - 1.0) * dVc);
        convert_to_cons = 1;
      }
#endif

      if (convert_to_cons) {
        RBoxDefine(i, i, j, j, k, k, CENTER, &dom_box);
        PrimToCons3D(d->Vc, d->Uc, &dom_box, grid);
      }
    }
  }

  if (side == X1_BEG) {  /* -- X1_BEG boundary -- */
    if (box->vpos == CENTER) {

#if INNER_BOUNDARY == BOUNDARY_BH
/*############# BH: absorbing diode, cfa #####################*/
      X1_BEG_LOOP(k, j, i) {
        d->Vc[RHO][k][j][i] = d->Vc[RHO][k][j][IBEG];
        d->Vc[PRS][k][j][i] = d->Vc[PRS][k][j][IBEG];
        d->Vc[VX1][k][j][i] = d->Vc[VX1][k][j][IBEG];
        d->Vc[VX2][k][j][i] = d->Vc[VX2][k][j][IBEG];
        d->Vc[VX3][k][j][i] = d->Vc[VX3][k][j][IBEG];
        d->Vc[TRC][k][j][i] = d->Vc[TRC][k][j][IBEG];

#if PHYSICS == MHD
        d->Vc[BX1][k][j][i] = d->Vc[BX1][k][j][IBEG];
        d->Vc[BX2][k][j][i] = d->Vc[BX2][k][j][IBEG];
        d->Vc[BX3][k][j][i] = d->Vc[BX3][k][j][IBEG];
#endif

//cfa--only inflow into the hole
        if (d->Vc[VX1][k][j][i] > 0.0) {
          d->Vc[VX1][k][j][i] = 0.0;
        }

        if (d->Vc[RHO][k][j][i] < g_inputParam[DFLOOR]) {
          d->Vc[RHO][k][j][i] = g_inputParam[DFLOOR];
        }
        if (d->Vc[PRS][k][j][i] < g_inputParam[DFLOOR] * 1.0e-3) {
          d->Vc[PRS][k][j][i] = g_inputParam[DFLOOR] * 1.0e-3;
        }

#if RADIATION
//cfa--radiation also only streams in
        d->Vc[ENR][k][j][i] = d->Vc[ENR][k][j][IBEG];
        d->Vc[FR1][k][j][i] = MIN(d->Vc[FR1][k][j][IBEG], 0.0);
        d->Vc[FR2][k][j][i] = d->Vc[FR2][k][j][IBEG];
        d->Vc[FR3][k][j][i] = d->Vc[FR3][k][j][IBEG];
#endif
      }

#elif INNER_BOUNDARY == BOUNDARY_STAR
/*############# rotating stellar surface #####################*/
      x2 = grid->x[JDIR];

      X1_BEG_LOOP(k, j, i) {
        d->Vc[RHO][k][j][i] = d->Vc[RHO][k][j][IBEG];
        d->Vc[PRS][k][j][i] = d->Vc[PRS][k][j][IBEG];
        d->Vc[TRC][k][j][i] = 0.0;

        d->Vc[VX1][k][j][i] = 0.0;
        d->Vc[VX2][k][j][i] = 0.0;
        d->Vc[VX3][k][j][i] = g_inputParam[OMEGA_STAR] * grid->x[IDIR][IBEG] * sin(x2[j]);

#if PHYSICS == MHD
        d->Vc[BX1][k][j][i] = d->Vc[BX1][k][j][IBEG];
        d->Vc[BX2][k][j][i] = d->Vc[BX2][k][j][IBEG];
        d->Vc[BX3][k][j][i] = 0.0;
#endif

        if (d->Vc[RHO][k][j][i] < g_inputParam[DFLOOR]) {
          d->Vc[RHO][k][j][i] = g_inputParam[DFLOOR];
        }

#if RADIATION
        d->Vc[ENR][k][j][i] = d->Vc[ENR][k][j][IBEG];   //cfa--zero gradient
        d->Vc[FR1][k][j][i] = d->Vc[FR1][k][j][IBEG];
        d->Vc[FR2][k][j][i] = d->Vc[FR2][k][j][IBEG];
        d->Vc[FR3][k][j][i] = d->Vc[FR3][k][j][IBEG];
#endif
      }
#endif

    }
  }

  if (side == X1_END) {  /* -- X1_END boundary -- */
    r  = grid->x[IDIR];
    x1 = grid->x[IDIR];
    x2 = grid->x[JDIR];

    if (box->vpos == CENTER) {
      BOX_LOOP(box, k, j, i) {
//cfa--tracer: gas flowing in is corona, unless it is the disc supply below
        d->Vc[TRC][k][j][i] = (d->Vc[VX1][k][j][IEND] < 0.0) ? 0.0 : d->Vc[TRC][k][j][IEND];

#if RADIATION
//cfa--radiation leaves freely, nothing streams back in
        d->Vc[ENR][k][j][i] = d->Vc[ENR][k][j][IEND];
        d->Vc[FR1][k][j][i] = MAX(d->Vc[FR1][k][j][IEND], 0.0);
        d->Vc[FR2][k][j][i] = d->Vc[FR2][k][j][IEND];
        d->Vc[FR3][k][j][i] = d->Vc[FR3][k][j][IEND];
#endif

/*############# Logarithmic extrapolation of rho #####################*/
        a1 = log10(d->Vc[RHO][k][j][IEND]   / d->Vc[RHO][k][j][IEND-1]) / log10(r[IEND]   / r[IEND-1]);
        a2 = log10(d->Vc[RHO][k][j][IEND-1] / d->Vc[RHO][k][j][IEND-2]) / log10(r[IEND-1] / r[IEND-2]);
        a  = VANLEER_LIMITER(a1, a2);
        a  = MIN(a, 0.0);

        d->Vc[RHO][k][j][i] = d->Vc[RHO][k][j][i-1] * pow(r[i] / r[i-1], a);
        d->Vc[PRS][k][j][i] = d->Vc[PRS][k][j][IEND] * pow(d->Vc[RHO][k][j][i] / d->Vc[RHO][k][j][IEND], g_gamma);

        d->Vc[VX1][k][j][i] = d->Vc[VX1][k][j][IEND];
        d->Vc[VX2][k][j][i] = d->Vc[VX2][k][j][IEND];

#if PHYSICS == MHD
/*############# Toroidal magnetic field, VanLeer #################*/
        dvar1dr = (d->Vc[BX3][k][j][IEND]   - d->Vc[BX3][k][j][IEND-1]) / (r[IEND]   - r[IEND-1]);
        dvar2dr = (d->Vc[BX3][k][j][IEND-1] - d->Vc[BX3][k][j][IEND-2]) / (r[IEND-1] - r[IEND-2]);
        dvardr  = VANLEER_LIMITER(dvar1dr, dvar2dr);
        d->Vc[BX3][k][j][i] = d->Vc[BX3][k][j][i-1] + dvardr * (r[i] - r[i-1]);
#endif

/*############# vphi, MinMod #################*/
        dvar1dr = (d->Vc[VX3][k][j][IEND]   - d->Vc[VX3][k][j][IEND-1]) / (r[IEND]   - r[IEND-1]);
        dvar2dr = (d->Vc[VX3][k][j][IEND-1] - d->Vc[VX3][k][j][IEND-2]) / (r[IEND-1] - r[IEND-2]);
        dvardr  = MINMOD_LIMITER(dvar1dr, dvar2dr);
        d->Vc[VX3][k][j][i] = d->Vc[VX3][k][j][i-1] + dvardr * (r[i] - r[i-1]);

//ccm--inject the KK disc at the outer boundary, around the equator
        rcyl   = x1[i] * sin(x2[j]);
        eps2   = g_inputParam[EPS] * g_inputParam[EPS];
        coeff  = (g_gamma - 1.0) / g_gamma / eps2 * (1.0 / x1[i] - (1.0 - eps2 * g_gamma / (g_gamma - 1.0)) / rcyl);
        coeff  = MAX(coeff, 0.0);
        lambda = 2.2 / (1.0 + 2.56 * g_inputParam[BETAV] * g_inputParam[BETAV]);

        if (x2[j] >= 0.5 * CONST_PI - atan(1.25 * g_inputParam[EPS]) &&
            x2[j] <= 0.5 * CONST_PI + atan(1.25 * g_inputParam[EPS])) {

          d->Vc[RHO][k][j][i] = pow(coeff, 1.0 / (g_gamma - 1.0));
          d->Vc[TRC][k][j][i] = 1.0;   //cfa--the supplied disc material is disc

          if (d->Vc[RHO][k][j][i] == 0.0) {
            d->Vc[RHO][k][j][i] = d->Vc[RHO][k][j][IEND];
            d->Vc[PRS][k][j][i] = eps2 * pow(coeff, g_gamma / (g_gamma - 1.0));
          }

          d->Vc[VX1][k][j][i] = -g_inputParam[BETAV] / sin(x2[j]) * eps2
            * (10.0 - (32.0 / 3.0) * lambda * g_inputParam[BETAV] * g_inputParam[BETAV]
            - lambda * (5.0 - 1.0 / (eps2 * tan(x2[j]) * tan(x2[j])))) / sqrt(rcyl);

          d->Vc[VX3][k][j][i] = (sqrt(1.0 - 2.5 * eps2) + (2.0 / 3.0) * eps2
            * g_inputParam[BETAV] * g_inputParam[BETAV]
            * lambda * (1.0 - 1.2 / (eps2 * tan(x2[j]) * tan(x2[j])))) / sqrt(rcyl);
        }

//ccm--no backward inflow of the corona
        if (x2[j] <= 0.5 * CONST_PI - atan(3.0 * g_inputParam[EPS]) ||
            x2[j] >= 0.5 * CONST_PI + atan(3.0 * g_inputParam[EPS])) {
          if (d->Vc[VX1][k][j][i] < 0.0) {
            d->Vc[VX1][k][j][i] = 0.0;
            d->Vc[VX2][k][j][i] = 0.0;
          }
        }
      }
    }
  }
}

#if BODY_FORCE != NO
/* ************************************************************************ */
void BodyForceVector(double *v, double *g, double x1, double x2, double x3)
/*
 *
 *
 *
 *************************************************************************** */
{
  g[IDIR] = -1.0 / (x1 * x1);
  g[JDIR] = 0.0;
  g[KDIR] = 0.0;
}

/* ************************************************************************ */
double BodyForcePotential(double x1, double x2, double x3)
/*
 *
 *
 *
 *************************************************************************** */
{
//  return -1.0 / x1;   /* Newtonian */

  return -1.0 / (x1 - 2.0);   //ccm--Paczynski-Wiita

//  return -(1.0 / 6.0) * (exp(6.0 / x1) - 1.0);   //csk/ccm--Kluzniak-Lee

//  double q = 1.25;   /* Kluzniak-Nordstrom */
//  return -1.0 / x1 + 0.5 * (q * q / (x1 * x1));
}
#endif

#if RADIATION_VAR_OPACITIES
/* cfa--Kramers ff+bf and Thomson in cm^2/g,
     kappa_ff = C_FF g_ff (1-Z)(1+X) rho T^-3.5
     kappa_bf = C_BF g_bf Z(1+X)/t   rho T^-3.5
     kappa_es = 0.2 (1+X)                        */
#define G_BF     1.0
#define G_FF     1.0
#define T_FACTOR 1.0e1     // guillotine factor

#define C_BF 4.34e25
#define C_FF 3.68e22

static const double K_BF = C_BF * G_BF * Z_MASSFRAC * (1.0 + X_MASSFRAC) / T_FACTOR;
static const double K_FF = C_FF * G_FF * (1.0 - Z_MASSFRAC) * (1.0 + X_MASSFRAC);
static const double K_ES = 0.2 * (1.0 + X_MASSFRAC);

/* ************************************************************** */
static double ComptonOpacity (double *v, double kappa_es)
/* cfa--Compton heating/cooling as an effective absorption opacity.
   Scattering is coherent in PLUTO, so it never exchanges energy.
   With
     kappa_c = kappa_es 4kT_r^4 / (m_e c^2 (T_g+T_r)(T_g^2+T_r^2))
   the absorption term rho kappa_c c (a_R T_g^4 - E_r) is exactly the
   nonrel. rate rho kappa_es c E_r 4k(T_g-T_r)/(m_e c^2). Needs ENR to
   be current in the implicit step, see rad_step.c.
   Above T_COMPTON_MAX the rate is held at its value there (corona is
   at ~1e11 K, far outside the validity), capping T_g inside the first
   form would let it grow as T_g^4 instead. */
{
  double Tg, Tr, Tr4, mc2, kappa_c;

  Tg  = GetTemperature(v[RHO], v[PRS]);
  Tr  = pow(MAX(v[ENR], 0.0) / g_radiationConst, 0.25);
  Tr4 = Tr*Tr*Tr*Tr;
  mc2 = CONST_me * CONST_c * CONST_c;

  if (Tg + Tr <= 0.0) return 0.0;

  if (Tg <= T_COMPTON_MAX) {
    kappa_c = kappa_es * 4.0 * CONST_kB * Tr4 / (mc2 * (Tg + Tr) * (Tg*Tg + Tr*Tr));
  } else if (Tr < T_COMPTON_MAX) {
    kappa_c = kappa_es * 4.0 * CONST_kB * Tr4 * (T_COMPTON_MAX - Tr)
              / (mc2 * (Tg*Tg*Tg*Tg - Tr4));
  } else {
    kappa_c = 0.0;
  }

  return MIN(kappa_c, kappa_es);   // scattering stays >= 0
}

/* ************************************************************** */
void UserDefOpacitiesAt(double *v, double x1, double x2, double *abs, double *scat)
/* cfa--opacities per unit mass in code units, with the position given
   explicitly. Also used for the kappa output in userdef_output.c. */
{
  double rho_cgs, T, kappa_ffbf, kappa_es, kappa_c, fd, gv, beta;

  rho_cgs = v[RHO] * UNIT_DENSITY;
  T       = MAX(GetTemperature(v[RHO], v[PRS]), T_OPAC_MIN);

  kappa_ffbf = (K_BF + K_FF) * rho_cgs * pow(T, -3.5);
  kappa_es   = K_ES;
  kappa_c    = ComptonOpacity(v, kappa_es);

/* decouple matter and radiation above ~0.9c. Plunging gas moves at
   several c in the PW potential, and the v^2/c^2 terms of the nonrel.
   module then blow up. Orbital speed is already 0.61c at R=6, so the
   threshold has to stay well above that. */
  beta = sqrt(v[VX1]*v[VX1] + v[VX2]*v[VX2] + v[VX3]*v[VX3]) / g_radC;
  gv   = 1.0 / (1.0 + exp(MIN((beta - BETA_DECOUPLE) / BETA_WIDTH, 50.0)));

/* energy exchange only in the disc, off below F_OPAC_MIN of the
   tracer (the corona was Compton cooled away otherwise) */
  fd = MIN(MAX(v[TRC], 0.0), 1.0);
  fd = (fd > F_OPAC_MIN) ? (fd - F_OPAC_MIN) / (1.0 - F_OPAC_MIN) : 0.0;

/* Compton moved from scattering to absorption, total stays Thomson.
   Thomson itself acts on all gas (gating it gave a dense RT-like
   sheet at the disc surface). */
  *abs  = gv * fd * (kappa_ffbf + kappa_c)      * UNIT_DENSITY * UNIT_LENGTH;
  *scat = gv * (kappa_es - fd * kappa_c)        * UNIT_DENSITY * UNIT_LENGTH;
}

/* ************************************************************** */
void UserDefOpacities(double *v, double *abs, double *scat)
/* called by the radiation module, (x1,x2) from g_i_rad and g_j */
{
    double x1 = g_radGrid->x[IDIR][g_i_rad];
    double x2 = g_radGrid->x[JDIR][g_j];

    UserDefOpacitiesAt(v, x1, x2, abs, scat);
}
#endif 

