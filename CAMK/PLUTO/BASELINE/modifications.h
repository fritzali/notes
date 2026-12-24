#ifndef MODIFICATIONS_H
#define MODIFICATIONS_H

/* cfa--budget terms, summed over the steps between two outputs and
   written to budget.out with every output, see init.c */

#define BUD_M_IN      0   // mass through the inner face, positive inward
#define BUD_M_OUT     1   // mass through the outer face, positive outward
#define BUD_R_IN      2   // radiation energy through the inner face, positive inward
#define BUD_R_OUT     3   // radiation energy through the outer face, positive outward
#define BUD_M_DFLOOR  4   // mass added by the density floor
#define BUD_E_DFLOOR  5   // gas energy added by the density floor
#define BUD_E_TFLOOR  6   // gas energy added by the temperature floor
#define BUD_Q_VISC    7   // viscous heating
#define BUD_Q_RAD     8   // gas energy given to the radiation in the implicit step
#define NBUDGET       9

/* weight of one stage in the final RK2 update, U = U0 + dt (L0 + L1)/2 */
#if TIME_STEPPING == RK2
 #define BUDGET_W  0.5
#else
 #define BUDGET_W  1.0
#endif

void BudgetAdd  (int n, double val);
void BudgetWrite (void);
Grid *BudgetGrid (void);

#if RADIATION_VAR_OPACITIES
void UserDefOpacitiesAt(double *v, double x1, double x2, double *abs, double *scat);
#endif

#endif

