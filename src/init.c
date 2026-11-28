#include <R.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
extern void russt_run(int *years, int *ages, double *m, double *r, double *q,
                      double *timing, double *index_epsilon, double *sr_config, double *rec_config, double *f,
                      double *weight, double *maturity, double *selectivity, double *index_timing, double *index_selectivity,
                      double *catch_obs, double *index_obs, double *sd, int *likelihood_mode,
                      double *numbers, double *catch_age, double *catch,
                      double *index, double *spawning, double *nll,
                      double *end_numbers, double *fishing, double *total,
                      double *catch_nll, double *index_nll, double *recruitment, double *produced, double *unfished_spawning, double *expected, double *rec_nll, int *status);
extern void russt_nll(int*, double*, double*, double*, int*, double*, int*);
extern void russt_age_comp(int*,int*,int*,double*,double*,int*,double*,double*,double*,double*,double*,double*,double*,int*);
extern void russt_gradient(int*,double*,double*,double*,double*,double*,double*,int*,double*,int*);
extern void russt_sr_gradient(int*,int*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,int*,double*,int*);
extern void russt_fleet_step(int*,int*,int*,int*,double*,double*,double*,double*,double*,double*,double*,double*,int*);
extern void russt_index_scale(int*,int*,double*,int*,double*,double*,double*,double*,int*,double*,double*,double*,int*);
extern void russt_fit_indices(int*,int*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,int*,double*,int*,double*,double*,double*,double*,double*,double*,double*,int*);
extern void russt_halibut_gradient(int*,double*,double*,double*,double*,double*,int*);
extern void russt_halibut_fit(int*,double*,double*,double*,double*,double*,int*,double*,double*,int*);
extern void russt_halibut(int*,double*,double*,int*,double*,int*);
extern void russt_pope_step(int*,int*,int*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,int*);
extern void russt_hybrid(int*,int*,int*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,int*);
extern void russt_projection(int*,int*,double*,double*,double*,double*,double*,double*,double*,int*);
extern void russt_index_variance(int*,double*,double*,double*,double*,double*,int*);
extern void russt_cod_biology(double*,double*,double*,double*,int*,double*,int*);
extern void russt_normal_key(int*,int*,double*,double*,double*,double*,int*);
extern void russt_cod_population(double*,double*,double*,double*,double*,double*,double*,int*,double*,int*);
extern void russt_cod_objective(int*,double*,double*,double*,double*,double*,double*,double*,double*,int*,double*,int*);
extern void russt_cod_gradient_active(int*,double*,double*,double*,int*,double*,int*);
extern void russt_cod_gradient(int*,double*,double*,double*,double*,int*);
extern void russt_cod_fit(int*,double*,double*,double*,double*,int*,double*,double*,double*,int*);
extern void russt_cod_hessian(int*,double*,double*,double*,int*,double*,double*,int*,double*,int*);
static const R_CMethodDef methods[] = {
  {"russt_cod_hessian", (DL_FUNC) &russt_cod_hessian, 10, NULL},
  {"russt_cod_fit", (DL_FUNC) &russt_cod_fit, 10, NULL},
  {"russt_cod_gradient_active", (DL_FUNC) &russt_cod_gradient_active, 7, NULL},
  {"russt_cod_gradient", (DL_FUNC) &russt_cod_gradient, 6, NULL},
  {"russt_cod_objective", (DL_FUNC) &russt_cod_objective, 12, NULL},
  {"russt_cod_population", (DL_FUNC) &russt_cod_population, 10, NULL},
  {"russt_normal_key", (DL_FUNC) &russt_normal_key, 7, NULL},
  {"russt_cod_biology", (DL_FUNC) &russt_cod_biology, 7, NULL},
  {"russt_hybrid", (DL_FUNC) &russt_hybrid, 19, NULL},
  {"russt_projection", (DL_FUNC) &russt_projection, 10, NULL},
  {"russt_index_variance", (DL_FUNC) &russt_index_variance, 7, NULL},
  {"russt_halibut_gradient", (DL_FUNC) &russt_halibut_gradient, 7, NULL},
  {"russt_halibut_fit", (DL_FUNC) &russt_halibut_fit, 10, NULL},
  {"russt_halibut", (DL_FUNC) &russt_halibut, 6, NULL},
  {"russt_pope_step", (DL_FUNC) &russt_pope_step, 20, NULL},
  {"russt_fit_indices", (DL_FUNC) &russt_fit_indices, 23, NULL},
  {"russt_index_scale", (DL_FUNC) &russt_index_scale, 13, NULL},
  {"russt_fleet_step", (DL_FUNC) &russt_fleet_step, 13, NULL},
  {"russt_sr_gradient", (DL_FUNC) &russt_sr_gradient, 21, NULL},
  {"russt_run", (DL_FUNC) &russt_run, 36, NULL},
  {"russt_nll", (DL_FUNC) &russt_nll, 7, NULL},
  {"russt_age_comp", (DL_FUNC) &russt_age_comp, 14, NULL},
  {"russt_gradient", (DL_FUNC) &russt_gradient, 10, NULL},
  {NULL, NULL, 0, NULL}
};
void attribute_visible R_init_RuSSt(DllInfo *dll) {
  R_registerRoutines(dll, methods, NULL, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
