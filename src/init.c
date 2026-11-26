#include <R.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
extern void russt_run(int*, int*, double*, double*, double*, double*, double*,
                      double*, double*, double*, double*, double*, double*,
                      double*, double*, double*, double*, double*, double*, int*);
static const R_CMethodDef methods[] = {
  {"russt_run", (DL_FUNC) &russt_run, 20, NULL},
  {NULL, NULL, 0, NULL}
};
void attribute_visible R_init_RuSSt(DllInfo *dll) {
  R_registerRoutines(dll, methods, NULL, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
