#include "indri.h"

#include <R_ext/Rdynload.h>

static const R_CallMethodDef calls[] = {
  {"indri_reml_fit", (DL_FUNC) &indri_reml_fit, 6},
  {"indri_reml_at", (DL_FUNC) &indri_reml_at, 2},
  {NULL, NULL, 0}
};

extern "C" void R_init_stanimal(DllInfo* dll) {
  R_registerRoutines(dll, NULL, calls, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
