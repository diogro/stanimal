// The routines of indri's REML solver that stanimal calls, registered in
// init.cpp. `reml.cpp` and `common.h` are exact copies of indri's files and
// include this header by its indri name; see DEVELOPMENT.md.
#ifndef INDRI_H
#define INDRI_H

// without this, Rinternals.h defines macros such as length()
#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#include <Rinternals.h>

extern "C" {
SEXP indri_reml_fit(SEXP data, SEXP start, SEXP given, SEXP residual,
                    SEXP max_iter, SEXP gain_tol);
SEXP indri_reml_at(SEXP data, SEXP par);
}

#endif
