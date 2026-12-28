#include <R_ext/Rdynload.h>

// Forwards R's routine registration to the Rust library (and keeps the linker
// from dropping it)
void R_init_ergmkit_extendr(void *dll);

void R_init_ergmkit(DllInfo *dll) {
  R_init_ergmkit_extendr(dll);
  // the routines are called by their R objects, never by a name's text
  R_forceSymbols(dll, TRUE);
}
