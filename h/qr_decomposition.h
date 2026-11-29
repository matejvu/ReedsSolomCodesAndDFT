#ifndef QR_DECOMPOSITION_H
#define QR_DECOMPOSITION_H

#include "finite_field_arithmetic.h"
#include "utils.h"

void gram_schmidt_procedure(ff_elem** A, ff_elem** Q, ff_elem** R, uint64_t m, uint64_t n);

ff_elem* take_column(ff_elem** A, uint64_t n, uint64_t m, uint64_t col);

#endif /* QR_DECOMPOSITION_H */
