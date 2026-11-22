/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Integer samplers               *
 * ****************************** */

#ifndef _SAMPLE_Z_H
#define _SAMPLE_Z_H

#include <stdint.h>

/* A discrete Gaussian sample of the given center and width, from the secret
 * stream: it aborts if the stream is keyed with a public seed. */
int64_t sample_z(const double center, const double sigma);

#endif
