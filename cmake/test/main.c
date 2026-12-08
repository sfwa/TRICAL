#include <math.h>
#include <stdio.h>

#include "TRICAL.h"

int main(void) {
    if (TRICAL_VERSION < 20000 || TRICAL_VERSION_STRING[0] == '\0') {
        fprintf(stderr, "unexpected version: %d (%s)\n", TRICAL_VERSION, TRICAL_VERSION_STRING);
        return 1;
    }

    TRICAL_instance_t inst;
    float in[3] = {1.0f, 0.0f, 0.0f};
    float out[3] = {0.0f, 0.0f, 0.0f};
    TRICAL_init(&inst);
    TRICAL_measurement_calibrate(&inst, in, out);

    if (fabsf(out[0] - 1.0f) > 1e-6f || fabsf(out[1]) > 1e-6f || fabsf(out[2]) > 1e-6f) {
        fprintf(stderr, "unexpected calibrated output: %f %f %f\n",
                (double)out[0], (double)out[1], (double)out[2]);
        return 1;
    }
    return 0;
}
