#pragma once

#include <stddef.h>

struct kdtree;

struct kdtree* kd_create(int k, const double* data, size_t ndata);

void kd_free(struct kdtree* tree);

int kd_nearest(const struct kdtree* kd, const double* pos, double* pos_out,
               size_t* idx_out);

int kd_nearest_range(const struct kdtree* kd, const double* pos, double range,
                     double* pos_out, size_t* idx_out, int max_res);
