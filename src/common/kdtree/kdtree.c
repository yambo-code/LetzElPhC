#include "kdtree.h"

#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

struct kdnode
{
    size_t dir;
    int left;
    int right;
};

struct kdtree
{
    size_t dim;
    size_t count;
    struct kdnode* nodes;
    double* pts;
    size_t* orig_idx;
    int root;
};

static int pos_is_finite(const double* pos, size_t dim)
{
    for (size_t i = 0; i < dim; ++i)
    {
        if (!isfinite(pos[i]))
        {
            return 0;
        }
    }
    return 1;
}

static size_t pick_axis(const size_t* idx, size_t n, const double* pts,
                        size_t dim)
{
    size_t best_axis = 0;
    double best_span = -1.0;

    for (size_t d = 0; d < dim; ++d)
    {
        double mn = pts[idx[0] * dim + d];
        double mx = mn;
        for (size_t i = 1; i < n; ++i)
        {
            double v = pts[idx[i] * dim + d];
            if (v < mn)
            {
                mn = v;
            }
            if (v > mx)
            {
                mx = v;
            }
        }
        if (mx - mn > best_span)
        {
            best_span = mx - mn;
            best_axis = d;
        }
    }
    return best_axis;
}

static void partition_median(size_t* idx, size_t n, size_t mid,
                             const double* pts, size_t dim, size_t axis)
{
    size_t lo = 0;
    size_t hi = n - 1;

    while (lo < hi)
    {
        size_t pivot_pos = lo + (hi - lo) / 2;
        double pivot = pts[idx[pivot_pos] * dim + axis];
        size_t lt = lo;
        size_t i = lo;
        size_t gt = hi;

        while (i <= gt)
        {
            double val = pts[idx[i] * dim + axis];
            if (val < pivot)
            {
                size_t tmp = idx[lt];
                idx[lt] = idx[i];
                idx[i] = tmp;
                ++lt;
                ++i;
            }
            else if (val > pivot)
            {
                size_t tmp = idx[i];
                idx[i] = idx[gt];
                idx[gt] = tmp;
                if (gt == 0)
                {
                    break;
                }
                --gt;
            }
            else
            {
                ++i;
            }
        }

        if (mid < lt)
        {
            hi = lt - 1;
        }
        else if (mid > gt)
        {
            lo = gt + 1;
        }
        else
        {
            return;
        }
    }
}

static int build_rec(size_t* idx, size_t n, const double* src_pts, size_t dim,
                     struct kdnode* nodes, double* dst_pts, size_t* orig_idx,
                     int* next_node)
{
    if (n == 0)
    {
        return -1;
    }

    size_t axis = pick_axis(idx, n, src_pts, dim);
    size_t mid = n / 2;
    partition_median(idx, n, mid, src_pts, dim, axis);

    int cur = (*next_node)++;
    size_t p = idx[mid];

    memcpy(dst_pts + cur * dim, src_pts + p * dim, dim * sizeof(*dst_pts));
    orig_idx[cur] = p;
    nodes[cur].dir = axis;
    nodes[cur].left =
        build_rec(idx, mid, src_pts, dim, nodes, dst_pts, orig_idx, next_node);
    nodes[cur].right = build_rec(idx + mid + 1, n - mid - 1, src_pts, dim,
                                 nodes, dst_pts, orig_idx, next_node);
    return cur;
}

static void nearest_rec(const struct kdtree* kd, int node_idx,
                        const double* pos, int* best_idx, double* best_dist_sq)
{
    if (node_idx < 0)
    {
        return;
    }

    const struct kdnode* node = &kd->nodes[node_idx];
    const size_t dim = kd->dim;
    const double* npos = kd->pts + node_idx * dim;

    double dist_sq = 0.0;
    for (size_t i = 0; i < dim; ++i)
    {
        double diff = npos[i] - pos[i];
        dist_sq += diff * diff;
    }
    if (dist_sq < *best_dist_sq)
    {
        *best_dist_sq = dist_sq;
        *best_idx = node_idx;
        if (dist_sq == 0.0)
        {
            return;
        }
    }

    double dx = pos[node->dir] - npos[node->dir];
    int near_child = dx <= 0.0 ? node->left : node->right;
    int far_child = dx <= 0.0 ? node->right : node->left;

    nearest_rec(kd, near_child, pos, best_idx, best_dist_sq);
    if (dx * dx < *best_dist_sq)
    {
        nearest_rec(kd, far_child, pos, best_idx, best_dist_sq);
    }
}

static void range_rec(const struct kdtree* kd, int node_idx, const double* pos,
                      double range, double range_sq, double* pos_out,
                      size_t* idx_out, int max_res, int* nfound)
{
    if (node_idx < 0)
    {
        return;
    }

    const struct kdnode* node = &kd->nodes[node_idx];
    const size_t dim = kd->dim;
    const double* npos = kd->pts + node_idx * dim;

    double dist_sq = 0.0;
    for (size_t i = 0; i < dim; ++i)
    {
        double diff = npos[i] - pos[i];
        dist_sq += diff * diff;
    }
    if (dist_sq <= range_sq)
    {
        if (*nfound < max_res)
        {
            if (pos_out)
            {
                memcpy(pos_out + (*nfound) * dim, npos, dim * sizeof(*pos_out));
            }
            if (idx_out)
            {
                idx_out[*nfound] = kd->orig_idx[node_idx];
            }
        }
        ++(*nfound);
    }

    double dx = pos[node->dir] - npos[node->dir];
    int near_child = dx <= 0.0 ? node->left : node->right;
    int far_child = dx <= 0.0 ? node->right : node->left;

    range_rec(kd, near_child, pos, range, range_sq, pos_out, idx_out, max_res,
              nfound);
    if (fabs(dx) <= range)
    {
        range_rec(kd, far_child, pos, range, range_sq, pos_out, idx_out,
                  max_res, nfound);
    }
}

struct kdtree* kd_create(int k, const double* data, size_t ndata)
{
    const size_t max_nodes = INT_MAX;
    if (k <= 0 || ndata > max_nodes || (ndata > 0 && !data))
    {
        return NULL;
    }

    size_t dim = k;
    if (ndata > 0 && ndata > SIZE_MAX / dim / sizeof(double))
    {
        return NULL;
    }

    for (size_t i = 0; i < ndata * dim; ++i)
    {
        if (!isfinite(data[i]))
        {
            return NULL;
        }
    }

    struct kdtree* tree = calloc(1, sizeof(*tree));
    if (!tree)
    {
        return NULL;
    }

    tree->dim = dim;
    tree->count = ndata;
    tree->root = -1;

    if (ndata == 0)
    {
        return tree;
    }

    tree->nodes = malloc(ndata * sizeof(*tree->nodes));
    tree->pts = malloc(ndata * dim * sizeof(*tree->pts));
    tree->orig_idx = malloc(ndata * sizeof(*tree->orig_idx));
    size_t* idx = malloc(ndata * sizeof(*idx));
    if (!tree->nodes || !tree->pts || !tree->orig_idx || !idx)
    {
        free(idx);
        kd_free(tree);
        return NULL;
    }

    for (size_t i = 0; i < ndata; ++i)
    {
        idx[i] = i;
    }

    int next_node = 0;
    tree->root = build_rec(idx, ndata, data, dim, tree->nodes, tree->pts,
                           tree->orig_idx, &next_node);
    free(idx);
    return tree;
}

void kd_free(struct kdtree* tree)
{
    if (!tree)
    {
        return;
    }
    free(tree->nodes);
    free(tree->pts);
    free(tree->orig_idx);
    free(tree);
}

int kd_nearest(const struct kdtree* kd, const double* pos, double* pos_out,
               size_t* idx_out)
{
    if (!kd || kd->dim == 0 || !pos || kd->root < 0 ||
        !pos_is_finite(pos, kd->dim))
    {
        return 0;
    }

    int best_idx = kd->root;
    const double* rpos = kd->pts + best_idx * kd->dim;
    double best_dist_sq = 0.0;
    for (size_t i = 0; i < kd->dim; ++i)
    {
        double diff = rpos[i] - pos[i];
        best_dist_sq += diff * diff;
    }

    if (best_dist_sq > 0.0)
    {
        nearest_rec(kd, kd->root, pos, &best_idx, &best_dist_sq);
    }

    if (pos_out)
    {
        memcpy(pos_out, kd->pts + best_idx * kd->dim,
               kd->dim * sizeof(*pos_out));
    }
    if (idx_out)
    {
        *idx_out = kd->orig_idx[best_idx];
    }
    return 1;
}

int kd_nearest_range(const struct kdtree* kd, const double* pos, double range,
                     double* pos_out, size_t* idx_out, int max_res)
{
    if (!kd || kd->dim == 0 || !pos || max_res < 0 || !(range >= 0.0) ||
        !pos_is_finite(pos, kd->dim))
    {
        return -1;
    }
    if (kd->root < 0)
    {
        return 0;
    }

    int nfound = 0;
    range_rec(kd, kd->root, pos, range, range * range, pos_out, idx_out,
              max_res, &nfound);
    return nfound;
}
