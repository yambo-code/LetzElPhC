// routines for wigner seitz cells
//
//
#include "wigner_seitz.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#include "common/ELPH_timers.h"
#include "common/constants.h"
#include "common/error.h"
#include "common/kdtree/kdtree.h"
#include "common/numerical_func.h"
#include "elphC.h"

#define WS_SUPERCELL_SEARCH_SIZE 6
#define WS1_SEARCH_SIZE 6
// we do searching from [-WS_SUPERCELL_SEARCH_SIZE, WS_SUPERCELL_SEARCH_SIZE]
//

static struct kdtree* setup_ws_tree(const ND_int* grid,
                                    const ELPH_float* lat_vecs,
                                    const ND_int ws_ssize);

static ND_int get_ws_nearest_superlat(const struct kdtree* tree,
                                      const double* query_pnt, const double eps,
                                      double* pts_buf, ND_int max_pts);

ND_int build_wigner_seitz_vectors(const ND_int* grid,
                                  const ELPH_float* lat_vecs, double eps,
                                  const ELPH_float* rvec_m, ND_int nrvec_m,
                                  const ELPH_float* rvec_n, ND_int nrvec_n,
                                  ND_int** ws_vecs, ND_int** ws_degen)
{
    // Note. you need to free buffer allocated outside of this functions
    // find all vectors T such that |r_m-(r_n+R+T)|(or |(r_n+R+T)-r_m|) is
    // is mim for a given grid, R vecs are miller indices given by
    // "get_miller_idx" function "common/numerical_func.c"
    // R+T are the wigner seitz vectors for particular atomic position.
    //
    // Eq. 46 of G Pizzi et al 2020 J. Phys.: Condens. Matter 32 165902
    //
    // NM : we assume that order of R vecs is (X,Y,Z) in row major i.e
    // Rz variying fast followed by Ry and then Rx
    //
    // rvec_m and rvec_n are in cart units
    // must free ws_vecs and ws_degen outside of the function
    // ws_degen has a size = grid[0]*grid[1]*grid[2]*nrvec_n*nrvec_m with
    // ws_degen[i] (Rx,Ry,Rz,nrvec_m, nrvec_n) give the degeneracy of R point.
    // ws_vecs has as size = 3*sum(ws_degen)
    // return sum(ws_degen)
    //
    ELPH_start_clock("Wigner seitz");

    struct kdtree* tree =
        setup_ws_tree(grid, lat_vecs, WS_SUPERCELL_SEARCH_SIZE);
    if (!tree)
    {
        error_msg("Buildling KD Tree for wigner seitz cell failed.");
    }

    ELPH_float blat[9];
    reciprocal_vecs(lat_vecs, blat);
    // remove 2*pi
    for (ND_int xi = 0; xi < 9; ++xi)
    {
        blat[xi] /= (2 * ELPH_PI);
    }

    const ELPH_float zerovec[3] = {0.0, 0.0, 0.0};
    // create a tmp buffer to read points.
    size_t tree_count = 2 * WS_SUPERCELL_SEARCH_SIZE + 1;
    tree_count = tree_count * tree_count * tree_count;
    double* pts_buf = malloc(3 * tree_count * sizeof(*pts_buf));
    CHECK_ALLOC(pts_buf);
    //
    //
    if (!rvec_m)
    {
        nrvec_m = 1;
        rvec_m = zerovec;
    }
    if (!rvec_n)
    {
        nrvec_n = 1;
        rvec_n = zerovec;
    }
    //
    const ND_int nRpts = grid[0] * grid[1] * grid[2];
    const ND_int nRmnpts = nRpts * nrvec_m * nrvec_n;
    //
    // intially allocated 2*nRmnpts ws vectors. if more
    // needed, we can realloc.
    ND_int ws_vec_size = nRmnpts * 2;

    ND_int* ws_vec_buf = malloc(3 * ws_vec_size * sizeof(*ws_vec_buf));
    CHECK_ALLOC(ws_vec_buf);

    ND_int* ws_degen_buf = calloc(nRmnpts, sizeof(*ws_degen_buf));
    CHECK_ALLOC(ws_degen_buf);
    *ws_degen = ws_degen_buf;
    //
    ND_int nws_vec_found = 0;
    //
    ND_int Gridyz = grid[1] * grid[2];
    //
    for (ND_int i = 0; i < nRpts; ++i)
    {
        ND_int Rx = i / Gridyz;
        ND_int Ry = (i % Gridyz) / grid[2];
        ND_int Rz = (i % Gridyz) % grid[2];
        //
        Rx = get_miller_idx(Rx, grid[0]);
        Ry = get_miller_idx(Ry, grid[1]);
        Rz = get_miller_idx(Rz, grid[2]);
        //
        ELPH_float Rvec[3];
        Rvec[0] = lat_vecs[0] * Rx + lat_vecs[1] * Ry + lat_vecs[2] * Rz;
        Rvec[1] = lat_vecs[3] * Rx + lat_vecs[4] * Ry + lat_vecs[5] * Rz;
        Rvec[2] = lat_vecs[6] * Rx + lat_vecs[7] * Ry + lat_vecs[8] * Rz;
        //
        for (ND_int im = 0; im < nrvec_m; ++im)
        {
            for (ND_int in = 0; in < nrvec_n; ++in)
            {
                ND_int ishift = in + im * nrvec_n + i * nrvec_m * nrvec_n;
                double query_pnt[3];
                query_pnt[0] =
                    rvec_m[3 * im + 0] - rvec_n[3 * in + 0] - Rvec[0];
                query_pnt[1] =
                    rvec_m[3 * im + 1] - rvec_n[3 * in + 1] - Rvec[1];
                query_pnt[2] =
                    rvec_m[3 * im + 2] - rvec_n[3 * in + 2] - Rvec[2];
                // find the norm of query point
                double query_norm2 = sqrt(dot3_macro(query_pnt, query_pnt));
                //
                ND_int i_ws_found = get_ws_nearest_superlat(
                    tree, query_pnt, eps * query_norm2 + 1e-8, pts_buf,
                    tree_count);
                if (0 == i_ws_found)
                {
                    error_msg("No Wigner Seitz vector found.");
                }
                //
                ws_degen_buf[ishift] = i_ws_found;
                if (nws_vec_found + i_ws_found > ws_vec_size)
                {
                    // realloc.
                    ws_vec_size = ws_vec_size + (MAX(nRmnpts, i_ws_found));
                    ND_int* realloc_ptr = realloc(
                        ws_vec_buf, 3 * ws_vec_size * sizeof(*ws_vec_buf));
                    if (!realloc_ptr)
                    {
                        free(ws_vec_buf);
                    }
                    CHECK_ALLOC(realloc_ptr);
                    ws_vec_buf = realloc_ptr;
                }
                // Copy the wigner seitz vectors.
                for (ND_int ii = 0; ii < i_ws_found; ++ii)
                {
                    //
                    ELPH_float tmp_out[3];
                    tmp_out[0] = blat[0] * pts_buf[3 * ii] +
                                 blat[3] * pts_buf[3 * ii + 1] +
                                 blat[6] * pts_buf[3 * ii + 2];
                    tmp_out[1] = blat[1] * pts_buf[3 * ii] +
                                 blat[4] * pts_buf[3 * ii + 1] +
                                 blat[7] * pts_buf[3 * ii + 2];
                    tmp_out[2] = blat[2] * pts_buf[3 * ii] +
                                 blat[5] * pts_buf[3 * ii + 1] +
                                 blat[8] * pts_buf[3 * ii + 2];
                    //
                    ws_vec_buf[3 * nws_vec_found] = rint(tmp_out[0]);
                    ws_vec_buf[3 * nws_vec_found + 1] = rint(tmp_out[1]);
                    ws_vec_buf[3 * nws_vec_found + 2] = rint(tmp_out[2]);
                    // Do a sanity check
                    tmp_out[0] -= ws_vec_buf[3 * nws_vec_found];
                    tmp_out[1] -= ws_vec_buf[3 * nws_vec_found + 1];
                    tmp_out[2] -= ws_vec_buf[3 * nws_vec_found + 2];
                    if (fabs(tmp_out[0]) > 1e-3 || fabs(tmp_out[1]) > 1e-3 ||
                        fabs(tmp_out[2]) > 1e-3)
                    {
                        error_msg(
                            "Something wrong with kdtree. not a lattice "
                            "vector.");
                    }
                    //
                    ++nws_vec_found;
                }
            }
        }
    }

    // shrink the buffer
    if (nws_vec_found)
    {
        ND_int* realloc_ptr =
            realloc(ws_vec_buf, 3 * nws_vec_found * sizeof(*ws_vec_buf));
        if (realloc_ptr)
        {
            ws_vec_buf = realloc_ptr;
        }
    }
    // set the ws_vec pointer
    *ws_vecs = ws_vec_buf;
    //

    free(pts_buf);
    kd_free(tree);
    //
    ELPH_stop_clock("Wigner seitz");
    return nws_vec_found;
}

void init_dvscf_ws_table(struct dvscf_ws_data* ws)
{
    if (!ws)
    {
        return;
    }
    memset(ws, 0, sizeof(*ws));
    ws->n0_shifts = NULL;
    ws->tau_crys = NULL;
    ws->cand_offsets = NULL;
    ws->cand_vecs = NULL;
    ws->cand_cart = NULL;
}

void free_dvscf_ws_table(struct dvscf_ws_data* ws)
{
    if (!ws)
    {
        return;
    }
    free(ws->n0_shifts);
    free(ws->tau_crys);
    free(ws->cand_offsets);
    free(ws->cand_vecs);
    free(ws->cand_cart);
    memset(ws, 0, sizeof(*ws));
}

void build_dvscf_ws_table(const ND_int* qgrid, const ND_int* fft_dims,
                          const ND_int nfftz_loc, const ND_int nfftz_loc_shift,
                          const ELPH_float* lat_vecs, double eps,
                          const ELPH_float* atomic_pos, const ND_int natom,
                          struct dvscf_ws_data* ws)
{
    // Builds the exact O(N_at*N_FFT + N_R) dVscf Wigner-Seitz table:
    //   1) For each (ia, r), store one nearest primitive shift n_0 in
    //      WS_1(r - tau_ia) and track exact max |dr_0| and |dr_0[d]| bounds.
    //   2) For each coarse cell R_s in [0, N_1)x[0, N_2)x[0, N_3), store all
    //      supercell vectors v = R_s + T' that can win or tie for any dr_0
    //      within those bounds (zero false negatives by Cauchy-Schwarz +
    //      component-wise box bound).
    ELPH_start_clock("WS1 dvscf shifts");

    memset(ws, 0, sizeof(*ws));
    ws->eps = eps;
    for (ND_int d = 0; d < 9; ++d)
    {
        ws->lat_vecs[d] = lat_vecs[d];
    }

    size_t ws1_side = 2 * WS1_SEARCH_SIZE + 1;
    size_t ws1_npts = ws1_side * ws1_side * ws1_side;
    double* treepoints = malloc(3 * ws1_npts * sizeof(*treepoints));
    CHECK_ALLOC(treepoints);

    size_t ipt = 0;
    for (ND_int i = -WS1_SEARCH_SIZE; i <= WS1_SEARCH_SIZE; ++i)
    {
        for (ND_int j = -WS1_SEARCH_SIZE; j <= WS1_SEARCH_SIZE; ++j)
        {
            for (ND_int k = -WS1_SEARCH_SIZE; k <= WS1_SEARCH_SIZE; ++k)
            {
                treepoints[3 * ipt + 0] = ws->lat_vecs[0] * i +
                                          ws->lat_vecs[1] * j +
                                          ws->lat_vecs[2] * k;
                treepoints[3 * ipt + 1] = ws->lat_vecs[3] * i +
                                          ws->lat_vecs[4] * j +
                                          ws->lat_vecs[5] * k;
                treepoints[3 * ipt + 2] = ws->lat_vecs[6] * i +
                                          ws->lat_vecs[7] * j +
                                          ws->lat_vecs[8] * k;
                ++ipt;
            }
        }
    }

    struct kdtree* tree = kd_create(3, treepoints, ws1_npts);
    free(treepoints);
    if (!tree)
    {
        error_msg("Building KD Tree for primitive Wigner seitz cell failed.");
    }

    const double* lat = ws->lat_vecs;
    double blat[9];
    blat[0] = lat[4] * lat[8] - lat[7] * lat[5];
    blat[3] = lat[7] * lat[2] - lat[1] * lat[8];
    blat[6] = lat[1] * lat[5] - lat[4] * lat[2];
    blat[1] = lat[5] * lat[6] - lat[8] * lat[3];
    blat[4] = lat[8] * lat[0] - lat[2] * lat[6];
    blat[7] = lat[2] * lat[3] - lat[5] * lat[0];
    blat[2] = lat[3] * lat[7] - lat[6] * lat[4];
    blat[5] = lat[6] * lat[1] - lat[0] * lat[7];
    blat[8] = lat[0] * lat[4] - lat[3] * lat[1];
    const double det = lat[0] * blat[0] + lat[3] * blat[3] + lat[6] * blat[6];
    if (fabs(det) < 1e-30)
    {
        error_msg("Singular lattice vectors in build_dvscf_ws_table.");
    }
    const double inv_det = 1.0 / det;
    for (ND_int xi = 0; xi < 9; ++xi)
    {
        blat[xi] *= inv_det;
    }

    double* tau_crys = malloc(3 * natom * sizeof(*tau_crys));
    CHECK_ALLOC(tau_crys);
    for (ND_int ia = 0; ia < natom; ++ia)
    {
        const ELPH_float* pos = atomic_pos + 3 * ia;
        tau_crys[3 * ia + 0] =
            blat[0] * pos[0] + blat[3] * pos[1] + blat[6] * pos[2];
        tau_crys[3 * ia + 1] =
            blat[1] * pos[0] + blat[4] * pos[1] + blat[7] * pos[2];
        tau_crys[3 * ia + 2] =
            blat[2] * pos[0] + blat[5] * pos[1] + blat[8] * pos[2];
    }

    const ND_int nfft_loc = fft_dims[0] * fft_dims[1] * nfftz_loc;
    const ND_int FFTyz = fft_dims[1] * nfftz_loc;
    const ND_int n_entries = natom * nfft_loc;
    const double inv_fx = 1.0 / fft_dims[0];
    const double inv_fy = 1.0 / fft_dims[1];
    const double inv_fz = 1.0 / fft_dims[2];

    int* n0_buf = NULL;
    if (n_entries > 0)
    {
        n0_buf = malloc(3 * n_entries * sizeof(*n0_buf));
        CHECK_ALLOC(n0_buf);
    }

    double nearest_pos[3];
    double dr_max[3] = {0.0, 0.0, 0.0};
    double R_ws1 = 0.0;

    for (ND_int ia = 0; ia < natom; ++ia)
    {
        const double* tc = tau_crys + 3 * ia;
        for (ND_int ir = 0; ir < nfft_loc; ++ir)
        {
            const ND_int entry = ia * nfft_loc + ir;
            const ND_int ix = ir / FFTyz;
            const ND_int iy = (ir % FFTyz) / nfftz_loc;
            const ND_int iz = nfftz_loc_shift + (ir % FFTyz) % nfftz_loc;

            double diff_crys[3];
            diff_crys[0] = ix * inv_fx - tc[0];
            diff_crys[1] = iy * inv_fy - tc[1];
            diff_crys[2] = iz * inv_fz - tc[2];

            double base_n[3], frac_crys[3];
            for (ND_int d = 0; d < 3; ++d)
            {
                base_n[d] = floor(diff_crys[d]);
                frac_crys[d] = diff_crys[d] - base_n[d];
            }

            double query_pnt[3];
            query_pnt[0] = ws->lat_vecs[0] * frac_crys[0] +
                           ws->lat_vecs[1] * frac_crys[1] +
                           ws->lat_vecs[2] * frac_crys[2];
            query_pnt[1] = ws->lat_vecs[3] * frac_crys[0] +
                           ws->lat_vecs[4] * frac_crys[1] +
                           ws->lat_vecs[5] * frac_crys[2];
            query_pnt[2] = ws->lat_vecs[6] * frac_crys[0] +
                           ws->lat_vecs[7] * frac_crys[1] +
                           ws->lat_vecs[8] * frac_crys[2];

            if (!kd_nearest(tree, query_pnt, nearest_pos, NULL))
            {
                error_msg("Nearest neighbor search failed.");
            }

            double tmp_out[3];
            tmp_out[0] = blat[0] * nearest_pos[0] + blat[3] * nearest_pos[1] +
                         blat[6] * nearest_pos[2];
            tmp_out[1] = blat[1] * nearest_pos[0] + blat[4] * nearest_pos[1] +
                         blat[7] * nearest_pos[2];
            tmp_out[2] = blat[2] * nearest_pos[0] + blat[5] * nearest_pos[1] +
                         blat[8] * nearest_pos[2];

            for (ND_int d = 0; d < 3; ++d)
            {
                double n_frac = rint(tmp_out[d]);
                if (fabs(tmp_out[d] - n_frac) > 1e-3)
                {
                    error_msg(
                        "Something wrong with kdtree. not a lattice vector.");
                }
                double n_tot = base_n[d] + n_frac;
                if (fabs(n_tot) > INT_MAX / 2)
                {
                    error_msg("WS1 shift integer overflow.");
                }
                n0_buf[3 * entry + d] = rint(n_tot);
            }

            double dx = query_pnt[0] - nearest_pos[0];
            double dy = query_pnt[1] - nearest_pos[1];
            double dz = query_pnt[2] - nearest_pos[2];
            if (fabs(dx) > dr_max[0])
            {
                dr_max[0] = fabs(dx);
            }
            if (fabs(dy) > dr_max[1])
            {
                dr_max[1] = fabs(dy);
            }
            if (fabs(dz) > dr_max[2])
            {
                dr_max[2] = fabs(dz);
            }
            double r_norm = sqrt(dx * dx + dy * dy + dz * dz);
            if (r_norm > R_ws1)
            {
                R_ws1 = r_norm;
            }
        }
    }
    kd_free(tree);

    // Small safety margin for floating-point rounding in exact candidate filter
    for (ND_int d = 0; d < 3; ++d)
    {
        dr_max[d] = dr_max[d] * (1.0 + 1e-6) + 1e-7;
    }
    R_ws1 = R_ws1 * (1.0 + 1e-6) + 1e-7;

    // Step 2: Build O(N_R) candidate list per R_s
    const ND_int qx = qgrid[0];
    const ND_int qy = qgrid[1];
    const ND_int qz = qgrid[2];
    const ND_int nRpts = qx * qy * qz;
    const ND_int Gridyz = qy * qz;

    ND_int* cand_offsets = malloc((nRpts + 1) * sizeof(*cand_offsets));
    CHECK_ALLOC(cand_offsets);
    ND_int cand_cap = MAX(nRpts * 4, 16);
    ND_int* cand_vecs = malloc(3 * cand_cap * sizeof(*cand_vecs));
    CHECK_ALLOC(cand_vecs);
    double* cand_cart = malloc(3 * cand_cap * sizeof(*cand_cart));
    CHECK_ALLOC(cand_cart);

    ND_int n_cands = 0;
    ND_int max_cands = 0;

    double B_norm[3];
    for (ND_int d = 0; d < 3; ++d)
    {
        const double bx = blat[0 * 3 + d];
        const double by = blat[1 * 3 + d];
        const double bz = blat[2 * 3 + d];
        B_norm[d] = sqrt(bx * bx + by * by + bz * bz) * (1.0 + 1e-6) / qgrid[d];
    }

    for (ND_int i = 0; i < nRpts; ++i)
    {
        cand_offsets[i] = n_cands;
        const ND_int Rx = get_miller_idx(i / Gridyz, qx);
        const ND_int Ry = get_miller_idx((i % Gridyz) / qz, qy);
        const ND_int Rz = get_miller_idx((i % Gridyz) % qz, qz);
        const double center[3] = {-(double)Rx / qx, -(double)Ry / qy,
                                  -(double)Rz / qz};

        // First find closest supercell image v_0 to the origin
        double v0_2 = DBL_MAX;
        double v0[3] = {0.0, 0.0, 0.0};
        for (ND_int mx = -1; mx <= 1; ++mx)
        {
            const ND_int vx = Rx + mx * qx;
            for (ND_int my = -1; my <= 1; ++my)
            {
                const ND_int vy = Ry + my * qy;
                for (ND_int mz = -1; mz <= 1; ++mz)
                {
                    const ND_int vz = Rz + mz * qz;
                    const double cx = lat[0] * vx + lat[1] * vy + lat[2] * vz;
                    const double cy = lat[3] * vx + lat[4] * vy + lat[5] * vz;
                    const double cz = lat[6] * vx + lat[7] * vy + lat[8] * vz;
                    const double v2 = cx * cx + cy * cy + cz * cz;
                    if (v2 < v0_2)
                    {
                        v0_2 = v2;
                        v0[0] = cx;
                        v0[1] = cy;
                        v0[2] = cz;
                    }
                }
            }
        }

        const double R0 = sqrt(v0_2);
        if (R0 > 0.0)
        {
            ND_int m0_lo[3], m0_hi[3];
            bool need_expand = false;
            for (ND_int d = 0; d < 3; ++d)
            {
                const double half = B_norm[d] * R0;
                m0_lo[d] = (ND_int)floor(center[d] - half - 1e-9);
                m0_hi[d] = (ND_int)ceil(center[d] + half + 1e-9);
                if (m0_lo[d] < -1 || m0_hi[d] > 1)
                {
                    need_expand = true;
                }
            }
            if (need_expand)
            {
                for (ND_int mx = m0_lo[0]; mx <= m0_hi[0]; ++mx)
                {
                    const ND_int vx = Rx + mx * qx;
                    for (ND_int my = m0_lo[1]; my <= m0_hi[1]; ++my)
                    {
                        const ND_int vy = Ry + my * qy;
                        for (ND_int mz = m0_lo[2]; mz <= m0_hi[2]; ++mz)
                        {
                            const ND_int vz = Rz + mz * qz;
                            const double cx =
                                lat[0] * vx + lat[1] * vy + lat[2] * vz;
                            const double cy =
                                lat[3] * vx + lat[4] * vy + lat[5] * vz;
                            const double cz =
                                lat[6] * vx + lat[7] * vy + lat[8] * vz;
                            const double v2 = cx * cx + cy * cy + cz * cz;
                            if (v2 < v0_2)
                            {
                                v0_2 = v2;
                                v0[0] = cx;
                                v0[1] = cy;
                                v0[2] = cz;
                            }
                        }
                    }
                }
            }
        }

        const double v0_norm = sqrt(v0_2);
        const double t_max = fabs(eps) * (v0_norm + R_ws1) + 1e-8;
        const double rhs =
            2.0 * t_max * (v0_norm + R_ws1) + t_max * t_max + 1e-12;
        const double R_max =
            R_ws1 + sqrt((v0_norm + R_ws1) * (v0_norm + R_ws1) + rhs);

        ND_int m_lo[3], m_hi[3];
        for (ND_int d = 0; d < 3; ++d)
        {
            const double half = B_norm[d] * R_max;
            m_lo[d] = (ND_int)floor(center[d] - half - 1e-9);
            m_hi[d] = (ND_int)ceil(center[d] + half + 1e-9);
        }

        // Keep every v = R_s + T' that can tie or beat v_0 for any valid
        // dr_0
        ND_int found_i = 0;
        for (ND_int mx = m_lo[0]; mx <= m_hi[0]; ++mx)
        {
            const ND_int vx = Rx + mx * qx;
            for (ND_int my = m_lo[1]; my <= m_hi[1]; ++my)
            {
                const ND_int vy = Ry + my * qy;
                for (ND_int mz = m_lo[2]; mz <= m_hi[2]; ++mz)
                {
                    const ND_int vz = Rz + mz * qz;
                    const double cx = lat[0] * vx + lat[1] * vy + lat[2] * vz;
                    const double cy = lat[3] * vx + lat[4] * vy + lat[5] * vz;
                    const double cz = lat[6] * vx + lat[7] * vy + lat[8] * vz;
                    const double v2 = cx * cx + cy * cy + cz * cz;

                    const double ux = cx - v0[0];
                    const double uy = cy - v0[1];
                    const double uz = cz - v0[2];
                    const double u_norm = sqrt(ux * ux + uy * uy + uz * uz);
                    const double s_box = dr_max[0] * fabs(ux) +
                                         dr_max[1] * fabs(uy) +
                                         dr_max[2] * fabs(uz);
                    const double s_sph = R_ws1 * u_norm;
                    const double s_bound = MIN(s_box, s_sph);

                    if (v2 - v0_2 - 2.0 * s_bound <= rhs)
                    {
                        if (n_cands + 1 > cand_cap)
                        {
                            cand_cap *= 2;
                            ND_int* rv = realloc(
                                cand_vecs, 3 * cand_cap * sizeof(*cand_vecs));
                            if (!rv)
                            {
                                free(cand_vecs);
                            }
                            CHECK_ALLOC(rv);
                            cand_vecs = rv;
                            double* rc = realloc(
                                cand_cart, 3 * cand_cap * sizeof(*cand_cart));
                            if (!rc)
                            {
                                free(cand_cart);
                            }
                            CHECK_ALLOC(rc);
                            cand_cart = rc;
                        }
                        cand_vecs[3 * n_cands + 0] = vx;
                        cand_vecs[3 * n_cands + 1] = vy;
                        cand_vecs[3 * n_cands + 2] = vz;
                        cand_cart[3 * n_cands + 0] = cx;
                        cand_cart[3 * n_cands + 1] = cy;
                        cand_cart[3 * n_cands + 2] = cz;
                        ++n_cands;
                        ++found_i;
                    }
                }
            }
        }
        if (found_i == 0)
        {
            error_msg("No supercell WS candidate found.");
        }
        if (found_i > max_cands)
        {
            max_cands = found_i;
        }
    }
    cand_offsets[nRpts] = n_cands;

    if (n_cands > 0)
    {
        ND_int* rv = realloc(cand_vecs, 3 * n_cands * sizeof(*rv));
        if (rv)
        {
            cand_vecs = rv;
        }
        double* rc = realloc(cand_cart, 3 * n_cands * sizeof(*rc));
        if (rc)
        {
            cand_cart = rc;
        }
    }

    ws->n0_shifts = n0_buf;
    ws->tau_crys = tau_crys;
    ws->cand_offsets = cand_offsets;
    ws->cand_vecs = cand_vecs;
    ws->cand_cart = cand_cart;
    ws->n_cands = n_cands;
    ws->max_cands = max_cands;

    ELPH_stop_clock("WS1 dvscf shifts");
}

/* Static functions */

static struct kdtree* setup_ws_tree(const ND_int* grid,
                                    const ELPH_float* lat_vecs,
                                    const ND_int ws_ssize)
{
    // build a kdree for superlattice search
    ELPH_float superlat_vecs[9];
    // a[:,i] are latvecs
    for (ND_int i = 0; i < 3; ++i)
    {
        for (ND_int j = 0; j < 3; ++j)
        {
            superlat_vecs[j * 3 + i] = lat_vecs[j * 3 + i] * grid[i];
        }
    }
    //
    size_t side = 2 * ws_ssize + 1;
    size_t npts = side * side * side;
    double* treepoints = malloc(3 * npts * sizeof(*treepoints));
    if (!treepoints)
    {
        return NULL;
    }

    size_t ipt = 0;
    for (ND_int i = -ws_ssize; i < ws_ssize + 1; ++i)
    {
        for (ND_int j = -ws_ssize; j < ws_ssize + 1; ++j)
        {
            for (ND_int k = -ws_ssize; k < ws_ssize + 1; ++k)
            {
                treepoints[3 * ipt + 0] = superlat_vecs[0] * i +
                                          superlat_vecs[1] * j +
                                          superlat_vecs[2] * k;
                treepoints[3 * ipt + 1] = superlat_vecs[3] * i +
                                          superlat_vecs[4] * j +
                                          superlat_vecs[5] * k;
                treepoints[3 * ipt + 2] = superlat_vecs[6] * i +
                                          superlat_vecs[7] * j +
                                          superlat_vecs[8] * k;
                ++ipt;
            }
        }
    }
    //
    struct kdtree* tree = kd_create(3, treepoints, npts);
    free(treepoints);
    return tree;
}
static ND_int get_ws_nearest_superlat(const struct kdtree* tree,
                                      const double* query_pnt, const double eps,
                                      double* pts_buf, ND_int max_pts)
{
    // here we assume that the user gives
    // enough buffer to the function.
    // the size is atmost 3*get_ws_tree_size()
    // return number of point found
    // epsilon is the thresould
    // The return points will be in cart units
    if (!tree)
    {
        return 0;
    }
    if (max_pts < 0 || max_pts > INT_MAX)
    {
        error_msg("Wigner seitz buffer size out of range.");
    }
    // first get the nearest neighbour.
    double nearest_pos[3];
    if (!kd_nearest(tree, query_pnt, nearest_pos, NULL))
    {
        error_msg("Nearest neighbor search failed");
    }
    //
    nearest_pos[0] -= query_pnt[0];
    nearest_pos[1] -= query_pnt[1];
    nearest_pos[2] -= query_pnt[2];
    //
    double nearest_dist = sqrt(dot3_macro(nearest_pos, nearest_pos)) + 1e-10;
    // NM : we add a small absoulte tolerance so to protect eps being 0

    // now find all within radius
    ND_int Nfound = kd_nearest_range(tree, query_pnt, nearest_dist + fabs(eps),
                                     pts_buf, NULL, max_pts);
    if (Nfound < 0 || Nfound > max_pts)
    {
        error_msg("Cannot find wigner seitz vectors.");
    }

    return Nfound;
}
