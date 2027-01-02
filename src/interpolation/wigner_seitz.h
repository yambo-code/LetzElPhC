#pragma once

#include "elphC.h"

struct dvscf_ws_data
{
    int* n0_shifts;          // (natom * nfft_loc, 3) single WS_1 shift n_0(ia, r)
    ELPH_float* tau_crys;    // (natom, 3) atomic positions in crystal coords
    ELPH_float lat_vecs[9];  // primitive lattice vectors (columns a1, a2, a3)
    ND_int* cand_offsets;    // (nRpts + 1) CSR offsets per R_s
    ND_int* cand_vecs;       // (n_cands, 3) integer vectors R_s + T'
    ELPH_float* cand_cart;   // (n_cands, 3) Cartesian vectors A * (R_s + T')
    ND_int n_cands;          // total number of candidate supercell vectors
    ND_int max_cands;        // maximum candidates for any single R_s
    double eps;              // absolute tie tolerance (e.g. ELPH_EPS6)
};

ND_int build_wigner_seitz_vectors(const ND_int* grid,
                                  const ELPH_float* lat_vecs, double eps,
                                  const ELPH_float* rvec_m, ND_int nrvec_m,
                                  const ELPH_float* rvec_n, ND_int nrvec_n,
                                  ND_int** ws_vecs, ND_int** ws_degen);

void init_dvscf_ws_table(struct dvscf_ws_data* ws);

void build_dvscf_ws_table(const ND_int* qgrid, const ND_int* fft_dims,
                          const ND_int nfftz_loc, const ND_int nfftz_loc_shift,
                          const ELPH_float* lat_vecs, double eps,
                          const ELPH_float* atomic_pos, const ND_int natom,
                          struct dvscf_ws_data* ws);

void free_dvscf_ws_table(struct dvscf_ws_data* ws);
