"""Write all C source files for mini-nonlinear-optics"""
import os

BASE = r"F:\nano-everything\mini-pure-physics\5. mini-optics-photonics\mini-nonlinear-optics"

def write_file(relpath, content):
    full = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w", encoding="utf-8") as f:
        f.write(content)
    print(f"Wrote {relpath}: {len(content)} bytes")

# ========== nlo_defs.c ==========
write_file("src/nlo_defs.c", """/* nlo_defs.c - Core definitions implementation for nonlinear optics */

#include "nlo_defs.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

/*
 * Convert full chi^(2) tensor to contracted d-matrix
 * Contracted index mapping: l=1..6 for (j,k) pairs
 *   1:(1,1), 2:(2,2), 3:(3,3), 4:(2,3)=(3,2), 5:(1,3)=(3,1), 6:(1,2)=(2,1)
 * Boyd Sec.1.5, Table 1.5.1
 */
void nlo_tensor3_to_dmatrix(const NLOTensor3 *chi, NLODMatrix *dmat) {
    static const int jj[6] = {0, 1, 2, 1, 0, 0};
    static const int kk[6] = {0, 1, 2, 2, 2, 1};
    int i, l;
    for (i = 0; i < 3; i++) {
        for (l = 0; l < 6; l++) {
            dmat->d[i][l] = chi->chi[i][(int)jj[l]][(int)kk[l]];
        }
    }
}