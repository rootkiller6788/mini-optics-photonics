/* fdtd.c -- Finite-Difference Time-Domain Method
 *
 * Implements:
 *   L5: Yee algorithm for 2D TMz polarization
 *   L5: Grid allocation, dielectric setup, source injection
 *   L5: Time stepping, field probes
 *   L5: Transmission spectrum via DFT
 *   L5: 1D PML absorbing boundary
 *   L5: Courant stability condition, numerical dispersion
 *
 * References:
 *   A. Taflove & S. C. Hagness, "Computational Electrodynamics:
 *     The Finite-Difference Time-Domain Method" (3rd ed., 2005)
 *   K. S. Yee, IEEE Trans. Antennas Propag. 14(3), 302-307 (1966)
 *   J. P. Berenger, J. Comput. Phys. 114(2), 185-200 (1994) [PML]
 */

#include "nanophotonics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ================================================================
 * L5 FDTD GRID ALLOCATION
 * ================================================================ */

/* Allocate 2D TMz FDTD grid.
 * TEz would require E on edges; TMz has E_z at grid corners,
 * H_x at y-edges, H_y at x-edges.
 *
 * The Yee lattice staggers E and H in both space and time,
 * giving second-order accuracy automatically via centered differences.
 */
np_fdtd_2d *np_fdtd_2d_alloc(int nx, int ny, double dx, double dy,
                              double courant, double eps_bg) {
    if (nx < 2 || ny < 2 || dx <= 0.0 || dy <= 0.0) return NULL;
    np_fdtd_2d *f = malloc(sizeof(np_fdtd_2d));
    if (!f) return NULL;
    memset(f, 0, sizeof(np_fdtd_2d));

    f->grid.nx = nx;
    f->grid.ny = ny;
    f->grid.nz = 1;
    f->grid.dx = dx;
    f->grid.dy = dy;
    f->grid.dz = 1.0;
    f->grid.courant = courant;

    /* dt from Courant condition */
    double dt_courant = np_fdtd_courant_2d(dx, dy);
    f->grid.dt = courant * dt_courant;

    int N = nx * ny;
    f->Ez = calloc(N, sizeof(double));
    f->Hx = calloc(N, sizeof(double));
    f->Hy = calloc(N, sizeof(double));
    f->eps_r = malloc(N * sizeof(double));
    f->mu_r = malloc(N * sizeof(double));
    f->source_mask = calloc(N, sizeof(double));
    f->omega_source = calloc(N, sizeof(double));
    f->amp_source = calloc(N, sizeof(double));

    if (!f->Ez || !f->Hx || !f->Hy || !f->eps_r || !f->mu_r) {
        np_fdtd_2d_free(f);
        return NULL;
    }

    /* Initialize with background */
    for (int i = 0; i < N; i++) {
        f->eps_r[i] = eps_bg;
        f->mu_r[i] = 1.0;
    }
    return f;
}

void np_fdtd_2d_free(np_fdtd_2d *f) {
    if (f) {
        free(f->Ez);
        free(f->Hx);
        free(f->Hy);
        free(f->eps_r);
        free(f->mu_r);
        free(f->source_mask);
        free(f->omega_source);
        free(f->amp_source);
        free(f);
    }
}

/* ================================================================
 * L5 DIELECTRIC SETUP
 * ================================================================ */

/* Set a rectangular block of uniform dielectric.
 * (x0,y0) = corner, (wx,wy) = width/height in grid points.
 */
void np_fdtd_2d_set_eps_block(np_fdtd_2d *f, int x0, int y0,
                               int wx, int wy, double eps_r) {
    if (!f) return;
    int nx = f->grid.nx, ny = f->grid.ny;
    for (int iy = y0; iy < y0 + wy && iy < ny; iy++) {
        if (iy < 0) continue;
        for (int ix = x0; ix < x0 + wx && ix < nx; ix++) {
            if (ix < 0) continue;
            f->eps_r[iy * nx + ix] = eps_r;
        }
    }
}

/* Set a cylindrical scatterer.
 * (cx, cy) = center, radius in grid points.
 */
void np_fdtd_2d_set_cylinder(np_fdtd_2d *f, int cx, int cy,
                              int radius, double eps_r) {
    if (!f || radius < 1) return;
    int nx = f->grid.nx, ny = f->grid.ny;
    int r2 = radius * radius;
    for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) {
            int dx = ix - cx, dy = iy - cy;
            if (dx * dx + dy * dy <= r2) {
                f->eps_r[iy * nx + ix] = eps_r;
            }
        }
    }
}

/* ================================================================
 * L5 SOURCE INJECTION
 * ================================================================ */

/* Add a sinusoidal point source at (xs, ys).
 * E_z source: E_z(xs, ys, t) += amplitude * sin(omega * t)
 * This is a soft source (added to existing field).
 */
void np_fdtd_2d_add_source(np_fdtd_2d *f, int xs, int ys,
                            double omega, double amplitude) {
    if (!f || xs < 0 || ys < 0 || xs >= f->grid.nx || ys >= f->grid.ny) return;
    int idx = ys * f->grid.nx + xs;
    f->source_mask[idx] = 1.0;
    f->omega_source[idx] = omega;
    f->amp_source[idx] = amplitude;
}

/* ================================================================
 * L5 YEE TIME STEPPING (TMz)
 * ================================================================ */

/* One time step of the Yee algorithm for 2D TMz polarization.
 *
 * Maxwell's equations (TMz):
 *   mu*mu0 * dHx/dt = -dEz/dy
 *   mu*mu0 * dHy/dt =  dEz/dx
 *   eps*eps0 * dEz/dt = dHy/dx - dHx/dy
 *
 * Discretized (Yee 1966):
 *   Hx^{n+1/2} = Hx^{n-1/2} - (dt/(mu*mu0*dy)) * (Ez^n_{i,j+1} - Ez^n_{i,j})
 *   Hy^{n+1/2} = Hy^{n-1/2} + (dt/(mu*mu0*dx)) * (Ez^n_{i+1,j} - Ez^n_{i,j})
 *   Ez^{n+1} = Ez^n + (dt/(eps*eps0)) * ((Hy^{n+1/2}_{i,j} - Hy^{n+1/2}_{i-1,j})/dx
 *                                        - (Hx^{n+1/2}_{i,j} - Hx^{n+1/2}_{i,j-1})/dy)
 *
 * step = current time step index.
 * Ez_max = output, maximum |Ez| in the grid (for monitoring stability).
 */
void np_fdtd_2d_step(np_fdtd_2d *f, int step, double *Ez_max) {
    if (!f) return;
    int nx = f->grid.nx, ny = f->grid.ny;
    double dx = f->grid.dx, dy = f->grid.dy, dt = f->grid.dt;

    /* Update Hx (at y-edges: i, j+1/2) */
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            int idx = j * nx + i;
            int idx_up = ((j + 1) < ny) ? (j + 1) * nx + i : idx;
            double dEz_dy = (f->Ez[idx_up] - f->Ez[idx]) / dy;
            f->Hx[idx] -= (dt / (NP_MU0 * f->mu_r[idx])) * dEz_dy;
        }
    }

    /* Update Hy (at x-edges: i+1/2, j) */
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            int idx = j * nx + i;
            int idx_right = ((i + 1) < nx) ? j * nx + (i + 1) : idx;
            double dEz_dx = (f->Ez[idx_right] - f->Ez[idx]) / dx;
            f->Hy[idx] += (dt / (NP_MU0 * f->mu_r[idx])) * dEz_dx;
        }
    }

    /* Update Ez */
    double max_Ez = 0.0;
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            int idx = j * nx + i;
            int idx_left = (i > 0) ? j * nx + (i - 1) : idx;
            int idx_down = (j > 0) ? (j - 1) * nx + i : idx;

            double dHy_dx = (f->Hy[idx] - f->Hy[idx_left]) / dx;
            double dHx_dy = (f->Hx[idx] - f->Hx[idx_down]) / dy;

            double eps_r_eff = f->eps_r[idx];
            if (eps_r_eff < 1.0) eps_r_eff = 1.0;
            f->Ez[idx] += (dt / (NP_EPS0 * eps_r_eff)) * (dHy_dx - dHx_dy);

            /* Source injection */
            if (f->source_mask[idx] > 0.0) {
                double t = step * dt;
                f->Ez[idx] += f->amp_source[idx] * sin(f->omega_source[idx] * t);
            }

            double abs_Ez = fabs(f->Ez[idx]);
            if (abs_Ez > max_Ez) max_Ez = abs_Ez;
        }
    }
    if (Ez_max) *Ez_max = max_Ez;
}

/* ================================================================
 * L5 FIELD PROBE RECORDING
 * ================================================================ */

/* Run FDTD and record E_z at a probe point.
 * E_t[0..n_steps-1] = E_z(xp, yp, t_n).
 * Returns number of steps recorded.
 */
int np_fdtd_2d_run_probe(np_fdtd_2d *f, int xp, int yp,
                          int n_steps, double *E_t) {
    if (!f || !E_t || xp < 0 || yp < 0 ||
        xp >= f->grid.nx || yp >= f->grid.ny) return -1;
    int idx = yp * f->grid.nx + xp;

    for (int step = 0; step < n_steps; step++) {
        double Ez_max;
        np_fdtd_2d_step(f, step, &Ez_max);
        E_t[step] = f->Ez[idx];
    }
    return n_steps;
}

/* ================================================================
 * L5 TRANSMISSION SPECTRUM
 * ================================================================ */

/* Compute transmission spectrum T(omega) = |FFT(E_trans)|^2 / |FFT(E_inc)|^2.
 * Uses discrete Fourier transform at specified frequencies.
 */
int np_fdtd_transmission_spectrum(const double *E_inc,
                                   const double *E_trans,
                                   int n, double dt,
                                   double *freq, double *T,
                                   int n_freq) {
    if (!E_inc || !E_trans || !freq || !T || n < 2 || n_freq < 1) return -1;

    for (int k = 0; k < n_freq; k++) {
        double omega = NP_TWOPI * freq[k];
        npx E_inc_w = 0.0, E_trans_w = 0.0;

        /* DFT at single frequency */
        for (int m = 0; m < n; m++) {
            double phase = omega * m * dt;
            npx exp_term = cos(phase) - I * sin(phase);
            E_inc_w += E_inc[m] * exp_term;
            E_trans_w += E_trans[m] * exp_term;
        }

        double inc_pow = cabs(E_inc_w);
        inc_pow *= inc_pow;
        double trans_pow = cabs(E_trans_w);
        trans_pow *= trans_pow;

        T[k] = (inc_pow > 1e-30) ? trans_pow / inc_pow : 0.0;
    }
    return 0;
}

/* ================================================================
 * L5 BOUNDARY CONDITIONS
 * ================================================================ */

/* Simple 1D PML (perfectly matched layer) taper.
 * Applies conductivity taper to field at grid edges.
 * sigma_max = maximum conductivity in PML region.
 */
void np_fdtd_1d_pml_apply(double *E, int nx, int pml_width,
                           double sigma_max) {
    if (!E || pml_width < 1 || nx <= 2 * pml_width) return;
    /* Left PML */
    for (int i = 0; i < pml_width; i++) {
        double sigma = sigma_max * pow((pml_width - i) / (double)pml_width, 3.0);
        double factor = exp(-sigma * NP_EPS0);
        E[i] *= factor;
    }
    /* Right PML */
    for (int i = nx - pml_width; i < nx; i++) {
        double sigma = sigma_max * pow((i - (nx - pml_width)) / (double)pml_width, 3.0);
        double factor = exp(-sigma * NP_EPS0);
        E[i] *= factor;
    }
}

/* ================================================================
 * L5 STABILITY & DISPERSION
 * ================================================================ */

/* Courant stability condition for 2D FDTD.
 * dt_max = 1 / (c0 * sqrt(1/dx^2 + 1/dy^2))
 * For stable simulation: dt < dt_max.
 * Typical: dt = 0.99 * dt_max (courant = 0.99).
 */
double np_fdtd_courant_2d(double dx, double dy) {
    if (dx <= 0.0 || dy <= 0.0) return 0.0;
    return 1.0 / (NP_C0 * sqrt(1.0/(dx*dx) + 1.0/(dy*dy)));
}

/* Numerical dispersion relation for 2D FDTD (TMz).
 *
 * FDTD modifies the free-space dispersion relation:
 *   [sin(omega*dt/2) / (c0*dt/2)]^2 =
 *     [sin(kx*dx/2) / (dx/2)]^2 + [sin(ky*dy/2) / (dy/2)]^2
 *
 * This function computes the numerical omega for given (kx, ky).
 * Returns omega_numerical in [rad/s].
 */
double np_fdtd_numerical_dispersion(double dx, double dy, double dt,
                                     double kx, double ky) {
    if (dx <= 0.0 || dy <= 0.0 || dt <= 0.0) return 0.0;
    double term_x = sin(kx * dx * 0.5) / (dx * 0.5);
    double term_y = sin(ky * dy * 0.5) / (dy * 0.5);
    double rhs = NP_C0 * NP_C0 * (term_x * term_x + term_y * term_y);
    if (rhs < 0.0) return 0.0;
    double omega_arg = 0.5 * dt * sqrt(rhs);
    if (omega_arg > 1.0) omega_arg = 1.0;
    return 2.0 * asin(omega_arg) / dt;
}
