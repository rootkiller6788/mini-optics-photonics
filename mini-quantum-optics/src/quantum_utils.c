/* quantum_utils.c - Special functions and numerical utilities */
/* Laguerre, Hermite polynomials, integration, Bessel, Voigt, Planck */
/* Ref: Abramowitz & Stegun, NIST DLMF, Numerical Recipes */
#include "quantum_optics.h"

double qo_laguerre_poly(int n, double x) {
    if (n < 0) return 0.0;
    if (n == 0) return 1.0;
    if (n == 1) return 1.0 - x;
    double L0 = 1.0, L1 = 1.0 - x, Ln = 0.0;
    for (int k = 2; k <= n; k++) {
        Ln = ((2.0*(double)k - 1.0 - x) * L1 - ((double)k - 1.0) * L0) / (double)k;
        L0 = L1; L1 = Ln;
    }
    return Ln;
}

double qo_hermite_poly(int n, double x) {
    if (n < 0) return 0.0;
    if (n == 0) return 1.0;
    if (n == 1) return 2.0 * x;
    double H0 = 1.0, H1 = 2.0*x, Hn = 0.0;
    for (int k = 2; k <= n; k++) {
        Hn = 2.0*x*H1 - 2.0*((double)(k-1))*H0;
        H0 = H1; H1 = Hn;
    }
    return Hn;
}

double qo_harmonic_oscillator_wf(int n, double q) {
    double norm = 1.0 / (pow(M_PI, 0.25) * sqrt(pow(2.0, (double)n) * exp(qo_factorial_ln(n))));
    return norm * qo_hermite_poly(n, q) * exp(-0.5 * q * q);
}

double qo_simpson_integrate(double (*f)(double, void*), void *params,
                             double a, double b, int n) {
    if (n <= 0 || n % 2 != 0 || !f) return 0.0;
    double h = (b - a) / (double)n;
    double sum = f(a, params) + f(b, params);
    for (int i = 1; i < n; i++) {
        double x = a + (double)i * h;
        sum += (i % 2 == 0 ? 2.0 : 4.0) * f(x, params);
    }
    return sum * h / 3.0;
}

static const double gh5_nodes[5] = {
    -2.020182870456086, -0.9585724646138185, 0.0,
     0.9585724646138185, 2.020182870456086
};
static const double gh5_weights[5] = {
    0.01995324205904586, 0.3936193231522412, 0.9453087204829419,
    0.3936193231522412, 0.01995324205904586
};

double qo_gauss_hermite_integrate(double (*f)(double, void*), void *params, int n_points) {
    if (!f) return 0.0;
    int np = (n_points <= 5 && n_points > 0) ? n_points : 5;
    double sum = 0.0;
    for (int i = 0; i < np; i++)
        sum += gh5_weights[i] * f(gh5_nodes[i], params);
    return sum;
}

double qo_bessel_J0(double x) {
    double ax = fabs(x);
    if (ax < 1e-15) return 1.0;
    if (ax > 20.0)
        return sqrt(2.0/(M_PI*ax)) * cos(ax - M_PI/4.0);
    double sum = 0.0, term = 1.0, xh2 = 0.25*ax*ax;
    for (int k = 0; k < 50; k++) {
        sum += term;
        term *= -xh2 / ((double)((k+1)*(k+1)));
        if (fabs(term) < 1e-16 * fabs(sum)) break;
    }
    return sum;
}

double qo_sinc(double x) {
    return (fabs(x) < 1e-10) ? 1.0 : sin(x)/x;
}

static double erfcx_approx(double x) {
    if (x < 0.0) return 2.0*exp(x*x) - erfcx_approx(-x);
    if (x > 10.0) return 1.0/(sqrt(M_PI)*x);
    double p = 0.3275911, t = 1.0/(1.0+p*x);
    double a1=0.254829592, a2=-0.284496736, a3=1.421413741, a4=-1.453152027, a5=1.061405429;
    double erf_apx = 1.0-((((a5*t+a4)*t+a3)*t+a2)*t+a1)*t*exp(-x*x);
    return exp(x*x)*(1.0-erf_apx);
}

double qo_voigt_profile(double x, double sigma, double gamma) {
    if (sigma <= 0.0 && gamma <= 0.0) return 0.0;
    if (gamma <= 0.0) return exp(-0.5*(x/sigma)*(x/sigma))/(sigma*sqrt(2.0*M_PI));
    if (sigma <= 0.0) return (gamma/M_PI)/(x*x+gamma*gamma);
    double s2 = sigma*sqrt(2.0);
    double z_re = x/s2, z_im = gamma/s2;
    double Re_w = erfcx_approx(z_im)*exp(-z_re*z_re)*cos(2.0*z_re*z_im);
    return Re_w/(sigma*sqrt(2.0*M_PI));
}

double qo_planck_spectral_radiance(double frequency, double T) {
    if (frequency <= 0.0 || T <= 0.0) return 0.0;
    double x = QO_H*frequency/(QO_KB*T);
    if (x > 700.0) return 0.0;
    return (2.0*QO_H*frequency*frequency*frequency/(QO_C*QO_C))/(exp(x)-1.0);
}

double qo_planck_spectral_radiance_wl(double wl, double T) {
    if (wl <= 0.0 || T <= 0.0) return 0.0;
    double x = QO_H*QO_C/(wl*QO_KB*T);
    if (x > 700.0) return 0.0;
    return (2.0*QO_H*QO_C*QO_C/(wl*wl*wl*wl*wl))/(exp(x)-1.0);
}

double qo_stefan_boltzmann_radiance(double T) { return QO_SIGMA_SB*T*T*T*T; }

double qo_wien_displacement(double T) {
    return (T > 0.0) ? 2.897771955e-3/T : INFINITY;
}

double qo_rayleigh_jeans_radiance(double nu, double T) {
    if (nu <= 0.0 || T <= 0.0) return 0.0;
    return 2.0*QO_KB*T*nu*nu/(QO_C*QO_C);
}

void qo_gaussian_beam(double w0, double lambda, double z,
                       double *w_z, double *R_z, double *z_R) {
    double zr = M_PI*w0*w0/lambda;
    if (z_R) *z_R = zr;
    if (w_z) *w_z = w0*sqrt(1.0+(z/zr)*(z/zr));
    if (R_z) *R_z = (fabs(z)<1e-15) ? INFINITY : z*(1.0+(zr/z)*(zr/z));
}

double qo_gouy_phase(double z, double w0, double lambda) {
    return atan(z/(M_PI*w0*w0/lambda));
}

double qo_fabry_perot_transmission(double R, double n, double d,
                                    double lambda, double theta) {
    if (R < 0.0 || R >= 1.0) return 0.0;
    double F = M_PI*sqrt(R)/(1.0-R);
    double k = 2.0*M_PI/lambda;
    double delta = 2.0*k*n*d*cos(theta);
    double sh = sin(0.5*delta);
    return 1.0/(1.0+(2.0*F/M_PI)*(2.0*F/M_PI)*sh*sh);
}

double qo_fabry_perot_fsr(double n, double d) {
    return (n>0.0&&d>0.0) ? QO_C/(2.0*n*d) : 0.0;
}

double qo_airy_disk_radius(double lambda, double f, double D) {
    return (D>0.0) ? 1.22*lambda*f/D : INFINITY;
}

double qo_numerical_aperture(double n, double theta_max) { return n*sin(theta_max); }

double qo_coherence_length(double lambda, double dl) {
    return (dl>0.0) ? lambda*lambda/dl : INFINITY;
}

double qo_coherence_time(double dnu) {
    return (dnu>0.0) ? 1.0/dnu : INFINITY;
}

double qo_shg_efficiency(double Pin, double L, double deff,
                          double n1, double n2, double lambda) {
    if (n1<=0.0||n2<=0.0||lambda<=0.0) return 0.0;
    double Pnorm = (QO_C*QO_EPS0*n1*n1*n2*lambda*lambda)/(8.0*M_PI*M_PI*deff*deff*L*L);
    if (Pnorm<=0.0) return 0.0;
    double th = tanh(sqrt(Pin/Pnorm));
    return th*th;
}

double qo_kerr_phase_shift(double n2, double intensity, double L, double lambda) {
    return (lambda>0.0) ? 2.0*M_PI*n2*intensity*L/lambda : 0.0;
}
