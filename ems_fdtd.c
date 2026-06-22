/*
 * RIS CHANNEL MODEL — C REFERENCE IMPLEMENTATION
 * ===============================================
 * Reconfigurable Intelligent Surface array-factor model for UWB
 * eavesdropping immunity analysis.  Models RIS as a phased array
 * with tunable reflection coefficients.
 *
 * Compile: gcc -o ems_ris ems_ris.c -lm -O3
 * Run:     ./ems_ris
 *
 * Courses:
 *   - Teoria e ingenieria de la dispersion electromagnetica
 *   - Principios de comunicacion y redes de comunicacion
 *   - Teoria de los procesos estocasticos
 *   - Seguridad de la red de comunicaciones
 *
 * Author: Fernando May Fuentes (费尔南多)
 * Institution: Beihang University (BUAA)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* ---------- Physical constants ---------- */
#define C0         3.0e8       /* Speed of light (m/s) */
#define FC         6.5e9       /* UWB center frequency (Hz) */
#define LAMBDA     (C0 / FC)   /* Wavelength (m) */
#define PI         3.14159265358979323846

/* ---------- RIS geometry ---------- */
#define RIS_NX     8           /* RIS elements in x */
#define RIS_NY     8           /* RIS elements in y */
#define RIS_DX     (LAMBDA/4)  /* Element spacing (m) */
#define RIS_DY     (LAMBDA/4)
#define RIS_N      (RIS_NX * RIS_NY) /* Total elements */

/* ---------- Scenario geometry (metres) ---------- */
#define TX_X       0.0
#define TX_Y       0.0
#define RIS_X      2.0
#define RIS_Y      2.0
#define RX_X       6.0
#define RX_Y       1.5
#define EV_X       5.0
#define EV_Y      -1.0

/* ---------- Path loss parameters ---------- */
#define N_PL       2.5         /* Path loss exponent */
#define WALL_LOSS  30.0        /* Wall attenuation (dB) */

/* ---------- Monte Carlo ---------- */
#define MC_TRIALS  100
#define SIGMA_SHADOW  3.0      /* Shadow fading std (dB) */

/* ---------- RIS patterns ---------- */
typedef enum {
    TRANSPARENT,
    BEAMSTEER,
    DIFFUSE,
    FOCUS
} ris_pattern_t;

const char* pattern_names[] = {
    "transparent", "beamsteer", "diffuse", "focus"
};

/* ---------- Helper: free-space path gain ---------- */
double fs_gain(double d) {
    double x = LAMBDA / (4.0 * PI * d);
    return x * x;
}

/* ---------- RIS array factor ---------- */
double ris_array_factor(double theta_deg, double phi_deg,
                        ris_pattern_t pattern, double theta_target) {
    double k = 2.0 * PI / LAMBDA;
    double th = theta_deg * PI / 180.0;
    double ph = phi_deg * PI / 180.0;
    double sum_re = 0.0, sum_im = 0.0;

    for (int mx = 0; mx < RIS_NX; mx++) {
        for (int my = 0; my < RIS_NY; my++) {
            double x_pos = mx * RIS_DX;
            double y_pos = my * RIS_DY;

            /* Element phase shift */
            double w_re = 1.0, w_im = 0.0;
            if (pattern == BEAMSTEER) {
                double phase = k * (x_pos * sin(theta_target * PI / 180.0));
                w_re = cos(phase);
                w_im = sin(phase);
            } else if (pattern == DIFFUSE) {
                double phase = 2.0 * PI * ((double)rand() / RAND_MAX);
                w_re = cos(phase);
                w_im = sin(phase);
            } else if (pattern == FOCUS) {
                double dx = RX_X - RIS_X;
                double dy = RX_Y - RIS_Y;
                double d_rx = sqrt(dx*dx + dy*dy);
                double phase = k * (x_pos * dx / d_rx + y_pos * dy / d_rx);
                w_re = cos(phase);
                w_im = sin(phase);
            }
            /* TRANSPARENT: w = 0 */

            /* Array factor phase */
            double psi = k * (x_pos * sin(th) * cos(ph) +
                              y_pos * sin(th) * sin(ph));
            sum_re += w_re * cos(psi) - w_im * sin(psi);
            sum_im += w_re * sin(psi) + w_im * cos(psi);
        }
    }

    return sum_re * sum_re + sum_im * sum_im;  /* |AF|^2 */
}

/* ---------- Channel model ---------- */
double compute_channel(double rx_x, double rx_y, ris_pattern_t pattern,
                       double *af_out) {
    double d1 = sqrt((TX_X - RIS_X)*(TX_X - RIS_X) +
                     (TX_Y - RIS_Y)*(TX_Y - RIS_Y));
    double d2 = sqrt((RIS_X - rx_x)*(RIS_X - rx_x) +
                     (RIS_Y - rx_y)*(RIS_Y - rx_y));
    double d_dir = sqrt((TX_X - rx_x)*(TX_X - rx_x) +
                        (TX_Y - rx_y)*(TX_Y - rx_y));

    /* Angles relative to RIS */
    double vec_rx_x = rx_x - RIS_X;
    double vec_rx_y = rx_y - RIS_Y;
    double theta_rx = atan2(fabs(vec_rx_y), fabs(vec_rx_x)) * 180.0 / PI;
    double phi_rx = atan2(vec_rx_y, vec_rx_x) * 180.0 / PI;

    /* Array factor */
    double theta_target = atan2(fabs(RX_Y - RIS_Y), fabs(RX_X - RIS_X)) * 180.0 / PI;
    if (pattern == DIFFUSE) srand(0);  /* reproducible random */
    double AF = ris_array_factor(theta_rx, phi_rx, pattern, theta_target);
    if (af_out) *af_out = AF;

    /* RIS path */
    double g_ris_max = (double)(RIS_N * RIS_N);
    double p_ris = fs_gain(d1) * AF * fs_gain(d2);

    /* Direct path through wall */
    double p_direct = fs_gain(d_dir) * pow(10.0, -WALL_LOSS / 10.0);

    /* Noise floor */
    double p_noise = 1e-14;

    return p_ris + p_direct + p_noise;
}

/* ---------- Security metrics ---------- */
double compute_eir(double p_rx, double p_ev) {
    return 10.0 * log10((p_rx + 1e-30) / (p_ev + 1e-30));
}

double secrecy_capacity(double p_rx, double p_ev) {
    double sinr_rx = p_rx / (p_ev * 0.01 + 1e-30);
    double sinr_ev = p_ev / (p_rx * 0.5 + 1e-30);
    double c_rx = log2(1.0 + sinr_rx);
    double c_ev = log2(1.0 + sinr_ev);
    return fmax(0.0, c_rx - c_ev);
}

/* ---------- Monte Carlo ---------- */
void run_monte_carlo(ris_pattern_t pattern, double *mean, double *std) {
    double samples[MC_TRIALS];
    double sum = 0.0, sumsq = 0.0;

    for (int t = 0; t < MC_TRIALS; t++) {
        double p_rx = compute_channel(RX_X, RX_Y, pattern, NULL);
        double p_ev = compute_channel(EV_X, EV_Y, pattern, NULL);

        /* Independent lognormal shadow fading */
        double f_rx = exp(SIGMA_SHADOW / 8.686 *
                          ((double)rand() / RAND_MAX - 0.5) * 6.0);
        double f_ev = exp(SIGMA_SHADOW / 8.686 *
                          ((double)rand() / RAND_MAX - 0.5) * 6.0);

        double eir = compute_eir(p_rx * f_rx, p_ev * f_ev);
        samples[t] = eir;
        sum += eir;
        sumsq += eir * eir;
    }

    *mean = sum / MC_TRIALS;
    *std = sqrt(sumsq / MC_TRIALS - (*mean) * (*mean));
}

/* ---------- Main ---------- */
int main() {
    srand(time(NULL));

    printf("============================================\n");
    printf("  RIS Channel Model — C Reference Kernel\n");
    printf("  UWB Eavesdropping Immunity Analysis\n");
    printf("============================================\n");
    printf("\n  RIS: %dx%d = %d elements", RIS_NX, RIS_NY, RIS_N);
    printf("\n  Spacing: %.1f mm (lambda/4)", RIS_DX * 1000);
    printf("\n  Frequency: %.2f GHz (lambda = %.1f mm)", FC/1e9, LAMBDA*1000);
    printf("\n  Tx: (%.1f, %.1f)", TX_X, TX_Y);
    printf("\n  RIS: (%.1f, %.1f)", RIS_X, RIS_Y);
    printf("\n  Rx: (%.1f, %.1f)", RX_X, RX_Y);
    printf("\n  Eve: (%.1f, %.1f)\n", EV_X, EV_Y);

    printf("\n  BENCHMARK\n");
    printf("  ---------\n");
    printf("  %-12s %12s %12s %8s %10s\n",
           "Pattern", "RX Power", "EV Power", "EIR(dB)", "C_s");
    printf("  %s\n", "-----------------------------------------------------");

    double mc_mean, mc_std;
    ris_pattern_t patterns[] = {TRANSPARENT, BEAMSTEER, DIFFUSE, FOCUS};
    int np = 4;

    for (int pi = 0; pi < np; pi++) {
        ris_pattern_t pat = patterns[pi];
        double af_rx, af_ev;
        double p_rx = compute_channel(RX_X, RX_Y, pat, &af_rx);
        double p_ev = compute_channel(EV_X, EV_Y, pat, &af_ev);
        double eir = compute_eir(p_rx, p_ev);
        double cs = secrecy_capacity(p_rx, p_ev);

        printf("  %-12s %12.4e %12.4e %8.2f %10.4f\n",
               pattern_names[pi], p_rx, p_ev, eir, cs);

        if (pat == BEAMSTEER) {
            run_monte_carlo(pat, &mc_mean, &mc_std);
        }
    }

    printf("\n  MONTE CARLO (beamsteer, %d trials)\n", MC_TRIALS);
    printf("  Mean EIR: %.2f dB, Std: %.2f dB\n", mc_mean, mc_std);

    printf("\n  Summary:\n");
    printf("  RIS-enabled beamsteering provides controlled\n");
    printf("  scattering that can spatially isolate the legitimate\n");
    printf("  receiver from eavesdroppers in NLoS UWB channels.\n");

    printf("\n  Simulation complete.\n");
    return 0;
}
