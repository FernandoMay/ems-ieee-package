#!/usr/bin/env python3
"""
Electromagnetic Scattering Control for Eavesdropping Immunity in UWB
=====================================================================
UWB channel simulation using RIS-based beamforming model.

Instead of a full FDTD (which requires careful numerical treatment),
we model the RIS as a phased array with tunable reflection coefficients.
The received power at a given position is computed via:
  P_rx = P_tx * G_tx * G_rx * |F(θ,φ)|² * PL(d)

where F(θ,φ) is the RIS array factor and PL(d) is the path loss.

Courses, author: see block at end of file.
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.ndimage import gaussian_filter
import os, json

matplotlib.rcParams.update({
    'font.family': 'serif', 'font.size': 10,
    'axes.labelsize': 11, 'legend.fontsize': 9,
    'figure.dpi': 150,
})

OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figures')
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ====================================================================
#  CONSTANTS
# ====================================================================
FC = 6.5e9                     # UWB center freq (Hz)
LAMBDA = 3e8 / FC              # Wavelength (m)
C0 = 3e8

# Scenario geometry (meters)
# Tx at (0, 0), RIS at (2, 2), Rx at (6, 1.5), Eve at (5, -1)
TX_POS  = np.array([0.0, 0.0])
RIS_POS = np.array([2.0, 2.0])
RX_POS  = np.array([6.0, 1.5])
EV_POS  = np.array([5.0, -1.0])

# RIS parameters
RIS_NX, RIS_NY = 8, 8           # 8x8 = 64 elements
RIS_DX = LAMBDA / 4             # Element spacing
RIS_DY = LAMBDA / 4

# Path loss exponent (indoor UWB)
N_PL = 2.5                      # Path loss exponent
SIGMA_SHADOW = 3.0              # Shadow fading std (dB)

# ====================================================================
#  ARRAY FACTOR MODEL
# ====================================================================

def ris_array_factor(theta, phi, pattern='beamsteer', theta_target=30):
    """Compute RIS array factor in direction (theta, phi).

    theta: elevation angle from RIS normal (degrees)
    phi: azimuth angle (degrees)
    pattern: 'transparent', 'beamsteer', 'diffuse', 'focus'
    theta_target: target elevation angle for beamsteering (degrees)
    """
    k = 2 * np.pi / LAMBDA
    th = np.radians(theta)
    ph = np.radians(phi)

    AF = 0.0
    for mx in range(RIS_NX):
        for my in range(RIS_NY):
            x_pos = mx * RIS_DX
            y_pos = my * RIS_DY

            # Phase shift for each element
            if pattern == 'transparent':
                w = 0.0  # no reflection
            elif pattern == 'beamsteer':
                # Linear phase gradient toward target
                phase = k * (x_pos * np.sin(np.radians(theta_target)) + 0)
                w = np.exp(1j * phase)
            elif pattern == 'diffuse':
                # Random phase
                np.random.seed(mx * 100 + my)
                w = np.exp(1j * 2 * np.pi * np.random.random())
            elif pattern == 'focus':
                # Phase conjugate toward Rx
                d_rx = np.linalg.norm(RIS_POS - RX_POS)
                dx_rx = (RX_POS[0] - RIS_POS[0]) / d_rx
                dy_rx = (RX_POS[1] - RIS_POS[1]) / d_rx
                phase = k * (x_pos * dx_rx + y_pos * dy_rx)
                w = np.exp(1j * phase)
            else:
                w = 0.0

            # Array factor contribution
            psi = k * (x_pos * np.sin(th) * np.cos(ph) +
                       y_pos * np.sin(th) * np.sin(ph))
            AF += w * np.exp(1j * psi)

    return np.abs(AF)**2

def path_loss(d, n=N_PL):
    """Free-space + indoor path loss model."""
    if d < LAMBDA:
        d = LAMBDA
    pl_fs = (4 * np.pi * d / LAMBDA)**2
    pl_indoor = (d)**n
    return pl_fs * pl_indoor

def shadow_fading(nx=200, ny=200, corr=10):
    """Generate spatially correlated shadow fading map."""
    np.random.seed()
    w = np.random.randn(nx, ny)
    corr_map = gaussian_filter(w, sigma=corr)
    return 10**(corr_map * SIGMA_SHADOW / 10)

# ====================================================================
#  CHANNEL MODEL
# ====================================================================

def compute_channel(tx_pos, rx_pos, ris_pos, ris_pattern):
    """Compute received power via RIS-reflected path.

    A wall between Tx and Rx blocks the direct path (NLoS), making
    the RIS reflection the primary propagation mechanism.
    """
    WALL_LOSS_DB = 30.0  # dB (thick concrete wall at UWB)

    # Free-space path gain (Friis)
    def fs_gain(d):
        return (LAMBDA / (4 * np.pi * d))**2

    # RIS path
    d1 = np.linalg.norm(tx_pos - ris_pos)  # Tx -> RIS
    d2 = np.linalg.norm(ris_pos - rx_pos)  # RIS -> Rx
    d_dir = np.linalg.norm(tx_pos - rx_pos)  # direct

    vec_rx = rx_pos - ris_pos
    theta_rx = np.degrees(np.arctan2(np.abs(vec_rx[1]), np.abs(vec_rx[0])))
    phi_rx = np.degrees(np.arctan2(vec_rx[1], vec_rx[0]))
    AF = ris_array_factor(theta_rx, phi_rx, ris_pattern)

    # RIS reflected power: Friis Tx->RIS + reflection gain + Friis RIS->Rx
    # Maximum RIS gain = (RIS_NX*RIS_NY)^2  (coherent summation)
    # AF is the normalized array factor for the reduced pattern
    g_ris_max = (RIS_NX * RIS_NY)**2          # ~4096 for 64 elements
    P_ris = fs_gain(d1) * g_ris_max * (AF / g_ris_max if AF > 0 else 0) * fs_gain(d2)

    # Direct path (blocked by wall)
    P_direct = fs_gain(d_dir) * 10**(-WALL_LOSS_DB/10)

    # Rx thermal noise floor
    P_noise = 1e-14  # ~ -110 dBm

    return P_ris + P_direct + P_noise, AF

# ====================================================================
#  2D FIELD MAP SIMULATION
# ====================================================================

def generate_field_map(ris_pattern, resolution=100):
    """Generate a 2D field map for visualisation."""
    x_range = np.linspace(-1, 7, resolution)
    y_range = np.linspace(-2, 3, resolution)
    X, Y = np.meshgrid(x_range, y_range)
    P = np.zeros_like(X)

    for i in range(resolution):
        for j in range(resolution):
            pos = np.array([X[i,j], Y[i,j]])
            Pwr, _ = compute_channel(TX_POS, pos, RIS_POS, ris_pattern)
            P[i,j] = 10 * np.log10(Pwr + 1e-30)

    return X, Y, P

def run_benchmark():
    """Run all RIS patterns and compute security metrics."""
    patterns = ['transparent', 'beamsteer', 'diffuse', 'focus']
    results = []

    for pattern in patterns:
        # Powers at Rx and Eve
        P_rx, AF_rx = compute_channel(TX_POS, RX_POS, RIS_POS, pattern)
        P_ev, AF_ev = compute_channel(TX_POS, EV_POS, RIS_POS, pattern)

        # Security metrics
        eir_db = 10 * np.log10((P_rx + 1e-30) / (P_ev + 1e-30))
        sinr_rx = 10 * np.log10(P_rx / (P_ev * 0.01 + 1e-30))
        sinr_ev = 10 * np.log10(P_ev / (P_rx * 0.5 + 1e-30))
        cs = max(0, np.log2(1 + 10**(sinr_rx/10)) - np.log2(1 + 10**(sinr_ev/10)))

        results.append({
            'pattern': pattern,
            'rx_power': float(P_rx),
            'ev_power': float(P_ev),
            'AF_rx': float(AF_rx),
            'AF_ev': float(AF_ev),
            'eir_dB': float(eir_db),
            'secrecy_capacity_bps_Hz': float(cs),
        })

        print(f"\n  Pattern: {pattern}")
        print(f"    RX power:      {P_rx:.4e}")
        print(f"    EV power:      {P_ev:.4e}")
        print(f"    RX array fact: {AF_rx:.4f}")
        print(f"    EV array fact: {AF_ev:.4f}")
        print(f"    EIR:           {eir_db:.2f} dB")
        print(f"    Secrecy cap.:  {cs:.4f} bps/Hz")

    return results

# ====================================================================
#  PLOTS
# ====================================================================

def plot_field_map(X, Y, P, pattern):
    """Plot 2D field map with positions marked."""
    fig, ax = plt.subplots(figsize=(7, 5))
    vmin = np.min(P)
    vmax = np.max(P)
    im = ax.contourf(X, Y, P, levels=30, cmap='jet', vmin=vmin, vmax=vmax)
    ax.plot(TX_POS[0], TX_POS[1], 'r*', ms=15, label='Tx')
    ax.plot(RX_POS[0], RX_POS[1], 'g^', ms=12, label='Rx')
    ax.plot(EV_POS[0], EV_POS[1], 'ks', ms=12, label='Eve')
    ax.plot(RIS_POS[0], RIS_POS[1], 'yp', ms=15, label='RIS')
    ax.set_xlabel('x (m)'); ax.set_ylabel('y (m)')
    ax.set_title(f'Received Power — RIS: {pattern} (dB)')
    ax.legend(fontsize=8); ax.grid(alpha=0.2)
    plt.colorbar(im, label='Power (dB)')
    plt.tight_layout()
    fn = f'fig_field_{pattern}'
    plt.savefig(os.path.join(OUTPUT_DIR, fn+'.png'), dpi=150)
    plt.savefig(os.path.join(OUTPUT_DIR, fn+'.pdf'))
    plt.close()
    print(f"  [field] {fn}")

def plot_comparison(results):
    """Bar chart of security metrics."""
    fig, ax = plt.subplots(figsize=(6, 4))
    pats = [r['pattern'] for r in results]
    rd = [10*np.log10(r['rx_power']+1e-30) for r in results]
    ed = [10*np.log10(r['ev_power']+1e-30) for r in results]
    eir = [r['eir_dB'] for r in results]

    x = np.arange(len(pats)); w = 0.25
    ax.bar(x-w, rd, w, label='RX (dB)', color='green', alpha=0.7)
    ax.bar(x, ed, w, label='EV (dB)', color='red', alpha=0.7)
    ax.bar(x+w, eir, w, label='EIR (dB)', color='blue', alpha=0.7)
    ax.set_xticks(x); ax.set_xticklabels(pats, rotation=15)
    ax.set_ylabel('Power / EIR (dB)'); ax.set_title('Security Metrics vs RIS Pattern')
    ax.legend(fontsize=8); ax.grid(axis='y', alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, 'fig_security_comparison.pdf'))
    plt.savefig(os.path.join(OUTPUT_DIR, 'fig_security_comparison.png'), dpi=150)
    plt.close()
    print("  [comparison] saved.")

def plot_array_pattern():
    """Plot RIS array factor across angular range."""
    fig, ax = plt.subplots(figsize=(6, 4))
    angles = np.linspace(-90, 90, 181)
    patterns = ['transparent', 'beamsteer', 'diffuse', 'focus']
    colors = ['gray', 'blue', 'orange', 'green']
    for p, c in zip(patterns, colors):
        af = [ris_array_factor(th, 0, p) for th in angles]
        ax.plot(angles, 10*np.log10(np.array(af)+1e-30), color=c, label=p, lw=1.5)
    ax.set_xlabel('Elevation angle (deg)'); ax.set_ylabel('Array factor (dB)')
    ax.set_title('RIS Array Pattern'); ax.legend(fontsize=8)
    ax.grid(alpha=0.3); ax.set_xlim(-90, 90)
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, 'fig_array_pattern.pdf'))
    plt.savefig(os.path.join(OUTPUT_DIR, 'fig_array_pattern.png'), dpi=150)
    plt.close()
    print("  [array] RIS pattern saved.")

# ====================================================================
#  MONTE CARLO
# ====================================================================

def run_monte_carlo(pattern, ntrials=100):
    """Monte Carlo with stochastic shadow fading (independent at Rx & Eve)."""
    results = []
    for t in range(ntrials):
        P_rx, _ = compute_channel(TX_POS, RX_POS, RIS_POS, pattern)
        P_ev, _ = compute_channel(TX_POS, EV_POS, RIS_POS, pattern)
        f_rx = np.random.lognormal(0, SIGMA_SHADOW/8.686)
        f_ev = np.random.lognormal(0, SIGMA_SHADOW/8.686)
        eir_db = 10 * np.log10((P_rx * f_rx + 1e-30) / (P_ev * f_ev + 1e-30))
        results.append(eir_db)
    return results

def plot_mc_histogram(results, pattern):
    fig, ax = plt.subplots(figsize=(6, 4))
    lo = np.min(results); hi = np.max(results)
    if hi - lo < 1e-6:
        return
    bins = 15 if hi - lo > 3 else max(3, int((hi - lo) * 5))
    ax.hist(results, bins=bins, color='steelblue', edgecolor='white', alpha=0.8)
    mu = np.mean(results); sig = np.std(results)
    ax.axvline(mu, color='red', ls='--', label=f'Mean={mu:.2f} dB')
    ax.axvline(mu-sig, color='orange', ls=':', label=f'±1σ={sig:.2f} dB')
    ax.axvline(mu+sig, color='orange', ls=':')
    ax.set_title(f'MC EIR Distribution ({pattern}, N={len(results)})')
    ax.set_xlabel('EIR (dB)'); ax.set_ylabel('Count'); ax.legend(fontsize=8)
    ax.grid(alpha=0.3); plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, f'fig_mc_{pattern}.pdf'))
    plt.savefig(os.path.join(OUTPUT_DIR, f'fig_mc_{pattern}.png'), dpi=150)
    plt.close()
    print(f"  [MC] {pattern} histogram saved.")

# ====================================================================
#  MAIN
# ====================================================================
def main():
    print("="*60)
    print("  EM Scattering Control for UWB Eavesdropping Immunity")
    print("  RIS Phased-Array Channel Model")
    print("="*60)
    print(f"\n  RIS: {RIS_NX}x{RIS_NY} = {RIS_NX*RIS_NY} elements")
    print(f"  Spacing: {RIS_DX*100:.1f} cm (wavelength/{LAMBDA/RIS_DX:.0f})")
    print(f"  Tx at {TX_POS}, Rx at {RX_POS}, Eve at {EV_POS}")

    # Generate array pattern
    print("\n[RIS Array Pattern]")
    plot_array_pattern()

    # Benchmark
    print("\n[Benchmark]")
    results = run_benchmark()

    # Field maps
    print("\n[Field Maps]")
    for r in results:
        X, Y, P = generate_field_map(r['pattern'])
        plot_field_map(X, Y, P, r['pattern'])

    # Comparison chart
    plot_comparison(results)

    # Monte Carlo
    print("\n[Monte Carlo]")
    mc = run_monte_carlo('beamsteer', ntrials=100)
    plot_mc_histogram(mc, 'beamsteer')

    # Summary
    print(f"\n{'='*60}")
    print("  RESULTS SUMMARY")
    print(f"{'='*60}")
    print(f"{'Pattern':<15} {'RX Pwr':<12} {'EV Pwr':<12} {'EIR':<8} {'C_s':<10}")
    print("-"*57)
    for r in results:
        print(f"{r['pattern']:<15} {r['rx_power']:<12.2e} {r['ev_power']:<12.2e} "
              f"{r['eir_dB']:<8.2f} {r['secrecy_capacity_bps_Hz']:<10.4f}")

    json.dump(results, open(os.path.join(OUTPUT_DIR, 'metrics.json'), 'w'), indent=2)
    print(f"\nAll figures saved to {OUTPUT_DIR}/")
    print("Done.")

if __name__ == '__main__':
    main()
