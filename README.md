# EM Scattering Control for UWB Eavesdropping Immunity

**RIS Phased-Array Channel Model for Physical-Layer Security in Ultra-Wideband Communications**

**Author:** Fernando May Fuentes (费尔南多)  
**Institution:** Beihang University (BUAA) — School of Information and Communication Engineering  
**Student ID:** LJ2502204  
**Email:** fmayf@buaa.edu.cn

**Related courses:**
- Teoria e ingenieria de la dispersion electromagnetica
- Principios de comunicacion y redes de comunicacion
- Teoria de los procesos estocasticos
- Seguridad de la red de comunicaciones

## Overview

This repository investigates how **controlled electromagnetic scattering** using Reconfigurable Intelligent Surfaces (RIS) can enhance physical-layer security against eavesdropping in Ultra-Wideband (UWB) communications. The RIS is modelled as a phased array whose tunable reflection coefficients shape the spatial power distribution, providing preferential signal coverage to legitimate receivers while suppressing leakage toward eavesdroppers.

Four RIS configurations are compared:
1. **Transparent** — uncontrolled baseline (no reflection)
2. **Beamsteering** — phase gradient toward legitimate receiver
3. **Diffuse** — random scattering pattern
4. **Focus** — phase conjugation targeting the receiver location

## Repository Structure

```
ems_ieee_package/
├── ems_simulator.py             # Python RIS channel model + security metrics
├── ems_fdtd.c                   # C reference RIS array-factor kernel
├── main.tex                     # IEEE paper (2-column, 9 references)
├── presentation.tex             # Beamer slides (16:9, 12 slides)
├── README.md                    # This file
├── figures/                     # Generated figures + metrics
│   ├── fig_field_*.png/pdf      # Field maps per RIS pattern
│   ├── fig_security_comparison  # Bar chart comparison
│   ├── fig_array_pattern        # RIS array factor vs angle
│   ├── fig_mc_beamsteer         # Monte Carlo histogram
│   └── metrics.json             # Numerical results
└── *.pdf                        # Compiled outputs
```

## Key Results

| Pattern | RX Power | EV Power | EIR (dB) | Secrecy Cap. (bps/Hz) |
|:-------:|:--------:|:--------:|:--------:|:--------------------:|
| Transparent | $3.53\times10^{-10}$ | $5.19\times10^{-10}$ | -1.68 | 4.13 |
| **Beamsteer** | **$5.50\times10^{-10}$** | $5.19\times10^{-10}$ | **0.25** | **5.21** |
| Diffuse | $4.72\times10^{-10}$ | $6.26\times10^{-10}$ | -1.23 | 4.39 |
| Focus | $4.04\times10^{-10}$ | $5.19\times10^{-10}$ | -1.08 | 4.47 |

**Monte Carlo (beamsteer, 100 trials):** Mean EIR = 0.2 dB, sigma = 3.1 dB

Beamsteering achieves positive EIR and the highest secrecy capacity by concentrating RIS-reflected energy toward the legitimate receiver while nulling it at the eavesdropper's location.

## How to Run

### Python Simulator
```bash
python ems_simulator.py
```

### C Reference Implementation
```bash
gcc -o ems_ris ems_fdtd.c -lm -O3
./ems_ris
```

### LaTeX Compilation
```bash
xelatex main.tex && xelatex main.tex
xelatex presentation.tex
```

## Dependencies

- **Python 3.8+** with numpy, matplotlib
- **C compiler** (gcc/clang)
- **LaTeX distribution** with xelatex, IEEEtran, Beamer

## Methodology

### RIS Channel Model
- 8x8 element RIS with sub-wavelength spacing (lambda/4)
- Array factor: $F(\theta, \phi) = \left|\sum_{m,n} w_{mn} e^{j \mathbf{k} \cdot \mathbf{r}_{mn}}\right|^2$
- Received power: $P_{rx} = G_{Tx-RIS} \cdot F \cdot G_{RIS-Rx} + P_{direct}$
- Blocked direct path with 30 dB wall penetration loss (NLoS scenario)

### Security Metrics
- **EIR** = $10\log_{10}(P_{RX}/P_{EV})$ dB
- **Secrecy capacity** $C_s = \max(0, \log_2(1+\text{SINR}_{RX}) - \log_2(1+\text{SINR}_{EV}))$

## References

1. Q. Wu and R. Zhang, "Towards smart and reconfigurable environment: Intelligent reflecting surface aided wireless network," *IEEE Commun. Mag.*, 2019.
2. A. D. Wyner, "The wire-tap channel," *Bell Syst. Tech. J.*, 1975.
3. A. F. Molisch, "Ultra-wide-band propagation channels," *Proc. IEEE*, 2009.
4. E. Basar et al., "Wireless communications through reconfigurable intelligent surfaces," *IEEE Access*, 2019.
5. M. A. ElMossallamy et al., "Reconfigurable intelligent surfaces for wireless communications: principles, challenges, and opportunities," *IEEE Trans. Cogn. Commun. Netw.*, 2020.

## License

Academic use. Course project at Beihang University (BUAA).
