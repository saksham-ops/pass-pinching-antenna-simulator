# PASS Indoor Simulation – 6G Minor Project
### Pinching-Antenna System (PASS) for Indoor Wireless Communications

---

## 📁 File Structure

```
PASS_Simulation/
├── PASS_Main.m                  ← RUN THIS FIRST
├── PASS_Parameters.m            ← All system parameters
├── PASS_Environment.m           ← Indoor room model (walls, obstacles)
├── PASS_ChannelModel.m          ← Free-space + fading + in-waveguide
├── PASS_ComputeMetrics.m        ← SINR, rate, power metrics
├── PASS_ZFBeamformer.m          ← ZF beamformer (Wang 2025 eq.58-63)
├── PASS_Stage1_Random.m         ← Baseline: random PA + MF beamforming
├── PASS_Stage2_BeamformOnly.m   ← ZF BF on fixed random PA positions
├── PASS_Stage3_PosOpt.m         ← PA position opt (ZF-AO, Alg. 3)
├── PASS_Stage4_Joint.m          ← Joint opt + MIMO benchmarks
├── PASS_Plot_Environment.m      ← Figure 1: room layout
└── PASS_Plot_Results.m          ← Figures 2–9: all results
```

---

## 🚀 How to Run

1. Open MATLAB (R2023b+ recommended)
2. `cd` to the `PASS_Simulation/` folder
3. Run: `PASS_Main`

All 9 figures will be generated automatically.

---

## 📐 System Model

### Indoor Environment
| Parameter | Value |
|-----------|-------|
| Room size | 30 × 30 × 3 m |
| Internal walls | 4 concrete partitions (15 dB loss) |
| Soft obstacles | 5 furniture clusters (5 dB loss) |
| Carrier frequency | 15 GHz |
| Waveguides (N) | 5 (ceiling-mounted, y-spaced at 6 m) |
| PAs per waveguide (M) | 6 |
| Users (K) | 4 |
| Min SINR target (γ) | 20 dB |
| Noise power | −80 dBm |

### Channel Models
| Component | Model |
|-----------|-------|
| LoS links | Free-space path loss + Rician fading (K = 10) |
| NLoS links | FSPL + 15 dB wall loss + Rayleigh fading |
| In-waveguide | Phase shift exp(−jβ_g x) + small attenuation 0.001 Np/m |
| LoS detection | Ray-casting in x-y plane through all walls/obstacles |

---

## 🔬 Key Equations (from papers)

### Free-space channel (Wang 2025, eq. 17 / Liu 2026, eq. 1)
```
h_k,n,m = η · exp(−jβ₀ r_k,n,m) / r_k,n,m
```

### In-waveguide channel (Wang 2025, eq. 25)
```
g_n,m = α_m · exp(−α_g x_n,m) · exp(−jβ_g x_n,m)
```

### Equal-power model – radiation coefficient (Wang 2025, eq. 21)
```
α_m = √δ_eq   where  Σ δ_eq = 0.9  (Wang §IV setup)
```

### SINR (Wang 2025, eq. 33)
```
SINR_k = |h_eff_k^H w_k|² / (Σ_{i≠k} |h_eff_k^H w_i|² + σ²_k)
```

### ZF beamformer (Wang 2025, eq. 58)
```
W = Ψ · (Ψ^H Ψ)⁻¹ · P^{1/2}
```

### Optimal power allocation (Wang 2025, eq. 63)
```
P_k^opt = γ_k · σ²_k
```

### Sherman-Morrison position update (Wang 2025, eq. 67-68)
```
(Ψ^H Ψ)⁻¹ = (B_n B_n^H)⁻¹ − [(B_n B_n^H)⁻¹ a_n a_n^H (B_n B_n^H)⁻¹] / (1 + a_n^H (B_n B_n^H)⁻¹ a_n)
```

---

## 📊 Simulation Stages

| Stage | Description | BF | PA Position |
|-------|-------------|-----|-------------|
| 1 | Random baseline | Matched Filter | Random |
| 2 | ZF beamforming only | ZF (Wang Alg.3) | Fixed random |
| 3 | Position optimisation | ZF | 1-D grid search AO |
| 4 | Joint optimisation | ZF-AO | 1-D grid search AO |

---

## 📈 Expected Outputs (9 Figures)

| Figure | Title |
|--------|-------|
| Fig 1 | Indoor Environment Layout (LoS/NLoS map) |
| Fig 2 | Average SINR per Stage (bar chart) |
| Fig 3 | Transmit Power vs All Schemes including MIMO benchmarks |
| Fig 4 | Empirical CDF of Per-User SINR |
| Fig 5 | Algorithm Convergence (power + constraint violation) |
| Fig 6 | PA Position Comparison: Random vs Optimised |
| Fig 7 | Sum Spectral Efficiency per Stage |
| Fig 8 | Tx Power vs SINR Target (γ sweep 5–25 dB) |
| Fig 9 | Channel Gain Heat-Map (Stage 4 positions) |

---

## ⚙️ Key Parameters to Tune

In `PASS_Parameters.m`:

```matlab
P.N         = 5;     % Number of waveguides
P.M         = 6;     % PAs per waveguide
P.K         = 4;     % Users
P.gamma_dB  = 20;    % SINR target [dB]
P.n_mc      = 50;    % Monte-Carlo trials (reduce to 10 for quick test)
P.Q_search  = 200;   % Grid points for 1-D search (reduce for speed)
P.K_rician  = 10;    % Rician K-factor (LoS links)
P.use_fading = true; % Toggle fading on/off
```

---

## 📚 References

1. **Wang et al. (2025)** "Modeling and Beamforming Optimization for Pinching-Antenna Systems" arXiv:2502.05917v3 — *Physics model, signal model, Algorithm 2 (penalty-AO) and Algorithm 3 (ZF-AO)*

2. **Eteng (2025)** "Pinching Antennas: Providing Last-meter Coverage in Non-Line-of-Sight Channels" IJERD Vol.21 No.3 — *Deployment scenarios, coupled-mode power expressions*

3. **Liu et al. (2026)** "A Survey of Pinching-Antenna Systems (PASS)" arXiv:2601.18927v1 — *Signal/channel model (eq.1-3), hardware models, SWAN/C-PASS/M-PASS variants*

---

## 🛠️ MATLAB Toolboxes Used

- **Communications Toolbox** – channel fading, AWGN
- **Phased Array System Toolbox** – beamforming utilities
- **Signal Processing Toolbox** – CDF computation, filtering
- **5G Toolbox** – (available for future channel model extension)

---
