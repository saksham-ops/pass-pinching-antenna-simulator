%% =========================================================================
%  PASS_Main.m  –  Pinching-Antenna System (PASS) Indoor Simulation
%  Minor Project: 6G Flexible-Antenna Communication
%
%  Four-Stage Study:
%    Stage 1 – Random PA placement        (baseline)
%    Stage 2 – Transmit beamforming only  (fixed random PA positions)
%    Stage 3 – PA position optimisation   (ZF beamforming)
%    Stage 4 – Joint PA + beamforming     (penalty-based AO / ZF-AO)
%
%  Key equations drawn from:
%    [Wang et al. 2025]  arXiv:2502.05917v3  (physics model + algorithms)
%    [Eteng 2025]        IJERD Vol.21 No.3   (deployment scenarios)
%    [Liu et al. 2026]   arXiv:2601.18927v1  (comprehensive survey)
%
%  Toolboxes used: Communications Toolbox, Phased Array System Toolbox,
%                  Signal Processing Toolbox
%  MATLAB R2023b or later recommended
% =========================================================================
clc; clear; close all;
rng(42);                        % reproducibility

fprintf('=============================================================\n');
fprintf(' PASS Indoor Simulation – 6G Minor Project\n');
fprintf('=============================================================\n\n');

%% ── 1. SYSTEM PARAMETERS ──────────────────────────────────────────────
P = PASS_Parameters();          % load all shared parameters

%% ── 2. INDOOR ENVIRONMENT ─────────────────────────────────────────────
fprintf('[1/5] Building indoor environment...\n');
Env = PASS_Environment(P);      % walls, blockers, waveguide layout
PASS_Plot_Environment(Env, P);  % Figure 1

%% ── 3. CHANNEL MODEL ──────────────────────────────────────────────────
fprintf('[2/5] Generating channel models...\n');
% Channel is re-computed inside each stage for the current PA positions

%% ── 4. STAGE 1 – RANDOM PA PLACEMENT (BASELINE) ──────────────────────
fprintf('[3/5] Stage 1: Random PA placement...\n');
S1 = PASS_Stage1_Random(P, Env);
fprintf('      Avg SINR = %.2f dB | Tx Power = %.2f dBm\n', ...
        S1.avg_sinr_dB, S1.tx_power_dBm);

%% ── 5. STAGE 2 – BEAMFORMING ONLY (FIXED RANDOM POSITIONS) ───────────
fprintf('[4/5] Stage 2: Transmit beamforming on random PA positions...\n');
S2 = PASS_Stage2_BeamformOnly(P, Env, S1.X_rand);
fprintf('      Avg SINR = %.2f dB | Tx Power = %.2f dBm\n', ...
        S2.avg_sinr_dB, S2.tx_power_dBm);

%% ── 6. STAGE 3 – PA POSITION OPTIMISATION ONLY (ZF fixed) ────────────
fprintf('[5/5] Stage 3: PA position optimisation (ZF beamforming)...\n');
S3 = PASS_Stage3_PosOpt(P, Env);
fprintf('      Avg SINR = %.2f dB | Tx Power = %.2f dBm\n', ...
        S3.avg_sinr_dB, S3.tx_power_dBm);

%% ── 7. STAGE 4 – JOINT PA + BEAMFORMING (ZF-AO) ──────────────────────
fprintf('[5/5] Stage 4: Joint PA position + beamforming optimisation...\n');
S4 = PASS_Stage4_Joint(P, Env);
fprintf('      Avg SINR = %.2f dB | Tx Power = %.2f dBm\n', ...
        S4.avg_sinr_dB, S4.tx_power_dBm);

%% ── 8. COMPARATIVE PLOTS ──────────────────────────────────────────────
fprintf('\nGenerating result plots...\n');
PASS_Plot_Results(P, Env, S1, S2, S3, S4);

fprintf('\n[Done] All stages complete.\n');
fprintf('=============================================================\n');
