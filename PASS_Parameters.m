function P = PASS_Parameters()
%PASS_PARAMETERS  Returns a struct with all system/simulation parameters.
%
%  Values aligned with Wang et al. (2025) Section IV numerical setup
%  and Liu et al. (2026) survey fundamentals.
%
%  -----------------------------------------------------------------------
%  CHANNEL / RF
P.fc        = 15e9;             % Carrier frequency [Hz]  (Wang §IV)
%disp([m, n])
P.lambda    = 3e8 / P.fc;      % Free-space wavelength [m]
P.beta0     = 2*pi / P.lambda; % Free-space propagation constant [rad/m]

%  WAVEGUIDE (dielectric, Wang §II-A)
P.ng        = 1.4;              % Effective refractive index of waveguide
P.betag     = 2*pi*P.ng / P.lambda;   % In-waveguide propagation constant
P.alpha_g   = 1e-3;            % Amplitude attenuation [Np/m] ≈0.01 dB/m

%  ROOM GEOMETRY  (Fig.5 in Wang 2025: d0=15m, dx=30m, dy=3m, dz=10m)
P.room_x    = 30;              % Room length [m]
P.room_y    = 30;              % Room width  [m]
P.room_z    = 3;               % Room height [m]

%  WAVEGUIDES  (N waveguides along x-axis, Wang §III-A)
P.N         = 5;               % Number of waveguides  (= N_RF chains)
P.M         = 6;               % Pinching antennas per waveguide
P.wg_z      = 2.8;            % Waveguide height above floor [m]
P.wg_y_span = linspace(5, 25, P.N);  % y-positions of waveguides [m]
P.xmax      = 28;              % Max usable waveguide length [m]
P.delta_x   = 0.1;            % Min PA spacing [m]  (Wang eq.34c)

%  USERS
P.K         = 4;               % Number of users (Wang §IV)
P.user_z    = 0;               % User height [m] (floor level)

%  POWER & NOISE
P.sigma2_dBm = -80;           % Noise power [dBm]  (Wang §IV)
P.sigma2     = 10^(P.sigma2_dBm/10) * 1e-3;   % [W]
P.gamma_dB   = 10;            % Min SINR target [dB]  (Wang §IV)
P.gamma      = 10^(P.gamma_dB/10);

%  CHANNEL GAIN  |η|² = (λ/4π)²  (Wang eq.17, Liu eq.1)
P.eta2       = (P.lambda/(4*pi))^2;   % Free-space channel gain factor
P.eta        = sqrt(P.eta2);

%  POWER MODELS  (Wang §II-B)
%  Equal-power: each PA radiates δ_eq fraction. Sum α²_m = 0.9 (Wang §IV)
P.delta_eq   = 0.9 / P.M;     % Per-antenna equal-power ratio
P.alpha_eq   = sqrt(P.delta_eq) * ones(P.M, 1);

%  Proportional model: δ = sin(κL), same L for all PAs
%  κL set so Σα² = 0.9  → solved numerically
delta_prop   = solve_proportional_delta(P.M, 0.9);
P.delta_prop = delta_prop;
P.alpha_prop = arrayfun(@(m) delta_prop * (sqrt(1-delta_prop^2))^(m-1), ...
                         (1:P.M)');

%  RICIAN / RAYLEIGH FADING
P.K_rician   = 10;            % Rician K-factor for LoS paths [linear]
P.use_fading = true;           % Enable small-scale fading overlay

%  ALGORITHM (Wang Algorithm 2/3)
P.rho_init   = 10;             % Initial penalty factor ρ
P.epsilon    = 0.1;            % Penalty reduction factor ε
P.eps_conv   = 1e-3;           % Convergence threshold
P.max_outer  = 20;             % Max outer-loop iterations
P.max_inner  = 10;             % Max inner-loop iterations
P.Q_search   = 20;            % 1-D grid search points per PA (continuous)

%  MONTE-CARLO
P.n_mc       = 2;             % Number of random user-position trials

%  BENCHMARK flags
P.run_conv_mimo   = true;      % Compute conventional MIMO benchmark
P.run_massive_mimo = true;     % Compute massive MIMO benchmark
end

% ── helper: find δ for proportional model s.t. Σ δ²(1-δ²)^(m-1)=target
function d = solve_proportional_delta(M, target)
    f = @(d) sum(arrayfun(@(m) d^2*(1-d^2)^(m-1), 1:M)) - target;
    d = fzero(f, [1e-6, 1-1e-6]);
end
