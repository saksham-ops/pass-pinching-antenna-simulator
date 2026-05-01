function [H, G, h_eff] = PASS_ChannelModel(P, Env, X)
%PASS_CHANNELMODEL  Computes PASS channel matrices for given PA positions.
%
%  Inputs:
%   P    – system parameters struct
%   Env  – environment struct
%   X    – [M × N] matrix of PA x-positions on each waveguide
%          X(m,n) = x-coordinate of m-th PA on n-th waveguide
%
%  Outputs:
%   H    – {K × 1} cell, H{k} is [N*M × 1] free-space channel vector
%            for user k  (Wang 2025, eq.28)
%   G    – [N*M × N] block-diagonal in-waveguide channel matrix
%            (Wang 2025, eq.29, eq.32)
%   h_eff– [N*M × K] effective combined channel  G * H stacked
%
%  Channel components (Wang 2025 §II, Liu 2026 §II-A):
%
%  Free-space (LoS):  h_k_nm = η·exp(-jβ₀·r_knm) / r_knm
%  In-waveguide:      g_nm   = α_m · exp(-jβg·x_nm)
%  Effective:         h_eff_k = Σ_n Σ_m  g_nm · h_k_nm
%
%  Path loss models:
%   LoS  → FSPL + Rician fading   (K_rice = P.K_rician)
%   NLoS → FSPL + extra wall loss + Rayleigh fading
% -------------------------------------------------------------------------

[M, N] = size(X);
K      = Env.K;
NM     = N * M;

% Power radiation coefficients  α_m  (equal-power model, Wang eq.21)
alpha = P.alpha_eq;   % [M×1]

%% Build in-waveguide channel matrix G  [NM × N]  (Wang eq.29, eq.32)
G = zeros(NM, N);
for n = 1:N
    for m = 1:M
        row = (n-1)*M + m;
        xnm = X(m, n);
        % In-waveguide: nearly lossless phase shift (Wang eq.16)
        % plus small attenuation: exp(-alpha_g * xnm)
        g_nm = alpha(m) * exp(-P.alpha_g * xnm) * ...
               exp(-1j * P.betag * xnm);
        G(row, n) = g_nm;
    end
end

%% Build free-space channel vectors H{k}  [NM × 1]  (Wang eq.28)
H = cell(K, 1);
for k = 1:K
    hk = zeros(NM, 1);
    ux = Env.user_pos(k,1);
    uy = Env.user_pos(k,2);
    uz = Env.user_pos(k,3);

    for n = 1:N
        wg_y = Env.wg_y(n);
        wg_z = Env.wg_z(n);
        for m = 1:M
            xnm = X(m, n);
            row = (n-1)*M + m;

            % 3-D distance (Wang eq.30)
            r_knm = sqrt((xnm - ux)^2 + (wg_y - uy)^2 + (wg_z - uz)^2);
            r_knm = max(r_knm, 0.1);   % avoid singularity

            % LoS check
            is_los = Env.check_LoS(ux, uy, xnm, wg_y);

            % Deterministic (mean) free-space component  (Wang eq.24, Liu eq.1)
            h_det = P.eta * exp(-1j * P.beta0 * r_knm) / r_knm;

            % Small-scale fading overlay
            if P.use_fading
                if is_los
                    % Rician: K-factor = P.K_rician
                    K_r = P.K_rician;
                    mu  = sqrt(K_r/(K_r+1));
                    sig = sqrt(1/(2*(K_r+1)));
                    fade = (mu + sig*(randn+1j*randn));
                else
                    % Rayleigh fading
                    extra_loss = 10^(-(Env.wall_loss_dB + ...
                                       Env.obst_loss_dB)/20);
                    fade = extra_loss * (randn + 1j*randn)/sqrt(2);
                end
            else
                if is_los
                    fade = 1;
                else
                    fade = 10^(-Env.wall_loss_dB/20);
                end
            end

            hk(row) = h_det * fade;
        end
    end
    H{k} = hk;
end

%% Effective combined channel  Ψ = G^H · H  (Wang eq.58/66)
%  h_eff(:,k) = G^H * H{k}  →  [N × 1]
h_eff = zeros(N, K);
for k = 1:K
    Psi_k = G' * H{k};    % [N×1]
    h_eff(:,k) = Psi_k;
end
end
