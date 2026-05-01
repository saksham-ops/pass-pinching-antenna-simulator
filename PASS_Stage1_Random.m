function S1 = PASS_Stage1_Random(P, Env)
%PASS_STAGE1_RANDOM  Stage 1: Random PA placement (baseline).
%
%  PA positions are drawn uniformly at random on each waveguide.
%  Beamforming = equal-power omni (identity scaled).
%  Results averaged over P.n_mc Monte-Carlo user drops.
%
%  This gives the true baseline: no intelligence in either
%  placement or beamforming.
% -------------------------------------------------------------------------

n_mc = P.n_mc;
SINR_all     = zeros(P.K, n_mc);
rate_all     = zeros(1,   n_mc);
power_all    = zeros(1,   n_mc);
X_final      = cell(n_mc, 1);

for mc = 1:n_mc
    % Draw random user positions each trial
    Env_mc = Env;
    Env_mc.user_pos = random_users(P.K, P.room_x, P.room_y);

    % Random PA x-positions on each waveguide (with min-spacing constraint)
    X = random_pa_positions(P);
    X_final{mc} = X;

    % Beamforming: equal-power, phase-matched to each user's nearest PA
    %  Simple matched filter (normalised) as the "no-BF" baseline
    [~, ~, h_eff] = PASS_ChannelModel(P, Env_mc, X);

    % MF beamformer (treating each user independently, normalised)
    W = zeros(P.N, P.K);
    for k = 1:P.K
        hk = h_eff(:,k);
        if norm(hk) > 0
            W(:,k) = hk / norm(hk) * sqrt(P.gamma * P.sigma2);
        end
    end

    m = PASS_ComputeMetrics(P, Env_mc, X, W);
    SINR_all(:,mc)  = m.SINR_lin;
    rate_all(mc)    = m.sum_rate;
    power_all(mc)   = m.tx_power;
end

% Store representative random positions (last trial)
S1.X_rand        = X_final{end};

% Averaged metrics
S1.SINR_dB       = 10*log10(mean(SINR_all, 2) + 1e-10);
S1.avg_sinr_dB   = mean(S1.SINR_dB);
S1.tx_power      = mean(power_all);
S1.tx_power_dBm  = 10*log10(S1.tx_power * 1e3 + 1e-20);
S1.sum_rate      = mean(rate_all);
S1.SINR_all_dB   = 10*log10(SINR_all + 1e-10);   % [K × n_mc] for CDF
S1.power_all_dBm = 10*log10(power_all*1e3 + 1e-20);
S1.label         = 'Stage 1: Random PA (MF)';

fprintf('   MC trials: %d | Coverage: %.1f%%\n', n_mc, ...
        100*mean(mean(SINR_all,2) >= P.gamma));
end

% ── helpers ────────────────────────────────────────────────────────────
function X = random_pa_positions(P)
%  Draw M random x-positions per waveguide respecting min-spacing Δx
    X = zeros(P.M, P.N);
    for n = 1:P.N
        positions = sort(rand(P.M,1) * (P.xmax - P.M*P.delta_x));
        for m = 1:P.M
            positions(m) = positions(m) + (m-1)*P.delta_x;
        end
        X(:,n) = positions;
    end
end

function upos = random_users(K, Lx, Ly)
    margin = 2;
    upos = zeros(K,3);
    upos(:,1) = margin + (Lx-2*margin)*rand(K,1);
    upos(:,2) = margin + (Ly-2*margin)*rand(K,1);
end
