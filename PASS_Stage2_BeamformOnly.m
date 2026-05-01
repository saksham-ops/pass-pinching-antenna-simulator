function S2 = PASS_Stage2_BeamformOnly(P, Env, X_fixed)
%PASS_STAGE2_BEAMFORMONLY  Stage 2: ZF beamforming on fixed PA positions.
%
%  PA positions are FIXED (taken from Stage 1 random draw).
%  We apply Zero-Forcing beamforming (Wang 2025, Algorithm 3 without
%  position update) to eliminate inter-user interference.
%
%  This isolates the gain from beamforming alone.
%
%  Wang 2025 §III-D:  W = Ψ·(Ψ^H·Ψ)^{-1}·P^{1/2}
%  where Ψ = G^H · H  (effective channel matrix)
% -------------------------------------------------------------------------

n_mc = P.n_mc;
SINR_all     = zeros(P.K, n_mc);
rate_all     = zeros(1,   n_mc);
power_all    = zeros(1,   n_mc);

for mc = 1:n_mc
    Env_mc = Env;
    Env_mc.user_pos = random_users(P.K, P.room_x, P.room_y);

    % Channel with FIXED random PA positions
    [~, ~, h_eff] = PASS_ChannelModel(P, Env_mc, X_fixed);

    % ZF beamformer (Wang Algorithm 3, position update skipped)
    [W, ~] = PASS_ZFBeamformer(P, h_eff);

    m = PASS_ComputeMetrics(P, Env_mc, X_fixed, W);
    SINR_all(:,mc)  = m.SINR_lin;
    rate_all(mc)    = m.sum_rate;
    power_all(mc)   = m.tx_power;
end

S2.X             = X_fixed;
S2.SINR_dB       = 10*log10(mean(SINR_all,2) + 1e-10);
S2.avg_sinr_dB   = mean(S2.SINR_dB);
S2.tx_power      = mean(power_all);
S2.tx_power_dBm  = 10*log10(S2.tx_power*1e3 + 1e-20);
S2.sum_rate      = mean(rate_all);
S2.SINR_all_dB   = 10*log10(SINR_all + 1e-10);
S2.power_all_dBm = 10*log10(power_all*1e3 + 1e-20);
S2.label         = 'Stage 2: ZF BF (random pos)';

fprintf('   Coverage: %.1f%%\n', 100*mean(mean(SINR_all,2)>=P.gamma));
end

function upos = random_users(K, Lx, Ly)
    margin = 2;
    upos = zeros(K,3);
    upos(:,1) = margin + (Lx-2*margin)*rand(K,1);
    upos(:,2) = margin + (Ly-2*margin)*rand(K,1);
end
