function metrics = PASS_ComputeMetrics(P, Env, X, W)
%PASS_COMPUTEMETRICS  Computes SINR, sum-rate, and transmit power.
%
%  Inputs:
%   P   – parameters
%   Env – environment
%   X   – [M×N] PA position matrix
%   W   – [N×K] transmit beamforming matrix
%
%  Outputs (struct):
%   metrics.SINR_dB    [K×1]  per-user SINR in dB
%   metrics.rate_bpHz  [K×1]  per-user rate [bits/s/Hz]
%   metrics.sum_rate   scalar  sum spectral efficiency [bits/s/Hz]
%   metrics.tx_power   scalar  total transmit power [W]
%   metrics.tx_power_dBm  scalar  [dBm]
%   metrics.avg_sinr_dB   scalar
%   metrics.coverage_pct  fraction of users meeting SINR target
%
%  Uses SINR formula (Wang 2025, eq.33):
%    SINR_k = |h_eff_k^H · w_k|² / (Σ_{i≠k}|h_eff_k^H·w_i|² + σ²_k)
% -------------------------------------------------------------------------

[~, N_ch, h_eff] = PASS_ChannelModel(P, Env, X);

K = Env.K;
SINR     = zeros(K, 1);
rate_bpHz= zeros(K, 1);

for k = 1:K
    hk = h_eff(:, k);   % [N×1] effective channel for user k
    % Desired signal power
    sig_power = abs(hk' * W(:,k))^2;
    % Interference power
    intf_power = 0;
    for i = 1:K
        if i ~= k
            intf_power = intf_power + abs(hk' * W(:,i))^2;
        end
    end
    SINR(k) = sig_power / (intf_power + P.sigma2);
    rate_bpHz(k) = log2(1 + SINR(k));
end

% Total transmit power = Σ_k ||w_k||²
tx_power = sum(sum(abs(W).^2));

metrics.SINR_dB      = 10*log10(max(SINR, 1e-10));
metrics.SINR_lin     = SINR;
metrics.rate_bpHz    = rate_bpHz;
metrics.sum_rate     = sum(rate_bpHz);
metrics.tx_power     = tx_power;
metrics.tx_power_dBm = 10*log10(tx_power * 1e3 + 1e-20);
metrics.avg_sinr_dB  = mean(metrics.SINR_dB);
metrics.coverage_pct = mean(SINR >= P.gamma) * 100;
metrics.h_eff        = h_eff;
end
