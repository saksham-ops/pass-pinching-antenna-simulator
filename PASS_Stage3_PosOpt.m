function S3 = PASS_Stage3_PosOpt(P, Env)
%PASS_STAGE3_POSOPT  Stage 3: PA position optimisation (ZF beamforming).
%
%  Implements Wang 2025 Algorithm 3 (ZF-based low-complexity algorithm):
%
%  1. Compute optimal power: P_k^opt = γ_k · σ²_k  (eq.63)
%  2. Iteratively optimise each x_{n,m} by 1-D grid search
%     to minimise  tr{(Ψ^H Ψ)^{-1} P^opt}  (eq.64)
%     using the Sherman-Morrison decomposition (eq.67-68)
%  3. After position convergence, compute ZF beamformer W (eq.58)
%
%  The optimisation is run from multiple starting points (n_starts)
%  to mitigate the highly multi-modal landscape (Wang 2025 Fig.4).
% -------------------------------------------------------------------------

n_mc     = P.n_mc;
n_starts = 1;           % random restarts per trial to escape local optima
Q        = P.Q_search;  % grid points in [0, xmax]

SINR_all     = zeros(P.K, n_mc);
rate_all     = zeros(1,   n_mc);
power_all    = zeros(1,   n_mc);
X_best_all   = cell(n_mc,1);

fprintf('   Grid size: %d pts | Restarts: %d\n', Q, n_starts);

for mc = 1:n_mc
    Env_mc = Env;
    Env_mc.user_pos = random_users(P.K, P.room_x, P.room_y);

    best_power = inf;
    X_best     = [];

    for rs = 1:n_starts
        X0 = init_pa_positions(P);
        X_opt = zf_pos_optimise(P, Env_mc, X0, Q);

        [~, ~, h_eff] = PASS_ChannelModel(P, Env_mc, X_opt);
        [~, pw]       = PASS_ZFBeamformer(P, h_eff);

        if pw < best_power
            best_power = pw;
            X_best     = X_opt;
        end
    end

    [~, ~, h_eff] = PASS_ChannelModel(P, Env_mc, X_best);
    [W, ~]        = PASS_ZFBeamformer(P, h_eff);
    m             = PASS_ComputeMetrics(P, Env_mc, X_best, W);

    SINR_all(:,mc)  = m.SINR_lin;
    rate_all(mc)    = m.sum_rate;
    power_all(mc)   = m.tx_power;
    X_best_all{mc}  = X_best;
end

S3.X             = X_best_all{end};
S3.SINR_dB       = 10*log10(mean(SINR_all,2) + 1e-10);
S3.avg_sinr_dB   = mean(S3.SINR_dB);
S3.tx_power      = mean(power_all);
S3.tx_power_dBm  = 10*log10(S3.tx_power*1e3 + 1e-20);
S3.sum_rate      = mean(rate_all);
S3.SINR_all_dB   = 10*log10(SINR_all + 1e-10);
S3.power_all_dBm = 10*log10(power_all*1e3 + 1e-20);
S3.label         = 'Stage 3: Pos-Opt (ZF)';

fprintf('   Coverage: %.1f%%\n', 100*mean(mean(SINR_all,2)>=P.gamma));
end

% =========================================================================
function X_opt = zf_pos_optimise(P, Env, X_init, Q)
%ZF_POS_OPTIMISE  Element-wise 1-D grid search for PA positions.
%
%  Wang 2025 Algorithm 3 inner loop:
%  For each (n,m), fix all others and search over S_{n,m} to
%  maximise  a_n^H (B_n B_n^H)^{-1} P_opt (B_n B_n^H)^{-1} a_n
%           ─────────────────────────────────────────────────────
%           1 + a_n^H (B_n B_n^H)^{-1} a_n
%  (Sherman-Morrison form, Wang eq.68)

X   = X_init;
obj_prev = inf;

P_opt = P.gamma * P.sigma2 * ones(P.K, 1);   % optimal power per user

for iter = 1:P.max_inner
    fprintf('      Iter %d/%d optimizing PAs...\n', iter, P.max_inner);
    for n = 1:P.N
        for m = 1:P.M
            % Feasible range for x_{n,m}  (Wang eq.56)
            x_lo = (m==1)*0 + (m>1)*(X(max(1,m-1),n) + P.delta_x);
            x_hi = (m==P.M)*P.xmax + (m<P.M)*(X(min(P.M,m+1),n) - P.delta_x);
            x_lo = max(x_lo, 0);
            x_hi = min(x_hi, P.xmax);
            if x_lo >= x_hi; continue; 
            end

            % 1-D grid search
            grid_pts = linspace(x_lo, x_hi, Q);
            obj_grid = zeros(1, Q);
            for qi = 1:Q
                X_try      = X;
                X_try(m,n) = grid_pts(qi);
                [~,~,h_e]  = PASS_ChannelModel(P, Env, X_try);
                obj_grid(qi) = zf_cost(h_e, P_opt);
            end
            [~, qi_best] = min(obj_grid);
            X(m,n) = grid_pts(qi_best);
        end
    end

    % Check convergence
    [~,~,h_eff] = PASS_ChannelModel(P, Env, X);
    obj_cur = zf_cost(h_eff, P_opt);
    if abs(obj_prev - obj_cur)/(abs(obj_prev)+1e-15) < P.eps_conv
        break;
    end
    obj_prev = obj_cur;
end
X_opt = X;
end

% ── ZF objective: tr{(Ψ^H Ψ)^{-1} P_opt}  (Wang eq.64a) ─────────────
function c = zf_cost(h_eff, P_opt)
    Psi = h_eff;   % [N×K]
    A   = Psi' * Psi + 1e-10*eye(size(Psi,2));
    c   = real(trace(A \ diag(P_opt)));
end

% ── Helpers ──────────────────────────────────────────────────────────
function X = init_pa_positions(P)
    X = zeros(P.M, P.N);
    for n = 1:P.N
        pos = sort(rand(P.M,1)) * (P.xmax - P.M*P.delta_x);
        for m = 1:P.M; pos(m) = pos(m) + (m-1)*P.delta_x; end
        X(:,n) = pos;
    end
end

function upos = random_users(K, Lx, Ly)
    margin = 2;
    upos = zeros(K,3);
    upos(:,1) = margin + (Lx-2*margin)*rand(K,1);
    upos(:,2) = margin + (Ly-2*margin)*rand(K,1);
end
