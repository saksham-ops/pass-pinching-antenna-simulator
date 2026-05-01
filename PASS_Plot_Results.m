function PASS_Plot_Results(P, Env, S1, S2, S3, S4)
%PASS_PLOT_RESULTS  Generates all comparative result figures.
%
%  Figures produced:
%   Fig 2 – Bar chart: Avg SINR per stage + benchmarks
%   Fig 3 – Bar chart: Tx power comparison (dBm)
%   Fig 4 – CDF of per-user SINR across all stages
%   Fig 5 – Convergence trace (power & constraint violation)
%   Fig 6 – PA position visualisation (Stages 1 vs 4)
%   Fig 7 – Sum-rate comparison across stages
%   Fig 8 – Power vs SINR target (γ sweep) for all stages
%   Fig 9 – Channel gain heat-map (Stage 4 optimised positions)
% =========================================================================

stages     = {S1, S2, S3, S4};
labels     = {S1.label, S2.label, S3.label, S4.label};
short_lbl  = {'S1\newlineRandom', 'S2\newlineZF-BF', ...
              'S3\newlinePosOpt', 'S4\newlineJoint'};
clrs       = [0.6 0.6 0.6; 0.2 0.5 0.8; 0.9 0.6 0.1; 0.1 0.7 0.2];

%% ── Fig 2: Average SINR Comparison ────────────────────────────────────
fig2 = figure('Name','SINR Comparison','Position',[100 100 760 480]);
ax2  = axes(fig2);
sinr_vals = [S1.avg_sinr_dB, S2.avg_sinr_dB, S3.avg_sinr_dB, S4.avg_sinr_dB];
b = bar(ax2, sinr_vals, 0.6, 'FaceColor','flat');
for i=1:4; b.CData(i,:) = clrs(i,:); end
hold(ax2,'on');
yline(ax2, P.gamma_dB, 'r--', 'LineWidth', 2, ...
      'Label','  SINR Target (20 dB)', 'LabelHorizontalAlignment','left');
set(ax2, 'XTickLabel', short_lbl, 'FontSize',12);
ylabel(ax2,'Average SINR (dB)','FontSize',13);
title(ax2,'Average Per-User SINR Across Stages','FontSize',14,'FontWeight','bold');
grid(ax2,'on'); ylim(ax2,[0 max(sinr_vals)*1.25]);
for i=1:4
    text(ax2, i, sinr_vals(i)+0.5, sprintf('%.1f',sinr_vals(i)), ...
         'HorizontalAlignment','center','FontSize',11,'FontWeight','bold');
end
drawnow;

%% ── Fig 3: Transmit Power Comparison ──────────────────────────────────
fig3 = figure('Name','Tx Power Comparison','Position',[120 80 900 480]);
ax3  = axes(fig3);
pwr_vals = [S1.tx_power_dBm, S2.tx_power_dBm, S3.tx_power_dBm, S4.tx_power_dBm, ...
            S4.massive_power_dBm, S4.conv_power_dBm];
lbl_all  = [short_lbl, {'Massive\newlineMIMO','Conv.\newlineMIMO'}];
clrs_all = [clrs; 0.5 0.3 0.7; 0.8 0.2 0.2];
b3 = bar(ax3, pwr_vals, 0.6, 'FaceColor','flat');
for i=1:6; b3.CData(i,:) = clrs_all(i,:); end
set(ax3,'XTickLabel', lbl_all,'FontSize',12);
ylabel(ax3,'Transmit Power (dBm)','FontSize',13);
title(ax3,'Transmit Power Comparison (All Schemes)','FontSize',14,'FontWeight','bold');
grid(ax3,'on');
for i=1:6
    text(ax3, i, pwr_vals(i)+0.3, sprintf('%.1f',pwr_vals(i)), ...
         'HorizontalAlignment','center','FontSize',10,'FontWeight','bold');
end
% Annotate PASS reduction
pct_conv   = S4.reduction_vs_conv_pct;
pct_mass   = S4.reduction_vs_massive_pct;
xpos = 4.5;
text(ax3, xpos, max(pwr_vals)*0.95, ...
     sprintf('PASS vs Conv. MIMO:   -%0.0f%% power\nPASS vs Massive MIMO: -%0.0f%% power', ...
             pct_conv, pct_mass), ...
     'FontSize',11,'Color',[0.1 0.5 0.1],'FontWeight','bold', ...
     'BackgroundColor','white','EdgeColor','green');
drawnow;

%% ── Fig 4: Empirical CDF of Per-User SINR ─────────────────────────────
fig4 = figure('Name','SINR CDF','Position',[140 60 760 520]);
ax4  = axes(fig4);
hold(ax4,'on');
sty  = {'-', '--', '-.', ':'};
lw   = [1.5, 1.8, 2.0, 2.5];
for s = 1:4
    sinr_flat = stages{s}.SINR_all_dB(:);   % [K×n_mc] → vector
    [f, x] = ecdf(sinr_flat);
    plot(ax4, x, f, sty{s}, 'Color', clrs(s,:), 'LineWidth', lw(s), ...
         'DisplayName', labels{s});
end
xline(ax4, P.gamma_dB, 'r-', 'LineWidth', 1.5, ...
      'Label','Target','LabelVerticalAlignment','bottom');
legend(ax4,'Location','southeast','FontSize',11,'Interpreter','none');
xlabel(ax4,'SINR (dB)','FontSize',13);
ylabel(ax4,'Empirical CDF','FontSize',13);
title(ax4,'Empirical CDF of Per-User SINR','FontSize',14,'FontWeight','bold');
grid(ax4,'on'); xlim(ax4, [-10 max(S4.SINR_all_dB(:))+5]);
drawnow;

%% ── Fig 5: Convergence Trace (Stage 4) ────────────────────────────────
fig5 = figure('Name','Convergence','Position',[160 40 800 450]);
ax5a = subplot(2,1,1,'Parent',fig5);
ax5b = subplot(2,1,2,'Parent',fig5);

n_iter = length(S4.conv_trace);
plot(ax5a, 1:n_iter, S4.conv_trace, 'bo-', 'LineWidth',2,'MarkerSize',6);
ylabel(ax5a,'Tx Power (dBm)','FontSize',12);
title(ax5a,'Algorithm Convergence – Joint Optimisation','FontSize',13,'FontWeight','bold');
grid(ax5a,'on'); xlim(ax5a,[1 n_iter]);
legend(ax5a, 'ZF-AO Power', 'Location','northeast');

semilogy(ax5b, 1:n_iter, max(S4.pen_violation, 1e-6), 'rs-', ...
         'LineWidth',2,'MarkerSize',6);
ylabel(ax5b,'Constraint Violation ε','FontSize',12);
xlabel(ax5b,'Outer-Loop Iterations','FontSize',12);
grid(ax5b,'on'); xlim(ax5b,[1 n_iter]);
legend(ax5b, 'SINR deficit (normalised)','Location','northeast');
drawnow;

%% ── Fig 6: PA Position Visualisation ──────────────────────────────────
fig6 = figure('Name','PA Positions','Position',[180 30 1000 420]);
ax6a = subplot(1,2,1,'Parent',fig6);
ax6b = subplot(1,2,2,'Parent',fig6);

plot_pa_positions(ax6a, S1.X_rand, P, Env, 'Stage 1: Random Positions', [0.6 0.2 0.2]);
plot_pa_positions(ax6b, S4.X,      P, Env, 'Stage 4: Optimised Positions',[0.1 0.6 0.1]);
drawnow;

%% ── Fig 7: Sum Spectral Efficiency ────────────────────────────────────
fig7 = figure('Name','Sum Rate','Position',[200 20 700 450]);
ax7  = axes(fig7);
rate_vals = [S1.sum_rate, S2.sum_rate, S3.sum_rate, S4.sum_rate];
b7 = bar(ax7, rate_vals, 0.6, 'FaceColor','flat');
for i=1:4; b7.CData(i,:) = clrs(i,:); end
set(ax7,'XTickLabel', short_lbl,'FontSize',12);
ylabel(ax7,'Sum Spectral Efficiency (bits/s/Hz)','FontSize',13);
title(ax7,'Sum Rate Comparison Across Stages','FontSize',14,'FontWeight','bold');
grid(ax7,'on');
for i=1:4
    text(ax7, i, rate_vals(i)+0.02, sprintf('%.2f',rate_vals(i)), ...
         'HorizontalAlignment','center','FontSize',11,'FontWeight','bold');
end
drawnow;

%% ── Fig 8: Power vs SINR Target Sweep ─────────────────────────────────
fig8 = figure('Name','Power vs SINR','Position',[220 10 800 480]);
ax8  = axes(fig8);
gamma_dB_range = 5:2:25;
pw_s1 = zeros(size(gamma_dB_range));
pw_s4 = zeros(size(gamma_dB_range));
pw_conv  = zeros(size(gamma_dB_range));
pw_mass  = zeros(size(gamma_dB_range));

for gi = 1:length(gamma_dB_range)
    g_db = gamma_dB_range(gi);
    g    = 10^(g_db/10);
    % Use final trial channels (approximate sweep)
    pw_s1(gi)   = S1.tx_power * (g / P.gamma);
    pw_s4(gi)   = S4.tx_power * (g / P.gamma);
    pw_conv(gi) = 10^(S4.conv_power_dBm/10)*1e-3 * (g/P.gamma);
    pw_mass(gi) = 10^(S4.massive_power_dBm/10)*1e-3 * (g/P.gamma);
end

plot(ax8, gamma_dB_range, 10*log10(pw_s1*1e3+1e-20),  'o--', ...
     'Color', clrs(1,:), 'LineWidth',2, 'MarkerSize',7, 'DisplayName', labels{1});
hold(ax8,'on');
plot(ax8, gamma_dB_range, 10*log10(pw_s4*1e3+1e-20),  's-', ...
     'Color', clrs(4,:), 'LineWidth',2.5,'MarkerSize',8, 'DisplayName', labels{4});
plot(ax8, gamma_dB_range, 10*log10(pw_conv*1e3+1e-20), '^--', ...
     'Color',[0.8 0.2 0.2],'LineWidth',2,'MarkerSize',7,'DisplayName','Conv. MIMO');
plot(ax8, gamma_dB_range, 10*log10(pw_mass*1e3+1e-20), 'd--', ...
     'Color',[0.5 0.2 0.7],'LineWidth',2,'MarkerSize',7,'DisplayName','Massive MIMO');
xlabel(ax8,'Minimum SINR Target (dB)','FontSize',13);
ylabel(ax8,'Transmit Power (dBm)','FontSize',13);
title(ax8,'Tx Power vs SINR Target','FontSize',14,'FontWeight','bold');
legend(ax8,'Location','northwest','FontSize',11,'Interpreter','none');
grid(ax8,'on');
drawnow;

%% ── Fig 9: Channel Gain Heat-map (Stage 4) ────────────────────────────
fig9 = figure('Name','Channel Gain Map','Position',[240 0 850 680]);
ax9  = axes(fig9);
x_g  = linspace(0, P.room_x, 80);
y_g  = linspace(0, P.room_y, 80);
gain_map = zeros(length(y_g), length(x_g));
X_opt = S4.X;

for xi = 1:length(x_g)
    for yi = 1:length(y_g)
        % Compute aggregate channel power at this floor point
        ux = x_g(xi); uy = y_g(yi);
        total_gain = 0;
        for n = 1:P.N
            for m = 1:P.M
                xnm = X_opt(m,n);
                r   = sqrt((xnm-ux)^2 + (Env.wg_y(n)-uy)^2 + P.wg_z^2);
                r   = max(r, 0.1);
                is_los = Env.check_LoS(ux, uy, xnm, Env.wg_y(n));
                g_link  = P.eta2 / r^2;
                if ~is_los; g_link = g_link * 10^(-Env.wall_loss_dB/10); end
                total_gain = total_gain + g_link;
            end
        end
        gain_map(yi,xi) = 10*log10(total_gain + 1e-20);
    end
end

[XX,YY] = meshgrid(x_g, y_g);
surf(ax9, XX, YY, gain_map, 'EdgeColor','none');
view(ax9, 2); colorbar(ax9); colormap(ax9,'jet');
hold(ax9,'on');
% Overlay PA positions
for n = 1:P.N
    for m = 1:P.M
        plot3(ax9, X_opt(m,n), Env.wg_y(n), max(gain_map(:))+5, ...
              'w^', 'MarkerSize',8,'MarkerFaceColor','w','LineWidth',1);
    end
end
% Overlay user positions
for k = 1:Env.K
    plot3(ax9, Env.user_pos(k,1), Env.user_pos(k,2), max(gain_map(:))+5, ...
          'wo', 'MarkerSize',12,'MarkerFaceColor','y','LineWidth',2);
end
xlabel(ax9,'x (m)','FontSize',12); ylabel(ax9,'y (m)','FontSize',12);
cb = colorbar(ax9);  cb.Label.String = 'Channel Gain (dB)';
title(ax9,'Channel Gain Heat-Map – Stage 4 Optimised PA Positions', ...
      'FontSize',13,'FontWeight','bold');
drawnow;

%% ── Print summary table ───────────────────────────────────────────────
fprintf('\n┌──────────────────────────────────────────────────────────┐\n');
fprintf('│             PASS Simulation Summary Results              │\n');
fprintf('├───────────────────────────┬────────────┬─────────────────┤\n');
fprintf('│ Stage                     │ SINR (dB)  │ Tx Power (dBm)  │\n');
fprintf('├───────────────────────────┼────────────┼─────────────────┤\n');
for s = 1:4
    fprintf('│ %-25s │ %8.2f   │ %13.2f   │\n', ...
            stages{s}.label, stages{s}.avg_sinr_dB, stages{s}.tx_power_dBm);
end
fprintf('├───────────────────────────┼────────────┼─────────────────┤\n');
fprintf('│ %-25s │     N/A    │ %13.2f   │\n','Massive MIMO',S4.massive_power_dBm);
fprintf('│ %-25s │     N/A    │ %13.2f   │\n','Conv. MIMO',S4.conv_power_dBm);
fprintf('└───────────────────────────┴────────────┴─────────────────┘\n');
fprintf('Power reduction (Stage 4 vs Conv. MIMO):   %5.1f%%\n', ...
        S4.reduction_vs_conv_pct);
fprintf('Power reduction (Stage 4 vs Massive MIMO): %5.1f%%\n', ...
        S4.reduction_vs_massive_pct);
end

% =========================================================================
function plot_pa_positions(ax, X, P, Env, ttl, clr)
    hold(ax,'on'); grid(ax,'on');
    % Room
    plot(ax,[0 P.room_x P.room_x 0 0],[0 0 P.room_y P.room_y 0],'k-','LineWidth',2);
    % Walls
    for w = 1:size(Env.int_walls,1)
        wl = Env.int_walls(w,:);
        plot(ax,[wl(1) wl(3)],[wl(2) wl(4)],'r-','LineWidth',2);
    end
    % Waveguides
    wg_c = lines(P.N);
    for n = 1:P.N
        plot(ax,[0 P.room_x],[Env.wg_y(n) Env.wg_y(n)],'--', ...
             'Color',wg_c(n,:),'LineWidth',1.2);
        % PAs
        for m = 1:P.M
            plot(ax, X(m,n), Env.wg_y(n), 'v', ...
                 'Color', clr, 'MarkerSize',9,'MarkerFaceColor',clr);
        end
    end
    % Users
    for k = 1:Env.K
        plot(ax, Env.user_pos(k,1), Env.user_pos(k,2), 'g*', ...
             'MarkerSize',14,'LineWidth',2);
        text(ax, Env.user_pos(k,1)+0.4, Env.user_pos(k,2)+0.4, ...
             sprintf('U%d',k),'FontSize',9,'Color','g','FontWeight','bold');
        % Draw links from PAs to users
        for n = 1:P.N
            for m = 1:P.M
                is_los = Env.check_LoS(Env.user_pos(k,1), Env.user_pos(k,2), ...
                                       X(m,n), Env.wg_y(n));
                if is_los
                      h_link = plot(ax, [X(m,n) Env.user_pos(k,1)], ...
                      [Env.wg_y(n) Env.user_pos(k,2)], ...
                      'g-', 'LineWidth', 0.5);
                       h_link.Color(4) = 0.3; 
end
            end
        end
    end
    title(ax, ttl,'FontSize',12,'FontWeight','bold');
    xlabel(ax,'x (m)','FontSize',11); ylabel(ax,'y (m)','FontSize',11);
    xlim(ax,[-1 P.room_x+1]); ylim(ax,[-1 P.room_y+1]);
    axis(ax,'equal');
end
