function PASS_Plot_Environment(Env, P)
%PASS_PLOT_ENVIRONMENT  Visualise the indoor simulation environment.
%
%  Draws:
%   - Room boundary
%   - Internal walls (thick red)
%   - Soft obstacles (filled brown rectangles)
%   - Waveguide runs (dashed blue lines along x)
%   - User positions (green stars)
%   - LoS/NLoS links from a sample PA point on each waveguide
% -------------------------------------------------------------------------

fig = figure('Name','PASS Indoor Environment','NumberTitle','off', ...
             'Position',[50 50 900 750]);
ax  = axes(fig);
hold(ax,'on'); grid(ax,'on'); box(ax,'on');
ax.FontSize = 11;
ax.XLabel.String = 'x  (m)';
ax.YLabel.String = 'y  (m)';
title(ax, 'Indoor Environment – PASS Deployment', 'FontSize',13,'FontWeight','bold');

%% Room boundary (black)
rx = [0 P.room_x P.room_x 0 0];
ry = [0 0 P.room_y P.room_y 0];
plot(ax, rx, ry, 'k-', 'LineWidth', 2.5);

%% Internal walls (thick red)
for w = 1:size(Env.int_walls,1)
    wl = Env.int_walls(w,:);
    plot(ax, [wl(1) wl(3)], [wl(2) wl(4)], 'r-', 'LineWidth', 3);
end

%% Soft obstacles (brown filled rectangles)
for o = 1:size(Env.obstacles,1)
    cx = Env.obstacles(o,1); cy = Env.obstacles(o,2);
    hw = Env.obstacles(o,3)/2; hd = Env.obstacles(o,4)/2;
    fill(ax, [cx-hw cx+hw cx+hw cx-hw cx-hw], ...
             [cy-hd cy-hd cy+hd cy+hd cy-hd], ...
             [0.6 0.4 0.2], 'FaceAlpha',0.5, 'EdgeColor','k');
end

%% Waveguides (dashed blue, at mid-room labelled)
wg_colors = lines(P.N);
for n = 1:P.N
    plot(ax, [0 P.room_x], [Env.wg_y(n) Env.wg_y(n)], '--', ...
         'Color', wg_colors(n,:), 'LineWidth', 1.8);
    text(ax, P.room_x-1, Env.wg_y(n)+0.5, sprintf('WG%d',n), ...
         'Color', wg_colors(n,:), 'FontSize',9, 'FontWeight','bold');
end

%% Sample PA positions along each waveguide (mid-point)
pa_sample_x = P.xmax / 2;
for n = 1:P.N
    plot(ax, pa_sample_x, Env.wg_y(n), 's', ...
         'Color', wg_colors(n,:), 'MarkerSize',10, ...
         'MarkerFaceColor', wg_colors(n,:));
end

%% Users
for k = 1:Env.K
    ux = Env.user_pos(k,1);
    uy = Env.user_pos(k,2);

    % LoS check from sample PA to user
    is_los = Env.check_LoS(ux, uy, pa_sample_x, Env.wg_y(1));

    if is_los
        mk = 'p'; mc = [0.1 0.7 0.1]; ms = 16;
        lc = [0.2 0.8 0.2];
    else
        mk = 'x'; mc = [0.8 0.1 0.1]; ms = 16;
        lc = [0.8 0.2 0.2];
    end

    plot(ax, ux, uy, mk, 'Color', mc, 'MarkerSize',ms, ...
         'LineWidth', 2.5, 'MarkerFaceColor', mc);
    text(ax, ux+0.4, uy+0.3, sprintf('U%d',k), ...
         'FontSize',10, 'Color', mc, 'FontWeight','bold');

    % Draw link to nearest waveguide sample PA
    plot(ax, [ux pa_sample_x], [uy Env.wg_y(1)], ':', ...
         'Color', lc, 'LineWidth', 1.2);
end

%% Legend
h_wg   = plot(ax, NaN, NaN, 'b--', 'LineWidth',2, 'DisplayName','Waveguide');
h_pa   = plot(ax, NaN, NaN, 'bs',  'MarkerSize',8,'MarkerFaceColor','b', ...
              'DisplayName','Pinching Antenna (sample)');
h_wall = plot(ax, NaN, NaN, 'r-',  'LineWidth',3, 'DisplayName','Internal Wall');
h_obst = fill(ax, NaN, NaN, [0.6 0.4 0.2], 'FaceAlpha',0.5, ...
              'DisplayName','Soft Obstacle');
h_los  = plot(ax, NaN, NaN, 'gp',  'MarkerSize',14,'MarkerFaceColor','g', ...
              'DisplayName','User (LoS)');
h_nlos = plot(ax, NaN, NaN, 'rx',  'MarkerSize',14,'LineWidth',2.5, ...
              'DisplayName','User (NLoS)');

legend(ax, [h_wg h_pa h_wall h_obst h_los h_nlos], ...
       'Location','northeastoutside', 'FontSize',10);

xlim(ax, [-1 P.room_x+1]);
ylim(ax, [-1 P.room_y+1]);
axis(ax, 'equal');

%% Add colour-coded LoS map as background
x_grid = linspace(0, P.room_x, 120);
y_grid = linspace(0, P.room_y, 120);
los_map = zeros(length(y_grid), length(x_grid));
ref_x = P.room_x/2; ref_y = mean(Env.wg_y);
for xi = 1:length(x_grid)
    for yi = 1:length(y_grid)
        los_map(yi,xi) = Env.check_LoS(x_grid(xi), y_grid(yi), ref_x, ref_y);
    end
end
[XX,YY] = meshgrid(x_grid, y_grid);
contourf(ax, XX, YY, los_map, 1, 'FaceAlpha',0.08, ...
         'LineStyle','none');
colormap(ax, [1 0.9 0.9; 0.9 1 0.9]);

hold(ax,'off');
drawnow;

fprintf('   Environment plot generated (Figure 1).\n');
end
