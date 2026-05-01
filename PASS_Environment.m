function Env = PASS_Environment(P)
%PASS_ENVIRONMENT  Creates the indoor simulation environment.
%
%  Models:
%   - Rectangular room with outer walls
%   - Internal wall segments (concrete blockers)
%   - Furniture-scale obstacles (soft blockers)
%   - Waveguide layout pre-deployed along room ceiling (x-axis)
%   - User positions (random within service area)
%   - LoS / NLoS classification per user per PA
%
%  References:
%   Eteng (2025) §III: single/multi-waveguide deployment scenarios
%   Liu et al. (2026) §II-A: in-waveguide + free-space propagation
%   Wang et al. (2025) §IV: simulation setup geometry
% -------------------------------------------------------------------------

%% Room bounding box
Env.room_x = P.room_x;
Env.room_y = P.room_y;
Env.room_z = P.room_z;

%% Outer walls  [x1 y1 x2 y2 thickness material]
%  Stored as line segments in the x-y plane
Env.outer_walls = [
    0,       0,       P.room_x, 0;          % South wall
    0,       P.room_y,P.room_x, P.room_y;   % North wall
    0,       0,       0,       P.room_y;    % West wall
    P.room_x,0,       P.room_x, P.room_y;   % East wall
];

%% Internal walls (concrete, strong blockers – 15 dB extra loss)
%  Format: [x1 y1 x2 y2]
Env.int_walls = [
    10,  0,   10, 12;    % Vertical partition (west side)
    20,  18,  20, 30;    % Vertical partition (east side)
    0,   15,  15, 15;    % Horizontal corridor wall
    22,  8,   30, 8;     % Horizontal partition (south-east)
];
Env.wall_loss_dB = 10;   % penetration loss per concrete wall [dB]. Has been reduced to increase coverage

%% Furniture / soft obstacles (wood/glass – 5 dB extra loss)
%  Format: rectangular obstacle [x_centre y_centre width depth]
Env.obstacles = [
    5,   5,   3, 2;     % Desk cluster 1
    5,   25,  3, 2;     % Desk cluster 2
    25,  5,   3, 2;     % Server rack
    25,  25,  3, 2;     % Cabinet
    15,  15,  4, 4;     % Central meeting table
];
Env.obst_loss_dB = 5;

%% Waveguide positions (ceiling mounted at z = P.wg_z)
%  Each waveguide runs along the x-axis at a specific y, z
%  (Wang 2025 Fig.5: waveguides along x-axis, spaced 6 m apart in y)
Env.N   = P.N;
Env.wg_y = P.wg_y_span;           % y-coords of N waveguides
Env.wg_z = P.wg_z * ones(1,P.N); % z-coord (constant ceiling height)

%% User positions – uniformly distributed in service area
%  Service area: [2, room_x-2] × [2, room_y-2] at floor level (z=0)
Env.K = P.K;
Env.user_pos = generate_users(P.K, P.room_x, P.room_y);

%% LoS / NLoS map (precomputed for environment geometry)
%  LoS(k, n, m) = true if user k has LoS to position (xnm, wg_y(n), wg_z)
%  We compute a function handle for on-the-fly LoS check
Env.check_LoS = @(ux, uy, tx, ty) check_LoS_2D( ...
    ux, uy, tx, ty, Env.int_walls, Env.obstacles);

%% Path-loss model selector per link
%  LoS  → Free-space + Rician K-factor = P.K_rician
%  NLoS → Free-space + extra wall/obstacle loss + Rayleigh fading
Env.pl_model.LoS_extra_dB  = 0;
Env.pl_model.NLoS_extra_dB = Env.wall_loss_dB;   % at least 1 wall assumed

fprintf('   Room: %.0fx%.0fx%.0f m | %d waveguides | %d users\n', ...
        P.room_x, P.room_y, P.room_z, P.N, P.K);
fprintf('   Internal walls: %d | Soft obstacles: %d\n', ...
        size(Env.int_walls,1), size(Env.obstacles,1));
end

% =========================================================================
function upos = generate_users(K, Lx, Ly)
%  Random user positions (floor level z=0) inside service area
    margin = 2;
    upos = zeros(K, 3);
    upos(:,1) = margin + (Lx - 2*margin) * rand(K,1);
    upos(:,2) = margin + (Ly - 2*margin) * rand(K,1);
    upos(:,3) = 0;
end

% =========================================================================
function los = check_LoS_2D(ux, uy, tx, ty, int_walls, obstacles)
%CHECK_LOS_2D  Ray-casting LoS check in the x-y plane.
%
%  Returns true if the straight-line path from (ux,uy) to (tx,ty)
%  does NOT intersect any internal wall or obstacle rectangle.
%
    los = true;
    % Check internal wall segments
    for w = 1:size(int_walls,1)
        if segments_intersect(ux,uy,tx,ty, ...
                int_walls(w,1),int_walls(w,2), ...
                int_walls(w,3),int_walls(w,4))
            los = false;
            return;
        end
    end
    % Check obstacle rectangles (treat as 4 wall segments)
    for o = 1:size(obstacles,1)
        cx = obstacles(o,1); cy = obstacles(o,2);
        hw = obstacles(o,3)/2; hd = obstacles(o,4)/2;
        corners = [cx-hw, cy-hd; cx+hw, cy-hd;
                   cx+hw, cy+hd; cx-hw, cy+hd];
        for s = 1:4
            s2 = mod(s,4)+1;
            if segments_intersect(ux,uy,tx,ty, ...
                    corners(s,1),corners(s,2), ...
                    corners(s2,1),corners(s2,2))
                los = false;
                return;
            end
        end
    end
end

% =========================================================================
function hit = segments_intersect(x1,y1,x2,y2,x3,y3,x4,y4)
%  Returns true if segment (P1,P2) intersects segment (P3,P4)
    d1x = x2-x1; d1y = y2-y1;
    d2x = x4-x3; d2y = y4-y3;
    denom = d1x*d2y - d1y*d2x;
    if abs(denom) < 1e-10
        hit = false; return;
    end
    t = ((x3-x1)*d2y - (y3-y1)*d2x) / denom;
    u = ((x3-x1)*d1y - (y3-y1)*d1x) / denom;
    hit = (t>0 && t<1 && u>0 && u<1);
end
