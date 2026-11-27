% generate_report_figures.m
% Produces 4 figures used in the report:
% 1) Forward kinematics structure
% 2) End-effector trajectory (Jacobian gradient descent IK)
% 3) Obstacle avoidance (Potential fields IK)
% 4) Error vs iteration for both methods
%
% Run: just paste and run. No external dependencies.

clear; close all; clc;

%% Parameters
L = [1.0, 1.0, 1.0];        % link lengths
target = [1.8; 0.0];       % desired end-effector target (x,y)
obs_pos = [0.8; 0.2];      % obstacle center
obs_radius = 0.35;         % obstacle influence radius
max_iters = 300;
tol = 5e-3;

% Algorithm hyperparams
eta = 0.25;            % Jacobian GD step size
alpha_att = 0.3;       % potential field attraction gain
alpha_rep = 0.08;      % repulsion gain
d0 = obs_radius;       % influence radius for repulsion

% initial guess
theta0 = [0.2; 0.2; 0.2];

%% 1) Forward kinematics structure (plot)
pos = forward_kinematics(theta0, L);  % 2x4 positions
figure('Name','FK structure','Color','w','Position',[100 100 600 450]);
plot(pos(1,:), pos(2,:), 'o-', 'LineWidth',2, 'MarkerSize',8, 'Color',[0 0.4470 0.7410]);
hold on;
% mark joints
plot(pos(1,1), pos(2,1), 'ks','MarkerFaceColor','k','MarkerSize',6); % base
for k=2:4
    plot(pos(1,k), pos(2,k), 'ko','MarkerFaceColor',[1 1 1],'MarkerSize',6);
end
% annotate
text(pos(1,1), pos(2,1)-0.08,'Base','HorizontalAlignment','center');
text(pos(1,2), pos(2,2)-0.08,'J1','HorizontalAlignment','center');
text(pos(1,3), pos(2,3)-0.08,'J2','HorizontalAlignment','center');
text(pos(1,4), pos(2,4)+0.03,'EE','HorizontalAlignment','center');

axis equal; grid on;
xlabel('X'); ylabel('Y');
title('Forward kinematics structure of the 3-link arm');
xlim([-0.2 sum(L)+0.2]); ylim([-sum(L)/2 sum(L)/2]);
% save figure
saveas(gcf,'fig_fk_structure.png');

%% 2) Jacobian gradient-descent IK (end-effector trajectory)
thetas = theta0;
EEtraj_J = zeros(max_iters,2);
errJ = zeros(max_iters,1);
for it = 1:max_iters
    P = forward_kinematics(thetas, L);
    xee = P(:,end);
    err = target - xee;
    errJ(it) = norm(err);
    EEtraj_J(it,:) = xee';
    if errJ(it) < tol; EEtraj_J = EEtraj_J(1:it,:); errJ = errJ(1:it); break; end
    J = jacobian_from_positions(P, 3, L);       % 2x3
    dtheta = eta * (J' * err);
    thetas = thetas + dtheta;
end
iterationsJ = size(EEtraj_J,1);

figure('Name','Jacobian IK EE trajectory','Color','w','Position',[120 120 700 450]);
plot(EEtraj_J(:,1), EEtraj_J(:,2), '-b','LineWidth',1.7); hold on;
plot(EEtraj_J(1,1), EEtraj_J(1,2), 'ob','MarkerFaceColor','c','MarkerSize',6);
plot(EEtraj_J(end,1), EEtraj_J(end,2), 'xb','MarkerSize',10,'LineWidth',2);
plot(target(1),target(2),'g*','MarkerSize',10,'LineWidth',1.5);
legend('EE path','start','end','target','Location','best');
xlabel('X'); ylabel('Y'); grid on; axis equal;
title(sprintf('End-effector trajectory (Jacobian GD) — %d iters', iterationsJ));
xlim([-0.2 sum(L)+0.2]); ylim([-sum(L)/2 sum(L)/2]);
saveas(gcf,'fig_ee_traj_jacobian.png');

%% 3) Potential-field IK (obstacle avoidance) — sample snapshots + EE path
thetas = theta0;
EEtraj_P = zeros(max_iters,2);
errP = zeros(max_iters,1);
snapshots = []; snapshot_iters = [];   % save iter numbers for snapshots
for it=1:max_iters
    P = forward_kinematics(thetas, L);
    xee = P(:,end);
    err = target - xee;
    errP(it) = norm(err);
    EEtraj_P(it,:) = xee';
    % Attraction term (EE)
    Jend = jacobian_from_positions(P, 3, L);
    dtheta_att = alpha_att * (Jend' * err);
    % Repulsion: check joint points (J1, J2, EE)
    dtheta_rep = zeros(3,1);
    for jidx = 2:4       % joints indices in pos: 2..4 correspond to joints 1..3
        pj = P(:,jidx);
        v = pj - obs_pos;
        dist = norm(v);
        if dist < d0
            % repulsive magnitude (same form as provided)
            force_mag = (1/dist^2) * ((1/dist) - (1/d0));
            force_vec = (v / dist) * force_mag;
            link_index = jidx - 1;    % map to link index for jacobian function
            Jj = jacobian_from_positions(P, link_index, L);
            dtheta_rep = dtheta_rep + alpha_rep * (Jj' * force_vec);
        end
    end
    thetas = thetas + dtheta_att + dtheta_rep;
    % record snapshots at a few iterations
    if it==2 || it==round(max_iters/4) || it==round(max_iters/2) || (errP(it)<tol && isempty(snapshot_iters))
        snapshots = cat(3, snapshots, forward_kinematics(thetas, L));
        snapshot_iters = [snapshot_iters, it];
    end
    if errP(it) < tol; EEtraj_P = EEtraj_P(1:it,:); errP = errP(1:it); break; end
end
iterationsP = size(EEtraj_P,1);

% Plot snapshots + EE path and obstacle
figure('Name','Potential field avoidance','Color','w','Position',[140 140 900 450]);
subplot(1,2,1);
% draw obstacle
t = linspace(0,2*pi,120);
fill(obs_pos(1)+obs_radius*cos(t), obs_pos(2)+obs_radius*sin(t), [1 0.8 0.8],'EdgeColor','r','LineStyle','--');
hold on;
% plot snapshots
cols = lines(size(snapshots,3));
for s=1:size(snapshots,3)
    pos_s = snapshots(:,:,s);
    plot(pos_s(1,:), pos_s(2,:), '-','Color',cols(s,:),'LineWidth',2);
    plot(pos_s(1,:), pos_s(2,:),'o','Color',cols(s,:),'MarkerFaceColor','w');
end
plot(EEtraj_P(:,1), EEtraj_P(:,2), '-k','LineWidth',1.2);
plot(target(1),target(2),'g*','MarkerSize',10);
legend_entries = arrayfun(@(x) sprintf('snap t=%d',x), snapshot_iters, 'UniformOutput', false);
legend([legend_entries, {'EE path','target'}],'Location','bestoutside');
xlabel('X'); ylabel('Y'); title('Potential-field IK: snapshots + EE path'); axis equal; grid on;
xlim([-0.2 sum(L)+0.2]); ylim([-sum(L)/2 sum(L)/2]);

% right subplot: close-up of joint frames for final snapshot
subplot(1,2,2);
% final configuration (if snapshots empty, take final FK)
if isempty(snapshots), final_pos = forward_kinematics(thetas,L); else final_pos = snapshots(:,:,end); end
plot(final_pos(1,:), final_pos(2,:), '-o','LineWidth',2,'MarkerFaceColor','w');
hold on; fill(obs_pos(1)+obs_radius*cos(t), obs_pos(2)+obs_radius*sin(t), [1 0.8 0.8],'EdgeColor','r','LineStyle','--');
plot(target(1),target(2),'g*','MarkerSize',10);
xlabel('X'); ylabel('Y'); title(sprintf('Final snapshot (iter ~ %d)', snapshot_iters(end)));
axis equal; grid on;
xlim([-0.2 sum(L)+0.2]); ylim([-sum(L)/2 sum(L)/2]);

saveas(gcf,'fig_potential_field_snapshots.png');

%% 4) Error vs iteration for both methods
% ensure err vectors are same length for plotting lines (pad with last value)
maxI = max(length(errJ), length(errP));
errJ_plot = pad_with_last(errJ, maxI);
errP_plot = pad_with_last(errP, maxI);
iters = 1:maxI;

figure('Name','Error vs iteration','Color','w','Position',[160 160 700 450]);
semilogy(iters, errJ_plot, '-b','LineWidth',1.6); hold on;
semilogy(iters, errP_plot, '-r','LineWidth',1.6);
xlabel('Iteration'); ylabel('EE error norm (m)');
legend('Jacobian GD','Potential Field','Location','northeast');
grid on; title('Error vs iteration (log scale)');

saveas(gcf,'fig_error_vs_iteration.png');

fprintf('All figures saved to current folder:\n  fig_fk_structure.png\n  fig_ee_traj_jacobian.png\n  fig_potential_field_snapshots.png\n  fig_error_vs_iteration.png\n');

%% ------------------- Helper functions -------------------

function pos = forward_kinematics(thetas, L)
    % thetas: 3x1 vector. L: 1x3
    pos = zeros(2,4);
    for i=1:3
        angle_accum = sum(thetas(1:i));
        pos(:,i+1) = pos(:,i) + L(i)*[cos(angle_accum); sin(angle_accum)];
    end
end

function J = jacobian_from_positions(pos, active_links, L)
    % pos: 2x(links+1) matrix from forward_kinematics
    % active_links: 1..3 (1: first link, 3: end-effector)
    % returns 2 x 3 Jacobian for the chosen point
    J = zeros(2,3);
    target_idx = active_links + 1;    % index in pos for the chosen point
    target_point = pos(:, target_idx);
    for i = 1:active_links
        joint_pos = pos(:, i);
        r = target_point - joint_pos;
        J(1,i) = -r(2);
        J(2,i) =  r(1);
    end
    % zero columns for joints beyond active_links are already zero
end

function v = pad_with_last(x, N)
    % pad vector x with its last value up to length N
    if isempty(x)
        v = zeros(1,N);
        return;
    end
    Lx = length(x);
    if Lx >= N
        v = x(1:N);
    else
        v = [x(:)' repmat(x(end), 1, N-Lx)];
    end
end
