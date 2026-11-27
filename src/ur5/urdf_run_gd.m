% ur5_gd_fixed.m
% UR5 Gradient-Descent IK (fixed show() usage)
clear; clc; close all;

% --- Load robot (use your correct URDF path if needed) ---
% If you've already imported 'robot' in workspace, skip import and use it.
try
    robot; %#ok<NOPTS>
catch
    % change path to your ur5_robot.urdf if needed
    robot = importrobot('ur_description\urdf\ur5_robot.urdf');
    robot.DataFormat = 'row';
end

robot.DataFormat = 'row';
eeName = 'ee_link'; % adjust if your URDF uses another EE name

% --- Initial configuration ---
q = homeConfiguration(robot);   % numeric row vector
q = q + 0.05*randn(size(q));    % small perturbation

% --- Target in workspace (change as needed) ---
targetPos = [0.6, 0.4, 0.4];   % [x y z] meters

% --- Hyperparameters ---
max_iters = 400;
eta = 0.08;          % small learning rate for stability on 6-DOF
tol = 1e-3;

% --- Preallocate history ---
EE_traj = zeros(max_iters,3);
errHist = nan(max_iters,1);

% --- Prepare figure & initial show (use PreservePlot=false when FastUpdate=true) ---
fig = figure('Name','UR5 GD IK','Color','w','Position',[200 100 900 600]);
ax = axes('Parent',fig);
hold(ax,'on'); grid(ax,'on'); view(ax,[135 25]);
xlabel('X'); ylabel('Y'); zlabel('Z'); title('UR5 Gradient Descent IK');
axis(ax,'equal');

% Initial draw with FastUpdate + PreservePlot=false
h = show(robot, q, 'Parent', ax, 'Frames','off', 'Visuals','on', 'PreservePlot', false, 'FastUpdate', true);
% plot target marker
ht = plot3(ax, targetPos(1), targetPos(2), targetPos(3), 'r*', 'MarkerSize', 12, 'LineWidth', 1.5);

drawnow;

% Get joint limits (if present) to clip q
nq = numel(q);
qmin = -inf(1,nq); qmax = inf(1,nq);
for i=1:nq
    try
        lim = robot.Bodies{i}.Joint.PositionLimits; % may error for fixed joints
        if ~isempty(lim)
            qmin(i) = lim(1);
            qmax(i) = lim(2);
        end
    catch
        % ignore
    end
end

% --- Main loop ---
for k = 1:max_iters
    % forward kinematics
    T = getTransform(robot, q, eeName);
    p = T(1:3,4)';                  % 1x3
    EE_traj(k,:) = p;
    e = targetPos - p;
    err = norm(e);
    errHist(k) = err;
    
    if err < tol
        fprintf('Converged at iter %d, error %.4e\n', k, err);
        errHist = errHist(1:k);
        EE_traj = EE_traj(1:k,:);
        break;
    end
    
    % geometric Jacobian (6xN)
    J6 = geometricJacobian(robot, q, eeName);   % 6x6 (for UR5)
    Jpos = J6(1:3,:);                            % position part (3x6)
    
    % gradient-descent style update using position error only
    dq = (Jpos') * e';   % 6x1
    dq = eta * dq;
    
    % small safeguard: limit max joint step
    maxStep = 0.08; % radians per iter
    dq = max(min(dq, maxStep), -maxStep);
    
    % update q and clip to joint limits
    q = q + dq';
    q = max(min(q, qmax), qmin);
    
    % update visualization using the same handle (FastUpdate)
    show(robot, q, 'Parent', ax, 'PreservePlot', false, 'FastUpdate', true);
    drawnow limitrate;
end

% --- Plot error and EE trajectory ---
figure('Name','UR5 Error'); plot(errHist,'LineWidth',1.6); grid on;
xlabel('Iteration'); ylabel('EE position error (m)'); title('Error vs Iteration');

figure('Name','UR5 EE Trajectory'); plot3(EE_traj(:,1),EE_traj(:,2),EE_traj(:,3),'-','LineWidth',1.6); hold on;
plot3(targetPos(1),targetPos(2),targetPos(3),'r*','MarkerSize',12); grid on; axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z'); title('End-effector trajectory');

