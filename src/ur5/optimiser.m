%% quick_run_no_obstacle.m
% Run trajectory optimisation with obstacle temporarily disabled so fmincon finds a demo solution.
% Requires: 'robot' in workspace (importrobot done) and a reachable goal 'qf' (from IK).

clearvars -except robot qf; clc;

if ~exist('robot','var')
    error('robot not found. Import URDF first.');
end
if ~exist('qf','var')
    error('qf (goal joint vector) not found. Run IK to produce qf or set it manually.');
end

robot.DataFormat = 'row';
eeName = 'ee_link';

% ---------- user / algorithm params ----------
nq = numel(homeConfiguration(robot));   % should be 6 for UR5
T = 1.5;           % shorter horizon for quick run (s)
N = 15;            % nodes (coarse, faster). Increase later for smoothness.
dt = T/(N-1);

% endpoints
q0 = homeConfiguration(robot);  % numeric row
% qf comes from IK (numeric row vector)

% initial guess: linear interpolation
Qinit = zeros(N, nq);
for ii = 1:nq
    Qinit(:,ii) = linspace(q0(ii), qf(ii), N)';
end
x0 = Qinit'; x0 = x0(:);

% bounds: read from robot if available else defaults
qmin = -pi*ones(1,nq); qmax = pi*ones(1,nq);
for ii = 1:nq
    try
        lim = robot.Bodies{ii}.Joint.PositionLimits;
        if ~isempty(lim)
            qmin(ii) = lim(1);
            qmax(ii) = lim(2);
        end
    catch
    end
end
lb = repmat(qmin,1,N);
ub = repmat(qmax,1,N);

% ---------- Temporarily disable obstacle by setting radius=0 ----------
obs_center = [0.48, 0.03, 0.25];   % keep definition, but disable below
obs_radius = 0.0;                   % <-- DISABLED (set to 0)
safety = 0.0;                       % <-- DISABLED (set to 0)

% fmincon options (relaxed tolerances for speed)
opts = optimoptions('fmincon','Display','iter','Algorithm','sqp',...
    'MaxIterations',500,'MaxFunctionEvaluations',1e5, ...
    'ConstraintTolerance',1e-6, 'OptimalityTolerance',1e-6);

% build optimisation problem
problem.objective = @(x) cost_accel(x,nq,N,dt);
problem.x0 = x0;
problem.lb = lb;
problem.ub = ub;
% Use same nonlin constraint function but with obs_radius=0 will remove collision checks
problem.nonlcon = @(x) nonlin_constraints(x, robot, nq, N, obs_center, obs_radius, safety, q0, qf);
problem.options = opts;
problem.solver = 'fmincon';

% run fmincon
fprintf('Running fmincon with obstacle DISABLED (obs_radius=0). This should converge quickly.\n');
tic;
[xopt,fval,exitflag,output] = fmincon(problem);
t_elapsed = toc;
fprintf('Done. exitflag=%d  fval=%.6e  time=%.2fs\n', exitflag, fval, t_elapsed);

% unpack & plot results
Qopt = reshape(xopt, nq, N)';   % N x nq
time = linspace(0,T,N);

figure('Name','Optimised joint trajectories (no obstacle)');
plot(time, Qopt, 'LineWidth',1.2);
xlabel('Time (s)'); ylabel('Joint angle (rad)');
legend(arrayfun(@(i) sprintf('q%d',i), 1:nq, 'UniformOutput', false));
grid on;

% animate the robot
fig = figure('Name','UR5 animation (no obstacle)','Color','w');
ax = axes('Parent',fig);
for k=1:N
    show(robot, Qopt(k,:), 'Parent', ax, 'PreservePlot', false, 'Frames','off','Visuals','on');
    view(135,20); axis equal; drawnow;
    pause(0.05);
end

% Save animation as mp4 (optional)
saveVideo = true;
if saveVideo
    v = VideoWriter('ur5_no_obstacle_traj.mp4','MPEG-4');
    v.FrameRate = 20;
    open(v);
    for k=1:N
        show(robot, Qopt(k,:), 'Parent', ax, 'PreservePlot', false, 'Frames','off','Visuals','on');
        drawnow;
        frame = getframe(fig);
        writeVideo(v, frame);
    end
    close(v);
    fprintf('Saved animation to ur5_no_obstacle_traj.mp4\n');
end

% -------------- helper functions --------------
function J = cost_accel(x,nq,N,dt)
    Q = reshape(x,nq,N)'; accel = zeros(N,nq);
    for kk = 2:N-1
        accel(kk,:) = (Q(kk+1,:) - 2*Q(kk,:) + Q(kk-1,:))/dt^2;
    end
    J = sum(sum(accel(2:N-1,:).^2));
end

function [c, ceq] = nonlin_constraints(x, robot, nq, N, obs_center, obs_radius, safety, q0, qf)
    Q = reshape(x, nq, N)';        % N x nq
    % equality constraints (endpoints)
    ceq = [Q(1,:) - q0; Q(end,:) - qf];
    ceq = ceq(:);
    % inequality: if obs_radius>0 this enforces EE outside sphere; if zero, c=zeros
    c = zeros(N,1);
    if obs_radius > 0
        eeNm = robot.BodyNames{end};
        for kk = 1:N
            qk = Q(kk,:);
            T = getTransform(robot, qk, eeNm);
            pos = T(1:3,4)';
            c(kk) = (obs_radius + safety) - norm(pos - obs_center);
        end
    else
        c = zeros(0,1);  % no inequalities
    end
end
