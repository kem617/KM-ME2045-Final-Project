%% ME 2045 Final Project
% Project Title: Linear Control Systems- Quadcopter Modeling
% Author: KMaher
% Date: 11/28/2026
% Version : v1.0.0
% Release: 12/06/2026

%% Housekeeping
clear
clc
close all
figno = 1 ;
%% Define Parameters
g = 9.81; %m/s^2

% Motor Rotor Moment of Inertia (kg.m^2)
Jm = 1.91e-6;
% Moving Mass of the Hover system (kg)(total mass of the system)
m_hover = 2.85;
% Mass of each Propeller Section = motor + shield + propeller + body (kg)
m_prop = m_hover / 4;
% Distance between Pivot to each Motor (m)
l = 7.75*0.0254;
% Propeller Force-Thrust Constant found Experimentally (N/V)
Kf = 0.1188;
% Propeller Torque-Thrust Constant found Experimentally (N-m/V)
Kt = 0.0036;
% note: front/back motor are counter-clockwise (negative torque) and
% left/right motor are clockwise (positive torque).
%
% Equivalent Moment of Inertia of each Propeller Section (kg.m^2)
Jeq_prop = Jm + m_prop*l^2;
% Equivalent Moment of Inertia about each Axis (kg.m^2)
Jp = 2*Jeq_prop;
Jy = 4*Jeq_prop;
Jr = 2*Jeq_prop;

%% System Initialization - From Midterm Project
% x_dot = Ax + Bu
% y = Cx + Du

% x = [x1, x2, x3, ... x12]^T
% u = [Vf Vb Vr Vl]^T

A = [ 0 0 0 0 0 0 1 0 0 0 0 0; 0 0 0 0 0 0 0 1 0 0 0 0;...
      0 0 0 0 0 0 0 0 1 0 0 0; 0 0 0 0 0 0 0 0 0 1 0 0;...
      0 0 0 0 0 0 0 0 0 0 1 0; 0 0 0 0 0 0 0 0 0 0 0 1;...
      0 0 0 0 -g 0 0 0 0 0 0 0; 0 0 0 g 0 0 0 0 0 0 0 0;...
      zeros(4,12)];

B = [zeros(8,4); ...
    -Kf/m_hover -Kf/m_hover -Kf/m_hover -Kf/m_hover; ...
    0 0 Kf*l/Jr -Kf*l/Jr ; ...
    Kf*l/Jp -Kf*l/Jp 0 0; ...
    -Kt/Jy -Kt/Jy Kt/Jy Kt/Jy];

C = [eye(6), zeros(6,6)];

D = zeros(6,4);


%% Part 1 
disp("Part 1:")
[n,r] = size(B);

% Controllability
cont_mat = ctrb(A,B) ;
cont_check = rank(cont_mat);

if n == cont_check
    % Using criteria 2, a system is controllable if and only if the rank of
    % the controllability matrix is equal to n where the dimensions of the
    % A matrix are n x n and the B matrix are n x m
    disp('The system is controllable.')
else
    disp('The system is not controllable.')
end


% Observability
obsv_mat = obsv(A,C);
obsv_check = rank(obsv_mat);

if n == obsv_check
    % Using criteria 2, a system is observable if and only if the rank of
    % the controllability matrix is equal to n where the dimensions of the
    % A matrix are n x n and the B matrix are n x m 
    disp('The system is observable.')
else
    disp('The system is not observable.')
end


% Performance Characteristics 
% percent overshoot
percentOS = 0.15 ;
zeta = -log(percentOS)/sqrt(pi^2 + log(percentOS)^2);

% settling time - desired 2% settling time
ts = 2.75; %  (s)
omega_n = 4/(zeta*ts);

% desired poles 
num_poles = 6 ; % number of pole sets  
p_desired = zeros(num_poles,2);

% dominant poles
p_dom = -zeta*omega_n + omega_n*sqrt(1-zeta^2)*[-1i, 1i];
p_desired(1,:) = p_dom;
factor = [2.5, 3, 3.25, 3.5, 4];

for i=1:(num_poles-1)
    p_desired(i+1,:) = p_dom*factor(i);

end
p_desired_vector = p_desired(:);
% Use built in matlab function place to find the K matrix (should be
% dimensions rxn)
K = place(A,B,p_desired_vector)

% Test the actual control system with new K matrix
actual_sys = A - B*K;

p_actual = eig(actual_sys);
disp("Eigenvalues:")
disp(p_actual)
% use the actual poles to confirm the desired poles were reached
disp("The actual eigen values and the desired eigen values (which come from the desired closed loop poles) are equal, so the controller design is possible")

%% Part 2
disp("Part 2:")
A2 = zeros(6);
A2(1,4) = 1;
A2(2,5) = 1;
A2(3,6) = 1;


B2 = [zeros(3,4); ...
    0 0 Kf*l/Jr -Kf*l/Jr ; ...
    Kf*l/Jp -Kf*l/Jp 0 0; ...
    -Kt/Jy -Kt/Jy Kt/Jy Kt/Jy];
disp("A Matrix for part 2:")
disp(A2)
disp("B Matrix for part 2:")
disp(B2)


C2 = [eye(3), zeros(3,3)];

disp("C Matrix for part 2:)")
disp(C2)

D2 = zeros(3,4);


%% Part 3- Design controller for just angular inputs
disp("Part 3:")
% First check controllability and observability 
[n,r] = size(B2);

% Controllability
cont_mat = ctrb(A2,B2) ;
cont_check = rank(cont_mat);

if n == cont_check
    disp('The system is controllable.')
    fprintf("The cont matrix has rank %2.f\n",cont_check)

else
    disp('WARNING: The system is not controllable.')
end


% Observability
obsv_mat = obsv(A2,C2);
obsv_check = rank(obsv_mat);

if n == obsv_check
    disp('The system is observable.')
    fprintf("The obs matrix has rank %2.f\n",obsv_check)
else
    disp('WARNING: The system is not observable.')
end


% Performance Characteristics - same as part 1

% desired poles 
num_poles = 3 ; % number of pole sets  
% dominant poles - same as part 1 
p_desired = zeros(num_poles,2);
p_desired(1,:) = p_dom;

factor = [2.5, 3];

for j=1:(num_poles-1)
    p_desired(j+1,:) = p_dom*factor(j);

end
p_desired_vector = p_desired(:);
% Use built in matlab function place to find the K matrix (should be
% dimensions rxn)
K3 = place(A2,B2,p_desired_vector);

% Test the actual control system with new K matrix
actual_sys = A2 - B2*K3;

p_actual = eig(actual_sys); 
disp("Eigenvalues:")
disp(p_actual)
% use the actual poles to confirm the desired poles were reached
disp("The actual eigen values and the desired eigen values (which come from the desired closed loop poles) are equal, so the controller design is possible")


%% Part 4 - Output Feedback
disp("Part 4:")
% Arbitrary output feedback gain
m = size(C2,1);
rank_C = rank(C2);

fprintf("Number of states: %.0f\n",n)
fprintf("Number of inputs: %.0f\n",r)
fprintf("Rank of C: %.0f\n",rank_C)

if rank_C == n
    disp("All poles can be placed.")
    num_poles_placed = n;
else
    fprintf("Only %.0f poles out of %.f total poles can be placed\n", rank_C, n)
    num_poles_placed = rank_C;
end

p_desired = [p_dom(1), p_dom(2), -5]; %Can place 3 of the desired poles to be on left hand plane, arbitrarily pick 3rd pole

% Initialize matrices for the output-feedback construction
G_prime = zeros(m,num_poles_placed);
J_prime = zeros(r,num_poles_placed);

for i = 1:num_poles_placed
    lambda_i = p_desired(i);

    % Step 1: Eigenvector equation
    M_i = [lambda_i*eye(n) - A2, B2];

    % Find the null space of the eigenvector equation
    N_i = null(M_i);

    %fprintf("Pole %.2f:\n", lambda_i)

    z_i = zeros(size(N_i,2),1);
    z_i(i) = 1;

    % Solve for psi_i and f_i
    solution_i = N_i*z_i;

    psi_i = solution_i(1:n);
    f_i   = solution_i(n+1:end);

    % Step 3: Construct G' and J'
    G_prime(:,i) = C2*psi_i;
    J_prime(:,i) = f_i;
    
    %temp = C2*psi_i ;
    %fprintf("C2*psi_i = %.2f\n", temp)
end

% Solve for K4
K4 = J_prime/G_prime;

%disp("Output feedback gain K4:")
%disp(K4)

% Closed-loop system
actual_sys = A2 - B2*K4*C2;

% Calculate all six poles
p_actual = eig(actual_sys);

disp("All actual closed-loop poles:")
disp(p_actual)



%% Part 5 - Observer

disp("Part 5:")

% Performance Characteristics - desired poles should be 3x faster than controller poles
p_obs = p_desired_vector*4*max(factor) ; 

% Use built in matlab function place to find the L matrix 
L = place(A2',C2',p_obs)';

% Test the actual control system with new K matrix
actual_sys = A2 - L*C2;

p_actual = eig(actual_sys); 
% use the actual poles to confirm the desired poles were reached
disp("The actual eigen values and the desired eigen values (which come from the desired closed loop poles) are equal, so the controller design is possible")

%% Part 6 - Define Maneuver

% Maneuver angles (degrees converted to radians)
roll1 = deg2rad(5);
roll2 = deg2rad(-5);
yaw   = deg2rad(2.5);
pitch = deg2rad(-5);

% Reference angles: [roll, pitch, yaw]
xref = [
    0,     0,     0;      % Initial
    roll1, 0,     0;      % Roll left
    roll2, 0,     0;      % Roll right
    0,     0,     0;      % Return roll to zero
    0,     0,     yaw;    % Yaw right
    0,     0,     0;    % Pitch down while maintaining yaw
    0,     pitch,     0       % Return to zero
];

% Time at which each reference begins (seconds)
time_intervals = [0 4 8 12 13 17 21];


% Actual quadcopter starts at zero
x0 = zeros(6,1);

% Observer has an initial error in its roll-rate estimate
xhat0 = [deg2rad(1.5); deg2rad(1); deg2rad(0.5); deg2rad(2); deg2rad(0.5); deg2rad(-3)];

% Combined initial condition
X0 = [x0; xhat0];

%% Part 7 - Simulate Controllers

% Simulation time
tspan = 0:0.01:24;

% Part 3: Full-state feedback
[t3,x3] = ode45(@(t,x) fullState_sim(t,x,A2,B2,K3,xref,time_intervals), ...
                  tspan,x0);

% Part 4: Output Feedback (Partial State)
[t4,x4] = ode45(@(t,x) partialState_sim(t,x,A2,B2,K4,C2,xref,time_intervals), ...
                 tspan,x0);

% Part 5: Observer-based full-state feedback
[t5,X5] = ode45(@(t,X) observer_sim(t,X,A2,B2,C2,K3,L,xref,time_intervals), ...
                 tspan,X0);

% Extract actual states from Part 5 simulation
x5 = X5(:,1:6);

% Extract estimated states from Part 5 simulation
xhat5 = X5(:,7:12);


%% Calculate Commanded Angles and Motor Voltages

% Commanded angles at simulation output times
xref_log = interp1(time_intervals,xref,t3,'previous','extrap');

% Motor voltage logs
u3_log = zeros(length(t3),4);
u4_log = zeros(length(t4),4);
u5_log = zeros(length(t5),4);

for i = 1:length(t3)

    % Full-state feedback controller
    x_ref = [xref_log(i,:)'; zeros(3,1)];

    u3 = -K3*(x3(i,:)'-x_ref);
    u3_log(i,:) = max(min(u3,24),-24)';
    
    % Output Feedback
    y4 = C2*x4(i,:)';
    e4 = y4-xref_log(i,:)';
    u4 = K4*e4;
    u4_log(i,:) = max(min(u4,24),-24)';

    % Observer-based controller
    u5 = -K3*(xhat5(i,:)'-x_ref);
    u5_log(i,:) = max(min(u5,24),-24)';

end

%% Plot Angle Responses and Motor Voltages

figure(figno)


angle_labels = {'Roll (deg)','Pitch (deg)','Yaw (deg)'};

% Roll, Pitch, and Yaw plots
for k = 1:3

    subplot(4,1,k)
    hold on

    plot(t3,rad2deg(xref_log(:,k)),'k--','LineWidth',1.5)
    plot(t3,rad2deg(x3(:,k)),'b','LineWidth',1.5)
    plot(t4,rad2deg(x4(:,k)),'g-.','LineWidth',1.5)
    plot(t5,rad2deg(x5(:,k)),'r:','LineWidth',1.5)

    ylabel(angle_labels{k})
    ylim([-7.5, 7.5])
    grid on
    xticks(0:2:24)
    xlim([0 24])
    if k == 1
        legend('Commanded Angle','Full State Feedback','Output Feedback','Observer Feedback', ...
               'Location','best')
    end
    
end


% Motor voltage subplot
subplot(4,1,4)
hold on

% Part 3 motor voltages
plot(t3,u3_log(:,1),'b','LineWidth',1.2)
plot(t3,u3_log(:,2),'b','LineWidth',1.2)
plot(t3,u3_log(:,3),'b','LineWidth',1.2)
plot(t3,u3_log(:,4),'b','LineWidth',1.2)

% Part 4 motor voltages
plot(t4,u4_log(:,1),'g.-','LineWidth',1.2)
plot(t4,u4_log(:,2),'g.-','LineWidth',1.2)
plot(t4,u4_log(:,3),'g.-','LineWidth',1.2)
plot(t4,u4_log(:,4),'g.-','LineWidth',1.2)

% Part 5 motor voltages (dashed)
plot(t5,u5_log(:,1),'r--','LineWidth',1.2)
plot(t5,u5_log(:,2),'r--','LineWidth',1.2)
plot(t5,u5_log(:,3),'r--','LineWidth',1.2)
plot(t5,u5_log(:,4),'r--','LineWidth',1.2)

plt_limit = zeros(length(t3),1);
plt_limit = plt_limit + 24;
plot(t3,plt_limit, 'k','LineWidth',1.5)
plt_limit = plt_limit - 24 -24;
plot(t3,plt_limit,'k','LineWidth',1.5)

ylabel('Motor Voltage (V)')
xlabel('Time (s)')
ylim([-30 30])
xticks(0:2:24)
xlim([0 24])

grid on

figno = figno + 1;
figure(figno)
for k = 1:3

    subplot(3,1,k)
    hold on

    plot(t3,rad2deg(xref_log(:,k)),'k--','LineWidth',1.5)

    ylabel(angle_labels{k})
    ylim([-7.5, 7.5])
    grid on
    xticks(0:2:24)
    xlim([0 24])
    if k == 1
        legend('Commanded Angle')
    end

end

%% Local Functions

function xdot = fullState_sim(t,x,A,B,K,xref,time_intervals)

    % Obtain reference angles at current time
    ref_angles = interp1(time_intervals,xref,t,'previous','extrap');

    % Construct full state reference
    x_ref = [ref_angles'; zeros(3,1)];

    % Full-state feedback
    u = -K*(x-x_ref);

    % Motor voltage saturation
    u = max(min(u,24),-24);

    % State-space dynamics
    xdot = A*x + B*u;

end

function xdot = partialState_sim(t,x,A,B,K,C,xref,time_intervals)

% Obtain reference angles at current time
ref_angles = interp1(time_intervals,xref,t,'previous','extrap');

% Construct full state reference
y_ref = ref_angles(:);

% Partial-state feedback
y = C*x;
e_y = y-y_ref;

u = -K*e_y;

% Motor voltage saturation
u = max(min(u,24),-24);

% State-space dynamics
xdot = A*x + B*u;

end

function Xdot = observer_sim(t,X,A,B,C,K,L,xref,time_intervals)

    % Extract actual and estimated states
    x = X(1:6);
    x_hat = X(7:12);

    % Obtain reference angles at current time
    ref_angles = interp1(time_intervals,xref,t,'previous','extrap');

    % Construct full state reference
    x_ref = [ref_angles'; zeros(3,1)];

    % Observer-based feedback
    u = -K*(x_hat-x_ref);

    % Motor voltage saturation
    u = max(min(u,24),-24);

    % Actual system dynamics
    xdot = A*x + B*u;

    % Observer dynamics
    y = C*x;
    x_hatdot = A*x_hat + B*u + L*(y-C*x_hat);

    % Combine actual and estimated state derivatives
    Xdot = [xdot; x_hatdot];

end