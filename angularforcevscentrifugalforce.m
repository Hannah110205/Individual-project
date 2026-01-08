% How does radial amplitude increase over time?


% DEFINE PARAMETERS ========================================
g = 9.81; % acceleration due to gravity (m/s^2)
L = 67;    % length (m)
m = 28;    % mass (kg)
omg = 2*pi/60; % angular frequency of Earth's rotation (if Earth completed a full rotation once a minute)
sig = pi; % sigma = co-latitude = south pole

% Initial conditions
R0 = [1; 0; 0; 0]; % Initial position and velocity
tspan = [1 60]; % Simulation run over 60 seconds (one revolution of Earth)


% Solve the coupled equations using ODE solver==================
opts = odeset('RelTol', 1e-12,'AbsTol',1e-12);
[t, R] = ode45(@(t, R) foucault(R, t, omg, sig, L, g), tspan, R0, opts);

% Extract the results for x and y
x = R(:, 1);
y = R(:, 2);
% Calculate the velocities in the x and y directions
xdot = R(:, 3);
ydot = R(:, 4);

r = sqrt(x.^2 + y.^2); % radial distance from center
% Angular momentum
L_theta = m * r.^2 * omg;

v_T = omg*cos(sig)*r; % Tangential velocity
% Adding a centrifugal force term (for pendulum, not Earth)
a_cent_x = (v_T.^2 ./ r) .* (x ./ r);
a_cent_y = (v_T.^2 ./ r) .* (y ./ r);
a_tot = sqrt(a_cent_x.^2 + a_cent_y.^2);
F_cent = m*a_tot;
torque = L_theta./t;
F_torque = torque./r;


figure;
%plot(t, L_theta)
%hold on;
plot(t, m*a_cent_x, 'LineWidth', 1.5)
hold on;
plot(t, m*a_cent_y,'LineWidth', 1.5)
hold on;
plot(t, m*a_tot, 'LineWidth', 1.5)
hold on;
xlabel('Time (s)');
ylabel('Centrifugal Force (N)');
title('Centrifugal Force over Time');
legend('x-component', 'y-component', 'total');
grid on;

figure; 
plot(t, F_cent, 'LineWidth', 1.5)
hold on;
plot(t, F_torque, 'LineWidth', 1.5)
hold on;
xlabel('Time (s)');
ylabel('Force (N)');
title('Centrifugal Force and Torque Force over Time'); % Coriolis force?
legend('Centrifugal Force', 'Torque Force');
grid on;

% Defining the function ==========================================
function dRdt = foucault(R, t, omg, sig, L, g)
% R = [x; y; xdot; ydot];
x = R(1);
y = R(2);
xdot = R(3);
ydot = R(4);
% Small amplitude
xdotdot = 2*omg*cos(sig)*ydot - (x/L)*g;
% Centrifugal force neglected : (omg)^2*R_E*cos(sig)*sin(sig);
ydotdot = -2*omg*cos(sig)*xdot - (y/L)*g;

dRdt = [xdot; ydot; xdotdot; ydotdot];
end
