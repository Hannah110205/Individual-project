% DEFINE PARAMETERS ========================================
g = 9.81; % acceleration due to gravity (m/s^2)
L = 67;    % length (m)
m = 28;    % mass (kg)
omg = 2*pi/60; % angular frequency of Earth's rotation (if Earth completed a full rotation once a minute)
sig = 0; % sigma = co-latitude = north pole

% Initial conditions
x0 = 0.1; 
y0 = 0;
xdot0 = omg * y0;     % = 0
ydot0 = -omg * x0;    % small negative velocity
R0 = [x0; y0; xdot0; ydot0];
tspan = [0 60]; % Simulation run over 60 seconds (1 revolution of Earth)

% Solve the coupled equations using ODE solver==================
opts = odeset('RelTol', 1e-12,'AbsTol',1e-12);
[t, R] = ode45(@(t, R) foucault(R, t, omg, sig, L, g), tspan, R0, opts);

% Extract the results for x and y
x = R(:, 1);
y = R(:, 2);
% Calculate the velocities in the x and y directions
xdot = R(:, 3);
ydot = R(:, 4);


% Defining radial and tangential velocity vectors =================
r = sqrt(x.^2 + y.^2); % radial distance from center
T_P = 2*pi*sqrt(L/g); % time period of pendulum oscillation
A = sqrt(R0(1).^2 + R0(2).^2); % Initial amplitude (in horizontal plane)

v_R = (x.*xdot + y.*ydot)./r;
v_T = (x.*ydot - y.*xdot)./r;

% Calculate the total energy of the system
linearKE = 0.5 * m * (2*pi/T_P).^2 * (A.^2 - r.^2);
rotKE = 0.5 * m * v_T.^2;
potentialEnergy = 0.5 * m * g / L * r.^2;
linear_and_potential = linearKE + potentialEnergy;
totalEnergy = linearKE + rotKE + potentialEnergy;


figure;
plot(t, linearKE, 'Color', 'b', 'LineWidth', 1.5);
hold on;
plot(t, rotKE, 'Color', 'm', 'LineWidth', 1.5);
hold on;
plot(t, potentialEnergy, 'Color', 'g', 'LineWidth', 1.5);
hold on;
plot(t, linear_and_potential, 'Color', 'y', 'LineWidth', 1.5);
plot(t, totalEnergy, 'Color', 'c', 'LineWidth', 1.5);
hold on;
xlabel('Time (s)', 'Interpreter', 'latex', 'Color','k', 'FontSize',16);
ylabel('Energy (J)', 'Interpreter', 'latex', 'Color','k', 'FontSize',16);
title('Figure 3: Evolution of Energies','Interpreter', 'latex', 'Color','k', 'FontSize',16);
legend('Linear Kinetic Energy', 'Rotational Kinetic Energy', 'Potential Energy', 'Linear and Potential', 'Total Energy', 'Interpreter', 'latex', 'FontSize',12);
set(gca,'TickLabelInterpreter','latex','FontSize',16);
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

