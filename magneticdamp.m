% DEFINE PARAMETERS ========================================
g = 9.81; % acceleration due to gravity (m/s^2)
L = 67;    % length (m)
m = 28;    % mass (kg)
T = 2*pi*sqrt(L/g);
omg = 2*pi/86400; % angular frequency of Earth's rotation 
sig = 0; % sigma = co-latitude = north pole
gam = 0.01; % damping coefficient

% Initial conditions
x0 = 0.1; 
y0 = 0;
xdot0 = omg * y0;     % = 0
ydot0 = -omg * x0;    % small negative velocity
R0 = [x0; y0; xdot0; ydot0];
tspan = [0 450]; % Simulation run time



% Solve the coupled equations using ODE solver==================
opts = odeset('RelTol', 1e-12,'AbsTol',1e-12);
[t, R] = ode45(@(t, R) foucault(R, t, omg, sig, gam, L, g), tspan, R0, opts);

% Extract the results for x and y
x = R(:, 1);
y = R(:, 2);

% Extract velocities for x and y directions
xdot = R(:, 3);
ydot = R(:, 4);

r = sqrt(x.^2 + y.^2);
%v = sqrt(xdot.^2 + ydot.^2);

% Plot the results =====================================
figure;
plot(t, r, '-', 'LineWidth', 1.5);
hold on;


xlabel('$t$/seconds', 'Interpreter','latex');
ylabel('$r(t)$/metres', 'Interpreter','latex');
title('Figure 5: Damped motion', 'Interpreter','latex');
set(gca,'TickLabelInterpreter','latex','FontSize',17);
grid on;
xlim([0 450])


% Defining the function ==========================================
function dRdt = foucault(R, t, omg, sig, gam, L, g)
% R = [x; y; xdot; ydot];
x = R(1);
y = R(2);
xdot = R(3);
ydot = R(4); 

% Small amplitude
xdotdot = 2*omg*ydot - (x/L)*g - gam*xdot;
% Centrifugal force neglected : (omg)^2*R_E*cos(sig)*sin(sig);
ydotdot = -2*omg*xdot - (y/L)*g - gam*ydot;

dRdt = [xdot; ydot; xdotdot; ydotdot];
end

