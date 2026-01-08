% DEFINE PARAMETERS ========================================
g = 9.81; % acceleration due to gravity (m/s^2)
L = 67;    % length (m)
m = 28;    % mass (kg)
T = 2*pi*sqrt(L/g);
omg = 2*pi/60; % angular frequency of Earth's rotation (if Earth completed a full rotation once a minute)
sig = 0; % sigma = co-latitude = north pole

% Initial conditions
x0 = 0.1; 
y0 = 0;
xdot0 = omg * y0;     % = 0
ydot0 = -omg * x0;    % small negative velocity
R10 = [x0; y0; xdot0; ydot0];   % initial conditions for foucault function
R20 = [x0; y0; xdot0; ydot0];   % initial conditions for NOT foucault function (driven precession)
tspan = [0 60]; % Simulation run over 60 seconds (1 revolution of Earth)


% For FOUCAULT PENDULUM
% Solve the coupled equations using non stiff ODE solver==================
opts = odeset('RelTol', 1e-12,'AbsTol',1e-12);
[t1, R1] = ode15s(@(t, R1) foucault(R1, t, omg, sig, L, g), tspan, R10, opts);

% Extract the results for x and y
x1 = R1(:, 1);
y1 = R1(:, 2);

% For DRIVEN PRECESSION
% Solve the coupled equations==============================================
[t2, R2] = ode15s(@(t, R2) NOTfoucault(R2, t, omg, sig, L, g), tspan, R20, opts);

% Extract the results for x and y from the NOT foucault function
x2 = R2(:, 1);
y2 = R2(:, 2);

r1 = sqrt (x1.^2 + y1.^2);
r2 = sqrt (x2.^2 + y2.^2);

t1 = t1(:);
r1 = r1(:);

% Plot the results =====================================
figure;
plot(x1, y1, '-', 'LineWidth', 1.5);
hold on;
plot(x2, y2, '-', 'LineWidth', 1.5);
hold on;


ylabel('$y(t)$', 'Interpreter','latex');
xlabel('$x(t)$', 'Interpreter','latex');
title('Figure 4: error in models', 'Interpreter','latex');
legend('Foucault precession', 'Driven precession', 'Interpreter','latex');
set(gca,'TickLabelInterpreter','latex','FontSize',18);
grid on;


% Defining the foucault function ==========================================
function dR1dt = foucault(R, t, omg, sig, L, g)
% R = [x; y; xdot; ydot];
x = R(1);
y = R(2);
xdot = R(3);
ydot = R(4); 

% Small amplitude
xdotdot = 2*omg*ydot - (x/L)*g;
% Centrifugal force neglected : (omg)^2*R_E*cos(sig)*sin(sig);
ydotdot = -2*omg*xdot - (y/L)*g;

dR1dt = [xdot; ydot; xdotdot; ydotdot];
end

% Defining the driven function ==========================================
function dR2dt = NOTfoucault(R, t, omg, sig, L, g)
% R = [x; y; xdot; ydot];
x = R(1);
y = R(2);
xdot = R(3);
ydot = R(4); 

r = sqrt(x.^2 + y.^2);

% Small amplitude
xdotdot = 2*omg*ydot - (x/L)*g - omg^2*x;
% Centrifugal force neglected : (omg)^2*R_E*cos(sig)*sin(sig);
ydotdot = -2*omg*xdot - (y/L)*g - omg^2*y;

dR2dt = [xdot; ydot; xdotdot; ydotdot];
end

