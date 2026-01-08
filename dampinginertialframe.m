% DEFINE PARAMETERS ========================================
g = 9.81; % acceleration due to gravity (m/s^2)
L = 67;    % length (m)
m = 28;    % mass (kg)
T = 2*pi*sqrt(L/g);
gam = 0.001;
omg = 2*pi/300; % angular frequency
sig = 0; % sigma = co-latitude = north pole

% Initial conditions
x0 = 0.1; 
y0 = 0;
xdot0 = omg * y0;     % = 0
ydot0 = 0;    % small negative velocity
R0 = [x0; y0; xdot0; ydot0];
tspan = [0 1000]; % Simulation run over 60 seconds (1 revolution of Earth)



% Solve the coupled equations using ODE solver==================
opts = odeset('RelTol', 1e-12,'AbsTol',1e-12);
[t, R] = ode45(@(t, R) foucault(R, t, omg, sig, gam, L, g), tspan, R0, opts);

% Extract the results for x and y
x = R(:, 1);
y = R(:, 2);

% Extract velocities for x and y directions
xdot = R(:, 3);
ydot = R(:, 4);


% Defining radial and tangential velocity vectors =================
r = sqrt(x.^2 + y.^2);
v_R = (x.*xdot + y.*ydot)./r;
v_T = (x.*ydot - y.*xdot)./r;

% Radial unit vectors 
eR_x = x ./ r;
eR_y = y ./ r;

% Tangential unit vectors 
eT_x = -y ./ r;
eT_y = x ./ r;

% radial arrow in x-y components
vR_vec_x = v_R .* eR_x;
vR_vec_y = v_R .* eR_y;

% tangential arrow in x-y components
vT_vec_x = v_T .* eT_x;
vT_vec_y = v_T .* eT_y;

% Plot the results =====================================
figure;
% Plot an envelope function
h = 0; % x-coordinate of center
k = 0; % y-coordinate of center
r = 0.1; % radius
p = linspace(0, 2*pi, 100); % parameter p

X = h + r * cos(p);
Y = k + r * sin(p);

figure;
plot(X, Y, '-', 'Color', 'k', 'Linewidth', 1.5); % plot the circle
hold on;
patch(X, Y, 'k', 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none');
hold on;
plot(x, y, 'LineWidth', 1.5, 'Color', 'k')
hold on;


xlabel('$x(t)$', 'Interpreter','latex');
ylabel('$y(t)$', 'Interpreter','latex');
title('Foucault Pendulum Motion', 'Interpreter','latex');
%set(gca,'TickLabelInterpreter','latex','FontSize',10);
grid on;

% Defining the function ==========================================
function dRdt = foucault(R, t, omg, sig, gam, L, g)
% R = [x; y; xdot; ydot];
x = R(1);
y = R(2);
xdot = R(3);
ydot = R(4); 

% Small amplitude
xdotdot = - (x/L)*g - gam*xdot + gam*omg*y;
% Centrifugal force neglected : (omg)^2*R_E*cos(sig)*sin(sig);
ydotdot = - (y/L)*g - gam*ydot - gam*omg*x;

dRdt = [xdot; ydot; xdotdot; ydotdot];
end


