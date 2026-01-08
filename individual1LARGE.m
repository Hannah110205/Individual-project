% DEFINE PARAMETERS ========================================
g = 0.81; % acceleration due to gravity (m/s^2)
L = 1000;    % length (m)
m = 28;    % mass (kg)
T = 2*pi*sqrt(L/g);
omg = 2*pi/(3600*24); % angular frequency of Earth's rotation 
sig = pi; % sigma = co-latitude = south pole

% Initial conditions
R0 = [1; 0; 0; 0; 0; 0]; % Initial position and velocity
tspan = [0 84600]; % Simulation run time



% Solve the coupled equations using ODE solver==================
opts = odeset('RelTol', 1e-12,'AbsTol',1e-12);
[t, R] = ode45(@(t, R) foucault(R, t, omg, sig, L, g), tspan, R0, opts);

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
plot(x, y, '-', 'LineWidth', 1.5);
hold on;

% Plot an envelope function
h = 0; % x-coordinate of center
k = 0; % y-coordinate of center
r = 1; % radius
p = linspace(0, 2*pi, 100); % parameter p

X = h + r * cos(p);
Y = k + r * sin(p);

plot(X, Y, '--', 'Linewidth', 1.5); % plot the circle
hold on;

plot(x(1), y(1), 'o','LineWidth', 3.5); % plot start point
hold on;

plot(x(end), y(end), 'o','LineWidth', 3.5); % plot end point
hold on;

% Plot the velocity vectors
k = 2; % index for the point
scaleFactor = 3; 
RadV = quiver(x(k), y(k), scaleFactor*vR_vec_x(k), scaleFactor*vR_vec_y(k), 0, 'k', 'LineWidth', 2);
TanV = quiver(x(k), y(k), scaleFactor*vT_vec_x(k), scaleFactor*vT_vec_y(k), 0, 'k', 'LineWidth', 2);
RadV.MaxHeadSize = 0.75; % larger arrowhead
TanV.MaxHeadSize = 1;

quiver(x(k), y(k), scaleFactor*vR_vec_x(k), scaleFactor*vR_vec_y(k), 0, 'k', 'LineWidth', 2)
quiver(x(k), y(k), scaleFactor*vT_vec_x(k), scaleFactor*vT_vec_y(k), 0, 'k', 'LineWidth', 2)

% Radial arrow label
x_tip_R = x(k) + vR_vec_x(k)*scaleFactor;  
y_tip_R = y(k) + vR_vec_y(k)*scaleFactor;
offset = 0.09; % to avoid overlap

text(x_tip_R + offset, y_tip_R + offset, '$v_R$', 'Interpreter', 'latex', 'Color','k', 'FontSize',16);

% Tangential arrow label
x_tip_T = x(k) + vT_vec_x(k)*scaleFactor;  
y_tip_T = y(k) + vT_vec_y(k)*scaleFactor;
offset2 = 0.07;
text(x_tip_T + offset2, y_tip_T + offset2, '$v_T$', 'Interpreter', 'latex', 'Color','k', 'FontSize',16);



xlabel('$x(t)$', 'Interpreter','latex');
ylabel('$y(t)$', 'Interpreter','latex');
title('Foucault Pendulum Motion', 'Interpreter','latex');
set(gca,'TickLabelInterpreter','latex','FontSize',16);
grid on;


% Defining the function ==========================================
function dRdt = foucault(R, t, omg, sig, L, g)
% R = [x; y; z; xdot; ydot; zdot];
x = R(1);
y = R(2);
z = - sqrt(L^2 - x^2 - y^2);

xdot = R(4);
ydot = R(5); 
zdot = (x*xdot + y*ydot)*(L^2 - x^2 - y^2)^(-0.5);

p = 1/(L^2 + x^2 + y^2);
q = (xdot*y - ydot*x)^2 - L^2*(xdot^2 + ydot^2);

Eq_x = 2*omg*cos(sig)*ydot;
Eq_y = -2*omg*sin(sig)*zdot - 2*omg*cos(sig)*xdot;
Eq_z = 2*omg*sin(sig)*ydot - g;

% Small amplitude
xdotdot = p*(Eq_x*(L^2 + y^2 - x^2) - 2*Eq_y*x*y - Eq_z*x*z + (x/z^2)*p);
% Centrifugal force neglected : (omg)^2*R_E*cos(sig)*sin(sig);
ydotdot = p*(Eq_y*(L^2 + x^2 - y^2) - 2*Eq_x*x*y - Eq_z*y*z + (y/z^2)*p);
zdotdot = -g;

dRdt = [xdot; ydot; zdot; xdotdot; ydotdot; zdotdot];
end

