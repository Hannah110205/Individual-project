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
R0 = [x0; y0; xdot0; ydot0];
tspan = [0 60]; % Simulation run over 60 seconds (1 revolution of Earth)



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
v_T = omg*r;


figure;
plot(t, abs(v_R), 'Color', 'r', 'LineWidth', 1.5);
hold on;
plot(t, v_T, 'Color', 'b', 'LineWidth', 1.5);
hold on;
%plot(t, v_T/v_R, 'Color', 'g', 'LineWidth', 1.5);
xlabel('Time (s)', 'Interpreter','latex');
ylabel('Speed (m/s)', 'Interpreter','latex');
title('Figure 2: Speeds Comparison', 'Interpreter','latex');
legend('Radial Speed', 'Tangential Speed','Interpreter','latex');
set(gca,'TickLabelInterpreter','latex','FontSize',19);
grid on;


% Defining the function ==========================================
function dRdt = foucault(R, t, omg, sig, L, g)
% R = [x; y; xdot; ydot];
x = R(1);
y = R(2);
xdot = R(3);
ydot = R(4); 

% Small amplitude
xdotdot = 2*omg*ydot - (x/L)*g;
% Centrifugal force neglected : (omg)^2*R_E*cos(sig)*sin(sig);
ydotdot = -2*omg*xdot - (y/L)*g;

dRdt = [xdot; ydot; xdotdot; ydotdot];
end


