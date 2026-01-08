% DEFINE PARAMETERS ========================================
g = 9.81; % acceleration due to gravity (m/s^2)
L = 67;    % length (m)
m = 28;    % mass (kg)
T = 2*pi*sqrt(L/g);
omg = 2*pi/84600; % angular frequency of Earth's rotation 
sig = 0; % sigma = co-latitude = north pole

% Initial conditions
x0 = 0.1; 
y0 = 0;
xdot0 = omg * y0;     % = 0
ydot0 = -omg * x0;    % small negative velocity
R0 = [x0; y0; xdot0; ydot0];
tspan = [0 10000]; % Simulation run time



% Solve the coupled equations using ODE solver==================
opts = odeset('RelTol', 1e-12,'AbsTol',1e-12);
[t, R] = ode45(@(t, R) foucault(R, t, omg, sig, L, g), tspan, R0, opts);

% Extract the results for x, y, z
x = R(:, 1);
y = R(:, 2);
z = -sqrt(L.^2 - x.^2 - y.^2);



% Plot the results =====================================
figure;
hold on
xlabel('$x(t)$', 'Interpreter','latex');
ylabel('$y(t)$', 'Interpreter','latex');
zlabel('$z(t)$', 'Interpreter','latex');
xlim([-0.1 0.1]);
ylim([-0.1 0.1]);
zlim([-67 -66.999])


title('Foucault Pendulum Precession', 'Interpreter','latex');
set(gca,'TickLabelInterpreter','latex','FontSize',16);
grid on;
view(45, 25)     % azimuth 45°, elevation 25°

comet3(x,y,z)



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

