% DEFINE PARAMETERS ========================================
g = 9.81; % acceleration due to gravity (m/s^2)
L = 67;    % length (m)
m = 28;    % mass (kg)
T = 2*pi*sqrt(L/g);
gam = 0.1;
omg = 2*pi/300; % angular frequency of Earth's rotation 
sig = 0; % sigma = co-latitude = north pole

% Initial conditions
x0 = 0.1; 
y0 = 0;
xdot0 = omg * y0;     % = 0
ydot0 = -omg * x0;    % small negative velocity
R0 = [x0; y0; xdot0; ydot0];
tspan = [0 300]; % Simulation run time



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

plot(X, Y, '-', 'Color', 'k', 'Linewidth', 1.5); % plot the circle
hold on;
patch(X, Y, 'k', 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none');
hold on;

animationDuration = 10;   
nFrames = 500; 

frameIdx = round(linspace(1, length(t), nFrames));
pauseTime = animationDuration / nFrames;

gifFile = 'inertialframe.gif';

% Animated trajectory
H = animatedline('LineWidth',1.5);
timeText = text(0.05,0.9,'','Units','normalized', ...
    'Interpreter','latex','FontSize',12);
hBob = plot(x(1), y(1), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
for i = 1:nFrames
    k = frameIdx(i);
    addpoints(H, x(k), y(k));
    timeText.String = sprintf('$t = %.2f\\ \\mathrm{s}$', t(k));
    set(hBob, 'XData', x(k), 'YData', y(k));
    drawnow 
    frame = getframe(gcf);
    img = frame2im(frame);
    [A,map] = rgb2ind(img,256);

    if i == 1
        imwrite(A,map,gifFile,'gif','LoopCount',inf,'DelayTime',pauseTime);
    else
        imwrite(A,map,gifFile,'gif','WriteMode','append','DelayTime',pauseTime);
    end
end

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
xdotdot = 2*omg*ydot - (x/L)*g - gam*xdot;
% Centrifugal force neglected : (omg)^2*R_E*cos(sig)*sin(sig);
ydotdot = -2*omg*xdot - (y/L)*g - gam*ydot;

dRdt = [xdot; ydot; xdotdot; ydotdot];
end


