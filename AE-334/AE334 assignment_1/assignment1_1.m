clc; clear; close all;

% Plate dimensions (length L, width W, thickness h)
L = 0.5; % meters
W = 0.5; % meters
h = 0.004; % meters

% Material properties
E = 200e9; % Young's modulus (Pa)
nu = 0.3; % Poisson's ratio

% Grid resolution
Nx = 100; % Number of points in x direction
Ny = 100; % Number of points in y direction
x = linspace(0, L, Nx);
y = linspace(0, W, Ny);
[X, Y] = meshgrid(x, y);

% Number of Fourier series terms
M = 6; % Number of terms in x-direction
N = 6; % Number of terms in y-direction

% Applied uniform load
q0 = 1000; % Uniform load (N/m^2)

% Flexural rigidity
D = (E * h^3) / (12 * (1 - nu^2));

% Compute w(x,y) using Fourier series
w = zeros(size(X));

for m = 1:M
    for n = 1:N
        lambda_mn = (m * pi / L)^2 + (n * pi / W)^2;
        Cmn = (16 * q0) / (pi^6 * D * m^3 * n^3 * lambda_mn^2); % Fourier coefficient
        w = w + Cmn * sin(m * pi * X / L) .* sin(n * pi * Y / W);
    end
end

% Compute bending moments Mxx, Myy, and Mxy
Mxx = zeros(size(X));
Myy = zeros(size(X));
Mxy = zeros(size(X));

for m = 1:M
    for n = 1:N
        lambda_mn = (m * pi / L)^2 + (n * pi / W)^2;
        Cmn = (16 * q0) / (pi^6 * D * m^3 * n^3 * lambda_mn^2);
        
        % Compute second derivatives for bending moments
        d2w_dx2 = -(m^2 * pi^2 / L^2) * Cmn * sin(m * pi * X / L) .* sin(n * pi * Y / W);
        d2w_dy2 = -(n^2 * pi^2 / W^2) * Cmn * sin(m * pi * X / L) .* sin(n * pi * Y / W);
        
        % Sum up contributions to bending moments
        Mxx = Mxx + (-D * d2w_dx2);
        Myy = Myy + (-D * d2w_dy2);
    end
end

% Shear moment Mxy is neglected for simply supported conditions
Mxy = zeros(size(X));

% Compute stress components
sigma_x = (6 * Mxx) / h^2;
sigma_y = (6 * Myy) / h^2;
tau_xy = (6 * Mxy) / h^2; % Shear stress

% Compute von Mises stress
sigma_vm = sqrt(sigma_x.^2 + sigma_y.^2 - sigma_x .* sigma_y + 3 * tau_xy.^2);

% Plot 3D surface maps
figure;

% Plot 3D Displacement w(x,y)
subplot(1,2,1);
surf(X, Y, w, 'EdgeColor', 'none'); % Surface plot without edges
colorbar;
title('3D Displacement Plot (w)');
xlabel('x (m)'); ylabel('y (m)'); zlabel('Displacement (m)');
view(3); % Set to 3D view
camlight; lighting phong; % Improve visualization

% Plot 3D von Mises stress
subplot(1,2,2);
surf(X, Y, sigma_vm, 'EdgeColor', 'none'); % Surface plot without edges
colorbar;
title('3D von Mises Stress Plot');
xlabel('x (m)'); ylabel('y (m)'); zlabel('Stress (Pa)');
view(3); % Set to 3D view
camlight; lighting phong; % Improve visualization

sgtitle('3D Contour Plots for Displacement and von Mises Stress for n=6');
