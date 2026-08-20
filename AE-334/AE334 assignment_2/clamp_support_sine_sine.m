%% Clamped-Free Plate Using Sine-Sine Series Expansion
clear; clc; close all;

% Plate parameters
a = 0.5;       % Length in x-direction (m)
b = 0.5;       % Width in y-direction (m)
h = 0.004;     % Thickness (m)
E = 200e9;     % Young's modulus (Pa)
mu = 0.3;      % Poisson's ratio
q = 1000;      % Uniform distributed load (N/m²)
D = E * h^3 / (12 * (1 - mu^2)); % Flexural rigidity

% Number of terms in the series expansion
M_max = 3;    % Number of terms in x-direction
N_max = 3;    % Number of terms in y-direction

% Initialize deflection coefficients W_mn
W_mn = zeros(M_max, N_max);

% Compute coefficients W_mn using the governing equation
for m = 1:M_max
    for n = 1:N_max
        % Modify denominator for clamped-free boundary conditions
        numerator = 4 * q * a * b; % Load contribution (orthogonality used)
        denominator = D * ((m*pi/a)^2 + (n*pi/b)^2)^2; % Plate stiffness term
        W_mn(m, n) = numerator / denominator;
    end
end

% Define the deflection function w(x, y) using sine-sine series expansion
syms x y;
w_series = 0;
for m = 1:M_max
    for n = 1:N_max
        % Modified sine series for clamped boundary at y=0 and free edges elsewhere
        f_n_y = sin(n*pi*y/b) - cot(n*pi*h/b)*cos(n*pi*y/b); % Clamped-free adjustment
        w_series = w_series + W_mn(m, n) * sin(m*pi*x/a) * f_n_y;
    end
end

% Convert symbolic deflection to MATLAB function for evaluation
w_func = matlabFunction(w_series, 'Vars', [x, y]);

% Generate grid points for visualization
[X, Y] = meshgrid(linspace(0, a, 50), linspace(0, b, 50));

% Evaluate deflection at each grid point
W_vals = zeros(size(X));
for i = 1:size(X, 1)
    for j = 1:size(X, 2)
        W_vals(i,j) = w_func(X(i,j), Y(i,j));
    end
end

% Plot deflection surface
figure;
surf(X, Y, W_vals, 'EdgeColor', 'none');
xlabel('X (m)');
ylabel('Y (m)');
zlabel('Deflection (m)');
title('Deflection of Clamped Plate using Sine-Sine series');
colorbar;

%% Compute Strain Energy
% Compute second derivatives of deflection function symbolically
w_xx = diff(w_series, x, 2);   % ∂²w/∂x²
w_yy = diff(w_series, y, 2);   % ∂²w/∂y²
w_xy = diff(w_series, x, y);   % ∂²w/∂x∂y

% Define strain energy integrand symbolically
strain_energy_density = (D/2) * ...
    (w_xx^2 + w_yy^2 + 2*(1-mu)*w_xy^2 + 2*mu*w_xx*w_yy);

% Integrate strain energy over the plate domain
strain_energy = double(int(int(strain_energy_density, x, 0, a), y, 0, b));

% Display strain energy result
fprintf('Strain Energy: %.4e J\n', strain_energy);
