clc; clear; close all;

% Plate parameters
L = 0.5; % meters
W = 0.5; % meters
h = 0.004; % meters

% Material properties
E = 200e9; % Young's modulus (Pa)
nu = 0.3; % Poisson's ratio

% Flexural rigidity
D = (E * h^3) / (12 * (1 - nu^2));

% Number of Fourier terms to evaluate
MN_values = [2,2; 4,4; 6,6; 8,8; 10,10];

% Grid resolution for integration
Nx = 50; 
Ny = 50;
x = linspace(0, L, Nx);
y = linspace(0, W, Ny);
[X, Y] = meshgrid(x, y);
dx = L / (Nx - 1);
dy = W / (Ny - 1);

% Initialize array for strain energy values
U_values = zeros(length(MN_values(:,1)), 1);

fprintf('Strain Energy (U) for Different (i,j):\n');
fprintf('--------------------------------------\n');

% Loop over (M,N) cases
for idx = 1:length(MN_values(:,1))
    M = MN_values(idx,1);
    N = MN_values(idx,2);
    
    % Compute w(x,y) using Fourier series
    w = zeros(size(X));
    
    for m = 1:M
        for n = 1:N
            lambda_mn = (m * pi / L)^2 + (n * pi / W)^2;
            Cmn = (16 * 1) / (pi^6 * D * m^3 * n^3 * lambda_mn^2); % Assume unit load q0=1
            w = w + Cmn * sin(m * pi * X / L) .* sin(n * pi * Y / W);
        end
    end
    
    % Compute second derivatives
    d2w_dx2 = zeros(size(X));
    d2w_dy2 = zeros(size(X));
    d2w_dxdy = zeros(size(X));
    
    for m = 1:M
        for n = 1:N
            lambda_mn = (m * pi / L)^2 + (n * pi / W)^2;
            Cmn = (16 * 1) / (pi^6 * D * m^3 * n^3 * lambda_mn^2);
            
            % Compute second derivatives
            d2w_dx2 = d2w_dx2 + (-(m^2 * pi^2 / L^2) * Cmn * sin(m * pi * X / L) .* sin(n * pi * Y / W));
            d2w_dy2 = d2w_dy2 + (-(n^2 * pi^2 / W^2) * Cmn * sin(m * pi * X / L) .* sin(n * pi * Y / W));
            d2w_dxdy = d2w_dxdy + (-(m * n * pi^2 / (L * W)) * Cmn * cos(m * pi * X / L) .* cos(n * pi * Y / W));
        end
    end
    
    % Compute strain energy density
    strain_energy_density = D * ((d2w_dx2 + d2w_dy2).^2 - 2 * (1 - nu) * (d2w_dx2 .* d2w_dy2 - d2w_dxdy.^2));
    
    % Integrate over the plate area
    U = 0.5 * sum(strain_energy_density, 'all') * dx * dy;
    U_values(idx) = U;
    
    % Display results
    fprintf('(i,j) = (%d,%d) -> Strain Energy U = %.15f J\n', M, N, U);
end

% Plot strain energy vs. (M, N)
figure;
plot(1:length(MN_values), U_values, '-o', 'LineWidth', 2, 'MarkerSize', 8);
xticks(1:length(MN_values));
xticklabels({"(2,2)", "(4,4)", "(6,6)", "(8,8)", "(10,10)"});
xlabel('(i,j)');
ylabel('Strain Energy (J)');
title('Strain Energy vs. Fourier Terms (i,j)');
grid on;
