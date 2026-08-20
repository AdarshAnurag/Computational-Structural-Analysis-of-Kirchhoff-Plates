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

% (M, N) cases
MN_values = [2,2; 4,4; 6,6];

% Define thickness positions (-h/2 to h/2)
Nz = 50;
z = linspace(-h/2, h/2, Nz);

% Center of the plate
x_eval = L / 2;
y_eval = W / 2;

% Figure setup
figure;
hold on;

% Loop over (M, N)
for idx = 1:length(MN_values(:,1))
    M = MN_values(idx,1);
    N = MN_values(idx,2);

    % Compute Mxy at (x_eval, y_eval)
    Mxy = 0;

    for m = 1:M
        for n = 1:N
            lambda_mn = (m * pi / L)^2 + (n * pi / W)^2;
            Cmn = (16 * 1) / (pi^6 * D * m^3 * n^3 * lambda_mn^2); % Assume unit load q0=1
            
            % Compute mixed second derivative
            d2w_dxdy = -(m * n * pi^2 / (L * W)) * Cmn * cos(m * pi * x_eval / L) * cos(n * pi * y_eval / W);
            
            % Sum contributions
            Mxy = Mxy - D * d2w_dxdy;
        end
    end

    % Compute sigma_xy variation across thickness
    sigma_xy = (6 * Mxy / h^2) * z;

    % Plot
    plot(sigma_xy, z, 'LineWidth', 2, 'DisplayName', sprintf('(i,j) = (%d,%d)', M, N));
end

% Formatting
xlabel('\sigma_{xy} (Pa)');
ylabel('z (m)');
title('Variation of \sigma_{xy} Across Thickness at Center');
legend show;
grid on;
hold off;
