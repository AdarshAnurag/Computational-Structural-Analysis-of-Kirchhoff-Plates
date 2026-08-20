clc; clear; close all;

% Plate dimensions
L = 0.5; % meters
W = 0.5; % meters
h = 0.004; % meters

% Material properties
E = 200e9; % Young's modulus (Pa)
nu = 0.3; % Poisson's ratio

% Applied uniform load
q0 = 1000; % Uniform load (N/m^2)

% Flexural rigidity
D = (E * h^3) / (12 * (1 - nu^2));

% Select (M, N) values for comparison
MN_values = [2, 2; 4, 4; 6, 6];

% Define thickness positions
z = linspace(-h/2, h/2, 100);

% Choose the evaluation point (center of the plate)
x_eval = L / 2;
y_eval = W / 2;

% Initialize stress storage
sigma_xx_all = zeros(length(MN_values(:,1)), length(z));
sigma_yy_all = zeros(length(MN_values(:,1)), length(z));

figure;

% Loop through each (M, N) value
for idx = 1:length(MN_values(:,1))
    M = MN_values(idx, 1);
    N = MN_values(idx, 2);

    % Initialize bending moments
    Mxx = 0;
    Myy = 0;

    % Compute Mxx and Myy at (x_eval, y_eval)
    for m = 1:M
        for n = 1:N
            lambda_mn = (m * pi / L)^2 + (n * pi / W)^2;
            Cmn = (16 * q0) / (pi^6 * D * m^3 * n^3 * lambda_mn^2);

            % Compute second derivatives at (x_eval, y_eval)
            d2w_dx2 = -(m^2 * pi^2 / L^2) * Cmn * sin(m * pi * x_eval / L) * sin(n * pi * y_eval / W);
            d2w_dy2 = -(n^2 * pi^2 / W^2) * Cmn * sin(m * pi * x_eval / L) * sin(n * pi * y_eval / W);

            % Sum up contributions
            Mxx = Mxx - D * d2w_dx2;
            Myy = Myy - D * d2w_dy2;
        end
    end

    % Compute sigma_xx and sigma_yy across thickness
    sigma_xx_all(idx, :) = (6 * Mxx / h^2) * z;
    sigma_yy_all(idx, :) = (6 * Myy / h^2) * z;
end

% Plot sigma_xx
subplot(1,2,1);
hold on;
for idx = 1:length(MN_values(:,1))
    plot(sigma_xx_all(idx, :), z, 'LineWidth', 2, 'DisplayName', sprintf('n=%d', MN_values(idx,1)));
end
hold off;
xlabel('\sigma_{xx} (Pa)');
ylabel('Thickness position (z) [m]');
title('\sigma_{xx} variation across thickness at centre of plate');
legend;
grid on;

% Plot sigma_yy
subplot(1,2,2);
hold on;
for idx = 1:length(MN_values(:,1))
    plot(sigma_yy_all(idx, :), z, 'LineWidth', 2, 'DisplayName', sprintf('n=%d ', MN_values(idx,1)));
end
hold off;
xlabel('\sigma_{yy} (Pa)');
ylabel('Thickness position (z) [m]');
title('\sigma_{yy} variation across thickness at centre of plate');
legend;
grid on;
