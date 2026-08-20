clc; clear; close all;

% Plate dimensions
L = 0.5; % meters
W = 0.5; % meters
h = 0.004; % meters

% Material properties
E = 200e9; % Young's modulus (Pa)
nu = 0.3; % Poisson's ratio
sigma_Y = 450e6; % Yield stress (Pa)

% Flexural rigidity
D = (E * h^3) / (12 * (1 - nu^2));

% Select (M, N) values
MN_values = [2, 2; 4, 4; 6, 6; 8, 8; 10, 10];

% Choose the evaluation point (center of the plate)
x_eval = L / 2;
y_eval = W / 2;

% Initialize storage for yielding loads
q0_yield = zeros(length(MN_values(:,1)), 1);

fprintf('Yielding Load (q0) for Different (M,N):\n');
fprintf('-------------------------------------\n');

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
            Cmn = (16 * 1) / (pi^6 * D * m^3 * n^3 * lambda_mn^2); % Assume unit load q0=1

            % Compute second derivatives at (x_eval, y_eval)
            d2w_dx2 = -(m^2 * pi^2 / L^2) * Cmn * sin(m * pi * x_eval / L) * sin(n * pi * y_eval / W);
            d2w_dy2 = -(n^2 * pi^2 / W^2) * Cmn * sin(m * pi * x_eval / L) * sin(n * pi * y_eval / W);

            % Sum up contributions
            Mxx = Mxx - D * d2w_dx2;
            Myy = Myy - D * d2w_dy2;
        end
    end

    % Compute max moment
    Mmax = max(abs(Mxx), abs(Myy));

    % Compute yielding load
    q0_yield(idx) = (sigma_Y * h) / (3 * Mmax);

    % Display results
    fprintf('(i,j) = (%d,%d) -> q0_yield = %.2f N/m^2\n', M, N, q0_yield(idx));
end

% Plot results
figure;
plot(1:length(MN_values), q0_yield, '-o', 'LineWidth', 2, 'MarkerSize', 8);
xticks(1:length(MN_values));
xticklabels({"(2,2)", "(4,4)", "(6,6)", "(8,8)", "(10,10)"});
xlabel('(i,j)');
ylabel('Yield Load q_0 (N/m^2)');
title('Yield Load vs. Fourier Terms (i,j)');
grid on;
