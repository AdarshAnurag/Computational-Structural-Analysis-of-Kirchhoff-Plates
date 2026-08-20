%% Kirchhoff Plate with Hermite Polynomials for a plate with fixed/clamped support on one side for P=4 (25 Unknowns, Reduced to 15)
clear; clc; close all;

%% Define the domain boundaries and derived lengths
a1 = 0.0;    % Left boundary in x
a2 = 0.5;    % Right boundary in x
b1 = 0.0;    % Lower boundary in y
b2 = 0.5;    % Upper boundary in y
L_dom = a2 - a1; % Effective length in x in metre
B_dom = b2 - b1; % Effective width in y in metre
E = 200e9;       % Young's Modulus in Pa 
mu = 0.3;        % Poisson's Ratio
h = 0.004;       % Thickness in m
D = E*h^3/(12*(1 - mu^2));  % Flexural Rigidity
q = 1000;        % Distributed Load in Pa

%% Define symbolic variables and normalized coordinates
syms x y xi yi;
% Normalized coordinates: xi in [0,1] and yi in [0,1]
xi = (x - a1) / L_dom;
yi = (y - b1) / B_dom;

%% Define the Four Standard Cubic Hermite Functions on [0,1] for x-direction
Hx = cell(5,1);
Hx{1} = 2*xi^3 - 3*xi^2 + 1;        % H1: w=1, dw/dx=0 at xi=0
Hx{2} = L_dom*(xi^3 - 2*xi^2 + xi);   % H2: w=0, dw/dx=1 at xi=0
Hx{3} = -2*xi^3 + 3*xi^2;             % H3: w=1, dw/dx=0 at xi=1
Hx{4} = L_dom*(xi^3 - xi^2);          % H4: w=0, dw/dx=1 at xi=1
Hx{5} = 4 * xi^2 * (xi^2 -1);

%% Define the Four Standard Cubic Hermite Functions on [0,1] for y-direction
Hy = cell(4,1);
Hy{1} = 2*yi^3 - 3*yi^2 + 1;        % H1: w=1, dw/dy=0 at eta=0
Hy{2} = B_dom*(yi^3 - 2*yi^2 + yi);  % H2: w=0, dw/dy=1 at eta=0
Hy{3} = -2*yi^3 + 3*yi^2;            % H3: w=1, dw/dy=0 at eta=1
Hy{4} = B_dom*(yi^3 - yi^2);         % H4: w=0, dw/dy=1 at eta=1
Hy{5} = 4 * yi^2 * (yi^2 -1);

%% Generate 2D Basis Functions (16 total via tensor product)
% The 2D basis functions are given by:
%    phi_{ij}(x,y) = Hx{i}(xi) * Hy{j}(eta),
% where xi = (x - a1)/L_dom and yi = (y - b1)/B_dom.
basis = cell(25,1);
k = 1;
for i = 1:5
    for j = 1:5
        % Replace the symbolic xi in Hx{i} and yi in Hy{j} with the normalized expressions
        phi_x = subs(Hx{i}, xi, (x - a1)/L_dom);
        phi_y = subs(Hy{j}, yi, (y - b1)/B_dom);
        basis{k} = phi_x * phi_y;
        k = k + 1;
    end
end


%% Assemble the full 16x16 Stiffness Matrix K
K = zeros(25,25);
for i = 1:25
    for j = 1:25
        % Compute the bending energy integrand based on Kirchhoff plate theory.
        % Here, we form four terms:
        term1 = diff(basis{i}, x, 2) * diff(basis{j}, x, 2);
        term2 = diff(basis{i}, y, 2) * diff(basis{j}, y, 2);
        term3 = diff(basis{i}, x, 2) * diff(basis{j}, y, 2) + diff(basis{i}, y, 2) * diff(basis{j}, x, 2);
        term4 = diff(diff(basis{i}, x), y) * diff(diff(basis{j}, x), y);
        integrand = D*(term1 + term2 + mu*term3 + 2*(1-mu)*term4);
        K(i,j) = double(int(int(integrand, x, a1, a2), y, b1, b2));
    end
end

%% Assemble the Load Vector F
F = zeros(25,1);
for i = 1:25
    integrand_load = q * basis{i};
    F(i) = double(int(int(integrand_load, x, a1, a2), y, b1, b2));
end

%% Reduce the system by eliminating known zeros.
% The active indices (e.g., based on the boundary conditions) are chosen.
% (Make sure these indices correspond to basis functions that are nonzero and independent.)
idx_active = [3 4 5 8 9 10 13 14 15 18 19 20 23 24 25];  % For example, these are active; adjust as needed.

% Form reduced stiffness matrix and load vector:
K_reduced = K(idx_active, idx_active);
F_reduced = F(idx_active);

% Solve for the active coefficients:
c_active = K_reduced \ F_reduced;

% Reconstruct the full coefficient vector:
c_full = zeros(25,1);
c_full(idx_active) = c_active;

%% Construct the Deflection Function w(x,y)
w = 0;
for i = 1:25
    w = w + c_full(i)*basis{i};
end

%% Compute Strain Energy
% Method 1: Matrix formulation
U_matrix = 0.5 * c_full' * K * c_full;

% Method 2: Symbolic integration
term_xx = diff(w, x, 2);  
term_yy = diff(w, y, 2);  
term_xy = diff(w, x, y);  
integrand_U = (D/2)*(term_xx^2 + term_yy^2 + 2*mu*term_xx*term_yy + 2*(1 - mu)*term_xy^2);
U_symbolic = double(int(int(integrand_U, x, a1, a2), y, b1, b2));

% Display results
fprintf('Strain Energy (Matrix Method):      %.4e J\n', U_matrix);
fprintf('Strain Energy (Symbolic Method):    %.4e J\n', U_symbolic);

%% Convert symbolic deflection to a MATLAB function for evaluation
w_func = matlabFunction(w, 'Vars', [x, y]);

%% Generate grid points for visualization
[X, Y] = meshgrid(linspace(a1,a2,50), linspace(b1,b2,50));

%% Evaluate deflection at each grid point
W_vals = zeros(size(X));
for i = 1:size(X, 1)
    for j = 1:size(X, 2)
        W_vals(i,j) = w_func(X(i,j), Y(i,j));
    end
end

%% Plot the deflection surface
figure;
surf(X, Y, W_vals, 'EdgeColor','none');
xlabel('X (m)');
ylabel('Y (m)');
zlabel('Deflection (m)');
title('Deflection of a plate with one edge fixed with a clamped support and uniformly loaded (P=4)');
colorbar;
view(3);