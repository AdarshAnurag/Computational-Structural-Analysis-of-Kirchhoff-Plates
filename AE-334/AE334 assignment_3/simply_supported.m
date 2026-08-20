clc; clear; close all

% -------------------- Plate Parameters --------------------
a = 0.5; b = 0.5; h = 0.004;
E = 200e9; nu = 0.3; q0 = 1000;
D = E*h^3/(12*(1 - nu^2)); % Bending rigidity

% -------------------- Mesh Parameters --------------------
nx = 20; ny = 20;
dx = a / nx; dy = b / ny;
x = linspace(0, a, nx+1);
y = linspace(0, b, ny+1);
[X, Y] = meshgrid(x, y);

% Total number of interior points
nxi = nx - 1;
nyi = ny - 1;
N = nxi * nyi;

% Generate Laplacian and biharmonic operator
Ix = speye(nxi); Iy = speye(nyi);
ex = ones(nxi,1); ey = ones(nyi,1);

% 1D Laplacian
Tx = spdiags([ex -2*ex ex], -1:1, nxi, nxi) / dx^2;
Ty = spdiags([ey -2*ey ey], -1:1, nyi, nyi) / dy^2;

% 2D Laplacian
L = kron(Iy, Tx) + kron(Ty, Ix);
B = D * (L * L); % Biharmonic operator

% -------------------- Load Vector --------------------
F = q0 * ones(N,1);

% -------------------- Solve System --------------------
w_interior = B \ F;

% -------------------- Insert Solution into Full Grid --------------------
W = zeros(ny+1, nx+1); % full grid including boundaries
w_grid = reshape(w_interior, nyi, nxi);
W(2:end-1, 2:end-1) = w_grid;

% -------------------- Compute Second Derivatives --------------------
d2w_dx2 = zeros(size(W));
d2w_dy2 = zeros(size(W));
d2w_dxdy = zeros(size(W));

for i = 2:nx
    for j = 2:ny
        d2w_dx2(j,i) = (W(j,i+1) - 2*W(j,i) + W(j,i-1)) / dx^2;
        d2w_dy2(j,i) = (W(j+1,i) - 2*W(j,i) + W(j-1,i)) / dy^2;
        d2w_dxdy(j,i) = (W(j+1,i+1) - W(j+1,i-1) - W(j-1,i+1) + W(j-1,i-1)) / (4*dx*dy);
    end
end

% -------------------- Compute Bending Moments --------------------
Mxx = -D * (d2w_dx2 + nu * d2w_dy2);
Myy = -D * (d2w_dy2 + nu * d2w_dx2);
Mxy = -D * (1 - nu) * d2w_dxdy;

% -------------------- Planar Stresses at z = h/2 --------------------
z = h / 2;
sigma_xx = -Mxx * z;
sigma_yy = -Myy * z;
sigma_xy = -Mxy * z;

% -------------------- Strain Energy --------------------
strain_energy = 0.5 * q0 * sum(W(:)) * dx * dy;

% -------------------- Visualization --------------------
figure; surf(X, Y, W); shading interp; colorbar
xlabel('x'); ylabel('y'); zlabel('w [m]');
title('Displacement w(x,y)');

figure; surf(X, Y, sigma_xx); shading interp; colorbar
title('\sigma_{xx} [Pa]'); xlabel('x'); ylabel('y');

figure; surf(X, Y, sigma_yy); shading interp; colorbar
title('\sigma_{yy} [Pa]'); xlabel('x'); ylabel('y');

figure; surf(X, Y, sigma_xy); shading interp; colorbar
title('\sigma_{xy} [Pa]'); xlabel('x'); ylabel('y');

% -------------------- Output --------------------
fprintf('Max displacement w_max = %.6e m\n', max(W(:)));
fprintf('Total strain energy = %.6f J\n', strain_energy);
