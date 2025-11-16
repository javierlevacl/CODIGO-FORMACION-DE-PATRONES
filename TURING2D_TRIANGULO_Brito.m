clear; clc; close all;

%% Parámetros del dominio (triángulo rectángulo isósceles)
Lx = 800;    % longitud en x
Ly = 800;    % longitud en y  (usar Lx = Ly)
Nx = 200;    % puntos en x
Ny = 200;    % puntos en y     (usar Nx = Ny)
dx = Lx / (Nx - 1);
dy = Ly / (Ny - 1);
assert(abs(Lx-Ly)<1e-12 && Nx==Ny, 'Este código asume Lx=Ly y Nx=Ny.');
assert(abs(dx-dy)<1e-12, 'Este código asume dx=dy.');

L = Lx;          % lado común
N = Nx;          % número de nodos por eje
h = dx;          % paso espacial

%% Parámetros del sistema (los tuyos)
alpha1 = 0.4;
alpha2 = 0.0561;
alpha3 = 0.6634;

dt   = 1e-4;     % paso temporal
Tend = 30;
steps = floor(Tend / dt);

%% Coeficientes de difusión
%d1*=8333.658678 (par)
dw = 8334;  % d1
dv = 200;    % d2 

%d1*=19988.618148 (impar)
% dw = 19989;  % d1
% dv = 450;    % d2 

%% Malla y máscara triangular: T = {(x,y): x>=0, y>=0, x+y<=L}
x = linspace(0, Lx, Nx);
y = linspace(0, Ly, Ny);
[X, Y] = meshgrid(x, y);
mask = (X + Y <= L + 1e-12);   % tolerancia numérica

%% Condiciones iniciales (solo dentro del triángulo)
% finiw = @(X,Y) 0.0699 + 0.01*0.0045 .* cos(3*pi*X/L) .* cos(3*pi*Y/L)*2;
% finiv = @(X,Y) 9.4960 + 0.01*(-1)   .* cos(3*pi*X/L) .* cos(3*pi*Y/L)*2;

% finiw = @(X,Y) 0.0699 + 0.01*0.0053 .*(cos(3*pi*X/L) .* cos(4*pi*Y/L)- ...
%                           cos(4*pi*X/L) .* cos(3*pi*Y/L));
% finiv = @(X,Y) 9.4960 + 0.01*(-1)   .* (cos(4*pi*X/L) .* cos(3*pi*Y/L)- ...
%                           cos(3*pi*X/L) .* cos(4*pi*Y/L));

% finiw = @(X,Y) 0.0699 + 0.01*0.0044 .*(cos(4*pi*X/L) .* cos(8*pi*Y/L)+ ...
%                           cos(8*pi*X/L) .* cos(4*pi*Y/L));
% finiv = @(X,Y) 9.4960 + 0.01*(-1)   .* (cos(4*pi*X/L) .* cos(8*pi*Y/L)+ ...
%                           cos(8*pi*X/L) .* cos(4*pi*Y/L));

% w = finiw(X, Y);
% v = finiv(X, Y);
w = 1 + 0.01 * randn(Nx, Ny);
v = 1 + 0.01 * randn(Nx, Ny);
w(~mask) = NaN;   % fuera del triángulo no actualizamos
v(~mask) = NaN;

%% Figuras
figure('Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
ax1 = nexttile(1);
ax2 = nexttile(2);

s1 = surf(ax1, X, Y, v, 'EdgeColor','none'); view(ax1,3);
axis(ax1,'tight'); xlabel(ax1,'x'); ylabel(ax1,'y'); zlabel(ax1,'v');
title(ax1,'v(x,y) - Superficie 3D'); colorbar(ax1);

s2 = surf(ax2, X, Y, v, 'EdgeColor','none'); view(ax2,2);
axis(ax2,'tight'); xlabel(ax2,'x'); ylabel(ax2,'y');
title(ax2,'v(x,y) - Vista superior'); colorbar(ax2);
colormap parula;

%% Bucle de simulación
for n = 1:steps
    % Laplaciana 2D con Neumann en x=0, y=0 y Neumann en hipotenusa x+y=L
    Lw = laplacian_neumann_tri(w, h, mask);
    Lv = laplacian_neumann_tri(v, h, mask);

    % Términos de reacción (solo dentro del triángulo)
    fw = alpha1 - w - alpha2 * (w .* v.^2) ./ (1 + w);
    fv = (w .* v.^2) ./ (1 + w) - alpha3 * v ./ (1 + w);

    % Evitar NaNs en operaciones: actualiza únicamente donde mask es true
    idx = mask;
    w(idx) = w(idx) + dt * (dw * Lw(idx) + fw(idx));
    v(idx) = v(idx) + dt * (dv * Lv(idx) + fv(idx));

    % Visualización
    if mod(n, 100) == 0
        set(s1, 'ZData', v, 'CData', v);
        set(s2, 'ZData', v, 'CData', v);
        title(ax1, sprintf('v(x,y) - Superficie 3D (t = %.4f)', n*dt));
        title(ax2, sprintf('v(x,y) - Vista superior (t = %.4f)', n*dt));
        drawnow;
    end
end

%% --------- Laplaciana con Neumann en triángulo isósceles (x+y=L) ---------
function L = laplacian_neumann_tri(U, h, mask)
    % U: matriz Ny x Nx con NaNs fuera del triángulo
    % h: paso espacial (dx=dy)
    % mask: booleano Ny x Nx con el dominio triangular

    [Ny, Nx] = size(U);
    N = Nx; % = Ny

    % Replicación en bordes alineados a ejes (Neumann en x=0 e y=0)
    Uw = U(:, [1, 1:(Nx-1)]);   % vecino oeste (x-)
    Ue = U(:, [2:Nx, Nx]);      % vecino este  (x+)
    Us = U([1, 1:(Ny-1)], :);   % vecino sur   (y-)
    Un = U([2:Ny, Ny], :);      % vecino norte (y+)

    % --- Corrección en la hipotenusa x+y=L (vecinos fuera del triángulo) ---
    % Si (i,j) está dentro y su vecino este (i+1,j) está fuera por la hipotenusa,
    % se reemplaza por el punto reflejado R(i+1,j) = (N - j + 1, N - (i+1) + 1) = (N-j+1, N-i)
    outR = mask & ~mask(:, [2:Nx, Nx]);
    if any(outR, 'all')
        [I,J] = ndgrid(1:Ny, 1:Nx);        % I=fila(j), J=columna(i)
        ir = N - I + 1;                    % columna del reflejo
        jr = N - (J + 1) + 1;              % fila del reflejo (N - J)
        idx_lin = sub2ind([Ny, Nx], jr(outR), ir(outR));
        Ue(outR) = U(idx_lin);
    end

    % Si (i,j) está dentro y su vecino norte (i,j+1) está fuera por la hipotenusa,
    % se reemplaza por el punto reflejado R(i,j+1) = (N - (j+1) + 1, N - i + 1) = (N-j, N-i+1)
    outU = mask & ~mask([2:Ny, Ny], :);
    if any(outU, 'all')
        [I,J] = ndgrid(1:Ny, 1:Nx);
        ir = N - (I + 0) ;                  % columna del reflejo (N - j)
        jr = N - J + 1;                     % fila del reflejo   (N - i + 1)
        idx_lin = sub2ind([Ny, Nx], jr(outU), ir(outU));
        Un(outU) = U(idx_lin);
    end

    % 5-puntos
    Lx = (Ue - 2*U + Uw) / h^2;
    Ly = (Un - 2*U + Us) / h^2;
    L  = Lx + Ly;

    % Fuera del triángulo, no usamos L (déjalo en 0/NaN para seguridad)
    L(~mask) = 0;
end
