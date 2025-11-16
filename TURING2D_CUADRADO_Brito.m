clear; clc; close all;

%% Parámetros del dominio rectangular
Lx = 800;     % longitud en x
Ly = 800;     % longitud en y
Nx = 200;     % puntos en x
Ny = 200;     % puntos en y
dx = Lx / (Nx - 1);
dy = Ly / (Ny - 1);

%% Parámetros del sistema
alpha1 = 0.4;
alpha2 = 0.0561;   
alpha3 = 0.6634;   

dt   = 1e-4;       % paso temporal (estable para d1~3.55e4 y Nx=Ny=200)
Tend = 15;         % tiempo total
steps = floor(Tend / dt);

%% Coeficientes de difusión
%d1*=36667.154023
dw = 36667;  % d1 (tu valor nuevo)
dv = 880;    % d2

%% Malla para visualización (y para C.I.)
x = linspace(0, Lx, Nx);
y = linspace(0, Ly, Ny);
[X, Y] = meshgrid(x, y);

%% Condiciones iniciales (2D)
% w = 1 + 0.01 * randn(Ny, Nx);
% v = 9 + 0.01 * randn(Ny, Nx);
% Nota: debo usar .* para operaciones elemento a elemento y depende de X e Y
finiw = @(X,Y) 0.0699 + 0.01*0.0045 .* cos(3*pi*X/800) .* cos(3*pi*Y/800);
finiv = @(X,Y) 9.4960 + 0.01*(-1)   .* cos(3*pi*X/800) .* cos(3*pi*Y/800);

w = finiw(X, Y);
v = finiv(X, Y);

%% Figura y ejes (subplot 1x2)
figure('Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
ax1 = nexttile(1);  % izquierda: 3D
ax2 = nexttile(2);  % derecha: vista superior

% Inicialización de los gráficos
s1 = surf(ax1, X, Y, v, 'EdgeColor','none');
view(ax1, 3); axis(ax1, 'tight'); xlabel(ax1,'x'); ylabel(ax1,'y'); zlabel(ax1,'v');
title(ax1, 'v(x,y) - Superficie 3D'); colorbar(ax1);

s2 = surf(ax2, X, Y, v, 'EdgeColor','none');
view(ax2, 2); axis(ax2, 'tight'); xlabel(ax2,'x'); ylabel(ax2,'y');
title(ax2, 'v(x,y) - Vista desde arriba'); colorbar(ax2);

colormap parula; % opcional

%% Bucle de simulación
for n = 1:steps
    % Laplaciana 2D con Neumann homogénea (replicación en bordes)
    Lw = laplacian_neumann(w, dx, dy);
    Lv = laplacian_neumann(v, dx, dy);

    % Términos de reacción
    fw = alpha1 - w - alpha2 * (w .* v.^2) ./ (1 + w);
    fv = (w .* v.^2) ./ (1 + w) - alpha3 * v ./ (1 + w);

    % Paso de Euler explícito
    w = w + dt * (dw * Lw + fw);
    v = v + dt * (dv * Lv + fv);

    % Visualización
    if mod(n, 100) == 0
        set(s1, 'ZData', v, 'CData', v);
        set(s2, 'ZData', v, 'CData', v);

        % Si quieres misma escala de color, descomenta:
        % vmin = min(v(:)); vmax = max(v(:));
        % clim(ax1, [vmin, vmax]); clim(ax2, [vmin, vmax]);

        title(ax1, sprintf('v(x,y) - Superficie 3D (t = %.4f)', n*dt));
        title(ax2, sprintf('v(x,y) - Vista superior (t = %.4f)', n*dt));
        drawnow;
    end
end

%% ---------- Función auxiliar: Laplaciana con Neumann homogénea ----------
function L = laplacian_neumann(U, dx, dy)
    % Réplica de bordes (∂n U = 0)
    U_north = U([1, 1:end-1], :);
    U_south = U([2:end, end], :);
    U_west  = U(:, [1, 1:end-1]);
    U_east  = U(:, [2:end, end]);

    Lx = (U_east - 2*U + U_west) / dx^2;
    Ly = (U_south - 2*U + U_north) / dy^2;
    L  = Lx + Ly;
end
