clear; clc; close all;

%% ===================== PARÁMETROS DEL PROBLEMA ===================== %%
Lx = 800*(nthroot(2, 4));   % 800 * 2^(1/4)
Ly = 1000;                  % dominio rectangular
Nx = 200;                   % resolución (puedes subirla)
Ny = 200;
dx = Lx / (Nx - 1);
dy = Ly / (Ny - 1);

% Parámetros del sistema
alpha1 = 0.2;
alpha2 = 0.0164;
alpha3 = 0.5833;

dt   = 1e-4;                % candidato inicial (se ajusta si hace falta)
Tend = 15;
steps = floor(Tend / dt);

% Difusividades
%d1*=50161.327702
dw = 50161.4;    % d1
dv = 1000;       % d2

%% ====== CONTROL AUTOMÁTICO DE ESTABILIDAD (EXP. DIFUSIÓN 2D) ======= %%
sumInv = 1/dx^2 + 1/dy^2;
dtmax_w = 1 / (2*dw*sumInv);
dtmax_v = 1 / (2*dv*sumInv);
dt_safe = min([dt, 0.9*dtmax_w, 0.9*dtmax_v]);  % margen 0.9

if dt_safe < dt
    fprintf(['[Estabilidad] dt reducido de %.3e a %.3e. ' ...
             '(dtmax_w=%.3e, dtmax_v=%.3e)\n'], dt, dt_safe, dtmax_w, dtmax_v);
    dt = dt_safe;
    steps = floor(Tend / dt);
end

%% ==================== MALLA Y CONDICIONES INICIALES ================= %%
x = linspace(0, Lx, Nx);
y = linspace(0, Ly, Ny);
[X, Y] = meshgrid(x, y);

% Condiciones iniciales con cosenos
% w = 1 + 0.01 * randn(Ny, Nx);
% v = 9 + 0.01 * randn(Ny, Nx);
finiw = @(X,Y) 0.0322 + 0.01*0.0011 .* cos(4*pi*X/800*(nthroot(2, 4))) .* cos(2*pi*Y/1000);
finiv = @(X,Y) 18.1281 + 0.01*(-1)   .* cos(4*pi*X/800*(nthroot(2, 4))) .* cos(2*pi*Y/1000);

w = finiw(X, Y);
v = finiv(X, Y);

%% ========================== FIGURA Y SUBPLOTS ======================== %%
figure('Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
ax1 = nexttile(1);  % izquierda: 3D
ax2 = nexttile(2);  % derecha: vista superior

s1 = surf(ax1, X, Y, v, 'EdgeColor','none');
view(ax1, 3); axis(ax1, 'tight'); xlabel(ax1,'x'); ylabel(ax1,'y'); zlabel(ax1,'v');
title(ax1, 'v(x,y) - Superficie 3D'); colorbar(ax1);

s2 = surf(ax2, X, Y, v, 'EdgeColor','none');
view(ax2, 2); axis(ax2, 'tight'); xlabel(ax2,'x'); ylabel(ax2,'y');
title(ax2, 'v(x,y) - Vista desde arriba'); colorbar(ax2);

colormap parula;

%% =========================== BUCLE DE TIEMPO ========================= %%
vis_every = 100;  % refresco visual
for n = 1:steps
    % Laplaciano 2D con Neumann homogénea
    Lw = laplacian_neumann(w, dx, dy);
    Lv = laplacian_neumann(v, dx, dy);

    % Reacción
    fw = alpha1 - w - alpha2 * (w .* v.^2) ./ (1 + w);
    fv = (w .* v.^2) ./ (1 + w) - alpha3 * v ./ (1 + w);

    % Euler explícito
    w = w + dt * (dw * Lw + fw);
    v = v + dt * (dv * Lv + fv);

    % Visualización
    if mod(n, vis_every) == 0
        set(s1, 'ZData', v, 'CData', v);
        set(s2, 'ZData', v, 'CData', v);
        title(ax1, sprintf('v(x,y) - Superficie 3D (t = %.4f)', n*dt));
        title(ax2, sprintf('v(x,y) - Vista superior (t = %.4f)', n*dt));
        drawnow;
    end
end

%% ---------------- Laplaciano con Neumann homogénea ------------------ %%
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
