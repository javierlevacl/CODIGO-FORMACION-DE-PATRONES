function rxn_diff_neumann_disk
clc; clear; close all;

%% ----------------------- Parámetros del dominio -----------------------
R  = 400;            % radio del disco (puedes cambiarlo)
Nr = 200;          % puntos radiales
Nt = 256;          % puntos angulares
dr = R/(Nr-1);
dth = 2*pi/Nt;

r  = linspace(0,R,Nr).';      % columna (Nr x 1)
th = linspace(0,2*pi,Nt);     % fila    (1  x Nt)
[TH, RR] = meshgrid(th, r);   % RR,TH son (Nr x Nt)

% Coordenadas cartesianas para graficar
X = RR.*cos(TH);
Y = RR.*sin(TH);

%% ----------------------- Parámetros del sistema -----------------------
alpha1 = 0.2;
alpha2 = 0.0164;
alpha3 = 0.5833;

dt   = 1e-4;                  % paso temporal
Tend = 30;
steps = floor(Tend/dt);

% % Coeficientes de difusión
% dw = 0.1015;   % d1
% dv = 0.002;    % d2

% Coeficientes de difusión
dw = 4512.42;   % d1
dv = 90;    % d2

%nosimples d1*= 0.151322
% dw = 0.1514;% d1
% dv = 0.003;    % d2
%% ----------------------- Condiciones iniciales ------------------------
% J0( (19.61586/2) * r ) está ajustada para Neumann (cero de J1 en 19.61586)
k0 = 22.76008/400;  % k = c_{0,6}/R con R=400
% G = @(v) cos(v*th) + sin(v*th);

%% condiciones random 
% w = 0.01 + 0.01 * randn(Nr, Nt);
% v = 17 + 0.01 * randn(Nr, Nt);
% % 
% % % No negatividad (y evitar 1+w≈0)
% w = max(w, 0);           % si además quieres evitar (1+w)≈0, usa: max(w, 1e-3)
% v = max(v, 0);
% % 
% % % Para coherencia con Neumann (derivada ~0 en r=0 y r=R)
% w(1,:)=w(2,:);   w(end,:)=w(end-1,:);
% v(1,:)=v(2,:);   v(end,:)=v(end-1,:);
%%

w = 0.0322  + 0.01*0.0011 * besselj(0, k0*RR);
v = 18.1281 + 0.01*(-1)   * besselj(0, k0*RR);

%nosimples
% w = 0.0322  + 0.01*0.0011* besselj(2, k0*RR).* (cos(2*TH)+sin(2*TH));
% v = 18.1281 + 0.01*(-1)   * besselj(2, k0*RR).* (cos(2*TH)+sin(2*TH));
% w = max(w, 0);
% v = max(v, 0);
%% ----------------------- Figuras --------------------------------------
figure('Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

ax1 = nexttile(1);
ax2 = nexttile(2);

s1 = surf(ax1, X, Y, v, 'EdgeColor','none'); view(ax1,3);
axis(ax1,'tight'); xlabel(ax1,'x'); ylabel(ax1,'y'); zlabel(ax1,'v');
title(ax1,'v(x,y) - Superficie 3D'); colorbar(ax1);

s2 = surf(ax2, X, Y, v, 'EdgeColor','none'); view(ax2,2);
axis(ax2,'equal','tight'); xlabel(ax2,'x'); ylabel(ax2,'y');
title(ax2,'v(x,y) - Vista superior'); colorbar(ax2);
colormap parula;

%% ----------------------- Bucle temporal --------------------------------
for n = 1:steps
    Lw = laplacian_neumann_disk(w, dr, dth, r);   % Δw en coordenadas polares
    Lv = laplacian_neumann_disk(v, dr, dth, r);   % Δv

    % Términos de reacción (punto a punto)
    fw = alpha1 - w - alpha2 * (w .* v.^2) ./ (1 + w);
    fv = (w .* v.^2) ./ (1 + w) - alpha3 * v ./ (1 + w);

    % Paso explícito
    w = w + dt * (dw * Lw + fw);
    v = v + dt * (dv * Lv + fv);

    % Visualización
    if mod(n,100)==0
        set(s1, 'ZData', v, 'CData', v);
        set(s2, 'ZData', v, 'CData', v);
        title(ax1, sprintf('v(x,y) - Superficie 3D (t = %.4f)', n*dt));
        title(ax2, sprintf('v(x,y) - Vista superior (t = %.4f)', n*dt));
        drawnow;
    end
end

end % ---- fin script principal ----


% ===================== Operador Laplaciano en el disco ==================
% Discretización en malla polar (r,theta):
%   ΔU = U_rr + (1/r) U_r + (1/r^2) U_{θθ}
% Condiciones de contorno:
%   - Regularidad en r=0  (U_r(0,θ)=0)
%   - Neumann homogénea en r=R (U_r(R,θ)=0)
%   - Periodicidad en θ
function L = laplacian_neumann_disk(U, dr, dth, r)
    [Nr, Nt] = size(U);

    % --- Derivadas angulares periódicas ---
    Up = circshift(U, [0 -1]);   % θ + dθ
    Um = circshift(U, [0  1]);   % θ - dθ
    Utt = (Up - 2*U + Um) / (dth^2);

    % --- Vecinos radiales con celdas fantasma para Neumann ---
    Ujp = [U(2:Nr,:); U(Nr,:)];    % j+1, provisional
    Ujm = [U(1,:);    U(1:Nr-1,:)];% j-1, provisional

    % r=R (borde exterior): U_{Nr+1} = U_{Nr-1}  -> Ujp(Nr,:) = U(Nr-1,:)
    Ujp(Nr,:) = U(Nr-1,:);
    % r=0 (centro):         U_{0}    = U_{2}     -> Ujm(1,:) = U(2,:)
    Ujm(1,:)  = U(2,:);

    Urr = (Ujp - 2*U + Ujm) / (dr^2);
    Ur  = (Ujp - Ujm) / (2*dr);

    % Términos con 1/r y 1/r^2 (vectorizados por filas)
    invr   = 1./r;         invr(1) = 0;     % evitar división en r=0
    invr2  = 1./(r.^2);    invr2(1) = 0;

    L = Urr + (invr .* Ur) + (invr2 .* Utt);

    % Tratamiento especial en r=0:
    % (U_rr + (1/r)U_r)|_{r=0}  ≈  2*(U(2,:)-U(1,:))/dr^2
    L(1,:) = 2*(U(2,:) - U(1,:))/dr^2;   % y el término angular se anula en r=0
end
