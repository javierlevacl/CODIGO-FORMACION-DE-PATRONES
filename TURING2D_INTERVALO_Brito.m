clear; clc; close all;

% Parámetros del dominio 1D
Lx = 800;  % Longitud del intervalo
Nx = 210;                     % Número de puntos
dx = Lx / (Nx - 1);           % Espaciado espacial

% Parámetros del sistema
alpha1 = 0.2;
alpha2 = 0.016381;
alpha3 = 0.58334;

dt = 1e-3;          % Paso temporal
Tend = 400;          % Tiempo total
steps = floor(Tend / dt);

% Coeficientes de difusión
dw = 7025;
dv = 140;

%Inicialización con ruido
w = 1 + 0.01 * randn(1, Nx);  % Ahora es un vector fila (1D)
v = 10 + 0.01 * randn(1, Nx);

% finiw = @(x) 0.032 + 0.01*0.0011*cos((10*pi*x)/800);
% finiv = @(x) 18.1281 + 0.01*(-1)*cos((10*pi*x)/800);
% 
% for i=1:Nx
% w(i) = finiw((i-1)*dx);
% v(i) = finiv((i-1)*dx);
% end

% Tiempos específicos para pausar
pause_times = [10, 200]; % Tiempos en segundos
pause_steps = round(pause_times / dt); % Convertir a pasos

% Operador de Laplace 1D (segunda derivada discreta)
LAPL = [1 -2 1] / dx^2;       % Kernel 1D para derivada segunda

% Malla para visualización
x = linspace(0, Lx, Nx);

% Bucle de simulación
for n = 1:steps
    % Difusión (convolución 1D)
    Lw = conv(w, LAPL, 'same');
    Lv = conv(v, LAPL, 'same');
    
    % Términos de reacción (mismos que en 2D)
    fw = alpha1 - w - alpha2 * w .* v.^2 ./ (1 + w);
    fv = w .* v.^2 ./ (1 + w) - alpha3 * v ./ (1 + w);
    
    % Paso de Euler
    w = w + dt * (dw * Lw + fw);
    v = v + dt * (dv * Lv + fv);
    
    % Condiciones de Neumann (reflejo en los bordes)
    w(1) = w(2);           % Extremo izquierdo
    w(end) = w(end-1);      % Extremo derecho
    v(1) = v(2);
    v(end) = v(end-1);

% Verificar si es tiempo de pausar
    current_time = n * dt;
    if ismember(current_time, pause_times)
        fprintf('\n=== PAUSA en t = %.2f segundos ===\n', current_time);
        fprintf('Puedes guardar las imágenes manualmente ahora.\n');
        fprintf('Presiona cualquier tecla y luego Enter para continuar...\n');
        pause; % Pausa la ejecución
        fprintf('Continuando simulación...\n\n');
    end

%     figure(1)
% if mod(n, 100) == 0
%     plot(x, w, 'b', LineWidth=2);
%     title(sprintf('Concentración de Recurso Hídrico en el tiempo: %.2f', n*dt));
%     xlabel('$x$', 'Interpreter', 'latex', 'FontSize', 16);
%     ylabel('Concentración w', 'FontSize', 16);
%     legend('w (Recurso Hídrico)');
%     drawnow;
% end

      % figure(2)
      % if mod(n, 100) == 0
      %     plot(x, v, 'g',LineWidth=2);
      %     title(sprintf('Concentración de Biomasa Vegetal en el tiempo: %.2f', n*dt));
      %     xlabel('$x$', 'Interpreter', 'latex', 'FontSize', 15);
      %     ylabel('$v(x,t)$', 'Interpreter', 'latex', 'FontSize', 15);
      %     %ylabel('Concentración v', 'FontSize', 15);
      %     legend('v (Biomasa Vegetal)');
      %     drawnow;
      % end


        %figure(3)
       if mod(n, 100) == 0
    % Colormap personalizado: azul fuerte (arriba) -> marrón oscuro (abajo)
    customMap = [...
        0.3  0.7  1.0;   % Azul fuerte (parte superior)
        0.8  0.6  0.4     % Marrón oscuro (parte inferior)
    ];
    customMap = interp1([1, 2], customMap, linspace(1, 2, 256));

    subplot(1,2,1)
    mesh(meshgrid(w, v));
    title(sprintf('Concentración de Recurso Hídrico en el tiempo: %.2f', n*dt));
    colormap(gca, flipud(customMap)); % flipud para invertir el orden
    colorbar;

    subplot(1,2,2)
    imagesc(meshgrid(w, v));
    title(sprintf('Concentración de Recurso Hídrico en el tiempo: %.2f', n*dt));
    colormap(gca, flipud(customMap)); % flipud para invertir el orden
    colorbar;

    drawnow;
end
% 
%         figure(4)
%  if mod(n, 100) == 0
%     subplot(1,2,1)
%     mesh(meshgrid(v));
%     title(sprintf('Concentración de Biomasa vegetal en el tiempo: %.2f', n*dt));
%     % Colormap personalizado de marrón claro a verde
%     customMap = [...
%         205 133 63;  % Marrón claro
%         0 128 0      % Verde
%     ] / 255;
%     colormap(gca, interp1([1,2], customMap, linspace(1,2,256)));
% 
%     colorbar;
% 
%     subplot(1,2,2)
%     imagesc(meshgrid(v));
%     title(sprintf('Concentración de Biomasa vegetal en el tiempo: %.2f', n*dt));
% 
%     % Colormap personalizado de marrón claro a verde
%     customMap = [...
%         205 133 63;  % Marrón claro
%         0 128 0      % Verde
%     ] / 255;
%     colormap(gca, interp1([1,2], customMap, linspace(1,2,256)));
% 
%     colorbar;
%     drawnow;
% end
end

