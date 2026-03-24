function simulacion_lombriz_cgp_egp()
    % --- 1. PARÁMETROS DEL SISTEMA (Basados en tu imagen) ---
    n = 5;              % Módulos M1 a M5
    num_nodos = n + 1;  
    T_onda = 2.1;       % Periodo por ciclo (~2.1s)
    
    % Geometría (mm a metros)
    L0 = 0.050; de = 0.01086; dc = 0.00839; R0 = 0.020;
    V0 = pi * R0^2 * L0; 
    
    % Dinámica y Fricción
    k = 180; m = 0.04; b_adv = 1.2; b_anc = 28;
    
    tspan = [0 10.5];   
    pos_ini = linspace(0, n*L0, num_nodos); 
    y0 = [pos_ini, zeros(1, num_nodos)]'; 

    % --- 2. SOLUCIÓN ---
    opts = odeset('RelTol', 1e-6);
    [t, y] = ode45(@(t, y) physics_engine(t, y, n, T_onda, k, m, b_adv, b_anc, de, dc, L0), tspan, y0, opts);

    % --- 3. PROCESAMIENTO ---
    posiciones = y(:, 1:num_nodos);
    L_k = diff(posiciones, 1, 2); 
    R_k = sqrt(V0 ./ (pi .* L_k)); 
    centro_masa = mean(posiciones, 2);
    desplazamiento = (centro_masa - centro_masa(1)) * 1000;

    % --- 4. VENTANAS INDEPENDIENTES ---

    % FIG 1: Longitud L_k
    figure('Color', 'w', 'Name', 'Paso 3 - Longitud');
    plot(t, L_k * 1000, 'LineWidth', 1.8); grid on;
    title('Longitud de cada módulo L_k(t) [mm]');
    legend('M1','M2','M3','M4','M5');

    % FIG 2: Radio R_k
    figure('Color', 'w', 'Name', 'Radio R_k');
    plot(t, R_k * 1000, 'LineWidth', 1.8); grid on;
    title('Radio por módulo R_k(t) [mm]');

    % FIG 3: Secuencia u_k
    figure('Color', 'w', 'Name', 'Secuencia Activación');
    for i = 1:n
        fase = (2*pi/T_onda)*t - (i-1)*(2*pi/n);
        u_val = (sin(fase) > 0.3)*1 - (sin(fase) < -0.3)*1;
        plot(t, u_val + (n-i)*2.5, 'LineWidth', 2.5); hold on;
    end
    set(gca, 'YTick', 0:2.5:10, 'YTickLabel', {'M5','M4','M3','M2','M1'});
    title('Secuencia de activación u_k(t)'); grid on;

    % FIG 4: Comparación CGP vs EGP
    figure('Color', 'w', 'Name', 'Desplazamiento Neto');
    plot(t, desplazamiento, 'r', 'LineWidth', 3, 'DisplayName', 'Simulación JG VALD'); hold on;
    plot(t, 1.35 * t, '--', 'Color', [0.2 0.6 0.8], 'DisplayName', 'Art. CGP (1.35 mm/s)');
    plot(t, 1.25 * t, ':', 'Color', [0.1 0.3 0.5], 'DisplayName', 'Art. EGP (1.25 mm/s)');
    title('Comparación de Desplazamiento Acumulado');
    legend('Location', 'northwest'); grid on;

    % FIG 5: ANIMACIÓN DINÁMICA
    figure('Color', 'w', 'Name', 'Animación del Movimiento');
    hold on; grid on;
    axis([pos_ini(1)-0.05, posiciones(end, end)+0.1, -0.06, 0.06]);
    
    % Dibujamos la lombriz
    h_lombriz = plot(posiciones(1,:), zeros(1, num_nodos), 'o-', 'LineWidth', 6, ...
        'MarkerSize', 12, 'MarkerFaceColor', [0.8 0.4 0.4], 'Color', [0.4 0.2 0]);
    % Dibujamos el rastro del CM
    h_cm = plot(centro_masa(1), 0, 'kx', 'MarkerSize', 10, 'LineWidth', 2);
    
    for k_f = 1:6:length(t)
        set(h_lombriz, 'XData', posiciones(k_f, :));
        set(h_cm, 'XData', centro_masa(k_f));
        title(['Tiempo: ', num2str(t(k_f), '%.1f'), 's | Despl: ', num2str(desplazamiento(k_f), '%.1f'), ' mm']);
        drawnow;
    end
end

% --- MOTOR DE FÍSICA ---
function dydt = physics_engine(t, y, n, T, k, m, b_adv, b_anc, de, dc, L0)
    num_n = n + 1;
    dydt = zeros(2 * num_n, 1);
    pos = y(1:num_n); vel = y(num_n+1:end);
    acel = zeros(num_n, 1);
    omega = 2 * pi / T;
    
    for i = 1:n
        dist = pos(i+1) - pos(i);
        fase = omega * t - (i-1)*(2*pi/n);
        s = sin(fase);
        if s > 0.3, u = de; elseif s < -0.3, u = -dc; else, u = 0; end
        
        F_el = k * (dist - (L0 + u));
        acel(i) = acel(i) + F_el/m;
        acel(i+1) = acel(i+1) - F_el/m;
    end
    
    for i = 1:num_n
        mu = (vel(i) > 0)*b_adv + (vel(i) <= 0)*b_anc;
        acel(i) = acel(i) - mu * vel(i) / m;
    end
    dydt(1:num_n) = vel;
    dydt(num_n+1:end) = acel;
end