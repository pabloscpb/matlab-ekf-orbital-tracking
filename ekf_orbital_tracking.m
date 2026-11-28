clear; clc; close all;

%% Cargar datos del archivo Variables_Orbita.mat
load('Variables_Orbita.mat'); % Contiene tt, Cxy_true, zmed, σ2w, σ2v, GM

%% Definir constantes y variables iniciales
T = 0.0001;  % Paso de integración (h)
Tmed = 0.1;  % Periodo de muestreo (h)
num_steps = length(tt); % Número de iteraciones

% Estado inicial (posición en km, velocidad en km/h)
x_hat = [42164; 0; 0; 11068];

% Matriz de covarianza inicial P0 (incertidumbre en posición y velocidad)
P = diag([50, 50, 1, 1]);
I = eye(4);

% Matriz de ruido del proceso
E_w = diag([0, 0, sig2w, sig2w]);  
Q_t = E_w * T;

% Ruido de medición
R = sig2v;  

% Matriz de observación H (solo medimos distancia al centro)
H = @(x) sqrt(x(1)^2 + x(2)^2);  

% Jacobiano de la observación
H_jacobian = @(x) [x(1)/H(x), x(2)/H(x), 0, 0];

% Cantidad de pasos para una órbita completa
num_steps_pred = 24/T;

%% Inicializar almacenamiento de datos
x_est = zeros(4, num_steps);
r_est = zeros(1, num_steps);
r_true = sqrt(Cxy_true(:,1).^2 + Cxy_true(:,2).^2);
error_pos = zeros(1, num_steps);
error_est = zeros(1, num_steps); 

%% Bucle de EKF
for k = 1:num_steps_pred
    %% 1. Predicción del estado (Euler)
    r = sqrt(x_hat(1)^2 + x_hat(2)^2);
    accel_x = -GM * x_hat(1) / r^3;
    accel_y = -GM * x_hat(2) / r^3;

    x_hat_pred = x_hat + T * [x_hat(3); x_hat(4); accel_x; accel_y];

    %% 2. Jacobiano de f(x)
    G = [0 0 1 0;
         0 0 0 1;
         GM*(3*x_hat(1)^2 - r^2)/r^5, 3*GM*x_hat(1)*x_hat(2)/r^5, 0, 0;
         3*GM*x_hat(2)*x_hat(1)/r^5, GM*(3*x_hat(2)^2 - r^2)/r^5, 0, 0];

    F_t = I + G * T;

    %% 3. Predicción de la covarianza
    P_pred = F_t * P * F_t' + Q_t;

    %% 4. Corrección si toca medición
    if mod(k, Tmed/T) == 0
        z_k = zmed(k/1000);

        H_k = H_jacobian(x_hat_pred);
        S = H_k * P_pred * H_k' + R;
        K = P_pred * H_k' / S;

        x_hat = x_hat_pred + K * (z_k - H_k * x_hat_pred);
        P = (eye(4) - K * H_k) * P_pred;

        idx = k / 1000;
        x_est(:, idx) = x_hat;
        r_est(idx) = sqrt(x_hat(1)^2 + x_hat(2)^2);
        error_pos(idx) = sqrt((Cxy_true(idx, 1) - x_hat(1))^2 + (Cxy_true(idx, 2) - x_hat(2))^2);
        error_est(idx) = sqrt(P(1,1) + P(2,2)); 
    else
        x_hat = x_hat_pred;
        P = P_pred;
    end
end

%% Graficar resultados

% Órbitas
figure;
plot(Cxy_true(:,1), Cxy_true(:,2), 'g', 'LineWidth', 1.5); hold on;
plot(x_est(1,:), x_est(2,:), 'r', 'LineWidth', 1.5);
legend('Órbita Verdadera', 'Órbita Estimada');
xlabel('x (km)'); ylabel('y (km)');
title('Seguimiento de la Órbita con EKF');
grid on;

% Radios
figure;
plot(tt, r_true, 'g', 'LineWidth', 1.5); hold on;
plot(tt, r_est, 'r', 'LineWidth', 1.5);
plot(tt, zmed, 'b.', 'LineWidth', 1.5);
legend('Radio Verdadero', 'Radio Estimado', 'Radio Medido');
xlabel('Tiempo (h)'); ylabel('Radio (km)');
title('Comparación de Radios');
grid on;

% Error real
figure;
plot(tt, error_pos, 'k', 'LineWidth', 1.5);
xlabel('Tiempo (h)'); ylabel('Error (km)');
title('Error de Estimación en Posición');
grid on;

% Comparación: Error real vs estimado
figure;
plot(tt, error_pos, 'b', 'LineWidth', 1.5); hold on;
plot(tt, error_est, 'r-', 'LineWidth', 1.5);
legend('Error Real', 'Error Estimado');
xlabel('Tiempo (h)');
ylabel('Error en Posición (km)');
title('Comparación de Error Real vs. Error Estimado');
grid on;

%% Mostrar error medio
disp('Error medio de estimación de posición (real):');
disp(mean(error_pos));

disp('Error medio estimado por el filtro:');
disp(mean(error_est));

disp('Finalizado el seguimiento con EKF.');

%% Comparar desviación estándar del ruido de medida vs error en radio
desv_std_medida = std(zmed(:)-r_true(:));
error_radio = (r_true(:) - r_est(:));  
desv_std_error_radio = std(error_radio);  


fprintf('Desviación estándar del ruido de medida: %.4f km\n', desv_std_medida);
fprintf('Desviación estándar del error entre rk y r̂k: %.4f km\n', desv_std_error_radio);

