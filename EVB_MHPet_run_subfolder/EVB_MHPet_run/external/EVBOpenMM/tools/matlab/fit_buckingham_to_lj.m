% fit_buckingham_to_lj.m
% Ajusta un potencial de Buckingham per aproximar un potencial Lennard-Jones
% imposant el mateix minim (mateixa posicio i mateixa energia).
%
% Buckingham: U_B(r) = A * exp(-B*r) - C / r^6
% Lennard-Jones: U_LJ(r) = 4*epsilon*((sigma/r)^12 - (sigma/r)^6)
%
% El script:
% 1) Defineix epsilon i sigma.
% 2) Genera una malla de distancies r.
% 3) Imposa U_B(r0) = U_LJ(r0) = -epsilon i dU_B/dr(r0) = 0, amb r0 = 2^(1/6)*sigma.
% 4) Ajusta nomes la forma restant (1 parametre lliure) minimitzant l'error.
% 5) Mostra parametres i error.
% 6) Dibuixa U_LJ, U_B i la diferencia.

clear;
clc;
close all;

%% Parametres LJ (pots canviar-los)
epsilon = 0.20;    % energia (p. ex. kcal/mol o kJ/mol)
sigma   = 3.40;    % distancia (p. ex. Angstrom)

%% Rang de distancies
r_min = 0.85 * sigma;
r_max = 3.00 * sigma;
n_pts = 700;
r = linspace(r_min, r_max, n_pts).';

u_lj = lj_potential(r, epsilon, sigma);

%% Minima LJ a imposar al Buckingham
r0 = 2^(1/6) * sigma;

% Pesos: dona una mica mes de pes prop del minim de LJ
weights = 0.4 + 0.6 * exp(-((r - r0) / (0.35 * sigma)).^2);

% Parametritzacio:
%   B*r0 = 6 + exp(theta)   => B > 6/r0
% i llavors A i C es calculen analyticament per imposar:
%   U_B(r0) = -epsilon
%   dU_B/dr (r0) = 0
x0 = (19 + sqrt(73)) / 2;      % valor inicial de B*r0 (historic del fit lliure)
theta0 = log(x0 - 6);

objective = @(theta) weighted_rmse_locked_minimum(theta, r, u_lj, weights, r0, epsilon);

opts = optimset( ...
    'Display', 'off', ...
    'MaxFunEvals', 2e4, ...
    'MaxIter', 2e4, ...
    'TolX', 1e-10, ...
    'TolFun', 1e-12);

[theta_opt, fval, exitflag, output] = fminsearch(objective, theta0, opts);

[A, B, C] = buckingham_params_from_theta(theta_opt, r0, epsilon);

u_buck = buckingham_potential(r, A, B, C);
err = u_buck - u_lj;
rmse = sqrt(mean(err.^2));
mae = mean(abs(err));
max_abs_err = max(abs(err));

% Comprovacions de la restriccio del minim imposat
u0_lj = lj_potential(r0, epsilon, sigma);
u0_buck = buckingham_potential(r0, A, B, C);
dudr0_buck = -A * B * exp(-B * r0) + 6 * C / (r0^7);

%% Resultats
fprintf('\n=== Fit Buckingham -> Lennard-Jones ===\n');
fprintf('epsilon = %.8g\n', epsilon);
fprintf('sigma   = %.8g\n', sigma);
fprintf('r0 (minim LJ) = %.12g\n', r0);
fprintf('\nParametres Buckingham ajustats:\n');
fprintf('A = %.12g\n', A);
fprintf('B = %.12g\n', B);
fprintf('C = %.12g\n', C);
fprintf('\nRestriccions al minim (imposades):\n');
fprintf('U_LJ(r0)          = %.12g\n', u0_lj);
fprintf('U_Buck(r0)        = %.12g\n', u0_buck);
fprintf('dU_Buck/dr (r0)   = %.12e\n', dudr0_buck);
fprintf('\nErrors sobre el rang [%.4g, %.4g]:\n', r_min, r_max);
fprintf('RMSE      = %.8e\n', rmse);
fprintf('MAE       = %.8e\n', mae);
fprintf('Max |err| = %.8e\n', max_abs_err);
fprintf('fminsearch exitflag = %d (iter: %d, funcCount: %d)\n', ...
    exitflag, output.iterations, output.funcCount);
fprintf('Valor objectiu final = %.8e\n\n', fval);

%% Grafiques
figure('Color', 'w', 'Position', [100, 100, 900, 650]);

subplot(2,1,1);
plot(r, u_lj, 'k-', 'LineWidth', 2); hold on;
plot(r, u_buck, 'r--', 'LineWidth', 2);
grid on;
xlabel('r');
ylabel('U(r)');
title('Lennard-Jones vs Buckingham ajustat');
legend('Lennard-Jones', 'Buckingham ajustat', 'Location', 'best');

subplot(2,1,2);
plot(r, err, 'b-', 'LineWidth', 1.8);
grid on;
xlabel('r');
ylabel('\DeltaU = U_{Buck} - U_{LJ}');
title(sprintf('Error del fit (RMSE = %.3e)', rmse));

%% Desa figura a tools/figures
script_path = mfilename('fullpath');
script_dir = fileparts(script_path);            % .../tools/matlab
tools_dir = fileparts(script_dir);              % .../tools
figures_dir = fullfile(tools_dir, 'figures');   % .../tools/figures

if ~exist(figures_dir, 'dir')
    mkdir(figures_dir);
end

out_png = fullfile(figures_dir, 'buckingham_vs_lj_fit.png');
if exist('exportgraphics', 'file')
    exportgraphics(gcf, out_png, 'Resolution', 300);
else
    saveas(gcf, out_png);
end

fprintf('Figura guardada a: %s\n', out_png);

%% Funcions locals
function u = lj_potential(r, epsilon, sigma)
    sr6 = (sigma ./ r).^6;
    u = 4 * epsilon * (sr6.^2 - sr6);
end

function u = buckingham_potential(r, A, B, C)
    u = A .* exp(-B .* r) - C ./ (r.^6);
end

function [A, B, C] = buckingham_params_from_theta(theta, r0, epsilon)
    % B*r0 = 6 + exp(theta) imposa B > 6/r0
    x = 6 + exp(theta);   % x = B*r0
    B = x / r0;

    % Matching analitic al minim:
    %   U_B(r0) = -epsilon
    %   dU_B/dr(r0) = 0
    A = (6 * epsilon * exp(x)) / (x - 6);
    C = (epsilon * x * r0^6) / (x - 6);
end

function wrmse = weighted_rmse_locked_minimum(theta, r, u_target, w, r0, epsilon)
    [A, B, C] = buckingham_params_from_theta(theta, r0, epsilon);
    u_model = buckingham_potential(r, A, B, C);
    wrmse = sqrt(mean((w .* (u_model - u_target)).^2));
end
