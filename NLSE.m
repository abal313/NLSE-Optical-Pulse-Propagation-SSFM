%% ============================================================================
% Solving the Nonlinear Schrödinger Equation (NLSE) 
% using the Split-Step Fourier Method (SSFM)
%
% Nonlinear Schrödinger Equation:
% ∂A/∂z = -iβ₂/2 * ∂²A/∂t² - α/2 * A + iγ|A|²A
%
% Where:
% A(z,t): Envelope of the optical pulse
% z: Propagation distance
% t: Time
% β₂: Dispersion parameter
% α: Attenuation (loss) coefficient
% γ: Nonlinearity coefficient
%% ============================================================================

clear all; close all; clc;

%% ============================================================================
% 1. System Parameters Definition
%% ============================================================================

% Numerical Parameters
nt = 1024;           % Number of time points
nz = 500;            % Number of propagation steps
t_range = 40;        % Time window (ps)
zmax = 100;          % Total propagation distance (km)

% Grid and Numerical Steps
dt = t_range / nt;
dz = zmax / nz;
t = linspace(-t_range/2, t_range/2, nt);
z = linspace(0, zmax, nz);
f = (1/dt) * linspace(-0.5, 0.5-1/nt, nt);
omega = 2*pi*f;      % Angular frequency

% Fiber Parameters (at 1550 nm)
beta2_value = -20;          % Dispersion parameter (ps²/km)
gamma_value = 1.3;          % Nonlinearity coefficient (W⁻¹ km⁻¹)
alpha_loss = 0.0106;        % Attenuation coefficient (Np/km)

% Initial Pulse Parameters
T0 = 1.0;            % Pulse width (ps)
P0 = 1.0;            % Peak power (W)
chirp = 0;           % Chirp parameter

fprintf('\n');
fprintf('====================================================================\n');
fprintf('Solving NLSE using Split-Step Fourier Method (SSFM)\n');
fprintf('====================================================================\n\n');

fprintf('System Parameters:\n');
fprintf('  Time grid: %d points, range: ±%.1f ps, dt = %.4f ps\n', nt, t_range/2, dt);
fprintf('  Propagation: %d steps, total distance: %.0f km, dz = %.4f km\n', nz, zmax, dz);
fprintf('  β₂ = %.2f ps²/km (dispersion)\n', beta2_value);
fprintf('  γ = %.2f W⁻¹km⁻¹ (nonlinearity)\n', gamma_value);
fprintf('  α = %.4f Np/km (attenuation)\n', alpha_loss);
fprintf('  Initial pulse: T₀ = %.1f ps, P₀ = %.1f W\n\n', T0, P0);

%% ============================================================================
% 2. Initial Pulse Generation
%% ============================================================================

% Sech pulse (for fundamental soliton)
A_sech = sqrt(P0) * sech(t/T0) .* exp(1i*chirp*t.^2/2);

% Gaussian pulse
A_gaussian = sqrt(P0) * exp(-t.^2/(2*T0^2)) .* exp(1i*chirp*t.^2/2);

%% ============================================================================
% 3. Define Simulation Cases
%% ============================================================================

% Different cases to analyze effects separately
cases = struct();

% Case 1: Loss only
cases.loss_only = struct('alpha', alpha_loss, 'beta2', 0, 'gamma', 0, 'name', 'Loss_Only');

% Case 2: Dispersion only
cases.dispersion_only = struct('alpha', 0, 'beta2', beta2_value, 'gamma', 0, 'name', 'Dispersion_Only');

% Case 3: Nonlinearity only
cases.nonlinear_only = struct('alpha', 0, 'beta2', 0, 'gamma', gamma_value, 'name', 'Nonlinearity_Only');

% Case 4: Soliton (Dispersion + Nonlinearity, no loss)
cases.soliton = struct('alpha', 0, 'beta2', beta2_value, 'gamma', gamma_value, 'name', 'Soliton (No Loss)');

% Case 5: Realistic conditions (All effects combined)
cases.realistic = struct('alpha', alpha_loss, 'beta2', beta2_value, 'gamma', gamma_value, 'name', 'Realistic Fiber');

case_names = fieldnames(cases);
num_cases = length(case_names);

%% ============================================================================
% 4. Symmetric SSFM Implementation
%% ============================================================================

fprintf('Running SSFM simulations...\n');
fprintf('%-20s %15s %15s %15s\n', 'Case', 'Initial Power', 'Final Power', 'Loss (%)');
fprintf('-%-20s %15s %15s %15s\n', '-------------------', '---------------', '---------------', '---------------');

results = struct();

for case_idx = 1:num_cases
    case_name = case_names{case_idx};
    current_case = cases.(case_name);
    
    % Use Sech pulse for initial condition
    A = A_sech;
    
    % Arrays to store results
    A_results = zeros(nz, nt, 'like', A);
    P = zeros(nz, 1);
    
    A_results(1, :) = A;
    P(1) = sum(abs(A).^2) * dt;
    
    % SSFM Loop
    for step = 1:nz-1
        % Step 1: Half-dispersion step (Linear)
        if current_case.beta2 ~= 0
            A_f = fft(A);
            A_f = fftshift(A_f);
            disp_phase = 1i * current_case.beta2 * omega.^2 * (dz/2) / 2;
            A_f = A_f .* exp(disp_phase);
            A_f = ifftshift(A_f);
            A = ifft(A_f);
        end
        
        % Step 2: Loss (Half step)
        if current_case.alpha ~= 0
            A = A * exp(-current_case.alpha * dz / 2);
        end
        
        % Step 3: Nonlinear step (Time domain)
        if current_case.gamma ~= 0
            nl_phase = 1i * current_case.gamma * abs(A).^2 * dz;
            A = A .* exp(nl_phase);
        end
        
        % Step 4: Loss (Half step)
        if current_case.alpha ~= 0
            A = A * exp(-current_case.alpha * dz / 2);
        end
        
        % Step 5: Half-dispersion step (Linear)
        if current_case.beta2 ~= 0
            A_f = fft(A);
            A_f = fftshift(A_f);
            disp_phase = 1i * current_case.beta2 * omega.^2 * (dz/2) / 2;
            A_f = A_f .* exp(disp_phase);
            A_f = ifftshift(A_f);
            A = ifft(A_f);
        end
        
        A_results(step+1, :) = A;
        P(step+1) = sum(abs(A).^2) * dt;
    end
    
    % Save results
    results.(case_name).A = A_results;
    results.(case_name).P = P;
    results.(case_name).params = current_case;
    
    % Display summary
    power_loss = (1 - P(end)/P(1))*100;
    fprintf('%-20s %15.4f %15.4f %15.2f\n', case_name, P(1), P(end), power_loss);
end

fprintf('\n');

%% ============================================================================
% 5. Visualization - Power Evolution
%% ============================================================================
scrsz = get(groot, 'ScreenSize'); 
width = scrsz(3);
height = scrsz(4);
w_unit = width / 3;
h_val = height * 0.5; 
y_pos = (height - h_val) / 2;
figure('Name', 'Pulse & Power', 'Position', [1, y_pos, w_unit, h_val]);
subplot(2,3,1);
hold on;
for case_idx = 1:num_cases
    case_name = case_names{case_idx};
    plot(z, results.(case_name).P, 'LineWidth', 2.2, 'DisplayName', case_name);
end
xlabel('Propagation Distance (km)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Total Power', 'FontSize', 11, 'FontWeight', 'bold');
title('Power Evolution - All Cases', 'FontSize', 12, 'FontWeight', 'bold');
grid on; legend; xlim([0 100]);

% Pulse Intensity Plots - Initial vs Final
for plot_idx = 1:5
    case_name = case_names{plot_idx};
    A_results = results.(case_name).A;
    
    subplot(2,3,plot_idx+1);
    initial_intensity = abs(A_results(1, :)).^2;
    final_intensity = abs(A_results(end, :)).^2;
    
    plot(t, initial_intensity, 'b-', 'LineWidth', 2.2, 'DisplayName', 'Initial');
    hold on;
    plot(t, final_intensity, 'r--', 'LineWidth', 2.2, 'DisplayName', 'Final');
    
    xlabel('Time (ps)', 'FontSize', 10);
    ylabel('Intensity |A|²', 'FontSize', 10);
    title(strrep(case_name, '_', ' '), 'FontSize', 11, 'FontWeight', 'bold');    grid on; legend; xlim([-10 10]);
end

sgtitle('SSFM Results: Pulse Evolution and Power Conservation', 'FontSize', 13, 'FontWeight', 'bold');

%% ============================================================================
% 6. Spectral Analysis
%% ============================================================================

figure('Name', 'Spectral Evolution', 'Position', [w_unit + 1, y_pos, w_unit, h_val]);
for plot_idx = 1:5
    case_name = case_names{plot_idx};
    A_results = results.(case_name).A;
    
    subplot(2,3,plot_idx);
    
    % Spectrum at different distances
    z_indices = [1, round(nz/4), round(nz/2), round(3*nz/4), nz];
    colors = ['b', 'g', 'r', 'c', 'm'];
    
    for i = 1:length(z_indices)
        idx = z_indices(i);
        spectrum = abs(fftshift(fft(A_results(idx, :)))).^2;
        spectrum_db = 10*log10(spectrum/max(spectrum) + 1e-10);
        plot(fftshift(f), spectrum_db, 'Color', colors(i), 'LineWidth', 1.8, ...
            'DisplayName', sprintf('z=%.1f km', z(idx)));
        hold on;
    end
    
    xlabel('Frequency (THz)', 'FontSize', 9);
    ylabel('Spectrum (dB)', 'FontSize', 9);
    title(strrep(case_name, '_', ' '), 'FontSize', 11, 'FontWeight', 'bold');    grid on; legend('FontSize', 8); xlim([-0.5 0.5]); ylim([-60 5]);
end

sgtitle('Spectral Evolution During Propagation', 'FontSize', 13, 'FontWeight', 'bold');

%% ============================================================================
% 7. 2D Evolution Contour Plot
%% ============================================================================

figure('Name', '2D Evolution', 'Position', [(2 * w_unit) + 1, y_pos, w_unit, h_val]);
for plot_idx = 1:5
    case_name = case_names{plot_idx};
    A_results = results.(case_name).A;
    
    subplot(2,3,plot_idx);
    
    % Normalize for better visualization
    intensity = abs(A_results).^2;
    intensity_norm = intensity / max(intensity(:));
    
    contourf(z, t, intensity_norm', 20, 'LineColor', 'none');
    colorbar;
    
    xlabel('Distance (km)', 'FontSize', 9);
    ylabel('Time (ps)', 'FontSize', 9);
    title(strrep(case_name, '_', ' '), 'FontSize', 11, 'FontWeight', 'bold');    xlim([0 100]); ylim([-10 10]);
end

sgtitle('Pulse Intensity Evolution - 2D Contour Plot', 'FontSize', 13, 'FontWeight', 'bold');

%% ============================================================================
% 8. Important Parameters Calculation
%% ============================================================================

fprintf('\nKey Physical Parameters:\n');
fprintf('====================================================================\n\n');

% Dispersion and Nonlinear lengths
LD = T0^2 / abs(beta2_value);
LNL = 1 / (gamma_value * P0);

fprintf('Dispersion Length: LD = %.4f km\n', LD);
fprintf('Nonlinear Length: LNL = %.4f km\n', LNL);
fprintf('Soliton Order: N = sqrt(LD/LNL) = %.4f\n\n', sqrt(LD/LNL));

% Nonlinear and Dispersion phase
phi_NL = gamma_value * P0 * zmax;
phi_disp = beta2_value * (T0^2 / 2) * (1/T0^2) * zmax / 2;

fprintf('Maximum Nonlinear Phase: φ_NL = %.4f rad\n', phi_NL);
fprintf('Maximum Dispersion Phase: φ_disp = %.4f rad\n\n', phi_disp);

% Fundamental Soliton Power Calculation: P0 = T0^2 / (|β₂| * γ)
P0_soliton = T0^2 / (abs(beta2_value) * gamma_value);
fprintf('Power for Fundamental Soliton (N=1): P₀ = %.4f W\n', P0_soliton);
fprintf('Current Power: P₀ = %.4f W\n', P0);
fprintf('Soliton Number: N = sqrt(P₀/P₀_soliton) = %.4f\n\n', sqrt(P0/P0_soliton));

%% ============================================================================
% 9. Results Summary Table
%% ============================================================================

fprintf('\nPower Analysis Summary:\n');
fprintf('====================================================================\n');
fprintf('%-20s %15s %15s %15s\n', 'Case', 'P_initial', 'P_final', 'P_loss (%)');
fprintf('-%-20s %15s %15s %15s\n', '-------------------', '---------------', '---------------', '---------------');

for case_idx = 1:num_cases
    case_name = case_names{case_idx};
    P_vec = results.(case_name).P;
    P_initial = P_vec(1);
    P_final = P_vec(end);
    P_loss_percent = (1 - P_final/P_initial)*100;
    fprintf('%-20s %15.6f %15.6f %15.4f\n', case_name, P_initial, P_final, P_loss_percent);
end

fprintf('\n====================================================================\n');
fprintf('Simulation completed successfully!\n');
fprintf('====================================================================\n\n');