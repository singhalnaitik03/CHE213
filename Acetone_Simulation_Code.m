
%  ACETONE VAPOR DIFFUSION IN AIR — Stefan Tube Experiment
%  CHE213 Innovation Project | Group 04
%
%  What this script does :
%    1. Takes the experimental (time, drop) readings and back-calculates
%       the diffusion coefficient D_AB using the classical Stefan formula.
%    2. Uses that D_AB to simulate the Stefan model forward in time.
%    3. Solves the Maxwell-Stefan boundary-value problem with the Darken
%       model (composition-dependent diffusivity) and simulates that too.
%    4. Overlays everything on one plot per temperature — experiment,
%       Stefan prediction, and Darken prediction — and prints RMSE.
%
%  Run conditions: 35 °C and 45 °C water-bath temperatures.
%  Units throughout: SI (Pa, m, kg, mol, s).

clear; clc; close all;

%  PHYSICAL CONSTANTS AND LIQUID PROPERTIES
P_atm = 101325;          % Atmospheric pressure [Pa]
R     = 8.314;           % Universal gas constant [J / (mol·K)]
MW_A  = 0.05808;         % Molar mass of acetone [kg/mol]
rho_L = 784;             % Liquid density of acetone [kg/m³]

% Antoine equation constants for acetone.
% Formula: log10(P_sat / bar) = A − B / (T/K + C)
% Source: standard Antoine table for acetone (Kelvin form)
A_ant =  4.42448;
B_ant = 1312.253;
C_ant =  -32.445;

%  EXPERIMENTAL CONDITIONS — two temperature runs
T_set  = [308.15, 318.15];   % Bath temperatures [K] → 35 °C, 45 °C
L0_set = [0.08310, 0.08666]; % Initial tube depth (surface→top) [m]

% Darken self-diffusion coefficients for each temperature run [m²/s].
% D_A* = self-diffusivity of acetone vapour
% D_B* = self-diffusivity of air
% These are tuning parameters — adjust them to improve the Darken fit.
DA_set = [0.40e-5, 0.50e-5];
DB_set = [2.00e-5, 2.50e-5];

%  EXPERIMENTAL OBSERVATIONS
%  t_exp : stopwatch times [s]
%  drop_exp : measured drop in liquid level (x₀ − x) [cm]
t_exp = { [0, 600, 1200, 1800, 2400, 3000], ...
          [0, 600, 1200, 1800, 2400, 3000] };

drop_exp = { [0, 0.010, 0.012, 0.041, 0.060, 0.062], ...
             [0, 0.017, 0.066, 0.074, 0.116, 0.136] }; % [cm]

titles = {"Acetone at 35°C", "Acetone at 45°C"};

%  FIGURE SETUP — side-by-side subplots, one per temperature
figure('Color', 'w', 'Position', [100 100 1200 500]);

%  MAIN LOOP — runs once for 35 °C (k=1) and once for 45 °C (k=2)
for k = 1:2

    % --- Step 0: Basic thermodynamic quantities for this temperature ---

    T  = T_set(k);
    L0 = L0_set(k);
    c  = P_atm / (R * T);          % Total molar concentration [mol/m³]

    % Saturation vapor pressure from Antoine equation [Pa]
    P_sat = 10^(A_ant - (B_ant / (T + C_ant))) * 1e5;

    % Mole fraction of acetone vapour at the liquid surface
    % (assumes vapour-liquid equilibrium at the interface)
    y_A0 = min(P_sat / P_atm, 0.95);   % cap at 0.95 for numerical safety

    % Molar concentrations needed for the Stefan flux formula
    C_A  = y_A0 * c;                    % Acetone at interface [mol/m³]
    C_B  = c;                           % Total (= air at tube top) [mol/m³]
    C_Bi = c - C_A;                     % Air at interface [mol/m³]

    % Log-mean air concentration — accounts for the bulk-flow (Stefan flow)
    % correction. If C_Bi ≈ C_B the log-mean ≈ their arithmetic mean.
    C_BM = (C_B - C_Bi) / log(C_B / max(C_Bi, 1e-10));

    %  PART 1 — BACK-CALCULATE D_AB FROM THE EXPERIMENT
    %  Theory: integrate the Stefan flux over time to get
    %    θ/(x − x₀) = [ρ_L · C_BM / (2 · M_A · C_A · D_AB)] · (x − x₀) + intercept
    %  So plot θ/(x−x₀) vs (x−x₀); the slope S gives D_AB.

    t_data   = t_exp{k};
    drop_m   = drop_exp{k} / 100;       % cm → m

    x        = L0 - drop_m;             % actual liquid depth at each time
    delta    = L0 - x;                  % = drop in m  (same as drop_m)

    % Avoid divide-by-zero at t = 0
    delta(delta == 0) = 1e-6;

    % Build the linear regression arrays
    Y = t_data ./ delta;                % θ / (x − x₀)  [s/m]
    X = delta;                          % (x − x₀)       [m]

    p_fit = polyfit(X, Y, 1);          % linear fit: Y = S·X + intercept
    S     = p_fit(1);                   % slope [s/m²]

    % D_AB from slope (rearranged from the Stefan integrated equation)
    D_AB_exp = rho_L / (MW_A * C_A * C_BM * S);

    fprintf('\n%s\n', titles{k});
    fprintf('  Experimental D_AB (Stefan)  = %.4e  m²/s\n', D_AB_exp);

    %  PART 2 — STEFAN MODEL FORWARD SIMULATION
    %  Governing ODE:  dL/dt = (D_AB · M_A · c · C_A) / (ρ_L · C_BM · L)
    %  Integrated with a simple Euler step (dt = 10 s is small enough).

    dt = 10;
    ts = 0:dt:3000;             % time array [s]
    n  = length(ts);

    Lc    = zeros(1, n);
    Lc(1) = L0;                 % start at initial depth

    for i = 1:n-1
        % Rate of liquid-level drop [m/s] — Stefan flux expression
        rate     = (D_AB_exp * MW_A * c * C_A) / (rho_L * C_BM * Lc(i));
        Lc(i+1)  = Lc(i) + rate * dt;
    end

    drop_stefan = (Lc - L0) * 100;      % convert m → cm for plotting

    %  PART 3 — DARKEN MODEL (Maxwell-Stefan BVP)
    %
    %  Key difference from the Stefan model:
    %    Instead of using a single constant D_AB, the Darken equation
    %    makes diffusivity depend on local composition:
    %       D_AB(y_A) = (1 − y_A)·D_A* + y_A·D_B*
    %
    %  This turns the spatial problem into a boundary-value problem (BVP)
    %  because we know y_A at both ends of the tube but NOT the flux N_A:
    %    y_A(z=0)  = y_A0   (vapour-liquid equilibrium at surface)
    %    y_A(z=L)  = 0      (fan sweeps vapour away at top)
    %
    %  bvp4c finds the flux N_A that satisfies both boundary conditions,
    %  then we use that flux to advance L with the same Euler step.

    DA = DA_set(k);
    DB = DB_set(k);

    Ld    = zeros(1, n);
    Ld(1) = L0;

    for i = 1:n-1
        try
            zm = linspace(0, Ld(i), 50);    % spatial mesh inside the tube

            % Initial guess for the unknown flux N_A.
            % We use the analytical Stefan result as a warm start — this
            % dramatically helps bvp4c converge on the first iteration.
            Ng = (D_AB_exp * c / Ld(i)) * log(1 / (1 - y_A0));

            % Initial profile guess: linear drop from y_A0 to 0
            solinit = bvpinit(zm, @(z) y_A0 * (1 - z/Ld(i)), Ng);

            % Solve the BVP. The ODE and BC functions are defined below.
            sol = bvp4c(@(z, y, p) dode(z, y, p, c, DA, DB), ...
                        @(a, b, p) dbc(a, b, p, y_A0), solinit);

            flux = sol.parameters;          % N_A [mol/(m²·s)]

            % Advance liquid level using pseudo-steady-state assumption
            Ld(i+1) = Ld(i) + flux * (MW_A / rho_L) * dt;

        catch
            % If the BVP solver fails (rare), hold the level unchanged
            % so the simulation doesn't crash.
            Ld(i+1) = Ld(i);
        end
    end

    drop_darken = (Ld - L0) * 100;      % m → cm

    %  PLOTTING — three curves on the same axes

    subplot(1, 2, k); hold on;

    plot(ts/60, drop_stefan, 'b--', 'LineWidth', 2, ...
        'DisplayName', 'Stefan Model');

    plot(ts/60, drop_darken, 'r-',  'LineWidth', 2, ...
        'DisplayName', 'Darken Model');

    plot(t_exp{k}/60, drop_exp{k}, 'ko', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 7, ...
        'DisplayName', 'Experiment');

    xlabel('Time (min)', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel('Drop (cm)',  'FontSize', 11, 'FontWeight', 'bold');
    title(titles{k}, 'FontSize', 13);
    legend('Location', 'northwest');
    set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
    grid on; hold off;

    %  RMSE — tell numerically which model is closer to the data
    %  A lower RMSE = better fit.

    interp_stef = interp1(ts, drop_stefan, t_exp{k});
    interp_dark = interp1(ts, drop_darken, t_exp{k});

    rmse_stef = sqrt(mean((drop_exp{k} - interp_stef).^2));
    rmse_dark = sqrt(mean((drop_exp{k} - interp_dark).^2));

    fprintf('  Stefan RMSE = %.4f  cm\n', rmse_stef);
    fprintf('  Darken RMSE = %.4f  cm\n', rmse_dark);

    if rmse_dark < rmse_stef
        fprintf('  → Darken model fits better by %.1f%%\n', ...
            (rmse_stef - rmse_dark)/rmse_stef * 100);
    end

end

%  LOCAL FUNCTIONS
%  These must sit at the bottom of the script file in MATLAB.

% --- Maxwell-Stefan ODE with Darken diffusivity ---
% dy_A/dz = −N_A · (1 − y_A) / (c · D_AB)
% where D_AB = (1−y_A)·D_A* + y_A·D_B*  (Darken mixing rule)
function dydz = dode(~, y, p, c, DA, DB)
    yA = min(max(y(1), 1e-6), 0.999);   % clamp to physical range
    D  = (1 - yA)*DA + yA*DB;           % composition-dependent diffusivity
    dydz = -(p(1) * (1 - yA)) / (c * D);
end

% --- Boundary conditions for bvp4c ---
% Residual at the liquid surface (z = 0): y_A = y_A0
% Residual at the tube top    (z = L): y_A = 0  (fan removes vapour)
function res = dbc(ya, yb, ~, y0)
    res = [ya(1) - y0;   % bottom BC
           yb(1)];       % top BC  (= yb(1) − 0)
end

