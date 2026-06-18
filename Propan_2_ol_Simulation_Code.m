%  PROPAN-2-OL VAPOR DIFFUSION IN AIR — Stefan Tube Experiment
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
%  Run conditions: 60 °C and 75 °C water-bath temperatures.
%  Units throughout: SI (Pa, m, kg, mol, s) unless noted.

clear; clc; close all;

%  PHYSICAL CONSTANTS AND LIQUID PROPERTIES
P_atm = 101325;          % Atmospheric pressure [Pa]
R     = 8.314;           % Universal gas constant [J / (mol·K)]
MW_A  = 0.06010;         % Molar mass of propan-2-ol [kg/mol]
rho_L = 786;             % Liquid density of propan-2-ol [kg/m³]

% Antoine equation constants for propan-2-ol (isopropanol).
% Formula: log10(P_sat / bar) = A − B / (T/K + C)
A_ant =  5.26689;
B_ant = 1590.252;
C_ant =  -50.174;

%  EXPERIMENTAL CONDITIONS — two temperature runs
T_set  = [333.15, 348.15];   % Bath temperatures [K] → 60 °C, 75 °C
L0_set = [0.11408, 0.11344]; % Initial tube depth (surface→top) [m]

% Darken self-diffusion coefficients for each temperature run [m²/s].
% D_A* = self-diffusivity of propan-2-ol vapour
% D_B* = self-diffusivity of air
% Note: propan-2-ol has lower volatility than acetone, so the Darken
% correction is smaller — the two models will sit closer together.
DA_set = [0.70e-5, 0.80e-5];
DB_set = [1.00e-5, 1.10e-5];

%  EXPERIMENTAL OBSERVATIONS
%  t_exp    : stopwatch times [s]
%  drop_exp : measured drop in liquid level (x₀ − x) [cm]
t_exp = { [0, 600, 1200, 1800, 2400, 3000], ...
          [0, 600, 1200, 1800, 2400, 3000] };

drop_exp = { [0, 0.058, 0.108, 0.158, 0.211, 0.267], ...
             [0, 0.105, 0.196, 0.306, 0.394, 0.494] }; % [cm]

titles = {"Propan-2-ol at 60°C", "Propan-2-ol at 75°C"};

%  FIGURE SETUP
figure('Name', 'Propan-2-ol', 'Color', 'w', 'Position', [200 200 1200 500]);

%  MAIN LOOP — runs once for 60 °C (k=1) and once for 75 °C (k=2)
for k = 1:2

    % --- Step 0: Basic thermodynamic quantities for this temperature ---

    T  = T_set(k);
    L0 = L0_set(k);
    c  = P_atm / (R * T);          % Total molar concentration [mol/m³]

    % Saturation vapor pressure from Antoine equation [Pa]
    P_sat = 10^(A_ant - (B_ant / (T + C_ant))) * 1e5;

    % Mole fraction of propan-2-ol vapour at the liquid surface
    y_A0 = min(P_sat / P_atm, 0.95);

    % Molar concentrations
    C_A  = y_A0 * c;                % Propan-2-ol at interface [mol/m³]
    C_B  = c;                       % Total (= pure air at top) [mol/m³]
    C_Bi = c - C_A;                 % Air at interface [mol/m³]

    % Log-mean air concentration (Stefan flow correction)
    C_BM = (C_B - C_Bi) / log(C_B / max(C_Bi, 1e-10));

    %  PART 1 — BACK-CALCULATE D_AB FROM THE EXPERIMENT
    %  Integrated Stefan equation slope method:
    %    Y = θ/(x−x₀)   vs   X = (x−x₀)
    %    Slope S → D_AB = ρ_L / (M_A · C_A · C_BM · S)

    t_data  = t_exp{k};
    drop_m  = drop_exp{k} / 100;       % cm → m

    x       = L0 - drop_m;
    delta   = L0 - x;
    delta(delta == 0) = 1e-6;

    Y = t_data ./ delta;
    X = delta;

    p_fit = polyfit(X, Y, 1);
    S     = p_fit(1);

    D_AB_exp = rho_L / (MW_A * C_A * C_BM * S);

    fprintf('\n%s\n', titles{k});
    fprintf('  Experimental D_AB (Stefan)  = %.4e  m²/s\n', D_AB_exp);

    %  PART 2 — STEFAN MODEL FORWARD SIMULATION
    %  dL/dt = (D_AB · M_A · c · C_A) / (ρ_L · C_BM · L)

    dt = 10;
    ts = 0:dt:3000;
    n  = length(ts);

    Lc    = zeros(1, n);
    Lc(1) = L0;

    for i = 1:n-1
        rate    = (D_AB_exp * MW_A * c * C_A) / (rho_L * C_BM * Lc(i));
        Lc(i+1) = Lc(i) + rate * dt;
    end

    drop_stefan = (Lc - L0) * 100;     % m → cm

    %  PART 3 — DARKEN MODEL (Maxwell-Stefan BVP)
    %
    %  For propan-2-ol the Darken correction is expected to be small
    %  because:
    %    • Lower vapor pressure → smaller y_A0 → weaker composition gradient
    %    • D_A* and D_B* are closer in magnitude than for acetone
    %  This acts as a useful negative control — if Darken ≈ Stefan here
    %  but Darken > Stefan for acetone, that validates our theory.

    DA = DA_set(k);
    DB = DB_set(k);

    Ld    = zeros(1, n);
    Ld(1) = L0;

    for i = 1:n-1
        try
            zm = linspace(0, Ld(i), 50);

            % Warm-start BVP with the Stefan flux
            Ng = (D_AB_exp * c / Ld(i)) * log(1 / (1 - y_A0));

            solinit = bvpinit(zm, @(z) y_A0 * (1 - z/Ld(i)), Ng);

            sol = bvp4c(@(z, y, p) dode(z, y, p, c, DA, DB), ...
                        @(a, b, p) dbc(a, b, p, y_A0), solinit);

            flux = sol.parameters;

            Ld(i+1) = Ld(i) + flux * (MW_A / rho_L) * dt;

        catch
            Ld(i+1) = Ld(i);
        end
    end

    drop_darken = (Ld - L0) * 100;     % m → cm

    %  PLOTTING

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

    %  RMSE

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

% Maxwell-Stefan ODE with Darken composition-dependent diffusivity
function dydz = dode(~, y, p, c, DA, DB)
    yA = min(max(y(1), 1e-6), 0.999);
    D  = (1 - yA)*DA + yA*DB;
    dydz = -(p(1) * (1 - yA)) / (c * D);
end

% BVP boundary conditions
function res = dbc(ya, yb, ~, y0)
    res = [ya(1) - y0;   % surface: y_A = y_A0
           yb(1)];       % top:     y_A = 0
end

