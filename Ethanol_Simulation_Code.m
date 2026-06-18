%  ETHANOL VAPOR DIFFUSION IN AIR — Stefan Tube Experiment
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
%  Run conditions: 55 °C and 70 °C water-bath temperatures.
%  Units throughout: SI (Pa, m, kg, mol, s) unless noted.

clear; clc; close all;

%  PHYSICAL CONSTANTS AND LIQUID PROPERTIES
P_atm = 101325;          % Atmospheric pressure [Pa]
R     = 8.314;           % Universal gas constant [J / (mol·K)]
MW_A  = 0.04607;         % Molar mass of ethanol [kg/mol]
rho_L = 789;             % Liquid density of ethanol [kg/m³]

% Antoine equation constants for ethanol.
% Formula: log10(P_sat / bar) = A − B / (T/K + C)
A_ant =  5.24677;
B_ant = 1598.673;
C_ant =  -46.424;

%  EXPERIMENTAL CONDITIONS — two temperature runs
T_set  = [328.15, 343.15];   % Bath temperatures [K] → 55 °C, 70 °C
L0_set = [0.10300, 0.10403]; % Initial tube depth (surface→top) [m]

% Darken self-diffusion coefficients for each temperature run [m²/s].
% D_A* = self-diffusivity of ethanol vapour
% D_B* = self-diffusivity of air
% Tune these to improve the Darken model fit.
DA_set = [0.80e-5, 0.90e-5];
DB_set = [1.20e-5, 1.40e-5];

%  EXPERIMENTAL OBSERVATIONS
%  t_exp    : stopwatch times [s]
%  drop_exp : measured drop in liquid level (x₀ − x) [cm]
t_exp = { [0, 600, 1200, 1800, 2400, 3000], ...
          [0, 600, 1200, 1800, 2400, 3000] };

drop_exp = { [0, 0.021, 0.041, 0.047, 0.053, 0.073], ...
             [0, 0.015, 0.055, 0.097, 0.118, 0.155] }; % [cm]

titles = {"Ethanol at 55°C", "Ethanol at 70°C"};

%  FIGURE SETUP
figure('Name', 'Ethanol', 'Color', 'w', 'Position', [150 150 1200 500]);

%  MAIN LOOP — runs once for 55 °C (k=1) and once for 70 °C (k=2)
for k = 1:2

    % --- Step 0: Basic thermodynamic quantities for this temperature ---

    T  = T_set(k);
    L0 = L0_set(k);
    c  = P_atm / (R * T);          % Total molar concentration [mol/m³]

    % Saturation vapor pressure from Antoine equation [Pa]
    P_sat = 10^(A_ant - (B_ant / (T + C_ant))) * 1e5;

    % Mole fraction of ethanol vapour at the liquid surface
    y_A0 = min(P_sat / P_atm, 0.95);

    % Molar concentrations
    C_A  = y_A0 * c;                % Ethanol vapour at interface [mol/m³]
    C_B  = c;                       % Total (= pure air at top) [mol/m³]
    C_Bi = c - C_A;                 % Air concentration at interface [mol/m³]

    % Log-mean air concentration (Stefan flow correction)
    C_BM = (C_B - C_Bi) / log(C_B / max(C_Bi, 1e-10));

    %  PART 1 — BACK-CALCULATE D_AB FROM THE EXPERIMENT
    %  The integrated Stefan equation gives:
    %    θ/(x − x₀) = [ρ_L · C_BM / (2 · M_A · C_A · D_AB)] · (x − x₀)
    %  Plot Y = θ/(x−x₀) vs X = (x−x₀) → straight line, slope = S.
    %  Then: D_AB = ρ_L / (M_A · C_A · C_BM · S)

    t_data  = t_exp{k};
    drop_m  = drop_exp{k} / 100;       % 1cm = 0.01m

    x       = L0 - drop_m;
    delta   = L0 - x;                  % same as drop_m
    delta(delta == 0) = 1e-6;          % protect against t=0 divide

    Y = t_data ./ delta;
    X = delta;

    p_fit = polyfit(X, Y, 1);
    S     = p_fit(1);

    D_AB_exp = rho_L / (MW_A * C_A * C_BM * S);

    fprintf('\n%s\n', titles{k});
    fprintf('  Experimental D_AB (Stefan)  = %.4e  m²/s\n', D_AB_exp);

    %  PART 2 — STEFAN MODEL FORWARD SIMULATION
    %  dL/dt = (D_AB · M_A · c · C_A) / (ρ_L · C_BM · L)
    %  Euler integration, 10-second time steps.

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
    %  Darken mixing rule:  D_AB(y_A) = (1−y_A)·D_A* + y_A·D_B*
    %  This makes the diffusivity change with composition along the tube.
    %  The Maxwell-Stefan ODE becomes:
    %    dy_A/dz = −N_A · (1−y_A) / [c · D_AB(y_A)]
    %  Boundary conditions:
    %    y_A(z=0) = y_A0   (equilibrium at liquid surface)
    %    y_A(z=L) = 0      (fan removes all vapour at top)
    %  Unknown: N_A (the flux) — bvp4c solves for it.

    DA = DA_set(k);
    DB = DB_set(k);

    Ld    = zeros(1, n);
    Ld(1) = L0;

    for i = 1:n-1
        try
            zm = linspace(0, Ld(i), 50);

            % Warm-start the BVP solver with the Stefan flux estimate
            Ng = (D_AB_exp * c / Ld(i)) * log(1 / (1 - y_A0));

            solinit = bvpinit(zm, @(z) y_A0 * (1 - z/Ld(i)), Ng);

            sol = bvp4c(@(z, y, p) dode(z, y, p, c, DA, DB), ...
                        @(a, b, p) dbc(a, b, p, y_A0), solinit);

            flux = sol.parameters;

            Ld(i+1) = Ld(i) + flux * (MW_A / rho_L) * dt;

        catch
            Ld(i+1) = Ld(i);    % hold level if solver fails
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

% Maxwell-Stefan ODE — dy_A/dz with Darken composition-dependent D_AB
function dydz = dode(~, y, p, c, DA, DB)
    yA = min(max(y(1), 1e-6), 0.999);
    D  = (1 - yA)*DA + yA*DB;
    dydz = -(p(1) * (1 - yA)) / (c * D);
end

% Boundary conditions: surface equilibrium and zero-vapour at top
function res = dbc(ya, yb, ~, y0)
    res = [ya(1) - y0;
           yb(1)];
end

