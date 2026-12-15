%% MOVING-BOUNDARY CALCIUM-DEPENDENT GROWTH MODEL (a -> 0 LIMIT)
% Method of Lines + Finite Volumes + ode15s
%
% This is the a -> 0 limit of the tip growth model (tipGrowth1d.m):
% growth and calcium removal are concentrated at the tip, and the rest of
% the structure translates rigidly away from the tip without stretching.
%
%   s = 0       Fixed growing tip
%   s = L(t)    Moving base
%
% GOVERNING EQUATIONS
%   Bulk:   C_t + Ldot*C_s = D*C_ss,                 0 < s < L(t)
%   Tip:    D*C_s(0,t) = Ldot*C(0,t) + kc*f(C(0,t))  (dilution + removal)
%   Base:   D*C_s(L,t) = JR (with influx) or 0 (without influx)
%   Growth: dL/dt = kgamma*f(C(0,t))
%
% with f(C) = C/(Kc+C). kgamma and kc are rates for the whole growth
% region: kgamma = a*kgamma and kc = a*kc of tipGrowth1d.m.
%
% The model is solved in dimensionless form (nondimensionalise.m).
%
% Both cases are solved and compared:
%   Model 1: calcium influx JR at the base
%   Model 2: no influx at the base (initial calcium reserve only)

clear;
clc;
close all;

%% 1. PARAMETERS (physical)

% Parameters of the finite-a tip growth model (tipGrowth1d.m)
a_tip      = 10;     % Active growth region length
kgamma_tip = 0.02;   % Growth rate constant
kc_tip     = 0.05;   % Calcium removal rate

p.L0     = 100;               % Initial length
p.N      = 201;               % Number of grid points
p.D      = 100;               % Calcium diffusion coefficient
p.Kc     = 1.0;               % Calcium half-saturation constant
p.JR     = 0.5;               % Base calcium influx (Model 1)
p.Cinit  = 1.0;               % Initial calcium concentration
p.kgamma = a_tip*kgamma_tip;  % Tip growth velocity scale   (= 0.2)
p.kc     = a_tip*kc_tip;      % Tip calcium removal flux    (= 0.5)
p.Tfinal = 300;               % Final simulation time

%% 1b. NON-DIMENSIONALISE
% Lengths scaled by L0, calcium by Cinit, time by tau = L0^2/D. Results
% below are dimensionless (initial length and calcium are 1); multiply by
% scales.L0, scales.Cinit, scales.tau for physical units.

[p, scales, groups] = nondimensionalise(p);
fprintf('Dimensionless groups: Pe = %g, Lambda = %g, J = %g, kappa = %g, T = %g\n', ...
    groups.Pe, groups.Lambda, groups.J, groups.kappa, groups.T);

%% 2. SOLVE BOTH CASES

names = {'With base influx (Model 1)','Without base influx (Model 2)'};
sol = cell(2,1);
for model = 1:2
    p.model = model;
    sol{model} = solveLimitModel(p);
end

outputFolder = 'Moving-Boundary-Model';
if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end
saveVec = @(name) exportgraphics(gcf,fullfile(outputFolder,name), ...
    'ContentType','vector');
saveImg = @(name) exportgraphics(gcf,fullfile(outputFolder,name), ...
    'ContentType','image','Resolution',300);

lineStyles = {'-','--'};
caseColors = [0 0.447 0.741; 0.850 0.325 0.098];

%% 3. COMPARISON: LENGTH, TIP CALCIUM, GROWTH VELOCITY, TOTAL CALCIUM

quantities = { ...
    'L',            'Length \ell = L/L_0',        'Total_Length.pdf'; ...
    'Ctip',         'Tip calcium c(0,t)',         'Calcium_at_Tip.pdf'; ...
    'Ldot',         'Growth velocity d\ell/dt',   'Growth_Velocity.pdf'; ...
    'TotalCalcium', 'Total calcium',              'Total_Calcium.pdf'};

for k = 1:size(quantities,1)
    figure;
    hold on;
    for model = 1:2
        plot(sol{model}.t, sol{model}.(quantities{k,1}), ...
            lineStyles{model}, 'LineWidth',2, 'Color',caseColors(model,:));
    end
    xlabel('Time t/\tau');
    ylabel(quantities{k,2});
    title([quantities{k,2},' - Moving-Boundary Model']);
    legend(names,'Location','best');
    grid on;
    hold off;
    saveVec(quantities{k,3});
end

%% 4. CALCIUM PROFILES (distance from tip) FOR BOTH CASES

numSnapshots = 6;
figure;
tiledlayout(1,2);
for model = 1:2
    nexttile;
    hold on;
    S = sol{model};
    indices = round(linspace(1,S.nt,numSnapshots));
    colors = parula(numSnapshots);
    for j = 1:numSnapshots
        idx = indices(j);
        plot(S.xi*S.L(idx), S.c(:,idx), 'LineWidth',2, ...
            'Color',colors(j,:), 'DisplayName',sprintf('t = %.2f',S.t(idx)));
    end
    xlabel('Distance from tip s/L_0');
    ylabel('Calcium c = C/C_{init}');
    title(names{model});
    legend('Location','best');
    grid on;
    hold off;
end
set(gcf,'Position',[100 100 1100 420]);
saveVec('Calcium_Profiles.pdf');

%% 5. CALCIUM SURFACES ON THE COMPUTATIONAL DOMAIN

for model = 1:2
    S = sol{model};
    figure;
    surf(S.t, S.xi, S.c, 'EdgeColor','none');
    xlabel('Time t/\tau');
    ylabel('Computational coordinate \xi = s/\ell');
    zlabel('Calcium c = C/C_{init}');
    title(names{model});
    colorbar;
    view(45,30);
    saveImg(sprintf('Calcium_Concentration_Model_%d.pdf',model));
end

%% 6. CALCIUM BALANCE CHECK

figure;
hold on;
for model = 1:2
    plot(sol{model}.t, sol{model}.BalanceResidual, lineStyles{model}, ...
        'LineWidth',1.5, 'Color',caseColors(model,:));
end
xlabel('Time t/\tau');
ylabel('d/dt total - (J - Pe \Lambda f(c_{tip}))');
title('Calcium Balance Residual');
legend(names,'Location','best');
grid on;
hold off;
saveVec('Balance_Residual.pdf');

%% 7. SUMMARY

for model = 1:2
    S = sol{model};
    fprintf('\nMOVING-BOUNDARY MODEL: %s\n', upper(names{model}));
    fprintf('Final length:            %.6f\n',S.L(end));
    fprintf('Total length increase:   %.6f\n',S.L(end)-S.L(1));
    fprintf('Final tip calcium:       %.6f\n',S.Ctip(end));
    fprintf('Final growth velocity:   %.6f\n',S.Ldot(end));
    fprintf('Final total calcium:     %.6f\n',S.TotalCalcium(end));
    fprintf('Max |balance residual|:  %.3e\n', ...
        max(abs(S.BalanceResidual(2:end-1))));
end
