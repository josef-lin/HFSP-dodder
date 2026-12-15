%% CALCIUM-DEPENDENT TIP GROWTH MODEL
% Method of Lines + Finite Volumes + ode15s
%
% MODEL 1: Calcium uptake from root
% MODEL 2: Rootless plant with initial calcium reserve
% (Both use the same growth law; they differ only in the root flux.)
%
% Unknowns:
% C(S0,t)     : free calcium concentration
% gamma(S0,t) : deformation gradient
% s(S0,t)     : current spatial coordinate
%
% Equations (physical form; they are solved after nondimensionalise.m
% rescales so that L0 = D = Cinit = 1):
%   ds/dS0        = gamma
%   dgamma/dt     = kgamma*C/(Kc+C)*gamma*chi(s)
%   d(gamma*C)/dt = d/dS0[(D/gamma)*dC/dS0] - kc*gamma*C/(Kc+C)*chi(s)
%   Tip (S0 = 0):  no flux
%   Root (S0 = L0): (D/gamma) dC/dS0 = JR (Model 1) or 0 (Model 2)
%
% The equations are solved by solveTipModel.m on a reference grid graded
% towards the tip (gradedGrid.m). The material in the growth region is
% stretched by about exp(DeltaL/a), so a uniform grid cannot resolve it
% over long runs.

clear;
clc;
close all;

%% 1. SELECT MODEL

model = 1;
% 1 = Calcium uptake from root
% 2 = Rootless plant, initial calcium reserve

%% 2. PARAMETERS (physical)

a      = 10;          % Active growth region length
kgamma = 0.02;        % Growth rate constant
kc     = 0.05;        % Calcium removal rate

p.model  = model;
p.L0     = 100;       % Reference length
p.N      = 201;       % Grid points for the limit model (grid estimate only)
p.D      = 100;       % Calcium diffusion coefficient
p.Kc     = 1.0;       % Calcium half-saturation constant
p.JR     = 0.5;       % Root calcium influx (Model 1)
p.Cinit  = 1.0;       % Initial uniform calcium concentration
p.kgamma = a*kgamma;  % solveTipModel divides by a again
p.kc     = a*kc;
p.Tfinal = 300;       % Final simulation time

%% 3. NON-DIMENSIONALISE
% Scale lengths by L0, calcium by Cinit and time by tau = L0^2/D, so the
% initial length and initial calcium are 1. All results below are
% dimensionless; multiply by scales.L0, scales.Cinit, scales.tau to
% recover physical units.

[p, scales, groups] = nondimensionalise(p, a);
a = groups.a;

fprintf('Dimensionless groups: Gamma = %g, R = %g, J = %g, kappa = %g, a = %g, T = %g\n', ...
    groups.Gamma, groups.R, groups.J*(model==1), groups.kappa, groups.a, groups.T);

%% 4. GRID AND SOLUTION

% Estimate the total growth from the a -> 0 model to size the grid
est = solveLimitModel(p);
S0 = gradedGrid(p.L0, a, est.L(end)-p.L0);

sol = solveTipModel(p, a, S0);

t    = sol.t;
nt   = sol.nt;
Csol = sol.C;
Gsol = sol.gamma;
Ssol = sol.s;
Lsol = sol.L;

%% 5. MODEL NAME AND OUTPUT FOLDER

if model == 1
    modelName = 'Model 1: Root Calcium Uptake';
    outputFolder = 'Model-1';
else
    modelName = 'Model 2: Initial Calcium Reserve';
    outputFolder = 'Model-2';
end
if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end
saveVec = @(name) exportgraphics(gcf,fullfile(outputFolder,name), ...
    'ContentType','vector');
saveImg = @(name) exportgraphics(gcf,fullfile(outputFolder,name), ...
    'ContentType','image','Resolution',300);

%% 6. CALCIUM CONCENTRATION

figure;
surf(t,S0,Csol,'EdgeColor','none');
xlabel('Time t/\tau');
ylabel('Reference coordinate S_0/L_0');
zlabel('Calcium concentration c = C/C_{init}');
title(['Calcium Transport - ',modelName]);
colorbar;
view(45,30);
saveImg('Calcium_Concentration.pdf');

%% 7. DEFORMATION GRADIENT

figure;
surf(t,S0,Gsol,'EdgeColor','none');
xlabel('Time t/\tau');
ylabel('Reference coordinate S_0/L_0');
zlabel('\gamma');
title(['Evolution of Deformation Gradient - ',modelName]);
colorbar;
view(45,30);
saveImg('Deformation_Gradient.pdf');

%% 8. TOTAL SPATIAL LENGTH

figure;
plot(t,Lsol,'LineWidth',2);
xlabel('Time t/\tau');
ylabel('Length \ell = L/L_0');
title(['Total Spatial Length - ',modelName]);
grid on;
saveVec('Total_Length.pdf');

%% 9. ACTIVE GROWTH REGION

figure;
hold on;
for j = 1:max(1,round(nt/10)):nt
    active = Ssol(:,j) <= a;
    plot(S0(active),t(j)*ones(sum(active),1),'LineWidth',2);
end
xlabel('Reference coordinate S_0/L_0');
ylabel('Time t/\tau');
title(['Active Growth Region - ',modelName]);
grid on;
hold off;
saveVec('Active_Growth_Region.pdf');

%% 10. REFERENCE VS CURRENT CONFIGURATION

numSnapshots = 6;
indices = round(linspace(1,nt,numSnapshots));
colors = parula(numSnapshots);

figure;
hold on;
for j = 1:numSnapshots
    idx = indices(j);
    plot(S0,Ssol(:,idx),'LineWidth',2,'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));
end
plot(S0,S0,'k--','LineWidth',1.5,'DisplayName','Initial configuration');
xlabel('Reference coordinate S_0/L_0');
ylabel('Current coordinate s/L_0');
title(['Reference vs Current Configuration - ',modelName]);
legend('Location','northwest');
grid on;
axis tight;
hold off;
saveVec('Reference_vs_Current.pdf');

%% 11. CALCIUM AND DEFORMATION AT SELECTED TIMES

figure;
subplot(2,1,1);
hold on;
for j = 1:numSnapshots
    idx = indices(j);
    plot(S0,Csol(:,idx),'LineWidth',2,'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));
end
xlabel('Reference coordinate S_0/L_0');
ylabel('Calcium c = C/C_{init}');
title('Calcium Distribution');
legend('Location','best');
grid on;

subplot(2,1,2);
hold on;
for j = 1:numSnapshots
    idx = indices(j);
    plot(S0,Gsol(:,idx),'LineWidth',2,'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));
end
xlabel('Reference coordinate S_0/L_0');
ylabel('Deformation gradient \gamma');
title('Deformation Distribution');
legend('Location','best');
grid on;
saveVec('Calcium_Deformation_Profiles.pdf');

%% 12. CALCIUM AT THE TIP

figure;
plot(t,Csol(1,:),'b','LineWidth',2);
xlabel('Time t/\tau');
ylabel('Tip calcium c(0,t)');
title(['Calcium at Tip - ',modelName]);
grid on;
saveVec('Calcium_at_Tip.pdf');

%% 13. SUMMARY

fprintf('\nTIP GROWTH %s\n',upper(modelName));
fprintf('Grid nodes:            %d\n',numel(S0));
fprintf('Final length (ell):    %.6f\n',Lsol(end));
fprintf('Final tip calcium:     %.6f\n',Csol(1,end));
fprintf('Final total calcium:   %.6f\n',sol.TotalCalcium(end));
fprintf('Max deformation:       %.6f\n',max(Gsol(:,end)));
