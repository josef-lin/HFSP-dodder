
%%\ CALCIUM-DEPENDENT TIP GROWTH MODEL
% Method of Lines + Finite Differences + ode15s
%
% MODEL 1: Calcium uptake from root
% MODEL 2: Rootless plant with initial calcium reserve
%
% Unknowns:
% C(S0,t)     : free calcium concentration
% gamma(S0,t) : deformation gradient
% s(S0,t)     : current spatial coordinate
%
% Common equations:
%
% ds/dS0 = gamma
%
% dgamma/dt = kgamma*C/(Kc+C)*gamma*chi(s)
%
% d(gamma*C)/dt =
% d/dS0[(D/gamma)*dC/dS0] - kc*gamma*C
%
% Model 1: Root influx at S0 = L0
% Model 2: No-flux boundaries and initial calcium reserve

clear;
clc;
close all;

%%\ 1. SELECT MODEL

model = 1;
% 1 = Calcium uptake from root
% 2 = Rootless plant, initial calcium reserve

%%\ 2. PARAMETERS

L0 = 100;          % Reference length
N = 201;           % Number of spatial grid points

D = 1.0;           % Calcium diffusion coefficient
kc = 0.05;         % Calcium removal rate

JR = 0.5;          % Root calcium influx (Model 1)

kgamma = 0.02;     % Growth/deformation rate
Kc = 1.0;          % Calcium half-saturation constant

Cinit = 1.0;       % Initial uniform calcium concentration
Ccrit = 0.1;       % Critical calcium concentration (Model 2)

a = 10;            % Active growth region length

Tfinal = 100;      % Final simulation time

%%\ 3. SPATIAL GRID

S0 = linspace(0,L0,N)';
dS = S0(2)-S0(1);

%%\ 4. INITIAL CONDITIONS

% Initially undeformed structure
gamma0 = ones(N,1);

% Initially uniform calcium distribution
C0 = Cinit*ones(N,1);

% Conserved calcium variable
q0 = gamma0.*C0;

% Initial spatial mapping
s0 = cumtrapz(S0,gamma0);

%%\ 5. INITIAL STATE VECTOR

% Unknown vector:
% y = [q; gamma]
%
% q = gamma*C

y0 = [q0; gamma0];

%%\ 6. TIME INTEGRATION

tspan = [0 Tfinal];

options = odeset( ...
    'RelTol',1e-6, ...
    'AbsTol',1e-8, ...
    'MaxStep',0.5);

[t,Y] = ode15s(@(t,y) growth_model( ...
    t,y,S0,dS,N,D,kc,JR,kgamma,Kc,a, ...
    Ccrit,model), ...
    tspan,y0,options);

%%\ 7. RECONSTRUCT SOLUTION

nt = length(t);

Csol = zeros(N,nt);
Gsol = zeros(N,nt);
Ssol = zeros(N,nt);

for j = 1:nt

    q = Y(j,1:N)';
    gamma = Y(j,N+1:2*N)';

    % Calcium concentration
    C = q./gamma;

    % Spatial deformation
    s = cumtrapz(S0,gamma);

    Csol(:,j) = C;
    Gsol(:,j) = gamma;
    Ssol(:,j) = s;

end

%%\ 8. MODEL NAME

if model == 1
    modelName = 'Model 1: Root Calcium Uptake';
    outputFolder = 'Model-1';
else
    modelName = 'Model 2: Initial Calcium Reserve';
    outputFolder = 'Model-2';
end

% Create folder if it does not already exist
if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

%%\ 9. PLOT CALCIUM CONCENTRATION

figure;

surf(t,S0,Csol,'EdgeColor','none');

xlabel('Time');
ylabel('Reference coordinate S_0');
zlabel('Calcium concentration C');

title(['Calcium Transport - ',modelName]);

colorbar;
view(45,30);

exportgraphics(gcf,fullfile(outputFolder,'Calcium_Concentration.pdf'),ContentType="vector");

%%\ 10. PLOT DEFORMATION GRADIENT

figure;

surf(t,S0,Gsol,'EdgeColor','none');

xlabel('Time');
ylabel('Reference coordinate S_0');
zlabel('\gamma');

title(['Evolution of Deformation Gradient - ',modelName]);

colorbar;
view(45,30);

exportgraphics(gcf,fullfile(outputFolder,'Deformation_Gradient.pdf'),ContentType="vector");

%%\ 11. PLOT SPATIAL DEFORMATION

figure;

surf(t,S0,Ssol,'EdgeColor','none');

xlabel('Time');
ylabel('Reference coordinate S_0');
zlabel('Current coordinate s');

title(['Spatial Configuration - ',modelName]);

colorbar;
view(45,30);

exportgraphics(gcf,fullfile(outputFolder,'Spatial_Deformation.pdf'),ContentType="vector");

%%\ 12. PLOT TOTAL SPATIAL LENGTH

figure;

plot(t,Ssol(end,:),'LineWidth',2);

xlabel('Time');
ylabel('L(t) = s(L_0,t)');

title(['Total Spatial Length - ',modelName]);

grid on;

exportgraphics(gcf,fullfile(outputFolder,'Total_Length.pdf'),ContentType="vector");

%%\ 13. PLOT ACTIVE GROWTH REGION

figure;
hold on;

for j = 1:max(1,round(nt/10)):nt

    active = Ssol(:,j) <= a;

    plot(S0(active),t(j)*ones(sum(active),1), ...
        'LineWidth',2);

end

xlabel('Reference coordinate S_0');
ylabel('Time');

title(['Active Growth Region - ',modelName]);

grid on;
hold off;

exportgraphics(gcf,fullfile(outputFolder,'Active_Growth_Region.pdf'),ContentType="vector");

%%\ 14. PLOT REFERENCE VS CURRENT CONFIGURATION

figure;
hold on;

numSnapshots = 6;
indices = round(linspace(1,nt,numSnapshots));

colors = parula(numSnapshots);

for j = 1:numSnapshots

    idx = indices(j);

    plot(S0,Ssol(:,idx), ...
        'LineWidth',2, ...
        'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));

end

% Undeformed reference configuration
plot(S0,S0,'k--', ...
    'LineWidth',1.5, ...
    'DisplayName','Initial configuration');

xlabel('Reference coordinate S_0');
ylabel('Current coordinate s(S_0,t)');

title(['Reference vs Current Configuration - ',modelName]);

legend('Location','northwest');
grid on;
axis tight;
hold off;

exportgraphics(gcf,fullfile(outputFolder,'Reference_vs_Current.pdf'),ContentType="vector");

%%\ 15. PLOT CALCIUM AND DEFORMATION AT SELECTED TIMES

figure;

subplot(2,1,1);
hold on;

for j = 1:numSnapshots

    idx = indices(j);

    plot(S0,Csol(:,idx), ...
        'LineWidth',2, ...
        'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));

end

xlabel('Reference coordinate S_0');
ylabel('Calcium C');
title('Calcium Distribution');
legend('Location','best');
grid on;

subplot(2,1,2);
hold on;

for j = 1:numSnapshots

    idx = indices(j);

    plot(S0,Gsol(:,idx), ...
        'LineWidth',2, ...
        'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));

end

xlabel('Reference coordinate S_0');
ylabel('Deformation gradient \gamma');
title('Deformation Distribution');
legend('Location','best');
grid on;

exportgraphics(gcf,fullfile(outputFolder,'Calcium_Deformation_Profiles.pdf'),ContentType="vector");

%%\ 16. PLOT CALCIUM AT THE TIP

figure;

plot(t,Csol(1,:),'b','LineWidth',2);
hold on;

if model == 2
    yline(Ccrit,'r--','Critical calcium');
end

xlabel('Time');
ylabel('Tip calcium concentration');
title(['Calcium at Tip - ',modelName]);

grid on;
hold off;

exportgraphics(gcf,fullfile(outputFolder,'Calcium_at_Tip.pdf'),ContentType="vector");

%%\ =====================================================
% GOVERNING EQUATIONS
% ======================================================


function dydt = growth_model(~,y,S0,dS,N,D,kc,JR, ...
                             kgamma,Kc,a,Ccrit,model)

    %%\ 1. Recover unknowns

    q = y(1:N);
    gamma = y(N+1:2*N);

    % Protect against non-positive deformation
    gamma_safe = max(gamma,1e-8);

    % Current calcium concentration
    C = q./gamma_safe;

    %%\ 2. Reconstruct current spatial coordinate

    % Current position of each reference material point
    s = cumtrapz(S0,gamma_safe);

    %%\ 3. Active region: FIXED CURRENT LENGTH

    % Active region is always 0 <= s <= a
    chi = double(s <= a);

    %%\ 4. Calcium-dependent response

    Cpositive = max(C,0);

    fC = Cpositive./(Kc+Cpositive);

    %%\ 5. Growth equation

    if model == 1

        % Model 1: Root calcium supply

        gamma_t = kgamma.*fC.*gamma_safe.*chi;

    elseif model == 2

        % Model 2: Initial calcium reserve
        % Growth stops below critical calcium

        calcium_active = double(C > Ccrit);

        gamma_t = kgamma.*fC.*gamma_safe.* ...
                  chi.*calcium_active;

    end

    %%\ 6. Calcium diffusion

    % Diffusion coefficient in reference coordinates
    A = D./gamma_safe;

    % Diffusion coefficient at internal faces
    Aface = 0.5.*(A(1:end-1)+A(2:end));

    % Calcium gradients
    dC = diff(C)./dS;

    % Internal diffusive fluxes
    Finternal = Aface.*dC;

    %%\ 7. Boundary conditions

    if model == 1

        % No flux at tip
        Fleft = 0;

        % Root calcium influx
        Fright = JR;

    elseif model == 2

        % No flux at both ends
        Fleft = 0;
        Fright = 0;

    end

    % Flux at all grid faces
    F = [Fleft; Finternal; Fright];

    %%\ 8. Conservative diffusion operator

    % Finite-volume cell widths
    cellWidths = dS.*ones(N,1);

    cellWidths(1) = dS/2;
    cellWidths(end) = dS/2;

    diffusion = diff(F)./cellWidths;

    %%\ 9. LOCALIZED CALCIUM REMOVAL

    % Removal only within the active current tip region
    removal = kc.*gamma_safe.*fC.*chi;

    %%\ 10. Evolution of conserved calcium

    % q = gamma*C
    q_t = diffusion - removal;

    %%\ 11. Return coupled equations

    dydt = [q_t; gamma_t];

end
