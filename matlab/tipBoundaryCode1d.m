
%%\ MOVING-BOUNDARY CALCIUM-DEPENDENT GROWTH MODEL
% Method of Lines + Finite Differences + ode15s
%
% Spatial configuration:
%
%   x(0,t) = 0       Fixed growing tip
%   x(1,t) = L(t)    Moving base
%
% Physical domain:
%   0 <= x <= L(t)
%
% Spatial mapping:
%   x(s,t) = s*L(t)
%
% Unknowns:
%   c(s,t) : Calcium concentration
%   L(t)   : Position of moving base
%
% GOVERNING EQUATIONS:
%
% Calcium transport:
%
%   dc/dt = (D/L^2)*d2c/ds2 - (Ldot/L)*c
%
% Tip calcium uptake:
%
%   (D/L)*dc/ds(0,t) = ktip*c(0,t)/(Kc+c(0,t))
%
% No flux at moving base:
%
%   dc/ds(1,t) = 0
%
% Boundary growth:
%
%   dL/dt = vmax*c(0,t)/(Kc+c(0,t))
%
% Numerical method:
%   Finite Differences + Method of Lines + ode15s

clear;
clc;
close all;

%%\ 1. PARAMETERS

N = 201;              % Number of spatial grid points

D = 1.0;              % Calcium diffusion coefficient

ktip = 0.5;           % Maximum tip calcium uptake flux
Kc = 1.0;             % Calcium half-saturation constant

vmax = 0.02;          % Maximum boundary growth velocity

Cinit = 1.0;          % Initial calcium concentration

L0 = 100;             % Initial physical length

Tfinal = 100;         % Final simulation time

%%\ 2. SPATIAL GRID

s = linspace(0,1,N)';
ds = s(2)-s(1);

%%\ 3. INITIAL CONDITIONS

% Initially uniform calcium concentration
c0 = Cinit*ones(N,1);

% Initial position of moving base
L_initial = L0;

% Initial state vector:
%
% y = [c; L]

y0 = [c0; L_initial];

%%\ 4. TIME INTEGRATION

tspan = [0 Tfinal];

options = odeset( ...
    'RelTol',1e-6, ...
    'AbsTol',1e-8, ...
    'MaxStep',0.5);

[t,Y] = ode15s(@(t,y) moving_boundary_model( ...
    t,y,s,ds,N,D,ktip,Kc,vmax), ...
    tspan,y0,options);

%%\ 5. RECONSTRUCT SOLUTION

nt = length(t);

Csol = zeros(N,nt);
Xsol = zeros(N,nt);

Lsol = zeros(nt,1);

Ctip = zeros(nt,1);

GrowthRate = zeros(nt,1);

TotalCalcium = zeros(nt,1);

for j = 1:nt

    % Recover numerical solution
    c = Y(j,1:N)';

    L = Y(j,N+1);

    % Calcium concentration
    c = max(c,0);

    % Tip calcium concentration
    Ctip(j) = c(1);

    % Calcium-dependent response
    ftip = Ctip(j)/(Kc+Ctip(j));

    % Boundary growth velocity
    GrowthRate(j) = vmax*ftip;

    % Current physical spatial configuration
    x = s*L;

    % Store solutions
    Csol(:,j) = c;

    Xsol(:,j) = x;

    Lsol(j) = L;

    % Total calcium content
    TotalCalcium(j) = L*trapz(s,c);

end

%%\ 6. OUTPUT FOLDER

outputFolder = 'Moving-Boundary-Model';

if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

%%\ 7. PLOT CALCIUM CONCENTRATION

figure;

surf(t,s,Csol,'EdgeColor','none');

xlabel('Time');
ylabel('Computational coordinate s');
zlabel('Calcium concentration C');

title('Calcium Transport - Moving-Boundary Model');

colorbar;
view(45,30);

exportgraphics(gcf, ...
    fullfile(outputFolder,'Calcium_Concentration.pdf'), ...
    ContentType="vector");

%%\ 8. PLOT SPATIAL CONFIGURATION

figure;

surf(t,s,Xsol,'EdgeColor','none');

xlabel('Time');
ylabel('Computational coordinate s');
zlabel('Physical coordinate x');

title('Evolution of Spatial Configuration');

colorbar;
view(45,30);

exportgraphics(gcf, ...
    fullfile(outputFolder,'Spatial_Configuration.pdf'), ...
    ContentType="vector");

%%\ 9. PLOT MOVING BOUNDARY POSITION

figure;

plot(t,Lsol,'LineWidth',2);

xlabel('Time');
ylabel('Base position L(t)');

title('Evolution of Moving Boundary');

grid on;

exportgraphics(gcf, ...
    fullfile(outputFolder,'Moving_Boundary_Position.pdf'), ...
    ContentType="vector");

%%\ 10. PLOT TOTAL PHYSICAL LENGTH

figure;

plot(t,Lsol,'LineWidth',2);

xlabel('Time');
ylabel('Physical length L(t)');

title('Growth of Physical Length');

grid on;

exportgraphics(gcf, ...
    fullfile(outputFolder,'Total_Length.pdf'), ...
    ContentType="vector");

%%\ 11. PLOT CALCIUM AT THE GROWING TIP

figure;

plot(t,Ctip,'b','LineWidth',2);

xlabel('Time');
ylabel('Tip calcium concentration');

title('Calcium Concentration at Growing Tip');

grid on;

exportgraphics(gcf, ...
    fullfile(outputFolder,'Calcium_at_Tip.pdf'), ...
    ContentType="vector");

%%\ 12. PLOT TIP GROWTH VELOCITY

figure;

plot(t,GrowthRate,'LineWidth',2);

xlabel('Time');
ylabel('Growth velocity dL/dt');

title('Calcium-Dependent Growth Velocity');

grid on;

exportgraphics(gcf, ...
    fullfile(outputFolder,'Growth_Velocity.pdf'), ...
    ContentType="vector");

%%\ 13. CALCIUM PROFILES AT SELECTED TIMES
% Profiles shown in the current physical configuration

figure;
hold on;

numSnapshots = 6;

indices = round(linspace(1,nt,numSnapshots));

colors = parula(numSnapshots);

for j = 1:numSnapshots

    idx = indices(j);

    plot(Xsol(:,idx),Csol(:,idx), ...
        'LineWidth',2, ...
        'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));

end

xlabel('Physical coordinate x');
ylabel('Calcium concentration C');

title('Calcium Profiles in Current Configuration');

legend('Location','best');
grid on;

hold off;

exportgraphics(gcf, ...
    fullfile(outputFolder,'Calcium_Profiles.pdf'), ...
    ContentType="vector");

%%\ 14. CALCIUM PROFILES IN COMPUTATIONAL COORDINATE

figure;
hold on;

for j = 1:numSnapshots

    idx = indices(j);

    plot(s,Csol(:,idx), ...
        'LineWidth',2, ...
        'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));

end

xlabel('Computational coordinate s');
ylabel('Calcium concentration C');

title('Calcium Profiles on Fixed Computational Domain');

legend('Location','best');
grid on;

hold off;

exportgraphics(gcf, ...
    fullfile(outputFolder,'Calcium_Profiles_Computational.pdf'), ...
    ContentType="vector");

%%\ 15. REFERENCE VS CURRENT CONFIGURATION

figure;
hold on;

for j = 1:numSnapshots

    idx = indices(j);

    plot(s,Xsol(:,idx), ...
        'LineWidth',2, ...
        'Color',colors(j,:), ...
        'DisplayName',sprintf('t = %.2f',t(idx)));

end

% Initial configuration
plot(s,s*L0,'k--', ...
    'LineWidth',1.5, ...
    'DisplayName','Initial configuration');

xlabel('Computational coordinate s');
ylabel('Physical coordinate x');

title('Evolution of Spatial Configuration');

legend('Location','northwest');
grid on;

hold off;

exportgraphics(gcf, ...
    fullfile(outputFolder,'Reference_vs_Current.pdf'), ...
    ContentType="vector");

%%\ 16. PLOT TOTAL CALCIUM CONTENT

figure;

plot(t,TotalCalcium,'LineWidth',2);

xlabel('Time');
ylabel('Total calcium content');

title('Total Calcium in the Structure');

grid on;

exportgraphics(gcf, ...
    fullfile(outputFolder,'Total_Calcium.pdf'), ...
    ContentType="vector");

%%\ 17. DISPLAY FINAL RESULTS

fprintf('\nMOVING-BOUNDARY MODEL RESULTS\n');

fprintf('Initial physical length: %.6f\n',Lsol(1));

fprintf('Final physical length: %.6f\n',Lsol(end));

fprintf('Total length increase: %.6f\n',Lsol(end)-Lsol(1));

fprintf('Initial tip calcium: %.6f\n',Ctip(1));

fprintf('Final tip calcium: %.6f\n',Ctip(end));

fprintf('Final growth velocity: %.6f\n',GrowthRate(end));

fprintf('Initial total calcium: %.6f\n',TotalCalcium(1));

fprintf('Final total calcium: %.6f\n',TotalCalcium(end));

fprintf('\nSimulation completed successfully.\n');


%%\ =====================================================
% GOVERNING EQUATIONS
% ======================================================

function dydt = moving_boundary_model( ...
    ~,y,s,ds,N,D,ktip,Kc,vmax)

    %%\ 1. RECOVER UNKNOWN VARIABLES

    c = y(1:N);

    L = y(N+1);

    % Ensure positive calcium for the saturating response
    Cpositive = max(c,0);

    % Protect against a degenerate spatial domain
    L = max(L,1e-8);

    %%\ 2. CALCIUM-DEPENDENT RESPONSE

    fC = Cpositive./(Kc+Cpositive);

    %%\ 3. TIP CALCIUM CONCENTRATION

    % Growing tip is located at s = 0

    Ctip = Cpositive(1);

    ftip = Ctip/(Kc+Ctip);

    %%\ 4. MOVING BOUNDARY GROWTH

    % The base moves towards increasing x

    Ldot = vmax*ftip;

    %%\ 5. CALCIUM UPTAKE BOUNDARY CONDITION

    % At s = 0:
    %
    % (D/L)*dc/ds = ktip*Ctip/(Kc+Ctip)
    %
    % Therefore:

    gradientLeft = (L/D)*ktip*ftip;

    % At s = 1:
    %
    % No-flux boundary condition

    gradientRight = 0;

    %%\ 6. SECOND SPATIAL DERIVATIVE

    c_ss = zeros(N,1);

    % Interior nodes: central finite differences

    c_ss(2:N-1) = ...
        (c(3:N)-2*c(2:N-1)+c(1:N-2))/ds^2;

    % Left boundary: Robin calcium uptake condition
    %
    % Ghost-node implementation

    c_ss(1) = ...
        2*(c(2)-c(1))/ds^2 ...
        - 2*gradientLeft/ds;

    % Right boundary: no-flux condition
    %
    % Ghost-node implementation

    c_ss(N) = ...
        2*(c(N-1)-c(N))/ds^2 ...
        + 2*gradientRight/ds;

    %%\ 7. CALCIUM TRANSPORT

    % Governing equation:
    %
    % dc/dt + (Ldot/L)*c = D/L^2*d2c/ds2
    %
    % Rearranging:

    c_t = ...
        (D/L^2)*c_ss ...
        - (Ldot/L)*c;

    %%\ 8. RETURN COUPLED SYSTEM

    dydt = [c_t; Ldot];

end

