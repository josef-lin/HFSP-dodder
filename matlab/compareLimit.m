%% CONVERGENCE OF THE TIP GROWTH MODEL TO THE MOVING-BOUNDARY MODEL
% Solves the tip growth model for decreasing growth-region length a, with
% rates scaled as kgamma/a and kc/a (fixed rates for the whole region), and
% compares with the a -> 0 moving-boundary model (solveLimitModel.m).
% Runs both Model 1 (base influx) and Model 2 (no base influx), in
% dimensionless form (nondimensionalise.m).
%
% The run is shorter than in tipGrowth1d.m / tipBoundaryCode1d.m: the
% growth region of the tip model is stretched by about exp(DeltaL/a), and
% resolving it for small a limits the total growth DeltaL.

clear;
clc;
close all;

%% 1. PARAMETERS (physical)

p.L0     = 100;
p.N      = 401;       % grid for the limit model (fine reference solution)
p.D      = 100;
p.Kc     = 1.0;
p.JR     = 0.5;
p.Cinit  = 1.0;
p.kgamma = 0.2;       % = a*kgamma of tipGrowth1d.m with a = 10
p.kc     = 0.5;       % = a*kc     of tipGrowth1d.m with a = 10
p.Tfinal = 100;

a_list = [10 5 2.5 1.25];

% Solve in dimensionless form: lengths / L0, calcium / Cinit, time / (L0^2/D)
[p, scales, groups] = nondimensionalise(p);
a_list = a_list/scales.L0;
fprintf('Dimensionless groups: Pe = %g, Lambda = %g, J = %g, kappa = %g, T = %g\n', ...
    groups.Pe, groups.Lambda, groups.J, groups.kappa, groups.T);

for model = 1:2
    p.model = model;
    fprintf('\n===== MODEL %d =====\n', model);

    %% 2. LIMIT MODEL
    lim = solveLimitModel(p);
    DeltaL = lim.L(end) - p.L0;
    fprintf('Limit model: ell(T) = %.6f, ctip(T) = %.6f\n',lim.L(end),lim.Ctip(end));

    %% 3. TIP GROWTH MODEL FOR DECREASING a
    runs = cell(numel(a_list),1);
    for k = 1:numel(a_list)
        a = a_list(k);
        S0 = gradedGrid(p.L0, a, DeltaL);
        tic;
        runs{k} = solveTipModel(p, a, S0);
        fprintf('a/L0 = %6.4f: %4d nodes, ell(T) = %.6f, ctip(T) = %.6f  (%.1f s)\n', ...
            a, numel(S0), runs{k}.L(end), runs{k}.Ctip(end), toc);
    end

    %% 4. ERRORS AGAINST THE LIMIT
    errL = zeros(size(a_list));
    errC = zeros(size(a_list));
    errM = zeros(size(a_list));
    for k = 1:numel(a_list)
        r = runs{k};
        errL(k) = max(abs(r.L - interp1(lim.t, lim.L, r.t)));
        errC(k) = max(abs(r.Ctip - interp1(lim.t, lim.Ctip, r.t)));
        errM(k) = max(abs(r.TotalCalcium - interp1(lim.t, lim.TotalCalcium, r.t)));
    end

    fprintf('\n  a/L0     max|l - l_lim|   max|ctip - ctip_lim|   max|M - M_lim|\n');
    for k = 1:numel(a_list)
        fprintf('%7.4f    %12.4e     %12.4e        %12.4e\n', ...
            a_list(k), errL(k), errC(k), errM(k));
    end
    fprintf('Observed orders (L):    %s\n', sprintf('%.2f ',diff(log(errL))./diff(log(a_list))));
    fprintf('Observed orders (Ctip): %s\n', sprintf('%.2f ',diff(log(errC))./diff(log(a_list))));
    fprintf('Observed orders (M):    %s\n', sprintf('%.2f ',diff(log(errM))./diff(log(a_list))));

    %% 5. PLOTS
    outputFolder = sprintf('Limit-Convergence-Model-%d',model);
    if ~exist(outputFolder,'dir')
        mkdir(outputFolder);
    end
    saveFig = @(name) exportgraphics(gcf, fullfile(outputFolder,name), ...
        'ContentType','vector');

    colors = parula(numel(a_list)+1);
    labels = [arrayfun(@(a) sprintf('a/L_0 = %g',a), a_list, 'UniformOutput', false), ...
              {'a \rightarrow 0 limit'}];

    figure;
    hold on;
    for k = 1:numel(a_list)
        plot(runs{k}.t, runs{k}.L, 'LineWidth',1.5, 'Color',colors(k,:));
    end
    plot(lim.t, lim.L, 'k--', 'LineWidth',2);
    xlabel('Time t/\tau'); ylabel('Length \ell = L/L_0');
    title('Total Length: Tip Growth Model vs a \rightarrow 0 Limit');
    legend(labels, 'Location','northwest');
    grid on; hold off;
    saveFig('Length_Convergence.pdf');

    figure;
    hold on;
    for k = 1:numel(a_list)
        plot(runs{k}.t, runs{k}.Ctip, 'LineWidth',1.5, 'Color',colors(k,:));
    end
    plot(lim.t, lim.Ctip, 'k--', 'LineWidth',2);
    xlabel('Time t/\tau'); ylabel('Tip calcium c(0,t)');
    title('Tip Calcium: Tip Growth Model vs a \rightarrow 0 Limit');
    legend(labels, 'Location','best');
    grid on; hold off;
    saveFig('Tip_Calcium_Convergence.pdf');

    figure;
    hold on;
    for k = 1:numel(a_list)
        plot(runs{k}.s(:,end), runs{k}.C(:,end), 'LineWidth',1.5, 'Color',colors(k,:));
    end
    plot(lim.xi*lim.L(end), lim.c(:,end), 'k--', 'LineWidth',2);
    xlabel('Distance from tip s/L_0'); ylabel('Calcium c = C/C_{init}');
    title(sprintf('Calcium Profiles at t/\\tau = %g',p.Tfinal));
    legend(labels, 'Location','best');
    grid on; hold off;
    saveFig('Profile_Convergence.pdf');

    figure;
    loglog(a_list, errL, 'o-', 'LineWidth',1.5); hold on;
    loglog(a_list, errC, 's-', 'LineWidth',1.5);
    loglog(a_list, errM, '^-', 'LineWidth',1.5);
    loglog(a_list, errL(end)*(a_list/a_list(end)), 'k:', 'LineWidth',1);
    xlabel('Growth region length a/L_0');
    ylabel('Max error over 0 \leq t \leq T');
    legend({'Length L','Tip calcium','Total calcium','O(a) reference'}, ...
        'Location','northwest');
    title('Convergence to the a \rightarrow 0 Limit');
    grid on; hold off;
    saveFig('Error_vs_a.pdf');
end
