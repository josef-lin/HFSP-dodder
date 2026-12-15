function out = solveLimitModel(p)
%SOLVELIMITMODEL Moving-boundary model = a -> 0 limit of the tip growth model.
%
% Tip fixed at x = 0, base at x = L(t). Bulk translates rigidly at Ldot:
%
%   C_t + Ldot*C_x = D*C_xx,                      0 < x < L(t)
%   D*C_x(0,t)     = Ldot*C(0,t) + kc*f(C(0,t))   (removal + dilution)
%   D*C_x(L,t)     = JR (Model 1) or 0 (Model 2)
%   dL/dt          = kgamma*f(C(0,t))                 (both models)
%
% kgamma and kc are rates for the whole growth region (= a*kgamma, a*kc
% of the finite-a tip growth model).
%
% Solved on xi = x/L in [0,1] in conservative form with q = L*c:
%
%   q_t + dF/dxi = 0,  F = Ldot*(1-xi)*c - (D/L)*c_xi
%   F(0) = -kc*f(c(0)),  F(1) = -JR (or 0)
%
% Finite volumes (half cells at both ends) + Method of Lines + ode15s.
%
% Input p: struct with fields L0, N, D, Kc, JR, Cinit, kgamma, kc,
%          Tfinal, model. Either physical values or the dimensionless
%          values from nondimensionalise.m (then L0 = D = Cinit = 1).
% Output out: struct with t, xi, c (N x nt), L, Ctip, Ldot, TotalCalcium,
%             BalanceResidual.

N = p.N;
xi =linspace(0,1,N)';
dxi = xi(2)-xi(1);
xif = 0.5*(xi(1:end-1)+xi(2:end));      % interior faces

w = dxi*ones(N,1);                      % control-volume widths
w([1 N]) = dxi/2;

y0 = [p.L0*p.Cinit*ones(N,1); p.L0];    % y = [q; L], q = L*c

% Maximum step: 0.005 diffusion times, L0^2/D (0.5 for L0 = D = 100)
options = odeset('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',0.005*p.L0^2/p.D);
[t,Y] = ode15s(@(t,y) rhs(y), [0 p.Tfinal], y0, options);

nt = numel(t);
q = Y(:,1:N)';
L = Y(:,N+1);
c = q./L';

Ctip = c(1,:)';
ftip = max(Ctip,0)./(p.Kc+max(Ctip,0));
Ldot = p.kgamma*ftip;
TotalCalcium = (w'*q)';

% Discrete calcium balance: d/dt(total) should equal JR - kc*f(Ctip)
dTotal = gradient(TotalCalcium,t);
BalanceResidual = dTotal - (p.JR*(p.model==1) - p.kc*ftip);

out = struct('t',t,'xi',xi,'c',c,'L',L,'Ctip',Ctip,'Ldot',Ldot, ...
    'TotalCalcium',TotalCalcium,'BalanceResidual',BalanceResidual, ...
    'w',w,'nt',nt);

    function dydt = rhs(y)
        Lc = max(y(N+1),1e-8);
        cc = y(1:N)/Lc;
        cp = max(cc,0);
        f1 = cp(1)/(p.Kc+cp(1));

        Ld = p.kgamma*f1;

        % Interior fluxes: central advection + diffusion
        Fint = Ld*(1-xif).*0.5.*(cc(1:end-1)+cc(2:end)) ...
             - (p.D/Lc)*diff(cc)/dxi;

        F0 = -p.kc*f1;                    % tip: removal leaves domain
        F1 = -p.JR*(p.model==1);          % base: root influx enters

        qt = -diff([F0; Fint; F1])./w;
        dydt = [qt; Ld];
    end
end
