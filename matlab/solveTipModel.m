function out = solveTipModel(p, a, S0)
%SOLVETIPMODEL Tip growth model with growth region 0 <= s <= a.
%
% Same equations as tipGrowth1d.m, with the rates scaled so that the rates
% for the whole growth region stay fixed as a -> 0:
%
%   kgamma_a = p.kgamma/a,   kc_a = p.kc/a
%
%   d(gamma)/dt   = kgamma_a*f(C)*gamma*chi
%   d(gamma*C)/dt = d/dS0[(D/gamma) dC/dS0] - kc_a*gamma*f(C)*chi
%
% Differences from tipGrowth1d.m (needed to resolve small a):
%   * S0 may be a non-uniform (graded) reference grid.
%   * Face fluxes use the current distance between nodes.
%   * chi_i is the fraction of control volume i (in current coordinates)
%     lying inside [0,a], rather than a 0/1 switch at the node.
%
% Input: p (as for solveLimitModel), a (growth region length), S0 (column
%        vector of reference nodes, S0(1) = 0, S0(end) = L0).
%        For the dimensionless model, pass p from nondimensionalise.m and
%        a = a/L0.
% Output: struct with t, L, Ctip, TotalCalcium, and final-time profiles.

S0 = S0(:);
N = numel(S0);
Sf = 0.5*(S0(1:end-1)+S0(2:end));          % interior faces
w = diff([S0(1); Sf; S0(end)]);            % control-volume widths
hL = Sf - S0(1:end-1);                     % node-to-face (left node)
hR = S0(2:end) - Sf;                       % face-to-node (right node)

kg = p.kgamma/a;
kc = p.kc/a;

y0 = [p.Cinit*ones(N,1); ones(N,1)];       % y = [q; gamma], q = gamma*C

% Maximum step: 0.005 diffusion times, L0^2/D (0.5 for L0 = D = 100)
options = odeset('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',0.005*p.L0^2/p.D);
[t,Y] = ode15s(@(t,y) rhs(y), [0 p.Tfinal], y0, options);

nt = numel(t);
q = Y(:,1:N)';
gamma = max(Y(:,N+1:2*N)',1e-8);
C = q./gamma;

sFaces = [zeros(1,nt); cumsum(gamma.*w,1)];      % current face positions
L = sFaces(end,:)';
s = sFaces(1:end-1,:) + gamma.*(S0 - [S0(1); Sf]); % current node positions

out = struct('t',t,'L',L,'Ctip',C(1,:)','TotalCalcium',(w'*q)', ...
    's',s,'C',C,'gamma',gamma,'S0',S0,'a',a,'nt',nt);

    function dydt = rhs(y)
        q_ = y(1:N);
        g = max(y(N+1:2*N),1e-8);
        C_ = q_./g;
        Cp = max(C_,0);
        f = Cp./(p.Kc+Cp);

        % Current position of control-volume faces, and fraction in [0,a]
        sF = [0; cumsum(g.*w)];
        chi = max(0, min(sF(2:end),a) - sF(1:end-1)) ./ (g.*w);

        gamma_t = kg.*f.*g.*chi;           % same growth law for both models

        % Diffusive flux D*dC/ds using current node-to-node distance
        ds = g(1:end-1).*hL + g(2:end).*hR;
        Fint = p.D*diff(C_)./ds;
        F = [0; Fint; p.JR*(p.model==1)];

        q_t = diff(F)./w - kc.*g.*f.*chi;
        dydt = [q_t; gamma_t];
    end
end
