function [q, scales, groups] = nondimensionalise(p, a)
%NONDIMENSIONALISE Convert physical parameters to the dimensionless model.
%
% Scalings (see the Non-Dimensionalisation section of latex/pde-model):
%
%   s = L0*s_hat,  L = L0*ell,  C = Cinit*c,  t = tau*t_hat,  tau = L0^2/D
%
% so that the initial length and the initial calcium concentration are 1.
%
% Input p: physical parameters in the form used by solveLimitModel and
%          solveTipModel, with fields L0, D, Kc, JR, Cinit, kgamma, kc,
%          Tfinal. Here kgamma and kc are rates for the whole growth region
%          (a velocity and a flux), i.e. a*kgamma and a*kc of the finite-a
%          model. Other fields (N, model, ...) are copied unchanged.
%       a: optional growth-region length (physical units).
%
% Output q: the same struct in dimensionless form, which the solvers take
%           unchanged: L0 = D = Cinit = 1, and
%             q.kgamma = a*kgamma*L0/D       (= Pe = a_hat*Gamma)
%             q.kc     = a*kc*L0/(D*Cinit)   (= a_hat*R)
%             q.JR     = JR*L0/(D*Cinit)     (= J)
%             q.Kc     = Kc/Cinit            (= kappa)
%             q.Tfinal = Tfinal*D/L0^2       (= T_hat)
%        scales: struct with L0, Cinit, tau, to convert results back
%                (L = scales.L0*ell, t = scales.tau*t_hat, C = scales.Cinit*c).
%        groups: struct with the dimensionless groups J, kappa, T, Pe,
%                Lambda and, if a is given, a (= a/L0), Gamma and R.

L0 = p.L0;
D = p.D;
C0 = p.Cinit;
tau = L0^2/D;

q = p;
q.L0 = 1;
q.D = 1;
q.Cinit = 1;
q.Kc = p.Kc/C0;
q.JR = p.JR*L0/(D*C0);
q.kgamma = p.kgamma*tau/L0;
q.kc = p.kc*tau/(L0*C0);
q.Tfinal = p.Tfinal/tau;

scales = struct('L0',L0,'Cinit',C0,'tau',tau);

groups = struct('J',q.JR,'kappa',q.Kc,'T',q.Tfinal, ...
    'Pe',q.kgamma,'Lambda',q.kc/q.kgamma);
if nargin > 1
    groups.a = a/L0;
    groups.Gamma = q.kgamma/groups.a;
    groups.R = q.kc/groups.a;
end
end
