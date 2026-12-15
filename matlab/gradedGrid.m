function S0 = gradedGrid(L0, a, DeltaL, hmax, ratio)
%GRADEDGRID Reference grid on [0,L0] graded geometrically from S0 = 0.
%
% The growth region 0 <= s <= a is stretched by about exp(DeltaL/a), so
% its reference length shrinks to about a*exp(-DeltaL/a), where DeltaL is
% the total length gained. The first spacing is a tenth of that, and the
% spacing grows by the factor `ratio` up to `hmax` (default L0/400).

if nargin < 4, hmax = L0/400; end
if nargin < 5, ratio = 1.05; end

h = min(hmax, a*exp(-DeltaL/a)/10);
S0 = 0;
while S0(end) + h < L0
    S0(end+1,1) = S0(end) + h; %#ok<AGROW>
    h = min(h*ratio, hmax);
end
if L0 - S0(end) < 0.5*h
    S0(end) = L0;
else
    S0(end+1,1) = L0;
end
end
