function cmap = phase_fraction_colormap(n, f_max)
%PHASE_FRACTION_COLORMAP Colour map for the phase-separated fraction strip.
%   cmap = PHASE_FRACTION_COLORMAP(n, f_max) returns an n x 3 colour map for
%   fractions from 0 to f_max (use the same f_max as 'FracMax' in
%   PLOT_FILLING_STATE). Colours are tied to absolute fractions, not to
%   the scale, so they mean the same thing in every figure:
%
%     f = 0            white   (nothing phase separated)
%     f ~ 0.01         yellow  (one or two particles: sequential)
%     f ~ 0.05         green   (small clusters)
%     f ~ 0.1          teal    (large clusters)
%     f ~ 0.3          blue
%     f -> 1           purple  (collective)
%
%   The hues follow viridis (reversed), so lightness still decreases
%   monotonically with f and the strip reads correctly in greyscale.
%
%   Example:
%     cmap = phase_fraction_colormap(1024, 1);
%     plot_filling_state(sols, 'FracMax', 1, 'FracColormap', cmap);
if nargin < 1 || isempty(n), n = 1024; end
if nargin < 2 || isempty(f_max), f_max = 1; end

nodes = [0     0.01  0.05  0.10  0.30  1   ];
cols  = [0.99  0.91  0.14;     % yellow
         0.99  0.91  0.14;     % yellow up to f = 0.01
         0.37  0.79  0.38;     % green
         0.13  0.57  0.55;     % teal
         0.23  0.32  0.55;     % blue
         0.27  0.00  0.33];    % purple

f = linspace(0, f_max, n)';
cmap = interp1(nodes, cols, min(f, 1));
cmap(1, :) = [1 1 1];          % exactly zero stays white
end
