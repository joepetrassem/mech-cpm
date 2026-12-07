function [fig, ax] = plot_filling_state(sols, varargin)
%PLOT_FILLING_STATE Filling ratio of every group coloured by phase state, with a phase-fraction strip.
%
%   PLOT_FILLING_STATE(sol) draws one row: c_avg^(i)/c_m of every size
%   group against time, with each line grey while the group is single phase
%   (s = 0) and red while it is phase separated (s = +/-1). A thin strip
%   under the axes is shaded in blue by the number fraction of particles
%   that are phase separated at each time (darker = larger fraction).
%
%   PLOT_FILLING_STATE({sol1, sol2, sol3}) stacks one row per solution,
%   top to bottom, in a single figure sized for a two-column JES figure
%   (17.8 cm wide, 8 pt text). All rows share the time axis and the shading
%   scale of the strips, so the rows can be compared directly. Each row is
%   labelled a), b), ... followed by its label (default: "\Lambda = ...").
%
%   [fig, ax] = PLOT_FILLING_STATE(...) returns the figure and a struct
%   array with fields main and strip (the two axes of each row).
%
%   Name-value options
%     'Labels'       Cell array of row labels (tex). Default: \Lambda = <value>.
%     'FracMax'      Upper limit of the strip shading. Default: the largest
%                    phase-separated fraction over all rows, rounded up.
%     'ShowCritical' Draw the coherency spinodal (dashed) and binodal
%                    (dotted) concentrations of each row. Default true.
%     'ShowMosaic'   Draw the mosaic spinodal, mu_chem'(c) = 0 (dash-dot).
%                    Default false.
%     'Highlight'    Group indices to draw thicker. Default [].
%     'Width'        Figure width in cm. Default 17.8 (JES two-column).
%                    The legend and colour bar share the top margin, which
%                    needs about 16 cm; narrower figures will overlap.
%     'MainHeight'   Height of each c_avg axes in cm. Default 3.4.
%     'StripHeight'  Height of each strip in cm. Default 0.55.
%     'FontSize'     Default 8 (pt), which keeps capitals above 1.6 mm.
%     'FontName'     Default 'Arial'.
%     'SaveAs'       File name; .png, .tif, .jpg or .pdf (vector), written
%                    with EXPORTGRAPHICS. Default '' (no export).
%     'Resolution'   Raster export resolution in dpi. Default 300.
%     'Visible'      'on' (default) or 'off'. If the true-size figure is
%                    taller than the screen, it is drawn scaled down to fit
%                    and exported at a correspondingly higher dpi, so the
%                    exported pixels match a true-size 300 dpi image.
%     'MaxPoints'    Target number of time samples drawn per row. Long runs
%                    are thinned for plotting only: every change of phase
%                    state and the minimum and maximum of every group in
%                    each time bin are kept, so narrow spikes, retreats and
%                    the strip are preserved. Default 4000; Inf disables.
%
%   Example
%     sols = run_parameter_sweep('Lambda', [0 1 1.6], 'n_groups', 50, 'c_rate', 1/500);
%     plot_filling_state(sols, 'SaveAs', 'figure5.png');
%
%   See also PLOT_FILLING_RATIO, PLOT_PHASE_FRACTION, PLOT_FILLING_SPREAD.

if isstruct(sols), sols = num2cell(sols); end
nr = numel(sols);

ip = inputParser;
ip.FunctionName = mfilename;
addParameter(ip, 'Labels', {}, @(x) iscell(x) || isstring(x));
addParameter(ip, 'FracMax', [], @(x) isempty(x) || (isscalar(x) && x > 0));
addParameter(ip, 'ShowCritical', true, @(x) islogical(x) || isnumeric(x));
addParameter(ip, 'ShowMosaic', false, @(x) islogical(x) || isnumeric(x));
addParameter(ip, 'Highlight', [], @isnumeric);
addParameter(ip, 'Width', 17.8, @(x) isscalar(x) && x > 0);
addParameter(ip, 'MainHeight', 3.4, @(x) isscalar(x) && x > 0);
addParameter(ip, 'StripHeight', 0.55, @(x) isscalar(x) && x > 0);
addParameter(ip, 'FontSize', 8, @(x) isscalar(x) && x > 0);
addParameter(ip, 'FontName', 'Arial', @(x) ischar(x) || isstring(x));
addParameter(ip, 'SaveAs', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Resolution', 300, @(x) isscalar(x) && x > 0);
addParameter(ip, 'MaxPoints', 4000, @(x) isscalar(x) && x >= 10);
addParameter(ip, 'Debug', false, @(x) islogical(x) || isnumeric(x));
addParameter(ip, 'Visible', 'on', @(x) any(strcmpi(char(x), {'on', 'off'})));
parse(ip, varargin{:});
o = ip.Results;
labels = cellstr(o.Labels);

% ------------------------------------------------------------- colours --
grey  = [0.72 0.72 0.72];
red   = [0.80 0.10 0.10];
ref   = [0.25 0.25 0.25];
cmap  = interp1([0 0.5 1], [1 1 1; 0.42 0.68 0.84; 0.03 0.19 0.42], ...
                linspace(0, 1, 256));     % white -> light blue -> dark blue

% ---------------------------------------------- data common to all rows --
frac = cell(nr, 1);
t_max = 0;
for k = 1:nr
    N = sols{k}.params.N_part(:);
    frac{k} = double(sols{k}.s ~= 0)*N/sum(N);    % number fraction, nt x 1
    t_max = max(t_max, sols{k}.t(end)/3600);
end
f_max = o.FracMax;
if isempty(f_max)
    f_max = max(cellfun(@max, frac));
    if f_max <= 0
        f_max = 1;
    elseif f_max < 0.2
        f_max = ceil(f_max/0.02)*0.02;
    else
        f_max = min(1, ceil(f_max/0.1)*0.1);
    end
end
c_mosaic = [];
if o.ShowMosaic, c_mosaic = mosaic_spinodals(); end

% ------------------------------------------------------- layout (cm) --
L  = 1.30;  R  = 0.30;            % left/right margins
T  = 1.25;  B  = 0.95;            % top margin (legend, colour bar), bottom (x label)
g1 = 0.08;                        % gap between a row's axes and its strip
g2 = 0.30;                        % gap between rows
hM = o.MainHeight;  hS = o.StripHeight;
W  = o.Width;  Wp = W - L - R;
H  = T + B + nr*(hM + g1 + hS) + (nr - 1)*g2;

% Never open a window larger than the screen: in R2025a an oversized
% figure can stall the first draw (and so any export). If the true-size
% figure does not fit, the whole layout (lengths, fonts, line widths) is
% drawn at scale sc < 1 and exported at Resolution/sc dpi, which gives
% exactly the same pixels as a true-size export at Resolution dpi. Placed
% at its intended width (17.8 cm), the image therefore has 8 pt text.
units0 = get(groot, 'Units');
set(groot, 'Units', 'centimeters');
scr = get(groot, 'ScreenSize');
set(groot, 'Units', units0);
bar_cm = 3.0;                                  % title bar, toolbar and taskbar
sc = min([1, (scr(4) - bar_cm)/H, (scr(3) - 1)/W]);
L = sc*L;  R = sc*R;  T = sc*T;  B = sc*B;  g1 = sc*g1;  g2 = sc*g2;
hM = sc*hM;  hS = sc*hS;  W = sc*W;  Wp = sc*Wp;  H = sc*H;
fs = sc*o.FontSize;

pos = [scr(1) + 0.5, max(scr(2) + 0.5, scr(2) + scr(4) - bar_cm - H + 0.5), W, H];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', pos, ...
    'Visible', lower(char(o.Visible)), 'InvertHardcopy', 'off');
set(fig, 'DefaultAxesFontSize', fs, 'DefaultAxesFontName', o.FontName, ...
    'DefaultTextFontSize', fs, 'DefaultTextFontName', o.FontName, ...
    'DefaultLegendFontSize', fs, 'DefaultLegendFontName', o.FontName);

dbg = @(msg) debug_step(o.Debug, msg);
dbg('empty figure');
ax = struct('main', cell(nr, 1), 'strip', cell(nr, 1));
for k = 1:nr
    sol = sols{k};
    p   = sol.params;
    keep = thin_indices(sol.theta, sol.s, o.MaxPoints);
    t   = sol.t(keep)/3600;  t = t(:);
    th  = sol.theta(keep, :);
    s   = sol.s(keep, :);
    fk  = frac{k}(keep);

    y_main  = H - T - (k - 1)*(hM + g1 + hS + g2) - hM;
    y_strip = y_main - g1 - hS;

    % ----------------------------------------------------- main axes --
    am = axes(fig, 'Units', 'centimeters', 'Position', [L y_main Wp hM]);
    hold(am, 'on'); box(am, 'on'); grid(am, 'on');
    set(am, 'Layer', 'top', 'LineWidth', sc*0.5, 'GridAlpha', 0.12, ...
        'XLim', [0 t_max], 'YLim', [0 1], 'YTick', 0:0.25:1, ...
        'XTickLabel', {}, ...
        'TickLength', [0.006 0.006]);
    dbg(sprintf('row %d: main axes', k));

    plot(am, t, th, '-', 'Color', grey, 'LineWidth', sc*0.5, 'HandleVisibility', 'off');
    dbg(sprintf('row %d: grey particle lines (%d x %d)', k, size(th, 1), size(th, 2)));
    plot(am, t, masked(th, s ~= 0), '-', 'Color', red, 'LineWidth', sc*0.8, 'HandleVisibility', 'off');
    dbg(sprintf('row %d: red segments', k));

    % Reference concentrations, drawn over the particle lines
    if o.ShowCritical && isfield(p, 'phase_separation') && p.phase_separation
        draw_hlines(am, p.c_sp, '--', ref, sc*0.6);
        draw_hlines(am, p.c_b,  ':',  ref, sc*0.8);
    end
    if ~isempty(c_mosaic)
        draw_hlines(am, c_mosaic, '-.', ref, sc*0.6);
    end

    dbg(sprintf('row %d: reference lines', k));
    hl = o.Highlight(o.Highlight >= 1 & o.Highlight <= size(th, 2));
    for i = hl(:)'
        plot(am, t, th(:, i), '-', 'Color', [0 0 0], 'LineWidth', sc*1.2, 'HandleVisibility', 'off');
        plot(am, t, masked(th(:, i), s(:, i) ~= 0), '-', 'Color', red, 'LineWidth', sc*1.5, 'HandleVisibility', 'off');
    end

    if k <= numel(labels) && ~isempty(labels{k})
        lab = labels{k};
    else
        lab = sprintf('\\Lambda = %g', p.Lambda);
    end
    text(am, 0.006, 0.955, sprintf('%c) %s', 'a' + k - 1, lab), 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
        'BackgroundColor', 'w', 'Margin', 1, 'Interpreter', 'tex');
    dbg(sprintf('row %d: panel label', k));
    ylabel(am, 'c_{\rm avg}^{(i)}', 'Interpreter', 'tex');
    dbg(sprintf('row %d: y label', k));

    % --------------------------------------------------------- strip --
    as = axes(fig, 'Units', 'centimeters', 'Position', [L y_strip Wp hS]);
    image(as, 'XData', [0 t_max], 'YData', 0.5, 'CData', strip_row(t, fk, t_max, 3000), ...
        'CDataMapping', 'scaled');            % one-row image: cheap to draw and export
    colormap(as, cmap);
    set(as, 'CLim', [0 f_max], 'XLim', [0 t_max], 'YLim', [0 1], 'YDir', 'normal', 'YTick', [], ...
        'Box', 'on', 'Layer', 'top', 'LineWidth', sc*0.5, 'TickLength', [0.006 0.006], ...
        'XGrid', 'off', 'YGrid', 'off');
    dbg(sprintf('row %d: strip image', k));
    set(as, 'XTick', get(am, 'XTick'));
    ylabel(as, 'f_{\rm ps}', 'Interpreter', 'tex', 'Rotation', 0, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
    if k < nr
        set(as, 'XTickLabel', {});
    else
        xlabel(as, 'Time (h)');
    end

    dbg(sprintf('row %d: strip labels', k));
    ax(k).main  = am;
    ax(k).strip = as;
end
% No linkaxes: every axes already has XLim = [0 t_max], and linkaxes forces a
% limit recalculation over all line data, which is very slow for long runs.

% --------------------------------------------- legend and colour bar --
am = ax(1).main;
h = gobjects(0);
h(end+1) = plot(am, NaN, NaN, '-', 'Color', grey, 'LineWidth', sc*1.0, 'DisplayName', 'Single phase');
h(end+1) = plot(am, NaN, NaN, '-', 'Color', red,  'LineWidth', sc*1.0, 'DisplayName', 'Phase separated');
if o.ShowCritical && any(cellfun(@(x) isfield(x.params, 'phase_separation') && x.params.phase_separation, sols))
    h(end+1) = plot(am, NaN, NaN, '--', 'Color', ref, 'LineWidth', sc*0.6, 'DisplayName', 'Coherency spinodal');
    h(end+1) = plot(am, NaN, NaN, ':',  'Color', ref, 'LineWidth', sc*0.8, 'DisplayName', 'Binodal');
end
if ~isempty(c_mosaic)
    h(end+1) = plot(am, NaN, NaN, '-.', 'Color', ref, 'LineWidth', sc*0.6, 'DisplayName', 'Mosaic spinodal');
end
pos_main = get(am, 'Position');
lg = legend(am, h, 'NumColumns', 2, 'Box', 'off', 'Interpreter', 'tex', 'AutoUpdate', 'off');
lg.ItemTokenSize = sc*[14 8];
lg.FontSize = fs;
lg.Units = 'centimeters';
lg.Position(1:2) = [L - sc*0.15, H - lg.Position(4) - sc*0.05];

dbg('legend');

% Colour scale drawn as a small image axes rather than a colorbar object,
% so that nothing re-lays out the hand-placed axes.
cb_w = min(sc*3.6, 0.3*Wp);
ac = axes(fig, 'Units', 'centimeters', 'Position', [W - R - cb_w, H - T + sc*0.12, cb_w, sc*0.16]);
image(ac, 'XData', [0 f_max], 'YData', 0.5, 'CData', linspace(0, f_max, 256), ...
    'CDataMapping', 'scaled');
colormap(ac, cmap);
set(ac, 'CLim', [0 f_max], 'XLim', [0 f_max], 'YLim', [0 1], 'YDir', 'normal', 'YTick', [], ...
    'XTick', linspace(0, f_max, 3), 'XAxisLocation', 'top', 'TickDir', 'out', ...
    'TickLength', [0.03 0.03], 'Box', 'on', 'Layer', 'top', 'LineWidth', sc*0.5);
xlabel(ac, 'Phase-separated fraction, f_{\rm ps}', 'Interpreter', 'tex');
dbg('colour scale');

% --------------------------------------------------------------- export --
if strlength(string(o.SaveAs)) > 0
    file = char(o.SaveAs);
    [~, ~, ext] = fileparts(file);
    dpi = ceil(o.Resolution/sc);   % exportgraphics needs an integer; ceil keeps >= Resolution at true size
    if strcmpi(ext, '.pdf')
        exportgraphics(fig, file, 'ContentType', 'vector', 'BackgroundColor', 'white');
    else
        exportgraphics(fig, file, 'Resolution', dpi, 'BackgroundColor', 'white');
    end
    if sc < 1
        fprintf(['plot_filling_state: drawn at %.0f%% of true size to fit the screen; ' ...
                 'exported at %d dpi = %d dpi at %.1f cm wide.\n'], ...
                100*sc, dpi, round(dpi*sc), W/sc);
    end
end
end

% =========================================================================
function debug_step(on, msg)
% With 'Debug', true: draw after each stage, so a stall names its stage.
if ~on, return, end
fprintf('[plot_filling_state] drawing after: %s ... ', msg);
drawnow;
fprintf('ok\n');
end

function row = strip_row(t, f, t_max, nb)
% Phase-separated fraction on nb equal time bins spanning [0, t_max]. Each
% bin takes the larger of the value in force at its centre and the largest
% sample that starts inside it, so bursts shorter than a bin stay visible.
t = t(:);  f = f(:);
tc = ((1:nb) - 0.5)*t_max/nb;
[tu, iu] = unique(t, 'last');
row = interp1(tu, f(iu), tc, 'previous', 0);
bin = min(nb, max(1, floor(t/t_max*nb) + 1));
row = max(row, accumarray(bin, f, [nb 1], @max, 0)');
end

function idx = thin_indices(th, s, max_points)
% Row indices to draw. Keeps the first and last samples, both samples
% either side of every change of phase state (any group), and in each of
% about max_points/2 bins the first, last, minimum and maximum sample of
% every group. Smooth stretches therefore collapse to a few points while
% spikes and switches are kept exactly.
nt = size(th, 1);
if ~isfinite(max_points) || nt <= max_points
    idx = (1:nt)';
    return
end
sw = find(any(diff(s, 1, 1) ~= 0, 2));                % last sample before each switch
keep = false(nt, 1);
keep([1, nt]) = true;
keep(sw) = true;  keep(sw + 1) = true;
edges = round(linspace(1, nt + 1, round(max_points/2) + 1));
for b = 1:numel(edges) - 1
    r = edges(b):edges(b + 1) - 1;
    if isempty(r), continue, end
    [~, imin] = min(th(r, :), [], 1);
    [~, imax] = max(th(r, :), [], 1);
    keep(r([1, end])) = true;
    keep(r(imin)) = true;
    keep(r(imax)) = true;
end
idx = find(keep);
end

function y = masked(y, keep)
% Keep the entries where keep is true and blank the rest, so that the
% remaining samples plot as separate line segments.
y(~keep) = NaN;
end

function draw_hlines(ax, c, style, col, lw)
for v = c(:)'
    if isfinite(v)
        plot(ax, ax.XLim, [v v], style, 'Color', col, 'LineWidth', lw, 'HandleVisibility', 'off');
    end
end
end

function c0 = mosaic_spinodals()
% Concentrations where the homogeneous chemical potential is stationary,
% mu_chem'(c) = 0: the onset of the inter-particle (mosaic) instability.
c  = linspace(1e-4, 1 - 1e-4, 2001);
d  = mu_chem_prime(c);
k  = find(sign(d(1:end-1)) ~= sign(d(2:end)));
c0 = zeros(1, numel(k));
for j = 1:numel(k)
    c0(j) = fzero(@mu_chem_prime, c([k(j), k(j) + 1]));
end
end
