function [fig, ax] = plot_filling_state(sols, varargin)
%PLOT_FILLING_STATE Filling ratio of every group coloured by phase state, with a phase-fraction strip.
%
%   PLOT_FILLING_STATE(sol) draws one row: c_avg^(i)/c_m of every size
%   group against time, with each line grey while the group is single phase
%   (s = 0) and red while it is phase separated (s = +/-1). A thin strip
%   under the axes is shaded in blue by the number fraction of particles
%   that are phase separated at each time (darker = larger fraction). Zero
%   is white and any nonzero fraction is at least pale blue. The shading is
%   linear in the fraction, with the mid blue at a fraction of 0.1 or at
%   half the scale, whichever is smaller: small scales (e.g. 0.08) keep
%   clusters and single packets distinct, and on a scale of 1 fractions of
%   about 0.1 are not washed out.
%
%   For a plastic external medium (params.external_medium = 'plastic',
%   sigma_y > 0), the background of the c_avg axes is shaded wherever the
%   shells are yielded, |sig_ext| >= (1 - YieldTol)*sigma_y. The shade is
%   blended in proportion to the number fraction of particles whose shell
%   is yielded, so a fully yielded ensemble gives the full YieldColor.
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
%     'ShowYield'    Shade the background where the plastic shells are
%                    yielded: 'auto' (default; rows with a plastic medium
%                    and a sig_ext field), true or false.
%     'YieldTol'     Relative tolerance for counting a shell as yielded.
%                    Default 0.05 (|sig_ext| within 5% of sigma_y).
%     'YieldColor'   RGB of a fully yielded background. Default light amber
%                    [0.99 0.90 0.74].
%     'FracColormap' n x 3 colour map for the strip and its colour scale.
%                    Default: white at 0, pale -> mid blue at min(0.1,
%                    FracMax/2) -> dark blue at FracMax.
%     'ShowStress'   Add an axes of the external stress sig_ext of every
%                    group below each row's strip, on the same time axis
%                    and width (grey single phase, red phase separated,
%                    dashed lines at +/- sigma_y for a plastic shell, and
%                    the same yield shading). Default false.
%     'YieldShadeAxes' Which axes carry the yield shading: 'auto' (default:
%                    the stress axes when ShowStress is on, otherwise the
%                    c_avg axes), 'main', 'stress' or 'both'.
%     'StressHeight' Height of the stress axes in cm. Default 2.2.
%     'StressLabel'  y label of the stress axes. Default
%                    '\sigma_{rr}^{\rm ext}'.
%     'FracTicks'    Tick positions on the colour scale, e.g. [0 0.1 0.5 1]
%                    to mark the low fractions a non-linear colour map
%                    resolves. Default [] (0, FracMax/2, FracMax).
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
addParameter(ip, 'ShowYield', 'auto', @valid_show_yield);
addParameter(ip, 'YieldTol', 0.05, @(x) isscalar(x) && x >= 0 && x < 1);
addParameter(ip, 'YieldColor', [0.99 0.90 0.74], @(x) isnumeric(x) && numel(x) == 3 && all(x >= 0 & x <= 1));
addParameter(ip, 'ShowStress', false, @(x) isscalar(x) && (islogical(x) || isnumeric(x)));
addParameter(ip, 'YieldShadeAxes', 'auto', @(x) any(strcmpi(char(x), {'auto', 'main', 'stress', 'both'})));
addParameter(ip, 'StressHeight', 2.2, @(x) isscalar(x) && x > 0);
addParameter(ip, 'StressLabel', '\sigma_{rr}^{\rm ext}', @(x) ischar(x) || isstring(x));
addParameter(ip, 'FracTicks', [], @(x) isempty(x) || (isnumeric(x) && isvector(x)));
addParameter(ip, 'FracColormap', [], @(x) isempty(x) || (isnumeric(x) && size(x, 2) == 3 && size(x, 1) >= 2));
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
yc = o.YieldColor(:)';
ycl = 0.75*yc;                    % darker shade of the yield colour for the +/- sigma_y lines
any_yield = false;
any_sigy  = false;
show_stress = logical(o.ShowStress);
shade_on = lower(char(o.YieldShadeAxes));
if strcmp(shade_on, 'auto')
    if show_stress, shade_on = 'stress'; else, shade_on = 'main'; end
end
shade_main   = any(strcmp(shade_on, {'main', 'both'}));
shade_stress = show_stress && any(strcmp(shade_on, {'stress', 'both'}));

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
if isempty(o.FracColormap)
    cmap = frac_colormap(256, f_max);     % see FRAC_COLORMAP
else
    cmap = o.FracColormap;
end
c_mosaic = [];
if o.ShowMosaic, c_mosaic = mosaic_spinodals(); end

% ------------------------------------------------------- layout (cm) --
L  = 1.30;  R  = 0.30;            % left/right margins
T  = 1.25;  B  = 0.95;            % top margin (legend, colour bar), bottom (x label)
g1 = 0.08;                        % gap between a row's axes and its strip
g2 = 0.30;                        % gap between rows
g3 = 0.15;                        % gap between a strip and its stress axes
hM = o.MainHeight;  hS = o.StripHeight;  hT = o.StressHeight*show_stress;
W  = o.Width;  Wp = W - L - R;
hR = hM + g1 + hS + show_stress*(g3 + hT);      % height of one row
H  = T + B + nr*hR + (nr - 1)*g2;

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
L = sc*L;  R = sc*R;  T = sc*T;  B = sc*B;  g1 = sc*g1;  g2 = sc*g2;  g3 = sc*g3;
hM = sc*hM;  hS = sc*hS;  hT = sc*hT;  hR = sc*hR;  W = sc*W;  Wp = sc*Wp;  H = sc*H;
fs = sc*o.FontSize;

pos = [scr(1) + 0.5, max(scr(2) + 0.5, scr(2) + scr(4) - bar_cm - H + 0.5), W, H];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', pos, ...
    'Visible', lower(char(o.Visible)), 'InvertHardcopy', 'off');
set(fig, 'DefaultAxesFontSize', fs, 'DefaultAxesFontName', o.FontName, ...
    'DefaultTextFontSize', fs, 'DefaultTextFontName', o.FontName, ...
    'DefaultLegendFontSize', fs, 'DefaultLegendFontName', o.FontName);

dbg = @(msg) debug_step(o.Debug, msg);
dbg('empty figure');
ax = struct('main', cell(nr, 1), 'strip', cell(nr, 1), 'stress', cell(nr, 1));
for k = 1:nr
    sol = sols{k};
    p   = sol.params;
    keep = thin_indices(sol.theta, sol.s, o.MaxPoints);
    t   = sol.t(keep)/3600;  t = t(:);
    th  = sol.theta(keep, :);
    s   = sol.s(keep, :);
    fk  = frac{k}(keep);

    y_main   = H - T - (k - 1)*(hR + g2) - hM;
    y_strip  = y_main - g1 - hS;
    y_stress = y_strip - g3 - hT;

    % ----------------------------------------------------- main axes --
    am = axes(fig, 'Units', 'centimeters', 'Position', [L y_main Wp hM]);
    hold(am, 'on'); box(am, 'on'); grid(am, 'on');
    set(am, 'Layer', 'top', 'LineWidth', sc*0.5, 'GridAlpha', 0.12, ...
        'XLim', [0 t_max], 'YLim', [0 1], 'YDir', 'normal', 'YTick', 0:0.25:1, ...
        'XTickLabel', {}, ...
        'TickLength', [0.006 0.006]);
    dbg(sprintf('row %d: main axes', k));

    % Background shaded where the plastic shells are yielded (drawn first,
    % so the particle lines and the grid sit on top of it)
    fy = yield_fraction(sol, o.ShowYield, o.YieldTol);
    yield_img = [];
    if ~isempty(fy)
        nb = 3000;  dt = t_max/nb;
        row = strip_row(sol.t(:)/3600, fy, t_max, nb);          % full data, not thinned
        rgb = 1 - row(:).*(1 - yc);                             % blend white -> YieldColor
        yield_img = repmat(reshape(rgb, [1 nb 3]), [2 1 1]);
        if shade_main
            image(am, 'XData', [dt/2, t_max - dt/2], 'YData', [0 1], ...
                'CData', yield_img, 'HandleVisibility', 'off');
        end
        any_yield = shade_main || shade_stress;
        dbg(sprintf('row %d: yield shading', k));
    end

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
    nb = 3000;  dt = t_max/nb;
    image(as, 'XData', [dt/2, t_max - dt/2], 'YData', 0.5, 'CData', strip_row(t, fk, t_max, nb), ...
        'CDataMapping', 'scaled');            % one-row image: cheap to draw and export
    colormap(as, cmap);
    set(as, 'CLim', [0 f_max], 'XLim', [0 t_max], 'YLim', [0 1], 'YDir', 'normal', 'YTick', [], ...
        'Box', 'on', 'Layer', 'top', 'LineWidth', sc*0.5, 'TickLength', [0.006 0.006], ...
        'XGrid', 'off', 'YGrid', 'off');
    dbg(sprintf('row %d: strip image', k));
    set(as, 'XTick', get(am, 'XTick'));
    ylabel(as, 'f_{\rm ps}', 'Interpreter', 'tex', 'Rotation', 0, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
    if k < nr || show_stress
        set(as, 'XTickLabel', {});
    else
        xlabel(as, 'Time (h)');
    end
    dbg(sprintf('row %d: strip labels', k));

    % ---------------------------------------------- external stress --
    at = gobjects(0);
    if show_stress
        at = axes(fig, 'Units', 'centimeters', 'Position', [L y_stress Wp hT]);
        hold(at, 'on'); box(at, 'on'); grid(at, 'on');
        set(at, 'Layer', 'top', 'LineWidth', sc*0.5, 'GridAlpha', 0.12, ...
            'XLim', [0 t_max], 'YDir', 'normal', 'TickLength', [0.006 0.006]);
        if isfield(sol, 'sig_ext') && ~isempty(sol.sig_ext)
            sg = sol.sig_ext(keep, :);
            sy = 0;
            if isfield(p, 'external_medium') && strcmpi(p.external_medium, 'plastic') ...
                    && isfield(p, 'sigma_y') && p.sigma_y > 0
                sy = p.sigma_y;
            end
            ymax = max([1.15*sy, 1.05*max(abs(sg(:))), eps]);
            set(at, 'YLim', [-ymax ymax]);
            if ~isempty(yield_img) && shade_stress
                image(at, 'XData', [dt/2, t_max - dt/2], 'YData', [-ymax ymax], ...
                    'CData', yield_img, 'HandleVisibility', 'off');
            end
            plot(at, t, sg, '-', 'Color', grey, 'LineWidth', sc*0.5, 'HandleVisibility', 'off');
            plot(at, t, masked(sg, s ~= 0), '-', 'Color', red, 'LineWidth', sc*0.8, 'HandleVisibility', 'off');
            if sy > 0
                draw_hlines(at, [-sy sy], '--', ycl, sc*0.8);
                any_sigy = true;
            end
            for i = hl(:)'
                plot(at, t, sg(:, i), '-', 'Color', [0 0 0], 'LineWidth', sc*1.2, 'HandleVisibility', 'off');
            end
        else
            text(at, 0.5, 0.5, 'no external stress in this solution', 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'Color', [0.4 0.4 0.4]);
        end
        set(at, 'XTick', get(am, 'XTick'));
        ylabel(at, char(o.StressLabel), 'Interpreter', 'tex');
        if k < nr
            set(at, 'XTickLabel', {});
        else
            xlabel(at, 'Time (h)');
        end
        dbg(sprintf('row %d: stress axes', k));
    end

    ax(k).main   = am;
    ax(k).strip  = as;
    ax(k).stress = at;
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
if any_sigy
    h(end+1) = plot(am, NaN, NaN, '--', 'Color', ycl, 'LineWidth', sc*0.8, 'DisplayName', 'Yield stress, \pm\sigma_y');
end
if any_yield
    h(end+1) = patch(am, NaN, NaN, yc, 'EdgeColor', [0.6 0.6 0.6], 'LineWidth', sc*0.3, ...
        'DisplayName', 'Shell yielded');
end
lg = legend(am, h, 'NumColumns', max(2, ceil(numel(h)/2)), 'Box', 'off', ...
    'Interpreter', 'tex', 'AutoUpdate', 'off');   % at most two legend rows above the panels
lg.ItemTokenSize = sc*[14 8];
lg.FontSize = fs;
lg.Units = 'centimeters';
lg.Position(1:2) = [L - sc*0.15, H - lg.Position(4) - sc*0.05];

dbg('legend');

% Colour scale drawn as a small image axes rather than a colorbar object,
% so that nothing re-lays out the hand-placed axes.
cb_w = min(sc*3.6, 0.3*Wp);
ac = axes(fig, 'Units', 'centimeters', 'Position', [W - R - cb_w, H - T + sc*0.12, cb_w, sc*0.16]);
nc = max(256, size(cmap, 1));               % enough samples to show every colour
image(ac, 'XData', [0 f_max], 'YData', 0.5, 'CData', linspace(0, f_max, nc), ...
    'CDataMapping', 'scaled');
if isempty(o.FracTicks)
    cb_ticks = linspace(0, f_max, 3);
else
    cb_ticks = unique(o.FracTicks(o.FracTicks >= 0 & o.FracTicks <= f_max));
end
colormap(ac, cmap);
set(ac, 'CLim', [0 f_max], 'XLim', [0 f_max], 'YLim', [0 1], 'YDir', 'normal', 'YTick', [], ...
    'XTick', cb_ticks, 'XAxisLocation', 'top', 'TickDir', 'out', ...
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

function cmap = frac_colormap(n, f_max)
% White for f = 0, a pale blue for any nonzero fraction, then linear in f
% from light to dark blue, with the mid blue placed at f = 0.1 (absolute)
% or at half the scale, whichever comes first. For scales up to 0.2 the map
% is therefore linear, and the size of clusters and small packets stays
% distinguishable; for larger scales (up to 1) fractions of order 0.1 are
% already mid blue instead of almost white.
xm = min(0.1/f_max, 0.5);
c = [0.84 0.91 0.96;      % just above zero
     0.42 0.68 0.84;      % f = 0.1, or half the scale
     0.03 0.19 0.42];     % top
cmap = [1 1 1; interp1([0 xm 1], c, linspace(0, 1, n - 1))];
end

function fy = yield_fraction(sol, show, tol)
% Number fraction of particles whose plastic shell is yielded at each time,
% |sig_ext| >= (1 - tol)*sigma_y. Empty when shading is off or does not
% apply (no plastic medium, sigma_y = 0, or no sig_ext in the solution).
fy = [];
if islogical(show) || isnumeric(show)
    if ~show, return, end
    explicit = true;
else
    explicit = false;                                    % 'auto'
end
p = sol.params;
ok = isfield(sol, 'sig_ext') && isfield(p, 'external_medium') ...
     && strcmpi(p.external_medium, 'plastic') && isfield(p, 'sigma_y') && p.sigma_y > 0;
if ~ok
    if explicit
        warning('MechoCPM:plotFillingState', ...
            'ShowYield: no plastic shell with sigma_y > 0 and sig_ext in this solution; not shaded.');
    end
    return
end
N = p.N_part(:);
yielded = abs(sol.sig_ext) >= (1 - tol)*p.sigma_y;
fy = double(yielded)*N/sum(N);
end

function tf = valid_show_yield(x)
tf = ((ischar(x) || isstring(x)) && strcmpi(char(x), 'auto')) ...
     || (isscalar(x) && (islogical(x) || isnumeric(x)));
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
