function tests = test_plot_filling_state
%TEST_PLOT_FILLING_STATE Layout, colouring and strip of PLOT_FILLING_STATE on synthetic solutions.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fileparts(fileparts(mfilename('fullpath'))));
setup_paths();
testCase.TestData.visible = get(groot, 'defaultFigureVisible');
set(groot, 'defaultFigureVisible', 'off');
end

function teardownOnce(testCase)
close all force;
set(groot, 'defaultFigureVisible', testCase.TestData.visible);
end

function test_stacked_rows_jes_size(testCase)
sols = {fake_sol(0, true), fake_sol(1, true), fake_sol(2, false)};
[fig, ax] = plot_filling_state(sols);
verifyNumElements(testCase, ax, 3);
fig.Units = 'centimeters';
sc = fig.Position(3)/17.8;                      % < 1 only if the screen is too small
verifyLessThanOrEqual(testCase, sc, 1 + 1e-9);
verifyEqual(testCase, ax(1).main.FontSize, 8*sc, 'AbsTol', 1e-6);   % 8 pt at true size
% Rows stacked top to bottom, each strip directly under its main axes
for k = 1:3
    pm = ax(k).main.Position;  ps = ax(k).strip.Position;
    verifyLessThan(testCase, ps(2) + ps(4), pm(2) + 1e-6);
    if k > 1
        verifyLessThan(testCase, ax(k).main.Position(2), ax(k-1).strip.Position(2));
    end
end
% Only the bottom strip carries x tick labels
verifyEmpty(testCase, ax(1).strip.XTickLabel);
verifyNotEmpty(testCase, ax(3).strip.XTickLabel);
end

function test_strip_holds_number_fraction(testCase)
sol = fake_sol(1, true);
[~, ax] = plot_filling_state(sol, 'FracMax', 0.5);
img = findobj(ax.strip, 'Type', 'image');
N = sol.params.N_part(:);
f = double(sol.s ~= 0)*N/sum(N);
verifyEqual(testCase, max(img.CData), max(f), 'AbsTol', 1e-12);   % peak fraction preserved
verifyEqual(testCase, min(img.CData), min(f), 'AbsTol', 1e-12);
verifyEqual(testCase, ax.strip.CLim, [0 0.5]);
end

function test_coloured_segments_only_where_phase_separated(testCase)
sol = fake_sol(1, true);
[~, ax] = plot_filling_state(sol, 'ShowCritical', false);
lines = findobj(ax.main, 'Type', 'line', '-and', 'HandleVisibility', 'off');
red = lines(arrayfun(@(h) isequal(round(h.Color, 2), [0.80 0.10 0.10]) && h.LineWidth == 0.8, lines));
for h = red'
    j = find(arrayfun(@(i) isequaln(h.YData(:), masked_col(sol, i)), 1:size(sol.theta, 2)), 1);
    verifyNotEmpty(testCase, j);
end
end

function test_no_reference_lines_without_phase_separation(testCase)
[~, ax] = plot_filling_state(fake_sol(2, false));
dashed = findobj(ax.main, 'Type', 'line', 'LineStyle', '--');
verifyEmpty(testCase, dashed);    % legend proxies are only added when some row phase-separates
end

function test_small_fractions_visible_on_full_scale(testCase)
[~, ax] = plot_filling_state(fake_sol(1, true), 'FracMax', 1);
cm = colormap(ax.strip);
verifyEqual(testCase, cm(1, :), [1 1 1]);                 % zero stays white
verifyLessThan(testCase, mean(cm(2, :)), 0.95);           % any nonzero fraction is tinted
i10 = 1 + ceil(0.1*(size(cm, 1) - 1));
verifyLessThan(testCase, mean(cm(i10, :)), 0.7);          % f = 0.1 is mid blue, not washed out
end

function test_small_scale_stays_linear(testCase)
% On a small scale the map is linear, so clusters and single packets differ
[~, ax] = plot_filling_state(fake_sol(1, true), 'FracMax', 0.08);
cm = colormap(ax.strip);
n = size(cm, 1);
i25 = 1 + ceil(0.25*(n - 1));  i50 = 1 + ceil(0.5*(n - 1));  i90 = 1 + ceil(0.9*(n - 1));
verifyEqual(testCase, cm(i50, :), [0.42 0.68 0.84], 'AbsTol', 0.01);   % mid blue at half the scale
verifyGreaterThan(testCase, mean(cm(i25, :)) - mean(cm(i90, :)), 0.3);
end

function test_yield_shading_for_plastic_shell(testCase)
sol = fake_plastic_sol();
[fig, ax] = plot_filling_state(sol);
img = findobj(ax.main, 'Type', 'image');
verifyNumElements(testCase, img, 1);
rgb = squeeze(img.CData(1, :, :));                        % nb x 3
yc = [0.99 0.90 0.74];
verifyTrue(testCase, any(all(abs(rgb - yc) < 1e-9, 2)));  % fully yielded somewhere
verifyTrue(testCase, any(all(rgb == 1, 2)));              % white where not yielded
lg = findobj(fig, 'Type', 'legend');
verifyTrue(testCase, any(strcmp(lg.String, 'Shell yielded')));
% Shading lies under the particle lines
kids = ax.main.Children;
verifyGreaterThan(testCase, find(kids == img), find(strcmp(get(kids, 'Type'), 'line'), 1));
end

function test_no_yield_shading_without_plastic_shell(testCase)
[~, ax] = plot_filling_state(fake_sol(1, true));
verifyEmpty(testCase, findobj(ax.main, 'Type', 'image'));
[~, ax] = plot_filling_state(fake_plastic_sol(), 'ShowYield', false);
verifyEmpty(testCase, findobj(ax.main, 'Type', 'image'));
end

function test_colour_scale_ticks(testCase)
fig = plot_filling_state(fake_sol(1, true), 'FracMax', 1, 'FracTicks', [0 0.1 0.5 1 2]);
ac = findobj(fig, 'Type', 'axes', 'XAxisLocation', 'top');
verifyNumElements(testCase, ac, 1);
verifyEqual(testCase, ac.XTick, [0 0.1 0.5 1]);           % ticks beyond FracMax dropped
fig = plot_filling_state(fake_sol(1, true), 'FracMax', 1);
ac = findobj(fig, 'Type', 'axes', 'XAxisLocation', 'top');
verifyEqual(testCase, ac.XTick, [0 0.5 1]);               % default unchanged
end

function test_phase_fraction_colormap(testCase)
cm = phase_fraction_colormap(1024, 1);
verifySize(testCase, cm, [1024 3]);
verifyEqual(testCase, cm(1, :), [1 1 1]);                 % zero is white
verifyEqual(testCase, cm(2, :), [0.99 0.91 0.14], 'AbsTol', 1e-12);   % any nonzero fraction is yellow
f = linspace(0, 1, 1024);
[~, i10] = min(abs(f - 0.1));
verifyEqual(testCase, cm(i10, :), [0.13 0.57 0.55], 'AbsTol', 0.01); % teal at f = 0.1
end

function test_stress_panel(testCase)
sol = fake_plastic_sol();
[~, ax] = plot_filling_state(sol);
verifyEmpty(testCase, ax(1).stress);                      % off by default
[~, ax] = plot_filling_state(sol, 'ShowStress', true);
at = ax(1).stress;
verifyNotEmpty(testCase, at);
% Same width and time axis as the c_avg axes, and below the strip
verifyEqual(testCase, at.Position([1 3]), ax(1).main.Position([1 3]), 'AbsTol', 1e-9);
verifyEqual(testCase, at.XLim, ax(1).main.XLim);
verifyLessThan(testCase, at.Position(2), ax(1).strip.Position(2));
verifyEqual(testCase, at.YLim, 1.15*0.8*[-1 1], 'AbsTol', 1e-9);
% Dashed lines at +/- sigma_y, yield shading, time label on the stress axes
dashed = findobj(at, 'Type', 'line', 'LineStyle', '--');
verifyEqual(testCase, sort(cellfun(@(y) y(1), get(dashed, 'YData'))), [-0.8; 0.8]);
verifyNumElements(testCase, findobj(at, 'Type', 'image'), 1);
verifyEqual(testCase, at.XLabel.String, 'Time (h)');
verifyEmpty(testCase, ax(1).strip.XLabel.String);
% With the stress panel, the shading moves off the c_avg axes by default
verifyEmpty(testCase, findobj(ax(1).main, 'Type', 'image'));
[~, ax] = plot_filling_state(sol, 'ShowStress', true, 'YieldShadeAxes', 'both');
verifyNumElements(testCase, findobj(ax(1).main, 'Type', 'image'), 1);
verifyNumElements(testCase, findobj(ax(1).stress, 'Type', 'image'), 1);
end

% -------------------------------------------------------------------------
function sol = fake_plastic_sol()
% fake_sol with a plastic shell that is yielded (in compression) between
% 5 h and 15 h and elastic otherwise.
sol = fake_sol(1, true);
th = sol.t/3600;
sol.sig_ext = zeros(size(sol.theta));
sol.sig_ext(th > 5 & th < 15, :) = -0.8;
sol.sig_ext(th >= 15 & th < 16, :) = -0.5;               % unloading: not yielded
sol.params.external_medium = 'plastic';
sol.params.sigma_y = 0.8;
end

function y = masked_col(sol, i)
y = sol.theta(:, i);
y(sol.s(:, i) == 0) = NaN;
end

function sol = fake_sol(Lambda, separates)
% Three groups that fill one after another; group i is phase separated
% (s = 1) while its filling ratio is between 0.3 and 0.8.
t = linspace(0, 3600*30, 600)';
n = 3;
theta = zeros(numel(t), n);
for i = 1:n
    theta(:, i) = min(max((t/3600 - 10*(i - 1))/10, 0.01), 0.99);
end
s = zeros(size(theta));
if separates
    s(theta > 0.3 & theta < 0.8) = 1;
end
params = struct('Lambda', Lambda, 'N_part', [1; 2; 1], 'phase_separation', separates, ...
    'c_sp', [0.3 0.7], 'c_b', [0.15 0.85]);
if ~separates
    params.c_sp = [NaN NaN];  params.c_b = [NaN NaN];
end
sol = struct('t', t, 'theta', theta, 's', s, 'params', params);
end
