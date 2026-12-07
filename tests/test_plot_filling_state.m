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

% -------------------------------------------------------------------------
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
