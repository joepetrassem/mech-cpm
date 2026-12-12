%% Example 5 -- quasi-static single-particle potential (paper Fig. 3)
% No time integration: mu is evaluated along the solution branches and the
% cycling paths of one particle.
%   Fig. 3a,b : Gibbs free energy minimisers, single- and mixed-phase branches
%   Fig. 3c,d : lithiation and delithiation paths, with the metastable
%               single-phase sections, the jumps at the spinodal points and
%               the unstable states (dotted)
% For the equilibrium electrode potential Phi = -mu*R_g*T/F instead of mu,
% use plot_ocv_hysteresis(ocv, [], 'Phi').
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..'));
setup_paths();

%% Paper Fig. 3 at JES double-column size (17.8 x 13 cm, 8 pt Arial)
% The four panels are drawn into one figure with fixed axes boxes, so the
% fonts, titles and legends can be set without moving the axes, and the
% arrowheads (drawn in screen units) stay tangent to the paths. Legends are
% at fixed locations rather than 'best', which is recomputed on export.
% Set save_as to write the figure at its printed size, e.g. 'figure3.png'.
save_as = '';
fig_w = 17.8;  fig_h = 13;                  % cm, JES double column
mL = 1.30;  mR = 0.30;  gx = 1.30;          % left, right, between columns [cm]
mB = 1.00;  mT = 0.55;  gy = 1.35;          % bottom, top, between rows [cm]
aw = (fig_w - mL - mR - gx)/2;              % axes box width  (7.45 cm)
ah = (fig_h - mB - mT - gy)/2;              % axes box height (5.05 cm)

fig3 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 fig_w fig_h], ...
    'PaperUnits', 'centimeters', 'PaperSize', [fig_w fig_h], 'PaperPositionMode', 'auto');
set(fig3, 'DefaultAxesFontSize', 8, 'DefaultAxesFontName', 'Arial', ...
    'DefaultTextFontSize', 8, 'DefaultTextFontName', 'Arial', ...
    'DefaultLegendFontSize', 8, 'DefaultLegendFontName', 'Arial', ...
    'DefaultAxesTitleFontWeight', 'normal', 'DefaultAxesTitleFontSizeMultiplier', 1, ...
    'DefaultAxesLabelFontSizeMultiplier', 1);
ax3 = gobjects(4, 1);
for k = 1:4
    col = mod(k - 1, 2);  row = floor((k - 1)/2);           % a b / c d
    ax3(k) = axes(fig3, 'Units', 'centimeters', 'PositionConstraint', 'innerposition', ...
        'Position', [mL + col*(aw + gx), mB + (1 - row)*(ah + gy), aw, ah], ...
        'Box', 'on', 'LineWidth', 0.5);
end

% Fig. 3a,b: solution branches without (Lambda = 0) and with mechanics (Lambda = 0.99)
Lambdas = [0, 0.99];
for k = 1:2
    ocv = compute_ocv_hysteresis(set_parameters(default_parameters(), 'Lambda', Lambdas(k)), 0);
    plot_gibbs_minimisers(ocv, ax3(k));
    legend(ax3(k), 'Location', 'northwest', 'Box', 'off');  % above the curves for both Lambda
end

% Fig. 3c,d: cycling for Lambda = 0 and 0.99, sig_ext = -0.6 (compressive), 0, 0.6 (tensile)
ocv_c = compute_ocv_hysteresis(set_parameters(default_parameters(), 'Lambda', 0),    [-0.6, 0, 0.6]);
ocv_d = compute_ocv_hysteresis(set_parameters(default_parameters(), 'Lambda', 0.99), [-0.6, 0, 0.6]);
plot_ocv_hysteresis(ocv_c, ax3(3));
plot_ocv_hysteresis(ocv_d, ax3(4));
for k = 3:4
    % One row along the top, where no curve reaches (mu < 1.05 for |sig_ext| <= 0.6
    % until c_avg > 0.9)
    legend(ax3(k), {'\sigma^{ext} = -0.6', '0', '0.6'}, 'Location', 'north', ...
        'Orientation', 'horizontal', 'Box', 'off', 'ItemTokenSize', [14 18]);
end

% Panel labels in the titles, left-aligned: a) Lambda = 0, b) Lambda = 0.99, ...
for k = 1:4
    title(ax3(k), sprintf('%c)  \\Lambda = %g', 'a' + k - 1, Lambdas(2 - mod(k, 2))));
    ax3(k).TitleHorizontalAlignment = 'left';
end

if ~isempty(save_as)
    drawnow;
    try        % R2025a: keep the figure's own margins, so the file is exactly 17.8 x 13 cm
        exportgraphics(fig3, save_as, 'Resolution', 300, 'BackgroundColor', 'white', 'Padding', 'figure');
    catch      % older releases: tight crop (a few mm smaller than the figure)
        exportgraphics(fig3, save_as, 'Resolution', 300, 'BackgroundColor', 'white');
    end
end

%% Above the critical coupling (Lambda = 2 > Lambda_c = 1.8): no phase separation
% The particle lithiates as a solid solution: lithiation and delithiation
% coincide on mu_chem(c_avg) - sig_ext, including the decreasing section
% of mu_chem, which is now stable.
ocv_e = compute_ocv_hysteresis(set_parameters(default_parameters(), 'Lambda', 2), [-0.6, 0, 0.6]);
plot_ocv_hysteresis(ocv_e);

%% Log
for o = {ocv_c, ocv_d}
    ocv = o{1};
    j0 = find(ocv.sig_ext == 0, 1);
    i1 = find(ocv.lith.s ~= 0, 1);          % first point after the lithiation jump
    i2 = find(ocv.delith.s ~= 0, 1);        % first point after the delithiation jump
    fprintf(['Lambda = %g: c_b = [%.4f %.4f], c_sp = [%.4f %.4f]\n' ...
             '  jump in mu at c_s1 (lithiation) %+.4f, at c_s2 (delithiation) %+.4f\n'], ...
        ocv.params.Lambda, ocv.c_b, ocv.c_sp, ...
        ocv.lith.mu(j0, i1) - ocv.lith.mu(j0, i1 - 1), ...
        ocv.delith.mu(j0, i2) - ocv.delith.mu(j0, i2 - 1));
end
[~, k] = min(abs(ocv_d.c_avg - 0.5));
fprintf('Lambda = 0.99, Phi_eq at c_avg = 0.5 for sig_ext = %s:\n', mat2str(ocv_d.sig_ext'));
fprintf('  lithiation   %s mV\n  delithiation %s mV\n', ...
    mat2str(round(ocv_d.Phi_lith(:, k)', 2)), mat2str(round(ocv_d.Phi_delith(:, k)', 2)));
fprintf(['Lambda = 2 (Lambda_c = %.4g): phase separation %s; max |mu_lith - mu_delith| = %.1e, ' ...
         'max |mu - (mu_chem - sig_ext)| = %.1e\n'], ocv_e.params.Lambda_c, ...
    mat2str(ocv_e.phase_separation), max(abs(ocv_e.mu_lith(:) - ocv_e.mu_delith(:))), ...
    max(max(abs(ocv_e.mu_lith - (ocv_e.mu_chem - ocv_e.sig_ext)))));
