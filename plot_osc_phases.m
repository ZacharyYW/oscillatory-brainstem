function fig = plot_osc_phases(res, varargin)
% PLOT_OSC_PHASES  phase differences against time for one analyze_osc run,
% in the style of the phase panels of create_bfdiag.m, with time instead of
% alpha on the x-axis and alpha(t) in the top panel.
%
%   res = analyze_osc('epsilon',0.5,'omega',0.0314,'dur',60000);
%   plot_osc_phases(res)
%   plot_osc_phases(res,'xlim',[50000 52000])   % zoom in on a few drive cycles
%
%   Panels (shared time axis, linked so zooming one zooms all):
%     1  alpha(t) = epsilon*r*(1+cos(theta))/2, recomputed from the r and
%        theta columns of res.outfile
%     2  left-right hind  (lHl-rHl)   phase and 1-phase, as in create_bfdiag
%     3  left-right fore  (lFl-rFl)   phase and 1-phase
%     4  homolateral      (lHl-lFl) blue, (rHl-rFl) red
%     5  diagonal         (lHl-rFl) blue, (rHl-lFl) red
%   One dot per cycle of the reference limb, plotted at that cycle's onset.
%   The grey band is the transient that analyze_osc leaves out of its means.
%   Phases near 0 and near 1 are the same phase, so a pair that is nearly in
%   phase shows dots along both the top and bottom edges.
%
%   Options:  'xlim'  [t0 t1] in ms   (default: the whole run)

p = inputParser;
addParameter(p,'xlim',[]);
parse(p,varargin{:});
o = p.Results;

if ~isfield(res,'pairs') || ~isfield(res.pairs,'phasesAll')
    error('plot_osc_phases:res', ['res has no per-cycle phases; run the current ' ...
          'analyze_osc (the lHl may not be rhythmic in this run)']);
end

xn = h5read(res.outfile,'/data')';
t  = double(xn(:,1));
alpha = res.epsilon * double(xn(:,end-1)) .* (1 + cos(double(xn(:,end)))) / 2;
tl = o.xlim;
if isempty(tl), tl = [t(1) t(end)]; end

blue = [0 0.447 0.741];  red = [0.85 0.325 0.098];  grey = [0.6 0.6 0.6];
fig = figure;
ax = zeros(1,5);

% ---- 1: alpha -------------------------------------------------------------------
ax(1) = subplot(5,1,1);
shadeTransient(res.tTrans, [0 max(alpha)*1.05+eps]);
plot(t, alpha, 'k');
ylabel('\alpha');
ylim([0 max(alpha)*1.05+eps]);
title(sprintf(['\\epsilon = %.3g,  \\omega = %.4g rad/ms (%.2f Hz drive),  ' ...
               'step frequency %.2f Hz (ratio %.2f)'], res.epsilon, res.omega, ...
               res.fDrive, res.fCirc, res.fRatio));

% ---- 2, 3: left-right (plotted with the 1-phase mirror, as in create_bfdiag) -----
lr = {1, 'left-right hind (lHl-rHl)'; 2, 'left-right fore (lFl-rFl)'};
for k = 1:2
    ax(k+1) = subplot(5,1,k+1);
    shadeTransient(res.tTrans, [0 1]);
    ph = res.pairs(lr{k,1}).phasesAll;
    if ~isempty(ph)
        plot(ph(:,2), 1-ph(:,1), '.', 'Color', grey, 'MarkerSize', 6);
        plot(ph(:,2), ph(:,1),   '.', 'Color', 'k',  'MarkerSize', 6);
    end
    finishPhaseAxes(lr{k,2});
end

% ---- 4, 5: homolateral and diagonal (left and right pairs) ------------------
fh = {[3 4], 'homolateral (lHl-lFl blue, rHl-rFl red)'; ...
      [5 6], 'diagonal (lHl-rFl blue, rHl-lFl red)'};
for k = 1:2
    ax(k+3) = subplot(5,1,k+3);
    shadeTransient(res.tTrans, [0 1]);
    cols = {blue, red};
    for j = 1:2
        ph = res.pairs(fh{k,1}(j)).phasesAll;
        if ~isempty(ph)
            plot(ph(:,2), ph(:,1), '.', 'Color', cols{j}, 'MarkerSize', 6);
        end
    end
    finishPhaseAxes(fh{k,2});
end
xlabel('time (ms)');

linkaxes(ax, 'x');
xlim(ax(1), tl);
end

% =============================================================================
function shadeTransient(tTrans, yl)
hold on;
patch([0 tTrans tTrans 0], [yl(1) yl(1) yl(2) yl(2)], [0.92 0.92 0.92], ...
      'EdgeColor', 'none');
end

function finishPhaseAxes(name)
ylim([0 1]);
set(gca, 'YTick', 0:0.25:1, 'Layer', 'top');
ylabel('phase');
title(name);
box on;
end