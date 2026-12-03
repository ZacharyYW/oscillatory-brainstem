function res = analyze_osc(amp, freq, base, dur, varargin)
% ANALYZE_OSC  run ONE simulation with oscillatory alpha and summarise it.
%
%   res = analyze_osc(amp, freq, base, dur, ...)
%
%   alpha(t) = base + amp*(1-cos(2*pi*freq*t/1000))/2      (t in ms, freq in Hz)
%   so alpha starts at its minimum (base), peaks at base+amp at t = Td/2,
%   Td = 1000/freq ms.  base = 0 is the "purely oscillatory" version.
%   A constant alpha = c (static baseline) is  analyze_osc(0, 1, c, dur).
%   dur is the simulated time in ms.
%
%   Replaces the per-alpha-step analysis of create_bfdiag.m, which assumes a
%   piecewise-constant alpha. Reuses its findBursts / getPhases / phaseStat
%   logic (see the local functions at the bottom for what was changed).
%
%   Optional name/value pairs:
%     'ntrans'     drive cycles discarded as transient            (default 5)
%     'tminTrans'  ... but never less than this many ms           (default 5000)
%     'dontrun'    true: skip the simulator, analyse the existing file
%     'outfile'    cdf file to write/read
%     'model'      config file         (default ./models/Danner-etal-eLife.txt)
%     'executable' simulator           (default ./icpg)
%     'plot'       true: plot the last few drive cycles
%
%   Returned fields (all after the transient):
%     res.fCirc, res.fRatio     mean step frequency (Hz) and fCirc/freq
%     res.drive.mpsi, .r        per limb: circular-mean phase of flexor onsets
%                               within the drive cycle (0 = alpha minimum,
%                               0.5 = alpha maximum) and its concentration r
%                               (r near 1: onsets at a fixed drive phase)
%     res.pairs(k)              per limb pair: mean phase, concentration r,
%                               and frac = fraction of reference cycles that
%                               contain exactly one onset of the other limb
%     res.inst                  per-cycle frequency of lHl versus alpha(t)
%                               at the middle of that cycle (for comparing
%                               with the constant-alpha curve)

p = inputParser;
addParameter(p,'ntrans',5);
addParameter(p,'tminTrans',5000);
addParameter(p,'dontrun',false);
addParameter(p,'outfile','');
addParameter(p,'model','./models/Danner-etal-eLife.txt');
addParameter(p,'executable','./icpg');
addParameter(p,'plot',false);
parse(p,varargin{:});
o = p.Results;

if isempty(o.outfile)
    o.outfile = sprintf('./results/osc_A%.4f_f%.4f_b%.4f.cdf',amp,freq,base);
end
if ~o.dontrun
    cmd = sprintf('%s -f %s -O %g %g %g -T %g -o %s', o.executable, ...
        strrep(o.model,' ','\ '), amp, freq, base, dur, o.outfile);
    status = system(cmd);
    if status ~= 0
        error('analyze_osc:sim','simulator returned status %d',status);
    end
end

% ---- load -------------------------------------------------------------
xn = h5read(o.outfile,'/data')';                 % rows: time samples
txt = fileread(o.model);
tk = regexp(txt,'N_NaP\s+(\d+)','tokens','once');   nNaP  = str2double(tk{1});
tk = regexp(txt,'N_Normal\s+(\d+)','tokens','once'); nNorm = str2double(tk{1});
N = nNaP + nNorm;
if size(xn,2) ~= 1 + N + nNaP
    warning('analyze_osc:cols','unexpected number of columns in %s',o.outfile);
end
t  = xn(:,1);
Vmin = -50; Vmax = 0;                            % same normalisation as create_bfdiag
Vs = (xn(:,2:N+1) - Vmin)/(Vmax - Vmin);
Vs(Vs<=0) = 0;  Vs(Vs>=1) = 1;

Td = 1000/freq;
tTrans = max(o.ntrans*Td, o.tminTrans);
if t(end) - tTrans < 5*Td
    warning('analyze_osc:short','fewer than 5 drive cycles remain after the transient');
end
alphaOf = @(tt) base + amp*0.5*(1-cos(2*pi*freq*tt/1000));

% ---- flexor-RG bursts (same neurons as create_bfdiag: 1 lHl, 2 rHl, 5 lFl, 6 rFl)
limbs = {'lHl','rHl','lFl','rFl'};
col   = [1 2 5 6];
on = cell(1,4); pdur = cell(1,4);
for k = 1:4
    [on{k},~,pdur{k}] = findBursts(t,Vs(:,col(k)),.1);
end

res = struct('amp',amp,'freq',freq,'base',base,'dur',dur,'tTrans',tTrans, ...
             'outfile',o.outfile,'rhythmic',false);

% ---- frequency --------------------------------------------------------
ons1 = on{1}(on{1} >= tTrans);
if numel(ons1) < 3
    res.fCirc = NaN; res.fRatio = NaN;
    warning('analyze_osc:norhythm','lHl shows fewer than 3 bursts after the transient');
    return
end
res.rhythmic = true;
res.fCirc  = 1000*(numel(ons1)-1)/(ons1(end)-ons1(1));
res.fRatio = res.fCirc/freq;
tmid = 0.5*(ons1(1:end-1)+ons1(2:end));
res.inst = struct('t',tmid,'alpha',alphaOf(tmid),'f',1000./diff(ons1));

% ---- onset phase relative to the drive --------------------------------
for k = 1:4
    ons = on{k}(on{k} >= tTrans);
    if numel(ons) >= 2
        [res.drive.mpsi(k), res.drive.r(k)] = phaseStat(mod(ons,Td)/Td);
    else
        res.drive.mpsi(k) = NaN;  res.drive.r(k) = NaN;
    end
end
res.drive.limbs = limbs;

% ---- interlimb phases (indices into limbs) ----------------------------
pairs = {'LR hind (lHl-rHl)',1,2; 'LR fore (lFl-rFl)',3,4; ...
         'homolateral L (lHl-lFl)',1,3; 'homolateral R (rHl-rFl)',2,4; ...
         'diagonal (lHl-rFl)',1,4; 'diagonal (rHl-lFl)',2,3};
for q = 1:size(pairs,1)
    a = pairs{q,2};  b = pairs{q,3};
    ph = getPhases(on{a},pdur{a},on{b});
    if ~isempty(ph), ph = ph(ph(:,2) >= tTrans,:); end
    nref = sum(on{a}(1:end-1) >= tTrans);          % reference cycles after transient
    res.pairs(q).name = pairs{q,1};
    res.pairs(q).phases = ph;                       % [phase, time of reference onset]
    res.pairs(q).frac = size(ph,1)/max(nref,1);
    if ~isempty(ph)
        [res.pairs(q).mean, res.pairs(q).r] = phaseStat(ph(:,1));
    else
        res.pairs(q).mean = NaN;  res.pairs(q).r = NaN;
    end
end

fprintf('A=%.3f f=%.3f Hz base=%.3f : fCirc=%.3f Hz (ratio %.3f)\n', ...
        amp,freq,base,res.fCirc,res.fRatio);
for q = 1:numel(res.pairs)
    fprintf('  %-26s phase %.3f  r %.3f  frac %.2f\n', res.pairs(q).name, ...
            res.pairs(q).mean, res.pairs(q).r, res.pairs(q).frac);
end

if o.plot
    plotRun(t,Vs,col,limbs,alphaOf,Td,res);
end
end   % analyze_osc

% =========================================================================
% Local functions (not nested, so their variables cannot clash with the main function's)
    function plotRun(t,Vs,col,limbs,alphaOf,Td,res)
        figure;
        tEnd = t(end);  tStart = max(tEnd-4*Td, res.tTrans);
        m = t >= tStart;
        subplot(3,1,1);
        plot(t(m),alphaOf(t(m)),'k'); ylabel('alpha'); xlim([tStart tEnd]);
        subplot(3,1,2); hold on;
        for k = 1:4
            plot(t(m),Vs(m,col(k))-1.1*(k-1));
        end
        set(gca,'YTick',-1.1*(3:-1:0),'YTickLabel',limbs(4:-1:1));
        xlim([tStart tEnd]); title('flexor RG (normalised V)');
        subplot(3,1,3);
        plot(res.inst.alpha,res.inst.f,'.'); xlabel('alpha at mid-cycle');
        ylabel('lHl frequency (Hz)');
    end

    % =====================================================================
    % The three helpers below follow create_bfdiag.m. Changes: findBursts
    % returns empty results instead of erroring when there is no
    % rhythm; getPhases drops the Nrun/time-reversal logic (the 'descend'
    % branch there was never reached) and takes onsets directly; phaseStat
    % uses mod() instead of wrapTo2Pi so no Mapping Toolbox is needed.
    function [on,bdur,pdur,neg] = findBursts(t,V,thr)
        dV = (V>=thr)';
        inon = strfind(dV,[0,1,1]);
        inneg = strfind(dV,[1,0,0]);
        if isempty(inon) || isempty(inneg)
            on = zeros(1,0); bdur = zeros(1,0); pdur = zeros(1,0); neg = zeros(1,0);
            return
        end
        on = zeros(1,length(inon));
        for j = 1:length(inon)
            v0 = V(inon(j));
            k = (V(inon(j)+1)-V(inon(j)))/(t(inon(j)+1)-t(inon(j)));
            on(j) = (thr-v0)/k + t(inon(j));
        end
        neg = zeros(1,length(inneg));
        for j = 1:length(inneg)
            v0 = V(inneg(j));
            k = (V(inneg(j)+1)-V(inneg(j)))/(t(inneg(j)+1)-t(inneg(j)));
            neg(j) = (thr-v0)/k + t(inneg(j));
        end
        if neg(1) < on(1)
            neg = neg(2:end);
        end
        ln = min([length(on),length(neg)]);
        neg = neg(1:ln);
        on = on(1:ln);
        bdur = neg-on;
        pdur = on(2:ln)-on(1:ln-1);
    end

    function phases = getPhases(on1,pdur1,on2)
        % phase of the onsets in on2 within the cycles of on1; only cycles
        % with exactly one on2 onset between two consecutive on1 onsets count
        ONS = [on1,on2; zeros(1,length(on1)),ones(1,length(on2)); 1:length(on1),1:length(on2)];
        [~,II] = sort(ONS(1,:));
        ONS = ONS(:,II);
        inons = strfind(ONS(2,:),[0,1,0]);
        phases = ones(length(inons),2)*-1;
        for ii = 1:length(inons)
            phases(ii,1) = (ONS(1,inons(ii)+1)-ONS(1,inons(ii)))/pdur1(ONS(3,inons(ii)));
            phases(ii,2) = ONS(1,inons(ii));
        end
        if isempty(inons), phases = zeros(0,2); end
    end

    function [mphases,r] = phaseStat(phases)
        ang = phases(:)*2*pi;
        mid = mean(exp(1i*ang));
        mphases = mod(atan2(imag(mid),real(mid)),2*pi)/(2*pi);
        r = abs(mid);
    end
