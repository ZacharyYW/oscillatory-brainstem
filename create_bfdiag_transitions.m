function gaitResults = create_bfdiag(sim, dontrun)
% runs network simulation and plots bifurcation diagrams for all phase-
% differences, phase durations and frequency.
% use argument sim to specify which model shall be simulated
%       1: intact
%       2: all V0V ablated
%       3: diagonal V0V ablated
%       4: all V0V and V0D ablated
%       5: descending LPNs ablated
%
% Note: Simulations are by default run alpha being increased and then
% decreased in 50 equally spaced steps. This is done to keep simulation
% time low, but does not correspond to the figures in the paper. To create
% the same simulation as in the paper, the number 50 after stepwise on line
% 5 in Danner-etal-eLife.txt needs to be replaced by 500.

executable = './icpg';
filename = './models/Danner-etal-eLife.txt';

if ~exist('sim','var')
    sim = 1; % if not otherwise specified simulate the intact model
end
switch sim
    case 1
        % Simulate intact model
        argument = '';
    case 2
        % Simulate ablation of all V0V
        argument = ' -u V0VtoRGFdiagfh 0.0 -u V0VtoRGFdiaghf 0.0 -u inV0VtoRGF 0.0';
    case 3
        % Simulate ablation of only diagonal V0V
        argument = ' -u V0VtoRGFdiagfh 0.0 -u V0VtoRGFdiaghf 0.0';
    case 4
        % Simulate ablation of all V0V and V0D neurons
        argument = ' -u V0VtoRGFdiagfh 0.0 -u V0VtoRGFdiaghf 0.0 -u inV0VtoRGF 0.0 -u V0DtoRGFdiagfh 0.0 -u V0DtoRGF 0.0';
    case 5
        % Simulate ablation of all descending LPNs
        argument = ' -u V0VtoRGFdiagfh 0.0 -u V0DtoRGFdiagfh 0.0 -u inFH 0.0 -u V2aHomfh 0.0';
    otherwise
        argument = '';
end
if ~exist('dontrun','var')
    system([executable, ' -f ', strrep(filename,' ','\ '), argument]);
end

xn=h5read('./results/example.cdf','/data');
xn=xn';
PLOTPHASELINES=1;
SPLITLINESPRECISION=0.025;

% NEW: gait classification settings
NCYCLES    = 5;      % cycles per alpha step used for statistics (Danner: last 5)
STABLE_CSD = 0.02;  % max circular SD (normalized phase) to count as stable (Danner: 0.001)
BIF_TOL    = 0.05;   % |L-R hind - 0.5| above this = alternation broken
gaitResults = cell(1,2);   % {1} = increasing alpha, {2} = decreasing alpha

x1=xn(xn(:,1)<=(max(xn(:,1))/2),:);
x2=xn(xn(:,1)>=(max(xn(:,1))/2),:);
x2(:,1)=x2(:,1)-min(x2(:,1));

Vmin=-50;
Vmax=0;

fid = fopen(filename);
tline = fgets(fid);
neurons={};
nSteps=0;
stepDur=1;
alphamax=0.93;
alphamin=0.0;
nlineneuron=-1;




while ischar(tline)
    strs_temp = strsplit(tline);
    strs={};
    for st = 1:length(strs_temp)
        if ~isempty(strs_temp{st})
            strs{end+1}=strs_temp{st};
        end
    end
    if isempty(strs)
        tline = fgets(fid);
        continue
    end
    if strcmp(strs{1}, 'stepwise')
        nSteps = sscanf(strs{2},'%d');
        stepDur = sscanf(strs{3},'%d');
        
        if length(strs)>=5 && ~isempty(sscanf(strs{5},'%f'))
            alphamin = sscanf(strs{4},'%f');
            alphamax = sscanf(strs{5},'%f');
        else
            alphamax = sscanf(strs{4},'%f');
        end
    end
    if strcmp(strs{1}, 'neuron')
        nlineneuron=nlineneuron+1;
        neurons{end+1,1}=nlineneuron;
        if length(strs)==3
            neurons{end,2}=strs{3};
        elseif length(strs)==2
            neurons{end,2}=strs{2};
        end
    end
    tline = fgets(fid);
end
if alphamin==alphamax
    alphamin = 0;
    alphamax = 1;
end
fclose(fid);

N=length(neurons);
createPlot(x1,1);
createPlot(x2,2);

    function createPlot(x,Nrun)
        Vs=x(:,2:N+1);
        Vs=(Vs-Vmin)/(Vmax-Vmin);
        Vs(Vs<=0)=0;
        Vs(Vs>=1)=1;
        
        subplot(7,1,1);
        [on,bdur,pdur,~]=findBursts(x(:,1),Vs(:,1),.1);
        if (Nrun==2)
            on = -on+max(x(:,1));
        end
        cats = floor(on/stepDur);
        cats=cats(1:min([length(pdur),length(bdur),length(cats)]));
        
        phasefq=zeros(4,max(cats)+1);
        for kk=0:max(cats)
            
            os=on(cats==kk);
            bd=bdur(cats==kk);
            phd=pdur(cats==kk);
            if length(os)>=2
                phasefq(1,kk+1)=abs(1000./(os(end)-os(end-1)));
                phasefq(2,kk+1)=bd(end-1);
                phasefq(3,kk+1)=phd(end-1)-bd(end-1);
                phasefq(4,kk+1)=kk*(alphamax-alphamin)/nSteps+alphamin;
            end
        end
        phasefq=phasefq(:,phasefq(1,:)~=0);
        plot(phasefq(4,:),phasefq(2,:),'r');hold on;
        plot(phasefq(4,:),phasefq(3,:),'b');
        xlim([alphamin alphamax])
        title(['burst duratation:']);
        
        subplot(712)
        plotPhase(1,2,x,Vs,Nrun,1);
        title('left-right hind phase (lHl-rHl)');
        
        subplot(713)
        plotPhase(5,6,x,Vs,Nrun,1);
        title('left-right fore phase (lFl-rFl)');
        
        subplot(714)
        
        plotPhase(1,5,x,Vs,Nrun,0);
        plotPhase(2,6,x,Vs,Nrun,0);
        title('homolateral phase (lHl-lFl)');
        
        subplot(715)
        plotPhase(1,6,x,Vs,Nrun,0);
        plotPhase(2,5,x,Vs,Nrun,0);
        title('diagonal phase (lHl-rFl)');
        
        subplot(716);
        [on1,~,~]=findBursts(x(:,1),Vs(:,1),.1);
        if (Nrun==2)
            on1 = -on1+max(x(:,1));
        end
        plot(on1(1:end-1),abs(1000./diff(on1))); hold on;
        xlim([0 max(x(:,1))]);
        title('frequency')
        

        % new alpha oscillations 
        subplot(717);
        r_state = x(:, end-1);
        theta_state = x(:,end);
        plot(x(:,1), r_state, 'b'); hold on;
        plot(x(:,1), r_state .* cos(theta_state), 'r'); 

        xlim([0 max(x(:,1))]);
        title('Brainstem Oscillator: Amplitude r (blue) and Oscillatory Component (red)');

        % NEW: classify gaits for this sweep, shade (up-sweep only), report
        G = classifyRun(x, Vs, Nrun);
        gaitResults{Nrun} = G;
        if Nrun==1
            shadeGaits(G);
        end
        reportTransitions(G, Nrun);
    end


    function [on,bdur,pdur,neg] = findBursts(t,V,thr)
        % t = time, V = Voltage, thr = threshold
        dV = (V>=thr)'; % 1 where voltage > threshold, 0 ekse
        inon=strfind(dV,[0,1,1]); % find onset
        on=zeros(1,length(inon)); 
        for j=1:length(inon)
            off=V(inon(j)); 
            k=(V(inon(j)+1)-V(inon(j)))/(t(inon(j)+1)-t(inon(j)));
            on(j)=(thr-off)/k+t(inon(j)); % exact time when V crossed threshold based on dV/dt
        end
        inneg=strfind(dV,[1,0,0]); % find offset
        neg=zeros(1,length(inneg));
        for j=1:length(inneg)
            off=V(inneg(j));
            k=(V(inneg(j)+1)-V(inneg(j)))/(t(inneg(j)+1)-t(inneg(j)));
            neg(j)=(thr-off)/k+t(inneg(j)); % exact time when burst stopped 
        end
        
        if neg(1)<on(1)
            neg=neg(2:end);
        end
        ln=min([length(on),length(neg)]);
        neg=neg(1:ln);
        on=on(1:ln);
        bdur=neg-on; % end - start = burst duration
        pdur=on(2:ln)-on(1:ln-1); % start - start = period duration
        
    end
    function plotPhase(i1,i2,x,Vs,Nrun,dosym)
        colors={'b','r'};
        phase2=getPhases(i1,i2,x,Vs,Nrun);
        
        cats2 = floor(phase2(:,2)/stepDur)';
        lines={[]};
        ilines=1;
        first=1;
        for ijk=0:nSteps-1
            catPh=phase2(cats2==ijk,1);
            if length(catPh)>=2
                nplot=10;
                if length(catPh)<=nplot
                    nplot=length(catPh)-2;
                end
                catPh=catPh(end-(nplot):end-1);
                [mph,~]=phaseStat(catPh);
                if PLOTPHASELINES==1
                    if first==1
                        lines{ilines}=[lines{ilines};ijk.*(alphamax-alphamin)/nSteps+alphamin,mph];
                        first=2;
                    else
                        
                        ln = lines{ilines}(end,2);
                        if abs(ln-mph)>SPLITLINESPRECISION && (abs(ln-mph)<(1-SPLITLINESPRECISION) || dosym~=1)
                            ilines=ilines+1;
                            lines{ilines}=[ijk.*(alphamax-alphamin)/nSteps+alphamin,mph];
                        else
                            if abs(ln-mph)>=(1-SPLITLINESPRECISION)
                                lines{ilines}=[lines{ilines};ijk.*(alphamax-alphamin)/nSteps+alphamin,1-mph];
                            else
                                lines{ilines}=[lines{ilines};ijk.*(alphamax-alphamin)/nSteps+alphamin,mph];
                            end
                        end
                    end
                else
                    plot(ijk.*(alphamax-alphamin)/nSteps+alphamin,mph,['.',colors{Nrun}]);hold on;
                    if(dosym)
                        plot(ijk.*(alphamax-alphamin)/nSteps+alphamin,1-mph,['.',colors{Nrun}]);hold on;
                    end
                end
            end
            
        end
        if PLOTPHASELINES==1
            for lns=1:length(lines)
                if size(lines{lns},1)==1
                    options=['.',colors{Nrun}];
                else
                    options=colors{Nrun};
                end
                plot(lines{lns}(:,1),lines{lns}(:,2),options);hold on;
                if(dosym)
                    plot(lines{lns}(:,1),1-lines{lns}(:,2),options);hold on;
                end
            end
        end
        
        %xlim([alphamin alphamax]);
        xlim([0 alphamax]);
        ylim([0 1.0]);
    end
    function phases =  getPhases(i1,i2,x,Vs,Nrun)
        % i1, i2 = indices of 2 neurons, x = raw data, Vs normalized
        % volages
        [on1,~,pdur1]=findBursts(x(:,1),Vs(:,i1),.1); % onset times and period durs for neuron 1
        [on2,~,~]=findBursts(x(:,1),Vs(:,i2),.1); % onset times for neuron 2
        if Nrun
            [~,II]=sort([on1,on2]);
        else
            [~,II]=sort([on1,on2],'descend');
        end
        ONS=[on1,on2;zeros(1,length(on1)),ones(1,length(on2));1:length(on1),1:length(on2)];
        ONS=ONS(:,II);
        inons=strfind(ONS(2,:),[0,1,0]);
        phases=ones(length(inons),2)*-1;
        for ii=1:length(inons)
            phases(ii,1)=(ONS(1,inons(ii)+1)-ONS(1,inons(ii)))/pdur1(ONS(3,inons(ii)));
            phases(ii,2)=ONS(1,inons(ii));
        end
        if (Nrun==2)
            phases(:,2)=-phases(:,2)+max(x(:,1));
        end
    end
    function [mphases,r]=phaseStat(phases)
        phases=phases*2*pi;
        mid=mean(exp(1i*phases));
        mphases=mod(angle(mid), 2*pi)./(2.*pi);
        r=sqrt(imag(mid)^2+real(mid)^2);
    end

    % =====================================================================
    % NEW: gait classification (Danner et al. 2017, Table 2)
    % =====================================================================

    function G = classifyRun(x, Vs, Nrun)
        % Per-alpha-step mean phase differences, their circular SD, and
        % flexion/extension durations, then a gait label for each step.
        [kL, lrh, sdL] = stepPhases(1,2,x,Vs,Nrun);   % left-right hind
        [kH, hom, sdH] = stepPhases(1,5,x,Vs,Nrun);   % homolateral (lH-lF)
        [kD, dia, sdD] = stepPhases(1,6,x,Vs,Nrun);   % diagonal (lH-rF)
        [kB, fl, ex]   = stepDurations(x,Vs,Nrun);    % neuron 1 burst = flexion

        k = intersect(intersect(kL,kH), intersect(kD,kB));
        [~,iL] = ismember(k,kL); [~,iH] = ismember(k,kH);
        [~,iD] = ismember(k,kD); [~,iB] = ismember(k,kB);

        G.alpha = k*(alphamax-alphamin)/nSteps + alphamin;
        G.lrh   = lrh(iL);
        G.hom   = hom(iH);
        G.dia   = dia(iD);
        G.flex  = fl(iB);
        G.ext   = ex(iB);
        G.csd   = max([sdL(iL); sdH(iH); sdD(iD)], [], 1);
        G.label = cell(size(k));
        for j = 1:numel(k)
            G.label{j} = gaitLabel(G.lrh(j), G.hom(j), G.dia(j), ...
                                   G.flex(j), G.ext(j), G.csd(j));
        end
    end

    function [k, mph, csd] = stepPhases(i1,i2,x,Vs,Nrun)
        % Same per-step grouping as plotPhase, but returns the values
        % (mean phase and normalized circular SD) instead of plotting them.
        ph = getPhases(i1,i2,x,Vs,Nrun);
        cats = floor(ph(:,2)/stepDur)';
        k = []; mph = []; csd = [];
        for ijk = 0:nSteps-1
            p = ph(cats==ijk,1);
            if length(p) >= 3
                n = min(NCYCLES, length(p)-1);
                p = p(end-n:end-1);     % skip last cycle (may straddle step edge)
                [m, R] = phaseStat(p);
                k(end+1)   = ijk;                                   %#ok<AGROW>
                mph(end+1) = m;                                     %#ok<AGROW>
                csd(end+1) = sqrt(-2*log(max(R,eps)))/(2*pi);       %#ok<AGROW>
            end
        end
    end

    function [k, fl, ex] = stepDurations(x,Vs,Nrun)
        % Same logic as the burst-duration panel (subplot 711).
        [on,bdur,pdur] = findBursts(x(:,1),Vs(:,1),.1);
        if Nrun==2
            on = -on+max(x(:,1));
        end
        n = min([length(pdur),length(bdur),length(on)]);
        cats = floor(on(1:n)/stepDur); bdur = bdur(1:n); pdur = pdur(1:n);
        k = []; fl = []; ex = [];
        for kk = 0:max(cats)
            bd = bdur(cats==kk); pd = pdur(cats==kk);
            if length(bd) >= 2
                k(end+1)  = kk;                 %#ok<AGROW>
                fl(end+1) = bd(end-1);          %#ok<AGROW>
                ex(end+1) = pd(end-1)-bd(end-1);%#ok<AGROW>
            end
        end
    end

    function g = gaitLabel(lrh, hom, dia, flex, ext, csd)
        % Danner et al. 2017, Table 2. Open/closed interval edges are
        % treated as closed; order of checks resolves the edge overlaps.
        in = @(v,lo,hi) v>=lo && v<=hi;
        if csd > STABLE_CSD
            g = 'unstable';
        elseif in(lrh,.25,.75) && (in(hom,.1,.4) || in(hom,.6,.9)) ...
                && (in(dia,.1,.4) || in(dia,.6,.9)) && ext > flex
            g = 'walk';
        elseif in(lrh,.25,.75) && in(hom,.25,.75) && (dia <= .1 || dia >= .9)
            g = 'trot';
        elseif (in(lrh,.025,.25) || in(lrh,.75,.975)) && in(hom,.25,.75) && in(dia,.25,.75)
            g = 'gallop';
        elseif (lrh <= .025 || lrh >= .975) && in(hom,.25,.75) && in(dia,.25,.75)
            g = 'bound';
        else
            g = 'other';     % left unshaded, like the white gaps in Danner's figures
        end
    end

    function shadeGaits(G)
        % Shades the four phase panels by gait (up-sweep classification).
        names  = {'walk','trot','gallop','bound','unstable'};
        colors = [0.80 0.88 1.00;   % walk     - blue
                  0.82 0.94 0.82;   % trot     - green
                  1.00 0.90 0.75;   % gallop   - orange
                  1.00 0.80 0.80;   % bound    - red
                  0.80 0.80 0.80];  % unstable - gray
        dA = (alphamax-alphamin)/nSteps;
        for sp = 2:5
            subplot(7,1,sp); hold on;
            s = 1;
            while s <= numel(G.label)
                e = s;
                while e < numel(G.label) && strcmp(G.label{e+1}, G.label{s}) ...
                        && (G.alpha(e+1)-G.alpha(e)) < 1.5*dA
                    e = e+1;
                end
                idx = find(strcmp(names, G.label{s}));
                if ~isempty(idx)    % 'other' stays white
                    h = patch([G.alpha(s) G.alpha(e)+dA G.alpha(e)+dA G.alpha(s)], ...
                              [0 0 1 1], colors(idx,:), 'EdgeColor','none');
                    uistack(h,'bottom');
                end
                s = e+1;
            end
            set(gca,'Layer','top');
        end
    end

    function reportTransitions(G, Nrun)
        % Prints every label change in the order the sweep visited it,
        % plus the symmetry-breaking point of left-right hind phase.
        dirs = {'increasing','decreasing'};
        fprintf('\nGait transitions (%s alpha):\n', dirs{Nrun});
        order = 1:numel(G.label);
        if Nrun==2, order = fliplr(order); end
        prev = G.label{order(1)};
        for ii = order(2:end)
            if ~strcmp(G.label{ii}, prev)
                fprintf('  %-8s -> %-8s at alpha = %.4f\n', prev, G.label{ii}, G.alpha(ii));
                prev = G.label{ii};
            end
        end
        % Symmetry-breaking point: the step just above the LAST stable step
        % (in alpha order) that still has L-R hind alternation (|lrh-0.5| <=
        % BIF_TOL). Using the last one skips the resonance bands lower down.
        %   increasing sweep: alpha where trot gives way to gallop
        %   decreasing sweep: lowest alpha where gallop survives
        stable  = G.csd <= STABLE_CSD;
        broken  = abs(G.lrh - 0.5) > BIF_TOL;
        lastSym = find(stable & ~broken, 1, 'last');
        if ~isempty(lastSym) && lastSym < numel(G.alpha)
            fprintf('  L-R hind leaves alternation above alpha = %.4f (|lrh-0.5| > %.3f)\n', ...
                    G.alpha(lastSym+1), BIF_TOL);
        end
    end
end