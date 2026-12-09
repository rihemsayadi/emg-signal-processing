
%% BMEG 230 - Lab 4: EMG and Force
clear; close all; clc;

%% SETTINGS
Fs = 2000;              % Sampling frequency (Hz)
f_lower = 20;           % Band-pass lower cutoff (Hz)
f_upper = 450;          % Band-pass upper cutoff (Hz)
f_notch = 60;           % Notch frequency (Hz)
BW_notch = 2;           % Notch bandwidth (Hz)
f_envelope = 5;         % Linear envelope cutoff (Hz)

% Plot colours
blue = [0.13 0.39 0.72];
coral = [0.85 0.33 0.28];
grey = [0.70 0.73 0.77];

%% DATA PROCESSING - STEPS 1 TO 6
L = processArm(fullfile('data','leftarmdata_Lab4.csv'),Fs, ...
    f_lower,f_upper,f_notch,BW_notch,f_envelope);

R = processArm(fullfile('data','rightarmdata_lab4.csv'),Fs, ...
    f_lower,f_upper,f_notch,BW_notch,f_envelope);

%% AUTOMATIC CONTRACTION DETECTION
L = detectContractions(L,Fs);
R = detectContractions(R,Fs);

%% FIGURES 1 AND 2: ALL CONTRACTIONS
plotSignals(L,'Left Arm',1,blue,coral,grey);
plotSignals(R,'Right Arm',2,blue,coral,grey);

%% FIGURES 3 AND 4: MAXIMUM CONTRACTION ONSET
leftDelay = plotOnset(L,'Left Arm',3,blue,coral,Fs);
rightDelay = plotOnset(R,'Right Arm',4,blue,coral,Fs);

%% FIGURE 5: FORCE VS EMG AMPLITUDE
figure(5); clf;
set(gcf,'Color','w','Position',[150 100 950 600]);
hold on;

xL = L.meanEMG;
yL = L.meanForce;
xR = R.meanEMG;
yR = R.meanForce;

% First-order polynomial fit
pL = polyfit(xL,yL,1);
pR = polyfit(xR,yR,1);

hL = scatter(xL,yL,85,blue,'filled');
hR = scatter(xR,yR,85,coral,'filled');

xxL = linspace(min(xL),max(xL),200);
xxR = linspace(min(xR),max(xR),200);

plot(xxL,polyval(pL,xxL),'-', ...
    'Color',blue,'LineWidth',2, ...
    'HandleVisibility','off');

plot(xxR,polyval(pR,xxR),'-', ...
    'Color',coral,'LineWidth',2, ...
    'HandleVisibility','off');

xlabel('Mean EMG Envelope Amplitude');
ylabel('Mean Grip Force (N)');
title('Force vs. EMG Amplitude');

legend([hL hR],{'Left Arm','Right Arm'}, ...
    'Location','northeast','Box','off');

eqL = sprintf('Left: F = %.2f EMG %+.2f',pL(1),pL(2));
eqR = sprintf('Right: F = %.2f EMG %+.2f',pR(1),pR(2));

text(0.03,0.96,eqL,'Units','normalized', ...
    'Color',blue,'FontWeight','bold', ...
    'VerticalAlignment','top');

text(0.03,0.90,eqR,'Units','normalized', ...
    'Color',coral,'FontWeight','bold', ...
    'VerticalAlignment','top');

formatGraph(gca);
hold off;

%% EXPORT FIVE FIGURES
if ~exist('figures','dir'), mkdir('figures'); end
for k = 1:5
    exportgraphics(figure(k), ...
        fullfile('figures',sprintf('Lab4_Figure_%d.png',k)), ...
        'Resolution',300, ...
        'BackgroundColor','white');
end

fprintf('\n========== BMEG 230 LAB 4 ==========\n');
fprintf('Left contractions detected: %d\n',numel(L.starts));
fprintf('Right contractions detected: %d\n',numel(R.starts));
fprintf('Left EMG-to-force delay: %.1f ms\n',leftDelay);
fprintf('Right EMG-to-force delay: %.1f ms\n',rightDelay);
fprintf('Left trendline: %s\n',eqL);
fprintf('Right trendline: %s\n',eqR);

%% FUNCTIONS
function A = processArm(filename,Fs,fl,fu,fn,BW,fe)

    %% STEP 1: IMPORT DATA
    T = readtable(filename,'VariableNamingRule','preserve');

    emg = double(T.('ECG1'));
    force = double(T.('Grip Strength Sensor'));

    emg = emg(:);
    force = force(:);
    t = (0:numel(emg)-1)'/Fs;

    missing = ~isfinite(emg) | ~isfinite(force);

    if any(missing)
        warning('%s contains %d missing samples.', ...
            filename,nnz(missing));
    end

    % Interpolate missing samples only to permit filtering.
    emgFilled = fillmissing(emg,'linear','EndValues','nearest');
    forceFilled = fillmissing(force,'linear','EndValues','nearest');

    %% STEP 2: DE-MEAN EMG
    x_mean = mean(emgFilled);
    x_demean = emgFilled-x_mean;

    %% STEP 3: SECOND-ORDER BUTTERWORTH BAND-PASS
    [b_bp,a_bp] = butter(2,[fl fu]/(Fs/2),'bandpass');
    x_bp = filtfilt(b_bp,a_bp,x_demean);

    %% STEP 4: 60 Hz IIR NOTCH FILTER
    w0 = 2*pi*fn/Fs;
    r = 1-pi*BW/Fs;

    b_n = [1 -2*cos(w0) 1];
    a_n = [1 -2*r*cos(w0) r^2];

    b_n = b_n*(sum(a_n)/sum(b_n));
    x_n = filtfilt(b_n,a_n,x_bp);

    %% STEP 5: FULL-WAVE RECTIFICATION
    x_rectified = abs(x_n);

    %% STEP 6: LINEAR ENVELOPE
    [b_env,a_env] = butter(2,fe/(Fs/2),'low');
    x_envelope = filtfilt(b_env,a_env,x_rectified);

    x_bp(missing) = NaN;
    x_envelope(missing) = NaN;
    force(missing) = NaN;

    A.t = t;
    A.filtered = x_bp;
    A.envelope = x_envelope;
    A.force = force;
    A.forceFilled = forceFilled;
    A.valid = ~missing;
end

function A = detectContractions(A,Fs)

    %% CONTRACTION DETECTION
    f = A.forceFilled;

    % Resting force estimated from lower-valued samples.
    sorted = sort(f(isfinite(f)));
    nBase = max(1,round(0.25*numel(sorted)));
    baseline = median(sorted(1:nBase));

    peakForce = max(f)-baseline;

    % A squeeze starts when force exceeds 5% of maximum.
    threshold = baseline+max(5,0.05*peakForce);

    active = f > threshold;

    % Exclude invalid samples.
    active(~A.valid) = false;

    maxGap = round(0.05*Fs);
    edges = diff([false;active;false]);
    starts = find(edges==1);
    ends = find(edges==-1)-1;

    for i = 1:numel(ends)-1
        gap = starts(i+1)-ends(i)-1;

        if gap <= maxGap && ...
                all(A.valid(ends(i)+1:starts(i+1)-1))
            active(ends(i)+1:starts(i+1)-1) = true;
        end
    end

    edges = diff([false;active;false]);
    starts = find(edges==1);
    ends = find(edges==-1)-1;

    % Retain contractions lasting at least 0.25 seconds.
    keep = (ends-starts+1) >= round(0.25*Fs);
    starts = starts(keep);
    ends = ends(keep);

    % Reject segments that are too weak to be genuine squeezes.
    keep = false(size(starts));

    for i = 1:numel(starts)
        segment = f(starts(i):ends(i));
        keep(i) = max(segment)-baseline >= 0.08*peakForce;
    end

    starts = starts(keep);
    ends = ends(keep);

    if numel(starts) < 2
        error('Fewer than two contractions detected. Check force data.');
    end

    A.starts = starts;
    A.ends = ends;
    A.baseline = baseline;

    %% AVERAGE FORCE AND EMG FOR EACH CONTRACTION
    n = numel(starts);
    A.meanEMG = zeros(n,1);
    A.meanForce = zeros(n,1);
    A.peakForce = zeros(n,1);

    for i = 1:n
        idx = starts(i):ends(i);
        idx = idx(A.valid(idx));

        A.meanEMG(i) = mean(A.envelope(idx));
        A.meanForce(i) = mean(A.force(idx));
        A.peakForce(i) = max(A.force(idx));
    end
end

function plotSignals(A,name,num,blue,coral,grey)

    %% REQUIRED: ALL CONTRACTIONS WITH TWO Y-AXES
    figure(num); clf;
    set(gcf,'Color','w','Position',[100 100 1100 550]);

    yyaxis left
    h1 = plot(A.t,A.filtered,'Color',grey,'LineWidth',0.7);
    hold on;
    h2 = plot(A.t,A.envelope,'Color',blue,'LineWidth',2);
    ylabel('EMG Amplitude (channel units)');

    yyaxis right
    h3 = plot(A.t,A.force,'Color',coral,'LineWidth',1.4);
    ylabel('Grip Force (N)');

    xlabel('Time (s)');
    title([name ' - Filtered EMG, Envelope and Force']);

    legend([h1 h2 h3], ...
        {'Band-Pass Filtered EMG','EMG Envelope','Grip Force'}, ...
        'Location','northoutside', ...
        'Orientation','horizontal','Box','off');

    xlim([A.t(1) A.t(end)]);
    formatGraph(gca);
end

function delay = plotOnset(A,name,num,blue,coral,Fs)

    %% MAXIMUM CONTRACTION ONSET AND DELAY
    [~,maxIdx] = max(A.peakForce);

    s = A.starts(maxIdx);
    e = A.ends(maxIdx);

    lo = max(1,s-round(0.6*Fs));
    hi = min(numel(A.t),s+round(0.9*Fs));

    % Find force onset relative to the resting force.
    localPeak = max(A.forceFilled(s:e));
    forceThreshold = A.baseline + ...
        0.05*(localPeak-A.baseline);

    searchStart = max(1,s-round(0.4*Fs));
    forceCandidates = find( ...
        A.forceFilled(searchStart:s) >= forceThreshold);

    if isempty(forceCandidates)
        forceOn = s;
    else
        forceOn = searchStart+forceCandidates(1)-1;
    end

    % Find EMG onset from a rise above its resting envelope.
    baselineIdx = lo:max(lo,forceOn-round(0.1*Fs));
    baselineEMG = A.envelope(baselineIdx);
    baselineEMG = baselineEMG(isfinite(baselineEMG));

    emgBase = median(baselineEMG);
    emgNoise = median(abs(baselineEMG-emgBase));

    emgThreshold = emgBase+max(4*emgNoise, ...
        0.10*(max(A.envelope(s:e))-emgBase));

    emgCandidates = find( ...
        A.envelope(lo:forceOn) >= emgThreshold);

    if isempty(emgCandidates)
        emgOn = NaN;
        delay = NaN;
        warning('%s EMG onset could not be identified.',name);
    else
        emgOn = lo+emgCandidates(1)-1;
        delay = (A.t(forceOn)-A.t(emgOn))*1000;
    end

    %% PLOT 
    figure(num); clf;
    set(gcf,'Color','w','Position',[140 120 950 540]);

    yyaxis left
    h1 = plot(A.t(lo:hi),A.envelope(lo:hi), ...
        'Color',blue,'LineWidth',2);
    ylabel('EMG Envelope Amplitude');

    yyaxis right
    h2 = plot(A.t(lo:hi),A.force(lo:hi), ...
        'Color',coral,'LineWidth',2);
    ylabel('Grip Force (N)');

    if isfinite(emgOn)
        xline(A.t(emgOn),'--','EMG onset', ...
            'Color',blue,'LineWidth',1.5);
    end

    xline(A.t(forceOn),'--','Force onset', ...
        'Color',coral,'LineWidth',1.5);

    xlabel('Time (s)');

    if isfinite(delay)
        title(sprintf('%s - EMG-to-Force Delay: %.1f ms', ...
            name,delay));
    else
        title([name ' - Onset Detection Inconclusive']);
    end

    legend([h1 h2],{'EMG Envelope','Grip Force'}, ...
        'Location','northoutside', ...
        'Orientation','horizontal','Box','off');

    formatGraph(gca);
end
function formatGraph(ax)

    ax.FontName = 'Arial';
    ax.FontSize = 12;
    ax.LineWidth = 0.9;
    ax.TickDir = 'out';
    ax.Box = 'off';

    grid(ax,'on');
    ax.GridAlpha = 0.2;

    ax.Title.FontSize = 15;
    ax.Title.FontWeight = 'bold';
end
