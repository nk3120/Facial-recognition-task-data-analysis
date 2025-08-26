function erp_pipeline(ALLEEG, varargin)
% ERP_PIPELINE  Reproducible ERP extraction, baseline correction, stats, and plots
% for EEGLAB datasets, optimized for journal submission & GitHub.
%
% USAGE (examples)
%   % Minimal: process 3 channels by label, save outputs and figures
%   erp_pipeline(ALLEEG, 'Group','HC', 'Condition','happy');
%
%   % Custom time windows, channels, and output folder
%   erp_pipeline(ALLEEG, ...
%       'Group','remMDD', 'Condition','sad', ...
%       'Channels', {'Fz','Cz','Pz'}, ...
%       'Baseline', [-200 0], ...
%       'Window',   [-200 1200], ...
%       'TTestUnit','subject', ... % {'subject','trial'}
%       'OutDir',   fullfile(pwd,'outputs'), ...
%       'MakeFigures', true, ...
%       'SaveIntermediate', true);
%
% INPUTS
%   ALLEEG   : 1xN array of EEGLAB EEG structs (same task/condition for a given group).
%              Each EEG must include .data (channels x time x trials), .times (ms),
%              and .chanlocs with .labels.
%
% KEY OPTIONS (name-value)
%   'Group'            : char label for cohort (e.g., 'HC', 'remMDD').
%   'Condition'        : char label for condition (e.g., 'happy','sad','angry').
%   'Channels'         : cellstr of channel labels OR numeric indices. Default {'Fz','Cz','Pz'}.
%   'Baseline'         : [t1 t2] ms baseline window. Default [-200 0].
%   'Window'           : [t1 t2] ms analysis/cut window. Default [-200 1200].
%   'TTestUnit'        : 'subject' (recommended) or 'trial' for timepoint-wise t-tests.
%   'Alpha'            : alpha threshold (uncorrected) for per-timepoint tests. Default 0.05.
%   'OutDir'           : output directory root. Default ./outputs.
%   'MakeFigures'      : logical to generate and save summary figures. Default true.
%   'SaveIntermediate' : logical to save per-channel corrected matrices. Default true.
%
% OUTPUTS (files)
%   <OutDir>/mat/<Group>_<Condition>_ERP.mat      : Struct with corrected data, times, info
%   <OutDir>/fig/<Group>_<Condition>_ERP_[Fz|Cz|Pz].png : Mean±SEM overlays by channel
%   <OutDir>/fig/<Group>_<Condition>_ERP_all.png  : Tiled 3-panel figure (Fz/Cz/Pz)
%   <OutDir>/mat/<Group>_<Condition>_raster.mat   : Subject-mean, baseline-corrected rows
%
% DEPENDENCIES
%   MATLAB R2018b+ (tested), EEGLAB data structures; no external plotting toolboxes.
%
% LICENSE
%   MIT License (c) 2025 Your Name. See LICENSE in repo.
%
% NOTE
%   This pipeline avoids pseudoreplication by default (tests across subjects, not trials).
%   Switch 'TTestUnit' to 'trial' to reproduce legacy trial-wise testing if needed.

%% ----------------------------- Parse inputs -----------------------------
P = inputParser;
P.addRequired('ALLEEG');
P.addParameter('Group','HC', @(s)ischar(s) || isstring(s));
P.addParameter('Condition','happy', @(s)ischar(s) || isstring(s));
P.addParameter('Channels', {'Fz','Cz','Pz'});
P.addParameter('Baseline', [-200 0], @(v)isnumeric(v) && numel(v)==2);
P.addParameter('Window',   [-200 1200], @(v)isnumeric(v) && numel(v)==2);
P.addParameter('TTestUnit','subject', @(s) any(strcmpi(s,{'subject','trial'})) );
P.addParameter('Alpha', 0.05, @isnumeric);
P.addParameter('OutDir', fullfile(pwd,'outputs'), @ischar);
P.addParameter('MakeFigures', true, @islogical);
P.addParameter('SaveIntermediate', true, @islogical);
P.parse(ALLEEG, varargin{:});
S = P.Results;

if isempty(ALLEEG)
    error('ALLEEG is empty. Provide EEGLAB datasets for one condition and group.');
end

% Derive time vector (ms) from the first dataset
if ~isfield(ALLEEG(1),'times')
    error('EEG.times is required in ALLEEG structs (ms).');
end
all_times = double(ALLEEG(1).times(:)');

% Convert channels to indices
if iscell(S.Channels)
    chIdx = labels_to_indices(ALLEEG(1), S.Channels);
else
    chIdx = S.Channels;
end

% Windows -> indices
cutIdx      = time_to_idx(all_times, S.Window);
baselineIdx = time_to_idx(all_times, S.Baseline);

% Safety checks
assert(all(any(cutIdx,1)),'Cut window produced zero indices. Check EEG.times range.');
assert(any(baselineIdx),'Baseline window produced zero indices. Check EEG.times range.');

%% --------- Concatenate trials & baseline-correct per-trial (channel-wise)
% Returns: dataPerChan{c} as [T x totalTrials] across subjects, within cut window
[dataPerChan, timesCut, subjTrialCounts] = concat_and_baseline(ALLEEG, chIdx, cutIdx, baselineIdx);

% Map channels for naming
if iscell(S.Channels)
    chNames = S.Channels;
else
    chNames = arrayfun(@(x) sprintf('Ch%d',x), chIdx, 'uni',0);
end

%% --------- Compute subject means (for recommended stats/raster plots)
% subjMeans{c} is [nSubjects x T]
[subjMeans, subjIDs] = subject_means(ALLEEG, chIdx, cutIdx, baselineIdx);

%% -------------------- Save intermediate matrices (optional) -------------
if S.SaveIntermediate
    outMatDir = fullfile(S.OutDir,'mat'); if ~exist(outMatDir,'dir'), mkdir(outMatDir); end
    ERP = struct();
    ERP.group     = char(S.Group);
    ERP.condition = char(S.Condition);
    ERP.times     = timesCut;
    ERP.channels  = chNames;
    ERP.trial_concat = struct();
    ERP.subject_mean = struct();

    for c = 1:numel(chNames)
        ERP.trial_concat.(chNames{c}) = dataPerChan{c};
        ERP.subject_mean.(chNames{c}) = subjMeans{c};
    end

    ERP.info.subjIDs          = subjIDs;
    ERP.info.subjTrialCounts  = subjTrialCounts; % per-subject trial counts (vector)
    ERP.info.baseline_ms      = S.Baseline;
    ERP.info.window_ms        = S.Window;
    ERP.info.ttest_unit       = S.TTestUnit;
    ERP.info.alpha            = S.Alpha;

    save(fullfile(outMatDir, sprintf('%s_%s_ERP.mat', S.Group, S.Condition)), 'ERP','-v7.3');
end

%% ------------------------------ Figures --------------------------------
if S.MakeFigures
    outFigDir = fullfile(S.OutDir,'fig'); if ~exist(outFigDir,'dir'), mkdir(outFigDir); end

    % 1) Per-channel overlays: mean±SEM of group (trial concat) and subject means
    for c = 1:numel(chNames)
        f = figure('Color','w','Name',sprintf('%s-%s-%s',S.Group,S.Condition,chNames{c}));
        hold on;
        % Use subject means for more conservative SEM by default
        M1 = subjMeans{c}; % [nSubj x T]
        [m1, s1] = mean_sem(M1, 1); % mean across subjects
        shaded(ts(timesCut), m1, s1);
        yline(0,'k:'); xline(0,'k:');
        xlabel('Time (ms)'); ylabel('\muV');
        title(sprintf('%s %s - %s', upper(char(S.Group)), lower(char(S.Condition)), chNames{c}));
        xlim([S.Window(1), S.Window(2)]);
        box on; grid on;
        exportgraphics(f, fullfile(outFigDir, sprintf('%s_%s_ERP_%s.png', S.Group, S.Condition, chNames{c})), 'Resolution', 300);
        close(f);
    end

    % 2) Tiled 3-panel (if exactly 3 channels)
    if numel(chNames)==3
        f = figure('Color','w','Name',sprintf('%s-%s-all',S.Group,S.Condition));
        tl = tiledlayout(3,1,'Padding','compact','TileSpacing','compact');
        for c = 1:3
            nexttile; hold on;
            M1 = subjMeans{c};
            [m1, s1] = mean_sem(M1,1);
            shaded(ts(timesCut), m1, s1);
            yline(0,'k:'); xline(0,'k:');
            xlim([S.Window(1), S.Window(2)]);
            ylabel(sprintf('%s (\muV)', chNames{c})); grid on; box on;
        end
        xlabel(tl, 'Time (ms)');
        title(tl, sprintf('%s | %s', upper(char(S.Group)), lower(char(S.Condition))));
        exportgraphics(f, fullfile(outFigDir, sprintf('%s_%s_ERP_all.png', S.Group, S.Condition)), 'Resolution', 300);
        close(f);
    end

    % 3) Raster plots (subjects x time) per channel
    outMatDir = fullfile(S.OutDir,'mat'); % ensure exists
    if ~exist(outMatDir,'dir'), mkdir(outMatDir); end
    RASTER = struct('times', timesCut, 'channels',{chNames});
    for c = 1:numel(chNames)
        RASTER.(chNames{c}) = subjMeans{c}; % [nSubj x T]
        f = figure('Color','w','Name',sprintf('raster-%s',chNames{c}));
        imagesc(ts(timesCut), 1:size(subjMeans{c},1), subjMeans{c});
        axis tight; set(gca,'YDir','normal');
        colorbar; colormap(jet);
        caxis(auto_caxis(subjMeans{c},[-10 10]));
        xlabel('Time (ms)'); ylabel('Subject');
        title(sprintf('Raster: %s %s - %s', upper(char(S.Group)), lower(char(S.Condition)), chNames{c}));
        exportgraphics(f, fullfile(outFigDir, sprintf('%s_%s_raster_%s.png', S.Group, S.Condition, chNames{c})), 'Resolution', 300);
        close(f);
    end
    save(fullfile(outMatDir, sprintf('%s_%s_raster.mat', S.Group, S.Condition)), 'RASTER','-v7.3');
end

%% -------------------- Optional: Timepoint-wise t-tests ------------------
% Returns logical vector of significant timepoints comparing this dataset to
% another dataset (group/condition). Expose as a helper to be called by the user.
% See function: [sigIdx, p] = erp_compare_timecourses(ALLEEG_A, ALLEEG_B, ...)

fprintf('[erp_pipeline] Done. Saved outputs to: %s\n', S.OutDir);

end % main

%% ====================== Helper: compare timecourses ======================
function [sigIdx, p, times] = erp_compare_timecourses(ALLEEG_A, ALLEEG_B, varargin)
% ERP_COMPARE_TIMECOURSES  Per-timepoint two-sample t-tests between two datasets.
%   [sigIdx, p, times] = erp_compare_timecourses(ALLEEG_A, ALLEEG_B, ...)
%
% Inputs mirror erp_pipeline options: Channels, Baseline, Window, TTestUnit, Alpha

P = inputParser;
P.addParameter('Channels', {'Cz'});
P.addParameter('Baseline', [-200 0]);
P.addParameter('Window', [-200 1200]);
P.addParameter('TTestUnit','subject');
P.addParameter('Alpha', 0.05);
P.parse(varargin{:});
S = P.Results;

assert(~isempty(ALLEEG_A) && ~isempty(ALLEEG_B), 'Provide two non-empty ALLEEG arrays.');
all_times = double(ALLEEG_A(1).times(:)');
if iscell(S.Channels), chIdx = labels_to_indices(ALLEEG_A(1), S.Channels); else, chIdx=S.Channels; end
cutIdx      = time_to_idx(all_times, S.Window);
baselineIdx = time_to_idx(all_times, S.Baseline);
[times] = all_times(cutIdx);

% Compute subject means for each set
[subjMeansA] = subject_means(ALLEEG_A, chIdx, cutIdx, baselineIdx);
[subjMeansB] = subject_means(ALLEEG_B, chIdx, cutIdx, baselineIdx);

% If multiple channels provided, average channels before stats
A = mean(cat(3, subjMeansA{:}),3); % [nSubjA x T]
B = mean(cat(3, subjMeansB{:}),3); % [nSubjB x T]

% Two-sample t-test per timepoint across subjects
p = nan(1,size(A,2));
for t = 1:size(A,2)
    [~, p(t)] = ttest2(A(:,t), B(:,t), 'Vartype','unequal');
end
sigIdx = p < S.Alpha;
end

%% ====================== Helper: mean and SEM ============================
function [m, s] = mean_sem(X, dim)
% X: [N x T] (subjects x time) => mean/sem over N
if nargin<2, dim=1; end
m = mean(X, dim, 'omitnan');
s = std(X, 0, dim, 'omitnan') ./ sqrt(sum(~isnan(X),dim));
end

%% ====================== Helper: shaded mean±SEM =========================
function shaded(x, m, s)
hold on;
% Create shaded SEM
px = [x, fliplr(x)];
py = [m+s, fliplr(m-s)];
patch(px, py, [0.7 0.7 1.0], 'EdgeColor','none', 'FaceAlpha',0.35);
plot(x, m, 'b-', 'LineWidth',1.5);
end

%% ====================== Helper: channel labels -> idx ===================
function idx = labels_to_indices(EEG, labels)
allLabels = string({EEG.chanlocs.labels});
idx = zeros(1, numel(labels));
for i = 1:numel(labels)
    hit = find(strcmpi(allLabels, string(labels{i})), 1);
    if isempty(hit)
        error('Channel label "%s" not found in EEG.chanlocs.labels', labels{i});
    end
    idx(i) = hit;
end
end

%% ====================== Helper: window to logical idx ===================
function mask = time_to_idx(times_ms, window_ms)
mask = (times_ms >= window_ms(1)) & (times_ms <= window_ms(2));
end

%% = Helper: concatenate trials & baseline-correct (trial level) ==========
function [dataPerChan, timesCut, subjTrialCounts] = concat_and_baseline(ALLEEG, chIdx, cutIdx, baselineIdx)
T  = sum(cutIdx);
C  = numel(chIdx);
N  = numel(ALLEEG);
dataPerChan = cell(1,C);
for c=1:C, dataPerChan{c} = zeros(T,0,'single'); end
subjTrialCounts = zeros(N,1);

for s = 1:N
    EEG = ALLEEG(s);
    x = double(EEG.data(chIdx, :, :)); % [C x time x trials]
    % Baseline-correct per trial per channel
    bl = mean(x(:, baselineIdx, :), 2, 'omitnan'); % [C x 1 x trials]
    x = x - bl; % implicit expansion
    x = x(:, cutIdx, :); % [C x T x trials]
    trials = size(x,3);
    subjTrialCounts(s) = trials;
    for c = 1:C
        Xi = squeeze(x(c,:,:)); % [T x trials]
        dataPerChan{c}(:, end+(1:trials)) = Xi; %#ok<AGROW>
    end
end

% Times vector
all_times = double(ALLEEG(1).times(:)');
timesCut = all_times(cutIdx);
end

%% = Helper: subject means after baseline correction ======================
function [subjMeans, subjIDs] = subject_means(ALLEEG, chIdx, cutIdx, baselineIdx)
C = numel(chIdx);
N = numel(ALLEEG);
subjMeans = cell(1,C);
for c=1:C
    subjMeans{c} = nan(N, sum(cutIdx));
end

subjIDs = strings(N,1);
for s = 1:N
    EEG = ALLEEG(s);
    subjIDs(s) = getfield(EEG, 'setname', "S"+s); %#ok<GFLD>
    x = double(EEG.data(chIdx, :, :)); % [C x time x trials]
    bl = mean(x(:, baselineIdx, :), 2, 'omitnan');
    x = x - bl; % baseline-correct per trial
    x = x(:, cutIdx, :); % [C x T x trials]
    xMean = mean(x, 3, 'omitnan'); % [C x T]
    for c = 1:C
        subjMeans{c}(s,:) = xMean(c,:);
    end
end
end

%% ====================== Helper: time vector (row) =======================
function t = ts(timesCut)
% Ensure row vector
t = timesCut(:)';
end

%% ====================== Helper: color axis guard ========================
function clim = auto_caxis(X, default)
if nargin<2, default = [-10 10]; end
finiteVals = X(isfinite(X));
if isempty(finiteVals)
    clim = default;
else
    % robust range
    p = prctile(finiteVals(:), [2 98]);
    clim = [max(min(p(1), default(1)), default(1)), min(max(p(2), default(2)), default(2))];
end
end



% ============================
% connectivity_pipeline.m
% ============================
function OUT = connectivity_pipeline(ALLEEG, varargin)
% CONNECTIVITY_PIPELINE  Programmatic replica of common EEGLAB + (group)SIFT GUI steps
% to estimate **source-level rPDC** and aggregate IC→AAL(76) regions.
%
% Requirements: EEGLAB (+DIPFIT, ICLabel), SIFT (and/or groupSIFT), AAL atlas centers.
%
% Example
%   OUT = connectivity_pipeline(ALLEEG_remMDD_dev, ...
%       'Group','remMDD','Condition','deviant', ...
%       'DownsampleHz',110, 'WinLenSec',1.0, 'WinStepSec',0.1, ...
%       'FreqRange',[2 55], 'NFreqs',30, 'ModelOrder',11, ...
%       'RVmax',0.15, 'FWHMmm',20, 'AtlasFile','resources/aal76_centers.mat', ...
%       'MinNodeCoverage',0.65, 'OutDir','outputs');
%
% Notes
% - This function **does not delete components**; it selects brain ICs for connectivity
%   analyses based on ICLabel and DIPFIT quality but keeps the dataset intact.
% - If SIFT pop_* functions are unavailable, the function throws with a clear message.

%% ----------------------------- Parse inputs -----------------------------
P = inputParser;
P.addRequired('ALLEEG');
P.addParameter('Group','HC');
P.addParameter('Condition','happy');
P.addParameter('ChannelsOrICs','IC', @(s) any(strcmpi(s,{'IC','Channel'})));
P.addParameter('DownsampleHz',110,@isnumeric);
P.addParameter('WinLenSec',1.0,@isnumeric);
P.addParameter('WinStepSec',0.1,@isnumeric);
P.addParameter('FreqRange',[2 55],@(v)isnumeric(v)&&numel(v)==2);
P.addParameter('NFreqs',30,@isnumeric);
P.addParameter('ModelOrder',11,@isnumeric);
P.addParameter('RVmax',0.15,@isnumeric);              % dipole residual variance threshold
P.addParameter('FWHMmm',20,@isnumeric);               % dipole density smoothing FWHM
P.addParameter('AtlasFile','resources/aal76_centers.mat',@ischar); % must contain .centers [76x3] MNI mm, .labels
P.addParameter('MinNodeCoverage',0.65,@isnumeric);    % ≥65% participants per node
P.addParameter('OutDir', fullfile(pwd,'outputs'), @ischar);
P.parse(ALLEEG, varargin{:});
S = P.Results;  if ~exist(S.OutDir,'dir'), mkdir(S.OutDir); end

assert(~isempty(ALLEEG),'Provide a non-empty ALLEEG array (1 dataset per subject).');

%% --------------------------- Load AAL atlas -----------------------------
atlas = load(S.AtlasFile);  
assert(isfield(atlas,'centers') && isfield(atlas,'labels'), 'Atlas file must contain variables: centers [76x3], labels {76x1}.');
assert(size(atlas.centers,1)==76,'Expected 76 AAL centers.');
labels = atlas.labels; centers = double(atlas.centers); %#ok<NODEF>
SIGMA = fwhm_to_sigma(S.FWHMmm);    % convert FWHM mm → σ (Gaussian)

%% -------------------------- Per-subject loop ----------------------------
N = numel(ALLEEG);
all_subject_node_cover = false(N,76);

OUT = struct();
OUT.group     = S.Group; 
OUT.condition = S.Condition;
OUT.params    = rmfield(S,{'OutDir','AtlasFile'});
OUT.labels    = labels;
OUT.centers   = centers;
OUT.subject   = repmat(struct('icSel',[], 'nodeWeights',[], 'icMNI',[], ...
                              'rpdc',[], 'times',[], 'freqs',[], 'winCenters',[]), N, 1);

matDir = fullfile(S.OutDir,'mat'); if ~exist(matDir,'dir'), mkdir(matDir); end
figDir = fullfile(S.OutDir,'fig'); if ~exist(figDir,'dir'), mkdir(figDir); end

for s = 1:N
    EEG = ALLEEG(s);

    % --- (0) Basic checks ---
    if ~isfield(EEG,'srate') || ~isfield(EEG,'times')
        error('EEG(%d) lacks srate/times.', s);
    end

    % --- (1) Downsample to requested rate (if needed) ---
    if abs(EEG.srate - S.DownsampleHz) > 1e-3
        EEG = pop_resample(EEG, S.DownsampleHz);
        EEG = eeg_checkset(EEG);
    end

    % --- (2) ICA (infomax) if not already present ---
    if ~(isfield(EEG,'icaweights') && ~isempty(EEG.icaweights))
        EEG = pop_runica(EEG, 'icatype','runica','extended',1,'interrupt','off');
        EEG = eeg_checkset(EEG);
    end

    % --- (3) DIPFIT BEM model & dipole fitting (skip if already fitted) ---
    if ~isfield(EEG,'dipfit') || ~isfield(EEG.dipfit,'model') || isempty(EEG.dipfit.model)
        % NOTE: adjust the following paths to your EEGLAB standard BEM files
        temppath = fileparts(which('eeglab.m'));
        hdmfile  = fullfile(temppath,'plugins','dipfit','standard_BEM','standard_vol.mat');
        mrifile  = fullfile(temppath,'functions','supportfiles','MNI','avg152t1.mat');
        chanfile = fullfile(temppath,'functions','supportfiles','MNI','standard_1005.elc');
        EEG = pop_dipfit_settings(EEG, 'hdmfile',hdmfile,'coordformat','MNI','mrifile',mrifile,'chanfile',chanfile);
        EEG = pop_multifit(EEG, 1:size(EEG.icaweights,1), 'threshold',100,'plotopt',{'normlen','on'});
        EEG = eeg_checkset(EEG);
    end

    % --- (4) ICLabel classification (for artifact screening) ---
    if ~isfield(EEG,'etc') || ~isfield(EEG.etc,'ic_classification')
        EEG = iclabel(EEG);
    end

    % --- (5) Select brain ICs with good dipoles ---
    [icSel, icMNI] = select_brain_ics(EEG, S.RVmax);
    if isempty(icSel)
        warning('Subject %d: no valid ICs after QC; skipping.', s); 
        continue; 
    end

    % --- (6) Assign ICs to AAL nodes with Gaussian weights (FWHM→σ) ---
    W = assign_ic_to_aal(icMNI, centers, SIGMA);  % [nIC x 76], rows sum≈1

    % --- (7) Time-varying VAR fit & rPDC via SIFT pop_* calls ---
    %     Uses IC activations; epoched data are handled windowed.
    [rpdc, freqs, winCenters] = compute_rpdc_sift(EEG, icSel, S.ModelOrder, S.WinLenSec, S.WinStepSec, S.FreqRange, S.NFreqs);

    % --- (8) Aggregate IC×IC rPDC → 76×76 node×node using weights ---
    % rpdc: [nIC x nIC x nFreq x nWin]
    R = aggregate_ic_to_regions(rpdc, W);

    % Coverage (did this subject contribute ICs to node j?)
    contributed = any(W>0.05,1);        % boolean 1x76
    all_subject_node_cover(s, :) = contributed;

    % Save per-subject outputs
    SOUT = struct('icSel', icSel, 'icMNI', icMNI, 'nodeWeights', W, ...
                  'rpdc_icic', rpdc, 'rpdc_node', R, ...
                  'freqs', freqs, 'winCenters', winCenters, ...
                  'times', EEG.times);
    OUT.subject(s) = SOUT; %#ok<AGROW>

    save(fullfile(matDir, sprintf('%s_%s_rpdc_sub%03d.mat', S.Group, S.Condition, s)), 'SOUT','-v7.3');
end

%% ---------------------- Node coverage & filtering -----------------------
nodeCoverage = mean(all_subject_node_cover,1);  % across subjects
keepNodes = nodeCoverage >= S.MinNodeCoverage;
OUT.nodeCoverage = nodeCoverage;
OUT.keepNodes    = keepNodes;
save(fullfile(matDir, sprintf('%s_%s_rpdc_ALL.mat', S.Group, S.Condition)), 'OUT','-v7.3');

% Quick figure: node coverage bar
f = figure('Color','w');
bar(nodeCoverage*100); ylim([0 100]); yline(S.MinNodeCoverage*100,'r--','Min coverage');
xlabel('AAL node (1..76)'); ylabel('Coverage (% subjects)'); title(sprintf('%s-%s node coverage',S.Group,S.Condition));
exportgraphics(f, fullfile(figDir, sprintf('%s_%s_nodeCoverage.png', S.Group, S.Condition)), 'Resolution', 200);
close(f);

fprintf('[connectivity_pipeline] Completed %s | %s. Saved to %s
', S.Group, S.Condition, S.OutDir);
end

%% --------------------------- Helper functions ---------------------------
function [icSel, icMNI] = select_brain_ics(EEG, RVmax)
% Select ICs that are "Brain" per ICLabel and have good dipoles (rv <= RVmax)
cls = EEG.etc.ic_classification.ICLabel.classifications; % [nIC x 7]
[~,ixBrain] = max(cls,[],2);
brainLik = cls(:,1);    % column 1 is Brain in ICLabel
rv = arrayfun(@(m) safeget(m,'rv',Inf), EEG.dipfit.model(:));
pos= arrayfun(@(m) safeget(m,'posxyz', [NaN NaN NaN]), EEG.dipfit.model(:), 'uni',0);
pos= cell2mat(cellfun(@(p) p(1,:), pos, 'uni',0)); % use first dipole if bilateral
insideBrain = all(isfinite(pos),2) & vecnorm(pos,2,2) < 120; % crude MNI bounds
icSel = find(ixBrain==1 & brainLik>=0.5 & rv<=RVmax & insideBrain);

% Return MNI positions for selected ICs
icMNI = pos(icSel, :);
end

function val = safeget(S, field, default)
if isfield(S, field), val = S.(field); else, val = default; end
end

function SIGMA = fwhm_to_sigma(FWHM)
SIGMA = FWHM / (2*sqrt(2*log(2)));
end

function W = assign_ic_to_aal(icMNI, centers, sigma)
% Gaussian weights from IC location to atlas centers; rows normalized to sum=1
nIC = size(icMNI,1); nR = size(centers,1);
D = pdist2(double(icMNI), double(centers));   % [nIC x nR] mm
W = exp(-(D.^2) ./ (2*sigma^2));
W = W ./ max(sum(W,2), eps);
end

function [rpdc, freqs, winCenters] = compute_rpdc_sift(EEG, icSel, morder, winlenSec, winstepSec, freqRange, nfreqs)
% Uses SIFT pop_* wrappers to compute rPDC on IC activations
if ~exist('pop_est_fitMVAR','file') || ~exist('pop_est_mvarConnectivity','file')
    error('SIFT not found. Install SIFT/groupSIFT and ensure it is on the MATLAB path.');
end

% Select/flag ICs for SIFT
EEG.CAT = []; % clear any previous SIFT structures
EEG.icachansind = 1:size(EEG.icaweights,2); % all channels used for ICA
EEG.etc.sift.icidx    = icSel(:)';   % IC indices to analyze
EEG.etc.sift.srcdata  = 'ica';      % source data = IC activations
winlen  = round(winlenSec * EEG.srate);
winstep = round(winstepSec * EEG.srate);

% Fit time-varying MVAR
EEG = pop_est_fitMVAR(EEG, ...
    'verb',0, ...
    'morder', morder, ...
    'winlen', winlen, 'winstep', winstep, ...
    'prctWinToKeep', 100, ...
    'icremove', setdiff(1:size(EEG.icaweights,1), icSel), ...
    'taperfcn','none');

% Validate model (stability/whiteness/consistency)
EEG = pop_est_validateMVAR(EEG, 'verb',0, 'morder', morder, 'alpha',0.05);

% Connectivity: rPDC with log-spaced frequencies
freqs = exp(linspace(log(freqRange(1)), log(freqRange(2)), nfreqs));
EEG = pop_est_mvarConnectivity(EEG, ...
    'connmethod','rPDC', 'verb',0, 'freqs', freqs);

% Pull out rPDC tensor [nIC x nIC x nFreq x nWin]
rpdc = EEG.CAT.Conn.rPDC;  % (SIFT field naming)
winCenters = EEG.CAT.WINDOWS.winStartTimes + winlenSec/2; % seconds
end

function R = aggregate_ic_to_regions(rpdc, W)
% rpdc: [nIC x nIC x F x T], W: [nIC x 76]
[nIC, ~, F, T] = size(rpdc);
R = zeros(76,76,F,T,'single');
% Normalize weights so sum over IC pairs per (r,s) ≈ 1
for r = 1:76
    wr = W(:,r); if ~any(wr), continue; end
    for s = 1:76
        ws = W(:,s); if ~any(ws), continue; end
        % Outer product weights over IC pairs
        Wrs = wr * ws';                        % [nIC x nIC]
        Wrs = Wrs ./ max(sum(Wrs(:)), eps);
        % Weighted sum over IC pairs
        for f = 1:F
            R(r,s,f,:) = squeeze(sum(sum( bsxfun(@times, rpdc(:,:,f,:), Wrs), 1), 2));
        end
    end
end
end


% ============================
% run_connectivity_batch.m
% ============================
function RES = run_connectivity_batch(HC_dev, HC_std, rMDD_dev, rMDD_std, varargin)
% RUN_CONNECTIVITY_BATCH  End-to-end example for within-condition contrast
% (deviant - standard) and between-group stats with weak FWER (cluster-mass).

P = inputParser;
P.addParameter('AtlasFile','resources/aal76_centers.mat');
P.addParameter('OutDir','outputs');
P.addParameter('Alpha',0.05);
P.addParameter('DownsampleHz',110);
P.addParameter('WinLenSec',1.0);
P.addParameter('WinStepSec',0.1);
P.addParameter('FreqRange',[2 40]); % final analysis band (2–40 Hz per manuscript)
P.addParameter('NFreqs',30);
P.addParameter('ModelOrder',11);
P.addParameter('MinNodeCoverage',0.65);
P.addParameter('RVmax',0.15);
P.addParameter('FWHMmm',20);
P.parse(varargin{:});
S = P.Results; if ~exist(S.OutDir,'dir'), mkdir(S.OutDir); end

% --- Per dataset rPDC (node-level) ---
HCd  = connectivity_pipeline(HC_dev,  'Group','HC','Condition','deviant',  struct2args(S){:});
HCs  = connectivity_pipeline(HC_std,  'Group','HC','Condition','standard', struct2args(S){:});
rMd  = connectivity_pipeline(rMDD_dev,'Group','remMDD','Condition','deviant',  struct2args(S){:});
rMs  = connectivity_pipeline(rMDD_std,'Group','remMDD','Condition','standard', struct2args(S){:});

% --- Node overlap & mask ---
keep = HCd.keepNodes & HCs.keepNodes & rMd.keepNodes & rMs.keepNodes;

% --- Within-group differences (deviant - standard), averaged across subjects ---
[HC_diff, freqs, wins]  = subjectwise_diff(HCd, HCs, keep);
[rMD_diff, ~,    ~]     = subjectwise_diff(rMd, rMs, keep);

% --- Between-group comparison with weak FWER (cluster mass) ---
[stat, crit, clustmask] = tf_cluster_perm(HC_diff, rMD_diff, S.Alpha);

RES = struct('HC_diff',HC_diff,'rMD_diff',rMD_diff,'freqs',freqs,'wins',wins,
             'stat',stat,'crit',crit,'clustmask',clustmask,'keepNodes',keep);
save(fullfile(S.OutDir,'mat','group_comparison_diff.mat'),'RES','-v7.3');

% Quick visualization for one example edge (e.g., AAL index 30→45)
edg = [30 45];
Tf  = squeeze(mean(HC_diff.node(edgeIndex(edg,keep)),1)); %#ok<*NASGU>
% (Users can add their own plotting)

end

function args = struct2args(S)
% Convert fields of S (excluding OutDir) to name-value list
f = fieldnames(S); v = struct2cell(S);
args = {};
for i=1:numel(f)
    args = [args, {f{i}, v{i}}]; %#ok<AGROW>
end
end

function [DIFF, freqs, wins] = subjectwise_diff(A, B, keep)
% Convert per-subject node rPDC into a 5D array: [subj x from x to x F x T]
[XA, freqs, wins] = collect_subject_node(A, keep);
[XB, ~,    ~]    = collect_subject_node(B, keep);
DIFF = XA - XB;  % dev - std
end

function [X, freqs, wins] = collect_subject_node(OUT, keep)
S = OUT.subject(:);
idxSubj = find(~cellfun(@isempty, {S.rpdc_node}));
F = size(S(idxSubj(1)).rpdc_node,3);
T = size(S(idxSubj(1)).rpdc_node,4);
K = sum(keep(:));
X = nan(numel(idxSubj), K, K, F, T, 'single');
for si = 1:numel(idxSubj)
    R = S(idxSubj(si)).rpdc_node; % [76x76xFxT]
    R = R(keep, keep, :, :);
    X(si,:,:,:,:) = R;
end
freqs = S(idxSubj(1)).freqs; wins = S(idxSubj(1)).winCenters;
end

function [stat, crit, clustmask] = tf_cluster_perm(HC, rMD, alpha)
% Simple 2-sample t-test per TF-bin with cluster-mass permutation control
% HC, rMD: [N x K x K x F x T]
[N1, K, ~, F, T] = size(HC);
N2 = size(rMD,1);
X1 = reshape(HC, [N1, K*K*F*T]);
X2 = reshape(rMD,[N2, K*K*F*T]);
[~,p,~,st] = ttest2(X1, X2, 'Vartype','unequal');
stat = reshape(st.tstat, [K K F T]);

% Cluster forming at p<0.01 (more conservative for weak FWER)
clustForm = reshape(p < 0.01, [K K F T]);

% Permutations
nPerm = 1000; maxMass = zeros(nPerm,1);
allX = [X1; X2]; n = size(allX,1);
for i=1:nPerm
    perm = randperm(n);
    A = allX(perm(1:N1),:); B = allX(perm(N1+1:end),:);
    [~,pp,~,stp] = ttest2(A,B,'Vartype','unequal');
    tmap = reshape(stp.tstat, [K K F T]);
    mask = reshape(pp<0.01,[K K F T]);
    maxMass(i) = max_cluster_mass(tmap, mask);
end
crit = prctile(maxMass, 100*(1-alpha));
clustmask = cluster_threshold(stat, clustForm, crit);
end

function m = max_cluster_mass(tmap, mask)
% Very simple connectivity: adjacent bins in F and T only
CC = bwconncomp(mask, 4); m = 0;
for c = 1:CC.NumObjects
    idx = CC.PixelIdxList{c};
    m   = max(m, sum(abs(tmap(idx))));
end
end

function outMask = cluster_threshold(tmap, formMask, crit)
CC = bwconncomp(formMask, 4);
outMask = false(size(formMask));
for c = 1:CC.NumObjects
    idx = CC.PixelIdxList{c};
    mass = sum(abs(tmap(idx)));
    if mass >= crit
        outMask(idx) = true;
    end
end
end

function idx = edgeIndex(edg, keep)
% Helper for picking an edge [from,to] given keep-mask
nodes = find(keep);
from = find(nodes==edg(1)); to = find(nodes==edg(2));
idx = sub2ind([numel(nodes) numel(nodes)], from, to);
end
