%% =====================================================================
%  FIGURE 2f, 2g, 2h, 2i   -   multisensory modulation, M vs MM
%
%  <Area>_<State>_UniSelective_MMI.svg   Fig 2f (PPC), Fig 2h (V1)
%  <Area>_<State>_Multi_MMI.svg          Fig 2g (PPC), Fig 2i (V1)
%
%  RUN ORDER. Run these two first, with the same TargetArea:
%    Fig_2fghi_S2_ExcImgExpert_MultisensoryPair.m  -> "<Area> Expert Result.mat"
%    Fig_2fghi_ExcImgNaive_MultisensoryPair.m      -> "<Area> Naive Passive Result.mat"
%  A state whose file is missing is skipped.
%
%  P-VALUES. The code prints uncorrected p-values and chooses the test by
%  normality.
%% =====================================================================

%% =====================================================================
%  ExcImg_MMI_Combined  --  Multisensory modulation (MMI) summary
%  ---------------------------------------------------------------------
%  WHAT IT DOES
%    For one area, loads the Naive and Expert result structs and computes
%    noise-normalised MMI = (multi - uni) / (uni + noise) * 100 for
%    three cell categories x up to three behavioural states
%    (Naive Passive, Expert Passive, Expert Task). States whose file is
%    missing are skipped.
%
%  REQUIRED FILES (in the current folder)
%    <Area> Naive Passive Result.mat  -> <Area>NaiveVars   (from ExcImg_Naive)
%    <Area> Expert Result.mat         -> <Area>ExpertVars  (from ExcImg_Expert)
%    From each, the script uses: H [>=8 x cells], Amp [>=8 x cells],
%    IndAmp {>=8 x cells} (per-trial amplitudes), Noise [1 x cells].
%    Rows 1-8 must mean: 1 V_GO 2 V_NG 3 A_GO 4 A_NG 5 AV_GO 6 AV_NG
%    7 MM AgoVng 8 MM VgoAng. For the Task state, rows 7/8 are the pooled
%    mismatch conditions; the mapping is checked against the TaskTarget
%    saved in the Expert struct.
%
%  CELL CATEGORIES (per cue group V_GO / V_NG / A_GO / A_NG)
%    UniSelective : sig-inc to exactly ONE uni cue (rows 1-4)
%    Multi        : sig-inc to BOTH uni cues of a V/A pair; ref = max(uni)
%    MultiOnly    : sig-inc to the AV cue but to NO uni cue; ref = mean(uni)
%    Multi / MultiOnly cells are additionally typed enhanced (+1) /
%    suppressed (-1) / none (0) by one-sided ranksum on per-trial
%    amplitudes (p < PThreshMulti). Stored in State.*_Type / *_Type_Inc/Dec.
%
%  STATS ON FIGURES
%    vs 0     : ttest if normal else signrank
%    M vs MM  : paired (UniSelective) or unpaired (Multi / MultiOnly)
%    Normality: Shapiro-Wilk (swtest), only used when n >= 7, else
%    nonparametric. Stars: * .05 ** .01 *** .001 **** .0001, n.s.
%    P-values and test names are printed to the console.
%
%  OUTPUT (current folder, one set per state)
%    <Area>_<State>_UniSelective_MMI.svg   4 cue groups, M / MM dots
%    <Area>_<State>_Multi_MMI.svg          M vs MM, Multi cells
%    <Area>_<State>_MultiOnly_MMI.svg      M vs MM, MultiOnly cells
%    Results also kept in the State struct array in the workspace.
% =====================================================================

clear variables; close all; clc;


%% --------------------------- USER SETTINGS ---------------------------
TargetArea = 1;                   % 1 = PPC, 2 = V2AM, 3 = V1
AreaName   = {'PPC','V2AM','V1'};

% Example data: the result folders written by the expert and naive codes.
% Figures go to "Result/Result <Area>".
CodeDir = fileparts(mfilename("fullpath"));
ResultDir  = fullfile(CodeDir, "Result");
NaiveDir   = fullfile(ResultDir, "01 Naive",  "Result " + AreaName{TargetArea}, "Passive Result");
ExpertDir  = fullfile(ResultDir, "02 Expert", "Result " + AreaName{TargetArea});
if ~isfolder(fullfile(ResultDir, "Result " + AreaName{TargetArea})), mkdir(fullfile(ResultDir, "Result " + AreaName{TargetArea})); end
cd(fullfile(ResultDir, "Result " + AreaName{TargetArea}));


%% --------------------------- SHARED SETTINGS -------------------------
% Stim colour palette (rows = 8-row stimulus layout)
StimColor = [255   0   0; ...   % V_GO
             243 152   0; ...   % V_NG
               0   0 255; ...   % A_GO
               0 152 243; ...   % A_NG
             255   0 255; ...   % AV_GO
             128   0 128; ...   % AV_NG
             128 128 128; ...   % MM AgoVng
               0   0   0] ./ 255; % MM VgoAng

% StimTarget(i,:) = [uni-row, matched-AV-row, mismatched-AV-row]
StimTarget = [1 5 8; ...   % V_GO  cells -> AV_GO matched, MM VgoAng
              2 6 7; ...   % V_NG  cells -> AV_NG matched, MM AgoVng
              3 5 7; ...   % A_GO  cells -> AV_GO matched, MM AgoVng
              4 6 8];      % A_NG  cells -> AV_NG matched, MM VgoAng

Dir       = 1;       % look at significant increases only
CueLabels = {'V_{G}','V_{NG}','A_{G}','A_{NG}'};

% Analysis 2 pairs: [uni_1_row, uni_2_row, multi_row]
PairM  = [1 3 5; ...
          2 4 6];
PairMM = [1 4 8; ...
          2 3 7];

PThreshMulti = 0.05;     % per-cell ranksum threshold for Multi/MultiOnly typing

% Y-axis limits (per state for UniSelective)
YLimUniSelective       = struct('Naive', [-30 0], ...
                                'ExpertPassive', [-50 0], ...
                                'ExpertTask',    [-50 0]);
YLimMulti     = [-5 30];
YLimMultiOnly = [0 60];


%% ===================== LOAD STATE DATA ===============================
% Pull H / Amp / IndAmp / Noise from each result file into State(i).
% Missing files are skipped with a notice.

AreaPrefix = AreaName{TargetArea};
State      = struct('Name',{}, 'Label',{}, 'H',{}, 'Amp',{}, ...
                    'IndAmp',{}, 'Noise',{}, 'YLimUS',{});  % zero-length init

% Task rows 1..8 as (x,y) into MergedTaskIndAmp{x,y}. Must equal
% TaskTarget(1:8,:) in ExcImg_Expert; verified against the saved struct.
TaskTarget = [1 1; 1 3; 2 1; 2 3; 3 1; 3 3; 5 1; 5 3];


% --- NAIVE PASSIVE ----------------------------------------------------
NaiveFile     = char(fullfile(NaiveDir, [AreaPrefix ' Naive Passive Result.mat']));
NaiveVarsName = [AreaPrefix 'NaiveVars'];

if exist(NaiveFile, 'file')
    S = load(NaiveFile, NaiveVarsName);
    V = S.(NaiveVarsName);

    NewState        = struct();
    NewState.Name   = 'NaivePassive';
    NewState.Label  = 'Naive';
    NewState.H      = V.MergedH;
    NewState.Amp    = V.MergedAmp;
    NewState.IndAmp = V.MergedIndAmp;
    NewState.Noise  = V.NoiseLevel;
    NewState.YLimUS = YLimUniSelective.Naive;

    State(end+1)    = NewState;
    fprintf('Loaded NaivePassive  : %s\n', NaiveFile);
else
    fprintf('Skipped NaivePassive : %s not found.\n', NaiveFile);
end


% --- EXPERT PASSIVE & EXPERT TASK -------------------------------------
% Preferred source is the merged '<Area> Expert Result.mat'; standalone
% per-state files are accepted as a fallback.
ExpertFile   = char(fullfile(ExpertDir, [AreaPrefix ' Expert Result.mat']));
PassiveFile  = [AreaPrefix ' Expert Passive Result.mat'];
TaskFile     = [AreaPrefix ' Expert Task Result.mat'];
ExpertLoaded = false;

if exist(ExpertFile, 'file')
    ExpertVarsName = [AreaPrefix 'ExpertVars'];
    S = load(ExpertFile, ExpertVarsName);
    VExpert        = S.(ExpertVarsName);
    ExpertLoaded   = true;

    % Row-order check: the Expert script saves its TaskTarget; make sure
    % the local re-stacking map matches it before using rows 1..8.
    if isfield(VExpert, 'TaskTarget')
        if ~isequal(VExpert.TaskTarget(1:size(TaskTarget,1), :), TaskTarget)
            error(['TaskTarget in %s differs from the mapping in this script. ' ...
                   'Update TaskTarget here to match ExcImg_Expert.'], ExpertFile);
        end
    else
        warning('%s has no TaskTarget field; row order cannot be verified.', ExpertFile);
    end
end


% --- EXPERT PASSIVE ---------------------------------------------------
if ExpertLoaded
    NewState        = struct();
    NewState.Name   = 'ExpertPassive';
    NewState.Label  = 'Expert (Passive)';
    NewState.H      = VExpert.Passive.HData;
    NewState.Amp    = VExpert.Passive.CorrectAmpData;        % [8 x ncells]
    NewState.IndAmp = VExpert.MergedPassiveIndAmp;           % {8 x ncells}
    NewState.Noise  = VExpert.Passive.NoiseLevel;
    NewState.YLimUS = YLimUniSelective.ExpertPassive;

    State(end+1)    = NewState;
    fprintf('Loaded ExpertPassive : %s (from merged Expert Result)\n', ExpertFile);

elseif exist(PassiveFile, 'file')
    PassiveVarsName = [AreaPrefix 'PassiveVars'];
    S = load(PassiveFile, PassiveVarsName);
    V = S.(PassiveVarsName);

    NewState        = struct();
    NewState.Name   = 'ExpertPassive';
    NewState.Label  = 'Expert (Passive)';
    NewState.H      = V.MergedPassiveH;
    NewState.Amp    = V.MergedPassiveAmp;
    NewState.IndAmp = V.MergedPassiveIndAmp;
    NewState.Noise  = V.NoiseLevel;
    NewState.YLimUS = YLimUniSelective.ExpertPassive;

    State(end+1)    = NewState;
    fprintf('Loaded ExpertPassive : %s (standalone passive file)\n', PassiveFile);
else
    fprintf('Skipped ExpertPassive: neither %s nor %s found.\n', ...
            ExpertFile, PassiveFile);
end


% --- EXPERT TASK ------------------------------------------------------
% MergedTaskIndAmp is 5x4; re-stack rows 1..8 via TaskTarget.
if ExpertLoaded
    NewState        = struct();
    NewState.Name   = 'ExpertTask';
    NewState.Label  = 'Expert (Task)';
    NewState.H      = VExpert.Task.HData(1:8, :);
    NewState.Amp    = VExpert.Task.CorrectAmpData(1:8, :);
    NewState.Noise  = VExpert.Task.NoiseLevel;
    NewState.IndAmp = cell(size(TaskTarget,1), size(NewState.Amp, 2));
    for iRow = 1:size(TaskTarget,1)
        x = TaskTarget(iRow,1); y = TaskTarget(iRow,2);
        NewState.IndAmp(iRow,:) = VExpert.MergedTaskIndAmp{x,y};
    end
    NewState.YLimUS = YLimUniSelective.ExpertTask;

    State(end+1)    = NewState;
    fprintf('Loaded ExpertTask    : %s (from merged Expert Result)\n', ExpertFile);

elseif exist(TaskFile, 'file')
    TaskVarsName = [AreaPrefix 'TaskVars'];
    S = load(TaskFile, TaskVarsName);
    V = S.(TaskVarsName);

    NewState        = struct();
    NewState.Name   = 'ExpertTask';
    NewState.Label  = 'Expert (Task)';
    NewState.H      = V.HData(1:8, :);
    NewState.Amp    = V.CorrectAmpData(1:8, :);
    NewState.Noise  = V.NoiseLevel;
    NewState.IndAmp = cell(size(TaskTarget,1), size(NewState.Amp, 2));
    for iRow = 1:size(TaskTarget,1)
        x = TaskTarget(iRow,1); y = TaskTarget(iRow,2);
        NewState.IndAmp(iRow,:) = V.MergedTaskIndAmp{x,y};
    end
    NewState.YLimUS = YLimUniSelective.ExpertTask;

    State(end+1)    = NewState;
    fprintf('Loaded ExpertTask    : %s (standalone task file)\n', TaskFile);
else
    fprintf('Skipped ExpertTask   : neither %s nor %s found.\n', ...
            ExpertFile, TaskFile);
end


% --- FINALIZE ---------------------------------------------------------
NState = numel(State);
if NState == 0
    error(['No result files found for %s. Expected one or more of:\n' ...
           '  %s\n  %s (or %s)\n  %s (or %s)'], ...
          AreaPrefix, NaiveFile, ExpertFile, PassiveFile, ExpertFile, TaskFile);
end
fprintf('Total states loaded: %d (%s)\n', NState, ...
        strjoin({State.Name}, ', '));

clearvars S V VExpert NewState ExpertVarsName NaiveVarsName ...
          PassiveVarsName TaskVarsName ExpertLoaded


%% ===================== ANALYSIS 1 -- UNI-SELECTIVE MMI ===============
% Per state and cue group: cells sig-inc to ONLY that uni cue ->
% MMI for matched (M) and mismatched (MM) AV. One figure per state.

for iState = 1:NState
    H     = State(iState).H;
    Amp   = State(iState).Amp;
    Noise = State(iState).Noise;

    MMIUni = cell(size(StimTarget,1), 1);
    for iCue = 1:size(StimTarget,1)
        % Single-modality-only: sig-inc to this cue, not to any other uni
        RestIdx = setxor(1:4, iCue);
        Idx     = find( H(iCue,:)         == Dir & ...
                       ~sum(H(RestIdx,:)  == Dir, 1) );

        UniAmp     = Amp(StimTarget(iCue,1), Idx);
        MultiAmpM  = Amp(StimTarget(iCue,2), Idx);
        MultiAmpMM = Amp(StimTarget(iCue,3), Idx);
        NoiseSel   = Noise(Idx);

        MMIUni{iCue}      = nan(2, numel(Idx));
        % Noise-normalised MMI = (multi - uni) / (uni + noise) * 100
        MMIUni{iCue}(1,:) = (MultiAmpM  - UniAmp) ./ (UniAmp + NoiseSel) .* 100;
        MMIUni{iCue}(2,:) = (MultiAmpMM - UniAmp) ./ (UniAmp + NoiseSel) .* 100;
    end

    State(iState).MMIUni = MMIUni;

    PlotUniSelectiveMMI(MMIUni, StimTarget, StimColor, CueLabels, ...
                        State(iState).YLimUS, ...
                        [AreaPrefix '_' State(iState).Name '_UniSelective_MMI.svg']);
end


%% ===================== ANALYSIS 2 -- MULTI / MULTIONLY MMI ===========
% Per state and pair (M: rows 5/6, MM: rows 8/7):
%   Multi     = sig-inc to both uni cues of the pair (ref = max uni)
%   MultiOnly = sig-inc to the AV cue, no uni response (ref = mean uni)
% Returns MMI per cell plus ranksum type (+1 / 0 / -1).

for iState = 1:NState
    H      = State(iState).H;
    Amp    = State(iState).Amp;
    IndAmp = State(iState).IndAmp;
    Noise  = State(iState).Noise;

    % ----- Multi (responsive to both unis + the multi cue) -----------
    % Modulation reference = max(uni_1, uni_2)
    for iPair = 1:size(PairM,1)
        x = PairM(iPair,1); y = PairM(iPair,2); m = PairM(iPair,3);
        [Mod, Typ, IdxKept] = ComputeMultiModulation(H, Amp, IndAmp, Noise, ...
            x, y, m, Dir, PThreshMulti, 'BothUni', 'PreferMax');
        State(iState).M_Mod{iPair}      = Mod;
        State(iState).M_Type{iPair}     = Typ;
        State(iState).M_Type_Inc{iPair} = IdxKept(Typ ==  1);
        State(iState).M_Type_Dec{iPair} = IdxKept(Typ == -1);
    end
    for iPair = 1:size(PairMM,1)
        x = PairMM(iPair,1); y = PairMM(iPair,2); m = PairMM(iPair,3);
        [Mod, Typ, IdxKept] = ComputeMultiModulation(H, Amp, IndAmp, Noise, ...
            x, y, m, Dir, PThreshMulti, 'BothUni', 'PreferMax');
        State(iState).MM_Mod{iPair}      = Mod;
        State(iState).MM_Type{iPair}     = Typ;
        State(iState).MM_Type_Inc{iPair} = IdxKept(Typ ==  1);
        State(iState).MM_Type_Dec{iPair} = IdxKept(Typ == -1);
    end

    % ----- MultiOnly (sig-inc to multi, not to any uni) --------------
    % Modulation reference = mean(uni_1, uni_2)
    for iPair = 1:size(PairM,1)
        x = PairM(iPair,1); y = PairM(iPair,2); m = PairM(iPair,3);
        [Mod, Typ, IdxKept] = ComputeMultiModulation(H, Amp, IndAmp, Noise, ...
            x, y, m, Dir, PThreshMulti, 'MultiOnly', 'PreferMean');
        State(iState).MOnly_Mod{iPair}      = Mod;
        State(iState).MOnly_Type{iPair}     = Typ;
        State(iState).MOnly_Type_Inc{iPair} = IdxKept(Typ ==  1);
        State(iState).MOnly_Type_Dec{iPair} = IdxKept(Typ == -1);
    end
    for iPair = 1:size(PairMM,1)
        x = PairMM(iPair,1); y = PairMM(iPair,2); m = PairMM(iPair,3);
        [Mod, Typ, IdxKept] = ComputeMultiModulation(H, Amp, IndAmp, Noise, ...
            x, y, m, Dir, PThreshMulti, 'MultiOnly', 'PreferMean');
        State(iState).MMOnly_Mod{iPair}      = Mod;
        State(iState).MMOnly_Type{iPair}     = Typ;
        State(iState).MMOnly_Type_Inc{iPair} = IdxKept(Typ ==  1);
        State(iState).MMOnly_Type_Dec{iPair} = IdxKept(Typ == -1);
    end
end


%% ===================== PLOT 2 -- MULTI VS MULTIONLY ==================
% Pool both pairs, then M vs MM dot plot: one figure for Multi, one for
% MultiOnly, per state.

for iState = 1:NState
    % Pool both pairs together for plotting (matches original script)
    MultiM      = [State(iState).M_Mod{1}   State(iState).M_Mod{2}];
    MultiMM     = [State(iState).MM_Mod{1}  State(iState).MM_Mod{2}];
    MultiOnlyM  = [State(iState).MOnly_Mod{1}  State(iState).MOnly_Mod{2}];
    MultiOnlyMM = [State(iState).MMOnly_Mod{1} State(iState).MMOnly_Mod{2}];

    State(iState).PoolMultiM      = MultiM;
    State(iState).PoolMultiMM     = MultiMM;
    State(iState).PoolMultiOnlyM  = MultiOnlyM;
    State(iState).PoolMultiOnlyMM = MultiOnlyMM;

    PlotMultiCell(MultiM,     MultiMM,     YLimMulti, ...
                 State(iState).Label, ...
                 [AreaPrefix '_' State(iState).Name '_Multi_MMI.svg']);

    PlotMultiCell(MultiOnlyM, MultiOnlyMM, YLimMultiOnly, ...
                 State(iState).Label, ...
                 [AreaPrefix '_' State(iState).Name '_MultiOnly_MMI.svg']);
end


%% ===================== HELPER FUNCTIONS ==============================
function PlotUniSelectiveMMI(MMIUni, StimTarget, StimColor, CueLabels, YLim, OutFile)
% Plot mean +/- SEM MMI per cue group (matched dot + mismatched dot).
%
% Statistical tests reported on the figure (per cue group):
%   - M  vs 0       : one-sample, ttest if normal else signrank
%   - MM vs 0       : one-sample, ttest if normal else signrank
%   - M vs MM       : paired, ttest if differences are normal else signrank
% Normality is decided per dataset by Shapiro-Wilk (swtest) at p=0.05
% (requires n >= 7; otherwise nonparametric is used).
% Significance markers: * p<0.05, ** p<0.01, *** p<0.001, **** p<0.0001.
% Full p-values and the specific test used are echoed to the console.

    CapSize = 3;
    NCue    = size(StimTarget, 1);

    Fig = figure('Position', [50 50 87 102]); hold on;
    PlotXTicks = nan(1, NCue);

    fprintf('\n--- %s ---\n', OutFile);

    for iCue = 1:NCue
        Vals  = MMIUni{iCue};           % [2 x ncells]:  row1 = M, row2 = MM
        NCell = size(Vals, 2);

        Avg   = mean(Vals, 2, 'omitnan');
        Sem   = nanstd(Vals, 0, 2) ./ sqrt(NCell);
        XPair = [iCue, iCue + 0.4];

        % --- Plot dots & error bars -----------------------------------
        for iCol = 1:2
            CurrColor = StimColor(StimTarget(iCue, iCol+1), :);
            scatter(XPair(iCol), Avg(iCol), 10, ...
                    'MarkerFaceColor', CurrColor, 'MarkerEdgeColor', 'none');
            errorbar(XPair(iCol), Avg(iCol), Sem(iCol), Sem(iCol), ...
                     'LineWidth', 1, 'CapSize', CapSize, 'Color', CurrColor);
        end
        PlotXTicks(iCue) = nanmean(XPair);

        % --- Stats (parametric or nonparametric per normality) --------
        if NCell >= 1
            [PM,    TM]    = StatOneSample(Vals(1,:));
            [PMM,   TMM]   = StatOneSample(Vals(2,:));
            [PPair, TPair] = StatPaired(Vals(1,:), Vals(2,:));
        else
            PM = NaN; PMM = NaN; PPair = NaN;
            TM = 'n/a'; TMM = 'n/a'; TPair = 'n/a';
        end

        fprintf(['  %s (n=%d):  M vs 0  p=%.3g (%s) | ' ...
                 'MM vs 0 p=%.3g (%s) | M vs MM p=%.3g (%s)\n'], ...
                CueLabels{iCue}, NCell, PM, TM, PMM, TMM, PPair, TPair);

        % --- Significance markers above each cluster ------------------
        YAnchor = YLim(2) - (YLim(2) - YLim(1)) * 0.04;
        YGap    = (YLim(2) - YLim(1)) * 0.07;

        text(XPair(1),    YAnchor,        SigStars(PM),    'HorizontalAlignment','center', ...
             'FontName','Arial','FontSize',6);
        text(XPair(2),    YAnchor,        SigStars(PMM),   'HorizontalAlignment','center', ...
             'FontName','Arial','FontSize',6);
        text(mean(XPair), YAnchor - YGap, SigStars(PPair), 'HorizontalAlignment','center', ...
             'FontName','Arial','FontSize',6);
    end

    xlim([0.6 4.8]);
    ylim(YLim);
    line([-100 100], [0 0], 'LineWidth', 0.5, ...
         'Color', [192 192 192]./255, 'LineStyle', '--');

    xticks(PlotXTicks);
    xticklabels(CueLabels);
    set(gca, 'TickDir','out', 'FontName','Arial', 'FontSize', 6);
    ylabel('Multisensory modulation (%)', 'FontName','Arial', 'FontSize', 6);

    saveas(Fig, OutFile);
end


function PlotMultiCell(DataM, DataMM, YLim, XLabelStr, OutFile)
% Two-dot plot: M (matched) vs MM (mismatched) means +/- SEM with a
% dashed zero line.
%
% Statistical tests reported on the figure:
%   - M  vs 0       : one-sample, ttest if normal else signrank
%   - MM vs 0       : one-sample, ttest if normal else signrank
%   - M vs MM       : unpaired (different cell sets); ttest2 only if BOTH
%                     groups are normal, otherwise ranksum
% Normality is decided per dataset by Shapiro-Wilk (swtest) at p=0.05
% (requires n >= 7; otherwise nonparametric is used).
% Significance markers: * p<0.05, ** p<0.01, *** p<0.001, **** p<0.0001.
% Full p-values and the specific test used are echoed to the console.

    DataM  = DataM(~isnan(DataM));
    DataMM = DataMM(~isnan(DataMM));

    [PMvs0,  TMvs0]  = StatOneSample(DataM);
    [PMMvs0, TMMvs0] = StatOneSample(DataMM);
    [PMvMM,  TMvMM]  = StatUnpaired(DataM, DataMM);

    fprintf('\n--- %s ---\n', OutFile);
    fprintf('  M  (n=%d): vs 0  p=%.3g (%s)\n', numel(DataM),  PMvs0,  TMvs0);
    fprintf('  MM (n=%d): vs 0  p=%.3g (%s)\n', numel(DataMM), PMMvs0, TMMvs0);
    fprintf('  M vs MM        p=%.3g (%s)\n',                  PMvMM,  TMvMM);

    Avg1 = mean(DataM);
    Sem1 = nanstd(DataM)  ./ sqrt(numel(DataM));
    Avg2 = mean(DataMM);
    Sem2 = nanstd(DataMM) ./ sqrt(numel(DataMM));

    XTick = [0 1];

    Fig = figure('Position', [50 50 40 80]); hold on;
    scatter(XTick(1), Avg1, 10, ...
        'MarkerFaceColor', [192   0 192]./255, 'MarkerEdgeColor', 'none');
    errorbar(XTick(1), Avg1, Sem1, Sem1,  ...
             'Color', [192   0 192]./255, 'MarkerEdgeColor', 'none', ...
             'LineWidth', 1, 'CapSize', 3);
    scatter(XTick(2), Avg2, 10, ...
        'MarkerFaceColor', [64 64 64]./255, 'MarkerEdgeColor', 'none');
    errorbar(XTick(2), Avg2, Sem2, Sem2, ...
             'Color', [64 64 64]./255, 'MarkerEdgeColor', 'none', ...
             'LineWidth', 1, 'CapSize', 3);

    line([XTick(1)-0.8 XTick(2)+0.8], [0 0], ...
         'Color', [192 192 192]./255, 'LineWidth', 0.5,'LineStyle','--');

    % --- Significance markers ----------------------------------------
    % vs-0 stars sit just above each dot's error bar tip;
    % M vs MM star sits across both dots near the top of the axes.
    YAbove0 = (YLim(2) - YLim(1)) * 0.06;
%     text(XTick(1), Avg1 + Sem1 + YAbove0, SigStars(PMvs0),  ...
%          'HorizontalAlignment','center', 'FontName','Arial','FontSize',6);
%     text(XTick(2), Avg2 + Sem2 + YAbove0, SigStars(PMMvs0), ...
%          'HorizontalAlignment','center', 'FontName','Arial','FontSize',6);

    YPair = YLim(2) - (YLim(2) - YLim(1)) * 0.05;
    line([XTick(1) XTick(2)], [YPair YPair], 'Color','k', 'LineWidth', 0.5);
    text(mean(XTick), YPair + (YLim(2)-YLim(1))*0.015, SigStars(PMvMM), ...
         'HorizontalAlignment','center', 'FontName','Arial','FontSize',6);

    xlim([XTick(1)-0.8 XTick(2)+0.8]);
    ylim(YLim);
    xticks(XTick);
    xticklabels({'M','MM'});
    set(gca, 'TickDir','out', 'FontName','Arial', 'FontSize', 6);
    ylabel({' ','Multisensory modulation (%)'}, 'FontName','Arial', 'FontSize', 6);
    xlabel(XLabelStr, 'FontName','Arial', 'FontSize', 6);

    saveas(Fig, OutFile);
end


function S = SigStars(P)
% Convert a p-value to a compact significance marker string.
%   p < 0.0001 -> '****'
%   p < 0.001  -> '***'
%   p < 0.01   -> '**'
%   p < 0.05   -> '*'
%   otherwise  -> 'n.s.'
%   NaN        -> ''     (skipped; e.g. when n is 0)
    if isnan(P)
        S = '';
    elseif P < 0.0001
        S = '****';
    elseif P < 0.001
        S = '***';
    elseif P < 0.01
        S = '**';
    elseif P < 0.05
        S = '*';
    else
        S = 'n.s.';
    end
end


function [P, TestName] = StatOneSample(Data)
% One-sample test against zero. Chooses ttest vs signrank based on
% Shapiro-Wilk normality (swtest). Falls back to signrank if n is too
% small for swtest or if swtest fails for any reason.
    Data = Data(:);
    Data = Data(~isnan(Data));

    if isempty(Data) || numel(Data) < 2
        P = NaN; TestName = 'n/a';
        return;
    end

    IsNormal = false;
    if numel(Data) >= 7    % swtest is unreliable below n~7
        try
            IsNormal = (swtest(Data) == 0);
        catch
            IsNormal = false;
        end
    end

    if IsNormal
        try, [~, P] = ttest(Data);   TestName = 'ttest';
        catch, P = NaN;              TestName = 'ttest_fail';
        end
    else
        try, P = signrank(Data);     TestName = 'signrank';
        catch, P = NaN;              TestName = 'signrank_fail';
        end
    end
end


function [P, TestName] = StatPaired(A, B)
% Paired test between matched-length samples A and B. Uses paired ttest
% if differences are normal, otherwise paired signrank.
    A = A(:); B = B(:);
    if numel(A) ~= numel(B)
        error('StatPaired: A and B must have the same length.');
    end
    KeepIdx = ~isnan(A) & ~isnan(B);
    A = A(KeepIdx); B = B(KeepIdx);

    if isempty(A) || numel(A) < 2
        P = NaN; TestName = 'n/a';
        return;
    end

    Diff = A - B;
    IsNormal = false;
    if numel(Diff) >= 7
        try
            IsNormal = (swtest(Diff) == 0);
        catch
            IsNormal = false;
        end
    end

    if IsNormal
        try, [~, P] = ttest(A, B);   TestName = 'ttest_paired';
        catch, P = NaN;              TestName = 'ttest_paired_fail';
        end
    else
        try, P = signrank(A, B);     TestName = 'signrank_paired';
        catch, P = NaN;              TestName = 'signrank_paired_fail';
        end
    end
end


function [P, TestName] = StatUnpaired(A, B)
% Two-sample test between independent groups A and B. Uses ttest2 only
% if BOTH groups are normal, otherwise ranksum.
    A = A(:); B = B(:);
    A = A(~isnan(A));
    B = B(~isnan(B));

    if isempty(A) || isempty(B)
        P = NaN; TestName = 'n/a';
        return;
    end

    ANormal = false; BNormal = false;
    if numel(A) >= 7
        try, ANormal = (swtest(A) == 0); catch, ANormal = false; end
    end
    if numel(B) >= 7
        try, BNormal = (swtest(B) == 0); catch, BNormal = false; end
    end

    if ANormal && BNormal
        try, [~, P] = ttest2(A, B);  TestName = 'ttest2';
        catch, P = NaN;              TestName = 'ttest2_fail';
        end
    else
        try, P = ranksum(A, B);      TestName = 'ranksum';
        catch, P = NaN;              TestName = 'ranksum_fail';
        end
    end
end


function [Mod, Typ, IdxKept] = ComputeMultiModulation(H, Amp, IndAmp, Noise, ...
                                    x, y, m, Dir, PThresh, SelectMode, RefMode)
% ComputeMultiModulation
%   Selects cells, computes noise-normalized MMI, and runs per-cell
%   ranksum sub-classification (enhanced / suppressed / none).
%
%   SelectMode :
%     'BothUni'   - sig-inc to BOTH unisensory rows x and y
%                   (i.e., "Multi" cells responsive to both uni cues)
%     'MultiOnly' - sig-inc to the multi row m, NOT sig-inc to ANY
%                   of the 4 unisensory rows (rows 1..4)
%
%   RefMode    :
%     'PreferMax'  - modulation reference = max(uni_x, uni_y) per cell
%     'PreferMean' - modulation reference = mean(uni_x, uni_y) per cell
%
%   For ranksum sub-classification:
%     - 'BothUni' uses the preferred (larger-amp) uni's per-trial vector
%     - 'MultiOnly' uses the pooled [IndAmp{x}; IndAmp{y}] vector
%       (i.e., compares to all uni trials regardless of which uni)

    switch SelectMode
        case 'BothUni'
            IdxKept = find(H(x,:) == Dir & H(y,:) == Dir);
        case 'MultiOnly'
            IdxKept = find(H(m,:) == Dir & ...
                           H(1,:) ~= Dir & H(2,:) ~= Dir & ...
                           H(3,:) ~= Dir & H(4,:) ~= Dir);
        otherwise
            error('Unknown SelectMode: %s', SelectMode);
    end

    if isempty(IdxKept)
        Mod = []; Typ = [];
        return;
    end

    UniXY     = Amp([x y], IdxKept);
    NoiseSel  = Noise(IdxKept);

    switch RefMode
        case 'PreferMax'
            UniRef = max(UniXY, [], 1);
        case 'PreferMean'
            UniRef = mean(UniXY, 1);
        otherwise
            error('Unknown RefMode: %s', RefMode);
    end

    % Noise-normalized modulation = (multi - ref) / (ref + noise) * 100
    Mod = (Amp(m, IdxKept) - UniRef) ./ (UniRef + NoiseSel) .* 100;

    % Per-cell ranksum sub-classification:
    %   tail='left'  : multi > uni-ref  -> +1 (enhanced)
    %   tail='right' : multi < uni-ref  -> -1 (suppressed)
    [~, IPref] = max(UniXY, [], 1);   % 1 if x stronger, 2 if y stronger
    Typ = zeros(1, numel(IdxKept));

    for iCell = 1:numel(IdxKept)
        switch SelectMode
            case 'BothUni'
                if IPref(iCell) == 1
                    UniSamples = IndAmp{x, IdxKept(iCell)};
                else
                    UniSamples = IndAmp{y, IdxKept(iCell)};
                end
            case 'MultiOnly'
                UniSamples = [IndAmp{x, IdxKept(iCell)}; ...
                              IndAmp{y, IdxKept(iCell)}];
        end
        MultiSamples = IndAmp{m, IdxKept(iCell)};

        if isempty(UniSamples) || isempty(MultiSamples)
            continue;
        end

        if ranksum(UniSamples, MultiSamples, 'tail', 'left') < PThresh
            Typ(iCell) = 1;
        elseif ranksum(UniSamples, MultiSamples, 'tail', 'right') < PThresh
            Typ(iCell) = -1;
        end
    end
end
