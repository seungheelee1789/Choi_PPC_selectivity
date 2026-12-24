%% =====================================================================
%  FIGURE 2f, 2g, 2h, 2i  |  FIGURE S2
%
%  Expert imaging pipeline: collects suite2p-extracted activity across
%  sessions for one brain area, classifies cells by which unisensory
%  cues drive them, and compares each cell type's response to its own
%  unisensory cue against the matched and mismatched multisensory ones.
%
%  WHICH OUTPUT GOES WHERE
%    Task Result/01 Task Multisensory pair comparison/
%      "1 Vgo-AVgo-... Multisensory.svg"   scatter + bar, V_GO cells
%      "2 Vng-AVng-... Multisensory.svg"   scatter + bar, V_NG cells
%      "3 Ago-AVgo-... Multisensory.svg"   scatter + bar, A_GO cells
%      "4 Ang-AVng-... Multisensory.svg"   scatter + bar, A_NG cells
%      "Vgo_Inc.svg" ... "Ang_Inc.svg"     the matching PSTHs
%    Passive Result/01 Passive Multisensory pair comparison/
%      the same eight files for the passive-playback state
%
%    NOTE. The published Figure 2f-i (multisensory modulation, M vs MM) are
%    not drawn here but by Fig_2fghi_MultisensoryModulation.m, which
%    reads the "<Area> Expert Result.mat" written by this one.
%
%  ONE RUN PER AREA. TargetArea selects PPC (1), V2AM (2) or V1 (3), and
%  each run writes its own "Result <Area>" tree. THE COPY DEPOSITED HERE
%  IS SET TO 1 (PPC) - set it per area when reproducing a panel.
%
%  TWO STATES FROM ONE PASS. Every session contributes F_Task (Go/No-go
%  trials), F_Passive (passive playback of the same 8 stimuli) and
%  F_RWPN (reward / punishment). Part 1 loops over sessions and writes
%  "Collected Data <Area>.mat"; Part 2 runs the classification and the
%  pair comparison twice, once per state, without reloading.
%
%  WHAT A "CELL TYPE" IS. A cell enters a panel if it responds
%  significantly and increasingly to that panel's unisensory cue and to
%  no cue of the other modality; cells responsive to both cues of one
%  modality (VBoth / ABoth) are included in both of that modality's
%  panels. The per-cell test is a t-test when Shapiro-Wilk calls the
%  trial amplitudes normal and a signed-rank test otherwise.
%
%  STATISTICS. The scatter panels report a paired Wilcoxon signed-rank
%  test of unisensory against multisensory amplitude, cell by cell. Bars
%  are mean +/- SEM over cells. The multisensory modulation index is
%  stored both raw (MMIUni) and divided by the per-session noise floor
%  (MMIUniMod), the latter being the one that does not blow up for cells
%  with a near-zero unisensory response.
%
%  DEPENDENCIES. swtest (Shapiro-Wilk) and errorshade are REQUIRED and
%  called without a guard; both belong in the shared functions folder.
%  NoBoundaryMask is defined at the foot of this file.
%
%  NOTE. The local function PermTest at the end of the file is never
%  called by this script.
%% =====================================================================

%% =====================================================================
%  Expert Imaging Analysis Pipeline (Task-engaged + Passive + RWPN)
%  ---------------------------------------------------------------------
%  Purpose : Collect suite2p-extracted calcium activity across sessions
%            from EXPERT mice for a chosen brain area (PPC / V2AM / V1).
%            Pulls three behavioral states from each session:
%              - F_Passive : passive playback of the 8 stimuli
%              - F_Task    : Go/No-go task trials
%              - F_RWPN    : reward / punishment trials
%            Computes per-cell amplitudes, significance, signal/noise
%            correlations, and per-session noise levels. Then classifies
%            cells (separately for task and passive) and runs multisensory
%            pair comparisons in both behavioral states.
%
%  Pipeline stages (top to bottom):
%    1. User settings
%    2. Session loop: amp / stats / correlation / noise per session
%    3. Save "Collected Data <Area>.mat"
%    4. Reload, then enter 'Task Result/' subfolder:
%         4a. Task cell-type classification
%         4b. Task multisensory pair comparison + figures
%    5. Back to area root, enter 'Passive Result/' subfolder:
%         5a. Passive cell-type classification
%         5b. Passive multisensory pair comparison + figures
%    6. Final save: bundle both stages into one struct per area
%
%  External dependencies (provided elsewhere in the toolbox):
%    NoBoundaryMask, swtest, errorshade
%
%  Variables loaded from each session .mat file:
%    F_Passive, F_Task, F_RWPN, Mask, Position, CellSpatialInfo,
%    nPSTH, PSTHCutTime,
%    ImgHz : 1x2 vector -> ImgHz(1) = task rate, ImgHz(2) = passive rate
%
%  ---------------------------------------------------------------------
%  DATA LAYOUT REFERENCE
%  ---------------------------------------------------------------------
%
%  F_Task{plane}{x,y} (input, per session, 4x4 cell array)
%  --------------------------------------------------------
%       y=1            y=2            y=3            y=4
%   x=1 V_GO  hit       V_GO  miss     V_NG  CR       V_NG  FA
%   x=2 A_GO  hit       A_GO  miss     A_NG  CR       A_NG  FA
%   x=3 AV_GO match hit AV_GO match miss AV_NG match CR AV_NG match FA
%   x=4 MM AgoVng A-dom MM AgoVng V-dom MM VgoAng A-dom MM VgoAng V-dom
%
%  After session-merging, the pipeline expands F_Task into a 5x4 layout
%  by adding row 5 = pooled mismatches:
%   x=5  y=1 = pool of (4,1)+(4,2) = MM AgoVng pooled across dom outcomes
%   x=5  y=3 = pool of (4,3)+(4,4) = MM VgoAng pooled across dom outcomes
%
%  Stats convention
%  ----------------
%    Unisensory (V/A) & matched AV : only correct trials are used
%      -> y=1 (hit) for go cues, y=3 (CR) for no-go cues
%    Mismatched AV : pooled across V-dom and A-dom outcomes per cue
%      -> use the row-5 pooled entries (5,1) and (5,3)
%
%  TaskTarget rows (and thus rows of MergedTaskH) - 12 rows total:
%     1  (1,1)  V_GO  hit                (unisensory visual go,  correct)
%     2  (1,3)  V_NG  CR                 (unisensory visual no-go, correct)
%     3  (2,1)  A_GO  hit                (unisensory auditory go,  correct)
%     4  (2,3)  A_NG  CR                 (unisensory auditory no-go, correct)
%     5  (3,1)  AV_GO matched hit        (matched multisensory go,    correct)
%     6  (3,3)  AV_NG matched CR         (matched multisensory no-go, correct)
%     7  (5,1)  MM AgoVng pooled         (A_GO+V_NG mismatch, V-dom & A-dom pooled)
%     8  (5,3)  MM VgoAng pooled         (V_GO+A_NG mismatch, V-dom & A-dom pooled)
%     9  (4,1)  MM AgoVng A-dom          (A_GO+V_NG mismatch, animal followed A)
%    10  (4,2)  MM AgoVng V-dom          (A_GO+V_NG mismatch, animal followed V)
%    11  (4,3)  MM VgoAng A-dom          (V_GO+A_NG mismatch, animal followed A)
%    12  (4,4)  MM VgoAng V-dom          (V_GO+A_NG mismatch, animal followed V)
%
%  Variables produced by the session loop
%  --------------------------------------
%    MergedTaskF{x,y}      : 5x4 cell, each [time_bins x cells]
%                            Trial-averaged PSTH per cell (one column per cell)
%                            for condition (x,y). NaN columns where a session
%                            lacked that condition (alignment-padded).
%
%    MergedTaskAmp{x,y}    : 5x4 cell, each [1 x cells]
%                            Per-cell median amplitude (response - baseline)
%                            across that condition's trials. NaN where padded.
%
%    MergedTaskIndAmp{x,y} : 5x4 cell, each {1 x cells} cell,
%                            each inner {1,iCell} = [trials x 1]
%                            Trial-by-trial amplitudes for cell iCell in (x,y).
%                            Empty inner cell where padded. Useful for trial-
%                            resolved follow-up tests.
%
%    MergedTaskH           : [12 x cells] numeric matrix
%                            Rows follow TaskTarget order above.
%                            Each entry is one of:
%                              +1 = significant increase (p < PThresh)
%                               0 = not significant
%                              -1 = significant decrease
%                            Test: t-test if Shapiro-Wilk -> normal, else signrank.
%
%  Passive analogues
%  -----------------
%    F_Passive is 8x1 (the 8 stimuli of the passive block: 2V + 2A + 4 AV).
%    MergedPassiveF / MergedPassiveAmp / MergedPassiveIndAmp / MergedPassiveH
%    follow the same conventions, with rows indexed by PassiveTarget (1..8).
%
%  ---------------------------------------------------------------------
%
%  Naming convention: PascalCase for variables.
% =====================================================================

clear variables; close all; clc;

%% --------------------------- USER SETTINGS ---------------------------
TargetArea          = 1;              % 1 = PPC, 2 = V2AM, 3 = V1
AreaName            = {'PPC','V2AM','V1'};

ExcludeNearBoundary = 0;              % 1 = drop cells near area boundary
UmPerPixel          = 666/512;        % FOV scale
BoundaryUm          = 40;             % boundary exclusion distance (um)

% Trial-type targets for analysis (see header for the full layout)
PassiveTarget       = [1 1; 2 1; 3 1; 4 1; 5 1; 6 1; 7 1; 8 1];

% TaskTarget = (x,y) bins into F_Task that we run stats on.
% See header for the full meaning of each (x,y); summary on the right.
TaskTarget          = [1 1; ...   %  1  V_GO  hit
                       1 3; ...   %  2  V_NG  CR
                       2 1; ...   %  3  A_GO  hit
                       2 3; ...   %  4  A_NG  CR
                       3 1; ...   %  5  AV_GO matched hit
                       3 3; ...   %  6  AV_NG matched CR
                       5 1; ...   %  7  MM AgoVng pooled
                       5 3; ...   %  8  MM VgoAng pooled
                       4 1; ...   %  9  MM AgoVng A-dom
                       4 2; ...   % 10  MM AgoVng V-dom
                       4 3; ...   % 11  MM VgoAng A-dom
                       4 4];      % 12  MM VgoAng V-dom

% Time windows (s)
Pre                 = 0.5;            % baseline window
AmpPostStart        = 0;              % response window start
Post                = 1;              % response window end
CorrTime            = [-2 0];         % noise/signal correlation window
NoiseLevelTime      = [-2 0];         % noise level window
PerctileForNoise    = 10;             % percentile of cell std used as noise floor

% Statistics
PThresh             = 0.05;


%% --------------------- INITIALIZE ACCUMULATORS -----------------------
% Per-session noise levels (one value per cell, replicated)
MergedNoiseLevelTaskAvg     = [];
MergedNoiseLevelTaskMed     = [];
MergedNoiseLevelTaskPerc    = [];

MergedNoiseLevelPassiveAvg  = [];
MergedNoiseLevelPassiveMed  = [];
MergedNoiseLevelPassivePerc = [];

% Amplitudes
MergedPassiveAmp    = [];
MergedPassiveIndAmp = [];
MergedTaskAmp       = cell(5,4);
MergedTaskIndAmp    = cell(5,4);
MergedRWPNAmp       = cell(5,4);
for iX = 1:5
    for iY = 1:4
        MergedTaskAmp{iX,iY}    = [];
        MergedTaskIndAmp{iX,iY} = [];
        MergedRWPNAmp{iX,iY}    = [];
    end
end

% Significance hit-matrices
MergedPassiveH = [];
MergedTaskH    = [];

% Spatial/identity bookkeeping
CellOrig       = [];
MergedPosition = [];
MergedROI      = [];

% Population traces (trial-averaged per cell)
MergedPassiveF = cell(size(PassiveTarget,1),1);
for iTarget = 1:size(PassiveTarget,1)
    MergedPassiveF{iTarget,1} = [];
end

MergedTaskF = cell(5,4);
MergedRWPNF = cell(5,4);
for iX = 1:5
    for iY = 1:4
        MergedTaskF{iX,iY} = [];
        MergedRWPNF{iX,iY} = [];
    end
end


%% ===================== LOOP THROUGH SESSIONS =========================
% Example data, and helper functions (errorshade) beside this code
CodeDir = fileparts(mfilename("fullpath"));
addpath(CodeDir);
% Example data are shared with Figure 1. Results go to 'Result/02 Expert' in this folder.
DataDir = fullfile(fileparts(CodeDir), 'Figure 1 and S1', 'Example Data', '02 Expert');
if ~isfolder(fullfile(CodeDir, 'Result', '02 Expert')), mkdir(fullfile(CodeDir, 'Result', '02 Expert')); end
cd(fullfile(CodeDir, 'Result', '02 Expert'));
AreaFolder = {'PPC','PPC','V1'};   % V2AM cells are in the PPC sessions
Mat = dir(fullfile(DataDir, AreaFolder{TargetArea}, '*.mat'));
assert(~isempty(Mat), 'No session files in %s', DataDir);

for MatIdx = 1:numel(Mat)
    fprintf('Processing session %d / %d : %s\n', MatIdx, numel(Mat), Mat(MatIdx).name);
    load(fullfile(Mat(MatIdx).folder, Mat(MatIdx).name));

    % Clear per-session containers that are built up incrementally (in the
    % TargetArea<3 branch below). Without this, if session N has fewer
    % planes than session N-1, stale plane entries from N-1 would leak in.
    clearvars InputFPassive InputFTask InputFRWPN

    FToBeUsedPassive = F_Passive;
    FToBeUsedTask    = F_Task;
    FToBeUsedRWPN    = F_RWPN;

    %% ------------------ SELECT CELLS BY TARGET AREA ------------------
    if TargetArea < 3
        clearvars Region SortedCell;

        if ExcludeNearBoundary == 1
            disp('Removing cells near the area boundary.');
            Mask = NoBoundaryMask(Mask, BoundaryUm, UmPerPixel);
        end

        for iPlane = 1:numel(Position)
            % Region label for each cell in this plane
            for iCell = 1:size(Position{iPlane},1)
                Region{1,iPlane}(iCell,1) = Mask(Position{iPlane}(iCell,1), ...
                                                 Position{iPlane}(iCell,2));
            end
            SortedCell{iPlane} = find(Region{iPlane} == TargetArea);

            % Restrict passive F to selected cells
            for iType = 1:numel(FToBeUsedPassive{iPlane})
                InputFPassive{iPlane}{iType,1} = ...
                    FToBeUsedPassive{iPlane}{iType}(:, SortedCell{iPlane}, :);
            end

            % Restrict task & RWPN F (4x4 trial-type matrices)
            for iX = 1:4
                for iY = 1:4
                    if ~isempty(FToBeUsedTask{iPlane}{iX,iY})
                        InputFTask{iPlane}{iX,iY} = ...
                            FToBeUsedTask{iPlane}{iX,iY}(:, SortedCell{iPlane}, :);
                    else
                        InputFTask{iPlane}{iX,iY} = [];
                    end

                    if ~isempty(FToBeUsedRWPN{iPlane}{iX,iY})
                        InputFRWPN{iPlane}{iX,iY} = ...
                            FToBeUsedRWPN{iPlane}{iX,iY}(:, SortedCell{iPlane}, :);
                    else
                        InputFRWPN{iPlane}{iX,iY} = [];
                    end
                end
            end

            MergedPosition = cat(1, MergedPosition, Position{iPlane}(SortedCell{iPlane}, :));
            MergedROI      = cat(1, MergedROI, single(CellSpatialInfo{iPlane}(SortedCell{iPlane},:,:)));
        end
    else
        % V1: use all cells
        InputFPassive = FToBeUsedPassive;
        InputFTask    = FToBeUsedTask;
        InputFRWPN    = FToBeUsedRWPN;
        for iPlane = 1:numel(Position)
            MergedPosition = cat(1, MergedPosition, Position{iPlane});
            MergedROI      = cat(1, MergedROI, single(CellSpatialInfo{iPlane}));
        end
    end

    % Per-plane cell counts (used when padding empty trial types with NaN)
    NPlaneCell = zeros(1,3);
    for iPlane = 1:3
        NPlaneCell(iPlane) = size(InputFPassive{iPlane}{1,1}, 2);
    end

    % ImgHz from session .mat is a 1x2 vector: [task_rate, passive_rate]
    ImgHzAll     = ImgHz;
    ImgHzTask    = ImgHzAll(1);
    ImgHzPassive = ImgHzAll(2);

    %% ============== TASK + RWPN: CONCATENATE ACROSS PLANES ===========
    WholeTaskF = cell(5,4);
    WholeRWPNF = cell(5,4);
    for iX = 1:5
        for iY = 1:4
            WholeTaskF{iX,iY} = [];
            WholeRWPNF{iX,iY} = [];
        end
    end

    for iPlane = 1:numel(InputFTask)
        for iX = 1:4
            for iY = 1:4
                WholeTaskF{iX,iY} = cat(2, WholeTaskF{iX,iY}, InputFTask{iPlane}{iX,iY});
                WholeRWPNF{iX,iY} = cat(2, WholeRWPNF{iX,iY}, InputFRWPN{iPlane}{iX,iY});
                % Optional smoothing:
                % WholeTaskF{iX,iY} = cat(2, WholeTaskF{iX,iY}, smoothdata(InputFTask{iPlane}{iX,iY},1,'gaussian',3));
            end
        end
    end

    % Pool trial-types into "5th-row" summary entries:
    %   Task row 5 = grand pool over all 4 outcomes (for go / no-go cues)
    WholeTaskF{5,1} = cat(2, WholeTaskF{5,1}, cat(3, WholeTaskF{4,1}, WholeTaskF{4,2}));
    WholeTaskF{5,3} = cat(2, WholeTaskF{5,3}, cat(3, WholeTaskF{4,3}, WholeTaskF{4,4}));
    %   RWPN row 5 = stack across the 3 stimulus rows
    for iPlane = 1:3
        WholeRWPNF{5,1} = cat(3, WholeRWPNF{5,1}, WholeRWPNF{iPlane,1});
        WholeRWPNF{5,4} = cat(3, WholeRWPNF{5,4}, WholeRWPNF{iPlane,4});
    end

    %% ============== TASK: NOISE & SIGNAL CORRELATIONS ================
    FConcatSC   = [];
    FConcatNC   = [];
    FNoiseLevel = [];

    % Frame-bin indices for TASK windows
    nCorrTask          = round(CorrTime       .* ImgHzTask);
    nNoiseTask         = round(NoiseLevelTime .* ImgHzTask);
    BinCorrTask        = nPSTH(1)+1+nCorrTask(1)  : nPSTH(1)+nCorrTask(2);
    BinNoiseLevelTask  = nPSTH(1)+1+nNoiseTask(1) : nPSTH(1)+nNoiseTask(2);

    for iX = 1:4
        for iY = 1:4
            if ~isempty(WholeTaskF{iX,iY})
                for iTrial = 1:size(WholeTaskF{iX,iY},3)
                    FConcatNC   = cat(1, FConcatNC, ...
                        WholeTaskF{iX,iY}(BinCorrTask,:,iTrial) - nanmean(WholeTaskF{iX,iY}(BinCorrTask,:,:),3));
                    FConcatSC   = cat(1, FConcatSC, ...
                        WholeTaskF{iX,iY}(BinCorrTask,:,iTrial));
                    FNoiseLevel = cat(1, FNoiseLevel, ...
                        WholeTaskF{iX,iY}(BinNoiseLevelTask,:,iTrial) - nanmean(WholeTaskF{iX,iY}(BinNoiseLevelTask,:,iTrial),1));
                end
            end
        end
    end

    NCTaskConcat{MatIdx,1} = corrcoef(FConcatNC);
    SCTaskConcat{MatIdx,1} = corrcoef(FConcatSC);
    NCTaskConcat{MatIdx}(NCTaskConcat{MatIdx} == 1) = nan;
    SCTaskConcat{MatIdx}(SCTaskConcat{MatIdx} == 1) = nan;

    % Per-session noise floor (task)
    Noise     = std(FNoiseLevel, 0, 1);
    NoisePerc = prctile(Noise, PerctileForNoise);
    NoiseMed  = median(Noise);
    NoiseAvg  = nanmean(Noise);

    NCellTask = size(WholeTaskF{1,1}, 2);
    MergedNoiseLevelTaskPerc = cat(2, MergedNoiseLevelTaskPerc, zeros(1, NCellTask) + NoisePerc);
    MergedNoiseLevelTaskMed  = cat(2, MergedNoiseLevelTaskMed,  zeros(1, NCellTask) + NoiseMed);
    MergedNoiseLevelTaskAvg  = cat(2, MergedNoiseLevelTaskAvg,  zeros(1, NCellTask) + NoiseAvg);

    %% ============== TASK: AMPLITUDES, TRACES, STATS ==================
    clearvars TempIndAmp H

    % Frame-bin indices for amplitude windows under the TASK frame rate
    nBaselineTask = nPSTH(1)-round(Pre*ImgHzTask)+1          : nPSTH(1);
    nResponseTask = nPSTH(1)+round(AmpPostStart*ImgHzTask)+1 : nPSTH(1)+round(Post*ImgHzTask);

    for iX = 1:5
        % Row 5 only has y = 1 and y = 3 populated by the pooling above
        if iX < 5
            YLoop = 1:4;
        else
            YLoop = [1 3];
        end

        for iY = YLoop
            if ~isempty(WholeTaskF{iX,iY})
                Amp = [];

                % Per-trial amplitude = mean(response) - mean(baseline)
                for iTrial = 1:size(WholeTaskF{iX,iY},3)
                    Amp(iTrial,:) = nanmean(WholeTaskF{iX,iY}(nResponseTask,:,iTrial),1) ...
                                  - nanmean(WholeTaskF{iX,iY}(nBaselineTask,:,iTrial),1);
                end

                % Population traces (trial-averaged per cell)
                MergedTaskF{iX,iY} = cat(2, MergedTaskF{iX,iY}, nanmean(WholeTaskF{iX,iY},3));

                % Per-cell trial-by-trial amplitudes
                for iCell = 1:size(Amp,2)
                    TempIndAmp{iX,iY}{1,iCell} = Amp(:,iCell);
                end

                AvgAmp = median(Amp, 1, 'omitnan');
                MergedTaskAmp{iX,iY}    = cat(2, MergedTaskAmp{iX,iY},    AvgAmp);
                MergedTaskIndAmp{iX,iY} = cat(2, MergedTaskIndAmp{iX,iY}, TempIndAmp{iX,iY});
            else
                % Pad with NaNs so cell-by-cell columns stay aligned across sessions
                MergedTaskF{iX,iY}   = cat(2, MergedTaskF{iX,iY},   nan(sum(nPSTH),  sum(NPlaneCell)));
                MergedTaskAmp{iX,iY} = cat(2, MergedTaskAmp{iX,iY}, nan(1,           sum(NPlaneCell)));

                for iCell = 1:sum(NPlaneCell)
                    TempIndAmp{iX,iY}{1,iCell} = [];
                end
                MergedTaskIndAmp{iX,iY} = cat(2, MergedTaskIndAmp{iX,iY}, TempIndAmp{iX,iY});
            end

            % Stats only on the trial types listed in TaskTarget,
            % AND only when this session actually had trials for the
            % current (iX,iY) condition. Without the ~isempty(Amp) check
            % below, the stats loop would run against a stale Amp from a
            % previous trial type when WholeTaskF{iX,iY} is empty.
            if sum(ismember(TaskTarget(:,2),iY) .* ismember(TaskTarget(:,1),iX)) == 1 ...
               && ~isempty(WholeTaskF{iX,iY})
                TIdx = find(TaskTarget(:,1) == iX & TaskTarget(:,2) == iY);
                if size(Amp,1) >= 3
                    for iCell = 1:size(Amp,2)

                        SWFlag = swtest(Amp(:,iCell));
                        if SWFlag == 0
                            [~, PVal] = ttest(Amp(:,iCell));
                        elseif SWFlag == 1
                            PVal      = signrank(Amp(:,iCell));
                        else
                            error('swtest returned an unexpected value.');
                        end

                        if PVal >= PThresh
                            H(TIdx,iCell) = 0;
                        elseif PVal < PThresh && median(Amp(:,iCell)) > 0
                            H(TIdx,iCell) = 1;
                        elseif PVal < PThresh && median(Amp(:,iCell)) < 0
                            H(TIdx,iCell) = -1;
                        end
                    end
                else
                    H(TIdx,1:size(Amp,2)) = NaN;
                end
            end
        end

        %% ---- RWPN: traces and amplitudes (no significance test) ----
        for iY = [1 4]
            if ~isempty(WholeRWPNF{iX,iY})
                Amp = [];

                for iTrial = 1:size(WholeRWPNF{iX,iY},3)
                    Amp(iTrial,:) = nanmean(WholeRWPNF{iX,iY}(nResponseTask,:,iTrial),1) ...
                                  - nanmean(WholeRWPNF{iX,iY}(nBaselineTask,:,iTrial),1);
                end

                MergedRWPNF{iX,iY}   = cat(2, MergedRWPNF{iX,iY}, nanmean(WholeRWPNF{iX,iY},3));
                AvgAmp               = median(Amp, 1, 'omitnan');
                MergedRWPNAmp{iX,iY} = cat(2, MergedRWPNAmp{iX,iY}, AvgAmp);
            else
                MergedRWPNF{iX,iY}   = cat(2, MergedRWPNF{iX,iY},   nan(sum(nPSTH), sum(NPlaneCell)));
                MergedRWPNAmp{iX,iY} = cat(2, MergedRWPNAmp{iX,iY}, nan(1,          sum(NPlaneCell)));
            end
        end
    end

    MergedTaskH = cat(2, MergedTaskH, H);

    %% ============== PASSIVE: CONCATENATE ACROSS PLANES ===============
    clearvars TempIndAmp H

    WholeF = cell(max(PassiveTarget(:,1)), max(PassiveTarget(:,2)));
    for iTarget = 1:size(PassiveTarget,1)
        WholeF{PassiveTarget(iTarget,1), PassiveTarget(iTarget,2)} = [];
    end

    for iPlane = 1:numel(InputFPassive)
        CellOrig = cat(2, CellOrig, ...
            [zeros(1, size(InputFPassive{iPlane}{1},2)) + MatIdx; ...
             zeros(1, size(InputFPassive{iPlane}{1},2)) + iPlane]);

        for iTarget = 1:size(PassiveTarget,1)
            x = PassiveTarget(iTarget,1); y = PassiveTarget(iTarget,2);
            WholeF{x,y} = cat(2, WholeF{x,y}, InputFPassive{iPlane}{x,y});
        end
    end

    %% ============== PASSIVE: NOISE & SIGNAL CORRELATIONS =============
    FConcatSC   = [];
    FConcatNC   = [];
    FNoiseLevel = [];

    % Frame-bin indices for PASSIVE windows (passive frame rate)
    nCorrPassive         = round(CorrTime       .* ImgHzPassive);
    nNoisePassive        = round(NoiseLevelTime .* ImgHzPassive);
    BinCorrPassive       = nPSTH(1)+1+nCorrPassive(1)  : nPSTH(1)+nCorrPassive(2);
    BinNoiseLevelPassive = nPSTH(1)+1+nNoisePassive(1) : nPSTH(1)+nNoisePassive(2);

    for iX = 1:8
        if ~isempty(WholeF{iX})
            for iTrial = 1:size(WholeF{iX},3)
                FConcatNC   = cat(1, FConcatNC, ...
                    WholeF{iX}(BinCorrPassive,:,iTrial) - nanmean(WholeF{iX}(BinCorrPassive,:,:),3));
                FConcatSC   = cat(1, FConcatSC, ...
                    WholeF{iX}(BinCorrPassive,:,iTrial));
                FNoiseLevel = cat(1, FNoiseLevel, ...
                    WholeF{iX}(BinNoiseLevelPassive,:,iTrial) - nanmean(WholeF{iX}(BinNoiseLevelPassive,:,iTrial),1));
            end
        end
    end

    NCPassiveConcat{MatIdx,1} = corrcoef(FConcatNC);
    SCPassiveConcat{MatIdx,1} = corrcoef(FConcatSC);
    NCPassiveConcat{MatIdx}(NCPassiveConcat{MatIdx} == 1) = nan;
    SCPassiveConcat{MatIdx}(SCPassiveConcat{MatIdx} == 1) = nan;

    % Per-session noise floor (passive)
    Noise     = std(FNoiseLevel, 0, 1);
    NoisePerc = prctile(Noise, PerctileForNoise);
    NoiseMed  = median(Noise);
    NoiseAvg  = nanmean(Noise);

    NCellPassive = size(WholeF{1,1}, 2);
    MergedNoiseLevelPassivePerc = cat(2, MergedNoiseLevelPassivePerc, zeros(1, NCellPassive) + NoisePerc);
    MergedNoiseLevelPassiveMed  = cat(2, MergedNoiseLevelPassiveMed,  zeros(1, NCellPassive) + NoiseMed);
    MergedNoiseLevelPassiveAvg  = cat(2, MergedNoiseLevelPassiveAvg,  zeros(1, NCellPassive) + NoiseAvg);

    %% ============== PASSIVE: AMPLITUDES, TRACES, STATS ===============
    TempAvgAmp = [];

    % Frame-bin indices for amplitude windows under the PASSIVE frame rate
    nBaselinePassive = nPSTH(1)-round(Pre*ImgHzPassive)+1          : nPSTH(1);
    nResponsePassive = nPSTH(1)+round(AmpPostStart*ImgHzPassive)+1 : nPSTH(1)+round(Post*ImgHzPassive);

    for iTarget = 1:size(PassiveTarget,1)
        x = PassiveTarget(iTarget,1); y = PassiveTarget(iTarget,2);
        Amp = [];

        for iTrial = 1:size(WholeF{x,y},3)
            Amp(iTrial,:) = nanmean(WholeF{x,y}(nResponsePassive,:,iTrial),1) ...
                          - nanmean(WholeF{x,y}(nBaselinePassive,:,iTrial),1);
        end

        MergedPassiveF{iTarget,1} = cat(2, MergedPassiveF{iTarget,1}, nanmean(WholeF{x,y},3));

        for iCell = 1:size(Amp,2)
            TempIndAmp{iTarget,iCell} = Amp(:,iCell);
        end

        AvgAmp     = median(Amp, 1, 'omitnan');
        TempAvgAmp = cat(1, TempAvgAmp, AvgAmp);

        % Significance: normal -> t-test, non-normal -> signrank
        for iCell = 1:size(Amp,2)
            SWFlag = swtest(Amp(:,iCell));
            if SWFlag == 0
                [~, PVal] = ttest(Amp(:,iCell));
            elseif SWFlag == 1
                PVal      = signrank(Amp(:,iCell));
            else
                error('swtest returned an unexpected value.');
            end

            if PVal >= PThresh
                H(iTarget,iCell) = 0;
            elseif PVal < PThresh && nanmean(Amp(:,iCell)) > 0
                H(iTarget,iCell) = 1;
            elseif PVal < PThresh && nanmean(Amp(:,iCell)) < 0
                H(iTarget,iCell) = -1;
            end
        end
    end

    MergedPassiveAmp    = cat(2, MergedPassiveAmp,    TempAvgAmp);
    MergedPassiveIndAmp = [MergedPassiveIndAmp TempIndAmp];
    MergedPassiveH      = cat(2, MergedPassiveH, H);
end


%% ===================== SAVE COLLECTED DATA ===========================
mkdir(['Result ' AreaName{TargetArea}]);
cd(['Result ' AreaName{TargetArea}]);

% Drop loop-local / temporary variables before saving
clearvars -except MergedRWPNF MergedRWPNAmp ...
                  MergedTaskH MergedPassiveH ...
                  MergedPassiveIndAmp MergedTaskIndAmp ...
                  MergedPassiveAmp MergedTaskAmp ...
                  MergedTaskF MergedPassiveF ...
                  ImgHzTask ImgHzPassive PSTHCutTime MergedPosition nPSTH ...
                  Pre Post AmpPostStart ...
                  TargetArea AreaName ExcludeNearBoundary UmPerPixel BoundaryUm ...
                  PThresh ...
                  NCTaskConcat SCTaskConcat ...
                  NCPassiveConcat SCPassiveConcat ...
                  CorrTime CellOrig MergedROI ...
                  MergedNoiseLevelTaskPerc MergedNoiseLevelTaskAvg MergedNoiseLevelTaskMed ...
                  MergedNoiseLevelPassivePerc MergedNoiseLevelPassiveAvg MergedNoiseLevelPassiveMed;

save(['Collected Data ' AreaName{TargetArea} '.mat'], '-v7.3');


% =======================================================================
% =======================================================================
%
%  PART 2 - DOWNSTREAM ANALYSIS
%
%  From here on, the script operates on the merged data already in
%  memory. No re-load. Two parallel sections follow:
%    TASK    state -> Task Result/    subfolder
%    PASSIVE state -> Passive Result/ subfolder
%
%  Each section runs its own cell-type classification and pair comparison.
%  Outputs are name-spaced with Task* / Passive* prefixes so both stay
%  alive in the workspace for the final combined save.
%
% =======================================================================
% =======================================================================


%% ===================== TASK STATE -- ENTER SUBFOLDER =================
mkdir('Task Result');
cd('Task Result');

% Task-state noise floor for MMI normalization
NoiseLevel = MergedNoiseLevelTaskPerc;


%% ===================== CELL-TYPE CLASSIFICATION (TASK) ===============
HData = MergedTaskH;

% Bin 1: at least one significant INCREASING response (rows 1..4 = unisensory)
% Bin 2: only DECREASING responses (no increases anywhere)
% Bin 3: NO significant responses to anything
IncDecList      = cell(3,1);
IncDecList{3,1} = find(sum(abs(HData),1) == 0);
IncDecList{1,1} = find(sum(HData == 1, 1));
IncDecList{2,1} = setxor(1:size(HData,2), [IncDecList{1} IncDecList{3}]);

NCellIncDec = zeros(3,1);
for iBin = 1:3
    NCellIncDec(iBin,1) = numel(IncDecList{iBin});
end


%% --------- INC CELLS: classify by which uni-cues drive them ----------
HSort         = HData(:, IncDecList{1});
ListOnlyMulti = IncDecList{1}(sum(HSort(1:4,:) == 1, 1) == 0);  % no uni response

Dir = 1;                                                          % look at increases

% Single unisensory-only
ListVgo = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListVng = IncDecList{1}(HSort(2,:)==Dir & HSort(1,:)~=Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListAgo = IncDecList{1}(HSort(3,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir & HSort(4,:)~=Dir);
ListAng = IncDecList{1}(HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir);

% Both visual or both auditory
ListVBoth = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListABoth = IncDecList{1}(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir);

% Cross-modal pairs (one V + one A)
ListVgoAgo = IncDecList{1}(HSort(1,:)==Dir & HSort(3,:)==Dir & HSort(2,:)~=Dir & HSort(4,:)~=Dir);
ListVngAng = IncDecList{1}(HSort(2,:)==Dir & HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(3,:)~=Dir);
ListVgoAng = IncDecList{1}(HSort(1,:)==Dir & HSort(4,:)==Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir);
ListVngAgo = IncDecList{1}(HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(1,:)~=Dir & HSort(4,:)~=Dir);

% Both Vs + one A; both As + one V
ListV_Ago = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(4,:)~=Dir);
ListV_Ang = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(4,:)==Dir & HSort(3,:)~=Dir);
ListA_Vgo = IncDecList{1}(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(1,:)==Dir & HSort(2,:)~=Dir);
ListA_Vng = IncDecList{1}(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(2,:)==Dir & HSort(1,:)~=Dir);

% Responsive to all four unisensory
ListAll = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(4,:)==Dir);

NCellType        = zeros(10,1);
NCellType(1,1)   = numel(ListVgo);
NCellType(2,1)   = numel(ListVng);
NCellType(3,1)   = numel(ListVBoth);
NCellType(4,1)   = numel(ListAgo);
NCellType(5,1)   = numel(ListAng);
NCellType(6,1)   = numel(ListABoth);
NCellType(7,1)   = numel(ListVgoAgo) + numel(ListVngAng) + numel(ListVgoAng) + numel(ListVngAgo);
NCellType(8,1)   = numel(ListV_Ago)  + numel(ListV_Ang)  + numel(ListA_Vgo)  + numel(ListA_Vng);
NCellType(9,1)   = numel(ListAll);
NCellType(10,1)  = numel(ListOnlyMulti);

if sum(NCellType) ~= numel(IncDecList{1})
    error('Cell-type partition does not cover all increasing cells.');
end


%% --------- MULTISENSORY-ONLY CELLS: sub-classification ---------------
MultiH = HData(5:8, ListOnlyMulti);
Dir    = 1;

MultiOnly.Mgo    = ListOnlyMulti(MultiH(1,:)==Dir & MultiH(2,:)~=Dir & MultiH(3,:)~=Dir & MultiH(4,:)~=Dir);
MultiOnly.Mng    = ListOnlyMulti(MultiH(2,:)==Dir & MultiH(1,:)~=Dir & MultiH(3,:)~=Dir & MultiH(4,:)~=Dir);
MultiOnly.MBoth  = ListOnlyMulti(MultiH(1,:)==Dir & MultiH(2,:)==Dir & MultiH(3,:)~=Dir & MultiH(4,:)~=Dir);
MultiOnly.MMVgo  = ListOnlyMulti(MultiH(4,:)==Dir & MultiH(1,:)~=Dir & MultiH(2,:)~=Dir & MultiH(3,:)~=Dir);
MultiOnly.MMAgo  = ListOnlyMulti(MultiH(3,:)==Dir & MultiH(1,:)~=Dir & MultiH(2,:)~=Dir & MultiH(4,:)~=Dir);
MultiOnly.MMBoth = ListOnlyMulti(MultiH(1,:)~=Dir & MultiH(2,:)~=Dir & MultiH(3,:)==Dir & MultiH(4,:)==Dir);
MultiOnly.Vgo    = ListOnlyMulti(MultiH(1,:)==Dir & MultiH(2,:)~=Dir & MultiH(3,:)~=Dir & MultiH(4,:)==Dir);
MultiOnly.Vng    = ListOnlyMulti(MultiH(1,:)~=Dir & MultiH(2,:)==Dir & MultiH(3,:)==Dir & MultiH(4,:)~=Dir);
MultiOnly.Ago    = ListOnlyMulti(MultiH(1,:)==Dir & MultiH(2,:)~=Dir & MultiH(3,:)==Dir & MultiH(4,:)~=Dir);
MultiOnly.Ang    = ListOnlyMulti(MultiH(1,:)~=Dir & MultiH(2,:)==Dir & MultiH(3,:)~=Dir & MultiH(4,:)==Dir);

MultiOnly.Others = setdiff(ListOnlyMulti, ...
    [MultiOnly.Mgo MultiOnly.Mng MultiOnly.MBoth MultiOnly.MMVgo MultiOnly.MMAgo ...
     MultiOnly.MMBoth MultiOnly.Vgo MultiOnly.Vng MultiOnly.Ago MultiOnly.Ang]);

MultiOnly.NCellType(:,1) = [numel(MultiOnly.Mgo);   numel(MultiOnly.Mng); ...
                            numel(MultiOnly.MMVgo); numel(MultiOnly.MMAgo); ...
                            numel(MultiOnly.Vgo);   numel(MultiOnly.Vng); ...
                            numel(MultiOnly.Ago);   numel(MultiOnly.Ang); ...
                            numel(MultiOnly.MBoth); numel(MultiOnly.MMBoth)];
MultiOnly.NCellType      = [MultiOnly.NCellType; numel(MultiOnly.Others)];

if sum(MultiOnly.NCellType) ~= numel(ListOnlyMulti)
    error('MultiOnly partition does not cover all multi-only cells.');
end


%% ===================== TASK MULTISENSORY PAIR COMPARISON =============
%  Row reference in the 12-row stack:
%    1..6: V_GO, V_NG, A_GO, A_NG, AV_GO matched, AV_NG matched
%    7..8: MM AgoVng merged, MM VgoAng merged
%    9..12: MM AgoVng A/V-dom, MM VgoAng A/V-dom

Target          = [1 1; 1 3; 2 1; 2 3; 3 1; 3 3; ...   % 1..6 : unisensory + matched
                   5 1; 5 3; ...                       % 7,8  : merged mismatches
                   4 1; 4 2; 4 3; 4 4];                % 9..12: split mismatches

SelectedFData   = cell(size(Target,1), 1);
CorrectAmpData  = nan(size(Target,1), size(MergedTaskAmp{1,1}, 2));

for iTrial = 1:size(Target,1)
    x = Target(iTrial,1); y = Target(iTrial,2);
    SelectedFData{iTrial,1}  = MergedTaskF{x,y};
    CorrectAmpData(iTrial,:) = MergedTaskAmp{x,y};
end

mkdir('01 Task Multisensory pair comparison');
cd('01 Task Multisensory pair comparison');


%% --------- PAIR-COMPARISON SETTINGS ----------------------------------
Name         = {'Vgo','Vng','Ago','Ang', ...
                'AVgo','AVng', ...
                'MM AgoVng merged','MM VgoAng merged', ...
                'MM AgoVng Adom','MM AgoVng Vdom', ...
                'MM VgoAng Adom','MM VgoAng Vdom'};

NameForLabel = {'V_{GO}','V_{NG}','A_{GO}','A_{NG}', ...
                'AV_{GO}','AV_{NG}', ...
                'MM_{AV}','MM_{VA}', ...
                'A dom','V dom', ...
                'A dom','V dom'};

% Pair(i,:) = [Uni, Multi-match, Multi-mismatch-Vdom, Multi-mismatch-Adom]
Pair       = [1 5 12 11; ...   % V_{GO} cells
              2 6 10  9; ...   % V_{NG} cells
              3 5 10  9; ...   % A_{GO} cells
              4 6 12 11];      % A_{NG} cells

% Trial-type triplet for the Multisensory Modulation Index:
PairForMMI = [1 5 8; ...       % V_{GO} cells -> matched AV_{GO}, mismatch VgoAng merged
              2 6 7; ...       % V_{NG} cells -> matched AV_{NG}, mismatch AgoVng merged
              3 5 7; ...       % A_{GO} cells -> matched AV_{GO}, mismatch AgoVng merged
              4 6 8];          % A_{NG} cells -> matched AV_{NG}, mismatch VgoAng merged

AxisLim    = [-25 50];
IncColor   = [0.4940 0.1840 0.5560];

Color = [255   0   0; ...   % 1  V_{GO}
         243 152   0; ...   % 2  V_{NG}
           0   0 255; ...   % 3  A_{GO}
           0 152 243; ...   % 4  A_{NG}
         255   0 255; ...   % 5  AV_{GO}
         128   0 128; ...   % 6  AV_{NG}
         100 100 100; ...   % 7  MM AgoVng merged
         150 150 150; ...   % 8  MM VgoAng merged
         128 128 128; ...   % 9  MM AgoVng A-dom
           0   0   0; ...   % 10 MM AgoVng V-dom
         128 128 128; ...   % 11 MM VgoAng A-dom
           0   0   0] ./ 255; % 12 MM VgoAng V-dom

OnOffColor = [89 199 25] ./ 255;

clearvars IncP UniMultiCom MMIUni MMIUniMod IncF


%% --------- MAIN LOOP -------------------------------------------------
for iPair = 1:4
    switch iPair
        case 1, CellIdx = [ListVgo  ListVBoth];
        case 2, CellIdx = [ListVng  ListVBoth];
        case 3, CellIdx = [ListAgo  ListABoth];
        case 4, CellIdx = [ListAng  ListABoth];
    end

    TargetH   = HData(:, CellIdx);
    TargetAmp = CorrectAmpData(:, CellIdx);
    IncIdx    = find(TargetH(iPair,:) == 1);
    NoiseAll  = NoiseLevel(1, CellIdx);
    NoiseInc  = NoiseAll(IncIdx);

    NPair     = size(Pair, 2);

    %% --- Scatter + bar plot ------------------------------------------
    FigPair = figure('Position',[50 50 400 120]); hold on;

    for iCol = 1:NPair-1
        subplot(1, NPair, iCol); hold on;

        IncX = TargetAmp(Pair(iPair,1),     IncIdx);
        IncY = TargetAmp(Pair(iPair,iCol+1), IncIdx);

        scatter(IncX, IncY, 10, 'MarkerEdgeColor','none', 'MarkerFaceColor', IncColor);
        alpha(0.2);

        IncP(iPair,iCol) = signrank(IncX, IncY);
        text(25, -20, ['P = ' num2str(IncP(iPair,iCol), '%.4f')], ...
             'FontSize',8, 'Color', IncColor);

        xlim(AxisLim); ylim(AxisLim);
        set(gca, 'TickDir','out', 'FontName','Arial', 'FontSize',6);

        xlabel([NameForLabel{Pair(iPair,1)}      ' amplitude, \DeltaF/F(%)'], 'FontName','Arial','FontSize',6);
        ylabel([NameForLabel{Pair(iPair,iCol+1)} ' amplitude, \DeltaF/F(%)'], 'FontName','Arial','FontSize',6);

        line(AxisLim, AxisLim, 'LineWidth',0.5, 'Color',[0.5 0.5 0.5]);
        line([0 0],   AxisLim, 'LineWidth',0.5, 'Color',[0.5 0.5 0.5]);
        line(AxisLim, [0 0],   'LineWidth',0.5, 'Color',[0.5 0.5 0.5]);
    end

    clearvars IncBarData IncBarDataMMI;
    for iCol = 1:NPair
        IncBarData(iCol,:) = TargetAmp(Pair(iPair,iCol), IncIdx);
    end
    UniMultiCom{iPair,1} = IncBarData;

    IncAvg = nanmean(IncBarData, 2);
    IncSem = nanstd(IncBarData, 0, 2) ./ sqrt(size(IncBarData,2));

    subplot(1, NPair, NPair); hold on;
    bar(IncAvg, 'EdgeColor', IncColor, 'LineWidth', 1, 'FaceColor', 'none');
    errorbar(1:NPair, IncAvg, IncSem, IncSem, ...
             'CapSize',3, 'Color', IncColor, 'LineWidth', 0.75, 'LineStyle','none');

    xlim([0.4 NPair+0.6]); xticks(1:NPair);
    xticklabels(NameForLabel(Pair(iPair,:)));
    set(gca, 'TickDir','out', 'FontName','Arial', 'FontSize',6);
    ylabel('Response amplitude, \DeltaF/F(%)', 'FontName','Arial','FontSize',6);
    xlabel('Trial type', 'FontName','Arial','FontSize',6);

    %% --- MMI (raw & noise-normalized) --------------------------------
    for iCol = 1:size(PairForMMI,2)
        IncBarDataMMI(iCol,:) = TargetAmp(PairForMMI(iPair,iCol), IncIdx);
    end
    for iCol = 1:2
        MMIUni{iPair,1}(iCol,:)    = (IncBarDataMMI(iCol+1,:) - IncBarDataMMI(1,:)) ./  IncBarDataMMI(1,:)            .* 100;
        MMIUniMod{iPair,1}(iCol,:) = (IncBarDataMMI(iCol+1,:) - IncBarDataMMI(1,:)) ./ (IncBarDataMMI(1,:) + NoiseInc) .* 100;
    end

    saveas(FigPair, [num2str(iPair) ' ' Name{Pair(iPair,1)} '-' Name{Pair(iPair,2)} '-' Name{Pair(iPair,3)} ' Multisensory.svg']);

    %% --- PSTH --------------------------------------------------------
    nBaselineTask = nPSTH(1) - round(Pre*ImgHzTask) + 1 : nPSTH(1);

    for iCol = 1:NPair
        IncF{iPair,iCol} = SelectedFData{Pair(iPair,iCol)}(:, CellIdx(IncIdx)) ...
                         - nanmean(SelectedFData{Pair(iPair,iCol)}(nBaselineTask, CellIdx(IncIdx)), 1);
    end

    XAxis = [sort((-1/ImgHzTask)/2 : -1/ImgHzTask : -nPSTH(1)*(1/ImgHzTask), 'ascend'), ...
                  (1/ImgHzTask)/2 :  1/ImgHzTask :  nPSTH(2)*(1/ImgHzTask)];

    AvgAll = nan(numel(XAxis), NPair);
    SemAll = nan(numel(XAxis), NPair);
    for iCol = 1:NPair
        AvgAll(:,iCol) = nanmean(IncF{iPair,iCol}, 2);
        SemAll(:,iCol) = nanstd( IncF{iPair,iCol}, 0, 2) ./ sqrt(size(IncF{iPair,iCol},2));
    end

    FigPSTH = figure('Position',[50 50 60 110]); hold on;

    for iCol = 1:NPair
        errorshade(XAxis, AvgAll(:,iCol)', ...
                          AvgAll(:,iCol)' + SemAll(:,iCol)', ...
                          AvgAll(:,iCol)' - SemAll(:,iCol)', ...
                          Color(Pair(iPair,iCol),:));
        alpha(0.1);
    end
    for iCol = 1:NPair
        plot(XAxis, AvgAll(:,iCol), 'Color', Color(Pair(iPair,iCol),:), 'LineWidth', 1);
    end

    YRange    = ylim;
    YLeftOver = (YRange(2) - YRange(1)) * 0.05;
    ylim([YRange(1)-YLeftOver, YRange(2)+YLeftOver]);

    line([0 0], [YRange(1)-YLeftOver, YRange(2)+YLeftOver], 'Color',OnOffColor,'LineWidth',0.5);
    line([1 1], [YRange(1)-YLeftOver, YRange(2)+YLeftOver], 'Color',OnOffColor,'LineWidth',0.5,'LineStyle',':');

    xlim([-0.5 1.5]); xticks([0 1]);
    set(gca, 'TickDir','out', 'FontName','Arial', 'FontSize',6);
    xlabel('Time from stim onset (s)',    'FontName','Arial','FontSize',6);
    ylabel('Pre-normalized \DeltaF/F (%)', 'FontName','Arial','FontSize',6);

    saveas(FigPSTH, [Name{iPair} '_Inc.svg']);
end

cd ../    % out of '01 Task Multisensory pair comparison'


%% --------- ARCHIVE TASK RESULTS UNDER A 'Task' PREFIX ----------------
%  Tuck every task-state result variable into a Task struct so it survives
%  the cell-type renaming that the passive stage will perform next.

close all;

Task.HData            = HData;
Task.IncDecList       = IncDecList;
Task.NCellIncDec      = NCellIncDec;
Task.HSort            = HSort;
Task.ListOnlyMulti    = ListOnlyMulti;

Task.ListVgo          = ListVgo;
Task.ListVng          = ListVng;
Task.ListAgo          = ListAgo;
Task.ListAng          = ListAng;
Task.ListVBoth        = ListVBoth;
Task.ListABoth        = ListABoth;
Task.ListVgoAgo       = ListVgoAgo;
Task.ListVngAng       = ListVngAng;
Task.ListVgoAng       = ListVgoAng;
Task.ListVngAgo       = ListVngAgo;
Task.ListV_Ago        = ListV_Ago;
Task.ListV_Ang        = ListV_Ang;
Task.ListA_Vgo        = ListA_Vgo;
Task.ListA_Vng        = ListA_Vng;
Task.ListAll          = ListAll;

Task.NCellType        = NCellType;
Task.MultiOnly        = MultiOnly;

Task.NoiseLevel       = NoiseLevel;
Task.Target           = Target;
Task.SelectedFData    = SelectedFData;
Task.CorrectAmpData   = CorrectAmpData;

Task.Name             = Name;
Task.NameForLabel     = NameForLabel;
Task.Pair             = Pair;
Task.PairForMMI       = PairForMMI;
Task.Color            = Color;

Task.UniMultiCom      = UniMultiCom;
Task.IncP             = IncP;
Task.MMIUni           = MMIUni;
Task.MMIUniMod        = MMIUniMod;
Task.IncF             = IncF;

Task.XAxis = XAxis;

cd ../    % back to 'Result <Area>'


%% ===================== PASSIVE STATE -- ENTER SUBFOLDER ==============
mkdir('Passive Result');
cd('Passive Result');

% Passive-state noise floor for MMI normalization
NoiseLevel = MergedNoiseLevelPassivePerc;


%% ===================== CELL-TYPE CLASSIFICATION (PASSIVE) ============
%
%  Row reference for MergedPassiveH (8 stimuli):
%     1  V_{GO}            5  AV_{GO}  matched
%     2  V_{NG}            6  AV_{NG}  matched
%     3  A_{GO}            7  MM AgoVng (A_{GO}+V_{NG} mismatch)
%     4  A_{NG}            8  MM VgoAng (V_{GO}+A_{NG} mismatch)

HData = MergedPassiveH;

IncDecList      = cell(3,1);
IncDecList{3,1} = find(sum(abs(HData),1) == 0);
IncDecList{1,1} = find(sum(HData == 1, 1));
IncDecList{2,1} = setxor(1:size(HData,2), [IncDecList{1} IncDecList{3}]);

NCellIncDec = zeros(3,1);
for iBin = 1:3
    NCellIncDec(iBin,1) = numel(IncDecList{iBin});
end


%% --------- INC CELLS: classify by which uni-cues drive them ----------
HSort         = HData(:, IncDecList{1});
ListOnlyMulti = IncDecList{1}(sum(HSort(1:4,:) == 1, 1) == 0);

Dir = 1;

ListVgo = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListVng = IncDecList{1}(HSort(2,:)==Dir & HSort(1,:)~=Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListAgo = IncDecList{1}(HSort(3,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir & HSort(4,:)~=Dir);
ListAng = IncDecList{1}(HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir);

ListVBoth = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListABoth = IncDecList{1}(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir);

ListVgoAgo = IncDecList{1}(HSort(1,:)==Dir & HSort(3,:)==Dir & HSort(2,:)~=Dir & HSort(4,:)~=Dir);
ListVngAng = IncDecList{1}(HSort(2,:)==Dir & HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(3,:)~=Dir);
ListVgoAng = IncDecList{1}(HSort(1,:)==Dir & HSort(4,:)==Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir);
ListVngAgo = IncDecList{1}(HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(1,:)~=Dir & HSort(4,:)~=Dir);

ListV_Ago = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(4,:)~=Dir);
ListV_Ang = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(4,:)==Dir & HSort(3,:)~=Dir);
ListA_Vgo = IncDecList{1}(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(1,:)==Dir & HSort(2,:)~=Dir);
ListA_Vng = IncDecList{1}(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(2,:)==Dir & HSort(1,:)~=Dir);

ListAll = IncDecList{1}(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(4,:)==Dir);

NCellType        = zeros(10,1);
NCellType(1,1)   = numel(ListVgo);
NCellType(2,1)   = numel(ListVng);
NCellType(3,1)   = numel(ListVBoth);
NCellType(4,1)   = numel(ListAgo);
NCellType(5,1)   = numel(ListAng);
NCellType(6,1)   = numel(ListABoth);
NCellType(7,1)   = numel(ListVgoAgo) + numel(ListVngAng) + numel(ListVgoAng) + numel(ListVngAgo);
NCellType(8,1)   = numel(ListV_Ago)  + numel(ListV_Ang)  + numel(ListA_Vgo)  + numel(ListA_Vng);
NCellType(9,1)   = numel(ListAll);
NCellType(10,1)  = numel(ListOnlyMulti);

if sum(NCellType) ~= numel(IncDecList{1})
    error('Cell-type partition does not cover all increasing cells.');
end


%% --------- MULTISENSORY-ONLY CELLS: sub-classification ---------------
%  Rows 5..8 of HData = [AV_GO matched, AV_NG matched, MM AgoVng, MM VgoAng]

MultiH = HData(5:8, ListOnlyMulti);
Dir    = 1;

MultiOnly = struct();  % reset (so task-state fields don't bleed in)
MultiOnly.Mgo    = ListOnlyMulti(MultiH(1,:)==Dir & MultiH(2,:)~=Dir & MultiH(3,:)~=Dir & MultiH(4,:)~=Dir);
MultiOnly.Mng    = ListOnlyMulti(MultiH(2,:)==Dir & MultiH(1,:)~=Dir & MultiH(3,:)~=Dir & MultiH(4,:)~=Dir);
MultiOnly.MBoth  = ListOnlyMulti(MultiH(1,:)==Dir & MultiH(2,:)==Dir & MultiH(3,:)~=Dir & MultiH(4,:)~=Dir);
MultiOnly.MMVgo  = ListOnlyMulti(MultiH(4,:)==Dir & MultiH(1,:)~=Dir & MultiH(2,:)~=Dir & MultiH(3,:)~=Dir);
MultiOnly.MMAgo  = ListOnlyMulti(MultiH(3,:)==Dir & MultiH(1,:)~=Dir & MultiH(2,:)~=Dir & MultiH(4,:)~=Dir);
MultiOnly.MMBoth = ListOnlyMulti(MultiH(1,:)~=Dir & MultiH(2,:)~=Dir & MultiH(3,:)==Dir & MultiH(4,:)==Dir);
MultiOnly.Vgo    = ListOnlyMulti(MultiH(1,:)==Dir & MultiH(2,:)~=Dir & MultiH(3,:)~=Dir & MultiH(4,:)==Dir);
MultiOnly.Vng    = ListOnlyMulti(MultiH(1,:)~=Dir & MultiH(2,:)==Dir & MultiH(3,:)==Dir & MultiH(4,:)~=Dir);
MultiOnly.Ago    = ListOnlyMulti(MultiH(1,:)==Dir & MultiH(2,:)~=Dir & MultiH(3,:)==Dir & MultiH(4,:)~=Dir);
MultiOnly.Ang    = ListOnlyMulti(MultiH(1,:)~=Dir & MultiH(2,:)==Dir & MultiH(3,:)~=Dir & MultiH(4,:)==Dir);

MultiOnly.Others = setdiff(ListOnlyMulti, ...
    [MultiOnly.Mgo MultiOnly.Mng MultiOnly.MBoth MultiOnly.MMVgo MultiOnly.MMAgo ...
     MultiOnly.MMBoth MultiOnly.Vgo MultiOnly.Vng MultiOnly.Ago MultiOnly.Ang]);

MultiOnly.NCellType(:,1) = [numel(MultiOnly.Mgo);   numel(MultiOnly.Mng); ...
                            numel(MultiOnly.MMVgo); numel(MultiOnly.MMAgo); ...
                            numel(MultiOnly.Vgo);   numel(MultiOnly.Vng); ...
                            numel(MultiOnly.Ago);   numel(MultiOnly.Ang); ...
                            numel(MultiOnly.MBoth); numel(MultiOnly.MMBoth)];
MultiOnly.NCellType      = [MultiOnly.NCellType; numel(MultiOnly.Others)];

if sum(MultiOnly.NCellType) ~= numel(ListOnlyMulti)
    error('MultiOnly partition does not cover all multi-only cells.');
end


%% ===================== PASSIVE MULTISENSORY PAIR COMPARISON ==========
%  Passive has 8 trial types (no behavioral splits):
%     1  V_{GO}    5  AV_{GO} matched     7  MM AgoVng
%     2  V_{NG}    6  AV_{NG} matched     8  MM VgoAng
%     3  A_{GO}
%     4  A_{NG}
%
%  Passive data is already indexed (stim, 1), so pull MergedPassiveF{i,1}
%  and MergedPassiveAmp(i,:) directly.

NStim          = 8;
SelectedFData  = cell(NStim, 1);
CorrectAmpData = nan(NStim, size(MergedPassiveAmp, 2));

for iStim = 1:NStim
    SelectedFData{iStim,1}  = MergedPassiveF{iStim,1};
    CorrectAmpData(iStim,:) = MergedPassiveAmp(iStim, :);
end


%% --------- PAIR-COMPARISON SETTINGS ----------------------------------
Name         = {'Vgo','Vng','Ago','Ang', ...
                'AVgo','AVng', ...
                'MM AgoVng','MM VgoAng'};

NameForLabel = {'V_{GO}','V_{NG}','A_{GO}','A_{NG}', ...
                'AV_{GO}','AV_{NG}', ...
                'MM_{AV}','MM_{VA}'};

% Pair(i,:) = [Uni, Multi-match, Multi-mismatch]
Pair       = [1 5 8; ...   % V_{GO} cells
              2 6 7; ...   % V_{NG} cells
              3 5 7; ...   % A_{GO} cells
              4 6 8];      % A_{NG} cells

% Only one mismatched condition per cue pair, so MMI uses the same triplet
PairForMMI = Pair;

AxisLim    = [-25 50];
IncColor   = [0.4940 0.1840 0.5560];

Color = [255   0   0; ...   % 1  V_{GO}
         243 152   0; ...   % 2  V_{NG}
           0   0 255; ...   % 3  A_{GO}
           0 152 243; ...   % 4  A_{NG}
         255   0 255; ...   % 5  AV_{GO}
         128   0 128; ...   % 6  AV_{NG}
         100 100 100; ...   % 7  MM AgoVng
         150 150 150] ./ 255; % 8 MM VgoAng

OnOffColor = [89 199 25] ./ 255;

mkdir('01 Passive Multisensory pair comparison');
cd('01 Passive Multisensory pair comparison');

clearvars IncP UniMultiCom MMIUni MMIUniMod IncF


%% --------- MAIN LOOP -------------------------------------------------
for iPair = 1:4
    switch iPair
        case 1, CellIdx = [ListVgo  ListVBoth];
        case 2, CellIdx = [ListVng  ListVBoth];
        case 3, CellIdx = [ListAgo  ListABoth];
        case 4, CellIdx = [ListAng  ListABoth];
    end

    TargetH   = HData(:, CellIdx);
    TargetAmp = CorrectAmpData(:, CellIdx);
    IncIdx    = find(TargetH(iPair,:) == 1);
    NoiseAll  = NoiseLevel(1, CellIdx);
    NoiseInc  = NoiseAll(IncIdx);

    NPair     = size(Pair, 2);          % 3 trial types per row

    %% --- Scatter + bar plot ------------------------------------------
    FigPair = figure('Position',[50 50 360 110]); hold on;

    for iCol = 1:NPair-1
        subplot(1, NPair, iCol); hold on;

        IncX = TargetAmp(Pair(iPair,1),     IncIdx);
        IncY = TargetAmp(Pair(iPair,iCol+1), IncIdx);

        scatter(IncX, IncY, 10, 'MarkerEdgeColor','none', 'MarkerFaceColor', IncColor);
        alpha(0.2);

        IncP(iPair,iCol) = signrank(IncX, IncY);
        text(25, -20, ['P = ' num2str(IncP(iPair,iCol), '%.4f')], ...
             'FontSize',8, 'Color', IncColor);

        xlim(AxisLim); ylim(AxisLim);
        set(gca, 'TickDir','out', 'FontName','Arial', 'FontSize',6);

        xlabel([NameForLabel{Pair(iPair,1)}      ' amplitude, \DeltaF/F(%)'], 'FontName','Arial','FontSize',6);
        ylabel([NameForLabel{Pair(iPair,iCol+1)} ' amplitude, \DeltaF/F(%)'], 'FontName','Arial','FontSize',6);

        line(AxisLim, AxisLim, 'LineWidth',0.5, 'Color',[0.5 0.5 0.5]);
        line([0 0],   AxisLim, 'LineWidth',0.5, 'Color',[0.5 0.5 0.5]);
        line(AxisLim, [0 0],   'LineWidth',0.5, 'Color',[0.5 0.5 0.5]);
    end

    clearvars IncBarData IncBarDataMMI;
    for iCol = 1:NPair
        IncBarData(iCol,:) = TargetAmp(Pair(iPair,iCol), IncIdx);
    end
    UniMultiCom{iPair,1} = IncBarData;

    IncAvg = nanmean(IncBarData, 2);
    IncSem = nanstd(IncBarData, 0, 2) ./ sqrt(size(IncBarData,2));

    subplot(1, NPair, NPair); hold on;
    bar(IncAvg, 'EdgeColor', IncColor, 'LineWidth', 1, 'FaceColor', 'none');
    errorbar(1:NPair, IncAvg, IncSem, IncSem, ...
             'CapSize',3, 'Color', IncColor, 'LineWidth', 0.75, 'LineStyle','none');

    xlim([0.4 NPair+0.6]); xticks(1:NPair);
    xticklabels(NameForLabel(Pair(iPair,:)));
    set(gca, 'TickDir','out', 'FontName','Arial', 'FontSize',6);
    ylabel('Response amplitude, \DeltaF/F(%)', 'FontName','Arial','FontSize',6);
    xlabel('Trial type', 'FontName','Arial','FontSize',6);

    %% --- MMI (raw & noise-normalized) --------------------------------
    % For passive, PairForMMI == Pair, so IncBarDataMMI equals IncBarData.
    for iCol = 1:size(PairForMMI,2)
        IncBarDataMMI(iCol,:) = TargetAmp(PairForMMI(iPair,iCol), IncIdx);
    end
    for iCol = 1:2
        MMIUni{iPair,1}(iCol,:)    = (IncBarDataMMI(iCol+1,:) - IncBarDataMMI(1,:)) ./  IncBarDataMMI(1,:)            .* 100;
        MMIUniMod{iPair,1}(iCol,:) = (IncBarDataMMI(iCol+1,:) - IncBarDataMMI(1,:)) ./ (IncBarDataMMI(1,:) + NoiseInc) .* 100;
    end

    saveas(FigPair, [num2str(iPair) ' ' Name{Pair(iPair,1)} '-' Name{Pair(iPair,2)} '-' Name{Pair(iPair,3)} ' Multisensory.svg']);

    %% --- PSTH --------------------------------------------------------
    nBaselinePassive = nPSTH(1) - round(Pre*ImgHzPassive) + 1 : nPSTH(1);

    for iCol = 1:NPair
        IncF{iPair,iCol} = SelectedFData{Pair(iPair,iCol)}(:, CellIdx(IncIdx)) ...
                         - nanmean(SelectedFData{Pair(iPair,iCol)}(nBaselinePassive, CellIdx(IncIdx)), 1);
    end

    XAxis = [sort((-1/ImgHzPassive)/2 : -1/ImgHzPassive : -nPSTH(1)*(1/ImgHzPassive), 'ascend'), ...
                  (1/ImgHzPassive)/2 :  1/ImgHzPassive :  nPSTH(2)*(1/ImgHzPassive)];

    AvgAll = nan(numel(XAxis), NPair);
    SemAll = nan(numel(XAxis), NPair);
    for iCol = 1:NPair
        AvgAll(:,iCol) = nanmean(IncF{iPair,iCol}, 2);
        SemAll(:,iCol) = nanstd( IncF{iPair,iCol}, 0, 2) ./ sqrt(size(IncF{iPair,iCol},2));
    end

    FigPSTH = figure('Position',[50 50 60 110]); hold on;

    for iCol = 1:NPair
        errorshade(XAxis, AvgAll(:,iCol)', ...
                          AvgAll(:,iCol)' + SemAll(:,iCol)', ...
                          AvgAll(:,iCol)' - SemAll(:,iCol)', ...
                          Color(Pair(iPair,iCol),:));
        alpha(0.1);
    end
    for iCol = 1:NPair
        plot(XAxis, AvgAll(:,iCol), 'Color', Color(Pair(iPair,iCol),:), 'LineWidth', 1);
    end

    YRange    = ylim;
    YLeftOver = (YRange(2) - YRange(1)) * 0.05;
    ylim([YRange(1)-YLeftOver, YRange(2)+YLeftOver]);

    line([0 0], [YRange(1)-YLeftOver, YRange(2)+YLeftOver], 'Color',OnOffColor,'LineWidth',0.5);
    line([1 1], [YRange(1)-YLeftOver, YRange(2)+YLeftOver], 'Color',OnOffColor,'LineWidth',0.5,'LineStyle',':');

    xlim([-0.5 1.5]); xticks([0 1]);
    set(gca, 'TickDir','out', 'FontName','Arial', 'FontSize',6);
    xlabel('Time from stim onset (s)',    'FontName','Arial','FontSize',6);
    ylabel('Pre-normalized \DeltaF/F (%)', 'FontName','Arial','FontSize',6);

    saveas(FigPSTH, [Name{iPair} '_Inc.svg']);
end

cd ../    % out of '01 Passive Multisensory pair comparison'


%% --------- ARCHIVE PASSIVE RESULTS UNDER A 'Passive' PREFIX ----------
close all;

Passive.HData            = HData;
Passive.IncDecList       = IncDecList;
Passive.NCellIncDec      = NCellIncDec;
Passive.HSort            = HSort;
Passive.ListOnlyMulti    = ListOnlyMulti;

Passive.ListVgo          = ListVgo;
Passive.ListVng          = ListVng;
Passive.ListAgo          = ListAgo;
Passive.ListAng          = ListAng;
Passive.ListVBoth        = ListVBoth;
Passive.ListABoth        = ListABoth;
Passive.ListVgoAgo       = ListVgoAgo;
Passive.ListVngAng       = ListVngAng;
Passive.ListVgoAng       = ListVgoAng;
Passive.ListVngAgo       = ListVngAgo;
Passive.ListV_Ago        = ListV_Ago;
Passive.ListV_Ang        = ListV_Ang;
Passive.ListA_Vgo        = ListA_Vgo;
Passive.ListA_Vng        = ListA_Vng;
Passive.ListAll          = ListAll;

Passive.NCellType        = NCellType;
Passive.MultiOnly        = MultiOnly;

Passive.NoiseLevel       = NoiseLevel;
Passive.SelectedFData    = SelectedFData;
Passive.CorrectAmpData   = CorrectAmpData;

Passive.Name             = Name;
Passive.NameForLabel     = NameForLabel;
Passive.Pair             = Pair;
Passive.PairForMMI       = PairForMMI;
Passive.Color            = Color;

Passive.UniMultiCom      = UniMultiCom;
Passive.IncP             = IncP;
Passive.MMIUni           = MMIUni;
Passive.MMIUniMod        = MMIUniMod;
Passive.IncF             = IncF;

Passive.XAxis = XAxis;

cd ../    % back to 'Result <Area>'


%% ===================== FINAL COMBINED SAVE ===========================
%  Drop loop-locals and stage-local working variables, keep both stage
%  archives plus the shared merged data, and pack into one struct per area.

close all;

clearvars  iPair iCol iTrial iStim iCell iBin iVar iX iY iTarget iPlane iType ...
           x y Dir TIdx PVal Amp AvgAmp Noise NoisePerc NoiseMed NoiseAvg ...
           NCellTask NCellPassive ...
           HData HSort MultiH ...
           ListVgo ListVng ListAgo ListAng ListVBoth ListABoth ...
           ListVgoAgo ListVngAng ListVgoAng ListVngAgo ...
           ListV_Ago ListV_Ang ListA_Vgo ListA_Vng ListAll ListOnlyMulti ...
           IncDecList NCellIncDec NCellType MultiOnly ...
           NoiseLevel Target NStim SelectedFData CorrectAmpData ...
           Name NameForLabel Pair PairForMMI AxisLim IncColor Color OnOffColor NPair ...
           CellIdx TargetH TargetAmp NoiseAll NoiseInc IncIdx ...
           IncBarData IncBarDataMMI IncX IncY IncAvg IncSem IncP ...
           UniMultiCom MMIUni MMIUniMod IncF ...
           AvgAll SemAll XAxis YRange YLeftOver ...
           FigPair FigPSTH nBaselineTask nBaselinePassive Mat ans;

VarNames = who;

if TargetArea == 1
    PPCExpertVars = struct();
    for iVar = 1:numel(VarNames)
        PPCExpertVars.(VarNames{iVar}) = eval(VarNames{iVar});
    end
    save('PPC Expert Result.mat', 'PPCExpertVars', '-v7.3');

elseif TargetArea == 2
    V2ExpertVars = struct();
    for iVar = 1:numel(VarNames)
        V2ExpertVars.(VarNames{iVar}) = eval(VarNames{iVar});
    end
    save('V2 Expert Result.mat', 'V2ExpertVars', '-v7.3');

elseif TargetArea == 3
    V1ExpertVars = struct();
    for iVar = 1:numel(VarNames)
        V1ExpertVars.(VarNames{iVar}) = eval(VarNames{iVar});
    end
    save('V1 Expert Result.mat', 'V1ExpertVars', '-v7.3');
end

%%
function [p] = PermTest(data1,data2,nPerm)

% Your paired data (e.g., spike rates before and after stimulus)
% data1 = ...; % condition A (e.g., pre-stimulus)
% data2 = ...; % condition B (e.g., post-stimulus)

% Step 1: Calculate observed mean (or median) difference
diffs = data2 - data1;
observed_stat = mean(diffs);  % or use median(diffs)

% Step 2: Set number of permutations
%nPerm = 10000;
perm_stats = zeros(nPerm, 1);

% Step 3: Random sign flipping
for i = 1:nPerm
    signs = randi([0 1], size(diffs)) * 2 - 1;  % Randomly +1 or -1
    permuted_diffs = diffs .* signs;
    perm_stats(i) = mean(permuted_diffs);  % or median(permuted_diffs)
end

% Step 4: Compute two-tailed p-value
p = (sum(abs(perm_stats) >= abs(observed_stat)) + 1) / (nPerm + 1);

end

function OutputMask = NoBoundaryMask(InputMask,Boundary_um,umPerPixel);

BoundaryPx = ceil(Boundary_um / umPerPixel);

% original masks
MaskPPC = InputMask == 1;
MaskV2  = InputMask == 2;

% erode both regions inward
se = strel('disk', BoundaryPx, 0);

MaskPPCEroded = imerode(MaskPPC, se);
MaskV2Eroded  = imerode(MaskV2, se);

% construct cleaned region map
OutputMask = zeros(size(InputMask));  % 0 = excluded boundary

OutputMask(MaskPPCEroded) = 1;
OutputMask(MaskV2Eroded)  = 2;

end
