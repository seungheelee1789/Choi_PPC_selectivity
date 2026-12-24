%% =====================================================================
%  FIGURE 3n, 3o  |  FIGURE S4   -   STAGE 1 of 2
%
%  Cuts one photostimulation session into trials and writes
%  <Name>_PhotostimTrials_Split.mat, the input of stage 2
%  (Fig_3no_S4_PVPhotostimEffect.m). Set Name below and run it in the folder
%  that holds the three input files of one session.
%  The input files are not part of the example data; the example split files
%  were written by this code and then trimmed (dF/F traces removed).
%% =====================================================================

%% CutAndSplit_PhotostimTrials.m
% -------------------------------------------------------------------------
% PURPOSE
%   Cut neuropil-corrected somatic fluorescence into per-trial epochs,
%   align each trial to its own stimulus-onset frame, convert to dF/F0 (%),
%   split the trials into separate structures by photostimulation target
%   (no-photostim, target 1, ... , target 8) and by sensory cue, compute a
%   per-trial response amplitude, label each cell's cue response (H) from
%   no-photostim trials, and classify cells into response types.
%
% REQUIRED INPUT FILES (place on the MATLAB path or in the working folder)
%   1) dFF data file ........ e.g. '*dFF_Data_*.mat'
%        - F_NeuCorr : 1x1 cell, the cell holds an [NFrame x NCell] single/double
%                      matrix of neuropil-corrected somatic fluorescence.
%                      NFrame = NTrial * FramesPerTrial (trials are concatenated
%                      in order along dim 1).
%        - IsRed     : 1x1 cell, the cell holds a [3 x NCell] matrix:
%                        row 1 = good-cell index (MATLAB-based; subtract 1 for suite2p)
%                        row 2 = PV flag (1 = PV interneuron, 0 = not)
%                        row 3 = photostim target number (1..8; 0 = untargeted)
%   2) Frame-selection file .. 'FrameSelection.mat'
%        - FrameSelection : NTrial x 1 cell. Each entry is itself a
%                           FramesPerTrial x 1 cell of raw DAQ frame groups
%                           (used only to confirm FramesPerTrial here).
%        - TrialInfo      : NTrial x 1 struct array. Fields used:
%                             .OnsetOutputIndex : output-frame index (1-based,
%                                                 within 1..FramesPerTrial) at
%                                                 stimulus onset for that trial.
%                             .Valid            : 1 if trial is usable.
%   3) Trial sequence file ... 'TrialSeq.mat'
%        - TrialTable : NTrial x 4 MATLAB table with variables:
%                         TrialIdx, ChunkIdx, StimCode, PhotoStimCode
%                       PhotoStimCode: 0 = no photostim, 1..8 = target number.
%                       StimCode: 1 = Vgo, 2 = Vng, 3 = Ago, 4 = Ang
%                                 (0 = blank/no sensory cue).
%
% KEY PARAMETERS (edit in the USER SETTINGS block)
%   ImgHz             : imaging rate (Hz).            Default 10.
%   F0WindowSec       : [start stop] of the F0 baseline window relative to
%                       stimulus onset, in seconds.   Default [-0.7 -0.2].
%   RespWindowSec     : [start stop] response window for amplitude, in seconds
%                       rel. to onset. Default [0 1]; starts AT the onset frame.
%   PreWindowSec      : seconds to keep before onset in each aligned epoch.
%   PostWindowSec     : seconds to keep after  onset in each aligned epoch.
%   PThresh           : significance threshold for H labeling. Default 0.05.
%
% EXPECTED OUTPUTS (saved to [Name OutputFile])
%   TrialData : 1x9 struct array, one element per photostim group, ordered
%               [NoPhoto, Target1, ... , Target8]. Each element has:
%                 .GroupName     : char label (e.g. 'NoPhoto', 'Target3')
%                 .PhotoCode     : 0..8
%                 .TrialIndex    : indices (into original 1..NTrial) of trials
%                 .StimCode      : StimCode of each trial in this group
%                 .DFF           : [NFrameEpoch x NCell x NTrialInGroup] dF/F0 (%),
%                                  aligned so that AlignFrame is stimulus onset.
%                 .NTrial        : number of trials in this group
%                 .RespAmp       : [NCell x NTrialInGroup] per-trial amplitude
%                 .ByStim        : 1x4 struct array (one per StimCode 1..4 =
%                                  Vgo/Vng/Ago/Ang), each with fields
%                                  .StimName, .StimCode, .TrialIndex, .DFF,
%                                  .NTrial, .RespAmp.
%   StimData  : 1x4 struct array splitting ALL trials by StimCode alone
%               [Vgo, Vng, Ago, Ang], ignoring photostim. Each element has:
%                 .StimName, .StimCode, .TrialIndex, .PhotoCode, .DFF, .NTrial,
%                 .RespAmp.
%   H         : [4 x NCell] per-cue, per-cell response label from NO-PHOTOSTIM
%               trials only (rows = Vgo,Vng,Ago,Ang). For each cue/cell the
%               trial-by-trial RespAmp is tested against zero:
%                 normality by swtest (Shapiro-Wilk): 0 -> ttest, 1 -> signrank
%                 H = +1 if p < PThresh and median(RespAmp) > 0  (excited)
%                 H = -1 if p < PThresh and median(RespAmp) < 0  (suppressed)
%                 H =  0 otherwise (not significantly modulated)
%   HMedAmp   : [4 x NCell] median amplitude per cue/cell (no-photostim).
%   NCellType    : [10 x 1] counts of increasing-cell response sub-types for ALL
%                  cells. Rows 1-9 are mutually exclusive increasing sub-types;
%                  row 10 = cells that are NOT increasing (decreasing-only +
%                  none). sum(NCellType) therefore equals NCell.
%   NCellIncDec  : [3 x 1] counts (increasing / decreasing-only / none).
%   CellTypeList : struct of cell-index lists per sub-type (see ClassifyCellType).
%   IncDecList   : 3x1 cell of cell-index lists (inc / dec / none).
%   NCellType_PV : [10 x 1] same classification restricted to PV cells.
%   EpochInfo : struct with epoch bookkeeping:
%                 .ImagingRateHz, .FramesPerTrial, .NCell
%                 .PreFrames, .PostFrames, .NFrameEpoch
%                 .AlignFrame    : frame index (1-based) of onset within each epoch
%                 .TimeVectorSec : 1 x NFrameEpoch time axis (s), 0 = onset
%                 .F0FrameOffset : frame offsets (rel. to onset) used for F0
%                 .BaselineFrames, .ResponseFrames : epoch-frame indices for amplitude
%   CellInfo  : struct mirroring IsRed for convenience:
%                 .GoodIndexMatlab, .GoodIndexSuite2p, .IsPV, .PhotoTarget
%
% NOTES
%   * Alignment is PER TRIAL: each trial is shifted so its own
%     OnsetOutputIndex lands on EpochInfo.AlignFrame. Trials therefore share a
%     common time axis even when onset indices differ across trials.
%   * dF/F0 is computed per trial and per cell:
%       F0  = mean(F over F0 window frames)
%       DFF = 100 * (F - F0) ./ F0
%   * Response amplitude = mean(ResponseFrames) - mean(BaselineFrames), where the
%     response window starts AT the onset frame (template convention).
%   * swtest (Shapiro-Wilk) must be on the MATLAB path for H.
%   * ClassifyCellType is defined as a LOCAL function at the end of this file.
%
% -------------------------------------------------------------------------

clearvars; close all; clc;

%% ===================== USER SETTINGS =====================================
Name           = 'P16_Task_P1_260609';
DffFile        = dir('*dFF_Data*'); DffFile = DffFile(end).name;
FrameSelFile   = 'FrameSelection.mat';
TrialSeqFile   = 'TrialSeq.mat';
OutputFile     = '_PhotostimTrials_Split.mat';
ImgHz          = 10;            % Hz
F0WindowSec    = [-0.7 -0.2];   % baseline window, seconds rel. to onset
RespWindowSec  = [0 1];         % response window for amplitude, sec rel. to onset
PreWindowSec   = 2;             % seconds kept before onset in each epoch
PostWindowSec  = 3.0;           % seconds kept after  onset in each epoch
PThresh        = 0.05;          % significance threshold for H labeling
% =========================================================================

DtSec = 1 / ImgHz;

%% ===================== LOAD INPUTS =======================================
Dff      = load(DffFile,  'F_NeuCorr', 'IsRed', 'Position');
FrameSel = load(FrameSelFile, 'FrameSelection', 'TrialInfo');
Seq      = load(TrialSeqFile, 'TrialTable');

% Unwrap the 1x1 cells that hold the matrices.
FNeuCorr = Dff.F_NeuCorr;
if iscell(FNeuCorr); FNeuCorr = FNeuCorr{1}; end
FNeuCorr = double(FNeuCorr);                 % [NFrame x NCell]

IsRed = Dff.IsRed;
if iscell(IsRed); IsRed = IsRed{1}; end      % [3 x NCell]

Position = Dff.Position;
if iscell(Position); Position = Position{1}; end
% Normalize to [NCell x 2] (x,y per cell); source may be [2 x NCell].
if size(Position, 2) ~= 2 && size(Position, 1) == 2
    Position = Position.';
end

TrialTable     = Seq.TrialTable;
FrameSelection = FrameSel.FrameSelection;    % NTrial x 1 cell
TrialInfo      = FrameSel.TrialInfo;         % NTrial x 1 struct

%% ===================== DERIVE DIMENSIONS =================================
NTrial         = height(TrialTable);
FramesPerTrial = numel(FrameSelection{1});   % 50 frame-groups per trial
NCell          = size(FNeuCorr, 2);

assert(size(FNeuCorr,1) == NTrial * FramesPerTrial, ...
    'F_NeuCorr rows (%d) ~= NTrial*FramesPerTrial (%d*%d).', ...
    size(FNeuCorr,1), NTrial, FramesPerTrial);
assert(numel(TrialInfo) == NTrial, 'TrialInfo length ~= NTrial.');

%% ===================== EPOCH WINDOW SETUP ================================
% Round the requested seconds to whole frames.
PreFrames   = round(PreWindowSec  * ImgHz);
PostFrames  = round(PostWindowSec * ImgHz);
AlignFrame  = PreFrames + 1;                 % onset sits here in every epoch
NFrameEpoch = PreFrames + 1 + PostFrames;

TimeVectorSec = ((1:NFrameEpoch) - AlignFrame) * DtSec;

% F0 window expressed as integer frame offsets relative to onset.
F0FrameOffset = round(F0WindowSec(1)*ImgHz) : ...
                round(F0WindowSec(2)*ImgHz);
assert(~isempty(F0FrameOffset), 'F0 window is empty at this imaging rate.');

% Baseline and response frame indices in EPOCH coordinates (onset = AlignFrame).
% The response window starts AT the onset frame (AlignFrame), matching the
% template convention where response = nPSTH(1)+1 : nPSTH(1)+round(Post*ImgHz)
% with nPSTH(1) = last frame before onset.
BaselineFrames = AlignFrame + F0FrameOffset;                                  % -0.7..-0.2 s
ResponseFrames = AlignFrame + (round(RespWindowSec(1)*ImgHz) : ...
                               round(RespWindowSec(2)*ImgHz)-1);              % onset .. +1 s
assert(all(ResponseFrames >= 1 & ResponseFrames <= NFrameEpoch), ...
    'Response window falls outside the epoch.');

%% ===================== PER-TRIAL CUT + ALIGN + dF/F0 ====================
% AllDff: [NFrameEpoch x NCell x NTrial], aligned and converted to dF/F0 (%).
AllDff = nan(NFrameEpoch, NCell, NTrial);

for Tr = 1:NTrial
    % Rows of F_NeuCorr belonging to this trial (trials are concatenated).
    RowStart = (Tr-1)*FramesPerTrial + 1;
    TrialTrace = FNeuCorr(RowStart : RowStart+FramesPerTrial-1, :);  % [FramesPerTrial x NCell]

    OnsetIdx = TrialInfo(Tr).OnsetOutputIndex;     % onset frame within this trial

    % Source frame indices (within trial) that map onto the epoch grid.
    EpochOffsets = (1:NFrameEpoch) - AlignFrame;   % e.g. -PreFrames..+PostFrames
    SrcIdx       = OnsetIdx + EpochOffsets;         % onset-aligned source frames

    InBounds = SrcIdx >= 1 & SrcIdx <= FramesPerTrial;

    % Baseline F0 (per cell): mean over the F0 window frames of this trial.
    F0Idx = OnsetIdx + F0FrameOffset;
    F0Idx = F0Idx(F0Idx >= 1 & F0Idx <= FramesPerTrial);
    F0    = mean(TrialTrace(F0Idx, :), 1);          % [1 x NCell]

    % dF/F0 (%) for the aligned, in-bounds frames.
    EpochTrace = nan(NFrameEpoch, NCell);
    EpochTrace(InBounds, :) = TrialTrace(SrcIdx(InBounds), :);
    AllDff(:, :, Tr) = 100 * (EpochTrace - F0) ./ F0;
end

%% ===================== SPLIT BY PHOTOSTIM TARGET ========================
PhotoCodeAll = double(TrialTable.PhotoStimCode);   % 0..8 per trial
StimCodeAll  = double(TrialTable.StimCode);        % 0..4 per trial

% Sensory cue codes and labels (0 = blank, excluded from cue-split outputs).
StimCodes = [1 2 3 4];
StimNames = {'Vgo', 'Vng', 'Ago', 'Ang'};

GroupCodes = 0:8;                                   % NoPhoto + Target1..8
TrialData  = struct('GroupName', {}, 'PhotoCode', {}, 'TrialIndex', {}, ...
                    'StimCode', {}, 'DFF', {}, 'NTrial', {}, 'ByStim', {});

for g = 1:numel(GroupCodes)
    Code = GroupCodes(g);
    Sel  = find(PhotoCodeAll == Code);

    if Code == 0
        GroupName = 'NoPhoto';
    else
        GroupName = sprintf('Target%d', Code);
    end

    TrialData(g).GroupName  = GroupName;
    TrialData(g).PhotoCode  = Code;
    TrialData(g).TrialIndex = Sel(:)';
    TrialData(g).StimCode   = StimCodeAll(Sel)';
    TrialData(g).DFF        = AllDff(:, :, Sel);     % [NFrameEpoch x NCell x nSel]
    TrialData(g).NTrial     = numel(Sel);

    % --- Further split this photostim group by sensory cue (Vgo/Vng/Ago/Ang).
    ByStim = struct('StimName', {}, 'StimCode', {}, 'TrialIndex', {}, ...
                    'DFF', {}, 'NTrial', {});
    for s = 1:numel(StimCodes)
        SubSel = find(PhotoCodeAll == Code & StimCodeAll == StimCodes(s));
        ByStim(s).StimName   = StimNames{s};
        ByStim(s).StimCode   = StimCodes(s);
        ByStim(s).TrialIndex = SubSel(:)';
        ByStim(s).DFF        = AllDff(:, :, SubSel);
        ByStim(s).NTrial     = numel(SubSel);
    end
    TrialData(g).ByStim = ByStim;
end

%% ===================== SPLIT BY STIM CODE (ALL TRIALS) ==================
% StimData splits every trial by sensory cue only (photostim ignored).
StimData = struct('StimName', {}, 'StimCode', {}, 'TrialIndex', {}, ...
                  'PhotoCode', {}, 'DFF', {}, 'NTrial', {});
for s = 1:numel(StimCodes)
    Sel = find(StimCodeAll == StimCodes(s));
    StimData(s).StimName   = StimNames{s};
    StimData(s).StimCode   = StimCodes(s);
    StimData(s).TrialIndex = Sel(:)';
    StimData(s).PhotoCode  = PhotoCodeAll(Sel)';
    StimData(s).DFF        = AllDff(:, :, Sel);
    StimData(s).NTrial     = numel(Sel);
end

%% ===================== RESPONSE AMPLITUDE ==============================
% Per-trial, per-cell amplitude = mean(response window) - mean(baseline window).
% Returns [NCell x nTrial] for a [NFrameEpoch x NCell x nTrial] dF/F0 block.
ComputeAmp = @(Dff) ( squeeze(mean(Dff(ResponseFrames, :, :), 1, 'omitnan')) ...
                    - squeeze(mean(Dff(BaselineFrames, :, :), 1, 'omitnan')) );

% Attach RespAmp to each photostim group, its cue sub-groups, and StimData.
for g = 1:numel(TrialData)
    TrialData(g).RespAmp = ComputeAmp(TrialData(g).DFF);          % [NCell x nTrial]
    for s = 1:numel(TrialData(g).ByStim)
        TrialData(g).ByStim(s).RespAmp = ComputeAmp(TrialData(g).ByStim(s).DFF);
    end
end
for s = 1:numel(StimData)
    StimData(s).RespAmp = ComputeAmp(StimData(s).DFF);            % [NCell x nTrial]
end

%% ===================== H : CELL-TYPE LABELS (NO PHOTOSTIM) =============
% H labels each cell as excited (+1), suppressed (-1), or unmodulated (0) for
% each sensory cue, using NO-PHOTOSTIM trials only. NoPhoto is TrialData(1).
H        = zeros(numel(StimCodes), NCell);   % [4 cues x NCell]
HMedAmp  = nan(numel(StimCodes), NCell);     % median amplitude per cue/cell

NoPhoto = TrialData(1);
for s = 1:numel(StimCodes)
    Amp = NoPhoto.ByStim(s).RespAmp;         % [NCell x nTrial]
    for iCell = 1:NCell
        CellAmp = Amp(iCell, :)';            % column vector, one value per trial
        CellAmp = CellAmp(~isnan(CellAmp));
        HMedAmp(s, iCell) = median(CellAmp);

        if numel(CellAmp) < 3                % too few trials to test
            H(s, iCell) = 0;
            continue;
        end

        % Normality decides the test: swtest == 0 -> normal -> ttest;
        % swtest == 1 -> non-normal -> signrank. (swtest must be on the path.)
        IsNonNormal = swtest(CellAmp);
        if IsNonNormal == 0
            [~, PVal] = ttest(CellAmp);
        elseif IsNonNormal == 1
            PVal = signrank(CellAmp);
        else
            error('swtest returned an unexpected value.');
        end

        if PVal >= PThresh
            H(s, iCell) = 0;
        elseif median(CellAmp) > 0
            H(s, iCell) = 1;
        elseif median(CellAmp) < 0
            H(s, iCell) = -1;
        end
    end
end

%% ===================== BOOKKEEPING STRUCTS ==============================
EpochInfo = struct( ...
    'ImagingRateHz', ImgHz, ...
    'FramesPerTrial', FramesPerTrial, ...
    'NCell', NCell, ...
    'PreFrames', PreFrames, ...
    'PostFrames', PostFrames, ...
    'NFrameEpoch', NFrameEpoch, ...
    'AlignFrame', AlignFrame, ...
    'TimeVectorSec', TimeVectorSec, ...
    'F0FrameOffset', F0FrameOffset, ...
    'BaselineFrames', BaselineFrames, ...
    'ResponseFrames', ResponseFrames);

CellInfo = struct( ...
    'GoodIndexMatlab',   IsRed(1, :), ...
    'GoodIndexSuite2p',  IsRed(1, :) - 1, ...
    'IsPV',              IsRed(2, :), ...
    'PhotoTarget',       IsRed(3, :), ...
    'Position',          Position, ...        % [NCell x 2] pixel x,y
    'UmPerPixel',        655/512);            % FOV 655 um over 512 px

%% ===================== CLASSIFY CELL TYPES =============================
% Classify cells into response-type bins from H (no-photostim labels only).
% All cells, then PV cells only.
[NCellType,    ~, ~, ~] = ClassifyCellType(H);
[NCellType_PV, ~,           ~,            ~]  = ClassifyCellType(H(:, CellInfo.IsPV == 1));

%% ===================== SAVE =============================================
save([Name OutputFile], 'TrialData', 'StimData', 'H', 'HMedAmp', ...
     'NCellType', 'NCellType_PV', ...
     'EpochInfo', 'CellInfo', '-v7.3');

fprintf('Saved %s\n', [Name OutputFile]);
fprintf('  %d trials -> %d photostim groups; epoch = %d frames (onset at frame %d).\n', ...
    NTrial, numel(TrialData), NFrameEpoch, AlignFrame);
for g = 1:numel(TrialData)
    fprintf('    %-8s : %3d trials  [', TrialData(g).GroupName, TrialData(g).NTrial);
    for s = 1:numel(StimNames)
        fprintf('%s %d  ', StimNames{s}, TrialData(g).ByStim(s).NTrial);
    end
    fprintf(']\n');
end
fprintf('  By StimCode (all trials):\n');
for s = 1:numel(StimData)
    fprintf('    %-4s : %3d trials\n', StimData(s).StimName, StimData(s).NTrial);
end
fprintf('  H labels from no-photostim trials (excited / suppressed / none):\n');
for s = 1:numel(StimCodes)
    fprintf('    %-4s : +1 %3d   -1 %3d   0 %3d\n', StimNames{s}, ...
        sum(H(s,:)==1), sum(H(s,:)==-1), sum(H(s,:)==0));
end
%% ===================== LOCAL FUNCTION ==================================
function [NCellType, NCellIncDec, CellTypeList, IncDecList] = ClassifyCellType(H)
% Classify cells into response-type categories from per-cue labels (H).
%   H : [4 x NCell] labels (+1 increase, -1 decrease, 0 none); rows = Vgo,Vng,Ago,Ang.
% Outputs:
%   NCellIncDec : [3 x 1] (increasing >=1 / decreasing-only / none).
%   NCellType   : [10 x 1] sub-types. Rows 1-9 are mutually exclusive increasing
%                 sub-types; row 10 = NOT-increasing cells (decreasing-only + none),
%                 so sum(NCellType) == NCell.
%   CellTypeList: struct of cell-index lists per sub-type.
%   IncDecList  : [3 x 1] cell of index lists (inc / dec / none).

% --- Validate input ------------------------------------------------------
assert(size(H,1) == 4, 'H must have 4 rows (Vgo, Vng, Ago, Ang); got %d.', size(H,1));
NCell = size(H, 2);

% --- Top-level split (inc / dec / none) ---------------------------------
IncDecList = cell(3,1);
IncDecList{3,1} = find(sum(abs(H),1) == 0);               % none
IncDecList{1,1} = find(sum(H == 1, 1) > 0);               % >=1 increase
IncDecList{2,1} = setxor(1:NCell, [IncDecList{1,1}(:); IncDecList{3,1}(:)]');  % dec-only

NCellIncDec = zeros(3,1);
for iBin = 1:3
    NCellIncDec(iBin,1) = numel(IncDecList{iBin});
end

% --- Sub-type the increasing cells --------------------------------------
IncCells = IncDecList{1};            % indices of increasing cells
HSort    = H(:, IncCells);           % [4 x nInc] labels for increasing cells
Dir      = 1;                        % classify by INCREASES

% Single unisensory-only.
ListVgo = IncCells(HSort(1,:)==Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListVng = IncCells(HSort(2,:)==Dir & HSort(1,:)~=Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListAgo = IncCells(HSort(3,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir & HSort(4,:)~=Dir);
ListAng = IncCells(HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir);

% Both visual or both auditory.
ListVBoth = IncCells(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)~=Dir & HSort(4,:)~=Dir);
ListABoth = IncCells(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(2,:)~=Dir);

% Cross-modal pairs (one V + one A).
ListVgoAgo = IncCells(HSort(1,:)==Dir & HSort(3,:)==Dir & HSort(2,:)~=Dir & HSort(4,:)~=Dir);
ListVngAng = IncCells(HSort(2,:)==Dir & HSort(4,:)==Dir & HSort(1,:)~=Dir & HSort(3,:)~=Dir);
ListVgoAng = IncCells(HSort(1,:)==Dir & HSort(4,:)==Dir & HSort(2,:)~=Dir & HSort(3,:)~=Dir);
ListVngAgo = IncCells(HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(1,:)~=Dir & HSort(4,:)~=Dir);

% Both Vs + one A; both As + one V.
ListV_Ago = IncCells(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(4,:)~=Dir);
ListV_Ang = IncCells(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(4,:)==Dir & HSort(3,:)~=Dir);
ListA_Vgo = IncCells(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(1,:)==Dir & HSort(2,:)~=Dir);
ListA_Vng = IncCells(HSort(3,:)==Dir & HSort(4,:)==Dir & HSort(2,:)==Dir & HSort(1,:)~=Dir);

% Responsive to all four unisensory cues.
ListAll = IncCells(HSort(1,:)==Dir & HSort(2,:)==Dir & HSort(3,:)==Dir & HSort(4,:)==Dir);

% --- Counts -------------------------------------------------------------
% Rows 1-9: mutually exclusive increasing sub-types.
% Row 10  : cells that are NOT increasing (decreasing-only + none).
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
NCellType(10,1)  = numel(IncDecList{3}) + numel(IncDecList{2});  % not increasing

% Partition check: rows 1-9 must cover all increasing cells; total must be NCell.
assert(sum(NCellType(1:9)) == numel(IncCells), ...
    'Increasing sub-types (%d) do not cover all increasing cells (%d).', ...
    sum(NCellType(1:9)), numel(IncCells));
assert(sum(NCellType) == NCell, ...
    'Cell-type counts (%d) do not sum to NCell (%d).', sum(NCellType), NCell);

% --- Pack cell-index lists ----------------------------------------------
CellTypeList = struct( ...
    'Vgo', ListVgo, 'Vng', ListVng, 'VBoth', ListVBoth, ...
    'Ago', ListAgo, 'Ang', ListAng, 'ABoth', ListABoth, ...
    'VgoAgo', ListVgoAgo, 'VngAng', ListVngAng, ...
    'VgoAng', ListVgoAng, 'VngAgo', ListVngAgo, ...
    'V_Ago', ListV_Ago, 'V_Ang', ListV_Ang, ...
    'A_Vgo', ListA_Vgo, 'A_Vng', ListA_Vng, ...
    'All', ListAll, ...
    'NotInc', sort([IncDecList{2}(:); IncDecList{3}(:)])');

end