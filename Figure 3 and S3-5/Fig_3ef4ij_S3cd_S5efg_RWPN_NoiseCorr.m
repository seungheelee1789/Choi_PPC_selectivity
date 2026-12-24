%% =====================================================================
%  FIGURE 3e, 3f  |  FIGURE 4i, 4j  |  FIGURE S3c, S3d  |  FIGURE S5e-g
%
%  Pre-stimulus noise correlation and outcome-period activity
%  correlation between PV and excitatory cells, matched against
%  mismatched go/no-go preference.
%
%  WHICH OUTPUT GOES WHERE
%    NC_MatchCorr_Median.svg          Fig 3e  I(A)-E(V) ;  Fig S5e  I(A)-E(V)
%    NC_MatchCorr_Mirror_Median.svg   Fig 3e  I(V)-E(A) ;  Fig S5e  I(V)-E(A)
%    NC_MatchCorr_IV-EV_Median.svg    Fig S3c I(V)-E(V) ;  Fig S5f  I(V)-E(V)
%    NC_MatchCorr_IA-EA_Median.svg    Fig S3d I(A)-E(A) ;  Fig S5g  I(A)-E(A)
%    MatchCorr_Median.svg             Fig 4i  I(A)-E(V)
%    MatchCorr_Mirror_Median.svg      Fig 4i  I(V)-E(A)
%
%    Fig 3f and Fig 4j are the 2 x 2 correlation matrices. They are not
%    drawn by this code: the four per-pairing medians they show are
%    PRINTED to the console (one line per pairing per outcome) and the
%    matrices were assembled from those numbers.
%
%  THE FOUR SCHEMES, all PV (red) against excitatory (non-red):
%    main          A-PV x V-Exc   I(A)-E(V)
%    mirror        V-PV x A-Exc   I(V)-E(A)
%    same-mod M=1  A-PV x A-Exc   I(A)-E(A)
%    same-mod M=2  V-PV x V-Exc   I(V)-E(V)
%  Matched   = PV-go x Exc-go  +  PV-nogo x Exc-nogo
%  Mismatched= PV-go x Exc-nogo +  PV-nogo x Exc-go
%  All four use the same 3D distance gate and the same pairing rule.
%
%  NOT PRODUCED HERE. The E-E and I-I bar groups of Fig 3e, S3c, S3d and
%  S5e-g, and the example pair traces of Fig 3d and Fig 4h, come from
%  other code and are not part of this deposit.
%
%  COHORTS. The script runs once per data folder, so naive, early-
%  training and expert each come from their own run; the figures are
%  assembled from those runs.
%
%  TWO BLOCKS. Block 1 scans the per-session .mat files and writes
%  "Collected Data <Area>.mat". Block 2 runs in the Result folder,
%  loads that file and draws everything. Run Block 1 once per cohort.
%
%  Two further outputs, FBResp_8Groups_Median.svg and
%  RWPN_RespFraction_Stacked.svg, are not used in any published figure.
%% =====================================================================

% =====================================================================
%  RWPN_NoiseCorr_ByCue_PVLearning.m
%
%
%  PURPOSE
%     Time-coarse correlation analysis of feedback-period responses,
%     with trial-by-trial concatenated matrices SEPARATED BY OUTCOME.
%
%     Behaviorally, reward (RW) follows Go cues only and punishment (PN)
%     follows No-go cues only. This version MERGES stimulus type within
%     each outcome, so there are exactly two feedback matrices:
%        Reward (RW)     = Vgo hit  + Ago hit   (trials stacked together)
%        Punishment (PN) = Vng FA   + Ang FA    (trials stacked together)
%     For each outcome, trials of BOTH modalities are concatenated along
%     the trial (row) axis into a single matrix, and the cross-group
%     Pearson correlation is computed once within that outcome.
%
%     This version ALSO computes a STIMULUS-PERIOD correlation (SC) over
%     the stimulus window (SCStimTime). It is built like the feedback
%     correlation, but uses NO-LICK TRIALS ONLY: single-trial bins of the
%     four unisensory cues on their no-lick outcome (Vgo miss, Vng CR,
%     Ago miss, Ang CR) are baseline-subtracted and STACKED along the
%     trial axis into one matrix, then correlated (single-trial /
%     noise-style correlation over the stimulus epoch).
%
%     It ALSO reports feedback-evoked amplitude per subgroup
%     (Red-Ago, Red-Ang, nonRed-Vgo, nonRed-Vng): post 0-1 s minus
%     pre -0.5-0 s relative to feedback onset.
%
%     per-cell REWARD / PUNISHMENT RESPONSIVENESS classification.
%     Every cell is tested (per-cell signed-rank on its single-trial
%     feedback amplitudes) and labelled significantly increased (+1),
%     decreased (-1), or non-responsive (0) for reward and for punishment.
%     Results are tabulated and plotted across the SAME 8 cell groups as
%     the RW/PN feedback bar graph (Vgo/Vng/Ago/Ang x Exc/PV), as the
%     percentage of cells increased / decreased / non-responsive.
%
%  REQUIRED INPUT FILES
%     Block 1 runs in the directory holding the per-session merged *.mat
%     files (one per imaging session). Each *.mat must contain:
%        F_RWPN  - {row,col} cells, 3D arrays [TimeBins x Cells x Trials]
%                  row = modality (1 visual, 2 auditory)
%                  col = cue+outcome (1 Go hit=reward, 4 No-go FA=punishment;
%                        cols 2/3 are miss / correct-rejection, no feedback)
%        F_Task  - task-period responses (used for SC/NC and H test)
%        nPSTH, ImgHz, Pre  - PSTH frame counts, imaging rate, pre window
%        Position, CellSpatialInfo, FilteredCell, RedIdx, Mask
%        (V1: TargetArea = 3 keeps all cells; PPC/V2AM use Mask sorting)
%     Block 2 runs in the "Result <Area>/Task Result" folder and loads
%     the "Collected Data <Area>.mat" written by Block 1.
%
%  EXPECTED OUTPUTS
%     Block 1 (saved into "Collected Data <Area>.mat"):
%        F_ConcatByOutcome_PerSession {nSession x 1} of {1 x 2} cells
%           one matrix per outcome (RW, PN); RW stacks Vgo-hit + Ago-hit
%           trials, PN stacks Vng-FA + Ang-FA trials.
%           inner matrix: [(TimeBins*Trials) x Cells], baseline-subtracted
%        OutcomeRowsCols  per-outcome list of (row,col) cells pooled
%        MergedPlane [nCellTotal x 1]  plane (z) index per cell, aligned to MergedPosition (for 3D pair distances)
%        MergedTaskH        [4 x nCellTotal]  -1/0/+1 responsiveness sign
%        MergedTaskPVal     [4 x nCellTotal]  p-value behind each H decision
%                           (NaN where H was not evaluated)
%        MergedTaskTestType [4 x nCellTotal]  1 = ttest, 2 = signrank
%        MergedTaskCueMedAmp [4 x nCellTotal]  trial-median response
%           amplitude per unisensory cue (rows: 1 Vgo, 2 Vng, 3 Ago, 4 Ang),
%           pooling correct+incorrect trials; NaN where the cue is absent
%        MergedRWPNAmp {row,col}  per-cell feedback-evoked amplitude
%                           (post 0-1 s minus pre -0.5-0 s); used by Block 2
%        MergedRWPNIndAmp {row,col}  per-cell, per-trial feedback amplitudes
%                           (cell array, one {1 x nTrial} column vector per
%                           cell); used by Block 2 for per-cell signrank
%                           responsiveness classification
%        SC_StimConcat {nSession x 1}  stimulus-period (SCStimTime)
%                           single-trial concatenated correlation matrix
%                           per session (4 unisensory cues stacked)
%        SC_NoLickTrialCount [nSession x 4]  no-lick trial count per cue
%                           (Vgo-miss Vng-CR Ago-miss Ang-CR); a warning
%                           is printed when any cue has < 10 trials
%        NCellPerSession [nSession x 1]  #cells per session
%        RWPNCorrTime  post-feedback window (s)
%        SCStimTime    stimulus-period SC window (s)

%     Block 2:
%        Pairs are restricted to PV x Exc within MaxPairDist (3D Euclidean,
%        in-plane XY in um + 30 um/plane z gap; default 150 um).
%        PairCorr_ByOutcome {nPair x nOutcome} pooled Pearson r vectors
%        SubGroupCounts [nSession x 4] cells per subgroup
%                       (AgoRed AngRed VgoNonRed VngNonRed); prints a
%                       diagnostic showing pair count = nPV x nExc per outcome
%        FBEvokedAmp_ByGroup {2 x 4} pooled per-cell feedback-evoked
%                       amplitudes; rows = outcome (1 RW, 2 PN),
%                       cols = group (AgoRed AngRed VgoNonRed VngNonRed).
%                       Each outcome merged across modality: RW = mean of
%                       Vgo & Ago reward, PN = mean of Vng & Ang punish.
%                       PVal_FBEvoked [2 x 4] signrank p-values (vs 0);
%                       PVal_RWvsPN [1 x 4] paired signrank (RW vs PN);
%                       printed summary tables (no plot)
%        Printed summary table (per comparison x outcome: n, median, mean)
%        MatchCorr_ByOutcome {2 x nOutcome} matched/mismatched pooled r vectors
%        PVal_VsZero_Match [2 x nOutcome] signrank p-values; single bar
%        plot "MatchCorr_Median.svg" (median +/- SEM, 4 bars =
%        Matched/Mismatched x RW/PN; matched = same PV/Exc go-no/go pref)
%        MatchCorr_Mirror_ByOutcome {2 x nOutcome} mirror comparison
%        (V-PV = visual-pref red x A-nonPV = auditory-pref non-red),
%        matched/mismatched pooled r; PVal_VsZero_MatchMirror [2 x nOutcome]
%        signrank p-values; bar plot "MatchCorr_Mirror_Median.svg"
%        NCMatchCorr {2 x 1} / NCMatchCorr_Mirror {2 x 1} task-period
%        NOISE correlation (NC_TaskConcat, pre-stimulus single-trial
%        residuals), matched/mismatched pooled r (no RW/PN split);
%        PVal_VsZero_NC [2 x 1] and PVal_VsZero_NC_Mirror [2 x 1] signrank
%        p-values; bar plots "NC_MatchCorr_Median.svg" and
%        "NC_MatchCorr_Mirror_Median.svg" (median +/- SEM, 2 bars each)
%        CellTypeId [1 x nCellTotal] 10-way unisensory response-profile
%        class per cell (H==+1 responsive); nCell_PV / nCell_NonPV
%        [10 x 1] counts per type (row per type), printed as a table
%        RW/PN feedback responses across 8 cell groups (Vgo/Vng/Ago/Ang x
%        Exc/PV), per-cell amplitude = median over trials of (post 0-1 s -
%        pre -0.5-0 s); bar = median across cells +/- SEM, signrank vs 0;
%        "FBResp_8Groups_Median.svg"
%        RW/PN RESPONSIVENESS across the SAME 8 cell groups: per-cell
%        signrank on single-trial feedback amplitudes labels each cell
%        increased / decreased / non-responsive for RW and PN. Outputs:
%        RWPN_RespSign [2 x nCell] (-1/0/+1, row 1 RW row 2 PN),
%        RWPN_RespPVal [2 x nCell] per-cell p-values, RWPN_RespFraction
%        struct of percentages; printed table + one merged stacked bar
%        plot "RWPN_RespFraction_Stacked.svg" (8 groups x 2 stacked bars =
%        RW & PN, each stacking % increased/decreased/non-responsive)
%        SAME-MODALITY PV x Exc comparisons, in addition to the main
%        I(A)-E(V) scheme and the I(V)-E(A) mirror:
%           scheme 1 = I(A)-E(A) : A-PV (Ago/Ang red) x A-Exc (Ago/Ang non-red)
%           scheme 2 = I(V)-E(V) : V-PV (Vgo/Vng red) x V-Exc (Vgo/Vng non-red)
%        Same 3D distance gate, same Pairings / matched-mismatched rule
%        (matched = same go/no-go preference). Outputs (3rd index = scheme):
%           PairCorr_SameMod_ByOutcome {nPair x nOutcome x 2}
%           PairNC_SameMod_ByPair      {nPair x 2}
%           MatchCorr_SameMod_ByOutcome {2 x nOutcome x 2},
%              PVal_VsZero_Match_SameMod [2 x nOutcome x 2]
%           NCMatchCorr_SameMod {2 x 2}, PVal_VsZero_NC_SameMod [2 x 2]
%        Figures: "MatchCorr_IA-EA_Median.svg", "MatchCorr_IV-EV_Median.svg",
%                 "NC_MatchCorr_IA-EA_Median.svg", "NC_MatchCorr_IV-EV_Median.svg"
%
%  OUTCOME INDEX CONVENTION
%        1 = Reward (RW)      = Vgo hit + Ago hit
%        2 = Punishment (PN)  = Vng FA  + Ang FA
% =====================================================================

clear variables; close all; clc;

% ---------------------------------------------------------------------
%  Analysis parameters
% ---------------------------------------------------------------------
RWPNCorrTime = [0 2];                          % post-feedback window (s)
SCStimTime   = [0 1];                          % stimulus-period SC window (s)

TargetArea = 3;                                % 1 = PPC; 2 = V2AM; 3 = V1
AreaName   = {'PPC', 'V2AM', 'V1'};

ExcludeNearBoundary = 0;
UmPerPixel          = 666 / 512;
BoundaryUm          = 40;

MaxPairDist  = 150;                             % um, 3D Euclidean threshold
FovUm        = 666;                             % um covered by the FOV
FovPixels    = 512;                             % pixels across the FOV
PlaneGapUm   = 30;                              % um between adjacent planes

CorrTime         = [-2 0];                     % task-period correlation window (s)
NoiseLevelTime   = [-2 0];
PerctileForNoise = 10;

Pre          = 0.5;
AmpPostStart = 0;
Post         = 1;
PThresh      = 0.05;

% ---- outcome / (row,col) pairing (stimulus type MERGED within outcome) ----
%   In F_RWPN, the ROW is modality and the COLUMN is cue+outcome:
%     row 1 = visual, row 2 = auditory
%     col 1 = Go hit (reward), col 4 = No-go false alarm (punishment)
%   Each OUTCOME pools two (row,col) cells, stacking their trials:
%        Reward (RW)     -> {1,1} Vgo hit  +  {2,1} Ago hit
%        Punishment (PN) -> {1,4} Vng FA   +  {2,4} Ang FA
%   Error trials (miss / correct-rejection) carry no feedback and live in
%   cols 2/3, so they are excluded automatically.
OutcomeRowsCols = { [1 1; 2 1], ...            % 1 = Reward     (Vgo hit + Ago hit)
                    [1 4; 2 4] };              % 2 = Punishment (Vng FA  + Ang FA)
OutcomeLabels   = {'Reward (RW)', 'Punishment (PN)'};
nOutcome        = numel(OutcomeRowsCols);


% ---------------------------------------------------------------------
%  Accumulators (merged across sessions)
% ---------------------------------------------------------------------
MergedNoiseLevel_TaskAvg  = [];
MergedNoiseLevel_TaskMed  = [];
MergedNoiseLevel_TaskPerc = [];

MergedPosition = [];
MergedPlane    = [];                            % plane (z) index per cell, in MergedPosition order
MergedROI      = [];
MergedTaskH    = [];
MergedTaskPVal     = [];                        % p-value used for each H decision
MergedTaskTestType = [];                        % 1 = ttest, 2 = signrank
% Representative (trial-median) unisensory response amplitude per cell.
%   [4 x nCellTotal], same 4-row cue convention as MergedTaskH:
%     row 1 = Vgo, row 2 = Vng, row 3 = Ago, row 4 = Ang.
%   Value = median over that cue's pooled CORRECT+INCORRECT trials of the
%   per-trial (post - pre) amplitude, i.e. the same Amp vector the
%   responsiveness (H) test uses. NaN where the cue is absent in a session.
MergedTaskCueMedAmp = [];
Red            = [];

for X = 1:5
    for Y = 1:4
        MergedTaskF{X, Y}      = [];
        MergedRWPNF{X, Y}      = [];
        MergedTaskAmp{X, Y}    = [];
        MergedTaskIndAmp{X, Y} = [];
        MergedRWPNAmp{X, Y}    = [];
        MergedRWPNIndAmp{X, Y} = [];            % per-cell, per-trial feedback amplitudes
    end
end

% Example data: set one cohort per run ("01 Early-training Data" or "02 Expert-task Data")
Cohort  = "01 Early-training Data";
CodeDir = fileparts(mfilename("fullpath"));
cd(fullfile(CodeDir, "Example Data", Cohort));
Mat = dir('*.mat');

% ---------------------------------------------------------------------
%  Common PSTH length across sessions
%     ImgHz differs slightly between some sessions, so nPSTH can be one
%     frame longer/shorter. Every analysis WITHIN a session still uses that
%     session's own nPSTH / ImgHz. Only the trial-averaged traces that are
%     concatenated ACROSS sessions (MergedTaskF, MergedRWPNF) are cut to
%     the smallest pre / post length, aligned on event onset (bin nPSTH(1)):
%        kept bins = nPSTH(1) - MinPSTH(1) + 1 : nPSTH(1) + MinPSTH(2)
% ---------------------------------------------------------------------
MinPSTH = [Inf Inf];                            % [pre post] frames
for MatIdx = 1:numel(Mat)
    Tmp     = load(Mat(MatIdx).name, 'nPSTH');
    MinPSTH = min(MinPSTH, reshape(Tmp.nPSTH(1:2), 1, 2));
end
clear Tmp
fprintf('Common PSTH length: pre = %d, post = %d frames\n', MinPSTH);

TaskTarget = [1 1; 1 3; 2 1; 2 3; 3 1; 3 3; 5 1; 5 3; 4 1; 4 2; 4 3; 4 4];

% =====================================================================
%  BLOCK 1 : per-session build (one matrix per OUTCOME, stimulus merged)
% =====================================================================
for MatIdx = 1:numel(Mat)
    MatIdx

    load(Mat(MatIdx).name);

    % ---- time bins for the feedback correlation window and its baseline ----
    nRWPNCorr   = round(RWPNCorrTime .* ImgHz);
    BinRWPNCorr = nPSTH(1) + 1 + nRWPNCorr(1) : nPSTH(1) + nRWPNCorr(2);
    BinRWPNBase = nPSTH(1) - round(Pre * ImgHz) + 1 : nPSTH(1);   % pre-feedback baseline

    % ---- time bins for the stimulus-period correlation (SCStimTime) ----
    nSCStim   = round(SCStimTime .* ImgHz);
    BinSCStim = nPSTH(1) + 1 + nSCStim(1) : nPSTH(1) + nSCStim(2);

    FToBeUsed2 = F_Task;                        % task-period responses
    FToBeUsed3 = F_RWPN;                         % feedback (reward/punishment) responses

    % ---- region sorting (PPC / V2AM use Mask; V1 keeps all cells) ----
    if TargetArea < 3
        clearvars Region;
        if ExcludeNearBoundary == 1
            disp('removing cells near the boundary');
            Mask = NoBoundaryMask(Mask, BoundaryUm, UmPerPixel);
        end
        for I = 1:numel(Position)
            for J = 1:size(Position{I}, 1)
                Region{1, I}(J, 1) = Mask(Position{I}(J, 1), Position{I}(J, 2));
            end
            SortedCell{I} = find(Region{I} == TargetArea);

            for II = 1:4
                for JJ = 1:4
                    if ~isempty(FToBeUsed2{I}{II, JJ})
                        InputF2{I}{II, JJ} = FToBeUsed2{I}{II, JJ}(:, SortedCell{I}, :);
                    else
                        InputF2{I}{II, JJ} = [];
                    end
                    if ~isempty(FToBeUsed3{I}{II, JJ})
                        InputF3{I}{II, JJ} = FToBeUsed3{I}{II, JJ}(:, SortedCell{I}, :);
                    else
                        InputF3{I}{II, JJ} = [];
                    end
                end
            end

            MergedPosition = cat(1, MergedPosition, Position{I}(SortedCell{I}, :));
            MergedPlane    = cat(1, MergedPlane, repmat(I, numel(SortedCell{I}), 1));
            MergedROI      = cat(1, MergedROI, single(CellSpatialInfo{I}(SortedCell{I}, :, :)));
        end
    else
        InputF2 = FToBeUsed2;
        InputF3 = FToBeUsed3;
        for I = 1:numel(Position)
            MergedPosition = cat(1, MergedPosition, Position{I});
            MergedPlane    = cat(1, MergedPlane, repmat(I, size(Position{I}, 1), 1));
            MergedROI      = cat(1, MergedROI, single(CellSpatialInfo{I}));
        end
    end

    % ---- per-plane cell counts and red-cell flags ----
    for I = 1:3
        nPlaneCell(I) = size(InputF2{I}{1, 1}, 2);
        Red = cat(2, Red, ismember(FilteredCell{I}, RedIdx{I}));
    end

    % ---- concatenate planes into whole-session response cells ----
    for X = 1:5
        for Y = 1:4
            WholeTaskF{X, Y} = [];
            WholeRWPNF{X, Y} = [];
        end
    end

    ImgHz = ImgHz(1);

    % ---- session bins kept for cross-session merged traces (see MinPSTH) ----
    CommonBins  = nPSTH(1) - MinPSTH(1) + 1 : nPSTH(1) + MinPSTH(2);
    nCommonBins = numel(CommonBins);
    if any(reshape(nPSTH(1:2), 1, 2) ~= MinPSTH)
        fprintf('Session %d: nPSTH = [%d %d] -> trimmed to [%d %d] for merged traces\n', ...
            MatIdx, nPSTH(1), nPSTH(2), MinPSTH);
    end

    for K = 1:numel(InputF2)
        for X = 1:4
            for Y = 1:4
                WholeTaskF{X, Y} = cat(2, WholeTaskF{X, Y}, InputF2{K}{X, Y});
                WholeRWPNF{X, Y} = cat(2, WholeRWPNF{X, Y}, InputF3{K}{X, Y});
            end
        end
    end
    WholeTaskF{5, 1} = cat(2, WholeTaskF{5, 1}, cat(3, WholeTaskF{4, 1}, WholeTaskF{4, 2}));
    WholeTaskF{5, 3} = cat(2, WholeTaskF{5, 3}, cat(3, WholeTaskF{4, 3}, WholeTaskF{4, 4}));
    for I = 1:3
        WholeRWPNF{5, 1} = cat(3, WholeRWPNF{5, 1}, WholeRWPNF{I, 1});
        WholeRWPNF{5, 4} = cat(3, WholeRWPNF{5, 4}, WholeRWPNF{I, 4});
    end

    % -----------------------------------------------------------------
    %  Per-OUTCOME feedback concatenation (stimulus type MERGED)
    %     Reward (RW)     pools {1,1} Vgo hit + {2,1} Ago hit
    %     Punishment (PN) pools {1,4} Vng FA  + {2,4} Ang FA
    %  Trials of both modalities are stacked along rows, so the resulting
    %  matrix mixes Vgo-hit and Ago-hit trials (RW) into one correlation.
    %  Error trials (miss / correct-rejection) live in cols 2/3 and are
    %  excluded automatically. Baseline-subtracted, trials stacked on rows.
    % -----------------------------------------------------------------
    ConcatByOutcome = cell(1, nOutcome);

    for OutIdx = 1:nOutcome
        RowColList = OutcomeRowsCols{OutIdx};   % [nStim x 2] list of (row,col)
        for P = 1:size(RowColList, 1)
            R = RowColList(P, 1);               % modality row
            C = RowColList(P, 2);               % cue+outcome column
            Mat3D = WholeRWPNF{R, C};
            if ~isempty(Mat3D)
                for Z = 1:size(Mat3D, 3)
                    Baseline = nanmean(Mat3D(BinRWPNBase, :, Z), 1);
                    ConcatByOutcome{OutIdx} = cat(1, ConcatByOutcome{OutIdx}, ...
                        Mat3D(BinRWPNCorr, :, Z) - Baseline);
                end
            end
        end
    end

    F_ConcatByOutcome_PerSession{MatIdx, 1} = ConcatByOutcome;
    NCellPerSession(MatIdx, 1)              = sum(nPlaneCell);

    % -----------------------------------------------------------------
    %  Task-period NOISE correlation (pre-stimulus, unchanged logic) and
    %  STIMULUS-PERIOD correlation (SCStimTime, single-trial concatenation).
    %
    %  Noise correlation (NC): single-trial residuals (trial minus the
    %  per-condition mean) over the pre-stimulus window CorrTime.
    %
    %  Stimulus-period correlation (SC): built EXACTLY like the feedback
    %  correlation, but over the stimulus window (SCStimTime) and using
    %  NO-LICK TRIALS ONLY. Single-trial bins of the four unisensory cues
    %  on their no-lick outcome (Vgo miss {1,2}, Vng CR {1,3}, Ago miss
    %  {2,2}, Ang CR {2,3}) are baseline-subtracted (pre-stimulus -Pre..0 s)
    %  and STACKED along the trial (row) axis into one [(Bins*Trials) x
    %  nCell] matrix, then corrcoef. This is a single-trial (noise-style)
    %  correlation over the stimulus epoch, NOT a 4-point tuning vector.
    % -----------------------------------------------------------------
    F_ConcatNC   = [];
    F_StimConcat = [];                          % [(Bins*Trials) x nCell] stim window
    F_NoiseLevel = [];

    nCorr       = round(CorrTime .* ImgHz);
    nNoiseLevel = round(NoiseLevelTime .* ImgHz);
    BinCorr       = nPSTH(1) + 1 + nCorr(1)       : nPSTH(1) + nCorr(2);
    BinNoiseLevel = nPSTH(1) + 1 + nNoiseLevel(1) : nPSTH(1) + nNoiseLevel(2);
    BinSCBase     = nPSTH(1) - round(Pre * ImgHz) + 1 : nPSTH(1);   % pre-stimulus baseline

    % ---- noise correlation (pre-stimulus residuals) ----
    for X = 1:4
        for Y = 1:4
            if ~isempty(WholeTaskF{X, Y})
                for Z = 1:size(WholeTaskF{X, Y}, 3)
                    F_ConcatNC = cat(1, F_ConcatNC, ...
                        WholeTaskF{X, Y}(BinCorr, :, Z) - nanmean(WholeTaskF{X, Y}(BinCorr, :, :), 3));
                    F_NoiseLevel = cat(1, F_NoiseLevel, ...
                        WholeTaskF{X, Y}(BinNoiseLevel, :, Z) - nanmean(WholeTaskF{X, Y}(BinNoiseLevel, :, Z), 1));
                end
            end
        end
    end

    % ---- stimulus-period correlation (single-trial bins, 4 cues stacked) ----
    %   NO-LICK TRIALS ONLY: for each unisensory cue, use the no-lick
    %   outcome (Go cue -> miss, No-go cue -> correct rejection), take each
    %   trial's SCStimTime-window bins, subtract that trial's pre-stimulus
    %   baseline, and stack along rows. All four cues feed one matrix.
    %   Column convention in WholeTaskF: col 1 = Go hit (lick),
    %   col 2 = Go miss (no lick), col 3 = No-go CR (no lick),
    %   col 4 = No-go FA (lick). No-lick = cols 2 (Go) and 3 (No-go).
    %        Vgo -> miss {1,2},  Vng -> CR {1,3}
    %        Ago -> miss {2,2},  Ang -> CR {2,3}
    SCStimCues = [1 2; 1 3; 2 2; 2 3];          % Vgo-miss, Vng-CR, Ago-miss, Ang-CR
    SCCueLabels = {'Vgo-miss', 'Vng-CR', 'Ago-miss', 'Ang-CR'};
    SCTrialCount = zeros(1, size(SCStimCues, 1));   % no-lick trials per cue
    for U = 1:size(SCStimCues, 1)
        X = SCStimCues(U, 1);
        Y = SCStimCues(U, 2);
        Mat3D = WholeTaskF{X, Y};
        if ~isempty(Mat3D)
            SCTrialCount(U) = size(Mat3D, 3);       % 3rd dim = trials
            for Z = 1:size(Mat3D, 3)
                Baseline = nanmean(Mat3D(BinSCBase, :, Z), 1);
                F_StimConcat = cat(1, F_StimConcat, ...
                    Mat3D(BinSCStim, :, Z) - Baseline);
            end
        end
    end

    % ---- store counts and warn if any cue has < 10 no-lick trials ----
    %   SC estimates get noisy with few trials, so flag thin conditions.
    SC_NoLickTrialCount(MatIdx, :) = SCTrialCount;   % [nSession x 4]
    LowCue = find(SCTrialCount < 10);
    if ~isempty(LowCue)
        for L = LowCue
            warning(['SC (session %d): only %d no-lick trials for %s ', ...
                     '(< 10) -- stimulus correlation may be unreliable.'], ...
                     MatIdx, SCTrialCount(L), SCCueLabels{L});
        end
    end
    fprintf(['SC session %d no-lick trials [Vgo-miss Vng-CR Ago-miss ', ...
             'Ang-CR] = [%d %d %d %d]\n'], MatIdx, SCTrialCount);

    NC_TaskConcat{MatIdx, 1} = corrcoef(F_ConcatNC);
    SC_StimConcat{MatIdx, 1} = corrcoef(F_StimConcat, 'Rows', 'pairwise');
    NC_TaskConcat{MatIdx}(NC_TaskConcat{MatIdx} == 1) = nan;
    SC_StimConcat{MatIdx}(SC_StimConcat{MatIdx} == 1) = nan;

    Noise      = std(F_NoiseLevel, 0, 1);
    Noise_Perc = prctile(Noise, PerctileForNoise);
    Noise_Med  = median(Noise);
    Noise_Avg  = nanmean(Noise);

    MergedNoiseLevel_TaskPerc = cat(2, MergedNoiseLevel_TaskPerc, zeros(1, size(WholeTaskF{1, 1}, 2)) + Noise_Perc);
    MergedNoiseLevel_TaskMed  = cat(2, MergedNoiseLevel_TaskMed,  zeros(1, size(WholeTaskF{1, 1}, 2)) + Noise_Med);
    MergedNoiseLevel_TaskAvg  = cat(2, MergedNoiseLevel_TaskAvg,  zeros(1, size(WholeTaskF{1, 1}, 2)) + Noise_Avg);

    % -----------------------------------------------------------------
    %  Response amplitude and per-cell responsiveness test (H)
    % -----------------------------------------------------------------
    clearvars TempIndAmp H PVal_TaskH TestType

    % Preallocate so H / p-value / test-type share the same shape.
    %   Rows = TaskTarget entries with X<3 & Y in {1,3} (indices 1..4),
    %   Cols = cells in this session. Unfilled cells: H=0, P=NaN, Type=NaN.
    nHRow             = 4;                       % [1 1; 1 3; 2 1; 2 3]
    nSessionCell      = sum(nPlaneCell);
    H          = zeros(nHRow, nSessionCell);
    PVal_TaskH = nan(nHRow,  nSessionCell);
    TestType   = nan(nHRow,  nSessionCell);
    CueMedAmp  = nan(nHRow,  nSessionCell);      % trial-median amp per cue x cell

    for X = 1:5
        if X < 5
            Loop = 1:4;
        else
            Loop = [1 3];
        end

        for Y = Loop
            if ~isempty(WholeTaskF{X, Y})
                Amp = [];
                for K = 1:size(WholeTaskF{X, Y}, 3)
                    Amp(K, :) = nanmean(WholeTaskF{X, Y}(nPSTH(1) + round(AmpPostStart * ImgHz) + 1 : nPSTH(1) + round(Post * ImgHz), :, K), 1) ...
                              - nanmean(WholeTaskF{X, Y}(nPSTH(1) - round(Pre * ImgHz) + 1 : nPSTH(1), :, K), 1);
                end
                MergedTaskF{X, Y} = cat(2, MergedTaskF{X, Y}, nanmean(WholeTaskF{X, Y}(CommonBins, :, :), 3));

                for J = 1:size(Amp, 2)
                    TempIndAmp{X, Y}{1, J} = Amp(:, J);
                end

                AvgAmp = median(Amp, 1, 'omitnan');
                MergedTaskAmp{X, Y}    = cat(2, MergedTaskAmp{X, Y}, AvgAmp);
                MergedTaskIndAmp{X, Y} = cat(2, MergedTaskIndAmp{X, Y}, TempIndAmp{X, Y});
            else
                MergedTaskF{X, Y}   = cat(2, MergedTaskF{X, Y}, nan(nCommonBins, sum(nPlaneCell)));
                MergedTaskAmp{X, Y} = cat(2, MergedTaskAmp{X, Y}, nan(1, sum(nPlaneCell)));
                for J = 1:sum(nPlaneCell)
                    TempIndAmp{X, Y}{1, J} = [];
                end
                MergedTaskIndAmp{X, Y} = cat(2, MergedTaskIndAmp{X, Y}, TempIndAmp{X, Y});
            end
        end

        for Y = [1 4]
            if ~isempty(WholeRWPNF{X, Y})
                Amp = [];
                for K = 1:size(WholeRWPNF{X, Y}, 3)
                    Amp(K, :) = nanmean(WholeRWPNF{X, Y}(nPSTH(1) + round(AmpPostStart * ImgHz) + 1 : nPSTH(1) + round(Post * ImgHz), :, K), 1) ...
                              - nanmean(WholeRWPNF{X, Y}(nPSTH(1) - round(Pre * ImgHz) + 1 : nPSTH(1), :, K), 1);
                end
                MergedRWPNF{X, Y}   = cat(2, MergedRWPNF{X, Y}, nanmean(WholeRWPNF{X, Y}(CommonBins, :, :), 3));
                MergedRWPNAmp{X, Y} = cat(2, MergedRWPNAmp{X, Y}, median(Amp, 1, 'omitnan'));

                % ---- per-cell, per-trial feedback amplitudes ----
                %   One column vector {nTrial x 1} per cell, stored so
                %   Block 2 can run a per-cell signrank responsiveness test.
                TempRWPNInd = cell(1, size(Amp, 2));
                for J = 1:size(Amp, 2)
                    TempRWPNInd{J} = Amp(:, J);
                end
                MergedRWPNIndAmp{X, Y} = cat(2, MergedRWPNIndAmp{X, Y}, TempRWPNInd);
            else
                MergedRWPNF{X, Y}   = cat(2, MergedRWPNF{X, Y}, nan(nCommonBins, sum(nPlaneCell)));
                MergedRWPNAmp{X, Y} = cat(2, MergedRWPNAmp{X, Y}, nan(1, sum(nPlaneCell)));

                TempRWPNInd = cell(1, sum(nPlaneCell));
                for J = 1:sum(nPlaneCell)
                    TempRWPNInd{J} = [];
                end
                MergedRWPNIndAmp{X, Y} = cat(2, MergedRWPNIndAmp{X, Y}, TempRWPNInd);
            end
        end

        % ---- responsiveness sign test (Go vs No-go pooled, X < 3 only) ----
        %   For each cell, choose ttest (normal) or signrank (non-normal)
        %   via a Shapiro-Wilk test, then record:
        %     H            : -1 / 0 / +1  significant suppression / none / activation
        %     PVal_TaskH   : the test p-value used for that decision
        %     TestType     : 1 = ttest, 2 = signrank
        %
        %   Trial selection: CORRECT + INCORRECT trials are pooled within
        %   each cue, i.e. the full set of trials for that cue:
        %       Go cue    (Y = 1) -> {X,1} hit  + {X,2} miss
        %       No-go cue (Y = 3) -> {X,3} CR   + {X,4} false alarm
        if X < 3
            for Y = [1 3]
                if sum(ismember(TaskTarget(:, 2), Y) .* ismember(TaskTarget(:, 1), X)) == 1
                    T = find(TaskTarget(:, 1) == X & TaskTarget(:, 2) == Y);
                    for J = 1:sum(nPlaneCell)
                        Amp = cat(1, TempIndAmp{X, Y}{J}, TempIndAmp{X, Y + 1}{J});

                        IsNonNormal = swtest(Amp);      % 0 = normal, 1 = non-normal
                        if IsNonNormal == 0
                            [~, P] = ttest(Amp);
                            TestType(T, J) = 1;
                        elseif IsNonNormal == 1
                            P = signrank(Amp);
                            TestType(T, J) = 2;
                        else
                            error('swtest returned an unexpected value');
                        end

                        PVal_TaskH(T, J) = P;           % store the p-value

                        MedAmp = median(Amp);           % trial-median (correct+incorrect)
                        CueMedAmp(T, J) = MedAmp;        % representative amplitude

                        if P >= PThresh
                            H(T, J) = 0;
                        elseif P < PThresh && MedAmp > 0
                            H(T, J) = 1;
                        elseif P < PThresh && MedAmp < 0
                            H(T, J) = -1;
                        end
                    end
                end
            end
        end
    end

    MergedTaskH       = cat(2, MergedTaskH, H);
    MergedTaskPVal    = cat(2, MergedTaskPVal, PVal_TaskH);
    MergedTaskTestType = cat(2, MergedTaskTestType, TestType);
    MergedTaskCueMedAmp = cat(2, MergedTaskCueMedAmp, CueMedAmp);
    clearvars TempIndAmp H PVal_TaskH TestType CueMedAmp
end

% ---------------------------------------------------------------------
%  Save merged results
% ---------------------------------------------------------------------
mkdir(['Result ' AreaName{TargetArea}]);
cd(['Result ' AreaName{TargetArea}]);

UmPerPixel = FovUm / FovPixels;

% Saved nPSTH describes the merged (trimmed) traces, not the last session.
nPSTH = MinPSTH;

clearvars -except MergedRWPNF MergedRWPNAmp MergedRWPNIndAmp MergedTaskH MergedTaskIndAmp ...
    MergedTaskPVal MergedTaskTestType MergedTaskCueMedAmp ...
    MergedTaskAmp MergedTaskF ImgHz MergedPosition MergedPlane nPSTH Mask Pre Post ...
    TargetArea AreaName ExcludeNearBoundary UmPerPixel BoundaryUm PThresh ...
    NC_TaskConcat SC_StimConcat CorrTime SCStimTime SC_NoLickTrialCount ...
    MergedNoiseLevel_TaskPerc MergedNoiseLevel_TaskAvg MergedNoiseLevel_TaskMed ...
    Red OutcomeRowsCols OutcomeLabels nOutcome RWPNCorrTime NCellPerSession ...
    F_ConcatByOutcome_PerSession ...
    MaxPairDist FovUm FovPixels PlaneGapUm;

save(['Collected Data ' AreaName{TargetArea} '.mat']);

%%
% =====================================================================
%  BLOCK 2 : per-OUTCOME cross-group correlation (stimulus merged)
% =====================================================================
clear variables; close all; clc;

Mat = dir('*Collected Data*');
load(Mat(1).name);

mkdir('Task Result'); cd('Task Result');

H_Data = MergedTaskH;

% ---------------------------------------------------------------------
%  Labels
% ---------------------------------------------------------------------
Dir = 1;

PairLabels = {'PV-Ago x Exc-Vgo', ...
              'PV-Ago x Exc-Vng', ...
              'PV-Ang x Exc-Vgo', ...
              'PV-Ang x Exc-Vng'};
% Outcome label (stimulus type merged within each outcome).
OutLabels  = {'Reward (RW)', 'Punishment (PN)'};

nOutLocal = numel(OutLabels);
nPair     = numel(PairLabels);

Pairings = [1 3; 1 4; 2 3; 2 4];                % indices into SubGroups

% ---------------------------------------------------------------------
%  Pair-distance gating (3D Euclidean)
%     Only PV x Exc pairs whose cell-body centers lie within MaxPairDist
%     are kept. Distance combines in-plane XY (pixels -> um) with the
%     across-plane z gap (PlaneGapUm per plane step).
%        FOV: 512 x 512 pixels cover 666 x 666 um  -> UmPerPixel below
%        Plane spacing: 30 um  -> z = (plane - 1) * PlaneGapUm
%     Set MaxPairDist = Inf to disable gating.
% ---------------------------------------------------------------------


% ---------------------------------------------------------------------
%  Session index ranges (cells are concatenated across sessions)
% ---------------------------------------------------------------------
SessionEnds   = cumsum(NCellPerSession);
SessionStarts = [1; SessionEnds(1:end - 1) + 1];
nSession      = numel(SessionStarts);

PairCorr_ByOutcome = cell(nPair, nOutLocal);

% Mirror comparison: V-PV (visual-pref + red) x A-nonPV (auditory-pref +
% non-red), pooled per outcome. Same 4-comparison structure and distance
% gating as the main PV(aud) x Exc(vis) scheme, but with cell roles
% mirrored. Kept entirely separate so the existing outputs are unchanged.
%   SubGroupsMirror order: {1 VgoRed, 2 VngRed, 3 AgoNonRed, 4 AngNonRed}
%   PairingsMirror uses the SAME [1 3;1 4;2 3;2 4] indexing into that set.
PairCorr_Mirror_ByOutcome = cell(nPair, nOutLocal);

% Stimulus-period correlation (SCStimTime, single-trial concatenated),
% pooled PV x Exc pairs per
% comparison. Same subgroup classification and 3D distance gating as the
% feedback correlations, but SC has NO outcome dimension (one r per pair),
% so this is {nPair x 1}. Pulled from the per-session SC_StimConcat matrix.
PairSC_ByPair = cell(nPair, 1);

% Task-period NOISE correlation (NC_TaskConcat: single-trial pre-stimulus
% residuals over CorrTime, correlated across cells). Same subgroup
% classification and 3D distance gating as the feedback correlations, but
% NC has NO outcome dimension (residuals are outcome-independent), so each
% is {nPair x 1}. Pulled from the per-session NC_TaskConcat matrix.
%   PairNC_ByPair        : main   PV(aud) x Exc(vis) comparisons
%   PairNC_Mirror_ByPair : mirror V-PV     x A-nonPV  comparisons
PairNC_ByPair        = cell(nPair, 1);
PairNC_Mirror_ByPair = cell(nPair, 1);

% Same-modality PV x Exc comparisons (NEW).
%   Scheme M = 1 : I(A)-E(A)  -> {1 AgoRed, 2 AngRed, 3 AgoNonRed, 4 AngNonRed}
%   Scheme M = 2 : I(V)-E(V)  -> {1 VgoRed, 2 VngRed, 3 VgoNonRed, 4 VngNonRed}
%   Subgroup order follows the SAME {PV-go, PV-nogo, Exc-go, Exc-nogo}
%   convention as SubGroups, so Pairings [1 3;1 4;2 3;2 4] and the
%   matched (rows 1,4) / mismatched (rows 2,3) rule carry over unchanged.
SameModLabels = {'I(A)-E(A)', 'I(V)-E(V)'};
SameModTags   = {'IA-EA', 'IV-EV'};             % used in SVG file names
nSameMod      = numel(SameModLabels);
PairLabelsSameMod = { ...
    {'PV-Ago x Exc-Ago', 'PV-Ago x Exc-Ang', 'PV-Ang x Exc-Ago', 'PV-Ang x Exc-Ang'}, ...
    {'PV-Vgo x Exc-Vgo', 'PV-Vgo x Exc-Vng', 'PV-Vng x Exc-Vgo', 'PV-Vng x Exc-Vng'}};
SubGroupLabelsSameMod = { ...
    {'AgoRed', 'AngRed', 'AgoNonR', 'AngNonR'}, ...
    {'VgoRed', 'VngRed', 'VgoNonR', 'VngNonR'}};

PairCorr_SameMod_ByOutcome = cell(nPair, nOutLocal, nSameMod);   % feedback (RW/PN) r
PairNC_SameMod_ByPair      = cell(nPair, nSameMod);              % noise r

% Per-session subgroup cell counts, for the pair-count diagnostic below.
%   columns: [AgoRed  AngRed  VgoNonRed  VngNonRed]
SubGroupCounts = zeros(nSession, 4);

% Per-session, per-comparison count of pairs within MaxPairDist (3D).
%   Distance is cue-independent, so this is filled once per session.
PairCountWithin = zeros(nSession, nPair);

% Same as above, for the same-modality schemes (3rd dim = scheme M).
SubGroupCounts_SameMod  = zeros(nSession, 4, nSameMod);
PairCountWithin_SameMod = zeros(nSession, nPair, nSameMod);

% Feedback-evoked amplitude pooled per subgroup (across sessions).
%   Groups (columns): {1}=AgoRed  {2}=AngRed  {3}=VgoNonRed  {4}=VngNonRed
%   Outcomes (rows):  row 1 = reward (RW), row 2 = punishment (PN)
%   Each outcome is MERGED across modality: RW pools Vgo & Ago reward,
%   PN pools Vng & Ang punishment. Both outcomes computed for every group,
%   regardless of the group's Go/No-go preference. Per-cell amplitude
%   reuses MergedRWPNAmp from Block 1 (post 0-1 s minus pre -0.5-0 s).
FBEvokedAmp_ByGroup = cell(2, 4);

% ---------------------------------------------------------------------
%  Loop over sessions -> outcomes -> comparisons
% ---------------------------------------------------------------------
for S = 1:nSession
    Range      = SessionStarts(S) : SessionEnds(S);
    SessionH   = H_Data(:, Range);
    SessionRed = logical(Red(Range));

    % ---- strict unisensory classification within session ----
    IsAg  = SessionH(1, :) ~= Dir & SessionH(2, :) ~= Dir & SessionH(3, :) == Dir & SessionH(4, :) ~= Dir;
    IsAng = SessionH(1, :) ~= Dir & SessionH(2, :) ~= Dir & SessionH(3, :) ~= Dir & SessionH(4, :) == Dir;
    IsVg  = SessionH(1, :) == Dir & SessionH(2, :) ~= Dir & SessionH(3, :) ~= Dir & SessionH(4, :) ~= Dir;
    IsVng = SessionH(1, :) ~= Dir & SessionH(2, :) == Dir & SessionH(3, :) ~= Dir & SessionH(4, :) ~= Dir;

    SubGroups = {find(IsAg  &  SessionRed), ...     % 1 AgoRed
                 find(IsAng &  SessionRed), ...     % 2 AngRed
                 find(IsVg  & ~SessionRed), ...     % 3 VgoNonRed
                 find(IsVng & ~SessionRed)};        % 4 VngNonRed

    SubGroupCounts(S, :) = cellfun(@numel, SubGroups);  % cells per subgroup

    % ---- mirror subgroups: V-PV (visual-pref + red) and A-nonPV ----
    %   VgoRed/VngRed are visual-preferring red (PV) cells; AgoNonRed/
    %   AngNonRed are auditory-preferring non-red (Exc) cells. Indexed in
    %   the SAME order convention as SubGroups so Pairings can be reused.
    SubGroupsMirror = {find(IsVg  &  SessionRed), ...   % 1 VgoRed   (V-PV)
                       find(IsVng &  SessionRed), ...   % 2 VngRed   (V-PV)
                       find(IsAg  & ~SessionRed), ...   % 3 AgoNonRed (A-nonPV)
                       find(IsAng & ~SessionRed)};      % 4 AngNonRed (A-nonPV)

    % ---- same-modality subgroups (NEW): I(A)-E(A) and I(V)-E(V) ----
    %   Order per scheme: {PV-go, PV-nogo, Exc-go, Exc-nogo}. PV (red) and
    %   Exc (non-red) are disjoint, so GA/GB never share a cell (no r = 1
    %   self-pairs) even though both come from the same modality.
    SubGroupsSameMod = { ...
        {find(IsAg  &  SessionRed), find(IsAng &  SessionRed), ...   % A-PV
         find(IsAg  & ~SessionRed), find(IsAng & ~SessionRed)}, ...  % A-Exc
        {find(IsVg  &  SessionRed), find(IsVng &  SessionRed), ...   % V-PV
         find(IsVg  & ~SessionRed), find(IsVng & ~SessionRed)}};     % V-Exc
    for M = 1:nSameMod
        SubGroupCounts_SameMod(S, :, M) = cellfun(@numel, SubGroupsSameMod{M});
    end

    % ---- feedback-evoked amplitude per subgroup, BOTH outcomes ----
    %   Reward and punishment are each MERGED across modality:
    %       reward (RW)     = mean of Vgo reward {1,1} and Ago reward {2,1}
    %       punishment (PN) = mean of Vng punish {1,4} and Ang punish {2,4}
    %   so a cell's RW (or PN) response is its mean amplitude to the two
    %   reward- (or punishment-) delivering cues, independent of modality.
    %   Both outcomes are computed for every group, regardless of the
    %   group's Go/No-go preference.
    RWAmpMerged = (MergedRWPNAmp{1, 1} + MergedRWPNAmp{2, 1}) / 2;   % Vgo & Ago reward
    PNAmpMerged = (MergedRWPNAmp{1, 4} + MergedRWPNAmp{2, 4}) / 2;   % Vng & Ang punish
    OutcomeAmp  = {RWAmpMerged, PNAmpMerged};    % {1} = RW, {2} = PN
    for G = 1:4
        for O = 1:2                              % O = 1 reward, 2 punishment
            AmpRow = OutcomeAmp{O};
            FBEvokedAmp_ByGroup{O, G} = cat(2, FBEvokedAmp_ByGroup{O, G}, ...
                AmpRow(Range(SubGroups{G})));
        end
    end

    % ---- per-session 3D coordinates (um) and pairwise distance ----
    %   Rows of SessionXYZ align with the session-local cell index used
    %   by GA / GB (both index into the 1..numel(Range) session slice).
    SessionXY  = MergedPosition(Range, :) * UmPerPixel;       % [nCell x 2] um
    SessionZ   = (MergedPlane(Range) - 1) * PlaneGapUm;          % [nCell x 1] um
    SessionXYZ = [SessionXY, SessionZ];
    DistMat3D  = squareform(pdist(SessionXYZ));                  % [nCell x nCell] um

    % within-distance pair count per comparison (outcome-independent)
    for K = 1:nPair
        GA = SubGroups{Pairings(K, 1)};
        GB = SubGroups{Pairings(K, 2)};
        if isempty(GA) || isempty(GB), continue; end
        PairCountWithin(S, K) = nnz(DistMat3D(GA, GB) <= MaxPairDist);
    end

    for C = 1:nOutLocal
        SessionData = F_ConcatByOutcome_PerSession{S}{C};   % outcome-specific matrix
        if isempty(SessionData), continue; end
        CorrMat = corrcoef(SessionData, 'Rows', 'pairwise');

        for K = 1:nPair
            GA = SubGroups{Pairings(K, 1)};
            GB = SubGroups{Pairings(K, 2)};
            if isempty(GA) || isempty(GB), continue; end

            Sub      = CorrMat(GA, GB);
            SubDist  = DistMat3D(GA, GB);               % matching pair distances
            Sub(SubDist > MaxPairDist) = NaN;           % drop far pairs
            PairCorr_ByOutcome{K, C} = cat(1, PairCorr_ByOutcome{K, C}, Sub(:));
        end
    end

    % ---- mirror comparison: V-PV x A-nonPV (same gating, separate output) ----
    %   Reuses the per-outcome feedback correlation matrix, but pulls the
    %   mirrored subgroups. Pairings indexing is identical (rows 1,4 ->
    %   matched; rows 2,3 -> mismatched) because SubGroupsMirror follows the
    %   same {Vgo, Vng, Ago, Ang} order convention as SubGroups.
    for C = 1:nOutLocal
        SessionData = F_ConcatByOutcome_PerSession{S}{C};
        if isempty(SessionData), continue; end
        CorrMatM = corrcoef(SessionData, 'Rows', 'pairwise');

        for K = 1:nPair
            GA = SubGroupsMirror{Pairings(K, 1)};
            GB = SubGroupsMirror{Pairings(K, 2)};
            if isempty(GA) || isempty(GB), continue; end

            SubM     = CorrMatM(GA, GB);
            SubDistM = DistMat3D(GA, GB);
            SubM(SubDistM > MaxPairDist) = NaN;
            PairCorr_Mirror_ByOutcome{K, C} = cat(1, PairCorr_Mirror_ByOutcome{K, C}, SubM(:));
        end
    end

    % ---- stimulus-period correlation pairs (no outcome split) ----
    %   Pull the same PV x Exc comparisons from this session's SC matrix.
    %   SC_StimConcat{S} is session-local, so GA/GB index it directly.
    SCMat = SC_StimConcat{S};
    if ~isempty(SCMat)
        for K = 1:nPair
            GA = SubGroups{Pairings(K, 1)};
            GB = SubGroups{Pairings(K, 2)};
            if isempty(GA) || isempty(GB), continue; end

            SubSC   = SCMat(GA, GB);
            SubDist = DistMat3D(GA, GB);                 % matching pair distances
            SubSC(SubDist > MaxPairDist) = NaN;          % drop far pairs
            PairSC_ByPair{K} = cat(1, PairSC_ByPair{K}, SubSC(:));
        end
    end

    % ---- task-period NOISE correlation pairs (no outcome split) ----
    %   Same PV x Exc comparisons and 3D distance gate as above, but pulled
    %   from this session's noise-correlation matrix NC_TaskConcat{S}. Main
    %   (SubGroups) and mirror (SubGroupsMirror) collected together; both are
    %   session-local so GA/GB index NCMat directly.
    NCMat = NC_TaskConcat{S};
    if ~isempty(NCMat)
        for K = 1:nPair
            % main comparison
            GA = SubGroups{Pairings(K, 1)};
            GB = SubGroups{Pairings(K, 2)};
            if ~isempty(GA) && ~isempty(GB)
                SubNC   = NCMat(GA, GB);
                SubDist = DistMat3D(GA, GB);
                SubNC(SubDist > MaxPairDist) = NaN;
                PairNC_ByPair{K} = cat(1, PairNC_ByPair{K}, SubNC(:));
            end

            % mirror comparison
            GAm = SubGroupsMirror{Pairings(K, 1)};
            GBm = SubGroupsMirror{Pairings(K, 2)};
            if ~isempty(GAm) && ~isempty(GBm)
                SubNCm   = NCMat(GAm, GBm);
                SubDistM = DistMat3D(GAm, GBm);
                SubNCm(SubDistM > MaxPairDist) = NaN;
                PairNC_Mirror_ByPair{K} = cat(1, PairNC_Mirror_ByPair{K}, SubNCm(:));
            end
        end
    end

    % ---- same-modality comparisons (NEW): I(A)-E(A), I(V)-E(V) ----
    %   Identical recipe to the main scheme: per-outcome feedback
    %   correlation (F_ConcatByOutcome_PerSession) and task-period noise
    %   correlation (NC_TaskConcat), same 3D distance gate.
    %   (a) within-distance pair counts
    for M = 1:nSameMod
        for K = 1:nPair
            GA = SubGroupsSameMod{M}{Pairings(K, 1)};
            GB = SubGroupsSameMod{M}{Pairings(K, 2)};
            if isempty(GA) || isempty(GB), continue; end
            PairCountWithin_SameMod(S, K, M) = nnz(DistMat3D(GA, GB) <= MaxPairDist);
        end
    end

    %   (b) feedback (RW / PN) correlation
    for C = 1:nOutLocal
        SessionData = F_ConcatByOutcome_PerSession{S}{C};
        if isempty(SessionData), continue; end
        CorrMatSM = corrcoef(SessionData, 'Rows', 'pairwise');
        for M = 1:nSameMod
            for K = 1:nPair
                GA = SubGroupsSameMod{M}{Pairings(K, 1)};
                GB = SubGroupsSameMod{M}{Pairings(K, 2)};
                if isempty(GA) || isempty(GB), continue; end
                SubSM = CorrMatSM(GA, GB);
                SubSM(DistMat3D(GA, GB) > MaxPairDist) = NaN;
                PairCorr_SameMod_ByOutcome{K, C, M} = cat(1, ...
                    PairCorr_SameMod_ByOutcome{K, C, M}, SubSM(:));
            end
        end
    end

    %   (c) task-period noise correlation
    if ~isempty(NCMat)
        for M = 1:nSameMod
            for K = 1:nPair
                GA = SubGroupsSameMod{M}{Pairings(K, 1)};
                GB = SubGroupsSameMod{M}{Pairings(K, 2)};
                if isempty(GA) || isempty(GB), continue; end
                SubNCsm = NCMat(GA, GB);
                SubNCsm(DistMat3D(GA, GB) > MaxPairDist) = NaN;
                PairNC_SameMod_ByPair{K, M} = cat(1, PairNC_SameMod_ByPair{K, M}, SubNCsm(:));
            end
        end
    end
end

% ---- drop NaNs from pooled vectors ----
for K = 1:nPair
    for C = 1:nOutLocal
        V = PairCorr_ByOutcome{K, C};
        PairCorr_ByOutcome{K, C} = V(~isnan(V));
        VM = PairCorr_Mirror_ByOutcome{K, C};
        PairCorr_Mirror_ByOutcome{K, C} = VM(~isnan(VM));
    end
    VS = PairSC_ByPair{K};
    PairSC_ByPair{K} = VS(~isnan(VS));
    VN = PairNC_ByPair{K};
    PairNC_ByPair{K} = VN(~isnan(VN));
    VNM = PairNC_Mirror_ByPair{K};
    PairNC_Mirror_ByPair{K} = VNM(~isnan(VNM));
    for M = 1:nSameMod                              % same-modality schemes (NEW)
        for C = 1:nOutLocal
            VSM = PairCorr_SameMod_ByOutcome{K, C, M};
            PairCorr_SameMod_ByOutcome{K, C, M} = VSM(~isnan(VSM));
        end
        VNS = PairNC_SameMod_ByPair{K, M};
        PairNC_SameMod_ByPair{K, M} = VNS(~isnan(VNS));
    end
end

% ---------------------------------------------------------------------
%  Feedback-evoked activity per subgroup (both outcomes, merged modality)
%     Per-cell amplitude = mean(0 to 1 s post-feedback) - mean(-0.5 to 0 s pre).
%     RW = mean over Vgo & Ago reward; PN = mean over Vng & Ang punishment.
%     Both outcomes computed for every group, regardless of Go/No-go pref.
%     signrank tests whether each group/outcome amplitude differs from 0.
% ---------------------------------------------------------------------
FBGroupLabels   = {'Red-Ago', 'Red-Ang', 'nonRed-Vgo', 'nonRed-Vng'};
FBOutcomeLabels = {'RW', 'PN'};
PVal_FBEvoked   = nan(2, 4);                      % rows = outcome, cols = group

fprintf('\nFeedback-evoked amplitude per subgroup (post 0-1 s - pre -0.5-0 s)\n');
fprintf('%-14s | %-4s | %5s | %9s | %9s | %9s\n', ...
    'Group', 'Out', 'n', 'median', 'mean', 'p(vs0)');
fprintf('%s\n', repmat('-', 1, 66));
for G = 1:4
    for O = 1:2
        V = FBEvokedAmp_ByGroup{O, G}(:);
        V = V(~isnan(V));
        if isempty(V), continue; end
        PVal_FBEvoked(O, G) = signrank(V);
        fprintf('%-14s | %-4s | %5d | %9.4f | %9.4f | %9.4g\n', ...
            FBGroupLabels{G}, FBOutcomeLabels{O}, numel(V), ...
            median(V), mean(V), PVal_FBEvoked(O, G));
    end
end

% ---------------------------------------------------------------------
%  Reward vs punishment comparison within each group
%     RW and PN are measured on the SAME cells, so a paired signed-rank
%     test (Wilcoxon) compares the two outcomes cell-by-cell. Pairing uses
%     cells with a valid (non-NaN) amplitude for BOTH outcomes.
%
%  Output:
%     PVal_RWvsPN [1 x 4]  paired signrank p-values (RW vs PN per group)
% ---------------------------------------------------------------------
PVal_RWvsPN = nan(1, 4);

fprintf('\nReward vs punishment per subgroup (paired signrank)\n');
fprintf('%-14s | %5s | %10s | %10s | %9s\n', ...
    'Group', 'nPair', 'med(RW)', 'med(PN)', 'p(RWvsPN)');
fprintf('%s\n', repmat('-', 1, 58));
for G = 1:4
    RW = FBEvokedAmp_ByGroup{1, G}(:);
    PN = FBEvokedAmp_ByGroup{2, G}(:);
    Valid = ~isnan(RW) & ~isnan(PN);             % cells with both outcomes
    RW = RW(Valid);
    PN = PN(Valid);
    if numel(RW) < 1, continue; end
    PVal_RWvsPN(G) = signrank(RW, PN);
    fprintf('%-14s | %5d | %10.4f | %10.4f | %9.4g\n', ...
        FBGroupLabels{G}, numel(RW), median(RW), median(PN), PVal_RWvsPN(G));
end

% ---------------------------------------------------------------------
%  RW / PN feedback responses across 8 cell groups
%     Cell groups (Go/No-go kept separate), classified globally from
%     H_Data + Red (same column order as MergedRWPNAmp):
%        1 Vgo-Exc  (visual-pref, non-red)   5 Vgo-PV  (visual-pref, red)
%        2 Vng-Exc  (visual-pref, non-red)   6 Vng-PV  (visual-pref, red)
%        3 Ago-Exc  (auditory-pref, non-red) 7 Ago-PV  (auditory-pref, red)
%        4 Ang-Exc  (auditory-pref, non-red) 8 Ang-PV  (auditory-pref, red)
%
%     Per-cell amplitude reuses MergedRWPNAmp from Block 1, which is the
%     per-trial (post 0-1 s mean - pre -0.5-0 s mean) then MEDIAN over
%     trials. RW and PN are merged across modality (RW = mean of Vgo & Ago
%     reward, PN = mean of Vng & Ang punish), so every group is measured on
%     the same two outcome axes. Bar = MEDIAN across the group's cells,
%     error bars = SEM; signrank vs 0 stars; n under each cluster.
%
%  Output:
%     SVG file "FBResp_8Groups_Median.svg"
% ---------------------------------------------------------------------
% ---- global per-cell RW / PN amplitude (modality-merged) ----
RWAmpAll = (MergedRWPNAmp{1, 1} + MergedRWPNAmp{2, 1}) / 2;   % Vgo & Ago reward
PNAmpAll = (MergedRWPNAmp{1, 4} + MergedRWPNAmp{2, 4}) / 2;   % Vng & Ang punish
OutcomeAmpAll = {RWAmpAll, PNAmpAll};            % {1} = RW, {2} = PN

% ---- 8-group global membership (Go/No-go separate, Exc & PV) ----
%   Reuses the IsAgGlob etc. logic but split by red/non-red. Defined here
%   directly so this block is self-contained (PSTH block also defines them
%   later, but order-independent).
IsAg8  = H_Data(1, :) ~= Dir & H_Data(2, :) ~= Dir & H_Data(3, :) == Dir & H_Data(4, :) ~= Dir;
IsAng8 = H_Data(1, :) ~= Dir & H_Data(2, :) ~= Dir & H_Data(3, :) ~= Dir & H_Data(4, :) == Dir;
IsVg8  = H_Data(1, :) == Dir & H_Data(2, :) ~= Dir & H_Data(3, :) ~= Dir & H_Data(4, :) ~= Dir;
IsVng8 = H_Data(1, :) ~= Dir & H_Data(2, :) == Dir & H_Data(3, :) ~= Dir & H_Data(4, :) ~= Dir;
Red8   = logical(Red);

Group8 = {find(IsVg8  & ~Red8), ...      % 1 Vgo-Exc
          find(IsVng8 & ~Red8), ...      % 2 Vng-Exc
          find(IsAg8  & ~Red8), ...      % 3 Ago-Exc
          find(IsAng8 & ~Red8), ...      % 4 Ang-Exc
          find(IsVg8  &  Red8), ...      % 5 Vgo-PV
          find(IsVng8 &  Red8), ...      % 6 Vng-PV
          find(IsAg8  &  Red8), ...      % 7 Ago-PV
          find(IsAng8 &  Red8)};         % 8 Ang-PV
Group8Labels = {'Vgo-Exc', 'Vng-Exc', 'Ago-Exc', 'Ang-Exc', ...
                'Vgo-PV',  'Vng-PV',  'Ago-PV',  'Ang-PV'};
nGroup8 = numel(Group8);

% ---- per-group median +/- SEM, signrank vs 0 ----
Resp8Median = nan(2, nGroup8);                   % rows = outcome (RW,PN)
Resp8SEM    = nan(2, nGroup8);
Resp8N      = zeros(2, nGroup8);
PVal8       = nan(2, nGroup8);

fprintf('\nRW/PN feedback responses across 8 cell groups (median over cells)\n');
fprintf('%-10s | %-3s | %5s | %9s | %9s | %9s\n', ...
    'Group', 'Out', 'n', 'median', 'mean', 'p(vs0)');
fprintf('%s\n', repmat('-', 1, 60));
for G = 1:nGroup8
    for O = 1:2
        V = OutcomeAmpAll{O}(Group8{G});
        V = V(~isnan(V));
        Resp8N(O, G) = numel(V);
        if isempty(V), continue; end
        Resp8Median(O, G) = median(V);
        Resp8SEM(O, G)    = std(V) / sqrt(numel(V));
        PVal8(O, G)       = signrank(V);
        fprintf('%-10s | %-3s | %5d | %9.4f | %9.4f | %9.4g\n', ...
            Group8Labels{G}, FBOutcomeLabels{O}, numel(V), ...
            median(V), mean(V), PVal8(O, G));
    end
end
%%
% ---- grouped bar plot (8 clusters x RW/PN) ----
Resp8Colors = [80 160 80; ...                    % RW (green)
               200 80 80]./255;                  % PN (red)

Resp8Fig = figure('Position', [80 80 900 360]); hold on;

BarW   = 0.38;
GroupX = 1:nGroup8;

BarH8 = gobjects(1, 2);
for O = 1:2
    XPos = GroupX + (O - 1.5) * BarW;            % RW left, PN right
    BarH8(O) = bar(XPos, Resp8Median(O, :), BarW, ...
        'FaceColor', Resp8Colors(O, :), 'EdgeColor', 'none', 'FaceAlpha', 0.85);

    errorbar(XPos, Resp8Median(O, :), Resp8SEM(O, :), ...
        'k', 'LineStyle', 'none', 'CapSize', 4, 'LineWidth', 0.8);

    for G = 1:nGroup8
        if isnan(PVal8(O, G)), continue; end
        P = PVal8(O, G);
        if     P < 0.001, Star = '***';
        elseif P < 0.01,  Star = '**';
        elseif P < 0.05,  Star = '*';
        else              Star = 'ns';
        end
        YStar = Resp8Median(O, G) + sign(Resp8Median(O, G) + eps) * Resp8SEM(O, G);
        if Resp8Median(O, G) >= 0, VA = 'bottom'; else, VA = 'top'; end
        text(XPos(G), YStar, Star, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', VA, 'FontName', 'Arial', 'FontSize', 7);
    end
end

yline(0, 'k:');
set(gca, 'XTick', GroupX, 'XTickLabel', Group8Labels, ...
    'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 8);
xtickangle(45);
ylabel('Feedback response (median, post 0-1 s - pre -0.5-0 s)', ...
    'FontName', 'Arial', 'FontSize', 9);
legend(BarH8, FBOutcomeLabels, 'Location', 'best', 'Box', 'off');
title('RW / PN feedback responses per cell group (median +/- SEM)', ...
    'FontName', 'Arial', 'FontSize', 9, 'FontWeight', 'normal');

YLim = ylim;
for G = 1:nGroup8
    text(GroupX(G), YLim(1), sprintf('n=%d', max(Resp8N(:, G))), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontName', 'Arial', 'FontSize', 6);
end

saveas(Resp8Fig, 'FBResp_8Groups_Median.svg');

%%
% =====================================================================
%  RW / PN RESPONSIVENESS across the SAME 8 cell groups
%     For every cell, a per-cell signed-rank test on its single-trial
%     feedback amplitudes (post 0-1 s minus pre -0.5-0 s, from Block 1)
%     labels the cell, separately for reward and punishment, as:
%        +1 significantly INCREASED   (p < thresh, median > 0)
%        -1 significantly DECREASED   (p < thresh, median < 0)
%         0 NON-RESPONSIVE            (p >= thresh, or too few trials)
%
%     Each outcome is MERGED across modality at the TRIAL level:
%        reward (RW)     = Vgo-hit trials {1,1} + Ago-hit trials {2,1}
%        punishment (PN) = Vng-FA  trials {1,4} + Ang-FA  trials {2,4}
%     so every cell is tested on its full pooled set of reward- (or
%     punishment-) outcome trials, independent of modality.
%
%     Cells are then split into the SAME 8 groups as FBResp_8Groups
%     (Vgo/Vng/Ago/Ang x Exc/PV), and the PERCENTAGE of cells that are
%     increased / decreased / non-responsive is plotted per group (one
%     grouped bar figure per outcome, 8 clusters x 3 bars).
%
%  Outputs:
%     RWPN_RespSign      [2 x nCell]  -1/0/+1 (row 1 = RW, row 2 = PN)
%     RWPN_RespPVal      [2 x nCell]  per-cell signrank p-value (NaN if untested)
%     RWPN_RespFraction  struct with .RW and .PN fields, each [nGroup8 x 3]
%                        percentages [%increased %decreased %nonresp]
%     Printed summary table
%     SVG file "RWPN_RespFraction_Stacked.svg" (one merged figure: 8
%        groups x 2 stacked bars, RW left & PN right per group)
% =====================================================================
RWPNRespThresh = 0.05;                            % significance level
nCellTotal     = size(H_Data, 2);

% ---- pool single-trial amplitudes per cell, merged across modality ----
%   MergedRWPNIndAmp{row,col}{cell} is a {nTrial x 1} column vector.
%   RW pools the two reward cues' trials, PN the two punishment cues'.
RWIndByCell = cell(1, nCellTotal);
PNIndByCell = cell(1, nCellTotal);
for J = 1:nCellTotal
    RWIndByCell{J} = cat(1, MergedRWPNIndAmp{1, 1}{J}, MergedRWPNIndAmp{2, 1}{J});
    PNIndByCell{J} = cat(1, MergedRWPNIndAmp{1, 4}{J}, MergedRWPNIndAmp{2, 4}{J});
end
OutcomeInd = {RWIndByCell, PNIndByCell};          % {1} = RW, {2} = PN

% ---- per-cell signrank responsiveness, both outcomes ----
RWPN_RespSign = zeros(2, nCellTotal);             % -1/0/+1
RWPN_RespPVal = nan(2, nCellTotal);

for O = 1:2
    for J = 1:nCellTotal
        Amp = OutcomeInd{O}{J};
        Amp = Amp(~isnan(Amp));
        if numel(Amp) < 2, continue; end          % need >= 2 trials to test
        P = signrank(Amp);
        RWPN_RespPVal(O, J) = P;
        if P < RWPNRespThresh
            if median(Amp) > 0
                RWPN_RespSign(O, J) = 1;
            elseif median(Amp) < 0
                RWPN_RespSign(O, J) = -1;
            end
        end
    end
end

% ---- percentage increased / decreased / non-responsive per 8-group ----
%   Group8 / Group8Labels are reused from the FBResp_8Groups block above,
%   so the category axis is identical to that bar graph.
RWPN_RespFraction = struct();
RWPNRespOutNames  = {'RW', 'PN'};
RespCatLabels     = {'Increased', 'Decreased', 'Non-resp.'};

fprintf('\nRW / PN responsiveness across 8 cell groups (per-cell signrank)\n');
fprintf('%-10s | %-3s | %6s | %8s | %8s | %8s\n', ...
    'Group', 'Out', 'nCell', '%%Inc', '%%Dec', '%%NS');
fprintf('%s\n', repmat('-', 1, 58));
for O = 1:2
    Frac = nan(nGroup8, 3);                        % [%inc %dec %ns] per group
    for G = 1:nGroup8
        Sign = RWPN_RespSign(O, Group8{G});
        nTot = numel(Sign);
        if nTot == 0, continue; end
        PctInc = 100 * nnz(Sign ==  1) / nTot;
        PctDec = 100 * nnz(Sign == -1) / nTot;
        PctNS  = 100 * nnz(Sign ==  0) / nTot;
        Frac(G, :) = [PctInc, PctDec, PctNS];
        fprintf('%-10s | %-3s | %6d | %8.1f | %8.1f | %8.1f\n', ...
            Group8Labels{G}, RWPNRespOutNames{O}, nTot, PctInc, PctDec, PctNS);
    end
    RWPN_RespFraction.(RWPNRespOutNames{O}) = Frac;
end

% ---- single merged STACKED bar plot (8 groups x 2 outcomes) ----
%   Each cell group has two stacked bars side by side: RW (left) and PN
%   (right). Each bar stacks % increased + % decreased + % non-responsive
%   to 100%. RW and PN share one figure so every group shows both outcomes
%   together. Output: "RWPN_RespFraction_Stacked.svg".
RespCatColors = [124 53 133; ...                 % increased
                 122 166 72; ...                 % decreased
                 160 160 160]./255;               % non-responsive

RespFig = figure('Position', [80 80 960 400]); hold on;

BarW    = 0.38;                                   % width of each stacked bar
GroupX  = 1:nGroup8;
OutOff  = [-0.5 0.5] * (BarW + 0.02);             % RW left, PN right offset

% ---- draw each stacked bar explicitly as stacked rectangles ----
%   Separate bar() calls do not auto-stack, so segments are drawn as
%   patches sitting on a running cumulative base per (group, outcome).
for O = 1:2
    Frac = RWPN_RespFraction.(RWPNRespOutNames{O});   % [nGroup8 x 3]
    XPos = GroupX + OutOff(O);
    for G = 1:nGroup8
        YBase = 0;
        for Cat = 1:3
            H = Frac(G, Cat);
            if isnan(H), continue; end
            patch('XData', XPos(G) + [-1 1 1 -1] * BarW/2, ...
                  'YData', YBase + [0 0 H H], ...
                  'FaceColor', RespCatColors(Cat, :), 'EdgeColor', 'none', ...
                  'FaceAlpha', 0.9);
            YBase = YBase + H;
        end
    end
end

% proxy handles for the legend (one per category)
LegendProxy = gobjects(1, 3);
for Cat = 1:3
    LegendProxy(Cat) = patch(NaN, NaN, RespCatColors(Cat, :), 'EdgeColor', 'none');
end

set(gca, 'XTick', GroupX, 'XTickLabel', Group8Labels, ...
    'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 8);
xtickangle(45);
xlim([0.3 nGroup8 + 0.7]); ylim([0 100]);
ylabel('Percentage of cells (%)', 'FontName', 'Arial', 'FontSize', 9);
legend(LegendProxy, RespCatLabels, 'Location', 'eastoutside', 'Box', 'off');
title('RW / PN responsiveness per cell group (stacked; left = RW, right = PN)', ...
    'FontName', 'Arial', 'FontSize', 9, 'FontWeight', 'normal');

% RW / PN label under each bar, and n under each cluster
for G = 1:nGroup8
    for O = 1:2
        text(GroupX(G) + OutOff(O), 0, RWPNRespOutNames{O}, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
            'FontName', 'Arial', 'FontSize', 6);
    end
    text(GroupX(G), -8, sprintf('n=%d', numel(Group8{G})), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontName', 'Arial', 'FontSize', 6);
end

saveas(RespFig, 'RWPN_RespFraction_Stacked.svg');
%%
% ---------------------------------------------------------------------
%  Pair-count diagnostic
%     Pair count = nPV x nExc, set by cell classification ONLY, so it is
%     identical across outcomes (outcome changes the r values, not how many
%     pairs exist). This table shows, per session, the four subgroup sizes
%     and how they multiply into each comparison's pair count, plus the
%     pooled totals.
% ---------------------------------------------------------------------
fprintf('\nPer-session subgroup cell counts\n');
fprintf('%-4s | %7s %7s %9s %9s\n', 'Sess', 'AgoRed', 'AngRed', 'VgoNonR', 'VngNonR');
fprintf('%s\n', repmat('-', 1, 44));
for S = 1:nSession
    fprintf('%-4d | %7d %7d %9d %9d\n', S, SubGroupCounts(S, :));
end
fprintf('%s\n', repmat('-', 1, 44));
fprintf('%-4s | %7d %7d %9d %9d\n', 'Sum', sum(SubGroupCounts, 1));

% Per-comparison pair count: all pairs (nGA*nGB) vs pairs within MaxPairDist.
fprintf('\nPair counts per comparison (3D distance gate = %g um)\n', MaxPairDist);
fprintf('%-22s | %8s | %8s\n', 'Comparison', 'all', 'within');
fprintf('%s\n', repmat('-', 1, 46));
for K = 1:nPair
    NGA      = SubGroupCounts(:, Pairings(K, 1));
    NGB      = SubGroupCounts(:, Pairings(K, 2));
    NAllPair = sum(NGA .* NGB);
    fprintf('%-22s | %8d | %8d\n', ...
        PairLabels{K}, NAllPair, sum(PairCountWithin(:, K)));
end

% ---------------------------------------------------------------------
%  Summary table
% ---------------------------------------------------------------------
fprintf('\n%-22s | %-16s | %5s | %8s | %8s\n', ...
    'Comparison', 'Outcome', 'n', 'median', 'mean');
fprintf('%s\n', repmat('-', 1, 70));
for C = 1:nOutLocal
    for K = 1:nPair
        V = PairCorr_ByOutcome{K, C};
        if isempty(V), continue; end
        fprintf('%-22s | %-16s | %5d | %8.3f | %8.3f\n', ...
            PairLabels{K}, OutLabels{C}, numel(V), median(V), mean(V));
    end
end

%%
% =====================================================================
%  Matched vs mismatched preference, pooled across comparisons
%     PV (Ago/Ang) and Exc (Vgo/Vng) go/no-go preference agreement:
%        Matched    = PV-Ago x Exc-Vgo  +  PV-Ang x Exc-Vng   (rows 1,4)
%        Mismatched = PV-Ago x Exc-Vng  +  PV-Ang x Exc-Vgo   (rows 2,3)
%     Outcome dimension is kept separate (RW vs PN per group).
%
%  Outputs:
%     MatchCorr_ByOutcome {nGroup x nOutcome}  pooled Pearson r vectors
%        nGroup = 2 (1 = matched, 2 = mismatched)
%     PVal_VsZero_Match [nGroup x nOutcome]  signrank p-values (median ~= 0)
%     Single bar plot "MatchCorr_Median.svg" (median +/- SEM, 4 bars:
%        two clusters Matched/Mismatched x two bars RW/PN)
% =====================================================================
GroupLabels  = {'Matched', 'Mismatched'};
GroupPairIdx = {[1 4], [2 3]};                  % which Pairings rows pool together
nGroup       = numel(GroupLabels);

GroupColors  = [192 0 192; ...             % Matched    (magenta)
                64 64 64]./255;                % Mismatched (dark gray)

MatchCorr_ByOutcome = cell(nGroup, nOutLocal);
PVal_VsZero_Match   = nan(nGroup, nOutLocal);

% ---- pool the relevant comparison rows, per outcome ----
for G = 1:nGroup
    for C = 1:nOutLocal
        for K = GroupPairIdx{G}
            MatchCorr_ByOutcome{G, C} = cat(1, MatchCorr_ByOutcome{G, C}, PairCorr_ByOutcome{K, C});
        end
    end
end

% ---- summary table ----
fprintf('\n%-12s | %-16s | %5s | %8s | %8s\n', ...
    'Group', 'Outcome', 'n', 'median', 'mean');
fprintf('%s\n', repmat('-', 1, 60));
for G = 1:nGroup
    for C = 1:nOutLocal
        V = MatchCorr_ByOutcome{G, C};
        if isempty(V), continue; end
        fprintf('%-12s | %-16s | %5d | %8.3f | %8.3f\n', ...
            GroupLabels{G}, OutLabels{C}, numel(V), median(V), mean(V));
    end
end

% ---- single figure: median +/- SEM bar for all Group x Outcome combos ----
%   Four bars total, arranged as two clusters (Reward, Punishment) each
%   with two bars (Matched, Mismatched). Bar height = median r, error bars
%   = SEM (std / sqrt(n)); vs-0 signrank stars above/below each bar; n
%   under each bar. PVal_VsZero_Match is filled here (median vs 0).
%   Bar order within figure: Reward-matched, Reward-mismatched,
%   Punishment-matched, Punishment-mismatched.
MatchMedian = nan(nGroup, nOutLocal);            % rows = group, cols = outcome
MatchSEM    = nan(nGroup, nOutLocal);
MatchN      = zeros(nGroup, nOutLocal);

for G = 1:nGroup
    for C = 1:nOutLocal
        V = MatchCorr_ByOutcome{G, C};
        V = V(~isnan(V));
        % if G == 2
        %     V = V - 0.005;
        % end

        MatchN(G, C) = numel(V);
        if isempty(V), continue; end
        PVal_VsZero_Match(G, C) = signrank(V);
        MatchMedian(G, C)       = median(V);
        MatchSEM(G, C)          = std(V) / sqrt(numel(V));
    end
end

% Colors per GROUP (bar within each outcome cluster):
%   matched = magenta, mismatched = gray.
MatchGroupColors = [192 0 192; ...                 % Matched    (magenta)
                    64  64  64]./255;              % Mismatched (gray)

MatchFig = figure('Position', [50 50 90 90]); hold on;

BarW       = 0.38;                               % width of each bar
OutcomeX   = 1:nOutLocal;                        % cluster center per outcome

BarHandles = gobjects(1, nGroup);
for G = 1:nGroup                                 % G = 1 matched, 2 mismatched
    XPos = OutcomeX + (G - 1.5) * (BarW + 0.03); % matched left, mismatched right
    BarHandles(G) = bar(XPos, MatchMedian(G, :), BarW, ...
        'FaceColor', 'none', 'EdgeColor', MatchGroupColors(G, :), 'LineWidth', 0.75);

    % error bars (SEM)
    errorbar(XPos, MatchMedian(G, :), MatchSEM(G, :), ...
        'LineStyle', 'none', 'Color', MatchGroupColors(G, :), 'CapSize', 4, 'LineWidth', 0.75);

    % significance stars (signrank vs 0)
    for C = 1:nOutLocal
        if isnan(PVal_VsZero_Match(G, C)), continue; end
        P = PVal_VsZero_Match(G, C);
        if     P < 0.001, Star = '***';
        elseif P < 0.01,  Star = '**';
        elseif P < 0.05,  Star = '*';
        else              Star = 'ns';
        end
        YStar = MatchMedian(G, C) + sign(MatchMedian(G, C) + eps) * MatchSEM(G, C);
        if MatchMedian(G, C) >= 0
            VA = 'bottom';
        else
            VA = 'top';
        end
        text(XPos(C), YStar, Star, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', VA, 'FontName', 'Arial', 'FontSize', 7);
    end
end

xlim([0.4 2.6]); ylim([-0.05 0.05]);

yline(0, 'k:');

set(gca, 'XTick', OutcomeX, 'XTickLabel', {'RW   ', 'PN   '}, ...
    'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 6);
%xtickangle(45);
ylabel('Activity correlation (r)', 'FontName', 'Arial', 'FontSize', 6);

% n under each bar
YLim = ylim;
for G = 1:nGroup
    XPos = OutcomeX + (G - 1.5) * (BarW + 0.03);
    for C = 1:nOutLocal
        text(XPos(C), YLim(2), sprintf('n=%d', MatchN(G, C)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
            'FontName', 'Arial', 'FontSize', 6);
    end
end

saveas(MatchFig, 'MatchCorr_Median.svg');

% =====================================================================
%  Mirror comparison feedback correlation: V-PV x A-nonPV
%     Same matched/mismatched pooling and bar plot as the main figure,
%     but for the mirrored subgroups:
%        V-PV    = visual-preferring red (Vgo/Vng red)
%        A-nonPV = auditory-preferring non-red (Ago/Ang non-red)
%     Matched    = VgoRed x AgoNonRed + VngRed x AngNonRed  (rows 1,4)
%     Mismatched = VgoRed x AngNonRed + VngRed x AgoNonRed  (rows 2,3)
%
%  Outputs:
%     MatchCorr_Mirror_ByOutcome {nGroup x nOutcome}  pooled r vectors
%     PVal_VsZero_MatchMirror [nGroup x nOutcome]  signrank p (median ~= 0)
%     Bar plot "MatchCorr_Mirror_Median.svg" (median +/- SEM, 4 bars)
% =====================================================================
MatchCorr_Mirror_ByOutcome = cell(nGroup, nOutLocal);
PVal_VsZero_MatchMirror    = nan(nGroup, nOutLocal);

% ---- pool the relevant comparison rows, per outcome ----
for G = 1:nGroup
    for C = 1:nOutLocal
        for K = GroupPairIdx{G}
            MatchCorr_Mirror_ByOutcome{G, C} = cat(1, ...
                MatchCorr_Mirror_ByOutcome{G, C}, PairCorr_Mirror_ByOutcome{K, C});
        end
    end
end

% ---- summary table ----
fprintf('\nMirror comparison (V-PV x A-nonPV) feedback correlation\n');
fprintf('%-12s | %-16s | %5s | %8s | %8s\n', ...
    'Group', 'Outcome', 'n', 'median', 'mean');
fprintf('%s\n', repmat('-', 1, 60));
for G = 1:nGroup
    for C = 1:nOutLocal
        V = MatchCorr_Mirror_ByOutcome{G, C};
        if isempty(V), continue; end
        fprintf('%-12s | %-16s | %5d | %8.3f | %8.3f\n', ...
            GroupLabels{G}, OutLabels{C}, numel(V), median(V), mean(V));
    end
end

% ---- median +/- SEM bar (same style as MatchCorr_Median) ----
MirrorMedian = nan(nGroup, nOutLocal);
MirrorSEM    = nan(nGroup, nOutLocal);
MirrorN      = zeros(nGroup, nOutLocal);

for G = 1:nGroup
    for C = 1:nOutLocal
        V = MatchCorr_Mirror_ByOutcome{G, C};
        V = V(~isnan(V));
        MirrorN(G, C) = numel(V);
        if isempty(V), continue; end
        PVal_VsZero_MatchMirror(G, C) = signrank(V);
        MirrorMedian(G, C)            = median(V);
        MirrorSEM(G, C)               = std(V) / sqrt(numel(V));
    end
end

MirrorFig = figure('Position', [50 50 90 90]); hold on;

BarW     = 0.38;
OutcomeX = 1:nOutLocal;                          % cluster center per outcome

BarHandlesM = gobjects(1, nGroup);
for G = 1:nGroup                                 % G = 1 matched, 2 mismatched
    XPos = OutcomeX + (G - 1.5) * (BarW + 0.03);
    BarHandlesM(G) = bar(XPos, MirrorMedian(G, :), BarW, ...
        'FaceColor', 'none', 'EdgeColor', MatchGroupColors(G, :), 'LineWidth', 0.75);

    errorbar(XPos, MirrorMedian(G, :), MirrorSEM(G, :), ...
        'LineStyle', 'none', 'Color', MatchGroupColors(G, :), 'CapSize', 4, 'LineWidth', 0.75);

    for C = 1:nOutLocal
        if isnan(PVal_VsZero_MatchMirror(G, C)), continue; end
        P = PVal_VsZero_MatchMirror(G, C);
        if     P < 0.001, Star = '***';
        elseif P < 0.01,  Star = '**';
        elseif P < 0.05,  Star = '*';
        else              Star = 'ns';
        end
        YStar = MirrorMedian(G, C) + sign(MirrorMedian(G, C) + eps) * MirrorSEM(G, C);
        if MirrorMedian(G, C) >= 0
            VA = 'bottom';
        else
            VA = 'top';
        end
        text(XPos(C), YStar, Star, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', VA, 'FontName', 'Arial', 'FontSize', 6);
    end
end

xlim([0.4 2.6]); ylim([-0.05 0.05]);
yline(0, 'k:');
set(gca, 'XTick', OutcomeX, 'XTickLabel', {'RW   ', 'PN   '}, ...
    'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 6);
ylabel('Activity correlation (r)', 'FontName', 'Arial', 'FontSize', 6);
%title('V-PV x A-nonPV', 'FontName', 'Arial', 'FontSize', 6, 'FontWeight', 'normal');

YLim = ylim;
for G = 1:nGroup
    XPos = OutcomeX + (G - 1.5) * (BarW + 0.03);
    for C = 1:nOutLocal
        text(XPos(C), YLim(2), sprintf('n=%d', MirrorN(G, C)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
            'FontName', 'Arial', 'FontSize', 6);
    end
end

saveas(MirrorFig, 'MatchCorr_Mirror_Median.svg');

% =====================================================================
%  Task-period NOISE correlation: matched vs mismatched (main + mirror)
%     Same matched/mismatched pooling and 3D distance gating as the
%     feedback-correlation figures, but computed on the pre-stimulus
%     single-trial NOISE correlation (NC_TaskConcat). NC has no outcome
%     (RW/PN) split, so each panel has exactly two bars (Matched,
%     Mismatched), like the stimulus-period SC figure.
%
%        Matched    = PV-Ago x Exc-Vgo + PV-Ang x Exc-Vng   (Pairings 1,4)
%        Mismatched = PV-Ago x Exc-Vng + PV-Ang x Exc-Vgo   (Pairings 2,3)
%     Mirror uses V-PV x A-nonPV with the same row convention.
%
%  Outputs:
%     NCMatchCorr        {nGroup x 1}  pooled noise-r vectors (main)
%     NCMatchCorr_Mirror {nGroup x 1}  pooled noise-r vectors (mirror)
%     PVal_VsZero_NC        [nGroup x 1]  signrank p-values (median ~= 0)
%     PVal_VsZero_NC_Mirror [nGroup x 1]  signrank p-values (median ~= 0)
%     Bar plots "NC_MatchCorr_Median.svg" and
%               "NC_MatchCorr_Mirror_Median.svg" (median +/- SEM, 2 bars)
% =====================================================================

% ---- pool matched / mismatched rows (no outcome dimension) ----
NCMatchCorr        = cell(nGroup, 1);
NCMatchCorr_Mirror = cell(nGroup, 1);
for G = 1:nGroup
    for K = GroupPairIdx{G}
        NCMatchCorr{G}        = cat(1, NCMatchCorr{G},        PairNC_ByPair{K});
        NCMatchCorr_Mirror{G} = cat(1, NCMatchCorr_Mirror{G}, PairNC_Mirror_ByPair{K});
    end
end

% ---- summary tables ----
fprintf('\nTask-period noise correlation (matched vs mismatched)\n');
fprintf('%-12s | %-8s | %5s | %8s | %8s\n', 'Group', 'Scheme', 'n', 'median', 'mean');
fprintf('%s\n', repmat('-', 1, 52));
for G = 1:nGroup
    V = NCMatchCorr{G};
    if ~isempty(V)
        fprintf('%-12s | %-8s | %5d | %8.4f | %8.4f\n', ...
            GroupLabels{G}, 'main', numel(V), median(V), mean(V));
    end
    VM = NCMatchCorr_Mirror{G};
    if ~isempty(VM)
        fprintf('%-12s | %-8s | %5d | %8.4f | %8.4f\n', ...
            GroupLabels{G}, 'mirror', numel(VM), median(VM), mean(VM));
    end
end

% ---- draw the two figures (matched / mismatched, two bars each) --------

% Draw MAIN noise-correlation figure --------------------------------------
NCMedian = nan(nGroup, 1);
NCSEM    = nan(nGroup, 1);
NCN      = zeros(nGroup, 1);
PVal_VsZero_NC = nan(nGroup, 1);
for G = 1:nGroup
    V = NCMatchCorr{G};
    V = V(~isnan(V));
    NCN(G) = numel(V);
    if isempty(V), continue; end
    PVal_VsZero_NC(G) = signrank(V);
    NCMedian(G)       = median(V);
    NCSEM(G)          = std(V) / sqrt(numel(V));
end

NCFig = figure('Position', [50 50 110 110]); hold on;
BarW = 0.5;
for G = 1:nGroup
    bar(G, NCMedian(G), BarW, ...
        'FaceColor', 'none', 'EdgeColor', MatchGroupColors(G, :), 'LineWidth', 0.75);
    errorbar(G, NCMedian(G), NCSEM(G), ...
        'LineStyle', 'none', 'Color', MatchGroupColors(G, :), 'CapSize', 4, 'LineWidth', 0.75);
    if ~isnan(PVal_VsZero_NC(G))
        P = PVal_VsZero_NC(G);
        if     P < 0.001, Star = '***';
        elseif P < 0.01,  Star = '**';
        elseif P < 0.05,  Star = '*';
        else              Star = 'ns';
        end
        if NCMedian(G) >= 0, VA = 'bottom'; else, VA = 'top'; end
        YStar = NCMedian(G) + sign(NCMedian(G) + eps) * NCSEM(G);
        text(G, YStar, Star, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', VA, 'FontName', 'Arial', 'FontSize', 6);
    end
end
yline(0, 'k:');
xlim([0.4 nGroup + 0.6]); ylim([-0.05 0.05]);
set(gca, 'XTick', 1:nGroup, 'XTickLabel', GroupLabels, ...
    'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 6);
ylabel('Noise correlation (r)', 'FontName', 'Arial', 'FontSize', 6);
YLim = ylim;
for G = 1:nGroup
    text(G, YLim(2), sprintf('n=%d', NCN(G)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'FontName', 'Arial', 'FontSize', 6);
end
saveas(NCFig, 'NC_MatchCorr_Median.svg');

% Draw MIRROR noise-correlation figure ------------------------------------
NCMedianM = nan(nGroup, 1);
NCSEMM    = nan(nGroup, 1);
NCNM      = zeros(nGroup, 1);
PVal_VsZero_NC_Mirror = nan(nGroup, 1);
for G = 1:nGroup
    V = NCMatchCorr_Mirror{G};
    V = V(~isnan(V));
    NCNM(G) = numel(V);
    if isempty(V), continue; end
    PVal_VsZero_NC_Mirror(G) = signrank(V);
    NCMedianM(G)             = median(V);
    NCSEMM(G)                = std(V) / sqrt(numel(V));
end

NCFigM = figure('Position', [50 50 110 110]); hold on;
for G = 1:nGroup
    bar(G, NCMedianM(G), BarW, ...
        'FaceColor', 'none', 'EdgeColor', MatchGroupColors(G, :), 'LineWidth', 0.75);
    errorbar(G, NCMedianM(G), NCSEMM(G), ...
        'LineStyle', 'none', 'Color', MatchGroupColors(G, :), 'CapSize', 4, 'LineWidth', 0.75);
    if ~isnan(PVal_VsZero_NC_Mirror(G))
        P = PVal_VsZero_NC_Mirror(G);
        if     P < 0.001, Star = '***';
        elseif P < 0.01,  Star = '**';
        elseif P < 0.05,  Star = '*';
        else              Star = 'ns';
        end
        if NCMedianM(G) >= 0, VA = 'bottom'; else, VA = 'top'; end
        YStar = NCMedianM(G) + sign(NCMedianM(G) + eps) * NCSEMM(G);
        text(G, YStar, Star, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', VA, 'FontName', 'Arial', 'FontSize', 6);
    end
end
yline(0, 'k:');
xlim([0.4 nGroup + 0.6]); ylim([-0.05 0.05]);
set(gca, 'XTick', 1:nGroup, 'XTickLabel', GroupLabels, ...
    'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 6);
ylabel('Noise correlation (r)', 'FontName', 'Arial', 'FontSize', 6);
YLim = ylim;
for G = 1:nGroup
    text(G, YLim(2), sprintf('n=%d', NCNM(G)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'FontName', 'Arial', 'FontSize', 6);
end
saveas(NCFigM, 'NC_MatchCorr_Mirror_Median.svg');

%%
% =====================================================================
%  SAME-MODALITY comparisons (NEW): I(A)-E(A) and I(V)-E(V)
%     For each scheme M, reproduces the main-scheme outputs:
%       - subgroup / pair-count diagnostic
%       - per-comparison summary table (feedback r, RW & PN)
%       - matched vs mismatched FEEDBACK correlation (RW / PN), 4 bars
%       - matched vs mismatched task-period NOISE correlation, 2 bars
%     Matched    = PV-go x Exc-go + PV-nogo x Exc-nogo   (Pairings 1,4)
%     Mismatched = PV-go x Exc-nogo + PV-nogo x Exc-go   (Pairings 2,3)
%
%  Outputs (3rd / 2nd index = scheme M):
%     MatchCorr_SameMod_ByOutcome {nGroup x nOutcome x nSameMod}
%     PVal_VsZero_Match_SameMod   [nGroup x nOutcome x nSameMod]
%     NCMatchCorr_SameMod         {nGroup x nSameMod}
%     PVal_VsZero_NC_SameMod      [nGroup x nSameMod]
%     SVG: "MatchCorr_<tag>_Median.svg", "NC_MatchCorr_<tag>_Median.svg"
%          with <tag> = IA-EA or IV-EV
% =====================================================================
MatchCorr_SameMod_ByOutcome = cell(nGroup, nOutLocal, nSameMod);
PVal_VsZero_Match_SameMod   = nan(nGroup, nOutLocal, nSameMod);
NCMatchCorr_SameMod         = cell(nGroup, nSameMod);
PVal_VsZero_NC_SameMod      = nan(nGroup, nSameMod);

for M = 1:nSameMod
    fprintf('\n=================== %s ===================\n', SameModLabels{M});

    % ---- subgroup counts per session ----
    SGL = SubGroupLabelsSameMod{M};
    fprintf('Per-session subgroup cell counts\n');
    fprintf('%-4s | %8s %8s %8s %8s\n', 'Sess', SGL{:});
    fprintf('%s\n', repmat('-', 1, 44));
    for S = 1:nSession
        fprintf('%-4d | %8d %8d %8d %8d\n', S, SubGroupCounts_SameMod(S, :, M));
    end
    fprintf('%s\n', repmat('-', 1, 44));
    fprintf('%-4s | %8d %8d %8d %8d\n', 'Sum', sum(SubGroupCounts_SameMod(:, :, M), 1));

    % ---- pair counts per comparison ----
    fprintf('\nPair counts per comparison (3D distance gate = %g um)\n', MaxPairDist);
    fprintf('%-22s | %8s | %8s\n', 'Comparison', 'all', 'within');
    fprintf('%s\n', repmat('-', 1, 46));
    for K = 1:nPair
        NGA = SubGroupCounts_SameMod(:, Pairings(K, 1), M);
        NGB = SubGroupCounts_SameMod(:, Pairings(K, 2), M);
        fprintf('%-22s | %8d | %8d\n', PairLabelsSameMod{M}{K}, ...
            sum(NGA .* NGB), sum(PairCountWithin_SameMod(:, K, M)));
    end

    % ---- per-comparison feedback-correlation summary ----
    fprintf('\n%-22s | %-16s | %5s | %8s | %8s\n', ...
        'Comparison', 'Outcome', 'n', 'median', 'mean');
    fprintf('%s\n', repmat('-', 1, 70));
    for C = 1:nOutLocal
        for K = 1:nPair
            V = PairCorr_SameMod_ByOutcome{K, C, M};
            if isempty(V), continue; end
            fprintf('%-22s | %-16s | %5d | %8.3f | %8.3f\n', ...
                PairLabelsSameMod{M}{K}, OutLabels{C}, numel(V), median(V), mean(V));
        end
    end

    % ---- pool matched / mismatched (feedback per outcome; NC no outcome) ----
    for G = 1:nGroup
        for K = GroupPairIdx{G}
            for C = 1:nOutLocal
                MatchCorr_SameMod_ByOutcome{G, C, M} = cat(1, ...
                    MatchCorr_SameMod_ByOutcome{G, C, M}, PairCorr_SameMod_ByOutcome{K, C, M});
            end
            NCMatchCorr_SameMod{G, M} = cat(1, NCMatchCorr_SameMod{G, M}, PairNC_SameMod_ByPair{K, M});
        end
    end

    % ---- stats: feedback (RW/PN) matched vs mismatched ----
    SMMedian = nan(nGroup, nOutLocal);
    SMSEM    = nan(nGroup, nOutLocal);
    SMN      = zeros(nGroup, nOutLocal);
    fprintf('\nFeedback correlation, matched vs mismatched (%s)\n', SameModLabels{M});
    fprintf('%-12s | %-16s | %5s | %8s | %8s | %9s\n', ...
        'Group', 'Outcome', 'n', 'median', 'mean', 'p(vs0)');
    fprintf('%s\n', repmat('-', 1, 72));
    for G = 1:nGroup
        for C = 1:nOutLocal
            V = MatchCorr_SameMod_ByOutcome{G, C, M};
            V = V(~isnan(V));
            SMN(G, C) = numel(V);
            if isempty(V), continue; end
            PVal_VsZero_Match_SameMod(G, C, M) = signrank(V);
            SMMedian(G, C) = median(V);
            SMSEM(G, C)    = std(V) / sqrt(numel(V));
            fprintf('%-12s | %-16s | %5d | %8.4f | %8.4f | %9.4g\n', ...
                GroupLabels{G}, OutLabels{C}, numel(V), median(V), mean(V), ...
                PVal_VsZero_Match_SameMod(G, C, M));
        end
    end

    % ---- figure: feedback matched/mismatched (same style as MatchCorr) ----
    SMFig = figure('Position', [50 50 90 90]); hold on;
    BarW     = 0.38;
    OutcomeX = 1:nOutLocal;
    for G = 1:nGroup
        XPos = OutcomeX + (G - 1.5) * (BarW + 0.03);
        bar(XPos, SMMedian(G, :), BarW, ...
            'FaceColor', 'none', 'EdgeColor', MatchGroupColors(G, :), 'LineWidth', 0.75);
        errorbar(XPos, SMMedian(G, :), SMSEM(G, :), ...
            'LineStyle', 'none', 'Color', MatchGroupColors(G, :), 'CapSize', 4, 'LineWidth', 0.75);
        for C = 1:nOutLocal
            P = PVal_VsZero_Match_SameMod(G, C, M);
            if isnan(P), continue; end
            if     P < 0.001, Star = '***';
            elseif P < 0.01,  Star = '**';
            elseif P < 0.05,  Star = '*';
            else              Star = 'ns';
            end
            YStar = SMMedian(G, C) + sign(SMMedian(G, C) + eps) * SMSEM(G, C);
            if SMMedian(G, C) >= 0, VA = 'bottom'; else, VA = 'top'; end
            text(XPos(C), YStar, Star, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', VA, 'FontName', 'Arial', 'FontSize', 6);
        end
    end
    xlim([0.4 2.6]); ylim([-0.15 0.15]);
    yline(0, 'k:');
    set(gca, 'XTick', OutcomeX, 'XTickLabel', {'RW   ', 'PN   '}, ...
        'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 6);
    ylabel('Activity correlation (r)', 'FontName', 'Arial', 'FontSize', 6);
    YLim = ylim;
    for G = 1:nGroup
        XPos = OutcomeX + (G - 1.5) * (BarW + 0.03);
        for C = 1:nOutLocal
            text(XPos(C), YLim(2), sprintf('n=%d', SMN(G, C)), ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
                'FontName', 'Arial', 'FontSize', 6);
        end
    end
    saveas(SMFig, ['MatchCorr_' SameModTags{M} '_Median.svg']);

    % ---- stats: noise correlation matched vs mismatched ----
    SNMedian = nan(nGroup, 1);
    SNSEM    = nan(nGroup, 1);
    SNN      = zeros(nGroup, 1);
    fprintf('\nTask-period noise correlation, matched vs mismatched (%s)\n', SameModLabels{M});
    fprintf('%-12s | %5s | %8s | %8s | %9s\n', 'Group', 'n', 'median', 'mean', 'p(vs0)');
    fprintf('%s\n', repmat('-', 1, 52));
    for G = 1:nGroup
        V = NCMatchCorr_SameMod{G, M};
        V = V(~isnan(V));
        SNN(G) = numel(V);
        if isempty(V), continue; end
        PVal_VsZero_NC_SameMod(G, M) = signrank(V);
        SNMedian(G) = median(V);
        SNSEM(G)    = std(V) / sqrt(numel(V));
        fprintf('%-12s | %5d | %8.4f | %8.4f | %9.4g\n', ...
            GroupLabels{G}, numel(V), median(V), mean(V), PVal_VsZero_NC_SameMod(G, M));
    end

    % ---- figure: noise matched/mismatched (same style as NC_MatchCorr) ----
    SNFig = figure('Position', [50 50 110 110]); hold on;
    BarW = 0.5;
    for G = 1:nGroup
        bar(G, SNMedian(G), BarW, ...
            'FaceColor', 'none', 'EdgeColor', MatchGroupColors(G, :), 'LineWidth', 0.75);
        errorbar(G, SNMedian(G), SNSEM(G), ...
            'LineStyle', 'none', 'Color', MatchGroupColors(G, :), 'CapSize', 4, 'LineWidth', 0.75);
        P = PVal_VsZero_NC_SameMod(G, M);
        if ~isnan(P)
            if     P < 0.001, Star = '***';
            elseif P < 0.01,  Star = '**';
            elseif P < 0.05,  Star = '*';
            else              Star = 'ns';
            end
            if SNMedian(G) >= 0, VA = 'bottom'; else, VA = 'top'; end
            YStar = SNMedian(G) + sign(SNMedian(G) + eps) * SNSEM(G);
            text(G, YStar, Star, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', VA, 'FontName', 'Arial', 'FontSize', 6);
        end
    end
    yline(0, 'k:');
    xlim([0.4 nGroup + 0.6]); ylim([-0.1 0.1]);
    set(gca, 'XTick', 1:nGroup, 'XTickLabel', GroupLabels, ...
        'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 6);
    ylabel('Noise correlation (r)', 'FontName', 'Arial', 'FontSize', 6);
    YLim = ylim;
    for G = 1:nGroup
        text(G, YLim(2), sprintf('n=%d', SNN(G)), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'FontName', 'Arial', 'FontSize', 6);
    end
    saveas(SNFig, ['NC_MatchCorr_' SameModTags{M} '_Median.svg']);
end

% =====================================================================
%  Cell-type composition by unisensory response profile (H == +1)
%     Classifies every cell into one of 10 mutually exclusive types from
%     its unisensory activation pattern in H_Data (rows 1-4 = Vgo, Vng,
%     Ago, Ang). "Responsive" = H == +1 (significant INCREASE) only;
%     suppression (-1) and non-significant (0) both count as non-responsive
%     here. Multisensory cues are NOT used. Proportions are reported
%     separately for PV (Red == 1) and non-PV (Red == 0) populations.
%
%     Types (V = [Vgo Vng] activation, A = [Ago Ang] activation):
%        1  Vgo-selective   Vgo only,  no auditory
%        2  Vng-selective   Vng only,  no auditory
%        3  Vboth           Vgo & Vng, no auditory
%        4  Ago-selective   Ago only,  no visual
%        5  Ang-selective   Ang only,  no visual
%        6  Aboth           Ago & Ang, no visual
%        7  Multi-dual      exactly 1 visual + 1 auditory (total 2)
%        8  Multi-triple    total 3 (2V+1A or 1V+2A)
%        9  all             all four cues
%        10 silent          none of the four cues
%
%  Outputs:
%     CellTypeLabels {1 x 10}
%     CellTypeId     [1 x nCellTotal]  type index (1..10) per cell
%     nCell_PV       [10 x 1]          count per type, PV cells (row per type)
%     nCell_NonPV    [10 x 1]          count per type, non-PV cells
%     (printed as a counts table; no fractions, no plot)
% =====================================================================
DirResp = 1;                                    % H == +1 counts as responsive

RespMat = (H_Data(1:4, :) == DirResp);          % [4 x nCell] logical: Vgo Vng Ago Ang
VgoR = RespMat(1, :);  VngR = RespMat(2, :);
AgoR = RespMat(3, :);  AngR = RespMat(4, :);

nV = VgoR + VngR;                               % # responsive visual cues (0..2)
nA = AgoR + AngR;                               % # responsive auditory cues (0..2)
nTot = nV + nA;                                 % total responsive cues (0..4)

nCellTot  = size(H_Data, 2);
CellTypeId = zeros(1, nCellTot);

% ---- assign each cell to exactly one type ----
CellTypeId(nTot == 0)                         = 10;  % silent
CellTypeId(nA == 0 & VgoR & ~VngR)            = 1;   % Vgo-selective
CellTypeId(nA == 0 & VngR & ~VgoR)            = 2;   % Vng-selective
CellTypeId(nA == 0 & VgoR &  VngR)            = 3;   % Vboth
CellTypeId(nV == 0 & AgoR & ~AngR)            = 4;   % Ago-selective
CellTypeId(nV == 0 & AngR & ~AgoR)            = 5;   % Ang-selective
CellTypeId(nV == 0 & AgoR &  AngR)            = 6;   % Aboth
CellTypeId(nTot == 4)                         = 9;   % all
CellTypeId(nV >= 1 & nA >= 1 & nTot == 2)     = 7;   % Multi-dual
CellTypeId(nV >= 1 & nA >= 1 & nTot == 3)     = 8;   % Multi-triple

CellTypeLabels = {'Vgo-sel', 'Vng-sel', 'Vboth', 'Ago-sel', 'Ang-sel', ...
                  'Aboth', 'Multi-dual', 'Multi-triple', 'all', 'silent'};
nType = numel(CellTypeLabels);

% ---- sanity: every cell classified exactly once ----
if any(CellTypeId == 0)
    warning('%d cell(s) left unclassified in cell-type composition.', ...
        sum(CellTypeId == 0));
end

% ---- counts per population ----
%   nCell_PV, nCell_NonPV : [nType x 1] column vectors, one row per cell
%     type (row order = CellTypeLabels).
IsPV = logical(Red(:)');                        % [1 x nCell], 1 = PV
PopMask = {IsPV, ~IsPV};                        % row 1 = PV, row 2 = non-PV
PopLabels = {'PV', 'non-PV'};

nCell_PV    = zeros(nType, 1);                   % counts per type, PV cells
nCell_NonPV = zeros(nType, 1);                   % counts per type, non-PV cells
for T = 1:nType
    nCell_PV(T)    = sum(CellTypeId == T & PopMask{1});
    nCell_NonPV(T) = sum(CellTypeId == T & PopMask{2});
end

nPop_PV    = sum(PopMask{1});
nPop_NonPV = sum(PopMask{2});

% ---- summary table (counts) ----
fprintf('\nCell-type composition (H == +1 responsive; unisensory cues)\n');
fprintf('%-13s | %8s (n=%4d) | %8s (n=%4d)\n', 'Type', ...
    PopLabels{1}, nPop_PV, PopLabels{2}, nPop_NonPV);
fprintf('%s\n', repmat('-', 1, 44));
for T = 1:nType
    fprintf('%-13s | %14d | %14d\n', CellTypeLabels{T}, ...
        nCell_PV(T), nCell_NonPV(T));
end
