%% =====================================================================
%  FIGURE 2f, 2g, 2h, 2i (naive state)
%
%  Naive counterpart of Fig_2fghi_S2_ExcImgExpert_MultisensoryPair.m. It
%  classifies the cells of the naive sessions and writes
%  "<Area> Naive Passive Result.mat", which
%  Fig_2fghi_MultisensoryModulation.m reads for the naive panels.
%  Its spatial map keeps only cells inside the area map; Figure S1b,c are
%  drawn by Fig_S1bc_CellFractionMaps.m in the Figure 1 folder.
%  The code is the lab script; only this note and the data path were added.
%% =====================================================================

%% =====================================================================
%  ExcImg_Naive  --  Naive passive imaging pipeline
%  ---------------------------------------------------------------------
%  WHAT IT DOES
%    Merges suite2p-processed calcium data across sessions for one area
%    (PPC / V2AM / V1), computes per-cell response amplitudes and
%    significance for the 8 passive stimuli, classifies cells by which
%    cues drive them, and draws quick check plots (spatial map, uni-vs-
%    multi pair comparison).
%
%  RUN FROM
%    A folder containing one .mat per naive session. Each .mat provides:
%      EventSldF{plane}{stim}   [time x cells x trials]  dF/F PSTH
%      Position{plane}          [cells x 2]  ROI centroid (row, col) px
%      CellSpatialInfo{plane}   ROI footprints
%      Mask                     [512 x 512] area labels (1 PPC, 2 V2AM)
%      ImgHz, nPSTH, PSTHCutTime
%
%  STIMULUS ROWS (used everywhere below, and in the Expert / MMI scripts)
%      1 V_GO   2 V_NG   3 A_GO   4 A_NG
%      5 AV_GO  6 AV_NG  7 MM AgoVng (A_GO+V_NG)  8 MM VgoAng (V_GO+A_NG)
%
%  OUTPUT (created under 'Result <Area>/')
%    Collected Data <Area>.mat          merged per-cell data (Part 1)
%    Passive Result/
%      00 Spatial analysis/*.svg        fraction of responsive cells per FOV grid
%      01 Multisensory pair comparison/*.svg   uni vs AV scatter/bar/PSTH
%      <Area> Naive Passive Result.mat  one struct (<Area>NaiveVars) with
%                                       everything the MMI script needs:
%                                       MergedH, MergedAmp, MergedIndAmp,
%                                       NoiseLevel, Target (row order)
%
%  STATS
%    Per cell & stimulus: amplitude = mean(0..Post s) - mean(-Pre..0 s)
%    per trial. One-sample test vs 0: t-test if n >= MinTrialsForSW and
%    Shapiro-Wilk says normal, otherwise signrank. H = +1 / 0 / -1.
%
%  External helpers: NoBoundaryMask, swtest, errorshade
%  Local function : ClassifyCellTypes (end of file)
% =====================================================================

clear variables; close all; clc;
 set(0, 'DefaultFigureVisible', 'off');
%% --------------------------- USER SETTINGS ---------------------------
TargetArea            = 1;              % 1 = PPC, 2 = V2AM, 3 = V1
AreaName              = {'PPC','V2AM','V1'};
 
ExcludeNearBoundary   = 0;              % 1 = drop cells near area boundary
UmPerPixel            = 666/512;        % FOV scale
BoundaryUm            = 40;             % boundary exclusion distance (um)
 
% Main target trial types: [TrialType, Subtype]
Target                = [1 1; 2 1; 3 1; 4 1; 5 1; 6 1; 7 1; 8 1];
 
Pre                   = 0.5;            % baseline window before stim (s)
Post                  = 1;              % response window after stim (s)
 
CorrTime              = [-2 0];         % window for noise/signal corr (s)
NoiseLevelTime        = [-2 0];         % window for noise level (s)
PerctileForNoiseLvl   = 10;             % percentile used as noise floor
 
PThresh               = 0.05;           % significance threshold
MinTrialsForSW        = 7;              % below this, skip Shapiro-Wilk -> signrank
 
 
%% --------------------- INITIALIZE ACCUMULATORS -----------------------
MergedNoiseLevelPerc  = [];
MergedNoiseLevelMed   = [];
MergedNoiseLevelAvg   = [];
 
CellOrig              = [];
MergedPosition        = [];
MergedROI             = [];
 
MergedAmp             = [];
MergedIndAmp          = [];
MergedH               = [];
 
% One cell array per trial type for population-averaged traces
MergedF               = cell(size(Target,1),1);
for iTarget = 1:size(Target,1)
    MergedF{iTarget,1} = [];
end
 
 
%% ===================== LOOP THROUGH SESSIONS =========================
% Example data, and helper functions (errorshade) beside this code
CodeDir = fileparts(mfilename('fullpath'));
addpath(CodeDir);
% Example data are shared with Figure 1. Results go to 'Result/01 Naive' in this folder.
DataDir = fullfile(fileparts(CodeDir), 'Figure 1 and S1', 'Example Data', '01 Naive');
if ~isfolder(fullfile(CodeDir, 'Result', '01 Naive')), mkdir(fullfile(CodeDir, 'Result', '01 Naive')); end
cd(fullfile(CodeDir, 'Result', '01 Naive'));
AreaFolder = {'PPC','PPC','V1'};   % V2AM cells are in the PPC sessions
Mat = dir(fullfile(DataDir, AreaFolder{TargetArea}, '*.mat'));
assert(~isempty(Mat), 'No session files in %s', DataDir);
 
for MatIdx = 1:numel(Mat)
    fprintf('Processing session %d / %d : %s\n', MatIdx, numel(Mat), Mat(MatIdx).name);
    load(fullfile(Mat(MatIdx).folder, Mat(MatIdx).name));

    % Per-session containers. InputF/Region/SortedCell are rebuilt per
    % plane, so they must be cleared here (plane count can differ).
    clearvars InputF Region SortedCell
    WholeF = cell(size(Target,1), max(Target(:,2)));
    for iTarget = 1:size(Target,1)
        WholeF{Target(iTarget,1), Target(iTarget,2)} = [];
    end
 
    FToBeUsed = EventSldF;
 
    %% ------------------ SELECT CELLS BY TARGET AREA ------------------
    if TargetArea < 3
        if ExcludeNearBoundary == 1
            disp('Removing cells near the area boundary.');
            Mask = NoBoundaryMask(Mask, BoundaryUm, UmPerPixel);
        end
 
        % For each plane/imaging block, keep cells whose centroid sits in target area
        for iPlane = 1:numel(Position)
            for iCell = 1:size(Position{iPlane},1)
                Region{1,iPlane}(iCell,1) = Mask(Position{iPlane}(iCell,1), ...
                                                 Position{iPlane}(iCell,2));
            end
            SortedCell{iPlane} = find(Region{iPlane} == TargetArea);
 
            for iType = 1:numel(FToBeUsed{iPlane})
                InputF{iPlane}{iType,1} = FToBeUsed{iPlane}{iType}(:, SortedCell{iPlane}, :);
            end
 
            MergedPosition = cat(1, MergedPosition, Position{iPlane}(SortedCell{iPlane}, :));
            MergedROI      = cat(1, MergedROI, single(CellSpatialInfo{iPlane}(SortedCell{iPlane},:,:)));
        end
    else
        % V1: use everything
        InputF = FToBeUsed;
        for iPlane = 1:numel(Position)
            MergedPosition = cat(1, MergedPosition, Position{iPlane});
            MergedROI      = cat(1, MergedROI, single(CellSpatialInfo{iPlane}));
        end
    end

    %% ------------------ CONCATENATE ACROSS PLANES --------------------
    for iPlane = 1:numel(InputF)
        CellOrig = cat(2, CellOrig, ...
            [zeros(1,size(InputF{iPlane}{1},2)) + MatIdx; ...
             zeros(1,size(InputF{iPlane}{1},2)) + iPlane]);
 
        for iTarget = 1:size(Target,1)
            x = Target(iTarget,1); y = Target(iTarget,2);
            WholeF{x,y} = cat(2, WholeF{x,y}, InputF{iPlane}{x,y});
            % NOTE: optional smoothing (kept commented as in original):
            % WholeF{x,y} = cat(2, WholeF{x,y}, smoothdata(InputF{iPlane}{x,y},1,'gaussian',3));
        end
    end
 
    %% ------------------ NOISE & SIGNAL CORRELATIONS ------------------
    FConcatSC     = [];
    FConcatNC     = [];
    FNoiseLevel   = [];
 
    nCorr         = round(CorrTime .* ImgHz);
    nNoise        = round(NoiseLevelTime .* ImgHz);
 
    BinCorr       = nPSTH(1)+1+nCorr(1)  : nPSTH(1)+nCorr(2);
    BinNoiseLevel = nPSTH(1)+1+nNoise(1) : nPSTH(1)+nNoise(2);
 
    for x = 1:size(WholeF,1)
        if ~isempty(WholeF{x})
            for iTrial = 1:size(WholeF{x},3)
                % Noise correlation: subtract trial-mean (signal) first
                FConcatNC   = cat(1, FConcatNC, ...
                    WholeF{x}(BinCorr,:,iTrial) - nanmean(WholeF{x}(BinCorr,:,:),3));
 
                % Signal correlation: keep raw response
                FConcatSC   = cat(1, FConcatSC, WholeF{x}(BinCorr,:,iTrial));
 
                % Noise level: baseline window, per-trial demeaned
                FNoiseLevel = cat(1, FNoiseLevel, ...
                    WholeF{x}(BinNoiseLevel,:,iTrial) - nanmean(WholeF{x}(BinNoiseLevel,:,iTrial),1));
            end
        end
    end
 
    NCConcat{MatIdx,1} = corrcoef(FConcatNC);
    SCConcat{MatIdx,1} = corrcoef(FConcatSC);
    NCConcat{MatIdx}(NCConcat{MatIdx} == 1) = nan;          % blank self-correlations
    SCConcat{MatIdx}(SCConcat{MatIdx} == 1) = nan;
 
    %% ------------------ PER-CELL AMPLITUDES & STATS ------------------
    TempAvgAmp = [];
    clearvars TempIndAmp
 
    nBaseline  = nPSTH(1)-round(Pre*ImgHz)+1 : nPSTH(1);
    nResponse  = nPSTH(1)+1 : nPSTH(1)+round(Post*ImgHz);
 
    for iTarget = 1:size(Target,1)
        x = Target(iTarget,1); y = Target(iTarget,2);
        Amp = [];
 
        for iTrial = 1:size(WholeF{x,y},3)
            % Trial-by-trial amplitude = mean(response) - mean(baseline)
            Amp(iTrial,:) = nanmean(WholeF{x,y}(nResponse,:,iTrial),1) ...
                          - nanmean(WholeF{x,y}(nBaseline,:,iTrial),1);
        end
 
        % Population-averaged traces (trial-averaged per cell)
        MergedF{iTarget,1} = cat(2, MergedF{iTarget,1}, nanmean(WholeF{x,y},3));
 
        % Per-cell amplitude vectors (kept for later resampling/stats)
        for iCell = 1:size(Amp,2)
            TempIndAmp{iTarget,iCell} = Amp(:,iCell);
        end
 
        AvgAmp     = median(Amp, 1, 'omitnan');
        TempAvgAmp = cat(1, TempAvgAmp, AvgAmp);
 
        % One-sample test vs 0 (t-test only if enough trials AND normal)
        for iCell = 1:size(Amp,2)
            if size(Amp,1) >= MinTrialsForSW && swtest(Amp(:,iCell)) == 0
                [~, PVal] = ttest(Amp(:,iCell));
            else
                PVal      = signrank(Amp(:,iCell));
            end
 
            if PVal >= PThresh
                H{MatIdx}(iTarget,iCell) = 0;
            elseif PVal < PThresh && median(Amp(:,iCell)) > 0
                H{MatIdx}(iTarget,iCell) = 1;
            elseif PVal < PThresh && median(Amp(:,iCell)) < 0
                H{MatIdx}(iTarget,iCell) = -1;
            end
        end
    end
 
    MergedAmp    = cat(2, MergedAmp, TempAvgAmp);
    MergedIndAmp = [MergedIndAmp TempIndAmp];
    MergedH      = cat(2, MergedH, H{MatIdx});
 
    %% ------------------ SESSION-LEVEL NOISE FLOOR --------------------
    Noise{MatIdx} = std(FNoiseLevel, 0, 1);
 
    NoisePerc = prctile(Noise{MatIdx}, PerctileForNoiseLvl);
    NoiseMed  = median(Noise{MatIdx});
    NoiseAvg  = nanmean(Noise{MatIdx});
 
    MergedNoiseLevelPerc = cat(2, MergedNoiseLevelPerc, zeros(1,size(TempAvgAmp,2)) + NoisePerc);
    MergedNoiseLevelMed  = cat(2, MergedNoiseLevelMed,  zeros(1,size(TempAvgAmp,2)) + NoiseMed);
    MergedNoiseLevelAvg  = cat(2, MergedNoiseLevelAvg,  zeros(1,size(TempAvgAmp,2)) + NoiseAvg);
end
 
 
%% ===================== SAVE COLLECTED DATA ===========================
mkdir(['Result ' AreaName{TargetArea}]);
cd(['Result ' AreaName{TargetArea}]);
 
% Drop loop-local / temporary variables before saving
clearvars -except MergedH MergedIndAmp MergedAmp MergedF ImgHz PSTHCutTime ...
                  MergedPosition nPSTH Mask Pre Post TargetArea AreaName ...
                  MergedROI NCConcat SCConcat CorrTime Target PThresh MinTrialsForSW ...
                  MergedNoiseLevelAvg MergedNoiseLevelMed MergedNoiseLevelPerc;
 
save(['Collected Data ' AreaName{TargetArea} '.mat'], '-v7.3');
 
 
%% ===================== PART 2: LOAD COLLECTED DATA ===================
%  Everything below works on the merged data only (re-runnable from here).
clear variables;
 
Mat = dir('*Collected Data*');
load(Mat(1).name);
 
mkdir('Passive Result');
cd('Passive Result');
 
NoiseLevel = MergedNoiseLevelPerc;
 
% Trim to the variables actually used downstream
clearvars -except MergedH MergedIndAmp MergedAmp MergedF ImgHz PSTHCutTime ...
                  MergedPosition nPSTH Mask Pre Post TargetArea AreaName ...
                  MergedROI NoiseLevel Target PThresh MinTrialsForSW;
 
 
%% ===================== CELL-TYPE CLASSIFICATION ======================
%  Local function ClassifyCellTypes (end of file; same logic as ExcImg_Expert).
%  Bin 1 = >=1 sig. increase, Bin 2 = decreases only, Bin 3 = silent
%  (NaN-safe). Inc cells are split by uni-cue pattern (rows 1-4); cells
%  with no uni increase go to ListOnlyMulti and are sub-typed by rows 5-8.
HData = MergedH;
C = ClassifyCellTypes(HData);              % UniRows = 1:4, MultiRows = 5:8

% Unpack so the downstream pair-comparison / archive code is unchanged
IncDecList    = C.IncDecList;    NCellIncDec = C.NCellIncDec;
HSort         = C.HSort;         ListOnlyMulti = C.ListOnlyMulti;
ListVgo       = C.ListVgo;       ListVng     = C.ListVng;
ListAgo       = C.ListAgo;       ListAng     = C.ListAng;
ListVBoth     = C.ListVBoth;     ListABoth   = C.ListABoth;
ListVgoAgo    = C.ListVgoAgo;    ListVngAng  = C.ListVngAng;
ListVgoAng    = C.ListVgoAng;    ListVngAgo  = C.ListVngAgo;
ListV_Ago     = C.ListV_Ago;     ListV_Ang   = C.ListV_Ang;
ListA_Vgo     = C.ListA_Vgo;     ListA_Vng   = C.ListA_Vng;
ListAll       = C.ListAll;
NCellType     = C.NCellType;     MultiOnly   = C.MultiOnly;
Class1        = C.Class1;        Class2      = C.Class2;

 
 
%% ---- BROAD MULTISENSORY GROUPING (matched / mismatched / both) ------
%  Among uni-driven cells: responds to a matched V+A pair, a mismatched
%  pair, or both. Sanity check: must equal NCellType(7:9).
HSort = HData(:, IncDecList{1});
Dir   = 1;
 
ListMultiMgo   = IncDecList{1}(HSort(1,:)==Dir & HSort(3,:)==Dir);     % matched go
ListMultiMng   = IncDecList{1}(HSort(2,:)==Dir & HSort(4,:)==Dir);     % matched no-go
ListMultiMMVgo = IncDecList{1}(HSort(1,:)==Dir & HSort(4,:)==Dir);     % mismatched
ListMultiMMAgo = IncDecList{1}(HSort(2,:)==Dir & HSort(3,:)==Dir);     % mismatched
 
ListMultiM     = unique([ListMultiMgo ListMultiMng]);                  % matched-responsive
ListMultiMM    = unique([ListMultiMMVgo ListMultiMMAgo]);              % mismatched-responsive
ListMultiBoth  = intersect(ListMultiM, ListMultiMM);
ListMultiM     = setdiff(ListMultiM, ListMultiBoth);
ListMultiMM    = setdiff(ListMultiMM, ListMultiBoth);
 
NCellTypeMulti = [numel(ListMultiM); numel(ListMultiBoth); numel(ListMultiMM)];
 
if sum(NCellType(7:9)) ~= sum(NCellTypeMulti)
    error('Matched/mismatched partition mismatch.');
end
 
 
%% ===================== SPATIAL MAP OF CELL TYPES =====================
%  % of cells per 128-px grid square that increase to each uni cue.
mkdir('00 Spatial analysis');
cd('00 Spatial analysis');
close all;

Name = {'Vgo','Vng','Ago','Ang','Mgo','Mng','MMago','MMvgo'};
NameForLabel = {'V_{G}','V_{NG}','A_{G}','A_{NG}','M_{G}','M_{NG}','MM_{A}','MM_{V}'};
GridSize = 128;
 
% Total cells per FOV grid cell (for normalization)
TotalCellPosition = zeros(512/GridSize, 512/GridSize);
for iX = 1:512/GridSize
    for iY = 1:512/GridSize
        XRange = [(iX-1)*GridSize, iX*GridSize];
        YRange = [(iY-1)*GridSize, iY*GridSize];
        TotalCellPosition(iX,iY) = numel(find( ...
            MergedPosition(:,1) > XRange(1) & MergedPosition(:,1) <= XRange(2) & ...
            MergedPosition(:,2) > YRange(1) & MergedPosition(:,2) <= YRange(2)));
    end
end
 
% Cells that significantly increase to each of the 4 unisensory stimuli
PositionTarget = cell(4,1);
for iStim = 1:4
    PositionTarget{iStim,1} = find(MergedH(iStim,:) == 1);
end
 
FigSpatial = figure('Position',[50 50 420 400]); hold on;
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
 
CellTypePosition = cell(numel(PositionTarget),1);
 
for iStim = 1:numel(PositionTarget)
    CellTypePosition{iStim} = zeros(512/GridSize, 512/GridSize);
    CurrTypePosition         = MergedPosition(PositionTarget{iStim}, :);
 
    for iX = 1:512/GridSize
        for iY = 1:512/GridSize
            XRange = [(iX-1)*GridSize, iX*GridSize];
            YRange = [(iY-1)*GridSize, iY*GridSize];
            CellTypePosition{iStim}(iX,iY) = numel(find( ...
                CurrTypePosition(:,1) > XRange(1) & CurrTypePosition(:,1) <= XRange(2) & ...
                CurrTypePosition(:,2) > YRange(1) & CurrTypePosition(:,2) <= YRange(2)));
        end
    end
 
    CellTypePosition{iStim} = CellTypePosition{iStim} ./ TotalCellPosition * 100;
 
    nexttile;
    imagesc(CellTypePosition{iStim}, [0 30]);
    colormap('jet'); colorbar;
    xticks([]); yticks([]);
    title(NameForLabel{iStim}, 'Color', 'k');
    set(gca,'TickDir','out','FontName','Arial','FontSize',6);
    box off;
end
 
saveas(FigSpatial, 'CellType Spatial Map.svg');
cd ../
 
 
%% ===================== MULTISENSORY PAIR COMPARISON ==================
%  Quick check plots only (cell pools are looser than in the MMI script):
%  for each uni cue, cells increasing to it -> scatter uni vs matched /
%  mismatched AV amplitude, bar of means, baseline-subtracted PSTH.
close all; clearvars MMIUni
 
mkdir('01 Multisensory pair comparison');
cd('01 Multisensory pair comparison');
 
% Pair(i,:) = [Unisensory_Index, Multi_Match_Index, Multi_Mismatch_Index]
Pair      = [1 5 8; ...
             2 6 7; ...
             3 5 7; ...
             4 6 8];
 
AxisLim   = [-25 50];
IncColor  = [0.4940 0.1840 0.5560];
DecColor  = [0.4660 0.6740 0.1880]; %#ok<NASGU>  (kept for downstream use)
 
Color     = [255   0   0; ...
             243 152   0; ...
               0   0 255; ...
               0 152 243; ...
             255   0 255; ...
             128   0 128; ...
               0   0   0; ...
               0   0   0] ./ 255;
 
clearvars IncP UniMultiCom MMIUni MMIUniMod IncF
 
for iPair = 1:4
    % Pick the unisensory-driven cell pool that matches this row
    switch iPair
        case 1, CellIdx = [ListVgo  ListVBoth];
        case 2, CellIdx = [ListVng  ListVBoth];
        case 3, CellIdx = [ListAgo  ListABoth];
        case 4, CellIdx = [ListAng  ListABoth];
    end
 
    TargetH   = HData(:, CellIdx);
    TargetAmp = MergedAmp(:, CellIdx);
    IncIdx    = find(TargetH(iPair,:) == 1);
    NoiseAll  = NoiseLevel(1, CellIdx);
    NoiseInc  = NoiseAll(IncIdx);
 
    %% ---- Scatter (Uni vs Multi) + bar plot ----
    FigPair = figure('Position',[50 50 360 110]); hold on;
 
    for iCol = 1:2
        subplot(1,3,iCol); hold on;
 
        IncX = TargetAmp(Pair(iPair,1),   IncIdx);
        IncY = TargetAmp(Pair(iPair,iCol+1), IncIdx);
 
        scatter(IncX, IncY, 10, 'MarkerEdgeColor','none','MarkerFaceColor',IncColor);
        alpha(0.2);
 
        IncP(iPair,iCol) = signrank(IncX, IncY);
        text(5, -15, ['P = ' num2str(IncP(iPair,iCol), '%.4f')], ...
             'FontSize',8,'Color',IncColor);
 
        xlim(AxisLim); ylim(AxisLim);
        set(gca,'TickDir','out','FontName','Arial','FontSize',6);
        xlabel([NameForLabel{Pair(iPair,1)}    ' amplitude, \DeltaF/F(%)'], 'FontName','Arial','FontSize',6);
        ylabel([NameForLabel{Pair(iPair,iCol+1)} ' amplitude, \DeltaF/F(%)'], 'FontName','Arial','FontSize',6);
 
        line(AxisLim, AxisLim, 'lineWidth',0.5,'Color',[0.5 0.5 0.5]);
        line([0 0],   AxisLim, 'lineWidth',0.5,'Color',[0.5 0.5 0.5]);
        line(AxisLim, [0 0],   'lineWidth',0.5,'Color',[0.5 0.5 0.5]);
    end
 
    % Bar of mean amplitudes for the 3 trial types
    clearvars IncBarData;
    for iCol = 1:size(Pair,2)
        IncBarData(iCol,:) = TargetAmp(Pair(iPair,iCol), IncIdx);
    end
    UniMultiCom{iPair} = IncBarData;
 
    IncAvg = nanmean(IncBarData, 2);
    IncSem = nanstd(IncBarData, 0, 2) ./ sqrt(size(IncBarData,2));
 
    subplot(1,3,3); hold on;
    bar(IncAvg, 'EdgeColor', IncColor, 'lineWidth', 1, 'FaceColor', 'none');
    errorbar(1:3, IncAvg, IncSem, IncSem, ...
             'CapSize',3,'Color',IncColor,'LineWidth',0.75,'LineStyle','none');
 
    xlim([0.4 3.6]); xticks(1:3);
    xticklabels({NameForLabel{Pair(iPair,1)}, NameForLabel{Pair(iPair,2)}, NameForLabel{Pair(iPair,3)}});
    set(gca,'TickDir','out','FontName','Arial','FontSize',6);
    ylabel('Response amplitude, \DeltaF/F(%)','FontName','Arial','FontSize',6);
    xlabel('Trial type','FontName','Arial','FontSize',6);
 
    % Multisensory Modulation Index (raw & noise-normalized)
    for iCol = 1:2
        MMIUni{iPair,1}(iCol,:)    = (IncBarData(iCol+1,:) - IncBarData(1,:)) ./  IncBarData(1,:)            .* 100;
        MMIUniMod{iPair,1}(iCol,:) = (IncBarData(iCol+1,:) - IncBarData(1,:)) ./ (IncBarData(1,:) + NoiseInc) .* 100;
    end
 
    saveas(FigPair, [num2str(iPair) ' ' Name{Pair(iPair,1)} '-' Name{Pair(iPair,2)} '-' Name{Pair(iPair,3)} ' Multisensory.svg']);
 
    %% ---- PSTH (baseline-subtracted, mean ± SEM) ----
    for iCol = 1:size(Pair,2)
        IncF{iPair,iCol} = MergedF{Pair(iPair,iCol)}(:, CellIdx(IncIdx)) ...
                         - nanmean(MergedF{Pair(iPair,iCol)}(nPSTH(1)-round(Pre*ImgHz)+1:nPSTH(1), CellIdx(IncIdx)),1);
    end
 
    XAxis = [sort((-1/ImgHz)/2 : -1/ImgHz : -nPSTH(1)*(1/ImgHz), 'ascend'), ...
                  (1/ImgHz)/2 :  1/ImgHz :  nPSTH(2)*(1/ImgHz)];
 
    FigPSTH = figure('Position',[50 50 60 110]); hold on;
 
    % Shaded SEM
    for iCol = 1:size(Pair,2)
        Avg = nanmean(IncF{iPair,iCol}, 2);
        Sem = nanstd(IncF{iPair,iCol}, 0, 2) ./ sqrt(size(IncF{iPair,iCol},2));
        errorshade(XAxis, Avg', Avg'+Sem', Avg'-Sem', Color(Pair(iPair,iCol),:));
        alpha(0.1);
    end
    % Mean line on top
    for iCol = 1:size(Pair,2)
        Avg = nanmean(IncF{iPair,iCol}, 2);
        plot(XAxis, Avg, 'Color', Color(Pair(iPair,iCol),:), 'LineWidth', 1);
    end
 
    YRange     = ylim;
    YLeftOver  = (YRange(2) - YRange(1)) * 0.05;
    ylim([YRange(1)-YLeftOver YRange(2)+YLeftOver]);
 
    line([0 0], [YRange(1)-YLeftOver YRange(2)+YLeftOver], 'Color',[89 199 25]./255,'LineWidth',0.5);
    line([1 1], [YRange(1)-YLeftOver YRange(2)+YLeftOver], 'Color',[89 199 25]./255,'LineWidth',0.5,'LineStyle',':');
 
    xlim([-0.5 1.5]); xticks([0 1]);
    set(gca,'TickDir','out','FontName','Arial','FontSize',6);
    xlabel('Time from stim onset (s)','FontName','Arial','FontSize',6);
    ylabel('Pre-subtracted \DeltaF/F (%)','FontName','Arial','FontSize',6);
 
    saveas(FigPSTH, [Name{iPair} '_Inc.svg']);
end
 
cd ../ 
%% ===================== FINAL SAVE =====================================
%  Pack the whole workspace into <Area>NaiveVars and save.
close all;

clearvars  iTarget iPair iCol iSub iCell iPlane iType iTrial iStim iX iY iBin ...
           x y nHalfBins DS PrePiece PostPiece TempIndAmp TempAvgAmp Amp ...
           AvgAmp PVal Dir nBaseline nResponse nCorr nNoise BinCorr BinNoiseLevel ...
           FConcatSC FConcatNC FNoiseLevel WholeF InputF Region SortedCell ...
           IncBarData IncX IncY IncAvg IncSem IncIdx IncF NoiseAll NoiseInc ...
           NoisePerc NoiseMed NoiseAvg Noise ...
           HSort MultiH H C ...
           XRange YRange YLeftOver ...
           FigSpatial FigPair FigPSTH FigMMI Fig fig tlo h ans PlotDataFixed ...
           CurrTypePosition Mat MatIdx FToBeUsed CellOrig;
 
VarNames = who;
 
if TargetArea == 1
    PPCNaiveVars = struct();
    for iVar = 1:numel(VarNames)
        PPCNaiveVars.(VarNames{iVar}) = eval(VarNames{iVar});
    end
    save('PPC Naive Passive Result.mat', 'PPCNaiveVars', '-v7.3');
 
elseif TargetArea == 2
    V2NaiveVars = struct();
    for iVar = 1:numel(VarNames)
        V2NaiveVars.(VarNames{iVar}) = eval(VarNames{iVar});
    end
    save('V2 Naive Passive Result.mat', 'V2NaiveVars', '-v7.3');
 
elseif TargetArea == 3
    V1NaiveVars = struct();
    for iVar = 1:numel(VarNames)
        V1NaiveVars.(VarNames{iVar}) = eval(VarNames{iVar});
    end
    save('V1 Naive Passive Result.mat', 'V1NaiveVars', '-v7.3');
end

set(0, 'DefaultFigureVisible', 'on');

%% ===================== LOCAL FUNCTIONS ===============================
function C = ClassifyCellTypes(HData, UniRows, MultiRows)
% ClassifyCellTypes  Classify cells from a significance matrix H.
%
%   C = ClassifyCellTypes(HData)                 uses UniRows = 1:4, MultiRows = 5:8
%   C = ClassifyCellTypes(HData, UniRows, MultiRows)
%
%   HData  : [nCond x nCell], +1 sig. increase / -1 sig. decrease / 0 none.
%            NaN is allowed (condition missing or too few trials) and is
%            treated as "not an increase / not a decrease".
%   UniRows   : the 4 unisensory rows, in the order Vgo, Vng, Ago, Ang.
%   MultiRows : the 4 multisensory rows, in the order AVgo, AVng,
%               MM AgoVng, MM VgoAng (only used for the MultiOnly split).
%
%   OUTPUT STRUCT C
%   -- Classification 1 (all cells) ------------------------------------
%     Class1        [1 x nCell]  1 = >=1 increase, 2 = decreases only, 3 = silent
%     IncDecList    {3 x 1}      cell indices for each bin (sorted)
%     NCellIncDec   [3 x 1]      counts
%   -- Classification 2 (Class1 == 1 cells, by uni-cue increase pattern) --
%     Class2        [1 x nCell]  0 for non-inc cells, otherwise:
%                     1 Vgo  2 Vng  3 VBoth  4 Ago  5 Ang  6 ABoth
%                     7 Dual (one V + one A)  8 Triple  9 All  10 OnlyMulti
%     HSort         HData restricted to inc cells
%     ListVgo, ListVng, ListAgo, ListAng, ListVBoth, ListABoth,
%     ListVgoAgo, ListVngAng, ListVgoAng, ListVngAgo,
%     ListV_Ago, ListV_Ang, ListA_Vgo, ListA_Vng, ListAll, ListOnlyMulti
%     NCellType     [10 x 1]     counts in the order of Class2 above
%   -- MultiOnly sub-classification (by MultiRows pattern) ---------------
%     MultiOnly     struct with fields Mgo, Mng, MBoth, MMVgo, MMAgo, MMBoth,
%                   Vgo, Vng, Ago, Ang, Others and NCellType [11 x 1] in the
%                   order [Mgo Mng MMVgo MMAgo Vgo Vng Ago Ang MBoth MMBoth Others]
%
%   All List* outputs are row vectors of cell indices into HData columns,
%   identical to what the original inline blocks produced, so downstream
%   code (pair comparison, Task.* / Passive.* archives, MMI script) is
%   unaffected. The only behavioural change vs the inline blocks is the
%   NaN-safe definition of "silent" (see below).

if nargin < 2 || isempty(UniRows),   UniRows   = 1:4; end
if nargin < 3 || isempty(MultiRows), MultiRows = 5:8; end

Dir   = 1;
NCell = size(HData, 2);

%% ----- Classification 1 --------------------------------------------------
AnyInc = any(HData == Dir,  1);
AnyDec = any(HData == -Dir, 1);

% NaN-safe: "silent" = no increase AND no decrease anywhere. The old
% sum(abs(H)) == 0 test returned NaN for any cell with a NaN row, which
% pushed those cells into bin 2 even when they had no decrease.
Class1 = zeros(1, NCell);
Class1( AnyInc)           = 1;
Class1(~AnyInc &  AnyDec) = 2;
Class1(~AnyInc & ~AnyDec) = 3;

C.Class1     = Class1;
C.IncDecList = {find(Class1 == 1); find(Class1 == 2); find(Class1 == 3)};
C.NCellIncDec = cellfun(@numel, C.IncDecList);

%% ----- Classification 2 (inc cells only) --------------------------------
IncIdx = C.IncDecList{1};
HSort  = HData(:, IncIdx);
U      = HSort(UniRows, :) == Dir;           % 4 x nInc logical
Vgo = U(1,:); Vng = U(2,:); Ago = U(3,:); Ang = U(4,:);

C.HSort         = HSort;
C.ListOnlyMulti = IncIdx(~Vgo & ~Vng & ~Ago & ~Ang);

% Single unisensory-only
C.ListVgo   = IncIdx( Vgo & ~Vng & ~Ago & ~Ang);
C.ListVng   = IncIdx(~Vgo &  Vng & ~Ago & ~Ang);
C.ListAgo   = IncIdx(~Vgo & ~Vng &  Ago & ~Ang);
C.ListAng   = IncIdx(~Vgo & ~Vng & ~Ago &  Ang);
% Both visual / both auditory
C.ListVBoth = IncIdx( Vgo &  Vng & ~Ago & ~Ang);
C.ListABoth = IncIdx(~Vgo & ~Vng &  Ago &  Ang);
% Cross-modal pairs
C.ListVgoAgo = IncIdx( Vgo & ~Vng &  Ago & ~Ang);
C.ListVngAng = IncIdx(~Vgo &  Vng & ~Ago &  Ang);
C.ListVgoAng = IncIdx( Vgo & ~Vng & ~Ago &  Ang);
C.ListVngAgo = IncIdx(~Vgo &  Vng &  Ago & ~Ang);
% Three of four
C.ListV_Ago  = IncIdx( Vgo &  Vng &  Ago & ~Ang);
C.ListV_Ang  = IncIdx( Vgo &  Vng & ~Ago &  Ang);
C.ListA_Vgo  = IncIdx( Vgo & ~Vng &  Ago &  Ang);
C.ListA_Vng  = IncIdx(~Vgo &  Vng &  Ago &  Ang);
% All four
C.ListAll    = IncIdx( Vgo &  Vng &  Ago &  Ang);

C.NCellType = [numel(C.ListVgo);  numel(C.ListVng);  numel(C.ListVBoth); ...
               numel(C.ListAgo);  numel(C.ListAng);  numel(C.ListABoth); ...
               numel(C.ListVgoAgo) + numel(C.ListVngAng) + numel(C.ListVgoAng) + numel(C.ListVngAgo); ...
               numel(C.ListV_Ago)  + numel(C.ListV_Ang)  + numel(C.ListA_Vgo)  + numel(C.ListA_Vng); ...
               numel(C.ListAll);  numel(C.ListOnlyMulti)];

if sum(C.NCellType) ~= numel(IncIdx)
    error('ClassifyCellTypes: cell-type partition does not cover all increasing cells.');
end

% Per-cell Class2 label
Class2 = zeros(1, NCell);
Class2(C.ListVgo)   = 1;  Class2(C.ListVng)   = 2;  Class2(C.ListVBoth) = 3;
Class2(C.ListAgo)   = 4;  Class2(C.ListAng)   = 5;  Class2(C.ListABoth) = 6;
Class2([C.ListVgoAgo C.ListVngAng C.ListVgoAng C.ListVngAgo]) = 7;
Class2([C.ListV_Ago  C.ListV_Ang  C.ListA_Vgo  C.ListA_Vng])  = 8;
Class2(C.ListAll)   = 9;
Class2(C.ListOnlyMulti) = 10;
C.Class2 = Class2;

%% ----- MultiOnly sub-classification -------------------------------------
%  MultiRows = [AVgo, AVng, MM AgoVng, MM VgoAng]
LOM = C.ListOnlyMulti;
M   = HData(MultiRows, LOM) == Dir;           % 4 x nOnlyMulti logical
Mgo = M(1,:); Mng = M(2,:); MMa = M(3,:); MMv = M(4,:);

MultiOnly = struct();
MultiOnly.Mgo    = LOM( Mgo & ~Mng & ~MMa & ~MMv);
MultiOnly.Mng    = LOM(~Mgo &  Mng & ~MMa & ~MMv);
MultiOnly.MBoth  = LOM( Mgo &  Mng & ~MMa & ~MMv);
MultiOnly.MMVgo  = LOM(~Mgo & ~Mng & ~MMa &  MMv);
MultiOnly.MMAgo  = LOM(~Mgo & ~Mng &  MMa & ~MMv);
MultiOnly.MMBoth = LOM(~Mgo & ~Mng &  MMa &  MMv);
MultiOnly.Vgo    = LOM( Mgo & ~Mng & ~MMa &  MMv);   % AVgo + MM VgoAng : share Vgo
MultiOnly.Vng    = LOM(~Mgo &  Mng &  MMa & ~MMv);   % AVng + MM AgoVng : share Vng
MultiOnly.Ago    = LOM( Mgo & ~Mng &  MMa & ~MMv);   % AVgo + MM AgoVng : share Ago
MultiOnly.Ang    = LOM(~Mgo &  Mng & ~MMa &  MMv);   % AVng + MM VgoAng : share Ang

MultiOnly.Others = setdiff(LOM, ...
    [MultiOnly.Mgo MultiOnly.Mng MultiOnly.MBoth MultiOnly.MMVgo MultiOnly.MMAgo ...
     MultiOnly.MMBoth MultiOnly.Vgo MultiOnly.Vng MultiOnly.Ago MultiOnly.Ang]);

MultiOnly.NCellType = [numel(MultiOnly.Mgo);   numel(MultiOnly.Mng); ...
                       numel(MultiOnly.MMVgo); numel(MultiOnly.MMAgo); ...
                       numel(MultiOnly.Vgo);   numel(MultiOnly.Vng); ...
                       numel(MultiOnly.Ago);   numel(MultiOnly.Ang); ...
                       numel(MultiOnly.MBoth); numel(MultiOnly.MMBoth); ...
                       numel(MultiOnly.Others)];

if sum(MultiOnly.NCellType) ~= numel(LOM)
    error('ClassifyCellTypes: MultiOnly partition does not cover all multi-only cells.');
end

C.MultiOnly = MultiOnly;
end
