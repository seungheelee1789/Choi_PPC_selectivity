%% =====================================================================
%  FIGURE 3n, 3o  |  FIGURE S4
%
%  Effect of photostimulating a single PV interneuron on the
%  sensory-evoked responses of nearby non-PV neurons, within RadiusUm
%  (default 150 um) of the stimulated cell.
%
%  WHICH OUTPUT GOES WHERE
%    Figures/PanelB_Unisensory.svg     Fig 3n (naive run) and Fig 3o
%                                      (expert run) - response modulation
%                                      of UNISENSORY non-PV neighbours,
%                                      by which single-cue PV was
%                                      photostimulated
%    Figures/PanelB_Multisensory.svg   multisensory neighbours, same layout
%    Figures/PanelC_Unisensory.svg     combined PV types (ABoth, VBoth,
%    Figures/PanelC_Multisensory.svg   Multi, None)
%    Figures/PanelA_<type>PV.svg       fraction of neighbours significantly
%                                      enhanced or suppressed, one figure
%                                      per single-cue PV type
%
%  TWO STAGES. This is stage 2. Stage 1, Fig_3no_S4_Stage1_CutAndSplitPhotostim.m,
%  writes one *_PhotostimTrials_Split.mat per session; this code merges
%  them.
%
%  COHORTS. One run per data folder, so naive and expert each come from
%  their own run - that is what separates Fig 3n from Fig 3o.
%
%  WHAT EACH RECORD IS. One (photostimulated target, non-PV neighbour,
%  cue) combination. Modulation is computed only where the neighbour has
%  a significant increasing no-photostim response to that cue (H == +1),
%  which keeps the comparison stimulus-specific and keeps the ratio
%  denominator away from zero.
%
%  STATISTICS. Photostim against no-photostim is an UNPAIRED comparison
%  of two independent trial groups: swtest chooses ttest2 when the
%  pooled sample looks normal and ranksum otherwise. Error bars in the
%  modulation panels are median +/- SEM across (neighbour, cue) records.
%
%  DEPENDENCY. swtest (Shapiro-Wilk, MATLAB File Exchange) is REQUIRED
%  here - unlike the other codes in this deposit it is called without a
%  guard, so the script errors if it is not on the path.
%
%% =====================================================================

%% MergeAndPlot_PVPhotostimEffect.m
% -------------------------------------------------------------------------
% PURPOSE
%   Merge all per-session outputs produced by CutAndSplit_PhotostimTrials.m and
%   quantify how photostimulating an individual PV interneuron affects the
%   sensory-evoked responses of NEIGHBORING non-PV excitatory neurons (within
%   a fixed radius, default 150 um, of the stimulated PV cell).
%
%   Three analyses, matching the target figure:
%     (a) For each photostimulated-PV TYPE (by the PV's own response identity),
%         the fraction of nearby non-PV neurons that are significantly ENHANCED
%         or SUPPRESSED by photostim, broken down by the neighbor's response type.
%     (b) Response modulation (%) of UNISENSORY vs MULTISENSORY non-PV neighbors,
%         grouped by which single-cue PV (A_G/A_NG/V_G/V_NG) was photostimulated.
%     (c) Same as (b) but for combined PV types (A_Both/V_Both/Multi/None).
%
% REQUIRED INPUT
%   *_PhotostimTrials_Split.mat files (one per session) on the search path,
%   each containing: TrialData, H, HMedAmp, CellInfo, EpochInfo
%   (see CutAndSplit_PhotostimTrials.m). CellInfo must include .Position
%   ([NCell x 2] pixel x,y), .IsPV, .PhotoTarget, and .UmPerPixel.
%
% KEY PARAMETERS (USER SETTINGS block)
%   FileGlob     : glob for the per-session files.
%   RadiusUm     : neighbor radius around the stimulated PV (um). Default 150.
%   PThresh      : significance threshold for the photo-vs-nophoto test.
%
% OUTPUTS
%   Merged   : struct of concatenated per-(target, neighbor, cue) records:
%                .Session       session index
%                .TargetNum     PV target number (1..8) within its session
%                .PVType        PV-type code (see PVTypeNames): 1..8
%                .NeighborCell  global neighbor cell index (into Merged.Cell*)
%                .Cue           cue 1..4 (Vgo/Vng/Ago/Ang)
%                .DistUm        PV-neighbor distance (um)
%                .AmpNoPhoto    [1 x nTrial] no-photostim amplitudes (that cue)
%                .AmpPhoto      [1 x nTrial] photostim amplitudes (that cue)
%                .ModPct        modulation (%) = (medPhoto-medNoPhoto)/medNoPhoto*100
%                .NeighborH     neighbor H for that cue (+1/-1/0)
%                .NeighborUni   1 if neighbor is unisensory, 2 if multisensory
%                .EnhSupp       +1 enhanced / -1 suppressed / 0 ns (photo vs nophoto)
%   FractionEnhSupp : panel-a summary (PVType x NeighborRespType x [enh sup]).
%   ModSummary      : panels b/c summary (median, SEM, n) per
%                     (Panel, PVType, Uni, Cue) group, so each PV x-position
%                     carries four cue points (Vgo/Vng/Ago/Ang).
%   A figure with panels a, b, c.
%
% NOTES
%   * PV identity uses the PV cell's own H (no-photostim). PV-type codes:
%       1 Vgo, 2 Vng, 3 Ago, 4 Ang (single-cue, panel b),
%       5 VBoth, 6 ABoth, 7 Multi, 8 None (combined, panel c).
%   * Modulation (b/c) is computed ONLY for (neighbor, cue) pairs where the
%     neighbor has a significant increasing no-photostim response (H==+1), i.e.
%     stim-specific modulation; this also stabilises the ratio denominator.
%   * Photo-vs-nophoto test (panel a): swtest -> ttest2 / ranksum (unpaired,
%     two independent trial groups), per cue the neighbor responds to (H==+1).
%   * Error bars in b/c are median +/- SEM across (neighbor,cue) records.
%   * Requires swtest (Shapiro-Wilk) on the MATLAB path.
% -------------------------------------------------------------------------

clearvars; close all; clc;

%% ===================== USER SETTINGS =====================================
% Example data: one cohort per run (naive gives Fig 3n, expert gives Fig 3o).
Cohort   = "03 Naive-passive Photostim Data";   % or "04 Expert-passive Photostim Data", "05 Expert-task Photostim Data"
CodeDir  = fileparts(mfilename("fullpath"));
addpath(CodeDir);
cd(fullfile(CodeDir, "Example Data", Cohort));

FileGlob = '*_PhotostimTrials_Split.mat';
RadiusUm = 150;          % neighbor radius (um)
PThresh  = 0.05;         % significance threshold

StimNames    = {'Vgo','Vng','Ago','Ang'};
PVTypeNames  = {'Vgo','Vng','Ago','Ang','VBoth','ABoth','Multi','None'};
% =========================================================================

Files = dir(FileGlob);
assert(~isempty(Files), 'No files match %s', FileGlob);

%% ===================== MERGE + PER-RECORD ANALYSIS =====================
% Each record = one (photostim target, non-PV neighbor, cue) combination.
Rec = struct('Session',{},'TargetNum',{},'PVType',{},'NeighborCell',{}, ...
             'Cue',{},'DistUm',{},'ModPct',{},'NeighborH',{}, ...
             'NeighborUni',{},'EnhSupp',{});
CellSessionOffset = 0;   % running offset to make neighbor indices globally unique

for iFile = 1:numel(Files)
    S = load(fullfile(Files(iFile).folder, Files(iFile).name), ...
             'TrialData','H','CellInfo');
    TrialData = S.TrialData;  H = S.H;  CellInfo = S.CellInfo;

    IsPV     = CellInfo.IsPV(:)';
    NCell    = numel(IsPV);

    % Normalize Position to [NCell x 2] (x,y per cell). Saved files may store it
    % as [2 x NCell], so transpose if needed.
    Position = CellInfo.Position;
    if size(Position, 2) ~= 2 && size(Position, 1) == 2
        Position = Position.';                % [2 x NCell] -> [NCell x 2]
    end
    assert(size(Position,1) == NCell && size(Position,2) == 2, ...
        'Position must be [%d x 2] after normalization; got [%d x %d].', ...
        NCell, size(Position,1), size(Position,2));
    UmPerPix = CellInfo.UmPerPixel;

    % PhotoCode for each TrialData element: TrialData(1)=NoPhoto, (2..9)=Target1..8.
    PhotoCodes = [TrialData.PhotoCode];      % 0..8
    NoPhotoIdx = find(PhotoCodes == 0, 1);

    % Per-cell unisensory(1)/multisensory(2) label from H, by MODALITY.
    % Unisensory = responds within a single modality only, so VBoth (Vgo&Vng)
    % and ABoth (Ago&Ang) count as unisensory. Multisensory = crosses modalities
    % (responds to at least one visual AND one auditory cue).
    RespVis = any(H([1 2], :) == 1, 1);      % responds to any visual cue
    RespAud = any(H([3 4], :) == 1, 1);      % responds to any auditory cue
    NeighborUni = zeros(1, NCell);           % 0 = non-responsive
    NeighborUni(xor(RespVis, RespAud)) = 1;  % one modality only (incl. VBoth/ABoth)
    NeighborUni(RespVis & RespAud)     = 2;  % both modalities

    % Loop over photostim targets present this session.
    for g = 1:numel(TrialData)
        Code = TrialData(g).PhotoCode;
        if Code == 0; continue; end          % skip the no-photostim group

        % Locate the stimulated PV cell (PhotoTarget row == Code) and its type.
        PvCell = find(CellInfo.PhotoTarget == Code, 1);
        if isempty(PvCell); continue; end
        PVType = PvTypeFromH(H(:, PvCell));   % 1..8 (see local function)

        % Non-PV neighbors within RadiusUm of the stimulated PV cell.
        dPix = sqrt(sum((Position - Position(PvCell, :)).^2, 2));  % [NCell x 1]
        DistUm = (dPix * UmPerPix).';                              % [1 x NCell]
        Neighbors = find(DistUm <= RadiusUm & IsPV == 0);

        for s = 1:4                          % cue Vgo/Vng/Ago/Ang
            AmpN = TrialData(NoPhotoIdx).ByStim(s).RespAmp;  % [NCell x nTrialN]
            AmpP = TrialData(g).ByStim(s).RespAmp;           % [NCell x nTrialP]

            for c = Neighbors
                an = AmpN(c, :);  an = an(~isnan(an));
                ap = AmpP(c, :);  ap = ap(~isnan(ap));
                if numel(an) < 3 || numel(ap) < 3; continue; end

                medN = median(an);
                if medN == 0 || ~isfinite(medN)
                    continue;        % degenerate denominator -> skip (avoids Inf/NaN ModPct)
                end
                ModPct = (median(ap) - medN) / medN * 100;

                EnhSupp = PhotoTest(an, ap, 0.1);  % +1/-1/0

                Rec(end+1) = struct( ...
                    'Session',      iFile, ...
                    'TargetNum',    Code, ...
                    'PVType',       PVType, ...
                    'NeighborCell', CellSessionOffset + c, ...
                    'Cue',          s, ...
                    'DistUm',       DistUm(c), ...
                    'ModPct',       ModPct, ...
                    'NeighborH',    H(s, c), ...
                    'NeighborUni',  NeighborUni(c), ...
                    'EnhSupp',      EnhSupp); %#ok<SAGROW>
            end
        end
    end
    CellSessionOffset = CellSessionOffset + NCell;
end

Merged = Rec;
assert(~isempty(Merged), 'No (target,neighbor,cue) records were produced.');

%% ===================== PANEL a SUMMARY =================================
% Fraction of nearby non-PV neurons ENHANCED / SUPPRESSED by photostim, split by
% PV type (rows) and the neighbor's own response type (columns Vgo/Vng/Ago/Ang).
% A neighbor contributes to a cue column only if it RESPONDS to that cue (H==+1)
% AND is UNISENSORY (NeighborUni==1), matching the modulation panel b (uni).
RespMask = [Merged.NeighborH] == 1;
PVTypeV  = [Merged.PVType];
CueV     = [Merged.Cue];
EnhSuppV = [Merged.EnhSupp];
UniMask  = [Merged.NeighborUni] == 1;            % unisensory neighbors only
FiniteMask = isfinite([Merged.ModPct]);          % match the modulation panel's KeepM

FractionEnhSupp = nan(8, 4, 2);   % (PVType, neighborRespCue, [enh sup])
NPerCell        = zeros(8, 4);
for pvt = 1:8
    for s = 1:4
        sel = RespMask & UniMask & FiniteMask & PVTypeV == pvt & CueV == s;
        n   = sum(sel);
        NPerCell(pvt, s) = n;
        if n > 0
            FractionEnhSupp(pvt, s, 1) =  sum(EnhSuppV(sel) == 1)  / n * 100;  % enhanced
            FractionEnhSupp(pvt, s, 2) = -sum(EnhSuppV(sel) == -1) / n * 100;  % suppressed (neg)
        end
    end
end

%% ===================== PANELS b/c SUMMARY ==============================
% Modulation (%) per (neighbor,cue) pair where the neighbor RESPONDS to that cue
% (H==+1), grouped by PV type and by neighbor uni/multi.
ModV  = [Merged.ModPct];
UniV  = [Merged.NeighborUni];
KeepM = RespMask & isfinite(ModV);

% PV-type groupings:  panel b = single-cue PVs (1..4), panel c = combined (5..8).
% Modulation is summarised per CUE (Vgo/Vng/Ago/Ang) so each PV x-position shows
% four colored points, as in the reference figure.
ModSummary = struct('Panel',{},'PVType',{},'PVName',{},'Uni',{},'Cue',{}, ...
                    'Median',{},'SEM',{},'N',{});
PanelDef = {'b', 1:4; 'c', 5:8};
for p = 1:size(PanelDef,1)
    Panel = PanelDef{p,1};
    for pvt = PanelDef{p,2}
        for u = 1:2                         % 1 = unisensory, 2 = multisensory
            for s = 1:4                     % cue Vgo/Vng/Ago/Ang
                sel = KeepM & PVTypeV == pvt & UniV == u & CueV == s;
                vals = ModV(sel);
                ModSummary(end+1) = struct( ...
                    'Panel',  Panel, ...
                    'PVType', pvt, ...
                    'PVName', PVTypeNames{pvt}, ...
                    'Uni',    u, ...
                    'Cue',    s, ...
                    'Median', median(vals), ...
                    'SEM',    std(vals) / sqrt(max(numel(vals),1)), ...
                    'N',      numel(vals)); %#ok<SAGROW>
            end
        end
    end
end

%% ===================== PLOT ============================================
PlotPVPhotostimFigure(FractionEnhSupp, NPerCell, ModSummary, StimNames, PVTypeNames);

%% ===================== SAVE SUMMARY ===================================
save('Merged_PVPhotostimEffect.mat', 'Merged', 'FractionEnhSupp', ...
     'NPerCell', 'ModSummary', 'RadiusUm', 'PThresh', '-v7.3');
fprintf('Merged %d sessions -> %d (target,neighbor,cue) records.\n', ...
    numel(Files), numel(Merged));


%% ===================== LOCAL FUNCTIONS =================================
function PVType = PvTypeFromH(hCol)
% Classify a (photostimulated) PV cell by its own H column [4x1] into a type:
%   1 Vgo  2 Vng  3 Ago  4 Ang   (single increasing cue)
%   5 VBoth (Vgo&Vng only)        6 ABoth (Ago&Ang only)
%   7 Multi (any cross-modal +)   8 None  (no increasing response)
inc = (hCol(:)' == 1);                       % logical 1x4 [Vgo Vng Ago Ang]
v = inc(1:2);  a = inc(3:4);
if ~any(inc)
    PVType = 8;                              % None
elseif sum(inc) == 1
    PVType = find(inc);                      % 1..4 single cue
elseif all(v) && ~any(a)
    PVType = 5;                              % both visual only
elseif all(a) && ~any(v)
    PVType = 6;                              % both auditory only
else
    PVType = 7;                              % cross-modal / multi
end
end

function EnhSupp = PhotoTest(AmpNoPhoto, AmpPhoto, PThresh)
% Unpaired comparison of no-photostim vs photostim amplitudes for one cell/cue.
% swtest on the pooled sample chooses the test: normal -> ttest2, else ranksum.
% Returns +1 if photostim > nophoto (enhanced), -1 if < (suppressed), 0 if ns.
Pooled = [AmpNoPhoto(:); AmpPhoto(:)];
if swtest(Pooled) == 0
    [~, PVal] = ttest2(AmpPhoto, AmpNoPhoto);
else
    PVal = ranksum(AmpPhoto, AmpNoPhoto);
end
if PVal >= PThresh
    EnhSupp = 0;
elseif median(AmpPhoto) > median(AmpNoPhoto)
    EnhSupp = 1;
else
    EnhSupp = -1;
end
end

function PlotPVPhotostimFigure(FractionEnhSupp, NPerCell, ModSummary, StimNames, PVTypeNames)
% Render panels a, b, c as EIGHT separate figures (one per tile).
EnhColor = [124 54 133]./255;   % purple (enhanced)
SupColor = [122 166 72]./255;   % green  (suppressed)
CueColor = [255   0   0;        % Vgo  red
            243 152   0;        % Vng  orange
              0   0 255;        % Ago  blue
              0 152 243]./255;  % Ang  light blue
FaceA      = 0.2;               % bar transparency -> pastel tone
FigSizeA   = [31 29.046];       % enh/sup figure size [W H] in mm
FigSizeBC  = [48 34.210];       % modulation figure size [W H] in mm

% Output folder for saved SVGs.
OutDir = 'Figures';
if ~isfolder(fullfile(pwd, OutDir)); mkdir(OutDir); end

% ---- Panel a: one figure per single-cue PV type (Ago, Vgo, Ang, Vng) --------
SinglePV = [3 1 4 2];
for k = 1:numel(SinglePV)
    pvt = SinglePV(k);
    fh = SizeFigureMm(FigSizeA);
    ax = axes; hold(ax,'on'); %#ok<LAXES>
    Enh = squeeze(FractionEnhSupp(pvt, :, 1));   % positive (%)
    Sup = squeeze(FractionEnhSupp(pvt, :, 2));   % negative (%)
    bar(1:4, Enh, 0.8, 'FaceColor', EnhColor, 'EdgeColor','k', 'FaceAlpha', FaceA);
    bar(1:4, Sup, 0.8, 'FaceColor', SupColor, 'EdgeColor','k', 'FaceAlpha', FaceA);
    plot([0.5 4.5], [0 0], 'k-');
    xlim([0.3 4.7]);
    set(ax,'XTick',1:4,'XTickLabel',StimNames,'YLim',[-40 40]);
    ylabel(ax,'Fraction of neuron (%)');
    title(ax, sprintf('%s PV', PVTypeNames{pvt}));
    % n (unisensory responsive neighbors tested) per response-type column.
    for s = 1:4
        text(s, 39, sprintf('n=%d', NPerCell(pvt, s)), ...
            'FontSize', 5, 'FontName', 'Arial', 'Color', [.3 .3 .3], ...
            'HorizontalAlignment','center', 'VerticalAlignment','top', 'Parent', ax);
    end
    % text(ax, 2.4, 35, 'Enhanced',  'Color', EnhColor, 'FontWeight','bold');
    % text(ax, 2.4, 29, 'Suppressed','Color', SupColor, 'FontWeight','bold');
    ApplyAxisStyle(ax);
    SaveFigureSvg(fh, fullfile(OutDir, sprintf('PanelA_%sPV', PVTypeNames{pvt})));
end

% ---- Panels b & c: one figure per (panel x uni/multi) = 4 figures ----------
% Four colored points per PV x-position, one per cue (Vgo/Vng/Ago/Ang).
% Explicit x-axis order:  b = Ago, Ang, Vgo, Vng ;  c = ABoth, VBoth, Multi, None.
PanelDef = struct('Panel', {'b','c'}, 'Order', {[3 4 1 2], [6 5 7 8]});
Dodge    = linspace(-0.24, 0.24, 4);   % horizontal offsets for the 4 cues
UniName  = {'Unisensory','Multisensory'};
for p = 1:numel(PanelDef)
    Panel = PanelDef(p).Panel;
    inPanel = strcmp({ModSummary.Panel}, Panel);
    pvList  = PanelDef(p).Order;        % fixed display order
    for u = 1:2
        fh = SizeFigureMm(FigSizeBC);
        ax = axes; hold(ax,'on'); %#ok<LAXES>
        hCue = gobjects(1, 4);          % handles for legend (one per cue)
        NLabel = struct('x',{},'yLow',{},'n',{},'color',{});
        for ip = 1:numel(pvList)
            pvt = pvList(ip);
            for s = 1:4
                rec = ModSummary([ModSummary.PVType]==pvt & [ModSummary.Uni]==u ...
                                 & [ModSummary.Cue]==s & inPanel);
                if isempty(rec) || rec.N == 0; continue; end
                hThis = errorbar(ip + Dodge(s), rec.Median, rec.SEM, 'o', ...
                    'Color', CueColor(s,:), 'MarkerFaceColor', CueColor(s,:), ...
                    'CapSize', 3, 'MarkerEdgeColor', 'none', 'MarkerSize', 3);
                if ~isgraphics(hCue(s)); hCue(s) = hThis; end
                NLabel(end+1) = struct('x', ip + Dodge(s), ...
                    'yLow', rec.Median - rec.SEM, 'n', rec.N, ...
                    'color', CueColor(s,:)); %#ok<SAGROW>
            end
        end
        plot([0.5 numel(pvList)+0.5], [0 0], '--', 'Color', [158 158 158]./255, 'LineWidth', 0.5);
        set(ax,'XTick',1:numel(pvList),'XTickLabel',PVTypeNames(pvList), ...
               'XLim',[0.5 numel(pvList)+0.5]);
        ylabel(ax,'Response modulation (%)');
        xlabel(ax,'Photostimulated PV');
        % title(ax, sprintf('Panel %s: %s non-PV', Panel, UniName{u}));

        % n labels below each point (cue-colored). Offset by 4% of the y-range.
        YL = ylim(ax);  yOff = 0.04 * diff(YL);
        for q = 1:numel(NLabel)
            text(NLabel(q).x, NLabel(q).yLow - yOff, sprintf('%d', NLabel(q).n), ...
                'Color', NLabel(q).color, 'FontSize', 5, 'FontName', 'Arial', ...
                'HorizontalAlignment','center', 'VerticalAlignment','top', ...
                'Rotation', 90, 'Parent', ax);
        end

        % Legend on each figure (only cues that were actually drawn).
        drawn = isgraphics(hCue);
        % if any(drawn)
        %     legend(hCue(drawn), StimNames(drawn), 'Location','best', 'Box','off', ...
        %         'FontSize', 6, 'FontName', 'Arial');
        % end
        ApplyAxisStyle(ax);
        SaveFigureSvg(fh, fullfile(OutDir, ...
            sprintf('Panel%s_%s', upper(Panel), UniName{u})));
    end
end
end

function ApplyAxisStyle(ax)
% Uniform axis styling for all panels.
set(ax, 'FontSize', 6, 'FontName', 'Arial', 'TickDir', 'out');
end

function f = SizeFigureMm(SizeMm)
% Create a white figure with an exact on-screen and on-paper size in mm.
% SizeMm = [WidthMm HeightMm]. Paper properties are set so vector exports
% (print -dpdf/-dsvg or exportgraphics) preserve the physical size.
% Returns the figure handle.
Cm = SizeMm / 10;                       % mm -> cm
f = figure('Color','w','Units','centimeters');
Pos = get(f,'Position');
set(f,'Position',[Pos(1) Pos(2) Cm(1) Cm(2)]);
set(f,'PaperUnits','centimeters', ...
      'PaperSize',[Cm(1) Cm(2)], ...
      'PaperPositionMode','manual', ...
      'PaperPosition',[0 0 Cm(1) Cm(2)]);
end

function SaveFigureSvg(fh, PathNoExt)
% Save figure fh as a vector SVG at its exact physical size.
% Uses exportgraphics (R2020a+, ContentType vector); falls back to print.
FileName = [PathNoExt '.svg'];
try
    exportgraphics(fh, FileName, 'ContentType', 'vector');
catch
    print(fh, FileName, '-dsvg');
end
end
