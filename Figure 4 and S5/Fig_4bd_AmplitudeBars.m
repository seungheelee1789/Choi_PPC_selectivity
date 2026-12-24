%% =====================================================================
%  FIGURE 4b, 4d
%
%  Mean stimulus and outcome amplitude of go and no-go cells, on their own
%  modality's trials (within-modal) and on the other modality's trials
%  (cross-modal).
%
%    Fig 4b   PV cells
%    Fig 4d   non-PV cells
%
%  Top row: go cells on reward (hit) trials. Bottom row: no-go cells on
%  punishment (false alarm) trials. Cells excited by both the go and the
%  no-go cue of their modality are included in both rows.
%
%  Bars are window means in %dF/F (never peaks), error bars are SEM over
%  cells. Stars are a two-sided paired Wilcoxon signed-rank test on within-
%  minus cross-modal, cell by cell, Holm-corrected over the
%  comparisons of a row (cohorts x stimulus / outcome; four with both cohorts).
%
%  INPUT   one folder per cohort (CohortDir), one .mat per session with
%          F_Task, F_RWPN, RWPN_TI, ImgHz, nPSTH, RedIdx, FilteredCell
%  OUTPUT  (current folder)
%          Fig 4b, PV Amplitude.svg
%          Fig 4d, non-PV Amplitude.svg
%          Fig 4bd, Source Data.mat
%% =====================================================================
function Fig_4bd_AmplitudeBars

%% --------------------------- USER SETTINGS ---------------------------
ExampleDir = fullfile(fileparts(mfilename('fullpath')), 'Example Data');
CohortDir  = { fullfile(ExampleDir, '01 Early-training Data'), ...
               fullfile(ExampleDir, '02 Expert-task Data') };
CohortName = {'Early-training','Expert-task'};

%  a cohort without session files is skipped
Has = cellfun(@(d) ~isempty(dir(fullfile(d,'*.mat'))), CohortDir);
if ~any(Has), error('No session files found.'); end
CohortDir = CohortDir(Has);  CohortName = CohortName(Has);

P.Pre          = 0.5;       % baseline before the stimulus (s)
P.Post         = 1.0;       % stimulus response window (s), responsiveness test
P.MinTrial     = 5;         % trials per condition, per cell
P.PThresh      = 0.05;      % responsiveness
P.CuePrefRatio = 2;         % go cell: go response >= ratio x no-go response
P.OutWin       = [0 1.5];   % outcome window (s from outcome)
P.CueWinSec    = 1.2;       % cue window ends this long after the latest cue ...
P.CueGap       = 0.40;      % ... and at least this long before the outcome (s)
P.CueBandPrc   = [5 95];    % percentiles taken as latest / earliest cue

%% ------------------------- LOAD AND CLASSIFY -------------------------
%  Columns of Cells: session, isPV, type (1 go, 2 no-go, 3 both cues),
%  outcome (1 reward, 2 punishment), stim within, stim cross,
%  outcome within, outcome cross
NCo   = numel(CohortDir);
Cells = cell(1,NCo);
for iCo = 1:NCo
    D = dir(fullfile(CohortDir{iCo}, '*.mat'));
    fprintf('\n%s\n', CohortName{iCo});
    for s = 1:numel(D)
        Cells{iCo} = [Cells{iCo}; ...
            ScanSession(fullfile(D(s).folder, D(s).name), s, P)];
    end
end

%% ------------------------------ STATISTICS ----------------------------
%  Dimensions: class (PV, non-PV) x outcome x cohort x measure (x modality)
M = nan(2,2,NCo,2,2);  SE = M;  N = zeros(2,2,NCo);
PRaw = nan(2,2,NCo,2);  PHolm = PRaw;
for iP = 1:2
    for q = 1:2
        for iCo = 1:NCo
            R = Cells{iCo};
            k = R(:,2) == 2-iP & R(:,4) == q & (R(:,3) == q | R(:,3) == 3);
            N(iP,q,iCo) = sum(k);
            for m = 1:2
                W = R(k,3+2*m);  X = R(k,4+2*m);
                M(iP,q,iCo,m,:)  = [mean(W,'omitnan') mean(X,'omitnan')];
                SE(iP,q,iCo,m,:) = [SemCol(W) SemCol(X)];
                PRaw(iP,q,iCo,m) = SignRankP(W, X);
            end
        end
        PHolm(iP,q,:,:) = reshape(HolmP(PRaw(iP,q,:,:)), [1 1 NCo 2]);
    end
end

%% ------------------------------- FIGURES ------------------------------
ClassName   = {'PV','non-PV'};
OutcomeName = {'Reward','Punishment'};
MeasureName = {'stim','outcome'};
FigName     = {'Fig 4b, PV Amplitude','Fig 4d, non-PV Amplitude'};
for iP = 1:2
    Fig = figure('Position',[80+420*(iP-1) 80 60+170*NCo 440],'Color','w','Name',FigName{iP});
    Top = max(M(iP,:,:,:,:) + SE(iP,:,:,:,:), [], 'all');
    Bot = min(M(iP,:,:,:,:) - SE(iP,:,:,:,:), [], 'all');
    YL  = [min(0, 1.1*Bot), max(40, 1.15*Top)];
    for q = 1:2
        for iCo = 1:NCo
            Ax = subplot(2, NCo, (q-1)*NCo + iCo, 'Parent', Fig);
            DrawBars(Ax, reshape(M(iP,q,iCo,:,:), 2, 2), reshape(SE(iP,q,iCo,:,:), 2, 2), ...
                     squeeze(PHolm(iP,q,iCo,:)), MeasureName, YL);
            if q == 1, title(Ax, CohortName{iCo}, 'FontWeight','normal'); end
            if iCo == 1
                ylabel(Ax, {OutcomeName{q}, 'Amplitude (dF/F_0, %)'});
            end
            text(Ax, 1, 1.01, sprintf('n = %d', N(iP,q,iCo)), ...
                 'Units','normalized','FontName','Arial','FontSize',7, ...
                 'Color',[0.5 0.5 0.5],'HorizontalAlignment','right', ...
                 'VerticalAlignment','bottom');
        end
    end
    sgtitle(Fig, [ClassName{iP} '   (filled: within-modal, open: cross-modal)'], ...
            'FontName','Arial','FontSize',10);
    exportgraphics(Fig, [FigName{iP} '.svg'], 'ContentType','vector');
end

%% ------------------------- NUMBERS BEHIND THE BARS --------------------
Row = {};
fprintf('\n%-7s %-11s %-15s %-8s %15s %15s %5s %9s %9s\n', 'class','outcome', ...
        'cohort','measure','within','cross','n','p','p (Holm)');
for iP = 1:2
    for q = 1:2
        for iCo = 1:NCo
            for m = 1:2
                V = [M(iP,q,iCo,m,1) SE(iP,q,iCo,m,1) M(iP,q,iCo,m,2) ...
                     SE(iP,q,iCo,m,2) N(iP,q,iCo) PRaw(iP,q,iCo,m) PHolm(iP,q,iCo,m)];
                fprintf('%-7s %-11s %-15s %-8s %7.2f +- %4.2f %7.2f +- %4.2f %5d %9.2g %9.2g\n', ...
                        ClassName{iP}, OutcomeName{q}, CohortName{iCo}, MeasureName{m}, V);
                Row(end+1,:) = [{ClassName{iP}, OutcomeName{q}, CohortName{iCo}, ...
                                 MeasureName{m}}, num2cell(V)]; %#ok<AGROW>
            end
        end
    end
end
Bars = cell2table(Row, 'VariableNames', {'Class','Outcome','Cohort','Measure', ...
    'WithinMean','WithinSEM','CrossMean','CrossSEM','NCells','P','PHolm'});
CellCols = {'session','isPV','type','outcome','stim_within','stim_cross', ...
            'outcome_within','outcome_cross'};
save('Fig 4bd, Source Data.mat', 'Bars', 'Cells', 'CellCols');
end

%% ============================== FUNCTIONS =============================

function Rows = ScanSession(File, s, P)
% The go / no-go cells of one session and their four amplitudes.
    Q = load(File);
    [~,Base] = fileparts(File);
    nPSTH = Q.nPSTH;  ImgHz = Q.ImgHz(1);
    NPlaneCell = cellfun(@(c) size(c{1,1},2), Q.F_Task(:)');
    NCell  = sum(NPlaneCell);
    Offset = [0 cumsum(NPlaneCell(1:end-1))];
    Geom   = struct('NPlaneCell',NPlaneCell,'Offset',Offset, ...
                    'NCell',NCell,'NBin',sum(nPSTH));
    PV = BuildPVMask(Q.RedIdx, NPlaneCell, Offset, NCell, 'auto', ...
                     isfield(Q,'FilteredCell'), Q, s);

    % ---- responsiveness to V go, V no-go, A go, A no-go (all outcomes) --
    H = ResponseSign(Q.F_Task, Geom, nPSTH, ImgHz, P);

    % ---- amplitudes on hit (1) and false alarm (2) trials ---------------
    %  modality 1 = auditory, 2 = visual;  F_RWPN rows: visual 1, auditory 2
    StimX = [2 1];  OutY = [1 4];
    Cue = nan(2,2,NCell);  Out = Cue;  NTr = zeros(2,2,NCell);
    for iM = 1:2
        for q = 1:2
            [Cue(iM,q,:), Out(iM,q,:), NTr(iM,q,:)] = ...
                TraceAmp(Q, StimX(iM), OutY(q), Geom, nPSTH, ImgHz, P);
        end
    end

    % ---- cell type and own modality -------------------------------------
    CueRow = [3 4; 1 2];                % rows of H: [go no-go] per modality
    Rows = zeros(0,8);
    for iT = 1:3
        In = false(2,NCell);
        for iM = 1:2
            Hg = H(CueRow(iM,1),:);  Hn = H(CueRow(iM,2),:);
            Cg = reshape(Cue(iM,1,:),1,[]);  Cn = reshape(Cue(iM,2,:),1,[]);
            switch iT
                case 1, In(iM,:) = Hg == 1 & Hn ~= 1 & Cg >= P.CuePrefRatio*max(Cn,0);
                case 2, In(iM,:) = Hn == 1 & Hg ~= 1 & Cn >= P.CuePrefRatio*max(Cg,0);
                case 3, In(iM,:) = Hg == 1 & Hn == 1;
            end
        end
        %  a cell qualifying in both modalities goes to the one whose cue it
        %  answers more strongly
        if iT == 3, C = reshape(max(Cue,[],2), 2, []);
        else,       C = reshape(Cue(:,iT,:), 2, []);
        end
        Own = In(1,:) + 2*In(2,:);
        Both = Own == 3;
        Own(Both) = 1 + (C(2,Both) > C(1,Both));
        for c = find(Own > 0)
            iO = Own(c);  iX = 3 - iO;
            for q = 1:2
                if any(NTr(:,q,c) < P.MinTrial), continue; end
                Rows(end+1,:) = [s, PV(c), iT, q, Cue(iO,q,c), Cue(iX,q,c), ...
                                 Out(iO,q,c), Out(iX,q,c)]; %#ok<AGROW>
            end
        end
    end
    fprintf('  %s: %d cells (%d PV)\n', Base, NCell, sum(PV));
end

function H = ResponseSign(F_Task, Geom, nPSTH, ImgHz, P)
% Sign of each cell's response to each cue (1 excited, -1 suppressed, 0
% n.s.), pooling correct and incorrect trials. t-test when the Shapiro-Wilk
% test finds the trials normal, signed-rank otherwise. Without swtest on
% the path every cell gets the signed-rank test.
    CueX = [1 1 2 2];  CueY = {[1 2],[3 4],[1 2],[3 4]};
    nBase = nPSTH(1) - round(P.Pre*ImgHz) + 1 : nPSTH(1);
    nResp = nPSTH(1) + 1 : nPSTH(1) + round(P.Post*ImgHz);
    HasSW = exist('swtest','file') == 2;
    H = nan(4,Geom.NCell);
    for iCue = 1:4
        Blk = BuildCond(F_Task, CueX(iCue), CueY{iCue}, Geom);
        if size(Blk,3) < P.MinTrial, continue; end
        Av = permute(mean(Blk(nResp,:,:),1,'omitnan') ...
                   - mean(Blk(nBase,:,:),1,'omitnan'), [2 3 1]);
        for c = 1:Geom.NCell
            a = Av(c,:);  a = a(~isnan(a))';
            if numel(a) < P.MinTrial, continue; end
            if HasSW, SW = swtest(a); else, SW = 1; end
            if SW == 0, [~,Pv] = ttest(a); else, Pv = signrank(a); end
            if Pv >= P.PThresh,   H(iCue,c) = 0;
            elseif median(a) > 0, H(iCue,c) = 1;
            else,                 H(iCue,c) = -1;
            end
        end
    end
end

function [CueMu, OutMu, NTrial] = TraceAmp(Q, x, y, Geom, nPSTH, ImgHz, P)
% Mean of the trial-averaged, outcome-aligned trace over the cue window and
% over the outcome window. Each trial is baselined on the Pre seconds before
% ITS OWN stimulus, located from the stimulus-to-outcome delay RWPN_TI.
    NCell = Geom.NCell;
    CueMu = nan(1,NCell);  OutMu = nan(1,NCell);  NTrial = zeros(1,NCell);
    Blk = BuildCond(Q.F_RWPN, x, y, Geom);
    NTr = size(Blk,3);
    if NTr == 0, return; end
    D = Q.RWPN_TI{x,y}(:,1);
    if numel(D) < NTr
        Fill = median(D,'omitnan');
        if isnan(Fill), Fill = 1.0; end
        D = [D; repmat(Fill, NTr-numel(D), 1)];
    end
    D = D(1:NTr);

    NBin = size(Blk,1);
    TAx  = (((1:NBin) - nPSTH(1)) - 0.5) / ImgHz;
    iOut = TAx >= P.OutWin(1) & TAx <= P.OutWin(2);
    Sm = zeros(NBin,NCell);  Cn = zeros(NBin,NCell);
    for t = 1:NTr
        i1 = max(nPSTH(1) - round((D(t)+P.Pre)*ImgHz) + 1, 1);
        i2 = min(nPSTH(1) - round(D(t)*ImgHz), NBin);
        if i2 < i1, continue; end
        b = mean(Blk(i1:i2,:,t), 1, 'omitnan');
        V = Blk(:,:,t) - repmat(b, NBin, 1);
        Ok = ~isnan(V);  V(~Ok) = 0;
        Sm = Sm + V;  Cn = Cn + Ok;
        NTrial = NTrial + (all(Ok(iOut,:),1) & ~isnan(b));
    end
    Mu = Sm ./ max(Cn,1);
    Mu(Cn < P.MinTrial) = NaN;

    Dv   = D(~isnan(D));
    CueA = -prctile(Dv, P.CueBandPrc(2));
    CueB = min(-prctile(Dv, P.CueBandPrc(1)) + P.CueWinSec, -P.CueGap);
    CueMu = mean(Mu(TAx >= CueA & TAx <= CueB, :), 1, 'omitnan');
    OutMu = mean(Mu(iOut,:), 1, 'omitnan');
    CueMu(NTrial < P.MinTrial) = NaN;
    OutMu(NTrial < P.MinTrial) = NaN;
end

function DrawBars(Ax, M, SE, Pv, Lab, YL)
% One cohort: stimulus pair then outcome pair; filled within, open cross.
    Col = [0.55 0.55 0.55; 0.40 0.85 0.35];
    hold(Ax,'on');
    Dy = 0.03*diff(YL);
    for m = 1:2
        Xb = [m-0.19, m+0.19];
        bar(Ax, Xb(1), M(m,1), 0.32, 'FaceColor',Col(m,:),'EdgeColor',Col(m,:));
        bar(Ax, Xb(2), M(m,2), 0.32, 'FaceColor','w','EdgeColor',Col(m,:),'LineWidth',1);
        errorbar(Ax, Xb, M(m,:), SE(m,:), 'k','LineStyle','none','CapSize',5);
        if isnan(Pv(m)), continue; end
        Y = max([M(m,:) + SE(m,:), 0]) + Dy;
        line(Ax, Xb, [Y Y], 'Color','k','LineWidth',0.8);
        text(Ax, m, Y, StarStr(Pv(m)), 'FontName','Arial','FontSize',9, ...
             'HorizontalAlignment','center','VerticalAlignment','bottom');
    end
    line(Ax, [0.5 2.5], [0 0], 'Color','k','LineWidth',0.8);
    set(Ax,'XLim',[0.5 2.5],'YLim',YL,'XTick',1:2,'XTickLabel',Lab, ...
           'TickDir','out','Box','off','FontName','Arial','FontSize',8);
end

function S = StarStr(P)
    if P < 0.001,     S = '***';
    elseif P < 0.01,  S = '**';
    elseif P < 0.05,  S = '*';
    else,             S = 'n.s.';
    end
end

function s = SemCol(v)
% SEM over the CELLS in one bar.
%
% NaNs drop out of the spread AND the count together, so n is the
% number of cells the mean was actually taken over rather than the
% number of rows in the group. A single cell gives NaN, not zero: one
% cell says nothing about the spread, and a zero-length error bar
% would read as a perfectly measured mean.
    v = v(~isnan(v));
    if numel(v) < 2, s = NaN; else, s = std(v) / sqrt(numel(v)); end
end

function p = SignRankP(a, b)
% Two-sided Wilcoxon signed-rank on the PAIRED difference a - b.
%
% PAIRED, because a and b are the same cells on the two modalities -
% every cell supplies both. The per-cell difference is the quantity
% the stars are about, and testing a against b as two independent
% samples would discard the pairing and ask a weaker question.
%
% RANK-BASED rather than a paired t: these amplitudes are
% right-skewed with a long tail, so a handful of large cells would
% otherwise carry the result.
%
% A pair with either side missing is dropped WHOLE - a cell has to
% supply both bars to say anything about the difference between them.
% Fewer than 6 usable pairs returns NaN rather than a p-value: the
% two-sided exact test cannot go below 2/2^5 = 0.0625 at n = 5, so it
% could never reach significance and a printed number would only
% invite reading one. NaN draws no mark at all, which is the honest
% rendering of a pair that was not tested.
    k = ~isnan(a) & ~isnan(b);
    d = a(k) - b(k);
    d = d(d ~= 0);          % zero differences carry no sign
    if numel(d) < 6, p = NaN; return; end
    p = signrank(d);
end

function Q = HolmP(P)
% Holm-Bonferroni adjusted P values, in the order the input was given.
%
% Holm rather than plain Bonferroni because it controls the same thing
% - the chance of ANY false positive in the family - while rejecting
% at least as much.
%
% The step-down rule: sort the m P values, multiply the smallest by m,
% the next by m-1, and so on, then take a RUNNING MAXIMUM so the
% adjusted values cannot decrease down the list. Without that running
% maximum a large raw P can come out smaller than a smaller one beside
% it, which is a wrong answer rather than a rounding artefact.
%
% NaN entries are not tests. They are carried through as NaN and are
% NOT counted in m - a group too small to test must not make the real
% tests harder to pass.
    P = P(:)';
    Q = nan(size(P));
    Ok = find(~isnan(P));
    m  = numel(Ok);
    if m == 0, return; end
    [Ps, Ord] = sort(P(Ok), 'ascend');
    Adj = cummax(Ps .* (m:-1:1));
    Adj = min(Adj, 1);
    Back = nan(1, m);
    Back(Ord) = Adj;
    Q(Ok) = Back;
end

function Out = BuildCond(FCell, x, yList, Geom)
% The trials of one condition as NBin x NCell x NTrial, planes stacked.
    NPlaneCell = Geom.NPlaneCell;  Offset = Geom.Offset;
    NCell = Geom.NCell;  NBin = Geom.NBin;
    nPlane = numel(NPlaneCell);  PlaneStack = cell(1,nPlane);
    for k = 1:nPlane
        Chunk = [];
        for y = yList
            if size(FCell{k},1) < x || size(FCell{k},2) < y, continue; end
            Blk = FCell{k}{x,y};
            if ~isempty(Blk), Chunk = cat(3, Chunk, Blk); end
        end
        if isempty(Chunk), Chunk = nan(NBin, NPlaneCell(k), 0); end
        PlaneStack{k} = Chunk;
    end
    NTr  = cellfun(@(c) size(c,3), PlaneStack);
    NUse = min(NTr(NTr>0));  if isempty(NUse), NUse = 0; end
    Out  = nan(NBin, NCell, NUse);
    for k = 1:nPlane
        if NUse > 0 && size(PlaneStack{k},3) >= NUse
            Out(:, Offset(k)+(1:NPlaneCell(k)), :) = PlaneStack{k}(:,:,1:NUse);
        end
    end
end

function PVMask = BuildPVMask(RedIdx, NPlaneCell, Offset, NCell, Mode, HasFC, Q, s)
% RedIdx has been written under several conventions. Rather than assume
% one, work out which indices are consistent with the plane sizes.
    NRed = min(numel(NPlaneCell), numel(RedIdx));
    RedRaw = cell(1,NRed);
    for k = 1:NRed, RedRaw{k} = RedIdx{k}(:)'; end
    NonEmpty = find(~cellfun(@isempty, RedRaw));
    if isempty(NonEmpty), PVMask = false(1,NCell); return; end

    OkLocal  = all(arrayfun(@(k) max(RedRaw{k}) <= NPlaneCell(k), NonEmpty));
    OkGlobal = all(arrayfun(@(k) min(RedRaw{k}) >  Offset(k) & ...
                                 max(RedRaw{k}) <= Offset(k)+NPlaneCell(k), NonEmpty));
    OkLoose  = all(arrayfun(@(k) max(RedRaw{k}) <= NCell, NonEmpty));

    FCLooksLikeMap = false;
    if HasFC && isfield(Q,'FilteredCell') && iscell(Q.FilteredCell)
        FCLooksLikeMap = all(arrayfun(@(k) ...
            numel(Q.FilteredCell{k}) == NPlaneCell(k) && ...
            max(Q.FilteredCell{k}(:)) >= NPlaneCell(k), 1:numel(NPlaneCell)));
    end

    if strcmp(Mode,'auto')
        if FCLooksLikeMap, Mode = 'PreFilter';
        elseif OkGlobal && (~OkLocal || all(NonEmpty==1)), Mode = 'Global';
        elseif OkLocal, Mode = 'PlaneLocal';
        elseif OkLoose, Mode = 'GlobalLoose';
        else, error('Session %d: RedIdx fits no known convention.', s);
        end
    end

    PVMask = false(1,NCell);
    switch Mode
        case 'PlaneLocal'
            for k = NonEmpty, PVMask(Offset(k) + RedRaw{k}) = true; end
        case {'Global','GlobalLoose'}
            for k = NonEmpty, PVMask(RedRaw{k}) = true; end
        case 'PreFilter'
            for k = NonEmpty
                [Tf, Col] = ismember(RedRaw{k}, Q.FilteredCell{k}(:)');
                PVMask(Offset(k) + Col(Tf)) = true;
            end
    end
    fprintf('  RedIdx read as %s -> %d PV cells\n', Mode, sum(PVMask));
end
