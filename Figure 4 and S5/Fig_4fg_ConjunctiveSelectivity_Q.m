%% =====================================================================
%  FIGURE 4f, 4g
%
%  Conjunctive selectivity: do go-preferring cells prefer reward, and
%  no-go-preferring cells prefer punishment?
%
%    Fig 4f   PV cells
%    Fig 4g   non-PV cells
%  Each figure: stimulus vs outcome selectivity scatter for early-training
%  and expert-task, and Q of the auditory- and visual-responsive cells.
%
%  For each cell
%      x = stimulus SI = (go - no-go) / (|go| + |no-go|)
%      y = outcome SI  = (reward - punishment) / (|reward| + |punishment|)
%      w = x * y       (dot colour)
%  and the population is summarised by the signed quadrant mass
%      Q = sum(w) / sum(|w|)          in [-1, 1]
%  Q is anchored at the origin and is NOT a correlation.
%
%  x is measured in the cell's own modality; y pools the visual and auditory
%  trials. In the scatter a cell responsive in both modalities appears once,
%  with the modality it answers more strongly. In the Q bars it is counted
%  in both the auditory and the visual group.
%
%  The band behind each bar is the central 95% of Q in surrogate groups of
%  the same cell count, with x and y drawn uniformly from [-1 1]. Stars test
%  the bar against those surrogates.
%
%  INPUT   one folder per cohort (CohortDir), one .mat per session with
%          F_Task, F_RWPN, RWPN_TI, ImgHz, nPSTH, RedIdx, FilteredCell
%  OUTPUT  (current folder)
%          Fig 4f, PV Conjunctive Selectivity.svg
%          Fig 4g, non-PV Conjunctive Selectivity.svg
%          Fig 4fg, Source Data.mat
%% =====================================================================
function Fig_4fg_ConjunctiveSelectivity_Q

%% --------------------------- USER SETTINGS ---------------------------
ExampleDir = fullfile(fileparts(mfilename('fullpath')), 'Example Data');
CohortDir  = { fullfile(ExampleDir, '01 Early-training Data'), ...
               fullfile(ExampleDir, '02 Expert-task Data') };
CohortName = {'Early-training','Expert-task'};

%  a cohort without session files is skipped
Has = cellfun(@(d) ~isempty(dir(fullfile(d,'*.mat'))), CohortDir);
if ~any(Has), error('No session files found.'); end
CohortDir = CohortDir(Has);  CohortName = CohortName(Has);

P.Pre      = 0.5;       % baseline before the stimulus (s)
P.Post     = 1.0;       % response window (s), stimulus and outcome alike
P.MinTrial = 5;         % trials per cue, per cell, for responsiveness
P.PThresh  = 0.05;      % responsiveness
P.MinAmp   = 2;         % drop an index when |A| + |B| is below this (%dF/F)
P.AmpCap   = 500;       % drop implausible amplitudes (%dF/F)

NShuf      = 1000;      % surrogate groups per bar
RngSeed    = 261022;
ColGamma   = 0.25;      % dot colour: sign(w) * |w|^ColGamma

%% ------------------------- LOAD, INDEX, SUMMARISE ---------------------
rng(RngSeed);
ClassName = {'PV','non-PV'};
ModName   = {'Aud','Vis'};
NCo = numel(CohortDir);
Scatter = struct('X',{},'Y',{},'Sess',{},'Q',{});       % class x cohort
Bar     = struct('Q',{},'N',{},'ShufLo',{},'ShufHi',{},'P',{});
for iCo = 1:NCo
    D = dir(fullfile(CohortDir{iCo}, '*.mat'));
    fprintf('\n%s\n', CohortName{iCo});
    C = struct('Cue',[],'Out',[],'H',[],'PV',[],'Sess',[]);
    for s = 1:numel(D)
        A = ScanSession(fullfile(D(s).folder, D(s).name), s, P);
        for F = fieldnames(C)', C.(F{1}) = [C.(F{1}), A.(F{1})]; end
    end

    %  selectivity indices; stimulus row 1 auditory, row 2 visual
    [SA, MagA] = SelIdx(C.Cue(3,:), C.Cue(4,:), P.MinAmp, P.AmpCap);
    [SV, MagV] = SelIdx(C.Cue(1,:), C.Cue(2,:), P.MinAmp, P.AmpCap);
    StimSI = [SA; SV];
    OutSI  = SelIdx(C.Out(1,:), C.Out(2,:), P.MinAmp, P.AmpCap);

    %  responsive = excited by the go or the no-go cue of that modality
    Resp = [C.H(3,:) == 1 | C.H(4,:) == 1;  C.H(1,:) == 1 | C.H(2,:) == 1];
    OwnA = Resp(1,:) & (~Resp(2,:) | (MagA >= MagV & ~isnan(MagA)));
    OwnSI = StimSI(2,:);  OwnSI(OwnA) = StimSI(1,OwnA);

    for iP = 1:2
        InClass = C.PV == 2-iP;
        k = InClass & any(Resp,1) & ~isnan(OwnSI) & ~isnan(OutSI);
        Scatter(iP,iCo) = struct('X',OwnSI(k),'Y',OutSI(k),'Sess',C.Sess(k), ...
                                 'Q',QMassOf(OwnSI(k), OutSI(k)));
        for iM = 1:2
            k = InClass & Resp(iM,:) & ~isnan(StimSI(iM,:)) & ~isnan(OutSI);
            Bar(iP,iCo,iM) = QBar(StimSI(iM,k), OutSI(k), NShuf);
        end
    end
end

%% ------------------------------- FIGURES ------------------------------
FigName = {'Fig 4f, PV Conjunctive Selectivity', ...
           'Fig 4g, non-PV Conjunctive Selectivity'};
for iP = 1:2
    Fig = figure('Position',[60 60+330*(iP-1) 820 290],'Color','w','Name',FigName{iP});
    for iCo = 1:NCo
        Ax = axes('Parent',Fig,'Position',[0.05+0.29*(iCo-1) 0.10 0.24 0.68]);
        DrawScatter(Ax, Scatter(iP,iCo), ColGamma);
        title(Ax, {CohortName{iCo}, sprintf('Q = %.2f', Scatter(iP,iCo).Q)}, ...
              'FontName','Arial','FontSize',9,'FontWeight','normal');
    end
    Cb = colorbar(Ax,'Position',[0.625 0.22 0.012 0.44]);
    Tk = [-1 -0.5 0 0.5 1];
    set(Cb,'Ticks',sign(Tk).*abs(Tk).^ColGamma,'TickLabels',string(Tk), ...
           'FontName','Arial','FontSize',7);
    title(Cb,'w','FontSize',8);
    Ax = axes('Parent',Fig,'Position',[0.75 0.16 0.23 0.62]);
    DrawQBars(Ax, reshape(Bar(iP,:,:), NCo, 2), CohortName, ModName);
    annotation(Fig,'textbox',[0 0.92 1 0.08],'String',ClassName{iP}, ...
        'EdgeColor','none','HorizontalAlignment','center','FontName','Arial', ...
        'FontSize',11);
    exportgraphics(Fig, [FigName{iP} '.svg'], 'ContentType','vector');
end

%% ------------------------- NUMBERS BEHIND THE BARS --------------------
fprintf('\n%-7s %-15s %-9s %6s %6s   %-16s %s\n', 'class','cohort','cells', ...
        'Q','n','shuffle 95%','p vs shuffle');
for iP = 1:2
    for iCo = 1:NCo
        fprintf('%-7s %-15s %-9s %+6.2f %6d\n', ClassName{iP}, CohortName{iCo}, ...
                'scatter', Scatter(iP,iCo).Q, numel(Scatter(iP,iCo).X));
        for iM = 1:2
            B = Bar(iP,iCo,iM);
            fprintf('%-7s %-15s %-9s %+6.2f %6d   [%+0.2f %+0.2f]    %.3g\n', ...
                    ClassName{iP}, CohortName{iCo}, ModName{iM}, B.Q, B.N, ...
                    B.ShufLo, B.ShufHi, B.P);
        end
    end
end
Dims = struct('Scatter','class x cohort','Bar','class x cohort x modality', ...
              'Class',{ClassName},'Cohort',{CohortName},'Modality',{ModName});
save('Fig 4fg, Source Data.mat', 'Scatter', 'Bar', 'Dims');
end

%% ============================== FUNCTIONS =============================

function A = ScanSession(File, s, P)
% Stimulus and outcome amplitudes, responsiveness and PV label per cell.
    Q = load(File);
    [~,Base] = fileparts(File);
    nPSTH = Q.nPSTH;  ImgHz = Q.ImgHz(1);
    NPlaneCell = cellfun(@(c) size(c{1,1},2), Q.F_Task(:)');
    NCell  = sum(NPlaneCell);
    Offset = [0 cumsum(NPlaneCell(1:end-1))];
    Geom   = struct('NPlaneCell',NPlaneCell,'Offset',Offset, ...
                    'NCell',NCell,'NBin',sum(nPSTH));
    A.PV   = BuildPVMask(Q.RedIdx, NPlaneCell, Offset, NCell, 'auto', ...
                         isfield(Q,'FilteredCell'), Q, s);
    A.Sess = repmat(s, 1, NCell);
    nBase  = nPSTH(1) - round(P.Pre*ImgHz) + 1 : nPSTH(1);
    nResp  = nPSTH(1) + 1 : nPSTH(1) + round(P.Post*ImgHz);

    %  stimulus-aligned: V go, V no-go, A go, A no-go (all outcomes)
    CueX = [1 1 2 2];  CueY = {[1 2],[3 4],[1 2],[3 4]};
    HasSW = exist('swtest','file') == 2;
    A.Cue = nan(4,NCell);  A.H = nan(4,NCell);
    for iCue = 1:4
        A.Cue(iCue,:) = AmpOf(Q.F_Task, CueX(iCue), CueY{iCue}, nResp, nBase, Geom);
        %  responsiveness: t-test when the Shapiro-Wilk test finds the trials
        %  normal, signed-rank otherwise (always, without swtest on the path)
        Blk = BuildCond(Q.F_Task, CueX(iCue), CueY{iCue}, Geom);
        if size(Blk,3) < P.MinTrial, continue; end
        Av = permute(mean(Blk(nResp,:,:),1,'omitnan') ...
                   - mean(Blk(nBase,:,:),1,'omitnan'), [2 3 1]);
        for c = 1:NCell
            a = Av(c,:);  a = a(~isnan(a))';
            if numel(a) < P.MinTrial, continue; end
            if HasSW, SW = swtest(a); else, SW = 1; end
            if SW == 0, [~,Pv] = ttest(a); else, Pv = signrank(a); end
            if Pv >= P.PThresh,   A.H(iCue,c) = 0;
            elseif median(a) > 0, A.H(iCue,c) = 1;
            else,                 A.H(iCue,c) = -1;
            end
        end
    end

    %  outcome-aligned, visual and auditory trials pooled: hit, false alarm.
    %  Baseline = the Pre seconds before each trial's own stimulus.
    BaseSpec = struct('Mode','PreStim','Pre',P.Pre,'nPre',nPSTH(1), ...
                      'ImgHz',ImgHz,'TI',{Q.RWPN_TI});
    A.Out = [AmpOf(Q.F_RWPN, [1 2], 1, nResp, nBase, Geom, BaseSpec); ...
             AmpOf(Q.F_RWPN, [1 2], 4, nResp, nBase, Geom, BaseSpec)];
    fprintf('  %s: %d cells (%d PV)\n', Base, NCell, sum(A.PV));
end

function B = QBar(X, Y, NS)
% Q of one group against NS surrogate groups of the same cell count.
    N = numel(X);
    B = struct('Q',QMassOf(X,Y),'N',N,'ShufLo',NaN,'ShufHi',NaN,'P',NaN);
    if N < 3 || isnan(B.Q), return; end
    Qs = nan(1,NS);
    for b = 1:NS, Qs(b) = QMassOf(2*rand(1,N)-1, 2*rand(1,N)-1); end
    B.ShufLo = prctile(Qs, 2.5);
    B.ShufHi = prctile(Qs, 97.5);
    B.P = min(max(2*min(mean(Qs >= B.Q), mean(Qs <= B.Q)), 1/(NS+1)), 1);
end

function Q = QMassOf(X, Y)
% Signed quadrant mass.
    W = X .* Y;
    if sum(abs(W)) > 0, Q = sum(W) / sum(abs(W)); else, Q = NaN; end
end

function DrawScatter(Ax, S, Gamma)
    hold(Ax,'on');
    line(Ax,[-1 1],[0 0],'Color','k','LineWidth',1);
    line(Ax,[0 0],[-1 1],'Color','k','LineWidth',1);
    W = S.X .* S.Y;
    [~,Ord] = sort(abs(W));                      % strongest cells on top
    Sz = min(max(2200/max(numel(W),1), 5), 14);
    scatter(Ax, S.X(Ord), S.Y(Ord), Sz, sign(W(Ord)).*abs(W(Ord)).^Gamma, ...
            'filled','MarkerFaceAlpha',0.7);
    t = linspace(-1,1,256)';  Grey = [0.93 0.93 0.93];
    Map = Grey + ([0 0 1] - Grey).*max(-t,0) + ([1 0 0] - Grey).*max(t,0);
    colormap(Ax, Map);  caxis(Ax, [-1 1]);
    axis(Ax,'equal');  axis(Ax,[-1.25 1.25 -1.25 1.25]);  axis(Ax,'off');
    Ax.Title.Visible = 'on';
    Opt = {'FontName','Arial','FontSize',8,'HorizontalAlignment'};
    text(Ax, 1.05, 0,'GO',Opt{:},'left');   text(Ax,-1.05, 0,'NG',Opt{:},'right');
    text(Ax, 0, 1.12,'RW',Opt{:},'center'); text(Ax, 0,-1.12,'PN',Opt{:},'center');
end

function DrawQBars(Ax, B, CohortName, ModName)
% B is cohort x modality. Pale band = shuffle control.
    Col = [0.10 0.27 0.50; 0.78 0.17 0.27];
    hold(Ax,'on');
    X = [1 2; 3.4 4.4];  X = X(1:size(B,1),:);  XMax = X(end) + 0.6;
    for iCo = 1:size(B,1)
        for iM = 1:2
            b = B(iCo,iM);  x = X(iCo,iM);
            if isnan(b.Q), continue; end
            if ~isnan(b.ShufLo)
                patch(Ax, x+0.45*[-1 1 1 -1], [b.ShufLo b.ShufLo b.ShufHi b.ShufHi], ...
                      [0.85 0.87 0.95],'EdgeColor','none');
            end
            bar(Ax, x, b.Q, 0.65,'FaceColor',Col(iM,:),'EdgeColor','none');
            if ~isnan(b.ShufLo)
                line(Ax, x+0.45*[-1 1], b.ShufLo*[1 1],'Color',[0.55 0.62 0.80]);
                line(Ax, x+0.45*[-1 1], b.ShufHi*[1 1],'Color',[0.55 0.62 0.80]);
            end
            text(Ax, x, max([b.Q 0]) + 0.02, StarStr(b.P),'FontName','Arial', ...
                 'FontSize',9,'HorizontalAlignment','center','VerticalAlignment','bottom');
        end
        text(Ax, mean(X(iCo,:)), 1.12, CohortName{iCo},'FontName','Arial', ...
             'FontSize',8,'HorizontalAlignment','center');
    end
    line(Ax,[0.4 XMax],[0 0],'Color','k','LineWidth',0.8);
    Lo = min([-0.5, [B.Q], [B.ShufLo]]);
    set(Ax,'XLim',[0.4 XMax],'YLim',[max(-1,Lo) 1],'YTick',-1:0.5:1, ...
           'XTick',reshape(X',1,[]),'XTickLabel',repmat(ModName,1,size(B,1)), ...
           'TickDir','out','Box','off','FontName','Arial','FontSize',8);
    ylabel(Ax,'Signed quadrant mass (Q)');
end

function S = StarStr(P)
    if isnan(P),       S = '';
    elseif P <= 0.001, S = '***';
    elseif P <= 0.01,  S = '**';
    elseif P <= 0.05,  S = '*';
    else,              S = '';
    end
end

function A = AmpOf(FCell, StimX, yList, nResp, nBase, Geom, BaseSpec)
% One amplitude per cell, pooled over the stimulus groups in StimX and
% the outcome bins in yList. Each trial contributes (mean over the
% response bins) minus (mean over its baseline bins); the trials are then
% averaged. NaN for a cell with no such trials.
%
% BaseSpec selects the baseline:
%   empty, or .Mode = 'PreOutcome'  the fixed nBase bins before the
%       alignment point. On an outcome-aligned block that window already
%       holds the cue response, so it subtracts the cue response out.
%   .Mode = 'PreStim'  the .Pre seconds before THAT TRIAL'S stimulus,
%       located from the per-trial delay in .TI{x,y}(:,1).
    if nargin < 7, BaseSpec = []; end
    UsePreStim = ~isempty(BaseSpec) && strcmp(BaseSpec.Mode,'PreStim');
    NCell = Geom.NCell;
    Rall  = [];
    for x = StimX
        for y = yList
            Blk = BuildCond(FCell, x, y, Geom);
            NTr = size(Blk,3);
            if NTr == 0, continue; end

            if UsePreStim
                Del = [];
                if size(BaseSpec.TI,1) >= x && size(BaseSpec.TI,2) >= y && ...
                   ~isempty(BaseSpec.TI{x,y})
                    Del = BaseSpec.TI{x,y}(:,1);
                end
                if numel(Del) < NTr
                    Fill = median(Del,'omitnan');
                    if isnan(Fill), Fill = 1.0; end
                    Del = [Del(:); repmat(Fill, NTr-numel(Del), 1)];
                end
                B = nan(NCell, NTr);
                for t = 1:NTr
                    i1 = BaseSpec.nPre - round((Del(t)+BaseSpec.Pre)*BaseSpec.ImgHz) + 1;
                    i2 = BaseSpec.nPre - round(Del(t)*BaseSpec.ImgHz);
                    % the recorded pre-window can be shorter than
                    % delay + Pre; use whatever of it precedes the
                    % stimulus rather than dropping the trial
                    i1 = max(i1, 1);  i2 = min(i2, size(Blk,1));
                    if i2 < i1, continue; end
                    B(:,t) = mean(Blk(i1:i2,:,t), 1, 'omitnan');
                end
            else
                B = squeeze(mean(Blk(nBase,:,:),1,'omitnan'));
                if NCell == 1, B = B(:)'; end
                if size(B,1) ~= NCell, B = B'; end
            end

            R = squeeze(mean(Blk(nResp,:,:),1,'omitnan'));
            if NCell == 1, R = R(:)';    end   % squeeze drops the cell dim
            if size(R,1) ~= NCell, R = R'; end % one trial -> column vector
            Rall = [Rall, R - B]; %#ok<AGROW>
        end
    end
    if isempty(Rall), A = nan(1,NCell); return; end
    A = mean(Rall, 2, 'omitnan')';
    A(all(isnan(Rall), 2)') = NaN;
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

function [SI, Mag] = SelIdx(A, B, MinAmp, AmpCap)
% Bounded contrast index on two mean amplitudes, plus the magnitude that
% produced it. The |A| + |B| denominator stays defined when a response is
% suppressed, which (A + B) does not.
    A = A(:)';  B = B(:)';
    Mag = abs(A) + abs(B);
    SI  = (A - B) ./ Mag;
    Bad = isnan(A) | isnan(B) | Mag < MinAmp | Mag == 0;
    if ~isempty(AmpCap), Bad = Bad | abs(A) > AmpCap | abs(B) > AmpCap; end
    SI(Bad)  = NaN;
    Mag(Bad) = NaN;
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
