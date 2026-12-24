%% =====================================================================
%  FIGURE S5a-d
%
%  Mean stimulus, reward and false-alarm (FA) amplitude of excitatory go
%  and no-go cells, on their own modality's trials (within-modal, filled)
%  and on the other modality's trials (cross-modal, open).
%
%    Fig S5a  V1, conditioning          Fig S5c  PPC, conditioning
%    Fig S5b  V1, expert                Fig S5d  PPC, expert
%
%  Go cell:    excited by the go cue, not by the no-go cue, and go response
%              >= CuePrefRatio x no-go response. No-go cell: the mirror.
%              A cell that qualifies in both modalities is assigned to the
%              modality with the stronger response.
%  Stimulus:   mean over [0 Post] s from the stimulus.
%  Reward:     mean over OutWin from the reward, on hit trials.
%  FA:         mean over OutWin from the first lick inside RespWin on FA
%              trials (the lick that would earn the reward on a hit trial).
%  Everything is relative to the Pre s before the stimulus of the same trial.
%
%  Error bars are +/-1 session-bootstrap SE. Stars are a paired session
%  bootstrap on within- minus cross-modal, Holm-corrected over the six
%  comparisons of a panel. With a single session the
%  bars show SEM over cells and a Wilcoxon signed-rank test instead.
%
%  INPUT   one .mat per session, named Conditioning_PPC_*, Conditioning_V1_*,
%          Expert_PPC_* or Expert_V1_*, with F_Task, F_RWPN,
%          RWPN_TI, LickStimAligned, nPSTH, ImgHz
%  OUTPUT  (current folder)
%          Fig S5a, V1 Conditioning.svg   (S5b, S5c, S5d likewise)
%          Fig S5abcd, Source Data.mat
%% =====================================================================
function Fig_S5abcd_AmplitudeBars

%% --------------------------- USER SETTINGS ---------------------------
DataDir = fullfile(fileparts(mfilename('fullpath')), 'Example Data', '03 Conditioning Data');

%  Session files of all panels go into DataDir; the panel is taken from the
%  start of the file name.
%  S5c was made with a shorter outcome window and a stricter go / no-go ratio
%  than the other three panels.
%               panel   data                OutWin (s)  CuePrefRatio
Panel = { 'S5a', 'V1 Conditioning',  [0 3],      1; ...
          'S5b', 'V1 Expert',        [0 3],      1; ...
          'S5c', 'PPC Conditioning', [0 1.5],    2; ...
          'S5d', 'PPC Expert',       [0 3],      1 };

P.Pre      = 0.5;           % baseline before the stimulus (s)
P.Post     = 1.0;           % stimulus response window (s)
P.RespWin  = [1.0 3.05];    % where the FA lick is searched (s from stimulus)
P.MinTrial = 5;             % trials per condition, per cell
P.PThresh  = 0.05;          % responsiveness
NBoot      = 2000;          % session bootstrap
RngSeed    = 7;

%% ------------------------------- PANELS -------------------------------
TypeName = {'Go cells','No-go cells'};
PairName = {{'Go','Reward','FA'}, {'No-go','Reward','FA'}};
Row = {};  Cells = struct();
for iF = 1:size(Panel,1)
    Word = strsplit(Panel{iF,2});             % e.g. Conditioning_PPC_*.mat
    D = dir(fullfile(DataDir, [Word{2} '_' Word{1} '_*.mat']));
    if isempty(D), continue; end            % a panel without data is skipped
    P.OutWin = Panel{iF,3};  P.CuePrefRatio = Panel{iF,4};
    rng(RngSeed);
    fprintf('\nFig %s, %s\n', Panel{iF,1:2});

    %  Columns: session, cell, type (1 go, 2 no-go), stimulus within, cross,
    %  reward within, cross, FA within, cross
    R = [];
    for s = 1:numel(D)
        R = [R; ScanSession(fullfile(D(s).folder, D(s).name), s, P)]; %#ok<AGROW>
    end
    Cells.(Panel{iF,1}) = R;

    M = nan(3,2,2);  SE = M;  PRaw = nan(3,2);  N = zeros(3,2);  NS = N;
    for t = 1:2
        for m = 1:3
            V = R(R(:,3) == t, [1, 2+2*m, 3+2*m]);
            V = V(all(~isnan(V),2), :);
            N(m,t) = size(V,1);  NS(m,t) = numel(unique(V(:,1)));
            [M(m,:,t), SE(m,:,t), PRaw(m,t)] = PairStats(V(:,2:3), V(:,1), NBoot);
        end
    end
    PHolm = reshape(HolmP(PRaw(:)), 3, 2);

    Name = sprintf('Fig %s, %s', Panel{iF,1:2});
    Fig  = figure('Position',[80 80 520 240], 'Color','w', 'Name',Name);
    YL   = [min(0, 1.15*min(M - SE,[],'all')), 1.3*max(M + SE,[],'all')];
    for t = 1:2
        Ax = subplot(1, 2, t, 'Parent', Fig);
        DrawBars(Ax, M(:,:,t), SE(:,:,t), PHolm(:,t), PairName{t}, YL);
        title(Ax, TypeName{t}, 'FontWeight','normal');
        if t == 1, ylabel(Ax, 'Amplitude (dF/F_0, %)'); end
    end
    sgtitle(Fig, [Panel{iF,2} '   (filled: within-modal, open: cross-modal)'], ...
            'FontName','Arial', 'FontSize',10);
    exportgraphics(Fig, [Name '.svg'], 'ContentType','vector');

    for t = 1:2
        for m = 1:3
            V = [M(m,1,t) SE(m,1,t) M(m,2,t) SE(m,2,t) N(m,t) NS(m,t) PRaw(m,t) PHolm(m,t)];
            fprintf('  %-12s %-7s %7.2f +- %4.2f  %7.2f +- %4.2f  n = %d (%d sessions)  p = %.2g, Holm %.2g\n', ...
                    TypeName{t}, PairName{t}{m}, V);
            Row(end+1,:) = [{Panel{iF,1}, TypeName{t}, PairName{t}{m}}, num2cell(V)]; %#ok<AGROW>
        end
    end
end
if isempty(Row), error('No session files found in %s.', DataDir); end
Bars = cell2table(Row, 'VariableNames', {'Panel','CellType','Measure','WithinMean', ...
    'WithinSE','CrossMean','CrossSE','NCells','NSessions','P','PHolm'});
CellCols = {'session','cell','type','stim_within','stim_cross', ...
            'reward_within','reward_cross','FA_within','FA_cross'};
save('Fig S5abcd, Source Data.mat', 'Bars', 'Cells', 'CellCols');
end

%% ============================== FUNCTIONS =============================

function Rows = ScanSession(File, s, P)
% The go / no-go cells of one session and their six amplitudes.
    Q = load(File, 'F_Task','F_RWPN','RWPN_TI','LickStimAligned','nPSTH','ImgHz');
    ImgHz = Q.ImgHz(1);  n0 = Q.nPSTH(1);
    First = cellfun(@(c) c{find(~cellfun(@isempty, c), 1)}, Q.F_Task, 'UniformOutput', false);
    NPlaneCell = cellfun(@(b) size(b,2), First(:)');
    Geom = struct('NPlaneCell',NPlaneCell, 'Offset',[0 cumsum(NPlaneCell(1:end-1))], ...
                  'NCell',sum(NPlaneCell), 'NBin',min(cellfun(@(b) size(b,1), First)));
    TAx   = ((1:Geom.NBin) - n0 - 0.5) / ImgHz;                 % bin centres (s)
    iBase = max(n0 - round(P.Pre*ImgHz) + 1, 1) : n0;
    iResp = n0 + 1 : min(n0 + round(P.Post*ImgHz), Geom.NBin);
    iOut  = find(TAx >= P.OutWin(1) & TAx <= P.OutWin(2));

    Stim = nan(2,2,Geom.NCell);  H = Stim;  Rew = nan(2,Geom.NCell);  FA = Rew;
    for x = 1:2                                                 % 1 visual, 2 auditory
        for q = 1:2                                             % 1 go, 2 no-go cue
            [Stim(x,q,:), H(x,q,:)] = StimResp(BuildCond(Q.F_Task, x, 2*q-1:2*q, Geom), ...
                                               iBase, iResp, P);
        end
        Rew(x,:) = RewardAmp(Q, x, Geom, n0, ImgHz, iBase, iOut, P);
        FA(x,:)  = FAAmp(Q, x, Geom, ImgHz, iBase, iOut, P);
    end

    Rows = [];
    for t = 1:2
        O  = reshape(Stim(:,t,:), 2, []);     HO = reshape(H(:,t,:), 2, []);
        X  = reshape(Stim(:,3-t,:), 2, []);   HX = reshape(H(:,3-t,:), 2, []);
        In = HO == 1 & HX ~= 1 & O >= P.CuePrefRatio * max(X, 0);
        Own = In(1,:) + 2*In(2,:);                              % 3 = both modalities
        b = Own == 3;  Own(b) = 1 + (O(2,b) >= O(1,b));
        for c = find(Own > 0)
            w = Own(c);  r = 3 - w;
            Rows(end+1,:) = [s c t O(w,c) O(r,c) Rew(w,c) Rew(r,c) FA(w,c) FA(r,c)]; %#ok<AGROW>
        end
    end
end


function [Mu, H] = StimResp(V, iBase, iResp, P)
% Stimulus response per cell, and its sign (+1 excited, -1 suppressed, 0 flat).
    NCell = size(V,2);  Mu = nan(1,NCell);  H = Mu;
    if size(V,3) == 0, return; end
    A = WinTrials(V - mean(V(iBase,:,:), 1, 'omitnan'), iResp);
    for c = 1:NCell
        a = A(c, ~isnan(A(c,:)))';
        if numel(a) < P.MinTrial, continue; end
        Mu(c) = mean(a);
        SW = 1;  if exist('swtest','file') == 2, SW = swtest(a); end
        if SW == 0, [~, p] = ttest(a); else, p = signrank(a); end
        H(c) = (p < P.PThresh) * (2*(median(a) > 0) - 1);
    end
end


function Mu = RewardAmp(Q, x, Geom, n0, ImgHz, iBase, iOut, P)
% Hit trials aligned to the reward. F_RWPN is F_Task shifted by the trial's
% reward delay, so the pre-stimulus baseline is read from F_Task.
    Bs = BuildCond(Q.F_Task, x, 1, Geom);
    Br = BuildCond(Q.F_RWPN, x, 1, Geom);
    NTr = size(Br,3);  Mu = nan(1, Geom.NCell);
    if NTr == 0, return; end
    D = nan(0,1);
    if ~isempty(Q.RWPN_TI{x,1}), D = Q.RWPN_TI{x,1}(:,1); end
    Fill = median(D, 'omitnan');  if isnan(Fill), Fill = 1; end
    D(end+1:NTr,1) = Fill;
    b = nan(1, Geom.NCell, NTr);
    for t = 1:NTr
        if size(Bs,3) == NTr && IsShifted(Bs(:,:,t), Br(:,:,t), round(D(t)*ImgHz))
            b(1,:,t) = mean(Bs(iBase,:,t), 1, 'omitnan');
        else                                    % baseline inside the reward block
            i1 = max(n0 - round((D(t) + P.Pre)*ImgHz) + 1, 1);
            i2 = min(n0 - round(D(t)*ImgHz), Geom.NBin);
            if i2 >= i1, b(1,:,t) = mean(Br(i1:i2,:,t), 1, 'omitnan'); end
        end
    end
    V  = Br - b;
    Mu = mean(mean(V(iOut,:,:), 3, 'omitnan'), 1, 'omitnan');
    Mu(sum(~isnan(WinTrials(V, iOut)), 2)' < P.MinTrial) = NaN;
end


function Ok = IsShifted(Bs, Br, S0)
% True if Br equals Bs shifted by S0 frames (+/-2).
    NBin = size(Bs,1);  Best = Inf;
    for s = max(S0-2, 0) : min(S0+2, NBin-5)
        d = abs(Bs(s+1:NBin,:) - Br(1:NBin-s,:));
        Best = min(Best, max(d(:), [], 'omitnan'));
    end
    Ok = Best <= 1e-4 * max(1, max(abs(Bs(:)), [], 'omitnan'));
end


function Mu = FAAmp(Q, x, Geom, ImgHz, iBase, iOut, P)
% FA trials aligned to the first lick inside RespWin.
    V = BuildCond(Q.F_Task, x, 4, Geom);
    A = nan(Geom.NCell, size(V,3));
    L = Q.LickStimAligned{x,4};
    for t = 1:min(numel(L), size(V,3))
        l = L{t}(:);  l = l(l >= P.RespWin(1) & l <= P.RespWin(2));
        if isempty(l), continue; end
        idx = iOut + round(min(l)*ImgHz);
        if idx(end) > Geom.NBin, continue; end
        A(:,t) = (mean(V(idx,:,t), 1, 'omitnan') - mean(V(iBase,:,t), 1, 'omitnan'))';
    end
    Mu = mean(A, 2, 'omitnan')';
    Mu(sum(~isnan(A), 2)' < P.MinTrial) = NaN;
end


function Out = BuildCond(F, x, yList, Geom)
% Trials of one condition, [time x cell x trial], planes side by side. The
% smallest trial count over planes is used.
    nPlane = numel(F);  PS = cell(1, nPlane);
    for k = 1:nPlane
        for y = yList
            if size(F{k},1) < x || size(F{k},2) < y || isempty(F{k}{x,y}), continue; end
            PS{k} = cat(3, PS{k}, double(F{k}{x,y}(1:Geom.NBin,:,:)));
        end
        if isempty(PS{k}), PS{k} = nan(Geom.NBin, Geom.NPlaneCell(k), 0); end
    end
    NTr = cellfun(@(c) size(c,3), PS);
    NUse = min([NTr(NTr > 0), Inf]);  if isinf(NUse), NUse = 0; end
    Out = nan(Geom.NBin, Geom.NCell, NUse);
    for k = find(NTr > 0)
        Out(:, Geom.Offset(k) + (1:Geom.NPlaneCell(k)), :) = PS{k}(:,:,1:NUse);
    end
end


function A = WinTrials(V, idx)
% Mean over the bins idx, [cell x trial].
    A = reshape(mean(V(idx,:,:), 1, 'omitnan'), size(V,2), size(V,3));
end


function [Mu, SE, p] = PairStats(V, Sess, NBoot)
% Within and cross means; session bootstrap, or signed-rank with one session.
    Mu = mean(V, 1);  SE = nan(1,2);  p = NaN;  n = size(V,1);
    if n < 2, return; end
    U = unique(Sess);
    if numel(U) < 2
        SE = std(V, 0, 1) / sqrt(n);  p = signrank(V(:,1), V(:,2));
        return
    end
    ByS = arrayfun(@(u) find(Sess == u), U, 'UniformOutput', false);
    B = nan(NBoot, 2);
    for b = 1:NBoot
        B(b,:) = mean(V(vertcat(ByS{randi(numel(U), numel(U), 1)}), :), 1);
    end
    SE = std(B, 0, 1);  d = B(:,1) - B(:,2);
    p  = min(max(2*min(mean(d <= 0), mean(d >= 0)), 1/NBoot), 1);
end


function Q = HolmP(P)
    Q = nan(size(P));  Ok = find(~isnan(P));  m = numel(Ok);
    if m == 0, return; end
    [Ps, o] = sort(P(Ok));
    Q(Ok(o)) = min(cummax((m:-1:1)' .* Ps(:)), 1);
end


function DrawBars(Ax, M, SE, p, Names, YL)
% Bar pairs: within-modal filled, cross-modal open.
    hold(Ax, 'on');
    Col = [0.62 0.62 0.62; 0.42 0.85 0.33; 0.42 0.85 0.33];
    Bg  = [0.94 0.94 0.94; 0.91 0.98 0.88; 0.91 0.98 0.88];
    for i = 1:3
        patch(Ax, i + 0.48*[-1 1 1 -1], YL([1 1 2 2]), Bg(i,:), 'EdgeColor','none');
        for j = 1:2
            if isnan(M(i,j)), continue; end
            Fc = Col(i,:);  if j == 2, Fc = [1 1 1]; end
            bar(Ax, i + 0.19*(2*j-3), M(i,j), 0.30, 'FaceColor',Fc, ...
                'EdgeColor',Col(i,:), 'LineWidth',1.2);
            errorbar(Ax, i + 0.19*(2*j-3), M(i,j), SE(i,j), 'k', 'CapSize',5);
        end
        if isnan(p(i)), continue; end
        y = max([M(i,:) + SE(i,:), 0]) + 0.06*diff(YL);
        plot(Ax, i + [-0.19 0.19], [y y], 'k');
        text(Ax, i, y, StarStr(p(i)), 'HorizontalAlignment','center', ...
             'VerticalAlignment','bottom', 'FontName','Arial', 'FontSize',9);
    end
    set(Ax, 'XLim',[0.5 3.5], 'YLim',YL, 'XTick',1:3, 'XTickLabel',Names, ...
        'TickDir','out', 'Box','off', 'Layer','top', 'FontName','Arial', 'FontSize',9);
end


function S = StarStr(p)
    if p < 0.001, S = '***'; elseif p < 0.01, S = '**';
    elseif p < 0.05, S = '*'; else, S = 'n.s.'; end
end
