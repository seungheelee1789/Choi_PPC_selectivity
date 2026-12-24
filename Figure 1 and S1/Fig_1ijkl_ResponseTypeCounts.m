%% =====================================================================
%  FIGURE 1i, 1j, 1k, 1l   -   response-property cell counts
%  ---------------------------------------------------------------------
%  Tests every cell against each cue, counts the cells of each response
%  type per session, and writes the counts to one Excel file:
%
%    Fig1i_PPC, Fig1j_V1   cells per response type, pooled over sessions
%                          (stacked bars and pies)
%    Fig1k_PPC, Fig1l_V1   per session: cells with a significant increase to
%                          V_G / V_NG / A_G / A_NG, and % of all cells
%    Sessions_ij           the 1i,j counts of every session, used or not
%
%  THE TWO ANALYSES DIFFER, as in the published panels
%                      1i, 1j                          1k, 1l
%    test              t-test if Shapiro-Wilk normal,  signed-rank
%                      otherwise signed-rank
%    baseline          0.5 s                           1 s
%    trace             as recorded (naive: EventSldF)  smoothed, 3 frames (naive:
%                                                      EventF)
%    task trials       correct trials (hit, CR)        hit+miss, CR+FA
%    PPC cells         inside the PPC area map         all imaged cells
%    grouping          one type per cell               a cell can count for
%                                                      several cues
%  The 1i,j classification is that of
%  Fig_2fghi_S2_ExcImgExpert_MultisensoryPair.m (expert) and of the matching
%  naive code.
%
%  RESPONSE TYPES (1i, 1j), significant increases only
%    VG, VNG, VBoth, AG, ANG, ABoth   cue(s) of one modality
%    Dual, Triple, All                2, 3 or 4 cues across both modalities
%    MultiOnly                        audiovisual cues only
%    Silent                           no increase to any cue
%
%  INPUT. Session .mat files of each dataset (see Datasets).
%    naive : EventSldF and EventF {plane}{1..8}
%    expert: F_Passive{plane}{1..8},
%    F_Task{plane}{4x4}; both with Position, ImgHz, nPSTH, and Mask for PPC.
%    Cues 1..8: V_G V_NG A_G A_NG M_G M_NG MM_A MM_V.
%  Datasets without files are skipped. Counts of a finished
%  dataset are kept in OutDir and reused; set Recompute = 1 to redo them.
%
%  Requires swtest (Shapiro-Wilk) and the Statistics Toolbox.
%% =====================================================================
clear variables; close all; clc;

%% --------------------------- USER SETTINGS ---------------------------
CodeDir   = fileparts(mfilename('fullpath'));
DataDir   = fullfile(CodeDir, 'Example Data');
OutDir    = fullfile(CodeDir, 'Result Fig1');
ExcelName = 'Fig_1ijkl_ResponseTypeCounts.xlsx';
Recompute = 0;

% Area, state, session files inside DataDir,
% sessions left out of 1i,j (regexp), sessions left out of 1k,l (regexp)
Datasets  = {'PPC','Naive',  '01 Naive/PPC/*.mat', 'A01|A02', '^IS'; ...
             'PPC','Expert', '02 Expert/PPC/*.mat', 'A01|A02', 'Medial'; ...
             'V1', 'Naive',  '01 Naive/V1/*.mat', '',        '^IS'; ...
             'V1', 'Expert', '02 Expert/V1/*.mat', '',        ''};
PThresh   = 0.05;
PPCRegion = 1;                      % label of PPC in Mask

%% ------------------------ COUNT CELLS PER SESSION --------------------
if ~exist(OutDir,'dir'), mkdir(OutDir); end
AllIJ = {}; AllKL = {};
for iSet = 1:size(Datasets,1)
    [Area, State, Folder] = Datasets{iSet,1:3};
    Saved = fullfile(OutDir, sprintf('Counts %s %s.mat', Area, State));
    if exist(Saved,'file') && ~Recompute
        load(Saved, 'IJ', 'KL');
        fprintf('%s %s: saved counts reused\n', Area, State);
    else
        Mat = dir(fullfile(DataDir, Folder));
        if isempty(Mat)
            fprintf('%s %s: no session files, skipped\n', Area, State);
            continue;
        end
        IJ = {}; KL = {};
        for iMat = 1:numel(Mat)
            fprintf('%s %s %d/%d: %s\n', Area, State, iMat, numel(Mat), Mat(iMat).name);
            [NewIJ, NewKL] = CountSession(fullfile(Mat(iMat).folder, Mat(iMat).name), ...
                                          Area, State, PThresh, PPCRegion);
            IJ = [IJ; NewIJ]; KL = [KL; NewKL]; %#ok<AGROW>
        end
        save(Saved, 'IJ', 'KL');
    end
    IJ(:,end+1) = num2cell(~Matches(IJ(:,3), Datasets{iSet,4})); %#ok<SAGROW>
    KL(:,end+1) = num2cell(~Matches(KL(:,3), Datasets{iSet,5})); %#ok<SAGROW>
    AllIJ = [AllIJ; IJ]; AllKL = [AllKL; KL]; %#ok<AGROW>
end
if isempty(AllIJ), error('No session files found under %s', DataDir); end

%% --------------------------- WRITE THE EXCEL -------------------------
TypeName = {'VG','VNG','VBoth','AG','ANG','ABoth','Dual','Triple','All','MultiOnly','Silent'};
TIJ = cell2table(AllIJ, 'VariableNames', [{'Area','State','Session','nCell'} TypeName {'UsedInFigure'}]);
TKL = cell2table(AllKL, 'VariableNames', {'Area','State','Session','nCell','VG','VNG','AG','ANG','Used'});
ExcelFile  = fullfile(OutDir, ExcelName);
if exist(ExcelFile,'file'), delete(ExcelFile); end
StateOrder = {'Naive-passive','Expert-passive','Expert-task'};

for Panel = {'PPC','V1'; 'Fig1i_PPC','Fig1j_V1'}
    Out = {'State','nSession','nCell','ResponseType','CellCount','Percent of all cells','Percent of uni+multi cells (pie)'};
    for iState = 1:3
        T = TIJ(strcmp(TIJ.Area,Panel{1}) & strcmp(TIJ.State,StateOrder{iState}) & TIJ.UsedInFigure, :);
        if isempty(T), continue; end
        N = sum(T{:,TypeName}, 1); NAll = sum(T.nCell); NResp = sum(N(1:9));
        for iType = 1:11
            Pie = []; if iType <= 9, Pie = 100*N(iType)/NResp; end
            Out(end+1,:) = {StateOrder{iState}, height(T), NAll, TypeName{iType}, N(iType), 100*N(iType)/NAll, Pie}; %#ok<SAGROW>
        end
        Group = {'V total (VG+VNG+VBoth)',1:3; 'A total (AG+ANG+ABoth)',4:6; ...
                 'Multi V+A total (Dual+Triple+All)',7:9; 'Uni+multisensory total',1:9};
        for iG = 1:4
            NG = sum(N(Group{iG,2}));
            Out(end+1,:) = {StateOrder{iState}, height(T), NAll, Group{iG,1}, NG, 100*NG/NAll, 100*NG/NResp}; %#ok<SAGROW>
        end
    end
    if size(Out,1) > 1, writecell(Out, ExcelFile, 'Sheet', Panel{2}); end
end

for Panel = {'PPC','V1'; 'Fig1k_PPC','Fig1l_V1'}
    Out = {'State','Session','nCell','VG','VNG','AG','ANG','VG %','VNG %','AG %','ANG %'};
    for iState = 1:3
        T = TKL(strcmp(TKL.Area,Panel{1}) & strcmp(TKL.State,StateOrder{iState}) & TKL.Used, :);
        if isempty(T), continue; end
        Count = T{:,5:8}; Pct = 100*Count./T.nCell;
        Out = [Out; T.State T.Session num2cell([T.nCell Count Pct])]; %#ok<AGROW>
        Out = [Out; {StateOrder{iState},'Mean',[],[],[],[],[]} num2cell(mean(Pct,1)); ...
                    {StateOrder{iState},'SEM', [],[],[],[],[]} num2cell(std(Pct,0,1)/sqrt(size(Pct,1)))]; %#ok<AGROW>
    end
    if size(Out,1) > 1, writecell(Out, ExcelFile, 'Sheet', Panel{2}); end
end
writetable(TIJ, ExcelFile, 'Sheet', 'Sessions_ij');
fprintf('Saved %s\n', ExcelFile);


%% ======================== LOCAL FUNCTIONS ============================
function Tf = Matches(Names, Pattern)
% True for session names that match the pattern; an empty pattern matches none
    if isempty(Pattern), Tf = false(size(Names)); return; end
    Tf = ~cellfun(@isempty, regexp(Names, Pattern, 'once'));
end


function [IJ, KL] = CountSession(File, Area, State, PThresh, PPCRegion)
% One row per state: {Area State Session nCell counts...}
    D = load(File);
    [~, Session] = fileparts(File);
    Session = regexprep(Session, ' \d{4}-\d\d-\d\d_\d\d-\d\d-\d\d$', '');
    if strcmp(State,'Naive')
        F = {D.EventSldF}; Name = {'Naive-passive'};  Hz = D.ImgHz(1);
        FBar = {D.EventF};                             % trace used for 1k,l
    else
        F = {D.F_Passive, D.F_Task}; Name = {'Expert-passive','Expert-task'};
        Hz = [D.ImgHz(2) D.ImgHz(1)];
        FBar = F;
    end
    Pos  = cat(1, D.Position{:});
    Keep = true(1, size(Pos,1));                       % 1i,j: area map for PPC
    if strcmp(Area,'PPC')
        Keep = D.Mask(sub2ind(size(D.Mask), Pos(:,1), Pos(:,2)))' == PPCRegion;
    end

    IJ = {}; KL = {};
    for iF = 1:numel(F)
        IsTask = strcmp(Name{iF}, 'Expert-task');
        % ---- 1i, 1j ----
        if IsTask   % hit / CR; mismatched cues pooled over choices
            Cond = {1,1; 1,3; 2,1; 2,3; 3,1; 3,3; 4,[1 2]; 4,[3 4]};
        else
            Cond = [num2cell((1:8)') num2cell(ones(8,1))];
        end
        H = zeros(size(Cond,1), sum(Keep));
        for iC = 1:size(Cond,1)
            X = Pool(F{iF}, Cond{iC,1}, Cond{iC,2});
            if isempty(X), continue; end
            Amp = Amplitude(X(:,Keep,:), D.nPSTH(1), Hz(iF), 0.5);
            if IsTask && size(Amp,1) < 3, continue; end
            H(iC,:) = TestCells(Amp, PThresh, strcmp(State,'Naive'), Name{iF});
        end
        G = H(1:4,:) == 1; nCue = sum(G,1);
        V = any(G(1:2,:),1); A = any(G(3:4,:),1); AnyInc = any(H == 1, 1);
        N = [sum(nCue==1 & G(1,:)), sum(nCue==1 & G(2,:)), sum(nCue==2 & ~A), ...
             sum(nCue==1 & G(3,:)), sum(nCue==1 & G(4,:)), sum(nCue==2 & ~V), ...
             sum(nCue==2 & V & A),  sum(nCue==3),          sum(nCue==4), ...
             sum(nCue==0 & AnyInc), sum(~AnyInc)];
        IJ(end+1,:) = [{Area, Name{iF}, Session, sum(Keep)} num2cell(N)]; %#ok<AGROW>

        % ---- 1k, 1l ----
        if IsTask, Cond = {1,[1 2]; 1,[3 4]; 2,[1 2]; 2,[3 4]};
        else,      Cond = {1,1; 2,1; 3,1; 4,1};
        end
        NInc = zeros(1,4);
        for iC = 1:4
            X   = smoothdata(Pool(FBar{iF}, Cond{iC,1}, Cond{iC,2}), 1, 'gaussian', 3);
            Amp = Amplitude(X, D.nPSTH(1), Hz(iF), 1);
            for iCell = 1:size(Amp,2)
                NInc(iC) = NInc(iC) + (signrank(Amp(:,iCell)) < PThresh && mean(Amp(:,iCell),'omitnan') > 0);
            end
        end
        KL(end+1,:) = [{Area, Name{iF}, Session, size(Pos,1)} num2cell(NInc)]; %#ok<AGROW>
    end
end


function X = Pool(F, Row, Cols)
% [time x cells x trials], planes joined as cells and outcomes as trials
    X = [];
    for iY = Cols
        Y = [];
        for iPlane = 1:numel(F), Y = cat(2, Y, F{iPlane}{Row,iY}); end
        X = cat(3, X, Y);
    end
end


function Amp = Amplitude(X, nPre, Hz, Pre)
% Trial amplitude [trials x cells]: mean of 0-1 s minus mean of the baseline
    Resp = mean(X(nPre+1 : nPre+round(Hz), :, :), 1, 'omitnan');
    Base = mean(X(nPre-round(Pre*Hz)+1 : nPre, :, :), 1, 'omitnan');
    Amp  = permute(Resp - Base, [3 2 1]);
end


function H = TestCells(Amp, PThresh, IsNaive, StateName)
% +1 / -1 / 0 per cell. t-test if normal, else signed-rank; the naive code
% also uses signed-rank below 7 trials. Direction: median, or mean for
% expert-passive, as in the original codes.
    H = zeros(1, size(Amp,2));
    for iCell = 1:size(Amp,2)
        A = Amp(:,iCell);
        if (~IsNaive || numel(A) >= 7) && swtest(A) == 0
            [~, P] = ttest(A);
        else
            P = signrank(A);
        end
        if P < PThresh
            if strcmp(StateName,'Expert-passive'), H(iCell) = sign(mean(A,'omitnan'));
            else,                                  H(iCell) = sign(median(A));
            end
        end
    end
end
