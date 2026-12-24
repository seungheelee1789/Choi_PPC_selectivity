%% =====================================================================
%  FIGURE S1b, S1c   -   where the cue-responsive cells sit
%  ---------------------------------------------------------------------
%  Divides the 512 x 512 px imaging field into a 4 x 4 grid and shows, per
%  square, the % of cells with a significant increase to V_G, V_NG, A_G or
%  A_NG, pooled over the naive sessions of one area.
%
%    Fig S1b PPC.svg , Fig S1c V1.svg    the maps
%    Fig S1bc Maps.xlsx                  the plotted percentages
%
%  Taken from the "spatial map" section of the naive imaging code
%  (Fig_2fghi_ExcImgNaive_MultisensoryPair.m). One difference: that code
%  keeps only cells inside the PPC area map; the published S1b shows the
%  whole imaging field, so all imaged cells are used here.
%
%  RESPONSE. Per trial: mean dF/F 0-1 s after onset minus the 0.5 s before.
%  Tested against 0 per cell: t-test if n >= 7 and Shapiro-Wilk normal,
%  otherwise signed-rank (p < 0.05); the sign is that of the median.
%
%  INPUT. Naive session files with EventSldF {plane}{stim} [time x cells x
%  trials] (stim 1-4 = V_G V_NG A_G A_NG), Position {plane} [cells x 2]
%  (row, column in px), ImgHz, nPSTH.
%
%  Requires swtest (Shapiro-Wilk) and the Statistics Toolbox.
%% =====================================================================
clear variables; close all; clc;

%% --------------------------- USER SETTINGS ---------------------------
CodeDir  = fileparts(mfilename('fullpath'));
DataDir  = fullfile(CodeDir, 'Example Data', '01 Naive');
OutDir   = fullfile(CodeDir, 'Result FigS1');
% Panel, area, session files, colour range (%)
Maps     = {'Fig S1b', 'PPC', 'PPC/*.mat', [0 20]; ...
            'Fig S1c', 'V1',  'V1/*.mat',  [0 30]};
CueLabel = {'V_{G}','V_{NG}','A_{G}','A_{NG}'};
GridSize = 128;                     % px
Pre      = 0.5;  Post = 1;          % baseline and response window (s)
PThresh  = 0.05; MinTrialsForSW = 7;

%% ------------------------------- MAPS --------------------------------
if ~exist(OutDir,'dir'), mkdir(OutDir); end
nGrid = 512/GridSize;
for iMap = 1:size(Maps,1)
    Mat = dir(fullfile(DataDir, Maps{iMap,3}));
    if isempty(Mat), fprintf('%s: no session files, skipped\n', Maps{iMap,1}); continue; end
    Position = []; Increase = [];
    for iMat = 1:numel(Mat)
        fprintf('%s %d/%d: %s\n', Maps{iMap,1}, iMat, numel(Mat), Mat(iMat).name);
        D  = load(fullfile(Mat(iMat).folder, Mat(iMat).name), 'EventSldF','Position','ImgHz','nPSTH');
        n0 = D.nPSTH(1); Hz = D.ImgHz(1);
        for iPlane = 1:numel(D.Position)
            Inc = false(size(D.Position{iPlane},1), 4);
            for iCue = 1:4
                F   = D.EventSldF{iPlane}{iCue};
                Amp = mean(F(n0+1:n0+round(Post*Hz),:,:), 1, 'omitnan') ...
                    - mean(F(n0-round(Pre*Hz)+1:n0,:,:), 1, 'omitnan');
                Amp = permute(Amp, [3 2 1]);                 % trials x cells
                for iCell = 1:size(Amp,2)
                    A = Amp(:,iCell);
                    if numel(A) >= MinTrialsForSW && swtest(A) == 0
                        [~, P] = ttest(A);
                    else
                        P = signrank(A);
                    end
                    Inc(iCell,iCue) = P < PThresh && median(A) > 0;
                end
            end
            Position = [Position; double(D.Position{iPlane})]; %#ok<AGROW>
            Increase = [Increase; Inc];                         %#ok<AGROW>
        end
    end

    Square = ceil(Position/GridSize);
    Total  = accumarray(Square, 1, [nGrid nGrid]);
    Fig = figure('Position',[50 50 420 400]);
    tiledlayout(2, 2, 'TileSpacing','compact', 'Padding','compact');
    for iCue = 1:4
        Percent = 100 * accumarray(Square, Increase(:,iCue), [nGrid nGrid]) ./ Total;
        nexttile; imagesc(Percent, Maps{iMap,4});
        colormap('jet'); colorbar; xticks([]); yticks([]); box off;
        title([CueLabel{iCue} ' responsive cell'], 'FontWeight','normal');
        set(gca, 'FontName','Arial', 'FontSize',6);
        writecell([{[Maps{iMap,1} ' ' Maps{iMap,2} ' ' erase(CueLabel{iCue},{'{','}'}) ', % of cells per square']}, cell(1,nGrid-1); ...
                   num2cell(Percent)], fullfile(OutDir,'Fig S1bc Maps.xlsx'), ...
                  'Sheet', [Maps{iMap,1} ' ' Maps{iMap,2}], 'Range', sprintf('A%d', 1+(iCue-1)*6));
    end
    fprintf('%s: %d cells, %d sessions\n', Maps{iMap,1}, size(Position,1), numel(Mat));
    saveas(Fig, fullfile(OutDir, [Maps{iMap,1} ' ' Maps{iMap,2} '.svg']));
end
