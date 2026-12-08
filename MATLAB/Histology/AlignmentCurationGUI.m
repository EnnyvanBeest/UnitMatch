function fig = AlignmentCurationGUI(matFile, allenCCFPath, histoRoot, linkedFiles)
% ALIGNMENTCURATIONGUI  Standalone interactive GUI to review and correct
% automated histology-to-ephys alignment stored in *_HistoEphysAlignment_Auto.mat.
%
% Usage:
%   AlignmentCurationGUI(matFile)
%   AlignmentCurationGUI(matFile, allenCCFPath)
%   AlignmentCurationGUI(matFile, allenCCFPath, histoRoot)
%   AlignmentCurationGUI(matFile, allenCCFPath, histoRoot, linkedFiles)
%
% Inputs:
%   matFile      - full path to *_HistoEphysAlignment_Auto.mat
%   allenCCFPath - (optional) folder containing:
%                    annotation_volume_10um_by_index.npy
%                    structure_tree_safe_2017.csv
%                  If omitted, searches the MATLAB path automatically.
%   histoRoot    - (optional) root folder for per-mouse brainreg output;
%                  default 'H:\Histology'. Expected structure:
%                  <histoRoot>/<Mouse>/brainreg_output/downsampled_standard.tiff
%   linkedFiles  - (optional, chronic probes) cell array of the alignment files of the other days of this
%                  probe (the copies the curation is propagated to); their passive (MPEP) sessions are
%                  offered next to those of this day. Acute recordings: leave empty.
%
% What the GUI shows:
%   - Probe depth bar (left): area-coloured patches, draggable white boundary lines; with
%     <SaveDir>\InsertionDepths.xlsx the brain surface expected from the noted insertion depth
%     (magenta, +-300 um band; dotted: the other probe's note), and a red title if the aligned
%     surface is > 500 um away from it
%   - Coronal + Sagittal brain slices: probe track overlaid, coloured by area
%     Uses per-mouse brainreg histology when available, falls back to Allen CCF atlas
%   - Functional features panel (right, only when AlignmentFeatures was saved)
%
% Interactions:
%   Drag boundary lines  - reassign areas at probe depth transitions
%   Shift slider         - rigid up/down offset to all depths (µm); extends by 500 µm when released at an end
%   Scale slider         - stretch/compress probe depth range around midpoint
%   Selected shank only  - shift/scale move only the selected shank
%   Extend track to tip  - continue the selected shank's track below its traced end along its
%                          direction, with the atlas regions, down to the tip (saved: TrackExtendedUm)
%   Reset button         - restore automated alignment
%   Accept & Save        - write updated Depth2Area + ManuallyCurated=true
%   Flag for Review      - write ManuallyCurated=false + FlaggedForReview=true
%
%   Unit responses      - when MPEPData.mat (passive stimuli) of this probe exists under
%                         <SaveDir>\<Mouse>\<Date>\<Session>\<Probe>, an extra panel on the depth axis shows the evoked
%                         response of every unit of the selected shank, coloured by the area it gets from the CURRENT
%                         boundaries (as ReplaceHistologyFile would assign it; it updates while you drag). Dropdowns above
%                         it: passive session, and the stimulus parameter the conditions are grouped by. Click a unit (in
%                         that panel, or at its depth in the probe bar) to open a second window with its PSTH per
%                         condition, trial raster and tuning: does the response change where the border is drawn?
%
% Saved variables (appended to matFile on Accept or Flag):
%   Depth2Area       - updated table
%   ManuallyCurated  - true (Accept) or false (Flag)
%   FlaggedForReview - false (Accept) or true (Flag)
%   CurationNotes    - string (from Flag dialog), else ''
%   CurationDate     - timestamp string
%
% ManuallyCurated missing or false in an existing file means the alignment
% has not yet been manually reviewed.

if nargin < 2, allenCCFPath = []; end
if nargin < 3 || isempty(histoRoot), histoRoot = 'H:\Histology'; end
if nargin < 4 || isempty(linkedFiles), linkedFiles = {}; end

%% ── Load alignment mat file ──────────────────────────────────────────────────
raw = load(matFile);
if ~isfield(raw,'Depth2Area') || isempty(raw.Depth2Area)
    error('AlignmentCurationGUI: %s does not contain Depth2Area.', matFile);
end
D2A_orig  = sortrows(raw.Depth2Area, {'Shank','Depth'});
D2A       = D2A_orig;

wasCurated       = isfield(raw,'ManuallyCurated') && raw.ManuallyCurated;
wasFlagged       = isfield(raw,'FlaggedForReview') && raw.FlaggedForReview;
AlignmentFeatures = {};
if isfield(raw,'AlignmentFeatures') && ~isempty(raw.AlignmentFeatures)
    AF = raw.AlignmentFeatures;
    % Normalise storage format to a cell vector {nShanks × 1} of numeric matrices.
    % The field may be saved as: a plain numeric matrix (single shank),
    % or a cell array {nShanks}.
    if isnumeric(AF)
        AlignmentFeatures = {AF};
    elseif iscell(AF)
        AlignmentFeatures = AF(:);   % ensure column cell
    end
end
% New format (alignatlasdata_constrained): features are structs with their own probe depths, and
% Depth2Area has the position of each track point (TrackPosUm): boundary moves then shift/stretch
% the histology instead of relabelling rows, and tip/surface/stretch can be shown.
newFeatures = ~isempty(AlignmentFeatures) && isstruct(AlignmentFeatures{1});
hasTrack    = ismember('TrackPosUm', D2A.Properties.VariableNames);
AlignFit    = [];
if isfield(raw,'AlignmentFit'), AlignFit = raw.AlignmentFit; end
DepthIsRaw = isfield(raw,'DepthIsRaw') && ~isempty(raw.DepthIsRaw) && logical(raw.DepthIsRaw(1)); % Depth2Area in the units' own site depth (else AdjustedDepth), as GetHistologyOutput
curJointOffset = NaN; % this day's offset of the joint chronic fit (JointChronicAlignment), to place units of other days
if isfield(raw,'JointFit') && isstruct(raw.JointFit) && isfield(raw.JointFit,'Offset'), curJointOffset = double(raw.JointFit.Offset); end
clear raw

% Infer mouse name from path structure:  .../SaveDir/<Mouse>/<Date>/<Probe>/
[matDir, ~, ~] = fileparts(matFile);
parts = strsplit(matDir, filesep);
mouseName = '';
if numel(parts) >= 3, mouseName = parts{end-2}; end
% Insertion depth noted during the experiment (SaveDir\InsertionDepths.xlsx: Mouse, Date, Probe0 and
% Probe1 depth in um; imprecise, a few 100 um): drawn as the expected brain surface on the probe
NotedDepth = NaN; NotedOther = NaN;
if numel(parts) >= 4
    [NotedDepth, NotedOther] = local_notedDepth(fullfile(strjoin(parts(1:end-3), filesep), 'InsertionDepths.xlsx'), ...
        mouseName, parts{end-1}, parts{end});
end
NotedTolUm = 500; % aligned surface further than this from the noted one: warn

%% ── Load Allen CCF annotation volume ─────────────────────────────────────────
av = []; avSz = [0 0 0]; atlasCmap = []; st = [];
if isempty(allenCCFPath)
    tmp = which('annotation_volume_10um_by_index.npy');
    if ~isempty(tmp), allenCCFPath = fileparts(tmp); end
end
if ~isempty(allenCCFPath)
    avF = fullfile(allenCCFPath, 'annotation_volume_10um_by_index.npy');
    stF = fullfile(allenCCFPath, 'structure_tree_safe_2017.csv');
    if exist(avF,'file')
        disp('AlignmentCurationGUI: loading Allen CCF...')
        av   = readNPY(avF);
        avSz = size(av);
        disp('Done.')
    end
    if exist(stF,'file')
        st = readtable(stF);
        nSt = height(st);
        atlasCmap = 0.12 * ones(nSt+1, 3);
        atlasCmap(1,:) = [0 0 0];
        for ri = 1:nSt
            h6 = local_getHex(st, ri);
            if numel(h6) >= 6
                atlasCmap(ri+1,:) = [hex2dec(h6(1:2)) hex2dec(h6(3:4)) hex2dec(h6(5:6))]/255;
            end
        end
    end
end
if isempty(atlasCmap) && ~isempty(av)
    atlasCmap = gray(double(max(av(:)))+1);
end

%% ── Load per-mouse histology volume ──────────────────────────────────────────
hVol = local_loadHistoVol(mouseName, histoRoot);
useHistology = ~isempty(hVol) && ~isempty(hVol.vol);
useAtlas     = ~isempty(av);

%% ── Passive (MPEP) recordings of this probe: single-unit responses next to the alignment ─────────────
saveRoot = ''; dateStr = ''; probeName = '';
if numel(parts) >= 4
    saveRoot = strjoin(parts(1:end-3), filesep); dateStr = parts{end-1}; probeName = parts{end};
end
mpepSessions = local_findMpepSessions(saveRoot, mouseName, dateStr, probeName);
% chronic probe: the passive sessions of the other days of the same probe (linkedFiles, from MainHistology), placed on this day's depth axis: with a joint fit, the units' depth minus the difference of the days' joint
% offsets (the shift MainHistology applies when it propagates the alignment); else as GetHistologyOutput (AdjustedDepth)
if ~isempty(saveRoot) && ~isempty(mouseName)
    for fi = 1:numel(linkedFiles)
        ofp = strsplit(fileparts(linkedFiles{fi}), filesep);
        if strcmp(ofp{end-1}, dateStr) && strcmp(ofp{end}, probeName), continue; end
        found = local_findMpepSessions(saveRoot, mouseName, ofp{end-1}, ofp{end});
        if isempty(found), continue; end
        sh = 0; note = ' (AdjustedDepth)';
        try
            ofile = linkedFiles{fi}; oj = struct();
            if ismember('JointFit', who('-file', ofile)), oj = load(ofile, 'JointFit'); end
            if isfield(oj, 'JointFit') && isstruct(oj.JointFit) && isfield(oj.JointFit, 'Offset') && isfinite(curJointOffset)
                sh = double(oj.JointFit.Offset) - curJointOffset; note = sprintf(' (drift %+.0f µm)', sh);
            end
        catch
        end
        for si = 1:numel(found)
            found(si).label = [ofp{end-1} ' ' found(si).label note]; found(si).shift = sh;
        end
        mpepSessions = [mpepSessions found]; %#ok<AGROW>
    end
end
hasUnits = ~isempty(mpepSessions);
uM = []; unitParam = ''; selUnit = NaN; unitVis = []; unitX = []; unitY = [];
respFig = []; respAx = struct(); respInfo = [];
if hasUnits
    disp('AlignmentCurationGUI: loading passive (MPEP) responses...')
    uM = local_loadMpep(mpepSessions(1).file); uM.shift = mpepSessions(1).shift;
    unitParam = uM.paramNames{1};
end

%% ── Mutable state ────────────────────────────────────────────────────────────
boundaries    = computeBoundaries(D2A);  % per-shank cell array of boundary structs
boundaries_orig = {};                    % boundary depths at the start of a drag
dragState     = struct('active',false,'shankIdx',0,'boundaryIdx',0,'origDepth',NaN);
lastShift     = 0;    % tracks cumulative slider shift so changes are incremental
lastScale     = 1.0;  % tracks cumulative slider scale
allShanks     = unique(D2A.Shank);
selectedShank = allShanks(1);   % shank whose track is shown in the brain slices
if hasUnits
    % start on the shank with most units of the passive recording (the first shank may have none)
    if ismember('ShankAbs', D2A.Properties.VariableNames), d2aSh0 = D2A.ShankAbs; else, d2aSh0 = D2A.Shank - 1; end
    nUnitsPerShank = arrayfun(@(s) sum(uM.shank == d2aSh0(find(D2A.Shank == s, 1))), allShanks);
    [~, bestSh] = max(nUnitsPerShank);
    selectedShank = allShanks(bestSh);
end
atlasAlpha    = 0.4;            % transparency of atlas colour overlay (0 = off)
brainZoom     = 0.25;            % 1 = full slice view; <1 = zoomed in around probe

%% ── Build figure ─────────────────────────────────────────────────────────────
% hasFeatures is true only if at least one shank has a non-empty numeric matrix
% Font sizes of the plot panels (pt)
fsTiny = 8;  % small labels (depth of a boundary above the view, boundary names next to the features)
fsSmall = 9; % area names, tip/surface/track end, feature names
fsAxes = 10; % axes of the probe and features panels
fsSlice = 11; % axes of the brain panels
hasFeatures = ~isempty(AlignmentFeatures) && ...
    any(cellfun(@(c) (isnumeric(c) && ~isempty(c)) || isstruct(c), AlignmentFeatures));
nRightCols  = 2 + hasFeatures + hasUnits;  % coronal + sagittal [+ features] [+ unit responses]
nCols       = 1 + nRightCols;

fig = uifigure('Name', ['Alignment Curation  —  ' matFile], ...
    'Position', [30 50 min(1800, 380*nCols) 860]);
fig.WindowButtonDownFcn   = @onMouseDown;
fig.WindowButtonMotionFcn = @onMouseMove;
fig.WindowButtonUpFcn     = @onMouseUp;
fig.Pointer               = 'arrow';
fig.DeleteFcn             = @(~,~) closeResponseWindow();

colWidths = ['0.65x', repmat({'1x'}, 1, nRightCols)];
outerG = uigridlayout(fig, [2, nCols], ...
    'RowHeight',   {'7x','1x'}, ...
    'ColumnWidth', colWidths, ...
    'Padding', [4 4 4 4], 'ColumnSpacing', 5, 'RowSpacing', 4);

% The plot panels share one container with fixed margins (layoutAxes), so their plot areas have
% identical top and bottom: the depth axes of probe, brain (along the probe) and features line up
% whatever the tick labels below them
axPanel = uipanel(outerG, 'BorderType','none', 'AutoResizeChildren','off');
axPanel.Layout.Row = 1; axPanel.Layout.Column = [1 nCols];

% ── Probe depth bar ──────────────────────────────────────────────────────────
axProbe = uiaxes(axPanel);
hold(axProbe,'on');
set(axProbe, 'YDir','normal', 'XTick',[], 'Box','off', 'FontSize',fsAxes);
title(axProbe, 'Probe  —  drag boundary lines here');
ylabel(axProbe, 'Depth on probe (µm)');

% ── Brain slice axes ─────────────────────────────────────────────────────────
axCoronal = uiaxes(axPanel);
hold(axCoronal,'on'); axis(axCoronal,'image');
set(axCoronal, 'YDir','reverse', 'XTickLabel',{}, 'YTickLabel',{});
title(axCoronal,'Coronal'); xlabel(axCoronal,'ML'); ylabel(axCoronal,'DV');

axSagittal = uiaxes(axPanel);
hold(axSagittal,'on'); axis(axSagittal,'image');
set(axSagittal, 'YDir','reverse', 'XTickLabel',{}, 'YTickLabel',{});
title(axSagittal,'Sagittal'); xlabel(axSagittal,'AP'); ylabel(axSagittal,'DV');

% ── Features axis (optional) ─────────────────────────────────────────────────
axFeat = [];
if hasFeatures
    axFeat = uiaxes(axPanel);
    hold(axFeat,'on');
    set(axFeat, 'YDir','normal', 'FontSize',fsAxes);
    title(axFeat,'Functional features');
    xlabel(axFeat,'Feature'); ylabel(axFeat,'Depth (µm)');
end
% ── Unit responses axis (optional): evoked response per unit at its depth, and the two selectors ────
axUnits = []; ddUnitSess = []; ddUnitParam = [];
if hasUnits
    axUnits = uiaxes(axPanel);
    hold(axUnits,'on');
    set(axUnits, 'YDir','normal', 'FontSize',fsAxes);
    ddUnitSess = uidropdown(axPanel, 'Items',{mpepSessions.label}, 'ItemsData',1:numel(mpepSessions), 'Value',1, ...
        'ValueChangedFcn',@onUnitSessChanged, 'FontSize',9, 'Tooltip','Passive session shown');
    ddUnitParam = uidropdown(axPanel, 'Items',uM.paramNames, 'Value',unitParam, ...
        'ValueChangedFcn',@onUnitParamChanged, 'FontSize',9, 'Tooltip','Conditions grouped by this stimulus parameter');
end
plotAxes = [{axProbe, axCoronal, axSagittal} repmat({axFeat}, 1, hasFeatures) repmat({axUnits}, 1, hasUnits)];
colWeights = [0.65 ones(1, nRightCols)];
axPanel.SizeChangedFcn = @(~,~) layoutAxes();
layoutAxes();

%% ── Control panel ────────────────────────────────────────────────────────────
% Layout: 2 rows × 11 cols
%   Cols 1-8  (both rows): Shift | Scale | Shank | Atlas-overlay sliders+labels
%   Cols 9-10 (both rows): View zoom slider
%   Cols 11-13 (row 1):    Reset | Flag | Accept buttons
%   Cols 11-13 (row 2):    status label
ctrlG = uigridlayout(outerG, [2, 13], ...
    'ColumnWidth', {'0.9x','3x','0.9x','3x','0.7x','1.2x','0.7x','2.5x','0.7x','2.5x','1.4x','1.6x','1.6x'}, ...
    'RowHeight',   {'1x','1x'}, ...
    'Padding', [2 2 2 2], 'ColumnSpacing', 5, 'RowSpacing', 2);
ctrlG.Layout.Row = 2; ctrlG.Layout.Column = [1 nCols];

% Shift
lblShift = uilabel(ctrlG, 'Text','Shift (µm):', 'HorizontalAlignment','right', 'FontWeight','bold');
lblShift.Layout.Row = [1 2]; lblShift.Layout.Column = 1;
slShift = uislider(ctrlG, 'Limits',[-500 500], 'Value',0, ...
    'MajorTicks',[-500 -250 0 250 500], 'ValueChangedFcn',@onShiftChanged);
slShift.Layout.Row = [1 2]; slShift.Layout.Column = 2;

% Scale
lblScale = uilabel(ctrlG, 'Text','Scale:', 'HorizontalAlignment','right', 'FontWeight','bold');
lblScale.Layout.Row = [1 2]; lblScale.Layout.Column = 3;
slScale = uislider(ctrlG, 'Limits',[0.5 2.0], 'Value',1.0, ...
    'MajorTicks',[0.5 1.0 1.5 2.0], 'ValueChangedFcn',@onScaleChanged);
slScale.Layout.Row = [1 2]; slScale.Layout.Column = 4;

% Shank selector (only interactive when >1 shank)
lblShank = uilabel(ctrlG, 'Text','Shank:', 'HorizontalAlignment','right', 'FontWeight','bold');
lblShank.Layout.Row = [1 2]; lblShank.Layout.Column = 5;
shankItems = arrayfun(@(s) sprintf('S%d',s), allShanks, 'UniformOutput',false);
ddShank = uidropdown(ctrlG, 'Items',shankItems, 'Value',sprintf('S%d',selectedShank), ...
    'ValueChangedFcn',@onShankChanged, 'Enable', matlab.lang.OnOffSwitchState(numel(allShanks)>1));
ddShank.Layout.Row = 1; ddShank.Layout.Column = 6;
% Shift/scale only the selected shank (e.g. a shank whose histology track is off)
cbShankOnly = uicheckbox(ctrlG, 'Text','Selected shank only', 'Value',false, ...
    'ValueChangedFcn',@(~,~) resetSliders(), 'Enable', matlab.lang.OnOffSwitchState(numel(allShanks)>1), ...
    'Tooltip','Shift and scale move only the selected shank');
cbShankOnly.Layout.Row = 2; cbShankOnly.Layout.Column = [5 6];

% Atlas overlay alpha slider (only shown when both histology and atlas are available)
lblAtlas = uilabel(ctrlG, 'Text','Atlas:', 'HorizontalAlignment','right', 'FontWeight','bold');
lblAtlas.Layout.Row = 1; lblAtlas.Layout.Column = 7;
canOverlay = useHistology && useAtlas;
slAtlas = uislider(ctrlG, 'Limits',[0 0.8], 'Value', 0.4 * canOverlay, ...
    'MajorTicks',[0 0.4 0.8], 'ValueChangedFcn',@onAtlasAlphaChanged, ...
    'Enable', matlab.lang.OnOffSwitchState(canOverlay));
slAtlas.Layout.Row = 1; slAtlas.Layout.Column = 8;
% Extend the selected shank's track below its traced end (e.g. the track faded in the histology),
% along its direction with the atlas regions, down to the probe tip as aligned now
btnExtend = uibutton(ctrlG, 'Text','Extend track to tip (atlas)', 'ButtonPushedFcn',@onExtendTrack, ...
    'Enable', matlab.lang.OnOffSwitchState(hasTrack && useAtlas && ~isempty(st)), ...
    'Tooltip','Add atlas regions below the traced track end of the selected shank, along the track, down to the tip');
btnExtend.Layout.Row = 2; btnExtend.Layout.Column = [7 8];
extendedUm = zeros(1, numel(allShanks)); % track added per shank (um), saved as TrackExtendedUm

% Brain view zoom
lblZoom = uilabel(ctrlG, 'Text','View:', 'HorizontalAlignment','right', 'FontWeight','bold');
lblZoom.Layout.Row = 1; lblZoom.Layout.Column = 9;
slZoom = uislider(ctrlG, 'Limits',[0.05 1.0], 'Value',0.25, ...
    'MajorTicks',[0.05 0.25 0.5 0.75 1.0], 'ValueChangedFcn',@onZoomChanged);
slZoom.Layout.Row = 1; slZoom.Layout.Column = 10;
% Brain panels on the probe depth axis: the histology resampled along the track, so the y axis
% equals the probe column and the features panel
cbAlong = uicheckbox(ctrlG, 'Text','Brain on probe depth axis', 'Value',true, ...
    'ValueChangedFcn',@(~,~) drawSlices(), ...
    'Tooltip','Show the brain resampled along the track: y = depth on the probe (follows shift/scale/drag)');
cbAlong.Layout.Row = 2; cbAlong.Layout.Column = [9 10];

% Buttons (row 1)
btnReset = uibutton(ctrlG, 'Text','Reset', ...
    'BackgroundColor',[0.45 0.45 0.45], 'FontColor','w', 'ButtonPushedFcn',@onReset);
btnReset.Layout.Row = 1; btnReset.Layout.Column = 11;
btnFlag = uibutton(ctrlG, 'Text','Flag for Review', ...
    'BackgroundColor',[0.80 0.55 0.0], 'FontColor','w', 'ButtonPushedFcn',@onFlag);
btnFlag.Layout.Row = 1; btnFlag.Layout.Column = 12;
btnAccept = uibutton(ctrlG, 'Text','Accept & Save', ...
    'BackgroundColor',[0.10 0.60 0.10], 'FontColor','w', 'ButtonPushedFcn',@onAccept);
btnAccept.Layout.Row = 1; btnAccept.Layout.Column = 13;

% Status label (row 2, under buttons)
if wasCurated
    initStatus = sprintf('Previously curated  (%s)', ...
        getfield_safe(load(matFile),'CurationDate','unknown date'));
elseif wasFlagged
    initStatus = 'Previously flagged for review.';
else
    initStatus = 'Automated alignment — not yet reviewed.';
end
lblStatus = uilabel(ctrlG, 'Text',initStatus, 'WordWrap','on', ...
    'HorizontalAlignment','left', 'FontSize',8, 'FontColor',[0.35 0.35 0.35]);
lblStatus.Layout.Row = 2; lblStatus.Layout.Column = [12 13];

% Start from: the automatic alignment, its global fit (no local warp) or an alternative global fit
if wasCurated || wasFlagged, startItems = {'Saved curation'}; else, startItems = {'Automatic alignment'}; end
if hasTrack && ismember('BaselineDepth', D2A.Properties.VariableNames)
    startItems{end+1} = 'Global fit (no warp)';
end
if hasTrack && ~isempty(AlignFit) && isfield(AlignFit,'Alternatives')
    for ai_ = 1:numel(AlignFit.Alternatives)
        startItems{end+1} = sprintf('Alternative %d: scale %.2f, offset %.0f (r %.2f)', ai_, ...
            AlignFit.Alternatives(ai_).Scale, AlignFit.Alternatives(ai_).Offset, AlignFit.Alternatives(ai_).Corr); %#ok<AGROW>
        if isfield(AlignFit.Alternatives,'Components') && isfield(AlignFit,'ComponentNames')
            % parts of the score: activity first, then each landmark (e.g. 'act 0.31, ripple -, RF 0.12')
            cn = regexprep(AlignFit.ComponentNames, {'^activity$','^LFP ripple events$','^RF \(sig\. receptive field\)$','^mpep: '}, {'act','ripple','RF',''});
            cv = AlignFit.Alternatives(ai_).Components;
            parts = arrayfun(@(j) sprintf('%s %s', cn{j}, local_num(cv(j))), 1:numel(cv), 'Uni', 0);
            startItems{end} = [startItems{end} ' | ' strjoin(parts, ', ')];
        end
    end
end
ddStart = uidropdown(ctrlG, 'Items',startItems, 'Value',startItems{1}, 'ValueChangedFcn',@onStartChanged, ...
    'Tooltip','Start from another fit (resets manual changes)', 'Enable', matlab.lang.OnOffSwitchState(numel(startItems)>1));
ddStart.Layout.Row = 2; ddStart.Layout.Column = 11;

%% ── Initial draw ─────────────────────────────────────────────────────────────
drawAll();
fig.UserData = struct('selectUnit', @selectUnit); % lets a script select a unit (tests)

%% ════════════════════════════════════════════════════════════════════════════
%  NESTED FUNCTIONS
%% ════════════════════════════════════════════════════════════════════════════

    % ── Plot areas: same top and bottom for all panels ────────────────────────
    function layoutAxes()
        pp = getpixelposition(axPanel);
        W = pp(3); H = pp(4);
        mLeft = 60; mRight = 12; mBottom = 120; mTop = 28 + 30*hasUnits; % room for tick labels, (rotated) x labels, titles (and the unit selectors)
        colW = W * colWeights / sum(colWeights);
        x0 = [0 cumsum(colW(1:end-1))];
        for ai = 1:numel(plotAxes)
            mR = mRight;
            if hasFeatures && ai == 4, mR = 90; end % boundary names right of the features
            plotAxes{ai}.PositionConstraint = 'innerposition';
            plotAxes{ai}.InnerPosition = [x0(ai) + mLeft, mBottom, max(colW(ai) - mLeft - mR, 20), max(H - mBottom - mTop, 20)];
        end
        if hasUnits
            ipU = axUnits.InnerPosition;
            ddUnitSess.Position  = [ipU(1), H - 26, max(ipU(3)*0.55 - 2, 40), 22];
            ddUnitParam.Position = [ipU(1) + ipU(3)*0.55 + 2, H - 26, max(ipU(3)*0.45 - 2, 40), 22];
        end
    end

    % ── Draw all panels ───────────────────────────────────────────────────────
    function drawAll()
        drawProbeBar();
        drawSlices();
        if hasFeatures, drawFeatures(); end
        if hasUnits, drawUnits(); updateResponse(); end
    end

    % ── Probe depth bar ───────────────────────────────────────────────────────
    function drawProbeBar()
        cla(axProbe);
        hold(axProbe,'on');

        shanks = unique(D2A.Shank);
        nS  = numel(shanks);
        surfOff = 0; % largest distance between the aligned and the noted surface (um)
        gap = 0.05;
        sw  = (1 - gap*(nS+1)) / nS;

        for si = 1:nS
            shk  = shanks(si);
            mask = D2A.Shank == shk;
            idx  = find(mask);
            [~, ord] = sort(D2A.Depth(idx));
            idx = idx(ord);
            depths_s = D2A.Depth(idx);
            hex_s    = D2A.Color(idx);

            x0   = gap + (si-1)*(sw+gap);
            x1   = x0 + sw;
            xMid = (x0+x1)/2;

            % Area-coloured filled regions between boundaries.
            % Build segment list: each segment spans from one depth boundary
            % to the next, filled with the colour of the points in that range.
            bnd_si = boundaries{si};
            segEdges = [-Inf; bnd_si.depths(:); Inf];   % N+1 edges for N segments
            for seg = 1:numel(segEdges)-1
                lo = segEdges(seg);
                hi = segEdges(seg+1);
                % Points belonging to this segment
                inSeg = depths_s >= lo & depths_s < hi;
                if ~any(inSeg), continue; end
                % Use the colour of the first (shallowest) point in the segment
                c = hex2rgbSafe(hex_s{find(inSeg,1)});
                % Actual depth extent: clamp to the real probe range
                yLo = max(lo, depths_s(1));
                yHi = min(hi, depths_s(end));
                if isinf(yLo), yLo = depths_s(1); end
                if isinf(yHi), yHi = depths_s(end); end
                patch(axProbe, [x0 x1 x1 x0], [yLo yLo yHi yHi], c, ...
                    'EdgeColor','none', 'HitTest','off', 'PickableParts','none');
                % Area acronym label centred within this segment, to the right of the bar.
                % Pick a text colour that contrasts with the background.
                if mean(c) < 0.5
                    txtCol = [1 1 1];   % light text on dark background
                else
                    txtCol = [0 0 0];   % dark text on light background
                end
                segLabel = getParentAreaLocal(D2A.Area{idx(find(inSeg,1))});
                % Stretch of this area relative to the shank's overall scale (track points are evenly
                % spaced): squeezed/stretched areas in red
                if hasTrack && sum(inSeg) >= 3
                    rel = segmentStretch(idx(inSeg), idx);
                    segLabel = sprintf('%s x%.2f', segLabel, rel);
                    if rel < 0.67 || rel > 1.5, txtCol = [1 0.1 0.1]; end
                end
                text(axProbe, xMid, (yLo + yHi)/2, segLabel, ...
                    'FontSize', fsSmall, 'FontWeight', 'bold', 'Color', txtCol, ...
                    'VerticalAlignment', 'middle', 'HorizontalAlignment', 'center', ...
                    'Clipping', 'on', 'HitTest', 'off');
            end

            % Geometry markers (new format): probe tip (fixed), track end and brain surface as aligned now.
            % The track end should coincide with the tip; the surface should lie above the probe sites
            % that were in the brain.
            if hasTrack && newFeatures && si <= numel(AlignmentFeatures) && isstruct(AlignmentFeatures{si})
                AFs = AlignmentFeatures{si};
                if isfield(AFs,'TipDepth')
                    plot(axProbe, [x0 x1], [AFs.TipDepth AFs.TipDepth], '--', 'Color',[0 0.6 0], 'LineWidth',2, 'HitTest','off');
                    text(axProbe, x1, AFs.TipDepth, ' tip', 'Color',[0 0.5 0], 'FontSize',fsSmall, 'HitTest','off', 'Clipping','off');
                end
                trackEnd = trackPosToDepth(idx, 0);
                plot(axProbe, xMid, trackEnd, 'v', 'Color',[0.8 0 0], 'MarkerFaceColor',[0.8 0 0], 'MarkerSize',7, 'HitTest','off');
                text(axProbe, x0, trackEnd, 'track end ', 'Color',[0.8 0 0], 'FontSize',fsSmall, 'HorizontalAlignment','right', 'HitTest','off', 'Clipping','off');
                if isfield(AFs,'SurfaceTrackPos')
                    surf = trackPosToDepth(idx, AFs.SurfaceTrackPos);
                    if isfield(AFs,'SiteRange'), topShown = AFs.SiteRange(2) + 250; else, topShown = max(depths_s) + 60; end
                    if surf <= topShown
                        plot(axProbe, [x0 x1], [surf surf], '-', 'Color',[0.2 0.2 1], 'LineWidth',2, 'HitTest','off');
                        text(axProbe, x1, surf, ' surface', 'Color',[0.2 0.2 1], 'FontSize',fsSmall, 'HitTest','off', 'Clipping','off');
                    else
                        text(axProbe, xMid, topShown - 20 - 15*mod(si,2), sprintf('surf. %.0f\\uparrow', surf), ...
                            'Color',[0.2 0.2 1], 'FontSize',fsTiny, 'HorizontalAlignment','center', 'HitTest','off', 'Clipping','off');
                    end
                    if ~isnan(NotedDepth) && isfield(AFs,'TipDepth')
                        surfOff = max(surfOff, abs(surf - (AFs.TipDepth + NotedDepth)));
                    end
                end
                % Noted insertion depth: expected surface (tip + noted depth), with its imprecision
                if ~isnan(NotedDepth) && isfield(AFs,'TipDepth')
                    drawNotedSurface(x0, x1, xMid, si, AFs.TipDepth + NotedDepth, 'noted surface', [0.85 0 0.85], '--');
                end
                if ~isnan(NotedOther) && NotedOther ~= NotedDepth && isfield(AFs,'TipDepth')
                    drawNotedSurface(x0, x1, xMid, si, AFs.TipDepth + NotedOther, 'other probe''s note', [0.55 0.3 0.55], ':');
                end
            end

            % Shank label above column
            text(axProbe, xMid, max(depths_s)+30, sprintf('S%d',shk), ...
                'HorizontalAlignment','center', 'FontSize',fsSmall, 'FontWeight','bold', ...
                'HitTest','off');

            % Boundary lines with labels
            bnd = boundaries{si};
            for bi = 1:numel(bnd.depths)
                % Dark outline (drawn first, slightly thicker) for contrast
                plot(axProbe, [x0 x1], [bnd.depths(bi) bnd.depths(bi)], ...
                    '-', 'Color',[0 0 0], 'LineWidth', 5, 'HitTest','off', 'PickableParts','none');
                % White draggable line on top
                plot(axProbe, [x0 x1], [bnd.depths(bi) bnd.depths(bi)], ...
                    'w-', 'LineWidth', 2.5, 'HitTest','off', 'PickableParts','none');
                % Handle circle: dark ring + white fill
                plot(axProbe, xMid, bnd.depths(bi), 'ko', ...
                    'MarkerSize',11, 'MarkerFaceColor','k', 'HitTest','off', 'PickableParts','none');
                plot(axProbe, xMid, bnd.depths(bi), 'wo', ...
                    'MarkerSize',7, 'MarkerFaceColor','w', 'HitTest','off', 'PickableParts','none');
            end
        end

        yLo_ = min(D2A.Depth) - 30; yHi_ = max(D2A.Depth) + 60;
        if newFeatures && isfield(AlignmentFeatures{1},'SiteRange')
            % The table holds the whole track: show the recorded range with some margin (and the tip)
            yLo_ = min(AlignmentFeatures{1}.SiteRange(1), AlignmentFeatures{1}.TipDepth) - 60;
            yHi_ = AlignmentFeatures{1}.SiteRange(2) + 250;
        elseif newFeatures && isfield(AlignmentFeatures{1},'TipDepth')
            yLo_ = min(yLo_, AlignmentFeatures{1}.TipDepth - 60); % keep the tip in view
        end
        set(axProbe, 'XLim',[0 1], 'YLim', [yLo_, yHi_]);

        % Highlight the shank whose track is shown in the brain slices
        % (drawn last so the yellow box is always on top)
        selIdx = find(allShanks == selectedShank, 1);
        if ~isempty(selIdx)
            x0sel = gap + (selIdx-1)*(sw+gap);
            x1sel = x0sel + sw;
            yl    = axProbe.YLim;
            plot(axProbe, [x0sel x1sel x1sel x0sel x0sel], ...
                [yl(1) yl(1) yl(2) yl(2) yl(1)], ...
                'Color',[1 1 0], 'LineWidth',2.5, 'HitTest','off', 'PickableParts','none');
        end

        ttl = sprintf('Probe  shift=%.0fµm  scale=%.2fx  —  drag boundaries here', slShift.Value, slScale.Value);
        if surfOff > NotedTolUm
            title(axProbe, {ttl, sprintf('Surface %.0f µm from the noted insertion depth (%.0f µm)', surfOff, NotedDepth)}, 'Color',[0.8 0 0]);
        elseif ~isnan(NotedDepth)
            title(axProbe, {ttl, sprintf('Noted insertion depth %.0f µm', NotedDepth)}, 'Color',[0 0 0]);
        else
            title(axProbe, ttl, 'Color',[0 0 0]);
        end
    end

    % Expected brain surface from a noted insertion depth: a line with a band of +-300 um (the notes
    % can be off by a few 100 um); above the shown range only an arrow with its depth
    function drawNotedSurface(x0, x1, xMid, si, d, lbl, col, ls)
        yl = axProbe.YLim;
        if newFeatures && isfield(AlignmentFeatures{1},'SiteRange'), yTop = AlignmentFeatures{1}.SiteRange(2) + 250; else, yTop = yl(2); end
        if d <= yTop
            patch(axProbe, [x0 x1 x1 x0], [d-300 d-300 min(d+300,yTop) min(d+300,yTop)], col, ...
                'FaceAlpha',0.12, 'EdgeColor','none', 'HitTest','off', 'PickableParts','none');
            plot(axProbe, [x0 x1], [d d], ls, 'Color',col, 'LineWidth',2, 'HitTest','off', 'PickableParts','none');
            text(axProbe, x0, d, [lbl ' '], 'Color',col, 'FontSize',fsSmall, 'HorizontalAlignment','right', 'HitTest','off', 'Clipping','off');
        else
            text(axProbe, xMid, yTop - 50 - 15*mod(si,2), sprintf('%s %.0f\\uparrow', lbl, d), ...
                'Color',col, 'FontSize',fsTiny, 'HorizontalAlignment','center', 'HitTest','off', 'Clipping','off');
        end
    end

    % ── Brain slices ──────────────────────────────────────────────────────────
    function drawSlices()
        if cbAlong.Value, drawAlongProbe(); return; end
        % limits from the along-probe view would otherwise persist
        set([axCoronal axSagittal], 'XLimMode','auto', 'YLimMode','auto', 'FontSize',fsSlice);
        % Use the selected shank's coordinates to centre the slices.
        shankMask = D2A.Shank == selectedShank;
        coords    = D2A.Coordinates(shankMask, :);
        valid     = ~any(isnan(coords), 2);
        if ~any(valid)   % fallback: all shanks
            coords = D2A.Coordinates;
            valid  = ~any(isnan(coords), 2);
        end
        if ~any(valid), return; end
        medCoord = median(coords(valid,:), 1);   % [AP DV ML] in µm

        % Track overlay shows only the selected shank: the whole track thin, the stretch with
        % recording sites (under the current alignment) thick, so shifting/scaling moves the probe
        selSi = find(allShanks == selectedShank, 1);
        shankDepths_vm = D2A.Depth(shankMask);
        siteRange = [min(shankDepths_vm) max(shankDepths_vm)];
        if newFeatures && selSi <= numel(AlignmentFeatures) && isfield(AlignmentFeatures{selSi},'SiteRange')
            siteRange = AlignmentFeatures{selSi}.SiteRange;
        end
        recMask = shankMask & D2A.Depth >= siteRange(1) & D2A.Depth <= siteRange(2);
        tc    = buildTrackVox(D2A(shankMask,:), useHistology, hVol, avSz);
        tcRec = [];
        if any(recMask), tcRec = buildTrackVox(D2A(recMask,:), useHistology, hVol, avSz); end

        % Boundary brain-space positions (interpolated along probe track), within the recorded range
        bnd_s = boundaries{selSi};
        bndIn = bnd_s.depths(bnd_s.depths >= siteRange(1) - 50 & bnd_s.depths <= siteRange(2) + 50);
        bm    = buildBoundaryVox(D2A(shankMask,:), bndIn, useHistology, hVol, avSz);
        % Lowest and highest recording site as extent markers on the brain plots
        bm_extent = buildBoundaryVox(D2A(shankMask,:), siteRange(:), useHistology, hVol, avSz);

        % ── Coronal slice (y=DV, x=ML) ───────────────────────────────────────
        cla(axCoronal);
        if useHistology
            vs   = hVol.voxSize_um;
            ap_h = max(1, min(size(hVol.vol,3), round(medCoord(1)/vs)));
            sl   = local_makeSlice(hVol, 'coronal', ap_h);
            imagesc(axCoronal, sl);
            if ~hVol.hasRGB, colormap(axCoronal, gray(256)); clim(axCoronal,[0 1]); end
            title(axCoronal, sprintf('Coronal  AP=%.0fµm  (S%d)', ap_h*vs, selectedShank));
            % Atlas colour overlay
            if atlasAlpha > 0 && useAtlas
                drawAtlasOverlay(axCoronal, 'coronal', ap_h, vs);
            end
        elseif useAtlas
            ap_a = max(1, min(avSz(1), round(medCoord(1)/10)));
            sl   = fliplr(squeeze(double(av(ap_a,:,:))));
            imagesc(axCoronal, sl);
            colormap(axCoronal, atlasCmap); clim(axCoronal,[0 size(atlasCmap,1)-1]);
            title(axCoronal, sprintf('Coronal  AP=%.0fµm  (S%d)', medCoord(1), selectedShank));
        end
        hold(axCoronal,'on');
        if ~isempty(tc)
            scatter(axCoronal, tc.ml, tc.dv, 6, tc.colors, 'filled', ...
                'MarkerFaceAlpha',0.5, 'HitTest','off');
        end
        if ~isempty(tcRec)
            scatter(axCoronal, tcRec.ml, tcRec.dv, 28, tcRec.colors, 'filled', ...
                'MarkerFaceAlpha',0.9, 'MarkerEdgeColor','k', 'HitTest','off');
        end
        if ~isempty(bm)
            xl_c = axCoronal.XLim;
            for bmi_ = 1:numel(bm.dv)
                plot(axCoronal, xl_c, [bm.dv(bmi_) bm.dv(bmi_)], 'w--', ...
                    'LineWidth',1.5, 'HitTest','off', 'PickableParts','none');
            end
            scatter(axCoronal, bm.ml, bm.dv, 200, 'k', 'd', 'filled', ...
                'HitTest','off', 'PickableParts','none');
            scatter(axCoronal, bm.ml, bm.dv, 100, [1 1 0], 'd', 'filled', ...
                'HitTest','off', 'PickableParts','none');
        end
        % Probe entry and tip: dotted lines spanning the full slice width
        if ~isempty(bm_extent)
            xl_ext = axCoronal.XLim;
            for ei = 1:numel(bm_extent.dv)
                plot(axCoronal, xl_ext, [bm_extent.dv(ei) bm_extent.dv(ei)], 'w:', ...
                    'LineWidth', 1.5, 'HitTest','off', 'PickableParts','none');
            end
        end
        axis(axCoronal,'image');
        set(axCoronal,'YDir','reverse','XTickLabel',{},'YTickLabel',{});
        xlabel(axCoronal,'ML (L→R)'); ylabel(axCoronal,'DV');
        % Apply zoom around probe centre (ML × DV)
        if brainZoom < 1 && ~isempty(tc)
            applySliceZoom(axCoronal, median(double(tc.ml)), median(double(tc.dv)));
        end

        % ── Sagittal slice (y=DV, x=AP) ──────────────────────────────────────
        cla(axSagittal);
        if useHistology
            ml_r = max(1, min(size(hVol.vol,2), round(medCoord(3)/vs)));
            sl   = local_makeSlice(hVol, 'sagittal', ml_r);
            imagesc(axSagittal, sl);
            if ~hVol.hasRGB, colormap(axSagittal, gray(256)); clim(axSagittal,[0 1]); end
            title(axSagittal, sprintf('Sagittal  ML=%.0fµm  (S%d)', ml_r*vs, selectedShank));
            % Atlas colour overlay
            if atlasAlpha > 0 && useAtlas
                drawAtlasOverlay(axSagittal, 'sagittal', ml_r, vs);
            end
        elseif useAtlas
            ml_a = max(1, min(avSz(3), round(medCoord(3)/10)));
            sl   = squeeze(double(av(:,:,ml_a)))';
            imagesc(axSagittal, sl);
            colormap(axSagittal, atlasCmap); clim(axSagittal,[0 size(atlasCmap,1)-1]);
            title(axSagittal, sprintf('Sagittal  ML=%.0fµm  (S%d)', medCoord(3), selectedShank));
        end
        hold(axSagittal,'on');
        if ~isempty(tc)
            scatter(axSagittal, tc.ap, tc.dv, 6, tc.colors, 'filled', ...
                'MarkerFaceAlpha',0.5, 'HitTest','off');
        end
        if ~isempty(tcRec)
            scatter(axSagittal, tcRec.ap, tcRec.dv, 28, tcRec.colors, 'filled', ...
                'MarkerFaceAlpha',0.9, 'MarkerEdgeColor','k', 'HitTest','off');
        end
        if ~isempty(bm)
            xl_s = axSagittal.XLim;
            for bmi_ = 1:numel(bm.dv)
                plot(axSagittal, xl_s, [bm.dv(bmi_) bm.dv(bmi_)], 'w--', ...
                    'LineWidth',1.5, 'HitTest','off', 'PickableParts','none');
            end
            scatter(axSagittal, bm.ap, bm.dv, 200, 'k', 'd', 'filled', ...
                'HitTest','off', 'PickableParts','none');
            scatter(axSagittal, bm.ap, bm.dv, 100, [1 1 0], 'd', 'filled', ...
                'HitTest','off', 'PickableParts','none');
        end
        % Probe entry and tip: dotted lines spanning the full slice width
        if ~isempty(bm_extent)
            xl_ext = axSagittal.XLim;
            for ei = 1:numel(bm_extent.dv)
                plot(axSagittal, xl_ext, [bm_extent.dv(ei) bm_extent.dv(ei)], 'w:', ...
                    'LineWidth', 1.5, 'HitTest','off', 'PickableParts','none');
            end
        end
        axis(axSagittal,'image');
        set(axSagittal,'YDir','reverse','XTickLabel',{},'YTickLabel',{});
        xlabel(axSagittal,'AP'); ylabel(axSagittal,'DV');
        % Apply zoom around probe centre (AP × DV)
        if brainZoom < 1 && ~isempty(tc)
            applySliceZoom(axSagittal, median(double(tc.ap)), median(double(tc.dv)));
        end
    end

    % ── Brain along the probe: y = depth on the probe ─────────────────────────
    % Each row is sampled at the track point that the current alignment puts at that probe depth
    % (beyond the track ends: continued along the track direction), x = distance from the track
    % in the coronal (ML) or sagittal (AP) direction. Area boundaries, recorded range and the
    % anatomy line up with the probe column and the features panel.
    function drawAlongProbe()
        shankMask = D2A.Shank == selectedShank;
        Dsh = D2A(shankMask,:);
        [dK, cK] = trackCurve(Dsh);
        if numel(dK) < 2, return; end
        yl = axProbe.YLim;
        dG = (yl(1):10:yl(2))';
        C = zeros(numel(dG),3);
        for k = 1:3
            c = interp1(dK, cK(:,k), dG, 'linear');
            pf = polyfit(dK, cK(:,k), 1); % track direction (atlas um per probe um)
            lo = dG < dK(1); hi = dG > dK(end);
            c(lo) = cK(1,k) + pf(1)*(dG(lo) - dK(1));
            c(hi) = cK(end,k) + pf(1)*(dG(hi) - dK(end));
            C(:,k) = c;
        end
        halfW = 4000*brainZoom;
        if useHistology, stepX = hVol.voxSize_um; else, stepX = 10; end
        xG = -halfW:stepX:halfW;

        selSi = find(allShanks == selectedShank, 1);
        siteRange = [min(Dsh.Depth) max(Dsh.Depth)];
        if newFeatures && selSi <= numel(AlignmentFeatures) && isfield(AlignmentFeatures{selSi},'SiteRange')
            siteRange = AlignmentFeatures{selSi}.SiteRange;
        end
        bnd_s = boundaries{selSi};
        bndIn = bnd_s.depths(bnd_s.depths >= siteRange(1) - 50 & bnd_s.depths <= siteRange(2) + 50);
        v = ~any(isnan(Dsh.Coordinates), 2);
        tc = buildTrackVox(Dsh, useHistology, hVol, avSz);
        dTrack = Dsh.Depth(v);
        rec = dTrack >= siteRange(1) & dTrack <= siteRange(2);

        axs = {axCoronal, axSagittal};
        names = {'Coronal', 'Sagittal'};
        xlab = {'ML from track (µm, L→R)', 'AP from track (µm)'};
        for p = 1:2
            ax = axs{p};
            cla(ax); hold(ax,'on');
            AP = repmat(C(:,1), 1, numel(xG)); DV = repmat(C(:,2), 1, numel(xG)); ML = repmat(C(:,3), 1, numel(xG));
            if p == 1, ML = ML - xG; else, AP = AP + xG; end % same orientation as the slices
            if useHistology
                raw_ = local_sampleVol(hVol.volR, hVol.voxSize_um, DV, ML, AP);
                bg = local_norm(raw_); bg(isnan(raw_)) = 0; % outside the volume: black
                imagesc(ax, xG, dG, bg);
                colormap(ax, gray(256)); clim(ax, [0 1]);
                alphaA = atlasAlpha;
            else
                alphaA = 1;
            end
            if useAtlas && alphaA > 0
                ids = local_sampleVol(av, 10, AP, DV, ML); ids(isnan(ids)) = 0;
                hi_ = image(ax, 'XData',xG([1 end]), 'YData',dG([1 end]), 'CData',ind2rgb(ids + 1, atlasCmap));
                hi_.AlphaData = alphaA * double(ids > 0);
                hi_.HitTest = 'off'; hi_.PickableParts = 'none';
            end
            % track: whole track thin, recorded stretch thick (colours as the probe column)
            if ~isempty(tc)
                scatter(ax, zeros(sum(~rec),1), dTrack(~rec), 6, tc.colors(~rec,:), 'filled', ...
                    'MarkerFaceAlpha',0.5, 'HitTest','off');
                scatter(ax, zeros(sum(rec),1), dTrack(rec), 28, tc.colors(rec,:), 'filled', ...
                    'MarkerFaceAlpha',0.9, 'MarkerEdgeColor','k', 'HitTest','off');
            end
            for b = bndIn(:)'
                plot(ax, xG([1 end]), [b b], 'w--', 'LineWidth',1.5, 'HitTest','off', 'PickableParts','none');
            end
            for b = siteRange(:)'
                plot(ax, xG([1 end]), [b b], 'w:', 'LineWidth',1.5, 'HitTest','off', 'PickableParts','none');
            end
            axis(ax, 'normal');
            set(ax, 'YDir','normal', 'YLim',yl, 'XLim',xG([1 end]), ...
                'XTickLabelMode','auto', 'YTickLabelMode','auto', 'FontSize',fsAxes);
            title(ax, sprintf('%s, along the probe  (S%d)', names{p}, selectedShank));
            xlabel(ax, xlab{p}); ylabel(ax, 'Depth on probe (µm)');
        end
    end

    % Track coordinates as a function of (current) probe depth: sorted, unique depths
    function [depths, coords] = trackCurve(D2A_shank)
        coords = D2A_shank.Coordinates;
        depths = D2A_shank.Depth;
        valid  = ~any(isnan(coords), 2);
        [depths, sOrd] = sort(depths(valid));
        coords = coords(valid,:); coords = coords(sOrd,:);
        [depths, ~, uIdx] = unique(depths, 'stable');
        coords = cell2mat(arrayfun(@(u) mean(coords(uIdx == u,:), 1), (1:numel(depths))', 'Uni', 0));
    end

    % ── Brain slice zoom helper ───────────────────────────────────────────────
    % Narrows the X-axis view to brainZoom fraction of its full width,
    % centred on cx (probe position in image x-coordinates).
    % Y-axis (DV) is always left at the full slice extent.
    function applySliceZoom(ax, cx, ~)
        xl = ax.XLim;
        hw = brainZoom * diff(xl) / 2;
        newXL = [cx - hw, cx + hw];
        % Clamp so we never pan outside the image
        if newXL(1) < xl(1), newXL = newXL - (newXL(1) - xl(1)); end
        if newXL(2) > xl(2), newXL = newXL - (newXL(2) - xl(2)); end
        xlim(ax, newXL);
    end

    % ── Atlas colour overlay on a histology background ────────────────────────
    % hVox is the histology voxel index (integer) along the slice-selecting axis.
    % vs   is hVol.voxSize_um (25 µm for brainreg).
    % The histology and atlas are both in CCF space, so physical extent matches;
    % we just need to map atlas pixel coordinates into histology pixel coordinates.
    function drawAtlasOverlay(ax, plane, hVox, vs)
        scale = 10 / vs;   % atlas pixels per histology pixel (e.g. 10/25 = 0.4)
        switch plane
            case 'coronal'
                ap_a    = max(1, min(avSz(1), round(hVox / scale)));
                rawSl   = fliplr(squeeze(double(av(ap_a,:,:))));  % [DV × ML]
                % map atlas [1..avSz(3)] pixels to histology x-range
                xd = [0.5,  avSz(3)*scale + 0.5];
                yd = [0.5,  avSz(2)*scale + 0.5];
            case 'sagittal'
                ml_a    = max(1, min(avSz(3), round(hVox / scale)));
                rawSl   = squeeze(double(av(:,:,ml_a)))';          % [DV × AP]
                xd = [0.5,  avSz(1)*scale + 0.5];
                yd = [0.5,  avSz(2)*scale + 0.5];
        end
        % Convert annotation indices to RGB (index 0 = outside brain → row 1 = black)
        atlasRGB = ind2rgb(rawSl + 1, atlasCmap);
        % Per-pixel alpha: outside brain fully transparent, inside at atlasAlpha
        alphaMap = atlasAlpha * double(rawSl > 0);
        hi = image(ax, 'XData',xd, 'YData',yd, 'CData',atlasRGB);
        hi.AlphaData    = alphaMap;
        hi.HitTest      = 'off';
        hi.PickableParts = 'none';
    end

    % ── Functional features ───────────────────────────────────────────────────
    function drawFeatures()
        cla(axFeat);

        % AlignmentFeatures is a cell {nShanks} of [nChan × nFeatures] matrices.
        % Pick the cell that corresponds to the currently selected shank.
        selSi = find(allShanks == selectedShank, 1);
        if isempty(selSi) || selSi > numel(AlignmentFeatures)
            selSi = 1;
        end
        F = AlignmentFeatures{selSi};

        if isstruct(F)
            % New format: features at their own probe depths. They do not move with the histology,
            % so a mismatch between ephys and histology stays visible while aligning.
            V = double(F.Values);
            cMin = min(V,[],1,'omitnan'); cRng = max(V,[],1,'omitnan') - cMin; cRng(cRng < eps) = 1;
            % Fractions of units (tuning landmarks: RF, locked, responsive) on a fixed 0-1 scale, so a
            % low fraction stays dark; the other features per column from their min to max
            isFrac = startsWith(F.Names(:)', 'tuning: ');
            cMin(isFrac) = 0; cRng(isFrac) = 1;
            V = (V - cMin) ./ cRng;
            imagesc(axFeat, 1:size(V,2), F.Depth, V);
            set(axFeat, 'YDir','normal');
            colormap(axFeat, hot);
            xl_f = [0.5, size(V,2) + 0.5];
            short = regexprep(F.Names, {'^LFP: ','log10 ','good units per bin','mean amplitude','neighbour correlation','ripple events per min',' \d.*Hz$', ...
                '^tuning: ','^mpep: ','RF \(sig\. receptive field\)','locked to grating TF','locked to sound modulation',' responsive$'}, ...
                {'','','units','amplitude','nb corr','ripple ev','','','','RF','TF locked','AM locked',' resp'});
            xTk = 1:size(V,2); xLb = short;
            hold(axFeat, 'on');
            % CSD images (ripple-triggered, visually evoked) next to the features: depth x time,
            % sinks blue, sources red (in noise SDs), dotted line at the event/stimulus onset
            if isfield(F,'CSD')
                for ci = 1:numel(F.CSD)
                    c = F.CSD(ci);
                    x1 = size(V,2) + 0.8 + (ci-1)*3.3; x2 = x1 + 3;
                    image(axFeat, 'XData',[x1 x2], 'YData',c.Depth([1 end]), 'CData',local_csdRGB(c.CSD), 'HitTest','off', 'PickableParts','none');
                    x0 = x1 + (0 - c.t(1))/(c.t(end) - c.t(1))*(x2 - x1);
                    plot(axFeat, [x0 x0], c.Depth([1 end]), 'k:', 'LineWidth',1, 'HitTest','off');
                    xTk(end+1) = (x1 + x2)/2; xLb{end+1} = c.Name; %#ok<AGROW>
                    xl_f(2) = x2 + 0.5;
                end
            end
            set(axFeat, 'YLim', axProbe.YLim, 'XLim', xl_f, 'XTick', xTk, 'XTickLabel', xLb, 'XTickLabelRotation', 60, 'FontSize', fsSmall);
            bnd_f = boundaries{selSi};
            for bi = 1:numel(bnd_f.depths)
                bd = bnd_f.depths(bi);
                plot(axFeat, xl_f, [bd bd], '-', 'Color','k', 'LineWidth',4, 'HitTest','off', 'PickableParts','none');
                plot(axFeat, xl_f, [bd bd], 'c-', 'LineWidth',1.5, 'HitTest','off', 'PickableParts','none');
                text(axFeat, xl_f(2), bd, sprintf('  %s | %s', bnd_f.parentBelow{bi}, bnd_f.parentAbove{bi}), ...
                    'FontSize',fsTiny, 'Color','k', 'VerticalAlignment','middle', 'HitTest','off', 'Clipping','off');
            end
            if isfield(F,'TipDepth')
                plot(axFeat, xl_f, [F.TipDepth F.TipDepth], '--', 'Color',[0 0.6 0], 'LineWidth',2, 'HitTest','off');
            end
            ylabel(axFeat,'Depth on probe (µm)');
            title(axFeat, sprintf('Ephys features at their recorded depths  (S%d)', selectedShank));
            return
        end

        % Old format: features were stored per histology row, so they are drawn at the
        % histology's (aligned) depths and move with it - not suited to judge the alignment
        lblStatus.Text = 'Old alignment file: features move with the histology (not at their recorded depths).';

        % Validate: must be a non-empty numeric matrix
        if ~isnumeric(F) || isempty(F)
            text(axFeat, 0.5, 0.5, 'No features for this shank', ...
                'Units','normalized', 'HorizontalAlignment','center');
            title(axFeat, sprintf('Features  (S%d)', selectedShank));
            return;
        end
        F = double(F);

        % Depths for this shank, sorted ascending
        shankMask        = D2A.Shank == selectedShank;
        depths_s         = D2A.Depth(shankMask);
        [sortedD, sOrd]  = sort(depths_s, 'ascend');

        % Align feature rows to depth bins: trim or pad to match
        nDepths  = numel(sortedD);
        nFeatRows = size(F, 1);
        if nFeatRows >= nDepths
            % More (or equal) feature rows than depth bins → take first nDepths rows
            F = F(1:nDepths, :);
        else
            % Fewer feature rows than depth bins → pad with NaN at the bottom
            F = [F; NaN(nDepths - nFeatRows, size(F,2))];
        end
        % Reorder rows to match ascending depth order
        F = F(sOrd, :);

        % Per-column min-max normalisation (ignore NaNs)
        colMin = min(F, [], 1, 'omitnan');
        colMax = max(F, [], 1, 'omitnan');
        colRng = colMax - colMin;
        colRng(colRng < eps) = 1;   % avoid divide-by-zero for flat features
        F = (F - colMin) ./ colRng;

        imagesc(axFeat, 1:size(F,2), sortedD, F);
        set(axFeat, 'YDir','normal');
        colormap(axFeat, hot);

        % Match Y-axis exactly to the probe bar and fix X-axis
        xl_f = [0.5, size(F,2) + 0.5];
        set(axFeat, 'YLim', axProbe.YLim, 'XLim', xl_f, 'XTick', 1:size(F,2));

        % Overlay parent-area boundary lines with area-pair labels
        hold(axFeat, 'on');
        bnd_f = boundaries{selSi};
        for bi = 1:numel(bnd_f.depths)
            bd = bnd_f.depths(bi);
            plot(axFeat, xl_f, [bd bd], '-', 'Color','k', 'LineWidth',5, ...
                'HitTest','off', 'PickableParts','none');
            plot(axFeat, xl_f, [bd bd], 'w-', 'LineWidth',2, ...
                'HitTest','off', 'PickableParts','none');
            text(axFeat, xl_f(2), bd, ...
                sprintf('  %s | %s', bnd_f.parentBelow{bi}, bnd_f.parentAbove{bi}), ...
                'FontSize',fsTiny, 'Color','w', 'FontWeight','bold', ...
                'VerticalAlignment','middle', 'HitTest','off', 'Clipping','off');
        end

        xlabel(axFeat,'Feature index');
        ylabel(axFeat,'Depth (µm)');
        title(axFeat, sprintf('Features  (S%d)', selectedShank));
    end

    %% ── Single-unit responses to the passive (MPEP) stimuli ──────────────────

    % Shank number of each Depth2Area row, as clusinfo.Shank (as GetHistologyOutput)
    function s = d2aShankNumber()
        if ismember('ShankAbs', D2A.Properties.VariableNames), s = D2A.ShankAbs; else, s = D2A.Shank - 1; end
    end

    % Depth of the units on the Depth2Area depth axis (as GetHistologyOutput)
    function d = unitDepth()
        if DepthIsRaw || all(isnan(uM.adjDepth))
            d = uM.depth - uM.shift;     % shift: drift of another day of a chronic probe relative to this one (0 on this day)
        else
            d = uM.adjDepth; d(isnan(d)) = uM.depth(isnan(d));
        end
    end

    % The area each unit gets from the current alignment: the nearest non-grey point of Depth2Area on its own
    % shank (+1000 um per shank away), exactly as GetHistologyOutput assigns it, so what is shown is what
    % ReplaceHistologyFile will write
    function [areas, cols, dist] = unitAreas()
        rgb = cell2mat(cellfun(@hex2rgbSafe, D2A.Color(:), 'UniformOutput', false));
        grey = std(rgb, 0, 2) < 0.05;
        allD = abs(unitDepth() - D2A.Depth(:)') + abs(uM.shank - d2aShankNumber()') * 1000;
        allD(:, grey) = Inf;
        [dist, ix] = min(allD, [], 2);
        areas = lower(D2A.Area(ix));
        cols = rgb(ix, :);
        % units far above the brain (> 300 um higher than the shallowest brain point of their shank): root, as
        % GetHistologyOutput
        sd = nan(uM.nUnits, 1); d2s = d2aShankNumber(); ud = unitDepth();
        for sh = unique(uM.shank(:))'
            rows = d2s(:) == sh & ~grey;
            if ~any(rows), rows = ~grey; end
            sd(uM.shank == sh) = max(D2A.Depth(rows));
        end
        above = ud(:) > sd + 300;
        areas(above) = {'root'};
        cols(above, :) = 1;
    end

    % Trials -> group index for the chosen stimulus parameter, and the group labels
    function [g, labels] = unitGroups()
        row = find(strcmp(uM.paramNames, unitParam), 1);
        [vals, firstTr, g] = unique(uM.paramVals(row, :)');
        if row == 1
            labels = strtrim(cellstr(uM.condNames(firstTr)));
        else
            labels = arrayfun(@(v) num2str(v, '%g'), vals, 'UniformOutput', false);
        end
    end

    function drawUnits()
        delete(allchild(axUnits)); hold(axUnits,'on');
        [g, ~] = unitGroups();
        Gm = nan(uM.nUnits, max(g));
        for k = 1:max(g), Gm(:, k) = mean(uM.delta(:, g == k), 2, 'omitnan'); end
        [~, ix] = max(abs(Gm), [], 2);
        ev = Gm(sub2ind(size(Gm), (1:uM.nUnits)', ix)); % evoked response of the condition group with the largest change (Hz, signed)
        [~, uCol] = unitAreas();
        uD = unitDepth();
        si = find(allShanks == selectedShank, 1);
        shNum = d2aShankNumber(); shNum = shNum(find(D2A.Shank == selectedShank, 1));
        vis = find(uM.shank == shNum & isfinite(ev) & isfinite(uD));
        unitVis = vis; unitX = ev; unitY = uD;
        axUnits.YLim = axProbe.YLim;
        xr = [min([0; ev(vis)]) max([0; ev(vis)])];
        if diff(xr) < 1, xr = xr + [-0.5 0.5]; end
        xr = xr + 0.06 * diff(xr) * [-1 1];
        axUnits.XLim = xr;
        plot(axUnits, [0 0], axUnits.YLim, ':', 'Color',[0.5 0.5 0.5], 'HitTest','off', 'PickableParts','none');
        % boundaries of the selected shank (they move while you drag)
        bnd_u = boundaries{si};
        for bi = 1:numel(bnd_u.depths)
            plot(axUnits, xr, [bnd_u.depths(bi) bnd_u.depths(bi)], '-', 'Color','k', 'LineWidth',4, 'HitTest','off', 'PickableParts','none');
            plot(axUnits, xr, [bnd_u.depths(bi) bnd_u.depths(bi)], 'c-', 'LineWidth',1.5, 'HitTest','off', 'PickableParts','none');
        end
        if ~isempty(vis)
            scatter(axUnits, ev(vis), uD(vis), 26, uCol(vis,:), 'filled', 'MarkerEdgeColor',[0.25 0.25 0.25], ...
                'LineWidth',0.5, 'HitTest','off', 'PickableParts','none');
        end
        if ~isnan(selUnit) && any(vis == selUnit)
            plot(axUnits, ev(selUnit), uD(selUnit), 'o', 'MarkerSize',12, 'MarkerEdgeColor','r', 'LineWidth',1.8, ...
                'HitTest','off', 'PickableParts','none');
        end
        xlabel(axUnits, 'Evoked response (Hz)'); ylabel(axUnits, 'Depth on probe (µm)');
        title(axUnits, sprintf('Unit responses  (S%d, %d units)  —  click a unit', selectedShank, numel(vis)));
    end

    % Click in the unit panel: select the nearest unit (distances relative to the axes ranges)
    function handled = tryPickUnit()
        handled = false;
        if ~hasUnits, return; end
        [cx, cy, inside] = figPtToAx(axUnits);
        if ~inside, return; end
        handled = true;
        if isempty(unitVis), return; end
        xl = axUnits.XLim; yl = axUnits.YLim;
        dd = ((unitX(unitVis) - cx) / diff(xl)).^2 + ((unitY(unitVis) - cy) / diff(yl)).^2;
        [m, k] = min(dd);
        if sqrt(m) < 0.08, selectUnit(unitVis(k)); end
    end

    % Click in the probe bar (away from a boundary): the unit of the selected shank nearest in depth
    function pickUnitAtDepth(cy)
        if ~hasUnits || isempty(unitVis), return; end
        [m, k] = min(abs(unitY(unitVis) - cy));
        if m < diff(axProbe.YLim) * 0.03, selectUnit(unitVis(k)); end
    end

    function selectUnit(k)
        selUnit = k;
        ensureResponseWindow();
        drawUnits();
        updateResponse();
    end

    function ensureResponseWindow()
        if ~isempty(respFig) && isvalid(respFig), return; end
        fp = fig.Position;
        respFig = uifigure('Name','Unit responses (passive stimuli)', 'Position',[min(fp(1) + fp(3) - 700, 1000) 60 700 780]);
        gl = uigridlayout(respFig, [3 2], 'RowHeight',{44,'1x','1x'}, 'ColumnWidth',{'1x','1x'}, 'Padding',[6 6 6 6]);
        respInfo = uilabel(gl, 'Text','', 'FontSize',12, 'FontWeight','bold', 'WordWrap','on');
        respInfo.Layout.Row = 1; respInfo.Layout.Column = [1 2];
        respAx.psth = uiaxes(gl);   respAx.psth.Layout.Row = 2;   respAx.psth.Layout.Column = [1 2];
        respAx.trials = uiaxes(gl); respAx.trials.Layout.Row = 3; respAx.trials.Layout.Column = 1;
        respAx.tune = uiaxes(gl);   respAx.tune.Layout.Row = 3;   respAx.tune.Layout.Column = 2;
    end

    function closeResponseWindow()
        if ~isempty(respFig) && isvalid(respFig), delete(respFig); end
    end

    function updateResponse()
        if isnan(selUnit) || isempty(respFig) || ~isvalid(respFig), return; end
        k = selUnit;
        [g, labels] = unitGroups();
        G = max(g);
        [uArea, ~, uDist] = unitAreas();
        tt = uM.t;
        X = double(reshape(uM.sps(k, :, :), size(uM.sps, 2), size(uM.sps, 3)));   % trials x time
        Xs = movmean(X, max(1, round(0.05 / uM.dt)), 2, 'omitnan');                % 50 ms smoothing
        cols = parula(max(G, 2) + 1); cols = cols(1:G, :);
        if G == 1, cols = [0 0 0]; end
        respInfo.Text = sprintf('Unit %d   |   shank %d   |   depth %.0f µm   |   area now: %s (%.0f µm from the aligned point)   |   evoked %.1f Hz', ...
            uM.uid(k), uM.shank(k), unitDepth_k(k), uArea{k}, uDist(k), unitX(k));

        ax = respAx.psth; delete(allchild(ax)); hold(ax,'on'); % cla would keep the HandleVisibility-off patches and lines
        for gi = 1:G
            Xg = Xs(g == gi, :);
            mu = mean(Xg, 1, 'omitnan'); se = std(Xg, 0, 1, 'omitnan') / sqrt(size(Xg, 1));
            fill(ax, [tt fliplr(tt)], [mu - se fliplr(mu + se)], cols(gi,:), 'FaceAlpha',0.2, 'EdgeColor','none', 'HandleVisibility','off');
            plot(ax, tt, mu, 'Color',cols(gi,:), 'LineWidth',1.3, 'DisplayName',labels{gi});
        end
        xline(ax, 0, 'k:', 'HandleVisibility','off'); xline(ax, max(uM.dur), 'k:', 'HandleVisibility','off');
        xlabel(ax, 'Time from stimulus onset (s)'); ylabel(ax, 'Rate (spikes/s)'); xlim(ax, [tt(1) tt(end)]);
        title(ax, sprintf('PSTH per %s (mean ± SEM over trials, 50 ms smoothing)', unitParam), 'FontSize',10);
        if G <= 12, legend(ax, 'show', 'Location','northeastoutside', 'FontSize',8, 'Interpreter','none'); else, legend(ax, 'off'); end

        ax = respAx.trials; delete(allchild(ax)); hold(ax,'on');
        [gs, ord] = sort(g);
        imagesc(ax, tt, 1:numel(ord), Xs(ord, :));
        colormap(ax, flipud(gray)); ax.YDir = 'normal'; axis(ax, 'tight');
        edges = find(diff(gs) > 0) + 0.5;
        for e = edges(:)', yline(ax, e, 'r-', 'HandleVisibility','off'); end
        xline(ax, 0, 'r:', 'HandleVisibility','off');
        centres = arrayfun(@(gi) mean(find(gs == gi)), 1:G);
        if G <= 12, set(ax, 'YTick',centres, 'YTickLabel',cellfun(@(s) s(1:min(end,16)), labels, 'UniformOutput',false), 'TickLabelInterpreter','none'); end
        xlabel(ax, 'Time (s)'); title(ax, 'Trials, sorted by condition', 'FontSize',10);

        ax = respAx.tune; delete(allchild(ax)); hold(ax,'on');
        sm = uM.stim(k, :)';
        mu = arrayfun(@(gi) mean(sm(g == gi), 'omitnan'), 1:G);
        se = arrayfun(@(gi) std(sm(g == gi), 'omitnan') / sqrt(sum(g == gi)), 1:G);
        errorbar(ax, 1:G, mu, se, 'ko-', 'LineWidth',1.2, 'MarkerFaceColor','k');
        yline(ax, mean(uM.base(k, :), 'omitnan'), 'b--', 'baseline');
        set(ax, 'XTick',1:G, 'XTickLabel',labels, 'XTickLabelRotation',45, 'TickLabelInterpreter','none');
        xlim(ax, [0.5 G + 0.5]); ylabel(ax, 'Rate in stimulus window (spikes/s)');
        title(ax, 'Tuning', 'FontSize',10);
    end

    function d = unitDepth_k(k)
        ud = unitDepth(); d = ud(k);
    end

    function onUnitSessChanged(~,~)
        pd = uiprogressdlg(fig, 'Title','Loading passive data', 'Message','Reading MPEPData.mat...', 'Indeterminate','on');
        cleanup_ = onCleanup(@() close(pd));
        uM = local_loadMpep(mpepSessions(ddUnitSess.Value).file); uM.shift = mpepSessions(ddUnitSess.Value).shift;
        unitParam = uM.paramNames{1};
        ddUnitParam.Items = uM.paramNames; ddUnitParam.Value = unitParam;
        selUnit = NaN;
        drawUnits();
        updateResponse();
    end

    function onUnitParamChanged(~,~)
        unitParam = ddUnitParam.Value;
        drawUnits();
        updateResponse();
    end

    % Figure pixel position -> data coordinates of any axes (cf. figPtToAxProbe)
    function [cx, cy, inside] = figPtToAx(ax)
        pp = getpixelposition(axPanel, true);
        ip = ax.InnerPosition;
        figPx = fig.CurrentPoint;
        px = figPx(1) - (pp(1) + ip(1));
        py = figPx(2) - (pp(2) + ip(2));
        cx = ax.XLim(1) + px / ip(3) * diff(ax.XLim);
        cy = ax.YLim(1) + py / ip(4) * diff(ax.YLim);
        inside = (px >= 0) && (px <= ip(3)) && (py >= 0) && (py <= ip(4));
    end

    %% ── Mouse drag callbacks ─────────────────────────────────────────────────

    % Convert figure pixel coordinates to axProbe data coordinates.
    % In uifigures, axProbe.CurrentPoint is not reliably updated inside
    % WindowButton* callbacks, so we transform fig.CurrentPoint manually.
    function [cx, cy, inside] = figPtToAxProbe()
        pp    = getpixelposition(axPanel, true); % panel [left bottom w h] in fig pixels
        ip    = axProbe.InnerPosition;           % plot area within the panel (pixels, set by layoutAxes)
        figPx = fig.CurrentPoint;                % [x y] in figure pixels (from bottom-left)
        innerLeft   = pp(1) + ip(1);
        innerBottom = pp(2) + ip(2);
        innerW      = ip(3);
        innerH      = ip(4);
        px = figPx(1) - innerLeft;
        py = figPx(2) - innerBottom;
        xl = axProbe.XLim;
        yl = axProbe.YLim;
        cx = xl(1) + px / innerW * diff(xl);
        cy = yl(1) + py / innerH * diff(yl);
        inside = (px >= 0) && (px <= innerW) && (py >= 0) && (py <= innerH);
    end

    function onMouseDown(~,~)
        if hasUnits && tryPickUnit(), return; end % click in the unit-response panel
        [cx, cy, inside] = figPtToAxProbe();
        if ~inside, return; end

        yl = axProbe.YLim;
        nS  = numel(allShanks);
        gap = 0.05;
        sw  = (1 - gap*(nS+1)) / nS;
        snapTol = diff(yl) * 0.03;   % 3% of depth range

        % Only allow dragging boundaries of the currently selected shank
        si = find(allShanks == selectedShank, 1);
        if isempty(si), return; end
        x0 = gap + (si-1)*(sw+gap);
        x1 = x0 + sw;
        if cx < x0 || cx > x1, return; end
        bnd = boundaries{si};
        if isempty(bnd.depths), return; end
        [minDist, bi] = min(abs(bnd.depths - cy));
        if minDist < snapTol
            dragState.active      = true;
            dragState.shankIdx    = si;
            dragState.boundaryIdx = bi;
            dragState.origDepth   = bnd.depths(bi);
            boundaries_orig       = cellfun(@(b) b.depths, boundaries, 'UniformOutput', false);
            fig.Pointer           = 'crosshair';
        elseif hasUnits
            pickUnitAtDepth(cy); % not on a boundary: pick the unit at this depth
        end
    end

    function onMouseMove(~,~)
        [cx, cy, inside] = figPtToAxProbe();

        % Update cursor: show hand when hovering near a boundary of the selected shank
        if ~dragState.active
            nS      = numel(allShanks);
            gap     = 0.05;
            sw      = (1 - gap*(nS+1)) / nS;
            yl      = axProbe.YLim;
            snapTol = diff(yl) * 0.03;
            nearBnd = false;
            if inside
                si = find(allShanks == selectedShank, 1);
                if ~isempty(si)
                    x0 = gap + (si-1)*(sw+gap);
                    x1 = x0 + sw;
                    if cx >= x0 && cx <= x1
                        bnd = boundaries{si};
                        if ~isempty(bnd.depths) && min(abs(bnd.depths - cy)) < snapTol
                            nearBnd = true;
                        end
                    end
                end
            end
            fig.Pointer = conditional_ptr(nearBnd);
            return;
        end

        newY = cy;
        si   = dragState.shankIdx;
        bi   = dragState.boundaryIdx;
        bnd  = boundaries{si};

        % Clamp: keep ordering of adjacent boundaries (min 10µm gap)
        yLow  = axProbe.YLim(1);
        yHigh = axProbe.YLim(2);
        if bi > 1,              yLow  = bnd.depths(bi-1) + 10; end
        if bi < numel(bnd.depths), yHigh = bnd.depths(bi+1) - 10; end
        newY = max(yLow, min(yHigh, newY));

        % Preview: update boundary position without committing area labels
        boundaries{si}.depths(bi) = newY;
        drawProbeBar();
    end

    function onMouseUp(~,~)
        if ~dragState.active, return; end
        si       = dragState.shankIdx;
        bi       = dragState.boundaryIdx;
        newDepth = boundaries{si}.depths(bi);
        pa_below = boundaries{si}.parentBelow{bi};
        pa_above = boundaries{si}.parentAbove{bi};
        dragState.active = false;
        fig.Pointer = 'arrow';

        if hasTrack
            % New format: stretch the histology between the neighbouring boundaries (labels stay);
            % only this shank (shanks are 250 µm apart and have their own anatomy)
            D2A        = warpBoundaryMove(D2A, si, dragState.origDepth, newDepth);
            boundaries = computeBoundaries(D2A);
            drawAll();
            lblStatus.Text = sprintf('Boundary moved (histology stretched).  %s', ...
                char(datetime('now','Format','HH:mm:ss')));
            return
        end

        % Commit: reassign area labels for the selected shank
        D2A        = applyBoundaryMove(D2A, si, bi, newDepth);
        boundaries = computeBoundaries(D2A);

        % Sync the same parent-area boundary to all other shanks
        for osi = 1:numel(allShanks)
            if osi == si, continue; end
            bndO = boundaries{osi};
            for obi = 1:numel(bndO.depths)
                if strcmp(bndO.parentBelow{obi}, pa_below) && ...
                        strcmp(bndO.parentAbove{obi}, pa_above)
                    D2A        = applyBoundaryMove(D2A, osi, obi, newDepth);
                    boundaries = computeBoundaries(D2A);
                    break;
                end
            end
        end

        drawAll();
        lblStatus.Text = sprintf('Boundary moved.  %s', ...
            char(datetime('now','Format','HH:mm:ss')));
    end

    %% ── Slider / dropdown callbacks ──────────────────────────────────────────

    function onShankChanged(~,~)
        % Parse selected shank number from dropdown label (e.g. 'S2' → 2)
        selectedShank = sscanf(ddShank.Value, 'S%d');
        if cbShankOnly.Value, resetSliders(); end % the sliders now act on this shank
        drawAll();   % redraw everything: probe bar (yellow box) + slices
    end

    function resetSliders()
        % Sliders back to neutral: shifts/scales already applied are kept (they are incremental)
        lastShift = 0; lastScale = 1.0; slShift.Value = 0; slScale.Value = 1.0;
    end

    function rows = sliderRows()
        % Rows moved by the shift and scale sliders
        if cbShankOnly.Value, rows = D2A.Shank == selectedShank; else, rows = true(height(D2A),1); end
    end

    function onExtendTrack(~,~)
        % Continue the selected shank's track below its traced end, straight along the track
        % direction (from its lowest 1 mm), with the atlas region of each point, down to the tip
        si = find(allShanks == selectedShank, 1);
        rows = find(D2A.Shank == selectedShank);
        [tp, o] = sort(D2A.TrackPosUm(rows)); rows = rows(o);
        tip = -Inf;
        if newFeatures && si <= numel(AlignmentFeatures) && isfield(AlignmentFeatures{si},'TipDepth')
            tip = AlignmentFeatures{si}.TipDepth;
        end
        if isinf(tip), tip = min(D2A.Depth); end
        endDepth = trackPosToDepth(rows, tp(1));
        lowRows = rows(tp <= tp(1) + 1000);
        cf = polyfit(D2A.TrackPosUm(lowRows), D2A.Depth(lowRows), 1); % depth per track um (local scale)
        if endDepth - tip < 20 || cf(1) <= 0
            lblStatus.Text = sprintf('S%d: the track already reaches the tip.', selectedShank); return
        end
        c = D2A.Coordinates(lowRows,:); tpl = D2A.TrackPosUm(lowRows);
        u = [tpl ones(numel(tpl),1)] \ c; u = u(1,:); % coordinates per track um (upwards)
        step = median(diff(tp)); if ~(step > 0), step = 10; end
        newPos = tp(1) - (step:step:(endDepth - tip)/cf(1) + step)';
        newC = D2A.Coordinates(rows(1),:) + (newPos - tp(1)) * u;
        vox = round(newC/10);
        ok = all(vox >= 1 & vox <= avSz, 2);
        v = zeros(numel(newPos),1);
        v(ok) = double(av(sub2ind(avSz, vox(ok,1), vox(ok,2), vox(ok,3))));
        inBrain = v > 1 & v <= height(st); % 0/1: outside the brain
        if ~any(inBrain)
            lblStatus.Text = sprintf('S%d: no brain below the track end.', selectedShank); return
        end
        n = sum(inBrain); vi = v(inBrain);
        New = D2A(repmat(rows(1), n, 1), :);
        New.TrackPosUm  = newPos(inBrain);
        New.Depth       = endDepth + (New.TrackPosUm - tp(1)) * cf(1);
        New.Coordinates = newC(inBrain,:);
        New.Area        = st.acronym(vi);
        New.Color       = arrayfun(@(r) local_getHex(st, r), vi, 'Uni', 0);
        if ismember('BaselineDepth', D2A.Properties.VariableNames), New.BaselineDepth = New.Depth; end
        if ismember('WarpUm', D2A.Properties.VariableNames), New.WarpUm(:) = 0; end
        D2A = sortrows([D2A; New], {'Shank','Depth'});
        extendedUm(si) = extendedUm(si) + tp(1) - min(New.TrackPosUm);
        boundaries = computeBoundaries(D2A);
        drawAll();
        lblStatus.Text = sprintf('S%d: track extended by %.0f µm (atlas: %s).', selectedShank, ...
            tp(1) - min(New.TrackPosUm), strjoin(unique(cellfun(@getParentAreaLocal, New.Area, 'Uni', 0), 'stable'), ', '));
    end

    function onAtlasAlphaChanged(~,~)
        atlasAlpha = slAtlas.Value;
        drawSlices();
    end

    function onZoomChanged(~,~)
        brainZoom = slZoom.Value;
        drawSlices();
    end

    function onShiftChanged(~,~)
        % Incremental shift preserves any boundary edits already applied
        newShift = slShift.Value;
        delta    = newShift - lastShift;
        lastShift = newShift;
        % Released at an end of the slider: extend its range by 500 um on both sides
        if newShift <= slShift.Limits(1) || newShift >= slShift.Limits(2)
            slShift.Limits = slShift.Limits + [-500 500];
            slShift.MajorTicks = linspace(slShift.Limits(1), slShift.Limits(2), 5);
        end
        rows = sliderRows();
        D2A.Depth(rows) = D2A.Depth(rows) + delta;
        boundaries = computeBoundaries(D2A);
        drawAll();
    end

    function onScaleChanged(~,~)
        % Incremental scale around current midpoint, preserving boundary edits
        newScale = slScale.Value;
        if abs(lastScale) < 1e-9, return; end
        ratio    = newScale / lastScale;
        lastScale = newScale;
        rows      = sliderRows();
        mid       = mean([min(D2A.Depth(rows)), max(D2A.Depth(rows))]);
        D2A.Depth(rows) = mid + (D2A.Depth(rows) - mid) * ratio;
        boundaries = computeBoundaries(D2A);
        drawAll();
    end

    function onStartChanged(~,~)
        % Replace the current alignment by the chosen fit (manual changes are discarded)
        k = find(strcmp(startItems, ddStart.Value), 1);
        D2A = D2A_orig;
        if k == 2 && ismember('BaselineDepth', D2A.Properties.VariableNames)
            D2A.Depth = D2A.BaselineDepth;
        elseif k >= 3
            alt = AlignFit.Alternatives(k-2);
            D2A.Depth = alt.Scale * D2A.TrackPosUm + alt.Offset;
        end
        resetSliders(); extendedUm(:) = 0;
        boundaries = computeBoundaries(D2A);
        drawAll();
        lblStatus.Text = sprintf('Started from: %s', ddStart.Value);
    end

    %% ── Button callbacks ─────────────────────────────────────────────────────

    function onReset(~,~)
        D2A        = D2A_orig;
        resetSliders(); extendedUm(:) = 0;
        ddStart.Value = startItems{1};
        boundaries = computeBoundaries(D2A);
        drawAll();
        lblStatus.Text = sprintf('Reset to: %s.', startItems{1});
    end

    function onAccept(~,~)
        doSave(true, false, '');
        lblStatus.Text = sprintf('Saved. ManuallyCurated=true  (%s)', ...
            char(datetime('now','Format','yyyy-MM-dd HH:mm')));
    end

    function onFlag(~,~)
        answer = inputdlg('Reason for flagging (optional):', 'Flag for Review', 1, {''});
        if isempty(answer), return; end
        doSave(false, true, answer{1});
        lblStatus.Text = sprintf('Flagged for review.  (%s)', ...
            char(datetime('now','Format','yyyy-MM-dd HH:mm')));
    end

    function doSave(curated, flagged, notes)
        Depth2Area       = D2A;
        ManuallyCurated  = curated;
        FlaggedForReview = flagged;
        CurationNotes    = notes;
        CurationDate     = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
        CurationStartedFrom = ddStart.Value;
        CurationVersion  = 2 * hasTrack + 1 * ~hasTrack; % 2: features at recorded depths, histology stretched
        TrackExtendedUm  = extendedUm; % per shank: track added below the traced end from the atlas (um)
        save(matFile, 'Depth2Area','ManuallyCurated','FlaggedForReview', ...
            'CurationNotes','CurationDate','CurationStartedFrom','CurationVersion','TrackExtendedUm', '-append');
        fprintf('AlignmentCurationGUI: saved to %s\n', matFile);
        saveSVG();
    end

    function saveSVG()
        % The plot panels as they are on screen, as a vector .svg next to the .mat (for figures):
        % uifigures cannot be printed, so the axes are copied into a hidden figure of the same size
        [fp, fn] = fileparts(matFile);
        svgFile = fullfile(fp, [fn '_Curation.svg']);
        try
            pp = getpixelposition(axPanel);
            f = figure('Visible','off', 'Color','w', 'Units','pixels', 'Position',[0 0 pp(3) pp(4)], ...
                'PaperPositionMode','auto', 'InvertHardcopy','off');
            cleanup = onCleanup(@() close(f));
            for ai = 1:numel(plotAxes)
                copyobj(plotAxes{ai}, f);
            end
            % Editable text in the .svg: MATLAB writes all text as outlines if any text uses TeX or
            % has a character outside Latin-1 (e.g. an arrow), so those are replaced (µ stays)
            for t = findall(f, 'Type','text')'
                s = regexprep(t.String, {'\\uparrow|\x2191','\\downarrow|\x2193','\x2192','\x2190','\xD7','\x2014|\x2013'}, ...
                    {'^','v','->','<-','x','-'});
                s = regexprep(s, '[^\x00-\xFF]', '');
                set(t, 'Interpreter','none', 'String',s);
            end
            set(findall(f, '-property','TickLabelInterpreter'), 'TickLabelInterpreter','none');
            set(findall(f, '-property','FontName'), 'FontName','Arial');
            print(f, svgFile, '-dsvg', '-vector');
            fprintf('AlignmentCurationGUI: figure saved to %s\n', svgFile);
        catch ME
            warning('AlignmentCurationGUI:svg', 'No .svg saved: %s', ME.message);
        end
    end

    %% ── Track helpers (new format: TrackPosUm per row) ───────────────────────

    function rel = segmentStretch(rowsSeg, rowsShank)
        % Depth per track distance of a segment, relative to the whole shank (1 = same scale)
        segRatio = range(D2A.Depth(rowsSeg)) / max(range(D2A.TrackPosUm(rowsSeg)), eps);
        allRatio = range(D2A.Depth(rowsShank)) / max(range(D2A.TrackPosUm(rowsShank)), eps);
        rel = segRatio / max(allRatio, eps);
    end

    function d = trackPosToDepth(rowsShank, pos)
        % Depth of a track position under the current alignment: linear fit to the nearest track
        % points (extrapolates beyond the recorded range with the local scale)
        tp = D2A.TrackPosUm(rowsShank); dp = D2A.Depth(rowsShank);
        [~, o] = sort(abs(tp - pos));
        o = o(1:min(15, numel(o)));
        if range(tp(o)) < eps, d = mean(dp(o)); return; end
        c = polyfit(tp(o), dp(o), 1);
        d = polyval(c, pos);
    end

    function D2A_out = warpBoundaryMove(D2A_in, si, origDepth, newDepth)
        % Move one boundary of shank si from origDepth to newDepth by stretching the histology
        % (track points) between the neighbouring boundaries; area labels do not change.
        D2A_out = D2A_in;
        shanks  = unique(D2A_in.Shank);
        rows    = find(D2A_in.Shank == shanks(si));
        dep     = D2A_in.Depth(rows);
        bndD    = sort(boundaries_orig{si});
        lo = max([bndD(bndD < origDepth - eps); min(dep) - 1]);
        hi = min([bndD(bndD > origDepth + eps); max(dep) + 1]);
        below = dep > lo & dep <= origDepth;
        above = dep > origDepth & dep < hi;
        dep(below) = lo + (dep(below) - lo) * (newDepth - lo) / max(origDepth - lo, eps);
        dep(above) = newDepth + (dep(above) - origDepth) * (hi - newDepth) / max(hi - origDepth, eps);
        D2A_out.Depth(rows) = dep;
    end

    %% ── Boundary helpers ─────────────────────────────────────────────────────

    function bnd = computeBoundaries(D2A_in)
        shanks = unique(D2A_in.Shank);
        bnd    = cell(numel(shanks), 1);
        for si_ = 1:numel(shanks)
            mask = D2A_in.Shank == shanks(si_);
            idx  = find(mask);
            [~, ord] = sort(D2A_in.Depth(idx));
            idx  = idx(ord);
            areas       = D2A_in.Area(idx);
            parentAreas = cellfun(@getParentAreaLocal, areas, 'UniformOutput', false);
            % Only parent-area transitions are editable boundaries
            trans = find(~strcmp(parentAreas(1:end-1), parentAreas(2:end)));
            b.depths      = (D2A_in.Depth(idx(trans)) + D2A_in.Depth(idx(trans+1))) / 2;
            b.areaBelow   = areas(trans);
            b.areaAbove   = areas(trans+1);
            b.parentBelow = parentAreas(trans);
            b.parentAbove = parentAreas(trans+1);
            b.rowBelow    = idx(trans);
            b.rowAbove    = idx(trans+1);
            bnd{si_} = b;
        end
    end

    function D2A_out = applyBoundaryMove(D2A_in, si, bi, newBoundaryDepth)
        % Reassign rows that cross the parent-area boundary, and proportionally
        % remap child-area labels within each parent's new depth range so that
        % the sub-area sequence is preserved rather than collapsed to one label.
        D2A_out = D2A_in;
        shanks  = unique(D2A_in.Shank);
        shk     = shanks(si);
        bnd_    = boundaries{si};

        paBelow = bnd_.parentBelow{bi};
        paAbove = bnd_.parentAbove{bi};

        % Zone: depth range between the two neighbouring parent-area boundaries
        depthLow  = -Inf;
        depthHigh =  Inf;
        if bi > 1,                  depthLow  = bnd_.depths(bi-1); end
        if bi < numel(bnd_.depths), depthHigh = bnd_.depths(bi+1); end

        inZone  = D2A_in.Shank == shk & ...
                  D2A_in.Depth > depthLow & D2A_in.Depth < depthHigh;
        zoneIdx = find(inZone);
        if isempty(zoneIdx), return; end

        zonePAs    = cellfun(@getParentAreaLocal, D2A_in.Area(zoneIdx), 'UniformOutput', false);
        zoneDepths = D2A_in.Depth(zoneIdx);

        % ── Helper: remap child areas of one parent proportionally into newRange ──
        % templateIdx : row indices (into D2A_in) of all current members of this
        %               parent in the zone, sorted by depth — used as the child-area
        %               sequence template.
        % targetIdx   : row indices whose sub-area labels need to be assigned.
        % newRange    : [lo hi] depth interval the target rows now occupy.
        function remapChildren(templateIdx, targetIdx, newRange)
            if isempty(targetIdx), return; end
            % Sort both sets by depth
            [tplDepths, tOrd] = sort(D2A_in.Depth(templateIdx));
            tplAreas  = D2A_in.Area(templateIdx(tOrd));
            tplColors = D2A_in.Color(templateIdx(tOrd));
            tgtDepths = D2A_out.Depth(targetIdx);  % already committed depths

            % Map each target depth to a proportional position in the template range
            tplLo = tplDepths(1);   tplHi = tplDepths(end);
            if tplHi <= tplLo
                % Degenerate template: use only its first child label
                D2A_out.Area(targetIdx)  = tplAreas(1);
                D2A_out.Color(targetIdx) = tplColors(1);
                return;
            end
            for ti = 1:numel(targetIdx)
                % Normalised position within the target's new range → template depth
                frac     = (tgtDepths(ti) - newRange(1)) / max(diff(newRange), 1);
                frac     = max(0, min(1, frac));
                tplQuery = tplLo + frac * (tplHi - tplLo);
                % Find nearest template point
                [~, nearest] = min(abs(tplDepths - tplQuery));
                D2A_out.Area{targetIdx(ti)}  = tplAreas{nearest};
                D2A_out.Color{targetIdx(ti)} = tplColors{nearest};
            end
        end

        % ── paAbove rows that moved DOWN into paBelow territory ──────────────
        crossedDown = find(strcmp(zonePAs, paAbove) & (zoneDepths <= newBoundaryDepth));
        if ~isempty(crossedDown)
            % Template: all current paBelow rows in the zone
            tplMask = strcmp(zonePAs, paBelow);
            tplIdx  = zoneIdx(tplMask);
            tgtIdx  = zoneIdx(crossedDown);
            remapChildren(tplIdx, tgtIdx, [depthLow, newBoundaryDepth]);
        end

        % ── paBelow rows that moved UP into paAbove territory ────────────────
        crossedUp = find(strcmp(zonePAs, paBelow) & (zoneDepths > newBoundaryDepth));
        if ~isempty(crossedUp)
            % Template: all current paAbove rows in the zone
            tplMask = strcmp(zonePAs, paAbove);
            tplIdx  = zoneIdx(tplMask);
            tgtIdx  = zoneIdx(crossedUp);
            remapChildren(tplIdx, tgtIdx, [newBoundaryDepth, depthHigh]);
        end
    end

    function col = getAreaColor(D2A_in, area)
        idx = find(strcmp(D2A_in.Area, area), 1);
        if ~isempty(idx)
            col = D2A_in.Color{idx};
        else
            col = 'aaaaaa';
        end
    end

    %% ── Boundary brain-space coordinate helper ───────────────────────────────
    % Returns voxel coords (ap, dv, ml) for each boundary depth by linearly
    % interpolating along the probe track coordinates.
    function bm = buildBoundaryVox(D2A_shank, bndDepths, useHist, hV, avSz_)
        bm = [];
        if isempty(bndDepths), return; end
        coords = D2A_shank.Coordinates;
        depths = D2A_shank.Depth;
        valid  = ~any(isnan(coords), 2);
        coords = coords(valid, :);
        depths = depths(valid);
        if numel(depths) < 2, return; end
        [depths, sOrd] = sort(depths);
        coords = coords(sOrd, :);
        % Average duplicate-depth entries so interp1 gets unique knots
        [depths, ~, uIdx] = unique(depths, 'stable');
        nU = numel(depths);
        coordsU = zeros(nU, 3);
        for ui = 1:nU
            coordsU(ui,:) = mean(coords(uIdx == ui,:), 1);
        end
        coords = coordsU;
        if numel(depths) < 2, return; end
        % Clamp to track range then interpolate
        bndDepths = max(depths(1), min(depths(end), bndDepths(:)));
        ap_um = interp1(depths, coords(:,1), bndDepths, 'linear');
        dv_um = interp1(depths, coords(:,2), bndDepths, 'linear');
        ml_um = interp1(depths, coords(:,3), bndDepths, 'linear');
        if useHist && ~isempty(hV)
            vs   = hV.voxSize_um;
            sz   = size(hV.vol);      % [DV ML AP]
            ap   = max(1, min(sz(3), round(ap_um / vs)));
            dv   = max(1, min(sz(1), round(dv_um / vs)));
            ml_r = max(1, min(sz(2), round(ml_um / vs)));
            ml   = sz(2) - ml_r + 1;
        else
            ap   = max(1, min(avSz_(1), round(ap_um / 10)));
            dv   = max(1, min(avSz_(2), round(dv_um / 10)));
            ml_r = max(1, min(avSz_(3), round(ml_um / 10)));
            ml   = avSz_(3) - ml_r + 1;
        end
        bm.ap = ap;  bm.dv = dv;  bm.ml = ml;
    end

    %% ── Track overlay voxel helper ───────────────────────────────────────────
    function tc = buildTrackVox(D2A_in, useHist, hV, avSz_)
        tc     = [];
        coords = D2A_in.Coordinates;
        valid  = ~any(isnan(coords), 2);
        coords = coords(valid, :);
        if isempty(coords), return; end

        % Colour each scatter point with the exact same representative colour that
        % drawProbeBar paints onto the corresponding filled block.
        % Method: for each boundary segment, find the first (shallowest) data point
        % in the FULL shank depth sequence (identical to what drawProbeBar uses) and
        % assign its colour to every valid track point whose depth falls in that segment.
        allDepths_t  = D2A_in.Depth(valid);
        shk_         = D2A_in.Shank(1);          % all rows same shank
        si_          = find(allShanks == shk_, 1);
        fullIdx_     = find(D2A.Shank == shk_);  % all rows for this shank in D2A
        [~, fOrd_]   = sort(D2A.Depth(fullIdx_));
        fullDepths_  = D2A.Depth(fullIdx_(fOrd_));
        fullColors_  = D2A.Color(fullIdx_(fOrd_));
        segEdges_    = [-Inf; boundaries{si_}.depths(:); Inf];
        hexcols      = D2A_in.Color(valid);      % fallback: use stored colour
        for seg_ = 1:numel(segEdges_)-1
            lo_ = segEdges_(seg_);
            hi_ = segEdges_(seg_+1);
            inFull = fullDepths_ >= lo_ & fullDepths_ < hi_;
            if ~any(inFull), continue; end
            segCol = fullColors_{find(inFull, 1)};   % same colour drawProbeBar uses
            hexcols(allDepths_t >= lo_ & allDepths_t < hi_) = {segCol};
        end

        if useHist && ~isempty(hV)
            vs   = hV.voxSize_um;
            sz   = size(hV.vol);      % [DV ML AP]
            ap   = max(1, min(sz(3), round(coords(:,1)/vs)));
            dv   = max(1, min(sz(1), round(coords(:,2)/vs)));
            ml_r = max(1, min(sz(2), round(coords(:,3)/vs)));
            ml   = sz(2) - ml_r + 1; % flip to L→R
        else
            ap   = max(1, min(avSz_(1), round(coords(:,1)/10)));
            dv   = max(1, min(avSz_(2), round(coords(:,2)/10)));
            ml_r = max(1, min(avSz_(3), round(coords(:,3)/10)));
            ml   = avSz_(3) - ml_r + 1;
        end

        nPts   = size(coords,1);
        colRGB = zeros(nPts,3);
        for pi = 1:nPts
            colRGB(pi,:) = hex2rgbSafe(hexcols{pi});
        end
        tc.ap = ap; tc.dv = dv; tc.ml = ml; tc.colors = colRGB;
    end

    %% ── Allen CCF parent-area lookup ─────────────────────────────────────────
    % Uses `st` from the enclosing workspace (empty → returns area unchanged).
    % Mirrors getParentArea() in alignatlasdata_automated.m: one level up the
    % structure_id_path hierarchy, matching what the automated alignment uses
    % to define editable boundaries.
    function pa = getParentAreaLocal(area)
        if isempty(st)
            pa = area; return;
        end
        idx = find(strcmpi(st.acronym, area), 1);
        if isempty(idx)
            pa = area; return;
        end
        pathParts = strsplit(st.structure_id_path{idx}, '/');
        if numel(pathParts) > 3
            parentID  = str2double(pathParts{end-2});
            parentIdx = find(st.id == parentID, 1);
            if ~isempty(parentIdx)
                pa = st.acronym{parentIdx};
            else
                pa = area;
            end
        else
            pa = area;
        end
    end

end  % end of main function

%% ════════════════════════════════════════════════════════════════════════════
%  LOCAL (non-nested) helpers  — no access to GUI state
%% ════════════════════════════════════════════════════════════════════════════

function S = local_findMpepSessions(saveRoot, mouse, dateStr, probe)
% MPEPData.mat files of this probe: <saveRoot>\<mouse>\<date>\<session>\<probe>\MPEPData.mat (one per passive session)
S = struct('file', {}, 'label', {}, 'shift', {}); % shift: um, set by the caller for other days
if isempty(saveRoot) || isempty(mouse) || isempty(dateStr), return; end
files = dir(fullfile(saveRoot, mouse, dateStr, '*', probe, 'MPEPData.mat'));
for i = 1:numel(files)
    sp = strsplit(files(i).folder, filesep);
    lbl = sp{end-1}; % session folder
    try
        P = load(fullfile(files(i).folder, files(i).name), 'Protocol');
        if isfield(P.Protocol, 'xfile'), lbl = sprintf('%s: %s', lbl, regexprep(char(P.Protocol.xfile), '\.x$', '')); end
    catch
    end
    S(end+1) = struct('file', fullfile(files(i).folder, files(i).name), 'label', lbl, 'shift', 0); %#ok<AGROW>
end
end

function M = local_loadMpep(file)
% Units, spikes per second (unit x trial x time) and the condition structure of one MPEPData.mat
S = load(file, 'MpepInfo', 'TrialInfo', 'Protocol', 'clusinfo');
mi = S.MpepInfo; ci = S.clusinfo; pr = S.Protocol;
n = height(mi);
M.file = file;
M.uid = double(mi.UniqueID(:));
M.depth = double(mi.depth(:)); M.shank = double(mi.Shank(:)); M.adjDepth = nan(n, 1);
% the cluster table of the same recording: Shank and AdjustedDepth as GetHistologyOutput uses them
if isfield(ci, 'UniqueID')
    if isfield(ci, 'RecSesID') && ismember('RecSes', mi.Properties.VariableNames)
        [tf, loc] = ismember([M.uid double(mi.RecSes(:))], [double(ci.UniqueID(:)) double(ci.RecSesID(:))], 'rows');
    else
        [tf, loc] = ismember(M.uid, double(ci.UniqueID(:)));
    end
    if any(tf)
        d = double(ci.depth(:)); M.depth(tf) = d(loc(tf));
        sh = double(ci.Shank(:)); M.shank(tf) = sh(loc(tf));
        if isfield(ci, 'AdjustedDepth'), ad = double(ci.AdjustedDepth(:)); M.adjDepth(tf) = ad(loc(tf)); end
    end
end
M.sps = single(mi.SpikesPerSec);
M.nUnits = n;
nTr = size(M.sps, 2); nT = size(M.sps, 3);
cond = double(S.TrialInfo.CondIndx(:));
names = pr.parnames(:);
if isstring(names), names = cellstr(names); end
durRow = find(strcmp(names, 'dur'), 1);
if isempty(durRow), M.dur = ones(nTr, 1); else, M.dur = pr.pars(durRow, cond)' / 10; end % s
% time axis as Generalmpep_Analysis.m: 0.2 s before and after the longest stimulus
M.dt = (0.2 + max(M.dur) + 0.2) / nT;
M.t = -0.2 + (0:nT-1) * M.dt;
% conditions and the stimulus parameters that vary between them
M.condNames = local_condStrings(S.TrialInfo.CondNames, max(cond));
M.paramNames = {'Condition'}; M.paramVals = cond';
skip = {'dur', 'Outputtype', 'TriggerType'};
for r = 1:numel(names)
    if ismember(names{r}, skip), continue; end
    v = pr.pars(r, cond);
    if numel(unique(v)) > 1
        M.paramNames{end+1} = names{r}; M.paramVals(end+1, :) = v; %#ok<AGROW>
    end
end
% baseline (before onset) and stimulus-window (50 ms after onset to the end) rate per unit and trial
M.base = mean(M.sps(:, :, M.t < 0), 3, 'omitnan');
M.stim = nan(n, nTr);
for d = unique(M.dur)'
    sel = M.dur == d;
    M.stim(:, sel) = mean(M.sps(:, sel, M.t >= 0.05 & M.t <= d), 3, 'omitnan');
end
M.delta = double(M.stim - M.base);
M.base = double(M.base); M.stim = double(M.stim);
end

function s = local_condStrings(cn, nCond)
% Condition names as a string column, whatever the stored type (cellstr, nested cells, char matrix, numbers).
try
    if iscell(cn)
        s = strings(numel(cn), 1);
        for k = 1:numel(cn)
            v = cn{k};
            while iscell(v) && ~isempty(v), v = v{1}; end
            if ischar(v) || (isstring(v) && isscalar(v)), s(k) = string(v);
            elseif isnumeric(v) && ~isempty(v), s(k) = string(mat2str(v(:)'));
            else, s(k) = "cond " + k; end
        end
    elseif ischar(cn), s = string(cellstr(cn));
    else, s = string(cn(:));
    end
catch
    s = "cond " + (1:nCond)';
end
s = s(:);
if numel(s) < nCond, s(end+1:nCond) = "cond " + (numel(s)+1:nCond)'; end
end

function hVol = local_loadHistoVol(mouse, histoRoot)
% Load brainreg downsampled_standard.tiff for this mouse.
hVol = [];
if isempty(mouse), return; end
candidates = {'downsampled_standard.tiff','downsampled_standard.tif', ...
              'downsampled_standard_free.tiff','downsampled_standard_free.tif'};
tiffPath = '';
for ci = 1:numel(candidates)
    p = fullfile(histoRoot, mouse, 'brainreg_output', candidates{ci});
    if exist(p,'file'), tiffPath = p; break; end
end
if isempty(tiffPath)
    hits = dir(fullfile(histoRoot, mouse, 'brainreg_output', 'downsampled_standard*.tif*'));
    if ~isempty(hits)
        ok   = cellfun(@(n) ~contains(n,'additional_channel'), {hits.name});
        hits = hits(ok);
    end
    if ~isempty(hits), tiffPath = fullfile(hits(1).folder, hits(1).name); end
end
if isempty(tiffPath)
    fprintf('AlignmentCurationGUI: no brainreg TIFF for mouse "%s" under %s\n', ...
        mouse, histoRoot);
    return
end
try
    info   = imfinfo(tiffPath);
    nPg    = numel(info);
    h_     = info(1).Height;
    w_     = info(1).Width;
    vol    = local_loadTiffStack(tiffPath, h_, w_, nPg);
    hVol.vol        = vol;
    hVol.volR       = vol;
    hVol.volG       = [];
    hVol.volB       = [];
    hVol.voxSize_um = 25;
    hVol.source     = 'histology';
    hVol.hasRGB     = false;
    fprintf('AlignmentCurationGUI: loaded histology [DV%d ML%d AP%d] at 25µm\n', ...
        size(vol,1), size(vol,2), size(vol,3));
catch ME
    fprintf('AlignmentCurationGUI: could not load TIFF for %s: %s\n', mouse, ME.message);
end
end

function img = local_makeSlice(hVol, plane, idx)
switch plane
    case 'coronal'
        R = local_norm(fliplr(squeeze(hVol.volR(:,:,idx))));
    case 'sagittal'
        R = local_norm(squeeze(hVol.volR(:,idx,:)));
    case 'transverse'
        R = local_norm(fliplr(squeeze(hVol.volR(idx,:,:))'));
end
if hVol.hasRGB
    switch plane
        case 'coronal'
            G = local_norm(fliplr(squeeze(hVol.volG(:,:,idx))));
            B = local_norm(fliplr(squeeze(hVol.volB(:,:,idx))));
        case 'sagittal'
            G = local_norm(squeeze(hVol.volG(:,idx,:)));
            B = local_norm(squeeze(hVol.volB(:,idx,:)));
        case 'transverse'
            G = local_norm(fliplr(squeeze(hVol.volG(idx,:,:))'));
            B = local_norm(fliplr(squeeze(hVol.volB(idx,:,:))'));
    end
    img = cat(3, R, G, B);
else
    img = R;
end
end

function img = local_norm(raw)
raw = double(raw);
lo  = prctile(raw(:), 1);
hi  = prctile(raw(:), 99);
if hi > lo
    img = max(0, min(1, (raw-lo)/(hi-lo)));
else
    img = zeros(size(raw));
end
end

function vol = local_loadTiffStack(path, h, w, nPg)
if exist('tiffreadVolume','builtin') || exist('tiffreadVolume','file')
    vol = tiffreadVolume(path);
else
    vol = zeros(h, w, nPg, 'uint16');
    for zi = 1:nPg
        vol(:,:,zi) = imread(path, zi);
    end
end
end

function hex = local_getHex(st, ri)
hex = '';
try
    if iscell(st.color_hex_triplet)
        raw = st.color_hex_triplet{ri};
    else
        raw = char(st.color_hex_triplet(ri));
    end
    hex = strrep(strtrim(raw), '#', '');
catch
end
end

function rgb = hex2rgbSafe(hex)
hex = strrep(char(hex), '#', '');
if numel(hex) >= 6
    rgb = [hex2dec(hex(1:2)) hex2dec(hex(3:4)) hex2dec(hex(5:6))] / 255;
else
    rgb = [0.5 0.5 0.5];
end
end

function val = getfield_safe(s, field, default)
if isfield(s, field)
    val = s.(field);
else
    val = default;
end
end

function out = local_sampleVol(V, vs, c1, c2, c3)
% Nearest-voxel values of volume V (voxel size vs um) at coordinates c1/c2/c3 (um along V's
% dimensions 1/2/3, as the track coordinates: index = round(coord/vs)); NaN outside the volume
sz = size(V);
i1 = round(c1/vs); i2 = round(c2/vs); i3 = round(c3/vs);
ok = i1 >= 1 & i1 <= sz(1) & i2 >= 1 & i2 <= sz(2) & i3 >= 1 & i3 <= sz(3);
out = nan(size(c1));
out(ok) = double(V(sub2ind(sz(1:3), i1(ok), i2(ok), i3(ok))));
end

function rgb = local_csdRGB(M)
% CSD (in noise SDs) as RGB: sinks (negative) blue, sources red, white 0 or unknown; scaled to the
% 99th percentile of |CSD| (at least 3 SD)
s = max(3, prctile(abs(M(:)), 99));
v = max(-1, min(1, M/s)); v(isnan(M)) = 0; % (min/max ignore NaN: test M itself)
R = ones(size(v)); G = ones(size(v)); B = ones(size(v));
R(v < 0) = 1 + v(v < 0); G(v < 0) = 1 + v(v < 0);
G(v > 0) = 1 - v(v > 0); B(v > 0) = 1 - v(v > 0);
rgb = cat(3, R, G, B);
end

function s = local_num(x)
% Correlation as text; '-' for a landmark that was not used
if isnan(x), s = '-'; else, s = sprintf('%.2f', x); end
end

function [d, dOther] = local_notedDepth(xlsxFile, mouse, dateStr, probe)
% Noted insertion depth (um) of this probe and of the other probe that day, from a sheet with
% columns Mouse (only on a mouse's first row), Date, Probe0 depth, Probe1 depth. NaN if not noted.
d = NaN; dOther = NaN;
if ~exist(xlsxFile,'file'), return; end
pr = sscanf(lower(probe), 'probe%d');
if isempty(pr) || pr > 1, return; end
try
    T = readtable(xlsxFile, 'VariableNamingRule','preserve');
    m = string(T{:,1}); m(ismissing(m)) = "";
    for i = 2:numel(m), if m(i) == "", m(i) = m(i-1); end, end
    dt = T{:,2}; if ~isdatetime(dt), dt = datetime(string(dt)); end
    want = datetime(dateStr, 'InputFormat','yyyy-MM-dd');
    row = find(m == string(mouse) & dt == want, 1);
    if isempty(row) % e.g. a year typo in the notes
        row = find(m == string(mouse) & month(dt) == month(want) & day(dt) == day(want), 1);
    end
    if isempty(row), return; end
    v = double(T{row, 3:4});
    d = v(pr + 1); dOther = v(2 - pr);
catch ME
    warning('AlignmentCurationGUI:Notes', 'Could not read %s: %s', xlsxFile, ME.message)
end
end

function ptr = conditional_ptr(condition)
% Return a valid uifigure Pointer string based on a boolean condition.
if condition
    ptr = 'hand';
else
    ptr = 'arrow';
end
end
