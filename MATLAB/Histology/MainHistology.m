%% User Input
NewHistologyNeeded = 0; %Automatically to 1 after RedoAfterClustering
RedoAfterClustering = 0;
RedoUserInput = 0;
UseLFP = 0;
% Manual curation (end of script): 'new' - alignments not yet curated (or flagged); 'flagged' - only
% those flagged for review; 'all' - browse every alignment, also the curated ones (they open with the
% saved curation; closing the GUI without Accept/Flag leaves the file unchanged)
CurationMode = 'new';%'new';

% directory of reference atlas files
ann = 10; %Steps in micron that's used
annotation_volume_location = 'annotation_volume_10um_by_index.npy';
structure_tree_location = 'structure_tree_safe_2017.csv';
% plane used to view when points were clicked ('coronal' -- most common, 'sagittal', 'transverse')
plane = 'coronal';

% probe insertion direction 'down' (i.e. from the dorsal surface, downward -- most common!)
% or 'up' (from a ventral surface, upward)
probe_insertion_direction = 'down';

% show a table of regions that the probe goes through, in the console
show_region_table = true;

% black brain?
black_brain = false;
AllenCCFPath = fullfile(GithubDir,'allenCCF');
InclNrecordings = 8; % we typically have 8 mapping sessions at the start
MinGoodUnitsCuration = PipelineParams.minGoodUnits; % manual curation: skip recordings with fewer good units (as UnitMatch's minGoodUnits)
%% Automated
% Load all data
% Find available datasets (always using dates as folders)
clear DateOpt
DateOpt = arrayfun(@(X) dir(fullfile(DataDir{DataDir2Use(X)},MiceOpt{X},'*-*')),1:length(MiceOpt),'UniformOutput',0);
DateOpt = cellfun(@(X) X([X.isdir]),DateOpt,'UniformOutput',0);
DateOpt = cellfun(@(X) {X.name},DateOpt,'UniformOutput',0);
NewHistologyNeededOri = NewHistologyNeeded;
RedoUserInputOri = RedoUserInput;

% load the reference brain annotations
if ~exist('av','var') || ~exist('st_allen','var')
    disp('loading reference atlas...')
    av = readNPY(fullfile(AllenCCFPath,annotation_volume_location));
    st_allen = readtable(fullfile(AllenCCFPath, structure_tree_location));
end

% select the plane for the viewer
if strcmp(plane,'coronal')
    av_plot = av;
elseif strcmp(plane,'sagittal')
    av_plot = permute(av,[3 2 1]);
elseif strcmp(plane,'transverse')
    av_plot = permute(av,[2 3 1]);
end

nInsertionsIncluded = 0;
nMiceIncluded = false(length(MiceOpt),1);
fwireframe = [];
% create a new figure with wireframe
fwireframe = plotBrainGrid([], [], fwireframe, black_brain);
hold on;
fwireframe.InvertHardcopy = 'off';

ProbeColors = distinguishable_colors(length(MiceOpt)+1);

for midx = 1:length(MiceOpt)

    figs = findall(0, 'Type', 'figure'); % Get all figures
    figs(figs == fwireframe) = []; % Remove the figure you want to keep
    close(figs); % Close the rest

    %% which probes?
    myKsDir = fullfile(KilosortDir,MiceOpt{midx});
    subksdirs = dir(fullfile(myKsDir,'*','Probe*')); %This changed because now I suddenly had 2 probes per recording
    multidate = cellfun(@(X) strsplit(X,'\'),{subksdirs(:).folder},'UniformOutput',0);
    multidate = cellfun(@(X) X{end},multidate,'UniformOutput',0);
    if length(unique(multidate))>1 && strcmp(RecordingType{midx},'Chronic')
        multidate=1;
    else
        multidate=0;
    end
    % Chronic probes: every date is aligned on its own recordings, then all dates of a probe are fitted
    % jointly (JointChronicAlignment, after this loop)
    % For every date a different dataset
    Dates4Mouse = DateOpt{midx};
    for didx = 1:length(Dates4Mouse)

        try
            if ~multidate
                NewHistologyNeeded = NewHistologyNeededOri;
                RedoUserInput = RedoUserInputOri;
            end

            % Within folders, look for 'RF mapping sessions'
            thisdate = Dates4Mouse{didx};

            tmpephysdir = dir(fullfile(DataDir{DataDir2Use(midx)},MiceOpt{midx},thisdate,'ephys',['*' MiceOpt{midx} '*']));
            if exist('IgnoreTheseFiles','var')
                for id = 1:length(IgnoreTheseFiles)
                    % Check if there's an ephys folder, if so run pyks2
                    tmpephysdir(find(cell2mat(cellfun(@(X) any(strfind(X,IgnoreTheseFiles{id})),{tmpephysdir(:).name},'UniformOutput',0))))=[];
                end
            end
            if isempty(tmpephysdir)
                continue
            end

            %% Loading data from kilosort/phy easily
            myKsDir = fullfile(KilosortDir,MiceOpt{midx},thisdate);
            subksdirs = dir(fullfile(myKsDir,'Probe*')); %This changed because now I suddenly had 2 probes per recording
            if length(subksdirs)<1
                clear subksdirs
                subksdirs.folder = myKsDir; %Should be a struct array
                subksdirs.name = 'Probe0';
            end
            for probeid = 1:length(subksdirs)
                myKsDir = fullfile(subksdirs(probeid).folder,subksdirs(probeid).name)
                if ~isdir(myKsDir)
                    continue
                end
                RedoUserInput = RedoUserInputOri;
                NewHistologyNeeded = NewHistologyNeededOri;

                % Copy to other folders with same probe SN
                tmp = dir(fullfile(subksdirs(probeid).folder,subksdirs(probeid).name,'**','PreparedData.mat'));
                if ~isempty(tmp)
                    load(fullfile(tmp(1).folder,tmp(1).name),'SessionParams')
                    if isfield(SessionParams,'AllProbeSN')
                        SN = SessionParams.AllProbeSN{1};
                    else
                        rawD = SessionParams.RawDataPaths{1};
                        [channelpostmpconv, SN, recordingduration] = ChannelIMROConversion(rawD(1).folder, 0); % For conversion when not automatically done
                    end
                else
                    tmpfil = dir(fullfile(subksdirs(probeid).folder,subksdirs(probeid).name,'**','Params.py'));
                    spikeStruct = loadParamsPy(fullfile(tmpfil(1).folder,tmpfil(1).name));
                    rawD = spikeStruct.dat_path;
                    rawD = strsplit(rawD, ',');
                    for rid = 1:length(rawD)
                        rawD{rid} = rawD{rid}(strfind(rawD{rid}, '"') + 1:end);
                        rawD{rid} = rawD{rid}(1:strfind(rawD{rid}, '"') - 1);
                        rawPath = rawD{rid};
                        rawD{rid} = dir(rawPath);
                        if isempty(rawD{rid}) % e.g. params.py names the .bin, the server has the compressed .cbin
                            rawD{rid} = dir(regexprep(rawPath, '\.bin$', '.cbin'));
                        end
                    end
                    rawD = cat(2, rawD{:});
                    [channelpostmpconv, SN, recordingduration] = ChannelIMROConversion(rawD(1).folder, 0); % For conversion when not automatically done
                end


                %Saving directory
                thisprobe = subksdirs(probeid).name

                histofile = dir(fullfile(SaveDir,MiceOpt{midx},thisdate,thisprobe,[num2str(SN) '_HistoEphysAlignment_Auto.mat']));
                if ~isempty(histofile)
                    byteshere = histofile.bytes;
                else
                    byteshere = 0;
                end
             
                if (~NewHistologyNeeded && exist(fullfile(SaveDir,MiceOpt{midx},thisdate,thisprobe,[num2str(SN) '_HistoEphysAlignment_Auto.mat'])) && byteshere > 2000) && (~RedoAfterClustering || exist(fullfile(SaveDir,MiceOpt{midx},thisdate,thisprobe,'CuratedResults.mat')))
                    if RedoUserInput
                        tmpfig = open(fullfile(SaveDir,MiceOpt{midx},thisdate,thisprobe,[num2str(SN) '_HistoEphysAlignment_Auto.fig']));
                        answer = questdlg(['Would you like to redo or keep this alignment? '  MiceOpt{midx} ' ' thisdate ' Probe' thisprobe], ...
                            'Redo Alignment', ...
                            'Redo','Keep','Keep');
                        close(tmpfig)
                        if strcmp(answer,'Redo')
                            NewHistologyNeeded=1;
                        else
                            disp('Skip')
                            DrawProbeInBrain
                            nInsertionsIncluded = nInsertionsIncluded + 1;
                            nMiceIncluded(midx) = true;
                            continue
                        end
                    else

                        disp('Skip')
                        try
                            DrawProbeInBrain
                        catch ME

                        end
                        nInsertionsIncluded = nInsertionsIncluded + 1;
                        nMiceIncluded(midx) = true;


                        continue
                    end
                elseif RedoAfterClustering || NewHistologyNeeded || ~exist(fullfile(SaveDir,MiceOpt{midx},thisdate,thisprobe,[num2str(SN) '_HistoEphysAlignment_Auto.mat']))
                    myKsDir = fullfile(KilosortDir,MiceOpt{midx},thisdate,thisprobe);
                    myClusFile = dir(fullfile(myKsDir,'cluster_info.tsv'));
                    if isempty(myClusFile)
                        disp([MiceOpt{midx} ' ' thisdate 'is not yet curated with phy!!'])
                        if (~NewHistologyNeeded && exist(fullfile(SaveDir,MiceOpt{midx},thisdate,thisprobe,[num2str(SN) '_HistoEphysAlignment_Auto.mat'])))
                            if RedoUserInput
                                tmpfig = open(fullfile(SaveDir,MiceOpt{midx},thisdate,thisprobe,[num2str(SN) '_HistoEphysAlignment_Auto.fig']));
                                answer = questdlg(['Would you like to redo or keep this alignment? '  MiceOpt{midx} ' ' thisdate ' Probe' thisprobe], ...
                                    'Redo Alignment', ...
                                    'Redo','Keep','Keep');
                                close(tmpfig)
                                if strcmp(answer,'Redo')
                                    NewHistologyNeeded=1;
                                else
                                    disp('Skip')
                                    DrawProbeInBrain
                                    nInsertionsIncluded = nInsertionsIncluded + 1;
                                    nMiceIncluded(midx) = true;

                                    continue
                                end
                            else
                                disp('Skip')
                                DrawProbeInBrain
                                nInsertionsIncluded = nInsertionsIncluded + 1;
                                nMiceIncluded(midx) = true;

                                continue
                            end

                        else
                            NewHistologyNeeded = 1; %Automatically to 1 after RedoAfterClustering
                        end
                    end
                end


                %% Get cluster information
                PipelineParams.thisdate = thisdate;
                PipelineParams.SaveDir = fullfile(SaveDir,MiceOpt{midx},thisdate,thisprobe);
                if multidate
                    % Find all recording sessions
                    myKsDir = dir(fullfile(KilosortDir,MiceOpt{midx},thisdate,'**','spike_clusters.npy'));
                    IncludeThese = false(1,numel(myKsDir));

                    for ksid = 1:numel(myKsDir) % Only include the ones with the same SN for the probe
                        tmp = dir(fullfile(myKsDir(ksid).folder,'PreparedData.mat'));
                        if ~isempty(tmp)
                            tmp = load(fullfile(tmp(1).folder,tmp(1).name),'SessionParams');
                            if tmp.SessionParams.AllProbeSN{1} == SN
                                IncludeThese(ksid) = 1;
                            end
                        elseif any(strfind(myKsDir(ksid).folder,thisdate)) && any(strfind(myKsDir(ksid).folder,thisprobe))
                            IncludeThese(ksid) = 1;
                        end

                    end
                    myKsDir = myKsDir(IncludeThese);
                else
                    myKsDir = dir(fullfile(myKsDir,'**','spike_clusters.npy'));
                end
                myKsDir = arrayfun(@(X) X.folder,myKsDir,'UniformOutput',0);
                if numel(myKsDir)>InclNrecordings
                    myKsDir = myKsDir(1:InclNrecordings);
                end

                try
                    [clusinfo, sp, Params]  = LoadPreparedClusInfo(myKsDir,PipelineParams);
                catch ME
                    disp(ME)
                    PipelineParams = ExtractKilosortData(myKsDir,PipelineParams);
                    [clusinfo, sp, Params]  = LoadPreparedClusInfo(myKsDir,PipelineParams);
                end
                % This extracts the parameters within clusinfo and sp
                % struct for further analysis
                ExtractFields({sp,clusinfo})
                Good_IDx = find(Good_ID');
                if isempty(Good_IDx)
                    disp(['No good units for ' MiceOpt{midx} ' ' thisdate ' ' thisprobe ', continue'])
                    continue
                end

                %% Get LFP?
                if UseLFP
                    myLFDir = fullfile(DataDir{DataDir2Use(midx)},MiceOpt{midx},thisdate,'ephys');
                    lfpD = dir(fullfile([myLFDir '*'], '**\*.lf.*bin')); % lf file from spikeGLX specifically
                    if isempty(lfpD)
                        disp('No LFP data found')
                    elseif length(lfpD)~=length(subksdirs)
                        disp('Should be a different amount of probes?')
                        keyboard
                    else
                        lfpD = lfpD(probeid);
                    end

                    if isempty(lfpD)
                        % get AP data
                        lfpD = dir(fullfile([myLFDir '*'], '**\*.ap.*bin')); % lf file from spikeGLX specifically
                        if isempty(lfpD)
                            disp('No LFP data found')
                        elseif length(lfpD)~=length(subksdirs)
                            disp('Should be a different amount of probes?')
                            lfpD = lfpD(end);

                        else
                            lfpD = lfpD(end);
                        end
                    end
                else
                    lfpD = [];
                end


                %% Get Histology output
                GetHistologyOutput      %I created an extra function to have one line of code in the different scripts


                if ~histoflag
                    disp([MiceOpt{midx} ' ' thisdate ' ' thisprobe 'No histology data, skip...'])
                    continue
                end



                %% Plot in atlas space
                try
                    DrawProbeInBrain
                    nInsertionsIncluded = nInsertionsIncluded + 1;
                    nMiceIncluded(midx) = true;

                catch ME
                    disp(ME)
                end
            end
        catch ME
            disp(ME)
        end
    end
    %     end
end

%% Chronic probes: joint fit over the recording days (shared scale, day offsets follow the drift)
% Each day keeps its own alignment, in that day's probe depth. Refitted when a day is new or was
% realigned (no JointFit, or JointFit made with another set of days); curated days are not changed.
for midx = find(strcmp(RecordingType(:)','Chronic') & ~cellfun(@isempty,MiceOpt))
    hits = dir(fullfile(SaveDir,MiceOpt{midx},'**','*_HistoEphysAlignment_Auto.mat'));
    if isempty(hits), continue; end
    sns = strrep({hits.name},'_HistoEphysAlignment_Auto.mat','');
    for sn = unique(sns)
        files = sort(fullfile({hits(strcmp(sns,sn{1})).folder},{hits(strcmp(sns,sn{1})).name}));
        if numel(files) < 2, continue; end
        redo = false;
        for fid = 1:numel(files)
            if ~ismember('AlignmentState',who('-file',files{fid})), continue; end % older alignment: not in the joint fit
            tmp = load(files{fid},'JointFit');
            redo = redo || ~isfield(tmp,'JointFit') || ~isequal(sort(tmp.JointFit.Files(:)),files(:));
        end
        if redo
            fprintf('%s probe %s: joint chronic alignment over %d days\n',MiceOpt{midx},sn{1},numel(files))
            try
                JointChronicAlignment(files);
            catch ME
                warning('MainHistology:JointChronic','%s probe %s: joint chronic alignment failed: %s',MiceOpt{midx},sn{1},ME.message)
            end
        end
    end
end

% Save image
figure(fwireframe)
saveas(gcf,fullfile(SaveDir,['3DProbes2.fig']))
saveas(gcf,fullfile(SaveDir,['3DProbes2.svg']))

set(fwireframe,'Units','normalized','Position',[0 0 1 1])

disp([num2str(nInsertionsIncluded) ' insertions included in ' num2str(sum(nMiceIncluded)) ' mice'])

spinningGIF(fullfile(SaveDir,'ProbeInsertionsAcrossMice.gif'))

%% Manual curation of automated alignments
% Collect all alignment mat files for the mice processed in this run.
% For chronic mice (RecordingType == 'Chronic') the alignment from the first
% session is copied to every subsequent date folder verbatim.  We curate the
% earliest-date copy once and then propagate the result to all later copies.
% For acute / non-chronic mice each file is independent even if the probe SN
% happens to repeat across insertions.

% Build the set of chronic mouse names for the lookup below
chronicMice = MiceOpt(strcmp(RecordingType, 'Chronic'));

% Collect all mat files and tag each with mouse name + SN + whether chronic
allMatFiles  = struct('path',{},'mouse',{},'SN',{},'ischronic',{});
for midx = 1:length(MiceOpt)
    hits = dir(fullfile(SaveDir, MiceOpt{midx}, '**', '*_HistoEphysAlignment_Auto.mat'));
    isChr = ismember(MiceOpt{midx}, chronicMice);
    for fid = 1:numel(hits)
        snStr = strrep(hits(fid).name, '_HistoEphysAlignment_Auto.mat', '');
        entry.path      = fullfile(hits(fid).folder, hits(fid).name);
        entry.mouse     = MiceOpt{midx};
        entry.SN        = snStr;
        entry.ischronic = isChr;
        allMatFiles(end+1) = entry; %#ok<SAGROW>
    end
end

if isempty(allMatFiles)
    disp('No alignment files found — skipping manual curation.')
else
    % Build curation groups:
    %   chronic mice  → one group per (mouse, SN); curate earliest date, propagate to rest
    %   acute mice    → every file is its own independent group
    nFiles    = numel(allMatFiles);
    groupKeys = cell(nFiles, 1);
    for fid = 1:nFiles
        if allMatFiles(fid).ischronic
            groupKeys{fid} = [allMatFiles(fid).mouse '_SN' allMatFiles(fid).SN];
        else
            groupKeys{fid} = allMatFiles(fid).path;  % unique per file
        end
    end
    [uniqueGroups, ~, groupIdx] = unique(groupKeys, 'stable');

    % For each group: sort members by folder (YYYY-MM-DD → alphabetical = chronological)
    % so the canonical file is always the earliest session.
    nGroups        = numel(uniqueGroups);
    canonicalPaths = cell(nGroups, 1);
    linkedPaths    = cell(nGroups, 1);
    for gid = 1:nGroups
        memberIdx = find(groupIdx == gid);
        memberPaths = {allMatFiles(memberIdx).path};
        [~, sortOrd] = sort(memberPaths);
        memberPaths  = memberPaths(sortOrd);
        canonicalPaths{gid} = memberPaths{1};
        linkedPaths{gid}    = memberPaths(2:end);  % copies to propagate to (chronic only)
    end

    % Select groups by the state of their canonical file (CurationMode)
    isCurated = false(nGroups, 1); isFlagged = false(nGroups, 1);
    for gid = 1:nGroups
        try
            tmp = load(canonicalPaths{gid}, 'ManuallyCurated', 'FlaggedForReview');
            isCurated(gid) = isfield(tmp, 'ManuallyCurated') && tmp.ManuallyCurated;
            isFlagged(gid) = isfield(tmp, 'FlaggedForReview') && tmp.FlaggedForReview;
        catch
        end
    end
    switch CurationMode
        case 'all',     needsCuration = true(nGroups, 1);
        case 'flagged', needsCuration = isFlagged;
        otherwise,      needsCuration = ~isCurated;
    end
    % Skip recordings with fewer than MinGoodUnitsCuration good units (Good_ID in the Kilosort
    % folders' PreparedData.mat, as UnitMatch counts them); a chronic probe is skipped only if all
    % its days are below it. Unknown counts (no PreparedData.mat) are not skipped.
    tooFewUnits = false(nGroups, 1);
    for gid = find(needsCuration)'
        members = [canonicalPaths(gid) linkedPaths{gid}];
        nGood = nan(1, numel(members));
        for mi = 1:numel(members)
            parts = strsplit(fileparts(members{mi}), filesep); % ...\Mouse\Date\ProbeX
            pd = dir(fullfile(KilosortDir, parts{end-2}, parts{end-1}, parts{end}, '**', 'PreparedData.mat'));
            if isempty(pd), continue; end
            nGood(mi) = 0;
            for pdi = 1:numel(pd)
                try
                    ci = load(fullfile(pd(pdi).folder, pd(pdi).name), 'clusinfo');
                    nGood(mi) = nGood(mi) + sum(logical(ci.clusinfo.Good_ID));
                catch
                    nGood(mi) = NaN;
                end
            end
        end
        if ~any(isnan(nGood)) && all(nGood < MinGoodUnitsCuration)
            tooFewUnits(gid) = true;
            fprintf('Curation skipped (%s good units < %d): %s\n', strjoin(arrayfun(@num2str, nGood, 'Uni', 0), '/'), ...
                MinGoodUnitsCuration, canonicalPaths{gid})
        end
    end
    toReview = find(needsCuration & ~tooFewUnits);

    if isempty(toReview)
        fprintf('No alignments to review (CurationMode ''%s'').\n', CurationMode)
    else
        fprintf('Starting manual curation (%s): %d alignment(s) to review.\n', CurationMode, numel(toReview))
        for gi = 1:numel(toReview)
            gid        = toReview(gi);
            canonPath  = canonicalPaths{gid};
            linked     = linkedPaths{gid};
            nLinked    = numel(linked);

            state = 'not curated'; if isCurated(gid), state = 'curated'; elseif isFlagged(gid), state = 'flagged'; end
            if nLinked > 0
                fprintf('[%d/%d]  %s  (%s; +%d chronic copy/copies)\n', ...
                    gi, numel(toReview), canonPath, state, nLinked)
            else
                fprintf('[%d/%d]  %s  (%s)\n', gi, numel(toReview), canonPath, state)
            end

            before = load(canonPath, 'CurationDate');
            guiFig = AlignmentCurationGUI(canonPath, fullfile(GithubDir,'allenCCF'), HistoFolder, linked);
            waitfor(guiFig)  % block until GUI is closed before opening the next
            after = load(canonPath, 'CurationDate');
            saved = ~isequal(getfield_or(before,'CurationDate',''), getfield_or(after,'CurationDate',''));

            % Propagate curation result to the other days of a chronic probe. With a joint chronic
            % fit, each day's alignment is in its own probe depth: the curated alignment is shifted by
            % the difference of the days' joint offsets (the drift between them). Older (copied)
            % alignments are copied as they are (their units are placed by AdjustedDepth).
            % Only when saved (Accept/Flag): browsing without changes leaves the copies as they are.
            if nLinked > 0 && saved
                try
                    cur = load(canonPath, 'Depth2Area', ...
                        'ManuallyCurated','FlaggedForReview','CurationNotes','CurationDate','JointFit');
                    % Extract fields with safe fallbacks for pre-existing files
                    ManuallyCurated  = getfield_or(cur, 'ManuallyCurated',  false);
                    FlaggedForReview = getfield_or(cur, 'FlaggedForReview', false);
                    CurationNotes    = getfield_or(cur, 'CurationNotes',    '');
                    CurationDate     = getfield_or(cur, 'CurationDate',     '');
                    for lid = 1:nLinked
                        Depth2Area = cur.Depth2Area;
                        lnk = load(linked{lid}, 'JointFit');
                        if isfield(cur,'JointFit') && isfield(lnk,'JointFit')
                            shift = lnk.JointFit.Offset - cur.JointFit.Offset;
                            Depth2Area.Depth = Depth2Area.Depth + shift;
                            if ismember('BaselineDepth',Depth2Area.Properties.VariableNames)
                                Depth2Area.BaselineDepth = Depth2Area.BaselineDepth + shift;
                            end
                            CurationShiftUm = shift;
                            save(linked{lid}, 'Depth2Area','ManuallyCurated','FlaggedForReview', ...
                                'CurationNotes','CurationDate','CurationShiftUm','-append');
                            fprintf('   propagated to %s (shifted %.0f um)\n', linked{lid}, shift)
                        else
                            save(linked{lid}, 'Depth2Area', ...
                                'ManuallyCurated','FlaggedForReview', ...
                                'CurationNotes','CurationDate', '-append');
                            fprintf('   propagated to %s\n', linked{lid})
                        end
                    end
                catch ME
                    warning('AlignmentCuration:propagateFailed', '%s', ME.message)
                end
            end
        end
        disp('Manual curation complete.')
    end
end

function val = getfield_or(s, field, default)
if isfield(s, field), val = s.(field); else, val = default; end
end



