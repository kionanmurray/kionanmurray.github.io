function vitaltrace_analysis_complete(dataRoot)
% VITALTRACE_ANALYSIS_COMPLETE  Expanded, reproducible EE 503 analysis.
%
% Select the unzipped Wearable_Dataset folder when prompted. This script
% analyzes the second-stage f-series only because its protocol is distinct
% from the earlier S-series. It aligns E4 HR, EDA, ACC, and event tags by
% their UTC timestamps. HR.csv is the E4-derived heart-rate channel; this
% analysis does not claim to analyze raw PPG/BVP pulse waveforms.
%
% Outputs go to <dataRoot>/VitalTrace_Outputs_Complete, preserving outputs
% from the previously successful vitaltrace_analysis.m.
%
% Main outputs:
%   participant_results.csv          one row per expected f-series session
%   condition_summary.csv             n, median, Q1, Q3, and IQR per metric
%   matched_complete_case_results.csv same participants with all 3 measures
%                                     available in all 3 conditions
%   session_qc.csv                    inclusion, missingness, and error log
%   tag_timing_qc.csv                 tag timing relative to each EDA start
%   analysis_notes.txt                methods, limitations, and citation
%   figure1_f01_stress_alignment.png   example UTC-aligned signals and tags
%   figure2_available_case_summary.png available-case distributions by state
%   figure3_matched_complete_cases.png paired data for the common cohort
%   figure4_activity_context.png      movement proxy with HR/EDA changes

if nargin < 1 || isempty(dataRoot)
    dataRoot = uigetdir(pwd, 'Select the unzipped Wearable_Dataset folder');
    if isequal(dataRoot,0), error('No data folder selected.'); end
end
dataRoot = char(dataRoot);
fprintf('Using dataset folder: %s\n', dataRoot);
requiredFolders = {'STRESS','AEROBIC','ANAEROBIC'};
for k = 1:numel(requiredFolders)
    if ~isfolder(fullfile(dataRoot,requiredFolders{k}))
        error('Selected folder must contain STRESS, AEROBIC, and ANAEROBIC. Missing: %s',requiredFolders{k});
    end
end

outDir = fullfile(dataRoot,'VitalTrace_Outputs_Complete');
if ~exist(outDir,'dir'), mkdir(outDir); end
subjects = compose("f%02d",1:18);
states = ["STRESS","AEROBIC","ANAEROBIC"];
metrics = ["HR_delta","EDA_delta","ACC_challenge_gSD","ACC_delta_gSD"];

% f01 STRESS is a synchronization example, not a prerequisite for analysis.
check = struct();
checkOK = false;
checkDir = fullfile(dataRoot,'STRESS','f01');
try
    check.tags = readTags(fullfile(checkDir,'tags.csv'));
    check.HR = readE4(fullfile(checkDir,'HR.csv'));
    check.EDA = readE4(fullfile(checkDir,'EDA.csv'));
    check.ACC = readE4(fullfile(checkDir,'ACC.csv'));
    checkOK = numel(check.tags) >= 3;
    if checkOK
        fprintf('f01 STRESS: EDA starts %s UTC; HR starts %s UTC; HR offset = %.1f s.\n', ...
            string(check.EDA.start),string(check.HR.start),seconds(check.HR.start-check.EDA.start));
        fprintf('f01 first three event tags, minutes from EDA start: %.2f, %.2f, %.2f.\n', ...
            minutes(check.tags(1)-check.EDA.start),minutes(check.tags(2)-check.EDA.start), ...
            minutes(check.tags(3)-check.EDA.start));
    end
catch ME
    fprintf('Synchronization example f01 STRESS unavailable: %s\n',ME.message);
end

% Fixed columns keep missing sessions and exclusions visible in the outputs.
varNames = {'Subject','Condition','SourceFolder','Status','Reason', ...
    'HR_baseline_bpm','HR_challenge_bpm','HR_delta_bpm', ...
    'EDA_baseline_uS','EDA_challenge_uS','EDA_delta_uS', ...
    'ACC_baseline_gSD','ACC_challenge_gSD','ACC_delta_gSD', ...
    'TaskDuration_min','ValidChallengeWindows_HR','ValidChallengeWindows_EDA','ValidChallengeWindows_ACC'};
varTypes = {'string','string','string','string','string', ...
    'double','double','double','double','double','double','double','double','double', ...
    'double','double','double','double'};
R = table('Size',[0 numel(varNames)],'VariableTypes',varTypes,'VariableNames',varNames);
Q = table('Size',[0 7], ...
    'VariableTypes',{'string','string','string','string','string','logical','string'}, ...
    'VariableNames',{'Subject','Condition','SourceFolder','Status','Reason','AnyOutcomeAvailable','ErrorDetails'});
T = table('Size',[0 8], ...
    'VariableTypes',{'string','string','double','double','double','double','double','logical'}, ...
    'VariableNames',{'Subject','Condition','TagCount','Tag1_min_from_EDAStart','Tag2_min_from_EDAStart','Tag3_min_from_EDAStart','TaskDuration_min','TagIntervalsMonotonic'});

for sid = subjects
    for state = states
        % The archive splits f14 STRESS: f14_a has no tags, while f14_b has
        % the tagged segment. We evaluate f14_b and require actual coverage.
        folderName = char(sid);
        if sid == "f14" && state == "STRESS", folderName = 'f14_b'; end
        sessionDir = fullfile(dataRoot,char(state),folderName);
        sourceFolder = string(folderName);
        row = blankResult(sid,state,sourceFolder);
        status = "Missing";
        reason = "No matching second-stage session folder in dataset.";
        errorDetails = "";
        anyOutcome = false;

        if sid == "f07"
            status = "Excluded";
            reason = "Excluded from primary analysis: dataset documentation flags wristband placement/cover interference with the PPG sensor, so pulse/HR is not dependable.";
        elseif ~isfolder(sessionDir)
            % Expected for f14-f18 exercise sessions in the archive.
        else
            try
                tags = readTags(fullfile(sessionDir,'tags.csv'));
                if isempty(tags)
                    status = "Excluded";
                    reason = "No usable event tags; required condition windows cannot be assigned.";
                else
                    [baseWin,challengeWins,taskDuration] = conditionWindows(state,tags);
                    sigHR = readE4(fullfile(sessionDir,'HR.csv'));
                    sigEDA = readE4(fullfile(sessionDir,'EDA.csv'));
                    sigACC = readE4(fullfile(sessionDir,'ACC.csv'));
                    base = featureWindow(sigHR,sigEDA,sigACC,baseWin(1),baseWin(2));
                    challengeParts = cell(size(challengeWins,1),1);
                    for w = 1:size(challengeWins,1)
                        challengeParts{w} = featureWindow(sigHR,sigEDA,sigACC, ...
                            challengeWins(w,1),challengeWins(w,2));
                    end
                    challenge = combineFeatures(challengeParts);
                    row.HR_baseline_bpm = base.HR;
                    row.HR_challenge_bpm = challenge.HR;
                    row.HR_delta_bpm = challenge.HR-base.HR;
                    row.EDA_baseline_uS = base.EDA;
                    row.EDA_challenge_uS = challenge.EDA;
                    row.EDA_delta_uS = challenge.EDA-base.EDA;
                    row.ACC_baseline_gSD = base.ACC_SDg;
                    row.ACC_challenge_gSD = challenge.ACC_SDg;
                    row.ACC_delta_gSD = challenge.ACC_SDg-base.ACC_SDg;
                    row.TaskDuration_min = taskDuration;
                    row.ValidChallengeWindows_HR = challenge.N_HR;
                    row.ValidChallengeWindows_EDA = challenge.N_EDA;
                    row.ValidChallengeWindows_ACC = challenge.N_ACC;
                    anyOutcome = isfinite(row.HR_delta_bpm) || isfinite(row.EDA_delta_uS) || ...
                        isfinite(row.ACC_challenge_gSD);
                    if anyOutcome
                        status = "Included";
                        reason = "At least one baseline-relative physiology or movement outcome met 95% window coverage; metric-specific N is reported.";
                    else
                        status = "Excluded";
                        reason = "No requested outcome met the 95% window coverage criterion.";
                    end
                    if sid == "f14" && state == "STRESS"
                        reason = reason + " f14_a has no tags; f14_b was evaluated as the tagged segment.";
                    end
                    T = [T; makeTagQC(sid,state,tags,sigEDA.start,taskDuration)]; %#ok<AGROW>
                end
            catch ME
                status = "Error";
                reason = "Session could not be processed; excluded from outcome summaries.";
                errorDetails = string(ME.message);
            end
        end
        row.Status = status;
        row.Reason = reason;
        R = [R; row]; %#ok<AGROW>
        Q = [Q; table(sid,state,sourceFolder,status,reason,anyOutcome,errorDetails, ...
            'VariableNames',Q.Properties.VariableNames)]; %#ok<AGROW>
    end
end

% Available-case summaries report valid N separately for every outcome.
S = summarizeConditions(R,states,metrics);
fprintf('\nAvailable-case summaries (metric-specific N):\n');
for i = 1:height(S)
    fprintf('  %-10s %-20s n=%2d median=% .4f IQR=[%.4f, %.4f]\n', ...
        S.Condition(i),S.Metric(i),S.N(i),S.Median(i),S.Q1(i),S.Q3(i));
end

% Matched cohort: same participant has HR, EDA, and ACC available in all states.
common = strings(0,1);
for sid = subjects
    g = R(R.Subject==sid,:);
    if height(g) ~= numel(states), continue; end
    ok = true;
    for state = states
        r = g(g.Condition==state,:);
        if height(r)~=1 || ~all(isfinite([r.HR_delta_bpm,r.EDA_delta_uS,r.ACC_challenge_gSD]))
            ok = false; break;
        end
    end
    if ok, common(end+1,1)=sid; end %#ok<AGROW>
end
matched = R(ismember(R.Subject,common) & R.Status=="Included",:);
fprintf('\nCommon complete-case cohort (%d): %s\n',numel(common),strjoin(common,', '));

writetable(R,fullfile(outDir,'participant_results.csv'));
writetable(S,fullfile(outDir,'condition_summary.csv'));
writetable(matched,fullfile(outDir,'matched_complete_case_results.csv'));
writetable(Q,fullfile(outDir,'session_qc.csv'));
writetable(T,fullfile(outDir,'tag_timing_qc.csv'));
writeAnalysisNotes(fullfile(outDir,'analysis_notes.txt'),numel(common));

plotAvailableSummary(R,states,outDir);
plotMatchedSummary(matched,common,states,outDir);
plotActivityContext(R,states,outDir);
if checkOK, plotF01(check.tags,check.EDA,check.HR,check.ACC,outDir); end

primaryFiles = {'participant_results.csv','condition_summary.csv','session_qc.csv'};
for k=1:numel(primaryFiles)
    d=dir(fullfile(outDir,primaryFiles{k}));
    if isempty(d) || d.bytes==0
        error('Output file is empty or missing: %s. Check MATLAB Drive sync/write access.',primaryFiles{k});
    end
end
fprintf('\nCreated participant, summary, QC, and timing tables plus figures in:\n%s\n',outDir);
fprintf('This is descriptive analysis; it does not classify or diagnose stress.\n');
end

function row = blankResult(sid,state,folder)
row=table(sid,state,folder,"","",nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan, ...
    'VariableNames',{'Subject','Condition','SourceFolder','Status','Reason', ...
    'HR_baseline_bpm','HR_challenge_bpm','HR_delta_bpm', ...
    'EDA_baseline_uS','EDA_challenge_uS','EDA_delta_uS', ...
    'ACC_baseline_gSD','ACC_challenge_gSD','ACC_delta_gSD', ...
    'TaskDuration_min','ValidChallengeWindows_HR','ValidChallengeWindows_EDA','ValidChallengeWindows_ACC'});
end

function [baseWin,challengeWins,taskDuration] = conditionWindows(state,tags)
% Windows use UTC event tags and are half-open [start,end).
switch state
    case "STRESS"
        requireTags(tags,3,state);
        baseWin=[tags(1)-minutes(3),tags(1)];
        challengeWins=[tags(2),tags(3)];
        taskDuration=minutes(tags(3)-tags(2));
    case "AEROBIC"
        requireTags(tags,6,state);
        baseWin=[tags(1)-minutes(6.75),tags(1)-minutes(2.25)];
        challengeWins=[tags(1),tags(6)];
        taskDuration=minutes(tags(6)-tags(1));
    case "ANAEROBIC"
        requireTags(tags,9,state);
        baseWin=[tags(1)-minutes(4.5),tags(1)];
        pairs=[2 3;4 5;6 7;8 9];
        challengeWins=[tags(pairs(:,1)),tags(pairs(:,2))];
        taskDuration=sum(minutes(challengeWins(:,2)-challengeWins(:,1)));
    otherwise
        error('Unknown condition: %s',state);
end
if any(challengeWins(:,2)<=challengeWins(:,1)) || baseWin(2)<=baseWin(1)
    error('Tags are not in increasing order for %s.',state);
end
end

function requireTags(tags,n,state)
if numel(tags)<n
    error('%s requires at least %d usable event tags; found %d.',state,n,numel(tags));
end
end

function tags = readTags(fileName)
if ~isfile(fileName), error('Missing event-tags file: %s',fileName); end
fid=fopen(fileName,'r');
if fid<0, error('Could not open event-tags file: %s',fileName); end
c=onCleanup(@()fclose(fid));
tags=NaT(0,1,'TimeZone','UTC');
while true
    line=fgetl(fid);
    if ~ischar(line), break; end
    line=erase(strtrim(line),char(65279));
    if isempty(line), continue; end
    fields=strsplit(line,',');
    token=strtrim(fields{1});
    try
        tags(end+1,1)=parseUTC(token); %#ok<AGROW>
    catch ME
        % Skip a text header only when it appears before all timestamp rows.
        if isempty(tags), continue; else, rethrow(ME); end
    end
end
clear c
end

function sig = readE4(fileName)
% E4 exports have two metadata records before numeric sample rows. Read the
% first two nonblank lines explicitly to handle blank lines and ACC headers.
if ~isfile(fileName), error('Missing E4 signal file: %s',fileName); end
fid=fopen(fileName,'r');
if fid<0, error('Could not open E4 signal file: %s',fileName); end
c=onCleanup(@()fclose(fid));
metadata=cell(0,1); headerLines=0;
while numel(metadata)<2
    line=fgetl(fid);
    if ~ischar(line), break; end
    headerLines=headerLines+1;
    line=erase(strtrim(line),char(65279));
    if ~isempty(line), metadata{end+1,1}=line; end %#ok<AGROW>
end
clear c
if numel(metadata)<2, error('Signal file has fewer than two nonblank metadata lines: %s',fileName); end
startFields=strsplit(metadata{1},',');
rateFields=strsplit(metadata{2},',');
sig.start=parseUTC(strtrim(startFields{1}));
sig.fs=str2double(strtrim(rateFields{1}));
if ~isfinite(sig.fs) || sig.fs<=0, error('Invalid sample rate in %s.',fileName); end
sig.data=readmatrix(fileName,'FileType','text','NumHeaderLines',headerLines,'Delimiter',',');
if isempty(sig.data), error('No numeric samples in signal file: %s',fileName); end
if size(sig.data,2)>1 && size(sig.data,2)~=3
    sig.data=sig.data(:,1); % HR/EDA are scalar; ACC must have three axes.
end
if contains(fileName,[filesep 'ACC.csv']) && size(sig.data,2)~=3
    error('ACC must contain three axes; found %d columns in %s.',size(sig.data,2),fileName);
end
end

function t = parseUTC(v)
if isdatetime(v)
    t=v;
    t.TimeZone='UTC';
else
    v=string(v);
    formats={'yyyy-MM-dd HH:mm:ss','yyyy-MM-dd HH:mm:ss.SSS','yyyy-MM-dd''T''HH:mm:ss'};
    parsed=false;
    for k=1:numel(formats)
        try
            t=datetime(v,'InputFormat',formats{k},'TimeZone','UTC');
            if ~isnat(t), parsed=true; break; end
        catch
        end
    end
    if ~parsed, error('Unable to parse UTC timestamp: %s',v); end
end
end

function f = featureWindow(hr,eda,acc,a,b)
f=struct('HR',NaN,'EDA',NaN,'ACC_SDg',NaN,'N_HR',0,'N_EDA',0,'N_ACC',0);
[x,ok]=windowSamples(hr,a,b,0.95);
if ok, f.HR=median(x(:,1),'omitnan'); f.N_HR=1; end
[x,ok]=windowSamples(eda,a,b,0.95);
if ok, f.EDA=median(x(:,1),'omitnan'); f.N_EDA=1; end
[x,ok]=windowSamples(acc,a,b,0.95);
if ok
    x=x/64; % E4 ACC is exported in units of 1/64 g.
    nPer=max(1,round(acc.fs));
    nFull=floor(size(x,1)/nPer); mv=nan(nFull,1);
    for k=1:nFull
        w=x((k-1)*nPer+(1:nPer),:);
        mv(k)=sqrt(sum(var(w,1,1)));
    end
    if ~isempty(mv), f.ACC_SDg=median(mv,'omitnan'); f.N_ACC=1; end
end
end

function [x,ok,coverage] = windowSamples(sig,a,b,minCoverage)
if b<=a, x=[]; ok=false; coverage=0; return; end
n=size(sig.data,1);
times=sig.start+seconds((0:n-1)'/sig.fs);
idx=times>=a & times<b;
expected=seconds(b-a)*sig.fs;
if size(sig.data,2)==1, valid=idx & isfinite(sig.data(:,1));
else, valid=idx & all(isfinite(sig.data),2); end
coverage=sum(valid)/expected;
ok=coverage>=minCoverage && any(valid);
if ok, x=sig.data(valid,:); else, x=[]; end
end

function f = combineFeatures(parts)
f=struct('HR',NaN,'EDA',NaN,'ACC_SDg',NaN,'N_HR',0,'N_EDA',0,'N_ACC',0);
fields={'HR','EDA','ACC_SDg'};
for k=1:numel(fields)
    vals=nan(numel(parts),1);
    for j=1:numel(parts), vals(j)=parts{j}.(fields{k}); end
    vals=vals(isfinite(vals));
    if isempty(vals), continue; end
    switch fields{k}
        case 'HR', f.HR=median(vals); f.N_HR=numel(vals);
        case 'EDA', f.EDA=median(vals); f.N_EDA=numel(vals);
        case 'ACC_SDg', f.ACC_SDg=median(vals); f.N_ACC=numel(vals);
    end
end
end

function row = makeTagQC(sid,state,tags,edaStart,taskDuration)
t1=NaN; t2=NaN; t3=NaN;
for k=1:min(numel(tags),3)
    switch k
        case 1, t1=minutes(tags(k)-edaStart);
        case 2, t2=minutes(tags(k)-edaStart);
        case 3, t3=minutes(tags(k)-edaStart);
    end
end
monotonic=all(diff(tags)>=seconds(0));
row=table(sid,state,numel(tags),t1,t2,t3,taskDuration,monotonic, ...
    'VariableNames',{'Subject','Condition','TagCount','Tag1_min_from_EDAStart','Tag2_min_from_EDAStart','Tag3_min_from_EDAStart','TaskDuration_min','TagIntervalsMonotonic'});
end

function S = summarizeConditions(R,states,metrics)
S=table('Size',[0 7],'VariableTypes',{'string','string','double','double','double','double','double'}, ...
    'VariableNames',{'Condition','Metric','N','Median','Q1','Q3','IQR'});
for state=states
    for metric=metrics
        switch metric
            case "HR_delta", x=R.HR_delta_bpm(R.Condition==state);
            case "EDA_delta", x=R.EDA_delta_uS(R.Condition==state);
            case "ACC_challenge_gSD", x=R.ACC_challenge_gSD(R.Condition==state);
            case "ACC_delta_gSD", x=R.ACC_delta_gSD(R.Condition==state);
        end
        x=x(isfinite(x));
        if isempty(x), q=[NaN NaN NaN]; else, q=prctile(x,[25 50 75]); end
        S=[S; table(state,metric,numel(x),q(2),q(1),q(3),q(3)-q(1), ...
            'VariableNames',S.Properties.VariableNames)]; %#ok<AGROW>
    end
end
end

function plotAvailableSummary(R,states,outDir)
labels={'Cognitive task','Aerobic cycling','Anaerobic sprints'};
plotMetrics={'HR_delta_bpm','EDA_delta_uS','ACC_challenge_gSD'};
ylabels={'Change from baseline (bpm)','Change from baseline (\muS)','Challenge movement variability (g)'};
colors=[0.33 0.43 0.67;0.14 0.51 0.47;0.83 0.48 0.16];
fig=figure('Color','w','Position',[80 80 1600 520]);
for m=1:3
    ax=subplot(1,3,m); hold(ax,'on'); styleAxes(ax);
    for j=1:3
        allVals=R.(plotMetrics{m});
        vals=allVals(R.Condition==states(j)); vals=vals(isfinite(vals));
        if isempty(vals), continue; end
        jitter=linspace(-.09,.09,numel(vals))';
        scatter(ax,(j-1)+jitter,vals,28,colors(j,:),'filled','MarkerFaceAlpha',.78);
        q=prctile(vals,[25 50 75]);
        errorbar(ax,j-1,q(2),q(2)-q(1),q(3)-q(2),'kD','MarkerFaceColor','k','CapSize',5,'LineWidth',1.3);
        text(ax,j-1,max(vals)+0.04*max(1,max(vals)-min(vals)),sprintf('n=%d',numel(vals)), ...
            'HorizontalAlignment','center','FontSize',9,'Color',[.2 .2 .2]);
    end
    yline(ax,0,'--','Color',[.45 .45 .45]); xlim(ax,[-.4 2.4]); xticks(ax,0:2);
    xticklabels(ax,labels); ylabel(ax,ylabels{m}); grid(ax,'on'); ax.GridAlpha=.2;
end
sgtitle('Baseline-relative response and movement context (available observations; n varies by measure)','Color','k');
exportgraphics(fig,fullfile(outDir,'figure2_available_case_summary.png'),'Resolution',220,'BackgroundColor','white');
close(fig);
end

function plotMatchedSummary(R,common,states,outDir)
if isempty(common), return; end
labels={'Cognitive task','Aerobic cycling','Anaerobic sprints'};
metrics={'HR_delta_bpm','EDA_delta_uS','ACC_challenge_gSD'};
ylabels={'Change from baseline (bpm)','Change from baseline (\muS)','Challenge movement variability (g)'};
colors=[0.33 0.43 0.67;0.14 0.51 0.47;0.83 0.48 0.16];
fig=figure('Color','w','Position',[80 80 1600 520]);
for m=1:3
    ax=subplot(1,3,m); hold(ax,'on'); styleAxes(ax);
    vals=nan(numel(common),3);
    for i=1:numel(common)
        for j=1:3
            r=R(R.Subject==common(i) & R.Condition==states(j),:);
            if height(r)==1, vals(i,j)=r.(metrics{m}); end
        end
    end
    for i=1:size(vals,1), plot(ax,0:2,vals(i,:),'-','Color',[.75 .77 .79],'LineWidth',.7); end
    for j=1:3
        scatter(ax,(j-1)+linspace(-.04,.04,size(vals,1))',vals(:,j),30,colors(j,:),'filled','MarkerFaceAlpha',.85);
        q=prctile(vals(:,j),[25 50 75]);
        errorbar(ax,j-1,q(2),q(2)-q(1),q(3)-q(2),'kD','MarkerFaceColor','k','CapSize',5,'LineWidth',1.3);
    end
    yline(ax,0,'--','Color',[.45 .45 .45]); xlim(ax,[-.35 2.35]); xticks(ax,0:2);
    xticklabels(ax,labels); ylabel(ax,ylabels{m}); grid(ax,'on'); ax.GridAlpha=.2;
end
sgtitle(sprintf('Within-participant comparisons (same complete-case cohort, n=%d)',numel(common)),'Color','k');
exportgraphics(fig,fullfile(outDir,'figure3_matched_complete_cases.png'),'Resolution',220,'BackgroundColor','white');
close(fig);
end

function plotActivityContext(R,states,outDir)
labels={'Cognitive task','Aerobic cycling','Anaerobic sprints'};
colors=[0.33 0.43 0.67;0.14 0.51 0.47;0.83 0.48 0.16];
fig=figure('Color','w','Position',[100 100 1100 480]);
metricFields={'HR_delta_bpm','EDA_delta_uS'};
ylabels={'Baseline-relative HR change (bpm)','Baseline-relative EDA change (\muS)'};
for m=1:2
    ax=subplot(1,2,m); hold(ax,'on'); styleAxes(ax);
    for j=1:3
        rows=R(R.Condition==states(j),:);
        y=rows.(metricFields{m});
        good=isfinite(rows.ACC_challenge_gSD) & isfinite(y);
        scatter(ax,rows.ACC_challenge_gSD(good),y(good),36,colors(j,:), ...
            'filled','MarkerFaceAlpha',.78,'DisplayName',labels{j});
    end
    xlabel(ax,'Challenge movement variability (g; proxy)'); ylabel(ax,ylabels{m});
    grid(ax,'on'); ax.GridAlpha=.2;
    if m==2, legend(ax,'Location','best'); end
end
sgtitle('Movement context and physiological changes (descriptive; no causal inference)','Color','k');
exportgraphics(fig,fullfile(outDir,'figure4_activity_context.png'),'Resolution',220,'BackgroundColor','white');
close(fig);
end

function plotF01(tags,eda,hr,acc,outDir)
eda0=eda.start;
baseEnd=minutes(tags(1)-eda0); taskStart=minutes(tags(2)-eda0); taskEnd=minutes(tags(3)-eda0);
lo=baseEnd-3.4; hi=taskEnd+0.7;
th=minutes(hr.start-eda0)+(0:size(hr.data,1)-1)'/hr.fs/60;
te=(0:size(eda.data,1)-1)'/eda.fs/60;
ta=minutes(acc.start-eda0)+(0:size(acc.data,1)-1)'/acc.fs/60;
fig=figure('Color','w','Position',[100 100 1200 820]);
ax1=subplot(3,1,1); styleAxes(ax1); plot(th,hr.data(:,1),'Color',[.15 .34 .66]); ylabel('E4 HR (bpm)'); xlim([lo hi]);
ax2=subplot(3,1,2); styleAxes(ax2); plot(te,eda.data(:,1),'Color',[.07 .53 .40]); ylabel('EDA (\muS)'); xlim([lo hi]);
% One-second variability of 3-axis ACC after conversion from raw 1/64-g units.
segStart=max(1,ceil((lo*60-minutes(acc.start-eda0))*acc.fs)+1);
segEnd=min(size(acc.data,1),floor((hi*60-minutes(acc.start-eda0))*acc.fs));
if segEnd<segStart, close(fig); return; end
x=acc.data(segStart:segEnd,:)/64; nPer=max(1,round(acc.fs)); nFull=floor(size(x,1)/nPer); mv=nan(nFull,1); tm=nan(nFull,1);
for k=1:nFull
    ix=(k-1)*nPer+(1:nPer); mv(k)=sqrt(sum(var(x(ix,:),1,1)));
    tm(k)=ta(segStart+ix(1)-1);
end
ax3=subplot(3,1,3); styleAxes(ax3); plot(tm,mv,'Color',[.78 .37 .06]); ylabel('ACC variability (g)'); xlabel('Minutes from EDA-file start'); xlim([lo hi]);
for ax=[ax1 ax2 ax3]
    xline(ax,baseEnd,'--k','Baseline end');
    xline(ax,taskStart,'--r','Tagged task start');
    xline(ax,taskEnd,':r','Tagged task end');
end
linkaxes([ax1 ax2 ax3],'x');
sgtitle('f01 STRESS: UTC-aligned E4 channels and event tags','Color','k');
exportgraphics(fig,fullfile(outDir,'figure1_f01_stress_alignment.png'),'Resolution',220,'BackgroundColor','white');
close(fig);
end

function styleAxes(ax)
set(ax,'Color','w','XColor','k','YColor','k','GridColor',[.78 .78 .78], ...
    'FontSize',10,'TickLabelInterpreter','none');
end

function writeAnalysisNotes(fileName,nMatched)
fid=fopen(fileName,'w');
if fid<0, warning('Could not write analysis_notes.txt.'); return; end
c=onCleanup(@()fclose(fid));
fprintf(fid,'VitalTrace expanded analysis: method and interpretation notes\n\n');
fprintf(fid,'DATASET SCOPE\n');
fprintf(fid,'This analysis uses second-stage f-series sessions only. The S-series is not pooled because the study used a different protocol stage. Expected IDs are f01-f18. f07 is excluded from the primary analysis because dataset documentation flags wristband placement/cover interference affecting PPG. f14 stress is represented by the tagged f14_b segment; f14_a has no event tags. f14-f18 have no exercise session folders in this archive and therefore do not enter those condition estimates. session_qc.csv records missing, excluded, and failed sessions.\n\n');
fprintf(fid,'WINDOWS AND FEATURES\n');
fprintf(fid,'All timestamps are treated as UTC. Each E4 channel is aligned independently using its own start time and sample rate. Intervals are half-open [start,end). STRESS baseline is the 3 min before tag 1; cognitive challenge is tag 2 to tag 3. AEROBIC baseline is 4.5 min before the 2.25 min warm-up; challenge is tag 1 to tag 6. ANAEROBIC baseline is 4.5 min before tag 1; challenge is the median across sprint windows tag pairs 2-3, 4-5, 6-7, and 8-9. Task durations are reported in the CSV tables.\n');
fprintf(fid,'HR and EDA features are medians within each interval. Delta is challenge median minus baseline median. HR.csv is the E4-derived heart-rate estimate; raw BVP/PPG morphology is not analyzed. E4 ACC values are converted from 1/64 g to g. Movement context is the median within-window one-second sqrt(var(ax)+var(ay)+var(az)); ACC_delta_gSD is challenge minus baseline. This is a movement-variability proxy, not a calibrated activity classifier.\n');
fprintf(fid,'A feature is accepted only when at least 95%% of expected samples are present and finite. ANAEROBIC features use the median of valid sprint-window summaries; the number of valid challenge windows per signal is reported (the ANAEROBIC windows are the sprint intervals). No data-driven outlier deletion is applied.\n\n');
fprintf(fid,'STATISTICS AND INTERPRETATION\n');
fprintf(fid,'condition_summary.csv reports metric-specific n, median, quartiles, and IQR for available sessions. matched_complete_case_results.csv and figure3 use the same participants with finite HR delta, EDA delta, and challenge ACC in all three conditions (current n=%d). The analysis is descriptive; it does not test causality, infer an emotional state, diagnose a condition, or establish a validated stress detector.\n\n',nMatched);
fprintf(fid,'LIMITATIONS\n');
fprintf(fid,'This is secondary analysis of Empatica E4 recordings, not a test of the proposed Arduino-based hardware. HR.csv is device-derived HR rather than raw PPG, and the wrist-worn EDA/ACC placements and conditions may not match the proposed sensor configuration. Activity, posture, temperature, electrode contact, and individual baselines can affect signals. The STRESS task duration is reported as recorded from event tags; if it differs from nominal protocol timing, describe that mismatch rather than changing tag windows.\n\n');
fprintf(fid,'DATASET CITATION\n');
fprintf(fid,'Hongn A, Bosch F, Prado LE, Ferrández JM, Bonomini MP. Wearable Physiological Signals under Acute Stress and Exercise Conditions. Scientific Data. 2025;12(1). doi:10.1038/s41597-025-04845-9. Dataset: Hongn A, Bosch F, Prado L, Bonomini P. Wearable Device Dataset from Induced Stress and Structured Exercise Sessions, version 1.0.1. PhysioNet; 2025. doi:10.13026/he0v-tf17.\n');
clear c
end
