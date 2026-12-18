%% ME 580 LVAD MATLAB Extra Credit
% Two-element Windkessel comparison using prescribed native and LVAD flows.
% Assumption: LVAD flow is added to fixed native-heart flow; this is a
% simplified model, not a validated pump-speed or clinical model.
clear; clc; close all;
HR=75; SV=70; Ts=0.30; R=1.0; C=1.5; Pv=0;
dt=0.001; duration=20; t=0:dt:duration; T=60/HR;
Qbar=2000/60; ampFrac=0.50; f=HR/60; tPeak=Ts/2;
meanNative=HR*SV/60; Qpeak=pi*SV/(2*Ts);
phase=mod(t,T); Qheart=zeros(size(t)); systole=phase<Ts;
Qheart(systole)=Qpeak*sin(pi*phase(systole)/Ts);
Qnone=zeros(size(t)); Qconstant=Qbar*ones(size(t));
Qmod=Qbar+ampFrac*Qbar*cos(2*pi*f*(t-tPeak));
QLVAD=[Qnone;Qconstant;Qmod]; names={'No LVAD';'Constant LVAD';'Modulated LVAD'};
meanLVAD=[0;Qbar;Qbar]; Qtotal=zeros(3,numel(t)); P=zeros(3,numel(t)); Qp=zeros(3,numel(t));
for k=1:3
 Qtotal(k,:)=Qheart+QLVAD(k,:);
 P(k,1)=Pv+R*(meanNative+meanLVAD(k));
 for i=1:numel(t)-1
  P(k,i+1)=P(k,i)+dt*(Qtotal(k,i)-(P(k,i)-Pv)/R)/C;
 end
 Qp(k,:)=(P(k,:)-Pv)/R;
end
startTime=duration-5*T; win=t>=startTime & t<duration;
MAP=zeros(3,1); SBP=MAP; DBP=MAP; PP=MAP; PI=MAP;
meanNativeCase=MAP; meanLVADCase=MAP; meanTotal=MAP;
for k=1:3
 pw=P(k,win); qpw=Qp(k,win);
 MAP(k)=mean(pw); SBP(k)=max(pw); DBP(k)=min(pw); PP(k)=SBP(k)-DBP(k);
 PI(k)=(max(qpw)-min(qpw))/mean(qpw);
 meanNativeCase(k)=mean(Qheart(win)); meanLVADCase(k)=mean(QLVAD(k,win));
 meanTotal(k)=mean(Qtotal(k,win));
end
results=table(names,MAP,SBP,DBP,PP,PI,meanNativeCase,meanLVADCase,meanTotal,...
 'VariableNames',{'Case','MAP_mmHg','SBP_mmHg','DBP_mmHg','PP_mmHg','PI',...
 'MeanNativeFlow_mL_s','MeanLVADFlow_mL_s','MeanTotalFlow_mL_s'});
disp(results);
% Sensitivity: compliance and LVAD modulation amplitude
Cs=[0.75 1.5 3.0]; amps=[0 0.25 0.5 0.75]; S=[];
for ic=1:numel(Cs)
 for ia=1:numel(amps)
  c=Cs(ic); a=amps(ia); ql=Qbar+a*Qbar*cos(2*pi*f*(t-tPeak)); qt=Qheart+ql;
  pt=zeros(size(t)); pt(1)=R*(meanNative+Qbar);
  for i=1:numel(t)-1, pt(i+1)=pt(i)+dt*(qt(i)-pt(i)/R)/c; end
  pw=pt(win); qpw=pw/R;
  S(end+1,:)=[c a mean(pw) max(pw)-min(pw) (max(qpw)-min(qpw))/mean(qpw)]; %#ok<SAGROW>
 end
end
sensitivity=array2table(S,'VariableNames',{'C_mL_mmHg','AmplitudeFraction','MAP_mmHg','PP_mmHg','PI'});
% Final-five-cycle volume conservation check
bal=zeros(3,3); bm=t>=startTime & t<=duration;
for k=1:3, bal(k,:)=[trapz(t(bm),Qtotal(k,bm)) trapz(t(bm),Qp(k,bm)) 0]; bal(k,3)=bal(k,1)-bal(k,2); end
balance=table(names,bal(:,1),bal(:,2),bal(:,3),'VariableNames',{'Case','InflowVolume_mL','PeripheralOutflow_mL','Difference_mL'});
% Half-sine stroke-volume check; MAP expected from mean flow and resistance
svcheck=trapz(t(t<=T),Qheart(t<=T)); expectedMAP=R*meanNative;
fprintf('Expected baseline MAP %.3f mmHg; computed %.3f mmHg\n',expectedMAP,MAP(1));
fprintf('Half-sine volume %.4f mL; prescribed SV %.2f mL\n',svcheck,SV);
% Save outputs beside the script
outDir=fullfile(fileparts(mfilename('fullpath')),'generated_results');
if ~exist(outDir,'dir'), mkdir(outDir); end
writetable(results,fullfile(outDir,'results_table.csv'));
writetable(sensitivity,fullfile(outDir,'sensitivity_table.csv'));
writetable(balance,fullfile(outDir,'volume_balance.csv'));

% Save baseline mean-pressure and stroke-volume verification
baselineCheck=table(T,meanNative,expectedMAP,MAP(1),MAP(1)-expectedMAP,...
    svcheck,SV,'VariableNames',{'Period_s','MeanNativeFlow_mL_s',...
    'ExpectedMAP_mmHg','SimulatedMAP_mmHg','MAPError_mmHg',...
    'IntegratedStrokeVolume_mL','PrescribedStrokeVolume_mL'});
writetable(baselineCheck,fullfile(outDir,'baseline_check.csv'));

% Sensitivity figure: pulse pressure and peripheral-flow pulsatility
colors=[0.10 0.42 0.72;0.85 0.33 0.10;0.93 0.69 0.13];
figure('Color','w'); tiledlayout(1,2);
nexttile; hold on;
for ic=1:numel(Cs)
    rows=S(:,1)==Cs(ic); sub=S(rows,:);
    [aSorted,order]=sort(sub(:,2)); sub=sub(order,:);
    plot(100*aSorted,sub(:,4),'o-','Color',colors(ic,:),...
        'DisplayName',sprintf('C = %.2g mL/mmHg',Cs(ic)));
end
xlabel('Modulation amplitude (% of mean LVAD flow)');
ylabel('Pulse pressure (mmHg)'); title('Pulse pressure');
grid on; legend('Location','best');
nexttile; hold on;
for ic=1:numel(Cs)
    rows=S(:,1)==Cs(ic); sub=S(rows,:);
    [aSorted,order]=sort(sub(:,2)); sub=sub(order,:);
    plot(100*aSorted,sub(:,5),'o-','Color',colors(ic,:),...
        'DisplayName',sprintf('C = %.2g mL/mmHg',Cs(ic)));
end
xlabel('Modulation amplitude (% of mean LVAD flow)');
ylabel('Pulsatility index'); title('Peripheral-flow pulsatility');
grid on; legend('Location','best');
exportgraphics(gcf,fullfile(outDir,'sensitivity_analysis.png'),'Resolution',300);

% Time-step convergence comparison at dt and dt/2
stepSizes=[dt dt/2]; convergence=zeros(2*3,5); row=1;
for stepIndex=1:numel(stepSizes)
    dts=stepSizes(stepIndex); ts=0:dts:duration;
    phaseStep=mod(ts,T); qh=zeros(size(ts)); systoleStep=phaseStep<Ts;
    qh(systoleStep)=Qpeak*sin(pi*phaseStep(systoleStep)/Ts);
    ql=[zeros(size(ts)); Qbar*ones(size(ts)); ...
        Qbar+ampFrac*Qbar*cos(2*pi*f*(ts-tPeak))];
    winStep=ts>=startTime & ts<duration;
    for k=1:3
        qt=qh+ql(k,:); ps=zeros(size(ts));
        ps(1)=Pv+R*(meanNative+meanLVAD(k));
        for i=1:numel(ts)-1
            ps(i+1)=ps(i)+dts*(qt(i)-(ps(i)-Pv)/R)/C;
        end
        qper=(ps-Pv)/R; pw=ps(winStep); qpw=qper(winStep);
        mapStep=mean(pw); ppStep=max(pw)-min(pw);
        piStep=(max(qpw)-min(qpw))/mean(qpw);
        convergence(row,:)=[dts k mapStep ppStep piStep]; row=row+1;
    end
end
convergenceTable=array2table(convergence,'VariableNames',...
    {'dt_s','CaseNumber','MAP_mmHg','PP_mmHg','PI'});
writetable(convergenceTable,fullfile(outDir,'time_step_convergence.csv'));

% Main comparison figure: all three conditions use shared axes
figure('Color','w'); tiledlayout(3,1);
nexttile; plot(t(win),Qtotal(1,win),'Color',colors(1,:)); hold on;
plot(t(win),Qtotal(2,win),'Color',colors(2,:));
plot(t(win),Qtotal(3,win),'Color',colors(3,:));
ylabel('Total inflow (mL/s)'); legend(names); grid on;
nexttile; plot(t(win),P(1,win),'Color',colors(1,:)); hold on;
plot(t(win),P(2,win),'Color',colors(2,:));
plot(t(win),P(3,win),'Color',colors(3,:));
ylabel('Pressure (mmHg)'); grid on;
nexttile; plot(t(win),Qp(1,win),'Color',colors(1,:)); hold on;
plot(t(win),Qp(2,win),'Color',colors(2,:));
plot(t(win),Qp(3,win),'Color',colors(3,:));
ylabel('Peripheral flow (mL/s)'); xlabel('Time (s)'); grid on;
exportgraphics(gcf,fullfile(outDir,'LVAD_comparison.png'),'Resolution',300);
