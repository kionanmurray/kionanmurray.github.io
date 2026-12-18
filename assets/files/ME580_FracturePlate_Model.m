%% ME 580 Group Project: Direction-aware compliant fracture plate
% One-dimensional, linear-elastic axial load-sharing model.
% Bone path and plate are parallel between the same endpoints: both have
% the same span L and end-to-end displacement. The input geometry and
% plate designs are idealized literature/course examples, not a clinical
% device recommendation.
%
% References for inputs/context:
% - ME 580 Bone Biomechanics lecture/course materials: directional bone E.
% - Dong XN, Guo XE (2004), J Biomech 37:1281-1287, doi:10.1016/
%   j.jbiomech.2003.12.011 (transversely isotropic cortical bone).
% - Foux A, Uhthoff HK, Black RC (1993), Acta Orthop Scand 64:345-353,
%   doi:10.3109/17453679308993642 (plate geometries/axial rigidity table).
% - Li J et al. (2018), doi:10.1177/2280800017750357 (fracture stiffness
%   during healing; used only to motivate the alpha sensitivity range).

clear; clc; close all;

%% Bone material properties (course bone-biomechanics material)
% Use MPa, mm, N so stiffness is reported in N/mm.
E_long_MPa = 17e3;       % along osteons, 17 GPa
E_trans_MPa = 11.5e3;    % transverse to osteons, 11.5 GPa

%% Shared reference geometry
boneDiameter_mm = 10;                  % idealized 1-cm-diameter bone cylinder
A_bone_mm2 = pi*(boneDiameter_mm/2)^2;
L_mm = 72;                             % same modeled span for plate and bone

%% Published plate axial properties
% Plate modulus and axial cross-sectional area are converted to Kp=E*A/L.
% The cited source reports three plate designs of 72-mm length. The values
% represent axial rigidity; they are not whole-construct test stiffnesses.
plateName = ["Compliant: 1/3 tubular stainless steel"; ...
             "Intermediate: railed titanium alloy"; ...
             "Higher stiffness: railed stainless steel"];
E_plate_MPa = [210e3; 110e3; 210e3];
A_plate_mm2 = [13.7; 34.6; 34.6];

K_plate_N_per_mm = E_plate_MPa .* A_plate_mm2 ./ L_mm;

%% Bone-path stiffness: intact orientations
K_bone_intact_N_per_mm = [E_long_MPa; E_trans_MPa] .* A_bone_mm2 ./ L_mm;
directionName = ["Longitudinal"; "Transverse"];

%% Healing/fractured effective-stiffness sensitivity
% alpha scales the intact effective axial stiffness of the bone path.
% It is an illustrative, literature-informed model parameter, not a direct
% cortical-bone modulus or patient-specific healing value.
alphaCases = [1.00, 0.10, 0.50, 0.95];
alphaLabel = ["Intact", "Early healing sensitivity", ...
              "Intermediate healing sensitivity", "Late healing sensitivity"];
alphaForMainPlots = 0.50;

%% Verify hand-check example and print core inputs
K_bone_long = K_bone_intact_N_per_mm(1);
K_bone_trans = K_bone_intact_N_per_mm(2);
K_plate_compliant = K_plate_N_per_mm(1);

q = E_trans_MPa/E_long_MPa;
handBoneShare = K_bone_long/(K_bone_long + K_plate_compliant);
handPlateShare = K_plate_compliant/(K_bone_long + K_plate_compliant);

fprintf('--- Model inputs ---\n');
fprintf('Bone area: %.2f mm^2; shared span: %.1f mm\n', A_bone_mm2, L_mm);
fprintf('Intact longitudinal bone stiffness: %.2f N/mm\n', K_bone_long);
fprintf('Intact transverse bone stiffness: %.2f N/mm\n', K_bone_trans);
fprintf('E_trans/E_long: %.4f\n', q);
fprintf('\n--- Hand-check: intact longitudinal bone + compliant plate ---\n');
fprintf('Compliant plate stiffness: %.2f N/mm\n', K_plate_compliant);
fprintf('Bone load fraction (= relative bone strain): %.4f (%.2f%%)\n', ...
        handBoneShare, 100*handBoneShare);
fprintf('Plate load fraction: %.4f (%.2f%%)\n', ...
        handPlateShare, 100*handPlateShare);
fprintf('Load fractions sum: %.4f\n', handBoneShare + handPlateShare);

% Limiting-case checks required by the project instructions.
noPlateBoneShare = K_bone_long/(K_bone_long + 0);
noPlatePlateShare = 0/(K_bone_long + 0);
veryStiffKp_N_per_mm = 1e9;
veryStiffBoneShare = K_bone_long/(K_bone_long + veryStiffKp_N_per_mm);
veryStiffPlateShare = veryStiffKp_N_per_mm/(K_bone_long + veryStiffKp_N_per_mm);
fprintf('\n--- Limiting-case checks (intact longitudinal bone) ---\n');
fprintf('No plate: bone %.4f, plate %.4f\n', ...
        noPlateBoneShare, noPlatePlateShare);
fprintf('Very stiff plate (Kp=%.1e N/mm): bone %.6f, plate %.6f\n', ...
        veryStiffKp_N_per_mm, veryStiffBoneShare, veryStiffPlateShare);

%% Main design comparison: intact and representative healing case
% Use no plate plus all three plate designs. The same plate stiffnesses are
% applied to both material directions and both bone states.
Kx = [0; K_plate_N_per_mm];
caseKbone = [K_bone_intact_N_per_mm(1), ...
             K_bone_intact_N_per_mm(2), ...
             alphaForMainPlots*K_bone_intact_N_per_mm(1), ...
             alphaForMainPlots*K_bone_intact_N_per_mm(2)];
caseName = ["Intact, longitudinal"; ...
            "Intact, transverse"; ...
            "Healing (alpha=0.50), longitudinal"; ...
            "Healing (alpha=0.50), transverse"];

boneFractionMain = zeros(length(Kx), length(caseKbone));
plateFractionMain = zeros(length(Kx), length(caseKbone));
relativeStrainMain = zeros(length(Kx), length(caseKbone));

for c = 1:length(caseKbone)
    for p = 1:length(Kx)
        boneFractionMain(p,c) = caseKbone(c)/(caseKbone(c) + Kx(p));
        plateFractionMain(p,c) = Kx(p)/(caseKbone(c) + Kx(p));
        % For parallel paths with common displacement, strain ratio equals
        % the bone load fraction: epsilon_b/epsilon_b0 = Kb/(Kb+Kp).
        relativeStrainMain(p,c) = boneFractionMain(p,c);
    end
end

figMain = figure('Color','w','Name','ME 580 plate stiffness comparison', ...
    'Units','pixels','Position',[100 100 1400 620]);
layoutMain = tiledlayout(figMain,1,2,'TileSpacing','compact','Padding','compact');
colors = [0.0000 0.4470 0.7410; 0.8500 0.3250 0.0980; ...
          0.4940 0.1840 0.5560; 0.3010 0.5450 0.2000];

ax1 = nexttile(layoutMain);
hold(ax1,'on');
for c = 1:length(caseKbone)
    plot(ax1,Kx,100*plateFractionMain(:,c),'-o', ...
        'Color',colors(c,:),'LineWidth',2,'MarkerSize',6);
end
grid(ax1,'on'); ylim(ax1,[0 100]);
set(ax1,'Color','w','XColor','k','YColor','k','FontSize',11, ...
    'GridColor',[0.75 0.75 0.75],'LineWidth',1);
xlabel(ax1,'Axial plate stiffness, K_p (N/mm)','Color','k');
ylabel(ax1,'Applied load carried by plate (%)','Color','k');
title(ax1,'Plate load share','Color','k');
legend(ax1,caseName,'Location','southoutside','NumColumns',2, ...
    'Color','w','TextColor','k','EdgeColor',[0.4 0.4 0.4],'FontSize',9);

ax2 = nexttile(layoutMain);
hold(ax2,'on');
for c = 1:length(caseKbone)
    plot(ax2,Kx,relativeStrainMain(:,c),'-o', ...
        'Color',colors(c,:),'LineWidth',2,'MarkerSize',6);
end
grid(ax2,'on'); ylim(ax2,[0 1]);
set(ax2,'Color','w','XColor','k','YColor','k','FontSize',11, ...
    'GridColor',[0.75 0.75 0.75],'LineWidth',1);
xlabel(ax2,'Axial plate stiffness, K_p (N/mm)','Color','k');
ylabel(ax2,'Bone strain / unplated bone strain','Color','k');
title(ax2,'Relative bone strain','Color','k');
legend(ax2,caseName,'Location','southoutside','NumColumns',2, ...
    'Color','w','TextColor','k','EdgeColor',[0.4 0.4 0.4],'FontSize',9);
print(figMain,'ME580_FracturePlate_MainResults.png','-dpng','-r300');

%% Extension: vary healing stiffness for one fixed plate design
% The intermediate titanium plate is held fixed while alpha varies.
alphaSweep = linspace(0.10,0.95,100);
selectedPlateIndex = 2;
KpSelected = K_plate_N_per_mm(selectedPlateIndex);

boneFractionHealing = zeros(length(alphaSweep),2);
for d = 1:2
    for a = 1:length(alphaSweep)
        Kb = alphaSweep(a)*K_bone_intact_N_per_mm(d);
        boneFractionHealing(a,d) = Kb/(Kb + KpSelected);
    end
end

figSensitivity = figure('Color','w','Name','Healing stiffness sensitivity', ...
    'Units','pixels','Position',[100 100 1000 650]);
ax3 = axes(figSensitivity);
plot(ax3,alphaSweep,100*boneFractionHealing(:,1),'LineWidth',2.2, ...
    'Color',colors(1,:)); hold(ax3,'on');
plot(ax3,alphaSweep,100*boneFractionHealing(:,2),'LineWidth',2.2, ...
    'Color',colors(2,:));
grid(ax3,'on'); ylim(ax3,[0 100]);
set(ax3,'Color','w','XColor','k','YColor','k','FontSize',11, ...
    'GridColor',[0.75 0.75 0.75],'LineWidth',1);
xlabel(ax3,'Effective healing stiffness, alpha (fraction of intact path stiffness)','Color','k');
ylabel(ax3,'Applied load carried by bone (%)','Color','k');
title(ax3,'Healing-stiffness sensitivity at fixed titanium plate stiffness','Color','k');
legend(ax3,'Longitudinal bone','Transverse bone','Location','northwest', ...
    'Color','w','TextColor','k','EdgeColor',[0.4 0.4 0.4]);
print(figSensitivity,'ME580_FracturePlate_HealingSensitivity.png','-dpng','-r300');

%% Export a reproducible results table
K_plate_all_N_per_mm = [0; K_plate_N_per_mm];
plateNameAll = ["No plate"; plateName];
rows = length(alphaCases)*2*length(K_plate_all_N_per_mm);
stateOut = strings(rows,1);
directionOut = strings(rows,1);
alphaOut = zeros(rows,1);
plateOut = strings(rows,1);
KboneOut = zeros(rows,1);
KplateOut = zeros(rows,1);
boneShareOut = zeros(rows,1);
plateShareOut = zeros(rows,1);
relativeStrainOut = zeros(rows,1);

r = 0;
for a = 1:length(alphaCases)
    for d = 1:2
        for p = 1:length(K_plate_all_N_per_mm)
            r = r + 1;
            alpha = alphaCases(a);
            Kb = alpha*K_bone_intact_N_per_mm(d);
            Kp = K_plate_all_N_per_mm(p);
            boneShare = Kb/(Kb + Kp);
            plateShare = Kp/(Kb + Kp);

            if alpha == 1
                stateOut(r) = "Intact";
            else
                stateOut(r) = alphaLabel(a);
            end
            directionOut(r) = directionName(d);
            alphaOut(r) = alpha;
            plateOut(r) = plateNameAll(p);
            KboneOut(r) = Kb;
            KplateOut(r) = Kp;
            boneShareOut(r) = boneShare;
            plateShareOut(r) = plateShare;
            relativeStrainOut(r) = boneShare;
        end
    end
end

results = table(stateOut,directionOut,alphaOut,plateOut,KboneOut,KplateOut, ...
    boneShareOut,plateShareOut,relativeStrainOut, ...
    'VariableNames', {'BoneState','Direction','Alpha','PlateDesign', ...
    'BonePathStiffness_N_per_mm','PlateStiffness_N_per_mm', ...
    'BoneLoadFraction','PlateLoadFraction','RelativeBoneStrain'});
writetable(results,'ME580_FracturePlate_Results.csv');

fprintf('\nSaved results table: ME580_FracturePlate_Results.csv\n');
fprintf('Saved figures: ME580_FracturePlate_MainResults.png and ME580_FracturePlate_HealingSensitivity.png\n');
