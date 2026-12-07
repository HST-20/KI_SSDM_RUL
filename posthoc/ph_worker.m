function ph_worker(collect)
% Farm worker (collect=false) or final collector (collect=true) of the
% post-hoc refits R1-R3 (POSTHOC_PLAN.md). Each call claims open cells.
if nargin<1,collect=false;end
addpath('C:\Users\harit\Desktop\DSSM_RUL\MSSP_Revision\posthoc\code');
runs='C:\Users\harit\Desktop\FD_ALT_DATA\Vibration Data\runs';
base=struct('v19Farm',~collect,'studyCSkipSelftest',true,'parallelMode','off','startParallelPool',false, ...
 'v19PlanSHA256','1a1d54a1b7095f4297390e4db266147f54f7927ad41c7ef31655600c293b3e9d','v19ConfirmSeed',438129825);
zr=struct('fatigue_matched',0,'fatigue_discrepancy',0,'fatigue_emission_mismatch',0,'fatigue_combined_mismatch',0, ...
 'fatigue_weak_gap',0,'fatigue_load_exponent',0,'mech_wear_preload',19,'mech_thermal_transient',38);
J={};
o=base;o.studyCRunDir=fullfile(runs,'posthoc_B1_competing_robust');o.scenarioReplicates=zr;o.posthocFatigueFrailtyUpperSD=1;
o.competingStarts=[-1 0 1 2 3];o.posthocAcceptUnconverged=true;o.posthocKIOnly=true;J(end+1,:)={'bench_confirm',o};
o2=o;o2.studyCRunDir=fullfile(runs,'posthoc_B2_usage_clocks');o2.posthocUsageClocks=true;o2.posthocForceCompeting=true;J(end+1,:)={'bench_confirm',o2};
cs={'B3a_noise2',struct('posthocNoise',true,'posthocNoiseScale',2); ...
    'B3b_noise4',struct('posthocNoise',true,'posthocNoiseScale',4); ...
    'B3c_corr08',struct('posthocNoise',true,'posthocChannelCorrelation',.8); ...
    'B3d_onset05',struct('posthocNoise',true,'posthocOnsetD',.5); ...
    'B3e_check',struct()};
for i=1:size(cs,1)
 o3=base;o3.studyCRunDir=fullfile(runs,['posthoc_' cs{i,1}]);o3.studyCLaws={'fatigue_matched'};o3.studyCFailures=[24 3];
 o3.studyCFleetsPerLaw=10;if strcmp(cs{i,1},'B3e_check'),o3.studyCFleetsPerLaw=2;end
 f=fieldnames(cs{i,2});for k=1:numel(f),o3.(f{k})=cs{i,2}.(f{k});end
 J(end+1,:)={'censoring_confirm',o3}; %#ok<AGROW>
end
for j=1:size(J,1)
 try
  KI_SSDM_posthoc(J{j,1},J{j,2});
 catch err
  fprintf(2,'JOB %d (%s) FAILED: %s\n%s\n',j,J{j,2}.studyCRunDir,err.message,getReport(err,'extended','hyperlinks','off'));
 end
end
end
