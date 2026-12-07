function v19_confirm_analysis(folder)
% Confirmatory analysis of the KI-SSDM v19 study, run once when every cell is
% finished (v19_confirm.ps1 -Action collect). Reads the freeze record, builds
% the run tables with the frozen code and writes all results as CSV files to
% <folder>\analysis. The hypotheses are in FamilyA_hypotheses.csv and
% FamilyC_hypotheses.csv; everything else is descriptive.
rec=jsondecode(fileread(fullfile(folder,'freeze_record.json')));out=fullfile(folder,'analysis');if ~exist(out,'dir'),mkdir(out);end
diary(fullfile(out,'console.txt'));dc=onCleanup(@()diary('off')); %#ok<NASGU>
fprintf('KI-SSDM v19 confirmatory analysis, %s\nPlan SHA-256 %s, seeds %d and %d\n',datestr(now),rec.planSHA256,rec.confirmSeed,rec.studyCSeed); %#ok<TNOW1,DATST>
v19_analysis_A('selftest');v19_secondary_A('selftest');v19_analysis_C('selftest');
run=@(n)rec.runs(strcmp({rec.runs.name},n));
% Run tables. The software self-tests of the model code are repeated here once.
A=run('A');collect(rec,A,false);C=run('C');collect(rec,C,true);diary(fullfile(out,'console.txt')); % the run functions redirect the diary
% Family A
T=v19_analysis_A('load',fullfile(A.dir,'Results.mat'));
if rec.rehearsal,fprintf('REHEARSAL: S3, S4 and S8 are not run, no hypothesis test of family A.\n');
else,H=v19_analysis_A('hypotheses',T);writetable(H,fullfile(out,'FamilyA_hypotheses.csv'));disp(H);end
v19_secondary_A('report',A.dir,out);
% Family C with the catalogue sensitivities
H=v19_analysis_C('hypotheses',v19_analysis_C('load',C.dir));writetable(H,fullfile(out,'FamilyC_hypotheses.csv'));disp(H);
v19_analysis_C('report',C.dir,out,false);S=v19_analysis_C('load',C.dir);
names={'C_exact','C_fast2','C_slow2'};X=cell(1,3);for i=1:3,R=run(names{i});X{i}=v19_analysis_C('load',R.dir);end
O=v19_analysis_C('sensitivity',S,X,{'exact catalogue','catalogue rate 2x too fast','catalogue rate 2x too slow'});writetable(O,fullfile(out,'StudyC_sensitivity.csv'));disp(O);
fprintf('ANALYSIS COMPLETE: %s\n',out);
end

function collect(rec,r,skip)
% Same options as the workers, farm off: finished cells are reused, none is computed.
opt=sprintf('struct(''studyCRunDir'',''%s'',''studyCSkipSelftest'',%s,''parallelMode'',''off'',''startParallelPool'',false,''v19PlanSHA256'',''%s'',''v19ConfirmSeed'',%d%s)', ...
 r.dir,mat2str(skip),rec.planSHA256,rec.confirmSeed,r.extra);
KI_SSDM_v19(r.mode,eval(opt));
end
