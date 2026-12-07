function P=results_paths()
%RESULTS_PATHS Folders, names and colours shared by the result figures and tables.
here=fileparts(mfilename('fullpath'));root=fileparts(here);
P.src=fullfile(root,'code');P.rec=fullfile(root,'plan','freeze_record.json');P.ana=fullfile(root,'outputs','analysis');P.runA=fullfile(root,'outputs','benchmark');P.parC=fullfile(root,'outputs','censoring','StudyC_parameters.csv');
P.runs=fullfile(root,'runs'); % complete run folders (about 19 GB); not included, needed by check_attribution and to rebuild the cache
P.out=fullfile(here,'results');P.fig=fullfile(P.out,'figures');P.tab=fullfile(P.out,'tables');P.cache=fullfile(here,'cache');
P.W1=8.6;P.W2=16.5;P.dash=char(8211);P.minus=char(8722);
P.mkey={'PI_DSSDM','Physics_SSM','Physics_FreeExponent','Bayesian_PF','Gamma_RE_Duty','LSTM','Wiener_RE','Weibull_Lifetime'};
P.mlab={'KI-SSDM','Physics SSM','Physics FreeExponent','Bayesian PF','Gamma RE-duty','LSTM','Wiener RE','Weibull Lifetime'};
P.skey={'fatigue_matched','fatigue_discrepancy','fatigue_emission_mismatch','fatigue_combined_mismatch','fatigue_weak_gap','fatigue_load_exponent','mech_wear_preload','mech_thermal_transient'};
P.slab={'S1','S2','S3','S4','S5','S6','S7','S8'};
P.sname={'Matched','Rate discrepancy','Emission distortion','Combined mismatch','Sensor gap','Load exponent','Preload wear','Thermal transients'};
h=@(s)sscanf(s,'%2x')'/255; % validated colour-blind-safe set: blue, orange, aqua
P.cKI=h('257de0');P.cFree=h('f47230');P.cGamma=h('00b894');P.cKIdark=h('0f4a96');P.cKIlight=h('84b9f3');P.cKIwash=h('e4f0fe');P.ink=h('191919');P.ink2=h('555555');P.grey=[.5 .5 .5];
end
