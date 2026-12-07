# Freeze of the KI-SSDM v19 study. Hashes the exported plan (PDF) and the code,
# derives the confirmatory seeds from the plan hash, copies everything into one
# freeze folder and writes the list of runs. It starts nothing.
#   .\v19_freeze.ps1 -PlanPdf "C:\...\plan.pdf"
#   .\v19_freeze.ps1 -PlanPdf "any.pdf" -OutDir "runs\launch_rehearsal" -Rehearsal   (development only)
# Next step: .\v19_confirm.ps1 -Action start
param([Parameter(Mandatory)][string]$PlanPdf,[string]$OutDir='freeze_v19',[switch]$Rehearsal)
$ErrorActionPreference='Stop'
$code=Split-Path -Parent $MyInvocation.MyCommand.Path
if(-not [IO.Path]::IsPathRooted($OutDir)){$OutDir=Join-Path $code $OutDir}
if(Test-Path $OutDir){throw "The freeze folder $OutDir exists already. A freeze is made once; move the folder away only if nothing has run with it."}
if(-not (Test-Path $PlanPdf)){throw "Plan not found: $PlanPdf"}
if([IO.Path]::GetExtension($PlanPdf) -ne '.pdf' -and -not $Rehearsal){throw 'The plan must be the exported PDF.'}
$files='KI_SSDM_v19.m','v19_analysis_A.m','v19_secondary_A.m','v19_analysis_C.m','v19_confirm_analysis.m','v19_freeze.ps1','v19_confirm.ps1'
$plan=(Get-FileHash $PlanPdf -Algorithm SHA256).Hash.ToLower()
# Seed rule of the plan: first 8 hexadecimal digits of the plan hash, modulo 2^31 (Study C: + 300000007).
$seed=[Convert]::ToInt64($plan.Substring(0,8),16) % 2147483648
$seedC=($seed+300000007) % 2147483648
New-Item -ItemType Directory -Force (Join-Path $OutDir 'code') | Out-Null
Copy-Item $PlanPdf (Join-Path $OutDir ('plan'+[IO.Path]::GetExtension($PlanPdf)))
$hash=[ordered]@{}
foreach($f in $files){Copy-Item (Join-Path $code $f) (Join-Path $OutDir 'code');$hash[$f]=(Get-FileHash (Join-Path $code $f) -Algorithm SHA256).Hash.ToLower()}
$runs=Join-Path $code 'runs'; $tag='v19_confirm'; if($Rehearsal){$runs=$OutDir;$tag='rehearsal'}
$sens=",'studyCLaws',{{'fatigue_matched'}},'studyCFailures',[3 0],'studyCFleetsPerLaw',10,'studyCCatalogueErrorSD',0,'studyCCatalogueBias',"
$list=@(
 [ordered]@{name='A';mode='bench_confirm';cells=142;dir="$runs\${tag}_A";extra=''},
 [ordered]@{name='C';mode='censoring_confirm';cells=190;dir="$runs\${tag}_C";extra=''},
 [ordered]@{name='C_exact';mode='censoring_confirm';cells=20;dir="$runs\${tag}_C_exact";extra="${sens}0"},
 [ordered]@{name='C_fast2';mode='censoring_confirm';cells=20;dir="$runs\${tag}_C_fast2";extra="${sens}log(2)"},
 [ordered]@{name='C_slow2';mode='censoring_confirm';cells=20;dir="$runs\${tag}_C_slow2";extra="${sens}-log(2)"})
if($Rehearsal){
 # Few fleets on a seed that is not the confirmatory one. S3 and S4 stay untouched (plan, development rules).
 $list[0].cells=10;$list[0].extra=",'scenarios',{{'fatigue_matched','fatigue_discrepancy','fatigue_weak_gap','fatigue_load_exponent','mech_wear_preload'}},'replicates',2,'scenarioReplicates',struct()"
 $list[1].cells=8;$list[1].extra=",'studyCFleetsPerLaw',2,'studyCFailures',[3 0]"
 foreach($i in 2,3,4){$list[$i].cells=4;$list[$i].extra=$list[$i].extra.Replace("'studyCFleetsPerLaw',10","'studyCFleetsPerLaw',2")}
}
$record=[ordered]@{study='KI-SSDM v19, families A and C';rehearsal=[bool]$Rehearsal;frozenAt=(Get-Date).ToString('yyyy-MM-dd HH:mm:ss zzz');plan=[IO.Path]::GetFileName($PlanPdf);planSHA256=$plan
 confirmSeed=$seed;studyCSeed=$seedC;codeFolder=$code;files=$hash;runs=$list}
[IO.File]::WriteAllText((Join-Path $OutDir 'freeze_record.json'),($record | ConvertTo-Json -Depth 6))
# One worker script: every worker claims open cells of run A, then of C, then of the sensitivities.
$w=@("addpath('$code');")
foreach($r in $list){
 $w+="KI_SSDM_v19('$($r.mode)',struct('studyCRunDir','$($r.dir)','v19Farm',true,'studyCSkipSelftest',true,'parallelMode','off','startParallelPool',false,'v19PlanSHA256','$plan','v19ConfirmSeed',$seed$($r.extra)));"
}
[IO.File]::WriteAllText((Join-Path $OutDir 'confirm_worker.m'),(($w -join "`r`n")+"`r`n"))
[IO.File]::WriteAllText((Join-Path $OutDir 'DEVIATIONS.md'),"# Deviations log, KI-SSDM v19`r`n`r`nOpened at the freeze, $($record.frozenAt). Each entry: date, what changed, why, effect on every affected result.`r`n`r`nNo entries yet.`r`n")
"Plan SHA-256        $plan"
"Confirmatory seed   $seed (Study A), $seedC (Study C)"
foreach($f in $files){'{0,-24}{1}' -f $f,$hash[$f]}
"Freeze folder       $OutDir"
