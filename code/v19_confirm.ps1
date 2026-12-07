# Confirmatory runs of the KI-SSDM v19 study, from the record of v19_freeze.ps1.
#   .\v19_confirm.ps1 -Action start -Workers 20     start the workers (once, after the freeze)
#   .\v19_confirm.ps1 -Action status                finished and open cells, live workers, errors
#   .\v19_confirm.ps1 -Action restart -Workers 20   reopen cells of dead workers once, start missing workers
#   .\v19_confirm.ps1 -Action collect               tables and analysis when every cell is finished
# Every action first checks that the code still has the frozen hashes.
param([Parameter(Mandatory)][ValidateSet('start','status','restart','collect')][string]$Action,[int]$Workers=20,[string]$Folder='freeze_v19')
$ErrorActionPreference='Stop'
$code=Split-Path -Parent $MyInvocation.MyCommand.Path
if(-not [IO.Path]::IsPathRooted($Folder)){$Folder=Join-Path $code $Folder}
$rec=Get-Content (Join-Path $Folder 'freeze_record.json') -Raw | ConvertFrom-Json
foreach($f in $rec.files.PSObject.Properties){
 $h=(Get-FileHash (Join-Path $code $f.Name) -Algorithm SHA256).Hash.ToLower()
 if($h -ne $f.Value){throw "$($f.Name) differs from the frozen file. Restore it from $Folder\code; a change needs an entry in DEVIATIONS.md."}
}
$matlab='C:\Program Files\MATLAB\R2025b\bin\matlab.exe'
$logs=Join-Path $Folder 'logs'; New-Item -ItemType Directory -Force $logs | Out-Null
$pidFile=Join-Path $Folder 'workers.csv'

function Get-Cells($run){
 $sub='cells';$res='cell_result.mat'; if($run.mode -eq 'bench_confirm'){$sub='fleets';$res='fleet_result.mat'}
 $d=Join-Path $run.dir $sub; if(-not (Test-Path $d)){return @()}
 foreach($c in Get-ChildItem $d -Directory){
  $claim=Join-Path $c.FullName 'claim'; $owner=0
  if(Test-Path "$claim\owner.txt"){if((Get-Content "$claim\owner.txt" -Raw) -match 'pid (\d+)'){$owner=[int]$Matches[1]}}
  [pscustomobject]@{Run=$run.name;Cell=$c.Name;Folder=$c.FullName;Done=(Test-Path (Join-Path $c.FullName $res));Claimed=(Test-Path $claim);Owner=$owner}
 }
}
function Get-LiveMatlab{@(Get-Process | Where-Object {$_.ProcessName -match '^matlab$'} | ForEach-Object {$_.Id})}
function Get-LiveWorkers{
 if(-not (Test-Path $pidFile)){return @()}
 $live=Get-LiveMatlab; @(Import-Csv $pidFile | Where-Object {$live -contains [int]$_.Pid})
}
function Start-Workers([int]$n){
 $first=1+@(Get-ChildItem $logs -Filter 'worker*.log').Count
 for($j=$first;$j -lt $first+$n;$j++){
  $t='{0:d3}' -f $j
  $p=Start-Process -FilePath $matlab -WindowStyle Hidden -PassThru -ArgumentList "-singleCompThread -batch `"run('$Folder\confirm_worker.m')`"" `
   -RedirectStandardOutput "$logs\worker$t.log" -RedirectStandardError "$logs\worker$t.err"
  [pscustomobject]@{Worker=$t;Pid=$p.Id;Started=(Get-Date).ToString('s')} | Export-Csv $pidFile -Append -NoTypeInformation
  "worker $t pid $($p.Id)"; Start-Sleep -Seconds 4
 }
}
function Show-Status{
 foreach($r in $rec.runs){
  $c=@(Get-Cells $r); $done=@($c | Where-Object Done).Count; $open=@($c | Where-Object {$_.Claimed -and -not $_.Done}).Count
  '{0,-9}{1,4} of {2,4} finished, {3,3} running or stopped' -f $r.name,$done,$r.cells,$open
 }
 $live=@(Get-LiveWorkers); "Live workers: $($live.Count)"
 $err=@(Get-ChildItem $logs -Filter '*.err' | Where-Object Length -gt 0)
 foreach($e in $err){"$($e.Name): "+((Get-Content $e.FullName -TotalCount 6) -join ' ')}
 if(Test-Path "$Folder\crashed_cells.txt"){'Cells that crashed twice (see the plan, Missing outputs):';Get-Content "$Folder\crashed_cells.txt"}
}

switch($Action){
 'start'{
  if(Test-Path $pidFile){throw 'The runs were started before. Use -Action status or -Action restart.'}
  foreach($r in $rec.runs){if(Test-Path $r.dir){throw "Run folder $($r.dir) exists already."}}
  Start-Workers $Workers
 }
 'status'{Show-Status}
 'restart'{
  # Plan, "Missing outputs": a crashed fleet is rerun once with the same seed. Finished stages are reused.
  $live=Get-LiveMatlab; $seen=@(); $rl=Join-Path $Folder 'restarted_cells.txt'; if(Test-Path $rl){$seen=@(Get-Content $rl)}
  foreach($r in $rec.runs){foreach($c in Get-Cells $r){
   if($c.Done -or -not $c.Claimed -or ($live -contains $c.Owner)){continue}
   $id="$($c.Run)/$($c.Cell)"
   if($seen -contains $id){Add-Content "$Folder\crashed_cells.txt" $id;"$id stopped twice: left closed";continue}
   Remove-Item -Recurse -Force (Join-Path $c.Folder 'claim') -Confirm:$false; Add-Content $rl $id; "$id reopened"
  }}
  $n=$Workers-@(Get-LiveWorkers).Count; if($n -gt 0){Start-Workers $n}else{'Enough live workers.'}
 }
 'collect'{
  foreach($r in $rec.runs){$n=@(Get-Cells $r | Where-Object Done).Count; if($n -ne $r.cells){throw "$($r.name): $n of $($r.cells) cells finished."}}
  & $matlab -batch "addpath('$code');v19_confirm_analysis('$Folder')"
 }
}
