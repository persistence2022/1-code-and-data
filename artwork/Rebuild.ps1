param(
 [Parameter(Mandatory=$true)][string]$BuildFolder,
 [string]$PythonExecutable='python',
 [string]$StudyRoot='',
 [string]$MatlabExecutable='matlab',
 [switch]$FromScenes,
 [switch]$SkipIllustrator,
 [switch]$SkipMatlab,
 [switch]$NumericalOnly
)
$ErrorActionPreference='Stop'
$selected=@('F01','F02','F03','F04','F05','F06','F07','F08','F09','F10','F11','F12','S01','S02','S03','S04','S05','S06','S07','S08','S09','GA')
$diagrams=@('F01','F03','S09','GA')
$target=[IO.Path]::GetFullPath($BuildFolder)
if(Test-Path -LiteralPath $target){throw "Choose an unused output folder."}
if($target.StartsWith(([IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))+'\'),[StringComparison]::OrdinalIgnoreCase)){throw 'Specify a new folder outside the paper package.'}
if($NumericalOnly -and $FromScenes){throw 'NumericalOnly requires the study tables.'}
$previous=$env:FIG_BUILD
$previousSource=$env:FIG_SOURCE
$previousStudy=$env:FIG_STUDY
if(-not $StudyRoot){$StudyRoot=Join-Path (Split-Path $PSScriptRoot -Parent) 'study'}
if(-not $FromScenes -and -not (Test-Path -LiteralPath (Join-Path $StudyRoot 'results/core/spectra.csv'))){throw 'Check the analysis directory specified by StudyRoot.'}
function Invoke-PlotPython([string]$program,[string[]]$parameters){
 & $PythonExecutable -B -X utf8 (Join-Path $PSScriptRoot $program) @parameters
 if($LASTEXITCODE -ne 0){throw "Drawing program failed in $program."}
}
try{
 $null=New-Item -ItemType Directory -Path $target
 $env:FIG_STUDY=[IO.Path]::GetFullPath($StudyRoot)
 $env:FIG_BUILD=$target
 $env:FIG_SOURCE=$PSScriptRoot
 if($FromScenes){
  foreach($id in $selected){Copy-Item -LiteralPath (Join-Path $PSScriptRoot ('scenes\'+$id+'.json')) -Destination $target}
  Invoke-PlotPython 'from_scenes.py' $selected
 }else{
  if($NumericalOnly){Invoke-PlotPython 'build.py' @('quantitative')}
  else{Invoke-PlotPython 'build.py' @('all'); Invoke-PlotPython 'spatial_s09.py' @()}
 }
 if($NumericalOnly){
  $selected=@($selected|Where-Object {$_ -notin $diagrams})
 }else{
  function Invoke-DrawingStage([string]$Figure,[string]$Folder,[string]$Action) {
   $driver=Join-Path $PSScriptRoot 'powerpoint.ps1'
   $exe=Join-Path $env:WINDIR 'System32\WindowsPowerShell\v1.0\powershell.exe'
   for ($i=1;$i -le 3;$i++) {
    & $exe -NoProfile -NonInteractive -File $driver -Figure $Figure -Folder $Folder -Action $Action
    if ($LASTEXITCODE -eq 0) {return}
    if ($i -eq 3) {throw "Failed to $Action $Figure in PowerPoint."}
    Start-Sleep -Seconds 3
   }
  }
  foreach($item in $diagrams){
   Invoke-PlotPython 'make_office.py' @('prepare',$item)
   Invoke-DrawingStage -Figure $item -Action draw -Folder $target
   Invoke-PlotPython 'make_office.py' @('bundle',$item)
   Invoke-DrawingStage -Figure $item -Action export -Folder $target
  }
 }
 if(-not $SkipMatlab){
  $task="addpath(getenv('FIG_SOURCE'),'-begin'); cd(getenv('FIG_BUILD')); render_native(pwd)"
  if($NumericalOnly){$task="addpath(getenv('FIG_SOURCE'),'-begin'); cd(getenv('FIG_BUILD')); render_native(pwd,split(string('"+($selected -join ',')+"'),','))"}
  & $MatlabExecutable -noFigureWindows -batch $task
  if($LASTEXITCODE -ne 0){throw 'MATLAB graphics export failed.'}
 }
 Invoke-PlotPython 'emf.py' $selected
 if(-not $SkipIllustrator){
  & (Join-Path $PSScriptRoot 'illustration.ps1') -Items ($selected -join ',') -Folder $target
 }
 Invoke-PlotPython 'previews.py' $selected
 Write-Output ('Completed artwork in '+$target)
} finally {
 $env:FIG_BUILD=$previous
 $env:FIG_SOURCE=$previousSource
 $env:FIG_STUDY=$previousStudy
}
