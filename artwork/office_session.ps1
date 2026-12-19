function Get-FigurePowerPoint {
 $powerpointExe=Join-Path $env:ProgramFiles 'Microsoft Office\root\Office16\POWERPNT.EXE'
 if ($env:POWERPOINT_EXE){$powerpointExe=$env:POWERPOINT_EXE}
 $instance=$null
 try{$instance=[Runtime.InteropServices.Marshal]::GetActiveObject('PowerPoint.Application')}catch{}
 if($null -eq $instance){
  if(Test-Path -LiteralPath $powerpointExe){
   Start-Process -FilePath $powerpointExe -ArgumentList '/EMBEDDING' -WindowStyle Hidden | Out-Null
   for($iter=0;$iter -lt 60 -and $null -eq $instance;$iter++){
    Start-Sleep -Milliseconds 300
    try{$instance=[Runtime.InteropServices.Marshal]::GetActiveObject('PowerPoint.Application')}catch{}
   }
  }
  if ($null -eq $instance){$instance=New-Object -ComObject PowerPoint.Application -ErrorAction Stop}
 }
 if ($null -eq $instance -or $instance.Name -notlike '*PowerPoint*'){throw 'Microsoft PowerPoint is required.'}
 Write-Output -NoEnumerate $instance
}
