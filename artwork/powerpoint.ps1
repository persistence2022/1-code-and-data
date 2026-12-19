param([Parameter(Mandatory=$true)][ValidateSet('F01','F03','S09','GA')][string]$Figure,[ValidateSet('draw','export')][string]$Action='draw',[string]$Folder='')
$ErrorActionPreference = 'Stop'
if(-not $Folder){$Folder=Join-Path $PSScriptRoot 'drawings'}
$dir=(Resolve-Path -LiteralPath $Folder).Path
$stem=$Figure
if($Action -eq 'draw'){$stem+='_canvas'}
Set-Variable -Name AUTHORIZED_TARGET_PPTX -Value ([IO.Path]::GetFullPath((Join-Path $dir ($stem+'.pptx')))) -Option ReadOnly -Scope Script
function Assert-SelectedTarget($d) {
 if($null -eq $d -or $d.FullName -ne $AUTHORIZED_TARGET_PPTX){throw 'Wrong presentation target'}
 if($d.Slides.Count -ne 1){throw 'A single drawing is required'}
 if($Action -eq 'draw' -and [bool]$d.ReadOnly){throw 'Target is read-only'}
}
function Get-RgbNumber([string]$value){
 if(-not $value){return 0}
 return [convert]::ToInt32($value.substring(1,2),16)+256*[convert]::ToInt32($value.substring(3,2),16)+65536*[convert]::ToInt32($value.substring(5,2),16)
}
function Get-ShapeBounds($collection){
 foreach($elem in $collection){
  if($elem.Type -eq 6){Get-ShapeBounds $elem.GroupItems;continue}
  if($elem.HasTextFrame -and $elem.TextFrame.HasText){
   $tr=$elem.TextFrame.TextRange
   [pscustomobject]@{text=$tr.Text;name=$elem.Name;left=$tr.BoundLeft;top=$tr.BoundTop;bw=$tr.BoundWidth;bh=$tr.BoundHeight;w=$elem.Width;h=$elem.Height;rot=$elem.Rotation}
  }
 }
}
$record=Get-Content -LiteralPath (Join-Path $dir ($Figure+'.json')) -Raw -Encoding utf8 | ConvertFrom-Json
$old=@(Get-Process POWERPNT -ErrorAction SilentlyContinue | Select-Object -ExpandProperty Id)
Write-Output ('PowerPoint processes before this operation: '+($old -join ', '))
. (Join-Path $PSScriptRoot 'office_session.ps1')
$app=Get-FigurePowerPoint
Write-Output ('Microsoft PowerPoint '+$app.Version+' / '+$Action+' / '+$Figure)
$deck=$null;$factor=2.0;$ok=$false
try{
 Write-Output ('Opening '+$stem)
 $deck=$app.Presentations.Open($AUTHORIZED_TARGET_PPTX,0,0,0)
 Write-Output ('Opened '+$deck.Name)
 Assert-SelectedTarget $deck
 $slide=$deck.Slides.Item(1)
 if($Action -eq 'draw'){
  if($slide.Shapes.Count -ne 0){throw 'Please initialize a fresh target canvas in the working directory'}
  $i=0
  foreach($o in $record.ops){
   $i++
   if($o.kind -eq 'text'){continue}
   switch($o.kind){
    'path' {
     $p=$o.pts
     if($p.Count -eq 2){
      $s=$slide.Shapes.AddLine([single]($factor*$p[0][0]),[single]($factor*$p[0][1]),[single]($factor*$p[1][0]),[single]($factor*$p[1][1]))
     }else{
      $poly=$slide.Shapes.BuildFreeform(0,[single]($factor*$p[0][0]),[single]($factor*$p[0][1]))
      for($k=1;$k -lt $p.Count;$k++){$poly.AddNodes(0,0,[single]($factor*$p[$k][0]),[single]($factor*$p[$k][1]))}
      if($o.closed){$poly.AddNodes(0,0,[single]($factor*$p[0][0]),[single]($factor*$p[0][1]))}
      $s=$poly.ConvertToShape()
     }
    }
    'rect' {$s=$slide.Shapes.AddShape(1,[single]($factor*$o.x),[single]($factor*$o.y),[single]($factor*$o.w),[single]($factor*$o.h))}
    'circ' {$s=$slide.Shapes.AddShape(9,[single]($factor*($o.x-$o.r)),[single]($factor*($o.y-$o.r)),[single]($factor*2*$o.r),[single]($factor*2*$o.r))}
    default {throw $o.kind}
   }
   $s.Name='Geometry '+$i
   $s.Shadow.Visible=0
   if($o.fill){$s.Fill.Visible=-1;$s.Fill.Solid();$s.Fill.ForeColor.RGB=Get-RgbNumber $o.fill;$s.Fill.Transparency=0}
   elseif($o.kind -ne 'path' -or $o.pts.Count -ne 2){$s.Fill.Visible=0}
   if($o.stroke){
    $ln=$s.Line;$ln.Visible=-1;$ln.Weight=[single]($o.width*$factor);$ln.ForeColor.RGB=Get-RgbNumber $o.stroke;$ln.Transparency=0
    if($o.ds){
     if($o.ds.Count -gt 2){$ln.DashStyle=5}elseif($o.ds[0] -lt 2){$ln.DashStyle=2}else{$ln.DashStyle=4}
    }
    if($o.arrow){$ln.EndArrowheadStyle=2;$ln.EndArrowheadWidth=2;$ln.EndArrowheadLength=2}
   }else{$s.Line.Visible=0}
  }
  Assert-SelectedTarget $deck
  $deck.Save()
  Write-Output ('PowerPoint native shapes drawn: '+$slide.Shapes.Count)
 }else{
  Assert-SelectedTarget $deck
  $deck.SaveAs((Join-Path $dir ($Figure+'.pdf')),32)
  $slide.Export((Join-Path $dir ($Figure+'_office.png')),'PNG',[int](3*$record.w),[int](3*$record.h))
  $bounds=@(Get-ShapeBounds $slide.Shapes)
  $bounds|ConvertTo-Json -Depth 5|Set-Content -LiteralPath (Join-Path $dir ($Figure+'_bounds.json')) -Encoding UTF8
  Write-Output ('Groups and shapes on slide: '+$slide.Shapes.Count+'   text objects: '+$bounds.Count)
 }
 $ok=$true
}finally{
 try{if($deck -and $deck.FullName -eq $AUTHORIZED_TARGET_PPTX){if(-not $ok){$deck.Saved=-1};$deck.Close()}}catch{Write-Warning 'Check the PowerPoint session.'}
}

