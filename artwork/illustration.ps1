param([string]$Items='F02,F01',[string]$Folder='')
$ErrorActionPreference='Stop'
if(-not $Folder){$Folder=Join-Path $PSScriptRoot 'drawings'}
$base=(Resolve-Path -LiteralPath $Folder).Path
try{$app=[Runtime.InteropServices.Marshal]::GetActiveObject('Illustrator.Application')}catch{
 try{$app=New-Object -ComObject Illustrator.Application}catch{
  $exe=$env:ILLUSTRATOR_EXE
  if(-not $exe -or -not (Test-Path -LiteralPath $exe)){throw 'Illustrator COM class unavailable'}
  Start-Process -FilePath $exe -ArgumentList '/Automation' -WindowStyle Hidden|Out-Null
  for($ii=0;$ii -lt 100 -and $null -eq $app;$ii++){Start-Sleep -Milliseconds 500;try{$app=[Runtime.InteropServices.Marshal]::GetActiveObject('Illustrator.Application')}catch{}}
 }
}
if($null -eq $app){throw 'Unable to bind Illustrator'}
foreach ($n in ($Items -split ',')){
 if($n -notmatch '^(F[0-1][0-9]|S0[1-8]|GA)$'){throw 'Unknown source'}
 $json=ConvertTo-Json (Join-Path $base $n) -Compress
 $script=@"
(function(){
var base=$json;
var old=app.userInteractionLevel;
var d=null;
try {
 app.userInteractionLevel=UserInteractionLevel.DONTDISPLAYALERTS;
 var src=new File(base+'.pdf');
 if(!src.exists)throw Error('Missing source');
 d=app.open(src);
 if(d.rasterItems.length)throw Error('Unexpected raster');
 var cnt=d.textFrames.length;
 var info='Adobe Illustrator '+app.version+' '+d.name+' paths '+d.pathItems.length+' text frames '+cnt+' raster '+d.rasterItems.length;
 var ai=new IllustratorSaveOptions();ai.compressed=false;ai.pdfCompatible=true;ai.embedLinkedFiles=true;ai.embedICCProfile=true;
 d.saveAs(File(base+'.ai'),ai);
 for(var j=d.textFrames.length-1;j>=0;j--)d.textFrames[j].createOutline();
 if(d.textFrames.length||d.rasterItems.length)throw Error('Outline failed');
 var svg=new ExportOptionsSVG();svg.embedRasterImages=true;svg.fontType=SVGFontType.OUTLINEFONT;svg.coordinatePrecision=5;svg.cssProperties=SVGCSSPropertyLocation.PRESENTATIONATTRIBUTES;svg.preserveEditability=false;
 d.exportFile(File(base+'.svg'),ExportType.SVG,svg);
 var pdf=new PDFSaveOptions();pdf.preserveEditability=false;pdf.generateThumbnails=false;pdf.viewAfterSaving=false;pdf.optimization=false;pdf.compatibility=PDFCompatibility.ACROBAT6;
 d.saveAs(File(base+'_outline.pdf'),pdf);
 var e=new EPSSaveOptions();e.compatibility=Compatibility.ILLUSTRATOR17;e.embedAllFonts=true;e.embedLinkedFiles=true;e.includeDocumentThumbnails=false;e.preview=EPSPreview.None;e.postScript=EPSPostScriptLevelEnum.LEVEL3;e.cmykPostScript=false;
 d.saveAs(File(base+'.eps'),e);
 return info+' outlined paths '+d.pathItems.length;
} finally { if(d)d.close(SaveOptions.DONOTSAVECHANGES);app.userInteractionLevel=old;}
})();
"@
 Write-Output ($app.DoJavaScript($script))
}

