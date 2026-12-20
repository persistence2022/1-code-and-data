# Figure S9. Spatial coverage and circumferential damage

This figure reports a post hoc analysis of the revised designs. The source tables and the procedure for recomputing them are described in [the site analysis notes](../extension/README_sites.md). This drawing uses the same fonts, colors, symbols and stroke widths as the other figures. The editable PowerPoint slide uses a twofold canvas. Keep its aspect ratio of 3 to 2 when placing the PDF or EMF.

## Data and checks

- Panel (a) uses the centerlines of the X3–G04 lattice. Collinear finite elements belonging to one physical member are joined after checks for continuity and collinearity. The enlargement shows the top lattice bay in the same orthographic view. Purple segments and circles mark end 2 of elements 964 and 1016 at nodes 29 and 32, respectively. Both ends lie at 71.6625 m.
- Panel (b) uses 86 of the 342 records in each design, ranked by decreasing four-entry maximum. The plotted counts are recomputed using a strict threshold of 0.05 for one minus the four-entry maximum divided by the 18-entry maximum. The script checks both the selected IDs and all twelve counts. The total of 591 out of 1,032 refers to design–record pairs. A record can contribute to more than one design.
- Panels (c) and (d) show elements 964 and 1016, respectively. Each curve uses the 32 values in D00 through D31 for a single element end and record. The underlying calculation uses six simultaneous load components and a resistance factor of one. Each material point has its own rainflow count. The angular step is 11.25 degrees. Straight lines connect adjacent values. The first value appears again at 360 degrees, and markers are staggered to distinguish nearby curves. The two vertical scales differ. These selected records do not establish a continuous maximum over angles or a lifetime damage estimate.

## Rebuild

Use the full workflow in [README.md](README.md) or the following commands for Fig. S9 alone. Open Windows PowerShell 5.1 in the artwork directory with the programs and Python libraries specified in the parent instructions. Use the PDF exported by PowerPoint for publication. For a fresh calculation, run both steps in the [additional analyses](../extension/README.md). Copy `top_by_design.csv` from the output of `selection.py` into the directory containing `expanded.csv`, `grid_damage_150.csv`, `grid_damage_156.csv` and `grid_damage_194.csv` from `site_damage.py`. Set `$env:FIG_SITE_RESULTS` to the absolute path of that directory before running the drawing script. Otherwise the script looks for `extension/results` beside the selected study folder and then beside the artwork folder.

```powershell
$env:FIG_BUILD = Join-Path $env:TEMP ('figureS9_' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $env:FIG_BUILD | Out-Null
$env:FIG_SOURCE = (Get-Location).Path
$env:FIG_STUDY = (Resolve-Path -LiteralPath '..\study').Path
python -B -X utf8 spatial_s09.py
python -B -X utf8 make_office.py prepare S09
.\powerpoint.ps1 -Figure S09 -Folder $env:FIG_BUILD -Action draw
python -B -X utf8 make_office.py bundle S09
.\powerpoint.ps1 -Figure S09 -Folder $env:FIG_BUILD -Action export
python -B -X utf8 emf.py S09
.\illustration.ps1 -Items S09 -Folder $env:FIG_BUILD
python -B -X utf8 previews.py S09
```

