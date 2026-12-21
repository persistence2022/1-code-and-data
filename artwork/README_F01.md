# Figure 1. Reusing tower loads after a thickness change

The editable slide uses grouped native PowerPoint geometry, text frames and Office mathematics. The twofold slide canvas has the same aspect ratio as the 525 × 666 point scene. The final PDF is the PowerPoint export. The AI file contains editable vector paths and text. For manuscript placement, the EMF preserves vector outlines.

## Inputs

The time trace in (a) comes from the first second of the N–G01 midpoint brace response, relative to its initial value. The three retained interior times follow the stress-increment test. For the branch that uses retained samples, the box test admits a common positive multiple of the new influence vector. The full history is used outside that domain.

The N–G03 lattice in (b) uses the member centerlines, all four fixed base nodes and rigid links from the 81.9 m lattice top to the 87.5 m loading node. This node specifies where the two 20-year marginal spectra are applied separately. The matrices specify no source elevation. The closed records labeled 80.5 m reproduce the occupied cells under the conventions in Section S8.6. The six synchronous channels used in (a) carry the label 87.5 m.

Panel (c) gives the slopes on either side of the knee and the derivative of the log damage ratio between crossings. Panel (d) is a schematic partition with boundary ranges assigned to the tails. Panel (e) shows the actual bending example at width factor 0.5. Filled points denote full-spectrum values, and open points show the retained spectrum. Panel (f) uses the full spectrum when a requested interval is not contained in the prescribed interval.

Panel (g) uses width factor 3 for structural coverage. The two sample fractions pool the unions of four sites per design and the union across 48 sites, respectively. The spatial comparison uses complete histories and a resistance factor of one. For each revised design and record, compare the maximum damage at the original candidate angles from both stages with the maximum after adding 64 equally spaced angles at the same ends. The relative shortfall exceeds 5% in 407 of 4,104 pairs. To locate the maximum cumulative damage, sum across records at each fixed site before comparing sites. The bars beside the seven methods show the median query times from the first session in Fig. S8a order.

## Rebuild

Start in the artwork directory with the parent package data and `../spatial/results/records_grid_64.csv` available. Use the full workflow in README.md or the following sequence for Figure 1 alone. Use a new output directory outside the package. Use Windows PowerShell 5.1 with the Python libraries in requirements.txt and the fonts specified in README.md. Do not use the intermediate scene PDF for printing.

```powershell
$env:FIG_BUILD = Join-Path $env:TEMP ('figure1_' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $env:FIG_BUILD | Out-Null
$env:FIG_SOURCE = (Get-Location).Path
$env:FIG_STUDY = (Resolve-Path -LiteralPath '..\study').Path
python -B -X utf8 workflow_f01.py
python -B -X utf8 make_office.py prepare F01
.\powerpoint.ps1 -Figure F01 -Folder $env:FIG_BUILD -Action draw
python -B -X utf8 make_office.py bundle F01
.\powerpoint.ps1 -Figure F01 -Folder $env:FIG_BUILD -Action export
python -B -X utf8 emf.py F01
.\illustration.ps1 -Items F01 -Folder $env:FIG_BUILD
```

The scene file `scenes/F01.json` contains all coordinates, labels and notes. For an exact layout replay without rebuilding from the numerical tables, copy it to the empty build directory as F01.json instead of running workflow_f01.py. Continue with the prepare step. The PowerPoint stages close only the temporary one-slide files they open.
