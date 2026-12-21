# Rebuilding the artwork

## Files and data

The default workflow produces F01 to F12, S01 to S09 and GA in publication order. Each named file in `scenes` contains the complete drawing in page coordinates. Each scene specifies its dimensions, bounding boxes, graphic primitives, text runs and sources. The origin is at the upper left, with distances in points. The PDF exporter maps this convention to a lower-left origin. PowerPoint uses a twofold canvas and MATLAB uses a 1.5-fold canvas, including stroke widths and type sizes. Rescale uniformly for placement.

`Panel_sources.csv` maps each panel to its drawing code and inputs. Data paths start at `study`, with the exceptions of the numerical series in this directory and the equations in the paper. Retain the names of the data files, including the numbers in `figure_data/data`. These numbers label data tables. For example, F05 data tables supply Fig. 3 and F09 tables supply Fig. 9.

The nineteen files in `series` hold the panel data arrays for the editable MATLAB drawings. The tile numbers and within-tile object order identify the arrays for comparison. A null in a discontinuous reference line denotes a break. For analysis, use the physical variables in the study tables. The plotting modules apply unit conversions, statistical summaries and coordinate transformations before drawing. The supplied input archive and analysis entry point are independent of the graphical software.

See the [workflow diagram](README_F01.md) and [spatial comparison](README_S09.md) for the input selections and individual PowerPoint commands.

## Environment

Use 64-bit Windows, Windows PowerShell 5.1, Python 3.12 and the libraries listed in `requirements.txt`. Provide Times New Roman (regular, italic, bold and bold italic) and Cambria Math from Windows. Set `FIG_FONTS` to the font folder if these fonts are located elsewhere. The full drawing workflow uses Microsoft PowerPoint 16, MATLAB R2024b and Adobe Illustrator 30. The Office and Illustrator stages require access to their desktop applications. At each drawing and export step the script connects to a running PowerPoint session or starts one through COM. Illustrator uses its registered COM interface. For a nonstandard installation, start Illustrator first or set `ILLUSTRATOR_EXE` to the installed executable.

## Rebuild

In Windows PowerShell, start in `artwork`, next to the `study` folder. Use a new output folder outside the package on each run.

```powershell
$target = Join-Path $env:TEMP ('tower_figures_' + [guid]::NewGuid().ToString('N'))
.\Rebuild.ps1 -BuildFolder $target -PythonExecutable python -MatlabExecutable matlab
```

Supply absolute executable paths if the selected programs are outside PATH. The default input is `../study`. To draw from a fresh calculation, append `-StudyRoot` followed by the quoted path printed by `disp(report.reproduction_directory)` in MATLAB. The main analysis does not regenerate the spatial comparisons. Fig. 1, the graphical abstract and Fig. 12 read `records_grid_64.csv`, `fixed_grid_64.csv` and `profiles.csv`, respectively, from `spatial/results` next to the distributed study folder. The [spatial analysis](../spatial/README.md) describes how to generate these tables. In Fig. 12, the first series in each MATLAB panel gives site damage or the weighted sum before division by the expanded peak. The second gives the static reference in the same units. Fig. S9 uses the five tables in [its drawing instructions](README_S09.md). Run one reconstruction at a time. To reproduce the eighteen quantitative figures from the study tables without desktop applications, use

```powershell
$target = Join-Path $env:TEMP ('tower_plots_' + [guid]::NewGuid().ToString('N'))
.\Rebuild.ps1 -BuildFolder $target -NumericalOnly -SkipMatlab -SkipIllustrator
```

Use `-FromScenes` for a full reconstruction from the supplied drawing coordinates. This route reproduces the layout without reading the study tables. Use the default route when changing the scientific inputs. The data checks compare with the published reference arrays. Recalculate the reference series and axis limits if the scientific case changes.

## Drawing procedure

1. `build.py` creates the quantitative masters and scene descriptions. Figures 4 and 5 draw on the simultaneous six-component records, paired models and control calculations in the projection analysis. Their tables are in `../projection/results` or in the parallel `projection/evidence` directory of a fresh run. The calculation of Fig. 6 includes independent damage sums and branch fractions. Fig. 7 compares calibration designs. Fig. S4 checks interior and tail discrepancies before applying the display floor and shows how calibration residuals propagate to damage. Fig. 9 uses all crossing locations, including those introduced by binning. Fig. S5 compares the prescribed and exact intervals and shows where the signed error changes sign. Fig. S6 uses the torsion interval, the threshold calculation and the 342 records at nine reference ranges. Fig. S7 reports the first timing session. Fig. S8 compares the same tower queries in both sessions, using the paired measurements of construction and evaluation time.
2. For F01, F03, S09 and GA, `make_office.py` prepares a blank, single-slide canvas. `powerpoint.ps1` draws the geometry with PowerPoint. The bundling step groups related objects and adds text runs and native Office mathematics. PowerPoint then exports each final slide to PDF. Use these exported PDFs for the four diagrams. The intermediate drawings from the first step serve only to lay out their elements.
3. `render_native.m` creates nineteen editable FIG files (F02–F12 and S01–S08), reopens them and checks object counts. The display axes are a drawing canvas. Use `f.UserData.Sources`, `f.UserData.Series` and `f.UserData.PanelBoxes` to locate the input tables, comparison arrays and panel positions. Native MATLAB text metrics and dash lengths can vary with the renderer.
4. `emf.py` converts PDF paths to Windows Enhanced Metafiles and tests the records for embedded bitmaps. `illustration.ps1` creates editable AI files from the vector masters and exports EPS and SVG with glyph outlines. `previews.py` renders lossless PNGs at 7,500 pixels across and 1,000 dpi from the finished PDFs. Use the named figure files for publication. The auxiliary canvases, text bounds and test renders that appear in the working directory are intermediate files.

## Graphic conventions

- Times New Roman is used for labels and numbers. Scalar quantities and variable indices are italic. Units, operators, exponents written as numbers and descriptive indices are upright. Displayed formulae on slides use Cambria Math.
- Blue circles and orange squares distinguish the y and z components in channel comparisons. Open and filled symbols distinguish resistance factors in Fig. 2. The low tail, interior and high tail use blue, green and orange, respectively. Intervals use light shading. Dashed or dotted references differ from solid data curves.
- Steel blue, violet, green, blue and rose identify full summation, full indexing, retained nodes, indexed interior ranges and direct tail moments in timing comparisons. The seven methods use circles, diamonds, squares, hexagons, right-pointing triangles, upright triangles and inverted triangles in the order displayed on the time axes. Filled symbols give the first session and open symbols the second. The seven design load case labels retain their order and their marker and color assignments in Figs. 10 and S3.
- Figs. 1, 3 and S9 use the centerline coordinates of the structural models. In Fig. 3 the first-bay details are elevations. The tower views are orthographic projections. The modeled lattice ends at 81.9 m and the loading node is at 87.5 m. Simulation headers provide the station labels for the time histories.
- The width factor in the compression example of Fig. 1 and the graphical abstract is 0.5. The combined coverage and storage example uses 3. Counts, storage and error statistics refer to the conditions printed in the respective panels and captions.

