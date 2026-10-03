# January observation checkpoint review

Reviewed 2026-10-02 against the requested scientific constraints. No tested
MATLAB implementation changed during this review. Prior interactive R2023b
25/25 results and regenerated real January QC are retained as valid evidence.

- Saved reference-to-session affine is applied directly; no inverse, fitting,
  ImageStabilizer refcfg, or other registration source enters the code.
- Continuous maps: linear imwarp, explicit imref2d session output grid.
- Binary reference ROI: nearest-neighbor, numeric zero fill; finite warp support.
- Opponent: exact saved labels select 0 and 90, response90 minus response0.
- Native behavioral maps: existing saved-valid-list arithmetic averages only;
  no additional filtering, resampling, blank subtraction or recoding.
- TrialIndex and contributing slices/TS trials remain retained; invalid physical
  slices are excluded by the existing validated extractor.
- Full 2D maps coexist with clearly named diagnostic projections.
- No fitter, optimizer, fitted spatial weight, or behavioral parameter change.

## Separate R2018b static compatibility review

The added files use functiontests/runtests, table/string/unique-stable,
inputParser-compatible conventions, onCleanup, affine2d/imref2d/imwarp,
imread, subplot/axes colormaps, image AlphaData, colorbar labels, print,
writetable, and v7.3 save. These APIs predate or are available in R2018b.
String concatenation and ismissing/strlength are available there. Code uses
traditional name/value pairs and function signatures; no arguments block,
tiledlayout, exportgraphics, readmatrix or modern name=value syntax.
The existing test use of all(A,'all') is available in R2018b.

This is a static compatibility finding, not a claim of R2018b execution.
Scientific runtime evidence is MATLAB R2023b Update 11.
