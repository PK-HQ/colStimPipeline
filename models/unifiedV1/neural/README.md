# Native neural provenance and condition averages

These helpers operate on one run at a time. They do not call the legacy
neurometric loaders or change their behavior.

```matlab
idx = buildNeuralTrialIndex(TS,nDataTrial);
avg = averageNeuralConditions(DataTrialSource,idx, ...
    'RunID',"20230906R2",'BlockIndex',25);
```

## Saved provenance

Each index row represents a physical DataTrial slice. TSTrial is taken from
iBLKTrial. IsValid is membership in iValidBLKCond, checked against
iValidBLKTrialCond and original-trial CurrCond. Outcome and FlagOIBLK are
metadata, never validity filters. Physical-but-invalid rows remain present.

SavedConditionIndex is the original trial's CurrCond, including invalid rows.
ValidConditionIndex is the valid-list condition, or NaN for invalid rows.
ValidConditionPosition preserves the exact order within that saved list.
Do not trim, reorder, combine, or change the index before averaging.

The saved lists need not cover every physical slice. In the metadata audit,
some unused slices were in iBLKRemove/iBLKOutlier, while negative-outcome
physical trials could be absent from valid lists without either removal flag.
The helpers therefore neither rebuild validity from outcomes nor subtract
removal lists from a reconstructed selection.

Missing fields, out-of-range or duplicate indices, nonchronological physical
maps, unequal condition vectors, and CurrCond disagreements raise errors.

## Native averages and source formats

DataTrialSource accepts a real single/double array, a v7.3 MAT filename, or
a MatFile containing DataTrial. File sources are reopened read-only; each
valid slice is read individually. No writes occur in either helper.

The inspected legacy integration files use MAT v5 format. MATLAB cannot
provide efficient indexed reads of those files. File input rejects this
format explicitly instead of silently loading the full array. An already
loaded DataTrial array can be supplied when its memory cost is acceptable;
these helpers do not convert or rewrite source files.

avg.Maps is height-by-width-by-saved-condition, with double-precision
accumulation. Values receive only arithmetic averaging: no blank subtraction,
scaling, filtering, warping, ROI selection, or orientation projection.
NaNs propagate. Empty conditions remain represented by NaN maps, zero
TrialCount, and empty provenance vectors. Unequal trial counts never create
zero-padded trial matrices.

avg.DataTrialSlices and avg.TSTrials record every contributing slice and
original trial in saved-list order. RunID and BlockIndex are caller-supplied
context; Source records the filename for file-backed inputs.

## Stimulus metadata

Raw Header.Conditions fields TypeCond, GaborOrt, StimCon, and ProjImg are
preserved when present, both on physical rows and in ConditionMetadata.
Present fields must have one value per condition; missing optional fields
are omitted. Exact condition indices remain distinct even when metadata
values coincide. Contrasts are never interpolated, matched, or merged.

Projector filenames are retained verbatim, including O045/O135 or L000
labels. Baseline/opto identity and T0/T90 groupings are not inferred from
filenames. Keep separate baseline/opto runs separate and carry their run
context downstream. Registration remains a separate unresolved bridge.

## Isolated synthetic tests

```matlab
clear functions
results = runtests(fullfile(pwd,'models','unifiedV1','neural', ...
    'tests','testNeuralProvenance.m'));
assert(all([results.Passed]));
```

Tests cover a 260-physical/259-valid fixture, negative outcomes with both
valid and invalid membership, explicit provenance failures, unequal and
empty conditions, saved-list order, native means, NaN propagation, and
v7.3 file-backed reads. File tests write only small synthetic MAT files in
the system temporary directory and delete them afterward. No animal data
or real image pixels are loaded by the tests.

## January-only 2D observation path (uncommitted review implementation)

`registerNeuralReference` applies a supplied existing `affine2d` in the
reference-to-session direction. It does not estimate or invert transforms.
Signed maps use linear `imwarp` on `imref2d([height width])`; logical masks use
nearest-neighbor. Outside-map values are NaN. The returned session ROI is the
nearest-neighbor mask intersected with finite warped map support, and the
registration record reports any excluded pixels. Empty overlap raises an error.

`buildOrientationOpponentMap(RespCondPCA,Ort)` finds exactly one saved 0 and
90 degree plane and returns `response90-response0`. Positive means a stronger
90 degree reference response. The historical representation is unchanged.

`buildJanuaryNeuralObservation` combines those helpers with the existing
saved-list trial index and condition averages. Its caller must supply January
20240126R4 data and January 20240126R0 reference products. `Behavior.Maps`
retains full native dF/F; only the reference is warped. `Behavior` retains exact
condition metadata, valid counts, contributing DataTrial slices and TS trials.
`ReferenceMap`, `SessionReferenceMap`, and both masks are retained explicitly.

`projectNeuralConditions(M,W,mask)` returns diagnostic values per saved
condition: `sum(M(mask).*W(mask))` and that sum divided by
`sum(abs(W(mask)))`. Masked NaNs propagate; pixels outside the mask do not
contribute. Empty masks, nonfinite masked weights, and zero weight mass raise
errors. There is no z-scoring, filtering, fitted weighting, or condition merging.
These projections are not the final neural model.

### Real January validation and QC

In the existing interactive MATLAB session, choose a caller-owned output folder:

```matlab
addpath('Y:/users/PK/colStimPipeline/models/unifiedV1/neural');
report = validateJanuaryNeuralObservation(outputDir);
```

The entry point runs both neural test files, requires every test to pass, then
loads only the documented January products from the canonical UNC data root.
The legacy integration file is explicitly loaded into memory (~440 MiB for
DataTrial). No animal source file is written or converted. The output includes:

- `validationReport.txt`: runtime test and January extraction results;
- `neuralObservation20240126R4.mat`: full observation and exact source paths;
- `januaryRegistrationQC.png`: reference/warped signed maps and green overlays;
- `januaryNativeConditionMaps.png`: all 22 native condition maps on one common
  signed color scale, without changing values;
- `januaryDiagnosticProjections.png`: per-condition projections and separate
  markers grouped by saved GaborOrt/ProjImg versus saved StimCon;
- `januaryConditionProjections.csv`: metadata, counts, projections and every
  contributing slice/trial vector.

Raw `TS.Header.Conditions` is also retained as `SavedConditions` in the saved
observation. No baseline/opto or T0/T90 identities are inferred. Re-running
in the same output folder replaces these named QC artifacts.

The new implementation targets MATLAB R2018b plus Image Processing Toolbox.
Runtime validation and scientific QC review must be confirmed from the generated
report/figures; implementation alone does not establish either.
