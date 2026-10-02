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
