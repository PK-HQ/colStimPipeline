# R3 canonical provenance review

2026-10-05. **PASS: 20240126R3 supports the equivalent native-map analysis.** R0 remains the orientation reference, R2 the same-day visual-only baseline, and R3 the canonical patterned-opto run. R4 is preserved as a Cluster-1 low-power sensitivity case. This phase is uncommitted; the mechanism-localization checkpoint is unchanged.

## Acquisition-era identity and trial gate

The saved full43 summary maps analysis block 35 to experimental entry 112, Chip/20240126/run3, baselineTS=2, referenceBlockNo=111, greenImgID=3, alignmentBlockNo=97. R4 is entry 113/block 36. R3 has DataTrial 512 x 512 x 220, 367 original TS trials, and 198 saved-valid visual/opto slices. Conditions 6 and 12 have nine usable slices; the other visual/opto conditions 3:22 have ten. Physical blank slices and invalid slices are not promoted into valid observations.

Every retained slice satisfies DataTrial(:,:,k) -> iBLKTrial(k) -> original TS trial, including saved condition identity and iBLKTrial(iValidBLKCond{c}) == iValidBLKTrialCond{c}. Validity comes from the saved lists, never reconstructed from Outcome. Behavior uses its separate saved completed-choice counters (200 R3 choices), not the imaging validity mask.

R3 contrasts are 0/8/12/14/40%; R2 contrasts are 0/6/9/11/40%. Only C0 and C40 have exact matched controls. All eight endpoint links pass physical condition comparison. There is no interpolation. At C0 the gain-zero/offset-127 Gabor is physically identical across nominal orientations. Trial pools are R2=24, R3/O0=20, R3/O90=20. Nominal orientation and congruency are undefined for that pooled physical C0 state.

## Timing and spatial support

The native producer product is M28D20240126R3StabIntgS004E010.mat: integration frames 4:10 inclusive, anchor/normalization frames 1:3. At approximately 20 Hz these are nominal 200-500 ms labels. The task interpretation is visual onset 150 ms after trial/fixation reference, hence intended +50 to +350 ms response timing. Imaging-trigger versus behavioral-clock offset remains unresolved and nonblocking. The legacy -20 ms display offset is not applied. Fixation-marker size is not a neural condition or filter.

R3 and R4 have identical saved SNR masks, reference and coregistered columnar maps, green/reference/alignment identities, and Gaussian areas 1/64/74. They share the established January transformParams source. This supports reuse of the frozen January session projection. Opaque saved MATLAB affine objects are not reinterpreted as decoded numeric matrices. No new transform, spatial filtering, zero-padding, or model-to-camera mapping is introduced; native maps remain 512 x 512.

Primary support is the saved SNR ROI (107,052 pixels). Secondary means use the historical O0 contour 74 and O90 contour 64; their apertures differ, so between-target amplitude comparisons require caution. Contour 1 remains a clearly labeled sensitivity. The earlier 53/63 values belong to later February entries and do not supersede the January saved bitmap products.

## Delivered opto settings and power

R3 and R4 bitmap files are byte-identical: O00000HE0016G075S00100C74.bmp and O09000HE0016G080S00100C64.bmp. R3 uses projector gain 100, pulse on/off 4/46, six pulses, delay 41 ms: duty cycle 8%. R4 uses 1/49: duty cycle 2%. Settings stay fixed across visual contrast within each pattern. R3 requested 20/20 columns; saved counts are 21/20. Saved delivered powers are O0=0.06942628 and O90=0.07470293 mW, mean 0.07206461 mW: established Cluster 2. R4 is approximately 0.018 mW, Cluster 1. No power-to-model gain heuristic is used.

## Read-only sources and validation

- R3 TS: \\172.17.49.6\data\Chip\Chip20240126\run3\M28D20240126R3TS.mat; SHA256 8ac121bab3f79bbf023cd5f051e74b4274e53c74a696658cf64cea7a14a84c00.
- R3 native maps: same run directory, M28D20240126R3StabIntgS004E010.mat; SHA256 373f03d7273fc94f42dcc8f5424502a188f4366bb1515e3ad9b97a248a74f824.
- statisticsL-full43.mat: SHA256 3d5d0b30d5a47f1c9143878705025a494f863045a0ff7581741df5c9289857f5.

20/20 targeted Python tests pass for new provenance, pooling/covariance, saved behavior aggregation and frozen reproduction. Native projection linearity error is 1.26e-17. Actual R3 choice percentages reproduce saved summary exactly. Machine-readable gate: outputs/unifiedV1Phase/january-r3-canonical/r3CanonicalProvenance.json; physical trial provenance: januaryBridgeTrialProvenance.csv. No MATLAB fitting or new MATLAB implementation was needed.
