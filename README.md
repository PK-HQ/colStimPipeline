# colStimPipeline · Primate V1 stimulation and perception

Can patterned stimulation of orientation-selective populations in macaque primary visual cortex (V1) influence feature-specific perceptual judgments? This MATLAB research pipeline uses widefield functional maps to design stimulation patterns and analyze neural and behavioral responses during orientation psychophysics.

## Experimental workflow

I led biological and experimental development on an existing optical platform. This included optimizing viral expression for GCaMP imaging and ChRmine stimulation, establishing the patterned stimulation workflow, and collecting and analyzing neural and behavioral data. Titer and expression choices required balancing calcium signal quality and stimulation sensitivity. Long expression maturation cycles made iteration slow. Unintended activation driven by blue imaging light is a separate measurement concern. Collaborators contributed population and stimulation-induced receptive-field estimation (pRF/SIRF), light-exposure characterization, and modeling foundations.

| Step | Public code to inspect |
| --- | --- |
| Use functional orientation maps to design column-targeted bitmaps | [getColumnarBitmapV5.m](getColumnarBitmapV5.m) |
| Register maps and transform stimulation patterns between camera and projector coordinates | [coregisterBitmap2GreenImgV2.m](coregisterBitmap2GreenImgV2.m) · [convertForProjector.m](convertForProjector.m) |
| Analyze behavioral psychophysics and neural recruitment | [analyzePsychometrics.m](analyzePsychometrics.m) · [analyzeRecruitment.m](analyzeRecruitment.m) |
| Inspect the session-oriented orchestration | [mainColStimPipeline.m](mainColStimPipeline.m) |

## Unified V1 population readouts

I formulated three competing readout hypotheses for an image-computable population model. The model combines visual and patterned stimulation inputs, applies divisive normalization, and maps a population response to orientation choice probabilities. Codex assisted with analysis implementation and validation workflows.

| Readout | Hypothesis |
| --- | --- |
| **Columnar** | A broad orientation-selective population readout pools across modeled spatial frequencies and phases. |
| **FeatureSF** | The readout uses a restricted spatial frequency, retaining the simple-cell phase channels at that frequency. |
| **FeatureSFPhase** | The readout further selects one modeled simple-cell phase, while retaining the same complex-cell component as FeatureSF. |

The ongoing analysis compared the three readouts on held-out recording dates while keeping the upstream model fixed and refitting choice-noise scales. FeatureSFPhase had a small aggregate advantage over Columnar, with no robust across-date dominance. The ranking depended on the assumed population weighting, and the phase-restricted fit overpredicted the high-power behavioral separation between two active targets. Historical upstream fitting overlaps the evaluation cohort. The active-target contrast does not establish either target’s effect relative to an interleaved stimulation-OFF control.

## What the public checkout supports

The public code covers pattern design, registration, and neural and behavioral analysis. The entry point uses lab-specific session metadata, stored calibration transforms, and filesystem paths. Full acquisition and reproduction require the original recordings, lab infrastructure and analysis artifacts. The complete Unified V1 validation workflow and its inputs are not bundled with this checkout.

The patterned-stimulation and Unified V1 analyses are ongoing and unpublished. Physical calibration of optical contamination remains incomplete, including how delivered light overlaps the camera exposure. SSN and ConvLSTM work remains exploratory.
