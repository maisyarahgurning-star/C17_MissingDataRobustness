# C17 Missing-Data Robustness

Missing-data robustness analysis of the frozen C10/C15 11-gene TNBC prediction pipeline.

## Objective

C16 evaluated robustness to simulated batch drift and measurement noise.

C17 evaluates a different practical failure mode:

What happens when one or more genes in the 11-gene panel are unavailable for a new patient?

The C10 model, feature set, raw classification threshold, Platt calibrator, and C15 frozen 200-sample METABRIC reference remain frozen.

No model retraining or recalibration is performed.

## Baseline Cohort

C17 uses the same independent METABRIC holdout established in C15:

- N = 1780
- TNBC = 287
- prevalence = 0.161
- mean calibrated probability = 0.156
- ROC-AUC = 0.907
- Brier score = 0.082

All 11 model genes were complete in the original holdout cohort.

Therefore, all missingness evaluated in C17 is experimentally simulated.

## Missing-Value Handling

A missing gene expression value is replaced by its frozen same-platform reference mean.

Because preprocessing uses:

z = (expression - reference mean) / reference SD

reference-mean imputation is mathematically equivalent to assigning:

z = 0

for the missing feature.

This strategy:

- does not require other future patients
- does not recompute cohort statistics
- does not refit the model
- remains compatible with single-patient prediction

It is used as a frozen research baseline and is not claimed to be the optimal clinical imputation method.

## Single-Gene Missingness

Each model gene was removed individually from all 1780 holdout patients.

The missing value was then replaced using frozen-reference mean imputation.

The most damaging individual gene loss was BCL2:

- ROC-AUC = 0.849
- AUC drop = 0.058
- Brier score = 0.102
- Brier increase = 0.020
- mean calibrated probability = 0.116
- probability correlation with baseline = 0.848
- median absolute probability difference = 0.033
- class-flip rate = 0.111

Other relatively sensitive genes included:

- ACSL4: AUC drop = 0.026
- MYC: AUC drop = 0.021
- MKI67: AUC drop = 0.013
- GPX4: AUC drop = 0.007

Small apparent improvements observed after removal of some genes should not be interpreted as evidence that those genes should be removed from the frozen model.

C17 is a robustness analysis, not a feature-selection procedure.

## Random Missingness Burden

To simulate incomplete patient-specific assay panels, 0 to 5 genes were randomly removed for each patient.

The missing genes were independently randomized across patients and repetitions.

Each missingness level was repeated 100 times.

Median results were:

- 0 missing genes: ROC-AUC = 0.907, Brier = 0.082, class-flip rate = 0
- 1 missing gene: ROC-AUC = 0.894, Brier = 0.087, class-flip rate = 0.037
- 2 missing genes: ROC-AUC = 0.884, Brier = 0.091, class-flip rate = 0.057
- 3 missing genes: ROC-AUC = 0.867, Brier = 0.096, class-flip rate = 0.078
- 4 missing genes: ROC-AUC = 0.851, Brier = 0.101, class-flip rate = 0.095
- 5 missing genes: ROC-AUC = 0.834, Brier = 0.107, class-flip rate = 0.115

Performance therefore degraded progressively as the number of unavailable genes increased.

Reference-mean imputation maintained mathematical executability of the frozen model but did not prevent loss of discrimination, probability quality, or classification stability.

## Targeted Missingness Stress Test

Random missingness does not capture the possibility that particularly influential model genes are unavailable.

Therefore, genes were cumulatively removed according to their observed single-gene AUC-drop ranking:

BCL2 > ACSL4 > MYC > MKI67 > GPX4 > NFE2L2 > BAX > NAMPT > TP53 > MDM2 > ABCB1

Results were:

- BCL2 missing: ROC-AUC = 0.849, AUC drop = 0.058, class-flip rate = 0.111
- BCL2 + ACSL4 missing: ROC-AUC = 0.793, AUC drop = 0.114, class-flip rate = 0.144
- BCL2 + ACSL4 + MYC missing: ROC-AUC = 0.745, AUC drop = 0.162, class-flip rate = 0.175
- BCL2 + ACSL4 + MYC + MKI67 missing: ROC-AUC = 0.683, AUC drop = 0.224, class-flip rate = 0.187
- BCL2 + ACSL4 + MYC + MKI67 + GPX4 missing: ROC-AUC = 0.610, AUC drop = 0.297, class-flip rate = 0.188

## Random versus Targeted Missingness

The identity of the missing genes materially affected model robustness.

With five missing genes:

- random missingness: median ROC-AUC = 0.834
- targeted high-sensitivity missingness: ROC-AUC = 0.610

Similarly:

- random five-gene class-flip rate = 0.115
- targeted five-gene class-flip rate = 0.188

Therefore, a simple rule based only on the number of missing genes would not adequately characterize prediction reliability.

Missing-gene identity and model sensitivity must also be considered.

The targeted analysis is a retrospective stress test and must not be interpreted as a procedure for modifying or reducing the frozen 11-gene model.

## Interpretation

C17 demonstrates that the frozen 11-gene TNBC model can remain mathematically executable when some measurements are unavailable, using frozen-reference mean imputation.

However, prediction robustness depends strongly on both:

1. the number of missing genes
2. the identity of the missing genes

Random missingness produced progressive but moderate degradation, whereas loss of high-sensitivity genes produced substantially larger deterioration.

## Important Methodological Boundaries

### Reference-mean imputation is a baseline strategy

Missing values were replaced using the frozen same-platform reference mean.

This is equivalent to assigning standardized value z = 0.

The strategy was selected because it:

- is deterministic
- does not use other future patients
- preserves single-patient executability
- does not require model retraining

It should not be interpreted as the optimal imputation method for clinical deployment.

### Missingness mechanism is simulated

C17 artificially removed measurements from an originally complete cohort.

Real-world missingness may not be random.

Examples include:

- assay detection failure
- low RNA quality
- gene-specific limit-of-detection effects
- platform-specific dropout
- systematic laboratory failure
- sample degradation

These mechanisms may produce different performance effects.

### Targeted missingness is a stress test

Targeted gene removal was based on the observed single-gene AUC-drop ranking from the same retrospective holdout analysis.

Therefore, this scenario represents an intentionally adverse stress test.

It is not an independent feature-ranking validation and should not be used to alter the frozen C10 feature set.

### No validated missingness acceptance threshold

C17 does not establish that:

- one missing gene is clinically acceptable
- two missing genes are clinically acceptable
- any specific gene can safely be omitted
- a particular AUC or class-flip value defines assay failure

Formal analytical and clinical acceptance criteria would require prospective validation.

### BCL2 sensitivity is predictive, not causal

BCL2 was the most damaging individual missing feature under the tested imputation strategy.

This reflects the frozen model, coefficient structure, expression distribution, and retrospective dataset.

It does not establish greater causal biological or therapeutic importance.

### No model adaptation

C17 did not retrain or recalibrate:

- the 11-gene feature set
- Logistic Regression coefficients
- raw 0.620 classification threshold
- training-only Platt calibrator
- frozen 200-sample METABRIC reference

The project evaluates failure tolerance of the existing frozen pipeline.

## Conclusion

C17 provides research-level evidence that incomplete gene panels can materially affect the frozen TNBC prediction pipeline.

Under random patient-specific missingness, median ROC-AUC declined progressively from 0.907 at baseline to 0.834 when five of eleven genes were unavailable.

The impact was substantially larger when high-sensitivity genes were removed, with targeted loss of BCL2, ACSL4, MYC, MKI67, and GPX4 reducing ROC-AUC to 0.610.

BCL2 was the most consequential individual missing gene, producing an AUC drop of 0.058 and a class-flip rate of 0.111.

These findings indicate that future assay QC should consider both missingness burden and missing-feature identity.

Prospective assay-specific validation would be required before defining operational missing-data acceptance rules.
