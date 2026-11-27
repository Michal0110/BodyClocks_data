# Amplitude and continuous rhythmicity in chondrocytes and WT cartilage

This analysis addresses Reviewer 1’s question about the apparent amplitude differences in Fig. 1B and Reviewer 3’s question about the effect of classifying genes at a significance threshold. It uses the corrected dexamethasone times and the same expression tables as the revised manuscript.

## Amplitude of the RAIN-rhythmic genes

The extended Fig. 1B shows all four datasets. Each column is one retained sample, ordered by hours after synchronisation in culture or by Zeitgeber time in WT cartilage. Within each panel, genes are ordered by RAIN peak phase and standardised across samples. The common colour scale saturates at ±2 within-gene standard deviations. Heatmap colour shows the timing of expression relative to each gene’s mean. [Four-panel heatmap](figures/rhythmic_expression_heatmaps.pdf)

To quantify the oscillation size visible in these gene sets, we used the observed log₂ peak-to-trough fold change from the manuscript scripts. Expression was averaged within each of the six four-hour clock bins, pooling replicates and, for the cultures, both cycles. A value of 1 denotes a twofold ratio between the largest and smallest time-bin means. Histograms use the manuscript heatmap selection (RAIN BH q ≤ 0.05), a common bin width of 0.1 and the same axes in all datasets. The detail panels magnify the interval from 0 to 2. Dashed lines mark medians. [Amplitude distributions](figures/rain_rhythmic_amplitudes.pdf) · [Counts and quartiles](tables/rain_rhythmic_amplitudes.csv)

| Dataset | Rhythmic genes | Finite amplitudes | Median log₂(peak/trough) [Q1, Q3] |
|---|---:|---:|---:|
| Osmotic stress | 879 | 879 | 0.48 [0.35, 0.68] |
| Dexamethasone | 2,043 | 2,043 | 0.26 [0.18, 0.40] |
| Heat shock | 5,255 | 5,255 | 0.36 [0.25, 0.53] |
| WT cartilage | 1,678 | 1,658 | 2.04 [1.13, 4.06] |

Twenty rhythmic cartilage genes had a zero trough and therefore no finite log ratio. They contribute to the heatmap and the rank comparisons. Each histogram describes the genes selected in that dataset. The culture with the fewest calls (osmotic stress) had the largest median among the three cultures. The larger observed cartilage values need to be interpreted in light of the one-cycle sampling design, two samples per time and sensitivity of a peak-to-trough ratio to small troughs.

## Continuous agreement across all tested genes

Within each pair we matched every jointly tested Ensembl gene ID. We measured agreement in two quantities using Spearman’s rank correlation with average ranks for ties.

- **RAIN evidence for rhythmicity** ranks genes by the reported RAIN p-value, with smaller values receiving higher evidence ranks. This metric incorporates measurement variability and sampling design.
- **Relative amplitude** divides the amplitude of the existing 24 h CircaCompare fit (half the fitted peak-to-trough difference) by its mesor (fitted mean expression). This gives a dimensionless oscillation size for every fitted gene. A fitted amplitude in a noisy series can be positive even in the absence of an underlying rhythm.

Each coloured cell counts genes in a pair of percentile bins. Strong agreement would concentrate counts along the diagonal from bottom left to top right. The numbers above the panels are correlations computed from the individual gene ranks before binning. These descriptive comparisons include genes on either side of the significance threshold and genes with weak evidence in both series. [All six pairs](figures/all_gene_rank_agreement.pdf) · [Gene counts and correlations](tables/all_gene_correlations.csv)

RAIN evidence ranks had little agreement across the three cultures (ρ = −0.021 to 0.065). Relative amplitudes showed modest positive agreement (ρ = 0.267 to 0.281). Culture–cartilage comparisons gave a similar pattern (ρ = −0.044 to 0.099 for RAIN evidence and 0.261 to 0.321 for relative amplitude). Dichotomising at 5% FDR therefore cannot fully explain the weak agreement. Noise, sampling and detection sensitivity can still contribute. These correlations address a different question from the gene-by-gene CircaCompare amplitude-difference tests among genes rhythmic in both conditions. [CircaCompare pairwise tests](../circacompare/calls/pair_summary.csv)

## Reproduction

Run from the repository root using base R with Cairo PNG support. The script reads the four compressed RAIN tables and sample mapping in [revision/inputs](../../revision/inputs), then matches each gene to its [archived single-dataset fit](../circacompare/calls). It generates the two CSV tables and three figures in PDF and PNG.

```sh
Rscript --vanilla alternative_processing/continuous_analysis/analyse.R
```
