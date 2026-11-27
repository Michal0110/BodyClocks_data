# Run from the repository root. The four input tables and their time axes are
# those used for the corrected RAIN analysis and archived CircaCompare fits.
out <- "alternative_processing/continuous_analysis"
inputs <- "revision/inputs"
fits <- "alternative_processing/circacompare/calls"
manifest <- read.csv(file.path(inputs, "inputs.csv"))
samples <- read.csv(file.path(inputs, "sample_hours.csv"))
stopifnot(identical(manifest, read.csv(file.path(fits, "inputs.csv"))),
          identical(samples, read.csv(file.path(fits, "sample_hours.csv"))))

datasets <- c("osmo", "dex", "hs", "cartilage_wt")
labels <- c(osmo = "Osmotic stress", dex = "Dexamethasone", hs = "Heat shock",
            cartilage_wt = "WT cartilage")
stopifnot(setequal(datasets, manifest$dataset))
rain_cutoff <- 0.05  # Only the Fig. 1B heatmaps and amplitude histograms select rhythmic genes.
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "figures"), recursive = TRUE, showWarnings = FALSE)


read_dataset <- function(dataset) {
  filename <- manifest$file[manifest$dataset == dataset]
  rain <- read.csv(file.path(inputs, "tables", paste0(filename, ".gz")), check.names = FALSE)
  fit <- read.csv(file.path(fits, paste0("single_", dataset, ".csv")))
  # The cartilage source uses CycID for the same Ensembl identifier.
  id <- if (dataset == "cartilage_wt") rain$CycID else rain$Row.names
  stopifnot(!anyNA(id), !anyDuplicated(id), !anyDuplicated(fit$ensembl_gene_id),
            setequal(id, fit$ensembl_gene_id))
  fit <- fit[match(id, fit$ensembl_gene_id), ]
  stopifnot(isTRUE(all.equal(rain$BH.Q, fit$rain_q, tolerance = 1e-12)),
            all(is.finite(rain$pVal)), all(is.finite(rain$BH.Q)),
            all(is.finite(fit$amplitude)), all(fit$amplitude >= 0),
            all(is.finite(fit$mesor)), all(fit$mesor > 0))

  # Match columns by sample name. This retains all three 24 h Dex replicates
  # and the two retained 28 h replicates, even if the source order changes.
  times <- samples[samples$dataset == dataset, ]
  times <- times[order(times$elapsed_or_ZT_hour, times$sample), ]
  stopifnot(!anyDuplicated(times$sample), all(times$sample %in% names(rain)))
  expression <- as.matrix(rain[, times$sample, drop = FALSE])
  stopifnot(all(is.finite(expression)))

  # Reproduce Amp_fc_log2 from the dataset notebooks. Pool retained replicates
  # and repeated cycles into six clock bins before finding each gene's extrema.
  # WT cartilage already spans one cycle, with two samples per Zeitgeber time.
  bins <- split(seq_len(ncol(expression)), times$circadian_hour)
  stopifnot(length(bins) == 6L)
  means <- vapply(bins, function(i) rowMeans(expression[, i, drop = FALSE]),
                  numeric(nrow(expression)))
  low <- apply(means, 1, min)
  high <- apply(means, 1, max)
  peak_to_trough <- rep(NA_real_, length(low))
  positive <- low > 0
  peak_to_trough[positive] <- log2(high[positive] / low[positive])

  # RAIN pVal measures evidence for rhythmicity. The fitted cosine amplitude
  # divided by its mesor measures oscillation size relative to mean expression.
  genes <- data.frame(id, rain_p = rain$pVal, rain_q = rain$BH.Q, phase = rain$phase,
                      peak_to_trough, relative_amplitude = fit$amplitude / fit$mesor)
  list(genes = genes, expression = expression, hours = times$elapsed_or_ZT_hour)
}

panels <- setNames(lapply(datasets, read_dataset), datasets)


# Describe the amplitude distribution of the genes displayed in each heatmap.
# A zero trough would make a log ratio undefined. Report its exclusion explicitly.
summaries <- lapply(datasets, function(d) {
  genes <- panels[[d]]$genes
  selected <- genes$rain_q <= rain_cutoff
  amplitude <- genes$peak_to_trough[selected]
  finite <- amplitude[is.finite(amplitude)]
  quartiles <- unname(quantile(finite, c(0.25, 0.50, 0.75)))
  data.frame(dataset = d, tested = nrow(genes), rain_rhythmic = sum(selected),
             amplitude_available = length(finite), amplitude_undefined = sum(!is.finite(amplitude)),
             q25_log2 = quartiles[1], median_log2 = quartiles[2], q75_log2 = quartiles[3])
})
amplitude_summary <- do.call(rbind, summaries)
write.csv(amplitude_summary, file.path(out, "tables", "rain_rhythmic_amplitudes.csv"), row.names = FALSE)


# Rank genes independently within each pair's shared tested universe. Both axes
# point towards stronger evidence or larger relative amplitude. Keep ties at
# their average rank. No significance or shared-rhythmicity gate enters here.
compare_pair <- function(pair) {
  a <- panels[[pair[1]]]$genes
  b <- panels[[pair[2]]]$genes
  shared <- merge(a, b, by = "id", suffixes = c("_a", "_b"))
  n <- nrow(shared)
  percentile <- function(x) 100 * (rank(x, ties.method = "average") - 0.5) / n
  ranks <- data.frame(rain_a = percentile(-shared$rain_p_a),
                      rain_b = percentile(-shared$rain_p_b),
                      amplitude_a = percentile(shared$relative_amplitude_a),
                      amplitude_b = percentile(shared$relative_amplitude_b))
  # Pearson correlation of the average ranks is Spearman's rho. These are
  # descriptive effect sizes across genes; the magnitude answers the review.
  summary <- data.frame(first = pair[1], second = pair[2], shared_tested = n,
                        rho_rain = cor(ranks$rain_a, ranks$rain_b),
                        rho_relative_amplitude = cor(ranks$amplitude_a, ranks$amplitude_b))
  list(summary = summary, ranks = ranks)
}
pairs <- lapply(combn(datasets, 2, simplify = FALSE), compare_pair)
pair_summary <- do.call(rbind, lapply(pairs, "[[", "summary"))
write.csv(pair_summary, file.path(out, "tables", "all_gene_correlations.csv"), row.names = FALSE)


source(file.path(out, "plot.R"))
