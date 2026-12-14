# Evaluate the manuscript heatmap construction with CircaCompare q values and phases.
source("revision/notebook_chunks.R")
library(ComplexHeatmap)
p <- "alternative_processing/circacompare"
notebooks <- c(osmo="05_chondrocytes_osmotic_stress", dex="03_chondrocytes_dexamethasone",
               hs="04_chondrocytes_heat_shock")


inputs <- read.csv(file.path(p, "calls", "inputs.csv"))
layout <- read.csv(file.path(p, "calls", "sample_hours.csv"))

# Keep the paper’s expression values and use each dataset’s own sample layout.
# Replace its q and phase columns with the matched single-series fits.
for (d in c(names(notebooks), "cartilage_wt")) {
  info <- inputs[inputs$dataset == d, ]
  path <- file.path("results/tables", info$file)
  stopifnot(nrow(info) == 1, digest::digest(file = path, algo = "sha256") == info$sha256)

  # The exported CSV includes an unnamed row index that was absent when the
  # original notebook assigned its sample labels. Exclude it before scaling.
  merged <- read.csv(path, check.names = FALSE)
  merged <- merged[, nzchar(names(merged)), drop = FALSE]
  fit <- read.csv(file.path(p, "calls", paste0("single_", d, ".csv")))
  gene_ids <- if (d == "cartilage_wt") merged$CycID else merged$Row.names
  ix <- match(gene_ids, fit$ensembl_gene_id)
  stopifnot(!anyNA(ix), !anyDuplicated(ix), length(ix)==nrow(fit))
  merged$BH.Q <- fit$rhythmic_q[ix]
  merged$phase <- fit$peak_time_hours[ix]

  sample_info <- layout[layout$dataset == d, ]
  samples <- sample_info$sample
  if (d == "cartilage_wt") {
    # Fig. 1B groups the two independent WT samples at each ZT in a single day.
    # Retain the original sample suffix because it varies across collection times.
    zt <- sample_info$elapsed_or_ZT_hour
    stopifnot(identical(as.numeric(zt), rep(seq(2, 22, 4), each = 2)),
              !anyDuplicated(samples))
    keep <- which(merged$BH.Q < 0.05)
    keep <- keep[order(merged$phase[keep], gene_ids[keep])]
    df1 <- as.matrix(merged[keep, samples, drop = FALSE])
    rownames(df1) <- gene_ids[keep]
    colnames(df1) <- sprintf("ZT%02d_%s", zt, sub("^WT_", "", samples))

    # As in the cultures, standardise each gene across all retained samples.
    scaled_df1 <- t(scale(t(df1)))
    chm1 <- Heatmap(scaled_df1, name = "Row Z", column_title = "WT cartilage",
                    cluster_columns = FALSE, cluster_rows = FALSE, show_row_names = FALSE)
  } else {
    # Use the original row scaling, phase sorting and heatmap colours.
    chunk <- read_notebook_chunks(file.path("analysis",paste0(notebooks[d],".Rmd")))$prepare_heatmap
    # The named chunk constructs chm1 before opening its first device.
    first_device_setup <- which(vapply(
      chunk,
      function(x) is.call(x) && identical(x[[1]], as.name("ensure_dir")),
      logical(1)
    ))[1]
    eval(chunk[seq_len(first_device_setup - 1L)])
  }

  # Check the values under every label against the chronological fit inputs.
  # This catches shifted columns even if the total column count is correct.
  rows <- match(rownames(df1), gene_ids)
  stopifnot(!anyNA(rows), !anyNA(colnames(df1)), !anyDuplicated(colnames(df1)),
            identical(unname(df1), unname(as.matrix(merged[rows, samples, drop = FALSE]))),
            all(is.finite(scaled_df1)))

  # Open devices here so the replay writes to the CircaCompare figure directory.
  file <- file.path(p, "figures",paste0("Fig1B_heatmap_",d))
  pdf(paste0(file,".pdf"),width=10,height=8)
  draw(chm1)
  dev.off()
  png(paste0(file,".png"),width=10,height=8,units="in",res=600)
  draw(chm1)
  dev.off()
}
