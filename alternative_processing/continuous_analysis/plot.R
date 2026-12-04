# Sourced by analyse.R after the input checks and summary calculations.
# Each panel is drawn from the same in-memory values as its corresponding table.
save_figure <- function(name, width, height, draw) {
  stem <- file.path(out, "figures", name)
  for (format in c("pdf", "png")) {
    if (format == "pdf") {
      pdf(paste0(stem, ".pdf"), width = width, height = height, useDingbats = FALSE)
    } else {
      png(paste0(stem, ".png"), width = width, height = height,
          units = "in", res = 360, type = "cairo")
    }
    tryCatch(draw(), finally = dev.off())
  }
}

dataset_colours <- c(osmo = "#176A76", dex = "#B05D34", hs = "#6F579B", cartilage_wt = "#356591")


# Draw every finite peak-to-trough estimate, using the same bin width and
# vertical scale for all four datasets. The second column magnifies 0-2 without
# changing bins or renormalising the percentages inside the zoomed window.
bin_width <- 0.1
values <- lapply(gene_tables, function(g) {
  g$peak_to_trough[g$rain_q <= rain_cutoff & is.finite(g$peak_to_trough)]
})
edges <- seq(0, ceiling(max(unlist(values))), by = bin_width)
histograms <- lapply(values, function(x) {
  h <- hist(x, breaks = edges, right = FALSE, plot = FALSE)
  stopifnot(sum(h$counts) == length(x))
  100 * h$counts / length(x)
})

draw_amplitudes <- function() {
  par(mfrow = c(4, 2), mar = c(1.55, 3.2, 2.9, 0.65), oma = c(1.8, 1.3, 1.5, 0.3),
      mgp = c(1.8, 0.3, 0), tcl = -0.2, las = 1)
  for (i in seq_along(datasets)) {
    d <- datasets[i]
    s <- amplitude_summary[i, ]
    for (upper in c(max(edges), 2)) {
      plot(NA, xlim = c(0, upper), ylim = c(0, max(unlist(histograms)) * 1.08),
           xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
      rect(head(edges, -1), 0, tail(edges, -1), histograms[[d]],
           col = dataset_colours[d], border = NA)
      abline(v = s$median_log2, lty = 2, lwd = 1.5)
      axis(1, at = pretty(c(0, upper), n = 7))
      axis(2)
      if (upper == max(edges)) {
        count <- format(s$amplitude_available, big.mark = ",")
        if (s$amplitude_undefined > 0) {
          count <- paste0(count, "/", format(s$rain_rhythmic, big.mark = ","), " finite")
        }
        mtext(sprintf("%s   (n = %s)", labels[d], count),
              3, 0.55, adj = 0, cex = 0.9, font = 2)
      } else {
        mtext(sprintf("Median %.2f     IQR %.2f-%.2f", s$median_log2, s$q25_log2, s$q75_log2),
              3, 0.55, adj = 0, cex = 0.83)
      }
      if (i == 1) mtext(if (upper == max(edges)) "Full range" else "Detail from 0 to 2",
                         3, 2.55, adj = 0, cex = 1.05, font = 2)
    }
  }
  mtext("Observed log2(peak / trough)", 1, 0.65, outer = TRUE, cex = 0.95)
  mtext("% of genes with finite amplitude", 2, 0, outer = TRUE, las = 0, cex = 0.93)
}
save_figure("rain_rhythmic_amplitudes", 9, 7.5, draw_amplitudes)


# Each panel bins paired percentiles into a 10 x 10 grid. Tied RAIN values
# share the same average rank. A concentrated diagonal indicates similar ranks.
rank_breaks <- seq(0, 100, by = 10)
bin_pairs <- function(a, b) {
  table(cut(a, rank_breaks, include.lowest = TRUE), cut(b, rank_breaks, include.lowest = TRUE))
}
bins <- lapply(pairs, function(p) {
  r <- p$ranks
  list(rain = bin_pairs(r$rain_a, r$rain_b),
       amplitude = bin_pairs(r$amplitude_a, r$amplitude_b))
})
short <- c(osmo = "Osmo", dex = "Dex", hs = "HS", cartilage_wt = "WT")
rank_colours <- colorRampPalette(c("#F4F7F5", "#AFD4C9", "#449997", "#144860"))(100)
max_count <- max(unlist(bins))

draw_ranks <- function() {
  layout(rbind(1:6, 7:12, rep(13, 6)), heights = c(1, 1, 0.28))
  par(oma = c(0.1, 0.2, 0.5, 0.2), mgp = c(1.6, 0.28, 0), tcl = -0.2)
  for (metric in c("rain", "amplitude")) {
    for (i in seq_along(pairs)) {
      par(mar = c(2.5, 2.8, 2.9, 0.55))
      s <- pair_summary[i, ]
      cells <- bins[[i]][[metric]]
      stopifnot(sum(cells) == s$shared_tested)
      centres <- head(rank_breaks, -1) + 5
      image(centres, centres, cells, col = rank_colours, zlim = c(0, max_count),
            axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i",
            xlim = c(0, 100), ylim = c(0, 100))
      axis(1, at = c(0, 50, 100), cex.axis = 0.75)
      axis(2, at = c(0, 50, 100), las = 1, cex.axis = 0.75)
      mtext(short[s$first], 1, 1.45, cex = 0.8)
      mtext(short[s$second], 2, 1.9, cex = 0.8)
      rho <- if (metric == "rain") s$rho_rain else s$rho_relative_amplitude
      title <- if (metric == "rain") "RAIN evidence" else "Relative amplitude"
      mtext(title, 3, 1.55, cex = 0.88, font = 2)
      mtext(sprintf("rho = %.3f", rho), 3, 0.4, cex = 0.82)
    }
  }
  par(mar = c(0, 1, 0, 1))
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  edges <- seq(0.38, 0.62, length.out = length(rank_colours) + 1L)
  rect(head(edges, -1), 0.54, tail(edges, -1), 0.77, col = rank_colours, border = NA)
  text(c(0.37, 0.63), 0.64, c("0", max_count), adj = c(0.5, 0.5), cex = 0.78)
  text(0.5, 0.16, "Genes per percentile bin", cex = 0.85)
}
save_figure("all_gene_rank_agreement", 13, 5.6, draw_ranks)
