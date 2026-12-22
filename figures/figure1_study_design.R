# Figure 1: study design and analysis pipeline (base graphics; no data are read).
# Primary output: font-embedded vector PDF; companions: 600-ppi TIFF and PNG preview.
# Figure files go to out_dir; the element table and SVG go to src_dir.
out_dir <- "<local figure folder>"  # local folder outside this repository; set before running
src_dir <- "<local working folder>"  # local folder outside this repository; set before running
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(src_dir, recursive = TRUE, showWarnings = FALSE)

ink <- "#202B36"
muted <- "#506070"
line <- "#8B98A5"
border <- "#C6CFD8"
blue <- "#365D87"
orange <- "#AD5929"
green <- "#39765E"

# Element table (figure1_elements.csv; also used for the fit check below): positions in points on the
# 540 x 441 pt canvas.
elements <- list()
recording <- FALSE
record <- function(kind, x1, y1, x2, y2, text = "", font_pt = 0, bold = FALSE,
                   color = ink, fill = "none", line_pt = 0, dashed = FALSE,
                   align = "center", arrow = FALSE) {
  if (!recording) return(invisible(NULL))
  elements[[length(elements) + 1]] <<- data.frame(
    kind = kind, x1 = x1 * 540 / 1600, y1 = y1 * 441 / 980,
    x2 = x2 * 540 / 1600, y2 = y2 * 441 / 980,
    text = text, font_pt = font_pt, bold = bold, color = color, fill = fill,
    line_pt = line_pt, dashed = dashed, align = align, arrow = arrow,
    stringsAsFactors = FALSE)
}
label <- function(x, y, s, size = 1, bold = FALSE, col = ink, adj = 0.5) {
  fs <- max(8, size * 10)
  graphics::text(x, y, s, cex = fs / 10, font = if (bold) 2 else 1,
       col = col, adj = c(adj, 0.5), family = "Arial")
  w <- max(strwidth(strsplit(s, "\\n")[[1]], cex = fs / 10,
                    font = if (bold) 2 else 1, family = "Arial"))
  nlines <- length(strsplit(s, "\\n")[[1]])
  # Text box height for the element table, with room for font ascent and descent.
  h <- nlines * fs * 1.13 * 980 / 441
  pad <- 2 * 1600 / 540
  record("text", x - w * adj - if (adj == 0) 0 else pad, y - h / 2,
         x + w * (1 - adj) + if (adj == 0) 2 * pad else pad, y + h / 2,
         text = s, font_pt = fs, bold = bold, color = col,
         align = if (adj == 0) "left" else "center")
}
box <- function(x1, y1, x2, y2, fill = "white", edge = border, lwd = 1) {
  graphics::rect(x1, y1, x2, y2, col = fill, border = edge, lwd = lwd)
  record("rect", x1, y1, x2, y2, color = if (is.na(edge)) "none" else edge,
         fill = fill, line_pt = if (is.na(edge)) 0 else lwd * 0.75)
}
segments <- function(x0, y0, x1, y1, col = muted, lwd = 1, ...) {
  graphics::segments(x0, y0, x1, y1, col = col, lwd = lwd, ...)
  record("line", x0, y0, x1, y1, color = col, line_pt = lwd * 0.75)
}
flow <- function(x, y, col = muted, dashed = FALSE, lwd = 1.2) {
  n <- length(x)
  if (n > 2) graphics::lines(x[seq_len(n - 1)], y[seq_len(n - 1)],
                   col = col, lwd = lwd, lty = if (dashed) 2 else 1)
  graphics::arrows(x[n - 1], y[n - 1], x[n], y[n], length = 0.050,
         angle = 25, code = 2, col = col, lwd = lwd,
         lty = if (dashed) 2 else 1)
  for (i in seq_len(n - 1)) record("line", x[i], y[i], x[i + 1], y[i + 1],
       color = col, line_pt = lwd * 0.75, dashed = dashed, arrow = i == n - 1)
}
phase <- function(x1, y1, x2, y2, n, title, subtitle = NULL) {
  box(x1, y1, x2, y2, fill = "#FAFBFC", edge = border)
  box(x1, y1, x1 + 43, y1 + 43, fill = blue, edge = blue)
  label(x1 + 21.5, y1 + 22, n, 1.05, TRUE, "white")
  label(x1 + 59, y1 + 22, title, 1.01, TRUE, adj = 0)
  if (!is.null(subtitle)) label(x1 + 59, y1 + 46, subtitle, .80, col = muted, adj = 0)
}

# Phase 3 inner column: left and right edges and centre.
p3l <- 700
p3r <- 1518
p3c <- (p3l + p3r) / 2

draw_figure <- function() {
  par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", family = "Arial")
  plot.new()
  plot.window(xlim = c(0, 1600), ylim = c(980, 0))
  box(0, 0, 1600, 980, fill = "white", edge = NA)
  label(36, 31, "Study design and analysis pipeline", 1.35, TRUE, adj = 0)
  label(36, 64,
        "Independent analysis at each hospital and for each laboratory panel",
        .91, col = muted, adj = 0)

  phase(36, 98, 580, 428, "1", "Cohorts and patient-level split")
  phase(36, 470, 580, 952, "2", "Training-only ratio selection")
  phase(650, 98, 1564, 952, "3", "Simulation, input comparison, and evaluation")

  # Phase 1: name all three patient-level data partitions.
  box(72, 156, 544, 217, fill = "#F0F5FB", edge = blue)
  label(308, 176, "Routine laboratory panels", .97, TRUE)
  label(308, 201, "CBC / LFT / TFT", .91)
  flow(c(308, 308), c(217, 241))
  box(72, 241, 544, 302)
  label(308, 261, "Identity-reconciled daily visits", .96, TRUE)
  label(308, 284, "Complete panels, one per patient per day", .83)
  flow(c(308, 308), c(302, 326))
  box(72, 326, 544, 398)
  label(308, 346, "Patient-level split", .99, TRUE)
  label(308, 373, "Training 64% | Validation 16% | Test 20%", .83)
  flow(c(308, 308, 86, 86, 100), c(398, 449, 449, 559, 559), col = blue)
  label(193, 437, "Training only", .78, TRUE, blue)

  # Each partition feeds simulation separately, not pooled across splits.
  flow(c(544, 614, 614, p3l), c(362, 362, 184, 184))

  # Phase 2: candidate construction precedes ICC calculation and ranking.
  box(100, 530, 544, 589)
  label(322, 550, "Serial training visits", .96, TRUE)
  label(322, 573, "No validation or test data", .84, col = muted)
  flow(c(322, 322), c(589, 616))
  box(100, 616, 544, 675)
  label(322, 636, "Construct candidate log-ratios", .96, TRUE)
  label(322, 660, "91 CBC / 28 LFT / 3 TFT", .88)
  flow(c(322, 322), c(675, 702))
  box(100, 702, 544, 761)
  label(322, 722, "Estimate ICC for each log-ratio", .94, TRUE)
  label(322, 745, "Rank eligible ratios by ICC(1,1)", .79)
  flow(c(322, 322), c(761, 789))
  box(100, 789, 544, 858, fill = "#FCF2E8", edge = orange, lwd = 1.25)
  label(322, 811, "Select highest-ICC ratios", .94, TRUE)
  label(322, 837, "CBC and LFT: 10 each | TFT: all 3", .82)
  label(308, 901, "Fixed ratio list for training,\nvalidation, and test records", .86, col = muted)

  # Phase 3: index visits and pairing are performed within each split.
  box(p3l, 151, p3r, 218)
  label(p3c, 172, "One index visit per patient in each split", .96, TRUE)
  label(p3c, 198, "Latest complete panel with at least 2 eligible prior panels", .85)
  flow(c(p3c, p3c), c(218, 241))
  box(p3l, 241, p3r, 287)
  label(p3c, 264, "Pair patients by index date and visit type", .94, TRUE)
  flow(c(p3c, p3c), c(287, 309))

  # Explicit illustration of two non-swapped and two simulated records per pair:
  # each record = one patient's prior panel, demographic and ordering data + an index panel.
  lc <- 903.5   # non-swapped column centre
  rc <- 1314.5  # simulated column centre
  box(p3l, 309, p3r, 481)
  label(p3c, 329, "Exchange index panels between patients A and B", .87, TRUE)
  label(p3c, 354, "Each keeps their own prior panel, demographic and ordering data", .80)
  label(lc, 381, "Non-swapped records", .88, TRUE, blue)
  label(rc, 381, "Simulated WBIT records", .88, TRUE, orange)
  label(lc, 407, "Prior panel A + index panel A", .85)
  label(lc, 433, "Prior panel B + index panel B", .85)
  flow(c(1085, 1133), c(407, 407), col = line)
  flow(c(1085, 1133), c(433, 433), col = line)
  label(rc, 407, "Prior panel A + index panel B", .85)
  label(rc, 433, "Prior panel B + index panel A", .85)
  label(p3c, 459, "Per pair: 2 non-swapped + 2 simulated records (50% each)", .79, col = muted)
  flow(c(p3c, p3c), c(481, 505))

  # One shared box for the compared inputs, then the two detectors.
  box(p3l, 505, p3r, 631)
  label(p3c, 526, "Compare inputs on the same records and pairs", .85, TRUE)
  segments(p3l + 15, 547, p3r - 15, 547, col = border, lwd = .8)
  box(p3l + 1, 582, p3r - 1, 630, fill = "#FCF2E8", edge = NA)
  label(p3l + 20, 565, "Conventional", .91, TRUE, adj = 0)
  label(p3l + 280, 565, "Index \u2212 most recent eligible prior value", .81, adj = 0)
  label(p3l + 20, 607, "Ratio-augmented", .91, TRUE, adj = 0)
  label(p3l + 280, 607, "Conventional + selected log-ratio changes", .81, adj = 0)
  flow(c(544, 615, 615, p3l), c(823, 823, 607, 607), col = orange, dashed = TRUE)

  # Both detectors compare both input configurations; neither compares detectors.
  gap <- 36
  dw <- (p3r - p3l - gap) / 2
  nn_c <- p3l + dw / 2
  rb_c <- p3r - dw / 2
  segments(p3c, 631, p3c, 648, col = muted, lwd = 1.2)
  segments(nn_c, 648, rb_c, 648, col = muted, lwd = 1.2)
  flow(c(nn_c, nn_c), c(648, 668))
  flow(c(rb_c, rb_c), c(648, 668))
  box(p3l, 668, p3l + dw, 740, fill = "#F0F7F3", edge = green)
  label(nn_c, 692, "Neural network", .90, TRUE)
  label(nn_c, 723, "Conventional vs ratio-augmented", .80)
  box(p3r - dw, 668, p3r, 740, fill = "#F0F7F3", edge = green)
  label(rb_c, 692, "Rule-based delta check", .91, TRUE)
  label(rb_c, 723, "Conventional vs ratio-augmented", .80)
  segments(nn_c, 740, nn_c, 752, col = muted, lwd = 1.2)
  segments(rb_c, 740, rb_c, 752, col = muted, lwd = 1.2)
  segments(nn_c, 752, rb_c, 752, col = muted, lwd = 1.2)
  flow(c(p3c, p3c), c(752, 764))

  box(p3l, 764, p3r, 942)
  tx <- p3l + 175
  label(p3l + 20, 792, "Training", .85, TRUE, adj = 0)
  label(tx, 781, "Neural networks: non-swapped + simulated records", .80, adj = 0)
  label(tx, 802, "Preprocessing / rule scaling: non-swapped training records", .80, adj = 0)
  segments(p3l + 15, 818, p3r - 15, 818, col = border, lwd = .7)
  label(p3l + 20, 844, "Validation", .85, TRUE, adj = 0)
  label(tx, 834, "Thresholds from non-swapped validation records", .80, adj = 0)
  label(tx, 854, "(specificity \u226599%)", .80, adj = 0)
  segments(p3l + 15, 870, p3r - 15, 870, col = border, lwd = .7)
  label(p3l + 20, 886, "Test", .85, TRUE, adj = 0)
  label(tx, 886, "AUROC and \u0394AUROC (ratio-augmented \u2212 conventional)", .80, adj = 0)
  label(tx, 906, "Paired bootstrap of patient pairs (2,000 resamples)", .80, adj = 0)
  label(tx, 926, "Sensitivity / specificity at validation thresholds", .77, adj = 0)

}

# Render directly at the intended design size; no raster upsampling.
if (!capabilities("cairo")) stop("Cairo is required for font-embedded PDF output.")
cairo_pdf(file.path(out_dir, "Figure 1.pdf"),
          width = 7.5, height = 6.125, pointsize = 10, family = "Arial",
          bg = "white", fallback_resolution = 600)
recording <- TRUE
draw_figure()
recording <- FALSE
dev.off()
element_table <- do.call(rbind, elements)
write.csv(element_table, file.path(src_dir, "figure1_elements.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# Fit check: every text element must lie inside the innermost box that holds it.
txt <- element_table[element_table$kind == "text", ]
rct <- element_table[element_table$kind == "rect", ]
tol <- 0.5
for (i in seq_len(nrow(txt))) {
  t <- txt[i, ]
  cx <- (t$x1 + t$x2) / 2; cy <- (t$y1 + t$y2) / 2
  inside <- rct[rct$x1 <= cx & rct$x2 >= cx & rct$y1 <= cy & rct$y2 >= cy, ]
  inside <- inside[(inside$x2 - inside$x1) < 539, ]
  if (nrow(inside) == 0) next
  b <- inside[which.min((inside$x2 - inside$x1) * (inside$y2 - inside$y1)), ]
  if (t$x1 < b$x1 - tol || t$x2 > b$x2 + tol)
    cat(sprintf("FIT WARNING: '%s' [%.1f-%.1f pt] exceeds box [%.1f-%.1f pt]\n",
                gsub("\n", " / ", t$text), t$x1, t$x2, b$x1, b$x2))
}

png(file.path(out_dir, "Figure 1.png"), width = 2250, height = 1838,
    res = 300, pointsize = 10, type = "cairo", family = "Arial", bg = "white")
draw_figure()
dev.off()
tiff(file.path(out_dir, "Figure 1.tif"), width = 4500, height = 3675,
     res = 600, pointsize = 10, type = "cairo", family = "Arial",
     compression = "lzw", bg = "white")
draw_figure()
dev.off()
svg(file.path(src_dir, "Figure 1.svg"), width = 7.5, height = 6.125,
    pointsize = 10, family = "Arial", bg = "white")
draw_figure()
dev.off()
cat("Figure 1 written (PDF, PNG, TIFF, SVG); element table:", nrow(element_table), "rows\n")
