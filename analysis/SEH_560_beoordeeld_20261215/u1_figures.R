# OPERATE | First ED visit | Reviewed 560 | 15 December 2026 | U1
# From OPERATE: Rscript --vanilla analysis/SEH_560_beoordeeld_20261215/u1_figures.R
# Render the exploratory univariable results only. The estimates, intervals,
# matched ROC coordinates and prediction grids come from saved aggregate CSVs.
# No individual records, fitting, testing, multiplicity adjustment or selection.
# A4 review pages with a vector PDF master and a 180 dpi raster preview of each.
options(warn = 2, stringsAsFactors = FALSE)
Sys.umask("0077")
library(ggplot2)
root <- "outputs/SEH_560_beoordeeld_20261215/univariable"
dest <- file.path(root, "figures")
cat(R.version.string, "\n")
for (p in c("ggplot2", "wesanderson", "scales")) cat(p, as.character(packageVersion(p)), "\n")

# 1. Check marker keys, sample sizes, saved limits and curve grids.
load_result <- function(name, fields) {
  path <- file.path(root, paste0(name, ".csv"))
  print(tools::md5sum(path))
  d <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8")
  d <- d[strsplit(fields, " ", fixed = TRUE)[[1]]]
  stopifnot(nrow(d) > 0, !anyNA(d), all(d$id %in% 1:21), all(nzchar(d$marker)),
            all(d$events > 0 & d$events <= 81), all(d$n > d$events & d$n - d$events <= 479))
  d
}
a <- load_result("associations", "id marker contrast n events OR lower upper")
r <- load_result("roc", "group id marker n events fpr tpr auc")
g <- load_result("curves", "id marker unit x fit lower upper spline n events")
stopifnot(nrow(a) == 22, setequal(a$id, 1:21), sum(a$id == 12) == 2,
          !anyDuplicated(a[c("id", "contrast")]), all(a$lower > 0 & a$lower <= a$OR),
          all(is.finite(a$upper) & a$OR <= a$upper))
key <- unique(a[c("id", "marker", "n", "events")])
stopifnot(nrow(key) == 21, !anyDuplicated(key$marker))
keys <- key[match(g$id, key$id), ]
stopifnot(all(g$marker == keys$marker & g$n == keys$n & g$events == keys$events),
          setequal(g$id, c(2, 4, 5, 6, 8, 9, 10, 11, 14, 16, 18)),
          !anyDuplicated(g[c("id", "x")]), all(is.finite(g$x)),
          all(g$lower >= 0 & g$upper <= 1 & g$lower <= g$fit & g$fit <= g$upper),
          all(g$spline >= 0 & g$spline <= 1), length(unique(g$unit)) > 1)
groups <- c("Primary", "Murphy subset")
stopifnot(setequal(r$group, groups), all(r$marker == key$marker[match(r$id, key$id)]),
          all(r$n == c(434, 196)[match(r$group, groups)]),
          all(r$events == c(68, 49)[match(r$group, groups)]))
for (s in split(r, list(r$group, r$id), drop = TRUE)) {
  stopifnot(length(unique(s$auc)) == 1, all(s$auc >= 0 & s$auc <= 1))
  for (v in list(s$fpr, s$tpr)) stopifnot(v[1] == 0, tail(v, 1) == 1, all(diff(v) >= 0))
}

# 2. Shared style and devices. Line patterns duplicate colour coding.
blue <- as.character(wesanderson::wes_palette("Darjeeling2"))[2]
red <- as.character(wesanderson::wes_palette("Royal1"))[2]
ink <- as.character(wesanderson::wes_palette("BottleRocket2"))[3]
base <- theme_classic(base_size = 10, base_family = "sans", base_line_size = 0.30) +
  theme(axis.text = element_text(size = 8, colour = ink),
        axis.title = element_text(size = 10, colour = ink),
        strip.background = element_blank(),
        strip.text = element_text(colour = ink, face = "bold", size = 9, lineheight = 1.15),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.title = element_text(size = 15, colour = ink, face = "bold"),
        plot.subtitle = element_text(size = 10, colour = ink, lineheight = 1.25,
                                     margin = margin(4, 0, 15, 0)),
        plot.caption = element_text(size = 9, hjust = 0, colour = ink, lineheight = 1.25,
                                    margin = margin(14, 0, 0, 0)),
        panel.spacing = grid::unit(6, "mm"), plot.margin = margin(13, 13, 13, 13, "mm"))
export <- function(p, stem, landscape = FALSE) {
  wh <- if (landscape) c(297, 210) else c(210, 297)
  path <- file.path(dest, stem)
  pdf <- paste0(path, ".pdf")
  if (isTRUE(capabilities("aqua"))) {
    grDevices::quartz(type = "pdf", file = pdf, width = wh[1]/25.4, height = wh[2]/25.4,
                      family = "Helvetica", bg = "white")
  } else {
    grDevices::cairo_pdf(pdf, width = wh[1]/25.4, height = wh[2]/25.4)
  }
  tryCatch(print(p), finally = grDevices::dev.off())
  stopifnot(system2("pdftoppm", c("-png", "-singlefile", "-r", 180, pdf, path)) == 0,
            all(file.size(c(pdf, paste0(path, ".png"))) > 0))
  cat(stem, wh, "mm\n")
}
dir.create(dest, recursive = TRUE, showWarnings = FALSE, mode = "0700")
stopifnot(nzchar(Sys.which("pdftoppm")))

# 3. Forest. Separate headers indicate clinical domains, never significance.
domains <- list("History and symptoms" = c(6, 16, 19, 3, 7, 12, 15, 17, 20),
                "Physical examination" = c(1, 13, 21),
                "Laboratory tests" = c(2, 4, 9, 8, 5, 10, 11, 14, 18))
a <- a[order(match(a$id, unlist(domains))), ]
a$y <- 26 - seq_len(nrow(a)) -
  as.integer(a$id %in% unlist(domains[2:3])) - as.integer(a$id %in% domains[[3]])
a$value <- sprintf("%.2f (%.2f to %.2f)", a$OR, a$lower, a$upper)
# Preserve which side of the null the limits fall on after rounding.
near_null <- round(a$lower, 2) == 1 | round(a$upper, 2) == 1
a$value[near_null] <- with(a[near_null, ], sprintf("%.3f (%.3f to %.3f)", OR, lower, upper))
a$count <- sprintf("%d / %d", a$events, a$n)
a$label <- paste0(a$marker, "\n", a$contrast)
# Columns use panel-relative coordinates. The odds ratio axis is logarithmic.
ticks <- 2^seq(floor(log2(min(a$lower))), ceiling(log2(max(a$upper))))
xpos <- function(or) 40 + 35 * log(or/min(ticks)) / log(max(ticks)/min(ticks))
headers <- data.frame(x = c(0, 34, 57.5, 100), h = c(0, .5, .5, 1),
                      text = c("Marker and contrast", "Cases / N", "Unadjusted odds ratio", "OR (95% CI)"))
f <- ggplot2::ggplot(a, aes(y = y)) + base +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank()) +
  annotate("segment", x = 0, xend = 100, y = c(27.5, 26.6, 1.44), yend = c(27.5, 26.6, 1.44),
           linewidth = .25, colour = ink) +
  geom_text(data = headers, aes(x = x, label = text, hjust = h), y = 27.1, inherit.aes = FALSE,
            size = 9, size.unit = "pt", fontface = "bold", colour = ink) +
  annotate("text", x = 0, y = c(26, 15, 11), label = names(domains), hjust = 0, colour = blue,
           size = 9, size.unit = "pt", fontface = "bold") +
  annotate("segment", x = xpos(1), xend = xpos(1), y = 1.44, yend = 26.6,
           linewidth = .28, linetype = "dashed", colour = "grey40") +
  geom_text(aes(label = label), x = 0, hjust = 0, lineheight = .95, colour = ink, size = 8, size.unit = "pt") +
  geom_text(aes(label = count), x = 34, colour = ink, size = 8, size.unit = "pt") +
  geom_text(aes(label = value), x = 100, hjust = 1, colour = ink, size = 8, size.unit = "pt") +
  geom_segment(aes(x = xpos(lower), xend = xpos(upper), yend = y), linewidth = .38, colour = blue) +
  geom_point(aes(x = xpos(OR)), colour = blue, size = 1.7) +
  annotate("segment", x = xpos(ticks), xend = xpos(ticks), y = 1.44, yend = 1.27, linewidth = .28) +
  annotate("text", x = xpos(ticks), y = .94, label = as.character(ticks), size = 8, size.unit = "pt") +
  scale_x_continuous(limits = c(-.3, 100.3), expand = c(0, 0)) +
  scale_y_continuous(limits = c(.6, 27.6), expand = c(0, 0)) +
  labs(title = "Markers of symptomatic gallstone disease", x = NULL, y = NULL,
       subtitle = "OPERATE   /   First emergency department visit after bariatric surgery   /   81 cases among 560 patients",
       caption = paste("Each model uses all patients with an observed marker. Both pain course contrasts use the same patients.",
                       "The dashed line marks an odds ratio of 1 on a logarithmic scale. Intervals are nominal 95% confidence intervals.",
                       "Laboratory timing relative to imaging remains uncertain. All analyses are exploratory.", sep = "\n"))
export(f, "forest")

# 4. Straight segments between saved ROC points preserve ties in binary tests.
stopifnot(setequal(r$id[r$group == groups[1]], 1:3), setequal(r$id[r$group == groups[2]], c(1, 21)))
r$panel <- factor(r$group, levels = groups,
                  labels = c("a    Primary comparison\n68 cases among 434 patients",
                             "b    Murphy subset\n49 cases among 196 patients"))
r$series <- factor(r$id, levels = c(1, 2, 3, 21))
leg <- unique(r[c("panel", "series", "marker", "auc")])
leg <- leg[order(leg$panel, leg$series), ]
leg$y <- c(.21, .14, .07, .14, .07)
roc_col <- c("1" = blue, "2" = ink, "3" = red, "21" = as.character(wesanderson::wes_palette("Moonrise2"))[4])
roc_lty <- c("1" = "solid", "2" = "42", "3" = "21", "21" = "42")
roc_plot <- ggplot2::ggplot(r) + base +
  facet_wrap(~ panel, nrow = 1) +
  geom_abline(slope = 1, intercept = 0, linewidth = .27, colour = "grey55", linetype = "dotted") +
  geom_path(aes(fpr, tpr, colour = series, linetype = series), linewidth = .43) +
  geom_point(data = subset(r, id != 2 & fpr > 0 & fpr < 1),
             aes(fpr, tpr, colour = series, shape = series), size = 2.4) +
  geom_segment(data = leg, aes(x = .36, xend = .44, y = y, yend = y, colour = series,
                               linetype = series), linewidth = .43) +
  geom_point(data = subset(leg, series != "2"), aes(x = .40, y = y, colour = series, shape = series), size = 2.4) +
  scale_shape_manual(values = c("1" = 16, "3" = 17, "21" = 15), guide = "none") +
  geom_text(data = leg, aes(x = .46, y = y, label = marker), size = 9, size.unit = "pt", hjust = 0, colour = ink) +
  geom_text(data = leg, aes(x = .97, y = y, label = sprintf("%.3f", auc)), size = 9,
            size.unit = "pt", hjust = 1, colour = ink) +
  scale_colour_manual(values = roc_col, guide = "none") +
  scale_linetype_manual(values = roc_lty, guide = "none") +
  scale_x_continuous(breaks = 0:4/4) + scale_y_continuous(breaks = 0:4/4) +
  coord_fixed(xlim = c(-.005, 1.005), ylim = c(-.005, 1.005), expand = FALSE) +
  labs(title = "Discrimination of symptomatic gallstone disease at the first emergency visit",
       subtitle = "OPERATE   /   Each panel compares single markers in the same patients. The two samples overlap.",
       x = "False positive rate (1 − specificity)", y = "Sensitivity",
       caption = paste("Numbers beside each marker give its apparent area under the ROC curve (AUC). The dotted diagonal indicates chance discrimination.",
                       "Binary markers have one operating point. Lines connect that point to the endpoints. Estimates use the development sample and lack external validation.", sep = "\n"))
export(roc_plot, "roc", TRUE)

# 5. Original measurement units, shared probability scale, no extrapolation.
g <- g[order(match(g$id, unlist(domains)), g$x), ]
g$panel <- sprintf("%s (%s)\n%d cases among %d", ifelse(g$id==16, "Time since surgery", g$marker), g$unit, g$events, g$n)
stopifnot(length(unique(g$panel)) == 11)
g$panel <- factor(g$panel, levels = unique(g$panel))
prob <- ggplot2::ggplot(g, aes(x)) + base +
  facet_wrap(~ panel, ncol = 3, scales = "free_x", axes = "all_y") +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = blue, alpha = .16) +
  geom_line(aes(y = fit, colour = "Primary model", linetype = "Primary model"), linewidth = .42) +
  geom_line(aes(y = spline, colour = "Natural cubic spline", linetype = "Natural cubic spline"), linewidth = .39) +
  scale_colour_manual(NULL, values = c("Primary model" = blue, "Natural cubic spline" = red)) +
  scale_linetype_manual(NULL, values = c("Primary model" = "solid", "Natural cubic spline" = "42")) +
  scale_y_continuous(limits = c(0, NA), labels = scales::label_percent(accuracy = 1),
                     expand = expansion(mult = c(0, .04))) +
  scale_x_continuous(n.breaks = 4) + theme(legend.position = "bottom", legend.key.width = grid::unit(13, "mm")) +
  labs(title = "Estimated probability of symptomatic gallstone disease",
       subtitle = "OPERATE   /   First emergency visit. Shading shows the pointwise 95% CI for each primary model.",
       y = "Fitted probability", x = NULL,
       caption = paste("Each panel spans the 2.5th to 97.5th percentiles of the observed marker in its original units.",
                       "The models use base-2 logarithms for bilirubin, ALT, AST, ALP, GGT, CRP and lipase. Other markers use their original scale.",
                       "The spline is a sensitivity analysis. The curves show in-sample estimates.", sep = "\n"))
export(prob, "curves")

# 6. Source counts from the 15 December 2026 cohort notes and matched ROC inputs.
subset_counts <- unique(r[c("group", "events", "n")])
subset_counts <- subset_counts[match(groups, subset_counts$group), ]
box <- data.frame(x = c(26, 76, 26, 26, 76), y = c(84, 84, 51, 15, 15),
                  title = c("Initially eligible ED cohort", "Excluded after review", "Analysis cohort",
                            "Primary ROC comparison", "Murphy subset"),
                  counts = c("567 patients", "7 initial cases", "560 patients",
                             sprintf("%d patients", subset_counts$n)),
                  detail = c("88 initial cases and 479 controls", "Removed from both outcome groups",
                             "81 cases and 479 controls",
                             with(subset_counts, sprintf("%d cases and %d controls", events, n-events))))
flow <- ggplot2::ggplot(box) + base +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank()) +
  geom_rect(aes(xmin = x-22, xmax = x+22, ymin = y-12, ymax = y+12), colour = blue,
            fill = "white", linewidth = .37) +
  geom_text(aes(x, y+6, label = title), colour = ink, fontface = "bold", size = 11, size.unit = "pt") +
  geom_text(aes(x, y, label = counts), colour = blue, fontface = "bold", size = 12, size.unit = "pt") +
  geom_text(aes(x, y-6, label = detail), colour = ink, size = 10, size.unit = "pt") +
  annotate("segment", x = c(48, 26, 26, 76), xend = c(54, 26, 26, 76),
           y = c(84, 72, 39, 33), yend = c(84, 63, 27, 27), colour = ink, linewidth = .35,
           arrow = grid::arrow(type = "closed", length = grid::unit(2, "mm"))) +
  annotate("segment", x = 26, xend = 76, y = 33, yend = 33, colour = ink, linewidth = .35) +
  labs(title = "Patient selection for the univariable analyses",
       subtitle = "OPERATE   /   Symptomatic gallstone disease at the first emergency visit after bariatric surgery",
       x = NULL, y = NULL,
       caption = paste("Each univariable association uses patients with an observed value for that marker.",
                       "ROC comparisons require all markers in the respective panel. The two samples overlap and their counts cannot be added.", sep = "\n"))
export(flow, "flow", TRUE)

# 7. Exploratory decision curves. Keep the saved threshold grid and OOB weights.
d <- load_result("thresholds", "group id marker n events method threshold net_benefit all none")
d <- d[d$method == "OOB weighted" & d$group %in% groups, ]
cuts <- (1:6)/20
stopifnot(nrow(d) == 30, !anyDuplicated(d[c("group", "id", "threshold")]),
          setequal(d$threshold, cuts), all(is.finite(d$net_benefit)),
          all(d$none == 0), all(abs(d$all - (d$events/d$n-d$threshold)/(1-d$threshold)) < 1e-10))
rk <- unique(r[c("group", "id", "marker", "n", "events", "panel")])
d <- merge(d, rk, by = c("group", "id", "marker", "n", "events"))
stopifnot(nrow(d) == 30, nrow(rk) == 5)
ref <- unique(d[c("panel", "threshold", "all", "none")])
stopifnot(nrow(ref) == 12)
draw <- rbind(data.frame(panel = ref$panel, threshold = ref$threshold, net = ref$all, strategy = "all"),
              data.frame(panel = ref$panel, threshold = ref$threshold, net = ref$none, strategy = "none"),
              data.frame(panel = d$panel, threshold = d$threshold, net = d$net_benefit, strategy = as.character(d$id)))
strategies <- c(names(roc_col), "all", "none")
draw$strategy <- factor(draw$strategy, levels = strategies)
labels <- c(key$marker[match(as.numeric(names(roc_col)), key$id)], "Prioritise all", "Prioritise none")
decision <- ggplot2::ggplot(draw, aes(threshold, 100 * net, colour = strategy, shape = strategy, linetype = strategy)) +
  base + facet_wrap(~ panel, nrow = 1) +
  geom_line(linewidth = .42) + geom_point(size = 2.5, stroke = .7) +
  scale_colour_manual(NULL, labels = labels, values = c(roc_col, all = "grey35", none = "grey40")) +
  scale_linetype_manual(NULL, labels = labels, values = c(roc_lty, all = "6212", none = "dotted")) +
  scale_shape_manual(NULL, labels = labels, values = c("1"=16, "2"=5, "3"=2, "21"=0, all=4, none=3)) +
  scale_x_continuous(breaks = cuts, labels = scales::label_percent(accuracy = 1)) +
  scale_y_continuous(breaks = (-4:4)*5) +
  theme(legend.position = "bottom", legend.key.width = grid::unit(13, "mm")) +
  labs(title = "Net benefit of prioritising patients for biliary investigation",
       subtitle = "OPERATE   /   Exploratory decision curves for two overlapping samples at the first emergency visit",
       x = "Probability threshold for prioritising investigation", y = "Net benefit per 100 patients",
       caption = paste("Each patient contributes equally across their out-of-bag predictions. Points show the six thresholds evaluated. Lines connect these estimates.",
                       "The reference strategies prioritise everyone or no one. The thresholds are hypothetical and do not establish clinical recommendations.", sep = "\n"))
export(decision, "decision", TRUE)
