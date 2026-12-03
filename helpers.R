### helpers.R -- plotting and text helpers for dashboard.qmd
### Everything here is a plain function of the precomputed bundle `d`
### (dashboard_data.rds) and two pipeline codes `a`, `b` (e.g. "PT", "NPL").
###
### Pipeline codes:  P = Potato (host) reads KEPT,  NP = No Potato (host reads REMOVED)
###                  T = Targeted DB, S = Standard DB, L = Comprehensive ("Large") DB

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })

# ------------------------------------------------------------------ names / palettes
pipe_code  <- function(host, db) paste0(if (host == "removed") "NP" else "P",
                                        c(targeted = "T", standard = "S", comprehensive = "L")[[db]])
host_word  <- function(code) if (startsWith(code, "NP")) "host removed" else "host kept"
db_word    <- function(code) c(T = "targeted", S = "standard", L = "comprehensive")[[substring(code, nchar(code))]]
pipe_label <- function(code) paste0(code, " (", host_word(code), ", ", db_word(code), " DB)")

# Exhibit palette (purple -> orange): #595c94 #815ea2 #ab5ca4 #d3599a #f35c84 #ff6b66 #ff8541 #ffa600
pal8 <- c("#595c94", "#815ea2", "#ab5ca4", "#d3599a", "#f35c84", "#ff6b66", "#ff8541", "#ffa600")
col_treatment <- c("Mock inoculated" = "#595c94", Pectobacterium = "#f35c84", Verticillium = "#ffa600")
col_pipe      <- c(A = "#815ea2", B = "#d3599a", C = "#ff8541")
col_flow      <- c("Unclassified" = "#d6d2e2", "Classified" = "#d3599a")
col_tier      <- c("Essentially undetected" = "#ff6b66", "Weak/ambiguous signal" = "#ffa600",
                   "Clearly detected"       = "#595c94")
shape_tier    <- c("Essentially undetected" = 4, "Weak/ambiguous signal" = 17, "Clearly detected" = 16)

make_genus_pal <- function(top) {
  # Genera need colours that are easy to tell apart side by side, so the exhibit purples/pinks/oranges are mixed with
  # a few darker, lighter and teal tones of the same family. The two pathogens keep their treatment colours.
  others <- c("#595c94", "#2a9d8f", "#c9b8e6", "#ff8541", "#8e3b8c", "#9fd8cc", "#d9a7c7", "#3f6f8f", "#f2d49b", "#7a7a7a")
  pal <- function(g) { o <- setdiff(g, names(col_treatment)); p <- setNames(others[seq_along(o)], o)
                       c(p, col_treatment[intersect(g, names(col_treatment))])[g] }
  c(pal(top$Bacteria), pal(top$Fungi), Other = "grey80")
}

TITLE_PT <- 14; CAPTION_PT <- 9.5
# Wrap text to the real width of the figure being drawn (the open device), so titles and captions use the full width.
fit_wrap <- function(x, pt, face = "plain", margin_in = 0.5) {
  x <- as.character(x); if (!nzchar(x)) return(x)
  w_in <- tryCatch(grDevices::dev.size("in")[1], error = function(e) 8) - margin_in
  wd <- function(t) grid::convertWidth(grid::grobWidth(grid::textGrob(t, gp = grid::gpar(fontsize = pt, fontface = face))), "in", valueOnly = TRUE) * 1.04
  out <- character()
  for (para in strsplit(x, "\n", fixed = TRUE)[[1]]) {
    line <- ""
    for (w in strsplit(para, " ", fixed = TRUE)[[1]]) {
      cand <- if (nzchar(line)) paste(line, w) else w
      if (nzchar(line) && wd(cand) > w_in) { out <- c(out, line); line <- w } else line <- cand }
    out <- c(out, line) }
  paste(out, collapse = "\n")
}
ttl <- function(x) fit_wrap(x, TITLE_PT, "bold")
cap <- function(x) fit_wrap(x, CAPTION_PT)
theme_exhibit <- function(base = 12) {
  theme_bw(base_size = base) +
    theme(strip.background = element_rect(fill = "#595c94"),
          strip.text       = element_text(colour = "white", face = "bold", size = base),
          panel.grid.minor = element_blank(),
          plot.title       = element_text(face = "bold", size = TITLE_PT, hjust = 0.5, lineheight = 1.1, margin = margin(b = 8)),
          plot.caption     = element_text(colour = "grey25", size = CAPTION_PT, hjust = 0, lineheight = 1.15, margin = margin(t = 8)),
          plot.caption.position = "plot",
          legend.text      = element_text(size = base - 4),
          legend.title     = element_text(face = "bold"),
          plot.title.position = "plot",              # title is centred over the whole figure, caption sits underneath it
          plot.margin      = margin(6, 20, 6, 6))    # room so the last axis label is not clipped
}

tag_of    <- function(codes) LETTERS[seq_along(codes)]
host_cap  <- function(code) if (startsWith(code, "NP")) "Host removed" else "Host kept"
db_cap    <- function(code) paste0(tools::toTitleCase(db_word(code)), " DB")
desc_lab  <- function(code) paste0(host_cap(code), ", ", db_cap(code))
# "A: " / "B: " prefixes are only added when the same pipeline is chosen twice (so panels stay distinguishable)
dup_pre   <- function(codes) if (anyDuplicated(codes)) paste0(tag_of(codes), ": ") else rep("", length(codes))
# Shortest label that still tells the chosen pipelines apart
short_lab <- function(codes) {
  hs <- vapply(codes, host_cap, ""); ds <- vapply(codes, db_cap, "")
  paste0(dup_pre(codes), if (length(unique(hs)) == 1) ds else if (length(unique(ds)) == 1) hs else vapply(codes, desc_lab, ""))
}
panel_levels <- function(codes) paste0(dup_pre(codes), vapply(codes, host_cap, ""), "\n", vapply(codes, db_cap, ""))
# Stack the rows of every selected pipeline into one data frame with a `Panel` factor
# (one panel per selected pipeline, in the order chosen).
add_panels <- function(df, codes, by = "Group") {
  lv <- panel_levels(codes)
  out <- bind_rows(lapply(seq_along(codes), function(i) mutate(filter(df, .data[[by]] == codes[i]), Panel = lv[i])))
  mutate(out, Panel = factor(Panel, levels = lv))
}
message_plot <- function(txt) ggplot() + annotate("text", x = 0, y = 0, label = txt, size = 7, colour = "grey30") +
  theme_void()
fmt_n   <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_pct <- function(x, dp = 1) paste0(formatC(x, format = "f", digits = dp), "%")
dom_types <- function(dom) if (dom == "both") c("Bacteria", "Fungi") else dom
dom_word  <- function(dom) c(both = "bacterial and fungal", Bacteria = "bacterial", Fungi = "fungal")[[dom]]

# ------------------------------------------------------------------ figure titles = conclusions
# Every figure title states what the figure shows, worked out from the data and the current selection;
# the subtitle only describes how to read the figure.
wrap_title <- function(x, width = 64) paste(strwrap(x, width), collapse = "\n")
pct1 <- function(x) ifelse(x < 10, sprintf("%.1f%%", x), sprintf("%.0f%%", x))
adj  <- c(Bacteria = "bacterial", Fungi = "fungal")

title_rate <- function(d, codes) {
  m <- d$meta %>% filter(Group %in% codes) %>% group_by(Group) %>% summarise(p = mean(Pct_Classified), .groups = "drop")
  v <- setNames(m$p[match(codes, m$Group)], codes); lab <- vapply(codes, function(cd) paste0(db_cap(cd), ", ", tolower(host_cap(cd))), "")
  kept <- !startsWith(codes, "NP"); db <- substring(codes, nchar(codes)); i <- order(v, decreasing = TRUE)
  pairs <- intersect(db[kept], db[!kept])
  if (length(pairs)) {   # host depletion is the largest effect on the classified share (manuscript Fig. 2A)
    dif <- sapply(pairs, function(l) v[!kept & db == l] - v[kept & db == l])
    if (all(dif > 0)) return(sprintf("Host depletion raises the percentage of classified reads by %.1f points on average", mean(dif)))
    if (all(dif < 0)) return(sprintf("Host depletion lowers the percentage of classified reads by %.1f points on average", -mean(dif)))
  }
  if (all(kept) || all(!kept)) {
    h <- if (all(kept)) "kept" else "removed"
    if (diff(range(v)) < 2) sprintf("With host reads %s, the databases classify a similar share of reads (about %s)", h, pct1(mean(v)))
    else sprintf("With host reads %s, the percentage classified ranges from %s to %s across databases", h, pct1(min(v)), pct1(max(v)))
  }
  else if (length(codes) == 2) sprintf("%s classifies more reads than %s (%s vs. %s)", lab[i[1]], lab[i[2]], pct1(v[i[1]]), pct1(v[i[2]]))
  else sprintf("%s classifies the most reads (%s) and %s the fewest (%s)", lab[i[1]], pct1(v[i[1]]), lab[i[length(i)]], pct1(v[i[length(i)]]))
}
title_flow <- function(d, codes) {   # mean share of the reads each pipeline analyses that gets classified
  v <- vapply(codes, function(cd) mean(d$meta$Pct_Classified[d$meta$Group == cd]), 0)
  kept <- !startsWith(codes, "NP"); db <- substring(codes, nchar(codes))
  rng <- function(x) if (diff(range(x)) < 1) pct1(mean(x)) else paste0(pct1(min(x)), " to ", pct1(max(x)))
  pair <- sapply(intersect(db[kept], db[!kept]), function(l) v[!kept & db == l] > v[kept & db == l])
  if (length(pair) && all(pair)) "Removing host reads raises the share of reads that can be classified"
  else if (length(pair)) "Removing host reads does not always raise the share of reads classified"
  else if (all(kept)) sprintf("Without host removal, %s%s of the reads are classified", if (max(v) < 50) "only " else "", rng(v))
  else sprintf("After host removal, %s of the remaining reads are classified", rng(v))
}
dom_dominant <- function(d, code, tt) {   # most abundant named genus (excluding "Other") averaged over the 13 samples
  x <- d$stack_df %>% filter(Group == code, TaxonType == tt, Genus != "Other") %>%
    group_by(Genus) %>% summarise(m = mean(RelAbund), .groups = "drop") %>% arrange(desc(m))
  if (nrow(x)) as.character(x$Genus[1]) else NA_character_
}
title_pick <- function(d, codes, dom) {
  tt <- dom_types(dom)
  agree <- sapply(tt, function(t) length(unique(vapply(codes, dom_dominant, "", d = d, tt = t))) == 1)
  w <- adj[tt]; same_db <- length(unique(substring(codes, nchar(codes)))) == 1; same_host <- length(unique(startsWith(codes, "NP"))) == 1
  cause <- if (same_db) "Host handling" else if (same_host) "Database choice" else "Pipeline choice"
  if (all(agree)) sprintf("All selected pipelines agree on the dominant %s genus", paste(w, collapse = " and "))
  else if (!any(agree)) sprintf("%s changes the dominant %s genus", cause, paste(w, collapse = " and "))
  else sprintf("%s changes the dominant %s genus but not the %s one", cause, w[!agree], w[agree])
}
title_hostgrid <- function(d, dom) {
  if (dom == "Fungi") {   # signal strength: samples with a "strong" fungal signal, host kept vs removed, summed over the three databases
    k <- sum(sapply(c("PT", "PS", "PL"), strong_n, d = d, tt = "Fungi")); r <- sum(sapply(c("NPT", "NPS", "NPL"), strong_n, d = d, tt = "Fungi"))
    if (r > k) return("For fungi removing host reads increased the detection of the pathogen signal")
  }
  ch <- sapply(c("T", "S", "L"), function(l) bar_change(d, paste0("P", l), paste0("NP", l), dom))
  nm <- c(T = "targeted", S = "standard", L = "comprehensive")
  sig <- names(ch)[ch >= 0.05]; top <- nm[[names(which.max(ch))]]
  w <- c(Bacteria = "bacteria", Fungi = "fungi")[[dom]]
  if (!length(sig)) sprintf("Removing host reads leaves the conclusions for %s unchanged in every database", w)
  else if (length(sig) == 1) sprintf("Removing host reads changes potential diagnostic conclusions for %s only in the %s database", w, nm[[sig]])
  else if (length(sig) == 2) sprintf("Removing host reads changes potential diagnostic conclusions for %s in the %s and %s databases, most in the %s",
                                     w, nm[[sig[1]]], nm[[sig[2]]], top)
  else sprintf("Removing host reads changes potential diagnostic conclusions for %s in all three databases, most in the %s", w, top)
}
spot_detected <- function(d, codes, genus) {   # clearly detected = at least 10x more reads in infected than in mock-inoculated samples
  vapply(codes, function(cd) {
    i <- spot_mean(d, cd, genus, genus); h <- spot_mean(d, cd, genus, "Mock inoculated")
    !is.na(i) && i > 0 && (is.na(h) || h == 0 || i / h >= 10)
  }, TRUE)
}
spot_none <- function(d, codes, genus) codes[sapply(codes, function(cd) spot_mean(d, cd, genus, genus) == 0)]
title_spot <- function(d, codes, genus) {
  k <- sum(spot_detected(d, codes, genus)); n <- length(codes); none <- spot_none(d, codes, genus)
  post <- if (k == n) " is clearly detected by all selected pipelines"
          else if (k == 0) " is not clearly detected by any selected pipeline"
          else sprintf(" is clearly detected by %d of %d pipelines", k, n)
  bquote(bolditalic(.(genus)) * bold(.(post)))
}
spot_note <- function(d, codes, genus) {   # caption notes taken from the manuscript, shown only when the database in question is on screen
  db <- substring(codes, nchar(codes)); out <- character()
  if ("T" %in% db) out <- c(out, "The targeted database contains only Pectobacterium and Verticillium, so both genera are reported in every sample, mock-inoculated ones included.")
  if ("S" %in% db && genus == "Verticillium") out <- c(out, "The standard database (PlusPF) has no Verticillium genomes, so it cannot assign reads to this genus.")
  none <- spot_none(d, codes, genus)
  if (length(none)) out <- c(out, if (length(none) == length(codes)) "No reads were assigned to this genus in any selected pipeline." else sprintf("No reads were assigned to this genus in %d of the selected pipelines.", length(none)))
  paste(out, collapse = " ")
}
gpa_separation <- function(d, threshold = 0.25) {   # silhouette of the three treatments in each pipeline's sample map
  g <- d$gpa_res$df %>% left_join(distinct(d$meta, sample, Treatment), by = "sample")
  sapply(d$group_levels, function(cd) {
    df <- g[g$Group == cd, ]; D <- as.matrix(dist(df[, c("x", "y")])); tr <- as.character(df$Treatment)
    s <- sapply(seq_len(nrow(df)), function(i) {
      a <- mean(D[i, tr == tr[i] & seq_along(tr) != i])
      b <- min(sapply(setdiff(unique(tr), tr[i]), function(o) mean(D[i, tr == o])))
      (b - a) / max(a, b) })
    all(tapply(s, tr, mean) > threshold)
  })
}
pecto_separation <- function(d, threshold = 0.25) {   # does Pectobacterium separate from the other samples in each pipeline's map?
  g <- d$gpa_res$df %>% left_join(distinct(d$meta, sample, Treatment), by = "sample")
  sapply(d$group_levels, function(cd) {
    df <- g[g$Group == cd, ]; D <- as.matrix(dist(df[, c("x", "y")])); tr <- ifelse(df$Treatment == "Pectobacterium", "P", "R")
    s <- sapply(seq_len(nrow(df)), function(i) { a <- mean(D[i, tr == tr[i] & seq_along(tr) != i]); b <- mean(D[i, tr != tr[i]]); (b - a) / max(a, b) })
    all(tapply(s, tr, mean) > threshold)
  })
}
describe_pipes <- function(cds) {   # "the targeted database with or without host reads, and the standard database after host removal"
  dbn <- c(T = "targeted", S = "standard", L = "comprehensive"); out <- character()
  for (l in c("T", "S", "L")) {
    h <- c(kept = paste0("P", l) %in% cds, removed = paste0("NP", l) %in% cds)
    if (all(h)) out <- c(out, sprintf("the %s database with or without host reads", dbn[[l]]))
    else if (h[["kept"]]) out <- c(out, sprintf("the %s database with host reads kept", dbn[[l]]))
    else if (h[["removed"]]) out <- c(out, sprintf("the %s database after host removal", dbn[[l]]))
  }
  if (length(out) > 1) paste0(paste(out[-length(out)], collapse = ", "), " and ", out[length(out)]) else out
}
title_gpa <- function(d) {
  n <- length(d$group_levels); sp <- sum(pecto_separation(d)); sep <- names(which(gpa_separation(d)))
  a <- if (sp == n) "Pectobacterium separates from the other samples in every pipeline" else sprintf("Pectobacterium separates from the other samples in %d of %d pipelines", sp, n)
  if (length(sep) == n) paste0(a, ", and so do all three treatments")
  else if (!length(sep)) paste0(a, ", but no pipeline separates all three treatments")
  else paste0(a, ", but all three treatments separate only with ", describe_pipes(sep))
}
mantel_kinds <- function(d) {   # mean Mantel r for pipeline pairs that differ in host handling only, database only, or both
  m <- d$mantel_df %>% mutate(A = as.character(A), B = as.character(B)) %>% filter(A < B)
  db <- function(x) substring(x, nchar(x)); host <- function(x) startsWith(x, "NP")
  m$kind <- ifelse(db(m$A) == db(m$B), "host", ifelse(host(m$A) == host(m$B), "db", "both"))
  c(all = mean(m$r), tapply(m$r, m$kind, mean))
}
host_r <- function(d) {   # Mantel r between the host-kept and host-removed pipeline of each database
  sapply(c(targeted = "T", standard = "S", comprehensive = "L"), function(l) {
    m <- d$mantel_df; m$A <- as.character(m$A); m$B <- as.character(m$B)
    m$r[(m$A == paste0("P", l) & m$B == paste0("NP", l)) | (m$A == paste0("NP", l) & m$B == paste0("P", l))][1] })
}
title_mantel <- function(d) {
  hr <- host_r(d); hi <- which.max(hr)
  if (hr[[hi]] >= 0.9 && all(hr[-hi] < 0.8)) {
    o <- order(hr[-hi])
    sprintf("Host removal reshapes sample relationships in the %s (r = %.2f) and %s (r = %.2f) databases, but hardly in the %s one (%.2f)",
            names(hr[-hi])[o[1]], hr[-hi][[o[1]]], names(hr[-hi])[o[2]], hr[-hi][[o[2]]], names(hr)[hi], hr[[hi]])
  } else {
    k <- mantel_kinds(d)
    sprintf("Pipelines agree %s (average r = %.2f), least when database and host handling both differ (%.2f)",
            if (k[["all"]] >= 0.8) "strongly" else if (k[["all"]] >= 0.6) "only moderately" else "weakly", k[["all"]], k[["both"]])
  }
}

# ------------------------------------------------------------------ tiles (HTML)
tile <- function(label, value, sub = NULL, cls = "a")
  htmltools::div(class = paste("stat-tile", cls),
                 htmltools::div(class = "stat-label", label),
                 htmltools::div(class = paste("stat-value", if (nchar(value) > 10) "long"), value),
                 if (!is.null(sub)) htmltools::div(class = "stat-sub", sub))
# One column of tiles per selected pipeline; `fn(code, cls)` returns a list of tiles.
tile_cols <- function(codes, fn, heads = NULL) {
  tg <- tag_of(codes); pre <- dup_pre(codes)
  htmltools::div(class = paste0("tile-cols n", length(codes)),
    lapply(seq_along(codes), function(i)
      htmltools::div(class = paste("tile-col", tolower(tg[i])),
        htmltools::div(class = "tile-head", if (is.null(heads)) paste0(pre[i], desc_lab(codes[i])) else heads[i]),
        htmltools::div(class = "tile-grid", fn(codes[i], tolower(tg[i]))))))
}

# ------------------------------------------------------------------ PAGE 1: reads
reads_summary <- function(d, code) {
  m  <- d$meta[d$meta$Group == code, ]
  list(total = mean(m$TotalReads), classified = mean(m$ClassifiedReads),
       pct = mean(m$Pct_Classified), genera = length(d$genus_sets[[code]]))
}
tiles_reads <- function(d, codes) tile_cols(codes, function(code, cls) {
  s <- reads_summary(d, code)
  list(tile("Reads entering classification", fmt_n(s$total), "per sample, on average", cls),
       tile("Reads classified", fmt_n(s$classified), "per sample, on average", cls),
       tile("Classification rate", fmt_pct(s$pct), "of those reads", cls),
       tile("Genera detected", fmt_n(s$genera), "across all 13 samples", cls))
})

plot_rate <- function(d, codes) {
  df <- add_panels(d$meta, codes)
  ggplot(df, aes(Treatment, Pct_Classified, fill = Treatment)) +
    geom_boxplot(width = 0.55, alpha = 0.45, outlier.shape = NA, colour = "grey30") +
    geom_jitter(width = 0.12, height = 0, size = 3.2, shape = 21, colour = "white", stroke = 0.6) +
    facet_wrap(~Panel, nrow = 1) +
    scale_fill_manual(values = col_treatment, guide = "none") +
    scale_y_continuous(limits = c(0, 100), labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0.02, 0.04))) +
    labs(title = ttl(title_rate(d, codes)),
         caption = cap("Share of each sample's reads that could be taxonomically identified. Each dot is one of the same 13 samples."),
         x = NULL, y = "Reads classified") +
    theme_exhibit() + theme(axis.text.x = element_text(angle = 20, hjust = 1))
}

plot_flow <- function(d, codes) {
  orig <- d$meta %>% filter(host_depletion == "nondepleted") %>% group_by(sample) %>%
    summarise(Original = first(TotalReads), .groups = "drop")
  lv <- panel_levels(codes)
  df <- bind_rows(lapply(seq_along(codes), function(i) {
    m <- d$meta %>% filter(Group == codes[i]) %>% left_join(orig, by = "sample")
    tibble(Panel = lv[i], Fate = c("Unclassified", "Classified"),
           Share = c(100 - mean(m$Pct_Classified), mean(m$Pct_Classified)), Kept = mean(100 * m$TotalReads / m$Original))
  })) %>% mutate(Panel = factor(Panel, levels = lv), Fate = factor(Fate, levels = c("Classified", "Unclassified")))
  removed <- df %>% filter(grepl("removed", Panel)) %>% pull(Kept)
  sub <- paste0("Average share of the reads each pipeline analysed that was classified or left unclassified (same reads as the left panel).",
                if (length(removed)) sprintf("\nHost-removed pipelines analyse only the %s of reads that remain after potato reads are taken out.", pct1(mean(removed))) else "")
  ggplot(df, aes(Share, Panel, fill = Fate)) +
    geom_col(width = 0.6, colour = "white") +
    geom_text(aes(label = ifelse(Share >= 4, fmt_pct(Share, 0), ""), colour = Fate),
              position = position_stack(vjust = 0.5), fontface = "bold", size = 5) +
    scale_fill_manual(values = col_flow, name = NULL, breaks = c("Classified", "Unclassified")) +
    scale_colour_manual(values = c(Classified = "white", Unclassified = "grey15"), guide = "none") +
    scale_x_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.01))) +
    scale_y_discrete(limits = rev(lv)) +
    labs(title = ttl(title_flow(d, codes)), caption = cap(sub), x = NULL, y = NULL) +
    theme_exhibit() + theme(legend.position = "bottom", axis.text.y = element_text(face = "bold"),
                            legend.text = element_text(size = 9), legend.key.size = unit(0.8, "lines"),
                            legend.margin = margin(0, 0, 0, 0))
}

# ------------------------------------------------------------------ PAGE 2: composition
tiles_comp <- function(d, codes, dom = "both") {
  strong <- function(code, tt) {
    sb <- d$stack_df[d$stack_df$Group == code & d$stack_df$TaxonType == tt, ]
    sum(sb$Tier[!duplicated(sb$sample)] == "Clearly detected")
  }
  ngen <- function(code) sum(d$genus_type[d$genus_sets[[code]]] %in% dom_types(dom))
  tile_cols(codes, function(code, cls) {
    tl <- list(tile(paste("Genera detected", if (dom != "both") paste0("(", tolower(dom), ")")), fmt_n(ngen(code)),
                    "across all 13 samples", cls))
    for (tt in dom_types(dom))
      tl[[length(tl) + 1]] <- tile(paste(tt, "bars, strong signal"), paste0(strong(code, tt), " / 13"),
                                   "enough reads to trust", cls)
    tl
  })
}

# Signal-strength overlay drawn directly in the plot (no extra package needed):
# dots = weak, diagonal lines = ambiguous, nothing = strong. `w`/`h` are the plot's pixel size,
# used only to keep the lines at roughly 45 degrees and the dots evenly spaced.
plot_comp <- function(d, codes, dom = "both", w = 1300, h = 620, grid = FALSE) {
  pal <- make_genus_pal(d$top_genera)
  tt  <- dom_types(dom)
  brk <- c(unname(unlist(d$top_genera[tt])), "Other")   # unnamed: newer ggplot2 uses names of `breaks` as legend labels
  if (grid) {   # host kept (top row) vs removed (bottom row), one column per database
    df <- d$stack_df %>% filter(TaxonType %in% tt, Group %in% hostgrid_codes) %>%
      mutate(Host = factor(vapply(as.character(Group), host_cap, ""), levels = c("Host kept", "Host removed")),
             DB   = factor(vapply(as.character(Group), db_cap, ""), levels = paste0(c("Targeted", "Standard", "Comprehensive"), " DB")))
    keys <- c("Host", "DB"); nrow_p <- 2; ncol_p <- 3; facets <- facet_grid(Host ~ DB)
  } else {
    df <- add_panels(filter(d$stack_df, TaxonType %in% tt), codes)
    keys <- c("Panel", "TaxonType"); nrow_p <- length(tt); ncol_p <- length(codes); facets <- facet_grid(TaxonType ~ Panel)
  }
  panel_w <- max((w - 300) / ncol_p, 150)
  panel_h <- max((h - 110) / nrow_p, 120)
  pxx <- panel_w / 14.2              # pixels per sample position (13 bars + default axis padding)
  pxy <- panel_h                     # pixels per 100%
  bw  <- 0.9 * pxx                   # bar width in pixels
  bars <- df %>% distinct(across(all_of(c(keys, "sample", "Tier")))) %>%
    filter(Tier != "Clearly detected") %>% mutate(xi = as.integer(sample))
  sp <- 7                            # pixel spacing of the pattern
  lines_t <- tibble::tibble(cc = seq(-bw, panel_h, by = sp * 1.6)) %>%
    mutate(x0 = pmax(0, -cc), x1 = pmin(bw, panel_h - cc)) %>% filter(x1 > x0)
  dots_t <- tidyr::expand_grid(r = seq(sp / 2, panel_h - sp / 2, by = sp), cidx = 0:ceiling(bw / sp)) %>%
    mutate(px = cidx * sp + ifelse(r %% (2 * sp) < sp, 0, sp / 2) + sp / 2, py = r) %>% filter(px < bw - 1)
  amb <- tidyr::crossing(filter(bars, Tier == "Weak/ambiguous signal"), lines_t) %>%
    mutate(x = xi - 0.45 + x0 / pxx, xend = xi - 0.45 + x1 / pxx, y = (x0 + cc) / pxy, yend = (x1 + cc) / pxy)
  wk <- tidyr::crossing(filter(bars, Tier == "Essentially undetected"), dots_t) %>%
    mutate(x = xi - 0.45 + px / pxx, y = py / pxy)
  sig <- c("Weak", "Ambiguous", "Strong")
  key <- tibble::tibble(Signal = factor(sig, levels = sig), x = NA_real_, y = NA_real_)

  ggplot(df, aes(sample, RelAbund, fill = Genus)) +
    geom_col(width = 0.9, colour = NA) +
    geom_segment(data = amb, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
                 colour = "grey10", linewidth = 0.35) +
    geom_point(data = wk, aes(x, y), inherit.aes = FALSE, shape = 16, size = 0.5, colour = "grey10") +
    geom_point(data = key, aes(x, y, shape = Signal), inherit.aes = FALSE, na.rm = TRUE, size = 4) +
    facets +
    scale_fill_manual(values = pal, breaks = brk, drop = FALSE, name = "Genus") +
    scale_shape_manual(values = c(Weak = 20, Ambiguous = 47, Strong = 32), name = "Signal strength") +
    scale_y_continuous(breaks = seq(0, 1, 0.25), labels = scales::percent) +
    coord_cartesian(ylim = c(0, 1), expand = FALSE) +
    guides(fill = guide_legend(ncol = 1, order = 1, override.aes = list(colour = NA)),
           shape = guide_legend(order = 2, label.theme = element_text(face = "plain", size = 9))) +
    labs(title = ttl(if (grid) title_hostgrid(d, dom) else title_pick(d, codes, dom)),
         caption = cap(paste0(if (grid) sprintf("Top 10 %s genera per sample, with host reads kept (top row) and removed (bottom row) for each database.", dom_word(dom))
                           else sprintf("Top 10 %s genera per sample for each selected pipeline.", dom_word(dom)),
                           " Dots = weak signal, lines = ambiguous signal, plain = strong signal (few reads behind a bar).")),
         x = "Sample", y = "Relative abundance (within domain)") +
    theme_exhibit(12) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
          strip.text = element_text(colour = "white", face = "bold", size = if (grid || length(codes) > 2) 10 else 12),
          legend.text = element_text(face = "italic", size = 9),
          legend.title = element_text(size = 11, face = "bold"),
          legend.key.size = unit(0.65, "lines"), legend.spacing.y = unit(0.2, "lines"))
}

hostgrid_codes <- c("PT", "PS", "PL", "NPT", "NPS", "NPL")
strong_n <- function(d, code, tt) {
  sb <- d$stack_df[d$stack_df$Group == code & d$stack_df$TaxonType == tt, ]
  sum(sb$Tier[!duplicated(sb$sample)] == "Clearly detected")
}
# Average share of each bar's genus mix that differs between host kept and host removed (0-100%).
bar_change <- function(d, kept, removed, tt) {
  g <- function(code, nm) d$stack_df %>% filter(Group == code, TaxonType == tt) %>%
    group_by(sample, Genus) %>% summarise(v = sum(RelAbund), .groups = "drop") %>% rename(!!nm := v)
  full_join(g(kept, "pk"), g(removed, "pr"), by = c("sample", "Genus")) %>%
    mutate(pk = coalesce(pk, 0), pr = coalesce(pr, 0)) %>%
    group_by(sample) %>% summarise(tv = 0.5 * sum(abs(pk - pr)), .groups = "drop") %>% pull(tv) %>% mean(na.rm = TRUE)
}
tiles_hostgrid <- function(d, dom = "Bacteria") {
  arrow <- " \u2192 "
  ngen <- function(code) sum(d$genus_type[d$genus_sets[[code]]] %in% dom)
  dbs <- c(T = "Targeted DB", S = "Standard DB", L = "Comprehensive DB")
  tile_cols(names(dbs), function(l, cls) {
    kp <- paste0("P", l); rm <- paste0("NP", l)
    list(tile(paste("Genera detected:", tolower(dom)), paste0(fmt_n(ngen(kp)), arrow, fmt_n(ngen(rm))),
              "host kept \u2192 host removed", cls),
         tile("Bars with a strong signal", paste0(strong_n(d, kp, dom), arrow, strong_n(d, rm, dom), " of 13"),
              "host kept \u2192 host removed", cls),
         tile("Average change in each bar", fmt_pct(100 * bar_change(d, kp, rm, dom), 0),
              "share of each bar that changes", cls))
  }, heads = unname(dbs))
}

# ------------------------------------------------------------------ PAGE 3: pathogens
pathogens <- c("Pectobacterium", "Verticillium")
spot_mean <- function(d, code, genus, trt) {
  x <- d$spot_df$PctTotal[d$spot_df$Group == code & d$spot_df$Genus == genus & d$spot_df$Treatment == trt]
  if (length(x)) mean(x) else NA_real_
}
pct_smart <- function(x) if (is.na(x) || x == 0) "0%" else if (x < 1) fmt_pct(x, 3) else fmt_pct(x, 1)
tiles_spot <- function(d, codes) {
  tile_cols(codes, function(code, cls) unlist(lapply(pathogens, function(g) {
    i <- spot_mean(d, code, g, g); h <- spot_mean(d, code, g, "Mock inoculated")
    ratio <- if (i == 0) "not found" else if (h == 0) "only in infected" else paste0(fmt_n(i / h), "\u00d7")
    list(tile(paste(g, "in infected samples"), pct_smart(i), "of all reads", cls),
         tile(paste(g, "vs. mock inoculated"), ratio,
              if (i == 0) "this database cannot see it" else "more reads", cls))
  }), recursive = FALSE))
}
spot_ymax <- function(d, codes) max(d$spot_df$PctTotal[d$spot_df$Genus %in% pathogens & d$spot_df$Group %in% codes], na.rm = TRUE)
spot_caption <- function(d, codes, genus) {
  mk <- function(g) paste0("Percentage of ALL reads in each sample assigned to this genus, on the same linear scale for both pathogens. ",
                           "Clearly detected = a pathogen genus with at least 10x more reads in infected than in mock-inoculated samples. ", spot_note(d, codes, g))
  txt <- cap(mk(genus)); n <- max(lengths(strsplit(c(cap(mk("Pectobacterium")), cap(mk("Verticillium"))), "\n")))
  paste(c(strsplit(txt, "\n")[[1]], rep(" ", max(0, n - length(strsplit(txt, "\n")[[1]])))), collapse = "\n")
}
plot_spot <- function(d, codes, genus, legend = TRUE) {
  df <- add_panels(filter(d$spot_df, Genus == genus), codes)
  ymax <- ceiling(spot_ymax(d, codes) / 10) * 10     # one common, linear axis for both pathogens: equal tick spacing
  note <- spot_note(d, codes, genus)
  ggplot(df, aes(sample, PctTotal, colour = Treatment, fill = Treatment)) +
    geom_col(width = 0.7, alpha = 0.9) +
    facet_wrap(~Panel, nrow = 1) +
    scale_fill_manual(values = col_treatment) + scale_colour_manual(values = col_treatment) +
    scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(0, ymax), breaks = seq(0, 100, 20),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(title = title_spot(d, codes, genus),
         caption = spot_caption(d, codes, genus),
         x = NULL, y = "% of all reads") +
    theme_exhibit(12) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
                              strip.text = element_text(colour = "white", face = "bold", size = if (length(codes) > 2) 9 else 11),
                              legend.position = if (legend) "bottom" else "none",
                              axis.ticks.y = element_line(colour = "grey25", linewidth = 0.5), axis.ticks.length.y = unit(0.25, "cm"),
                              panel.grid.major.y = element_line(colour = "grey80", linewidth = 0.4))
}

# ------------------------------------------------------------------ PAGE 4: agreement (all six pipelines)
all_pairs <- function(d) combn(d$group_levels, 2, simplify = FALSE)
tiles_agree <- function(d) {
  pr <- sapply(all_pairs(d), function(p) d$proc_res[[paste(p, collapse = "|")]]$r)
  mt <- sapply(all_pairs(d), function(p) d$mantel_df$r[d$mantel_df$A == p[1] & d$mantel_df$B == p[2]])
  inter <- Reduce(intersect, d$genus_sets)
  r <- d$gpa_res$rmsd; odd <- names(r)[which.max(r)]
  htmltools::div(class = "tile-row agree n4",
    tile("Do the samples line up the same way?", sprintf("%.2f", mean(pr)),
         paste0("average Procrustes correlation across all pipeline pairs; ", rng_txt(pr)), "agree"),
    tile("Are samples equally far apart?", sprintf("%.2f", mean(mt)),
         paste0("average Mantel correlation of sample-to-sample distances; ", rng_txt(mt)), "agree"),
    tile("Genera found by all six pipelines", fmt_n(length(inter)),
         "genera named by every one of the six", "agree"),
    tile("Odd one out", desc_lab(odd), "sits furthest from the consensus of all six", "agree"))
}
rng_txt <- function(x) sprintf("range %.2f to %.2f", min(x), max(x))

# Full generalized Procrustes analysis of all six pipelines. Each sample appears once per pipeline;
# shape = database, filled = potato (host) reads kept, empty = removed, colour = treatment.
# Grey lines run from each point to the sample's consensus position (the "+").
plot_gpa <- function(d, follow = "none") {
  codes <- d$group_levels
  shp <- c(PT = 16, NPT = 1, PS = 17, NPS = 2, PL = 15, NPL = 0)
  lab <- vapply(codes, function(cd) paste0(db_cap(cd), ", ", tolower(host_cap(cd))), "")   # ordered by database, then host kept / removed
  P <- d$gpa_res$df %>% left_join(distinct(d$meta, sample, Treatment), by = "sample") %>%
    mutate(Pipeline = factor(lab[Group], levels = lab), sample = as.character(sample),
           hi = follow == "none" | sample == follow)
  # rotate the whole configuration so its longest axis is horizontal (GPA is rotation-invariant): landscape figure
  cs <- distinct(P, sample, mx, my); R <- prcomp(cs[, c("mx", "my")])$rotation; ctr <- colMeans(cs[, c("mx", "my")])
  rot <- function(x, y) { m <- cbind(x - ctr[1], y - ctr[2]) %*% R; list(m[, 1], m[, 2]) }
  r1 <- rot(P$x, P$y); r2 <- rot(P$mx, P$my); P$x <- r1[[1]]; P$y <- r1[[2]]; P$mx <- r2[[1]]; P$my <- r2[[2]]
  cons <- P %>% filter(Group == codes[1]) %>% select(sample, Treatment, mx, my, hi)
  cent <- P %>% group_by(Pipeline, Treatment) %>% summarise(x = mean(x), y = mean(y), .groups = "drop")
  p <- ggplot(P, aes(x, y)) +
    geom_segment(aes(x = mx, y = my, xend = x, yend = y, alpha = hi), colour = "grey55", linewidth = 0.35) +
    geom_point(aes(shape = Pipeline, colour = Treatment, alpha = hi, size = hi), stroke = 1) +
    geom_point(data = cent, aes(x, y, shape = Pipeline, colour = Treatment), size = 6, stroke = 1.5,
               alpha = if (follow == "none") 1 else 0.3) +
    scale_alpha_manual(values = c("TRUE" = 0.95, "FALSE" = 0.18), guide = "none") +
    scale_size_manual(values = c("TRUE" = if (follow == "none") 2.2 else 3.4, "FALSE" = 1.9), guide = "none") +
    scale_shape_manual(values = setNames(unname(shp), lab), name = "Pipeline") +
    scale_colour_manual(values = col_treatment, name = "Treatment") +
    scale_fill_manual(values = col_treatment, guide = "none") +
    guides(shape  = guide_legend(ncol = 1, order = 2, override.aes = list(colour = "grey25", size = 3.2)),
           colour = guide_legend(order = 1, override.aes = list(shape = 16, size = 4))) +
    scale_x_continuous(expand = expansion(mult = 0.04), limits = function(l) { w <- diff(l); h <- diff(range(P$y)) * 1.08; m <- mean(l)
                                                                              if (w < 1.2 * h) m + c(-0.6, 0.6) * h else l }) +
    scale_y_continuous(expand = expansion(mult = 0.04)) +
    coord_equal()
  if (follow != "none")
    p <- p + geom_label(data = filter(cons, sample == follow), aes(mx, my, label = sample), vjust = -0.9,
                        size = 4.2, fontface = "bold", fill = "white", alpha = 0.9, label.size = 0.3)
  p + labs(title = ttl(title_gpa(d)),
           x = NULL, y = NULL) +
    theme_exhibit(12) + theme(legend.position = "right", legend.box = "vertical", legend.box.just = "left",
                              legend.spacing.y = unit(0.3, "lines"), legend.margin = margin(0, 0, 0, 0),
                              legend.text = element_text(size = 9.5, face = "plain"),
                              legend.title = element_text(size = 10.5, face = "bold"),
                              axis.text = element_blank(), axis.ticks = element_blank())
}
plot_mantel <- function(d) {
  lab <- setNames(vapply(d$group_levels, function(cd) paste0(if (startsWith(cd, "NP")) "Removed" else "Kept", "\n",
                         c(T = "Targeted", S = "Standard", L = "Compre-\nhensive")[[substring(cd, nchar(cd))]]), ""), d$group_levels)
  df <- d$mantel_df %>% mutate(A = factor(A, levels = d$group_levels), B = factor(B, levels = rev(d$group_levels)))
  ggplot(df, aes(A, B, fill = r)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = sprintf("%.2f", r), colour = r > 0.72), size = 3.8, fontface = "bold", show.legend = FALSE) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "grey10")) +
    scale_x_discrete(labels = lab) + scale_y_discrete(labels = lab) +
    scale_fill_gradientn(colours = c("#ffa600", "#ff6b66", "#d3599a", "#815ea2", "#595c94"),
                         limits = c(0.25, 1), oob = scales::squish, name = "Agreement") +
    labs(title = ttl(title_mantel(d)),
         caption = cap("Mantel correlation of sample-to-sample distances for each pair of pipelines (1 = identical). Rows/columns: host kept or removed, then database."), x = NULL, y = NULL) +
    theme_exhibit(12) + theme(panel.grid = element_blank(), legend.position = "bottom",
                              axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8),
                              legend.key.width = unit(1.6, "lines"), legend.key.height = unit(0.6, "lines"))
}

# ------------------------------------------------------------------ Conclusions tab
# Wording follows the manuscript draft (Phytobiomes short communication); every number is computed from the data bundle.
concl_parts <- function(d) {
  codes <- d$group_levels; dbn <- c(T = "targeted", S = "standard", L = "comprehensive")
  nm <- function(cd) paste0(db_cap(cd), " (", tolower(host_cap(cd)), ")")
  nms <- function(cds) { n <- vapply(cds, nm, ""); if (length(n) <= 1) n else paste0(paste(n[-length(n)], collapse = ", "), " and ", n[length(n)]) }
  join <- function(x) if (length(x) <= 1) x else paste0(paste(x[-length(x)], collapse = ", "), " and ", x[length(x)])
  pctf <- function(x) sprintf("%.0f%%", x)
  orig <- d$meta %>% filter(host_depletion == "nondepleted") %>% group_by(sample) %>% summarise(O = first(TotalReads), .groups = "drop")
  m <- d$meta %>% left_join(orig, by = "sample")
  rem <- m %>% filter(startsWith(as.character(Group), "NP")) %>% mutate(ret = 100 * TotalReads / O)
  host_share <- 100 - mean(rem$ret); ret <- tapply(rem$ret, rem$Treatment, mean)
  cls <- sapply(codes, function(cd) mean(d$meta$Pct_Classified[d$meta$Group == cd]))
  gain <- mean(sapply(c("T", "S", "L"), function(l) cls[[paste0("NP", l)]] - cls[[paste0("P", l)]]))
  # ---- Reads (manuscript Fig. 2A)
  reads <- list(
    h = "Host depletion has the greatest effect on the percentage of classified reads",
    p = sprintf("Host-depleted samples had classification rates on average %.1f percentage points higher than non-depleted samples (targeted database %s to %s, standard %s to %s, comprehensive %s to %s). This is expected because most reads came from the plant genome: only %s, %s and %s of reads were retained after host depletion in mock-inoculated, Pectobacterium-inoculated and Verticillium-inoculated samples. Host DNA is therefore a major obstacle to capturing microbial sequences, which highlights the need for extraction and processing methods that reduce host DNA before sequencing.",
                gain, pct1(cls[["PT"]]), pct1(cls[["NPT"]]), pct1(cls[["PS"]]), pct1(cls[["NPS"]]), pct1(cls[["PL"]]), pct1(cls[["NPL"]]),
                pct1(ret[["Mock inoculated"]]), pct1(ret[["Pectobacterium"]]), pct1(ret[["Verticillium"]])),
    s = sprintf("Host depletion raised the percentage of classified reads by %.1f points on average, because about %s of the sequenced reads come from the plant.", gain, pctf(host_share)),
    tab = "Reads")
  # ---- Who is there (manuscript Fig. 2C)
  top_of <- function(cd, tt, trt) { x <- d$stack_df %>% filter(Group == cd, TaxonType == tt, Treatment == trt, Genus != "Other") %>%
                                      group_by(Genus) %>% summarise(m = mean(RelAbund), .groups = "drop") %>% arrange(desc(m)); as.character(x$Genus[1]) }
  nph <- c("NPT", "NPS", "NPL"); tf <- sapply(nph, top_of, tt = "Fungi", trt = "Verticillium")
  grp <- lapply(split(names(tf), tf), function(cds) paste0("the ", join(unname(dbn[substring(cds, nchar(cds))])), if (length(cds) > 1) " databases" else " database"))
  grp_txt <- join(paste0(names(grp), " with ", unlist(grp)))
  sk <- sapply(c("PT", "PS", "PL"), strong_n, d = d, tt = "Fungi"); sr <- sapply(nph, strong_n, d = d, tt = "Fungi")
  who <- list(
    h = "Database choice determines which microbes are identified, most of all for fungi",
    p = sprintf("The ordination suggests little effect of the database, but at the taxon level the three databases lead to different conclusions. After host removal, the most abundant fungal genus in Verticillium-inoculated samples was %s. Host removal also strengthened the fungal signal in the targeted and standard databases (samples with a strong signal: %d to %d and %d to %d), but not in the comprehensive one (%d to %d).",
                grp_txt, sk[[1]], sr[[1]], sk[[2]], sr[[2]], sk[[3]], sr[[3]]),
    s = sprintf("Different databases report different fungi: after host removal the most abundant genus in Verticillium-inoculated samples was %s.", grp_txt),
    tab = "Who is there")
  # ---- Pathogen (manuscript, taxon-level paragraph)
  det <- lapply(setNames(pathogens, pathogens), function(g) codes[spot_detected(d, codes, g)])
  nsamp <- length(unique(d$spot_df$sample))
  t_all <- all(sapply(c("PT", "NPT"), function(cd) all(sapply(pathogens, function(g) all(d$spot_df$PctTotal[d$spot_df$Group == cd & d$spot_df$Genus == g] > 0)))))
  s_zero <- all(sapply(c("PS", "NPS"), function(cd) spot_mean(d, cd, "Verticillium", "Verticillium") == 0))
  l_both <- all(c("PL", "NPL") %in% intersect(det[[1]], det[[2]]))
  path <- list(
    h = sprintf("%s is clearly detected by %d of %d pipelines, %s by only %d of %d", pathogens[1], length(det[[1]]), length(codes), pathogens[2], length(det[[2]]), length(codes)),
    p = paste0(sprintf("In this study, we defined clear pathogen detection as a taxon with known pathogenicity and at least 10 times more reads in infected than in mock-inoculated samples. %s was detected by every pipeline, but %s only by %s. ", pathogens[1], pathogens[2], nms(det[[2]])),
               if (t_all) sprintf("The targeted database reported both genera in all %d samples, mock-inoculated ones included; because it contains only these two genera it cannot, at first glance, discriminate a true infection from a false positive. ", nsamp) else "",
               if (s_zero) "The standard database (PlusPF) has no Verticillium genomes and assigned it no reads. " else "",
               if (l_both) "The comprehensive database (PrackenDB) clearly detected both inoculated pathogens, with and without host reads. " else "",
               "Reads from taxa missing in a database are left unclassified or assigned to the closest related lineage that is present, which can only be spotted in the classification statistics."),
    s = sprintf("%s is clearly detected by %d of %d pipelines, %s by only %d. The targeted database reports both genera in every sample, and the standard database (PlusPF) has no Verticillium reference.", pathogens[1], length(det[[1]]), length(codes), pathogens[2], length(det[[2]])),
    tab = "Pathogen")
  # ---- Agreement (manuscript Fig. 2B and 3)
  mk <- mantel_kinds(d); hr <- host_r(d); sep <- names(which(gpa_separation(d))); sp <- sum(pecto_separation(d))
  nph_mean <- function(a, b) { mm <- d$mantel_df; mm$A <- as.character(mm$A); mm$B <- as.character(mm$B); mean(mm$r[(mm$A == a & mm$B == b) | (mm$A == b & mm$B == a)]) }
  agree <- list(
    h = "The pipelines disagree: host handling reshapes the untargeted databases, not the targeted one",
    p = sprintf("In the generalized Procrustes analysis, Pectobacterium-inoculated samples separated from the rest in %d of %d pipelines. Mock-inoculated and Verticillium-inoculated samples were also told apart from each other, so that all three treatments separated, only with %s. In the Mantel tests the average agreement between pipelines was r = %.2f. Keeping host reads shifted the sample relationships recovered with the standard (r = %.2f between host kept and removed) and comprehensive (r = %.2f) databases, whereas results from the targeted database stayed correlated whether host reads were removed or not (r = %.2f). Pairs of pipelines that differ in both database and host handling agreed least (r = %.2f on average).",
                sp, length(codes), describe_pipes(sep), mk[["all"]], hr[["standard"]], hr[["comprehensive"]], hr[["targeted"]], mk[["both"]]),
    s = sprintf("Keeping host reads shifted the standard (r = %.2f) and comprehensive (r = %.2f) databases but hardly the targeted one (r = %.2f). All three treatments separate only with %s.", hr[["standard"]], hr[["comprehensive"]], hr[["targeted"]], describe_pipes(sep)),
    tab = "Agreement")
  list(reads = reads, who = who, path = path, agree = agree)
}
short_ui <- function(d, key) { x <- concl_parts(d)[[key]]
  htmltools::div(class = "short-concl", htmltools::strong(x$h), htmltools::p(x$s)) }

conclusions_ui <- function(d) {
  P <- concl_parts(d)
  card <- function(i, x) htmltools::div(class = "concl",
    htmltools::div(class = "concl-n", i),
    htmltools::div(class = "concl-body", htmltools::h4(x$h), htmltools::p(x$p),
                   htmltools::p(class = "concl-tab", paste0("See the ", x$tab, " tab"))))
  tk <- htmltools::tags$ul(
    htmltools::tags$li(htmltools::strong("Remove host reads. "), "Host DNA reduces the ability to detect and accurately identify pathogen signals, particularly when no negative control is available. Host depletion should become standard practice, most of all for suspected eukaryotic pathogens and for asymptomatic samples, where faint pathogen signals are easily masked."),
    htmltools::tags$li(htmltools::strong("Report quality-control data. "), "Report classification rates alongside taxonomic results, and state whether negative controls were used and how they were chosen. Selecting suitable negative controls for field samples is difficult; where none is available, say so and interpret taxonomic profiles with caution, using classification rates as a guide to how much of the sample was actually identified."),
    htmltools::tags$li(htmltools::strong("Select and curate reference databases. "), "A result is only as trustworthy as the reference it is measured against. Report which database and version was used and what its known gaps are, and choose databases according to the purpose of the analysis."),
    htmltools::tags$li(htmltools::strong("Treat metagenomics as exploratory. "), "It complements, rather than replaces, culture-based and hypothesis-driven diagnostics, and it should not be described as hypothesis-free."))
  htmltools::div(class = "poster",
    htmltools::div(class = "poster-head", htmltools::h1("Conclusions"),
                   htmltools::div(class = "affil", "Metagenomic plant disease diagnosis is shaped by analytical choices")),
    card(1, P$reads), card(2, P$who), card(3, P$path), card(4, P$agree),
    htmltools::div(class = "takehome", htmltools::h3("Considerations for metagenomic plant disease diagnosis"), tk))
}

# ------------------------------------------------------------------ About page
table_key <- function() {
  rows <- lapply(c("PT", "NPT", "PS", "NPS", "PL", "NPL"), function(code)
    htmltools::tags$tr(htmltools::tags$td(if (startsWith(code, "NP")) "Removed" else "Kept"),
                       htmltools::tags$td(tools::toTitleCase(db_word(code)))))
  htmltools::tags$table(
    htmltools::tags$tr(htmltools::tags$th("Potato DNA"), htmltools::tags$th("Database")),
    rows)
}

# ------------------------------------------------------------------ per-tab controls
# One control bar per tab; `id` prefixes every input so each tab keeps its own choices.
# "See more numbers": the summary tiles stay out of sight until the visitor asks; they open as a panel over the figure
more_ui <- function(id, body) {
  htmltools::div(class = "more",
    htmltools::tags$button(class = "btn btn-outline-secondary more-btn", type = "button", `data-bs-toggle` = "collapse",
                           `data-bs-target` = paste0("#more_", id), `aria-expanded` = "false",
                           htmltools::span(class = "when-closed", "Key takeaway \u25be"),
                           htmltools::span(class = "when-open", "Hide takeaway \u25b4")),
    htmltools::div(id = paste0("more_", id), class = "collapse more-panel", body))
}

ctrl_ui <- function(id, domain = FALSE) {
  i <- function(x) paste0(id, "_", x)
  show <- function(mode) sprintf("input.%s == '%s'", i("mode"), mode)
  host_ch <- c("Host kept" = "kept", "Host removed" = "removed")
  db_ch   <- c("Targeted DB" = "targeted", "Standard DB" = "standard", "Comprehensive DB" = "comprehensive")
  htmltools::div(class = "ctrl-bar",
    shiny::radioButtons(i("mode"), "What do you want to compare?", inline = TRUE,
      choices = c("The three databases" = "db", "Keeping vs. removing host reads" = "host", "Any two pipelines" = "any"),
      selected = "db"),
    shiny::conditionalPanel(show("db"),
      shiny::radioButtons(i("db_host"), "Potato (host) reads", inline = TRUE, choices = host_ch, selected = "removed")),
    shiny::conditionalPanel(show("host"),
      shiny::radioButtons(i("host_db"), "Reference database", inline = TRUE, choices = db_ch, selected = "comprehensive")),
    shiny::conditionalPanel(show("any"),
      htmltools::div(class = "ctrl-any",
        htmltools::div(class = "ab a", htmltools::strong("A"),
          shiny::radioButtons(i("a_host"), NULL, inline = TRUE, choices = host_ch, selected = "kept"),
          shiny::radioButtons(i("a_db"), NULL, inline = TRUE, choices = db_ch, selected = "targeted")),
        htmltools::div(class = "ab b", htmltools::strong("B"),
          shiny::radioButtons(i("b_host"), NULL, inline = TRUE, choices = host_ch, selected = "removed"),
          shiny::radioButtons(i("b_db"), NULL, inline = TRUE, choices = db_ch, selected = "comprehensive")))),
    if (domain)
      shiny::radioButtons("comp_dom", "Organisms to show", inline = TRUE,
        choices = c("Bacteria and fungi" = "both", "Bacteria" = "Bacteria", "Fungi" = "Fungi"), selected = "both"))
}

# Who is there: default view puts host kept and host removed side by side; the second view is the pick-your-own mode.
ctrl_comp_ui <- function() {
  htmltools::div(class = "ctrl-col",
    htmltools::div(class = "ctrl-bar",
      shiny::radioButtons("comp_view", "View", inline = TRUE,
        choices = c("Host kept vs. removed, side by side" = "hostgrid", "Choose pipelines yourself" = "pick"),
        selected = "hostgrid"),
      shiny::conditionalPanel("input.comp_view == 'hostgrid'",
        shiny::radioButtons("comp_dom2", "Organisms to show", inline = TRUE,
          choices = c("Bacteria" = "Bacteria", "Fungi" = "Fungi"), selected = "Bacteria")),
      shiny::conditionalPanel("input.comp_view == 'pick'",
        shiny::radioButtons("comp_dom", "Organisms to show", inline = TRUE,
          choices = c("Bacteria and fungi" = "both", "Bacteria" = "Bacteria", "Fungi" = "Fungi"), selected = "both"))),
    shiny::conditionalPanel("input.comp_view == 'pick'", ctrl_ui("comp", domain = FALSE)))
}
