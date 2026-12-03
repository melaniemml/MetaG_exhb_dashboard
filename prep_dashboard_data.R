### prep_dashboard_data.R
### Run ONCE (outside the dashboard) to turn the merged phyloseq object into a
### small, fast bundle `dashboard_data.rds`. The dashboard itself only needs
### shiny + ggplot2 + dplyr + tidyr, so it starts instantly at the exhibition
### and does not need phyloseq/Bioconductor installed on the exhibit machine.
###
### This script reads the phyloseq object's raw slots with base R, so it runs
### with or without phyloseq installed. Required packages: dplyr, tidyr, vegan, shapes, tibble.
###
### Usage:  Rscript prep_dashboard_data.R merged_ps_MetaG_opinion.rds dashboard_data.rds

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(vegan); library(shapes) })

args    <- commandArgs(trailingOnly = TRUE)
in_rds  <- if (length(args) >= 1) args[1] else "merged_ps_MetaG_opinion.rds"
out_rds <- if (length(args) >= 2) args[2] else "dashboard_data.rds"
set.seed(42)

# ---------------------------------------------------------------- 1. Read slots
ps <- suppressWarnings(readRDS(in_rds))
slot_matrix <- function(x) { a <- attributes(x); m <- unclass(x); attributes(m) <- a[c("dim", "dimnames")]; m }
otu <- slot_matrix(attr(ps, "otu_table"))
tax <- slot_matrix(attr(ps, "tax_table"))
if (!isTRUE(attr(attr(ps, "otu_table"), "taxa_are_rows"))) otu <- t(otu)

sd_raw <- attr(ps, "sam_data")
sd_df  <- as.data.frame(lapply(unclass(sd_raw)[attributes(sd_raw)$names], as.vector),
                        stringsAsFactors = FALSE)
rownames(sd_df) <- attributes(sd_raw)$row.names
stopifnot(identical(rownames(sd_df), colnames(otu)))

group_lookup <- c("nondepleted.targeted" = "PT", "nondepleted.standard" = "PS",
                  "nondepleted.comprehensive" = "PL", "depleted.targeted" = "NPT",
                  "depleted.standard" = "NPS", "depleted.comprehensive" = "NPL")
group_levels <- c("PT", "NPT", "PS", "NPS", "PL", "NPL")   # display order

# Display names. "Healthy" is shown as "Mock inoculated" and its samples are renamed KH -> KM
# (KM1-KM3); sample KH4 (whose treatment is Pectobacterium) is renamed KP6 so its name matches
# its treatment group (KP1-KP5 already exist). Verticillium samples KV4, KV5 become KV3, KV4 so KV1-KV4 are sequential.
treatment_names <- c(Healthy = "Mock inoculated")
sample_renames  <- c(KH1 = "KM1", KH2 = "KM2", KH3 = "KM3", KH4 = "KP6", KV4 = "KV3", KV5 = "KV4")   # Verticillium samples numbered KV1-KV4
meta <- sd_df %>%
  transmute(unique_sample = rownames(sd_df),
            sample        = {x <- as.character(sample); ifelse(x %in% names(sample_renames), sample_renames[x], x)},
            Treatment     = {x <- trimws(as.character(Treatment)); ifelse(x %in% names(treatment_names), treatment_names[x], x)} %>%
                            factor(levels = c("Mock inoculated", "Pectobacterium", "Verticillium")),
            host_depletion = as.character(host_depletion),
            database       = as.character(database),
            Unclassified   = as.numeric(Unclassified),
            ClassifiedReads = as.numeric(ClassifiedReads)) %>%
  mutate(Group          = factor(group_lookup[paste(host_depletion, database, sep = ".")],
                                 levels = group_levels),
         TotalReads     = Unclassified + ClassifiedReads,
         Pct_Classified = 100 * ClassifiedReads / TotalReads)
stopifnot(!anyNA(meta$Group))

sample_order <- meta %>% distinct(sample, Treatment) %>% arrange(Treatment, sample) %>% pull(sample)
meta$sample <- factor(meta$sample, levels = sample_order)

# ------------------------------------------------ 2. Genus-level collapse (same rules as manuscript)
normalize_genus <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("(?i)^unclassified\\s+", "", x, perl = TRUE)
  had_cx <- grepl("(?i)\\s+species (complex|group)$", x, perl = TRUE)
  x <- sub("(?i)\\s+species (complex|group)$", "", x, perl = TRUE)
  x <- ifelse(had_cx, sub("^(\\S+)\\s+\\S.*$", "\\1", x), x)
  trimws(x)
}
g_lab <- normalize_genus(tax[, "Genus"])
keep  <- !is.na(g_lab) & nzchar(g_lab)
genus_counts <- rowsum(otu[keep, , drop = FALSE], group = g_lab[keep])
first <- !duplicated(g_lab[keep])
gtax  <- as.data.frame(tax[keep, , drop = FALSE][first, c("Domain", "Kingdom"), drop = FALSE],
                       stringsAsFactors = FALSE)
rownames(gtax) <- g_lab[keep][first]
gtax <- gtax[rownames(genus_counts), , drop = FALSE]
gtax$TaxonType <- case_when(
  gtax$Domain == "Bacteria" ~ "Bacteria",
  gtax$Domain == "Opisthokonta" & gtax$Kingdom %in% c("Dikarya", "Fungi incertae sedis") ~ "Fungi",
  TRUE ~ NA_character_)

# ------------------------------------------------ 3. Domain "signal strength" tiers
# Same rule as the manuscript figure: reference = 90th percentile of the share of
# total reads assigned to the domain (per domain x host-depletion); 5% / 25% of it
# set the tier boundaries.
tier_labels <- c("Essentially undetected", "Weak/ambiguous signal", "Clearly detected")
evidence_df <- bind_rows(lapply(c("Bacteria", "Fungi"), function(tt) {
  ids <- rownames(gtax)[!is.na(gtax$TaxonType) & gtax$TaxonType == tt]
  tibble(unique_sample = colnames(genus_counts), TaxonType = tt,
         Evidence = colSums(genus_counts[ids, , drop = FALSE]) /
                    meta$TotalReads[match(colnames(genus_counts), meta$unique_sample)])
})) %>% left_join(meta[, c("unique_sample", "host_depletion")], by = "unique_sample")

cutoff_table <- evidence_df %>% group_by(TaxonType, host_depletion) %>%
  summarise(Reference = unname(quantile(Evidence, 0.90)), .groups = "drop") %>%
  mutate(Cut_low = 0.05 * Reference, Cut_high = 0.25 * Reference)
evidence_df <- evidence_df %>% left_join(cutoff_table, by = c("TaxonType", "host_depletion")) %>%
  mutate(Tier = factor(case_when(Evidence <= Cut_low  ~ tier_labels[1],
                                 Evidence <= Cut_high ~ tier_labels[2],
                                 TRUE                 ~ tier_labels[3]), levels = tier_labels))

# ------------------------------------------------ 4. Top-10 genera per domain (global, as in the manuscript)
build_stack <- function(tt) {
  ids <- rownames(gtax)[!is.na(gtax$TaxonType) & gtax$TaxonType == tt]
  raw <- genus_counts[ids, , drop = FALSE]
  dt  <- colSums(raw)
  rel <- sweep(raw, 2, ifelse(dt > 0, dt, 1), "/")
  top <- names(sort(rowMeans(rel), decreasing = TRUE))[seq_len(10)]
  agg <- rowsum(rel, group = ifelse(rownames(rel) %in% top, rownames(rel), "Other"))
  list(top = top,
       df  = as.data.frame(agg) %>% tibble::rownames_to_column("Genus") %>%
         pivot_longer(-Genus, names_to = "unique_sample", values_to = "RelAbund") %>%
         mutate(TaxonType = tt))
}
sb <- lapply(c("Bacteria", "Fungi"), build_stack)
top_genera <- setNames(lapply(sb, `[[`, "top"), c("Bacteria", "Fungi"))
stack_df <- bind_rows(lapply(sb, `[[`, "df")) %>%
  left_join(meta[, c("unique_sample", "sample", "Treatment", "Group")], by = "unique_sample") %>%
  left_join(evidence_df[, c("unique_sample", "TaxonType", "Evidence", "Tier")],
            by = c("unique_sample", "TaxonType")) %>%
  select(-unique_sample)
stack_df$Genus <- factor(stack_df$Genus,
                         levels = c(top_genera$Bacteria, top_genera$Fungi, "Other"))

# ------------------------------------------------ 5. Genus spotlight table
focal <- unique(c("Pectobacterium", "Dickeya", "Verticillium", top_genera$Bacteria, top_genera$Fungi))
focal <- intersect(focal, rownames(genus_counts))
spot_df <- as.data.frame(t(genus_counts[focal, , drop = FALSE])) %>%
  tibble::rownames_to_column("unique_sample") %>%
  pivot_longer(-unique_sample, names_to = "Genus", values_to = "Reads") %>%
  left_join(meta[, c("unique_sample", "sample", "Treatment", "Group", "TotalReads")], by = "unique_sample") %>%
  mutate(PctTotal = 100 * Reads / TotalReads) %>% select(-unique_sample)

# ------------------------------------------------ 6. Genera detected (richness) + sets
det <- as.data.frame(t(genus_counts > 0)) %>% tibble::rownames_to_column("unique_sample") %>%
  pivot_longer(-unique_sample, names_to = "Genus", values_to = "Present") %>% filter(Present) %>%
  left_join(tibble(Genus = rownames(gtax), TaxonType = gtax$TaxonType), by = "Genus") %>%
  left_join(meta[, c("unique_sample", "sample", "Group", "Treatment")], by = "unique_sample")
richness_df <- det %>% group_by(sample, Treatment, Group) %>%
  summarise(Genera = n(), .groups = "drop")
genus_sets <- lapply(setNames(group_levels, group_levels), function(g) unique(det$Genus[det$Group == g]))
genus_type <- setNames(ifelse(is.na(gtax$TaxonType), "Other", gtax$TaxonType), rownames(gtax))

# ------------------------------------------------ 7. Ordination, Procrustes, Mantel (species-level CLR, as in the qmd)
clr_group <- function(g) {
  cols <- meta$unique_sample[meta$Group == g]
  m <- otu[, cols, drop = FALSE]
  m <- m[rowSums(m) > 0, , drop = FALSE]
  colnames(m) <- as.character(meta$sample[match(cols, meta$unique_sample)])
  m <- m[, sample_order, drop = FALSE]
  x <- m + min(m[m > 0]) / 2                 # microbiome::transform(): pseudocount = min positive / 2
  apply(log(x), 2, function(v) v - mean(v))   # CLR per sample
}
clr_list  <- lapply(setNames(group_levels, group_levels), clr_group)
dist_list <- lapply(clr_list, function(x) dist(t(x)))                 # Euclidean on CLR = Aitchison
ord_list  <- lapply(dist_list, function(d) cmdscale(d, k = 2, eig = TRUE))
ord_df <- bind_rows(lapply(group_levels, function(g) {
  o <- ord_list[[g]]
  tibble(Group = g, sample = rownames(o$points), PC1 = o$points[, 1], PC2 = o$points[, 2],
         var1 = 100 * o$eig[1] / sum(abs(o$eig)), var2 = 100 * o$eig[2] / sum(abs(o$eig)))
})) %>% mutate(Group = factor(Group, levels = group_levels),
               Treatment = meta$Treatment[match(sample, as.character(meta$sample))])

pairs_ordered <- expand.grid(A = group_levels, B = group_levels, stringsAsFactors = FALSE) %>% filter(A != B)
proc_res <- lapply(seq_len(nrow(pairs_ordered)), function(i) {
  a <- pairs_ordered$A[i]; b <- pairs_ordered$B[i]
  pr <- protest(ord_list[[a]]$points, ord_list[[b]]$points, permutations = 999)
  list(A = a, B = b, r = sqrt(1 - pr$ss), p = pr$signif,
       df = tibble(sample = rownames(pr$X), x_from = pr$X[, 1], y_from = pr$X[, 2],
                   x_to = pr$Yrot[, 1], y_to = pr$Yrot[, 2]))
})
names(proc_res) <- paste(pairs_ordered$A, pairs_ordered$B, sep = "|")

mantel_df <- bind_rows(lapply(seq_len(nrow(pairs_ordered)), function(i) {
  a <- pairs_ordered$A[i]; b <- pairs_ordered$B[i]
  if (match(a, group_levels) < match(b, group_levels)) {
    m <- mantel(dist_list[[a]], dist_list[[b]], method = "pearson", permutations = 999)
    tibble(A = a, B = b, r = m$statistic, p = m$signif)
  } else NULL
}))
mantel_df <- bind_rows(mantel_df, rename(mantel_df, A = B, B = A),
                       tibble(A = group_levels, B = group_levels, r = 1, p = 0))

# Generalized Procrustes (GPA) on all six pipelines, same settings as the manuscript
# (scale = TRUE, reflect = TRUE): every pipeline's sample map is rotated/scaled onto one consensus.
gpa_for <- function(codes) {
  arr <- array(unlist(lapply(codes, function(g) as.matrix(ord_list[[g]]$points[sample_order, ]))),
               dim = c(length(sample_order), 2, length(codes)),
               dimnames = list(sample_order, c("PC1", "PC2"), codes))
  res <- procGPA(arr, scale = TRUE, reflect = TRUE)
  rot <- res$rotated; dimnames(rot) <- dimnames(arr)
  # NB: shapes::procGPA() has no `rmsd` element (`$rmsd` silently partial-matches the single
  # overall value `rmsd1`), so each pipeline's distance to the consensus is computed here.
  rmsd <- sapply(seq_along(codes), function(i) sqrt(mean(rowSums((rot[, , i] - res$mshape)^2))))
  list(codes = codes, rmsd = setNames(rmsd, codes),
       df = bind_rows(lapply(seq_along(codes), function(i)
         tibble(Group = codes[i], sample = sample_order, x = rot[, 1, i], y = rot[, 2, i],
                mx = res$mshape[, 1], my = res$mshape[, 2]))))
}
gpa_res <- gpa_for(group_levels)

# ------------------------------------------------ 8. Save
dashboard_data <- list(
  meta = meta, stack_df = stack_df, top_genera = top_genera, tier_labels = tier_labels,
  cutoff_table = cutoff_table, spot_df = spot_df, richness_df = richness_df,
  genus_sets = genus_sets, genus_type = genus_type, gpa_res = gpa_res, ord_df = ord_df, proc_res = proc_res, mantel_df = mantel_df,
  group_levels = group_levels, sample_order = sample_order,
  built = format(Sys.time(), "%Y-%m-%d %H:%M"))
saveRDS(dashboard_data, out_rds, compress = "xz")
cat("Saved", out_rds, "(", round(file.size(out_rds) / 1e3), "KB )\n")
print(as.data.frame(cutoff_table)); print(gpa_res$rmsd)
