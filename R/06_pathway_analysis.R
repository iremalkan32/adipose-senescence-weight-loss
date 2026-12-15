###############################################################################
# 06 – Exploratory pathway analysis (MSigDB Hallmark) and individual-level
#      coupling with the SenMayo score
#
# Manuscript section: Methods "Pathway analysis (exploratory)";
#                     Results "Pathways that change with the senescence signature";
#                     Fig. 5; Supplementary Tables S1–S2.
#
# Requires: R >= 4.5, limma, fgsea, GEOquery, Biobase (Bioconductor).
# Re-uses the helper functions of R/01_main_analysis.R (lines 1-410: download,
# probe-to-gene mapping, sutunlari_algila, ssgsea_skor, gene lists).
#
# Hallmark gene sets: MSigDB v7.5.1 as bundled in msigdbr 7.5.1
#   (git clone --depth 1 --branch v7.5.1 https://github.com/igordot/msigdbr)
#   Newer msigdbr versions give a later MSigDB release; results may differ slightly.
# GSE65540: the submitter's normalized count table
#   (GEO supplementary file GSE65540_SAT_processed_counts.txt.gz).
###############################################################################

MSIGDBR751_DIR <- "msigdbr"          # folder of the msigdbr v7.5.1 clone
OUT <- "pathway_cikti"; dir.create(OUT, showWarnings = FALSE)

## helpers from 01_main_analysis.R (lines 1-410 only define settings and functions)
src <- readLines("R/01_main_analysis.R")
eval(parse(text = src[1:410]))
suppressPackageStartupMessages({ library(limma); library(fgsea) })
set.seed(2026)

## Hallmark sets (MSigDB 7.5.1)
env <- new.env(); load(file.path(MSIGDBR751_DIR, "R", "sysdata.rda"), envir = env)
gs <- env$msigdbr_genesets[env$msigdbr_genesets$gs_cat == "H", c("gs_name", "gs_id")]
gg <- env$msigdbr_geneset_genes[env$msigdbr_geneset_genes$gs_id %in% gs$gs_id, ]
gg$sym <- env$msigdbr_genes$human_gene_symbol[match(gg$gene_id, env$msigdbr_genes$gene_id)]
HALLMARK <- lapply(split(gg$sym, gs$gs_name[match(gg$gs_id, gs$gs_id)]), function(v) unique(na.omit(v)))
rm(env)
SENMAYO <- unique(trimws(readLines("gene_sets/senmayo.txt")))

## data
DAT <- list()
for (acc in c("GSE199063", "GSE77962", "GSE59034")) DAT[[acc]] <- gse_yukle(acc)
f <- file.path(INDIRME_KLASORU, "GSE65540_SAT_processed_counts.txt.gz")
if (!file.exists(f)) download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65540/suppl/GSE65540_SAT_processed_counts.txt.gz", f, mode = "wb")
ct <- read.delim(gzfile(f), check.names = FALSE)
m <- as.matrix(ct[, grep("^SAT", colnames(ct))]); sym <- ct[["Gene Name"]]
keep <- rowMeans(m >= 10) >= 0.2 & !is.na(sym) & sym != ""
x <- log2(m[keep, ] + 1); s <- sym[keep]
o <- order(s, -rowMeans(x)); x <- x[o, ]; s <- s[o]; x <- x[!duplicated(s), ]; rownames(x) <- s[!duplicated(s)]
DAT$GSE65540 <- list(acc = "GSE65540", x = x,
  pd = data.frame(kisi = sub("_T.*", "", colnames(x)), zaman = ifelse(grepl("_T0$", colnames(x)), "T0", "T3"), row.names = colnames(x)))

## limma
paired_limma <- function(x, subj, time, base, fu, trend = FALSE) {
  i <- which(time %in% c(base, fu)); s <- subj[i]; t <- time[i]
  both <- names(which(tapply(t, s, function(v) all(c(base, fu) %in% v))))
  j <- i[s %in% both & !duplicated(paste(s, t))]
  S <- factor(subj[j]); T <- factor(time[j], levels = c(base, fu))
  X <- x[, j]; X <- X[rowSums(is.na(X)) == 0, ]
  des <- model.matrix(~ S + T)
  fit <- eBayes(lmFit(X, des), trend = trend)
  list(tt = topTable(fit, coef = ncol(des), number = Inf, sort.by = "none"), n_pairs = nlevels(S))
}
unpaired_limma <- function(x, grp, case, ctrl) {
  j <- which(grp %in% c(case, ctrl)); G <- factor(grp[j], levels = c(ctrl, case))
  X <- x[, j]; X <- X[rowSums(is.na(X)) == 0, ]
  fit <- eBayes(lmFit(X, model.matrix(~ G)))
  list(tt = topTable(fit, coef = 2, number = Inf, sort.by = "none"), n = as.vector(table(G)))
}
info <- function(acc) { a <- sutunlari_algila(acc, DAT[[acc]]$pd); pdx <- if (!is.null(a$pd)) a$pd else DAT[[acc]]$pd
  list(time = as.character(pdx[[a$zaman]]), subj = as.character(pdx[[a$kisi]]), base = a$baslangic, ctrl = a$kontrol) }
RES <- list()
g <- DAT$GSE65540
RES$GSE65540_3mo <- paired_limma(g$x, g$pd$kisi, g$pd$zaman, "T0", "T3", trend = TRUE)
a <- info("GSE59034")
RES$GSE59034_2y <- paired_limma(DAT$GSE59034$x, a$subj, a$time, a$base, "after bariatric surgery")
RES$GSE59034_obese_vs_lean <- unpaired_limma(DAT$GSE59034$x, a$time, a$base, a$ctrl)
a <- info("GSE199063")
RES$GSE199063_2y <- paired_limma(DAT$GSE199063$x, a$subj, a$time, a$base, "2_year")
RES$GSE199063_5y <- paired_limma(DAT$GSE199063$x, a$subj, a$time, a$base, "5_year")
RES$GSE199063_obese_vs_lean <- unpaired_limma(DAT$GSE199063$x, a$time, a$base, a$ctrl)
a <- info("GSE77962")
RES$GSE77962_loss  <- paired_limma(DAT$GSE77962$x, a$subj, a$time, a$base, "after weight loss period")
RES$GSE77962_maint <- paired_limma(DAT$GSE77962$x, a$subj, a$time, a$base, "after weight stable period")

## GSEA (primary: SenMayo genes removed from the ranking)
run_gsea <- function(tt, drop = NULL) {
  r <- tt$t; names(r) <- rownames(tt); r <- r[!is.na(r)]
  if (!is.null(drop)) r <- r[!names(r) %in% drop]
  set.seed(2026)
  res <- fgseaMultilevel(HALLMARK, sort(r, decreasing = TRUE), minSize = 15, maxSize = 500, eps = 0, nproc = 1)
  res$leadingEdge <- vapply(res$leadingEdge, paste, "", collapse = ";")
  as.data.frame(res)
}
GS <- list()
for (k in names(RES)) for (v in c("all_genes", "SenMayo_removed")) {
  g <- run_gsea(RES[[k]]$tt, if (v == "SenMayo_removed") SENMAYO else NULL)
  g$comparison <- k; g$ranking <- v; GS[[paste(k, v)]] <- g
}
G <- do.call(rbind, GS)
write.csv(G, file.path(OUT, "Table_S1_GSEA_Hallmark.csv"), row.names = FALSE)

## individual-level coupling in GSE199063 (ssGSEA from 01_main_analysis.R)
d <- DAT$GSE199063; a <- info("GSE199063")
HM_noSen <- lapply(HALLMARK, function(g) setdiff(g, SENMAYO))
sets <- c(list(SenMayo = SENMAYO, Macrophage = setdiff(MAKROFAJ_GENLERI, SENMAYO),
               Adipocyte = setdiff(ADIPOSIT_GENLERI, SENMAYO)), HM_noSen)
pool <- setdiff(rownames(d$x), SENMAYO); pool <- pool[pool %in% unique(unlist(HALLMARK))]
set.seed(2026)
RAND <- setNames(lapply(1:200, function(i) sample(pool, 180)), paste0("R", 1:200))
sc <- ssgsea_skor(d$x, c(sets, RAND))
df <- data.frame(subj = a$subj, time = a$time, t(sc), check.names = FALSE)
delta <- function(fu) { b <- df[df$time == a$base, ]; f <- df[df$time == fu, ]; s <- intersect(b$subj, f$subj)
  as.data.frame(as.matrix(f[match(s, f$subj), -(1:2)]) - as.matrix(b[match(s, b$subj), -(1:2)])) }
OUTC <- list()
for (fu in c("2_year", "5_year")) {
  D <- delta(fu)
  rr <- function(v) resid(lm(rank(v) ~ rank(D$Macrophage) + rank(D$Adipocyte)))
  rs <- rr(D$SenMayo)
  hm <- names(HM_noSen)
  rho <- sapply(hm, function(h) cor(D$SenMayo, D[[h]], method = "spearman"))
  p <- sapply(hm, function(h) cor.test(D$SenMayo, D[[h]], method = "spearman", exact = FALSE)$p.value)
  prho <- sapply(hm, function(h) cor(rs, rr(D[[h]]))); pp <- sapply(hm, function(h) cor.test(rs, rr(D[[h]]))$p.value)
  rnull <- sapply(names(RAND), function(h) cor(rs, rr(D[[h]])))
  OUTC[[fu]] <- data.frame(followup = fu, n = nrow(D), pathway = hm, rho = rho, p = p, fdr = p.adjust(p, "BH"),
    partial_rho = prho, partial_p = pp, partial_fdr = p.adjust(pp, "BH"),
    random_partial_rho_median = median(rnull), random_partial_rho_95pct = unname(quantile(rnull, .95)),
    above_random_95pct = prho > quantile(rnull, .95))
}
write.csv(do.call(rbind, OUTC), file.path(OUT, "Table_S2_coupling_GSE199063.csv"), row.names = FALSE)
sessionInfo()
