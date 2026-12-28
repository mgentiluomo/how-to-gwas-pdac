################################################################################
# make_gwas_ssf.R
#
# Writes the full summary statistics of the canonical run in GWAS-SSF format
# (data file and metadata file), so that they can be deposited with the release
# as Section 7 of the guide recommends:
#
#   - the European case-control scan of Section 4A
#   - the fixed-effect meta-analysis of the three strata of Section 5
#
# The phenotype is SIMULATED. The metadata files say so in the trait name and in
# the notes, because these files will travel without this repository.
#
# CHECKS
#   Before anything is written, the input is compared with the results committed
#   in the repository: MD5 of the European scan, number of variants, and the
#   estimate of every variant in the committed table of top hits. The script
#   stops at the first disagreement. This is what guarantees that the files come
#   from the canonical run (commit d61125d) and not from an earlier one, such as
#   the files of the v0.4-checkpoints release.
#
# INPUT (canonical run, local, not in git)
#   results/assoc/pdac_demo_04A_gwas.PHENO.glm.logistic.hybrid
#   results/meta/pdac_demo_05_meta.tsv.gz
#   results/meta/<stratum>/pdac_demo_05_<stratum>_gwas.PHENO.glm.logistic.hybrid
#
# OUTPUT
#   <out_dir>/pdac_demo_eur.gwas-ssf.tsv.gz        and  -meta.yaml
#   <out_dir>/pdac_demo_meta3.gwas-ssf.tsv.gz      and  -meta.yaml
#
# USAGE
#   Rscript scripts/data_release/make_gwas_ssf.R [out_dir]
#
# Base R only. Format: https://github.com/EBISPOT/gwas-summary-statistics-standard
################################################################################

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "release_assets"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# For testing the script on files of another run. Never set it for a release.
skip_checks <- Sys.getenv("GWAS_SSF_SKIP_CHECKS") == "1"
check <- function(ok, what) {
  cat(sprintf("  %-6s %s\n", if (ok) "ok" else "FAILED", what))
  if (!ok && !skip_checks) stop("Check failed: ", what, call. = FALSE)
}

EUR_MD5    <- "3297b5169fc5379ad34788ab3d21331f"
EUR_N_TEST <- 405004L
META_N     <- 311843L
strata     <- c("eur", "afr", "eas")

read_plink <- function(f) {
  d <- read.table(f, header = TRUE, sep = "\t", comment.char = "",
                  check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = c(REF = "character", ALT = "character",
                                 A1 = "character", OMITTED = "character"))
  names(d)[1] <- "CHROM"
  d[d$TEST == "ADD" & is.finite(d$BETA) & is.finite(d$SE) & is.finite(d$P), ]
}

# Compare estimates with the committed table of top hits. The committed tables
# are written with limited precision, hence the relative tolerance.
same_as_top_hits <- function(d, top_file) {
  top <- read.table(top_file, header = TRUE, sep = "\t", comment.char = "",
                    check.names = FALSE, stringsAsFactors = FALSE)
  m <- match(top$ID, d$ID)
  !anyNA(m) && all(d$A1[m] == top$A1) &&
    all(abs(exp(d$BETA[m]) / top$OR - 1) < 1e-4) &&
    all(abs(d$P[m] / top$P - 1) < 1e-2)
}

write_ssf <- function(d, stem) {
  stopifnot(all(d$CHROM %in% 1:22), !anyDuplicated(d$ID),
            all(d$effect_allele != d$other_allele),
            all(d$eaf >= 0 & d$eaf <= 1), all(d$P >= 0 & d$P <= 1))
  d <- d[order(as.integer(d$CHROM), d$POS), ]
  out <- data.frame(
    chromosome              = d$CHROM,
    base_pair_location      = d$POS,
    effect_allele           = d$effect_allele,
    other_allele            = d$other_allele,
    beta                    = signif(d$BETA, 6),
    standard_error          = signif(d$SE, 6),
    effect_allele_frequency = signif(d$eaf, 6),
    p_value                 = signif(d$P, 6),
    variant_id              = gsub(":", "_", d$ID, fixed = TRUE),
    ref_allele              = ifelse(d$effect_allele == d$REF, "EA", "OA"),
    n                       = d$n
  )
  f <- file.path(out_dir, paste0(stem, ".gwas-ssf.tsv.gz"))
  con <- gzfile(f, "wt")
  write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "#NA")
  close(con)
  cat("  wrote ", f, ": ", nrow(out), " variants\n", sep = "")
  f
}

write_meta <- function(f, trait_note, software, covariates, samples) {
  y <- c(
    "---",
    "trait_description:",
    "  - Simulated case-control status, demonstration data, not a real phenotype",
    paste0("author_notes: \"", trait_note, "\""),
    paste0("date_metadata_last_modified: ", format(Sys.Date())),
    "genome_assembly: GRCh38",
    "coordinate_system: 1-based",
    "genotyping_technology:",
    "  - Whole-genome sequencing, restricted to array positions",
    "samples:", samples,
    "sex: combined",
    paste0("data_file_name: ", basename(f)),
    "file_type: GWAS-SSF v1.0",
    paste0("data_file_md5sum: ", unname(tools::md5sum(f))),
    paste0("analysis_software: ", software),
    "adjusted_covariates:", paste0("  - ", covariates),
    "minor_allele_freq_lower_limit: 0.01",
    "is_harmonised: false",
    "is_sorted: true"
  )
  writeLines(y, paste0(f, "-meta.yaml"))
}

sample_block <- function(category, cases, controls) c(
  "  - sample_ancestry_category:", paste0("      - ", category),
  "    ancestry_method:", "      - genetically determined",
  "    case_control_study: true",
  paste0("    case_count: ", cases), paste0("    control_count: ", controls),
  paste0("    sample_size: ", cases + controls))

note <- paste("The phenotype is simulated on public genotypes (1000 Genomes and HGDP)",
              "and says nothing about disease in any person or population.",
              "Generative parameters are in truth.tsv of the v0.3-data release.",
              "Source: github.com/mgentiluomo/how-to-gwas-pdac, canonical run,",
              "commit d61125d0f3a9065019fb06be770b1b16d7f431bc.")

# ------------------------------------------------------------ European scan ----
cat("European scan (Section 4A)\n")
f_eur <- "results/assoc/pdac_demo_04A_gwas.PHENO.glm.logistic.hybrid"
check(identical(unname(tools::md5sum(f_eur)), EUR_MD5), "MD5 of the canonical output")
e <- read_plink(f_eur)
check(nrow(e) == EUR_N_TEST, paste(nrow(e), "variants with a valid P"))
check(same_as_top_hits(e, "sections/04A_association_binary/results/pdac_demo_04A_top_hits.tsv"),
      "estimates equal to the committed top hits")
e$effect_allele <- e$A1; e$other_allele <- e$OMITTED
e$eaf <- e$A1_FREQ; e$n <- e$OBS_CT
f <- write_ssf(e, "pdac_demo_eur")
write_meta(f, paste("European analysis set, additive model.", note),
           "PLINK v2.0.0-a.7LM, --glm firth-fallback",
           c("sex", "age", "principal components 1 and 2"),
           sample_block("European", 219, 392))

# ------------------------------------------------------------ meta-analysis ----
cat("Meta-analysis of three strata (Section 5)\n")
m <- read.table(gzfile("results/meta/pdac_demo_05_meta.tsv.gz"), header = TRUE,
                sep = "\t", check.names = FALSE, stringsAsFactors = FALSE,
                colClasses = c(A1 = "character"))
check(nrow(m) == META_N, paste(nrow(m), "variants shared by the three strata"))
check(same_as_top_hits(m, "sections/05_meta_analysis/results/pdac_demo_05_top_hits.tsv"),
      "estimates equal to the committed top hits")

# Frequency and sample size are those of the genotypes that entered each stratum:
# the frequency is weighted by the number of individuals tested per stratum.
alleles <- do.call(rbind, strsplit(m$ID, ":", fixed = TRUE))
m$REF <- alleles[, 3]
m$effect_allele <- m$A1
m$other_allele  <- ifelse(m$A1 == alleles[, 3], alleles[, 4], alleles[, 3])
stopifnot(all(m$A1 == alleles[, 3] | m$A1 == alleles[, 4]))
m$n <- 0; m$eaf <- 0
for (g in strata) {
  d  <- read_plink(sprintf("results/meta/%s/pdac_demo_05_%s_gwas.PHENO.glm.logistic.hybrid", g, g))
  ct <- d$OBS_CT[match(m$ID, d$ID)]
  stopifnot(!anyNA(ct))
  m$n   <- m$n + ct
  m$eaf <- m$eaf + ct * m[[paste0("FREQ_", g)]]
}
m$eaf <- m$eaf / m$n
f <- write_ssf(m, "pdac_demo_meta3")
write_meta(f, paste("Fixed-effect inverse-variance meta-analysis of a European, an African and an East Asian stratum.",
                    "Only variants tested in all three.", note),
           "PLINK v2.0.0-a.7LM and R 4.5.1",
           c("sex", "age", "within-stratum principal components"),
           c(sample_block("European", 219, 392),
             sample_block("African unspecified", 138, 148),
             sample_block("East Asian", 141, 175)))
cat("Done.\n")
