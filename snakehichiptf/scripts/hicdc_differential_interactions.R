#!/usr/bin/env Rscript

suppressPackageStartupMessages({
library(optparse)
library(data.table)
library(HiCDCPlus)
})

# ----------------------------
# Command line arguments
# ----------------------------
option_list <- list(
make_option("--samplesheet", type="character", help="TSV with columns: path, condition"),
make_option("--output_dir", type="character", help="Output directory"),
make_option("--fdr", type="double", default=0.05, help="FDR cutoff for union index (default=0.05)"),
make_option("--binsize", type="integer", default=5000),
make_option("--fitType", type="character", default="mean"),
make_option("--interactions", type="character", default=NULL,
            help="(optional) interactions to test: BEDPE of any caller (first six columns) or consensus output (chr start1 end1 start2 end2 support ...)"),
make_option("--consensus", type="character", default=NULL, help="(optional) alias of --interactions"),
make_option("--min_support", type="integer", default=1,
            help="(optional) minimum number of supporting callers when the list has a 'support' column (default=1, all rows)")
)

opt <- parse_args(OptionParser(option_list=option_list))
if (is.null(opt$interactions) && !is.null(opt$consensus)) opt$interactions <- opt$consensus

if (is.null(opt$samplesheet) || is.null(opt$output_dir)) {
stop("Must provide --samplesheet and --output_dir")
}

if (!dir.exists(opt$output_dir)) dir.create(opt$output_dir, recursive=TRUE)

if (!grepl("/$", opt$output_dir)) {opt$output_dir <- paste0(opt$output_dir, "/")}


# ----------------------------
# Read samplesheet
# ----------------------------
ss <- read.delim(opt$samplesheet, header=TRUE, stringsAsFactors=FALSE)
ss$path <- file.path(
opt$output_dir, "samples_link",
sub("\\.bedpe\\.gz$", ".txt.gz",
basename(ss$samplename))
)
filter_file <- file.path(opt$output_dir, paste(paste(unique(ss$condition), collapse = "_"), "union_analysis_indices.txt.gz",sep="_"))

if (!all(c("samplename","condition") %in% names(ss))) {
stop("Samplesheet must contain columns: samplename, condition")
}

# Check files exist
if (any(!file.exists(ss$samplename))) {
stop("Some files in samplesheet do not exist.")
}

# Link file paths to output directory
dir.create(file.path(opt$output_dir, "samples_link"), showWarnings = FALSE)
file.symlink(
from = ss[,1],
to   = file.path(
opt$output_dir, "samples_link",
sub("\\.bedpe\\.gz$", ".txt.gz",
basename(ss[,1]))
         )
)

# ----------------------------
# Step 1: Build union index
# If --interactions is given, the interactions of that list are tested instead of the union of the HiC-DC+ calls.
# Accepted: a BEDPE file of any caller (first six columns chr1 start1 end1 chr2 start2 end2; header optional, e.g.
# FitHiChIP, MAPS, hichipper or HiC-DC+ significant interactions) or the consensus output (columns chr start1 end1
# start2 end2 support ...; rows with support < --min_support are dropped). Each anchor is assigned to the --binsize bin
# that contains its midpoint, as in the consensus module; trans interactions are ignored.
# ----------------------------
read_interaction_list <- function(f, binsize, min_support) {
  dt <- if (grepl("\\.gz$", f)) fread(cmd = paste("gzip -dc", shQuote(f)), header = "auto", showProgress = FALSE) else
        fread(f, header = "auto", showProgress = FALSE)
  nm <- sub("^#", "", tolower(names(dt)))
  if (all(c("chr", "start1", "start2") %in% nm)) {                     # consensus output
    setnames(dt, nm)
    if ("support" %in% nm) dt <- dt[support >= min_support]
    x <- data.table(chr1 = dt$chr, s1 = dt$start1, e1 = if ("end1" %in% nm) dt$end1 else dt$start1 + binsize,
                    chr2 = dt$chr, s2 = dt$start2, e2 = if ("end2" %in% nm) dt$end2 else dt$start2 + binsize)
  } else {                                                              # BEDPE: first six columns
    if (ncol(dt) < 6) stop("--interactions: need a BEDPE file (>= 6 columns) or the consensus output")
    x <- data.table(chr1 = dt[[1]], s1 = dt[[2]], e1 = dt[[3]], chr2 = dt[[4]], s2 = dt[[5]], e2 = dt[[6]])
  }
  x <- x[as.character(chr1) == as.character(chr2)]
  b1 <- ((as.numeric(x$s1) + as.numeric(x$e1)) %/% 2) %/% binsize * binsize
  b2 <- ((as.numeric(x$s2) + as.numeric(x$e2)) %/% 2) %/% binsize * binsize
  idx <- unique(data.table(chr = as.character(x$chr1), startI = as.integer(pmin(b1, b2)), startJ = as.integer(pmax(b1, b2))))
  setorder(idx, chr, startI, startJ)
  idx
}

use_list <- !is.null(opt$interactions) && nchar(opt$interactions) > 0 && file.exists(opt$interactions)

if (use_list) {

  message("Building union index from the interaction list: ", opt$interactions)
  indexfile <- read_interaction_list(opt$interactions, opt$binsize, opt$min_support)
  message("Union index size (interaction list): ", nrow(indexfile))

} else {

  message("Building union index from HiC-DC+ qvalue...")
  extract_index <- function(f, fdr_cutoff) {
  dt <- fread(f, showProgress=FALSE)
  dt[qvalue <= fdr_cutoff, .(chr=chrI, startI=startI, startJ=startJ)]
    }
  index_list <- lapply(ss$path, extract_index, fdr_cutoff=opt$fdr)
  indexfile <- unique(rbindlist(index_list))
  setorder(indexfile, chr, startI, startJ)
  message("Union index size: ", nrow(indexfile))

}

fwrite(indexfile, filter_file, sep="\t", quote=FALSE)

# ----------------------------
# Step 2: Construct input_paths
# ----------------------------
input_paths <- split(ss$path, ss$condition)

# Ensure each condition has >=2 replicates
rep_counts <- table(ss$condition)
if (any(rep_counts < 2)) {
stop("Each condition must have at least 2 replicates for hicdcdiff.")
}

# ----------------------------
# Step 3: Run hicdcdiff
# ----------------------------
message("Running hicdcdiff...")

hicdcdiff(
input_paths = input_paths,
filter_file = filter_file,
output_path = opt$output_dir,
fitType = opt$fitType,
binsize = opt$binsize,
diagnostics = TRUE
)

writeLines(capture.output(sessionInfo()), file.path(opt$output_dir, "hicdcdiff_sessionInfo.txt"))
message("Differential analysis completed.")


##Not used
##Test code
# opt=list()
# opt$samplesheet = read.delim("/home/syidan/syidan/Projects/SnakeHichip/snakehichip/data/example_data/samplesheet.tsv", header=TRUE, stringsAsFactors=FALSE)
# opt$output_dir = "~/syidan/Projects/SnakeHichipResult/ProcessedData/single_enhancer/"
# opt$fdr = 0.05
# opt$binsize = 5000
# opt$fitType = "mean"


# idx <- rbindlist(lapply(ss$samplename, function(p){
#   dt <- fread(p)
#   # dt[, c("startI", "startJ") := .(startI, startJ)]
#   dt[, c("startI", "startJ") := .(startI + 1L, startJ + 1L)]
#   dst <- file.path(opt$output_dir, "samples_link", sub("bedpe\\.gz$", "txt.gz", basename(p)))
#   fwrite(dt, dst, sep = "\t", row.names=FALSE, quote=FALSE, compress = "gzip")
#   dt <- dt[qvalue <= 0.05, .(chr = chrI, startI = startI, startJ = startJ)]
#   unique(dt)
# }))
# indexfile <- unique(idx)
