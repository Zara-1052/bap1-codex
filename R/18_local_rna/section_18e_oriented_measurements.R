# 18_local_rna/section_18e_oriented_measurements.R
# Does the library orientation recover sense signal downstream of known starts?
# Unit    Fragment counts and aligned bases per bp in one library and region
# Inputs  10a,c,e sample data, 17b autosomal depth, 18b–d summit annotations and measurements
# Outputs 18_local_rna/tables/{sample,tile}_normalization.tsv, summit_rna.rds, tss_control* and summit_sites.rds
# From research/R in cleave run   Rscript 18_local_rna/section_18e_oriented_measurements.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/indexed_reads.R")
out <- "18_local_rna/tables"
rna <- "10_rna/tables"
sites <- read.delim(file.path(out,"sites.tsv"))
ctx25 <- read.delim(file.path(out,"context_M25.tsv"),na.strings = c("","NA"))
ctx10 <- read.delim(file.path(out,"context_M10.tsv"),na.strings = c("","NA"))

# 18e.1  Assign a core context before inspecting RNA
# Use M25 for orientation. If both strands overlap, an observed plus read
# cannot be classified as either sense or antisense unambiguously.
sites <- sites %>%
  left_join(ctx25,by = "site_id",relationship = "one-to-one") %>%
  left_join(rename_with(ctx10,~paste0(.x,"_M10"),-site_id),by = "site_id",relationship = "one-to-one") %>%
  mutate(core_exonic = n_exon_plus+n_exon_minus > 0,
         core_stratum = case_when(core_context == "none" ~ "none",core_context == "both" ~ "both",
                                  core_exonic ~ "exon",intronic_no_exon ~ "unique_intron",TRUE ~ "other_gene"))
stopifnot(!anyNA(sites$core_context),!anyNA(sites$core_context_M10))
print(with(sites,table(core_context_M10,core_context)))
saveRDS(sites,file.path(out,"summit_sites.rds"))

# 18e.2  Match by suffix, sex, age and collection date
# The two members of a pair are different animals. The suffix picks one
# assignment among metadata matches. Keep library depths independent of DNA.
adult <- read.delim(file.path(rna,"public_rnaseq_biology.tsv")) %>%
  filter(stage == "adult") %>%
  mutate(pair = as.integer(sub("^.*(\\d)$","\\1",public_name))) %>%
  arrange(pair,condition) %>% relocate(public_name)
checks <- adult %>% count(pair,sex,age_days,collection_date)
stopifnot(nrow(checks) == 7,all(checks$n == 2),
          identical(adult$condition,rep(c("ctrl","mut"),7)),all(adult$pair == rep(1:7,each = 2)))
sf <- read.delim(file.path(rna,"adult_te_size_factors.tsv"))
quant <- read.delim(file.path(rna,"public_salmon_qc.tsv"))
mapped <- read.delim(file.path(out,"bam_inputs.tsv"))
unique_pairs <- read.delim(file.path(out,"tile_bam_qc.tsv"))
relative_depth <- function(depth) depth/exp(mean(log(depth)))
adult$size_factor <- sf$size_factor[match(adult$public_name,sf$sample)]
adult$depth_factor <- relative_depth(quant$processed_pairs[match(adult$public_name,quant$public_name)])
adult$mapped_factor <- relative_depth(mapped$mapped_records[match(adult$public_name,mapped$sample)])
readr::write_tsv(adult,file.path(out,"sample_normalization.tsv"),num_threads = 1)
adult$unique_factor <- relative_depth(unique_pairs$genomic_fragments[match(adult$public_name,unique_pairs$sample)])
stopifnot(all(is.finite(as.matrix(adult[grep("_factor$",names(adult))]))))
print(adult[c("public_name","pair","size_factor","depth_factor","mapped_factor","unique_factor")])
readr::write_tsv(adult,file.path(out,"tile_normalization.tsv"),num_threads = 1)

# 18e.3  Build one site by library matrix for each measurement
# Check each key before reshaping. Divide summed aligned bases by the exact
# interval width. Counts still have the original fragment units.
counts <- read.delim(file.path(out,"counts.tsv.gz"))
profiles <- readRDS(file.path(out,"profiles.rds"))
stopifnot(!anyDuplicated(counts[c("site_id","sample")]),identical(dimnames(profiles$base)[[1]],sites$site_id))
ordered <- expand.grid(site_id = sites$site_id,sample = adult$public_name,stringsAsFactors = FALSE) %>%
  left_join(counts,by = c("site_id","sample"),relationship = "one-to-one")
stopifnot(!anyNA(ordered))
labels <- list(sites$site_id,adult$public_name)
values <- lapply(ordered[-(1:2)],function(x) matrix(x,nrow(sites),nrow(adult),dimnames = labels))
bases <- profiles$base[,adult$public_name,, ]
for (s in 1:2) {
  for (i in seq_len(nrow(rna_intervals))) {
    window <- rna_intervals[i, ]
    inside <- profiles$bins[,1] >= window$start & profiles$bins[,2] <= window$end
    count <- rowSums(bases[,,s,inside,drop = FALSE],dims = 2)
    name <- paste(c("plus","minus")[s],window$name,"base",sep = "_")
    values[[name]] <- count/(window$end-window$start)
  }
}

# 18e.4  Compare both strands, opposite arms, and host orientation
# Flanks have equal widths. Sum their counts but average their depth.
# The outward arms are minus on the left and plus on the right.
strand <- case_when(sites$core_context == "plus" ~ "+",sites$core_context == "minus" ~ "-")
for (suffix in c("","_distinct","_base")) {
  measure <- function(key) values[[paste0(key,suffix)]]
  divisor <- if (suffix == "_base") 2 else 1
  for (part in c("flank","far")) {
    for (direction in c("plus","minus")) {
      left <- measure(paste(direction,"left",part,sep = "_"))
      right <- measure(paste(direction,"right",part,sep = "_"))
      values[[paste0(direction,"_",part,suffix)]] <- (left+right)/divisor
    }
  }
  for (part in c("core","core2kb","flank","far")) {
    values[[paste0("total_",part,suffix)]] <- measure(paste0("plus_",part))+measure(paste0("minus_",part))
  }
  values[[paste0("out",suffix)]] <- (measure("minus_left")+measure("plus_right"))/divisor
  values[[paste0("in",suffix)]] <- (measure("plus_left")+measure("minus_right"))/divisor
  values[[paste0("sense",suffix)]] <- oriented(measure("plus_core"),measure("minus_core"),strand)
  values[[paste0("antisense",suffix)]] <- oriented(measure("minus_core"),measure("plus_core"),strand)
}
print(values$total_core[c("r361","r744","r30"), ])
saveRDS(values,file.path(out,"summit_rna.rds"))

# 18e.5  Orient the positive control by the sampled gene's known strand
# Downstream at a minus-strand start means genomic left. Exclude a nearby
# opposite-strand gene in a separate, more specific control comparison.
sampled <- sites$group == "TSS_control"
tss <- sites[sampled, ]
reverse_arm <- c(left = "right",right = "left",left_flank = "right_flank",right_flank = "left_flank")
control_values <- list()
for (arm in names(reverse_arm)) {
  read_arm <- function(strand,region) values[[paste(strand,region,"base",sep = "_")]][sampled, ]
  downstream <- oriented(read_arm("plus",arm),read_arm("minus",reverse_arm[[arm]]),tss$known_strand)
  opposite <- oriented(read_arm("minus",arm),read_arm("plus",reverse_arm[[arm]]),tss$known_strand)
  control_values[[paste0(arm,"_sense")]] <- scaled(downstream,adult$size_factor)
  control_values[[paste0(arm,"_opposite")]] <- scaled(opposite,adult$size_factor)
}
groups <- split(seq_len(nrow(tss)),tss$abundance)
tss_library <- bind_rows(lapply(names(groups),function(level) {
  i <- groups[[level]]
  bind_rows(lapply(names(control_values),function(region) {
    data.frame(abundance = level,region,sample = adult$public_name,
               base_per_bp = as.vector(colMeans(control_values[[region]][i, ])),n_sites = length(i))
  }))
}))
tss_site <- data.frame(site_id = tss$site_id,abundance = tss$abundance,
  ctrl_sense_down = rowMeans(control_values$right_sense[,ctrl_col]),
  ctrl_sense_up = rowMeans(control_values$left_sense[,ctrl_col]),
  ctrl_anti_up = rowMeans(control_values$left_opposite[,ctrl_col]))
isolated <- ifelse(tss$known_strand == "+",tss$n_gene_2kb_minus == 0,tss$n_gene_2kb_plus == 0)
control_summary <- bind_rows(all = tss_site,no_opposite_gene_2kb = tss_site[isolated, ],.id = "subset") %>%
  group_by(abundance,subset) %>%
  summarise(n = n(),sense_down = mean(ctrl_sense_down),sense_up = mean(ctrl_sense_up),anti_up = mean(ctrl_anti_up),
            n_sense_down_gt_up = sum(ctrl_sense_down > ctrl_sense_up),.groups = "drop")
print(control_summary)
readr::write_tsv(tss_library,file.path(out,"tss_controls.tsv"),num_threads = 1)
readr::write_tsv(tss_site,file.path(out,"tss_control_sites.tsv"),num_threads = 1)
readr::write_tsv(control_summary,file.path(out,"tss_control_summary.tsv"),num_threads = 1)
cat("Saved promoter controls, library factors and oriented matrices to",out,"\n")
