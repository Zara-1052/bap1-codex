# From research/R run   Rscript verification/rna/check_18h.R
source("verification/rna/local_checks.R")
splice <- c("site_id","strand","left","right")
regions <- c("site_id","strand")
checks <- rbind(local_sheet("junctions_core_annotated.tsv.gz",c(splice,"sample")),
                local_sheet("junctions_core_pooled.tsv.gz",splice),
                local_sheet("junction_frequency.tsv",c("early","late","group","subset")),
                local_sheet("first_exon_models.tsv",c(regions,"transcript_id")),
                local_sheet("first_exon_regions.tsv",regions),
                local_sheet("first_exon_counts.tsv.gz",c(regions,"sample")),
                local_sheet("first_exon_pooled.tsv",regions))
write_checks(checks,file.path(v,"18h.tsv"))
