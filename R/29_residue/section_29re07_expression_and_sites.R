# 29_residue/section_29re07_expression_and_sites.R
# Do genes with independently repeated marker changes also lose nuclear RNA?
# Unit    one expressed gene with one intragenic summit and a versioned RNA assignment
# Inputs  29re06 confirmed genes, 29gt02 RNA profiles, 29gt06 landmarks, 29m1 labels and 29l1 matching covariates
# Outputs 29_residue/tables/ optional and original gene annotations, exclusions and RNA inputs
# From research/R in mariner_env run
# Rscript 29_residue/section_29re07_expression_and_sites.R

library(data.table)
setDTthreads(1L)
source("29_residue/gene_arms.R")
out <- residue_root
key <- fread(file.path(joint_root,"methyl/connected/methyl_keys_genes.tsv"))
timing <- fread(file.path(gene_root,"timing_genes.tsv.gz"))
gene <- fread(file.path(matched_root,"methyl_disjoint_genes.tsv"))
positions <- fread(file.path(gene_root,"gene_location_sites.tsv.gz"))
rna <- gene_age_input()
effects <- paste0("log2_",gene_fields)

# 29re07.1  Require a unique stable ID and location before using the RNA table ----
# The order by strength of evidence in 29re06 differs from the
# analysis order here. Rejoin by landmark before comparing IDs.
stopifnot(!anyDuplicated(key$id10),!anyDuplicated(key$ensembl),!anyDuplicated(key$landmark),
     !anyDuplicated(gene$landmark),!anyDuplicated(timing$landmark),!anyDuplicated(positions$landmark))
i <- match(key$landmark,rna$sites$landmark)
annotation <- timing[match(key$landmark,landmark)]
known <- gene[match(key$landmark,landmark)]
locations <- positions[match(key$landmark,landmark)]
stopifnot(!anyNA(i),identical(key$id10,annotation$id10),identical(key$ensembl,annotation$ensembl),
       identical(key$id10,known$id10),identical(key$id10,locations$id10),
       identical(key$id10,rownames(rna$counts)[i]))
meta <- rna$meta
raw <- historical_log(rna$counts[i,]+.5)
prior <- as.matrix(annotation[,..effects])
stopifnot(ncol(raw)==24L,identical(colnames(raw),meta$accession),
         max(abs(prior[,2]-prior[,1]-prior[,3]))<1e-6)
saveRDS(list(landmark=key$landmark,meta=meta,raw=raw,prior=prior),file.path(out,"rna_observations.rds"))

# 29re07.2  Keep genes missing an eligible promoter or interior in RNA analyses ----
# All 760 supply expression. Only the subset satisfying both
# positional rules can enter local-versus-distal chromatin tests.
omit <- locations[!promoter_ok | !interior_ok,.(landmark,chrom,id10,name,promoter_ok,interior_ok,interior_tiles)]
print(omit[,.N,by=.(promoter_ok,interior_ok)])
write_precise(omit,file.path(out,"excluded_from_locations.tsv"))
for (phase in periods) {
  d <- fread(file.path(out,paste0("residue_",phase,"_confirmed_genes.tsv")))[match(key$landmark,landmark)]
  stopifnot(identical(key$id10,d$id10),identical(key$chrom,d$chrom),all(key$start==d$start),
        all(key$end==d$end),all(key$center==d$center),max(abs(d$log2_adult_genotype-prior[,2]))<1e-8,
        max(abs(d$log2_early_genotype-prior[,1]))<1e-8)
  d[,ensembl:=key$ensembl]
  d[,at_701:=locations$promoter_ok & locations$interior_ok]
  d[,ln_length:=log(known$length)]
  d[,c("gene_control","length","pos"):=known[,.(gene_control,length,pos)]]

  # 29re07.3  Distinguish a negative RNA estimate from a supported decrease ----
  # These FDR calls use the full adjusted RNA analysis, including
  # control samples used in matching. The comparison was conceived
  # after inspecting the RNA pattern and remains exploratory.
  for (label in gene_fields) {
    change <- annotation[[paste0("log2_",label)]]
    q <- annotation[[paste0("padj_",label)]]
    flags <- list(q,change,change<0 & !is.na(q) & q<.05,change>0 & !is.na(q) & q<.05,
                  !is.finite(q),change<0)
    d[,(paste0(label,c("_q","_change","_down","_up","_untested","_negative"))):=flags]
  }
  if (phase=="initial") initial <- copy(d)
  for (field in c("confirmed","majority","profile_all")) stopifnot(identical(d[[field]],initial[[field]]))
  print(d[,.(genes=.N,negative=sum(adult_genotype_negative),down=sum(adult_genotype_down),
         up=sum(adult_genotype_up),gain=sum(gain),below=sum(below)),by=.(higher=confirmed=="higher")])
  write_precise(d,file.path(out,paste0("gene_annotations_",phase,".tsv")))
}
cat("Saved",nrow(initial),"expressed genes and",nrow(omit),"positional exclusions in",out,"\n")
