# 42_lineage/states.R
# Published cell labels are properties of reference loci. They describe
# the normal atlas and are never assigned to a mutant library.
progenitor <- "GCP_postnatal"
diff7 <- "GC_diff_P4P7"
mature7 <- "GC_mature_P4P7"
diff14 <- "GC_diff_P14"
mature14 <- "GC_mature_P14"
mature63 <- "GC_mature_P63"
postnatal <- c(progenitor,diff7,mature7,diff14,mature14,mature63)
lineage <- c("GCP_prenatal","GC_diff_prenatal",postnatal)
other_cells <- c("astro_Bergmann","Oligodendrocyte","Microglia","Interneuron_late",
                 "PC","UBC_diff","OPC","Vascular")

# Each row is first divided by second for chromatin, first minus second for DNA.
transitions <- data.frame(
  first  = c(mature63,mature14,mature63,mature63,mature7,diff7,mature7,mature14,mature63,
             diff14,mature14,diff14,mature63),
  second = c(mature14,diff14,diff14,progenitor,progenitor,progenitor,diff7,mature7,mature7,
             diff7,progenitor,progenitor,diff7))
cell_pairs <- data.frame(first = rep(c(mature63,mature14,progenitor), each = length(other_cells)),
                         second = other_cells)
pairs <- rbind(transitions,cell_pairs)

# Return the original atlas row indices after each eligibility test.
# Require 50 sites before considering the common-CpG restriction.
state_sets <- function(sites, threshold = 50L) {
  primary <- sites$primary
  filters <- list(primary = primary, all_clean = sites$clean,
                  apart_from_frank = primary & sites$separate_frank,
                  no_frank_peak = primary & sites$no_frank_peak,
                  no_ctcf = primary & !sites$external_ctcf,
                  intergenic = primary & sites$annotation == "Intergenic",
                  intronic = primary & sites$annotation == "Intronic",
                  no_chr6_8 = primary & !sites$chrom %in% c("chr6","chr8"))
  states <- c(lineage,other_cells)
  lapply(filters, function(eligible) {
    sets <- setNames(lapply(states, function(state) which(eligible & sites$ref_type == state)), states)
    sets[lengths(sets) >= threshold]
  })
}
