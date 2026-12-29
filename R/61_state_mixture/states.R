# 61_state_mixture/states.R
# The 19 labels are annotated age × type combinations. The last ten
# use P63 nuclei only. "F" and "M" are the atlas reference series.
early_states <- c("P04pro","P04diff","P04mat","P07pro","P07diff","P07mat","P14diff","P14mat")
other_states <- c("IntEarly","IntLate","Micro","OPC","Oligo","Purkinje","UBC","Vascular","Bergmann","Astro")
granule_states <- c("P63mat", early_states)
state_names <- c(granule_states, other_states)
type_names <- setNames(c("GC_mature_P63",rep(c("GCP_postnatal","GC_diff_P4P7","GC_mature_P4P7"),2L),
  "GC_diff_P14","GC_mature_P14","Interneuron_early","Interneuron_late","Microglia","OPC",
  "Oligodendrocyte","PC","UBC_mature","Vascular","astro_Bergmann","astro_parenhymal"),state_names)
age_names <- setNames(c(substr(granule_states,1,3), rep("P63",length(other_states))),state_names)
bulk_names <- paste0("ATAC", rep(c("ctrl","mut"),each=6L),1:6)
mutant <- rep(c(FALSE,TRUE),each=6L)
batch <- rep(rep(c("March","July"),each=3L),2L)
assays <- c("end","end_dup","mid","end_short","end_long","end_raw")
autosomes <- paste0("chr",1:19)
atlas_files <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/lineage")
stored_profiles <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/state_mixture")
