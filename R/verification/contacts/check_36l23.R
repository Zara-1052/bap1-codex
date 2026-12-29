source("verification/contacts/architecture.R")
checks <- lapply(c("joint.tsv","joint_profiles.tsv","joint_sensitivity.tsv"), verify_architecture)
write_comparisons(checks, "36l23.tsv")
