# Phylum directional Fisher tests on the pseudocount-robust subset (diff_robust_GroupCase),
# using the same rules as Figure 1g: two-sided exact test of a clade's enriched:depleted
# split against the remaining differentially abundant MAGs; eligible clades have >= 4
# catalogue MAGs and >= 1 differentially abundant MAG; BH correction within rank.
# The primary-set run (diff_GroupCase) is included as a check against Fig1gh stats.
base <- file.path(Sys.getenv("COVID_MAG_BASE", unset = getwd()), "result2/n76")
sig  <- read.csv(file.path(base, "ANCOMBC2_SIGNIFICANT_with_Taxonomy_n76.csv"), check.names = FALSE)
tot  <- read.csv(file.path(base, "taxon_level/directional_fisher_phylum_n76.csv"))[, c("clade", "n_total")]

run <- function(d, set) {
  d$dir <- ifelse(d$lfc_GroupCase > 0, "up", "down")
  U <- sum(d$dir == "up"); D <- sum(d$dir == "down")
  rows <- lapply(tot$clade, function(cl) {
    u <- sum(d$Phylum == cl & d$dir == "up"); dn <- sum(d$Phylum == cl & d$dir == "down")
    if (tot$n_total[tot$clade == cl] < 4 || (u + dn) < 1) return(NULL)
    f <- fisher.test(matrix(c(u, dn, U - u, D - dn), 2, byrow = TRUE))
    data.frame(set = set, clade = cl, n_up = u, n_down = dn, bg_up = U, bg_down = D,
               odds_ratio = unname(f$estimate), p = f$p.value)
  })
  out <- do.call(rbind, rows)
  out$q <- p.adjust(out$p, "BH")
  out[order(out$q), ]
}
res <- rbind(run(sig[sig$diff_GroupCase %in% c(TRUE, "TRUE"), ], "primary_290"),
             run(sig[sig$diff_robust_GroupCase %in% c(TRUE, "TRUE"), ], "robust_167"))
write.csv(res, file.path(base, "taxon_level/directional_fisher_phylum_robust167_n76.csv"), row.names = FALSE)
print(res, digits = 3, row.names = FALSE)
