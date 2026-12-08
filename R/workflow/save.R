## Save tables, results .rds and session info
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

## =============================================================================
## SAVE
## =============================================================================
for (nm in names(results)) {
  x <- results[[nm]]
  if (is.data.frame(x) || is.matrix(x) || is.table(x))
    write.csv(as.data.frame.matrix(if (is.table(x)) unclass(x) else as.data.frame(x)),
              file.path(out_dir, paste0(nm, ".csv")), row.names = is.matrix(x) || is.table(x))
}
saveRDS(results, file.path(out_dir, "cff_results.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\nDone. Tables, figures and cff_results.rds written to", normalizePath(out_dir), "\n")
