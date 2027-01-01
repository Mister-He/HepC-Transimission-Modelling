# r5_git_provenance.R -- round-5 reviewer 2 (V3-07). Extract git_provenance() from both run scripts (parse only,
# nothing else runs) and call it at the repository root, in a frozen copy under logs/, in a non-repository
# directory, and with git removed from PATH. READ-ONLY.
#   Rscript review/technical_audit/checks/r5_git_provenance.R > review/technical_audit/checks/r5_git_provenance.log
ROOT <- "/Users/yichenhe/Documents/Work/HepC-Transimission-Modelling"
SCR <- "/private/tmp/claude-503/s/233213874556/scratchpad/r5_nonrepo"; dir.create(SCR, FALSE, TRUE)
for (f in c("scripts/run_calibration.R", "scripts/run_mcmc_reference.R")) {
  ex <- parse(file.path(ROOT, f))
  def <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("git_provenance")), as.list(ex))
  env <- new.env(); eval(def[[1]], env); gp <- env$git_provenance
  cat("==", f, "(definitions found:", length(def), ")\n")
  show <- function(lab, x) cat(sprintf("  %-22s length %d: %s\n", lab, length(x), paste(head(x, 3), collapse = " | ")))
  show("repo root", gp(ROOT))
  show("frozen copy", gp(file.path(ROOT, "logs/frozen_20270101_ref")))
  show("non-repository", gp(SCR))
  old <- Sys.getenv("PATH"); Sys.setenv(PATH = "/nonexistent"); show("git not on PATH", gp(ROOT)); Sys.setenv(PATH = old)
}
