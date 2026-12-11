# C-009: 03 must not install stressTestR at run time; it must stop() unless the
# installed stressTestR is the pinned commit 7bb3420, whatever its version
# (round 2). ESCAPE_ALLOW_STRESSTESTR_UNPINNED=1 permits others, logged loudly.
# Uses fake stressTestR builds in temporary libraries; never touches the network.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C009\n")
f03 <- file.path(ESC_DIR, "03_stress_test.R")

# (a) No install calls anywhere in 03 (parse tree, not text)
fn_names <- all.names(parse(f03))
static_ok <- check(!any(c("install_github", "install.packages") %in% fn_names),
                   "(a) 03 contains no install_github()/install.packages() calls")

make_fake <- function(version, sha) {
  root <- new_base("fake")
  pkg <- file.path(root, "stressTestR"); dir.create(pkg)
  desc <- c("Package: stressTestR", paste("Version:", version), "Title: Fake",
            "Description: Fake build for tests.", "License: MIT",
            "Authors@R: person('A', 'B', role = c('aut', 'cre'), email = 'a@b.c')")
  if (!is.null(sha)) desc <- c(desc, "RemoteType: github", paste("RemoteSha:", sha))
  writeLines(desc, file.path(pkg, "DESCRIPTION"))
  writeLines("", file.path(pkg, "NAMESPACE"))
  lib <- file.path(root, "lib"); dir.create(lib)
  system2("R", c("CMD", "INSTALL", paste0("--library=", lib), pkg), stdout = FALSE, stderr = FALSE)
  stopifnot(dir.exists(file.path(lib, "stressTestR")))
  lib
}
run_load <- function(lib, env = character(0)) {
  # Written to a script file (Rscript -e mangles backslashes)
  scr <- file.path(new_base("load"), "load.R")
  writeLines(c(sprintf('.libPaths(c("%s", .libPaths()))', lib),
               sprintf('test_dir <- "%s"', test_dir),
               'source(file.path(test_dir, "helper_synth.R"))',
               sprintf('eval_block("%s", "^# stressTestR must be pre-installed", "^library[(]stressTestR[)]", globalenv())', f03),
               'cat("LOADED_OK", fill = TRUE)'), scr)
  res <- suppressWarnings(system2("Rscript", scr, stdout = TRUE, stderr = TRUE, env = env))
  st <- attr(res, "status"); if (is.null(st)) st <- 0L
  list(status = st, out = res)
}

if (static_ok) {
  empty_lib <- new_base("emptylib")
  r <- run_load(empty_lib)   # real stressTestR is not installed locally
  if (requireNamespace("stressTestR", quietly = TRUE)) {
    check(FALSE, "(b) cannot test the not-installed case: stressTestR is installed in the default library")
  } else {
    check(r$status != 0 && any(grepl("7bb3420", r$out)), "(b) not installed -> stop() naming the pinned commit")
  }
  r <- run_load(make_fake("0.1.0", "df27e8f0000000000000000000000000000000000"))
  check(r$status != 0 && any(grepl("7bb3420", r$out)), "(c) 0.1.0 from an older commit -> stop()")
  r <- run_load(make_fake("0.1.0", NULL))
  check(r$status != 0, "(d) 0.1.0 with no RemoteSha -> stop()")
  r <- run_load(make_fake("0.1.0", "7bb34201ea1943232522b845cf2edcd41417a7f7"))
  check(r$status == 0 && any(grepl("LOADED_OK", r$out)), "(e) 0.1.0 at 7bb3420 -> loads")
  r <- run_load(make_fake("0.2.0", NULL))
  check(r$status != 0 && any(grepl("7bb3420", r$out)), "(f) later version without the pinned RemoteSha -> stop()")
  r <- run_load(make_fake("0.2.0", "aaaa000000000000000000000000000000000000"))
  check(r$status != 0, "(g) later version at another commit -> stop()")
  r <- run_load(make_fake("0.2.0", "7bb34201ea1943232522b845cf2edcd41417a7f7"))
  check(r$status == 0 && any(grepl("LOADED_OK", r$out)), "(h) any version at the pinned RemoteSha -> loads")
  r <- run_load(make_fake("0.2.0", NULL), env = "ESCAPE_ALLOW_STRESSTESTR_UNPINNED=1")
  check(r$status == 0 && any(grepl("LOADED_OK", r$out)) && any(grepl("UNPINNED", r$out)),
        "(i) override ESCAPE_ALLOW_STRESSTESTR_UNPINNED=1 -> loads with a loud UNPINNED warning")
} else {
  check(FALSE, "(b-f) load checks not run: 03 still installs at run time (would hit the network)")
}
finish("test_C009")
