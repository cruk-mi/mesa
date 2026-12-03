# ============================================================
# install.R
# Purpose: Install mesa's dependency stack into the devcontainer
#          image, on top of the Bioconductor base image.
#
# The base image already provides R, the Bioc core stack, pandoc and
# all system libraries, so this script only installs:
#   1. mesa's declared dependencies, read from DESCRIPTION
#      (DESCRIPTION is the single source of truth for *which*
#      packages; already-present base packages are no-ops).
#   2. A small set of genuine extras the base image / DESCRIPTION
#      do not cover (IDE tooling, pinned roxygen2).
#
# The slim/full split is one explicit list: `full_only` below.
#
# DO NOT hardcode R or Bioconductor version numbers here — the Bioc
# version is read from the BIOC_VERSION env var (set by the Dockerfile
# from the resolver). mesa itself is NOT installed here; it is
# installed from the live workspace by devcontainer.json.
# ============================================================

# --- Read context from environment --------------------------
bioc_ver <- Sys.getenv("BIOC_VERSION")
variant  <- Sys.getenv("MESA_VARIANT", unset = "slim")
pkg_dir  <- Sys.getenv("MESA_PKG_DIR", unset = ".")

message(sprintf("── Environment: Bioc %s  |  Variant %s ──", bioc_ver, variant))

# --- Bootstrap remotes + BiocManager (usually present in base) ----
options(repos = c(CRAN = "https://cloud.r-project.org"),
        install.packages.check.source = "no")
Sys.setenv(R_REMOTES_NO_ERRORS_FROM_WARNINGS = "true")
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Re-assert the Bioc version (the base image already pins it; this is a
# safe no-op when they match, and honours an override if one was set).
if (nzchar(bioc_ver)) {
  BiocManager::install(version = bioc_ver, ask = FALSE, update = FALSE)
}
message(sprintf("✅ Bioconductor version: %s", BiocManager::version()))

# --- Package repositories -----------------------------------
# Resolve both CRAN and Bioconductor packages. Posit Package Manager
# (RSPM) provides pre-built Linux binaries first — critical for fast
# builds (avoids compiling from source) — then the Bioc + CRAN repos
# for the pinned Bioc version so every declared dependency is found.
# The Ubuntu codename comes from the base image, never hardcoded: a base
# image on a newer Ubuntu would otherwise get binaries built for an older one.
osRelease <- readLines("/etc/os-release")
codename <- sub("^VERSION_CODENAME=", "",
    grep("^VERSION_CODENAME=", osRelease, value = TRUE))
stopifnot(length(codename) == 1L, nzchar(codename))
message(sprintf("✅ Ubuntu codename: %s", codename))
options(repos = c(
  RSPM = sprintf(
    "https://packagemanager.posit.co/cran/__linux__/%s/latest", codename),
  BiocManager::repositories()
))

# --- Dependencies, derived from DESCRIPTION -----------------
deps <- remotes::dev_package_deps(pkg_dir, dependencies = TRUE)$package

# The ONLY difference between slim and full: these heavy genome /
# annotation data packages (declared in DESCRIPTION Suggests). slim
# omits them; the test suite skips the cases that need them via
# skip_if_not_installed().
full_only <- c(
  "BSgenome.Hsapiens.NCBI.GRCh38",
  "BSgenome.Hsapiens.UCSC.hg19",
  "BSgenome.Scerevisiae.UCSC.sacCer3",
  "MEDIPSData",
  "org.Hs.eg.db",
  "org.Mm.eg.db",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",
  "TxDb.Hsapiens.UCSC.hg19.knownGene",
  "TxDb.Mmusculus.UCSC.mm10.knownGene"
)
if (!identical(variant, "full")) {
  deps <- setdiff(deps, full_only)
}

message(sprintf("── Installing %d declared dependencies ──", length(deps)))
BiocManager::install(deps, ask = FALSE, update = FALSE)

# --- Genuine extras (not in DESCRIPTION) --------------------
# IDE tooling and dev-only packages.
for (pkg in c("languageserver", "devtools", "rcmdcheck")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

# roxygen2 is pinned, not merely present. DESCRIPTION's
# `Config/roxygen2/version` records the roxygen2 that generated the committed
# man/ and NAMESPACE; a different one rewrites every man page and produces a
# huge spurious diff. Note the presence check used above is not enough here --
# an image that already carries the wrong version would never be corrected --
# so compare the version and reinstall on mismatch.
roxygen_ver <- Sys.getenv("ROXYGEN_VERSION")
if (!nzchar(roxygen_ver)) {
  desc_path <- file.path(pkg_dir, "DESCRIPTION")
  fields <- c("Config/roxygen2/version", "RoxygenNote")  # 8.x field, then 7.x
  found <- fields[fields %in% colnames(read.dcf(desc_path))]
  if (length(found)) roxygen_ver <- unname(read.dcf(desc_path, fields = found[1])[1, 1])
}
if (!nzchar(roxygen_ver)) {
  stop("install.R: no roxygen2 version in DESCRIPTION or $ROXYGEN_VERSION. ",
       "See .devcontainer/UPGRADE_GUIDE.md.")
}
have_roxygen <- requireNamespace("roxygen2", quietly = TRUE) &&
  identical(as.character(packageVersion("roxygen2")), roxygen_ver)
if (!have_roxygen) {
  message(sprintf("── Installing pinned roxygen2 %s ──", roxygen_ver))
  remotes::install_version("roxygen2", version = roxygen_ver,
                           repos = getOption("repos"), upgrade = "never")
}

message("✅ mesa dependency stack ready")
