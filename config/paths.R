# Data locations for the CEW PoPS project.
# Works on the Mac (network drives mounted under /Volumes), the Windows remote
# desktop (cmjone25 share mapped to Z:) and Hazel (/rs1/researchers/... mounted
# directly). Raw data never go into the repo.

if (.Platform$OS.type == "windows") {
  # Network shares are mapped to Z:. The first candidate holding the expected
  # folder is used; set CEW_CMJ / CEW_RS1 to override.
  pick <- function(env, candidates, must_have) {
    if (nzchar(Sys.getenv(env))) return(Sys.getenv(env))
    hit <- candidates[dir.exists(file.path(candidates, must_have))]
    if (!length(hit)) stop("Can't find ", must_have, " under ", paste(candidates, collapse = ", "),
                           "; set ", env, " to the right folder.")
    hit[1]
  }
  cmj <- pick("CEW_CMJ", c("Z:", "Z:/cmjone25"), "Data/Original/pest-occurrence")
  rs1 <- pick("CEW_RS1", c("Z:/researchers/c/cmjone25", "Z:/rs1/researchers/c/cmjone25",
                           "Z:/c/cmjone25", "Z:/cmjone25", "Z:"), "Data/Original/Daymet")
} else if (dir.exists("/Volumes/rs1")) {
  rs1  <- "/Volumes/rs1/researchers/c/cmjone25"
  cmj  <- "/Volumes/cmjone25"
} else {
  rs1  <- "/rs1/researchers/c/cmjone25"
  cmj  <- rs1   # Hazel: all data under /rs1/researchers/c/cmjone25/Data/ (same layout as Z:)
}

paths <- list(
  traps   = file.path(cmj, "Data/Original/pest-occurrence/corn_earworm",
                      "doi_10_5061_dryad_m0cfxpp5x__v20221206/Lawton_etal_data.csv"),
  cdl_dir = file.path(cmj, "Data/Raster/USA/landcover"),   # <year>_30m_cdls/<year>_30m_cdls.tif
  daymet  = file.path(rs1, "Data/Original/Daymet"),        # tmin/, tmax/, prcp/ ... daymet_v4_daily_na_<var>_<year>.nc
  out     = file.path(rs1, "Data/Raster/USA/pops_casestudies/corn_earworm")
)

# Sub-folders written by this project's scripts (kept apart from earlier work
# already in `out`: abundance/, corn_rast/, dispersals/, gdd/, outputs/, trap_counts/)
paths$template    <- file.path(paths$out, "pops_inputs", "cew_template_1km.tif")
paths$occurrence  <- file.path(paths$out, "pops_inputs", "occurrence")   # cew_<year>.tif
paths$host        <- file.path(paths$out, "pops_inputs", "host")         # host_<year>.tif
paths$coefficient <- file.path(paths$out, "pops_inputs", "coefficient")  # temp_coef_<year>.tif
paths$pops_out    <- file.path(paths$out, "pops_outputs")

# Optional: a file that changes `paths` (e.g. to run the full pipeline on the 5 km
# test inputs). Everything PoPS reads must stay under paths$out (rpops input_path).
if (nzchar(Sys.getenv("CEW_PATHS_FILE"))) source(Sys.getenv("CEW_PATHS_FILE"))
