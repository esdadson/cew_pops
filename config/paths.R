# Data locations for the CEW PoPS project.
# Works on the Mac (network drives mounted under /Volumes) and on Hazel
# (/rs1/researchers/... mounted directly). Raw data never go into the repo.

if (dir.exists("/Volumes/rs1")) {
  rs1  <- "/Volumes/rs1/researchers/c/cmjone25"
  cmj  <- "/Volumes/cmjone25"
} else {
  rs1  <- "/rs1/researchers/c/cmjone25"
  cmj  <- rs1   # TBD: confirm where the cmjone25 share is mounted on Hazel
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
